# Learning curves of the PSE Gaussian processes (docs/plans/pse-gaussian-processes.md,
# Sec. 7, question 4 (b); test list 4): one model for one output, fitted first on the
# nominal plant's training runs, then, for each configured mismatched plant, run order and
# n > 0, refitted on the nominal samples followed by the first n cycles of that plant's
# training runs (runs in the seeded order, cycles in time order), and scored on the
# plant's test runs inside the evaluation domain (plan Sec. 6). Every fit keeps the
# nominal fit's inducing inputs; it starts from the nominal fit's parameters if
# `warm_start`, otherwise from the configured initial values, with `[learning] restarts`
# starts (the nominal fit has `[fit] restarts`). With `cold_start` (warm starts only) each
# refit is also run once from the configured initial values and the fit with the higher
# final bound is kept (plan Sec. 7, decided 2026-12-26). The fits of the points run
# in parallel over the process's Julia threads, each with its own seed drawn in a fixed
# order, so the outputs do not depend on the thread count.
#
# Writes nominal.toml (the nominal fit), samples.csv and inducing.csv (its samples and
# inducing inputs), plant_samples.csv and orders.toml (each plant's thinned samples and
# run orders), curve.csv (one row per plant, order and n), runs.csv (one row per point and
# scored run), fits.toml (each refit's parameters, optimiser outcome, seed and inducing
# rows, and with cold_start both final bounds and which fit was kept), summary.toml (the
# excluded test samples per plant) and timing.csv.
#
#     julia --project --threads=<k> experiments/gp_learning_curve.jl experiments/configs/gp/learning_<name>.toml
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using StableRNGs: StableRNG
using TOML: TOML

Base.include(@__MODULE__, joinpath(@__DIR__, "common", "gp_common.jl"))

const LC_LEARNING = ("plants", "sizes", "orders", "warm_start", "cold_start", "restarts", "domain")
const LC_BASE_PLANT = "nominal"

"""
    learning_settings(config::AbstractDict) -> NamedTuple

The checked config of a learning-curve run: the fit settings of `gp_fit_settings` (with
`fit_runs = "training"`, `score_runs = "test"` and `samples_per_cycle = 1`, so that n
counts cycles) and the `[learning]` table: `plants` (non-empty, distinct, not the nominal
plant), `sizes` (strictly increasing integers from 0), `orders` (at least 1),
`warm_start` (Boolean), `cold_start` (Boolean, true only with `warm_start`: each refit
also from the configured initial values, `learning_keep`), `restarts` (starts of each refit, at least 1; the nominal fit
keeps `[fit] restarts`; `point_fit` are the fit settings with it) and `domain` ([lo, hi],
lo < hi, y_feed).
"""
function learning_settings(config::AbstractDict)
    settings = gp_fit_settings(config; extra = ("learning",))
    settings.model["fit_runs"] == "training" || throw(ArgumentError("config [model]: fit_runs must be training for learning curves"))
    settings.model["score_runs"] == "test" || throw(ArgumentError("config [model]: score_runs must be test for learning curves"))
    settings.model["samples_per_cycle"] == 1 ||
        throw(ArgumentError("config [model]: samples_per_cycle must be 1 for learning curves (n counts cycles)"))
    l = gp_table(config, "learning", LC_LEARNING)
    plants = l["plants"]
    plants isa AbstractVector && all(p -> p isa AbstractString, plants) && !isempty(plants) && allunique(plants) ||
        throw(ArgumentError("config [learning]: plants must be a non-empty list of distinct plant names"))
    LC_BASE_PLANT in plants && throw(ArgumentError("config [learning]: plants must not include the base plant $LC_BASE_PLANT"))
    sizes = l["sizes"]
    sizes isa AbstractVector && all(n -> n isa Integer, sizes) && !isempty(sizes) && sizes[1] == 0 && all(>(0), diff(sizes)) ||
        throw(ArgumentError("config [learning]: sizes must be strictly increasing integers starting at 0, got $sizes"))
    l["orders"] isa Integer && l["orders"] >= 1 || throw(ArgumentError("config [learning]: orders must be an integer of at least 1, got $(l["orders"])"))
    l["warm_start"] isa Bool || throw(ArgumentError("config [learning]: warm_start must be true or false, got $(l["warm_start"])"))
    l["cold_start"] isa Bool || throw(ArgumentError("config [learning]: cold_start must be true or false, got $(l["cold_start"])"))
    l["cold_start"] && !l["warm_start"] &&
        throw(ArgumentError("config [learning]: cold_start = true needs warm_start = true (a cold refit already starts from the initial values)"))
    l["restarts"] isa Integer && l["restarts"] >= 1 ||
        throw(ArgumentError("config [learning]: restarts must be an integer of at least 1, got $(l["restarts"])"))
    d = l["domain"]
    d isa AbstractVector && length(d) == 2 && d[1] < d[2] || throw(ArgumentError("config [learning]: domain must be [lo, hi] with lo < hi, got $d"))
    return (;
        settings..., plants = String.(plants), sizes = Int.(sizes), orders = Int(l["orders"]), warm_start = l["warm_start"],
        cold_start = l["cold_start"], point_fit = (; settings.fit..., restarts = Int(l["restarts"])), domain = (Float64(d[1]), Float64(d[2])),
    )
end

"""
    learning_plant(runs::NamedTuple, plant::AbstractString) -> NamedTuple

The samples of `plant`'s training runs (fitting and validation; `training`) and test runs
(`test`), and its training run IDs (`run_ids`, sorted). Throws if the plant has no
training run or no test run.
"""
function learning_plant(runs::NamedTuple, plant::AbstractString)
    infos = filter(i -> i.plant == plant, runs.infos)
    training = gp_run_samples(infos, union(runs.fitting, runs.validation), runs.summaries)
    test = gp_run_samples(infos, runs.test, runs.summaries)
    isempty(training) && throw(ArgumentError("plant $plant has no training run"))
    isempty(test) && throw(ArgumentError("plant $plant has no test run"))
    return (; plant = String(plant), training, test, run_ids = sort!(unique(s.run_id for s in training)))
end

"""
    learning_set(base::AbstractVector{<:GPSample}, thinned::AbstractVector{<:GPSample}, order::AbstractVector{<:AbstractString}, n::Integer) -> Vector

The training samples of a learning-curve point: `base` followed by the samples of
`thinned` (one per cycle) at the first `n` (run, cycle) pairs of `learning_curve_cycles`
over the runs in `order`. Throws if `thinned` holds two samples of one cycle, or fewer
than `n` cycles.
"""
function learning_set(base::AbstractVector{<:GPSample}, thinned::AbstractVector{<:GPSample}, order::AbstractVector{<:AbstractString}, n::Integer)
    by_cycle = Dict((s.run_id, s.cycle) => s for s in thinned)
    length(by_cycle) == length(thinned) || throw(ArgumentError("the plant's samples hold more than one sample of a cycle"))
    cycles = Dict(r => [s.cycle for s in thinned if s.run_id == r] for r in order)
    return vcat(base, [by_cycle[p] for p in learning_curve_cycles(cycles, order, n)])
end

"""
    learning_plans(plants::AbstractVector{<:NamedTuple}, settings::NamedTuple, rng::StableRNG) -> Vector

For each plant of `plants` (`learning_plant`), in order, drawing from `rng` in this order:
its training samples thinned to one per cycle (`thinned`), `settings.orders` run orders
(`orders`, `run_orders`) and, per order, one seed per size n > 0 (`seeds`).
"""
function learning_plans(plants::AbstractVector{<:NamedTuple}, settings::NamedTuple, rng::StableRNG)
    return map(plants) do p
        thinned = thin_samples(p.training, 1, rng)
        orders = run_orders(p.run_ids, settings.orders, rng)
        seeds = [[rand(rng, 1:(2^62)) for n in settings.sizes if n > 0] for _ in orders]
        (; p..., thinned, orders, seeds)
    end
end

"""
    learning_tasks(base::AbstractVector{<:GPSample}, plans::AbstractVector{<:NamedTuple}, sizes::AbstractVector{<:Integer}) -> Vector

One task per plant, order and size n > 0 of `plans` (`learning_plans`): `plant`, `order`
(1-based), `n`, the training `samples` (`learning_set`) and the fit's `seed`.
"""
function learning_tasks(base::AbstractVector{<:GPSample}, plans::AbstractVector{<:NamedTuple}, sizes::AbstractVector{<:Integer})
    positive = filter(>(0), sizes)
    return [
        (; plant = p.plant, order = o, n, samples = learning_set(base, p.thinned, p.orders[o], n), seed = p.seeds[o][k])
            for p in plans for o in eachindex(p.orders) for (k, n) in enumerate(positive)
    ]
end

"""
    learning_scores(fit::GPFit, scored::AbstractVector{<:GPSample}, output::AbstractString, physics::Union{Nothing, Vector{Float64}}, levels::AbstractVector{<:Real}) -> NamedTuple

The measures of a learning-curve point (plan Sec. 7, decided 2026-12-24) on the scored
samples: per run (`runs`, from `calibration_by_run`), the mean over runs of the NLPD
(`mean_nlpd`) and of the coverage at each of `levels` (`coverage`), and the pooled
`rmse` and `mean_error` of the predictive mean (`prediction_error`).
"""
function learning_scores(
        fit::GPFit, scored::AbstractVector{<:GPSample}, output::AbstractString, physics::Union{Nothing, Vector{Float64}},
        levels::AbstractVector{<:Real},
    )
    y = gp_output(scored, output)
    p = predict_gp(fit, gp_input_matrix(scored, fit.inputs), physics)
    runs = calibration_by_run(y, p.mean, p.sd, [s.run_id for s in scored], levels)
    e = prediction_error(y, p.mean)
    mean_of = (v::AbstractVector{<:Real}) -> sum(v) / length(v)
    return (;
        runs, mean_nlpd = mean_of([r.nlpd for r in runs]), coverage = [mean_of([r.coverage[j] for r in runs]) for j in eachindex(levels)],
        rmse = e.rmse, mean_error = e.mean_error,
    )
end

"""
    learning_keep(warm::GPFit, cold::GPFit) -> NamedTuple

The refit kept with `cold_start` (plan Sec. 7, decided 2026-12-26): of the fit from the
nominal fit's parameters (`warm`) and the fit from the configured initial values
(`cold`), the one with the higher final bound (`fit`), the warm one on a tie; `kept`
("warm" or "cold") and both final bounds (`warm_bound`, `cold_bound`).
"""
function learning_keep(warm::GPFit, cold::GPFit)
    warm_bound, cold_bound = warm.start_bounds[warm.best_start], cold.start_bounds[cold.best_start]
    cold_bound > warm_bound && return (; fit = cold, kept = "cold", warm_bound, cold_bound)
    return (; fit = warm, kept = "warm", warm_bound, cold_bound)
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Run the learning curves of the config at `config_path` and return the run directory. The
config's seed feeds one `StableRNG`, drawn from in this order: the nominal fit
(`gp_fit_once`: thinning, inducing inputs, restart points), then `learning_plans`. The
input paths are resolved by `gp_path` with `results_root = root`: a relative path whose
first component is `results` is read from the results root in use, any other relative
path from `repository`.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = learning_settings(config)
    apply_execution(config)
    runs = gp_launch_runs(settings.inputs, repository; results_root = root)
    base_samples = gp_run_samples(filter(i -> i.plant == LC_BASE_PLANT, runs.infos), union(runs.fitting, runs.validation), runs.summaries)
    isempty(base_samples) && throw(ArgumentError("the base plant $LC_BASE_PLANT has no training run"))
    plants = [learning_plant(runs, p) for p in settings.plants]
    table = settings.kind == :M1 ? nothing : gp_physics_table(settings.inputs, repository; results_root = root)
    output, inputs, levels = settings.model["output"], settings.model["inputs"], settings.coverage_levels
    run = start_run("gp_learning_curve", config_path; root, repository)
    rng = run_rng(config)

    started = time()
    nominal = gp_fit_once(settings, inputs, settings.model["inducing"], base_samples, table, rng)
    nominal_seconds = time() - started
    plans = learning_plans(plants, settings, rng)
    tasks = learning_tasks(nominal.thinned, plans, settings.sizes)
    start = settings.warm_start ? nominal.fit.params : nothing
    results = Vector{Any}(undef, length(tasks))
    Threads.@threads :dynamic for k in eachindex(tasks)
        t = tasks[k]
        X, y = gp_input_matrix(t.samples, inputs), gp_output(t.samples, output)
        f = gp_physics(t.samples, table, settings.kind, output)
        t0 = time()
        refit = (s::Union{Nothing, AbstractVector{<:Real}}) ->
        fit_gp(settings.kind, inputs, X, f, y, nominal.inducing, settings.point_fit, StableRNG(t.seed); start = s)
        warm = refit(start)
        choice = settings.cold_start ? learning_keep(warm, refit(nothing)) : nothing
        results[k] = (; fit = choice === nothing ? warm : choice.fit, choice, seconds = time() - t0)
    end

    curve_rows, run_rows, fit_entries, excluded = Vector{Any}[], Vector{Any}[], Dict{String, Any}[], Dict{String, Any}()
    timing_rows = Vector{Any}[Any[LC_BASE_PLANT, 0, 0, nominal_seconds]]
    for p in plans
        domain = domain_samples(p.test, settings.domain)
        isempty(domain.kept) && throw(ArgumentError("plant $(p.plant): no test sample lies in the domain $(settings.domain)"))
        excluded[p.plant] = Dict("below" => domain.below, "above" => domain.above, "runs_below" => domain.runs_below, "runs_above" => domain.runs_above)
        physics = gp_physics(domain.kept, table, settings.kind, output)
        nominal_score = learning_scores(nominal.fit, domain.kept, output, physics, levels)
        for o in eachindex(p.orders), n in settings.sizes
            k = n == 0 ? nothing : findfirst(t -> t.plant == p.plant && t.order == o && t.n == n, tasks)
            fit = k === nothing ? nominal.fit : results[k].fit
            score = k === nothing ? nominal_score : learning_scores(fit, domain.kept, output, physics, levels)
            push!(
                curve_rows, vcat(
                    Any[p.plant, o, n, length(nominal.thinned) + n, length(score.runs), length(domain.kept), score.mean_nlpd, score.rmse, score.mean_error],
                    score.coverage, Any[fit.converged, fit.iterations, fit.gradient_norm, fit.start_bounds[fit.best_start]],
                )
            )
            for r in score.runs
                push!(run_rows, vcat(Any[p.plant, o, n, r.run_id, r.n, r.nlpd], r.coverage))
            end
            k === nothing && continue
            push!(timing_rows, Any[p.plant, o, n, results[k].seconds])
            push!(
                fit_entries, Dict{String, Any}(
                    "plant" => p.plant, "order" => o, "n" => n, "seed" => tasks[k].seed, "params" => fit.params, "converged" => fit.converged,
                    "iterations" => fit.iterations, "gradient_norm" => fit.gradient_norm, "start_bounds" => fit.start_bounds,
                    "best_start" => fit.best_start, "inducing" => fit.inducing,
                )
            )
            c = results[k].choice
            c === nothing || merge!(fit_entries[end], Dict("warm_bound" => c.warm_bound, "cold_bound" => c.cold_bound, "kept" => c.kept))
        end
    end

    record = gp_fit_record(nominal.fit, settings, nominal_seconds)
    delete!(record, "fit_seconds")
    write_output(run, "nominal.toml", sprint(TOML.print, record))
    write_output(run, "samples.csv", sample_keys_csv(nominal.thinned))
    write_output(run, "inducing.csv", sample_keys_csv(nominal.thinned[nominal.inducing]))
    plant_rows = [Any[p.plant, s.run_id, s.cycle, s.point] for p in plans for s in p.thinned]
    write_output(run, "plant_samples.csv", gp_csv(["plant", "run_id", "cycle", "point"], plant_rows))
    write_output(run, "orders.toml", sprint(TOML.print, Dict(p.plant => p.orders for p in plans)))
    coverage_names = ["coverage_$(c)" for c in levels]
    curve_header = vcat(
        ["plant", "order", "n", "samples", "scored_runs", "scored_samples", "mean_nlpd", "rmse", "mean_error"], coverage_names,
        ["converged", "iterations", "gradient_norm", "bound"],
    )
    write_output(run, "curve.csv", gp_csv(curve_header, curve_rows))
    write_output(run, "runs.csv", gp_csv(vcat(["plant", "order", "n", "run_id", "n_scored", "nlpd"], coverage_names), run_rows))
    write_output(run, "fits.toml", sprint(TOML.print, Dict("fits" => fit_entries)))
    summary = Dict{String, Any}(
        "kind" => string(settings.kind), "output" => output, "plants" => settings.plants, "sizes" => settings.sizes, "orders" => settings.orders,
        "warm_start" => settings.warm_start, "cold_start" => settings.cold_start, "domain" => collect(settings.domain), "base_samples" => length(nominal.thinned), "excluded" => excluded,
    )
    write_output(run, "summary.toml", sprint(TOML.print, summary))
    write_output(run, "timing.csv", gp_csv(["plant", "order", "n", "fit_seconds"], timing_rows))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[1])
end
