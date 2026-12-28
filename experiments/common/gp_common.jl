# Shared parts of the PSE Gaussian-process experiments (experiments/gp_fit.jl,
# experiments/gp_selection.jl, experiments/gp_evaluate.jl, experiments/gp_learning_curve.jl,
# experiments/gp_timing.jl; docs/plans/pse-gaussian-processes.md, Secs. 3-9): the config
# tables, the runs of the launch with their split, the thinned fitting samples and inducing
# inputs, the validation scores, the evaluation domain and fits restored from their run
# directories. Paths in a config are relative to the repository root or absolute.
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using TOML: TOML

Base.include(@__MODULE__, joinpath(@__DIR__, "execution.jl"))

const GP_TOP = ("seed", "execution", "inputs", "model", "fit", "initial")
const GP_INPUTS_TABLE = ("batch", "run_list", "runs_root", "split", "physics", "state_source")
const GP_MODEL = ("kind", "output", "inputs", "inducing", "samples_per_cycle", "optimise_inducing", "fit_runs", "score_runs")
const GP_FIT = ("g_abstol", "iterations", "jitter", "rho_threshold", "flat_tolerance", "flat_share", "restarts", "start_spread", "coverage_levels")
const GP_INITIAL = ("variance", "weight", "noise_variance", "rho", "beta_2")

"""
    gp_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}) -> AbstractDict

The table `name` of a config, refusing a missing table, a missing entry or an unknown one.
"""
function gp_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}})
    haskey(config, name) || throw(ArgumentError("config: no [$name] table"))
    table = config[name]
    unknown = setdiff(keys(table), entries)
    isempty(unknown) || throw(ArgumentError("config [$name]: unknown entries $(sort!(collect(unknown)))"))
    absent = setdiff(entries, keys(table))
    isempty(absent) || throw(ArgumentError("config [$name]: missing entries $(sort!(collect(absent)))"))
    return table
end

"""
    gp_fit_settings(config::AbstractDict; extra::Tuple{Vararg{AbstractString}} = ()) -> NamedTuple

The checked config of a fit: `inputs`, `model`, `fit` (with the initial values as
`initial`), `execution`. Refuses unknown top-level entries other than `extra`, an
unknown model kind or output, `optimise_inducing = true` (plan question 11: the joint
optimisation is not implemented), `samples_per_cycle` below 1, `fit_runs` other than
fitting or training and `score_runs` other than validation or test, and a physics table
missing for M2-M4.
"""
function gp_fit_settings(config::AbstractDict; extra::Tuple{Vararg{AbstractString}} = ())
    unknown = setdiff(keys(config), (GP_TOP..., extra...))
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(sort!(collect(unknown)))"))
    CO2CaptureAdsorptionModels.config_seed(config)
    inputs = gp_table(config, "inputs", GP_INPUTS_TABLE)
    model = gp_table(config, "model", GP_MODEL)
    fit = gp_table(config, "fit", GP_FIT)
    initial = gp_table(config, "initial", GP_INITIAL)
    kind = Symbol(model["kind"])
    kind in CO2CaptureAdsorptionModels.GP_KINDS || throw(ArgumentError("config [model]: kind $(model["kind"]) unknown"))
    model["output"] in CO2CaptureAdsorptionModels.GP_OUTPUTS || throw(ArgumentError("config [model]: output $(model["output"]) unknown"))
    model["optimise_inducing"] === false ||
        throw(ArgumentError("config [model]: optimise_inducing = true is not implemented (plan question 11)"))
    model["samples_per_cycle"] >= 1 || throw(ArgumentError("config [model]: samples_per_cycle must be at least 1"))
    model["fit_runs"] in ("fitting", "training") || throw(ArgumentError("config [model]: fit_runs is fitting or training"))
    model["score_runs"] in ("validation", "test") || throw(ArgumentError("config [model]: score_runs is validation or test"))
    kind == :M1 || !isempty(inputs["physics"]) || throw(ArgumentError("config [inputs]: model $kind needs a physics table"))
    settings = (;
        initial = Dict{String, Float64}(k => Float64(v) for (k, v) in initial), g_abstol = Float64(fit["g_abstol"]),
        iterations = Int(fit["iterations"]), jitter = Float64(fit["jitter"]), rho_threshold = Float64(fit["rho_threshold"]),
        flat_tolerance = Float64(fit["flat_tolerance"]), flat_share = Float64(fit["flat_share"]),
        restarts = Int(fit["restarts"]), start_spread = Float64(fit["start_spread"]),
    )
    return (; inputs, model, kind, fit = settings, coverage_levels = Float64.(fit["coverage_levels"]), execution = execution_settings(config))
end

"""
    gp_path(path::AbstractString, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> String

`path` if absolute, otherwise relative to `repository`; with `results_root`, a relative
path whose first component is `results` is taken relative to `results_root` instead (a
checkout without the run outputs, such as a worktree, reading those of another).
"""
function gp_path(path::AbstractString, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    isabspath(path) && return String(path)
    parts = splitpath(path)
    results_root !== nothing && parts[1] == "results" && return joinpath(results_root, parts[2:end]...)
    return joinpath(repository, path)
end

"""
    gp_launch_runs(inputs::AbstractDict, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> NamedTuple

The runs named by the batch file, matched to the run list (`gp_run_info`), and the split
file's stems: `infos`, `fitting`, `validation`, `test` (sets of stems). Throws if a run's
stem is in no split set. Paths are resolved by `gp_path` with `results_root`.
"""
function gp_launch_runs(inputs::AbstractDict, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    entries = read_run_list(gp_path(inputs["run_list"], repository; results_root))
    batch = TOML.parsefile(gp_path(inputs["batch"], repository; results_root))
    root = gp_path(inputs["runs_root"], repository; results_root)
    infos = [gp_run_info(joinpath(root, basename(m["run_directory"])), entries) for m in batch["members"]]
    split = TOML.parsefile(gp_path(inputs["split"], repository; results_root))
    sets = (; fitting = Set(split["fitting"]), validation = Set(split["validation"]), test = Set(split["test"]))
    for i in infos
        any(s -> i.stem in s, sets) || throw(ArgumentError("run $(i.run_id): stem $(i.stem) is in no set of the split"))
    end
    return (; infos, sets...)
end

"""
    gp_run_samples(infos::AbstractVector{GPRunInfo}, stems::AbstractSet) -> Vector

The samples (`gp_samples`) of the runs whose stems are in `stems`, runs in the order of
`infos`.
"""
gp_run_samples(infos::AbstractVector{GPRunInfo}, stems::AbstractSet) =
    reduce(vcat, (gp_samples(i) for i in infos if i.stem in stems); init = GPSample{Float64}[])

"""
    gp_physics(samples::AbstractVector{<:GPSample}, table::Union{Nothing, AbstractDict}, kind::Symbol, output::AbstractString) -> Union{Nothing, Vector{Float64}}

The physics prediction of `output` for each sample, `nothing` for M1.
"""
function gp_physics(samples::AbstractVector{<:GPSample}, table::Union{Nothing, AbstractDict}, kind::Symbol, output::AbstractString)
    kind == :M1 && return nothing
    return physics_vector(samples, table, output)
end

"""
    gp_score(fit::GPFit, samples::AbstractVector{<:GPSample}, physics::Union{Nothing, Vector{Float64}}, output::AbstractString, levels::AbstractVector{<:Real}) -> NamedTuple

Per run of `samples`: NLPD and coverage at each of `levels` (plan Sec. 6) of the fitted
model's predictions of `output`. Returns `rows` (run_id, n, nlpd, coverage...) and
`mean_nlpd`, the mean over runs of the per-run NLPD.
"""
function gp_score(
        fit::GPFit, samples::AbstractVector{<:GPSample}, physics::Union{Nothing, Vector{Float64}}, output::AbstractString,
        levels::AbstractVector{<:Real},
    )
    X = gp_input_matrix(samples, fit.inputs)
    y = gp_output(samples, output)
    p = predict_gp(fit, X, physics)
    rows = Vector{Any}[]
    for run in unique(s.run_id for s in samples)
        idx = findall(s -> s.run_id == run, samples)
        push!(rows, vcat(Any[run, length(idx), nlpd(y[idx], p.mean[idx], p.sd[idx])], [coverage(y[idx], p.mean[idx], p.sd[idx], c) for c in levels]))
    end
    return (; rows, mean_nlpd = sum(r[3] for r in rows) / length(rows))
end

"""
    gp_fit_once(settings::NamedTuple, inputs_used::AbstractVector{<:AbstractString}, m::Integer, fitting::AbstractVector{<:GPSample}, physics_table::Union{Nothing, AbstractDict}, rng::StableRNG) -> NamedTuple

Thin `fitting` to `samples_per_cycle` per cycle, draw `m` inducing rows from the thinned
samples and the optimiser's restart points (all from `rng`, in that order) and fit the configured model with inputs
`inputs_used`. Returns `fit`, the `thinned` samples and the `inducing` indices.
"""
function gp_fit_once(
        settings::NamedTuple, inputs_used::AbstractVector{<:AbstractString}, m::Integer, fitting::AbstractVector{<:GPSample},
        physics_table::Union{Nothing, AbstractDict}, rng::StableRNG,
    )
    thinned = thin_samples(fitting, settings.model["samples_per_cycle"], rng)
    m <= length(thinned) || throw(ArgumentError("$m inducing inputs asked, $(length(thinned)) fitting samples"))
    inducing = sort!(CO2CaptureAdsorptionModels.shuffled_indices(length(thinned), rng)[1:m])
    output = settings.model["output"]
    X = gp_input_matrix(thinned, inputs_used)
    f = gp_physics(thinned, physics_table, settings.kind, output)
    fit = fit_gp(settings.kind, inputs_used, X, f, gp_output(thinned, output), inducing, settings.fit, rng)
    return (; fit, thinned, inducing)
end

"""
    gp_csv(header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> String

CSV text with `header` and one line per row (values written with `string`).
"""
gp_csv(header::AbstractVector{<:AbstractString}, rows::AbstractVector) =
    join(vcat([join(header, ",")], [join(string.(r), ",") for r in rows]), "\n") * "\n"

"""
    gp_fit_record(fit::GPFit, settings::NamedTuple, seconds::Real) -> Dict{String, Any}

The TOML record of a fit: model, output, inputs, standardisation, the unconstrained and
named parameters (beta_2 in the output's units, as kennedy2001's; also standardised), the
optimiser's outcome, the rho criterion (M3, M4), the jitter and the
fit time in s.
"""
function gp_fit_record(fit::GPFit, settings::NamedTuple, seconds::Real)
    p, s = fit.parameters, fit.standardisation
    record = Dict{String, Any}(
        "kind" => string(fit.kind), "output" => settings.model["output"], "inputs" => fit.inputs, "jitter" => fit.jitter,
        "params" => fit.params, "noise_variance" => p.sigma2, "rho" => p.rho, "beta_2" => (1 - p.rho) * s.y_mean + s.y_std * p.beta_2,
        "beta_2_standardised" => p.beta_2,
        "x_mean" => s.x_mean, "x_std" => s.x_std, "y_mean" => s.y_mean, "y_std" => s.y_std, "converged" => fit.converged,
        "iterations" => fit.iterations, "gradient_norm" => fit.gradient_norm,
        "start_bounds" => [isfinite(b) ? b : "-Inf" for b in fit.start_bounds], "best_start" => fit.best_start, "fit_seconds" => Float64(seconds),
        "inducing" => length(fit.inducing), "samples" => size(fit.Z, 1),
    )
    if fit.rho_criterion !== nothing
        c = fit.rho_criterion
        record["rho_criterion"] = Dict{String, Any}(
            "rho_in_flat" => c.rho_in_flat, "not_maximum" => c.not_maximum, "se_rho" => isnan(c.se_rho) ? "NaN" : c.se_rho,
            "poorly_determined" => c.poorly_determined, "fixed" => c.fixed,
        )
    end
    return record
end

"""
    domain_samples(samples::AbstractVector{<:GPSample}, domain::Tuple{Real, Real}) -> NamedTuple

The samples with domain[1] <= y_feed <= domain[2] (`kept`), the numbers left out
`below` and `above` the domain, and the runs that lost samples at each end
(`runs_below`, `runs_above`, sorted).
"""
function domain_samples(samples::AbstractVector{<:GPSample}, domain::Tuple{Real, Real})
    low = filter(s -> s.y_feed < domain[1], samples)
    high = filter(s -> s.y_feed > domain[2], samples)
    kept = filter(s -> domain[1] <= s.y_feed <= domain[2], samples)
    return (;
        kept, below = length(low), above = length(high),
        runs_below = sort!(unique(s.run_id for s in low)), runs_above = sort!(unique(s.run_id for s in high)),
    )
end

"""
    restore_fit_run(directory::AbstractString, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> NamedTuple

The fit of the gp_fit run `directory`, restored with `restore_gp_fit` from its
`fit.toml`, the samples of `samples.csv` (in their order) and the inducing rows of
`inducing.csv`. Returns `fit`, the fit's `settings` and `runs` (from its own config) and
its fitting samples `training`. The paths of the fit's config are resolved by `gp_path`
with `results_root`.
"""
function restore_fit_run(directory::AbstractString, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    settings = gp_fit_settings(config)
    record = TOML.parsefile(joinpath(directory, "fit.toml"))
    runs = gp_launch_runs(settings.inputs, repository; results_root)
    stems = settings.model["fit_runs"] == "fitting" ? runs.fitting : union(runs.fitting, runs.validation)
    pool = Dict((s.run_id, s.cycle, s.point) => s for s in gp_run_samples(runs.infos, stems))
    keys_of = function (name::AbstractString)
        lines = split(chomp(read(joinpath(directory, name), String)), '\n')
        lines[1] == "run_id,cycle,point" || throw(ArgumentError("$name: unexpected header $(lines[1])"))
        return map(lines[2:end]) do line
            f = split(line, ',')
            (String(f[1]), parse(Int, f[2]), parse(Int, f[3]))
        end
    end
    sample_keys = keys_of("samples.csv")
    missing_key = findfirst(k -> !haskey(pool, k), sample_keys)
    missing_key === nothing || throw(ArgumentError("$directory: sample $(sample_keys[missing_key]) is not among the fit's runs"))
    training = [pool[k] for k in sample_keys]
    position = Dict(k => i for (i, k) in enumerate(sample_keys))
    inducing = [position[k] for k in keys_of("inducing.csv")]
    kind = Symbol(record["kind"])
    inputs = String.(record["inputs"])
    output = record["output"]
    table = kind == :M1 ? nothing : read_physics(gp_path(settings.inputs["physics"], repository; results_root), settings.inputs["state_source"])
    s = GPStandardisation(Float64.(record["x_mean"]), Float64.(record["x_std"]), Float64(record["y_mean"]), Float64(record["y_std"]))
    criterion = nothing
    if haskey(record, "rho_criterion")
        c = record["rho_criterion"]
        se = c["se_rho"] == "NaN" ? NaN : Float64(c["se_rho"])
        criterion = (; rho_in_flat = Float64(c["rho_in_flat"]), not_maximum = c["not_maximum"], se_rho = se, poorly_determined = c["poorly_determined"], fixed = c["fixed"])
    end
    bounds = [b == "-Inf" ? -Inf : Float64(b) for b in record["start_bounds"]]
    fit = restore_gp_fit(
        kind, inputs, s, Float64.(record["params"]), Float64(record["jitter"]), gp_input_matrix(training, inputs),
        gp_physics(training, table, kind, output), gp_output(training, output), inducing;
        converged = record["converged"], iterations = record["iterations"], gradient_norm = Float64(record["gradient_norm"]),
        start_bounds = bounds, best_start = record["best_start"], rho_criterion = criterion,
    )
    return (; fit, settings, runs, training, table)
end

"""
    test_samples(runs::NamedTuple) -> Vector

Every admissible, non-warm-up point (`gp_samples`) of the split's test runs, not thinned.
"""
test_samples(runs::NamedTuple) = gp_run_samples(runs.infos, runs.test)
