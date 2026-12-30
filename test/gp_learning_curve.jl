# Test list 4 of docs/plans/pse-gaussian-processes.md, Sec. 11.4: the learning curves (plan
# Sec. 7, question 4 (b)): the learning sets (LC1-LC3), the base set and n = 0 (LC4), the
# scored samples (LC5), fit_gp from a given start (LC6), the warm-start switch (LC7), the
# inducing inputs (LC8), the measures (LC9), the smoke run (LC10) and the config checks
# (LC11), the extra cold start: which fit is kept (LC13) and the smoke run with it (LC14). The subsets themselves (run_orders, learning_curve_cycles) are tested by GD11.
# Test list 8 (Sec. 11.8): an M2 smoke run with a W19 physics batch (PB5). Test list 10
# (Sec. 11.10): an M3 smoke run reading its results/ inputs from the results root (RR7).
# Test list 14 (Sec. 11.14): the training, test and base samples under no correction (NC9).
# Nothing in the repository changes; runs write under mktempdir().
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using Test
using TOML

@isdefined(gp_point_row) || include("gp_helpers.jl")
@isdefined(gp_settings) || include("gp_sparse_helpers.jl")
@isdefined(gm_fixture) || include("gp_experiment_helpers.jl")
@isdefined(rr_results_root) || include("gp_results_root_helpers.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))

if !@isdefined(LC_RUNS)
    const LC_RUNS = Dict{String, Any}()
    # Outputs that record time or the machine: left out of the byte comparison of LC10.
    const LC_TIMED_OUTPUTS = ("provenance.toml", "timing.csv")
    const LC_OUTPUTS = (
        "config.toml", "provenance.toml", "nominal.toml", "samples.csv", "inducing.csv", "plant_samples.csv", "orders.toml",
        "curve.csv", "runs.csv", "fits.toml", "summary.toml", "timing.csv",
    )
end

"""
    lc_sandbox() -> Module

A module holding `experiments/gp_learning_curve.jl` (and the shared GP experiment code it
includes), for calling its functions.
"""
function lc_sandbox()
    sandbox = Module(gensym(:gp_learning_curve))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "gp_learning_curve.jl"))
    return sandbox
end

"""
    lc_call(sandbox::Module, name::Symbol, args::Any...) -> Any

Call the function `name` of `sandbox` with `args`.
"""
lc_call(sandbox::Module, name::Symbol, args::Any...) = Base.invokelatest(Base.invokelatest(getglobal, sandbox, name), args...)

"""
    lc_rows(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file `path`, keyed by column.
"""
function lc_rows(path::AbstractString)
    lines = readlines(path)
    header = split(lines[1], ',')
    return [Dict(String(h) => String(v) for (h, v) in zip(header, split(line, ','))) for line in lines[2:end]]
end

"""
    lc_keys(samples::AbstractVector) -> Vector{Tuple{String, Int, Int}}

The (run_id, cycle, point) keys of `samples`.
"""
lc_keys(samples::AbstractVector) = [(s.run_id, s.cycle, s.point) for s in samples]

"""
    lc_csv_keys(path::AbstractString; plant::Union{Nothing, AbstractString} = nothing) -> Vector{Tuple{String, Int, Int}}

The sample keys of a run_id,cycle,point file (or of the rows of `plant` in plant_samples.csv).
"""
function lc_csv_keys(path::AbstractString; plant::Union{Nothing, AbstractString} = nothing)
    rows = lc_rows(path)
    plant === nothing || filter!(r -> r["plant"] == plant, rows)
    return [(r["run_id"], parse(Int, r["cycle"]), parse(Int, r["point"])) for r in rows]
end

"""
    lc_threads!(config::AbstractDict) -> AbstractDict

`config` with `[execution] julia_threads` set to this process's thread count.
"""
lc_threads!(config::AbstractDict) = (config["execution"]["julia_threads"] = Threads.nthreads(); config)

"""
    lc_smoke(name::AbstractString; change::Function = identity, fixture_parent::Union{Nothing, AbstractString} = nothing) -> String

The run directory of the smoke run `name` (made once per process under a temporary
directory): the committed smoke config changed by `change`, on the fixture of `lc_fixture`
under its own directory or, if given, under `fixture_parent` (so that two runs read the
same fixture paths and differ only in their results root).
"""
function lc_smoke(name::AbstractString; change::Function = identity, fixture_parent::Union{Nothing, AbstractString} = nothing)
    haskey(LC_RUNS, name) && return LC_RUNS[name]
    parent = mktempdir()
    fixture = (p::AbstractString) -> lc_fixture(fixture_parent === nothing ? p : fixture_parent)
    LC_RUNS[name] = gm_smoke("gp_learning_curve.jl", "learning_smoke.toml", parent; fixture, change = c -> change(lc_threads!(c)))
    return LC_RUNS[name]
end

"""
    lc_smoke_config(parent::AbstractString) -> Dict{String, Any}

The committed smoke config with the fixture of `lc_fixture` under `parent` substituted.
"""
function lc_smoke_config(parent::AbstractString)
    config = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "gp", "learning_smoke.toml"))
    merge!(config["inputs"], lc_fixture(parent))
    return lc_threads!(config)
end

"""
    lc_rebuild(sandbox::Module, dir::AbstractString, plant::AbstractString, order::Integer, n::Integer) -> NamedTuple

The learning set of the point (plant, order, n) of the run `dir`, rebuilt from the run's
files: the nominal samples of samples.csv, the plant's thinned samples of
plant_samples.csv and its run order of orders.toml. Also returns the run's `settings`,
`runs`, the nominal samples `base` and the nominal `inducing` rows.
"""
function lc_rebuild(sandbox::Module, dir::AbstractString, plant::AbstractString, order::Integer, n::Integer)
    config = TOML.parsefile(joinpath(dir, "config.toml"))
    settings = lc_call(sandbox, :learning_settings, config)
    runs = lc_call(sandbox, :gp_launch_runs, settings.inputs, "/")
    pool = Dict(k => s for (k, s) in zip(lc_keys(lc_call(sandbox, :gp_run_samples, runs.infos, union(runs.fitting, runs.validation))), lc_call(sandbox, :gp_run_samples, runs.infos, union(runs.fitting, runs.validation))))
    base_keys = lc_csv_keys(joinpath(dir, "samples.csv"))
    base = [pool[k] for k in base_keys]
    position = Dict(k => i for (i, k) in enumerate(base_keys))
    inducing = [position[k] for k in lc_csv_keys(joinpath(dir, "inducing.csv"))]
    thinned = [pool[k] for k in lc_csv_keys(joinpath(dir, "plant_samples.csv"); plant)]
    orders = TOML.parsefile(joinpath(dir, "orders.toml"))[plant]
    samples = lc_call(sandbox, :learning_set, base, thinned, String.(orders[order]), n)
    return (; settings, runs, base, inducing, samples)
end

"""
    lc_fit_entry(dir::AbstractString, plant::AbstractString, order::Integer, n::Integer) -> Dict{String, Any}

The entry of fits.toml for the point (plant, order, n).
"""
function lc_fit_entry(dir::AbstractString, plant::AbstractString, order::Integer, n::Integer)
    fits = TOML.parsefile(joinpath(dir, "fits.toml"))["fits"]
    return only(filter(f -> f["plant"] == plant && f["order"] == order && f["n"] == n, fits))
end

const LC_RUN = (r::AbstractString) -> "mpc_training_$(r)_1ec2d8c"

@testset "LC1: the learning set is the nominal samples followed by the plant's at learning_curve_cycles [plan Sec. 7, question 4 (b)]" begin
    sandbox = lc_sandbox()
    base = [gp_sample("n1", 3, 2), gp_sample("n2", 4, 1)]
    # Three runs of four cycles, one sample per cycle, listed out of order.
    thinned = [gp_sample(r, c, c + 1) for r in ("c", "a", "b") for c in (4, 2, 1, 3)]
    order = ["b", "c", "a"]
    set = (n::Integer) -> lc_keys(lc_call(sandbox, :learning_set, base, thinned, order, n))
    nominal = [("n1", 3, 2), ("n2", 4, 1)]
    @test set(0) == nominal
    @test set(1) == vcat(nominal, [("b", 1, 2)])
    @test set(10) == vcat(
        nominal, [("b", 1, 2), ("b", 2, 3), ("b", 3, 4), ("b", 4, 5), ("c", 1, 2), ("c", 2, 3), ("c", 3, 4), ("c", 4, 5), ("a", 1, 2), ("a", 2, 3)],
    )
    @test set(12) == vcat(
        nominal,
        [("b", 1, 2), ("b", 2, 3), ("b", 3, 4), ("b", 4, 5), ("c", 1, 2), ("c", 2, 3), ("c", 3, 4), ("c", 4, 5), ("a", 1, 2), ("a", 2, 3), ("a", 3, 4), ("a", 4, 5)],
    )
    # More cycles than the plant's thinned samples: refused, naming both counts.
    message = try
        lc_call(sandbox, :learning_set, base, thinned, order, 13)
        ""
    catch err
        err isa ArgumentError ? err.msg : rethrow()
    end
    @test occursin("13", message) && occursin("12", message)
    # Two samples of one cycle: the plant's samples are not thinned to one per cycle.
    @test_throws ArgumentError lc_call(sandbox, :learning_set, base, vcat(thinned, [gp_sample("a", 1, 5)]), order, 1)
end

@testset "LC2: each (run, cycle) keeps one point at every n and order; the sets of one order are nested [plan question 4 (b)]" begin
    sandbox = lc_sandbox()
    mktempdir() do parent
        config = lc_smoke_config(parent)
        settings = lc_call(sandbox, :learning_settings, config)
        runs = lc_call(sandbox, :gp_launch_runs, settings.inputs, "/")
        base = lc_call(sandbox, :gp_run_samples, filter(i -> i.plant == "nominal", runs.infos), union(runs.fitting, runs.validation))
        plants = [lc_call(sandbox, :learning_plant, runs, p) for p in settings.plants]
        plans = lc_call(sandbox, :learning_plans, plants, settings, StableRNG(3))
        tasks = lc_call(sandbox, :learning_tasks, base, plans, settings.sizes)
        @test length(tasks) == length(settings.plants) * settings.orders * count(>(0), settings.sizes)
        for p in settings.plants
            mine = filter(t -> t.plant == p, tasks)
            point = Dict{Tuple{String, Int}, Int}()
            for t in mine
                @test lc_keys(t.samples[1:length(base)]) == lc_keys(base)
                @test length(t.samples) == length(base) + t.n
                for s in t.samples[(length(base) + 1):end]
                    @test get!(point, (s.run_id, s.cycle), s.point) == s.point
                end
            end
            for o in 1:settings.orders
                sets = [Set(lc_keys(t.samples)) for t in sort(filter(t -> t.order == o, mine); by = t -> t.n)]
                @test all(issubset(sets[k], sets[k + 1]) for k in 1:(length(sets) - 1))
            end
        end
    end
end

@testset "LC3: only the plant's training runs feed its sets, ordered by run_orders; a plant without training or test runs is refused [plan question 4 (b)]" begin
    sandbox = lc_sandbox()
    mktempdir() do parent
        config = lc_smoke_config(parent)
        settings = lc_call(sandbox, :learning_settings, config)
        runs = lc_call(sandbox, :gp_launch_runs, settings.inputs, "/")
        mild = lc_call(sandbox, :learning_plant, runs, "mild1")
        @test mild.run_ids == LC_RUN.(["r3", "r4", "r5"])
        @test Set(s.run_id for s in mild.training) == Set(LC_RUN.(["r3", "r4", "r5"]))
        @test Set(s.run_id for s in mild.test) == Set(LC_RUN.(["r9", "r10"]))
        plans = lc_call(sandbox, :learning_plans, [mild], settings, StableRNG(4))
        @test all(sort(o) == mild.run_ids for o in only(plans).orders)
        @test length(only(plans).orders) == settings.orders && allunique(only(plans).orders)
        @test Set(s.run_id for s in only(plans).thinned) == Set(mild.run_ids)
        @test_throws ArgumentError lc_call(sandbox, :learning_plant, runs, "mild2")
        @test_throws ArgumentError lc_call(sandbox, :learning_plant, (; runs..., test = Set{String}()), "mild1")
    end
end

@testset "LC4: the base set is the nominal training runs, thinned; the n = 0 rows are the nominal fit, identical across orders, with no refit [plan Sec. 7]" begin
    dir = lc_smoke("warm")
    keys = lc_csv_keys(joinpath(dir, "samples.csv"))
    # Two nominal training runs of 10 non-warm-up cycles, one sample per cycle.
    @test length(keys) == 20
    @test Set(k[1] for k in keys) == Set(LC_RUN.(["r1", "r2"]))
    @test length(unique((k[1], k[2]) for k in keys)) == 20
    curve = lc_rows(joinpath(dir, "curve.csv"))
    for p in ("mild1", "severe1")
        zero_rows = [delete!(copy(r), "order") for r in curve if r["plant"] == p && r["n"] == "0"]
        @test length(zero_rows) == 2 && zero_rows[1] == zero_rows[2]
    end
    fits = TOML.parsefile(joinpath(dir, "fits.toml"))["fits"]
    @test length(fits) == 8 && all(f -> f["n"] > 0, fits)
end

@testset "LC5: the scored samples are the plant's test points with 0.12 <= y_feed <= 0.15, the rest counted at each end [plan Secs. 6, 7]" begin
    dir = lc_smoke("warm")
    summary = TOML.parsefile(joinpath(dir, "summary.toml"))
    # mild1: r9 loses point 1 (0.115) of each of 10 cycles and keeps 0.12; r10 loses points
    # 4, 5 (0.155, 0.16) and keeps 0.15. severe1: r11 entirely inside.
    @test summary["excluded"]["mild1"] == Dict("below" => 10, "above" => 20, "runs_below" => [LC_RUN("r9")], "runs_above" => [LC_RUN("r10")])
    @test summary["excluded"]["severe1"] == Dict("below" => 0, "above" => 0, "runs_below" => String[], "runs_above" => String[])
    curve = lc_rows(joinpath(dir, "curve.csv"))
    @test all(r -> r["scored_samples"] == "70" && r["scored_runs"] == "2", filter(r -> r["plant"] == "mild1", curve))
    @test all(r -> r["scored_samples"] == "50" && r["scored_runs"] == "1", filter(r -> r["plant"] == "severe1", curve))
    runs = lc_rows(joinpath(dir, "runs.csv"))
    @test Set(r["run_id"] for r in runs if r["plant"] == "mild1") == Set(LC_RUN.(["r9", "r10"]))
    @test all(r -> r["n_scored"] == (r["run_id"] == LC_RUN("r9") ? "40" : "30"), filter(r -> r["plant"] == "mild1", runs))
end

@testset "LC6: fit_gp from a given start: the start itself at iterations = 0, unchanged when the start is the initial values, a wrong length refused [construction; D029]" begin
    rng = StableRNG(61)
    n = 40
    X = hcat(40 .+ 70 .* rand(rng, n), 33_000 .+ 40_000 .* rand(rng, n))
    y = 0.9 .+ 0.001 .* (X[:, 1] .- 75) .+ 0.002 .* randn(rng, n)
    inducing = [2, 9, 17, 25, 33]
    settings = gp_settings(; iterations = 0)
    start = CO2CaptureAdsorptionModels.gp_initial_params(:M1, 2, settings.initial) .+ [0.3, -0.2, 0.1, -0.4]
    @test fit_gp(:M1, ["t_ads_s", "P_I_Pa"], X, nothing, y, inducing, settings, StableRNG(1); start).params == start
    several = (; gp_settings(; iterations = 100)..., restarts = 2)
    initial = CO2CaptureAdsorptionModels.gp_initial_params(:M1, 2, several.initial)
    a = fit_gp(:M1, ["t_ads_s", "P_I_Pa"], X, nothing, y, inducing, several, StableRNG(7))
    b = fit_gp(:M1, ["t_ads_s", "P_I_Pa"], X, nothing, y, inducing, several, StableRNG(7); start = initial)
    @test a.params == b.params && a.start_bounds == b.start_bounds
    @test_throws ArgumentError fit_gp(:M1, ["t_ads_s", "P_I_Pa"], X, nothing, y, inducing, settings, StableRNG(1); start = start[1:3])
end

@testset "LC7: a point's fit is fit_gp from the nominal parameters when warm, from the initial values when cold [plan question 4 (b), Sec. 7]" begin
    sandbox = lc_sandbox()
    for (name, warm) in (("warm", true), ("cold", false))
        dir = lc_smoke(name; change = c -> (c["learning"]["warm_start"] = warm; c))
        r = lc_rebuild(sandbox, dir, "severe1", 2, 20)
        entry = lc_fit_entry(dir, "severe1", 2, 20)
        nominal = Float64.(TOML.parsefile(joinpath(dir, "nominal.toml"))["params"])
        inputs = r.settings.model["inputs"]
        X, y = gp_input_matrix(r.samples, inputs), gp_output(r.samples, r.settings.model["output"])
        refit = (start::Union{Nothing, AbstractVector{<:Real}}) ->
        fit_gp(:M1, inputs, X, nothing, y, r.inducing, r.settings.point_fit, StableRNG(entry["seed"]); start).params
        warm_params, cold_params = refit(nominal), refit(nothing)
        @test warm_params != cold_params
        @test Float64.(entry["params"]) == (warm ? warm_params : cold_params)
    end
end

@testset "LC8: every point's inducing rows are the nominal fit's, holding the nominal inducing samples [plan Sec. 7, decided 2026-12-24]" begin
    sandbox = lc_sandbox()
    dir = lc_smoke("warm")
    r = lc_rebuild(sandbox, dir, "mild1", 1, 20)
    fits = TOML.parsefile(joinpath(dir, "fits.toml"))["fits"]
    @test all(f -> f["inducing"] == r.inducing, fits)
    @test lc_keys(r.samples[r.inducing]) == lc_csv_keys(joinpath(dir, "inducing.csv"))
end

@testset "LC9: the n = 0 row equals the nominal fit restored from its files and scored directly [plan Sec. 7, decided 2026-12-24; plan Sec. 6]" begin
    sandbox = lc_sandbox()
    dir = lc_smoke("warm")
    r = lc_rebuild(sandbox, dir, "mild1", 1, 0)
    record = TOML.parsefile(joinpath(dir, "nominal.toml"))
    inputs, output = String.(record["inputs"]), record["output"]
    s = GPStandardisation(Float64.(record["x_mean"]), Float64.(record["x_std"]), Float64(record["y_mean"]), Float64(record["y_std"]))
    fit = restore_gp_fit(
        :M1, inputs, s, Float64.(record["params"]), Float64(record["jitter"]), gp_input_matrix(r.base, inputs), nothing, gp_output(r.base, output), r.inducing;
        converged = record["converged"], iterations = record["iterations"], gradient_norm = Float64(record["gradient_norm"]),
        start_bounds = [0.0], best_start = 1, rho_criterion = nothing,
    )
    scored = filter(x -> 0.12 <= x.y_feed <= 0.15, lc_call(sandbox, :gp_run_samples, r.runs.infos, r.runs.test))
    filter!(x -> x.run_id in LC_RUN.(["r9", "r10"]), scored)
    yt = gp_output(scored, output)
    p = predict_gp(fit, gp_input_matrix(scored, inputs), nothing)
    per_run = [findall(x -> x.run_id == id, scored) for id in LC_RUN.(["r9", "r10"])]
    levels = r.settings.coverage_levels
    row = only(filter(x -> x["plant"] == "mild1" && x["order"] == "1" && x["n"] == "0", lc_rows(joinpath(dir, "curve.csv"))))
    value = (name::AbstractString) -> parse(Float64, row[name])
    # Same predictions; 1e-12 allows only for the order of summation.
    @test isapprox(value("mean_nlpd"), sum(nlpd(yt[i], p.mean[i], p.sd[i]) for i in per_run) / 2; rtol = 1.0e-12)
    @test isapprox(value("rmse"), sqrt(sum(abs2, p.mean .- yt) / length(yt)); rtol = 1.0e-12)
    @test isapprox(value("mean_error"), sum(p.mean .- yt) / length(yt); rtol = 1.0e-12)
    for c in levels
        @test isapprox(value("coverage_$(c)"), sum(coverage(yt[i], p.mean[i], p.sd[i], c) for i in per_run) / 2; rtol = 1.0e-12)
    end
end

@testset "LC10: the smoke run writes every output with one row per point, repository unchanged, byte-identical in a second root [experiments rule]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    before = smoke_repository_files(repository)
    first = lc_smoke("warm")
    # The second run reads the first run's fixture, so only the results root differs.
    second = lc_smoke("warm, second root"; fixture_parent = dirname(dirname(first)))
    after = smoke_repository_files(repository)
    @test before == after
    for file in LC_OUTPUTS
        @test isfile(joinpath(first, file))
    end
    curve = lc_rows(joinpath(first, "curve.csv"))
    # 2 plants x 2 orders x sizes (0, 5, 20).
    @test length(curve) == 12
    @test Set((r["plant"], r["order"], r["n"]) for r in curve) == Set((p, o, n) for p in ("mild1", "severe1") for o in ("1", "2") for n in ("0", "5", "20"))
    @test all(r -> parse(Int, r["samples"]) == 20 + parse(Int, r["n"]), curve)
    # mild1 has 2 test runs, severe1 1: (2 + 1) x 2 orders x 3 sizes.
    @test length(lc_rows(joinpath(first, "runs.csv"))) == 18
    for file in readdir(first)
        file in LC_TIMED_OUTPUTS && continue
        @test read(joinpath(first, file)) == read(joinpath(second, file))
    end
    @test sort(readdir(first)) == sort(readdir(second))
end

@testset "LC11: the [learning] table and the model's runs are checked; unknown and missing entries refused [plan question 4 (b)]" begin
    sandbox = lc_sandbox()
    mktempdir() do parent
        good = lc_smoke_config(parent)
        settings = lc_call(sandbox, :learning_settings, good)
        # The refits take [learning] restarts; everything else, and the nominal fit, [fit].
        @test settings.point_fit.restarts == good["learning"]["restarts"] && settings.fit.restarts == good["fit"]["restarts"]
        @test settings.point_fit == (; settings.fit..., restarts = good["learning"]["restarts"])
        @test settings.cold_start == good["learning"]["cold_start"]
        both = deepcopy(good)
        both["learning"]["warm_start"], both["learning"]["cold_start"] = true, true
        @test lc_call(sandbox, :learning_settings, both).cold_start
        bad = Function[
            c -> c["learning"]["plants"] = String[],
            c -> c["learning"]["plants"] = ["mild1", "mild1"],
            c -> c["learning"]["plants"] = ["nominal"],
            c -> c["learning"]["sizes"] = [5, 20],
            c -> c["learning"]["sizes"] = [0, 20, 20],
            c -> c["learning"]["sizes"] = [0, 2.5],
            c -> c["learning"]["orders"] = 0,
            c -> c["learning"]["warm_start"] = "yes",
            c -> c["learning"]["cold_start"] = "yes",
            c -> (c["learning"]["warm_start"] = false; c["learning"]["cold_start"] = true),
            c -> delete!(c["learning"], "cold_start"),
            c -> c["learning"]["restarts"] = 0,
            c -> c["learning"]["domain"] = [0.15, 0.12],
            c -> c["model"]["fit_runs"] = "fitting",
            c -> c["model"]["score_runs"] = "validation",
            c -> c["model"]["samples_per_cycle"] = 2,
            c -> c["learning"]["extra"] = 1,
            c -> delete!(c["learning"], "orders"),
            c -> delete!(c, "learning"),
        ]
        for change in bad
            config = deepcopy(good)
            change(config)
            @test_throws ArgumentError lc_call(sandbox, :learning_settings, config)
        end
    end
end

@testset "LC13: with cold_start the refit with the higher final bound is kept, whichever start it came from; a tie keeps the warm one [plan Sec. 7, decided 2026-12-26]" begin
    sandbox = lc_sandbox()
    rng = StableRNG(131)
    n = 40
    X = hcat(40 .+ 70 .* rand(rng, n), 33_000 .+ 40_000 .* rand(rng, n))
    y = 0.9 .+ 0.001 .* (X[:, 1] .- 75) .+ 0.002 .* randn(rng, n)
    inducing = [2, 9, 17, 25, 33]
    settings = gp_settings(; iterations = 0)
    initial = CO2CaptureAdsorptionModels.gp_initial_params(:M1, 2, settings.initial)
    # iterations = 0: each fit stays at its start, so the two bounds differ by construction.
    fit_at = (start::AbstractVector{<:Real}) -> fit_gp(:M1, ["t_ads_s", "P_I_Pa"], X, nothing, y, inducing, settings, StableRNG(1); start)
    a, b = fit_at(initial), fit_at(initial .+ [0.8, -0.6, 0.5, 1.5])
    bound = (f::GPFit) -> f.start_bounds[f.best_start]
    @test bound(a) != bound(b)
    high, low = bound(a) > bound(b) ? (a, b) : (b, a)
    for (warm, cold, kept) in ((high, low, "warm"), (low, high, "cold"))
        choice = lc_call(sandbox, :learning_keep, warm, cold)
        @test choice.fit === high && choice.kept == kept
        @test choice.warm_bound == bound(warm) && choice.cold_bound == bound(cold)
    end
    tie = lc_call(sandbox, :learning_keep, a, fit_at(initial))
    @test tie.fit === a && tie.kept == "warm"
end

@testset "LC14: the smoke run with cold_start: both bounds as fit_gp from the nominal parameters and from the initial values, the higher one's fit kept and its bound in curve.csv; none without cold_start [plan Sec. 7, decided 2026-12-26]" begin
    sandbox = lc_sandbox()
    dir = lc_smoke("warm and cold"; change = c -> (c["learning"]["warm_start"] = true; c["learning"]["cold_start"] = true; c))
    nominal = Float64.(TOML.parsefile(joinpath(dir, "nominal.toml"))["params"])
    curve = lc_rows(joinpath(dir, "curve.csv"))
    fits = TOML.parsefile(joinpath(dir, "fits.toml"))["fits"]
    # 2 plants x 2 orders x sizes 5 and 20.
    @test length(fits) == 8
    for entry in fits
        r = lc_rebuild(sandbox, dir, entry["plant"], entry["order"], entry["n"])
        inputs = r.settings.model["inputs"]
        X, y = gp_input_matrix(r.samples, inputs), gp_output(r.samples, r.settings.model["output"])
        refit = (start::Union{Nothing, AbstractVector{<:Real}}) ->
        fit_gp(:M1, inputs, X, nothing, y, r.inducing, r.settings.point_fit, StableRNG(entry["seed"]); start)
        warm, cold = refit(nominal), refit(nothing)
        warm_bound, cold_bound = warm.start_bounds[warm.best_start], cold.start_bounds[cold.best_start]
        @test entry["warm_bound"] == warm_bound && entry["cold_bound"] == cold_bound
        @test entry["kept"] == (cold_bound > warm_bound ? "cold" : "warm")
        @test Float64.(entry["params"]) == (cold_bound > warm_bound ? cold.params : warm.params)
        row = only(filter(c -> c["plant"] == entry["plant"] && c["order"] == string(entry["order"]) && c["n"] == string(entry["n"]), curve))
        @test parse(Float64, row["bound"]) == max(warm_bound, cold_bound)
    end
    without = TOML.parsefile(joinpath(lc_smoke("warm"), "fits.toml"))["fits"]
    @test all(f -> !any(k -> haskey(f, k), ("warm_bound", "cold_bound", "kept")), without)
end

@testset "PB5: an M2 learning-curve smoke run with [inputs] physics = a W19 batch writes the same outputs as with the members' predictions.csv concatenated, config, provenance and timing apart [PSE GP plan test list 8, PB5]" begin
    mktempdir() do parent
        launch = lc_fixture(parent)
        physics = pb_physics(parent, launch)
        run = function (name::AbstractString, inputs::AbstractDict)
            change = (c::AbstractDict) -> (c["model"]["kind"] = "M2"; merge!(c["inputs"], inputs); lc_threads!(c))
            return gm_smoke("gp_learning_curve.jl", "learning_smoke.toml", mkpath(joinpath(parent, name)); fixture = _ -> launch, change)
        end
        batch = run("batch", Dict("physics" => physics.batch, "physics_runs_root" => physics.runs_root))
        csv = run("csv", Dict("physics" => physics.csv))
        @test sort(readdir(batch)) == sort(readdir(csv)) == sort(collect(LC_OUTPUTS))
        for file in LC_OUTPUTS
            (file in LC_TIMED_OUTPUTS || file == "config.toml") && continue
            @test read(joinpath(batch, file)) == read(joinpath(csv, file))
        end
        @test TOML.parsefile(joinpath(batch, "nominal.toml"))["kind"] == "M2"
    end
end

@testset "RR7: an M3 learning-curve smoke run whose launch inputs and physics batch are relative results/ paths reads them from RESULTS_ROOT, writes its run there and writes outputs byte-identical to the absolute-path run, wall-clock entries apart [PSE GP plan test list 10, RR7]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    mktempdir() do parent
        results = rr_results_root(parent)
        launch = lc_fixture(mkpath(joinpath(results, "launch")))
        physics = pb_physics(mkpath(joinpath(results, "physics")), launch)
        absolute = merge(launch, Dict("physics" => physics.batch, "physics_runs_root" => physics.runs_root))
        relative = Dict(k => rr_relative(v, results) for (k, v) in absolute)
        @test all(rr_absent, values(relative))
        m3 = (c::AbstractDict) -> (c["model"]["kind"] = "M3"; lc_threads!(c))
        with_absolute = gm_smoke("gp_learning_curve.jl", "learning_smoke.toml", mkpath(joinpath(parent, "absolute")); fixture = _ -> absolute, change = m3)
        config = m3(TOML.parsefile(joinpath(repository, "experiments", "configs", "gp", "learning_smoke.toml")))
        merge!(config["inputs"], relative)
        path = rr_write(joinpath(parent, "relative", "learning_smoke.toml"), config)
        with_relative = rr_run("gp_learning_curve.jl", path, results)
        @test dirname(with_relative) == results
        @test TOML.parsefile(joinpath(with_relative, "config.toml"))["inputs"] == TOML.parsefile(path)["inputs"]
        @test sort(readdir(with_relative)) == sort(readdir(with_absolute)) == sort(collect(LC_OUTPUTS))
        @test TOML.parsefile(joinpath(with_relative, "nominal.toml"))["kind"] == "M3"
        # LC_TIMED_OUTPUTS (provenance.toml, timing.csv) hold wall-clock entries; config.toml
        # holds the paths as given, checked above.
        for file in LC_OUTPUTS
            (file in LC_TIMED_OUTPUTS || file == "config.toml") && continue
            @test read(joinpath(with_relative, file)) == read(joinpath(with_absolute, file))
        end
    end
end

@testset "NC9: under no correction the learning curve's training and test samples (learning_plant) and its base samples (the nominal fit's standardisation) carry the table's state summaries bit for bit, every other field unchanged [PSE GP plan Sec. 11.14, NC9]" begin
    sandbox = lc_sandbox()
    mktempdir() do parent
        launch = lc_fixture(parent)
        recorded = nc_launch_samples(launch)
        csv = nc_w19_csv(joinpath(parent, "w19_no_correction.csv"), nc_rows(recorded))
        inputs = ["t_ads_s", "P_I_Pa", "tau_s", "y_feed", "N_bed_CO2_mol", "T_mean_K", "T_w_mean_K"]
        change = function (c::AbstractDict)
            c["inputs"]["physics"] = csv
            c["inputs"]["state_source"] = "no_correction"
            c["model"]["inputs"] = inputs
            return lc_threads!(c)
        end
        dir = gm_smoke("gp_learning_curve.jl", "learning_smoke.toml", mkpath(joinpath(parent, "learning")); fixture = _ -> launch, change)
        settings = lc_call(sandbox, :learning_settings, TOML.parsefile(joinpath(dir, "config.toml")))
        @test settings.inputs["state_source"] == "no_correction"
        runs = lc_call(sandbox, :gp_launch_runs, settings.inputs, "/")
        by_key = Dict(nc_key(s) => s for s in recorded)
        # Each plant's training and test samples: those of the recorded state, moved by the table.
        for plant in vcat("nominal", settings.plants)
            p = lc_call(sandbox, :learning_plant, runs, plant)
            for samples in (p.training, p.test)
                @test !isempty(samples)
                @test all(s -> nc_same(s, nc_moved(by_key[nc_key(s)])), samples)
            end
        end
        # The base samples: the nominal fit's standardisation is that of the moved samples of samples.csv.
        base_keys = lc_csv_keys(joinpath(dir, "samples.csv"))
        record = TOML.parsefile(joinpath(dir, "nominal.toml"))
        @test String.(record["inputs"]) == inputs && record["output"] == "Pu"
        standardisation = (samples::AbstractVector{<:GPSample}) ->
        CO2CaptureAdsorptionModels.gp_standardisation(gp_input_matrix(samples, inputs), gp_output(samples, "Pu"))
        s = standardisation([nc_moved(by_key[k]) for k in base_keys])
        @test Float64.(record["x_mean"]) == s.x_mean && Float64.(record["x_std"]) == s.x_std
        @test record["y_mean"] === s.y_mean && record["y_std"] === s.y_std
        # The recorded state gives another standardisation, so the check above can tell them apart.
        @test standardisation([by_key[k] for k in base_keys]).x_mean != s.x_mean
    end
end
