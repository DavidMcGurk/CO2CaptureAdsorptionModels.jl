# Test list 3 of docs/plans/pse-gaussian-processes.md, Sec. 11.3: the evaluation of a fit
# on the test runs (plan Sec. 6): a fit restored from its run directory (GV1), the
# evaluation samples and domain (GV2), the bins in y_feed (GV3), the errors per bin (GV4),
# the plant groups (GV5), the physics reference (GV6), the regions (GV7), the per-run
# calibration and its spread (GV8) and the smoke run (GV9); test list 8 (Sec. 11.8): a fit
# and an evaluation with a W19 physics batch (PB5); test list 10 (Sec. 11.10): an evaluation
# reading its results/ inputs from the results root in use (RR4); test list 14 (Sec. 11.14):
# fits and an evaluation with the state summaries of a no-correction W19 table (NC3-NC6) and
# an evaluation's state source against its fit's (NC8).
# Nothing in the repository changes; runs write under mktempdir().
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using Test
using TOML

@isdefined(gp_point_row) || include("gp_helpers.jl")
@isdefined(gp_settings) || include("gp_sparse_helpers.jl")
@isdefined(gm_fixture) || include("gp_experiment_helpers.jl")
@isdefined(rr_results_root) || include("gp_results_root_helpers.jl")

"""
    gv_sandbox() -> Module

A module holding `experiments/gp_evaluate.jl` (and the shared GP experiment code it
includes), for calling its functions.
"""
function gv_sandbox()
    sandbox = Module(gensym(:gp_evaluate))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "gp_evaluate.jl"))
    return sandbox
end

"""
    gv_call(sandbox::Module, name::Symbol, args::Any...) -> Any

Call the function `name` of `sandbox` with `args`.
"""
gv_call(sandbox::Module, name::Symbol, args::Any...) = Base.invokelatest(Base.invokelatest(getglobal, sandbox, name), args...)

const GV_GROUPS = Dict("nominal" => ["nominal"], "mild" => ["mild1", "mild2", "mild3", "mild4"], "severe" => ["severe1", "severe2", "severe3", "severe4"])

@testset "GV1: a fit restored from its parameters predicts as the fit in memory [construction; titsias2009, Eqs. (6), (10)]" begin
    rng = StableRNG(51)
    n = 50
    X = hcat(40 .+ 70 .* rand(rng, n), 33_000 .+ 40_000 .* rand(rng, n))
    y = 0.9 .+ 0.001 .* (X[:, 1] .- 75) .+ 0.002 .* randn(rng, n)
    f = 0.9 .* y .+ 0.01 .* sin.(X[:, 2] ./ 5000)
    Xtest = hcat(40 .+ 70 .* rand(rng, 20), 33_000 .+ 40_000 .* rand(rng, 20))
    ftest = 0.9 .* (0.9 .+ 0.001 .* (Xtest[:, 1] .- 75))
    for kind in (:M1, :M3)
        physics, physics_test = kind == :M1 ? (nothing, nothing) : (f, ftest)
        fit = fit_gp(kind, ["t_ads_s", "P_I_Pa"], X, physics, y, [3, 7, 11, 20, 31, 44], gp_settings(; iterations = 100), StableRNG(5))
        s = fit.standardisation
        # The parameters and statistics as gp_fit writes and reads them (TOML).
        record = TOML.parse(sprint(TOML.print, Dict("params" => fit.params, "x_mean" => s.x_mean, "x_std" => s.x_std, "y_mean" => s.y_mean, "y_std" => s.y_std)))
        restored = restore_gp_fit(
            kind, ["t_ads_s", "P_I_Pa"], GPStandardisation(Float64.(record["x_mean"]), Float64.(record["x_std"]), record["y_mean"], record["y_std"]),
            Float64.(record["params"]), fit.jitter, X, physics, y, fit.inducing;
            converged = fit.converged, iterations = fit.iterations, gradient_norm = fit.gradient_norm,
            start_bounds = fit.start_bounds, best_start = fit.best_start, rho_criterion = fit.rho_criterion,
        )
        a, b = predict_gp(fit, Xtest, physics_test), predict_gp(restored, Xtest, physics_test)
        # Same arithmetic on the same numbers; 1e-12 allows only for summation order.
        @test isapprox(a.mean, b.mean; rtol = 1.0e-12)
        @test isapprox(a.sd, b.sd; rtol = 1.0e-12)
        @test restored.inducing == fit.inducing && restored.Zm == fit.Zm
        # A repeated inducing row (as a corrupt inducing.csv would give) is refused.
        @test_throws ArgumentError restore_gp_fit(
            kind, ["t_ads_s", "P_I_Pa"], s, fit.params, fit.jitter, X, physics, y, [3, 3, 11];
            converged = true, iterations = 0, gradient_norm = 0.0, start_bounds = [0.0], best_start = 1, rho_criterion = nothing,
        )
    end
end

@testset "GV1: a fit restored from its run directory predicts as the fit in memory [construction; experiments/gp_fit.jl]" begin
    mktempdir() do parent
        dir = gm_smoke("gp_fit.jl", "fit_smoke.toml", parent)
        sandbox = gv_sandbox()
        config = TOML.parsefile(joinpath(dir, "config.toml"))
        settings = gv_call(sandbox, :gp_fit_settings, config)
        runs = gv_call(sandbox, :gp_launch_runs, settings.inputs, "/")
        fitting = gv_call(sandbox, :gp_run_samples, runs.infos, runs.fitting)
        # The fit gp_fit made, made again from the same config and seed.
        again = gv_call(sandbox, :gp_fit_once, settings, settings.model["inputs"], settings.model["inducing"], fitting, nothing, run_rng(config))
        restored = gv_call(sandbox, :restore_fit_run, dir, "/")
        test = gv_call(sandbox, :gp_run_samples, runs.infos, runs.test)
        X = gp_input_matrix(test, settings.model["inputs"])
        a, b = predict_gp(again.fit, X, nothing), predict_gp(restored.fit, X, nothing)
        @test isapprox(a.mean, b.mean; rtol = 1.0e-12)
        @test isapprox(a.sd, b.sd; rtol = 1.0e-12)
        @test [(s.run_id, s.cycle, s.point) for s in restored.training] == [(s.run_id, s.cycle, s.point) for s in again.thinned]
    end
end

"""
    gv_fixture(parent::AbstractString) -> Dict{String, String}

Six fixture runs of 12 cycles (2 warm-up) under `parent`: nominal r1 and r2 fitting, r3
validation; test runs on nominal (A: 3 non-warm-up points and 1 warm-up point made
inadmissible), mild2 (B: cycle 3 at y_feed 0.1195, cycle 4 at 0.1505, cycle 5 point 1 at
0.12 and point 2 at 0.15) and severe1 (C). Returns the paths of the batch, run list, runs
root and split.
"""
function gv_fixture(parent::AbstractString)
    runs_root = mkpath(joinpath(parent, "runs"))
    specs = [
        ("mpc_train_gv_training_r1", "nominal", (c, p) -> 0.14, Tuple{Int, Int}[]),
        ("mpc_train_gv_training_r2", "nominal", (c, p) -> 0.14, Tuple{Int, Int}[]),
        ("mpc_train_gv_training_r3", "nominal", (c, p) -> 0.14, Tuple{Int, Int}[]),
        ("mpc_train_gv_test_r1", "nominal", (c, p) -> 0.14, [(3, 2), (7, 4), (12, 5), (1, 3)]),
        (
            "mpc_train_gv_test_r2", "mild2",
            (c, p) -> c == 3 ? 0.1195 : c == 4 ? 0.1505 : (c, p) == (5, 1) ? 0.12 : (c, p) == (5, 2) ? 0.15 : 0.14, Tuple{Int, Int}[],
        ),
        ("mpc_train_gv_test_r3", "severe1", (c, p) -> 0.14, Tuple{Int, Int}[]),
    ]
    entries = [gp_run_entry(st, occursin("test", st) ? "test" : "training", plant, "feedback") for (st, plant, _, _) in specs]
    list = write_gp_run_list(joinpath(parent, "run_list.toml"), entries)
    members = Tuple{String, String}[]
    for (j, (st, _, y, bad)) in enumerate(specs)
        name = "gv_run_$(j)_1ec2d8c"
        write_gp_run(runs_root, name, "$st-r1", gp_standard_points(12, 2; y_feed = y, inadmissible = bad))
        push!(members, ("$st-r1", name))
    end
    batch = write_gp_batch(joinpath(parent, "batch.toml"), members)
    split = joinpath(parent, "split.toml")
    stems = first.(specs)
    open(io -> TOML.print(io, Dict("fitting" => stems[1:2], "validation" => [stems[3]], "test" => stems[4:6])), split, "w")
    return Dict("batch" => batch, "run_list" => list, "runs_root" => runs_root, "split" => split)
end

@testset "GV2: evaluation samples are the test runs' admissible non-warm-up points inside 0.12 <= y_feed <= 0.15 [plan Secs. 3, 6]" begin
    mktempdir() do parent
        inputs = gv_fixture(parent)
        sandbox = gv_sandbox()
        runs = gv_call(sandbox, :gp_launch_runs, inputs, "/")
        samples = gv_call(sandbox, :test_samples, runs)
        # 10 non-warm-up cycles x 5 admissible points per run; A loses 3 (its warm-up
        # point was never counted): 47 + 50 + 50.
        @test length(samples) == 147
        @test Set(s.run_id for s in samples) == Set(["gv_run_4_1ec2d8c", "gv_run_5_1ec2d8c", "gv_run_6_1ec2d8c"])
        d = gv_call(sandbox, :domain_samples, samples, (0.12, 0.15))
        # B: cycle 3 (5 points) below, cycle 4 (5 points) above; 0.12 and 0.15 kept.
        @test (d.below, d.above, length(d.kept)) == (5, 5, 137)
        @test d.runs_below == ["gv_run_5_1ec2d8c"] && d.runs_above == ["gv_run_5_1ec2d8c"]
        @test count(s -> s.y_feed in (0.12, 0.15), d.kept) == 2
    end
end

@testset "GV3: bins of width 0.001 from 0.119 to 0.153, closed below, open above [plan Sec. 6]" begin
    edges = feed_bin_edges(0.119, 0.153, 0.001)
    @test length(edges) == 35
    @test edges[2] == 0.12 && edges[11] == 0.129 && edges[1] == 0.119 && edges[end] == 0.153
    @test feed_bin(0.119, edges) == 1
    @test feed_bin(0.12, edges) == 2
    @test feed_bin(prevfloat(0.12), edges) == 1
    @test feed_bin(0.129, edges) == 11
    @test feed_bin(prevfloat(0.153), edges) == 34
    @test_throws ArgumentError feed_bin(0.153, edges)
    err = try
        feed_bin(0.1189, edges)
    catch e
        e
    end
    @test err isa ArgumentError && occursin("0.1189", err.msg)
    @test_throws ArgumentError feed_bin_edges(0.119, 0.153, 0.0007)
end

@testset "GV4: mean error mean(mu - y) and RMSE per bin, with sample and run counts [plan Sec. 6]" begin
    e = prediction_error([0.0, 0.0, 0.0], [1.0, -1.0, 2.0])
    @test e.n == 3 && e.mean_error == 2 / 3 && e.rmse == sqrt(2)
    # Bin 2: errors 1 (run a), -1 (run b), 2 (run a); bin 5: error -0.5 (run b).
    y = [1.0, 2.0, 3.0, 4.0]
    mu = [2.0, 1.0, 5.0, 3.5]
    rows = binned_errors(y, mu, [2, 2, 2, 5], ["a", "b", "a", "b"])
    @test [r.bin for r in rows] == [2, 5]
    @test (rows[1].n, rows[1].runs, rows[1].mean_error, rows[1].rmse) == (3, 2, 2 / 3, sqrt(2))
    @test (rows[2].n, rows[2].runs, rows[2].mean_error, rows[2].rmse) == (1, 1, -0.5, 0.5)
end

@testset "GV5: plant groups nominal, mild (mild1-4), severe (severe1-4) [plan Sec. 6]" begin
    plants = ["nominal", "mild1", "mild4", "severe2", "nominal", "mild2", "severe4"]
    groups = [plant_group(p, GV_GROUPS) for p in plants]
    @test groups == ["nominal", "mild", "mild", "severe", "nominal", "mild", "severe"]
    @test (count(==("nominal"), groups), count(==("mild"), groups), count(==("severe"), groups)) == (2, 3, 2)
    @test_throws ArgumentError plant_group("severe5", GV_GROUPS)
    @test_throws ArgumentError plant_group("mild1", Dict("a" => ["mild1"], "b" => ["mild1"]))
end

@testset "GV7: regions inside, below and above the training range in the domain [plan Sec. 6]" begin
    domain, training = (0.12, 0.15), (0.13, 0.14)
    values = [0.1199, 0.12, 0.125, 0.13, 0.135, 0.14, 0.145, 0.15, 0.1501]
    regions = [evaluation_region(v, domain, training) for v in values]
    @test regions == [:below_domain, :below, :below, :inside, :inside, :inside, :above, :above, :above_domain]
    @test (count(==(:below), regions), count(==(:inside), regions), count(==(:above), regions)) == (2, 3, 2)
    @test evaluation_region(prevfloat(0.13), domain, training) == :below
    @test evaluation_region(nextfloat(0.14), domain, training) == :above
end

@testset "GV8: per-run NLPD and coverage, and their median and range across runs [plan Sec. 6]" begin
    s = run_spread([1.0, 2.0, 3.0, 10.0])
    @test (s.median, s.min, s.max, s.runs) == (2.5, 1.0, 10.0, 4)
    @test run_spread([3.0, 1.0, 2.0]).median == 2.0
    y = [0.0, 1.0, 0.5, 2.0, 0.1]
    mu = [0.1, 0.8, 0.5, 1.0, 0.0]
    sd = [0.2, 0.2, 0.3, 0.5, 0.1]
    runs = ["a", "b", "a", "b", "c"]
    levels = [0.5, 0.9]
    rows = calibration_by_run(y, mu, sd, runs, levels)
    @test [r.run_id for r in rows] == ["a", "b", "c"]
    for r in rows
        idx = findall(==(r.run_id), runs)
        @test r.n == length(idx)
        @test r.nlpd == nlpd(y[idx], mu[idx], sd[idx])
        @test r.coverage == [coverage(y[idx], mu[idx], sd[idx], c) for c in levels]
    end
    # A region holding samples of runs a and c only: run b is left out.
    inside = [1, 3, 5]
    @test [r.run_id for r in calibration_by_run(y[inside], mu[inside], sd[inside], runs[inside], levels)] == ["a", "c"]
end

"""
    gv_evaluate(parent::AbstractString; physics::Bool) -> NamedTuple

The smoke fit of `gm_fixture` under `parent`, then `experiments/gp_evaluate.jl` with its
smoke config on that fit; with `physics`, a physics table giving every test sample Pu
0.01 above its observed value. Returns the evaluation's run directory `dir` and the test
samples `test`.
"""
function gv_evaluate(parent::AbstractString; physics::Bool)
    fit_dir = gm_smoke("gp_fit.jl", "fit_smoke.toml", parent)
    sandbox = gv_sandbox()
    config = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "gp", "evaluate_smoke.toml"))
    config["inputs"]["fit_run"] = fit_dir
    fit_config = TOML.parsefile(joinpath(fit_dir, "config.toml"))
    runs = gv_call(sandbox, :gp_launch_runs, fit_config["inputs"], "/")
    test = gv_call(sandbox, :test_samples, runs)
    if physics
        path = joinpath(parent, "physics.csv")
        lines = ["run_id,cycle,point,state_source,Pu,Re,beta"]
        append!(lines, ["$(s.run_id),$(s.cycle),$(s.point),full_state,$(s.Pu + 0.01),$(s.Re),$(s.beta)" for s in test])
        write(path, join(lines, "\n") * "\n")
        config["inputs"]["physics"] = path
    end
    path = joinpath(parent, "evaluate_smoke.toml")
    open(io -> TOML.print(io, config), path, "w")
    main = Base.invokelatest(getglobal, sandbox, :main)
    dir = Base.invokelatest(main, path; root = mkpath(joinpath(parent, "results_evaluate")))
    return (; dir, test)
end

"""
    gv_csv(path::AbstractString) -> NamedTuple

The header and rows (split on commas) of a CSV file.
"""
function gv_csv(path::AbstractString)
    lines = split(chomp(read(path, String)), '\n')
    return (; header = split(lines[1], ','), rows = [split(l, ',') for l in lines[2:end]])
end

@testset "GV6: the physics reference has the error columns of f_phys alone, only with a physics table [plan Sec. 6]" begin
    mktempdir() do parent
        with = gv_evaluate(mkpath(joinpath(parent, "with")); physics = true)
        bins = gv_csv(joinpath(with.dir, "bins.csv"))
        @test "physics_mean_error" in bins.header && "physics_rmse" in bins.header
        me, rm = findfirst(==("physics_mean_error"), bins.header), findfirst(==("physics_rmse"), bins.header)
        # f - y = 0.01 for every sample; 1e-12 covers the round-off of y + 0.01 - y.
        @test all(r -> isapprox(parse(Float64, r[me]), 0.01; atol = 1.0e-12) && isapprox(parse(Float64, r[rm]), 0.01; atol = 1.0e-12), bins.rows)
        without = gv_evaluate(mkpath(joinpath(parent, "without")); physics = false)
        header = gv_csv(joinpath(without.dir, "bins.csv")).header
        @test !any(startswith("physics"), header)
    end
end

@testset "GV9: evaluation smoke run writes bins, per-run calibration and the summary [experiments rule]" begin
    mktempdir() do parent
        out = gv_evaluate(parent; physics = false)
        @test all(f -> isfile(joinpath(out.dir, f)), ("provenance.toml", "config.toml", "bins.csv", "calibration.csv", "summary.toml"))
        bins = gv_csv(joinpath(out.dir, "bins.csv"))
        @test bins.header == ["group", "bin_lo", "bin_hi", "n", "runs", "mean_error", "rmse"]
        # The fixture's one test run is nominal: groups all and nominal, same counts.
        n_of(group::AbstractString) = sum(parse(Int, r[4]) for r in bins.rows if r[1] == group)
        @test n_of("all") == n_of("nominal") == length(out.test)
        cal = gv_csv(joinpath(out.dir, "calibration.csv"))
        @test cal.header == ["run_id", "plant", "group", "region", "n", "nlpd", "coverage_0.5", "coverage_0.9", "coverage_0.95", "coverage_0.99"]
        summary = TOML.parsefile(joinpath(out.dir, "summary.toml"))
        @test summary["excluded"]["below"] == 0 && summary["excluded"]["above"] == 0
        @test summary["evaluated"] == length(out.test)
        @test haskey(summary["regions"]["all"]["all"], "nlpd")
        @test summary["regions"]["all"]["all"]["runs"] == 1
    end
end

@testset "PB5: restore_fit_run and gp_evaluate read a W19 physics batch as its members' predictions.csv concatenated; restore_fit_run's results root redirects physics_runs_root [PSE GP plan test list 8, PB5]" begin
    mktempdir() do parent
        launch = gm_fixture(parent)
        results = mkpath(joinpath(parent, "results"))
        physics = pb_physics(results, launch)
        fit = function (name::AbstractString, inputs::AbstractDict)
            change = (c::AbstractDict) -> (c["model"]["kind"] = "M2"; merge!(c["inputs"], inputs); c)
            return gm_smoke("gp_fit.jl", "fit_smoke.toml", mkpath(joinpath(parent, name)); fixture = _ -> launch, change)
        end
        batch_inputs = Dict("physics" => physics.batch, "physics_runs_root" => physics.runs_root)
        batch_fit, csv_fit = fit("batch", batch_inputs), fit("csv", Dict("physics" => physics.csv))
        sandbox = gv_sandbox()
        a, b = gv_call(sandbox, :restore_fit_run, batch_fit, "/"), gv_call(sandbox, :restore_fit_run, csv_fit, "/")
        # 4 runs x 10 non-warm-up cycles x 5 admissible points (gp_standard_points).
        @test length(a.table) == length(read_physics(physics.csv, "full_state")) == 200
        @test a.table == b.table
        test = gv_call(sandbox, :test_samples, a.runs)
        X = gp_input_matrix(test, a.fit.inputs)
        pa, pb = predict_gp(a.fit, X, physics_vector(test, a.table, "Pu")), predict_gp(b.fit, X, physics_vector(test, b.table, "Pu"))
        @test pa.mean == pb.mean && pa.sd == pb.sd
        evaluate = function (name::AbstractString, fit_dir::AbstractString, inputs::AbstractDict)
            config = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "gp", "evaluate_smoke.toml"))
            config["inputs"]["fit_run"] = fit_dir
            merge!(config["inputs"], inputs)
            path = joinpath(parent, "evaluate_$name.toml")
            open(io -> TOML.print(io, config), path, "w")
            main = Base.invokelatest(getglobal, sandbox, :main)
            return Base.invokelatest(main, path; root = mkpath(joinpath(parent, "results_evaluate_$name")))
        end
        with_batch = evaluate("batch", batch_fit, batch_inputs)
        with_csv = evaluate("csv", csv_fit, Dict("physics" => physics.csv))
        @test "physics_rmse" in split(readline(joinpath(with_batch, "bins.csv")), ',')
        for file in ("bins.csv", "calibration.csv")
            @test read(joinpath(with_batch, file)) == read(joinpath(with_csv, file))
        end
        # summary.toml names the fit run, which differs; every other entry must match.
        summaries = [TOML.parsefile(joinpath(d, "summary.toml")) for d in (with_batch, with_csv)]
        @test [pop!(s, "fit_run") for s in summaries] == [basename(batch_fit), basename(csv_fit)]
        @test summaries[1] == summaries[2]
        # A copy of the batch fit whose config names the batch and its runs root by results/
        # paths: readable only through a results root.
        copy = joinpath(parent, "relative_fit")
        cp(batch_fit, copy)
        path = joinpath(copy, "config.toml")
        c = TOML.parsefile(path)
        c["inputs"]["physics"] = "results/w19_check/batch.toml"
        c["inputs"]["physics_runs_root"] = "results/w19_runs"
        open(io -> TOML.print(io, c), path, "w")
        checkout = joinpath(parent, "checkout")
        restore = Base.invokelatest(getglobal, sandbox, :restore_fit_run)
        @test Base.invokelatest(restore, copy, checkout; results_root = results).table == a.table
        @test_throws ArgumentError Base.invokelatest(restore, copy, checkout)
    end
end

@testset "PB5: an evaluation without a physics table refuses [inputs] physics_runs_root, as gp_physics_table refuses it next to a predictions.csv [PSE GP plan test list 8, PB5; review 2026-12-28]" begin
    sandbox = gv_sandbox()
    config = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "gp", "evaluate_smoke.toml"))
    # Precondition: the smoke config has no reference table and its settings are accepted.
    @test config["inputs"]["physics"] == ""
    @test gv_call(sandbox, :evaluate_settings, config).inputs["physics"] == ""
    config["inputs"]["physics_runs_root"] = "results/w19_runs"
    message = try
        gv_call(sandbox, :evaluate_settings, config)
        ""
    catch error
        error isa ArgumentError ? error.msg : rethrow()
    end
    @test occursin("physics_runs_root", message) && occursin("physics", replace(message, "physics_runs_root" => ""))
end

@testset "RR4: an M3 evaluation whose fit run and physics batch are relative results/ paths reads them from RESULTS_ROOT, writes its run there, records its [inputs] as given, and writes bins, calibration and summary byte-identical to the absolute-path run, naming the same fit run [PSE GP plan test list 10, RR4]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    mktempdir() do parent
        results = rr_results_root(parent)
        launch = gm_fixture(mkpath(joinpath(results, "launch")))
        physics = pb_physics(mkpath(joinpath(results, "physics")), launch)
        batch = Dict("physics" => physics.batch, "physics_runs_root" => physics.runs_root)
        m3 = (c::AbstractDict) -> (c["model"]["kind"] = "M3"; merge!(c["inputs"], batch); c)
        fit = gm_smoke("gp_fit.jl", "fit_smoke.toml", mkpath(joinpath(results, "fits")); fixture = _ -> launch, change = m3)
        config = TOML.parsefile(joinpath(repository, "experiments", "configs", "gp", "evaluate_smoke.toml"))
        absolute = merge(batch, Dict("fit_run" => fit))
        relative = Dict(k => rr_relative(v, results) for (k, v) in absolute)
        @test all(rr_absent, values(relative))
        main = rr_main("gp_evaluate.jl")
        absolute_path = rr_write(joinpath(parent, "absolute", "evaluate_smoke.toml"), merge!(deepcopy(config), Dict("inputs" => merge(config["inputs"], absolute))))
        with_absolute = Base.invokelatest(main, absolute_path; root = mkpath(joinpath(parent, "absolute", "results")))
        # The fit's own config then names its launch and physics batch by results/ paths too,
        # readable only through the results root.
        fit_inputs = merge(launch, batch)
        fit_relative = Dict(k => rr_relative(v, results) for (k, v) in fit_inputs)
        @test all(rr_absent, values(fit_relative))
        rr_relocate!(joinpath(fit, "config.toml"), fit_relative)
        relative_path = rr_write(joinpath(parent, "relative", "evaluate_smoke.toml"), merge!(deepcopy(config), Dict("inputs" => merge(config["inputs"], relative))))
        with_relative = rr_run("gp_evaluate.jl", relative_path, results)
        @test dirname(with_relative) == results
        @test TOML.parsefile(joinpath(with_relative, "config.toml"))["inputs"] == TOML.parsefile(relative_path)["inputs"]
        @test "physics_rmse" in split(readline(joinpath(with_relative, "bins.csv")), ',')
        # The evaluation records no wall-clock time in these files.
        for file in ("bins.csv", "calibration.csv", "summary.toml")
            @test read(joinpath(with_relative, file)) == read(joinpath(with_absolute, file))
        end
        @test TOML.parsefile(joinpath(with_relative, "summary.toml"))["fit_run"] == basename(fit)
        @test TOML.parsefile(joinpath(with_relative, "summary.toml"))["kind"] == "M3"
    end
end

"""
    gv_nc_fit(parent::AbstractString) -> NamedTuple

The fixture launch of `gm_fixture` under `parent`, its no-correction W19 table `csv`
(`nc_rows`: every sample's summaries moved by `nc_offsets`) and an M3 smoke fit `dir`
under no correction with that table and the state summaries among its inputs. Also
returns `launch`, the recorded samples `recorded` and the moved samples by key `moved`.
"""
function gv_nc_fit(parent::AbstractString)
    launch = gm_fixture(parent)
    recorded = nc_launch_samples(launch)
    csv = nc_w19_csv(joinpath(parent, "w19_no_correction.csv"), nc_rows(recorded))
    dir = gm_smoke("gp_fit.jl", "fit_smoke.toml", mkpath(joinpath(parent, "fit")); fixture = _ -> launch, change = nc_fit_config(csv))
    return (; launch, recorded, csv, dir, moved = Dict(nc_key(s) => nc_moved(s) for s in recorded))
end

@testset "NC3: a fit under no correction whose table has no row for one of its samples is refused, naming the run, cycle and point, before any run directory [PSE GP plan Sec. 11.14, NC3]" begin
    mktempdir() do parent
        launch = gm_fixture(parent)
        recorded = nc_launch_samples(launch)
        dropped = ("mpc_training_1_1ec2d8c", 6, 3)
        @test count(s -> nc_key(s) == dropped, recorded) == 1
        csv = nc_w19_csv(joinpath(parent, "w19_no_correction.csv"), nc_rows(filter(s -> nc_key(s) != dropped, recorded)))
        fit_parent = mkpath(joinpath(parent, "fit"))
        message = nc_message(() -> gm_smoke("gp_fit.jl", "fit_smoke.toml", fit_parent; fixture = _ -> launch, change = nc_fit_config(csv)))
        @test occursin("no state summaries for run mpc_training_1_1ec2d8c, cycle 6, point 3 in the W19 table", message)
        @test readdir(joinpath(fit_parent, "results")) == String[]
    end
end

@testset "NC4: under full state a table carrying the four state summaries replaces nothing: fit, samples, inducing inputs and scores equal those with the table without them, and the restored training and test samples keep the recorded state [PSE GP plan Sec. 11.14, NC4]" begin
    mktempdir() do parent
        launch = gm_fixture(parent)
        recorded = nc_launch_samples(launch)
        rows = nc_rows(recorded; state_source = "full_state")
        with = nc_w19_csv(joinpath(parent, "with_summaries.csv"), rows)
        without = nc_w19_csv(joinpath(parent, "without_summaries.csv"), rows; columns = PB_W19_HEADER)
        fit = (name::AbstractString, csv::AbstractString) ->
        gm_smoke("gp_fit.jl", "fit_smoke.toml", mkpath(joinpath(parent, name)); fixture = _ -> launch, change = nc_fit_config(csv; state_source = "full_state"))
        a, b = fit("with", with), fit("without", without)
        # fit_seconds is the one wall-clock entry of fit.toml; every other line must match.
        untimed = (dir::AbstractString) -> filter(l -> !startswith(l, "fit_seconds = "), readlines(joinpath(dir, "fit.toml")))
        @test untimed(a) == untimed(b)
        for file in ("samples.csv", "inducing.csv", "scores.csv", "summary.toml")
            @test read(joinpath(a, file)) == read(joinpath(b, file))
        end
        sandbox = gv_sandbox()
        restored = gv_call(sandbox, :restore_fit_run, a, "/")
        # gm_fixture: 2 fitting runs x 10 non-warm-up cycles x samples_per_cycle = 1 (fit_smoke.toml)
        # gives 20 training samples; 1 test run x 10 cycles x 5 admissible points gives 50.
        by_key = Dict(nc_key(s) => s for s in recorded)
        same = (s::GPSample) -> all(f -> getfield(s, f) === getfield(by_key[nc_key(s)], f), fieldnames(GPSample))
        @test length(restored.training) == 20 && all(same, restored.training)
        test = gv_call(sandbox, :test_samples, restored.runs)
        @test length(test) == 50 && all(same, test)
    end
end

@testset "NC5: a fit under no correction is trained on the table's state summaries, and restoring it gives the same fit, with predictions equal bit for bit [PSE GP plan Sec. 11.14, NC5]" begin
    mktempdir() do parent
        nc = gv_nc_fit(parent)
        sandbox = gv_sandbox()
        config = TOML.parsefile(joinpath(nc.dir, "config.toml"))
        settings = gv_call(sandbox, :gp_fit_settings, config)
        inputs = settings.model["inputs"]
        @test settings.inputs["state_source"] == "no_correction" && settings.kind == :M3
        @test all(n -> n in inputs, ("N_bed_CO2_mol", "T_mean_K", "T_w_mean_K"))
        restored = gv_call(sandbox, :restore_fit_run, nc.dir, "/")
        expected = [nc.moved[nc_key(s)] for s in restored.training]
        # 2 fitting runs x 10 non-warm-up cycles x samples_per_cycle = 1 (gm_fixture, fit_smoke.toml).
        @test length(expected) == 20
        @test all(((r, e),) -> all(f -> getfield(r, f) === getfield(e, f), fieldnames(GPSample)), zip(restored.training, expected))
        column = (e::GPSample, n::AbstractString) -> n == "N_bed_CO2_mol" ? e.N_bed_CO2_gas_mol + e.N_bed_CO2_adsorbed_mol : getfield(e, Symbol(n))
        X = Float64[column(e, n) for e in expected, n in inputs]
        @test gp_input_matrix(restored.training, inputs) == X
        # The fit gp_fit made standardised the moved inputs: fit.toml's statistics are X's.
        record = TOML.parsefile(joinpath(nc.dir, "fit.toml"))
        s = CO2CaptureAdsorptionModels.gp_standardisation(X, [e.Pu for e in expected])
        @test Float64.(record["x_mean"]) == s.x_mean && Float64.(record["x_std"]) == s.x_std
        by_key = Dict(nc_key(r) => r for r in nc.recorded)
        X_recorded = gp_input_matrix([by_key[nc_key(e)] for e in expected], inputs)
        @test CO2CaptureAdsorptionModels.gp_standardisation(X_recorded, [e.Pu for e in expected]).x_mean != s.x_mean
        # The same fit made again in memory from the config and seed on the moved samples.
        runs = gv_call(sandbox, :gp_launch_runs, settings.inputs, "/")
        fitting = [nc.moved[nc_key(r)] for r in gv_call(sandbox, :gp_run_samples, runs.infos, runs.fitting)]
        table = read_physics(nc.csv, "no_correction")
        again = gv_call(sandbox, :gp_fit_once, settings, inputs, settings.model["inducing"], fitting, table, run_rng(config))
        @test [nc_key(r) for r in again.thinned] == [nc_key(r) for r in restored.training]
        @test restored.fit.params == again.fit.params && restored.fit.Z == again.fit.Z && restored.fit.inducing == again.fit.inducing
        test = [nc.moved[nc_key(r)] for r in gv_call(sandbox, :gp_run_samples, runs.infos, runs.test)]
        Xt, ft = gp_input_matrix(test, inputs), physics_vector(test, table, "Pu")
        p, q = predict_gp(again.fit, Xt, ft), predict_gp(restored.fit, Xt, ft)
        @test p.mean == q.mean && p.sd == q.sd
    end
end

@testset "NC6: an evaluation under no correction predicts the test samples with the table's state summaries: its calibration and bins are those of the restored fit's predictions on their input matrix, bit for bit [PSE GP plan Sec. 11.14, NC6]" begin
    mktempdir() do parent
        nc = gv_nc_fit(parent)
        sandbox = gv_sandbox()
        config = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "gp", "evaluate_smoke.toml"))
        config["inputs"]["fit_run"] = nc.dir
        config["inputs"]["state_source"] = "no_correction"
        path = joinpath(parent, "evaluate_smoke.toml")
        open(io -> TOML.print(io, config), path, "w")
        main = Base.invokelatest(getglobal, sandbox, :main)
        dir = Base.invokelatest(main, path; root = mkpath(joinpath(parent, "results_evaluate")))
        settings = gv_call(sandbox, :evaluate_settings, config)
        restored = gv_call(sandbox, :restore_fit_run, nc.dir, "/")
        runs = gv_call(sandbox, :gp_launch_runs, TOML.parsefile(joinpath(nc.dir, "config.toml"))["inputs"], "/")
        recorded = filter(s -> settings.domain[1] <= s.y_feed <= settings.domain[2], gv_call(sandbox, :gp_run_samples, runs.infos, runs.test))
        # gm_fixture's 1 test run x 10 non-warm-up cycles x 5 admissible points, all in the domain.
        @test length(recorded) == 50
        test = [nc.moved[nc_key(s)] for s in recorded]
        table = read_physics(nc.csv, "no_correction")
        fit = restored.fit
        p = predict_gp(fit, gp_input_matrix(test, fit.inputs), physics_vector(test, table, "Pu"))
        y, run_ids = gp_output(test, "Pu"), [s.run_id for s in test]
        calibration = gv_csv(joinpath(dir, "calibration.csv"))
        rows = filter(r -> r[4] == "all", calibration.rows)
        expected = calibration_by_run(y, p.mean, p.sd, run_ids, settings.levels)
        @test [(r[1], r[5], r[6], r[7:end]) for r in rows] == [(c.run_id, string(c.n), string(c.nlpd), string.(c.coverage)) for c in expected]
        bins = gv_csv(joinpath(dir, "bins.csv"))
        model_rows = binned_errors(y, p.mean, [feed_bin(s.y_feed, settings.edges) for s in test], run_ids)
        @test [r[4:7] for r in bins.rows if r[1] == "all"] == [[string(b.n), string(b.runs), string(b.mean_error), string(b.rmse)] for b in model_rows]
        # The recorded state gives other predictions, so the checks above can tell them apart.
        p_recorded = predict_gp(fit, gp_input_matrix(recorded, fit.inputs), physics_vector(recorded, table, "Pu"))
        @test p_recorded.mean != p.mean
    end
end

"""
    gv_evaluate_config(parent::AbstractString, fit_run::AbstractString, state_source::AbstractString) -> String

The committed evaluation smoke config with `fit_run` and `[inputs] state_source`
substituted (no physics reference), written under `parent`; returns its path.
"""
function gv_evaluate_config(parent::AbstractString, fit_run::AbstractString, state_source::AbstractString)
    config = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "gp", "evaluate_smoke.toml"))
    config["inputs"]["fit_run"] = fit_run
    config["inputs"]["state_source"] = state_source
    @test config["inputs"]["physics"] == ""
    path = joinpath(parent, "evaluate_$(state_source).toml")
    open(io -> TOML.print(io, config), path, "w")
    return path
end

@testset "NC8: an evaluation whose state source differs from that of the fit it restores is refused, naming both values and the fit run, before any run directory [PSE GP plan Sec. 11.14, NC8]" begin
    mktempdir() do parent
        nc = gv_nc_fit(parent)
        full = gm_smoke("gp_fit.jl", "fit_smoke.toml", mkpath(joinpath(parent, "fit_full_state")); fixture = _ -> nc.launch)
        @test TOML.parsefile(joinpath(full, "config.toml"))["inputs"]["state_source"] == "full_state"
        sandbox = gv_sandbox()
        main = Base.invokelatest(getglobal, sandbox, :main)
        # Each fit evaluated under the other state source.
        for (fit_run, fit_source, source) in ((nc.dir, "no_correction", "full_state"), (full, "full_state", "no_correction"))
            path = gv_evaluate_config(mkpath(joinpath(parent, "evaluate_$source")), fit_run, source)
            root = mkpath(joinpath(parent, "evaluate_$source", "results"))
            message = nc_message(() -> Base.invokelatest(main, path; root))
            @test message == "ArgumentError: config [inputs]: state_source = \"$source\", but the fit run $fit_run was made with state_source = \"$fit_source\"; an evaluation takes the state source of the fit it restores"
            @test readdir(root) == String[]
        end
    end
end
