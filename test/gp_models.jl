# Test list 2 of docs/plans/pse-gaussian-processes.md, Sec. 11.2: the models' use of the
# physics prediction (GS11), forward selection (GSel1), the controller evaluators (GE2,
# GE3) and the fit experiment's smoke run (GF1), on synthetic data. Nothing in the
# repository changes; the smoke run writes under mktempdir().
using CO2CaptureAdsorptionModels
using LinearAlgebra
using StableRNGs: StableRNG
using Test
using TOML

@isdefined(gp_point_row) || include("gp_helpers.jl")
@isdefined(gp_settings) || include("gp_sparse_helpers.jl")

"""
    gm_fits(kind::Symbol, rng::StableRNG) -> NamedTuple

Fits of model `kind` for Pu, Re and beta on 60 synthetic samples with inputs t_ads_s,
P_I_Pa and tau_s, the physics prediction of output l being 0.9 times its target plus
a smooth term.
"""
function gm_fits(kind::Symbol, rng::StableRNG)
    n = 60
    X = hcat(40 .+ 70 .* rand(rng, n), 33_000 .+ 40_000 .* rand(rng, n), 20 .* rand(rng, n))
    targets = (; Pu = 0.9 .+ 0.001 .* (X[:, 1] .- 75), Re = 0.9 .- 0.001 .* (X[:, 1] .- 75), beta = 1.0e-6 .* (X[:, 2] .- 53_000))
    inputs = ["t_ads_s", "P_I_Pa", "tau_s"]
    physics_of(y::AbstractVector{<:Real}) = 0.9 .* y .+ 0.01 .* sin.(X[:, 3])
    fit(y::AbstractVector{<:Real}) = fit_gp(kind, inputs, X, kind == :M1 ? nothing : physics_of(y), y .+ 0.002 .* randn(rng, n), 1:10, gp_settings(; iterations = 200), StableRNG(100))
    return (; Pu = fit(targets.Pu), Re = fit(targets.Re), beta = fit(targets.beta))
end

@testset "GS11: M2's kernel input is the physics prediction of the same output only [perdikaris2017 U4 (ii)]" begin
    fits = gm_fits(:M2, StableRNG(41))
    fixed = Dict("tau_s" => 10.0)
    base = (model, d) -> (; Pu = 0.9, Re = 0.85, beta = 0.001)
    other = (model, d) -> (; Pu = 0.9, Re = 0.5, beta = -0.05)
    d = CycleDecision(70.0, 50_000.0)
    @test gp_evaluator(fits, fixed, 0.0, base)(nothing, d).Pu == gp_evaluator(fits, fixed, 0.0, other)(nothing, d).Pu
    @test gp_evaluator(fits, fixed, 0.0, base)(nothing, d).Re != gp_evaluator(fits, fixed, 0.0, other)(nothing, d).Re
end

@testset "GSel1: forward selection adds the informative candidate and stops [PSE GP plan question 14]" begin
    rng = StableRNG(3)
    # 40 runs of 50 cycles: base inputs x1, x2; candidate c1 drives the output, c2 and c3
    # are noise; the first 30 runs fit, the last 10 validate.
    n = 2000
    columns = Dict(name => rand(rng, n) for name in ("x1", "x2", "c1", "c2", "c3"))
    y = sin.(3 .* columns["x1"]) .+ 0.5 .* columns["x2"] .+ 2 .* columns["c1"] .+ 0.05 .* randn(rng, n)
    fitting, validation = 1:1500, 1501:2000
    score = function (names::AbstractVector{<:AbstractString})
        X = reduce(hcat, (columns[nm] for nm in names))
        fit = fit_gp(:M1, names, X[fitting, :], nothing, y[fitting], 1:30, gp_settings(; iterations = 200), StableRNG(100))
        p = predict_gp(fit, X[validation, :], nothing)
        return nlpd(y[validation], p.mean, p.sd)
    end
    result = forward_selection(score, ["x1", "x2"], [["c1"], ["c2"], ["c3"]], 0.01)
    @test result.added == [["c1"]]
    @test result.inputs == ["x1", "x2", "c1"]
end

@testset "GE2: the evaluators return Pu = mu - psi sigma and call the physics once [PSE GP plan Sec. 8]" begin
    d = CycleDecision(80.0, 45_000.0)
    fixed = Dict("tau_s" => 12.0)
    for kind in (:M1, :M2, :M3, :M4)
        fits = gm_fits(kind, StableRNG(43))
        calls = Ref(0)
        physics = kind == :M1 ? nothing : (model, d) -> (calls[] += 1; (; Pu = 0.88, Re = 0.86, beta = 0.002))
        evaluate = gp_evaluator(fits, fixed, 1.5, physics)
        out = evaluate(nothing, d)
        @test calls[] == (kind == :M1 ? 0 : 1)
        x = reshape([80.0, 45_000.0, 12.0], 1, 3)
        f(name::Symbol) = kind == :M1 ? nothing : [getfield((; Pu = 0.88, Re = 0.86, beta = 0.002), name)]
        pu, re, be = predict_gp(fits.Pu, x, f(:Pu)), predict_gp(fits.Re, x, f(:Re)), predict_gp(fits.beta, x, f(:beta))
        @test out.Pu == pu.mean[1] - 1.5 * pu.sd[1]
        @test (out.Re, out.beta) == (re.mean[1], be.mean[1])
        @test gp_evaluator(fits, fixed, 0.0, physics)(nothing, d).Pu == pu.mean[1]
    end
end

@testset "GE3: an evaluator inside search_decision [closed-loop harness interface]" begin
    fits = gm_fits(:M1, StableRNG(44))
    evaluate = gp_evaluator(fits, Dict("tau_s" => 20.0), margin(0.05), nothing)
    o = haghpanah2013_parameters().operating
    bounds = DecisionBounds(43.09, 113.09, 33_000.0, 73_000.0)
    nomad = NomadSettings(;
        max_evaluations = 60, initial_frame_size = [0.5, 0.5], min_mesh_size = [1.0e-6, 1.0e-6],
        direction_type = "ORTHO N+1 QUAD", seed = 5, block_size = 4,
    )
    settings = ControllerSettings(;
        Pu_min = 0.9, omega = 0.7, t_ads_nominal = 63.0, P_I_nominal = 53_000.0, t_ads_scale = 20.0, P_I_scale = 20_000.0, nomad,
    )
    decide = function (workers::Integer)
        pool = WorkerPool(() -> nothing, workers)
        try
            return search_decision(pool, settings, evaluate, 20.0, 2.0, CycleDecision(63.0, 53_000.0), bounds, o).decision
        finally
            close(pool)
        end
    end
    one, two = decide(1), decide(2)
    @test one !== nothing
    @test 43.09 <= one.t_ads <= 113.09 && 33_000.0 <= one.P_I <= 73_000.0
    @test (one.t_ads, one.P_I) == (two.t_ads, two.P_I)
end

"""
    gm_fixture(parent::AbstractString) -> Dict{String, String}

A fixture launch for the experiments' smoke runs under `parent`: 4 runs of 12 cycles (2
warm-up), 2 fitting, 1 validation and 1 test, y_feed varying by cycle and point; returns
the paths of the batch, run list, runs root and split.
"""
function gm_fixture(parent::AbstractString)
    runs_root = mkpath(joinpath(parent, "runs"))
    stems = ["mpc_train_fx_training_r1", "mpc_train_fx_training_r2", "mpc_train_fx_training_r3", "mpc_train_fx_test_r1"]
    entries = [gp_run_entry(st, occursin("test", st) ? "test" : "training", "nominal", "feedback") for st in stems]
    list = write_gp_run_list(joinpath(parent, "run_list.toml"), entries)
    members = Tuple{String, String}[]
    for (j, st) in enumerate(stems)
        name = "mpc_training_$(j)_1ec2d8c"
        y = (c, p) -> 0.13 + 0.001 * c + 0.0005 * p + 0.0003 * j
        write_gp_run(runs_root, name, "$st-r1", gp_standard_points(12, 2; y_feed = y))
        push!(members, ("$st-r1", name))
    end
    batch = write_gp_batch(joinpath(parent, "batch.toml"), members)
    split = joinpath(parent, "split.toml")
    open(io -> TOML.print(io, Dict("fitting" => stems[1:2], "validation" => [stems[3]], "test" => [stems[4]])), split, "w")
    return Dict("batch" => batch, "run_list" => list, "runs_root" => runs_root, "split" => split)
end

"""
    gm_smoke(script::AbstractString, config_name::AbstractString, parent::AbstractString) -> String

Run the experiment `script` with its committed smoke config `config_name`, the fixture
paths of `gm_fixture` substituted, results under `parent`; returns the run directory.
"""
function gm_smoke(script::AbstractString, config_name::AbstractString, parent::AbstractString)
    root = pkgdir(CO2CaptureAdsorptionModels)
    config = TOML.parsefile(joinpath(root, "experiments", "configs", "gp", config_name))
    merge!(config["inputs"], gm_fixture(parent))
    path = joinpath(parent, config_name)
    open(io -> TOML.print(io, config), path, "w")
    sandbox = Module(gensym(:gm_smoke))
    Base.include(sandbox, joinpath(root, "experiments", script))
    main = Base.invokelatest(getglobal, sandbox, :main)
    return Base.invokelatest(main, path; root = mkpath(joinpath(parent, "results")))
end

@testset "GF1: fit experiment smoke run writes the fit, the thinned samples and the inducing inputs [experiments rule]" begin
    mktempdir() do parent
        dir = gm_smoke("gp_fit.jl", "fit_smoke.toml", parent)
        @test all(f -> isfile(joinpath(dir, f)), ("provenance.toml", "config.toml", "fit.toml", "samples.csv", "inducing.csv", "scores.csv", "summary.toml"))
        fit = TOML.parsefile(joinpath(dir, "fit.toml"))
        @test fit["kind"] == "M1" && fit["inducing"] == 4 && fit["jitter"] == 1.0e-8
        # 2 fitting runs × 10 cycles after the warm-up, one sample per cycle (GD6 format).
        samples = split(chomp(read(joinpath(dir, "samples.csv"), String)), '\n')
        @test samples[1] == "run_id,cycle,point" && length(samples) == 1 + 20
        @test length(split(chomp(read(joinpath(dir, "inducing.csv"), String)), '\n')) == 1 + 4
        @test isfinite(TOML.parsefile(joinpath(dir, "summary.toml"))["mean_nlpd"])
    end
end

@testset "GF3: selection experiment smoke run writes the input sets tried and the choice [experiments rule]" begin
    mktempdir() do parent
        dir = gm_smoke("gp_selection.jl", "selection_smoke.toml", parent)
        chosen = TOML.parsefile(joinpath(dir, "chosen.toml"))
        @test chosen["output"] == "Pu" && chosen["inducing"] in (3, 4)
        @test chosen["inputs"][1:3] == ["t_ads_s", "P_I_Pa", "tau_s"]
        @test isfile(joinpath(dir, "selection.csv")) && isfile(joinpath(dir, "inducing.csv"))
    end
end
