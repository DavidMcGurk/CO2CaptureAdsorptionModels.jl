# Test list 2 of docs/plans/pse-gaussian-processes.md, Sec. 11.2: the models' use of the
# physics prediction (GS11), forward selection (GSel1), the controller evaluators (GE2,
# GE3) and the fit experiment's smoke run (GF1), on synthetic data; and the evaluator-level
# rows of test list 6 (Sec. 11.6): the GP inputs at a state (SD4) and the candidate
# predictions and evaluator per model and margin (SD5, without the physics call's
# arguments, which the single-decision experiment's tests check); test list 8 (Sec. 11.8):
# an M3 fit with a W19 physics batch (PB3); test list 9 (Sec. 11.9): an M3 fit reading its
# results/ inputs from the results root in use (RR1); test list 10 (Sec. 11.10): the
# selection reading its results/ inputs from the results root (RR9) and the static guard
# over experiments/ (RR10); test list 14 (Sec. 11.14): the scored samples of a fit and the
# fitting and scored samples of the selection under no correction (NC9) and the refusals of
# the state source (NC10); test list 15 (Sec. 11.15): the fit experiment's progress log
# (FP4). Nothing in the repository changes; the smoke runs write under
# mktempdir().
#
# Interfaces these tests fix (test list 6, Files):
# - `gp_fixed(sample) -> AbstractDict{String, <:Real}`: the inputs of a state other than
#   the decision (tau_s, y_feed, v_feed_m_s, N_bed_CO2_mol, T_mean_K, T_w_mean_K,
#   Pu_previous, t_ads_previous_s, P_I_previous_Pa).
# - `gp_input_row(fit, fixed, d) -> Matrix` (1 x length(fit.inputs)), t_ads_s and P_I_Pa
#   from the candidate `d`, the other columns from `fixed`.
# - `gp_candidate_predictions(fits, fixed, d, prediction) -> (; mu_Pu, sd_Pu, mu_Re,
#   mu_beta)`, `prediction` the physics value (`nothing` for M1); no psi.
using CO2CaptureAdsorptionModels
using LinearAlgebra
using StableRNGs: StableRNG
using Test
using TOML

@isdefined(gp_point_row) || include("gp_helpers.jl")
@isdefined(gp_settings) || include("gp_sparse_helpers.jl")
@isdefined(gm_fixture) || include("gp_experiment_helpers.jl")
@isdefined(rr_results_root) || include("gp_results_root_helpers.jl")
# gm_fits, shared with test list 6.
@isdefined(gm_fits) || include("gp_single_decisions_helpers.jl")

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

"""
    sd_csv_row(path::AbstractString, cycle::Integer, point::Union{Nothing, Integer}) -> Dict{String, String}

The row of the fixture CSV file `path` at `cycle` (and `point`, for points.csv), read as
text, keyed by column.
"""
function sd_csv_row(path::AbstractString, cycle::Integer, point::Union{Nothing, Integer})
    lines = split(chomp(read(path, String)), '\n')
    header = split(lines[1], ',')
    rows = [Dict{String, String}(zip(header, split(line, ','))) for line in lines[2:end]]
    return only(filter(r -> r["cycle"] == string(cycle) && (point === nothing || r["point"] == string(point)), rows))
end

"""
    sd_fit_with(fit::GPFit; standardisation::GPStandardisation = fit.standardisation, parameters::GPParameters = fit.parameters) -> GPFit

A copy of `fit` with its standardisation or parameters replaced: a stub fit for the
evaluator's non-finite checks.
"""
function sd_fit_with(fit::GPFit; standardisation::GPStandardisation = fit.standardisation, parameters::GPParameters = fit.parameters)
    return GPFit(
        fit.kind, fit.jitter, fit.inputs, standardisation, fit.params, parameters, fit.Z, fit.r, fit.Zm, fit.inducing,
        fit.factors, fit.converged, fit.iterations, fit.gradient_norm, fit.start_bounds, fit.best_start, fit.rho_criterion,
    )
end

@testset "SD4: the GP inputs at a state, from its points.csv row and the previous cycle's cycles.csv row; t_ads and P_I from the candidate [PSE GP plan :82, Sec. 8; test list 6 SD4]" begin
    mktempdir() do parent
        entries = read_run_list(write_gp_run_list(joinpath(parent, "run_list.toml"), [gp_run_entry("mpc_train_fx_test_r1", "test", "nominal", "feedback")]))
        y = (c, p) -> 0.13 + 0.001 * c + 0.0001 * p
        dir = write_gp_run(parent, "mpc_training_S_1ec2d8c", "mpc_train_fx_test_r1-r1", gp_standard_points(6, 1; y_feed = y))
        samples = gp_samples(gp_run_info(dir, entries))
        fixed_names = ["tau_s", "y_feed", "v_feed_m_s", "N_bed_CO2_mol", "T_mean_K", "T_w_mean_K", "Pu_previous", "t_ads_previous_s", "P_I_previous_Pa"]
        expected_fixed = Dict{Tuple{Int, Int}, Dict{String, Float64}}()
        for (cycle, point) in ((4, 3), (5, 4))
            s = only(filter(s -> (s.cycle, s.point) == (cycle, point), samples))
            row = sd_csv_row(joinpath(dir, "points.csv"), cycle, point)
            previous = sd_csv_row(joinpath(dir, "cycles.csv"), cycle - 1, nothing)
            num = (r::AbstractDict, name::AbstractString) -> parse(Float64, r[name])
            expected = Dict(
                "tau_s" => num(row, "tau_s"), "y_feed" => num(row, "y_feed"), "v_feed_m_s" => num(row, "v_feed_m_s"),
                "N_bed_CO2_mol" => num(row, "N_bed_CO2_gas_mol") + num(row, "N_bed_CO2_adsorbed_mol"),
                "T_mean_K" => num(row, "T_mean_K"), "T_w_mean_K" => num(row, "T_w_mean_K"), "Pu_previous" => num(previous, "Pu"),
                "t_ads_previous_s" => num(previous, "t_ads_committed_s"), "P_I_previous_Pa" => num(previous, "P_I_committed_Pa"),
            )
            fixed = gp_fixed(s)
            @test sort!(collect(keys(fixed))) == sort(fixed_names)
            @test all(n -> fixed[n] == expected[n], fixed_names)
            expected_fixed[(cycle, point)] = expected
        end
        # A fit with every input, in an order unlike GP_INPUTS's; gp_input_row reads only
        # fit.inputs.
        inputs = ["tau_s", "P_I_Pa", "Pu_previous", "y_feed", "t_ads_s", "N_bed_CO2_mol", "v_feed_m_s", "T_mean_K", "T_w_mean_K", "t_ads_previous_s", "P_I_previous_Pa"]
        X = gp_input_matrix(samples, inputs)
        fit = fit_gp(:M1, inputs, X, nothing, gp_output(samples, "Pu"), 1:5, gp_settings(; iterations = 5), StableRNG(7))
        s = only(filter(s -> (s.cycle, s.point) == (4, 3), samples))
        # The committed decision is put into `fixed` too: the row must still take t_ads and
        # P_I from the candidate.
        fixed = merge(gp_fixed(s), Dict("t_ads_s" => s.t_ads_s, "P_I_Pa" => s.P_I_Pa))
        d1, d2 = CycleDecision(71.5, 41_000.0), CycleDecision(88.25, 62_500.0)
        @test (d1.t_ads, d1.P_I) != (s.t_ads_s, s.P_I_Pa)
        hand = (d::CycleDecision) -> reshape([n == "t_ads_s" ? d.t_ads : n == "P_I_Pa" ? d.P_I : expected_fixed[(4, 3)][n] for n in inputs], 1, :)
        row1, row2 = gp_input_row(fit, fixed, d1), gp_input_row(fit, fixed, d2)
        @test size(row1) == (1, length(inputs))
        @test row1 == hand(d1) && row2 == hand(d2)
        @test findall(vec(row1 .!= row2)) == [findfirst(==("P_I_Pa"), inputs), findfirst(==("t_ads_s"), inputs)]
        # At the committed decision the row is the sample's row of the fitting matrix.
        @test gp_input_row(fit, gp_fixed(s), CycleDecision(s.t_ads_s, s.P_I_Pa)) == gp_input_matrix([s], inputs)
    end
end

@testset "SD5: candidate predictions equal predict_gp on the hand-built row; the evaluator returns Pu = mu - psi sd, psi = 0 and margin(alpha), exactly; M1 makes no physics call [PSE GP plan :82, Sec. 8, question 6; test list 6 SD5]" begin
    fixed = Dict("tau_s" => 14.0)
    d = CycleDecision(77.0, 48_000.0)
    x = reshape([77.0, 48_000.0, 14.0], 1, 3)
    prediction = (; Pu = 0.87, Re = 0.84, beta = 0.0015)
    psis = [0.0; [margin(alpha) for alpha in (0.05, 0.01, 0.1)]]
    for kind in (:M1, :M2, :M3, :M4)
        fits = gm_fits(kind, StableRNG(45))
        f = (name::Symbol) -> kind == :M1 ? nothing : [getfield(prediction, name)]
        pu, re, be = predict_gp(fits.Pu, x, f(:Pu)), predict_gp(fits.Re, x, f(:Re)), predict_gp(fits.beta, x, f(:beta))
        p = gp_candidate_predictions(fits, fixed, d, kind == :M1 ? nothing : prediction)
        @test (p.mu_Pu, p.sd_Pu, p.mu_Re, p.mu_beta) == (pu.mean[1], pu.sd[1], re.mean[1], be.mean[1])
        @test p.sd_Pu > 0
        for psi in psis
            calls = Any[]
            physics = (model, candidate) -> (push!(calls, (model, candidate)); prediction)
            out = gp_evaluator(fits, fixed, psi, physics)(:worker_model, d)
            @test out.Pu == p.mu_Pu - psi * p.sd_Pu
            @test (out.Re, out.beta) == (p.mu_Re, p.mu_beta)
            # M1 makes no physics call even when given one; M2-M4 make one, with the
            # worker's model and the candidate.
            @test calls == (kind == :M1 ? Any[] : Any[(:worker_model, d)])
        end
    end
end

@testset "SD5: a non-finite GP mean or sd makes the evaluator raise CandidateRefused naming the output [test list 6 SD5, question 7]" begin
    base = gm_fits(:M1, StableRNG(46))
    fixed = Dict("tau_s" => 14.0)
    d = CycleDecision(77.0, 48_000.0)
    x = reshape([77.0, 48_000.0, 14.0], 1, 3)
    # Stub fits: a NaN noise variance gives a NaN sd and a finite mean; an infinite output
    # mean gives an infinite mean and a finite sd (predict_gp, src/gp/models.jl:410).
    nan_sd = (fit::GPFit) -> sd_fit_with(fit; parameters = GPParameters(fit.parameters.kernel, NaN, fit.parameters.rho, fit.parameters.beta_2))
    inf_mean = (fit::GPFit) -> sd_fit_with(fit; standardisation = GPStandardisation(fit.standardisation.x_mean, fit.standardisation.x_std, Inf, fit.standardisation.y_std))
    a, b = predict_gp(nan_sd(base.Pu), x, nothing), predict_gp(inf_mean(base.Pu), x, nothing)
    @test isnan(a.sd[1]) && isfinite(a.mean[1]) && isinf(b.mean[1]) && isfinite(b.sd[1])
    cases = [
        ("sd_Pu", (; Pu = nan_sd(base.Pu), Re = base.Re, beta = base.beta)),
        ("mu_Pu", (; Pu = inf_mean(base.Pu), Re = base.Re, beta = base.beta)),
        ("mu_Re", (; Pu = base.Pu, Re = inf_mean(base.Re), beta = base.beta)),
        ("mu_beta", (; Pu = base.Pu, Re = base.Re, beta = inf_mean(base.beta))),
    ]
    for (name, fits) in cases, psi in (0.0, margin(0.05))
        err = try
            gp_evaluator(fits, fixed, psi, nothing)(nothing, d)
            nothing
        catch e
            e
        end
        @test err isa CandidateRefused
        @test err isa CandidateRefused && occursin(name, err.message)
        # A refusal is a failed candidate for search_decision, not an error that ends the run.
        @test err isa CandidateRefused && CO2CaptureAdsorptionModels.candidate_failure(err)
    end
    # Finite fits are not refused.
    @test isfinite(gp_evaluator(base, fixed, margin(0.05), nothing)(nothing, d).Pu)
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

@testset "FP4: a gp_fit smoke run prints the header and progress lines to its standard output, and its run directory holds exactly GF1's files [PSE GP plan Sec. 11.15, FP4]" begin
    mktempdir() do parent
        out = joinpath(parent, "stdout.txt")
        dir = open(io -> redirect_stdout(() -> gm_smoke("gp_fit.jl", "fit_smoke.toml", parent), io), out, "w")
        log = fp_progress(read(out, String))
        @test log.headers == 1 && !isempty(log.lines) && log.lines[1] == FP_HEADER
        # The smoke config's M1: pass 1 only, one block per start, each from iteration 0.
        restarts = TOML.parsefile(joinpath(dir, "config.toml"))["fit"]["restarts"]
        blocks = fp_blocks(log.rows)
        @test [(b.pass, b.start) for b in blocks] == [(1, k) for k in 1:restarts]
        @test all(b -> [r.iteration for r in b.rows] == 0:(length(b.rows) - 1), blocks)
        fit = TOML.parsefile(joinpath(dir, "fit.toml"))
        @test only(b for b in blocks if b.start == fit["best_start"]).rows[end].iteration == fit["iterations"]
        # GF1's list of the run's files.
        @test sort(readdir(dir)) == sort(["provenance.toml", "config.toml", "fit.toml", "samples.csv", "inducing.csv", "scores.csv", "summary.toml"])
    end
end

@testset "PB3: an M3 fit with [inputs] physics = a W19 batch writes the same fit.toml (its fit time apart), samples, inducing inputs and scores as with the members' predictions.csv concatenated [PSE GP plan test list 8, PB3]" begin
    mktempdir() do parent
        launch = gm_fixture(parent)
        physics = pb_physics(parent, launch)
        fit = function (name::AbstractString, inputs::AbstractDict)
            change = (c::AbstractDict) -> (c["model"]["kind"] = "M3"; merge!(c["inputs"], inputs); c)
            return gm_smoke("gp_fit.jl", "fit_smoke.toml", mkpath(joinpath(parent, name)); fixture = _ -> launch, change)
        end
        batch = fit("batch", Dict("physics" => physics.batch, "physics_runs_root" => physics.runs_root))
        csv = fit("csv", Dict("physics" => physics.csv))
        # fit_seconds is the one wall-clock entry of fit.toml; every other line must match.
        untimed = (dir::AbstractString) -> filter(l -> !startswith(l, "fit_seconds = "), readlines(joinpath(dir, "fit.toml")))
        @test count(l -> startswith(l, "fit_seconds = "), readlines(joinpath(batch, "fit.toml"))) == 1
        @test untimed(batch) == untimed(csv)
        @test TOML.parsefile(joinpath(batch, "fit.toml"))["kind"] == "M3"
        for file in ("samples.csv", "inducing.csv", "scores.csv", "summary.toml")
            @test read(joinpath(batch, file)) == read(joinpath(csv, file))
        end
        @test length(physics.names) == 3
    end
end

@testset "RR1: an M3 fit reads its results/ inputs from RESULTS_ROOT and its run list and split from the repository, writing the same fit.toml (its fit time apart), samples, inducing inputs and scores as with absolute paths [PSE GP plan test list 9, RR1]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    mktempdir() do parent
        # Nested as deep as the repository path, so that the ".." chain of a path relative to
        # the repository stays inside the fixture from the results root (on a shallow
        # checkout such as CI's it would otherwise reach the run list and split from there too).
        results = mkpath(joinpath(parent, fill("deep", length(splitpath(repository)))..., "results_root"))
        launch = gm_fixture(mkpath(joinpath(results, "launch")))
        physics = pb_physics(mkpath(joinpath(results, "physics")), launch)
        # The run list and split moved out of the results root and named relative to the
        # repository (through ".."), so that only the repository resolves them.
        outside = mkpath(joinpath(parent, "outside"))
        absolute = Dict(
            "batch" => launch["batch"], "runs_root" => launch["runs_root"], "physics" => physics.batch, "physics_runs_root" => physics.runs_root,
            "run_list" => mv(launch["run_list"], joinpath(outside, "run_list.toml")), "split" => mv(launch["split"], joinpath(outside, "split.toml")),
        )
        from_repository = ("run_list", "split")
        relative = Dict(k => (k in from_repository ? relpath(v, repository) : joinpath("results", relpath(v, results))) for (k, v) in absolute)
        @test all(k -> splitpath(relative[k])[1] == "results", setdiff(keys(relative), from_repository))
        @test all(k -> isfile(joinpath(repository, relative[k])) && !isfile(joinpath(results, relative[k])), from_repository)
        m3 = (c::AbstractDict) -> (c["model"]["kind"] = "M3"; c)
        with_absolute = gm_smoke("gp_fit.jl", "fit_smoke.toml", mkpath(joinpath(parent, "absolute")); fixture = _ -> absolute, change = m3)
        config = m3(TOML.parsefile(joinpath(repository, "experiments", "configs", "gp", "fit_smoke.toml")))
        merge!(config["inputs"], relative)
        path = joinpath(mkpath(joinpath(parent, "relative")), "fit_smoke.toml")
        open(io -> TOML.print(io, config), path, "w")
        sandbox = Module(gensym(:rr1))
        Base.include(sandbox, joinpath(repository, "experiments", "gp_fit.jl"))
        main = Base.invokelatest(getglobal, sandbox, :main)
        with_relative = withenv(() -> Base.invokelatest(main, path), "RESULTS_ROOT" => results)
        @test dirname(with_relative) == results
        @test TOML.parsefile(joinpath(with_relative, "config.toml"))["inputs"] == TOML.parsefile(path)["inputs"]
        # fit_seconds is the one wall-clock entry of fit.toml; every other line must match.
        untimed = (dir::AbstractString) -> filter(l -> !startswith(l, "fit_seconds = "), readlines(joinpath(dir, "fit.toml")))
        @test untimed(with_relative) == untimed(with_absolute)
        @test TOML.parsefile(joinpath(with_relative, "fit.toml"))["kind"] == "M3"
        for file in ("samples.csv", "inducing.csv", "scores.csv", "summary.toml")
            @test read(joinpath(with_relative, file)) == read(joinpath(with_absolute, file))
        end
    end
end

@testset "RR9: the selection smoke run with its launch inputs relative results/ paths reads them from RESULTS_ROOT, writes its run there and writes selection.csv, chosen.toml and inducing.csv byte-identical to the absolute-path run's [PSE GP plan test list 10, RR9]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    mktempdir() do parent
        results = rr_results_root(parent)
        launch = gm_fixture(mkpath(joinpath(results, "launch")))
        relative = Dict(k => rr_relative(v, results) for (k, v) in launch)
        @test all(rr_absent, values(relative))
        with_absolute = gm_smoke("gp_selection.jl", "selection_smoke.toml", mkpath(joinpath(parent, "absolute")); fixture = _ -> launch)
        config = TOML.parsefile(joinpath(repository, "experiments", "configs", "gp", "selection_smoke.toml"))
        merge!(config["inputs"], relative)
        path = rr_write(joinpath(parent, "relative", "selection_smoke.toml"), config)
        with_relative = rr_run("gp_selection.jl", path, results)
        @test dirname(with_relative) == results
        @test TOML.parsefile(joinpath(with_relative, "config.toml"))["inputs"] == TOML.parsefile(path)["inputs"]
        for file in ("selection.csv", "chosen.toml", "inducing.csv")
            @test read(joinpath(with_relative, file)) == read(joinpath(with_absolute, file))
        end
    end
end

# Calls of RR_RESOLVERS in experiments/ that need not pass results_root: (file relative to
# the repository, enclosing function, callee).
const RR10_EXCEPTIONS = [
    # read_physics_batch is given paths already resolved: its one caller, gp_physics_table,
    # resolves the batch and its runs root with gp_path(...; results_root).
    ("experiments/common/gp_common.jl", "read_physics_batch", "physics_batch_members"),
]

@testset "RR10: every call in experiments/ to gp_path, restore_fit_run, gp_launch_runs, gp_physics_table and physics_batch_members passes results_root, apart from the commented exceptions, each still present [PSE GP plan test list 10, RR10]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    # The scanner on a snippet: a call over several lines without the keyword is found; the
    # shorthand, the keyword with a value before or after the semicolon, a definition and a
    # docstring are not; a call nested in a passing call is checked on its own; a broadcast
    # call is checked like a plain one.
    snippet = """
    \"\"\"
        gp_path(path, repository) -> String
    \"\"\"
    gp_path(path::AbstractString, repository::AbstractString; results_root::Any = nothing) = path
    function g(x::Any)
        a = gp_path(x, repository; results_root)
        b = restore_fit_run(x, repository; results_root = root)
        c = gp_launch_runs(x, repository, results_root = root)
        d = restore_fit_run(gp_path(x, repository; results_root),
            repository)  # gp_path(x, repository) in a comment
        e = physics_batch_members(x, gp_path(y, repository; results_root))
        f = physics_batch_members(x, y)
        return M.gp_physics_table(x,
            repository; other = 1)
    end
    h(xs::Any) = (gp_path.(xs, repository; results_root), M.gp_path.(xs, repository))
    """
    found = rr_unresolved_calls(snippet, "snippet.jl")
    @test [(c.line, c.callee, c.enclosing) for c in found] ==
        [(9, "restore_fit_run", "g"), (12, "physics_batch_members", "g"), (13, "gp_physics_table", "g"), (16, "gp_path", "h")]
    files = String[]
    for (dir, _, names) in walkdir(joinpath(repository, "experiments"))
        append!(files, joinpath.(dir, filter(endswith(".jl"), names)))
    end
    @test joinpath(repository, "experiments", "common", "gp_common.jl") in files
    calls = reduce(vcat, [rr_unresolved_calls(read(f, String), relpath(f, repository)) for f in files]; init = NamedTuple[])
    excepted = [(c.file, c.enclosing, c.callee) in RR10_EXCEPTIONS for c in calls]
    unresolved = ["$(c.file):$(c.line) ($(c.enclosing)): $(c.text)" for c in calls[.!excepted]]
    @test unresolved == String[]
    # Each exception still names a call, so that the list does not outlive its reason.
    @test sort!(unique((c.file, c.enclosing, c.callee) for c in calls[excepted])) == sort(RR10_EXCEPTIONS)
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

"""
    gm_nc_table(parent::AbstractString, launch::AbstractDict) -> String

A no-correction W19 table under `parent` with a row for every sample of the fixture
`launch` (`nc_rows`: each state summary moved by `nc_offsets`); returns its path.
"""
gm_nc_table(parent::AbstractString, launch::AbstractDict) = nc_w19_csv(joinpath(parent, "w19_no_correction.csv"), nc_rows(nc_launch_samples(launch)))

@testset "NC9: under no correction gp_fit's scores.csv is the restored fit's scores on the scored samples with the table's state summaries, bit for bit, and not those on the recorded samples [PSE GP plan Sec. 11.14, NC9]" begin
    mktempdir() do parent
        launch = gm_fixture(parent)
        csv = gm_nc_table(parent, launch)
        dir = gm_smoke("gp_fit.jl", "fit_smoke.toml", mkpath(joinpath(parent, "fit")); fixture = _ -> launch, change = nc_fit_config(csv))
        settings = pb_call(:gp_fit_settings, TOML.parsefile(joinpath(dir, "config.toml")))
        @test settings.inputs["state_source"] == "no_correction" && settings.model["score_runs"] == "validation"
        restored = pb_call(:restore_fit_run, dir, "/")
        runs = pb_call(:gp_launch_runs, settings.inputs, "/")
        # Checked through the scores; field-level identity of the shared loader gp_run_samples is NC2's.
        # The recorded validation samples, and the same with the table's summaries built here.
        recorded = pb_call(:gp_run_samples, runs.infos, runs.validation)
        moved = [nc_moved(s) for s in recorded]
        @test !isempty(moved)
        table = read_physics(csv, "no_correction")
        levels = settings.coverage_levels
        header = vcat(["run_id", "n", "nlpd"], ["coverage_$(c)" for c in levels])
        scores = (samples::AbstractVector{<:GPSample}) ->
        pb_call(:gp_csv, header, pb_call(:gp_score, restored.fit, samples, physics_vector(samples, table, "Pu"), "Pu", levels).rows)
        written = read(joinpath(dir, "scores.csv"), String)
        @test written == scores(moved)
        @test written != scores(recorded)
    end
end

@testset "NC9: under no correction gp_selection fits on the fitting samples and scores the validation samples with the table's state summaries: every score of selection.csv and inducing.csv is that of those samples, bit for bit, and not that of the recorded ones [PSE GP plan Sec. 11.14, NC9]" begin
    mktempdir() do parent
        launch = gm_fixture(parent)
        csv = gm_nc_table(parent, launch)
        base = ["t_ads_s", "P_I_Pa", "tau_s", "N_bed_CO2_mol", "T_w_mean_K"]
        change = function (c::AbstractDict)
            c["inputs"]["physics"] = csv
            c["inputs"]["state_source"] = "no_correction"
            # State summaries in the base set, so that every score depends on them.
            c["selection"]["base"] = base
            return c
        end
        dir = gm_smoke("gp_selection.jl", "selection_smoke.toml", mkpath(joinpath(parent, "selection")); fixture = _ -> launch, change)
        config = TOML.parsefile(joinpath(dir, "config.toml"))
        settings = Base.invokelatest(pb_function(:gp_fit_settings), config; extra = ("selection",))
        @test settings.inputs["state_source"] == "no_correction" && (settings.model["fit_runs"], settings.model["score_runs"]) == ("fitting", "validation")
        runs = pb_call(:gp_launch_runs, settings.inputs, "/")
        # Checked through the scores; field-level identity of the shared loader gp_run_samples is NC2's.
        recorded = (fitting = pb_call(:gp_run_samples, runs.infos, runs.fitting), scored = pb_call(:gp_run_samples, runs.infos, runs.validation))
        moved = (fitting = [nc_moved(s) for s in recorded.fitting], scored = [nc_moved(s) for s in recorded.scored])
        # A score as gp_selection computes it, on the given fitting and scored samples.
        score = (inputs::AbstractVector{<:AbstractString}, m::Integer, samples::NamedTuple) -> string(
            pb_call(
                :gp_score, pb_call(:gp_fit_once, settings, inputs, m, samples.fitting, nothing, run_rng(config)).fit, samples.scored,
                nothing, "Pu", settings.coverage_levels,
            ).mean_nlpd,
        )
        selection = [split(l, ',') for l in readlines(joinpath(dir, "selection.csv"))]
        @test selection[1] == ["inputs", "mean_nlpd"] && length(selection) >= 2
        @test split(selection[2][1], ' ') == base
        m = config["selection"]["selection_inducing"]
        for (inputs, value) in selection[2:end]
            @test value == score(String.(split(inputs, ' ')), m, moved)
        end
        chosen = String.(TOML.parsefile(joinpath(dir, "chosen.toml"))["inputs"])
        inducing = [split(l, ',') for l in readlines(joinpath(dir, "inducing.csv"))]
        @test inducing[1] == ["m", "mean_nlpd"] && length(inducing) == 1 + length(config["selection"]["inducing_counts"])
        # gp_csv writes m in a row with the Float64 score, so as a Float64 (3.0).
        for (k, value) in inducing[2:end]
            @test value == score(chosen, Int(parse(Float64, k)), moved)
        end
        # The recorded state gives another score, so the checks above can tell them apart.
        @test selection[2][2] != score(base, m, recorded)
    end
end

@testset "NC10: a gp_fit config with state_source = \"no_correction\" and an empty physics (an M1 config), or with a state source other than full_state and no_correction, is refused with its full message before any run directory [PSE GP plan Sec. 11.14, NC10]" begin
    committed = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "gp", "fit_smoke.toml"))
    @test committed["model"]["kind"] == "M1" && committed["inputs"]["physics"] == ""
    mktempdir() do parent
        launch = gm_fixture(parent)
        cases = [
            "no_correction" => "ArgumentError: config [inputs]: state_source = \"no_correction\" takes the state summaries from the no-correction W19 table, which physics must name (also for M1); physics is empty",
            "nocorrection" => "ArgumentError: config [inputs]: state_source must be \"full_state\" or \"no_correction\", got \"nocorrection\"",
        ]
        for (source, expected) in cases
            fit_parent = mkpath(joinpath(parent, source))
            change = (c::AbstractDict) -> (c["inputs"]["state_source"] = source; c)
            @test nc_message(() -> gm_smoke("gp_fit.jl", "fit_smoke.toml", fit_parent; fixture = _ -> launch, change)) == expected
            @test readdir(joinpath(fit_parent, "results")) == String[]
        end
    end
end
