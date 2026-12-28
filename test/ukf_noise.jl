# Tests UF33, UF35, UF36, UF38, UF39, UF40 and UF42 of docs/plans/mpc-ukf-filter.md, Sec. 4
# (the UKF gate's noise, PR 1; test list approved by the user on 2026-12-28 with the
# recommendations of its open points): the functions of the noise script
# experiments/ukf_noise.jl on fabricated profiles, states, error vectors, run directories
# and instrument files, and on N = 5 models of the plant fixture's case (UF36). Every
# profile, state, error and file below is a test input, not a run value. Expected values
# are written out by hand or computed here from public functions the scripts do not
# replace (restrict_state, to_unconstrained, measure), with the round-off bound of each
# comparison stated. Everything is written under mktempdir().
#
# Interfaces these tests fix (the plan names none), all in the sandbox of ukf_noise.jl:
# - `start_gap(plant::BedState, controller::BedState, column::ColumnParameters, R::Real)
#   -> Matrix` (N_c × 5): to_unconstrained of `restrict_state(PlantState(plant), N_c,
#   column, R)` less to_unconstrained of `controller`, columns log P, logit y_CO2, log q_CO2,
#   log q_N2, T (the T_w block is not measured, open point 5);
# - `p0_blocks(gap, T_w_variance) -> Vector` (6): per block the largest squared gap over the
#   cells (open point 7), then T_w_variance (K^2);
# - `fallback_rate_blocks(gap, cycle_duration) -> Vector` (5): per measured block the mean
#   over cells of the squared gap (the RMS squared) per cycle duration (s); the T_w block
#   is not given (its fallback is the user's open choice); `cycle_duration(operating) ->
#   Real` = t_press + t_ads + t_bd + t_evac (s); `check_positive_blocks(values, what)`
#   refuses a block that is not positive, naming it;
# - `q_error(plant_end::BedState, controller_end::BedState) -> Vector` (6N) in the
#   transformed variables; `q_statistic(errors, N, dt) -> (; rate, mean, sd,
#   largest_cell_rate)`, each 6 values per block over samples and cells: the second moment
#   about zero per s (open point 3), the mean, the population SD about the mean, and the
#   largest per-cell second moment per s; `q_covariance(errors, dt) -> Matrix`, the sample
#   covariance about the mean, 1/(n - 1), per s;
# - `interval_ends(plant_model, controller_model, state, position, pieces, stops) -> (;
#   plant, controller)` (BedStates on the controller grid; UF37 fixes its construction);
# - `select_runs(pool, exclude, level, run_list, design, root) -> Vector` of `(; run_id,
#   directory, plant, level, used, reason)`, a run's plant found by its mismatch
#   departures (operating entries aside) in the run list and its level in the design;
#   `draw_samples(rng, runs, samples_per_draw, controller_numerics) -> (; samples,
#   counts)`, samples `(; run_id, plant, cycle, point, label, step, elapsed, t_run)`,
#   counts `(; plant, step, available, drawn)`; `check_source_draw(source_run, runs, root)`;
#   `noise_settings(config, root, repository)`, the interval update_every × sampling_interval
#   of its `closed_loop_config`, the source run complete and of that config's run setup;
# - `mismatch_error(set, state, N_c, column, R, step, feed) -> (; error, compared)` over
#   the filter signals; `mismatch_statistic(errors, compared) -> (; second_moment, count)`;
# - `read_fig3(path)` (its `accuracy_to_sd` the implemented rule), `measurement_noise(fig3,
#   set, mismatch) -> Vector` (R_n's diagonal).
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: controller_estimate, filter_signals
using StableRNGs: StableRNG
using Test
using TOML

@isdefined(un_sandbox) || include("ukf_noise_helpers.jl")

"""
    un_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws, or "" if it throws none; another
exception is rethrown.
"""
function un_refusal(f::Function)
    try
        f()
    catch caught
        caught isa ArgumentError || rethrow()
        return sprint(showerror, caught)
    end
    return ""
end

"""
    un_square_bound(a::Real, b::Real, d::Real) -> Real

A bound on |a^2 - b^2| when |a - b| <= d, with one rounding of each square:
(|a| + |b|) d + eps(a^2) + eps(b^2).
"""
un_square_bound(a::Real, b::Real, d::Real) = (abs(a) + abs(b)) * d + eps(a^2) + eps(b^2)

@testset "UF33: P0 from the start gap: per block the largest squared gap over the cells in the transformed variables, the plant profile mapped by restrict_state; T_w from the config [filter plan UF33; decision 1 of 27 Dec; open points 5, 7; MAP-4; D031]" begin
    model = un_model(2)
    column, R = model.p.column, model.R_M
    # A non-uniform plant profile on N_f = 4 cells and a controller profile on N_c = 2 (test
    # inputs, T_w filled with T as the profiles' rule).
    plant = un_bed([1.2e5, 1.1e5, 1.0e5, 0.9e5], [0.15, 0.12, 0.08, 0.02], [2000.0, 1500.0, 900.0, 200.0], [50.0, 60.0, 70.0, 80.0], [300.0, 310.0, 305.0, 298.0])
    controller = un_bed([1.15e5, 0.95e5], [0.13, 0.05], [1700.0, 500.0], [56.0, 74.0], [303.0, 300.0])
    gap = un_call(:start_gap, plant, controller, column, R)
    zm = to_unconstrained(restrict_state(PlantState(plant), 2, column, R).bed)
    zc = to_unconstrained(controller)
    expected = [zm[(k - 1) * 2 + c] - zc[(k - 1) * 2 + c] for c in 1:2, k in 1:5]
    @test size(gap) == (2, 5)
    # One subtraction of the same transformed values, which the script may evaluate in its
    # own order: within 2 ulp of the larger operand.
    d = [2 * eps(max(abs(zm[(k - 1) * 2 + c]), abs(zc[(k - 1) * 2 + c]))) for c in 1:2, k in 1:5]
    @test all(abs.(gap .- expected) .<= d)
    T_w_variance = 1.0
    p0 = un_call(:p0_blocks, gap, T_w_variance)
    @test length(p0) == 6
    for k in 1:5
        c = argmax(abs.(expected[:, k]))
        @test abs(p0[k] - expected[c, k]^2) <= un_square_bound(gap[c, k], expected[c, k], d[c, k])
    end
    @test p0[6] === T_w_variance
    # The gap in physical variables would differ from these by orders of magnitude (P in Pa
    # against log P); the restriction is not an interpolation: the mapped profile differs
    # from the linear interpolation of the fine cells to the coarse centres here.
    interpolated = [(plant.P[1] + plant.P[2]) / 2, (plant.P[3] + plant.P[4]) / 2]
    @test restrict_state(PlantState(plant), 2, column, R).bed.P != interpolated

    @testset "uniform profiles: the gap is within the restriction's round-off of 0, exactly 0 where restrict_state is the identity" begin
        uniform = (N::Integer) -> un_bed(fill(1.0e5, N), fill(0.1, N), fill(1500.0, N), fill(60.0, N), fill(300.0, N))
        for N_f in (2, 4)
            fine, coarse = uniform(N_f), uniform(2)
            mapped = restrict_state(PlantState(fine), 2, column, R).bed
            identity = all(isequal(getfield(mapped, f), getfield(coarse, f)) for f in (:P, :y, :q, :T))
            @info "UF33: restrict_state $N_f → 2 on uniform profiles is the identity bitwise: $identity"
            g = un_call(:start_gap, fine, coarse, column, R)
            if identity
                @test all(iszero, g)
            else
                # Weights 1 (N_f = 2) or 1/2, 1/2 (exact halvings, exact sum): the counts of
                # un_restrict_bound, blocks 1 to 5.
                bound = reshape(un_restrict_bound(coarse)[1:10], 2, 5)
                @test all(abs.(g) .<= bound)
            end
        end
    end
end

@testset "UF35: the Q statistic by hand: errors in the transformed variables, per block the second moment about zero over samples and cells per s, with the mean, SD and largest-cell values [filter plan UF35; decision 2; open point 3; D031; D032]" begin
    @testset "q_error: a ratio of e in P gives 1 in log P, and so on per block" begin
        controller = un_bed([1.0e5, 2.0e5], [0.1, 0.2], [100.0, 200.0], [10.0, 20.0], [300.0, 310.0])
        logit = (y::Real) -> log(y) - log1p(-y)
        logistic = (x::Real) -> 1 / (1 + exp(-x))
        y_end = logistic.(logit.([0.1, 0.2]) .+ 0.5)
        plant = un_bed(controller.P .* ℯ, y_end, controller.q[1, :] .* ℯ^2, controller.q[2, :] ./ ℯ, controller.T .+ 1.5)
        e = un_call(:q_error, plant, controller)
        expected = [1.0, 1.0, 0.5, 0.5, 2.0, 2.0, -1.0, -1.0, 1.5, 1.5, 1.5, 1.5]
        @test length(e) == 12
        # Per entry: the rounding of the end value (one product, or the logistic's) and of
        # the two transforms and their difference, first order, times 2.
        z = to_unconstrained(plant)
        bound = [
            [2 * 4 * eps(abs(z[j])) for j in 1:2];
            [2 * (4 * eps(y_end[j]) / (y_end[j] * (1 - y_end[j])) + 2 * eps(abs(z[2 + j]))) for j in 1:2];
            [2 * 4 * eps(abs(z[4 + j])) for j in 1:4];
            [2 * 2 * eps(z[8 + j]) for j in 1:4]
        ]
        @test all(abs.(e .- expected) .<= bound)
    end

    @testset "q_statistic on dyadic errors, N = 2, two samples, dt = 5 s" begin
        e1 = [1.0, -1.0, 0.5, 0.5, 2.0, 0.0, -1.0, 1.0, 0.25, 0.75, 1.0, 1.0]
        e2 = [3.0, 1.0, -0.5, 0.5, 0.0, 2.0, 1.0, 1.0, 0.25, -0.25, 0.0, 2.0]
        dt = 5.0
        s = un_call(:q_statistic, [e1, e2], 2, dt)
        # By hand, per block over the 4 values (2 cells x 2 samples):
        second = [3.0, 0.25, 2.0, 1.0, 0.1875, 1.5]
        mean = [1.0, 0.25, 1.0, 0.5, 0.25, 1.0]
        largest = [5.0, 0.25, 2.0, 1.0, 0.3125, 2.5]
        # The sums and means are exact (dyadic); one rounding for the division by dt, one
        # for the square root of the SD.
        @test all(isapprox.(s.rate, second ./ dt; rtol = 2 * eps()))
        @test s.mean == mean
        @test all(isapprox.(s.sd, sqrt.(second .- mean .^ 2); rtol = 2 * eps()))
        @test all(isapprox.(s.largest_cell_rate, largest ./ dt; rtol = 2 * eps()))
    end

    @testset "q_covariance: the sample covariance about the mean, 1/(n - 1), per s, by hand on dyadic errors" begin
        e1 = [1.0, -1.0, 0.5, 0.5, 2.0, 0.0, -1.0, 1.0, 0.25, 0.75, 1.0, 1.0]
        e2 = [3.0, 1.0, -0.5, 0.5, 0.0, 2.0, 1.0, 1.0, 0.25, -0.25, 0.0, 2.0]
        dt = 5.0
        C = un_call(:q_covariance, [e1, e2], dt)
        # Two samples: each deviation is ±(e1 - e2)/2, so the covariance is
        # (e1 - e2)(e1 - e2)ᵀ / 2 (exact, dyadic), divided by dt (one rounding).
        delta = e1 .- e2
        @test size(C) == (12, 12)
        @test all(isapprox.(C, (delta * delta') ./ 2 ./ dt; rtol = eps(), atol = 0.0))
        # About the mean, not about zero: the moment matrix carries the bias, here nonzero.
        @test C != un_call(:q_moment_matrix, [e1, e2], dt)
        @test occursin("two or more", un_refusal(() -> un_call(:q_covariance, [e1], dt)))
    end
end

@testset "UF36: Q is zero when the plant and the controller are the same model: both sides advanced through the same segmentation, every error within restrict_state's round-off of 0; a zero block is refused by the filter's noise reader as not positive definite, with no floor added [filter plan UF36; question 10 (a); julia-code rules]" begin
    plant_model, controller_model = un_model(5), un_model(5)
    (; d, feed, states) = driver_inputs()
    # The start: the fixture's adsorption start mapped to N = 5 (no devices), taken to the
    # fixed point of the controller side's start map (restrict, transform and back, moved
    # into the bounds), so that both sides start from the same state bitwise.
    start_map = (S::PlantState) -> first(controller_estimate(controller_model, to_unconstrained(restrict_state(controller_model, S).bed)))
    S = restrict_state(controller_model, states[2])
    fixed = false
    for _ in 1:50
        next = start_map(S)
        if all(isequal(getfield(next.bed, f), getfield(S.bed, f)) for f in (:P, :y, :q, :T, :T_w))
            fixed = true
            break
        end
        S = next
    end
    @test fixed
    position = CyclePosition(1, :ads, 0.0)
    pieces = [InputPiece{Float64}(:ads, 0.0, d.t_ads, d, feed)]
    stops = [(:ads, 5.0)]
    ends = un_call(:interval_ends, plant_model, controller_model, S, position, pieces, stops)
    e = un_call(:q_error, ends.plant, ends.controller)
    bound = un_restrict_bound(ends.controller)
    @test all(abs.(e) .<= bound)
    # A mean of squares is at most the largest square: per block, the largest bound squared
    # per 5 s, with a few roundings of the mean and the division.
    s = un_call(:q_statistic, [e], 5, 5.0)
    largest = [maximum(abs2, bound[((k - 1) * 5 + 1):(k * 5)]) for k in 1:6]
    @test all(s.rate .<= largest ./ 5.0 .* (1 + 4 * eps()))
    # No floor: exactly zero errors give exactly zero.
    @test un_call(:q_statistic, [zeros(30), zeros(30)], 5, 5.0).rate == zeros(6)

    @testset "a zero block of P0 is refused by the scripts before use, naming the block, with no floor" begin
        message = un_refusal(() -> un_call(:check_positive_blocks, [1.0, 0.0, 1.0, 1.0, 1.0, 1.0], "P0"))
        @test occursin("P0", message) && occursin("logit y_CO2", message) && occursin("not positive", message)
        @test un_call(:check_positive_blocks, [1.0e-300, 1.0, 1.0, 1.0, 1.0, 1.0], "P0") === nothing
    end

    @testset "a zero block of R_v_rate is refused by the closed-loop reader, naming the block" begin
        config = TOML.parsefile(CL_UKF_SMOKE)
        config["estimator"]["ukf"]["noise"]["R_v_rate"][1] = 0.0
        message = un_refusal(() -> call_sandbox(shared_sandbox(CL_SCRIPT), :closed_loop_settings, config))
        @test occursin("R_v_rate", message)
        @test occursin("not positive definite", message)
        @test occursin("log P", message)
    end
end

@testset "UF38: the training states for Q: only runs at the configured level, every run of an excluded draw left out by its departures, warm-up cycles dropped, the same picks from StableRNG(seed), counts per step by each step's share of the cycle; refusals naming the cause [filter plan UF38; decision 2; open point 4; January rule; test rules]" begin
    root, work = mktempdir(), mktempdir()
    draws = Dict(
        "mild_a" => Dict("b_0" => Dict("CO2" => 1.02)), "severe_a" => Dict("b_0" => Dict("CO2" => 1.1)),
        "severe_b" => Dict("b_0" => Dict("CO2" => 0.9)), "severe_x" => Dict("q_sd" => Dict("CO2" => 0.85)),
    )
    levels = Dict("mild_a" => "mild", "severe_a" => "severe", "severe_b" => "severe", "severe_x" => "severe")
    # The run list's form: flat keys, as experiments/configs/mpc_training/launch/run_list.toml.
    flat = Dict(
        "mild_a" => Dict("isotherm.b_0.CO2" => 1.02), "severe_a" => Dict("isotherm.b_0.CO2" => 1.1),
        "severe_b" => Dict("isotherm.b_0.CO2" => 0.9), "severe_x" => Dict("isotherm.q_sd.CO2" => 0.85),
    )
    run_list = joinpath(work, "run_list.toml")
    plants = [Dict("name" => name, "departures" => flat[name]) for name in sort!(collect(keys(flat)))]
    open(io -> TOML.print(io, Dict("plants" => plants)), run_list, "w")
    design = joinpath(work, "design.toml")
    open(io -> TOML.print(io, Dict("plants" => [Dict("name" => n, "level" => l) for (n, l) in sort!(collect(levels))])), design, "w")
    runs = ("A1" => "severe_a", "A2" => "severe_a", "B1" => "severe_b", "M1" => "mild_a", "X1" => "severe_x")
    for (name, plant) in runs
        un_fabricated_run(root, name; departures = draws[plant])
    end
    # The excluded run: another name and kind, the draw of severe_x (as r11, test_r23, is the
    # draw of training_r73).
    un_fabricated_run(root, "closed_loop_gate"; departures = draws["severe_x"])
    pool = collect(first.(runs))
    selected = un_call(:select_runs, pool, ["closed_loop_gate"], "severe", run_list, design, root)
    by_id = Dict(r.run_id => r for r in selected)
    @test sort!(collect(keys(by_id))) == sort(pool)
    @test sort!([r.run_id for r in selected if r.used]) == ["A1", "A2", "B1"]
    @test !by_id["X1"].used && occursin("exclu", by_id["X1"].reason)
    @test !by_id["M1"].used && occursin("level", by_id["M1"].reason)
    @test by_id["X1"].plant == "severe_x" && by_id["M1"].level == "mild"

    @testset "samples: warm-up and cycle ends dropped, positions on both step grids, counts by share, the same picks twice" begin
        numerics = (; max_dt = 1.0, first_dt = 0.05, min_dt = 2.0^-6)
        n = 4
        a = un_call(:draw_samples, StableRNG(7), selected, n, numerics)
        b = un_call(:draw_samples, StableRNG(7), selected, n, numerics)
        @test a.samples == b.samples
        @test all(s -> s.cycle > 1, a.samples)
        @test all(s -> s.label != "cycle_end", a.samples)
        @test all(s -> s.run_id in ("A1", "A2", "B1"), a.samples)
        # 2.2 s and 7.3 s of adsorption lie on neither step grid (smoke numerics on both sides).
        @test all(s -> s.elapsed in (0.0, 0.75), a.samples)
        o = TOML.parsefile(joinpath(root, "A1", "config.toml"))
        p = haghpanah2013_parameters()
        durations = [p.operating.t_press, p.operating.t_ads, p.operating.t_bd, p.operating.t_evac]
        allocation = un_largest_remainder(n, durations)
        # Available per non-warm-up cycle and run: press 1, ads 2 (ads_start, the decision at
        # 0.75 s), bd 1, evac 1; two such cycles; severe_a has two runs, severe_b one.
        available = Dict("severe_a" => [4, 8, 4, 4], "severe_b" => [2, 4, 2, 2])
        for plant in ("severe_a", "severe_b")
            @test all(allocation .<= available[plant])
            for (s, step) in enumerate((:press, :ads, :bd, :evac))
                row = only(filter(c -> c.plant == plant && c.step === step, a.counts))
                @test row.available == available[plant][s]
                @test row.drawn == allocation[s]
                @test count(x -> x.plant == plant && x.step === step, a.samples) == allocation[s]
            end
        end
        @test o["run"]["warmup_cycles"] == 1
    end

    @testset "refusals naming the cause" begin
        message = un_refusal(() -> un_call(:select_runs, [pool; "closed_loop_gate"], ["closed_loop_gate"], "severe", run_list, design, root))
        @test occursin("closed_loop_gate", message)
        message = un_refusal(() -> un_call(:select_runs, pool, ["closed_loop_gate"], "nominal", run_list, design, root))
        @test occursin("nominal", message)
        warm = mktempdir()
        un_fabricated_run(warm, "W1"; departures = draws["severe_a"], warmup = 3)
        warm_runs = un_call(:select_runs, ["W1"], String[], "severe", run_list, design, warm)
        message = un_refusal(() -> un_call(:draw_samples, StableRNG(7), warm_runs, 4, (; max_dt = 1.0, first_dt = 0.05, min_dt = 2.0^-6)))
        @test occursin("sample", message)
        for table in (nothing, "q", "training")
            parsed = TOML.parsefile(UN_SMOKE)
            (table === nothing ? parsed : parsed[table])["unknown_entry"] = 1
            message = un_refusal(() -> un_call(:noise_settings, parsed, mktempdir(), UN_ROOT))
            @test occursin("unknown_entry", message)
        end
        # An excluded run whose draw is no plant of the run list would exclude nothing.
        un_fabricated_run(root, "stray"; departures = Dict("b_0" => Dict("CO2" => 1.5)))
        message = un_refusal(() -> un_call(:select_runs, pool, ["stray"], "severe", run_list, design, root))
        @test occursin("stray", message) && occursin("no plant", message)
    end

    @testset "the source run's draw (the gate's) is never sampled" begin
        @test un_call(:check_source_draw, "closed_loop_gate", selected, root) === nothing
        unexcluded = un_call(:select_runs, pool, String[], "severe", run_list, design, root)
        message = un_refusal(() -> un_call(:check_source_draw, "closed_loop_gate", unexcluded, root))
        @test occursin("X1", message) && occursin("closed_loop_gate", message)
    end

    @testset "noise_settings: the interval from the closed-loop config, the measurement entries before the source run, the source run complete and of the same run setup" begin
        smoke = TOML.parsefile(UN_SMOKE)
        gate = TOML.parsefile(UN_SMOKE_CLOSED_LOOP)
        source_root = (change::Function, finished::Bool) -> begin
            r = mktempdir()
            directory = mkpath(joinpath(r, smoke["source_run"]))
            config = deepcopy(gate)
            config["estimator"] = Dict{String, Any}("kind" => "no_correction")
            config["execution"]["julia_threads"] = 4
            change(config)
            open(io -> TOML.print(io, config), joinpath(directory, "config.toml"), "w")
            provenance = Dict{String, Any}("start_time" => "2026-12-28T08:00:00.000Z")
            finished && (provenance["end_time"] = "2026-12-28T09:00:00.000Z")
            open(io -> TOML.print(io, provenance), joinpath(directory, "provenance.toml"), "w")
            r
        end
        settings = un_call(:noise_settings, smoke, source_root(identity, true), UN_ROOT)
        @test settings.interval == un_smoke_interval()
        @test settings.set.sampling_interval == gate["measurements"]["sampling_interval"]
        @test !haskey(smoke["q"], "interval")
        message = un_refusal(() -> un_call(:noise_settings, smoke, source_root(identity, false), UN_ROOT))
        @test occursin(smoke["source_run"], message) && occursin("end_time", message)
        message = un_refusal(() -> un_call(:noise_settings, smoke, source_root(c -> (c["seed"] += 1), true), UN_ROOT))
        @test occursin(smoke["source_run"], message) && occursin("seed", message)
        message = un_refusal(() -> un_call(:noise_settings, smoke, source_root(c -> (c["controller"]["omega"] = 0.5), true), UN_ROOT))
        @test occursin("controller", message)
        not_ukf = deepcopy(smoke)
        not_ukf["closed_loop_config"] = "experiments/configs/closed_loop_smoke.toml"
        @test occursin("ukf", un_refusal(() -> un_call(:noise_settings, not_ukf, source_root(identity, true), UN_ROOT)))
        # In an empty results root a wrong measurement entry is named, not the source run.
        for (name, value) in (("T_fractions", [0.25, 1.2]), ("wall", "no"))
            changed = deepcopy(smoke)
            changed["measurements"][name] = value
            message = un_refusal(() -> un_call(:noise_settings, changed, mktempdir(), UN_ROOT))
            @test occursin(name, message) && !occursin("source_run", message)
        end
    end
end

@testset "UF39: grid mismatch for R_n: the plant's measure against the filter's observation of the mapped state, zero on equal grids within round-off, exact for linear T, compared only where the plant flags y_out available; the statistic by hand [filter plan UF39; decision 3; open point 10 (a); MEAS-1 to MEAS-5; MAP-4; D030; D031 (i)]" begin
    model = un_model(5)
    column, R, L = model.p.column, model.R_M, model.p.column.L
    (; feed, states) = driver_inputs()
    set = MeasurementSet(; L, T_positions = [0.25 * L, 0.5 * L, 0.75 * L], P_positions = [0.0, L], wall = false, sampling_interval = 2.0)
    signals = filter_signals(set)
    T_rows = findall(startswith("T@"), signals)
    P_rows = findall(startswith("P@"), signals)

    @testset "equal grids: zero within round-off, exactly zero where restrict_state is the identity" begin
        S = PlantState(restrict_state(model, states[2]).bed)
        mapped = restrict_state(S, 5, column, R).bed
        identity = all(isequal(getfield(mapped, f), getfield(S.bed, f)) for f in (:P, :y, :q, :T, :T_w))
        @info "UF39: restrict_state 5 → 5 on the fixture state is the identity bitwise: $identity"
        m = un_call(:mismatch_error, set, S, 5, column, R, :ads, feed)
        @test length(m.error) == length(signals) == length(m.compared)
        if identity
            @test all(iszero, m.error[m.compared])
        else
            # P: the cell's P_c, 11 roundings relative, x2 first order; T: the interpolation of
            # values each within 4 eps(T) (un_restrict_bound) with the same weights both sides,
            # 4 roundings of the interpolation, x2; y: |Δy| <= 5 eps, x2.
            @test all(abs(m.error[i]) <= 22 * eps(maximum(S.bed.P)) for i in P_rows)
            @test all(abs(m.error[i]) <= 16 * eps(maximum(S.bed.T)) for i in T_rows)
            @test all(abs(m.error[i]) <= 10 * eps() for i in 1:2 if m.compared[i])
        end
    end

    @testset "linear T with P proportional to T on 10 → 5 cells: the T mismatch within k eps |T|" begin
        T = [300.0 + 2.0 * j for j in 1:10]
        bed = un_bed(1.0e5 .* T ./ 300.0, fill(0.1, 10), fill(1500.0, 10), fill(60.0, 10), T)
        m = un_call(:mismatch_error, set, PlantState(bed), 5, column, R, :ads, feed)
        # k = 2 (8 roundings of T_c, as un_restrict_bound's 4 with the two-cell sums and the
        # weight products, + 2 x 4 of the two interpolations) = 32.
        @test all(abs(m.error[i]) <= 32 * eps(maximum(T)) for i in T_rows)
    end

    @testset "uniform P and T: zero P mismatch within the same bound on P" begin
        bed = un_bed(fill(1.0e5, 10), fill(0.1, 10), fill(1500.0, 10), fill(60.0, 10), fill(300.0, 10))
        m = un_call(:mismatch_error, set, PlantState(bed), 5, column, R, :ads, feed)
        @test all(abs(m.error[i]) <= 22 * eps(1.0e5) for i in P_rows)
    end

    @testset "y_out compared only where the plant flags it available" begin
        S = states[2]
        @test S.devices !== nothing
        flows = (F::Real) -> begin
            devices = collect(S.devices)
            p = devices[2]
            devices[2] = DeviceState{Float64}(p.P_in, p.T_in, p.y_in, p.P_out, p.T_out, p.y_out, F)
            PlantState(S.bed, Tuple(devices))
        end
        out = un_call(:mismatch_error, set, flows(-1.0e-3), 5, column, R, :ads, feed)
        into = un_call(:mismatch_error, set, flows(1.0e-3), 5, column, R, :ads, feed)
        @test signals[1] == "y_out_L" && signals[2] == "y_out_0"
        @test !out.compared[1]
        @test into.compared[1]
        @test !into.compared[2]
        @test all(into.compared[3:end])
    end

    @testset "the statistic by hand: the second moment about zero over the compared samples" begin
        s = un_call(:mismatch_statistic, [[1.0, 2.0], [3.0, NaN]], [[true, true], [true, false]])
        @test s.second_moment == [5.0, 4.0]
        @test s.count == [2, 1]
    end
end

@testset "UF40: the Fig. 3 data file: read for value, unit, figure reference and the user's check line, refused naming the entry; R_n = (accuracy as one SD)^2 + grid-mismatch variance, from the file's values [filter plan UF40; decision 3; open point 9 (a)]" begin
    before = read(UN_FIG3)
    real = un_call(:read_fig3, UN_FIG3)
    @test real isa NamedTuple
    parsed = TOML.parsefile(UN_FIG3)
    @test haskey(parsed, "checked_by_user")
    @test all(i -> haskey(i, "figure") && !isempty(i["figure"]), parsed["instruments"])
    @test sort!(collect(filter(k -> !endswith(k, "_candidates"), keys(parsed["signals"])))) == ["P", "T", "y_out_0", "y_out_L"]

    model = un_model(5)
    L = model.p.column.L
    set = MeasurementSet(; L, T_positions = [0.25 * L, 0.5 * L, 0.75 * L], P_positions = [0.0, L], wall = false, sampling_interval = 1.0)
    write_fixture = (change::Function) -> begin
        fixture = TOML.parsefile(UN_FIG3)
        fixture["signals"]["y_out_L"] = "A1"
        change(fixture)
        path = joinpath(mktempdir(), "fig3.toml")
        open(io -> TOML.print(io, fixture), path, "w")
        path
    end

    @testset "R_n from the file's values" begin
        fig3 = un_call(:read_fig3, write_fixture(identity))
        instruments = Dict(i["id"] => i for i in parsed["instruments"])
        # The unit conversions at the boundary: bar to Pa, percent of a mole fraction to 1.
        sd = (id::AbstractString, factor::Real) -> begin
            i = instruments[id]
            i["accuracy_unit"] == "percent_full_scale" ? i["accuracy"] / 100 * (i["span"][2] - i["span"][1]) * factor : i["accuracy"]
        end
        sigma = [sd("A1", 0.01), sd("A3", 0.01), sd("PT1-PT4", 1.0e5), sd("PT1-PT4", 1.0e5), sd("T1-T4", 1.0), sd("T1-T4", 1.0), sd("T1-T4", 1.0)]
        mismatch = [1.0e-6, 2.0e-6, 3.0, 4.0, 0.5, 0.25, 0.125]
        R_n = un_call(:measurement_noise, fig3, set, mismatch)
        @test filter_signals(set) == ["y_out_L", "y_out_0", "P@0.0", "P@$L", "T@$(0.25 * L)", "T@$(0.5 * L)", "T@$(0.75 * L)"]
        # A few roundings in the accuracy's conversion and one in the square and the sum.
        @test all(isapprox.(R_n, sigma .^ 2 .+ mismatch; rtol = 8 * eps()))
    end

    @testset "refusals naming the entry" begin
        cases = [
            ("a missing signal type", f -> delete!(f["signals"], "T"), "T"),
            ("an unknown unit", f -> (f["instruments"][3]["accuracy_unit"] = "furlong"), "A1"),
            ("a missing figure reference", f -> delete!(f["instruments"][1], "figure"), "PT1-PT4"),
            ("no check line", f -> delete!(f, "checked_by_user"), "checked_by_user"),
            ("another accuracy rule", f -> (f["accuracy_to_sd"] = "one standard deviation equals half the stated accuracy"), "accuracy_to_sd"),
        ]
        for (what, change, name) in cases
            path = write_fixture(change)
            message = un_refusal(() -> un_call(:measurement_noise, un_call(:read_fig3, path), set, zeros(7)))
            @test occursin(name, message)
        end
        message = un_refusal(() -> un_call(:measurement_noise, un_call(:read_fig3, write_fixture(f -> (f["signals"]["y_out_L"] = "UNCLEAR"))), set, zeros(7)))
        @test occursin("y_out_L", message) && occursin("UNCLEAR", message)
    end

    @testset "the real file: y_out_L takes A2's accuracy (decision 1 of 28 Dec 2026), so R_n is built from it" begin
        @test parsed["signals"]["y_out_L"] == "A2"
        R_n = un_call(:measurement_noise, real, set, zeros(7))
        A2 = only(i for i in parsed["instruments"] if i["id"] == "A2")
        # The conversion percent of full scale of a percent span to a mole fraction: a few roundings.
        @test isapprox(R_n[1], (A2["accuracy"] / 100 * (A2["span"][2] - A2["span"][1]) / 100)^2; rtol = 8 * eps())
    end
    @test read(UN_FIG3) == before
end

@testset "UF42: the fallback Q: per block (RMS over cells of the start gap)^2 per cycle duration, the duration from the config's step durations; the T_w block, which has no start gap, not given [filter plan UF42; decision 2, fallback]" begin
    model = un_model(2)
    column, R = model.p.column, model.R_M
    plant = un_bed([1.2e5, 1.1e5, 1.0e5, 0.9e5], [0.15, 0.12, 0.08, 0.02], [2000.0, 1500.0, 900.0, 200.0], [50.0, 60.0, 70.0, 80.0], [300.0, 310.0, 305.0, 298.0])
    controller = un_bed([1.15e5, 0.95e5], [0.13, 0.05], [1700.0, 500.0], [56.0, 74.0], [303.0, 300.0])
    gap = un_call(:start_gap, plant, controller, column, R)
    o = model.p.operating
    D = un_call(:cycle_duration, o)
    @test D == o.t_press + o.t_ads + o.t_bd + o.t_evac
    rate = un_call(:fallback_rate_blocks, gap, D)
    @test length(rate) == 5
    for k in 1:5
        # The RMS and the largest gap differ on this profile, so the rule is told apart.
        @test sum(abs2, gap[:, k]) / 2 != maximum(abs2, gap[:, k])
        # Two squares, one sum, one halving (exact) and one division: within 4 roundings.
        @test isapprox(rate[k], (sum(abs2, gap[:, k]) / 2) / D; rtol = 4 * eps())
    end
end
