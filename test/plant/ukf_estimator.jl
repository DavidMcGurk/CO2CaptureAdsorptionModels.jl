# Tests of W32 and W33 of docs/plans/mpc-ukf-filter.md, the plumbing that needs no owner
# decision (scoping of 2026-12-23): UF4 (the input part), UF5, UF8 and UF12 of the plan's
# Sec. 4 as restated by the scoping; UF13 (propagate's exact stops), UF14 (FilterNoise's
# checks) and UF15 (UnscentedFilter's construction and initial state), added with them;
# UF13 as changed and UF16, UF17 (the ramp restart at stops off the grid, question 9 (c))
# of the estimate-step table of 2026-12-24; UF14 and UF15 as changed there (positive definite
# covariances, question 10 (a); R_n over the filter signals, question 7 (a); pending and log)
# and UF18 (Q per second times the interval length, question 11 (a)); UF19 (the update
# schedule, question 4 revised 2026-12-24, on hand-made sample times, no simulation).
# The estimate step of the same table: UF6 (H on hand points), UF21, UF22, UF22b, UF25 and
# UF26 (the call's structure, the points carried across calls, question 13 (b)), UF3 as
# restated, the estimate parts of UF4, UF5 and UF8, and UF23 (the controller state moved
# into Mocca's bounds, question 12 (a), and the first-estimate rule (c)); UF9 is retired
# (question 14 (a)). UF11 (the smoke closed loop) is in test/closed_loop_ukf.jl. On the N = 5 controller model of
# the plant fixture's case; every time, decision, noise matrix, weight, sample value and
# sigma point below is a test input, not a design or run value. Nothing is written.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: BOUND_VARIABLES, CarriedPoints, FilterUpdate, advance_segments, advance_until, controller_estimate,
    filter_rows, filter_signals, fold_head, growth_break, input_segments, interval_length, no_moves, observe_points, on_step_grid,
    process_noise, propagate_points, restarted_grid, snap_to_grid, step_grid, update_at_sample, update_groups, update_schedule,
    weighted_mean
using LinearAlgebra
using StableRNGs: StableRNG
using Test

@isdefined(driver_fixtures) || include("driver_helpers.jl")

if !@isdefined(UKF_FIXTURE)
    const UKF_FIXTURE = Ref{Union{Nothing, NamedTuple}}(nothing)
    const UKF_ONE_WORKER_RUN = Ref{Union{Nothing, NamedTuple}}(nothing)
    const UKF_ESTIMATE_FIXTURE = Ref{Union{Nothing, NamedTuple}}(nothing)
    const UKF_UF22_RUN = Ref{Union{Nothing, NamedTuple}}(nothing)
    const UKF_UF25_RUN = Ref{Union{Nothing, NamedTuple}}(nothing)
end

"""
    ukf_controller_model(; ncells::Integer = 5, post_ministep_hook::Any = nothing) -> CycleModel

A controller model of the filter tests: the plant fixture's case on `ncells` cells with the
plant test numerics of `PLANT_NUMERICS` (all but its cell count), fresh simulator.
"""
function ukf_controller_model(; ncells::Integer = 5, post_ministep_hook::Any = nothing)
    (; p) = driver_inputs()
    (; max_dt, first_dt, min_dt, nonlinear_tolerance) = PLANT_NUMERICS
    return cycle_model(
        p; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator = :fresh, bounds = plant_bounds(p),
        post_ministep_hook,
    )
end

"""
    logit(y::Real) -> Real

log(y) - log1p(-y), in the type of `y`.
"""
logit(y::Real) = log(y) - log1p(-y)

"""
    ukf_fixture() -> NamedTuple

The shared inputs of the filter tests: `p`, `d`, `feed`, `measurements` of `driver_inputs`;
`start`, the fixture's state at the start of adsorption restricted to N = 5 cells (no
devices); `at`, its position; `pieces`, two adsorption pieces (0 to 2 s, 2 to 3 s) and
`stops`, one exact stop at 2.5 s; `noise`, `settings`, test noise matrices (R_v_rate,
R_n over the filter signals, P0) and weights;
`L`, `w` the weights; UF12's `sigma` (2L + 1 columns, Eq. 7.52 by hand with a diagonal
square root), `chosen` cells, logit-y_CO2 `rows` and the minus-point `targets`. Built on
the first call.
"""
function ukf_fixture()
    if UKF_FIXTURE[] === nothing
        (; p, d, feed, states, measurements) = driver_inputs()
        N = 5
        L = 6 * N
        start = restrict_state(ukf_controller_model(), states[2])
        at = CyclePosition(1, :ads, 0.0)
        pieces = [InputPiece{Float64}(:ads, 0.0, 2.0, d, feed), InputPiece{Float64}(:ads, 2.0, 3.0, d, feed)]
        stops = [(:ads, 2.5)]
        m = length(filter_signals(measurements))
        noise = FilterNoise(Matrix(1.0e-6I, L, L), Matrix(1.0e-4I, m, m), Matrix(1.0e-4I, L, L), measurements)
        settings = (; alpha = 1.0, beta = 0.0, kappa = 0.0, update_every = 5)
        w = UnscentedWeights(Float64, L, settings.alpha, settings.beta, settings.kappa)
        # UF12: variance only in logit y_CO2 of cells 4 and 5, whose mean is moved to y_CO2 =
        # 1e-9; each minus point lands near 1e-13 and 1e-14, below Mocca's 1e-12, each plus
        # point near 1e-5 (inside).
        chosen = [4, 5]
        targets = [1.0e-13, 1.0e-14]
        rows = N .+ chosen
        x_hat = to_unconstrained(start.bed)
        x_hat[rows] .= logit(1.0e-9)
        s = zeros(L)
        s[rows] .= (x_hat[rows] .- logit.(targets)) ./ w.gamma
        sigma = repeat(x_hat, 1, 2L + 1)
        for i in 1:L
            sigma[i, 1 + i] = x_hat[i] + w.gamma * s[i]
            sigma[i, 1 + L + i] = x_hat[i] - w.gamma * s[i]
        end
        UKF_FIXTURE[] = (; p, d, feed, measurements, start, at, pieces, stops, noise, settings, L, w, sigma, chosen, rows, targets)
    end
    return UKF_FIXTURE[]
end

"""
    test_filter(pool::WorkerPool) -> UnscentedFilter

The filter of the tests on a new N = 5 controller model and `pool`, with the fixture's
measurements, noise and weights.
"""
function test_filter(pool::WorkerPool)
    (; measurements, noise, settings) = ukf_fixture()
    return UnscentedFilter(ukf_controller_model(), pool, measurements, noise; settings...)
end

"""
    with_pool(f::Function, workers::Integer) -> Any

`f(pool)` on a new pool of `workers` N = 5 controller models, closed afterwards.
"""
function with_pool(f::Function, workers::Integer)
    pool = WorkerPool(() -> ukf_controller_model(), workers)
    try
        return f(pool)
    finally
        close(pool)
    end
end

"""
    one_worker_run() -> NamedTuple

`propagate_points` of UF12's sigma points over the fixture's pieces and stop on one worker,
shared by UF5 and UF12. Run on the first call.
"""
function one_worker_run()
    if UKF_ONE_WORKER_RUN[] === nothing
        (; sigma, at, pieces, stops) = ukf_fixture()
        UKF_ONE_WORKER_RUN[] = with_pool(pool -> propagate_points(test_filter(pool), sigma, at, pieces; stops), 1)
    end
    return UKF_ONE_WORKER_RUN[]
end

"""
    caught(f::Function) -> Any

The exception `f()` throws, or `nothing` if it returns.
"""
function caught(f::Function)
    try
        f()
    catch exception
        return exception
    end
    return nothing
end

@testset "UF13: propagate's exact stops: segment ends at the stops, not moved to the grid, and the segment after a stop off the grid restarts the step ramp from first_dt; the rest as PI35; a stop outside the pieces refused before simulating; a stop at the span's end as the next step at 0 s accepted [filter plan Sec. 2, Process model; question 9 (c); D012 revision; determinism]" begin
    (; p, d, feed, start, at) = ukf_fixture()
    o = p.operating
    held = FeedInput(0.12, 0.9 * o.v_feed)
    piece = (step::Symbol, t_start::Real, t_end::Real, f::FeedInput) -> InputPiece{Float64}(step, t_start, t_end, d, f)
    # The hand-written sequence: advance_until on a second model, ends and ramp restarts as
    # written (question 9 (c): the segment after a stop off the grid restarts from first_dt).
    function by_hand(ends::AbstractVector{<:Tuple})
        model = ukf_controller_model()
        state, position, records = start, at, SegmentRecord[]
        for (t_end, f, restart) in ends
            state, position, record = advance_until(model, state, position, t_end, d, f; restart_ramp = restart)
            push!(records, record)
        end
        return state, position, records
    end
    # Returns the requested report steps (s) and the number of report-step ends of each
    # segment, read from the model's ministep hook after the segment.
    function check(pieces::AbstractVector, stops::AbstractVector, ends::AbstractVector{<:Tuple})
        model = ukf_controller_model()
        seen, counted = Vector{Float64}[], Int[]
        segment_hook = (record::SegmentRecord) -> (push!(seen, copy(model.hook.steps)); push!(counted, length(model.hook.ends)))
        state, position, records = propagate(model, start, at, pieces; stops, segment_hook)
        hand_state, hand_position, hand_records = by_hand(ends)
        @test [r.t_end for r in records] == first.(ends)
        @test identical(state, hand_state)
        @test position == hand_position
        @test length(records) == length(hand_records) && all(k -> identical(records[k], hand_records[k]), eachindex(hand_records))
        return seen, counted
    end
    # Steps within ulp(2.0) of the hand values: g, the shift t_s + g and the difference
    # each round once, the difference exactly (Sterbenz); every point is below 4 s.
    near = (steps::AbstractVector, hand::AbstractVector) -> length(steps) == length(hand) && all(abs.(steps .- hand) .<= eps(2.0))
    # The N = 5 model's adsorption grid from 0 is 0.05, 0.15, 0.35, 0.75, 1.55, then whole
    # seconds: 0.5 s and 2.5 s are not on it.
    numerics = ukf_controller_model().numerics
    @test snap_to_grid(0.5, numerics) < 0.5 && snap_to_grid(2.5, numerics) < 2.5
    @testset "(a) stops inside the pieces, off the grid, end segments there; the segment after each restarts the ramp" begin
        seen, _ = check(
            [piece(:ads, 0.0, 2.0, feed), piece(:ads, 2.0, 3.0, feed)], [(:ads, 0.5), (:ads, 2.5)],
            [(0.5, feed, false), (2.0, feed, true), (2.5, feed, false), (3.0, feed, true)],
        )
        # By hand from P3 restarted at the stop: doubling points 0.05, 0.15, 0.35, 0.75 (1.55
        # beyond the end), then the end.
        @test length(seen) == 4 && near(seen[2], [0.05, 0.1, 0.2, 0.4, 0.75]) && near(seen[4], [0.05, 0.1, 0.2, 0.15])
        @test (@inferred propagate(ukf_controller_model(), start, at, [piece(:ads, 0.0, 2.0, feed)]; stops = [(:ads, 0.5)]))[3] isa Vector{SegmentRecord{Float64}}
    end
    @testset "(b) a stop at a piece's end adds no segment" begin
        check([piece(:ads, 0.0, 2.0, feed), piece(:ads, 2.0, 3.0, feed)], [(:ads, 2.0)], [(2.0, feed, false), (3.0, feed, false)])
    end
    @testset "(c) a stop after a piece's end moved to the grid is in the next piece, under its feed, and the segment after it restarts the ramp" begin
        check([piece(:ads, 0.0, 2.3, feed), piece(:ads, 2.3, 3.0, held)], [(:ads, 2.1)], [(2.0, feed, false), (2.1, held, false), (3.0, held, true)])
    end
    @testset "(d) a stop in the next step" begin
        check(
            [piece(:ads, 0.0, o.t_ads, feed), piece(:bd, 0.0, 3.0, feed)], [(:bd, 1.3)],
            [(o.t_ads, feed, false), (1.3, feed, false), (3.0, feed, true)],
        )
    end
    @testset "(e) a stop outside the pieces, or out of order, is refused naming it, before any ministep" begin
        rows = NamedTuple[]
        model = ukf_controller_model(; post_ministep_hook = recording_hook(rows))
        pieces = [piece(:ads, 0.0, 2.0, feed), piece(:ads, 2.0, 3.0, feed)]
        for (stops, named) in (
                ([(:ads, 3.5)], "stop at step ads, 3.5 s"),
                ([(:ads, 2.5), (:ads, 0.5)], "stop at step ads, 0.5 s"),
                ([(:bd, 1.0)], "stop at step bd, 1.0 s"),
                ([(:bd, 0.0)], "stop at step bd, 0.0 s"),
            )
            exception = caught(() -> propagate(model, start, at, pieces; stops))
            @test exception isa ArgumentError && occursin(named, exception.msg)
        end
        @test caught(() -> propagate(model, start, at, InputPiece{Float64}[]; stops = [(:ads, 1.0)])) isa ArgumentError
        @test isempty(rows)
        # Positive control: the hook records the ministeps of an accepted input.
        propagate(model, start, at, pieces; stops = [(:ads, 2.5)])
        @test !isempty(rows)
    end
    @testset "(f) the stop at 0.7 s, refused before the ramp restart (0.05 s then 0.8 s on the step's grid), now runs with the ramp restarted" begin
        seen, counted = check([piece(:ads, 0.0, 2.0, feed)], [(:ads, 0.7)], [(0.7, feed, false), (2.0, feed, true)])
        @test length(seen) == 2 && near(seen[2], [0.05, 0.1, 0.2, 0.4, 0.55])
        @test counted == [length(seen[1]), 5]
    end
    @testset "(g) a stop at the end of the span written as the next step at 0 s is the step's end" begin
        check([piece(:ads, 0.0, o.t_ads, feed)], [(:bd, 0.0)], [(o.t_ads, feed, false)])
        check([piece(:ads, 0.0, o.t_ads, feed)], [(:ads, o.t_ads)], [(o.t_ads, feed, false)])
    end
end

@testset "UF16: restart flags in planning: true only for the segment after a stop off the controller grid; an on-grid stop, a piece end, a step end and a stop at a step end mid-span give false; without stops the plan is PI35's [question 9 (c); D012 revision; PI35]" begin
    (; p, d, feed) = ukf_fixture()
    o = p.operating
    held = FeedInput(0.12, 0.9 * o.v_feed)
    piece = (step::Symbol, t_start::Real, t_end::Real, f::FeedInput) -> InputPiece{Float64}(step, t_start, t_end, d, f)
    model = ukf_controller_model()
    at = CyclePosition(1, :ads, 0.0)
    plan = (pieces::AbstractVector, stops::AbstractVector) -> input_segments(model, at, pieces, stops)
    nostops = Tuple{Symbol, Float64}[]
    a1, a2 = piece(:ads, 0.0, 2.0, feed), piece(:ads, 2.0, 3.0, feed)
    whole = piece(:ads, 0.0, 3.0, feed)
    ads, bd = piece(:ads, 0.0, o.t_ads, feed), piece(:bd, 0.0, 3.0, feed)
    @testset "a stop off the grid: true for the segment after it" begin
        @test plan([a1, a2], [(:ads, 0.5), (:ads, 2.5)]) == [(0.5, a1, false), (2.0, a1, true), (2.5, a2, false), (3.0, a2, true)]
    end
    @testset "a stop on the grid (ads 2.0): false" begin
        @test plan([whole], [(:ads, 2.0)]) == [(2.0, whole, false), (3.0, whole, false)]
    end
    @testset "a piece end, with and without a stop on it: false" begin
        @test plan([a1, a2], nostops) == [(2.0, a1, false), (3.0, a2, false)]
        @test plan([a1, a2], [(:ads, 2.0)]) == [(2.0, a1, false), (3.0, a2, false)]
    end
    @testset "a step end, and a stop at a step end mid-span written either way: false" begin
        for stops in (nostops, [(:ads, o.t_ads)], [(:bd, 0.0)])
            @test plan([ads, bd], stops) == [(o.t_ads, ads, false), (3.0, bd, false)]
        end
    end
    @testset "a stop off the grid in the next step: true after it" begin
        @test plan([ads, bd], [(:bd, 1.3)]) == [(o.t_ads, ads, false), (1.3, bd, false), (3.0, bd, true)]
    end
    @testset "no stops: PI35's hand lists, every flag false" begin
        @test plan([piece(:ads, 0.0, 4.0, feed)], nostops) == [(4.0, piece(:ads, 0.0, 4.0, feed), false)]
        @test plan([piece(:ads, 0.0, 4.3, feed)], nostops) == [(4.0, piece(:ads, 0.0, 4.3, feed), false)]
        merged = [piece(:ads, 0.0, 4.0, feed), piece(:ads, 4.0, 4.3, feed), piece(:ads, 4.3, 6.0, held)]
        @test plan(merged, nostops) == [(4.0, merged[1], false), (6.0, merged[3], false)]
    end
end

@testset "UF17: restarted grids never break the growth limit; the first step is first_dt, the last point t_end bitwise, the points strictly increasing; a shifted point that rounds to t_end is dropped [question 9 (c); closed form of the ramp restart, D012 revision; plan Sec. 2.3, layout P3]" begin
    numerics_list = (
        (; max_dt = PLANT_NUMERICS.max_dt, first_dt = PLANT_NUMERICS.first_dt, min_dt = PLANT_NUMERICS.min_dt),
        # The closed-loop plant's numerics (question 15 (b)): [numerics] of
        # experiments/configs/closed_loop/phase_b/closed_loop_phase_b_r1.toml, from
        # tools/mpc_training_design_launch.toml [numerics] (min_dt provisional there).
        (; max_dt = 0.125, first_dt = 0.00625, min_dt = 0.00390625),
    )
    @testset "property over 1000 draws, numerics $numerics" for numerics in numerics_list
        (; max_dt, first_dt, min_dt) = numerics
        rng = StableRNG(17)
        failures = 0
        for _ in 1:1000
            t_s = 200 * rand(rng)
            while on_step_grid(t_s; numerics...)
                t_s = 200 * rand(rng)
            end
            d = 40 - (40 - min_dt) * rand(rng)
            t_end = t_s + d
            grid = restarted_grid(t_s, t_end; numerics...)
            steps = diff([t_s; grid])
            # A single report step is the whole segment where layout P3 has no point inside it
            # (d at most first_dt, or within min_dt after it, the short-step rule).
            first_ok = length(grid) == 1 ? t_end - t_s < first_dt + min_dt : first(grid) == t_s + first_dt
            ok = growth_break(steps) === nothing && first_ok && last(grid) === t_end && all(diff(grid) .> 0)
            failures += !ok
        end
        @test failures == 0
    end
    @testset "a shifted point that rounds to t_end is dropped (t_s = 99.3 s, d just above the grid point 29 s)" begin
        t_s = 99.3
        t_end = t_s + 29.0
        # Preconditions: 99.3 + 29 rounds up across 128, so d = t_end - t_s (exact, Sterbenz)
        # is above 29 s, the grid point 29 lies inside the segment and is kept by the short-step
        # rule (t_end - 28 s > max_dt), and t_s + 29 is t_end itself.
        @test t_end - t_s > 29.0 && t_end - t_s - 28.0 > 1.0
        relative = step_grid(0.0, t_end - t_s; max_dt = 1.0, first_dt = 0.05, min_dt = 2.0^-6)
        @test 29.0 in relative && t_s + 29.0 == t_end
        grid = restarted_grid(t_s, t_end; max_dt = 1.0, first_dt = 0.05, min_dt = 2.0^-6)
        # By hand: 0.05, 0.15, 0.35, 0.75, 1.55, 2, 3, ..., 28 shifted (32 points), then t_end.
        @test length(grid) == 33
        @test grid[end - 1] == t_s + 28.0 && grid[end] === t_end
        @test all(diff(grid) .> 0)
        @test @inferred(restarted_grid(t_s, t_end; max_dt = 1.0, first_dt = 0.05, min_dt = 2.0^-6)) isa Vector{Float64}
    end
end

@testset "UF14: FilterNoise takes whole R_v_rate (per s), R_n (over the filter signals) and P0 and refuses, naming the matrix, entry and unit, a wrong size, a value that is not finite and asymmetry; a matrix that is not positive definite is refused naming the pivot's variable, with the same verdicts in Float32, Float64 and BigFloat [filter plan W33; questions 10 (a), 11 (a); julia-code rules; wan2001 Table 7.3]" begin
    (; measurements, L) = ukf_fixture()
    m = length(filter_signals(measurements))
    R_v_rate, R_n, P0 = Matrix(1.0e-6I, L, L), Matrix(1.0e-4I, m, m), Matrix(1.0e-4I, L, L)
    function refused(R_v_rate::AbstractMatrix, R_n::AbstractMatrix, P0::AbstractMatrix, named::AbstractString...)
        exception = caught(() -> FilterNoise(R_v_rate, R_n, P0, measurements))
        ok = exception isa ArgumentError && all(text -> occursin(text, exception.msg), named)
        ok || @info "message" exception
        return ok
    end
    with = (A::AbstractMatrix, entries::Pair...) -> (B = copy(A); foreach(e -> (B[first(e)...] = last(e)), entries); B)
    @testset "accepted: the matrices are held as given, copied" begin
        noise = FilterNoise(R_v_rate, R_n, P0, measurements)
        @test identical(noise.R_v_rate, R_v_rate) && identical(noise.R_n, R_n) && identical(noise.P0, P0)
        @test noise.R_v_rate !== R_v_rate && noise.R_n !== R_n && noise.P0 !== P0
    end
    @testset "sizes" begin
        @test refused(R_v_rate[:, 1:(L - 1)], R_n, P0, "R_v_rate is $L x $(L - 1)")
        @test refused(R_v_rate, R_n, P0[1:24, 1:24], "P0 is 24 x 24, expected $L x $L")
        @test refused(Matrix(1.0e-6I, 31, 31), R_n, Matrix(1.0e-4I, 31, 31), "R_v_rate", "multiple of 6")
        @test refused(R_v_rate, R_n[1:(m - 1), 1:(m - 1)], P0, "R_n is $(m - 1) x $(m - 1), expected $m x $m", "filter signals")
    end
    @testset "values that are not finite: the entry, its variables and unit, per s for R_v_rate" begin
        # Index 25: T of cell 5; 3: log P of cell 3; 27: T_w of cell 2 (blocks of 5 cells).
        @test refused(R_v_rate, R_n, with(P0, (25, 25) => NaN), "P0[25, 25] = NaN", "T cell 5", "K^2)")
        @test refused(with(R_v_rate, (3, 27) => Inf, (27, 3) => Inf), R_n, P0, "R_v_rate[3, 27] = Inf", "log P cell 3", "T_w cell 2", "unit K s⁻¹)")
        @test refused(with(R_v_rate, (25, 25) => NaN), R_n, P0, "R_v_rate[25, 25] = NaN", "T cell 5", "unit K^2 s⁻¹)")
        @test refused(with(R_v_rate, (1, 1) => NaN), R_n, P0, "R_v_rate[1, 1] = NaN", "log P cell 1", "unit s⁻¹)")
        # Filter signal 3 is the pressure at z = 0.
        @test refused(R_v_rate, with(R_n, (3, 3) => NaN), P0, "R_n[3, 3] = NaN", "P@0.0", "Pa^2")
    end
    @testset "asymmetry, exact" begin
        @test refused(with(R_v_rate, (2, 7) => 1.0e-7), R_n, P0, "R_v_rate[2, 7] = 1.0e-7", "R_v_rate[7, 2] = 0.0", "not exactly symmetric")
        @test refused(R_v_rate, R_n, with(P0, (1, 2) => nextfloat(0.0)), "P0[1, 2]", "not exactly symmetric")
    end
    @testset "positive definite, the same verdicts in $T" for T in (Float32, Float64, BigFloat)
        Rv, Rn, P = Matrix{T}(R_v_rate), Matrix{T}(R_n), Matrix{T}(P0)
        noise = FilterNoise(Rv, Rn, P, measurements)
        @test noise isa FilterNoise{T} && noise.R_v_rate == Rv && noise.R_n == Rn && noise.P0 == P
        @test noise.R_v_rate !== Rv && noise.R_n !== Rn && noise.P0 !== P
        # Accepted: the smallest positive normal number of T on every diagonal.
        tiny = (n::Integer) -> Matrix{T}(floatmin(T) * I, n, n)
        @test FilterNoise(tiny(L), tiny(m), tiny(L), measurements) isa FilterNoise{T}
        # Refused: a diagonal with one zero (singular, positive semidefinite), naming the
        # variable at the failing pivot.
        @test refused(with(Rv, (3, 3) => zero(T)), Rn, P, "R_v_rate is not positive definite", "log P cell 3")
        @test refused(Rv, with(Rn, (1, 1) => zero(T)), P, "R_n is not positive definite", "y_out_L")
        @test refused(Rv, Rn, with(P, (25, 25) => zero(T)), "P0 is not positive definite", "T cell 5")
        @test refused(Rv, with(Rn, (1, 1) => T(-1.0e-4)), P, "R_n is not positive definite", "y_out_L")
        # Positive diagonal, indefinite: [1 2; 2 1] on the T of cells 1 and 2 (eigenvalues 3
        # and -1); the factorisation fails at the block's second pivot, T of cell 2.
        @test refused(Rv, Rn, with(P, (21, 21) => one(T), (22, 22) => one(T), (21, 22) => T(2), (22, 21) => T(2)), "P0 is not positive definite", "T cell 2")
    end
end

@testset "UF15: UnscentedFilter on the controller's pool: the pool's numerics and the noise sizes checked, R_n over the filter signals (the flows and y_feed left out); the initial state is to_unconstrained of the start with P0, an empty head, no sample pending and an empty log [filter plan W32; question 7 (a); wan2001 Eqs. (7.50), (7.51); D031]" begin
    (; p, measurements, noise, settings, start, L) = ukf_fixture()
    @testset "the filter signals: the outlet compositions, pressures and temperatures, by hand" begin
        # Precondition: the fixture's positions are 0.25, 0.5 and 0.75 of L = 1 m.
        @test p.column.L == 1.0
        @test filter_signals(measurements) == ["y_out_L", "y_out_0", "P@0.0", "P@1.0", "T@0.25", "T@0.5", "T@0.75", "T_w@0.25", "T_w@0.5", "T_w@0.75"]
        @test length(filter_signals(measurements)) == length(signal_names(measurements)) - 4
    end
    @testset "construction" begin
        m = length(filter_signals(measurements))
        all_signals = length(signal_names(measurements))
        # R_n over every signal of the set (flows and y_feed included) is refused.
        exception = caught(() -> FilterNoise(noise.R_v_rate, Matrix(1.0e-4I, all_signals, all_signals), noise.P0, measurements))
        @test exception isa ArgumentError && occursin("R_n is $all_signals x $all_signals, expected $m x $m", exception.msg)
        with_pool(1) do pool
            ukf = UnscentedFilter(ukf_controller_model(), pool, measurements, noise; settings...)
            @test ukf.pool === pool && ukf.noise === noise && ukf.update_every == settings.update_every
            @test ukf.weights.L == L && ukf.weights.alpha == settings.alpha
            @test ukf isa Estimator
            exception = caught(() -> UnscentedFilter(ukf_controller_model(), pool, measurements, noise; settings..., update_every = 0))
            @test exception isa ArgumentError && occursin("update_every = 0", exception.msg)
            # Noise of N = 4 (24 x 24) for the N = 5 model.
            small = FilterNoise(Matrix(1.0e-6I, 24, 24), Matrix(1.0e-4I, m, m), Matrix(1.0e-4I, 24, 24), measurements)
            exception = caught(() -> UnscentedFilter(ukf_controller_model(), pool, measurements, small; settings...))
            @test exception isa ArgumentError && occursin("R_v_rate is 24 x 24, expected $L x $L", exception.msg)
            # The measurement set without wall temperatures has 3 filter signals fewer than the noise's R_n.
            fewer = MeasurementSet(; L = measurements.L, T_positions = measurements.T_positions, P_positions = measurements.P_positions, wall = false, sampling_interval = measurements.sampling_interval)
            exception = caught(() -> UnscentedFilter(ukf_controller_model(), pool, fewer, noise; settings...))
            @test exception isa ArgumentError && occursin("R_n is $m x $m, expected $(m - 3) x $(m - 3)", exception.msg)
        end
        # A pool whose worker models have other numerics (N = 4).
        pool = WorkerPool(() -> ukf_controller_model(; ncells = 4), 2)
        try
            exception = caught(() -> UnscentedFilter(ukf_controller_model(), pool, measurements, noise; settings...))
            @test exception isa ArgumentError && occursin("worker 1", exception.msg) && occursin("numerics", exception.msg)
        finally
            close(pool)
        end
    end
    @testset "initial_estimator_state" begin
        with_pool(1) do pool
            ukf = test_filter(pool)
            position = CyclePosition(1, :press, 0.0)
            est = initial_estimator_state(ukf, start, position)
            @test est isa UnscentedState
            @test identical(est.x_hat, to_unconstrained(start.bed))
            @test identical(est.P, noise.P0) && est.P !== noise.P0
            @test est.position == position
            @test all(iszero, est.head.n) && all(iszero, est.head.E) && all(iszero, est.head.duration)
            @test size(est.head.n) == (2, length(PLANT_DEVICES), length(CYCLE_STEPS))
            @test est.pending === 0
            @test est.log isa Vector && isempty(est.log)
            @test caught(() -> initial_estimator_state(ukf, start, CyclePosition(1, :ads, 2.0))) isa ArgumentError
            ten = driver_inputs().states[2]
            exception = caught(() -> initial_estimator_state(ukf, PlantState(ten.bed), position))
            @test exception isa ArgumentError && occursin("10 cells", exception.msg) && occursin("5", exception.msg)
        end
    end
end

@testset "UF18: Q per second: process_noise is R_v_rate times the interval length, exactly symmetric, refusing a length that is not positive and finite naming it in s; interval_length sums the segment lengths across a step end [question 11 (a); D032; wan2001 Eq. (7.55)]" begin
    (; p, d, feed, measurements, L) = ukf_fixture()
    m = length(filter_signals(measurements))
    # A full, exactly symmetric rate (the upper triangle mirrored), positive definite.
    B = randn(StableRNG(18), L, L)
    R_v_rate = Matrix(Symmetric(B * B' + L * I))
    @test issymmetric(R_v_rate)
    noise = FilterNoise(R_v_rate, Matrix(1.0e-4I, m, m), Matrix(1.0e-4I, L, L), measurements)
    @testset "process_noise(noise, 2.5 s)" begin
        Q = process_noise(noise, 2.5)
        # One multiply per entry: bitwise equal to the product, and symmetric exactly.
        @test Q == 2.5 .* R_v_rate
        @test issymmetric(Q)
        @test @inferred(process_noise(noise, 2.5)) isa Matrix{Float64}
        @test noise.R_v_rate == R_v_rate
    end
    @testset "refused: dt = $dt" for dt in (0.0, -1.0, NaN)
        exception = caught(() -> process_noise(noise, dt))
        @test exception isa ArgumentError && occursin("dt = $dt s", exception.msg)
    end
    @testset "interval_length across the end of adsorption: ads 13 -> 15 s, then bd 0 -> 2 s, is 4 s" begin
        # Precondition: adsorption ends at 15 s under the fixture's decision.
        @test d.t_ads == 15.0
        ads = InputPiece{Float64}(:ads, 13.0, 15.0, d, feed)
        bd = InputPiece{Float64}(:bd, 0.0, 2.0, d, feed)
        at = CyclePosition(1, :ads, 13.0)
        segments = [(15.0, ads, false), (2.0, bd, false)]
        # By hand: (15 - 13) + (2 - 0), each difference exact.
        @test interval_length(at, segments) === 4.0
        @test @inferred(interval_length(at, segments)) isa Float64
        # Within one step, with a stop off the grid: (0.5 - 0) + (2.0 - 0.5).
        whole = InputPiece{Float64}(:ads, 0.0, 2.0, d, feed)
        @test interval_length(CyclePosition(1, :ads, 0.0), [(0.5, whole, false), (2.0, whole, true)]) === 2.0
    end
end

"""
    hand_series(step::Symbol, t::AbstractVector{<:Real}) -> MeasurementSeries{Float64}

A series of one signal of `step` at the step-local sample times `t` (s), its values 0 and
flagged available: the update schedule reads only the steps and times.
"""
function hand_series(step::Symbol, t::AbstractVector{<:Real})
    return MeasurementSeries(step, collect(Float64, t), zeros(1, length(t)), fill(true, 1, length(t)))
end

"""
    update_times(updates::AbstractVector{<:NamedTuple}) -> Vector{Tuple{Symbol, Float64}}

The `(step, t)` of each update of `update_schedule`, in order.
"""
update_times(updates::AbstractVector{<:NamedTuple}) = [(u.step, u.t) for u in updates]

@testset "UF19: update_schedule, by hand: a sample is an update when it is the k-th counted since the last update, the count carried across steps, calls and cycles, or when it is the decision point tau of an adsorption call; no update forced at a cycle end; samples out of order, outside the span (start, end] or a decision call without its sample at tau refused naming the times in s [filter plan Sec. 2, Update cadence; question 4 revised 2026-12-24]" begin
    # Every time below is a test input (s); the expected updates are counted by hand. Exact:
    # the rule counts integers and compares the given times.
    c1 = (step::Symbol, t::Real) -> CyclePosition(1, step, Float64(t))
    @testset "(a) k = 1: every sample is an update" begin
        updates, pending = update_schedule([hand_series(:ads, 21:23)], 0, 1, c1(:ads, 20), c1(:ads, 23))
        @test update_times(updates) == [(:ads, 21.0), (:ads, 22.0), (:ads, 23.0)]
        @test pending == 0
        series = [hand_series(:ads, [24]), hand_series(:bd, 1:2), hand_series(:evac, [1])]
        updates, pending = update_schedule(series, 0, 1, c1(:ads, 23), CyclePosition(2, :press, 0.0))
        @test update_times(updates) == [(:ads, 24.0), (:bd, 1.0), (:bd, 2.0), (:evac, 1.0)]
        @test pending == 0
    end
    @testset "(b) the first call of a run, press 0 -> ads tau = 20 s, t_press 17 s, k = 5: the count runs across press -> ads" begin
        series = [hand_series(:press, 1:17), hand_series(:ads, 1:20)]
        updates, pending = update_schedule(series, 0, 5, c1(:press, 0), c1(:ads, 20))
        # press 5, 10, 15; press 16, 17 then ads 1, 2, 3; ads 8, 13, 18; ads 19, 20 forced.
        @test update_times(updates) ==
            [(:press, 5.0), (:press, 10.0), (:press, 15.0), (:ads, 3.0), (:ads, 8.0), (:ads, 13.0), (:ads, 18.0), (:ads, 20.0)]
        @test pending == 0
        # The sample each update reads: series 2, sample 3 for (ads, 3 s); series 1, sample 15.
        @test (updates[4].series, updates[4].sample) == (2, 3)
        @test (updates[3].series, updates[3].sample) == (1, 15)
        @test (updates[end].series, updates[end].sample) == (2, 20)
    end
    @testset "(c) tau_prev 20 s, tau 29 s, k = 5: updates at 25 and 29 s" begin
        updates, pending = update_schedule([hand_series(:ads, 21:29)], 0, 5, c1(:ads, 20), c1(:ads, 29))
        @test update_times(updates) == [(:ads, 25.0), (:ads, 29.0)]
        @test pending == 0
    end
    @testset "(c') tau = 25 s exactly k samples after tau_prev = 20 s: one update at 25 s" begin
        updates, pending = update_schedule([hand_series(:ads, 21:25)], 0, 5, c1(:ads, 20), c1(:ads, 25))
        @test update_times(updates) == [(:ads, 25.0)]
        @test pending == 0
    end
    @testset "(c'') an update at 28 s by count, tau 29 s: the last interval is 1 s" begin
        updates, pending = update_schedule([hand_series(:ads, 24:29)], 0, 5, c1(:ads, 23), c1(:ads, 29))
        @test update_times(updates) == [(:ads, 28.0), (:ads, 29.0)]
        @test pending == 0
        # The interval of the last update as estimate computes it: the segments stopped at the
        # updates (by hand: 23 -> 28 s, then 28 -> 29 s after a stop), grouped by update_groups,
        # and the second group's interval_length from (ads, 28 s); exact, one difference of times.
        (; d, feed) = ukf_fixture()
        piece = InputPiece{Float64}(:ads, 23.0, 29.0, d, feed)
        groups, tail = update_groups([(28.0, piece, false), (29.0, piece, true)], updates)
        @test length(groups) == 2 && isempty(tail)
        @test interval_length(c1(:ads, 28), groups[2]) === 1.0
    end
    @testset "(d) sampling interval 2 s, tau 4 s then 8 s, k = 5: only the tau updates" begin
        series = [hand_series(:press, [2, 4]), hand_series(:ads, [2, 4])]
        updates, pending = update_schedule(series, 0, 5, c1(:press, 0), c1(:ads, 4))
        @test update_times(updates) == [(:ads, 4.0)]
        @test pending == 0
        updates, pending = update_schedule([hand_series(:ads, [6, 8])], pending, 5, c1(:ads, 4), c1(:ads, 8))
        @test update_times(updates) == [(:ads, 8.0)]
        @test pending == 0
    end
    @testset "(e) a cycle-end call, ads (29, 33] + bd 7 s + evac 6 s, pending 0: counted across the step ends, no update forced at the cycle end; then the next cycle's first decision call carries its pending" begin
        series = [hand_series(:ads, 30:33), hand_series(:bd, 1:7), hand_series(:evac, 1:6)]
        updates, pending = update_schedule(series, 0, 5, c1(:ads, 29), CyclePosition(2, :press, 0.0))
        # ads 30-33 and bd 1; bd 2-6; bd 7 and evac 1-4; evac 5, 6 pending.
        @test update_times(updates) == [(:bd, 1.0), (:bd, 6.0), (:evac, 4.0)]
        @test pending == 2
        c2 = (step::Symbol, t::Real) -> CyclePosition(2, step, Float64(t))
        series = [hand_series(:press, 1:4), hand_series(:ads, 1:10)]
        updates, pending = update_schedule(series, pending, 5, c2(:press, 0), c2(:ads, 10))
        # 2 carried: press 1-3; press 4 and ads 1-4; ads 5-9; ads 10 forced.
        @test update_times(updates) == [(:press, 3.0), (:ads, 4.0), (:ads, 9.0), (:ads, 10.0)]
        @test pending == 0
    end
    @testset "(e') a cycle-end call whose adsorption remainder (29, 29.5] s has no sample" begin
        series = [hand_series(:bd, 1:3), hand_series(:evac, 1:3)]
        updates, pending = update_schedule(series, 0, 5, c1(:ads, 29), CyclePosition(2, :press, 0.0))
        # bd 1-3 and evac 1, 2; evac 3 pending.
        @test update_times(updates) == [(:evac, 2.0)]
        @test pending == 1
    end
    @testset "(e'') a sample at a step end as the update: (ads, t_ads = 33 s) in a cycle-end call; (press, t_press = 5 s) mid-span" begin
        series = [hand_series(:ads, 29:33), hand_series(:bd, 1:2)]
        updates, pending = update_schedule(series, 0, 5, c1(:ads, 28), CyclePosition(2, :press, 0.0))
        @test update_times(updates) == [(:ads, 33.0)]
        @test pending == 2
        series = [hand_series(:press, 1:5), hand_series(:ads, 1:7)]
        updates, pending = update_schedule(series, 0, 5, c1(:press, 0), c1(:ads, 7))
        @test update_times(updates) == [(:press, 5.0), (:ads, 5.0), (:ads, 7.0)]
        @test pending == 0
    end
    @testset "(e''') a cycle with no decision point, press included, pending 1" begin
        series = [hand_series(:press, 1:4), hand_series(:ads, 1:6), hand_series(:bd, 1:3), hand_series(:evac, 1:4)]
        updates, pending = update_schedule(series, 1, 5, c1(:press, 0), CyclePosition(2, :press, 0.0))
        # 1 carried: press 1-4; ads 1-5; ads 6, bd 1-3 and evac 1; evac 2-4 pending.
        @test update_times(updates) == [(:press, 4.0), (:ads, 5.0), (:evac, 1.0)]
        @test pending == 3
    end
    @testset "(f) refused, naming the times in s" begin
        exception = caught(() -> update_schedule([hand_series(:ads, 21:28)], 0, 5, c1(:ads, 20), c1(:ads, 29)))
        @test exception isa ArgumentError && occursin("(ads, 28.0 s)", exception.msg) && occursin("(ads, 29.0 s)", exception.msg)
        exception = caught(() -> update_schedule([hand_series(:ads, Float64[])], 0, 5, c1(:ads, 20), c1(:ads, 21)))
        @test exception isa ArgumentError && occursin("(ads, 21.0 s)", exception.msg)
        exception = caught(() -> update_schedule(typeof(hand_series(:ads, [1]))[], 0, 5, c1(:ads, 20), c1(:ads, 21)))
        @test exception isa ArgumentError && occursin("(ads, 21.0 s)", exception.msg)
        exception = caught(() -> update_schedule([hand_series(:ads, [21, 23, 22])], 0, 5, c1(:ads, 20), c1(:ads, 23)))
        @test exception isa ArgumentError && occursin("(ads, 22.0 s)", exception.msg) && occursin("(ads, 23.0 s)", exception.msg)
        exception = caught(() -> update_schedule([hand_series(:ads, [21, 21])], 0, 5, c1(:ads, 20), c1(:ads, 21)))
        @test exception isa ArgumentError && occursin("(ads, 21.0 s)", exception.msg) && occursin("order", exception.msg)
        series = [hand_series(:ads, 1:2), hand_series(:press, 1:2)]
        exception = caught(() -> update_schedule(series, 0, 5, c1(:press, 0), c1(:ads, 2)))
        @test exception isa ArgumentError && occursin("(press, 1.0 s)", exception.msg) && occursin("(ads, 2.0 s)", exception.msg)
        # The counting inputs at the boundary.
        for (pending, k, name) in ((-1, 5, "pending = -1"), (5, 5, "pending = 5"), (0, 0, "k = 0"))
            exception = caught(() -> update_schedule([hand_series(:ads, 21:25)], pending, k, c1(:ads, 20), c1(:ads, 25)))
            @test exception isa ArgumentError && occursin(name, exception.msg)
        end
    end
    @testset "(g) a sample at or before the span's start, or after its end, refused naming it in s" begin
        exception = caught(() -> update_schedule([hand_series(:ads, 20:25)], 0, 5, c1(:ads, 20), c1(:ads, 25)))
        @test exception isa ArgumentError && occursin("(ads, 20.0 s)", exception.msg) && occursin("start", exception.msg)
        series = [hand_series(:press, [3]), hand_series(:ads, 21:25)]
        exception = caught(() -> update_schedule(series, 0, 5, c1(:ads, 20), c1(:ads, 25)))
        @test exception isa ArgumentError && occursin("(press, 3.0 s)", exception.msg) && occursin("start", exception.msg)
        exception = caught(() -> update_schedule([hand_series(:ads, 21:26)], 0, 5, c1(:ads, 20), c1(:ads, 25)))
        @test exception isa ArgumentError && occursin("(ads, 26.0 s)", exception.msg) && occursin("end", exception.msg)
        series = [hand_series(:ads, 14:15), hand_series(:bd, 1:3)]
        exception = caught(() -> update_schedule(series, 0, 5, c1(:ads, 13), c1(:bd, 2)))
        @test exception isa ArgumentError && occursin("(bd, 3.0 s)", exception.msg) && occursin("end", exception.msg)
        # A sample at the span's end of a call that does not end in adsorption is counted,
        # with no update forced there.
        series = [hand_series(:ads, 14:15), hand_series(:bd, 1:2)]
        updates, pending = update_schedule(series, 0, 5, c1(:ads, 13), c1(:bd, 2))
        @test isempty(updates) && pending == 4
    end
    @testset "(h) a decision call at tau = 0 s (ads 0) refused: no sample is at ads 0 s" begin
        exception = caught(() -> update_schedule([hand_series(:press, 1:4)], 0, 5, c1(:press, 0), c1(:ads, 0)))
        @test exception isa ArgumentError && occursin("(ads, 0.0 s)", exception.msg)
        exception = caught(() -> update_schedule(typeof(hand_series(:ads, [1]))[], 0, 5, c1(:press, 0), c1(:ads, 0)))
        @test exception isa ArgumentError && occursin("(ads, 0.0 s)", exception.msg)
    end
    @testset "@inferred" begin
        series = [hand_series(:press, 1:17), hand_series(:ads, 1:20)]
        updates, pending = @inferred update_schedule(series, 0, 5, c1(:press, 0), c1(:ads, 20))
        @test eltype(updates) == @NamedTuple{step::Symbol, t::Float64, series::Int, sample::Int}
        @test pending isa Int
    end
end

@testset "UF4 (input part): the filter's input carries no plant state or ledger, and is the same whether they are poisoned or absent [closed-loop plan Sec. 2.2; CL5]" begin
    (; d, feed, measurements) = ukf_fixture()
    fx = plant_fixtures()
    with_pool(1) do pool
        ukf = test_filter(pool)
        state = fx.states[2]
        @test state.devices !== nothing
        values = measure(measurements, state, :ads, feed)
        series = [MeasurementSeries(:ads, [2.0], reshape(values.values, :, 1), reshape(values.available, :, 1))]
        ledger = segment_ledger(fx.model, fx.records[1])
        position = CyclePosition(1, :ads, 2.0)
        inputs = [InputPiece{Float64}(:ads, 0.0, 2.0, d, feed)]
        with_access = Observation(1, 1, position, d, 4.0, series, inputs, ledger, state)
        without = Observation(1, 1, position, d, 4.0, series, inputs, ledger, nothing)
        for observation in (with_access, poisoned(with_access), without)
            input = estimator_input(observation, ukf)
            @test input.state === nothing && input.ledger === nothing
            @test identical(input, estimator_input(without, NoCorrection(ukf.model)))
        end
    end
end

@testset "UF12: bound moves at several sigma points: counts worked by hand, merged in item order, the same with 1 and 2 workers [D006 W18 revision; determinism]" begin
    (; sigma, at, pieces, stops, start, rows, chosen, targets, L) = ukf_fixture()
    # Precondition: every value but the chosen logit y_CO2 lies inside Mocca's bounds with a
    # margin far above the transforms' round trip (a few ulp), and every plus point too.
    bounds = MOCCA_BOUNDS
    b = start.bed
    @test minimum(b.P) > 2 * bounds.P[1] && minimum(b.q) > 2 * bounds.q[1] && minimum(b.T) > bounds.T[1] + 1 && minimum(b.T_w) > bounds.T_w[1] + 1
    @test 1.0e-9 < minimum(b.y) && maximum(b.y) < 1 - 1.0e-9
    logistic = z -> 1 / (1 + exp(-big(z)))
    y_plus = [logistic(sigma[r, 1 + r]) for r in rows]
    y_minus = [logistic(sigma[r, 1 + L + r]) for r in rows]
    @test all(y -> 1.0e-11 < y < 1.0e-3, y_plus)
    @test all(k -> 0.5 * targets[k] < y_minus[k] < 2 * targets[k] < 1.0e-12, eachindex(targets))
    m = length(chosen)
    # Distance relative to the bound 1e-12; the logistic in Float64 is within a few ulp of
    # the BigFloat value, and 1e-12 - y has no cancellation (y < 0.1e-12): 8 eps relative.
    distance = maximum(abs(big(1.0e-12) - y) / big(1.0e-12) for y in y_minus)
    one_run = one_worker_run()
    two_run = with_pool(pool -> propagate_points(test_filter(pool), sigma, at, pieces; stops), 2)
    for (label, run) in (("1 worker", one_run), ("2 workers", two_run))
        @testset "$label" begin
            c = run.counts
            @test c.lower.y_CO2 == m && c.upper.y_N2 == m
            @test all(name -> name === :y_CO2 || c.lower[name] == 0, BOUND_VARIABLES)
            @test all(name -> name === :y_N2 || c.upper[name] == 0, BOUND_VARIABLES)
            @test isapprox(c.distance.y_CO2, distance; rtol = 8 * eps())
            @test all(name -> name in (:y_CO2, :y_N2) || c.distance[name] == 0, BOUND_VARIABLES)
        end
    end
    @test identical(one_run.counts, two_run.counts)
    @test identical(one_run.z, two_run.z) && identical(one_run.records, two_run.records) && identical(one_run.states, two_run.states)
    @test size(one_run.z) == (L, 2L + 1) && one_run.position == CyclePosition(1, :ads, 3.0)
    @test all(r -> [x.t_end for x in r] == [2.0, 2.5, 3.0], one_run.records)
end

@testset "UF5: sigma points finishing out of order: 1 and 3 workers give the same end points, records and merged counts bit for bit [determinism; run_jobs item order]" begin
    (; sigma, at, pieces, stops, L) = ukf_fixture()
    n = 2L + 1
    completed = Int[]
    guard = ReentrantLock()
    last_done = Threads.Atomic{Bool}(false)
    # Column 1 finishes only after column n has: the completion order is not the item order.
    hook = function (i::Integer, record::SegmentRecord)
        record.t_end == 3.0 || return nothing
        i == 1 && timedwait(() -> last_done[], 600.0; pollint = 0.005)
        lock(() -> push!(completed, i), guard)
        i == n && (last_done[] = true)
        return nothing
    end
    three = with_pool(pool -> propagate_points(test_filter(pool), sigma, at, pieces; stops, point_hook = hook), 3)
    one = one_worker_run()
    @test length(completed) == n && !issorted(completed)
    @test identical(three.z, one.z)
    @test identical(three.states, one.states)
    @test identical(three.records, one.records)
    @test identical(three.counts, one.counts)
    @test three.position == one.position
end

@testset "UF8: a sigma point that fails stops the propagation with SigmaPointFailed naming its column, step and time in s, the first failing column in item order; the inputs are unchanged [filter plan Sec. 2, Sigma points in parallel; W32]" begin
    (; sigma, at, pieces, stops) = ukf_fixture()
    before = (deepcopy(sigma), deepcopy(at), deepcopy(pieces), deepcopy(stops))
    # Columns 40 and 20 fail in their second segment (from 2.0 s), after the first has ended.
    hook = function (i::Integer, record::SegmentRecord)
        i in (20, 40) && record.t_start == 2.0 && throw(IncompleteSegment(1, :ads, 2.0, 0, 1, 2.0, 2.5))
        return nothing
    end
    exception = with_pool(2) do pool
        caught(() -> propagate_points(test_filter(pool), sigma, at, pieces; stops, point_hook = hook))
    end
    @test exception isa SigmaPointFailed
    if exception isa SigmaPointFailed
        @test exception.index == 20 && exception.step === :ads && exception.t == 2.0
        @test exception.cause isa IncompleteSegment
        message = sprint(showerror, exception)
        @test occursin("column 20", message) && occursin("step ads", message) && occursin("2.0 s", message)
        @test occursin("IncompleteSegment", message)
    end
    @test identical((sigma, at, pieces, stops), before)
end

"""
    hand_samples(set::MeasurementSet, step::Symbol, t::AbstractVector{<:Real}, base::Measurement) -> MeasurementSeries{Float64}

Samples of `step` at the step-local times `t` (s), every signal of `set`: column j holds
`base`'s values with each available temperature (`T@`, `T_w@`) raised by 0.5 j K and each
available pressure (`P@`) by 100 j Pa, so that no two samples are alike, and `base`'s
flags.
"""
function hand_samples(set::MeasurementSet, step::Symbol, t::AbstractVector{<:Real}, base::Measurement)
    names = signal_names(set)
    values = repeat(base.values, 1, length(t))
    for j in eachindex(t), (r, name) in enumerate(names)
        base.available[r] || continue
        startswith(name, "T") && (values[r, j] += 0.5 * j)
        startswith(name, "P@") && (values[r, j] += 100.0 * j)
    end
    return MeasurementSeries(step, collect(Float64, t), values, repeat(base.available, 1, length(t)))
end

"""
    hand_state(model::CycleModel, x_hat::AbstractVector{<:Real}, P::AbstractMatrix{<:Real}, position::CyclePosition; pending::Integer, initial::Union{Nothing, PlantState}) -> UnscentedState

A filter state written by hand: the estimate `x_hat` and covariance `P` (transformed
variables) at `position`, an empty head, `pending` samples counted, an empty log, no
points carried, `initial` as the first-estimate rule's state (question 12 (c)) and no
estimate moves.
"""
function hand_state(
        model::CycleModel, x_hat::AbstractVector{<:Real}, P::AbstractMatrix{<:Real}, position::CyclePosition;
        pending::Integer, initial::Union{Nothing, PlantState},
    )
    (; start) = ukf_fixture()
    head = initial_estimator_state(NoCorrection(model), start, CyclePosition(1, :press, 0.0)).head
    C = BoundCounts{Float64}
    carried = CarriedPoints(zeros(length(x_hat), 0), PlantState{Float64}[], 0.0, no_moves(Float64))
    return UnscentedState(
        Vector{Float64}(x_hat), Matrix{Float64}(P), position, head, Int(pending), FilterUpdate{Float64, C}[], carried, initial, C[],
    )
end

"""
    estimate_fixture() -> NamedTuple

The inputs of the estimate tests: `base_ads`, `base_bd`, the plant fixture's signals at the
end of adsorption and of blowdown (with devices); `a1`, `a2`, the fixture's two adsorption
pieces; UF22's `input` (ads 0 -> 3 s, samples at 1, 2 and 3 s) and its start `s0`-making
values `x0` (`to_unconstrained` of the fixture's start) and `P0`. Built on the first call.
"""
function estimate_fixture()
    if UKF_ESTIMATE_FIXTURE[] === nothing
        (; measurements, feed, start, pieces, noise) = ukf_fixture()
        fx = plant_fixtures()
        base_ads = measure(measurements, fx.states[3], :ads, feed)
        base_bd = measure(measurements, fx.states[4], :bd, feed)
        a1, a2 = pieces
        input = EstimatorInput(CyclePosition(1, :ads, 3.0), [a1, a2], [hand_samples(measurements, :ads, [1.0, 2.0, 3.0], base_ads)], nothing, nothing)
        UKF_ESTIMATE_FIXTURE[] = (; base_ads, base_bd, a1, a2, input, x0 = to_unconstrained(start.bed), P0 = copy(noise.P0))
    end
    return UKF_ESTIMATE_FIXTURE[]
end

"""
    k_filter(pool::WorkerPool, k::Integer) -> UnscentedFilter

The test filter on a new N = 5 controller model and `pool` with `update_every = k`.
"""
function k_filter(pool::WorkerPool, k::Integer)
    (; measurements, noise, settings) = ukf_fixture()
    return UnscentedFilter(ukf_controller_model(), pool, measurements, noise; settings..., update_every = k)
end

"""
    uf22_start(model::CycleModel) -> UnscentedState

UF22's start: the fixture's start in the transformed variables with P0 at ads 0 s, one sample
pending, and the start as the first-estimate rule's state.
"""
function uf22_start(model::CycleModel)
    (; start) = ukf_fixture()
    (; x0, P0) = estimate_fixture()
    return hand_state(model, x0, P0, CyclePosition(1, :ads, 0.0); pending = 1, initial = start)
end

"""
    by_hand_step(ukf::UnscentedFilter, x::AbstractVector{<:Real}, P::AbstractMatrix{<:Real}, position::CyclePosition, segments::AbstractVector{<:Tuple}, dt::Real, series::MeasurementSeries, sample::Integer, step::Symbol, feed::FeedInput) -> NamedTuple

One filter step written out from the core: the sigma points of `x`, `P` propagated through
`segments` from `position` (`propagate_points`), the predict with `process_noise(dt)`
(Eqs. 7.52-7.55), and the update with the filter signals of sample `sample` of `series`
(Eqs. 7.56-7.63, H = `observe_points` in `step` under `feed`). Returns `(; run, x, P, used)`.
"""
function by_hand_step(
        ukf::UnscentedFilter, x::AbstractVector{<:Real}, P::AbstractMatrix{<:Real}, position::CyclePosition,
        segments::AbstractVector{<:Tuple}, dt::Real, series::MeasurementSeries, sample::Integer, step::Symbol, feed::FeedInput,
    )
    w = ukf.weights
    run = propagate_points(ukf, sigma_points(x, P, w), position, segments)
    x_pred, P_pred, _ = unscented_predict(_ -> run.z, x, P, process_noise(ukf.noise, dt), w)
    rows = filter_rows(ukf.measurements)
    y, available = series.values[rows, sample], series.available[rows, sample]
    x_new, P_new, used = unscented_update(Z -> observe_points(ukf.measurements, Z, step, feed), x_pred, P_pred, y, available, ukf.noise.R_n, w)
    return (; run, x = x_new, P = P_new, used)
end

"""
    uf22_run() -> NamedTuple

UF22's call on one worker with k = 2, run once: the start `s0` and a deep copy `before`, the
outputs `controller` and `est`, the column-1 segment ends `ends`, records `records` and
requested report steps `seen` (from the worker's ministep clock), the propagation results
`results`, and the reference written out from the core (`by_hand_step` twice: `step1`,
`step2`). Run on the first call.
"""
function uf22_run()
    if UKF_UF22_RUN[] === nothing
        (; feed, d) = ukf_fixture()
        (; a1, a2, input) = estimate_fixture()
        UKF_UF22_RUN[] = with_pool(1) do pool
            ukf = k_filter(pool, 2)
            s0 = uf22_start(ukf.model)
            before = deepcopy(s0)
            worker = pool.models[1]
            ends, seen, records = Float64[], Vector{Float64}[], SegmentRecord[]
            point_hook = function (i::Integer, record::SegmentRecord)
                i == 1 || return nothing
                push!(ends, record.t_end)
                push!(seen, copy(worker.hook.steps))
                push!(records, record)
                return nothing
            end
            results = Any[]
            propagation_hook = (result::NamedTuple) -> (push!(results, result); nothing)
            started = time()
            controller, est = estimate(ukf, s0, input; point_hook, propagation_hook)
            seconds = time() - started
            series = only(input.measurements)
            step1 = by_hand_step(ukf, s0.x_hat, s0.P, s0.position, [(1.0, a1, false)], 1.0, series, 1, :ads, feed)
            step2 = by_hand_step(ukf, step1.x, step1.P, step1.run.position, [(2.0, a1, true), (3.0, a2, false)], 2.0, series, 3, :ads, feed)
            (; ukf, s0, before, controller, est, ends, seen, records, results, step1, step2, seconds)
        end
    end
    return UKF_UF22_RUN[]
end

@testset "UF6: H on hand points: the filter signals in order, read from the bed of each point (the end cell's gas for the outlet fractions), available by the step as MEAS-1 to MEAS-5 give it for a state without devices; a signal is used only if the plant and every point flag it, counted [filter plan Sec. 2, Measurement function; question 7 (a); D030; D031; MEAS-1 to MEAS-5]" begin
    (; measurements, feed, start, L) = ukf_fixture()
    (; base_ads, x0) = estimate_fixture()
    set = measurements
    N = L ÷ 6
    # Hand points: the start and two points 1e-3 off it in every transformed variable.
    sigma = hcat(x0, x0 .+ 1.0e-3, x0 .- 1.0e-3)
    names = filter_signals(set)
    @test names == ["y_out_L", "y_out_0", "P@0.0", "P@1.0", "T@0.25", "T@0.5", "T@0.75", "T_w@0.25", "T_w@0.5", "T_w@0.75"]
    # Device-free availability by hand (measurement.jl, measure): product open in ads and
    # bd, extract in evac; pressures and temperatures always.
    expected_flags = Dict(
        :press => [false, false], :ads => [true, false], :bd => [true, false], :evac => [false, true],
    )
    @testset "step $step" for step in (:press, :ads, :bd, :evac)
        values, available = observe_points(set, sigma, step, feed)
        @test size(values) == size(available) == (length(names), 3)
        for i in 1:3
            bed = from_unconstrained(sigma[:, i])
            @test available[:, i] == [expected_flags[step]; fill(true, 8)]
            @test isequal(values[1, i], expected_flags[step][1] ? bed.y[1, N] : NaN)
            @test isequal(values[2, i], expected_flags[step][2] ? bed.y[1, 1] : NaN)
            @test values[3, i] === bed.P[1] && values[4, i] === bed.P[N]
            @test values[6, i] === bed.T[3] && values[9, i] === bed.T_w[3]
            # Linear interpolation between the centres 0.1 and 0.3 m: 4 eps of the largest
            # temperature covers the weight, the difference and the sum.
            @test abs(values[5, i] - (0.25 * bed.T[1] + 0.75 * bed.T[2])) <= 4 * eps(maximum(bed.T))
        end
        @test @inferred(observe_points(set, sigma, step, feed)) isa Tuple{Matrix{Float64}, Matrix{Bool}}
    end
    @testset "the mask and its counts, by hand, in adsorption" begin
        # Precondition: the plant flags y_out_L available and y_out_0 not at the end of
        # adsorption; every pressure and temperature available.
        rows = filter_rows(set)
        @test base_ads.available[rows] == [true; false; fill(true, 8)]
        with_pool(1) do pool
            ukf = k_filter(pool, 2)
            P_pred = Matrix(1.0e-4I, L, L)
            update = (series::MeasurementSeries) -> update_at_sample(ukf, x0, P_pred, series, 1, feed)
            plant = hand_samples(set, :ads, [1.0], base_ads)
            _, _, used = update(plant)
            # 1 outlet fraction, 2 pressures, 3 + 3 temperatures used; y_out_0 left out.
            @test used == [true; false; fill(true, 8)] && count(used) == 9 && count(!, used) == 1
            # The plant flags y_out_L unavailable while every point flags it available: not used.
            off = MeasurementSeries(:ads, plant.t, copy(plant.values), copy(plant.available))
            off.values[1, 1], off.available[1, 1] = NaN, false
            _, _, used = update(off)
            @test used == [false; false; fill(true, 8)] && count(used) == 8
            # The plant flags y_out_0 available, with a value, while every point flags it
            # unavailable (extract closed in adsorption): not used.
            on = MeasurementSeries(:ads, plant.t, copy(plant.values), copy(plant.available))
            on.values[2, 1], on.available[2, 1] = 0.1, true
            _, _, used = update(on)
            @test used == [true; false; fill(true, 8)] && count(used) == 9
        end
    end
end

@testset "UF22: estimate's structure: updates at the scheduled samples only (1 s by count, 3 s by count and tau; 2 s unused), one predict per update with dt 1 s and 2 s, segment ends at 1, 2 and 3 s, the ramp restarted only after 1 s, the head from the central point, the controller state moved from from_unconstrained(x_hat) without devices, the position propagated and checked; equal to the filter written out from the core [filter plan Sec. 2; questions 4, 9 (c), 11 (a), 12 (a); wan2001 Table 7.3; determinism]" begin
    (; L) = ukf_fixture()
    (; input) = estimate_fixture()
    run = uf22_run()
    (; ukf, s0, controller, est, step1, step2) = run
    @info "UF22: one estimate call (2 predicts x 61 points, one worker)" seconds = run.seconds
    # The segments of column 1, ends at both update times and at the piece end.
    @test run.ends == [1.0, 2.0, 3.0]
    # Report steps by hand from P3: 0 -> 1 s and the restart 1 -> 2 s each 0.05, 0.1, 0.2,
    # 0.4, then the remainder 0.25; 2 -> 3 s on the step's grid, one step of 1 s. Within
    # ulp(2.0): g, the shift and the difference each round once.
    near = (steps::AbstractVector, hand::AbstractVector) -> length(steps) == length(hand) && all(abs.(steps .- hand) .<= eps(2.0))
    @test length(run.seen) == 3
    @test near(run.seen[1], [0.05, 0.1, 0.2, 0.4, 0.25]) && near(run.seen[2], [0.05, 0.1, 0.2, 0.4, 0.25]) && near(run.seen[3], [1.0])
    # Two predicts, the second continuing from the first's position.
    @test length(run.results) == 2
    @test identical(run.results[1].z, step1.run.z) && identical(run.results[2].z, step2.run.z)
    # The estimate and its covariance equal the filter written out from the core.
    @test identical(est.x_hat, step2.x) && identical(est.P, step2.P)
    # One log row per update: its time, dt, signals used and left out (by hand: 9 and 1,
    # UF6), and the bound moves of its predict.
    @test identical(
        est.log,
        [FilterUpdate(:ads, 1.0, 1.0, 9, 1, step1.run.counts), FilterUpdate(:ads, 3.0, 2.0, 9, 1, step2.run.counts)],
    )
    @test count(step1.used) == 9 && count(step2.used) == 9
    @test est.pending == 0
    # No points carried: the call ends at an update (tau).
    @test isempty(est.carried.states) && size(est.carried.z) == (L, 0) && est.carried.dt == 0.0
    # The head: fold_head of the central point's records, in order.
    head = fold_head(ukf.model, s0.head, [step1.run.records[1]; step2.run.records[1]])
    @test identical(est.head, head) && identical(controller.head, head)
    expected = [step1.run.records[1]; step2.run.records[1]]
    @test length(run.records) == 3 && all(k -> identical(run.records[k], expected[k]), 1:3)
    # The controller state: from_unconstrained(x_hat) moved into Mocca's bounds, counted.
    moved, counts = controller_estimate(ukf.model, est.x_hat)
    @test identical(controller.state, moved) && controller.state.devices === nothing
    @test identical(est.moves, [counts])
    # The position: propagated, equal to the input's.
    @test controller.position == est.position == run.results[2].position == input.position
    # The first-estimate rule no longer applies after a predict and an update (UF23 (c)).
    @test est.initial === nothing
    # The input state is not changed.
    @test identical(s0, run.before)
end

@testset "UF22b: an input whose pieces end, on the controller grid, before its position is refused naming both positions, before any propagation; a series with the wrong number of signals refused [filter plan Sec. 2; NoCorrection's position; julia-code rules]" begin
    (; d, feed, measurements) = ukf_fixture()
    (; x0, P0, base_bd) = estimate_fixture()
    with_pool(1) do pool
        ukf = k_filter(pool, 2)
        s = hand_state(ukf.model, x0, P0, CyclePosition(1, :bd, 0.0); pending = 0, initial = nothing)
        calls = Threads.Atomic{Int}(0)
        point_hook = (i::Integer, record::SegmentRecord) -> (Threads.atomic_add!(calls, 1); nothing)
        # Blowdown 0 -> 2.5 s: the piece's end moves to the grid point 2.0 s.
        input = EstimatorInput(CyclePosition(1, :bd, 2.5), [InputPiece{Float64}(:bd, 0.0, 2.5, d, feed)], MeasurementSeries{Float64}[], nothing, nothing)
        exception = caught(() -> estimate(ukf, s, input; point_hook))
        @test exception isa ArgumentError && occursin("bd, 2.0 s", exception.msg) && occursin("bd, 2.5 s", exception.msg)
        @test calls[] == 0
        # A series with 3 signals for a set of 16.
        series = MeasurementSeries(:bd, [1.0], zeros(3, 1), fill(true, 3, 1))
        input = EstimatorInput(CyclePosition(1, :bd, 2.0), [InputPiece{Float64}(:bd, 0.0, 2.0, d, feed)], [series], nothing, nothing)
        exception = caught(() -> estimate(ukf, s, input; point_hook))
        @test exception isa ArgumentError && occursin("3 signals", exception.msg) && occursin("$(length(signal_names(measurements)))", exception.msg)
        @test calls[] == 0
    end
end

@testset "UF21: data the filter does not use is never read: the unused sample, and the flows and y_feed of the used samples, NaN and flagged available, give every output bitwise equal, in UF22's call and in a call whose last sample is unused [filter plan Sec. 2, Update cadence; question 7 (a); determinism]" begin
    (; measurements) = ukf_fixture()
    (; input) = estimate_fixture()
    run = uf22_run()
    names = signal_names(measurements)
    series = only(input.measurements)
    values, available = copy(series.values), copy(series.available)
    # The sample at 2 s is not an update (k = 2, one pending).
    values[:, 2] .= NaN
    available[:, 2] .= true
    for name in ("F_out_L", "F_out_0", "y_feed", "F_feed"), j in (1, 3)
        r = findfirst(==(name), names)
        values[r, j] = NaN
        available[r, j] = true
    end
    poisoned_input = EstimatorInput(input.position, input.pieces, [MeasurementSeries(:ads, series.t, values, available)], nothing, nothing)
    controller, est = with_pool(1) do pool
        ukf = k_filter(pool, 2)
        estimate(ukf, uf22_start(ukf.model), poisoned_input)
    end
    @test identical(controller, run.controller)
    @test identical(est, run.est)
    @testset "a call whose last sample is unused: bd 0 -> 2 s, samples at 1 and 2 s, k = 2, one pending" begin
        (; d, feed) = ukf_fixture()
        (; x0, P0, base_bd) = estimate_fixture()
        piece = InputPiece{Float64}(:bd, 0.0, 2.0, d, feed)
        clean = hand_samples(measurements, :bd, [1.0, 2.0], base_bd)
        values, available = copy(clean.values), copy(clean.available)
        # The sample at 2 s, the last of the series and of the call, is counted, not an update.
        values[:, 2] .= NaN
        available[:, 2] .= true
        for name in ("F_out_L", "F_out_0", "y_feed", "F_feed")
            r = findfirst(==(name), names)
            values[r, 1] = NaN
            available[r, 1] = true
        end
        runs = with_pool(1) do pool
            ukf = k_filter(pool, 2)
            map([clean, MeasurementSeries(:bd, clean.t, values, available)]) do given
                s = hand_state(ukf.model, x0, P0, CyclePosition(1, :bd, 0.0); pending = 1, initial = nothing)
                estimate(ukf, s, EstimatorInput(CyclePosition(1, :bd, 2.0), [piece], [given], nothing, nothing))
            end
        end
        # Precondition, by hand: one update, at (bd, 1 s); the sample at 2 s left pending.
        est = runs[1][2]
        @test length(est.log) == 1 && (est.log[1].step, est.log[1].t) == (:bd, 1.0) && est.pending == 1
        @test identical(runs[2][1], runs[1][1])
        @test identical(runs[2][2], runs[1][2])
    end
end

@testset "UF4 (estimate part): CL5 for the filter: estimate on the input of an Observation with the plant state and ledger poisoned, and on an input carrying them poisoned, equals the clean call bitwise [closed-loop plan Sec. 2.2; CL5]" begin
    (; d) = ukf_fixture()
    (; input) = estimate_fixture()
    run = uf22_run()
    fx = plant_fixtures()
    ledger = segment_ledger(fx.model, fx.records[1])
    observation = Observation(1, 1, input.position, d, 4.0, input.measurements, input.pieces, ledger, fx.states[2])
    bad = poisoned(observation)
    inputs = (
        estimator_input(observation, run.ukf),
        estimator_input(bad, run.ukf),
        EstimatorInput(input.position, input.pieces, input.measurements, bad.state, bad.ledger),
    )
    @test isnan(first(bad.ledger.n)) && isnan(first(bad.state.bed.P))
    with_pool(1) do pool
        ukf = k_filter(pool, 2)
        for (k, given) in enumerate(inputs)
            controller, est = estimate(ukf, uf22_start(ukf.model), given)
            @test identical(controller, run.controller)
            @test identical(est, run.est)
        end
    end
end

@testset "UF5 (estimate part): UF22's call with 1 and 3 workers, the points finishing out of order: every output bitwise equal [determinism; run_jobs item order]" begin
    (; L) = ukf_fixture()
    (; input) = estimate_fixture()
    run = uf22_run()
    n = 2L + 1
    completed = Int[]
    guard = ReentrantLock()
    last_done = Threads.Atomic{Bool}(false)
    # In the second predict, column 1 finishes only after column n has.
    hook = function (i::Integer, record::SegmentRecord)
        record.t_end == 3.0 || return nothing
        i == 1 && timedwait(() -> last_done[], 600.0; pollint = 0.005)
        lock(() -> push!(completed, i), guard)
        i == n && (last_done[] = true)
        return nothing
    end
    controller, est = with_pool(3) do pool
        ukf = k_filter(pool, 2)
        estimate(ukf, uf22_start(ukf.model), input; point_hook = hook)
    end
    @test length(completed) == n && !issorted(completed)
    @test identical(controller, run.controller)
    @test identical(est, run.est)
end

@testset "UF8 (estimate part): a sigma point that fails in the second predict, after the update at 1 s, ends the call with SigmaPointFailed naming its column, step and time in s; the passed filter state is unchanged [filter plan Sec. 2, Sigma points in parallel]" begin
    (; input) = estimate_fixture()
    # Column 20 fails in the segment from 2 s, after its segment 1 -> 2 s has ended.
    hook = function (i::Integer, record::SegmentRecord)
        i == 20 && record.t_start == 2.0 && throw(IncompleteSegment(1, :ads, 2.0, 0, 1, 2.0, 2.5))
        return nothing
    end
    s0, before, exception = with_pool(2) do pool
        ukf = k_filter(pool, 2)
        s0 = uf22_start(ukf.model)
        before = deepcopy(s0)
        s0, before, caught(() -> estimate(ukf, s0, input; point_hook = hook))
    end
    @test exception isa SigmaPointFailed
    if exception isa SigmaPointFailed
        @test exception.index == 20 && exception.step === :ads && exception.t == 2.0
        @test exception.cause isa IncompleteSegment
        message = sprint(showerror, exception)
        @test occursin("column 20", message) && occursin("step ads", message) && occursin("2.0 s", message)
    end
    @test identical(s0, before)
end

"""
    uf25_run() -> NamedTuple

UF25's call and UF26's next call on one worker with k = 3, run once, and their references
written out from the core. Run on the first call.
"""
function uf25_run()
    if UKF_UF25_RUN[] === nothing
        (; measurements, feed, d) = ukf_fixture()
        (; base_ads, base_bd, x0, P0) = estimate_fixture()
        UKF_UF25_RUN[] = with_pool(1) do pool
            ukf = k_filter(pool, 3)
            w = ukf.weights
            # Late adsorption (14 s of 15 s) with the start's bed, a test input; two samples pending.
            s0 = hand_state(ukf.model, x0, P0, CyclePosition(1, :ads, 14.0); pending = 2, initial = nothing)
            ads = InputPiece{Float64}(:ads, 14.0, 15.0, d, feed)
            bd = InputPiece{Float64}(:bd, 0.0, 2.0, d, feed)
            samples_ads = hand_samples(measurements, :ads, [15.0], base_ads)
            samples_bd = hand_samples(measurements, :bd, [1.0], base_bd)
            input = EstimatorInput(CyclePosition(1, :bd, 2.0), [ads, bd], [samples_ads, samples_bd], nothing, nothing)
            started = time()
            controller, est = estimate(ukf, s0, input)
            seconds_25 = time() - started
            # Reference: the update at (ads, 15 s), the step's end; then the tail to (bd, 2 s).
            update = by_hand_step(ukf, s0.x_hat, s0.P, s0.position, [(15.0, ads, false)], 1.0, samples_ads, 1, :ads, feed)
            tail = propagate_points(ukf, sigma_points(update.x, update.P, w), update.run.position, [(2.0, bd, false)])
            # UF26: the next call, bd 2 -> 4 s, samples at 3 and 4 s.
            bd2 = InputPiece{Float64}(:bd, 2.0, 4.0, d, feed)
            samples_next = hand_samples(measurements, :bd, [3.0, 4.0], base_bd)
            next_input = EstimatorInput(CyclePosition(1, :bd, 4.0), [bd2], [samples_next], nothing, nothing)
            started = time()
            controller_26, est_26 = estimate(ukf, est, next_input)
            seconds_26 = time() - started
            # Reference: the carried points continued one by one on a model of the main task.
            model = ukf_controller_model()
            continued = [advance_segments(model, state, tail.position, [(4.0, bd2, false)]) for state in tail.states]
            Z = reduce(hcat, [to_unconstrained(c[1].bed) for c in continued])
            x_pred, P_pred, _ = unscented_predict(_ -> Z, update.x, update.P, process_noise(ukf.noise, 4.0), w)
            rows = filter_rows(measurements)
            x_26, P_26, used_26 = unscented_update(
                Z -> observe_points(measurements, Z, :bd, feed), x_pred, P_pred, samples_next.values[rows, 2],
                samples_next.available[rows, 2], ukf.noise.R_n, w,
            )
            (;
                ukf, s0, input, controller, est, update, tail, next_input, controller_26, est_26, continued,
                x_26, P_26, used_26, seconds_25, seconds_26,
            )
        end
    end
    return UKF_UF25_RUN[]
end

@testset "UF25: the tail after the last update of a call that does not end at a decision point: the update by count at (ads, t_ads), the step's end; (bd, 1 s) unused; the points propagated to (bd, 2 s) carried bitwise with their dt and bound moves, x_hat and P those of the update; one sample pending; the controller state from the carried points' weighted mean [questions 4, 13 (b); wan2001 Table 7.3; determinism]" begin
    (; L) = ukf_fixture()
    r = uf25_run()
    (; ukf, est, controller, update, tail) = r
    @info "UF25: one estimate call (predict + update, then a 61-point tail)" seconds = r.seconds_25
    @test identical(est.x_hat, update.x) && identical(est.P, update.P)
    @test identical(est.carried.z, tail.z) && identical(est.carried.states, tail.states)
    # The tail's dt by hand: bd 0 -> 2 s.
    @test est.carried.dt === 2.0
    @test identical(est.carried.counts, tail.counts)
    @test est.pending == 1
    m = length(update.used)
    @test identical(est.log, [FilterUpdate(:ads, 15.0, 1.0, count(update.used), m - count(update.used), update.run.counts)])
    @test est.position == controller.position == CyclePosition(1, :bd, 2.0) == tail.position
    head = fold_head(ukf.model, r.s0.head, [update.run.records[1]; tail.records[1]])
    @test identical(est.head, head) && identical(controller.head, head)
    moved, counts = controller_estimate(ukf.model, weighted_mean(tail.z, ukf.weights.W_m))
    @test identical(controller.state, moved) && identical(est.moves, [counts])
end

@testset "UF26: the sample count carried across calls (k = 3, one pending): the first update of the next call is at (bd, 4 s); its predict continues the carried points with Q times the whole interval since the last update, 4 s, and its log row merges the carried bound moves [questions 4, 13 (b); wan2001 Table 7.3; D032]" begin
    r = uf25_run()
    (; ukf, est, est_26, controller_26, tail, continued) = r
    @info "UF26: the next estimate call (61 carried points continued, one update)" seconds = r.seconds_26
    @test identical(est_26.x_hat, r.x_26) && identical(est_26.P, r.P_26)
    m = length(r.used_26)
    @test length(est_26.log) == 2
    @test identical(est_26.log[2], FilterUpdate(:bd, 4.0, 4.0, count(r.used_26), m - count(r.used_26), tail.counts))
    @test est_26.pending == 0 && isempty(est_26.carried.states)
    head = fold_head(ukf.model, est.head, first(continued)[3])
    @test identical(est_26.head, head)
    moved, counts = controller_estimate(ukf.model, est_26.x_hat)
    @test identical(controller_26.state, moved) && identical(est_26.moves, [est.moves; counts])
    @test est_26.position == CyclePosition(1, :bd, 4.0)
end

@testset "UF3: negligible initial uncertainty: every propagated point equals the central one bitwise, which is the process model F alone from the round-tripped start; the update moves the estimate by at most the Kalman step bound with R_n large; the head from F's records [wan2001 Table 7.3; closed form; determinism]" begin
    (; measurements, d, feed, start, L) = ukf_fixture()
    (; a1, a2, x0) = estimate_fixture()
    set = measurements
    m = length(filter_signals(set))
    w = UnscentedWeights(Float64, L, 1.0, 2.0, 0.0)
    # P0 = eps0 I so small that gamma sqrt(eps0) < ulp/4 of every entry: every initial point is x0.
    eps0 = (minimum(eps.(abs.(x0))) / (4 * w.gamma))^2
    @test eps0 >= floatmin(Float64)
    P0 = Matrix(eps0 * I, L, L)
    @test all(==(x0), eachcol(sigma_points(x0, P0, w)))
    # Reference: F alone on a model of the main task, from the round-tripped start moved as
    # the filter's central point is.
    model = ukf_controller_model()
    start_ref, _ = move_into_bounds(model, PlantState(from_unconstrained(x0)))
    state_ref, _, records_ref = propagate(model, start_ref, CyclePosition(1, :ads, 0.0), [a1, a2])
    z_ref = to_unconstrained(state_ref.bed)
    bed = state_ref.bed
    # Physical ranges of the reference state, the a-priori basis of the innovation bound.
    @test 1000.0 <= minimum(bed.P) && maximum(bed.P) <= 1.0e6
    @test 200.0 <= minimum([bed.T; bed.T_w]) && maximum([bed.T; bed.T_w]) <= 1000.0
    # Round-off of the weighted mean of 61 equal points (plan Sec. 4: n eps sum|W_m| |x|, sum|W_m| = 1).
    n = 2L + 1
    r = n * eps() .* abs.(z_ref)
    dt = 3.0
    Q_dt = 1.0e-12
    # Q dt well above the mean's round-off squared, so that P_pred is positive definite.
    @test Q_dt >= 1.0e6 * maximum(r)^2
    # R_n so large that the Kalman step bound below is under 1e-3 of the mean's round-off r,
    # so that (ii) pins x_pred to r (asserted below).
    r_n = 1.0e40
    noise = FilterNoise(Matrix((Q_dt / dt) * I, L, L), Matrix(r_n * I, m, m), P0, set)
    # The sample at 3 s, hand values off the state: y_out_L 0.5, pressures 2e5 Pa, temperatures 400 K.
    names = signal_names(set)
    values = fill(NaN, length(names))
    available = fill(false, length(names))
    for (k, name) in enumerate(names)
        value = name == "y_out_L" ? 0.5 : startswith(name, "P@") ? 2.0e5 : startswith(name, "T") ? 400.0 : NaN
        isnan(value) && continue
        values[k], available[k] = value, true
    end
    input = EstimatorInput(CyclePosition(1, :ads, 3.0), [a1, a2], [MeasurementSeries(:ads, [3.0], reshape(values, :, 1), reshape(available, :, 1))], nothing, nothing)
    results = Any[]
    controller, est = with_pool(1) do pool
        ukf = UnscentedFilter(ukf_controller_model(), pool, set, noise; alpha = 1.0, beta = 2.0, kappa = 0.0, update_every = 5)
        s = hand_state(ukf.model, x0, P0, CyclePosition(1, :ads, 0.0); pending = 0, initial = nothing)
        estimate(ukf, s, input; propagation_hook = (result::NamedTuple) -> (push!(results, result); nothing))
    end
    # (i) every propagated point equals the central one, and that one is F alone (determinism).
    @test length(results) == 1
    @test all(==(results[1].z[:, 1]), eachcol(results[1].z))
    @test identical(results[1].z[:, 1], z_ref)
    # (ii) x_pred within the mean's round-off r of z_ref, and x_hat - x_pred within the Kalman
    # step bound sqrt(P_pred_ii) |R_n^(-1/2) nu| (Schur complement, nonnegative weights),
    # P_pred_ii <= Q dt + 3 r_i^2 (sum W_c = 3); |nu| from the ranges above: 1 for y_out_L,
    # 1.1e6 Pa per pressure, 800 K per temperature (redrawn points within 1e-5 of the state).
    # Factor 1 + 1e-6: the round-off of the redrawn deviations, relative ulp(|x|)/(gamma sqrt(Q dt)),
    # asserted below 1e-6. x_pred is not returned: with the step bound under 1e-3 r (asserted),
    # x_hat within r plus the step bound of z_ref holds x_pred to its round-off.
    @test maximum(eps.(abs.(z_ref))) / (w.gamma * sqrt(Q_dt)) < 1.0e-6
    nu = sqrt(1.0 + 2 * (1.1e6)^2 + 6 * 800.0^2)
    step_bound = (1 + 1.0e-6) .* sqrt.(Q_dt .+ 3 .* r .^ 2) .* nu ./ sqrt(r_n)
    @test all(step_bound .<= 1.0e-3 .* r)
    @test all(abs.(est.x_hat .- z_ref) .<= r .+ step_bound)
    # (iii) the head: F's records folded.
    @test identical(est.head, fold_head(model, initial_estimator_state(NoCorrection(model), start, CyclePosition(1, :press, 0.0)).head, records_ref))
    @test controller.position == CyclePosition(1, :ads, 3.0)
end

@testset "UF23: the controller state is from_unconstrained(x_hat) moved into Mocca's bounds, counted, accepted by set_state, x_hat unchanged (question 12 (a)); while the filter state still holds x_hat0 the estimate is the initial state exactly, with no moves (question 12 (c)) [filter plan question 12; D006; D031]" begin
    (; start, L) = ukf_fixture()
    N = L ÷ 6
    model = ukf_controller_model()
    @testset "(a) one logit y_CO2 and one log q_CO2 below their bounds" begin
        z = to_unconstrained(start.bed)
        z_y = logit(1.0e-13)
        z_q = log(1.0e-10)
        while exp(z_q) >= 1.0e-10
            z_q = prevfloat(z_q)
        end
        z[N + 2] = z_y
        z[2N + 3] = z_q
        given = copy(z)
        logistic = (v::Real) -> 1 / (1 + exp(-big(v)))
        # Preconditions: the two values lie below their bounds; every other value inside with
        # a margin (UF12's precondition on the start).
        @test logistic(z_y) < 1.0e-12 && exp(z_q) < 1.0e-10
        b = start.bed
        @test minimum(b.P) > 2 * MOCCA_BOUNDS.P[1] && minimum(b.q) > 2 * MOCCA_BOUNDS.q[1] && 1.0e-9 < minimum(b.y) && maximum(b.y) < 1 - 1.0e-9
        state, counts = controller_estimate(model, z)
        @test identical(z, given)
        @test state.devices === nothing
        @test state.bed.y[1, 2] == MOCCA_BOUNDS.y[1] && state.bed.q[1, 3] == MOCCA_BOUNDS.q[1]
        # By hand: y_CO2 of cell 2 to its lower bound, y_N2 = 1 - 1e-13 of cell 2 to its upper
        # bound, q_CO2 of cell 3 to its lower bound; nothing else.
        @test counts.lower == (P = 0, y_CO2 = 1, y_N2 = 0, q_CO2 = 1, q_N2 = 0, T = 0, T_w = 0)
        @test counts.upper == (P = 0, y_CO2 = 0, y_N2 = 1, q_CO2 = 0, q_N2 = 0, T = 0, T_w = 0)
        # Distances relative to the bound, from the exact logistic and exp of the given values:
        # 4 eps covers the round-off of exp, the logistic, 1 - y and the quotient.
        lower_y, upper_y, lower_q = big(MOCCA_BOUNDS.y[1]), big(MOCCA_BOUNDS.y[2]), big(MOCCA_BOUNDS.q[1])
        @test abs(counts.distance.y_CO2 - (lower_y - logistic(z_y)) / lower_y) <= 4 * eps()
        @test abs(counts.distance.y_N2 - abs(upper_y - (1 - logistic(z_y))) / upper_y) <= 4 * eps()
        @test abs(counts.distance.q_CO2 - (lower_q - exp(big(z_q))) / lower_q) <= 4 * eps()
        @test caught(() -> set_state(model, state)) === nothing
    end
    @testset "(a) x_hat0 of the cycle-1 start (y_CO2 = 1e-12 in every cell, D006)" begin
        state0 = initial_plant_state(model)
        z0 = to_unconstrained(state0.bed)
        # Precondition (D006): the round trip of 1e-12 lands below the bound.
        @test all(==(1.0e-12), state0.bed.y[1, :]) && 1 / (1 + exp(-z0[N + 1])) < 1.0e-12
        state, counts = controller_estimate(model, z0)
        @test counts.lower.y_CO2 == N
        @test caught(() -> set_state(model, state)) === nothing
    end
    @testset "(c) the first-estimate rule" begin
        state0 = initial_plant_state(model)
        position = CyclePosition(1, :press, 0.0)
        with_pool(1) do pool
            ukf = k_filter(pool, 2)
            s = initial_estimator_state(ukf, state0, position)
            @test s.initial === state0 && isempty(s.carried.states) && isempty(s.moves)
            input = EstimatorInput(position, InputPiece{Float64}[], MeasurementSeries{Float64}[], nothing, nothing)
            controller, est = estimate(ukf, s, input)
            # Exactly the initial state (devices included), no moves.
            @test identical(controller.state, state0)
            @test controller.position == position && identical(controller.head, s.head)
            @test length(est.moves) == 1 && identical(only(est.moves), no_moves(Float64))
            @test est.initial === state0 && identical(est.x_hat, s.x_hat) && identical(est.P, s.P) && est.pending == 0
        end
        # After a predict and an update (UF22's call, whose start carries the rule's state):
        # the moved from_unconstrained(x_hat), case (a).
        run = uf22_run()
        @test run.s0.initial !== nothing && run.est.initial === nothing
        @test identical(run.controller.state, first(controller_estimate(run.ukf.model, run.est.x_hat)))
        # After a predict alone (bd 0 -> 2 s, no sample: a tail, no update) from a state that
        # still holds the rule's state: the rule no longer applies; the controller state is the
        # carried points' weighted mean (Eq. 7.54) moved into the bounds, counted.
        (; d, feed) = ukf_fixture()
        (; x0, P0) = estimate_fixture()
        tail_only = with_pool(1) do pool
            ukf = k_filter(pool, 2)
            s = hand_state(ukf.model, x0, P0, CyclePosition(1, :bd, 0.0); pending = 0, initial = start)
            input = EstimatorInput(CyclePosition(1, :bd, 2.0), [InputPiece{Float64}(:bd, 0.0, 2.0, d, feed)], MeasurementSeries{Float64}[], nothing, nothing)
            controller, est = estimate(ukf, s, input)
            (; s, controller, est, expected = controller_estimate(ukf.model, weighted_mean(est.carried.z, ukf.weights.W_m)))
        end
        (; s, controller, est, expected) = tail_only
        @test s.initial === start && isempty(est.log) && length(est.carried.states) == 2L + 1
        @test est.initial === nothing
        @test identical(controller.state, expected[1]) && identical(est.moves, [expected[2]])
        @test !identical(controller.state, start)
    end
end
