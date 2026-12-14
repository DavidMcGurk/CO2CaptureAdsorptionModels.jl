# Test PI22 of docs/plans/mpc-interface-and-training-data.md, Sec. 4: the decision protocol
# of Sec. 2.4 (rules 0-5, confirmed by question 11) on synthetic plan sequences, without
# a simulation. Every time, interval, bound and plan below is a test input, not a design
# value; times are dyadic so that every sum is exact. Nothing is written.
using CO2CaptureAdsorptionModels
using Test

"""
    protocol_run(timing::DecisionTiming, initial::CycleDecision, plans::AbstractDict{<:Real, <:CycleDecision}, o::OperatingParameters, bounds::DecisionBounds, boundaries::AbstractVector{<:Real}) -> NamedTuple

`(; times, records, stop)`: the protocol driven as the cycle driver drives it, with the
synthetic policy that returns `plans[tau]` at a decision point τ (s) listed in `plans` and
no plan elsewhere: the decision times held (s), their `PlanRecord`s and the
`resolve_stop` result with the other segment `boundaries` (s) of the step. Stops with an
error after 1000 points, so a broken rule 1 cannot loop for ever.
"""
function protocol_run(
        timing::DecisionTiming, initial::CycleDecision, plans::AbstractDict{<:Real, <:CycleDecision},
        o::OperatingParameters, bounds::DecisionBounds, boundaries::AbstractVector{<:Real},
    )
    times = Float64[]
    records = PlanRecord{Float64}[]
    tau = next_decision_time(timing, nothing, initial, bounds)
    while tau !== nothing
        length(times) < 1000 || error("more than 1000 decision points")
        push!(times, tau)
        push!(records, admit_plan(timing, tau, get(plans, tau, nothing), o, bounds))
        tau = next_decision_time(timing, tau, latest_accepted(initial, records), bounds)
    end
    return (; times, records, stop = resolve_stop(timing, initial, records, bounds, boundaries))
end

@testset "PI22: decision protocol on synthetic plan sequences [plan Sec. 2.4, rules 0-5; question 11]" begin
    # Test inputs: P_H, P_I, P_L (Pa), v_feed (m s⁻¹), y_feed (1), λ (s⁻¹), step times (s).
    o = OperatingParameters(1.0e5, 2.0e4, 1.0e3, 1.0, 0.15, 0.5, 20.0, 100.0, 30.0, 40.0)
    bounds = DecisionBounds(10.0, 200.0, 1.0e4, 5.0e4)
    initial = CycleDecision(100.0, 2.0e4)
    repeated = DecisionTiming(; start = 10.0, coarse = 20.0, fine = 5.0, window = 15.0, t_solve = 4.0, min_gap = 0.5)
    none = Dict{Float64, CycleDecision{Float64}}()
    no_boundaries = Float64[]

    @testset "no decision point: the initial plan ends the step (rule 0)" begin
        run = protocol_run(no_decision_timing(; min_gap = 0.5), initial, none, o, bounds, no_boundaries)
        @test isempty(run.times)
        @test run.stop.decision.t_ads == 100.0
        @test run.stop.decision.P_I == 2.0e4
        @test run.stop.source == 0
        @test !run.stop.upper_bound && !run.stop.merged
    end

    @testset "one plan at the start of adsorption (rules 1-3)" begin
        timing = single_decision_timing(; start = 0.0, t_solve = 4.0, min_gap = 0.5)
        plans = Dict(0.0 => CycleDecision(80.0, 3.0e4))
        run = protocol_run(timing, initial, plans, o, bounds, no_boundaries)
        @test run.times == [0.0]
        @test only(run.records).status === :accepted
        @test only(run.records).reason == ""
        @test run.stop.decision.t_ads == 80.0
        @test run.stop.decision.P_I == 3.0e4
        @test run.stop.source == 1
    end

    @testset "a revision in time extends the step; the fine interval is entered near the stop" begin
        plans = Dict(30.0 => CycleDecision(120.0, 3.0e4))
        run = protocol_run(repeated, initial, plans, o, bounds, no_boundaries)
        # Coarse until the stop 120 s is within the window, then fine; no point once 115 + 4 + 5 > 120.
        @test run.times == [10.0, 30.0, 50.0, 70.0, 90.0, 110.0, 115.0]
        @test [r.status for r in run.records] == [:none, :accepted, :none, :none, :none, :none, :none]
        @test run.stop.decision.t_ads == 120.0
        @test run.stop.decision.P_I == 3.0e4
        @test run.stop.source == 2
    end

    @testset "a revision too late (t_ads between tau and tau + t_solve) is refused and recorded" begin
        plans = Dict(30.0 => CycleDecision(33.0, 3.0e4))
        run = protocol_run(repeated, initial, plans, o, bounds, no_boundaries)
        @test run.times == [10.0, 30.0, 50.0, 70.0, 90.0, 95.0]
        refused = run.records[2]
        @test refused.status === :refused
        @test refused.tau == 30.0
        @test refused.plan == CycleDecision(33.0, 3.0e4)
        @test occursin("t_solve", refused.reason) && occursin("34", refused.reason)
        @test run.stop.decision == CycleDecision(100.0, 2.0e4)
        @test run.stop.source == 0
    end

    @testset "a plan violating t_solve (t_ads before tau) is refused; the previous plan stays" begin
        plans = Dict(30.0 => CycleDecision(120.0, 3.0e4), 50.0 => CycleDecision(45.0, 4.0e4))
        run = protocol_run(repeated, initial, plans, o, bounds, no_boundaries)
        @test [r.status for r in run.records[1:3]] == [:none, :accepted, :refused]
        @test occursin("t_solve", run.records[3].reason)
        @test run.stop.decision == CycleDecision(120.0, 3.0e4)
        @test run.stop.source == 2
    end

    @testset "a plan at exactly tau + t_solve is accepted and ends the step then" begin
        plans = Dict(30.0 => CycleDecision(34.0, 3.0e4))
        run = protocol_run(repeated, initial, plans, o, bounds, no_boundaries)
        # After 30 s the next point would be 35 s, and 35 + 4 > 34: committed.
        @test run.times == [10.0, 30.0]
        @test run.records[2].status === :accepted
        @test run.stop.decision == CycleDecision(34.0, 3.0e4)
    end

    @testset "all plans refused: t_solve, t_ads bound, P_I bounds; the initial plan ends the step" begin
        plans = Dict(
            10.0 => CycleDecision(300.0, 3.0e4), 30.0 => CycleDecision(33.0, 3.0e4),
            50.0 => CycleDecision(45.0, 3.0e4), 70.0 => CycleDecision(120.0, 6.0e4),
            90.0 => CycleDecision(120.0, 500.0), 95.0 => CycleDecision(96.0, 3.0e4),
        )
        run = protocol_run(repeated, initial, plans, o, bounds, no_boundaries)
        @test run.times == [10.0, 30.0, 50.0, 70.0, 90.0, 95.0]
        @test all(r -> r.status === :refused, run.records)
        @test occursin("t_ads_max", run.records[1].reason)
        @test occursin("t_solve", run.records[2].reason)
        @test occursin("t_solve", run.records[3].reason)
        @test occursin("P_I_max", run.records[4].reason)
        @test occursin("P_L", run.records[5].reason)
        @test occursin("t_solve", run.records[6].reason)
        @test run.stop.decision == initial
        @test run.stop.source == 0
    end

    @testset "the fine interval entered, left after a revision, and entered again (window inclusive)" begin
        plans = Dict(95.0 => CycleDecision(150.0, 3.0e4))
        run = protocol_run(repeated, initial, plans, o, bounds, no_boundaries)
        @test run.times == [10.0, 30.0, 50.0, 70.0, 90.0, 95.0, 115.0, 135.0, 140.0, 145.0]
        @test run.stop.decision == CycleDecision(150.0, 3.0e4)
    end

    @testset "no decision point after commitment (rules 1 and 3)" begin
        # Next candidate 35 s: held while 35 + 4 ≤ the latest plan's stop, not after.
        @test next_decision_time(repeated, 30.0, CycleDecision(34.0, 3.0e4), bounds) === nothing
        @test next_decision_time(repeated, 30.0, CycleDecision(38.75, 3.0e4), bounds) === nothing
        @test next_decision_time(repeated, 30.0, CycleDecision(39.0, 3.0e4), bounds) == 35.0
        @test next_decision_time(repeated, nothing, CycleDecision(13.0, 3.0e4), bounds) === nothing
        @test next_decision_time(repeated, nothing, CycleDecision(14.0, 3.0e4), bounds) == 10.0
        @test next_decision_time(no_decision_timing(; min_gap = 0.5), nothing, initial, bounds) === nothing
        single = single_decision_timing(; start = 0.0, t_solve = 4.0, min_gap = 0.5)
        @test next_decision_time(single, 0.0, initial, bounds) === nothing
        @test earliest_stop(repeated, 30.0) == 34.0
    end

    @testset "plans pending together when the fine interval is shorter than t_solve (rule 3)" begin
        timing = DecisionTiming(; start = 10.0, coarse = 20.0, fine = 1.0, window = 50.0, t_solve = 4.0, min_gap = 0.5)
        A, B = CycleDecision(130.0, 3.0e4), CycleDecision(96.5, 4.0e4)
        run = protocol_run(timing, initial, Dict(91.0 => A, 92.0 => B), o, bounds, no_boundaries)
        @test run.times == [10.0; 30.0; 50.0:1.0:92.0]
        @test plan_in_force(timing, 94.75, initial, run.records) == initial
        @test plan_in_force(timing, 95.0, initial, run.records) == A
        @test plan_in_force(timing, 95.5, initial, run.records) == A
        @test plan_in_force(timing, 96.0, initial, run.records) == B
        @test plan_in_force(timing, 0.0, initial, run.records) == initial
        @test run.stop.decision == B
        @test run.stop.source == length(run.records)
        @test_throws ArgumentError plan_in_force(timing, 95.0, initial, reverse(run.records))
    end

    @testset "coincident and close segment boundaries merge onto the earlier one (rule 5)" begin
        timing = no_decision_timing(; min_gap = 0.5)
        late = CycleDecision(100.25, 2.0e4)
        merged = protocol_run(timing, late, none, o, bounds, [50.0, 100.0]).stop
        @test merged.decision == CycleDecision(100.0, 2.0e4)
        @test merged.merged
        coincident = protocol_run(timing, late, none, o, bounds, [100.25]).stop
        @test coincident.decision == late
        @test !coincident.merged
        apart = protocol_run(timing, late, none, o, bounds, [99.75]).stop
        @test apart.decision == late
        @test !apart.merged
        @test merge_boundaries([0.0, 0.25, 1.0, 1.25, 1.75, 2.0], 0.5) == [0.0, 1.0, 1.75]
        @test merge_boundaries([0.0, 0.5, 1.0], 0.5) == [0.0, 0.5, 1.0]
        @test merge_boundaries(Float64[], 0.5) == Float64[]
        @test_throws ArgumentError merge_boundaries([1.0, 0.0], 0.5)
    end

    @testset "the upper bound on t_ads (rule 4)" begin
        beyond = CycleDecision(250.0, 2.0e4)
        alone = protocol_run(no_decision_timing(; min_gap = 0.5), beyond, none, o, bounds, no_boundaries)
        @test alone.stop.decision == CycleDecision(200.0, 2.0e4)
        @test alone.stop.upper_bound
        at_bound = Dict(195.0 => CycleDecision(200.0, 3.0e4))
        run = protocol_run(repeated, beyond, at_bound, o, bounds, no_boundaries)
        # Points are held only while τ + t_solve ≤ min(t_ads, t_ads_max) = 200 s.
        @test run.times == [10.0:20.0:190.0; 195.0]
        @test last(run.records).status === :accepted
        @test run.stop.decision == CycleDecision(200.0, 3.0e4)
        @test !run.stop.upper_bound
    end

    @testset "timing settings and the step grid (rule 1)" begin
        grid = (; max_dt = 1.0, first_dt = 2.0^-4, min_dt = 2.0^-6)
        # min_gap below the grid's smallest step (2^-4 s), so that only the times are tested.
        gap = 2.0^-6
        on_grid = DecisionTiming(; start = 10.0, coarse = 20.0, fine = 5.0, window = 15.0, t_solve = 4.0, min_gap = gap)
        @test check_timing(on_grid; grid...) === on_grid
        @test check_timing(DecisionTiming(; start = 0.0, coarse = 20.0, fine = 5.0, window = 15.0, t_solve = 4.0, min_gap = gap); grid...) isa DecisionTiming
        # Doubling points 0.0625, 0.1875, 0.4375, 0.9375 s, then every whole second.
        @test check_timing(single_decision_timing(; start = 0.4375, t_solve = 0.5, min_gap = gap); grid...) isa DecisionTiming
        @test_throws ArgumentError check_timing(DecisionTiming(; start = 0.4375, coarse = 20.0, fine = 5.0, window = 15.0, t_solve = 4.0, min_gap = gap); grid...)
        @test_throws ArgumentError check_timing(DecisionTiming(; start = 10.0, coarse = 20.0, fine = 2.5, window = 15.0, t_solve = 4.0, min_gap = gap); grid...)
        @test_throws ArgumentError check_timing(single_decision_timing(; start = 0.5, t_solve = 4.0, min_gap = gap); grid...)
        @test_throws ArgumentError DecisionTiming(; start = 10.0, coarse = 20.0, fine = 0.0, window = 15.0, t_solve = 4.0, min_gap = 0.5)
        @test_throws ArgumentError DecisionTiming(; start = 10.0, coarse = 20.0, fine = 5.0, window = 15.0, t_solve = -1.0, min_gap = 0.5)
        @test_throws ArgumentError single_decision_timing(; start = -1.0, t_solve = 4.0, min_gap = 0.5)
        @test_throws ArgumentError no_decision_timing(; min_gap = NaN)
    end
end

"""
    timing_refusal(timing::DecisionTiming; max_dt::Real, first_dt::Real, min_dt::Real) -> Union{Nothing, String}

The message of the `ArgumentError` `check_timing` throws for `timing` on this grid (s), or
`nothing` if it accepts it.
"""
function timing_refusal(timing::DecisionTiming; max_dt::Real, first_dt::Real, min_dt::Real)
    try
        check_timing(timing; max_dt, first_dt, min_dt)
    catch caught
        caught isa ArgumentError || rethrow()
        return sprint(showerror, caught)
    end
    return nothing
end

@testset "check_timing keeps every effect time on the step grid and min_gap below its smallest step, so rule 5 moves no feed change more than max_dt [D012; plan Sec. 2.4, rules 1 and 5]" begin
    # Test grids: max_dt 1 s, first_dt 2^-4 s, doubling points 0.0625, 0.1875, 0.4375,
    # 0.9375 s, then every whole second (smallest step 2^-4 s, the first); and first_dt
    # 0.3125 s, doubling points 0.3125, 0.9375 s, then 1 s (smallest step 0.0625 s, the
    # last before the whole seconds, not the first).
    grid = (; max_dt = 1.0, first_dt = 2.0^-4, min_dt = 2.0^-6)
    late = (; max_dt = 1.0, first_dt = 0.3125, min_dt = 2.0^-6)
    refused = (timing::DecisionTiming, g::NamedTuple, words::AbstractString...) -> begin
        text = timing_refusal(timing; g...)
        @test text !== nothing && all(word -> occursin(word, text), words)
    end

    @testset "min_gap at or above the smallest step is refused for every kind" begin
        for min_gap in (2.0^-4, 0.5)
            refused(no_decision_timing(; min_gap), grid, "min_gap", "smallest step")
            refused(single_decision_timing(; start = 2.0, t_solve = 2.0, min_gap), grid, "min_gap", "smallest step")
            refused(DecisionTiming(; start = 2.0, coarse = 4.0, fine = 2.0, window = 3.0, t_solve = 2.0, min_gap), grid, "min_gap", "smallest step")
        end
        @test timing_refusal(no_decision_timing(; min_gap = 2.0^-5); grid...) === nothing
        @test timing_refusal(no_decision_timing(; min_gap = 0.0); grid...) === nothing
        # The smallest step of the second grid is 0.0625 s, below first_dt.
        refused(no_decision_timing(; min_gap = 0.125), late, "min_gap", "0.0625")
        @test timing_refusal(no_decision_timing(; min_gap = 2.0^-5); late...) === nothing
    end

    @testset "an effect time tau + t_solve off the grid is refused" begin
        gap = 2.0^-6
        # One decision at 0 s, effect at 0.5 s (between 0.4375 and 0.9375 s).
        refused(single_decision_timing(; start = 0.0, t_solve = 0.5, min_gap = gap), grid, "t_solve")
        # At 2 s, effect at 2.5 s.
        refused(single_decision_timing(; start = 2.0, t_solve = 0.5, min_gap = gap), grid, "t_solve")
        @test timing_refusal(single_decision_timing(; start = 0.0, t_solve = 0.4375, min_gap = gap); grid...) === nothing
        @test timing_refusal(single_decision_timing(; start = 2.0, t_solve = 0.0, min_gap = gap); grid...) === nothing
        # Re-planning: the first effect time 0.4375 s lies on the grid, but the later ones
        # (5.4375 s, ...) do not, since t_solve is not a multiple of max_dt.
        refused(DecisionTiming(; start = 0.0, coarse = 20.0, fine = 5.0, window = 15.0, t_solve = 0.4375, min_gap = gap), grid, "t_solve")
        # Re-planning from 0 s with t_solve 1 s, a multiple of max_dt, on a grid with
        # first_dt 0.1875 s (doubling points 0.1875, 0.5625, 1.3125 s, then 2 s, 3 s, ...),
        # where 1 s is not a grid point.
        refused(
            DecisionTiming(; start = 0.0, coarse = 20.0, fine = 5.0, window = 15.0, t_solve = 1.0, min_gap = gap),
            (; max_dt = 1.0, first_dt = 0.1875, min_dt = 2.0^-6), "t_solve",
        )
        @test timing_refusal(DecisionTiming(; start = 0.0, coarse = 20.0, fine = 5.0, window = 15.0, t_solve = 2.0, min_gap = gap); grid...) === nothing
    end
end

@testset "Rule 5 in resolve_stop keeps decision times, as the cycle driver does [plan Sec. 2.4, rule 5; question 11]" begin
    # Test inputs as PI22's; one decision at 20 s with t_solve 0.25 s and min_gap 0.5 s; a
    # soft boundary 0.25 s before the decision time; a plan stopping at 20.4 s.
    o = OperatingParameters(1.0e5, 2.0e4, 1.0e3, 1.0, 0.15, 0.5, 20.0, 100.0, 30.0, 40.0)
    bounds = DecisionBounds(10.0, 200.0, 1.0e4, 5.0e4)
    timing = single_decision_timing(; start = 20.0, t_solve = 0.25, min_gap = 0.5)
    initial = CycleDecision(100.0, 2.0e4)
    records = [admit_plan(timing, 20.0, CycleDecision(20.4, 3.0e4), o, bounds)]
    @test only(records).status === :accepted
    # The soft boundary at 19.75 s merges onto 0 s, the decision time is kept, and the stop
    # 0.4 s after it merges onto it.
    stop = resolve_stop(timing, initial, records, bounds, [0.0, 19.75])
    @test stop.decision.t_ads == 20.0 && stop.merged
    @test stop.decision.P_I == 3.0e4
end
