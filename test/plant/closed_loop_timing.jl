# Tests CL1-CL3 of docs/plans/mpc-closed-loop-harness.md, Sec. 4: the causality rule of
# Sec. 2.1 (question 1 (a)): closed-loop runs require fine >= t_solve and coarse >= t_solve,
# so that at most one decision is in flight. Every time, interval, bound and plan below is
# a test input, not a design value; times are dyadic so that every sum is exact. Nothing
# is written.
using CO2CaptureAdsorptionModels
using StableRNGs
using Test

"""
    cl_error_message(f::Function) -> String

The message of the `ArgumentError` that `f()` throws; an empty string if it throws
nothing, so that a missing refusal fails the message tests as well as `@test_throws`.
"""
function cl_error_message(f::Function)
    try
        f()
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

@testset "CL1: check_closed_loop_timing refuses fine or coarse below t_solve, naming both values in s, and accepts equality, :single and :none [closed-loop plan Sec. 2.1; question 1 (a)]" begin
    make = (fine::Real, coarse::Real) -> DecisionTiming(; start = 20.0, coarse, fine, window = 10.0, t_solve = 4.0, min_gap = 0.5)
    @testset "fine below t_solve" begin
        timing = make(3.5, 10.0)
        @test_throws ArgumentError check_closed_loop_timing(timing)
        message = cl_error_message(() -> check_closed_loop_timing(timing))
        @test occursin("fine", message)
        @test occursin("3.5 s", message)
        @test occursin("4.0 s", message)
    end
    @testset "coarse below t_solve" begin
        timing = make(4.0, 3.75)
        @test_throws ArgumentError check_closed_loop_timing(timing)
        message = cl_error_message(() -> check_closed_loop_timing(timing))
        @test occursin("coarse", message)
        @test occursin("3.75 s", message)
        @test occursin("4.0 s", message)
    end
    @testset "equality accepted, returning the timing" begin
        timing = make(4.0, 4.0)
        @test check_closed_loop_timing(timing) === timing
        wider = make(4.0, 10.0)
        @test check_closed_loop_timing(wider) === wider
    end
    @testset ":single and :none accepted whatever t_solve" begin
        single = single_decision_timing(; start = 0.0, t_solve = 4.0, min_gap = 0.5)
        @test check_closed_loop_timing(single) === single
        none = no_decision_timing(; min_gap = 0.5)
        @test check_closed_loop_timing(none) === none
    end
end

@testset "CL2: under fine, coarse >= t_solve no accepted plan is pending at any decision point and the plan in force there is the latest accepted, over 200 synthetic protocol runs [closed-loop plan Sec. 2.1; parent plan Sec. 2.4, rules 1-3]" begin
    # Test inputs: P_H, P_I, P_L (Pa), v_feed (m s⁻¹), y_feed (1), λ (s⁻¹), step times (s).
    o = OperatingParameters(1.0e5, 2.0e4, 1.0e3, 1.0, 0.15, 0.5, 20.0, 100.0, 30.0, 40.0)
    bounds = DecisionBounds(10.0, 200.0, 1.0e4, 5.0e4)
    rng = StableRNG(20261216)
    draws, entered_fine, points = 200, 0, 0
    for draw in 1:draws
        # t_solve in quarter seconds from 1 to 8 s; fine >= t_solve; coarse > fine, so that
        # an interval of length fine shows that the fine interval was entered.
        t_solve = rand(rng, 4:32) / 4
        fine = t_solve + rand(rng, 0:8) / 4
        coarse = fine + rand(rng, 1:40) / 4
        window = rand(rng, 0:160) / 4
        start = rand(rng, 0:40) / 4
        timing = DecisionTiming(; start, coarse, fine, window, t_solve, min_gap = 0.25)
        @test check_closed_loop_timing(timing) === timing
        initial = CycleDecision(rand(rng, 120:600) / 4, 2.0e4)
        # A plan at each held point with probability 1/2: t_ads from tau (too early half the
        # time) to the upper bound, so plans are accepted, refused, early and late.
        times, records = Float64[], PlanRecord{Float64}[]
        tau = next_decision_time(timing, nothing, initial, bounds)
        while tau !== nothing
            length(times) < 1000 || error("more than 1000 decision points")
            pending = [r for r in records if r.status === :accepted && r.tau + t_solve > tau]
            @test isempty(pending)
            @test plan_in_force(timing, tau, initial, records) == latest_accepted(initial, records)
            push!(times, tau)
            plan = rand(rng, Bool) ? CycleDecision(tau + rand(rng, 0:Int(4 * (200 - tau))) / 4, 2.0e4) : nothing
            push!(records, admit_plan(timing, tau, plan, o, bounds))
            tau = next_decision_time(timing, tau, latest_accepted(initial, records), bounds)
        end
        points += length(times)
        any(k -> times[k] - times[k - 1] == fine, 2:length(times)) && (entered_fine += 1)
    end
    # At least 50 of the 200 runs enter the fine interval, so the rule is tested where
    # decisions are closest together.
    @test entered_fine >= 50
    @test points > draws
end

@testset "CL3 (unit part; the ClosedLoopPolicy part comes with W26): check_causal refuses a decision point earlier than tau_prev + t_solve of an earlier one in the cycle, naming both times in s [closed-loop plan Sec. 2.1; question 1 (a)]" begin
    timing = DecisionTiming(; start = 20.0, coarse = 10.0, fine = 2.0, window = 10.0, t_solve = 4.0, min_gap = 0.5)
    @test check_causal(timing, 20.0, Float64[]) === nothing
    @test check_causal(timing, 24.0, [20.0]) === nothing
    @test check_causal(timing, 34.0, [20.0, 24.0, 30.0]) === nothing
    @test_throws ArgumentError check_causal(timing, 22.0, [20.0])
    message = cl_error_message(() -> check_causal(timing, 32.0, [20.0, 24.0, 30.0]))
    @test occursin("34.0 s", message)
    @test occursin("32.0 s", message)
    # The returned times need not be the decision points held: a history out of order is
    # checked point by point.
    @test_throws ArgumentError check_causal(timing, 25.0, [22.0, 20.0])
    @test check_causal(timing, 26.0, [22.0, 20.0]) === nothing
end
