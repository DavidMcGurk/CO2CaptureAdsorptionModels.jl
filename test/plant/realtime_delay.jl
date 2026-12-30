# Tests CL56, CL57 and CL60 of docs/plans/mpc-closed-loop-harness.md, Sec. 3 "Real-time
# deadline design (amendment 2 of 2026-12-30)": the drawn per-decision delay and its
# random stream (CL56), the hold rule for a plan whose delay is above the deadline t_solve
# (CL57, `run_cycle` on the driver's N = 10 fixture) and the measured-delay mode (CL60).
# Every coefficient, residual and time below is a test input, not a design value; they are
# dyadic or whole seconds so that every sum is exact.
using CO2CaptureAdsorptionModels
using StableRNGs
using Test

@isdefined(driver_fixtures) || include("driver_helpers.jl")

if !@isdefined(DelayedScriptedPolicy)
    """
        DelayedScriptedPolicy

    A test policy for CL57: the initial plan is the nominal one; at the `k`-th decision
    point it returns `plans[k]` if there is one (otherwise no plan), and `plan_delay`
    reports `delays[k]` (s). Its state is the vector of the points so far (1, 2, ...).
    """
    struct DelayedScriptedPolicy <: CyclePolicy
        plans::Dict{Int, CycleDecision{Float64}}
        delays::Dict{Int, Float64}
    end
end

"""
    initial_plan(policy::DelayedScriptedPolicy, policy_state::Any, nominal::CycleDecision) -> CycleDecision

`nominal`.
"""
CO2CaptureAdsorptionModels.initial_plan(policy::DelayedScriptedPolicy, policy_state::Any, nominal::CycleDecision) = nominal

"""
    plan(policy::DelayedScriptedPolicy, policy_state::AbstractVector, observation::Observation) -> Tuple

`(policy.plans[k] or nothing, [policy_state; k])` at the `k`-th decision point.
"""
function CO2CaptureAdsorptionModels.plan(policy::DelayedScriptedPolicy, policy_state::AbstractVector, observation::Observation)
    k = length(policy_state) + 1
    return get(policy.plans, k, nothing), vcat(policy_state, Any[k])
end

"""
    plan_delay(policy::DelayedScriptedPolicy, policy_state::AbstractVector) -> Real

`policy.delays[k]` (s) of the plan just returned at the `k`-th point, k = `length(policy_state)`.
"""
CO2CaptureAdsorptionModels.plan_delay(policy::DelayedScriptedPolicy, policy_state::AbstractVector) = policy.delays[length(policy_state)]

"""
    rt_model(; kind::Symbol = :drawn, residuals::AbstractVector{<:Real} = [-1.0, 0.5, 2.0], t_solve::Real = 12.0) -> DelayModel

CL56's model: form `:rounds`, c_0 = 3 s, c_r = 0.25 s per round, c_N = 0.0625 s per s,
4 workers, both grids 1 s, t_solve_launch 2 s, the deadline `t_solve`, and `residuals`
(s) under `kind`.
"""
function rt_model(; kind::Symbol = :drawn, residuals::AbstractVector{<:Real} = [-1.0, 0.5, 2.0], t_solve::Real = 12.0)
    return DelayModel(;
        form = :rounds, c_0 = 3.0, c_r = 0.25, c_N = 0.0625, workers = 4, max_dt_plant = 1.0, max_dt_controller = 1.0,
        t_solve_launch = 2.0, t_solve, kind, residuals,
    )
end

"""
    rt_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws; an empty string if it throws nothing.
"""
function rt_refusal(f::Function)
    try
        f()
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

# 8 blocks of 4 candidates on 4 workers: R = 8 rounds; span 16 s. The raw part is
# 3 + 0.25 * 8 + 0.0625 * 16 = 6 s.
const RT_COUNTS = DelayCounts(; blocks = fill(4, 8), span = 16.0)

@testset "CL56: the drawn delay is round_delay(c_0 + c_r R + c_N span + ε), ε a residual drawn from the pool with the decision's own stream; floored at t_solve_launch; refusals [closed-loop plan Sec. 3, amendment 2 of 2026-12-30, design 2]" begin
    model = rt_model()
    @test raw_delay(model, RT_COUNTS) == 6.0
    @testset "the draw, by hand, for 20 streams" begin
        for seed in 1:20
            # The residual the test draws itself: an index over 1:3 from the same stream.
            ε = model.residuals[rand(StableRNG(seed), 1:3)]
            # 6 + (-1, 0.5, 2) = 5, 6.5, 8 s, rounded up on the 1 s grid to 5, 7, 8 s.
            expected = Dict(-1.0 => 5.0, 0.5 => 7.0, 2.0 => 8.0)[ε]
            @test drawn_delay(model, RT_COUNTS, StableRNG(seed)) == expected
        end
    end
    @testset "floor and rounding" begin
        # 6 - 4.8 = 1.2 s: below t_solve_launch, so 2 s.
        @test drawn_delay(rt_model(; residuals = [-4.8]), RT_COUNTS, StableRNG(1)) == 2.0
        # 6 + 6.000001 = 12.000001 s rounds up to 13 s, above the 12 s deadline: returned,
        # not refused (the driver's hold rule decides).
        @test drawn_delay(rt_model(; residuals = [6.000001]), RT_COUNTS, StableRNG(1)) == 13.0
    end
    @testset "the stream: from the decision's seed, separate from NOMAD's, the same at any worker count" begin
        run_seed, cycle, point = 7, 2, 3
        nomad = decision_seed(run_seed, cycle, point)
        stream = delay_rng(run_seed, cycle, point)
        @test rand(stream, 1:(10^6), 5) == rand(StableRNG(xor(nomad, CO2CaptureAdsorptionModels.DELAY_STREAM)), 1:(10^6), 5)
        @test rand(delay_rng(run_seed, cycle, point), 1:(10^6), 5) != rand(StableRNG(nomad), 1:(10^6), 5)
        # Independence of the run's worker count is checked on smoke runs (CL56 (e),
        # test/closed_loop_delay.jl).
    end
    @testset "refusals naming the field" begin
        @test occursin("residuals", rt_refusal(() -> rt_model(; residuals = Float64[])))
        @test occursin("residuals", rt_refusal(() -> rt_model(; residuals = [0.5, NaN])))
        @test occursin("residuals", rt_refusal(() -> rt_model(; kind = :modelled, residuals = [0.5])))
        @test occursin("kind", rt_refusal(() -> rt_model(; kind = :guessed)))
        @test occursin("c_r", rt_refusal(() -> DelayModel(; form = :rounds, c_0 = 3.0, c_r = -0.25, c_N = 0.0, workers = 4, max_dt_plant = 1.0, max_dt_controller = 1.0, t_solve_launch = 2.0, t_solve = 12.0, kind = :drawn, residuals = [0.5])))
        # The other kinds' functions are refused on a drawn model and the reverse.
        @test occursin("drawn", rt_refusal(() -> drawn_delay(rt_model(; kind = :modelled, residuals = Float64[]), RT_COUNTS, StableRNG(1))))
        @test occursin("measured", rt_refusal(() -> measured_delay(model, 7.3)))
    end
end

@testset "CL60 (function): the measured delay is the decision's own measured time rounded up on the grid, floored at t_solve_launch, not refused above the deadline [amendment 2 of 2026-12-30, design 7]" begin
    model = rt_model(; kind = :measured, residuals = Float64[])
    @test measured_delay(model, 7.3) == 8.0
    @test measured_delay(model, 1.2) == 2.0
    # 12.4 s rounds to 13 s, above the 12 s deadline: returned for the hold rule.
    @test measured_delay(model, 12.4) == 13.0
    @test occursin("seconds", rt_refusal(() -> measured_delay(model, -1.0)))
    @test occursin("seconds", rt_refusal(() -> measured_delay(model, Inf)))
end

@testset "CL57: the hold rule: a plan whose delay is above the deadline is an overrun that never takes effect; the next point is tau + t_solve; a delay equal to t_solve is accepted [amendment 2 of 2026-12-30, design 3]" begin
    (; p, feed) = driver_inputs()
    o = p.operating
    # Decision points from 2 s, t_solve 4 s, fine = coarse = t_solve on the fixture's 1 s
    # grid; the nominal stop is o.t_ads = 15 s.
    @test o.t_ads == 15.0
    timing = DecisionTiming(; start = 2.0, coarse = 4.0, fine = 4.0, window = 3.0, t_solve = 4.0, min_gap = 2.0^-6)
    overrun_plan = CycleDecision(o.t_ads, 1.5 * o.P_I)
    accepted_plan = CycleDecision(o.t_ads, 1.25 * o.P_I)
    policy = DelayedScriptedPolicy(Dict(1 => overrun_plan, 2 => accepted_plan), Dict(1 => 5.0, 2 => 4.0, 3 => 4.0))
    run = driver_run(policy, timing; feed = constant_feed(feed))
    plans = run.record.plans
    # Point 1 at 2 s overruns (5 s > 4 s); point 2 at 2 + t_solve = 6 s is accepted with d =
    # t_solve exactly, in force from 10 s; point 3 at 6 + 4 = 10 s returns no plan.
    @test [(r.tau, r.status) for r in plans] == [(2.0, :overrun), (6.0, :accepted), (10.0, :none)]
    @test plans[1].delay == 5.0 && plans[1].plan == overrun_plan
    @test effect_time(timing, plans[2]) == 10.0
    ads = [s for s in run.record.segments if s.step === :ads]
    @test !isempty(ads)
    # The overrun plan never takes effect: before 10 s every segment runs the nominal
    # plan, from 10 s the accepted one, and no segment runs the overrun plan.
    @test all(s -> s.decision.P_I == o.P_I, filter(s -> s.t_end <= 10.0, ads))
    @test all(s -> s.decision.P_I == 1.25 * o.P_I, filter(s -> s.t_start >= 10.0, ads))
    @test !any(s -> s.decision.P_I == 1.5 * o.P_I, run.record.segments)
    @test run.record.decision == accepted_plan
end
