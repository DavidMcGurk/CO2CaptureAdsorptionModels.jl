# Tests TD6 and TD7 of docs/plans/mpc-interface-and-training-data.md, Sec. 4, as made
# concrete on 2026-12-11 (question 16 (a)): the excitation policy of Sec. 2.11 (B2) as a
# pure function of its random stream, and its baseline rule, without a simulation. K_baseline, the
# band, the target purity, shares, amplitudes, dwell range and bounds are test inputs, not
# design values; purities and times are dyadic so that the closed forms are exact. Nothing
# is written.
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using Test

"""
    excitation_test_policy(; feedback::Bool, K_baseline::Real, dwell::NTuple{2, Int}) -> ExcitationPolicy

A policy of test inputs with the gain `K_baseline` (s), the dwell range `dwell` (cycles) and
`feedback`: band 0.0625 around the target purity 0.875, nominal P_I 2e4 Pa, class shares
(0.5, 0.3, 0.2), amplitudes 5 and 15 s on t_ads and 1e3 and 4e3 Pa on P_I, bounds
t_ads in [50, 150] s and P_I in [1e4, 5e4] Pa.
"""
function excitation_test_policy(; feedback::Bool, K_baseline::Real, dwell::NTuple{2, Int})
    return ExcitationPolicy(;
        feedback, K_baseline, band = 0.0625, Pu_target = 0.875, P_I_nominal = 2.0e4, shares = (0.5, 0.3, 0.2),
        amplitude_t_ads = (5.0, 15.0), amplitude_P_I = (1.0e3, 4.0e3), dwell,
        bounds = DecisionBounds(50.0, 150.0, 1.0e4, 5.0e4),
    )
end

"""
    same_schedule(a::ExcitationSchedule, b::ExcitationSchedule) -> Bool

Whether the two schedules have the same cycle count and the same blocks, field by field.
"""
function same_schedule(a::ExcitationSchedule, b::ExcitationSchedule)
    a.n == b.n && length(a.blocks) == length(b.blocks) || return false
    return all(zip(a.blocks, b.blocks)) do (x, y)
        all(name -> getfield(x, name) == getfield(y, name), fieldnames(typeof(x)))
    end
end

@testset "TD7: baseline rule on a synthetic purity sequence [plan Sec. 2.11 (B2); question 16 (a)]" begin
    policy = excitation_test_policy(; feedback = true, K_baseline = 100.0, dwell = (1, 4))
    # Purity Pu_k of cycle k and the t_ads (s) of t_{k+1} = t_k + K_baseline (Pu_target - Pu_k)
    # outside the band |Pu_target - Pu_k| ≤ 0.0625, limited to [50, 150] s; worked by hand from
    # t_0 = 100 s.
    purities = [0.75, 0.84375, 0.9375, 1.0, 0.5, 0.25, 1.0]
    expected = [112.5, 112.5, 112.5, 100.0, 137.5, 150.0, 137.5]
    acted = [true, false, false, true, true, true, true]
    limited = [:none, :none, :none, :none, :none, :upper, :none]
    t = 100.0
    for k in eachindex(purities)
        step = baseline_decision(policy, t, purities[k])
        @test step.decision.t_ads == expected[k]
        @test step.decision.P_I == 2.0e4
        @test step.acted == acted[k]
        @test step.limited === limited[k]
        t = step.decision.t_ads
    end
    strong = excitation_test_policy(; feedback = true, K_baseline = 800.0, dwell = (1, 4))
    low = baseline_decision(strong, 100.0, 1.0)
    @test low.decision.t_ads == 50.0
    @test low.limited === :lower
end

@testset "TD6: excitation as a pure function over n cycles [plan Sec. 2.11 (B2); question 16 (a)]" begin
    policy = excitation_test_policy(; feedback = true, K_baseline = 100.0, dwell = (1, 4))
    n = 120

    @testset "class shares: largest-remainder counts, exact when shares * blocks are whole" begin
        @test class_counts(10, (0.5, 0.3, 0.2)) == (5, 3, 2)
        @test class_counts(20, (0.5, 0.3, 0.2)) == (10, 6, 4)
        # 7 blocks: 3.5, 2.1, 1.4 → floors 3, 2, 1 and the one left to the largest remainder.
        @test class_counts(7, (0.5, 0.3, 0.2)) == (4, 2, 1)
        @test class_counts(0, (0.5, 0.3, 0.2)) == (0, 0, 0)
        @test space_filling_count(10, 0.2) == 2
        @test space_filling_count(8, 0.25) == 2
        @test space_filling_count(8, 0.0) == 0
    end

    @testset "same seed, same schedule; the schedule depends on the stream only" begin
        a, b = excitation_schedule(StableRNG(42), policy, n), excitation_schedule(StableRNG(42), policy, n)
        @test same_schedule(a, b)
        @test !same_schedule(a, excitation_schedule(StableRNG(43), policy, n))
    end

    schedule = excitation_schedule(StableRNG(42), policy, n)
    blocks = schedule.blocks
    m = length(blocks)

    @testset "dwell lengths as configured; blocks cover the cycles in order" begin
        @test schedule.n == n
        @test first(blocks).first == 1
        @test all(k -> blocks[k + 1].first == blocks[k].first + blocks[k].length, 1:(m - 1))
        @test sum(block.length for block in blocks) == n
        @test all(block -> 1 <= block.length <= 4, blocks[1:(m - 1)])
        @test 1 <= last(blocks).length <= 4
        fixed = excitation_schedule(StableRNG(1), excitation_test_policy(; feedback = true, K_baseline = 100.0, dwell = (2, 2)), 9)
        @test [block.length for block in fixed.blocks] == [2, 2, 2, 2, 1]
    end

    @testset "shares of the classes exact by the counting rule" begin
        counts = class_counts(m, policy.shares)
        @test count(block -> block.class === :small, blocks) == counts[1]
        @test count(block -> block.class === :medium, blocks) == counts[2]
        @test count(block -> block.class === :full, blocks) == counts[3]
    end

    @testset "Latin hypercube in each class: every stratum of each decision hit once" begin
        for class in EXCITATION_CLASSES
            members = filter(block -> block.class === class, blocks)
            n_c = length(members)
            @test n_c >= 5
            @test sort([floor(Int, block.lhs_t_ads * n_c) for block in members]) == 0:(n_c - 1)
            @test sort([floor(Int, block.lhs_P_I * n_c) for block in members]) == 0:(n_c - 1)
            @test all(block -> 0 <= block.lhs_t_ads < 1 && 0 <= block.lhs_P_I < 1, members)
        end
    end

    @testset "decisions within bounds over the run, with the baseline driven by purities" begin
        rng = StableRNG(7)
        t = 100.0
        for k in 1:n
            excited = excited_decision(policy, schedule, k, CycleDecision(t, policy.P_I_nominal))
            @test 50.0 <= excited.decision.t_ads <= 150.0
            @test 1.0e4 <= excited.decision.P_I <= 5.0e4
            block = blocks[excited.block]
            @test block.first <= k < block.first + block.length
            @test excited.dwell_position == k - block.first + 1
            @test excited.class === block.class
            t = baseline_decision(policy, t, 0.5 + rand(rng) / 2).decision.t_ads
        end
    end

    @testset "perturbation of each class from its u, exact; limiting recorded" begin
        hand = ExcitationSchedule(
            [
                ExcitationBlock(1, 2, :small, 0.75, 0.25), ExcitationBlock(3, 1, :medium, 0.875, 0.0),
                ExcitationBlock(4, 1, :full, 0.5, 0.25),
            ], 4,
        )
        baseline = CycleDecision(100.0, 2.0e4)
        small = excited_decision(policy, hand, 2, baseline)
        @test small.decision == CycleDecision(102.5, 19500.0)
        @test (small.delta_t_ads, small.delta_P_I) == (2.5, -500.0)
        @test small.dwell_position == 2
        @test small.limited_t_ads === :none && small.limited_P_I === :none
        medium = excited_decision(policy, hand, 3, baseline)
        @test medium.decision == CycleDecision(111.25, 16000.0)
        full = excited_decision(policy, hand, 4, baseline)
        @test full.decision == CycleDecision(100.0, 2.0e4)
        high = excited_decision(policy, hand, 1, CycleDecision(148.0, 2.0e4))
        @test high.decision.t_ads == 150.0
        @test high.limited_t_ads === :upper
        @test_throws ArgumentError excited_decision(policy, hand, 5, baseline)
    end

    @testset "space-filling runs: every block of the full class, no feedback" begin
        filling = excitation_test_policy(; feedback = false, K_baseline = 100.0, dwell = (1, 4))
        s = excitation_schedule(StableRNG(42), filling, n)
        @test all(block -> block.class === :full, s.blocks)
        members = s.blocks
        @test sort([floor(Int, block.lhs_t_ads * length(members)) for block in members]) == 0:(length(members) - 1)
    end

    @testset "policy checks" begin
        @test_throws ArgumentError excitation_test_policy(; feedback = true, K_baseline = 100.0, dwell = (0, 4))
        @test_throws ArgumentError excitation_test_policy(; feedback = true, K_baseline = 100.0, dwell = (4, 2))
        @test_throws ArgumentError ExcitationPolicy(;
            feedback = true, K_baseline = 100.0, band = 0.0625, Pu_target = 0.875, P_I_nominal = 2.0e4,
            shares = (0.5, 0.3, 0.3), amplitude_t_ads = (5.0, 15.0), amplitude_P_I = (1.0e3, 4.0e3),
            dwell = (1, 4), bounds = DecisionBounds(50.0, 150.0, 1.0e4, 5.0e4),
        )
        @test_throws ArgumentError ExcitationPolicy(;
            feedback = true, K_baseline = 100.0, band = 0.0625, Pu_target = 0.875, P_I_nominal = 6.0e4,
            shares = (0.5, 0.3, 0.2), amplitude_t_ads = (5.0, 15.0), amplitude_P_I = (1.0e3, 4.0e3),
            dwell = (1, 4), bounds = DecisionBounds(50.0, 150.0, 1.0e4, 5.0e4),
        )
    end
end
