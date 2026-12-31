# Tests CL62, CL63 and CL65 (its span part) of the baseline rung (docs/plans/mpc-closed-loop-harness.md,
# amendment 3 of 2026-12-30, with the changes and details of 2026-12-31): `BaselinePolicy`
# in src/plant/baseline.jl on hand-made maps and observations, no plant. Expected values are
# corner values of the hand maps of test/baseline_helpers.jl or their means, exact on its
# binary-exact axes, and the feeds written here.
#
# Interfaces these tests fix, where the plan names none:
# - `read_uss_snapshot(map_path, levels_path) -> (; uss_map, levels, target, source_run, v_feed_reference)`.
# - `BaselinePolicy(snapshot, operating::OperatingParameters; target)`, refusing a pending
#   target, a target other than the levels file's and an operating v_feed other than the
#   snapshot's reference.
# - `initial_baseline_state(policy) -> (; committed, lookups)`; `plan` appends to `lookups`
#   one `(; cycle, point, y_feed, flow_factor, clamped, span, wall_s)` per decision.
using CO2CaptureAdsorptionModels
using Test

@isdefined(bl_map_csv) || include("baseline_helpers.jl")

"""
    bp_operating(v_feed::Real) -> OperatingParameters

The base case's operating parameters with `v_feed` (m s⁻¹): the departure factor is
`v_feed` itself, the base case's v_feed being 1 m s⁻¹ (haghpanah2013 Table 4).
"""
function bp_operating(v_feed::Real)
    haghpanah2013_parameters().operating.v_feed == 1.0 || error("the base case's v_feed is not 1 m s⁻¹")
    p, _ = apply_departures(haghpanah2013_parameters(), [(:operating, :v_feed) => v_feed])
    return p.operating
end

"""
    bp_policy(; ys::AbstractVector{<:Real} = BL_Y, fs::AbstractVector{<:Real} = BL_F, t_ads::AbstractMatrix{<:Real} = BL_T2_T_ADS, P_I::AbstractMatrix{<:Real} = BL_T2_P_I, levels::AbstractMatrix{<:Integer} = fill(2, size(t_ads)), v_feed::Real = 0.5, t2_pending::Bool = false, target::AbstractString = "t2") -> BaselinePolicy

The policy on a hand map written as a snapshot pair, with reference and operating v_feed
`v_feed` (m s⁻¹; 0.5, so that every flow factor here is exact in floating point).
"""
function bp_policy(;
        ys::AbstractVector{<:Real} = BL_Y, fs::AbstractVector{<:Real} = BL_F, t_ads::AbstractMatrix{<:Real} = BL_T2_T_ADS,
        P_I::AbstractMatrix{<:Real} = BL_T2_P_I, levels::AbstractMatrix{<:Integer} = fill(2, size(t_ads)), v_feed::Real = 0.5,
        t2_pending::Bool = false, target::AbstractString = "t2",
    )
    pair = bl_snapshot_pair(; map_text = bl_map_csv(ys, fs, t_ads, P_I; t2_pending), levels, v_feed_reference = v_feed)
    return BaselinePolicy(read_uss_snapshot(pair.map, pair.levels), bp_operating(v_feed); target)
end

"""
    bp_observation(feeds::AbstractVector{<:Tuple{Real, Real}}; v_0::Real = 0.5, t_solve::Real = 12.0) -> Observation

The observation at the first decision point of cycle 1, tau = 0 (start of adsorption): one
pressurisation input piece of 1 s per feed (y_feed, flow factor), in order, each applied as
(y_feed, flow factor × `v_0`); the nominal plan in force; no measurements; earliest stop
`t_solve` (s).
"""
function bp_observation(feeds::AbstractVector{<:Tuple{Real, Real}}; v_0::Real = 0.5, t_solve::Real = 12.0)
    nominal = CycleDecision(15.0, 20000.0)
    pieces = [InputPiece(:press, k - 1.0, Float64(k), nominal, FeedInput(Float64(y), f * v_0)) for (k, (y, f)) in enumerate(feeds)]
    ledger = Ledger(zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS)), zeros(4), zeros(4))
    return Observation(1, 1, CyclePosition(1, :ads, 0.0), nominal, Float64(t_solve), MeasurementSeries{Float64}[], pieces, ledger, nothing)
end

"""
    bp_decide(policy::BaselinePolicy, y_feed::Real, flow_factor::Real) -> NamedTuple

The policy's plan and its recorded lookup at a single feed (y_feed, flow factor).
"""
function bp_decide(policy::BaselinePolicy, y_feed::Real, flow_factor::Real)
    decision, state = plan(policy, initial_baseline_state(policy), bp_observation([(y_feed, flow_factor)]))
    return (; decision, lookup = only(state.lookups))
end

@testset "CL62: the baseline's decision is the map's t2 value at the feed: a cell's centre the mean of its four corners, outside the grid the clamped edge value flagged, on an edge not flagged, t1 never read, a pending t2 refused [harness plan amendment 3, design 2; official-runs plan item 7a]" begin
    policy = bp_policy()
    # The centre of the one cell: the mean of the four corners.
    centre = bp_decide(policy, 0.15625, 0.75)
    @test centre.decision == CycleDecision(106.0, 46000.0)
    @test centre.lookup.clamped === false
    # y_feed above the grid: clamped to the upper edge, the mean of that edge's two corners.
    outside = bp_decide(policy, 0.25, 0.75)
    @test outside.decision == CycleDecision(108.0, 48000.0)
    @test outside.lookup.clamped === true
    # A flow factor below the grid at a y node: the corner (y1, f1).
    below = bp_decide(policy, 0.125, 0.25)
    @test below.decision == CycleDecision(100.0, 40000.0)
    @test below.lookup.clamped === true
    # On the upper y edge exactly: the same value as outside, not flagged.
    edge = bp_decide(policy, 0.1875, 0.75)
    @test edge.decision == CycleDecision(108.0, 48000.0)
    @test edge.lookup.clamped === false
    # t1's corners differ from t2's by 50 s and 10 kPa: none of the values above is t1's.
    @test centre.decision != CycleDecision(56.0, 36000.0)
    # A pending t2: refused when the policy is built, naming the target.
    refused = try
        bp_policy(; t2_pending = true)
        nothing
    catch error
        error
    end
    @test refused isa ArgumentError
    @test refused isa ArgumentError && occursin("t2", refused.msg) && occursin("pending", refused.msg)
    # A target other than the levels file's: refused, naming both.
    other = try
        bp_policy(; target = "t1")
        nothing
    catch error
        error
    end
    @test other isa ArgumentError && occursin("t1", other.msg) && occursin("t2", other.msg)
end

@testset "CL63: the feed given to the map is that of the last input piece before tau = 0, not an earlier piece nor a mean over pieces [Monte Carlo plan question 17 (a); harness plan amendment 3, design 3; details 2026-12-31 (b)]" begin
    policy = bp_policy()
    # Pressurisation at (0.10, 1.0), then at (0.13, 0.875): the lookup is at (0.13, 0.875).
    decision, state = plan(policy, initial_baseline_state(policy), bp_observation([(0.1, 1.0), (0.13, 0.875)]))
    lookup = only(state.lookups)
    @test lookup.y_feed == 0.13
    @test lookup.flow_factor == 0.875
    @test lookup.clamped === false
    @test decision == CycleDecision(map_lookup(policy.uss_map, 0.13, 0.875; target = "t2").t_ads, map_lookup(policy.uss_map, 0.13, 0.875; target = "t2").P_I)
    # Neither the earlier piece's feed (clamped in y) nor the mean of the two.
    @test decision != bp_decide(policy, 0.1, 1.0).decision
    @test decision != bp_decide(policy, 0.115, 0.9375).decision
    # f̂ is the measured v_feed over the operating v_feed: the same feed at twice the
    # reference velocity gives twice the flow factor (clamped to the grid's 1.0).
    fast = bp_policy(; v_feed = 0.25)
    _, fast_state = plan(fast, initial_baseline_state(fast), bp_observation([(0.13, 0.875)]))
    @test only(fast_state.lookups).flow_factor == 1.75
    # No input piece: refused, naming the decision point.
    empty_observation = bp_observation(Tuple{Float64, Float64}[])
    @test_throws ArgumentError plan(policy, initial_baseline_state(policy), empty_observation)
end

@testset "CL65 (span): map_P_I_level_span is the largest minus the smallest P_I level of the four corners of the lookup's cell, not of the map [harness plan amendment 3, design 6; decision pack Sec. 6]" begin
    # Three y nodes: the lower cell's corners are on levels 2, 2, 3, 4 (span 2); the map's
    # levels run from 2 to 9 (span 7).
    ys = [0.125, 0.1875, 0.25]
    t_ads = [100.0 108.0; 104.0 112.0; 106.0 114.0]
    P_I = [40000.0 48000.0; 44000.0 52000.0; 46000.0 54000.0]
    levels = [2 2; 3 4; 9 9]
    policy = bp_policy(; ys, t_ads, P_I, levels)
    @test bp_decide(policy, 0.15625, 0.75).lookup.span == 2
    # The upper cell: corners 3, 4, 9, 9.
    @test bp_decide(policy, 0.21875, 0.75).lookup.span == 6
    # Clamped above the grid: the last cell's corners.
    @test bp_decide(policy, 0.5, 0.75).lookup.span == 6
end
