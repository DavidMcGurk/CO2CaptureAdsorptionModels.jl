# Tests PI12, PI13 (b) and PI23 of docs/plans/mpc-interface-and-training-data.md, Sec. 4:
# the cycle driver (W7) against hand-built segment lists run with `advance`, and the
# measurement samples it takes at report-step ends. On the N = 10 models of the shared
# fixture's type; nothing is written. Every timing, decision, feed and measurement value
# below is a test input, not a design value; times are whole or dyadic seconds on the
# fixture's step grid, so that every sum is exact.
using CO2CaptureAdsorptionModels
using Test

@isdefined(plant_fixtures) || include("fixtures.jl")

if !@isdefined(ScriptedPolicy)
    """
        ScriptedPolicy

    A test policy: the initial plan is the nominal one, and at the `k`-th decision point
    of a cycle it returns `plans[k]` if there is one, otherwise no plan. Its state is the
    vector of the observations it has been given, extended by each call.
    """
    struct ScriptedPolicy <: CyclePolicy
        plans::Dict{Int, CycleDecision{Float64}}
    end
    const DRIVER_INPUTS = Ref{Union{Nothing, NamedTuple}}(nothing)
    const DRIVER_FIXTURES = Ref{Union{Nothing, NamedTuple}}(nothing)
    const DRIVER_FIXED_RUN = Ref{Union{Nothing, NamedTuple}}(nothing)
end

"""
    initial_plan(policy::ScriptedPolicy, policy_state::Any, nominal::CycleDecision) -> CycleDecision

`nominal`.
"""
CO2CaptureAdsorptionModels.initial_plan(policy::ScriptedPolicy, policy_state::Any, nominal::CycleDecision) = nominal

"""
    plan(policy::ScriptedPolicy, policy_state::AbstractVector, observation::Observation) -> Tuple

`(policy.plans[k] or nothing, [policy_state; observation])` at the `k`-th decision point.
"""
function CO2CaptureAdsorptionModels.plan(policy::ScriptedPolicy, policy_state::AbstractVector, observation::Observation)
    return get(policy.plans, observation.point, nothing), vcat(policy_state, Any[observation])
end

"""
    identical(a::Any, b::Any) -> Bool

Whether `a` and `b` have the same type and the same value bit for bit: numbers, symbols
and strings by `===`, arrays and tuples element by element, other values field by field.
"""
function identical(a::Any, b::Any)
    typeof(a) === typeof(b) || return false
    a isa AbstractArray && return size(a) == size(b) && all(k -> identical(a[k], b[k]), eachindex(a))
    a isa Tuple && return all(k -> identical(a[k], b[k]), eachindex(a))
    fieldcount(typeof(a)) == 0 && return a === b
    return all(name -> identical(getfield(a, name), getfield(b, name)), fieldnames(typeof(a)))
end

"""
    run_by_hand(model::CycleModel, state::PlantState, position::CyclePosition, segments::AbstractVector{<:Tuple}) -> NamedTuple

`(; state, position, records, states)`: `advance` from `state` at `position` over
`segments`, each `(t_end, decision, feed)` with `t_end` (s) the end of the segment in the
step of the position reached so far; `states` holds the state after each segment.
"""
function run_by_hand(model::CycleModel, state::PlantState, position::CyclePosition, segments::AbstractVector{<:Tuple})
    records, states = SegmentRecord[], PlantState[]
    for (t_end, decision, feed) in segments
        state, position, record = advance(model, state, position, t_end - position.elapsed, decision, feed)
        push!(records, record)
        push!(states, state)
    end
    return (; state, position, records, states)
end

"""
    cycle_ledger(model::CycleModel, records::AbstractVector{<:SegmentRecord}) -> Ledger

The ledgers of `records` combined in order.
"""
cycle_ledger(model::CycleModel, records::AbstractVector{<:SegmentRecord}) = combine([segment_ledger(model, r) for r in records])

"""
    driver_run(policy::CyclePolicy, timing::DecisionTiming; feed::FeedTrajectory, recording::AbstractVector{<:Real} = Float64[], t_run::Real = 0.0) -> NamedTuple

One cycle of `run_cycle` on the driver test model from the fixture's initial state at the
start of cycle 1, at the run time `t_run` (s), with the measurements of `driver_inputs`, the
adsorption recording times `recording` (s), full state access, the policy state `Any[]`, and a hook
that collects every `(given, returned)` pair of positions: `(; state, position,
policy_state, record, pairs)`.
"""
function driver_run(
        policy::CyclePolicy, timing::DecisionTiming; feed::FeedTrajectory, recording::AbstractVector{<:Real} = Float64[],
        t_run::Real = 0.0,
    )
    (; model, measurements, state0) = driver_inputs()
    pairs = Tuple{CyclePosition, CyclePosition}[]
    hook = (given::CyclePosition, returned::CyclePosition) -> push!(pairs, (given, returned))
    state, position, policy_state, record = run_cycle(
        model, state0, CyclePosition(1, :press, 0.0), policy, Any[];
        timing, feed, t_run, measurements, recording, state_access = true, segment_hook = hook,
    )
    return (; state, position, policy_state, record, pairs)
end

"""
    driver_inputs() -> NamedTuple

The shared inputs of the driver tests: the plant fixture's `p`, nominal decision `d` and
feed `feed`, its records and states; `model`, one fresh-mode `plant_model`; `state0`,
the fixture's initial state; `measurements`, the test's `MeasurementSet` (sampled every
2 s, a multiple of `max_dt` on the step grid). Built on the first call, then returned
from memory.
"""
function driver_inputs()
    if DRIVER_INPUTS[] === nothing
        (; p, decision, feed, states, records, state0) = plant_fixtures()
        L = p.column.L
        measurements = MeasurementSet(;
            L, T_positions = [0.25 * L, 0.5 * L, 0.75 * L], P_positions = [0.0, L], wall = true, sampling_interval = 2.0,
        )
        DRIVER_INPUTS[] = (; p, d = decision, feed, states, records, state0, model = plant_model(), measurements)
    end
    return DRIVER_INPUTS[]
end

"""
    driver_fixtures() -> NamedTuple

`driver_inputs()` and PI12's shared runs: its `timing`, the plan `revised` it revises
to, and its two driver runs with their hand-built references (`revision`,
`revision_by_hand`, `every_point`, `every_point_by_hand`). Built on the first call, then
returned from memory.
"""
function driver_fixtures()
    if DRIVER_FIXTURES[] === nothing
        inputs = driver_inputs()
        (; p, d, feed, states, model) = inputs
        o = p.operating
        # PI12's timing: decision points at 2 s, then every 4 s (2 s once the stop of the
        # latest plan is within 3 s), t_solve 2 s.
        timing = DecisionTiming(; start = 2.0, coarse = 4.0, fine = 2.0, window = 3.0, t_solve = 2.0, min_gap = 2.0^-6)
        revised = CycleDecision(o.t_ads - 4.0, 1.5 * o.P_I)
        trajectory = constant_feed(feed)
        # The revised plan at the second decision point, τ = 6 s, in force from 8 s; a
        # recording time at 9 s puts a segment under it before the stop.
        revision = driver_run(ScriptedPolicy(Dict(2 => revised)), timing; feed = trajectory, recording = [9.0])
        revision_by_hand = run_by_hand(
            model, states[2], CyclePosition(1, :ads, 0.0),
            [
                (2.0, d, feed), (6.0, d, feed), (8.0, d, feed), (9.0, revised, feed), (revised.t_ads, revised, feed),
                (o.t_bd, revised, feed), (o.t_evac, revised, feed),
            ],
        )
        # The nominal plan at every decision point (2, 6 and 10 s), in force from 4, 8, 12 s.
        every_point = driver_run(ScriptedPolicy(Dict(k => d for k in 1:3)), timing; feed = trajectory)
        every_point_by_hand = run_by_hand(
            model, states[2], CyclePosition(1, :ads, 0.0),
            [(t, d, feed) for t in (2.0, 4.0, 6.0, 8.0, 10.0, 12.0, o.t_ads, o.t_bd, o.t_evac)],
        )
        DRIVER_FIXTURES[] = (;
            inputs..., timing, revised, revision, revision_by_hand, every_point, every_point_by_hand,
        )
    end
    return DRIVER_FIXTURES[]
end

"""
    fixed_nominal_run() -> NamedTuple

`driver_run` of `NominalPolicy` with no decision point and the fixture's constant feed,
shared by PI23 and the measurement samples. Run on the first call, then returned from
memory.
"""
function fixed_nominal_run()
    if DRIVER_FIXED_RUN[] === nothing
        DRIVER_FIXED_RUN[] = driver_run(NominalPolicy(), no_decision_timing(; min_gap = 2.0^-6); feed = constant_feed(driver_inputs().feed))
    end
    return DRIVER_FIXED_RUN[]
end

"""
    test_against_hand(run::NamedTuple, by_hand::NamedTuple, press::SegmentRecord, model::CycleModel) -> Nothing

The driver's cycle `run` against the hand-built list `by_hand` that starts at the end of
pressurisation, whose pressurisation is the fixture's segment `press`: every segment
record, the end state and position, and the cycle's ledger bit for bit.
"""
function test_against_hand(run::NamedTuple, by_hand::NamedTuple, press::SegmentRecord, model::CycleModel)
    segments = run.record.segments
    @test length(segments) == 1 + length(by_hand.records)
    @test identical(first(segments), press)
    @test all(k -> identical(segments[k + 1], by_hand.records[k]), eachindex(by_hand.records))
    @test identical(run.state, by_hand.state)
    @test run.position == by_hand.position == CyclePosition(2, :press, 0.0)
    @test identical(run.record.ledger, cycle_ledger(model, [press; by_hand.records]))
    return nothing
end

@testset "PI12: a revised plan at the second decision point tau against a hand-built segment list with that plan from tau + t_solve [plan Sec. 2.4, rules 0-3; determinism]" begin
    (; d, records, model, revised, revision, revision_by_hand, every_point, every_point_by_hand) = driver_fixtures()

    @testset "a non-nominal plan at the second decision point, tau = 6 s, in force from 8 s" begin
        plans = revision.record.plans
        @test [r.tau for r in plans] == [2.0, 6.0]
        @test [r.status for r in plans] == [:none, :accepted]
        @test (revision.record.decision.t_ads, revision.record.decision.P_I) == (revised.t_ads, revised.P_I)
        test_against_hand(revision, revision_by_hand, records[1], model)
        # Each adsorption segment ran under the plan in force at its start.
        ads = filter(r -> r.step === :ads, revision.record.segments)
        @test [(r.t_start, r.t_end) for r in ads] == [(0.0, 2.0), (2.0, 6.0), (6.0, 8.0), (8.0, 9.0), (9.0, revised.t_ads)]
        @test [r.decision.t_ads for r in ads] == [d.t_ads, d.t_ads, d.t_ads, revised.t_ads, revised.t_ads]
        @test [r.decision.P_I for r in ads] == [d.P_I, d.P_I, d.P_I, revised.P_I, revised.P_I]
        @test any(point -> point.label === :recording && point.position == CyclePosition(1, :ads, 9.0), revision.record.points)
    end

    @testset "what the policy saw at the first and second decision points" begin
        observations = revision.policy_state
        @test length(observations) == 2
        hand_states = revision_by_hand.states
        for (k, (observation, tau, state)) in enumerate(zip(observations, (2.0, 6.0), (hand_states[1], hand_states[2])))
            @test observation.point == k
            @test observation.position == CyclePosition(1, :ads, tau)
            @test (observation.in_force.t_ads, observation.in_force.P_I) == (d.t_ads, d.P_I)
            @test observation.earliest_stop == tau + 2.0
            @test observation.state !== nothing && identical(observation.state, state)
            @test identical(observation.ledger, cycle_ledger(model, [records[1]; revision_by_hand.records[1:k]]))
        end
    end

    @testset "every position given to the plant is the one it returned last" begin
        pairs = revision.pairs
        @test first(first(pairs)) == CyclePosition(1, :press, 0.0)
        @test all(k -> pairs[k + 1][1] === pairs[k][2], 1:(length(pairs) - 1))
        @test last(last(pairs)) === revision.position
    end

    @testset "the nominal plan at every decision point" begin
        plans = every_point.record.plans
        @test [r.tau for r in plans] == [2.0, 6.0, 10.0]
        @test all(r -> r.status === :accepted, plans)
        test_against_hand(every_point, every_point_by_hand, records[1], model)
    end
end

@testset "PI13 (b): a feed trajectory against the FeedInputs it holds on the same segment boundaries [plan Sec. 2.5 (b); D012; determinism]" begin
    (; p, d, feed, state0, records, states, model, revision, revision_by_hand) = driver_fixtures()
    o = p.operating

    @testset "a constant trajectory against a constant FeedInput (PI12's runs)" begin
        @test all(r -> identical(r.feed_input, feed), revision.record.segments)
        test_against_hand(revision, revision_by_hand, records[1], model)
    end

    @testset "a table trajectory with holds in pressurisation, adsorption and blowdown" begin
        # Hold starts at 8 s (pressurisation), 20 s (adsorption, 5 s in) and 50 s
        # (blowdown, 20 s in), run time from the start of cycle 1.
        y_feed, factor = [0.15, 0.12, 0.2, 0.1], [1.0, 0.9, 1.1, 1.0]
        trajectory = table_feed([0.0, 8.0, 20.0, 50.0], y_feed, factor; v_0 = o.v_feed, t_end = 100.0)
        held = [FeedInput(y_feed[k], factor[k] * o.v_feed) for k in 1:4]
        run = driver_run(NominalPolicy(), no_decision_timing(; min_gap = 2.0^-6); feed = trajectory)
        by_hand = run_by_hand(
            model, state0, CyclePosition(1, :press, 0.0),
            [
                (8.0, d, held[1]), (o.t_press, d, held[2]), (5.0, d, held[2]), (o.t_ads, d, held[3]),
                (20.0, d, held[3]), (o.t_bd, d, held[4]), (o.t_evac, d, held[4]),
            ],
        )
        @test length(run.record.segments) == length(by_hand.records)
        @test all(k -> identical(run.record.segments[k], by_hand.records[k]), eachindex(by_hand.records))
        @test identical(run.state, by_hand.state)
        @test identical(run.record.ledger, cycle_ledger(model, by_hand.records))
    end
end

@testset "PI23: fixed nominal operation, one decision at the start, one at mid-adsorption [plan Sec. 2.4, operating modes]" begin
    (; p, d, feed, states, records, model) = driver_inputs()
    o = p.operating
    trajectory = constant_feed(feed)
    min_gap = 2.0^-6
    # The decision times: the start of adsorption, and 8 s, a grid time next to half the
    # nominal adsorption step (7.5 s lies midway between the grid times 7 s and 8 s).
    start = single_decision_timing(; start = 0.0, t_solve = 2.0, min_gap)
    mid = single_decision_timing(; start = 8.0, t_solve = 2.0, min_gap)
    changed = CycleDecision(o.t_ads - 4.0, 1.5 * o.P_I)

    @testset "fixed nominal operation against the fixture's whole-step cycle" begin
        run = fixed_nominal_run()
        @test isempty(run.record.plans)
        @test length(run.record.segments) == 4
        @test all(k -> identical(run.record.segments[k], records[k]), 1:4)
        @test identical(run.state, states[5])
        @test identical(run.record.ledger, cycle_ledger(model, collect(records)))
    end

    @testset "the nominal plan at the start of adsorption, in force from 2 s" begin
        run = driver_run(SingleDecision(d), start; feed = trajectory)
        @test [(r.tau, r.status) for r in run.record.plans] == [(0.0, :accepted)]
        by_hand = run_by_hand(
            model, states[2], CyclePosition(1, :ads, 0.0),
            [(2.0, d, feed), (o.t_ads, d, feed), (o.t_bd, d, feed), (o.t_evac, d, feed)],
        )
        test_against_hand(run, by_hand, records[1], model)
    end

    @testset "the nominal plan at mid-adsorption, 8 s, in force from 10 s" begin
        run = driver_run(SingleDecision(d), mid; feed = trajectory)
        @test [(r.tau, r.status) for r in run.record.plans] == [(8.0, :accepted)]
        @test any(point -> point.label === :decision && point.position == CyclePosition(1, :ads, 8.0), run.record.points)
        by_hand = run_by_hand(
            model, states[2], CyclePosition(1, :ads, 0.0),
            [(8.0, d, feed), (10.0, d, feed), (o.t_ads, d, feed), (o.t_bd, d, feed), (o.t_evac, d, feed)],
        )
        test_against_hand(run, by_hand, records[1], model)
    end

    for (name, policy, timing) in (
            ("a changed plan at the start", SingleDecision(changed), start),
            ("a changed plan at mid-adsorption", SingleDecision(changed), mid),
            ("a changed precommitted plan in fixed operation", PrecommittedPolicy(changed), no_decision_timing(; min_gap)),
        )
        @testset "$name: realised t_ads and P_I as decided" begin
            run = driver_run(policy, timing; feed = trajectory)
            (; decision, segments, points) = run.record
            @test (decision.t_ads, decision.P_I) == (changed.t_ads, changed.P_I)
            @test last(filter(r -> r.step === :ads, segments)).t_end == changed.t_ads
            @test all(r -> r.decision.P_I == changed.P_I, filter(r -> r.step in (:bd, :evac), segments))
            ads_end = only(filter(point -> point.label === :ads_end, points))
            @test ads_end.position == CyclePosition(1, :bd, 0.0)
            @test ads_end.t_run == o.t_press + changed.t_ads
            @test run.position == CyclePosition(2, :press, 0.0)
        end
    end
end

@testset "Measurement samples are the states at report-step ends [plan Secs. 2.3, 2.7; W7]" begin
    (; p, feed, model, measurements) = driver_inputs()
    fixture = plant_fixtures()
    run = fixed_nominal_run()
    series = run.record.measurements
    @test [s.step for s in series] == collect(CYCLE_STEPS)
    for (k, step) in enumerate(CYCLE_STEPS)
        D = step_duration(p.operating, step, fixture.decision)
        times = collect(2.0:2.0:D)
        @test series[k].t == times
        # The fixture's state at each sample time, found from its own ministep lengths:
        # the ministep whose end lies within 1e-9 s of the time (a float sum of a few
        # hundred lengths; distinct ministep ends are further apart than that).
        raw = fixture.steps[k]
        ends = cumsum(raw.timesteps)
        expected = map(times) do t
            i = argmin(abs.(ends .- t))
            @test abs(ends[i] - t) < 1.0e-9
            measure(measurements, get_state(model, raw.states[i]), step, feed)
        end
        @test isequal(series[k].values, reduce(hcat, [m.values for m in expected]))
        @test series[k].available == reduce(hcat, [m.available for m in expected])
    end
end

@testset "Rule 5: soft boundaries merged onto the earlier boundary [plan Sec. 2.4, rule 5; question 11]" begin
    (; p, d, feed) = driver_inputs()
    o = p.operating
    # Test inputs: min_gap 2^-6 s, below the grid's smallest step (first_dt = 0.05 s, so
    # check_timing accepts it); the nominal plan at 8 s, in force from 10 s; recording times
    # off the grid (run_cycle does not require them on it): r₀ = 0.15 - 2^-7 s, 8 - 2^-7 s
    # (2^-7 s before the decision time) and 10 + 2^-7 s (2^-7 s after the effect time); a
    # hold start 0.2 s into adsorption (run time 15.2 s), snapped back to the grid point
    # 0.15 s, which lies 2^-7 s, within min_gap, after r₀.
    r_0 = 0.15 - 2.0^-7
    timing = single_decision_timing(; start = 8.0, t_solve = 2.0, min_gap = 2.0^-6)
    held = [FeedInput(0.15, o.v_feed), FeedInput(0.12, 0.9 * o.v_feed)]
    trajectory = table_feed([0.0, o.t_press + 0.2], [0.15, 0.12], [1.0, 0.9]; v_0 = o.v_feed, t_end = 100.0)
    run = driver_run(SingleDecision(d), timing; feed = trajectory, recording = [r_0, 8.0 - 2.0^-7, 10.0 + 2.0^-7])
    (; segments, points) = run.record
    ads = filter(r -> r.step === :ads, segments)
    @test [(r.t_start, r.t_end) for r in ads] == [(0.0, r_0), (r_0, 8.0), (8.0, 10.0), (10.0, o.t_ads)]
    # The hold's grid point merged onto r₀, the end kept before it: the new feed from r₀,
    # less than min_gap before its grid point, never later.
    @test identical(segments[1].feed_input, held[1]) && identical(segments[2].feed_input, held[1])
    @test all(r -> identical(r.feed_input, held[2]), segments[3:end])
    # r₀ recorded at itself; 8 - 2^-7 s merged onto r₀, already recorded there, and
    # 10 + 2^-7 s onto the effect time.
    recorded = filter(point -> point.label === :recording, points)
    @test [point.position for point in recorded] == [CyclePosition(1, :ads, r_0), CyclePosition(1, :ads, 10.0)]
    @test [point.t_run for point in recorded] == [o.t_press + r_0, o.t_press + 10.0]
    # A min_gap of 0.5 s, beyond the grid's smallest step, would merge grid points (and so
    # move a feed change more than max_dt early): run_cycle refuses it before simulating.
    wide = single_decision_timing(; start = 8.0, t_solve = 2.0, min_gap = 0.5)
    @test_throws "min_gap" driver_run(SingleDecision(d), wide; feed = trajectory, recording = Float64[])
end

@testset "Feed changes snapped back to the step grid [plan Sec. 2.5 (b); D012]" begin
    (; p, feed) = driver_inputs()
    o = p.operating
    # Test inputs: hold starts 0.05 s (max_dt / 20) before the grid point 4 s of adsorption
    # (run time 15 + 3.95 s) and 0.05 s after the grid point 4 s of blowdown (run time
    # 15 + 15 + 4.05 s). Each feed change applies from the grid point at or before it.
    trajectory = table_feed(
        [0.0, o.t_press + 3.95, o.t_press + o.t_ads + 4.05], [0.15, 0.12, 0.2], [1.0, 0.9, 1.1];
        v_0 = o.v_feed, t_end = 100.0,
    )
    held = [FeedInput(0.15, o.v_feed), FeedInput(0.12, 0.9 * o.v_feed), FeedInput(0.2, 1.1 * o.v_feed)]
    run = driver_run(NominalPolicy(), no_decision_timing(; min_gap = 2.0^-6); feed = trajectory)
    (; segments) = run.record
    @test [(r.step, r.t_start, r.t_end) for r in segments] ==
        [(:press, 0.0, o.t_press), (:ads, 0.0, 3.0), (:ads, 3.0, o.t_ads), (:bd, 0.0, 4.0), (:bd, 4.0, o.t_bd), (:evac, 0.0, o.t_evac)]
    @test [identical(r.feed_input, h) for (r, h) in zip(segments, held[[1, 1, 2, 2, 3, 3]])] == fill(true, 6)
end

@testset "Hold starts at non-dyadic run times: one boundary value for the segment and its feed [plan Sec. 2.5 (b); D012]" begin
    (; p, feed) = driver_inputs()
    o = p.operating
    # Test inputs: the cycle starts at run time 0.137 s, and the hold starts at 5.137 s, 5 s
    # into pressurisation, where 0.137 + (5.137 - 0.137) exceeds 5.137 by one ulp; a
    # non-dyadic adsorption time, 12.3 s.
    @test 0.137 + (5.137 - 0.137) > 5.137
    decision = CycleDecision(12.3, o.P_I)
    trajectory = table_feed([0.0, 5.137], [0.15, 0.12], [1.0, 0.9]; v_0 = o.v_feed, t_end = 200.0)
    held = [FeedInput(0.15, o.v_feed), FeedInput(0.12, 0.9 * o.v_feed)]
    run = driver_run(PrecommittedPolicy(decision), no_decision_timing(; min_gap = 2.0^-6); feed = trajectory, t_run = 0.137)
    (; segments) = run.record
    press = filter(r -> r.step === :press, segments)
    @test [(r.t_start, r.t_end) for r in press] == [(0.0, 5.0), (5.0, o.t_press)]
    @test identical(press[1].feed_input, held[1]) && identical(press[2].feed_input, held[2])
    @test all(r -> identical(r.feed_input, held[2]), segments[3:end])
    @test run.record.decision.t_ads == 12.3
    @test run.record.t_run_end == 0.137 + o.t_press + 12.3 + o.t_bd + o.t_evac
end

@testset "Rule 5 moves the stop onto an earlier boundary: the stop is resolve_stop's [plan Sec. 2.4, rules 3-5]" begin
    (; p, feed) = driver_inputs()
    o = p.operating
    # Test inputs: a precommitted t_ads 2^-7 s after a recording time at 11 s, closer than
    # min_gap = 2^-6 s, so the stop is merged onto 11 s with the plan's P_I.
    planned = CycleDecision(11.0 + 2.0^-7, 1.5 * o.P_I)
    run = driver_run(
        PrecommittedPolicy(planned), no_decision_timing(; min_gap = 2.0^-6); feed = constant_feed(feed), recording = [11.0],
    )
    (; decision, merged, segments, points) = run.record
    @test merged
    @test (decision.t_ads, decision.P_I) == (11.0, planned.P_I)
    @test last(filter(r -> r.step === :ads, segments)).t_end == 11.0
    @test only(filter(point -> point.label === :ads_end, points)).t_run == o.t_press + 11.0
end
