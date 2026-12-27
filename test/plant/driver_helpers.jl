# Helpers of the cycle-driver tests (test/plant/driver.jl) and of the stage 3, closed-loop
# and filter tests that reuse its fixture runs (predict.jl, inputs.jl, estimator.jl,
# controller.jl, ukf_estimator.jl): the scripted policy, the bitwise comparison, hand-built
# segment lists, the shared driver runs and the poisoned observations of CL5 and UF4.
# Holds no test sets (test/groups.jl, the helper-only rule).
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

"""
    poisoned(observation::Observation) -> Observation

`observation` with every value of its plant state (if any) and of its ledger replaced by NaN.
"""
function poisoned(observation::Observation)
    o = observation
    ledger = Ledger(fill(NaN, size(o.ledger.n)), fill(NaN, length(o.ledger.E)), fill(NaN, length(o.ledger.duration)))
    state = o.state === nothing ? nothing : nan_state(o.state)
    return Observation(o.cycle, o.point, o.position, o.in_force, o.earliest_stop, o.measurements, o.inputs, ledger, state)
end

"""
    nan_state(state::PlantState) -> PlantState

A copy of `state` with every floating-point array of its bed and devices filled with NaN.
"""
function nan_state(state::PlantState)
    copied = deepcopy(state)
    parts = copied.devices === nothing ? (copied.bed,) : (copied.bed, copied.devices...)
    for part in parts, name in fieldnames(typeof(part))
        value = getfield(part, name)
        value isa AbstractArray{<:AbstractFloat} && fill!(value, NaN)
    end
    return copied
end
