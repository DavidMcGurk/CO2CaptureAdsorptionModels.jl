# Plant interface, W7: the cycle driver. One cycle of the plant under the decision protocol
# of plan Sec. 2.4 (rules 0-5, `timing.jl`), a policy, a feed trajectory held per segment
# (Sec. 2.5 (b), D012) and a measurement set sampled at report-step ends (Sec. 2.7). SI
# units throughout. Times are step-local (s since the start of the step) unless called run
# time (s since the start of the run, the clock of the feed trajectory).

"""
    CyclePolicy

A decision policy of the cycle driver. A policy `P` defines
`initial_plan(policy::P, policy_state, nominal::CycleDecision) -> CycleDecision`, the
plan in force from the start of adsorption (rule 0), or instead the form with the run's
`DecisionBounds` as a fourth argument when that plan depends on them, and
`plan(policy::P, policy_state, observation::Observation) -> (Union{Nothing, CycleDecision}, policy_state)`,
its answer at a decision point and its new state; any memory is in `policy_state`. Plan
Sec. 2.4.
"""
abstract type CyclePolicy end

"""
    NominalPolicy <: CyclePolicy

Nominal operation: the initial plan is the nominal decision and no plan is returned.
"""
struct NominalPolicy <: CyclePolicy end

"""
    PrecommittedPolicy{V <: Real} <: CyclePolicy

A decision fixed before the cycle: the initial plan is `decision` (the training runs'
pre-drawn decision, plan Sec. 2.11, B3) and no plan is returned, so it is never revised.
"""
struct PrecommittedPolicy{V <: Real} <: CyclePolicy
    decision::CycleDecision{V}
end

"""
    SingleDecision{V <: Real} <: CyclePolicy

One decision: the initial plan is the nominal decision, and `decision` is returned at the
first decision point of the cycle and no plan at any later one.
"""
struct SingleDecision{V <: Real} <: CyclePolicy
    decision::CycleDecision{V}
end

"""
    BreakthroughRule{V <: Real} <: CyclePolicy

The breakthrough-threshold rule (plan Sec. 2.4, operating modes; question 25 (a)): the
adsorption step ends at the first sampled measurement of the `signal` at or above the
`threshold` plus the `latency` (s). `index` is the signal's row in the measurement set's
`signal_names`; `threshold` is in the signal's SI unit (1 for a CO2 fraction, mol s⁻¹
for a flow, Pa, K); `sampling_interval` (s) is the set's. The stop of its initial plan is
the upper bound `t_ads_max` of the run's `DecisionBounds` (`initial_plan` with the
bounds). A project definition, not a cited method (plan Sec. 6).

The rule reads the samples at its decision points, so the run's `DecisionTiming` must
place them at the sample times (start = coarse = fine = the sampling interval of the
`MeasurementSet`); its stop is then the crossing sample's time plus `latency`, known to
within one sampling interval of the continuous crossing, and `plan` refuses a crossing
sample before the decision point. The latency must be at least the run's `t_solve` (rule 2).

    BreakthroughRule(set::MeasurementSet; signal::AbstractString, threshold::Real, latency::Real) -> BreakthroughRule

`ArgumentError` naming the value and its unit for a `signal` that is not one of
`signal_names(set)`; a `threshold` that is not finite, outside [0, 1] for a CO2 fraction
(`y_*`), or not positive for a pressure or temperature (`P@`, `T@`, `T_w@`); a `latency`
that is negative or not finite.
"""
struct BreakthroughRule{V <: Real} <: CyclePolicy
    signal::String
    index::Int
    threshold::V
    latency::V
    sampling_interval::V
end

function BreakthroughRule(set::MeasurementSet; signal::AbstractString, threshold::Real, latency::Real)
    names = signal_names(set)
    index = findfirst(==(signal), names)
    index === nothing && throw(
        ArgumentError("signal = $(repr(signal)) is not a signal of the measurement set; its signals are $(join(names, ", "))"),
    )
    check_threshold(signal, threshold)
    isfinite(latency) && latency >= 0 ||
        throw(ArgumentError("latency = $(with_unit(latency, "s")) must be non-negative and finite"))
    interval = set.sampling_interval
    V = promote_type(typeof(threshold), typeof(latency), typeof(interval))
    return BreakthroughRule{V}(String(signal), index, threshold, latency, interval)
end

"""
    check_threshold(signal::AbstractString, threshold::Real) -> Real

`threshold`, or an `ArgumentError` naming it with the unit of `signal` (`signal_names`)
unless it is finite and, for a CO2 fraction (`y_*`, 1), in [0, 1], for a pressure
(`P@`, Pa) or a temperature (`T@`, `T_w@`, K), positive. Flows (`F_*`, mol s⁻¹) need only
be finite.
"""
function check_threshold(signal::AbstractString, threshold::Real)
    if startswith(signal, "y_")
        isfinite(threshold) && 0 <= threshold <= 1 || throw(
            ArgumentError("threshold = $threshold for the CO2 fraction $signal must lie in [0, 1] (dimensionless)"),
        )
    elseif startswith(signal, "F_")
        isfinite(threshold) ||
            throw(ArgumentError("threshold = $(with_unit(threshold, "mol s⁻¹")) for the flow $signal must be finite"))
    else
        unit = startswith(signal, "P@") ? "Pa" : "K"
        isfinite(threshold) && threshold > 0 ||
            throw(ArgumentError("threshold = $(with_unit(threshold, unit)) for $signal must be positive and finite"))
    end
    return threshold
end

"""
    InputPiece{V <: Real}

One piece of the plant's inputs between two estimator calls, as the closed-loop
estimators receive them: the `step`, its step-local start `t_start` and end `t_end` (s),
the commanded `decision` over it (the plan in force) and the `feed` applied over it (the
measured feed, noise-free; parent plan Sec. 2.7). Read from a segment record, which holds
the same values. Closed-loop plan Sec. 2.2 (question 3 (a)).

    InputPiece(step::Symbol, t_start::Real, t_end::Real, decision::CycleDecision, feed::FeedInput) -> InputPiece

Promotes the times, decision and feed to one number type. `ArgumentError` for an unknown
step, and from `check_segment` (s) unless `t_end > t_start >= 0`, both finite.
"""
struct InputPiece{V <: Real}
    step::Symbol
    t_start::V
    t_end::V
    decision::CycleDecision{V}
    feed::FeedInput{V}
    function InputPiece{V}(
            step::Symbol, t_start::Real, t_end::Real, decision::CycleDecision, feed::FeedInput,
        ) where {V <: Real}
        step_index(step)
        check_segment(t_start, t_end)
        return new{V}(step, t_start, t_end, CycleDecision{V}(decision.t_ads, decision.P_I), FeedInput{V}(feed.y_feed, feed.v_feed))
    end
end

function InputPiece(step::Symbol, t_start::Real, t_end::Real, decision::CycleDecision, feed::FeedInput)
    V = promote_type(typeof(t_start), typeof(t_end), typeof(decision.t_ads), typeof(feed.y_feed))
    return InputPiece{V}(step, t_start, t_end, decision, feed)
end

"""
    input_piece(record::SegmentRecord) -> InputPiece

The input piece of the segment `record`: its step, times, decision and applied feed.
"""
input_piece(record::SegmentRecord{V}) where {V <: Real} =
    InputPiece{V}(record.step, record.t_start, record.t_end, record.decision, record.feed_input)

"""
    Observation{V <: Real, P <: CyclePosition, M <: MeasurementSeries, L <: Ledger, S <: Union{Nothing, PlantState}}

What a policy is shown at a decision point, the noise-free part of the formal statement's
I_k(τ): the `cycle` number; `point`, the decision point's number in the cycle (from 1);
the `position` the plant returned there (step `:ads`, elapsed τ in s); the plan
`in_force` there (rule 3); `earliest_stop`, τ plus `t_solve` (s), the earliest `t_ads` a
plan returned now can have (rule 2); `measurements`,
the noise-free series sampled since the previous decision point of the cycle (since the
start of the cycle at the first), one per step with samples, in step order; `inputs`,
the `InputPiece`s of the segments over the same span, in order; the
`ledger` of the cycle so far; and the plant `state` at τ if the run grants full state
access, otherwise `nothing`. Plan Secs. 2.2, 2.4.
"""
struct Observation{V <: Real, P <: CyclePosition, M <: MeasurementSeries, L <: Ledger, S <: Union{Nothing, PlantState}}
    cycle::Int
    point::Int
    position::P
    in_force::CycleDecision{V}
    earliest_stop::V
    measurements::Vector{M}
    inputs::Vector{InputPiece{V}}
    ledger::L
    state::S
end

"""
    initial_plan(policy::CyclePolicy, policy_state::Any, nominal::CycleDecision) -> CycleDecision
    initial_plan(policy::CyclePolicy, policy_state::Any, nominal::CycleDecision, bounds::DecisionBounds) -> CycleDecision

The plan of `policy` in force from the start of adsorption (rule 0), given the `nominal`
decision of the model's parameters and the run's decision `bounds` (s, Pa), which
`run_cycle` passes: `nominal` for `NominalPolicy` and `SingleDecision`, the fixed decision
for `PrecommittedPolicy`, and (`bounds.t_ads_max`, the nominal `P_I`) for
`BreakthroughRule`, so that only the rule or rule 4 ends the step. A policy whose initial
plan does not depend on the bounds defines the three-argument form, to which the
four-argument form falls back. Plan Sec. 2.4, rule 0.
"""
function initial_plan end

initial_plan(policy::CyclePolicy, policy_state::Any, nominal::CycleDecision, bounds::DecisionBounds) =
    initial_plan(policy, policy_state, nominal)
initial_plan(policy::NominalPolicy, policy_state::Any, nominal::CycleDecision) = nominal
initial_plan(policy::PrecommittedPolicy, policy_state::Any, nominal::CycleDecision) = policy.decision
initial_plan(policy::SingleDecision, policy_state::Any, nominal::CycleDecision) = nominal
initial_plan(policy::BreakthroughRule, policy_state::Any, nominal::CycleDecision, bounds::DecisionBounds) =
    CycleDecision(bounds.t_ads_max, nominal.P_I)

"""
    plan(policy::CyclePolicy, policy_state::Any, observation::Observation) -> Tuple{Union{Nothing, CycleDecision}, Any}

The plan `policy` returns at a decision point, from what it is shown there, and its new
state: no plan from `NominalPolicy` and `PrecommittedPolicy`; `SingleDecision` returns
its decision at the first decision point of a cycle and no plan later. These three keep
`policy_state` unchanged. `BreakthroughRule`: its own method. Plan Sec. 2.4, rule 2.
"""
function plan end

"""
    plan_delay(policy::CyclePolicy, policy_state::Any) -> Union{Nothing, Real}

The modelled delay d_k (s) of the plan `plan` has just returned, given the policy's state
after that call: the plan takes effect at τ + d_k (question 2 (d)). `nothing`, effect at
τ + t_solve (a′), for every policy but a `ClosedLoopPolicy` with a delay model. Closed-loop
plan Sec. 3, W37.
"""
plan_delay(policy::CyclePolicy, policy_state::Any) = nothing

plan(policy::NominalPolicy, policy_state::Any, observation::Observation) = (nothing, policy_state)
plan(policy::PrecommittedPolicy, policy_state::Any, observation::Observation) = (nothing, policy_state)

function plan(policy::SingleDecision, policy_state::Any, observation::Observation)
    return (observation.point == 1 ? policy.decision : nothing), policy_state
end

"""
    plan(policy::BreakthroughRule, policy_state::Union{Nothing, Integer}, observation::Observation) -> Tuple{Union{Nothing, CycleDecision}, Union{Nothing, Int}}

The rule at the decision point τ = `observation.position.elapsed` (s): if a sample of
the adsorption step since the previous decision point has the signal available and at or
above the threshold, the plan (τ + `latency`, the `P_I` in force) and the new state
`observation.cycle`; otherwise no plan. `policy_state` is `nothing` or the cycle whose
stop the rule has already returned, in which it returns no further plan. Samples of other
steps and unavailable samples are not read. `ArgumentError` naming both (s) if τ +
`latency` is before the observation's earliest stop τ + t_solve, since rule 2 would refuse
the plan; `ArgumentError` naming τ, the crossing sample's time and the sampling interval
(s) if the first sample at or above the threshold is before τ (a decision point not at a
sample time), since the stop τ + `latency` would then be later than that sample's time
plus `latency`. Plan Sec. 2.4; question 25 (a).
"""
function plan(policy::BreakthroughRule, policy_state::Union{Nothing, Integer}, observation::Observation)
    tau = observation.position.elapsed
    stop = tau + policy.latency
    stop >= observation.earliest_stop || throw(
        ArgumentError(
            "latency = $(with_unit(policy.latency, "s")) is shorter than t_solve = " *
                "$(with_unit(observation.earliest_stop - tau, "s")): the rule's plan tau + latency = " *
                "$(with_unit(stop, "s")) would be before the earliest stop $(with_unit(observation.earliest_stop, "s"))",
        ),
    )
    policy_state == observation.cycle && return nothing, policy_state
    i, threshold = policy.index, policy.threshold
    t_cross = nothing
    for series in observation.measurements
        series.step === :ads || continue
        k = findfirst(k -> series.available[i, k] && series.values[i, k] >= threshold, eachindex(series.t))
        k === nothing || (t_cross = series.t[k]; break)
    end
    t_cross === nothing && return nothing, policy_state
    t_cross < tau && throw(
        ArgumentError(
            "the first sample at or above the threshold is at $(with_unit(t_cross, "s")), before the decision point " *
                "tau = $(with_unit(tau, "s")): the stop tau + latency would be later than the crossing sample's time " *
                "plus the latency; the decision points must be at the sample times (DecisionTiming start = coarse = " *
                "fine = the sampling interval $(with_unit(policy.sampling_interval, "s")))",
        ),
    )
    return CycleDecision(stop, observation.in_force.P_I), observation.cycle
end

"""
    RecordedPoint{V <: Real, P <: CyclePosition, S <: PlantState, I <: NamedTuple, T <: NamedTuple}

A recorded point of a cycle: its `label` (`:cycle_start`, `:ads_start`, `:decision`,
`:recording`, `:ads_end`, `:bd_end` or `:cycle_end`), the `position` the plant returned,
the run time `t_run` (s), the plant `state` there (with device primaries), its
`bed_inventory` (`inventory`, mol) and its `mean_temperatures` (`temperatures`, K).
Several labels at one position are separate points.
"""
struct RecordedPoint{V <: Real, P <: CyclePosition, S <: PlantState, I <: NamedTuple, T <: NamedTuple}
    label::Symbol
    position::P
    t_run::V
    state::S
    inventory::I
    temperatures::T
end

"""
    CycleRecord{V <: Real, M <: MeasurementSeries}

The record of one cycle run by `run_cycle`: the `cycle` number; the run times `t_run` and
`t_run_end` (s) of its start and end; the `initial` plan (rule 0); the `plans`, one
`PlanRecord` per decision point held (time, plan, status, reason of a refusal); the
realised `decision` (the stop `t_ads`, s, and `P_I`, Pa) with `source` (0 for the initial
plan, else the index in `plans` of the plan that ended adsorption), `upper_bound` and
`merged` (whether rules 4 and 5 moved the stop); the `segments` in order, whose
`feed_input`s are the feed applied; their combined `ledger`; the recorded `points` in
order; the noise-free `measurements`, one series per step with samples, in step order;
and the CO2 and N2 balance `residual` (mol, `balance_residual` between the states at the
cycle's start and end) with its `bound` (mol, `balance_bound` at the model's nonlinear
tolerance, without the rounding term). Plan Secs. 2.2, 2.6.
"""
struct CycleRecord{V <: Real, M <: MeasurementSeries}
    cycle::Int
    t_run::V
    t_run_end::V
    initial::CycleDecision{V}
    plans::Vector{PlanRecord{V}}
    decision::CycleDecision{V}
    source::Int
    upper_bound::Bool
    merged::Bool
    segments::Vector{SegmentRecord{V}}
    ledger::Ledger{V}
    points::Vector{RecordedPoint}
    measurements::Vector{M}
    residual::NTuple{2, V}
    bound::V
end

"""
    Sample{V <: Real, S <: PlantState}

One measurement sample taken by the driver: the `step`, its step-local time `t` (s), the
plant `state` there and the `feed` applied over the segment it lies in.
"""
struct Sample{V <: Real, S <: PlantState}
    step::Symbol
    t::V
    state::S
    feed::FeedInput{V}
end

"""
    CycleRun{V <: Real, M <: CycleModel, X <: MeasurementSet, F <: FeedTrajectory}

The working state of `run_cycle` for one cycle, in the driver's number type `V`: the
`model`, measurement set `set`, feed `trajectory`, the run's `min_gap` (s, rule 5) and
`segment_hook`; the plant `state` and `position` last returned, the run times `t_step` (s)
of the start of the current step and `t_position` (s) of the position, the `ledger` so
far, and the `segments`, `points` and `samples` taken so far.
"""
mutable struct CycleRun{V <: Real, M <: CycleModel, X <: MeasurementSet, F <: FeedTrajectory}
    const model::M
    const set::X
    const trajectory::F
    const min_gap::V
    const segment_hook::Any
    state::PlantState
    position::CyclePosition
    t_step::V
    t_position::V
    ledger::Ledger{V}
    const segments::Vector{SegmentRecord{V}}
    const points::Vector{RecordedPoint}
    const samples::Vector{Sample{V}}
end

"""
    check_sampling(set::MeasurementSet, numerics::CycleNumerics) -> MeasurementSet

`set`, or an `ArgumentError` naming the interval and `max_dt` in s unless the sampling
interval is a multiple of `max_dt` and a point of the step grid of layout P3, so that
every multiple of it in a step is a report-step end (plan Sec. 2.7).
"""
function check_sampling(set::MeasurementSet, numerics::CycleNumerics)
    (; max_dt, first_dt, min_dt) = numerics
    interval = set.sampling_interval
    is_multiple(interval, max_dt) && on_step_grid(interval; max_dt, first_dt, min_dt) || throw(
        ArgumentError(
            "sampling_interval = $(with_unit(interval, "s")) is not a multiple of max_dt = $(with_unit(max_dt, "s")) " *
                "on the step grid; every sample time must be a report-step end",
        ),
    )
    return set
end

"""
    sample_times(t_start::Real, t_end::Real, interval::Real) -> Vector{<:Real}

The positive multiples `k * interval` of the sampling interval `interval` (s) in (`t_start`, `t_end`] (s).
"""
function sample_times(t_start::Real, t_end::Real, interval::Real)
    k = max(1, floor(Int, t_start / interval))
    while k * interval <= t_start
        k += 1
    end
    times = typeof(k * interval)[]
    while k * interval <= t_end
        push!(times, k * interval)
        k += 1
    end
    return times
end

"""
    segment_ends(t_start::Real, t_end::Real, t_end_run::Real, boundaries::AbstractVector{<:Tuple{Real, Real}}, min_gap::Real) -> Vector{<:Tuple{Real, Real}}

The ends of the segments from `t_start` to `t_end` (s, step-local), each a pair of its
step-local time and its run time (s), the last being `(t_end, t_end_run)`. The soft
`boundaries`, pairs in the same form, strictly between the two are taken in order of
their step-local time under rule 5: one less than `min_gap` (s) after the last end kept
(`t_start` first) or less than `min_gap` before `t_end` is merged onto the earlier end, so
it is not an end. `t_start` and `t_end` are kept whatever the spacing. Plan Sec. 2.4,
rule 5 (question 11).
"""
function segment_ends(
        t_start::Real, t_end::Real, t_end_run::Real, boundaries::AbstractVector{<:Tuple{Real, Real}}, min_gap::Real,
    )
    T = promote_type(typeof(t_start), typeof(t_end), typeof(t_end_run), map(b -> promote_type(map(typeof, b)...), boundaries)...)
    inside = sort!(unique!(Tuple{T, T}[b for b in boundaries if t_start < first(b) < t_end]); by = first)
    kept = Tuple{T, T}[]
    last_kept = T(t_start)
    for b in inside
        first(b) - last_kept >= min_gap && t_end - first(b) >= min_gap || continue
        push!(kept, b)
        last_kept = first(b)
    end
    return push!(kept, (T(t_end), T(t_end_run)))
end

"""
    snap_to_grid(t::Real, numerics::CycleNumerics) -> Real

The point of the step grid of layout P3 (`step_grid` from 0 with the `numerics`, s,
step-local) at or before the step-local time `t` (s), 0 included: at most one report step
(`max_dt`) earlier than `t`, never later. Feed changes are applied from this point, so
that every feed segment starts on the grid and no segment's report steps break the
growth limit. D012.
"""
function snap_to_grid(t::Real, numerics::CycleNumerics)
    (; max_dt, first_dt, min_dt) = numerics
    grid = step_grid(zero(t), t + 2 * max_dt; max_dt, first_dt, min_dt)
    k = findlast(<=(t), grid)
    return k === nothing ? zero(eltype(grid)) : grid[k]
end

"""
    applied_feed(trajectory::FeedTrajectory, t_step::Real, t_limit::Real, t_end::Real, numerics::CycleNumerics) -> FeedInput

The feed applied over a segment of a step that starts at the run time `t_step` (s), the
segment ending at the step-local time `t_end` (s) inside a stretch that ends at the run
time `t_limit` (s): the value of the last hold start before `t_limit` that began in an
earlier step (run time before `t_step`) or whose grid point in this step
(`snap_to_grid` of its step-local time) is before `t_end`. A hold start that rule 5
merged into a segment therefore applies from the segment's start. `ArgumentError` from
`hold_index` if `t_step + t_end` (s) lies outside the trajectory. Plan Secs. 2.4 (rule 5),
2.5 (b); D012.
"""
function applied_feed(
        trajectory::FeedTrajectory, t_step::Real, t_limit::Real, t_end::Real, numerics::CycleNumerics,
    )
    hold_index(trajectory, t_step + t_end)
    k = findlast(h -> h < t_limit && (h < t_step || snap_to_grid(h - t_step, numerics) < t_end), trajectory.t)
    return FeedInput(trajectory.y_feed[k], trajectory.flow_factor[k] * trajectory.v_0)
end

"""
    record_point!(run::CycleRun, label::Symbol) -> CycleRun

`run` with a `RecordedPoint` labelled `label` at its current position and state appended.
"""
function record_point!(run::CycleRun, label::Symbol)
    (; model, state, position) = run
    push!(run.points, RecordedPoint(label, position, run.t_position, state, bed_inventory(model, state), mean_temperatures(state.bed)))
    return run
end

"""
    run_segments!(run::CycleRun{V}, t_target::Real, boundaries::AbstractVector{<:Real}, recording::AbstractVector{<:Real}, decision_at::Function) where {V <: Real} -> CycleRun

`run` advanced from its position to `t_target` (s, in the current step; the next step at
0 s if it is the step's end) in segments that end at the soft `boundaries` (s, step-local)
and at the grid points (`snap_to_grid`) of the hold starts of the feed trajectory in the
step before the run time of `t_target`, after rule 5 (`segment_ends` with the run's
`min_gap`). Each segment runs under `decision_at(t_start, t_end)` (step-local, s) and
`applied_feed`, which uses the same grid points, in one Mocca call (`advance_sampled`) that also
returns the states at the sample times inside it. Records each segment, its ledger and
samples; a point labelled `:recording` at each segment end before `t_target` that is one
of the times `recording` (s), and at a segment's start for a recording time inside the
segment (merged onto the start by rule 5); and calls the run's segment hook with the
position given and the position returned. Every position given to the plant is the one
it last returned.
"""
function run_segments!(
        run::CycleRun{V}, t_target::Real, boundaries::AbstractVector{<:Real}, recording::AbstractVector{<:Real},
        decision_at::Function,
    ) where {V <: Real}
    model, t_step = run.model, run.t_step
    t_start = run.position.elapsed
    t_target == t_start && return run
    t_target_run = t_step + V(t_target)
    soft = Tuple{V, V}[(V(b), t_step + V(b)) for b in boundaries]
    for h in run.trajectory.t
        t_step <= h < t_target_run || continue
        g = V(snap_to_grid(h - t_step, model.numerics))
        push!(soft, (g, t_step + g))
    end
    for (t_end, t_end_run) in segment_ends(t_start, V(t_target), t_target_run, soft, run.min_gap)
        given, step = run.position, run.position.step
        t_from = given.elapsed
        any(r -> t_from < r < t_end, recording) && !(t_from in recording) && record_point!(run, :recording)
        decision = convert_decision(V, decision_at(t_from, t_end))
        held = applied_feed(run.trajectory, t_step, t_target_run, t_end, model.numerics)
        feed = FeedInput{V}(held.y_feed, held.v_feed)
        times = V.(sample_times(t_from, t_end, run.set.sampling_interval))
        state, position, record, sampled = advance_sampled(model, run.state, given, t_end, decision, feed, times)
        run.segment_hook === nothing || run.segment_hook(given, position)
        record = record_as(V, record)
        push!(run.segments, record)
        run.ledger = combine(run.ledger, segment_ledger(model, record))
        append!(run.samples, [Sample(step, t, s, feed) for (t, s) in zip(times, sampled)])
        run.state, run.position, run.t_position = state, position, t_end_run
        if position.step === step
            t_end in recording && record_point!(run, :recording)
        else
            run.t_step = t_end_run
        end
    end
    return run
end

"""
    convert_decision(V::Type{<:Real}, decision::CycleDecision) -> CycleDecision

`decision` with both values in the number type `V`.
"""
convert_decision(V::Type{<:Real}, decision::CycleDecision) = CycleDecision{V}(decision.t_ads, decision.P_I)

"""
    series_of(set::MeasurementSet, samples::AbstractVector{<:Sample{V}}) where {V <: Real} -> Vector{<:MeasurementSeries}

`measurement_series` of `set` for each step that has samples in `samples`, in step order.
"""
function series_of(set::MeasurementSet, samples::AbstractVector{<:Sample{V}}) where {V <: Real}
    steps = [step for step in CYCLE_STEPS if any(s -> s.step === step, samples)]
    # No sample at all (decision points closer than the sampling interval, or an interval
    # longer than every step): an empty list of the samples' series type, not Any[].
    isempty(steps) && return MeasurementSeries{V}[]
    return map(steps) do step
        taken = filter(s -> s.step === step, samples)
        measurement_series(set, step, [s.t for s in taken], [s.state for s in taken], [s.feed for s in taken])
    end
end

"""
    observe(run::CycleRun, point::Integer, in_force::CycleDecision, earliest::Real, since::Integer, since_segment::Integer, state_access::Bool) -> Observation

The `Observation` at the run's current position, the decision point number `point`, with
the plan `in_force`, the earliest stop `earliest` (s), the series of the run's samples
from number `since` on, the input pieces of its segments from number `since_segment` on,
the ledger so far and, if `state_access`, the plant state.
"""
function observe(
        run::CycleRun{V}, point::Integer, in_force::CycleDecision{V}, earliest::Real, since::Integer,
        since_segment::Integer, state_access::Bool,
    ) where {V <: Real}
    measurements = series_of(run.set, run.samples[since:end])
    inputs = InputPiece{V}[input_piece(record) for record in run.segments[since_segment:end]]
    state = state_access ? run.state : nothing
    return Observation(run.position.cycle, Int(point), run.position, in_force, earliest, measurements, inputs, run.ledger, state)
end

"""
    run_cycle(model::CycleModel, state::PlantState, position::CyclePosition, policy::CyclePolicy, policy_state::Any; timing::DecisionTiming, feed::FeedTrajectory, t_run::Real, measurements::MeasurementSet, recording::AbstractVector{<:Real}, state_access::Bool, segment_hook::Any = nothing) -> Tuple{PlantState, CyclePosition, Any, CycleRecord}

One cycle of the plant from `state` at `position`, the start of a cycle (`:press` at
0 s), under the decision protocol of plan Sec. 2.4 with `timing`, the `policy` with its
`policy_state`, and the feed trajectory `feed`, whose clock reads `t_run` (s) at the
cycle's start:
- rule 0: the policy's `initial_plan` with the model's bounds (checked by
  `check_decision`) is in force from the start of adsorption, and the pressurisation runs
  under it;
- rules 1-3: at each decision time τ (s) of `next_decision_time` the plant is stopped, the
  policy is shown an `Observation` (with the plant state if `state_access`), and its plan
  is admitted or refused by `admit_plan`; every adsorption segment runs under the latest
  accepted plan whose effect time comes before the segment's end (the plan in force at
  its start, or one whose effect time rule 5 merged onto its start), the last one under
  the realised decision. The effect time is τ + t_solve, or τ + d_k under the modelled
  delay (d) when `plan_delay` gives the plan's delay d_k (s): the next decision point is
  then τ + d_k (`next_decision_time`). A d_k above `timing.t_solve`, the deadline, is an
  overrun (hold rule, amendment 2 of 2026-12-30): the plan's record has status `:overrun`
  and its d_k, it never takes effect, the plan in force stays, and the next decision point
  is τ + t_solve (closed-loop plan Sec. 3, W37; amendment 2, design 3);
- rules 3-5: adsorption ends at the decision of `resolve_stop`, and blowdown and
  evacuation run under it;
- segment boundaries: the decision times, the effect times (`effect_time`) of accepted plans,
  the adsorption-step times `recording` (s) the step reaches, and the hold starts of
  `feed` in every step, each moved back to the step-grid point at or before it
  (`snap_to_grid`, at most `max_dt` early). Under rule 5 a soft
  boundary (hold start, recording time, effect time) less than `timing.min_gap` after the
  end kept before it, or before the next decision time or step end, is merged onto the
  earlier end: a merged hold's feed and a merged plan apply from there, and a merged
  recording time is recorded there. Decision times and step ends are kept;
- measurements: `measurements` at every positive multiple of its sampling interval in each
  step, read at report-step ends of the segments' own Mocca calls.
Each segment is one Mocca call from the position the plant last returned;
`segment_hook`, if given, is called as `segment_hook(given, returned)` with the two
positions of every segment. Points are recorded at the cycle's start, the start of
adsorption, each decision time, each recording time reached (or the end it merged onto),
and the ends of adsorption,
blowdown and the cycle. The driver draws no random number and adds no noise. Returns the
state and position at the end of the cycle (the next cycle's start), the policy's last
state and the `CycleRecord`. `ArgumentError` for a `position` that is not a cycle's
start, from `check_timing` and `check_sampling` with the model's numerics, for a
recording time that is not positive and finite, from `check_decision` for the initial
plan, and for a stop that rule 5 merges onto the plant's current time or before it; the
errors of `advance_sampled`, `applied_feed` and `measurement_series`. Plan Secs. 2.3-2.7, 2.11; D011; D012.
"""
function run_cycle(
        model::CycleModel, state::PlantState, position::CyclePosition, policy::CyclePolicy, policy_state::Any;
        timing::DecisionTiming, feed::FeedTrajectory, t_run::Real, measurements::MeasurementSet,
        recording::AbstractVector{<:Real}, state_access::Bool, segment_hook::Any = nothing,
    )
    o, bounds = model.p.operating, model.bounds
    position.step === :press && iszero(position.elapsed) ||
        throw(ArgumentError("run_cycle starts at the start of a cycle (step press at 0 s), got $position"))
    (; max_dt, first_dt, min_dt) = model.numerics
    check_timing(timing; max_dt, first_dt, min_dt)
    check_sampling(measurements, model.numerics)
    for t in recording
        isfinite(t) && t > 0 || throw(ArgumentError("recording times must be positive and finite, got $(with_unit(t, "s"))"))
    end
    initial = check_decision(initial_plan(policy, policy_state, nominal_decision(model.p), bounds), o, bounds)
    V = record_type(model, initial, feed_at(feed, t_run), t_run, timing.t_solve, measurements.sampling_interval)
    initial = convert_decision(V, initial)
    times = V.(recording)
    empty_ledger = Ledger(zeros(V, 2, length(PLANT_DEVICES), length(CYCLE_STEPS)), zeros(V, 4), zeros(V, 4))
    run = CycleRun{V, typeof(model), typeof(measurements), typeof(feed)}(
        model, measurements, feed, V(timing.min_gap), segment_hook, state, position, V(t_run), V(t_run), empty_ledger,
        SegmentRecord{V}[], RecordedPoint[], Sample{V}[],
    )
    record_point!(run, :cycle_start)
    run_segments!(run, o.t_press, V[], V[], (t_start::Real, t_end::Real) -> initial)
    record_point!(run, :ads_start)

    records = PlanRecord{V}[]
    in_force = (t::Real) -> plan_in_force(timing, t, initial, records)
    # The plan of a segment ending at t: an effect time inside it was merged onto its start.
    in_force_before = function (t::Real)
        k = findlast(r -> r.status === :accepted && effect_time(timing, r) < t, records)
        return k === nothing ? initial : accepted_plan(records[k])
    end
    effect_times = () -> V[effect_time(timing, r) for r in records if r.status === :accepted]
    tau = next_decision_time(timing, nothing, initial, bounds)
    point, since, since_segment = 0, 1, 1
    while tau !== nothing
        run_segments!(run, tau, vcat(times, effect_times()), times, (t_start::Real, t_end::Real) -> in_force_before(t_end))
        record_point!(run, :decision)
        point += 1
        observation = observe(
            run, point, convert_decision(V, in_force(tau)), V(earliest_stop(timing, tau)), since, since_segment, state_access,
        )
        since = length(run.samples) + 1
        since_segment = length(run.segments) + 1
        proposal, policy_state = plan(policy, policy_state, observation)
        delay = plan_delay(policy, policy_state)
        if delay !== nothing && delay > timing.t_solve
            # The hold rule: the solve missed the deadline, so its plan is dropped.
            late = proposal === nothing ? nothing : convert_decision(V, proposal)
            status, reason = late === nothing ? (:none, "") :
                (:overrun, "d_k = $(with_unit(delay, "s")) is above the deadline t_solve = $(with_unit(timing.t_solve, "s"))")
            push!(records, PlanRecord{V}(tau, late, status, reason, delay))
            tau = next_decision_time(timing, tau, latest_accepted(initial, records), bounds; delay = timing.t_solve)
            continue
        end
        admitted = admit_plan(timing, tau, proposal, o, bounds; delay)
        push!(records, PlanRecord{V}(admitted.tau, admitted.plan, admitted.status, admitted.reason, admitted.delay))
        tau = next_decision_time(timing, tau, latest_accepted(initial, records), bounds; delay)
    end
    holds = V[snap_to_grid(h - run.t_step, model.numerics) for h in feed.t if run.t_step <= h < run.t_step + bounds.t_ads_max]
    stop = resolve_stop(timing, initial, records, bounds, vcat(zero(V), times, effect_times(), holds))
    decision = convert_decision(V, stop.decision)
    decision.t_ads > run.position.elapsed || throw(
        ArgumentError(
            "rule 5 merges the stop of adsorption onto $(with_unit(decision.t_ads, "s")), not after the plant's " *
                "time $(with_unit(run.position.elapsed, "s"))",
        ),
    )
    run_segments!(
        run, decision.t_ads, vcat(times, effect_times()), times,
        (t_start::Real, t_end::Real) -> t_end == decision.t_ads ? decision : in_force_before(t_end),
    )
    record_point!(run, :ads_end)
    run_segments!(run, o.t_bd, V[], V[], (t_start::Real, t_end::Real) -> decision)
    record_point!(run, :bd_end)
    run_segments!(run, o.t_evac, V[], V[], (t_start::Real, t_end::Real) -> decision)
    record_point!(run, :cycle_end)

    residual = balance_residual(run.ledger, first(run.points).inventory, last(run.points).inventory)
    bound = balance_bound(run.segments, model.numerics.nonlinear_tolerance)
    record = CycleRecord(
        position.cycle, V(t_run), run.t_step, initial, records, decision, stop.source, stop.upper_bound, stop.merged,
        run.segments, run.ledger, run.points, series_of(measurements, run.samples), (V(residual[1]), V(residual[2])),
        V(bound),
    )
    return run.state::PlantState{eltype(model.V_f)}, run.position::CyclePosition{V, V}, policy_state, record
end
