# Plant interface, W17: the prediction function of plan Sec. 2.9. The rest of a cycle (and
# optionally one more) from a state at a position in pressurisation or adsorption, split
# into segments as the cycle driver splits them (`driver.jl`). SI units throughout. Times
# are step-local unless called run time (the clock of the feed trajectory).

"""
    PredictedCycle{V <: Real, S <: PlantState, P <: CyclePosition, O <: NamedTuple, I <: NamedTuple, T <: NamedTuple, R <: Union{Nothing, Real}}

One predicted cycle: its `segments` from the prediction's start, in order; `tail`, their
ledger folded from zero; `ledger`, the head ledger with the same segments folded onto it
(the whole cycle's ledger); its `outcome` (`cycle_outcome` of `ledger`); the `state` and
`position` at its end (the next cycle's start); the `inventory` (`bed_inventory`, mol)
and `temperatures` (`mean_temperatures`, K) there; and `t_run_end`, the run time (s) at
its end under a feed trajectory, `nothing` under a constant `FeedInput`.
"""
struct PredictedCycle{
        V <: Real, S <: PlantState, P <: CyclePosition, O <: NamedTuple, I <: NamedTuple, T <: NamedTuple,
        R <: Union{Nothing, Real},
    }
    segments::Vector{SegmentRecord{V}}
    tail::Ledger{V}
    ledger::Ledger{V}
    outcome::O
    state::S
    position::P
    inventory::I
    temperatures::T
    t_run_end::R
end

"""
    CyclePrediction{C <: PredictedCycle}

The result of `predict_cycle`: the rest of the current `cycle`, and the `next` cycle if
two were asked for, else `nothing`. Its type does not depend on the number of cycles.
"""
struct CyclePrediction{C <: PredictedCycle}
    cycle::C
    next::Union{Nothing, C}
end

"""
    check_prediction(model::CycleModel, position::CyclePosition, decision::CycleDecision, feed::Union{FeedInput, FeedTrajectory}, cycles::Integer, next_decision::Union{Nothing, CycleDecision}, boundaries::AbstractVector{<:Real}, t_run::Union{Nothing, Real}, min_gap::Union{Nothing, Real}) -> Nothing

`nothing`, or the `ArgumentError` of the first invalid input of `predict_cycle`, naming
the value and its unit: a `position` outside pressurisation and adsorption; `cycles`
other than 1 or 2; `next_decision` missing with two cycles or given with one; the errors
of `check_decision` for `decision` and `next_decision`; a pressurisation time elapsed
(s) at or after `t_press`; a `decision.t_ads` (s) at or before the adsorption time
elapsed; `boundaries` (s) not strictly increasing inside (elapsed, t_ads) from
adsorption or (0, t_ads) from pressurisation; for a `FeedTrajectory`, `t_run` or
`min_gap` missing, `t_run` (s, the run time of the cycle's start) negative or not
finite, or `min_gap` (s) negative or not finite; for a `FeedInput`, `t_run` or
`min_gap` given. The forecast's coverage is checked by `predict_cycle`, in its number
type.
"""
function check_prediction(
        model::CycleModel, position::CyclePosition, decision::CycleDecision, feed::Union{FeedInput, FeedTrajectory},
        cycles::Integer, next_decision::Union{Nothing, CycleDecision}, boundaries::AbstractVector{<:Real},
        t_run::Union{Nothing, Real}, min_gap::Union{Nothing, Real},
    )
    o, bounds = model.p.operating, model.bounds
    position.step in (:press, :ads) ||
        throw(ArgumentError("predict_cycle starts in pressurisation or adsorption, got step $(position.step)"))
    cycles in (1, 2) || throw(ArgumentError("cycles must be 1 or 2, got $cycles"))
    cycles == 2 && next_decision === nothing && throw(ArgumentError("cycles = 2 needs next_decision, got nothing"))
    cycles == 1 && next_decision !== nothing && throw(ArgumentError("next_decision is given with cycles = 1"))
    check_decision(decision, o, bounds)
    next_decision === nothing || check_decision(next_decision, o, bounds)
    position.step === :press && position.elapsed >= o.t_press && throw(
        ArgumentError(
            "the pressurisation time elapsed = $(with_unit(position.elapsed, "s")) is not before " *
                "t_press = $(with_unit(o.t_press, "s")); a step's end is the next step at 0 s",
        ),
    )
    elapsed = position.step === :ads ? position.elapsed : zero(position.elapsed)
    position.step === :ads && decision.t_ads <= elapsed && throw(
        ArgumentError(
            "t_ads = $(with_unit(decision.t_ads, "s")) is not after the adsorption time elapsed = " *
                "$(with_unit(elapsed, "s"))",
        ),
    )
    window = "boundaries must increase strictly within ($(with_unit(elapsed, "s")), $(with_unit(decision.t_ads, "s"))), " *
        "got $boundaries s"
    all(b -> elapsed < b < decision.t_ads, boundaries) || throw(ArgumentError(window))
    all(k -> boundaries[k] > boundaries[k - 1], 2:length(boundaries)) || throw(ArgumentError(window))
    if feed isa FeedInput
        t_run === nothing || throw(ArgumentError("t_run is given with a FeedInput, got $(with_unit(t_run, "s"))"))
        min_gap === nothing || throw(ArgumentError("min_gap is given with a FeedInput, got $(with_unit(min_gap, "s"))"))
        return nothing
    end
    t_run === nothing && throw(ArgumentError("a FeedTrajectory needs t_run, the run time of the position, got nothing"))
    min_gap === nothing && throw(ArgumentError("a FeedTrajectory needs min_gap, got nothing"))
    isfinite(t_run) && t_run >= 0 || throw(
        ArgumentError("t_run = $(with_unit(t_run, "s")), the run time of the cycle's start, must be non-negative and finite"),
    )
    isfinite(min_gap) && min_gap >= 0 ||
        throw(ArgumentError("min_gap must be non-negative and finite, got $(with_unit(min_gap, "s"))"))
    return nothing
end

"""
    prediction_end(model::CycleModel, step::Symbol, t_step::V, decision::CycleDecision{V}, next_decision::Union{Nothing, CycleDecision{V}}) where {V <: Real} -> V

The run time (s) at the end of the prediction from a position in `step` whose step
starts at the run time `t_step` (s): the durations of the steps left under `decision`,
and of a cycle under `next_decision` if given, added to it one step at a time in `V`, as
`predict_rest` adds them.
"""
function prediction_end(
        model::CycleModel, step::Symbol, t_step::V, decision::CycleDecision{V},
        next_decision::Union{Nothing, CycleDecision{V}},
    ) where {V <: Real}
    o = model.p.operating
    t = step === :press ? t_step + V(o.t_press) : t_step
    t = t + decision.t_ads + V(o.t_bd) + V(o.t_evac)
    next_decision === nothing && return t
    return t + V(o.t_press) + next_decision.t_ads + V(o.t_bd) + V(o.t_evac)
end

"""
    predict_step(model::CycleModel, state::PlantState, position::CyclePosition{V}, t_step::V, t_target::V, boundaries::AbstractVector{V}, decision::CycleDecision{V}, trajectory::FeedTrajectory, min_gap::V, segments::AbstractVector{<:SegmentRecord{V}}) where {V <: Real} -> Tuple{PlantState, CyclePosition, V}

The plant advanced from `state` at `position` to `t_target` (s, the step's end) under
`decision`, in the step that starts at the run time `t_step` (s), split as the cycle
driver's `run_segments!` splits it: at the soft `boundaries` (s, step-local) and at the
step-grid points (`snap_to_grid`) of the hold starts of `trajectory` in the step before
the run time of `t_target`, merged by rule 5 (`segment_ends` with `min_gap`, s), each
segment under `applied_feed` in one `advance_until` call. Appends each segment's record,
in `V`, to `segments`. Returns the state and position at the step's end and the run time
(s) there. Plan Secs. 2.4 (rule 5), 2.5 (b), 2.9; D012.
"""
function predict_step(
        model::CycleModel, state::PlantState, position::CyclePosition{V}, t_step::V, t_target::V,
        boundaries::AbstractVector{V}, decision::CycleDecision{V}, trajectory::FeedTrajectory, min_gap::V,
        segments::AbstractVector{<:SegmentRecord{V}},
    ) where {V <: Real}
    W = eltype(model.V_f)
    t_target_run = t_step + t_target
    soft = Tuple{V, V}[(b, t_step + b) for b in boundaries]
    for h in trajectory.t
        t_step <= h < t_target_run || continue
        g = V(snap_to_grid(h - t_step, model.numerics))
        push!(soft, (g, t_step + g))
    end
    for (t_end, _) in segment_ends(position.elapsed, t_target, t_target_run, soft, min_gap)
        held = applied_feed(trajectory, t_step, t_target_run, t_end, model.numerics)
        state, position, record = advance_until(model, state, position, t_end, decision, FeedInput{V}(held.y_feed, held.v_feed))
        state = state::PlantState{W}
        position = position::CyclePosition{V, V}
        push!(segments, record_as(V, record))
    end
    return state::PlantState{W}, position::CyclePosition{V, V}, t_target_run
end

"""
    run_time_end(feed::Union{FeedInput, FeedTrajectory}, t::Real) -> Union{Nothing, Real}

The run time `t` (s) at the end of a predicted cycle under a `FeedTrajectory`; `nothing`
under a constant `FeedInput`, which has no clock.
"""
run_time_end(feed::FeedInput, t::Real) = nothing
run_time_end(feed::FeedTrajectory, t::Real) = t

"""
    predict_rest(model::CycleModel, state::PlantState, position::CyclePosition{V}, t_step::V, head::Ledger{V}, decision::CycleDecision{V}, boundaries::AbstractVector{V}, trajectory::FeedTrajectory, min_gap::V, feed::Union{FeedInput, FeedTrajectory}) where {V <: Real} -> PredictedCycle

The rest of the cycle from `state` at `position`, in pressurisation or adsorption, whose
step starts at the run time `t_step` (s): pressurisation to its end (if the position is
in it), adsorption to `decision.t_ads` with the soft `boundaries` (s, step-local), then
blowdown and evacuation, all under `decision` and `trajectory` (`predict_step`). The
segment ledgers are folded from zero (`tail`) and onto `head` (`ledger`), one segment at a
time in order, as the driver folds them. `t_run_end` is `run_time_end` of the caller's
`feed` at the run time (s) of the cycle's end.
"""
function predict_rest(
        model::CycleModel, state::PlantState, position::CyclePosition{V}, t_step::V, head::Ledger{V},
        decision::CycleDecision{V}, boundaries::AbstractVector{V}, trajectory::FeedTrajectory, min_gap::V,
        feed::Union{FeedInput, FeedTrajectory},
    ) where {V <: Real}
    o = model.p.operating
    segments = SegmentRecord{V}[]
    none = V[]
    if position.step === :press
        state, position, t_step = predict_step(model, state, position, t_step, V(o.t_press), none, decision, trajectory, min_gap, segments)
    end
    state, position, t_step = predict_step(model, state, position, t_step, decision.t_ads, boundaries, decision, trajectory, min_gap, segments)
    state, position, t_step = predict_step(model, state, position, t_step, V(o.t_bd), none, decision, trajectory, min_gap, segments)
    state, position, t_step = predict_step(model, state, position, t_step, V(o.t_evac), none, decision, trajectory, min_gap, segments)
    zero_ledger = Ledger(zeros(V, 2, length(PLANT_DEVICES), length(CYCLE_STEPS)), zeros(V, length(CYCLE_STEPS)), zeros(V, length(CYCLE_STEPS)))
    tail, ledger = zero_ledger, head
    for record in segments
        segment = segment_ledger(model, record)
        tail = combine(tail, segment)
        ledger = combine(ledger, segment)
    end
    return PredictedCycle(
        segments, tail, ledger, cycle_outcome(ledger, model.p), state, position, bed_inventory(model, state),
        mean_temperatures(state.bed), run_time_end(feed, t_step),
    )
end

"""
    predict_cycle(model::CycleModel, state::PlantState, position::CyclePosition, head::Ledger, decision::CycleDecision, feed::Union{FeedInput, FeedTrajectory}; cycles::Integer = 1, next_decision::Union{Nothing, CycleDecision} = nothing, boundaries::AbstractVector{<:Real} = Float64[], t_run::Union{Nothing, Real} = nothing, min_gap::Union{Nothing, Real} = nothing) -> CyclePrediction

The rest of the cycle from `state` at `position` (pressurisation or adsorption, carrying
no decision other than `decision`) under the candidate `decision`: pressurisation to its
end if the position is in it, adsorption to `decision.t_ads` (s), blowdown to `P_I` and
evacuation; with `cycles = 2`, one more cycle from the first one's end under
`next_decision`, with one segment per step and per forecast piece. `head` is the ledger
of the cycle before `position` (mol, J, s), folded under the predicted segments to give
the cycle's ledger and outcome (Pu, Re, beta, energies, productivity; `cycle_outcome`).

Segments are split as the cycle driver splits them, so that a prediction from the
plant's own state at a position it returned, with the decision it then executes, the
same feed and its segment boundaries, is the plant's cycle bit for bit:
- `boundaries`: the soft segment ends in adsorption (s, adsorption step-local), strictly
  increasing in (elapsed, t_ads) from adsorption or (0, t_ads) from pressurisation;
  default none, one segment per step;
- `feed`: a constant `FeedInput` (with no `t_run` or `min_gap`), or a piecewise-constant
  forecast as a `FeedTrajectory`, with `t_run`, the run time of the cycle's start (s), as
  `run_cycle` takes it, and the `min_gap` of rule 5 (s). The run time of each step's
  start is accumulated from it as the driver accumulates it (`t_run + t_press` for
  adsorption). Hold starts are segment ends snapped back to the step grid (D012) and
  merged by rule 5 with the `boundaries`, and each segment runs under the driver's
  `applied_feed`.
Each segment is one `advance_until` call at a step-local end, so every step ends exactly
at its duration. The segment records carry `decision` (`next_decision` in the second
cycle) in every step, where the plant's carry the plan in force (the initial plan in
pressurisation and before a revision's effect time); neither pressurisation nor
adsorption reads the decision. The `boundaries` are soft: a decision time of the plant,
a hard end of its own stretch there, is reproduced unless a forecast hold starts at the
run time of that decision time and its step-local time rounds below it, where the plant
applies the hold from the decision time and the prediction from the grid point before.
Inputs are not mutated, and the model keeps no state between calls other than what
`advance_until` keeps. `ArgumentError`s of `check_prediction`, for a number type that
is not concrete, and for a forecast ending before the last predicted cycle, all before
anything is simulated; then the errors of `advance_until`. Plan Secs. 2.4, 2.5 (b), 2.6,
2.9; D012.
"""
function predict_cycle(
        model::CycleModel, state::PlantState, position::CyclePosition, head::Ledger, decision::CycleDecision,
        feed::Union{FeedInput, FeedTrajectory}; cycles::Integer = 1, next_decision::Union{Nothing, CycleDecision} = nothing,
        boundaries::AbstractVector{<:Real} = Float64[], t_run::Union{Nothing, Real} = nothing,
        min_gap::Union{Nothing, Real} = nothing,
    )
    check_prediction(model, position, decision, feed, cycles, next_decision, boundaries, t_run, min_gap)
    trajectory = feed isa FeedInput ? constant_feed(feed) : feed
    # A constant feed has one hold, from run time 0: any start time and no merging (rule 5
    # with min_gap 0 keeps every boundary, all strictly inside the step) give its segments.
    t_start = feed isa FeedInput ? zero(position.elapsed) : t_run
    gap = feed isa FeedInput ? zero(position.elapsed) : min_gap
    V = promote_type(
        record_type(model, decision, feed_at(trajectory, t_start), position.elapsed, t_start, gap),
        eltype(head.n), eltype(boundaries), next_decision === nothing ? Bool : typeof(next_decision.t_ads),
    )
    isconcretetype(V) || throw(
        ArgumentError("the number type of the prediction must be concrete, got $V from the inputs' types"),
    )
    o = model.p.operating
    t_step = position.step === :press ? V(t_start) : V(t_start) + V(o.t_press)
    candidate = convert_decision(V, decision)
    next = next_decision === nothing ? nothing : convert_decision(V, next_decision)
    t_end = prediction_end(model, position.step, t_step, candidate, next)
    trajectory.t_end >= t_end || throw(
        ArgumentError(
            "the feed forecast ends at t_end = $(with_unit(trajectory.t_end, "s")), before the end of the " *
                "prediction at $(with_unit(t_end, "s"))",
        ),
    )
    carried = position.decision === nothing ? nothing : convert_decision(V, position.decision)
    start = CyclePosition{V, V}(position.cycle, position.step, position.elapsed, carried)
    head_V = Ledger{V}(head.n, head.E, head.duration)
    first_cycle = predict_rest(model, state, start, t_step, head_V, candidate, V.(boundaries), trajectory, V(gap), feed)
    # `check_prediction` makes `next` nothing exactly when one cycle is asked for.
    next === nothing && return CyclePrediction{typeof(first_cycle)}(first_cycle, nothing)
    zero_head = Ledger(zero(head_V.n), zero(head_V.E), zero(head_V.duration))
    # Under a constant feed the run time is arbitrary; each cycle's start serves as 0 s.
    t_next = feed isa FeedInput ? zero(V) : V(first_cycle.t_run_end)
    second_cycle = predict_rest(
        model, first_cycle.state, first_cycle.position, t_next, zero_head, next, V[], trajectory, V(gap), feed,
    )
    return CyclePrediction{typeof(first_cycle)}(first_cycle, second_cycle)
end
