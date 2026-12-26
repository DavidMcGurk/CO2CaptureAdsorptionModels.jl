# Closed-loop harness, W25: the estimator interface of the closed-loop plan Sec. 2.2, the
# NoCorrection estimator and (PR B) the FullState estimator. SI units throughout; times
# are step-local.

"""
    Estimator

An estimator of the controller's state. An estimator `E` defines
`initial_estimator_state(estimator::E, state::PlantState, position::CyclePosition)` and
`estimate(estimator::E, estimator_state, input::EstimatorInput) -> (ControllerState, estimator_state)`.
Closed-loop plan Sec. 2.2.
"""
abstract type Estimator end

"""
    NoCorrection{M <: CycleModel} <: Estimator

The controller's own `model` run open loop through the measured inputs, with no
measurement update: it reads no plant state, ledger or measurement. Closed-loop plan
Sec. 2.2 (question 4 (a)).
"""
struct NoCorrection{M <: CycleModel} <: Estimator
    model::M
end

"""
    FullState{M <: CycleModel} <: Estimator

The plant state through the mapping: at each call the controller state is
`restrict_state` of the plant state onto the cells of the controller `model`, with its
column and `R_M`, without device primaries, and its head is the plant's ledger. It keeps
no memory, and is the only estimator given the plant state and ledger. Closed-loop plan
Sec. 2.2; plan Sec. 2.8.
"""
struct FullState{M <: CycleModel} <: Estimator
    model::M
end

"""
    EstimatorInput{V <: Real, P <: CyclePosition, M <: MeasurementSeries, S <: Union{Nothing, PlantState}, L <: Union{Nothing, Ledger}}

What an estimator receives at a call: the plant's `position` at the call; the input
`pieces` since its previous call, in order; the noise-free `measurements` over the same
span, one series per step with samples; and the plant `state` and `ledger` at the call,
`nothing` for every estimator but `FullState`. Closed-loop plan Sec. 2.2 (question 3 (a)).
"""
struct EstimatorInput{V <: Real, P <: CyclePosition, M <: MeasurementSeries, S <: Union{Nothing, PlantState}, L <: Union{Nothing, Ledger}}
    position::P
    pieces::Vector{InputPiece{V}}
    measurements::Vector{M}
    state::S
    ledger::L
end

"""
    ControllerState{S <: PlantState, P <: CyclePosition, L <: Ledger}

The controller's state: the `state` on the controller grid (device primaries only where
the estimator's own model produced them), its `position`, and `head`, the ledger of the
cycle so far as the estimator knows it (mol, J, s). Closed-loop plan Sec. 2.2.
"""
struct ControllerState{S <: PlantState, P <: CyclePosition, L <: Ledger}
    state::S
    position::P
    head::L
end

"""
    input_span(input::EstimatorInput) -> Real

The plant time the call's input covers (s): the sum of `t_end - t_start` over
`input.pieces`, zero without pieces. The source of `span_s` in the closed-loop outputs.
Closed-loop plan Sec. 3, W35.
"""
function input_span(input::EstimatorInput{V}) where {V <: Real}
    return sum(piece -> piece.t_end - piece.t_start, input.pieces; init = zero(V))
end

"""
    estimator_input(observation::Observation, estimator::Estimator) -> EstimatorInput

The input of `estimator` at a decision point: the observation's position, input pieces
and measurements; no plant state or ledger (only `FullState` receives them). The only
place an `Observation` becomes an `EstimatorInput`. Closed-loop plan Sec. 2.2.
"""
function estimator_input(observation::Observation, estimator::Estimator)
    return EstimatorInput(observation.position, observation.inputs, observation.measurements, nothing, nothing)
end

"""
    estimator_input(observation::Observation, estimator::FullState) -> EstimatorInput

The input of `FullState` at a decision point: as for any estimator, plus the
observation's plant state (`nothing` without state access) and ledger. Closed-loop plan
Sec. 2.2.
"""
function estimator_input(observation::Observation, estimator::FullState)
    return EstimatorInput(observation.position, observation.inputs, observation.measurements, observation.state, observation.ledger)
end

"""
    cycle_end_input(record::CycleRecord, position::CyclePosition, estimator::Estimator) -> EstimatorInput

The input of `estimator` at the end of the cycle `record`, the plant having returned
`position` (the next cycle's start): the pieces of the segments after the cycle's last
decision point (all of them if it had none) and the samples after it (adsorption
samples later than its time, then blowdown and evacuation); no plant state or ledger.
Closed-loop plan Sec. 2.2, addition (ii).
"""
function cycle_end_input(record::CycleRecord, position::CyclePosition, estimator::Estimator)
    if isempty(record.plans)
        pieces = map(input_piece, record.segments)
        return EstimatorInput(position, pieces, record.measurements, nothing, nothing)
    end
    tau = last(record.plans).tau
    after = s -> s.step in (:bd, :evac) || (s.step === :ads && s.t_start >= tau)
    pieces = map(input_piece, filter(after, record.segments))
    measurements = eltype(record.measurements)[]
    for series in record.measurements
        series.step === :press && continue
        keep = series.step === :ads ? findall(>(tau), series.t) : collect(eachindex(series.t))
        isempty(keep) && continue
        push!(
            measurements,
            MeasurementSeries(series.step, series.t[keep], series.values[:, keep], series.available[:, keep]),
        )
    end
    return EstimatorInput(position, pieces, measurements, nothing, nothing)
end

"""
    cycle_end_input(record::CycleRecord, position::CyclePosition, estimator::FullState) -> EstimatorInput

The cycle-end input of `FullState`: as for any estimator, plus the plant state at the
cycle's end (its `:cycle_end` point) and the cycle's ledger. Closed-loop plan Sec. 2.2,
addition (ii).
"""
function cycle_end_input(record::CycleRecord, position::CyclePosition, estimator::FullState)
    input = invoke(cycle_end_input, Tuple{CycleRecord, CyclePosition, Estimator}, record, position, estimator)
    k = findlast(q -> q.label === :cycle_end, record.points)
    k === nothing && throw(ArgumentError("the record of cycle $(record.cycle) has no cycle_end point"))
    return EstimatorInput(input.position, input.pieces, input.measurements, record.points[k].state, record.ledger)
end

"""
    initial_estimator_state(estimator::NoCorrection, state::PlantState, position::CyclePosition) -> ControllerState

The state of `estimator` before its first call: `state` (on the controller grid) at
`position`, the start of a cycle, with an empty head. `ArgumentError` naming the
position for one that is not a cycle's start.
"""
function initial_estimator_state(estimator::NoCorrection, state::PlantState, position::CyclePosition)
    position.step === :press && iszero(position.elapsed) ||
        throw(ArgumentError("the estimator starts at the start of a cycle (step press at 0 s), got $position"))
    W = eltype(estimator.model.V_f)
    head = Ledger(zeros(W, 2, length(PLANT_DEVICES), length(CYCLE_STEPS)), zeros(W, length(CYCLE_STEPS)), zeros(W, length(CYCLE_STEPS)))
    return ControllerState(state, position, head)
end

"""
    initial_estimator_state(estimator::FullState, state::PlantState, position::CyclePosition) -> ControllerState

The state of `estimator` before its first call: `state` (on the controller grid) at
`position`, the start of a cycle, with an empty head, as for `NoCorrection`; the first
call replaces it. `ArgumentError` naming the position for one that is not a cycle's
start.
"""
function initial_estimator_state(estimator::FullState, state::PlantState, position::CyclePosition)
    return initial_estimator_state(NoCorrection(estimator.model), state, position)
end

"""
    estimate(estimator::FullState, estimator_state::Any, input::EstimatorInput) -> Tuple{ControllerState, ControllerState}

The controller state `ControllerState(restrict_state(estimator.model, input.state),
input.position, input.ledger)`, which is also the estimator's new state: the plant state
mapped onto the controller's cells, without device primaries, and the plant's ledger.
`estimator_state` is not read. `ArgumentError` for an input without a plant state or
ledger, and from `restrict_state`. Closed-loop plan Sec. 2.2.
Ref: [plant-interface derivation part 2, MAP-4 to MAP-6]
"""
function estimate(estimator::FullState, estimator_state::Any, input::EstimatorInput)
    input.state === nothing && throw(ArgumentError("FullState needs the plant state, and the input at $(input.position) has none"))
    input.ledger === nothing && throw(ArgumentError("FullState needs the plant ledger, and the input at $(input.position) has none"))
    controller = ControllerState(restrict_state(estimator.model, input.state), input.position, input.ledger)
    return controller, controller
end

"""
    controller_end(model::CycleModel, piece::InputPiece) -> Real

The step-local end (s) of the controller's segment for `piece`: the piece's end if it is
its step's end (`step_duration` under the piece's decision), otherwise the point of the
controller's step grid at or before it (`snap_to_grid`), as D012 moves feed changes.
"""
function controller_end(model::CycleModel, piece::InputPiece)
    D = step_duration(model.p.operating, piece.step, piece.decision)
    return piece.t_end == D ? piece.t_end : snap_to_grid(piece.t_end, model.numerics)
end

"""
    propagate(model::CycleModel, state::PlantState, position::CyclePosition, pieces::AbstractVector{<:InputPiece}; segment_hook::Any = nothing) -> Tuple{PlantState, CyclePosition, Vector{<:SegmentRecord}}

The state and position after advancing `model` from `state` at `position` through
`pieces`, one `advance_until` segment per piece under the piece's decision and measured
feed, each to `controller_end` of the piece, and the segment records in order. A piece
whose end falls at or before the current time is merged into the next, whose feed then
applies from there. Every segment starts through the refusing `set_state`, so a state
with a value outside Mocca's bounds is refused, not moved (a filter's sigma point goes
through `move_into_bounds` first). `segment_hook`, if given, is called with each segment
record. With no pieces, the inputs are returned unchanged with no records. `ArgumentError`,
before anything is simulated, if the first piece does not start at `position` (the step
and the controller-grid point of its start); the errors of `advance_until`. Closed-loop
plan Sec. 2.2; filter plan's shared segmentation helper.
"""
function propagate(
        model::CycleModel, state::PlantState, position::CyclePosition, pieces::AbstractVector{<:InputPiece};
        segment_hook::Any = nothing,
    )
    isempty(pieces) && return state, position, SegmentRecord{typeof(position.elapsed)}[]
    first_piece = first(pieces)
    # The records' number type, known from the arguments, as advance_to builds it.
    records = SegmentRecord{record_type(model, first_piece.decision, first_piece.feed, position.elapsed, first_piece.t_end)}[]
    start = iszero(first_piece.t_start) ? first_piece.t_start : snap_to_grid(first_piece.t_start, model.numerics)
    first_piece.step === position.step && start == position.elapsed || throw(
        ArgumentError(
            "the input's first piece starts at step $(first_piece.step), $(with_unit(first_piece.t_start, "s")); " *
                "the estimator is at step $(position.step), $(with_unit(position.elapsed, "s"))",
        ),
    )
    for piece in pieces
        t_end = controller_end(model, piece)
        t_end > position.elapsed || continue
        state, position, record = advance_until(model, state, position, t_end, piece.decision, piece.feed)
        segment_hook === nothing || segment_hook(record)
        push!(records, record)
    end
    return state, position, records
end

"""
    estimate(estimator::NoCorrection, estimator_state::ControllerState, input::EstimatorInput; segment_hook::Any = nothing) -> Tuple{ControllerState, ControllerState}

The controller state after advancing the estimator's model from `estimator_state`
through the input pieces by `propagate`. The head is the cycle's ledger folded segment by
segment from zero, restarted at each segment that starts a cycle (`:press` at zero).
`segment_hook`, if given, is called with each segment record. The new controller state is
also the estimator's new state. The errors of `propagate`. Closed-loop plan Sec. 2.2.
"""
function estimate(
        estimator::NoCorrection, estimator_state::ControllerState, input::EstimatorInput; segment_hook::Any = nothing,
    )
    model = estimator.model
    (; state, position, head) = estimator_state
    state, position, records = propagate(model, state, position, input.pieces; segment_hook)
    for record in records
        if record.step === :press && iszero(record.t_start)
            head = Ledger(zero(head.n), zero(head.E), zero(head.duration))
        end
        head = combine(head, segment_ledger(model, record))
    end
    controller = ControllerState(state, position, head)
    return controller, controller
end
