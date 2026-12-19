# Closed-loop harness, W25: the estimator interface of the closed-loop plan Sec. 2.2 and the
# NoCorrection estimator. SI units throughout; times are step-local.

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
    estimator_input(observation::Observation, estimator::Estimator) -> EstimatorInput

The input of `estimator` at a decision point: the observation's position, input pieces
and measurements; no plant state or ledger (only `FullState` receives them). The only
place an `Observation` becomes an `EstimatorInput`. Closed-loop plan Sec. 2.2.
"""
function estimator_input(observation::Observation, estimator::Estimator)
    return EstimatorInput(observation.position, observation.inputs, observation.measurements, nothing, nothing)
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
    estimate(estimator::NoCorrection, estimator_state::ControllerState, input::EstimatorInput; segment_hook::Any = nothing) -> Tuple{ControllerState, ControllerState}

The controller state after advancing the estimator's model from `estimator_state`
through the input pieces, one `advance_until` segment per piece under the piece's
decision and measured feed, each to `controller_end` of the piece; a piece whose end
falls at or before the model's current time is merged into the next, whose feed then
applies from there. The head is the cycle's ledger folded segment by segment from zero,
restarted at each cycle's start. `segment_hook`, if given, is called with each segment
record. The new controller state is also the estimator's new state. `ArgumentError`,
before anything is simulated, if the first piece does not start at the estimator's
position (the step and the controller-grid point of its start); the errors of
`advance_until`. Closed-loop plan Sec. 2.2.
"""
function estimate(
        estimator::NoCorrection, estimator_state::ControllerState, input::EstimatorInput; segment_hook::Any = nothing,
    )
    model = estimator.model
    (; state, position, head) = estimator_state
    isempty(input.pieces) && return estimator_state, estimator_state
    first_piece = first(input.pieces)
    start = iszero(first_piece.t_start) ? first_piece.t_start : snap_to_grid(first_piece.t_start, model.numerics)
    first_piece.step === position.step && start == position.elapsed || throw(
        ArgumentError(
            "the input's first piece starts at step $(first_piece.step), $(with_unit(first_piece.t_start, "s")); " *
                "the estimator is at step $(position.step), $(with_unit(position.elapsed, "s"))",
        ),
    )
    for piece in input.pieces
        t_end = controller_end(model, piece)
        t_end > position.elapsed || continue
        if position.step === :press && iszero(position.elapsed)
            head = Ledger(zero(head.n), zero(head.E), zero(head.duration))
        end
        state, position, record = advance_until(model, state, position, t_end, piece.decision, piece.feed)
        segment_hook === nothing || segment_hook(record)
        head = combine(head, segment_ledger(model, record))
    end
    controller = ControllerState(state, position, head)
    return controller, controller
end
