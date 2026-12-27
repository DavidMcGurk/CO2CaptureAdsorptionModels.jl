# Plant interface, W3: the cycle model (one Mocca Process with fixed numerics and solver
# options), its task guard, and the advance of the plant over segments of cycle steps.
# SI units throughout; step order CYCLE_STEPS; device order PLANT_DEVICES.

"""
    CycleNumerics{V <: Real}

The numerical settings of a `CycleModel`: the number of cells `ncells`; the largest
report step `max_dt` (s, at most `MAX_REPORT_STEP`), the first report step of a step
`first_dt` (s) and the shortest first or last report step of a segment `min_dt` (s,
the short-step rule of `step_grid`); Mocca's relative nonlinear convergence criterion
`nonlinear_tolerance` (1); and the simulator mode `simulator`, `:fresh` (a new
simulator set-up in every call) or `:reused` (one built on the first advance).
"""
struct CycleNumerics{V <: Real}
    ncells::Int
    max_dt::V
    first_dt::V
    min_dt::V
    nonlinear_tolerance::V
    simulator::Symbol
end

"""
    MinistepClock{T <: Real}

The model's own `post_ministep_hook` (Jutul config option, called after every ministep,
accepted or not). Per call it holds the requested report steps `steps` (s), the
accepted ministep lengths `accepted` (s), the time `t_local` (s) into the current report
step, the number `completed` of report steps completed and, for each completed report
step, the number `ends` of accepted ministeps up to its end (so the state at the end of
report step k is Mocca's state after ministep `ends[k]`). `user` is the user's hook or
`nothing`.
"""
mutable struct MinistepClock{T <: Real}
    const user::Any
    const steps::Vector{T}
    const accepted::Vector{T}
    const ends::Vector{Int}
    t_local::T
    completed::Int
end

"""
    MinistepClock{T}(user::Any) -> MinistepClock{T}

A clock with no report steps around the user's hook `user` (`nothing` for none).
"""
MinistepClock{T}(user::Any) where {T <: Real} = MinistepClock{T}(user, T[], T[], Int[], zero(T), 0)

"""
    reset!(clock::MinistepClock, steps::AbstractVector{<:Real}) -> MinistepClock

`clock` set to the start of a call on the report steps `steps` (s).
"""
function reset!(clock::MinistepClock, steps::AbstractVector{<:Real})
    append!(empty!(clock.steps), steps)
    empty!(clock.accepted)
    empty!(clock.ends)
    clock.t_local = zero(clock.t_local)
    clock.completed = 0
    return clock
end

"""
    (clock::MinistepClock)(done::Bool, report::AbstractDict, sim::Any, dt::Real, forces::Any, max_iter::Integer, cfg::AbstractDict) -> Tuple{Bool, AbstractDict}

Calls the user's hook, if any, with the same arguments and takes the `(done, report)`
it returns. If the ministep is accepted, records its length `dt` (s) and advances the
report-step clock as Jutul does (Jutul src/simulator/simulator.jl:353-355): `t_local`
grows by `dt`, and once it reaches the current report step that step is completed, the
number of accepted ministeps is recorded in `ends` and `t_local` restarts at zero.
Returns `(done, report)` unchanged.
"""
function (clock::MinistepClock)(
        done::Bool, report::AbstractDict, sim::Any, dt::Real, forces::Any, max_iter::Integer, cfg::AbstractDict,
    )
    if clock.user !== nothing
        done, report = clock.user(done, report, sim, dt, forces, max_iter, cfg)
    end
    if done
        push!(clock.accepted, dt)
        clock.t_local += dt
        k = clock.completed + 1
        if k <= length(clock.steps) && clock.t_local >= clock.steps[k]
            clock.completed = k
            push!(clock.ends, length(clock.accepted))
            clock.t_local = zero(clock.t_local)
        end
    end
    return done, report
end

"""
    CycleModel{V <: Real, U <: Real, W <: Real, H <: MinistepClock}

The plant: the parameters `p`, the numerics `numerics` and decision bounds `bounds` (one
number type), its own `Mocca.Process` `process` built by `cycle_process`, Mocca's gas
constant `R_M` (J mol⁻¹ K⁻¹, D005) and the cell fluid and solid volumes `V_f`, `V_s`
(m³, the bed's `:FluidVolume` and `:SolidVolume`). Internal: the compiled stages, the
model's ministep hook (of type `H`, `MinistepClock{float(U)}`), the solver's info
level, the task the model is bound to and the reused simulator set-up. A model is used
by one task only.
"""
struct CycleModel{V <: Real, U <: Real, W <: Real, H <: MinistepClock}
    p::Haghpanah2013Parameters{V}
    numerics::CycleNumerics{U}
    bounds::DecisionBounds{U}
    process::Mocca.Process
    R_M::W
    V_f::Vector{W}
    V_s::Vector{W}
    stages::Vector{Mocca.Stage}
    hook::H
    info_level::Int
    owner::Base.RefValue{Union{Nothing, Task}}
    simulator::Base.RefValue{Any}
end

"""
    cycle_model(p::Haghpanah2013Parameters; ncells::Integer, max_dt::Real, first_dt::Real, min_dt::Real, nonlinear_tolerance::Real, simulator::Symbol, bounds::DecisionBounds, post_ministep_hook::Any = nothing, info_level::Integer = -1) -> CycleModel

A new model of the cycle of `p` on `ncells` cells: its own `cycle_process(p; ncells,
max_dt, first_dt)`, the report-step numerics `max_dt`, `first_dt`, `min_dt` (s),
Mocca's relative nonlinear tolerance `nonlinear_tolerance` (1), the simulator mode
`simulator` (`:fresh` or `:reused`), the decision `bounds`, the user's ministep hook
`post_ministep_hook` (`nothing` or a callable
`(done, report, sim, dt, forces, max_iter, cfg) -> (done, report)` that never turns a
rejected ministep into an accepted one) and Jutul's `info_level`. No simulator is built.
`ArgumentError` naming the key and value for `ncells < 1`, from `check_numerics`, from
`check_whole_step_growth` (naming `first_dt` and `max_dt`) for numerics whose whole-step
report-step list breaks the growth limit, for a `nonlinear_tolerance` not positive and
finite, and for another `simulator`. Plan Secs. 2.2, 2.3, 2.5, 11; D004; D005.
"""
function cycle_model(
        p::Haghpanah2013Parameters{V};
        ncells::Integer, max_dt::Real, first_dt::Real, min_dt::Real, nonlinear_tolerance::Real, simulator::Symbol,
        bounds::DecisionBounds, post_ministep_hook::Any = nothing, info_level::Integer = -1,
    ) where {V <: Real}
    ncells >= 1 || throw(ArgumentError("ncells must be at least 1, got $ncells"))
    check_whole_step_growth(max_dt, first_dt, min_dt)
    require_positive_finite(:nonlinear_tolerance, nonlinear_tolerance, "")
    simulator in (:fresh, :reused) ||
        throw(ArgumentError("simulator must be :fresh or :reused, got $(repr(simulator))"))
    U = promote_type(
        typeof(max_dt), typeof(first_dt), typeof(min_dt), typeof(nonlinear_tolerance), typeof(bounds.t_ads_min),
    )
    numerics = CycleNumerics{U}(ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator)
    bounds_U = DecisionBounds{U}(bounds.t_ads_min, bounds.t_ads_max, bounds.P_I_min, bounds.P_I_max)
    process = cycle_process(p; ncells, max_dt, first_dt)
    thermodynamics = process.flowsheet.gas.thermodynamics
    P_H, T_feed = p.operating.P_H, p.column.T_feed
    R_M = P_H / (T_feed * Mocca.molar_concentration(thermodynamics, P_H, T_feed))
    V_f, V_s = process.parameters[BED][:FluidVolume], process.parameters[BED][:SolidVolume]
    W = promote_type(typeof(R_M), eltype(V_f), eltype(V_s))
    hook = MinistepClock{float(U)}(post_ministep_hook)
    return CycleModel{V, U, W, typeof(hook)}(
        p, numerics, bounds_U, process, R_M, Vector{W}(V_f), Vector{W}(V_s), compiled_stages(process),
        hook, Int(info_level), Ref{Union{Nothing, Task}}(nothing), Ref{Any}(nothing),
    )
end

"""
    IncompleteSegment{V <: Real} <: Exception

A segment whose call to Mocca stopped short: the cycle `cycle`, step `step` and elapsed
time `elapsed` (s) at its start; the report steps `completed` of `requested`, counted by
the model's ministep hook; and the requested time `t_requested` (s, the sum of the
requested report steps) of which `t_simulated` (s, the sum of the completed ones) was
simulated.

    IncompleteSegment(cycle::Integer, step::Symbol, elapsed::Real, completed::Integer, requested::Integer, t_simulated::Real, t_requested::Real) -> IncompleteSegment

Promotes the three times to one number type; `ArgumentError` unless
`0 ≤ completed < requested`.
"""
struct IncompleteSegment{V <: Real} <: Exception
    cycle::Int
    step::Symbol
    elapsed::V
    completed::Int
    requested::Int
    t_simulated::V
    t_requested::V
    function IncompleteSegment{V}(
            cycle::Integer, step::Symbol, elapsed::Real, completed::Integer, requested::Integer, t_simulated::Real,
            t_requested::Real,
        ) where {V <: Real}
        0 <= completed < requested || throw(
            ArgumentError("an incomplete segment needs 0 ≤ completed < requested, got $completed of $requested"),
        )
        return new{V}(cycle, step, elapsed, completed, requested, t_simulated, t_requested)
    end
end

function IncompleteSegment(
        cycle::Integer, step::Symbol, elapsed::Real, completed::Integer, requested::Integer, t_simulated::Real,
        t_requested::Real,
    )
    V = promote_type(typeof(elapsed), typeof(t_simulated), typeof(t_requested))
    return IncompleteSegment{V}(cycle, step, elapsed, completed, requested, t_simulated, t_requested)
end

"""
    showerror(io::IO, e::IncompleteSegment) -> Nothing

Prints the step and cycle, the completed and requested report steps, and the simulated
and requested times in s.
"""
function Base.showerror(io::IO, e::IncompleteSegment)
    print(
        io, "IncompleteSegment: step $(e.step) of cycle $(e.cycle) from $(with_unit(e.elapsed, "s")) completed ",
        "$(e.completed) of $(e.requested) report steps, $(with_unit(e.t_simulated, "s")) of ",
        with_unit(e.t_requested, "s"),
    )
    return nothing
end

"""
    bind_task!(model::CycleModel) -> CycleModel

`model`, bound to the current task if it is bound to none; a `ConcurrencyViolationError`
if it is bound to another task. Plan Sec. 2.1, item 11.
"""
function bind_task!(model::CycleModel)
    check_task(model)
    model.owner[] === nothing && (model.owner[] = current_task())
    return model
end

"""
    check_task(model::CycleModel) -> CycleModel

`model`, or a `ConcurrencyViolationError` if it is bound to a task other than the
current one. Does not bind. Plan Sec. 2.1, item 11.
"""
function check_task(model::CycleModel)
    owner = model.owner[]
    owner === nothing || owner === current_task() ||
        throw(ConcurrencyViolationError("the CycleModel is bound to another task; use one model per task"))
    return model
end

"""
    get_state(model::CycleModel, mocca_state::AbstractDict) -> PlantState

The plant state, bed and devices, held by one Mocca flowsheet state of the model's
process (`read_plant_state`), in the number type of the model's Mocca-derived values
(`eltype(model.V_f)`). Reads only `mocca_state`. Plan Sec. 2.3.
"""
function get_state(model::CycleModel, mocca_state::AbstractDict)
    return read_plant_state(eltype(model.V_f), mocca_state, model.numerics.ncells)
end

"""
    set_state(model::CycleModel, state::PlantState) -> Dict{Symbol, Any}

Mocca's state of the model's flowsheet holding `state`, for use as `state0`
(`mocca_state`). Errors those of `mocca_state`, and a `ConcurrencyViolationError` if
the model is bound to another task. Plan Sec. 2.3; D006.
"""
function set_state(model::CycleModel, state::PlantState)
    check_task(model)
    return mocca_state(model.process, state, model.numerics.ncells)
end

"""
    initial_plant_state(model::CycleModel) -> PlantState

The initial state of the model's process, `Mocca.initial_state` (pure N2 at P_L, U5;
D006), with devices. A `ConcurrencyViolationError` if the model is bound to another
task.
"""
function initial_plant_state(model::CycleModel)
    check_task(model)
    return get_state(model, Mocca.initial_state(model.process))
end

"""
    segment_stage(model::CycleModel, position::CyclePosition, duration::Real, decision::CycleDecision, feed::FeedInput) -> Mocca.Stage

The Mocca stage of one segment of the step of `position`, `duration` (s) long, under
`decision` and with the applied `feed` (`build_segment_stage` on the stage Mocca
compiled for that step).
Ref: [haghpanah2013, Eqs. (57)-(59); U11 (a)]; D011; D012
"""
function segment_stage(
        model::CycleModel, position::CyclePosition, duration::Real, decision::CycleDecision, feed::FeedInput,
    )
    compiled = model.stages[step_index(position.step)]
    return build_segment_stage(model.p.operating, model.bounds, compiled, position, duration, decision, feed)
end

"""
    solver_options(model::CycleModel) -> NamedTuple

The one set of solver keywords both simulator modes pass: substates output, the info
level, the nonlinear tolerance (1) and the model's ministep hook. Every other option is
Jutul's or Mocca's default.
"""
function solver_options(model::CycleModel)
    return (;
        output_substates = true, info_level = model.info_level,
        nonlinear_tolerance = model.numerics.nonlinear_tolerance, post_ministep_hook = model.hook,
    )
end

"""
    process_simulator(model::CycleModel, state0::AbstractDict) -> Tuple

`Mocca.setup_process_simulator` of the model's process from the Mocca state `state0`
with `solver_options(model)`: the `(sim, cfg)` pair.
"""
function process_simulator(model::CycleModel, state0::AbstractDict)
    return Mocca.setup_process_simulator(model.process.model, state0, model.process.parameters; solver_options(model)...)
end

"""
    simulator_setup(model::CycleModel, state::PlantState) -> Tuple

The `(sim, cfg)` pair Mocca sets up for the model's process from `state` with
`solver_options(model)`, the configuration either simulator mode runs with. A
`ConcurrencyViolationError` if the model is bound to another task; does not bind.
"""
simulator_setup(model::CycleModel, state::PlantState) = process_simulator(model, set_state(model, state))

"""
    report_grid(model::CycleModel, position::CyclePosition, t_end::Real; restart_ramp::Bool = false) -> Vector{<:Real}

The report-step ends (s, step-local) of the segment from `position.elapsed` to `t_end`
with the model's numerics: the step's grid (`step_grid`), or with `restart_ramp` the ramp
restarted at the segment's start (`restarted_grid`; filter plan question 9 (c), D012).
"""
function report_grid(model::CycleModel, position::CyclePosition, t_end::Real; restart_ramp::Bool = false)
    (; max_dt, first_dt, min_dt) = model.numerics
    restart_ramp && return restarted_grid(position.elapsed, t_end; max_dt, first_dt, min_dt)
    return step_grid(position.elapsed, t_end; max_dt, first_dt, min_dt)
end

"""
    report_steps(model::CycleModel, position::CyclePosition, t_end::Real; restart_ramp::Bool = false) -> Vector{<:Real}

`segment_steps` (s) of the segment from `position.elapsed` to `t_end` (s, step-local)
with the model's numerics; with `restart_ramp`, the differences of
`[position.elapsed; report_grid(...; restart_ramp)]`, under the same growth limit
(`ArgumentError` naming both report steps).
"""
function report_steps(model::CycleModel, position::CyclePosition, t_end::Real; restart_ramp::Bool = false)
    if !restart_ramp
        (; max_dt, first_dt, min_dt) = model.numerics
        return segment_steps(position.elapsed, t_end; max_dt, first_dt, min_dt)
    end
    grid = report_grid(model, position, t_end; restart_ramp)
    steps = diff([convert(eltype(grid), position.elapsed); grid])
    k = growth_break(steps)
    k === nothing || throw(ArgumentError(growth_message(steps, k)))
    return steps
end

"""
    stage_force(model::CycleModel, position::CyclePosition, t_end::Real, decision::CycleDecision, feed::FeedInput) -> Any

Mocca's force object of the segment stage from `position.elapsed` to `t_end` (s): the
first force of `Mocca.setup_schedule` on that one stage, whose time origin is the
segment's start.
"""
function stage_force(model::CycleModel, position::CyclePosition, t_end::Real, decision::CycleDecision, feed::FeedInput)
    stage = segment_stage(model, position, t_end - position.elapsed, decision, feed)
    (; max_dt, first_dt) = model.numerics
    forces, _ = Mocca.setup_schedule(model.process.flowsheet, model.process.model, [stage]; max_dt, first_dt)
    return first(forces)
end

"""
    segment_forces(model::CycleModel, position::CyclePosition, t_end::Real, decision::CycleDecision, feed::FeedInput) -> Vector

The force object of every report step of the segment from `position.elapsed` to `t_end`
(s, step-local), as `simulate_segment` passes them. No simulation.
"""
function segment_forces(
        model::CycleModel, position::CyclePosition, t_end::Real, decision::CycleDecision, feed::FeedInput,
    )
    steps = report_steps(model, position, t_end)
    return fill(stage_force(model, position, t_end, decision, feed), length(steps))
end

"""
    check_segment_window(model::CycleModel, position::CyclePosition, t_end::Real, decision::CycleDecision) -> Real

The duration `D` (s) of the step of `position` under `decision`, or an `ArgumentError`
naming the step, `t_end` and `D` in s if `t_end > D` or the start `position.elapsed`
is not before `D` (a step's end is the next step at 0).
"""
function check_segment_window(model::CycleModel, position::CyclePosition, t_end::Real, decision::CycleDecision)
    D = step_duration(model.p.operating, position.step, decision)
    position.elapsed < D || throw(
        ArgumentError(
            "step $(position.step) starts at elapsed = $(with_unit(position.elapsed, "s")), not before its " *
                "duration D = $(with_unit(D, "s")); a step's end is the next step at 0 s",
        ),
    )
    t_end <= D || throw(
        ArgumentError(
            "step $(position.step) ends at D = $(with_unit(D, "s")), the segment at t_end = $(with_unit(t_end, "s"))",
        ),
    )
    return D
end

"""
    run_case(model::CycleModel, case::Mocca.MoccaCase, state0::AbstractDict) -> Tuple

Mocca's `(states, timesteps)` of `case` in the model's simulator mode: `:fresh` sets up
a simulator with `solver_options(model)` in the call; `:reused` builds one from the
Mocca state `state0` (the case's initial state) on the first call and passes it with its
configuration and no other keyword.
"""
function run_case(model::CycleModel, case::Mocca.MoccaCase, state0::AbstractDict)
    model.numerics.simulator === :fresh && return Mocca.simulate_process(case; solver_options(model)...)
    if model.simulator[] === nothing
        model.simulator[] = process_simulator(model, state0)
    end
    return run_reused(case, model.simulator[])
end

"""
    run_reused(case::Mocca.MoccaCase, setup::Tuple) -> Tuple

`Mocca.simulate_process` of `case` on the simulator and configuration `setup`.
"""
run_reused(case::Mocca.MoccaCase, setup::Tuple) = Mocca.simulate_process(case; simulator = setup[1], config = setup[2])

"""
    simulate_segment(model::CycleModel, state::PlantState, position::CyclePosition, t_end::Real, decision::CycleDecision, feed::FeedInput; restart_ramp::Bool = false) -> SimulatedSteps

One Mocca call on the segment from `position.elapsed` to `t_end` (s, step-local) of the
step of `position`, from `state`, under `decision` and with the applied `feed`: one
Mocca state per accepted ministep and the exact ministep lengths (s) the model's hook
recorded. Binds the model to the current task. Errors, in this order:
`ConcurrencyViolationError` if bound to another task; `ArgumentError` for a duration
`t_end - position.elapsed` not positive and finite (s), from `check_decision`, from
`check_cycle_decision` (a decision other than the one `position` carries), from
`check_segment_window`, from `segment_steps` (growth limit) and from `set_state`;
`IncompleteSegment` unless the hook counted every requested report step completed. A
state count different from the accepted ministeps is an internal `ErrorException`. The
report steps are `report_steps` with `restart_ramp` (the step's grid by default).
Plan Secs. 2.1, 2.3, 11 (finding (1)); filter plan question 9 (c).
"""
function simulate_segment(
        model::CycleModel, state::PlantState, position::CyclePosition, t_end::Real, decision::CycleDecision,
        feed::FeedInput; restart_ramp::Bool = false,
    )
    bind_task!(model)
    require_positive_finite(:duration, t_end - position.elapsed, "s")
    check_decision(decision, model.p.operating, model.bounds)
    check_cycle_decision(position, decision)
    check_segment_window(model, position, t_end, decision)
    steps = report_steps(model, position, t_end; restart_ramp)
    state0 = set_state(model, state)
    forces = fill(stage_force(model, position, t_end, decision, feed), length(steps))
    case = Mocca.MoccaCase(model.process.model, steps, forces; state0, parameters = model.process.parameters)
    clock = reset!(model.hook, steps)
    states, _ = run_case(model, case, state0)
    clock.completed == length(steps) || throw(
        IncompleteSegment(
            position.cycle, position.step, position.elapsed, clock.completed, length(steps),
            sum(steps[1:clock.completed]), sum(steps),
        ),
    )
    length(states) == length(clock.accepted) ||
        error("Mocca returned $(length(states)) states for $(length(clock.accepted)) accepted ministeps")
    return SimulatedSteps(states, copy(clock.accepted))
end

"""
    segment_record(model::CycleModel, position::CyclePosition, t_end::Real, steps::SimulationSteps, decision::CycleDecision, feed::FeedInput) -> SegmentRecord

The record of the segment from `position.elapsed` to `t_end` (s, step-local) simulated
as `steps` under `decision` and `feed`: the ministep lengths (s), the three device
records, the first-cell pressure `P_1` (Pa) and the bed's gas moles
`n_gas = Σ_j V_f,j P_j / (R_M T_j)` (mol; ideal gas with Mocca's gas constant, D005)
after each ministep.
"""
function segment_record(
        model::CycleModel, position::CyclePosition, t_end::Real, steps::SimulationSteps, decision::CycleDecision,
        feed::FeedInput,
    )
    devices = map(device -> device_record(steps, model.process, device), PLANT_DEVICES)
    beds = [state[BED] for state in steps.states]
    W = eltype(model.V_f)
    P_1 = W[first(bed[:Pressure]) for bed in beds]
    n_gas = W[sum(bed[:Pressure] .* model.V_f ./ (model.R_M .* bed[:Temperature])) for bed in beds]
    return SegmentRecord{record_type(model, decision, feed, position.elapsed, t_end)}(
        position.cycle, position.step, position.elapsed, t_end, decision, feed, collect(steps.timesteps), devices...,
        P_1, n_gas,
    )
end

"""
    record_type(model::CycleModel, decision::CycleDecision, feed::FeedInput, times::Real...) -> Type{<:Real}

The number type of the records `model` makes under `decision` and `feed` between the
step-local times `times` (s): the promotion of the model's parameter, numerics (as a
floating-point type) and Mocca-derived number types, those of `decision` and `feed`,
and the types of `times`. Known from the argument types alone, since Mocca's states are
untyped.
"""
function record_type(
        model::CycleModel{V, U, W}, decision::CycleDecision{D}, feed::FeedInput{F}, times::Real...,
    ) where {V <: Real, U <: Real, W <: Real, D <: Real, F <: Real}
    return promote_type(V, float(U), W, D, F, map(typeof, times)...)
end

"""
    next_position(position::CyclePosition, t_end::Real, D::Real, decision::CycleDecision{W}) -> CyclePosition{<:Real, W}

The position `t_end` (s) into the step of `position`, or the start of the next step
(after `:evac`, the pressurisation of the next cycle) if `t_end == D`, the step's
duration (s), after a segment run under `decision`. It carries `decision` after a
segment of `:bd` or `:evac`; after `:press` or `:ads`, `decision` if `position` carries
one (equal to it by `check_cycle_decision`) and none otherwise, so that re-planning can
revise the decision during adsorption; at the start of the next cycle, none.
"""
function next_position(position::CyclePosition, t_end::Real, D::Real, decision::CycleDecision{W}) where {W <: Real}
    carried = position.step in (:press, :ads) && position.decision === nothing ? nothing : decision
    t_end < D && return CyclePosition{typeof(t_end), W}(position.cycle, position.step, t_end, carried)
    k = step_index(position.step)
    k == length(CYCLE_STEPS) &&
        return CyclePosition{typeof(t_end), W}(position.cycle + 1, first(CYCLE_STEPS), zero(t_end), nothing)
    return CyclePosition{typeof(t_end), W}(position.cycle, CYCLE_STEPS[k + 1], zero(t_end), carried)
end

"""
    advance_sampled(model::CycleModel, state::PlantState, position::CyclePosition, t_end::Real, decision::CycleDecision, feed::FeedInput, samples::AbstractVector{<:Real}; restart_ramp::Bool = false) -> Tuple{PlantState, CyclePosition, SegmentRecord, Vector{<:PlantState}}

One segment from `position` to `t_end` (s, step-local): `simulate_segment`, then the
state after its last ministep, the next position (`next_position`, with the decision it
carries), the segment's record and the plant states at the step-local times `samples`
(s), each of which must be the end of one of the segment's report steps (`report_grid`
with `restart_ramp`, compared exactly). The sampled states are read from the ministep states Mocca returned
for the one call, at the ministep that completed the report step (the model's
ministep hook); nothing more is simulated. `ArgumentError` naming the time, the segment
and the step for a sample time that is not a report-step end of the segment; the errors
of `simulate_segment`; `restart_ramp` is passed to it (filter plan question 9 (c)).
"""
function advance_sampled(
        model::CycleModel, state::PlantState, position::CyclePosition, t_end::Real, decision::CycleDecision,
        feed::FeedInput, samples::AbstractVector{<:Real}; restart_ramp::Bool = false,
    )
    steps = simulate_segment(model, state, position, t_end, decision, feed; restart_ramp)
    ends = copy(model.hook.ends)
    grid = report_grid(model, position, t_end; restart_ramp)
    length(ends) == length(grid) && last(ends) == length(steps.states) ||
        error("the ministep hook recorded $(length(ends)) report-step ends for $(length(grid)) report steps")
    sampled = PlantState{eltype(model.V_f)}[]
    for t in samples
        k = findfirst(==(t), grid)
        k === nothing && throw(
            ArgumentError(
                "sample time $(with_unit(t, "s")) is not a report-step end of the segment from " *
                    "$(with_unit(position.elapsed, "s")) to $(with_unit(t_end, "s")) of step $(position.step)",
            ),
        )
        push!(sampled, get_state(model, steps.states[ends[k]]))
    end
    D = step_duration(model.p.operating, position.step, decision)
    record = segment_record(model, position, t_end, steps, decision, feed)
    return get_state(model, last(steps.states)), next_position(position, t_end, D, decision), record, sampled
end

"""
    advance_until(model::CycleModel, state::PlantState, position::CyclePosition, t_end::Real, decision::CycleDecision, feed::FeedInput; restart_ramp::Bool = false) -> Tuple{PlantState, CyclePosition, SegmentRecord}

One segment from `position` to `t_end` (s, step-local): `advance_sampled` with no sample
time and `restart_ramp`, without the empty list of sampled states.
"""
function advance_until(
        model::CycleModel, state::PlantState, position::CyclePosition, t_end::Real, decision::CycleDecision,
        feed::FeedInput; restart_ramp::Bool = false,
    )
    state, position, record, _ = advance_sampled(model, state, position, t_end, decision, feed, typeof(t_end)[]; restart_ramp)
    return state, position, record
end

"""
    advance(model::CycleModel, state::PlantState, position::CyclePosition, duration::Real, decision::CycleDecision, feed::FeedInput) -> Tuple{PlantState, CyclePosition, SegmentRecord}

One segment of `duration` (s) inside the step of `position`, from `state`, under
`decision` and with the applied `feed`, in one Mocca call: the state at its end with
device primaries, the position at its end (the next step at 0 s if it ends the step)
with the decision it carries (`next_position`), and its record. Inputs are not
mutated. Errors those of `simulate_segment` with `t_end = position.elapsed + duration`,
among them the `ArgumentError` of `check_cycle_decision`, naming both `t_ads` (s) and
both `P_I` (Pa), if `position` carries a decision other than `decision`; it is thrown
before anything is simulated. Plan Secs. 2.3, 2.11.
"""
function advance(
        model::CycleModel, state::PlantState, position::CyclePosition, duration::Real, decision::CycleDecision,
        feed::FeedInput,
    )
    bind_task!(model)
    require_positive_finite(:duration, duration, "s")
    return advance_until(model, state, position, position.elapsed + duration, decision, feed)
end

"""
    position_key(position::CyclePosition) -> Tuple

`(cycle, step index, elapsed)`, ordered as the positions are in time.
"""
position_key(position::CyclePosition) = (position.cycle, step_index(position.step), position.elapsed)

"""
    advance_to(model::CycleModel, state::PlantState, position::CyclePosition, target::CyclePosition, decision::CycleDecision, feed::FeedInput) -> Tuple{PlantState, CyclePosition, Vector{<:SegmentRecord}}

The plant advanced from `state` at `position` to `target` under one `decision` and
`feed`, one segment per step, each step run to its exact end: the state at `target`,
the position reached (`== target`, carrying the decision as `advance` does; `position`
itself if `position == target`), and the records in order (none if
`position == target`). Errors: `ConcurrencyViolationError` if the model is bound to
another task; the `ArgumentError` of `check_cycle_decision`, naming both `t_ads` (s)
and both `P_I` (Pa), if `position` carries a decision other than `decision`, thrown
before anything is simulated; `ArgumentError` naming both positions if `target`
precedes `position` or `target.elapsed` (s) is not before its step's duration; those of
`advance`. Nothing is returned if a segment does not complete. Plan Secs. 2.3, 2.11.
"""
function advance_to(
        model::CycleModel, state::PlantState, position::CyclePosition, target::CyclePosition,
        decision::CycleDecision, feed::FeedInput,
    )
    bind_task!(model)
    check_cycle_decision(position, decision)
    # Every time of the segments below has the type of one of these two, or of the step
    # durations, which come from the parameters and `decision`.
    V = record_type(model, decision, feed, position.elapsed, target.elapsed)
    position == target && return state, position, SegmentRecord{V}[]
    position_key(target) < position_key(position) &&
        throw(ArgumentError("target $target precedes the start $position"))
    D_target = step_duration(model.p.operating, target.step, decision)
    target.elapsed < D_target || throw(
        ArgumentError(
            "target $target is not before the end of its step at $(with_unit(D_target, "s")); " *
                "a step's end is the next step at 0 s (from $position)",
        ),
    )
    records = SegmentRecord{V}[]
    while position != target
        same_step = position.cycle == target.cycle && position.step === target.step
        t_end = same_step ? target.elapsed : step_duration(model.p.operating, position.step, decision)
        state, position, record = advance_until(model, state, position, t_end, decision, feed)
        push!(records, record_as(V, record))
    end
    return state, position, records
end
