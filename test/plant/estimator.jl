# Tests CL4, CL5, CL7-CL9 and CL26 of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W25;
# PR B for CL4): the NoCorrection and FullState estimators, their inputs at decision
# points and cycle ends, against the driver's own runs. PI35 and PI36 of
# docs/plans/mpc-interface-and-training-data.md (W18, restated for pieces): propagate. On models of the shared fixture's type (N = 10 plant, N = 5
# controller in CL8). Every time, decision and feed value below is a test input, not a
# design value. Nothing is written.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: advance_until, snap_to_grid
using Test

@isdefined(driver_fixtures) || include("driver_helpers.jl")

if !@isdefined(EstimatingPolicy)
    """
        EstimatingPolicy{E <: Estimator}

    A test policy: the initial plan is the nominal one; at the `k`-th decision point of a
    cycle it builds the estimator's input from the observation (with its plant state and
    ledger replaced by NaN first if `poison`), calls `estimate`, logs the input and the
    controller state, and returns `plans[k]` if there is one. Its state is a NamedTuple
    `(; est, log, hook)`.
    """
    struct EstimatingPolicy{E <: Estimator} <: CyclePolicy
        estimator::E
        plans::Dict{Int, CycleDecision{Float64}}
        poison::Bool
    end
    const ESTIMATOR_RUNS = Ref{Union{Nothing, NamedTuple}}(nothing)
end

CO2CaptureAdsorptionModels.initial_plan(policy::EstimatingPolicy, policy_state::Any, nominal::CycleDecision) = nominal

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

"""
    plan(policy::EstimatingPolicy, policy_state::NamedTuple, observation::Observation) -> Tuple

Estimate from the observation, log `(; input, controller)` and return the scripted plan.
"""
function CO2CaptureAdsorptionModels.plan(policy::EstimatingPolicy, policy_state::NamedTuple, observation::Observation)
    seen = policy.poison ? poisoned(observation) : observation
    input = estimator_input(seen, policy.estimator)
    controller, est = estimate(policy.estimator, policy_state.est, input; segment_hook = policy_state.hook)
    push!(policy_state.log, (; input, controller))
    return get(policy.plans, observation.point, nothing), (; policy_state..., est)
end

"""
    closed_loop(plant::CycleModel, estimator::Estimator, state0::PlantState, controller0::PlantState; timing::DecisionTiming, plans::AbstractDict, feed::FeedTrajectory, poison::Bool, state_access::Bool, measurements::MeasurementSet) -> NamedTuple

Two cycles of `run_cycle` on `plant` from `state0` under `EstimatingPolicy`, with the
cycle-end call between and after them: `(; cycles, log, records)`, where `cycles` holds
each cycle's `(; record, state, position)`, `log` every `(; input, controller)` in call
order and `records` the estimator's own segment records in order.
"""
function closed_loop(
        plant::CycleModel, estimator::Estimator, state0::PlantState, controller0::PlantState;
        timing::DecisionTiming, plans::AbstractDict, feed::FeedTrajectory, poison::Bool, state_access::Bool,
        measurements::MeasurementSet,
    )
    log, records = Any[], SegmentRecord[]
    hook = (record::SegmentRecord) -> push!(records, record)
    policy = EstimatingPolicy(estimator, Dict{Int, CycleDecision{Float64}}(plans), poison)
    position = CyclePosition(1, :press, 0.0)
    policy_state = (; est = initial_estimator_state(estimator, controller0, position), log, hook)
    state, t_run, cycles = state0, 0.0, NamedTuple[]
    for _ in 1:2
        state, position, policy_state, record = run_cycle(
            plant, state, position, policy, policy_state; timing, feed, t_run, measurements, recording = Float64[], state_access,
        )
        input = cycle_end_input(record, position, estimator)
        controller, est = estimate(estimator, policy_state.est, input; segment_hook = hook)
        push!(log, (; input, controller))
        policy_state = (; policy_state..., est)
        push!(cycles, (; record, state, position))
        t_run = record.t_run_end
    end
    return (; cycles, log, records)
end

"""
    estimator_runs() -> NamedTuple

The shared closed-loop runs: `matched`, NoCorrection on a model equal to the plant's,
with `state_access = false`; `poisoned_run`, the same with `state_access = true` and the
plant state and ledger replaced by NaN before the estimator sees them. PI12's timing and
its revised plan at the second decision point. Built on the first call.
"""
function estimator_runs()
    if ESTIMATOR_RUNS[] === nothing
        (; model, state0, measurements, feed, timing, revised) = driver_fixtures()
        trajectory = constant_feed(feed)
        args = (; timing, plans = Dict(2 => revised), feed = trajectory, measurements)
        matched = closed_loop(model, NoCorrection(plant_model()), state0, state0; args..., poison = false, state_access = false)
        poisoned_run = closed_loop(model, NoCorrection(plant_model()), state0, state0; args..., poison = true, state_access = true)
        ESTIMATOR_RUNS[] = (; matched, poisoned_run)
    end
    return ESTIMATOR_RUNS[]
end

"""
    plant_points(cycles::AbstractVector) -> Vector{RecordedPoint}

The plant's recorded points at the estimator's calls, in call order: each cycle's
decision points, then its end.
"""
function plant_points(cycles::AbstractVector)
    return reduce(vcat, [filter(q -> q.label in (:decision, :cycle_end), c.record.points) for c in cycles])
end

@testset "CL7: NoCorrection, matched, at every decision point and cycle end of two cycles against the plant [closed-loop plan Sec. 2.2; determinism]" begin
    (; matched) = estimator_runs()
    (; model) = driver_fixtures()
    points = plant_points(matched.cycles)
    @test length(points) == length(matched.log) == 6
    for (k, (entry, point)) in enumerate(zip(matched.log, points))
        @testset "call $k ($(point.label) at $(point.position))" begin
            controller = entry.controller
            @test bitwise_equal(controller.state.bed, point.state.bed)
            @test controller.position == point.position
            record = matched.cycles[point.position.cycle - (point.label === :cycle_end ? 1 : 0)].record
            expected = if point.label === :cycle_end
                record.ledger
            else
                tau = point.position.elapsed
                cycle_ledger(model, filter(s -> s.step === :press || (s.step === :ads && s.t_end <= tau), record.segments))
            end
            @test identical(controller.head, expected)
        end
    end
end

@testset "CL5: NoCorrection reads no plant state or ledger: poisoned with state access against no access [closed-loop plan Sec. 2.2]" begin
    (; matched, poisoned_run) = estimator_runs()
    @test all(entry -> entry.input.state === nothing && entry.input.ledger === nothing, poisoned_run.log)
    @test length(poisoned_run.log) == length(matched.log)
    @test all(k -> identical(poisoned_run.log[k].controller, matched.log[k].controller), eachindex(matched.log))
    @test length(poisoned_run.records) == length(matched.records) &&
        all(k -> identical(poisoned_run.records[k], matched.records[k]), eachindex(matched.records))
end

@testset "CL9: over two cycles the estimator receives every sample once, in order, and pieces that tile each cycle [closed-loop plan Sec. 2.2]" begin
    (; matched) = estimator_runs()
    calls = 0
    for c in matched.cycles
        n = count(q -> q.label === :decision, c.record.points) + 1
        inputs = [entry.input for entry in matched.log[(calls + 1):(calls + n)]]
        calls += n
        samples = [(s.step, s.t[k], s.values[:, k]) for input in inputs for s in input.measurements for k in eachindex(s.t)]
        expected = [(s.step, s.t[k], s.values[:, k]) for s in c.record.measurements for k in eachindex(s.t)]
        @test length(samples) == length(expected) && all(k -> isequal(samples[k], expected[k]), eachindex(expected))
        pieces = reduce(vcat, [input.pieces for input in inputs])
        @test length(pieces) == length(c.record.segments) &&
            all(k -> identical(pieces[k], InputPiece(c.record.segments[k].step, c.record.segments[k].t_start, c.record.segments[k].t_end, c.record.segments[k].decision, c.record.segments[k].feed_input)), eachindex(pieces))
        @test last(inputs).position == c.position
    end
    @test calls == length(matched.log)
    # A cycle without a decision point (review of 2026-12-19): the cycle-end input holds every
    # segment of the cycle as a piece and every sample, pressurisation included.
    fixed = fixed_nominal_run()
    @test isempty(fixed.record.plans)
    input = cycle_end_input(fixed.record, fixed.position, NoCorrection(driver_inputs().model))
    @test length(input.pieces) == length(fixed.record.segments) &&
        all(k -> identical(input.pieces[k], InputPiece(fixed.record.segments[k].step, fixed.record.segments[k].t_start, fixed.record.segments[k].t_end, fixed.record.segments[k].decision, fixed.record.segments[k].feed_input)), eachindex(input.pieces))
    @test identical(input.measurements, fixed.record.measurements)
    @test input.position == fixed.position && input.state === nothing && input.ledger === nothing
end

@testset "CL8: NoCorrection and a prediction, unmatched (N = 10 plant on 1/8 s, N = 5 controller on 1 s), a hold off the controller grid [closed-loop plan Sec. 2.2; D012; D004]" begin
    (; p, d, measurements) = driver_inputs()
    o = p.operating
    numerics = (; min_dt = 2.0^-6, nonlinear_tolerance = 1.0e-6, simulator = :fresh, bounds = plant_bounds(p))
    plant = cycle_model(p; ncells = 10, max_dt = 0.125, first_dt = 0.05, numerics...)
    controller = cycle_model(p; ncells = 5, max_dt = 1.0, first_dt = 0.05, numerics...)
    # A hold 3.375 s into adsorption: on the plant's 1/8 s grid, between the controller's grid points 3 s and 4 s.
    trajectory = table_feed([0.0, o.t_press + 3.375], [0.15, 0.12], [1.0, 0.9]; v_0 = o.v_feed, t_end = 200.0)
    timing = single_decision_timing(; start = 8.0, t_solve = 2.0, min_gap = 2.0^-6)
    run = closed_loop(
        plant, NoCorrection(controller), initial_plant_state(plant), initial_plant_state(controller);
        timing, plans = Dict(1 => d), feed = trajectory, poison = false, state_access = false, measurements,
    )
    first_cycle = run.cycles[1].record
    @test [(s.step, s.t_start, s.t_end) for s in first_cycle.segments] ==
        [(:press, 0.0, o.t_press), (:ads, 0.0, 3.375), (:ads, 3.375, 8.0), (:ads, 8.0, 10.0), (:ads, 10.0, o.t_ads), (:bd, 0.0, o.t_bd), (:evac, 0.0, o.t_evac)]
    # The controller's segment ends: each the controller-grid point at or before the plant's, step ends exact.
    ends = [(r.cycle, r.step, r.t_start, r.t_end) for r in run.records]
    @test ends[1:7] == [(1, :press, 0.0, o.t_press), (1, :ads, 0.0, 3.0), (1, :ads, 3.0, 8.0), (1, :ads, 8.0, 10.0), (1, :ads, 10.0, o.t_ads), (1, :bd, 0.0, o.t_bd), (1, :evac, 0.0, o.t_evac)]
    @test all(r -> r.t_end == snap_to_grid(r.t_end, controller.numerics) || r.t_end == step_duration(o, r.step, r.decision), run.records)
    @test identical(run.records[3].feed_input, FeedInput(0.12, 0.9 * o.v_feed))
    # Each controller cycle closes its CO2 and N2 balance within the C1 bound.
    starts = [initial_plant_state(controller); [run.log[k].controller.state for k in eachindex(run.log) if run.log[k].controller.position.elapsed == 0 && run.log[k].controller.position.step === :press]]
    ends_of_cycles = [entry.controller for entry in run.log if entry.controller.position.step === :press && entry.controller.position.elapsed == 0]
    @test length(ends_of_cycles) == 2
    for c in 1:2
        cycle_records = filter(r -> r.cycle == c, run.records)
        residual = balance_residual(ends_of_cycles[c].head, bed_inventory(controller, starts[c]), bed_inventory(controller, ends_of_cycles[c].state))
        bound = balance_bound(cycle_records, controller.numerics.nonlinear_tolerance) + PLANT_B_FP
        @test all(r -> abs(r) <= bound, residual)
    end
    # A prediction from the controller state at the decision point runs on the controller grid.
    at_decision = run.log[1].controller
    @test at_decision.position == CyclePosition(1, :ads, 8.0)
    prediction = predict_cycle(controller, at_decision.state, at_decision.position, at_decision.head, d, FeedInput(0.12, 0.9 * o.v_feed))
    @test prediction isa CyclePrediction && prediction.cycle.position == CyclePosition(2, :press, 0.0)
end

@testset "CL26: NoCorrection refuses an input that does not start at its position, before simulating [closed-loop plan Sec. 2.2]" begin
    (; p, state0, revision) = driver_fixtures()
    rows = NamedTuple[]
    estimator = NoCorrection(plant_model(; post_ministep_hook = recording_hook(rows)))
    est = initial_estimator_state(estimator, state0, CyclePosition(1, :press, 0.0))
    # The observation at tau = 6 s: its pieces start at 2 s of adsorption.
    input = estimator_input(revision.policy_state[2], estimator)
    message = try
        estimate(estimator, est, input)
        ""
    catch exception
        exception isa ArgumentError || rethrow()
        exception.msg
    end
    @test occursin("the input's first piece starts at step ads, 2.0 s; the estimator is at step press, 0.0 s", message)
    @test isempty(rows)
end

@testset "CL4: FullState: the estimate is restrict_state of the input's plant state, its head the plant's ledger; an input without a state is refused; it starts from the given state [closed-loop plan Sec. 2.2; D2 MAP-6]" begin
    (; p, state0, revision) = driver_fixtures()
    (; max_dt, first_dt, min_dt, nonlinear_tolerance) = PLANT_NUMERICS
    controller = cycle_model(p; ncells = 5, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator = :fresh, bounds = plant_bounds(p))
    estimator = FullState(controller)
    start = restrict_state(controller, state0)
    position = CyclePosition(1, :press, 0.0)
    est = initial_estimator_state(estimator, start, position)
    @testset "initial_estimator_state returns the given start at a cycle's start, with an empty head" begin
        @test est.state === start && est.position == position
        @test all(iszero, est.head.n) && all(iszero, est.head.E) && all(iszero, est.head.duration)
        @test_throws ArgumentError initial_estimator_state(estimator, start, CyclePosition(1, :ads, 2.0))
    end
    @testset "at a decision point: the observation's state and ledger pass; the estimate maps the state" begin
        observation = revision.policy_state[2]
        @test observation.state !== nothing
        input = estimator_input(observation, estimator)
        @test input.state === observation.state && input.ledger === observation.ledger
        controller_state, new_est = estimate(estimator, est, input)
        @test new_est === controller_state
        @test bitwise_equal(controller_state.state, restrict_state(controller, observation.state))
        @test controller_state.state.devices === nothing
        @test controller_state.position == observation.position
        @test controller_state.head === observation.ledger
    end
    @testset "at a cycle's end: the cycle-end state and the cycle's ledger pass" begin
        (; record, position) = revision
        input = cycle_end_input(record, position, estimator)
        end_point = record.points[findlast(q -> q.label === :cycle_end, record.points)]
        @test input.state === end_point.state && input.ledger === record.ledger
        @test input.position == position
        controller_state, _ = estimate(estimator, est, input)
        @test bitwise_equal(controller_state.state, restrict_state(controller, end_point.state))
        @test controller_state.head === record.ledger
    end
    @testset "an input without a plant state is refused" begin
        input = estimator_input(revision.policy_state[2], NoCorrection(controller))
        @test_throws ArgumentError estimate(estimator, est, input)
    end
end

@testset "PI35: propagate over pieces is the per-piece advance_until calls, ends snapped as the controller's (D012), bit for bit; an input not at the position is refused before simulating [plan Sec. 2.10, W18; determinism; D012]" begin
    (; p, d, feed, states) = driver_inputs()
    o = p.operating
    fx = plant_fixtures()
    grid = cumsum(fx.steps[2].timesteps)
    start = PlantState(states[2].bed)
    @test start.devices === nothing
    at = CyclePosition(1, :ads, 0.0)
    held = FeedInput(0.12, 0.9 * o.v_feed)
    piece = (step::Symbol, t_start::Real, t_end::Real, f::FeedInput) -> InputPiece{Float64}(step, t_start, t_end, d, f)
    # The hand-written sequence: advance_until on a second model of the fixture, ends as written.
    function by_hand(ends::AbstractVector{<:Tuple})
        model = plant_model()
        state, position, records = start, at, SegmentRecord[]
        for (t_end, f) in ends
            state, position, record = advance_until(model, state, position, t_end, d, f)
            push!(records, record)
        end
        return state, position, records
    end
    function check(pieces::AbstractVector, ends::AbstractVector{<:Tuple})
        state, position, records = propagate(plant_model(), start, at, pieces)
        hand_state, hand_position, hand_records = by_hand(ends)
        @test identical(state, hand_state)
        @test position == hand_position
        @test length(records) == length(hand_records)
        @test all(k -> identical(records[k], hand_records[k]), eachindex(hand_records))
        return nothing
    end
    # 4.0 s and 6.0 s are points of the fixture's adsorption grid; 4.3 s is not.
    @test 4.0 in grid && 6.0 in grid && !(4.3 in grid)

    @testset "(a) one piece inside a step" begin
        check([piece(:ads, 0.0, 4.0, feed)], [(4.0, feed)])
        # Type-stable, records included (julia-code rules).
        @test (@inferred propagate(plant_model(), start, at, [piece(:ads, 0.0, 2.0, feed)]))[3] isa Vector{SegmentRecord{Float64}}
    end
    @testset "(b) a piece ending at its step's end, then a piece in the next step" begin
        check([piece(:ads, 0.0, o.t_ads, feed), piece(:bd, 0.0, 3.0, feed)], [(o.t_ads, feed), (3.0, feed)])
    end
    @testset "(c) a piece ending off the controller grid ends at the grid point before it" begin
        check([piece(:ads, 0.0, 4.3, feed)], [(4.0, feed)])
    end
    @testset "(d) a piece ending at or before the current time is merged into the next" begin
        check(
            [piece(:ads, 0.0, 4.0, feed), piece(:ads, 4.0, 4.3, feed), piece(:ads, 4.3, 6.0, held)],
            [(4.0, feed), (6.0, held)],
        )
    end
    @testset "(e) a first piece not at the position: refused, naming both, before any ministep" begin
        rows = NamedTuple[]
        model = plant_model(; post_ministep_hook = recording_hook(rows))
        for (bad, named) in (
                (piece(:ads, 2.0, 4.0, feed), "the input's first piece starts at step ads, 2.0 s; the estimator is at step ads, 0.0 s"),
                (piece(:bd, 0.0, 3.0, feed), "the input's first piece starts at step bd, 0.0 s; the estimator is at step ads, 0.0 s"),
            )
            message = try
                propagate(model, start, at, [bad])
                ""
            catch exception
                exception isa ArgumentError || rethrow()
                exception.msg
            end
            @test occursin(named, message)
        end
        @test isempty(rows)
        # Positive control: the hook records the ministeps of an accepted input.
        propagate(model, start, at, [piece(:ads, 0.0, 2.0, feed)])
        @test !isempty(rows)
    end
end

@testset "PI36: measure on the states propagate returns equals the driver's measurement series at the same run times [plan Sec. 2.10, W18; determinism]" begin
    (; p, d, feed, state0, measurements) = driver_inputs()
    o = p.operating
    start = PlantState(state0.bed)
    @test start.devices === nothing
    at = CyclePosition(1, :press, 0.0)
    # The driver over one cycle with recording points at 2, 4 and 6 s of adsorption, so that
    # its segments end where the pieces below end.
    recording = [2.0, 4.0, 6.0]
    _, _, _, record = run_cycle(
        plant_model(), start, at, NominalPolicy(), Any[];
        timing = no_decision_timing(; min_gap = 2.0^-6), feed = constant_feed(feed), t_run = 0.0, measurements,
        recording, state_access = true,
    )
    series = only(filter(s -> s.step === :ads, record.measurements))
    # The pressurisation piece's end is no sample time of the driver (every 2 s), so the
    # comparison is at the adsorption pieces' ends.
    @test !(o.t_press in only(filter(s -> s.step === :press, record.measurements)).t)
    pieces = [
        InputPiece{Float64}(:press, 0.0, o.t_press, d, feed);
        [InputPiece{Float64}(:ads, t - 2.0, t, d, feed) for t in recording]
    ]
    model = plant_model()
    state, position = start, at
    for (k, t) in enumerate(recording)
        # The first call also covers pressurisation.
        state, position, _ = propagate(model, state, position, k == 1 ? pieces[1:2] : pieces[(k + 1):(k + 1)])
        @test position == CyclePosition(1, :ads, t)
        column = only(findall(==(t), series.t))
        m = measure(measurements, state, :ads, feed)
        @test isequal(m.values, series.values[:, column])
        @test m.available == series.available[:, column]
    end
end
