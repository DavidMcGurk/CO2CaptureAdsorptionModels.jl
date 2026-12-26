# Tests CL3, CL10-CL15, CL23, CL33 and CL47 (h), (i) (W35; PR C) of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W26;
# CL33 from PR B's test list, the hard cap): the physics-only controller. CL10-CL13 and CL23 use synthetic candidate functions of
# (t_ads, P_I) with closed-form optima and no simulation; CL3, CL14 (with FullState in
# PR B) and CL15 run the
# controller inside the driver on the N = 10 fixture. Every number is a test input, not a
# design value. Nothing is written.
using CO2CaptureAdsorptionModels
using StableRNGs
using Test

@isdefined(driver_fixtures) || include("driver_helpers.jl")

if !@isdefined(PlantPassthrough)
    """
        PlantPassthrough <: Estimator

    A test-only estimator: the controller state is the plant's state, position and ledger
    as the observation carries them (state access on).
    """
    struct PlantPassthrough <: Estimator end
end

CO2CaptureAdsorptionModels.estimator_input(observation::Observation, estimator::PlantPassthrough) =
    EstimatorInput(observation.position, observation.inputs, observation.measurements, observation.state, observation.ledger)

CO2CaptureAdsorptionModels.initial_estimator_state(estimator::PlantPassthrough, state::PlantState, position::CyclePosition) =
    ControllerState(state, position, Ledger(zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS)), zeros(length(CYCLE_STEPS)), zeros(length(CYCLE_STEPS))))

function CO2CaptureAdsorptionModels.estimate(
        estimator::PlantPassthrough, estimator_state::Any, input::EstimatorInput; segment_hook::Any = nothing,
    )
    input.state === nothing && return estimator_state, estimator_state
    controller = ControllerState(input.state, input.position, input.ledger)
    return controller, controller
end

if !@isdefined(SleepingPassthrough)
    """
        SleepingPassthrough <: Estimator

    A test-only estimator for CL47 (h): `PlantPassthrough` whose `estimate` first waits
    `CL47_SLEEP_S` (0.2 s) on the monotonic clock; `estimator_input` does not wait.
    """
    struct SleepingPassthrough <: Estimator end
    const CL47_SLEEP_S = 0.2
end

CO2CaptureAdsorptionModels.estimator_input(observation::Observation, estimator::SleepingPassthrough) =
    CO2CaptureAdsorptionModels.estimator_input(observation, PlantPassthrough())

CO2CaptureAdsorptionModels.initial_estimator_state(estimator::SleepingPassthrough, state::PlantState, position::CyclePosition) =
    CO2CaptureAdsorptionModels.initial_estimator_state(PlantPassthrough(), state, position)

function CO2CaptureAdsorptionModels.estimate(
        estimator::SleepingPassthrough, estimator_state::Any, input::EstimatorInput; segment_hook::Any = nothing,
    )
    # A wait on time_ns, not sleep(): a libuv timer can fire up to a loop tick before the
    # requested time, and the test needs at least CL47_SLEEP_S.
    started = time_ns()
    while time_ns() - started < round(UInt64, CL47_SLEEP_S * 1.0e9)
        yield()
    end
    return CO2CaptureAdsorptionModels.estimate(PlantPassthrough(), estimator_state, input; segment_hook)
end

if !@isdefined(WaitingInputPassthrough)
    """
        WaitingInputPassthrough <: Estimator

    A test-only estimator for CL47 (i): `PlantPassthrough` whose `estimator_input` first
    waits `CL47_INPUT_WAIT_S` (0.05 s) on the monotonic clock; `estimate` does not wait.
    """
    struct WaitingInputPassthrough <: Estimator end
    const CL47_INPUT_WAIT_S = 0.05
end

function CO2CaptureAdsorptionModels.estimator_input(observation::Observation, estimator::WaitingInputPassthrough)
    # A wait on time_ns, as in SleepingPassthrough: the test needs at least CL47_INPUT_WAIT_S.
    started = time_ns()
    while time_ns() - started < round(UInt64, CL47_INPUT_WAIT_S * 1.0e9)
        yield()
    end
    return CO2CaptureAdsorptionModels.estimator_input(observation, PlantPassthrough())
end

CO2CaptureAdsorptionModels.initial_estimator_state(estimator::WaitingInputPassthrough, state::PlantState, position::CyclePosition) =
    CO2CaptureAdsorptionModels.initial_estimator_state(PlantPassthrough(), state, position)

CO2CaptureAdsorptionModels.estimate(
    estimator::WaitingInputPassthrough, estimator_state::Any, input::EstimatorInput; segment_hook::Any = nothing,
) = CO2CaptureAdsorptionModels.estimate(PlantPassthrough(), estimator_state, input; segment_hook)

"""
    bowl(d::CycleDecision; t_star::Real = 80.0, P_star::Real = 45000.0, purity::Function = d -> 0.95) -> NamedTuple

A synthetic candidate outcome: Re = 0.9 - ((t_ads - t_star)/40 s)^2 - ((P_I - P_star)/40 000 Pa)^2,
beta = 0, Pu = `purity(d)`.
"""
function bowl(d::CycleDecision; t_star::Real = 80.0, P_star::Real = 45000.0, purity::Function = (d::CycleDecision) -> 0.95)
    return (; Pu = purity(d), Re = 0.9 - ((d.t_ads - t_star) / 40)^2 - ((d.P_I - P_star) / 40000)^2, beta = 0.0)
end

"""
    controller_settings(; seed::Integer = 5, max_evaluations::Integer = 300, block_size::Integer = 4, min_mesh_size::Real = 1.0e-6) -> ControllerSettings

The test settings: Pu_min 0.9, omega 0.7, nominal (63 s, 53 kPa), scales 20 s and 20 kPa,
NOMAD's frame 0.5 and minimum mesh `min_mesh_size` (1e-6 by default) in the scaled variables.
"""
function controller_settings(; seed::Integer = 5, max_evaluations::Integer = 300, block_size::Integer = 4, min_mesh_size::Real = 1.0e-6)
    nomad = NomadSettings(;
        max_evaluations, initial_frame_size = [0.5, 0.5], min_mesh_size = [min_mesh_size, min_mesh_size],
        direction_type = "ORTHO N+1 QUAD", seed, block_size,
    )
    return ControllerSettings(; Pu_min = 0.9, omega = 0.7, t_ads_nominal = 63.0, P_I_nominal = 53000.0, t_ads_scale = 20.0, P_I_scale = 20000.0, nomad)
end

"""
    synthetic_search(outcome::Function; tau::Real = 20.0, workers::Integer = 1, settings::ControllerSettings = controller_settings(), slow::Bool = false) -> SearchResult

`search_decision` with a pool of `workers` model-free workers, the candidate function
`(model, d) -> outcome(d)` (with a short pseudo-random sleep per candidate if `slow`, so
that workers finish out of order), t_solve 2 s, the box t_ads in [43, 113] s, P_I in
[33, 73] kPa, and the nominal plan in force.
"""
function synthetic_search(
        outcome::Function; tau::Real = 20.0, workers::Integer = 1, settings::ControllerSettings = controller_settings(),
        slow::Bool = false,
    )
    o = driver_inputs().p.operating
    bounds = DecisionBounds(43.0, 113.0, 33000.0, 73000.0)
    evaluate = function (model::Any, d::CycleDecision)
        slow && sleep(1.0e-3 * rand(StableRNG(hash((d.t_ads, d.P_I)) % 1000), 1:5))
        return outcome(d)
    end
    pool = WorkerPool(() -> nothing, workers)
    try
        return search_decision(pool, settings, evaluate, tau, 2.0, CycleDecision(63.0, 53000.0), bounds, o)
    finally
        close(pool)
    end
end

"""
    inside(result::SearchResult, tau::Real) -> Bool

Whether every candidate of `result` lies in the box with t_ads >= max(43, tau + 2) s.
"""
inside(result::SearchResult, tau::Real) = all(r -> max(43.0, tau + 2.0) <= r.t_ads <= 113.0 && 33000.0 <= r.P_I <= 73000.0, result.rows)

"""
    closed_loop_cycle(policy::ClosedLoopPolicy, timing::DecisionTiming, feed::FeedTrajectory) -> NamedTuple

One cycle of the driver on the fixture's model from its initial state under `policy`,
with state access, from a fresh `initial_closed_loop_state`: `(; record, policy_state)`.
"""
function closed_loop_cycle(policy::ClosedLoopPolicy, timing::DecisionTiming, feed::FeedTrajectory)
    (; model, state0, measurements) = driver_inputs()
    position = CyclePosition(1, :press, 0.0)
    policy_state = initial_closed_loop_state(policy, state0, position)
    _, _, policy_state, record = run_cycle(
        model, state0, position, policy, policy_state; timing, feed, t_run = 0.0, measurements, recording = Float64[],
        state_access = true,
    )
    return (; record, policy_state)
end

@testset "CL10: search_decision on closed-form problems: optimum inside, purity cut, empty feasible set, optimum on the moving bound [closed-loop plan Sec. 2.3; closed form]" begin
    # Tolerances: outputs reach NOMAD rounded to 1e-6 (step 1b; CPP L586). On the bowl, 1e-6
    # of Re is a distance of 40·√1e-6 = 0.04 s in t_ads and 40 Pa in P_I; the minimum mesh
    # (1e-6 scaled, 2e-5 s and 0.02 Pa) is far below. Hence 0.05 s and 50 Pa.
    tol_t, tol_P = 0.05, 50.0
    @testset "(i) concave optimum inside the box" begin
        result = synthetic_search(bowl)
        @test !result.infeasible
        @test abs(result.decision.t_ads - 80) <= tol_t && abs(result.decision.P_I - 45000) <= tol_P
        @test inside(result, 20.0)
    end
    @testset "(ii) a purity limit cuts the box: Pu >= 0.9 only for t_ads >= 110 s" begin
        cut = (d::CycleDecision) -> bowl(d; purity = (d::CycleDecision) -> 0.8 + 0.002 * (d.t_ads - 60))
        result = synthetic_search(cut)
        @test !result.infeasible
        # NOMAD counts Pu_min - Pu below its 1e-6 transfer as feasible (step 1b), 5e-4 s of t_ads on this slope.
        @test result.decision.t_ads >= 110 - 5.0e-4 && result.decision.t_ads - 110 <= tol_t
        @test abs(result.decision.P_I - 45000) <= tol_P
        @test cut(result.decision).Pu >= 0.9 - 1.0e-6
        @test inside(result, 20.0)
    end
    @testset "(iii) no feasible candidate: infeasible mode at the purity maximiser (113 s, 33 kPa)" begin
        never = (d::CycleDecision) -> bowl(d; purity = (d::CycleDecision) -> 0.8 + 5.0e-4 * (d.t_ads - 60) - (d.P_I - 33000) / 1.0e7)
        result = synthetic_search(never)
        @test result.infeasible
        @test 113 - result.decision.t_ads <= tol_t && result.decision.P_I - 33000 <= tol_P
        @test inside(result, 20.0)
    end
    @testset "(iv) the optimum beyond the moving bound: t_ads = tau + t_solve = 90 s" begin
        result = synthetic_search(bowl; tau = 88.0)
        @test abs(result.decision.t_ads - 90) <= tol_t && abs(result.decision.P_I - 45000) <= tol_P
        @test inside(result, 88.0)
    end
    @testset "(v) no width left: tau + t_solve = t_ads_max gives no plan and no candidate" begin
        result = synthetic_search(bowl; tau = 111.0)
        @test result.decision === nothing && isempty(result.rows)
    end
    @testset "merit agrees with NOMAD's choice" begin
        result = synthetic_search(bowl)
        best = result.rows[result.merit_index]
        # Every copy of the chosen plan (NOMAD may evaluate it more than once) agrees and
        # equals the candidate function at it (decision (a) of 2026-12-19).
        copies = filter(r -> (r.t_ads, r.P_I) == (result.decision.t_ads, result.decision.P_I), result.rows)
        expected = bowl(result.decision)
        @test !isempty(copies) && all(r -> r.ok, copies)
        @test all(r -> (r.Pu, r.Re, r.beta, r.Re_omega) == (expected.Pu, expected.Re, expected.beta, expected.Re + 0.7 * expected.beta), copies)
        @test first(copies).Re_omega >= best.Re_omega - 1.0e-6
    end
end

@testset "CL33: under the hard cap search_decision evaluates exactly its budget, 9 with blocks of 4 on 3 workers, on CL10 (ii)'s problem [PR B, B4]" begin
    # CL10 (ii)'s bowl with its purity cut: a test input on which a block crosses the budget
    # (the precondition below checks it; the uncut bowl at this seed does not cross it).
    calls = Threads.Atomic{Int}(0)
    cut = (d::CycleDecision) -> bowl(d; purity = (d::CycleDecision) -> 0.8 + 0.002 * (d.t_ads - 60))
    counted = (d::CycleDecision) -> (Threads.atomic_add!(calls, 1); cut(d))
    result = synthetic_search(counted; workers = 3, settings = controller_settings(; max_evaluations = 9, block_size = 4, min_mesh_size = 1.0e-12))
    # Precondition: the tail of a block was refused, so the cap acted.
    @test result.refused >= 1
    @test length(result.rows) == 9
    @test calls[] == 9
    @test result.merit_index in 1:9
end

@testset "CL11: failed candidates are recorded and excluded; no plan when all fail; 3 workers [closed-loop plan Sec. 2.3]" begin
    failing = (d::CycleDecision) -> d.t_ads > 100 ? throw(IncompleteSegment(1, :ads, 20.0, 3, 10, 0.5, 2.0)) : bowl(d)
    result = synthetic_search(failing; workers = 3)
    @test any(r -> !r.ok && occursin("IncompleteSegment", r.reason), result.rows)
    @test result.decision !== nothing && result.decision.t_ads <= 100
    @test all(r -> r.ok || isnan(r.Re_omega), result.rows)
    none = synthetic_search((d::CycleDecision) -> throw(IncompleteSegment(1, :ads, 20.0, 3, 10, 0.5, 2.0)); workers = 3)
    @test none.decision === nothing
    @test !isempty(none.rows) && all(r -> !r.ok, none.rows)
    @test none.merit_index == 0
    # A refusal while simulating is a failed candidate; any other exception ends the call,
    # an ArgumentError about the inputs included (review of 2026-12-19).
    refused = synthetic_search((d::CycleDecision) -> d.t_ads > 100 ? throw(CandidateRefused("setter refused")) : bowl(d); workers = 3)
    @test any(r -> !r.ok && occursin("CandidateRefused", r.reason), refused.rows) && refused.decision !== nothing
    @test_throws "not a candidate failure" synthetic_search((d::CycleDecision) -> error("not a candidate failure"); workers = 3)
    @test_throws "inputs refused" synthetic_search((d::CycleDecision) -> throw(ArgumentError("inputs refused")); workers = 3)
end

@testset "CL12: the same decision and candidate rows with 1 and 3 workers finishing out of order [closed-loop plan Sec. 2.3; PI14 (c), (d)]" begin
    one = synthetic_search(bowl; workers = 1, slow = true, settings = controller_settings(; max_evaluations = 40))
    three = synthetic_search(bowl; workers = 3, slow = true, settings = controller_settings(; max_evaluations = 40))
    @test isequal(one.decision, three.decision)
    @test length(one.rows) == length(three.rows) &&
        all(k -> all(name -> isequal(getfield(one.rows[k], name), getfield(three.rows[k], name)), fieldnames(typeof(one.rows[k]))), eachindex(one.rows))
end

@testset "CL13: the worker pool owns distinct models, each bound to its own task [parent plan Sec. 2.1, item 11; PI15]" begin
    pool = WorkerPool(() -> plant_model(), 2)
    try
        @test pool.models[1] !== pool.models[2]
        @test pool.models[1].process !== pool.models[2].process
        # One candidate binds the model of the worker that takes it.
        run = search_decision(
            pool, controller_settings(; max_evaluations = 1, block_size = 1),
            (model::CycleModel, d::CycleDecision) -> (CO2CaptureAdsorptionModels.bind_task!(model); bowl(d)),
            20.0, 2.0, CycleDecision(63.0, 53000.0), DecisionBounds(43.0, 113.0, 33000.0, 73000.0), driver_inputs().p.operating,
        )
        bound = filter(m -> m.owner[] !== nothing, pool.models)
        @test length(bound) == 1
        @test_throws ConcurrencyViolationError CO2CaptureAdsorptionModels.check_task(only(bound))
    finally
        close(pool)
    end
end

@testset "CL3: check_causal inside ClosedLoopPolicy, with the closed-loop pre-check bypassed and fine < t_solve [closed-loop plan Sec. 2.1, question 1 (a)]" begin
    timing = DecisionTiming(; start = 2.0, coarse = 1.0, fine = 1.0, window = 3.0, t_solve = 2.0, min_gap = 2.0^-6)
    pool = WorkerPool(() -> nothing, 1)
    try
        synthetic = (model::Any, controller::ControllerState, feed::FeedInput, boundaries::AbstractVector, d::CycleDecision) -> bowl(d; t_star = 14.0, P_star = 20000.0)
        policy = ClosedLoopPolicy(PlantPassthrough(), pool, controller_settings(; max_evaluations = 8), timing, driver_inputs().model.bounds, driver_inputs().p.operating; candidate = synthetic)
        @test_throws "decision point tau = 3.0 s is before tau_prev + t_solve = 4.0 s of the decision at tau_prev = 2.0 s" closed_loop_cycle(policy, timing, constant_feed(driver_inputs().feed))
    finally
        close(pool)
    end
end

@testset "CL47 (h): one plan call times estimator_input as input_s and estimate as estimate_s, with an estimate that waits 0.2 s [closed-loop plan Sec. 4, CL47; Sec. 3, W35]" begin
    timing = single_decision_timing(; start = 8.0, t_solve = 2.0, min_gap = 2.0^-6)
    pool = WorkerPool(() -> nothing, 1)
    try
        synthetic = (model::Any, controller::ControllerState, feed::FeedInput, boundaries::AbstractVector, d::CycleDecision) -> bowl(d; t_star = 14.0, P_star = 30000.0)
        policy = ClosedLoopPolicy(
            SleepingPassthrough(), pool, controller_settings(; max_evaluations = 8), timing, driver_inputs().model.bounds,
            driver_inputs().p.operating; candidate = synthetic,
        )
        (; policy_state) = closed_loop_cycle(policy, timing, constant_feed(driver_inputs().feed))
        # The :single timing: exactly one plan call.
        entry = only(policy_state.timings)
        # Inequalities, no tolerance: the timer brackets estimate, which waits at least
        # CL47_SLEEP_S, and estimator_input, which does not wait.
        @test entry.estimate_s >= CL47_SLEEP_S
        @test entry.input_s < CL47_SLEEP_S
    finally
        close(pool)
    end
end

@testset "CL47 (i): one plan call times estimator_input as input_s, with an estimator_input that waits 0.05 s [closed-loop plan Sec. 4, CL47; Sec. 3, W35; answer of 2026-12-26]" begin
    timing = single_decision_timing(; start = 8.0, t_solve = 2.0, min_gap = 2.0^-6)
    pool = WorkerPool(() -> nothing, 1)
    try
        synthetic = (model::Any, controller::ControllerState, feed::FeedInput, boundaries::AbstractVector, d::CycleDecision) -> bowl(d; t_star = 14.0, P_star = 30000.0)
        policy = ClosedLoopPolicy(
            WaitingInputPassthrough(), pool, controller_settings(; max_evaluations = 8), timing, driver_inputs().model.bounds,
            driver_inputs().p.operating; candidate = synthetic,
        )
        (; policy_state) = closed_loop_cycle(policy, timing, constant_feed(driver_inputs().feed))
        # The :single timing: exactly one plan call. An inequality, no tolerance: the timer
        # brackets estimator_input, which waits at least CL47_INPUT_WAIT_S.
        entry = only(policy_state.timings)
        @test entry.input_s >= CL47_INPUT_WAIT_S
    finally
        close(pool)
    end
end

@testset "CL14: matched, the chosen candidate's prediction equals the realised cycle bitwise [closed-loop plan Sec. 2.3; determinism as PI30]" begin
    (; p, feed) = driver_inputs()
    timing = single_decision_timing(; start = 8.0, t_solve = 2.0, min_gap = 2.0^-6)
    pool = WorkerPool(() -> plant_model(), 1)
    try
        settings = ControllerSettings(;
            Pu_min = 0.9, omega = 0.7, t_ads_nominal = p.operating.t_ads, P_I_nominal = p.operating.P_I, t_ads_scale = 4.0, P_I_scale = 20000.0,
            nomad = NomadSettings(; max_evaluations = 12, initial_frame_size = [0.5, 0.5], min_mesh_size = [1.0e-3, 1.0e-3], direction_type = "ORTHO N+1 QUAD", seed = 3, block_size = 4),
        )
        policy = ClosedLoopPolicy(PlantPassthrough(), pool, settings, timing, driver_inputs().model.bounds, p.operating)
        (; record, policy_state) = closed_loop_cycle(policy, timing, constant_feed(feed))
        search = only(policy_state.searches)
        @test search.decision !== nothing
        @test (record.decision.t_ads, record.decision.P_I) == (search.decision.t_ads, search.decision.P_I)
        copies = filter(r -> (r.t_ads, r.P_I) == (search.decision.t_ads, search.decision.P_I), search.rows)
        realised = cycle_outcome(record.ledger, p)
        @test !isempty(copies) && all(r -> r.ok, copies)
        @test all(r -> (r.Pu, r.Re, r.beta) === (realised.Pu, realised.Re, realised.beta), copies)
        @test all(r -> r.Re_omega === realised.Re + 0.7 * realised.beta, copies)
    finally
        close(pool)
    end
end

@testset "CL14 (FullState): matched closed loop with FullState, the chosen candidate's prediction against the realised Pu, Re and beta reported [closed-loop plan Sec. 2.3; parent Sec. 2.1 item 9]" begin
    (; p, feed) = driver_inputs()
    timing = single_decision_timing(; start = 8.0, t_solve = 2.0, min_gap = 2.0^-6)
    pool = WorkerPool(() -> plant_model(), 1)
    try
        settings = ControllerSettings(;
            Pu_min = 0.9, omega = 0.7, t_ads_nominal = p.operating.t_ads, P_I_nominal = p.operating.P_I, t_ads_scale = 4.0, P_I_scale = 20000.0,
            nomad = NomadSettings(; max_evaluations = 12, initial_frame_size = [0.5, 0.5], min_mesh_size = [1.0e-3, 1.0e-3], direction_type = "ORTHO N+1 QUAD", seed = 3, block_size = 4),
        )
        policy = ClosedLoopPolicy(FullState(plant_model()), pool, settings, timing, driver_inputs().model.bounds, p.operating)
        (; record, policy_state) = closed_loop_cycle(policy, timing, constant_feed(feed))
        search = only(policy_state.searches)
        # Reported, no assertion on the difference (closed-loop plan Sec. 4, CL14).
        @test search.decision !== nothing
        chosen = first(filter(r -> r.ok && (r.t_ads, r.P_I) == (search.decision.t_ads, search.decision.P_I), search.rows))
        realised = cycle_outcome(record.ledger, p)
        @info "CL14 (FullState): chosen minus realised: Pu $(chosen.Pu - realised.Pu), Re $(chosen.Re - realised.Re), beta $(chosen.beta - realised.beta)"
    finally
        close(pool)
    end
end

@testset "ClosedLoopPolicy: the next cycle's initial plan is the committed plan; each decision has its own NOMAD seed [closed-loop plan Sec. 2.3; decision C of 2026-12-18]" begin
    (; p, feed) = driver_inputs()
    o = p.operating
    timing = single_decision_timing(; start = 8.0, t_solve = 2.0, min_gap = 2.0^-6)
    bounds = driver_inputs().model.bounds
    @testset "decision_seed: the first draw of StableRNG(10^9 seed + 10^3 cycle + point), in [0, 2^31 - 2]; neighbouring seeds share none" begin
        @test decision_seed(7, 3, 2) == rand(StableRNG(10^9 * 7 + 10^3 * 3 + 2), 0:(2^31 - 2))
        @test length(unique([decision_seed(7, 1, 1), decision_seed(7, 1, 2), decision_seed(7, 2, 1), decision_seed(8, 1, 1)])) == 4
    end
    @testset "end_cycle commits the plan that ended adsorption, else the initial plan" begin
        for (name, candidate, expect_plan) in (
                ("a plan accepted", (model::Any, c::ControllerState, f::FeedInput, b::AbstractVector, d::CycleDecision) -> bowl(d; t_star = 14.0, P_star = 30000.0), true),
                ("no plan (every candidate fails)", (model::Any, c::ControllerState, f::FeedInput, b::AbstractVector, d::CycleDecision) -> throw(IncompleteSegment(1, :ads, 8.0, 0, 1, 0.0, 1.0)), false),
            )
            @testset "$name" begin
                pool = WorkerPool(() -> nothing, 1)
                try
                    policy = ClosedLoopPolicy(PlantPassthrough(), pool, controller_settings(; max_evaluations = 8), timing, bounds, o; candidate, run_seed = 1)
                    (; record, policy_state) = closed_loop_cycle(policy, timing, constant_feed(feed))
                    @test (record.source > 0) == expect_plan
                    next = end_cycle(policy, policy_state, record, CyclePosition(2, :press, 0.0))
                    expected = expect_plan ? record.plans[record.source].plan : record.initial
                    @test next.committed == expected && isempty(next.returned)
                    @test CO2CaptureAdsorptionModels.initial_plan(policy, next, nominal_decision(p)) == expected
                finally
                    close(pool)
                end
            end
        end
    end
    @testset "the run seed reaches NOMAD: another run seed, another search; the same, the same" begin
        searches = map((1, 2, 1)) do seed
            pool = WorkerPool(() -> nothing, 1)
            try
                synthetic = (model::Any, c::ControllerState, f::FeedInput, b::AbstractVector, d::CycleDecision) -> bowl(d; t_star = 14.0, P_star = 30000.0)
                policy = ClosedLoopPolicy(PlantPassthrough(), pool, controller_settings(; max_evaluations = 12), timing, bounds, o; candidate = synthetic, run_seed = seed)
                only(closed_loop_cycle(policy, timing, constant_feed(feed)).policy_state.searches)
            finally
                close(pool)
            end
        end
        same_rows = (a::SearchResult, b::SearchResult) -> length(a.rows) == length(b.rows) &&
            all(k -> all(name -> isequal(getfield(a.rows[k], name), getfield(b.rows[k], name)), fieldnames(typeof(a.rows[k]))), eachindex(a.rows))
        @test same_rows(searches[1], searches[3])
        @test !same_rows(searches[1], searches[2])
    end
end

@testset "CL15: a feed change after tau + max_dt does not change the decision at tau; the feed used is the one measured at tau [closed-loop plan Sec. 2.3; causality as TD5]" begin
    (; p) = driver_inputs()
    o = p.operating
    timing = single_decision_timing(; start = 8.0, t_solve = 2.0, min_gap = 2.0^-6)
    # A hold 4 s into adsorption, in force at tau = 8 s; a second one 9.5 s in, after tau + max_dt.
    early = table_feed([0.0, o.t_press + 4.0], [0.15, 0.12], [1.0, 0.9]; v_0 = o.v_feed, t_end = 200.0)
    later = table_feed([0.0, o.t_press + 4.0, o.t_press + 9.5], [0.15, 0.12, 0.18], [1.0, 0.9, 1.1]; v_0 = o.v_feed, t_end = 200.0)
    searches = map((early, later)) do trajectory
        pool = WorkerPool(() -> plant_model(), 1)
        try
            settings = ControllerSettings(;
                Pu_min = 0.9, omega = 0.7, t_ads_nominal = o.t_ads, P_I_nominal = o.P_I, t_ads_scale = 4.0, P_I_scale = 20000.0,
                nomad = NomadSettings(; max_evaluations = 8, initial_frame_size = [0.5, 0.5], min_mesh_size = [1.0e-3, 1.0e-3], direction_type = "ORTHO N+1 QUAD", seed = 3, block_size = 4),
            )
            only(closed_loop_cycle(ClosedLoopPolicy(PlantPassthrough(), pool, settings, timing, driver_inputs().model.bounds, o), timing, trajectory).policy_state.searches)
        finally
            close(pool)
        end
    end
    @test searches[1].feed == FeedInput(0.12, 0.9 * o.v_feed)
    @test isequal(searches[1].decision, searches[2].decision)
    @test length(searches[1].rows) == length(searches[2].rows) &&
        all(k -> all(name -> isequal(getfield(searches[1].rows[k], name), getfield(searches[2].rows[k], name)), fieldnames(typeof(searches[1].rows[k]))), eachindex(searches[1].rows))
end

@testset "CL23: admissible_set and merit are type-stable and keep the input's number type [.claude/rules/julia-code.md]" begin
    o = driver_inputs().p.operating
    for T in (Float64, Float32, BigFloat)
        @testset "$T" begin
            oT = OperatingParameters(map(name -> T(getfield(o, name)), fieldnames(typeof(o)))...)
            bounds = DecisionBounds(T(43), T(113), T(33000), T(73000))
            box = @inferred admissible_set(T(20), T(2), bounds, oT)
            @test box.t_ads == (T(43), T(113)) && box.P_I == (T(33000), T(73000))
            @test box.t_ads isa NTuple{2, T} && box.P_I isa NTuple{2, T}
            # Decision bounds wider than [P_L, P_H] are cut to it (check_decision's intersection).
            @test admissible_set(T(20), T(2), DecisionBounds(T(43), T(113), T(5000), T(200000)), oT).P_I == (oT.P_L, oT.P_H)
            @test (@inferred admissible_set(T(60), T(2), bounds, oT)).t_ads == (T(62), T(113))
            rows = [CandidateRow{T}(1, T(60), T(40000), true, T(0.95), T(0.8), T(0.1), T(0.87), ""), CandidateRow{T}(1, T(70), T(40000), true, T(0.92), T(0.85), T(0.1), T(0.92), "")]
            @test (@inferred merit(rows, T(0.9))) == 2
            @test merit(rows, T(0.96)) == 1
            # A feasible row after an infeasible one replaces it; a failed row is never chosen.
            failed = CandidateRow{T}(1, T(65), T(40000), false, T(NaN), T(NaN), T(NaN), T(NaN), "IncompleteSegment")
            mixed = [failed, CandidateRow{T}(1, T(80), T(40000), true, T(0.85), T(0.95), T(0.0), T(0.95), ""), rows[2]]
            @test merit(mixed, T(0.9)) == 3
            @test merit([failed], T(0.9)) == 0
        end
    end
end

@testset "CL49 (policy): ClosedLoopPolicy refuses a delay model whose t_solve is not the timing's, naming both in s [closed-loop plan Sec. 3, W37; review of 2026-12-26]" begin
    timing = single_decision_timing(; start = 8.0, t_solve = 2.0, min_gap = 2.0^-6)
    model = (t_solve::Real) -> DelayModel(;
        form = :rounds, c_0 = 0.5, c_N = 0.0, workers = 1, max_dt_plant = 0.125, max_dt_controller = 1.0, t_solve_launch = 2.0, t_solve,
    )
    pool = WorkerPool(() -> nothing, 1)
    try
        build = (m::DelayModel) -> ClosedLoopPolicy(
            PlantPassthrough(), pool, controller_settings(; max_evaluations = 8), timing, driver_inputs().model.bounds,
            driver_inputs().p.operating; delay_model = m,
        )
        message = try
            build(model(5.0))
            ""
        catch exception
            exception isa ArgumentError || rethrow()
            exception.msg
        end
        @test occursin("5.0 s", message)
        @test occursin("2.0 s", message)
        @test occursin("t_solve", message)
        @test build(model(2.0)).delay_model.t_solve == 2.0
    finally
        close(pool)
    end
end
