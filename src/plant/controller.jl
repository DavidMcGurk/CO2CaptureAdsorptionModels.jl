# Closed-loop harness, W26: the physics-only controller of the closed-loop plan Sec. 2.3. At
# each decision point it searches the admissible set with NOMAD (W30), each candidate one
# prediction (W17) from the controller state, on a fixed pool of worker tasks that each own
# a controller model. SI units throughout; times are step-local.

"""
    ControllerSettings{V <: Real}

The controller's settings, all config values: the purity target `Pu_min` (1), the weight
`omega` (1) of the objective Re_omega = Re + omega beta, the nominal decision
`t_ads_nominal` (s) and `P_I_nominal` (Pa) and the scales `t_ads_scale` (s) and
`P_I_scale` (Pa) of the search variables a = (t_ads - t_ads_nominal)/t_ads_scale and
p = (P_I - P_I_nominal)/P_I_scale, and the `nomad` settings. Closed-loop plan Sec. 2.3.

    ControllerSettings(; Pu_min::Real, omega::Real, t_ads_nominal::Real, P_I_nominal::Real, t_ads_scale::Real, P_I_scale::Real, nomad::NomadSettings) -> ControllerSettings

`ArgumentError` naming the value for `Pu_min` outside (0, 1], a negative or non-finite
`omega`, and non-positive or non-finite nominal values or scales.
"""
struct ControllerSettings{V <: Real}
    Pu_min::V
    omega::V
    t_ads_nominal::V
    P_I_nominal::V
    t_ads_scale::V
    P_I_scale::V
    nomad::NomadSettings
end

function ControllerSettings(;
        Pu_min::Real, omega::Real, t_ads_nominal::Real, P_I_nominal::Real, t_ads_scale::Real, P_I_scale::Real,
        nomad::NomadSettings,
    )
    0 < Pu_min <= 1 || throw(ArgumentError("Pu_min must lie in (0, 1], got $Pu_min"))
    isfinite(omega) && omega >= 0 || throw(ArgumentError("omega must be non-negative and finite, got $omega"))
    require_positive_finite(:t_ads_nominal, t_ads_nominal, "s")
    require_positive_finite(:P_I_nominal, P_I_nominal, "Pa")
    require_positive_finite(:t_ads_scale, t_ads_scale, "s")
    require_positive_finite(:P_I_scale, P_I_scale, "Pa")
    V = promote_type(typeof.((Pu_min, omega, t_ads_nominal, P_I_nominal, t_ads_scale, P_I_scale))...)
    return ControllerSettings{V}(Pu_min, omega, t_ads_nominal, P_I_nominal, t_ads_scale, P_I_scale, nomad)
end

"""
    admissible_set(tau::Real, t_solve::Real, bounds::DecisionBounds, o::OperatingParameters) -> NamedTuple

The admissible set U(tau) as a box: `t_ads = (max(t_ads_min, tau + t_solve), t_ads_max)`
(s) and `P_I = (max(P_I_min, P_L), min(P_I_max, P_H))` (Pa), the intersection with
[P_L, P_H] being `check_decision`'s. The box is empty if a lower end exceeds its upper
end. Closed-loop plan Sec. 2.3.
"""
function admissible_set(tau::Real, t_solve::Real, bounds::DecisionBounds, o::OperatingParameters)
    t_ads = (max(bounds.t_ads_min, tau + t_solve), bounds.t_ads_max)
    P_I = (max(bounds.P_I_min, o.P_L), min(bounds.P_I_max, o.P_H))
    return (; t_ads, P_I)
end

"""
    CandidateRow{V <: Real}

One evaluated candidate, a row of `candidates.csv`: the NOMAD `block` it came in, its
`t_ads` (s) and `P_I` (Pa), whether its prediction succeeded (`ok`), the predicted `Pu`,
`Re`, `beta` and `Re_omega` (1; NaN if it failed) and the `reason` of a failure.
"""
struct CandidateRow{V <: Real}
    block::Int
    t_ads::V
    P_I::V
    ok::Bool
    Pu::V
    Re::V
    beta::V
    Re_omega::V
    reason::String
end

"""
    merit(rows::AbstractVector{<:CandidateRow}, Pu_min::Real) -> Int

The index of the best row, ranked as NOMAD's choice should be: among the successful rows
with `Pu >= Pu_min`, the highest `Re_omega`; if there is none, the highest `Pu`
(infeasible mode, question 7 (a)); 0 if no row succeeded. Closed-loop plan Sec. 2.3.
"""
function merit(rows::AbstractVector{<:CandidateRow}, Pu_min::Real)
    best, feasible_found = 0, false
    for (k, row) in enumerate(rows)
        row.ok || continue
        feasible = row.Pu >= Pu_min
        if best == 0 || (feasible && !feasible_found) ||
                (feasible == feasible_found && (feasible ? row.Re_omega > rows[best].Re_omega : row.Pu > rows[best].Pu))
            best, feasible_found = k, feasible_found || feasible
        end
    end
    return best
end

"""
    WorkerPool{M}

A fixed pool of long-lived worker tasks, each owning one model (`models`, built serially
when the pool is made), fed through the `jobs` channel. A model is used only by its
worker's task (parent plan Sec. 2.1, item 11). `close` the pool when done.

    WorkerPool(make_model::Function, n::Integer) -> WorkerPool

`n` workers, each with the model `make_model()` returns. `ArgumentError` for `n < 1`.
"""
struct WorkerPool{M}
    models::Vector{M}
    jobs::Channel{Any}
    tasks::Vector{Task}
end

function WorkerPool(make_model::Function, n::Integer)
    n >= 1 || throw(ArgumentError("a worker pool needs at least one worker, got $n"))
    models = [make_model() for _ in 1:n]
    jobs = Channel{Any}(Inf)
    tasks = [Threads.@spawn(worker_loop(model, jobs)) for model in models]
    return WorkerPool{eltype(models)}(models, jobs, tasks)
end

"""
    worker_loop(model::Any, jobs::Channel) -> Nothing

The body of a worker task: for each job `(f, index, results)` from `jobs`, puts
`(index, result)` on `results`, `result` being `f(model)` or the exception it threw.
"""
function worker_loop(model::Any, jobs::Channel)
    for (f, index, results) in jobs
        result = try
            # Jobs are closures made after the worker started, so they are called in the latest world.
            Base.invokelatest(f, model)
        catch exception
            CapturedException(exception, catch_backtrace())
        end
        put!(results, (index, result))
    end
    return nothing
end

"""
    close(pool::WorkerPool) -> Nothing

Closes the pool's job channel and waits for its workers to finish.
"""
function Base.close(pool::WorkerPool)
    close(pool.jobs)
    foreach(wait, pool.tasks)
    return nothing
end

"""
    run_jobs(pool::WorkerPool, f::Function, items::AbstractVector) -> Vector

`f(model, item)` for each of `items` on the pool's workers, the results in the order of
`items` whatever the order the workers finish in; a job's exception is returned as its
`CapturedException`.
"""
function run_jobs(pool::WorkerPool, f::Function, items::AbstractVector)
    results = Channel{Any}(length(items))
    for (index, item) in enumerate(items)
        put!(pool.jobs, ((model::Any) -> f(model, item), index, results))
    end
    out = Vector{Any}(undef, length(items))
    for _ in items
        index, result = take!(results)
        out[index] = result
    end
    return out
end

"""
    CandidateRefused <: Exception

A candidate whose prediction was refused while it was simulated, after its inputs had been
checked: a setter's refusal (a state outside Mocca's bounds) or an outcome that is not
defined (no evacuation product). `message` is the refusal's text. Closed-loop plan Sec.
2.3, failures (review of 2026-12-19).
"""
struct CandidateRefused <: Exception
    message::String
end

Base.showerror(io::IO, e::CandidateRefused) = print(io, "CandidateRefused: ", e.message)

"""
    candidate_failure(exception::Exception) -> Bool

Whether a candidate's exception is a prediction failure to record and exclude
(`IncompleteSegment` or `CandidateRefused`) rather than one that ends the run, as every
other exception does, an `ArgumentError` about the inputs included. Closed-loop plan Sec.
2.3, failures.
"""
candidate_failure(exception::Exception) = exception isa IncompleteSegment || exception isa CandidateRefused

"""
    failure_reason(exception::Exception) -> String

The message of a failed candidate's exception, prefixed with its type's name unless the
message already names it.
"""
function failure_reason(exception::Exception)
    message, name = sprint(showerror, exception), string(nameof(typeof(exception)))
    return occursin(name, message) ? message : string(name, ": ", message)
end

"""
    SearchResult{V <: Real}

The outcome of one `search_decision`: the `decision` (`nothing` if no plan is returned),
whether it was chosen in `infeasible` mode, the measured `feed` the candidates were
predicted under (`nothing` when not known to the search), every candidate `row` in NOMAD's
block order, NOMAD's `status`, the `merit_index` of the row `merit` ranks first, and the
number of points the budget's hard cap `refused` (`NomadOutcome`; kept in memory only).
"""
struct SearchResult{V <: Real}
    decision::Union{Nothing, CycleDecision{V}}
    infeasible::Bool
    feed::Union{Nothing, FeedInput}
    rows::Vector{CandidateRow{V}}
    status::Int
    merit_index::Int
    refused::Int
end

"""
    search_decision(pool::WorkerPool, settings::ControllerSettings, evaluate::Function, tau::Real, t_solve::Real, in_force::CycleDecision, bounds::DecisionBounds, o::OperatingParameters; feed::Union{Nothing, FeedInput} = nothing) -> SearchResult

One NOMAD search (W30) over the admissible set U(`tau`) (`admissible_set`, in the scaled
variables of `settings`) from the plan `in_force` moved into the box, minimising
-Re_omega subject to Pu_min - Pu <= 0. Each candidate decision `d` is
`evaluate(model, d) -> (; Pu, Re, beta)` on a pool worker; an `IncompleteSegment` or
`CandidateRefused` there is a failed candidate, recorded with its reason and excluded; any
other exception ends the call. The decision is NOMAD's: its best feasible point, else its
least-violation point (infeasible mode, question 7 (a)); no plan if the box has no width
in either variable (empty, or t_ads pinned at t_ads_max) or every candidate failed. Under
the budget's hard cap (`nomad_search`) at most `max_evaluations` candidates are evaluated,
exactly that many when the budget ends the search, for any block size. Closed-loop plan Sec. 2.3.
"""
function search_decision(
        pool::WorkerPool, settings::ControllerSettings, evaluate::Function, tau::Real, t_solve::Real,
        in_force::CycleDecision, bounds::DecisionBounds, o::OperatingParameters; feed::Union{Nothing, FeedInput} = nothing,
    )
    box = admissible_set(tau, t_solve, bounds, o)
    V = promote_type(Float64, typeof(settings.Pu_min), typeof(box.t_ads[1]), typeof(box.P_I[1]))
    rows = CandidateRow{V}[]
    # A box without width in either variable (the last decision point, where tau + t_solve
    # reaches t_ads_max) leaves nothing to search: no plan, the plan in force continues.
    first(box.t_ads) < last(box.t_ads) && first(box.P_I) < last(box.P_I) ||
        return SearchResult{V}(nothing, false, feed, rows, 0, 0, 0)
    (; t_ads_nominal, P_I_nominal, t_ads_scale, P_I_scale) = settings
    to_decision = (x::AbstractVector) -> CycleDecision{V}(t_ads_nominal + x[1] * t_ads_scale, P_I_nominal + x[2] * P_I_scale)
    lower = [(first(box.t_ads) - t_ads_nominal) / t_ads_scale, (first(box.P_I) - P_I_nominal) / P_I_scale]
    upper = [(last(box.t_ads) - t_ads_nominal) / t_ads_scale, (last(box.P_I) - P_I_nominal) / P_I_scale]
    start = clamp.([(in_force.t_ads - t_ads_nominal) / t_ads_scale, (in_force.P_I - P_I_nominal) / P_I_scale], lower, upper)
    block_count = Ref(0)
    evaluate_block = function (points::AbstractMatrix)
        block_count[] += 1
        decisions = [to_decision(points[:, i]) for i in axes(points, 2)]
        results = run_jobs(pool, evaluate, decisions)
        outputs, ok = fill(NaN, 2, length(decisions)), fill(false, length(decisions))
        for (i, (d, result)) in enumerate(zip(decisions, results))
            if result isa CapturedException
                candidate_failure(result.ex) || throw(result.ex)
                push!(rows, CandidateRow{V}(block_count[], d.t_ads, d.P_I, false, NaN, NaN, NaN, NaN, failure_reason(result.ex)))
                continue
            end
            Re_omega = result.Re + settings.omega * result.beta
            push!(rows, CandidateRow{V}(block_count[], d.t_ads, d.P_I, true, result.Pu, result.Re, result.beta, Re_omega, ""))
            outputs[:, i] = [-Re_omega, settings.Pu_min - result.Pu]
            ok[i] = true
        end
        return outputs, ok
    end
    outcome = nomad_search(evaluate_block, start, lower, upper, settings.nomad)
    isempty(outcome.x) &&
        return SearchResult{V}(nothing, false, feed, rows, outcome.status, merit(rows, settings.Pu_min), outcome.refused)
    return SearchResult{V}(
        to_decision(outcome.x), !outcome.feasible, feed, rows, outcome.status, merit(rows, settings.Pu_min), outcome.refused,
    )
end

"""
    predicted_outcome(model::CycleModel, controller::ControllerState, feed::FeedInput, boundaries::AbstractVector{<:Real}, decision::CycleDecision) -> NamedTuple

`(; Pu, Re, beta)` of `predict_cycle` from the controller state (state, position, head)
under `decision` and the held `feed`, with the `boundaries` (s, adsorption step-local)
that lie before the candidate's `t_ads`. The candidate function of the physics-only
controller. Its inputs are checked first (`check_prediction`), and a refusal there ends
the run; an `ArgumentError` raised while simulating is rethrown as `CandidateRefused`.
Closed-loop plan Sec. 2.3.
"""
function predicted_outcome(
        model::CycleModel, controller::ControllerState, feed::FeedInput, boundaries::AbstractVector{<:Real},
        decision::CycleDecision,
    )
    before = filter(b -> b < decision.t_ads, boundaries)
    # Inputs first: their refusal is the harness's or the estimator's error and ends the run.
    check_prediction(model, controller.position, decision, feed, 1, nothing, before, nothing, nothing)
    outcome = try
        predict_cycle(model, controller.state, controller.position, controller.head, decision, feed; boundaries = before).cycle.outcome
    catch exception
        exception isa ArgumentError || rethrow()
        throw(CandidateRefused(sprint(showerror, exception)))
    end
    return (; outcome.Pu, outcome.Re, outcome.beta)
end

"""
    ClosedLoopPolicy{E <: Estimator, P <: WorkerPool, S <: ControllerSettings, T <: DecisionTiming, B <: DecisionBounds, O <: OperatingParameters, C <: Function} <: CyclePolicy

The closed-loop policy: at each decision point it checks causality, estimates the
controller state with its `estimator`, and returns the plan of `search_decision` on its
worker `pool` under its `settings`, each candidate scored by `candidate(model,
controller_state, feed, boundaries, decision) -> (; Pu, Re, beta)` (`predicted_outcome`
by default) with the measured feed at tau (the feed of the last input piece) and the
effect time tau + t_solve of `timing` as a boundary. Its initial plan is the previous
cycle's committed plan (the nominal decision in the first cycle); `end_cycle` makes the
estimator's cycle-end call. Closed-loop plan Secs. 2.2, 2.3.

    ClosedLoopPolicy(estimator::Estimator, pool::WorkerPool, settings::ControllerSettings, timing::DecisionTiming, bounds::DecisionBounds, operating::OperatingParameters; candidate::Function = predicted_outcome, run_seed::Union{Nothing, Integer} = nothing) -> ClosedLoopPolicy

`bounds` and `operating` define the admissible set (the controller model's). With a
`run_seed`, each decision's NOMAD seed is `decision_seed(run_seed, cycle, point)`;
without, `settings.nomad.seed` for every decision.
"""
struct ClosedLoopPolicy{
        E <: Estimator, P <: WorkerPool, S <: ControllerSettings, T <: DecisionTiming, B <: DecisionBounds,
        O <: OperatingParameters, C <: Function,
    } <: CyclePolicy
    estimator::E
    pool::P
    settings::S
    timing::T
    bounds::B
    operating::O
    candidate::C
    run_seed::Union{Nothing, Int}
end

function ClosedLoopPolicy(
        estimator::Estimator, pool::WorkerPool, settings::ControllerSettings, timing::DecisionTiming,
        bounds::DecisionBounds, operating::OperatingParameters; candidate::Function = predicted_outcome,
        run_seed::Union{Nothing, Integer} = nothing,
    )
    return ClosedLoopPolicy(estimator, pool, settings, timing, bounds, operating, candidate, run_seed === nothing ? nothing : Int(run_seed))
end

"""
    decision_seed(run_seed::Integer, cycle::Integer, point::Integer) -> Int

NOMAD's seed for the decision at the decision point `point` of cycle `cycle` of a run
seeded `run_seed`: the first draw in [0, 2^31 - 2] of `StableRNG(10^9 run_seed + 10^3
cycle + point)`, so that each decision is reproducible on its own and the draw does not
depend on the Julia version. The key is one-to-one for points below 10^3 and cycles below
10^6, so runs with neighbouring seeds share no decision seed (the first form, run_seed +
10^6 cycle + point, made seeds s at point p + 1 and s + 1 at point p collide; review of
2026-12-19). `ArgumentError` for a point or cycle outside those ranges. Closed-loop plan
Sec. 2.3 (decision C of 2026-12-18).
"""
function decision_seed(run_seed::Integer, cycle::Integer, point::Integer)
    1 <= point < 10^3 || throw(ArgumentError("decision point must lie in [1, 999] for its seed, got $point"))
    1 <= cycle < 10^6 || throw(ArgumentError("cycle must lie in [1, 999999] for its seed, got $cycle"))
    return rand(StableRNG(10^9 * run_seed + 10^3 * cycle + point), 0:(2^31 - 2))
end

"""
    with_seed(settings::ControllerSettings, seed::Integer) -> ControllerSettings

`settings` with NOMAD's seed replaced by `seed`.
"""
function with_seed(settings::ControllerSettings, seed::Integer)
    n = settings.nomad
    nomad = NomadSettings(n.max_evaluations, n.initial_frame_size, n.min_mesh_size, n.direction_type, Int(seed), n.block_size)
    return typeof(settings)(settings.Pu_min, settings.omega, settings.t_ads_nominal, settings.P_I_nominal, settings.t_ads_scale, settings.P_I_scale, nomad)
end

"""
    initial_closed_loop_state(policy::ClosedLoopPolicy, state::PlantState, position::CyclePosition) -> NamedTuple

The policy state before the first cycle: the estimator's initial state from `state` at
`position`, no decision point returned yet in the cycle, no committed plan, no searches;
`controllers`, the controller state of every estimator call (decision points and cycle
ends, in order), and `timings`, the estimate and search wall times (s) of each decision.
"""
function initial_closed_loop_state(policy::ClosedLoopPolicy, state::PlantState, position::CyclePosition)
    est = initial_estimator_state(policy.estimator, state, position)
    return (;
        est, returned = Float64[], committed = nothing, searches = SearchResult[], controllers = ControllerState[],
        timings = NamedTuple{(:estimate_s, :search_s), Tuple{Float64, Float64}}[],
    )
end

"""
    initial_plan(policy::ClosedLoopPolicy, policy_state::NamedTuple, nominal::CycleDecision) -> CycleDecision

The previous cycle's committed plan, or `nominal` in the first cycle. Closed-loop plan
Sec. 2.3, initial plan.
"""
function initial_plan(policy::ClosedLoopPolicy, policy_state::NamedTuple, nominal::CycleDecision)
    return policy_state.committed === nothing ? nominal : policy_state.committed
end

"""
    plan(policy::ClosedLoopPolicy, policy_state::NamedTuple, observation::Observation) -> Tuple{Union{Nothing, CycleDecision}, NamedTuple}

`check_causal` against the decision points returned earlier in the cycle; the estimate;
`search_decision` from the controller state with the measured feed at tau and the effect
time tau + t_solve as a soft boundary; the plan (or none) and the new policy
state, the search appended. Closed-loop plan Sec. 2.3.
"""
function plan(policy::ClosedLoopPolicy, policy_state::NamedTuple, observation::Observation)
    tau = observation.position.elapsed
    check_causal(policy.timing, tau, policy_state.returned)
    input = estimator_input(observation, policy.estimator)
    started = time_ns()
    controller, est = estimate(policy.estimator, policy_state.est, input)
    estimated = time_ns()
    feed = last(observation.inputs).feed
    t_solve = policy.timing.t_solve
    boundaries = [tau + t_solve]
    evaluate = (model::Any, d::CycleDecision) -> policy.candidate(model, controller, feed, boundaries, d)
    settings = policy.run_seed === nothing ? policy.settings :
        with_seed(policy.settings, decision_seed(policy.run_seed, observation.cycle, observation.point))
    search = search_decision(
        policy.pool, settings, evaluate, tau, t_solve, observation.in_force, policy.bounds, policy.operating; feed,
    )
    searched = time_ns()
    timing = (; estimate_s = (estimated - started) / 1.0e9, search_s = (searched - estimated) / 1.0e9)
    state = (;
        policy_state..., est, returned = [policy_state.returned; tau], searches = [policy_state.searches; search],
        controllers = [policy_state.controllers; controller], timings = [policy_state.timings; timing],
    )
    return search.decision, state
end

"""
    end_cycle(policy::ClosedLoopPolicy, policy_state::NamedTuple, record::CycleRecord, position::CyclePosition) -> NamedTuple

The policy state for the next cycle: the estimator's cycle-end call (`cycle_end_input`,
which gives `FullState` the plant's state at the cycle's end and the cycle's ledger),
the committed plan of `record` (the plan that ended adsorption, `record.plans[source]`,
or the initial plan if `source` is 0), no decision point returned yet, and the cycle-end
controller state appended to `controllers`.
"""
function end_cycle(policy::ClosedLoopPolicy, policy_state::NamedTuple, record::CycleRecord, position::CyclePosition)
    controller, est = estimate(policy.estimator, policy_state.est, cycle_end_input(record, position, policy.estimator))
    committed = record.source == 0 ? record.initial : record.plans[record.source].plan
    return (; policy_state..., est, returned = Float64[], committed, controllers = [policy_state.controllers; controller])
end
