# Tests CL24, CL31, CL32 and CL48 (a)-(d) of docs/plans/mpc-closed-loop-harness.md, Sec. 4
# (W30; CL31 and CL32 from PR B's test list, the hard cap; CL48 from W21c, W36's extra NOMAD
# parameters, with expected lines written by hand): the wrapper of NOMAD's C interface on synthetic
# problems, no simulation. Expected values come from the
# evaluator itself (each recorded output against the function at its point), from the
# record (the chosen point is the best of the evaluated points) and from determinism.
# The objective and constraint are scaled by 1e6 so that NOMAD's 6-decimal transfer of
# outputs (closed-loop plan step 1b) cannot tie distinct candidates. Every number is a
# test input. Nothing is written.
using CO2CaptureAdsorptionModels
using StableRNGs
using Test

"""
    quadratic_objective(x::AbstractVector{<:Real}) -> Real

1e6 [(a - 0.3)^2 + 2 (p + 0.2)^2 + 0.1 a p] at x = (a, p): a smooth bowl with its minimum
inside [-1, 1]^2, scaled.
"""
quadratic_objective(x::AbstractVector{<:Real}) = 1.0e6 * ((x[1] - 0.3)^2 + 2 * (x[2] + 0.2)^2 + 0.1 * x[1] * x[2])

"""
    block_evaluator(constraint::Function; fails::Function = x -> false, order::Symbol = :in_order, rng_seed::Integer = 1, calls::Base.RefValue{Int} = Ref(0), throw_on::Integer = 0) -> Function

An evaluator for `nomad_search`: for a block of points (columns) it returns the outputs
`[quadratic_objective(x); constraint(x)]` and the success flags (`!fails(x)`), filling
the columns in order or in a shuffled order (`order = :shuffled`, as workers finishing
out of order would). It counts its calls in `calls` and throws on call `throw_on`.
"""
function block_evaluator(
        constraint::Function; fails::Function = (x::AbstractVector) -> false, order::Symbol = :in_order,
        rng_seed::Integer = 1, calls::Base.RefValue{Int} = Ref(0), throw_on::Integer = 0,
    )
    rng = StableRNG(rng_seed)
    return function (points::AbstractMatrix)
        calls[] += 1
        calls[] == throw_on && error("evaluator failure on call $(calls[])")
        k = size(points, 2)
        outputs, ok = fill(NaN, 2, k), fill(false, k)
        for i in (order === :shuffled ? randperm_stable(rng, k) : collect(1:k))
            x = points[:, i]
            outputs[:, i] = [quadratic_objective(x), constraint(x)]
            ok[i] = !fails(x)
        end
        return outputs, ok
    end
end

"""
    randperm_stable(rng::StableRNG, k::Integer) -> Vector{Int}

A permutation of 1:k drawn with `rng` (Fisher-Yates).
"""
function randperm_stable(rng::StableRNG, k::Integer)
    p = collect(1:k)
    for i in k:-1:2
        j = rand(rng, 1:i)
        p[i], p[j] = p[j], p[i]
    end
    return p
end

"""
    same_outcome(a::NomadOutcome, b::NomadOutcome) -> Bool

Whether two outcomes are equal field by field with `isequal` (bitwise for the floats used here).
"""
function same_outcome(a::NomadOutcome, b::NomadOutcome)
    same_evaluation = (e::NomadEvaluation, f::NomadEvaluation) -> all(name -> isequal(getfield(e, name), getfield(f, name)), fieldnames(NomadEvaluation))
    return a.status == b.status && isequal(a.x, b.x) && isequal(a.outputs, b.outputs) && a.feasible == b.feasible &&
        a.refused == b.refused &&
        length(a.evaluations) == length(b.evaluations) && all(k -> same_evaluation(a.evaluations[k], b.evaluations[k]), eachindex(a.evaluations))
end

"""
    counting_evaluator(evaluate::Function, sizes::AbstractVector{Int}) -> Function

`evaluate`, pushing the number of points of each call to `sizes` first.
"""
function counting_evaluator(evaluate::Function, sizes::AbstractVector{Int})
    return function (points::AbstractMatrix)
        push!(sizes, size(points, 2))
        return evaluate(points)
    end
end

"""
    capped_settings(budget::Integer, block_size::Integer) -> NomadSettings

The settings of CL31 and CL32: the budget and block size given, frame 0.5, minimum mesh
1e-12 (below any size these budgets reach, so the budget ends the search), ORTHO N+1 QUAD,
seed 7.
"""
function capped_settings(budget::Integer, block_size::Integer)
    return NomadSettings(;
        max_evaluations = budget, initial_frame_size = [0.5, 0.5], min_mesh_size = [1.0e-12, 1.0e-12],
        direction_type = "ORTHO N+1 QUAD", seed = 7, block_size,
    )
end

"""
    nomad_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws; an empty string if it throws nothing.
"""
function nomad_refusal(f::Function)
    try
        f()
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

@testset "CL24: the NOMAD wrapper on synthetic problems: determinism, block order, failures, feasible and infeasible results, refusals [closed-loop plan Sec. 2.3, step 1b]" begin
    base = (;
        max_evaluations = 120, initial_frame_size = [0.5, 0.5], min_mesh_size = [1.0e-4, 1.0e-4],
        direction_type = "ORTHO N+1 QUAD", seed = 7, block_size = 4,
    )
    settings = NomadSettings(; base...)
    x0, lower, upper = [0.0, 0.0], [-1.0, -1.0], [1.0, 1.0]
    free = (x::AbstractVector) -> -1.0e6
    reference = nomad_search(block_evaluator(free), x0, lower, upper, settings)

    @testset "(a) the same seed and settings twice: equal outcomes, evaluation record included" begin
        again = nomad_search(block_evaluator(free), x0, lower, upper, settings)
        @test same_outcome(reference, again)
        @test length(reference.evaluations) >= 2
        # NOMAD's status: 1, converged on the mesh to a feasible point, or 0, budget spent with one (header :81-93).
        @test reference.status in (0, 1)
        # The seed reaches NOMAD: another seed gives another search.
        other = nomad_search(block_evaluator(free), x0, lower, upper, NomadSettings(; base..., seed = 8))
        @test !same_outcome(other, reference)
    end

    @testset "(b) block outputs land with their points: shuffled completion order equals in-order; every record entry is the function at its point" begin
        shuffled = nomad_search(block_evaluator(free; order = :shuffled), x0, lower, upper, settings)
        @test same_outcome(shuffled, reference)
        @test all(e -> e.outputs == [quadratic_objective(e.x), free(e.x)], reference.evaluations)
        single = nomad_search(block_evaluator(free), x0, lower, upper, NomadSettings(; base..., block_size = 1))
        @test all(e -> e.outputs == [quadratic_objective(e.x), free(e.x)], single.evaluations)
        @test maximum(e -> e.block, reference.evaluations) < length(reference.evaluations)
        @test maximum(e -> e.block, single.evaluations) == length(single.evaluations)
    end

    @testset "(c) a failed evaluation is never chosen" begin
        near = (x::AbstractVector) -> hypot(x[1] - 0.3, x[2] + 0.2) < 0.05
        outcome = nomad_search(block_evaluator(free; fails = near), x0, lower, upper, settings)
        @test any(e -> !e.ok, outcome.evaluations)
        @test !near(outcome.x)
        # NOMAD may evaluate the chosen point more than once (r7 of the pilot: 158 repeats);
        # no copy is pinned, every copy must agree (decision (a) of 2026-12-19).
        copies = filter(e -> e.x == outcome.x, outcome.evaluations)
        @test !isempty(copies) && all(e -> e.ok, copies)
        @test all(e -> e.outputs == [quadratic_objective(outcome.x), free(outcome.x)], copies)
    end

    @testset "(d) feasible: the chosen point is the record's best feasible point, with our own outputs" begin
        # Feasible for a <= 0.1: the unconstrained minimum (a = 0.3) is cut off.
        cut = (x::AbstractVector) -> 1.0e6 * (x[1] - 0.1)
        outcome = nomad_search(block_evaluator(cut), x0, lower, upper, settings)
        @test outcome.feasible
        feasible = filter(e -> e.ok && e.outputs[2] <= 0, outcome.evaluations)
        copies = filter(e -> e.x == outcome.x, outcome.evaluations)
        @test !isempty(copies) && all(e -> e.ok, copies)
        @test all(e -> e.outputs == [quadratic_objective(outcome.x), cut(outcome.x)], copies)
        # The outcome's outputs are a record entry, not NOMAD's six-decimal copy.
        @test any(e -> outcome.outputs === e.outputs, copies) && outcome.outputs[2] <= 0
        # NOMAD compares outputs after the C interface's six-decimal transfer (CPP L586), so the
        # chosen point is the best within 1e-6 of the objective, not always the exact argmin.
        @test outcome.outputs[1] <= minimum(e -> e.outputs[1], feasible) + 1.0e-6
        @test outcome.outputs == [quadratic_objective(outcome.x), cut(outcome.x)]
        # Precondition: the outputs carry more than six decimals, so NOMAD's copy would differ.
        @test round(outcome.outputs[1]; digits = 6) != outcome.outputs[1]
    end

    @testset "(e) all infeasible: the chosen point has the record's least violation" begin
        never = (x::AbstractVector) -> 1.0e6 * (1 + (x[1] - 0.3)^2 + (x[2] + 0.2)^2)
        outcome = nomad_search(block_evaluator(never), x0, lower, upper, settings)
        @test !outcome.feasible
        copies = filter(e -> e.x == outcome.x, outcome.evaluations)
        @test !isempty(copies) && all(e -> e.ok, copies)
        @test all(e -> e.outputs == [quadratic_objective(outcome.x), never(outcome.x)], copies)
        @test any(e -> outcome.outputs === e.outputs, copies)
        # As in (d): least violation within the six-decimal transfer of the constraint (CPP L586).
        @test outcome.outputs[2] <= minimum(e -> e.outputs[2], filter(e -> e.ok, outcome.evaluations)) + 1.0e-6
    end

    @testset "(d') a violation below the six-decimal transfer stays a violation: never chosen as feasible [CI failure of 2026-12-19, decision (a)]" begin
        # 1e-7 rounds to 0 in the transfer (CPP L586); without the wrapper's floor every point would look feasible.
        tiny = (x::AbstractVector) -> x[1] > 0.1 ? 1.0e-7 : -1.0
        outcome = nomad_search(block_evaluator(tiny), x0, lower, upper, settings)
        @test any(e -> e.ok && e.outputs[2] > 0, outcome.evaluations)
        @test outcome.feasible && outcome.outputs[2] <= 0
        # The record keeps the evaluator's values, not the floored ones.
        @test all(e -> e.outputs[2] in (1.0e-7, -1.0), filter(e -> e.ok, outcome.evaluations))
    end

    @testset "(f) an evaluator exception is rethrown after the solve; the next search equals a fresh one" begin
        @test_throws "evaluator failure on call 3" nomad_search(block_evaluator(free; throw_on = 3), x0, lower, upper, settings)
        @test same_outcome(nomad_search(block_evaluator(free), x0, lower, upper, settings), reference)
    end

    @testset "(g) refusals before NOMAD is called, naming the value" begin
        calls = Ref(0)
        evaluator = block_evaluator(free; calls)
        for (name, make, expected) in (
                ("block size 0", () -> NomadSettings(; base..., block_size = 0), "block_size must be at least 1, got 0"),
                ("budget 0", () -> NomadSettings(; base..., max_evaluations = 0), "max_evaluations must be at least 1, got 0"),
                ("negative seed", () -> NomadSettings(; base..., seed = -1), "seed must be non-negative, got -1"),
                ("a zero initial frame size", () -> NomadSettings(; base..., initial_frame_size = [0.5, 0.0]), "initial_frame_size must be positive and finite, got [0.5, 0.0]"),
                ("a negative minimum frame size", () -> NomadSettings(; base..., min_mesh_size = [1.0e-4, -1.0]), "min_mesh_size must be positive and finite, got [0.0001, -1.0]"),
                ("frame sizes of different lengths", () -> NomadSettings(; base..., min_mesh_size = [1.0e-4]), "initial_frame_size has 2 entries, min_mesh_size 1"),
                ("lower not below upper", () -> nomad_search(evaluator, x0, [-1.0, 1.0], upper, settings), "lower must be below upper in every entry, got [-1.0, 1.0] and [1.0, 1.0]"),
                ("x0 outside the bounds", () -> nomad_search(evaluator, [0.0, 1.5], lower, upper, settings), "x0 = [0.0, 1.5] lies outside [-1.0, 1.0] x [-1.0, 1.0]"),
                ("inconsistent dimensions", () -> nomad_search(evaluator, [0.0], lower, upper, settings), "x0 has 1 entries, lower 2, upper 2, the frame sizes 2"),
            )
            @testset "$name" begin
                @test occursin(expected, nomad_refusal(make))
            end
        end
        @test calls[] == 0
    end

    @testset "(h) integer inputs are converted to Float64; the search runs in Float64 only" begin
        outcome = nomad_search(block_evaluator(free), [0, 0], [-1, -1], [1, 1], settings)
        @test same_outcome(outcome, reference)
        @test eltype(outcome.x) === Float64
    end

    @testset "(j) every evaluation fails: an empty outcome, the failures in the record" begin
        outcome = nomad_search(block_evaluator(free; fails = (x::AbstractVector) -> true), x0, lower, upper, settings)
        @test isempty(outcome.x) && isempty(outcome.outputs) && !outcome.feasible
        @test !isempty(outcome.evaluations) && all(e -> !e.ok, outcome.evaluations)
    end

    @testset "(k) a point sent twice in one block and again in the next: every copy recorded ok, each the function at the point [decision (a) of 2026-12-19]" begin
        # The synthetic searches above evaluate no point twice, so the repeats are sent directly.
        cut = (x::AbstractVector) -> 1.0e6 * (x[1] - 0.1)
        repeated, other = [0.25, -0.4], [-0.5, 0.75]
        context = CO2CaptureAdsorptionModels.NomadContext(block_evaluator(cut), 4)
        for block in ([repeated, repeated], [repeated, other])
            k, n = length(block), 2
            x, out, count_eval, eval_ok = reduce(vcat, block), zeros(2 * k), fill(false, k), fill(false, k)
            GC.@preserve x out count_eval eval_ok begin
                CO2CaptureAdsorptionModels.evaluate_block!(context, k, n, pointer(x), pointer(out), pointer(count_eval), pointer(eval_ok))
            end
        end
        copies = filter(e -> e.x == repeated, context.record)
        @test context.failure === nothing && length(context.record) == 4 && length(copies) == 3
        @test all(e -> e.ok, copies)
        @test all(e -> e.outputs == [quadratic_objective(repeated), cut(repeated)], copies)
    end

    @testset "(i) a different search in between leaves the reference unchanged" begin
        nomad_search(block_evaluator((x::AbstractVector) -> 1.0e6 * (x[1] - 0.1)), x0, lower, upper, NomadSettings(; base..., seed = 11))
        @test same_outcome(nomad_search(block_evaluator(free), x0, lower, upper, settings), reference)
    end
end

@testset "CL31: the hard cap: points evaluated = record = budget for any block size, the tail of a block refused and not recorded, a block past the budget a failure [PR B, B4; NOMAD EvaluatorControl.cpp:1340-1347, 1673, 2418]" begin
    x0, lower, upper = [0.0, 0.0], [-1.0, -1.0], [1.0, 1.0]
    # Feasible for a <= -0.1, so x0 is infeasible: a test input on which NOMAD's blocks
    # cross the budget (the preconditions below check it).
    cut = (x::AbstractVector) -> 1.0e6 * (x[1] + 0.1)
    refused_total = Ref(0)
    for (budget, block) in ((9, 4), (10, 4), (20, 4), (7, 3), (6, 1))
        @testset "budget $budget, blocks of $block" begin
            sizes = Int[]
            outcome = nomad_search(counting_evaluator(block_evaluator(cut), sizes), x0, lower, upper, capped_settings(budget, block))
            @test sum(sizes) == length(outcome.evaluations) == budget
            @test all(>=(1), sizes)
            @test 0 <= outcome.refused <= block - 1
            block == 1 && @test outcome.refused == 0
            refused_total[] += outcome.refused
        end
    end
    # Precondition: some case refused the tail of a block, so the cap was exercised.
    @test refused_total[] >= 1

    @testset "(f) a block arriving with the record at the budget: failure stored, every point failed and counted, the evaluator not called" begin
        sizes = Int[]
        context = CO2CaptureAdsorptionModels.NomadContext(counting_evaluator(block_evaluator(cut), sizes), 2)
        foreach(_ -> push!(context.record, NomadEvaluation([0.0, 0.0], [1.0, -1.0], true, 1)), 1:2)
        k, n = 3, 2
        x, out, count_eval, eval_ok = zeros(n * k), zeros(2 * k), fill(false, k), fill(true, k)
        GC.@preserve x out count_eval eval_ok begin
            CO2CaptureAdsorptionModels.evaluate_block!(context, k, n, pointer(x), pointer(out), pointer(count_eval), pointer(eval_ok))
        end
        @test context.failure !== nothing && occursin("budget of 2", sprint(showerror, first(context.failure)))
        @test all(count_eval) && !any(eval_ok) && all(isnan, out)
        @test isempty(sizes) && length(context.record) == 2
    end
end

@testset "CL32: the cap leaves NOMAD's path unchanged: a budget inside a block gives the first evaluations of budget 40 on CL31's problem [PR B, B4; MAX_BB_EVAL only a stop, EvaluatorControl.cpp:1673]" begin
    x0, lower, upper = [0.0, 0.0], [-1.0, -1.0], [1.0, 1.0]
    cut = (x::AbstractVector) -> 1.0e6 * (x[1] + 0.1)
    sizes = Int[]
    large = nomad_search(counting_evaluator(block_evaluator(cut), sizes), x0, lower, upper, capped_settings(40, 4))
    # NOMAD fills a block only from its queue, so where its blocks end depends on the
    # platform (budget 10 ends a block on CI's Linux runner, not on macOS). The budget is
    # the smallest b >= 10 that falls strictly inside a block of the budget-40 path.
    ends = cumsum(sizes)
    inside = filter(b -> !(b in ends), 10:(last(ends) - 1))
    @test !isempty(inside)
    budget = first(inside)
    small = nomad_search(block_evaluator(cut), x0, lower, upper, capped_settings(budget, 4))
    # Precondition: the smaller run refused the tail of a block.
    @test small.refused >= 1
    @test length(small.evaluations) == budget && length(large.evaluations) >= budget
    @test all(k -> all(name -> isequal(getfield(small.evaluations[k], name), getfield(large.evaluations[k], name)), fieldnames(NomadEvaluation)), 1:budget)
end

"""
    pool_evaluator(pool::WorkerPool, constraint::Function, orders::AbstractVector) -> Function

An evaluator for `nomad_search` that evaluates each point of a block as one job on
`pool` (`run_jobs`, as `search_decision` does), returning
`[quadratic_objective(x); constraint(x)]` and success for every point. The earlier a point
in its block, the longer its job sleeps, so that with several workers later points finish
first; each block's completion order (positions in the block) is pushed to `orders`.
"""
function pool_evaluator(pool::WorkerPool, constraint::Function, orders::AbstractVector)
    guard = ReentrantLock()
    return function (points::AbstractMatrix)
        k = size(points, 2)
        finished = Int[]
        job = function (model::Any, item::Tuple{Int, Vector{Float64}})
            i, x = item
            sleep(2.0e-3 * (k - i + 1))
            lock(() -> push!(finished, i), guard)
            return [quadratic_objective(x), constraint(x)]
        end
        results = CO2CaptureAdsorptionModels.run_jobs(pool, job, [(i, points[:, i]) for i in 1:k])
        push!(orders, finished)
        return reshape(reduce(vcat, results), 2, k), fill(true, k)
    end
end

@testset "CL48: W36's extra NOMAD parameters: refusals at construction, parameter lines, MAX_BLOCK_EVAL caps the blocks, determinism [closed-loop plan Sec. 3, W36 and W21c interfaces; NOMAD 4.5.1 attribute definitions]" begin
    # CL24's synthetic problem and settings.
    base = (;
        max_evaluations = 120, initial_frame_size = [0.5, 0.5], min_mesh_size = [1.0e-4, 1.0e-4],
        direction_type = "ORTHO N+1 QUAD", seed = 7, block_size = 4,
    )
    x0, lower, upper = [0.0, 0.0], [-1.0, -1.0], [1.0, 1.0]
    cut = (x::AbstractVector) -> 1.0e6 * (x[1] - 0.1)
    # The lines nomad_parameter_lines writes today (nomad.jl), for CL24's settings.
    today_lines = (budget::Integer, block::Integer, seed::Integer) -> [
        "BB_OUTPUT_TYPE OBJ PB", "DISPLAY_DEGREE 0", "NB_THREADS_PARALLEL_EVAL 1",
        "MAX_BB_EVAL $budget", "BB_MAX_BLOCK_SIZE $block", "SEED $seed",
    ]
    ortho2n = (; base..., direction_type = "ORTHO 2N")
    # W36's list of the names the wrapper sets itself (nomad.jl, nomad_parameter_lines,
    # add_nomad_directions! and the add_nomad_array! calls of nomad_search).
    wrapper_names = (
        "BB_OUTPUT_TYPE", "DISPLAY_DEGREE", "NB_THREADS_PARALLEL_EVAL", "MAX_BB_EVAL", "BB_MAX_BLOCK_SIZE", "SEED",
        "DIRECTION_TYPE", "LOWER_BOUND", "UPPER_BOUND", "INITIAL_FRAME_SIZE", "MIN_MESH_SIZE",
    )

    @testset "CL48 (a): refused at construction, an ArgumentError naming the parameter [W36; plan Sec. 3]" begin
        # The two lists, as W36 states them.
        @test length(CO2CaptureAdsorptionModels.NOMAD_WRAPPER_PARAMETERS) == 11
        @test Set(CO2CaptureAdsorptionModels.NOMAD_WRAPPER_PARAMETERS) == Set(wrapper_names)
        @test Set(CO2CaptureAdsorptionModels.NOMAD_EXTRA_PARAMETERS) == Set(("MEGA_SEARCH_POLL", "MAX_BLOCK_EVAL", "TRIAL_POINT_MAX_ADD_UP"))
        @testset "an unknown name: MEGA_SEARCH_POL" begin
            # Not as the prefix of MEGA_SEARCH_POLL, which a list of the allowed names would contain.
            @test occursin(r"MEGA_SEARCH_POL(?!L)", nomad_refusal(() -> NomadSettings(; base..., extra = ["MEGA_SEARCH_POL" => 1])))
        end
        # The same value as the wrapper-name cases below, so a value quoted in a refusal cannot make the two differ.
        unknown = nomad_refusal(() -> NomadSettings(; base..., extra = ["MEGA_SEARCH_POL" => 1]))
        for name in wrapper_names
            @testset "a name the wrapper sets: $name" begin
                message = nomad_refusal(() -> NomadSettings(; base..., extra = [name => 1]))
                @test occursin(name, message)
                # Refused as a wrapper name, not as an unknown one: the two refusals differ beyond the name.
                @test replace(message, name => "NAME") != replace(unknown, "MEGA_SEARCH_POL" => "NAME")
            end
        end
        @testset "the wrapper-name refusal comes before the unknown-name one, whatever the entries' order [W36's order; review of 2026-12-26]" begin
            @test nomad_refusal(() -> NomadSettings(; base..., extra = ["MEGA_SEARCH_POL" => 1, "SEED" => 1])) ==
                nomad_refusal(() -> NomadSettings(; base..., extra = ["SEED" => 1]))
        end
        @testset "a wrapper name in lower case: seed" begin
            @test occursin("seed", nomad_refusal(() -> NomadSettings(; base..., extra = ["seed" => 3])))
        end
        @testset "a repeated name: MAX_BLOCK_EVAL twice" begin
            message = nomad_refusal(() -> NomadSettings(; base..., extra = ["MAX_BLOCK_EVAL" => 3, "MAX_BLOCK_EVAL" => 3]))
            @test occursin("MAX_BLOCK_EVAL", message)
        end
        for (label, name, value, settings) in (
                ("MAX_BLOCK_EVAL 0", "MAX_BLOCK_EVAL", 0, base),
                ("MAX_BLOCK_EVAL true (a Bool)", "MAX_BLOCK_EVAL", true, base),
                ("MAX_BLOCK_EVAL 3.0 (not an Integer)", "MAX_BLOCK_EVAL", 3.0, base),
                ("TRIAL_POINT_MAX_ADD_UP 5, above block_size 4", "TRIAL_POINT_MAX_ADD_UP", 5, ortho2n),
                ("TRIAL_POINT_MAX_ADD_UP 0", "TRIAL_POINT_MAX_ADD_UP", 0, ortho2n),
                ("TRIAL_POINT_MAX_ADD_UP true (a Bool)", "TRIAL_POINT_MAX_ADD_UP", true, ortho2n),
                ("MEGA_SEARCH_POLL 2", "MEGA_SEARCH_POLL", 2, base),
                ("MEGA_SEARCH_POLL \"yes\" (text, not a Bool)", "MEGA_SEARCH_POLL", "yes", base),
                # The -7 combination: refused here, never solved in this process (later solves would fail).
                ("TRIAL_POINT_MAX_ADD_UP 2 with ORTHO N+1 QUAD", "TRIAL_POINT_MAX_ADD_UP", 2, base),
            )
            @testset "a wrong value: $label" begin
                @test occursin(name, nomad_refusal(() -> NomadSettings(; settings..., extra = [name => value])))
            end
        end
        @testset "the edges of the ranges are accepted: MAX_BLOCK_EVAL 1, TRIAL_POINT_MAX_ADD_UP 1 and block_size, MEGA_SEARCH_POLL false" begin
            @test NomadSettings(; base..., extra = ["MAX_BLOCK_EVAL" => 1]).extra == ["MAX_BLOCK_EVAL" => "1"]
            @test NomadSettings(; ortho2n..., extra = ["TRIAL_POINT_MAX_ADD_UP" => 1]).extra == ["TRIAL_POINT_MAX_ADD_UP" => "1"]
            @test NomadSettings(; ortho2n..., extra = ["TRIAL_POINT_MAX_ADD_UP" => 4]).extra == ["TRIAL_POINT_MAX_ADD_UP" => "4"]
            @test NomadSettings(; base..., extra = ["MEGA_SEARCH_POLL" => false]).extra == ["MEGA_SEARCH_POLL" => "no"]
        end
    end

    @testset "CL48 (b): parameter lines for the variant given unsorted, and today's lines exactly for an empty extra [W36; question 14 (a)]" begin
        # Question 14 (a): block 10, ORTHO 2N, MEGA_SEARCH_POLL yes, TRIAL_POINT_MAX_ADD_UP 10,
        # MAX_BLOCK_EVAL 6, budget 40; frame, mesh and seed are test inputs. Given in neither
        # sorted nor reverse-sorted order.
        variant = (; base..., max_evaluations = 40, block_size = 10, direction_type = "ORTHO 2N")
        given = Pair{String, Any}["MEGA_SEARCH_POLL" => true, "TRIAL_POINT_MAX_ADD_UP" => 10, "MAX_BLOCK_EVAL" => 6]
        settings = NomadSettings(; variant..., extra = given)
        expected_extra = Pair{String, String}["MAX_BLOCK_EVAL" => "6", "MEGA_SEARCH_POLL" => "yes", "TRIAL_POINT_MAX_ADD_UP" => "10"]
        @test settings.extra == expected_extra && eltype(settings.extra) === Pair{String, String}
        @test CO2CaptureAdsorptionModels.nomad_parameter_lines(settings) == [
            "BB_OUTPUT_TYPE OBJ PB", "DISPLAY_DEGREE 0", "NB_THREADS_PARALLEL_EVAL 1",
            "MAX_BB_EVAL 40", "BB_MAX_BLOCK_SIZE 10", "SEED 7",
            "MAX_BLOCK_EVAL 6", "MEGA_SEARCH_POLL yes", "TRIAL_POINT_MAX_ADD_UP 10",
        ]
        # A config table (a Dict) gives the same lines.
        from_table = NomadSettings(; variant..., extra = Dict{String, Any}(given))
        @test CO2CaptureAdsorptionModels.nomad_parameter_lines(from_table) == CO2CaptureAdsorptionModels.nomad_parameter_lines(settings)
        # NOMAD accepts the lines (nothing is solved).
        @test CO2CaptureAdsorptionModels.check_nomad_settings(settings) === settings
        # The per-decision seed keeps the extra parameters.
        controller = ControllerSettings(;
            Pu_min = 0.9, omega = 0.7, t_ads_nominal = 15.0, P_I_nominal = 20000.0, t_ads_scale = 5.0, P_I_scale = 5000.0,
            nomad = settings,
        )
        reseeded = CO2CaptureAdsorptionModels.with_seed(controller, 3).nomad
        @test reseeded.seed == 3 && reseeded.extra == expected_extra
        @testset "an empty extra: today's six lines exactly" begin
            for empty in (NomadSettings(; base...), NomadSettings(; base..., extra = Pair{String, String}[]), NomadSettings(; base..., extra = Dict{String, Any}()))
                @test isempty(empty.extra)
                @test CO2CaptureAdsorptionModels.nomad_parameter_lines(empty) == today_lines(120, 4, 7)
            end
        end
    end

    @testset "CL48 (c): MAX_BLOCK_EVAL 3 with B = 4 on CL24's problem: at most 3 blocks of at most 4 points [NOMAD 4.5.1 evaluatorControlGlobalAttributesDefinition.hpp:13, MAX_BLOCK_EVAL]" begin
        uncapped_sizes = Int[]
        uncapped = nomad_search(counting_evaluator(block_evaluator(cut), uncapped_sizes), x0, lower, upper, NomadSettings(; base...))
        # Precondition: without MAX_BLOCK_EVAL the same seed takes more than 3 blocks.
        @test length(uncapped_sizes) > 3 && maximum(e -> e.block, uncapped.evaluations) > 3
        sizes = Int[]
        capped = nomad_search(
            counting_evaluator(block_evaluator(cut), sizes), x0, lower, upper, NomadSettings(; base..., extra = ["MAX_BLOCK_EVAL" => 3]),
        )
        @test 1 <= length(sizes) <= 3
        @test maximum(e -> e.block, capped.evaluations) <= 3
        @test all(<=(4), sizes)
        @test length(capped.evaluations) == sum(sizes) <= 12
    end

    @testset "CL48 (d): the variant's settings are deterministic: the same seed twice, and 1 and 3 workers with outputs returned out of order [CL24 (a), (b)]" begin
        # Question 14 (a)'s form at block size 4: ORTHO 2N, MEGA_SEARCH_POLL yes,
        # TRIAL_POINT_MAX_ADD_UP = the block size, MAX_BLOCK_EVAL 6, budget 40.
        settings = NomadSettings(;
            ortho2n..., max_evaluations = 40,
            extra = Pair{String, Any}["MEGA_SEARCH_POLL" => true, "TRIAL_POINT_MAX_ADD_UP" => 4, "MAX_BLOCK_EVAL" => 6],
        )
        sizes = Int[]
        reference = nomad_search(counting_evaluator(block_evaluator(cut), sizes), x0, lower, upper, settings)
        # Preconditions: several evaluations, some block of more than one point, at most 6 blocks.
        @test length(reference.evaluations) >= 2 && maximum(sizes) >= 2 && length(sizes) <= 6
        @test same_outcome(nomad_search(block_evaluator(cut), x0, lower, upper, settings), reference)
        @test all(e -> e.outputs == [quadratic_objective(e.x), cut(e.x)], reference.evaluations)
        for workers in (1, 3)
            @testset "$workers worker(s)" begin
                orders = Vector{Int}[]
                pool = WorkerPool(() -> nothing, workers)
                outcome = try
                    nomad_search(pool_evaluator(pool, cut, orders), x0, lower, upper, settings)
                finally
                    close(pool)
                end
                @test same_outcome(outcome, reference)
                # Precondition with 3 workers: some block finished out of order.
                workers == 3 && @test any(order -> !issorted(order), orders)
            end
        end
    end
end

# Test list 19 of docs/plans/pse-gaussian-processes.md (Sec. 11.19): NOMAD's solution found in
# the record by NOMAD's own point identity. NOMAD 4.5.1 (GH tag v.4.5.1) keeps one cache entry
# per point under Point::weakLess (GH src/Math/Point.cpp:98-128), which compares each
# coordinate's trunk, epsilon * floor(x / epsilon) (GH src/Math/Double.cpp:181, 229), with
# epsilon = DEFAULT_EPSILON = 1e-13 (ART Util/defines.hpp:113). The C interface returns the
# coordinates of a cache entry (GH interfaces/CInterface/NomadStdCInterface.cpp:709-727); an
# entry keeps the first point inserted into its cell and takes the evaluation of any later
# point of the cell that is evaluated (GH src/Cache/CacheSet.cpp:291-338, 1117-1130), so when
# the first point was never evaluated, or failed, NOMAD's solution can differ in its last bits
# from the point the evaluator saw (task 845953_81, 2027-01-01).
# Points are placed at 0.4, 0.6 and 2.4 cells of 1e-13 past a whole number, far from a cell
# edge: x / 1e-13 is rounded by about 2e13 * 1.1e-16 = 0.002 cell there.
const NL = CO2CaptureAdsorptionModels
const NL_EPS = 1.0e-13

"""
    nl_entry(x::AbstractVector{<:Real}; ok::Bool = true, block::Integer = 1) -> NomadEvaluation

A record entry at `x` with outputs `[sum(x), -1]` (distinct per point), success `ok`.
"""
nl_entry(x::AbstractVector{<:Real}; ok::Bool = true, block::Integer = 1) = NL.NomadEvaluation(Float64.(x), [sum(x), -1.0], ok, block)

@testset "NL1: NOMAD's point identity: the same point when every coordinate lies in the same cell of 1e-13 (epsilon * floor(x / epsilon)), otherwise not; NOMAD's epsilon is 1e-13 [PSE GP plan Sec. 11.19, NL1; NOMAD 4.5.1 Double.cpp:181, 229, Point.cpp:98-128, defines.hpp:113]" begin
    @test NL.NOMAD_EPSILON == 1.0e-13
    a = 2.0 + 0.4 * NL_EPS
    @test NL.nomad_same_point([a, 1.0], [a, 1.0])
    # Inside one cell: 0.4 and 0.6 of a cell past 2.0, and the next double.
    @test NL.nomad_same_point([2.0 + 0.4 * NL_EPS, 1.0], [2.0 + 0.6 * NL_EPS, 1.0])
    @test NL.nomad_same_point([a, 1.0], [nextfloat(a), 1.0])
    # Another cell: 2.4 cells past 2.0, in either coordinate.
    @test !NL.nomad_same_point([2.0 + 0.4 * NL_EPS, 1.0], [2.0 + 2.4 * NL_EPS, 1.0])
    @test !NL.nomad_same_point([1.0, 2.0 + 0.4 * NL_EPS], [1.0, 2.0 + 2.4 * NL_EPS])
    # floor, not rounding toward zero: 0.4 of a cell either side of 0 are different cells.
    @test !NL.nomad_same_point([-0.4 * NL_EPS], [0.4 * NL_EPS])
    @test NL.nomad_same_point([-0.4 * NL_EPS], [-0.6 * NL_EPS])
    # One double across a cell edge, the edge found with NOMAD's trunk expression
    # (Double.cpp:181) written out here: the lowest double of the cell of task 845953_81's
    # first coordinate is the same point as it, and the double below is not.
    trunk = x -> NL_EPS * floor(x / NL_EPS)
    x81 = 2.23411526957035
    lowest = x81
    while trunk(prevfloat(lowest)) == trunk(lowest)
        lowest = prevfloat(lowest)
    end
    @test NL.nomad_same_point([lowest], [x81])
    @test !NL.nomad_same_point([lowest], [prevfloat(lowest)])
    # Points of different dimension are never the same (Point.cpp:105-112).
    @test !NL.nomad_same_point([1.0], [1.0, 1.0])
end

@testset "NL2: the record entry of NOMAD's solution: the first successful exact copy if any; else the successful entries of its cell when they are all one point; an error naming them when they are distinct points, and today's error when there are none; failed entries never [PSE GP plan Sec. 11.19, NL2; review of 2027-01-01]" begin
    chosen = [2.0 + 0.4 * NL_EPS, 1.0]
    near = [2.0 + 0.6 * NL_EPS, 1.0]
    near_2 = [nextfloat(2.0 + 0.6 * NL_EPS), 1.0]
    far = [2.0 + 2.4 * NL_EPS, 1.0]
    # Exact copies: the first successful one, as before the change, even with a near entry first.
    @test NL.nomad_solution_entry([nl_entry(far), nl_entry(chosen)], chosen) == 2
    @test NL.nomad_solution_entry([nl_entry(near), nl_entry(chosen; ok = false), nl_entry(chosen), nl_entry(chosen)], chosen) == 3
    # No exact copy: the one successful point of the cell.
    @test NL.nomad_solution_entry([nl_entry(far), nl_entry(near)], chosen) == 2
    # Repeated copies of one near point: the first.
    @test NL.nomad_solution_entry([nl_entry(near; ok = false), nl_entry(near), nl_entry(near)], chosen) == 2
    # A failed exact copy with a successful near copy: the near copy (the case of a cache entry
    # whose own evaluation failed and a later point of its cell that succeeded).
    @test NL.nomad_solution_entry([nl_entry(chosen; ok = false), nl_entry(near)], chosen) == 2
    # A failed different point of the cell is not a distinct successful point, in either order.
    @test NL.nomad_solution_entry([nl_entry(near), nl_entry(near_2; ok = false)], chosen) == 1
    @test NL.nomad_solution_entry([nl_entry(near_2; ok = false), nl_entry(near)], chosen) == 2
    # A failed entry is never chosen, exact or near: today's error.
    message = "NOMAD's solution $chosen is not among the successful evaluations"
    @test_throws ErrorException(message) NL.nomad_solution_entry([nl_entry(chosen; ok = false), nl_entry(near; ok = false), nl_entry(far)], chosen)
    @test_throws ErrorException(message) NL.nomad_solution_entry(NL.NomadEvaluation[], chosen)
    # Two distinct points in the cell: an error naming both.
    err = try
        NL.nomad_solution_entry([nl_entry(near), nl_entry(far), nl_entry(near_2)], chosen)
        nothing
    catch e
        e
    end
    @test err isa ErrorException
    @test err !== nothing && occursin(string(near), err.msg) && occursin(string(near_2), err.msg) && !occursin(string(far), err.msg)
end

@testset "NL3: the outcome of a solve holds the record entry's point and outputs, not NOMAD's copy of the point, with NOMAD's status and feasibility and the record and refusals as given [PSE GP plan Sec. 11.19, NL3; review of 2027-01-01]" begin
    chosen = [2.0 + 0.4 * NL_EPS, 1.0]
    near = [2.0 + 0.6 * NL_EPS, 1.0]
    record = [nl_entry([0.0, 0.0]), nl_entry(near; block = 2)]
    outcome = NL.nomad_result(1, chosen, true, record, 3)
    @test outcome.x == near && outcome.x != chosen
    @test outcome.outputs === record[2].outputs
    @test outcome.status == 1 && outcome.feasible && outcome.evaluations === record && outcome.refused == 3
    # The outcome's point is a copy: changing it leaves the record unchanged.
    outcome.x[1] = 0.0
    @test record[2].x == near
    # No solution: empty point and outputs, as before the change.
    empty = NL.nomad_result(-4, Float64[], false, record, 0)
    @test isempty(empty.x) && isempty(empty.outputs) && !empty.feasible && empty.status == -4
end
