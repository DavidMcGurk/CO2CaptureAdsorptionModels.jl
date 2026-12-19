# Test CL24 of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W30): the wrapper of NOMAD's
# C interface on synthetic problems, no simulation. Expected values come from the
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
        length(a.evaluations) == length(b.evaluations) && all(k -> same_evaluation(a.evaluations[k], b.evaluations[k]), eachindex(a.evaluations))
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
        @test only(filter(e -> e.x == outcome.x, outcome.evaluations)).ok
    end

    @testset "(d) feasible: the chosen point is the record's best feasible point, with our own outputs" begin
        # Feasible for a <= 0.1: the unconstrained minimum (a = 0.3) is cut off.
        cut = (x::AbstractVector) -> 1.0e6 * (x[1] - 0.1)
        outcome = nomad_search(block_evaluator(cut), x0, lower, upper, settings)
        @test outcome.feasible
        feasible = filter(e -> e.ok && e.outputs[2] <= 0, outcome.evaluations)
        chosen = only(filter(e -> e.ok && e.x == outcome.x, outcome.evaluations))
        @test outcome.outputs === chosen.outputs && chosen.outputs[2] <= 0
        # NOMAD compares outputs after the C interface's six-decimal transfer (CPP L586), so the
        # chosen point is the best within 1e-6 of the objective, not always the exact argmin.
        @test chosen.outputs[1] <= minimum(e -> e.outputs[1], feasible) + 1.0e-6
        @test outcome.outputs == [quadratic_objective(outcome.x), cut(outcome.x)]
        # Precondition: the outputs carry more than six decimals, so NOMAD's copy would differ.
        @test round(outcome.outputs[1]; digits = 6) != outcome.outputs[1]
    end

    @testset "(e) all infeasible: the chosen point has the record's least violation" begin
        never = (x::AbstractVector) -> 1.0e6 * (1 + (x[1] - 0.3)^2 + (x[2] + 0.2)^2)
        outcome = nomad_search(block_evaluator(never), x0, lower, upper, settings)
        @test !outcome.feasible
        chosen = only(filter(e -> e.ok && e.x == outcome.x, outcome.evaluations))
        @test outcome.outputs === chosen.outputs
        # As in (d): least violation within the six-decimal transfer of the constraint (CPP L586).
        @test chosen.outputs[2] <= minimum(e -> e.outputs[2], filter(e -> e.ok, outcome.evaluations)) + 1.0e-6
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

    @testset "(i) a different search in between leaves the reference unchanged" begin
        nomad_search(block_evaluator((x::AbstractVector) -> 1.0e6 * (x[1] - 0.1)), x0, lower, upper, NomadSettings(; base..., seed = 11))
        @test same_outcome(nomad_search(block_evaluator(free), x0, lower, upper, settings), reference)
    end
end
