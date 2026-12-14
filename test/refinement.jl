# Tests EB1-EB8, EB2b, EB2c (bound), EB5b (flag), EB31, EB32, EB34, EB35 and EB37 of
# docs/plans/haghpanah2013-reproduction-x1-refinement.md: the refinement analysis of
# src/refinement.jl (W7), from celik2008 (Eqs. (3)-(7), (A1)-(A3); U1-U7, A1-A5) and
# eca2019 (Eqs. (4), (6)-(10); A1, A2, U1-U5), with the project choices of X1 plan M32-M34
# and the answers to the W7 plan's questions 1-5.
#
# Tolerance "round-off": a few floating-point operations on values of order 1, so a few
# eps(Float64) relative; written as rtol = 1e-12 unless stated.
#
# Interfaces these tests fix, where the plan names none:
# - levels are ordered finest first (h1 < h2 < h3 ...), as celik2008 Sec. 5.3;
# - `classify_sequence(h, φ; noise, formal_order, h_unit)` returns a NamedTuple with
#   `class` (:resolved, :oscillatory, :within_noise, :diverging), `s`, `p_fine`,
#   `p_coarse`, `p_used`, `capped`, `φ_o`, `e_d` (per level), `e_a`, `e_ext`, `gci`;
#   fields that do not apply are `nothing`;
# - `two_variable_error(; space, time)` takes the `classify_sequence` results of a grid
#   study (levels in m) at the smallest time step and a time study (levels in s) on the
#   finest grid, sharing level 1, or the time study's level `shared_level` (D018);
# - `measured_pair_error(two, rh, e_time)` adds a measured time error to Eq. (4)'s space term.
# - EB2c (i), the breakthrough's τ from `exit.csv`, and EB5b's "borrowed" label are tested
#   with W8b, in experiments/x1_report.jl, where that code lives.
using CO2CaptureAdsorptionModels
using ForwardDiff: ForwardDiff
using Test

const RT = 1.0e-12

"""
    rebuilt_stage_steps(duration::Real, max_dt::Real, first_dt::Real) -> Vector{Float64}

Mocca's step rule for one stage, rebuilt here from Mocca 27b7e6d
src/operation/schedule.jl:75-88 (not called: the function is internal): steps from
`first_dt` doubling while below `max_dt` and short of the end, then the rest in the fewest
equal steps no longer than `max_dt`.
"""
function rebuilt_stage_steps(duration::Real, max_dt::Real, first_dt::Real)
    steps = Float64[]
    t = 0.0
    h = min(first_dt, max_dt)
    while h < max_dt && t + h < duration - 1.0e-9
        push!(steps, h)
        t += h
        h = min(2h, max_dt)
    end
    rest = duration - t
    n = max(1, ceil(Int, rest / max_dt - 1.0e-9))
    append!(steps, fill(rest / n, n))
    return steps
end

# The base-case stages (s) and the X1 max_dt levels (s), finest first.
const BASE_STAGES = (15.0, 15.0, 30.0, 40.0)
const MAX_DT_LEVELS = (0.125, 0.25, 0.5, 1.0)
cycle_steps(max_dt::Real) = reduce(vcat, [rebuilt_stage_steps(d, max_dt, 0.05 * max_dt) for d in BASE_STAGES])

@testset "EB1: order and limit of f0 + C h^p for p = 1/2, 1, 2 at ratio 2 [celik2008, Eqs. (3)-(4)]" begin
    h = [0.25, 0.5, 1.0, 2.0]
    for p in (0.5, 1.0, 2.0)
        φ = 3.0 .+ 0.7 .* h .^ p
        order, s = apparent_order(h[1], h[2], h[3], φ[1], φ[2], φ[3])
        @test s == 1
        @test order ≈ p rtol = RT
        r21, _ = refinement_ratios(h[1], h[2], h[3])
        @test extrapolated_value(r21, order, φ[1], φ[2]) ≈ 3.0 rtol = RT
        # Four levels: the coarse triple gives the same order for an exact power law.
        result = classify_sequence(h, φ; noise = 0.0, formal_order = 2.0, h_unit = "m")
        @test result.p_coarse ≈ p rtol = RT
    end
end

@testset "EB1b: a non-constant refinement ratio; the order satisfies eca2019 Eq. (7); a non-converging iteration names its inputs [celik2008, Eq. (3b), U2; eca2019 Eq. (7), U1]" begin
    h = [1.0, 2.0, 3.0]   # r21 = 2, r32 = 1.5
    # rtol 1e-10: the fixed point stops at a relative change of 1e-12 (U2), and the limit
    # divides by r21^p - 1, which amplifies that by up to about 1/(r21^p - 1) ≈ 3 here.
    for p in (0.5, 1.0, 1.7)
        φ = 1.0 .+ 0.3 .* h .^ p
        order, s = apparent_order(h..., φ...)
        @test order ≈ p rtol = 1.0e-10
        r21, r32 = refinement_ratios(h...)
        @test extrapolated_value(r21, order, φ[1], φ[2]) ≈ 1.0 rtol = 1.0e-10
        # eca2019 Eq. (7), line 1, with λ2/λ1 = r21 and λ3/λ2 = r32.
        lhs = abs((φ[3] - φ[2]) / (φ[2] - φ[1]))
        @test lhs ≈ r21^order * (r32^order - 1) / (r21^order - 1) rtol = 1.0e-10
    end
    # With s = -1, r21 = 1.05 and r32 ≈ 95, the iteration map exceeds p everywhere
    # (g(p) ≈ 14.2 + 46 p), so the iterates grow until r^p overflows: U2 stops after 100
    # iterations with an error naming the inputs.
    message = try
        apparent_order(1.0, 1.05, 100.0, 1.0, 2.0, 1.5)
        ""
    catch error
        sprint(showerror, error)
    end
    @test occursin("did not converge", message) && occursin("1.05", message)
end

@testset "EB2: on Mocca's schedule with a constant error weight, the step measure gives order 1 and the limit exactly [X1 plan M32]" begin
    τ = [step_measure(cycle_steps(m)) for m in MAX_DT_LEVELS]
    # e = C Σ Δt² with a constant weight is C T τ exactly, T the cycle length.
    T = sum(BASE_STAGES)
    φ = [2.0 + 0.01 * sum(cycle_steps(m) .^ 2) for m in MAX_DT_LEVELS]
    @test φ ≈ 2.0 .+ 0.01 .* T .* τ rtol = RT
    order, _ = apparent_order(τ[1:3]..., φ[1:3]...)
    # rtol 1e-9: φ - 2 is about 1e-3 against φ ≈ 2, so the differences carry a relative
    # round-off of about 1e-13 / 1e-3 per level, amplified by the logarithms of Eq. (3).
    @test order ≈ 1.0 rtol = 1.0e-9
    r21, _ = refinement_ratios(τ[1:3]...)
    @test extrapolated_value(r21, order, φ[1], φ[2]) ≈ 2.0 rtol = 1.0e-9
end

@testset "EB2b: with a smooth varying weight the step measure gives an order closer to 1 than max_dt or the mean step [X1 plan M32]" begin
    weighted = function (m::Real)
        dt = cycle_steps(m)
        t = cumsum(dt)
        return 1.0e-3 * sum(dt .^ 2 .* (1 .+ 0.5 .* sin.(t ./ 10)))
    end
    φ = [weighted(m) for m in MAX_DT_LEVELS]
    measures = Dict(
        :time_weighted => [step_measure(cycle_steps(m)) for m in MAX_DT_LEVELS],
        :max_dt => collect(MAX_DT_LEVELS),
        :mean => [sum(cycle_steps(m)) / length(cycle_steps(m)) for m in MAX_DT_LEVELS],
    )
    miss = Dict(k => abs(first(apparent_order(h[1:3]..., φ[1:3]...)) - 1) for (k, h) in measures)
    @test miss[:time_weighted] < miss[:max_dt]
    @test miss[:time_weighted] < miss[:mean]
end

@testset "EB2c (bound): with k extra ministeps the actual step measure lies in (τ_sched - k Δt_max²/T, τ_sched] [W7 question 5; X1 plan M32]" begin
    dt = cycle_steps(0.125)
    T = sum(dt)
    lower, upper = step_measure_bounds(dt, 1, 0.125)
    @test upper == step_measure(dt)
    @test lower ≈ step_measure(dt) - 0.125^2 / T rtol = RT
    # One bulk step halved by a cut: inside the interval.
    k = findfirst(==(maximum(dt)), dt)
    cut = [dt[1:(k - 1)]; dt[k] / 2; dt[k] / 2; dt[(k + 1):end]]
    @test lower < step_measure(cut) <= upper
    # Three cuts, three extra ministeps.
    cuts = [dt[1:(k - 1)]; fill(dt[k] / 4, 4); dt[(k + 1):end]]
    lower3, _ = step_measure_bounds(dt, 3, 0.125)
    @test lower3 < step_measure(cuts) <= upper
    @test step_measure_bounds(dt, 0, 0.125) == (step_measure(dt), step_measure(dt))
end

@testset "EB3: a spreading front keeps its observed order below 1; an order above the formal 1 is capped [X1 plan M33; eca2019 A1]" begin
    h = [0.25, 0.5, 1.0, 2.0]
    # (i) f0 + C h^(1/2) + D h.
    φ = 1.0 .+ 0.2 .* sqrt.(h) .+ 0.1 .* h
    result = classify_sequence(h, φ; noise = 0.0, formal_order = 1.0, h_unit = "m")
    @test result.class == :resolved
    @test !result.capped
    @test result.p_used == result.p_fine
    @test result.p_fine ≈ log2((φ[3] - φ[2]) / (φ[2] - φ[1])) rtol = RT
    @test result.p_fine < 1
    # (ii) f0 + C h + D h², D large: the observed order exceeds 1 and is capped.
    φ = 1.0 .+ 0.2 .* h .+ 0.5 .* h .^ 2
    result = classify_sequence(h, φ; noise = 0.0, formal_order = 1.0, h_unit = "m")
    @test result.class == :resolved
    @test result.p_fine > 1
    @test result.capped && result.p_used == 1.0
    @test result.φ_o ≈ 2φ[1] - φ[2] rtol = RT
    @test result.e_d[1] ≈ φ[2] - φ[1] rtol = RT
    @test result.e_d ≈ φ .- result.φ_o rtol = RT
end

@testset "EB4: oscillating differences are oscillatory and growing or equal ones diverging, with no limit [celik2008, Eq. (3c); eca2019 U2; W7 question 2]" begin
    h = [1.0, 2.0, 4.0]
    oscillating = classify_sequence(h, [1.0, 1.1, 0.95]; noise = 0.0, formal_order = 1.0, h_unit = "m")
    @test oscillating.class == :oscillatory
    @test oscillating.s == -1
    @test oscillating.φ_o === nothing && oscillating.e_d === nothing
    # Finest first: the differences grow towards the fine end.
    growing = classify_sequence(h, [1.03, 1.01, 1.0]; noise = 0.0, formal_order = 1.0, h_unit = "m")
    @test growing.class == :diverging
    @test growing.φ_o === nothing && growing.p_fine === nothing
    equal = classify_sequence(h, [1.5, 1.25, 1.0]; noise = 0.0, formal_order = 1.0, h_unit = "m")
    @test equal.class == :diverging
    # Unequal ratios r21 = 1.5, r32 = 1.6: no positive order solves eca2019 Eq. (7) while
    # |ε32/ε21| ≤ ln 1.6 / ln 1.5 ≈ 1.159 (generalised rule, 2026-12-10). At 1.1 the
    # differences shrink towards the fine end, yet the triple is diverging; at 3 it is not.
    uneven = [1.0, 1.5, 2.4]
    @test classify_sequence(uneven, [0.0, 1.0, 2.1]; noise = 0.0, formal_order = 1.0, h_unit = "s").class == :diverging
    @test classify_sequence(uneven, [0.0, 1.0, 4.0]; noise = 0.0, formal_order = 1.0, h_unit = "s").class == :resolved
    # An oscillatory triple whose Eq. (3) iteration does not converge (the EB1b case) keeps
    # its class, with no order.
    stuck = classify_sequence([1.0, 1.05, 100.0], [1.0, 2.0, 1.5]; noise = 0.0, formal_order = 1.0, h_unit = "m")
    @test stuck.class == :oscillatory && stuck.p_fine === nothing
end

@testset "EB5: a difference within the solver noise floor, inclusive, leaves the order not determined [celik2008, U1]" begin
    h = [1.0, 2.0, 4.0]
    at_floor = classify_sequence(h, [0.0, 0.25, 1.0]; noise = 0.25, formal_order = 1.0, h_unit = "m")
    @test at_floor.class == :within_noise
    @test at_floor.p_fine === nothing && at_floor.φ_o === nothing
    above = classify_sequence(h, [0.0, nextfloat(0.25), 1.0]; noise = 0.25, formal_order = 1.0, h_unit = "m")
    @test above.class == :resolved
    zero_difference = classify_sequence(h, [0.5, 0.5, 1.0]; noise = 0.0, formal_order = 1.0, h_unit = "m")
    @test zero_difference.class == :within_noise
end

@testset "EB5b (flag): a sequence is flagged when its smallest difference is within the flag factor of the noise floor [W7 question 3]" begin
    @test near_noise_floor([0.0, 1.0, 3.0], 0.1; factor = 10)        # smallest difference 1.0 = 10 × 0.1
    @test !near_noise_floor([0.0, nextfloat(1.0), 3.0], 0.1; factor = 10)
    @test near_noise_floor([0.0, 2.0, 2.5], 0.1; factor = 10)        # the coarse difference counts too
end

@testset "EB6: the one-third check gives the smallest pair meeting atol/3, with an offset, or the miss [decision 1; X1 plan Sec. 2.7]" begin
    pairs = ["(50, 1 s)", "(100, 1/2 s)", "(200, 1/4 s)", "(400, 1/8 s)"]
    # Exact binary values: atol/3 = 0.25, and the third pair's error is exactly at it.
    errors = [0.75, 0.375, 0.25, 0.0625]
    atol = 0.75
    check = one_third_check(pairs, errors, atol)
    @test (check.met, check.pair, check.error) == (true, "(200, 1/4 s)", 0.25)
    # An offset adds to every pair's error (the D001 offset).
    check = one_third_check(pairs, errors, atol; offset = 0.125)
    @test (check.met, check.pair) == (true, "(400, 1/8 s)")
    # None meets it: the miss, with the finest pair's error.
    check = one_third_check(pairs, errors, 0.1)
    @test (check.met, check.pair, check.error) == (false, "(400, 1/8 s)", 0.0625)
    # Signed errors count by magnitude.
    @test one_third_check(pairs, -errors, atol).pair == "(200, 1/4 s)"
    # A lower-bound entry (bound = "lower") takes the same one-third limit on its atol (X1
    # plan default 12), so it has no case of its own here; W8b's EB24 passes one through.
end

@testset "EB7: inputs are refused with the value and its unit [julia-code rule]" begin
    good = [1.0, 2.0, 4.0]
    message = (f::Function) -> try
        f()
        ""
    catch error
        # Only a refusal counts: any other error gives "", which every check below fails.
        error isa ArgumentError ? sprint(showerror, error) : ""
    end
    @test occursin("three", message(() -> classify_sequence([1.0, 2.0], [1.0, 2.0]; noise = 0.0, formal_order = 1.0, h_unit = "s")))
    m = message(() -> classify_sequence([2.0, 1.0, 4.0], [1.0, 2.0, 3.0]; noise = 0.0, formal_order = 1.0, h_unit = "s"))
    @test occursin("2.0", m) && occursin(" s", m)
    @test message(() -> classify_sequence([1.0, 1.0, 4.0], [1.0, 2.0, 3.0]; noise = 0.0, formal_order = 1.0, h_unit = "m")) != ""
    @test occursin("NaN", message(() -> classify_sequence(good, [1.0, NaN, 3.0]; noise = 0.0, formal_order = 1.0, h_unit = "m")))
    @test occursin("-1.0", message(() -> classify_sequence([-1.0, 2.0, 4.0], [1.0, 2.0, 3.0]; noise = 0.0, formal_order = 1.0, h_unit = "m")))
    @test message(() -> classify_sequence(good, [1.0, 2.0, 3.0]; noise = -1.0, formal_order = 1.0, h_unit = "m")) != ""
    @test message(() -> step_measure(Float64[])) != ""
    @test message(() -> step_measure([0.1, -0.1])) != ""
end

@testset "EB8: type-stable and generic in the number type [julia-code rule]" begin
    @inferred apparent_order(1.0, 2.0, 4.0, 1.0, 1.5, 2.5)
    @inferred extrapolated_value(2.0, 1.0, 1.0, 1.5)
    @inferred step_measure([0.1, 0.2])
    # The limit moves one for one with f0, through the dual numbers of ForwardDiff.
    h = (0.25, 0.5, 1.0)
    limit = function (f0::Real)
        φ = map(x -> f0 + 0.7 * x^1.3, h)
        p, _ = apparent_order(h..., φ...)
        r21, _ = refinement_ratios(h...)
        return extrapolated_value(r21, p, φ[1], φ[2])
    end
    @test ForwardDiff.derivative(limit, 2.0) ≈ 1.0 rtol = RT
end

@testset "EB31: two studies sharing their finest point give φ_o from the signed Eq. (10) and a bar summing magnitudes; a cross term leaves c (h_k - h1)(τ_j - τ1) at a corner [eca2019, Eqs. (4), (8)-(10), A2 (b), U3 (a), U4]" begin
    f0, a, b = 1.0, 0.3, -0.2
    h, τ = [0.25, 0.5, 1.0], [0.125, 0.25, 0.5]
    for c in (0.0, 0.4)
        f = (hz::Real, ht::Real) -> f0 + a * hz + b * ht + c * hz * ht
        space = classify_sequence(h, [f(x, τ[1]) for x in h]; noise = 0.0, formal_order = 1.0, h_unit = "m")
        time = classify_sequence(τ, [f(h[1], t) for t in τ]; noise = 0.0, formal_order = 1.0, h_unit = "s")
        two = two_variable_error(; space, time)
        # rtol 1e-10: each study's limit divides by r^p - 1 = 1 after the fixed point of U2.
        φ_i = f(h[1], τ[1])
        # φ_ox from the time study on the finest grid, φ_ot from the grid study at the smallest step (A2 (b)).
        @test two.φ_ox ≈ f0 + a * h[1] rtol = 1.0e-10
        # The grid study at τ1 is f0 + b τ1 + (a + c τ1) h, linear in h: its limit is f0 + b τ1.
        @test two.φ_ot ≈ f0 + b * τ[1] rtol = 1.0e-10
        # The time study on h1 is f0 + a h1 + (b + c h1) τ: its limit is f0 + a h1.
        @test two.e_space ≈ φ_i - two.φ_ot rtol = 1.0e-10
        @test two.e_time ≈ φ_i - two.φ_ox rtol = 1.0e-10
        @test two.φ_o ≈ φ_i - (two.e_space + two.e_time) rtol = 1.0e-10
        @test two.bar ≈ abs(two.e_space) + abs(two.e_time) rtol = 1.0e-10
        c == 0 && @test two.φ_o ≈ f0 rtol = 1.0e-10
        # At a corner off both sequences: measured minus (φ_o + Eq. (4) at the corner).
        corner = pair_error(two, h[3] / h[1], τ[3] / τ[1])
        residual = f(h[3], τ[3]) - (two.φ_o + corner.e_d)
        @test residual ≈ c * (h[3] - h[1]) * (τ[3] - τ[1]) atol = 1.0e-12
        @test corner.bar ≈ abs(two.e_space) * h[3] / h[1] + abs(two.e_time) * τ[3] / τ[1] rtol = 1.0e-10
    end
    @test numerical_error_bar(0.1, -0.2, 0.05) ≈ 0.35 rtol = RT
    # The studies cannot be swapped: the grid study's levels are in m, the time study's in s.
    # Both studies share the value 1.0 at level 1, so only the units can refuse the swap.
    space = classify_sequence(h, [1.0 + 0.3 * (x - h[1]) for x in h]; noise = 0.0, formal_order = 1.0, h_unit = "m")
    time = classify_sequence(τ, [1.0 + 0.2 * (t - τ[1]) for t in τ]; noise = 0.0, formal_order = 1.0, h_unit = "s")
    @test two_variable_error(; space, time).φ_o isa Real
    @test_throws ArgumentError two_variable_error(; space = time, time = space)
end

@testset "EB37: a time study whose coarsest level is the grid study's finest point gives Eq. (10) there from its e_d at that level; the measured pair error adds e_time(τ_j) to Eq. (4)'s space term, leaving c (h_k - h1)(τ_j - τ_m) at a corner [eca2019, Eqs. (4), (8)-(10), Sec. 5.6, A2 (b), U4; D015; D018]" begin
    f0, a, b = 1.0, 0.3, -0.2
    h, τ = [0.25, 0.5, 1.0], [0.125, 0.25, 0.5]
    τ_m = τ[3]
    # f = f0 + a h + b τ + c h τ; both studies are linear, so p = 1 and the limits are exact.
    # Grid study at τ_m: f0 + b τ_m + (a + c τ_m) h, so φ_ot = f0 + b τ_m, e_space = (a + c τ_m) h1.
    # Time study on h1: f0 + a h1 + (b + c h1) τ, so φ_ox = f0 + a h1, e_time(τ_m) = (b + c h1) τ_m.
    # φ_o = φ_i - e_d = f0 - c h1 τ_m. With e_time(τ_j) = f(h1, τ_j) - φ_ox (D015), the corner
    # (h3, τ_j) leaves f(h3, τ_j) - φ_o - (a + c τ_m) h3 - (b + c h1) τ_j = c (h3 - h1)(τ_j - τ_m).
    for c in (0.0, 0.4)
        # One function for both studies, so the shared value f(h1, τ_m) is bit-identical.
        f = (hz::Real, ht::Real) -> f0 + a * hz + b * ht + c * hz * ht
        space = classify_sequence(h, [f(x, τ_m) for x in h]; noise = 0.0, formal_order = 1.0, h_unit = "m")
        time = classify_sequence(τ, [f(h[1], t) for t in τ]; noise = 0.0, formal_order = 1.0, h_unit = "s")
        @test space.φ[1] == time.φ[3]
        two = two_variable_error(; space, time, shared_level = 3)
        e_space, e_time = (a + c * τ_m) * h[1], (b + c * h[1]) * τ_m
        # rtol 1e-10: each study's limit divides by r^p - 1 = 1 after the fixed point of U2.
        @test two.φ_ox ≈ f0 + a * h[1] rtol = 1.0e-10
        @test two.φ_ot ≈ f0 + b * τ_m rtol = 1.0e-10
        @test two.e_space ≈ e_space rtol = 1.0e-10
        @test two.e_time ≈ e_time rtol = 1.0e-10
        @test two.e_d ≈ e_space + e_time rtol = 1.0e-10
        @test two.φ_o ≈ f0 - c * h[1] * τ_m rtol = 1.0e-10
        @test two.bar ≈ abs(e_space) + abs(e_time) rtol = 1.0e-10
        for τ_j in τ[1:2]
            pair = measured_pair_error(two, h[3] / h[1], f(h[1], τ_j) - two.φ_ox)
            residual = f(h[3], τ_j) - (two.φ_o + pair.e_d)
            # atol 1e-12: as EB31, round-off of the order-1 values left after the cancellation.
            @test residual ≈ c * (h[3] - h[1]) * (τ_j - τ_m) atol = 1.0e-12
        end
    end
    # Capped: g = f0 + a h + 0.2 τ + 0.4 τ²; the time order log2(ε32/ε21) ≈ 1.5 is capped at 1,
    # so with r21 = 2 and τ2 = 2 τ1, φ_ox = 2 g1 - g2 = f0 + a h1 - 0.4 τ1 τ2 and
    # e_time(τ_m) = g(h1, τ3) - φ_ox = 0.2 τ3 + 0.4 τ3² + 0.4 τ1 τ2. Extrapolating e_d[1] by
    # τ3/τ1 instead is off by 0.4 (τ3 - τ1)(τ3 - τ2).
    g = (hz::Real, ht::Real) -> f0 + a * hz + 0.2 * ht + 0.4 * ht^2
    space_g = classify_sequence(h, [g(x, τ_m) for x in h]; noise = 0.0, formal_order = 1.0, h_unit = "m")
    time_g = classify_sequence(τ, [g(h[1], t) for t in τ]; noise = 0.0, formal_order = 1.0, h_unit = "s")
    @test time_g.class == :resolved && time_g.capped && time_g.p_used == 1.0
    capped = two_variable_error(; space = space_g, time = time_g, shared_level = 3)
    # rtol 1e-10: as above, p_used = 1, so each limit divides by r21 - 1 = 1.
    @test capped.φ_ox ≈ f0 + a * h[1] - 0.4 * τ[1] * τ[2] rtol = 1.0e-10
    @test capped.e_time ≈ 0.2 * τ[3] + 0.4 * τ[3]^2 + 0.4 * τ[1] * τ[2] rtol = 1.0e-10
    @test capped.e_space ≈ a * h[1] rtol = 1.0e-10
    # Refusals name the level and, where the level exists, both values.
    message = (run::Function) -> try
        run()
        ""
    catch error
        # Only a refusal counts: any other error gives "", which every check below fails.
        error isa ArgumentError ? sprint(showerror, error) : ""
    end
    fc = (hz::Real, ht::Real) -> f0 + a * hz + b * ht + 0.4 * hz * ht
    space = classify_sequence(h, [fc(x, τ_m) for x in h]; noise = 0.0, formal_order = 1.0, h_unit = "m")
    time = classify_sequence(τ, [fc(h[1], t) for t in τ]; noise = 0.0, formal_order = 1.0, h_unit = "s")
    m = message(() -> two_variable_error(; space, time, shared_level = 1))
    @test occursin("level", m) && occursin("1", m) && occursin(string(space.φ[1]), m) && occursin(string(time.φ[1]), m)
    for k in (0, 4)
        m = message(() -> two_variable_error(; space, time, shared_level = k))
        @test occursin("level", m) && occursin(string(k), m)
    end
    # A grid study at τ1 shares time.φ[1], not the level-3 value.
    space_τ1 = classify_sequence(h, [fc(x, τ[1]) for x in h]; noise = 0.0, formal_order = 1.0, h_unit = "m")
    m = message(() -> two_variable_error(; space = space_τ1, time, shared_level = 3))
    @test occursin("level", m) && occursin("3", m) && occursin(string(space_τ1.φ[1]), m) && occursin(string(time.φ[3]), m)
    # Without shared_level, EB31's pair (sharing level 1) gives the fields of level 1.
    @test two_variable_error(; space = space_τ1, time) == two_variable_error(; space = space_τ1, time, shared_level = 1)
    # measured_pair_error on a hand-made result, whose own e_time and p_t must not enter.
    # rtol 1e-14: one power and two additions in Float64.
    made = (; e_space = 0.2, e_time = 0.3, p_x = 0.7, p_t = 2.0)
    e = measured_pair_error(made, 4.0, -0.05)
    @test e.e_d ≈ 0.2 * 4.0^0.7 - 0.05 rtol = 1.0e-14
    @test e.bar ≈ 0.2 * 4.0^0.7 + 0.05 rtol = 1.0e-14
    @inferred measured_pair_error(made, 4.0, -0.05)
    @test ForwardDiff.derivative(x -> measured_pair_error(made, 4.0, x).e_d, -0.05) ≈ 1.0 rtol = 1.0e-14
end

@testset "EB32: geometric per-cycle values give λ = ρ and δ_iter = |Δ|/|λ_ave - 1|, positive; a ratio above 2 is capped before averaging [celik2008, Eqs. (A1)-(A3), U5 (b), U6 (a), U7 (b)]" begin
    for ρ in (0.5, 0.95)
        # 15 cycles: the last change, 0.3 ρ^14 (≥ 1.8e-5 at ρ = 0.5), stays far above round-off of φ ≈ 2.
        # rtol 1e-9: each change carries a relative round-off of about 4e-16 / 1.8e-5 ≈ 2e-11.
        φ = [2.0 + 0.3 * ρ^n for n in 0:15]
        result = iteration_error(φ; window = 5)
        @test all(λ -> isapprox(λ, ρ; rtol = 1.0e-9), result.λ)
        @test result.λ_ave ≈ ρ rtol = 1.0e-9
        Δ = φ[end] - φ[end - 1]
        @test result.ε_iter ≈ Δ / (ρ - 1) rtol = 1.0e-9
        @test result.δ_iter ≈ abs(Δ) / abs(ρ - 1) rtol = 1.0e-9
        @test result.δ_iter > 0
    end
    # Changes 1, 1, 1, 3, 1, 0.5: ratios 1, 1, 3, 1/3, 0.5; the 3 is capped at 2 before
    # the average, and the ratios are reported uncapped.
    φ = cumsum([0.0, 1.0, 1.0, 1.0, 3.0, 1.0, 0.5])
    result = iteration_error(φ; window = 5)
    @test result.λ ≈ [1.0, 1.0, 3.0, 1 / 3, 0.5] rtol = RT
    @test result.λ_ave ≈ (1.0 + 1.0 + 2.0 + 1 / 3 + 0.5) / 5 rtol = RT
    # Eq. (A3) divides by λ_ave, not by the last ratio 0.5, which would give 1.
    @test result.δ_iter ≈ 0.5 / abs((1.0 + 1.0 + 2.0 + 1 / 3 + 0.5) / 5 - 1) rtol = RT
    # A last ratio of exactly 1 leaves Eq. (A1) undefined, not infinite; Eq. (A3) needs only λ_ave = 0.6.
    stalled = iteration_error(cumsum([0.0, 1.0, 0.5, 0.25, 0.125, 0.0625, 0.0625]); window = 5)
    @test stalled.ε_iter === nothing
    @test stalled.δ_iter ≈ 0.0625 / 0.4 rtol = RT
end

@testset "EB35: the iteration error passes when at most a tenth of the extrapolated relative error [celik2008, Sec. 8.1, U3]" begin
    @test iteration_error_small(0.1, 10.0, 0.1)          # δ/|φ1| = 0.01 = e_ext/10
    @test iteration_error_small(0.05, 10.0, 0.1)
    @test !iteration_error_small(0.2, 10.0, 0.1)
    @test iteration_error_small(-0.1, -10.0, 0.1)        # magnitudes
end

@testset "EB34: Celik Table 1, columns 1-3, against test/reference/celik2008.toml (V9 excluded) [celik2008, Sec. 11; Eqs. (2)-(7); A1, A3]" begin
    entries = Dict(e.id => e for e in load_reference(joinpath(@__DIR__, "reference", "celik2008.toml")))
    # Inputs from celik2008 Sec. 11.1-11.3 (typed from the spec, approved 2026-12-10);
    # h ∝ N^(-1/2) by Eq. (2) for grids over the same area, so only the ratios enter (A3).
    columns = (
        col1 = (N = (18_000, 8000, 4500), φ = (6.063, 5.972, 5.863)),
        col2 = (N = (18_000, 4500, 980), φ = (10.788, 10.725, 10.605)),
        col3 = (N = (18_000, 4500, 980), φ = (6.0042, 5.9624, 6.0909)),
    )
    ids = (
        col1 = ("v1-p-col1", "v2-phi-ext21-col1", "v3-ea21-col1", "v4-eext21-col1", "v5-gci21-col1"),
        col2 = ("v6-p-col2", "v7-phi-ext21-col2", "v8-ea21-col2", "v9-eext21-col2", "v10-gci21-col2"),
        col3 = ("v11-p-col3", "v12-phi-ext21-col3", "v13-ea21-col3", "v14-eext21-col3", "v15-gci21-col3"),
    )
    for name in keys(columns)
        (; N, φ) = columns[name]
        h = map(n -> n^-0.5, N)
        p, _ = apparent_order(h..., φ...)
        r21, _ = refinement_ratios(h...)
        φ_ext = extrapolated_value(r21, p, φ[1], φ[2])
        e_a = approximate_relative_error(φ[1], φ[2])
        results = (p, φ_ext, e_a, extrapolated_relative_error(φ_ext, φ[1]), gci_fine(e_a, r21, p))
        for (id, result) in zip(ids[name], results)
            check = reference_check(entries[id], result)
            if id == "v9-eext21-col2"
                @test check.status == REFERENCE_EXCLUDED
            else
                @test check.status == REFERENCE_PASS
            end
        end
    end
end
