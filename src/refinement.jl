# Refinement analysis of X1 (W7): the observed order, the extrapolated limit and the
# error estimates of a sequence of grid or step levels, the combination of a grid and a
# time study, and the distance of a plain-cycle run from its cyclic steady state.
# From celik2008 (Eqs. (3)-(7), (A1)-(A3)) and eca2019 (Eqs. (4), (6)-(10)), with the
# project choices of the X1 plan (M32-M34) and the W7 plan's questions 1-5
# (docs/plans/haghpanah2013-reproduction-x1-refinement.md). Levels are ordered finest
# first: h1 < h2 < h3 (celik2008 Sec. 5.3). A level measure h is a cell size (m) or a
# step measure (s); only ratios of h enter, so its unit is carried for messages only.

"""
    ORDER_TOLERANCE -> Float64, ORDER_MAX_ITERATIONS -> Int

The stopping rule of the fixed-point iteration for Eq. (3): stop when
|p_{k+1} - p_k| ≤ 10⁻¹² |p_k|; raise an error naming the inputs after 100 iterations.
A numerical tolerance, not physical.

Ref: [celik2008, U2]; [eca2019, U1]
"""
const ORDER_TOLERANCE = 1.0e-12
const ORDER_MAX_ITERATIONS = 100

"""
    GCI_FACTOR -> Float64

The coefficient 1.25 printed in Eq. (7).

Ref: [celik2008, Eq. (7)]
"""
const GCI_FACTOR = 1.25

"""
    LAMBDA_LIMIT -> Float64

The limiter on each ratio of successive changes before it enters λ_ave: |λ| < 2, applied
as a cap at 2 on each λ_i (U5 (b)).

Ref: [celik2008, Sec. 8.1; U5]
"""
const LAMBDA_LIMIT = 2.0

"""
    ITERATION_ERROR_FACTOR -> Float64

"at least one order of magnitude smaller": the factor 10 between the discretisation
error estimate and the iteration error.

Ref: [celik2008, Sec. 8.1; U3]
"""
const ITERATION_ERROR_FACTOR = 10.0

"""
    ATOL_DIVISOR -> Int

The error at a grid and step pair must not exceed atol / 3, a third of a reference
entry's atol (decision 1 of docs/plans/haghpanah2013-reproduction.md). A project rule,
not from a paper; written as a divisor so that atol / 3 is a single rounding.
"""
const ATOL_DIVISOR = 3

"""
    refinement_ratios(h1::Real, h2::Real, h3::Real) -> Tuple{Real, Real}

The refinement ratios r21 = h2/h1 and r32 = h3/h2 of three levels, finest first, with h
in any unit (m or s). Requires 0 < h1 < h2 < h3.

Ref: [celik2008, Sec. 5.3]
"""
function refinement_ratios(h1::Real, h2::Real, h3::Real)
    (0 < h1 < h2 < h3) || throw(ArgumentError("levels must satisfy 0 < h1 < h2 < h3, got $h1, $h2, $h3"))
    return (h2 / h1, h3 / h2)
end

"""
    refinement_differences(φ1::Real, φ2::Real, φ3::Real) -> Tuple{Real, Real}

The differences ε21 = φ2 - φ1 and ε32 = φ3 - φ2 between the solutions on three levels,
finest first, in the unit of φ.

Ref: [celik2008, Sec. 5.3]
"""
refinement_differences(φ1::Real, φ2::Real, φ3::Real) = (φ2 - φ1, φ3 - φ2)

"""
    apparent_order(h1::Real, h2::Real, h3::Real, φ1::Real, φ2::Real, φ3::Real) -> Tuple{Real, Int}

The apparent order p of three levels, finest first, and s = sgn(ε32/ε21), by fixed-point
iteration of Eq. (3a) with q(p) of Eq. (3b), from the first term (q = 0), until
|p_{k+1} - p_k| ≤ 10⁻¹² |p_k| (U2). An error names the inputs if that is not reached in
100 iterations, or if a difference is zero. For s = +1, where ln|ε32/ε21| + q(p) ≥ 0 at
the fixed point, the order so found also solves eca2019 Eq. (7), line 1; otherwise
Celik's outer absolute value returns the order of the mirrored equation, a case
`classify_sequence` handles by its diverging rule. Levels h in any one unit (only the
dimensionless ratios enter); φ in any one unit; p dimensionless.

Ref: [celik2008, Eqs. (3a)-(3c); U2]; [eca2019, Eq. (7); U1]
"""
function apparent_order(h1::Real, h2::Real, h3::Real, φ1::Real, φ2::Real, φ3::Real)
    r21, r32 = refinement_ratios(h1, h2, h3)
    ε21, ε32 = refinement_differences(φ1, φ2, φ3)
    inputs = "h = ($h1, $h2, $h3), φ = ($φ1, $φ2, $φ3)"
    (ε21 != 0 && ε32 != 0) || throw(ArgumentError("apparent order undefined for a zero difference: $inputs"))
    s = Int(sign(ε32 / ε21))
    logratio = log(abs(ε32 / ε21))
    p = abs(logratio) / log(r21)
    for _ in 1:ORDER_MAX_ITERATIONS
        q = log((r21^p - s) / (r32^p - s))
        next = abs(logratio + q) / log(r21)
        if abs(next - p) <= ORDER_TOLERANCE * abs(p)
            return (next, s)
        end
        p = next
    end
    throw(ArgumentError("Eq. (3) did not converge in $ORDER_MAX_ITERATIONS iterations (celik2008 U2): $inputs"))
end

"""
    extrapolated_value(r21::Real, p::Real, φ1::Real, φ2::Real) -> Real

The extrapolated value φ_ext^21 = (r21^p φ1 - φ2)/(r21^p - 1), in the unit of φ, from the
dimensionless r21 and p and the solutions φ1, φ2 (unit of φ).

Ref: [celik2008, Eq. (4)]
"""
extrapolated_value(r21::Real, p::Real, φ1::Real, φ2::Real) = (r21^p * φ1 - φ2) / (r21^p - 1)

"""
    approximate_relative_error(φ1::Real, φ2::Real) -> Real

e_a^21 = |(φ1 - φ2)/φ1|, dimensionless, from φ1 and φ2 in the unit of φ.

Ref: [celik2008, Eq. (5)]
"""
approximate_relative_error(φ1::Real, φ2::Real) = abs((φ1 - φ2) / φ1)

"""
    extrapolated_relative_error(φ_ext::Real, φ1::Real) -> Real

e_ext^21 = |(φ_ext - φ1)/φ_ext|, dimensionless, from φ_ext and φ1 in the unit of φ, with
φ_ext^21 of Eq. (4) in place of the printed φ_ext^12 (A1).

Ref: [celik2008, Eq. (6); A1]
"""
extrapolated_relative_error(φ_ext::Real, φ1::Real) = abs((φ_ext - φ1) / φ_ext)

"""
    gci_fine(e_a::Real, r21::Real, p::Real) -> Real

GCI_fine^21 = 1.25 e_a^21/(r21^p - 1), dimensionless (relative, as e_a^21 is), from the
dimensionless e_a, r21 and p.

Ref: [celik2008, Eq. (7)]
"""
gci_fine(e_a::Real, r21::Real, p::Real) = GCI_FACTOR * e_a / (r21^p - 1)

"""
    discretisation_error(φk::Real, φo::Real) -> Real

The discretisation error e_d(φ_k) = φ_k - φ_o of the solution on a level, in the unit of
φ, at any level once φ_o is known (W7 question 1 (a); at a fourth level outside the fine
triple an extension, logged in docs/deviations.md).

Ref: [eca2019, Eq. (4); Sec. 5.6]
"""
discretisation_error(φk::Real, φo::Real) = φk - φo

"""
    triple_class(ε21::Real, ε32::Real, noise::Real, r21::Real, r32::Real) -> Symbol

The class of a triple from its differences ε21, ε32 and the noise floor (all in the unit
of φ) and its dimensionless refinement ratios: `:within_noise` if either difference is
at most `noise` in magnitude (celik2008 U1, inclusive); else `:oscillatory` if s = -1
(celik2008 Eq. (3c)); else `:diverging` if |ε32/ε21| ≤ ln r32 / ln r21, where for s = +1
eca2019 Eq. (7) has no positive order (its right-hand side tends to ln r32 / ln r21 as
p → 0); with a constant ratio this is |ε21| ≥ |ε32|, differences that do not shrink
towards the fine end (W7 question 2 (a), generalised 2026-12-10; a project rule,
D014); else `:resolved`.

Ref: [celik2008, Eq. (3c); U1]; [eca2019, Eq. (7)]
"""
function triple_class(ε21::Real, ε32::Real, noise::Real, r21::Real, r32::Real)
    (abs(ε21) <= noise || abs(ε32) <= noise) && return :within_noise
    sign(ε32 / ε21) < 0 && return :oscillatory
    abs(ε32 / ε21) <= log(r32) / log(r21) && return :diverging
    return :resolved
end

"""
    check_levels(h::AbstractVector{<:Real}, φ::AbstractVector{<:Real}, noise::Real, h_unit::AbstractString) -> Nothing

Refuse, naming the value and its unit, fewer than three levels, levels not strictly
increasing from the finest, a non-positive or non-finite level, a non-finite value, or a
negative or non-finite noise floor.
"""
function check_levels(h::AbstractVector{<:Real}, φ::AbstractVector{<:Real}, noise::Real, h_unit::AbstractString)
    length(h) >= 3 || throw(ArgumentError("a refinement sequence needs at least three levels, got $(length(h))"))
    length(φ) == length(h) || throw(ArgumentError("$(length(h)) levels but $(length(φ)) values"))
    for x in h
        (isfinite(x) && x > 0) || throw(ArgumentError("level $x $h_unit must be positive and finite"))
    end
    for k in 2:length(h)
        h[k] > h[k - 1] ||
            throw(ArgumentError("levels must increase from the finest, got $(h[k - 1]) $h_unit then $(h[k]) $h_unit"))
    end
    for value in φ
        isfinite(value) || throw(ArgumentError("value $value is not finite"))
    end
    (isfinite(noise) && noise >= 0) || throw(ArgumentError("noise floor $noise must be non-negative and finite"))
    return nothing
end

"""
    classify_sequence(h::AbstractVector{<:Real}, φ::AbstractVector{<:Real}; noise::Real, formal_order::Real, h_unit::AbstractString) -> NamedTuple

Classify a sequence of at least three levels h (finest first, in `h_unit`, m or s) with
solutions φ, and estimate its limit and errors from the fine triple (levels 1-3):
- `class`: `:within_noise`, `:oscillatory`, `:diverging` or `:resolved` (`triple_class`,
  with the solver part of the noise floor `noise`, in the unit of φ);
- `s`, and `p_fine`, the apparent order of the fine triple (Eq. (3)), for `:resolved`
  and `:oscillatory`; `p_coarse`, that of levels 2-4 if there is a fourth level and its
  triple is resolved;
- for `:resolved` only: `p_used`, the observed order, capped at `formal_order` where it
  exceeds it (`capped`, M33); `φ_o`, the extrapolated value at `p_used` (Eq. (4));
  `e_d`, the error φ_k - φ_o at every level (eca2019 Eq. (4), W7 question 1 (a));
  `e_a`, `e_ext` and `gci` (Eqs. (5)-(7)) at `p_used`;
- `φ`, the values as given, and `h_unit`.
A triple classed `:oscillatory` whose Eq. (3) iteration does not converge keeps its class
with `p_fine = nothing`.
Fields that do not apply are `nothing`. No order is computed for `:within_noise` or
`:diverging`, and no limit for any class but `:resolved`.

Ref: [celik2008, Eqs. (3)-(7); U1, U2]; [eca2019, Eq. (4); A1; U2]
"""
function classify_sequence(
        h::AbstractVector{<:Real}, φ::AbstractVector{<:Real}; noise::Real, formal_order::Real, h_unit::AbstractString,
    )
    check_levels(h, φ, noise, h_unit)
    ε21, ε32 = refinement_differences(φ[1], φ[2], φ[3])
    class = triple_class(ε21, ε32, noise, refinement_ratios(h[1:3]...)...)
    p_coarse = nothing
    if length(h) >= 4
        c21, c32 = refinement_differences(φ[2], φ[3], φ[4])
        triple_class(c21, c32, noise, refinement_ratios(h[2:4]...)...) == :resolved &&
            (p_coarse = first(apparent_order(h[2:4]..., φ[2:4]...)))
    end
    none = (; s = nothing, p_fine = nothing, p_used = nothing, capped = false, φ_o = nothing, e_d = nothing, e_a = nothing, e_ext = nothing, gci = nothing)
    values = collect(φ)
    class in (:within_noise, :diverging) && return (; class, none..., p_coarse, φ = values, h_unit = String(h_unit))
    if class == :oscillatory
        # The order is reported, not used for a limit; a fixed point that does not converge
        # (U2) leaves it undetermined, not the class.
        s = -1
        p_fine = try
            first(apparent_order(h[1:3]..., φ[1:3]...))
        catch error
            error isa ArgumentError || rethrow()
            nothing
        end
        return (; class, none..., s, p_fine, p_coarse, φ = values, h_unit = String(h_unit))
    end
    p_fine, s = apparent_order(h[1:3]..., φ[1:3]...)
    capped = p_fine > formal_order
    p_used = capped ? oftype(p_fine, formal_order) : p_fine
    r21, _ = refinement_ratios(h[1:3]...)
    φ_o = extrapolated_value(r21, p_used, φ[1], φ[2])
    e_a = approximate_relative_error(φ[1], φ[2])
    return (;
        class, s, p_fine, p_used, capped, φ_o, e_d = [discretisation_error(x, φ_o) for x in φ], e_a,
        e_ext = extrapolated_relative_error(φ_o, φ[1]), gci = gci_fine(e_a, r21, p_used), p_coarse, φ = values,
        h_unit = String(h_unit),
    )
end

"""
    near_noise_floor(φ::AbstractVector{<:Real}, floor::Real; factor::Real) -> Bool

Whether the smallest difference between neighbouring levels of φ is at most `factor`
times the noise `floor` (in the unit of φ): the flag on a sequence that borrows its
solver floor (W7 question 3; the factor 10 of the approved test list). A project rule,
not from a paper; it triggers a measurement and changes no result.
"""
function near_noise_floor(φ::AbstractVector{<:Real}, floor::Real; factor::Real)
    return minimum(abs, diff(φ)) <= factor * floor
end

"""
    step_measure(Δt::AbstractVector{<:Real}) -> Real

The time-weighted step τ = Σ Δt_i² / Σ Δt_i (s) of the step lengths Δt (s): the equal
step that gives the same first-order error when the error weight varies slowly (X1 plan
M32, a project choice logged in docs/deviations.md).
"""
function step_measure(Δt::AbstractVector{<:Real})
    isempty(Δt) && throw(ArgumentError("no steps"))
    for x in Δt
        (isfinite(x) && x > 0) || throw(ArgumentError("step $x s must be positive and finite"))
    end
    return sum(x -> x^2, Δt) / sum(Δt)
end

"""
    step_measure_bounds(Δt::AbstractVector{<:Real}, k::Integer, Δt_max::Real) -> Tuple{Real, Real}

The interval (τ_sched - k Δt_max²/T, τ_sched] (s) that holds the step measure of the
actual steps of a cycle scheduled as Δt (s), of length T, in which k ≥ 0 extra ministeps
were taken: a cut replaces one step of at most Δt_max (s) by shorter pieces, lowering
Σ Δt_i² by less than Δt_max² per extra ministep (W7 question 5). For k = 0 both ends are
τ_sched.
"""
function step_measure_bounds(Δt::AbstractVector{<:Real}, k::Integer, Δt_max::Real)
    k >= 0 || throw(ArgumentError("extra ministeps $k must be non-negative"))
    τ = step_measure(Δt)
    return (τ - k * Δt_max^2 / sum(Δt), τ)
end

"""
    two_variable_error(; space::NamedTuple, time::NamedTuple, shared_level::Integer = 1) -> NamedTuple

The discretisation error of the point shared by a grid study at the time step τ_m
(`space`, level 1 its finest grid) and a time study on the finest grid (`time`), both
`classify_sequence` results, where the shared point is the time study's level
`shared_level` (1, its finest step, by default, U3 (a); the coarsest of a fine time set,
whose step is τ_m, D018): `φ_ox`, the time study's extrapolated value, and `φ_ot`, the
grid study's (A2 (b)); `e_time = φ_i - φ_ox`, the time study's error at that level
(Sec. 5.6), and `e_space = φ_i - φ_ot`; `e_d`, their signed sum (Eq. (10)); `φ_o = φ_i - e_d`;
`bar`, the sum of their magnitudes (U4); `p_x`, `p_t`, the orders used. Both studies must
be `:resolved` and share the value φ_i; the grid study's levels must be in m and the time
study's in s, so that the two cannot be swapped. Values in the unit of φ.

Ref: [eca2019, Eqs. (4), (8)-(10); Sec. 5.6; A2, U3, U4; D018]
"""
function two_variable_error(; space::NamedTuple, time::NamedTuple, shared_level::Integer = 1)
    (space.h_unit == "m" && time.h_unit == "s") ||
        throw(ArgumentError("space study levels must be in m and time study levels in s, got $(space.h_unit) and $(time.h_unit)"))
    (space.class == :resolved && time.class == :resolved) ||
        throw(ArgumentError("both studies must be resolved, got $(space.class) and $(time.class)"))
    k = shared_level
    1 <= k <= length(time.φ) ||
        throw(ArgumentError("shared level $k is outside the time study's levels 1 to $(length(time.φ))"))
    φ_i = space.φ[1]
    φ_i == time.φ[k] ||
        throw(ArgumentError("the studies do not share a point: grid study level 1 has $φ_i and time study level $k has $(time.φ[k])"))
    e_space, e_time = space.e_d[1], time.e_d[k]
    e_d = e_space + e_time
    return (;
        φ_ox = time.φ_o, φ_ot = space.φ_o, e_space, e_time, e_d, φ_o = φ_i - e_d,
        bar = abs(e_space) + abs(e_time), p_x = space.p_used, p_t = time.p_used,
    )
end

"""
    pair_error(two::NamedTuple, rh::Real, rτ::Real) -> NamedTuple

The error of Eq. (4) at a grid and step pair off both sequences, from a
`two_variable_error` result: with rh = h_k/h_1 and rτ = τ_j/τ_1 (dimensionless),
`e_d = e_space rh^p_x + e_time rτ^p_t` (signed) and `bar = |e_space| rh^p_x + |e_time| rτ^p_t`.

Ref: [eca2019, Eq. (4); U4]
"""
function pair_error(two::NamedTuple, rh::Real, rτ::Real)
    space, time = rh^two.p_x, rτ^two.p_t
    return (; e_d = two.e_space * space + two.e_time * time, bar = abs(two.e_space) * space + abs(two.e_time) * time)
end

"""
    measured_pair_error(two::NamedTuple, rh::Real, e_time::Real) -> NamedTuple

The error at a grid and step pair from a `two_variable_error` result with the time error
measured at the pair's step, e_time(τ_j) = φ(h_1, τ_j) - φ_ox (D015; D018), in place of
Eq. (4)'s time term: with rh = h_k/h_1 (dimensionless), `e_d = e_space rh^p_x + e_time`
(signed) and `bar = |e_space| rh^p_x + |e_time|`. `e_time` and the results in the unit of φ.

Ref: [eca2019, Eq. (4); U4; D015; D018]
"""
function measured_pair_error(two::NamedTuple, rh::Real, e_time::Real)
    space = rh^two.p_x
    return (; e_d = two.e_space * space + e_time, bar = abs(two.e_space) * space + abs(e_time))
end

"""
    numerical_error_bar(e_x::Real, e_t::Real, e_it::Real) -> Real

The error bar |e_x| + |e_t| + |e_it| of the space, time and iterative errors, summed in
magnitude, not as a root sum of squares (Sec. 5.12, U4). All in the unit of φ.

Ref: [eca2019, Sec. 5.12; U4]
"""
numerical_error_bar(e_x::Real, e_t::Real, e_it::Real) = abs(e_x) + abs(e_t) + abs(e_it)

"""
    iteration_error(φ_iter::AbstractVector{<:Real}; window::Integer) -> NamedTuple

The distance of a plain-cycle run from its cyclic steady state, from the per-cycle values
φ_iter of one observable (cycle order, the last the cycle read, n + 1): `λ`, the ratios
|φ^{j} - φ^{j-1}| / |φ^{j-1} - φ^{j-2}| of the last `window` cycles (Eq. (A2), A4 (b),
A5 (a), reported uncapped); `λ_ave`, their mean with each capped at 2 (U5 (b));
`ε_iter = (φ^{n+1} - φ^n)/(λ_n - 1)` with λ_n the last ratio (Eq. (A1)); and
`δ_iter = |φ^{n+1} - φ^n| / |λ_ave - 1|` (Eq. (A3) with the norm of the change as its
numerator, U7 (b); its magnitude, U6 (a)).
`ε_iter` is `nothing` where a ratio is undefined (a zero change) or λ_n is 1, and `δ_iter`
where a ratio is undefined or λ_ave is 1. Values in the unit of φ_iter.

Ref: [celik2008, Eqs. (A1)-(A3); A4, A5, U5, U6, U7]
"""
function iteration_error(φ_iter::AbstractVector{<:Real}; window::Integer)
    window >= 1 || throw(ArgumentError("window $window must be at least one cycle"))
    length(φ_iter) >= window + 2 || throw(ArgumentError("$(length(φ_iter)) cycles are too few for $window ratios"))
    Δ = diff(φ_iter)
    changes = Δ[(end - window):end]
    λ = [abs(changes[j]) / abs(changes[j - 1]) for j in 2:length(changes)]
    λ_ave = sum(x -> min(x, LAMBDA_LIMIT), λ) / length(λ)
    ratios_defined = all(isfinite, λ)
    ε_iter = ratios_defined && last(λ) != 1 ? last(Δ) / (last(λ) - 1) : nothing
    δ_iter = ratios_defined && λ_ave != 1 ? abs(last(Δ)) / abs(λ_ave - 1) : nothing
    return (; λ, λ_ave, ε_iter, δ_iter)
end

"""
    iteration_error_small(δ_iter::Real, φ1::Real, e_ext::Real) -> Bool

Whether |δ_iter|/|φ1| is at most e_ext^21 / 10: the iteration error at least one order
of magnitude below the discretisation error, on the finest grid (U3). δ_iter and φ1 in
the unit of φ; e_ext dimensionless.

Ref: [celik2008, Sec. 8.1; U3]
"""
iteration_error_small(δ_iter::Real, φ1::Real, e_ext::Real) = abs(δ_iter) / abs(φ1) <= e_ext / ITERATION_ERROR_FACTOR

"""
    one_third_check(pairs::AbstractVector, errors::AbstractVector{<:Real}, atol::Real; offset::Real = 0) -> NamedTuple

The first of `pairs` (ordered from the cheapest) whose error magnitude plus |offset| is
at most atol / `ATOL_DIVISOR` (decision 1, a project rule): `(; met = true, pair, error)`;
if none is, `(; met = false, pair, error)` of the last (finest) pair. `errors`, `atol`
and `offset` (the D001 offset where it applies, X1 plan Sec. 2.7) in the entry's unit.
"""
function one_third_check(pairs::AbstractVector, errors::AbstractVector{<:Real}, atol::Real; offset::Real = 0)
    length(pairs) == length(errors) || throw(ArgumentError("$(length(pairs)) pairs but $(length(errors)) errors"))
    isempty(pairs) && throw(ArgumentError("no pairs to check"))
    for (pair, error) in zip(pairs, errors)
        abs(error) + abs(offset) <= atol / ATOL_DIVISOR && return (; met = true, pair, error)
    end
    return (; met = false, pair = last(pairs), error = last(errors))
end
