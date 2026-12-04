# Analysis X2c of the haghpanah2013 case: the stoichiometric time of the breakthrough of
# spec Sec. 7.1 for the readings of the capacity basis (E1), and the bounds on the CO2
# retained over the whole V2 exit curve that the V2 entries give under J3 and J4, from
# docs/derivations/haghpanah2013-x2c-front-time.md. Closed forms of the spec's equations
# and exact sums over step functions only; nothing is simulated and Mocca is not called.
# Symbols are those of the X2b derivation, Sec. 8. Test list:
# docs/plans/haghpanah2013-reproduction-x2c-tests.md.

"""
    DIMENSIONLESS -> String

The unit printed after a dimensionless value in the errors of X2c, as X2b prints it.
"""
const DIMENSIONLESS = "(dimensionless)"

"""
    capacity_basis_factor(c::ColumnParameters, basis::Symbol) -> Real

The factor χ of the capacity basis `basis` (default D1 of the test list), by which the
loading ρ_s q̂* of Eq. (37) on the E1 (a) basis is multiplied in (X2c-5):
- `:particle`: χ = 1, loadings per m³ of particle (E1 (a)), 1;
- `:double_voidage`: χ = 1 - ε, the (1 - ε) of Eq. (A.2) applied again, 1;
- `:bulk_density`: χ = 1/(1 - ε), ρ_s read as the bed density, 1;
- `:no_density`: χ = 1/ρ_s, in m³ kg⁻¹, so that χ q* is the loading per kg taken as
  mol m⁻³ (the check reading of D1).

ε (1) and ρ_s (kg m⁻³) are those of the column `c`. Any other symbol is refused, naming it.
Ref: [haghpanah2013, E1; Eq. (A.2); Table 3]; derivation Sec. 4, (X2c-5)
"""
function capacity_basis_factor(c::ColumnParameters, basis::Symbol)
    basis === :particle && return one(c.ε)
    basis === :double_voidage && return 1 - c.ε
    basis === :bulk_density && return 1 / (1 - c.ε)
    basis === :no_density && return 1 / c.ρ_s
    throw(
        ArgumentError(
            "unknown capacity basis $(repr(basis)); the bases are :particle, :double_voidage, :bulk_density and :no_density (test list, default D1)",
        ),
    )
end

"""
    stoichiometric_time(o::OperatingParameters, c::ColumnParameters, iso::Haghpanah2013Isotherm, P::Real; basis::Symbol) -> Real

The stoichiometric time Θ_P(P) of (X2c-5), 1 (in units of τ): the CO2 that the column,
held uniformly at the feed state at the pressure `P` (Pa, positive), holds in its gas and
on the adsorbent, in units of the CO2 fed per unit of τ,

    Θ_P(P) = P/P_H + ((1 - ε)/ε) χ q*_CO2/(y_feed c_0),

with q*_CO2 (mol m⁻³ of particle, E1 (a)) of `q_star(iso, (y_feed P/(R T_feed),
(1 - y_feed) P/(R T_feed)), T_feed)`, competitive through both components (Eq. (37),
with Eqs. (38), (39)), c_0 = P_H/(R T_feed) (mol m⁻³, Table 3 rules), and χ =
`capacity_basis_factor(c, basis)`. P_H (Pa) and y_feed (1, positive) are those of `o`;
T_feed (K), R (Pa m³ mol⁻¹ K⁻¹) and ε (1) those of `c`. Ideal gas (Eq. (54)), at the
final state of the breakthrough: y = y_feed and T = T_feed everywhere, q = q* (derivation
Sec. 4). q_s,0 cancels (derivation Sec. 3.4) and is not an argument. Refuses P ≤ 0,
y_feed = 0, and an isotherm whose R differs from the column's: the stoichiometric time
and Eq. (38) use the one R of Table 3 (decision 3). `iso` must be built with the column's
ρ_s (`haghpanah2013_isotherm` of the same parameters), so that q* is ρ_s q̂* of E1 (a)
and the `:no_density` reading gives the loading per kg; `Haghpanah2013Isotherm` does not
store ρ_s, so this cannot be checked here.
Ref: [haghpanah2013, Eqs. (A.2), (1), (37)-(39), (54); SI Table 1; Sec. 6.4; Tables 2, 3;
E1; Sec. 7.1 feed rows; Sec. 8.4]; derivation (X2c-5)
"""
function stoichiometric_time(
        o::OperatingParameters, c::ColumnParameters, iso::Haghpanah2013Isotherm, P::Real; basis::Symbol,
    )
    require_positive(:P, P, "Pa")
    require_positive(:y_feed, o.y_feed, DIMENSIONLESS)
    c.R == iso.R || throw(
        ArgumentError(
            "the column's R = $(c.R) Pa m³ mol⁻¹ K⁻¹ differs from the isotherm's R = $(iso.R) Pa m³ mol⁻¹ K⁻¹; the stoichiometric time and Eq. (38) use the one R of Table 3 (decision 3)",
        ),
    )
    χ = capacity_basis_factor(c, basis)
    RT = c.R * c.T_feed
    c_0 = o.P_H / RT
    q_CO2 = q_star(iso, (o.y_feed * P / RT, (1 - o.y_feed) * P / RT), c.T_feed)[1]
    return P / o.P_H + (1 - c.ε) / c.ε * χ * q_CO2 / (o.y_feed * c_0)
end

"""
    final_inventory_bounds(o::OperatingParameters, c::ColumnParameters, iso::Haghpanah2013Isotherm, r_f::Real; basis::Symbol) -> NTuple{2, Real}

The interval (Θ_P(P_H), Θ_P(r_f P_H)) of (X2c-6), 1, that contains the final inventory
Θ_f, with Θ_P of `stoichiometric_time` (arguments and units as there). `r_f` (1) is the
final exit velocity, which equals P_in,f/P_H by (X2c-7), so that the pressure of the final
state runs from P_H at the exit to r_f P_H at the inlet. Refuses r_f < 1, which no Darcy
group β ≥ 0 gives by (X2b-1).
Ref: derivation Sec. 4, (X2c-6), (X2c-7)
"""
function final_inventory_bounds(
        o::OperatingParameters, c::ColumnParameters, iso::Haghpanah2013Isotherm, r_f::Real; basis::Symbol,
    )
    r_f >= 1 || throw(
        ArgumentError(
            "the final exit velocity r_f must be at least 1, got r_f = $r_f $DIMENSIONLESS; no Darcy group β ≥ 0 gives a lower value by (X2b-1)",
        ),
    )
    return (stoichiometric_time(o, c, iso, o.P_H; basis), stoichiometric_time(o, c, iso, r_f * o.P_H; basis))
end

"""
    flow_ratio_bounds(V_v::Real, a_v::Real, V_T::Real, a_T::Real) -> NTuple{2, Real}

The interval ((V_v - a_v)/(V_T + a_T), (V_v + a_v)/(V_T - a_T)), 1, of the exit molar
flow g = v̄/T̄ at Z = 1 (at P̄ = 1), from a reading `V_v` of v/v_0 with tolerance `a_v`
and a reading `V_T` of T/T_0 with tolerance `a_T` at the same τ (all 1). Refuses a
negative tolerance, and a_T ≥ V_T.
Ref: derivation Secs. 5.2, 5.3
"""
function flow_ratio_bounds(V_v::Real, a_v::Real, V_T::Real, a_T::Real)
    require_nonnegative(:a_v, a_v, DIMENSIONLESS)
    require_nonnegative(:a_T, a_T, DIMENSIONLESS)
    a_T < V_T || throw(
        ArgumentError("the tolerance a_T = $a_T $DIMENSIONLESS must lie below the reading V_T = $V_T $DIMENSIONLESS of T/T0"),
    )
    return ((V_v - a_v) / (V_T + a_T), (V_v + a_v) / (V_T - a_T))
end

"""
    require_ordered(name::AbstractString, interval::NTuple{2, Real}) -> NTuple{2, Real}

`interval`, or an `ArgumentError` naming `name` and both ends (1) if its lower end lies
above its upper end.
"""
function require_ordered(name::AbstractString, interval::NTuple{2, Real})
    lo, hi = interval
    lo <= hi || throw(
        ArgumentError("the interval $name must have its ends in order, got ($lo $DIMENSIONLESS, $hi $DIMENSIONLESS)"),
    )
    return interval
end

"""
    interval_hull(intervals::AbstractVector{<:NTuple{2, Real}}) -> NTuple{2, Real}

The hull of the `intervals` (each (lower end, upper end), 1): (smallest lower end,
largest upper end). Used for the plateau band g_p over the plateau pairs (default D9), for
Θ_V2 and for E* over the two ends of r_f. Refuses an empty vector and an interval with its
ends out of order.
Ref: derivation Secs. 5.2, 5.3, 7
"""
function interval_hull(intervals::AbstractVector{<:NTuple{2, Real}})
    isempty(intervals) && throw(ArgumentError("interval_hull needs at least one interval, got an empty vector"))
    foreach(interval -> require_ordered("in interval_hull", interval), intervals)
    return (minimum(first, intervals), maximum(last, intervals))
end

"""
    tuple_promote_type(::Type{T}) where {T <: Tuple} -> Type

The type to which the entries of a tuple of type `T` promote.
"""
tuple_promote_type(::Type{T}) where {T <: Tuple} = promote_type(fieldtypes(T)...)

"""
    exit_y_envelopes(fixed::AbstractVector{<:NTuple{3, Real}}, crossings::AbstractVector{<:NTuple{3, Real}}, y_feed::Real) -> NamedTuple

The step functions y⁻ and y⁺ that bound y_CO2 at the column exit under J3 (y does not
decrease with τ, and y ≤ y_feed), from the fixed-time entries `fixed`, each
(τ_j, y_j, a_j), and the crossing entries `crossings`, each (τ_k, ℓ_k, a_k), with a_j, a_k
the entries' absolute tolerances (all 1):

    y⁻(τ) = max{0; y_j - a_j for τ_j ≤ τ; ℓ_k for τ_k + a_k ≤ τ},
    y⁺(τ) = min{y_feed; y_j + a_j for τ_j ≥ τ; ℓ_k for τ_k - a_k ≥ τ}.

Returns `(; breakpoints, y_lo, y_hi)`: `breakpoints`, sorted and distinct, are 0 and every
τ_j, τ_k - a_k and τ_k + a_k that is not negative; `y_lo[k]` and `y_hi[k]` are y⁻ and y⁺
on the open interval from `breakpoints[k]` to `breakpoints[k + 1]`, the last interval open
to the right. Entries that meet only at a breakpoint, and crossing levels repeated at
different τ, are accepted. Refuses y_feed ≤ 0, a negative tolerance, a crossing level
outside (0, y_feed), two fixed entries at one τ, and data J3 cannot fit (y⁻ > y⁺ on an
interval), naming the τ of the entries that conflict.
Ref: derivation Sec. 5.3; J3
"""
function exit_y_envelopes(
        fixed::AbstractVector{<:NTuple{3, Real}}, crossings::AbstractVector{<:NTuple{3, Real}}, y_feed::Real,
    )
    require_positive(:y_feed, y_feed, DIMENSIONLESS)
    for (τ, _, a) in fixed
        a >= 0 || throw(
            ArgumentError("the tolerance of the fixed entry at τ = $τ $DIMENSIONLESS must be non-negative, got $a $DIMENSIONLESS"),
        )
    end
    for (τ, ℓ, a) in crossings
        a >= 0 || throw(
            ArgumentError("the tolerance of the crossing entry at τ = $τ $DIMENSIONLESS must be non-negative, got $a $DIMENSIONLESS"),
        )
        0 < ℓ < y_feed || throw(
            ArgumentError(
                "the level of the crossing entry at τ = $τ $DIMENSIONLESS must lie in (0, y_feed) = (0, $y_feed $DIMENSIONLESS), got $ℓ $DIMENSIONLESS",
            ),
        )
    end
    fixed_τ = sort!([τ for (τ, _, _) in fixed])
    for k in 2:length(fixed_τ)
        fixed_τ[k] == fixed_τ[k - 1] &&
            throw(ArgumentError("two fixed entries share the time τ = $(fixed_τ[k]) $DIMENSIONLESS"))
    end

    T = float(promote_type(typeof(y_feed), tuple_promote_type(eltype(fixed)), tuple_promote_type(eltype(crossings))))
    points = T[0; fixed_τ; [τ - a for (τ, _, a) in crossings]; [τ + a for (τ, _, a) in crossings]]
    breakpoints = sort!(unique!(filter!(>=(0), points)))
    y_lo, y_hi = similar(breakpoints), similar(breakpoints)
    # Each bound is kept with its source, (form, τ), to name the entries J3 cannot fit.
    for k in eachindex(breakpoints)
        left = breakpoints[k]
        last_interval = k == lastindex(breakpoints)
        lo, lo_source = zero(T), (:zero, zero(T))
        hi, hi_source = T(y_feed), (:y_feed, zero(T))
        for (τ, y, a) in fixed
            if τ <= left && y - a > lo
                lo, lo_source = T(y - a), (:fixed, T(τ))
            end
            if !last_interval && τ >= breakpoints[k + 1] && y + a < hi
                hi, hi_source = T(y + a), (:fixed, T(τ))
            end
        end
        for (τ, ℓ, a) in crossings
            if τ + a <= left && ℓ > lo
                lo, lo_source = T(ℓ), (:crossing, T(τ))
            end
            if !last_interval && τ - a >= breakpoints[k + 1] && ℓ < hi
                hi, hi_source = T(ℓ), (:crossing, T(τ))
            end
        end
        lo <= hi || throw(
            ArgumentError(
                "J3 cannot fit the entries on the interval from τ = $left $DIMENSIONLESS: the lower envelope y⁻ = $lo $DIMENSIONLESS from $(envelope_source(lo_source)) lies above the upper envelope y⁺ = $hi $DIMENSIONLESS from $(envelope_source(hi_source))",
            ),
        )
        y_lo[k], y_hi[k] = lo, hi
    end
    return (; breakpoints, y_lo, y_hi)
end

"""
    envelope_source(source::Tuple{Symbol, Real}) -> String

What gave a bound of `exit_y_envelopes`, `(form, τ)`, in words for its errors.
"""
function envelope_source(source::Tuple{Symbol, Real})
    form, τ = source
    form === :zero && return "the floor 0"
    form === :y_feed && return "the ceiling y_feed"
    return "the $(form === :fixed ? "fixed" : "crossing") entry at τ = $τ $DIMENSIONLESS"
end

"""
    exit_flow_ratio_bands(g_0::NTuple{2, Real}, g_p::NTuple{2, Real}, r_f::Real, W_1::NTuple{2, Real}, W_2::NTuple{2, Real}) -> NamedTuple

The step functions g⁻ and g⁺ that bound the exit molar flow g = v̄/T̄ at Z = 1 (1) on the
five regions of derivation Sec. 5.2, for one value of the final exit velocity `r_f` (1),
from the band `g_0` before the window `W_1`, the plateau band `g_p` between `W_1` and
`W_2`, and the windows `W_1`, `W_2` around the two transitions (each (lower, upper), 1):
- before W_1: g_0;
- in W_1: from the lower end of g_0 to the upper end of g_p (J3);
- between W_1 and W_2: g_p (J4);
- in W_2: from the lower end of g_p to r_f (J3, with g = r_f at τ_e);
- after W_2: r_f (J6; empty when W_2 ends at τ_e).

Returns `(; breakpoints, g_lo, g_hi, r_f)` with `breakpoints` = [0, W_1..., W_2...] and
`g_lo[k]`, `g_hi[k]` on the region from `breakpoints[k]`, the last open to the right.
Windows of zero width are accepted. Refuses a window starting before 0, windows out of
order or overlapping, a band with its ends out of order, and region values J3 cannot fit
(upper end of g_p below the lower end of g_0, or r_f below the lower end of g_p).
Ref: derivation Sec. 5.2; J3, J4, J6
"""
function exit_flow_ratio_bands(
        g_0::NTuple{2, Real}, g_p::NTuple{2, Real}, r_f::Real, W_1::NTuple{2, Real}, W_2::NTuple{2, Real},
    )
    W_1[1] >= 0 || throw(ArgumentError("the window W_1 must start at τ ≥ 0, got $(W_1[1]) $DIMENSIONLESS"))
    require_ordered("W_1", W_1)
    require_ordered("W_2", W_2)
    W_1[2] <= W_2[1] || throw(
        ArgumentError(
            "the windows overlap: W_1 ends at $(W_1[2]) $DIMENSIONLESS, after W_2 starts at $(W_2[1]) $DIMENSIONLESS",
        ),
    )
    require_ordered("g_0", g_0)
    require_ordered("g_p", g_p)
    g_p[2] >= g_0[1] || throw(
        ArgumentError(
            "J3 cannot fit the bands: the upper end of g_p, $(g_p[2]) $DIMENSIONLESS, lies below the lower end of g_0, $(g_0[1]) $DIMENSIONLESS",
        ),
    )
    r_f >= g_p[1] || throw(
        ArgumentError(
            "J3 cannot fit the bands: r_f = $r_f $DIMENSIONLESS lies below the lower end of g_p, $(g_p[1]) $DIMENSIONLESS",
        ),
    )
    T = float(promote_type(map(typeof, (g_0..., g_p..., r_f, W_1..., W_2...))...))
    breakpoints = T[0, W_1[1], W_1[2], W_2[1], W_2[2]]
    g_lo = T[g_0[1], g_0[1], g_p[1], g_p[1], r_f]
    g_hi = T[g_0[2], g_p[2], g_p[2], r_f, r_f]
    return (; breakpoints, g_lo, g_hi, r_f = T(r_f))
end

"""
    step_value(breakpoints::AbstractVector{<:Real}, values::AbstractVector{<:Real}, τ::Real) -> Real

The value at `τ` (1) of the step function equal to `values[k]` from `breakpoints[k]` (1,
sorted) to the next breakpoint, the last value continuing to the right. At a repeated
breakpoint, the region that starts last applies, so a window of zero width is skipped.
"""
step_value(breakpoints::AbstractVector{<:Real}, values::AbstractVector{<:Real}, τ::Real) =
    values[searchsortedlast(breakpoints, τ)]

"""
    integration_breakpoints(y_env::NamedTuple, g_bands::NamedTuple, τ_e::Real) -> Vector{<:Real}

The sorted, distinct breakpoints (1) of the envelopes `y_env` of `exit_y_envelopes` and
the bands `g_bands` of `exit_flow_ratio_bands`, with `τ_e` (1), up to `τ_e`: the ends of
the intervals on which all four step functions are constant.
"""
function integration_breakpoints(y_env::NamedTuple, g_bands::NamedTuple, τ_e::Real)
    points = sort!(unique!([y_env.breakpoints; g_bands.breakpoints; τ_e]))
    return filter!(<=(τ_e), points)
end

"""
    retained_time_bounds(y_env::NamedTuple, g_bands::NamedTuple, τ_e::Real, y_feed::Real) -> NTuple{2, Real}

The bounds of (X2c-9) on Θ_V2 = ∫_0^τ_e (r_f - φ) dτ, the CO2 retained over the V2 exit
curve (X2c-8), 1, with φ = g y/y_feed:

    r_f τ_e - ∫_0^τ_e g⁺ y⁺/y_feed dτ ≤ Θ_V2 ≤ r_f τ_e - ∫_0^τ_e g⁻ y⁻/y_feed dτ,

from the envelopes `y_env` of `exit_y_envelopes` and the bands `g_bands` of
`exit_flow_ratio_bands`, whose r_f is used; `τ_e` (1) is the time of the final exit
velocity, `y_feed` (1) the CO2 feed fraction. The integrals are exact sums over the
step functions. Refuses y_feed ≤ 0, W_2 ending after τ_e, and τ_e before the last
breakpoint of the envelopes.
Ref: derivation (X2c-8), (X2c-9)
"""
function retained_time_bounds(y_env::NamedTuple, g_bands::NamedTuple, τ_e::Real, y_feed::Real)
    require_positive(:y_feed, y_feed, DIMENSIONLESS)
    W_2_end = last(g_bands.breakpoints)
    W_2_end <= τ_e ||
        throw(ArgumentError("the window W_2 ends at $W_2_end $DIMENSIONLESS, after τ_e = $τ_e $DIMENSIONLESS"))
    y_end = last(y_env.breakpoints)
    y_end <= τ_e || throw(
        ArgumentError("τ_e = $τ_e $DIMENSIONLESS lies before the last breakpoint of the envelopes, $y_end $DIMENSIONLESS"),
    )
    points = integration_breakpoints(y_env, g_bands, τ_e)
    integral_hi = integral_lo = zero(promote_type(eltype(points), eltype(y_env.y_hi), eltype(g_bands.g_hi)))
    for k in 1:(length(points) - 1)
        left, Δτ = points[k], points[k + 1] - points[k]
        integral_hi += Δτ * step_value(g_bands.breakpoints, g_bands.g_hi, left) * step_value(y_env.breakpoints, y_env.y_hi, left)
        integral_lo += Δτ * step_value(g_bands.breakpoints, g_bands.g_lo, left) * step_value(y_env.breakpoints, y_env.y_lo, left)
    end
    r_f = g_bands.r_f
    return (r_f * τ_e - integral_hi / y_feed, r_f * τ_e - integral_lo / y_feed)
end

"""
    retained_time_interval(y_env::NamedTuple, g_0::NTuple{2, Real}, g_p::NTuple{2, Real}, r_f::NTuple{2, Real}, W_1::NTuple{2, Real}, W_2::NTuple{2, Real}, τ_e::Real, y_feed::Real) -> NTuple{2, Real}

The interval of Θ_V2, 1: the `interval_hull` of `retained_time_bounds` at the two ends of
the interval `r_f` of the final exit velocity (1), each with the bands of
`exit_flow_ratio_bands(g_0, g_p, r, W_1, W_2)`; arguments and units as there. Refuses
y_feed ≤ 0 and an `r_f` with its ends out of order.
Ref: derivation Sec. 5.3
"""
function retained_time_interval(
        y_env::NamedTuple, g_0::NTuple{2, Real}, g_p::NTuple{2, Real}, r_f::NTuple{2, Real},
        W_1::NTuple{2, Real}, W_2::NTuple{2, Real}, τ_e::Real, y_feed::Real,
    )
    require_positive(:y_feed, y_feed, DIMENSIONLESS)
    require_ordered("r_f", r_f)
    bounds(r::Real) = retained_time_bounds(y_env, exit_flow_ratio_bands(g_0, g_p, r, W_1, W_2), τ_e, y_feed)
    return interval_hull([bounds(r_f[1]), bounds(r_f[2])])
end

"""
    excess_inflow_bounds(Θ_f::NTuple{2, Real}, Θ_V2::NTuple{2, Real}) -> NTuple{2, Real}

The interval of the break-even excess E* = Θ_f - Θ_V2, 1, at one end of r_f, from the
interval `Θ_f` of the final inventory (X2c-6) and the interval `Θ_V2` of (X2c-9) at that
end (1): (Θ_f^lo - Θ_V2^hi, Θ_f^hi - Θ_V2^lo). Refuses an input interval with its ends
out of order.
Ref: derivation Secs. 5.1, 7
"""
function excess_inflow_bounds(Θ_f::NTuple{2, Real}, Θ_V2::NTuple{2, Real})
    require_ordered("Θ_f", Θ_f)
    require_ordered("Θ_V2", Θ_V2)
    return (Θ_f[1] - Θ_V2[2], Θ_f[2] - Θ_V2[1])
end
