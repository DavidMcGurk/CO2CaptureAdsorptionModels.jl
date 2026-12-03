# Analysis X2b of the haghpanah2013 case: the steady-state exit velocity of the breakthrough
# of spec Sec. 7.1 in closed form, the Darcy group β on which it depends, and the interval
# of β a reading of the exit velocity admits, from
# docs/derivations/haghpanah2013-x2b-exit-velocity.md. Closed forms of the spec's
# continuous equations only; nothing is simulated and Mocca is not called.
# Test list: docs/plans/haghpanah2013-reproduction-x2b-tests.md.

"""
    darcy_group(p::Haghpanah2013Parameters) -> Real

The Darcy group β = μ v_0 L/(P_0 K_D), 1, the coefficient of Eq. (6),
-∂P̄/∂Z = β v̄, equal to (150/4) (1/r_p²) ((1-ε)/ε)² (v_0 L/P_0) μ. Takes μ (Pa s) and
L (m) of the column, the reference velocity v_0 = v_feed (m s⁻¹) and pressure
P_0 = P_H (Pa) of `p` (Table 3 rules, coded once in `v_0` and `P_0`), and
K_D = `darcy_coefficient` (m²), the coefficient of Eq. (A.7). Assumes Darcy's law
(Assumption 4), a uniform bed (Assumption 8) and a viscosity independent of temperature
(Assumption 9), so that β is the same at every Z. The spec gives the group no symbol;
β and `darcy_group` are the derivation's names (its Sec. 8).
Ref: [haghpanah2013, Eqs. (6), (7), (A.6), (A.7); Table 3; Assumptions 4, 8, 9];
derivation Sec. 4.1
"""
darcy_group(p::Haghpanah2013Parameters) = p.column.μ * v_0(p) * p.column.L / (P_0(p) * darcy_coefficient(p.column))

"""
    require_darcy_group(β::Real) -> Real

`β`, or an `ArgumentError` naming the value if the Darcy group β (1) is negative.
"""
function require_darcy_group(β::Real)
    β >= 0 || throw(ArgumentError("the Darcy group β must be non-negative, got β = $β (dimensionless)"))
    return β
end

"""
    steady_exit_velocity(β::Real) -> Real

The exit velocity v̄(1) = v/v_0 at Z = 1, 1, of the full steady state of the breakthrough
(spec Sec. 7.1, adiabatic: h_in = h_out = 0) at the Darcy group `β` (1, non-negative):
v̄(1) = β + √(1 + β²), the positive root of V² - 2βV - 1 = 0. It equals the inlet
pressure P̄(0) and the uniform dimensionless molar flux G of that state. The steady state
is the feed state at T̄ = 1 with a uniform molar flux (derivation Sec. 3), with the exit
pressure P̄(1) = 1 (Eq. 13) and the inlet velocity v̄(0) = 1 (Eq. 14).
Ref: [haghpanah2013, Eqs. (2), (6), (13), (14); Sec. 7.1]; derivation Sec. 4.3, (X2b-1)
"""
function steady_exit_velocity(β::Real)
    require_darcy_group(β)
    return β + sqrt(1 + β^2)
end

"""
    steady_pressure_profile(β::Real, Z::Real) -> Real

The pressure P̄(Z) = P/P_0, 1, of the full steady state of the breakthrough at the
dimensionless position `Z` (1, in [0, 1]) for the Darcy group `β` (1, non-negative):
P̄(Z) = √(1 + 2βG(1 - Z)), with G = `steady_exit_velocity(β)`, from Eq. (6) with
P̄ v̄ = G at T̄ = 1 and P̄(1) = 1 (Eq. 13). The velocity is v̄(Z) = G/P̄(Z).
Ref: [haghpanah2013, Eqs. (2), (6), (13), (14)]; derivation Secs. 3.3, 4.2
"""
function steady_pressure_profile(β::Real, Z::Real)
    require_darcy_group(β)
    0 <= Z <= 1 || throw(ArgumentError("the position Z must lie in [0, 1], got Z = $Z (dimensionless)"))
    G = steady_exit_velocity(β)
    return sqrt(1 + 2 * β * G * (1 - Z))
end

"""
    darcy_group_from_exit_velocity(v_exit::Real) -> Real

The Darcy group β, 1, at which the steady exit velocity of `steady_exit_velocity` equals
`v_exit` = V (1): β = (V² - 1)/(2V), the inverse of (X2b-1). Strictly increasing in V.
A `v_exit` below 1 admits no β ≥ 0 and is refused.
Ref: derivation Sec. 4.3, (X2b-2)
"""
function darcy_group_from_exit_velocity(v_exit::Real)
    v_exit >= 1 || throw(
        ArgumentError("the steady exit velocity v_exit must be at least 1, got v_exit = $v_exit (dimensionless); a value below 1 admits no Darcy group β ≥ 0")
    )
    return (v_exit^2 - 1) / (2 * v_exit)
end

"""
    exit_velocity_summary(β::Real, V::Real, atol::Real) -> NamedTuple

The comparison of the steady exit velocity at the Darcy group `β` (1, positive) with a
reading of v/v_0 at the column exit of value `V` (1) and absolute tolerance `atol`
(1, positive), as a named tuple:
- `v_exit`: `steady_exit_velocity(β)`, 1;
- `distance`: (v_exit - V)/atol, 1;
- `consistent`: whether |v_exit - V| ≤ atol;
- `β_lo`, `β_hi`: the interval of β ≥ 0 the reading admits, 1:
  `β_hi = darcy_group_from_exit_velocity(V + atol)`, and
  `β_lo = darcy_group_from_exit_velocity(V - atol)` for V - atol ≥ 1, exactly 0 for
  V - atol < 1;
- `factor_lo`, `factor_hi`: `β_lo` and `β_hi` divided by `β`, 1.

The interval is one equivalence class of inputs with the same β (derivation Sec. 4.4).
Every result is conditional on the assumptions SS1 (steady state at the reading) and SS2
(the continuous model) of derivation Sec. 5. Refuses a non-positive `atol` or `β` and a
reading with V + atol < 1, which admits no β ≥ 0.
Ref: derivation Secs. 4.3, 5, 7
"""
function exit_velocity_summary(β::Real, V::Real, atol::Real)
    atol > 0 || throw(ArgumentError("the reading's tolerance atol must be positive, got atol = $atol (dimensionless)"))
    β > 0 || throw(
        ArgumentError("the Darcy group β must be positive, got β = $β (dimensionless); the factors are relative to it")
    )
    V + atol >= 1 || throw(
        ArgumentError("the reading V = $V (dimensionless) with atol = $atol (dimensionless) has V + atol < 1, which admits no Darcy group β ≥ 0")
    )
    v_exit = steady_exit_velocity(β)
    β_hi = darcy_group_from_exit_velocity(V + atol)
    β_lo = V - atol >= 1 ? darcy_group_from_exit_velocity(V - atol) : zero(β_hi)
    return (;
        v_exit, distance = (v_exit - V) / atol, consistent = abs(v_exit - V) <= atol,
        β_lo, β_hi, factor_lo = β_lo / β, factor_hi = β_hi / β,
    )
end

"""
    excluded_by_reading(v_low::Real, v_high::Real, V::Real, atol::Real) -> Bool

Whether a set of inputs is excluded as an explanation of a reading of value `V` (1) and
absolute tolerance `atol` (1, positive): true when the closed intervals
[`v_low`, `v_high`] and [V - atol, V + atol] are disjoint, so that touching ends count as
overlap. `v_low` and `v_high` (1) are the steady exit velocities at the lowest- and
highest-β corners of the inputs, equal if no rounding is carried. Conditional on SS1 and
SS2 (derivation Sec. 5). Refuses `v_low > v_high` and a non-positive `atol`.
Ref: derivation Sec. 5
"""
function excluded_by_reading(v_low::Real, v_high::Real, V::Real, atol::Real)
    v_low <= v_high || throw(
        ArgumentError("the interval of exit velocities needs v_low ≤ v_high, got v_low = $v_low (dimensionless) and v_high = $v_high (dimensionless)")
    )
    atol > 0 || throw(ArgumentError("the reading's tolerance atol must be positive, got atol = $atol (dimensionless)"))
    return v_high < V - atol || v_low > V + atol
end

"""
    shifted_column(c::ColumnParameters, r_p::Real, ε::Real, μ::Real) -> ColumnParameters

A copy of the column group `c` with the particle radius `r_p` (m), the void fraction `ε`
(1) and the viscosity `μ` (Pa s), built through the validating constructor, which refuses
a value out of range.
"""
function shifted_column(c::ColumnParameters, r_p::Real, ε::Real, μ::Real)
    return ColumnParameters(
        c.L, c.r_in, c.r_out, ε, r_p, c.ρ_s, c.ρ_w, c.C_pg, c.C_pa, c.C_ps, c.C_pw, μ, c.D_m, c.K_z, c.K_w,
        c.h_in, c.h_out, c.R, c.T_feed, c.T_a,
    )
end

"""
    rounding_corners(p::Haghpanah2013Parameters, h_r_p::Real, h_ε::Real, h_μ::Real) -> Tuple{Haghpanah2013Parameters, Haghpanah2013Parameters}

The two corners of the rounding intervals of the printed Table 3 inputs r_p, ε and μ, as
(lowest-β corner, highest-β corner): copies of `p` in which only the column group changes,
to (r_p + `h_r_p`, ε + `h_ε`, μ - `h_μ`) and (r_p - `h_r_p`, ε - `h_ε`, μ + `h_μ`). The
half-digits, half the last printed digit of each input, are in m, 1 and Pa s and must be
non-negative. β falls as r_p or ε rises and rises with μ, so the steady exit velocity is
lowest at the first corner and highest at the second. The corners are not departures
(test list Sec. 2, rounding rule shared by X2a-X2c). The `ColumnParameters` constructor
refuses a corner out of range. Ref: [haghpanah2013, Table 3]; derivation Sec. 7
"""
function rounding_corners(p::Haghpanah2013Parameters, h_r_p::Real, h_ε::Real, h_μ::Real)
    require_nonnegative(:h_r_p, h_r_p, "m")
    require_nonnegative(:h_ε, h_ε, "(dimensionless)")
    require_nonnegative(:h_μ, h_μ, "Pa s")
    c = p.column
    corner(column::ColumnParameters) = Haghpanah2013Parameters(p.isotherm, column, p.ldf, p.operating, p.energy)
    lowest = corner(shifted_column(c, c.r_p + h_r_p, c.ε + h_ε, c.μ - h_μ))
    highest = corner(shifted_column(c, c.r_p - h_r_p, c.ε - h_ε, c.μ + h_μ))
    return lowest, highest
end
