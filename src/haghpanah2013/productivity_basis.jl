# Analysis X2d of the haghpanah2013 case: the amount of CO2 per cycle each reading of the
# adsorbent volume (M5) implies through Eq. (71), and an upper bound on the CO2 the paper's
# model can recover per cycle, from docs/derivations/haghpanah2013-x2d-productivity-bound.md.
# The bound is evaluated from spec equations and parameters only; nothing is simulated.
# Test list: docs/plans/haghpanah2013-reproduction-x2d-tests.md.

"""
    adsorbent_volume(c::ColumnParameters, basis::Symbol) -> Real

The adsorbent volume of Eq. (71) in m³ under the reading `basis`: `:bed`, the bed volume
π r_in² L (M5 (a)), or `:solid`, the solid volume (1 - ε) π r_in² L (M5 (b)), with r_in
and L in m and ε (1) of the column `c`. Any other symbol is refused.
Ref: [haghpanah2013, M5 (a), (b); Sec. 8.4]; derivation Sec. 3
"""
function adsorbent_volume(c::ColumnParameters, basis::Symbol)
    V_bed = A(c) * c.L
    basis === :bed && return V_bed
    basis === :solid && return (1 - c.ε) * V_bed
    throw(ArgumentError("unknown adsorbent-volume reading $(repr(basis)); the readings are :bed (M5 (a)) and :solid (M5 (b))"))
end

"""
    implied_CO2_per_cycle(Pr::Real, V_ads::Real, t_cycle::Real) -> Real

The CO2 recovered per cycle, mol, that the productivity `Pr` (mol m⁻³ s⁻¹) implies for the
adsorbent volume `V_ads` (m³) and the cycle time `t_cycle` (s): Eq. (71) inverted,
n_req = Pr V_ads t_cycle. Assumes E3 (a), so that mole_out,CO2|evac of Eq. (64) is an
amount in mol, and E4 (b), the net outflow over the evacuation. Each argument must be
positive. Ref: [haghpanah2013, Eq. (71); U9; A4; Sec. 9.7; E3 (a); E4 (b)]; derivation
Sec. 3
"""
function implied_CO2_per_cycle(Pr::Real, V_ads::Real, t_cycle::Real)
    require_positive(:Pr, Pr, "mol m⁻³ s⁻¹")
    require_positive(:V_ads, V_ads, "m³")
    require_positive(:t_cycle, t_cycle, "s")
    return Pr * V_ads * t_cycle
end

"""
    implied_CO2_per_cycle_E3_printed(Pr::Real, V_ads::Real, t_cycle::Real, L::Real, v_0::Real) -> Real

The companion of `implied_CO2_per_cycle` under E3 as printed, the rejected reading of E3:
if Eq. (64) was evaluated without the factor L/v_0, the printed productivity `Pr`
(mol m⁻³ s⁻¹) is the amount divided by the number L/v_0 takes in s, so the amount implied
for `V_ads` (m³) and `t_cycle` (s) is n_req (L/v_0)/(1 s), mol, with n_req of
`implied_CO2_per_cycle`, the column length `L` (m) and the reference velocity `v_0` =
v_feed of the row (m s⁻¹, Table 3 rule; U6). With every argument in SI, the value returned
is Pr V_ads t_cycle (L/v_0), read as that amount in mol. Each argument must be positive.
Ref: [haghpanah2013, Eq. (71); E3; Table 3; U6]; derivation Sec. 3
"""
function implied_CO2_per_cycle_E3_printed(Pr::Real, V_ads::Real, t_cycle::Real, L::Real, v_0::Real)
    require_positive(:L, L, "m")
    require_positive(:v_0, v_0, "m s⁻¹")
    return implied_CO2_per_cycle(Pr, V_ads, t_cycle) * (L / v_0)
end

"""
    bound_pressure(o::OperatingParameters, δ::Real) -> Real

The pressure bound P_max = P_H (1 + δ), Pa, of assumption B3, with P_H (Pa) of the
operating group `o` and the margin `δ` (1) for the Eq. (6) pressure drop at the inlet in
adsorption. `δ` must be non-negative, since P_max < P_H breaks B3.
Ref: [haghpanah2013, Eq. (6)]; derivation Sec. 4.6 (B3)
"""
function bound_pressure(o::OperatingParameters, δ::Real)
    δ >= 0 || throw(ArgumentError("δ must be non-negative, got $δ; P_max = P_H (1 + δ) below P_H breaks assumption B3"))
    return o.P_H * (1 + δ)
end

"""
    adsorption_CO2_bound(o::OperatingParameters, c::ColumnParameters, T_min::Real, P_max::Real) -> Real

Upper bound, mol, on the CO2 fed in the adsorption step,
y_feed ε A v_feed t_ads P_max/(R T_min), with y_feed (1), v_feed (m s⁻¹) and t_ads (s) of
`o`, ε (1), A = π r_in² (m²) and R (Pa m³ mol⁻¹ K⁻¹) of `c`, the lowest temperature
`T_min` (K) and the highest pressure `P_max` (Pa) in the column. Assumes the ideal gas
(Eq. 54), the inflow at feed composition of Eq. (8) and the inlet velocity v_feed of
Eq. (14), and B3: T ≥ T_min and P ≤ P_max throughout the run. `T_min` and `P_max` must be
positive. Ref: [haghpanah2013, Eqs. (8), (13), (14), (54); Table 4; Sec. 9.7; U6];
derivation Sec. 4.4
"""
function adsorption_CO2_bound(o::OperatingParameters, c::ColumnParameters, T_min::Real, P_max::Real)
    require_positive(:T_min, T_min, "K")
    require_positive(:P_max, P_max, "Pa")
    return o.y_feed * c.ε * A(c) * o.v_feed * o.t_ads * P_max / (c.R * T_min)
end

"""
    require_same_R(iso::Haghpanah2013Isotherm, c::ColumnParameters) -> Nothing

`nothing`, or an `ArgumentError` naming both values in Pa m³ mol⁻¹ K⁻¹ if the gas
constant of the isotherm `iso` differs from that of the column `c`: c_max and the
affinities of Eq. (38) must use the one R of Table 3 (decision 3).
"""
function require_same_R(iso::Haghpanah2013Isotherm, c::ColumnParameters)
    iso.R == c.R || throw(
        ArgumentError(
            "the isotherm's R = $(iso.R) Pa m³ mol⁻¹ K⁻¹ differs from the column's R = $(c.R) Pa m³ mol⁻¹ K⁻¹; the bound uses one gas constant (Table 3, decision 3)"
        )
    )
    return nothing
end

"""
    N2_solid_bound(iso::Haghpanah2013Isotherm, c::ColumnParameters, T_min::Real, P_max::Real) -> Real

Upper bound q_N2^max, mol m⁻³ of adsorbent (E1 (a)), on the N2 loading of the solid
when T ≥ `T_min` (K) and P ≤ `P_max` (Pa) throughout the run, from the initial state
of U5 (equilibrium with N2 at P_L and T_feed, below the bound when `T_min` ≤ T_feed)
onwards: q*_N2 of Eq. (37) at c_CO2 = 0,
c_N2 = c_max = P_max/(R T_min) (mol m⁻³) and T = T_min, evaluated with `q_star` of the
isotherm `iso`, the same code as the model, and R (Pa m³ mol⁻¹ K⁻¹) of `c`. Relies on
Table 2's N2 row: no second site (d_N2 = q_sd,N2 = 0) and ΔU_b,N2 < 0, so that b_N2 of
Eq. (38) rises as T falls; and on the LDF law of Eq. (A.4) with k > 0, k being that of
Eq. (40) with c_i/q_i^* evaluated as in U2, so that the loading never exceeds the largest
equilibrium value it has seen. `T_min` and `P_max` must be positive, and `iso` and `c`
must share R.
Ref: [haghpanah2013, Eqs. (37), (38), (40), (A.4); Table 2; E1 (a); U2; U5]; derivation Sec. 4.5
"""
function N2_solid_bound(iso::Haghpanah2013Isotherm, c::ColumnParameters, T_min::Real, P_max::Real)
    require_positive(:T_min, T_min, "K")
    require_positive(:P_max, P_max, "Pa")
    require_same_R(iso, c)
    c_max = P_max / (c.R * T_min)
    return q_star(iso, (zero(c_max), c_max), T_min)[2]
end

"""
    N2_inventory_bound(iso::Haghpanah2013Isotherm, c::ColumnParameters, T_min::Real, P_max::Real) -> Real

Upper bound I_N2^max = V_bed [ε c_max + (1 - ε) q_N2^max], mol, on the N2 held in the
column at the end of pressurisation, with V_bed = π r_in² L (m³) and ε (1) of `c`,
c_max = P_max/(R T_min) (mol m⁻³) and q_N2^max from `N2_solid_bound` (mol m⁻³ of
adsorbent), for T ≥ `T_min` (K) and P ≤ `P_max` (Pa). The inventory form is Eq. (A.2)
multiplied by P/(RT) under the ideal gas (Assumption 2, Eq. 54), with the gas holdup ε and
q per unit particle volume in the (1 - ε) term (E1 (a)). With Z = 1 closed in
pressurisation, it bounds the N2 that enters in that step. `T_min` and `P_max` must be
positive, and `iso` and `c` must share R.
Ref: [haghpanah2013, Eqs. (9), (35), (54), (A.2); Assumption 2; Secs. 7.2, 7.6; E1 (a); U5];
derivation Secs. 4.1, 4.5
"""
function N2_inventory_bound(iso::Haghpanah2013Isotherm, c::ColumnParameters, T_min::Real, P_max::Real)
    q_N2_max = N2_solid_bound(iso, c, T_min, P_max)
    c_max = P_max / (c.R * T_min)
    return adsorbent_volume(c, :bed) * (c.ε * c_max + (1 - c.ε) * q_N2_max)
end

"""
    recovered_CO2_bound(o::OperatingParameters, c::ColumnParameters, iso::Haghpanah2013Isotherm, T_min::Real, P_max::Real, s::Real) -> Real

Upper bound n_max, mol, on the CO2 recovered in the evacuation of one cycle:
(1 + s)[`adsorption_CO2_bound` + y_feed/(1 - y_feed) `N2_inventory_bound`], with y_feed
(1) of `o`, the lowest temperature `T_min` (K), the highest pressure `P_max` (Pa) and the
tolerance `s` (1) of the CSS criterion (iii), "a mass balance error of less than 0.5%",
read as a CO2 balance (U7 resolution, D001). Holds under assumptions B1–B4 of the
derivation (no net CO2 import at Z = 1; CSS on that balance; T ≥ T_min and P ≤ P_max
throughout the run; the inflow identity of Eq. (8) in the discretised model). `s` must be
non-negative. Ref: [haghpanah2013, Eqs. (8), (62)-(64); Sec. 9.7; U7 (iii)]; D001;
derivation Secs. 4.3, 4.6
"""
function recovered_CO2_bound(
        o::OperatingParameters, c::ColumnParameters, iso::Haghpanah2013Isotherm, T_min::Real, P_max::Real, s::Real,
    )
    require_nonnegative(:s, s, "")
    y = o.y_feed
    return (1 + s) * (adsorption_CO2_bound(o, c, T_min, P_max) + y / (1 - y) * N2_inventory_bound(iso, c, T_min, P_max))
end

"""
    break_even_arguments(n_req::Real, c::ColumnParameters, iso::Haghpanah2013Isotherm, P_max::Real, s::Real, T_lo::Real, T_hi::Real, atol::Real) -> NTuple{2, AbstractFloat}

The bracket (`T_lo`, `T_hi`) in K as floats of one type, after checking the arguments of
`break_even_temperature` and `break_even_summary`: `n_req` (mol), `P_max` (Pa), `T_lo`
(K) and `atol` (K) positive, `s` (1) non-negative, `T_lo < T_hi`, and one R in `iso` and
`c`. Errors name the value and its unit.
"""
function break_even_arguments(
        n_req::Real, c::ColumnParameters, iso::Haghpanah2013Isotherm, P_max::Real, s::Real,
        T_lo::Real, T_hi::Real, atol::Real,
    )
    require_positive(:n_req, n_req, "mol")
    require_positive(:P_max, P_max, "Pa")
    require_nonnegative(:s, s, "")
    require_positive(:T_lo, T_lo, "K")
    T_lo < T_hi || throw(ArgumentError("the bracket must have T_lo below T_hi, got T_lo = $T_lo K and T_hi = $T_hi K"))
    require_positive(:atol, atol, "K")
    require_same_R(iso, c)
    return promote(float(T_lo), float(T_hi))
end

"""
    break_even_temperature(n_req::Real, o::OperatingParameters, c::ColumnParameters, iso::Haghpanah2013Isotherm, P_max::Real, s::Real; T_lo::Real, T_hi::Real, atol::Real) -> AbstractFloat

The break-even temperature T*, K, at which `recovered_CO2_bound` equals the required
amount `n_req` (mol) at the pressure bound `P_max` (Pa) and CSS tolerance `s` (1), found
by bisection in the bracket [`T_lo`, `T_hi`] (K) to within `atol` (K). The bound decreases
strictly in T_min, so the root is unique. Throws, naming the bracket in K, if `n_req` lies
outside [n_max(T_hi), n_max(T_lo)], where the bracket holds no root; `break_even_summary`
reports those cases as one-sided outcomes instead.
Ref: derivation Sec. 5
"""
function break_even_temperature(
        n_req::Real, o::OperatingParameters, c::ColumnParameters, iso::Haghpanah2013Isotherm, P_max::Real, s::Real;
        T_lo::Real, T_hi::Real, atol::Real,
    )
    lo, hi = break_even_arguments(n_req, c, iso, P_max, s, T_lo, T_hi, atol)
    n_max(T::Real) = recovered_CO2_bound(o, c, iso, T, P_max, s)
    n_lo, n_hi = n_max(lo), n_max(hi)
    n_hi <= n_req <= n_lo || throw(
        ArgumentError(
            "n_req = $n_req mol lies outside [n_max(T_hi), n_max(T_lo)] = [$n_hi, $n_lo] mol, so the bracket [$lo K, $hi K] holds no break-even temperature"
        )
    )
    while hi - lo > atol
        mid = (lo + hi) / 2
        # Stop once the bracket cannot be halved in floating point (atol below the spacing).
        (mid == lo || mid == hi) && break
        if n_max(mid) >= n_req
            lo = mid
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

"""
    break_even_summary(n_req::Real, o::OperatingParameters, c::ColumnParameters, iso::Haghpanah2013Isotherm, P_max::Real, s::Real; T_lo::Real, T_hi::Real, atol::Real) -> NamedTuple

The outcome of the break-even search for the required amount `n_req` (mol) at the
pressure bound `P_max` (Pa) and CSS tolerance `s` (1), in the bracket [`T_lo`, `T_hi`]
(K) with tolerance `atol` (K), as a named tuple:
- `n_max_T_lo`, `n_max_T_hi`: `recovered_CO2_bound` at `T_lo` and `T_hi`, mol;
- `T_star`: `"below T_lo"` if n_req > n_max(T_lo), so the reading is excluded unless the
  minimum temperature over the run is below `T_lo`; `"above T_hi"` if
  n_req < n_max(T_hi), so it is not excluded at any minimum temperature up to `T_hi`;
  otherwise T* from `break_even_temperature`, K;
- `above_T_feed`: whether n_req < n_max(T_feed, P_max), with T_feed (K) of `c`, that is,
  whether T* lies above the feed temperature. U5 starts the run at T_feed, so B3 cannot
  hold for T_min > T_feed, and `true` means "not excluded".
Ref: [haghpanah2013, U5]; derivation Sec. 5
"""
function break_even_summary(
        n_req::Real, o::OperatingParameters, c::ColumnParameters, iso::Haghpanah2013Isotherm, P_max::Real, s::Real;
        T_lo::Real, T_hi::Real, atol::Real,
    )
    lo, _ = break_even_arguments(n_req, c, iso, P_max, s, T_lo, T_hi, atol)
    n_lo = recovered_CO2_bound(o, c, iso, T_lo, P_max, s)
    n_hi = recovered_CO2_bound(o, c, iso, T_hi, P_max, s)
    T_star = if n_req > n_lo
        "below T_lo"
    elseif n_req < n_hi
        "above T_hi"
    else
        break_even_temperature(n_req, o, c, iso, P_max, s; T_lo, T_hi, atol)
    end
    above_T_feed = n_req < recovered_CO2_bound(o, c, iso, c.T_feed, P_max, s)
    N = typeof(n_lo)
    return NamedTuple{(:T_star, :n_max_T_lo, :n_max_T_hi, :above_T_feed), Tuple{Union{String, typeof(lo)}, N, N, Bool}}(
        (T_star, n_lo, n_hi, above_T_feed)
    )
end
