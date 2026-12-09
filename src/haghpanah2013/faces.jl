# The paper's values at an open bed end (SI Table 2, Eqs. (14), (34)-(36)) and its bed-end
# amounts (Eqs. (62)-(64)), rebuilt from a run's states so that they can be set beside
# Mocca's device flows (X1 plan W4, Sec. 2.8; D008), and the outlet backflow of D009.

"""
    face_velocity_valve(P_end::Real, P_face::Real, ncells::Integer, c::ColumnParameters) -> Real

Interstitial velocity at an open bed end, m s⁻¹, positive out of the bed, from the
pressure `P_end` of the end cell and the face pressure `P_face` (both Pa, positive) on
`ncells` cells: v = (2 K_D/(μ Δz)) (P_end - P_face), with K_D = `darcy_coefficient(c)`
(m²), μ (Pa s) and Δz = L/`ncells` (m). This is Eq. (35), v̄_{N+0.5} v_0, at Z = 1, and
the negative of Eq. (34), v̄_0.5 v_0, at Z = 0, in dimensional form: Darcy flow over the
half cell between the end-cell centre and the face (Eq. 32), a uniform grid, uniform
voidage and a constant viscosity (spec Assumptions 4, 8, 9).
Ref: [haghpanah2013, Eqs. (6), (32), (34), (35); Sec. 9.3]
"""
function face_velocity_valve(P_end::Real, P_face::Real, ncells::Integer, c::ColumnParameters)
    require_positive(:P_end, P_end, "Pa")
    require_positive(:P_face, P_face, "Pa")
    require_positive(:ncells, ncells, "")
    Δz = c.L / ncells
    return 2 * darcy_coefficient(c) / (c.μ * Δz) * (P_end - P_face)
end

"""
    face_velocity_feed(p::Haghpanah2013Parameters) -> Real

Interstitial velocity at the feed face Z = 0 in the adsorption step, m s⁻¹:
v = v_0 v̄|_{Z=0} with v̄|_{Z=0} = 1, that is v_feed (Table 3: v_0 = v_feed).
Ref: [haghpanah2013, Eq. (14); Table 3]
"""
face_velocity_feed(p::Haghpanah2013Parameters) = v_0(p) * 1

"""
    require_inflow(vbar::Real) -> Real

`vbar`, or an `ArgumentError` naming it and its value (1) if it is negative: the feed-end
rows of SI Table 2 are applied only for inflow, v̄|_{Z=0} ≥ 0 (X1 plan M28).
"""
function require_inflow(vbar::Real)
    vbar >= 0 || throw(
        ArgumentError(
            "vbar must be non-negative (inflow at the feed end; SI Table 2 feed-end rows, X1 plan M28), got $vbar (1)",
        ),
    )
    return vbar
end

"""
    danckwerts_face_y(y_1::Real, y_feed::Real, vbar::Real, Pe::Real, ΔZ::Real) -> Real

Mole fraction of a component at the feed face Z = 0, 1: y_0.5 = (y_1 + y_feed v̄ Pe ΔZ/2)/
(1 + v̄ Pe ΔZ/2), from its mole fraction `y_1` in the first cell and `y_feed` in the feed
(both 1, in [0, 1]), the dimensionless face velocity `vbar` = v̄|_{Z=0} (1, positive into
the bed), the Péclet number `Pe` (1, positive, Eq. (42), SI Table 1) and the dimensionless cell width
`ΔZ` = 1/N (positive). The Danckwerts condition, Eq. (8), with the half-cell
approximation, Eq. (32), applied only for inflow: an `ArgumentError` names `vbar` if it is
negative (X1 plan M28).
Ref: [haghpanah2013, SI Table 2, rows "Adsorption (breakthrough)" and "Pressurization"; Eqs. (8), (32)]
"""
function danckwerts_face_y(y_1::Real, y_feed::Real, vbar::Real, Pe::Real, ΔZ::Real)
    require_fraction(:y_1, y_1; closed_low = true)
    require_fraction(:y_feed, y_feed; closed_low = true)
    require_inflow(vbar)
    require_positive(:Pe, Pe, DIMENSIONLESS)
    require_positive(:ΔZ, ΔZ, "")
    a = vbar * Pe * ΔZ / 2
    return (y_1 + y_feed * a) / (1 + a)
end

"""
    danckwerts_face_T(T_1::Real, T_feed::Real, vbar::Real, Pe_h::Real, ΔZ::Real) -> Real

Gas temperature at the feed face Z = 0, K: T_0 T̄_0.5 with
T̄_0.5 = (T̄_1 + T̄_feed v̄ Pe_h ΔZ/2)/(1 + v̄ Pe_h ΔZ/2) (A2: T̄_feed kept), from the
first cell's temperature `T_1` and the feed temperature `T_feed` (both K, positive), the
dimensionless face velocity `vbar` = v̄|_{Z=0} (1, positive into the bed), the heat
Péclet number `Pe_h` (1, positive, SI Table 1) and the dimensionless cell width `ΔZ` = 1/N
(positive). The row is linear and homogeneous in the temperatures, so it holds in K for
any T_0. The Danckwerts condition, Eq. (10), with the half-cell approximation, Eq. (32),
applied only for inflow: an `ArgumentError` names `vbar` if it is negative (X1 plan M28).
Ref: [haghpanah2013, SI Table 2, rows "Adsorption (breakthrough)" and "Pressurization"; Eqs. (10), (32); A2]
"""
function danckwerts_face_T(T_1::Real, T_feed::Real, vbar::Real, Pe_h::Real, ΔZ::Real)
    require_positive(:T_1, T_1, "K")
    require_positive(:T_feed, T_feed, "K")
    require_inflow(vbar)
    require_positive(:Pe_h, Pe_h, DIMENSIONLESS)
    require_positive(:ΔZ, ΔZ, "")
    a = vbar * Pe_h * ΔZ / 2
    return (T_1 + T_feed * a) / (1 + a)
end

"""
    inlet_face_temperature(T_1::Real, P_face::Real, vbar::Real, ncells::Integer, p::Haghpanah2013Parameters) -> Real

Gas temperature at the feed face Z = 0, K, with the heat Péclet number taken at the face
state itself (U1 (b)): the T̄_0.5 that satisfies `danckwerts_face_T` with
Pe_h = `Pe_h(p, P̄_0.5, T̄_0.5)` (SI Table 1, Eq. (54)), from the first cell's temperature
`T_1` (K), the face pressure `P_face` (Pa) and the dimensionless face velocity `vbar`
(1, positive into the bed) on `ncells` cells, with T̄_feed = T_feed/T_0. Since
Pe_h = κ P̄/T̄ with κ = Pe_h at (1, 1), the row becomes
T̄² + (b - T̄_1) T̄ - T̄_feed b = 0 with b = v̄ (ΔZ/2) κ P̄_0.5, which for v̄ ≥ 0 has one
positive root, T̄_1 at v̄ = 0. The row is applied only for inflow: an `ArgumentError` names
`vbar` if it is negative (X1 plan M28).
Ref: [haghpanah2013, SI Table 2; U1 (b); A2; SI Table 1; Eq. (54)]
"""
function inlet_face_temperature(T_1::Real, P_face::Real, vbar::Real, ncells::Integer, p::Haghpanah2013Parameters)
    require_positive(:T_1, T_1, "K")
    require_positive(:P_face, P_face, "Pa")
    require_positive(:ncells, ncells, "")
    require_inflow(vbar)
    Tbar_1, Tbar_feed = T_1 / T_0(p), p.column.T_feed / T_0(p)
    b = vbar * (1 / ncells) / 2 * Pe_h(p, 1, 1) * (P_face / P_0(p))
    s = Tbar_1 - b
    root = sqrt(s^2 + 4 * Tbar_feed * b)
    # The two forms of the positive root; each avoids cancellation for its sign of s.
    Tbar = s >= 0 ? (s + root) / 2 : 2 * Tbar_feed * b / (root - s)
    return T_0(p) * Tbar
end

"""
    face_concentration(P_face::Real, T_face::Real, c::ColumnParameters) -> Real

Total molar concentration of the gas at a face, mol m⁻³: P/(R T) at the face pressure
`P_face` (Pa) and temperature `T_face` (K), both positive, with this package's gas
constant R of `c` (Pa m³ mol⁻¹ K⁻¹, Table 3; decision 3, D005). Assumes an ideal gas.
Ref: [haghpanah2013, Eq. (54); Table 3]
"""
function face_concentration(P_face::Real, T_face::Real, c::ColumnParameters)
    require_positive(:P_face, P_face, "Pa")
    require_positive(:T_face, T_face, "K")
    return P_face / (c.R * T_face)
end

"""
    paper_step_amounts(Δt::AbstractVector{<:Real}, v::AbstractVector{<:Real}, P::AbstractVector{<:Real}, T::AbstractVector{<:Real}, y::AbstractMatrix{<:Real}, R::Real, p::Haghpanah2013Parameters) -> NTuple{2, Real}

Moles of (CO2, N2) across a bed face over the accepted steps of lengths `Δt` (s,
positive), mol, by Eqs. (62)-(64): (P_0 v_0/(R T_0)) ε A Σ_k [v̄_k y_i,k P̄_k/T̄_k] Δτ_k
times L/v_0 (E3), with Δτ_k = Δt_k v_0/L, from the face velocity `v` (m s⁻¹, positive in
the step's own direction, E4 (b)), the pressure `P` (Pa, positive) and temperature `T`
(K, positive) at which the face concentration is taken, the face mole fractions `y`
(2 × n, (CO2, N2); M3 for N2), each at the end of step k (right-endpoint rule, D007), and
the gas constant `R` (Pa m³ mol⁻¹ K⁻¹, positive) of the prefactor; the paper's own value
is `p.column.R`.
Ref: [haghpanah2013, Eqs. (62)-(64); E3; E4; M3]; D007
"""
function paper_step_amounts(
        Δt::AbstractVector{<:Real}, v::AbstractVector{<:Real}, P::AbstractVector{<:Real}, T::AbstractVector{<:Real},
        y::AbstractMatrix{<:Real}, R::Real, p::Haghpanah2013Parameters,
    )
    n = length(Δt)
    (length(v) == length(P) == length(T) == n && size(y) == (2, n)) || throw(
        ArgumentError(
            "Δt, v, P and T must have one entry per step and y be 2 × $n, got $(length(v)), $(length(P)), $(length(T)) and $(join(size(y), " × "))",
        ),
    )
    all(>(0), Δt) || throw(ArgumentError("Δt must be positive, got $(minimum(Δt)) s"))
    all(>(0), P) || throw(ArgumentError("P must be positive, got $(minimum(P)) Pa"))
    all(>(0), T) || throw(ArgumentError("T must be positive, got $(minimum(T)) K"))
    require_positive(:R, R, "Pa m³ mol⁻¹ K⁻¹")
    c = p.column
    P_ref, T_ref, v_ref = P_0(p), T_0(p), v_0(p)
    prefactor = P_ref * v_ref / (R * T_ref) * c.ε * A(c)
    sums = (zero(prefactor), zero(prefactor))
    for k in 1:n
        Δτ = Δt[k] * v_ref / c.L
        g = (v[k] / v_ref) * (P[k] / P_ref) / (T[k] / T_ref) * Δτ
        sums = (sums[1] + g * y[1, k], sums[2] + g * y[2, k])
    end
    return (prefactor * sums[1] * (c.L / v_ref), prefactor * sums[2] * (c.L / v_ref))
end

"""
    backflow_moles(rec::DeviceRecord) -> NamedTuple

The gas that flowed back into the bed through the device of `rec`, over its steps with
F < 0, mol, as positive amounts: `n` = -Σ F_k Δt_k and `n_CO2` = -Σ F_k y_up,CO2,k Δt_k,
at the composition Mocca gives it, that of the valve's boundary for an outlet (D009).
Ref: [haghpanah2013, SI Table 2, outlet rows]; D009
"""
function backflow_moles(rec::DeviceRecord)
    n = zero(eltype(rec.F))
    n_CO2 = zero(eltype(rec.F))
    for k in eachindex(rec.F)
        if rec.F[k] < 0
            n -= rec.F[k] * rec.Δt[k]
            n_CO2 -= rec.F[k] * rec.y_up[1, k] * rec.Δt[k]
        end
    end
    return (; n, n_CO2)
end

"""
    outlet_moles(rec::DeviceRecord, y_end::AbstractMatrix{<:Real}) -> NTuple{2, Real}

Moles of (CO2, N2) through an outlet device over the steps of `rec`, mol, as
`component_moles` but with every backflow step (F < 0) at the end cell's mole fractions
`y_end` (2 × n, one column per step of `rec`), as SI Table 2 sets the outlet face
composition whatever the sign of the flow; the steps with F ≥ 0 keep Mocca's upstream
composition. Used for purity and recovery with the backflow at the end cell's
composition (D009).
Ref: [haghpanah2013, SI Table 2, outlet rows; Eqs. (63), (64)]; D009
"""
function outlet_moles(rec::DeviceRecord, y_end::AbstractMatrix{<:Real})
    size(y_end) == size(rec.y_up) || throw(
        ArgumentError("y_end must be $(join(size(rec.y_up), " × ")) (CO2, N2 per step), got $(join(size(y_end), " × "))"),
    )
    n_CO2 = zero(promote_type(eltype(rec.F), eltype(y_end)))
    n_N2 = zero(n_CO2)
    for k in eachindex(rec.F)
        y = rec.F[k] < 0 ? view(y_end, :, k) : view(rec.y_up, :, k)
        n_CO2 += rec.F[k] * y[1] * rec.Δt[k]
        n_N2 += rec.F[k] * y[2] * rec.Δt[k]
    end
    return (n_CO2, n_N2)
end
