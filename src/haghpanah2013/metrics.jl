# Cycle metrics of the haghpanah2013 case, Eqs. (60)-(72), from device records and face
# values. The time integrals of Eqs. (62)-(69) are sums over the solver's accepted steps
# with the value at the end of each step (right-endpoint rule, plan Q2; D007), a
# discretisation choice: the paper integrates continuously.

"""
    J_PER_KWH

Joules per kilowatt hour, J kWh⁻¹: unit conversion for output in kWh t⁻¹ only.
"""
const J_PER_KWH = 3.6e6

"""
    KG_PER_TONNE

Kilograms per metric tonne, kg t⁻¹: unit conversion for output in kWh t⁻¹ only.
"""
const KG_PER_TONNE = 1.0e3

"""
    CSS_TOLERANCE_PERCENT

Threshold of the cyclic CO2 mass balance error, percent: a cycle counts towards cyclic
steady state while its error is strictly below it. Ref: [haghpanah2013, U7]; D001
"""
const CSS_TOLERANCE_PERCENT = 0.5

"""
    CSS_CONSECUTIVE_CYCLES

Number of consecutive cycles whose CO2 mass balance error must lie below
`CSS_TOLERANCE_PERCENT` for cyclic steady state. Ref: [haghpanah2013, U7]; D001
"""
const CSS_CONSECUTIVE_CYCLES = 5

"""
    component_moles(rec::DeviceRecord) -> NTuple{2, Real}

Moles of (CO2, N2) that crossed the device of `rec` in its own direction over the steps
of `rec`, in mol: Σ_k F_k y_up,i,k Δt_k. This is Eqs. (62)-(64) with the factor L/v_0 of
E3, so the result is an amount per step, and with the flow positive in the step's own
direction (E4 (b)): for the extract device in the evacuation, towards Z = 0. Steps with
backflow (F < 0) subtract, with the composition of the device's outlet port. Eq. (64)
with y_N2 gives the N2 amount (M3). The integral is the right-endpoint sum over the
accepted steps (plan Q2). F and y_up are Mocca's device flows at the bed ends, not the
face values the equations print (D008), and a backflow through an outlet valve carries
the valve's boundary gas (D009).
Ref: [haghpanah2013, Eqs. (62)-(64); E3; E4; M3]; D007; D008; D009
"""
function component_moles(rec::DeviceRecord)
    n_CO2 = zero(eltype(rec.F))
    n_N2 = zero(eltype(rec.F))
    for k in eachindex(rec.F)
        n_CO2 += rec.F[k] * rec.y_up[1, k] * rec.Δt[k]
        n_N2 += rec.F[k] * rec.y_up[2, k] * rec.Δt[k]
    end
    return (n_CO2, n_N2)
end

"""
    purity(n_evac::NTuple{2, Real}) -> Real

CO2 purity of the evacuation product, as a fraction (unit 1, not percent), from its
amounts `n_evac` = (CO2, N2) in mol, which must have a positive sum.
Ref: [haghpanah2013, Eq. (60); M3]
"""
function purity(n_evac::NTuple{2, Real})
    total = n_evac[1] + n_evac[2]
    total > 0 || throw(ArgumentError("n_evac must have a positive sum, got $total mol"))
    return n_evac[1] / total
end

"""
    recovery(n_CO2_evac::Real, n_CO2_press::Real, n_CO2_ads::Real) -> Real

CO2 recovery as a fraction (unit 1, not percent): the CO2 leaving in the evacuation
`n_CO2_evac` over the CO2 fed in the pressurisation `n_CO2_press` and adsorption
`n_CO2_ads`, all in mol. The CO2 fed must be positive.
Ref: [haghpanah2013, Eq. (61)]
"""
function recovery(n_CO2_evac::Real, n_CO2_press::Real, n_CO2_ads::Real)
    fed = n_CO2_press + n_CO2_ads
    fed > 0 || throw(ArgumentError("the CO2 fed n_CO2_press + n_CO2_ads must be positive, got $fed mol"))
    return n_CO2_evac / fed
end

"""
    face_flow(rec::DeviceRecord) -> Vector{<:Real}

Volumetric flow at the bed face of each step of `rec`, m³ s⁻¹: F / c_up, which equals
ε π r_in² v at the face, the Q of Eqs. (66)-(69), with v the interstitial velocity. Used
for the valve steps (pressurisation, blowdown, evacuation; plan Q2); the adsorption step
uses v̄ = 1 instead (Eq. 14), or, in the MPC plant, each segment's own v_feed (D012).
Ref: [haghpanah2013, Eqs. (66)-(69)]
"""
face_flow(rec::DeviceRecord) = rec.F ./ rec.c_up

"""
    inlet_face_pressure(P_1::Real, v::Real, ncells::Integer, c::ColumnParameters) -> Real

Pressure at the inlet face Z = 0, Pa, from the pressure `P_1` of the first cell (Pa), the
interstitial velocity `v` at the face (m s⁻¹) and the number of cells `ncells`: Eq. (36)
in dimensional form, P_0.5 = P_1 + v (Δz/2) μ / K_D, with Δz = L/ncells and the
coefficient K_D = `darcy_coefficient(c)` of Eq. (6). Assumes the half-cell
approximation of Eq. (32), Darcy flow between the face and the first cell centre, a
uniform grid, uniform voidage and a constant viscosity (spec Assumptions 4, 8, 9).
Ref: [haghpanah2013, Eqs. (6), (32), (36); SI Table 2]
"""
function inlet_face_pressure(P_1::Real, v::Real, ncells::Integer, c::ColumnParameters)
    P_1 > 0 || throw(ArgumentError("P_1 must be positive, got $P_1 Pa"))
    ncells >= 1 || throw(ArgumentError("ncells must be at least 1, got $ncells"))
    Δz = c.L / ncells
    return P_1 + v * (Δz / 2) * c.μ / darcy_coefficient(c)
end

"""
    step_energy(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters, ratio::Function, counts::Function) -> Real

(1/η) γ/(γ-1) Σ_k Q_k P_k [ratio(P_k)^((γ-1)/γ) - 1] Δt_k in J, over the steps `k` where
`counts(P_k)` holds; the others add 0. `Q` is the face volumetric flow in m³ s⁻¹, `P` the
face pressure in Pa and `Δt` the step lengths in s. The common form of Eqs. (66)-(69),
right-endpoint sum over the steps (plan Q2).
Ref: [haghpanah2013, Eqs. (66)-(69)]; D007
"""
function step_energy(
        Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real},
        e::EnergyParameters, ratio::Function, counts::Function,
    )
    length(Q) == length(P) == length(Δt) ||
        throw(ArgumentError("Q, P and Δt must have equal lengths, got $(length(Q)), $(length(P)), $(length(Δt))"))
    all(>(0), P) || throw(ArgumentError("P must be positive, got $(minimum(P)) Pa"))
    k_exp = (e.γ - 1) / e.γ
    total = zero(promote_type(eltype(Q), eltype(P), eltype(Δt), typeof(k_exp)))
    for k in eachindex(Q, P, Δt)
        if counts(P[k])
            total += Q[k] * P[k] * (ratio(P[k])^k_exp - 1) * Δt[k]
        end
    end
    return total / (e.η * k_exp)
end

"""
    E_press(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters) -> Real

Energy of the pressurisation step, J, from the face volumetric flow `Q` (m³ s⁻¹) and the
pressure `P` (Pa) at Z = 0 at the end of each step of length `Δt` (s): compression from
P_f to P. The integrand is 0 while P ≤ P_f, applied at each step (U8 (a)).
Ref: [haghpanah2013, Eq. (66); U8]
"""
function E_press(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters)
    return step_energy(Q, P, Δt, e, P_k -> P_k / e.P_f, P_k -> P_k > e.P_f)
end

"""
    E_ads(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters) -> Real

Energy of the adsorption step, J, from the face volumetric flow `Q` (m³ s⁻¹) and the
pressure `P` (Pa) at Z = 0 at the end of each step of length `Δt` (s): compression from
P_f to P, as printed, with no zero branch, so steps with P < P_f subtract. For the
adsorption step, Q = ε π r_in² v_feed (v̄ = 1, Eq. 14; in the MPC plant, each segment's
own v_feed, D012) and P from `inlet_face_pressure` (plan Q2).
Ref: [haghpanah2013, Eq. (67)]
"""
function E_ads(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters)
    return step_energy(Q, P, Δt, e, P_k -> P_k / e.P_f, P_k -> true)
end

"""
    E_bd(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters) -> Real

Energy of the blowdown step, J, from the face volumetric flow `Q` (m³ s⁻¹) and the
pressure `P` (Pa) at Z = 1 at the end of each step of length `Δt` (s): evacuation from P
to P_atm. The integrand is 0 while P ≥ P_atm (printed as 1 bar), applied at each step
(U8 (a)).
Ref: [haghpanah2013, Eq. (68); U8]
"""
function E_bd(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters)
    return step_energy(Q, P, Δt, e, P_k -> e.P_atm / P_k, P_k -> P_k < e.P_atm)
end

"""
    E_evac(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters) -> Real

Energy of the evacuation step, J, from the face volumetric flow `Q` (m³ s⁻¹), positive
towards Z = 0 (E4 (b)), and the pressure `P` (Pa) at Z = 0 at the end of each step of
length `Δt` (s): evacuation from P to P_atm. The integrand is 0 while P ≥ P_atm (E5 (a)),
applied at each step; steps with backflow (Q < 0) subtract, as printed.
Ref: [haghpanah2013, Eq. (69); E4; E5]
"""
function E_evac(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters)
    return step_energy(Q, P, Δt, e, P_k -> e.P_atm / P_k, P_k -> P_k < e.P_atm)
end

"""
    E_T(E_total::Real, n_CO2_evac::Real, e::EnergyParameters) -> Real

Specific energy, J kg⁻¹: the energy of the four steps `E_total` (J) over the mass of CO2
in the evacuation product, `n_CO2_evac` (mol, positive) times M_CO2 (kg mol⁻¹, M4).
Convert to kWh t⁻¹ only at output, with `kWh_per_t`.
Ref: [haghpanah2013, Eq. (70); M4]
"""
function E_T(E_total::Real, n_CO2_evac::Real, e::EnergyParameters)
    n_CO2_evac > 0 || throw(ArgumentError("n_CO2_evac must be positive, got $n_CO2_evac mol"))
    return E_total / (n_CO2_evac * e.M_CO2)
end

"""
    kWh_per_t(x::Real) -> Real

A specific energy `x` in J kg⁻¹ converted to kWh t⁻¹, for output only.
"""
kWh_per_t(x::Real) = x * KG_PER_TONNE / J_PER_KWH

"""
    productivity(n_CO2_evac::Real, c::ColumnParameters, t_cycle::Real) -> Real

Productivity, mol m⁻³ s⁻¹: the CO2 in the evacuation product per cycle, `n_CO2_evac`
(mol), over the bed volume π r_in² L (M5 (a); m³) and the cycle time `t_cycle` (s,
positive; t_press + t_ads + t_bd + t_evac, U9).
Ref: [haghpanah2013, Eq. (71); M5; U9]
"""
function productivity(n_CO2_evac::Real, c::ColumnParameters, t_cycle::Real)
    t_cycle > 0 || throw(ArgumentError("t_cycle must be positive, got $t_cycle s"))
    return n_CO2_evac / (A(c) * c.L * t_cycle)
end

"""
    energy_penalty(E_T::Real, e::EnergyParameters) -> Real

Energy penalty, unit 1: the power to capture the plant's CO2, the specific energy `E_T`
(J kg⁻¹) times the captured fraction of the CO2 the plant emits (kg s⁻¹), over the
plant's power output P_plant (W). Ref: [haghpanah2013, Eq. (72); M6]
"""
energy_penalty(E_T::Real, e::EnergyParameters) = E_T * e.capture_fraction * e.m_dot_CO2_emitted / e.P_plant

"""
    css_error(n_CO2_in::Real, n_CO2_out::Real) -> Real

Cyclic CO2 mass balance error of one cycle, percent: |in - out| / in × 100, with
`n_CO2_in` (mol, positive) the CO2 fed in the pressurisation and adsorption (Eq. 62) and
`n_CO2_out` (mol) the CO2 leaving in the adsorption, blowdown (Eq. 63) and evacuation
(Eq. 64). Ref: [haghpanah2013, U7]; [estupinanperez2019, Eq. (1)]; D001
"""
function css_error(n_CO2_in::Real, n_CO2_out::Real)
    n_CO2_in > 0 || throw(ArgumentError("n_CO2_in must be positive, got $n_CO2_in mol"))
    return abs(n_CO2_in - n_CO2_out) / n_CO2_in * 100
end

"""
    css_reached(errors::AbstractVector{<:Real}) -> Union{Nothing, Int}

The first cycle (counted from 1) that ends a run of `CSS_CONSECUTIVE_CYCLES` consecutive
cycles whose CO2 mass balance errors `errors` (percent, one per cycle, non-negative) are
strictly below `CSS_TOLERANCE_PERCENT`, or `nothing` if there is none. No minimum number
of cycles beyond the run itself (plan Q4).
Ref: [haghpanah2013, U7]; [pai2020, p. 4]; D001
"""
function css_reached(errors::AbstractVector{<:Real})
    all(>=(0), errors) || throw(ArgumentError("errors must be non-negative, got $(minimum(errors)) %"))
    consecutive = 0
    for (cycle, err) in enumerate(errors)
        consecutive = err < CSS_TOLERANCE_PERCENT ? consecutive + 1 : 0
        consecutive == CSS_CONSECUTIVE_CYCLES && return cycle
    end
    return nothing
end
