# The step energies of [pai2021, Eqs. (S10)-(S13)] with the efficiency inside the time
# sum, for the item 4 energy comparator (docs/plans/mpc-official-runs.md, question 8 (a)).

const PAI2021_STEPS = (:press, :ads, :blo, :evac)

"""
    pai2021_step_form(step::Symbol, e::EnergyParameters) -> Tuple{Function, Function}

The bracket's pressure ratio and the counting rule of the step `step` (`:press`, `:ads`,
`:blo` or `:evac`), each a function of the pressure P (Pa). The compression steps
(Eqs. (S10), (S13)) compress from P_atm to P, and count only while P > P_atm; the vacuum
steps (Eqs. (S11), (S12)) discharge from P to P_atm (U3), and count only while P < P_atm:
the integrand is 0 while the bracket is negative or zero (U7 (a)). P_atm is e.P_atm
(U5); e.P_f is never read. An `ArgumentError` for any other step name.
Ref: [pai2021, Eqs. (S10)-(S13); U3; U5; U7]
"""
function pai2021_step_form(step::Symbol, e::EnergyParameters)
    if step === :press || step === :ads
        return (P_k -> P_k / e.P_atm, P_k -> P_k > e.P_atm)
    elseif step === :blo || step === :evac
        return (P_k -> e.P_atm / P_k, P_k -> P_k < e.P_atm)
    end
    throw(ArgumentError("unknown step $(repr(step)); expected one of $(join(repr.(PAI2021_STEPS), ", "))"))
end

"""
    pai2021_step_energy(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters, efficiency::Function, step::Symbol) -> Real

γ/(γ-1) Σ_k Q_k P_k [ratio(P_k)^((γ-1)/γ) - 1] Δt_k / efficiency(P_k) in J, over the steps `k`
that count (`pai2021_step_form`); the others add 0 and `efficiency` is not evaluated at them.
`Q` is the volumetric flow ε π r_in² v at the step's column end in m³ s⁻¹, `P` the
pressure there in Pa (U4), `Δt` the step lengths in s, and `efficiency` the efficiency η (unit 1)
as a function of the pressure in Pa, evaluated at each counted P_k (A4 (b), U1). The
time integral is a right-endpoint sum over the steps (deviation D036). γ is e.γ. The sum
is accumulated in the type promoted from `Q`, `P`, `Δt`, γ and the efficiency's value.
Ref: [pai2021, Eqs. (S10)-(S13); A4; U1; U4; U7]; D036
"""
function pai2021_step_energy(
        Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real},
        e::EnergyParameters, efficiency::Function, step::Symbol,
    )
    length(Q) == length(P) == length(Δt) ||
        throw(ArgumentError("Q, P and Δt must have equal lengths, got $(length(Q)), $(length(P)), $(length(Δt))"))
    all(>(0), P) || throw(ArgumentError("P must be positive, got $(minimum(P)) Pa"))
    ratio, counts = pai2021_step_form(step, e)
    k_exp = (e.γ - 1) / e.γ
    # The efficiency's value type, inferred without evaluating it at an uncounted step; when
    # inference gives no concrete type, the accumulator widens on the first counted term.
    T_eta = Base.promote_op(efficiency, eltype(P))
    total = zero(promote_type(eltype(Q), eltype(P), eltype(Δt), typeof(k_exp), isconcretetype(T_eta) ? T_eta : Bool))
    for k in eachindex(Q, P, Δt)
        if counts(P[k])
            total += Q[k] * P[k] * (ratio(P[k])^k_exp - 1) * Δt[k] / efficiency(P[k])
        end
    end
    return total / k_exp
end

"""
    pai2021_E_press(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters, efficiency::Function) -> Real

Energy of the pressurisation step, J: compression from P_atm to the pressure `P` (Pa) at
z = 0, with the volumetric flow `Q` (m³ s⁻¹) there, over steps of length `Δt` (s) that
cover the pressurisation step's own duration (A5); the efficiency `efficiency(P)` (unit 1, P in
Pa) inside the sum. The integrand is 0 while P ≤ P_atm (U7 (a)).
Ref: [pai2021, Eq. (S13); A3; A4; A5; U4; U5; U7]; D036
"""
function pai2021_E_press(
        Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters, efficiency::Function,
    )
    return pai2021_step_energy(Q, P, Δt, e, efficiency, :press)
end

"""
    pai2021_E_ads(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters, efficiency::Function) -> Real

Energy of the adsorption step, J: compression from P_atm to the pressure `P` (Pa) at
z = 0, with the volumetric flow `Q` (m³ s⁻¹) there, over steps of length `Δt` (s); the
efficiency `efficiency(P)` (unit 1, P in Pa) inside the sum. The integrand is 0 while P ≤ P_atm
(U7 (a)), unlike [haghpanah2013, Eq. (67)].
Ref: [pai2021, Eq. (S10); A3; A4; U4; U5; U7]; D036
"""
function pai2021_E_ads(
        Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters, efficiency::Function,
    )
    return pai2021_step_energy(Q, P, Δt, e, efficiency, :ads)
end

"""
    pai2021_E_blo(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters, efficiency::Function) -> Real

Energy of the blowdown step, J: a vacuum pump from the pressure `P` (Pa) at z = L to
P_atm, with the volumetric flow `Q` (m³ s⁻¹) there, over steps of length `Δt` (s); the
efficiency `efficiency(P)` (unit 1, P in Pa) inside the sum. The integrand is 0 while
P ≥ P_atm (U7 (a)).
Ref: [pai2021, Eq. (S11); A4; U3; U4; U5; U7]; D036
"""
function pai2021_E_blo(
        Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters, efficiency::Function,
    )
    return pai2021_step_energy(Q, P, Δt, e, efficiency, :blo)
end

"""
    pai2021_E_evac(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters, efficiency::Function) -> Real

Energy of the evacuation step, J: a vacuum pump from the pressure `P` (Pa) at z = 0 to
P_atm, with the volumetric flow `Q` (m³ s⁻¹) there, positive towards z = 0 (U4), over
steps of length `Δt` (s); the efficiency `efficiency(P)` (unit 1, P in Pa) inside the sum. The
integrand is 0 while P ≥ P_atm (U7 (a)).
Ref: [pai2021, Eq. (S12); A4; U3; U4; U5; U7]; D036
"""
function pai2021_E_evac(
        Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, e::EnergyParameters, efficiency::Function,
    )
    return pai2021_step_energy(Q, P, Δt, e, efficiency, :evac)
end

"""
    eta_pressure_max(P::AbstractVector{<:Real}, e::EnergyParameters, step::Symbol) -> Union{Real, Nothing}

The highest pressure (Pa) in `P` at which the step `step` (`:press`, `:ads`, `:blo` or
`:evac`) evaluates the efficiency: the largest counted P_k under U7 (a), or `nothing`
if no step counts. Reported with the energies, since above 5.0e5 Pa the efficiency is
the extended expression of D037 (decision 9 of 2026-12-31).
Ref: [pai2021, U7]; D037
"""
function eta_pressure_max(P::AbstractVector{<:Real}, e::EnergyParameters, step::Symbol)
    _, counts = pai2021_step_form(step, e)
    counted = filter(counts, P)
    return isempty(counted) ? nothing : maximum(counted)
end
