# Isotherm of the haghpanah2013 case: the dual-site Langmuir equilibrium of Eqs. (37)-(39)
# on the E1 (a) basis and the heat of adsorption of M1 (D008, superseding D002), as a
# Mocca isotherm. The gas constant is the spec's R (Table 3; decision 3), never Mocca's
# GAS_CONSTANT.

"""
    Haghpanah2013Isotherm{T} <: Mocca.AbstractIsotherm

The dual-site Langmuir isotherm of Eqs. (37)-(39), per component in the order (CO2, N2),
with the heat of adsorption of M1 (D008, superseding D002). Saturation concentrations
are per m³ of adsorbent, ρ_s times Table 2 (E1 (a)).
Ref: [haghpanah2013, Eqs. (37)-(39); Table 2; E1; M1]

# Fields
- `q_sb::NTuple{2, T}`: site-1 saturation concentration, mol m⁻³ of adsorbent.
- `q_sd::NTuple{2, T}`: site-2 saturation concentration, mol m⁻³ of adsorbent.
- `b_0::NTuple{2, T}`: site-1 pre-exponential of Eq. (38), m³ mol⁻¹.
- `d_0::NTuple{2, T}`: site-2 pre-exponential of Eq. (39), m³ mol⁻¹.
- `ΔU_b::NTuple{2, T}`: ΔU_b,i of Eq. (38), J mol⁻¹.
- `ΔU_d::NTuple{2, T}`: ΔU_d,i of Eq. (39), J mol⁻¹.
- `R::T`: universal gas constant of the Arrhenius factors and of M1, J mol⁻¹ K⁻¹.

Constructed positionally in field order, `Haghpanah2013Isotherm(q_sb, q_sd, b_0, d_0,
ΔU_b, ΔU_d, R)`, each pair a (CO2, N2) tuple of reals, promoted to a common type; or from
the Table 2 parameters with `Haghpanah2013Isotherm(p::IsothermParameters, ρ_s, R)`.
Saturation concentrations and pre-exponentials must be non-negative, and `R` positive.
"""
struct Haghpanah2013Isotherm{T <: Real} <: Mocca.AbstractIsotherm
    q_sb::NTuple{2, T}
    q_sd::NTuple{2, T}
    b_0::NTuple{2, T}
    d_0::NTuple{2, T}
    ΔU_b::NTuple{2, T}
    ΔU_d::NTuple{2, T}
    R::T
    function Haghpanah2013Isotherm{T}(
            q_sb::Tuple{Real, Real}, q_sd::Tuple{Real, Real}, b_0::Tuple{Real, Real},
            d_0::Tuple{Real, Real}, ΔU_b::Tuple{Real, Real}, ΔU_d::Tuple{Real, Real}, R::Real,
        ) where {T <: Real}
        require_nonnegative(:q_sb, q_sb, "mol m⁻³")
        require_nonnegative(:q_sd, q_sd, "mol m⁻³")
        require_nonnegative(:b_0, b_0, "m³ mol⁻¹")
        require_nonnegative(:d_0, d_0, "m³ mol⁻¹")
        require_positive(:R, R, "J mol⁻¹ K⁻¹")
        return new{T}(
            pair_of(T, q_sb), pair_of(T, q_sd), pair_of(T, b_0), pair_of(T, d_0),
            pair_of(T, ΔU_b), pair_of(T, ΔU_d), R,
        )
    end
end

"""
    Haghpanah2013Isotherm(q_sb::Tuple{Real, Real}, q_sd::Tuple{Real, Real}, b_0::Tuple{Real, Real}, d_0::Tuple{Real, Real}, ΔU_b::Tuple{Real, Real}, ΔU_d::Tuple{Real, Real}, R::Real) -> Haghpanah2013Isotherm

The isotherm with every entry promoted to a common number type; units as in the struct's
fields.
"""
function Haghpanah2013Isotherm(
        q_sb::Tuple{Real, Real}, q_sd::Tuple{Real, Real}, b_0::Tuple{Real, Real},
        d_0::Tuple{Real, Real}, ΔU_b::Tuple{Real, Real}, ΔU_d::Tuple{Real, Real}, R::Real,
    )
    T = promote_type(map(typeof, (q_sb..., q_sd..., b_0..., d_0..., ΔU_b..., ΔU_d..., R))...)
    return Haghpanah2013Isotherm{T}(q_sb, q_sd, b_0, d_0, ΔU_b, ΔU_d, R)
end

"""
    Haghpanah2013Isotherm(p::IsothermParameters, ρ_s::Real, R::Real) -> Haghpanah2013Isotherm

The isotherm of the Table 2 parameters `p`, with the saturation concentrations
(mol kg⁻¹) converted once to mol m⁻³ of adsorbent by the adsorbent density `ρ_s`
(kg m⁻³), and the gas constant `R` (J mol⁻¹ K⁻¹). Ref: [haghpanah2013, Table 2; E1 (a)]
"""
function Haghpanah2013Isotherm(p::IsothermParameters, ρ_s::Real, R::Real)
    require_positive(:ρ_s, ρ_s, "kg m⁻³")
    return Haghpanah2013Isotherm(ρ_s .* p.q_sb, ρ_s .* p.q_sd, p.b_0, p.d_0, p.ΔU_b, p.ΔU_d, R)
end

"""
    haghpanah2013_isotherm(p::Haghpanah2013Parameters) -> Haghpanah2013Isotherm

The isotherm of the parameter set `p`: Table 2, the adsorbent density ρ_s and the gas
constant R of Table 3. Ref: [haghpanah2013, Eqs. (37)-(39); Tables 2, 3; E1 (a)]
"""
haghpanah2013_isotherm(p::Haghpanah2013Parameters) = Haghpanah2013Isotherm(p.isotherm, p.column.ρ_s, p.column.R)

"""
    affinity(k_0::Real, ΔU::Real, R::Real, T::Real) -> Real

The site affinity k_0 exp(-ΔU/(R T)) in m³ mol⁻¹, for a pre-exponential `k_0` in
m³ mol⁻¹, an internal energy of adsorption `ΔU` in J mol⁻¹, the gas constant `R` in
J mol⁻¹ K⁻¹ and the temperature `T` in K: b_i of Eq. (38) or d_i of Eq. (39).
Ref: [haghpanah2013, Eqs. (38), (39)]
"""
affinity(k_0::Real, ΔU::Real, R::Real, T::Real) = k_0 * exp(-ΔU / (R * T))

"""
    q_star(iso::Haghpanah2013Isotherm, c::Union{AbstractVector{<:Real}, Tuple{Real, Real}}, T::Real) -> NTuple{2, Real}

The equilibrium solid concentrations (q*_CO2, q*_N2) in mol m⁻³ of adsorbent, at the gas
concentrations `c` = (c_CO2, c_N2) in mol m⁻³ and the temperature `T` in K, with the
affinities of Eqs. (38), (39) at the isotherm's own R. The sums of Eq. (37) run over both
components (competitive adsorption).
Ref: [haghpanah2013, Eqs. (37)-(39)]
"""
function q_star(iso::Haghpanah2013Isotherm, c::Union{AbstractVector{<:Real}, Tuple{Real, Real}}, T::Real)
    b = (affinity(iso.b_0[1], iso.ΔU_b[1], iso.R, T), affinity(iso.b_0[2], iso.ΔU_b[2], iso.R, T))
    d = (affinity(iso.d_0[1], iso.ΔU_d[1], iso.R, T), affinity(iso.d_0[2], iso.ΔU_d[2], iso.R, T))
    sum_b = b[1] * c[1] + b[2] * c[2]
    sum_d = d[1] * c[1] + d[2] * c[2]
    return (
        iso.q_sb[1] * b[1] * c[1] / (1 + sum_b) + iso.q_sd[1] * d[1] * c[1] / (1 + sum_d),
        iso.q_sb[2] * b[2] * c[2] / (1 + sum_b) + iso.q_sd[2] * d[2] * c[2] / (1 + sum_d),
    )
end

"""
    heat_of_adsorption(iso::Haghpanah2013Isotherm, T::Real) -> NTuple{2, Real}

The heat of adsorption (ΔH_CO2, ΔH_N2) = ΔU_b,i − R T in J mol⁻¹ at the local temperature
`T` in K, site 1 only, with the isotherm's R; negative for exothermic adsorption.
Ref: [haghpanah2013, M1]; D008 (supersedes D002)
"""
heat_of_adsorption(iso::Haghpanah2013Isotherm, T::Real) = (iso.ΔU_b[1] - iso.R * T, iso.ΔU_b[2] - iso.R * T)

"""
    Mocca.compute_equilibrium(iso::Haghpanah2013Isotherm, C::Union{AbstractVector{<:Real}, Tuple{Real, Real}}, T::Real) -> NTuple{2, Real}

Mocca's equilibrium hook: `q_star(iso, C, T)`, loadings in mol m⁻³ of adsorbent at the
concentrations `C` in mol m⁻³ and the temperature `T` in K.
Ref: [haghpanah2013, Eqs. (37)-(39)]
"""
function Mocca.compute_equilibrium(iso::Haghpanah2013Isotherm, C::Union{AbstractVector{<:Real}, Tuple{Real, Real}}, T::Real)
    return q_star(iso, C, T)
end

"""
    Mocca.compute_enthalpy(iso::Haghpanah2013Isotherm, C::Union{AbstractVector{<:Real}, Tuple{Real, Real}}, T::Real) -> NTuple{2, Real}

Mocca's heat-of-adsorption hook: `heat_of_adsorption(iso, T)` in J mol⁻¹ at the
temperature `T` in K, independent of the concentrations `C` (mol m⁻³).
Ref: [haghpanah2013, M1]; D008 (supersedes D002)
"""
function Mocca.compute_enthalpy(iso::Haghpanah2013Isotherm, C::Union{AbstractVector{<:Real}, Tuple{Real, Real}}, T::Real)
    return heat_of_adsorption(iso, T)
end
