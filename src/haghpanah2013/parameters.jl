# Parameters of the haghpanah2013 case: the five groups of spec Secs. 8.1-8.5 (with the
# constants of 12.4 M4 and M6), their accessors, and departures from the stated inputs
# (decision 9 of docs/plans/haghpanah2013-reproduction.md). Component order everywhere:
# (CO2, N2). SI units throughout.

"""
    ParameterGroup{T <: Real}

Supertype of the five parameter groups of the haghpanah2013 case, parametric in the
number type `T`.
"""
abstract type ParameterGroup{T <: Real} end

"""
    require_positive(name::Symbol, value::Real, unit::AbstractString) -> Real

`value`, or an `ArgumentError` naming `name`, the value and its SI `unit` if it is not
positive.
"""
function require_positive(name::Symbol, value::Real, unit::AbstractString)
    value > 0 || throw(ArgumentError("$name must be positive, got $(with_unit(value, unit))"))
    return value
end

"""
    require_nonnegative(name::Symbol, value::Union{Real, Tuple{Vararg{Real}}}, unit::AbstractString) -> Union{Real, Tuple}

`value`, or an `ArgumentError` naming `name`, the value and its SI `unit` if it, or any
entry of it, is negative.
"""
function require_nonnegative(name::Symbol, value::Union{Real, Tuple{Vararg{Real}}}, unit::AbstractString)
    all(>=(0), value) || throw(ArgumentError("$name must be non-negative, got $(with_unit(value, unit))"))
    return value
end

"""
    require_open_unit_interval(name::Symbol, value::Real) -> Real

`value`, or an `ArgumentError` naming `name` and the value (dimensionless) if it lies
outside (0, 1).
"""
function require_open_unit_interval(name::Symbol, value::Real)
    0 < value < 1 || throw(ArgumentError("$name must lie in the open interval (0, 1), got $value (dimensionless)"))
    return value
end

"""
    require_fraction(name::Symbol, value::Real; closed_low::Bool) -> Real

`value`, or an `ArgumentError` naming `name` and the value (dimensionless) if it lies
outside [0, 1] (`closed_low = true`) or (0, 1] (`closed_low = false`).
"""
function require_fraction(name::Symbol, value::Real; closed_low::Bool)
    inside = (closed_low ? value >= 0 : value > 0) && value <= 1
    interval = closed_low ? "[0, 1]" : "(0, 1]"
    inside || throw(ArgumentError("$name must lie in $interval, got $value (dimensionless)"))
    return value
end

"""
    with_unit(value::Any, unit::AbstractString) -> String

`value` followed by its SI `unit`, or `value` alone for an empty `unit`.
"""
with_unit(value::Any, unit::AbstractString) = isempty(unit) ? string(value) : "$value $unit"

"""
    pair_of(::Type{T}, values::Tuple{Real, Real}) -> NTuple{2, T} where {T <: Real}

The (CO2, N2) pair `values` converted to `T`.
"""
pair_of(::Type{T}, values::Tuple{Real, Real}) where {T <: Real} = (convert(T, values[1]), convert(T, values[2]))

"""
    number_type(group::ParameterGroup) -> Type

The number type `T` of a `ParameterGroup{T}`.
"""
number_type(::ParameterGroup{T}) where {T} = T

"""
    with_number_type(::Type{T}, group::ParameterGroup) -> ParameterGroup{T} where {T <: Real}

A copy of `group` with every value converted to `T`, through the validating constructor.
"""
function with_number_type(::Type{T}, group::ParameterGroup) where {T <: Real}
    return rebuild(group, T, Tuple(getfield(group, field) for field in fieldnames(typeof(group))))
end

"""
    rebuild(group::ParameterGroup, ::Type{T}, values::Tuple) -> ParameterGroup{T} where {T <: Real}

A group of the same kind as `group` and number type `T` holding `values`, in field order,
built through its validating constructor.
"""
function rebuild(group::ParameterGroup, ::Type{T}, values::Tuple) where {T <: Real}
    return Base.typename(typeof(group)).wrapper{T}(values...)
end

"""
    IsothermParameters{T}

Dual-site Langmuir parameters of Table 2, per component in the order (CO2, N2), as in the
spec's SI column. Ref: [haghpanah2013, Table 2; Sec. 8.1]

# Fields
- `b_0::NTuple{2, T}`: site-1 pre-exponential of Eq. (38), m³ mol⁻¹.
- `d_0::NTuple{2, T}`: site-2 pre-exponential of Eq. (39), m³ mol⁻¹.
- `ΔU_b::NTuple{2, T}`: ΔU_b,i of Eq. (38), J mol⁻¹.
- `ΔU_d::NTuple{2, T}`: ΔU_d,i of Eq. (39), J mol⁻¹.
- `q_sb::NTuple{2, T}`: site-1 saturation concentration, mol kg⁻¹ of adsorbent (E1: not
  yet multiplied by ρ_s).
- `q_sd::NTuple{2, T}`: site-2 saturation concentration, mol kg⁻¹ of adsorbent (E1).

Constructed positionally in field order, `IsothermParameters(b_0, d_0, ΔU_b, ΔU_d, q_sb,
q_sd)`, each a (CO2, N2) tuple of reals promoted to a common type. Pre-exponentials and
saturation concentrations must be non-negative.
"""
struct IsothermParameters{T} <: ParameterGroup{T}
    b_0::NTuple{2, T}
    d_0::NTuple{2, T}
    ΔU_b::NTuple{2, T}
    ΔU_d::NTuple{2, T}
    q_sb::NTuple{2, T}
    q_sd::NTuple{2, T}
    function IsothermParameters{T}(
            b_0::Tuple{Real, Real}, d_0::Tuple{Real, Real}, ΔU_b::Tuple{Real, Real},
            ΔU_d::Tuple{Real, Real}, q_sb::Tuple{Real, Real}, q_sd::Tuple{Real, Real},
        ) where {T <: Real}
        require_nonnegative(:b_0, b_0, "m³ mol⁻¹")
        require_nonnegative(:d_0, d_0, "m³ mol⁻¹")
        require_nonnegative(:q_sb, q_sb, "mol kg⁻¹")
        require_nonnegative(:q_sd, q_sd, "mol kg⁻¹")
        return new{T}(
            pair_of(T, b_0), pair_of(T, d_0), pair_of(T, ΔU_b), pair_of(T, ΔU_d),
            pair_of(T, q_sb), pair_of(T, q_sd),
        )
    end
end

"""
    IsothermParameters(b_0::Tuple{Real, Real}, d_0::Tuple{Real, Real}, ΔU_b::Tuple{Real, Real}, ΔU_d::Tuple{Real, Real}, q_sb::Tuple{Real, Real}, q_sd::Tuple{Real, Real}) -> IsothermParameters

The isotherm parameters with every entry promoted to a common number type; units as in
the struct's fields.
"""
function IsothermParameters(
        b_0::Tuple{Real, Real}, d_0::Tuple{Real, Real}, ΔU_b::Tuple{Real, Real},
        ΔU_d::Tuple{Real, Real}, q_sb::Tuple{Real, Real}, q_sd::Tuple{Real, Real},
    )
    T = promote_type(map(typeof, (b_0..., d_0..., ΔU_b..., ΔU_d..., q_sb..., q_sd...))...)
    return IsothermParameters{T}(b_0, d_0, ΔU_b, ΔU_d, q_sb, q_sd)
end

"""
    ColumnParameters{T}

Column, adsorbent and gas properties of Table 3. Ref: [haghpanah2013, Table 3; Sec. 8.2]

# Fields
- `L`: column length, m.
- `r_in`: inner column radius, m.
- `r_out`: outer column radius, m.
- `ε`: column void fraction, 1.
- `r_p`: particle radius in the bed's pressure drop and dispersion, Eqs. (6), (42), m.
- `ρ_s`: adsorbent density, kg m⁻³.
- `ρ_w`: column wall density, kg m⁻³.
- `C_pg`: specific heat capacity of the gas phase, J mol⁻¹ K⁻¹.
- `C_pa`: specific heat capacity of the adsorbed phase, J mol⁻¹ K⁻¹.
- `C_ps`: specific heat capacity of the adsorbent, J kg⁻¹ K⁻¹.
- `C_pw`: specific heat capacity of the column wall, J kg⁻¹ K⁻¹.
- `μ`: fluid viscosity, Pa s.
- `D_m`: molecular diffusivity in the axial dispersion, Eq. (42), m² s⁻¹.
- `K_z`: effective gas thermal conductivity, W m⁻¹ K⁻¹.
- `K_w`: thermal conductivity of the column wall, W m⁻¹ K⁻¹.
- `h_in`: inside heat transfer coefficient, W m⁻² K⁻¹.
- `h_out`: outside heat transfer coefficient, W m⁻² K⁻¹.
- `R`: universal gas constant, Pa m³ mol⁻¹ K⁻¹.
- `T_feed`: feed temperature, K.
- `T_a`: ambient temperature, K.

Constructed positionally in field order, `ColumnParameters(L, r_in, ..., T_a)`, with the
values promoted to a common type. Lengths, densities, heat capacities, μ, D_m, R and
temperatures must be positive, `r_out` must exceed `r_in`, `ε` must lie in (0, 1), and
conductivities and heat transfer coefficients must be non-negative.
"""
struct ColumnParameters{T} <: ParameterGroup{T}
    L::T
    r_in::T
    r_out::T
    ε::T
    r_p::T
    ρ_s::T
    ρ_w::T
    C_pg::T
    C_pa::T
    C_ps::T
    C_pw::T
    μ::T
    D_m::T
    K_z::T
    K_w::T
    h_in::T
    h_out::T
    R::T
    T_feed::T
    T_a::T
    function ColumnParameters{T}(
            L::Real, r_in::Real, r_out::Real, ε::Real, r_p::Real, ρ_s::Real, ρ_w::Real,
            C_pg::Real, C_pa::Real, C_ps::Real, C_pw::Real, μ::Real, D_m::Real, K_z::Real,
            K_w::Real, h_in::Real, h_out::Real, R::Real, T_feed::Real, T_a::Real,
        ) where {T <: Real}
        require_positive(:L, L, "m")
        require_positive(:r_in, r_in, "m")
        require_positive(:r_out, r_out, "m")
        r_out > r_in || throw(ArgumentError("r_out must exceed r_in = $r_in m, got $r_out m"))
        require_open_unit_interval(:ε, ε)
        require_positive(:r_p, r_p, "m")
        require_positive(:ρ_s, ρ_s, "kg m⁻³")
        require_positive(:ρ_w, ρ_w, "kg m⁻³")
        require_positive(:C_pg, C_pg, "J mol⁻¹ K⁻¹")
        require_positive(:C_pa, C_pa, "J mol⁻¹ K⁻¹")
        require_positive(:C_ps, C_ps, "J kg⁻¹ K⁻¹")
        require_positive(:C_pw, C_pw, "J kg⁻¹ K⁻¹")
        require_positive(:μ, μ, "Pa s")
        require_positive(:D_m, D_m, "m² s⁻¹")
        require_nonnegative(:K_z, K_z, "W m⁻¹ K⁻¹")
        require_nonnegative(:K_w, K_w, "W m⁻¹ K⁻¹")
        require_nonnegative(:h_in, h_in, "W m⁻² K⁻¹")
        require_nonnegative(:h_out, h_out, "W m⁻² K⁻¹")
        require_positive(:R, R, "Pa m³ mol⁻¹ K⁻¹")
        require_positive(:T_feed, T_feed, "K")
        require_positive(:T_a, T_a, "K")
        return new{T}(
            L, r_in, r_out, ε, r_p, ρ_s, ρ_w, C_pg, C_pa, C_ps, C_pw, μ, D_m, K_z, K_w,
            h_in, h_out, R, T_feed, T_a,
        )
    end
end

"""
    ColumnParameters(values::Vararg{Real, 20}) -> ColumnParameters

The column parameters from the 20 values in field order, promoted to a common number
type; units as in the struct's fields.
"""
function ColumnParameters(values::Vararg{Real, 20})
    return ColumnParameters{promote_type(map(typeof, values)...)}(values...)
end

"""
    LDFParameters{T}

Inputs of the LDF coefficient, Eqs. (40)-(41), held apart from the bed's `r_p` and `D_m`
in `ColumnParameters` so that a departure can change one use only (decision 9).
Ref: [haghpanah2013, Eqs. (40), (41); Table 3]

# Fields
- `ε_p`: particle voidage, 1.
- `τ_tort`: tortuosity, 1.
- `D_m`: molecular diffusivity in Eq. (41), m² s⁻¹.
- `r_p`: particle radius in Eq. (40), m.

Constructed positionally in field order, `LDFParameters(ε_p, τ_tort, D_m, r_p)`, with
the values promoted to a common type. `ε_p` must lie in (0, 1); the others must be
positive.
"""
struct LDFParameters{T} <: ParameterGroup{T}
    ε_p::T
    τ_tort::T
    D_m::T
    r_p::T
    function LDFParameters{T}(ε_p::Real, τ_tort::Real, D_m::Real, r_p::Real) where {T <: Real}
        require_open_unit_interval(:ε_p, ε_p)
        require_positive(:τ_tort, τ_tort, "")
        require_positive(:D_m, D_m, "m² s⁻¹")
        require_positive(:r_p, r_p, "m")
        return new{T}(ε_p, τ_tort, D_m, r_p)
    end
end

"""
    LDFParameters(ε_p::Real, τ_tort::Real, D_m::Real, r_p::Real) -> LDFParameters

The LDF inputs promoted to a common number type; units as in the struct's fields.
"""
function LDFParameters(ε_p::Real, τ_tort::Real, D_m::Real, r_p::Real)
    return LDFParameters{promote_type(typeof(ε_p), typeof(τ_tort), typeof(D_m), typeof(r_p))}(ε_p, τ_tort, D_m, r_p)
end

"""
    OperatingParameters{T}

Operating conditions of the cycle and the breakthrough.
Ref: [haghpanah2013, Table 3; Table 4; Secs. 8.3, 8.5]

# Fields
- `P_H`: high pressure, Pa.
- `P_I`: intermediate pressure, Pa.
- `P_L`: low pressure, Pa.
- `v_feed`: interstitial feed velocity, m s⁻¹.
- `y_feed`: CO2 mole fraction of the feed, 1.
- `λ`: rate of pressure change, s⁻¹.
- `t_press`, `t_ads`, `t_bd`, `t_evac`: durations of pressurisation, adsorption,
  blowdown and evacuation, s.

Constructed positionally in field order, `OperatingParameters(P_H, ..., t_evac)`, with
the values promoted to a common type. Pressures, `v_feed`, `λ` and durations must be
positive; `y_feed` must lie in [0, 1].
"""
struct OperatingParameters{T} <: ParameterGroup{T}
    P_H::T
    P_I::T
    P_L::T
    v_feed::T
    y_feed::T
    λ::T
    t_press::T
    t_ads::T
    t_bd::T
    t_evac::T
    function OperatingParameters{T}(
            P_H::Real, P_I::Real, P_L::Real, v_feed::Real, y_feed::Real, λ::Real,
            t_press::Real, t_ads::Real, t_bd::Real, t_evac::Real,
        ) where {T <: Real}
        require_positive(:P_H, P_H, "Pa")
        require_positive(:P_I, P_I, "Pa")
        require_positive(:P_L, P_L, "Pa")
        require_positive(:v_feed, v_feed, "m s⁻¹")
        require_fraction(:y_feed, y_feed; closed_low = true)
        require_positive(:λ, λ, "s⁻¹")
        require_positive(:t_press, t_press, "s")
        require_positive(:t_ads, t_ads, "s")
        require_positive(:t_bd, t_bd, "s")
        require_positive(:t_evac, t_evac, "s")
        return new{T}(P_H, P_I, P_L, v_feed, y_feed, λ, t_press, t_ads, t_bd, t_evac)
    end
end

"""
    OperatingParameters(values::Vararg{Real, 10}) -> OperatingParameters

The operating conditions from the 10 values in field order, promoted to a common number
type; units as in the struct's fields.
"""
function OperatingParameters(values::Vararg{Real, 10})
    return OperatingParameters{promote_type(map(typeof, values)...)}(values...)
end

"""
    EnergyParameters{T}

Constants of the energy and energy-penalty calculations.
Ref: [haghpanah2013, Table 3; Sec. 8.3; Eqs. (66)-(72); M4; M6]

# Fields
- `P_f`: flue gas pressure, Pa.
- `γ`: adiabatic constant, 1.
- `η`: compression/evacuation efficiency, 1.
- `P_atm`: atmospheric pressure of Eqs. (68), (69), Pa.
- `P_discharge`: vacuum pump discharge pressure, Pa. Read by no equation: Eqs. (68)-(69)
  and Mocca's `ambient_pressure` use `P_atm`, so departures on it are refused.
- `M_CO2`: molar mass of CO2, kg mol⁻¹ (M4).
- `P_plant`: power plant output, W (M6).
- `m_dot_CO2_emitted`: CO2 emitted by the plant, kg s⁻¹ (M6).
- `capture_fraction`: fraction of the emitted CO2 captured, 1 (M6).

Constructed positionally in field order, `EnergyParameters(P_f, ..., capture_fraction)`,
with the values promoted to a common type. Pressures, `M_CO2`, `P_plant` and
`m_dot_CO2_emitted` must be positive, `γ` must exceed 1, and `η` and `capture_fraction`
must lie in (0, 1].
"""
struct EnergyParameters{T} <: ParameterGroup{T}
    P_f::T
    γ::T
    η::T
    P_atm::T
    P_discharge::T
    M_CO2::T
    P_plant::T
    m_dot_CO2_emitted::T
    capture_fraction::T
    function EnergyParameters{T}(
            P_f::Real, γ::Real, η::Real, P_atm::Real, P_discharge::Real, M_CO2::Real,
            P_plant::Real, m_dot_CO2_emitted::Real, capture_fraction::Real,
        ) where {T <: Real}
        require_positive(:P_f, P_f, "Pa")
        γ > 1 || throw(ArgumentError("γ must exceed 1, got $γ"))
        require_fraction(:η, η; closed_low = false)
        require_positive(:P_atm, P_atm, "Pa")
        require_positive(:P_discharge, P_discharge, "Pa")
        require_positive(:M_CO2, M_CO2, "kg mol⁻¹")
        require_positive(:P_plant, P_plant, "W")
        require_positive(:m_dot_CO2_emitted, m_dot_CO2_emitted, "kg s⁻¹")
        require_fraction(:capture_fraction, capture_fraction; closed_low = false)
        return new{T}(P_f, γ, η, P_atm, P_discharge, M_CO2, P_plant, m_dot_CO2_emitted, capture_fraction)
    end
end

"""
    EnergyParameters(values::Vararg{Real, 9}) -> EnergyParameters

The energy constants from the 9 values in field order, promoted to a common number type;
units as in the struct's fields.
"""
function EnergyParameters(values::Vararg{Real, 9})
    return EnergyParameters{promote_type(map(typeof, values)...)}(values...)
end

"""
    Haghpanah2013Parameters{T}

All inputs of the haghpanah2013 case, in five groups of one number type `T`.

# Fields
- `isotherm::IsothermParameters{T}`
- `column::ColumnParameters{T}`
- `ldf::LDFParameters{T}`
- `operating::OperatingParameters{T}`
- `energy::EnergyParameters{T}`

`Haghpanah2013Parameters(isotherm, column, ldf, operating, energy)` promotes the groups
to a common number type.
"""
struct Haghpanah2013Parameters{T <: Real}
    isotherm::IsothermParameters{T}
    column::ColumnParameters{T}
    ldf::LDFParameters{T}
    operating::OperatingParameters{T}
    energy::EnergyParameters{T}
end

"""
    Haghpanah2013Parameters(isotherm::IsothermParameters, column::ColumnParameters, ldf::LDFParameters, operating::OperatingParameters, energy::EnergyParameters) -> Haghpanah2013Parameters

The parameter set with the five groups converted to their common number type.
"""
function Haghpanah2013Parameters(
        isotherm::IsothermParameters, column::ColumnParameters, ldf::LDFParameters,
        operating::OperatingParameters, energy::EnergyParameters,
    )
    groups = (isotherm, column, ldf, operating, energy)
    T = promote_type(map(number_type, groups)...)
    return Haghpanah2013Parameters{T}(map(group -> with_number_type(T, group), groups)...)
end

"""
    number_type(p::Haghpanah2013Parameters) -> Type

The number type `T` of a `Haghpanah2013Parameters{T}`.
"""
number_type(::Haghpanah2013Parameters{T}) where {T} = T

"""
    haghpanah2013_parameters() -> Haghpanah2013Parameters{Float64}

The base case of the haghpanah2013 spec: Table 2 (Sec. 8.1), Table 3 (Secs. 8.2, 8.3),
Table 4 (Sec. 8.5) and the constants of 12.4 M4 and M6, as the SI values of the spec's
signed rows. Both the bed and the LDF model take r_p and D_m of Table 3.
Ref: [haghpanah2013, Tables 2-4; Secs. 8.1-8.5; M4; M6]
"""
haghpanah2013_parameters() = haghpanah2013_parameters(table4_operating())

"""
    haghpanah2013_parameters(operating::OperatingParameters) -> Haghpanah2013Parameters

The base case of the haghpanah2013 spec with the operating group `operating`, for
example a Table 6 row from `table6_operating`: Table 2 (Sec. 8.1), Table 3 (Secs. 8.2,
8.3) and the constants of 12.4 M4 and M6, as the SI values of the spec's signed rows. The
reference values P_0 = P_H and v_0 = v_feed (Table 3) follow `operating`.
Ref: [haghpanah2013, Tables 2-3; Secs. 8.1-8.3; U6; M4; M6]
"""
function haghpanah2013_parameters(operating::OperatingParameters)
    # Sec. 8.1, Table 2: (CO2, N2); loadings in mol kg⁻¹ (E1).
    isotherm = IsothermParameters(
        (8.65e-7, 2.5e-6),          # b_0, m³ mol⁻¹
        (2.63e-8, 0.0),             # d_0, m³ mol⁻¹
        (-36641.21, -1.58e4),       # ΔU_b, J mol⁻¹
        (-35690.66, 0.0),           # ΔU_d, J mol⁻¹
        (3.09, 5.84),               # q_sb, mol kg⁻¹
        (2.54, 0.0),                # q_sd, mol kg⁻¹
    )
    # Sec. 8.2, Table 3.
    column = ColumnParameters(
        1.0,        # L, m
        0.1445,     # r_in, m
        0.162,      # r_out, m
        0.37,       # ε
        1.0e-3,     # r_p, m
        1130.0,     # ρ_s, kg m⁻³
        7800.0,     # ρ_w, kg m⁻³
        30.7,       # C_pg, J mol⁻¹ K⁻¹
        30.7,       # C_pa, J mol⁻¹ K⁻¹
        1070.0,     # C_ps, J kg⁻¹ K⁻¹
        502.0,      # C_pw, J kg⁻¹ K⁻¹
        1.72e-5,    # μ, Pa s
        1.6e-5,     # D_m, m² s⁻¹
        0.09,       # K_z, W m⁻¹ K⁻¹
        16.0,       # K_w, W m⁻¹ K⁻¹
        8.6,        # h_in, W m⁻² K⁻¹
        2.5,        # h_out, W m⁻² K⁻¹
        8.314,      # R, Pa m³ mol⁻¹ K⁻¹
        298.15,     # T_feed, K
        298.15,     # T_a, K
    )
    # Sec. 8.2, Table 3; the LDF model's own copies of r_p and D_m (decision 9).
    ldf = LDFParameters(
        0.35,       # ε_p
        3.0,        # τ_tort
        1.6e-5,     # D_m, m² s⁻¹
        1.0e-3,     # r_p, m
    )
    energy = EnergyParameters(
        1.0e5,                  # P_f, Pa (Sec. 8.3)
        1.4,                    # γ (Sec. 8.3)
        0.72,                   # η (Sec. 8.3)
        1.0e5,                  # P_atm, Pa (Sec. 8.3)
        1.0e5,                  # P_discharge, Pa (Sec. 8.3)
        0.0440095,              # M_CO2, kg mol⁻¹ (M4: 44.0095 g mol⁻¹, NIST)
        500.0e6,                # P_plant, W (M6: 500 MW)
        10_000 * 1.0e3 / 86_400, # m_dot_CO2_emitted, kg s⁻¹ (M6: 10 000 t per day)
        0.9,                    # capture_fraction (M6)
    )
    return Haghpanah2013Parameters(isotherm, column, ldf, operating, energy)
end

"""
    table4_operating() -> OperatingParameters{Float64}

The operating group of the base case: Table 3 (Secs. 8.2, 8.3) and Table 4 (Sec. 8.5),
as the SI values of the spec's signed rows.
Ref: [haghpanah2013, Tables 3-4; Secs. 8.2, 8.3, 8.5]
"""
function table4_operating()
    return OperatingParameters(
        1.0e5,      # P_H, Pa
        2.0e4,      # P_I, Pa
        1.0e4,      # P_L, Pa
        1.0,        # v_feed, m s⁻¹
        0.15,       # y_feed (CO2)
        0.5,        # λ, s⁻¹
        15.0,       # t_press, s
        15.0,       # t_ads, s
        30.0,       # t_bd, s
        40.0,       # t_evac, s
    )
end

"""
    table6_operating(P_L::Real) -> OperatingParameters{Float64}

The operating group of the Table 6 minimum-energy point at the evacuation pressure `P_L`
(Pa): t_ads, t_bd, t_evac (s), P_I, P_H (Pa) and v_feed (m s⁻¹) of the row, t_press = 20 s
(A4) and y_feed and λ of Table 4. `P_L` must be one of the rows' evacuation pressures to a
relative 1e-12, so that a value converted from bar with one rounding (0.07 bar) is
found. The row at 0.005 bar is refused: its P_L is below Mocca's pressure floor (D006).
Ref: [haghpanah2013, Table 6 (Sec. 8.6); Sec. 9.7; A4; Table 4]; D006
"""
function table6_operating(P_L::Real)
    # Sec. 8.6, Table 6, bar × 1e5 = Pa:
    # (P_L Pa, t_ads s, t_bd s, t_evac s, P_I Pa, P_H Pa, v_feed m s⁻¹).
    rows = (
        (5.0e2, 89.55, 34.54, 120.7, 2.6e4, 1.0e5, 0.91),
        (1.0e3, 80.24, 54.05, 101.83, 2.2e4, 1.0e5, 0.86),
        (2.0e3, 94.89, 122.84, 189.46, 1.8e4, 1.0e5, 0.58),
        (3.0e3, 69.36, 30.95, 124.27, 2.2e4, 1.76e5, 0.41),
        (5.0e3, 91.63, 161.32, 195.24, 4.3e4, 3.54e5, 0.19),
        (7.0e3, 70.93, 54.13, 88.45, 5.3e4, 5.73e5, 0.15),
        (1.0e4, 97.36, 94.52, 128.45, 1.07e5, 9.04e5, 0.11),
    )
    # Excluded from V7: below Mocca's pressure floor (D006).
    excluded = 5.0e2
    t_press = 20.0      # s, A4: "fixed at 20 s" (p. 4259)
    k = findfirst(row -> isapprox(P_L, row[1]; rtol = 1.0e-12), rows)
    k === nothing && throw(
        ArgumentError(
            "P_L = $P_L Pa is not a Table 6 evacuation pressure; the rows are $(join((row[1] for row in rows), ", ")) Pa"
        )
    )
    row = rows[k]
    row[1] == excluded && throw(
        ArgumentError(
            "P_L = $P_L Pa (0.005 bar) is below Mocca's pressure floor, so this Table 6 row cannot be run (D006)"
        )
    )
    base = table4_operating()
    _, t_ads, t_bd, t_evac, P_I, P_H, v_feed = row
    return OperatingParameters(P_H, P_I, row[1], v_feed, base.y_feed, base.λ, t_press, t_ads, t_bd, t_evac)
end

"""
    P_0(p::Haghpanah2013Parameters) -> Real

Reference pressure P_0 = P_H, Pa, of the design at hand. Ref: [haghpanah2013, Table 3; U6]
"""
P_0(p::Haghpanah2013Parameters) = p.operating.P_H

"""
    T_0(p::Haghpanah2013Parameters) -> Real

Reference temperature T_0 = T_feed, K. Ref: [haghpanah2013, Table 3]
"""
T_0(p::Haghpanah2013Parameters) = p.column.T_feed

"""
    v_0(p::Haghpanah2013Parameters) -> Real

Reference velocity v_0 = v_feed, m s⁻¹. Ref: [haghpanah2013, Table 3]
"""
v_0(p::Haghpanah2013Parameters) = p.operating.v_feed

"""
    q_s0(p::Haghpanah2013Parameters) -> Real

Reference solid concentration q_s,0 = q_sb,N2, mol kg⁻¹: per kg of adsorbent, the SI
column of spec Sec. 8.2. A per-volume reference, as needed to normalise Mocca's loadings
(mol m⁻³ of adsorbent), is this value × ρ_s (E1 (a)).
Ref: [haghpanah2013, Table 3; E1]
"""
q_s0(p::Haghpanah2013Parameters) = p.isotherm.q_sb[2]

"""
    d_p(c::ColumnParameters) -> Real

Particle diameter d_p = 2 r_p of the bed, m. Ref: [haghpanah2013, Sec. 8.4; Eq. (42)]
"""
d_p(c::ColumnParameters) = 2 * c.r_p

"""
    D_L(p::Haghpanah2013Parameters) -> Real

Axial dispersion coefficient D_L = 0.7 D_m + 0.5 v_0 d_p, m² s⁻¹, with the molecular
diffusivity D_m (m² s⁻¹) and particle diameter d_p (m) of the bed and the reference
velocity v_0 = v_feed (m s⁻¹), not the local velocity, so that D_L is constant.
Ref: [haghpanah2013, Eq. (42)]
"""
D_L(p::Haghpanah2013Parameters) = 0.7 * p.column.D_m + 0.5 * v_0(p) * d_p(p.column)

"""
    Pe(p::Haghpanah2013Parameters) -> Real

Péclet number Pe = v_0 L/D_L, 1, with the reference velocity v_0 (m s⁻¹), the column
length L (m) and the axial dispersion D_L of Eq. (42) (m² s⁻¹).
Ref: [haghpanah2013, SI Table 1; Eq. (42)]
"""
Pe(p::Haghpanah2013Parameters) = v_0(p) * p.column.L / D_L(p)

"""
    ρ_g(p::Haghpanah2013Parameters, Pbar::Real, Tbar::Real) -> Real

Molar density of the fluid phase ρ_g = (P_0/T_0) P̄/(R T̄), mol m⁻³, of an ideal gas at the
dimensionless pressure `Pbar` = P/P_0 and temperature `Tbar` = T/T_0 (both 1), with the
reference pressure P_0 (Pa), reference temperature T_0 (K) and gas constant R
(Pa m³ mol⁻¹ K⁻¹) of `p`. Assumes an ideal gas. `Pbar` and `Tbar` must be positive.
Ref: [haghpanah2013, Eq. (54)]
"""
function ρ_g(p::Haghpanah2013Parameters, Pbar::Real, Tbar::Real)
    require_positive(:Pbar, Pbar, "")
    require_positive(:Tbar, Tbar, "")
    return (P_0(p) / T_0(p)) * Pbar / (p.column.R * Tbar)
end

"""
    Pe_h(p::Haghpanah2013Parameters, Pbar::Real, Tbar::Real) -> Real

Heat Péclet number Pe_h = ε v_0 L/(K_z/(ρ_g C_pg)), 1, with the bed voidage ε (1), the
reference velocity v_0 (m s⁻¹), the column length L (m), the effective gas thermal
conductivity K_z (W m⁻¹ K⁻¹), the gas heat capacity C_pg (J mol⁻¹ K⁻¹) of `p`, and the
fluid density ρ_g of Eq. (54) (mol m⁻³) at the inlet-face state `Pbar` = P̄, `Tbar` = T̄
(both 1) the caller gives: U1 (b) takes ρ_g at the inlet face, so Pe_h varies in time with
that state. `Pbar` and `Tbar` must be positive, and K_z must be positive for a finite
Pe_h. Ref: [haghpanah2013, SI Table 1; Eq. (54); U1]
"""
function Pe_h(p::Haghpanah2013Parameters, Pbar::Real, Tbar::Real)
    (; ε, L, K_z, C_pg) = p.column
    K_z > 0 || throw(ArgumentError("Pe_h needs K_z > 0 for a finite value, got K_z = $K_z W m⁻¹ K⁻¹"))
    return ε * v_0(p) * L / (K_z / (ρ_g(p, Pbar, Tbar) * C_pg))
end

"""
    A(c::ColumnParameters) -> Real

Column cross-sectional area A = π r_in², m². Ref: [haghpanah2013, Sec. 8.4; Eqs. (66)-(69)]
"""
A(c::ColumnParameters) = π * c.r_in^2

"""
    darcy_coefficient(c::ColumnParameters) -> Real

Coefficient K_D = (4/150) (ε/(1-ε))² r_p² of Darcy's law v = -(K_D/μ) ∂P/∂z, m², with the
bed's porosity ε (1) and particle radius r_p (m): the reciprocal of the factor
(150/4) (1/r_p²) ((1-ε)/ε)² of the pressure-drop equation. Assumes the spec's Darcy's
law in the form of Eq. (6) / (A.6) (Assumption 4), uniform bed voidage (Assumption 8)
and a viscosity independent of temperature (Assumption 9).
Ref: [haghpanah2013, Eq. (6); Eq. (A.6); Assumptions 4, 8, 9]
"""
darcy_coefficient(c::ColumnParameters) = (4 / 150) * (c.ε / (1 - c.ε))^2 * c.r_p^2

"""
    y_N2_feed(o::OperatingParameters) -> Real

N2 mole fraction of the feed, 1 - y_CO2,feed, 1. Ref: [haghpanah2013, Sec. 8.4]
"""
y_N2_feed(o::OperatingParameters) = 1 - o.y_feed

"""
    t_cycle(o::OperatingParameters) -> Real

Cycle time t_press + t_ads + t_bd + t_evac, s. Ref: [haghpanah2013, Eq. (71); U9]
"""
t_cycle(o::OperatingParameters) = o.t_press + o.t_ads + o.t_bd + o.t_evac

const PARAMETER_GROUPS = fieldnames(Haghpanah2013Parameters)

"""
Component names of the (CO2, N2) pairs, in the order of the pair fields.
"""
const COMPONENTS = (:CO2, :N2)

"""
Pair fields a departure may change, one component at a time. `ΔU_b` is left out because
it also sets the heat of adsorption (D002); the N2 component of `q_sb` is refused as
well, because it is also the reference concentration q_s,0; `ΔU_d` because the decision names these four
(docs/plans/mpc-interface-and-training-data.md, question 9).
"""
const COMPONENT_DEPARTURE_FIELDS = ((:isotherm, :b_0), (:isotherm, :d_0), (:isotherm, :q_sb), (:isotherm, :q_sd))

"""
    component_index(component::Symbol) -> Int

The position of `component` in the (CO2, N2) pairs.
"""
function component_index(component::Symbol)
    k = findfirst(==(component), COMPONENTS)
    k === nothing &&
        throw(ArgumentError("unknown component $(repr(component)); expected one of $(join(COMPONENTS, ", "))"))
    return k
end

"""
    Departure{T}

One change of a stated input (decision 9): the scalar field `input = (group, field)` of a
`Haghpanah2013Parameters`, or one component of a (CO2, N2) pair field, its value before
the change and the factor it was multiplied by.

# Fields
- `input::Tuple{Symbol, Symbol}`: the group (`:isotherm`, `:column`, `:ldf`,
  `:operating` or `:energy`) and the field name.
- `component::Union{Nothing, Symbol}`: `:CO2` or `:N2` for a pair field, `nothing` for a
  scalar field.
- `spec_value::T`: the value before the change, in the field's SI unit.
- `factor::T`: the factor applied, 1.

`Departure(input, spec_value, factor)` promotes the two numbers to a common type; `input`
is `(group, field)` or `(group, field, component)`.
"""
struct Departure{T <: Real}
    input::Tuple{Symbol, Symbol}
    component::Union{Nothing, Symbol}
    spec_value::T
    factor::T
    function Departure{T}(
            input::Tuple{Symbol, Symbol}, component::Union{Nothing, Symbol}, spec_value::Real, factor::Real,
        ) where {T <: Real}
        input[1] in PARAMETER_GROUPS ||
            throw(ArgumentError("departure group must be one of $(PARAMETER_GROUPS), got $(repr(input[1]))"))
        (component === nothing || component in COMPONENTS) ||
            throw(ArgumentError("departure component must be one of $(COMPONENTS), got $(repr(component))"))
        return new{T}(input, component, spec_value, factor)
    end
end

function Departure{T}(input::Tuple{Symbol, Symbol}, spec_value::Real, factor::Real) where {T <: Real}
    return Departure{T}(input, nothing, spec_value, factor)
end

function Departure{T}(input::Tuple{Symbol, Symbol, Symbol}, spec_value::Real, factor::Real) where {T <: Real}
    return Departure{T}((input[1], input[2]), input[3], spec_value, factor)
end

"""
    Departure(input::Union{Tuple{Symbol, Symbol}, Tuple{Symbol, Symbol, Symbol}}, spec_value::Real, factor::Real) -> Departure

A departure with `spec_value` (SI unit of the field) and `factor` promoted to a common
type.
"""
function Departure(
        input::Union{Tuple{Symbol, Symbol}, Tuple{Symbol, Symbol, Symbol}}, spec_value::Real, factor::Real,
    )
    return Departure{promote_type(typeof(spec_value), typeof(factor))}(input, spec_value, factor)
end

"""
    departure_name(input::Tuple{Symbol, Vararg{Symbol}}) -> String

`"group.field"` or `"group.field.component"`, as written in a config and in provenance.
"""
departure_name(input::Tuple{Symbol, Vararg{Symbol}}) = join(input, '.')

"""
    departure_name(departure::Departure) -> String

The name of the input `departure` changed.
"""
function departure_name(departure::Departure)
    return departure.component === nothing ? departure_name(departure.input) :
        departure_name((departure.input..., departure.component))
end

"""
    departure_input(p::Haghpanah2013Parameters, change::Pair) -> Union{Tuple{Symbol, Symbol}, Tuple{Symbol, Symbol, Symbol}}

The key of `change`, checked: `(group, field)` names a scalar field of `p` that some
equation reads (`energy.P_discharge` is refused: Eqs. (68)-(69) use P_atm);
`(group, field, component)` names a non-zero component of one of the pair fields in
`COMPONENT_DEPARTURE_FIELDS`, other than `isotherm.q_sb.N2` (it is also q_s,0).
"""
function departure_input(p::Haghpanah2013Parameters, change::Pair)
    input = first(change)
    (input isa Tuple{Symbol, Symbol} || input isa Tuple{Symbol, Symbol, Symbol}) || throw(
        ArgumentError(
            "a departure is (group, field) => factor, or (group, field, component) => factor for a (CO2, N2) pair, got key $(repr(input))"
        )
    )
    group, field = input[1], input[2]
    group in PARAMETER_GROUPS ||
        throw(ArgumentError("unknown parameter group $(repr(group)); expected one of $(PARAMETER_GROUPS)"))
    values = getfield(p, group)
    field in fieldnames(typeof(values)) ||
        throw(ArgumentError("unknown field $(repr(field)) of parameter group $(repr(group))"))
    value = getfield(values, field)
    if value isa Real
        length(input) == 2 || throw(
            ArgumentError("$group.$field is a scalar field; a departure on it names no component, got $(repr(input[3]))")
        )
        input == (:energy, :P_discharge) && throw(
            ArgumentError(
                "energy.P_discharge is read by no equation (Eqs. (68)-(69) and Mocca's ambient_pressure use P_atm), so a departure on it would have no effect"
            )
        )
        return input
    end
    (group, field) == (:isotherm, :ΔU_b) && throw(
        ArgumentError(
            "isotherm.ΔU_b also sets the heat of adsorption (D002: ΔH = ΔU_b − R T), so a departure on it is not a change of the isotherm alone; it is refused"
        )
    )
    (group, field) in COMPONENT_DEPARTURE_FIELDS || throw(
        ArgumentError(
            "departures on (CO2, N2) pairs are limited to the isotherm fields b_0, d_0, q_sb, q_sd, got $group.$field"
        )
    )
    length(input) == 3 || throw(
        ArgumentError(
            "$group.$field is a (CO2, N2) pair; a departure on it names one component, as ($(repr(group)), $(repr(field)), :CO2) => factor (in a config: $group.$field.CO2 = factor)"
        )
    )
    component = input[3]
    component in COMPONENTS || throw(
        ArgumentError("unknown component $(repr(component)) of $group.$field; expected one of $(join(COMPONENTS, ", "))")
    )
    input == (:isotherm, :q_sb, :N2) && throw(
        ArgumentError(
            "isotherm.q_sb.N2 is also the reference concentration q_s,0 (Sec. 8.2), which scales the dimensionless loading x, so a departure on it is not a change of the isotherm alone; it is refused"
        )
    )
    iszero(value[component_index(component)]) && throw(
        ArgumentError("$(departure_name(input)) is zero, so a factor on it would have no effect")
    )
    return input
end

"""
    departure_value(p::Haghpanah2013Parameters, input::Tuple{Symbol, Symbol}) -> Real

The scalar field of `p` that the checked key `input` names, in the field's SI unit.
"""
departure_value(p::Haghpanah2013Parameters, input::Tuple{Symbol, Symbol}) = getfield(getfield(p, input[1]), input[2])

"""
    departure_value(p::Haghpanah2013Parameters, input::Tuple{Symbol, Symbol, Symbol}) -> Real

The component of a pair field of `p` that the checked key `input` names, in the field's
SI unit.
"""
function departure_value(p::Haghpanah2013Parameters, input::Tuple{Symbol, Symbol, Symbol})
    return getfield(getfield(p, input[1]), input[2])[component_index(input[3])]
end

"""
    departed(value::Real, input::Tuple{Symbol, Symbol, Vararg{Symbol}}, inputs::AbstractVector, factors::AbstractVector{<:Real}) -> Real

`value` times the factor of the change that names `input`, or `value` if none does.
"""
function departed(
        value::Real, input::Tuple{Symbol, Symbol, Vararg{Symbol}}, inputs::AbstractVector,
        factors::AbstractVector{<:Real},
    )
    k = findfirst(==(input), inputs)
    return k === nothing ? value : value * factors[k]
end

"""
    departed(value::Tuple{Real, Real}, input::Tuple{Symbol, Symbol}, inputs::AbstractVector, factors::AbstractVector{<:Real}) -> Tuple{Real, Real}

The (CO2, N2) pair `value` of the field `input`, each component times the factor of the
change that names it, if any.
"""
function departed(
        value::Tuple{Real, Real}, input::Tuple{Symbol, Symbol}, inputs::AbstractVector,
        factors::AbstractVector{<:Real},
    )
    return (
        departed(value[1], (input..., COMPONENTS[1]), inputs, factors),
        departed(value[2], (input..., COMPONENTS[2]), inputs, factors),
    )
end

"""
    departure_factor(change::Pair) -> Real

The factor of `change`, checked to be a real number.
"""
function departure_factor(change::Pair)
    factor = last(change)
    factor isa Real || throw(ArgumentError("departure factor must be a real number, got $(repr(factor))"))
    return factor
end

"""
    apply_departures(p::Haghpanah2013Parameters, changes::AbstractVector{<:Pair}) -> Tuple{Haghpanah2013Parameters, Vector{<:Departure}}

A copy of `p` in which each change `(group, field) => factor` has multiplied that scalar
field by `factor`, and each change `(group, field, component) => factor` that component
(`:CO2` or `:N2`) of a pair field in `COMPONENT_DEPARTURE_FIELDS`, and the list of
departures, one per change in order. Each field, or component of a field, may be named
once. The new values pass through the validating constructors. An empty `changes` returns
`p` and an empty list. Ref: decision 9 of docs/plans/haghpanah2013-reproduction.md
"""
function apply_departures(p::Haghpanah2013Parameters, changes::AbstractVector{<:Pair})
    isempty(changes) && return p, Departure{number_type(p)}[]
    inputs = [departure_input(p, change) for change in changes]
    allunique(inputs) ||
        throw(ArgumentError("each input may be changed once, got $(join(map(departure_name, inputs), ", "))"))
    factors = [departure_factor(change) for change in changes]
    T = promote_type(number_type(p), map(typeof, factors)...)
    departures = [
        Departure{T}(input, departure_value(p, input), factor)
            for (input, factor) in zip(inputs, factors)
    ]
    groups = map(PARAMETER_GROUPS) do group
        values = getfield(p, group)
        changed = map(fieldnames(typeof(values))) do field
            departed(getfield(values, field), (group, field), inputs, factors)
        end
        rebuild(values, T, changed)
    end
    return Haghpanah2013Parameters(groups...), departures
end
