# Tests I1-I7 of docs/plans/haghpanah2013-reproduction-a2-tests.md: the dual-site Langmuir
# wrapper of Eqs. (37)-(39) and the heat of adsorption of M1/D002. Expected values are
# Eqs. (37)-(39) and M1 written out below from the spec, with the parameter structs'
# values as inputs. I6 builds a breakthrough Process of the fixture's model type only.
using ForwardDiff: ForwardDiff
using Mocca: Mocca

isdefined(@__MODULE__, :haghpanah2013_fixtures) || include(joinpath(@__DIR__, "fixtures.jl"))

"""
    isotherm_test_affinity(k_0::Real, ΔU::Real, R::Real, T::Real) -> Real

Eq. (38) or (39), written out here: `k_0` in m³ mol⁻¹, `ΔU` in J mol⁻¹, `R` in
J mol⁻¹ K⁻¹, `T` in K; the affinity in m³ mol⁻¹.
"""
isotherm_test_affinity(k_0::Real, ΔU::Real, R::Real, T::Real) = k_0 * exp(-ΔU / (R * T))

"""
    isotherm_test_q_star(p::IsothermParameters, ρ_s::Real, R::Real, c::AbstractVector{<:Real}, T::Real) -> Vector

Eq. (37) with the affinities of Eqs. (38), (39), written out here: the equilibrium
loadings (CO2, N2) in mol m⁻³ of adsorbent at concentrations `c` (mol m⁻³) and `T` (K),
with the Table 2 capacities (mol kg⁻¹) converted by `ρ_s` (kg m⁻³) as in E1 (a) and the
gas constant `R` (J mol⁻¹ K⁻¹) in the Arrhenius factors.
"""
function isotherm_test_q_star(p::IsothermParameters, ρ_s::Real, R::Real, c::AbstractVector{<:Real}, T::Real)
    b = [isotherm_test_affinity(p.b_0[i], p.ΔU_b[i], R, T) for i in 1:2]
    d = [isotherm_test_affinity(p.d_0[i], p.ΔU_d[i], R, T) for i in 1:2]
    sum_b = b[1] * c[1] + b[2] * c[2]
    sum_d = d[1] * c[1] + d[2] * c[2]
    return [
        ρ_s * p.q_sb[i] * b[i] * c[i] / (1 + sum_b) + ρ_s * p.q_sd[i] * d[i] * c[i] / (1 + sum_d)
            for i in 1:2
    ]
end

"""
    isotherm_test_max_deviation(result::Any, T_ref::Real) -> Real

The largest `|T - T_ref|` in K over every cell of the bed in every saved state of a
Mocca `ProcessResult`.
"""
isotherm_test_max_deviation(result::Any, T_ref::Real) =
    maximum(maximum(abs.(state[BED][:Temperature] .- T_ref)) for state in result.states)

"""
    isotherm_test_max_rise(result::Any, T_ref::Real) -> Real

The largest `T - T_ref` in K over every cell of the bed in every saved state of a Mocca
`ProcessResult`.
"""
isotherm_test_max_rise(result::Any, T_ref::Real) =
    maximum(maximum(state[BED][:Temperature] .- T_ref) for state in result.states)

"""
    isotherm_test_adsorbent(p::Haghpanah2013Parameters, isotherm::Any) -> Mocca.Adsorbent

A Mocca `Adsorbent` with density ρ_s (kg m⁻³) and the given `isotherm` (an
`AbstractIsotherm` or Mocca isotherm data). Its other properties, taken from `p`, do not
enter `equilibrium_loading`.
"""
function isotherm_test_adsorbent(p::Haghpanah2013Parameters, isotherm::Any)
    return Mocca.Adsorbent(;
        isotherm, density = p.column.ρ_s, heat_capacity = p.column.C_ps, particle_diameter = 2 * p.ldf.r_p,
        particle_porosity = p.ldf.ε_p, tortuosity = p.ldf.τ_tort,
    )
end

@testset "I1: E1 conversion and the R offset against Mocca's dual-site Langmuir [haghpanah2013, E1 (a), Eqs. (37)-(39); D005]" begin
    p = haghpanah2013_parameters()
    ip, ρ_s = p.isotherm, p.column.ρ_s
    gas = haghpanah2013_gas(p)
    mocca_isotherm = Mocca.dual_site_langmuir(
        "CO2" => (qsb = ip.q_sb[1], b0 = ip.b_0[1], ΔUb = ip.ΔU_b[1], qsd = ip.q_sd[1], d0 = ip.d_0[1], ΔUd = ip.ΔU_d[1]),
        "N2" => (qsb = ip.q_sb[2], b0 = ip.b_0[2], ΔUb = ip.ΔU_b[2], qsd = ip.q_sd[2], d0 = ip.d_0[2], ΔUd = ip.ΔU_d[2]);
        basis = :mass,
    )
    # The two adsorbents differ only in their isotherm.
    wrapper_adsorbent = isotherm_test_adsorbent(p, haghpanah2013_isotherm(p))
    mocca_adsorbent = isotherm_test_adsorbent(p, mocca_isotherm)
    @testset "P = $P Pa, T = $T K, y_CO2 = $y_CO2" for P in (1.0e3, 1.0e4, 1.0e5, 1.0e6),
            T in (280.0, 298.15, 320.0, 360.0), y_CO2 in (1.0e-12, 0.15, 1 - 1.0e-12)

        y = [y_CO2, 1 - y_CO2]
        q_wrapper = Mocca.equilibrium_loading(wrapper_adsorbent, gas; pressure = P, temperature = T, composition = y)
        q_mocca = Mocca.equilibrium_loading(mocca_adsorbent, gas; pressure = P, temperature = T, composition = y)
        # Both evaluate Eq. (37) at the concentrations equilibrium_loading forms with Mocca's
        # gas law, c = P/(R_Mocca T); R_Mocca is recovered from the exported function.
        c_total = Mocca.molar_concentration(gas.thermodynamics, P, T)
        R_Mocca = P / (T * c_total)
        c = y .* c_total
        expected_ratio = isotherm_test_q_star(ip, ρ_s, p.column.R, c, T) ./ isotherm_test_q_star(ip, ρ_s, R_Mocca, c, T)
        # rtol 1e-12: the same formula evaluated in a different operation order.
        @test q_wrapper ./ q_mocca ≈ expected_ratio rtol = 1.0e-12
    end
end

@testset "I2: Henry limit of Eq. (37) [haghpanah2013, Eqs. (37)-(39), E1 (a)]" begin
    p = haghpanah2013_parameters()
    ip, ρ_s, R = p.isotherm, p.column.ρ_s, p.column.R
    iso = haghpanah2013_isotherm(p)
    @testset "T = $T K" for T in (298.15, 360.0)
        b = [isotherm_test_affinity(ip.b_0[i], ip.ΔU_b[i], R, T) for i in 1:2]
        d = [isotherm_test_affinity(ip.d_0[i], ip.ΔU_d[i], R, T) for i in 1:2]
        c = fill(0.4e-12 / maximum([b; d]), 2)
        @test b[1] * c[1] + b[2] * c[2] <= 1.0e-12
        @test d[1] * c[1] + d[2] * c[2] <= 1.0e-12
        q = Mocca.compute_equilibrium(iso, c, T)
        henry = [ρ_s * ip.q_sb[i] * b[i] + ρ_s * ip.q_sd[i] * d[i] for i in 1:2]
        # rtol 1e-10: the first neglected term is at most 1e-12 relative, plus round-off.
        @test [q[1] / c[1], q[2] / c[2]] ≈ henry rtol = 1.0e-10
    end
end

@testset "I3: Eq. (37) at binary states [haghpanah2013, Eqs. (37)-(39), E1 (a)]" begin
    p = haghpanah2013_parameters()
    ip, ρ_s, R = p.isotherm, p.column.ρ_s, p.column.R
    iso = haghpanah2013_isotherm(p)
    @testset "y_CO2 = $y_CO2, P = $P Pa, T = $T K" for y_CO2 in (0.15, 0.5, 0.9), P in (1.0e4, 1.0e5),
            T in (298.15, 360.0)

        # c_i = y_i P/(RT), spec 6.1 note (Assumption 2).
        c = [y_CO2, 1 - y_CO2] .* (P / (R * T))
        q = Mocca.compute_equilibrium(iso, c, T)
        # rtol 1e-12: the same formula evaluated in a different operation order.
        @test collect(q) ≈ isotherm_test_q_star(ip, ρ_s, R, c, T) rtol = 1.0e-12
    end
end

@testset "I4: saturation limit of Eq. (37) on the E1 basis [haghpanah2013, Eq. (37), E1 (a)]" begin
    p = haghpanah2013_parameters()
    ip, ρ_s, R = p.isotherm, p.column.ρ_s, p.column.R
    iso = haghpanah2013_isotherm(p)
    @testset "component $i, T = $T K" for i in 1:2, T in (298.15, 360.0)
        affinities = (isotherm_test_affinity(ip.b_0[i], ip.ΔU_b[i], R, T), isotherm_test_affinity(ip.d_0[i], ip.ΔU_d[i], R, T))
        k_min = minimum(filter(>(0), affinities))
        c = zeros(2)
        c[i] = 1.0e12 / k_min
        q = Mocca.compute_equilibrium(iso, c, T)
        # rtol 1e-10: each occupied site is within 1/(k c) <= 1e-12 of saturation, plus round-off.
        @test q[i] ≈ ρ_s * (ip.q_sb[i] + ip.q_sd[i]) rtol = 1.0e-10
    end
end

@testset "I5: heat of adsorption ΔU_b,i - RT, independent of C [haghpanah2013, M1; D002; decision 3]" begin
    p = haghpanah2013_parameters()
    ip, R = p.isotherm, p.column.R
    iso = haghpanah2013_isotherm(p)
    concentrations = (
        [p.operating.y_feed, 1 - p.operating.y_feed] .* (p.operating.P_H / (R * p.column.T_feed)),
        [0.0, p.operating.P_L / (R * p.column.T_feed)],
    )
    @testset "T = $T K" for T in (298.15, 360.0)
        expected = [ip.ΔU_b[i] - R * T for i in 1:2]
        # rtol 1e-12: one multiply and one subtract.
        @test collect(heat_of_adsorption(iso, T)) ≈ expected rtol = 1.0e-12
        @testset "C = $C mol m⁻³" for C in concentrations
            ΔH = Mocca.compute_enthalpy(iso, C, T)
            @test collect(ΔH) ≈ expected rtol = 1.0e-12
            @test all(<(0), collect(ΔH))
        end
        @test Mocca.compute_enthalpy(iso, concentrations[1], T) == Mocca.compute_enthalpy(iso, concentrations[2], T)
    end
end

@testset "I6: the wrapper's enthalpy reaches Mocca's energy balance [haghpanah2013, Eqs. (A.3), (A.8); D002]" begin
    (; p, bt_result) = haghpanah2013_fixtures()
    T_feed = p.column.T_feed
    iso = haghpanah2013_isotherm(p)
    # Same struct type as the fixture's isotherm, with ΔU_b = R T_feed so that ΔH(T_feed) = 0.
    zero_heat = Haghpanah2013Isotherm(
        iso.q_sb, iso.q_sd, iso.b_0, iso.d_0, (iso.R * T_feed, iso.R * T_feed), iso.ΔU_d, iso.R,
    )
    @test heat_of_adsorption(zero_heat, T_feed) == (0.0, 0.0)
    (; ncells, bt_duration, max_dt) = HAGHPANAH2013_NUMERICS
    process = breakthrough_process(p; ncells, duration = bt_duration, max_dt, isotherm = zero_heat)
    result = Mocca.simulate(process)
    n_steps = length(result.timesteps)
    # (a) atol n_steps × 1e-6 K: Mocca's energy convergence bounds the temperature error per
    # step by the nonlinear tolerance.
    @test isotherm_test_max_deviation(result, T_feed) <= n_steps * 1.0e-6
    # (b) With the D002 heat of adsorption, adsorption heats the bed.
    @test isotherm_test_max_rise(bt_result, T_feed) > 0
end

@testset "I7: the wrapper is type-stable and ∂ΔH_i/∂T = -R [julia-code rule; haghpanah2013, M1; D002]" begin
    p = haghpanah2013_parameters()
    R = p.column.R
    iso = @inferred haghpanah2013_isotherm(p)
    c = [p.operating.y_feed, 1 - p.operating.y_feed] .* (p.operating.P_H / (R * p.column.T_feed))
    @testset "T = $T K" for T in (298.15, 360.0)
        @inferred CO2CaptureAdsorptionModels.affinity(p.isotherm.b_0[1], p.isotherm.ΔU_b[1], R, T)
        @inferred Mocca.compute_equilibrium(iso, c, T)
        @inferred Mocca.compute_enthalpy(iso, c, T)
        @inferred heat_of_adsorption(iso, T)
        T_dual = ForwardDiff.Dual(T, 1.0)
        @inferred Mocca.compute_equilibrium(iso, c, T_dual)
        @inferred heat_of_adsorption(iso, T_dual)
        # Exact: ΔH_i is linear in T, so the dual part is -R × 1 with no rounding.
        @testset "component $i" for i in 1:2
            @test ForwardDiff.derivative(θ -> heat_of_adsorption(iso, θ)[i], T) == -R
        end
    end
end
