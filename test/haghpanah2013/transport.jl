# Tests T1-T3 of docs/plans/haghpanah2013-reproduction-a2-tests.md (Sec. 3.3): the LDF
# rate, permeability and axial dispersion that Mocca builds from the parameter structs.
# Expected values are written here from Eqs. (6)-(7), (40)-(42), (A.4) and (A.7) of
# docs/specs/haghpanah2013.md, with the parameter structs as inputs.
import Mocca

@isdefined(haghpanah2013_fixtures) || include("fixtures.jl")

"""
    ldf_rate_closed_form(ldf::LDFParameters, C::AbstractVector, q::AbstractVector, qstar::AbstractVector) -> Vector

The LDF rate ∂q_i/∂t = k_i (q*_i − q_i) [mol m⁻³ s⁻¹] with
k_i = (c_i/q*_i) 15 ε_p (D_m/τ′) / r_p², `C` and `q`, `qstar` in mol m⁻³, the particle
radius r_p taken from `ldf` as printed in Table 3. Ref: [haghpanah2013, Eqs. (40), (41), (A.4)].
"""
function ldf_rate_closed_form(
        ldf::LDFParameters, C::AbstractVector{<:Real}, q::AbstractVector{<:Real}, qstar::AbstractVector{<:Real},
    )
    D_p = ldf.D_m / ldf.τ_tort
    k = [(C[i] / qstar[i]) * 15 * ldf.ε_p * D_p / ldf.r_p^2 for i in eachindex(C)]
    return [k[i] * (qstar[i] - q[i]) for i in eachindex(C)]
end

"""
    transport_test_states(p::Haghpanah2013Parameters) -> Vector{NamedTuple}

Gas and loading states `(C, q, qstar)` in mol m⁻³ for the LDF tests: the feed at P_H,
a desorbing binary state at P_L and 320 K, and a bed with CO2 at Mocca's D006 floors
(y_CO2 = 1e-12, q_CO2 = 1e-10 mol m⁻³). Total concentration P/(RT) with the spec's R;
q* from the package's Eq. (37).
"""
function transport_test_states(p::Haghpanah2013Parameters)
    iso = haghpanah2013_isotherm(p)
    o, c = p.operating, p.column
    states = NamedTuple[]
    for (P, T, y_CO2, q_of) in (
            (o.P_H, c.T_feed, o.y_feed, qstar -> 0.5 .* qstar),
            (o.P_L, 320.0, 0.5, qstar -> 1.5 .* qstar),
            (o.P_H, c.T_feed, 1.0e-12, qstar -> [1.0e-10, 0.5 * qstar[2]]),
        )
        C = [y_CO2, 1 - y_CO2] .* (P / (c.R * T))
        qstar = collect(CO2CaptureAdsorptionModels.q_star(iso, C, T))
        push!(states, (; C, q = q_of(qstar), qstar))
    end
    return states
end

"""
    bed_mass_transfer(process::Mocca.Process) -> Mocca.AbstractMassTransfer

The mass-transfer model of the bed of `process`, as Mocca uses it in the simulation.
"""
bed_mass_transfer(process::Mocca.Process) = process.flowsheet[BED].system.mass_transfer

"""
    permeability_over_porosity_closed_form(c::ColumnParameters) -> Real

K_D = (4/150) (ε/(1−ε))² r_p² [m²], the coefficient of Darcy's law v = −(K_D/μ) ∂P/∂z,
with the bed's particle radius. Ref: [haghpanah2013, Eqs. (6), (7), (A.7)].
"""
permeability_over_porosity_closed_form(c::ColumnParameters) = (4 / 150) * (c.ε / (1 - c.ε))^2 * c.r_p^2

"""
    axial_dispersion_closed_form(c::ColumnParameters, v_0::Real) -> Real

D_L = 0.7 D_m + 0.5 v_0 d_p [m² s⁻¹], d_p = 2 r_p, with the bed's D_m and particle
radius and the reference velocity `v_0` [m s⁻¹]. Ref: [haghpanah2013, Eq. (42)].
"""
axial_dispersion_closed_form(c::ColumnParameters, v_0::Real) = 0.7 * c.D_m + 0.5 * v_0 * (2 * c.r_p)

"""
    with_feed_velocity(p::Haghpanah2013Parameters, v_feed::Real) -> Haghpanah2013Parameters

`p` with the interstitial feed velocity `v_feed` [m s⁻¹] and every other field unchanged.
"""
function with_feed_velocity(p::Haghpanah2013Parameters, v_feed::Real)
    o = p.operating
    fields = map(f -> f === :v_feed ? v_feed : getfield(o, f), fieldnames(OperatingParameters))
    return Haghpanah2013Parameters(p.isotherm, p.column, p.ldf, OperatingParameters(fields...), p.energy)
end

"""
    breakthrough_like_fixture(p::Haghpanah2013Parameters) -> Mocca.Process

A breakthrough process of the fixture's model type and numerics for the parameters `p`;
not simulated.
"""
function breakthrough_like_fixture(p::Haghpanah2013Parameters)
    (; ncells, bt_duration, max_dt) = HAGHPANAH2013_NUMERICS
    return breakthrough_process(p; ncells, duration = bt_duration, max_dt)
end

"""
    ldf_rates(process::Mocca.Process, states::AbstractVector) -> Vector{Vector}

Mocca's LDF rate [mol m⁻³ s⁻¹] from the bed of `process` at each of `states`
(see `transport_test_states`).
"""
function ldf_rates(process::Mocca.Process, states::AbstractVector)
    mt = bed_mass_transfer(process)
    return [collect(Mocca.compute_mass_transfer_rate(mt, s.C, s.q, s.qstar)) for s in states]
end

@testset "T1: LDF rate of the built adsorbent against Eqs. (40), (41), (A.4) [haghpanah2013, Eqs. (40), (41), (A.4); U2 (a)]" begin
    (; p, bt_process) = haghpanah2013_fixtures()
    models = (
        "ldf_model" => ldf_model(p.ldf),
        "adsorbent" => haghpanah2013_adsorbent(p).mass_transfer,
        "bed of the breakthrough fixture" => bed_mass_transfer(bt_process),
    )
    @testset "$label" for (label, mt) in models
        @test mt isa Mocca.LinearDrivingForce
        for s in transport_test_states(p)
            rate = collect(Mocca.compute_mass_transfer_rate(mt, s.C, s.q, s.qstar))
            # Same arithmetic in another order: a few ulp (the plan's 1e-10, tightened).
            @test all(isapprox.(rate, ldf_rate_closed_form(p.ldf, s.C, s.q, s.qstar); rtol = 1.0e-12))
        end
    end
end

@testset "T2: built permeability and axial dispersion against Eqs. (6)-(7), (A.7), (42) [haghpanah2013, Eqs. (6), (7), (42), (A.7); Table 6]" begin
    (; p, bt_process) = haghpanah2013_fixtures()
    # Table 6, row P_L = 0.02 bar: v_feed = 0.58 m/s, a velocity other than Mocca's default
    # of 1 m/s, which the base case's v_feed equals.
    p_table6 = with_feed_velocity(p, 0.58)
    @test p_table6.operating.v_feed != p.operating.v_feed
    cases = ((p, bt_process), (p_table6, breakthrough_like_fixture(p_table6)))
    @testset "v_feed = $(params.operating.v_feed) m/s" for (params, process) in cases
        bed = process.parameters[BED]
        # Mocca stores ε K_D as the cell permeability; a few ulp of rounding.
        @test all(isapprox.(bed[:Permeability] ./ params.column.ε, permeability_over_porosity_closed_form(params.column); rtol = 1.0e-12))
        # rtol 1e-12: Eq. (42), one sum of two products, in another operation order; a few ulp.
        @test only(bed[:AxialDispersion]) ≈ axial_dispersion_closed_form(params.column, params.operating.v_feed) rtol = 1.0e-12
    end
    # Table 3's D_m equals Mocca's default diffusivity (1.6e-5 m² s⁻¹); doubling the bed's
    # D_m shows that D_L takes it from the parameters (at the Table 6 v_feed above).
    @testset "bed D_m × 2, v_feed = $(p_table6.operating.v_feed) m/s" begin
        p_Dm, _ = apply_departures(p_table6, [(:column, :D_m) => 2.0])
        @test p_Dm.column.D_m == 2 * p.column.D_m
        bed = breakthrough_like_fixture(p_Dm).parameters[BED]
        (; D_m, r_p) = p.column
        # rtol 1e-12: Eq. (42), one sum of two products, in another operation order; a few ulp.
        @test only(bed[:AxialDispersion]) ≈ 0.7 * (2 * D_m) + 0.5 * p_Dm.operating.v_feed * (2 * r_p) rtol = 1.0e-12
    end
end

@testset "T3: LDF particle radius kept apart from the bed's particle size [decision 9; haghpanah2013, Eqs. (6), (40), (42)]" begin
    (; p, bt_process) = haghpanah2013_fixtures()
    p_ldf, _ = apply_departures(p, [(:ldf, :r_p) => 2.0])
    p_bed, _ = apply_departures(p, [(:column, :r_p) => 2.0])
    ldf2, bed2 = breakthrough_like_fixture(p_ldf), breakthrough_like_fixture(p_bed)
    states = transport_test_states(p)
    base_rates = ldf_rates(bt_process, states)
    base_bed = bt_process.parameters[BED]
    # A factor 2 on a radius scales r_p² by an exact power of two.
    @testset "×2 on the LDF radius: rate × 1/4, permeability and D_L unchanged" begin
        for (r, r_base) in zip(ldf_rates(ldf2, states), base_rates)
            @test all(isapprox.(r, 0.25 .* r_base; rtol = 1.0e-14))
        end
        @test all(isapprox.(ldf2.parameters[BED][:Permeability], base_bed[:Permeability]; rtol = 1.0e-14))
        @test only(ldf2.parameters[BED][:AxialDispersion]) ≈ only(base_bed[:AxialDispersion]) rtol = 1.0e-14
    end
    @testset "×2 on the bed's particle radius: LDF rate unchanged" begin
        for (r, r_base) in zip(ldf_rates(bed2, states), base_rates)
            @test all(isapprox.(r, r_base; rtol = 1.0e-14))
        end
        # The departure reached the bed: Eqs. (6)-(7) and (42) at the doubled radius.
        @test all(isapprox.(bed2.parameters[BED][:Permeability] ./ p_bed.column.ε, permeability_over_porosity_closed_form(p_bed.column); rtol = 1.0e-12))
        @test only(bed2.parameters[BED][:AxialDispersion]) ≈ axial_dispersion_closed_form(p_bed.column, p_bed.operating.v_feed) rtol = 1.0e-12
    end
end
