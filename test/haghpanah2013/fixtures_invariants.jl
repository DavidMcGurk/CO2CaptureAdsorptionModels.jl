# Tests C1-C5 of docs/plans/haghpanah2013-reproduction-a2-tests.md: mass balances, physical
# bounds, valve faces and the package's metrics against Mocca's, on the shared N = 10
# breakthrough and cycle fixtures of test/haghpanah2013/fixtures.jl. Nothing is written.
using Mocca: Mocca
using CO2CaptureAdsorptionModels: CO2CaptureAdsorptionModels

@isdefined(haghpanah2013_fixtures) || include("fixtures.jl")

"""
    fixture_gas_constant(process::Mocca.Process, P::Real, T::Real) -> Real

Mocca's gas constant R_M in J mol⁻¹ K⁻¹, recovered from its ideal-gas molar
concentration `c = P/(R_M T)` at a pressure `P` in Pa and a temperature `T` in K.
"""
function fixture_gas_constant(process::Mocca.Process, P::Real, T::Real)
    return P / (T * Mocca.molar_concentration(process.flowsheet.gas.thermodynamics, P, T))
end

"""
    fixture_balance_bound(process::Mocca.Process, result::Mocca.ProcessResult, R_M::Real) -> Real

The bound B of plan Sec. 6 in mol: Mocca's nonlinear tolerance times the gas moles
`P V_f / (R_M T)` of every cell of the bed, summed over the cells and the accepted steps
of `result`. `R_M` is the gas constant in J mol⁻¹ K⁻¹.
"""
function fixture_balance_bound(process::Mocca.Process, result::Mocca.ProcessResult, R_M::Real)
    V_f = process.parameters[BED][:FluidVolume]
    N_gas = sum(state -> sum(state[BED][:Pressure] .* V_f ./ (R_M .* state[BED][:Temperature])), result.states)
    # Mocca's DEFAULT_NONLINEAR_TOLERANCE: each step's gas balance converges to
    # |R| Δt ≤ 1e-6 × the cell's gas moles (Mocca balances/convergence.jl).
    return 1.0e-6 * N_gas
end

"""
    fixture_balance_errors(process::Mocca.Process, result::Mocca.ProcessResult, inflows::Tuple{Vararg{Symbol}}, outflows::Tuple{Vararg{Symbol}}) -> Vector

Per component (CO2, N2), in mol: the change of the bed's inventory over `result`, from
Mocca's `component_inventory`, minus the moles that entered through the devices
`inflows` and plus those that left through `outflows`, each from the package's
Eqs. (62)-(64) over the device's whole record.
"""
function fixture_balance_errors(
        process::Mocca.Process, result::Mocca.ProcessResult,
        inflows::Tuple{Vararg{Symbol}}, outflows::Tuple{Vararg{Symbol}},
    )
    bed, parameters = process.flowsheet[BED], process.parameters[BED]
    inventory_0 = Mocca.component_inventory(bed, Mocca.initial_state(process)[BED], parameters)
    inventory_end = Mocca.component_inventory(bed, result.states[end][BED], parameters)
    moles = device -> collect(component_moles(device_record(result, process, device)))
    net = sum(moles, inflows) .- sum(moles, outflows)
    return (inventory_end .- inventory_0) .- net
end

@testset "C1: one-cycle CO2 and N2 balance at N = 10 [haghpanah2013, Eqs. (A.2), (62)-(64)]" begin
    (; p, cycle_process, cycle_result) = haghpanah2013_fixtures()
    R_M = fixture_gas_constant(cycle_process, p.operating.P_H, p.column.T_feed)
    B = fixture_balance_bound(cycle_process, cycle_result, R_M)
    # Rounding in the inventories and the stream sums (plan Sec. 6, decision Q5).
    B_fp = 1.0e-12
    E = fixture_balance_errors(cycle_process, cycle_result, (FEED_DEVICE,), (PRODUCT_DEVICE, EXTRACT_DEVICE))
    @test length(E) == 2
    @test abs(E[1]) <= B + B_fp
    @test abs(E[2]) <= B + B_fp
end

@testset "C2: breakthrough CO2 and N2 balance at N = 10 [haghpanah2013, Eqs. (A.2), (62), (63)]" begin
    (; p, bt_process, bt_result) = haghpanah2013_fixtures()
    R_M = fixture_gas_constant(bt_process, p.operating.P_H, p.column.T_feed)
    B = fixture_balance_bound(bt_process, bt_result, R_M)
    # Rounding in the inventories and the stream sums (plan Sec. 6, decision Q5).
    B_fp = 1.0e-12
    E = fixture_balance_errors(bt_process, bt_result, (FEED_DEVICE,), (PRODUCT_DEVICE,))
    @test length(E) == 2
    @test abs(E[1]) <= B + B_fp
    @test abs(E[2]) <= B + B_fp
end

@testset "C3: Mocca keeps every saved state within its physical bounds (D006/D012) on our runs [haghpanah2013, Eq. (37)]" begin
    (; p, bt_result, cycle_result) = haghpanah2013_fixtures()
    # Saturation capacity of Eq. (37) on the E1 (a) basis, mol per m³ of adsorbent.
    q_sat = p.column.ρ_s .* (collect(p.isotherm.q_sb) .+ collect(p.isotherm.q_sd))
    @testset "$name" for (name, result) in (("breakthrough", bt_result), ("cycle", cycle_result))
        beds = [state[BED] for state in result.states]
        @test !isempty(beds)
        @test all(bed -> all(0 .< bed[:y] .< 1), beds)
        # Mole fractions are summed in floating point: 1e-12 allows some 1e4 ulp.
        @test maximum(bed -> maximum(abs.(sum(bed[:y]; dims = 1) .- 1)), beds) <= 1.0e-12
        @test all(bed -> all(0 .< bed[:AdsorbedConcentration] .< q_sat), beds)
        @test all(bed -> all(bed[:Pressure] .> 0), beds)
        @test all(bed -> all(bed[:Temperature] .> 0), beds)
    end
end

@testset "C4: valve face flow equals the half-cell Darcy flow [haghpanah2013, Eqs. (34)-(35), SI Table 2]" begin
    (; p, cycle_process, cycle_result) = haghpanah2013_fixtures()
    c = p.column
    N = length(cycle_process.parameters[BED][:FluidVolume])
    # Eqs. (34)/(35) in dimensional form: ε π r_in² v at the face, with
    # v = (K_D/μ) ΔP/(Δz/2), K_D = (4/150) (ε/(1-ε))² r_p², Δz = L/N.
    C_v = c.ε * π * c.r_in^2 * (4 / 150) * (c.ε / (1 - c.ε))^2 * c.r_p^2 * 2N / (c.μ * c.L)
    windows = step_windows(p.operating)
    valve_steps = ((:press, FEED_DEVICE), (:bd, PRODUCT_DEVICE), (:evac, EXTRACT_DEVICE))
    @testset "$step through $device" for (step, device) in valve_steps
        rec = restrict(device_record(cycle_result, cycle_process, device), windows[step]...)
        @test !isempty(rec.F)
        P_up = ifelse.(rec.F .>= 0, rec.P_in, rec.P_out)
        # Mocca's device law converges to 1e-3 × the nonlinear tolerance 1e-6 of C_v P_up c_up.
        @test all(abs.(face_flow(rec) .- C_v .* (rec.P_in .- rec.P_out)) .<= 1.0e-9 .* C_v .* P_up)
    end
end

@testset "C5: own metrics against Mocca's on the cycle fixture [haghpanah2013, Eqs. (60), (61), (71); conformance Sec. 6]" begin
    (; p, cycle_process, cycle_result) = haghpanah2013_fixtures()
    mocca_metrics = Mocca.performance(cycle_result)
    record = device -> device_record(cycle_result, cycle_process, device)
    windows = step_windows(p.operating)
    n_evac = component_moles(restrict(record(EXTRACT_DEVICE), windows.evac...))
    n_press = component_moles(restrict(record(FEED_DEVICE), windows.press...))
    n_ads = component_moles(restrict(record(FEED_DEVICE), windows.ads...))
    # Same states, independent summation: rounding only.
    rtol = 1.0e-12
    @test CO2CaptureAdsorptionModels.purity(n_evac) ≈ mocca_metrics.purity rtol = rtol
    @test CO2CaptureAdsorptionModels.recovery(n_evac[1], n_press[1], n_ads[1]) ≈ mocca_metrics.recovery rtol = rtol
    # Eq. (71) per bed volume (M5 (a)); Mocca's per adsorbent volume, (1 - ε) of it.
    own_productivity = CO2CaptureAdsorptionModels.productivity(
        n_evac[1], p.column, CO2CaptureAdsorptionModels.t_cycle(p.operating),
    )
    @test own_productivity / mocca_metrics.productivity ≈ 1 - p.column.ε rtol = rtol
    @testset "moles through $device" for device in (FEED_DEVICE, PRODUCT_DEVICE, EXTRACT_DEVICE)
        own = collect(component_moles(record(device)))
        mocca = Mocca.stream_totals(cycle_result.states, cycle_result.timesteps, device)
        @test length(own) == length(mocca) == 2
        @test all(isapprox.(own, mocca; rtol))
    end
end
