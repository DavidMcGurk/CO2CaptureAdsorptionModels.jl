# Helpers of the fixture invariants (test/haghpanah2013/fixtures_invariants.jl): the gas
# constant of a process and the bound and errors of a mass balance.
# Holds no test sets, so that a file run on its own, or in another process group of the
# fast tier, can load these helpers without running fixtures_invariants.jl's tests.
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
    fixture_balance_bound(process::Mocca.Process, result::SimulationSteps, R_M::Real) -> Real

The bound B of plan Sec. 6 in mol: Mocca's nonlinear tolerance times the gas moles
`P V_f / (R_M T)` of every cell of the bed, summed over the cells and the accepted steps
of `result`. `R_M` is the gas constant in J mol⁻¹ K⁻¹.
"""
function fixture_balance_bound(process::Mocca.Process, result::SimulationSteps, R_M::Real)
    V_f = process.parameters[BED][:FluidVolume]
    N_gas = sum(state -> sum(state[BED][:Pressure] .* V_f ./ (R_M .* state[BED][:Temperature])), result.states)
    # Mocca's DEFAULT_NONLINEAR_TOLERANCE: each step's gas balance converges to
    # |R| Δt ≤ 1e-6 × the cell's gas moles (Mocca balances/convergence.jl).
    return 1.0e-6 * N_gas
end

"""
    fixture_balance_errors(process::Mocca.Process, result::SimulationSteps, inflows::Tuple{Vararg{Symbol}}, outflows::Tuple{Vararg{Symbol}}) -> Vector

Per component (CO2, N2), in mol: the change of the bed's inventory over `result`, from
Mocca's `component_inventory`, minus the moles that entered through the devices
`inflows` and plus those that left through `outflows`, each from the package's
Eqs. (62)-(64) over the device's whole record.
"""
function fixture_balance_errors(
        process::Mocca.Process, result::SimulationSteps,
        inflows::Tuple{Vararg{Symbol}}, outflows::Tuple{Vararg{Symbol}},
    )
    bed, parameters = process.flowsheet[BED], process.parameters[BED]
    inventory_0 = Mocca.component_inventory(bed, Mocca.initial_state(process)[BED], parameters)
    inventory_end = Mocca.component_inventory(bed, result.states[end][BED], parameters)
    moles = device -> collect(component_moles(device_record(result, process, device)))
    net = sum(moles, inflows) .- sum(moles, outflows)
    return (inventory_end .- inventory_0) .- net
end
