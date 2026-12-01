# Tests B1-B7 of docs/plans/haghpanah2013-reproduction-a2-tests.md (Sec. 3.4): initial
# states, boundary conditions, feed and time stepping of the processes built by
# breakthrough_process and cycle_process, read from Mocca's states on the shared
# fixtures. Expected values are written here from docs/specs/haghpanah2013.md
# (Eqs. (14), (37)-(39), (57)-(59), 7.1, 7.5-7.9, U3, U5, U9, U11) and
# docs/deviations.md (D004, D006), with the parameter structs as inputs.
import Mocca

@isdefined(haghpanah2013_fixtures) || include("fixtures.jl")

"""
    device_value(state::AbstractDict, device::Symbol, name::Symbol) -> Real

The value of the one-entry variable `name` (such as `:MolarFlow` or `:InletPressure`)
of `device` in a flowsheet state.
"""
device_value(state::AbstractDict, device::Symbol, name::Symbol) = only(state[device][name])

"""
    steps_within(timesteps::AbstractVector{<:Real}, t_start::Real, t_end::Real) -> Vector{Int}

Indices of the solver steps of a run, of lengths `timesteps` [s] from the start of the
run, that lie in the step of the cycle from `t_start` to `t_end` [s]; a solver step is
assigned by its midpoint, so that round-off in the end times cannot move it across.
"""
function steps_within(timesteps::AbstractVector{<:Real}, t_start::Real, t_end::Real)
    t = cumsum(timesteps)
    return [k for k in eachindex(timesteps) if t_start < t[k] - timesteps[k] / 2 < t_end]
end

"""
    equilibrium_loading_eq37(p::Haghpanah2013Parameters, c::AbstractVector{<:Real}, T::Real, i::Integer) -> Real

q*_i [mol m⁻³] of Eq. (37) for component `i` at gas concentrations `c` = (c_CO2, c_N2)
[mol m⁻³] and temperature `T` [K], with b_i and d_i from Eqs. (38) and (39) at the
spec's R, and the capacities of Table 2 times ρ_s (E1 (a)).
Ref: [haghpanah2013, Eqs. (37)-(39); E1].
"""
function equilibrium_loading_eq37(p::Haghpanah2013Parameters, c::AbstractVector{<:Real}, T::Real, i::Integer)
    iso, R, ρ_s = p.isotherm, p.column.R, p.column.ρ_s
    b = [iso.b_0[j] * exp(-iso.ΔU_b[j] / (R * T)) for j in 1:2]
    d = [iso.d_0[j] * exp(-iso.ΔU_d[j] / (R * T)) for j in 1:2]
    return ρ_s * iso.q_sb[i] * b[i] * c[i] / (1 + sum(b .* c)) + ρ_s * iso.q_sd[i] * d[i] * c[i] / (1 + sum(d .* c))
end

"""
    test_initial_bed(p::Haghpanah2013Parameters, process::Mocca.Process, P::Real, T::Real) -> Nothing

Tests that the initial bed of `process` is pure N2 at pressure `P` [Pa] and temperature
`T` [K] in every cell, with the N2 loading in equilibrium by Eq. (37) and CO2 only at
Mocca's floors (D006).
"""
function test_initial_bed(p::Haghpanah2013Parameters, process::Mocca.Process, P::Real, T::Real)
    s = Mocca.initial_state(process)[BED]
    @test all(s[:Pressure] .== P)
    @test all(s[:Temperature] .== T)
    # Pure N2, c_CO2 = 0 (U3, U5); the total concentration from the model's equation of
    # state, Mocca's ideal gas, which keeps its own R (plan Sec. 6).
    c_N2 = Mocca.molar_concentration(process.flowsheet.gas.thermodynamics, P, T)
    q_N2 = equilibrium_loading_eq37(p, [0.0, c_N2], T, 2)
    # Same formula in another operation order: a few ulp.
    @test all(isapprox.(s[:AdsorbedConcentration][2, :], q_N2; rtol = 1.0e-12))
    # D006: Mocca floors y_CO2 at 1e-12 and q_CO2 at 1e-10 mol/m³, so they are bounded,
    # never compared with 0; q_CO2 relative to the CO2 saturation capacity of Eq. (37).
    @test all(s[:y][1, :] .<= 1.0e-11)
    q_CO2_saturation = p.column.ρ_s * (p.isotherm.q_sb[1] + p.isotherm.q_sd[1])
    @test all(s[:AdsorbedConcentration][1, :] ./ q_CO2_saturation .<= 1.0e-12)
    return nothing
end

"""
    primary_values(process::Mocca.Process, state::AbstractDict, unit::Symbol) -> Vector

The values of the primary variables of `unit` in a flowsheet `state`, in the order of
the unit's model.
"""
function primary_values(process::Mocca.Process, state::AbstractDict, unit::Symbol)
    return [state[unit][k] for k in keys(process.model.models[unit].primary_variables)]
end

@testset "B1: breakthrough initial state, P_H and T_feed, pure N2 at equilibrium, adiabatic [haghpanah2013, 7.1, U3; D006]" begin
    fx = haghpanah2013_fixtures()
    p = fx.p
    @test fx.bt_process.flowsheet[BED].system.thermal isa Mocca.Adiabatic
    test_initial_bed(p, fx.bt_process, p.operating.P_H, p.column.T_feed)
end

@testset "B2: cycle initial state, P_L and T = T_w = T_feed = T_a, pure N2 at equilibrium, with wall [haghpanah2013, 7.5, U5; D006]" begin
    fx = haghpanah2013_fixtures()
    p = fx.p
    @test fx.cycle_process.flowsheet[BED].system.thermal isa Mocca.WithWall
    test_initial_bed(p, fx.cycle_process, p.operating.P_L, p.column.T_feed)
    @test all(Mocca.initial_state(fx.cycle_process)[BED][:WallTemperature] .== p.column.T_a)
end

@testset "B3: boundary pressures of Eqs. (57)-(59), τ from the start of each step [haghpanah2013, Eqs. (57)-(59), Table 4, U9, U11]" begin
    fx = haghpanah2013_fixtures()
    o, result = fx.p.operating, fx.cycle_result
    # The four steps of 7.5 in order with the Table 4 durations, and no idle or hold time (U9).
    @test [st.duration for st in Mocca.stages(fx.cycle_process)] == [o.t_press, o.t_ads, o.t_bd, o.t_evac]
    # rtol 1e-12: a sum of four durations, possibly in another order; a few ulp.
    @test sum(st.duration for st in Mocca.stages(fx.cycle_process)) ≈ o.t_press + o.t_ads + o.t_bd + o.t_evac rtol = 1.0e-12
    # Eqs. (57)-(59) in dimensional time t = τ L/v_0 [s], measured from the start of the step (U11).
    t0_bd = o.t_press + o.t_ads
    ramps = (
        ("pressurisation, Eq. (57), feed end", FEED_DEVICE, :InletPressure, 0.0, o.t_press, t -> o.P_H - (o.P_H - o.P_L) * exp(-o.λ * t)),
        ("blowdown, Eq. (58), product end", PRODUCT_DEVICE, :OutletPressure, t0_bd, o.t_bd, t -> o.P_I + (o.P_H - o.P_I) * exp(-o.λ * t)),
        ("evacuation, Eq. (59), feed end", EXTRACT_DEVICE, :OutletPressure, t0_bd + o.t_bd, o.t_evac, t -> o.P_L + (o.P_I - o.P_L) * exp(-o.λ * t)),
    )
    t_end = cumsum(result.timesteps)
    @testset "$label" for (label, device, port, t_start, duration, P_boundary) in ramps
        steps = steps_within(result.timesteps, t_start, t_start + duration)
        @test !isempty(steps)
        for k in steps
            # Jutul applies a boundary force at the end of each backward Euler step
            # (Jutul 0.5.2, perform_step!: time = current time + dt). Tolerance: the device
            # port equations converge to 1e-3 × the nonlinear tolerance.
            @test device_value(result.states[k], device, port) ≈ P_boundary(t_end[k] - t_start) rtol = 1.0e-9
        end
    end
end

@testset "B4: adsorption feed F/c(P_out, T_in) = ε π r_in² v_feed, interstitial velocity [haghpanah2013, Eq. (14), Table 3]" begin
    fx = haghpanah2013_fixtures()
    c, o = fx.p.column, fx.p.operating
    Q_feed = c.ε * π * c.r_in^2 * o.v_feed
    runs = (
        ("breakthrough", fx.bt_process, fx.bt_result, collect(eachindex(fx.bt_result.timesteps))),
        ("cycle, adsorption step", fx.cycle_process, fx.cycle_result, steps_within(fx.cycle_result.timesteps, o.t_press, o.t_press + o.t_ads)),
    )
    @testset "$label" for (label, process, result, steps) in runs
        thermo = process.flowsheet.gas.thermodynamics
        @test !isempty(steps)
        for k in steps
            s = result.states[k]
            c_feed = Mocca.molar_concentration(
                thermo, device_value(s, FEED_DEVICE, :OutletPressure), device_value(s, FEED_DEVICE, :InletTemperature),
            )
            # The device law converges to 1e-3 × the nonlinear tolerance of its flow.
            @test device_value(s, FEED_DEVICE, :MolarFlow) / c_feed ≈ Q_feed rtol = 1.0e-9
        end
    end
end

@testset "B5: no result depends on the N2 molar mass [decision 4]" begin
    fx = haghpanah2013_fixtures()
    (; ncells, max_dt) = HAGHPANAH2013_NUMERICS
    base_gas = haghpanah2013_gas(fx.p)
    # 0.030 kg/mol: any N2 molar mass other than the base gas's; everything else as in it.
    gas_M = Mocca.Gas(
        base_gas.names; molar_masses = (N2 = 0.03,), thermodynamics = base_gas.thermodynamics,
        transport = base_gas.transport, viscosity = base_gas.viscosity, density = base_gas.density,
        diffusivity = base_gas.diffusivity,
    )
    @test gas_M.molar_masses[2] != base_gas.molar_masses[2]
    @test gas_M.molar_masses[1] == base_gas.molar_masses[1]
    process_M = cycle_process(fx.p; ncells, max_dt, gas = gas_M)
    @test process_M.flowsheet[BED].system.molecular_masses[2] == gas_M.molar_masses[2]
    result_M = Mocca.simulate(process_M)
    # Exact: with molar heat capacities and given μ and D_m, M_N2 enters no residual.
    @test result_M.timesteps == fx.cycle_result.timesteps
    @testset "device $device: every step" for device in (FEED_DEVICE, PRODUCT_DEVICE, EXTRACT_DEVICE)
        # A different number of steps fails the timestep test above.
        @test all(
            primary_values(process_M, s_M, device) == primary_values(fx.cycle_process, s, device)
                for (s_M, s) in zip(result_M.states, fx.cycle_result.states)
        )
    end
    @test primary_values(process_M, result_M.states[end], BED) == primary_values(fx.cycle_process, fx.cycle_result.states[end], BED)
end

@testset "B6: time steps at most max_dt, summing to the cycle time [D004; haghpanah2013, U9]" begin
    fx = haghpanah2013_fixtures()
    o, Δt = fx.p.operating, fx.cycle_result.timesteps
    @test all(Δt .<= HAGHPANAH2013_NUMERICS.max_dt)
    # Sum of about 100 steps: round-off only.
    @test sum(Δt) ≈ o.t_press + o.t_ads + o.t_bd + o.t_evac rtol = 1.0e-12
end

@testset "B7: time-step inputs are checked at the boundary, 0 < first_dt ≤ max_dt [julia-code rule; D015]" begin
    timestepping = CO2CaptureAdsorptionModels.haghpanah2013_timestepping
    @test timestepping(1.0, 0.05, false) isa Mocca.TimeStepping
    @test timestepping(1.0, 1.0, true) isa Mocca.TimeStepping
    @testset "max_dt = $max_dt s, first_dt = $first_dt s" for (max_dt, first_dt) in
        ((1.0, 2.0), (1.0, 0.0), (1.0, -0.05), (0.0, 0.0), (-1.0, 0.05))
        caught = try
            timestepping(max_dt, first_dt, false)
            nothing
        catch error
            error
        end
        @test caught isa ArgumentError
        # The message names the offending value with its unit (julia-code rule).
        @test caught !== nothing && occursin(r"(max_dt|first_dt).* s\b", sprint(showerror, caught))
    end
end
