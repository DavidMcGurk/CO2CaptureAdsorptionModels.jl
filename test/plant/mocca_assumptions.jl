# Tests CL34-CL36 of docs/plans/mpc-closed-loop-harness.md (PR B; choice 5 (b) of
# 2026-12-21, an amendment of the answer to question 5 of
# docs/derivations/plant-interface-part2.md): statements PB1-PB6, PB10 and PB11 of that
# derivation about Mocca, checked on the N = 10 fixtures, and the refusal of PB4. Expected
# values are the derivation's formulas written out here from Mocca's stored states, the
# bed's public parameters and the parameter struct's fields; no residual or other Jutul
# storage is read. Nothing is written.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: BED, FEED_DEVICE, PRODUCT_DEVICE, MinistepClock, reset!, simulate_segment, simulator_setup
using Mocca: Mocca
using Test

@isdefined(plant_fixtures) || include("fixtures.jl")

if !@isdefined(CL34_NONLINEAR_TOLERANCE)
    # Mocca's nonlinear tolerance T* for CL34's ministep (1; its energy criterion reads it in
    # K). A fixture value: small, so that the bound is far below every term of the budget.
    const CL34_NONLINEAR_TOLERANCE = 1.0e-10
    # CL36 (ii): the offset of y_CO2 + y_N2 from 1 in the stored state (1), inside the
    # setter's MOLE_FRACTION_SUM_TOLERANCE of 1e-12. A test input.
    const CL36_SUM_OFFSET = 9.0e-13
end

"""
    budget_terms(p::Haghpanah2013Parameters, V_f::AbstractVector{<:Real}, V_s::AbstractVector{<:Real}, R_M::Real, old::AbstractDict, new::AbstractDict, dt::Real) -> NamedTuple

The column totals, in J, of the bed's energy balance over one ministep of length `dt` (s)
from the Mocca flowsheet state `old` to `new`, as the derivation states it for a bed
without a wall (Sec. 2; PB1-PB6, PB11), on cells of fluid and solid volume `V_f`, `V_s`
(m3) with Mocca's gas constant `R_M` (J mol-1 K-1):

- `storage`: sum_j C_eff,j (T_j - T0_j) + (C_pg_M,j / R_M) V_f,j (P_j - P0_j), with
  C_eff,j = V_s,j (rho_s C_ps + C_pg_M_a sum_i q_ij) and C_pg_M_a = C_pg (PB2, PB4) and
  C_pg_M,j = C_pg (y_1j + y_2j) (PB3), every coefficient at the new level (PB1);
- `sorption`: sum_j V_s,j sum_i (C_pg_M,j T_j + dH_i(T_j)) (q_ij - q0_ij), with the
  excess enthalpy zero (PB4) and dH_i, T and C_pg_M at the new level (PB5), dH_i from the
  package's isotherm (D002);
- `port`: -dt sum over the two device ports of F_in h, F_in the molar flow into the end
  cell and h = C_pg_M,cell T_cell + sum_i y_i (h_i(T_up) - h_i(T_cell)) at the upstream
  port's composition and temperature (PB11), with h_i(T_up) - h_i(T_cell) =
  C_pg (T_up - T_cell) for the constant molar heat capacities of the gas (PB3). The feed
  device has the bed on its outlet side, the product device on its inlet side, and F > 0
  runs from inlet to outlet (PB8);
- `capacity`: sum_j C_cell,j, J K-1, Mocca's heat capacity of a cell at the new level:
  C_eff,j plus the gas moles V_f,j P_j / (R_M T_j) times C_pg_M,j.

Conduction and the pressure flux are left out: they cancel in the column sum (PB6).
"""
function budget_terms(
        p::Haghpanah2013Parameters, V_f::AbstractVector{<:Real}, V_s::AbstractVector{<:Real}, R_M::Real,
        old::AbstractDict, new::AbstractDict, dt::Real,
    )
    c = p.column
    iso = haghpanah2013_isotherm(p)
    bed0, bed = old[BED], new[BED]
    T0, T = bed0[:Temperature], bed[:Temperature]
    P0, P = bed0[:Pressure], bed[:Pressure]
    q0, q = bed0[:AdsorbedConcentration], bed[:AdsorbedConcentration]
    y = bed[:y]
    N = length(T)
    C_pg_M = [c.C_pg * (y[1, j] + y[2, j]) for j in 1:N]
    storage, sorption, capacity = 0.0, 0.0, 0.0
    for j in 1:N
        C_eff = V_s[j] * (c.ρ_s * c.C_ps + c.C_pg * (q[1, j] + q[2, j]))
        storage += C_eff * (T[j] - T0[j]) + C_pg_M[j] / R_M * V_f[j] * (P[j] - P0[j])
        dH = heat_of_adsorption(iso, T[j])
        for i in 1:2
            sorption += V_s[j] * (C_pg_M[j] * T[j] + dH[i]) * (q[i, j] - q0[i, j])
        end
        capacity += C_eff + V_f[j] * P[j] / (R_M * T[j]) * C_pg_M[j]
    end
    port = 0.0
    for (device, cell, bed_port) in ((FEED_DEVICE, 1, 2), (PRODUCT_DEVICE, N, 1))
        d = new[device]
        F = only(d[:MolarFlow])
        F_in = bed_port == 2 ? F : -F
        up_inlet = F >= 0
        T_up = only(up_inlet ? d[:InletTemperature] : d[:OutletTemperature])
        y_up = up_inlet ? d[:InletComposition] : d[:OutletComposition]
        h = C_pg_M[cell] * T[cell]
        for i in 1:2
            h += y_up[i, 1] * c.C_pg * (T_up - T[cell])
        end
        port -= dt * F_in * h
    end
    return (; storage, sorption, port, capacity)
end

"""
    mutation_changes(p::Haghpanah2013Parameters, V_s::AbstractVector{<:Real}, old::AbstractDict, new::AbstractDict) -> NamedTuple

The change of CL34's budget, in J, under two of its mutations, from the same states as
`budget_terms`: `dH_old`, dH_i taken at the old temperature,
sum_j V_s,j sum_i (dH_i(T0_j) - dH_i(T_j)) (q_ij - q0_ij); and `C_eff_old`, C_eff taken
with the old loadings, sum_j V_s,j C_pg (sum_i q0_ij - sum_i q_ij) (T_j - T0_j).
"""
function mutation_changes(p::Haghpanah2013Parameters, V_s::AbstractVector{<:Real}, old::AbstractDict, new::AbstractDict)
    c = p.column
    iso = haghpanah2013_isotherm(p)
    bed0, bed = old[BED], new[BED]
    T0, T = bed0[:Temperature], bed[:Temperature]
    q0, q = bed0[:AdsorbedConcentration], bed[:AdsorbedConcentration]
    dH_old, C_eff_old = 0.0, 0.0
    for j in eachindex(T)
        dH0, dH = heat_of_adsorption(iso, T0[j]), heat_of_adsorption(iso, T[j])
        for i in 1:2
            dH_old += V_s[j] * (dH0[i] - dH[i]) * (q[i, j] - q0[i, j])
        end
        C_eff_old += V_s[j] * c.C_pg * ((q0[1, j] + q0[2, j]) - (q[1, j] + q[2, j])) * (T[j] - T0[j])
    end
    return (; dH_old, C_eff_old)
end

"""
    sum_errors(states::AbstractVector) -> Vector{Float64}

For each Mocca flowsheet state of `states`, the largest |y_CO2 + y_N2 - 1| (1) over the
bed's cells, as stored.
"""
function sum_errors(states::AbstractVector)
    return map(states) do state
        y = state[BED][:y]
        maximum(j -> abs(y[1, j] + y[2, j] - 1), axes(y, 2))
    end
end

"""
    with_fraction_sum(state::PlantState, offset::Real) -> PlantState

`state` with y_N2 = (1 - y_CO2) + `offset` (1) in every cell of the bed; the devices are
kept as they are.
"""
function with_fraction_sum(state::PlantState, offset::Real)
    (; P, y, q, T, T_w) = state.bed
    y_new = copy(y)
    y_new[2, :] .= (1 .- y[1, :]) .+ offset
    return PlantState(BedState(P, y_new, q, T, T_w), state.devices)
end

"""
    second_advance(simulator::Symbol) -> NamedTuple

CL36 (ii): a `plant_model` in the simulator mode `simulator` advanced through the
nominal pressurisation of the first cycle from its initial state, then through the
nominal adsorption step from the end state with y_N2 = (1 - y_CO2) + `CL36_SUM_OFFSET`
(`with_fraction_sum`). Returns the stored offsets `stored` (y_CO2 + y_N2 - 1 of each
cell as `set_state` hands the state to Mocca, 1), the states of the second advance's
accepted ministeps `states` and their count `M` (the model's clock).
"""
function second_advance(simulator::Symbol)
    (; p, decision, feed) = plant_fixtures()
    model = plant_model(; simulator)
    start = initial_plant_state(model)
    t_press = step_duration(p.operating, :press, decision)
    first_run = simulate_segment(model, start, CyclePosition(1, :press, 0.0), t_press, decision, feed)
    stored_state = with_fraction_sum(get_state(model, first_run.states[end]), CL36_SUM_OFFSET)
    y = set_state(model, stored_state)[BED][:y]
    stored = [y[1, j] + y[2, j] - 1 for j in axes(y, 2)]
    t_ads = step_duration(p.operating, :ads, decision)
    second_run = simulate_segment(model, stored_state, CyclePosition(1, :ads, 0.0), t_ads, decision, feed)
    return (; stored, states = second_run.states, M = length(model.hook.accepted))
end

@testset "CL34: column energy budget over one accepted ministep within Mocca's temperature criterion [plant-interface-part2, PB1-PB6, PB11]" begin
    (; p, bt_process) = haghpanah2013_fixtures()
    # Preconditions: the breakthrough fixture has no wall, and the step is not rescaled
    # (part 1, PA6).
    @test bt_process.flowsheet[BED].system.thermal isa Mocca.Adiabatic
    parameters = bt_process.parameters[BED]
    @test all(==(1), parameters[:TimeScale])
    V_f, V_s = parameters[:FluidVolume], parameters[:SolidVolume]
    o, c = p.operating, p.column
    R_M = o.P_H / (c.T_feed * Mocca.molar_concentration(bt_process.flowsheet.gas.thermodynamics, o.P_H, c.T_feed))

    # The first report step of the fixture's schedule, from its initial state.
    forces, steps = Mocca.cycle_schedule(bt_process)
    old = Mocca.initial_state(bt_process)
    clock = reset!(MinistepClock{Float64}(nothing), steps[1:1])
    sim, cfg = Mocca.setup_process_simulator(
        bt_process.model, old, bt_process.parameters;
        nonlinear_tolerance = CL34_NONLINEAR_TOLERANCE, output_substates = true, post_ministep_hook = clock,
        info_level = -1,
    )
    # Precondition: Jutul checks convergence before each update, so the state it accepts is
    # the one that met the criterion.
    @test cfg[:check_before_solve]
    case = Mocca.MoccaCase(bt_process.model, steps[1:1], forces[1:1]; state0 = old, parameters = bt_process.parameters)
    states, _ = Mocca.simulate_process(case; simulator = sim, config = cfg)
    # Precondition: the report step is one accepted ministep.
    @test length(clock.accepted) == 1
    new = only(states)
    dt = only(clock.accepted)

    terms = budget_terms(p, V_f, V_s, R_M, old, new, dt)
    budget = terms.storage + terms.sorption + terms.port
    # Each cell's residual over the step is at most T* C_cell,j (Mocca's temperature
    # criterion, balances/convergence.jl), so the column total is at most T* sum_j C_cell,j.
    bound = CL34_NONLINEAR_TOLERANCE * terms.capacity
    @test abs(budget) <= bound

    # Preconditions of the mutations: each changes the budget by more than twice the
    # bound, so the mutated budget exceeds the bound whatever the sign of the budget.
    changes = mutation_changes(p, V_s, old, new)
    @test abs(terms.sorption) > 2 * bound
    @test abs(changes.dH_old) > 2 * bound
    @test abs(changes.C_eff_old) > 2 * bound
    @test abs(terms.port) > 2 * bound
end

@testset "CL35: an adsorbent with C_pa != C_pg is refused [plant-interface-part2, PB4]" begin
    p = haghpanah2013_parameters()
    c = p.column
    column = ColumnParameters((name === :C_pa ? 2 * c.C_pa : getfield(c, name) for name in fieldnames(ColumnParameters))...)
    # Precondition: the changed column differs from the base case only in C_pa.
    @test column.C_pa != column.C_pg
    @test all(name -> name === :C_pa || getfield(column, name) === getfield(c, name), fieldnames(ColumnParameters))
    changed = Haghpanah2013Parameters(p.isotherm, column, p.ldf, p.operating, p.energy)
    err = @test_throws ArgumentError haghpanah2013_adsorbent(changed)
    @test occursin("C_pa", sprint(showerror, err.value))
end

@testset "CL36: y_CO2 + y_N2 stays at accumulated round-off within a solve [plant-interface-part2, PB10]" begin
    (; p, decision, feed) = plant_fixtures()

    @testset "(i) fresh simulator from y_N2 = 1 - y_CO2" begin
        model = plant_model()
        start = with_fraction_sum(initial_plant_state(model), 0.0)
        # Jutul's limit on Newton updates per ministep, as the simulator is configured.
        max_iterations = simulator_setup(model, start)[2][:max_nonlinear_iterations]
        t_press = step_duration(p.operating, :press, decision)
        run = simulate_segment(model, start, CyclePosition(1, :press, 0.0), t_press, decision, feed)
        M = length(model.hook.accepted)
        # One rounding of y_N2 = 1 - y_CO2 in the fresh build, one per Newton update (at most
        # max_iterations per accepted ministep; iterates of a cut attempt are discarded), and
        # one for the sum.
        bound = eps(Float64) * (max_iterations * M + 1)
        @test M == length(run.states)
        @test all(<=(bound), sum_errors(run.states))
    end

    @testset "(ii) fresh simulator given a stored state with y_CO2 + y_N2 - 1 = 9e-13" begin
        model = plant_model()
        max_iterations = simulator_setup(model, initial_plant_state(model))[2][:max_nonlinear_iterations]
        result = second_advance(:fresh)
        bound = eps(Float64) * (max_iterations * result.M + 1)
        # Precondition: Mocca is handed the offset, to within one rounding, and it exceeds
        # the bound, so a simulator that kept the stored y_N2 would fail.
        @test all(s -> abs(s - CL36_SUM_OFFSET) <= eps(Float64), result.stored)
        @test all(>(bound), result.stored)
        @test result.M == length(result.states)
        @test all(<=(bound), sum_errors(result.states))
    end
end
