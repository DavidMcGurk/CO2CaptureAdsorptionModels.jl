# Tests PF7 and PF8 of docs/plans/haghpanah2013-reproduction-a2b-performance.md: one
# cycle per Mocca.simulate call, restarted from Mocca.restart_state, against one call of
# two cycles (Sec. 2, Restart; decision 5), and the cycle-window helper of W6. On the
# shared N = 10 cycle fixture; nothing is written.
#
# Interface this file fixes, where the plan names none: W6 is
# `kth_cycle(result::SimulationSteps, k::Integer, t_cycle::Real) -> SimulatedSteps` in
# experiments/common/haghpanah2013.jl, the states and step lengths of cycle k, with the
# cycle length t_cycle(p.operating) (spec U9) passed in (decision of 2026-12-02: no Mocca
# type is constructed and no unexported Mocca function is called for it).
using CO2CaptureAdsorptionModels
using Mocca: Mocca

@isdefined(haghpanah2013_fixtures) || include("fixtures.jl")
@isdefined(fixture_balance_bound) || include("fixtures_invariants_helpers.jl")
@isdefined(call_sandbox) || include("../sandbox.jl")
@isdefined(restart_changes_first_ministep) || include("restart_helpers.jl")

@testset "PF7, PF9 exemption: when a restarted call takes another first ministep than one continued call [Jutul 0.5.2 pick_timestep; Mocca 27b7e6d initial_dt; closed form]" begin
    # Dyadic step lengths (s), so that every product and comparison is exact.
    # dT up to initial_dt = 1 s: another first ministep only if 10 × dt_prev < dT.
    @test !restart_changes_first_ministep(2.0^-7, 2.0^-4)   # 10 × 2^-7 s ≥ 2^-4 s
    @test restart_changes_first_ministep(2.0^-8, 2.0^-4)    # 10 × 2^-8 s < 2^-4 s
    @test restart_changes_first_ministep(2.0^-4, 1.0)       # 0.625 s halved to 0.5 s, against 1 s
    @test !restart_changes_first_ministep(2.0^-3, 1.0)
    # dT = 2 s, above initial_dt: the restarted call takes 1 s. The continued call takes
    # 2 s after 1 s, 1 s after 1/8 s (1.25 s halved to dT/2) and 0.625 s after 1/16 s.
    @test restart_changes_first_ministep(1.0, 2.0)
    @test !restart_changes_first_ministep(2.0^-3, 2.0)
    @test restart_changes_first_ministep(2.0^-4, 2.0)
    @test (jutul_first_ministep(1.25, 2.0), jutul_first_ministep(1.0, 2.0), jutul_first_ministep(3.0, 2.0)) == (1.0, 1.0, 2.0)
end

@testset "PF7: one cycle per call from restart_state against one call of two cycles [A2b Sec. 2, Restart; decision 5; C1]" begin
    (; p, cycle_process, cycle_result) = haghpanah2013_fixtures()
    (; two, restarted, dt_two, dt_first, dt_restarted) = restart_runs()
    first_dt = cycle_process.timestepping.first_dt
    t_cycle = CO2CaptureAdsorptionModels.t_cycle(p.operating)

    # (a) The lengths of the ministeps Jutul took, from its ministep reports, agree
    # exactly, unless the restarted call's first ministep differs from the continued
    # call's (restart_changes_first_ministep, Sec. 2, Restart; for a cycle, a last
    # ministep of cycle 1 shorter than first_dt/10); that case is recorded, not asserted.
    # Same number of ministeps as the fixture; their returned lengths carry the rounding
    # of cumulative times, so only the count is compared.
    @test length(dt_first) == length(cycle_result.timesteps)
    # The first report step of cycle 2, where the restarted call starts.
    dT = first(Mocca.cycle_schedule(cycle_process)[2])
    if restart_changes_first_ministep(dt_first[end], dT)
        @info "PF7 (a): the restarted call takes another first ministep; step lengths not compared" last_ministep_s = dt_first[end] first_report_step_s = dT first_dt_s = first_dt
    else
        @test dt_two == vcat(dt_first, dt_restarted)
    end

    # (b) Each run's cycle 2 closes its CO2 and N2 balance within the C1 bound.
    window = Mocca.cycle_window(two.timesteps, t_cycle, 2)
    sandbox = cycle_sandbox()
    two_cycle_2 = call_sandbox(sandbox, :kth_cycle, two, 2, t_cycle)
    R_M = fixture_gas_constant(cycle_process, p.operating.P_H, p.column.T_feed)
    # Rounding in the inventories and the stream sums (A2 plan Sec. 6, decision Q5).
    B_fp = 1.0e-12
    @testset "$name" for (name, result, state_start) in (
            ("one call of two cycles", two_cycle_2, two.states[first(window) - 1]),
            ("restarted call", restarted, cycle_result.states[end]),
        )
        B = fixture_balance_bound(cycle_process, result, R_M)
        E = window_balance_errors(cycle_process, result, state_start)
        @test length(E) == 2
        @test abs(E[1]) <= B + B_fp
        @test abs(E[2]) <= B + B_fp
    end

    # (c) Reported, no threshold (decision 5): no bound on the divergence of two
    # trajectories follows from the solver tolerance.
    q_sat = p.column.ρ_s .* (collect(p.isotherm.q_sb) .+ collect(p.isotherm.q_sd))
    differences = primary_differences(cycle_process, two.states[end], restarted.states[end], q_sat)
    for d in differences
        @info "PF7 (c): end of cycle 2, one call against restarted call" d.unit d.variable d.absolute d.relative
    end
    @info "PF7 (c): Mocca.cycle_change between the two end states" change = Mocca.cycle_change(cycle_process.model, two.states[end], restarted.states[end])
    @testset "amounts through $device" for device in (FEED_DEVICE, PRODUCT_DEVICE, EXTRACT_DEVICE)
        a = collect(component_moles(device_record(two_cycle_2, cycle_process, device)))
        b = collect(component_moles(device_record(restarted, cycle_process, device)))
        @info "PF7 (c): cycle-2 moles through $device (CO2, N2), mol" one_call = a restarted = b difference = b .- a
        @test length(a) == length(b) == 2
    end
    cycle_performance = sandbox_global(sandbox, :cycle_performance)
    ncells = HAGHPANAH2013_NUMERICS.ncells
    metrics_two = Base.invokelatest(cycle_performance, two_cycle_2, cycle_process, p, ncells)
    metrics_restarted = Base.invokelatest(cycle_performance, restarted, cycle_process, p, ncells)
    for (name, a, b) in zip(sandbox_global(sandbox, :PERFORMANCE_HEADER), metrics_two, metrics_restarted)
        @info "PF7 (c): cycle-2 $name" one_call = a restarted = b difference = b - a
    end
    @test length(metrics_two) == length(metrics_restarted) == length(sandbox_global(sandbox, :PERFORMANCE_HEADER))
end

@testset "PF8: kth_cycle returns the states and step lengths of cycle k [A2b W6; Mocca cycle_window]" begin
    (; p, cycle_result) = haghpanah2013_fixtures()
    (; two) = restart_runs()
    kth_cycle = sandbox_global(cycle_sandbox(), :kth_cycle)
    t_cycle = CO2CaptureAdsorptionModels.t_cycle(p.operating)
    whole = Base.invokelatest(kth_cycle, cycle_result, 1, t_cycle)
    @test whole isa SimulatedSteps
    @test whole.states == cycle_result.states
    @test whole.timesteps == cycle_result.timesteps
    second = Base.invokelatest(kth_cycle, two, 2, t_cycle)
    window = Mocca.cycle_window(two.timesteps, t_cycle, 2)
    @test second.states == two.states[window]
    @test second.timesteps == two.timesteps[window]
    # 1e-9 s: the tolerance Mocca.cycle_window allows at each end of the window
    # (Mocca 27b7e6d, src/operation/metrics.jl:17-18).
    @test abs(sum(second.timesteps) - CO2CaptureAdsorptionModels.t_cycle(p.operating)) <= 1.0e-9
    # A cycle outside the simulated time is refused, naming its end and the time held.
    @testset "refuses cycle $k of two" for k in (0, 3)
        message = try
            Base.invokelatest(kth_cycle, two, k, t_cycle)
            nothing
        catch caught
            caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
        end
        named = ("k = $k", string(k * t_cycle), string(sum(two.timesteps; init = 0.0)))
        @test message !== nothing && all(name -> occursin(name, message), named)
    end
end

@testset "SimulatedSteps: the package's own holder of states and step lengths reads as Mocca's result does [decision of 2026-12-02, Mocca's exported API]" begin
    (; cycle_process, cycle_result) = haghpanah2013_fixtures()
    steps = SimulatedSteps(cycle_result.states, cycle_result.timesteps)
    @test steps isa SimulationSteps && cycle_result isa SimulationSteps
    # The same states and step lengths give the same record, field by field, exact.
    @testset "device $device" for device in (FEED_DEVICE, PRODUCT_DEVICE, EXTRACT_DEVICE)
        a, b = device_record(steps, cycle_process, device), device_record(cycle_result, cycle_process, device)
        @test all(name -> getfield(a, name) == getfield(b, name), fieldnames(DeviceRecord))
    end
    # One state per step, and positive step lengths.
    @test_throws ArgumentError SimulatedSteps(cycle_result.states[2:end], cycle_result.timesteps)
    @test_throws ArgumentError SimulatedSteps(cycle_result.states[1:2], [1.0, 0.0])
    @test_throws ArgumentError SimulatedSteps(cycle_result.states[1:2], [1.0, -1.0])
end
