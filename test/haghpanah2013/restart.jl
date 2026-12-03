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
@isdefined(fixture_balance_bound) || include("fixtures_invariants.jl")
@isdefined(call_sandbox) || include("../sandbox.jl")

if !@isdefined(RESTART_RUNS)
    # The two-cycle call and the call restarted from the fixture's last state, simulated
    # once for PF7 and PF8.
    const RESTART_RUNS = Ref{Union{Nothing, NamedTuple}}(nothing)
end

"""
    restart_runs() -> NamedTuple

`two`, `Mocca.simulate` of the fixture cycle with `cycles = 2`, and `restarted`, one
cycle of it from `Mocca.restart_state` of the fixture's last state; and `dt_two`,
`dt_first`, `dt_restarted`, the lengths (s) of the ministeps Jutul took in the two-cycle
call, in the fixture's one-cycle call repeated with the hook, and in the restarted call.
Each call carries the W10 profiling hook, which PF10 shows leaves states and step lengths
unchanged. The step lengths are read from the ministep reports, because those Mocca
returns are `diff` of cumulative times (Jutul `expand_to_ministeps`, utils.jl:800-802),
which round at the scale of the absolute time (decision on PF7 (a), 2026-12-02).
Simulated on the first call, then returned from memory.
"""
function restart_runs()
    if RESTART_RUNS[] === nothing
        (; cycle_process, cycle_result) = haghpanah2013_fixtures()
        profile = profile_sandbox()
        hooked = function (; kwargs...)
            rows = NamedTuple[]
            hook = call_sandbox(profile, :profiling_hook, rows)
            result = Mocca.simulate(cycle_process; post_ministep_hook = hook, kwargs...)
            return result, [row.dt for row in rows if row.success]
        end
        two, dt_two = hooked(; cycles = 2)
        _, dt_first = hooked()
        state0 = Mocca.restart_state(cycle_process.model, cycle_result.states[end])
        restarted, dt_restarted = hooked(; state0)
        RESTART_RUNS[] = (; two, restarted, dt_two, dt_first, dt_restarted)
    end
    return RESTART_RUNS[]
end

# Mocca's `initial_dt` (s), the `initial_absolute` of the base time-step selector that
# Mocca.simulate and Mocca.simulate_process use when none is passed (Mocca 27b7e6d,
# src/operation/simulator.jl:16, 27).
const MOCCA_INITIAL_DT = 1.0

"""
    jutul_first_ministep(proposed::Real, dT::Real) -> Real

The first ministep (s) Jutul takes in a report step of length `dT` (s) once its step
selection has proposed `proposed` (s), as Jutul 0.5.2 (packages/Jutul/1svOo) settles it:
a proposal above half of `dT` but short of it is halved (the half-remaining rule,
src/simulator/timesteps.jl:28-31, with the bounds `min_timestep` = 0 and `max_timestep`
= Inf of src/simulator/config.jl:19-20 at :32), and the step is cut to `dT`
(src/simulator/simulator.jl:334).
"""
function jutul_first_ministep(proposed::Real, dT::Real)
    dt = (proposed > dT / 2 && proposed < dT) ? dT / 2 : proposed
    return min(dt, dT)
end

"""
    restart_changes_first_ministep(dt_prev::Real, dT::Real; initial_dt::Real = MOCCA_INITIAL_DT) -> Bool

Whether a call restarted at a report step of length `dT` (s) takes a different first
ministep from one call that continues through it after a ministep of `dt_prev` (s). In
Jutul 0.5.2 (packages/Jutul/1svOo), `simulate!` passes each report step the last
ministep of the one before (src/simulator/simulator.jl:253-255) and `solve_timestep!`
picks its first ministep with `pick_timestep` (:327, `new_step = true`). For the first
report step of a call (`step_index == 1`) that is `pick_first_timestep`, `min(dT,
initial_dt)` (src/simulator/timesteps.jl:4-11; src/timesteps.jl:5, `initial_relative` 1
by default, :26, 36) with Mocca's `initial_dt` (Mocca 27b7e6d,
src/operation/simulator.jl:16, 27); for any later one, `pick_next_timestep` proposes
`dt_prev × Inf` (src/timesteps.jl:6, `increase` Inf by default, :26, 35), which is
limited to `dT` and clamped to [0.1, 10] × `dt_prev` (src/simulator/timesteps.jl:4,
13-20; `timestep_max_decrease` and `timestep_max_increase`,
src/simulator/config.jl:48-49). Both proposals then pass `jutul_first_ministep`. From
the same state, every later ministep follows from the first by the same rules, so the
step lengths can differ only if this is true. For `dT` ≤ `initial_dt` it is `10 ×
dt_prev < dT` (for a cycle, `dT` = `first_dt`: a last ministep shorter than
`first_dt`/10); for `dT` > `initial_dt` it is true unless both proposals settle to the
same step.
"""
function restart_changes_first_ministep(dt_prev::Real, dT::Real; initial_dt::Real = MOCCA_INITIAL_DT)
    continued = jutul_first_ministep(clamp(dT, 0.1 * dt_prev, 10.0 * dt_prev), dT)
    restarted = jutul_first_ministep(min(dT, initial_dt), dT)
    return continued != restarted
end

"""
    profile_sandbox() -> Module

A fresh module with `experiments/profile.jl` included, for its `profiling_hook` (W10).
"""
function profile_sandbox()
    sandbox = Module(gensym(:profile))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "profile.jl"))
    return sandbox
end

"""
    cycle_sandbox() -> Module

A fresh module with `experiments/cycle.jl` included, which includes
`experiments/common/haghpanah2013.jl`.
"""
function cycle_sandbox()
    sandbox = Module(gensym(:cycle))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "cycle.jl"))
    return sandbox
end

"""
    window_balance_errors(process::Mocca.Process, result::SimulationSteps, state_start::AbstractDict) -> Vector

The CO2 and N2 balance errors of C1 (mol) over one cycle `result` that started from
`state_start`: the bed inventory change, from Mocca's `component_inventory`, minus the
moles fed less those leaving through the product and extract devices, by Eqs. (62)-(64).
"""
function window_balance_errors(process::Mocca.Process, result::SimulationSteps, state_start::AbstractDict)
    bed, parameters = process.flowsheet[BED], process.parameters[BED]
    inventory_0 = Mocca.component_inventory(bed, state_start[BED], parameters)
    inventory_end = Mocca.component_inventory(bed, result.states[end][BED], parameters)
    moles = device -> collect(component_moles(device_record(result, process, device)))
    net = moles(FEED_DEVICE) .- moles(PRODUCT_DEVICE) .- moles(EXTRACT_DEVICE)
    return (inventory_end .- inventory_0) .- net
end

"""
    primary_differences(process::Mocca.Process, a::AbstractDict, b::AbstractDict, q_sat::AbstractVector{<:Real}) -> Vector{NamedTuple}

For each primary variable of each unit with holdup of the flowsheet model of `process`
(the units and primary variables of `process.model`, a Jutul `MultiModel`, read from its
fields `models` and `primary_variables`), the largest absolute difference between the
states `a` and `b`, in the variable's unit, and that difference relative to
the variable's scale in `a` as Mocca measures cycle changes (Mocca 27b7e6d,
src/operation/css.jl:43-47): per component, the largest magnitude, at least 1e-6 for a
mole fraction and 1e-3 of the component's saturation capacity `q_sat` (mol m⁻³) for a
loading, otherwise at least `eps()`.
"""
function primary_differences(process::Mocca.Process, a::AbstractDict, b::AbstractDict, q_sat::AbstractVector{<:Real})
    model = process.model
    differences = NamedTuple[]
    for unit in keys(model.models), variable in keys(model.models[unit].primary_variables)
        x, y = a[unit][variable], b[unit][variable]
        floor = variable == :y ? 1.0e-6 : variable == :AdsorbedConcentration ? 1.0e-3 .* q_sat : eps()
        scale = x isa AbstractMatrix ? max.(vec(maximum(abs, x; dims = 2)), floor) : max(maximum(abs, x), maximum(floor))
        absolute = maximum(abs, y .- x)
        relative = maximum(abs.(y .- x) ./ scale)
        push!(differences, (; unit, variable, absolute, relative))
    end
    return differences
end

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
