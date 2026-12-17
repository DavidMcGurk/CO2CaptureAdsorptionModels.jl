# Helpers of the restart tests (test/haghpanah2013/restart.jl): the restarted and continued
# runs, Mocca's first ministep, the script sandboxes and the differences between runs.
# Holds no test sets, so that a file run on its own, or in another process group of the
# fast tier, can load these helpers without running restart.jl's tests.
using CO2CaptureAdsorptionModels
using Mocca: Mocca

@isdefined(haghpanah2013_fixtures) || include("fixtures.jl")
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
