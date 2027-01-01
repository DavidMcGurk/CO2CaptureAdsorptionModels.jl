# Newton route to the cyclic steady state of the haghpanah2013 cycle (X1 plan W2, Sec.
# 2.7; decision 2; D010): `Mocca.cyclic_steady_state` with the `[css]` settings of the
# config, then `confirm_cycles` plain cycles from its steady state on Newton's own steps
# and as many on the scheduled steps, and, if Newton's steps were frozen off the
# schedule, the plain cycles of question 14 (b) on the scheduled steps. Shared by
# experiments/css_cycle.jl and experiments/mpc_training.jl (the initial state of a
# training run, MPC plan Sec. 2.11, question 13 (a); W11). Included after
# experiments/common/haghpanah2013.jl, whose CSV helpers and convergence log it uses.

"""
    CSS_HEADER -> Vector{String}

Columns of `css.csv` (X1 plan W2, Sec. 2.7): `phase`; `index`, the row's number within its
phase; `cycle`, its cycle in `performance.csv`; `cycle_change` (1, `Mocca.cycle_change`);
`ministeps` taken and `report_steps` given; and, on the `steady` row only, `converged`
and `iterations` of Mocca's result, `frozen` (`frozen_steps`) and `fallback`, the outcome
of question 14 (b): `none` (not frozen), `converged` or `cap`. The phases are `history`
(one row per entry of Mocca's `history`, every phase and grid, with only `index` and
`cycle_change`), `confirm_newton_steps`, `confirm_scheduled` and `fallback` (one row per
cycle), and `steady` (cycle 0, the steady cycle, with the last `history` entry), written
last.
"""
const CSS_HEADER = [
    "phase", "index", "cycle", "cycle_change", "ministeps", "report_steps", "converged", "iterations", "frozen", "fallback",
]

"""
    NEWTON_OUTPUTS -> NamedTuple

The file names the Newton route writes, by role: `performance`, `profiles` (step-end
profiles), `css`, `timing` and `bed_end_flows`. The names experiments/css_cycle.jl uses.
A caller may add the optional role `energy_series` (`ENERGY_SERIES_HEADER`), which no
default writes; it then holds the series of the steady cycle only (`newton_route`).
"""
const NEWTON_OUTPUTS = (
    performance = "performance.csv", profiles = "step_end_profiles.csv", css = "css.csv", timing = "timing.csv",
    bed_end_flows = "bed_end_flows.csv",
)

"""
    ENERGY_SERIES_HEADER -> Vector{String}

Columns of the energy series, the optional `energy_series` output of `newton_route`
(official-runs tests RF4 (a), (b), (f), decisions 1a, 8): `cycle`, its cycle in
`performance.csv`, the steady cycle (`newton_route`);
`step` (`press`, `ads`, `bd` or `evac`); and per accepted solver step of that step, the
face flow `Q_m3_s` (m³ s⁻¹) and face pressure `P_Pa` (Pa) the step energy integrates,
both port pressures of the step's device `P_inlet_port_Pa` and `P_outlet_port_Pa` (Pa),
the step length `dt_s` (s) and, on `ads` rows only (empty elsewhere), `P_1_Pa`, the first
cell's pressure at the step's end (Pa); all from `energy_step_series`.
"""
const ENERGY_SERIES_HEADER = ["cycle", "step", "Q_m3_s", "P_Pa", "P_inlet_port_Pa", "P_outlet_port_Pa", "dt_s", "P_1_Pa"]

"""
    energy_series_rows(cycle::Integer, series::NamedTuple) -> String

The lines of the energy series (`ENERGY_SERIES_HEADER`) of one cycle, number `cycle`,
from its `energy_step_series` result `series`, step by step in the order press, ads, bd,
evac. Each value is written by `string`, which round-trips a Float64 exactly.
"""
function energy_series_rows(cycle::Integer, series::NamedTuple)
    return join(
        begin
            s = series[step]
            n = length(s.Δt)
            P_1 = s.P_1 === nothing ? fill("", n) : s.P_1
            csv_rows(AbstractVector[fill(cycle, n), fill(String(step), n), s.Q, s.P, s.P_in, s.P_out, s.Δt, P_1])
        end for step in (:press, :ads, :bd, :evac)
    )
end

"""
    write_energy_series(run::CO2CaptureAdsorptionModels.Run, cycle::Integer, series::NamedTuple; outputs::NamedTuple) -> Nothing

Append the energy series `series` of one simulated cycle (its `energy_step_series`
result) as cycle `cycle` to the `energy_series` file of `outputs`; nothing if `outputs`
has no such role.
"""
function write_energy_series(run::CO2CaptureAdsorptionModels.Run, cycle::Integer, series::NamedTuple; outputs::NamedTuple)
    haskey(outputs, :energy_series) || return nothing
    append_output(run, outputs.energy_series, energy_series_rows(cycle, series))
    return nothing
end

"""
    css_method(css::AbstractDict) -> Symbol

The `method` entry of the `[css]` table `css`: `"newton"` gives `:newton`, the only
method this script runs; any other value is refused, naming it.
"""
function css_method(css::AbstractDict)
    value = get(css, "method", nothing)
    value == "newton" ||
        throw(ArgumentError("[css] method must be \"newton\", the only route of this script, got $(repr(value))"))
    return :newton
end

"""
    css_handover(css::AbstractDict) -> Union{Int, Float64}

The `handover` entry of the `[css]` table `css`, as `Mocca.cyclic_steady_state` takes
it: a number of plain cycles (an integer ≥ 0), or a cycle change in (0, 1) (1) to reach
by Anderson acceleration first (Mocca 27b7e6d, src/interface/process.jl:365-366). Any
other value, a float ≥ 1 included, is refused, naming it.
"""
function css_handover(css::AbstractDict)
    value = get(css, "handover", nothing)
    (value isa Integer && !(value isa Bool) && value >= 0) && return Int(value)
    (value isa AbstractFloat && 0 < value < 1) && return Float64(value)
    throw(
        ArgumentError(
            "[css] handover must be a number of plain cycles (an integer >= 0) or a cycle change in (0, 1) (1), " *
                "got $(repr(value))",
        ),
    )
end

"""
    css_krylov(css::AbstractDict) -> Union{Symbol, Bool, Int}

The `krylov` entry of the `[css]` table `css`, as `Mocca.cyclic_steady_state` takes it
(Mocca 27b7e6d, src/interface/process.jl:367-368): `"auto"` gives `:auto`; `true` or
`false`; or a positive number of variables. Any other value is refused, naming it.
"""
function css_krylov(css::AbstractDict)
    value = get(css, "krylov", nothing)
    value == "auto" && return :auto
    value isa Bool && return value
    (value isa Integer && value >= 1) && return Int(value)
    throw(ArgumentError("[css] krylov must be \"auto\", true, false or a positive number of variables, got $(repr(value))"))
end

"""
    css_coarse_cells(css::AbstractDict) -> Union{Int, Nothing}

The `coarse_cells` entry of the `[css]` table `css`: a positive number of cells, or
`"none"`, which gives `nothing` and starts every grid from the initial state (Mocca
27b7e6d, src/interface/process.jl:340-341). Any other value is refused, naming it.
"""
function css_coarse_cells(css::AbstractDict)
    value = get(css, "coarse_cells", nothing)
    value == "none" && return nothing
    (value isa Integer && !(value isa Bool) && value >= 1) && return Int(value)
    throw(ArgumentError("[css] coarse_cells must be a positive number of cells or \"none\", got $(repr(value))"))
end

"""
    newton_css_settings(css::AbstractDict) -> NamedTuple

The checked Newton settings of a `[css]` table `css`, as `newton_route` takes them:
`method` (`css_method`), `tol` (1, the cycle change Newton's method stops below, and the
fallback's target), `handover` (`css_handover`), `krylov` (`css_krylov`), `coarse_cells`
(`css_coarse_cells`), `max_cycles` (bounds only Mocca's Anderson stages), `warm_start`,
`confirm_cycles` (cycles per set of confirmation cycles), `confirm_nonlinear_tolerance`
(1, of both sets) and `fallback_max_cycles` (the cap of question 14 (b)). Each is
required; other entries are the caller's to check.
"""
function newton_css_settings(css::AbstractDict)
    return (;
        method = css_method(css),
        tol = positive_real(css, "tol", "1"; table_name = "css"),
        handover = css_handover(css),
        krylov = css_krylov(css),
        coarse_cells = css_coarse_cells(css),
        max_cycles = positive_integer(css, "max_cycles"; table_name = "css"),
        warm_start = boolean_entry(css, "warm_start"; table_name = "css"),
        confirm_cycles = positive_integer(css, "confirm_cycles"; table_name = "css"),
        confirm_nonlinear_tolerance = positive_real(css, "confirm_nonlinear_tolerance", "1"; table_name = "css"),
        fallback_max_cycles = positive_integer(css, "fallback_max_cycles"; table_name = "css"),
    )
end

"""
    IncompleteCycle(message::AbstractString)

The exception `simulate_steps` throws when a cycle stops short of its steps; `message`
names both sums of step lengths in s. Defined here, so that no Mocca type is constructed
outside Mocca (A2b plan, decision (b) of 2026-12-02).
"""
struct IncompleteCycle <: Exception
    message::String
end

Base.showerror(io::IO, e::IncompleteCycle) = print(io, "IncompleteCycle: ", e.message)

"""
    simulate_steps(process::Mocca.Process, state0::AbstractDict, ministeps::AbstractVector{<:Real}, forces::AbstractVector; nonlinear_tolerance::Real, solver_options::NamedTuple) -> SimulatedSteps

One cycle of `process` from `state0` on the given `ministeps` (s) as report steps, each
with its force object of `forces` (`ministep_forces`): `Mocca.simulate_process` with
`output_substates = true`, `info_level = -1` and `nonlinear_tolerance` (1), the settings
`Mocca.simulate` uses (Mocca 27b7e6d, src/operation/simulator.jl:97-99), plus
`solver_options`. Throws `IncompleteCycle`, naming both sums in s, unless the steps
returned sum to those given, the check of `Mocca.simulate` (src/interface/process.jl:286).
"""
function simulate_steps(
        process::Mocca.Process, state0::AbstractDict, ministeps::AbstractVector{<:Real}, forces::AbstractVector;
        nonlinear_tolerance::Real, solver_options::NamedTuple,
    )
    states, timesteps = Mocca.simulate_process(
        state0, process.model, ministeps, process.parameters, forces;
        output_substates = true, info_level = -1, nonlinear_tolerance, solver_options...,
    )
    (!isempty(timesteps) && isapprox(sum(timesteps), sum(ministeps))) ||
        throw(IncompleteCycle("the cycle stopped at $(sum(timesteps)) s of its $(sum(ministeps)) s"))
    return SimulatedSteps(states, timesteps)
end

"""
    css_row(phase::AbstractString, fields::NamedTuple) -> String

The line of `css.csv` for `phase` with the `fields` named after columns of `CSS_HEADER`;
the other columns are empty. A field that names no column is refused.
"""
function css_row(phase::AbstractString, fields::NamedTuple)
    for name in keys(fields)
        (string(name) in CSS_HEADER && name != :phase) ||
            throw(ArgumentError("css.csv has no column $(repr(string(name))) to fill"))
    end
    values = [name == "phase" ? phase : get(fields, Symbol(name), "") for name in CSS_HEADER]
    return csv_rows(AbstractVector[[value] for value in values])
end

"""
    write_profiles(run::CO2CaptureAdsorptionModels.Run, cycle::Integer, result::SimulationSteps, p::Haghpanah2013Parameters, ncells::Integer; outputs::NamedTuple = NEWTON_OUTPUTS) -> Nothing

Append the bed profiles of one simulated cycle `result`, with `ncells` cells, at the end
of each of its steps (`step_end_states`) to the step-end profiles file of `outputs`
(`step_end_profiles.csv` by default), as cycle `cycle`.
"""
function write_profiles(
        run::CO2CaptureAdsorptionModels.Run, cycle::Integer, result::SimulationSteps, p::Haghpanah2013Parameters,
        ncells::Integer; outputs::NamedTuple = NEWTON_OUTPUTS,
    )
    profiles = AbstractVector[Int[], String[], (Float64[] for _ in PROFILE_HEADER)...]
    for (step, bed) in step_end_states(result, p.operating)
        append!(profiles[1], fill(cycle, ncells))
        append!(profiles[2], fill(step, ncells))
        foreach(append!, profiles[3:end], profile_columns(bed))
    end
    append_output(run, outputs.profiles, csv_rows(profiles))
    return nothing
end

"""
    record_cycle(run::CO2CaptureAdsorptionModels.Run, process::Mocca.Process, p::Haghpanah2013Parameters, ncells::Integer, phase::AbstractString, index::Integer, cycle::Integer, state0::AbstractDict, timed::NamedTuple, report_steps::Integer; profiles::Bool, outputs::NamedTuple = NEWTON_OUTPUTS, feed::Union{Nothing, FeedInput} = nothing) -> NamedTuple

Write the rows of one plain cycle, simulated from `state0` and timed by `@timed` as
`timed` (its value a `SimulationSteps`) on `report_steps` report steps, into the files of
`outputs`: its performance row (`cycle_performance`) as cycle `cycle`; its profiles if
`profiles`; its timing row; and its css row of `phase`, number `index`, with the cycle
change from `state0` to the restart of its last state. A node `feed` is passed to
`cycle_performance`. Its energy series is not written. Return `(; state_end, change,
series)`, that restart state, the change (1) and the cycle's `energy_step_series`, which
the performance row integrates, for the caller to write if the cycle is the steady one.
"""
function record_cycle(
        run::CO2CaptureAdsorptionModels.Run, process::Mocca.Process, p::Haghpanah2013Parameters, ncells::Integer,
        phase::AbstractString, index::Integer, cycle::Integer, state0::AbstractDict, timed::NamedTuple,
        report_steps::Integer; profiles::Bool, outputs::NamedTuple = NEWTON_OUTPUTS, feed::Union{Nothing, FeedInput} = nothing,
    )
    result = timed.value
    series = energy_step_series(result, process, p, ncells; feed)
    performance = cycle_performance(result, process, p, ncells; feed, series)
    append_output(run, outputs.performance, csv_rows(AbstractVector[[cycle], ([value] for value in performance)...]))
    state_end = Mocca.restart_state(process.model, result.states[end])
    change = Mocca.cycle_change(process.model, state0, state_end)
    ministeps = length(result.timesteps)
    append_output(run, outputs.css, css_row(phase, (; index, cycle, cycle_change = change, ministeps, report_steps)))
    profiles && write_profiles(run, cycle, result, p, ncells; outputs)
    append_output(run, outputs.timing, timing_row(cycle, timed, ministeps, report_steps))
    return (; state_end, change, series)
end

"""
    newton_route(run::CO2CaptureAdsorptionModels.Run, process::Mocca.Process, p::Haghpanah2013Parameters, settings::NamedTuple; solver_options::NamedTuple = NamedTuple(), log::Union{Nothing, NamedTuple} = nothing, outputs::NamedTuple = NEWTON_OUTPUTS, feed::Union{Nothing, FeedInput} = nothing) -> NamedTuple

The Newton route of X1 (plan Sec. 2.7) for `process`, built from `p` with the settings
`settings` (`ncells`, `nonlinear_tolerance` and `css`, as `css_cycle_settings` gives
them), writing into `run`'s directory the files of `outputs` (by default
`performance.csv`, `step_end_profiles.csv`, `css.csv` (`CSS_HEADER`), `timing.csv` and
`bed_end_flows.csv`, and, only if `outputs` has the optional role `energy_series`, the
energy series of the steady cycle, `ENERGY_SERIES_HEADER`: cycle 0 when the steps are not
frozen, else the last fallback cycle, the cycles a reader takes (official-runs tests
RF4 (c), (f), decision 1a); no other cycle's series is written):

1. Cycle 0: `Mocca.cyclic_steady_state` with the `[css]` settings and
   `nonlinear_tolerance`, `progress = false` (no printout; no computation changes). Its
   steady cycle is written as cycle 0, its `history` to `css.csv`, and its timing row
   covers the whole solve. The steps are frozen (`frozen_steps`) when the steady cycle
   has more ministeps than the schedule `Mocca.cycle_schedule(process)` has report steps.
2. Cycles 1 to C (`confirm_cycles`): plain cycles from the steady state
   (`result.state0`) on Newton's own steps, `result.timesteps` with each ministep's force
   object taken from the report step that holds it (`report_step_index`,
   `ministep_forces`), by `simulate_steps`; this tests the steady state.
3. Cycles C + 1 to 2C: plain cycles from the steady state on the scheduled steps
   (`Mocca.simulate`), which measure the effect of the step pattern. Both sets run at
   `confirm_nonlinear_tolerance`.
4. Only if the steps were frozen, question 14 (b): plain cycles from the steady state on
   the scheduled steps at `nonlinear_tolerance`, cycles 2C + 1 onwards, until the cycle
   change is below `tol` (`converged`) or `fallback_max_cycles` have run (`cap`, where
   question 14 (a) applies); only the last one's profiles are written.

Every other cycle's profiles are written. Then `bed_end_flows.csv` (`bed_end_rows`, X1
plan W5) for the last cycle written to `performance.csv`, cycle 2C or, after a fallback,
its last cycle (M26 (a)), and the `steady` row of `css.csv` last.
`solver_options` are passed on to every Mocca call; `main` passes none, so that every
solver option not in the config stays at the package default (X1 plan, default 3), and
EB20 uses it to force cuts. With a convergence `log` (`start_convergence_log`), the
confirmation cycles on Newton's own steps (cycles 1 to C) are recorded by
`residual_hook` and appended to the residual files (window `:estimates`, X1 addendum plan
W2, question 3 (a′)); window `:full` adds the confirmation cycles on the scheduled steps,
the fallback cycles, and `Mocca.cyclic_steady_state` itself as cycle 0: one sink for all
of its internal simulations (hand-over cycles, Newton's cycle map, and its coarse-grid
copies), so cycle 0's ministeps are numbered and timed cumulatively across them and its
summary rows pool both grids. A `process` built at a feed node, `cycle_process(p, feed; …)`,
is passed that `feed`, which every performance and bed-end row then reads (plan Sec. 2.2;
D023). Return `(; result, frozen, fallback)`: Mocca's
`ProcessResult`, whether the steps were frozen, and the fallback's outcome.
"""
function newton_route(
        run::CO2CaptureAdsorptionModels.Run, process::Mocca.Process, p::Haghpanah2013Parameters,
        settings::NamedTuple; solver_options::NamedTuple = NamedTuple(), log::Union{Nothing, NamedTuple} = nothing,
        outputs::NamedTuple = NEWTON_OUTPUTS, feed::Union{Nothing, FeedInput} = nothing,
    )
    (; ncells, nonlinear_tolerance, css) = settings
    # Each call gets its own sink; without a log the options are passed as they are.
    sink = NamedTuple[]
    logged = (record::Bool) -> begin
        empty!(sink)
        (log === nothing || !record) ? solver_options : merge(solver_options, (; post_ministep_hook = residual_hook(sink)))
    end
    full = log !== nothing && log.settings.window == :full
    C = css.confirm_cycles
    forces, dt = Mocca.cycle_schedule(process)
    report_steps = length(dt)
    create_output(run, outputs.performance, csv_header(["cycle"; PERFORMANCE_HEADER]))
    create_output(run, outputs.profiles, csv_header(["cycle"; "step"; PROFILE_HEADER]))
    create_output(run, outputs.css, csv_header(CSS_HEADER))
    create_output(run, outputs.timing, csv_header(TIMING_HEADER))
    create_output(run, outputs.bed_end_flows, csv_header(["cycle"; BED_END_FLOWS_HEADER]))
    haskey(outputs, :energy_series) && create_output(run, outputs.energy_series, csv_header(ENERGY_SERIES_HEADER))

    options = logged(full)
    timed = @timed Mocca.cyclic_steady_state(
        process; css.method, css.tol, css.handover, css.krylov, css.coarse_cells, css.max_cycles, css.warm_start,
        progress = false, nonlinear_tolerance, options...,
    )
    full && append_convergence_log(run, log, 0, sink; iterations = true)
    result = timed.value
    ministeps = length(result.timesteps)
    frozen = frozen_steps(result.timesteps, dt)
    series = energy_step_series(result, process, p, ncells; feed)
    performance = cycle_performance(result, process, p, ncells; feed, series)
    append_output(run, outputs.performance, csv_rows(AbstractVector[[0], ([value] for value in performance)...]))
    frozen || write_energy_series(run, 0, series; outputs)
    history = (css_row("history", (; index, cycle_change)) for (index, cycle_change) in enumerate(result.history))
    append_output(run, outputs.css, join(history))
    write_profiles(run, 0, result, p, ncells; outputs)
    append_output(run, outputs.timing, timing_row(0, timed, ministeps, report_steps))

    # The confirmation on Newton's own steps.
    step_forces = ministep_forces(forces, report_step_index(result.timesteps, dt))
    state = Mocca.restart_state(process.model, result.state0)
    for k in 1:C
        options = logged(true)
        cycle = @timed simulate_steps(
            process, state, result.timesteps, step_forces;
            nonlinear_tolerance = css.confirm_nonlinear_tolerance, solver_options = options,
        )
        state = record_cycle(
            run, process, p, ncells, "confirm_newton_steps", k, k, state, cycle, ministeps; profiles = true, outputs, feed,
        ).state_end
        log === nothing || append_convergence_log(run, log, k, sink; iterations = true)
    end
    # The confirmation on the scheduled steps.
    state = Mocca.restart_state(process.model, result.state0)
    final = nothing
    for k in 1:C
        options = logged(full)
        cycle = @timed Mocca.simulate(
            process; state0 = state, nonlinear_tolerance = css.confirm_nonlinear_tolerance, options...,
        )
        state = record_cycle(
            run, process, p, ncells, "confirm_scheduled", k, C + k, state, cycle, report_steps; profiles = true, outputs, feed,
        ).state_end
        full && append_convergence_log(run, log, C + k, sink; iterations = true)
        final = (; cycle = C + k, steps = cycle.value)
    end
    # Question 14 (b): from the steady state, plain cycles on the scheduled steps.
    fallback = "none"
    if frozen
        fallback = "cap"
        state = Mocca.restart_state(process.model, result.state0)
        for k in 1:css.fallback_max_cycles
            options = logged(full)
            cycle = @timed Mocca.simulate(process; state0 = state, nonlinear_tolerance, options...)
            recorded = record_cycle(
                run, process, p, ncells, "fallback", k, 2C + k, state, cycle, report_steps; profiles = false, outputs, feed,
            )
            full && append_convergence_log(run, log, 2C + k, sink; iterations = true)
            state, final = recorded.state_end, (; cycle = 2C + k, steps = cycle.value)
            series = recorded.series
            if recorded.change < css.tol
                fallback = "converged"
                break
            end
        end
        write_profiles(run, final.cycle, final.steps, p, ncells; outputs)
        write_energy_series(run, final.cycle, series; outputs)
    end
    append_output(run, outputs.bed_end_flows, bed_end_rows(final.cycle, final.steps, process, p; feed))
    steady = (;
        cycle = 0, cycle_change = last(result.history), ministeps, report_steps, result.converged,
        result.iterations, frozen, fallback,
    )
    append_output(run, outputs.css, css_row("steady", steady))
    return (; result, frozen, fallback)
end
