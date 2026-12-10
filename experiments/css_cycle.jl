# Newton route to the cyclic steady state of the haghpanah2013 cycle (X1 plan W2, Sec.
# 2.7; decision 2; D010): `Mocca.cyclic_steady_state` with the `[css]` settings of the
# config, then `confirm_cycles` plain cycles from its steady state on Newton's own steps
# and as many on the scheduled steps, and, if Newton's steps were frozen off the
# schedule, the plain cycles of question 14 (b) on the scheduled steps. Writes the same
# performance and profile rows as experiments/cycle.jl, css.csv, and the bed-end flows of
# the last cycle of performance.csv (X1 plan M26 (a), W5). Each cycle's rows are
# appended as soon as it is simulated (A2b W4).
#
#     julia --project experiments/css_cycle.jl experiments/configs/css_cycle.toml
const SCRIPT_START = time()
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))
const LOADED = time()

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
    CSS_RESULT_FILES -> Vector{String}

The outputs compared byte for byte with a kept run (`[convergence_log] kept_run`,
`write_identity`): every output that does not record time.
"""
const CSS_RESULT_FILES = ["performance.csv", "css.csv", "step_end_profiles.csv", "bed_end_flows.csv"]

# The entries of [numerics] and [css] (X1 plan W2); any other is refused.
const NUMERICS_ENTRIES = ("ncells", "max_dt", "first_dt", "keep_step_pattern", "nonlinear_tolerance")
const CSS_ENTRIES = (
    "method", "tol", "handover", "krylov", "coarse_cells", "max_cycles", "warm_start", "confirm_cycles",
    "confirm_nonlinear_tolerance", "fallback_max_cycles",
)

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
            "[css] handover must be a number of plain cycles (an integer ≥ 0) or a cycle change in (0, 1) (1), " *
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
    css_cycle_settings(config::AbstractDict) -> NamedTuple

The checked settings of a css_cycle config, without simulating anything: from
`[numerics]`, `ncells` and the solver settings `max_dt`, `first_dt` (s),
`keep_step_pattern` and `nonlinear_tolerance` (1, passed to `Mocca.cyclic_steady_state`,
which hands it to the plain hand-over cycles and Newton's cycle map, and to the fallback
cycles); and `css`, from `[css]`: `method` (`css_method`), `tol` (1, the cycle change
Newton's method stops below, and the fallback's target), `handover` (`css_handover`),
`krylov` (`css_krylov`), `coarse_cells` (`css_coarse_cells`), `max_cycles` (bounds only
Mocca's Anderson stages), `warm_start`, `confirm_cycles` (cycles per set of
confirmation cycles), `confirm_nonlinear_tolerance` (1, of both sets) and
`fallback_max_cycles` (the cap of question 14 (b)). Every entry is required, and an
entry of `[numerics]` or `[css]` not listed here is refused.
"""
function css_cycle_settings(config::AbstractDict)
    numerics = config_table(config, "numerics")
    check_known_entries(numerics, NUMERICS_ENTRIES; table_name = "numerics")
    css = config_table(config, "css")
    check_known_entries(css, CSS_ENTRIES; table_name = "css")
    return (;
        ncells = positive_integer(numerics, "ncells"),
        solver_settings(numerics)...,
        css = (;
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
        ),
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
    write_profiles(run::CO2CaptureAdsorptionModels.Run, cycle::Integer, result::SimulationSteps, p::Haghpanah2013Parameters, ncells::Integer) -> Nothing

Append the bed profiles of one simulated cycle `result`, with `ncells` cells, at the end
of each of its steps (`step_end_states`) to `step_end_profiles.csv`, as cycle `cycle`.
"""
function write_profiles(
        run::CO2CaptureAdsorptionModels.Run, cycle::Integer, result::SimulationSteps, p::Haghpanah2013Parameters,
        ncells::Integer,
    )
    profiles = AbstractVector[Int[], String[], (Float64[] for _ in PROFILE_HEADER)...]
    for (step, bed) in step_end_states(result, p.operating)
        append!(profiles[1], fill(cycle, ncells))
        append!(profiles[2], fill(step, ncells))
        foreach(append!, profiles[3:end], profile_columns(bed))
    end
    append_output(run, "step_end_profiles.csv", csv_rows(profiles))
    return nothing
end

"""
    record_cycle(run::CO2CaptureAdsorptionModels.Run, process::Mocca.Process, p::Haghpanah2013Parameters, ncells::Integer, phase::AbstractString, index::Integer, cycle::Integer, state0::AbstractDict, timed::NamedTuple, report_steps::Integer; profiles::Bool) -> NamedTuple

Write the rows of one plain cycle, simulated from `state0` and timed by `@timed` as
`timed` (its value a `SimulationSteps`) on `report_steps` report steps: its row of
`performance.csv` (`cycle_performance`) as cycle `cycle`; its profiles if `profiles`;
its `timing.csv` row; and its `css.csv` row of `phase`, number `index`, with the cycle
change from `state0` to the restart of its last state. Return `(; state_end, change)`,
that restart state and the change (1).
"""
function record_cycle(
        run::CO2CaptureAdsorptionModels.Run, process::Mocca.Process, p::Haghpanah2013Parameters, ncells::Integer,
        phase::AbstractString, index::Integer, cycle::Integer, state0::AbstractDict, timed::NamedTuple,
        report_steps::Integer; profiles::Bool,
    )
    result = timed.value
    performance = cycle_performance(result, process, p, ncells)
    append_output(run, "performance.csv", csv_rows(AbstractVector[[cycle], ([value] for value in performance)...]))
    state_end = Mocca.restart_state(process.model, result.states[end])
    change = Mocca.cycle_change(process.model, state0, state_end)
    ministeps = length(result.timesteps)
    append_output(run, "css.csv", css_row(phase, (; index, cycle, cycle_change = change, ministeps, report_steps)))
    profiles && write_profiles(run, cycle, result, p, ncells)
    append_output(run, "timing.csv", timing_row(cycle, timed, ministeps, report_steps))
    return (; state_end, change)
end

"""
    newton_route(run::CO2CaptureAdsorptionModels.Run, process::Mocca.Process, p::Haghpanah2013Parameters, settings::NamedTuple; solver_options::NamedTuple = NamedTuple()) -> NamedTuple

The Newton route of X1 (plan Sec. 2.7) for `process`, built from `p` with the
`css_cycle_settings` `settings`, writing into `run`'s directory `performance.csv`,
`step_end_profiles.csv`, `css.csv` (`CSS_HEADER`), `timing.csv` and `bed_end_flows.csv`:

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
summary rows pool both grids. Return `(; result, frozen, fallback)`: Mocca's
`ProcessResult`, whether the steps were frozen, and the fallback's outcome.
"""
function newton_route(
        run::CO2CaptureAdsorptionModels.Run, process::Mocca.Process, p::Haghpanah2013Parameters,
        settings::NamedTuple; solver_options::NamedTuple = NamedTuple(), log::Union{Nothing, NamedTuple} = nothing,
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
    create_output(run, "performance.csv", csv_header(["cycle"; PERFORMANCE_HEADER]))
    create_output(run, "step_end_profiles.csv", csv_header(["cycle"; "step"; PROFILE_HEADER]))
    create_output(run, "css.csv", csv_header(CSS_HEADER))
    create_output(run, "timing.csv", csv_header(TIMING_HEADER))
    create_output(run, "bed_end_flows.csv", csv_header(["cycle"; BED_END_FLOWS_HEADER]))

    options = logged(full)
    timed = @timed Mocca.cyclic_steady_state(
        process; css.method, css.tol, css.handover, css.krylov, css.coarse_cells, css.max_cycles, css.warm_start,
        progress = false, nonlinear_tolerance, options...,
    )
    full && append_convergence_log(run, log, 0, sink; iterations = true)
    result = timed.value
    ministeps = length(result.timesteps)
    frozen = frozen_steps(result.timesteps, dt)
    performance = cycle_performance(result, process, p, ncells)
    append_output(run, "performance.csv", csv_rows(AbstractVector[[0], ([value] for value in performance)...]))
    history = (css_row("history", (; index, cycle_change)) for (index, cycle_change) in enumerate(result.history))
    append_output(run, "css.csv", join(history))
    write_profiles(run, 0, result, p, ncells)
    append_output(run, "timing.csv", timing_row(0, timed, ministeps, report_steps))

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
            run, process, p, ncells, "confirm_newton_steps", k, k, state, cycle, ministeps; profiles = true,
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
            run, process, p, ncells, "confirm_scheduled", k, C + k, state, cycle, report_steps; profiles = true,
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
                run, process, p, ncells, "fallback", k, 2C + k, state, cycle, report_steps; profiles = false,
            )
            full && append_convergence_log(run, log, 2C + k, sink; iterations = true)
            state, final = recorded.state_end, (; cycle = 2C + k, steps = cycle.value)
            if recorded.change < css.tol
                fallback = "converged"
                break
            end
        end
        write_profiles(run, final.cycle, final.steps, p, ncells)
    end
    append_output(run, "bed_end_flows.csv", bed_end_rows(final.cycle, final.steps, process, p))
    steady = (;
        cycle = 0, cycle_change = last(result.history), ministeps, report_steps, result.converged,
        result.iterations, frozen, fallback,
    )
    append_output(run, "css.csv", css_row("steady", steady))
    return (; result, frozen, fallback)
end

"""
    main(config_path::AbstractString) -> String

Run the Newton route (`newton_route`) of the cycle set by the config at `config_path`
(`seed`; `[case]`; `[numerics]` and `[css]`, checked by `css_cycle_settings`;
`[execution]` `julia_threads`, `blas_threads`; `[departures]`; optionally
`[convergence_log]`, `convergence_log_settings`) in a new run directory and return it.
`load_timing.toml` holds the times at which the script started, had loaded
its packages and had built the process.

The config is checked, the thread settings applied (`apply_execution`) and the process
built before the run directory is made, so an input error leaves no run directory. If a
simulation fails, the error is rethrown without `finish_run`: the outputs keep the rows
written so far, and the missing `end_time` in `provenance.toml` marks the run
incomplete.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    settings = css_cycle_settings(config)
    log_settings = convergence_log_settings(config)
    kept = kept_run_directory(log_settings)
    (; ncells, max_dt, first_dt, keep_step_pattern) = settings
    p, departures = apply_departures(case_parameters(config), config_departures(config))
    apply_execution(config)
    process = cycle_process(p; ncells, max_dt, first_dt, keep_step_pattern)
    built = time()

    # The model is deterministic: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("css_cycle", config_path; departures)
    write_load_timing(run, SCRIPT_START, LOADED, built)
    log = log_settings === nothing ? nothing : start_convergence_log(run, log_settings, "cycle")
    newton_route(run, process, p, settings; log)
    log === nothing || finish_convergence_log(run, log)
    write_identity(run, kept, CSS_RESULT_FILES)
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/css_cycle.jl <config.toml>")
    main(only(ARGS))
end
