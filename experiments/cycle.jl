# Four-step VSA cycle of the haghpanah2013 case (spec 7.5-7.9, U5; Tables 3 and 4, 8.2,
# 8.5), at the stated inputs or with the departures of the config. Runs `cycles` cycles
# one at a time, each after the first from the final state of the one before
# (Mocca.restart_state), and writes per cycle the performance of Eqs. (60)-(72) with the
# CO2 balance error of D001, Mocca's cycle change and the D001 CSS cycle so far (X1 plan
# W3), and the bed profiles at the end of each step (V6) and the bed-end flows of D008
# and D009 (X1 plan W3, W5) every profile_every cycles, of the last cycle and of the D001
# cycle (X1 plan M3, default 15). Each cycle's rows are appended as soon as it is
# simulated (A2b W4).
#
#     julia --project experiments/cycle.jl experiments/configs/cycle.toml
const SCRIPT_START = time()
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))
const LOADED = time()

"""
    CYCLE_CSS_HEADER -> Vector{String}

Columns of `css.csv` (X1 plan W3), one row per cycle: the cycle; `Mocca.cycle_change`
between the start and the end of the cycle (1; empty for cycle 1); and the D001 CSS
cycle of `css_reached` over the `css_error_percent` of the cycles so far (empty while
there is none).
"""
const CYCLE_CSS_HEADER = ["cycle", "cycle_change", "d001_cycle"]

"""
    CYCLE_RESULT_FILES -> Vector{String}

The outputs compared byte for byte with a kept run (`[convergence_log] kept_run`,
`write_identity`): every output that does not record time.
"""
const CYCLE_RESULT_FILES = ["performance.csv", "css.csv", "step_end_profiles.csv", "bed_end_flows.csv"]

"""
    plain_cycles(run::CO2CaptureAdsorptionModels.Run, process::Mocca.Process, p::Haghpanah2013Parameters, state0::AbstractDict; ncells::Integer, cycles::Integer, profile_every::Integer, nonlinear_tolerance::Real) -> Nothing

Run `cycles` cycles of `process`, built from `p` with `ncells` cells, one at a time from
`state0`, each after the first from the restart (`Mocca.restart_state`) of the end of the
one before, at `nonlinear_tolerance` (1), writing into `run`'s directory. After each
cycle, its row of `performance.csv`, of `css.csv` (`CYCLE_CSS_HEADER`: the cycle change
from the cycle's start to the restart of its end, and the D001 CSS cycle so far, X1 plan
W3) and of `timing.csv` (the `@timed` cost of its `Mocca.simulate` call, A2b W3) are
appended, and its rows of `step_end_profiles.csv` and of `bed_end_flows.csv`
(`bed_end_rows`, X1 plan W3, W5) if the cycle number is a multiple of `profile_every`,
the last cycle or the D001 CSS cycle, which is written in the cycle that reaches it (X1
plan, M3, default 15). `main` passes `Mocca.initial_state(process)`.

With a convergence `log` (`start_convergence_log`), each cycle's ministeps are recorded by
`residual_hook`, and those of the last cycle and of the D001 cycle (window `:estimates`)
or of every cycle (`:full`) are appended to the residual files (X1 addendum plan W2,
question 3).
"""
function plain_cycles(
        run::CO2CaptureAdsorptionModels.Run, process::Mocca.Process, p::Haghpanah2013Parameters, state0::AbstractDict;
        ncells::Integer, cycles::Integer, profile_every::Integer, nonlinear_tolerance::Real,
        log::Union{Nothing, NamedTuple} = nothing,
    )
    report_steps = length(Mocca.cycle_schedule(process)[2])
    create_output(run, "performance.csv", csv_header(["cycle"; PERFORMANCE_HEADER]))
    create_output(run, "step_end_profiles.csv", csv_header(["cycle"; "step"; PROFILE_HEADER]))
    create_output(run, "css.csv", csv_header(CYCLE_CSS_HEADER))
    create_output(run, "timing.csv", csv_header(TIMING_HEADER))
    create_output(run, "bed_end_flows.csv", csv_header(["cycle"; BED_END_FLOWS_HEADER]))
    css_column = findfirst(==("css_error_percent"), PERFORMANCE_HEADER)
    errors = Float64[]
    for cycle in 1:cycles
        # One cycle at a time, so that only the last cycle's states are held (plan A2b).
        sink = NamedTuple[]
        hook = log === nothing ? (;) : (; post_ministep_hook = residual_hook(sink))
        timed = @timed Mocca.simulate(process; state0, nonlinear_tolerance, hook...)
        result = timed.value
        performance = cycle_performance(result, process, p, ncells)
        append_output(run, "performance.csv", csv_rows(AbstractVector[[cycle], ([value] for value in performance)...]))
        state_end = Mocca.restart_state(process.model, result.states[end])
        change = cycle == 1 ? "" : Mocca.cycle_change(process.model, state0, state_end)
        push!(errors, performance[css_column])
        d001_cycle = css_reached(errors)
        append_output(run, "css.csv", csv_rows(AbstractVector[[cycle], [change], [something(d001_cycle, "")]]))
        # The D001 cycle is kept as it is reached, for V6 at both cycles of plan Sec. 2.7 (M3).
        if cycle % profile_every == 0 || cycle == cycles || cycle == d001_cycle
            profiles = AbstractVector[Int[], String[], (Float64[] for _ in PROFILE_HEADER)...]
            for (step, bed) in step_end_states(result, p.operating)
                append!(profiles[1], fill(cycle, ncells))
                append!(profiles[2], fill(step, ncells))
                foreach(append!, profiles[3:end], profile_columns(bed))
            end
            append_output(run, "step_end_profiles.csv", csv_rows(profiles))
            append_output(run, "bed_end_flows.csv", bed_end_rows(cycle, result, process, p))
        end
        append_output(run, "timing.csv", timing_row(cycle, timed, length(result.timesteps), report_steps))
        # The window of question 3 (a): the last cycle and the D001 cycle, known once reached.
        if log !== nothing && (log.settings.window == :full || cycle == cycles || cycle == d001_cycle)
            append_convergence_log(run, log, cycle, sink; iterations = true)
        end
        state0 = state_end
    end
    return nothing
end

"""
    main(config_path::AbstractString) -> String

Run the cycle set by the config at `config_path` (`seed`; `[case]`; `[numerics]`
`ncells`, `cycles`, and the solver settings `max_dt`, `first_dt` in s,
`keep_step_pattern`, `nonlinear_tolerance`; `[outputs]` `profile_every`; `[execution]`
`julia_threads`, `blas_threads`; `[departures]`; optionally `[convergence_log]`,
`convergence_log_settings`) from the initial bed in a new run
directory (`plain_cycles`) and return it; the CSV files carry a `cycle` (or `index`)
column. `load_timing.toml` holds the times at which the script started, had loaded its
packages and had built the process.

The config is checked, the thread settings applied (`apply_execution`) and the process
built before the run directory is made, so an input error leaves no run directory. If
the simulation of cycle k fails, the error is rethrown without `finish_run`: the outputs
keep the rows of cycles 1 to k - 1, and the missing `end_time` in `provenance.toml`
marks the run incomplete.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    numerics = config_table(config, "numerics")
    ncells = positive_integer(numerics, "ncells")
    cycles = positive_integer(numerics, "cycles")
    (; max_dt, first_dt, keep_step_pattern, nonlinear_tolerance) = solver_settings(numerics)
    profile_every = positive_integer(config_table(config, "outputs"), "profile_every"; table_name = "outputs")
    log_settings = convergence_log_settings(config)
    kept = kept_run_directory(log_settings)
    p, departures = apply_departures(case_parameters(config), config_departures(config))
    apply_execution(config)
    process = cycle_process(p; ncells, max_dt, first_dt, keep_step_pattern)
    built = time()

    # The model is deterministic: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("cycle", config_path; departures)
    write_load_timing(run, SCRIPT_START, LOADED, built)
    log = log_settings === nothing ? nothing : start_convergence_log(run, log_settings, "cycle")
    plain_cycles(run, process, p, Mocca.initial_state(process); ncells, cycles, profile_every, nonlinear_tolerance, log)
    log === nothing || finish_convergence_log(run, log)
    write_identity(run, kept, CYCLE_RESULT_FILES)
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/cycle.jl <config.toml>")
    main(only(ARGS))
end
