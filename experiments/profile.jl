# Profile of the haghpanah2013 cycle and breakthrough (A2b W10): where the solver's time
# goes, per ministep, and what keeping every ministep's state costs. Each case of the
# config is simulated through `Mocca.simulate` with a `post_ministep_hook` that records
# the timing fields of each ministep report, once with `output_substates = false` (a
# cost-only run that keeps one state per report step) and once as the experiments run it,
# with every ministep's state. Writes no model result: no state and no metric.
#
#     julia --project experiments/profile.jl experiments/configs/profile.toml
const SCRIPT_START = time()
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))
const LOADED = time()

"""
    MINISTEP_HEADER -> Vector{String}

Columns of `ministeps.csv`, one row per ministep report, rejected ministeps included:
the case and the run within it, the ministep's index in the run, its length (s), whether
it was accepted, and the fields of `ministep_row` (iterations, and times in s).
"""
const MINISTEP_HEADER = [
    "case", "run", "ministep", "dt_s", "success", "newton_iterations", "linear_iterations", "secondary_s",
    "equations_s", "linear_system_s", "linear_solve_s", "update_s", "convergence_s",
]

"""
    SUMMARY_HEADER -> Vector{String}

Columns of `summary.csv`, one row per `Mocca.simulate` call: the case, the run within it
and whether every ministep's state was kept (`substates`); wall and compilation time (s)
from `@timed`; `Sys.maxrss()` after the call (bytes, the peak of the process so far); the
accepted ministeps, report steps and states the call returned; and the sums over its
ministep reports of the fields of `ministep_row`.
"""
const SUMMARY_HEADER = [
    "case", "run", "substates", "wall_s", "compile_s", "maxrss_bytes", "ministeps", "report_steps", "states_stored",
    "newton_iterations", "linear_iterations", "secondary_s", "equations_s", "linear_system_s", "linear_solve_s",
    "update_s", "convergence_s",
]

# Fields of `ministep_row` summed into a row of summary.csv, in the order of its columns.
const SUMMED_FIELDS = (
    :newton_iterations, :linear_iterations, :secondary_time, :equations_time, :linear_system_time,
    :linear_solve_time, :update_time, :convergence_time,
)

"""
    ministep_row(report::AbstractDict) -> NamedTuple

The profile of one Jutul ministep report: `success`, whether the ministep was accepted;
`dt`, its length (s); `newton_iterations`, the iterations that solved a linear system,
and `linear_iterations`, the linear solver's iterations; and the times (s) of its
iterations summed, `secondary_time`, `equations_time`, `linear_system_time`,
`linear_solve_time`, `update_time` and `convergence_time`. The fields are counted as
Jutul's own `stats_ministep` counts them (Jutul 0.5.2, src/utils.jl:407-453) from the
per-iteration reports in `report[:steps]` (src/simulator/simulator.jl:402-470): an
iteration that did not solve has no linear-solve or update time.
"""
function ministep_row(report::AbstractDict)
    steps = report[:steps]
    total = (key::Symbol) -> sum(step -> get(step, key, 0.0), steps; init = 0.0)
    return (;
        success = report[:success]::Bool,
        dt = report[:dt],
        newton_iterations = count(step -> step[:solved], steps),
        linear_iterations = sum(step -> get(step, :linear_iterations, 0), steps; init = 0),
        secondary_time = total(:secondary_time),
        equations_time = total(:equations_time),
        linear_system_time = total(:linear_system_time),
        linear_solve_time = total(:linear_solve_time),
        update_time = total(:update_time),
        convergence_time = total(:convergence_time),
    )
end

"""
    profiling_hook(rows::AbstractVector) -> Function

A `post_ministep_hook` for Jutul's simulator config (Jutul 0.5.2,
src/simulator/config.jl:66), passed through `Mocca.simulate`: after each ministep,
accepted or not, it pushes `ministep_row` of the ministep's report onto `rows` and returns
`(done, report)` unchanged (src/simulator/simulator.jl:619-622), so that the simulation
is not altered.

The hook is a `Base.Fix1` of `Base.invokelatest`, whose call method is older than this
script, so that Jutul can call it from code compiled before the script was included (as
when a test includes it at run time); a closure defined here would be too new for that
code to call.
"""
function profiling_hook(rows::AbstractVector)
    record = (done, report, sim, dt, forces, max_iter, cfg) -> begin
        push!(rows, ministep_row(report))
        (done, report)
    end
    return Base.Fix1(Base.invokelatest, record)
end

"""
    profile_case(config::AbstractDict, name::AbstractString, p::Haghpanah2013Parameters) -> Union{Nothing, NamedTuple}

The case `[name]` of the config, `"cycle"` or `"breakthrough"`, or `nothing` if the
config has no such table: `name`; the `process`, built from `ncells` and the
time-stepping settings `max_dt`, `first_dt` (s) and `keep_step_pattern`, and for a
breakthrough its `duration` (s); `calls`, the number of `Mocca.simulate` calls (the
`cycles` of a cycle case, one cycle per call; one for a breakthrough); and the solver's
`nonlinear_tolerance` (1). Every entry is required and no other is allowed.
"""
function profile_case(config::AbstractDict, name::AbstractString, p::Haghpanah2013Parameters)
    haskey(config, name) || return nothing
    table = config_table(config, name)
    length_key = name == "cycle" ? "cycles" : "duration"
    check_known_entries(
        table, ("ncells", length_key, "max_dt", "first_dt", "keep_step_pattern", "nonlinear_tolerance");
        table_name = name,
    )
    ncells = positive_integer(table, "ncells"; table_name = name)
    (; max_dt, first_dt, keep_step_pattern, nonlinear_tolerance) = solver_settings(table; table_name = name)
    if name == "cycle"
        calls = positive_integer(table, "cycles"; table_name = name)
        process = cycle_process(p; ncells, max_dt, first_dt, keep_step_pattern)
    else
        duration = positive_real(table, "duration", "s"; table_name = name)
        calls = 1
        process = breakthrough_process(p; ncells, duration, max_dt, first_dt, keep_step_pattern)
    end
    return (; name, process, calls, nonlinear_tolerance)
end

"""
    profile_cases(config::AbstractDict, p::Haghpanah2013Parameters) -> Vector{NamedTuple}

The cases of the config to profile, in the order cycle, breakthrough (`profile_case`).
At least one of the tables `[cycle]` and `[breakthrough]` is required.
"""
function profile_cases(config::AbstractDict, p::Haghpanah2013Parameters)
    cases = [case for case in (profile_case(config, name, p) for name in ("cycle", "breakthrough")) if case !== nothing]
    isempty(cases) && throw(ArgumentError("the config needs a table [cycle] or [breakthrough], or both; it has neither"))
    return cases
end

"""
    profile_call(process::Mocca.Process, state0::AbstractDict, substates::Bool; nonlinear_tolerance::Real) -> NamedTuple

One `Mocca.simulate` call of `process` from `state0` (one cycle; for a breakthrough, its
whole duration), keeping every ministep's state if `substates` and one per report step
otherwise, with the profiling hook, at the relative convergence criterion
`nonlinear_tolerance` (1). Returns `result`, the `Mocca.ProcessResult`; `wall` and
`compile`, the wall and compilation times of the call from `@timed` (s); `maxrss`,
`Sys.maxrss()` after the call (bytes); and `rows`, `ministep_row` of every ministep
report.
"""
function profile_call(process::Mocca.Process, state0::AbstractDict, substates::Bool; nonlinear_tolerance::Real)
    rows = NamedTuple[]
    timed = @timed Mocca.simulate(
        process; state0, nonlinear_tolerance, output_substates = substates, post_ministep_hook = profiling_hook(rows),
    )
    # Read while the call's states are still held.
    maxrss = Int(Sys.maxrss())
    return (; result = timed.value, wall = timed.time, compile = timed.compile_time, maxrss, rows)
end

"""
    ministep_rows(case::AbstractString, run::Integer, rows::AbstractVector) -> String

The lines of `ministeps.csv` for the ministep reports `rows` of run `run` of `case`.
"""
function ministep_rows(case::AbstractString, run::Integer, rows::AbstractVector)
    n = length(rows)
    field = (name::Symbol) -> [getproperty(row, name) for row in rows]
    return csv_rows(
        AbstractVector[
            fill(case, n), fill(run, n), collect(1:n), field(:dt), field(:success), field(:newton_iterations),
            field(:linear_iterations), field(:secondary_time), field(:equations_time), field(:linear_system_time),
            field(:linear_solve_time), field(:update_time), field(:convergence_time),
        ],
    )
end

"""
    summary_row(case::AbstractString, run::Integer, substates::Bool, call::NamedTuple, report_steps::Integer) -> String

The line of `summary.csv` for run `run` of `case`, the `profile_call` result `call`, of
`report_steps` report steps.
"""
function summary_row(case::AbstractString, run::Integer, substates::Bool, call::NamedTuple, report_steps::Integer)
    (; result, wall, compile, maxrss, rows) = call
    counts = (:newton_iterations, :linear_iterations)
    sums = [sum(row -> getproperty(row, field), rows; init = field in counts ? 0 : 0.0) for field in SUMMED_FIELDS]
    return csv_rows(
        AbstractVector[
            [case], [run], [substates], [wall], [compile], [maxrss],
            [count(row -> row.success, rows)], [report_steps], [length(result.states)], ([value] for value in sums)...,
        ],
    )
end

"""
    main(config_path::AbstractString; call::Function = profile_call) -> String

Profile the cases set by the config at `config_path` (`seed`; `[case]`; `[cycle]` with
`ncells`, `cycles`, and `[breakthrough]` with `ncells`, `duration` (s), each with the
solver settings `max_dt`, `first_dt` (s), `keep_step_pattern`, `nonlinear_tolerance`;
at least one of the two; `[execution]` `julia_threads`, `blas_threads`; `[departures]`)
in a new run directory and return it.

Each case first makes one unrecorded warm-up call from its initial state (one cycle, or
the whole breakthrough) with `output_substates = false` and the profiling hook, so that
the case's compilation is paid before either recorded pass and the difference between
the passes is the cost of keeping states, not of compiling; `compile_s` in `summary.csv`
shows what compilation is left. The case is then simulated twice, call by call: first
with `output_substates = false`, then with every ministep's state kept, as
`experiments/cycle.jl` and `experiments/breakthrough.jl` keep them. The cost-only run
goes first because `Sys.maxrss()` is the peak of the process so far and never decreases,
so only in this order can the second reading show the memory of the kept states; the
warm-up stores no more than the cost-only pass, so it does not raise that reading. For
the same reason, with both cases in one config the breakthrough's readings include the
cycle's peak: maxrss is compared only in configs of one case, one process each (the K5
configs). A cycle case makes `cycles` calls of one cycle each, each after the first from
`Mocca.restart_state` of the last state of the call before; a breakthrough case makes
one call. The runs of a case are numbered across both passes: runs 1 to `cycles` are the
cost-only ones.

After each call, its ministep reports are appended to `ministeps.csv` and its sums to
`summary.csv` (`MINISTEP_HEADER`, `SUMMARY_HEADER`). `load_timing.toml` holds the times
at which the script started, had loaded its packages and had built the processes. The
states are not written.

The config is checked, the thread settings applied (`apply_execution`) and the processes
built before the run directory is made, so an input error leaves no run directory. If a
call fails, the error is rethrown without `finish_run`: the outputs keep the rows of the
calls before it, and the missing `end_time` in `provenance.toml` marks the run incomplete.

Every call, the warm-up included, is `call(process, state0, substates; nonlinear_tolerance)`,
`profile_call` unless a test passes a stand-in with its signature and result.
"""
function main(config_path::AbstractString; call::Function = profile_call)
    config = TOML.parsefile(config_path)
    p, departures = apply_departures(case_parameters(config), config_departures(config))
    cases = profile_cases(config, p)
    apply_execution(config)
    report_steps = Dict(case.name => length(Mocca.cycle_schedule(case.process)[2]) for case in cases)
    built = time()

    # The model is deterministic: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("profile", config_path; departures)
    write_load_timing(run, SCRIPT_START, LOADED, built)
    create_output(run, "ministeps.csv", csv_header(MINISTEP_HEADER))
    create_output(run, "summary.csv", csv_header(SUMMARY_HEADER))
    for case in cases
        # Unrecorded warm-up, so that compilation falls in neither pass and the passes'
        # difference is the cost of keeping states. Cost-only, so that it raises maxrss no
        # higher than the cost-only pass does.
        call(case.process, Mocca.initial_state(case.process), false; case.nonlinear_tolerance)
        for (pass, substates) in enumerate((false, true))
            state0 = Mocca.initial_state(case.process)
            for k in 1:case.calls
                profiled = call(case.process, state0, substates; case.nonlinear_tolerance)
                index = (pass - 1) * case.calls + k
                append_output(run, "ministeps.csv", ministep_rows(case.name, index, profiled.rows))
                append_output(run, "summary.csv", summary_row(case.name, index, substates, profiled, report_steps[case.name]))
                state0 = Mocca.restart_state(case.process.model, profiled.result.states[end])
            end
        end
    end
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/profile.jl <config.toml>")
    main(only(ARGS))
end
