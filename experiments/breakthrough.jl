# Dynamic column breakthrough of the haghpanah2013 case (spec 7.1, U3; Table 3, 8.2):
# CO2/N2 feed into a bed of pure N2, adiabatic, at the stated inputs or with the
# departures of the config. Writes the column-exit history (V2-V4, V9) and the final bed
# profiles. The run goes in chunks of the schedule (A2b W5), each from the restart state
# of the one before, and appends the exit history and its timing after each chunk.
#
#     julia --project experiments/breakthrough.jl experiments/configs/breakthrough.toml
const SCRIPT_START = time()
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))
const LOADED = time()

"""
    EXIT_HEADER -> Vector{String}

Column names of `exit.csv`, the columns of `exit_columns`.
"""
const EXIT_HEADER = ["t_s", "y_CO2", "y_N2", "T_K", "P_Pa", "F_mol_s", "v_over_v0"]

"""
    exit_columns(result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters; t_start::Real = 0.0) -> Vector{Vector{Float64}}

The column-exit history of a breakthrough `result` of `process`, one entry per accepted
step: end time t (s), `t_start` (s) plus the end times of `device_record`, the cumulative
sum (`cumsum`) of the steps of `result`; `t_start` is the end time of the chunk before
for a chunk of a run (A2b W5) and 0 for the first, so that a run of one chunk writes
exactly the end times of `device_record`, as before A2b; y_CO2, y_N2 (1), T (K) and
P (Pa) of the last cell, the exit values of SI Table 2 (y_N+0.5 = y_N, T_N+0.5 = T_N);
the molar flow F through the product device (mol s⁻¹); and v/v_0 = F/(ε A c_N)/v_0 (1),
with c_N Mocca's molar concentration of the last cell (plan Q2).
"""
function exit_columns(result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters; t_start::Real = 0.0)
    rec = device_record(result, process, PRODUCT_DEVICE)
    # rec.t is cumsum(result.timesteps), a pairwise sum for Float64; a left-to-right
    # accumulate from t_start would round differently even for one chunk. 0.0 + t == t,
    # so one chunk writes rec.t unchanged; later chunks add the end time before them.
    t = t_start .+ rec.t
    thermodynamics = process.flowsheet.gas.thermodynamics
    beds = [state[BED] for state in result.states]
    y_CO2 = [bed[:y][1, end] for bed in beds]
    y_N2 = [bed[:y][2, end] for bed in beds]
    T_N = [bed[:Temperature][end] for bed in beds]
    P_N = [bed[:Pressure][end] for bed in beds]
    c_N = Mocca.molar_concentration.(Ref(thermodynamics), P_N, T_N)
    v_ratio = exit_velocity_ratio.(rec.F, c_N, Ref(p.column), p.operating.v_feed)
    return Vector{Float64}[t, y_CO2, y_N2, T_N, P_N, rec.F, v_ratio]
end

"""
    IncompleteChunk(message::AbstractString)

The exception `simulate_chunks` throws when a chunk stops short of its report steps;
`message` names the chunk and both sums of step lengths in s. Defined here, so that no
Mocca type is constructed outside Mocca (A2b plan, decision (b) of 2026-12-02).
"""
struct IncompleteChunk <: Exception
    message::String
end

Base.showerror(io::IO, e::IncompleteChunk) = print(io, "IncompleteChunk: ", e.message)

"""
    BREAKTHROUGH_RESULT_FILES -> Vector{String}

The outputs compared byte for byte with a kept run (`[convergence_log] kept_run`,
`write_identity`): every output that does not record time.
"""
const BREAKTHROUGH_RESULT_FILES = ["exit.csv", "final_profiles.csv"]

"""
    simulate_chunks(process::Mocca.Process, chunk_duration::Real, on_chunk::Function; nonlinear_tolerance::Real, simulate::Function = Mocca.simulate_process) -> Int

Simulate `process` over its schedule `Mocca.cycle_schedule(process)` in chunks cut by
`chunk_ranges` (experiments/common/haghpanah2013.jl) at `chunk_duration` (s) (A2b W5),
and return the number of chunks. Each chunk is one call `simulate(state0, model, dt,
parameters, forces; output_substates = true, info_level = -1, nonlinear_tolerance)`, the
settings `Mocca.simulate` uses
(Mocca 27b7e6d, src/interface/process.jl:282-286, src/operation/simulator.jl:97-99),
from `Mocca.initial_state(process)` for the first chunk and from `Mocca.restart_state`
of the last state of the chunk before for the others; `nonlinear_tolerance` is Mocca's
relative convergence criterion (1). Each chunk is timed with `@timed`.

A chunk is complete if the simulator returned steps whose lengths sum to those of its
report steps, the check of `Mocca.simulate` (src/operation/simulator.jl:100). An
incomplete chunk throws `IncompleteChunk`, naming both sums in s, before
`on_chunk` sees it, so no chunk follows a failed one. After each complete chunk,
`on_chunk(chunk)` is called with a NamedTuple of `index`, `report_steps` (its report-step
lengths, s), `states` and `timesteps` (the simulator's states and step lengths, s, of the
chunk only) and `timed` (the `@timed` result of the call). Only the current chunk's
states are held. With a `sink`, it is emptied before each chunk and receives the chunk's
ministeps through `residual_hook` (X1 addendum plan W2), for `on_chunk` to read.
"""
function simulate_chunks(
        process::Mocca.Process, chunk_duration::Real, on_chunk::Function;
        nonlinear_tolerance::Real, simulate::Function = Mocca.simulate_process,
        sink::Union{Nothing, AbstractVector} = nothing,
    )
    forces, dt = Mocca.cycle_schedule(process)
    ranges = chunk_ranges(dt, chunk_duration)
    state0 = Mocca.initial_state(process)
    for (index, range) in enumerate(ranges)
        report_steps = dt[range]
        sink === nothing || empty!(sink)
        hook = sink === nothing ? (;) : (; post_ministep_hook = residual_hook(sink))
        timed = @timed simulate(
            state0, process.model, report_steps, process.parameters, forces[range];
            output_substates = true, info_level = -1, nonlinear_tolerance, hook...,
        )
        states, timesteps = timed.value
        (!isempty(timesteps) && isapprox(sum(timesteps), sum(report_steps))) || throw(
            IncompleteChunk(
                "chunk $index of $(length(ranges)) stopped at $(sum(timesteps)) s of its $(sum(report_steps)) s",
            ),
        )
        on_chunk((; index, report_steps, states, timesteps, timed))
        state0 = Mocca.restart_state(process.model, states[end])
    end
    return length(ranges)
end

"""
    main(config_path::AbstractString) -> String

Run the breakthrough set by the config at `config_path` (`seed`; `[case]`; `[numerics]`
`ncells`, `duration` and `chunk_duration` in s, and the solver settings `max_dt`,
`first_dt` in s, `keep_step_pattern`, `nonlinear_tolerance`; `[execution]`
`julia_threads`, `blas_threads`; `[departures]`; optionally `[convergence_log]`,
`convergence_log_settings`) in a new run directory and return it.
The run goes in chunks of `chunk_duration` (`simulate_chunks`; `chunk_duration =
duration` gives one chunk). After each chunk its rows of `exit.csv` and of `timing.csv`
are appended; at the end `final_profiles.csv` is written. `load_timing.toml` holds the
times at which the script started, had loaded its packages and had built the process.

The config is checked, the thread settings applied (`apply_execution`) and the process
built before the run directory is made, so an input error leaves no run directory. If a
chunk fails, the error is rethrown: the run directory keeps the rows of the chunks before
it and no `end_time` in its provenance, which marks the run incomplete.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    numerics = config_table(config, "numerics")
    ncells = positive_integer(numerics, "ncells")
    duration = positive_real(numerics, "duration", "s")
    chunk_duration = positive_real(numerics, "chunk_duration", "s")
    (; max_dt, first_dt, keep_step_pattern, nonlinear_tolerance) = solver_settings(numerics)
    log_settings = convergence_log_settings(config)
    kept = kept_run_directory(log_settings)
    p, departures = apply_departures(case_parameters(config), config_departures(config))
    apply_execution(config)
    process = breakthrough_process(p; ncells, duration, max_dt, first_dt, keep_step_pattern)
    built = time()

    # The model is deterministic: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("breakthrough", config_path; departures)
    write_load_timing(run, SCRIPT_START, LOADED, built)
    create_output(run, "exit.csv", csv_header(EXIT_HEADER))
    create_output(run, "timing.csv", csv_header(TIMING_HEADER))
    # The exit times continue from one chunk to the next, as cumulative sums of the steps.
    t_end = Ref(0.0)
    final_bed = Ref{Any}(nothing)
    log = log_settings === nothing ? nothing : start_convergence_log(run, log_settings, "chunk")
    sink = log === nothing ? nothing : NamedTuple[]
    function append_chunk(chunk::NamedTuple)
        result = SimulatedSteps(chunk.states, chunk.timesteps)
        columns = exit_columns(result, process, p; t_start = t_end[])
        append_output(run, "exit.csv", csv_rows(columns))
        ministeps, report_steps = length(chunk.timesteps), length(chunk.report_steps)
        append_output(run, "timing.csv", timing_row(chunk.index, chunk.timed, ministeps, report_steps))
        t_end[] = last(first(columns))
        final_bed[] = chunk.states[end][BED]
        # Every chunk; per iteration only for window "full" or a rejected ministep (question 4).
        log === nothing || append_convergence_log(run, log, chunk.index, sink; iterations = log.settings.window == :full)
        return nothing
    end
    simulate_chunks(process, chunk_duration, append_chunk; nonlinear_tolerance, sink)
    write_output(run, "final_profiles.csv", csv_text(PROFILE_HEADER, profile_columns(final_bed[])))
    log === nothing || finish_convergence_log(run, log)
    write_identity(run, kept, BREAKTHROUGH_RESULT_FILES)
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/breakthrough.jl <config.toml>")
    main(only(ARGS))
end
