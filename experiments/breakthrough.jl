# Dynamic column breakthrough of the haghpanah2013 case (spec 7.1, U3; Table 3, 8.2):
# CO2/N2 feed into a bed of pure N2, adiabatic, at the stated inputs or with the
# departures of the config. Writes the column-exit history (V2-V4, V9) and the final bed
# profiles.
#
#     julia --project experiments/breakthrough.jl experiments/configs/breakthrough.toml
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))

"""
    exit_columns(result::Mocca.ProcessResult, process::Mocca.Process, p::Haghpanah2013Parameters) -> Vector{Vector{Float64}}

The column-exit history of a breakthrough `result` of `process`, one entry per accepted
step: end time t (s); y_CO2, y_N2 (1), T (K) and P (Pa) of the last cell, the exit
values of SI Table 2 (y_N+0.5 = y_N, T_N+0.5 = T_N); the molar flow F through the
product device (mol s⁻¹); and v/v_0 = F/(ε A c_N)/v_0 (1), with c_N Mocca's molar
concentration of the last cell (plan Q2).
"""
function exit_columns(result::Mocca.ProcessResult, process::Mocca.Process, p::Haghpanah2013Parameters)
    rec = device_record(result, process, PRODUCT_DEVICE)
    thermodynamics = process.flowsheet.gas.thermodynamics
    beds = [state[BED] for state in result.states]
    y_CO2 = [bed[:y][1, end] for bed in beds]
    y_N2 = [bed[:y][2, end] for bed in beds]
    T_N = [bed[:Temperature][end] for bed in beds]
    P_N = [bed[:Pressure][end] for bed in beds]
    c_N = Mocca.molar_concentration.(Ref(thermodynamics), P_N, T_N)
    v_ratio = exit_velocity_ratio.(rec.F, c_N, Ref(p.column), p.operating.v_feed)
    return Vector{Float64}[rec.t, y_CO2, y_N2, T_N, P_N, rec.F, v_ratio]
end

"""
    main(config_path::AbstractString) -> String

Run the breakthrough set by the config at `config_path` (`seed`; `[case]`; `[numerics]`
`ncells`, `duration` in s, and the solver settings `max_dt`, `first_dt` in s,
`keep_step_pattern`, `nonlinear_tolerance`; `[departures]`) in a new run directory, write
`exit.csv` and `final_profiles.csv` there, and return the run directory. The process is
built before the run directory is made, so an input error leaves no run directory. If
the simulation fails, the error is rethrown and the run directory keeps no outputs and
no `end_time` in its provenance, which marks the run incomplete.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    check_case(config)
    numerics = config_table(config, "numerics")
    ncells = positive_integer(numerics, "ncells")
    duration = positive_real(numerics, "duration", "s")
    (; max_dt, first_dt, keep_step_pattern, nonlinear_tolerance) = solver_settings(numerics)
    p, departures = apply_departures(haghpanah2013_parameters(), config_departures(config))
    process = breakthrough_process(p; ncells, duration, max_dt, first_dt, keep_step_pattern)

    # The model is deterministic: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("breakthrough", config_path; departures)
    result = Mocca.simulate(process; nonlinear_tolerance)
    write_output(run, "exit.csv", csv_text(["t_s", "y_CO2", "y_N2", "T_K", "P_Pa", "F_mol_s", "v_over_v0"], exit_columns(result, process, p)))
    write_output(run, "final_profiles.csv", csv_text(PROFILE_HEADER, profile_columns(result.states[end][BED])))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/breakthrough.jl <config.toml>")
    main(only(ARGS))
end
