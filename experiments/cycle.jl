# Four-step VSA cycle of the haghpanah2013 case (spec 7.5-7.9, U5; Tables 3 and 4, 8.2,
# 8.5), at the stated inputs or with the departures of the config. Runs `cycles` cycles
# one at a time, each after the first from the final state of the one before
# (Mocca.restart_state), and writes per cycle the performance of Eqs. (60)-(72) with the
# CO2 balance error of D001, and the bed profiles at the end of each step (V6). Each
# cycle's rows are appended as soon as it is simulated (A2b W4).
#
#     julia --project experiments/cycle.jl experiments/configs/cycle.toml
const SCRIPT_START = time()
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))
const LOADED = time()

const CCAM = CO2CaptureAdsorptionModels

"""
    PERFORMANCE_HEADER -> Vector{String}

Column names of `cycle_performance`, after the cycle index.
"""
const PERFORMANCE_HEADER = [
    "n_CO2_press_mol", "n_CO2_ads_mol", "n_CO2_evac_mol", "n_N2_evac_mol", "n_CO2_in_mol", "n_CO2_out_mol",
    "css_error_percent", "purity", "recovery", "E_press_J", "E_ads_J", "E_bd_J", "E_evac_J", "E_T_J_per_kg",
    "E_T_kWh_per_t", "productivity_mol_m3_s", "energy_penalty",
]

"""
    cycle_performance(result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters, ncells::Integer) -> Vector{Float64}

The performance of one simulated cycle `result` of `process`, with `ncells` cells, in
the order of `PERFORMANCE_HEADER`: moles (mol) by Eqs. (62)-(64); the CO2 fed and all
CO2 leaving over the cycle and their balance error (%, D001); purity and recovery
(fractions, Eqs. (60), (61)); the step energies (J, Eqs. (66)-(69)); the specific energy
(J kg⁻¹ and, at output, kWh t⁻¹, Eq. (70)); productivity (mol m⁻³ s⁻¹, Eq. (71)) and the
energy penalty (1, Eq. (72)). Face values follow plan Q2 (D007, D008, D009):
valve steps use the face flow F/c_up and the ramp pressure of Eqs. (57)-(59);
adsorption uses ε A v_feed (v̄ = 1, Eq. (14)) and the inlet face pressure of Eq. (36)
from the first cell's pressure.
"""
function cycle_performance(
        result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters, ncells::Integer,
    )
    c, o, e = p.column, p.operating, p.energy
    w = step_windows(o)
    feed = device_record(result, process, FEED_DEVICE)
    product = device_record(result, process, PRODUCT_DEVICE)
    extract = device_record(result, process, EXTRACT_DEVICE)
    press = restrict(feed, w.press...)
    ads = restrict(feed, w.ads...)
    bd = restrict(product, w.bd...)
    evac = restrict(extract, w.evac...)

    n_press, n_ads, n_evac = component_moles(press), component_moles(ads), component_moles(evac)
    n_CO2_in = component_moles(feed)[1]
    n_CO2_out = component_moles(product)[1] + component_moles(extract)[1]

    # The steps of `ads` (n_ads) are the ones E_ads integrates over: feed.t holds every
    # step's distinct end time, so each step of `ads` is found by its end time.
    k_ads = searchsortedfirst.(Ref(feed.t), ads.t)
    P_1 = [result.states[k][BED][:Pressure][1] for k in k_ads]
    P_ads = inlet_face_pressure.(P_1, o.v_feed, ncells, Ref(c))
    Q_ads = fill(c.ε * CCAM.A(c) * o.v_feed, length(k_ads))

    energies = (
        E_press(face_flow(press), press.P_in, press.Δt, e),
        E_ads(Q_ads, P_ads, ads.Δt, e),
        E_bd(face_flow(bd), bd.P_out, bd.Δt, e),
        E_evac(face_flow(evac), evac.P_out, evac.Δt, e),
    )
    specific = E_T(sum(energies), n_evac[1], e)
    return Float64[
        n_press[1], n_ads[1], n_evac[1], n_evac[2], n_CO2_in, n_CO2_out,
        css_error(n_CO2_in, n_CO2_out),
        CCAM.purity(n_evac), CCAM.recovery(n_evac[1], n_press[1], n_ads[1]),
        energies..., specific, kWh_per_t(specific),
        CCAM.productivity(n_evac[1], c, CCAM.t_cycle(o)), energy_penalty(specific, e),
    ]
end

"""
    step_end_states(result::SimulationSteps, o::OperatingParameters) -> Vector{Pair{String, Any}}

The bed states of `result`, one simulated cycle, at the end of each of its four steps
(Table 4 durations, s), keyed by step name; each is the accepted step whose end time is
closest to the step's end.
"""
function step_end_states(result::SimulationSteps, o::OperatingParameters)
    t = cumsum(result.timesteps)
    return [
        String(step) => result.states[argmin(abs.(t .- window[2]))][BED]
            for (step, window) in pairs(step_windows(o))
    ]
end

"""
    main(config_path::AbstractString) -> String

Run the cycle set by the config at `config_path` (`seed`; `[case]`; `[numerics]`
`ncells`, `cycles`, and the solver settings `max_dt`, `first_dt` in s,
`keep_step_pattern`, `nonlinear_tolerance`; `[outputs]` `profile_every`; `[execution]`
`julia_threads`, `blas_threads`; `[departures]`) in a new run directory and return it.
After each cycle, its row of `performance.csv` and of `timing.csv` (the `@timed` cost of
its `Mocca.simulate` call, A2b W3) are appended, and its rows of `step_end_profiles.csv`
if the cycle number is a multiple of `profile_every` or the last cycle; the CSV files
carry a `cycle` (or `index`) column. `load_timing.toml` holds the times at which the
script started, had loaded its packages and had built the process.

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
    p, departures = apply_departures(case_parameters(config), config_departures(config))
    apply_execution(config)
    process = cycle_process(p; ncells, max_dt, first_dt, keep_step_pattern)
    report_steps = length(Mocca.cycle_schedule(process)[2])
    built = time()

    # The model is deterministic: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("cycle", config_path; departures)
    write_load_timing(run, SCRIPT_START, LOADED, built)
    create_output(run, "performance.csv", csv_header(["cycle"; PERFORMANCE_HEADER]))
    create_output(run, "step_end_profiles.csv", csv_header(["cycle"; "step"; PROFILE_HEADER]))
    create_output(run, "timing.csv", csv_header(TIMING_HEADER))
    state0 = Mocca.initial_state(process)
    for cycle in 1:cycles
        # One cycle at a time, so that only the last cycle's states are held (plan A2b).
        timed = @timed Mocca.simulate(process; state0, nonlinear_tolerance)
        result = timed.value
        performance = cycle_performance(result, process, p, ncells)
        append_output(run, "performance.csv", csv_rows(AbstractVector[[cycle], ([value] for value in performance)...]))
        if cycle % profile_every == 0 || cycle == cycles
            profiles = AbstractVector[Int[], String[], (Float64[] for _ in PROFILE_HEADER)...]
            for (step, bed) in step_end_states(result, p.operating)
                append!(profiles[1], fill(cycle, ncells))
                append!(profiles[2], fill(step, ncells))
                foreach(append!, profiles[3:end], profile_columns(bed))
            end
            append_output(run, "step_end_profiles.csv", csv_rows(profiles))
        end
        append_output(run, "timing.csv", timing_row(cycle, timed, length(result.timesteps), report_steps))
        state0 = Mocca.restart_state(process.model, result.states[end])
    end
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/cycle.jl <config.toml>")
    main(only(ARGS))
end
