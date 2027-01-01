# Config reading, CSV writing and the per-cycle performance and step-end states shared by
# the haghpanah2013 experiment scripts. Included by experiments/breakthrough.jl, cycle.jl,
# profile.jl, css_cost_probe.jl and throughput_report.jl; `cycle_performance`,
# `step_end_states` and `PERFORMANCE_HEADER` are here, not in cycle.jl, so that scripts
# that cannot include cycle.jl (it defines `main`) write the same performance and profile
# rows (X1 plan W2); run directories and provenance come from the package (start_run,
# finish_run, write_output), not from here. The checks of single config entries and
# `config_departures` are in config_checks.jl, which the launcher shares, and
# `apply_execution` is in execution.jl, which includes config_checks.jl and is shared with
# experiments/x2d_productivity_basis.jl and experiments/x2b_exit_velocity.jl.
using CO2CaptureAdsorptionModels
import Mocca
using TOML: TOML

const CCAM = CO2CaptureAdsorptionModels

# Base.include: the scripts are included into a bare Module() by the tests, which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "execution.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "convergence_log.jl"))

"""
    case_parameters(config::AbstractDict) -> Haghpanah2013Parameters

The stated inputs the config's `[case]` table selects, before any departures. `[case]`
names the spec `haghpanah2013` and a `parameter_set`: `"base"` for the base case
(`haghpanah2013_parameters()`: spec 8.1–8.5, M4, M6), or `"table6"` with `P_L`, the
evacuation pressure in Pa, for that Table 6 minimum-energy point (spec 8.6, A4) with the
base case elsewhere. `P_L` is refused with `"base"`, and any other key is refused, so a
misspelled entry cannot leave the base case in place unnoticed.
"""
function case_parameters(config::AbstractDict)
    case = config_table(config, "case")
    known = ("spec", "parameter_set", "P_L")
    unknown = sort!([key for key in keys(case) if !(key in known)])
    isempty(unknown) ||
        throw(ArgumentError("[case] has unknown entries $(join(unknown, ", ")); the entries are $(join(known, ", "))"))
    get(case, "spec", nothing) == "haghpanah2013" ||
        throw(ArgumentError("[case] spec must be \"haghpanah2013\", got $(repr(get(case, "spec", nothing)))"))
    parameter_set = get(case, "parameter_set", nothing)
    if parameter_set == "base"
        haskey(case, "P_L") &&
            throw(ArgumentError("[case] P_L selects a Table 6 row and needs parameter_set = \"table6\", got parameter_set = \"base\""))
        return haghpanah2013_parameters()
    elseif parameter_set == "table6"
        P_L = get(case, "P_L", nothing)
        (P_L isa Real && !(P_L isa Bool)) ||
            throw(ArgumentError("[case] parameter_set = \"table6\" needs P_L, the evacuation pressure in Pa, got $(repr(P_L))"))
        return haghpanah2013_parameters(table6_operating(P_L))
    end
    throw(ArgumentError("[case] parameter_set must be \"base\" or \"table6\", got $(repr(parameter_set))"))
end

"""
    time_stepping(numerics::AbstractDict; table_name::AbstractString = "numerics") -> NamedTuple

The time-stepping settings of a config table `numerics`, named `table_name` in errors,
each required: `max_dt` and `first_dt` (s) and `keep_step_pattern` (`true` or `false`),
for `Mocca.TimeStepping`.
"""
function time_stepping(numerics::AbstractDict; table_name::AbstractString = "numerics")
    return (;
        max_dt = positive_real(numerics, "max_dt", "s"; table_name),
        first_dt = positive_real(numerics, "first_dt", "s"; table_name),
        keep_step_pattern = boolean_entry(numerics, "keep_step_pattern"; table_name),
    )
end

"""
    solver_settings(numerics::AbstractDict; table_name::AbstractString = "numerics") -> NamedTuple

The solver settings of the config's `[numerics]` table (or of the table `table_name`),
each required: `max_dt` and `first_dt` (s), `keep_step_pattern` (`true` or `false`), for
`Mocca.TimeStepping` (`time_stepping`), and `nonlinear_tolerance` (1, Mocca's relative
convergence criterion), for `Mocca.simulate`.
"""
function solver_settings(numerics::AbstractDict; table_name::AbstractString = "numerics")
    return (;
        time_stepping(numerics; table_name)...,
        nonlinear_tolerance = positive_real(numerics, "nonlinear_tolerance", "1"; table_name),
    )
end

"""
    csv_rows(columns::AbstractVector{<:AbstractVector}) -> String

Comma-separated text with one line per row of the equally long `columns`, each ending in
a newline. Numbers are written in full precision.
"""
function csv_rows(columns::AbstractVector{<:AbstractVector})
    n = isempty(columns) ? 0 : length(first(columns))
    all(column -> length(column) == n, columns) || throw(ArgumentError("columns must have equal lengths"))
    io = IOBuffer()
    for k in 1:n
        println(io, join((string(column[k]) for column in columns), ','))
    end
    return String(take!(io))
end

"""
    csv_header(header::AbstractVector{<:AbstractString}) -> String

The header line of a comma-separated file with the column names `header`, ending in a
newline.
"""
csv_header(header::AbstractVector{<:AbstractString}) = join(header, ',') * "\n"

"""
    csv_text(header::AbstractVector{<:AbstractString}, columns::AbstractVector{<:AbstractVector}) -> String

Comma-separated text with the `header` line and one line per row of the equally long
`columns`. Numbers are written in full precision.
"""
function csv_text(header::AbstractVector{<:AbstractString}, columns::AbstractVector{<:AbstractVector})
    length(header) == length(columns) ||
        throw(ArgumentError("$(length(header)) column names for $(length(columns)) columns"))
    return csv_header(header) * csv_rows(columns)
end

"""
    csv_columns(path::AbstractString) -> Dict{String, Vector{String}}

The columns of a comma-separated file with a header line, by name, as text; a last line
without a newline (an interrupted append) is left out, and `incomplete_outputs` of
experiments/throughput_report.jl names the file.
"""
function csv_columns(path::AbstractString)
    lines = read_output(path).lines
    isempty(lines) && throw(ArgumentError("$(repr(path)) has no header line"))
    header = split(first(lines), ',')
    rows = [split(line, ',') for line in lines[2:end]]
    return Dict(String(name) => [String(row[k]) for row in rows] for (k, name) in enumerate(header))
end

"""
    chunk_ranges(dt::AbstractVector{<:Real}, chunk_duration::Real) -> Vector{UnitRange{Int}}

The report steps `dt` (s) of a schedule cut into chunks (A2b W5): each chunk ends at the
first report-step end at or after a multiple of `chunk_duration` (s), the last at the end
of the schedule. A multiple whose first end is the end of the chunk before adds no chunk.
"""
function chunk_ranges(dt::AbstractVector{<:Real}, chunk_duration::Real)
    isempty(dt) && throw(ArgumentError("the schedule has no report steps"))
    (isfinite(chunk_duration) && chunk_duration > 0) ||
        throw(ArgumentError("chunk_duration must be a positive number of s, got $(repr(chunk_duration))"))
    t = cumsum(dt)
    ends = Int[]
    m = 1
    while m * chunk_duration < t[end]
        k = findfirst(>=(m * chunk_duration), t)
        (isempty(ends) || k > ends[end]) && push!(ends, k)
        m += 1
    end
    (isempty(ends) || ends[end] < length(t)) && push!(ends, length(t))
    return [(j == 1 ? 1 : ends[j - 1] + 1):ends[j] for j in eachindex(ends)]
end

"""
    require_step_list(name::Symbol, steps::AbstractVector{<:Real}) -> Nothing

Nothing, or an `ArgumentError` naming `name` if the step lengths `steps` (s) are empty or
not all positive and finite.
"""
function require_step_list(name::Symbol, steps::AbstractVector{<:Real})
    isempty(steps) && throw(ArgumentError("$name must not be empty"))
    for k in eachindex(steps)
        (isfinite(steps[k]) && steps[k] > 0) ||
            throw(ArgumentError("$name must be positive and finite, got $(steps[k]) s at index $k"))
    end
    return nothing
end

"""
    report_step_index(ministeps::AbstractVector{<:Real}, report_steps::AbstractVector{<:Real}) -> Vector{Int}

For each of the `ministeps` (s) of a cycle, the index of the scheduled report step of
`report_steps` (s) that holds it, from cumulative end times: the first report step that
ends at or after the ministep's end, within `CYCLE_WINDOW_TOLERANCE`. A Newton cycle on
a frozen step pattern (Mocca 27b7e6d, src/operation/gradients.jl:467-487) runs on
ministeps that split report steps; this maps each back to the report step whose forces it
takes. Throws unless both lists are non-empty and positive, sum to the same time within
the tolerance (naming both sums in s), and each ministep starts within the report step it
ends in (naming the ministep).
"""
function report_step_index(ministeps::AbstractVector{<:Real}, report_steps::AbstractVector{<:Real})
    require_step_list(:ministeps, ministeps)
    require_step_list(:report_steps, report_steps)
    ministep_ends, report_ends = cumsum(ministeps), cumsum(report_steps)
    abs(ministep_ends[end] - report_ends[end]) <= CYCLE_WINDOW_TOLERANCE || throw(
        ArgumentError("the ministeps sum to $(ministep_ends[end]) s and the report steps to $(report_ends[end]) s"),
    )
    index = Vector{Int}(undef, length(ministeps))
    for k in eachindex(ministep_ends)
        j = min(searchsortedfirst(report_ends, ministep_ends[k] - CYCLE_WINDOW_TOLERANCE), length(report_ends))
        ministep_start = k == 1 ? zero(eltype(ministep_ends)) : ministep_ends[k - 1]
        report_start = j == 1 ? zero(eltype(report_ends)) : report_ends[j - 1]
        ministep_start >= report_start - CYCLE_WINDOW_TOLERANCE || throw(
            ArgumentError(
                "ministep $k, from $ministep_start s to $(ministep_ends[k]) s, starts before report step $j, " *
                    "which runs from $report_start s to $(report_ends[j]) s",
            ),
        )
        index[k] = j
    end
    return index
end

"""
    frozen_steps(ministeps::AbstractVector{<:Real}, report_steps::AbstractVector{<:Real}) -> Bool

Whether a cycle's `ministeps` (s) are off its scheduled `report_steps` (s): more ministeps
than report steps, after the checks of `report_step_index`. With equal sums and every
ministep inside one report step, equal counts mean equal steps. A converged Newton cycle
carries extra steps only on Mocca's frozen step pattern (Mocca 27b7e6d,
src/operation/gradients.jl:485-487), hence the name (plan X1 Sec. 2.7, question 14).
"""
function frozen_steps(ministeps::AbstractVector{<:Real}, report_steps::AbstractVector{<:Real})
    report_step_index(ministeps, report_steps)
    return length(ministeps) > length(report_steps)
end

"""
    ministep_forces(forces::AbstractVector, index::AbstractVector{<:Integer}) -> Vector

The force object of each ministep: `forces` holds one per scheduled report step (from
`Mocca.cycle_schedule`) and `index` is `report_step_index` of the ministeps, so a split
report step gives its force object to each of its ministeps, as Mocca's `_simulate_steps`
does with its step index (src/operation/gradients.jl:99-107). Throws an `ArgumentError`
naming an index outside `forces`.
"""
function ministep_forces(forces::AbstractVector, index::AbstractVector{<:Integer})
    for j in index
        checkbounds(Bool, forces, j) ||
            throw(ArgumentError("report step index $j lies outside the $(length(forces)) force objects"))
    end
    return forces[index]
end

"""
    TIMING_HEADER -> Vector{String}

Columns of `timing.csv` (A2b W3), one row per `Mocca.simulate` call or chunk: its index;
wall, compilation, recompilation and garbage-collection times (s) and bytes allocated,
from `@timed`; the ministeps and report steps simulated; and the peak resident memory of
the process after the call (bytes).
"""
const TIMING_HEADER = [
    "index", "wall_s", "compile_s", "recompile_s", "gc_s", "bytes", "ministeps", "report_steps", "maxrss_bytes",
]

"""
    timing_row(index::Integer, timed::NamedTuple, ministeps::Integer, report_steps::Integer) -> String

The line of `timing.csv` for call or chunk `index`, from the result `timed` of `@timed`
around it, with its counts of `ministeps` and `report_steps`, and `Sys.maxrss()` read
now (bytes).
"""
function timing_row(index::Integer, timed::NamedTuple, ministeps::Integer, report_steps::Integer)
    return csv_rows(
        AbstractVector[
            [index], [timed.time], [timed.compile_time], [timed.recompile_time], [timed.gctime], [timed.bytes],
            [ministeps], [report_steps], [Int(Sys.maxrss())],
        ],
    )
end

"""
    write_load_timing(run::Run, script_start::Real, loaded::Real, built::Real) -> String

Write `load_timing.toml` into the run directory (A2b W3): `script_start`, `loaded` and
`built`, each `time()` (s since the epoch) at the script's first line, after its
packages were loaded and after the process was built. Return its path.
"""
function write_load_timing(run::CO2CaptureAdsorptionModels.Run, script_start::Real, loaded::Real, built::Real)
    record = Dict{String, Any}("script_start" => script_start, "loaded" => loaded, "built" => built)
    return write_output(run, "load_timing.toml", sprint(io -> TOML.print(io, record; sorted = true)))
end

# The tolerance in s that Mocca.cycle_window allows at each end of a cycle (Mocca 27b7e6d,
# src/operation/metrics.jl:17-18).
const CYCLE_WINDOW_TOLERANCE = 1.0e-9

"""
    kth_cycle(result::SimulationSteps, k::Integer, t_cycle::Real) -> SimulatedSteps

Cycle `k` (from 1) of `result`, a simulation of whole cycles of length `t_cycle` (s; the
caller passes `t_cycle(p.operating)`, spec U9), as the states and step lengths (s) of the
steps `Mocca.cycle_window` assigns to cycle `k` (within `CYCLE_WINDOW_TOLERANCE` at each
end), so that its times start at 0 and functions of one simulated cycle, such as
`cycle_performance`, apply to it (A2b W6). Throws unless `k` ≥ 1 and cycle `k` ends
within the simulated time, naming both in s.
"""
function kth_cycle(result::SimulationSteps, k::Integer, t_cycle::Real)
    t_cycle > 0 || throw(ArgumentError("t_cycle must be positive, got $t_cycle s"))
    simulated = sum(result.timesteps; init = zero(eltype(result.timesteps)))
    (k >= 1 && k * t_cycle <= simulated + CYCLE_WINDOW_TOLERANCE) || throw(
        ArgumentError("cycle k = $k, ending at $(k * t_cycle) s, is not within the $simulated s of the result"),
    )
    window = Mocca.cycle_window(result.timesteps, t_cycle, k)
    return SimulatedSteps(result.states[window], result.timesteps[window])
end

"""
    PROFILE_HEADER -> Vector{String}

Column names of `profile_columns`: Z (1), y_CO2 and y_N2 (1), T (K), P (Pa), and the
loadings q_CO2 and q_N2 (mol m⁻³ of adsorbent, Mocca's `AdsorbedConcentration`).
"""
const PROFILE_HEADER = ["Z", "y_CO2", "y_N2", "T_K", "P_Pa", "q_CO2_mol_m3", "q_N2_mol_m3"]

"""
    profile_columns(bed::AbstractDict) -> Vector{Vector{Float64}}

The bed profile of one Mocca bed state `bed`, one entry per cell, in the order of
`PROFILE_HEADER`; Z = z/L at the cell centres.
"""
function profile_columns(bed::AbstractDict)
    ncells = length(bed[:Pressure])
    y, q = bed[:y], bed[:AdsorbedConcentration]
    return Vector{Float64}[
        cell_centres(ncells), y[1, :], y[2, :], bed[:Temperature], bed[:Pressure], q[1, :], q[2, :],
    ]
end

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
    energy_step_series(result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters, ncells::Integer; feed::Union{Nothing, FeedInput} = nothing) -> NamedTuple

The face values that the step energies of one simulated cycle `result` of `process`,
with `ncells` cells, integrate (Eqs. (66)-(69)), one entry per accepted solver step of
each step, as a NamedTuple with the fields `press`, `ads`, `bd` and `evac`. Each holds
`Q`, the face flow (m³ s⁻¹), `P`, the face pressure the energy takes (Pa), `P_in` and
`P_out`, both port pressures of the step's device (`DeviceRecord`, Pa), `Δt`, the step
lengths (s), and `P_1`, the first cell's pressure at each step's end (Pa) on `ads` and
`nothing` on the others. Face values follow plan Q2 (D007, D008, D009): the valve steps
take the face flow F/c_up and the ramp pressure of Eqs. (57)-(59), the inlet port of the
feed in the pressurisation and the outlet ports of the product and extract devices in the
blowdown and evacuation; the adsorption takes ε A v_feed (v̄ = 1, Eq. (14)) and the inlet
face pressure of Eq. (36) from the first cell's pressure. With a node `feed` (plan Sec.
2.2), v_feed there is `feed.v_feed` (m s⁻¹); without one, that of `p`.
Ref: [haghpanah2013, Eqs. (14), (36), (57)-(59), (66)-(69); SI Table 2]; D007; D008; D009
"""
function energy_step_series(
        result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters, ncells::Integer;
        feed::Union{Nothing, FeedInput} = nothing,
    )
    c, o = p.column, p.operating
    w = step_windows(o)
    fed = device_record(result, process, FEED_DEVICE)
    press = restrict(fed, w.press...)
    ads = restrict(fed, w.ads...)
    bd = restrict(device_record(result, process, PRODUCT_DEVICE), w.bd...)
    evac = restrict(device_record(result, process, EXTRACT_DEVICE), w.evac...)
    # The steps of `ads` are found in `fed` by their end times, since fed.t holds every
    # step's distinct end time.
    k_ads = searchsortedfirst.(Ref(fed.t), ads.t)
    P_1 = [result.states[k][BED][:Pressure][1] for k in k_ads]
    v_ads = feed === nothing ? o.v_feed : feed.v_feed
    valve = (rec::DeviceRecord, P::AbstractVector{<:Real}) -> (; Q = face_flow(rec), P, rec.P_in, rec.P_out, rec.Δt, P_1 = nothing)
    return (;
        press = valve(press, press.P_in),
        ads = (;
            Q = fill(c.ε * CCAM.A(c) * v_ads, length(k_ads)), P = inlet_face_pressure.(P_1, v_ads, ncells, Ref(c)),
            ads.P_in, ads.P_out, ads.Δt, P_1,
        ),
        bd = valve(bd, bd.P_out),
        evac = valve(evac, evac.P_out),
    )
end

"""
    cycle_performance(result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters, ncells::Integer; feed::Union{Nothing, FeedInput} = nothing, series::NamedTuple = energy_step_series(result, process, p, ncells; feed)) -> Vector{Float64}

The performance of one simulated cycle `result` of `process`, with `ncells` cells, in
the order of `PERFORMANCE_HEADER`: moles (mol) by Eqs. (62)-(64); the CO2 fed and all
CO2 leaving over the cycle and their balance error (%, D001); purity and recovery
(fractions, Eqs. (60), (61)); the step energies (J, Eqs. (66)-(69)); the specific energy
(J kg⁻¹ and, at output, kWh t⁻¹, Eq. (70)); productivity (mol m⁻³ s⁻¹, Eq. (71)) and the
energy penalty (1, Eq. (72)). The energies integrate the face values of
`energy_step_series` (plan Q2; D007, D008, D009): valve steps use the face flow F/c_up
and the ramp pressure of Eqs. (57)-(59); adsorption uses ε A v_feed (v̄ = 1, Eq. (14))
and the inlet face pressure of Eq. (36) from the first cell's pressure. With a node `feed` (a process of `cycle_process(p, feed;
…)`, plan Sec. 2.2), v_feed there is `feed.v_feed` (m s⁻¹); without one, that of `p`.
A caller that also writes the series passes it as `series`, the `energy_step_series` of
the same arguments, so that it is computed once.
Ref: [haghpanah2013, Eqs. (60)–(64), (66)–(72)]; D001, D007, D008, D009
"""
function cycle_performance(
        result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters, ncells::Integer;
        feed::Union{Nothing, FeedInput} = nothing, series::NamedTuple = energy_step_series(result, process, p, ncells; feed),
    )
    c, o, e = p.column, p.operating, p.energy
    w = step_windows(o)
    fed = device_record(result, process, FEED_DEVICE)
    product = device_record(result, process, PRODUCT_DEVICE)
    extract = device_record(result, process, EXTRACT_DEVICE)
    press = restrict(fed, w.press...)
    ads = restrict(fed, w.ads...)
    evac = restrict(extract, w.evac...)

    n_press, n_ads, n_evac = component_moles(press), component_moles(ads), component_moles(evac)
    n_CO2_in = component_moles(fed)[1]
    n_CO2_out = component_moles(product)[1] + component_moles(extract)[1]

    # The steps of `ads` (n_ads) are the ones E_ads integrates over (energy_step_series).
    s = series
    energies = (
        E_press(s.press.Q, s.press.P, s.press.Δt, e),
        E_ads(s.ads.Q, s.ads.P, s.ads.Δt, e),
        E_bd(s.bd.Q, s.bd.P, s.bd.Δt, e),
        E_evac(s.evac.Q, s.evac.P, s.evac.Δt, e),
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
    BED_END_PAIRS -> Vector{Tuple{Symbol, Symbol}}

The open (step, device) pairs of the four-step cycle, in the row order of
`bed_end_flows`: the feed in the pressurisation and adsorption, the light product in the
adsorption and blowdown, and the extract in the evacuation (spec 7.6-7.9).
"""
const BED_END_PAIRS = [
    (:press, FEED_DEVICE), (:ads, FEED_DEVICE), (:ads, PRODUCT_DEVICE), (:bd, PRODUCT_DEVICE), (:evac, EXTRACT_DEVICE),
]

"""
    bed_end_series(result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters, step::Symbol, device::Symbol; feed::Union{Nothing, FeedInput} = nothing) -> NamedTuple

The face values at the bed end of `device` over the accepted steps of `step` (a key of
`step_windows`) in one simulated cycle `result` of `process`, built from `p`, the paper's
and Mocca's side by side (X1 plan Sec. 2.8; D008):

- `Δt` (s), `rec` (the device's record restricted to the step) and `y_end` (2 × n, the
  end cell's mole fractions);
- the paper's: `v`, the face velocity (m s⁻¹, positive in the device's direction, E4 (b)),
  `face_velocity_feed` in the adsorption feed (Eq. (14)) and `face_velocity_valve` from
  the end cell's pressure at a valve (Eqs. (34)/(35)); `P`, the face pressure (Pa), the
  valve's boundary port at a valve (SI Table 2, the ramps of Eqs. (57)-(59) and P_H) and
  `inlet_face_pressure` in the adsorption feed (Eq. (36)); `T` (K) and `y`, the face
  temperature and mole fractions, the Danckwerts rows at the feed end
  (`danckwerts_face_y`, `inlet_face_temperature`), applied only for inflow (M28), and the
  end cell's at an outlet, whatever the sign of the flow;
- Mocca's: `v_mocca`, its adsorption feed flow as a face velocity at the paper's face
  concentration with Mocca's gas constant, F R_M T/(P ε A) = (F/c_up) (P_up/P) (T/T_up)/(ε A)
  per step, which is v_feed (P_1/P_0.5)(T_0.5/T_feed) of D008 (a) (M27); `P_up`, `T_up`,
  `y_up`, the upstream port of each step; and `R_M` = P_up/(c_up T_up) of the first step,
  Mocca's gas constant as its record carries it (D005);
- `valve` (false only for the adsorption feed) and `feed_end` (the feed device).

With a node `feed` (plan Sec. 2.2), the adsorption feed's velocity is `feed.v_feed`
(m s⁻¹, v̄ = `feed.v_feed`/v_0) and the Danckwerts rows take its composition; v_0, Pe and
D_L stay those of `p` (D023). An `ArgumentError` names the step, the device and the value
(m s⁻¹) if the paper's face velocity at the feed end is negative at any step (X1 plan M28).
Ref: [haghpanah2013, Eqs. (14), (34)–(36), (42); SI Table 1; SI Table 2; U1 (b); A2]; D008; D023
"""
function bed_end_series(
        result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters, step::Symbol, device::Symbol;
        feed::Union{Nothing, FeedInput} = nothing,
    )
    c, o = p.column, p.operating
    whole = device_record(result, process, device)
    rec = restrict(whole, step_windows(o)[step]...)
    isempty(rec.F) && throw(ArgumentError("device $device has no steps in the $step step"))
    k = searchsortedfirst.(Ref(whole.t), rec.t)
    beds = [result.states[j][BED] for j in k]
    ncells = length(first(beds)[:Pressure])
    cell = device == PRODUCT_DEVICE ? ncells : 1
    P_end = [bed[:Pressure][cell] for bed in beds]
    T_end = [bed[:Temperature][cell] for bed in beds]
    y_end = stack(bed[:y][:, cell] for bed in beds)
    feed_end = device == FEED_DEVICE
    valve = !(step == :ads && feed_end)
    forward = rec.F .>= 0
    P_up = ifelse.(forward, rec.P_in, rec.P_out)

    if valve
        # The boundary port: the feed's inlet, the outlet of the product and extract devices.
        P = feed_end ? rec.P_in : rec.P_out
        outward = face_velocity_valve.(P_end, P, ncells, Ref(c))
        v = feed_end ? -outward : outward
    else
        v = fill(feed === nothing ? face_velocity_feed(p) : feed.v_feed, length(rec.F))
        P = inlet_face_pressure.(P_end, v, ncells, Ref(c))
    end
    if feed_end
        j = findfirst(<(0), v)
        isnothing(j) || throw(
            ArgumentError(
                "the paper's feed-end face velocity is negative, v = $(v[j]) m s⁻¹ (v̄ = $(v[j] / CCAM.v_0(p)) (1)), at accepted step $j (t = $(rec.t[j]) s) of the $step step through $device; SI Table 2's feed-end rows apply only to inflow (X1 plan M28)",
            ),
        )
        vbar = v ./ CCAM.v_0(p)
        y_feed = feed === nothing ? (o.y_feed, CCAM.y_N2_feed(o)) : (feed.y_feed, 1 - feed.y_feed)
        y = stack(danckwerts_face_y.(y_end[i, :], y_feed[i], vbar, CCAM.Pe(p), 1 / ncells) for i in 1:2; dims = 1)
        T = inlet_face_temperature.(T_end, P, vbar, ncells, Ref(p))
    else
        y, T = y_end, T_end
    end
    v_mocca = (rec.F ./ rec.c_up) .* (P_up ./ P) .* (T ./ rec.T_up) ./ (c.ε * CCAM.A(c))
    R_M = P_up[1] / (rec.c_up[1] * rec.T_up[1])
    return (; Δt = rec.Δt, rec, y_end, v, P, T, y, v_mocca, P_up, rec.T_up, rec.y_up, R_M, valve, feed_end)
end

"""
    bed_end_amounts(series::NamedTuple, p::Haghpanah2013Parameters; a::Bool, b::Bool, c::Bool, d::Bool, e::Bool) -> NTuple{2, Real}

Moles of (CO2, N2), mol, by `paper_step_amounts` (Eqs. (62)-(64)) on the face values of
`bed_end_series`, with each factor of D008, D005 and D009 switched from the paper's form
to Mocca's where its flag is true (X1 plan M27), one factor per flag:

- `a`, the adsorption feed's velocity, `v_mocca`: both factors of D008 (a), P_1/P_0.5 and
  T_0.5/T_feed;
- `b`, outflow through an outlet valve (F ≥ 0 at the product or extract device): the
  concentration at the upstream (end-cell port) pressure, the temperature unchanged
  (D008 (b), P_cell/P_face);
- `c`, inflow at the feed end: the composition y_feed of the upstream port, and in
  pressurisation also its temperature T_feed (in the adsorption the temperature factor is
  in `a`) (D008 (c));
- `d`, the gas constant R_M (D005);
- `e`, backflow through an outlet valve (F < 0 at the product or extract device): the
  composition and temperature of the upstream port, the valve's boundary (D009).

With all five true, the amounts are Mocca's `component_moles`, within the device
tolerance.
Ref: [haghpanah2013, Eqs. (62)–(64)]; D005, D007, D008, D009
"""
function bed_end_amounts(series::NamedTuple, p::Haghpanah2013Parameters; a::Bool, b::Bool, c::Bool, d::Bool, e::Bool)
    v = a && !series.valve ? series.v_mocca : series.v
    P, T, y = copy(series.P), copy(series.T), copy(series.y)
    outflow = series.rec.F .>= 0
    if !series.feed_end
        if b
            P[outflow] .= series.P_up[outflow]
        end
        if e
            T[.!outflow] .= series.T_up[.!outflow]
            y[:, .!outflow] .= series.y_up[:, .!outflow]
        end
    elseif c
        y = series.y_up
        series.valve && (T = series.T_up)
    end
    R = d ? series.R_M : p.column.R
    return paper_step_amounts(series.Δt, v, P, T, y, R, p)
end

"""
    BED_END_FLOWS_HEADER -> Vector{String}

Columns of `bed_end_flows.csv` after the cycle (X1 plan W5, Sec. 2.8), one row per pair
of `BED_END_PAIRS`: the step and device; Mocca's amounts (mol, `component_moles`); the
paper's (`bed_end_amounts` with no factor set) and the one-factor variants (a)-(e) (M27);
the backflow (mol, positive into the bed, at Mocca's composition, `backflow_moles`); Mocca's
amounts with the backflow at the end cell's composition (`outlet_moles`); and the cycle's
purity and recovery (fractions) with the evacuation so recomputed, repeated on each row.
"""
const BED_END_FLOWS_HEADER = [
    "step", "device",
    "n_CO2_mocca_mol", "n_N2_mocca_mol", "n_CO2_paper_mol", "n_N2_paper_mol",
    "n_CO2_a_mol", "n_N2_a_mol", "n_CO2_b_mol", "n_N2_b_mol", "n_CO2_c_mol", "n_N2_c_mol",
    "n_CO2_d_mol", "n_N2_d_mol", "n_CO2_e_mol", "n_N2_e_mol", "n_backflow_mol", "n_CO2_backflow_mol",
    "n_CO2_end_cell_mol", "n_N2_end_cell_mol", "purity_end_cell", "recovery_end_cell",
]

"""
    bed_end_flows(result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters; feed::Union{Nothing, FeedInput} = nothing) -> Vector{AbstractVector}

The columns of `BED_END_FLOWS_HEADER` for one simulated cycle `result` of `process`,
built from `p`, one row per (step, device) of `BED_END_PAIRS` (X1 plan W5; D008, D009).
Mocca's amounts are the sums `cycle_performance` writes. Purity and recovery with the
backflow at the end cell's composition use the evacuation's `outlet_moles` and Mocca's
CO2 fed (Eqs. (60), (61)). A node `feed` is passed to `bed_end_series`.
Ref: [haghpanah2013, Eqs. (60)–(64)]; D007, D008, D009
"""
function bed_end_flows(
        result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters; feed::Union{Nothing, FeedInput} = nothing,
    )
    columns = AbstractVector[String[], String[], (Float64[] for _ in 3:length(BED_END_FLOWS_HEADER))...]
    fed, evac_end = Float64[], (0.0, 0.0)
    for (step, device) in BED_END_PAIRS
        series = bed_end_series(result, process, p, step, device; feed)
        mocca = component_moles(series.rec)
        variants = (
            bed_end_amounts(series, p; a = false, b = false, c = false, d = false, e = false),
            bed_end_amounts(series, p; a = true, b = false, c = false, d = false, e = false),
            bed_end_amounts(series, p; a = false, b = true, c = false, d = false, e = false),
            bed_end_amounts(series, p; a = false, b = false, c = true, d = false, e = false),
            bed_end_amounts(series, p; a = false, b = false, c = false, d = true, e = false),
            bed_end_amounts(series, p; a = false, b = false, c = false, d = false, e = true),
        )
        back = backflow_moles(series.rec)
        end_cell = outlet_moles(series.rec, series.y_end)
        device == FEED_DEVICE && push!(fed, mocca[1])
        step == :evac && (evac_end = end_cell)
        push!(columns[1], String(step))
        push!(columns[2], String(device))
        values = [mocca..., (n for amounts in variants for n in amounts)..., back.n, back.n_CO2, end_cell...]
        foreach(push!, columns[3:(2 + length(values))], values)
    end
    purity_end = CCAM.purity(evac_end)
    recovery_end = CCAM.recovery(evac_end[1], fed...)
    append!(columns[end - 1], fill(purity_end, length(BED_END_PAIRS)))
    append!(columns[end], fill(recovery_end, length(BED_END_PAIRS)))
    return columns
end

"""
    bed_end_rows(cycle::Integer, result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters; feed::Union{Nothing, FeedInput} = nothing) -> String

The lines of `bed_end_flows.csv` (`"cycle"` then `BED_END_FLOWS_HEADER`) for one simulated
cycle `result` of `process`, built from `p`, written as cycle `cycle`, with a node `feed`
as in `bed_end_flows`.
"""
function bed_end_rows(
        cycle::Integer, result::SimulationSteps, process::Mocca.Process, p::Haghpanah2013Parameters;
        feed::Union{Nothing, FeedInput} = nothing,
    )
    columns = bed_end_flows(result, process, p; feed)
    return csv_rows(AbstractVector[fill(cycle, length(BED_END_PAIRS)), columns...])
end
