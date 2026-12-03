# Config reading and CSV writing shared by the haghpanah2013 experiment scripts. Included
# by experiments/breakthrough.jl, cycle.jl, profile.jl, css_cost_probe.jl and
# throughput_report.jl; run directories and provenance come from the package (start_run,
# finish_run, write_output), not from here. The checks of single config entries are in
# config_checks.jl, which the launcher shares, and `apply_execution` is in execution.jl,
# which includes config_checks.jl and is shared with experiments/x2d_productivity_basis.jl.
using CO2CaptureAdsorptionModels
import Mocca
using TOML: TOML

# Base.include: the scripts are included into a bare Module() by the tests, which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "execution.jl"))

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
    config_departures(config::AbstractDict) -> Vector{Pair{Tuple{Symbol, Symbol}, Float64}}

The changes to the stated inputs listed in the config's `[departures]` table, written as
`group.field = factor` (for example `ldf.D_m = 2.0`), in the form `apply_departures`
takes, sorted by group and field. An empty table gives no changes.
"""
function config_departures(config::AbstractDict)
    table = config_table(config, "departures")
    changes = Pair{Tuple{Symbol, Symbol}, Float64}[]
    for group in sort!(collect(keys(table)))
        fields = table[group]
        fields isa AbstractDict ||
            throw(ArgumentError("[departures] $group must be written group.field = factor (e.g. ldf.D_m = 2.0), got $group = $(repr(fields))"))
        for field in sort!(collect(keys(fields)))
            factor = fields[field]
            (factor isa Real && !(factor isa Bool)) ||
                throw(ArgumentError("[departures] $group.$field must be a number (the factor), got $(repr(factor))"))
            push!(changes, (Symbol(group), Symbol(field)) => Float64(factor))
        end
    end
    return changes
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
