# Config reading and CSV writing shared by the haghpanah2013 experiment scripts. Included
# by experiments/breakthrough.jl and experiments/cycle.jl; run directories and provenance
# come from the package (start_run, finish_run, write_output), not from here.
using CO2CaptureAdsorptionModels
import Mocca
using TOML: TOML

"""
    config_table(config::AbstractDict, name::AbstractString) -> AbstractDict

The table `[name]` of the parsed `config`, or an `ArgumentError` naming it.
"""
function config_table(config::AbstractDict, name::AbstractString)
    table = get(config, name, nothing)
    table isa AbstractDict || throw(ArgumentError("the config needs a table [$name], got $(repr(table))"))
    return table
end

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
    positive_integer(table::AbstractDict, name::AbstractString) -> Int

The entry `name` of a config `table`, which must be a positive integer.
"""
function positive_integer(table::AbstractDict, name::AbstractString)
    value = get(table, name, nothing)
    (value isa Integer && !(value isa Bool) && value >= 1) ||
        throw(ArgumentError("[numerics] $name must be a positive integer, got $(repr(value))"))
    return Int(value)
end

"""
    positive_real(table::AbstractDict, name::AbstractString, unit::AbstractString) -> Float64

The entry `name` of a config `table`, which must be a positive number in `unit`.
"""
function positive_real(table::AbstractDict, name::AbstractString, unit::AbstractString)
    value = get(table, name, nothing)
    (value isa Real && !(value isa Bool) && isfinite(value) && value > 0) ||
        throw(ArgumentError("[numerics] $name must be a positive number in $unit, got $(repr(value))"))
    return Float64(value)
end

"""
    boolean_entry(table::AbstractDict, name::AbstractString) -> Bool

The entry `name` of a config `table`, which must be `true` or `false`.
"""
function boolean_entry(table::AbstractDict, name::AbstractString)
    value = get(table, name, nothing)
    value isa Bool || throw(ArgumentError("[numerics] $name must be true or false, got $(repr(value))"))
    return value
end

"""
    solver_settings(numerics::AbstractDict) -> NamedTuple

The solver settings of the config's `[numerics]` table, each required: `max_dt` and
`first_dt` (s), `keep_step_pattern` (`true` or `false`), for `Mocca.TimeStepping`, and
`nonlinear_tolerance` (1, Mocca's relative convergence criterion), for `Mocca.simulate`.
"""
function solver_settings(numerics::AbstractDict)
    return (;
        max_dt = positive_real(numerics, "max_dt", "s"),
        first_dt = positive_real(numerics, "first_dt", "s"),
        keep_step_pattern = boolean_entry(numerics, "keep_step_pattern"),
        nonlinear_tolerance = positive_real(numerics, "nonlinear_tolerance", "1"),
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
    csv_text(header::AbstractVector{<:AbstractString}, columns::AbstractVector{<:AbstractVector}) -> String

Comma-separated text with the `header` line and one line per row of the equally long
`columns`. Numbers are written in full precision.
"""
function csv_text(header::AbstractVector{<:AbstractString}, columns::AbstractVector{<:AbstractVector})
    length(header) == length(columns) ||
        throw(ArgumentError("$(length(header)) column names for $(length(columns)) columns"))
    n = isempty(columns) ? 0 : length(first(columns))
    all(column -> length(column) == n, columns) || throw(ArgumentError("columns must have equal lengths"))
    io = IOBuffer()
    println(io, join(header, ','))
    for k in 1:n
        println(io, join((string(column[k]) for column in columns), ','))
    end
    return String(take!(io))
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
