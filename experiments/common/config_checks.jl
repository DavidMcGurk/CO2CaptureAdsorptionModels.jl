# Config checks shared by the experiment scripts and the launcher (experiments/launch.jl),
# and the reading of `[departures]` (`config_departures`), which the scripts without Mocca
# share. Loads no package, so that the launcher can check member configs without loading
# Mocca.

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
    positive_integer(table::AbstractDict, name::AbstractString; table_name::AbstractString = "numerics") -> Int

The entry `name` of a config `table`, which must be a positive integer. `table_name`
names the table in the error.
"""
function positive_integer(table::AbstractDict, name::AbstractString; table_name::AbstractString = "numerics")
    value = get(table, name, nothing)
    (value isa Integer && !(value isa Bool) && value >= 1) ||
        throw(ArgumentError("[$table_name] $name must be a positive integer, got $(repr(value))"))
    return Int(value)
end

"""
    positive_real(table::AbstractDict, name::AbstractString, unit::AbstractString; table_name::AbstractString = "numerics") -> Float64

The entry `name` of a config `table`, which must be a positive number in `unit`.
`table_name` names the table in the error.
"""
function positive_real(
        table::AbstractDict, name::AbstractString, unit::AbstractString; table_name::AbstractString = "numerics",
    )
    value = get(table, name, nothing)
    (value isa Real && !(value isa Bool) && isfinite(value) && value > 0) ||
        throw(ArgumentError("[$table_name] $name must be a positive number in $unit, got $(repr(value))"))
    return Float64(value)
end

"""
    execution_settings(config::AbstractDict) -> NamedTuple{(:julia_threads, :blas_threads), Tuple{Int, Int}}

The thread settings of the config's required `[execution]` table: `julia_threads`, the
number of Julia threads the run must have, and `blas_threads`, the number of BLAS threads
it sets (A2b W7). Each must be a positive integer.
"""
function execution_settings(config::AbstractDict)
    execution = config_table(config, "execution")
    return (;
        julia_threads = positive_integer(execution, "julia_threads"; table_name = "execution"),
        blas_threads = positive_integer(execution, "blas_threads"; table_name = "execution"),
    )
end

"""
    boolean_entry(table::AbstractDict, name::AbstractString; table_name::AbstractString = "numerics") -> Bool

The entry `name` of a config `table`, which must be `true` or `false`. `table_name`
names the table in the error.
"""
function boolean_entry(table::AbstractDict, name::AbstractString; table_name::AbstractString = "numerics")
    value = get(table, name, nothing)
    value isa Bool || throw(ArgumentError("[$table_name] $name must be true or false, got $(repr(value))"))
    return value
end

"""
    check_known_entries(table::AbstractDict, known::Tuple{Vararg{AbstractString}}; table_name::AbstractString) -> Nothing

Refuse a config `table`, named `table_name` in the error, with an entry not among
`known`, so that a misspelled entry cannot go unnoticed.
"""
function check_known_entries(table::AbstractDict, known::Tuple{Vararg{AbstractString}}; table_name::AbstractString)
    unknown = sort!([key for key in keys(table) if !(key in known)])
    isempty(unknown) ||
        throw(ArgumentError("[$table_name] has unknown entries $(join(unknown, ", ")); the entries are $(join(known, ", "))"))
    return nothing
end

"""
    number_factor(factor::Any, name::AbstractString) -> Float64

The departure factor `factor` of `[departures] name`, checked to be a number.
"""
function number_factor(factor::Any, name::AbstractString)
    (factor isa Real && !(factor isa Bool)) ||
        throw(ArgumentError("[departures] $name must be a number (the factor), got $(repr(factor))"))
    return Float64(factor)
end

"""
    config_departures(config::AbstractDict) -> Vector{Pair{Union{Tuple{Symbol, Symbol}, Tuple{Symbol, Symbol, Symbol}}, Float64}}

The changes to the stated inputs listed in the config's `[departures]` table, written as
`group.field = factor` (for example `ldf.D_m = 2.0`) or, for one component of a (CO2, N2)
pair, `group.field.component = factor` (for example `isotherm.b_0.CO2 = 1.1`), in the form
`apply_departures` takes, sorted by group, field and component. An empty table gives no
changes.
"""
function config_departures(config::AbstractDict)
    table = config_table(config, "departures")
    changes = Pair{Union{Tuple{Symbol, Symbol}, Tuple{Symbol, Symbol, Symbol}}, Float64}[]
    for group in sort!(collect(keys(table)))
        fields = table[group]
        fields isa AbstractDict ||
            throw(ArgumentError("[departures] $group must be written group.field = factor (e.g. ldf.D_m = 2.0), got $group = $(repr(fields))"))
        for field in sort!(collect(keys(fields)))
            entry = fields[field]
            if entry isa AbstractDict
                isempty(entry) && throw(
                    ArgumentError(
                        "[departures] $group.$field names no component and no factor; write $group.$field = factor, or $group.$field.CO2 = factor for a (CO2, N2) pair"
                    )
                )
                for component in sort!(collect(keys(entry)))
                    factor = number_factor(entry[component], "$group.$field.$component")
                    push!(changes, (Symbol(group), Symbol(field), Symbol(component)) => factor)
                end
            else
                push!(changes, (Symbol(group), Symbol(field)) => number_factor(entry, "$group.$field"))
            end
        end
    end
    return changes
end
