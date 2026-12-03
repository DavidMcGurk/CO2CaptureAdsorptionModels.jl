# Config checks shared by the experiment scripts and the launcher (experiments/launch.jl).
# Loads no package, so that the launcher can check member configs without loading Mocca.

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
