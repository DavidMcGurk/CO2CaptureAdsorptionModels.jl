# The combined count of the fast tier from the logs of its groups (one process per group,
# test/groups.jl), in the form "x/y checks, a/b tests": x checks passed of y, and a of b
# top-level test sets passed. Each log holds the summary table that Test prints for the
# test set "Fast tier: <group>" (verbose, so its top-level test sets are listed below it,
# indented by two spaces); a log of the whole tier in one process ("Fast tier") is read
# the same way. Lines written to stderr may fall between the table's rows.
#
#   julia tools/fast_tier_counts.jl <log>...
#
# Prints one line per log and the total, and exits with 1 if a log holds no summary.

"""
    summary_counts(text::AbstractString) -> Union{Nothing, NamedTuple}

The counts of the last "Fast tier" summary table in `text`: `name`, `pass`, `total`
(checks), `tests` (the test sets listed one level below it) and `tests_passed` (those
with no failure or error); `nothing` if `text` holds no such table.
"""
function summary_counts(text::AbstractString)
    lines = split(text, '\n')
    found = nothing
    for (k, line) in enumerate(lines)
        startswith(line, "Test Summary:") && occursin('|', line) || continue
        k < length(lines) && startswith(lines[k + 1], "Fast tier") || continue
        columns = summary_columns(line)
        row = summary_row(lines[k + 1], columns)
        tests, tests_passed = 0, 0
        for child in lines[(k + 2):end]
            # The table ends at the next summary or the outermost test set's RNG line.
            (startswith(child, "Test Summary:") || startswith(child, "RNG of the outermost")) && break
            # Lines the tests wrote to stderr can fall between the rows (one log holds both
            # streams); a row of the first level is indented by two spaces and ends in counts.
            summary_row_line(child) && !startswith(child, "   ") || continue
            values = summary_row(child, columns)
            tests += 1
            tests_passed += get(values, "Fail", 0) == 0 && get(values, "Error", 0) == 0
        end
        name = strip(first(rsplit(lines[k + 1], '|'; limit = 2)))
        found = (; name, pass = get(row, "Pass", 0), total = get(row, "Total", 0), tests, tests_passed)
    end
    return found
end

"""
    summary_row_line(line::AbstractString) -> Bool

Whether `line` is a row of a summary table below its first line: indented, with a `|`
followed only by counts and a duration.
"""
summary_row_line(line::AbstractString) =
    startswith(line, "  ") && occursin('|', line) &&
    occursin(r"^[\s\d]*\s[\d.]+(s|m[\d.]+s|h[\d.]+m[\d.]+s)?\s*$", last(rsplit(line, '|'; limit = 2)))

"""
    summary_columns(header::AbstractString) -> Vector{Tuple{String, Int}}

The count columns of a summary table's header line, each with the index of its last
character in the part after the last `|`.
"""
function summary_columns(header::AbstractString)
    part = last(rsplit(header, '|'; limit = 2))
    return [(String(m.match), m.offset + length(m.match) - 1) for m in eachmatch(r"Pass|Fail|Error|Broken|Total", part)]
end

"""
    summary_row(row::AbstractString, columns::AbstractVector{<:Tuple}) -> Dict{String, Int}

The counts of a summary table row, read right-aligned under the header's `columns`;
an empty field is left out.
"""
function summary_row(row::AbstractString, columns::AbstractVector{<:Tuple})
    part = last(rsplit(row, '|'; limit = 2))
    values = Dict{String, Int}()
    start = 1
    for (name, stop) in columns
        field = strip(part[start:min(stop, lastindex(part))])
        isempty(field) || (values[name] = parse(Int, field))
        start = stop + 1
    end
    return values
end

"""
    main(logs::AbstractVector{<:AbstractString}; io::IO = stdout) -> Bool

Print the counts of each log in `logs` and their total; return whether every log held a
summary.
"""
function main(logs::AbstractVector{<:AbstractString}; io::IO = stdout)
    pass, total, tests, tests_passed, complete = 0, 0, 0, 0, true
    for log in logs
        counts = summary_counts(read(log, String))
        if counts === nothing
            println(io, log, ": no fast-tier summary")
            complete = false
            continue
        end
        println(io, counts.name, ": ", counts.pass, "/", counts.total, " checks, ", counts.tests_passed, "/", counts.tests, " tests")
        pass, total, tests, tests_passed = pass + counts.pass, total + counts.total, tests + counts.tests, tests_passed + counts.tests_passed
    end
    println(io, "Total: ", pass, "/", total, " checks, ", tests_passed, "/", tests, " tests", complete ? "" : " (incomplete)")
    return complete
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS) ? 0 : 1)
end
