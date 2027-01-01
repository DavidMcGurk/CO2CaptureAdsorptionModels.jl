# Frozen-path check (docs/plans/mpc-interface-and-training-data.md, W22; tests PI37 (b) and
# PI38 (c)/(f)): shows that two commits give the same outputs on the existing plant path.
# Each commit is unpacked with `git archive` under mktempdir() and, in its own tree and
# with its own Manifest.toml,
#   1. every config under experiments/configs/ with a [case] table is turned into its
#      parameters and its provenance departures record, without simulating (PI38), and
#   2. the committed smoke configs of the scripts in SCRIPTS are run, one process per run
#      as experiments/README.md starts them, each with its own temporary RESULTS_ROOT.
# The records of 1 and the run directories of 2 are then compared file by file, byte for
# byte, except the times and the provenance named in the constants below. It runs outside
# the test tiers; its command and output are reported with each PR.
#
#     julia --project tools/frozen_path_check.jl [--dry-run] [--strict] [--keep] <commit A> [<commit B>]
#
# <commit B> is HEAD when not given. Exit status: 0 if nothing differs, 1 if anything
# differs or a step fails, 2 for a usage error, which includes a commit that does not
# resolve. A step also fails when a config with [case] gives no parameter record (printed
# as NOT CHECKED), when no parameter record was compared, and when a script of
# REQUIRED_SCRIPTS has no smoke run compared at both commits, so that the check cannot
# pass having compared nothing. --dry-run lists what would be run and compared and runs
# nothing; it exits 1 if a required script has no smoke run at both commits. --strict
# also counts a file, config or script present at only one commit as a difference;
# without it they are listed and counted in the RESULT line. --keep leaves the temporary
# directory (trees, logs, run directories) in place and prints its path.
#
# Every git command and every child Julia process runs without GIT_DIR and the other
# variables of GIT_VARIABLES_UNSET, so that a tool started from a git hook or from
# `git rebase --exec` still reads the repository it is told to and writes only to the
# throwaway repositories of the unpacked trees.
using TOML: TOML

# The four after mpc_training are the other newton_route callers (official-runs tests
# RF4 (d), decision 7 (a) of 2026-12-31).
const SCRIPTS = ("cycle", "css_cycle", "breakthrough", "mpc_training", "iso_purity_cell", "nominal_retune", "omega_pulse", "closed_loop")
# The scripts whose smoke runs the check must have compared to pass (plan, W22; RF4 (d)).
const REQUIRED_SCRIPTS = ("cycle", "css_cycle", "breakthrough", "iso_purity_cell", "nominal_retune", "omega_pulse", "closed_loop")

# Environment variables that point git at a repository other than the one named with -C.
const GIT_VARIABLES_UNSET = (
    "GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE", "GIT_OBJECT_DIRECTORY", "GIT_ALTERNATE_OBJECT_DIRECTORIES", "GIT_COMMON_DIR",
)

# Lists that `dump_parameters` writes beside the records: the configs without a [case]
# table and the configs whose record is an error.
const WITHOUT_CASE_FILE = "_without_case.txt"
const ERRORS_FILE = "_errors.txt"
# The script whose configs carry [case] nominal, the nominal-point snapshot, which
# `case_parameters` does not know; their records are taken through its `steady_settings`.
const STEADY_SCRIPT = joinpath("experiments", "input_authority_steady.jl")

# Files of a run directory that are not compared byte for byte as a whole, by file name
# (src/runs.jl, experiments/common/haghpanah2013.jl). Everything else is.
const PROVENANCE_FILE = "provenance.toml"
const LOAD_TIMING_FILE = "load_timing.toml"
# provenance.toml: only these keys are compared; every other key is excluded.
const PROVENANCE_COMPARED = ("departures", "purpose", "seed")
# load_timing.toml: these keys (each `time()` in s) are excluded; any other key is compared.
const LOAD_TIMING_EXCLUDED = ("built", "loaded", "script_start")
# Columns of `@timed` and `Sys.maxrss()` of the process in the timing.csv-type files
# (TIMING_HEADER of experiments/common/haghpanah2013.jl, TRAINING_TIMING_HEADER of
# experiments/mpc_training.jl); the header line and the other columns are compared.
const TIMING_EXCLUDED_COLUMNS = ("wall_s", "compile_s", "recompile_s", "gc_s", "bytes", "maxrss_bytes")
# Clock columns excluded, file by file (official-runs tests RF4 (d), decision 7 (a) of
# 2026-12-31): `(file, pattern, columns)`, where a file whose base name matches `pattern`
# has the named `columns` left out. A column of the same name in any other file is
# compared, and so is span_s (the plant time an input covers, not a clock).
const CLOCK_COLUMN_RULES = (
    # closed_loop.jl CYCLE_TIMING_COLUMNS adds the 1-minute load averages to timing.csv.
    ("timing.csv", r"^timing\.csv$", (TIMING_EXCLUDED_COLUMNS..., "load_1min_start", "load_1min_end")),
    (
        "iter<k>_timing.csv, css_timing.csv, controller_css_timing.csv",
        r"^(iter[0-9]+_|css_|controller_css_)timing\.csv$", TIMING_EXCLUDED_COLUMNS,
    ),
    ("evaluations.csv", r"^evaluations\.csv$", ("wall_s",)),
    ("iterates.csv", r"^iterates\.csv$", ("wall_s",)),
    ("decision_timing.csv", r"^decision_timing\.csv$", ("estimate_s", "search_s", "input_s")),
    ("cycle_end_timing.csv", r"^cycle_end_timing\.csv$", ("input_s", "estimate_s")),
    ("block_timing.csv", r"^block_timing\.csv$", ("wall_s", "slowest_s")),
)

const EXCLUSION_RULES = (
    "$PROVENANCE_FILE: every key except $(join(PROVENANCE_COMPARED, ", ")) (commit, tree state, Manifest hash, host, " *
        "hardware, threads, job variables, start and end times, peak memory)",
    "$LOAD_TIMING_FILE: keys $(join(LOAD_TIMING_EXCLUDED, ", "))",
    ("$file: columns $(join(columns, ", "))" for (file, _, columns) in CLOCK_COLUMN_RULES)...,
    "the name of each run directory (its start time and short commit); runs are paired by script and config",
)

const USAGE = "usage: julia --project tools/frozen_path_check.jl [--dry-run] [--strict] [--keep] <commit A> [<commit B>]"

"""
    whole_file(bytes::AbstractVector{UInt8}) -> NamedTuple{(:content, :excluded), Tuple{Vector{UInt8}, Vector{String}}}

The comparable form of a file that is compared whole: its bytes, nothing excluded.
"""
whole_file(bytes::AbstractVector{UInt8}) = (content = Vector{UInt8}(bytes), excluded = String[])

"""
    toml_selection(bytes::AbstractVector{UInt8}, keep::Function) -> NamedTuple{(:content, :excluded), Tuple{Vector{UInt8}, Vector{String}}}

The comparable form of a TOML file: its top-level keys `k` with `keep(k)`, printed again
with sorted keys, and the other keys as `excluded`. A file that does not parse is
compared whole.
"""
function toml_selection(bytes::AbstractVector{UInt8}, keep::Function)
    parsed = TOML.tryparse(String(copy(bytes)))
    parsed isa TOML.ParserError && return whole_file(bytes)
    kept = Dict{String, Any}(key => value for (key, value) in parsed if keep(key))
    excluded = sort!(["key $key" for key in keys(parsed) if !keep(key)])
    content = Vector{UInt8}(codeunits(sprint(io -> TOML.print(io, kept; sorted = true))))
    return (; content, excluded)
end

"""
    csv_without_columns(bytes::AbstractVector{UInt8}, columns::Tuple{Vararg{AbstractString}}) -> NamedTuple{(:content, :excluded), Tuple{Vector{UInt8}, Vector{String}}}

The comparable form of a comma-separated file with a header line: every line without
the fields of the named `columns`, and the columns that were found as `excluded`. A file
with a line whose field count differs from the header's is compared whole.
"""
function csv_without_columns(bytes::AbstractVector{UInt8}, columns::Tuple{Vararg{AbstractString}})
    lines = split(String(copy(bytes)), '\n')
    header = split(first(lines), ',')
    dropped = findall(name -> strip(name) in columns, header)
    kept = setdiff(eachindex(header), dropped)
    out = String[]
    for line in lines
        if isempty(line)
            push!(out, "")
            continue
        end
        fields = split(line, ',')
        length(fields) == length(header) || return whole_file(bytes)
        push!(out, join(fields[kept], ','))
    end
    excluded = ["column $(strip(header[index]))" for index in dropped]
    return (content = Vector{UInt8}(codeunits(join(out, '\n'))), excluded = excluded)
end

"""
    comparable_content(file::AbstractString, bytes::AbstractVector{UInt8}) -> NamedTuple{(:content, :excluded), Tuple{Vector{UInt8}, Vector{String}}}

What is compared of the file named `file` with the given `bytes`, and what is excluded
from it as times or provenance: for `provenance.toml` the keys `PROVENANCE_COMPARED`
only, for `load_timing.toml` every key but `LOAD_TIMING_EXCLUDED`, for a file that a
rule of `CLOCK_COLUMN_RULES` names every column but that rule's, and for any other file
all of its bytes.
"""
function comparable_content(file::AbstractString, bytes::AbstractVector{UInt8})
    name = basename(file)
    name == PROVENANCE_FILE && return toml_selection(bytes, in(PROVENANCE_COMPARED))
    name == LOAD_TIMING_FILE && return toml_selection(bytes, !in(LOAD_TIMING_EXCLUDED))
    for (_, pattern, columns) in CLOCK_COLUMN_RULES
        occursin(pattern, name) && return csv_without_columns(bytes, columns)
    end
    return whole_file(bytes)
end

"""
    first_difference(a::AbstractVector{UInt8}, b::AbstractVector{UInt8}) -> Union{Nothing, String}

`nothing` if `a` and `b` are the same bytes; otherwise where they first differ: the byte
offset (from 1), its line, and both lengths.
"""
function first_difference(a::AbstractVector{UInt8}, b::AbstractVector{UInt8})
    a == b && return nothing
    shared = min(length(a), length(b))
    offset = something(findfirst(index -> a[index] != b[index], 1:shared), shared + 1)
    line = count(==(UInt8('\n')), view(a, 1:min(offset - 1, length(a)))) + 1
    return "first difference at byte $offset (line $line); $(length(a)) and $(length(b)) bytes compared"
end

"""
    directory_files(directory::AbstractString) -> Vector{String}

Every file under `directory`, by its path relative to it, sorted; empty if the directory
does not exist.
"""
function directory_files(directory::AbstractString)
    files = String[]
    isdir(directory) || return files
    for (path, _, names) in walkdir(directory), name in names
        push!(files, relpath(joinpath(path, name), directory))
    end
    return sort!(files)
end

"""
    compare_directories(a::AbstractString, b::AbstractString; rule::Function = comparable_content) -> NamedTuple

Compare every file under the directories `a` and `b`. A file present in both is compared
byte for byte after `rule(file, bytes)` has taken out what is excluded. Returns
`identical` (files), `different` (file => where), `only_a` and `only_b` (files present on
one side only, never dropped silently) and `excluded` (file => what was excluded from it
on either side).
"""
function compare_directories(a::AbstractString, b::AbstractString; rule::Function = comparable_content)
    files_a, files_b = directory_files(a), directory_files(b)
    identical, different = String[], Pair{String, String}[]
    excluded = Pair{String, Vector{String}}[]
    for file in intersect(files_a, files_b)
        side_a = rule(file, read(joinpath(a, file)))
        side_b = rule(file, read(joinpath(b, file)))
        left_out = union(side_a.excluded, side_b.excluded)
        isempty(left_out) || push!(excluded, file => left_out)
        difference = first_difference(side_a.content, side_b.content)
        difference === nothing ? push!(identical, file) : push!(different, file => difference)
    end
    return (; identical, different, only_a = setdiff(files_a, files_b), only_b = setdiff(files_b, files_a), excluded)
end

"""
    comparison_differs(comparison::NamedTuple; strict::Bool = false) -> Bool

Whether a result of `compare_directories` counts as a difference: any file that differs,
and with `strict` also any file present on one side only.
"""
function comparison_differs(comparison::NamedTuple; strict::Bool = false)
    return !isempty(comparison.different) || (strict && !(isempty(comparison.only_a) && isempty(comparison.only_b)))
end

"""
    print_comparison(io::IO, title::AbstractString, comparison::NamedTuple) -> Nothing

Print a result of `compare_directories` under `title`: each file with its verdict and
what was excluded from it.
"""
function print_comparison(io::IO, title::AbstractString, comparison::NamedTuple)
    counts = "$(length(comparison.identical)) identical, $(length(comparison.different)) different, " *
        "$(length(comparison.only_a)) only at A, $(length(comparison.only_b)) only at B"
    println(io, title, ": ", counts)
    excluded = Dict(comparison.excluded)
    for file in comparison.identical
        haskey(excluded, file) && println(io, "  identical  ", file, "  (excluded: ", join(excluded[file], ", "), ")")
    end
    for (file, where_) in comparison.different
        note = haskey(excluded, file) ? "  (excluded: $(join(excluded[file], ", ")))" : ""
        println(io, "  DIFFERENT  ", file, ": ", where_, note)
    end
    foreach(file -> println(io, "  ONLY AT A  ", file), comparison.only_a)
    foreach(file -> println(io, "  ONLY AT B  ", file), comparison.only_b)
    return nothing
end

"""
    smoke_configs(files::AbstractVector{<:AbstractString}, script::AbstractString) -> Vector{String}

The smoke configs of experiment `script` (a stem such as `"cycle"`) among the repository
paths `files`: `experiments/configs/<script>_smoke.toml` and
`experiments/configs/<script>_<words>_smoke.toml`, sorted. A config whose name also
starts with that of a longer script among `files` (`experiments/<script>_<words>.jl`,
such as `mpc_training_report` for `mpc_training`) is that script's, not this one's.
"""
function smoke_configs(files::AbstractVector{<:AbstractString}, script::AbstractString)
    pattern = Regex("^experiments/configs/\\Q$script\\E(_[A-Za-z0-9]+)*_smoke\\.toml\$")
    longer = [
        chopsuffix(chopprefix(file, "experiments/"), ".jl") for file in files
            if occursin(Regex("^experiments/\\Q$(script)_\\E[A-Za-z0-9_]+\\.jl\$"), file)
    ]
    owned = (file::AbstractString) -> !any(other -> startswith(basename(file), other * "_"), longer)
    return sort!(String[file for file in files if occursin(pattern, file) && owned(file)])
end

"""
    smoke_plan(files_a::AbstractVector{<:AbstractString}, files_b::AbstractVector{<:AbstractString}; scripts::Tuple{Vararg{AbstractString}} = SCRIPTS) -> NamedTuple

What to run, from the repository paths at commits A and B: `runs`, one `(script, config)`
of repository paths per smoke config present at both commits of a script present at
both; `only_a` and `only_b`, the scripts and smoke configs present at one commit only;
and `absent`, the scripts neither commit has.
"""
function smoke_plan(
        files_a::AbstractVector{<:AbstractString}, files_b::AbstractVector{<:AbstractString};
        scripts::Tuple{Vararg{AbstractString}} = SCRIPTS,
    )
    runs = NamedTuple{(:script, :config), Tuple{String, String}}[]
    only_a, only_b, absent = String[], String[], String[]
    for script in scripts
        path = "experiments/$script.jl"
        in_a, in_b = path in files_a, path in files_b
        in_a || in_b || (push!(absent, path); continue)
        configs_a, configs_b = smoke_configs(files_a, script), smoke_configs(files_b, script)
        if in_a && in_b
            append!(runs, [(script = path, config = config) for config in intersect(configs_a, configs_b)])
            append!(only_a, setdiff(configs_a, configs_b))
            append!(only_b, setdiff(configs_b, configs_a))
        else
            in_a ? append!(only_a, [path; configs_a]) : append!(only_b, [path; configs_b])
        end
    end
    return (; runs, only_a, only_b, absent)
end

"""
    parameter_lines(prefix::AbstractString, value::Any) -> Vector{String}

One line `<prefix>.<field>... = <repr>` per leaf of `value`, descending through the
fields of structs; numbers, strings, symbols, tuples, named tuples and arrays are
leaves. `repr` of a `Float64` is its shortest round-trip form, so two values give the
same line exactly when they are the same number.
"""
function parameter_lines(prefix::AbstractString, value::Any)
    leaf = value isa Union{Number, AbstractString, Symbol, Tuple, NamedTuple, AbstractArray, Nothing} ||
        fieldcount(typeof(value)) == 0
    leaf && return ["$prefix = $(repr(value))"]
    lines = String[]
    for name in fieldnames(typeof(value))
        append!(lines, parameter_lines("$prefix.$name", getfield(value, name)))
    end
    return lines
end

"""
    parameter_record(common::Module, config::AbstractDict) -> String

The parameters and the provenance departures record a run of `config` would have, as
text: the type of the parameters and one line per field after the config's departures
(`case_parameters`, `config_departures` of the module `common`, which has
experiments/common/haghpanah2013.jl included, and the package's `apply_departures`),
then the `departures` array as `start_run` writes it into `provenance.toml`
(`departure_tables`, TOML with sorted keys). Nothing is simulated. The `[case]` entry
`reference_file` of the x2b, x2c and x2d configs, a path that `case_parameters` does not
know, is left out; what those scripts derive beyond the stated inputs with the config's
departures is not in the record.
"""
function parameter_record(common::Module, config::AbstractDict)
    package = Base.invokelatest(getfield, common, :CCAM)
    case = get(config, "case", nothing)
    if case isa AbstractDict && haskey(case, "reference_file")
        stated = Dict{String, Any}(key => value for (key, value) in case if key != "reference_file")
        config = merge(Dict{String, Any}(config), Dict{String, Any}("case" => stated))
    end
    p, departures = latest_call(
        package, :apply_departures, latest_call(common, :case_parameters, config), latest_call(common, :config_departures, config),
    )
    return record_text(package, p, departures)
end

"""
    latest_call(owner::Module, name::Symbol, args::Any...) -> Any

The function `name` of the module `owner` called with `args`, both in the latest world (the
modules are built by `Base.include` at run time).
"""
latest_call(owner::Module, name::Symbol, args::Any...) = Base.invokelatest(Base.invokelatest(getfield, owner, name), args...)

"""
    record_text(package::Module, p::Any, departures::AbstractVector) -> String

The record of the parameters `p` and their `departures`: the type of `p`, one line per
field (`parameter_lines`), a blank line, and the `departures` array as `start_run` writes it
into `provenance.toml` (`departure_tables` of `package`, TOML with sorted keys).
"""
function record_text(package::Module, p::Any, departures::AbstractVector)
    record = Dict{String, Any}("departures" => latest_call(package, :departure_tables, departures))
    lines = ["type = $(typeof(p))"; parameter_lines("parameters", p); ""; sprint(io -> TOML.print(io, record; sorted = true))]
    return join(lines, '\n')
end

"""
    steady_record(common::Module, steady::Module, config::AbstractDict) -> String

The record of a config of experiments/input_authority_steady.jl (`[case]` with `nominal`,
the nominal-point snapshot), as that script reads it: `steady_settings(config)` of the
module `steady`, which has the script included, gives the nominal point `p_nom` and its
departures `applied`, which the script passes to `start_run`; their `record_text`, in the
format of `parameter_record`. The script's own checks apply, so a config it refuses gets
an error record.
"""
function steady_record(common::Module, steady::Module, config::AbstractDict)
    settings = latest_call(steady, :steady_settings, config)
    return record_text(Base.invokelatest(getfield, common, :CCAM), settings.p_nom, settings.applied)
end

"""
    config_record(common::Module, config::AbstractDict; steady::Function = () -> error("no steady script")) -> String

The record of a parsed `config` (`parameter_record`). A config whose `[case]` has no
`P_L` and that has `[[rows]]` tables each with a `P_L` (the x2d configs, whose script
takes the Table 6 row from each `[[rows]]` entry) gives one `parameter_record` per row,
with that row's `P_L` put into `[case]`, each under a line naming the row. A config whose
`[case]` has `nominal` (experiments/input_authority_steady.jl) gives `steady_record` with
the module `steady()` returns, the script included; `steady` is called only for such a
config.
"""
function config_record(common::Module, config::AbstractDict; steady::Function = () -> error("no steady script"))
    case, rows = get(config, "case", nothing), get(config, "rows", nothing)
    (case isa AbstractDict && haskey(case, "nominal")) && return steady_record(common, steady(), config)
    per_row = case isa AbstractDict && !haskey(case, "P_L") && rows isa AbstractVector && !isempty(rows) &&
        all(row -> row isa AbstractDict && haskey(row, "P_L"), rows)
    per_row || return parameter_record(common, config)
    parts = map(enumerate(rows)) do (index, row)
        with_row = merge(Dict{String, Any}(case), Dict{String, Any}("P_L" => row["P_L"]))
        record = parameter_record(common, merge(Dict{String, Any}(config), Dict{String, Any}("case" => with_row)))
        "# [[rows]] $index: [case] P_L = $(repr(row["P_L"]))\n" * record
    end
    return join(parts, '\n')
end

"""
    error_text(caught::Any, tree::AbstractString) -> String

The message of the exception `caught` with the path of `tree` (as given, absolute and
resolved) replaced by `<tree>`, so that the same error in two trees is the same text.
"""
function error_text(caught::Any, tree::AbstractString)
    text = sprint(showerror, caught)
    prefixes = unique!([ispath(tree) ? realpath(tree) : abspath(tree), abspath(tree), String(tree)])
    for prefix in sort!(prefixes; by = length, rev = true)
        text = replace(text, prefix => "<tree>")
    end
    return text
end

"""
    dump_parameters(tree::AbstractString, out::AbstractString) -> Int

For every `.toml` under `tree`/experiments/configs with a `[case]` table, write
`config_record` to `out`/<config path>.txt. A config that does not parse or whose record
throws gets the record `error = <message>` and a line `<config path>: error = <message>`
in `out`/_errors.txt (`error_text`, so without the location of `tree`); `check` reports
each as NOT CHECKED. The configs without a `[case]` table are listed in
`out`/_without_case.txt. Runs in the environment of `tree` (`--project=<tree>`), whose
experiments/common/haghpanah2013.jl it includes, and, on the first config whose `[case]`
has `nominal`, its experiments/input_authority_steady.jl (`STEADY_SCRIPT`, `config_record`).
Returns the number of records written, error records included.
"""
function dump_parameters(tree::AbstractString, out::AbstractString)
    common = Module(:frozen_path_common)
    Base.include(common, joinpath(tree, "experiments", "common", "haghpanah2013.jl"))
    loaded = Ref{Union{Nothing, Module}}(nothing)
    steady = () -> begin
        if loaded[] === nothing
            module_ = Module(:frozen_path_steady)
            Base.include(module_, joinpath(tree, STEADY_SCRIPT))
            loaded[] = module_
        end
        loaded[]
    end
    configs = joinpath(tree, "experiments", "configs")
    without_case, errors, written = String[], String[], 0
    for file in directory_files(configs)
        endswith(file, ".toml") || continue
        parsed = TOML.tryparsefile(joinpath(configs, file))
        if !(parsed isa TOML.ParserError) && !(get(parsed, "case", nothing) isa AbstractDict)
            push!(without_case, file)
            continue
        end
        record = try
            parsed isa TOML.ParserError ? throw(parsed) : config_record(common, parsed; steady)
        catch caught
            caught isa InterruptException && rethrow()
            message = "error = $(repr(error_text(caught, tree)))"
            push!(errors, "$file: $message")
            message * "\n"
        end
        path = joinpath(out, file * ".txt")
        mkpath(dirname(path))
        write(path, record)
        written += 1
    end
    mkpath(out)
    write(joinpath(out, WITHOUT_CASE_FILE), join(without_case, '\n') * "\n")
    write(joinpath(out, ERRORS_FILE), join(errors, '\n') * "\n")
    return written
end

"""
    error_configs(parameters::AbstractString) -> Vector{Pair{String, String}}

The configs whose record is an error, from `parameters`/_errors.txt as `dump_parameters`
wrote it: config path => `error = <message>`. Empty if there is no such file.
"""
function error_configs(parameters::AbstractString)
    path = joinpath(parameters, ERRORS_FILE)
    isfile(path) || return Pair{String, String}[]
    found = Pair{String, String}[]
    for line in eachline(path)
        parts = split(line, ": "; limit = 2)
        length(parts) == 2 && push!(found, String(parts[1]) => String(parts[2]))
    end
    return found
end

"""
    isolated(command::Cmd, variables::Pair{<:AbstractString}...) -> Cmd

`command` with the variables `GIT_VARIABLES_UNSET` removed from its environment,
`GIT_OPTIONAL_LOCKS=0` (a read never takes a lock in a repository) and the given
`variables` set (`=> nothing` removes one).
"""
function isolated(command::Cmd, variables::Pair{<:AbstractString}...)
    unset = (name => nothing for name in GIT_VARIABLES_UNSET)
    return addenv(command, unset..., "GIT_OPTIONAL_LOCKS" => "0", variables...)
end

"""
    git_text(repository::AbstractString, args::AbstractVector{<:AbstractString}) -> String

Standard output of `git -C repository args...` without the trailing newline, in the
environment of `isolated`. Throws an `ErrorException` that holds the git arguments and
git's own error text, and nothing of the process environment, if git exits with an error.
"""
function git_text(repository::AbstractString, args::AbstractVector{<:AbstractString})
    output, errors = IOBuffer(), IOBuffer()
    process = run(pipeline(ignorestatus(isolated(`git -C $repository $args`)); stdout = output, stderr = errors))
    success(process) ||
        error("`git $(join(args, ' '))` failed in $(repr(repository)): $(strip(String(take!(errors))))")
    return String(chomp(String(take!(output))))
end

"""
    resolve_commit(repository::AbstractString, name::AbstractString) -> Union{String, Nothing}

The full hash of the commit `name` in `repository`, or `nothing` if git does not resolve
it to a commit.
"""
function resolve_commit(repository::AbstractString, name::AbstractString)
    try
        return git_text(repository, ["rev-parse", "--verify", name * "^{commit}"])
    catch caught
        caught isa ErrorException || rethrow()
        return nothing
    end
end

"""
    commit_files(repository::AbstractString, commit::AbstractString) -> Vector{String}

The paths under experiments/ that `commit` holds.
"""
function commit_files(repository::AbstractString, commit::AbstractString)
    return String.(split(git_text(repository, ["ls-tree", "-r", "--name-only", commit, "--", "experiments"]), '\n'; keepempty = false))
end

"""
    run_logged(command::Cmd, log::AbstractString) -> Int

Run `command` with its standard output and error written to the file `log`; return its
exit code.
"""
function run_logged(command::Cmd, log::AbstractString)
    process = open(log, "w") do io
        run(pipeline(ignorestatus(command); stdout = io, stderr = io))
    end
    return process.exitcode
end

"""
    julia_command(tree::AbstractString, threads::Integer) -> Cmd

This process's Julia (`Base.julia_cmd()`) without a startup file, in the project of
`tree`, with `threads` Julia threads: the start of every child command, as
experiments/launch.jl builds a member's.
"""
function julia_command(tree::AbstractString, threads::Integer)
    return `$(Base.julia_cmd()) --startup-file=no --project=$tree --threads=$threads`
end

"""
    unpack_commit(repository::AbstractString, commit::AbstractString, tree::AbstractString) -> String

Unpack `commit` of `repository` into the new directory `tree` with `git archive`, and
make `tree` a git repository of its own with that one tree committed, because `start_run`
refuses to start without a commit to record. The repository `repository` is only read:
every git command runs in the environment of `isolated`, and those of the new repository
name it with `--git-dir` and `--work-tree` as well, so that none can act on a repository
the environment names. Returns `tree`.
"""
function unpack_commit(repository::AbstractString, commit::AbstractString, tree::AbstractString)
    mkpath(tree)
    archive = rstrip(tree, '/') * ".tar"
    git_text(repository, ["archive", "--format=tar", "--output=$archive", commit])
    run(`tar -x -f $archive -C $tree`)
    rm(archive)
    own = ["--git-dir=$(joinpath(tree, ".git"))", "--work-tree=$tree"]
    identity = ["-c", "user.name=frozen_path_check", "-c", "user.email=frozen_path_check@localhost"]
    quiet = ["-c", "commit.gpgsign=false", "-c", "core.hooksPath=/dev/null", "-c", "advice.detachedHead=false"]
    git_text(tree, [own; "init"; "--quiet"])
    git_text(tree, [own; "add"; "--all"])
    git_text(tree, [own; identity; quiet; "commit"; "--quiet"; "--message"; "frozen_path_check: tree of $commit"])
    return tree
end

"""
    prepare_tree(repository::AbstractString, commit::AbstractString, side::AbstractString) -> NamedTuple

Unpack `commit` into `side`/tree, install what its Manifest.toml names
(`Pkg.instantiate()` in the tree's project, automatic precompilation off), check that
the tree's Manifest.toml is still the commit's, and write the PI38 records to
`side`/parameters with `dump_parameters` in a process of the tree's environment, which
is also the process that precompiles the tree's copy of the package. Both child
processes run in the environment of `isolated`. Returns `tree`, `parameters` and
`problems`, one message per step that failed.
"""
function prepare_tree(repository::AbstractString, commit::AbstractString, side::AbstractString)
    tree, parameters, problems = joinpath(side, "tree"), joinpath(side, "parameters"), String[]
    unpack_commit(repository, commit, tree)
    manifest = read(joinpath(tree, "Manifest.toml"))
    log = joinpath(side, "instantiate.log")
    instantiate = isolated(`$(julia_command(tree, 1)) -e "using Pkg; Pkg.instantiate()"`, "JULIA_PKG_PRECOMPILE_AUTO" => "0")
    run_logged(instantiate, log) == 0 || push!(problems, "Pkg.instantiate failed in the tree of $commit, see $log")
    read(joinpath(tree, "Manifest.toml")) == manifest ||
        push!(problems, "Pkg.instantiate changed the Manifest.toml of the tree of $commit")
    log = joinpath(side, "parameters.log")
    dump = isolated(`$(julia_command(tree, 1)) $(@__FILE__) --dump-parameters $tree $parameters`)
    run_logged(dump, log) == 0 || push!(problems, "the parameter records failed in the tree of $commit, see $log")
    return (; tree, parameters, problems)
end

"""
    smoke_command(tree::AbstractString, script::AbstractString, config::AbstractString, root::AbstractString) -> Cmd

The command that runs `script` with `config` (paths relative to `tree`) in the tree's
project, as experiments/launch.jl starts a member: the config's `[execution]`
`julia_threads` as `--threads` and `blas_threads` as `OPENBLAS_NUM_THREADS` (1 each if
the config has none), `RESULTS_ROOT=root`, the environment of `isolated`
(`GIT_OPTIONAL_LOCKS=0`, no `GIT_DIR` and the like, so that `start_run` reads the tree's
own repository), and no run label or batch name.
"""
function smoke_command(tree::AbstractString, script::AbstractString, config::AbstractString, root::AbstractString)
    execution = get(TOML.parsefile(joinpath(tree, config)), "execution", Dict{String, Any}())
    threads, blas = get(execution, "julia_threads", 1), get(execution, "blas_threads", 1)
    command = `$(julia_command(tree, threads)) $(joinpath(tree, script)) $(joinpath(tree, config))`
    return isolated(
        setenv(command; dir = tree),
        "RESULTS_ROOT" => root, "OPENBLAS_NUM_THREADS" => string(blas), "CCAM_RUN_LABEL" => nothing, "CCAM_BATCH" => nothing,
    )
end

"""
    smoke_run(tree::AbstractString, script::AbstractString, config::AbstractString, side::AbstractString) -> NamedTuple

Run `script` with `config` in `tree`, with a new results root under `side`/runs and its
output in a log beside it. Returns `directory` (the run directory, or `nothing` unless
the results root holds exactly one), `exitcode` and `log`.
"""
function smoke_run(tree::AbstractString, script::AbstractString, config::AbstractString, side::AbstractString)
    name = splitext(basename(config))[1]
    root = joinpath(side, "runs", name)
    mkpath(root)
    log = joinpath(side, "runs", name * ".log")
    exitcode = run_logged(smoke_command(tree, script, config, root), log)
    entries = readdir(root; join = true)
    return (; directory = length(entries) == 1 ? only(entries) : nothing, exitcode, log)
end

"""
    parse_arguments(args::AbstractVector{<:AbstractString}) -> NamedTuple

The options of the command line: `dry_run`, `strict`, `keep`, and the commits `a` and
`b` as given (`b` is `"HEAD"` when only one is named). Throws an `ArgumentError` for an
unknown option or a wrong number of commits.
"""
function parse_arguments(args::AbstractVector{<:AbstractString})
    flags = ("--dry-run", "--strict", "--keep")
    unknown = [arg for arg in args if startswith(arg, "-") && !(arg in flags)]
    isempty(unknown) || throw(ArgumentError("unknown option $(join(unknown, ", "))"))
    commits = [arg for arg in args if !startswith(arg, "-")]
    length(commits) in (1, 2) || throw(ArgumentError("one or two commits are needed, got $(length(commits))"))
    return (;
        dry_run = "--dry-run" in args, strict = "--strict" in args, keep = "--keep" in args,
        a = String(commits[1]), b = length(commits) == 2 ? String(commits[2]) : "HEAD",
    )
end

"""
    uncovered_scripts(plan::NamedTuple; required::Tuple{Vararg{AbstractString}} = REQUIRED_SCRIPTS) -> Vector{String}

The `required` scripts, as repository paths, that have no smoke run in `plan.runs`
(`smoke_plan`): the check cannot pass without one of each.
"""
function uncovered_scripts(plan::NamedTuple; required::Tuple{Vararg{AbstractString}} = REQUIRED_SCRIPTS)
    planned = [entry.script for entry in plan.runs]
    return String[path for path in ("experiments/$script.jl" for script in required) if !(path in planned)]
end

"""
    print_plan(io::IO, repository::AbstractString, commits::NamedTuple, plan::NamedTuple) -> Nothing

Print what is run and compared: both commits, whether their Manifest.toml is the same
file, the smoke runs, what is present at one commit only, and the exclusion rules.
"""
function print_plan(io::IO, repository::AbstractString, commits::NamedTuple, plan::NamedTuple)
    println(io, "Frozen-path check in ", repository)
    println(io, "  A = ", commits.a, "\n  B = ", commits.b)
    commits.a == commits.b && println(io, "  A and B are the same commit: this checks only that its outputs repeat")
    manifests = [git_text(repository, ["rev-parse", "$commit:Manifest.toml"]) for commit in commits]
    println(io, "  Manifest.toml: ", manifests[1] == manifests[2] ? "the same file at both" : "DIFFERS between A and B (each tree uses its own)")
    isempty(git_text(repository, ["status", "--porcelain"])) ||
        println(io, "  note: the working tree has uncommitted changes; commits are checked, not the working tree")
    println(io, "Parameters and departures record (PI38): every config under experiments/configs/ with a [case] table, at both commits, no simulation")
    println(io, "Smoke runs at both commits (", length(plan.runs), " each, one process per run):")
    foreach(entry -> println(io, "  julia --project=<tree> --threads=<julia_threads> ", entry.script, " ", entry.config), plan.runs)
    foreach(path -> println(io, "  ONLY AT A, not run: ", path), plan.only_a)
    foreach(path -> println(io, "  ONLY AT B, not run: ", path), plan.only_b)
    foreach(path -> println(io, "  at neither commit: ", path), plan.absent)
    foreach(path -> println(io, "  REQUIRED, but no smoke run at both commits: ", path), uncovered_scripts(plan))
    println(io, "Compared: every file of each pair of run directories, byte for byte, except")
    foreach(rule -> println(io, "  - ", rule), EXCLUSION_RULES)
    return nothing
end

"""
    result_line(failed::Bool, counts::NamedTuple) -> String

The last line of the report from `failed` and the `counts` of what was compared: `runs`
(pairs of run directories), `records` (parameter records that are not errors),
`one_sided` (scripts and configs at one commit only, each counted once) and
`one_sided_files` (output files of compared runs at one commit only).
"""
function result_line(failed::Bool, counts::NamedTuple)
    compared = "$(counts.runs) runs and $(counts.records) records"
    left_out = String[]
    counts.one_sided > 0 && push!(left_out, "$(counts.one_sided) configs/scripts at one commit only were not compared")
    counts.one_sided_files > 0 && push!(left_out, "$(counts.one_sided_files) output files at one commit only were not compared")
    rest = isempty(left_out) ? "" : "; " * join(left_out, "; ")
    failed && return "RESULT: DIFFERENT (or a step failed); $compared compared" * rest
    return (isempty(left_out) ? "RESULT: identical on the frozen path in " : "RESULT: identical in ") * compared * rest
end

"""
    check(io::IO, repository::AbstractString, options::NamedTuple) -> Int

The check itself for parsed `options` (`parse_arguments`), reported on `io`: resolve the
commits, print the plan and, unless `dry_run`, prepare both trees, compare their
parameter records, run and compare the smoke runs. Returns the exit status: 2 if a commit
does not resolve; 0 if nothing differs and every step was done; 1 otherwise. Steps that
fail: one of `prepare_tree`; a config whose record is an error at either commit; no
parameter record compared; a smoke run that exits with an error, leaves no run directory
or shares no output file with its counterpart; and a script of `REQUIRED_SCRIPTS` without
a compared smoke run (also in a dry run, from the plan).
"""
function check(io::IO, repository::AbstractString, options::NamedTuple)
    resolved = [resolve_commit(repository, name) for name in (options.a, options.b)]
    for (name, commit) in zip((options.a, options.b), resolved)
        commit === nothing && println(io, "cannot resolve commit ", name)
    end
    if any(isnothing, resolved)
        println(io, USAGE)
        return 2
    end
    commits = (a = resolved[1], b = resolved[2])
    plan = smoke_plan(commit_files(repository, commits.a), commit_files(repository, commits.b))
    print_plan(io, repository, commits, plan)
    if options.dry_run
        println(io, "Dry run: nothing was unpacked, run or compared.")
        return isempty(uncovered_scripts(plan)) ? 0 : 1
    end

    work = mktempdir(; prefix = "frozen_path_check_", cleanup = !options.keep)
    options.keep && println(io, "Kept: ", work)
    problems = String[]
    sides = map(("A" => commits.a, "B" => commits.b)) do (label, commit)
        println(io, "Preparing the tree of ", label, " ...")
        side = prepare_tree(repository, commit, joinpath(work, label))
        append!(problems, side.problems)
        side
    end

    parameters = compare_directories(sides[1].parameters, sides[2].parameters; rule = (file, bytes) -> whole_file(bytes))
    print_comparison(io, "Parameters and departures record of every config with [case] (PI38)", parameters)
    differs = comparison_differs(parameters; strict = options.strict)
    not_checked = String[]
    for (label, side) in zip(("A", "B"), sides), (config, message) in error_configs(side.parameters)
        println(io, "  NOT CHECKED at ", label, "  ", config, ": ", message)
        push!(not_checked, config)
    end
    unique!(not_checked)
    isempty(not_checked) ||
        push!(problems, "$(length(not_checked)) config(s) gave no parameter record (NOT CHECKED above): their parameters and departures were not compared")
    lists = (WITHOUT_CASE_FILE, ERRORS_FILE)
    records = count(file -> !(file in lists) && !(chopsuffix(file, ".txt") in not_checked), [parameters.identical; first.(parameters.different)])
    records == 0 && push!(problems, "no parameter record was compared")
    lone_records = [file for file in [parameters.only_a; parameters.only_b] if !(file in lists)]
    one_sided = length(union(plan.only_a, plan.only_b, ["experiments/configs/" * chopsuffix(file, ".txt") for file in lone_records]))

    compared_scripts, one_sided_files = String[], 0
    for entry in plan.runs
        println(io, "Running ", entry.script, " ", entry.config, " ...")
        runs = [smoke_run(side.tree, entry.script, entry.config, dirname(side.tree)) for side in sides]
        for (label, run) in zip(("A", "B"), runs)
            (run.exitcode == 0 && run.directory !== nothing) && continue
            push!(problems, "$(entry.script) $(entry.config) at $label: exit code $(run.exitcode), see $(run.log)")
            options.keep || println(io, read(run.log, String))
        end
        any(run -> run.directory === nothing, runs) && continue
        comparison = compare_directories(runs[1].directory, runs[2].directory)
        print_comparison(io, "$(entry.script) $(entry.config)", comparison)
        differs |= comparison_differs(comparison; strict = options.strict)
        one_sided_files += length(comparison.only_a) + length(comparison.only_b)
        if isempty(comparison.identical) && isempty(comparison.different)
            push!(problems, "$(entry.script) $(entry.config): no output file is present at both commits")
        else
            push!(compared_scripts, entry.script)
        end
    end
    for path in ("experiments/$script.jl" for script in REQUIRED_SCRIPTS)
        path in compared_scripts || push!(problems, "no smoke run of $path was compared")
    end

    foreach(problem -> println(io, "FAILED: ", problem), problems)
    failed = differs || !isempty(problems) || (options.strict && one_sided > 0)
    println(io, result_line(failed, (; runs = length(compared_scripts), records, one_sided, one_sided_files)))
    return failed ? 1 : 0
end

"""
    main(args::AbstractVector{<:AbstractString}) -> Int

Run the tool with the command-line `args` on the repository that holds this file and
return its exit status. `--dump-parameters <tree> <out>` is the internal mode
`prepare_tree` starts in each tree's environment.
"""
function main(args::AbstractVector{<:AbstractString})
    if length(args) == 3 && args[1] == "--dump-parameters"
        dump_parameters(args[2], args[3])
        return 0
    end
    options = try
        parse_arguments(args)
    catch caught
        caught isa ArgumentError || rethrow()
        println(stderr, caught.msg, "\n", USAGE)
        return 2
    end
    return check(stdout, dirname(@__DIR__), options)
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
