# The inputs of the PR 2 reports (docs/plans/mpc-official-runs.md, Secs. 3.5 and 3.7;
# amendments of 2026-12-19: "runs are found from batch IDs and member labels"): batches of
# both batch.toml schemas and their member runs, checked against their provenance; the
# steady row of a Newton route run; a quoting CSV writer and reader; and inputs.toml, the
# SHA-256 of each tracked file a report read. Loads neither Mocca nor any simulation code,
# so that a report that simulates nothing, and its fast-tier test, stay light.
# Base.include: the reports are included into a bare Module() by the tests.
using CO2CaptureAdsorptionModels: read_output
using SHA: sha256
using TOML: TOML

# The keys an array check copies from each member's provenance into its member table
# (experiments/array_check.jl `MEMBER_PROVENANCE`); where a member records one, the run's
# provenance must agree with it.
const MEMBER_PROVENANCE_KEYS = ("commit", "dirty", "on_origin_main", "end_time")

"""
    load_batch(root::AbstractString, batch_id::AbstractString) -> NamedTuple{(:id, :record, :members)}

The batch.toml of the run `batch_id` under the results root `root`, in either schema: an
array check's (experiments/array_check.jl: `failed`, `problems`, `resubmit`; members
with `commit`, `dirty`, `on_origin_main`, `end_time`, `index`, `label`,
`run_directory`) or a launcher batch's (experiments/launch.jl: `failed`, `problems`;
members with `exitcode`, `termsignal`, `timed_out`, `run_directory`). Returns the ID, the
parsed record and its member tables in file order. Refuses, naming the batch, a batch
that `failed`, has any `problems`, has a non-empty `resubmit` where the key exists, has
no members, or has a member without a `label` or `run_directory`, a member whose
`exitcode` or `termsignal` is not 0 or whose `timed_out` is not false where the key
exists (the launcher's `member_outcome!` rule), or a label that appears twice.

Ref: [mpc-official-runs plan, Sec. 3.5 and Sec. 3.7, amendments 2026-12-19]
"""
function load_batch(root::AbstractString, batch_id::AbstractString)
    (isempty(batch_id) || batch_id in (".", "..") || basename(batch_id) != batch_id || occursin('\\', batch_id)) &&
        throw(ArgumentError("batch ID $(repr(batch_id)) must be a run directory name, not a path"))
    path = joinpath(root, batch_id, "batch.toml")
    isfile(path) || throw(ArgumentError("batch $batch_id: no batch.toml at $path"))
    record = TOML.parsefile(path)
    get(record, "failed", nothing) === false ||
        throw(ArgumentError("batch $batch_id: failed = $(repr(get(record, "failed", nothing))), not false"))
    problems = get(record, "problems", nothing)
    (problems isa AbstractVector && isempty(problems)) ||
        throw(ArgumentError("batch $batch_id: problems = $(repr(problems)), not empty"))
    if haskey(record, "resubmit")
        resubmit = record["resubmit"]
        (resubmit isa AbstractVector && isempty(resubmit)) ||
            throw(ArgumentError("batch $batch_id: resubmit = $(repr(resubmit)), not empty"))
    end
    members = get(record, "members", nothing)
    (members isa AbstractVector && !isempty(members) && all(m -> m isa AbstractDict, members)) ||
        throw(ArgumentError("batch $batch_id: no [[members]] tables"))
    labels = String[]
    for (k, member) in enumerate(members)
        label = get(member, "label", nothing)
        label isa AbstractString || throw(ArgumentError("batch $batch_id: member $k has no label"))
        get(member, "run_directory", nothing) isa AbstractString ||
            throw(ArgumentError("batch $batch_id: member $label has no run_directory"))
        for key in ("exitcode", "termsignal")
            (haskey(member, key) && member[key] != 0) &&
                throw(ArgumentError("batch $batch_id: member $label has $key = $(repr(member[key])), not 0"))
        end
        (haskey(member, "timed_out") && member["timed_out"] !== false) &&
            throw(ArgumentError("batch $batch_id: member $label has timed_out = $(repr(member["timed_out"])), not false"))
        label in labels && throw(ArgumentError("batch $batch_id: the label $label appears more than once"))
        push!(labels, label)
    end
    return (; id = String(batch_id), record, members = Dict{String, Any}[Dict{String, Any}(m) for m in members])
end

"""
    batch_member(batch::NamedTuple, label::AbstractString) -> Dict{String, Any}

The member of `batch` (`load_batch`) whose label is `label`. The label is the batch
member's own, replicate suffix included (`"cell_y1_f1_p1-r1"`); this is the one label
rule of the reports, and a stem without its suffix is not found. Refuses, naming the
batch, a label no member has.
"""
function batch_member(batch::NamedTuple, label::AbstractString)
    for member in batch.members
        member["label"] == label && return member
    end
    throw(ArgumentError("batch $(batch.id): no member labelled $(repr(label))"))
end

"""
    member_directory(root::AbstractString, member::AbstractDict) -> String

The run directory of a batch `member` under the results root `root`:
`root/basename(run_directory)`, since an array member's `run_directory` is a path on the
cluster. Refuses a `run_directory` without a final name and a directory that does not
exist, naming the member.
"""
function member_directory(root::AbstractString, member::AbstractDict)
    name = basename(member["run_directory"])
    isempty(name) &&
        throw(ArgumentError("member $(member["label"]): run_directory $(repr(member["run_directory"])) names no directory"))
    directory = joinpath(root, name)
    isdir(directory) || throw(ArgumentError("member $(member["label"]): no run directory $directory"))
    return directory
end

"""
    check_member_run(batch::NamedTuple, member::AbstractDict, directory::AbstractString) -> Dict{String, Any}

The provenance record of the run `directory` of `member` of `batch`, checked: it has an
`end_time` (the run finished); its `run_label` is the member's label; each of `commit`,
`dirty`, `on_origin_main` and `end_time` that the member table records is the same in
the run's provenance (an array check copies them from it); the run's `commit` is the
batch's `commit` where the batch records one; and its `batch` is the batch's `batch`
where both record one. Refuses, naming the run and the field, otherwise.

Ref: [mpc-official-runs plan, Sec. 3.5 and Sec. 3.7, amendments 2026-12-19]
"""
function check_member_run(batch::NamedTuple, member::AbstractDict, directory::AbstractString)
    run_id = basename(directory)
    path = joinpath(directory, "provenance.toml")
    isfile(path) || throw(ArgumentError("run $run_id: no provenance.toml"))
    provenance = TOML.parsefile(path)
    haskey(provenance, "end_time") || throw(ArgumentError("run $run_id: provenance.toml has no end_time, so it did not finish"))
    label = get(provenance, "run_label", nothing)
    label == member["label"] ||
        throw(ArgumentError("run $run_id: run_label $(repr(label)), the batch $(batch.id) says $(repr(member["label"]))"))
    for key in MEMBER_PROVENANCE_KEYS
        haskey(member, key) || continue
        get(provenance, key, nothing) == member[key] || throw(
            ArgumentError("run $run_id: $key = $(repr(get(provenance, key, nothing))), the batch $(batch.id) says $(repr(member[key]))"),
        )
    end
    if haskey(batch.record, "commit")
        get(provenance, "commit", nothing) == batch.record["commit"] || throw(
            ArgumentError(
                "run $run_id: commit $(repr(get(provenance, "commit", nothing))) is not the batch $(batch.id)'s commit $(repr(batch.record["commit"]))",
            ),
        )
    end
    if haskey(batch.record, "batch") && haskey(provenance, "batch")
        provenance["batch"] == batch.record["batch"] || throw(
            ArgumentError("run $run_id: batch $(repr(provenance["batch"])), the batch.toml of $(batch.id) says $(repr(batch.record["batch"]))"),
        )
    end
    return provenance
end

"""
    batch_run(root::AbstractString, batch::NamedTuple, label::AbstractString) -> NamedTuple{(:label, :run_id, :directory, :provenance, :member)}

The run of the member labelled `label` of `batch` (`load_batch`) under the results root
`root`: `batch_member`, then `member_directory`, then `check_member_run`. Returns the
label, the run ID (the directory's name), the directory, its checked provenance and the
member table.
"""
function batch_run(root::AbstractString, batch::NamedTuple, label::AbstractString)
    member = batch_member(batch, label)
    directory = member_directory(root, member)
    provenance = check_member_run(batch, member, directory)
    return (; label = String(label), run_id = basename(directory), directory, provenance, member)
end

"""
    steady_row(directory::AbstractString; prefix::AbstractString = "") -> NamedTuple{(:row, :frozen)}

The steady-state row of the Newton route run in `directory` (files `<prefix>css.csv` and
`<prefix>performance.csv`, `prefix` `"iter<k>_"` for evaluation k of a bisection), by
column name as numbers (performance.csv's units: J kg⁻¹, mol m⁻³ s⁻¹, mol, J), with
`frozen`, the `frozen` field of css.csv's one `steady` row. The row is that of cycle 0,
Newton's steady cycle, unless the steps were frozen, then the last row, the last fallback
cycle: the rule of experiments/nominal_retune.jl's `performance_row` and
experiments/iso_purity_cell.jl's `steady_row`, which take `frozen` from the route rather
than from css.csv, where experiments/common/newton_route.jl records the same value.
Refuses an incomplete file (no final newline), a css.csv without exactly one `steady`
row or with `frozen` other than `true` or `false`, and, when not frozen, a performance.csv
without exactly one row of cycle 0.

Ref: [mpc-nominal-retune plan, "Pu(t) of one evaluation"; X1 error-budget plan, question 14 (b)]
"""
function steady_row(directory::AbstractString; prefix::AbstractString = "")
    css_path = joinpath(directory, prefix * "css.csv")
    performance_path = joinpath(directory, prefix * "performance.csv")
    steady = [row for row in read_table(css_path; complete = true) if row["phase"] == "steady"]
    length(steady) == 1 || throw(ArgumentError("$css_path has $(length(steady)) steady rows, not 1"))
    flag = only(steady)["frozen"]
    flag in ("true", "false") || throw(ArgumentError("$css_path: steady row has frozen = $(repr(flag)), not true or false"))
    frozen = flag == "true"
    rows = read_table(performance_path; complete = true)
    isempty(rows) && throw(ArgumentError("$performance_path has no rows"))
    if frozen
        row = last(rows)
    else
        zero = [r for r in rows if r["cycle"] == "0"]
        length(zero) == 1 || throw(ArgumentError("$performance_path has $(length(zero)) rows of cycle 0, not 1"))
        row = only(zero)
    end
    return (; row = Dict{String, Float64}(name => parse(Float64, field) for (name, field) in row), frozen)
end

"""
    csv_fields(line::AbstractString) -> Vector{String}

The fields of one CSV line: separated by commas outside double quotes; a quoted field
without its quotes, a doubled quote inside it read as one. `ArgumentError` for an
unterminated quote. The behaviour of experiments/closed_loop_report.jl's `csv_fields`.
"""
function csv_fields(line::AbstractString)
    fields, field = String[], IOBuffer()
    chars = collect(line)
    inside, k = false, 1
    while k <= length(chars)
        c = chars[k]
        if inside && c == '"'
            if k < length(chars) && chars[k + 1] == '"'
                write(field, '"')
                k += 1
            else
                inside = false
            end
        elseif inside
            write(field, c)
        elseif c == '"'
            inside = true
        elseif c == ','
            push!(fields, String(take!(field)))
        else
            write(field, c)
        end
        k += 1
    end
    inside && throw(ArgumentError("unterminated quoted field in the CSV line $(repr(line))"))
    push!(fields, String(take!(field)))
    return fields
end

"""
    csv_cell(value::Any) -> String

The text of one CSV cell: empty for `missing` or `nothing`, otherwise `string(value)`
(numbers in full precision), in double quotes with inner quotes doubled if it holds a
comma or a quote. The behaviour of experiments/closed_loop_report.jl's `csv_cell`.
"""
function csv_cell(value::Any)
    text = (value === missing || value === nothing) ? "" : string(value)
    return occursin(r"[,\"]", text) ? "\"" * replace(text, "\"" => "\"\"") * "\"" : text
end

"""
    csv_text(header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> String

Comma-separated text with the `header` line and one line per row (a collection of
cells, each written by `csv_cell`), every line ending in a newline. The behaviour of
experiments/closed_loop_report.jl's `csv_text`.
"""
csv_text(header::AbstractVector{<:AbstractString}, rows::AbstractVector) =
    join([join(header, ','); [join(csv_cell.(row), ',') for row in rows]] .* "\n")

"""
    read_table(path::AbstractString; complete::Bool = false) -> Vector{Dict{String, String}}

The rows of the CSV file at `path`, each by column name, as text: its complete lines only
(`read_output`), fields as `csv_fields` reads them; the behaviour of
experiments/closed_loop_report.jl's `read_table`. With `complete`, a file whose last line
has no newline is refused instead. `ArgumentError` naming the file and line for a row
with another number of fields than the header.
"""
function read_table(path::AbstractString; complete::Bool = false)
    isfile(path) || throw(ArgumentError("no file $path"))
    output = read_output(path)
    (complete && output.incomplete) && throw(ArgumentError("$path is incomplete: its last line has no newline"))
    lines = output.lines
    isempty(lines) && return Dict{String, String}[]
    header = csv_fields(first(lines))
    rows = Dict{String, String}[]
    for (n, line) in enumerate(lines[2:end])
        fields = csv_fields(line)
        length(fields) == length(header) ||
            throw(ArgumentError("$path line $(n + 1) has $(length(fields)) fields for $(length(header)) columns"))
        push!(rows, Dict{String, String}(zip(header, fields)))
    end
    return rows
end

"""
    file_sha256(path::AbstractString) -> String

The SHA-256 of the file at `path`, in hexadecimal.
"""
file_sha256(path::AbstractString) = bytes2hex(open(sha256, path))

"""
    tracked_file(repository::AbstractString, path::AbstractString) -> String

The absolute path of the file `path`, relative to `repository`, after checking that it
is inside `repository`, exists and is tracked by git there (`git ls-files
--error-unmatch`), so that its SHA-256 refers to a file of the run's commit (whose
provenance records whether the tree was dirty). Refuses, naming `path`, otherwise.
"""
function tracked_file(repository::AbstractString, path::AbstractString)
    isabspath(path) && throw(ArgumentError("input $(repr(path)) must be relative to the repository"))
    normalized = normpath(path)
    (normalized == ".." || startswith(normalized, "../") || startswith(normalized, "..\\")) &&
        throw(ArgumentError("input $(repr(path)) is outside the repository"))
    absolute = joinpath(repository, normalized)
    isfile(absolute) || throw(ArgumentError("input $(repr(path)): no file $absolute"))
    command = `git -C $repository ls-files --error-unmatch -- $normalized`
    success(pipeline(command; stdout = devnull, stderr = devnull)) ||
        throw(ArgumentError("input $(repr(path)) is not tracked by git in $repository"))
    return absolute
end

"""
    inputs_text(repository::AbstractString, paths::AbstractVector{<:AbstractString}; entries::AbstractDict = Dict{String, Any}()) -> String

The text of a report's inputs.toml: a comment line, the `entries` (run and batch IDs and
the values the report used, SI units in their names) at top level with sorted keys, and
one `[[files]]` table per tracked file read, in the order of `paths` (relative to
`repository`), with its `path` and `sha256` (`tracked_file`, `file_sha256`). Refuses a
path given twice and an entry named `files`.
"""
function inputs_text(
        repository::AbstractString, paths::AbstractVector{<:AbstractString};
        entries::AbstractDict = Dict{String, Any}(),
    )
    haskey(entries, "files") && throw(ArgumentError("the entry `files` is reserved for the tracked files of inputs.toml"))
    normalized = normpath.(paths)
    for path in normalized
        count(==(path), normalized) == 1 || throw(ArgumentError("input $(repr(path)) is given more than once"))
    end
    files = [
        Dict{String, Any}("path" => path, "sha256" => file_sha256(tracked_file(repository, path))) for path in normalized
    ]
    record = merge(Dict{String, Any}(entries), Dict{String, Any}("files" => files))
    body = sprint(io -> TOML.print(io, record; sorted = true))
    return "# The tracked files this report read, with their SHA-256, and the values it used.\n" * body
end
