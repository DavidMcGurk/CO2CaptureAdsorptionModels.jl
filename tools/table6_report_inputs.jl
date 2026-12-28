# Config tool of item 1's Table 6 report (docs/plans/mpc-official-runs.md Sec. 6.1; test list
# docs/plans/mpc-official-runs-tests.md, sections E and E2), in two steps, after the
# tools/iso_purity_configs.jl precedent:
#
# 1. `snapshot` reads, under a results root, the kept batches named in the design file
#    (tools/table6_report_design.toml), the member runs of the design's labels, the X1 runs
#    in the same positions (experiments/configs/x1_report.toml) and the identity rerun, and
#    writes the tracked snapshot `inputs` (tools/table6_report_inputs.toml): per run its ID,
#    provenance and the SHA-256 of its config, bytes and parsed; per batch its commit; and the
#    identity rerun's files and step counts. Nothing under the results root is written.
# 2. `configs` writes experiments/configs/table6_report.toml, never over an existing file,
#    from tracked files only: the design file, the snapshot, x1_report.toml and the launch
#    design (the plant pair).
#
# Generated files, never edited by hand:
#     julia --project tools/table6_report_inputs.jl snapshot tools/table6_report_design.toml results
#     julia --project tools/table6_report_inputs.jl configs tools/table6_report_design.toml experiments/configs/table6_report.toml
using SHA: sha256
using TOML: TOML

# load_batch, batch_run, read_table, file_sha256.
# Base.include: the tests include this file into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "..", "experiments", "common", "report_inputs.jl"))

const REPOSITORY = normpath(joinpath(@__DIR__, ".."))
const DESIGN_KEYS = (
    "inputs", "x1_report", "launch_design", "beside_reference_file", "x1_entries", "batches", "entries", "identity",
    "combined", "gap",
)
const BATCH_KEYS = ("batch", "committed")
const ENTRY_KEYS = ("kind", "name", "labels", "variable", "noise_set")
const ENTRY_KINDS = ("sequences", "tolerance_sets")
const IDENTITY_KEYS = ("batch", "label")
const COMBINED_KEYS = ("name", "space", "time", "time_fine")
const GAP_KEYS = ("point", "combined", "entries", "beside")
const BESIDE_KEYS = ("entry", "ids")
# The step columns of timing.csv that x1_report.jl reads (load_run); the wall-time columns are
# expected to differ between a run and its rerun.
const STEP_COLUMNS = ("index", "ministeps", "report_steps")
# The tables x1_report.toml's report methods live in, copied unchanged (T6-5 (b)).
const METHOD_TABLES = ("noise_floor", "peclet", "refinement")

"""
    repository_file(name::AbstractString) -> String

The path of `name`, relative to the repository root unless absolute.
"""
repository_file(name::AbstractString) = isabspath(name) ? name : joinpath(REPOSITORY, name)

"""
    parsed_sha256(path::AbstractString) -> String

The SHA-256 of the TOML file at `path` as parsed and printed with sorted keys, in
hexadecimal: equal for two files that differ only in comments, whitespace or key order, and
different for any change of a value, a key or a type.
"""
parsed_sha256(path::AbstractString) = bytes2hex(sha256(sprint(io -> TOML.print(io, TOML.parsefile(path); sorted = true))))

"""
    check_keys(table::AbstractDict, known::Tuple, what::AbstractString) -> Nothing

An `ArgumentError` naming the key and `what` for a key of `table` not in `known`.
"""
function check_keys(table::AbstractDict, known::Tuple, what::AbstractString)
    for key in keys(table)
        key in known || throw(ArgumentError("$what: unknown key $(repr(key)); known keys are $(join(known, ", "))"))
    end
    return nothing
end

"""
    tables(design::AbstractDict, key::AbstractString) -> Vector{Dict{String, Any}}

The array of tables `key` of the design, empty if absent; an `ArgumentError` if it is not
an array of tables.
"""
function tables(design::AbstractDict, key::AbstractString)
    value = get(design, key, Any[])
    (value isa AbstractVector && all(t -> t isa AbstractDict, value)) ||
        throw(ArgumentError("design: $key must be an array of tables, got $(repr(value))"))
    return Dict{String, Any}[Dict{String, Any}(t) for t in value]
end

"""
    table_named(tables::AbstractVector, name::AbstractString, what::AbstractString) -> Dict{String, Any}

The one table of `tables` whose `name` is `name`; an `ArgumentError` naming it and `what`
otherwise.
"""
function table_named(tables::AbstractVector, name::AbstractString, what::AbstractString)
    found = [t for t in tables if get(t, "name", nothing) == name]
    length(found) == 1 || throw(ArgumentError("$what has $(length(found)) entries named $(repr(name)), not 1"))
    return Dict{String, Any}(only(found))
end

"""
    x1_fine_sets(x1::AbstractDict, names::AbstractVector{<:AbstractString}) -> Vector{String}

The `time_fine` of each `[[combined]]` entry of x1_report.toml whose space, time and fine
time set are all among `names`: the fine time sets that may hold one more run than X1's
(the four-run layout of Q2 (a), x1_report.jl `FINE_SET_LEVELS`).
"""
x1_fine_sets(x1::AbstractDict, names::AbstractVector{<:AbstractString}) =
    String[c["time_fine"] for c in x1_combined(x1, names)]

"""
    x1_combined(x1::AbstractDict, names::AbstractVector{<:AbstractString}) -> Vector{Dict{String, Any}}

The `[[combined]]` entries of x1_report.toml whose `space`, `time` and `time_fine` are all
among `names`, in file order.
"""
x1_combined(x1::AbstractDict, names::AbstractVector{<:AbstractString}) = Dict{String, Any}[
    c for c in get(x1, "combined", Any[]) if
        c["space"] in names && c["time"] in names && haskey(c, "time_fine") && c["time_fine"] in names
]

"""
    load_design(design_path::AbstractString) -> NamedTuple

The design file at `design_path`, checked without reading a run: no unknown key at the top
level or in `[[batches]]`, `[[entries]]`, `[identity]`, `[[combined]]`, `[[gap]]` or
`[[gap.beside]]`; distinct batch IDs, each with its committed batch file; entries of kind
`sequences` or `tolerance_sets` with distinct names and non-empty labels; an X1 entry
(`x1_entries`) with neither `variable` nor `noise_set` (both come from x1_report.toml) and as
many labels as X1's entry, or one more for a fine time set of X1's `[[combined]]`; another
sequence with both, another tolerance set with neither; and `[identity]` of one of the
batches. Returns the parsed design, x1_report.toml parsed and the design's arrays.
"""
function load_design(design_path::AbstractString)
    design = TOML.parsefile(design_path)
    check_keys(design, DESIGN_KEYS, "design $design_path")
    batches = tables(design, "batches")
    entries = tables(design, "entries")
    isempty(batches) && throw(ArgumentError("design $design_path: no [[batches]]"))
    isempty(entries) && throw(ArgumentError("design $design_path: no [[entries]]"))
    for b in batches
        check_keys(b, BATCH_KEYS, "design [[batches]]")
        all(key -> get(b, key, nothing) isa AbstractString, BATCH_KEYS) ||
            throw(ArgumentError("design [[batches]]: $(repr(b)) needs batch and committed"))
        isfile(repository_file(b["committed"])) ||
            throw(ArgumentError("design [[batches]]: batch $(b["batch"]): no committed batch file $(b["committed"])"))
    end
    ids = [b["batch"] for b in batches]
    allunique(ids) || throw(ArgumentError("design [[batches]]: a batch is named twice in $(join(ids, ", "))"))
    x1 = TOML.parsefile(repository_file(design["x1_report"]))
    x1_names = String.(design["x1_entries"])
    fine = x1_fine_sets(x1, x1_names)
    names = String[]
    for e in entries
        check_keys(e, ENTRY_KEYS, "design [[entries]]")
        name = e["name"]
        e["kind"] in ENTRY_KINDS ||
            throw(ArgumentError("design [[entries]] $name: kind $(repr(e["kind"])) is not one of $(join(ENTRY_KINDS, ", "))"))
        labels = get(e, "labels", nothing)
        (labels isa AbstractVector && !isempty(labels) && all(l -> l isa AbstractString, labels)) ||
            throw(ArgumentError("design [[entries]] $name: labels must be a non-empty list of batch member labels"))
        name in names && throw(ArgumentError("design [[entries]]: $name is named twice"))
        push!(names, name)
        own = [key for key in ("variable", "noise_set") if haskey(e, key)]
        if name in x1_names
            isempty(own) ||
                throw(ArgumentError("design [[entries]] $name: an X1 entry takes $(join(own, " and ")) from $(design["x1_report"]), not from the design"))
            x1_length = length(table_named(get(x1, e["kind"], Any[]), name, "$(design["x1_report"]) $(e["kind"])")["runs"])
            extra = name in fine ? 1 : 0
            x1_length <= length(labels) <= x1_length + extra || throw(
                ArgumentError(
                    "design [[entries]] $name: $(length(labels)) labels, but X1's entry has $x1_length runs" *
                        (extra == 1 ? " and a fine time set may have one more" : " and the design must have as many"),
                ),
            )
        elseif e["kind"] == "sequences"
            length(own) == 2 || throw(ArgumentError("design [[entries]] $name: a sequence that is not X1's needs variable and noise_set"))
        else
            isempty(own) || throw(ArgumentError("design [[entries]] $name: a tolerance set takes no $(join(own, " and "))"))
        end
    end
    for name in x1_names
        name in names || throw(ArgumentError("design: x1_entries name $(repr(name)) is not a design entry"))
    end
    identity = get(design, "identity", nothing)
    identity isa AbstractDict || throw(ArgumentError("design $design_path: no [identity] table"))
    check_keys(identity, IDENTITY_KEYS, "design [identity]")
    identity["batch"] in ids || throw(ArgumentError("design [identity]: batch $(identity["batch"]) is not one of the [[batches]]"))
    for c in tables(design, "combined")
        check_keys(c, COMBINED_KEYS, "design [[combined]]")
    end
    for g in tables(design, "gap")
        check_keys(g, GAP_KEYS, "design [[gap]]")
        foreach(b -> check_keys(b, BESIDE_KEYS, "design [[gap.beside]]"), tables(g, "beside"))
    end
    return (; design, x1, batches, entries, identity, x1_names)
end

"""
    load_kept_batch(root::AbstractString, b::AbstractDict) -> NamedTuple

The batch of the design's `[[batches]]` table `b` under the results root `root`
(`load_batch`), after checking that its `config.toml` is byte-identical to the committed
batch file; an `ArgumentError` naming both paths otherwise.
"""
function load_kept_batch(root::AbstractString, b::AbstractDict)
    kept = joinpath(root, b["batch"], "config.toml")
    committed = repository_file(b["committed"])
    (isfile(kept) && read(kept) == read(committed)) ||
        throw(ArgumentError("batch $(b["batch"]): $kept is not byte-identical to the committed batch file $(b["committed"])"))
    return load_batch(root, b["batch"])
end

"""
    checked_run(root::AbstractString, batch::NamedTuple, label::AbstractString) -> NamedTuple

The run of the member labelled `label` of `batch` (`batch_run`, which checks its end_time,
run_label and commit against the batch), checked further: `dirty = false` and
`on_origin_main = true` in its provenance, and its `config.toml` byte-identical to the
committed config at the member's `config` path. An `ArgumentError` names the run and the
field or both paths.
"""
function checked_run(root::AbstractString, batch::NamedTuple, label::AbstractString)
    run = batch_run(root, batch, label)
    for (key, wanted) in (("dirty", false), ("on_origin_main", true))
        get(run.provenance, key, nothing) === wanted ||
            throw(ArgumentError("run $(run.run_id): $key = $(repr(get(run.provenance, key, nothing))), not $wanted"))
    end
    config = get(run.member, "config", nothing)
    config isa AbstractString || throw(ArgumentError("batch $(batch.id): member $label has no config"))
    path = joinpath(run.directory, "config.toml")
    (isfile(path) && read(path) == read(repository_file(config))) ||
        throw(ArgumentError("run $(run.run_id): config.toml is not byte-identical to the committed config $config"))
    return (; run..., config, config_path = path)
end

"""
    batch_of_label(batches::AbstractVector, label::AbstractString) -> NamedTuple

The one batch (`load_batch`) of `batches` with a member labelled `label`; an `ArgumentError`
naming the label if none or several have one.
"""
function batch_of_label(batches::AbstractVector, label::AbstractString)
    found = [b for b in batches if any(m -> m["label"] == label, b.members)]
    length(found) == 1 ||
        throw(ArgumentError("label $(repr(label)): $(length(found)) of the design's batches have a member with it, not 1"))
    return only(found)
end

"""
    x1_fields(root::AbstractString, x1_run::AbstractString) -> Dict{String, Any}

The X1 fields of a snapshot row for the X1 run `x1_run`, read from its directory under the
results root `root`: its ID, its provenance's `commit` and the SHA-256 of its `config.toml`,
bytes and parsed. An `ArgumentError` names the X1 run for a missing directory, provenance,
commit or config.
"""
function x1_fields(root::AbstractString, x1_run::AbstractString)
    directory = joinpath(root, x1_run)
    isdir(directory) || throw(ArgumentError("X1 run $x1_run: no run directory under $root"))
    provenance_path, config_path = joinpath(directory, "provenance.toml"), joinpath(directory, "config.toml")
    isfile(provenance_path) || throw(ArgumentError("X1 run $x1_run: no provenance.toml"))
    isfile(config_path) || throw(ArgumentError("X1 run $x1_run: no config.toml"))
    commit = get(TOML.parsefile(provenance_path), "commit", nothing)
    commit isa AbstractString || throw(ArgumentError("X1 run $x1_run: provenance.toml has no commit"))
    return Dict{String, Any}(
        "x1_run" => x1_run, "x1_commit" => commit, "x1_config_sha256" => file_sha256(config_path),
        "x1_config_parsed_sha256" => parsed_sha256(config_path),
    )
end

"""
    step_columns(path::AbstractString, run_id::AbstractString) -> Vector{Vector{String}}

The `STEP_COLUMNS` of each row of the timing.csv at `path` of the run `run_id`, as text; an
`ArgumentError` naming the run if the file or a column is missing.
"""
function step_columns(path::AbstractString, run_id::AbstractString)
    isfile(path) || throw(ArgumentError("run $run_id: no timing.csv"))
    rows = read_table(path; complete = true)
    for column in STEP_COLUMNS
        all(row -> haskey(row, column), rows) || throw(ArgumentError("run $run_id: timing.csv has no column $column"))
    end
    return [[row[column] for column in STEP_COLUMNS] for row in rows]
end

"""
    identity_table(root::AbstractString, batches::AbstractVector, identity::AbstractDict, rows::AbstractVector) -> Dict{String, Any}

The snapshot's `[identity]`: the identity rerun of the design's `[identity]` (`checked_run`
in its batch), its identity.csv (`file`, `kept_run`, `identical`) and timing.csv. Refuses,
with an `ArgumentError` naming the run or file, an identity.csv that is missing, empty, has
a row that is not `true` or rows that name different kept runs; a kept run other than the
`[convergence_log] kept_run` of the rerun's config or than the one snapshot run (`rows`)
whose committed config parses equal to the rerun's without `[convergence_log]`; a commit
other than that of the snapshot runs of the identity batch; and step columns of timing.csv
(`STEP_COLUMNS`), or a row count, other than the kept run's.
"""
function identity_table(root::AbstractString, batches::AbstractVector, identity::AbstractDict, rows::AbstractVector)
    batch = only(b for b in batches if b.id == identity["batch"])
    run = checked_run(root, batch, identity["label"])
    id = run.run_id
    csv = joinpath(run.directory, "identity.csv")
    isfile(csv) || throw(ArgumentError("identity rerun $id: no identity.csv"))
    table = read_table(csv; complete = true)
    isempty(table) && throw(ArgumentError("identity rerun $id: identity.csv has no rows"))
    for row in table
        row["identical"] == "true" ||
            throw(ArgumentError("identity rerun $id: identity.csv finds $(row["file"]) not identical ($(repr(row["identical"])))"))
    end
    kept_runs = unique(row["kept_run"] for row in table)
    length(kept_runs) == 1 ||
        throw(ArgumentError("identity rerun $id: identity.csv names the kept runs $(join(kept_runs, ", ")), not one"))
    kept = only(kept_runs)
    config = TOML.parsefile(run.config_path)
    logged = get(get(config, "convergence_log", Dict{String, Any}()), "kept_run", nothing)
    kept == logged ||
        throw(ArgumentError("identity rerun $id: identity.csv names kept_run $kept, but its config's [convergence_log] kept_run is $(repr(logged))"))
    rerun_config = delete!(deepcopy(config), "convergence_log")
    same = unique(r["run"] for r in rows if TOML.parsefile(repository_file(r["config"])) == rerun_config)
    length(same) == 1 ||
        throw(ArgumentError("identity rerun $id: $(length(same)) snapshot runs have its config without [convergence_log], not 1"))
    kept == only(same) ||
        throw(ArgumentError("identity rerun $id: identity.csv names kept_run $kept, but the snapshot's run with its config is $(only(same))"))
    added = unique(r["commit"] for r in rows if r["batch"] == batch.id)
    length(added) == 1 ||
        throw(ArgumentError("identity rerun $id: the snapshot runs of its batch $(batch.id) have $(length(added)) commits, not 1"))
    commit = run.provenance["commit"]
    commit == only(added) ||
        throw(ArgumentError("identity rerun $id: commit $commit is not the commit $(only(added)) of the other runs of its batch $(batch.id)"))
    rerun_steps = step_columns(joinpath(run.directory, "timing.csv"), id)
    kept_steps = step_columns(joinpath(root, kept, "timing.csv"), kept)
    length(rerun_steps) == length(kept_steps) ||
        throw(ArgumentError("identity rerun $id: timing.csv has $(length(rerun_steps)) rows, the kept run $kept's has $(length(kept_steps))"))
    for (k, (a, b)) in enumerate(zip(rerun_steps, kept_steps))
        a == b || throw(
            ArgumentError(
                "identity rerun $id: timing.csv row $k has $(join(STEP_COLUMNS, ", ")) = $(join(a, ", ")), the kept run $kept's $(join(b, ", "))",
            ),
        )
    end
    return Dict{String, Any}(
        "run" => id, "label" => run.label, "batch" => batch.id, "commit" => commit, "kept_run" => kept,
        "kept_commit" => only(unique(r["commit"] for r in rows if r["run"] == kept)), "files" => [row["file"] for row in table],
        "identical" => true, "steps_identical" => true, "identity_csv_sha256" => file_sha256(csv),
    )
end

"""
    snapshot_inputs(design_path::AbstractString, root::AbstractString) -> Dict{String, Any}

The snapshot of the design file at `design_path` under the results root `root` (see the
file header): `design_sha256` and `x1_report_sha256`; `[[batches]]` (`batch`, `committed`,
`config_sha256`, `commit`), each checked by `load_kept_batch`; `[[runs]]`, one row per
design entry and position (from 1), in design order, of the run `checked_run` resolves from
the label, with its provenance's `commit`, `dirty`, `on_origin_main` and `manifest_sha256`,
the member's committed `config` and the SHA-256 of its `config.toml`, bytes and parsed, and,
where x1_report.toml's entry of the same name has a run at that position, that X1 run's
fields (`x1_fields`); and `[identity]` (`identity_table`). Refuses a batch without a
top-level `commit`.
"""
function snapshot_inputs(design_path::AbstractString, root::AbstractString)
    d = load_design(design_path)
    batches = [load_kept_batch(root, b) for b in d.batches]
    rows = Dict{String, Any}[]
    for e in d.entries
        x1_runs = e["name"] in d.x1_names ?
            String.(table_named(d.x1[e["kind"]], e["name"], d.design["x1_report"])["runs"]) : String[]
        for (position, label) in enumerate(e["labels"])
            batch = batch_of_label(batches, label)
            run = checked_run(root, batch, label)
            row = Dict{String, Any}(
                "entry" => e["name"], "position" => position, "label" => run.label, "batch" => batch.id, "run" => run.run_id,
                "commit" => run.provenance["commit"], "dirty" => run.provenance["dirty"],
                "on_origin_main" => run.provenance["on_origin_main"], "manifest_sha256" => run.provenance["manifest_sha256"],
                "config" => run.config, "config_sha256" => file_sha256(run.config_path),
                "config_parsed_sha256" => parsed_sha256(run.config_path),
            )
            position <= length(x1_runs) && merge!(row, x1_fields(root, x1_runs[position]))
            push!(rows, row)
        end
    end
    identity = identity_table(root, batches, d.identity, rows)
    batch_tables = map(zip(d.batches, batches)) do (b, batch)
        commit = get(batch.record, "commit", nothing)
        commit isa AbstractString || throw(ArgumentError("batch $(batch.id): batch.toml has no commit"))
        Dict{String, Any}(
            "batch" => batch.id, "committed" => b["committed"], "commit" => commit,
            "config_sha256" => file_sha256(joinpath(root, batch.id, "config.toml")),
        )
    end
    return Dict{String, Any}(
        "design_sha256" => file_sha256(design_path), "x1_report_sha256" => file_sha256(repository_file(d.design["x1_report"])),
        "batches" => batch_tables, "runs" => rows, "identity" => identity,
    )
end

"""
    snapshot(design_path::AbstractString, root::AbstractString) -> String

Write `snapshot_inputs(design_path, root)` to the design's `inputs` path, with a header
naming the tool, and return that path. Nothing is written if a check refuses.
"""
function snapshot(design_path::AbstractString, root::AbstractString)
    design = TOML.parsefile(design_path)
    inputs = snapshot_inputs(design_path, root)
    path = repository_file(design["inputs"])
    open(path, "w") do io
        println(io, "# Written by tools/table6_report_inputs.jl snapshot from tools/$(basename(design_path)) and the runs it names under results/; do not edit.")
        println(io, "# What the tests of item 1's report config need to know about its runs (docs/plans/mpc-official-runs-tests.md, section E2).")
        TOML.print(io, inputs; sorted = true)
    end
    return path
end

"""
    key_order(key::AbstractString) -> Tuple{Int, String}

The order of keys in the written config: a table's `name`, `point` or `entry` first, then
the rest alphabetically.
"""
key_order(key::AbstractString) = (key in ("name", "point", "entry") ? 0 : 1, key)

"""
    toml_block(data::AbstractDict) -> String

`data` as TOML, keys in `key_order`.
"""
toml_block(data::AbstractDict) = sprint(io -> TOML.print(io, data; sorted = true, by = key_order))

"""
    entry_table(d::NamedTuple, e::AbstractDict, runs::AbstractVector{<:AbstractString}) -> Dict{String, Any}

The report config's table of the design entry `e` (`load_design` `d`) with `runs`: X1's
entry of the same name with its `runs` replaced, or the design's name, variable and
noise_set with `runs`.
"""
function entry_table(d::NamedTuple, e::AbstractDict, runs::AbstractVector{<:AbstractString})
    table = if e["name"] in d.x1_names
        table_named(d.x1[e["kind"]], e["name"], d.design["x1_report"])
    else
        Dict{String, Any}(key => e[key] for key in ("name", "variable", "noise_set") if haskey(e, key))
    end
    table["runs"] = collect(String, runs)
    return table
end

"""
    config_text(design_path::AbstractString) -> String

The text of experiments/configs/table6_report.toml from tracked files only: the design file
at `design_path`, its snapshot (refused, naming both hashes, if its `design_sha256` or
`x1_report_sha256` is not that of the current file), x1_report.toml (seed, `[execution]`,
`[inputs]` `observable_map` and `reference_file`, the X1 entries and the `[[combined]]`
entries made of them, `[noise_floor]`, `[peclet]`, `[refinement]`) and the launch design's
`[numerics]` `ncells` and `max_dt` (s), the plant pair of each `[[gap]]`. Each entry's runs
are the snapshot's, in position order.
"""
function config_text(design_path::AbstractString)
    d = load_design(design_path)
    snapshot_path = repository_file(d.design["inputs"])
    s = TOML.parsefile(snapshot_path)
    for (key, path) in (("design_sha256", design_path), ("x1_report_sha256", repository_file(d.design["x1_report"])))
        current = file_sha256(path)
        s[key] == current ||
            throw(ArgumentError("snapshot $snapshot_path is stale: its $key is $(s[key]), but $path has $current; rerun the snapshot step"))
    end
    numerics = TOML.parsefile(repository_file(d.design["launch_design"]))["numerics"]
    x1 = d.x1
    io = IOBuffer()
    println(io, "# Written by tools/table6_report_inputs.jl configs from tools/$(basename(design_path)) and its snapshot $(d.design["inputs"]); do not edit.")
    println(io, "# Item 1 of the official runs, the Table 6 reproduction at the seen rows 0.02 and 0.07 bar (docs/plans/mpc-official-runs.md")
    println(io, "# Sec. 6.1, amended 2026-12-23; test list docs/plans/mpc-official-runs-tests.md, sections E and E2), on")
    println(io, "# experiments/x1_report.jl: X1's 0.07 bar entries of $(d.design["x1_report"]) with their runs replaced by the")
    println(io, "# reruns (Q1 (i) (c), Q2 (a), Q6 (b)), the 0.02 bar entries and the [[gap]] tables of the design file, and the")
    println(io, "# plant pair of $(d.design["launch_design"]). Each run ID is the snapshot's, taken from its batch's batch.toml by")
    println(io, "# run label. No [plant] and no [[newton_plain]] (Q1 (ii) (b), answer 2026-12-26).")
    print(io, toml_block(Dict{String, Any}("seed" => x1["seed"])))
    println(io)
    print(io, toml_block(Dict{String, Any}("execution" => x1["execution"])))
    println(io)
    inputs = Dict{String, Any}(key => x1["inputs"][key] for key in ("observable_map", "reference_file"))
    inputs["beside_reference_file"] = d.design["beside_reference_file"]
    print(io, toml_block(Dict{String, Any}("inputs" => inputs)))
    for kind in ENTRY_KINDS, e in d.entries
        e["kind"] == kind || continue
        rows = sort!([r for r in s["runs"] if r["entry"] == e["name"]]; by = r -> r["position"])
        [r["position"] for r in rows] == 1:length(e["labels"]) ||
            throw(ArgumentError("snapshot $snapshot_path: the rows of $(e["name"]) are not positions 1 to $(length(e["labels"]))"))
        source = e["name"] in d.x1_names ? "X1's entry of $(d.design["x1_report"])" : "the design's entry"
        println(io)
        println(io, "# $(e["name"]): $source, runs of batch $(join(unique(r["batch"] for r in rows), " and ")) by label, in the design's order.")
        print(io, toml_block(Dict{String, Any}(kind => [entry_table(d, e, [r["run"] for r in rows])])))
    end
    for key in METHOD_TABLES
        println(io)
        print(io, toml_block(Dict{String, Any}(key => x1[key])))
    end
    for c in [x1_combined(x1, d.x1_names); tables(d.design, "combined")]
        source = c in tables(d.design, "combined") ? "the design's entry" : "X1's entry of $(d.design["x1_report"])"
        println(io)
        println(io, "# $(c["name"]): $source.")
        print(io, toml_block(Dict{String, Any}("combined" => [c])))
    end
    for g in tables(d.design, "gap")
        table = Dict{String, Any}(g)
        table["plant_ncells"] = numerics["ncells"]
        table["plant_max_dt"] = numerics["max_dt"]
        println(io)
        println(io, "# $(g["point"]): the design's entries and beside bars; the plant pair (plant_ncells, plant_max_dt in s) of the launch design.")
        print(io, toml_block(Dict{String, Any}("gap" => [table])))
    end
    return String(take!(io))
end

"""
    main(design_path::AbstractString, output::AbstractString) -> String

Write `config_text(design_path)` to `output`, which must not exist, and return `output`.
Nothing is written if a check refuses.
"""
function main(design_path::AbstractString, output::AbstractString)
    ispath(output) && throw(ArgumentError("output $output exists; configs writes only a new file"))
    text = config_text(design_path)
    write(output, text)
    return output
end

if abspath(PROGRAM_FILE) == @__FILE__
    usage = "usage: julia --project tools/table6_report_inputs.jl snapshot <design.toml> <results root> | configs <design.toml> <output path>"
    (length(ARGS) == 3 && ARGS[1] in ("snapshot", "configs")) || error(usage)
    println(ARGS[1] == "snapshot" ? snapshot(ARGS[2], ARGS[3]) : main(ARGS[2], ARGS[3]))
end
