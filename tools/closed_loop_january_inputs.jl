# Tracked copies of the January configs' two kept inputs (docs/plans/mpc-january-monte-carlo.md,
# Sec. 6.1, decisions B and C of 2026-12-31): omega from the kept item 6 report's omega.toml
# and the cost per cycle of the December closed-loop members from their reports' runs.csv,
# each with its source run ID and the source file's SHA-256, so that
# tools/closed_loop_configs.jl reads them where results/ is absent (the cluster clone, CI).
# The sources are named in the January design file ([omega] source_run, [[cost.sources]]);
# only a clean run from a commit on origin/main is copied.
#
#     julia --project tools/closed_loop_january_inputs.jl tools/closed_loop_design_january.toml results
using SHA: sha256
using TOML: TOML

"""
    COST_SOURCE_ENTRIES -> Tuple

The entries of each `[[cost.sources]]` of the January design.
"""
const COST_SOURCE_ENTRIES = ("key", "report", "id", "rung", "estimator")

"""
    kept_run(results_root::AbstractString, run_id::AbstractString) -> String

The directory of the run `run_id` under `results_root`; an `ArgumentError` naming it if it
is missing, has no provenance.toml, or its provenance records a dirty tree or a commit not
on origin/main.
"""
function kept_run(results_root::AbstractString, run_id::AbstractString)
    dir = joinpath(results_root, run_id)
    isdir(dir) || throw(ArgumentError("no run directory $run_id under $(repr(results_root))"))
    path = joinpath(dir, "provenance.toml")
    isfile(path) || throw(ArgumentError("the run $run_id has no provenance.toml"))
    provenance = TOML.parsefile(path)
    get(provenance, "dirty", nothing) === false || throw(ArgumentError("the run $run_id was made from a dirty tree; only a clean run is copied"))
    get(provenance, "on_origin_main", nothing) === true ||
        throw(ArgumentError("the run $run_id was made from a commit not on origin/main; only a kept run is copied"))
    return dir
end

"""
    file_sha256(path::AbstractString) -> String

The SHA-256 of the file at `path`, in lower-case hexadecimal.
"""
file_sha256(path::AbstractString) = bytes2hex(open(sha256, path))

"""
    omega_copy(results_root::AbstractString, run_id::AbstractString) -> Dict{String, Any}

The omega copy of the kept item 6 report `run_id`: `run_id`, `omega_toml_sha256`, `form`
and `omega` (1) of its omega.toml, unchanged. `ArgumentError`, naming the run, for a run
that `kept_run` refuses, no omega.toml, `form = "none"` (no omega derivable; plan Sec. 2),
a form other than "constant", or a missing omega.
"""
function omega_copy(results_root::AbstractString, run_id::AbstractString)
    path = joinpath(kept_run(results_root, run_id), "omega.toml")
    isfile(path) || throw(ArgumentError("the run $run_id has no omega.toml"))
    omega = TOML.parsefile(path)
    form = get(omega, "form", nothing)
    form == "none" && throw(ArgumentError("omega.toml of $run_id has form = \"none\": no omega was derivable, so January has none to use"))
    form == "constant" || throw(ArgumentError("omega.toml of $run_id has form = $(repr(form)); January reads the constant form only"))
    value = get(omega, "omega", nothing)
    (value isa Real && !(value isa Bool) && isfinite(value)) || throw(ArgumentError("omega.toml of $run_id has no finite omega"))
    return Dict{String, Any}("run_id" => run_id, "omega_toml_sha256" => file_sha256(path), "form" => form, "omega" => Float64(value))
end

"""
    cost_copy(results_root::AbstractString, sources::AbstractVector) -> Dict{String, Any}

The cost copy: per `[[cost.sources]]` entry, its `key`, `report`, `id`, `rung` and
`estimator`, the report's `runs_csv_sha256` and `cost_per_cycle_s` (s) of the row `id` of
its runs.csv, parsed as written. `ArgumentError` naming the entry for a report `kept_run`
refuses, no runs.csv, no row `id` or more than one, a row whose rung or estimator is not the
entry's, a cost that is not a positive finite number, an unknown or missing entry, or a key
given twice.
"""
function cost_copy(results_root::AbstractString, sources::AbstractVector)
    rows = Dict{String, Any}[]
    for (k, source) in enumerate(sources)
        source isa AbstractDict || throw(ArgumentError("[[cost.sources]] entry $k is not a table"))
        Set(keys(source)) == Set(COST_SOURCE_ENTRIES) ||
            throw(ArgumentError("[[cost.sources]] entry $k must hold exactly $(join(COST_SOURCE_ENTRIES, ", ")), got $(join(sort!(collect(keys(source))), ", "))"))
        any(row -> row["key"] == source["key"], rows) && throw(ArgumentError("[[cost.sources]] key $(repr(source["key"])) is given twice"))
        report = String(source["report"])
        path = joinpath(kept_run(results_root, report), "runs.csv")
        isfile(path) || throw(ArgumentError("the report $report has no runs.csv"))
        lines = filter(!isempty, readlines(path))
        header = split(first(lines), ',')
        column = (name::AbstractString) -> something(findfirst(==(name), header), 0)
        for name in ("id", "rung", "estimator", "cost_per_cycle_s")
            column(name) > 0 || throw(ArgumentError("runs.csv of $report has no column $name"))
        end
        matches = [split(line, ','; keepempty = true) for line in lines[2:end] if split(line, ','; keepempty = true)[column("id")] == source["id"]]
        length(matches) == 1 || throw(ArgumentError("runs.csv of $report has $(length(matches)) rows with id $(repr(source["id"])), not one"))
        row = only(matches)
        for name in ("rung", "estimator")
            row[column(name)] == source[name] || throw(
                ArgumentError("the row $(source["id"]) of $report has $name $(repr(row[column(name)])), not $(repr(source[name])) as [[cost.sources]] $(source["key"]) says"),
            )
        end
        cost = tryparse(Float64, row[column("cost_per_cycle_s")])
        (cost !== nothing && isfinite(cost) && cost > 0) ||
            throw(ArgumentError("the row $(source["id"]) of $report has cost_per_cycle_s $(repr(row[column("cost_per_cycle_s")])), not a positive number of s"))
        push!(
            rows, Dict{String, Any}(
                "key" => String(source["key"]), "report" => report, "id" => String(source["id"]), "rung" => String(source["rung"]),
                "estimator" => String(source["estimator"]), "runs_csv_sha256" => file_sha256(path), "cost_per_cycle_s" => cost,
            ),
        )
    end
    return Dict{String, Any}("costs" => rows)
end

"""
    copy_text(source::AbstractString, purpose::AbstractString, table::AbstractDict) -> String

The text of a tracked copy: the generated-file note naming `source`, a line saying what it
holds, then `table` as TOML with sorted keys.
"""
function copy_text(source::AbstractString, purpose::AbstractString, table::AbstractDict)
    io = IOBuffer()
    println(io, "# Written by tools/closed_loop_january_inputs.jl from $source; do not edit.")
    println(io, "# ", purpose)
    TOML.print(io, table; sorted = true)
    return String(take!(io))
end

"""
    main(design_path::AbstractString, results_root::AbstractString; repository::AbstractString = dirname(@__DIR__)) -> Vector{String}

Write the omega copy (`[omega] copy`) and the cost copy (`[cost] copy`) of the January design
at `design_path` from the runs under `results_root`, repository paths under `repository`,
and return the two paths. Nothing is written if either is refused.
"""
function main(design_path::AbstractString, results_root::AbstractString; repository::AbstractString = dirname(@__DIR__))
    design = TOML.parsefile(design_path)
    get(design, "kind", nothing) == "january" || throw(ArgumentError("$design_path is not a January design (kind = \"january\")"))
    omega_source = String(design["omega"]["source_run"])
    omega = omega_copy(results_root, omega_source)
    cost = cost_copy(results_root, design["cost"]["sources"])
    reports = unique(row["report"] for row in cost["costs"])
    texts = [
        design["omega"]["copy"] => copy_text("results/$omega_source/omega.toml", "omega of the January configs (Sec. 6.1, decision C).", omega),
        design["cost"]["copy"] => copy_text(
            join(("results/$report/runs.csv" for report in reports), ", "),
            "Cost per cycle (s, one cluster core) of the December members for the January walltimes (Sec. 6.1, decision B).", cost,
        ),
    ]
    written = String[]
    for (path, text) in texts
        full = joinpath(repository, path)
        write(full, text)
        push!(written, full)
    end
    return written
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: julia --project tools/closed_loop_january_inputs.jl <January design> <results root>")
    foreach(println, main(ARGS...))
end
