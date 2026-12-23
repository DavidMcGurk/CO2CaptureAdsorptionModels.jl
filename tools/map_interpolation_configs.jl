# Config tool of the interpolation check of the item 7a map (docs/plans/mpc-official-runs.md,
# Sec. 3.7; kept run approved by the user, 2026-12-23): css_cycle configs at feeds between the map's nodes,
# each at the decision `map_lookup` gives there, so that the N = 30 Newton steady state shows
# how far the interpolated decision is from the purity target. A diagnostic, no criterion.
# Two steps:
#
# 1. `snapshot` copies map.csv, diagnostics.csv and jumps.csv of the kept map report
#    `map_run` (finished, clean, on origin/main) under a results root, byte for byte, into
#    `snapshot_dir`, with snapshot.toml recording the run and each file's SHA-256.
# 2. `configs` writes, into an absent directory (experiments/configs/map_interpolation),
#    from the design file, the snapshot and the C2a cell `template`: one css_cycle config
#    per point, index.csv (the points, their decisions and P_I level steps) and batch.toml
#    (the Mac launcher batch).
#
# Generated files, never edited by hand:
#     julia --project tools/map_interpolation_configs.jl snapshot tools/map_interpolation_design.toml results
#     julia --project tools/map_interpolation_configs.jl configs tools/map_interpolation_design.toml experiments/configs/map_interpolation
using CO2CaptureAdsorptionModels: CO2CaptureAdsorptionModels, map_lookup, read_uss_map, table6_operating
using SHA: sha256
using TOML: TOML

const REPOSITORY = normpath(joinpath(@__DIR__, ".."))
const CSS_SCRIPT = "experiments/css_cycle.jl"
const SNAPSHOT_FILES = ("map.csv", "diagnostics.csv", "jumps.csv")
const POINT_KINDS = ("node", "edge", "centre", "jump")
const INDEX_HEADER = [
    "name", "kind", "target", "nodes", "w", "y_feed", "flow_factor", "t_ads_s", "P_I_Pa", "t_ads_factor", "P_I_factor",
    "Pu_target", "P_I_level_step", "jump_pair",
]

"""
    repository_file(name::AbstractString) -> String

The path of `name`, relative to the repository root unless absolute.
"""
repository_file(name::AbstractString) = isabspath(name) ? name : joinpath(REPOSITORY, name)

"""
    file_sha256(path::AbstractString) -> String

The SHA-256 of the file at `path`, in hexadecimal.
"""
file_sha256(path::AbstractString) = bytes2hex(open(sha256, path))

"""
    csv_rows(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the comma-separated file at `path` by column name, as text, skipping lines
that start with `#` (map.csv's comment lines). No field of the three snapshot files is
quoted; a line holding a double quote, or with another number of fields than the header,
is refused, naming the file and line.
"""
function csv_rows(path::AbstractString)
    lines = [(n, l) for (n, l) in enumerate(readlines(path)) if !startswith(l, "#") && !isempty(l)]
    isempty(lines) && throw(ArgumentError("$path has no header"))
    header = split(last(first(lines)), ',')
    rows = Dict{String, String}[]
    for (n, line) in lines[2:end]
        occursin('"', line) && throw(ArgumentError("$path line $n: quoted fields are not expected"))
        fields = split(line, ','; keepempty = true)
        length(fields) == length(header) ||
            throw(ArgumentError("$path line $n has $(length(fields)) fields for $(length(header)) columns"))
        push!(rows, Dict{String, String}(String(h) => String(f) for (h, f) in zip(header, fields)))
    end
    return rows
end

"""
    snapshot(design_path::AbstractString, results::AbstractString) -> String

Copy the files `SNAPSHOT_FILES` of the design's `map_run` under the results root `results`
into the design's `snapshot_dir`, byte for byte, and write snapshot.toml there (the run, its
commit and each file's SHA-256); return the directory. Refuses, naming the run, a run without
provenance, unfinished (no `end_time`), dirty, or not on origin/main.
"""
function snapshot(design_path::AbstractString, results::AbstractString)
    design = TOML.parsefile(design_path)
    run = design["map_run"]
    directory = joinpath(results, run)
    provenance_path = joinpath(directory, "provenance.toml")
    isfile(provenance_path) || throw(ArgumentError("the map run $run has no provenance.toml under $results"))
    provenance = TOML.parsefile(provenance_path)
    haskey(provenance, "end_time") || throw(ArgumentError("the map run $run did not finish (no end_time)"))
    get(provenance, "dirty", nothing) === false || throw(ArgumentError("the map run $run is not from a clean tree"))
    get(provenance, "on_origin_main", nothing) === true || throw(ArgumentError("the map run $run is not on origin/main"))
    output = mkpath(repository_file(design["snapshot_dir"]))
    files = Dict{String, Any}()
    for name in SNAPSHOT_FILES
        source = joinpath(directory, name)
        isfile(source) || throw(ArgumentError("the map run $run has no $name"))
        write(joinpath(output, name), read(source))
        files[name] = file_sha256(source)
    end
    record = Dict{String, Any}("map_run" => run, "commit" => provenance["commit"], "sha256" => files)
    open(joinpath(output, "snapshot.toml"), "w") do io
        println(io, "# Written by tools/map_interpolation_configs.jl snapshot from $(basename(design_path)); do not edit.")
        println(io, "# Byte-for-byte copies of the kept map report's files, with their SHA-256.")
        TOML.print(io, record; sorted = true)
    end
    return output
end

"""
    load_snapshot(design::AbstractDict) -> NamedTuple

The snapshot of the design's `snapshot_dir`: `map` (`read_uss_map` of map.csv), `rows`
(map.csv's rows by node label), `levels` (the chosen P_I level of each (target, node) in
diagnostics.csv, where it has one), `pairs` (the M3 pairs of jumps.csv as (target, first node, second node),
the first node the one of lower axis indices) and the map run. Refuses, naming the file, a
snapshot of another run than `map_run` and a copy whose SHA-256 is not snapshot.toml's.
"""
function load_snapshot(design::AbstractDict)
    directory = repository_file(design["snapshot_dir"])
    record = TOML.parsefile(joinpath(directory, "snapshot.toml"))
    record["map_run"] == design["map_run"] ||
        throw(ArgumentError("the snapshot is of $(record["map_run"]), the design names $(design["map_run"])"))
    for name in SNAPSHOT_FILES
        found = file_sha256(joinpath(directory, name))
        found == record["sha256"][name] ||
            throw(ArgumentError("$name of the snapshot has SHA-256 $found, snapshot.toml records $(record["sha256"][name])"))
    end
    map_path = joinpath(directory, "map.csv")
    rows = Dict(r["node"] => r for r in csv_rows(map_path))
    # A target written pending has no chosen level; map_lookup refuses it before a level is read.
    levels = Dict(
        (r["target"], r["node"]) => parse(Int, r["P_I_level"]) for r in csv_rows(joinpath(directory, "diagnostics.csv")) if !isempty(r["P_I_level"])
    )
    pairs = Tuple{String, String, String}[]
    for r in csv_rows(joinpath(directory, "jumps.csv"))
        a, b = sort([r["node"], r["neighbour"]]; by = node_indices)
        (r["target"], a, b) in pairs || push!(pairs, (r["target"], a, b))
    end
    return (; map = read_uss_map(map_path), rows, levels, pairs, map_run = record["map_run"])
end

"""
    node_indices(label::AbstractString) -> Tuple{Int, Int}

The axis indices (i, j) of the node label `y<i>_f<j>`.
"""
function node_indices(label::AbstractString)
    m = match(r"^y(\d+)_f(\d+)$", label)
    m === nothing && throw(ArgumentError("$(repr(label)) is not a node label y<i>_f<j>"))
    return (parse(Int, m.captures[1]), parse(Int, m.captures[2]))
end

"""
    node_label(i::Integer, j::Integer) -> String

The node label `y<i>_f<j>`.
"""
node_label(i::Integer, j::Integer) = "y$(i)_f$(j)"

"""
    node_feed(uss_map::CO2CaptureAdsorptionModels.UssMap, label::AbstractString) -> Tuple{Real, Real}

The feed (y_feed, flow factor), both 1, of the node `label`.
"""
function node_feed(uss_map::CO2CaptureAdsorptionModels.UssMap, label::AbstractString)
    i, j = node_indices(label)
    return (uss_map.y_feed[i], uss_map.flow_factor[j])
end

"""
    between(a::Real, b::Real, w::Real) -> Real

The value at weight `w` from `a` to `b`, a + w (b − a).
"""
between(a::Real, b::Real, w::Real) = a + w * (b - a)

"""
    point_set(snap::NamedTuple, design::AbstractDict) -> Vector{NamedTuple}

The points of the design's `[points]` on the snapshot `snap`, in order, each with `name`,
`kind` (`POINT_KINDS`), `target`, `nodes` (the node labels it lies between), `w` (the weight
along a jump pair, 0.5 for an edge midpoint and a cell centre, empty for a node) and its feed
`y_feed`, `flow_factor` (1). For each full target: every node, then every edge midpoint
(along y_feed, then along the flow factor), then every cell centre; then for each jump target
and M3 pair, its two nodes and the feeds at `jump_weights`. A point at the target and feed
of an earlier point is left out.
"""
function point_set(snap::NamedTuple, design::AbstractDict)
    m = snap.map
    ny, nf = length(m.y_feed), length(m.flow_factor)
    points = NamedTuple[]
    seen = Set{Tuple{String, Float64, Float64}}()
    add! = (name, kind, target, nodes, w, y, f) -> begin
        key = (target, Float64(y), Float64(f))
        key in seen && return nothing
        push!(seen, key)
        push!(points, (; name, kind, target, nodes, w, y_feed = y, flow_factor = f))
        return nothing
    end
    for t in design["points"]["full_targets"]
        for i in 1:ny, j in 1:nf
            a = node_label(i, j)
            add!("node_$(t)_$a", "node", t, [a], nothing, node_feed(m, a)...)
        end
        for (di, dj) in ((1, 0), (0, 1)), i in 1:(ny - di), j in 1:(nf - dj)
            a, b = node_label(i, j), node_label(i + di, j + dj)
            (ya, fa), (yb, fb) = node_feed(m, a), node_feed(m, b)
            add!("edge_$(t)_$(a)_$b", "edge", t, [a, b], 0.5, between(ya, yb, 0.5), between(fa, fb, 0.5))
        end
        for i in 1:(ny - 1), j in 1:(nf - 1)
            nodes = [node_label(i, j), node_label(i + 1, j), node_label(i, j + 1), node_label(i + 1, j + 1)]
            y = between(m.y_feed[i], m.y_feed[i + 1], 0.5)
            f = between(m.flow_factor[j], m.flow_factor[j + 1], 0.5)
            add!("centre_$(t)_$(first(nodes))", "centre", t, nodes, 0.5, y, f)
        end
    end
    for t in design["points"]["jump_targets"]
        for (pt, a, b) in snap.pairs
            pt == t || continue
            (ya, fa), (yb, fb) = node_feed(m, a), node_feed(m, b)
            add!("node_$(t)_$a", "node", t, [a], nothing, ya, fa)
            add!("node_$(t)_$b", "node", t, [b], nothing, yb, fb)
            for w in design["points"]["jump_weights"]
                add!("jump_$(t)_$(a)_$(b)_w$(round(Int, 100w))", "jump", t, [a, b], w, between(ya, yb, w), between(fa, fb, w))
            end
        end
    end
    return points
end

"""
    point_decision(uss_map::CO2CaptureAdsorptionModels.UssMap, target::AbstractString, y_feed::Real, flow_factor::Real) -> NamedTuple{(:t_ads, :P_I)}

The decision of `map_lookup` for `target` at the feed (`y_feed`, `flow_factor`, both 1):
`t_ads` (s) and `P_I` (Pa). Refuses a clamped feed, naming it: every point lies on the grid.
"""
function point_decision(uss_map::CO2CaptureAdsorptionModels.UssMap, target::AbstractString, y_feed::Real, flow_factor::Real)
    d = map_lookup(uss_map, y_feed, flow_factor; target)
    d.clamped && throw(ArgumentError("the feed (y_feed $y_feed, flow_factor $flow_factor) lies outside the map; it would be clamped"))
    return (; d.t_ads, d.P_I)
end

"""
    point_target(snap::NamedTuple, target::AbstractString, nodes::AbstractVector{<:AbstractString}) -> Float64

The purity target (1) of `target` at the `nodes`, map.csv's `Pu_target_<t>`, which must be
the same at each.
"""
function point_target(snap::NamedTuple, target::AbstractString, nodes::AbstractVector{<:AbstractString})
    values = unique(parse(Float64, snap.rows[n]["Pu_target_$target"]) for n in nodes)
    length(values) == 1 || throw(ArgumentError("the nodes $nodes have purity targets $values for $target"))
    return only(values)
end

"""
    level_step(snap::NamedTuple, target::AbstractString, nodes::AbstractVector{<:AbstractString}) -> Int

The number of P_I levels between the highest and lowest chosen level of the `nodes` for
`target` (diagnostics.csv `P_I_level`); 0 for one node.
"""
function level_step(snap::NamedTuple, target::AbstractString, nodes::AbstractVector{<:AbstractString})
    levels = [snap.levels[(target, n)] for n in nodes]
    return maximum(levels) - minimum(levels)
end

"""
    toml_text(header::AbstractVector{<:AbstractString}, data::AbstractDict) -> String

The comment lines `header` and `data` as sorted TOML.
"""
toml_text(header::AbstractVector{<:AbstractString}, data::AbstractDict) =
    join("# " .* header .* "\n") * sprint(io -> TOML.print(io, data; sorted = true))

"""
    point_config(template::AbstractDict, row_t_ads::Real, row_P_I::Real, y_feed::Real, flow_factor::Real, t_ads::Real, P_I::Real) -> Dict{String, Any}

The css_cycle config of one point: the `template` without `[cell]`, `[feed_node]` at
(`y_feed`, `flow_factor`), both 1, and `[departures.operating]` with the factors `t_ads` /
`row_t_ads` and `P_I` / `row_P_I` (1) on the Table 6 row's t_ads (s) and P_I (Pa).
"""
function point_config(
        template::AbstractDict, row_t_ads::Real, row_P_I::Real, y_feed::Real, flow_factor::Real, t_ads::Real, P_I::Real,
    )
    config = deepcopy(Dict{String, Any}(template))
    delete!(config, "cell")
    config["feed_node"] = Dict{String, Any}("y_feed" => y_feed, "flow_factor" => flow_factor)
    config["departures"] = Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => t_ads / row_t_ads, "P_I" => P_I / row_P_I))
    return config
end

"""
    index_field(value::Any) -> String

The index.csv text of a value: empty for `nothing`, node lists joined by `;`, otherwise
`string` (numbers in full precision).
"""
index_field(value::Any) = value === nothing ? "" : value isa AbstractVector ? join(value, ';') : string(value)

"""
    generate(design_path::AbstractString) -> Dict{String, String}

The generated files of the design at `design_path`, by path relative to the output
directory, with their text (see the file header).
"""
function generate(design_path::AbstractString)
    design = TOML.parsefile(design_path)
    snap = load_snapshot(design)
    template = TOML.parsefile(repository_file(design["template"]))
    case = template["case"]
    case["parameter_set"] == "table6" ||
        throw(ArgumentError("the template's parameter_set is $(repr(case["parameter_set"])), not \"table6\""))
    row = table6_operating(case["P_L"])
    source = "tools/$(basename(design_path))"
    note = "Generated by tools/map_interpolation_configs.jl from $source and the snapshot of $(snap.map_run); do not edit."
    files = Dict{String, String}()
    index = [join(INDEX_HEADER, ',')]
    members = Dict{String, Any}[]
    pairs = Set((t, a, b) for (t, a, b) in snap.pairs)
    for p in point_set(snap, design)
        d = point_decision(snap.map, p.target, p.y_feed, p.flow_factor)
        config = point_config(template, row.t_ads, row.P_I, p.y_feed, p.flow_factor, d.t_ads, d.P_I)
        Pu_target = point_target(snap, p.target, p.nodes)
        step = level_step(snap, p.target, p.nodes)
        jump = length(p.nodes) == 2 && (p.target, p.nodes[1], p.nodes[2]) in pairs
        header = [
            note,
            "Interpolation check of the item 7a map (docs/plans/mpc-official-runs.md, Sec. 3.7): $(p.kind) $(p.name), target $(p.target),",
            "nodes $(join(p.nodes, ", ")), feed y_feed = $(repr(p.y_feed)), flow factor = $(repr(p.flow_factor));",
            "map_lookup decision t_ads = $(repr(d.t_ads)) s, P_I = $(repr(d.P_I)) Pa; purity target $(repr(Pu_target)).",
        ]
        files["$(p.name).toml"] = toml_text(header, config)
        operating = config["departures"]["operating"]
        push!(
            index, join(
                index_field.(
                    Any[
                        p.name, p.kind, p.target, p.nodes, p.w, p.y_feed, p.flow_factor, d.t_ads, d.P_I, operating["t_ads"],
                        operating["P_I"], Pu_target, step, jump,
                    ]
                ), ',',
            )
        )
        push!(members, Dict{String, Any}("script" => CSS_SCRIPT, "config" => "$(design["config_dir"])/$(p.name).toml", "replicates" => 1))
    end
    files["index.csv"] = join(index .* "\n")
    batch = Dict{String, Any}(
        "prepare" => true, "seed" => template["seed"],
        "phases" => [Dict{String, Any}("concurrency" => design["batch"]["concurrency"], "members" => members)],
    )
    files["batch.toml"] = toml_text(
        [
            note, "The interpolation check's $(length(members)) points on the Mac. Run from the repository root:",
            "    julia --project experiments/launch.jl $(design["config_dir"])/batch.toml",
        ], batch,
    )
    return files
end

"""
    main(design_path::AbstractString, output::AbstractString) -> String

Write the files of `generate(design_path)` into the new directory `output` and return it;
an existing `output` is refused before anything is written.
"""
function main(design_path::AbstractString, output::AbstractString)
    ispath(output) && throw(ArgumentError("$output exists; regenerate into an absent directory"))
    files = generate(design_path)
    mkpath(output)
    for (name, text) in files
        write(joinpath(output, name), text)
    end
    return output
end

if abspath(PROGRAM_FILE) == @__FILE__
    usage = "usage: julia --project tools/map_interpolation_configs.jl snapshot <design.toml> <results root> | configs <design.toml> <output directory>"
    (length(ARGS) == 3 && ARGS[1] in ("snapshot", "configs")) || error(usage)
    println(ARGS[1] == "snapshot" ? snapshot(ARGS[2], ARGS[3]) : main(ARGS[2], ARGS[3]))
end
