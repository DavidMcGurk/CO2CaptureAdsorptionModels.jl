# Snapshot of a kept item 7a report's u_ss(d) map (docs/plans/mpc-closed-loop-harness.md,
# amendment 3 of 2026-12-30, W46, change 8 (B) and detail 9 (b) of 2026-12-31), for the
# baseline rung, whose runs read it on the cluster, where results/ is not: two tracked
# files, the report's map.csv byte for byte below `# snapshot` lines, and each node's P_I
# level at t2 from its diagnostics.csv. Only a clean run from a commit on origin/main with
# t2 not pending is adopted. Nothing is written if any check fails.
#
#     julia --project tools/uss_map_snapshot.jl results/<report run ID> tools/uss_map_january.csv tools/uss_map_january_levels.csv
using CO2CaptureAdsorptionModels
using SHA: sha256
using TOML: TOML

"""
    SNAPSHOT_TARGET -> String

The target whose levels are copied: t2, the map's target in January (question 4 (b), 2026-12-16).
"""
const SNAPSHOT_TARGET = "t2"

"""
    reference_v_feed(report_dir::AbstractString) -> Float64

The design v_feed (m s⁻¹) that the report's flow factors multiply: that of the cells' Table
6 row at the report's P_L (`inputs.toml` `P_L_Pa`, Pa), as the report's `nominal_decision`
forms it (`haghpanah2013_parameters(table6_operating(P_L)).operating.v_feed`), since the
cells run with that case's v_feed and no v_feed departure (experiments/iso_purity_cell.jl).
`ArgumentError` naming the file if `P_L_Pa` is missing.
"""
function reference_v_feed(report_dir::AbstractString)
    path = joinpath(report_dir, "inputs.toml")
    isfile(path) || throw(ArgumentError("no inputs.toml in the report directory $(repr(report_dir))"))
    inputs = TOML.parsefile(path)
    P_L = get(inputs, "P_L_Pa", nothing)
    P_L isa Real || throw(ArgumentError("$path has no P_L_Pa (Pa), from which the cells' design v_feed follows"))
    return haghpanah2013_parameters(table6_operating(P_L)).operating.v_feed
end

"""
    level_rows(path::AbstractString, uss_map::UssMap) -> Vector{String}

The lines `node,P_I_level` of the diagnostics.csv at `path` for `SNAPSHOT_TARGET`, one per
node of `uss_map` in (y_feed, flow_factor) order, each level's text as the file writes
it. `ArgumentError` naming the file if it has no `P_I_level`, `node` or `target` column or
a node of the map has no row, or two.
"""
function level_rows(path::AbstractString, uss_map::UssMap)
    lines = filter(l -> !isempty(l) && !startswith(l, "#"), readlines(path))
    isempty(lines) && throw(ArgumentError("$path has no header"))
    header = split(first(lines), ',')
    for column in ("node", "target", "P_I_level")
        column in header || throw(ArgumentError("$path has no $column column; the levels are read from P_I_level at $SNAPSHOT_TARGET"))
    end
    k_node, k_target, k_level = (findfirst(==(c), header) for c in ("node", "target", "P_I_level"))
    found = Dict{String, Vector{String}}()
    for line in lines[2:end]
        fields = split(line, ',')
        fields[k_target] == SNAPSHOT_TARGET || continue
        push!(get!(found, String(fields[k_node]), String[]), String(fields[k_level]))
    end
    rows = String[]
    for i in eachindex(uss_map.y_feed), j in eachindex(uss_map.flow_factor)
        node = "y$(i)_f$(j)"
        values = get(found, node, String[])
        length(values) == 1 || throw(ArgumentError("$path has $(length(values)) $SNAPSHOT_TARGET rows for node $node, not one"))
        push!(rows, "$node,$(only(values))")
    end
    return rows
end

"""
    main(report_dir::AbstractString, map_output::AbstractString, levels_output::AbstractString) -> Tuple{String, String}

Write the snapshot pair of the item 7a report at `report_dir` (`uss_snapshot_text`):
`map_output`, its map.csv byte for byte, the header naming the run ID (`source_run`),
`source_sha256` and `diagnostics_sha256` (the SHA-256 of map.csv and diagnostics.csv) and
`v_feed_reference_m_s` (`reference_v_feed`); `levels_output`, `node,P_I_level` at t2 per
node (`level_rows`), the header naming the run ID, the SHA-256 of diagnostics.csv
(`source_sha256`) and the `target`. Refused, with nothing written, if the run's provenance
records a dirty tree or a commit not on origin/main, map.csv does not read
(`read_uss_map`) or has t2 pending, or diagnostics.csv lacks the levels. Returns the two paths.
"""
function main(report_dir::AbstractString, map_output::AbstractString, levels_output::AbstractString)
    dir = abspath(report_dir)
    run_id = basename(rstrip(dir, '/'))
    provenance_path = joinpath(dir, "provenance.toml")
    isfile(provenance_path) || throw(ArgumentError("no provenance.toml in the report directory $(repr(report_dir))"))
    provenance = TOML.parsefile(provenance_path)
    dirty = get(provenance, "dirty", nothing)
    dirty === false || throw(ArgumentError("the run $run_id records dirty = $(repr(dirty)) in its provenance; only a clean run is adopted"))
    on_main = get(provenance, "on_origin_main", nothing)
    on_main === true ||
        throw(ArgumentError("the run $run_id records on_origin_main = $(repr(on_main)); only a run from origin/main is adopted"))
    map_path, diagnostics_path = joinpath(dir, "map.csv"), joinpath(dir, "diagnostics.csv")
    isfile(diagnostics_path) || throw(ArgumentError("no diagnostics.csv in the report directory $(repr(report_dir))"))
    uss_map = read_uss_map(map_path)
    SNAPSHOT_TARGET in uss_map.pending &&
        throw(ArgumentError("$SNAPSHOT_TARGET is pending in $map_path; a pending target has no values to snapshot"))
    rows = level_rows(diagnostics_path, uss_map)
    v_feed_reference = reference_v_feed(dir)
    map_body = read(map_path, String)
    diagnostics_sha256 = bytes2hex(open(sha256, diagnostics_path))
    note = "written by tools/uss_map_snapshot.jl from results/$run_id; do not edit"
    map_text = uss_snapshot_text(
        [
            "source_run" => run_id, "source_sha256" => bytes2hex(sha256(map_body)), "diagnostics_sha256" => diagnostics_sha256,
            "v_feed_reference_m_s" => string(v_feed_reference),
        ],
        map_body; note,
    )
    levels_text = uss_snapshot_text(
        ["source_run" => run_id, "source_sha256" => diagnostics_sha256, "target" => SNAPSHOT_TARGET],
        join(["node,P_I_level"; rows] .* "\n"); note,
    )
    write(map_output, map_text)
    write(levels_output, levels_text)
    return map_output, levels_output
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 3 || error("usage: julia --project tools/uss_map_snapshot.jl results/<report run ID> <map snapshot.csv> <levels snapshot.csv>")
    println.(main(ARGS...))
end
