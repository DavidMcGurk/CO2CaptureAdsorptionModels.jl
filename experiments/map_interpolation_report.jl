# Report of the interpolation check of the item 7a map (docs/plans/mpc-official-runs.md,
# Sec. 3.7; kept run approved by the user, 2026-12-23): the N = 30 Newton steady state of each point of
# tools/map_interpolation_configs.jl, at the decision map_lookup gives between the map's
# nodes, against the purity target, grouped by how many P_I levels the point's nodes differ
# by. A diagnostic with no criterion. Reads finished runs, from the batch ID and the member
# labels (each point's name with the replicate suffix -r1), and writes only into its own run
# directory:
#
#     julia --project experiments/map_interpolation_report.jl experiments/configs/map_interpolation_report.toml
#
# Outputs: inputs.toml (the tracked files read, with their SHA-256), points.csv (one row per
# point) and summary.csv (counts and ranges by target, kind and P_I level step). Purity and
# recovery are fractions; t_ads in s, P_I in Pa.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using TOML: TOML

# Base.include: the reports are included into a bare Module() by the tests.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "execution.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "report_inputs.jl"))

const TOP_ENTRIES = ("seed", "execution", "inputs", "batch")
const INPUT_ENTRIES = ("index", "map")
const REPLICATE_SUFFIX = "-r1"
const POINTS_HEADER = [
    "name", "kind", "target", "nodes", "w", "y_feed", "flow_factor", "t_ads_s", "P_I_Pa", "P_I_level_step", "jump_pair",
    "run", "commit", "converged", "frozen", "fallback", "m1", "purity", "recovery", "Pu_target", "Pu_minus_target",
    "meets_target", "map_Pu", "Pu_minus_map",
]
const SUMMARY_HEADER = [
    "target", "kind", "P_I_level_step", "points", "m1_failed", "meets_target", "below_target", "Pu_minus_target_min",
    "Pu_minus_target_max", "Pu_minus_map_max_abs",
]

"""
    report_settings(config::AbstractDict) -> NamedTuple{(:inputs, :batch)}

The checked settings of a report config: `[inputs]` `index` and `map` (tracked paths,
relative to the repository) and `[batch]` `id`, the launcher batch of the points' runs.
Refuses, naming it, an unknown entry, a missing one and an empty or `"pending"` batch ID.
"""
function report_settings(config::AbstractDict)
    check_known_entries(config, TOP_ENTRIES; table_name = "the top level")
    inputs = config_table(config, "inputs")
    check_known_entries(inputs, INPUT_ENTRIES; table_name = "inputs")
    for name in INPUT_ENTRIES
        get(inputs, name, nothing) isa AbstractString || throw(ArgumentError("[inputs] $name must name a tracked file"))
    end
    batch = config_table(config, "batch")
    check_known_entries(batch, ("id",); table_name = "batch")
    id = get(batch, "id", nothing)
    (id isa AbstractString && !isempty(id) && id != "pending") ||
        throw(ArgumentError("[batch] id = $(repr(id)): name the launcher batch of the points' runs"))
    return (; inputs = Dict{String, String}(inputs), batch = String(id))
end

"""
    check_clean(run_id::AbstractString, provenance::AbstractDict) -> Nothing

Refuse, naming the run, a provenance without `dirty = false` and `on_origin_main = true`.
"""
function check_clean(run_id::AbstractString, provenance::AbstractDict)
    get(provenance, "dirty", nothing) === false ||
        throw(ArgumentError("run $run_id: dirty = $(repr(get(provenance, "dirty", nothing))), not false"))
    get(provenance, "on_origin_main", nothing) === true ||
        throw(ArgumentError("run $run_id: on_origin_main = $(repr(get(provenance, "on_origin_main", nothing))), not true"))
    return nothing
end

"""
    m1_ok(converged::Bool, fallback::AbstractString) -> Bool

Criterion M1 for one Newton route solve: Newton's method converged and the fallback cycles
did not reach their cap (experiments/iso_purity_cell.jl `m1_ok`).

Ref: [mpc-official-runs plan, Sec. 3.7 M1, amended 2026-12-16]
"""
m1_ok(converged::Bool, fallback::AbstractString) = converged && fallback != "cap"

"""
    map_purity(path::AbstractString) -> Dict{Tuple{String, String}, Float64}

The steady purity (1) of the map's chosen point at each (target, node) of the map.csv at
`path` (`Pu_<t>`), for the targets not written pending; lines starting with `#` are skipped.
"""
function map_purity(path::AbstractString)
    lines = [l for l in readlines(path) if !startswith(l, "#") && !isempty(l)]
    header = csv_fields(first(lines))
    purity = Dict{Tuple{String, String}, Float64}()
    for line in lines[2:end]
        row = Dict(zip(header, csv_fields(line)))
        for t in CO2CaptureAdsorptionModels.USS_MAP_TARGETS
            text = row[CO2CaptureAdsorptionModels.uss_map_column("Pu", t)]
            isempty(text) || (purity[(t, row["node"])] = parse(Float64, text))
        end
    end
    return purity
end

"""
    point_row(point::AbstractDict, run::NamedTuple, steady::NamedTuple, map_Pu::Union{Nothing, Float64}) -> Vector{Any}

The points.csv row of an index.csv `point` with its run and steady state: Pu − target, and
whether Pu ≥ target where the solve passes M1 (empty otherwise); for a node, the map's
purity there and Pu − map Pu.
"""
function point_row(point::AbstractDict, run::NamedTuple, steady::NamedTuple, map_Pu::Union{Nothing, Float64})
    Pu, Re = steady.row["purity"], steady.row["recovery"]
    target = parse(Float64, point["Pu_target"])
    return Any[
        point["name"], point["kind"], point["target"], point["nodes"], point["w"], point["y_feed"], point["flow_factor"],
        point["t_ads_s"], point["P_I_Pa"], point["P_I_level_step"], point["jump_pair"], run.run_id, run.provenance["commit"],
        steady.converged, steady.frozen, steady.fallback, steady.m1, Pu, Re, target, Pu - target,
        steady.m1 ? Pu >= target : nothing, map_Pu, map_Pu === nothing ? nothing : Pu - map_Pu,
    ]
end

"""
    summary_rows(rows::AbstractVector) -> Vector{Vector{Any}}

summary.csv: per (target, kind, P_I level step), sorted, the number of points, of solves
failing M1, of M1 points meeting and missing the target, the least and greatest Pu − target
over the M1 points (empty without one), and for nodes the greatest |Pu − map Pu|.
"""
function summary_rows(rows::AbstractVector)
    column = Dict(name => k for (k, name) in enumerate(POINTS_HEADER))
    get_ = (r, name) -> r[column[name]]
    keys_ = sort!(unique((get_(r, "target"), get_(r, "kind"), parse(Int, get_(r, "P_I_level_step"))) for r in rows))
    return map(keys_) do (t, kind, step)
        group = [r for r in rows if (get_(r, "target"), get_(r, "kind"), parse(Int, get_(r, "P_I_level_step"))) == (t, kind, step)]
        passing = [r for r in group if get_(r, "m1")]
        d = [get_(r, "Pu_minus_target") for r in passing]
        map_d = [abs(get_(r, "Pu_minus_map")) for r in group if get_(r, "Pu_minus_map") !== nothing]
        Any[
            t, kind, step, length(group), length(group) - length(passing), count(r -> get_(r, "meets_target"), passing),
            count(r -> !get_(r, "meets_target"), passing), isempty(d) ? nothing : minimum(d), isempty(d) ? nothing : maximum(d),
            isempty(map_d) ? nothing : maximum(map_d),
        ]
    end
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Write the report of the config at `config_path` (`report_settings`) into a new run directory
under `root` and return it. Every point of the tracked index.csv is read from the batch's
member labelled with its name and `-r1`, which must be a finished run on a clean tree on
origin/main whose config.toml is byte for byte the tracked config beside index.csv; a batch
member that is not a point, a point without a member, and a point named twice are refused. Inputs are checked
before the run directory is made.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = report_settings(config)
    apply_execution(config)
    index_path = tracked_file(repository, settings.inputs["index"])
    map_path = tracked_file(repository, settings.inputs["map"])
    index = read_table(index_path; complete = true)
    isempty(index) && throw(ArgumentError("$(settings.inputs["index"]) has no points"))
    purity = map_purity(map_path)
    batch = load_batch(root, settings.batch)
    names = [p["name"] for p in index]
    allunique(names) ||
        throw(ArgumentError("$(settings.inputs["index"]): the points $(unique(n for n in names if count(==(n), names) > 1)) appear more than once"))
    extra = [m["label"] for m in batch.members if !(chopsuffix(m["label"], REPLICATE_SUFFIX) in names)]
    isempty(extra) || throw(ArgumentError("batch $(batch.id): members $(extra) are not points of $(settings.inputs["index"])"))
    config_dir = dirname(settings.inputs["index"])
    config_paths = String[]
    rows = Vector{Any}[]
    for point in index
        run = batch_run(root, batch, point["name"] * REPLICATE_SUFFIX)
        check_clean(run.run_id, run.provenance)
        tracked = joinpath(config_dir, point["name"] * ".toml")
        push!(config_paths, tracked)
        run_config = joinpath(run.directory, "config.toml")
        isfile(run_config) || throw(ArgumentError("run $(run.run_id): no config.toml"))
        file_sha256(run_config) == file_sha256(tracked_file(repository, tracked)) ||
            throw(ArgumentError("run $(run.run_id): config.toml is not $tracked"))
        (; row, frozen) = steady_row(run.directory)
        css_path = joinpath(run.directory, "css.csv")
        steady = only(r for r in read_table(css_path; complete = true) if r["phase"] == "steady")
        steady["converged"] in ("true", "false") ||
            throw(ArgumentError("$css_path: steady row has converged = $(repr(steady["converged"])), not true or false"))
        converged = steady["converged"] == "true"
        state = (; row, frozen, converged, fallback = steady["fallback"], m1 = m1_ok(converged, steady["fallback"]))
        map_Pu = point["kind"] == "node" ? purity[(point["target"], point["nodes"])] : nothing
        push!(rows, point_row(point, run, state, map_Pu))
    end

    run = start_run(
        "map_interpolation_report", config_path; root, repository,
        purpose = "report of the interpolation check of the item 7a map; reads finished runs, not a model run",
    )
    entries = Dict{String, Any}("results_root" => abspath(root), "batch" => batch.id, "points" => length(index))
    paths = [settings.inputs["index"]; settings.inputs["map"]; config_paths]
    write_output(run, "inputs.toml", inputs_text(repository, paths; entries))
    write_output(run, "points.csv", csv_text(POINTS_HEADER, rows))
    write_output(run, "summary.csv", csv_text(SUMMARY_HEADER, summary_rows(rows)))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/map_interpolation_report.jl <config.toml>")
    main(only(ARGS))
end
