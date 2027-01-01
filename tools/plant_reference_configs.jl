# Config tool of the plant-reference sweep, item 7b (docs/plans/mpc-official-runs.md, Secs. 4,
# 6.4 with its amendments of 2026-12-23 and 2026-12-31; test list
# docs/plans/mpc-official-runs-tests.md, items 7b and 4, rows RF1 (a)-(i), RF2, RF3 (a)-(d)),
# in two steps:
#
# 1. `snapshot` reads the kept runs named in the input file's [runs] under a results root and
#    writes the tracked snapshot `inputs` (tools/plant_reference_inputs.toml) with the SHA-256
#    of every file read: `[timing]`, the Mac basis of one plant Newton route (RD7; the plant
#    run's load and build, compile and solve times and its peak memory, and the cycle of its
#    parameters); `[ratio]`, copied from the tracked file the input names with its SHA-256
#    (decision 8); `[pg_bar]`, the PG report's E_T bar and its denominator at the plant
#    numerics (RD11); `[measurement]`, the measured 7b member once its run is named.
#    `verify` checks that the files read are unchanged. The cluster has no results/, and the
#    tests regenerate the configs from the snapshot alone.
# 2. `configs` writes, into an absent directory (experiments/configs/plant_reference), from
#    the input file, the launch design, the nominal-point snapshot it names, the retune config
#    and the snapshot of step 1: one experiments/iso_purity_cell.jl config per 7a node and P_I
#    level on the frozen plant, `dt_resolution_design` at the design node (RD2, the node of
#    experiments/common/design_node.jl) and `dt_resolution_other` elsewhere, one target and the
#    energy series on (decision 2 (a)); `batch.toml`, the Mac launcher batch; and
#    `cluster/plant_reference.toml`, the array manifest with its projected walltime, memory
#    and core-hours per resolution class. For each mismatched draw of the input's [b1]
#    `plants` (B1, plan Sec. 6.4 amended 2026-12-28; 7b PR A2): `b1/<plant>/`, the nominal
#    members at the six on-relation nodes (y_table[i], flow_table[i]) of the launch design
#    with the draw's isotherm factors (`january_plant_factors` of the January config tool, on
#    the launch design's [[plants]] and the [[new_plants]] of the January design that [b1]
#    names; plan Sec. 6.4 amended 2027-01-01) and the energy series off, and their Mac batch
#    file; and
#    `cluster/plant_reference_b1_<plant>.toml`, the draw's array manifest.
#
# Generated files, never edited by hand:
#     julia --project tools/plant_reference_configs.jl snapshot tools/plant_reference_design.toml results
#     julia --project tools/plant_reference_configs.jl verify tools/plant_reference_design.toml results
#     julia --project tools/plant_reference_configs.jl configs tools/plant_reference_design.toml experiments/configs/plant_reference
using CO2CaptureAdsorptionModels: CO2CaptureAdsorptionModels, apply_departures, haghpanah2013_parameters, table6_operating
using SHA: sha256
using TOML: TOML

# Item 7a's config tool (its design point, model tables, cell configs and run readers) and,
# through it, the bisection's grid and evaluation bound, in a module of its own: it defines
# its own `main`. Base.include: the tests include this file into a bare Module(), which has
# no `include`.
const ISO = Module(:IsoPurityConfigs)
Base.include(ISO, joinpath(@__DIR__, "iso_purity_configs.jl"))
const CHAIN = ISO.CHAIN
# The January config tool, whose `january_plant_factors` draws each plant's isotherm factors,
# the launch design's and the January design's new draws alike (B1, RF1 (g); user,
# 2027-01-01, option (a)).
const JANUARY_CONFIGS = Module(:JanuaryConfigs)
Base.include(JANUARY_CONFIGS, joinpath(@__DIR__, "closed_loop_configs.jl"))
# The design-node rule shared with the 7a and 7b reports (RF1 (b)).
Base.include(@__MODULE__, joinpath(@__DIR__, "..", "experiments", "common", "design_node.jl"))

const TOOL = "tools/plant_reference_configs.jl"
const CELL_SCRIPT = ISO.CELL_SCRIPT
const MIB_BYTES = ISO.MIB_BYTES
const BATCH_FILE = "batch.toml"
const MANIFEST_FILE = "cluster/plant_reference.toml"
const B1_DIR = "b1"
# The unit of E_T in the PG report's targets.csv and observables.csv, the report's basis.
const ENERGY_UNIT = "J/kg"
# Decision 2 (a): every nominal member writes its energy series; B1's members do not (plan
# Sec. 6.4 amended 2026-12-28).
const ENERGY_SERIES = true
const B1_ENERGY_SERIES = false
# RD1: 7b bisects one purity target on the plant.
const TARGETS = 1
const SECONDS_PER_HOUR = 3600

# The entries of the input file (tools/plant_reference_design.toml), by table ("" for the
# top level), each with its type and unit; the input holds exactly these (`read_input`).
const INPUT_SCHEMA = Dict{String, Dict{String, Tuple{Type, String}}}(
    "" => Dict(
        "design" => (AbstractString, "path"), "retune_config" => (AbstractString, "path"),
        "inputs" => (AbstractString, "path"), "config_dir" => (AbstractString, "path"),
    ),
    "cell" => Dict(
        "target_purity" => (Real, "1"), "P_I_levels" => (Integer, "1"), "dt_resolution_design" => (Real, "s"),
        "dt_resolution_other" => (Real, "s"),
    ),
    "runs" => Dict("plant_run" => (AbstractString, "run ID"), "pg_report" => (AbstractString, "run ID")),
    "ratio" => Dict("source" => (AbstractString, "path")),
    "pg_bar" => Dict("combined" => (AbstractString, "name"), "route" => (AbstractString, "name"), "id" => (AbstractString, "name")),
    "cluster" => Dict("safety_factor" => (Real, "1"), "default_memory_bytes" => (Integer, "bytes")),
    "measurement" => Dict("member" => (AbstractString, "name"), "run" => (AbstractString, "run ID")),
    "batch" => Dict("concurrency" => (Integer, "1")),
    "b1" => Dict("plants" => (AbstractVector, "plant names"), "january_design" => (AbstractString, "path")),
)

"""
    read_input(input_path::AbstractString) -> Dict{String, Any}

The input file at `input_path`, parsed and checked against `INPUT_SCHEMA`: an
`ArgumentError` naming the file and the table or entry for an unknown or missing table, an
unknown entry (with its value) or a missing one, or an entry of the wrong type (a Bool is
not a number), with the entry's unit. Values are checked later, where they are used.
"""
function read_input(input_path::AbstractString)
    input = TOML.parsefile(input_path)
    label = (table::AbstractString, name::AbstractString) -> isempty(table) ? name : "[$table] $name"
    tables = sort!([name for name in keys(INPUT_SCHEMA) if !isempty(name)])
    top = INPUT_SCHEMA[""]
    unknown = sort!([name for name in keys(input) if !(haskey(top, name) || name in tables)])
    isempty(unknown) || throw(ArgumentError("$input_path: unknown tables or entries $(join(unknown, ", ")); the tables are $(join(tables, ", "))"))
    for name in tables
        haskey(input, name) || throw(ArgumentError("$input_path: missing table [$name]"))
        input[name] isa AbstractDict || throw(ArgumentError("$input_path: $name = $(repr(input[name])) must be a table [$name]"))
    end
    for (table, schema) in INPUT_SCHEMA
        entries = isempty(table) ? Dict(k => v for (k, v) in input if !(k in tables)) : input[table]
        extra = sort!([name for name in keys(entries) if !haskey(schema, name)])
        isempty(extra) || throw(
            ArgumentError(
                "$input_path: unknown entries $(join(["$(label(table, name)) = $(repr(entries[name]))" for name in extra], ", ")); " *
                    "the entries are $(join(sort!(collect(keys(schema))), ", "))"
            )
        )
        for (name, (type, unit)) in schema
            haskey(entries, name) || throw(ArgumentError("$input_path: missing entry $(label(table, name)) ($unit)"))
            value = entries[name]
            (value isa type && !(value isa Bool)) ||
                throw(ArgumentError("$input_path: $(label(table, name)) = $(repr(value)) ($unit) must be of type $type"))
        end
    end
    return input
end

"""
    repository_file(name::AbstractString) -> String

The path of `name`, relative to the repository root unless absolute (the 7a tool's rule).
"""
repository_file(name::AbstractString) = ISO.repository_file(name)

"""
    file_sha256(path::AbstractString) -> String

The SHA-256 of the file at `path`, in hexadecimal.
"""
file_sha256(path::AbstractString) = ISO.file_sha256(path)

"""
    csv_rows(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the comma-separated file at `path` (no quoted fields), each by column name, as
text; an `ArgumentError` naming the file and line for a row with another number of fields.
"""
function csv_rows(path::AbstractString)
    lines = filter(!isempty, readlines(path))
    header = split(first(lines), ',')
    return map(enumerate(lines[2:end])) do (k, line)
        fields = split(line, ',')
        length(fields) == length(header) ||
            throw(ArgumentError("$path, line $(k + 1): $(length(fields)) fields, not the header's $(length(header))"))
        Dict(String(name) => String(field) for (name, field) in zip(header, fields))
    end
end

"""
    finished_run(results::AbstractString, run::AbstractString, role::AbstractString) -> Nothing

Refuse, naming the run and its `role`, a run under `results` that is not finished on a
clean tree.
"""
function finished_run(results::AbstractString, run::AbstractString, role::AbstractString)
    ISO.finished_clean(results, run) || throw(ArgumentError("the $role $run is not a finished clean run under $results"))
    return nothing
end

"""
    plant_tables(input::AbstractDict) -> Dict{String, Any}

The model tables of every member (plan Sec. 2.1 "Plant"): `model_tables` of the retune config
at the launch design's `[numerics]` ncells and max_dt (s). Refuses, naming the entry, tables
that are not the launch design's frozen plant: first_dt = first_dt_factor × max_dt (s),
nonlinear_tolerance (1) equal to `[numerics]` and `[css]` nonlinear_tolerance,
keep_step_pattern equal to `[css]` keep_step_pattern, and each `[css]` entry equal to the
design's entry of the same name.
"""
function plant_tables(input::AbstractDict)
    design = TOML.parsefile(repository_file(input["design"]))
    retune = TOML.parsefile(repository_file(input["retune_config"]))
    numerics, css = design["numerics"], design["css"]
    tables = ISO.model_tables(retune, numerics["ncells"], numerics["max_dt"])
    n = tables["numerics"]
    n["first_dt"] === numerics["first_dt_factor"] * numerics["max_dt"] ||
        throw(ArgumentError("the plant's first_dt = $(n["first_dt"]) s is not first_dt_factor × max_dt of $(input["design"])"))
    n["nonlinear_tolerance"] === numerics["nonlinear_tolerance"] === css["nonlinear_tolerance"] ||
        throw(ArgumentError("the plant's nonlinear_tolerance = $(n["nonlinear_tolerance"]) is not [numerics] and [css] nonlinear_tolerance of $(input["design"])"))
    n["keep_step_pattern"] === css["keep_step_pattern"] ||
        throw(ArgumentError("the plant's keep_step_pattern = $(n["keep_step_pattern"]) is not [css] keep_step_pattern of $(input["design"])"))
    for (key, value) in tables["css"]
        (haskey(css, key) && (value isa AbstractString ? value == css[key] : value === css[key])) ||
            throw(ArgumentError("the plant's [css] $key = $(repr(value)) is not [css] $key of $(input["design"])"))
    end
    return tables
end

"""
    plant_run_cycle(config::AbstractDict, run::AbstractString, factor::Real) -> Real

The cycle duration (s) of the plant run `run` with config `config`, t_press + t_ads + t_bd +
t_evac of its haghpanah2013 Table 6 row (`[case]` P_L in Pa) with its departures applied.
Refuses, naming the run, a case other than that set, and departures other than
`operating.t_ads` alone with the nominal factor `factor` (1, compared bitwise).
"""
function plant_run_cycle(config::AbstractDict, run::AbstractString, factor::Real)
    case = config["case"]
    (get(case, "spec", nothing) == "haghpanah2013" && get(case, "parameter_set", nothing) == "table6") ||
        throw(ArgumentError("the plant run $run has [case] $(repr(case)), not haghpanah2013 table6"))
    departures = get(config, "departures", Dict{String, Any}())
    (collect(keys(departures)) == ["operating"] && collect(keys(departures["operating"])) == ["t_ads"]) ||
        throw(ArgumentError("the plant run $run has departures $(repr(departures)), not operating.t_ads alone"))
    run_factor = departures["operating"]["t_ads"]
    run_factor === factor ||
        throw(ArgumentError("the plant run $run has operating.t_ads factor $run_factor (1), not the nominal snapshot's t_ads_factor $factor (1)"))
    p, _ = apply_departures(haghpanah2013_parameters(table6_operating(case["P_L"])), [(:operating, :t_ads) => run_factor])
    return ISO.cycle_duration(p.operating)
end

"""
    plant_timing(input::AbstractDict, results::AbstractString) -> Dict{String, Any}

`[timing]` of the snapshot (RD7), by the rule of tools/iso_purity_configs.jl
`snapshot_inputs`: from the plant run under `results`, load and build time (built -
script_start of load_timing.toml), compile time (sum of timing.csv compile_s) and solve time
(sum of wall_s minus compile time), all in s, the peak memory (bytes), `basis_cycle_s`
(`plant_run_cycle`, s) and the SHA-256 of the three files read. Refuses a run that is not
finished clean or whose `[numerics]` is not at the plant's ncells and max_dt, naming both.
"""
function plant_timing(input::AbstractDict, results::AbstractString)
    run = input["runs"]["plant_run"]
    finished_run(results, run, "plant run")
    plant = plant_tables(input)["numerics"]
    timing_path = ISO.run_file(results, run, "timing.csv")
    load_path = ISO.run_file(results, run, "load_timing.toml")
    config_path = ISO.run_file(results, run, "config.toml")
    config = TOML.parsefile(config_path)
    numerics = config["numerics"]
    (numerics["ncells"] == plant["ncells"] && numerics["max_dt"] == plant["max_dt"]) || throw(
        ArgumentError(
            "the plant run $run is at ncells = $(numerics["ncells"]), max_dt = $(numerics["max_dt"]) s, " *
                "not the plant's ncells = $(plant["ncells"]), max_dt = $(plant["max_dt"]) s"
        )
    )
    basis_cycle_s = plant_run_cycle(config, run, ISO.nominal_factor(input))
    rows = csv_rows(timing_path)
    compile = sum(parse(Float64, r["compile_s"]) for r in rows)
    load = TOML.parsefile(load_path)
    return Dict{String, Any}(
        "run" => run, "load_build_s" => load["built"] - load["script_start"], "compile_s" => compile,
        "solve_s" => sum(parse(Float64, r["wall_s"]) for r in rows) - compile,
        "maxrss_bytes" => maximum(parse(Int, r["maxrss_bytes"]) for r in rows), "basis_cycle_s" => basis_cycle_s,
        "timing_csv_sha256" => file_sha256(timing_path), "load_timing_sha256" => file_sha256(load_path),
        "config_sha256" => file_sha256(config_path),
    )
end

"""
    copied_ratio(input::AbstractDict) -> Dict{String, Any}

`[ratio]` of the snapshot (decision 8): every entry of `[ratio]` of the tracked file that the
input's `[ratio] source` names, unchanged, with `source` (that path) and `source_sha256`
(its SHA-256).
"""
function copied_ratio(input::AbstractDict)
    source = input["ratio"]["source"]
    path = repository_file(source)
    ratio = Dict{String, Any}(TOML.parsefile(path)["ratio"])
    (haskey(ratio, "source") || haskey(ratio, "source_sha256")) &&
        throw(ArgumentError("[ratio] of $source already holds source or source_sha256"))
    ratio["source"] = source
    ratio["source_sha256"] = file_sha256(path)
    return ratio
end

"""
    only_row(rows::AbstractVector, path::AbstractString, key::AbstractString) -> Dict{String, String}

The one row of `rows` (read from `path`), or an `ArgumentError` naming the file, the `key`
and the number of rows found.
"""
function only_row(rows::AbstractVector, path::AbstractString, key::AbstractString)
    length(rows) == 1 || throw(ArgumentError("$path: $(length(rows)) rows for $key, not one"))
    return only(rows)
end

"""
    energy_unit(row::AbstractDict, column::AbstractString, path::AbstractString) -> String

The unit in `column` of `row` (read from `path`), which must be J/kg; an `ArgumentError`
naming the file and the unit otherwise.
"""
function energy_unit(row::AbstractDict, column::AbstractString, path::AbstractString)
    row[column] == ENERGY_UNIT || throw(ArgumentError("$path: the row's $column is $(repr(row[column])), not $ENERGY_UNIT"))
    return row[column]
end

"""
    pg_bar(input::AbstractDict, results::AbstractString) -> Dict{String, Any}

`[pg_bar]` of the snapshot (RD11, ER4): from the PG report under `results`, the targets.csv
row keyed on the input's `[pg_bar]` combined, route and id and on the plant's ncells and
max_dt (s) (`plant_tables`), and the observables.csv row with that row's `run` and the id.
Stores `report_run`, the key, the target row's `run`, `bar` (J/kg; the empty string when the
file's field is empty), `note`, `unit`, `ncells`, `max_dt_s`, the observable's `value`
(J/kg) and `value_unit`, and the SHA-256 of both files. Refuses an unfinished report, no
matching row or more than one in either file, and a unit other than J/kg.
"""
function pg_bar(input::AbstractDict, results::AbstractString)
    report = input["runs"]["pg_report"]
    finished_run(results, report, "PG report")
    key = input["pg_bar"]
    plant = plant_tables(input)["numerics"]
    ncells, max_dt = plant["ncells"], plant["max_dt"]
    targets_path = ISO.run_file(results, report, "targets.csv")
    observables_path = ISO.run_file(results, report, "observables.csv")
    keyed = (r::AbstractDict) -> r["combined"] == key["combined"] && r["route"] == key["route"] && r["id"] == key["id"] &&
        tryparse(Int, r["ncells"]) == ncells && tryparse(Float64, r["max_dt_s"]) == max_dt
    target_key = "(combined, route, id, ncells, max_dt_s) = ($(key["combined"]), $(key["route"]), $(key["id"]), $ncells, $max_dt s)"
    target = only_row(filter(keyed, csv_rows(targets_path)), targets_path, target_key)
    unit = energy_unit(target, "unit", targets_path)
    observable = only_row(
        filter(r -> r["run"] == target["run"] && r["id"] == key["id"], csv_rows(observables_path)), observables_path,
        "(run, id) = ($(target["run"]), $(key["id"]))",
    )
    value_unit = energy_unit(observable, "unit", observables_path)
    return Dict{String, Any}(
        "report_run" => report, "combined" => key["combined"], "route" => key["route"], "id" => key["id"],
        "run" => target["run"], "bar" => isempty(target["bar"]) ? "" : parse(Float64, target["bar"]), "note" => target["note"],
        "unit" => unit, "ncells" => ncells, "max_dt_s" => max_dt, "value" => parse(Float64, observable["value"]),
        "value_unit" => value_unit, "targets_csv_sha256" => file_sha256(targets_path),
        "observables_csv_sha256" => file_sha256(observables_path),
    )
end

"""
    measurement(input::AbstractDict, results::AbstractString) -> Dict{String, Any}

`[measurement]` of the snapshot (plan Sec. 4, amended 2026-12-18): the measured member and,
once the input names its run, that run's peak memory (bytes, from its provenance) and the
SHA-256 of its config and of its provenance; otherwise status `"pending"`.
"""
function measurement(input::AbstractDict, results::AbstractString)
    entry = Dict{String, Any}("member" => input["measurement"]["member"])
    run = input["measurement"]["run"]
    if isempty(run)
        entry["status"] = "pending"
    else
        finished_run(results, run, "measurement run")
        config_path = ISO.run_file(results, run, "config.toml")
        provenance_path = ISO.run_file(results, run, "provenance.toml")
        merge!(
            entry, Dict{String, Any}(
                "status" => "read", "run" => run, "config_sha256" => file_sha256(config_path),
                "maxrss_bytes" => TOML.parsefile(provenance_path)["maxrss_bytes"],
                "provenance_sha256" => file_sha256(provenance_path),
            ),
        )
    end
    return entry
end

"""
    snapshot_inputs(input_path::AbstractString, results::AbstractString) -> Dict{String, Any}

The snapshot of the input file at `input_path` and the runs it names under the results root
`results`: `[timing]` (`plant_timing`), `[ratio]` (`copied_ratio`), `[pg_bar]` (`pg_bar`)
and `[measurement]` (`measurement`). The input file is checked first (`read_input`).
"""
function snapshot_inputs(input_path::AbstractString, results::AbstractString)
    input = read_input(input_path)
    return Dict{String, Any}(
        "timing" => plant_timing(input, results), "ratio" => copied_ratio(input), "pg_bar" => pg_bar(input, results),
        "measurement" => measurement(input, results),
    )
end

"""
    verify_snapshot(inputs::AbstractDict, results::AbstractString) -> Nothing

Refuse, naming the file, any file of the snapshot `inputs` under `results` whose SHA-256
differs from the one recorded: timing.csv, load_timing.toml and config.toml of the plant run,
targets.csv and observables.csv of the PG report, and the measured member's config.toml and
provenance.toml once read.
"""
function verify_snapshot(inputs::AbstractDict, results::AbstractString)
    timing, pg = inputs["timing"], inputs["pg_bar"]
    files = [
        (timing["run"], "timing.csv", timing["timing_csv_sha256"]),
        (timing["run"], "load_timing.toml", timing["load_timing_sha256"]),
        (timing["run"], "config.toml", timing["config_sha256"]),
        (pg["report_run"], "targets.csv", pg["targets_csv_sha256"]),
        (pg["report_run"], "observables.csv", pg["observables_csv_sha256"]),
    ]
    m = inputs["measurement"]
    if m["status"] == "read"
        push!(files, (m["run"], "config.toml", m["config_sha256"]), (m["run"], "provenance.toml", m["provenance_sha256"]))
    end
    for (run, name, recorded) in files
        path = ISO.run_file(results, run, name)
        file_sha256(path) == recorded || throw(ArgumentError("$path: its SHA-256 differs from the snapshot's $recorded"))
    end
    return nothing
end

"""
    snapshot(input_path::AbstractString, results::AbstractString) -> String

Write `snapshot_inputs(input_path, results)` to the input file's `inputs` path, with a header
naming the tool, and return that path.
"""
function snapshot(input_path::AbstractString, results::AbstractString)
    input = read_input(input_path)
    path = repository_file(input["inputs"])
    inputs = snapshot_inputs(input_path, results)
    open(path, "w") do io
        println(io, "# Written by $TOOL snapshot from tools/$(basename(input_path)) and the runs it names; do not edit.")
        println(io, "# Inputs of the plant-reference configs read from results/ (docs/plans/mpc-official-runs.md, Secs. 4, 6.4; RD7, RD11).")
        TOML.print(io, inputs; sorted = true)
    end
    return path
end

"""
    with_resolution(input::AbstractDict, Δ::Real) -> Dict{String, Any}

A copy of `input` whose `[cell]` has `dt_resolution` = Δ (s), the one entry that
tools/iso_purity_configs.jl `design_point` reads for its grid.
"""
function with_resolution(input::AbstractDict, Δ::Real)
    adapted = Dict{String, Any}(input)
    adapted["cell"] = merge(input["cell"], Dict{String, Any}("dt_resolution" => Δ))
    return adapted
end

"""
    positive_resolution(input::AbstractDict, entry::AbstractString) -> Real

The `[cell]` entry `entry`, a time step (s) > 0; an `ArgumentError` naming it and its value
in s otherwise.
"""
function positive_resolution(input::AbstractDict, entry::AbstractString)
    Δ = input["cell"][entry]
    (Δ isa Real && !(Δ isa Bool) && Δ > 0) || throw(ArgumentError("[cell] $entry = $Δ s must be a positive time step"))
    return Δ
end

"""
    resolution_steps(entry::AbstractString, Δ::Real, t_box::Tuple{Real, Real}, t_nominal::Real) -> Int

The grid steps of the decision box `t_box` (s) at the `[cell]` resolution `entry` = Δ (s);
an `ArgumentError` naming the entry and its value in s if the box end or the nominal t_ads
`t_nominal` (s) is not on the grid from the box's low end (`grid_steps`).
"""
function resolution_steps(entry::AbstractString, Δ::Real, t_box::Tuple{Real, Real}, t_nominal::Real)
    return try
        CHAIN.grid_steps(t_box[1], t_nominal, Δ)
        CHAIN.grid_steps(t_box[1], t_box[2], Δ)
    catch caught
        caught isa ArgumentError || rethrow()
        throw(ArgumentError("[cell] $entry = $Δ s does not fit the box [$(t_box[1]), $(t_box[2])] s with the nominal t_ads = $t_nominal s: $(caught.msg)"))
    end
end

"""
    plant_point(input::AbstractDict) -> NamedTuple

The point of the configs: tools/iso_purity_configs.jl `design_point` (the retune config, the
Table 6 row, the nominal t_ads and factor, the decision box, the P_I levels and the 7a feed
axes) at `dt_resolution_design`, with `Δ_design` and `Δ_other` (s), their grid steps
`steps_design` and `steps_other`, the model tables (`plant_tables`), the nominal decision
(`nominal_decision`) and `node`, the design node (`design_node`). Refuses, before anything is
written, a resolution <= 0 or off the box grid, naming it in s, and a design feed that is not
a node, naming y_feed and the flow factor.
"""
function plant_point(input::AbstractDict)
    Δ_design = positive_resolution(input, "dt_resolution_design")
    Δ_other = positive_resolution(input, "dt_resolution_other")
    point = ISO.design_point(with_resolution(input, Δ_design))
    t_box = (point.t_box[1], point.t_box[2])
    steps_design = resolution_steps("dt_resolution_design", Δ_design, t_box, point.t_ads)
    steps_other = resolution_steps("dt_resolution_other", Δ_other, t_box, point.t_ads)
    nominal = nominal_decision(ISO.nominal_snapshot(input), point.retune["case"])
    node = design_node((; point.y_axis, point.f_axis), nominal)
    node === nothing && throw(
        ArgumentError(
            "the design feed, y_feed = $(nominal.y_design) (1) and flow factor 1 (1) (v_feed = $(nominal.v_design) m/s), " *
                "is not a node of the 7a axes y_feed = $(point.y_axis) (1) and flow factor = $(point.f_axis) (1)"
        )
    )
    return (; point..., Δ_design, Δ_other, steps_design, steps_other, tables = plant_tables(input), nominal, node)
end

"""
    projection(input::AbstractDict, inputs::AbstractDict, members_design::Integer, members_other::Integer) -> NamedTuple

The projected size of a set of `members_design` members at the design node and
`members_other` elsewhere (plan Sec. 4; the closed form of tools/iso_purity_configs.jl
`projection`) from the snapshot `inputs`, per resolution class:
the evaluation bound (`chain_evaluation_bound` of the class's grid, one target), and the
cluster time of one member, load and build plus compilation once plus the bound times the
plant's solve time scaled by the longest cycle in the box over `basis_cycle_s`, times the
cluster/Mac time ratio (s). `walltime_s`: the larger class's cluster time times the safety
factor, rounded up to whole s. Core-hours per class: members × cluster time / 3600 s h⁻¹.
Memory: the measured member's peak if read, else the plant run's, times max(1, the peak
ratio), over P7's memory fraction, whole MiB, at least `default_memory_bytes` (bytes).
"""
function projection(input::AbstractDict, inputs::AbstractDict, members_design::Integer, members_other::Integer)
    point = plant_point(input)
    timing, ratio = inputs["timing"], inputs["ratio"]
    evaluations_design = CHAIN.chain_evaluation_bound(point.steps_design, TARGETS)
    evaluations_other = CHAIN.chain_evaluation_bound(point.steps_other, TARGETS)
    o = point.row
    scale = (o.t_press + point.t_box[2] + o.t_bd + o.t_evac) / timing["basis_cycle_s"]
    mac_s = (evaluations::Integer) -> timing["load_build_s"] + timing["compile_s"] + evaluations * scale * timing["solve_s"]
    cluster = (evaluations::Integer) -> mac_s(evaluations) * ratio["time_ratio"]
    cluster_s_design, cluster_s_other = cluster(evaluations_design), cluster(evaluations_other)
    safety = input["cluster"]["safety_factor"]
    walltime_s = ceil(Int, max(cluster_s_design, cluster_s_other) * safety)
    measured = inputs["measurement"]["status"] == "read"
    peak = measured ? inputs["measurement"]["maxrss_bytes"] : timing["maxrss_bytes"]
    memory_bytes = max(
        input["cluster"]["default_memory_bytes"],
        MIB_BYTES * ceil(Int, peak * max(1.0, ratio["maxrss_ratio"]) / ratio["memory_fraction"] / MIB_BYTES),
    )
    return (;
        evaluations_design, evaluations_other, scale, cluster_s_design, cluster_s_other, safety, walltime_s, peak, measured,
        memory_bytes, members_design, members_other,
        core_hours_design = members_design * cluster_s_design / SECONDS_PER_HOUR,
        core_hours_other = members_other * cluster_s_other / SECONDS_PER_HOUR,
    )
end

"""
    projection(input::AbstractDict, inputs::AbstractDict) -> NamedTuple

The projection of the nominal sweep: the P_I levels at the design node, and every other node
of the 7a grid at each level.
"""
function projection(input::AbstractDict, inputs::AbstractDict)
    point = plant_point(input)
    members_design = length(point.P_levels)
    return projection(input, inputs, members_design, length(point.y_axis) * length(point.f_axis) * length(point.P_levels) - members_design)
end

"""
    relation_nodes(input::AbstractDict, point::NamedTuple) -> Vector{Tuple{Int, Int}}

The axis indices of the on-relation load points (y_table[i], flow_table[i]) of the launch
design's `[feed]`, in table order: B1's nodes (plan Sec. 6.4 amended 2026-12-28; RD5). An
`ArgumentError` naming the load point if one is not a node of the 7a axes of `point`.
"""
function relation_nodes(input::AbstractDict, point::NamedTuple)
    feed = TOML.parsefile(repository_file(input["design"]))["feed"]
    return map(zip(feed["y_table"], feed["flow_table"])) do (y, f)
        i, j = findfirst(==(y), point.y_axis), findfirst(==(f), point.f_axis)
        (i === nothing || j === nothing) && throw(
            ArgumentError("the load point y_feed = $y (1), flow factor = $f (1) of $(input["design"]) [feed] is not a node of the 7a axes")
        )
        (i, j)
    end
end

"""
    draw_projection(input::AbstractDict, inputs::AbstractDict) -> NamedTuple

The projection of one B1 draw (RF3 (d)): the P_I levels at each on-relation node
(`relation_nodes`), the design node's in the design class and the others' in the other.
"""
function draw_projection(input::AbstractDict, inputs::AbstractDict)
    point = plant_point(input)
    nodes = relation_nodes(input, point)
    at_design = count(==(point.node), nodes)
    n_P = length(point.P_levels)
    return projection(input, inputs, at_design * n_P, (length(nodes) - at_design) * n_P)
end

"""
    january_new_plants(input::AbstractDict) -> Vector{Any}

The `[[new_plants]]` (tables of `name` and `level`) of the January design that the input's
`[b1] january_design` names. An `ArgumentError` naming both paths if that design's
`launch_design` is not the input's `design`, whose `[[plants]]` the new draws continue.
"""
function january_new_plants(input::AbstractDict)
    path = input["b1"]["january_design"]
    january = TOML.parsefile(repository_file(path))
    january["launch_design"] == input["design"] || throw(
        ArgumentError(
            "[b1] january_design = $(repr(path)) has launch_design = $(repr(january["launch_design"])), not the input's design = $(repr(input["design"]))"
        )
    )
    return january["new_plants"]
end

"""
    b1_factors(input::AbstractDict) -> Dict{String, Vector{Pair{String, Float64}}}

The isotherm factors (1) of every plant of the launch design and of the January design's
new draws, by `january_plant_factors` of the January config tool, the function the January
configs use (plan Sec. 6.4 amended 2027-01-01).
"""
function b1_factors(input::AbstractDict)
    launch = TOML.parsefile(repository_file(input["design"]))
    return Base.invokelatest(JANUARY_CONFIGS.january_plant_factors, launch, january_new_plants(input))
end

"""
    b1_plants(input::AbstractDict) -> Vector{String}

The draws of the input's `[b1] plants`, checked against the launch design's `[[plants]]`
and the January design's `[[new_plants]]` (`january_new_plants`): each a non-empty string,
named once, a plant of either, and not at level "none" (the nominal plant's on-relation
cells are members of the nominal grid). An `ArgumentError` naming the entry and its value
otherwise. The table's entries and the list type are checked by `read_input`.
"""
function b1_plants(input::AbstractDict)
    plants = input["b1"]["plants"]
    known = [TOML.parsefile(repository_file(input["design"]))["plants"]; january_new_plants(input)]
    levels = Dict(String(p["name"]) => String(p["level"]) for p in known)
    for (k, name) in enumerate(plants)
        (name isa AbstractString && !isempty(name)) ||
            throw(ArgumentError("[b1] plants entry $k = $(repr(name)) must be a non-empty plant name"))
        haskey(levels, name) || throw(
            ArgumentError(
                "[b1] plants entry $(repr(name)) is not a plant of $(input["design"]) [[plants]] or $(input["b1"]["january_design"]) [[new_plants]]"
            )
        )
        levels[name] == "none" && throw(
            ArgumentError(
                "[b1] plants entry $(repr(name)) is at mismatch level \"none\": its on-relation cells are members of the nominal grid"
            )
        )
        count(==(name), plants) == 1 || throw(ArgumentError("[b1] plants entry $(repr(name)) is named twice"))
    end
    return String.(plants)
end

"""
    isotherm_departures(factors::AbstractVector{<:Pair}) -> Dict{String, Any}

The `[departures]` tables of the mismatch `factors` (`"group.field.component" => factor`, 1),
nested as `config_departures` reads them.
"""
function isotherm_departures(factors::AbstractVector{<:Pair})
    tables = Dict{String, Any}()
    for (name, factor) in factors
        parts = split(name, '.')
        table = tables
        for part in parts[1:(end - 1)]
            table = get!(table, String(part), Dict{String, Any}())
        end
        haskey(table, parts[end]) && throw(ArgumentError("the mismatch field $name is named twice"))
        table[String(parts[end])] = factor
    end
    return tables
end

"""
    batch_text(source::AbstractString, description::AbstractString, path::AbstractString, members::AbstractVector{<:AbstractString}, seed::Integer, concurrency::Integer) -> String

The Mac launcher batch file at `path` (from the repository root) of the configs `members`, in
one phase at `concurrency`, with `seed`; its header names the input `source` and the
`description` of the members.
"""
function batch_text(
        source::AbstractString, description::AbstractString, path::AbstractString, members::AbstractVector{<:AbstractString},
        seed::Integer, concurrency::Integer,
    )
    batch = Dict{String, Any}(
        "prepare" => true, "seed" => seed,
        "phases" => [
            Dict{String, Any}(
                "concurrency" => concurrency,
                "members" => [Dict{String, Any}("script" => CELL_SCRIPT, "config" => c, "replicates" => 1) for c in members],
            ),
        ],
    )
    return "# Generated by $TOOL from $source; do not edit.\n" *
        "# $description on the Mac. Run from the repository root:\n" *
        "#     julia --project experiments/launch.jl $path\n" * sprint(io -> TOML.print(io, batch; sorted = true))
end

"""
    manifest_text(input::AbstractDict, inputs::AbstractDict, source::AbstractString, point::NamedTuple, projected::NamedTuple, title::AbstractVector{<:AbstractString}, members::AbstractVector{<:AbstractString}, seed::Integer) -> String

The array manifest of the configs `members` with `seed`, its `[job]` the projection
`projected` (walltime in s, memory in bytes); its header names the input `source`, the
`title` lines of the set and every number of the projection.
"""
function manifest_text(
        input::AbstractDict, inputs::AbstractDict, source::AbstractString, point::NamedTuple, projected::NamedTuple,
        title::AbstractVector{<:AbstractString}, members::AbstractVector{<:AbstractString}, seed::Integer,
    )
    timing, ratio, m = inputs["timing"], inputs["ratio"], inputs["measurement"]
    manifest = Dict{String, Any}(
        "seed" => seed,
        "job" => Dict{String, Any}("memory_bytes" => projected.memory_bytes, "walltime_s" => projected.walltime_s),
        "members" => [Dict{String, Any}("script" => CELL_SCRIPT, "config" => c, "replicates" => 1) for c in members],
    )
    header = [
        "Generated by $TOOL from $source and $(input["inputs"]); do not edit.",
        title...,
        "Projection (Sec. 4), every number read from the snapshot's files:",
        "  Mac basis, plant run $(timing["run"]): load and build $(timing["load_build_s"]) s, compilation $(timing["compile_s"]) s, solve $(timing["solve_s"]) s",
        "  per Newton route (timing.csv, load_timing.toml), cycle $(timing["basis_cycle_s"]) s; longest cycle in the box / basis cycle = $(projected.scale);",
        "  evaluations per member at most $(projected.evaluations_design) at the design node ($(point.steps_design) grid steps of $(point.Δ_design) s) and",
        "  $(projected.evaluations_other) elsewhere ($(point.steps_other) grid steps of $(point.Δ_other) s), one target, chain_evaluation_bound;",
        "  cluster per member $(projected.cluster_s_design) s at the design node and $(projected.cluster_s_other) s elsewhere, with the cluster/Mac ratio",
        "  $(ratio["time_ratio"]) ($(ratio["time_ratio_quantity"]) of $(ratio["time_ratio_stem"]), [ratio] of $(ratio["source"]));",
        "  the larger times the operational safety factor $(projected.safety) = walltime_s $(projected.walltime_s).",
        projected.measured ?
            "  Memory: peak $(projected.peak) bytes of the measured member $(m["member"]), run $(m["run"])," :
            "  Memory, PROVISIONAL until the measured member $(m["member"]) has run on the Mac: peak $(projected.peak) bytes of the plant run,",
        "  times max(1, cluster/Mac peak ratio $(ratio["maxrss_ratio"])) over P7's $(ratio["memory_fraction"]), whole MiB, at least $(input["cluster"]["default_memory_bytes"]) bytes.",
        "  Core-hours at the projected time: $(projected.core_hours_design) for the $(projected.members_design) members at $(point.Δ_design) s,",
        "  $(projected.core_hours_other) for the $(projected.members_other) members at $(point.Δ_other) s.",
    ]
    return ISO.toml_text(header, manifest)
end

"""
    check_snapshot(input::AbstractDict, inputs::AbstractDict) -> Nothing

Refuse a snapshot `inputs` that is not of the input's runs and `[ratio]` source, whose
`[ratio] source_sha256` is not that file's current SHA-256, whose `[pg_bar]` is not at the
plant's ncells and max_dt (s), or whose measured member is not the input's.
"""
function check_snapshot(input::AbstractDict, inputs::AbstractDict)
    inputs["timing"]["run"] == input["runs"]["plant_run"] ||
        throw(ArgumentError("the snapshot's plant run $(inputs["timing"]["run"]) is not the input's $(input["runs"]["plant_run"])"))
    inputs["pg_bar"]["report_run"] == input["runs"]["pg_report"] ||
        throw(ArgumentError("the snapshot's PG report $(inputs["pg_bar"]["report_run"]) is not the input's $(input["runs"]["pg_report"])"))
    source = input["ratio"]["source"]
    inputs["ratio"]["source"] == source ||
        throw(ArgumentError("the snapshot's [ratio] source $(inputs["ratio"]["source"]) is not the input's $source"))
    current = file_sha256(repository_file(source))
    inputs["ratio"]["source_sha256"] == current ||
        throw(ArgumentError("the snapshot's [ratio] source_sha256 $(inputs["ratio"]["source_sha256"]) is not the current SHA-256 $current of $source; re-run the snapshot"))
    plant = plant_tables(input)["numerics"]
    (inputs["pg_bar"]["ncells"] == plant["ncells"] && inputs["pg_bar"]["max_dt_s"] == plant["max_dt"]) || throw(
        ArgumentError(
            "the snapshot's [pg_bar] is at ncells = $(inputs["pg_bar"]["ncells"]), max_dt = $(inputs["pg_bar"]["max_dt_s"]) s, " *
                "not the plant's ncells = $(plant["ncells"]), max_dt = $(plant["max_dt"]) s"
        )
    )
    inputs["measurement"]["member"] == input["measurement"]["member"] ||
        throw(ArgumentError("the snapshot's measured member $(inputs["measurement"]["member"]) is not the input's $(input["measurement"]["member"])"))
    return nothing
end

"""
    member_name(i::Integer, j::Integer, k::Integer) -> String

The file name of the member at y axis index `i`, flow axis index `j` and P_I level `k`, as
the 7a tool names its C2a cells.
"""
member_name(i::Integer, j::Integer, k::Integer) = "cell_y$(i)_f$(j)_p$(k).toml"

"""
    generate(input_path::AbstractString) -> Dict{String, String}

The generated files of the input file at `input_path` (checked first, `read_input`), by
path relative to the output directory, with their text (see the file header).
"""
function generate(input_path::AbstractString)
    input = read_input(input_path)
    inputs = TOML.parsefile(repository_file(input["inputs"]))
    check_snapshot(input, inputs)
    point = plant_point(input)
    plants = b1_plants(input)
    projected = projection(input, inputs)
    source = "tools/$(basename(input_path))"
    config_dir = input["config_dir"]
    plant = point.tables["numerics"]
    target = input["cell"]["target_purity"]
    (i_node, j_node) = point.node
    note = [
        "Generated by $TOOL from $source and $(input["inputs"]); do not edit.",
        "Nominal point: kept run $(point.nominal_run) (t_ads_factor $(repr(point.factor))), through $(input["design"]).",
    ]
    files = Dict{String, String}()
    configs = Dict{String, Dict{String, Any}}()
    members = String[]
    for (iy, y) in enumerate(point.y_axis), (jf, f) in enumerate(point.f_axis), (k, P_I) in enumerate(point.P_levels)
        name = member_name(iy, jf, k)
        at_node = (iy, jf) == (i_node, j_node)
        Δ = at_node ? point.Δ_design : point.Δ_other
        config = ISO.cell_config(point, plant["ncells"], plant["max_dt"], Δ, Any[target], (y, f), P_I)
        config["cell"]["energy_series"] = ENERGY_SERIES
        header = [
            note...,
            "Item 7b plant-reference cell (docs/plans/mpc-official-runs.md, Sec. 6.4): node y_feed = $(repr(y)), flow factor = $(repr(f))",
            "(axis indices $iy, $jf), P_I = $(repr(P_I)) Pa (level $k of $(length(point.P_levels))), on the frozen plant (ncells $(plant["ncells"]), max_dt $(plant["max_dt"]) s);",
            "dt_resolution $(repr(Δ)) s ($(at_node ? "the design node, RD2" : "not the design node ($i_node, $j_node)")); one target (RD1); energy series on (decision 2 (a)).",
        ]
        files[name] = ISO.toml_text(header, config)
        configs[name] = config
        push!(members, "$config_dir/$name")
    end

    # The measured member's run must be of the config generated here.
    m = inputs["measurement"]
    haskey(files, "$(m["member"]).toml") ||
        throw(ArgumentError("[measurement] member $(repr(m["member"])) is not a generated plant-reference cell"))
    if m["status"] == "read" && bytes2hex(sha256(files["$(m["member"]).toml"])) != m["config_sha256"]
        throw(ArgumentError("the measurement run $(m["run"]) is not a run of $(m["member"]) as generated"))
    end

    seed = point.retune["seed"]
    concurrency = input["batch"]["concurrency"]
    files[BATCH_FILE] = batch_text(
        source, "Item 7b's $(length(members)) nominal plant-reference cells", "$config_dir/$BATCH_FILE", members, seed, concurrency,
    )
    title = [
        "Array manifest of item 7b's nominal plant reference (docs/plans/mpc-official-runs.md, Secs. 4, 6.4; experiments/cluster/README.md):",
        "$(length(members)) iso-purity cells ($(length(point.y_axis)) x $(length(point.f_axis)) nodes x $(length(point.P_levels)) P_I levels) on the frozen plant.",
    ]
    files[MANIFEST_FILE] = manifest_text(input, inputs, source, point, projected, title, members, seed)

    # B1 (plan Sec. 6.4 amended 2026-12-28): each draw's members are the nominal members at the
    # on-relation nodes with the draw's isotherm factors added and the energy series off.
    nodes = relation_nodes(input, point)
    factors = b1_factors(input)
    drawn = isempty(plants) ? nothing : draw_projection(input, inputs)
    for name in plants
        directory = "$B1_DIR/$name"
        draw_members = String[]
        for (iy, jf) in nodes, k in eachindex(point.P_levels)
            stem = member_name(iy, jf, k)
            config = deepcopy(configs[stem])
            haskey(config["departures"], "isotherm") && throw(ArgumentError("the nominal member $stem already has isotherm departures"))
            merge!(config["departures"], isotherm_departures(factors[name]))
            config["cell"]["energy_series"] = B1_ENERGY_SERIES
            at_node = (iy, jf) == (i_node, j_node)
            header = [
                note...,
                "Item 7b B1 cell (docs/plans/mpc-official-runs.md, Sec. 6.4 amended 2026-12-28 and 2027-01-01) on the draw $name: the nominal member $stem,",
                "node y_feed = $(repr(point.y_axis[iy])), flow factor = $(repr(point.f_axis[jf])) (an on-relation load point of $(input["design"]) [feed]),",
                "P_I = $(repr(point.P_levels[k])) Pa (level $k of $(length(point.P_levels))), dt_resolution $(repr(config["cell"]["dt_resolution"])) s ($(at_node ? "the design node, RD2" : "not the design node ($i_node, $j_node)")),",
                "with the isotherm factors of $name from january_plant_factors of $(input["design"]) and $(input["b1"]["january_design"]) (tools/closed_loop_configs.jl);",
                "energy series off.",
            ]
            files["$directory/$stem"] = ISO.toml_text(header, config)
            push!(draw_members, "$config_dir/$directory/$stem")
        end
        files["$directory/$BATCH_FILE"] = batch_text(
            source, "Item 7b's $(length(draw_members)) B1 cells on the draw $name", "$config_dir/$directory/$BATCH_FILE", draw_members, seed,
            concurrency,
        )
        title = [
            "Array manifest of item 7b's B1 cells on the draw $name (docs/plans/mpc-official-runs.md, Secs. 4, 6.4 amended 2026-12-28 and 2027-01-01; experiments/cluster/README.md):",
            "$(length(draw_members)) iso-purity cells ($(length(nodes)) on-relation nodes x $(length(point.P_levels)) P_I levels) with the isotherm factors of $name.",
        ]
        files["cluster/plant_reference_b1_$name.toml"] = manifest_text(input, inputs, source, point, drawn, title, draw_members, seed)
    end
    return files
end

"""
    main(input_path::AbstractString, output::AbstractString) -> String

Write the files of `generate(input_path)` into the new directory `output` and return it;
an existing `output` is refused before anything is written.
"""
function main(input_path::AbstractString, output::AbstractString)
    ispath(output) && throw(ArgumentError("$output exists; regenerate into an absent directory"))
    files = generate(input_path)
    for (name, text) in files
        path = joinpath(output, name)
        mkpath(dirname(path))
        write(path, text)
    end
    return output
end

if abspath(PROGRAM_FILE) == @__FILE__
    usage = "usage: julia --project $TOOL snapshot|verify <input.toml> <results root> | configs <input.toml> <output directory>"
    (length(ARGS) == 3 && ARGS[1] in ("snapshot", "verify", "configs")) || error(usage)
    if ARGS[1] == "snapshot"
        println(snapshot(ARGS[2], ARGS[3]))
    elseif ARGS[1] == "verify"
        input = read_input(ARGS[2])
        verify_snapshot(TOML.parsefile(repository_file(input["inputs"])), ARGS[3])
        println("unchanged: the files of $(input["inputs"]) under $(ARGS[3])")
    else
        println(main(ARGS[2], ARGS[3]))
    end
end
