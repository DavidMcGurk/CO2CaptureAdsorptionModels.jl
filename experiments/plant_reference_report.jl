# Item 7b report and item 4 energy range (docs/plans/mpc-official-runs.md, Sec. 6.4 with its
# amendments of 2026-12-23, 2026-12-28, 2026-12-31, 2027-01-01 and 2027-01-02; test list
# docs/plans/mpc-official-runs-tests.md, items 7b and 4, rows RF5-RF7, ER1-ER5, EC4, EC5):
# the plant reference of the one-target iso-purity cells on the frozen plant, read through
# the 7b batch by run ID, with the 7a report's rules (experiments/iso_purity_report.jl:
# the tie rule, the unreachable rule, M1, level_limit and Re_shortfall), per node: R*(d), the
# chosen point's Re, and Re_best, the best recorded feasible Re. On the nominal grid (a plant
# at level "none"), also item 4: R_E(d), the range of E_T along the iso-purity curve over E_T
# at the nominal P_I, its resolution check against the PG E_T bar of the tracked snapshot,
# and the verdict on "no energy term" against the comparator of question 8 (a), amended
# 2026-12-27 (experiments/common/energy_comparator.jl), from the cells' energy series. On a
# mismatched draw (B1), the draw's six on-relation load points. Simulates nothing.
#
#     julia --project experiments/plant_reference_report.jl <config.toml>
#
# Outputs: reference.csv (per node: plant, load, y_feed, flow factor, dt_resolution, R*(d)
# and Re_best with their P_I level and t_ads, level_limit, the largest |E_T step|);
# criteria.csv (M1, level_limit; on the nominal grid R_E, resolution_check, no_energy_term);
# on the nominal grid energy_range.csv (per node R_E, its status and counts, the resolution
# check, C(d)) and curve.csv (per node and P_I level, the curve point); timing.csv and
# member_timing.csv (RF7); inputs.toml. Times in s, pressures in Pa, E_T in J kg⁻¹,
# fractions 1.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: config_seed, package_root
using TOML: TOML

# Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "execution.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "report_inputs.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "design_node.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "energy_series.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "energy_comparator.jl"))
# The 7a report, whose rules and readers this report applies (RF5, RF6 (a)), in a module of
# its own: it defines its own `main` and `report_settings`.
const ISO = Module(:IsoPurityReport)
Base.include(ISO, joinpath(@__DIR__, "iso_purity_report.jl"))
# The January config tool, whose `january_plant_factors` draws each plant's isotherm factors,
# the feed design's [[plants]] and the January design's [[new_plants]] alike (RF5 (e), (f),
# amended 2027-01-02), in a module of its own: it defines its own `main`.
const JANUARY_CONFIGS = Module(:JanuaryConfigs)
Base.include(JANUARY_CONFIGS, joinpath(@__DIR__, "..", "tools", "closed_loop_configs.jl"))

const TOP_ENTRIES = ("seed", "execution", "inputs")
const INPUT_ENTRIES = ("check", "nominal_point", "closed_loop_design", "reference_design", "snapshot", "feed_design", "january_design", "plant")
# Member configs of the cells, as tools/plant_reference_configs.jl names them.
const CELL_CONFIG = r"^cell_y(\d+)_f(\d+)_p(\d+)\.toml$"
# The columns of evaluations.csv read beside the 7a report's (RF5 (c)).
const EXTRA_COLUMNS = ("E_T_J_per_kg", "wall_s", "frozen")
# The fields of the snapshot's [pg_bar] (tools/plant_reference_configs.jl, RF3 (a) (iii)).
const PG_BAR_FIELDS = ("report_run", "run", "bar", "note", "unit", "ncells", "max_dt_s", "value", "value_unit")
# The unit of E_T in the PG report, the report's basis.
const ENERGY_UNIT = "J/kg"
# What the 7a rules give at a node, and the statuses of R_E(d) (decision 1 (a), ER2).
const REACH = ("reachable", "unreachable", "no_point")
const ENERGY_STATUSES = ("defined", "nominal_not_on_curve", "unreachable", "no_point")
const REFERENCE_HEADER = [
    "node", "plant", "load", "y_feed", "flow_factor", "dt_resolution_s", "Re_star", "P_I_level_star", "t_ads_star_s",
    "Re_best", "P_I_level_best", "t_ads_best_s", "level_limit", "E_T_step_max_abs_J_per_kg",
]
const ENERGY_RANGE_HEADER = [
    "node", "y_feed", "flow_factor", "dt_resolution_s", "status", "R_E", "E_T_nominal_J_per_kg", "E_T_min_J_per_kg",
    "E_T_max_J_per_kg", "n_curve", "n_infeasible", "n_stopped", "n_lower_end", "E_T_step_max_abs_J_per_kg",
    "resolution_threshold", "resolution", "C_d", "eta_P_max_Pa",
]
const CURVE_HEADER = [
    "node", "P_I_level", "P_I_Pa", "run_id", "status", "on_curve", "t_ads_s", "E_T_J_per_kg", "E_T_step_J_per_kg",
    "dt_resolution_s", "E_T_pai_J_per_kg",
]
const CRITERIA_HEADER = ["criterion", "target", "status", "value", "limit", "detail"]
const TIMING_HEADER = [
    "class", "dt_resolution_s", "members", "evaluations", "load_build_mean_s", "load_build_max_s", "wall_mean_s",
    "wall_max_s", "total_mean_s", "total_max_s",
]
const MEMBER_TIMING_HEADER = ["node", "P_I_level", "run_id", "dt_resolution_s", "evaluations", "load_build_s", "wall_s", "total_s"]

"""
    report_settings(config::AbstractDict) -> NamedTuple

The checked config: from `[inputs]`, `check` (the run ID of the 7b batch, an array check or
a launcher batch), the tracked files `nominal_point`, `closed_loop_design` (the tie rule's
scales), `reference_design` (the 7b tool input), `snapshot` ([pg_bar]), `feed_design`
(the design whose [feed], [[plants]] and [mismatch] are read) and `january_design` (the
January design, whose [[new_plants]] continue the feed design's [[plants]]), relative to
the repository, and `plant`, a plant of either list. Requires the top-level `seed`
(recorded; nothing draws from it) and refuses missing, unknown or non-text entries.
"""
function report_settings(config::AbstractDict)
    unknown = sort!([key for key in keys(config) if !(key in TOP_ENTRIES)])
    isempty(unknown) || throw(ArgumentError("config: unknown entries $unknown"))
    config_seed(config)
    inputs = config_table(config, "inputs")
    check_known_entries(inputs, INPUT_ENTRIES; table_name = "inputs")
    for entry in INPUT_ENTRIES
        value = get(inputs, entry, nothing)
        (value isa AbstractString && !isempty(value)) ||
            throw(ArgumentError("config [inputs] $entry must be non-empty text, got $(repr(value))"))
    end
    return NamedTuple{Symbol.(INPUT_ENTRIES)}(Tuple(String(inputs[entry]) for entry in INPUT_ENTRIES))
end

"""
    reference_resolutions(input::AbstractDict) -> NamedTuple{(:design, :other, :target_purity)}

From the 7b tool input's `[cell]` (tools/plant_reference_design.toml): the resolution (s)
at the design node, `dt_resolution_design`, and elsewhere, `dt_resolution_other` (plan Sec.
6.4 Method, RD2), and the purity target (1) of the one target (RD1).
"""
function reference_resolutions(input::AbstractDict)
    cell = config_table(input, "cell")
    return (;
        design = positive_real(cell, "dt_resolution_design", "s"; table_name = "cell"),
        other = positive_real(cell, "dt_resolution_other", "s"; table_name = "cell"),
        target_purity = positive_real(cell, "target_purity", "1"; table_name = "cell"),
    )
end

"""
    relation_axes(design::AbstractDict) -> NamedTuple{(:y_axis, :f_axis)}

The 8 x 8 node axes of a feed design's [feed] (RF1 (a), as tools/iso_purity_configs.jl
`design_point` forms them): y_axis = [y_table[1] - m σ_y; y_table; y_table[end] + m σ_y],
and f_axis the same with flow_table and σ_f, with m = margin_sigmas; the load point i is the
node (i + 1, i + 1). y_feed and the flow factor in 1.

Ref: [mpc-official-runs plan, Sec. 6.4 amended 2026-12-28; official-runs tests RF1 (a), RF5 (e)]
"""
function relation_axes(design::AbstractDict)
    feed = config_table(design, "feed")
    m = feed["margin_sigmas"]
    y_axis = [feed["y_table"][1] - m * feed["sigma_y"]; feed["y_table"]; feed["y_table"][end] + m * feed["sigma_y"]]
    f_axis = [feed["flow_table"][1] - m * feed["sigma_f"]; feed["flow_table"]; feed["flow_table"][end] + m * feed["sigma_f"]]
    return (; y_axis = Float64.(y_axis), f_axis = Float64.(f_axis))
end

"""
    node_load(design::AbstractDict, y_feed::Real, flow_factor::Real) -> Union{Nothing, Float64}

The feed design's `load_table[i]` (1) at a node whose (y_feed, flow_factor) equals
(y_table[i], flow_table[i]) exactly; `nothing` at any other node.
"""
function node_load(design::AbstractDict, y_feed::Real, flow_factor::Real)
    feed = config_table(design, "feed")
    for (load, y, f) in zip(feed["load_table"], feed["y_table"], feed["flow_table"])
        (y == y_feed && f == flow_factor) && return Float64(load)
    end
    return nothing
end

"""
    january_new_plants(january::AbstractDict, feed_design::AbstractString, january_design::AbstractString) -> Vector

The `[[new_plants]]` (tables of `name` and `level`) of the January design `january`, read
from the repository path `january_design`. An `ArgumentError` naming both paths if its
`launch_design` is not `feed_design`, the report's feed design, whose `[[plants]]` the new
draws continue (as RF1 (i)).

Ref: [mpc-official-runs plan, Sec. 6.4 amended 2027-01-01 and 2027-01-02; official-runs tests RF5 (e)]
"""
function january_new_plants(january::AbstractDict, feed_design::AbstractString, january_design::AbstractString)
    launch = get(january, "launch_design", nothing)
    launch == feed_design || throw(
        ArgumentError(
            "january_design = $(repr(january_design)) has launch_design = $(repr(launch)), not the report's feed_design = $(repr(feed_design))",
        ),
    )
    new_plants = get(january, "new_plants", nothing)
    new_plants isa AbstractVector || throw(ArgumentError("january_design = $(repr(january_design)) has no [[new_plants]]"))
    return new_plants
end

"""
    plant_factors(design::AbstractDict, new_plants::AbstractVector, plant::AbstractString) -> Vector{Pair{String, Float64}}

The isotherm factors (field => factor, 1) of `plant`, a plant of the feed design `design`'s
[[plants]] or of the January design's `new_plants` (`january_new_plants`):
`january_plant_factors(design, new_plants)[plant]` of tools/closed_loop_configs.jl, the
function the January configs use; for a plant of [[plants]] this is
`mismatch_factors(design)[plant]`, and it is empty for a plant at level "none". Refuses a
plant in neither list, naming it and both lists.

Ref: [mpc-official-runs plan, Sec. 6.4 amended 2027-01-01 and 2027-01-02; official-runs tests RF5 (e), (f)]
"""
function plant_factors(design::AbstractDict, new_plants::AbstractVector, plant::AbstractString)
    plants = get(design, "plants", nothing)
    plants isa AbstractVector || throw(ArgumentError("the feed design has no [[plants]]"))
    names = [get(p, "name", nothing) for p in plants]
    new_names = [get(p, "name", nothing) for p in new_plants]
    (plant in names || plant in new_names) || throw(
        ArgumentError(
            "plant $(repr(plant)) is in neither the feed design's [[plants]] ($(join(repr.(names), ", "))) " *
                "nor the January design's [[new_plants]] ($(join(repr.(new_names), ", ")))",
        ),
    )
    return Base.invokelatest(JANUARY_CONFIGS.january_plant_factors, design, new_plants)[plant]
end

"""
    plant_members(root::AbstractString, check_id::AbstractString) -> NamedTuple{(:batch, :cells)}

The cells of the 7b batch `check_id` under the results root `root` (`load_batch`, either
schema): `batch`, and `cells`, one per member, with its `stem`, `indices` (i, j, k) of
`cell_y<i>_f<j>_p<k>.toml` and `run` (`batch_run`). Refuses a member without a config, a
member whose config is not a cell, and a cell given twice. Every missing run directory
is named in one `ArgumentError` before any provenance is read; then each run must come
from a clean tree on origin/main (RD13).
"""
function plant_members(root::AbstractString, check_id::AbstractString)
    batch = load_batch(root, check_id)
    cells = NamedTuple[]
    for member in batch.members
        config = get(member, "config", nothing)
        config isa AbstractString || throw(ArgumentError("batch $check_id: member $(member["label"]) records no config"))
        m = match(CELL_CONFIG, basename(config))
        m === nothing && throw(ArgumentError("batch $check_id: member $(member["label"]) has config $config, not a cell_y<i>_f<j>_p<k>.toml"))
        stem = splitext(basename(config))[1]
        any(c -> c.stem == stem, cells) && throw(ArgumentError("batch $check_id: the cell $stem appears twice ($config)"))
        push!(cells, (; stem, indices = Tuple(parse.(Int, m.captures)), label = member["label"]))
    end
    isempty(cells) && throw(ArgumentError("batch $check_id has no cell members"))
    ISO.check_run_directories(root, batch)
    return (; batch, cells = [(; c.stem, c.indices, run = ISO.clean_run(root, batch, c.label; product = "the plant reference")) for c in cells])
end

"""
    read_plant_cell(directory::AbstractString) -> NamedTuple

The outputs of one one-target iso-purity cell run in `directory`: `run_id`; `summary`,
target1.toml (the 7a `read_cell` with one target); `evaluations`, its rows with the 7a
fields and `E_T` (J kg⁻¹), `wall` (s, the newton_route time) and `frozen`; and `config`,
its config.toml. Refuses a second target (a target2.toml, or `[cell]
second_target_purity`; RD1), a missing column, and a missing or non-finite E_T or wall
time, naming the column, the run ID and the evaluation (RF5 (c)).
"""
function read_plant_cell(directory::AbstractString)
    run_id = basename(directory)
    isfile(joinpath(directory, "target2.toml")) &&
        throw(ArgumentError("run $run_id: a second target (target2.toml); 7b bisects one target (RD1)"))
    data = ISO.read_cell(directory; targets = 1)
    rows = read_table(joinpath(directory, "evaluations.csv"); complete = true)
    absent = [c for c in EXTRA_COLUMNS if !haskey(first(rows), c)]
    isempty(absent) || throw(ArgumentError("run $run_id: evaluations.csv has no columns $(join(absent, ", "))"))
    extra = map(rows) do row
        k = row["evaluation"]
        finite = (column::AbstractString) -> begin
            value = tryparse(Float64, row[column])
            (value !== nothing && isfinite(value)) ||
                throw(ArgumentError("run $run_id: evaluations.csv $column = $(repr(row[column])) at evaluation $k is not a finite number"))
            value
        end
        (; E_T = finite("E_T_J_per_kg"), wall = finite("wall_s"), frozen = ISO.text_bool(row["frozen"], "run $run_id evaluations.csv frozen at evaluation $k"))
    end
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    second = get(config_table(config, "cell"), "second_target_purity", nothing)
    second === nothing || throw(ArgumentError("run $run_id: [cell] second_target_purity = $(repr(second)), a second target; 7b bisects one target (RD1)"))
    return (; run_id, summary = only(data.summaries), evaluations = [merge(e, x) for (e, x) in zip(data.evaluations, extra)], config)
end

"""
    isotherm_departures(config::AbstractDict) -> Vector{Pair{String, Float64}}

The `isotherm.*` entries of a cell config's `[departures]` (`config_departures`), as
"group.field.component" => factor (1), in its sorted order.
"""
function isotherm_departures(config::AbstractDict)
    changes = [join(string.(first(d)), ".") => last(d) for d in config_departures(config)]
    return [c for c in changes if startswith(first(c), "isotherm.")]
end

"""
    plant_grid(cells::AbstractVector, design::AbstractDict, factors::AbstractVector, resolutions::NamedTuple, nominal::NamedTuple) -> NamedTuple

The node set of the 7b cells (`plant_members` cells with `data`, `read_plant_cell`) for the
plant whose isotherm factors are `factors` (`plant_factors`), with the feed design `design`
(plan Sec. 6.4 amended 2026-12-28; RF5 (a), (e)):
- a plant without factors (level "none"): `kind` "grid", the full product of the cells'
  own sorted unique y_feed, flow factors and P_I levels, every member without an isotherm
  departure;
- a draw: `kind` "on_relation", exactly the design's on-relation nodes (`relation_axes`,
  node (i + 1, i + 1) for the load point i) x the cells' P_I levels, every member's
  isotherm departures equal to `factors` bitwise.
Stem indices are positions on those axes. No member departs in `operating.t_ads`; every
member has the first's box, purity target (the 7b tool input's), `[case]`, `[numerics]` and
`[css]`, and the resolution pattern of RF1 (b): `resolutions.design` (s) at the design node
(`design_node` of the axes and `nominal`), `resolutions.other` elsewhere. Returns `kind`,
the axes, `P_levels` (Pa), `t_box` (s), `P_box` (Pa), `target`, `case`, `numerics`, `css`,
`nodes` (sorted (i, j)), `lines` by node (level, P_I, run_id, summaries, evaluations,
directory, dt_resolution, in level order), `resolution` by node (s) and `design`. Each
refusal names the run ID and the node, entry or value.
"""
function plant_grid(cells::AbstractVector, design::AbstractDict, factors::AbstractVector, resolutions::NamedTuple, nominal::NamedTuple)
    kind = isempty(factors) ? "grid" : "on_relation"
    value = (c::NamedTuple, key::AbstractString) -> ISO.summary_number(c.data.summary, key, c.data.run_id)
    for c in cells
        run_id = c.data.run_id
        changes = [join(string.(first(d)), ".") => last(d) for d in config_departures(c.data.config)]
        t_ads = findfirst(d -> first(d) == "operating.t_ads", changes)
        t_ads === nothing || throw(
            ArgumentError("run $run_id: [departures] operating.t_ads = $(last(changes[t_ads])); the cell sets t_ads itself, and no 7b member departs in it"),
        )
        kind == "on_relation" || continue
        isotherm = Dict(isotherm_departures(c.data.config))
        for (field, factor) in factors
            found = get(isotherm, field, nothing)
            found === factor || throw(
                ArgumentError("run $run_id: isotherm departure $field = $(repr(found)); the plant's factor is $factor (january_plant_factors of the feed and January designs)"),
            )
        end
        extra = sort!(setdiff(collect(keys(isotherm)), first.(factors)))
        isempty(extra) || throw(ArgumentError("run $run_id: isotherm departures $(join(extra, ", ")) beyond the plant's fields"))
    end
    P_levels = sort!(unique(value(c, "P_I_Pa") for c in cells))
    if kind == "grid"
        y_axis = sort!(unique(value(c, "y_feed") for c in cells))
        f_axis = sort!(unique(value(c, "flow_factor") for c in cells))
        length(cells) == length(y_axis) * length(f_axis) * length(P_levels) || throw(
            ArgumentError(
                "$(length(cells)) cells for $(length(y_axis)) y_feed x $(length(f_axis)) flow_factor x $(length(P_levels)) P_I values; " *
                    "the nominal plant's set is the full product of its cells' axes and levels",
            ),
        )
        for c in cells
            isotherm = isotherm_departures(c.data.config)
            isempty(isotherm) || throw(
                ArgumentError("run $(c.data.run_id): isotherm departure $(join(["$f = $v" for (f, v) in isotherm], ", ")) on a plant without isotherm factors"),
            )
        end
    else
        (; y_axis, f_axis) = relation_axes(design)
    end
    for c in cells
        (i, j, k) = c.indices
        found = (value(c, "y_feed"), value(c, "flow_factor"), value(c, "P_I_Pa"))
        (checkbounds(Bool, y_axis, i) && checkbounds(Bool, f_axis, j) && checkbounds(Bool, P_levels, k) && found == (y_axis[i], f_axis[j], P_levels[k])) ||
            throw(ArgumentError("run $(c.data.run_id) ($(c.stem)): y_feed, flow_factor, P_I = $found are not at its stem's axis indices"))
        if kind == "on_relation" && !(i == j && 2 <= i <= length(y_axis) - 1)
            throw(
                ArgumentError(
                    "run $(c.data.run_id) ($(c.stem)): node $(ISO.node_label(i, j)) (y_feed $(found[1]), flow factor $(found[2])) is off the relation; " *
                        "a draw's members are at the feed design's load points (y_table[n], flow_table[n])",
                ),
            )
        end
    end
    if kind == "on_relation"
        have = Set(c.indices for c in cells)
        expected = [(n, n, k) for n in 2:(length(y_axis) - 1) for k in eachindex(P_levels)]
        absent = [x for x in expected if !(x in have)]
        isempty(absent) || throw(
            ArgumentError(
                "missing cells $(join(["$(ISO.node_label(i, j)) level $k" for (i, j, k) in absent], ", ")): a draw's set is the feed design's " *
                    "on-relation nodes x the cells' P_I levels",
            ),
        )
    end
    reference = first(cells)
    box = (c::NamedTuple) -> (value(c, "t_ads_low_s"), value(c, "t_ads_high_s"))
    target = value(reference, "target_purity")
    target == resolutions.target_purity || throw(
        ArgumentError("run $(reference.data.run_id): target_purity $target, the 7b tool input's [cell] target_purity is $(resolutions.target_purity)"),
    )
    design_at = design_node((; y_axis, f_axis), nominal)
    design_at === nothing && throw(
        ArgumentError("the design feed (y_feed $(nominal.y_design), v_feed $(nominal.v_design) m s-1) is not a node of the cells' axes; the resolution pattern needs it"),
    )
    lines = Dict{NTuple{2, Int}, Vector{NamedTuple}}()
    resolution = Dict{NTuple{2, Int}, Float64}()
    for c in cells
        run_id = c.data.run_id
        (i, j, k) = c.indices
        box(c) == box(reference) || throw(ArgumentError("run $run_id: box $(box(c)) s, run $(reference.data.run_id)'s is $(box(reference)) s"))
        value(c, "target_purity") == target || throw(ArgumentError("run $run_id: target_purity differs from run $(reference.data.run_id)'s"))
        for name in ("case", "numerics", "css")
            config_table(c.data.config, name) == config_table(reference.data.config, name) ||
                throw(ArgumentError("run $run_id: [$name] differs from run $(reference.data.run_id)'s"))
        end
        P_I = P_levels[k]
        all(e -> e.P_I == P_I, c.data.evaluations) || throw(ArgumentError("run $run_id: evaluations.csv holds a P_I other than the line's $P_I Pa"))
        Δ = value(c, "dt_resolution_s")
        at_design = (i, j) == design_at
        expected = at_design ? resolutions.design : resolutions.other
        Δ == expected || throw(
            ArgumentError(
                "run $run_id ($(c.stem)): dt_resolution $Δ s at $(at_design ? "the design node" : "node") $(ISO.node_label(i, j)); " *
                    "the pattern (plan Sec. 6.4, RD2) needs $expected s there",
            ),
        )
        resolution[(i, j)] = Δ
        line = (; level = k, P_I, run_id, summaries = [c.data.summary], evaluations = c.data.evaluations, directory = c.run.directory, dt_resolution = Δ)
        push!(get!(lines, (i, j), NamedTuple[]), line)
    end
    foreach(v -> sort!(v; by = l -> l.level), values(lines))
    config = reference.data.config
    return (;
        kind, y_axis, f_axis, P_levels, t_box = box(reference), P_box = (first(P_levels), last(P_levels)), target,
        case = config_table(config, "case"), numerics = config_table(config, "numerics"), css = config_table(config, "css"),
        nodes = sort!(collect(keys(lines))), lines, resolution, design = design_at,
    )
end

"""
    nominal_level(P_levels::AbstractVector{<:Real}, P_I::Real) -> Int

The position of the nominal P_I (Pa), the Table 6 row's (RD4), among the P_I levels
`P_levels` (Pa), by exact equality; an `ArgumentError` naming P_I in Pa if no level equals it.

Ref: [mpc-official-runs plan, Sec. 6.4 amended 2026-12-23; official-runs tests RD4, ER1 (c)]
"""
function nominal_level(P_levels::AbstractVector{<:Real}, P_I::Real)
    k = findfirst(==(P_I), P_levels)
    k === nothing && throw(ArgumentError("no P_I level equals the nominal P_I $P_I Pa (the Table 6 row's, RD4); the levels are $P_levels Pa"))
    return k
end

"""
    energy_range(E_T::AbstractVector{<:Real}, nominal::Integer) -> Real

R_E of one node, unit 1: (max - min of the specific energies `E_T` (J kg⁻¹) along the
iso-purity curve) / E_T at the nominal point, the curve's entry `nominal`. 0 for a curve of
one point.

Ref: [mpc-official-runs plan, Sec. 6.4 Method (R_E(d)); official-runs tests ER1]
"""
energy_range(E_T::AbstractVector{<:Real}, nominal::Integer) = (maximum(E_T) - minimum(E_T)) / E_T[nominal]

"""
    evaluation_row(line::NamedTuple, k::Integer) -> NamedTuple

The evaluation numbered `k` of a line's evaluations.csv, or an `ArgumentError` naming the run.
"""
function evaluation_row(line::NamedTuple, k::Integer)
    at = findfirst(e -> e.evaluation == k, line.evaluations)
    at === nothing && throw(ArgumentError("run $(line.run_id): evaluations.csv has no evaluation $k"))
    return line.evaluations[at]
end

"""
    curve_energy(summary::AbstractDict, run_id::AbstractString) -> Float64

E_T (J kg⁻¹) of a curve point, target1.toml's `E_T_J_per_kg`, which must be finite and
positive; an `ArgumentError` naming the run ID and the value in J kg⁻¹ otherwise (ER2 (e)).
"""
function curve_energy(summary::AbstractDict, run_id::AbstractString)
    E = get(summary, "E_T_J_per_kg", nothing)
    (E isa Real && !(E isa Bool) && isfinite(E) && E > 0) ||
        throw(ArgumentError("run $run_id: target1.toml E_T_J_per_kg = $(repr(E)) J kg⁻¹ at a curve point; it must be finite and positive"))
    return Float64(E)
end

"""
    node_energy(lines::AbstractVector, nominal::Integer, reach::AbstractString) -> NamedTuple

Item 4 at one node of the nominal grid from its P_I `lines` (`plant_grid`), the nominal P_I
level `nominal` and `reach`, what the 7a rules give there ("reachable", "unreachable" or
"no_point"). The iso-purity curve is the levels whose target is `found` (RD3); the
`infeasible_in_bounds`, `stopped_M1` and `lower_end_feasible` levels are off it and counted
(decision 1 (a)), and evaluations failing M1 never enter it (E_T is target1.toml's). Per
level, `points`: `level`, `status`, `on_curve`, `E_T` (J kg⁻¹; a found point's checked by
`curve_energy`, a lower-end point's as recorded) and `E_T_step` (J kg⁻¹), E_T(found) -
E_T(below) of evaluations.csv by target1.toml's `evaluation` and `evaluation_below`,
`nothing` for a point without a point below (ER5). `status`: "no_point", "unreachable",
"nominal_not_on_curve" or "defined"; for a defined node `R_E` (`energy_range`), `E_T_nom`,
`E_T_min`, `E_T_max` (J kg⁻¹) and `nominal_index`, the nominal point's position on the
curve, else `nothing`. Also `n_curve`, `n_infeasible`, `n_stopped`, `n_lower_end` and
`step_max`, the largest |E_T_step| over the curve points (J kg⁻¹), `nothing` if none.
Refuses a found point whose own evaluation fails M1.

Ref: [mpc-official-runs plan, Sec. 6.4 Method, amended 2026-12-23 (decision 1 (a)); official-runs tests RD3, RD12, ER1, ER2, ER5]
"""
function node_energy(lines::AbstractVector, nominal::Integer, reach::AbstractString)
    reach in REACH || throw(ArgumentError("reach $(repr(reach)) is not one of $REACH"))
    points = NamedTuple[]
    for line in lines
        s = line.summaries[1]
        status = get(s, "status", nothing)
        status in ISO.LINE_STATUSES || throw(ArgumentError("run $(line.run_id): target1.toml status $(repr(status)) is not one of $(ISO.LINE_STATUSES)"))
        E_T, E_T_step = nothing, nothing
        if status == "found"
            E_T = curve_energy(s, line.run_id)
            at = evaluation_row(line, s["evaluation"])
            at.m1_ok || throw(ArgumentError("run $(line.run_id): target1.toml's found point, evaluation $(at.evaluation), fails M1"))
            haskey(s, "evaluation_below") && (E_T_step = at.E_T - evaluation_row(line, s["evaluation_below"]).E_T)
        elseif status == "lower_end_feasible"
            E_T = get(s, "E_T_J_per_kg", nothing)
        end
        push!(points, (; level = line.level, status, on_curve = status == "found", E_T, E_T_step))
    end
    curve = [p for p in points if p.on_curve]
    steps = [abs(p.E_T_step) for p in curve if p.E_T_step !== nothing]
    counts = (;
        n_curve = length(curve), n_infeasible = count(p -> p.status == "infeasible_in_bounds", points),
        n_stopped = count(p -> p.status == "stopped_M1", points), n_lower_end = count(p -> p.status == "lower_end_feasible", points),
    )
    nominal_index = findfirst(p -> p.level == nominal, curve)
    status = reach == "no_point" ? "no_point" : reach == "unreachable" ? "unreachable" :
        nominal_index === nothing ? "nominal_not_on_curve" : "defined"
    undefined = (; R_E = nothing, E_T_nom = nothing, E_T_min = nothing, E_T_max = nothing, nominal_index = nothing)
    if status == "defined"
        E = [p.E_T for p in curve]
        values_ = (; R_E = energy_range(E, nominal_index), E_T_nom = E[nominal_index], E_T_min = minimum(E), E_T_max = maximum(E), nominal_index)
    else
        values_ = undefined
    end
    return (; status, values_..., counts..., points, step_max = isempty(steps) ? nothing : maximum(steps))
end

"""
    max_energy_range(R_E::AbstractVector, nodes::AbstractVector{<:AbstractString}) -> Union{Nothing, NamedTuple}

max_d R_E (1) over the nodes with a defined R_E (`R_E[k]` not `nothing`), with the first
node label of `nodes` that has it, as `(R_E = ..., node = ...)`; `nothing` if no node has one.

Ref: [mpc-official-runs plan, Sec. 6.4 Criteria; official-runs tests ER1 (d)]
"""
function max_energy_range(R_E::AbstractVector, nodes::AbstractVector{<:AbstractString})
    length(R_E) == length(nodes) || throw(ArgumentError("R_E and nodes must have equal lengths, got $(length(R_E)) and $(length(nodes))"))
    defined = [k for k in eachindex(R_E) if R_E[k] !== nothing]
    isempty(defined) && return nothing
    k = defined[argmax([R_E[k] for k in defined])]
    return (; R_E = R_E[k], node = String(nodes[k]))
end

"""
    resolution_check(R_E::Real, b_rel::Real, step_max::Real, E_T_nom::Real) -> NamedTuple{(:threshold, :resolved)}

The resolution check of one node's R_E (1) (decision 5 (b)): the threshold 2 b_rel + 2
|step_max| / E_T_nom, with b_rel the PG E_T bar on the relative basis (1, applied at every
node as a stated assumption), `step_max` the node's largest E_T grid step and `E_T_nom` its
E_T at nominal (J kg⁻¹); resolved iff R_E exceeds it, strictly.

Ref: [mpc-official-runs plan, Sec. 6.4 Criteria, amended 2026-12-23 (decision 5 (b)); official-runs tests ER4 (a)]
"""
function resolution_check(R_E::Real, b_rel::Real, step_max::Real, E_T_nom::Real)
    threshold = 2 * b_rel + 2 * abs(step_max) / E_T_nom
    return (; threshold, resolved = R_E > threshold)
end

"""
    node_resolutions(nodes::AbstractVector, lines::AbstractDict, energies::AbstractDict, b_rel::Real) -> NamedTuple{(:resolved, :thresholds, :unchecked)}

The resolution check (`resolution_check`, with b_rel (1)) at every node of `nodes` whose
R_E is defined, from its `node_energy` in `energies`: `resolved` and `thresholds` (1) per
checked node. A defined node none of whose curve points has an E_T grid step is left out of
the check, neither refused nor given a step, and `unchecked` maps it to the run IDs of its
curve points, from its P_I `lines`.

Ref: [mpc-official-runs plan, Sec. 6.4 Criteria, amended 2026-12-23 (decision 5 (b)) and 2027-01-02 (decision 12 (c)); official-runs tests ER4 (a)]
"""
function node_resolutions(nodes::AbstractVector, lines::AbstractDict, energies::AbstractDict, b_rel::Real)
    resolved, thresholds = Dict{eltype(nodes), Bool}(), Dict{eltype(nodes), Float64}()
    unchecked = Dict{eltype(nodes), Vector{String}}()
    for n in nodes
        energies[n].status == "defined" || continue
        step_max = energies[n].step_max
        if step_max === nothing
            unchecked[n] = [l.run_id for (l, p) in zip(lines[n], energies[n].points) if p.on_curve]
            continue
        end
        r = resolution_check(energies[n].R_E, b_rel, step_max, energies[n].E_T_nom)
        resolved[n], thresholds[n] = r.resolved, r.threshold
    end
    return (; resolved, thresholds, unchecked)
end

"""
    pg_bar_record(snapshot::AbstractDict, numerics::AbstractDict) -> NamedTuple

The PG E_T bar of the tracked snapshot's `[pg_bar]` (RD11): its fields `report_run`,
`run`, `bar` (J kg⁻¹, or "" where the PG report has none), `note`, `ncells`, `max_dt_s`,
`value` (the denominator, J kg⁻¹), and `b_rel` = bar / value (1), `nothing` for an empty
bar. Refuses a missing table or field, a unit other than J/kg, a value that is not a
finite positive number, and a (ncells, max_dt_s) other than the cells' `[numerics]`
(ncells, max_dt), naming both (ER4 (b)).

Ref: [mpc-official-runs plan, Sec. 6.4 Criteria, amended 2026-12-23; official-runs tests RD11, ER4 (b)]
"""
function pg_bar_record(snapshot::AbstractDict, numerics::AbstractDict)
    pg = get(snapshot, "pg_bar", nothing)
    pg isa AbstractDict || throw(ArgumentError("the snapshot has no table [pg_bar]"))
    absent = [f for f in PG_BAR_FIELDS if !haskey(pg, f)]
    isempty(absent) || throw(ArgumentError("the snapshot's [pg_bar] has no $(join(absent, ", "))"))
    for unit in ("unit", "value_unit")
        pg[unit] == ENERGY_UNIT || throw(ArgumentError("the snapshot's [pg_bar] $unit = $(repr(pg[unit])), not $ENERGY_UNIT"))
    end
    (pg["ncells"] === numerics["ncells"] && pg["max_dt_s"] === numerics["max_dt"]) || throw(
        ArgumentError(
            "the snapshot's [pg_bar] is at ncells $(pg["ncells"]), max_dt_s $(pg["max_dt_s"]) s; the cells' [numerics] at ncells " *
                "$(numerics["ncells"]), max_dt $(numerics["max_dt"]) s",
        ),
    )
    value = pg["value"]
    (value isa Real && !(value isa Bool) && isfinite(value) && value > 0) ||
        throw(ArgumentError("the snapshot's [pg_bar] value = $(repr(value)) J kg⁻¹ must be finite and positive"))
    bar = pg["bar"]
    (bar == "" || (bar isa Real && !(bar isa Bool) && isfinite(bar) && bar >= 0)) ||
        throw(ArgumentError("the snapshot's [pg_bar] bar = $(repr(bar)) J kg⁻¹ must be a finite non-negative number or empty"))
    return (;
        b_rel = bar == "" ? nothing : bar / value, bar, value, note = String(pg["note"]), report_run = String(pg["report_run"]),
        run = String(pg["run"]), ncells = pg["ncells"], max_dt_s = pg["max_dt_s"],
    )
end

"""
    steady_moles(path::AbstractString, cycle::Integer, run_id::AbstractString) -> Float64

`n_CO2_evac_mol` (mol) of the row of cycle `cycle` of the performance file at `path` of
the run `run_id`; an `ArgumentError` unless exactly one row has that cycle.
"""
function steady_moles(path::AbstractString, cycle::Integer, run_id::AbstractString)
    rows = [r for r in read_table(path; complete = true) if r["cycle"] == string(cycle)]
    length(rows) == 1 || throw(ArgumentError("run $run_id: $(basename(path)) has $(length(rows)) rows of cycle $cycle, not 1"))
    return parse(Float64, only(rows)["n_CO2_evac_mol"])
end

"""
    point_pai_energy(line::NamedTuple, e::EnergyParameters, efficiency::Function, label::AbstractString) -> NamedTuple{(:E_T, :P_max)}

E_T under the pai2021 efficiency (J kg⁻¹) of the found point of a P_I `line` at node
`label`, from the cell's energy series of the steady cycle of its evaluation
(`steady_energy_series`, files `iter<k>_energy_series.csv` and `iter<k>_performance.csv`;
cycle 0, or the last fallback cycle when the evaluation's steps were frozen): the Pai-form
step energy of each series step (`PAI2021_STEP_OF_SERIES`) on its face flow and face
pressure, the column-end values the constant-efficiency energies take, with
`efficiency(P)` (unit 1, P in Pa), summed in the order press, ads, bd, evac, over
n_CO2_evac (mol) of that cycle times M_CO2. `P_max` (Pa) is the highest pressure at which
the efficiency was evaluated (`eta_pressure_max`), `nothing` if none. Refuses, naming the
node, an adsorption step below P_atm (EC2 (b): the cells' E_T is the constant-efficiency
E_T only without one).

Ref: [pai2021, Eqs. (S10)-(S13); U4; U7]; [haghpanah2013, Eq. (70)]; D036, D037
"""
function point_pai_energy(line::NamedTuple, e::EnergyParameters, efficiency::Function, label::AbstractString)
    k = line.summaries[1]["evaluation"]
    prefix = "iter$(k)_"
    series = steady_energy_series(line.directory, prefix, evaluation_row(line, k).frozen)
    n = steady_moles(joinpath(line.directory, prefix * "performance.csv"), series.cycle, line.run_id)
    below = [P for (s, P) in zip(series.step, series.P_Pa) if s == "ads" && P < e.P_atm]
    isempty(below) || throw(
        ArgumentError(
            "node $label: run $(line.run_id) evaluation $k has an adsorption step at P = $(first(below)) Pa below P_atm = $(e.P_atm) Pa; " *
                "the comparator needs none (EC2 (b))",
        ),
    )
    rows = (name::Symbol) -> findall(==(String(name)), series.step)
    energies = Tuple(
        CO2CaptureAdsorptionModels.pai2021_step_energy(series.Q_m3_s[rows(name)], series.P_Pa[rows(name)], series.dt_s[rows(name)], e, efficiency, step)
            for (name, step) in pairs(PAI2021_STEP_OF_SERIES)
    )
    maxima = filter(!isnothing, [eta_pressure_max(series.P_Pa[rows(name)], e, step) for (name, step) in pairs(PAI2021_STEP_OF_SERIES)])
    return (; E_T = E_T(sum(energies), n, e), P_max = isempty(maxima) ? nothing : maximum(maxima))
end

"""
    comparator(grid::NamedTuple, energies::AbstractDict, labels::AbstractDict) -> NamedTuple

The comparator of question 8 (a), amended 2026-12-27 (decision 6 (a); EC5), on the nominal
`grid` (`plant_grid`) with `energies` by node (`node_energy`) and node `labels`: at every
node whose R_E is defined, E_T_Pai of each curve point (`point_pai_energy`, the pai2021
efficiency with the opt-in above its `P_max` field, the top of Table 1's range, decision 9)
and E_T_const, the cells' E_T, give C(d) (`comparator_node`, over exactly the curve points of
R_E(d)); C is `comparator_max` over exactly those nodes. Returns `C_d`, `P_max` and
`E_T_pai` (by node; `E_T_pai` by (node, level)), `C` (`(C, node)`, `nothing` without a
node), `P_max_all` (Pa), the highest pressure at which the efficiency was evaluated, and
`eta_P_range_max` (Pa), the efficiency model's `P_max`, above which the opt-in applies.
Refuses parameters whose P_f is not P_atm (EC2 (b)).

Ref: [mpc-official-runs plan, question 8 (a), amended 2026-12-27; official-runs tests EC5, decision 11]
"""
function comparator(grid::NamedTuple, energies::AbstractDict, labels::AbstractDict)
    e = haghpanah2013_parameters(table6_operating(grid.case["P_L"])).energy
    e.P_f == e.P_atm || throw(
        ArgumentError("P_f = $(e.P_f) Pa differs from P_atm = $(e.P_atm) Pa; the cells' E_T is the constant-efficiency E_T of the comparator only when they are equal (EC2 (b))"),
    )
    model = pai2021_efficiency(; above_range = true)
    efficiency = P -> pai2021_eta(model, P)
    C_d, P_max = Dict{NTuple{2, Int}, Float64}(), Dict{NTuple{2, Int}, Union{Nothing, Float64}}()
    E_T_pai = Dict{Tuple{NTuple{2, Int}, Int}, Float64}()
    for node in grid.nodes
        energy = energies[node]
        energy.status == "defined" || continue
        curve = [l for l in grid.lines[node] if get(l.summaries[1], "status", nothing) == "found"]
        pai = [point_pai_energy(l, e, efficiency, labels[node]) for l in curve]
        foreach((l, p) -> (E_T_pai[(node, l.level)] = p.E_T), curve, pai)
        const_ = [p.E_T for p in energy.points if p.on_curve]
        C_d[node] = comparator_node([p.E_T for p in pai], const_, energy.nominal_index)
        maxima = filter(!isnothing, [p.P_max for p in pai])
        P_max[node] = isempty(maxima) ? nothing : maximum(maxima)
    end
    nodes = [n for n in grid.nodes if haskey(C_d, n)]
    C = isempty(nodes) ? nothing : comparator_max([C_d[n] for n in nodes], [labels[n] for n in nodes])
    maxima = filter(!isnothing, collect(values(P_max)))
    return (; C_d, P_max, E_T_pai, C, P_max_all = isempty(maxima) ? nothing : maximum(maxima), eta_P_range_max = model.P_max)
end

"""
    member_timing(line::NamedTuple) -> NamedTuple

The cost of one member (RF7, RD10): `load_build` (s), built - script_start of its
load_timing.toml; `wall` (s), the sum of evaluations.csv's `wall_s`, the newton_route time
of each evaluation; `total` (s), their sum; `evaluations`, their number.

Ref: [official-runs tests RF7, RD10]
"""
function member_timing(line::NamedTuple)
    path = joinpath(line.directory, "load_timing.toml")
    isfile(path) || throw(ArgumentError("run $(line.run_id): no load_timing.toml"))
    record = TOML.parsefile(path)
    for key in ("script_start", "built")
        x = get(record, key, nothing)
        (x isa Real && !(x isa Bool) && isfinite(x)) || throw(ArgumentError("run $(line.run_id): load_timing.toml $key = $(repr(x)) s is not a finite number"))
    end
    load_build = record["built"] - record["script_start"]
    wall = sum(e.wall for e in line.evaluations)
    return (; load_build, wall, total = load_build + wall, evaluations = length(line.evaluations))
end

"""
    timing_rows(grid::NamedTuple, resolutions::NamedTuple, labels::AbstractDict) -> NamedTuple{(:members, :classes)}

member_timing.csv (`members`: per node and level, `member_timing` with the member's
dt_resolution) and timing.csv (`classes`: per resolution class, "design"
(`resolutions.design`) and "other", the member and evaluation counts and the mean and
maximum of load_build_s, the sum of wall_s and their total, s).

Ref: [official-runs tests RF7, RD10]
"""
function timing_rows(grid::NamedTuple, resolutions::NamedTuple, labels::AbstractDict)
    members = Vector{Any}[]
    by_class = Dict("design" => NamedTuple[], "other" => NamedTuple[])
    for node in grid.nodes, line in grid.lines[node]
        t = member_timing(line)
        push!(members, Any[labels[node], line.level, line.run_id, line.dt_resolution, t.evaluations, t.load_build, t.wall, t.total])
        push!(by_class[node == grid.design ? "design" : "other"], t)
    end
    classes = Vector{Any}[]
    for (class, dt) in (("design", resolutions.design), ("other", resolutions.other))
        ts = by_class[class]
        isempty(ts) && continue
        stats = (field::Symbol) -> begin
            x = [getfield(t, field) for t in ts]
            (sum(x) / length(x), maximum(x))
        end
        push!(classes, Any[class, dt, length(ts), sum(t.evaluations for t in ts), stats(:load_build)..., stats(:wall)..., stats(:total)...])
    end
    return (; members, classes)
end

"""
    names_text(labels::AbstractVector) -> String

The node labels separated by spaces, or "none".
"""
names_text(labels::AbstractVector) = isempty(labels) ? "none" : join(labels, " ")

"""
    criteria_rows(grid::NamedTuple, choices::AbstractDict, labels::AbstractDict) -> Vector{Vector{Any}}

criteria.csv rows common to every plant, target t1: M1 (plan Sec. 3.7, as the 7a report:
"pass" if every evaluation passes M1, converged and its fallback did not reach its cap, no
line is `stopped_M1` and every node has a point; value the failing evaluations) and
`level_limit` ("reported"; value the nodes at `box_ceiling`, detail the nodes per value).

Ref: [mpc-official-runs plan, Sec. 3.7 M1, amendment 2026-12-23]
"""
function criteria_rows(grid::NamedTuple, choices::AbstractDict, labels::AbstractDict)
    nodes = grid.nodes
    failing = sum(count(e -> !(e.m1_ok && e.converged && e.fallback != "cap"), l.evaluations) for n in nodes for l in grid.lines[n])
    stopped = [labels[n] for n in nodes if any(l -> get(l.summaries[1], "status", nothing) == "stopped_M1", grid.lines[n])]
    no_point = [labels[n] for n in nodes if choices[n].point === nothing]
    unreachable = [labels[n] for n in nodes if choices[n].point !== nothing && choices[n].point.unreachable]
    rows = Vector{Any}[
        Any[
            "M1", "t1", (failing == 0 && isempty(stopped) && isempty(no_point)) ? "pass" : "fail", failing, 0,
            "stopped_M1 lines at: $(names_text(stopped)); Pu target unreachable in the box at: $(names_text(unreachable)); " *
                "no point (no recorded evaluation passing M1 outside stopped_M1 lines) at: $(names_text(no_point))",
        ],
    ]
    limits = Dict(n => ISO.level_limit(grid.lines[n], 1, choices[n].point) for n in nodes)
    ceiling = [labels[n] for n in nodes if limits[n] == ISO.LevelLimits.box_ceiling]
    per_value = join(["$v $(count(n -> limits[n] == v, nodes))" for v in instances(ISO.LevelLimit)], "; ")
    push!(rows, Any["level_limit", "t1", "reported", length(ceiling), nothing, "box_ceiling at: $(names_text(ceiling)); nodes per value: $per_value"])
    return rows
end

"""
    energy_criteria_rows(energies::AbstractDict, labels::AbstractDict, nodes::AbstractVector, pg::NamedTuple, resolved::AbstractDict, unchecked::AbstractDict, comparison::NamedTuple) -> Vector{Vector{Any}}

criteria.csv rows of item 4 on the nominal grid, target t1: `R_E` ("reported"; value
max_d R_E, detail its node, the nodes per status and the nodes left out of max_d);
`resolution_check` ("not available" with the PG report's note where the bar is empty,
otherwise "reported" with the number of resolved nodes, the limit b_rel, the nodes not
resolved, and the nodes left out of the check, `unchecked` of `node_resolutions`, each with
its run IDs); `no_energy_term` (`comparator_verdict`, status "pass" or "flag", value max_d
R_E, limit C, detail with C, its node, the highest pressure at which eta was evaluated and
the opt-in threshold `comparison.eta_P_range_max` (Pa); "not evaluated" without a node with
R_E, kept by the user on 2027-01-02).

Ref: [mpc-official-runs plan, Sec. 6.4 Criteria, amendments 2026-12-23, 2026-12-31, 2027-01-02; official-runs tests ER1 (d), ER2 (c), (d), ER4, EC5]
"""
function energy_criteria_rows(
        energies::AbstractDict, labels::AbstractDict, nodes::AbstractVector, pg::NamedTuple, resolved::AbstractDict,
        unchecked::AbstractDict, comparison::NamedTuple,
    )
    at = (status::AbstractString) -> [labels[n] for n in nodes if energies[n].status == status]
    maximal = max_energy_range([energies[n].R_E for n in nodes], [labels[n] for n in nodes])
    per_status = join(["$s $(length(at(s)))" for s in ENERGY_STATUSES], "; ")
    left_out = join(["$s at: $(names_text(at(s)))" for s in ENERGY_STATUSES[2:end]], "; ")
    rows = Vector{Any}[
        Any[
            "R_E", "t1", "reported", maximal === nothing ? nothing : maximal.R_E, nothing,
            "largest at $(maximal === nothing ? "none" : maximal.node); nodes per status: $per_status; left out of max_d R_E: $left_out",
        ],
    ]
    if pg.b_rel === nothing
        push!(
            rows, Any[
                "resolution_check", "t1", "not available", nothing, nothing,
                "the PG E_T bar of $(pg.report_run) at (ncells $(pg.ncells), max_dt $(pg.max_dt_s) s) is empty: $(pg.note)",
            ],
        )
    else
        checked = [n for n in nodes if haskey(resolved, n)]
        not_resolved = [labels[n] for n in checked if !resolved[n]]
        left_out_check = ["$(labels[n]) (runs $(join(unchecked[n], ' ')))" for n in nodes if haskey(unchecked, n)]
        push!(
            rows, Any[
                "resolution_check", "t1", "reported", count(n -> resolved[n], checked), pg.b_rel,
                "b_rel = $(pg.b_rel) from $(pg.report_run) (bar $(pg.bar) J kg-1 over $(pg.value) J kg-1), applied at every node; " *
                    "resolved iff R_E > 2 b_rel + 2 max|E_T_step|/E_T_nom; not resolved at: $(names_text(not_resolved)); " *
                    "left out, no E_T grid step, at: $(names_text(left_out_check))",
            ],
        )
    end
    if maximal === nothing || comparison.C === nothing
        push!(rows, Any["no_energy_term", "t1", "not evaluated", nothing, nothing, "no node has a defined R_E"])
    else
        verdict = comparator_verdict(maximal.R_E, maximal.node, comparison.C.C, comparison.C.node)
        P = comparison.P_max_all === nothing ? "at no pressure" : "up to $(comparison.P_max_all) Pa"
        push!(
            rows, Any[
                "no_energy_term", "t1", verdict.status, verdict.value, comparison.C.C,
                verdict.detail *
                    "; the comparator of question 8 (a) (amended 2026-12-27), pai2021 eta evaluated $P (opt-in above $(comparison.eta_P_range_max) Pa, D037)",
            ],
        )
    end
    return rows
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), inputs_root::AbstractString = root, repository::AbstractString = package_root()) -> String

Run the report for the config at `config_path` and return its run directory, made under
`root`. The runs are read under `inputs_root` (by default the same results root), the
tracked files from `repository`. Everything is read and checked before the run directory
is made: a refusal leaves nothing behind.
"""
function main(
        config_path::AbstractString; root::AbstractString = results_root(), inputs_root::AbstractString = root,
        repository::AbstractString = package_root(),
    )
    config = TOML.parsefile(config_path)
    settings = report_settings(config)
    file = (name::Symbol) -> tracked_file(repository, getfield(settings, name))
    design = TOML.parsefile(file(:feed_design))
    new_plants = january_new_plants(TOML.parsefile(file(:january_design)), settings.feed_design, settings.january_design)
    factors = plant_factors(design, new_plants, settings.plant)
    resolutions = reference_resolutions(TOML.parsefile(file(:reference_design)))
    snapshot = TOML.parsefile(file(:snapshot))
    scales = ISO.harness_scales(TOML.parsefile(file(:closed_loop_design)))
    nominal_point = TOML.parsefile(file(:nominal_point))
    members = plant_members(inputs_root, settings.check)
    cells = [(; c..., data = read_plant_cell(c.run.directory)) for c in members.cells]
    nominal = nominal_decision(nominal_point, config_table(first(cells).data.config, "case"))
    grid = plant_grid(cells, design, factors, resolutions, nominal)
    level = nominal_level(grid.P_levels, nominal.P_I)
    labels = Dict(n => ISO.node_label(n...) for n in grid.nodes)
    choices = Dict(n => ISO.node_choice(grid.lines[n], 1, nominal, scales, grid.t_box, grid.P_box) for n in grid.nodes)
    reach = (n::NTuple{2, Int}) -> choices[n].point === nothing ? "no_point" : choices[n].point.unreachable ? "unreachable" : "reachable"
    energies = Dict(n => node_energy(grid.lines[n], level, reach(n)) for n in grid.nodes)

    reference = Vector{Any}[]
    for n in grid.nodes
        p = choices[n].point
        best = ISO.re_shortfall(grid.lines[n], 1, grid.target, p)
        y, f = grid.y_axis[n[1]], grid.f_axis[n[2]]
        star = p === nothing ? Any[nothing, nothing, nothing] : Any[p.Re, p.level, p.t_ads]
        push!(
            reference, Any[
                labels[n], settings.plant, node_load(design, y, f), y, f, grid.resolution[n], star..., best.Re, best.level, best.t_ads,
                ISO.level_limit(grid.lines[n], 1, p), energies[n].step_max,
            ],
        )
    end
    criteria = criteria_rows(grid, choices, labels)
    outputs = ["reference.csv" => csv_text(REFERENCE_HEADER, reference)]
    entries = Dict{String, Any}(
        "check" => members.batch.id, "check_batch" => get(members.batch.record, "batch", ""),
        "check_commit" => get(members.batch.record, "commit", ""), "cells" => length(cells), "plant" => settings.plant,
        "feed_design" => settings.feed_design, "feed_design_sha256" => file_sha256(file(:feed_design)),
        "january_design" => settings.january_design, "january_design_sha256" => file_sha256(file(:january_design)), "member_set" => grid.kind,
        "isotherm_factors" => [Dict{String, Any}("field" => f, "factor" => v) for (f, v) in factors],
        "nominal_run" => nominal.run_id, "P_L_Pa" => nominal.P_L, "t_ads_nominal_s" => nominal.t_ads, "P_I_nominal_Pa" => nominal.P_I,
        "nominal_level" => level, "t_ads_scale_s" => scales.t_ads, "P_I_scale_Pa" => scales.P_I, "t_box_s" => collect(grid.t_box),
        "dt_resolution_design_s" => resolutions.design, "dt_resolution_other_s" => resolutions.other,
        "design_node" => ISO.node_label(grid.design...), "y_feed_axis" => grid.y_axis, "flow_factor_axis" => grid.f_axis,
        "P_I_levels_Pa" => grid.P_levels, "target_purity" => grid.target,
    )
    if grid.kind == "grid"
        pg = pg_bar_record(snapshot, grid.numerics)
        no_check = (;
            resolved = Dict{NTuple{2, Int}, Bool}(), thresholds = Dict{NTuple{2, Int}, Float64}(), unchecked = Dict{NTuple{2, Int}, Vector{String}}(),
        )
        (; resolved, thresholds, unchecked) = pg.b_rel === nothing ? no_check : node_resolutions(grid.nodes, grid.lines, energies, pg.b_rel)
        comparison = comparator(grid, energies, labels)
        append!(criteria, energy_criteria_rows(energies, labels, grid.nodes, pg, resolved, unchecked, comparison))
        ranges = Vector{Any}[]
        curve = Vector{Any}[]
        for n in grid.nodes
            r = energies[n]
            resolution = r.status != "defined" ? nothing : pg.b_rel === nothing ? "not available" :
                haskey(unchecked, n) ? "not checked" : resolved[n] ? "resolved" : "not resolved"
            push!(
                ranges, Any[
                    labels[n], grid.y_axis[n[1]], grid.f_axis[n[2]], grid.resolution[n], r.status, r.R_E, r.E_T_nom, r.E_T_min, r.E_T_max,
                    r.n_curve, r.n_infeasible, r.n_stopped, r.n_lower_end, r.step_max, get(thresholds, n, nothing), resolution,
                    get(comparison.C_d, n, nothing), get(comparison.P_max, n, nothing),
                ],
            )
            for (line, point) in zip(grid.lines[n], r.points)
                push!(
                    curve, Any[
                        labels[n], line.level, line.P_I, line.run_id, point.status, point.on_curve, get(line.summaries[1], "t_ads_s", nothing),
                        point.E_T, point.E_T_step, line.dt_resolution, get(comparison.E_T_pai, (n, line.level), nothing),
                    ],
                )
            end
        end
        push!(outputs, "energy_range.csv" => csv_text(ENERGY_RANGE_HEADER, ranges), "curve.csv" => csv_text(CURVE_HEADER, curve))
        merge!(
            entries, Dict{String, Any}(
                "pg_bar_report_run" => pg.report_run, "pg_bar_run" => pg.run, "pg_bar_bar" => pg.bar, "pg_bar_value" => pg.value,
                "pg_bar_note" => pg.note,
            ),
        )
        pg.b_rel === nothing || (entries["b_rel"] = pg.b_rel)
        if comparison.C !== nothing
            entries["C"], entries["C_node"] = comparison.C.C, comparison.C.node
        end
        comparison.P_max_all === nothing || (entries["eta_P_max_Pa"] = comparison.P_max_all)
    end
    timing = timing_rows(grid, resolutions, labels)
    push!(
        outputs, "criteria.csv" => csv_text(CRITERIA_HEADER, criteria), "timing.csv" => csv_text(TIMING_HEADER, timing.classes),
        "member_timing.csv" => csv_text(MEMBER_TIMING_HEADER, timing.members),
    )
    tracked = [settings.nominal_point, settings.closed_loop_design, settings.reference_design, settings.snapshot, settings.feed_design, settings.january_design]
    inputs = inputs_text(repository, tracked; entries)
    apply_execution(config)

    run = start_run("plant_reference_report", config_path; root, repository)
    for (name, text) in outputs
        write_output(run, name, text)
    end
    write_output(run, "inputs.toml", inputs)
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/plant_reference_report.jl <config.toml>")
    main(only(ARGS))
end
