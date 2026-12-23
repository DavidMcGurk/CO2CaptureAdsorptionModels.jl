# Item 7a report (docs/plans/mpc-official-runs.md, Secs. 2.2, 2.4, 3.7 with its amendment of
# 2026-12-19, and Sec. 10): the u_ss(d) map of the N = 30 controller model from the C2a
# iso-purity cells, u_ss = argmax Re subject to Pu >= the target over the P_I lines of each
# feed node, with the tie rule, the unreachable rule and the flags of criteria M3, M5, M6;
# the per-line table, criteria M1-M6, and the N = 30 diagnostic pair of Sec. 2.2. Reads its
# runs through the C2a array check's batch.toml, by run ID, and simulates nothing.
#
#     julia --project experiments/iso_purity_report.jl experiments/configs/iso_purity_report.toml
#
# Outputs: map.csv (Sec. 10), cells.csv (one row per cell and target: status, the line's
# point, its M6 magnitudes and flag, whether it was a candidate and chosen), criteria.csv
# (criterion, target, status, value, limit, detail), diagnostics.csv and jumps.csv (the
# diagnostics of the amendments of 2026-12-22 and 2026-12-23, reported with no criterion: per
# node and target, and per node of each M3 pair), pair.csv (override minus departures of
# the pair's steady Pu, Re, E_T and productivity, with both run IDs and the productivity
# basis) and inputs.toml (run IDs, the values used, and the SHA-256 of the tracked files read). Times in s, pressures in Pa, Pu, Re, y_feed and
# the flow factor 1, E_T in J kg⁻¹, productivity in mol m⁻³ s⁻¹.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: config_seed, package_root
using TOML: TOML

# Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "execution.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "report_inputs.jl"))

const TOP_ENTRIES = ("seed", "execution", "inputs", "pair")
const INPUT_ENTRIES = ("c2a_check", "nominal_point", "closed_loop_design")
const PAIR_ENTRIES = ("override", "departures")
# Member configs of the cells, as tools/iso_purity_configs.jl names them.
const CELL_CONFIG = r"^cell_y(\d+)_f(\d+)_p(\d+)\.toml$"
# Target statuses of experiments/common/iso_purity.jl `iso_purity_chain`, and "pending".
const LINE_STATUSES = ("found", "lower_end_feasible", "infeasible_in_bounds", "stopped_M1")
const CANDIDATE_STATUSES = ("found", "lower_end_feasible")
# The columns of evaluations.csv (experiments/iso_purity_cell.jl EVALUATIONS_HEADER) read here.
const EVALUATION_COLUMNS = ("evaluation", "t_ads_s", "P_I_Pa", "purity", "recovery", "converged", "fallback", "m1_ok")
# The pair's quantities, performance.csv columns, with their units.
const PAIR_QUANTITIES = (
    ("purity", "1"), ("recovery", "1"), ("E_T_J_per_kg", "J kg-1"), ("productivity_mol_m3_s", "mol m-3 s-1"),
)
const CELLS_HEADER = [
    "node", "y_feed", "flow_factor", "P_I_level", "P_I_Pa", "run_id", "target", "target_purity", "status", "m1",
    "evaluations", "t_ads_s", "purity", "recovery", "E_T_J_per_kg", "productivity_mol_m3_s", "productivity_basis",
    "recovery_step", "max_Pu_decrease", "max_Re_increase", "m6_threshold", "non_monotone", "candidate", "chosen",
]
const CRITERIA_HEADER = ["criterion", "target", "status", "value", "limit", "detail"]
const DIAGNOSTICS_HEADER = [
    "node", "y_feed", "flow_factor", "target", "target_purity", "P_I_level", "t_ads_s", "Re", "Re_shortfall",
    "best_P_I_level", "best_t_ads_s", "Re_increase_feasible", "points_above", "level_limit",
]
const JUMPS_HEADER = ["target", "node", "neighbour", "P_I_level", "neighbour_P_I_level", "continuity_cost"]
const PAIR_HEADER = ["quantity", "unit", "difference", "override_run", "departures_run", "productivity_basis"]
# Plan Sec. 2.1, "Productivity": basis M5 (a), with a basis column, until decision 8 of
# docs/plans/haghpanah2013-reproduction.md.
const PRODUCTIVITY_BASIS = "M5 (a)"
# The tables in which the pair's two configs may differ (Sec. 2.2: only in how D_L is set).
const PAIR_DIFFERING = ("feed_node", "departures")

"""
    report_settings(config::AbstractDict) -> NamedTuple

The checked config: `c2a_check` (the run ID of the C2a array check), `nominal_point` and
`closed_loop_design` (tracked files, relative to the repository), and `pair`, the member
configs `override` and `departures` of the N = 30 diagnostic pair. Requires the top-level
`seed` (recorded; nothing draws from it) and refuses missing, unknown or non-text entries.
"""
function report_settings(config::AbstractDict)
    unknown = sort!([key for key in keys(config) if !(key in TOP_ENTRIES)])
    isempty(unknown) || throw(ArgumentError("config: unknown entries $unknown"))
    config_seed(config)
    tables = Dict{String, Any}()
    for (name, entries) in (("inputs", INPUT_ENTRIES), ("pair", PAIR_ENTRIES))
        table = config_table(config, name)
        check_known_entries(table, entries; table_name = name)
        for entry in entries
            get(table, entry, nothing) isa AbstractString || throw(ArgumentError("config [$name] $entry must be text, got $(repr(get(table, entry, nothing)))"))
        end
        tables[name] = table
    end
    inputs, pair = tables["inputs"], tables["pair"]
    return (;
        c2a_check = String(inputs["c2a_check"]), nominal_point = String(inputs["nominal_point"]),
        closed_loop_design = String(inputs["closed_loop_design"]),
        pair = (; override = String(pair["override"]), departures = String(pair["departures"])),
    )
end

"""
    c2a_members(root::AbstractString, check_id::AbstractString, pair::NamedTuple) -> NamedTuple

The runs of the C2a array check `check_id` under the results root `root`
(experiments/common/report_inputs.jl `load_batch`, which refuses a failed check, problems
or a non-empty resubmit list): `batch`; `cells`, one per member whose config is
`cell_y<i>_f<j>_p<k>.toml`, with its `stem`, `indices` (i, j, k) and `run` (`batch_run`);
and the pair's `override` and `departures` runs, the members whose configs are `pair`'s.
Refuses a member that is neither, a cell config or pair config given twice or missing, a
member without a `config`, and a run whose provenance lacks `dirty = false` or
`on_origin_main = true` (an official map comes from a clean commit on origin/main, as the
controller-model report requires). Every missing run directory is named in one `ArgumentError` before any
provenance is read; then each run's provenance is checked against its member and the
batch (`check_member_run`).

Ref: [mpc-official-runs plan, Sec. 3.7, amendment 2026-12-19 ("runs are found from batch IDs and member labels")]
"""
function c2a_members(root::AbstractString, check_id::AbstractString, pair::NamedTuple)
    batch = load_batch(root, check_id)
    cells = Tuple{String, NTuple{3, Int}, String}[]
    pair_labels = Dict{String, String}()
    for member in batch.members
        config = get(member, "config", nothing)
        config isa AbstractString || throw(ArgumentError("batch $check_id: member $(member["label"]) records no config"))
        m = match(CELL_CONFIG, basename(config))
        if m !== nothing
            indices = Tuple(parse.(Int, m.captures))
            any(c -> c[2] == indices, cells) && throw(ArgumentError("batch $check_id: the cell config $config appears twice"))
            push!(cells, (splitext(basename(config))[1], indices, member["label"]))
        elseif config in (pair.override, pair.departures)
            role = config == pair.override ? "override" : "departures"
            haskey(pair_labels, role) && throw(ArgumentError("batch $check_id: the pair config $config appears twice"))
            pair_labels[role] = member["label"]
        else
            throw(ArgumentError("batch $check_id: member $(member["label"]) has config $config, neither a cell nor the pair's"))
        end
    end
    isempty(cells) && throw(ArgumentError("batch $check_id has no cell members"))
    for (role, config) in (("override", pair.override), ("departures", pair.departures))
        haskey(pair_labels, role) || throw(ArgumentError("batch $check_id has no member with the pair's $role config $config"))
    end
    absent = [
        "$(m["label"]) ($(basename(m["run_directory"])))" for m in batch.members
            if !isdir(joinpath(root, basename(m["run_directory"])))
    ]
    isempty(absent) || throw(ArgumentError("batch $check_id: no run directory under $root for $(join(absent, "; "))"))
    clean = (label::AbstractString) -> begin
        run = batch_run(root, batch, label)
        get(run.provenance, "dirty", nothing) === false ||
            throw(ArgumentError("run $(run.run_id): dirty = $(repr(get(run.provenance, "dirty", nothing))); the map needs runs from a clean tree"))
        get(run.provenance, "on_origin_main", nothing) === true || throw(
            ArgumentError("run $(run.run_id): on_origin_main = $(repr(get(run.provenance, "on_origin_main", nothing))); the map needs runs from a commit on origin/main"),
        )
        run
    end
    return (;
        batch, cells = [(; stem, indices, run = clean(label)) for (stem, indices, label) in cells],
        override = clean(pair_labels["override"]), departures = clean(pair_labels["departures"]),
    )
end

"""
    text_bool(text::AbstractString, where_::AbstractString) -> Bool

`true` or `false` from their text, or an `ArgumentError` naming `where_` and the text.
"""
function text_bool(text::AbstractString, where_::AbstractString)
    text in ("true", "false") || throw(ArgumentError("$where_: $(repr(text)) is not true or false"))
    return text == "true"
end

"""
    read_cell(directory::AbstractString) -> NamedTuple

The outputs of one iso-purity cell run (experiments/iso_purity_cell.jl) in `directory`:
`run_id`; `summaries`, target1.toml and target2.toml as Dicts (each checked to carry its
`target_index`; a pending second target has status `"pending"`); `evaluations`, the rows
of evaluations.csv as (evaluation, t_ads (s), P_I (Pa), purity, recovery, converged,
fallback, m1_ok); and the `[case]`, `[numerics]` and `[cell]` tables of its config.toml. Refuses a
missing file, an incomplete evaluations.csv, a missing column and an unparsable or
non-finite (NaN, Inf) value.
"""
function read_cell(directory::AbstractString)
    run_id = basename(directory)
    summaries = Dict{String, Any}[]
    for i in 1:2
        path = joinpath(directory, "target$i.toml")
        isfile(path) || throw(ArgumentError("run $run_id: no target$i.toml"))
        summary = TOML.parsefile(path)
        get(summary, "target_index", nothing) == i ||
            throw(ArgumentError("run $run_id: target$i.toml has target_index $(repr(get(summary, "target_index", nothing)))"))
        push!(summaries, summary)
    end
    path = joinpath(directory, "evaluations.csv")
    rows = read_table(path; complete = true)
    isempty(rows) && throw(ArgumentError("run $run_id: evaluations.csv has no rows"))
    absent = [c for c in EVALUATION_COLUMNS if !haskey(first(rows), c)]
    isempty(absent) || throw(ArgumentError("run $run_id: evaluations.csv has no columns $absent"))
    number = (row::AbstractDict, c::AbstractString) -> begin
        value = tryparse(Float64, row[c])
        (value !== nothing && isfinite(value)) ||
            throw(ArgumentError("run $run_id: evaluations.csv $c = $(repr(row[c])) is not a finite number"))
        value
    end
    evaluations = [
        (;
            evaluation = parse(Int, row["evaluation"]), t_ads = number(row, "t_ads_s"), P_I = number(row, "P_I_Pa"),
            purity = number(row, "purity"), recovery = number(row, "recovery"),
            converged = text_bool(row["converged"], "run $run_id evaluations.csv converged"), fallback = row["fallback"],
            m1_ok = text_bool(row["m1_ok"], "run $run_id evaluations.csv m1_ok"),
        ) for row in rows
    ]
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    return (;
        run_id, summaries, evaluations, case = config_table(config, "case"), numerics = config_table(config, "numerics"),
        cell = config_table(config, "cell"),
    )
end

"""
    summary_number(summary::AbstractDict, key::AbstractString, run_id::AbstractString) -> Float64

The finite number `key` of a target summary of the run `run_id`, or an `ArgumentError`
naming both (also for NaN and Inf, which TOML can hold).
"""
function summary_number(summary::AbstractDict, key::AbstractString, run_id::AbstractString)
    value = get(summary, key, nothing)
    (value isa Real && !(value isa Bool) && isfinite(value)) ||
        throw(ArgumentError("run $run_id: target$(get(summary, "target_index", "?")).toml $key = $(repr(value)), not a finite number"))
    return Float64(value)
end

"""
    node_grid(cells::AbstractVector) -> NamedTuple

The rectangular grid of the cells (`c2a_members` cells with `data`, `read_cell`), plan
Sec. 3.7 and question 2 (a): `y_axis`, `f_axis` and `P_levels` (Pa), the sorted unique
y_feed, flow_factor and P_I of target1.toml, with every combination one cell whose stem
indices (`cell_y<i>_f<j>_p<k>`) are its positions on the axes; `dP_I` (Pa), the P_I step,
the levels being uniformly spaced; `t_box` (s), `dt_resolution` (s) and `P_box` (Pa), the
first and last levels; `targets`, the purity target (1) of each target index, `nothing`
for a pending second target; `pending`; `case` and `numerics`, the cells' common `[case]`
and `[numerics]`; and `lines`,
by node (i, j) the cells' lines in level order as (level, P_I, run_id, summaries,
evaluations). Refuses a cell whose box, targets, case, numerics or second-target status
differ from the others', and an evaluation at another P_I than its line's.
"""
function node_grid(cells::AbstractVector)
    first_summary = (c::NamedTuple) -> c.data.summaries[1]
    value = (c::NamedTuple, key::AbstractString) -> summary_number(first_summary(c), key, c.data.run_id)
    y_axis = sort!(unique(value(c, "y_feed") for c in cells))
    f_axis = sort!(unique(value(c, "flow_factor") for c in cells))
    P_levels = sort!(unique(value(c, "P_I_Pa") for c in cells))
    length(cells) == length(y_axis) * length(f_axis) * length(P_levels) || throw(
        ArgumentError("$(length(cells)) cells for $(length(y_axis)) y_feed x $(length(f_axis)) flow_factor x $(length(P_levels)) P_I values"),
    )
    (length(y_axis) >= 2 && length(f_axis) >= 2 && length(P_levels) >= 2) ||
        throw(ArgumentError("the grid needs at least 2 values of y_feed, flow_factor and P_I"))
    dP_I = (last(P_levels) - first(P_levels)) / (length(P_levels) - 1)
    # The levels are first + k (last - first)/(n - 1) (tools/iso_purity_configs.jl), so equal
    # steps up to round-off; a tolerance far below one step.
    all(d -> isapprox(d, dP_I; rtol = 1.0e-9), diff(P_levels)) ||
        throw(ArgumentError("the P_I levels $P_levels Pa are not uniformly spaced"))
    reference = first(cells)
    box = (c::NamedTuple, s::AbstractDict) -> Tuple(summary_number(s, key, c.data.run_id) for key in ("t_ads_low_s", "t_ads_high_s", "dt_resolution_s"))
    t_low, t_high, dt_resolution = box(reference, first_summary(reference))
    pending = reference.data.summaries[2]["status"] == "pending"
    targets = Union{Nothing, Float64}[summary_number(first_summary(reference), "target_purity", reference.data.run_id), nothing]
    pending || (targets[2] = summary_number(reference.data.summaries[2], "target_purity", reference.data.run_id))
    lines = Dict{NTuple{2, Int}, Vector{NamedTuple}}()
    for c in cells
        run_id = c.data.run_id
        (i, j, k) = c.indices
        found = (value(c, "y_feed"), value(c, "flow_factor"), value(c, "P_I_Pa"))
        (checkbounds(Bool, y_axis, i) && checkbounds(Bool, f_axis, j) && checkbounds(Bool, P_levels, k) && found == (y_axis[i], f_axis[j], P_levels[k])) ||
            throw(ArgumentError("run $run_id ($(c.stem)): y_feed, flow_factor, P_I = $found are not at its stem's axis indices"))
        for (n, s) in enumerate(c.data.summaries)
            Tuple(summary_number(s, key, run_id) for key in ("y_feed", "flow_factor", "P_I_Pa")) == found ||
                throw(ArgumentError("run $run_id: target$n.toml is at another node or P_I"))
            (n == 2 && pending) && continue
            box(c, s) == (t_low, t_high, dt_resolution) ||
                throw(ArgumentError("run $run_id: target$n.toml box $(box(c, s)) s, the cells' is $((t_low, t_high, dt_resolution)) s"))
        end
        (c.data.summaries[2]["status"] == "pending") == pending ||
            throw(ArgumentError("run $run_id: the second target is $(pending ? "not " : "")pending, unlike run $(reference.data.run_id)'s"))
        for n in (pending ? 1 : 1:2)
            summary_number(c.data.summaries[n], "target_purity", run_id) == targets[n] ||
                throw(ArgumentError("run $run_id: target$n.toml target_purity differs from run $(reference.data.run_id)'s"))
        end
        c.data.case == reference.data.case || throw(ArgumentError("run $run_id: [case] differs from run $(reference.data.run_id)'s"))
        c.data.numerics == reference.data.numerics ||
            throw(ArgumentError("run $run_id: [numerics] differs from run $(reference.data.run_id)'s"))
        all(e -> e.P_I == found[3], c.data.evaluations) ||
            throw(ArgumentError("run $run_id: evaluations.csv holds a P_I other than the line's $(found[3]) Pa"))
        line = (; level = k, P_I = found[3], run_id, summaries = c.data.summaries, evaluations = c.data.evaluations)
        push!(get!(lines, (i, j), NamedTuple[]), line)
    end
    foreach(v -> sort!(v; by = l -> l.level), values(lines))
    return (;
        y_axis, f_axis, P_levels, dP_I, t_box = (t_low, t_high), dt_resolution, P_box = (first(P_levels), last(P_levels)),
        targets, pending, case = reference.data.case, numerics = reference.data.numerics, lines,
    )
end

"""
    nominal_decision(nominal_point::AbstractDict, case::AbstractDict) -> NamedTuple

The nominal decision of the tie rule (plan Sec. 3.7), as tools/iso_purity_configs.jl
`design_point` forms it: the Table 6 row of the cells' `[case]` (`table6_operating(P_L)`,
P_L in Pa), `t_ads` (s) = the snapshot's `[nominal] t_ads_factor` times the row's t_ads,
`P_I` (Pa) = the row's. Returns them with `P_L`, the factor, the snapshot's `run_id` and
the design feed, the row's: `y_design`, its y_feed (1), and `v_design`, its v_feed
(m s⁻¹), the velocity a node's flow factor multiplies (experiments/common/feed_node.jl
`config_feed_node`). Refuses a case other than the haghpanah2013
Table 6 set and a snapshot whose one departure is not of this row's t_ads.
"""
function nominal_decision(nominal_point::AbstractDict, case::AbstractDict)
    (get(case, "spec", nothing) == "haghpanah2013" && get(case, "parameter_set", nothing) == "table6") ||
        throw(ArgumentError("the cells' [case] $(repr(case)) is not haghpanah2013 table6"))
    P_L = case["P_L"]
    row = table6_operating(P_L)
    nominal = nominal_point["nominal"]
    factor = nominal["t_ads_factor"]
    departure = only(nominal["departures"])
    (departure["input"] == "operating.t_ads" && departure["spec_value"] == row.t_ads && departure["factor"] === factor) ||
        throw(ArgumentError("the nominal snapshot's departure $(repr(departure)) is not of the row's t_ads = $(row.t_ads) s"))
    return (;
        t_ads = factor * row.t_ads, P_I = row.P_I, P_L = Float64(P_L), t_ads_factor = factor, run_id = nominal_point["run_id"],
        y_design = haghpanah2013_parameters(row).operating.y_feed, v_design = haghpanah2013_parameters(row).operating.v_feed,
    )
end

"""
    design_node(grid::NamedTuple, nominal::NamedTuple) -> Union{Nothing, NTuple{2, Int}}

The node (i, j) of `grid` (`node_grid`) at the design feed of `nominal`
(`nominal_decision`): y_feed = `y_design` and a feed velocity, flow factor times
`v_design` as `config_feed_node` forms it, equal to `v_design`; `nothing` if no node is.
"""
function design_node(grid::NamedTuple, nominal::NamedTuple)
    # The axes are the design file's decimal values read back through TOML; a tolerance far
    # below any axis spacing, only to absorb round-off.
    at = (a::Real, b::Real) -> isapprox(a, b; rtol = 1.0e-9)
    i = findfirst(y -> at(y, nominal.y_design), grid.y_axis)
    j = findfirst(f -> at(f * nominal.v_design, nominal.v_design), grid.f_axis)
    return (i === nothing || j === nothing) ? nothing : (i, j)
end

"""
    harness_scales(design::AbstractDict) -> NamedTuple{(:t_ads, :P_I)}

The harness's scaled variables' scales (closed-loop plan Sec. 2.3; amendment 2026-12-19):
`[controller] t_ads_scale` (s) and `P_I_scale` (Pa) of a closed-loop design or config.
"""
function harness_scales(design::AbstractDict)
    controller = config_table(design, "controller")
    return (;
        t_ads = positive_real(controller, "t_ads_scale", "s"; table_name = "controller"),
        P_I = positive_real(controller, "P_I_scale", "Pa"; table_name = "controller"),
    )
end

"""
    scaled_distance(t_ads::Real, P_I::Real, nominal::NamedTuple, scales::NamedTuple) -> Real

The distance of the decision (`t_ads` in s, `P_I` in Pa) from the `nominal` one in the
harness's scaled variables: the Euclidean norm of ((t_ads − t_nom)/t_ads_scale,
(P_I − P_I_nom)/P_I_scale), `nominal` and `scales` with fields `t_ads` (s), `P_I` (Pa).

Ref: [mpc-official-runs plan, Sec. 3.7 tie rule, amendment 2026-12-19 (Euclidean distance)]
"""
scaled_distance(t_ads::Real, P_I::Real, nominal::NamedTuple, scales::NamedTuple) =
    hypot((t_ads - nominal.t_ads) / scales.t_ads, (P_I - nominal.P_I) / scales.P_I)

"""
    line_candidate(line::NamedTuple, target::Integer) -> Union{Nothing, NamedTuple}

The point of a P_I line (`node_grid` lines) for target `target` if its status is `found`
or `lower_end_feasible`: (level, t_ads (s), P_I (Pa), Re, Pu, resolution), the
resolution M2's |recovery_step| for a found point and `nothing` for one feasible at the
box's lower end (no final bisection step); otherwise `nothing`. Refuses an unknown status
and a candidate whose purity is below the target.
"""
function line_candidate(line::NamedTuple, target::Integer)
    s = line.summaries[target]
    status = get(s, "status", nothing)
    status in LINE_STATUSES || throw(ArgumentError("run $(line.run_id): target$target.toml status $(repr(status)) is not one of $LINE_STATUSES"))
    status in CANDIDATE_STATUSES || return nothing
    Pu = summary_number(s, "purity", line.run_id)
    Pu >= summary_number(s, "target_purity", line.run_id) ||
        throw(ArgumentError("run $(line.run_id): target$target.toml has status $status with purity $Pu below its target"))
    resolution = status == "found" ? abs(summary_number(s, "recovery_step", line.run_id)) : nothing
    return (;
        level = line.level, t_ads = summary_number(s, "t_ads_s", line.run_id), P_I = line.P_I,
        Re = summary_number(s, "recovery", line.run_id), Pu, resolution,
    )
end

"""
    MapPoint{T <: Real}

The chosen point of a node of the map for one target (`node_choice`): its P_I `level`
(1-based index on the P_I levels), `t_ads` (s), `P_I` (Pa), `Re` and `Pu` (1),
`Re_resolution` (1), its own |recovery_step| (M2), `nothing` where it has none
(`lower_end_feasible` or unreachable); and the flags of map.csv, each a `Bool`:
`unreachable` (no line reaches the target, the highest-Pu point), `on_bound` (M5) and
`non_monotone` (M6, the chosen line's). A node without a point has none (`nothing`), so
that no flag is ever empty.

Ref: [mpc-official-runs plan, Sec. 3.7 (unreachable cell, M2, M5, M6), Sec. 10, amendment 2026-12-23]
"""
struct MapPoint{T <: Real}
    level::Int
    t_ads::T
    P_I::T
    Re::T
    Pu::T
    Re_resolution::Union{Nothing, T}
    unreachable::Bool
    on_bound::Bool
    non_monotone::Bool
end

"""
    LevelLimits

Holds `LevelLimit`, what bounds a node's chosen P_I level from above for one target
(`level_limit`: the diagnostics.csv column and the criteria.csv row). A module of its own, so that the values'
names do not clash with the script's variables:
- `box_ceiling`: the next level up is `infeasible_in_bounds`, the chosen level set by the
  t_ads box's ceiling;
- `interior`: the next level up is feasible (`found` or `lower_end_feasible`), the chosen
  level preferred by argmax Re and the tie rule;
- `above_stopped_M1`: the next level up is `stopped_M1`, its feasibility unknown;
- `top_level`: the chosen level is the highest P_I level;
- `unreachable`: no level reaches the target, the level that of the highest-Pu point;
- `no_point`: the node has no point.

Ref: [mpc-official-runs plan, Sec. 3.7, amendment 2026-12-23]
"""
module LevelLimits
    @enum LevelLimit box_ceiling interior above_stopped_M1 top_level unreachable no_point
end
using .LevelLimits: LevelLimit

"""
    tie_choice(candidates::AbstractVector, nominal::NamedTuple, scales::NamedTuple) -> NamedTuple{(:choice, :window, :tie_set)}

The map's point among the feasible lines' points `candidates` (`line_candidate`): the
best points are those of exactly the highest Re; the window is the best point's own
resolution (0, exact ties only, where it has none), and, where several points share the
highest Re exactly, the largest of their resolutions (a point without one counting 0), so
that the window does not depend on the candidates' order; the tie set is every candidate
with Re at least the highest minus the window; the choice is the tie set's point nearest
the `nominal` decision in the harness's scaled variables (`scaled_distance`), an exact
tie in distance going to the lower P_I. Returns the choice, the window and the tie set's
size.

Ref: [mpc-official-runs plan, Sec. 3.7 tie rule and M2, amendment 2026-12-19]
"""
function tie_choice(candidates::AbstractVector, nominal::NamedTuple, scales::NamedTuple)
    isempty(candidates) && throw(ArgumentError("the tie rule needs at least one candidate"))
    best_Re = maximum(c.Re for c in candidates)
    window = maximum(c.resolution === nothing ? 0.0 : Float64(c.resolution) for c in candidates if c.Re == best_Re)
    ties = [c for c in candidates if c.Re >= best_Re - window]
    choice = ties[argmin([(scaled_distance(c.t_ads, c.P_I, nominal, scales), c.P_I) for c in ties])]
    return (; choice, window, tie_set = length(ties))
end

"""
    highest_purity_point(evaluations::AbstractVector) -> NamedTuple

The recorded evaluation with the highest purity among `evaluations` (fields `purity`,
`P_I` in Pa, `t_ads` in s), an exact tie going to the lower P_I, then the lower t_ads: the
point of a node where no line reaches the target ("the highest-Pu point, flagged, as the
harness's infeasible mode").

Ref: [mpc-official-runs plan, Sec. 3.7 (unreachable cell), Sec. 10 unreachable_<t>]
"""
function highest_purity_point(evaluations::AbstractVector)
    isempty(evaluations) && throw(ArgumentError("no recorded evaluation to take the highest-Pu point from"))
    return evaluations[argmax([(e.purity, -e.P_I, -e.t_ads) for e in evaluations])]
end

"""
    line_monotonicity(evaluations::AbstractVector, threshold::Real) -> NamedTuple{(:max_Pu_decrease, :max_Re_increase, :flagged)}

Criterion M6 on one P_I line's recorded evaluations (fields `t_ads` in s, `purity`,
`recovery`), in t_ads order: `max_Pu_decrease`, the largest Pu_a − Pu_b, and
`max_Re_increase`, the largest Re_b − Re_a, over every pair of evaluations with
t_a < t_b (0 when Pu never decreases, Re never increases, or there is no pair); `flagged`
if either exceeds `threshold` (1, strictly: "by more than the Re resolution"). Refuses
two evaluations at one t_ads.

Ref: [mpc-official-runs plan, Sec. 3.7 M6, Sec. 2.4 stated assumption, amendment 2026-12-19]
"""
function line_monotonicity(evaluations::AbstractVector, threshold::Real)
    sorted = sort(evaluations; by = e -> e.t_ads)
    allunique(e.t_ads for e in sorted) || throw(ArgumentError("a P_I line records two evaluations at one t_ads"))
    max_Pu_decrease, max_Re_increase = 0.0, 0.0
    isempty(sorted) && return (; max_Pu_decrease, max_Re_increase, flagged = false)
    # Running maximum of Pu and minimum of Re over the earlier evaluations: every pair in O(n).
    highest_Pu, lowest_Re = first(sorted).purity, first(sorted).recovery
    for e in sorted[2:end]
        max_Pu_decrease = max(max_Pu_decrease, highest_Pu - e.purity)
        max_Re_increase = max(max_Re_increase, e.recovery - lowest_Re)
        highest_Pu, lowest_Re = max(highest_Pu, e.purity), min(lowest_Re, e.recovery)
    end
    return (; max_Pu_decrease, max_Re_increase, flagged = max_Pu_decrease > threshold || max_Re_increase > threshold)
end

"""
    on_bound(t_ads::Real, P_I::Real, t_box::NTuple{2, Real}, P_box::NTuple{2, Real}) -> Bool

Criterion M5: whether the point (`t_ads` in s, `P_I` in Pa) lies on an end of the t_ads
box `t_box` (s) or of the P_I box `P_box` (Pa). Exact equality: the points are grid
points as the cells wrote them, and the P_I box's ends are the end levels.

Ref: [mpc-official-runs plan, Sec. 3.7 M5, Sec. 10 on_bound_<t>]
"""
on_bound(t_ads::Real, P_I::Real, t_box::NTuple{2, Real}, P_box::NTuple{2, Real}) = t_ads in t_box || P_I in P_box

"""
    node_choice(lines::AbstractVector, target::Integer, nominal::NamedTuple, scales::NamedTuple, t_box::NTuple{2, Real}, P_box::NTuple{2, Real}) -> NamedTuple

The map's entry at one node for target `target` from the node's P_I `lines` (`node_grid`):
the lines whose status is `stopped_M1` are excluded (M1 fails at the node); the
candidates are the others' feasible points (`line_candidate`); with none, the node is
unreachable and takes the highest-Pu recorded evaluation passing M1 (`m1_ok`) of those
lines (`highest_purity_point`), with no resolution; otherwise the tie rule (`tie_choice`).
Reading, not stated in the plan: evaluations failing M1 enter neither that point nor M6's
`line_monotonicity`, on any line (the amendment excludes `stopped_M1` lines; a line live
for one target can hold such an evaluation when the other target's bisection stopped it);
M1 (`criteria_rows`) counts them.
Returns `point`, the `MapPoint` (with the flags `unreachable`, `on_bound` (M5) and
`non_monotone` (M6, the chosen line's)); `threshold`, M6's (the chosen point's resolution,
0 where it has none); `line_flags`, `line_monotonicity` of every line at that threshold;
`candidates`, the candidate levels; `tie_set` and `window`. A node with no recorded
evaluation passing M1 outside stopped lines (every line `stopped_M1`, or none passing) has
no point: `point` is `nothing`; M1 fails there (`criteria_rows`), and it is not refused.

Ref: [mpc-official-runs plan, Sec. 3.7 (tie rule, unreachable cell, M1, M5, M6), amendments 2026-12-19, 2026-12-23]
"""
function node_choice(
        lines::AbstractVector, target::Integer, nominal::NamedTuple, scales::NamedTuple, t_box::NTuple{2, Real},
        P_box::NTuple{2, Real},
    )
    live = [l for l in lines if get(l.summaries[target], "status", nothing) != "stopped_M1"]
    candidates = NamedTuple[]
    for l in live
        c = line_candidate(l, target)
        c === nothing || push!(candidates, c)
    end
    passing = (l::NamedTuple) -> [e for e in l.evaluations if e.m1_ok]
    if isempty(candidates)
        evaluations = [merge(e, (; level = l.level)) for l in live for e in passing(l)]
        if isempty(evaluations)
            return (;
                point = nothing, threshold = 0.0, line_flags = [line_monotonicity(passing(l), 0.0) for l in lines],
                candidates = Int[], tie_set = 0, window = nothing,
            )
        end
        e = highest_purity_point(evaluations)
        point = (; level = e.level, t_ads = e.t_ads, P_I = e.P_I, Re = e.recovery, Pu = e.purity, resolution = nothing)
        unreachable, tie_set, window = true, 0, nothing
    else
        (; choice, window, tie_set) = tie_choice(candidates, nominal, scales)
        point, unreachable = choice, false
    end
    threshold = point.resolution === nothing ? 0.0 : Float64(point.resolution)
    line_flags = [line_monotonicity(passing(l), threshold) for l in lines]
    chosen = findfirst(l -> l.level == point.level, lines)
    map_point = MapPoint(
        point.level, point.t_ads, point.P_I, point.Re, point.Pu, point.resolution, unreachable,
        on_bound(point.t_ads, point.P_I, t_box, P_box), line_flags[chosen].flagged,
    )
    return (; point = map_point, threshold, line_flags, candidates = [c.level for c in candidates], tie_set, window)
end

"""
    jump_flags(levels::AbstractMatrix{<:Union{Nothing, Integer}}) -> NamedTuple{(:flags, :pairs)}

Criterion M3 over the grid of chosen P_I levels `levels` [y index, flow index]: a node is
flagged if its level differs by more than one P_I step from a 4-neighbour's (the levels
being uniformly spaced, one step is one level); a node without a point (`nothing`) is
compared with none. Returns the flags and the flagged neighbour pairs ((i, j), (i', j')),
each once.

Ref: [mpc-official-runs plan, Sec. 3.7 M3, amendment 2026-12-19 (4-neighbours, P_I)]
"""
function jump_flags(levels::AbstractMatrix{<:Union{Nothing, Integer}})
    flags = falses(size(levels))
    pairs = Tuple{NTuple{2, Int}, NTuple{2, Int}}[]
    for i in axes(levels, 1), j in axes(levels, 2), (di, dj) in ((1, 0), (0, 1))
        checkbounds(Bool, levels, i + di, j + dj) || continue
        (levels[i, j] === nothing || levels[i + di, j + dj] === nothing) && continue
        if abs(levels[i, j] - levels[i + di, j + dj]) > 1
            flags[i, j] = flags[i + di, j + dj] = true
            push!(pairs, ((i, j), (i + di, j + dj)))
        end
    end
    return (; flags = Matrix{Bool}(flags), pairs)
end

"""
    node_label(i::Integer, j::Integer) -> String

The label of node (i, j) of the map: `y<i>_f<j>`, its indices on the sorted axes.
"""
node_label(i::Integer, j::Integer) = "y$(i)_f$(j)"

"""
    target_choices(grid::NamedTuple, target::Integer, nominal::NamedTuple, scales::NamedTuple) -> NamedTuple{(:nodes, :jumps)}

`node_choice` at every node of `grid` for `target`, by (i, j), and `jump_flags` over the
chosen levels.
"""
function target_choices(grid::NamedTuple, target::Integer, nominal::NamedTuple, scales::NamedTuple)
    nodes = Dict(
        key => node_choice(lines, target, nominal, scales, grid.t_box, grid.P_box) for (key, lines) in grid.lines
    )
    point_level = (p::Union{Nothing, MapPoint}) -> p === nothing ? nothing : p.level
    levels = [point_level(nodes[(i, j)].point) for i in eachindex(grid.y_axis), j in eachindex(grid.f_axis)]
    return (; nodes, jumps = jump_flags(levels))
end

"""
    re_shortfall(lines::AbstractVector, target::Integer, target_purity::Real, point::Union{Nothing, MapPoint}) -> NamedTuple{(:Re_shortfall, :level, :t_ads)}

How far the map's Re at a node lies below its best recorded feasible point: among the
recorded evaluations passing M1 (`m1_ok`) with purity at least `target_purity` (1), on the
node's P_I `lines` (`node_grid`) whose status for target `target` is not `stopped_M1`, the
one of highest Re, an exact tie going to the lower P_I, then the lower t_ads. Returns
`Re_shortfall` (1), its Re minus the map's `point.Re` (`node_choice`), floored at 0, and
its `level` and `t_ads` (s). Every field is `nothing` at an unreachable node, at a node
without a point (`point` `nothing`) and where no evaluation qualifies. Reported, with no
criterion.

Ref: [mpc-official-runs plan, Sec. 3.7, amendment 2026-12-22]
"""
function re_shortfall(lines::AbstractVector, target::Integer, target_purity::Real, point::Union{Nothing, MapPoint})
    empty = (; Re_shortfall = nothing, level = nothing, t_ads = nothing)
    (point === nothing || point.unreachable) && return empty
    feasible = [
        merge(e, (; level = l.level)) for l in lines if get(l.summaries[target], "status", nothing) != "stopped_M1"
            for e in l.evaluations if e.m1_ok && e.purity >= target_purity
    ]
    isempty(feasible) && return empty
    best = feasible[argmax([(e.recovery, -e.P_I, -e.t_ads) for e in feasible])]
    return (; Re_shortfall = max(best.recovery - point.Re, zero(best.recovery)), best.level, best.t_ads)
end

"""
    re_increase_feasible(line::NamedTuple, t_ads::Real) -> Real

The largest Re_b − Re_a (1) over the recorded evaluations passing M1 (`m1_ok`) of the
chosen P_I `line` (`node_grid`) with `t_ads` ≤ t_a < t_b, `t_ads` (s) the chosen point's:
an Re rise at or above the chosen t_ads, where a larger t_ads would have raised Re. 0 when
Re does not rise there or there is no pair (`line_monotonicity` at threshold 0). Reported,
with no criterion.

Ref: [mpc-official-runs plan, Sec. 3.7, amendment 2026-12-22]
"""
function re_increase_feasible(line::NamedTuple, t_ads::Real)
    above = [e for e in line.evaluations if e.m1_ok && e.t_ads >= t_ads]
    return line_monotonicity(above, 0.0).max_Re_increase
end

"""
    points_above(line::NamedTuple, t_ads::Real) -> Int

The number of recorded evaluations passing M1 (`m1_ok`) on the chosen P_I `line`
(`node_grid`) at a t_ads above `t_ads` (s), the chosen point's. Reported, with no
criterion.

Ref: [mpc-official-runs plan, Sec. 3.7, amendment 2026-12-22]
"""
points_above(line::NamedTuple, t_ads::Real) = count(e -> e.m1_ok && e.t_ads > t_ads, line.evaluations)

"""
    level_limit(lines::AbstractVector, target::Integer, point::Union{Nothing, MapPoint}) -> LevelLimit

What bounds the chosen P_I level of a node from above for target `target` (`LevelLimits`),
from its P_I `lines` (`node_grid`) and chosen `point` (`node_choice`): `no_point` without a
point, `unreachable` at an unreachable node, `top_level` at the highest level of `lines`,
otherwise by the next level up's status for the target: `box_ceiling` if
`infeasible_in_bounds`, `above_stopped_M1` if `stopped_M1`, `interior` if `found` or
`lower_end_feasible`. `unreachable` takes precedence over `top_level`: the level of an
unreachable node is that of its highest-Pu point, whichever it is. Reported, with no
criterion. `ArgumentError`, naming the target, when a level
between the chosen one and the highest of `lines` is missing from them (`node_grid`
gives every node every level), or the next level up's status is none of these.

Ref: [mpc-official-runs plan, Sec. 3.7, amendment 2026-12-23]
"""
function level_limit(lines::AbstractVector, target::Integer, point::Union{Nothing, MapPoint})
    point === nothing && return LevelLimits.no_point
    point.unreachable && return LevelLimits.unreachable
    levels = [l.level for l in lines]
    point.level == maximum(levels) && return LevelLimits.top_level
    missing_levels = setdiff((point.level + 1):maximum(levels), levels)
    isempty(missing_levels) || throw(
        ArgumentError("target $target: the node's P_I lines are at levels $levels, with no P_I level $(join(missing_levels, ", ")) above the chosen level $(point.level)"),
    )
    above = findfirst(==(point.level + 1), levels)
    status = get(lines[above].summaries[target], "status", nothing)
    status == "infeasible_in_bounds" && return LevelLimits.box_ceiling
    status == "stopped_M1" && return LevelLimits.above_stopped_M1
    status in CANDIDATE_STATUSES && return LevelLimits.interior
    throw(ArgumentError("target $target: P_I level $(point.level + 1) has status $(repr(status)), not one of $LINE_STATUSES"))
end

"""
    node_diagnostics(lines::AbstractVector, target::Integer, target_purity::Real, point::Union{Nothing, MapPoint}) -> NamedTuple

The diagnostics of one node for target `target` (purity target `target_purity`, 1) from its
P_I `lines` (`node_grid`) and chosen `point` (`node_choice`): `Re_shortfall` with
`best_level` and `best_t_ads` (s) (`re_shortfall`); `Re_increase_feasible` on the chosen
line (`re_increase_feasible`), `nothing` where `Re_shortfall` is; `points_above`; and
`level_limit` (`level_limit`), never empty. Every numeric field is `nothing` at a node
without a point.
"""
function node_diagnostics(lines::AbstractVector, target::Integer, target_purity::Real, point::Union{Nothing, MapPoint})
    limit = level_limit(lines, target, point)
    if point === nothing
        return (;
            Re_shortfall = nothing, best_level = nothing, best_t_ads = nothing, Re_increase_feasible = nothing,
            points_above = nothing, level_limit = limit,
        )
    end
    shortfall = re_shortfall(lines, target, target_purity, point)
    line = lines[findfirst(l -> l.level == point.level, lines)]
    return (;
        shortfall.Re_shortfall, best_level = shortfall.level, best_t_ads = shortfall.t_ads,
        Re_increase_feasible = shortfall.Re_shortfall === nothing ? nothing : re_increase_feasible(line, point.t_ads),
        points_above = points_above(line, point.t_ads), level_limit = limit,
    )
end

"""
    continuity_cost(lines::AbstractVector, target::Integer, Re::Real, neighbour_level::Integer) -> Union{Nothing, Real}

The Re (1) a node of an M3 pair would give up to come within one P_I level of its
neighbour: the node's map `Re` minus the best Re among its candidates (`line_candidate` of
its P_I `lines` for target `target`) whose level is within one of `neighbour_level`, the
neighbour's chosen level; `nothing` when it has no such candidate. Reported, with no
criterion.

Ref: [mpc-official-runs plan, Sec. 3.7 M3, amendment 2026-12-22]
"""
function continuity_cost(lines::AbstractVector, target::Integer, Re::Real, neighbour_level::Integer)
    near = [c for c in (line_candidate(l, target) for l in lines) if c !== nothing && abs(c.level - neighbour_level) <= 1]
    isempty(near) && return nothing
    return Re - maximum(c.Re for c in near)
end

"""
    jump_rows(grid::NamedTuple, choices::AbstractDict) -> Vector{Vector{Any}}

The rows of jumps.csv: per target (none for a pending one) and M3 flagged pair
(`jump_flags`), one row for each of its two nodes: target, node, neighbour, the node's and
the neighbour's chosen P_I levels and the node's `continuity_cost` (1), empty where it has
none. `choices`: target index => `target_choices`.

Ref: [mpc-official-runs plan, Sec. 3.7 M3, amendment 2026-12-22]
"""
function jump_rows(grid::NamedTuple, choices::AbstractDict)
    rows = Vector{Any}[]
    for target in 1:2
        (target == 2 && grid.pending) && continue
        nodes = choices[target].nodes
        for (a, b) in choices[target].jumps.pairs, (k, neighbour) in ((a, b), (b, a))
            level, neighbour_level = nodes[k].point.level, nodes[neighbour].point.level
            cost = continuity_cost(grid.lines[k], target, nodes[k].point.Re, neighbour_level)
            push!(rows, Any["t$target", node_label(k...), node_label(neighbour...), level, neighbour_level, cost])
        end
    end
    return rows
end

"""
    diagnostic_rows(grid::NamedTuple, choices::AbstractDict) -> Vector{Vector{Any}}

The rows of diagnostics.csv in (y_feed, flow_factor) order, per node the targets in
order: node, y_feed, flow_factor, target, its purity target (1), the map's chosen P_I
level, t_ads (s) and Re, then `node_diagnostics`: Re_shortfall (1) with the best point's
P_I level and t_ads (s), Re_increase_feasible (1), points_above and level_limit; empty
where a field does not apply, which for a target that is not pending is never
level_limit. A pending target has its purity target "pending" and
nothing else. `choices`: target index => `target_choices`.

Ref: [mpc-official-runs plan, Sec. 3.7, amendments 2026-12-22, 2026-12-23]
"""
function diagnostic_rows(grid::NamedTuple, choices::AbstractDict)
    rows = Vector{Any}[]
    for i in eachindex(grid.y_axis), j in eachindex(grid.f_axis), target in 1:2
        head = Any[node_label(i, j), grid.y_axis[i], grid.f_axis[j], "t$target"]
        if target == 2 && grid.pending
            push!(rows, [head; Any["pending"]; fill(nothing, length(DIAGNOSTICS_HEADER) - length(head) - 1)])
            continue
        end
        p = choices[target].nodes[(i, j)].point
        d = node_diagnostics(grid.lines[(i, j)], target, grid.targets[target], p)
        point_fields = p === nothing ? Any[nothing, nothing, nothing] : Any[p.level, p.t_ads, p.Re]
        push!(
            rows, [
                head; Any[grid.targets[target]]; point_fields;
                Any[d.Re_shortfall, d.best_level, d.best_t_ads, d.Re_increase_feasible, d.points_above, d.level_limit]
            ],
        )
    end
    return rows
end

"""
    diagnostic_criteria_rows(grid::NamedTuple, choices::AbstractDict) -> Vector{Vector{Any}}

The rows criteria.csv adds after M1-M6, per target, both with status "reported" and no
limit (`node_diagnostics`): `level_limit`, value the number of nodes at `box_ceiling`, the
detail naming them and giving the number of nodes at each value of `LevelLimit`; `Re_shortfall`, value the largest Re_shortfall (1, empty where no node
has one), the detail naming the nodes that reach it with their best point's P_I level and
t_ads (s) when it is above 0. A pending target's rows are "not evaluated".

Ref: [mpc-official-runs plan, Sec. 3.7, amendments 2026-12-22, 2026-12-23]
"""
function diagnostic_criteria_rows(grid::NamedTuple, choices::AbstractDict)
    rows = Vector{Any}[]
    keys_ = [(i, j) for i in eachindex(grid.y_axis) for j in eachindex(grid.f_axis)]
    names = (ks::AbstractVector) -> isempty(ks) ? "none" : join([node_label(k...) for k in ks], " ")
    for target in 1:2
        t = "t$target"
        if target == 2 && grid.pending
            for m in ("level_limit", "Re_shortfall")
                push!(rows, Any[m, t, "not evaluated", nothing, nothing, "the second target was pending"])
            end
            continue
        end
        nodes = choices[target].nodes
        d = Dict(k => node_diagnostics(grid.lines[k], target, grid.targets[target], nodes[k].point) for k in keys_)
        ceiling = [k for k in keys_ if d[k].level_limit == LevelLimits.box_ceiling]
        per_value = join(["$v $(count(k -> d[k].level_limit == v, keys_))" for v in instances(LevelLimit)], "; ")
        push!(
            rows, Any[
                "level_limit", t, "reported", length(ceiling), nothing,
                "box_ceiling (next P_I level up infeasible_in_bounds) at: $(names(ceiling)); nodes per value: $per_value",
            ],
        )
        with_shortfall = [k for k in keys_ if d[k].Re_shortfall !== nothing]
        largest = isempty(with_shortfall) ? nothing : maximum(d[k].Re_shortfall for k in with_shortfall)
        detail = if largest === nothing
            "no node with a reachable point"
        elseif largest > 0
            "largest at: " * join(
                [
                    "$(node_label(k...)) (best recorded feasible point at P_I level $(d[k].best_level) t_ads $(d[k].best_t_ads) s)"
                        for k in with_shortfall if d[k].Re_shortfall == largest
                ], " ",
            )
        else
            "no node has a recorded feasible point above its map Re"
        end
        push!(rows, Any["Re_shortfall", t, "reported", largest, nothing, detail])
    end
    return rows
end

"""
    map_rows(grid::NamedTuple, choices::AbstractDict) -> Vector{Vector{Any}}

The rows of map.csv (plan Sec. 10) in (y_feed, flow_factor) order: node, y_feed,
flow_factor, per target its target, t_ads (s), P_I (Pa), Re, Pu, Re resolution and the
flags unreachable, on_bound, jump, non_monotone, every t2 field empty (`nothing`) when the
second target is pending, then t2_pending; at a node without a point (`node_choice`
`point` `nothing`), every field of the target but its Pu_target is empty, which
`read_uss_map` refuses. `choices`: target index => `target_choices`.
"""
function map_rows(grid::NamedTuple, choices::AbstractDict)
    rows = Vector{Any}[]
    for i in eachindex(grid.y_axis), j in eachindex(grid.f_axis)
        row = Any[node_label(i, j), grid.y_axis[i], grid.f_axis[j]]
        for target in 1:2
            if target == 2 && grid.pending
                append!(row, fill(nothing, length(CO2CaptureAdsorptionModels.USS_MAP_TARGET_COLUMNS)))
                continue
            end
            p = choices[target].nodes[(i, j)].point
            if p === nothing
                append!(row, Any[grid.targets[target]], fill(nothing, length(CO2CaptureAdsorptionModels.USS_MAP_TARGET_COLUMNS) - 1))
                continue
            end
            append!(
                row, Any[
                    grid.targets[target], p.t_ads, p.P_I, p.Re, p.Pu, p.Re_resolution, p.unreachable, p.on_bound,
                    choices[target].jumps.flags[i, j], p.non_monotone,
                ],
            )
        end
        push!(row, grid.pending)
        push!(rows, row)
    end
    return rows
end

"""
    map_csv_text(report_run::AbstractString, batch::NamedTuple, rows::AbstractVector) -> String

map.csv (plan Sec. 10): comment lines naming the report run, the C2a array check and its
batch and commit, the units, and the departures from Sec. 10 still to be agreed with the
MPC session (an empty `Re_resolution_<t>` where the chosen point has no resolution; the
empty entry of a node without a point), then the Sec. 10 header and `rows` (`map_rows`).
"""
function map_csv_text(report_run::AbstractString, batch::NamedTuple, rows::AbstractVector)
    comments = [
        "# report_run = $report_run",
        "# c2a_check = $(batch.id)",
        "# c2a_batch = $(get(batch.record, "batch", "")) (commit $(get(batch.record, "commit", "")))",
        "# Item 7a u_ss(d) map (docs/plans/mpc-official-runs.md Secs. 3.7 and 10); units: y_feed, flow_factor, Pu, Re 1; t_ads s; P_I Pa",
        "# Departure from Sec. 10, to be agreed with the MPC session: Re_resolution_<t> is empty where the chosen point has none (lower_end_feasible or unreachable)",
        "# A node with no evaluation passing M1 (criteria.csv M1) has every <t> field but Pu_target_<t> empty; read_uss_map refuses such a map",
    ]
    return join(comments .* "\n") * csv_text(CO2CaptureAdsorptionModels.USS_MAP_HEADER, rows)
end

"""
    cell_rows(grid::NamedTuple, choices::AbstractDict) -> Vector{Vector{Any}}

The rows of cells.csv: per node, line and target, the line's status, M1, number of
recorded evaluations, its point (t_ads in s, purity, recovery, E_T in J kg⁻¹,
productivity in mol m⁻³ s⁻¹ and basis, recovery_step), its M6 magnitudes (over its
evaluations passing M1, `node_choice`), the node's M6
threshold and the line's flag, and whether it was a candidate and the chosen line; empty
where a field does not apply (a pending target has its status only).
"""
function cell_rows(grid::NamedTuple, choices::AbstractDict)
    rows = Vector{Any}[]
    field = (s::AbstractDict, key::AbstractString) -> get(s, key, nothing)
    for i in eachindex(grid.y_axis), j in eachindex(grid.f_axis), (n, line) in enumerate(grid.lines[(i, j)]), target in 1:2
        s = line.summaries[target]
        head = Any[node_label(i, j), grid.y_axis[i], grid.f_axis[j], line.level, line.P_I, line.run_id, target]
        if target == 2 && grid.pending
            push!(rows, [head; Any["pending", "pending"]; fill(nothing, length(CELLS_HEADER) - length(head) - 2)])
            continue
        end
        c = choices[target].nodes[(i, j)]
        flags = c.line_flags[n]
        push!(
            rows, [
                head;
                Any[
                    s["target_purity"], s["status"], field(s, "m1"), length(line.evaluations), field(s, "t_ads_s"),
                    field(s, "purity"), field(s, "recovery"), field(s, "E_T_J_per_kg"), field(s, "productivity_mol_m3_s"),
                    field(s, "productivity_basis"), field(s, "recovery_step"), flags.max_Pu_decrease, flags.max_Re_increase,
                    c.threshold, flags.flagged, line.level in c.candidates, c.point !== nothing && line.level == c.point.level,
                ]
            ],
        )
    end
    return rows
end

"""
    criteria_rows(grid::NamedTuple, choices::AbstractDict, nominal::NamedTuple) -> Vector{Vector{Any}}

criteria.csv, per target and criterion of plan Sec. 3.7 (status "pass", "fail",
"flagged" for flags that need the review Sec. 3.7 asks for, "reported", or "not
evaluated" when its inputs are absent, never "pass"):
- M1: "pass" if every evaluation has m1_ok, converged and a fallback other than "cap", no
  line is `stopped_M1` and every node has a point; value the number of failing
  evaluations, detail the stopped, unreachable ("Pu target unreachable in the box") and
  no-point nodes.
- M2: "reported"; value the nodes where the tie set had more than one point; detail the
  nodes whose chosen point has no resolution.
- M3: value the flagged nodes, limit one P_I step (Pa), detail the neighbour pairs.
- M4: "not evaluated" until NOMAD's steady-state optimum exists; detail the design node.
- M5: "reported"; value the share of the nodes with a point that are on a box bound.
- M6: value the nodes whose chosen line is flagged; detail those and the count of
  flagged lines.
A pending target's rows are all "not evaluated". After the M1-M6 rows of both targets,
the diagnostics' rows (`diagnostic_criteria_rows`).

Ref: [mpc-official-runs plan, Sec. 3.7 criteria M1-M6, amendment 2026-12-19; amendments 2026-12-22, 2026-12-23]
"""
function criteria_rows(grid::NamedTuple, choices::AbstractDict, nominal::NamedTuple)
    rows = Vector{Any}[]
    keys_ = [(i, j) for i in eachindex(grid.y_axis) for j in eachindex(grid.f_axis)]
    names = (ks::AbstractVector) -> isempty(ks) ? "none" : join([node_label(k...) for k in ks], " ")
    for target in 1:2
        t = "t$target"
        if target == 2 && grid.pending
            for m in ("M1", "M2", "M3", "M4", "M5", "M6")
                push!(rows, Any[m, t, "not evaluated", nothing, nothing, "the second target was pending"])
            end
            continue
        end
        nodes = choices[target].nodes
        status_at = (k::NTuple{2, Int}) -> [get(l.summaries[target], "status", nothing) for l in grid.lines[k]]
        failing = sum(
            count(e -> !(e.m1_ok && e.converged && e.fallback != "cap"), l.evaluations) for k in keys_ for l in grid.lines[k]
        )
        stopped = [k for k in keys_ if "stopped_M1" in status_at(k)]
        with_point = [k for k in keys_ if nodes[k].point !== nothing]
        unreachable = [k for k in with_point if nodes[k].point.unreachable]
        no_point = [k for k in keys_ if nodes[k].point === nothing]
        push!(
            rows, Any[
                "M1", t, (failing == 0 && isempty(stopped) && isempty(no_point)) ? "pass" : "fail", failing, 0,
                "stopped_M1 lines at: $(names(stopped)); Pu target unreachable in the box at: $(names(unreachable)); " *
                    "no point (no recorded evaluation passing M1 outside stopped_M1 lines) at: $(names(no_point))",
            ],
        )
        ties = [k for k in keys_ if nodes[k].tie_set > 1]
        no_resolution = [k for k in with_point if nodes[k].point.Re_resolution === nothing]
        push!(
            rows, Any[
                "M2", t, "reported", length(ties), nothing,
                "tie rule acted at: $(names(ties)); chosen point without a resolution (window 0) at: $(names(no_resolution))",
            ],
        )
        jumps = choices[target].jumps
        flagged = [k for k in keys_ if jumps.flags[k...]]
        push!(
            rows, Any[
                "M3", t, isempty(flagged) ? "pass" : "flagged", length(flagged), grid.dP_I,
                "4-neighbour pairs more than one P_I level apart: " *
                    (isempty(jumps.pairs) ? "none" : join(["$(node_label(a...))-$(node_label(b...))" for (a, b) in jumps.pairs], " ")),
            ],
        )
        design = design_node(grid, nominal)
        detail = if design === nothing
            "NOMAD's steady-state optimum (W30) is not available; the design feed (y_feed $(nominal.y_design) v_feed $(nominal.v_design) m s-1) is not a node"
        elseif nodes[design].point === nothing
            "NOMAD's steady-state optimum (W30) is not available; design node $(node_label(design...)) has no point"
        else
            c = nodes[design].point
            "NOMAD's steady-state optimum (W30) is not available; design node $(node_label(design...)): t_ads $(c.t_ads) s P_I $(c.P_I) Pa"
        end
        push!(rows, Any["M4", t, "not evaluated", nothing, nothing, detail])
        bound = [k for k in with_point if nodes[k].point.on_bound]
        push!(
            rows, Any[
                "M5", t, "reported", isempty(with_point) ? nothing : length(bound) / length(with_point), nothing,
                "on a box bound: $(names(bound)); of $(length(with_point)) nodes with a point",
            ],
        )
        monotone_flags = [k for k in with_point if nodes[k].point.non_monotone]
        lines_flagged = sum(count(f -> f.flagged, nodes[k].line_flags) for k in keys_)
        push!(
            rows, Any[
                "M6", t, isempty(monotone_flags) ? "pass" : "flagged", length(monotone_flags), nothing,
                "chosen line flagged at: $(names(monotone_flags)); flagged lines (threshold the node's chosen-point Re resolution): $lines_flagged of $(sum(length(grid.lines[k]) for k in keys_))",
            ],
        )
    end
    return append!(rows, diagnostic_criteria_rows(grid, choices))
end

"""
    pair_steady(run::NamedTuple) -> Dict{String, Float64}

The steady row of a pair run (`batch_run`), experiments/common/report_inputs.jl
`steady_row`, after checking that its css.csv steady row converged and that its fallback
did not reach its cap (M1's rule for one Newton route).
"""
function pair_steady(run::NamedTuple)
    steady = [r for r in read_table(joinpath(run.directory, "css.csv"); complete = true) if r["phase"] == "steady"]
    length(steady) == 1 || throw(ArgumentError("run $(run.run_id): css.csv has $(length(steady)) steady rows, not 1"))
    (only(steady)["converged"] == "true" && only(steady)["fallback"] != "cap") ||
        throw(ArgumentError("run $(run.run_id): its Newton route did not converge or its fallback reached its cap"))
    return steady_row(run.directory).row
end

"""
    pair_rows(override::NamedTuple, departures::NamedTuple) -> Vector{Vector{Any}}

pair.csv: the N = 30 diagnostic pair of Sec. 2.2 (`override`, `departures`, `batch_run`
results), per quantity of `PAIR_QUANTITIES` its unit, the difference override −
departures of the steady values (`pair_steady`), both run IDs and, for productivity, its
basis (`PRODUCTIVITY_BASIS`, Sec. 2.1): differences only, no criterion (amendment
2026-12-19). Refuses a steady value that is not finite.

Ref: [mpc-official-runs plan, Sec. 2.2 (diagnostic pair), amendment 2026-12-19]
"""
function pair_rows(override::NamedTuple, departures::NamedTuple)
    o, d = pair_steady(override), pair_steady(departures)
    for (run, values) in ((override, o), (departures, d)), (q, _) in PAIR_QUANTITIES
        isfinite(values[q]) || throw(ArgumentError("run $(run.run_id): steady $q = $(values[q]) is not finite"))
    end
    return [
        Any[q, unit, o[q] - d[q], override.run_id, departures.run_id, q == "productivity_mol_m3_s" ? PRODUCTIVITY_BASIS : ""]
            for (q, unit) in PAIR_QUANTITIES
    ]
end

"""
    check_pair_configs(override::NamedTuple, departures::NamedTuple, grid::NamedTuple, nominal::NamedTuple) -> Nothing

Check the config.toml of the N = 30 diagnostic pair's runs (`batch_run` results) against
Sec. 2.2 and the amendment of Sec. 3.7: at the lowest 7a flow factor f_low (the first of
`grid.f_axis`, `node_grid`) and the design y_feed (`nominal.y_design`, `nominal_decision`),
with the nominal t_ads (`[departures] operating.t_ads` = `nominal.t_ads_factor`), the
override with `[feed_node]` y_feed = y_design, flow_factor = f_low and no other departure,
the departures run without `[feed_node]` and with `operating.v_feed` = f_low
(`apply_departures`); both with the cells' `[case]` and `[numerics]`, and otherwise equal
(`PAIR_DIFFERING`), so that the pair differs only in how D_L is set. Exact equality: the
values are the generator's, read back through TOML. Refuses, naming the run, a missing
config.toml and any other config.

Ref: [mpc-official-runs plan, Sec. 2.2 (diagnostic pair), Sec. 3.7 amendment 2026-12-19]
"""
function check_pair_configs(override::NamedTuple, departures::NamedTuple, grid::NamedTuple, nominal::NamedTuple)
    configs = map((override, departures)) do run
        path = joinpath(run.directory, "config.toml")
        isfile(path) || throw(ArgumentError("run $(run.run_id): no config.toml"))
        TOML.parsefile(path)
    end
    f_low, factor = first(grid.f_axis), nominal.t_ads_factor
    o, d = configs
    get(o, "feed_node", nothing) == Dict("y_feed" => nominal.y_design, "flow_factor" => f_low) || throw(
        ArgumentError(
            "run $(override.run_id): [feed_node] = $(repr(get(o, "feed_node", nothing))); the pair's override needs y_feed = $(nominal.y_design) (design) and the lowest 7a flow factor $f_low",
        ),
    )
    get(o, "departures", nothing) == Dict("operating" => Dict("t_ads" => factor)) || throw(
        ArgumentError("run $(override.run_id): [departures] = $(repr(get(o, "departures", nothing))); the override needs operating.t_ads = $factor only"),
    )
    haskey(d, "feed_node") &&
        throw(ArgumentError("run $(departures.run_id) has a [feed_node]; the pair's departures run feeds the design feed with operating.v_feed"))
    get(d, "departures", nothing) == Dict("operating" => Dict("t_ads" => factor, "v_feed" => f_low)) || throw(
        ArgumentError(
            "run $(departures.run_id): [departures] = $(repr(get(d, "departures", nothing))); the departures run needs operating.t_ads = $factor and operating.v_feed = $f_low (the lowest 7a flow factor)",
        ),
    )
    for (run, config) in zip((override, departures), configs), (name, expected) in (("case", grid.case), ("numerics", grid.numerics))
        get(config, name, nothing) == expected || throw(ArgumentError("run $(run.run_id): [$name] differs from the cells'"))
    end
    for key in sort!(collect(setdiff(union(keys(o), keys(d)), PAIR_DIFFERING)))
        get(o, key, nothing) == get(d, key, nothing) || throw(
            ArgumentError("the pair's runs $(override.run_id) and $(departures.run_id) differ in $key, beyond $(join(PAIR_DIFFERING, " and "))"),
        )
    end
    return nothing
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
    nominal_file = tracked_file(repository, settings.nominal_point)
    design_file = tracked_file(repository, settings.closed_loop_design)
    members = c2a_members(inputs_root, settings.c2a_check, settings.pair)
    cells = [(; c..., data = read_cell(c.run.directory)) for c in members.cells]
    grid = node_grid(cells)
    nominal = nominal_decision(TOML.parsefile(nominal_file), grid.case)
    scales = harness_scales(TOML.parsefile(design_file))
    choices = Dict(target => target_choices(grid, target, nominal, scales) for target in (grid.pending ? (1,) : (1, 2)))
    check_pair_configs(members.override, members.departures, grid, nominal)
    pair = pair_rows(members.override, members.departures)
    cells_text = csv_text(CELLS_HEADER, cell_rows(grid, choices))
    criteria_text = csv_text(CRITERIA_HEADER, criteria_rows(grid, choices, nominal))
    diagnostics_text = csv_text(DIAGNOSTICS_HEADER, diagnostic_rows(grid, choices))
    jumps_text = csv_text(JUMPS_HEADER, jump_rows(grid, choices))
    pair_text = csv_text(PAIR_HEADER, pair)
    entries = Dict{String, Any}(
        "c2a_check" => members.batch.id, "c2a_batch" => get(members.batch.record, "batch", ""),
        "c2a_commit" => get(members.batch.record, "commit", ""), "cells" => length(cells),
        "nominal_run" => nominal.run_id, "P_L_Pa" => nominal.P_L, "t_ads_factor" => nominal.t_ads_factor,
        "t_ads_nominal_s" => nominal.t_ads, "P_I_nominal_Pa" => nominal.P_I, "t_ads_scale_s" => scales.t_ads,
        "P_I_scale_Pa" => scales.P_I, "dP_I_Pa" => grid.dP_I, "t_box_s" => collect(grid.t_box),
        "dt_resolution_s" => grid.dt_resolution, "P_box_Pa" => collect(grid.P_box), "y_feed_axis" => grid.y_axis,
        "flow_factor_axis" => grid.f_axis, "P_I_levels_Pa" => grid.P_levels, "target_purity_t1" => grid.targets[1],
        "target_purity_t2" => grid.pending ? "pending" : grid.targets[2],
        "pair_override_run" => members.override.run_id, "pair_departures_run" => members.departures.run_id,
    )
    inputs = inputs_text(repository, [settings.nominal_point, settings.closed_loop_design]; entries)
    apply_execution(config)

    run = start_run("iso_purity_report", config_path; root, repository)
    write_output(run, "map.csv", map_csv_text(basename(run.directory), members.batch, map_rows(grid, choices)))
    write_output(run, "cells.csv", cells_text)
    write_output(run, "criteria.csv", criteria_text)
    write_output(run, "diagnostics.csv", diagnostics_text)
    write_output(run, "jumps.csv", jumps_text)
    write_output(run, "pair.csv", pair_text)
    write_output(run, "inputs.toml", inputs)
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/iso_purity_report.jl <config.toml>")
    main(only(ARGS))
end
