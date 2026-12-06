# Raw report of experiment X1, the numerical error budget of the Mocca model
# (docs/plans/haghpanah2013-reproduction-x1-error-budget.md, W8a): over the finished run
# directories the config names by run ID (breakthrough.jl, cycle.jl and css_cycle.jl
# runs in the results root), every observable of the observable map at every run where
# it applies, the differences between successive levels of each refinement sequence and
# from its finest level (labelled "not an error estimate"), Pe/(2N) and Pe_h/(2N), the step measures
# and restart times of each level, the cuts and frozen steps, the D001 offsets, Newton
# against plain cycling, the raw parts of the noise floor, each tolerance of a tolerance
# set against the tightest (question 5 (c)), and the plant check of question 11. It
# needs no method spec: no order, limit or error estimate is computed
# (that is W8b). The reference file and the observable map are only read; nothing is
# simulated, though the processes are built to read their schedules.
#
#     julia --project experiments/x1_report.jl experiments/configs/x1_report.toml
# Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))
using SHA: sha256

"""
    OBSERVABLES_HEADER -> Vector{String}

Columns of `observables.csv`: per run and observable of the map, the run's script,
operating point (`base` or `table6_<P_L in hundredths of a bar>`, with `+departures`
when the run has any), N, `max_dt` and `first_dt` (s), nonlinear tolerance (1), the cycle
read (empty for a breakthrough), the value in the unit of its reference entry (of the
entries its levels come from, for an H7 front width), the local slope of the interpolated
curve at a point entry (decision M12: per unit τ for a value at τ, per unit Z for a
profile point; empty for every other row), the numbers of crossings read (for a τ at a
level or a front width), the productivity basis, and a note.
"""
const OBSERVABLES_HEADER = [
    "run", "script", "point", "ncells", "max_dt_s", "first_dt_s", "nonlinear_tolerance", "cycle", "id", "value", "unit",
    "slope", "crossings", "basis", "note",
]

"""
    DIFFERENCES_HEADER -> Vector{String}

Columns of `differences.csv`: per sequence (or corner), level and observable, the value,
its difference from the level before and from the finest level of the sequence (or the
corner's finest run), that difference relative to the finest value, the label "not an
error estimate", and a note. A corner's `variable` is its label and its `level` is
`corner`.
"""
const DIFFERENCES_HEADER = [
    "sequence", "variable", "level", "run", "id", "value", "difference_from_previous", "difference_from_finest",
    "relative_difference_from_finest", "label", "note",
]

"""
    PECLET_HEADER -> Vector{String}

Columns of `peclet.csv`: per run, Pe = v_0 L/D_L (Eq. (42)) and Pe/(2N), the numerical
over the physical dispersion of upwinding (plan Sec. 2.6); and Pe_h (SI Table 1, Eq. (54))
and Pe_h/(2N) at the inlet-face state P̄, T̄ of the config's `[peclet]` (decision M9: the
reference state P̄ = T̄ = 1), with its label in the note.
"""
const PECLET_HEADER = ["run", "point", "ncells", "Pe", "Pe_over_2N", "Pe_h", "Pe_h_over_2N", "Pbar", "Tbar", "note"]

"""
    STEPS_HEADER -> Vector{String}

Columns of `steps.csv`: per level of a sequence (or corner), the report steps of its
schedule (one cycle, or the whole breakthrough), their count-mean length and the
time-weighted length h = Σ Δt²/Σ Δt (s), the ratios of both to the level before
(before over this), and the restart times (s).
"""
const STEPS_HEADER = [
    "sequence", "run", "ncells", "max_dt_s", "first_dt_s", "report_steps", "count_mean_step_s", "time_weighted_step_s",
    "ratio_count_mean", "ratio_time_weighted", "restart_times_s",
]

"""
    CUTS_HEADER -> Vector{String}

Columns of `cuts.csv`: per run and row of its `timing.csv` (cycle or chunk), the
ministeps against the report steps, which cycle the report reads there (`steady`), and
on a Newton run's cycle 0 whether its steps were frozen.
"""
const CUTS_HEADER = ["run", "index", "ministeps", "report_steps", "extra_ministeps", "steady", "frozen"]

"""
    D001_HEADER -> Vector{String}

Columns of `d001.csv`: per Newton-plain pair and observable read at the D001 cycle, the
plain run's D001 cycle, the values at it, at the last cycle and on the Newton route, the
signed offsets between them, the entry's atol and atol/3 (decision 1), whether the D001
offset from the Newton value alone exceeds atol/3 (plan Sec. 2.7, Sec. 5 step 4), and a
note. Offsets from a Newton value that is not a steady state are left empty.
"""
const D001_HEADER = [
    "pair", "newton", "plain", "ncells", "max_dt_s", "id", "d001_cycle", "value_d001", "value_last", "value_newton",
    "offset_d001_newton", "offset_d001_last", "offset_last_newton", "atol", "atol_over_3",
    "offset_d001_newton_exceeds_atol_over_3", "note",
]

"""
    NEWTON_VS_PLAIN_HEADER -> Vector{String}

Columns of `newton_vs_plain.csv`: per pair and cycle observable, the Newton value, the
plain run's at its last and its D001 cycle, Newton minus each, the ministeps of the
Newton cycle read against the scheduled report steps, the ministeps of the plain run's
last cycle, whether Newton's steps were frozen, and a note. The differences from a
Newton value that is not a steady state are left empty.
"""
const NEWTON_VS_PLAIN_HEADER = [
    "pair", "id", "value_newton", "value_plain_last", "value_plain_d001", "difference_last", "difference_d001",
    "ministeps_newton", "report_steps", "ministeps_plain_last", "frozen", "note",
]

"""
    NOISE_FLOOR_HEADER -> Vector{String}

Columns of `noise_floor.csv`, the raw parts of the noise floor (plan Sec. 2.7): part
`solver` (i), a run against the next tighter tolerance of its set, discarded where the
step patterns differ or cannot be matched (`step_patterns`); `route` (ii), Newton
against the plain run's last cycle; `css` (iii), the cycle change of each confirmation
cycle and of the last plain cycles, with its ratio to the change before. No ρ is
estimated (method-spec item 7).
"""
const NOISE_FLOOR_HEADER = [
    "part", "name", "run", "compared_run", "id", "value", "compared_value", "difference", "cycle", "cycle_change",
    "change_ratio", "note",
]

"""
    PLANT_HEADER -> Vector{String}

Columns of `plant.csv` (question 11): per plant run and entry, its value against the
finest run's, the difference, the entry's atol, atol/3 and |difference|/atol; for a
`checked` entry whether |difference| is at most atol/3, the threshold of the interim rule
(c) (decision M10, decision 1's rule); the margin of rule (b), `not set` until the MPC
study sets it, with |difference|/margin; and a note. No difference is taken from a Newton
value that is not a steady state.
"""
const PLANT_HEADER = [
    "run", "ncells", "max_dt_s", "id", "role", "value", "finest_value", "difference", "atol", "atol_over_3",
    "ratio_to_atol", "within_atol_over_3", "margin", "ratio_to_margin", "note",
]

"""
    TOLERANCE_CHOICE_HEADER -> Vector{String}

Columns of `tolerance_choice.csv`, the inputs of the choice of T* (question 5 (c); plan
Sec. 2.7; D004): per tolerance set, run other than the tightest and reference entry, the
run's nonlinear tolerance against the tightest run's, both values, their difference, the
entry's atol and atol/30, whether |difference| < atol/30, whether the step patterns are
`same`, `differ` or `not verified` (`step_patterns`), and on the Newton route whether
Mocca's solve converged, whether it stalled, that is did not converge (decision M13), the
cycle change of its steady cycle (1) and the `[css]` tol it was held to; and a note. A
comparison whose step patterns are not the same, or with a value that is missing or not a
steady state, has no difference and no verdict. Rows of the map without a reference entry
(the H7 front widths) have no atol and are not written.
"""
const TOLERANCE_CHOICE_HEADER = [
    "set", "run", "nonlinear_tolerance", "compared_run", "compared_tolerance", "id", "value", "compared_value",
    "difference", "atol", "atol_over_30", "within_atol_over_30", "step_patterns", "newton_converged",
    "newton_stalled", "newton_last_change", "css_tol", "note",
]

const NOT_AN_ERROR_ESTIMATE = "not an error estimate"
const PE_H_NOTE = "Pe_h varies in time with the inlet-face state (U1 (b)); written at one state per level (decision M9)"
const LOWER_BOUND_NOTE = "lower bound: the change from one cycle to the next, not the distance to the cyclic steady state (decision M14; plan default 19)"
const FALLBACK_NOTE = "frozen steps: read at the last fallback cycle (question 14 (b))"
const CAP_NOTE = "frozen steps and the fallback reached its cap: excluded from the sequences (question 14 (a))"
const NOT_CONVERGED_NOTE = "Newton not converged below tol (css.csv steady row): not a steady state (D010); excluded from the sequences and comparisons"
const DISCARDED_NOTE = "discarded: step patterns differ"
const UNVERIFIED_NOTE = "discarded: step patterns not verified (a cycle read was cut, and the step times of a cycle are not recorded)"

# The entries of an x1_report config; any other is refused.
const REPORT_ENTRIES = (
    "seed", "execution", "inputs", "sequences", "fixed_n", "corners", "newton_plain", "tolerance_sets", "noise_floor",
    "peclet", "plant",
)
const INPUTS_ENTRIES = ("observable_map", "reference_file")
const SEQUENCE_ENTRIES = ("name", "variable", "runs")
const FIXED_N_ENTRIES = ("name", "runs")
const CORNER_ENTRIES = ("name", "label", "run", "finest")
const PAIR_ENTRIES = ("name", "newton", "plain")
const TOLERANCE_SET_ENTRIES = ("name", "runs")
const NOISE_FLOOR_ENTRIES = ("last_cycles",)
const PECLET_ENTRIES = ("Pbar", "Tbar", "label")
const FRONT_WIDTH_ENTRIES = ("id", "source", "kind", "column", "levels", "entries", "class", "point", "ncells")
const PLANT_ENTRIES = ("entries", "reported", "runs", "finest", "margin")

"""
    text_entry(table::AbstractDict, name::AbstractString, table_name::AbstractString) -> String

The entry `name` of a config `table`, a non-empty string, or an `ArgumentError` naming
`table_name` and the entry.
"""
function text_entry(table::AbstractDict, name::AbstractString, table_name::AbstractString)
    value = get(table, name, nothing)
    (value isa AbstractString && !isempty(value)) ||
        throw(ArgumentError("[$table_name] $name must be a non-empty string, got $(repr(value))"))
    return String(value)
end

"""
    run_id(value::Any, what::AbstractString; placeholder::Bool) -> String

A run ID, the name of a run directory in the results root: a plain file name, or `""`
as a placeholder for a run not made yet when `placeholder` is true. Anything else is an
`ArgumentError` naming `what` and the value.
"""
function run_id(value::Any, what::AbstractString; placeholder::Bool)
    value isa AbstractString || throw(ArgumentError("$what must be a run ID (a string), got $(repr(value))"))
    isempty(value) && placeholder && return ""
    (!isempty(value) && basename(value) == value && !(value in (".", ".."))) ||
        throw(ArgumentError("$what must be the name of a run directory, got $(repr(value))"))
    return String(value)
end

"""
    run_id_list(table::AbstractDict, name::AbstractString, table_name::AbstractString) -> Vector{String}

The entry `name` of a config `table`, a list of run IDs (`run_id`, no placeholders),
which may be empty as a placeholder for runs not made yet.
"""
function run_id_list(table::AbstractDict, name::AbstractString, table_name::AbstractString)
    value = get(table, name, nothing)
    value isa AbstractVector || throw(ArgumentError("[$table_name] $name must be a list of run IDs, got $(repr(value))"))
    return [run_id(id, "an entry of [$table_name] $name"; placeholder = false) for id in value]
end

"""
    table_list(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}) -> Vector{AbstractDict}

The array of tables `[[name]]` of `config` (empty if absent), each checked to hold only
`entries`, and with distinct `name` entries.
"""
function table_list(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}})
    tables = get(config, name, Any[])
    (tables isa AbstractVector && all(table -> table isa AbstractDict, tables)) ||
        throw(ArgumentError("[[$name]] must be an array of tables, got $(repr(tables))"))
    foreach(table -> check_known_entries(table, entries; table_name = "[$name]"), tables)
    names = [text_entry(table, "name", "[$name]") for table in tables]
    allunique(names) || throw(ArgumentError("[[$name]] names must be distinct, got $(join(names, ", "))"))
    return tables
end

"""
    map_row(row::AbstractDict, unit::AbstractString, atol::Union{Real, Nothing}) -> NamedTuple

One row of the observable map as the report uses it: `id`, `source` (`exit`,
`performance`, `profiles`), `point`, `class`, the fixed `ncells` (or `nothing`),
`min_ncells` (or `nothing`), `face_only` (`true` for a profile row read only where Z N
is a face, decision M6; default `false`), `cycle` (`"last"` or `"d001"`, `nothing` for an exit row),
`extract`, the row as `breakthrough_observables` or `cycle_observables` takes it, and the
`unit` and `atol` of its value (`nothing` for a row without a reference entry). An
unknown source, kind or crossing, or a missing key, is an `ArgumentError` naming the row.
"""
function map_row(row::AbstractDict, unit::AbstractString, atol::Union{Real, Nothing})
    id = text_entry(row, "id", "observables")
    entry(name::AbstractString) =
        haskey(row, name) ? row[name] : throw(ArgumentError("observable map row $(repr(id)) has no `$name`"))
    source, kind, column = entry("source"), entry("kind"), entry("column")
    extract = if source == "exit"
        if kind == "value_at_tau"
            (; id, kind = :value_at_tau, column, τ = Float64(entry("tau")))
        elseif kind == "tau_at_level"
            crossing = entry("crossing")
            crossing in ("first", "second", "only") ||
                throw(ArgumentError("observable map row $(repr(id)): unknown crossing $(repr(crossing))"))
            (; id, kind = :tau_at_level, column, level = Float64(entry("level")), crossing = Symbol(crossing))
        elseif kind == "front_width"
            levels = entry("levels")
            (levels isa AbstractVector && length(levels) == 2) ||
                throw(ArgumentError("observable map row $(repr(id)): levels must be two levels, got $(repr(levels))"))
            (; id, kind = :front_width, column, levels = (Float64(levels[1]), Float64(levels[2])))
        else
            throw(ArgumentError("observable map row $(repr(id)): unknown kind $(repr(kind)) for source \"exit\""))
        end
    elseif source == "performance" && kind == "performance"
        (; id, kind = :performance, column, basis = get(row, "basis", ""))
    elseif source == "profiles" && kind == "profile"
        (; id, kind = :profile, column, step = entry("step"), Z = Float64(entry("Z")))
    else
        throw(ArgumentError("observable map row $(repr(id)): unknown source and kind $(repr(source)), $(repr(kind))"))
    end
    cycle = source == "exit" ? nothing : entry("cycle")
    face_only = get(row, "face_only", false)
    (face_only isa Bool && (!face_only || source == "profiles")) ||
        throw(ArgumentError("observable map row $(repr(id)): face_only must be true or false, and true only on a profile row, got $(repr(face_only))"))
    (cycle === nothing || cycle in ("last", "d001")) ||
        throw(ArgumentError("observable map row $(repr(id)): cycle must be \"last\" or \"d001\", got $(repr(cycle))"))
    return (;
        id, source, point = entry("point"), class = entry("class"), ncells = get(row, "ncells", nothing),
        min_ncells = get(row, "min_ncells", nothing), face_only, cycle, extract, unit = String(unit), atol,
    )
end

"""
    observable_row(row::AbstractDict, reference::AbstractDict) -> NamedTuple

One `[[observables]]` row of the observable map (`map_row`), with the unit and atol of
its entry in `reference` (entries by id); a row whose id names no entry is an
`ArgumentError`.
"""
function observable_row(row::AbstractDict, reference::AbstractDict)
    id = text_entry(row, "id", "observables")
    haskey(reference, id) || throw(ArgumentError("observable map row $(repr(id)) names no entry of the reference file"))
    return map_row(row, reference[id].unit, reference[id].atol)
end

"""
    front_width_row(row::AbstractDict, reference::AbstractDict) -> NamedTuple

One `[[front_widths]]` row of the observable map (H7; plan Sec. 2.4, decision M11): a
`front_width` read from the exit history (`map_row`), with `entries`, the ids of the
reference entries its two levels are taken from, which must exist in `reference` and
share one unit, the unit of the width; it has no atol of its own. Any other entry, source
or kind is an `ArgumentError` naming the row.
"""
function front_width_row(row::AbstractDict, reference::AbstractDict)
    check_known_entries(row, FRONT_WIDTH_ENTRIES; table_name = "front_widths")
    id = text_entry(row, "id", "front_widths")
    (get(row, "source", nothing), get(row, "kind", nothing)) == ("exit", "front_width") ||
        throw(ArgumentError("front width row $(repr(id)) must have source \"exit\" and kind \"front_width\""))
    entries = get(row, "entries", nothing)
    (entries isa AbstractVector && !isempty(entries) && all(entry -> entry isa AbstractString, entries)) ||
        throw(ArgumentError("front width row $(repr(id)): entries must be a list of reference ids, got $(repr(entries))"))
    for entry in entries
        haskey(reference, entry) || throw(ArgumentError("front width row $(repr(id)): $(repr(entry)) names no entry of the reference file"))
    end
    units = unique(reference[entry].unit for entry in entries)
    length(units) == 1 || throw(ArgumentError("front width row $(repr(id)): its entries have the units $(join(units, ", "))"))
    return map_row(row, only(units), nothing)
end

"""
    peclet_settings(peclet::AbstractDict) -> NamedTuple

The `[peclet]` table (decision M9): the inlet-face state `Pbar` = P̄ and `Tbar` = T̄ (both
1, positive) at which `peclet.csv` evaluates Pe_h, and its `label`, written beside it.
"""
function peclet_settings(peclet::AbstractDict)
    check_known_entries(peclet, PECLET_ENTRIES; table_name = "peclet")
    return (;
        Pbar = positive_real(peclet, "Pbar", "1"; table_name = "peclet"),
        Tbar = positive_real(peclet, "Tbar", "1"; table_name = "peclet"), label = text_entry(peclet, "label", "peclet"),
    )
end

"""
    x1_report_settings(config::AbstractDict, repository::AbstractString) -> NamedTuple

The checked settings of an x1_report config, without reading any run: `inputs`, the
observable map and reference file (paths relative to `repository`, or absolute), both
only read; `map`, the rows of the map, `[[observables]]` (`observable_row`) then
`[[front_widths]]` (`front_width_row`), with distinct ids; `reference`, its entries by id,
which must hold every id of `[[observables]]`; `peclet`, the state of Pe_h
(`peclet_settings`); and the run lists: `sequences` (`name`, `variable`
`"ncells"` or `"max_dt"`, `runs` coarse to fine), `fixed_n` (`name`, `runs`: runs read
only into observables.csv, such as set CV's fixed-N entries, plan Sec. 2.3), `corners` (`name`, `label`, `run`,
`finest`), `pairs` (`[[newton_plain]]`: `name`, `newton`, `plain`), `tolerance_sets`
(`name`, `runs`, loosest tolerance first), `last_cycles` (`[noise_floor]`, the plain
cycles of part (iii)) and `plant` (`entries` checked and `reported` ids, `runs`,
`finest`, `margin`: `""` until set, else a positive number in the unit of the entries),
or `nothing`. A run list may be empty, and a single run ID `""`, as placeholders for
runs not made yet; such an entry is skipped. Any unknown or missing entry is refused.
"""
function x1_report_settings(config::AbstractDict, repository::AbstractString)
    check_known_entries(config, REPORT_ENTRIES; table_name = "x1_report config")
    execution_settings(config)
    inputs_table = config_table(config, "inputs")
    check_known_entries(inputs_table, INPUTS_ENTRIES; table_name = "inputs")
    inputs = (;
        observable_map = joinpath(repository, text_entry(inputs_table, "observable_map", "inputs")),
        reference_file = joinpath(repository, text_entry(inputs_table, "reference_file", "inputs")),
    )
    isfile(inputs.observable_map) || throw(ArgumentError("[inputs] observable_map: no file $(repr(inputs.observable_map))"))
    parsed_map = TOML.parsefile(inputs.observable_map)
    reference = Dict(entry.id => entry for entry in load_reference(inputs.reference_file))
    map = [
        [observable_row(row, reference) for row in get(parsed_map, "observables", Any[])];
        [front_width_row(row, reference) for row in get(parsed_map, "front_widths", Any[])]
    ]
    ids = [row.id for row in map]
    allunique(ids) || throw(ArgumentError("observable map ids must be distinct, got $(join(unique(filter(id -> count(==(id), ids) > 1, ids)), ", ")) more than once"))

    sequences = map_tables(config, "sequences", SEQUENCE_ENTRIES) do table
        variable = text_entry(table, "variable", "sequences")
        variable in ("ncells", "max_dt") ||
            throw(ArgumentError("[sequences] variable must be \"ncells\" or \"max_dt\", got $(repr(variable))"))
        (; name = table["name"], variable, runs = run_id_list(table, "runs", "sequences"))
    end
    fixed_n = map_tables(config, "fixed_n", FIXED_N_ENTRIES) do table
        (; name = table["name"], runs = run_id_list(table, "runs", "fixed_n"))
    end
    corners = map_tables(config, "corners", CORNER_ENTRIES) do table
        corner = (;
            name = table["name"], label = text_entry(table, "label", "corners"),
            run = run_id(get(table, "run", nothing), "[corners] run"; placeholder = true),
            finest = run_id(get(table, "finest", nothing), "[corners] finest"; placeholder = true),
        )
        isempty(corner.run) == isempty(corner.finest) ||
            throw(ArgumentError("corner $(corner.name): run and finest must both be set or both be placeholders"))
        corner
    end
    pairs = map_tables(config, "newton_plain", PAIR_ENTRIES) do table
        pair = (;
            name = table["name"], newton = run_id(get(table, "newton", nothing), "[newton_plain] newton"; placeholder = true),
            plain = run_id(get(table, "plain", nothing), "[newton_plain] plain"; placeholder = true),
        )
        isempty(pair.newton) == isempty(pair.plain) ||
            throw(ArgumentError("pair $(pair.name): newton and plain must both be set or both be placeholders"))
        pair
    end
    tolerance_sets = map_tables(config, "tolerance_sets", TOLERANCE_SET_ENTRIES) do table
        (; name = table["name"], runs = run_id_list(table, "runs", "tolerance_sets"))
    end
    noise_floor = config_table(config, "noise_floor")
    check_known_entries(noise_floor, NOISE_FLOOR_ENTRIES; table_name = "noise_floor")
    last_cycles = positive_integer(noise_floor, "last_cycles"; table_name = "noise_floor")
    peclet = peclet_settings(config_table(config, "peclet"))
    plant = haskey(config, "plant") ? plant_settings(config_table(config, "plant"), map) : nothing
    return (; inputs, map, reference, sequences, fixed_n, corners, pairs, tolerance_sets, last_cycles, peclet, plant)
end

"""
    map_tables(f::Function, config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}) -> Vector

`f` applied to each table of `[[name]]` (`table_list`).
"""
map_tables(f::Function, config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}) =
    [f(table) for table in table_list(config, name, entries)]

"""
    plant_settings(plant::AbstractDict, map::AbstractVector{<:NamedTuple}) -> NamedTuple

The `[plant]` table of question 11: `entries` (ids checked against the atols, rule (c))
and `reported` (ids reported only), each an id of the observable map `map` with a
reference entry (an atol); `runs` and
`finest`, run IDs (placeholders allowed); and `margin`, `""` until the MPC study sets it,
or a positive number in the unit of the entries (rule (b)).
"""
function plant_settings(plant::AbstractDict, map::AbstractVector{<:NamedTuple})
    check_known_entries(plant, PLANT_ENTRIES; table_name = "plant")
    mapped = Set(row.id for row in map if row.atol !== nothing)
    ids = Dict{String, Vector{String}}()
    for name in ("entries", "reported")
        value = get(plant, name, nothing)
        (value isa AbstractVector && all(id -> id isa AbstractString, value)) ||
            throw(ArgumentError("[plant] $name must be a list of reference ids, got $(repr(value))"))
        for id in value
            id in mapped ||
                throw(ArgumentError("[plant] $name: $(repr(id)) is not a row of the observable map with a reference entry"))
        end
        ids[name] = String.(value)
    end
    runs = run_id_list(plant, "runs", "plant")
    finest = run_id(get(plant, "finest", nothing), "[plant] finest"; placeholder = true)
    isempty(runs) == isempty(finest) || throw(ArgumentError("[plant] runs and finest must both be set or both be placeholders"))
    margin = get(plant, "margin", nothing)
    (margin == "" || (margin isa Real && !(margin isa Bool) && isfinite(margin) && margin > 0)) ||
        throw(ArgumentError("[plant] margin must be \"\" (not set) or a positive number, got $(repr(margin))"))
    return (; entries = ids["entries"], reported = ids["reported"], runs, finest, margin)
end

"""
    listed_runs(settings::NamedTuple) -> Vector{String}

Every run ID the settings name, once each, in the order of first mention: sequences,
fixed-N lists, corners, pairs, tolerance sets, plant.
"""
function listed_runs(settings::NamedTuple)
    ids = String[]
    foreach(sequence -> append!(ids, sequence.runs), settings.sequences)
    foreach(list -> append!(ids, list.runs), settings.fixed_n)
    foreach(corner -> append!(ids, [corner.run, corner.finest]), settings.corners)
    foreach(pair -> append!(ids, [pair.newton, pair.plain]), settings.pairs)
    foreach(set -> append!(ids, set.runs), settings.tolerance_sets)
    settings.plant === nothing || append!(ids, [settings.plant.runs; settings.plant.finest])
    return unique(filter(!isempty, ids))
end

# ---- Reading a run directory ------------------------------------------------------

"""
    parsed_columns(path::AbstractString; text::Tuple{Vararg{AbstractString}} = (), integers::Tuple{Vararg{AbstractString}} = ()) -> Dict{String, Vector}

The columns of the CSV output at `path` (`csv_columns`) by name: `text` columns as
strings, `integers` as `Int`, every other as `Float64`.
"""
function parsed_columns(
        path::AbstractString; text::Tuple{Vararg{AbstractString}} = (), integers::Tuple{Vararg{AbstractString}} = (),
    )
    columns = csv_columns(path)
    parsed = Dict{String, Vector}()
    for (name, values) in columns
        parsed[name] = if name in text
            values
        elseif name in integers
            parse.(Int, values)
        else
            parse.(Float64, values)
        end
    end
    return parsed
end

"""
    point_label(config::AbstractDict, departures::AbstractVector) -> String

The operating point of a run config: `base`, or `table6_` with P_L in hundredths of a
bar to three digits (`table6_007` at 7000 Pa), the labels of the observable map; with
`+departures` appended when the run departs from the stated inputs.
"""
function point_label(config::AbstractDict, departures::AbstractVector)
    case = config_table(config, "case")
    label = if case["parameter_set"] == "base"
        "base"
    else
        P_L = case["P_L"]
        isinteger(P_L / 1000) ? "table6_" * lpad(Int(P_L / 1000), 3, '0') : "table6_P_L_$(P_L)_Pa"
    end
    return isempty(departures) ? label : label * "+departures"
end

"""
    load_run(root::AbstractString, id::AbstractString) -> NamedTuple

The finished run `id` in the results `root`, read from its `config.toml` copy,
`provenance.toml` (which must hold an `end_time`) and outputs: `id`, `script`
(`breakthrough`, `cycle`, `css_cycle`, from the config's tables), the parameters `p` with
the run's departures, `point` (`point_label`) and `case_point` (without departures),
the solver settings, `route`, the settings of its script that change the values read
(a breakthrough's `duration` and `chunk_duration` in s; a plain run's `cycles`; the
`[css]` entries of a Newton run other than `tol` and the confirmation cycles' settings),
`css_tol` (a Newton run's `[css]` tol, 1, else `nothing`), `timing` (index, ministeps,
report steps), and by script: the exit history and `duration`, `chunk_duration` (s); the
performance and step-end profile tables, with the `css.csv` columns, `last_cycle` and the
D001 cycle `d001_cycle` (or `nothing`) of a plain run; and the `css.csv` rows of a Newton
run with `newton`, its steady row's outcome (`converged`, `iterations`, `last_change`, the
cycle change of the steady cycle, `frozen`, `fallback`) and the cycle whose values the
report reads (`read_cycle`).
"""
function load_run(root::AbstractString, id::AbstractString)
    directory = joinpath(root, id)
    provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
    haskey(provenance, "end_time") ||
        throw(ArgumentError("run $(repr(id)) has no end_time in provenance.toml: it did not finish"))
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    departures = config_departures(config)
    p, _ = apply_departures(case_parameters(config), departures)
    numerics = config_table(config, "numerics")
    script = haskey(config, "css") ? "css_cycle" : (haskey(numerics, "duration") ? "breakthrough" : "cycle")
    timing = parsed_columns(joinpath(directory, "timing.csv"); integers = ("index", "ministeps", "report_steps"))
    route = if script == "breakthrough"
        (; duration = positive_real(numerics, "duration", "s"), chunk_duration = positive_real(numerics, "chunk_duration", "s"))
    elseif script == "cycle"
        (; cycles = positive_integer(numerics, "cycles"))
    else
        css_table = config_table(config, "css")
        names = sort!([name for name in keys(css_table) if !(name in ("tol", "confirm_cycles", "confirm_nonlinear_tolerance"))])
        (; (Symbol(name) => css_table[name] for name in names)...)
    end
    css_tol = script == "css_cycle" ? positive_real(config_table(config, "css"), "tol", "1"; table_name = "css") : nothing
    run = (;
        id, script, p, point = point_label(config, departures), case_point = point_label(config, []),
        ncells = positive_integer(numerics, "ncells"), solver_settings(numerics)..., route, css_tol, timing,
    )
    if script == "breakthrough"
        exit = Dict(name => parse.(Float64, values) for (name, values) in csv_columns(joinpath(directory, "exit.csv")))
        return (;
            run..., exit,
            duration = positive_real(numerics, "duration", "s"), chunk_duration = positive_real(numerics, "chunk_duration", "s"),
        )
    end
    performance = parsed_columns(joinpath(directory, "performance.csv"); integers = ("cycle",))
    profiles = parsed_columns(joinpath(directory, "step_end_profiles.csv"); text = ("step",), integers = ("cycle",))
    run = (; run..., performance, profiles)
    if script == "cycle"
        last_cycle = positive_integer(numerics, "cycles")
        last_cycle in performance["cycle"] ||
            throw(ArgumentError("run $(repr(id)) has no performance row of its last cycle, $last_cycle"))
        d001 = d001_performance(performance)
        css = csv_columns(joinpath(directory, "css.csv"))
        return (; run..., css, last_cycle, d001_cycle = d001 === nothing ? nothing : d001.cycle)
    end
    css = csv_columns(joinpath(directory, "css.csv"))
    steady = findall(==("steady"), css["phase"])
    length(steady) == 1 || throw(ArgumentError("run $(repr(id)): css.csv has $(length(steady)) steady rows, not 1"))
    k = only(steady)
    fallback = css["fallback"][k]
    fallback in ("none", "converged", "cap") ||
        throw(ArgumentError("run $(repr(id)): unknown fallback outcome $(repr(fallback)) in css.csv"))
    fallback_rows = findall(==("fallback"), css["phase"])
    read_row = fallback == "converged" ? last(fallback_rows) : k
    converged = css["converged"][k]
    converged in ("true", "false") ||
        throw(ArgumentError("run $(repr(id)): css.csv steady row has converged = $(repr(converged)), not true or false"))
    newton = (;
        converged = converged == "true", iterations = parse(Int, css["iterations"][k]),
        last_change = parse(Float64, css["cycle_change"][k]), frozen = css["frozen"][k] == "true", fallback,
        read_cycle = parse(Int, css["cycle"][read_row]), ministeps = parse(Int, css["ministeps"][read_row]),
        report_steps = parse(Int, css["report_steps"][k]),
    )
    return (; run..., css, newton)
end

"""
    applies(row::NamedTuple, run::NamedTuple) -> Bool

Whether the observable-map `row` is read from `run`: an exit row from a breakthrough, a
performance or profile row from a cycle run, at the row's operating point, at its fixed
N if it has one, at N ≥ its `min_ncells` (plan default 9), and, for a `face_only` row,
only at N where Z N is a face (`is_face`; plan Sec. 2.4, decision M6). The operating point is
compared without departures, so a TM run (question 7 (c)) is read too: its values are
labelled `+departures` in observables.csv, and the comparisons refuse to pair it with a
run at another point.
"""
function applies(row::NamedTuple, run::NamedTuple)
    (row.source == "exit") == (run.script == "breakthrough") || return false
    row.point == run.case_point || return false
    row.ncells === nothing || row.ncells == run.ncells || return false
    row.face_only && !is_face(row.extract.Z, run.ncells) && return false
    return row.min_ncells === nothing || run.ncells >= row.min_ncells
end

"""
    is_face(Z::Real, ncells::Integer) -> Bool

Whether the dimensionless position `Z` (1) is a cell face of a grid of `ncells` uniform
cells, that is Z N is an integer.
"""
function is_face(Z::Real, ncells::Integer)
    ZN = Z * ncells
    # Z is a decimal from the map, so Z N misses an integer only by round-off.
    return isapprox(ZN, round(ZN); atol = 1.0e-9)
end

"""
    join_notes(notes::AbstractString...) -> String

The non-empty `notes` joined by "; ".
"""
join_notes(notes::AbstractString...) = join(filter(!isempty, collect(notes)), "; ")

"""
    run_values(run::NamedTuple, rows::AbstractVector{<:NamedTuple}; cycle::Union{Integer, Nothing} = nothing) -> Dict{String, NamedTuple}

The values of the map `rows` that apply to `run`, by id, each `(; cycle, value, slope,
crossings, basis, note, excluded)`: `cycle` the cycle read (`""` for a breakthrough),
`value` a number or `nothing` with the reason in `note`, `slope` the local slope at a point
entry (`breakthrough_observables`, `cycle_observables`; decision M12) or `nothing`,
`crossings` the counts read, and
`excluded` whether the value is kept out of every comparison: a Newton run whose
fallback reached its cap (question 14 (a)), or whose Newton solve did not converge below
`tol` and whose value is not read at a converged fallback cycle (not a steady state,
D010). Without `cycle`, the route decides the cycle (plan Sec. 2.7, default 16): a plain
run's last cycle, or its D001 cycle for a `d001` row; a Newton run's steady cycle, or its
last fallback cycle when the fallback converged. With `cycle`, a cycle run is read there.
"""
function run_values(run::NamedTuple, rows::AbstractVector{<:NamedTuple}; cycle::Union{Integer, Nothing} = nothing)
    rows = filter(row -> applies(row, run), rows)
    values = Dict{String, NamedTuple}()
    if run.script == "breakthrough"
        for o in breakthrough_observables(run.exit, run.p, [row.extract for row in rows])
            values[o.id] = (;
                cycle = "", o.value, o.slope, crossings = join(string.(o.crossings), " "), basis = "", o.note,
                excluded = false,
            )
        end
        return values
    end
    note, excluded = "", false
    if run.script == "css_cycle"
        (; converged, fallback) = run.newton
        note = fallback == "converged" ? FALLBACK_NOTE : (fallback == "cap" ? CAP_NOTE : "")
        excluded = fallback == "cap"
        if !converged
            note = join_notes(fallback == "converged" ? "Newton not converged below tol (css.csv steady row)" : NOT_CONVERGED_NOTE, note)
            excluded = excluded || fallback != "converged"
        end
    end
    for row in rows
        read = if cycle !== nothing
            cycle
        elseif run.script == "css_cycle"
            run.newton.read_cycle
        else
            row.cycle == "d001" ? run.d001_cycle : run.last_cycle
        end
        if read === nothing
            values[row.id] = (;
                cycle = "", value = nothing, slope = nothing, crossings = "", basis = get(row.extract, :basis, ""),
                note = "no D001 cycle in the run", excluded,
            )
            continue
        end
        if row.extract.kind === :profile
            centres = cell_centres(run.ncells)
            if !(centres[begin] <= row.extract.Z <= centres[end])
                values[row.id] = (;
                    cycle = string(read), value = nothing, slope = nothing, crossings = "", basis = "", excluded,
                    note = join_notes("Z = $(row.extract.Z) lies outside the cell centres of N = $(run.ncells) cells", note),
                )
                continue
            end
        end
        o = only(cycle_observables(run.performance, run.profiles, run.p, [row.extract], read))
        values[row.id] = (;
            cycle = string(read), o.value, o.slope, crossings = "", o.basis, note = join_notes(o.note, note), excluded,
        )
    end
    return values
end

# ---- Output rows ------------------------------------------------------------------

"""
    field(value::Any) -> String

The CSV field of `value`: empty for `nothing`, the text with commas and newlines
replaced for a string (the outputs are read by splitting on commas), else `string`.
"""
field(value::Any) = value === nothing ? "" : (value isa AbstractString ? replace(value, ',' => ';', '\n' => ' ') : string(value))

"""
    table_text(header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> String

The CSV text with `header` and one line per row of `rows`, each a vector of values
(`field`).
"""
function table_text(header::AbstractVector{<:AbstractString}, rows::AbstractVector)
    for row in rows
        length(row) == length(header) || throw(ArgumentError("a row of $(length(row)) fields for $(length(header)) columns"))
    end
    return csv_header(header) * join((join(field.(row), ',') * "\n" for row in rows))
end

"""
    difference(a::Any, b::Any) -> Union{Nothing, Real}

a − b, or `nothing` if either is missing.
"""
difference(a::Any, b::Any) = (a isa Real && b isa Real) ? a - b : nothing

"""
    relative(a::Any, b::Any) -> Union{Nothing, Real}

(a − b)/b, or `nothing` if either is missing or b is 0.
"""
relative(a::Any, b::Any) = (a isa Real && b isa Real && !iszero(b)) ? (a - b) / b : nothing

"""
    value_of(values::AbstractDict, id::AbstractString) -> Any

The value of `id` in `values` (`run_values`), or `nothing` if the observable does not
apply there.
"""
value_of(values::AbstractDict, id::AbstractString) = haskey(values, id) ? values[id].value : nothing

"""
    check_same(runs::AbstractVector{<:NamedTuple}, what::AbstractString, fields::Tuple{Vararg{Symbol}}) -> Nothing

An `ArgumentError` naming `what`, the field and the runs, unless every run has the same
value of each of `fields`.
"""
function check_same(runs::AbstractVector{<:NamedTuple}, what::AbstractString, fields::Tuple{Vararg{Symbol}})
    for name in fields
        values = [getfield(run, name) for run in runs]
        allequal(values) || throw(
            ArgumentError("$what: the runs $(join([run.id for run in runs], ", ")) differ in $name ($(join(string.(values), ", ")))"),
        )
    end
    return nothing
end

"""
    check_sequence(sequence::NamedTuple, runs::AbstractVector{<:NamedTuple}) -> Nothing

An `ArgumentError` unless the `runs` of `sequence` share script, point (departures
included), nonlinear tolerance, route settings (`route`: the length of the run, and for
Newton every `[css]` entry but the confirmation cycles' settings, which change no value
read), Newton `tol` and `keep_step_pattern`, and differ only in its variable, coarse to
fine: N increasing at equal steps, or `max_dt` decreasing at equal N.
"""
function check_sequence(sequence::NamedTuple, runs::AbstractVector{<:NamedTuple})
    what = "sequence $(sequence.name)"
    check_same(runs, what, (:script, :point, :nonlinear_tolerance, :route, :css_tol, :keep_step_pattern))
    if sequence.variable == "ncells"
        check_same(runs, what, (:max_dt, :first_dt))
        levels = [run.ncells for run in runs]
        issorted(levels; lt = <=) || throw(ArgumentError("$what: N must increase from coarse to fine, got $(join(levels, ", "))"))
    else
        check_same(runs, what, (:ncells,))
        levels = [run.max_dt for run in runs]
        issorted(levels; lt = >=) ||
            throw(ArgumentError("$what: max_dt must decrease from coarse to fine, got $(join(levels, ", ")) s"))
    end
    return nothing
end

"""
    observable_rows(runs::AbstractVector{<:NamedTuple}, values::AbstractDict, settings::NamedTuple) -> Vector{Vector{Any}}

The rows of `observables.csv`: every map row at every run where it applies.
"""
function observable_rows(runs::AbstractVector{<:NamedTuple}, values::AbstractDict, settings::NamedTuple)
    rows = Vector{Any}[]
    for run in runs, row in settings.map
        haskey(values[run.id], row.id) || continue
        v = values[run.id][row.id]
        push!(
            rows, Any[
                run.id, run.script, run.point, run.ncells, run.max_dt, run.first_dt, run.nonlinear_tolerance, v.cycle,
                row.id, v.value, row.unit, v.slope, v.crossings, v.basis, v.note,
            ],
        )
    end
    return rows
end

"""
    usable(value::NamedTuple) -> Union{Nothing, Real}

The value of a `run_values` entry if it may be compared: `nothing` if it is missing or
excluded (question 14 (a); a Newton solve that did not converge, D010).
"""
usable(value::NamedTuple) = value.excluded ? nothing : value.value

"""
    excluded_note(value::NamedTuple, run_id::AbstractString) -> String

Why a `run_values` entry of the run `run_id` is not compared: its note, naming the run,
if it is missing or excluded; else "".
"""
excluded_note(value::NamedTuple, run_id::AbstractString) =
    usable(value) === nothing ? "$run_id: " * (isempty(value.note) ? "no value" : value.note) : ""

"""
    difference_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict) -> Vector{Vector{Any}}

The rows of `differences.csv`. For each sequence and observable, every level where it
applies: a level with no value, or whose value is excluded (`usable`), is written with
its note and no differences; any other level with its difference from the last earlier
level with a usable value, noting which level that is when it is not the one before, and
from the sequence's last level, the finest pair, or with no difference from the finest
level, noting why, when that level has no usable value. A fixed-N row (V9, a v10-uds
entry, a fixed-N H7 width) applies in a grid sequence only at its own N, so it appears
there at that one level, with a difference of zero from the finest level; its sequence
is the time sequence at its N (plan Sec. 2.4). Then each corner against its
finest run, which must share script, point, nonlinear tolerance, route settings except
Newton's `tol`, and `keep_step_pattern`; a different `tol` is noted.
"""
function difference_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict)
    rows = Vector{Any}[]
    for sequence in settings.sequences
        levels = [runs[id] for id in sequence.runs]
        isempty(levels) && continue
        check_sequence(sequence, levels)
        for row in settings.map
            present = [run for run in levels if haskey(values[run.id], row.id)]
            isempty(present) && continue
            finest_run = last(present)
            finest = usable(values[finest_run.id][row.id])
            finest_note = finest === nothing ?
                "no difference from the finest level: $(excluded_note(values[finest_run.id][row.id], finest_run.id))" : ""
            previous = nothing
            for (k, run) in enumerate(present)
                v = values[run.id][row.id]
                level = sequence.variable == "ncells" ? run.ncells : run.max_dt
                if usable(v) === nothing
                    push!(rows, Any[sequence.name, sequence.variable, level, run.id, row.id, v.value, nothing, nothing, nothing, NOT_AN_ERROR_ESTIMATE, v.note])
                    continue
                end
                bridged = previous !== nothing && previous.id != present[k - 1].id
                bridge_note = bridged ?
                    "difference from the previous level taken from $(previous.id): the level before, $(present[k - 1].id), has no usable value" : ""
                push!(
                    rows, Any[
                        sequence.name, sequence.variable, level, run.id, row.id, v.value,
                        difference(v.value, previous === nothing ? nothing : previous.value), difference(v.value, finest),
                        relative(v.value, finest), NOT_AN_ERROR_ESTIMATE, join_notes(bridge_note, finest_note),
                    ],
                )
                previous = (; run.id, v.value)
            end
        end
    end
    for corner in settings.corners
        isempty(corner.run) && continue
        run, finest = runs[corner.run], runs[corner.finest]
        check_same([run, finest], "corner $(corner.name)", (:script, :point, :nonlinear_tolerance, :route, :keep_step_pattern))
        tol_note = run.css_tol == finest.css_tol ? "" :
            "Newton tol differs: $(run.css_tol) for $(run.id), $(finest.css_tol) for $(finest.id)"
        for row in settings.map
            haskey(values[run.id], row.id) || continue
            v = values[run.id][row.id]
            finest_value = haskey(values[finest.id], row.id) ? usable(values[finest.id][row.id]) : nothing
            note = if usable(v) === nothing
                v.note
            elseif finest_value === nothing
                "no difference from the finest run $(finest.id): it has no usable value"
            else
                ""
            end
            value = usable(v)
            push!(
                rows, Any[
                    corner.name, corner.label, "corner", run.id, row.id, v.value, nothing, difference(value, finest_value),
                    relative(value, finest_value), NOT_AN_ERROR_ESTIMATE, join_notes(note, tol_note),
                ],
            )
        end
    end
    return rows
end

"""
    peclet_rows(runs::AbstractVector{<:NamedTuple}, peclet::NamedTuple) -> Vector{Vector{Any}}

The rows of `peclet.csv`: Pe (`Pe`, Eq. (42)) and Pe/(2N), and Pe_h (`Pe_h`, SI Table 1,
Eq. (54)) and Pe_h/(2N) at the state `peclet` (`peclet_settings`, decision M9) of each
run's parameters, with the state's label.
"""
function peclet_rows(runs::AbstractVector{<:NamedTuple}, peclet::NamedTuple)
    rows = Vector{Any}[]
    for run in runs
        Pe, Pe_h = CCAM.Pe(run.p), CCAM.Pe_h(run.p, peclet.Pbar, peclet.Tbar)
        N = run.ncells
        note = join_notes("Pe_h at $(peclet.label)", PE_H_NOTE)
        push!(rows, Any[run.id, run.point, N, Pe, Pe / (2 * N), Pe_h, Pe_h / (2 * N), peclet.Pbar, peclet.Tbar, note])
    end
    return rows
end

"""
    run_schedule(run::NamedTuple) -> Vector{Float64}

The report steps (s) of `run`, from `Mocca.cycle_schedule` of its process built with its
settings: the whole breakthrough, or one cycle.
"""
function run_schedule(run::NamedTuple)
    settings = (; run.ncells, run.max_dt, run.first_dt, run.keep_step_pattern)
    process = if run.script == "breakthrough"
        breakthrough_process(run.p; duration = run.duration, settings...)
    else
        cycle_process(run.p; settings...)
    end
    return Mocca.cycle_schedule(process)[2]
end

"""
    restart_times(run::NamedTuple, dt::AbstractVector{<:Real}) -> String

Where `run` restarts from a stored state (plan Sec. 2.9): the end times (s) of every
chunk but the last of a breakthrough, space-separated (`chunk_ranges`), or every cycle
end of a cycle run, with t_cycle in s.
"""
function restart_times(run::NamedTuple, dt::AbstractVector{<:Real})
    if run.script == "breakthrough"
        t = cumsum(dt)
        return join([string(t[last(range)]) for range in chunk_ranges(dt, run.chunk_duration)[1:(end - 1)]], " ")
    end
    return "every cycle end (t_cycle = $(CCAM.t_cycle(run.p.operating)) s)"
end

"""
    step_rows(settings::NamedTuple, runs::AbstractDict) -> Vector{Vector{Any}}

The rows of `steps.csv`: each level of each sequence, then each corner run.
"""
function step_rows(settings::NamedTuple, runs::AbstractDict)
    rows = Vector{Any}[]
    listed = [
        [(sequence.name, sequence.runs) for sequence in settings.sequences];
        [(corner.name, [corner.run]) for corner in settings.corners if !isempty(corner.run)]
    ]
    for (name, ids) in listed
        previous = nothing
        for id in ids
            run = runs[id]
            dt = run_schedule(run)
            count_mean, weighted = sum(dt) / length(dt), sum(abs2, dt) / sum(dt)
            ratios = previous === nothing ? (nothing, nothing) : (previous[1] / count_mean, previous[2] / weighted)
            push!(
                rows, Any[
                    name, id, run.ncells, run.max_dt, run.first_dt, length(dt), count_mean, weighted, ratios...,
                    restart_times(run, dt),
                ],
            )
            previous = (count_mean, weighted)
        end
    end
    return rows
end

"""
    steady_mark(run::NamedTuple, index::Integer) -> String

Which cycle the report reads at row `index` of `run`'s `timing.csv`: `breakthrough` for
each chunk; `last` and `d001` for a plain run's last and D001 cycles; `newton` for a
Newton run's cycle 0 and `fallback` for its last fallback cycle when that is read.
"""
function steady_mark(run::NamedTuple, index::Integer)
    run.script == "breakthrough" && return "breakthrough"
    if run.script == "cycle"
        marks = [index == run.last_cycle ? "last" : "", index == run.d001_cycle ? "d001" : ""]
        return join(filter(!isempty, marks), "+")
    end
    index == 0 && return "newton"
    return (run.newton.fallback == "converged" && index == run.newton.read_cycle) ? "fallback" : ""
end

"""
    cut_rows(runs::AbstractVector{<:NamedTuple}) -> Vector{Vector{Any}}

The rows of `cuts.csv`: every row of every run's `timing.csv`.
"""
function cut_rows(runs::AbstractVector{<:NamedTuple})
    rows = Vector{Any}[]
    for run in runs
        t = run.timing
        for k in eachindex(t["index"])
            index, ministeps, report_steps = t["index"][k], t["ministeps"][k], t["report_steps"][k]
            frozen = (run.script == "css_cycle" && index == 0) ? run.newton.frozen : nothing
            push!(rows, Any[run.id, index, ministeps, report_steps, ministeps - report_steps, steady_mark(run, index), frozen])
        end
    end
    return rows
end

"""
    checked_pair(pair::NamedTuple, runs::AbstractDict) -> Tuple{NamedTuple, NamedTuple}

The Newton and plain runs of `pair`, which must be a css_cycle and a cycle run at equal
point (departures included), N, steps, nonlinear tolerance and `keep_step_pattern` (plan
Sec. 2.7).
"""
function checked_pair(pair::NamedTuple, runs::AbstractDict)
    newton, plain = runs[pair.newton], runs[pair.plain]
    (newton.script, plain.script) == ("css_cycle", "cycle") ||
        throw(ArgumentError("pair $(pair.name): newton must be a css_cycle run and plain a cycle run, got $(newton.script) and $(plain.script)"))
    check_same([newton, plain], "pair $(pair.name)", (:point, :ncells, :max_dt, :first_dt, :nonlinear_tolerance, :keep_step_pattern))
    return newton, plain
end

"""
    pair_values(plain::NamedTuple, map::AbstractVector{<:NamedTuple}) -> NamedTuple

The values of the cycle rows of `map` on the plain run `plain` at its last cycle and,
if it has one, at its D001 cycle (`nothing` otherwise).
"""
function pair_values(plain::NamedTuple, map::AbstractVector{<:NamedTuple})
    last_values = run_values(plain, map; cycle = plain.last_cycle)
    d001_values = plain.d001_cycle === nothing ? nothing : run_values(plain, map; cycle = plain.d001_cycle)
    return (; last = last_values, d001 = d001_values)
end

"""
    d001_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict) -> Vector{Vector{Any}}

The rows of `d001.csv`: for each pair, each map row read at the D001 cycle that applies.
The offsets from a Newton value that is excluded (`usable`) are left empty, with its note.
"""
function d001_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict)
    rows = Vector{Any}[]
    for pair in settings.pairs
        isempty(pair.newton) && continue
        newton, plain = checked_pair(pair, runs)
        plain_values = pair_values(plain, settings.map)
        for row in settings.map
            (row.cycle == "d001" && applies(row, plain) && applies(row, newton)) || continue
            value_d001 = plain_values.d001 === nothing ? nothing : value_of(plain_values.d001, row.id)
            v = values[newton.id][row.id]
            value_last, value_newton = value_of(plain_values.last, row.id), usable(v)
            atol = row.atol
            offset = difference(value_d001, value_newton)
            push!(
                rows, Any[
                    pair.name, newton.id, plain.id, plain.ncells, plain.max_dt, row.id, plain.d001_cycle, value_d001,
                    value_last, v.value, offset, difference(value_d001, value_last), difference(value_last, value_newton),
                    atol, atol / 3, offset === nothing ? nothing : abs(offset) > atol / 3, excluded_note(v, newton.id),
                ],
            )
        end
    end
    return rows
end

"""
    timing_ministeps(run::NamedTuple, index::Integer) -> Int

The ministeps of row `index` of `run`'s `timing.csv`.
"""
function timing_ministeps(run::NamedTuple, index::Integer)
    k = findfirst(==(index), run.timing["index"])
    k === nothing && throw(ArgumentError("run $(repr(run.id)): timing.csv has no row $index"))
    return run.timing["ministeps"][k]
end

"""
    newton_vs_plain_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict) -> Vector{Vector{Any}}

The rows of `newton_vs_plain.csv`: for each pair, each cycle row of the map that applies.
The differences from a Newton value that is excluded (`usable`) are left empty, with its
note.
"""
function newton_vs_plain_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict)
    rows = Vector{Any}[]
    for pair in settings.pairs
        isempty(pair.newton) && continue
        newton, plain = checked_pair(pair, runs)
        plain_values = pair_values(plain, settings.map)
        for row in settings.map
            (applies(row, plain) && applies(row, newton)) || continue
            v = values[newton.id][row.id]
            value_newton, value_last = usable(v), value_of(plain_values.last, row.id)
            value_d001 = plain_values.d001 === nothing ? nothing : value_of(plain_values.d001, row.id)
            push!(
                rows, Any[
                    pair.name, row.id, v.value, value_last, value_d001, difference(value_newton, value_last),
                    difference(value_newton, value_d001), newton.newton.ministeps, newton.newton.report_steps,
                    timing_ministeps(plain, plain.last_cycle), newton.newton.frozen, excluded_note(v, newton.id),
                ],
            )
        end
    end
    return rows
end

"""
    timing_counts(run::NamedTuple, index::Integer) -> Tuple{Int, Int}

The ministeps and report steps of row `index` of `run`'s `timing.csv`.
"""
function timing_counts(run::NamedTuple, index::Integer)
    k = findfirst(==(index), run.timing["index"])
    k === nothing && throw(ArgumentError("run $(repr(run.id)): timing.csv has no row $index"))
    return run.timing["ministeps"][k], run.timing["report_steps"][k]
end

"""
    step_patterns(run::NamedTuple, value::NamedTuple, compared::NamedTuple, compared_value::NamedTuple) -> String

Whether the steps behind two `run_values` entries, `value` of `run` and `compared_value`
of `compared` (runs of one script at equal N and steps), are the same (plan Sec. 2.7,
default 18): for breakthroughs, `same` if their exit.csv step end times agree within
`CYCLE_WINDOW_TOLERANCE` (s), else `differ`; for cycles, from the ministeps and report
steps (`timing.csv`) of the cycle read, `differ` if they differ, `same` if neither cycle
was cut, and `not verified` if both were cut as often, since the step times of a cycle
are not recorded.
"""
function step_patterns(run::NamedTuple, value::NamedTuple, compared::NamedTuple, compared_value::NamedTuple)
    if run.script == "breakthrough"
        t, u = run.exit["t_s"], compared.exit["t_s"]
        return (length(t) == length(u) && all(abs.(t .- u) .<= CYCLE_WINDOW_TOLERANCE)) ? "same" : "differ"
    end
    counts = timing_counts(run, parse(Int, value.cycle))
    counts == timing_counts(compared, parse(Int, compared_value.cycle)) || return "differ"
    return counts[1] == counts[2] ? "same" : "not verified"
end

"""
    pattern_note(patterns::AbstractString) -> String

The note of a comparison discarded for its step patterns (`step_patterns`), or "".
"""
pattern_note(patterns::AbstractString) = patterns == "differ" ? DISCARDED_NOTE : (patterns == "not verified" ? UNVERIFIED_NOTE : "")

"""
    tolerance_set_runs(set::NamedTuple, runs::AbstractDict) -> Vector{NamedTuple}

The runs of a tolerance set, which must share script, point, N, steps, route settings,
Newton `tol` and `keep_step_pattern`, with nonlinear tolerances decreasing.
"""
function tolerance_set_runs(set::NamedTuple, runs::AbstractDict)
    members = [runs[id] for id in set.runs]
    check_same(
        members, "tolerance set $(set.name)", (:script, :point, :ncells, :max_dt, :first_dt, :route, :css_tol, :keep_step_pattern),
    )
    tolerances = [run.nonlinear_tolerance for run in members]
    issorted(tolerances; lt = >=) ||
        throw(ArgumentError("tolerance set $(set.name): tolerances must decrease, got $(join(tolerances, ", "))"))
    return members
end

"""
    change_ratio(changes::AbstractVector, k::Integer) -> Union{Nothing, Float64}

The ratio of the cycle change `changes[k]` to `changes[k - 1]`, or `nothing` where
either is missing (an empty field) or the one before is 0.
"""
function change_ratio(changes::AbstractVector, k::Integer)
    k > firstindex(changes) || return nothing
    a, b = tryparse(Float64, changes[k]), tryparse(Float64, changes[k - 1])
    return (a === nothing || b === nothing || iszero(b)) ? nothing : a / b
end

"""
    noise_floor_rows(settings::NamedTuple, runs::AbstractDict, ordered::AbstractVector{<:NamedTuple}, values::AbstractDict) -> Vector{Vector{Any}}

The rows of `noise_floor.csv` (plan Sec. 2.7): (i) `solver`, each run of a tolerance set
against the next tighter one, without a difference where the step patterns are not the
same (`step_patterns`) or a value is excluded (`usable`); (ii) `route`, each pair's
Newton value against the plain run's last cycle, likewise; (iii) `css`, the cycle change of
each confirmation cycle of the Newton runs and of the last `last_cycles` cycles of the
plain runs in `ordered`, with its raw ratio to the change before and labelled a lower
bound (decision M14: no ρ and no distance to the cyclic steady state until the method
spec's item 7).
"""
function noise_floor_rows(settings::NamedTuple, runs::AbstractDict, ordered::AbstractVector{<:NamedTuple}, values::AbstractDict)
    rows = Vector{Any}[]
    for set in settings.tolerance_sets
        length(set.runs) >= 2 || continue
        members = tolerance_set_runs(set, runs)
        for (run, compared) in zip(members[1:(end - 1)], members[2:end]), row in settings.map
            (haskey(values[run.id], row.id) && haskey(values[compared.id], row.id)) || continue
            v, c = values[run.id][row.id], values[compared.id][row.id]
            patterns = step_patterns(run, v, compared, c)
            note = patterns == "same" ? join_notes(excluded_note(v, run.id), excluded_note(c, compared.id)) : pattern_note(patterns)
            d = patterns == "same" ? difference(usable(v), usable(c)) : nothing
            push!(rows, Any["solver", set.name, run.id, compared.id, row.id, v.value, c.value, d, v.cycle, nothing, nothing, note])
        end
    end
    for pair in settings.pairs
        isempty(pair.newton) && continue
        newton, plain = checked_pair(pair, runs)
        plain_last = run_values(plain, settings.map; cycle = plain.last_cycle)
        for row in settings.map
            (applies(row, plain) && applies(row, newton)) || continue
            v, compared = values[newton.id][row.id], value_of(plain_last, row.id)
            push!(
                rows,
                Any["route", pair.name, newton.id, plain.id, row.id, v.value, compared, difference(usable(v), compared), nothing, nothing, nothing, excluded_note(v, newton.id)],
            )
        end
    end
    for run in ordered
        if run.script == "css_cycle"
            for phase in ("confirm_newton_steps", "confirm_scheduled")
                k_phase = findall(==(phase), run.css["phase"])
                changes = run.css["cycle_change"][k_phase]
                for (j, k) in enumerate(k_phase)
                    push!(
                        rows,
                        Any["css", phase, run.id, nothing, nothing, nothing, nothing, nothing, run.css["cycle"][k], changes[j], change_ratio(changes, j), LOWER_BOUND_NOTE],
                    )
                end
            end
        elseif run.script == "cycle"
            css = run.css
            changes = css["cycle_change"]
            for k in max(1, length(changes) - settings.last_cycles + 1):length(changes)
                push!(
                    rows,
                    Any["css", "last_cycles", run.id, nothing, nothing, nothing, nothing, nothing, css["cycle"][k], changes[k], change_ratio(changes, k), LOWER_BOUND_NOTE],
                )
            end
        end
    end
    return rows
end

"""
    tolerance_choice_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict) -> Vector{Vector{Any}}

The rows of `tolerance_choice.csv` (question 5 (c); `TOLERANCE_CHOICE_HEADER`): for each
tolerance set, each run but the tightest against the tightest, for every map row with a
reference entry that applies to both, with the step patterns (`step_patterns`) and, on the
Newton route, the outcome of Mocca's solve of the run: converged, and stalled when it did
not converge (decision M13).
"""
function tolerance_choice_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict)
    rows = Vector{Any}[]
    for set in settings.tolerance_sets
        length(set.runs) >= 2 || continue
        members = tolerance_set_runs(set, runs)
        tightest = last(members)
        for run in members[1:(end - 1)], row in settings.map
            row.atol === nothing && continue
            (haskey(values[run.id], row.id) && haskey(values[tightest.id], row.id)) || continue
            v, c = values[run.id][row.id], values[tightest.id][row.id]
            patterns = step_patterns(run, v, tightest, c)
            note = patterns == "same" ? join_notes(excluded_note(v, run.id), excluded_note(c, tightest.id)) : pattern_note(patterns)
            d = patterns == "same" ? difference(usable(v), usable(c)) : nothing
            atol = row.atol
            newton = if run.script == "css_cycle"
                (run.newton.converged, !run.newton.converged, run.newton.last_change, run.css_tol)
            else
                (nothing, nothing, nothing, nothing)
            end
            push!(
                rows, Any[
                    set.name, run.id, run.nonlinear_tolerance, tightest.id, tightest.nonlinear_tolerance, row.id, v.value,
                    c.value, d, atol, atol / 30, d === nothing ? nothing : abs(d) < atol / 30, patterns, newton..., note,
                ],
            )
        end
    end
    return rows
end

"""
    plant_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict) -> Vector{Vector{Any}}

The rows of `plant.csv` (question 11): each plant run against the finest run, for each
checked entry (interim rule (c): |difference| at most atol/3, decision M10, with the ratio
to the atol) and each reported entry; rule (b)'s margin `not set` until the config gives
it. Each plant run must share script, point (departures included),
nonlinear tolerance, route settings, Newton `tol` and `keep_step_pattern` with the finest
run; no difference is taken from a value that is excluded (`usable`).
"""
function plant_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict)
    plant = settings.plant
    (plant === nothing || isempty(plant.runs)) && return Vector{Any}[]
    rows = Vector{Any}[]
    finest = runs[plant.finest]
    for id in plant.runs
        run = runs[id]
        check_same(
            [run, finest], "plant run $id", (:script, :point, :nonlinear_tolerance, :route, :css_tol, :keep_step_pattern),
        )
        for (ids, role) in ((plant.entries, "checked"), (plant.reported, "reported")), entry in ids
            v, f = get(values[run.id], entry, nothing), get(values[finest.id], entry, nothing)
            value, finest_value = v === nothing ? nothing : v.value, f === nothing ? nothing : f.value
            d = (v === nothing || f === nothing) ? nothing : difference(usable(v), usable(f))
            note = join_notes(v === nothing ? "" : excluded_note(v, run.id), f === nothing ? "" : excluded_note(f, finest.id))
            atol = settings.reference[entry].atol
            ratio = (d === nothing || iszero(atol)) ? nothing : abs(d) / atol
            checked = role == "checked" && d !== nothing
            margin, ratio_to_margin = plant.margin == "" ? ("not set", nothing) : (plant.margin, d === nothing ? nothing : abs(d) / plant.margin)
            push!(
                rows, Any[
                    run.id, run.ncells, run.max_dt, entry, role, value, finest_value, d, atol, atol / 3, ratio,
                    checked ? abs(d) <= atol / 3 : nothing, margin, ratio_to_margin, note,
                ],
            )
        end
    end
    return rows
end

"""
    main(config_path::AbstractString) -> String

Write the raw X1 report set by the config at `config_path` (`x1_report_settings`) into a
new run directory and return it. The runs are read from the results root
(`results_root()`), where the report's own run directory is made; a run ID with no
directory there is refused, naming every missing one, before the run directory is
made. Writes `observables.csv`, `differences.csv`, `peclet.csv`, `steps.csv`,
`cuts.csv`, `d001.csv`, `newton_vs_plain.csv`, `noise_floor.csv`,
`tolerance_choice.csv` and `plant.csv` (each with its header, also when it has no rows), a copy of the observable map, and
`inputs.toml` with the SHA-256 of the map and of the reference file.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    settings = x1_report_settings(config, CCAM.package_root())
    apply_execution(config)
    root = results_root()
    ids = listed_runs(settings)
    missing_ids = filter(id -> !isdir(joinpath(root, id)), ids)
    isempty(missing_ids) || throw(ArgumentError("no run directory in $(repr(root)) for $(join(missing_ids, ", "))"))
    ordered = [load_run(root, id) for id in ids]
    runs = Dict(run.id => run for run in ordered)
    values = Dict(run.id => run_values(run, settings.map) for run in ordered)
    outputs = (
        "observables.csv" => table_text(OBSERVABLES_HEADER, observable_rows(ordered, values, settings)),
        "differences.csv" => table_text(DIFFERENCES_HEADER, difference_rows(settings, runs, values)),
        "peclet.csv" => table_text(PECLET_HEADER, peclet_rows(ordered, settings.peclet)),
        "steps.csv" => table_text(STEPS_HEADER, step_rows(settings, runs)),
        "cuts.csv" => table_text(CUTS_HEADER, cut_rows(ordered)),
        "d001.csv" => table_text(D001_HEADER, d001_rows(settings, runs, values)),
        "newton_vs_plain.csv" => table_text(NEWTON_VS_PLAIN_HEADER, newton_vs_plain_rows(settings, runs, values)),
        "noise_floor.csv" => table_text(NOISE_FLOOR_HEADER, noise_floor_rows(settings, runs, ordered, values)),
        "tolerance_choice.csv" => table_text(TOLERANCE_CHOICE_HEADER, tolerance_choice_rows(settings, runs, values)),
        "plant.csv" => table_text(PLANT_HEADER, plant_rows(settings, runs, values)),
    )

    # The model is not run: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("x1_report", config_path)
    foreach(output -> write_output(run, first(output), last(output)), outputs)
    write_output(run, "observable_map.toml", read(settings.inputs.observable_map, String))
    inputs = Dict(
        "observable_map" => settings.inputs.observable_map,
        "observable_map_sha256" => bytes2hex(open(sha256, settings.inputs.observable_map)),
        "reference_file" => settings.inputs.reference_file,
        "reference_file_sha256" => bytes2hex(open(sha256, settings.inputs.reference_file)),
        "runs" => ids,
    )
    write_output(run, "inputs.toml", sprint(io -> TOML.print(io, inputs; sorted = true)))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/x1_report.jl <config.toml>")
    main(only(ARGS))
end
