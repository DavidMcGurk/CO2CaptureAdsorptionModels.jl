# Raw report of experiment X1, the numerical error budget of the Mocca model
# (docs/plans/haghpanah2013-reproduction-x1-error-budget.md, W8a): over the finished run
# directories the config names by run ID (breakthrough.jl, cycle.jl and css_cycle.jl
# runs in the results root), every observable of the observable map at every run where
# it applies, the differences between successive levels of each refinement sequence and
# from its finest level (labelled "not an error estimate"), Pe/(2N) and Pe_h/(2N), the step measures
# and restart times of each level, the cuts and frozen steps, the D001 offsets, Newton
# against plain cycling, the raw parts of the noise floor, each tolerance of a tolerance
# set against the tightest (question 5 (c)), and the plant check of question 11 (W8a);
# and the refinement analysis (W8b; docs/plans/haghpanah2013-reproduction-x1-refinement.md)
# from src/refinement.jl: observed orders, limits and errors per sequence, the
# two-variable error at every pair of a combination, the corners, the distance of the
# plain runs from the cyclic steady state, the iteration-error check, the bed-end
# summaries and the comparison of replaced runs; and, for item 1 of the official runs
# (docs/plans/mpc-official-runs.md Sec. 6.1, amended 2026-12-23), gap.csv, the gap to the
# Table 6 rows at 0.02 and 0.07 bar with Ward and Pini's values beside it. The reference
# files and the observable map are only read; nothing is simulated, though the processes
# are built to read their schedules.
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
profile point; empty for every other row), the numbers of crossings read after the map's
`startup_tau` and before it (for a τ at a level or a front width; decision M35), the
productivity basis, and a note.
"""
const OBSERVABLES_HEADER = [
    "run", "script", "point", "ncells", "max_dt_s", "first_dt_s", "nonlinear_tolerance", "cycle", "id", "value", "unit",
    "slope", "crossings", "startup_crossings", "basis", "note",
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

"""
    GAP_HEADER -> Vector{String}

Columns of `gap.csv` (item 1, the Table 6 rows at 0.02 and 0.07 bar; plan Sec. 6.1, amended
2026-12-23): per `[[gap]]` table and entry, the combination, map point, row label, reference
id, unit, bound and productivity basis (from the map row), the reference value and atol; the
plant pair (N, `max_dt` in s), its run with the run's commit and Manifest.toml hash (its
provenance.toml) and value, and for a bound entry whether that value meets the bound
(φ ≥ value - atol); the finest pair with a run, likewise, its `e_d`, its `bar` and
`missing_parts` from targets.csv (`finest_bar`, `finest_missing_parts`: the bar the band
uses), the estimate (the finest value minus `e_d`, no fallback) and the gap (estimate minus the reference value,
signed); decision 1's fields at the plant pair, copied from targets.csv's `newton` row
(`bar`, `missing_parts`, `within_atol_over_3`, `smallest_pair`, `smallest_pair_met`); F18's
band (`gap_band`, with the finest pair's bar); the T3 flag (`t3_flag`); per Ward and Pini
colour (blue, orange) the ward2022 id, value, atol, label and basis, shown beside the row
with no comparison; and a note. Every value in the entry's unit.
"""
const GAP_HEADER = [
    "combined", "point", "row_label", "id", "unit", "bound", "basis", "reference_value", "atol", "plant_ncells",
    "plant_max_dt_s", "plant_run", "plant_commit", "plant_manifest_sha256", "plant_value", "plant_meets_bound",
    "finest_ncells", "finest_max_dt_s", "finest_run", "finest_commit", "finest_manifest_sha256", "finest_value", "e_d",
    "finest_bar", "finest_missing_parts", "estimate", "gap", "bar", "missing_parts", "within_atol_over_3", "smallest_pair",
    "smallest_pair_met", "band", "t3_flag", "blue_id", "blue_value", "blue_atol", "blue_label", "blue_basis", "orange_id", "orange_value",
    "orange_atol", "orange_label", "orange_basis", "note",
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
    "peclet", "plant", "refinement", "combined", "bed_end", "bed_end_sequences", "replaced_runs", "gap",
)
# beside_reference_file: the ward2022 file of [[gap.beside]] (item 1).
const INPUTS_ENTRIES = ("observable_map", "reference_file", "beside_reference_file")
const SEQUENCE_ENTRIES = ("name", "variable", "runs", "noise_set")
const REFINEMENT_ENTRIES = ("formal_order", "flag_factor")
const COMBINED_ENTRIES = ("name", "space", "time", "time_fine")
# A fine time set (`time_fine`, D018): the shared run and two finer steps, so the shared run is
# its level 3; or the shared run and three finer steps, the four-run layout of item 1's Q2 (a)
# (T6-11), with the limit and order from the finest three and the shared run its level 4.
const FINE_SET_LEVELS = (3, 4)
const BED_END_ENTRIES = ("runs",)
const REPLACED_ENTRIES = ("name", "old", "new")
const FIXED_N_ENTRIES = ("name", "runs")
const CORNER_ENTRIES = ("name", "label", "run", "finest")
const PAIR_ENTRIES = ("name", "newton", "plain")
const TOLERANCE_SET_ENTRIES = ("name", "runs")
const NOISE_FLOOR_ENTRIES = ("last_cycles",)
const PECLET_ENTRIES = ("Pbar", "Tbar", "label")
const FRONT_WIDTH_ENTRIES = ("id", "source", "kind", "column", "levels", "entries", "class", "point", "ncells")
const PLANT_ENTRIES = ("entries", "reported", "runs", "finest", "margin")
const GAP_ENTRIES = ("point", "combined", "plant_ncells", "plant_max_dt", "entries", "reported_beside", "beside")
const GAP_BESIDE_ENTRIES = ("entry", "ids")
# The Table 6 rows of item 1, as map point labels: 0.02 and 0.07 bar only (plan decision 2, 2026-12-15).
const GAP_POINTS = ("table6_002", "table6_007")
# T3 applies to the 0.07 bar row only (plan T3, amended 2026-12-23).
const T3_POINT = "table6_007"
# Both rows are seen data (reproduction plan, "Seen and unseen data", amended 2026-12-23; plan decision 2).
const SEEN_ROW_LABEL = "calibration fit (seen row)"
# A beside_reference_file must be one of the reference files, which are only read.
const BESIDE_REFERENCE_DIR = joinpath("test", "reference")
# Ward and Pini's bars beside a row (plan Sec. 6.1 bullet 3, amended 2026-12-23, Q5 (a); ward2022
# V1, V2, U2; ward2022.toml notes 1-3): labels per colour, and basis and note per V1/V2 and colour.
const BESIDE_COLOURS = ("blue", "orange")
const BESIDE_LABELS = Dict(
    "blue" => "another implementation (Ward and Pini)", "orange" => "Haghpanah et al. as plotted by Ward and Pini (U2)",
)
const BESIDE_BASIS = Dict(
    ("v1", "blue") => "bed volume, SI Eq. (39)", ("v1", "orange") => "bed volume, Haghpanah Figure 12 x (1 - epsilon) (U2)",
    ("v2", "blue") => "", ("v2", "orange") => "",
)
const BESIDE_NOTES = Dict(
    ("v1", "blue") => "", ("v1", "orange") => "",
    ("v2", "blue") => "pump efficiency eta(p), Eq. (11), differs", ("v2", "orange") => "Table 6 energy as plotted (U2)",
)
# point_label counts P_L in hundredths of a bar.
const POINT_LABEL_STEPS_PER_BAR = 100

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
    map_row(row::AbstractDict, unit::AbstractString, atol::Union{Real, Nothing}, startup_tau::Real) -> NamedTuple

One row of the observable map as the report uses it: `id`, `source` (`exit`,
`performance`, `profiles`), `point`, `class`, the fixed `ncells` (or `nothing`),
`min_ncells` (or `nothing`), `face_only` (`true` for a profile row read only where Z N
is a face, decision M6; default `false`), `cycle` (`"last"` or `"d001"`, `nothing` for an exit row),
`extract`, the row as `breakthrough_observables` or `cycle_observables` takes it (an exit
row that reads crossings with `tau_start = startup_tau`, decision M35), and the
`unit` and `atol` of its value (`nothing` for a row without a reference entry). An
unknown source, kind or crossing, or a missing key, is an `ArgumentError` naming the row.
"""
function map_row(row::AbstractDict, unit::AbstractString, atol::Union{Real, Nothing}, startup_tau::Real)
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
            (; id, kind = :tau_at_level, column, level = Float64(entry("level")), crossing = Symbol(crossing), tau_start = startup_tau)
        elseif kind == "front_width"
            levels = entry("levels")
            (levels isa AbstractVector && length(levels) == 2) ||
                throw(ArgumentError("observable map row $(repr(id)): levels must be two levels, got $(repr(levels))"))
            (; id, kind = :front_width, column, levels = (Float64(levels[1]), Float64(levels[2])), tau_start = startup_tau)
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
    observable_row(row::AbstractDict, reference::AbstractDict, startup_tau::Real) -> NamedTuple

One `[[observables]]` row of the observable map (`map_row`), with the unit and atol of
its entry in `reference` (entries by id) and the map's `startup_tau`; a row whose id
names no entry is an `ArgumentError`.
"""
function observable_row(row::AbstractDict, reference::AbstractDict, startup_tau::Real)
    id = text_entry(row, "id", "observables")
    haskey(reference, id) || throw(ArgumentError("observable map row $(repr(id)) names no entry of the reference file"))
    return map_row(row, reference[id].unit, reference[id].atol, startup_tau)
end

"""
    front_width_row(row::AbstractDict, reference::AbstractDict, startup_tau::Real) -> NamedTuple

One `[[front_widths]]` row of the observable map (H7; plan Sec. 2.4, decision M11): a
`front_width` read from the exit history (`map_row`), with `entries`, the ids of the
reference entries its two levels are taken from, which must exist in `reference` and
share one unit, the unit of the width; it has no atol of its own; its crossings are read
after the map's `startup_tau`. Any other entry, source or kind is an `ArgumentError`
naming the row.
"""
function front_width_row(row::AbstractDict, reference::AbstractDict, startup_tau::Real)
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
    return map_row(row, only(units), nothing, startup_tau)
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
or `nothing`; `refinement` (`formal_order`, `flag_factor`, or `nothing`) and `combined`
(`name`, `space`, `time`, and `time_fine`, the fine time set of D018, or `nothing`;
`check_refinement_names`); `gap`, the `[[gap]]` tables of item 1 (`gap_settings`), with
`[inputs] beside_reference_file` (`beside_reference_path`), or `nothing`. A run list may be
empty, and a single run ID `""`, as placeholders for runs not made yet; such an entry is
skipped. Any unknown or missing entry is refused.
"""
function x1_report_settings(config::AbstractDict, repository::AbstractString)
    check_known_entries(config, REPORT_ENTRIES; table_name = "x1_report config")
    execution_settings(config)
    inputs_table = config_table(config, "inputs")
    check_known_entries(inputs_table, INPUTS_ENTRIES; table_name = "inputs")
    inputs = (;
        observable_map = joinpath(repository, text_entry(inputs_table, "observable_map", "inputs")),
        reference_file = joinpath(repository, text_entry(inputs_table, "reference_file", "inputs")),
        beside_reference_file = beside_reference_path(inputs_table, repository),
    )
    isfile(inputs.observable_map) || throw(ArgumentError("[inputs] observable_map: no file $(repr(inputs.observable_map))"))
    parsed_map = TOML.parsefile(inputs.observable_map)
    reference = Dict(entry.id => entry for entry in load_reference(inputs.reference_file))
    startup_tau = get(parsed_map, "startup_tau", nothing)
    (startup_tau isa Real && isfinite(startup_tau) && startup_tau > 0) ||
        throw(ArgumentError("observable map: startup_tau (1, decision M35) must be a positive finite number, got $(repr(startup_tau))"))
    # NamedTuple[...]: a map without front widths would otherwise concatenate to Vector{Any}.
    map = NamedTuple[
        [observable_row(row, reference, startup_tau) for row in get(parsed_map, "observables", Any[])];
        [front_width_row(row, reference, startup_tau) for row in get(parsed_map, "front_widths", Any[])]
    ]
    ids = [row.id for row in map]
    allunique(ids) || throw(ArgumentError("observable map ids must be distinct, got $(join(unique(filter(id -> count(==(id), ids) > 1, ids)), ", ")) more than once"))

    sequences = map_tables(config, "sequences", SEQUENCE_ENTRIES) do table
        variable = text_entry(table, "variable", "sequences")
        variable in ("ncells", "max_dt") ||
            throw(ArgumentError("[sequences] variable must be \"ncells\" or \"max_dt\", got $(repr(variable))"))
        noise_set = haskey(table, "noise_set") ? text_entry(table, "noise_set", "sequences") : nothing
        (; name = table["name"], variable, runs = run_id_list(table, "runs", "sequences"), noise_set)
    end
    bed_end_sequences = map_tables(config, "bed_end_sequences", SEQUENCE_ENTRIES) do table
        variable = text_entry(table, "variable", "bed_end_sequences")
        variable in ("ncells", "max_dt") ||
            throw(ArgumentError("[bed_end_sequences] variable must be \"ncells\" or \"max_dt\", got $(repr(variable))"))
        noise_set = haskey(table, "noise_set") ? text_entry(table, "noise_set", "bed_end_sequences") : nothing
        (; name = table["name"], variable, runs = run_id_list(table, "runs", "bed_end_sequences"), noise_set)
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
    refinement = if haskey(config, "refinement")
        table = config_table(config, "refinement")
        check_known_entries(table, REFINEMENT_ENTRIES; table_name = "refinement")
        (;
            formal_order = positive_real(table, "formal_order", "1"; table_name = "refinement"),
            flag_factor = positive_real(table, "flag_factor", "1"; table_name = "refinement"),
        )
    else
        nothing
    end
    combined = map_tables(config, "combined", COMBINED_ENTRIES) do table
        time_fine = get(table, "time_fine", nothing)
        (time_fine === nothing || (time_fine isa AbstractString && !isempty(time_fine))) ||
            throw(ArgumentError("combined $(table["name"]): time_fine must be the name of a max_dt sequence (a non-empty string), got $(repr(time_fine))"))
        (;
            name = table["name"], space = text_entry(table, "space", "combined"), time = text_entry(table, "time", "combined"),
            time_fine = time_fine === nothing ? nothing : String(time_fine),
        )
    end
    bed_end = if haskey(config, "bed_end")
        table = config_table(config, "bed_end")
        check_known_entries(table, BED_END_ENTRIES; table_name = "bed_end")
        run_id_list(table, "runs", "bed_end")
    else
        String[]
    end
    replaced = map_tables(config, "replaced_runs", REPLACED_ENTRIES) do table
        old, new = run_id_list(table, "old", "replaced_runs"), run_id_list(table, "new", "replaced_runs")
        length(old) == length(new) ||
            throw(ArgumentError("[replaced_runs] $(table["name"]): $(length(old)) old runs but $(length(new)) new ones"))
        (; name = table["name"], old, new)
    end
    ward = inputs.beside_reference_file === nothing ? nothing :
        Dict(entry.id => entry for entry in load_reference(inputs.beside_reference_file))
    gap = gap_settings(config, map, sequences, combined, ward)
    settings = (;
        inputs, map, reference, sequences, fixed_n, corners, pairs, tolerance_sets, last_cycles, peclet, plant,
        refinement, combined, bed_end, bed_end_sequences, replaced, gap,
    )
    check_refinement_names(settings)
    return settings
end

"""
    check_refinement_names(settings::NamedTuple) -> Nothing

An `ArgumentError` naming it for a `noise_set` that names no `[[tolerance_sets]]` entry,
or a `[[combined]]` entry whose `space` is not an N sequence or whose `time` is not a
`max_dt` sequence of `[[sequences]]`, or whose optional `time_fine` (the fine time set,
D018; item 25) is not a `max_dt` sequence other than `time`, of three runs (or four, T6-11),
whose first run is `time`'s last; two entries with the same `time` must have the same
`time_fine`. W8b tables need `[refinement]`: a `noise_set`, `[[combined]]`,
`[[bed_end_sequences]]` or `[[gap]]` without it is refused.
"""
function check_refinement_names(settings::NamedTuple)
    sets = Set(set.name for set in settings.tolerance_sets)
    for sequence in [settings.sequences; settings.bed_end_sequences]
        (sequence.noise_set === nothing || sequence.noise_set in sets) ||
            throw(ArgumentError("sequence $(sequence.name): noise_set $(repr(sequence.noise_set)) names no [[tolerance_sets]] entry"))
    end
    variables = Dict(sequence.name => sequence.variable for sequence in settings.sequences)
    for c in settings.combined
        get(variables, c.space, nothing) == "ncells" ||
            throw(ArgumentError("combined $(c.name): space $(repr(c.space)) is not an N sequence of [[sequences]]"))
        get(variables, c.time, nothing) == "max_dt" ||
            throw(ArgumentError("combined $(c.name): time $(repr(c.time)) is not a max_dt sequence of [[sequences]]"))
        check_time_fine(settings, c)
    end
    fine_of = Dict{String, Tuple{String, Union{Nothing, String}}}()
    for c in settings.combined
        name, fine = get!(fine_of, c.time, (c.name, c.time_fine))
        fine == c.time_fine ||
            throw(ArgumentError("combined $(c.name): time $(c.time) has time_fine $(repr(c.time_fine)), but combined $name gives it time_fine $(repr(fine)); entries with the same time must have the same time_fine"))
    end
    used = any(sequence -> sequence.noise_set !== nothing, settings.sequences) || !isempty(settings.combined) ||
        !isempty(settings.bed_end_sequences) || !isempty(settings.gap)
    (used && settings.refinement === nothing) &&
        throw(ArgumentError("noise_set, [[combined]], [[bed_end_sequences]] and [[gap]] need a [refinement] table"))
    return nothing
end

"""
    check_time_fine(settings::NamedTuple, c::NamedTuple) -> Nothing

An `ArgumentError` naming the entry and the value unless the `time_fine` of `[[combined]]`
entry `c` is absent or a `max_dt` sequence of `[[sequences]]` other than `c.time`, with
three runs, or four (`FINE_SET_LEVELS`; the layout of item 1's Q2 (a), T6-11), the first of
them `c.time`'s last run, the shared run (item 25, D018).
"""
function check_time_fine(settings::NamedTuple, c::NamedTuple)
    c.time_fine === nothing && return nothing
    what = "combined $(c.name): time_fine $(repr(c.time_fine))"
    c.time_fine == c.time && throw(ArgumentError("$what is its time sequence; the fine time set must be another sequence"))
    k = findfirst(sequence -> sequence.name == c.time_fine, settings.sequences)
    (k !== nothing && settings.sequences[k].variable == "max_dt") ||
        throw(ArgumentError("$what is not a max_dt sequence of [[sequences]]"))
    fine = settings.sequences[k]
    isempty(fine.runs) && throw(ArgumentError("$what is empty (a placeholder): a fine time set needs its runs"))
    length(fine.runs) in FINE_SET_LEVELS ||
        throw(ArgumentError("$what has $(length(fine.runs)) runs; a fine time set has $(join(FINE_SET_LEVELS, " or "))"))
    time = settings.sequences[findfirst(sequence -> sequence.name == c.time, settings.sequences)]
    (!isempty(time.runs) && first(fine.runs) == last(time.runs)) ||
        throw(ArgumentError("$what starts at $(first(fine.runs)), not at the finest run $(isempty(time.runs) ? "(none)" : last(time.runs)) of time $(c.time)"))
    return nothing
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
fixed-N lists, corners, pairs, tolerance sets, plant, bed-end runs and sequences, and the
new runs of `[[replaced_runs]]` (the old ones are only compared, `replaced_rows`).
"""
function listed_runs(settings::NamedTuple)
    ids = String[]
    foreach(sequence -> append!(ids, sequence.runs), settings.sequences)
    foreach(list -> append!(ids, list.runs), settings.fixed_n)
    foreach(corner -> append!(ids, [corner.run, corner.finest]), settings.corners)
    foreach(pair -> append!(ids, [pair.newton, pair.plain]), settings.pairs)
    foreach(set -> append!(ids, set.runs), settings.tolerance_sets)
    settings.plant === nothing || append!(ids, [settings.plant.runs; settings.plant.finest])
    append!(ids, settings.bed_end)
    foreach(sequence -> append!(ids, sequence.runs), settings.bed_end_sequences)
    foreach(replaced -> append!(ids, replaced.new), settings.replaced)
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
`provenance.toml` (which must hold an `end_time`; its `commit` and `manifest_sha256`, or
`nothing`, are kept) and outputs: `id`, `script`
(`breakthrough`, `cycle`, `css_cycle`, from the config's tables), the parameters `p` with
the run's departures, `point` (`point_label`) and `case_point` (without departures),
the solver settings, `route`, the settings of its script that change the values read
(a breakthrough's `duration` and `chunk_duration` in s; a plain run's `cycles`; the
`[css]` entries of a Newton run other than `tol` and the confirmation cycles' settings),
`css_tol` (a Newton run's `[css]` tol, 1, else `nothing`), `timing` (index, ministeps,
report steps), `measures` (the cache of `level_measure`), and by script: the exit history and `duration`, `chunk_duration` (s); the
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
        commit = get(provenance, "commit", nothing), manifest_sha256 = get(provenance, "manifest_sha256", nothing),
        ncells = positive_integer(numerics, "ncells"), solver_settings(numerics)..., route, css_tol, timing,
        # Filled by level_measure on first use (W8b).
        measures = Dict{String, NamedTuple}(),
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
        return (; run..., css, last_cycle, d001_cycle = d001 === nothing ? nothing : d001.cycle, bed_end = load_bed_end(directory))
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
    return (; run..., css, newton, bed_end = load_bed_end(directory))
end

"""
    load_bed_end(directory::AbstractString) -> Union{Nothing, Dict{String, Vector{String}}}

The columns of the run's `bed_end_flows.csv` (X1 plan W5), as text, or `nothing` for a run
made before merge B, which has none.
"""
function load_bed_end(directory::AbstractString)
    path = joinpath(directory, "bed_end_flows.csv")
    return isfile(path) ? csv_columns(path) : nothing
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
crossings, startup_crossings, basis, note, excluded)`: `cycle` the cycle read (`""` for a breakthrough),
`value` a number or `nothing` with the reason in `note`, `slope` the local slope at a point
entry (`breakthrough_observables`, `cycle_observables`; decision M12) or `nothing`,
`crossings` and `startup_crossings` the counts read after and before the map's `startup_tau` (decision M35), and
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
                cycle = "", o.value, o.slope, crossings = join(string.(o.crossings), " "),
                startup_crossings = join(string.(o.startup_crossings), " "), basis = "", o.note,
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
                cycle = "", value = nothing, slope = nothing, crossings = "", startup_crossings = "", basis = get(row.extract, :basis, ""),
                note = "no D001 cycle in the run", excluded,
            )
            continue
        end
        if row.extract.kind === :profile
            centres = cell_centres(run.ncells)
            if !(centres[begin] <= row.extract.Z <= centres[end])
                values[row.id] = (;
                    cycle = string(read), value = nothing, slope = nothing, crossings = "", startup_crossings = "", basis = "", excluded,
                    note = join_notes("Z = $(row.extract.Z) lies outside the cell centres of N = $(run.ncells) cells", note),
                )
                continue
            end
        end
        o = only(cycle_observables(run.performance, run.profiles, run.p, [row.extract], read))
        values[row.id] = (;
            cycle = string(read), o.value, o.slope, crossings = "", startup_crossings = "", o.basis, note = join_notes(o.note, note), excluded,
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
    measured_time_error(φj::Any, φ_ox::Real) -> Union{Nothing, Real}

The time error φ(h1, τ_j) - φ_ox of a level on the shared grid against the fine set's
limit (D018, F1; D015's rule at a level outside the fine triple), in the unit of φ, or
`nothing` when the level has no usable value.

Ref: [eca2019, Eq. (4); Sec. 5.6; D015; D018]
"""
measured_time_error(φj::Any, φ_ox::Real) = φj isa Real ? discretisation_error(φj, φ_ox) : nothing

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
                row.id, v.value, row.unit, v.slope, v.crossings, v.startup_crossings, v.basis, v.note,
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

# ---- W8b: the refinement analysis (src/refinement.jl) ------------------------------

"""
    REFINEMENT_HEADER -> Vector{String}

Columns of `refinement.csv` (W8b): per sequence and observable, the levels used, finest
first (N, or `max_dt` in s), their measures h (L/N in m, or the step measure τ in s,
D013), the lower end of each level's τ interval and whether the level was cut (W7
question 5), the values, and `classify_sequence`'s class, s, orders, order used, cap,
limit, errors at every level (D015) and GCI; the solver noise floor used under celik2008
U1, the tolerance set it comes from, the run it was measured at and whether it is
borrowed (D016), with the flag of W7 question 3 for a borrowed floor; `p_fine_tau_min`
and `p_fine_tau_max`, the bracket of the fine order over every combination of the cut
levels at either end of their τ interval, and `class_tau_bracket`, the classes reached
over those combinations where they differ from `class`; at the finest
level, the local slope of a point entry (M12), its distance to the nearest exit front in
front widths and the near-front flag (M34: diagnostics only, they change no class); and
a note. Lists are space-separated.
"""
const REFINEMENT_HEADER = [
    "sequence", "variable", "id", "unit", "levels", "h", "h_lower", "cut", "values", "class", "s", "p_fine", "p_coarse",
    "p_used", "capped", "phi_o", "e_d", "gci", "e_ext", "noise", "noise_set", "noise_run", "borrowed",
    "near_noise_floor", "p_fine_tau_min", "p_fine_tau_max", "class_tau_bracket", "slope", "front_distance",
    "near_front", "note",
]

"""
    TARGETS_HEADER -> Vector{String}

Columns of `targets.csv` (W8b; X1 plan Secs. 2.4, 2.5, 2.7; W8b questions 1-4): per
combination of an N sequence and a `max_dt` sequence sharing their finest point,
reference entry, route and pair (N, `max_dt`) of their levels (with a fine time set, D018,
the time levels are the `max_dt` sequence's and the finer ones of the set): the route (`newton`,
`plain` or `breakthrough`; an entry read at the D001 cycle on a Newton combination has a
`newton` row and a `plain` row), the run at that pair if any, whether the pair lies
outside either fine triple (D015; the fine set's triple where there is one), the space and
time errors of eca2019 Eq. (4) at the pair (`pair_error`; with a fine time set the time
error measured at the pair's step against the set's limit, `measured_pair_error`), their signed sum and the bar of their magnitudes, the iterative
errors (the solver part; on the plain route the distance to the cyclic steady state and
its source), the D001 offset and |δ_iter| at the last plain cycle on the `plain` row of
an entry read at the D001 cycle, the total bar (`target_bar`), the parts not measured
(the bar is then a lower bound), whether it is at most atol/3 (`incomplete` where a part
is missing), the entry's smallest pair meeting atol/3 or its miss over the complete bars
(`one_third_check`, pairs ordered by N/max_dt, then N), and the corner run at that pair
with its value and its residual against the prediction. A fixed-N entry has rows at its N
from the time sequence at its N, or borrowed from the nearest of BT200, C30 and CT
(`fixed_n_time_source`; against the fine time set's limit where the borrowed sequence has
one, D018 F3), with no space error. Every error in the entry's unit.
"""
const TARGETS_HEADER = [
    "combined", "route", "id", "unit", "class", "atol", "ncells", "max_dt_s", "run", "outside_fine_triples", "e_space",
    "e_time", "e_d", "bar_discretisation", "e_it_solver", "e_it_css", "e_it_css_source", "d001_offset",
    "delta_iter_last", "bar", "missing_parts", "within_atol_over_3", "smallest_pair", "smallest_pair_met", "corner_run", "corner_value",
    "corner_residual", "note",
]

"""
    CORNERS_HEADER -> Vector{String}

Columns of `corners.csv` (W8b; X1 plan Sec. 2.5): per `[[corners]]` entry and
observable, the combination whose shared run is the corner's finest run, the corner's N
and `max_dt`, its measured value, the value predicted by eca2019 Eq. (4) (φ_o plus the
signed error at the pair; with a fine time set, D018, the time error measured at the
corner's `max_dt`, none without a time level there), the residual, the bar at the pair,
whether the pair lies outside either fine triple, and a note. No threshold (default 13).
"""
const CORNERS_HEADER = [
    "corner", "label", "run", "finest", "combined", "id", "ncells", "max_dt_s", "value", "predicted", "residual", "bar",
    "outside_fine_triples", "note",
]

"""
    CSS_DISTANCE_HEADER -> Vector{String}

Columns of `css_distance.csv` (W8b; X1 plan M31; W7 question 4): per plain run and
performance observable read at the last cycle, the ratios λ of the last `window` cycle
changes, λ_ave with each capped at 2, ε_iter and |δ_iter| of celik2008 Eqs. (A1)-(A3) at
the last cycle, and, where the run has a Newton twin (`[[newton_plain]]`), the twin and
the route difference (Newton value minus the last plain cycle's), the measured distance.
"""
const CSS_DISTANCE_HEADER = [
    "run", "id", "cycle", "window", "lambda", "lambda_ave", "epsilon_iter", "delta_iter", "newton_twin",
    "route_difference", "note",
]

"""
    ITERATIVE_ERROR_HEADER -> Vector{String}

Columns of `iterative_error_check.csv` (W8b; celik2008 Sec. 8.1, U3): per resolved
refinement row and iterative error (`solver`: the noise floor; `css_delta_iter`: |δ_iter|
of Eq. (A3) at the finest plain run; `css_route_difference`: its route difference to a
Newton twin), |δ|/|φ_1| against e_ext^21/10. Where a Newton twin not read at a fallback
cycle exists, the verdict is on the route difference and δ_iter is written with no verdict
(W8b P2 (b), decided 2026-12-11; D017); otherwise on δ_iter.
"""
const ITERATIVE_ERROR_HEADER = ["sequence", "id", "part", "delta", "phi_1", "e_ext", "ratio", "limit", "passes", "note"]

"""
    BED_END_HEADER -> Vector{String}

Columns of `bed_end.csv` (W8b; D008, D009): per run with `bed_end_flows.csv`, cycle, step
and device: Mocca's and the paper's amounts of each component (mol), variant (b) minus the
paper's (the part of D008 (b) that vanishes under refinement, M30), the backflow (mol)
and purity and recovery with the backflow at the end cell's composition.
"""
const BED_END_HEADER = [
    "run", "cycle", "step", "device", "n_CO2_mocca_mol", "n_CO2_paper_mol", "n_CO2_b_minus_paper_mol", "n_N2_mocca_mol",
    "n_N2_paper_mol", "n_N2_b_minus_paper_mol", "n_backflow_mol", "purity_end_cell", "recovery_end_cell",
]

"""
    REPLACED_HEADER -> Vector{String}

Columns of `replaced_runs.csv` (W8b question 7): per `[[replaced_runs]]` entry, pair of
old and new runs and file both hold (except the run's own records), whether the file is
byte for byte the same.
"""
const REPLACED_HEADER = ["name", "old_run", "new_run", "file", "identical"]

# Records of a run that differ between any two runs: never compared by replaced_rows.
const RUN_RECORDS = ("provenance.toml", "timing.csv", "load_timing.toml")

"""
    join_list(values::AbstractVector) -> String

The `values` as one space-separated CSV field (`field` for each).
"""
join_list(values::AbstractVector) = join([field(value) for value in values], " ")

"""
    level_measure(run::NamedTuple, variable::AbstractString) -> NamedTuple

The measure of `run` as a level of a sequence in `variable`: for `ncells`, h = L/N (m),
with `lower = h`; for `max_dt`, the step measure τ (s, D013, `step_measure`): over a
breakthrough's actual steps, the time differences of `exit.csv` (one row per accepted
step), with `lower = τ`; over a cycle's scheduled steps, with `lower` the lower end of
`step_measure_bounds` for the extra ministeps of the cycle read (W7 question 5), and
`cut`, whether there are any.
"""
function level_measure(run::NamedTuple, variable::AbstractString)
    return get!(() -> compute_level_measure(run, variable), run.measures, variable)
end

"""
    compute_level_measure(run::NamedTuple, variable::AbstractString) -> NamedTuple

`level_measure` before it is kept in `run.measures`: building a process to read its
schedule is slow, and the report asks for each run's measure many times.
"""
function compute_level_measure(run::NamedTuple, variable::AbstractString)
    if variable == "ncells"
        h = run.p.column.L / run.ncells
        return (; h, lower = h, cut = false)
    end
    if run.script == "breakthrough"
        t = run.exit["t_s"]
        τ = step_measure(diff([zero(first(t)); t]))
        return (; h = τ, lower = τ, cut = false)
    end
    dt = run_schedule(run)
    index = run.script == "cycle" ? run.last_cycle : run.newton.read_cycle
    ministeps, report_steps = timing_counts(run, index)
    # A Newton run's steady cycle counts against the schedule, not its frozen steps.
    k = max(0, ministeps - (run.script == "cycle" ? report_steps : length(dt)))
    lower, upper = step_measure_bounds(dt, k, run.max_dt)
    return (; h = upper, lower, cut = k > 0)
end

"""
    solver_noise(settings::NamedTuple, runs::AbstractDict, getter::Function, sequence::NamedTuple, id::AbstractString; same_steps::Function = (run, tighter, id) -> true) -> NamedTuple

The solver part of the noise floor of observable `id` for `sequence` (celik2008 U1; W8b
question 5): from its `noise_set`, |f(T*) - f(next tighter tolerance)| of the set's run at
the sequence's nonlinear tolerance, read by `getter(run, id)` (a usable value or
`nothing`), where `same_steps(run, tighter, id)` says the two step patterns are the same
(`step_patterns`, for map rows, as noise floor part (i) of W8a).
`noise` is `nothing` with a note where it cannot be measured; `borrowed` when the set's run
is not a level of the sequence (D016). With `across` (`map_across`), a set at another
operating point than the sequence's finest run, where the observable does not apply as
given, reads it at the set's runs as if at their point (D016: TR and item 1's 0.02 bar
sequences borrow the floor at 0.07 bar), noted as such.
"""
function solver_noise(
        settings::NamedTuple, runs::AbstractDict, getter::Function, sequence::NamedTuple, id::AbstractString;
        same_steps::Function = (run, tighter, id) -> true, across::Union{Nothing, Function} = nothing,
    )
    none = (; noise = nothing, set = something(sequence.noise_set, ""), run = "", borrowed = nothing)
    sequence.noise_set === nothing && return (; none..., note = "no noise_set: U1 not applied")
    set = only(filter(s -> s.name == sequence.noise_set, settings.tolerance_sets))
    members = tolerance_set_runs(set, runs)
    tolerance = runs[last(sequence.runs)].nonlinear_tolerance
    k = findfirst(run -> run.nonlinear_tolerance == tolerance, members)
    (k === nothing || k == length(members)) &&
        return (; none..., note = "noise set $(set.name) has no run at $tolerance with a tighter one: U1 not applied")
    run, tighter = members[k], members[k + 1]
    borrowed = !(run.id in sequence.runs)
    a, b = getter(run, id), getter(tighter, id)
    if a === missing && b === missing && across !== nothing && run.case_point != runs[last(sequence.runs)].case_point
        va, vb = across(run, id), across(tighter, id)
        (va === missing || vb === missing || !(usable(va) isa Real) || !(usable(vb) isa Real)) &&
            return (; none..., run = run.id, borrowed, note = "no noise floor for $id in set $(set.name): U1 not applied")
        step_patterns(run, va, tighter, vb) == "same" ||
            return (; none..., run = run.id, borrowed, note = "noise set $(set.name): step patterns not the same for $id ($(DISCARDED_NOTE)): U1 not applied")
        note = "floor read at $(run.case_point), the point of set $(set.name) (D016)"
        return (; noise = abs(usable(va) - usable(vb)), set = set.name, run = run.id, borrowed, note)
    end
    # `nothing` (excluded or missing) or `missing` (the row does not apply to the set's runs).
    (a isa Real && b isa Real) ||
        return (; none..., run = run.id, borrowed, note = "no noise floor for $id in set $(set.name): U1 not applied")
    same_steps(run, tighter, id) ||
        return (; none..., run = run.id, borrowed, note = "noise set $(set.name): step patterns not the same for $id ($(DISCARDED_NOTE)): U1 not applied")
    return (; noise = abs(a - b), set = set.name, run = run.id, borrowed, note = "")
end

"""
    refinement_result(sequence::NamedTuple, levels::AbstractVector{<:NamedTuple}, getter::Function, id::AbstractString, noise::NamedTuple, refinement::NamedTuple) -> Union{Nothing, NamedTuple}

The refinement of observable `id` over the `levels` (runs, coarse to fine) of `sequence`:
`nothing` if fewer than three levels have it (`getter(run, id)` returns `missing` where
it does not apply); else the usable values from the finest level down, stopping at the
first level without one, classified by `classify_sequence` when there are at least three
(`class = :missing_values` otherwise), with the noise floor `noise.noise` (0 with a note
where it is not measured), the measures of `level_measure`, the flag of W7 question 3
for a borrowed floor (`near_noise_floor`, factor `refinement.flag_factor`), and the
bracket of the fine order over every combination of the cut levels at either end of their
τ interval (`bracket`: min, max and the classes reached where they differ), with a note
for combinations whose measures do not increase from the finest level.
"""
function refinement_result(
        sequence::NamedTuple, levels::AbstractVector{<:NamedTuple}, getter::Function, id::AbstractString,
        noise::NamedTuple, refinement::NamedTuple,
    )
    present = [run for run in levels if getter(run, id) !== missing]
    length(present) >= 3 || return nothing
    used = NamedTuple[]
    for run in reverse(present)
        value = getter(run, id)
        value === nothing && break
        push!(used, run)
    end
    values = Float64[getter(run, id) for run in used]
    unit = sequence.variable == "ncells" ? "m" : "s"
    measures = [level_measure(run, sequence.variable) for run in used]
    base = (; used, values, measures, noise)
    length(used) >= 3 || return (; base..., result = nothing, class = :missing_values, bracket = nothing, near = nothing, note = "fewer than three usable levels from the finest")
    floor = something(noise.noise, 0.0)
    note = noise.noise === nothing ? noise.note : ""
    h = [m.h for m in measures]
    result = classify_sequence(h, values; noise = floor, formal_order = refinement.formal_order, h_unit = unit)
    bracket = nothing
    cut = findall(m -> m.cut, measures)
    if !isempty(cut)
        # W7 question 5, bracketed (open decision 21): every cut level at either end of its τ interval.
        orders, classes, skipped = Float64[], Set{Symbol}(), 0
        for ends in Iterators.product(fill((:lower, :upper), length(cut))...)
            h_c = [m.h for m in measures]
            for (k, e) in zip(cut, ends)
                e === :lower && (h_c[k] = measures[k].lower)
            end
            if !issorted(h_c; lt = <=)
                skipped += 1
                continue
            end
            c = classify_sequence(h_c, values; noise = floor, formal_order = refinement.formal_order, h_unit = unit)
            push!(classes, c.class)
            c.p_fine === nothing || push!(orders, c.p_fine)
        end
        others = sort!([string(c) for c in classes if c != result.class])
        bracket = (;
            min = isempty(orders) ? nothing : minimum(orders), max = isempty(orders) ? nothing : maximum(orders),
            classes = isempty(others) ? "" : join([string(result.class); others], "/"),
        )
        skipped > 0 && (note = join_notes(note, "$skipped combination(s) of the τ interval ends do not increase from the finest: left out of the bracket"))
    end
    near = noise.borrowed === true && noise.noise !== nothing ? near_noise_floor(values, noise.noise; factor = refinement.flag_factor) : nothing
    return (; base..., result, class = result.class, bracket, near, note)
end

"""
    refinement_row(sequence::NamedTuple, id::AbstractString, unit::AbstractString, r::NamedTuple; front::NamedTuple) -> Vector{Any}

The `refinement.csv` row of a `refinement_result` `r` of observable `id` (in `unit`), with
the slope and front distance of `front_position` at the finest level. With `guard` (an
entry read at the D001 cycle on the plain route, W8b question 3) the classification only:
no limit, errors, GCI or e_ext, with a note.
"""
function refinement_row(
        sequence::NamedTuple, id::AbstractString, unit::AbstractString, r::NamedTuple;
        front::NamedTuple = (; slope = nothing, distance = nothing, near = nothing), guard::Bool = false,
    )
    levels = [sequence.variable == "ncells" ? run.ncells : run.max_dt for run in r.used]
    x = r.result
    get_field = (name::Symbol) -> (x === nothing || (guard && name in (:φ_o, :e_d, :gci, :e_ext))) ? nothing : getfield(x, name)
    e_d = get_field(:e_d)
    return Any[
        sequence.name, sequence.variable, id, unit, join_list(levels), join_list([m.h for m in r.measures]),
        join_list([m.lower for m in r.measures]), join_list([m.cut for m in r.measures]), join_list(r.values), string(r.class), get_field(:s), get_field(:p_fine), get_field(:p_coarse), get_field(:p_used),
        x === nothing ? nothing : x.capped, get_field(:φ_o), e_d === nothing ? nothing : join_list(e_d), get_field(:gci),
        get_field(:e_ext), r.noise.noise, r.noise.set, r.noise.run, r.noise.borrowed, r.near,
        r.bracket === nothing ? nothing : r.bracket.min, r.bracket === nothing ? nothing : r.bracket.max,
        r.bracket === nothing ? nothing : r.bracket.classes,
        front.slope, front.distance, front.near, guard ? join_notes(r.note, D001_PLAIN_NOTE) : r.note,
    ]
end

"""
    front_position(run::NamedTuple, row::NamedTuple, settings::NamedTuple, values::AbstractDict) -> NamedTuple

For map `row` at `run` (a sequence's finest level): `slope`, the local slope written by
W8a (M12), and, for an exit entry at a time τ (`value_at_tau`, or the τ read for
`tau_at_level`), `distance`, the smallest |τ - τ_c|/w over the exit fronts of the map's
`[[front_widths]]` rows on the same column, τ_c the midpoint and w the width between the
two levels of each, both read as their only crossing; and `near`, whether that distance is
at most 1 ("about one front width", M12, M34). `nothing` where not applicable (a profile
or performance entry, a front with no single crossing). Diagnostics only (M34).
"""
function front_position(run::NamedTuple, row::NamedTuple, settings::NamedTuple, values::AbstractDict)
    v = get(values[run.id], row.id, nothing)
    slope = v === nothing ? nothing : v.slope
    (run.script == "breakthrough" && row.extract.kind in (:value_at_tau, :tau_at_level)) ||
        return (; slope, distance = nothing, near = nothing)
    τ = row.extract.kind === :value_at_tau ? row.extract.τ : (v === nothing ? nothing : v.value)
    τ === nothing && return (; slope, distance = nothing, near = nothing)
    t = run.exit["t_s"]
    distances = Float64[]
    for front in settings.map
        (front.extract.kind === :front_width && front.extract.column == row.extract.column) || continue
        y = CCAM.exit_series(run.exit, run.p, front.extract.column)
        t_start = dimensional_time(front.extract.tau_start, run.p)
        c_1, c_2 = (CCAM.level_crossing(t, y, level, :only; t_start) for level in front.extract.levels)
        (c_1.t === nothing || c_2.t === nothing) && continue
        τ_1, τ_2 = dimensionless_time(c_1.t, run.p), dimensionless_time(c_2.t, run.p)
        w = abs(τ_2 - τ_1)
        iszero(w) || push!(distances, abs(τ - (τ_1 + τ_2) / 2) / w)
    end
    isempty(distances) && return (; slope, distance = nothing, near = nothing)
    distance = minimum(distances)
    return (; slope, distance, near = distance <= 1)
end

"""
    map_getter(values::AbstractDict) -> Function

`(run, id) -> value`: the usable value of map row `id` at `run` (`usable`), `nothing`
where it is excluded or missing, and `missing` where the row does not apply.
"""
map_getter(values::AbstractDict) = (run::NamedTuple, id::AbstractString) ->
haskey(values[run.id], id) ? usable(values[run.id][id]) : missing

"""
    map_same_steps(values::AbstractDict) -> Function

`(run, tighter, id) -> Bool`: whether the steps behind map row `id` at two runs of a
tolerance set are the same (`step_patterns` gives `same`).
"""
map_same_steps(values::AbstractDict) = (run::NamedTuple, tighter::NamedTuple, id::AbstractString) ->
step_patterns(run, values[run.id][id], tighter, values[tighter.id][id]) == "same"

"""
    map_across(rows::AbstractVector{<:NamedTuple}) -> Function

`(run, id) -> value`: the `run_values` entry of map row `id` of `rows` at `run`, read as if
the row were at the run's operating point (its output, cycle and other conditions as
given), or `missing` where it does not apply there even so: the observable of a solver floor
borrowed from a tolerance set at another operating point (D016, `solver_noise`).
"""
function map_across(rows::AbstractVector{<:NamedTuple})
    by_id = Dict(row.id => row for row in rows)
    return (run::NamedTuple, id::AbstractString) -> begin
        row = get(by_id, id, nothing)
        row === nothing && return missing
        shifted = (; row..., point = run.case_point)
        applies(shifted, run) || return missing
        run_values(run, NamedTuple[shifted])[id]
    end
end

"""
    bed_end_ids(run::NamedTuple) -> Vector{String}

The bed-end observables of a run with `bed_end_flows.csv`: per step and device of its
last cycle, `bed_end_b:<component>:<step>:<device>`, variant (b) minus the paper's amount
(M30 (iii)).
"""
function bed_end_ids(run::NamedTuple)
    flows = run.bed_end
    flows === nothing && return String[]
    cycle = maximum(parse.(Int, flows["cycle"]))
    rows = findall(c -> parse(Int, c) == cycle, flows["cycle"])
    return ["bed_end_b:$component:$(flows["step"][k]):$(flows["device"][k])" for k in rows for component in ("CO2", "N2")]
end

"""
    bed_end_getter() -> Function

`(run, id) -> value` for a bed-end observable of `bed_end_ids`: variant (b) minus the
paper's amount (mol) at the run's last bed-end cycle, `missing` where the run has no
such row.
"""
function bed_end_getter()
    return (run::NamedTuple, id::AbstractString) -> begin
        flows = get(run, :bed_end, nothing)
        flows === nothing && return missing
        _, component, step, device = split(id, ':')
        cycle = maximum(parse.(Int, flows["cycle"]))
        k = findfirst(j -> parse(Int, flows["cycle"][j]) == cycle && flows["step"][j] == step && flows["device"][j] == device, eachindex(flows["cycle"]))
        k === nothing && return missing
        parse(Float64, flows["n_$(component)_b_mol"][k]) - parse(Float64, flows["n_$(component)_paper_mol"][k])
    end
end

"""
    refinement_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict) -> Tuple{Vector{Vector{Any}}, Dict}

The rows of `refinement.csv` and the results by (sequence, id): every map row over every
`[[sequences]]` entry where at least three levels have it, then the bed-end observables
over every sequence (`[[sequences]]` and `[[bed_end_sequences]]`) whose runs all have
`bed_end_flows.csv`.
"""
function refinement_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict)
    rows, results = Vector{Any}[], Dict{Tuple{String, String}, NamedTuple}()
    getter = map_getter(values)
    same = map_same_steps(values)
    across = map_across(settings.map)
    for sequence in settings.sequences
        levels = [runs[id] for id in sequence.runs]
        length(levels) >= 3 || continue
        for row in settings.map
            noise = solver_noise(settings, runs, getter, sequence, row.id; same_steps = same, across)
            r = refinement_result(sequence, levels, getter, row.id, noise, settings.refinement)
            r === nothing && continue
            results[(sequence.name, row.id)] = r
            front = isempty(r.used) ? (; slope = nothing, distance = nothing, near = nothing) :
                front_position(first(r.used), row, settings, values)
            # W8b question 3: on the plain route an entry read at the D001 cycle is classified, never extrapolated.
            guard = row.cycle == "d001" && !isempty(r.used) && first(r.used).script == "cycle"
            push!(rows, refinement_row(sequence, row.id, row.unit, r; front, guard))
        end
    end
    bed_getter = bed_end_getter()
    for sequence in settings.bed_end_sequences
        isempty(sequence.runs) || check_sequence(sequence, [runs[id] for id in sequence.runs])
    end
    for sequence in [settings.sequences; settings.bed_end_sequences]
        levels = [runs[id] for id in sequence.runs]
        (length(levels) >= 3 && all(run -> get(run, :bed_end, nothing) !== nothing, levels)) || continue
        for id in bed_end_ids(last(levels))
            noise = solver_noise(settings, runs, (run, i) -> (v = bed_getter(run, i); v === missing ? nothing : v), sequence, id)
            r = refinement_result(sequence, levels, bed_getter, id, noise, settings.refinement)
            r === nothing && continue
            results[(sequence.name, id)] = r
            push!(rows, refinement_row(sequence, id, "mol", r))
        end
    end
    return rows, results
end

"""
    route_of(run::NamedTuple) -> String

`breakthrough`, `plain` (cycle.jl) or `newton` (css_cycle.jl).
"""
route_of(run::NamedTuple) = run.script == "breakthrough" ? "breakthrough" : (run.script == "cycle" ? "plain" : "newton")

"""
    css_distance(settings::NamedTuple, runs::AbstractDict, values::AbstractDict, run::NamedTuple, row::NamedTuple) -> Union{Nothing, NamedTuple}

The distance of the plain `run` from its cyclic steady state for the performance map
`row` (W7 question 4; W8b question 4): `iteration_error` over its per-cycle values ending
at its last cycle, with `last_cycles` ratios, and the route difference to a Newton twin
(`[[newton_plain]]`) where there is one. `nothing` for a row with no per-cycle values (a
profile, read only at kept cycles) or a run with too few cycles.
"""
function css_distance(settings::NamedTuple, runs::AbstractDict, values::AbstractDict, run::NamedTuple, row::NamedTuple)
    (run.script == "cycle" && row.source == "performance" && row.cycle == "last" && applies(row, run)) || return nothing
    window = settings.last_cycles
    first_cycle = run.last_cycle - window - 1
    first_cycle >= 1 || return nothing
    φ = Float64[]
    for c in first_cycle:run.last_cycle
        v = only(cycle_observables(run.performance, run.profiles, run.p, [row.extract], c)).value
        v === nothing && return nothing
        push!(φ, v)
    end
    estimate = iteration_error(φ; window)
    t = twin_route_difference(settings, runs, values, run, row)
    return (; estimate..., cycle = run.last_cycle, window, twin = t === nothing ? nothing : t.twin, route = t === nothing ? nothing : t.route)
end

"""
    css_distance_rows(settings::NamedTuple, runs::AbstractDict, ordered::AbstractVector{<:NamedTuple}, values::AbstractDict) -> Vector{Vector{Any}}

The rows of `css_distance.csv`: every plain run and performance row with a
`css_distance`.
"""
function css_distance_rows(settings::NamedTuple, runs::AbstractDict, ordered::AbstractVector{<:NamedTuple}, values::AbstractDict)
    rows = Vector{Any}[]
    for run in ordered, row in settings.map
        d = css_distance(settings, runs, values, run, row)
        d === nothing && continue
        note = d.δ_iter === nothing ? "a ratio is undefined or lambda_ave is 1: no estimate (celik2008 A1-A3)" : ""
        push!(rows, Any[run.id, row.id, d.cycle, d.window, join_list(d.λ), d.λ_ave, d.ε_iter, d.δ_iter, d.twin, d.route, note])
    end
    return rows
end

"""
    twin_route_difference(settings::NamedTuple, runs::AbstractDict, values::AbstractDict, run::NamedTuple, row::NamedTuple) -> Union{Nothing, NamedTuple}

The route difference of the plain `run` for map `row`: its Newton twin's (`[[newton_plain]]`)
value minus the plain run's value at its last cycle, for any row the two runs read
(performance or profile), in the row's unit, with `twin`, the twin's run id; `route` is
`nothing` where either value is missing. `nothing` where the run has no twin (W8b P2 (b),
question 4; D017).
"""
function twin_route_difference(settings::NamedTuple, runs::AbstractDict, values::AbstractDict, run::NamedTuple, row::NamedTuple)
    twin = findfirst(pair -> pair.plain == run.id, settings.pairs)
    twin === nothing && return nothing
    newton = runs[settings.pairs[twin].newton]
    v = haskey(values[newton.id], row.id) ? usable(values[newton.id][row.id]) : nothing
    last_value = haskey(values[run.id], row.id) ? value_of(run_values(run, NamedTuple[row]; cycle = run.last_cycle), row.id) : nothing
    return (; twin = newton.id, route = difference(v, last_value))
end

"""
    plain_css_error(settings::NamedTuple, runs::AbstractDict, values::AbstractDict, run::NamedTuple, row::NamedTuple) -> NamedTuple

The distance of a plain run from its cyclic steady state for map `row`, as it enters the
bar (W8b questions 3, 4): the route difference to its Newton twin where there is one,
else |δ_iter| at its last cycle, labelled the estimate; `value = nothing` where neither
exists (a profile row without a twin), or where the twin was read at a converged fallback
cycle (P1), with `missing_name`, the name the bar gives the missing part.
"""
function plain_css_error(settings::NamedTuple, runs::AbstractDict, values::AbstractDict, run::NamedTuple, row::NamedTuple)
    t = twin_route_difference(settings, runs, values, run, row)
    if t !== nothing
        # P1: a twin read at a converged fallback cycle is not at the steady state (D010).
        at_fallback(runs[t.twin]) &&
            return (; value = nothing, source = "twin $(t.twin) read at a fallback cycle", missing_name = "css (twin at fallback cycle)")
        t.route === nothing || return (; value = abs(t.route), source = "route difference to $(t.twin)", missing_name = "css")
    end
    d = css_distance(settings, runs, values, run, row)
    (d === nothing || d.δ_iter === nothing) && return (; value = nothing, source = "not measured: lower bound only (no twin, no per-cycle values)", missing_name = "css")
    return (; value = d.δ_iter, source = "delta_iter at cycle $(d.cycle) (estimate)", missing_name = "css")
end

"""
    combination_levels(settings::NamedTuple, runs::AbstractDict, c::NamedTuple) -> NamedTuple

The runs of `[[combined]]` entry `c`: the time sequence's runs, followed, where `c` has a
fine time set (`time_fine`, D018; three runs, or four, T6-11), by that set's runs finer than the shared run (`fine`,
the set, else `nothing`), all coarse to fine; and the space sequence's runs coarse to fine
up to the one at the time sequence's N, the shared point (W8b question 1: BN's triple
ending at 800); an `ArgumentError` if the finest run of the time sequence is not a level
of the space sequence.
"""
function combination_levels(settings::NamedTuple, runs::AbstractDict, c::NamedTuple)
    space = only(filter(s -> s.name == c.space, settings.sequences))
    time = only(filter(s -> s.name == c.time, settings.sequences))
    time_fine = get(c, :time_fine, nothing)
    fine = time_fine === nothing ? nothing : only(filter(s -> s.name == time_fine, settings.sequences))
    shared = last(time.runs)
    k = findfirst(==(shared), space.runs)
    k === nothing && throw(ArgumentError("combined $(c.name): the finest run $shared of $(time.name) is not a level of $(space.name)"))
    time_ids = fine === nothing ? time.runs : [time.runs; fine.runs[2:end]]
    return (;
        space, time, fine, space_runs = [runs[id] for id in space.runs[1:k]], time_runs = [runs[id] for id in time_ids],
        shared = runs[shared],
    )
end

"""
    pair_label(ncells::Integer, max_dt::Real) -> String

The label `(N; max_dt s)` of a grid and step pair (a semicolon, since the outputs are
read by splitting on commas).
"""
pair_label(ncells::Integer, max_dt::Real) = "($ncells; $max_dt s)"

"""
    find_pair_run(ordered::AbstractVector{<:NamedTuple}, shared::NamedTuple, ncells::Integer, max_dt::Real) -> Union{Nothing, NamedTuple}

A run with the script, point, nonlinear tolerance and route settings of `shared` at N =
`ncells` and `max_dt` (s), or `nothing`.
"""
function find_pair_run(ordered::AbstractVector{<:NamedTuple}, shared::NamedTuple, ncells::Integer, max_dt::Real)
    k = findfirst(ordered) do run
        run.script == shared.script && run.point == shared.point && run.nonlinear_tolerance == shared.nonlinear_tolerance &&
            run.route == shared.route && run.css_tol == shared.css_tol && run.ncells == ncells && run.max_dt == max_dt
    end
    return k === nothing ? nothing : ordered[k]
end

"""
    d001_parts(settings::NamedTuple, runs::AbstractDict, values::AbstractDict, newton::NamedTuple, row::NamedTuple) -> NamedTuple

For an entry read at the D001 cycle and the Newton run `newton`, the plain-route parts of
its bar (W8b question 3): the D001 offset |f(D001 cycle) - f(Newton)| and |δ_iter| at
the last plain cycle, from the plain twin of `newton` in `[[newton_plain]]`; `nothing`
each without a twin or a value.
"""
function d001_parts(settings::NamedTuple, runs::AbstractDict, values::AbstractDict, newton::NamedTuple, row::NamedTuple)
    twin = findfirst(pair -> pair.newton == newton.id, settings.pairs)
    twin === nothing && return (; offset = nothing, delta = nothing)
    plain = runs[settings.pairs[twin].plain]
    plain.d001_cycle === nothing && return (; offset = nothing, delta = nothing)
    v_d001 = value_of(run_values(plain, NamedTuple[row]; cycle = plain.d001_cycle), row.id)
    v_newton = haskey(values[newton.id], row.id) ? usable(values[newton.id][row.id]) : nothing
    offset = difference(v_d001, v_newton)
    last_row = (; row..., cycle = "last")
    d = css_distance(settings, runs, values, plain, last_row)
    return (; offset = offset === nothing ? nothing : abs(offset), delta = (d === nothing || d.δ_iter === nothing) ? nothing : d.δ_iter)
end

# W8b question 3: no extrapolation of an entry read at the D001 cycle on the plain route.
const D001_PLAIN_NOTE = "read at the D001 cycle on the plain route: never extrapolated (W8b question 3); its budget is the Newton combination's plain row"

# Open decision 24: cut levels change no target. With a fine time set (D018, item 27) the
# time triple is the set's.
const CUT_TRIPLE_NOTE = "a level of the time triple was cut: τ at the upper end of its interval, the combined error gated on the class there; the bracket in refinement.csv is a diagnostic (open decision 24)"

# Open decision 22: the two corner residuals use different τ; only without a fine time set
# (D018, item 29).
const CORNER_TAU_NOTE = "corner residual at the τ of the time sequence's run on the shared grid (open decision 18); corners.csv uses the corner run's own τ (open decision 22)"

"""
    fallback_part(run::Union{Nothing, NamedTuple}) -> Vector{Pair{String, Any}}

The bar part a Newton level read at a converged fallback cycle lacks (D010,
`FALLBACK_NOTE`): its distance from the cyclic steady state is not measured, so under
P1 (decided 2026-12-11) it is named `css (fallback cycle)`; empty for any other run.
"""
fallback_part(run::Union{Nothing, NamedTuple}) =
    (run !== nothing && at_fallback(run)) ? Pair{String, Any}["css (fallback cycle)" => nothing] : Pair{String, Any}[]

"""
    at_fallback(run::NamedTuple) -> Bool

Whether `run` is a Newton run read at a converged fallback cycle (question 14 (b); D010).
"""
at_fallback(run::NamedTuple) = run.script == "css_cycle" && run.newton.fallback == "converged"

"""
    triple_fallback_part(results::AbstractVector) -> Vector{Pair{String, Any}}

The bar part missing when a level of the fine triple of any `refinement_result` in
`results` (`nothing` entries skipped) was read at a converged fallback cycle (P1): the
limit and errors rest on it, so the distance from the cyclic steady state is not
measured, named `css (fallback level in fine triple)`; empty otherwise.
"""
function triple_fallback_part(results::AbstractVector)
    for r in results
        r === nothing && continue
        any(at_fallback, r.used[1:min(3, length(r.used))]) &&
            return Pair{String, Any}["css (fallback level in fine triple)" => nothing]
    end
    return Pair{String, Any}[]
end

"""
    time_level_fallback_part(run::NamedTuple, fine::NamedTuple) -> Vector{Pair{String, Any}}

The bar part missing in the column of the time level `run` when it is not a run of the
fine time set `fine` (a `[[sequences]]` entry, D018) and was read at a converged fallback
cycle (P1, item 28): its value enters the measured time error of every pair at its
`max_dt`, and its distance from the cyclic steady state is not measured, so the part is
named `css (fallback level in time error)`; empty otherwise.
"""
time_level_fallback_part(run::NamedTuple, fine::NamedTuple) =
    (!(run.id in fine.runs) && at_fallback(run)) ? Pair{String, Any}["css (fallback level in time error)" => nothing] : Pair{String, Any}[]

"""
    fine_time_set(settings::NamedTuple, time::AbstractString) -> Union{Nothing, NamedTuple}

The fine time set (the `[[sequences]]` entry named by `time_fine`, D018) of the
`[[combined]]` entries whose `time` is the sequence named `time`, or `nothing` if there is
none; `check_refinement_names` makes it the same for every such entry (item 25).
"""
function fine_time_set(settings::NamedTuple, time::AbstractString)
    k = findfirst(c -> c.time == time && get(c, :time_fine, nothing) !== nothing, settings.combined)
    k === nothing && return nothing
    return only(filter(s -> s.name == settings.combined[k].time_fine, settings.sequences))
end

"""
    target_bar(es::Union{Nothing, Real}, et::Union{Nothing, Real}, parts::AbstractVector{<:Pair}) -> NamedTuple

The bar of a target row: `numerical_error_bar` of the space and time errors `es`, `et`
at the pair and the iterative error, the sum of the measured `parts` (`name => value`,
value `nothing` where not measured, each a magnitude). `bar` is the sum over the measured
parts and `missing_parts` the names of the others: with any missing, `bar` is a lower
bound and the row is incomplete (P1, decided 2026-12-11). `nothing` without `et`.

Ref: [eca2019, Eq. (4); Sec. 5.12; U4]
"""
function target_bar(es::Union{Nothing, Real}, et::Union{Nothing, Real}, parts::AbstractVector{<:Pair})
    et === nothing && return (; bar = nothing, missing_parts = "")
    measured = sum((last(part) for part in parts if last(part) !== nothing); init = 0.0)
    missing_parts = join([first(part) for part in parts if last(part) === nothing], " ")
    return (; bar = numerical_error_bar(something(es, 0.0), et, measured), missing_parts)
end

"""
    third_status(bar::NamedTuple, atol::Real) -> Any

The `within_atol_over_3` field of a target row: `nothing` without a bar, `"incomplete"`
where a part of the bar was not measured (never `true` on a lower bound), else whether
the bar is at most atol/3.
"""
third_status(bar::NamedTuple, atol::Real) =
    bar.bar === nothing ? nothing : (!isempty(bar.missing_parts) ? "incomplete" : bar.bar <= atol / 3)

"""
    smallest_complete(labels::AbstractVector{<:AbstractString}, bars::AbstractVector{<:NamedTuple}, order::AbstractVector{<:Integer}, atol::Real) -> Union{Nothing, NamedTuple}

`one_third_check` over the complete bars (no missing part) in `order`, or `nothing` if
there are none: no pass is claimed on an incomplete bar.
"""
function smallest_complete(labels::AbstractVector{<:AbstractString}, bars::AbstractVector{<:NamedTuple}, order::AbstractVector{<:Integer}, atol::Real)
    checked = [k for k in order if bars[k].bar !== nothing && isempty(bars[k].missing_parts)]
    isempty(checked) && return nothing
    return one_third_check(labels[checked], [bars[k].bar for k in checked], atol)
end

"""
    fixed_n_time_source(settings::NamedTuple, runs::AbstractDict, row::NamedTuple, results::AbstractDict; route::AbstractString) -> Union{Nothing, NamedTuple}

The time sequence that gives a fixed-N entry `row` its time error (X1 plan Sec. 2.4,
default 23): a `max_dt` sequence whose runs are at the entry's N and where the entry has a
refinement, on the entry's `route`, `borrowed = false`; else (F4 (b)) the nearest in N, among BT200, C30 and the
CT sequences of the entry's route, that refines the limit observable read the same way
(same source, kind, column, point, cycle and step or Z or τ, class `limit`) on the
entry's `route` (`route_of` its runs), labelled
`borrowed = true` with that observable's id. The choice of the matching limit observable
is open for decision (plan Sec. 3).
"""
function fixed_n_time_source(settings::NamedTuple, runs::AbstractDict, row::NamedTuple, results::AbstractDict; route::AbstractString)
    for sequence in settings.sequences
        (sequence.variable == "max_dt" && route_of(runs[last(sequence.runs)]) == route) || continue
        r = get(results, (sequence.name, row.id), nothing)
        r === nothing || return (; sequence, result = r, borrowed = false, id = row.id)
    end
    strip_extract = (x::NamedTuple) -> Base.structdiff(x, (; id = nothing))
    matches = [
        other for other in settings.map if other.class == "limit" && other.source == row.source && other.point == row.point &&
            other.cycle == row.cycle && strip_extract(other.extract) == strip_extract(row.extract)
    ]
    isempty(matches) && return nothing
    candidates = NamedTuple[]
    for sequence in settings.sequences
        (sequence.variable == "max_dt" && sequence.name in ("BT200", "C30", "CT_plain", "CT_newton", "CT")) || continue
        route_of(runs[last(sequence.runs)]) == route || continue
        r = get(results, (sequence.name, first(matches).id), nothing)
        r === nothing && continue
        push!(candidates, (; sequence, result = r, borrowed = true, id = first(matches).id, ncells = runs[last(sequence.runs)].ncells))
    end
    isempty(candidates) && return nothing
    return candidates[argmin([abs(c.ncells - row.ncells) for c in candidates])]
end

"""
    target_rows(settings::NamedTuple, runs::AbstractDict, ordered::AbstractVector{<:NamedTuple}, values::AbstractDict, results::AbstractDict) -> Tuple{Vector{Vector{Any}}, Vector{Vector{Any}}}

The rows of `targets.csv` and of `corners.csv` (W8b questions 1-4; X1 plan Secs. 2.4,
2.5, 2.7):
- for each `[[combined]]` entry and map row with an atol whose class is a grid-converged
  limit: the two-variable error (`two_variable_error`) of its space study (on
  `combination_levels`) and time study at every pair of their levels where the row is
  read (`pair_error`), with the solver part and, on the plain route, the distance to the
  cyclic steady state (`plain_css_error`) as the iterative error. On the Newton route an
  entry read at the D001 cycle gets a second row, `route = plain`, adding the D001 offset
  and |δ_iter| at the last plain cycle of the Newton run's plain twin (W8b question 3);
- with a fine time set (`time_fine`, D018): the space and fine studies gate (F2), the
  shared point is the set's level 3, the time error at each coarse and fine step is
  measured, φ(h1, τ_j) - φ_ox (F1, `measured_pair_error`; none, with a note, where that
  value is excluded), the fine triple sets `outside_fine_triples`, the cut note and the
  fallback-triple part, and a coarse level read at a converged fallback cycle leaves its
  column incomplete (`time_level_fallback_part`, item 28);
- for each fixed-N row: the time error at its N (`fixed_n_time_source`; a borrowed
  sequence with a fine time set measures it against that set's limit, gated on its
  class, F3; a source level outside the set read at a converged fallback cycle leaves
  the row incomplete, item 28), no space error, the solver part and, at a plain run, its distance to the
  cyclic steady state (F4);
- a part that was not measured leaves the bar a lower bound, named in `missing_parts`,
  `within_atol_over_3 = "incomplete"`, and out of the one-third check (P1);
- then each corner against the combination whose shared run is its finest run, or with
  a note when no combination has it (with a fine time set, by the time error measured at
  its `max_dt`, item 29); a different Newton `tol` is noted.
"""
function target_rows(settings::NamedTuple, runs::AbstractDict, ordered::AbstractVector{<:NamedTuple}, values::AbstractDict, results::AbstractDict)
    rows, corner_rows = Vector{Any}[], Vector{Any}[]
    refinement = settings.refinement
    refinement === nothing && return rows, corner_rows
    getter = map_getter(values)
    same = map_same_steps(values)
    across = map_across(settings.map)
    two_by = Dict{Tuple{String, String}, NamedTuple}()
    guarded = NamedTuple[]
    for c in settings.combined
        levels = combination_levels(settings, runs, c)
        route = route_of(levels.shared)
        space_seq = (; levels.space..., runs = [run.id for run in levels.space_runs])
        τ_shared = level_measure(levels.shared, "max_dt").h
        for row in settings.map
            (row.atol === nothing || row.class != "limit" || !haskey(values[levels.shared.id], row.id)) && continue
            space_noise = solver_noise(settings, runs, getter, space_seq, row.id; same_steps = same, across)
            space = refinement_result(space_seq, levels.space_runs, getter, row.id, space_noise, refinement)
            time = get(results, (levels.time.name, row.id), nothing)
            fine = levels.fine === nothing ? nothing : get(results, (levels.fine.name, row.id), nothing)
            # W8b question 3: an entry read at the D001 cycle is never extrapolated on the plain route,
            # neither here nor at a corner (two_by is stored after this guard).
            if route == "plain" && row.cycle == "d001"
                push!(
                    rows, Any[
                        c.name, route, row.id, row.unit, row.class, row.atol, nothing, nothing, nothing, nothing, nothing, nothing,
                        nothing, nothing, nothing, nothing, "", nothing, nothing, nothing, "", nothing, nothing, nothing, nothing,
                        nothing, nothing, D001_PLAIN_NOTE,
                    ],
                )
                push!(guarded, (; shared = levels.shared.id, combined = c.name, id = row.id))
                continue
            end
            class_of = (r::Union{Nothing, NamedTuple}) -> r === nothing ? "missing" : string(r.class)
            if levels.fine === nothing
                ok = space !== nothing && time !== nothing && space.result !== nothing && time.result !== nothing &&
                    space.class == :resolved && time.class == :resolved
                two = ok ? two_variable_error(; space = space.result, time = time.result) : nothing
                # The study whose fine triple sets outside_fine_triples, the cut note and the fallback-triple rule.
                triple_study = time
                pair_note = ok ? "" : "no combined error: space study $(class_of(space)), time study $(class_of(time))"
            else
                # D018 (F2): the space and fine studies gate; the coarse study's class does not.
                k = fine === nothing ? nothing : findfirst(run -> run.id == levels.shared.id, fine.used)
                ok = space !== nothing && fine !== nothing && space.result !== nothing && fine.result !== nothing &&
                    space.class == :resolved && fine.class == :resolved && k !== nothing
                two = ok ? two_variable_error(; space = space.result, time = fine.result, shared_level = k) : nothing
                triple_study = fine
                pair_note = ok ? "time limit and order from $(levels.fine.name) (D018)" :
                    "no combined error: space study $(class_of(space)), fine time study $(levels.fine.name) $(class_of(fine)) (D018)"
            end
            # D018 (F1): the time error measured at each time level on the shared grid, φ(h1, τ_j) - φ_ox.
            time_errors = nothing
            if ok && levels.fine !== nothing
                measured = (t::NamedTuple) -> t.id == levels.shared.id ? two.e_time : measured_time_error(getter(t, row.id), two.φ_ox)
                time_errors = Dict(t.max_dt => (; run = t, et = measured(t)) for t in levels.time_runs if haskey(values[t.id], row.id))
            end
            ok && (two_by[(c.name, row.id)] = (; two, levels, time_errors))
            triple_parts = triple_fallback_part([space, triple_study])
            cut_note = (triple_study !== nothing && any(m -> m.cut, triple_study.measures[1:min(3, length(triple_study.measures))])) ? CUT_TRIPLE_NOTE : ""
            space_triple = space === nothing ? Int[] : [run.ncells for run in space.used[1:min(3, length(space.used))]]
            time_triple = triple_study === nothing ? Float64[] : [run.max_dt for run in triple_study.used[1:min(3, length(triple_study.used))]]
            # Pairs only at levels where the row is read (a near-feed profile point needs N ≥ its min_ncells).
            pairs = [(s, t) for s in levels.space_runs for t in levels.time_runs if haskey(values[s.id], row.id) && haskey(values[t.id], row.id)]
            routes = (route == "newton" && row.cycle == "d001") ? ("newton", "plain") : (route,)
            for row_route in routes
                entries = NamedTuple[]
                for (s, t) in pairs
                    ncells, max_dt = s.ncells, t.max_dt
                    # The combination's own levels first: another sequence may hold a run with the same settings.
                    run = something(
                        find_pair_run([levels.space_runs; levels.time_runs], levels.shared, ncells, max_dt),
                        find_pair_run(ordered, levels.shared, ncells, max_dt), Some(nothing),
                    )
                    outside = !(ncells in space_triple) || !(max_dt in time_triple)
                    note = pair_note
                    e, es, et = nothing, nothing, nothing
                    if ok && time_errors === nothing
                        rh, rτ = levels.shared.ncells / ncells, level_measure(t, "max_dt").h / τ_shared
                        e = pair_error(two, rh, rτ)
                        es, et = two.e_space * rh^two.p_x, two.e_time * rτ^two.p_t
                    elseif ok
                        rh = levels.shared.ncells / ncells
                        es, et = two.e_space * rh^two.p_x, time_errors[max_dt].et
                        if et === nothing
                            note = join_notes(note, "no time error at $max_dt s: $(excluded_note(values[t.id][row.id], t.id))")
                        else
                            e = measured_pair_error(two, rh, et)
                        end
                    end
                    parts = Pair{String, Any}["solver" => space_noise.noise]
                    css, d001 = (; value = nothing, source = ""), (; offset = nothing, delta = nothing)
                    if route == "plain"
                        css = run === nothing ? (; value = nothing, source = "no run at this pair") : plain_css_error(settings, runs, values, run, row)
                        push!(parts, (css.value === nothing ? get(css, :missing_name, "css") : "css") => css.value)
                    elseif row_route == "plain"
                        d001 = run === nothing ? d001 : d001_parts(settings, runs, values, run, row)
                        push!(parts, "d001_offset" => d001.offset, "delta_iter" => d001.delta)
                    end
                    route == "newton" && append!(parts, fallback_part(run))
                    append!(parts, triple_parts)
                    levels.fine === nothing || append!(parts, time_level_fallback_part(t, levels.fine))
                    bar = target_bar(es, et, parts)
                    push!(entries, (; ncells, max_dt, run, outside, e, es, et, solver = space_noise.noise, css, d001, bar, note))
                end
                labels = [pair_label(x.ncells, x.max_dt) for x in entries]
                order = sortperm(collect(eachindex(entries)); by = k -> (entries[k].ncells / entries[k].max_dt, entries[k].ncells))
                third = smallest_complete(labels, [x.bar for x in entries], order, row.atol)
                for x in entries
                    corner_value = x.run === nothing ? nothing : usable(values[x.run.id][row.id])
                    is_corner = x.run !== nothing && any(corner -> corner.run == x.run.id, settings.corners)
                    residual = (is_corner && x.e !== nothing && corner_value !== nothing) ? corner_value - (two.φ_o + x.e.e_d) : nothing
                    note = join_notes(
                        x.note, isempty(x.bar.missing_parts) ? "" : "lower bound: $(x.bar.missing_parts) not measured (P1)",
                        (is_corner && levels.fine === nothing) ? CORNER_TAU_NOTE : "", cut_note,
                    )
                    push!(
                        rows, Any[
                            c.name, row_route, row.id, row.unit, row.class, row.atol, x.ncells, x.max_dt, x.run === nothing ? nothing : x.run.id,
                            x.outside, x.es, x.et, x.e === nothing ? nothing : x.e.e_d, x.e === nothing ? nothing : x.e.bar, x.solver,
                            x.css.value, x.css.source, x.d001.offset, x.d001.delta, x.bar.bar, x.bar.missing_parts,
                            third_status(x.bar, row.atol), third === nothing ? nothing : third.pair, third === nothing ? nothing : third.met,
                            is_corner ? x.run.id : nothing, is_corner ? corner_value : nothing, residual, note,
                        ],
                    )
                end
            end
        end
    end
    # Fixed-N entries: the time error at their N, no space error (X1 plan Sec. 2.4, default 23; F4),
    # one set of rows per route on which the entry is read (W8b question 3).
    for row in settings.map
        (row.class == "fixed_n" && row.atol !== nothing) || continue
        readers = [run for run in ordered if haskey(values[run.id], row.id)]
        for route in unique(route_of.(readers))
            at_n = filter(run -> route_of(run) == route, readers)
            source = fixed_n_time_source(settings, runs, row, results; route)
            entries = NamedTuple[]
            if source === nothing
                for run in at_n
                    bar = target_bar(nothing, nothing, Pair{String, Any}[])
                    push!(entries, (; run, max_dt = run.max_dt, et = nothing, outside = false, noise = nothing, css = (; value = nothing, source = ""), bar, note = "no time sequence at or near its N"))
                end
            else
                r, x = source.result, source.result.result
                label = source.borrowed ? "borrowed from $(source.sequence.name) ($(source.id))" : "fixed N: no space error"
                # D018 (F3): a borrowed time sequence with a fine time set measures e_time against that set's limit.
                fine_set = source.borrowed ? fine_time_set(settings, source.sequence.name) : nothing
                levels_et = NamedTuple[]
                if fine_set === nothing
                    for (k, level) in enumerate(r.used)
                        et = (x === nothing || x.class != :resolved) ? nothing : x.e_d[k]
                        note = et === nothing ? "no time error: $(r.class)" : label
                        push!(levels_et, (; level, et, note, outside = k > 3, parts = triple_fallback_part([r])))
                    end
                else
                    f = get(results, (fine_set.name, source.id), nothing)
                    φ_ox = (f !== nothing && f.result !== nothing && f.class == :resolved) ? f.result.φ_o : nothing
                    fine_triple = f === nothing ? Float64[] : [run.max_dt for run in f.used[1:min(3, length(f.used))]]
                    for id in reverse(source.sequence.runs)
                        level = runs[id]
                        v = getter(level, source.id)
                        v === missing && continue
                        et = φ_ox === nothing ? nothing : measured_time_error(v, φ_ox)
                        note = if φ_ox === nothing
                            "no time error: fine time set $(fine_set.name) $(f === nothing ? "missing" : f.class) (D018)"
                        elseif et === nothing
                            "no time error at $(level.max_dt) s: $(excluded_note(values[level.id][source.id], level.id))"
                        else
                            join_notes(label, "time limit from $(fine_set.name) (D018)")
                        end
                        parts = [triple_fallback_part([f]); time_level_fallback_part(level, fine_set)]
                        push!(levels_et, (; level, et, note, outside = !(level.max_dt in fine_triple), parts))
                    end
                end
                for (; level, et, note, outside, parts) in levels_et
                    # The source sequence's own level first (open decision 23), else the run at the entry's N
                    # matching the level as find_pair_run does (route settings, tolerances).
                    j = findfirst(at_n) do rr
                        rr.max_dt == level.max_dt && rr.ncells == row.ncells && rr.nonlinear_tolerance == level.nonlinear_tolerance &&
                            rr.css_tol == level.css_tol && rr.route == level.route && rr.script == level.script
                    end
                    run = any(rr -> rr.id == level.id, at_n) ? level : (j === nothing ? nothing : at_n[j])
                    bar_parts = Pair{String, Any}["solver" => r.noise.noise]
                    css = (; value = nothing, source = "")
                    if route == "plain"
                        css = run === nothing ? (; value = nothing, source = "no run at this pair") : plain_css_error(settings, runs, values, run, row)
                        push!(bar_parts, (css.value === nothing ? get(css, :missing_name, "css") : "css") => css.value)
                    elseif route == "newton"
                        append!(bar_parts, fallback_part(run))
                    end
                    append!(bar_parts, parts)
                    bar = target_bar(nothing, et, bar_parts)
                    push!(entries, (; run, max_dt = level.max_dt, et, outside, noise = r.noise.noise, css, bar, note))
                end
            end
            labels = [pair_label(row.ncells, x.max_dt) for x in entries]
            order = sortperm(collect(eachindex(entries)); by = k -> (row.ncells / entries[k].max_dt, row.ncells))
            third = smallest_complete(labels, [x.bar for x in entries], order, row.atol)
            name = source === nothing ? "" : source.sequence.name
            for x in entries
                note = join_notes(x.note, isempty(x.bar.missing_parts) ? "" : "lower bound: $(x.bar.missing_parts) not measured (P1)")
                push!(
                    rows, Any[
                        name, route, row.id, row.unit, row.class, row.atol, row.ncells, x.max_dt, x.run === nothing ? nothing : x.run.id,
                        x.outside, nothing, x.et, x.et, x.et === nothing ? nothing : abs(x.et), x.noise, x.css.value, x.css.source,
                        nothing, nothing, x.bar.bar, x.bar.missing_parts, third_status(x.bar, row.atol),
                        third === nothing ? nothing : third.pair, third === nothing ? nothing : third.met, nothing, nothing, nothing, note,
                    ],
                )
            end
        end
    end
    for corner in settings.corners
        isempty(corner.run) && continue
        run, finest = runs[corner.run], runs[corner.finest]
        tol_note = run.css_tol == finest.css_tol ? "" : "Newton tol differs: $(run.css_tol) for $(run.id), $(finest.css_tol) for $(finest.id)"
        matched = [(key, entry) for (key, entry) in two_by if entry.levels.shared.id == corner.finest]
        for g in guarded
            g.shared == corner.finest || continue
            push!(
                corner_rows, Any[
                    corner.name, corner.label, run.id, corner.finest, g.combined, g.id, run.ncells, run.max_dt, nothing, nothing,
                    nothing, nothing, nothing, join_notes(D001_PLAIN_NOTE, tol_note),
                ],
            )
        end
        if isempty(matched) && !any(g -> g.shared == corner.finest, guarded)
            push!(
                corner_rows, Any[
                    corner.name, corner.label, run.id, corner.finest, nothing, nothing, run.ncells, run.max_dt, nothing, nothing,
                    nothing, nothing, nothing, join_notes("no combination has $(corner.finest) as its shared run: no prediction", tol_note),
                ],
            )
            continue
        end
        for ((name, id), entry) in matched
            haskey(values[run.id], id) || continue
            value = usable(values[run.id][id])
            rh = entry.levels.shared.ncells / run.ncells
            if entry.time_errors === nothing
                rτ = level_measure(run, "max_dt").h / level_measure(entry.levels.shared, "max_dt").h
                e = pair_error(entry.two, rh, rτ)
                prediction_note = "prediction at the corner run's own τ; targets.csv uses the time sequence's τ at that max_dt (open decision 22)"
            else
                # D018 (item 29): the measured time error at the corner's max_dt, as in targets.csv.
                level = get(entry.time_errors, run.max_dt, nothing)
                e = (level === nothing || level.et === nothing) ? nothing : measured_pair_error(entry.two, rh, level.et)
                prediction_note = if level === nothing
                    "no time level at $(run.max_dt) s in $(entry.levels.time.name) or $(entry.levels.fine.name): no prediction (D018)"
                elseif level.et === nothing
                    "no time error at $(run.max_dt) s: $(excluded_note(values[level.run.id][id], level.run.id)); no prediction (D018)"
                else
                    "prediction with the time error measured at $(run.max_dt) s, time limit and order from $(entry.levels.fine.name) (D018)"
                end
            end
            predicted = e === nothing ? nothing : entry.two.φ_o + e.e_d
            space_triple = [r.ncells for r in entry.levels.space_runs[max(1, end - 2):end]]
            time_triple = [r.max_dt for r in entry.levels.time_runs[max(1, end - 2):end]]
            outside = !(run.ncells in space_triple) || !(run.max_dt in time_triple)
            push!(
                corner_rows, Any[
                    corner.name, corner.label, run.id, corner.finest, name, id, run.ncells, run.max_dt, value, predicted,
                    difference(value, predicted), e === nothing ? nothing : e.bar, outside,
                    join_notes(value === nothing ? excluded_note(values[run.id][id], run.id) : "", tol_note, prediction_note),
                ],
            )
        end
    end
    sort!(corner_rows; by = row -> (row[1], something(row[6], "")))
    return rows, corner_rows
end

"""
    iterative_error_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict, results::AbstractDict) -> Vector{Vector{Any}}

The rows of `iterative_error_check.csv` (celik2008 Sec. 8.1, U3): for each resolved
refinement of a map row, the solver part of its noise floor against e_ext^21/10 on the
finest level, and on a plain sequence the distance of its finest run from the cyclic
steady state: where the run has a Newton twin not read at a fallback cycle, the route
difference with the verdict and |δ_iter| of celik2008 Eq. (A3) beside it with none (W8b P2
(b); D017); otherwise |δ_iter| with the verdict.
"""
function iterative_error_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict, results::AbstractDict)
    rows = Vector{Any}[]
    by_id = Dict(row.id => row for row in settings.map)
    for ((name, id), r) in sort!(collect(results); by = first)
        (r.result !== nothing && r.class == :resolved && haskey(by_id, id)) || continue
        φ1, e_ext = first(r.values), r.result.e_ext
        # (part, δ, verdict?, note): the verdict on the solver part, and on the route difference where a
        # Newton twin not at a fallback cycle exists, else on Eq. (A3)'s δ_iter (W8b P2 (b); D017).
        parts = Any[("solver", r.noise.noise, true, r.noise.note)]
        finest = first(r.used)
        if finest.script == "cycle"
            d = css_distance(settings, runs, values, finest, by_id[id])
            t = twin_route_difference(settings, runs, values, finest, by_id[id])
            twin_decides = false
            if t !== nothing && t.route !== nothing
                twin_decides = !at_fallback(runs[t.twin])
                note = twin_decides ? "route difference to $(t.twin) (W8b P2 (b): the verdict where a Newton twin exists)" :
                    "twin $(t.twin) read at a fallback cycle: no verdict"
                push!(parts, ("css_route_difference", abs(t.route), twin_decides, note))
            end
            δ = (d === nothing || d.δ_iter === nothing) ? nothing : d.δ_iter
            note = δ === nothing ? "no per-cycle estimate (celik2008 A1-A3)" : "celik2008 Eq. (A3) at cycle $(d.cycle)"
            twin_decides && (note = join_notes(note, "no verdict: the route difference decides (W8b P2 (b))"))
            push!(parts, ("css_delta_iter", δ, !twin_decides, note))
        end
        for (part, δ, verdict, note) in parts
            ratio = δ === nothing ? nothing : abs(δ) / abs(φ1)
            passes = (δ === nothing || !verdict) ? nothing : iteration_error_small(δ, φ1, e_ext)
            push!(rows, Any[name, id, part, δ, φ1, e_ext, ratio, e_ext / 10, passes, note])
        end
    end
    return rows
end

"""
    bed_end_rows(ordered::AbstractVector{<:NamedTuple}) -> Vector{Vector{Any}}

The rows of `bed_end.csv`: every row of every listed run's `bed_end_flows.csv`.
"""
function bed_end_summary_rows(ordered::AbstractVector{<:NamedTuple})
    rows = Vector{Any}[]
    for run in ordered
        flows = get(run, :bed_end, nothing)
        flows === nothing && continue
        number = (name::AbstractString, k::Integer) -> parse(Float64, flows[name][k])
        for k in eachindex(flows["cycle"])
            push!(
                rows, Any[
                    run.id, flows["cycle"][k], flows["step"][k], flows["device"][k], number("n_CO2_mocca_mol", k),
                    number("n_CO2_paper_mol", k), number("n_CO2_b_mol", k) - number("n_CO2_paper_mol", k),
                    number("n_N2_mocca_mol", k), number("n_N2_paper_mol", k), number("n_N2_b_mol", k) - number("n_N2_paper_mol", k),
                    number("n_backflow_mol", k), flows["purity_end_cell"][k], flows["recovery_end_cell"][k],
                ],
            )
        end
    end
    return rows
end

"""
    replaced_rows(settings::NamedTuple, root::AbstractString) -> Vector{Vector{Any}}

The rows of `replaced_runs.csv` (W8b question 7): for each `[[replaced_runs]]` entry and
pair of old and new runs, every file both directories hold, except the run records
`RUN_RECORDS`, compared byte for byte (`identity_rows`).
"""
function replaced_rows(settings::NamedTuple, root::AbstractString)
    rows = Vector{Any}[]
    for replaced in settings.replaced, (old, new) in zip(replaced.old, replaced.new)
        old_dir, new_dir = joinpath(root, old), joinpath(root, new)
        files = sort!(intersect(readdir(old_dir), readdir(new_dir)))
        files = [file for file in files if isfile(joinpath(old_dir, file)) && !(file in RUN_RECORDS)]
        for row in identity_rows(new_dir, old_dir, files)
            push!(rows, Any[replaced.name, old, new, row.file, row.identical])
        end
    end
    return rows
end

"""
    refinement_outputs(settings::NamedTuple, runs::AbstractDict, ordered::AbstractVector{<:NamedTuple}, values::AbstractDict, root::AbstractString) -> Tuple

The W8b outputs and item 1's `gap.csv` (`gap_rows`) as `file => text` pairs; with no
`[refinement]` table, each with its header only, but for `bed_end.csv` and
`replaced_runs.csv`, which need no method.
"""
function refinement_outputs(settings::NamedTuple, runs::AbstractDict, ordered::AbstractVector{<:NamedTuple}, values::AbstractDict, root::AbstractString)
    refined = settings.refinement !== nothing
    rows, results = refined ? refinement_rows(settings, runs, values) : (Vector{Any}[], Dict{Tuple{String, String}, NamedTuple}())
    targets, corners = refined ? target_rows(settings, runs, ordered, values, results) : (Vector{Any}[], Vector{Any}[])
    return (
        "refinement.csv" => table_text(REFINEMENT_HEADER, rows),
        "targets.csv" => table_text(TARGETS_HEADER, targets),
        "corners.csv" => table_text(CORNERS_HEADER, corners),
        "css_distance.csv" => table_text(CSS_DISTANCE_HEADER, refined ? css_distance_rows(settings, runs, ordered, values) : Vector{Any}[]),
        "iterative_error_check.csv" => table_text(ITERATIVE_ERROR_HEADER, refined ? iterative_error_rows(settings, runs, values, results) : Vector{Any}[]),
        "bed_end.csv" => table_text(BED_END_HEADER, bed_end_summary_rows(ordered)),
        "replaced_runs.csv" => table_text(REPLACED_HEADER, replaced_rows(settings, root)),
        "gap.csv" => table_text(GAP_HEADER, refined ? gap_rows(settings, runs, values, results, targets) : Vector{Any}[]),
    )
end

# ---- Item 1: gap.csv (docs/plans/mpc-official-runs.md Sec. 6.1, amended 2026-12-23) ----

"""
    beside_reference_path(inputs::AbstractDict, repository::AbstractString) -> Union{Nothing, String}

`[inputs] beside_reference_file` (item 1): `nothing` if absent, else the path, relative to
`repository` or absolute, of an existing file in the repository's `test/reference/` (the
reference files, which are only read); an `ArgumentError` naming the path otherwise.
"""
function beside_reference_path(inputs::AbstractDict, repository::AbstractString)
    haskey(inputs, "beside_reference_file") || return nothing
    path = normpath(joinpath(repository, text_entry(inputs, "beside_reference_file", "inputs")))
    isfile(path) || throw(ArgumentError("[inputs] beside_reference_file: no file $(repr(path))"))
    startswith(path, normpath(joinpath(repository, BESIDE_REFERENCE_DIR, ""))) ||
        throw(ArgumentError("[inputs] beside_reference_file $(repr(path)) is outside $(BESIDE_REFERENCE_DIR)/ of the repository, where the reference files are"))
    return path
end

"""
    name_list(table::AbstractDict, name::AbstractString, what::AbstractString) -> Vector{String}

The entry `name` of `table`, a non-empty list of distinct non-empty strings, or an
`ArgumentError` naming `what`, the entry and the value.
"""
function name_list(table::AbstractDict, name::AbstractString, what::AbstractString)
    value = get(table, name, nothing)
    (value isa AbstractVector && !isempty(value) && all(x -> x isa AbstractString && !isempty(x), value)) ||
        throw(ArgumentError("$what: $name must be a non-empty list of names, got $(repr(value))"))
    allunique(value) || throw(ArgumentError("$what: $name must be distinct, got $(join(value, ", "))"))
    return String.(value)
end

"""
    bar_point_label(bar::AbstractString) -> String

The map point label (`point_label`: `table6_` and P_L in hundredths of a bar, to three
digits) of a pressure written in bar, such as the `0.02` of `-pl0.02bar`.
"""
bar_point_label(bar::AbstractString) = "table6_" * lpad(round(Int, parse(Float64, bar) * POINT_LABEL_STEPS_PER_BAR), 3, '0')

"""
    ward_row_labels(entry::ReferenceEntry) -> Vector{String}

The map point labels (`bar_point_label`) of the Table S1 row a ward2022 `entry` names, read
from its id suffix `-pl<x>bar` and from the `p_L = <x> bar` of its conditions; `"none"` for
either that names no row.
"""
function ward_row_labels(entry::ReferenceEntry)
    suffix, stated = match(r"-pl([0-9.]+)bar$", entry.id), match(r"p_L = ([0-9.]+) bar", entry.conditions)
    return [m === nothing ? "none" : bar_point_label(m[1]) for m in (suffix, stated)]
end

"""
    beside_bars(table::AbstractDict, entry::AbstractString, unit::AbstractString, ward::AbstractDict, point::AbstractString, what::AbstractString) -> Dict{String, NamedTuple}

The ward2022 bars of a `[[gap.beside]]` `table` beside the gap entry `entry` (in `unit`) at
the map point `point`, by colour: `id`, `value` and `atol` (the bar's unit) of the entry in
`ward` (ward2022's entries by id), and `quantity`, `v1` (productivity) or `v2` (energy).
Each id must be a V1 or V2 bar of `ward`, in `unit`, of the Table S1 row of `point` by both
its id suffix and its conditions (`ward_row_labels`), one per colour; an `ArgumentError`
naming the id otherwise.
"""
function beside_bars(
        table::AbstractDict, entry::AbstractString, unit::AbstractString, ward::AbstractDict, point::AbstractString,
        what::AbstractString,
    )
    bars = Dict{String, NamedTuple}()
    for id in name_list(table, "ids", "$what: [[gap.beside]] of $(repr(entry))")
        haskey(ward, id) || throw(ArgumentError("$what: beside id $(repr(id)) of $(repr(entry)) is not an entry of the beside reference file"))
        bar = ward[id]
        m = match(r"^(v1|v2)-[a-z]+-(blue|orange)-pl[0-9.]+bar$", id)
        m === nothing && throw(ArgumentError("$what: beside id $(repr(id)) is not a V1 or V2 bar of ward2022"))
        bar.unit == unit ||
            throw(ArgumentError("$what: beside id $(repr(id)) is in $(bar.unit), but $(repr(entry)) is in $unit"))
        rows = ward_row_labels(bar)
        all(==(point), rows) ||
            throw(ArgumentError("$what: beside id $(repr(id)) is of the Table S1 row $(join(unique(rows), " and ")) by its id and conditions, not of $point"))
        colour = String(m[2])
        haskey(bars, colour) && throw(ArgumentError("$what: [[gap.beside]] of $(repr(entry)) has two $colour bars"))
        bars[colour] = (; id, value = bar.value, atol = bar.atol, quantity = String(m[1]))
    end
    return bars
end

"""
    gap_settings(config::AbstractDict, rows::AbstractVector{<:NamedTuple}, sequences::AbstractVector, combined::AbstractVector, ward::Union{Nothing, AbstractDict}) -> Vector{NamedTuple}

The `[[gap]]` tables of item 1 (docs/plans/mpc-official-runs-tests.md, item 1, the `[[gap]]`
schema), checked without reading a run: `point`, one of `GAP_POINTS` (plan decision 2);
`combined`, a `[[combined]]` name of `combined`; `plant_ncells` and `plant_max_dt` (s), the
plant pair; `entries`, distinct ids, each a row of the observable map `rows` at `point` with
a reference entry (an atol); `reported_beside`, names of `[[sequences]]` (`sequences`)
reported beside the row and not combined (Q2 (b)); and `beside`, the bars of each
`[[gap.beside]]` table by entry (`beside_bars`), which need `ward`, the entries of
`[inputs] beside_reference_file`. An unknown key or a bad value is an `ArgumentError`
naming it.
"""
function gap_settings(
        config::AbstractDict, rows::AbstractVector{<:NamedTuple}, sequences::AbstractVector, combined::AbstractVector,
        ward::Union{Nothing, AbstractDict},
    )
    tables = get(config, "gap", Any[])
    (tables isa AbstractVector && all(table -> table isa AbstractDict, tables)) ||
        throw(ArgumentError("[[gap]] must be an array of tables, got $(repr(tables))"))
    by_id = Dict(row.id => row for row in rows)
    gaps = NamedTuple[]
    for table in tables
        check_known_entries(table, GAP_ENTRIES; table_name = "gap")
        point = text_entry(table, "point", "gap")
        point in GAP_POINTS ||
            throw(ArgumentError("[[gap]] point $(repr(point)) is not one of $(join(GAP_POINTS, ", ")): item 1 reports the Table 6 rows at 0.02 and 0.07 bar only (plan decision 2, 2026-12-15)"))
        what = "[[gap]] at $point"
        name = text_entry(table, "combined", "gap")
        any(c -> c.name == name, combined) || throw(ArgumentError("$what: combined $(repr(name)) names no [[combined]] entry"))
        plant_ncells = positive_integer(table, "plant_ncells"; table_name = "gap")
        plant_max_dt = positive_real(table, "plant_max_dt", "s"; table_name = "gap")
        entries = name_list(table, "entries", what)
        for id in entries
            row = get(by_id, id, nothing)
            row === nothing && throw(ArgumentError("$what: entry $(repr(id)) is not a row of the observable map"))
            row.point == point || throw(ArgumentError("$what: entry $(repr(id)) is a map row at $(row.point), not at $point"))
            row.atol === nothing && throw(ArgumentError("$what: entry $(repr(id)) has no reference entry (no atol)"))
        end
        reported = haskey(table, "reported_beside") ? name_list(table, "reported_beside", what) : String[]
        for sequence in reported
            any(s -> s.name == sequence, sequences) ||
                throw(ArgumentError("$what: reported_beside $(repr(sequence)) names no [[sequences]] entry"))
        end
        besides = get(table, "beside", Any[])
        (besides isa AbstractVector && all(b -> b isa AbstractDict, besides)) ||
            throw(ArgumentError("$what: [[gap.beside]] must be an array of tables, got $(repr(besides))"))
        beside = Dict{String, Dict{String, NamedTuple}}()
        for b in besides
            check_known_entries(b, GAP_BESIDE_ENTRIES; table_name = "gap.beside")
            entry = text_entry(b, "entry", "gap.beside")
            entry in entries || throw(ArgumentError("$what: [[gap.beside]] entry $(repr(entry)) is not an entry of the table"))
            haskey(beside, entry) && throw(ArgumentError("$what: [[gap.beside]] entry $(repr(entry)) is given twice"))
            ward === nothing &&
                throw(ArgumentError("$what: [[gap.beside]] of $(repr(entry)) needs [inputs] beside_reference_file, the ward2022 reference file"))
            beside[entry] = beside_bars(b, entry, by_id[entry].unit, ward, point, what)
        end
        push!(gaps, (; point, combined = name, plant_ncells, plant_max_dt, entries, reported_beside = reported, beside))
    end
    return gaps
end

"""
    check_gap_runs(settings::NamedTuple, runs::AbstractDict) -> Nothing

The checks of `[[gap]]` that need the runs, made before the report's run directory: every
run of a table's combination (`combination_levels`) is at the table's point, departures
included; the plant pair is a run of the combination's space or time levels; and every run
of each `reported_beside` sequence is at the point. An `ArgumentError` names the run, its
point and its P_L (Pa), or the pair (N; `max_dt` in s).
"""
function check_gap_runs(settings::NamedTuple, runs::AbstractDict)
    for g in settings.gap
        c = only(filter(x -> x.name == g.combined, settings.combined))
        levels = combination_levels(settings, runs, c)
        members = unique(run -> run.id, [levels.space_runs; levels.time_runs])
        for run in members
            run.point == g.point ||
                throw(ArgumentError("[[gap]] at $(g.point): combined $(c.name) has the run $(run.id) at $(run.point) (P_L = $(run.p.operating.P_L) Pa), not at $(g.point)"))
        end
        any(run -> run.ncells == g.plant_ncells && run.max_dt == g.plant_max_dt, members) ||
            throw(ArgumentError("[[gap]] at $(g.point): the plant pair $(pair_label(g.plant_ncells, g.plant_max_dt)) is not a run of the space or time levels of combined $(c.name)"))
        for name in g.reported_beside
            sequence = only(filter(s -> s.name == name, settings.sequences))
            for id in sequence.runs
                run = runs[id]
                run.point == g.point ||
                    throw(ArgumentError("[[gap]] at $(g.point): reported_beside $name has the run $id at $(run.point) (P_L = $(run.p.operating.P_L) Pa), not at $(g.point)"))
            end
        end
    end
    return nothing
end

"""
    gap_estimate(finest_value::Any, e_d::Any, reference_value::Real) -> NamedTuple

The estimate of an entry, its value at the combination's finest pair with a run minus that
pair's e_d (eca2019 Eq. (10)'s φ_o = φ_i - e_d, at that pair; F18), and the gap, estimate
minus `reference_value`, signed (plan T1, amended 2026-12-23), all in the entry's unit; both
`nothing` where the value or e_d is missing, with no fallback to a coarser pair (D018 (c)).

Ref: [eca2019, Eqs. (4), (10); D018]
"""
function gap_estimate(finest_value::Any, e_d::Any, reference_value::Real)
    (finest_value isa Real && e_d isa Real) || return (; estimate = nothing, gap = nothing)
    estimate = finest_value - e_d
    return (; estimate, gap = estimate - reference_value)
end

"""
    gap_band(estimate::Any, gap::Any, bar::Any, missing_parts::AbstractString, value::Real, atol::Real, bound::Union{Nothing, AbstractString}) -> Union{Nothing, String}

F18's band of an entry (plan T1, amended 2026-12-23), from its `estimate` and `gap`
(`gap_estimate`) and the `bar` and `missing_parts` of the finest pair with a run, with the
reference `value` and `atol`, all in the entry's unit: `nothing` without an estimate;
`incomplete` where a part of that bar was not measured; for a two-sided entry
`not numerical` if |gap| > atol + bar (strict), else `within band`; for a `bound = "lower"`
entry (Q3 (a)) `meets bound` if estimate ≥ value - atol, `shortfall within bar` if
value - atol - bar ≤ estimate < value - atol, else `shortfall not numerical`.
"""
function gap_band(
        estimate::Any, gap::Any, bar::Any, missing_parts::AbstractString, value::Real, atol::Real,
        bound::Union{Nothing, AbstractString},
    )
    estimate isa Real || return nothing
    (isempty(missing_parts) && bar isa Real) || return "incomplete"
    if bound == "lower"
        threshold = value - atol
        estimate >= threshold && return "meets bound"
        return estimate >= threshold - bar ? "shortfall within bar" : "shortfall not numerical"
    end
    return abs(gap) > atol + bar ? "not numerical" : "within band"
end

"""
    t3_flag(point::AbstractString, bound::Union{Nothing, AbstractString}, estimate::Any, missing_parts::AbstractString, meets::Union{Nothing, Bool}, value::Real, atol::Real) -> Union{Bool, String}

Plan T3 (amended 2026-12-23) for an entry at the map point `point`: `"not applicable"` but
for a bound entry at the 0.07 bar row (`T3_POINT`); there `"not evaluated"` without an
estimate, with an incomplete bar at the finest pair (`missing_parts`) or without the plant
value (`meets` is `nothing`); else whether the plant meets the bound (`meets`) while the
estimate is below value - atol (in the entry's unit).
"""
function t3_flag(
        point::AbstractString, bound::Union{Nothing, AbstractString}, estimate::Any, missing_parts::AbstractString,
        meets::Union{Nothing, Bool}, value::Real, atol::Real,
    )
    (point == T3_POINT && bound == "lower") || return "not applicable"
    (estimate isa Real && isempty(missing_parts) && meets !== nothing) || return "not evaluated"
    return meets && estimate < value - atol
end

"""
    gap_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict, results::AbstractDict, targets::AbstractVector) -> Vector{Vector{Any}}

The rows of `gap.csv` (`GAP_HEADER`): for each `[[gap]]` table and entry, from the entry's
`newton` rows of targets.csv (`targets`, rows of `TARGETS_HEADER`) for the table's
combination (D010): the plant pair's row, whose run gives the plant value and whose decision
1 fields are copied; and the finest pair with a run (largest N, then smallest `max_dt`),
whose value and e_d give the estimate and gap (`gap_estimate`) and whose bar and
missing_parts, written as `finest_bar` and `finest_missing_parts`, the band (`gap_band`),
with no fallback where either is missing (F18; D018 (c)), the reason in the note; `plant_meets_bound` for a bound entry (φ ≥ value - atol, the reference file's
one-sided rule); `t3_flag`; the class of each `reported_beside` sequence in `results` (the
rows of refinement.csv), "reported, not combined"; and Ward and Pini's bars beside the
entry (`[[gap.beside]]`), labelled per colour, with no comparison. Each run is named with the
commit and Manifest.toml hash of its own provenance.toml.
"""
function gap_rows(settings::NamedTuple, runs::AbstractDict, values::AbstractDict, results::AbstractDict, targets::AbstractVector)
    rows = Vector{Any}[]
    column = Dict(name => k for (k, name) in enumerate(TARGETS_HEADER))
    get_field = (t::AbstractVector, name::AbstractString) -> t[column[name]]
    by_id = Dict(row.id => row for row in settings.map)
    record = (id::Union{Nothing, AbstractString}, name::Symbol) -> id === nothing ? nothing : getfield(runs[id], name)
    decision_1 = ("bar", "missing_parts", "within_atol_over_3", "smallest_pair", "smallest_pair_met")
    for g in settings.gap, id in g.entries
        row, entry = by_id[id], settings.reference[id]
        at = (run::Union{Nothing, AbstractString}) -> (run === nothing || !haskey(values[run], id)) ? nothing : usable(values[run][id])
        own = [t for t in targets if get_field(t, "combined") == g.combined && get_field(t, "route") == "newton" && get_field(t, "id") == id]
        k = findfirst(t -> get_field(t, "ncells") == g.plant_ncells && get_field(t, "max_dt_s") == g.plant_max_dt, own)
        plant = k === nothing ? nothing : own[k]
        with_run = [t for t in own if get_field(t, "run") !== nothing]
        finest = isempty(with_run) ? nothing : with_run[argmax([(get_field(t, "ncells"), -get_field(t, "max_dt_s")) for t in with_run])]
        plant_run = plant === nothing ? nothing : get_field(plant, "run")
        finest_run = finest === nothing ? nothing : get_field(finest, "run")
        plant_value, finest_value = at(plant_run), at(finest_run)
        e_d = finest === nothing ? nothing : get_field(finest, "e_d")
        (; estimate, gap) = gap_estimate(finest_value, e_d, entry.value)
        bar_finest, missing_finest = finest === nothing ? (nothing, "") : (get_field(finest, "bar"), get_field(finest, "missing_parts"))
        band = gap_band(estimate, gap, bar_finest, missing_finest, entry.value, entry.atol, entry.bound)
        # The reference file's one-sided rule (test/reference/README.md): at least value - atol.
        meets = (entry.bound == "lower" && plant_value !== nothing) ? plant_value >= entry.value - entry.atol : nothing
        t3 = t3_flag(g.point, entry.bound, estimate, missing_finest, meets, entry.value, entry.atol)

        notes = String[]
        plant === nothing && push!(notes, "no targets.csv newton row at the plant pair $(pair_label(g.plant_ncells, g.plant_max_dt))")
        (plant_run !== nothing && plant_value === nothing && haskey(values[plant_run], id)) &&
            push!(notes, "plant value: " * excluded_note(values[plant_run][id], plant_run))
        if estimate === nothing
            reasons = String[]
            if finest === nothing
                push!(reasons, "no targets.csv newton row with a run")
            else
                pair = pair_label(get_field(finest, "ncells"), get_field(finest, "max_dt_s"))
                finest_value === nothing && push!(
                    reasons, "the value at the finest pair $pair is excluded or missing (" *
                        (haskey(values[finest_run], id) ? excluded_note(values[finest_run][id], finest_run) : "$finest_run: no value") * ")",
                )
                e_d === nothing && push!(reasons, "no e_d at the finest pair $pair: $(get_field(finest, "note"))")
            end
            push!(notes, "no estimate: $(join(reasons, "; ")); no fallback to a coarser pair (D018 F2; plan T4)")
        end
        for name in g.reported_beside
            r = get(results, (name, id), nothing)
            push!(notes, "$name: $(r === nothing ? "no refinement row" : string(r.class)) (reported, not combined)")
        end
        bars = get(g.beside, id, Dict{String, NamedTuple}())
        beside = Any[]
        for colour in BESIDE_COLOURS
            b = get(bars, colour, nothing)
            if b === nothing
                append!(beside, fill(nothing, 5))
            else
                append!(beside, Any[b.id, b.value, b.atol, BESIDE_LABELS[colour], BESIDE_BASIS[(b.quantity, colour)]])
                push!(notes, BESIDE_NOTES[(b.quantity, colour)])
            end
        end
        push!(
            rows, Any[
                g.combined, g.point, SEEN_ROW_LABEL, id, entry.unit, something(entry.bound, ""), get(row.extract, :basis, ""),
                entry.value, entry.atol, g.plant_ncells, g.plant_max_dt, plant_run, record(plant_run, :commit),
                record(plant_run, :manifest_sha256), plant_value, meets, finest === nothing ? nothing : get_field(finest, "ncells"),
                finest === nothing ? nothing : get_field(finest, "max_dt_s"), finest_run, record(finest_run, :commit),
                record(finest_run, :manifest_sha256), finest_value, e_d, bar_finest,
                finest === nothing ? nothing : missing_finest, estimate, gap,
                (plant === nothing ? fill(nothing, length(decision_1)) : [get_field(plant, name) for name in decision_1])..., band, t3,
                beside..., join_notes(notes...),
            ],
        )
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
`tolerance_choice.csv` and `plant.csv` (W8a), and `refinement.csv`, `targets.csv`,
`corners.csv`, `css_distance.csv`, `iterative_error_check.csv`, `bed_end.csv` and
`replaced_runs.csv` (W8b; with their headers only without `[refinement]`), and `gap.csv`
(item 1; its header only without `[[gap]]`), each with its header, also when it has no
rows; a copy of the observable map, and `inputs.toml` with the SHA-256 of the map, of the
reference file and, where the config names one, of the beside reference file. The checks of
`[[gap]]` that need the runs (`check_gap_runs`) are made before the run directory.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    settings = x1_report_settings(config, CCAM.package_root())
    apply_execution(config)
    root = results_root()
    ids = listed_runs(settings)
    missing_ids = filter(id -> !isdir(joinpath(root, id)), ids)
    old_ids = unique(reduce(vcat, [replaced.old for replaced in settings.replaced]; init = String[]))
    missing_ids = [missing_ids; filter(id -> !isdir(joinpath(root, id)), old_ids)]
    isempty(missing_ids) || throw(ArgumentError("no run directory in $(repr(root)) for $(join(missing_ids, ", "))"))
    ordered = [load_run(root, id) for id in ids]
    runs = Dict(run.id => run for run in ordered)
    check_gap_runs(settings, runs)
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
        refinement_outputs(settings, runs, ordered, values, root)...,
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
    beside = settings.inputs.beside_reference_file
    if beside !== nothing
        inputs["beside_reference_file"] = beside
        inputs["beside_reference_file_sha256"] = bytes2hex(open(sha256, beside))
    end
    write_output(run, "inputs.toml", sprint(io -> TOML.print(io, inputs; sorted = true)))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/x1_report.jl <config.toml>")
    main(only(ARGS))
end
