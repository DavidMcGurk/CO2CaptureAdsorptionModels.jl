# One-cycle gains of the plant and of the N = 30 controller model at each time-step level
# (item 5 (E) of the official runs, docs/plans/mpc-official-runs.md Sec. 3.5, amendment
# 2026-12-27). From one plant state, the cycle-start state of a Newton-start training run
# (experiments/mpc_training.jl) found by batch ID and member label: five single plant
# cycles under `PrecommittedPolicy` at the nominal decision d0 and at d0 ± h in t_ads and
# P_I (h the source's smallest excitation amplitudes), with the design feed held; at every
# recorded point common to the five cycles, the controller model's prediction for each
# decision at each level of `[[levels]]` (the full-state mapping, W16; the MPC's segment
# boundary at τ + t_solve, as `plan` and `predicted_outcome` of src/plant/controller.jl
# set it); the one-cycle gains of Pu, Re and beta by central and one-sided differences
# (experiments/controller_model_report.jl's rules, unchanged) and rule (i)'s sign
# comparison of each level against the plant; the GP session's inputs; and run checks C1
# to C6. Reads the source run and the layout report D004 cites, never writes to them.
#
#     julia --project experiments/onecycle_gains.jl experiments/configs/onecycle_gains/onecycle_gains_nominal.toml
#
# Outputs: source.toml, plant_cycles.csv, points.csv, self_check.csv, predictions.csv,
# gains.csv, reading.toml, gp_inputs.csv, checks.csv, inputs.toml and load_timing.toml. SI units: s, Pa,
# mol, K, J; purity, recovery and beta are fractions.
const SCRIPT_START = time()
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
# The closed-loop script's controller tables and departure check, and through it the
# training script's config readers and writers.
const CLOSED_LOOP = Module(:OneCycleClosedLoop)
Base.include(CLOSED_LOOP, joinpath(@__DIR__, "closed_loop.jl"))
const TRAINING = CLOSED_LOOP.TRAINING
# Item 5's report: the gain rules, the clean-run and batch readers (report_inputs.jl).
const REPORT = Module(:OneCycleReport)
Base.include(REPORT, joinpath(@__DIR__, "controller_model_report.jl"))
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using TOML: TOML
const LOADED = time()

const TOP_ENTRIES = ("seed", "source", "feed", "perturbation", "levels", "checks", "execution")
const SOURCE_ENTRIES = ("batch", "label", "cycle", "point_label", "departures_from")
const FEED_ENTRIES = ("kind",)
const PERTURBATION_ENTRIES = ("from",)
const LEVEL_ENTRIES = ("label", "numerics")
const CHECKS_ENTRIES = ("layout_report_from", "layout_machine")
const DEVIATIONS_FILE = "docs/deviations.md"
# The labels of the recorded points that are sample points (experiments/mpc_training.jl
# `write_cycle`, plan Sec. 2.3).
const SAMPLE_LABELS = (:cycle_start, :ads_start, :decision, :recording)
# The five decisions of plan Sec. 2.2, by label, and the labels of each lever's triple
# (minus, centre, plus).
const DECISION_LABELS = ("nominal", "t_ads_minus", "t_ads_plus", "P_I_minus", "P_I_plus")
const LEVERS = ("t_ads", "P_I")
const GAIN_OUTPUTS = ("Pu", "Re", "beta")
# The run ID form of a pilot report (experiments/mpc_training_report.jl via start_run).
const LAYOUT_REPORT_ID = r"mpc_training_report_\d{8}T\d{6}\.\d{3}Z_[0-9a-f]+"
# The columns of the layout report's pairs.csv that C4 reads.
const LAYOUT_COLUMNS = ("kind", "first_machine", "second_machine", "max_abs_diff_Pu", "max_abs_diff_Re")
# The outputs Sec. 5's reading rule counts contradictions of (beta is reported without a
# rule), and the label of its result (re-check at d55d5ad, item 1).
const READING_OUTPUTS = ("Pu", "Re")
const READING_LABEL = "coarsest max_dt with no resolved Pu/Re contradiction (reported; January's max_dt already chosen, 1 s)"

"""
    PLANT_CYCLES_HEADER -> Vector{String}

Columns of `plant_cycles.csv`, one row per decision: its label; the realised t_ads (s, the
end of the last adsorption segment) and the committed P_I (Pa) of the cycle record; Pu,
Re, beta (1), E_T (J kg⁻¹) and productivity (mol m⁻³ s⁻¹) of `cycle_outcome`; the CO2
and N2 balance residuals and their bound (mol); the plan statuses (`;`-joined); the
number of segments and their returned positions (`<step>:<elapsed_s>`, `;`-joined); the
accepted ministeps; wall and compilation time (s) of `run_cycle` and the peak resident
memory after it (bytes).
"""
const PLANT_CYCLES_HEADER = [
    "decision", "t_ads_s", "P_I_Pa", "Pu", "Re", "beta", "E_T_J_kg", "productivity_mol_m3_s", "residual_CO2_mol",
    "residual_N2_mol", "bound_mol", "plan_statuses", "segments", "segment_ends", "ministeps", "wall_s", "compile_s",
    "maxrss_bytes",
]

"""
    POINTS_HEADER -> Vector{String}

Columns of `points.csv`, one row per decision and recorded point: the decision, the
point's number in its cycle, label, step and elapsed time (s), run time (s), τ (s),
whether it is `admissible` (a sample point with t_ads ≥ τ + t_solve) and `common` (a
sample point admissible for all five decisions, plan Sec. 2.3), the bed inventory (mol),
the mean bed and wall temperatures (K), the feed held there (y_feed, 1; v_feed, m s⁻¹),
the boundary the predictions from it were given (s, adsorption-local; empty for none or
a point without predictions) and the ledger of the cycle so far (the training script's
`LEDGER_COLUMNS`).
"""
const POINTS_HEADER = [
    "decision", "point", "label", "step", "elapsed_s", "t_run_s", "tau_s", "admissible", "common", "N_bed_CO2_gas_mol",
    "N_bed_N2_gas_mol", "N_bed_CO2_adsorbed_mol", "N_bed_N2_adsorbed_mol", "T_mean_K", "T_w_mean_K", "y_feed",
    "v_feed_m_s", "boundary_s", TRAINING.LEDGER_COLUMNS...,
]

"""
    SELF_CHECK_HEADER -> Vector{String}

Columns of `self_check.csv`, one row per common τ (check C2): τ (s), the boundaries given
(s, `;`-joined), the self-prediction's Pu, Re and beta (1) and whether all three equal the
nominal plant cycle's bit for bit.
"""
const SELF_CHECK_HEADER = ["tau_s", "boundaries_s", "Pu", "Re", "beta", "identical"]

"""
    PREDICTIONS_HEADER -> Vector{String}

Columns of `predictions.csv`, one row per level, common τ and decision: the level, τ (s),
the decision's label, t_ads (s) and P_I (Pa); the controller's cells and steps (s); the
boundary given (s, empty for none); the predicted Pu, Re, beta (1), E_T (J kg⁻¹) and
productivity (mol m⁻³ s⁻¹); the prediction's segments and accepted ministeps; its wall and
compilation time (s) and the peak resident memory after it (bytes).
"""
const PREDICTIONS_HEADER = [
    "level", "tau_s", "decision", "t_ads_s", "P_I_Pa", "ncells", "max_dt_s", "first_dt_s", "min_dt_s", "boundary_s",
    "Pu", "Re", "beta", "E_T_J_kg", "productivity_mol_m3_s", "segments", "ministeps", "wall_s", "compile_s",
    "maxrss_bytes",
]

"""
    GAINS_HEADER -> Vector{String}

Columns of `gains.csv`: `kind` (`one_cycle`, never item 5's steady-state gains), the
model (`plant` or the level label), τ (s, empty for the plant, whose one-cycle gain is
the same at every τ), the output and lever, the amplitude h (s or Pa), the values at
minus, centre and plus, the central, forward and backward differences and the resolution
(output per s or per Pa), `resolved`, and rule (i)'s comparison with the plant (empty
for the plant's rows).
"""
const GAINS_HEADER = [
    "kind", "model", "tau_s", "output", "lever", "amplitude", "value_minus", "value_centre", "value_plus", "central",
    "forward", "backward", "resolution", "resolved", "comparison",
]

"""
    GP_INPUTS_HEADER -> Vector{String}

Columns of `gp_inputs.csv`, one row per common τ and decision (plan Sec. 2.6): τ (s), the
decision's label, t_ads (s) and P_I (Pa); the feed held (y_feed, 1; v_feed, m s⁻¹); the
bed's CO2, gas plus adsorbed (mol); the mean bed and wall temperatures (K); the previous
decision, `nominal_decision(p)` (s, Pa); the two candidate previous purities (the source's
Newton steady state and the nominal interface cycle; 1); and the plant's Pu, Re and beta
for the decision (1).
"""
const GP_INPUTS_HEADER = [
    "tau_s", "decision", "t_ads_s", "P_I_Pa", "y_feed", "v_feed_m_s", "N_bed_CO2_mol", "T_mean_K", "T_w_mean_K",
    "t_ads_previous_s", "P_I_previous_Pa", "Pu_previous_newton", "Pu_previous_interface", "Pu", "Re", "beta",
]

"""
    CHECKS_HEADER -> Vector{String}

Columns of `checks.csv`, one row per check item (plan Sec. 4): the check (C1 to C6), the
level (C5) and τ (s; C1, C2, C5) it belongs to, the item, its value and bound, and its
status (`pass`, `fail`, `flagged` or `recorded`).
"""
const CHECKS_HEADER = ["check", "level", "tau_s", "item", "value", "bound", "status"]

"""
    nonempty_string(table::AbstractDict, name::AbstractString, table_name::AbstractString) -> String

The entry `name` of `table`, a non-empty string; an `ArgumentError` naming the table,
entry and value otherwise.
"""
function nonempty_string(table::AbstractDict, name::AbstractString, table_name::AbstractString)
    value = get(table, name, nothing)
    (value isa AbstractString && !isempty(value)) ||
        throw(ArgumentError("[$table_name] $name must be a non-empty string, got $(repr(value))"))
    return String(value)
end

"""
    level_settings(config::AbstractDict) -> Vector{NamedTuple}

The `[[levels]]` of the config, in order: per level its `label` and `numerics`, the
controller model's numerics read by closed_loop.jl's `controller_numerics` (with the
level as the table holding `numerics`), whose errors are rethrown with the level's label.
Refuses a missing or empty array, an unknown or missing entry, and a label given twice.
Plan Sec. 2.4.
"""
function level_settings(config::AbstractDict)
    levels = get(config, "levels", nothing)
    (levels isa AbstractVector && !isempty(levels) && all(l -> l isa AbstractDict, levels)) ||
        throw(ArgumentError("the config needs a non-empty array of tables [[levels]], got $(repr(levels))"))
    settings = NamedTuple[]
    for level in levels
        TRAINING.check_known_entries(level, LEVEL_ENTRIES; table_name = "levels")
        missing_entries = [entry for entry in LEVEL_ENTRIES if !haskey(level, entry)]
        isempty(missing_entries) || throw(ArgumentError("[[levels]] lacks the entries $(join(missing_entries, ", "))"))
        label = nonempty_string(level, "label", "levels")
        any(s -> s.label == label, settings) && throw(ArgumentError("[[levels]] label $(repr(label)) is given twice"))
        numerics = try
            CLOSED_LOOP.controller_numerics(level)
        catch error
            error isa ArgumentError || rethrow()
            throw(ArgumentError("[[levels]] $(label): $(error.msg)"))
        end
        push!(settings, (; label, numerics))
    end
    return settings
end

"""
    onecycle_settings(config::AbstractDict) -> NamedTuple

The checked config, reading no run: `source` (the `[source]` table: `batch`, `label`,
`cycle`, `point_label` and `departures_from`), `levels` (`level_settings`), `record` and
`machine` (`[checks]` `layout_report_from` and `layout_machine`). `[feed] kind` must be
`"design"`, `[perturbation] from` `"source_excitation_smallest"`, `[source] point_label`
`"cycle_start"` and `departures_from` `"none"` or a path relative to the repository.
`ArgumentError` naming the table, entry and value for an unknown or missing entry and
every other value. Plan Sec. 3.
"""
function onecycle_settings(config::AbstractDict)
    TRAINING.check_known_entries(config, TOP_ENTRIES; table_name = "config")
    CO2CaptureAdsorptionModels.config_seed(config)
    source = TRAINING.exact_table(config, "source", SOURCE_ENTRIES)
    for name in ("batch", "label", "departures_from")
        nonempty_string(source, name, "source")
    end
    cycle = TRAINING.positive_integer(source, "cycle"; table_name = "source")
    point_label = get(source, "point_label", nothing)
    point_label == "cycle_start" ||
        throw(ArgumentError("[source] point_label must be \"cycle_start\" (the cycles start at a cycle start), got $(repr(point_label))"))
    feed = TRAINING.exact_table(config, "feed", FEED_ENTRIES)
    feed["kind"] == "design" ||
        throw(ArgumentError("[feed] kind must be \"design\" (the design feed, held constant), got $(repr(feed["kind"]))"))
    perturbation = TRAINING.exact_table(config, "perturbation", PERTURBATION_ENTRIES)
    perturbation["from"] == "source_excitation_smallest" || throw(
        ArgumentError("[perturbation] from must be \"source_excitation_smallest\", got $(repr(perturbation["from"]))"),
    )
    levels = level_settings(config)
    checks = TRAINING.exact_table(config, "checks", CHECKS_ENTRIES)
    record = nonempty_string(checks, "layout_report_from", "checks")
    occursin(r"^D\d{3}$", record) ||
        throw(ArgumentError("[checks] layout_report_from must name a deviation (D followed by three digits), got $(repr(record))"))
    machine = nonempty_string(checks, "layout_machine", "checks")
    TRAINING.exact_table(config, "execution", TRAINING.EXECUTION_ENTRIES)
    TRAINING.execution_settings(config)
    return (;
        source = (;
            batch = String(source["batch"]), label = String(source["label"]), cycle,
            point_label = String(point_label), departures_from = String(source["departures_from"]),
        ),
        levels, record, machine,
    )
end

"""
    newton_start_row(directory::AbstractString) -> NamedTuple

The Newton steady state of the training run in `directory`, read under the names of the
training script's `MPC_NEWTON_OUTPUTS`: the one `steady` row of `css.csv`, which must
have `frozen = false` and `converged = true`, and the one cycle-0 row of
`css_performance.csv`, its `purity` and `recovery` (1). Returns `(; purity, recovery)`.
`ArgumentError` naming the file and the field otherwise (a missing or incomplete file
included). Plan Sec. 2.1, item 2.
"""
function newton_start_row(directory::AbstractString)
    css_name, performance_name = TRAINING.MPC_NEWTON_OUTPUTS.css, TRAINING.MPC_NEWTON_OUTPUTS.performance
    css_path, performance_path = joinpath(directory, css_name), joinpath(directory, performance_name)
    steady = [row for row in REPORT.read_table(css_path; complete = true) if get(row, "phase", "") == "steady"]
    length(steady) == 1 || throw(ArgumentError("$css_path: $css_name has $(length(steady)) steady rows, not 1"))
    row = only(steady)
    get(row, "frozen", nothing) == "false" ||
        throw(ArgumentError("$css_path: the steady row has frozen = $(repr(get(row, "frozen", nothing))), not false"))
    get(row, "converged", nothing) == "true" ||
        throw(ArgumentError("$css_path: the steady row has converged = $(repr(get(row, "converged", nothing))), not true"))
    rows = REPORT.read_table(performance_path; complete = true)
    zero = [r for r in rows if get(r, "cycle", "") == "0"]
    length(zero) == 1 || throw(ArgumentError("$performance_path: $performance_name has $(length(zero)) rows of cycle 0, not 1"))
    values = map(("purity", "recovery")) do name
        haskey(only(zero), name) || throw(ArgumentError("$performance_path: $performance_name has no column $name"))
        parse(Float64, only(zero)[name])
    end
    return (; purity = values[1], recovery = values[2])
end

"""
    departure_name(change::Pair) -> String

The `group.field` (or `group.field.component`) name of a departure as `config_departures`
returns it.
"""
departure_name(change::Pair) = join(string.(first(change)), ".")

"""
    expected_departures(departures_from::AbstractString, repository::AbstractString) -> Vector{Pair{String, Float64}}

The departures the source run must have, by name and factor, sorted by name: none for
`"none"`, otherwise the `[[nominal.departures]]` (`input`, `factor`) of the tracked
nominal-point file `departures_from` (relative to `repository`, `tracked_file`), in the
shape of tools/mpc_nominal_point.toml. Plan Sec. 2.1, item 3.
"""
function expected_departures(departures_from::AbstractString, repository::AbstractString)
    departures_from == "none" && return Pair{String, Float64}[]
    path = REPORT.tracked_file(repository, departures_from)
    nominal = get(TOML.parsefile(path), "nominal", nothing)
    tables = nominal isa AbstractDict ? get(nominal, "departures", nothing) : nothing
    (tables isa AbstractVector && all(t -> t isa AbstractDict && haskey(t, "input") && haskey(t, "factor"), tables)) ||
        throw(ArgumentError("[source] departures_from = $(repr(departures_from)) has no [[nominal.departures]] with input and factor"))
    return sort!([String(t["input"]) => Float64(t["factor"]) for t in tables]; by = first)
end

"""
    check_departures(run_id::AbstractString, departures::AbstractVector{<:Pair}, expected::AbstractVector{<:Pair}, departures_from::AbstractString) -> Nothing

Refuse, naming the departure and factor, a source run whose `[departures]` (as
`config_departures` returns them) differ from `expected` (`expected_departures` of
`departures_from`): a departure not expected, an expected one missing, or a different
factor (exact comparison); then a column departure (closed_loop.jl
`check_estimator_departures` for the full-state mapping) and any departure other than
`operating.*`, since the controller model carries the operating departures only. Plan
Sec. 2.1, item 3; Sec. 2.4.
"""
function check_departures(
        run_id::AbstractString, departures::AbstractVector{<:Pair}, expected::AbstractVector{<:Pair},
        departures_from::AbstractString,
    )
    found = Dict(departure_name(change) => last(change) for change in departures)
    named = Dict(expected)
    for (name, factor) in sort!(collect(found); by = first)
        haskey(named, name) || throw(
            ArgumentError(
                "source run $run_id: [departures] $name = $factor, which [source] departures_from = $(repr(departures_from)) does not name",
            ),
        )
        named[name] == factor || throw(
            ArgumentError("source run $run_id: [departures] $name = $factor, but $departures_from names $(named[name])"),
        )
    end
    for (name, factor) in sort!(collect(named); by = first)
        haskey(found, name) ||
            throw(ArgumentError("source run $run_id: $departures_from names $name = $factor, which the source run's [departures] lack"))
    end
    CLOSED_LOOP.check_estimator_departures(:full_state, departures)
    for change in departures
        first(first(change)) === :operating || throw(
            ArgumentError(
                "source run $run_id: [departures] $(departure_name(change)) is refused: the controller model carries the operating departures only",
            ),
        )
    end
    return nothing
end

"""
    saved_state_row(directory::AbstractString, cycle::Integer, label::AbstractString) -> Dict{String, String}

The one `states_index.csv` row of the training run in `directory` for `cycle` and the
point label `label`; `ArgumentError` naming both otherwise.
"""
function saved_state_row(directory::AbstractString, cycle::Integer, label::AbstractString)
    rows = REPORT.read_table(joinpath(directory, "states_index.csv"); complete = true)
    found = [row for row in rows if get(row, "cycle", "") == string(cycle) && get(row, "label", "") == label]
    length(found) == 1 || throw(
        ArgumentError("source run $(basename(directory)): states_index.csv has $(length(found)) records labelled $label for cycle $cycle, not 1"),
    )
    return only(found)
end

"""
    decision_taus(timing::DecisionTiming, decision::CycleDecision, bounds::DecisionBounds, recording::AbstractVector{<:Real}, t_press::Real) -> Vector{Real}

The τ (s) of the sample points a cycle under `PrecommittedPolicy(decision)` records that
are admissible for `decision`: the cycle start −t_press (s), the start of adsorption 0,
the decision points of `next_decision_time` from the initial plan `decision` (no delay)
and the `recording` times (s), each kept if τ + t_solve ≤ t_ads. Plan Sec. 2.3;
mpc-interface plan Sec. 2.4 rules 1-3.
"""
function decision_taus(
        timing::DecisionTiming, decision::CycleDecision, bounds::DecisionBounds, recording::AbstractVector{<:Real},
        t_press::Real,
    )
    taus = Real[-t_press; zero(t_press); decision_points(timing, decision, bounds); recording]
    return filter(tau -> tau + timing.t_solve <= decision.t_ads, taus)
end

"""
    decision_points(timing::DecisionTiming, decision::CycleDecision, bounds::DecisionBounds) -> Vector{Real}

The decision points τ (s) of a cycle under `PrecommittedPolicy(decision)`: the sequence of
`next_decision_time` from the initial plan `decision` (no delay). Mpc-interface plan Sec.
2.4 rules 1 and 3.
"""
function decision_points(timing::DecisionTiming, decision::CycleDecision, bounds::DecisionBounds)
    points = Real[]
    previous = nothing
    while (next = next_decision_time(timing, previous, decision, bounds)) !== nothing
        push!(points, next)
        previous = next
    end
    return points
end

"""
    counted_taus(common::AbstractVector{<:Real}, timing::DecisionTiming, decisions::AbstractVector{<:CycleDecision}, bounds::DecisionBounds, recording::AbstractVector{<:Real}) -> Tuple{Vector{Float64}, Vector{Float64}}

Sec. 5's split of the common τ (s): those that are a decision point of some decision
(`decision_points`) or a `recording` time (s), where contradictions are counted (the
launch decision points and the mid-adsorption recording point), and the others (the cycle
start and the start of adsorption), reported in a separate block. Plan Sec. 5.
"""
function counted_taus(
        common::AbstractVector{<:Real}, timing::DecisionTiming, decisions::AbstractVector{<:CycleDecision},
        bounds::DecisionBounds, recording::AbstractVector{<:Real},
    )
    points = Set(Float64.([reduce(vcat, [decision_points(timing, d, bounds) for d in decisions]); recording]))
    counted = Float64[tau for tau in common if Float64(tau) in points]
    return counted, Float64[tau for tau in common if !(Float64(tau) in points)]
end

"""
    recorded_common_taus(cycles::AbstractVector{<:NamedTuple}) -> Vector{Float64}

The sorted τ (s) of the points recorded in every one of `cycles` (plant cycles with their
`cycle_points`) that are sample points admissible for that cycle's decision: the common
τ set from the records, plan Sec. 2.3, against which `common_taus` (from the timing) is
checked.
"""
function recorded_common_taus(cycles::AbstractVector{<:NamedTuple})
    sets = [Set(Float64(q.tau) for q in cycle.points if q.sample && q.admissible) for cycle in cycles]
    return sort!(collect(intersect(sets...)))
end

"""
    common_taus(timing::DecisionTiming, decisions::AbstractVector{<:CycleDecision}, bounds::DecisionBounds, recording::AbstractVector{<:Real}, t_press::Real) -> Vector{Float64}

The sorted τ (s) admissible for every decision of `decisions` (`decision_taus`), from the
timing alone. Plan Sec. 2.3.
"""
function common_taus(
        timing::DecisionTiming, decisions::AbstractVector{<:CycleDecision}, bounds::DecisionBounds,
        recording::AbstractVector{<:Real}, t_press::Real,
    )
    sets = [Set(Float64.(decision_taus(timing, d, bounds, recording, t_press))) for d in decisions]
    return sort!(collect(intersect(sets...)))
end

"""
    layout_bound(deviations::AbstractString, runs_root::AbstractString, record::AbstractString, machine::AbstractString) -> NamedTuple

C4's bound: the pilot report cited in the Evidence column (the last) of the row `record`
of the deviations log at `deviations`, which must cite exactly one distinct
`mpc_training_report_*` ID there, and from its `pairs.csv` under `runs_root` the one row
of kind `layout` with `first_machine` and `second_machine` both `machine`. Returns `(;
report_id, max_abs_diff_Pu, max_abs_diff_Re)` (1). `ArgumentError` for no or two rows
`record`, no or two cited IDs, a missing column of `LAYOUT_COLUMNS`, and no or two
matching rows. Plan Sec. 2.1, Sec. 4 C4.
"""
function layout_bound(deviations::AbstractString, runs_root::AbstractString, record::AbstractString, machine::AbstractString)
    rows = [line for line in eachline(deviations) if startswith(line, "| $record |")]
    length(rows) == 1 || throw(ArgumentError("$deviations has $(length(rows)) rows $record, not 1"))
    fields = strip.(split(only(rows), '|'))
    evidence = fields[end - 1]
    ids = unique(m.match for m in eachmatch(LAYOUT_REPORT_ID, evidence))
    length(ids) == 1 || throw(
        ArgumentError("$deviations: the Evidence column of $record cites $(length(ids)) mpc_training_report_* runs ($(join(ids, ", "))), not 1"),
    )
    report_id = String(only(ids))
    path = joinpath(runs_root, report_id, "pairs.csv")
    rows = REPORT.read_table(path; complete = true)
    for column in LAYOUT_COLUMNS
        all(row -> haskey(row, column), rows) || throw(ArgumentError("$path has no column $column"))
    end
    matching = [row for row in rows if row["kind"] == "layout" && row["first_machine"] == machine && row["second_machine"] == machine]
    length(matching) == 1 ||
        throw(ArgumentError("$path has $(length(matching)) rows of kind layout on machine $(repr(machine)), not 1"))
    row = only(matching)
    return (; report_id, max_abs_diff_Pu = parse(Float64, row["max_abs_diff_Pu"]), max_abs_diff_Re = parse(Float64, row["max_abs_diff_Re"]))
end

"""
    layout_check(newton::NamedTuple, outcome::NamedTuple, bound::NamedTuple) -> Vector{NamedTuple}

C4's rows for items "Pu" and "Re": `(; item, value, bound, status)`, value
|outcome.Pu − newton.purity| (and Re against recovery, 1), bound the layout bound's
`max_abs_diff_Pu` (`max_abs_diff_Re`), status "pass" if the value is at most the bound,
else "flagged" (recorded, never refused). Plan Sec. 4 C4.
"""
function layout_check(newton::NamedTuple, outcome::NamedTuple, bound::NamedTuple)
    rows = NamedTuple[]
    for (item, value, limit) in (
            ("Pu", abs(outcome.Pu - newton.purity), bound.max_abs_diff_Pu),
            ("Re", abs(outcome.Re - newton.recovery), bound.max_abs_diff_Re),
        )
        push!(rows, (; item, value, bound = limit, status = value <= limit ? "pass" : "flagged"))
    end
    return rows
end

"""
    bitwise_equal(a::AbstractArray, b::AbstractArray) -> Bool

Whether two arrays have the same size and equal values bit for bit (`isequal` per
element, so −0.0 differs from 0.0 and NaN equals NaN).
"""
bitwise_equal(a::AbstractArray, b::AbstractArray) = size(a) == size(b) && all(k -> isequal(a[k], b[k]), eachindex(a, b))

"""
    identical_states(a::PlantState, b::PlantState) -> Bool

Whether two plant states hold the same values bit for bit, field by field, devices
included (C1). The package defines no `==` on states.
"""
function identical_states(a::PlantState, b::PlantState)
    all(name -> bitwise_equal(getfield(a.bed, name), getfield(b.bed, name)), fieldnames(BedState)) || return false
    (a.devices === nothing || b.devices === nothing) && return a.devices === b.devices
    return all(zip(a.devices, b.devices)) do (x, y)
        all(name -> bitwise_equal(collect(getfield(x, name)), collect(getfield(y, name))), fieldnames(DeviceState))
    end
end

"""
    identical_ledgers(a::Ledger, b::Ledger) -> Bool

Whether two ledgers hold the same moles, energies and durations bit for bit (C1).
"""
identical_ledgers(a::Ledger, b::Ledger) = bitwise_equal(a.n, b.n) && bitwise_equal(a.E, b.E) && bitwise_equal(a.duration, b.duration)

"""
    cycle_points(model::CycleModel, record::CycleRecord, returned::AbstractVector{<:CyclePosition}, t_solve::Real, initial_feed::FeedInput) -> Vector{NamedTuple}

Per recorded point of one cycle, in order: the point, its number `j`, τ (s, the training
script's `point_tau` on the realised step durations), whether it is a `sample` point and
`admissible` (t_ads ≥ τ + t_solve, t_solve in s), the head ledger (the running sum of
`segment_ledger` up to the segment that returned the point's position, as the training
script's `write_cycle` builds it) and the feed held there (`initial_feed` before the
first segment). Plan Sec. 2.4.
"""
function cycle_points(
        model::CycleModel, record::CycleRecord, returned::AbstractVector{<:CyclePosition}, t_solve::Real,
        initial_feed::FeedInput,
    )
    segments = record.segments
    realised = Dict(step => last(s.t_end for s in segments if s.step === step) for step in CYCLE_STEPS)
    durations = (; press = realised[:press], ads = realised[:ads], bd = realised[:bd], evac = realised[:evac])
    cumulative = accumulate((a, s) -> combine(a, segment_ledger(model, s)), segments; init = TRAINING.zero_ledger())
    return map(enumerate(record.points)) do (j, point)
        n = something(findlast(==(point.position), returned), 0)
        tau = TRAINING.point_tau(point, durations)
        sample = point.label in SAMPLE_LABELS
        (;
            point, j, tau, sample, admissible = sample && record.decision.t_ads >= tau + t_solve,
            head = n == 0 ? TRAINING.zero_ledger() : cumulative[n], feed = n == 0 ? initial_feed : segments[n].feed_input,
        )
    end
end

"""
    common_point(cycle::NamedTuple, tau::Real) -> NamedTuple

The one admissible sample point of `cycle` (a plant cycle with its `cycle_points`) at τ =
`tau` (s); an error naming the decision and τ otherwise.
"""
function common_point(cycle::NamedTuple, tau::Real)
    found = [q for q in cycle.points if q.sample && q.admissible && q.tau == tau]
    length(found) == 1 ||
        error("the $(cycle.label) cycle has $(length(found)) admissible sample points at tau = $tau s, not 1 (C1)")
    return only(found)
end

"""
    prediction_boundaries(tau::Real, t_solve::Real, decision::CycleDecision) -> Vector{Float64}

The boundaries the MPC gives a prediction from τ (s): `filter(b -> b < t_ads, [τ +
t_solve])` from adsorption (τ ≥ 0), as `plan` and `predicted_outcome` of
src/plant/controller.jl set them; none from pressurisation, where the effect time lies
outside the admitted window (`check_prediction`) and the MPC never plans. Plan Sec. 2.4.
"""
function prediction_boundaries(tau::Real, t_solve::Real, decision::CycleDecision)
    tau >= 0 || return Float64[]
    return filter(b -> b < decision.t_ads, Float64[tau + t_solve])
end

"""
    later_ads_ends(record::CycleRecord, position::CyclePosition) -> Vector{Float64}

The plant's later adsorption segment ends (s, adsorption-local) after `position`, strictly
inside (elapsed, t_ads), elapsed 0 from pressurisation: the boundaries of C2's
self-prediction. Plan Sec. 4 C2.
"""
function later_ads_ends(record::CycleRecord, position::CyclePosition)
    elapsed = position.step === :ads ? position.elapsed : zero(position.elapsed)
    return Float64[s.t_end for s in record.segments if s.step === :ads && elapsed < s.t_end < record.decision.t_ads]
end

"""
    css_drift(start::PlantState, stop::PlantState) -> Vector{Tuple{String, Float64}}

C6: per bed field, the largest absolute change from `start` to `stop` divided by the
largest absolute value at `start` (1). Plan Sec. 4 C6, a diagnostic.
"""
function css_drift(start::PlantState, stop::PlantState)
    return [
        (String(name), maximum(abs.(getfield(stop.bed, name) .- getfield(start.bed, name))) / maximum(abs.(getfield(start.bed, name))))
            for name in fieldnames(BedState)
    ]
end

"""
    cell(value::Any) -> Any

A CSV cell: empty for `nothing`, `value` otherwise (written with `string` by `csv_line`).
"""
cell(value::Any) = value === nothing ? "" : value

"""
    check_line(check::AbstractString, level::AbstractString, tau::Any, item::AbstractString, value::Any, bound::Any, status::AbstractString) -> String

One `checks.csv` line.
"""
check_line(
    check::AbstractString, level::AbstractString, tau::Any, item::AbstractString, value::Any, bound::Any,
    status::AbstractString,
) = TRAINING.csv_line(Any[check, level, cell(tau), item, cell(value), cell(bound), status])

"""
    plant_cycle(model::CycleModel, x0::PlantState, label::AbstractString, decision::CycleDecision, settings::NamedTuple, feed::FeedTrajectory) -> NamedTuple

One plant cycle from `x0` at the cycle start under `PrecommittedPolicy(decision)` with the
source's timing, measurements and recording times and the held `feed` (plan Sec. 2.2):
`(; label, decision, state, record, returned, timed, points)`, the state it returns, its
record, the positions its segments returned in order, the `@timed` cost and its
`cycle_points`.
"""
function plant_cycle(
        model::CycleModel, x0::PlantState, label::AbstractString, decision::CycleDecision, settings::NamedTuple,
        feed::FeedTrajectory,
    )
    returned = CyclePosition[]
    hook = (given::CyclePosition, at::CyclePosition) -> (push!(returned, at); nothing)
    timed = @timed run_cycle(
        model, x0, CyclePosition(1, :press, 0.0), PrecommittedPolicy(decision), nothing;
        settings.timing, feed, t_run = 0.0, settings.measurements, settings.recording, state_access = false,
        segment_hook = hook,
    )
    state, _, _, record = timed.value
    points = cycle_points(model, record, returned, settings.timing.t_solve, feed_at(feed, 0.0))
    return (; label = String(label), decision, state, record, returned, timed, points)
end

"""
    read_source(settings::NamedTuple, runs_root::AbstractString, repository::AbstractString) -> NamedTuple

Every input of the run, read and checked before anything is simulated (plan Sec. 2.1):
the batch (`load_batch`) and its member run (`member_run`: finished, label, commit,
clean, on origin/main); its Newton steady state (`newton_start_row`); its departures
against `[source] departures_from` (`check_departures`); its training settings
(`mpc_training_settings` of its config.toml), which must be excited; the saved state at
the `point_label` record of `cycle`; the decisions d0 and d0 ± h (h the first
`[excitation]` amplitudes, s and Pa), each within the run's bounds (`check_decision`);
the level cells, at most the plant's; the common τ (`common_taus`), not empty; C4's
bound (`layout_bound` of `[checks]`); and the controller parameters, the case with the
operating departures only.
"""
function read_source(settings::NamedTuple, runs_root::AbstractString, repository::AbstractString)
    s = settings.source
    batch = REPORT.load_batch(runs_root, s.batch)
    run = REPORT.member_run(runs_root, batch, s.label)
    newton = newton_start_row(run.directory)
    departures = TRAINING.config_departures(run.config)
    expected = expected_departures(s.departures_from, repository)
    check_departures(run.run_id, departures, expected, s.departures_from)
    training = TRAINING.mpc_training_settings(run.config)
    training.policy === :excited || throw(
        ArgumentError("source run $(run.run_id): [perturbation] from = \"source_excitation_smallest\" needs an excited source, its policy is $(training.policy)"),
    )
    saved = saved_state_row(run.directory, s.cycle, s.point_label)
    state_file = joinpath(run.directory, saved["file"])
    x0 = read_state(state_file, parse(Int, saved["record"]), training.ncells)
    p = training.p
    d0 = nominal_decision(p)
    h_t, h_P = training.excitation.amplitude_t_ads[1], training.excitation.amplitude_P_I[1]
    decisions = Dict(
        "nominal" => d0, "t_ads_minus" => CycleDecision(d0.t_ads - h_t, d0.P_I),
        "t_ads_plus" => CycleDecision(d0.t_ads + h_t, d0.P_I), "P_I_minus" => CycleDecision(d0.t_ads, d0.P_I - h_P),
        "P_I_plus" => CycleDecision(d0.t_ads, d0.P_I + h_P),
    )
    for label in DECISION_LABELS
        check_decision(decisions[label], p.operating, training.bounds)
    end
    for level in settings.levels
        level.numerics.ncells <= training.ncells || throw(
            ArgumentError("[[levels]] $(level.label): ncells = $(level.numerics.ncells) is above the plant's $(training.ncells) cells"),
        )
    end
    common = common_taus(training.timing, [decisions[l] for l in DECISION_LABELS], training.bounds, training.recording, p.operating.t_press)
    isempty(common) && throw(ArgumentError("source run $(run.run_id): the common τ set of the five decisions is empty"))
    deviations = REPORT.tracked_file(repository, DEVIATIONS_FILE)
    bound = layout_bound(deviations, runs_root, settings.record, settings.machine)
    operating_only = filter(change -> first(first(change)) === :operating, departures)
    p_controller, _ = apply_departures(TRAINING.case_parameters(run.config), operating_only)
    return (;
        batch, run, newton, departures, expected, training, saved, state_file, x0, p, d0, h_t, h_P, decisions,
        common, bound, p_controller,
    )
end

"""
    source_record(source::NamedTuple, runs_root::AbstractString) -> Dict{String, Any}

The record of `source.toml`: batch, label, run ID, commit, host and CPU of the source run;
the state file, record and cell count; the SHA-256 of the state file and of the run's
config.toml; the Newton steady state's purity and recovery (1); the run's departures and
the expected ones (input and factor); the layout report and its bound.
"""
function source_record(source::NamedTuple, runs_root::AbstractString)
    (; run, saved, newton, bound) = source
    provenance = run.provenance
    tables = (pairs::AbstractVector) -> [Dict{String, Any}("input" => first(p), "factor" => last(p)) for p in pairs]
    return Dict{String, Any}(
        "batch" => source.batch.id, "label" => run.label, "run_id" => run.run_id, "commit" => provenance["commit"],
        "hostname" => get(provenance, "hostname", ""), "cpu_model" => get(provenance, "cpu_model", ""),
        "state_file" => saved["file"], "state_record" => parse(Int, saved["record"]), "ncells" => source.training.ncells,
        "state_sha256" => REPORT.file_sha256(source.state_file),
        "config_sha256" => REPORT.file_sha256(joinpath(run.directory, "config.toml")),
        "css_purity" => newton.purity, "css_recovery" => newton.recovery,
        "departures" => tables([departure_name(c) => last(c) for c in source.departures]),
        "expected_departures" => tables(source.expected), "layout_report" => bound.report_id,
        "layout_max_abs_diff_Pu" => bound.max_abs_diff_Pu, "layout_max_abs_diff_Re" => bound.max_abs_diff_Re,
        "runs_root" => runs_root,
    )
end

"""
    write_plant_outputs(run::CO2CaptureAdsorptionModels.Run, cycles::AbstractVector{<:NamedTuple}, source::NamedTuple, common::AbstractVector{<:Real}) -> Nothing

Append `plant_cycles.csv` and `points.csv` for the five plant cycles, in the order of
`DECISION_LABELS`; a point's boundary is the one its predictions get (`common` points
only).
"""
function write_plant_outputs(
        run::CO2CaptureAdsorptionModels.Run, cycles::AbstractVector{<:NamedTuple}, source::NamedTuple,
        common::AbstractVector{<:Real},
    )
    t_solve, p = source.training.timing.t_solve, source.p
    for cycle in cycles
        (; record, timed) = cycle
        outcome = cycle_outcome(record.ledger, p)
        append_output(
            run, "plant_cycles.csv", TRAINING.csv_line(
                Any[
                    cycle.label, last(s.t_end for s in record.segments if s.step === :ads), record.decision.P_I, outcome.Pu,
                    outcome.Re, outcome.beta, outcome.E_T, outcome.productivity, record.residual[1], record.residual[2],
                    record.bound, join(string.(plan.status for plan in record.plans), ';'), length(record.segments),
                    join(("$(at.step):$(at.elapsed)" for at in cycle.returned), ';'),
                    sum(s -> length(s.dt), record.segments), timed.time, timed.compile_time, Int(Sys.maxrss()),
                ],
            ),
        )
        lines = String[]
        for q in cycle.points
            point = q.point
            is_common = q.sample && q.admissible && q.tau in common
            boundary = is_common ? prediction_boundaries(q.tau, t_solve, cycle.decision) : Float64[]
            (; gas, adsorbed) = point.inventory
            push!(
                lines, TRAINING.csv_line(
                    Any[
                        cycle.label; q.j; point.label; point.position.step; point.position.elapsed; point.t_run; q.tau;
                        q.admissible; is_common; gas[1]; gas[2]; adsorbed[1]; adsorbed[2]; point.temperatures.bed;
                        point.temperatures.wall; q.feed.y_feed; q.feed.v_feed; isempty(boundary) ? "" : only(boundary);
                        TRAINING.ledger_values(q.head)
                    ],
                ),
            )
        end
        append_output(run, "points.csv", join(lines))
    end
    return nothing
end

"""
    check_c1(run::CO2CaptureAdsorptionModels.Run, cycles::AbstractVector{<:NamedTuple}, common::AbstractVector{<:Real}) -> Nothing

C1: at every common τ, the five cycles' states (`identical_states`), positions, head
ledgers (`identical_ledgers`) and held feeds equal the nominal cycle's; one checks.csv row
per τ, then an error if any differs. Plan Sec. 4 C1.
"""
function check_c1(run::CO2CaptureAdsorptionModels.Run, cycles::AbstractVector{<:NamedTuple}, common::AbstractVector{<:Real})
    failed = Float64[]
    for tau in common
        points = [common_point(cycle, tau) for cycle in cycles]
        reference = first(points)
        same = count(points) do q
            identical_states(q.point.state, reference.point.state) && q.point.position == reference.point.position &&
                identical_ledgers(q.head, reference.head) && q.feed == reference.feed
        end
        status = same == length(points) ? "pass" : "fail"
        status == "pass" || push!(failed, tau)
        append_output(run, "checks.csv", check_line("C1", "", tau, "identical_cycles", same, length(points), status))
    end
    isempty(failed) || error("C1: the five plant cycles differ at tau = $(join(failed, ", ")) s")
    return nothing
end

"""
    check_c2(run::CO2CaptureAdsorptionModels.Run, model::CycleModel, nominal::NamedTuple, common::AbstractVector{<:Real}, p::Haghpanah2013Parameters) -> Nothing

C2: from the nominal cycle's state at every common τ, `predict_cycle` on the plant model
with d0, the held feed, the head ledger and the plant's later adsorption segment ends as
boundaries (`later_ads_ends`) gives the cycle's Pu, Re and beta bit for bit; rows of
`self_check.csv` and `checks.csv`, then an error if any differs. Plan Sec. 4 C2.
"""
function check_c2(
        run::CO2CaptureAdsorptionModels.Run, model::CycleModel, nominal::NamedTuple, common::AbstractVector{<:Real},
        p::Haghpanah2013Parameters,
    )
    outcome = cycle_outcome(nominal.record.ledger, p)
    failed = Float64[]
    for tau in common
        q = common_point(nominal, tau)
        boundaries = later_ads_ends(nominal.record, q.point.position)
        predicted = predict_cycle(model, q.point.state, q.point.position, q.head, nominal.decision, q.feed; cycles = 1, boundaries).cycle.outcome
        identical = (predicted.Pu, predicted.Re, predicted.beta) === (outcome.Pu, outcome.Re, outcome.beta)
        identical || push!(failed, tau)
        append_output(
            run, "self_check.csv",
            TRAINING.csv_line(Any[tau, join(string.(boundaries), ';'), predicted.Pu, predicted.Re, predicted.beta, identical]),
        )
        append_output(run, "checks.csv", check_line("C2", "", tau, "Pu_Re_beta", nothing, nothing, identical ? "pass" : "fail"))
    end
    isempty(failed) || error("C2: the self-prediction differs from the plant at tau = $(join(failed, ", ")) s")
    return nothing
end

"""
    level_predictions(run::CO2CaptureAdsorptionModels.Run, level::NamedTuple, source::NamedTuple, plant::CycleModel, nominal::NamedTuple, common::AbstractVector{<:Real}) -> Dict{Tuple{Float64, String}, NamedTuple}

The predictions of one level: a new controller model (`cycle_model` of the controller
parameters, the level's numerics and the source's bounds); at every common τ, the
nominal cycle's state there restricted onto the controller grid (`restrict_state`), and
for each decision `predict_cycle` from it with the point's position, head ledger and held
feed and `prediction_boundaries`. Appends `predictions.csv` and C5's rows of `checks.csv`
(the relative gaps of the bed's gas and adsorbed CO2 between the mapped and the plant
state, `bed_inventory`, and max_j |y_1j + y_2j − 1| of the plant state). Returns the
outcomes by (τ, decision label). Plan Secs. 2.4, 4 C5.
"""
function level_predictions(
        run::CO2CaptureAdsorptionModels.Run, level::NamedTuple, source::NamedTuple, plant::CycleModel,
        nominal::NamedTuple, common::AbstractVector{<:Real},
    )
    (; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator) = level.numerics
    model = cycle_model(
        source.p_controller; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator,
        bounds = source.training.bounds,
    )
    t_solve = source.training.timing.t_solve
    outcomes = Dict{Tuple{Float64, String}, NamedTuple}()
    for tau in common
        q = common_point(nominal, tau)
        x = q.point.state
        mapped = restrict_state(model, x)
        plant_inventory, coarse = bed_inventory(plant, x), bed_inventory(model, mapped)
        for (item, value) in (
                ("gas_CO2_relative_gap", abs(coarse.gas[1] - plant_inventory.gas[1]) / abs(plant_inventory.gas[1])),
                ("adsorbed_CO2_relative_gap", abs(coarse.adsorbed[1] - plant_inventory.adsorbed[1]) / abs(plant_inventory.adsorbed[1])),
                ("mole_fraction_sum_deviation", maximum(j -> abs(x.bed.y[1, j] + x.bed.y[2, j] - 1), axes(x.bed.y, 2))),
            )
            append_output(run, "checks.csv", check_line("C5", level.label, tau, item, value, nothing, "recorded"))
        end
        position = CyclePosition(q.point.position.cycle, q.point.position.step, q.point.position.elapsed)
        for label in DECISION_LABELS
            decision = source.decisions[label]
            boundaries = prediction_boundaries(tau, t_solve, decision)
            timed = @timed predict_cycle(model, mapped, position, q.head, decision, q.feed; cycles = 1, boundaries)
            predicted = timed.value.cycle
            outcome = predicted.outcome
            outcomes[(Float64(tau), label)] = outcome
            append_output(
                run, "predictions.csv", TRAINING.csv_line(
                    Any[
                        level.label, tau, label, decision.t_ads, decision.P_I, ncells, max_dt, first_dt, min_dt,
                        isempty(boundaries) ? "" : only(boundaries), outcome.Pu, outcome.Re, outcome.beta, outcome.E_T,
                        outcome.productivity, length(predicted.segments), sum(s -> length(s.dt), predicted.segments),
                        timed.time, timed.compile_time, Int(Sys.maxrss()),
                    ],
                ),
            )
        end
    end
    return outcomes
end

"""
    gain_line(model::AbstractString, tau::Any, output::AbstractString, lever::AbstractString, h::Real, triple::AbstractVector{<:Real}, g::NamedTuple, comparison::AbstractString) -> String

One `gains.csv` line (`kind` `one_cycle`).
"""
gain_line(
    model::AbstractString, tau::Any, output::AbstractString, lever::AbstractString, h::Real,
    triple::AbstractVector{<:Real}, g::NamedTuple, comparison::AbstractString,
) = TRAINING.csv_line(
    Any[
        "one_cycle", model, cell(tau), output, lever, h, triple..., g.central, g.forward, g.backward, g.resolution,
        g.resolved, comparison,
    ],
)

"""
    write_gains(run::CO2CaptureAdsorptionModels.Run, plant::Dict{String, <:NamedTuple}, levels::AbstractVector, predictions::AbstractVector, source::NamedTuple, common::AbstractVector{<:Real}) -> NamedTuple

Append `gains.csv`: per output (Pu, Re, beta) and lever, the plant's one-cycle gain
(`gain_estimates` of its minus, nominal and plus outcomes, at amplitude h), then per level
and common τ the controller's, with rule (i)'s `sign_comparison` against the plant, each
side evaluated when its three values are finite. Returns `(; plant_sides, comparisons)`:
the plant's side `(; evaluated, central, resolved)` by (output, lever), and per level row
`(; level, tau, output, lever, comparison)`, as written. Plan Sec. 2.5.
"""
function write_gains(
        run::CO2CaptureAdsorptionModels.Run, plant::Dict{String, <:NamedTuple}, levels::AbstractVector,
        predictions::AbstractVector, source::NamedTuple, common::AbstractVector{<:Real},
    )
    h = Dict("t_ads" => source.h_t, "P_I" => source.h_P)
    labels = (lever::AbstractString) -> ("$(lever)_minus", "nominal", "$(lever)_plus")
    lines = String[]
    plant_sides = Dict{Tuple{String, String}, NamedTuple}()
    for output in GAIN_OUTPUTS, lever in LEVERS
        triple = [getfield(plant[label], Symbol(output)) for label in labels(lever)]
        g = REPORT.gain_estimates(triple..., h[lever])
        plant_sides[(output, lever)] = (; evaluated = all(isfinite, triple), g.central, g.resolved)
        push!(lines, gain_line("plant", nothing, output, lever, h[lever], triple, g, ""))
    end
    comparisons = NamedTuple[]
    for (level, outcomes) in zip(levels, predictions), tau in common, output in GAIN_OUTPUTS, lever in LEVERS
        triple = [getfield(outcomes[(Float64(tau), label)], Symbol(output)) for label in labels(lever)]
        g = REPORT.gain_estimates(triple..., h[lever])
        side = (; evaluated = all(isfinite, triple), g.central, g.resolved)
        comparison = REPORT.sign_comparison(side, plant_sides[(output, lever)])
        push!(comparisons, (; level = level.label, tau = Float64(tau), output, lever, comparison))
        push!(lines, gain_line(level.label, tau, output, lever, h[lever], triple, g, comparison))
    end
    append_output(run, "gains.csv", join(lines))
    return (; plant_sides, comparisons)
end

"""
    reading_record(levels::AbstractVector, plant_sides::AbstractDict, comparisons::AbstractVector, counted::AbstractVector{<:Real}, uncounted::AbstractVector{<:Real}) -> Dict{String, Any}

Sec. 5's reading rule, the record of `reading.toml`: `label` (`READING_LABEL`); the counted
and uncounted τ (s, `counted_taus`); per output of `READING_OUTPUTS` and lever, whether the
plant's gain is resolved (evaluated and outside its resolution) and its `reading`, "no
reading" if not; per level its max_dt (s) and the number of (τ, output, lever) triples of
`READING_OUTPUTS` whose comparison (`write_gains`) is "contradiction", at the counted τ and,
separately, at the uncounted τ; and the coarsest level (largest max_dt, the first in
`[[levels]]` order on a tie) with no contradiction at a counted τ, with its max_dt, or
"none" if no level qualifies or no pair has a resolved plant gain. A contradiction needs a
resolved gain on both sides (`sign_comparison`), so the count covers the resolved pairs
only. Not a recommendation: re-check at d55d5ad, item 1. Plan Sec. 5; official-runs plan
Sec. 3.5, amendment 2026-12-27, "Reading rule".
"""
function reading_record(
        levels::AbstractVector, plant_sides::AbstractDict, comparisons::AbstractVector,
        counted::AbstractVector{<:Real}, uncounted::AbstractVector{<:Real},
    )
    pairs = [
        Dict{String, Any}(
            "output" => output, "lever" => lever,
            "plant_resolved" => plant_sides[(output, lever)].evaluated && plant_sides[(output, lever)].resolved,
        ) for output in READING_OUTPUTS for lever in LEVERS
    ]
    for pair in pairs
        pair["reading"] = pair["plant_resolved"] ? "read" : "no reading"
    end
    contradictions = (label::AbstractString, taus::AbstractVector{<:Real}) -> count(
        c -> c.level == label && c.output in READING_OUTPUTS && c.tau in taus && c.comparison == "contradiction",
        comparisons,
    )
    rows = [
        Dict{String, Any}(
            "label" => level.label, "max_dt_s" => level.numerics.max_dt,
            "counted_contradictions" => contradictions(level.label, counted),
            "uncounted_contradictions" => contradictions(level.label, uncounted),
        ) for level in levels
    ]
    candidates = any(pair -> pair["plant_resolved"], pairs) ? filter(row -> row["counted_contradictions"] == 0, rows) : Dict{String, Any}[]
    coarsest = isempty(candidates) ? nothing : candidates[argmax([row["max_dt_s"] for row in candidates])]
    return Dict{String, Any}(
        "label" => READING_LABEL, "counted_tau_s" => Float64.(counted), "uncounted_tau_s" => Float64.(uncounted),
        "pairs" => pairs, "levels" => rows, "coarsest_level" => coarsest === nothing ? "none" : coarsest["label"],
        "coarsest_max_dt_s" => coarsest === nothing ? "none" : coarsest["max_dt_s"],
    )
end

"""
    write_gp_inputs(run::CO2CaptureAdsorptionModels.Run, cycles::AbstractVector{<:NamedTuple}, plant::Dict{String, <:NamedTuple}, model::CycleModel, source::NamedTuple, common::AbstractVector{<:Real}) -> Nothing

Append `gp_inputs.csv`, one row per common τ and decision (plan Sec. 2.6): the decision,
the feed held at the point of its cycle, N_bed,CO2 = gas + adsorbed CO2 of `bed_inventory`
(mol) and `mean_temperatures` (K) of its state, the previous decision `nominal_decision(p)`,
`Pu_previous_newton` (`newton_start_row`) and `Pu_previous_interface` (the nominal plant
cycle's Pu), and the cycle's Pu, Re and beta.
"""
function write_gp_inputs(
        run::CO2CaptureAdsorptionModels.Run, cycles::AbstractVector{<:NamedTuple}, plant::Dict{String, <:NamedTuple},
        model::CycleModel, source::NamedTuple, common::AbstractVector{<:Real},
    )
    previous = nominal_decision(source.p)
    lines = String[]
    for tau in common, cycle in cycles
        q = common_point(cycle, tau)
        x = q.point.state
        inventory, temperatures = bed_inventory(model, x), mean_temperatures(x.bed)
        outcome = plant[cycle.label]
        push!(
            lines, TRAINING.csv_line(
                Any[
                    tau, cycle.label, cycle.decision.t_ads, cycle.decision.P_I, q.feed.y_feed, q.feed.v_feed,
                    inventory.gas[1] + inventory.adsorbed[1], temperatures.bed, temperatures.wall, previous.t_ads,
                    previous.P_I, source.newton.purity, plant["nominal"].Pu, outcome.Pu, outcome.Re, outcome.beta,
                ],
            ),
        )
    end
    append_output(run, "gp_inputs.csv", join(lines))
    return nothing
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root(), runs_root::AbstractString = root) -> String

Run the one-cycle comparison of the config at `config_path` in a new run directory under
`root` and return it. The source batch, its run and the layout report are read from
`runs_root`, the tracked files (`[source] departures_from`, docs/deviations.md) from
`repository`, which also gives the provenance. Before the run directory is made, the
config is checked (`onecycle_settings`), the threads set (`apply_execution`) and every
input read and checked (`read_source`), so that a refused input leaves no run directory.
Then the five plant cycles (`plant_cycle`), whose common τ from the records
(`recorded_common_taus`) must equal the timing's (an error otherwise), C1 and C2, which end the run with an error
(no `end_time`) if they fail, C3 (each cycle's CO2 and N2 balance residual against its
bound), C4 (`layout_check` of the nominal cycle against the Newton steady state), C6
(`css_drift` of the nominal cycle), the predictions of each level with C5
(`level_predictions`), the gains, Sec. 5's reading (`reading_record`) and the GP inputs.
Plan Secs. 2-5.
"""
function main(
        config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root(),
        runs_root::AbstractString = root,
    )
    config = TOML.parsefile(config_path)
    settings = onecycle_settings(config)
    TRAINING.apply_execution(config)
    source = read_source(settings, runs_root, repository)
    (; training, p, common) = source
    plant_model = TRAINING.training_model(training)
    feed = constant_feed(nominal_feed(p))
    built = time()

    run = start_run("onecycle_gains", config_path; root, repository, departures = training.departures)
    TRAINING.write_load_timing(run, SCRIPT_START, LOADED, built)
    write_output(run, "source.toml", sprint(io -> TOML.print(io, source_record(source, runs_root); sorted = true)))
    departures_from = settings.source.departures_from
    tracked = departures_from == "none" ? [DEVIATIONS_FILE] : [DEVIATIONS_FILE, departures_from]
    run_files = [
        joinpath(source.run.directory, name) for name in (
                "provenance.toml", "config.toml", "states_index.csv", source.saved["file"], TRAINING.MPC_NEWTON_OUTPUTS.css,
                TRAINING.MPC_NEWTON_OUTPUTS.performance,
            )
    ]
    push!(run_files, joinpath(runs_root, source.batch.id, "batch.toml"), joinpath(runs_root, source.bound.report_id, "pairs.csv"))
    entries = Dict{String, Any}(
        "source_batch" => source.batch.id, "source_label" => source.run.label, "source_run" => source.run.run_id,
        "layout_report" => source.bound.report_id, "run_files" => REPORT.run_file_records(runs_root, run_files),
    )
    write_output(run, "inputs.toml", REPORT.inputs_text(repository, tracked; entries))
    for (file, header) in (
            ("plant_cycles.csv", PLANT_CYCLES_HEADER), ("points.csv", POINTS_HEADER), ("self_check.csv", SELF_CHECK_HEADER),
            ("predictions.csv", PREDICTIONS_HEADER), ("gains.csv", GAINS_HEADER), ("gp_inputs.csv", GP_INPUTS_HEADER),
            ("checks.csv", CHECKS_HEADER),
        )
        create_output(run, file, TRAINING.csv_header(header))
    end

    cycles = [plant_cycle(plant_model, source.x0, label, source.decisions[label], training, feed) for label in DECISION_LABELS]
    write_plant_outputs(run, cycles, source, common)
    recorded = recorded_common_taus(cycles)
    recorded == common || error(
        "the common τ set from the records, $(join(recorded, ", ")) s, differs from the timing's, $(join(common, ", ")) s (plan Sec. 2.3)",
    )
    check_c1(run, cycles, common)
    nominal = first(cycles)
    check_c2(run, plant_model, nominal, common, p)
    plant = Dict(cycle.label => cycle_outcome(cycle.record.ledger, p) for cycle in cycles)
    lines = String[]
    for cycle in cycles, (k, component) in enumerate(("CO2", "N2"))
        residual = abs(cycle.record.residual[k])
        status = residual <= cycle.record.bound ? "pass" : "flagged"
        push!(lines, check_line("C3", "", nothing, "$(cycle.label)_$(component)", residual, cycle.record.bound, status))
    end
    for row in layout_check(source.newton, plant["nominal"], source.bound)
        push!(lines, check_line("C4", "", nothing, row.item, row.value, row.bound, row.status))
    end
    for (field, value) in css_drift(source.x0, nominal.state)
        push!(lines, check_line("C6", "", nothing, field, value, nothing, "recorded"))
    end
    append_output(run, "checks.csv", join(lines))

    predictions = [level_predictions(run, level, source, plant_model, nominal, common) for level in settings.levels]
    (; plant_sides, comparisons) = write_gains(run, plant, settings.levels, predictions, source, common)
    decisions = [source.decisions[label] for label in DECISION_LABELS]
    counted, uncounted = counted_taus(common, training.timing, decisions, training.bounds, training.recording)
    reading = reading_record(settings.levels, plant_sides, comparisons, counted, uncounted)
    write_output(run, "reading.toml", sprint(io -> TOML.print(io, reading; sorted = true)))
    write_gp_inputs(run, cycles, plant, plant_model, source, common)
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/onecycle_gains.jl <config.toml>")
    main(only(ARGS))
end
