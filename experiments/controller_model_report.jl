# Report of item 5 (A)-(C) of the official runs: the controller model (N = 30) against the
# plant at the MPC nominal point (docs/plans/mpc-official-runs.md, Sec. 3.5 with its
# amendment of 2026-12-19; Sec. 7 question 4 (b); Sec. 2.2, the plant's diagnostic pair).
# Reads finished runs and writes no model result, only into its own run directory:
#
#     julia --project experiments/controller_model_report.jl experiments/configs/controller_model_report.toml
#
# (A) differences model - plant of Pu, Re, E_T and productivity at equal decisions, at each
# controller step, beside the plant's bar from the plant grid-convergence report; question
# 4 (b)'s bias against the [bias] snapshot (recorded and flagged, not refused); (B) the
# constraint location t_ads* at each step, outcome (ii) at the controller step and parent
# question 23 (b); (C) the gains of the four quantities in t_ads and P_I in both models by
# central and one-sided differences, rule (i) on the Pu gains, a resolved sign difference
# of an Re gain reported as a finding; the plant's diagnostic pair, differences only. A
# criterion, difference or gain whose inputs are absent, fail M1 or are not finite is "not
# evaluated", never passed. SI units: s, Pa, J/kg, mol/(m3 s); purity and recovery are
# fractions.
#
# Outputs: inputs.toml, runs.csv, equal_decisions.csv, bias.toml, constraint_location.csv,
# gains.csv, diagnostic_pairs.csv and criteria.csv.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: haghpanah2013_parameters, package_root, table6_operating
using TOML: TOML

# Base.include: the reports are included into a bare Module() by the tests.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "execution.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "report_inputs.jl"))

# (name, performance.csv column, unit) of each quantity the plan compares (Sec. 3.5 (A), (C)).
const QUANTITIES = (
    ("Pu", "purity", "1"), ("Re", "recovery", "1"), ("E_T", "E_T_J_per_kg", "J/kg"),
    ("productivity", "productivity_mol_m3_s", "mol/(m3 s)"),
)
# Plan Sec. 2.1, "Productivity": basis M5 (a), with a basis column, until decision 8 of
# docs/plans/haghpanah2013-reproduction.md.
const PRODUCTIVITY_BASIS = "M5 (a)"
# (lever, its departure input, unit of the amplitude) of (C).
const LEVERS = (("t_ads", "s"), ("P_I", "Pa"))
const MODELS = ("n30", "plant")
const TRACKED_INPUTS = ("design", "nominal_point", "iso_purity_design", "iso_purity_inputs", "retune_config")
const TOP_ENTRIES = ("seed", "execution", "inputs", "batches", "plant", "equal_decisions", "constraint_location", "gains", "pair")
const BATCH_ENTRIES = ("equal_decisions", "plant", "item5")
const PLANT_ENTRIES = ("label", "retune", "pg_report", "pg_combined", "pg_route", "entries")
const GAIN_ENTRIES = ("t_ads_plus", "t_ads_minus", "P_I_plus", "P_I_minus")
const PAIR_ENTRIES = ("override", "departures")
# The tables of a css_cycle run's config that make its model (with [departures]).
const MODEL_TABLES = ("seed", "case", "css", "execution", "numerics")
# The [bias] keys of tools/iso_purity_inputs.toml compared, in the order reported.
const BIAS_KEYS = (
    "status", "controller_run", "plant_run", "purity_controller", "purity_plant", "target_purity", "second_target_purity",
    "controller_frozen", "plant_frozen", "controller_performance_sha256", "controller_css_sha256",
    "plant_performance_sha256", "plant_css_sha256",
)

const RUNS_HEADER = [
    "role", "label", "run", "batch", "commit", "model", "ncells", "max_dt_s", "first_dt_s", "lever", "sign",
    "t_ads_factor", "P_I_factor", "t_ads_s", "P_I_Pa", "converged", "frozen", "fallback", "newton_iterations",
    "steady_cycle_change", "m1_ok", "status", "purity", "recovery", "E_T_J_per_kg", "productivity_mol_m3_s",
]
const EQUAL_DECISIONS_HEADER = [
    "ncells", "max_dt_s", "run", "plant_run", "quantity", "unit", "value_model", "value_plant", "m1_model", "m1_plant",
    "status", "difference", "plant_bar", "plant_bar_missing_parts", "plant_bar_within_atol_over_3", "plant_bar_note", "plant_bar_entry", "basis",
]
const CONSTRAINT_HEADER = [
    "ncells", "max_dt_s", "run", "status", "m1", "t_ads_star_s", "t_ads_below_s", "dt_resolution_s", "t_box_low_s",
    "t_box_high_s", "t_ads_star_plant_s", "plant_run", "delta_t_ads_star_s", "outcome_ii", "controller_step",
    "move_towards_plant_s", "moves_towards_plant", "purity", "recovery", "E_T_J_per_kg", "productivity_mol_m3_s",
    "productivity_basis", "monotone_purity", "monotone_recovery",
]
const GAINS_HEADER = [
    "model", "ncells", "max_dt_s", "lever", "quantity", "unit", "gain_unit", "amplitude", "amplitude_unit",
    "run_minus", "run_centre", "run_plus", "commit_minus", "commit_centre", "commit_plus", "value_minus",
    "value_centre", "value_plus", "central", "forward", "backward", "resolution", "resolved", "status", "basis",
]
const PAIRS_HEADER = [
    "model", "ncells", "max_dt_s", "flow_factor", "y_feed", "run_override", "run_departures", "m1_override",
    "m1_departures", "quantity", "unit", "value_override", "value_departures", "status", "difference", "basis",
]
const CRITERIA_HEADER = ["criterion", "status", "value", "limit", "detail"]

"""
    checked_table(parent::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}; optional::Tuple{Vararg{AbstractString}} = ()) -> AbstractDict

The table `name` of `parent` (the config or one of its tables), refusing a missing table,
a missing entry of `entries` or an entry that is neither in `entries` nor in `optional`.
"""
function checked_table(
        parent::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}};
        optional::Tuple{Vararg{AbstractString}} = (),
    )
    table = get(parent, name, nothing)
    table isa AbstractDict || throw(ArgumentError("config: no [$name] table"))
    unknown = setdiff(keys(table), entries, optional)
    isempty(unknown) || throw(ArgumentError("config [$name]: unknown entries $(sort!(collect(unknown)))"))
    absent = setdiff(entries, keys(table))
    isempty(absent) || throw(ArgumentError("config [$name]: missing entries $(sort!(collect(absent)))"))
    return table
end

"""
    string_entries(table::AbstractDict, name::AbstractString) -> Nothing

Refuse, naming the table `name`, an entry of `table` that is not a non-empty string.
"""
function string_entries(table::AbstractDict, name::AbstractString)
    for (key, value) in table
        (value isa AbstractString && !isempty(value)) ||
            throw(ArgumentError("config [$name] $key = $(repr(value)); a non-empty string is needed"))
    end
    return nothing
end

"""
    label_list(table::AbstractDict, name::AbstractString) -> Vector{String}

The `labels` of the config table `name`: a non-empty list of distinct batch member labels.
"""
function label_list(table::AbstractDict, name::AbstractString)
    labels = table["labels"]
    (labels isa AbstractVector && !isempty(labels) && all(l -> l isa AbstractString, labels) && allunique(labels)) ||
        throw(ArgumentError("config [$name] labels = $(repr(labels)); distinct member labels are needed"))
    return String.(labels)
end

"""
    report_settings(config::AbstractDict) -> NamedTuple

The checked config (its `[execution]` checked by `execution_settings`): `inputs` (the tracked files, relative to the repository, and the
optional `results_root`, the root the runs are read from when it is not the output
root), `batches` (batch IDs), `plant` (the plant member's label, the retune and the
plant grid-convergence report by run ID, the report's combination and route, and the
targets.csv entry of each quantity), the member labels of (A) and (B), those of (C)'s ±
runs per model and of the plant's diagnostic pair. Refuses missing, unknown or invalid
entries; requires the top-level `seed` of every config.
"""
function report_settings(config::AbstractDict)
    unknown = setdiff(keys(config), TOP_ENTRIES)
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(sort!(collect(unknown)))"))
    CO2CaptureAdsorptionModels.config_seed(config)
    execution_settings(config)
    inputs = checked_table(config, "inputs", TRACKED_INPUTS; optional = ("results_root",))
    string_entries(inputs, "inputs")
    batches = checked_table(config, "batches", BATCH_ENTRIES)
    string_entries(batches, "batches")
    plant = checked_table(config, "plant", PLANT_ENTRIES)
    entries = checked_table(plant, "entries", Tuple(first.(QUANTITIES)))
    string_entries(entries, "plant.entries")
    string_entries(Dict(k => v for (k, v) in plant if k != "entries"), "plant")
    equal = label_list(checked_table(config, "equal_decisions", ("labels",)), "equal_decisions")
    cells = label_list(checked_table(config, "constraint_location", ("labels",)), "constraint_location")
    gains_table = checked_table(config, "gains", MODELS)
    gains = Dict{String, Dict{String, String}}()
    for model in MODELS
        table = checked_table(gains_table, model, GAIN_ENTRIES)
        string_entries(table, "gains.$model")
        gains[model] = Dict{String, String}(table)
    end
    pair = checked_table(config, "pair", PAIR_ENTRIES)
    string_entries(pair, "pair")
    return (; inputs, batches, plant, entries, equal, cells, gains, pair = Dict{String, String}(pair))
end

"""
    clean_run(root::AbstractString, run_id::AbstractString) -> NamedTuple{(:directory, :provenance)}

The run `run_id` under the results root `root`, a single run not resolved through a
batch: refused, naming it, unless its directory exists and its provenance records an
`end_time`, `dirty = false` and `on_origin_main = true` (the experiments rule: numbers that
go into a paper come from a clean commit).
"""
function clean_run(root::AbstractString, run_id::AbstractString)
    (isempty(run_id) || basename(run_id) != run_id) && throw(ArgumentError("run ID $(repr(run_id)) must be a directory name"))
    directory = joinpath(root, run_id)
    path = joinpath(directory, "provenance.toml")
    isfile(path) || throw(ArgumentError("run $run_id: no provenance.toml under $root"))
    provenance = TOML.parsefile(path)
    haskey(provenance, "end_time") || throw(ArgumentError("run $run_id: provenance.toml has no end_time, so it did not finish"))
    check_clean(run_id, provenance)
    return (; directory, provenance)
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
    steady_state(directory::AbstractString; prefix::AbstractString = "") -> NamedTuple

The steady state of the Newton route run in `directory` (files with `prefix`): `row`, the
performance.csv row by column name (`steady_row`: cycle 0, or the last row when frozen),
`frozen`, and from css.csv's `steady` row `converged`, `fallback`, `iterations` and
`cycle_change` (as text), with `m1`, whether it passes M1 (`m1_ok`). Refuses a
`converged` other than `true` or `false`.
"""
function steady_state(directory::AbstractString; prefix::AbstractString = "")
    (; row, frozen) = steady_row(directory; prefix)
    css_path = joinpath(directory, prefix * "css.csv")
    steady = only(r for r in read_table(css_path; complete = true) if r["phase"] == "steady")
    steady["converged"] in ("true", "false") ||
        throw(ArgumentError("$css_path: steady row has converged = $(repr(steady["converged"])), not true or false"))
    converged = steady["converged"] == "true"
    return (;
        row, frozen, converged, fallback = steady["fallback"], iterations = steady["iterations"],
        cycle_change = steady["cycle_change"], m1 = m1_ok(converged, steady["fallback"]),
    )
end

"""
    member_run(root::AbstractString, batch::NamedTuple, label::AbstractString) -> NamedTuple

The run of the member `label` of `batch` (`batch_run`), clean (`check_clean`), with its
`config` (config.toml, refused naming the run when absent) and its batch ID and commit.
"""
function member_run(root::AbstractString, batch::NamedTuple, label::AbstractString)
    run = batch_run(root, batch, label)
    check_clean(run.run_id, run.provenance)
    path = joinpath(run.directory, "config.toml")
    isfile(path) || throw(ArgumentError("run $(run.run_id): no config.toml"))
    config = TOML.parsefile(path)
    return (; run..., config, batch = batch.id, commit = run.provenance["commit"])
end

"""
    css_run(root::AbstractString, batch::NamedTuple, label::AbstractString) -> NamedTuple

A css_cycle member run (`member_run`) with its `steady_state`.
"""
function css_run(root::AbstractString, batch::NamedTuple, label::AbstractString)
    run = member_run(root, batch, label)
    return (; run..., steady = steady_state(run.directory))
end

"""
    cell_run(root::AbstractString, batch::NamedTuple, label::AbstractString) -> NamedTuple

An iso_purity_cell member run (`member_run`) with its first target's record, `target`
(target1.toml: item 5 (B) bisects one target).
"""
function cell_run(root::AbstractString, batch::NamedTuple, label::AbstractString)
    run = member_run(root, batch, label)
    path = joinpath(run.directory, "target1.toml")
    isfile(path) || throw(ArgumentError("run $(run.run_id): no target1.toml"))
    return (; run..., target = TOML.parsefile(path))
end

"""
    expected_numerics(retune_numerics::AbstractDict, ncells::Integer, max_dt::Real) -> Dict{String, Any}

The `[numerics]` of a run at `ncells` and `max_dt` (s) built from the retune config's: its
own when both are the retune's, otherwise with `first_dt` = `max_dt` times the retune's
`first_dt`/`max_dt` (s), the expression of tools/plant_convergence_configs.jl and
tools/iso_purity_configs.jl `model_tables`, so that the comparison is bitwise.

Ref: [mpc-official-runs plan, Sec. 2.1 Controller model; Sec. 3.5 CM1]
"""
function expected_numerics(retune_numerics::AbstractDict, ncells::Integer, max_dt::Real)
    numerics = Dict{String, Any}(retune_numerics)
    (ncells == numerics["ncells"] && max_dt == numerics["max_dt"]) && return numerics
    first_dt = max_dt == numerics["max_dt"] ? numerics["first_dt"] : max_dt * numerics["first_dt"] / numerics["max_dt"]
    return merge(numerics, Dict{String, Any}("ncells" => ncells, "max_dt" => max_dt, "first_dt" => first_dt))
end

"""
    expected_model(retune::AbstractDict, ncells::Integer, max_dt::Real, departures::AbstractDict) -> Dict{String, Any}

The config a css_cycle run of the plan's model at `ncells`, `max_dt` (s) must have: the
retune config's seed, `[case]`, `[css]` and `[execution]`, `expected_numerics`, and
`departures` (the `[departures]` table).
"""
function expected_model(retune::AbstractDict, ncells::Integer, max_dt::Real, departures::AbstractDict)
    model = Dict{String, Any}(name => retune[name] for name in MODEL_TABLES if name != "numerics")
    model["numerics"] = expected_numerics(retune["numerics"], ncells, max_dt)
    model["departures"] = Dict{String, Any}(departures)
    return model
end

"""
    first_difference(actual::Any, expected::Any, path::AbstractString) -> Union{Nothing, String}

The first place where `actual` differs from `expected`, descending into tables, as
"`path` = actual, expected expected" (or absent), or `nothing` if they are equal. Numbers
are compared with `isequal`, so bitwise for floating point (0.0 and -0.0 differ).
"""
function first_difference(actual::Any, expected::Any, path::AbstractString)
    if actual isa AbstractDict && expected isa AbstractDict
        for key in sort!(collect(union(keys(actual), keys(expected))))
            sub = isempty(path) ? key : "$path.$key"
            haskey(actual, key) || return "$sub is absent, expected $(repr(expected[key]))"
            haskey(expected, key) || return "$sub = $(repr(actual[key])), expected absent"
            found = first_difference(actual[key], expected[key], sub)
            found === nothing || return found
        end
        return nothing
    end
    return isequal(actual, expected) ? nothing : "$path = $(repr(actual)), expected $(repr(expected))"
end

"""
    check_config(run_id::AbstractString, config::AbstractDict, expected::AbstractDict) -> Nothing

Refuse, naming the run and the first differing key with both values, a run config that
is not `expected` entry for entry, bitwise (`first_difference`). This is test CM1's
content applied to the run copies of the configs.

Ref: [mpc-official-runs plan, Sec. 3.5 Code and tests, CM1]
"""
function check_config(run_id::AbstractString, config::AbstractDict, expected::AbstractDict)
    found = first_difference(config, expected, "")
    found === nothing || throw(ArgumentError("run $run_id: config $found"))
    return nothing
end

"""
    nominal_point(design::AbstractDict, snapshot::AbstractDict, retune::AbstractDict, iso_design::AbstractDict) -> NamedTuple

The point of the report, read from the tracked inputs as tools/iso_purity_configs.jl's
`design_point` reads it: the Table 6 row of the retune config's `[case]` (`row`, t_ads in
s, P_I in Pa), the nominal factor (the snapshot's `t_ads_factor`, checked to be its one
departure, of this row's t_ads), `t_nom` = factor × row t_ads (s), the decision box in
t_ads rounded to 1e-10 s, the small excitation amplitudes `h_t` (s) and `h_P` (Pa), the
first of each `[excitation]` list (plan Sec. 3.5 (C)), the lowest 7a flow factor `f_low`
(the relation's smallest table value less `margin_sigmas` σ_f, question 2 (a), as
tools/iso_purity_configs.jl), the design
y_feed, and from the iso-purity design the controller's `ncells`, its `steps` (s; the
first is the controller's step, the file's rule), `dt_resolution` (s) and
`target_purity` (1).

Ref: [mpc-official-runs plan, Secs. 2.1, 3.5 (B), (C), 3.7, question 2 (a)]
"""
function nominal_point(design::AbstractDict, snapshot::AbstractDict, retune::AbstractDict, iso_design::AbstractDict)
    row = table6_operating(retune["case"]["P_L"])
    nominal = snapshot["nominal"]
    factor = nominal["t_ads_factor"]
    departure = only(nominal["departures"])
    (departure["input"] == "operating.t_ads" && departure["spec_value"] == row.t_ads && departure["factor"] === factor) ||
        throw(ArgumentError("the nominal snapshot's departure $(repr(departure)) is not of the row's t_ads = $(row.t_ads) s"))
    t_nom = factor * row.t_ads
    t_box = round.(t_nom .+ design["decision_offsets"]["t_ads_offset"]; digits = 10)
    length(t_box) == 2 || throw(ArgumentError("[decision_offsets] t_ads_offset must have two entries (s)"))
    feed = design["feed"]
    f_low = minimum(feed["flow_table"]) - feed["margin_sigmas"] * feed["sigma_f"]
    controller = iso_design["controller"]
    steps = Float64.(controller["max_dt"])
    (!isempty(steps) && allunique(steps)) || throw(ArgumentError("[controller] max_dt = $(repr(steps)) s; distinct steps are needed"))
    return (;
        row, factor, t_nom, t_box, f_low, steps, ncells = controller["ncells"],
        h_t = first(design["excitation"]["amplitude_t_ads"]), h_P = first(design["excitation"]["amplitude_P_I"]),
        y_design = haghpanah2013_parameters(row).operating.y_feed,
        dt_resolution = iso_design["cell"]["dt_resolution"], target_purity = iso_design["cell"]["target_purity"],
    )
end

"""
    lever_departures(point::NamedTuple, lever::AbstractString, sign::Integer) -> Dict{String, Any}

The `[departures]` of (C)'s run on `lever` (`"t_ads"` or `"P_I"`) at `sign` (+1 or -1):
`operating.t_ads` = (t_nom ± h_t)/row t_ads, or `operating.P_I` = (row P_I ± h_P)/row P_I
with `operating.t_ads` at the nominal factor; the expressions of
tools/iso_purity_configs.jl, so that the check is bitwise and h is read from the design
file, never recovered from the factors.

Ref: [mpc-official-runs plan, Sec. 3.5 (C)]
"""
function lever_departures(point::NamedTuple, lever::AbstractString, sign::Integer)
    operating = lever == "t_ads" ? Dict{String, Any}("t_ads" => (point.t_nom + sign * point.h_t) / point.row.t_ads) :
        Dict{String, Any}("t_ads" => point.factor, "P_I" => (point.row.P_I + sign * point.h_P) / point.row.P_I)
    return Dict{String, Any}("operating" => operating)
end

"""
    difference(value_model::Real, value_plant::Real) -> Real

ΔQ = Q_model - Q_plant, in the unit of Q: the sign convention of question 4 (b), Pu_30 -
Pu_plant.

Ref: [mpc-official-runs plan, Sec. 3.5 (A); Sec. 7 question 4 (b)]
"""
difference(value_model::Real, value_plant::Real) = value_model - value_plant

"""
    bias_target(purity_controller::Real, purity_plant::Real, target::Real) -> NamedTuple{(:bias, :second_target)}

Question 4 (b): `bias` = Pu_30 - Pu_plant at the nominal decisions and the second purity
target `target + bias` (1), the expression of tools/iso_purity_configs.jl
`snapshot_inputs`, so that its [bias] snapshot can be compared bitwise.

Ref: [mpc-official-runs plan, Sec. 7 question 4 (b), decided (b)]
"""
function bias_target(purity_controller::Real, purity_plant::Real, target::Real)
    return (; bias = purity_controller - purity_plant, second_target = target + (purity_controller - purity_plant))
end

"""
    gain_estimates(x_minus::Real, x_centre::Real, x_plus::Real, h::Real) -> NamedTuple{(:central, :forward, :backward, :resolution, :resolved)}

The gain of a quantity x in a lever from runs at the centre and at ± `h` (the lever's
unit): `central` = (x₊ - x₋)/(2h), `forward` = (x₊ - x₀)/h, `backward` = (x₀ - x₋)/h,
`resolution` = max(|c - f|, |c - b|) (the amendment's reading of "the spread between its
central difference and its two one-sided differences"), and `resolved`, whether |c|
exceeds the resolution (strictly). Assumes x is smooth enough in the lever over ±h for
the one-sided differences to bracket the linear behaviour.

Ref: [mpc-official-runs plan, Sec. 3.5 (C) and Criteria; amendment 2026-12-19]
"""
function gain_estimates(x_minus::Real, x_centre::Real, x_plus::Real, h::Real)
    h > 0 || throw(ArgumentError("the amplitude h = $h must be positive (s or Pa)"))
    central = (x_plus - x_minus) / (2h)
    forward = (x_plus - x_centre) / h
    backward = (x_centre - x_minus) / h
    resolution = max(abs(central - forward), abs(central - backward))
    return (; central, forward, backward, resolution, resolved = abs(central) > resolution)
end

"""
    sign_comparison(model::NamedTuple, plant::NamedTuple) -> String

Rule (i) for one gain, each side `(; evaluated, central, resolved)`: "not evaluated" if
either side is not evaluated (`evaluated`: a run fails M1 or a value is not finite); "sign
unresolved" if either gain is within its resolution;
"contradiction" if the resolved central differences have opposite signs; otherwise "no
contradiction".

Ref: [mpc-official-runs plan, Sec. 3.5 Criteria (i)]
"""
function sign_comparison(model::NamedTuple, plant::NamedTuple)
    (model.evaluated && plant.evaluated) || return "not evaluated"
    (model.resolved && plant.resolved) || return "sign unresolved"
    return sign(model.central) == sign(plant.central) ? "no contradiction" : "contradiction"
end

"""
    finding_status(comparison::AbstractString) -> String

The status of a finding row (an Re gain) from its `sign_comparison`: "resolved sign
difference" for a pair rule (i) would call a contradiction, "same sign" for one it would
not; "sign unresolved" and "not evaluated" as they are. Not a criterion: the amendment
puts a resolved sign difference of an Re gain to the user with a yes or no on extending
rule (i).

Ref: [mpc-official-runs plan, Sec. 3.5, amendment 2026-12-19]
"""
function finding_status(comparison::AbstractString)
    comparison == "contradiction" && return "resolved sign difference"
    comparison == "no contradiction" && return "same sign"
    return String(comparison)
end

"""
    constraint_outcome(status::AbstractString, m1::Bool) -> String

Where (B)'s cell puts t_ads* relative to the decision box: "outside_box" (outcome (ii))
for `infeasible_in_bounds` and `lower_end_feasible` (the amendment's reading), "inside_box"
for `found`, and "not evaluated" for `stopped_M1`, `pending` or a cell that fails M1
(`m1` false). Refuses any other status (experiments/common/iso_purity.jl
`iso_purity_chain`).

Ref: [mpc-official-runs plan, Sec. 3.5 (B), Criteria (ii); amendment 2026-12-19]
"""
function constraint_outcome(status::AbstractString, m1::Bool)
    status in ("found", "lower_end_feasible", "infeasible_in_bounds", "stopped_M1", "pending") ||
        throw(ArgumentError("unknown cell status $(repr(status))"))
    (m1 && status ∉ ("stopped_M1", "pending")) || return "not evaluated"
    return status == "found" ? "inside_box" : "outside_box"
end

"""
    moves_towards_plant(t_controller::Real, t_finer::Real, t_plant::Real, resolution::Real) -> NamedTuple{(:move, :moves)}

Parent question 23 (b): `move` = |t*_30(controller step) - t*_plant| - |t*_30(finer step) -
t*_plant| (s), and `moves`, whether the finer step moves t* towards the plant's by more
than the bisection's `resolution` (s), strictly.

Ref: [mpc-official-runs plan, Sec. 3.5 Criteria; amendment 2026-12-19]
"""
function moves_towards_plant(t_controller::Real, t_finer::Real, t_plant::Real, resolution::Real)
    move = abs(t_controller - t_plant) - abs(t_finer - t_plant)
    return (; move, moves = move > resolution)
end

"""
    plant_bar(targets::AbstractVector{<:AbstractDict}, plant::AbstractDict, entry::AbstractString, unit::AbstractString, ncells::Integer, max_dt::Real, run_id::AbstractString) -> NamedTuple

The plant's bar for one quantity from the plant grid-convergence report's targets.csv:
the one row of the config's combination and route (`plant`), the targets.csv `entry`, and
the plant's `ncells` and `max_dt` (s), whose `run` must be the plant run `run_id` and
whose `unit` must be the quantity's `unit`. Returns `bar`, `missing_parts`,
`within_atol_over_3` and `note` as the file's text.

Ref: [mpc-official-runs plan, Sec. 2.1 Plant; Sec. 3.5 Criteria, "Reported beside the plant's bar"]
"""
function plant_bar(
        targets::AbstractVector{<:AbstractDict}, plant::AbstractDict, entry::AbstractString, unit::AbstractString,
        ncells::Integer, max_dt::Real, run_id::AbstractString,
    )
    rows = filter(targets) do r
        r["combined"] == plant["pg_combined"] && r["route"] == plant["pg_route"] && r["id"] == entry &&
            r["ncells"] == string(ncells) && tryparse(Float64, r["max_dt_s"]) == max_dt
    end
    length(rows) == 1 || throw(
        ArgumentError("targets.csv of $(plant["pg_report"]) has $(length(rows)) rows of $entry at ($ncells, $max_dt s), not 1"),
    )
    row = only(rows)
    row["run"] == run_id ||
        throw(ArgumentError("targets.csv of $(plant["pg_report"]) row $entry: run $(repr(row["run"])), not the plant run $run_id"))
    row["unit"] == unit ||
        throw(ArgumentError("targets.csv of $(plant["pg_report"]) row $entry: unit $(repr(row["unit"])), not $(repr(unit))"))
    return (; bar = row["bar"], missing_parts = row["missing_parts"], within = row["within_atol_over_3"], note = row["note"])
end

"""
    by_step(runs::AbstractVector, steps::AbstractVector{<:Real}, what::AbstractString) -> Vector

`runs` (each with its `config`) ordered as the controller `steps` (s), one run per step by
its config's `[numerics] max_dt`; refuses, naming them, runs whose steps are not exactly
`steps`, and a run without `[numerics] max_dt`.
"""
function by_step(runs::AbstractVector, steps::AbstractVector{<:Real}, what::AbstractString)
    for r in runs
        numerics = get(r.config, "numerics", nothing)
        (numerics isa AbstractDict && haskey(numerics, "max_dt")) ||
            throw(ArgumentError("run $(r.run_id): no [numerics] max_dt in its config.toml"))
    end
    found = [r.config["numerics"]["max_dt"] for r in runs]
    (length(found) == length(steps) && Set(found) == Set(steps) && allunique(found)) || throw(
        ArgumentError("$what runs are at max_dt = $(repr(found)) s, not one at each controller step $(repr(steps)) s"),
    )
    return [runs[findfirst(==(s), found)] for s in steps]
end

"""
    value(run::NamedTuple, column::AbstractString) -> Float64

The steady value of the performance.csv `column` of a css run (`css_run`).
"""
value(run::NamedTuple, column::AbstractString) = run.steady.row[column]

"""
    evaluated(m1::Tuple{Vararg{Bool}}, values::Tuple{Vararg{Real}}) -> Bool

Whether a difference, gain or bias computed from `values`, read from runs whose M1
results are `m1`, is evaluated: every run passes M1 and every value is finite. Otherwise
it is "not evaluated", never passed or reported as a number.

Ref: [mpc-official-runs plan, Sec. 3.5 Criteria; Sec. 3.7 M1, amended 2026-12-16]
"""
evaluated(m1::Tuple{Vararg{Bool}}, values::Tuple{Vararg{Real}}) = all(m1) && all(isfinite, values)

"""
    check_grid_alignment(t_low_cells::Real, t_low_retune::Real, dt_resolution::Real) -> Nothing

Refuse cells whose t_ads grid, t_low_cells + j dt_resolution (s), is not the retune's,
t_low_retune + j dt_resolution (s): (t_low_cells - t_low_retune)/dt_resolution must be a
whole number, or Δt* = t*_30 - t*_plant and question 23 (b) would carry an offset of a
fraction of a step.
"""
function check_grid_alignment(t_low_cells::Real, t_low_retune::Real, dt_resolution::Real)
    steps = (t_low_cells - t_low_retune) / dt_resolution
    # The tolerance of experiments/common/iso_purity.jl `grid_steps`: far below one grid
    # step and far above the round-off of the decimal ends.
    isapprox(steps, round(steps); atol = 1.0e-6) || throw(
        ArgumentError(
            "the cells' t_ads_low = $t_low_cells s is not on the retune's grid of dt_resolution = $dt_resolution s from t_ads_low = $t_low_retune s",
        ),
    )
    return nothing
end

"""
    run_file_records(root::AbstractString, files::AbstractVector{<:AbstractString}) -> Vector{Dict{String, Any}}

The `[[run_files]]` of inputs.toml: for each run-directory file read (`files`, paths under
the results root `root`), once, in the order given, its `path` relative to `root`, its
`run` (the run or batch directory) and its `sha256`.
"""
function run_file_records(root::AbstractString, files::AbstractVector{<:AbstractString})
    return map(unique(files)) do file
        path = relpath(file, root)
        Dict{String, Any}("path" => path, "run" => first(splitpath(path)), "sha256" => file_sha256(file))
    end
end

"""
    run_row(role::AbstractString, run::NamedTuple, model::AbstractString, point::NamedTuple; lever::AbstractString = "", sign::AbstractString = "") -> Vector{Any}

The runs.csv row of a css run: its numerics, departure factors with the t_ads (s) and P_I
(Pa) they give at the Table 6 row, its steady state and the values read.
"""
function run_row(
        role::AbstractString, run::NamedTuple, model::AbstractString, point::NamedTuple;
        lever::AbstractString = "", sign::AbstractString = "",
    )
    numerics = run.config["numerics"]
    operating = get(get(run.config, "departures", Dict()), "operating", Dict())
    t_factor, P_factor = get(operating, "t_ads", nothing), get(operating, "P_I", nothing)
    s = run.steady
    return Any[
        role, run.label, run.run_id, run.batch, run.commit, model, numerics["ncells"], numerics["max_dt"], numerics["first_dt"],
        lever, sign, t_factor, P_factor, t_factor === nothing ? nothing : t_factor * point.row.t_ads,
        (P_factor === nothing ? 1 : P_factor) * point.row.P_I, s.converged, s.frozen, s.fallback, s.iterations,
        s.cycle_change, s.m1, "", (s.row[c] for (_, c, _) in QUANTITIES)...,
    ]
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Run the report for the config at `config_path` into a new run directory under `root`,
reading the runs from `root`, or from `[inputs] results_root` when the config names one,
and the tracked inputs from `repository`. Every input is read and checked before the run
directory is made, so that a refused input leaves none. Returns the run directory.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = report_settings(config)
    apply_execution(config)
    inputs = settings.inputs
    tracked = Dict(name => tracked_file(repository, inputs[name]) for name in TRACKED_INPUTS)
    runs_root = haskey(inputs, "results_root") ?
        (isabspath(inputs["results_root"]) ? inputs["results_root"] : joinpath(repository, inputs["results_root"])) : root
    design = TOML.parsefile(tracked["design"])
    snapshot = TOML.parsefile(tracked["nominal_point"])
    iso_design = TOML.parsefile(tracked["iso_purity_design"])
    iso_inputs = TOML.parsefile(tracked["iso_purity_inputs"])
    retune = TOML.parsefile(tracked["retune_config"])
    point = nominal_point(design, snapshot, retune, iso_design)
    plant_settings = settings.plant

    # The retune's accepted evaluation (plan Sec. 3.5 (A)) and t*_plant (B).
    retune_run = clean_run(runs_root, plant_settings["retune"])
    snapshot["run_id"] == plant_settings["retune"] ||
        throw(ArgumentError("$(inputs["nominal_point"]): run_id $(repr(snapshot["run_id"])), not the retune $(plant_settings["retune"])"))
    nominal_path = joinpath(retune_run.directory, "nominal.toml")
    file_sha256(nominal_path) == snapshot["nominal_toml_sha256"] ||
        throw(ArgumentError("$(inputs["nominal_point"]): nominal_toml_sha256 is not that of $nominal_path"))
    nominal = TOML.parsefile(nominal_path)
    nominal == snapshot["nominal"] || throw(ArgumentError("$(inputs["nominal_point"]): [nominal] is not $nominal_path"))
    nominal["dt_resolution_s"] == point.dt_resolution || throw(
        ArgumentError("the retune's dt_resolution_s = $(nominal["dt_resolution_s"]) s, the cells' design $(point.dt_resolution) s"),
    )
    retune_config_path = joinpath(retune_run.directory, "config.toml")
    isfile(retune_config_path) || throw(ArgumentError("run $(plant_settings["retune"]): no config.toml"))
    retune_grid = get(TOML.parsefile(retune_config_path), "retune", Dict{String, Any}())
    get(retune_grid, "dt_resolution", nothing) == point.dt_resolution || throw(
        ArgumentError(
            "run $(plant_settings["retune"]): [retune] dt_resolution = $(get(retune_grid, "dt_resolution", nothing)) s, not the cells' design $(point.dt_resolution) s",
        ),
    )
    haskey(retune_grid, "t_ads_low") || throw(ArgumentError("run $(plant_settings["retune"]): no [retune] t_ads_low (s)"))
    check_grid_alignment(point.t_box[1], retune_grid["t_ads_low"], point.dt_resolution)
    evaluation_prefix = "iter$(nominal["evaluation"])_"
    retune_steady = steady_state(retune_run.directory; prefix = evaluation_prefix)
    t_plant = nominal["t_ads_s"]

    # Runs, from batch IDs and member labels.
    batches = Dict(key => load_batch(runs_root, id) for (key, id) in settings.batches)
    plant = css_run(runs_root, batches["plant"], plant_settings["label"])
    plant_numerics = retune["numerics"]
    nominal_departures = Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => point.factor))
    plant_model = expected_model(retune, plant_numerics["ncells"], plant_numerics["max_dt"], nominal_departures)
    check_config(plant.run_id, plant.config, plant_model)
    equal = by_step([css_run(runs_root, batches["equal_decisions"], l) for l in settings.equal], point.steps, "(A)")
    for (run, step) in zip(equal, point.steps)
        check_config(run.run_id, run.config, expected_model(retune, point.ncells, step, nominal_departures))
    end
    controller = first(equal)
    cells = by_step([cell_run(runs_root, batches["item5"], l) for l in settings.cells], point.steps, "(B)")
    for (cell, step) in zip(cells, point.steps)
        expected = expected_model(retune, point.ncells, step, Dict{String, Any}())
        expected["cell"] = Dict{String, Any}(
            "t_ads_low" => point.t_box[1], "t_ads_high" => point.t_box[2], "dt_resolution" => point.dt_resolution,
            "target_purity" => point.target_purity,
        )
        check_config(cell.run_id, cell.config, expected)
        target = cell.target
        for (key, expected, unit) in (
                ("target_index", 1, ""), ("feed", "design", ""), ("P_I_Pa", point.row.P_I, " Pa"),
                ("dt_resolution_s", point.dt_resolution, " s"),
            )
            found = get(target, key, nothing)
            found == expected ||
                throw(ArgumentError("run $(cell.run_id): target1.toml $key = $(repr(found))$unit, not $(repr(expected))$unit"))
        end
    end
    # The triples mix commits (centres c0acde2, 33efce4; ± runs d7ae9fc): plan Sec. 3.5
    # records tools/frozen_path_check.jl between each centre commit and d7ae9fc identical
    # (result 2026-12-20), so the centres are not rerun. runs.csv and gains.csv carry each
    # run's commit.
    gains = Dict{Tuple{String, String, String}, Any}()
    for model in MODELS
        centre = model == "n30" ? controller : plant
        for (lever, _) in LEVERS, (sign_name, s) in (("minus", -1), ("plus", 1))
            run = css_run(runs_root, batches["item5"], settings.gains[model]["$(lever)_$sign_name"])
            check_config(run.run_id, run.config, merge(centre.config, Dict{String, Any}("departures" => lever_departures(point, lever, s))))
            gains[(model, lever, sign_name)] = run
        end
    end
    override = css_run(runs_root, batches["item5"], settings.pair["override"])
    expected_override = deepcopy(plant_model)
    expected_override["feed_node"] = Dict{String, Any}("y_feed" => point.y_design, "flow_factor" => point.f_low)
    check_config(override.run_id, override.config, expected_override)
    pair_departures = css_run(runs_root, batches["item5"], settings.pair["departures"])
    check_config(
        pair_departures.run_id, pair_departures.config, expected_model(
            retune, plant_numerics["ncells"], plant_numerics["max_dt"],
            Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => point.factor, "v_feed" => point.f_low)),
        ),
    )

    # The plant's bar (plan Sec. 2.1, "Plant").
    report = clean_run(runs_root, plant_settings["pg_report"])
    targets = read_table(joinpath(report.directory, "targets.csv"); complete = true)
    bars = Dict(
        name => plant_bar(targets, plant_settings, settings.entries[name], unit, plant_numerics["ncells"], plant_numerics["max_dt"], plant.run_id)
            for (name, _, unit) in QUANTITIES
    )

    # Question 4 (b): the bias against the [bias] snapshot, recorded and flagged.
    b = bias_target(value(controller, "purity"), value(plant, "purity"), point.target_purity)
    bias_evaluated = evaluated((controller.steady.m1, plant.steady.m1), (value(controller, "purity"), value(plant, "purity")))
    snapshot_bias = get(iso_inputs, "bias", Dict{String, Any}())
    recomputed = Dict{String, Any}(
        "status" => "read", "controller_run" => controller.run_id, "plant_run" => plant.run_id,
        "purity_controller" => value(controller, "purity"), "purity_plant" => value(plant, "purity"),
        "target_purity" => point.target_purity, "second_target_purity" => b.second_target,
        "controller_frozen" => controller.steady.frozen, "plant_frozen" => plant.steady.frozen,
        "controller_performance_sha256" => file_sha256(joinpath(controller.directory, "performance.csv")),
        "controller_css_sha256" => file_sha256(joinpath(controller.directory, "css.csv")),
        "plant_performance_sha256" => file_sha256(joinpath(plant.directory, "performance.csv")),
        "plant_css_sha256" => file_sha256(joinpath(plant.directory, "css.csv")),
    )
    mismatches = [key for key in BIAS_KEYS if !isequal(get(snapshot_bias, key, nothing), recomputed[key])]

    # Every run-directory file read, for inputs.toml.
    css_runs = [plant; equal; [gains[(m, l, s)] for m in MODELS for (l, _) in LEVERS for s in ("minus", "plus")]; override; pair_departures]
    files_read = vcat(
        [joinpath(runs_root, id, "batch.toml") for id in values(settings.batches)],
        [joinpath(retune_run.directory, f) for f in ("provenance.toml", "config.toml", "nominal.toml")],
        [joinpath(retune_run.directory, evaluation_prefix * f) for f in ("css.csv", "performance.csv")],
        [joinpath(r.directory, f) for r in css_runs for f in ("provenance.toml", "config.toml", "css.csv", "performance.csv")],
        [joinpath(c.directory, f) for c in cells for f in ("provenance.toml", "config.toml", "target1.toml")],
        [joinpath(report.directory, f) for f in ("provenance.toml", "targets.csv")],
    )
    run_files = run_file_records(runs_root, files_read)

    # Every input read and checked: the run directory.
    run = start_run(
        "controller_model_report", config_path; root, repository,
        purpose = "report of item 5 (A)-(C), controller model against the plant; reads finished runs, not a model run",
    )
    batch_ids = Dict{String, Any}(settings.batches)
    entries = Dict{String, Any}(
        "results_root" => abspath(runs_root), "batches" => batch_ids, "retune_run" => plant_settings["retune"],
        "pg_report" => plant_settings["pg_report"], "t_ads_nominal_s" => point.t_nom, "t_ads_factor" => point.factor,
        "row_t_ads_s" => point.row.t_ads, "row_P_I_Pa" => point.row.P_I, "amplitude_t_ads_s" => point.h_t,
        "amplitude_P_I_Pa" => point.h_P, "t_box_s" => collect(point.t_box), "controller_ncells" => point.ncells,
        "controller_max_dt_s" => first(point.steps), "max_dt_s" => point.steps, "plant_ncells" => plant_numerics["ncells"],
        "plant_max_dt_s" => plant_numerics["max_dt"], "t_ads_star_plant_s" => t_plant, "dt_resolution_s" => point.dt_resolution,
        "target_purity" => point.target_purity, "lowest_flow_factor" => point.f_low, "y_feed_design" => point.y_design,
        "run_files" => run_files,
    )
    write_output(run, "inputs.toml", inputs_text(repository, [inputs[name] for name in TRACKED_INPUTS]; entries))

    # runs.csv: every run read, with its commit (the gain triples mix commits).
    runs_rows = Vector{Any}[]
    foreach(r -> push!(runs_rows, run_row("equal_decisions", r, "n30", point)), equal)
    push!(runs_rows, run_row("plant", plant, "plant", point))
    retune_record = (;
        label = "", run_id = plant_settings["retune"], batch = "", commit = retune_run.provenance["commit"],
        config = Dict{String, Any}("numerics" => plant_numerics, "departures" => nominal_departures), steady = retune_steady,
    )
    push!(runs_rows, run_row("retune_evaluation", retune_record, "plant", point))
    for cell in cells
        t, numerics = cell.target, cell.config["numerics"]
        push!(
            runs_rows, Any[
                "cell", cell.label, cell.run_id, cell.batch, cell.commit, "n30", numerics["ncells"], numerics["max_dt"],
                numerics["first_dt"], "", "", get(t, "t_ads_factor", nothing), nothing, get(t, "t_ads_s", nothing), t["P_I_Pa"],
                nothing, nothing, nothing, nothing, nothing, t["m1"], t["status"], (get(t, c, nothing) for (_, c, _) in QUANTITIES)...,
            ],
        )
    end
    for model in MODELS, (lever, _) in LEVERS, sign_name in ("minus", "plus")
        push!(runs_rows, run_row("gain", gains[(model, lever, sign_name)], model, point; lever, sign = sign_name))
    end
    push!(runs_rows, run_row("pair_override", override, "plant", point))
    push!(runs_rows, run_row("pair_departures", pair_departures, "plant", point))
    write_output(run, "runs.csv", csv_text(RUNS_HEADER, runs_rows))

    # (A) differences at each step against the plant, beside the plant's bar.
    equal_rows = Vector{Any}[]
    for r in equal, (name, column, unit) in QUANTITIES
        bar = bars[name]
        x = (value(r, column), value(plant, column))
        ok = evaluated((r.steady.m1, plant.steady.m1), x)
        push!(
            equal_rows, Any[
                r.config["numerics"]["ncells"], r.config["numerics"]["max_dt"], r.run_id, plant.run_id, name, unit, x...,
                r.steady.m1, plant.steady.m1, ok ? "evaluated" : "not evaluated", ok ? difference(x...) : nothing, bar.bar,
                bar.missing_parts, bar.within, bar.note, settings.entries[name], name == "productivity" ? PRODUCTIVITY_BASIS : "",
            ],
        )
    end
    write_output(run, "equal_decisions.csv", csv_text(EQUAL_DECISIONS_HEADER, equal_rows))

    bias_record = Dict{String, Any}(
        "controller_run" => controller.run_id, "plant_run" => plant.run_id, "purity_controller" => value(controller, "purity"),
        "purity_plant" => value(plant, "purity"), "target_purity" => point.target_purity,
        "status" => bias_evaluated ? "evaluated" : "not evaluated", "m1_controller" => controller.steady.m1,
        "m1_plant" => plant.steady.m1, "matches_snapshot" => isempty(mismatches), "mismatches" => mismatches,
        "snapshot_file" => inputs["iso_purity_inputs"], "snapshot_sha256" => file_sha256(tracked["iso_purity_inputs"]),
    )
    bias_evaluated && merge!(bias_record, Dict{String, Any}("bias" => b.bias, "second_target_purity" => b.second_target))
    write_output(
        run, "bias.toml", "# Question 4 (b) (plan Sec. 7): bias = Pu_30 - Pu_plant, second target = target + bias;\n" *
            "# both absent when status is \"not evaluated\" (a run fails M1 or a purity is not finite).\n" *
            sprint(io -> TOML.print(io, bias_record; sorted = true)),
    )

    # (B) constraint location, outcome (ii), question 23 (b).
    outcomes = [constraint_outcome(c.target["status"], c.target["m1"] === true) for c in cells]
    found = c -> c.target["status"] == "found" && c.target["m1"] === true
    moves = Dict{Int, Any}()
    for k in 2:length(cells)
        moves[k] = (found(cells[1]) && found(cells[k])) ?
            moves_towards_plant(cells[1].target["t_ads_s"], cells[k].target["t_ads_s"], t_plant, point.dt_resolution) : nothing
    end
    cell_rows = Vector{Any}[]
    for (k, cell) in enumerate(cells)
        t, numerics = cell.target, cell.config["numerics"]
        t_star = get(t, "t_ads_s", nothing)
        m = get(moves, k, nothing)
        push!(
            cell_rows, Any[
                numerics["ncells"], numerics["max_dt"], cell.run_id, t["status"], t["m1"], t_star, get(t, "t_ads_below_s", nothing),
                t["dt_resolution_s"], point.t_box[1], point.t_box[2], t_plant, plant_settings["retune"],
                t_star === nothing ? nothing : t_star - t_plant, outcomes[k], k == 1, m === nothing ? nothing : m.move,
                m === nothing ? nothing : m.moves, (get(t, c, nothing) for (_, c, _) in QUANTITIES)..., PRODUCTIVITY_BASIS,
                get(t, "monotone_purity", nothing), get(t, "monotone_recovery", nothing),
            ],
        )
    end
    write_output(run, "constraint_location.csv", csv_text(CONSTRAINT_HEADER, cell_rows))

    # (C) gains in both models.
    gain_rows = Vector{Any}[]
    sides = Dict{Any, NamedTuple}()
    for model in MODELS, (lever, amplitude_unit) in LEVERS
        centre = model == "n30" ? controller : plant
        minus, plus = gains[(model, lever, "minus")], gains[(model, lever, "plus")]
        h = lever == "t_ads" ? point.h_t : point.h_P
        for (name, column, unit) in QUANTITIES
            x = (value(minus, column), value(centre, column), value(plus, column))
            ok = evaluated((minus.steady.m1, centre.steady.m1, plus.steady.m1), x)
            g = gain_estimates(x..., h)
            sides[(model, lever, name)] = (; evaluated = ok, g.central, g.resolved, g.resolution)
            push!(
                gain_rows, Any[
                    model, centre.config["numerics"]["ncells"], centre.config["numerics"]["max_dt"], lever, name, unit,
                    "$unit/$amplitude_unit", h, amplitude_unit, minus.run_id, centre.run_id, plus.run_id, minus.commit,
                    centre.commit, plus.commit, x..., (ok ? (g.central, g.forward, g.backward, g.resolution, g.resolved) : ntuple(_ -> nothing, 5))...,
                    ok ? "evaluated" : "not evaluated", name == "productivity" ? PRODUCTIVITY_BASIS : "",
                ],
            )
        end
    end
    write_output(run, "gains.csv", csv_text(GAINS_HEADER, gain_rows))

    # The plant's diagnostic pair, differences only.
    pair_rows = Vector{Any}[]
    for (name, column, unit) in QUANTITIES
        x = (value(override, column), value(pair_departures, column))
        ok = evaluated((override.steady.m1, pair_departures.steady.m1), x)
        push!(
            pair_rows, Any[
                "plant", plant_numerics["ncells"], plant_numerics["max_dt"], point.f_low, point.y_design, override.run_id,
                pair_departures.run_id, override.steady.m1, pair_departures.steady.m1, name, unit, x...,
                ok ? "evaluated" : "not evaluated", ok ? difference(x...) : nothing, name == "productivity" ? PRODUCTIVITY_BASIS : "",
            ],
        )
    end
    write_output(run, "diagnostic_pairs.csv", csv_text(PAIRS_HEADER, pair_rows))

    # Criteria and findings.
    criteria = Vector{Any}[]
    side_text = (name, lever, field) -> join(
        [
            sides[(model, lever, name)].evaluated ? "$model $(getfield(sides[(model, lever, name)], field))" : "$model not evaluated"
                for model in MODELS
        ], "; ",
    )
    verdicts = String[]
    unresolved = String[]
    for (lever, _) in LEVERS
        comparison = sign_comparison(sides[("n30", lever, "Pu")], sides[("plant", lever, "Pu")])
        push!(verdicts, comparison)
        comparison == "sign unresolved" && push!(unresolved, "(i) dPu/d$lever")
        push!(
            criteria, Any[
                "(i) dPu/d$lever", comparison, side_text("Pu", lever, :central), side_text("Pu", lever, :resolution),
                "central gains and their resolutions; a sign difference counts only when both exceed their resolution (plan Sec. 3.5 Criteria (i))",
            ],
        )
    end
    for (lever, _) in LEVERS
        comparison = sign_comparison(sides[("n30", lever, "Re")], sides[("plant", lever, "Re")])
        push!(
            criteria, Any[
                "finding: dRe/d$lever", finding_status(comparison), side_text("Re", lever, :central), side_text("Re", lever, :resolution),
                "not a criterion: a resolved sign difference goes to the user with a yes or no on extending rule (i) to Re (amendment 2026-12-19)",
            ],
        )
    end
    ii = outcomes[1] == "outside_box" ? "contradiction" : outcomes[1] == "inside_box" ? "no contradiction" : "not evaluated"
    push!(verdicts, ii)
    push!(
        criteria, Any[
            "(ii) t_ads* at N = 30 in the decision box, controller step", ii, get(cells[1].target, "t_ads_s", cells[1].target["status"]),
            "[$(point.t_box[1]), $(point.t_box[2])] s", "cell $(cells[1].run_id) at max_dt = $(first(point.steps)) s; other steps in constraint_location.csv",
        ],
    )
    for k in 2:length(cells)
        m = moves[k]
        status = m === nothing ? "not evaluated" : m.moves ? "moves towards plant" : "does not move towards plant"
        push!(
            criteria, Any[
                "q23 (b) max_dt = $(point.steps[k]) s", status, m === nothing ? nothing : m.move, point.dt_resolution,
                "|t*(controller step) - t*_plant| - |t*(this step) - t*_plant| (s) against the bisection's resolution, strictly; needs a found t* at both steps",
            ],
        )
    end
    # isequal: bitwise, as `first_difference`, so a NaN in the same column of both is equal.
    plant_side = isequal(retune_steady.row, plant.steady.row) ? "equal" : "differs"
    push!(
        criteria, Any[
            "plant side: retune evaluation equals the plant run", plant_side, plant_settings["retune"], plant.run_id,
            "evaluation $(nominal["evaluation"]) of the retune against the plant run's steady row, every performance.csv column",
        ],
    )
    push!(
        criteria, Any[
            "bias 4 (b) equals the snapshot", !bias_evaluated ? "not evaluated" : isempty(mismatches) ? "matches" : "differs",
            bias_evaluated ? b.bias : nothing, get(snapshot_bias, "second_target_purity", nothing),
            !bias_evaluated ? "the (A) run at the controller step or the plant run fails M1 or has a purity that is not finite" :
                isempty(mismatches) ? "bias.toml against $(inputs["iso_purity_inputs"]) [bias]" : "differs in: $(join(mismatches, ", "))",
        ],
    )
    push!(criteria, Any["(D) one-cycle prediction error", "not evaluated here", nothing, nothing, "W19's nominal-plant subset (MPC session), plan Sec. 3.5 (D)"])
    summary = "contradiction" in verdicts ? "yes" : "not evaluated" in verdicts ? "not evaluated" : "no"
    push!(
        criteria, Any[
            "N = 30 contradicted", summary, nothing, nothing,
            "yes if rule (i) on a Pu gain or rule (ii) at the controller step is a contradiction; the change and its cost then go to the user as a yes or no (plan Sec. 3.5 Criteria)" *
                (isempty(unresolved) ? "" : "; sign unresolved: $(join(unresolved, ", ")), counted as no contradiction"),
        ],
    )
    write_output(run, "criteria.csv", csv_text(CRITERIA_HEADER, criteria))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[1])
end
