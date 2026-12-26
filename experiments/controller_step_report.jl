# Report of the steady-state gain check across controller max_dt (item 5 follow-up;
# docs/plans/mpc-official-runs.md, Sec. 3.5, amendment of 2026-12-26). Reads finished runs
# and writes no model result, only into its own run directory:
#
#     julia --project experiments/controller_step_report.jl experiments/configs/controller_step_report.toml
#
# At each controller step of tools/controller_step_design.toml (first_dt fixed at the
# controller design's value), the N = 30 steady-state gains of Pu, Re, E_T and
# productivity in t_ads and P_I by central and one-sided differences, against item 5's
# plant gains (N = 100, max_dt 1/8 s; its centre from the plant batch, its ± runs from
# item 5's batch); rule (i)'s comparison of each gain's sign with the plant's, and its
# relabelling as a finding status; the summary rule (a reading aid, no criterion); each
# run's wall time and the medians per step; and the 1 s rerun against item 5's runs and
# kept gains (recorded and flagged, never refused). A gain whose runs fail M1 or whose
# values are not finite is "not evaluated", never passed. The rules and readers are those
# of experiments/controller_model_report.jl, loaded into its own module and unchanged.
# SI units: s, Pa, J/kg, mol/(m3 s), bytes; purity and recovery are fractions.
#
# Outputs: inputs.toml, runs.csv, gains.csv, comparison.csv, timing.csv,
# timing_steps.csv, identity.csv and summary.toml.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using Dates: Dates, DateTime
using TOML: TOML

# Item 5's report, whose rules and readers this report reuses unchanged. Base.include:
# the reports are included into a bare Module() by the tests.
const ITEM5 = Module(:ControllerStepItem5Report)
Base.include(ITEM5, joinpath(@__DIR__, "controller_model_report.jl"))

const TRACKED_INPUTS = ("step_design", "controller_design", "iso_purity_design", "design", "nominal_point", "retune_config")
const TOP_ENTRIES = ("seed", "execution", "inputs", "batches", "steps", "plant", "identity")
const BATCH_ENTRIES = ("step", "plant", "item5", "equal_decisions")
const SLOTS = ("centre", "t_ads_plus", "t_ads_minus", "P_I_plus", "P_I_minus")
const STEP_ENTRIES = ("max_dt", SLOTS...)
const IDENTITY_ENTRIES = (SLOTS..., "kept_report")
# The quantities whose gains enter the summary rule (amendment 2026-12-26).
const RULE_QUANTITIES = ("Pu", "Re")
const RECORD_TIME_FORMAT = Dates.dateformat"yyyy-mm-dd\THH:MM:SS.sss\Z"
const CYCLE_NOTE = "one Mocca call per cycle on Mocca's own schedule: a lower bound on the closed-loop controller cycle, which segments the cycle and builds a simulator per call"
const COST_NOTE = "the controller's real cost per cycle is measured by W21c (the MPC session's timing batch of the closed-loop controller), not here"
# The gains.csv columns compared with the kept item 5 report's in identity.csv.
const IDENTITY_GAIN_COLUMNS = ("value_minus", "value_centre", "value_plus", "central", "forward", "backward", "resolution", "resolved", "status")

const RUNS_HEADER = [
    "role", "label", "run", "batch", "commit", "ncells", "max_dt_s", "first_dt_s", "slot", "lever", "sign",
    "t_ads_factor", "P_I_factor", "converged", "frozen", "fallback", "m1_ok", "purity", "recovery", "E_T_J_per_kg",
    "productivity_mol_m3_s",
]
const GAINS_HEADER = [
    "model", "ncells", "max_dt_s", "first_dt_s", "lever", "quantity", "unit", "gain_unit", "amplitude", "amplitude_unit",
    "run_minus", "run_centre", "run_plus", "commit_minus", "commit_centre", "commit_plus", "value_minus",
    "value_centre", "value_plus", "central", "forward", "backward", "resolution", "resolved", "status", "basis",
]
const COMPARISON_HEADER = [
    "max_dt_s", "lever", "quantity", "unit", "gain_unit", "n30_evaluated", "n30_central", "n30_resolution", "n30_resolved",
    "plant_evaluated", "plant_central", "plant_resolution", "plant_resolved", "sign_comparison", "finding_status", "in_summary_rule",
]
const TIMING_HEADER = [
    "label", "run", "max_dt_s", "slot", "confirm_cycles", "run_s", "load_build_s", "compile_s", "newton_s", "newton_ministeps",
    "cycle_scheduled_median_s", "cycle_newton_steps_median_s", "cycle_ministeps_median", "peak_memory_bytes", "cycle_note",
]
const TIMING_STEPS_HEADER = [
    "max_dt_s", "runs", "concurrency", "run_s_median", "load_build_s_median", "compile_s_median", "newton_s_median",
    "newton_ministeps_median", "cycle_scheduled_median_s", "cycle_newton_steps_median_s", "cycle_ministeps_median",
    "peak_memory_bytes_median", "cycle_note",
]
const IDENTITY_HEADER = ["kind", "item", "run", "item5_run", "status", "differing"]

"""
    report_settings(config::AbstractDict) -> NamedTuple

The checked config (its `[execution]` checked by `execution_settings`): `inputs` (the
tracked files, relative to the repository, and the optional `results_root`), `batches`
(batch IDs), `steps` (by table name, each its `max_dt` in s and the five member labels),
`plant` (the five labels of item 5's plant runs) and `identity` (the five labels of item
5's 1 s runs and the kept item 5 report's run ID). Refuses missing, unknown or invalid
entries; requires the top-level `seed`.
"""
function report_settings(config::AbstractDict)
    unknown = setdiff(keys(config), TOP_ENTRIES)
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(sort!(collect(unknown)))"))
    CO2CaptureAdsorptionModels.config_seed(config)
    ITEM5.execution_settings(config)
    inputs = ITEM5.checked_table(config, "inputs", TRACKED_INPUTS; optional = ("results_root",))
    ITEM5.string_entries(inputs, "inputs")
    batches = ITEM5.checked_table(config, "batches", BATCH_ENTRIES)
    ITEM5.string_entries(batches, "batches")
    steps_table = get(config, "steps", nothing)
    (steps_table isa AbstractDict && !isempty(steps_table)) || throw(ArgumentError("config: no [steps] tables"))
    steps = Dict{String, NamedTuple}()
    for name in keys(steps_table)
        table = ITEM5.checked_table(steps_table, name, STEP_ENTRIES)
        max_dt = table["max_dt"]
        (max_dt isa Real && max_dt > 0) || throw(ArgumentError("config [steps.$name] max_dt = $(repr(max_dt)); a step in s is needed"))
        labels = Dict{String, String}(slot => table[slot] for slot in SLOTS)
        ITEM5.string_entries(labels, "steps.$name")
        steps[name] = (; max_dt = Float64(max_dt), labels)
    end
    plant = ITEM5.checked_table(config, "plant", SLOTS)
    ITEM5.string_entries(plant, "plant")
    identity = ITEM5.checked_table(config, "identity", IDENTITY_ENTRIES)
    ITEM5.string_entries(identity, "identity")
    return (; inputs, batches, steps, plant = Dict{String, String}(plant), identity = Dict{String, String}(identity))
end

"""
    slot_lever(slot::AbstractString) -> Tuple{String, Int}

The lever (`"t_ads"`, `"P_I"`, or `""` for the centre) and sign (+1, -1, or 0) of a slot.
"""
function slot_lever(slot::AbstractString)
    slot == "centre" && return ("", 0)
    return (startswith(slot, "t_ads") ? "t_ads" : "P_I", endswith(slot, "plus") ? 1 : -1)
end

"""
    slot_departures(point::NamedTuple, slot::AbstractString) -> Dict{String, Any}

The `[departures]` of the run in `slot`: `operating.t_ads` at the nominal factor for the
centre, otherwise item 5's `lever_departures` of the slot's lever and sign.
"""
function slot_departures(point::NamedTuple, slot::AbstractString)
    lever, sign = slot_lever(slot)
    lever == "" && return Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => point.factor))
    return ITEM5.lever_departures(point, lever, sign)
end

"""
    step_model(retune::AbstractDict, ncells::Integer, max_dt::Real, first_dt::Real, departures::AbstractDict) -> Dict{String, Any}

The config a run of this check at `ncells` and `max_dt` (s) must have: item 5's
`expected_model` with `[numerics] first_dt` = `first_dt` (s), the controller design's,
fixed at every step, in place of item 5's first_dt scaled with max_dt.

Ref: [mpc-official-runs plan, Sec. 3.5, amendment 2026-12-26, user decision (2)]
"""
function step_model(retune::AbstractDict, ncells::Integer, max_dt::Real, first_dt::Real, departures::AbstractDict)
    model = ITEM5.expected_model(retune, ncells, max_dt, departures)
    model["numerics"] = merge(model["numerics"], Dict{String, Any}("first_dt" => first_dt))
    return model
end

"""
    batch_member_set(batch::NamedTuple) -> Set{Tuple{String, String, String}}

The (label, script, config) of every member of a launcher batch (`load_batch`), a
`script` or `config` the member does not record as "" (so that it matches no committed
member).
"""
function batch_member_set(batch::NamedTuple)
    text = (member::AbstractDict, key::AbstractString) -> (value = get(member, key, ""); value isa AbstractString ? String(value) : "")
    return Set((String(member["label"]), text(member, "script"), text(member, "config")) for member in batch.members)
end

"""
    committed_member_set(committed::AbstractDict) -> Set{Tuple{String, String, String}}

The (label, script, config) of every member run of a committed launcher batch config:
replicate k of a member is labelled `<config stem>-r<k>` (experiments/launch.jl).
"""
function committed_member_set(committed::AbstractDict)
    found = Set{Tuple{String, String, String}}()
    for phase in committed["phases"], member in phase["members"], k in 1:member["replicates"]
        stem = first(splitext(basename(member["config"])))
        push!(found, ("$stem-r$k", member["script"], member["config"]))
    end
    return found
end

"""
    check_step_batch(batch::NamedTuple, committed::AbstractDict, committed_path::AbstractString) -> Nothing

Refuse, naming the batch and the committed file, a step batch whose members (label,
script and config) are not those of the committed batch config at `committed_path`.
"""
function check_step_batch(batch::NamedTuple, committed::AbstractDict, committed_path::AbstractString)
    found, expected = batch_member_set(batch), committed_member_set(committed)
    found == expected || throw(
        ArgumentError(
            "batch $(batch.id): its members are not the members of $committed_path " *
                "($(length(setdiff(expected, found))) missing, $(length(setdiff(found, expected))) not listed there)",
        ),
    )
    return nothing
end

"""
    median_of(values::AbstractVector{<:Real}) -> Real

The median of `values`: the middle one of an odd count, the mean of the two middle ones
of an even count.
"""
function median_of(values::AbstractVector{<:Real})
    isempty(values) && throw(ArgumentError("the median of no values"))
    sorted = sort(values)
    n = length(sorted)
    return isodd(n) ? sorted[(n + 1) ÷ 2] : (sorted[n ÷ 2] + sorted[n ÷ 2 + 1]) / 2
end

"""
    run_timing(directory::AbstractString, provenance::AbstractDict, confirm_cycles::Integer) -> NamedTuple

The wall times of the css_cycle run in `directory`, in s: `run_s`, its provenance's
`end_time` - `start_time`; `load_build_s`, load_timing.toml's `built` - `script_start`;
`compile_s`, the sum of timing.csv's `compile_s`; `newton_s`, row 0's `wall_s` -
`compile_s` (the Newton solve without its compilation) with its `ministeps`; the median
`wall_s` of rows C + 1 to 2C (`cycle_scheduled_median_s`, the plain cycles on the
scheduled steps), of rows 1 to C (`cycle_newton_steps_median_s`, on Newton's own steps),
C = `confirm_cycles`, and the median ministeps of rows C + 1 to 2C; and `peak_memory_bytes`,
the provenance's `maxrss_bytes`. The row meanings are experiments/common/newton_route.jl's.
Refuses a timing.csv without exactly the rows 0 to 2C before any fallback rows.
"""
function run_timing(directory::AbstractString, provenance::AbstractDict, confirm_cycles::Integer)
    rows = ITEM5.read_table(joinpath(directory, "timing.csv"); complete = true)
    index = Dict(parse(Int, r["index"]) => r for r in rows)
    C = confirm_cycles
    all(k -> haskey(index, k), 0:(2C)) ||
        throw(ArgumentError("run $(basename(directory)): timing.csv lacks one of the rows 0 to $(2C) (confirm_cycles = $C)"))
    number = (row::AbstractDict, column::AbstractString) -> parse(Float64, row[column])
    load = TOML.parsefile(joinpath(directory, "load_timing.toml"))
    started = DateTime(provenance["start_time"], RECORD_TIME_FORMAT)
    ended = DateTime(provenance["end_time"], RECORD_TIME_FORMAT)
    haskey(provenance, "maxrss_bytes") || throw(ArgumentError("run $(basename(directory)): provenance.toml has no maxrss_bytes"))
    return (;
        run_s = Dates.value(ended - started) / 1000, load_build_s = load["built"] - load["script_start"],
        compile_s = sum(number(r, "compile_s") for r in rows), newton_s = number(index[0], "wall_s") - number(index[0], "compile_s"),
        newton_ministeps = parse(Int, index[0]["ministeps"]),
        cycle_scheduled_median_s = median_of([number(index[k], "wall_s") for k in (C + 1):(2C)]),
        cycle_newton_steps_median_s = median_of([number(index[k], "wall_s") for k in 1:C]),
        cycle_ministeps_median = median_of([parse(Int, index[k]["ministeps"]) for k in (C + 1):(2C)]),
        peak_memory_bytes = provenance["maxrss_bytes"],
    )
end

"""
    summary_rule(steps::AbstractVector{<:Real}, statuses::AbstractDict) -> NamedTuple

The summary rule, a reading aid and no criterion: a step qualifies when every Pu and Re
gain, for both inputs, has finding status "same sign" (`statuses[step]`, those statuses);
a step with any "resolved sign difference", "sign unresolved" or "not evaluated" one does
not. Returns the steps (s) coarse to fine with whether each `qualifies`, the
`qualifying` steps, the `coarsest` qualifying step (`nothing` if none), the finer steps
below it that do not qualify for a reason other than a "not evaluated" gain (any
"resolved sign difference" or "sign unresolved" Pu or Re gain; `inconsistent`, which makes
the summary "not consistent across finer steps"), and the finer steps that do not qualify
only because gains there are "not evaluated", every other Pu and Re gain being "same sign"
(`not_evaluated_finer`, named, not counted against consistency).

Ref: [mpc-official-runs plan, Sec. 3.5, amendment 2026-12-26 (summary rule)]
"""
function summary_rule(steps::AbstractVector{<:Real}, statuses::AbstractDict)
    ordered = sort(collect(steps); rev = true)
    qualifies = Dict(step => all(==("same sign"), statuses[step]) for step in ordered)
    qualifying = [step for step in ordered if qualifies[step]]
    coarsest = isempty(qualifying) ? nothing : first(qualifying)
    finer = coarsest === nothing ? eltype(ordered)[] : [step for step in ordered if step < coarsest && !qualifies[step]]
    only_not_evaluated = (step::Real) -> all(in(("same sign", "not evaluated")), statuses[step])
    not_evaluated_finer = [step for step in finer if only_not_evaluated(step)]
    inconsistent = [step for step in finer if !only_not_evaluated(step)]
    return (; ordered, qualifies, qualifying, coarsest, inconsistent, not_evaluated_finer)
end

"""
    consistency_note(rule::NamedTuple) -> String

The plain-words note of the summary rule's result (`summary_rule`).
"""
function consistency_note(rule::NamedTuple)
    rule.coarsest === nothing && return "no step qualifies"
    steps_text = (steps::AbstractVector) -> join(["$s s" for s in steps], ", ")
    note = isempty(rule.inconsistent) ? "consistent: every finer step evaluated qualifies" :
        "not consistent across finer steps: $(steps_text(rule.inconsistent)) do(es) not qualify"
    isempty(rule.not_evaluated_finer) || (note *= "; not evaluated at the finer step(s) $(steps_text(rule.not_evaluated_finer))")
    return note
end

"""
    row_differences(new::AbstractDict, old::AbstractDict, columns::Any) -> Vector{String}

The `columns` (all keys of both when `nothing`) whose values differ between `new` and
`old` (`isequal`, bitwise for numbers), sorted.
"""
function row_differences(new::AbstractDict, old::AbstractDict, columns::Any)
    names = columns === nothing ? union(keys(new), keys(old)) : columns
    return sort!([String(c) for c in names if !isequal(get(new, c, nothing), get(old, c, nothing))])
end

"""
    identity_row(kind::AbstractString, item::AbstractString, run::AbstractString, item5_run::AbstractString, differing::AbstractVector{<:AbstractString}) -> Vector{Any}

An identity.csv row: `identical`, or `differs` with the differing columns.
"""
function identity_row(
        kind::AbstractString, item::AbstractString, run::AbstractString, item5_run::AbstractString,
        differing::AbstractVector{<:AbstractString},
    )
    return Any[kind, item, run, item5_run, isempty(differing) ? "identical" : "differs", join(differing, "; ")]
end

"""
    css_steady_row(directory::AbstractString) -> Dict{String, String}

The `steady` row of css.csv of the run in `directory`, as text.
"""
css_steady_row(directory::AbstractString) =
    only(r for r in ITEM5.read_table(joinpath(directory, "css.csv"); complete = true) if r["phase"] == "steady")

"""
    run_row(role::AbstractString, run::NamedTuple, slot::AbstractString) -> Vector{Any}

The runs.csv row of a css run (`css_run`) in `slot`.
"""
function run_row(role::AbstractString, run::NamedTuple, slot::AbstractString)
    numerics = run.config["numerics"]
    operating = get(get(run.config, "departures", Dict()), "operating", Dict())
    lever, sign = slot_lever(slot)
    s = run.steady
    return Any[
        role, run.label, run.run_id, run.batch, run.commit, numerics["ncells"], numerics["max_dt"], numerics["first_dt"], slot,
        lever, sign == 0 ? "" : sign > 0 ? "plus" : "minus", get(operating, "t_ads", nothing), get(operating, "P_I", nothing),
        s.converged, s.frozen, s.fallback, s.m1, (s.row[c] for (_, c, _) in ITEM5.QUANTITIES)...,
    ]
end

"""
    triple_gains(runs::AbstractDict, point::NamedTuple) -> Dict{Tuple{String, String}, NamedTuple}

The gains of the four quantities in both levers from the runs of one model by slot
(`runs`, css runs): for each (lever, quantity), the values, whether evaluated (M1 and
finite), item 5's `gain_estimates` at the lever's amplitude (h_t s, h_P Pa), and the runs.
"""
function triple_gains(runs::AbstractDict, point::NamedTuple)
    found = Dict{Tuple{String, String}, NamedTuple}()
    centre = runs["centre"]
    for (lever, amplitude_unit) in ITEM5.LEVERS
        minus, plus = runs["$(lever)_minus"], runs["$(lever)_plus"]
        h = lever == "t_ads" ? point.h_t : point.h_P
        for (name, column, unit) in ITEM5.QUANTITIES
            x = (ITEM5.value(minus, column), ITEM5.value(centre, column), ITEM5.value(plus, column))
            ok = ITEM5.evaluated((minus.steady.m1, centre.steady.m1, plus.steady.m1), x)
            found[(lever, name)] = (; x, evaluated = ok, g = ITEM5.gain_estimates(x..., h), h, unit, amplitude_unit, minus, centre, plus)
        end
    end
    return found
end

"""
    gain_row(model::AbstractString, gain::NamedTuple, lever::AbstractString, name::AbstractString) -> Vector{Any}

The gains.csv row of one gain (`triple_gains`) of `model` (`"n30"` or `"plant"`).
"""
function gain_row(model::AbstractString, gain::NamedTuple, lever::AbstractString, name::AbstractString)
    numerics = gain.centre.config["numerics"]
    g = gain.g
    return Any[
        model, numerics["ncells"], numerics["max_dt"], numerics["first_dt"], lever, name, gain.unit, "$(gain.unit)/$(gain.amplitude_unit)",
        gain.h, gain.amplitude_unit, gain.minus.run_id, gain.centre.run_id, gain.plus.run_id, gain.minus.commit, gain.centre.commit,
        gain.plus.commit, gain.x..., (gain.evaluated ? (g.central, g.forward, g.backward, g.resolution, g.resolved) : ntuple(_ -> nothing, 5))...,
        gain.evaluated ? "evaluated" : "not evaluated", name == "productivity" ? ITEM5.PRODUCTIVITY_BASIS : "",
    ]
end

"""
    side(gain::NamedTuple) -> NamedTuple{(:evaluated, :central, :resolved)}

One side of rule (i)'s comparison (`sign_comparison`) for a gain of `triple_gains`.
"""
side(gain::NamedTuple) = (; gain.evaluated, gain.g.central, gain.g.resolved)

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root(), start_time::Union{DateTime, Nothing} = nothing) -> String

Run the report for the config at `config_path` into a new run directory under `root`,
reading the runs from `root`, or from `[inputs] results_root` when the config names one,
and the tracked inputs from `repository`; `start_time` (UTC), when given, names the run
directory, which must not exist (results are write-once). Every input is read and checked
before the run directory is made, so that a refused input leaves none. Returns the run
directory.
"""
function main(
        config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root(),
        start_time::Union{DateTime, Nothing} = nothing,
    )
    config = TOML.parsefile(config_path)
    settings = report_settings(config)
    ITEM5.apply_execution(config)
    inputs = settings.inputs
    tracked = Dict(name => ITEM5.tracked_file(repository, inputs[name]) for name in TRACKED_INPUTS)
    runs_root = haskey(inputs, "results_root") ?
        (isabspath(inputs["results_root"]) ? inputs["results_root"] : joinpath(repository, inputs["results_root"])) : root
    step_design = TOML.parsefile(tracked["step_design"])
    for key in ("controller_design", "iso_purity_design")
        step_design[key] == inputs[key] || throw(
            ArgumentError("$(inputs["step_design"]): $key = $(repr(step_design[key])), but the config's [inputs] $key = $(repr(inputs[key]))"),
        )
    end
    batch_path = joinpath(step_design["config_dir"], "batch.toml")
    committed_batch = TOML.parsefile(ITEM5.tracked_file(repository, batch_path))
    concurrency = only(committed_batch["phases"])["concurrency"]
    numerics = TOML.parsefile(tracked["controller_design"])["controller"]["numerics"]
    ncells, first_dt = numerics["ncells"], numerics["first_dt"]
    design = TOML.parsefile(tracked["design"])
    snapshot = TOML.parsefile(tracked["nominal_point"])
    iso_design = TOML.parsefile(tracked["iso_purity_design"])
    retune = TOML.parsefile(tracked["retune_config"])
    point = ITEM5.nominal_point(design, snapshot, retune, iso_design)
    steps = Float64.(step_design["steps"])
    found_steps = [s.max_dt for s in values(settings.steps)]
    (length(found_steps) == length(steps) && Set(found_steps) == Set(steps)) || throw(
        ArgumentError("config [steps]: max_dt = $(repr(sort(found_steps; rev = true))) s, not the steps $(repr(steps)) s of $(inputs["step_design"])"),
    )
    step_labels = Dict(s.max_dt => s.labels for s in values(settings.steps))

    # Runs, from batch IDs and member labels; every config checked bitwise.
    batches = Dict(key => ITEM5.load_batch(runs_root, id) for (key, id) in settings.batches)
    check_step_batch(batches["step"], committed_batch, batch_path)
    step_runs = Dict{Float64, Dict{String, Any}}()
    for step in steps
        step_runs[step] = Dict{String, Any}()
        for slot in SLOTS
            run = ITEM5.css_run(runs_root, batches["step"], step_labels[step][slot])
            ITEM5.check_config(run.run_id, run.config, step_model(retune, ncells, step, first_dt, slot_departures(point, slot)))
            step_runs[step][slot] = run
        end
    end
    plant_numerics = retune["numerics"]
    plant_runs = Dict{String, Any}()
    plant_runs["centre"] = ITEM5.css_run(runs_root, batches["plant"], settings.plant["centre"])
    ITEM5.check_config(
        plant_runs["centre"].run_id, plant_runs["centre"].config,
        ITEM5.expected_model(retune, plant_numerics["ncells"], plant_numerics["max_dt"], slot_departures(point, "centre")),
    )
    for slot in SLOTS[2:end]
        run = ITEM5.css_run(runs_root, batches["item5"], settings.plant[slot])
        ITEM5.check_config(run.run_id, run.config, merge(plant_runs["centre"].config, Dict{String, Any}("departures" => slot_departures(point, slot))))
        plant_runs[slot] = run
    end
    identity_runs = Dict{String, Any}(
        slot => ITEM5.css_run(runs_root, batches[slot == "centre" ? "equal_decisions" : "item5"], settings.identity[slot]) for slot in SLOTS
    )
    kept = ITEM5.clean_run(runs_root, settings.identity["kept_report"])
    kept_gains_path = joinpath(kept.directory, "gains.csv")
    kept_gains = ITEM5.read_table(kept_gains_path; complete = true)
    timings = Dict{Tuple{Float64, String}, NamedTuple}()
    for step in steps, slot in SLOTS
        run = step_runs[step][slot]
        timings[(step, slot)] = run_timing(run.directory, run.provenance, run.config["css"]["confirm_cycles"])
    end

    # Every run-directory file read, for inputs.toml.
    css_runs = [[step_runs[s][slot] for s in steps for slot in SLOTS]; [plant_runs[slot] for slot in SLOTS]; [identity_runs[slot] for slot in SLOTS]]
    files_read = vcat(
        [joinpath(runs_root, id, "batch.toml") for id in values(settings.batches)],
        [joinpath(r.directory, f) for r in css_runs for f in ("provenance.toml", "config.toml", "css.csv", "performance.csv")],
        [joinpath(step_runs[s][slot].directory, f) for s in steps for slot in SLOTS for f in ("timing.csv", "load_timing.toml")],
        [joinpath(kept.directory, "provenance.toml"), kept_gains_path],
    )
    run_files = ITEM5.run_file_records(runs_root, files_read)

    # Gains, rule (i) and the summary rule.
    n30_gains = Dict(step => triple_gains(step_runs[step], point) for step in steps)
    plant_gains = triple_gains(plant_runs, point)
    comparisons = Dict{Tuple{Float64, String, String}, String}()
    for step in steps, (lever, _) in ITEM5.LEVERS, (name, _, _) in ITEM5.QUANTITIES
        comparisons[(step, lever, name)] = ITEM5.sign_comparison(side(n30_gains[step][(lever, name)]), side(plant_gains[(lever, name)]))
    end
    rule_statuses = Dict(
        step => [ITEM5.finding_status(comparisons[(step, lever, name)]) for (lever, _) in ITEM5.LEVERS for name in RULE_QUANTITIES]
            for step in steps
    )
    rule = summary_rule(steps, rule_statuses)

    # Every input read and checked: the run directory.
    run = start_run(
        "controller_step_report", config_path; root, repository, start_time,
        purpose = "report of the steady-state gain check across controller max_dt; reads finished runs, not a model run",
    )
    entries = Dict{String, Any}(
        "results_root" => abspath(runs_root), "batches" => Dict{String, Any}(settings.batches), "kept_report" => settings.identity["kept_report"],
        "max_dt_s" => steps, "first_dt_s" => first_dt, "min_dt_s" => numerics["min_dt"], "ncells" => ncells,
        "plant_ncells" => plant_numerics["ncells"], "plant_max_dt_s" => plant_numerics["max_dt"], "t_ads_nominal_s" => point.t_nom,
        "t_ads_factor" => point.factor, "row_t_ads_s" => point.row.t_ads, "row_P_I_Pa" => point.row.P_I,
        "amplitude_t_ads_s" => point.h_t, "amplitude_P_I_Pa" => point.h_P, "concurrency" => concurrency, "run_files" => run_files,
    )
    write_output(run, "inputs.toml", ITEM5.inputs_text(repository, [[inputs[name] for name in TRACKED_INPUTS]; batch_path]; entries))

    runs_rows = Vector{Any}[]
    for step in steps, slot in SLOTS
        push!(runs_rows, run_row("step", step_runs[step][slot], slot))
    end
    foreach(slot -> push!(runs_rows, run_row("plant", plant_runs[slot], slot)), SLOTS)
    foreach(slot -> push!(runs_rows, run_row("identity", identity_runs[slot], slot)), SLOTS)
    write_output(run, "runs.csv", ITEM5.csv_text(RUNS_HEADER, runs_rows))

    gain_rows = Vector{Any}[]
    for step in steps, (lever, _) in ITEM5.LEVERS, (name, _, _) in ITEM5.QUANTITIES
        push!(gain_rows, gain_row("n30", n30_gains[step][(lever, name)], lever, name))
    end
    for (lever, _) in ITEM5.LEVERS, (name, _, _) in ITEM5.QUANTITIES
        push!(gain_rows, gain_row("plant", plant_gains[(lever, name)], lever, name))
    end
    write_output(run, "gains.csv", ITEM5.csv_text(GAINS_HEADER, gain_rows))

    comparison_rows = Vector{Any}[]
    for step in steps, (lever, amplitude_unit) in ITEM5.LEVERS, (name, _, unit) in ITEM5.QUANTITIES
        n, p = n30_gains[step][(lever, name)], plant_gains[(lever, name)]
        number = (gain::NamedTuple, value::Any) -> gain.evaluated ? value : nothing
        comparison = comparisons[(step, lever, name)]
        push!(
            comparison_rows, Any[
                step, lever, name, unit, "$unit/$amplitude_unit", n.evaluated, number(n, n.g.central), number(n, n.g.resolution),
                number(n, n.g.resolved), p.evaluated, number(p, p.g.central), number(p, p.g.resolution), number(p, p.g.resolved),
                comparison, ITEM5.finding_status(comparison), name in RULE_QUANTITIES,
            ],
        )
    end
    write_output(run, "comparison.csv", ITEM5.csv_text(COMPARISON_HEADER, comparison_rows))

    timing_rows = Vector{Any}[]
    for step in steps, slot in SLOTS
        r, t = step_runs[step][slot], timings[(step, slot)]
        push!(
            timing_rows, Any[
                r.label, r.run_id, step, slot, r.config["css"]["confirm_cycles"], t.run_s, t.load_build_s, t.compile_s, t.newton_s,
                t.newton_ministeps, t.cycle_scheduled_median_s, t.cycle_newton_steps_median_s, t.cycle_ministeps_median,
                t.peak_memory_bytes, CYCLE_NOTE,
            ],
        )
    end
    write_output(run, "timing.csv", ITEM5.csv_text(TIMING_HEADER, timing_rows))
    step_medians = Dict{Float64, NamedTuple}()
    for step in steps
        ts = [timings[(step, slot)] for slot in SLOTS]
        m = (field::Symbol) -> median_of([getfield(t, field) for t in ts])
        step_medians[step] = (;
            run_s = m(:run_s), load_build_s = m(:load_build_s), compile_s = m(:compile_s), newton_s = m(:newton_s),
            newton_ministeps = m(:newton_ministeps), cycle_scheduled = m(:cycle_scheduled_median_s),
            cycle_newton_steps = m(:cycle_newton_steps_median_s), cycle_ministeps = m(:cycle_ministeps_median), peak = m(:peak_memory_bytes),
        )
    end
    timing_step_rows = Vector{Any}[]
    for step in steps
        s = step_medians[step]
        push!(
            timing_step_rows, Any[
                step, length(SLOTS), concurrency, s.run_s, s.load_build_s, s.compile_s, s.newton_s, s.newton_ministeps,
                s.cycle_scheduled, s.cycle_newton_steps, s.cycle_ministeps, s.peak, CYCLE_NOTE,
            ],
        )
    end
    write_output(run, "timing_steps.csv", ITEM5.csv_text(TIMING_STEPS_HEADER, timing_step_rows))

    # The 1 s rerun against item 5: recorded and flagged, never refused.
    identity_step = maximum(steps)
    identity_rows = Vector{Any}[]
    for slot in SLOTS
        new, old = step_runs[identity_step][slot], identity_runs[slot]
        differing = [
            row_differences(new.steady.row, old.steady.row, nothing);
            ["css." * c for c in row_differences(css_steady_row(new.directory), css_steady_row(old.directory), nothing)]
        ]
        push!(identity_rows, identity_row("steady", slot, new.run_id, old.run_id, differing))
    end
    for slot in SLOTS
        new, old = step_runs[identity_step][slot], identity_runs[slot]
        found = ITEM5.first_difference(new.config, old.config, "")
        push!(identity_rows, identity_row("config", slot, new.run_id, old.run_id, found === nothing ? String[] : [found]))
    end
    new_gains = Dict((r[1], r[3], r[5], r[6]) => Dict(zip(GAINS_HEADER, ITEM5.csv_cell.(r))) for r in gain_rows)
    for (model, max_dt) in (("n30", identity_step), ("plant", plant_numerics["max_dt"])), (lever, _) in ITEM5.LEVERS, (name, _, _) in ITEM5.QUANTITIES
        new = new_gains[(model, max_dt, lever, name)]
        old = [r for r in kept_gains if r["model"] == model && r["lever"] == lever && r["quantity"] == name]
        differing = length(old) == 1 ? row_differences(new, only(old), IDENTITY_GAIN_COLUMNS) : ["row absent from the kept gains.csv"]
        push!(identity_rows, identity_row("gain", "$model $lever $name", new["run_centre"], settings.identity["kept_report"], differing))
    end
    write_output(run, "identity.csv", ITEM5.csv_text(IDENTITY_HEADER, identity_rows))

    # The summary: per step, and the summary rule (a reading aid, no criterion).
    summary_steps = Dict{String, Any}[]
    for step in rule.ordered
        statuses = rule_statuses[step]
        push!(
            summary_steps, Dict{String, Any}(
                "max_dt_s" => step, "qualifies" => rule.qualifies[step],
                "same_sign" => count(==("same sign"), statuses), "resolved_sign_difference" => count(==("resolved sign difference"), statuses),
                "sign_unresolved" => count(==("sign unresolved"), statuses), "not_evaluated" => count(==("not evaluated"), statuses),
                "cycle_scheduled_median_s" => step_medians[step].cycle_scheduled, "newton_s_median" => step_medians[step].newton_s,
            ),
        )
    end
    summary = Dict{String, Any}(
        "label" => "reported; no criterion", "cycle_time_label" => CYCLE_NOTE, "cost_note" => COST_NOTE,
        "rule" => "a step qualifies when every Pu and Re gain, for both inputs, has finding status \"same sign\"; E_T and productivity are reported, not in the rule",
        "coarsest_qualifying_max_dt_s" => rule.coarsest === nothing ? "none" : rule.coarsest,
        "qualifying_max_dt_s" => rule.qualifying,
        "inconsistent_max_dt_s" => rule.inconsistent, "not_evaluated_finer_max_dt_s" => rule.not_evaluated_finer,
        "consistency_note" => consistency_note(rule), "concurrency" => concurrency, "steps" => summary_steps,
    )
    # With no qualifying step there is nothing to be consistent with: `consistent` is absent.
    rule.coarsest === nothing || (summary["consistent"] = isempty(rule.inconsistent))
    write_output(
        run, "summary.toml", "# Steady-state gain check across controller max_dt (plan Sec. 3.5, amendment 2026-12-26): reported; no criterion.\n" *
            sprint(io -> TOML.print(io, summary; sorted = true)),
    )
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[1])
end
