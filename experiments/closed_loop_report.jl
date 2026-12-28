# Pilot report of the closed-loop runs (docs/plans/mpc-closed-loop-harness.md, Sec. 5,
# W29): reads run directories of experiments/closed_loop.jl, made on the cluster and on
# the Mac, and writes into its own run directory the criteria CP1-CP9 of Sec. 5 and the
# tables they are read from. Writes no model result.
#
#     julia --project experiments/closed_loop_report.jl experiments/configs/closed_loop_report.toml
#
# Times in s, memory in bytes, amounts in mol, specific energy in J kg^-1. Criteria read
# over cycles (CP2, CP3, CP6-CP9) use the cycles after each run's warm-up (`[run]
# warmup_cycles` of its config; plan Sec. 2.4, "flagged and excluded from every
# criterion"); criteria on whole runs (CP1 completion, CP4 determinism, CP5 memory) read
# every file. Only complete runs enter CP2-CP9. A criterion whose inputs are absent is
# "not evaluated", never "pass"; CP7, CP8 and CP9 are reported, with CP8's real-time check
# a pass or fail.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: config_seed, package_root
using TOML: TOML

# The closed-loop script (its column names, tables and the training settings it reads its
# plant tables with) and the training report (its statistics and criteria rows), each in
# its own module, since each defines its own `main`. Base.include: the tests include this
# script into a bare Module().
const CLOSED_LOOP = Module(:ClosedLoopScript)
Base.include(CLOSED_LOOP, joinpath(@__DIR__, "closed_loop.jl"))
const TRAINING_REPORT = Module(:TrainingReportScript)
Base.include(TRAINING_REPORT, joinpath(@__DIR__, "mpc_training_report.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "execution.jl"))

const TOP_ENTRIES = ("seed", "execution", "inputs", "criteria", "runs", "determinism", "machines", "sizing", "gate")
# The optional [gate] table: the run IDs of the UKF run and of its NoCorrection twin (filter
# plan question 6; CL55).
const GATE_ENTRIES = ("ukf", "twin")
const INPUT_ENTRIES = ("array_manifest", "array_check", "sacct_export", "backup_log", "timed_budget_run")
const CRITERIA_ENTRIES = (
    "b_fp_mol", "memory_fraction", "cost_cycles", "cost_rungs", "cost_machine", "qos_walltime_s", "qos_fraction", "delta_Pu",
)
const RUN_ENTRIES = ("id", "machine", "directory")
const MACHINES = ("mac", "cluster")
# The outputs of plan Sec. 2.4 every closed-loop run writes; a controlled rung also the
# controller's start and Newton route, a plant Newton start css.csv.
const REQUIRED_OUTPUTS = (
    "config.toml", "provenance.toml", "mismatch.toml", "load_timing.toml", "cycles.csv", "decisions.csv",
    "candidates.csv", "estimates.csv", "decision_timing.csv", "timing.csv", "states_index.csv",
)
const CONTROLLED_OUTPUTS = ("controller_start.bin", CLOSED_LOOP.CONTROLLER_NEWTON_OUTPUTS.css)
# CP4's excluded files: those of plan Sec. 5; by decision 4 of 2026-12-18, the two further
# time-stamped files CL19 excludes; and the plant Newton route's timing file, time-stamped
# in the same way (review of 2026-12-19); W21c's (W35) cycle-end and block timings, timing
# files like decision_timing.csv (closed-loop plan Sec. 3, Changes to existing files).
const TIMED_OUTPUTS = (
    "timing.csv", "decision_timing.csv", "provenance.toml", "load_timing.toml", CLOSED_LOOP.CONTROLLER_NEWTON_OUTPUTS.timing,
    CLOSED_LOOP.TRAINING.MPC_NEWTON_OUTPUTS.timing, "cycle_end_timing.csv", "block_timing.csv",
)
# How `admit_plan` words a refusal for t_solve, and the exception a refused candidate
# carries (`CandidateRefused`, whose message `failure_reason` writes first).
const T_SOLVE_REFUSAL = "before tau + t_solve"
const SETTER_REFUSAL = "CandidateRefused"
const INVENTORY_ENTRIES = ("gas_CO2", "gas_N2", "adsorbed_CO2", "adsorbed_N2")

const RUNS_HEADER = [
    "id", "machine", "directory", "rung", "estimator", "complete", "problems", "cycles", "warmup_cycles", "maxrss_bytes",
    "job_memory_bytes", "maxrss_over_job", "cost_per_cycle_s", "max_residual_ratio", "balance_within_bound",
    "noncausal_decisions", "t_solve_refusals",
]
const CP7_HEADER = ["first", "second", "cycle", "decisions_equal", "diff_Pu", "diff_Re", "diff_beta", "diff_E_T_J_kg"]
const CP8_HEADER = [
    "id", "machine", "rung", "estimator", "cycles_used", "decisions", "decisions_per_cycle_mean", "decisions_per_cycle_min",
    "decisions_per_cycle_max", "candidates_mean", "candidates_max", "failed_mean", "failed_max", "decision_time_mean_s",
    "decision_time_max_s", "threads_max", "infeasible_decisions", "upper_bound_stops", "merged_stops", "decision_changes",
    "refused_plans", "setter_refusals", "cycles_below_Pu_min", "prediction_cycles", "Pu_error_max", "Re_error_max",
    "beta_error_max", ["inventory_error_$(name)_max_mol" for name in INVENTORY_ENTRIES]..., "delta_band_decisions",
    "delta_band_gap_max",
]
const DELTA_BAND_HEADER = ["id", "cycle", "point", "Pu", "Re_omega", "band_candidates", "band_best_Re_omega", "gap_Re_omega"]
const CP9_HEADER = ["id", "cycles_used", "autocorr_Pu_lag1", "mean_Pu", "mean_Re", "mean_Re_omega"]
const CRITERIA_HEADER = ["criterion", "status", "value", "limit", "detail"]
const GATE_HEADER = [
    "inventory", "ukf_max_mol", "twin_max_mol", "ukf_mean_mol", "twin_mean_mol", "no_worse",
]

"""
    csv_fields(line::AbstractString) -> Vector{String}

The fields of one CSV line: separated by commas outside double quotes; a quoted field
without its quotes, a doubled quote inside it read as one (as `quoted` of closed_loop.jl
writes the `reason` fields of decisions.csv and candidates.csv). `ArgumentError` for an
unterminated quote.
"""
function csv_fields(line::AbstractString)
    fields, field = String[], IOBuffer()
    chars = collect(line)
    inside, k = false, 1
    while k <= length(chars)
        c = chars[k]
        if inside && c == '"'
            if k < length(chars) && chars[k + 1] == '"'
                write(field, '"')
                k += 1
            else
                inside = false
            end
        elseif inside
            write(field, c)
        elseif c == '"'
            inside = true
        elseif c == ','
            push!(fields, String(take!(field)))
        else
            write(field, c)
        end
        k += 1
    end
    inside && throw(ArgumentError("unterminated quoted field in the CSV line $(repr(line))"))
    push!(fields, String(take!(field)))
    return fields
end

"""
    csv_cell(value::Any) -> String

The text of one CSV cell: empty for `missing` or `nothing`, otherwise `string(value)`
(numbers in full precision), in double quotes with inner quotes doubled if it holds a
comma or a quote.
"""
function csv_cell(value::Any)
    text = (value === missing || value === nothing) ? "" : string(value)
    return occursin(r"[,\"]", text) ? "\"" * replace(text, "\"" => "\"\"") * "\"" : text
end

"""
    csv_text(header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> String

Comma-separated text with the `header` line and one line per row (a collection of cells).
"""
csv_text(header::AbstractVector{<:AbstractString}, rows::AbstractVector) =
    join([join(header, ','); [join(csv_cell.(row), ',') for row in rows]] .* "\n")

"""
    read_table(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path`, each by column name, as text; its complete lines only
(`read_output`), fields as `csv_fields` reads them. `ArgumentError` naming the file and
line for a row with another number of fields than the header.
"""
function read_table(path::AbstractString)
    lines = read_output(path).lines
    isempty(lines) && return Dict{String, String}[]
    header = csv_fields(first(lines))
    rows = Dict{String, String}[]
    for (n, line) in enumerate(lines[2:end])
        fields = csv_fields(line)
        length(fields) == length(header) ||
            throw(ArgumentError("$path line $(n + 1) has $(length(fields)) fields for $(length(header)) columns"))
        push!(rows, Dict{String, String}(zip(header, fields)))
    end
    return rows
end

"""
    number(row::AbstractDict, name::AbstractString) -> Float64

The column `name` of a CSV row as a number.
"""
number(row::AbstractDict, name::AbstractString) = parse(Float64, row[name])

"""
    cycle_of(row::AbstractDict) -> Int

The `cycle` column of a CSV row.
"""
cycle_of(row::AbstractDict) = parse(Int, row["cycle"])

"""
    after_warmup(rows::AbstractVector{<:AbstractDict}, warmup::Integer) -> Vector

The rows whose `cycle` follows the first `warmup` cycles (plan Sec. 2.4: warm-up cycles
are excluded from every criterion).
"""
after_warmup(rows::AbstractVector{<:AbstractDict}, warmup::Integer) = filter(row -> cycle_of(row) > warmup, rows)

"""
    largest(x::AbstractVector) -> Any

The largest of `x`, `missing` if it is empty.
"""
largest(x::AbstractVector) = isempty(x) ? missing : maximum(x)

"""
    mean_or_missing(x::AbstractVector) -> Any

Σ x / n, `missing` if `x` is empty.
"""
mean_or_missing(x::AbstractVector) = isempty(x) ? missing : TRAINING_REPORT.mean(x)

"""
    results_path(root::AbstractString, value::Any, name::AbstractString; directory::Bool = false) -> String

The `[inputs]` entry `name` with the value `value` as a path, relative to the results
`root` or absolute; `ArgumentError` naming it if it is not a string or not an existing
file (a directory if `directory`).
"""
function results_path(root::AbstractString, value::Any, name::AbstractString; directory::Bool = false)
    value isa AbstractString || throw(ArgumentError("[inputs] $name must be a path, got $(repr(value))"))
    path = joinpath(root, value)
    (directory ? isdir(path) : isfile(path)) ||
        throw(ArgumentError("[inputs] $name = $(repr(value)) is not a $(directory ? "directory" : "file") in the results root $(repr(root))"))
    return path
end

"""
    run_list(config::AbstractDict, table::AbstractString, count::Union{Nothing, Integer}) -> Vector{String}

The `runs` (run IDs) of the optional `[table]`, exactly `count` of them unless `count` is
`nothing`; empty if the table is absent. `ArgumentError` naming the table otherwise.
"""
function run_list(config::AbstractDict, table::AbstractString, count::Union{Nothing, Integer})
    haskey(config, table) || return String[]
    entries = config[table]
    entries isa AbstractDict || throw(ArgumentError("[$table] must be a table, got $(repr(entries))"))
    check_known_entries(entries, ("runs",); table_name = table)
    ids = get(entries, "runs", nothing)
    (ids isa AbstractVector && all(id -> id isa AbstractString, ids) && allunique(ids)) ||
        throw(ArgumentError("[$table] runs must be an array of distinct run IDs, got $(repr(ids))"))
    count === nothing || length(ids) == count ||
        throw(ArgumentError("[$table] runs must name $count runs, got $(repr(ids))"))
    return String.(ids)
end

"""
    report_settings(config::AbstractDict, root::AbstractString, repository::AbstractString) -> NamedTuple

The checked report config:
- `inputs`, every entry optional: `array_manifest` (a path relative to `repository` or
  absolute; CP5 reads its `[job] memory_bytes`), `array_check` (the run directory of
  experiments/array_check.jl for the array; its `batch.toml`), `sacct_export` (the output
  of `sacct -P --format=JobID,State,ExitCode` for the array's jobs), `backup_log` (the
  results backup's log) and `timed_budget_run` (W21b's run directory; its config's
  `[controller.search] max_evaluations`), the last four relative to the results `root`
  or absolute; each refused if it is given but does not exist;
- `criteria`: `b_fp_mol` (B_fp of INV-6, mol), `memory_fraction` (CP5, in (0, 1]),
  `cost_cycles` (CP6's run length in cycles), `cost_rungs` (CP6's `[rung] kind`s, not
  "nominal"), `cost_machine`, `qos_walltime_s` (s), `qos_fraction` and `delta_Pu` (the δ
  of question 7, 1);
- `runs`: per `[[runs]]` its `id`, `machine` (mac or cluster) and `directory`, relative
  to `root`, each refused if it is not a directory there;
- `determinism` (CP4) and `machines` (CP7, the Mac run first): two run IDs each;
  `sizing` (CP9): run IDs; each optional, and an ID not among the runs leaves its
  criterion not evaluated;
- `gate`, the optional `[gate]` table's `ukf` and `twin` run IDs (CL55), `nothing`
  without it; an ID not among the runs leaves the gate not evaluated.
Unknown entries are refused everywhere.
"""
function report_settings(config::AbstractDict, root::AbstractString, repository::AbstractString)
    check_known_entries(config, TOP_ENTRIES; table_name = "config")
    config_seed(config)
    execution_settings(config)
    inputs = get(config, "inputs", Dict{String, Any}())
    inputs isa AbstractDict || throw(ArgumentError("[inputs] must be a table, got $(repr(inputs))"))
    check_known_entries(inputs, INPUT_ENTRIES; table_name = "inputs")
    job_memory = if haskey(inputs, "array_manifest")
        value = inputs["array_manifest"]
        value isa AbstractString || throw(ArgumentError("[inputs] array_manifest must be a path, got $(repr(value))"))
        path = joinpath(repository, value)
        isfile(path) || throw(ArgumentError("[inputs] array_manifest = $(repr(value)) is not a file"))
        job = get(TOML.parsefile(path), "job", nothing)
        job isa AbstractDict || throw(ArgumentError("[inputs] array_manifest $(repr(value)) has no [job] table"))
        positive_integer(job, "memory_bytes"; table_name = "job")
    else
        missing
    end
    given = (name::AbstractString; directory::Bool = false) ->
    haskey(inputs, name) ? results_path(root, inputs[name], name; directory) : nothing
    timed_run = given("timed_budget_run"; directory = true)
    timed_budget = if timed_run === nothing
        missing
    else
        timed = TOML.parsefile(joinpath(timed_run, "config.toml"))
        search = get(get(timed, "controller", Dict{String, Any}()), "search", nothing)
        search isa AbstractDict ||
            throw(ArgumentError("[inputs] timed_budget_run $(repr(inputs["timed_budget_run"])) has no [controller.search] in its config"))
        positive_integer(search, "max_evaluations"; table_name = "controller.search")
    end

    criteria = config_table(config, "criteria")
    check_known_entries(criteria, CRITERIA_ENTRIES; table_name = "criteria")
    real = (name::AbstractString, unit::AbstractString) -> positive_real(criteria, name, unit; table_name = "criteria")
    memory_fraction = real("memory_fraction", "1")
    memory_fraction <= 1 || throw(ArgumentError("[criteria] memory_fraction must be in (0, 1], got $memory_fraction"))
    rungs = get(criteria, "cost_rungs", nothing)
    controlled = filter(!=("nominal"), CLOSED_LOOP.RUNG_KINDS)
    (rungs isa AbstractVector && !isempty(rungs) && all(r -> r in controlled, rungs)) ||
        throw(ArgumentError("[criteria] cost_rungs must be a non-empty array of $(join(controlled, ", ")), got $(repr(rungs))"))
    machine = get(criteria, "cost_machine", nothing)
    machine in MACHINES || throw(ArgumentError("[criteria] cost_machine must be one of $(join(MACHINES, ", ")), got $(repr(machine))"))
    limits = (;
        b_fp = real("b_fp_mol", "mol"), memory_fraction, cost_cycles = positive_integer(criteria, "cost_cycles"; table_name = "criteria"),
        cost_rungs = String.(rungs), cost_machine = String(machine), qos_walltime = real("qos_walltime_s", "s"),
        qos_fraction = real("qos_fraction", "1"), delta_Pu = real("delta_Pu", "1"),
    )

    runs_list = get(config, "runs", nothing)
    (runs_list isa AbstractVector && !isempty(runs_list)) ||
        throw(ArgumentError("the report config needs one or more [[runs]], got $(repr(runs_list))"))
    runs = map(enumerate(runs_list)) do (k, run)
        check_known_entries(run, RUN_ENTRIES; table_name = "runs[$k]")
        id, machine, directory = get(run, "id", nothing), get(run, "machine", nothing), get(run, "directory", nothing)
        id isa AbstractString || throw(ArgumentError("[runs[$k]] id must be a string, got $(repr(id))"))
        machine in MACHINES || throw(ArgumentError("[runs[$k]] machine must be one of $(join(MACHINES, ", ")), got $(repr(machine))"))
        (directory isa AbstractString && isdir(joinpath(root, directory))) ||
            throw(ArgumentError("[runs[$k]] directory = $(repr(directory)) is not a run directory in the results root $(repr(root))"))
        (; id = String(id), machine = String(machine), directory = String(directory))
    end
    allunique(run.id for run in runs) || throw(ArgumentError("[[runs]] lists an id twice"))
    gate = if haskey(config, "gate")
        table = config_table(config, "gate")
        check_known_entries(table, GATE_ENTRIES; table_name = "gate")
        ids = [get(table, name, nothing) for name in GATE_ENTRIES]
        all(id -> id isa AbstractString, ids) ||
            throw(ArgumentError("[gate] ukf and twin must be run IDs, got $(repr(ids))"))
        (; ukf = String(ids[1]), twin = String(ids[2]))
    else
        nothing
    end
    return (;
        job_memory, array_check = given("array_check"; directory = true), sacct_export = given("sacct_export"),
        backup_log = given("backup_log"), timed_budget, limits, runs, determinism = run_list(config, "determinism", 2),
        machines = run_list(config, "machines", 2), sizing = run_list(config, "sizing", nothing), gate,
    )
end

"""
    run_config(directory::AbstractString) -> NamedTuple

What the report reads from the config.toml of a closed-loop run directory: `training`,
the `mpc_training_settings` of its plant tables (as `closed_loop_settings` reads them, so
that a `full_state` config is read too), its `rung` and `estimator` kinds, `Pu_min` and
the controller's scales `t_ads_scale` (s) and `P_I_scale` (Pa).
"""
function run_config(directory::AbstractString)
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    return (;
        training = CLOSED_LOOP.TRAINING.mpc_training_settings(CLOSED_LOOP.plant_config(config)), rung = String(config["rung"]["kind"]),
        estimator = String(config["estimator"]["kind"]), Pu_min = Float64(config["controller"]["Pu_min"]),
        t_ads_scale = Float64(config["controller"]["t_ads_scale"]), P_I_scale = Float64(config["controller"]["P_I_scale"]),
    )
end

"""
    completeness(directory::AbstractString, info::NamedTuple) -> Vector{String}

The problems of a closed-loop run directory with its `run_config` `info` that keep it
from being complete (CP1, outputs of plan Sec. 2.4): no `end_time` in its provenance; an
output missing (`REQUIRED_OUTPUTS`; `CONTROLLED_OUTPUTS` for a controlled rung; css.csv
on a plant Newton start); a CSV file whose last line is incomplete; cycles.csv or
timing.csv without one row per cycle of its config; for a controlled rung,
decision_timing.csv without one row per decision, estimates.csv without one per decision
and cycle end, candidates.csv without the decisions' `candidates` rows; states_index.csv
without one row per decision and cycle end; state files whose bytes are not one record
of 7N + 27 Float64 per indexed state. Empty if complete.
"""
function completeness(directory::AbstractString, info::NamedTuple)
    problems = String[]
    file = (name::AbstractString) -> joinpath(directory, name)
    haskey(TOML.parsefile(file("provenance.toml")), "end_time") || push!(problems, "no end_time")
    controlled = info.rung != "nominal"
    required = [REQUIRED_OUTPUTS...]
    controlled && append!(required, CONTROLLED_OUTPUTS)
    info.training.initial === :newton && push!(required, CLOSED_LOOP.TRAINING.MPC_NEWTON_OUTPUTS.css)
    for name in required
        isfile(file(name)) || push!(problems, "missing $name")
    end
    for name in sort!(filter(endswith(".csv"), readdir(directory)))
        read_output(file(name)).incomplete && push!(problems, "incomplete $name")
    end
    table = (name::AbstractString) -> isfile(file(name)) ? read_table(file(name)) : missing
    rows_problem = (name::AbstractString, rows::Integer, expected::Integer, what::AbstractString) ->
    rows == expected || push!(problems, "$name has $rows rows for $expected $what")
    cycles = info.training.cycles
    for name in ("cycles.csv", "timing.csv")
        rows = table(name)
        rows === missing || rows_problem(name, length(rows), cycles, "cycles")
    end
    decisions = table("decisions.csv")
    decisions === missing && return problems
    n = length(decisions)
    if controlled
        for (name, expected, what) in (("decision_timing.csv", n, "decisions"), ("estimates.csv", n + cycles, "decisions and cycle ends"))
            rows = table(name)
            rows === missing || rows_problem(name, length(rows), expected, what)
        end
        candidates = table("candidates.csv")
        candidates === missing ||
            rows_problem("candidates.csv", length(candidates), sum((parse(Int, d["candidates"]) for d in decisions); init = 0), "candidates of decisions.csv")
    end
    index = table("states_index.csv")
    if index !== missing
        rows_problem("states_index.csv", length(index), n + cycles, "decisions and cycle ends")
        record = 8 * CO2CaptureAdsorptionModels.state_record_length(info.training.ncells)
        bytes = sum((isfile(file(f)) ? filesize(file(f)) : 0 for f in unique(row["file"] for row in index)); init = 0)
        bytes == record * length(index) || push!(problems, "state files hold $bytes bytes for $(length(index)) states")
    end
    return problems
end

"""
    run_summary(run::NamedTuple, root::AbstractString, b_fp::Real) -> NamedTuple

What the report reads from one listed run (`id`, `machine`, `directory` in the results
`root`): its `path`, `provenance`, `info` (`run_config`, `nothing` without a config),
`problems` and `complete`; for a complete run also its tables after the warm-up
(`cycles`, `decisions`, `candidates`, `estimates`, `decision_timing`, `timing`), the
largest residual over its bound (`max_ratio`, CP2) and whether every residual is within
bound + `b_fp` (mol), the non-causal decisions and plans refused for t_solve (CP3) and
the mean wall time per cycle (`cost`, s).
"""
function run_summary(run::NamedTuple, root::AbstractString, b_fp::Real)
    path = joinpath(root, run.directory)
    file = (name::AbstractString) -> joinpath(path, name)
    missing_files = [name for name in ("config.toml", "provenance.toml") if !isfile(file(name))]
    if !isempty(missing_files)
        return (; run..., path, provenance = Dict{String, Any}(), info = nothing, problems = ["missing $name" for name in missing_files], complete = false)
    end
    provenance = TOML.parsefile(file("provenance.toml"))
    info = run_config(path)
    problems = completeness(path, info)
    base = (; run..., path, provenance, info, problems, complete = isempty(problems))
    isempty(problems) || return base
    warmup = info.training.warmup_cycles
    after = (name::AbstractString) -> after_warmup(read_table(file(name)), warmup)
    cycles, decisions, timing = after("cycles.csv"), after("decisions.csv"), after("timing.csv")
    ratios = [abs(number(row, "residual_$(i)_mol")) / number(row, "bound_mol") for row in cycles for i in ("CO2", "N2")]
    within = all(abs(number(row, "residual_$(i)_mol")) <= number(row, "bound_mol") + b_fp for row in cycles for i in ("CO2", "N2"))
    walls = [number(row, "wall_s") for row in timing]
    return (;
        base..., warmup, cycles, decisions, candidates = after("candidates.csv"), estimates = after("estimates.csv"),
        decision_timing = after("decision_timing.csv"), walls, cost = mean_or_missing(walls), max_ratio = largest(ratios),
        within, noncausal = count(row -> row["causal"] != "true", decisions),
        t_solve_refusals = count(row -> row["status"] == "refused" && occursin(T_SOLVE_REFUSAL, row["reason"]), decisions),
    )
end

"""
    runs_row(s::NamedTuple, job_memory::Any) -> Vector{Any}

The runs.csv row of a run summary `s` (`run_summary`); `job_memory` (bytes) the array
task's request, applied to cluster runs only; only its completeness for an incomplete run.
"""
function runs_row(s::NamedTuple, job_memory::Any)
    head = Any[s.id, s.machine, s.directory, s.info === nothing ? missing : s.info.rung, s.info === nothing ? missing : s.info.estimator, s.complete, join(s.problems, "; ")]
    s.complete || return [head; fill(missing, length(RUNS_HEADER) - length(head))]
    maxrss = s.provenance["maxrss_bytes"]
    request = s.machine == "cluster" ? job_memory : missing
    return [
        head; s.info.training.cycles; s.warmup; maxrss; request; request === missing ? missing : maxrss / request; s.cost;
        s.max_ratio; s.within; s.noncausal; s.t_solve_refusals
    ]
end

"""
    SAME_PLAN_SCALED -> Float64

1e-6: two successful candidates of one decision are the same plan when both their t_ads
and their P_I differ by at most this in the scaled variables (`[controller] t_ads_scale`
and `P_I_scale`). NOMAD evaluates some plans twice, exactly, or up to 2.5e-11 apart in
the scaled variables (up to about 35,000 ulps of t_ads), and distinct plans of one
decision lie 4.5e-3 or more apart, so 1e-6 lies decades from both (r2, r6 and r7 of
phase A; closed-loop plan Sec. 4, W29, CP8's δ band, where the run directories are named).
"""
const SAME_PLAN_SCALED = 1.0e-6

"""
    distinct_plans(rows::AbstractVector, t_ads_scale::Real, P_I_scale::Real) -> Vector

The candidates.csv `rows` without repeated plans: each row is compared, in the given
order, with the rows kept before it, and dropped if both its t_ads (s) and its P_I (Pa)
are within `SAME_PLAN_SCALED` of one of theirs in the scaled variables (`t_ads_scale`
s, `P_I_scale` Pa).
"""
function distinct_plans(rows::AbstractVector, t_ads_scale::Real, P_I_scale::Real)
    same = (a::AbstractDict, b::AbstractDict) ->
    abs(number(a, "t_ads_s") - number(b, "t_ads_s")) / t_ads_scale <= SAME_PLAN_SCALED &&
        abs(number(a, "P_I_Pa") - number(b, "P_I_Pa")) / P_I_scale <= SAME_PLAN_SCALED
    kept = eltype(rows)[]
    for row in rows
        any(k -> same(row, k), kept) || push!(kept, row)
    end
    return kept
end

"""
    delta_band_rows(s::NamedTuple, delta::Real) -> Vector{Vector{Any}}

Question 7's band for each infeasible-mode decision after the warm-up of a complete run
`s` with a chosen candidate: the distinct plans (`distinct_plans`, with the run's scales)
among the successful candidates of the same decision whose predicted Pu is within `delta`
(1) of the chosen one's on either side, the best predicted Re_omega among them and its
gap to the chosen one's (decisions.csv). Rows of `DELTA_BAND_HEADER`.
"""
function delta_band_rows(s::NamedTuple, delta::Real)
    rows = Vector{Any}[]
    for d in s.decisions
        (d["infeasible"] == "true" && !isempty(d["Pu"])) || continue
        Pu, Re_omega = number(d, "Pu"), number(d, "Re_omega")
        within = [
            c for c in s.candidates
                if (c["cycle"], c["point"]) == (d["cycle"], d["point"]) && c["ok"] == "true" && abs(number(c, "Pu") - Pu) <= delta
        ]
        band = [number(c, "Re_omega") for c in distinct_plans(within, s.info.t_ads_scale, s.info.P_I_scale)]
        best = largest(band)
        push!(rows, Any[s.id, d["cycle"], d["point"], Pu, Re_omega, length(band), best, best === missing ? missing : best - Re_omega])
    end
    return rows
end

"""
    cp8_row(s::NamedTuple, band::AbstractVector) -> Vector{Any}

CP8, reported for a complete run `s` over its cycles after the warm-up (`CP8_HEADER`):
decisions per cycle; candidates and failed candidates per decision; the time per decision
(estimate + search, s) and the threads it ran on; infeasible-mode decisions; stops at the
upper bound and merged stops; cycle-to-cycle changes of the realised decision (t_ads,
P_I); refused plans (any reason); failed candidates refused with an `ArgumentError` (a
setter's refusal); cycles below the run's Pu_min (plant); for each cycle whose stop a
plan of its own set (`source` > 0), the largest |predicted - realised| of Pu, Re and beta
with the chosen candidate's prediction; the largest |estimate - plant| of each bed
inventory entry (mol, estimates.csv); and the number and largest gap of its `band` rows
(`delta_band_rows`).
"""
function cp8_row(s::NamedTuple, band::AbstractVector)
    numbers = (rows::AbstractVector, name::AbstractString) -> [number(row, name) for row in rows]
    cycles = [cycle_of(row) for row in s.cycles]
    per_cycle = [count(d -> cycle_of(d) == k, s.decisions) for k in cycles]
    candidates, failed = numbers(s.decisions, "candidates"), numbers(s.decisions, "failed")
    times = [number(row, "estimate_s") + number(row, "search_s") for row in s.decision_timing]
    realised = [(row["t_ads_s"], row["P_I_Pa"]) for row in s.cycles]
    by_point = Dict((d["cycle"], d["point"]) => d for d in s.decisions)
    errors = Dict(name => Float64[] for name in ("Pu", "Re", "beta"))
    for row in s.cycles
        source = parse(Int, row["source"])
        source > 0 || continue
        d = get(by_point, (row["cycle"], string(source)), nothing)
        (d === nothing || isempty(d["Pu"])) && continue
        foreach(name -> push!(errors[name], abs(number(d, name) - number(row, name))), ("Pu", "Re", "beta"))
    end
    inventory = [largest([abs(number(e, "estimate_$(name)_mol") - number(e, "plant_$(name)_mol")) for e in s.estimates]) for name in INVENTORY_ENTRIES]
    return Any[
        s.id, s.machine, s.info.rung, s.info.estimator, length(cycles), length(s.decisions), mean_or_missing(per_cycle),
        isempty(per_cycle) ? missing : minimum(per_cycle), largest(per_cycle), mean_or_missing(candidates),
        largest(Int.(candidates)), mean_or_missing(failed), largest(Int.(failed)), mean_or_missing(times), largest(times),
        largest([parse(Int, row["threads"]) for row in s.decision_timing]), count(d -> d["infeasible"] == "true", s.decisions),
        count(row -> row["upper_bound"] == "true", s.cycles), count(row -> row["merged"] == "true", s.cycles),
        count(k -> realised[k] != realised[k - 1], 2:length(realised)), count(d -> d["status"] == "refused", s.decisions),
        count(c -> c["ok"] != "true" && startswith(c["reason"], SETTER_REFUSAL), s.candidates),
        count(row -> number(row, "Pu") < s.info.Pu_min, s.cycles), length(errors["Pu"]), largest(errors["Pu"]),
        largest(errors["Re"]), largest(errors["beta"]), inventory..., length(band), largest([r[end] for r in band if r[end] !== missing]),
    ]
end

"""
    cp7_rows(a::NamedTuple, b::NamedTuple) -> Vector{Vector{Any}}

CP7 for two complete runs (`a` on the Mac, `b` on the cluster) over the cycles after the
warm-up that both have (`CP7_HEADER`): whether their plans in decisions.csv (point,
t_ads, P_I as written, so bit for bit) are equal, and the differences a - b of Pu, Re,
beta and E_T (J kg^-1, `cycle_outcome` of the cycle's ledger with the run's own
parameters).
"""
function cp7_rows(a::NamedTuple, b::NamedTuple)
    plans = (s::NamedTuple, k::Integer) -> [(d["point"], d["plan_t_ads_s"], d["plan_P_I_Pa"]) for d in s.decisions if cycle_of(d) == k]
    rows_of = (s::NamedTuple) -> Dict(cycle_of(row) => row for row in s.cycles)
    E_T = (s::NamedTuple, row::AbstractDict) -> cycle_outcome(TRAINING_REPORT.cycle_ledger(row), s.info.training.p).E_T
    ca, cb = rows_of(a), rows_of(b)
    rows = Vector{Any}[]
    for k in sort!(collect(intersect(keys(ca), keys(cb))))
        ra, rb = ca[k], cb[k]
        push!(
            rows, Any[
                a.id, b.id, k, plans(a, k) == plans(b, k), number(ra, "Pu") - number(rb, "Pu"), number(ra, "Re") - number(rb, "Re"),
                number(ra, "beta") - number(rb, "beta"), E_T(a, ra) - E_T(b, rb),
            ],
        )
    end
    return rows
end

"""
    cp9_row(s::NamedTuple) -> Vector{Any}

CP9's per-run values of a complete run `s` over its cycles after the warm-up
(`CP9_HEADER`): the lag-1 autocorrelation of Pu and the means of Pu, Re and Re_omega.
"""
function cp9_row(s::NamedTuple)
    column = (name::AbstractString) -> [number(row, name) for row in s.cycles]
    return Any[
        s.id, length(s.cycles), TRAINING_REPORT.autocorrelation(column("Pu"), 1), mean_or_missing(column("Pu")),
        mean_or_missing(column("Re")), mean_or_missing(column("Re_omega")),
    ]
end

"""
    sample_sd(x::AbstractVector{<:Real}) -> Real

√(Σ (x - x̄)² / (n - 1)), x̄ = Σ x / n (CP9's between-run SD; n ≥ 2).
"""
function sample_sd(x::AbstractVector{<:Real})
    m = sum(x) / length(x)
    return sqrt(sum((x .- m) .^ 2) / (length(x) - 1))
end

"""
    exit_code_problems(path::AbstractString, cluster::AbstractVector) -> Vector{String}

CP1's exit codes from the sacct export at `path` (`|`-separated, with the columns JobID
and ExitCode): every allocation row (a JobID without a step suffix) must exit `0:0`, and
each cluster run summary in `cluster` must have the row of its provenance's Slurm array
job and task, `<job>_<task>`. The problems; empty if none.
"""
function exit_code_problems(path::AbstractString, cluster::AbstractVector)
    lines = filter(!isempty, readlines(path))
    isempty(lines) && return ["the sacct export $(repr(path)) is empty"]
    header = split(first(lines), '|')
    all(in(header), ("JobID", "ExitCode")) || throw(ArgumentError("the sacct export $(repr(path)) needs the columns JobID and ExitCode, got $(repr(header))"))
    rows = [Dict(zip(header, split(line, '|'))) for line in lines[2:end]]
    jobs = Dict(row["JobID"] => row["ExitCode"] for row in rows if !occursin('.', row["JobID"]))
    problems = ["$job exited $code" for (job, code) in sort!(collect(jobs)) if code != "0:0"]
    for s in cluster
        p = s.provenance
        if !(haskey(p, "slurm_array_job_id") && haskey(p, "slurm_array_task_id"))
            push!(problems, "$(s.id): no Slurm array IDs in its provenance")
            continue
        end
        job = "$(p["slurm_array_job_id"])_$(p["slurm_array_task_id"])"
        haskey(jobs, job) || push!(problems, "$(s.id): no sacct row for $job")
    end
    return problems
end

"""
    backup_problems(path::AbstractString, summaries::AbstractVector) -> Vector{String}

CP1's backup from the log at `path` of the results backup (lines ending
`backed up and verified (<kind>): <run directory name>`): each listed run whose directory
name has no such line. Empty if every run is backed up.
"""
function backup_problems(path::AbstractString, summaries::AbstractVector)
    backed_up = Set{String}()
    for line in eachline(path)
        m = match(r"backed up and verified \([^)]*\): (\S+)\s*$", line)
        m === nothing || push!(backed_up, m.captures[1])
    end
    return ["$(s.id): $(basename(s.directory)) not backed up" for s in summaries if !(basename(s.directory) in backed_up)]
end

"""
    determinism_differences(a::AbstractString, b::AbstractString) -> Vector{String}

The files of the run directories `a` and `b`, but `TIMED_OUTPUTS`, that are in one only
or whose bytes differ (CP4), sorted.
"""
function determinism_differences(a::AbstractString, b::AbstractString)
    files = (d::AbstractString) -> Set(f for f in readdir(d) if !(f in TIMED_OUTPUTS))
    fa, fb = files(a), files(b)
    differing = collect(symdiff(fa, fb))
    for f in intersect(fa, fb)
        read(joinpath(a, f)) == read(joinpath(b, f)) || push!(differing, f)
    end
    return sort!(differing)
end

"""
    gate_result(gate::NamedTuple, by_id::AbstractDict) -> NamedTuple

The gate criterion (filter plan question 6; gate rule of 27 Dec 2026; CL55) for the
`[gate]` pair `gate` (`ukf`, `twin` run IDs) among the run summaries `by_id`: per bed
inventory (`INVENTORY_ENTRIES`) the largest and the mean |estimate - plant| (mol) of
each run over its estimates.csv rows after the warm-up, both call kinds (decision and
cycle end, open point 8), and whether the UKF's largest is no larger than the twin's (a
tie passes). Returns `(; status, value, detail, rows)`, `rows` the gate.csv rows
(`GATE_HEADER`) and `value` the number of inventories in which the UKF is worse:
"not evaluated" (never a pass) if either ID is not listed, the estimators are not "ukf"
and "no_correction", or their configs differ outside `[estimator]` (these checked first,
so that an invalid pair is never a fail), or there are no estimates after the warm-up;
"fail" if either run of a valid pair is incomplete (a failed sigma point ends the run
without an end time) or the UKF is worse in any inventory; "pass" otherwise.
"""
function gate_result(gate::NamedTuple, by_id::AbstractDict)
    absent = [id for id in (gate.ukf, gate.twin) if !haskey(by_id, id)]
    isempty(absent) || return (; status = "not evaluated", value = missing, detail = "[gate] runs not listed: $(join(absent, ", "))", rows = Vector{Any}[])
    ukf, twin = by_id[gate.ukf], by_id[gate.twin]
    (ukf.info.estimator, twin.info.estimator) == ("ukf", "no_correction") || return (;
        status = "not evaluated", value = missing, rows = Vector{Any}[],
        detail = "estimators $(ukf.info.estimator) and $(twin.info.estimator), not ukf and no_correction",
    )
    outside = (s::NamedTuple) -> filter(pair -> first(pair) != "estimator", TOML.parsefile(joinpath(s.path, "config.toml")))
    outside(ukf) == outside(twin) ||
        return (; status = "not evaluated", value = missing, detail = "the configs differ outside [estimator]", rows = Vector{Any}[])
    incomplete = [s.id for s in (ukf, twin) if !s.complete]
    isempty(incomplete) || return (; status = "fail", value = missing, detail = "incomplete: $(join(incomplete, ", "))", rows = Vector{Any}[])
    (isempty(ukf.estimates) || isempty(twin.estimates)) &&
        return (; status = "not evaluated", value = missing, detail = "no estimates after the warm-up", rows = Vector{Any}[])
    errors = (s::NamedTuple, name::AbstractString) -> [abs(number(e, "estimate_$(name)_mol") - number(e, "plant_$(name)_mol")) for e in s.estimates]
    rows = Vector{Any}[]
    for name in INVENTORY_ENTRIES
        u, t = errors(ukf, name), errors(twin, name)
        push!(rows, Any[name, maximum(u), maximum(t), mean_or_missing(u), mean_or_missing(t), maximum(u) <= maximum(t)])
    end
    worse = [row[1] for row in rows if !row[end]]
    return (;
        status = isempty(worse) ? "pass" : "fail", value = length(worse), rows,
        detail = isempty(worse) ? "gate.csv" : "gate.csv; worse in $(join(worse, ", "))",
    )
end

"""
    reported(name::AbstractString, evaluated::Bool, value::Any, detail::AbstractString, absent::AbstractString) -> Vector{Any}

A criteria.csv row of a reported criterion: "reported" with `value` and `detail` if
`evaluated`; otherwise "not evaluated", no value, and `absent` as the detail.
"""
function reported(name::AbstractString, evaluated::Bool, value::Any, detail::AbstractString, absent::AbstractString)
    evaluated || return Any[name, "not evaluated", missing, missing, absent]
    return Any[name, "reported", value, missing, detail]
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Write the closed-loop pilot report of the config at `config_path` (`report_settings`)
from the run directories in `root` into a new run directory, and return it. Outputs:
- `runs.csv`: per listed run its completeness and, if complete, cycles, warm-up, peak
  resident memory (provenance) and its ratio to the array task's request (cluster runs),
  mean wall time per cycle, the largest residual over its bound and whether every
  residual is within bound + B_fp, non-causal decisions and plans refused for t_solve;
- `cp8.csv` (`cp8_row`) and `delta_band.csv` (`delta_band_rows`) per complete run;
- `cp7.csv` (`cp7_rows`) for the `[machines]` pair;
- `cp9.csv` (`cp9_row`) per complete run;
- `criteria.csv`, in this order:
  - CP1 (outputs): every listed run complete (`completeness`); CP1 (exit codes): the
    sacct export (`exit_code_problems`); CP1 (array_check): its `batch.toml` neither
    `failed` nor with problems; CP1 (backup): `backup_problems`; CP1: pass if all four
    pass, fail if any fails (the value counts them), otherwise not evaluated. The run
    directories are in the results root, so copied back, or the config is refused;
  - CP2: every residual within bound + B_fp; the value the largest ratio;
  - CP3: `causal` true and no plan refused for t_solve; the value the count of both;
  - CP4: `determinism_differences` of the `[determinism]` pair; the value their number;
  - CP5: the largest peak resident memory over the request among the cluster runs, at
    most `memory_fraction`;
  - CP6: per (estimator, rung) of the runs of `cost_rungs` on `cost_machine`, the mean
    wall time per cycle pooled over them × `cost_cycles`, at most `qos_fraction` ×
    `qos_walltime_s`; the value the largest;
  - CP7: reported, the first cycle whose plans differ (or "none");
  - CP8 (real time): the most candidates of any decision at most W21b's timed budget;
  - CP8: reported (cp8.csv, delta_band.csv);
  - CP9 (SD Pu), (SD Re), (SD Re_omega): reported, the sample SD (n - 1) over the
    `[sizing]` runs of their means;
  - Gate, only with a `[gate]` table (`gate_result`): pass, fail or not evaluated, the
    value the number of inventories in which the UKF is worse; with it `gate.csv`.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = report_settings(config, root, repository)
    apply_execution(config)
    limits = settings.limits
    summaries = [run_summary(run, root, limits.b_fp) for run in settings.runs]
    run = start_run("closed_loop_report", config_path; root, repository, purpose = "pilot report, not a model result")

    write_output(run, "runs.csv", csv_text(RUNS_HEADER, [runs_row(s, settings.job_memory) for s in summaries]))
    complete = filter(s -> s.complete, summaries)
    band = Dict(s.id => delta_band_rows(s, limits.delta_Pu) for s in complete)
    write_output(run, "cp8.csv", csv_text(CP8_HEADER, [cp8_row(s, band[s.id]) for s in complete]))
    write_output(run, "delta_band.csv", csv_text(DELTA_BAND_HEADER, reduce(vcat, (band[s.id] for s in complete); init = Vector{Any}[])))
    write_output(run, "cp9.csv", csv_text(CP9_HEADER, [cp9_row(s) for s in complete]))
    by_id = Dict(s.id => s for s in summaries)
    # A pair or set is evaluated only when every run of it is listed and complete.
    available = (ids::AbstractVector) -> !isempty(ids) && all(id -> haskey(by_id, id) && by_id[id].complete, ids)
    absent_runs = (table::AbstractString, ids::AbstractVector) ->
    isempty(ids) ? "no [$table] runs configured" : "[$table] runs $(join(ids, ", ")) not all listed and complete"
    cp7 = available(settings.machines) ? cp7_rows(by_id[settings.machines[1]], by_id[settings.machines[2]]) : Vector{Any}[]
    write_output(run, "cp7.csv", csv_text(CP7_HEADER, cp7))

    rows = Vector{Any}[]
    criterion = TRAINING_REPORT.criterion
    incomplete = filter(s -> !s.complete, summaries)
    cp1 = Vector{Any}[]
    push!(cp1, criterion("CP1 (outputs)", true, isempty(incomplete), length(incomplete), 0, join(("$(s.id): $(join(s.problems, "; "))" for s in incomplete), "; "), ""))
    cluster = filter(s -> s.machine == "cluster", summaries)
    exits = settings.sacct_export === nothing ? String[] : exit_code_problems(settings.sacct_export, cluster)
    push!(cp1, criterion("CP1 (exit codes)", settings.sacct_export !== nothing, isempty(exits), length(exits), 0, join(exits, "; "), "no sacct export in [inputs]"))
    check = settings.array_check === nothing ? nothing : TOML.parsefile(joinpath(settings.array_check, "batch.toml"))
    check_problems = check === nothing ? String[] : String.(check["problems"])
    push!(cp1, criterion("CP1 (array_check)", check !== nothing, check !== nothing && !check["failed"] && isempty(check_problems), length(check_problems), 0, join(check_problems, "; "), "no array_check run directory in [inputs]"))
    backup = settings.backup_log === nothing ? String[] : backup_problems(settings.backup_log, summaries)
    push!(cp1, criterion("CP1 (backup)", settings.backup_log !== nothing, isempty(backup), length(backup), 0, join(backup, "; "), "no backup log in [inputs]"))
    append!(rows, cp1)
    failed_parts = [r[1] for r in cp1 if r[2] == "fail"]
    not_evaluated = [r[1] for r in cp1 if r[2] == "not evaluated"]
    if !isempty(failed_parts)
        push!(rows, Any["CP1", "fail", length(failed_parts), 0, join(failed_parts, "; ")])
    else
        push!(rows, criterion("CP1", isempty(not_evaluated), true, 0, 0, "", "not evaluated: $(join(not_evaluated, "; "))"))
    end

    balanced = filter(s -> !isempty(s.cycles), complete)
    push!(
        rows, criterion(
            "CP2", !isempty(balanced), all(s -> s.within, balanced), largest([s.max_ratio for s in balanced]), missing,
            join(("$(s.id)" for s in balanced if !s.within), "; "), "no complete run with cycles after the warm-up",
        ),
    )
    deciding = filter(s -> !isempty(s.decisions), complete)
    violations = sum((s.noncausal + s.t_solve_refusals for s in deciding); init = 0)
    push!(
        rows, criterion(
            "CP3", !isempty(deciding), violations == 0, violations, 0,
            join(("$(s.id): $(s.noncausal) non-causal, $(s.t_solve_refusals) refused for t_solve" for s in deciding if s.noncausal + s.t_solve_refusals > 0), "; "),
            "no decision after the warm-up in a complete run",
        ),
    )
    differences = available(settings.determinism) ? determinism_differences(by_id[settings.determinism[1]].path, by_id[settings.determinism[2]].path) : String[]
    push!(rows, criterion("CP4", available(settings.determinism), isempty(differences), length(differences), 0, join(differences, "; "), absent_runs("determinism", settings.determinism)))
    memory = filter(s -> s.machine == "cluster", complete)
    ratio = settings.job_memory === missing ? missing : largest([s.provenance["maxrss_bytes"] / settings.job_memory for s in memory])
    push!(
        rows, criterion(
            "CP5", ratio !== missing, ratio !== missing && ratio <= limits.memory_fraction, ratio, limits.memory_fraction, "",
            settings.job_memory === missing ? "no array_manifest in [inputs]" : "no complete cluster run",
        ),
    )
    groups = Tuple{String, String}[]
    walls = Dict{Tuple{String, String}, Vector{Float64}}()
    for s in complete
        (s.machine == limits.cost_machine && s.info.rung in limits.cost_rungs && !isempty(s.walls)) || continue
        key = (s.info.estimator, s.info.rung)
        haskey(walls, key) || (push!(groups, key); walls[key] = Float64[])
        append!(walls[key], s.walls)
    end
    projected = [TRAINING_REPORT.mean(walls[key]) * limits.cost_cycles for key in groups]
    qos_limit = limits.qos_fraction * limits.qos_walltime
    push!(
        rows, criterion(
            "CP6", !isempty(groups), all(<=(qos_limit), projected), largest(projected), qos_limit,
            join(("$(e)/$(r): $(p) s over $(length(walls[(e, r)])) cycles" for ((e, r), p) in zip(groups, projected)), "; "),
            "no complete run of $(join(limits.cost_rungs, ", ")) on the $(limits.cost_machine) with cycles after the warm-up",
        ),
    )
    first_differing = isempty(cp7) ? missing : something(findfirst(r -> !r[4], cp7), 0)
    push!(
        rows, reported(
            "CP7", available(settings.machines), first_differing === missing || first_differing == 0 ? "none" : cp7[first_differing][3],
            "cp7.csv", absent_runs("machines", settings.machines),
        ),
    )
    most = largest([parse(Int, d["candidates"]) for s in complete for d in s.decisions])
    push!(
        rows, criterion(
            "CP8 (real time)", settings.timed_budget !== missing && most !== missing,
            most !== missing && settings.timed_budget !== missing && most <= settings.timed_budget, most, settings.timed_budget, "",
            settings.timed_budget === missing ? "no timed_budget_run (W21b) in [inputs]" : "no decision after the warm-up in a complete run",
        ),
    )
    push!(rows, reported("CP8", !isempty(complete), missing, "cp8.csv, delta_band.csv", "no complete run"))
    sizing = available(settings.sizing) && length(settings.sizing) >= 2 && all(id -> !isempty(by_id[id].cycles), settings.sizing)
    for (name, column) in (("CP9 (SD Pu)", 4), ("CP9 (SD Re)", 5), ("CP9 (SD Re_omega)", 6))
        value = sizing ? sample_sd([cp9_row(by_id[id])[column] for id in settings.sizing]) : missing
        push!(rows, reported(name, sizing, value, "cp9.csv; runs $(join(settings.sizing, ", "))", absent_runs("sizing", settings.sizing) * " (two or more, with cycles after the warm-up)"))
    end
    if settings.gate !== nothing
        gate = gate_result(settings.gate, by_id)
        write_output(run, "gate.csv", csv_text(GATE_HEADER, gate.rows))
        push!(rows, Any["Gate", gate.status, gate.value, 0, gate.detail])
    end
    write_output(run, "criteria.csv", csv_text(CRITERIA_HEADER, rows))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/closed_loop_report.jl <config.toml>")
    main(only(ARGS))
end
