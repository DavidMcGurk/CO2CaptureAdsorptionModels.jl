# W21c's decision-timing report (docs/plans/mpc-closed-loop-harness.md, Sec. 2.1 "W21c";
# W39, Sec. 3 "W21c interfaces"): reads a launcher batch of closed-loop runs of
# experiments/closed_loop.jl through its batch.toml, checks that the decisions do not depend
# on the worker count (CL12), computes each timed decision's time D_k with its GP term and,
# with the batch's UKF members and the config's [ukf], its UKF term (n_U by the filter's
# `update_schedule`, t_U from the UKF members; Sec. 6, row 11a), applies the criterion, T1, T2, the load flags and the choice rule at the target and, when
# nothing qualifies there, at the fallback target from the same batch (D^(10)_k), fits the
# cost model of question 13 and checks it with `check_delay_model`, and writes t_solve.toml.
# In confirmation mode it reads a batch at the fallback target and the main report named in
# its config, and confirms or refuses the fallback from measured times. Reads only results;
# simulates nothing.
#
#     julia --project experiments/decision_timing_report.jl experiments/configs/decision_timing_report.toml
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: config_seed, package_root
using LinearAlgebra: LinearAlgebra
using TOML: TOML

# Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "report_inputs.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "execution.jl"))

"""
    TOP_ENTRIES, REQUIRED_ENTRIES, CRITERION_ENTRIES, FIT_ENTRIES, GP_ENTRIES -> Tuple

The entries of a report config (Sec. 3, W39): `seed`, `mode` ("main" or "confirmation"),
`batch` (the batch run ID in the results root), `main_report` (the main report's run ID,
confirmation mode only), `january_search` (a search name of the batch's run list), the
optional `workers` (main mode only: the choice is restricted to that worker count of the
January search; user, 2026-12-30), the optional `pool_batches` (main mode only: batch run
IDs whose member of the chosen search and worker count joins the drawn delay's fit and
residual pool; amendment 2 of 2026-12-30), `[criterion]` (`target_s`, `margin_s`, `fallback_target_s`, `fallback_margin_s` in s, and
`load_excess`, the 1-minute load above the worker count that flags a cycle), `[fit]`
(`form`, "rounds" or "candidates" of question 13; `fitted_cycles` and `held_out_cycles`,
numbered over the timed cycles), the optional `[gp] timing_run` (a gp_timing run ID), the
optional `[ukf] update_every` (k, the samples per update at which n_U is counted: January's
k; Sec. 3, Row 11a) and `[execution]`.
"""
const TOP_ENTRIES = (
    "seed", "mode", "batch", "main_report", "january_search", "workers", "pool_batches", "criterion", "fit", "gp", "ukf", "execution",
)
const REQUIRED_ENTRIES = ("seed", "mode", "batch", "january_search", "criterion", "fit", "execution")
const CRITERION_ENTRIES = ("target_s", "margin_s", "fallback_target_s", "fallback_margin_s", "load_excess")
const FIT_ENTRIES = ("form", "fitted_cycles", "held_out_cycles")
const GP_ENTRIES = ("timing_run",)
const UKF_ENTRIES = ("update_every",)

"""
    MODES, FORMS, GP_OUTPUTS, CLOSED_LOOP_SCRIPT -> Tuple or String

The report's modes, the cost model's forms (question 13 (a) and (b)), the outputs a
candidate's GP prediction needs (t_GP sums their times), and the script of the batch's
closed-loop members.
"""
const MODES = ("main", "confirmation")
const FORMS = ("rounds", "candidates")
const GP_OUTPUTS = ("Pu", "Re", "beta")
const CLOSED_LOOP_SCRIPT = "experiments/closed_loop.jl"

"""
    T_SOLVE_LAUNCH_FILE -> String

The tracked snapshot whose `[timing] t_solve_launch_s` (s) is t_solve_launch, the t_solve
of the training launch's recording (Sec. 2.1, Result and t_solve).
"""
const T_SOLVE_LAUNCH_FILE = "tools/closed_loop_t_solve.toml"

"""
    CL12_FILES, CL12_FREE -> Tuple

The outputs that CL12 compares byte for byte across the worker counts of one search (and,
with `filter_updates.csv`, `UKF_CL12_FILES`, across the UKF members: the updates made are
part of what the filter decides; Sec. 3, Row 11a, gap fix G6), and the config entries
(table, entry) in which its members may differ (Sec. 2.1, Decision independence).
"""
const CL12_FILES = ("decisions.csv", "candidates.csv", "cycles.csv", "estimates.csv")
const UKF_CL12_FILES = (CL12_FILES..., "filter_updates.csv")
const CL12_FREE = (("controller", "workers"), ("execution", "julia_threads"))

"""
    MEMBER_FILES, UKF_MEMBER_FILES -> Tuple

The outputs of a closed-loop member that the report reads, and of a UKF member (run-list
kind "ukf"), which adds the filter's `filter_updates.csv`.
"""
const MEMBER_FILES = (
    "decisions.csv", "candidates.csv", "cycles.csv", "decision_timing.csv", "cycle_end_timing.csv", "block_timing.csv", "timing.csv",
)
const UKF_MEMBER_FILES = (MEMBER_FILES..., "filter_updates.csv")

"""
    CONFIGURATION_COLUMNS, DECISION_COLUMNS, THROUGHPUT_COLUMNS, BOUND_COLUMNS, UKF_TIMING_COLUMNS -> Vector{String}

The columns of configurations.csv, decision_times.csv, throughput.csv, bounds.csv and
ukf_timing.csv; times in s. throughput.csv's `spacing_s` (the decision spacing the row is
computed at: the members' t_solve, or the fallback target for a recomputed row) and
`bound_s` (the call's span for T1, t_press + start for T2) follow the columns of Sec. 3.
Row 11a (Sec. 3, Row 11a, gap fix G1) adds `max_D_arrive_s` and `n_U_ads`, `ukf_ads_s`,
`D_arrive_s` after them, and ukf_timing.csv (t_U per UKF member).
"""
const CONFIGURATION_COLUMNS = [
    "name", "search", "block_size", "workers", "max_D_s", "median_D_s", "p90_D_s", "cl12", "qualifies", "max_D10_s",
    "qualifies_fallback", "load_flag", "max_D_arrive_s",
]
const DECISION_COLUMNS = [
    "member", "cycle", "point", "first", "R", "input_s", "estimate_s", "search_s", "gp_s", "ukf_s", "D_s", "span_s", "span10_s",
    "n_U", "n_U10", "D10_s", "n_U_ads", "ukf_ads_s", "D_arrive_s",
]
const THROUGHPUT_COLUMNS = ["member", "cycle", "call", "point", "span_s", "cost_s", "T1_or_T2", "holds", "spacing_s", "bound_s"]
const BOUND_COLUMNS = ["search", "block_size", "kind", "workers", "bound_s"]
const UKF_TIMING_COLUMNS = ["member", "workers", "t_U_s", "one_update_calls"]

"""
    nonnegative_real(table::AbstractDict, name::AbstractString; table_name::AbstractString) -> Float64

The entry `name` of `table`, a finite number at least 0; an `ArgumentError` naming the
table and entry otherwise.
"""
function nonnegative_real(table::AbstractDict, name::AbstractString; table_name::AbstractString)
    value = get(table, name, nothing)
    (value isa Real && !(value isa Bool) && isfinite(value) && value >= 0) ||
        throw(ArgumentError("[$table_name] $name must be a finite number at least 0, got $(repr(value))"))
    return Float64(value)
end

"""
    cycle_list(table::AbstractDict, name::AbstractString; nonempty::Bool) -> Vector{Int}

The entry `name` of `[fit]`: a list of distinct positive timed-cycle numbers (empty
allowed unless `nonempty`).
"""
function cycle_list(table::AbstractDict, name::AbstractString; nonempty::Bool)
    value = get(table, name, nothing)
    ok = value isa AbstractVector && all(c -> c isa Integer && !(c isa Bool) && c >= 1, value) && allunique(value)
    (ok && (!nonempty || !isempty(value))) ||
        throw(ArgumentError("[fit] $name must be a list of distinct positive timed-cycle numbers$(nonempty ? ", not empty" : ""), got $(repr(value))"))
    return Int[Int(c) for c in value]
end

"""
    run_id(value::Any, name::AbstractString) -> String

`value` as a run directory name (a run ID), not a path; an `ArgumentError` naming the
entry `name` otherwise.
"""
function run_id(value::Any, name::AbstractString)
    (value isa AbstractString && !isempty(value) && basename(value) == value && !(value in (".", ".."))) ||
        throw(ArgumentError("$name must be a run ID (a run directory name), got $(repr(value))"))
    return String(value)
end

"""
    report_settings(config::AbstractDict) -> NamedTuple

The settings of a report config (Sec. 3, W39; entries `TOP_ENTRIES`): `seed`, `mode`
(Symbol), `batch`, `main_report` (`nothing` in main mode), `january_search`, `target`,
`workers` (`nothing` without the entry), `pool_batches` (a vector, empty without the entry), `margin`, `fallback_target`, `fallback_margin` (s), `load_excess`, `form` (Symbol),
`fitted`, `held_out` (timed-cycle numbers), `gp_run` (a gp_timing run ID or `nothing`),
`ukf_every` (`[ukf] update_every`, k, or `nothing` without `[ukf]`) and `execution`.
`ArgumentError` naming the entry and value, before any run directory, for an unknown or
missing entry, a `main_report` in main mode or none in confirmation mode, a `workers`
that is not a positive integer or is given in confirmation mode, a `pool_batches` that is
not a list of distinct run IDs other than `batch` or is given in confirmation mode, a margin not
below its target, a fallback target not above the target, overlapping fitted and held-out
cycles, and an `update_every` that is not a positive integer.
"""
function report_settings(config::AbstractDict)
    check_known_entries(config, TOP_ENTRIES; table_name = "config")
    lacking = [entry for entry in REQUIRED_ENTRIES if !haskey(config, entry)]
    isempty(lacking) || throw(ArgumentError("the report config lacks the entries $(join(lacking, ", "))"))
    seed = config_seed(config)
    mode = get(config, "mode", nothing)
    mode in MODES || throw(ArgumentError("mode must be one of $(join(MODES, ", ")), got $(repr(mode))"))
    batch = run_id(config["batch"], "batch")
    main_report = if mode == "confirmation"
        haskey(config, "main_report") || throw(ArgumentError("mode = \"confirmation\" needs main_report, the main report's run ID"))
        run_id(config["main_report"], "main_report")
    else
        haskey(config, "main_report") && throw(ArgumentError("main_report is given, but mode is \"main\""))
        nothing
    end
    january_search = config["january_search"]
    (january_search isa AbstractString && !isempty(january_search)) ||
        throw(ArgumentError("january_search must be a search name, got $(repr(january_search))"))
    workers = nothing
    if haskey(config, "workers")
        mode == "main" ||
            throw(ArgumentError("workers is given, but mode is $(repr(mode)); a confirmation confirms the main report's chosen workers"))
        workers = positive_integer(config, "workers"; table_name = "config")
    end
    pool_batches = String[]
    if haskey(config, "pool_batches")
        mode == "main" || throw(ArgumentError("pool_batches is given, but mode is $(repr(mode))"))
        given = config["pool_batches"]
        given isa AbstractVector || throw(ArgumentError("pool_batches must be a list of batch run IDs, got $(repr(given))"))
        pool_batches = [run_id(id, "pool_batches") for id in given]
        allunique(pool_batches) || throw(ArgumentError("pool_batches repeats a batch: $(join(pool_batches, ", "))"))
        batch in pool_batches && throw(ArgumentError("pool_batches names the report's own batch $batch"))
    end
    criterion = exact_table(config, "criterion", CRITERION_ENTRIES)
    target = positive_real(criterion, "target_s", "s"; table_name = "criterion")
    margin = nonnegative_real(criterion, "margin_s"; table_name = "criterion")
    fallback_target = positive_real(criterion, "fallback_target_s", "s"; table_name = "criterion")
    fallback_margin = nonnegative_real(criterion, "fallback_margin_s"; table_name = "criterion")
    load_excess = nonnegative_real(criterion, "load_excess"; table_name = "criterion")
    margin < target || throw(ArgumentError("[criterion] margin_s = $margin s is not below target_s = $target s"))
    fallback_margin < fallback_target ||
        throw(ArgumentError("[criterion] fallback_margin_s = $fallback_margin s is not below fallback_target_s = $fallback_target s"))
    fallback_target > target ||
        throw(ArgumentError("[criterion] fallback_target_s = $fallback_target s is not above target_s = $target s"))
    fit = exact_table(config, "fit", FIT_ENTRIES)
    form = get(fit, "form", nothing)
    form in FORMS || throw(ArgumentError("[fit] form must be one of $(join(FORMS, ", ")), got $(repr(form))"))
    fitted = cycle_list(fit, "fitted_cycles"; nonempty = true)
    held_out = cycle_list(fit, "held_out_cycles"; nonempty = false)
    isempty(intersect(fitted, held_out)) ||
        throw(ArgumentError("[fit] fitted_cycles and held_out_cycles share the cycles $(join(intersect(fitted, held_out), ", "))"))
    gp_run = nothing
    if haskey(config, "gp")
        gp = exact_table(config, "gp", GP_ENTRIES)
        gp_run = run_id(gp["timing_run"], "[gp] timing_run")
    end
    ukf_every = nothing
    if haskey(config, "ukf")
        ukf = exact_table(config, "ukf", UKF_ENTRIES)
        ukf_every = positive_integer(ukf, "update_every"; table_name = "ukf")
    end
    execution = execution_settings(config)
    return (;
        seed, mode = Symbol(mode), batch, main_report, january_search = String(january_search), workers, pool_batches, target, margin,
        fallback_target,
        fallback_margin, load_excess, form = Symbol(form), fitted, held_out, gp_run, ukf_every, execution,
    )
end

"""
    exact_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}) -> AbstractDict

The table `[name]` of `config` holding exactly `entries`; an `ArgumentError` naming the
unknown or missing entries otherwise.
"""
function exact_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}})
    table = config_table(config, name)
    check_known_entries(table, entries; table_name = name)
    lacking = [entry for entry in entries if !haskey(table, entry)]
    isempty(lacking) || throw(ArgumentError("[$name] lacks the entries $(join(lacking, ", "))"))
    return table
end

"""
    run_list_entry(repository::AbstractString, config::AbstractString, label::AbstractString) -> Dict{String, Any}

The `[[members]]` entry of the run list (`run_list.toml` beside the member config
`config`, a repository path, as tools/closed_loop_configs.jl writes it for W21c's sets)
whose `config` is `config`: its `name`, `kind` and, for a closed-loop member, `search`.
`ArgumentError` naming the batch member `label` if there is none.
"""
function run_list_entry(repository::AbstractString, config::AbstractString, label::AbstractString)
    path = joinpath(repository, dirname(config), "run_list.toml")
    isfile(path) || throw(ArgumentError("member $label: no run list $path beside its config $config"))
    for entry in get(TOML.parsefile(path), "members", Any[])
        entry isa AbstractDict && get(entry, "config", nothing) == config && return Dict{String, Any}(entry)
    end
    throw(ArgumentError("member $label: its config $config is not a member of the run list $path"))
end

"""
    batch_members(root::AbstractString, batch::AbstractString; repository::AbstractString = package_root()) -> Vector{NamedTuple}

The members of the launcher batch `batch` (a run ID) in the results root `root`, read
only through its `batch.toml` (`[[members]] run_directory`; Sec. 3, W39), in file order:
`(; label, stem, kind, search, block_size, workers, t_solve, finished, directory, config,
tables)`. `stem`, `kind` and `search` come from the run list beside the member's config in
`repository`; `block_size`, `workers` and `t_solve` (s) from the run's own config.toml.
A member without exit code 0 and an `end_time` in its provenance is "not run"
(`finished = false`, no tables), and so is one without a `run_directory` (the launcher's
`member_directory!` writes it only when exactly one run directory exists; `directory =
nothing`). A finished run's provenance must name the member's label
and the batch (`check_member_run`). `tables` maps each of `MEMBER_FILES` of a closed-loop
member (`UKF_MEMBER_FILES` of a UKF member, run-list kind "ukf", read as a closed-loop
member) to its rows. `ArgumentError`, naming the batch, for a label that appears twice and
for a `problems` entry of batch.toml (the launcher's `member_outcome!` and
`batch_problems`: a timeout, an exit code, a dirty tree, another commit) that is not a
not-run member's (`member <label>: ...`).
"""
function batch_members(root::AbstractString, batch::AbstractString; repository::AbstractString = package_root())
    path = joinpath(root, batch, "batch.toml")
    isfile(path) || throw(ArgumentError("batch $batch: no batch.toml at $path"))
    record = TOML.parsefile(path)
    entries = get(record, "members", nothing)
    (entries isa AbstractVector && !isempty(entries)) || throw(ArgumentError("batch $batch: no [[members]] tables"))
    view = (; id = String(batch), record)
    labels = [String(entry["label"]) for entry in entries]
    for label in unique(labels)
        count(==(label), labels) > 1 && throw(ArgumentError("batch $batch: the label $label appears more than once"))
    end
    members = NamedTuple[]
    for entry in entries
        label = String(entry["label"])
        listed = run_list_entry(repository, String(entry["config"]), label)
        recorded = get(entry, "run_directory", nothing)
        directory = recorded === nothing ? nothing : joinpath(root, basename(String(recorded)))
        provenance_path = directory === nothing ? nothing : joinpath(directory, "provenance.toml")
        finished = directory !== nothing && get(entry, "exitcode", nothing) == 0 && isfile(provenance_path) &&
            haskey(TOML.parsefile(provenance_path), "end_time")
        finished && check_member_run(view, entry, directory)
        kind = String(listed["kind"])
        config = finished ? TOML.parsefile(joinpath(directory, "config.toml")) : Dict{String, Any}()
        closed = kind in ("closed_loop", "ukf")
        files = kind == "ukf" ? UKF_MEMBER_FILES : MEMBER_FILES
        tables = (finished && closed) ? Dict(file => read_table(joinpath(directory, file); complete = true) for file in files) : nothing
        push!(
            members, (;
                label, stem = String(listed["name"]), kind, search = closed ? String(listed["search"]) : "",
                block_size = (finished && closed) ? Int(config["controller"]["search"]["block_size"]) : 0,
                workers = (finished && closed) ? Int(config["controller"]["workers"]) : 0,
                t_solve = (finished && closed) ? Float64(config["timing"]["t_solve"]) : NaN, finished, directory, config, tables,
            ),
        )
    end
    allowed = ["member $(m.label): " for m in members if !m.finished]
    for problem in get(record, "problems", String[])
        any(prefix -> startswith(problem, prefix), allowed) ||
            throw(ArgumentError("batch $batch: its batch.toml records the problem \"$problem\", which is not a not-run member's"))
    end
    return members
end

"""
    without_free_entries(config::AbstractDict) -> Dict{String, Any}

A deep copy of a member config without the entries `CL12_FREE`.
"""
function without_free_entries(config::AbstractDict)
    stripped = deepcopy(Dict{String, Any}(config))
    for (table, entry) in CL12_FREE
        haskey(stripped, table) && delete!(stripped[table], entry)
    end
    return stripped
end

"""
    cl12_check(members::AbstractVector{<:NamedTuple}) -> NamedTuple

CL12 across processes (Sec. 2.1, Decision independence) on the finished closed-loop and UKF
`members` (`batch_members`): per search, and for the UKF members as their own group, every
member's config equals the reference's (the 1-worker run) but for `CL12_FREE`, and its
`CL12_FILES` (`UKF_CL12_FILES` for the UKF members) equal the reference's byte for byte. A
search without a finished 1-worker member has no reference, so CL12 does not hold for it.
The UKF members without a finished 1-worker member are not compared: that worker count has
no t_U, so the result is "UKF not counted" and, the member not having run, "incomplete
batch" (Sec. 3, Row 11a, UKF counted), and the UKF term they would time is left out.
`(; holds, differences, members)`: whether every comparison holds, one line per
difference, and the stems of the members that differ (or, without a reference, of all
the search's members).
"""
function cl12_check(members::AbstractVector{<:NamedTuple})
    differences, differing = String[], String[]
    for (kind, search) in unique((m.kind, m.search) for m in members)
        group = sort([m for m in members if (m.kind, m.search) == (kind, search)]; by = m -> m.workers)
        reference = first(group)
        if reference.workers != 1
            kind == "ukf" && continue
            push!(differences, "$search: no finished 1-worker member, the CL12 reference")
            append!(differing, [m.stem for m in group])
            continue
        end
        for member in group[2:end]
            before = length(differences)
            without_free_entries(member.config) == without_free_entries(reference.config) || push!(
                differences, "$(member.stem): its config differs from $(reference.stem)'s in more than [controller] workers and [execution] julia_threads",
            )
            for file in (kind == "ukf" ? UKF_CL12_FILES : CL12_FILES)
                read(joinpath(member.directory, file)) == read(joinpath(reference.directory, file)) ||
                    push!(differences, "$(member.stem): $file differs from $(reference.stem)'s")
            end
            length(differences) > before && push!(differing, member.stem)
        end
    end
    return (; holds = isempty(differences), differences, members = differing)
end

"""
    number(row::AbstractDict, name::AbstractString) -> Float64

The column `name` of a CSV row as a number.
"""
number(row::AbstractDict, name::AbstractString) = parse(Float64, row[name])

"""
    integer(row::AbstractDict, name::AbstractString) -> Int

The column `name` of a CSV row as an integer.
"""
integer(row::AbstractDict, name::AbstractString) = parse(Int, row[name])

"""
    timed_cycles(member::NamedTuple) -> Vector{Int}

The run cycles of `member` that are not warm-up cycles (`cycles.csv`), in order; the
timed cycle j is the j-th of them.
"""
timed_cycles(member::NamedTuple) = sort([integer(row, "cycle") for row in member.tables["cycles.csv"] if row["warmup"] == "false"])

"""
    decision_blocks(member::NamedTuple) -> Dict{Tuple{Int, Int}, Vector{Int}}

The candidates of each block of every decision (cycle, point) of `member`, from
`candidates.csv` (failed ones included), in block order.
"""
function decision_blocks(member::NamedTuple)
    blocks = Dict{Tuple{Int, Int}, Vector{Pair{Int, Int}}}()
    for row in member.tables["candidates.csv"]
        key, b = (integer(row, "cycle"), integer(row, "point")), integer(row, "block")
        list = get!(blocks, key, Pair{Int, Int}[])
        k = findfirst(entry -> first(entry) == b, list)
        k === nothing ? push!(list, b => 1) : (list[k] = b => last(list[k]) + 1)
    end
    return Dict(key => last.(sort(list; by = first)) for (key, list) in blocks)
end

"""
    decision_times(member::NamedTuple, terms::NamedTuple) -> Vector{NamedTuple}

The timed decisions of the closed-loop `member` (Sec. 2.1, Decision time), in cycle and
point order: every decision of `decision_timing.csv` whose `decisions.csv` row is not a
warm-up row. Each is `(; cycle, timed, point, tau, first, blocks, R, n, input, estimate,
search, gp, n_U, n_U_ads, ukf, ukf_ads, D, D_arrive, span)`: `timed` its timed-cycle number,
`first` whether it is its cycle's first decision, `blocks` its candidates per block, R =
`delay_rounds(blocks, workers)`, n the candidates, the measured input, estimate and search
times and span (s), gp = R `terms.t_GP` (s) and D = input + estimate + search + gp + ukf
(s). With the UKF counted (`terms.t_U`, s, and `terms.counts`, `update_counts` of the
member), n_U is the call's updates, n_U_ads those whose sample lies in adsorption, ukf =
n_U t_U and ukf_ads = n_U_ads t_U (s), and D_arrive = D - ukf + t_U (s), the decision time
with only the update at tau on its path (Sec. 2.1, If 5 s is not met; Sec. 3, Row 11a, gap
fix G1). Without it ("UKF not counted") those are `nothing` and D has no UKF term.
"""
function decision_times(member::NamedTuple, terms::NamedTuple)
    warmup = Dict((integer(r, "cycle"), integer(r, "point")) => r["warmup"] == "true" for r in member.tables["decisions.csv"])
    taus = Dict((integer(r, "cycle"), integer(r, "point")) => number(r, "tau_s") for r in member.tables["decisions.csv"])
    blocks = decision_blocks(member)
    timed = timed_cycles(member)
    rows = member.tables["decision_timing.csv"]
    firsts = Dict{Int, Int}()
    for row in rows
        c, p = integer(row, "cycle"), integer(row, "point")
        firsts[c] = min(get(firsts, c, p), p)
    end
    times = NamedTuple[]
    for row in rows
        key = (integer(row, "cycle"), integer(row, "point"))
        haskey(warmup, key) || throw(ArgumentError("$(member.stem): decision $key of decision_timing.csv has no row in decisions.csv"))
        warmup[key] && continue
        b = get(blocks, key, Int[])
        R = delay_rounds(b, member.workers)
        input, estimate, search = number(row, "input_s"), number(row, "estimate_s"), number(row, "search_s")
        gp = R * terms.t_GP
        D = input + estimate + search + gp
        n_U, n_U_ads, ukf, ukf_ads, D_arrive = nothing, nothing, nothing, nothing, nothing
        if terms.t_U !== nothing
            n_U, n_U_ads = terms.counts.decisions[key].n, terms.counts.decisions[key].n_ads
            ukf, ukf_ads, D_arrive = n_U * terms.t_U, n_U_ads * terms.t_U, D + terms.t_U
            D += ukf
        end
        push!(
            times, (;
                cycle = key[1], timed = findfirst(==(key[1]), timed), point = key[2], tau = taus[key], first = key[2] == firsts[key[1]],
                blocks = b, R, n = sum(b; init = 0), input, estimate, search, gp, n_U, n_U_ads, ukf, ukf_ads, D, D_arrive,
                span = number(row, "span_s"),
            ),
        )
    end
    return sort(times; by = t -> (t.cycle, t.point))
end

"""
    cycle_steps(member::NamedTuple) -> Dict{Int, NamedTuple}

Per run cycle of `member`, its realised step durations (s) from `cycles.csv`: `(; t_press,
t_ads, t_bd, t_evac)`.
"""
function cycle_steps(member::NamedTuple)
    return Dict(
        integer(r, "cycle") => (;
            t_press = number(r, "duration_press_s"), t_ads = number(r, "duration_ads_s"), t_bd = number(r, "duration_bd_s"),
            t_evac = number(r, "duration_evac_s"),
        ) for r in member.tables["cycles.csv"]
    )
end

"""
    fallback_times(member::NamedTuple, terms::NamedTuple, target::Real) -> Vector{NamedTuple}

`decision_times` of `member` with the decision time at a spacing of `target` (s, the
fallback target) recomputed from the measured times (Sec. 2.1, Fallback target 10 s):
each row gains `span10`, the span at that spacing (unchanged for a cycle's first decision,
`target` for a later one), `n_U10` and D10 = (input + estimate) span10 / span + search + gp
+ n_U10 t_U (s): input and estimate proportional to the span, search and gp as measured.
With the UKF counted, n_U10 comes from `terms.counts10` (`update_counts` at the spacing
`target`): a cycle's first decision takes its own call's count, a later one the largest
over its cycle's later calls (`spaced_counts`); without it n_U10 is `nothing` and D10 has no
UKF term.
"""
function fallback_times(member::NamedTuple, terms::NamedTuple, target::Real)
    spaced = terms.t_U === nothing ? nothing : spaced_counts(terms.counts10, member.stem)
    return map(decision_times(member, terms)) do t
        span10 = t.first ? t.span : Float64(target)
        D10 = (t.input + t.estimate) * span10 / t.span + t.search + t.gp
        n_U10 = nothing
        if spaced !== nothing
            n_U10 = t.first ? spaced.first[t.cycle] : spaced.later(t.cycle)
            D10 += n_U10 * terms.t_U
        end
        merge(t, (; span10, n_U10, D10))
    end
end

"""
    spaced_counts(counts::NamedTuple, stem::AbstractString) -> NamedTuple

The update counts of the decisions at a spacing other than the run's, from `counts`
(`update_counts` with `spacing`, its decisions keyed by (cycle, j) with j the j-th point of
the spaced sequence): `(; first, later)`, `first[cycle]` the count of the cycle's first
call and `later(cycle)` the largest count over its later calls (Sec. 2.1, Fallback target
10 s). `later` of a cycle without a later call at that spacing is an `ArgumentError`
naming the member `stem` and the cycle: Sec. 2.1 defines the count over the cycle's own
later calls only.
"""
function spaced_counts(counts::NamedTuple, stem::AbstractString)
    first_counts = Dict(c => n.n for ((c, j), n) in counts.decisions if j == 1)
    later_counts = Dict{Int, Int}()
    for ((c, j), n) in counts.decisions
        j > 1 && (later_counts[c] = max(get(later_counts, c, 0), n.n))
    end
    later = function (cycle::Integer)
        haskey(later_counts, cycle) ||
            throw(ArgumentError("$stem: cycle $cycle has no later decision call at the fallback spacing to count n_U10 from"))
        return later_counts[cycle]
    end
    return (; first = first_counts, later)
end

"""
    update_counts(member::NamedTuple, k::Integer, sampling_interval::Real; start::Real, spacing::Union{Nothing, Real} = nothing) -> NamedTuple

The updates the UKF would make in each call of the run `member` (Sec. 2.1, Decision time;
filter plan UF19): `update_schedule` at k samples per update over the samples of each call
(`sample_times`: the multiples of `sampling_interval`, s, in each step's span), in the
run's call order from its first call with count 0, the count carried across calls and
cycles. Per run cycle, with the realised step durations of `cycles.csv` (s): the decision
calls at the `decisions.csv` tau (s), or with `spacing` (s) at start, start + spacing, ...
up to the cycle's last decision point (`start`, s, the first decision point); the first
spanning press (0, t_press] and ads (0, tau_1], each later one ads (tau_{p-1}, tau_p]; then
the cycle-end call, ads (tau_last, t_ads] + bd (0, t_bd] + evac (0, t_evac] (a cycle
without a decision call: press + ads + bd + evac). Returns `(; decisions, cycle_end)`:
`decisions[(cycle, point)]` (point the j-th of the spaced sequence with `spacing`) is `(; n,
n_ads)`, the call's updates and those whose sample lies in adsorption; `cycle_end[cycle]`
the cycle-end call's updates.
"""
function update_counts(member::NamedTuple, k::Integer, sampling_interval::Real; start::Real, spacing::Union{Nothing, Real} = nothing)
    steps = cycle_steps(member)
    points = Dict{Int, Vector{Tuple{Int, Float64}}}()
    for r in member.tables["decisions.csv"]
        push!(get!(points, integer(r, "cycle"), Tuple{Int, Float64}[]), (integer(r, "point"), number(r, "tau_s")))
    end
    series = function (step::Symbol, from::Real, to::Real)
        t = Float64.(CO2CaptureAdsorptionModels.sample_times(from, to, sampling_interval))
        return MeasurementSeries(step, t, zeros(0, length(t)), Matrix{Bool}(undef, 0, length(t)))
    end
    decisions = Dict{Tuple{Int, Int}, @NamedTuple{n::Int, n_ads::Int}}()
    cycle_end = Dict{Int, Int}()
    pending = 0
    for c in sort!(collect(keys(steps)))
        s = steps[c]
        cycle_points = sort(get(points, c, Tuple{Int, Float64}[]); by = last)
        if spacing !== nothing && !isempty(cycle_points)
            last_tau = maximum(last, cycle_points)
            cycle_points = [(j + 1, Float64(start + j * spacing)) for j in 0:floor(Int, (last_tau - start) / spacing)]
        end
        previous = nothing
        for (p, tau) in cycle_points
            calls, from = if previous === nothing
                [series(:press, 0.0, s.t_press), series(:ads, 0.0, tau)], CyclePosition(c, :press, 0.0)
            else
                [series(:ads, previous, tau)], CyclePosition(c, :ads, previous)
            end
            updates, pending = CO2CaptureAdsorptionModels.update_schedule(calls, pending, k, from, CyclePosition(c, :ads, tau))
            decisions[(c, p)] = (; n = length(updates), n_ads = count(u -> u.step === :ads, updates))
            previous = tau
        end
        calls, from = if previous === nothing
            [series(:press, 0.0, s.t_press), series(:ads, 0.0, s.t_ads), series(:bd, 0.0, s.t_bd), series(:evac, 0.0, s.t_evac)],
                CyclePosition(c, :press, 0.0)
        else
            [series(:ads, previous, s.t_ads), series(:bd, 0.0, s.t_bd), series(:evac, 0.0, s.t_evac)], CyclePosition(c, :ads, previous)
        end
        updates, pending = CO2CaptureAdsorptionModels.update_schedule(calls, pending, k, from, CyclePosition(c, :evac, s.t_evac))
        cycle_end[c] = length(updates)
    end
    return (; decisions, cycle_end)
end

"""
    ukf_update_time(member::NamedTuple) -> NamedTuple

t_U of the UKF `member` (Sec. 2.1, UKF members; Sec. 3, Row 11a): `(; t_U, calls)`, the
largest `input_s + estimate_s` (s) over its timed calls with exactly one `update` row in
`filter_updates.csv` (the decision calls of `decision_timing.csv` and the cycle-end calls of
`cycle_end_timing.csv`, warm-up cycles excluded), and the number of such calls; `t_U =
nothing` when there is none (gap fix G7).
"""
function ukf_update_time(member::NamedTuple)
    timed = Set(timed_cycles(member))
    updates = Dict{Tuple{Int, String, Int}, Int}()
    for r in member.tables["filter_updates.csv"]
        r["row"] == "update" || continue
        key = (integer(r, "cycle"), String(r["call"]), integer(r, "point"))
        updates[key] = get(updates, key, 0) + 1
    end
    costs = Float64[]
    for r in member.tables["decision_timing.csv"]
        c = integer(r, "cycle")
        (c in timed && get(updates, (c, "decision", integer(r, "point")), 0) == 1) && push!(costs, number(r, "input_s") + number(r, "estimate_s"))
    end
    for r in member.tables["cycle_end_timing.csv"]
        c = integer(r, "cycle")
        (c in timed && get(updates, (c, "cycle_end", 0), 0) == 1) && push!(costs, number(r, "input_s") + number(r, "estimate_s"))
    end
    return (; t_U = isempty(costs) ? nothing : maximum(costs), calls = length(costs))
end

"""
    cycle_end_calls(member::NamedTuple, start::Real; spacing::Union{Nothing, Real} = nothing) -> Vector{NamedTuple}

The cycle-end calls of the timed cycles of `member` (`cycle_end_timing.csv`), each `(;
cycle, span, cost, bound)` for T2 (s): measured, or with `spacing` (s) the call at that
decision spacing (Sec. 2.1, Fallback target 10 s): its span realised t_ads - the last
point of the sequence start, start + spacing, ... up to the run's last decision point +
t_bd + t_evac, and its input + estimate scaled by the ratio of that span to the measured
one. The bound is the cycle's t_press + `start` (s), the plant time to the next cycle's
first decision point.
"""
function cycle_end_calls(member::NamedTuple, start::Real; spacing::Union{Nothing, Real} = nothing)
    timed = Set(timed_cycles(member))
    steps = cycle_steps(member)
    last_tau = Dict{Int, Float64}()
    for r in member.tables["decisions.csv"]
        c = integer(r, "cycle")
        last_tau[c] = max(get(last_tau, c, -Inf), number(r, "tau_s"))
    end
    calls = NamedTuple[]
    for row in member.tables["cycle_end_timing.csv"]
        c = integer(row, "cycle")
        c in timed || continue
        span, cost = number(row, "span_s"), number(row, "input_s") + number(row, "estimate_s")
        if spacing !== nothing
            s = steps[c]
            last10 = start + spacing * floor((last_tau[c] - start) / spacing)
            span10 = s.t_ads - last10 + s.t_bd + s.t_evac
            cost, span = cost * span10 / span, span10
        end
        push!(calls, (; cycle = c, span, cost, bound = steps[c].t_press + start))
    end
    return calls
end

"""
    median_of(x::AbstractVector{<:Real}) -> Float64

The median of `x` (the mean of the two middle values for an even count).
"""
function median_of(x::AbstractVector{<:Real})
    s = sort(x)
    n = length(s)
    return isodd(n) ? Float64(s[(n + 1) ÷ 2]) : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2
end

"""
    p90_of(x::AbstractVector{<:Real}) -> Float64

The 90th percentile of `x` by the nearest rank (the ⌈0.9 n⌉-th smallest value).
"""
p90_of(x::AbstractVector{<:Real}) = Float64(sort(x)[ceil(Int, 0.9 * length(x))])

"""
    gp_times(root::AbstractString, run::Union{Nothing, AbstractString}) -> NamedTuple

t_GP per worker count (s) from the gp_timing run `run` in the results root `root` (Sec.
2.1, Decision time; Sec. 3 "Not as approved", item 4): per output of `GP_OUTPUTS`, the
largest `max_s` of `summary.csv` at `w`, summed over the outputs. `(; t_GP, labels)`:
`t_GP(w)`, and the labels "GP time without contention" (one prediction timed alone on
one thread) and "M1" when every fit timed is of kind M1; without a run, t_GP = 0 and
"GP not counted". `ArgumentError` for a missing run or summary.
"""
function gp_times(root::AbstractString, run::Union{Nothing, AbstractString})
    run === nothing && return (; t_GP = (w::Integer) -> 0.0, labels = ["GP not counted"], counted = false)
    path = joinpath(root, run, "summary.csv")
    isfile(path) || throw(ArgumentError("[gp] timing_run $run: no summary.csv at $path"))
    rows = read_table(path; complete = true)
    t_GP = function (w::Integer)
        total = 0.0
        for output in GP_OUTPUTS
            times = [number(r, "max_s") for r in rows if r["output"] == output && integer(r, "w") == w]
            isempty(times) && throw(ArgumentError("[gp] timing_run $run has no prediction time of $output at w = $w"))
            total += maximum(times)
        end
        return total
    end
    labels = ["GP time without contention"]
    all(r -> r["kind"] == "M1", rows) && push!(labels, "M1")
    return (; t_GP, labels, counted = true)
end

"""
    admissible_spacing(t::Real, config::AbstractDict) -> Bool

Whether fine = coarse = t_solve = `t` (s) passes `check_timing` with the config's
`[timing]` start, window and min_gap on both models' numerics (the plant's `[numerics]`
and `[controller.numerics]`).
"""
function admissible_spacing(t::Real, config::AbstractDict)
    timing = config["timing"]
    for n in (config["numerics"], config["controller"]["numerics"])
        try
            check_timing(
                DecisionTiming(; start = timing["start"], coarse = t, fine = t, window = timing["window"], t_solve = t, min_gap = timing["min_gap"]);
                max_dt = n["max_dt"], first_dt = n["first_dt"], min_dt = n["min_dt"],
            )
        catch caught
            caught isa ArgumentError || rethrow()
            return false
        end
    end
    return true
end

"""
    measured_t_solve(best::Real, config::AbstractDict, t_solve_launch::Real) -> Float64

`t_solve_measured_s` by W21b's rule (Sec. 2.1): the smallest t at or above `best` (s), on
the lattice of the smaller `max_dt` of the two models, that `admissible_spacing` accepts
on the config's numerics, and never below `t_solve_launch` (s).
"""
function measured_t_solve(best::Real, config::AbstractDict, t_solve_launch::Real)
    step = min(config["numerics"]["max_dt"], config["controller"]["numerics"]["max_dt"])
    k = ceil(Int, best / step)
    for _ in 1:100000
        t = k * step
        admissible_spacing(t, config) && return Float64(max(t_solve_launch, t))
        k += 1
    end
    throw(ArgumentError("no admissible t_solve within 100000 steps of $step s above $best s"))
end

"""
    fit_cost_model(points::AbstractVector{<:NamedTuple}; form::Symbol, fitted::AbstractVector{<:Integer}, held_out::AbstractVector{<:Integer}, cover::AbstractVector{<:NamedTuple} = NamedTuple[]) -> NamedTuple

Question 13's cost model on `points` `(; cycle, y, R, n, span)` (y in s, cycle the timed
cycle): least squares of y on (1, R, span) (form `:rounds`) or (1, n, span)
(`:candidates`) over the points of the `fitted` cycles. Returns `(; c_0, c_r, c_c, c_N,
c_0_raise_s, negative, held_out_under_predictions, largest_under_prediction_s)`: c_0 is
raised by the largest amount by which a point of any cycle, or of `cover` (points at
another spacing), lies above the fitted model (0 if none); the under-predictions are
those of the held-out cycles' points against the model before the raise; `negative` is
whether c_r, c_c or c_N is below 0 (no model is then adopted).
"""
function fit_cost_model(
        points::AbstractVector{<:NamedTuple}; form::Symbol, fitted::AbstractVector{<:Integer}, held_out::AbstractVector{<:Integer},
        cover::AbstractVector{<:NamedTuple} = NamedTuple[],
    )
    form in (:rounds, :candidates) || throw(ArgumentError("form must be :rounds or :candidates, got $(repr(form))"))
    row = (p::NamedTuple) -> Float64[1, form === :rounds ? p.R : p.n, p.span]
    used = [p for p in points if p.cycle in fitted]
    isempty(used) && throw(ArgumentError("no timed decision in the fitted cycles $(join(fitted, ", "))"))
    A = permutedims(reduce(hcat, row.(used)))
    coefficients = A \ Float64[p.y for p in used]
    predict = (p::NamedTuple) -> LinearAlgebra.dot(row(p), coefficients)
    residuals = [p.y - predict(p) for p in [points; cover]]
    raise = max(0.0, maximum(residuals; init = 0.0))
    held = [p.y - predict(p) for p in points if p.cycle in held_out]
    c_0, slope, c_N = coefficients
    c_r, c_c = form === :rounds ? (slope, 0.0) : (0.0, slope)
    return (;
        c_0 = c_0 + raise, c_r, c_c, c_N, c_0_raise_s = raise, negative = slope < 0 || c_N < 0,
        held_out_under_predictions = count(>(0), held), largest_under_prediction_s = max(0.0, maximum(held; init = 0.0)),
    )
end

"""
    pool_member(root::AbstractString, batch::AbstractString, chosen::NamedTuple; repository::AbstractString) -> NamedTuple

The finished member of `batch` (a run ID in the results root `root`) of the chosen member's
search and worker count, for the drawn delay's pool (amendment 2 of 2026-12-30, design 5).
`ArgumentError` naming the batch if it has none, more than one, or one whose config differs
from the chosen member's outside `[timing]`.
"""
function pool_member(root::AbstractString, batch::AbstractString, chosen::NamedTuple; repository::AbstractString)
    found = [m for m in batch_members(root, batch; repository) if m.finished && m.search == chosen.search && m.workers == chosen.workers]
    length(found) == 1 || throw(
        ArgumentError(
            "pool_batches: batch $batch has $(length(found)) finished members of the search $(chosen.search) at " *
                "$(chosen.workers) workers, not one",
        ),
    )
    member = only(found)
    without_timing = (c::AbstractDict) -> Dict(k => v for (k, v) in c if k != "timing")
    without_timing(member.config) == without_timing(chosen.config) || throw(
        ArgumentError("pool_batches: the member $(member.stem) of batch $batch differs from the chosen member $(chosen.stem) outside [timing]"),
    )
    return member
end

"""
    fit_drawn_model(groups::AbstractVector{<:AbstractVector}; form::Symbol, fitted::AbstractVector{<:Integer}) -> NamedTuple

The drawn delay's model (amendment 2 of 2026-12-30, design 2) on `groups`, the points `(;
cycle, y, R, n, span)` of each pooled member in order (y in s, cycle the timed cycle):
least squares of y on (1, R, span) (form `:rounds`) or (1, n, span) (`:candidates`) over
the points of the `fitted` cycles of every group, without a raise. Returns `(; c_0, c_r,
c_c, c_N, residuals, negative)`: `residuals` (s) are y less the fitted model for every
point of every group, in group then point order; `negative` is whether c_r, c_c or c_N is
below 0.
"""
function fit_drawn_model(groups::AbstractVector{<:AbstractVector}; form::Symbol, fitted::AbstractVector{<:Integer})
    form in (:rounds, :candidates) || throw(ArgumentError("form must be :rounds or :candidates, got $(repr(form))"))
    row = (p::NamedTuple) -> Float64[1, form === :rounds ? p.R : p.n, p.span]
    points = reduce(vcat, groups; init = NamedTuple[])
    used = [p for p in points if p.cycle in fitted]
    isempty(used) && throw(ArgumentError("no timed decision in the fitted cycles $(join(fitted, ", ")) of the pooled members"))
    A = permutedims(reduce(hcat, row.(used)))
    coefficients = A \ Float64[p.y for p in used]
    c_0, slope, c_N = coefficients
    c_r, c_c = form === :rounds ? (slope, 0.0) : (0.0, slope)
    residuals = [p.y - LinearAlgebra.dot(row(p), coefficients) for p in points]
    return (; c_0, c_r, c_c, c_N, residuals, negative = slope < 0 || c_N < 0)
end

"""
    overrun_upper_95(k::Integer, n::Integer) -> Float64

The one-sided 95 % upper bound (Clopper–Pearson) on an overrun rate after `k` overruns in
`n` decisions: the p at which P(X ≤ k) = 0.05 for X ~ Binomial(n, p), found by bisection
to 1e-12; 1 − 0.05^(1/n) when k = 0 (closed form) and 1 when k = n.
"""
function overrun_upper_95(k::Integer, n::Integer)
    (n >= 1 && 0 <= k <= n) || throw(ArgumentError("overrun_upper_95 needs 0 <= k <= n and n >= 1, got k = $k, n = $n"))
    k == n && return 1.0
    k == 0 && return 1 - 0.05^(1 / n)
    cdf = (p::Real) -> sum(binomial(big(n), j) * big(p)^j * (1 - big(p))^(n - j) for j in 0:k)
    low, high = 0.0, 1.0
    while high - low > 1.0e-12
        mid = (low + high) / 2
        cdf(mid) > 0.05 ? (low = mid) : (high = mid)
    end
    return (low + high) / 2
end

"""
    search_settings(config::AbstractDict) -> NomadSettings

The NOMAD settings of a member config's `[controller.search]` (seed 0), for
`worst_case_counts`.
"""
function search_settings(config::AbstractDict)
    s = config["controller"]["search"]
    return NomadSettings(;
        max_evaluations = s["max_evaluations"], initial_frame_size = Float64.(s["initial_frame_size"]),
        min_mesh_size = Float64.(s["min_mesh_size"]), direction_type = String(s["direction_type"]), seed = 0,
        block_size = s["block_size"], extra = get(s, "extra", Dict{String, Any}()),
    )
end

"""
    first_span(member::NamedTuple) -> Float64

The plant time of a cycle's first decision call of `member`, t_press + start (s): the
largest t_press of its cycles plus its `[timing] start`.
"""
first_span(member::NamedTuple) = maximum(s.t_press for s in values(cycle_steps(member))) + Float64(member.config["timing"]["start"])

"""
    delay_model_of(fit::NamedTuple, form::Symbol, member::NamedTuple, t_GP::Union{Nothing, Real}, t_U::Union{Nothing, Real}, t_solve::Real, t_solve_launch::Real) -> DelayModel

The `DelayModel` of form `form` with the fitted coefficients (c_0 raised) at `member`'s
worker count and numerics, with the taken `t_GP` and `t_U` (s; `nothing` when not
counted), and `t_solve` and `t_solve_launch` (s).
"""
function delay_model_of(
        fit::NamedTuple, form::Symbol, member::NamedTuple, t_GP::Union{Nothing, Real}, t_U::Union{Nothing, Real}, t_solve::Real,
        t_solve_launch::Real,
    )
    return DelayModel(;
        form, fit.c_0, fit.c_r, fit.c_c, fit.c_N,
        t_GP, t_U, workers = member.workers, max_dt_plant = member.config["numerics"]["max_dt"],
        max_dt_controller = member.config["controller"]["numerics"]["max_dt"], t_solve_launch, t_solve,
    )
end

"""
    model_table(fit::NamedTuple, form::Symbol, member::NamedTuple, t_GP::Union{Nothing, Real}, t_U::Union{Nothing, Real}, label::AbstractString) -> Dict{String, Any}

The `[delay_model]` table of t_solve.toml: the form, the coefficients under DelayModel's
names (c_0 raised), `c_0_raise_s`, `t_GP` and `t_U` (s, t_U at the member's worker count;
each absent when not counted), `workers`, the held-out under-predictions and the largest of
them (s), and `label`.
"""
function model_table(
        fit::NamedTuple, form::Symbol, member::NamedTuple, t_GP::Union{Nothing, Real}, t_U::Union{Nothing, Real}, label::AbstractString,
    )
    table = Dict{String, Any}(
        "form" => String(form), "c_0" => fit.c_0, "c_r" => fit.c_r, "c_c" => fit.c_c, "c_N" => fit.c_N, "c_0_raise_s" => fit.c_0_raise_s,
        "workers" => member.workers, "held_out_under_predictions" => fit.held_out_under_predictions,
        "largest_under_prediction_s" => fit.largest_under_prediction_s, "label" => String(label),
    )
    t_GP === nothing || (table["t_GP"] = Float64(t_GP))
    t_U === nothing || (table["t_U"] = Float64(t_U))
    return table
end

"""
    model_delay(model::AbstractDict, R::Integer, n::Integer, span::Real) -> Float64

The unrounded delay (s) of a `[delay_model]` table of t_solve.toml at R rounds, n
candidates and span `span` (s): question 13's form, as `raw_delay`, without a UKF term.
"""
function model_delay(model::AbstractDict, R::Integer, n::Integer, span::Real)
    t_GP = get(model, "t_GP", 0.0)
    model["form"] == "rounds" && return model["c_0"] + (model["c_r"] + t_GP) * R + model["c_N"] * span
    return model["c_0"] + model["c_c"] * n + R * t_GP + model["c_N"] * span
end

"""
    summarise(member::NamedTuple, times::AbstractVector{<:NamedTuple}, start::Real, settings::NamedTuple; spacing::Union{Nothing, Real}, ukf::Union{Nothing, NamedTuple} = nothing) -> NamedTuple

The criterion's parts for `member` (Sec. 2.1, Throughput, Load, Criterion): the timed
decisions `times` (with `D`, and with `D10` when `spacing` is the fallback target), the
throughput rows of T1 (each decision's input + estimate within its span) and T2 (each
cycle end's input + estimate within t_press + `start`), measured and, with `spacing`, at
that spacing; `(; max_D, median_D, p90_D, T, max_D10, T10, max_D_arrive, load_flag,
throughput)`. With the UKF counted, `ukf` is `(; t_U, cycle_end, cycle_end10)` (t_U in s,
the cycle-end calls' update counts of `update_counts` at the run's spacing and, with
`spacing`, at that one): each T1 cost adds the decision's n_U t_U (n_U10 t_U at
`spacing`), each T2 cost the cycle end's count times t_U, and `max_D_arrive` is the
largest D_arrive (s; `nothing` without the UKF). A timed cycle whose 1-minute load at its
start exceeds workers + load_excess flags the member.
"""
function summarise(
        member::NamedTuple, times::AbstractVector{<:NamedTuple}, start::Real, settings::NamedTuple; spacing::Union{Nothing, Real},
        ukf::Union{Nothing, NamedTuple} = nothing,
    )
    isempty(times) && throw(ArgumentError("$(member.stem): no timed decision"))
    D = [t.D for t in times]
    rows = Vector{Any}[]
    T = true
    for t in times
        cost = t.input + t.estimate
        ukf === nothing || (cost += t.ukf)
        holds = cost <= t.span
        T &= holds
        push!(rows, Any[member.stem, t.cycle, "decision", t.point, t.span, cost, "T1", holds, member.t_solve, t.span])
    end
    for call in cycle_end_calls(member, start)
        cost = ukf === nothing ? call.cost : call.cost + ukf.cycle_end[call.cycle] * ukf.t_U
        holds = cost <= call.bound
        T &= holds
        push!(rows, Any[member.stem, call.cycle, "cycle_end", nothing, call.span, cost, "T2", holds, member.t_solve, call.bound])
    end
    max_D10, T10 = nothing, nothing
    if spacing !== nothing
        T10 = true
        for t in times
            cost = (t.input + t.estimate) * t.span10 / t.span
            ukf === nothing || (cost += t.n_U10 * ukf.t_U)
            holds = cost <= t.span10
            T10 &= holds
            push!(rows, Any[member.stem, t.cycle, "decision", t.point, t.span10, cost, "T1", holds, spacing, t.span10])
        end
        for call in cycle_end_calls(member, start; spacing)
            cost = ukf === nothing ? call.cost : call.cost + ukf.cycle_end10[call.cycle] * ukf.t_U
            holds = cost <= call.bound
            T10 &= holds
            push!(rows, Any[member.stem, call.cycle, "cycle_end", nothing, call.span, cost, "T2", holds, spacing, call.bound])
        end
        max_D10 = maximum(t.D10 for t in times)
    end
    timed = Set(timed_cycles(member))
    load_flag = any(
        r -> integer(r, "cycle") in timed && number(r, "load_1min_start") > member.workers + settings.load_excess, member.tables["timing.csv"],
    )
    max_D_arrive = ukf === nothing ? nothing : maximum(t.D_arrive for t in times)
    return (; max_D = maximum(D), median_D = median_of(D), p90_D = p90_of(D), T, max_D10, T10, max_D_arrive, load_flag, throughput = rows)
end

"""
    bound_rows(members::AbstractVector{<:NamedTuple}, timed::AbstractDict, gp::NamedTuple, t_U::AbstractDict) -> Vector{Vector{Any}}

The rows of bounds.csv (Sec. 2.1, If 5 s is not met; Scope of the sample), per search of
`members` (`timed[stem]` their timed decisions): the unlimited-workers bound from its
fewest-workers run's `block_timing.csv`, the largest over timed decisions of input +
estimate + the sum of each block's slowest candidate + blocks t_GP + n_U t_U (t_GP and
t_U at the search's most workers); and for a search with MAX_BLOCK_EVAL M, per worker
count w, the structural bound M ⌈B / w⌉ (the largest measured round time at w + t_GP(w)) +
the largest input + estimate + the largest n_U t_U(w) of its timed decisions, a round's
time being a timed block's wall time over its ⌈m_b / w⌉ rounds. `t_U` maps worker counts
to t_U (s); the UKF terms are 0 when it is not counted (n_U `nothing`).
"""
function bound_rows(members::AbstractVector{<:NamedTuple}, timed::AbstractDict, gp::NamedTuple, t_U::AbstractDict)
    ukf_term = (t::NamedTuple, w::Integer) -> t.n_U === nothing ? 0.0 : t.n_U * t_U[w]
    rows = Vector{Any}[]
    for search in unique(m.search for m in members)
        group = sort([m for m in members if m.search == search]; by = m -> m.workers)
        reference = first(group)
        most = last(group).workers
        t_GP = gp.t_GP(most)
        slowest = Dict{Tuple{Int, Int}, Float64}()
        for r in reference.tables["block_timing.csv"]
            key = (integer(r, "cycle"), integer(r, "point"))
            slowest[key] = get(slowest, key, 0.0) + number(r, "slowest_s")
        end
        unlimited = maximum(
            t.input + t.estimate + get(slowest, (t.cycle, t.point), 0.0) + length(t.blocks) * t_GP + ukf_term(t, most)
                for t in timed[reference.stem]
        )
        push!(rows, Any[search, reference.block_size, "unlimited_workers", "unlimited", unlimited])
        extra = get(reference.config["controller"]["search"], "extra", Dict{String, Any}())
        haskey(extra, "MAX_BLOCK_EVAL") || continue
        M = Int(extra["MAX_BLOCK_EVAL"])
        for member in group
            cycles = Set(timed_cycles(member))
            round_time = maximum(
                number(r, "wall_s") / cld(integer(r, "candidates"), member.workers) for r in member.tables["block_timing.csv"]
                    if integer(r, "cycle") in cycles && integer(r, "candidates") > 0
            )
            rounds = M * cld(member.block_size, member.workers)
            largest_input = maximum(t.input + t.estimate for t in timed[member.stem])
            largest_ukf = maximum(ukf_term(t, member.workers) for t in timed[member.stem])
            push!(
                rows,
                Any[search, member.block_size, "structural", member.workers, rounds * (round_time + gp.t_GP(member.workers)) + largest_input + largest_ukf],
            )
        end
    end
    return rows
end

"""
    configuration_entry(member::NamedTuple, s::NamedTuple, cl12::Bool, qualifies::Bool, fallback::Union{Nothing, Bool}) -> Dict{String, Any}

One `[[configurations]]` table of t_solve.toml: the member's stem, search, block size and
workers, its maximum, median and 90th percentile of D (s), and its CL12, qualifying and
load flags; with the fallback evaluated, its maximum of D^(10) (s) and whether it
qualifies there.
"""
function configuration_entry(member::NamedTuple, s::NamedTuple, cl12::Bool, qualifies::Bool, fallback::Union{Nothing, Bool})
    entry = Dict{String, Any}(
        "name" => member.stem, "search" => member.search, "block_size" => member.block_size, "workers" => member.workers,
        "max_D_s" => s.max_D, "median_D_s" => s.median_D, "p90_D_s" => s.p90_D, "cl12" => cl12, "qualifies" => qualifies,
        "load_flag" => s.load_flag,
    )
    if fallback !== nothing
        entry["max_D10_s"] = s.max_D10
        entry["qualifies_fallback"] = fallback
    end
    return entry
end

"""
    chosen_table(member::NamedTuple) -> Dict{String, Any}

The `[chosen]` table of t_solve.toml: the member's search, block size and workers.
"""
chosen_table(member::NamedTuple) = Dict{String, Any}("search" => member.search, "block_size" => member.block_size, "workers" => member.workers)

"""
    fewest_workers(members::AbstractVector{<:NamedTuple}) -> Union{Nothing, NamedTuple}

The member of `members` with the fewest workers (the choice rule of Sec. 2.1), or
`nothing` if there is none.
"""
fewest_workers(members::AbstractVector{<:NamedTuple}) = isempty(members) ? nothing : first(sort(members; by = m -> m.workers))

"""
    check_confirmation_batch(members::AbstractVector{<:NamedTuple}, main::AbstractDict, five::AbstractVector{<:NamedTuple}, main_report::AbstractString) -> Nothing

Refuse, before any result (Sec. 2.1, Confirmation batch), a confirmation batch whose
members' t_solve (s) is not the main report's fallback target, whose search is not the
main report's chosen one, whose worker counts are not the chosen count and 1, which has
no finished member at the chosen count or at 1 worker (the CL12 reference), or whose
plant (`[case]`, `[departures]`, `[numerics]`), feed or seed differ from the 5 s batch's
members `five`. The `ArgumentError` names the field and value.
"""
function check_confirmation_batch(
        members::AbstractVector{<:NamedTuple}, main::AbstractDict, five::AbstractVector{<:NamedTuple}, main_report::AbstractString,
    )
    chosen = main["chosen"]
    target = Float64(main["fallback_target_s"])
    for m in members
        m.t_solve == target ||
            throw(ArgumentError("member $(m.stem) runs at t_solve = $(m.t_solve) s, not the fallback target $target s of the main report $main_report"))
    end
    for m in members
        m.search == chosen["search"] || throw(
            ArgumentError("member $(m.stem) runs the search $(m.search), not the search $(chosen["search"]) chosen by the main report $main_report"),
        )
    end
    for m in members
        m.workers in (1, chosen["workers"]) || throw(
            ArgumentError(
                "member $(m.stem) runs at $(m.workers) workers; the main report $main_report chose $(chosen["workers"]) workers " *
                    "(with 1 worker as the CL12 reference)",
            ),
        )
    end
    any(m -> m.workers == chosen["workers"], members) ||
        throw(ArgumentError("the confirmation batch has no member at the chosen $(chosen["workers"]) workers"))
    any(m -> m.workers == 1, members) ||
        throw(ArgumentError("the confirmation batch has no finished 1-worker member, the CL12 reference"))
    isempty(five) && throw(ArgumentError("the 5 s batch $(main["batch"]) of the main report has no finished closed-loop member"))
    reference = first(five).config
    for m in members, field in ("case", "departures", "numerics", "feed", "seed")
        get(m.config, field, nothing) == get(reference, field, nothing) || throw(
            ArgumentError("member $(m.stem) differs from the 5 s batch $(main["batch"])'s members in $field"),
        )
    end
    return nothing
end

"""
    is_provisional(labels::AbstractVector{<:AbstractString}) -> Bool

Whether a result with `labels` is "provisional" (Sec. 3, `t_solve.toml` labels): any of
"GP not counted", "M1", "UKF not counted", "fallback, unconfirmed", "not qualifying" or
"incomplete batch" among them.
"""
is_provisional(labels::AbstractVector{<:AbstractString}) =
    any(in(labels), ("GP not counted", "M1", "UKF not counted", "fallback, unconfirmed", "not qualifying", "incomplete batch"))

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

The decision-timing report of the config at `config_path` (Sec. 2.1 "W21c"; W39), reading
the batch and runs in the results root `root`; writes configurations.csv,
decision_times.csv, throughput.csv, bounds.csv, t_solve.toml and, with `[ukf]`,
ukf_timing.csv into a new run directory and returns it. Every refusal comes before the run
directory is made. A confirmation report carries the main report's incompleteness:
"incomplete batch" and its not-run members as `main_not_run`.

The UKF term (Sec. 2.1, Decision time; Sec. 3, Row 11a) is counted when the config has
`[ukf]` and every worker count of the finished closed-loop members has a finished UKF
member (run-list kind "ukf") with a t_U (`ukf_update_time`); otherwise the whole result is
"UKF not counted" (all or nothing). The UKF members are checked for CL12 as their own
group, and their own calls are reported as T1 and T2 rows, measured; they do not enter
configurations.csv, decision_times.csv or the criterion. `ArgumentError` for `[ukf]` on a
batch without UKF members, for UKF members without `[ukf]`, and, with the UKF counted, for
members of different `[measurements] sampling_interval`.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = report_settings(config)
    t_solve_launch = Float64(TOML.parsefile(joinpath(repository, T_SOLVE_LAUNCH_FILE))["timing"]["t_solve_launch_s"])
    members = batch_members(root, settings.batch; repository)
    finished = [m for m in members if m.finished && m.kind == "closed_loop"]
    ukf_listed = [m for m in members if m.kind == "ukf"]
    ukf_finished = [m for m in ukf_listed if m.finished]
    if settings.ukf_every === nothing
        isempty(ukf_listed) || throw(
            ArgumentError(
                "batch $(settings.batch) has UKF members ($(join([m.stem for m in ukf_listed], ", "))), but the report config has " *
                    "no [ukf] update_every, the k at which n_U is counted; without it the UKF term would be left out silently",
            ),
        )
    else
        isempty(ukf_listed) && throw(
            ArgumentError("the report config has [ukf], but batch $(settings.batch) has no UKF member (run-list kind \"ukf\") to time t_U from"),
        )
    end
    not_run = [m.stem for m in members if !m.finished]
    profile = [basename(m.directory) for m in members if m.finished && m.kind == "predict_timing"]
    isempty(finished) && throw(ArgumentError("batch $(settings.batch): no finished closed-loop member"))
    any(m -> m.search == settings.january_search, finished) ||
        throw(ArgumentError("january_search = $(repr(settings.january_search)) is not a search of a finished member of batch $(settings.batch)"))
    gp = gp_times(root, settings.gp_run)
    foreach(m -> gp.t_GP(m.workers), finished)
    confirmation = settings.mode === :confirmation
    fallback_label = "fallback $(format_seconds(settings.fallback_target))"
    main_result = nothing
    if confirmation
        path = joinpath(root, settings.main_report, "t_solve.toml")
        isfile(path) || throw(ArgumentError("main_report $(settings.main_report): no t_solve.toml at $path"))
        main_result = TOML.parsefile(path)
        (get(main_result, "kind", nothing) == "w21c" && get(main_result, "mode", nothing) == "main") ||
            throw(ArgumentError("main_report $(settings.main_report) is not a main W21c report"))
        get(main_result, "target", nothing) == fallback_label && haskey(main_result, "chosen") ||
            throw(ArgumentError("main_report $(settings.main_report) holds no fallback result with a chosen configuration"))
        main_gp = get(main_result, "gp_timing_run", nothing)
        main_gp == settings.gp_run || throw(
            ArgumentError(
                "[gp] timing_run = $(repr(settings.gp_run)), but the main report $(settings.main_report) counted the GP term from " *
                    "$(repr(main_gp)); the confirmation takes the main report's values",
            ),
        )
        for (key, value) in (("fallback_target_s", settings.fallback_target), ("fallback_margin_s", settings.fallback_margin))
            main_result[key] == value ||
                throw(ArgumentError("[criterion] $key = $value s, but the main report $(settings.main_report) has $(main_result[key]) s"))
        end
        five = [m for m in batch_members(root, main_result["batch"]; repository) if m.finished && m.kind == "closed_loop"]
        check_confirmation_batch(finished, main_result, five, settings.main_report)
    else
        for m in [finished; ukf_finished]
            m.t_solve == settings.target ||
                throw(ArgumentError("member $(m.stem) runs at t_solve = $(m.t_solve) s, not the target_s = $(settings.target) s of the report config"))
        end
    end
    apply_execution(config)

    cl12 = cl12_check(NamedTuple[finished; ukf_finished])
    reference_config = first(finished).config
    start = Float64(reference_config["timing"]["start"])
    ukf_timing = [merge((; member = m), ukf_update_time(m)) for m in sort(ukf_finished; by = m -> m.workers)]
    t_U = Dict{Int, Float64}(u.member.workers => u.t_U for u in ukf_timing if u.t_U !== nothing)
    ukf_counted = settings.ukf_every !== nothing && all(m -> haskey(t_U, m.workers), finished)
    counts, counts10 = Dict{String, Any}(), Dict{String, Any}()
    sampling_interval = NaN
    if ukf_counted
        sampling_interval = Float64(reference_config["measurements"]["sampling_interval"])
        for m in [finished; ukf_finished]
            Float64(m.config["measurements"]["sampling_interval"]) == sampling_interval || throw(
                ArgumentError(
                    "member $(m.stem) samples every $(m.config["measurements"]["sampling_interval"]) s, but $(first(finished).stem) every " *
                        "$sampling_interval s; n_U is counted at one sampling interval",
                ),
            )
        end
        for m in finished
            counts[m.stem] = update_counts(m, settings.ukf_every, sampling_interval; start)
        end
    end
    terms = (m::NamedTuple) -> (;
        t_GP = gp.t_GP(m.workers), t_U = ukf_counted ? t_U[m.workers] : nothing, counts = get(counts, m.stem, nothing),
        counts10 = get(counts10, m.stem, nothing),
    )
    ukf_of = (m::NamedTuple) -> ukf_counted ?
        (; t_U = t_U[m.workers], cycle_end = counts[m.stem].cycle_end, cycle_end10 = haskey(counts10, m.stem) ? counts10[m.stem].cycle_end : nothing) :
        nothing
    spacing_target = confirmation ? settings.fallback_target : settings.target
    margin = confirmation ? settings.fallback_margin : settings.margin
    january = sort([m for m in finished if m.search == settings.january_search]; by = m -> m.workers)
    # The user's worker count (2026-12-30), if given: only it can be chosen.
    settings.workers === nothing || any(m -> m.workers == settings.workers, january) || throw(
        ArgumentError(
            "workers = $(settings.workers): batch $(settings.batch) has no finished member of the January search " *
                "$(settings.january_search) at $(settings.workers) workers",
        ),
    )
    choosable = (m::NamedTuple) -> settings.workers === nothing || m.workers == settings.workers
    target_admissible = admissible_spacing(spacing_target, reference_config) && spacing_target >= t_solve_launch
    fallback_admissible = admissible_spacing(settings.fallback_target, reference_config) && settings.fallback_target >= t_solve_launch

    times = Dict{String, Any}(m.stem => decision_times(m, terms(m)) for m in finished)
    summaries = Dict{String, Any}(m.stem => summarise(m, times[m.stem], start, settings; spacing = nothing, ukf = ukf_of(m)) for m in finished)
    qualifies = (m::NamedTuple) -> cl12.holds && summaries[m.stem].max_D <= spacing_target - margin && summaries[m.stem].T
    qualifying = [m for m in january if qualifies(m) && choosable(m)]
    fallback_evaluated = confirmation || (isempty(qualifying) && fallback_admissible)
    if fallback_evaluated && !confirmation
        for m in finished
            ukf_counted && (counts10[m.stem] = update_counts(m, settings.ukf_every, sampling_interval; start, spacing = settings.fallback_target))
            times[m.stem] = fallback_times(m, terms(m), settings.fallback_target)
            summaries[m.stem] = summarise(m, times[m.stem], start, settings; spacing = settings.fallback_target, ukf = ukf_of(m))
        end
    end
    qualifies10 = (m::NamedTuple) -> cl12.holds && summaries[m.stem].max_D10 <= settings.fallback_target - settings.fallback_margin && summaries[m.stem].T10
    qualifying10 = (fallback_evaluated && !confirmation) ? [m for m in january if qualifies10(m) && choosable(m)] : NamedTuple[]

    labels = String[]
    cl12.holds || push!(labels, "CL12 failed")
    append!(labels, gp.labels)
    ukf_counted || push!(labels, "UKF not counted")
    # A member that did not run can hide a configuration the choice rule would have taken;
    # a confirmation inherits the main batch's gaps, since it confirms the main report's choice.
    main_not_run = confirmation ? String.(get(main_result, "not_run", String[])) : String[]
    main_incomplete = confirmation && ("incomplete batch" in get(main_result, "labels", String[]) || !isempty(main_not_run))
    (isempty(not_run) && !main_incomplete) || push!(labels, "incomplete batch")
    result = Dict{String, Any}(
        "kind" => "w21c", "mode" => String(settings.mode), "batch" => settings.batch, "target_s" => settings.target,
        "margin_s" => settings.margin, "fallback_target_s" => settings.fallback_target, "fallback_margin_s" => settings.fallback_margin,
        "t_solve_launch_s" => t_solve_launch, "cl12" => cl12.holds, "fallback_evaluated" => fallback_evaluated,
        "target_admissible" => target_admissible, "fallback_target_admissible" => fallback_admissible,
    )
    settings.gp_run === nothing || (result["gp_timing_run"] = settings.gp_run)
    settings.workers === nothing || (result["workers"] = settings.workers)
    settings.ukf_every === nothing || (result["ukf_update_every"] = settings.ukf_every)
    isempty(ukf_finished) || (result["ukf_members_update_every"] = first(ukf_timing).member.config["estimator"]["ukf"]["update_every"])
    best = minimum(summaries[m.stem].max_D for m in january)
    result["t_solve_measured_s"] = measured_t_solve(best, reference_config, t_solve_launch)
    isempty(not_run) || (result["not_run"] = not_run)
    isempty(main_not_run) || (result["main_not_run"] = main_not_run)
    isempty(profile) || (result["profile_run"] = only(profile))
    isempty(cl12.differences) || (result["cl12_differences"] = cl12.differences)

    chosen, chosen_target = nothing, nothing
    status, admissible = "not evaluated", false
    if confirmation
        result["main_report"] = settings.main_report
        candidate = only(m for m in finished if m.workers == main_result["chosen"]["workers"])
        confirmed = qualifies(candidate)
        result["confirmed"] = confirmed
        under = Float64[]
        if haskey(main_result, "delay_model")
            model = deepcopy(main_result["delay_model"])
            under = [t.D - model_delay(model, t.R, t.n, t.span) for t in times[candidate.stem]]
            model["confirmation_under_predictions"] = count(>(0), under)
            model["largest_confirmation_under_prediction_s"] = max(0.0, maximum(under; init = 0.0))
            result["delay_model"] = model
        end
        if confirmed
            chosen, chosen_target = candidate, fallback_label
            if !haskey(main_result, "delay_model")
                status = main_result["delay_model_status"]
            elseif count(>(0), under) > 0
                status = "refused"
            elseif main_result["delay_model_admissible"] === true
                status, admissible = "admissible", true
            else
                status = main_result["delay_model_status"]
            end
        end
    else
        if target_admissible && !isempty(qualifying)
            chosen, chosen_target = first(qualifying), "target $(format_seconds(settings.target))"
        elseif !isempty(qualifying10)
            chosen, chosen_target = first(qualifying10), fallback_label
            result["confirmed"] = false
            push!(labels, "fallback, unconfirmed")
        end
        any_qualifies = !isempty(qualifying) || !isempty(qualifying10)
        (any_qualifies || !cl12.holds) || push!(labels, "not qualifying")
        if cl12.holds
            fit_member = chosen !== nothing ? chosen : (any_qualifies ? first(qualifying) : last(january))
            model_label = any_qualifies ? "" : "not qualifying"
            under_fallback = chosen_target == fallback_label
            points = [(; cycle = t.timed, y = t.input + t.estimate + t.search, t.R, t.n, t.span) for t in times[fit_member.stem]]
            cover = under_fallback ?
                [(; cycle = t.timed, y = (t.input + t.estimate) * t.span10 / t.span + t.search, t.R, t.n, span = t.span10) for t in times[fit_member.stem]] :
                NamedTuple[]
            fit = fit_cost_model(points; form = settings.form, fitted = settings.fitted, held_out = settings.held_out, cover)
            t_GP = gp.counted ? gp.t_GP(fit_member.workers) : nothing
            fit_t_U = ukf_counted ? t_U[fit_member.workers] : nothing
            if fit.negative
                status = "negative coefficient"
            else
                result["delay_model"] = model_table(fit, settings.form, fit_member, t_GP, fit_t_U, model_label)
                if !any_qualifies
                    status = "not qualifying"
                elseif chosen !== nothing
                    t_solve = under_fallback ? settings.fallback_target : settings.target
                    model = delay_model_of(fit, settings.form, fit_member, t_GP, fit_t_U, t_solve, t_solve_launch)
                    try
                        check_delay_model(model, worst_case_counts(search_settings(fit_member.config), fit_member.workers, first_span(fit_member)))
                        status, admissible = "admissible", true
                    catch caught
                        caught isa ArgumentError || rethrow()
                        status = "refused"
                        result["delay_model_refusal"] = caught.msg
                    end
                end
            end
        end
    end
    if chosen !== nothing && cl12.holds
        result["t_solve_s"] = chosen_target == fallback_label ? settings.fallback_target : settings.target
        result["target"] = chosen_target
        result["chosen"] = chosen_table(chosen)
    end
    # The drawn delay (amendment 2 of 2026-12-30): the unraised fit and residual pool of the
    # chosen member and its twins in `pool_batches`, and the overruns of their measured D_k
    # against the deadline, the t_solve met.
    if chosen !== nothing && cl12.holds && !confirmation
        deadline = result["t_solve_s"]
        pooled = [chosen; [pool_member(root, id, chosen; repository) for id in settings.pool_batches]...]
        pool_times = [m === chosen ? times[m.stem] : decision_times(m, terms(m)) for m in pooled]
        groups = [[(; cycle = t.timed, y = t.input + t.estimate + t.search, t.R, t.n, t.span) for t in ts] for ts in pool_times]
        drawn = fit_drawn_model(groups; form = settings.form, fitted = settings.fitted)
        if !drawn.negative
            D = [t.D for ts in pool_times for t in ts]
            k = count(>(deadline), D)
            table = Dict{String, Any}(
                "kind" => "drawn", "form" => String(settings.form), "c_0" => drawn.c_0, "c_r" => drawn.c_r, "c_c" => drawn.c_c,
                "c_N" => drawn.c_N, "workers" => chosen.workers, "residuals" => drawn.residuals, "deadline_s" => deadline,
                "members" => [basename(m.directory) for m in pooled], "n_decisions" => length(D), "overruns" => k,
                "largest_excess_s" => max(0.0, maximum(D; init = 0.0) - deadline), "overrun_rate_upper_95" => overrun_upper_95(k, length(D)),
            )
            gp.counted && (table["t_GP"] = gp.t_GP(chosen.workers))
            ukf_counted && (table["t_U"] = t_U[chosen.workers])
            result["drawn_delay"] = table
        end
    end
    is_provisional(labels) && push!(labels, "provisional")
    result["labels"] = labels
    result["delay_model_admissible"] = admissible
    result["delay_model_status"] = status

    fallback_flag = (m::NamedTuple) -> (fallback_evaluated && !confirmation) ? qualifies10(m) : nothing
    result["configurations"] = [
        configuration_entry(m, summaries[m.stem], !(m.stem in cl12.members), qualifies(m), fallback_flag(m)) for m in finished
    ]

    # The UKF members' own calls, measured with no added term (Sec. 2.1, UKF members).
    ukf_rows = [
        summarise(u.member, decision_times(u.member, (; t_GP = 0.0, t_U = nothing)), start, settings; spacing = nothing).throughput
            for u in ukf_timing
    ]
    run = start_run("decision_timing_report", config_path; root, repository)
    configuration_rows = map(finished) do m
        s = summaries[m.stem]
        Any[
            m.stem, m.search, m.block_size, m.workers, s.max_D, s.median_D, s.p90_D, !(m.stem in cl12.members), qualifies(m),
            s.max_D10, fallback_flag(m), s.load_flag, s.max_D_arrive,
        ]
    end
    write_output(run, "configurations.csv", csv_text(CONFIGURATION_COLUMNS, configuration_rows))
    decision_rows = Vector{Any}[]
    for m in finished, t in times[m.stem]
        span10, n_U10, D10 = haskey(t, :span10) ? (t.span10, t.n_U10, t.D10) : (nothing, nothing, nothing)
        push!(
            decision_rows,
            Any[
                m.stem, t.cycle, t.point, t.first, t.R, t.input, t.estimate, t.search, t.gp, t.ukf, t.D, t.span, span10, t.n_U, n_U10, D10,
                t.n_U_ads, t.ukf_ads, t.D_arrive,
            ],
        )
    end
    write_output(run, "decision_times.csv", csv_text(DECISION_COLUMNS, decision_rows))
    write_output(run, "throughput.csv", csv_text(THROUGHPUT_COLUMNS, reduce(vcat, [[summaries[m.stem].throughput for m in finished]; ukf_rows])))
    write_output(run, "bounds.csv", csv_text(BOUND_COLUMNS, bound_rows(finished, times, gp, t_U)))
    if settings.ukf_every !== nothing
        timing_rows = [Any[u.member.stem, u.member.workers, u.t_U, u.calls] for u in ukf_timing]
        write_output(run, "ukf_timing.csv", csv_text(UKF_TIMING_COLUMNS, timing_rows))
    end
    write_output(run, "t_solve.toml", sprint(io -> TOML.print(io, result; sorted = true)))
    finish_run(run)
    return run.directory
end

"""
    format_seconds(t::Real) -> String

`t` (s) as the target label writes it: "5 s" for a whole number of seconds, "1.5 s" otherwise.
"""
format_seconds(t::Real) = isinteger(t) ? "$(Int(t)) s" : "$t s"

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/decision_timing_report.jl <config.toml>")
    println(main(only(ARGS)))
end
