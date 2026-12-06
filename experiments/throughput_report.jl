# Throughput report of benchmark batches (A2b W13). Reads the batch run directories that
# experiments/launch.jl made in the results root, and the run directories of their
# members, and writes into its own run directory: completions per hour over each batch
# and over its busy window; their median and range per workload and concurrency; the
# members that did not complete, which are left out of the completions per hour, the
# slowdown, the memory fit and the X1 projection; each member's load, build, cold and
# warm times, flagging likely recompilation; the fit of peak resident memory against
# stored states and the largest concurrency that fits in memory, written also as a batch
# config for the launcher; SHA-256 comparisons of the outputs of runs that differ only in
# their thread settings or replicate; the projected time to finish a list of X1 runs; and
# one batch config per X1 set at the memory-limited concurrency (X1 plan, M4). Writes no
# model result.
#
#     julia --project experiments/throughput_report.jl experiments/configs/throughput_report.toml
#
# Times are in s, memory in bytes, rates per hour.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))
using CO2CaptureAdsorptionModels: config_seed, package_root
using Dates: Dates
using SHA: sha256

const REPORT_ENTRIES = (
    "batches", "memory_batches", "slowdown_batches", "concurrency", "memory_fraction", "limited_batch", "x1_runs_file",
)
# Entries of every X1 run: its identity in the run list (stem, sets), its case and its
# level and tolerance (X1 plan W9).
const X1_COMMON_ENTRIES = (
    "kind", "stem", "sets", "parameter_set", "P_L", "departures", "ncells", "max_dt", "first_dt", "keep_step_pattern",
    "nonlinear_tolerance", "script", "config",
)
const X1_ENTRIES = Dict(
    "cycle" => (X1_COMMON_ENTRIES..., "cycles"),
    "breakthrough" => (X1_COMMON_ENTRIES..., "duration", "chunk_duration"),
    # experiments/css_cycle.jl: Mocca's Newton route to the cyclic steady state, then
    # confirm_cycles plain cycles on Newton's own steps and as many on the scheduled steps
    # (X1 plan, question 14; default 5).
    "css" => (X1_COMMON_ENTRIES..., "confirm_cycles", "confirm_nonlinear_tolerance"),
)
# The member script that measures each kind of X1 run.
const MEASURED_BY = Dict("cycle" => "cycle", "breakthrough" => "breakthrough", "css" => "css_cost_probe")
# Outputs that record cost, not a model result, and so are not compared by SHA-256.
const COST_OUTPUTS = ("timing.csv",)
# A member whose load or compilation time is above this multiple of the batch median is
# flagged as a likely recompilation (A2b W13).
const RECOMPILATION_FACTOR = 2
# Members per slot in a batch phase, n = 3c, so that the busy window spans at least two
# waves (A2b plan, Sec. 5, Procedure: n >= 3c per batch).
const MEMBERS_PER_SLOT = 3
# The thread settings of X1's runs: multi-threaded runs are not used for X1 or X3 (A2b
# plan, decision 2), so only members at these settings give X1's warm cost and overhead.
const X1_THREADS = (; julia_threads = 1, blas_threads = 1)
# Which members the X1 projection rests on, as x1_projection.csv states it.
const X1_BASELINE_TEXT = "completed members at concurrency 1 with julia_threads = 1 and blas_threads = 1"
# The limit_basis of memory.csv when no completed member of memory_batches recorded the
# machine's total memory (A2b plan, question 7).
const NO_TOTAL_MEMORY_TEXT = "not measured: no total memory recorded by a completed member of memory_batches"
# What the projection of a Newton-route run leaves out (X1 plan, question 14 (b)).
const FALLBACK_NOT_COUNTED_TEXT = "fallback cycles (at most fallback_max_cycles) not counted"
# Members of an X1 batch phase longest first: plain cycles, then the Newton route, then
# breakthroughs (as tools/x1_configs.jl ordered them before M4), then N descending.
const BATCH_KIND_ORDER = Dict("cycle" => 1, "css" => 2, "breakthrough" => 3)

"""
    completions_per_hour(spawns::AbstractVector{<:Real}, exits::AbstractVector{<:Real}; completed::AbstractVector{Bool} = trues(length(exits))) -> Real

Runs completed per hour over a batch phase: the number of members that completed
(`completed`, one flag per member; by default all) over the time from the first spawn
to the last exit (s) of all members, since a member that failed or was killed still
held its slot.
"""
function completions_per_hour(
        spawns::AbstractVector{<:Real}, exits::AbstractVector{<:Real};
        completed::AbstractVector{Bool} = trues(length(exits)),
    )
    length(spawns) == length(exits) == length(completed) && !isempty(exits) || throw(
        ArgumentError(
            "need one spawn time, exit time and completion flag per member, got $(length(spawns)), " *
                "$(length(exits)) and $(length(completed))",
        ),
    )
    wall = maximum(exits) - minimum(spawns)
    wall > 0 || throw(ArgumentError("the batch lasted $wall s; completions per hour need a positive wall time"))
    return count(completed) * 3600 / wall
end

"""
    busy_completions_per_hour(spawns::AbstractVector{<:Real}, exits::AbstractVector{<:Real}, c::Integer; completed::AbstractVector{Bool} = trues(length(exits))) -> Real

Runs completed per hour while all `c` slots of a batch phase are busy: over the window
from the `c`-th spawn to the first exit after the last spawn (s), both of all members,
counting the exits in (start, end] of the members that completed (`completed`, one flag
per member; by default all). Throws if the phase has fewer than `c` members.
"""
function busy_completions_per_hour(
        spawns::AbstractVector{<:Real}, exits::AbstractVector{<:Real}, c::Integer;
        completed::AbstractVector{Bool} = trues(length(exits)),
    )
    length(spawns) == length(exits) == length(completed) || throw(
        ArgumentError(
            "need one spawn time, exit time and completion flag per member, got $(length(spawns)), " *
                "$(length(exits)) and $(length(completed))",
        ),
    )
    1 <= c <= length(spawns) ||
        throw(ArgumentError("concurrency c = $c needs at least c members for a busy window, got $(length(spawns))"))
    start = sort(spawns)[c]
    last_spawn = maximum(spawns)
    stop = minimum(exit for exit in exits if exit > last_spawn)
    stop > start || throw(ArgumentError("the busy window from $start s to $stop s is empty"))
    return count(k -> completed[k] && start < exits[k] <= stop, eachindex(exits, completed)) * 3600 / (stop - start)
end

"""
    median_range(values::AbstractVector{<:Real}) -> NamedTuple{(:median, :min, :max)}

The median, smallest and largest of `values` (in their unit); the median of an even
number of values is the mean of the middle two.
"""
function median_range(values::AbstractVector{<:Real})
    isempty(values) && throw(ArgumentError("the median and range of no values are undefined"))
    sorted = sort(values)
    n = length(sorted)
    median = isodd(n) ? sorted[(n + 1) ÷ 2] : (sorted[n ÷ 2] + sorted[n ÷ 2 + 1]) / 2
    return (; median, min = first(sorted), max = last(sorted))
end

"""
    least_squares_line(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}) -> NamedTuple{(:intercept, :slope)}

The least-squares line y ≈ `intercept` + `slope` × x through the points (`x`, `y`), in
their units. Needs equal lengths and at least two distinct x.
"""
function least_squares_line(x::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    length(x) == length(y) || throw(ArgumentError("need one y per x, got $(length(x)) and $(length(y))"))
    length(unique(x)) >= 2 || throw(ArgumentError("a line needs at least two distinct x, got $(repr(unique(x)))"))
    x̄ = sum(x) / length(x)
    ȳ = sum(y) / length(y)
    slope = sum((xk - x̄) * (yk - ȳ) for (xk, yk) in zip(x, y)) / sum((xk - x̄)^2 for xk in x)
    return (; intercept = ȳ - slope * x̄, slope)
end

"""
    maxrss_fit(states::AbstractVector{<:Real}, maxrss::AbstractVector{<:Real}) -> NamedTuple{(:intercept, :slope)}

The least-squares line through the peak resident memory `maxrss` (bytes) of runs
against the states they stored: `intercept` (bytes) and `slope` (bytes per state).
Needs at least two distinct state counts.
"""
function maxrss_fit(states::AbstractVector{<:Real}, maxrss::AbstractVector{<:Real})
    length(states) == length(maxrss) ||
        throw(ArgumentError("need one maxrss per state count, got $(length(states)) and $(length(maxrss))"))
    length(unique(states)) >= 2 ||
        throw(ArgumentError("the maxrss fit needs at least two distinct state counts, got $(repr(unique(states)))"))
    return least_squares_line(states, maxrss)
end

"""
    memory_limited_concurrency(fit::NamedTuple, states::Real, memory_fraction::Real, total_memory::Real) -> Int

The largest number c of runs that each store `states` states and fit together in
`memory_fraction` (1) of `total_memory` (bytes), c × (intercept + slope × states) ≤
memory_fraction × total_memory, with the line `fit` of `maxrss_fit`. Zero if not even
one run fits.
"""
function memory_limited_concurrency(fit::NamedTuple, states::Real, memory_fraction::Real, total_memory::Real)
    0 < memory_fraction <= 1 || throw(ArgumentError("memory_fraction must be in (0, 1], got $memory_fraction"))
    total_memory > 0 || throw(ArgumentError("total memory must be positive, got $total_memory bytes"))
    need = fit.intercept + fit.slope * states
    need > 0 || throw(ArgumentError("the fit gives $need bytes per run at $states states; it cannot limit concurrency"))
    budget = memory_fraction * total_memory
    c = floor(Int, budget / need)
    # The division may round across an integer; the defining inequality decides.
    while c > 0 && c * need > budget
        c -= 1
    end
    while (c + 1) * need <= budget
        c += 1
    end
    return c
end

"""
    limited_batch_config(batch::AbstractDict, c::Integer) -> Dict{String, Any}

A copy of the parsed batch config `batch` with the concurrency of every phase set to
`c`, ready for experiments/launch.jl; `batch` is unchanged.
"""
function limited_batch_config(batch::AbstractDict, c::Integer)
    c >= 1 || throw(ArgumentError("a batch needs a concurrency of at least 1, got $c"))
    limited = deepcopy(batch)
    foreach(phase -> phase["concurrency"] = c, limited["phases"])
    return limited
end

"""
    memory_limited_batch(batch::AbstractDict, c::Integer) -> Dict{String, Any}

The batch config the launcher runs at the memory-limited concurrency `c`: a copy of the
parsed batch config `batch` with every phase at concurrency `c` (`limited_batch_config`)
and n = `MEMBERS_PER_SLOT` × c members (A2b plan, Sec. 5: n >= 3c per batch), split over
its member entries through their `replicates`, as evenly as possible, the first entries
taking one more where n does not divide evenly. Throws if a phase has more member entries
than n, since each needs at least one replicate. `batch` is unchanged.
"""
function memory_limited_batch(batch::AbstractDict, c::Integer)
    limited = limited_batch_config(batch, c)
    n = MEMBERS_PER_SLOT * c
    for (k, phase) in enumerate(limited["phases"])
        entries = phase["members"]
        length(entries) <= n || throw(
            ArgumentError(
                "phase $k of the limited batch has $(length(entries)) member entries, more than the n = $n members " *
                    "it runs at concurrency $c",
            ),
        )
        share, extra = divrem(n, length(entries))
        for (j, entry) in enumerate(entries)
            entry["replicates"] = share + (j <= extra)
        end
    end
    return limited
end

"""
    list_schedule_makespan(durations::AbstractVector{<:Real}, c::Integer) -> Real

The time (in the unit of `durations`) to finish runs of the given `durations` on `c`
slots, by longest-first list scheduling: each run, longest first, goes to the slot that
frees first.
"""
function list_schedule_makespan(durations::AbstractVector{<:Real}, c::Integer)
    c >= 1 || throw(ArgumentError("list scheduling needs at least one slot, got c = $c"))
    slots = zeros(eltype(durations), c)
    for duration in sort(durations; rev = true)
        slots[argmin(slots)] += duration
    end
    return maximum(slots)
end

"""
    string_list(table::AbstractDict, name::AbstractString; allow_empty::Bool = false) -> Vector{String}

The entry `name` of the config's `[report]` table, an array of strings, non-empty unless
`allow_empty`.
"""
function string_list(table::AbstractDict, name::AbstractString; allow_empty::Bool = false)
    list = get(table, name, nothing)
    (list isa AbstractVector && (allow_empty || !isempty(list)) && all(entry -> entry isa AbstractString, list)) ||
        throw(
        ArgumentError(
            "[report] $name must be $(allow_empty ? "an" : "a non-empty") array of batch run IDs, got $(repr(list))",
        ),
    )
    return String.(list)
end

"""
    memory_fraction_setting(table::AbstractDict) -> Float64

The entry `memory_fraction` of the config's `[report]` table: the fraction
(dimensionless) of the machine's total memory that runs may use, a number in (0, 1]
(A2b plan, question 7).
"""
function memory_fraction_setting(table::AbstractDict)
    value = get(table, "memory_fraction", nothing)
    (value isa Real && !(value isa Bool) && 0 < value <= 1) || throw(
        ArgumentError(
            "[report] memory_fraction must be a number in (0, 1], dimensionless (the fraction of the machine's " *
                "total memory that runs may use), got $(repr(value))",
        ),
    )
    return Float64(value)
end

"""
    report_settings(config::AbstractDict, root::AbstractString, repository::AbstractString) -> NamedTuple

The checked settings of a report config: from `[report]`, the batch run IDs in `root`
(`batches`, each with a `batch.toml`), the subsets for the memory fit (`memory_batches`,
which may be empty) and the slowdown against concurrency (`slowdown_batches`), the
candidate `concurrency` levels, `memory_fraction` (dimensionless, in (0, 1],
`memory_fraction_setting`) and `limited_batch`, a batch config relative to
`repository`; and the X1 runs, from the file `x1_runs_file` (relative to `repository`) or
the config's own `[[x1_runs]]` (`x1_run_settings`).
"""
function report_settings(config::AbstractDict, root::AbstractString, repository::AbstractString)
    report = config_table(config, "report")
    check_known_entries(report, REPORT_ENTRIES; table_name = "report")
    batches = string_list(report, "batches")
    for id in batches
        isfile(joinpath(root, id, "batch.toml")) ||
            throw(ArgumentError("[report] batch $(repr(id)) has no batch.toml in $(repr(root))"))
    end
    subsets = map(("memory_batches", "slowdown_batches")) do name
        subset = string_list(report, name; allow_empty = name == "memory_batches")
        outside = setdiff(subset, batches)
        isempty(outside) || throw(ArgumentError("[report] $name lists $(join(outside, ", ")), which are not in batches"))
        subset
    end
    concurrency = get(report, "concurrency", nothing)
    (concurrency isa AbstractVector && !isempty(concurrency) && all(c -> c isa Integer && !(c isa Bool) && c >= 1, concurrency)) ||
        throw(ArgumentError("[report] concurrency must be a non-empty array of positive integers, got $(repr(concurrency))"))
    memory_fraction = memory_fraction_setting(report)
    limited = get(report, "limited_batch", nothing)
    (limited isa AbstractString && isfile(joinpath(repository, limited))) ||
        throw(ArgumentError("[report] limited_batch must name a batch config in $(repr(repository)), got $(repr(limited))"))
    return (;
        batches, memory_batches = subsets[1], slowdown_batches = subsets[2], concurrency = Int.(concurrency),
        memory_fraction, limited_batch = joinpath(repository, limited), x1_runs = x1_run_settings(config; repository),
    )
end

"""
    x1_run_list(config::AbstractDict, repository::AbstractString) -> Any

The X1 run list of a report config: the `[[x1_runs]]` of the file that `[report]
x1_runs_file` names, relative to `repository`, or the config's own `[[x1_runs]]`; refused
if the config has both or neither.
"""
function x1_run_list(config::AbstractDict, repository::AbstractString)
    file = get(get(config, "report", Dict{String, Any}()), "x1_runs_file", nothing)
    inline = haskey(config, "x1_runs")
    file === nothing && return get(config, "x1_runs", nothing)
    inline && throw(ArgumentError("the config has both [report] x1_runs_file and [[x1_runs]]; give the X1 runs in one place"))
    (file isa AbstractString && isfile(joinpath(repository, file))) ||
        throw(ArgumentError("[report] x1_runs_file must name a run list in $(repr(repository)), got $(repr(file))"))
    return get(TOML.parsefile(joinpath(repository, file)), "x1_runs", nothing)
end

"""
    x1_run_case(run::AbstractDict, where_::AbstractString) -> NamedTuple

The case of the X1 run-list entry `run` (named `where_` in errors): `parameter_set`
(`"base"` or `"table6"`), `P_L` (Pa, `missing` for the base case), `departures` (as
`config_departures` reads them, none if absent) and `parameters`, the stated inputs of the
case (`case_parameters`) with the departures applied (`apply_departures`).
"""
function x1_run_case(run::AbstractDict, where_::AbstractString)
    haskey(run, "parameter_set") ||
        throw(ArgumentError("[$where_] parameter_set must be given, \"base\" or \"table6\" (with P_L in Pa)"))
    case = Dict{String, Any}("spec" => "haghpanah2013", "parameter_set" => run["parameter_set"])
    haskey(run, "P_L") && (case["P_L"] = run["P_L"])
    p = try
        case_parameters(Dict("case" => case))
    catch caught
        caught isa ArgumentError || rethrow()
        throw(ArgumentError("[$where_] $(sprint(showerror, caught))"))
    end
    departures = config_departures(Dict("departures" => get(run, "departures", Dict{String, Any}())))
    parameters, _ = apply_departures(p, departures)
    P_L = haskey(run, "P_L") ? positive_real(run, "P_L", "Pa"; table_name = where_) : missing
    return (; parameter_set = case["parameter_set"], P_L, departures, parameters)
end

"""
    x1_run_settings(config::AbstractDict; repository::AbstractString = package_root()) -> Vector{NamedTuple}

The checked X1 runs of a report config, from `[report] x1_runs_file` (a run list relative
to `repository`, as tools/x1_configs.jl writes it) or the config's own `[[x1_runs]]`
(`x1_run_list`). Each run is a `"cycle"` with `cycles`, a `"breakthrough"` with `duration`
and `chunk_duration` (s), or a `"css"`, Mocca's Newton route followed by
`confirm_cycles` plain cycles on Newton's own steps and as many on the scheduled steps
(experiments/css_cycle.jl), each at `ncells`, `max_dt` and `first_dt` (s) and
`keep_step_pattern`, with its case (`x1_run_case`). `stem` (a string, default empty),
`sets` (an array of strings, default empty), `nonlinear_tolerance` and, for a `"css"`,
`confirm_nonlinear_tolerance` (1) are optional, `missing` where not given. `length` is the
cycles, the duration (s) or 1 solve; `chunk_duration` is `missing` except for a
breakthrough, `confirm_cycles` except for a `"css"`. `script` and `config`, the run's
script and committed run config (paths relative to `repository`, both files), are given
together or not at all, `missing` if not: the run list gives them for every run whose
config is written, and the report's X1 batches run them (M4).
"""
function x1_run_settings(config::AbstractDict; repository::AbstractString = package_root())
    runs = x1_run_list(config, repository)
    (runs isa AbstractVector && !isempty(runs) && all(run -> run isa AbstractDict, runs)) ||
        throw(ArgumentError("the config needs one or more [[x1_runs]] tables, got $(repr(runs))"))
    return map(enumerate(runs)) do (k, run)
        where_ = "x1_runs[$k]"
        kind = get(run, "kind", nothing)
        haskey(X1_ENTRIES, kind) ||
            throw(ArgumentError("[$where_] kind must be \"cycle\", \"breakthrough\" or \"css\", got $(repr(kind))"))
        check_known_entries(run, X1_ENTRIES[kind]; table_name = where_)
        stem = get(run, "stem", "")
        stem isa AbstractString || throw(ArgumentError("[$where_] stem must be a string, got $(repr(stem))"))
        sets = get(run, "sets", String[])
        (sets isa AbstractVector && all(set -> set isa AbstractString, sets)) ||
            throw(ArgumentError("[$where_] sets must be an array of strings, got $(repr(sets))"))
        run_length = kind == "cycle" ? Float64(positive_integer(run, "cycles"; table_name = where_)) :
            kind == "breakthrough" ? positive_real(run, "duration", "s"; table_name = where_) : 1.0
        chunk_duration = kind == "breakthrough" ? positive_real(run, "chunk_duration", "s"; table_name = where_) : missing
        confirm_cycles = kind == "css" ? positive_integer(run, "confirm_cycles"; table_name = where_) : missing
        optional = (name::AbstractString) -> haskey(run, name) ? positive_real(run, name, "1"; table_name = where_) : missing
        ncells = positive_integer(run, "ncells"; table_name = where_)
        haskey(run, "script") == haskey(run, "config") ||
            throw(ArgumentError("[$where_] script and config are given together or not at all, got only $(haskey(run, "script") ? "script" : "config")"))
        files = map(("script", "config")) do name
            haskey(run, name) || return missing
            path = run[name]
            (path isa AbstractString && isfile(joinpath(repository, path))) ||
                throw(ArgumentError("[$where_] $name must name a file in $(repr(repository)), got $(repr(path))"))
            String(path)
        end
        (;
            kind, stem = String(stem), sets = String.(sets), x1_run_case(run, where_)..., ncells, length = run_length,
            chunk_duration, confirm_cycles, nonlinear_tolerance = optional("nonlinear_tolerance"),
            confirm_nonlinear_tolerance = optional("confirm_nonlinear_tolerance"), time_stepping(run; table_name = where_)...,
            script = files[1], config = files[2],
        )
    end
end

"""
    record_seconds(time::AbstractString, origin::Dates.DateTime) -> Float64

A UTC time in the provenance record format, in s after `origin`.
"""
function record_seconds(time::AbstractString, origin::Dates.DateTime)
    return Dates.value(Dates.DateTime(time, CO2CaptureAdsorptionModels.RECORD_TIME_FORMAT) - origin) / 1000
end

"""
    incomplete_outputs(directory::AbstractString) -> String

The CSV files of a run directory whose last line lacks a newline, as when the run was
stopped while appending (A2b W4), space-separated in name order; empty if there are none.
"""
function incomplete_outputs(directory::AbstractString)
    names = sort!(filter(name -> endswith(name, ".csv"), readdir(directory)))
    return join(filter(name -> read_output(joinpath(directory, name)).incomplete, names), ' ')
end

"""
    member_directory(root::AbstractString, recorded::AbstractString) -> String

A member's run directory as `batch.toml` recorded it, or, if the results were copied
from another machine, the directory of the same name in `root`.
"""
member_directory(root::AbstractString, recorded::AbstractString) =
    isdir(recorded) ? recorded : joinpath(root, basename(recorded))

"""
    workload(script::AbstractString, config::AbstractDict) -> NamedTuple

The kind of a member run (the script's name without `.jl`) and, for a cycle,
breakthrough or cost probe, its `ncells` and `max_dt` (s) from its config; `0` and `NaN`
for a profile.
"""
function workload(script::AbstractString, config::AbstractDict)
    kind = splitext(basename(script))[1]
    table = kind in ("cycle", "breakthrough") ? config["numerics"] :
        kind == "css_cost_probe" ? config["discretisation"] : nothing
    table === nothing && return (; kind, ncells = 0, max_dt = NaN)
    return (; kind, ncells = Int(table["ncells"]), max_dt = Float64(table["max_dt"]))
end

"""
    member_summary(root::AbstractString, member::AbstractDict, origin::Dates.DateTime, concurrency::Integer) -> NamedTuple

What a batch member cost, from its record in `batch.toml` and its run directory: spawn
and exit (s after `origin`), workload, load and build times (`load_timing.toml`), cold
time (first row of `timing.csv`, or the solve of `cost.csv`), warm times (later rows),
warm time per report step (median over the warm rows, or, for a single call, its time
less its compilation time, `warm_basis` saying which), for a cost probe the time of its
solve less its compilation time (`per_solve`) and, from its `cost.csv` per grid, the
grids solved (`newton_grids`) and the time, plain cycles and Newton iterations on the
last, the config's grid (`target_grid_s`, `target_grid_plain_cycles`,
`target_grid_newton_iterations`), total compilation time, peak resident
memory, the most states stored by one call (its ministeps) and the largest ratio of
ministeps to report steps over its calls (`step_ratio`). `outside_calls` is the time
from spawn to exit outside the timed calls or solve (Julia start-up, loading, building
and writing); `overhead` is the load, build and compilation time, or, for a run without
`load_timing.toml` such as the cost probe, `outside_calls` plus compilation.
`incomplete_output` names the CSV files whose last line lacks a newline
(`incomplete_outputs`); `finished` is whether the provenance holds an `end_time`. Values
that the run did not record are `missing`.
"""
function member_summary(root::AbstractString, member::AbstractDict, origin::Dates.DateTime, concurrency::Integer)
    spawn = record_seconds(member["spawn_time"], origin)
    exit = record_seconds(member["exit_time"], origin)
    base = (;
        label = member["label"], script = member["script"], concurrency, spawn, exit, wall = exit - spawn,
        exitcode = member["exitcode"], termsignal = member["termsignal"],
    )
    absent = (;
        directory = "", kind = splitext(basename(member["script"]))[1], ncells = 0, max_dt = NaN,
        julia_threads = 0, blas_threads = 0, config = Dict{String, Any}(), load = missing, build = missing,
        cold = missing, warm = Float64[], per_step = missing, per_solve = missing, warm_basis = "", compile = missing,
        maxrss = missing, total_memory = missing, stored_states = missing, step_ratio = missing,
        outside_calls = missing, overhead = missing, newton_grids = "", target_grid_s = missing,
        target_grid_plain_cycles = missing, target_grid_newton_iterations = missing, incomplete_output = "",
        finished = false,
    )
    haskey(member, "run_directory") || return merge(base, absent)
    directory = member_directory(root, member["run_directory"])
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
    execution = execution_settings(config)
    load = build = missing
    load_path = joinpath(directory, "load_timing.toml")
    if isfile(load_path)
        times = TOML.parsefile(load_path)
        load, build = times["loaded"] - times["script_start"], times["built"] - times["loaded"]
    end
    cold = per_step = per_solve = compile = stored_states = step_ratio = timed = missing
    target_grid_s = target_grid_plain_cycles = target_grid_newton_iterations = missing
    newton_grids = ""
    warm = Float64[]
    warm_basis = ""
    timing_path, cost_path = joinpath(directory, "timing.csv"), joinpath(directory, "cost.csv")
    if isfile(timing_path)
        columns = csv_columns(timing_path)
        wall, compiled = parse.(Float64, columns["wall_s"]), parse.(Float64, columns["compile_s"])
        report_steps, ministeps = parse.(Int, columns["report_steps"]), parse.(Int, columns["ministeps"])
        if !isempty(wall)
            cold, warm, compile, stored_states = wall[1], wall[2:end], sum(compiled), maximum(ministeps)
            step_ratio, timed = maximum(ministeps ./ report_steps), sum(wall)
            per_step, warm_basis = length(wall) > 1 ?
                (median_range(wall[2:end] ./ report_steps[2:end]).median, "warm calls") :
                ((wall[1] - compiled[1]) / report_steps[1], "one call less its compilation time")
        end
    elseif isfile(cost_path)
        columns = csv_columns(cost_path)
        if !isempty(columns["wall_s"])
            cold, compile = parse(Float64, only(columns["wall_s"])), parse(Float64, only(columns["compile_s"]))
            per_solve, timed, warm_basis = cold - compile, cold, "solve less its compilation time"
            # Per grid, the target grid last (experiments/css_cost_probe.jl, COST_HEADER).
            if haskey(columns, "grid_ncells")
                target = (name::AbstractString) -> last(split(only(columns[name])))
                newton_grids = only(columns["grid_ncells"])
                target_grid_s = parse(Float64, target("grid_s"))
                target_grid_plain_cycles = parse(Int, target("grid_plain_cycles"))
                target_grid_newton_iterations = parse(Int, target("grid_newton_iterations"))
            end
        end
    end
    outside_calls = timed === missing ? missing : base.wall - timed
    overhead = (load !== missing && build !== missing && compile !== missing) ? load + build + compile :
        (outside_calls !== missing && compile !== missing) ? outside_calls + compile : missing
    return merge(
        base,
        (;
            directory, workload(member["script"], config)..., execution..., config, load, build, cold, warm, per_step,
            per_solve, warm_basis, compile, maxrss = get(provenance, "maxrss_bytes", missing),
            total_memory = get(provenance, "total_memory_bytes", missing), stored_states, step_ratio, outside_calls,
            overhead, newton_grids, target_grid_s, target_grid_plain_cycles, target_grid_newton_iterations,
            incomplete_output = incomplete_outputs(directory), finished = haskey(provenance, "end_time"),
        ),
    )
end

"""
    completed_member(m::NamedTuple) -> Bool

Whether the batch member `m` (`member_summary`) ran to its end: exit code 0, no
terminating signal and an `end_time` in its provenance. Members that did not are left
out of the completions per hour (`throughput_rows`), the slowdown, the memory fit and
the X1 projection (`excluded_member_rows`).
"""
completed_member(m::NamedTuple) = m.exitcode == 0 && m.termsignal == 0 && m.finished

"""
    excluded_member_rows(batches::AbstractVector) -> Vector{Tuple}

One row per member of `batches` that did not complete (`completed_member`): batch,
label, concurrency, exit code, terminating signal, whether its provenance holds an
`end_time`, and the reasons, space-separated.
"""
function excluded_member_rows(batches::AbstractVector)
    rows = Tuple[]
    for batch in batches, m in batch.members
        completed_member(m) && continue
        reasons = String[]
        m.exitcode == 0 || push!(reasons, "exitcode=$(m.exitcode)")
        m.termsignal == 0 || push!(reasons, "termsignal=$(m.termsignal)")
        m.finished || push!(reasons, "no_end_time")
        push!(rows, (batch.id, m.label, m.concurrency, m.exitcode, m.termsignal, m.finished, join(reasons, ' ')))
    end
    return rows
end

"""
    x1_baseline(members::AbstractVector) -> Vector

The `members` that X1's warm cost and overhead are taken from: completed
(`completed_member`), at concurrency 1 and at X1's thread settings `X1_THREADS`, read
from each member's `[execution]`.
"""
x1_baseline(members::AbstractVector) = [
    m for m in members if m.concurrency == 1 && m.julia_threads == X1_THREADS.julia_threads &&
        m.blas_threads == X1_THREADS.blas_threads && completed_member(m)
]

"""
    load_batch(root::AbstractString, id::AbstractString) -> NamedTuple

Batch `id` in `root`: its `batch.toml` record and one `member_summary` per member, with
times in s after the batch's first spawn.
"""
function load_batch(root::AbstractString, id::AbstractString)
    record = TOML.parsefile(joinpath(root, id, "batch.toml"))
    members = record["members"]
    origin = minimum(Dates.DateTime(member["spawn_time"], CO2CaptureAdsorptionModels.RECORD_TIME_FORMAT) for member in members)
    return (; id, record, members = [member_summary(root, member, origin, member["concurrency"]) for member in members])
end

"""
    cell(value::Any) -> String

The text of one CSV cell: empty for `missing` or a NaN.
"""
cell(value::Any) = (value === missing || (value isa AbstractFloat && isnan(value))) ? "" : string(value)

"""
    csv_table(header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> String

Comma-separated text with the `header` line and one line per row (a tuple of cells).
"""
function csv_table(header::AbstractVector{<:AbstractString}, rows::AbstractVector)
    return csv_header(header) * join((join(cell.(row), ',') * "\n" for row in rows))
end

"""
    flagged(value::Union{Missing, Real}, values::AbstractVector) -> Bool

Whether `value` is above `RECOMPILATION_FACTOR` times the median of the non-missing
`values`.
"""
function flagged(value::Union{Missing, Real}, values::AbstractVector)
    present = collect(skipmissing(values))
    (value === missing || isempty(present)) && return false
    return value > RECOMPILATION_FACTOR * median_range(present).median
end

"""
    phase_workload(records::AbstractVector) -> String

The workload of a batch phase from its members' records in `batch.toml`: each distinct
script and config (paths relative to the repository) as `"<script> <config>"`, sorted
and separated by `"; "`. Thread settings are part of the config, so the same script and
config at other thread settings is another workload.
"""
phase_workload(records::AbstractVector) =
    join(sort!(unique(string(record["script"], ' ', record["config"]) for record in records)), "; ")

"""
    throughput_rows(batches::AbstractVector) -> Vector{Tuple}

One row per batch phase: batch, phase, workload (`phase_workload`), concurrency,
members, whether the batch failed, wall time (s) of all members, completions per hour
and busy-window completions per hour (empty with fewer members than slots), both
counting only the members that completed (`completed_member`), the number of those, and
the labels of the others, space-separated (they are named with their reasons in
`excluded_member_rows`).
"""
function throughput_rows(batches::AbstractVector)
    rows = Tuple[]
    for batch in batches, phase in sort!(unique(member["phase"] for member in batch.record["members"]))
        records = [member for member in batch.record["members"] if member["phase"] == phase]
        members = [summary for (summary, member) in zip(batch.members, batch.record["members"]) if member["phase"] == phase]
        c = first(members).concurrency
        spawns, exits = [m.spawn for m in members], [m.exit for m in members]
        completed = [completed_member(m) for m in members]
        busy = length(members) >= c ? busy_completions_per_hour(spawns, exits, c; completed) : missing
        push!(
            rows,
            (
                batch.id, phase, phase_workload(records), c, length(members), batch.record["failed"],
                maximum(exits) - minimum(spawns), completions_per_hour(spawns, exits; completed), busy,
                count(completed), join((m.label for m in members if !completed_member(m)), ' '),
            ),
        )
    end
    return rows
end

"""
    throughput_by_workload(rows::AbstractVector) -> Vector{Tuple}

The median and range of the `throughput_rows` of each workload at each concurrency, never
across workloads (A2b W13: median and range over repetitions): one row per workload and
concurrency, in that order, with the number of phases, how many of them belong to a
failed batch, and the median, smallest and largest completions per hour and busy-window
completions per hour (empty if no phase had a busy window).
"""
function throughput_by_workload(rows::AbstractVector)
    groups = sort!(unique((row[3], row[4]) for row in rows))
    return map(groups) do (workload, c)
        group = [row for row in rows if row[3] == workload && row[4] == c]
        rates = median_range([row[8] for row in group])
        busy = [row[9] for row in group if row[9] !== missing]
        spread = isempty(busy) ? (; median = missing, min = missing, max = missing) : median_range(busy)
        (workload, c, length(group), count(row -> row[6], group), rates..., spread...)
    end
end

"""
    x1_schedule(run::NamedTuple, p::Haghpanah2013Parameters) -> NamedTuple

The schedule of an X1 `run` with the stated inputs `p` of its own case (`run.parameters`
of `x1_run_settings`), from the one Mocca builds for it (`Mocca.cycle_schedule`):
`report_steps`, the report steps of its largest call, the ones that set its memory;
`calls`, its calls (one per cycle; one per chunk of a breakthrough, cut by
`chunk_ranges` at its `chunk_duration`; for the Newton route, the solve and its 2C
confirmation cycles, C = `confirm_cycles` on Newton's own steps and C on the scheduled
steps); and `total_report_steps`, the report steps of all its calls taken per report step
(`x1_warm_time`): for the Newton route those of its 2C confirmation cycles, counted on the
schedule, since the solve's cost is taken per solve. The cycles of the question 14 (b)
fallback are not counted.
"""
function x1_schedule(run::NamedTuple, p::Haghpanah2013Parameters)
    (; ncells, max_dt, first_dt, keep_step_pattern) = run
    process = run.kind == "breakthrough" ?
        breakthrough_process(p; ncells, duration = run.length, max_dt, first_dt, keep_step_pattern) :
        cycle_process(p; ncells, max_dt, first_dt, keep_step_pattern)
    dt = Mocca.cycle_schedule(process)[2]
    if run.kind == "breakthrough"
        chunks = chunk_ranges(dt, run.chunk_duration)
        return (; report_steps = maximum(length, chunks), calls = length(chunks), total_report_steps = length(dt))
    end
    if run.kind == "css"
        confirmations = 2 * run.confirm_cycles
        return (; report_steps = length(dt), calls = 1 + confirmations, total_report_steps = confirmations * length(dt))
    end
    calls = Int(run.length)
    return (; report_steps = length(dt), calls, total_report_steps = length(dt) * calls)
end

"""
    measured_members(run::NamedTuple, members::AbstractVector) -> Vector

The `members` that measured the kind of X1 `run` (`MEASURED_BY`) at its `max_dt`.
"""
measured_members(run::NamedTuple, members::AbstractVector) =
    [m for m in members if m.kind == MEASURED_BY[run.kind] && m.max_dt == run.max_dt]

"""
    grid_medians(run::NamedTuple, members::AbstractVector, value::Function) -> Dict

Per measured grid (`ncells`), the median of `value(m)` over the `members` that measured
the X1 `run` (`measured_members`) and recorded it.
"""
function grid_medians(run::NamedTuple, members::AbstractVector, value::Function)
    matching = [m for m in measured_members(run, members) if value(m) !== missing]
    return Dict(n => median_range([value(m) for m in matching if m.ncells == n]).median for n in unique(m.ncells for m in matching))
end

"""
    grid_value(run::NamedTuple, members::AbstractVector, value::Function) -> NamedTuple{(:value, :basis)}

`value(m)` for the X1 `run` from the `members` that measured it (`measured_members`) and
recorded it: the median over those at the run's `ncells`, `"measured"`; else linear in
`ncells` between the nearest measured grids below and above, `"interpolated"`; else
`missing`, `"not measured"`.
"""
function grid_value(run::NamedTuple, members::AbstractVector, value::Function)
    by_grid = grid_medians(run, members, value)
    haskey(by_grid, run.ncells) && return (; value = by_grid[run.ncells], basis = "measured")
    below = [n for n in keys(by_grid) if n < run.ncells]
    above = [n for n in keys(by_grid) if n > run.ncells]
    (isempty(below) || isempty(above)) && return (; value = missing, basis = "not measured")
    n₁, n₂ = maximum(below), minimum(above)
    interpolated = by_grid[n₁] + (by_grid[n₂] - by_grid[n₁]) * (run.ncells - n₁) / (n₂ - n₁)
    return (; value = interpolated, basis = "interpolated")
end

"""
    warm_cost(run::NamedTuple, members::AbstractVector) -> NamedTuple{(:per_unit, :unit, :basis)}

The warm cost of an X1 `run` from `members` (at concurrency 1), by `grid_value`: for a
cycle or breakthrough the time per report step (s), from the cycle or breakthrough runs
of the same `max_dt`; for a Newton-route run (`"css"`) the time of one solve less its
compilation (s), from the cost probes (K1, K3N) of the same `max_dt`, whose solve at a
grid above 40 cells includes Mocca's coarser grids, as the run's would. `unit` names
which. This is the cost at the run's own `max_dt` within the measured grids only;
`x1_warm_time` scales costs across N and `max_dt` (`scaled_value`) and adds the Newton
route's confirmation cycles.
"""
function warm_cost(run::NamedTuple, members::AbstractVector)
    css = run.kind == "css"
    (; value, basis) = grid_value(run, members, css ? (m -> m.per_solve) : (m -> m.per_step))
    return (; per_unit = value, unit = css ? "solve" : "report step", basis)
end

"""
    cost_value(run::NamedTuple, members::AbstractVector, value::Function) -> NamedTuple{(:value, :basis)}

A cost `value(m)` (s per report step or per solve) for the X1 `run` at its `max_dt`:
`grid_value` within the measured grids; outside them, with at least two measured grids,
the least-squares line a + bN through the grid medians (`grid_medians`,
`least_squares_line`) at the run's N, with the basis `"scaled in N: a + bN least squares
over N = <grids>"` (X1 plan, M8). A line that falls with N (b < 0), which a cost cannot
do, or that is zero or less at the run's N gives no cost (M17): `missing`, with a basis
starting `"not measured"` that names each of those reasons that holds. With fewer than
two grids, `grid_value`'s `"not measured"`.
"""
function cost_value(run::NamedTuple, members::AbstractVector, value::Function)
    own = grid_value(run, members, value)
    own.value === missing || return own
    by_grid = grid_medians(run, members, value)
    length(by_grid) >= 2 || return own
    grids = sort!(collect(keys(by_grid)))
    line = least_squares_line(grids, [by_grid[n] for n in grids])
    fitted = line.intercept + line.slope * run.ncells
    over = "a + bN least squares over N = $(join(grids, ' '))"
    reasons = String[]
    line.slope < 0 && push!(reasons, "the cost falls with N in the measured grids (b < 0)")
    fitted > 0 || push!(reasons, "the line is not positive at N = $(run.ncells)")
    isempty(reasons) || return (; value = missing, basis = "not measured: the $over: $(join(reasons, "; "))")
    return (; value = fitted, basis = "scaled in N: $over")
end

"""
    scaled_value(run::NamedTuple, members::AbstractVector, value::Function, ratio::Function) -> NamedTuple{(:value, :basis)}

A cost `value(m)` for the X1 `run` from the `members` that measured its kind
(`MEASURED_BY`), by `cost_value` at the run's `max_dt` (measured, interpolated, or scaled
in N by the line a + bN, M8); if that gives none (also where M17 rejects the line, M20),
scaled from the nearest other `max_dt`
d at which `cost_value` gives one (nearest by |log(d / max_dt)|, the larger d on a tie)
as that value × `ratio(d)`, with the basis `"scaled from max_dt = <d> s (<its basis>
there)"` (X1 plan, question 15 (b): across `max_dt` by the number of report steps).
"""
function scaled_value(run::NamedTuple, members::AbstractVector, value::Function, ratio::Function)
    own = cost_value(run, members, value)
    own.value === missing || return own
    others = unique(m.max_dt for m in members if m.kind == MEASURED_BY[run.kind] && m.max_dt != run.max_dt && value(m) !== missing)
    for d in sort!(others; by = d -> (abs(log(d / run.max_dt)), -d))
        at = cost_value(merge(run, (; max_dt = d)), members, value)
        at.value === missing && continue
        return (; value = at.value * ratio(d), basis = "scaled from max_dt = $d s ($(at.basis) there)")
    end
    return own
end

"""
    cycle_report_steps(run::NamedTuple, max_dt::Real) -> Int

The report steps of one cycle of the X1 `run`'s case (`run.parameters`) at its `ncells`
and `keep_step_pattern` with the time step `max_dt` (s), and `first_dt` in the same
proportion to `max_dt` as the run's (`Mocca.cycle_schedule`).
"""
function cycle_report_steps(run::NamedTuple, max_dt::Real)
    (; ncells, keep_step_pattern) = run
    process = cycle_process(run.parameters; ncells, max_dt, first_dt = run.first_dt * max_dt / run.max_dt, keep_step_pattern)
    return length(Mocca.cycle_schedule(process)[2])
end

"""
    x1_warm_time(run::NamedTuple, schedule::NamedTuple, members::AbstractVector) -> NamedTuple

The warm time of an X1 `run` of `schedule` (`x1_schedule`) from `members` (at concurrency
1), each cost by `scaled_value`. A cycle or breakthrough: the time per report step (s) of
the runs of its kind (`cost`, `unit` "report step", `basis`) × its `total_report_steps`.
A Newton-route run (`"css"`): the time of one solve (s) of the cost probes (`cost`, `unit`
"solve", `basis`), scaled across `max_dt` by the report steps of one cycle of the run at
its `max_dt` over those at the probes' (`cycle_report_steps`), plus the time per report
step (s) of the plain cycles (`confirm_cost`, `confirm_basis`) × the `total_report_steps`
of its confirmation cycles; `missing` if either is not measured. `scaled` says whether
any part was scaled; `not_counted` names what is left out (`FALLBACK_NOT_COUNTED_TEXT`
for the Newton route, otherwise empty). `warm` is `missing` where a cost is.
"""
function x1_warm_time(run::NamedTuple, schedule::NamedTuple, members::AbstractVector)
    per_step = (m::NamedTuple) -> m.per_step
    unchanged = (d::Real) -> 1
    if run.kind == "css"
        solve = scaled_value(run, members, (m::NamedTuple) -> m.per_solve, d -> schedule.report_steps / cycle_report_steps(run, d))
        confirm = scaled_value(merge(run, (; kind = "cycle")), members, per_step, unchanged)
        warm = (solve.value === missing || confirm.value === missing) ? missing :
            solve.value + confirm.value * schedule.total_report_steps
        return (;
            cost = solve.value, unit = "solve", basis = solve.basis, confirm_cost = confirm.value,
            confirm_basis = confirm.basis, warm, scaled = startswith(solve.basis, "scaled") || startswith(confirm.basis, "scaled"),
            not_counted = FALLBACK_NOT_COUNTED_TEXT,
        )
    end
    step = scaled_value(run, members, per_step, unchanged)
    return (;
        cost = step.value, unit = "report step", basis = step.basis, confirm_cost = missing, confirm_basis = "",
        warm = step.value === missing ? missing : step.value * schedule.total_report_steps,
        scaled = startswith(step.basis, "scaled"), not_counted = "",
    )
end

"""
    run_memory(run::NamedTuple, schedule::NamedTuple, fit::Union{Missing, NamedTuple}, members::AbstractVector) -> NamedTuple

The memory an X1 `run` of `schedule` (`x1_schedule`) needs (bytes) and how it was found.
For a cycle or breakthrough, the line `fit` of `maxrss_fit` at its stored states per
call: the report steps of its largest call times the ratio of ministeps to report steps
of the runs that measured it (`grid_value` of `step_ratio`), since every ministep's
state is kept; if no run measured the ratio, the report steps alone, a lower bound on
the states, so that the concurrency limit it gives is an upper bound. For a
Newton-route run, whose memory does not follow the states of plain calls (one LU and one
Jacobian per ministep), the maxrss of the cost probes by `grid_value`, `missing` if none
was measured. Without a fit (`fit` is `missing`, the fit not measured), a cycle or
breakthrough has no measured need: `need` is `missing` and `basis` starts "maxrss fit not
measured". Returns `need` (bytes), `states` (per call, or `missing`) and `basis`.
"""
function run_memory(run::NamedTuple, schedule::NamedTuple, fit::Union{Missing, NamedTuple}, members::AbstractVector)
    if run.kind == "css"
        (; value, basis) = grid_value(run, members, m -> m.maxrss)
        return (; need = value, states = missing, basis = "maxrss of the cost probes, $basis")
    end
    ratio = grid_value(run, members, m -> m.step_ratio)
    states, basis = ratio.value === missing ?
        (schedule.report_steps, "report steps per call, a lower bound on states: the limit is an upper bound") :
        (schedule.report_steps * ratio.value, "report steps per call × ministeps per report step, $(ratio.basis)")
    fit === missing && return (; need = missing, states, basis = "maxrss fit not measured; stored states from $basis")
    return (; need = fit.intercept + fit.slope * states, states, basis = "maxrss fit at $basis")
end

"""
    fit_basis_text(memory_batches::Integer, distinct_states::Integer) -> String

Whether the maxrss fit was made from `memory_batches` batches whose completed members
stored `distinct_states` distinct numbers of states: "measured", or "not measured" with
the reason, since the fit needs at least two distinct counts (A2b plan, question 7).
"""
function fit_basis_text(memory_batches::Integer, distinct_states::Integer)
    memory_batches == 0 && return "not measured: memory_batches is empty"
    distinct_states < 2 && return "not measured: distinct stored-state counts of the completed members of " *
        "memory_batches: $distinct_states; the fit needs at least two"
    return "measured"
end

"""
    slowdowns(batches::AbstractVector) -> Dict{Int, Float64}

The slowdown at each concurrency c of `batches` (one workload at several concurrencies):
the median over the batches at c of their median time from spawn to exit of the members
that completed (`completed_member`), over the same at c = 1 (1). A concurrency at which
no member completed has no slowdown. Throws if no member completed at c = 1.
"""
function slowdowns(batches::AbstractVector)
    times = Dict{Int, Vector{Float64}}()
    for batch in batches
        completed = filter(completed_member, batch.members)
        for c in unique(m.concurrency for m in completed)
            push!(get!(times, c, Float64[]), median_range([m.wall for m in completed if m.concurrency == c]).median)
        end
    end
    haskey(times, 1) || throw(ArgumentError("[report] slowdown_batches has no completed member at concurrency 1"))
    reference = median_range(times[1]).median
    return Dict(c => median_range(t).median / reference for (c, t) in times)
end

"""
    output_sha256_rows(members::AbstractVector) -> Vector{Tuple}

SHA-256 of the CSV outputs of cycle and breakthrough members, other than
`COST_OUTPUTS`, grouped by script and config without its `[execution]` table, so that
replicates and thread settings of one workload are compared: one row per member and
file with the group, file, batch member, concurrency, thread settings, hash and whether
the group's hashes of that file are identical.
"""
function output_sha256_rows(members::AbstractVector)
    groups = Dict{String, Vector{Any}}()
    for m in members
        (m.kind in ("cycle", "breakthrough") && !isempty(m.directory)) || continue
        key = m.script * "\n" * sprint(io -> TOML.print(io, filter(entry -> entry.first != "execution", m.config); sorted = true))
        push!(get!(groups, key, Any[]), m)
    end
    rows = Tuple[]
    for (g, key) in enumerate(sort!(collect(keys(groups))))
        group = groups[key]
        files = sort!(unique(name for m in group for name in readdir(m.directory) if endswith(name, ".csv") && !(name in COST_OUTPUTS)))
        for file in files
            hashes = [isfile(joinpath(m.directory, file)) ? bytes2hex(open(sha256, joinpath(m.directory, file))) : "" for m in group]
            identical = allequal(hashes)
            for (m, hash) in zip(group, hashes)
                push!(rows, (g, file, m.label, basename(m.directory), m.concurrency, m.julia_threads, m.blas_threads, hash, identical))
            end
        end
    end
    return rows
end

"""
    limit_basis_text(runs::Integer, not_measured::AbstractVector{<:Integer}) -> String

What the memory-limited concurrency of `runs` X1 runs rests on, when the runs numbered
`not_measured` have no measured memory need: all of them, the others with those
excluded and named as not measured, or none.
"""
function limit_basis_text(runs::Integer, not_measured::AbstractVector{<:Integer})
    isempty(not_measured) && return "all X1 runs"
    length(not_measured) == runs && return "not measured: no X1 run has a measured memory need"
    return "excludes X1 runs $(join(not_measured, ' ')): memory not measured"
end

"""
    makespan_basis_text(c::Integer, slowdown_measured::Bool, time_not_measured::AbstractVector{<:Integer}, time_scaled::AbstractVector{<:Integer} = Int[]) -> String

What the X1 makespan at concurrency `c` rests on: all X1 runs, naming those numbered
`time_scaled` whose time is scaled (question 15 (b)) if there are any, or "not measured"
with everything that is missing named, the slowdown at `c` if `slowdown_measured` is
false and the X1 runs numbered `time_not_measured`, which have no time, if there are any.
"""
function makespan_basis_text(
        c::Integer, slowdown_measured::Bool, time_not_measured::AbstractVector{<:Integer},
        time_scaled::AbstractVector{<:Integer} = Int[],
    )
    missing_parts = String[]
    slowdown_measured || push!(missing_parts, "no slowdown at concurrency $c")
    isempty(time_not_measured) || push!(missing_parts, "no time for X1 runs $(join(time_not_measured, ' '))")
    isempty(missing_parts) || return "not measured: " * join(missing_parts, "; ")
    return isempty(time_scaled) ? "all X1 runs" : "all X1 runs; scaled: X1 runs $(join(time_scaled, ' '))"
end

"""
    batch_concurrency(runs::AbstractVector, run_limits::AbstractVector) -> NamedTuple{(:concurrency, :limiting, :basis)}

The memory limit on the concurrency of the X1 batches (X1 plan, M4 and M18 (1)): the
memory-limited concurrency of the cycle and breakthrough `runs`, the smallest of their
`run_limits` (the most runs of each that fit in memory, `missing` where its need is not
measured), with the number of the first run that sets it (`limiting`) and its `basis`.
Newton-route runs do not set it: those that do not fit at the batch concurrency run
alone (`x1_set_batches`). `concurrency` and `limiting` are `missing` if no cycle or
breakthrough run has a measured need. The batch concurrency is the smaller of this and
the concurrency of highest measured throughput (`capped_concurrency`).
"""
function batch_concurrency(runs::AbstractVector, run_limits::AbstractVector)
    plain = [k for k in eachindex(runs, run_limits) if runs[k].kind != "css"]
    measured = [k for k in plain if run_limits[k] !== missing]
    isempty(measured) && return (;
        concurrency = missing, limiting = missing, basis = "not measured: no cycle or breakthrough X1 run has a measured memory need",
    )
    limiting = measured[argmin([run_limits[k] for k in measured])]
    not_measured = setdiff(plain, measured)
    basis = "cycle and breakthrough X1 runs" *
        (isempty(not_measured) ? "" : "; excludes X1 runs $(join(not_measured, ' ')): memory not measured")
    return (; concurrency = run_limits[limiting], limiting, basis)
end

"""
    throughput_concurrency(by_workload::AbstractVector) -> NamedTuple{(:concurrency, :basis)}

The concurrency of highest measured throughput (X1 plan, M18, read as in M20) from the rows of
`throughput_by_workload` (`throughput_by_concurrency.csv`): for each workload measured at
two or more concurrencies, the concurrency of its highest median completions per hour
(the smaller on a tie); workloads are not compared with each other, and the smallest of
their concurrencies is taken. A workload measured at one concurrency says nothing about
the best one and is not used. `concurrency` is `missing`, and `basis` starts "not
measured", if no workload was measured at two or more concurrencies.
"""
function throughput_concurrency(by_workload::AbstractVector)
    workloads = unique(row[1] for row in by_workload)
    groups = [[row for row in by_workload if row[1] == w] for w in workloads]
    filter!(group -> length(unique(row[2] for row in group)) >= 2, groups)
    isempty(groups) && return (;
        concurrency = missing, basis = "not measured: no workload has completions per hour at two or more concurrencies",
    )
    best = [group[argmax([(row[5], -row[2]) for row in group])][2] for group in groups]
    return (;
        concurrency = minimum(best),
        basis = "highest median completions per hour (throughput_by_concurrency.csv): the smallest over the " *
            "$(length(groups)) workloads with two or more concurrencies of each one's best ($(join(best, ' ')))",
    )
end

"""
    capped_concurrency(memory::NamedTuple, best::NamedTuple) -> NamedTuple

The concurrency of the X1 batches (X1 plan, M4 and M18): the smaller of the memory-limited
concurrency `memory` (`batch_concurrency`) and the concurrency of highest measured
throughput `best` (`throughput_concurrency`). Returns `concurrency`, `limiting` (the run
that sets the memory limit), `memory_concurrency`, `throughput_concurrency`, `bound`
("memory", "throughput" or "memory and throughput") and `basis`. If either is not
measured, so is `concurrency` (`missing`), and `basis` starts "not measured" and names
what is missing.
"""
function capped_concurrency(memory::NamedTuple, best::NamedTuple)
    m, t = memory.concurrency, best.concurrency
    missing_parts = String[]
    m === missing && push!(missing_parts, "no memory-limited concurrency ($(memory.basis))")
    t === missing && push!(missing_parts, "no concurrency of highest measured throughput ($(best.basis))")
    base = (; limiting = memory.limiting, memory_concurrency = m, throughput_concurrency = t)
    isempty(missing_parts) || return (; base..., concurrency = missing, bound = "", basis = "not measured: " * join(missing_parts, "; "))
    bound = m < t ? "memory" : m > t ? "throughput" : "memory and throughput"
    basis = "the smaller of the memory-limited concurrency $m ($(memory.basis); set by X1 run $(memory.limiting)) " *
        "and the concurrency of highest measured throughput $t ($(best.basis))"
    return (; base..., concurrency = min(m, t), bound, basis)
end

"""
    batch_order(run::NamedTuple) -> Tuple

The sort key of an X1 run in a batch phase, longest first: `BATCH_KIND_ORDER`, then N
descending, `max_dt` ascending, nonlinear tolerance ascending (undecided last) and stem.
"""
batch_order(run::NamedTuple) =
    (BATCH_KIND_ORDER[run.kind], -run.ncells, run.max_dt, coalesce(run.nonlinear_tolerance, Inf), run.stem)

"""
    x1_set_batches(runs::AbstractVector, run_limits::AbstractVector, c::Union{Missing, Integer}) -> Vector{NamedTuple}

The X1 batch of each set named in the `runs`' `sets`, in the order the sets first appear
(X1 plan, M4). A set's batch holds its own runs, those it is the first set of; the others
are run by the batch of their first set, and a run of no set is in no batch. With the concurrency `c` (`capped_concurrency`)
and each run's memory-limited concurrency in `run_limits`: `runs`, the run numbers run
at c, every cycle and breakthrough and the Newton-route runs that fit at c; `runs_alone`,
the Newton-route runs run one at a time, in a concurrency-1 phase after them, since they
do not fit at c or have no measured need; `runs_excluded`, the Newton-route runs that do
not fit even alone, left out and named. Each list is in `batch_order`. The batch is not
written, with `reason` saying why (empty if it is), when c is not measured or below 1,
when one of the set's own runs has no committed config (`stems_without_config`), or when
no run is left.
"""
function x1_set_batches(runs::AbstractVector, run_limits::AbstractVector, c::Union{Missing, Integer})
    names = unique(set for run in runs for set in run.sets)
    return map(names) do name
        own = sort!([k for k in eachindex(runs) if !isempty(runs[k].sets) && first(runs[k].sets) == name]; by = k -> batch_order(runs[k]))
        without_config = [runs[k].stem for k in own if runs[k].config === missing]
        empty = (; set = name, runs = Int[], runs_alone = Int[], runs_excluded = Int[], stems_without_config = without_config)
        (c === missing || c < 1) && return (; empty..., reason = "not written: no batch concurrency of at least 1; see concurrency_basis")
        isempty(without_config) || return (; empty..., reason = "not written: run configs not written")
        fits = (k::Integer) -> runs[k].kind != "css" || (run_limits[k] !== missing && run_limits[k] >= c)
        excluded = [k for k in own if runs[k].kind == "css" && run_limits[k] !== missing && run_limits[k] < 1]
        at_c = filter(fits, own)
        alone = setdiff(own, at_c, excluded)
        reason = isempty(at_c) && isempty(alone) ? "not written: no run of its own fits in memory" : ""
        return (; set = name, runs = at_c, runs_alone = alone, runs_excluded = excluded, stems_without_config = without_config, reason)
    end
end

"""
    x1_batch_text(plan::NamedTuple, runs::AbstractVector, c::Integer, limits::NamedTuple, seed::Integer) -> String

The batch config of one X1 set, `plan` (an element of `x1_set_batches`), for
experiments/launch.jl: `seed`, `prepare = true`, a phase at concurrency `c` with the runs
of `plan.runs` and a phase at concurrency 1 with those of `plan.runs_alone`, each phase
written only if it has a run, every member its run's `script` and `config` with one
replicate. Comment lines name the set, c and its basis from `limits` (`capped_concurrency`)
(or, if no run fits at c, that the runs go one at a time) and the runs alone and left out.
"""
function x1_batch_text(plan::NamedTuple, runs::AbstractVector, c::Integer, limits::NamedTuple, seed::Integer)
    member = (k::Integer) -> Dict{String, Any}("script" => runs[k].script, "config" => runs[k].config, "replicates" => 1)
    phases = [
        Dict{String, Any}("concurrency" => concurrency, "members" => member.(ks))
            for (concurrency, ks) in ((c, plan.runs), (1, plan.runs_alone)) if !isempty(ks)
    ]
    stems = (ks::AbstractVector) -> join((runs[k].stem for k in ks), ' ')
    at_once = isempty(plan.runs) ? "no run fits at $c; one at a time" : "$c at once"
    header = "# X1 set $(plan.set): $at_once (x1_batches.csv: $(limits.basis)), written by " *
        "experiments/throughput_report.jl (X1 plan, M4 and M18).\n"
    isempty(plan.runs_alone) ||
        (header *= "# Then one at a time: Newton-route runs that do not fit at $c or have no measured memory need: $(stems(plan.runs_alone)).\n")
    isempty(plan.runs_excluded) ||
        (header *= "# Left out: Newton-route runs that do not fit in memory even alone: $(stems(plan.runs_excluded)).\n")
    header *= "# Run from the repository root: julia --project experiments/launch.jl <the path of this file in the report's run directory>\n"
    batch = Dict{String, Any}("seed" => seed, "prepare" => true, "phases" => phases)
    return header * sprint(io -> TOML.print(io, batch; sorted = true))
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Write the throughput report of the config at `config_path` (`seed`; `[execution]`;
`[report]` and the X1 runs, see `report_settings`) from the batches in `root` into a
new run directory, and return it. Outputs (times in s, memory in bytes):
- `throughput.csv`: per batch phase, its workload and completions per hour over the
  phase's wall time and over its busy window, counting only the members that completed
  (`completed_member`), with their number and the labels of the others
  (`throughput_rows`);
- `throughput_by_concurrency.csv`: their median and range over the phases of each
  workload at each c, never across workloads, with the number of those phases that
  belong to a failed batch (`throughput_by_workload`);
- `excluded_members.csv`: the members that did not complete (`completed_member`), with
  the reasons; they are left out of the completions per hour, the slowdown, the memory
  fit and the X1 projection
  (`excluded_member_rows`);
- `members.csv`: per member, load, build, cold and warm times, warm time per report
  step or per solve, for a cost probe the grids it solved and the time and counts on the
  target grid, compilation time, the time outside the timed calls, the overhead
  (load and compilation) and its fraction of the time from spawn to exit, maxrss and
  stored states, the flags of load, compilation and overhead above twice the batch
  median, the CSV outputs whose last line is incomplete and whether the provenance holds
  an `end_time` (`member_summary`);
- `memory.csv` and `limited_batch.toml`: the maxrss fit of the members of
  `memory_batches`, and the largest concurrency at which every X1 run fits in
  `memory_fraction` of the memory their machine recorded, set by the X1 run that needs
  the most (`run_memory`), written into `limited_batch` with 3c members per phase
  (`memory_limited_batch`), if c is at least 1. X1 runs whose memory no member measured
  are named in `x1_runs_memory_not_measured` and excluded from the limit, which
  `limit_basis` states (`limit_basis_text`), as does a comment line in
  `limited_batch.toml`. With no memory batch, or fewer than two distinct stored-state
  counts among their completed members, the fit is not made and `fit_basis` says "not
  measured" with the reason (`fit_basis_text`): the cycle and breakthrough X1 runs then
  have no measured need, and without a completed member in `memory_batches` the total
  memory and so the limit are not measured either (`NO_TOTAL_MEMORY_TEXT`);
- `output_sha256.csv`: `output_sha256_rows` over all members;
- `x1_projection.csv` and `x1_makespan.csv`: each X1 run (stem, sets, case), scheduled
  from its own case (`x1_schedule`), and its time at concurrency 1 (the overhead of the
  measured members of its kind, the median over them, plus its warm time: per report
  step × its report steps, or, for the Newton route, per solve plus per report step of
  the plain cycles × the report steps of its confirmation cycles, the question 14 (b)
  fallback cycles not counted; costs outside the measured grids fitted as a + bN (not
  measured where the line falls with N or is not positive at the run's N, M17), and
  costs not measured at its `max_dt` scaled by its report steps, both labelled "scaled";
  `x1_warm_time`), both from the
  completed members at concurrency 1 and X1's thread settings only (`x1_baseline`,
  stated in the column `members`), its memory and
  memory-limited concurrency with their basis (`run_memory`), and at each candidate c
  that `slowdown_batches` measured, the longest-first makespan of all X1 runs on c slots
  with every time × the slowdown at c, and whether c is within the memory limit, with
  that limit's basis. Where any X1 run has no measured time, or c no slowdown, the
  makespan is empty and `makespan_basis` says "not measured" and names what is missing:
  the slowdown, the X1 runs without a time, or both; otherwise it names the X1 runs
  whose time is scaled (`makespan_basis_text`).
- `x1_batches.csv` and `x1_<set>.toml`: one batch config per X1 set for
  experiments/launch.jl (X1 plan, M4; `x1_batch_text`), launched from the repository root
  with the path of the batch in this run directory:
  the set's own runs whose configs are committed, at the smaller of the memory-limited
  concurrency of the cycle and breakthrough runs (`batch_concurrency`, which, unlike
  memory.csv's limit, Newton-route runs do not set) and the concurrency of highest
  measured throughput in `throughput_by_concurrency.csv` (`throughput_concurrency`;
  `capped_concurrency`, M18), and in a concurrency-1 phase the Newton-route runs that
  do not fit at it or have no measured need; those that do not fit even alone are left
  out (`x1_set_batches`). `x1_batches.csv` names per set the batch written, the
  concurrency, the run that sets the memory limit, the memory limit, the concurrency of
  highest throughput, which of them binds, and the basis, the runs of each phase, those
  left out, the stems without a committed config, and why a batch was not written.
The fit comes from the grid of `memory_batches` and is applied, labelled as such, to
every X1 run of a cycle or breakthrough at its stored states per call.
"""
function main(
        config_path::AbstractString;
        root::AbstractString = results_root(), repository::AbstractString = package_root(),
    )
    config = TOML.parsefile(config_path)
    settings = report_settings(config, root, repository)
    apply_execution(config)
    batches = [load_batch(root, id) for id in settings.batches]
    schedules = [x1_schedule(run, run.parameters) for run in settings.x1_runs]
    run = start_run("throughput_report", config_path; root, repository, purpose = "benchmark report, not a model result")

    throughput = throughput_rows(batches)
    by_concurrency = throughput_by_workload(throughput)
    write_output(
        run, "throughput.csv",
        csv_table(
            [
                "batch", "phase", "workload", "concurrency", "members", "batch_failed", "wall_s", "completions_per_hour",
                "busy_completions_per_hour", "completed_members", "excluded_members",
            ],
            throughput,
        ),
    )
    write_output(
        run, "throughput_by_concurrency.csv",
        csv_table(
            [
                "workload", "concurrency", "phases", "phases_of_failed_batches", "completions_per_hour_median",
                "completions_per_hour_min", "completions_per_hour_max", "busy_completions_per_hour_median",
                "busy_completions_per_hour_min", "busy_completions_per_hour_max",
            ],
            by_concurrency,
        ),
    )
    write_output(
        run, "excluded_members.csv",
        csv_table(
            ["batch", "label", "concurrency", "exitcode", "termsignal", "end_time_recorded", "reasons"],
            excluded_member_rows(batches),
        ),
    )

    member_rows = Tuple[]
    for batch in batches, m in batch.members
        warm = isempty(m.warm) ? (; median = missing, min = missing, max = missing) : median_range(m.warm)
        overhead_fraction = m.overhead === missing ? missing : m.overhead / m.wall
        push!(
            member_rows,
            (
                batch.id, m.label, m.script, m.kind, m.ncells, m.max_dt, m.concurrency, m.julia_threads, m.blas_threads,
                m.exitcode, m.termsignal, m.wall, m.load, m.build, m.cold, warm..., m.per_step, m.per_solve,
                m.warm_basis, m.newton_grids, m.target_grid_s, m.target_grid_plain_cycles, m.target_grid_newton_iterations,
                m.compile, m.outside_calls, m.overhead, overhead_fraction, m.maxrss, m.stored_states,
                flagged(m.load, [x.load for x in batch.members]), flagged(m.compile, [x.compile for x in batch.members]),
                flagged(m.overhead, [x.overhead for x in batch.members]), m.incomplete_output, m.finished,
                m.directory,
            ),
        )
    end
    write_output(
        run, "members.csv",
        csv_table(
            [
                "batch", "label", "script", "kind", "ncells", "max_dt_s", "concurrency", "julia_threads", "blas_threads",
                "exitcode", "termsignal", "spawn_to_exit_s", "load_s", "build_s", "cold_s", "warm_median_s", "warm_min_s",
                "warm_max_s", "warm_per_report_step_s", "warm_per_solve_s", "warm_basis", "newton_grids",
                "target_grid_s", "target_grid_plain_cycles", "target_grid_newton_iterations", "compile_s",
                "outside_calls_s", "overhead_s", "overhead_fraction", "maxrss_bytes", "stored_states",
                "load_above_twice_median", "compile_above_twice_median", "overhead_above_twice_median",
                "incomplete_output", "end_time_recorded", "run_directory",
            ],
            member_rows,
        ),
    )

    memory_completed = [
        m for batch in batches if batch.id in settings.memory_batches for m in batch.members if completed_member(m)
    ]
    # Cost probes complete without stored states: they count towards the total memory,
    # not the fit. A completed member always has maxrss (`finish_run`).
    memory_members = filter(m -> m.maxrss !== missing && m.stored_states !== missing, memory_completed)
    states = [m.stored_states for m in memory_members]
    fit_basis = fit_basis_text(length(settings.memory_batches), length(unique(states)))
    fit = fit_basis == "measured" ? maxrss_fit(states, [m.maxrss for m in memory_members]) : missing
    total_memory = unique(m.total_memory for m in memory_completed)
    length(total_memory) <= 1 ||
        throw(ArgumentError("the members of memory_batches recorded different total memory $(repr(total_memory)) bytes"))
    total_memory = isempty(total_memory) ? missing : only(total_memory)
    all_members = [m for batch in batches for m in batch.members]
    completed = filter(completed_member, all_members)
    memories = [run_memory(x1, schedule, fit, completed) for (x1, schedule) in zip(settings.x1_runs, schedules)]
    run_limits = [
        (memory.need === missing || total_memory === missing) ? missing :
            memory_limited_concurrency((; intercept = memory.need, slope = 0.0), 0, settings.memory_fraction, total_memory)
            for memory in memories
    ]
    limited = findall(!ismissing, run_limits)
    limiting = isempty(limited) ? missing : limited[argmin(run_limits[limited])]
    limit = limiting === missing ? missing : run_limits[limiting]
    # X1 runs whose memory need no member measured cannot set the limit; they are named,
    # never dropped silently.
    memory_not_measured = findall(memory -> memory.need === missing, memories)
    limit_basis = total_memory === missing ? NO_TOTAL_MEMORY_TEXT : limit_basis_text(length(run_limits), memory_not_measured)
    write_output(
        run, "memory.csv",
        csv_table(
            [
                "fit_points", "fit_ncells", "intercept_bytes", "slope_bytes_per_state", "fit_basis", "total_memory_bytes",
                "memory_fraction", "limiting_x1_run", "limiting_need_bytes", "memory_limited_concurrency",
                "x1_runs_memory_not_measured", "limit_basis",
            ],
            [
                (
                    length(memory_members), join(sort!(unique(m.ncells for m in memory_members)), ' '),
                    fit === missing ? missing : fit.intercept, fit === missing ? missing : fit.slope, fit_basis,
                    total_memory, settings.memory_fraction, limiting,
                    limiting === missing ? missing : memories[limiting].need, limit, join(memory_not_measured, ' '),
                    limit_basis,
                ),
            ],
        ),
    )
    limit !== missing && limit >= 1 && write_output(
        run, "limited_batch.toml",
        "# Memory-limited concurrency $limit (memory.csv): $limit_basis\n" *
            sprint(io -> TOML.print(io, memory_limited_batch(TOML.parsefile(settings.limited_batch), limit); sorted = true)),
    )

    memory_limits = batch_concurrency(settings.x1_runs, run_limits)
    total_memory === missing && (memory_limits = merge(memory_limits, (; basis = NO_TOTAL_MEMORY_TEXT)))
    limits = capped_concurrency(memory_limits, throughput_concurrency(by_concurrency))
    batch_rows = Tuple[]
    for plan in x1_set_batches(settings.x1_runs, run_limits, limits.concurrency)
        name = isempty(plan.reason) ? "x1_$(lowercase(plan.set)).toml" : ""
        isempty(name) ||
            write_output(run, name, x1_batch_text(plan, settings.x1_runs, limits.concurrency, limits, config_seed(config)))
        push!(
            batch_rows,
            (
                plan.set, name, limits.concurrency, limits.limiting, limits.memory_concurrency,
                limits.throughput_concurrency, limits.bound, limits.basis, join(plan.runs, ' '),
                join(plan.runs_alone, ' '), join(plan.runs_excluded, ' '), join(plan.stems_without_config, ' '), plan.reason,
            ),
        )
    end
    write_output(
        run, "x1_batches.csv",
        csv_table(
            [
                "set", "batch_config", "concurrency", "limiting_x1_run", "memory_limited_concurrency",
                "best_throughput_concurrency", "concurrency_bound", "concurrency_basis", "runs", "runs_alone",
                "runs_excluded", "stems_without_config", "reason",
            ],
            batch_rows,
        ),
    )

    write_output(
        run, "output_sha256.csv",
        csv_table(
            ["group", "file", "label", "run_directory", "concurrency", "julia_threads", "blas_threads", "sha256", "identical_in_group"],
            output_sha256_rows(all_members),
        ),
    )

    single = x1_baseline(all_members)
    projection = Tuple[]
    durations = Union{Missing, Float64}[]
    scaled = Int[]
    for (k, (x1, schedule, memory)) in enumerate(zip(settings.x1_runs, schedules, memories))
        time = x1_warm_time(x1, schedule, single)
        time.scaled && push!(scaled, k)
        overheads = [m.overhead for m in single if m.kind == MEASURED_BY[x1.kind] && m.overhead !== missing]
        overhead = isempty(overheads) ? missing : median_range(overheads).median
        duration = (time.warm === missing || overhead === missing) ? missing : overhead + time.warm
        push!(durations, duration)
        push!(
            projection,
            (
                k, x1.stem, join(x1.sets, ' '), x1.kind, x1.parameter_set, x1.P_L, x1.ncells, x1.max_dt, x1.length,
                x1.chunk_duration, x1.confirm_cycles, schedule.report_steps, schedule.calls, schedule.total_report_steps,
                time.cost, time.unit, time.basis, time.confirm_cost, time.confirm_basis, time.warm, overhead, duration,
                time.not_counted, memory.states, memory.need, memory.basis, run_limits[k], X1_BASELINE_TEXT,
            ),
        )
    end
    write_output(
        run, "x1_projection.csv",
        csv_table(
            [
                "run", "stem", "sets", "kind", "parameter_set", "P_L_Pa", "ncells", "max_dt_s", "cycles_duration_s_or_solves",
                "chunk_duration_s", "confirm_cycles", "report_steps_largest_call", "calls", "report_steps_total",
                "warm_cost_s", "warm_cost_per", "basis", "confirm_warm_cost_per_report_step_s", "confirm_basis", "warm_s",
                "overhead_s", "time_at_concurrency_1_s", "not_counted", "stored_states_per_call", "memory_need_bytes",
                "memory_basis", "memory_limited_concurrency", "members",
            ],
            projection,
        ),
    )
    slowdown = slowdowns([batch for batch in batches if batch.id in settings.slowdown_batches])
    time_not_measured = findall(ismissing, durations)
    makespans = Tuple[]
    for c in sort(settings.concurrency)
        factor = get(slowdown, c, missing)
        makespan_basis = makespan_basis_text(c, factor !== missing, time_not_measured, scaled)
        makespan = (factor === missing || !isempty(time_not_measured)) ? missing :
            list_schedule_makespan(Float64.(durations) .* factor, c)
        push!(makespans, (c, factor, limit === missing ? missing : c <= limit, limit_basis, makespan, makespan_basis))
    end
    write_output(
        run, "x1_makespan.csv",
        csv_table(
            ["concurrency", "slowdown", "within_memory_limit", "memory_limit_basis", "makespan_s", "makespan_basis"],
            makespans,
        ),
    )
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/throughput_report.jl <config.toml>")
    main(only(ARGS))
end
