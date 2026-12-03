# Throughput report of benchmark batches (A2b W13). Reads the batch run directories that
# experiments/launch.jl made in the results root, and the run directories of their
# members, and writes into its own run directory: completions per hour over each batch
# and over its busy window; their median and range per workload and concurrency; the
# members that did not complete, which are left out of the completions per hour, the
# slowdown, the memory fit and the X1 projection; each member's load, build, cold and
# warm times, flagging likely recompilation; the fit of peak resident memory against
# stored states and the largest concurrency that fits in memory, written also as a batch
# config for the launcher; SHA-256 comparisons of the outputs of runs that differ only in
# their thread settings or replicate; and the projected time to finish a list of X1 runs.
# Writes no model result.
#
#     julia --project experiments/throughput_report.jl experiments/configs/throughput_report.toml
#
# Times are in s, memory in bytes, rates per hour.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))
using CO2CaptureAdsorptionModels: package_root
using Dates: Dates
using SHA: sha256

const REPORT_ENTRIES = (
    "batches", "memory_batches", "slowdown_batches", "concurrency", "memory_fraction", "limited_batch",
)
const X1_ENTRIES = Dict(
    "cycle" => ("kind", "ncells", "max_dt", "first_dt", "keep_step_pattern", "cycles"),
    "breakthrough" => ("kind", "ncells", "max_dt", "first_dt", "keep_step_pattern", "duration", "chunk_duration"),
    # Mocca's Newton route to the cyclic steady state at its defaults (decision 2), as
    # experiments/css_cost_probe.jl runs it.
    "css" => ("kind", "ncells", "max_dt", "first_dt", "keep_step_pattern"),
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
    x̄ = sum(states) / length(states)
    ȳ = sum(maxrss) / length(maxrss)
    slope = sum((x - x̄) * (y - ȳ) for (x, y) in zip(states, maxrss)) / sum((x - x̄)^2 for x in states)
    return (; intercept = ȳ - slope * x̄, slope)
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
`repository`; and the `[[x1_runs]]`, each a `"cycle"` with `cycles`, a
`"breakthrough"` with `duration` and `chunk_duration` (s), or a `"css"`, one solve of
Mocca's Newton route at its defaults, each at `ncells`, `max_dt` and `first_dt` (s) and
`keep_step_pattern`. `length` is the cycles, the duration (s) or 1 solve;
`chunk_duration` is `missing` except for a breakthrough.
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
        memory_fraction, limited_batch = joinpath(repository, limited), x1_runs = x1_run_settings(config),
    )
end

"""
    x1_run_settings(config::AbstractDict) -> Vector{NamedTuple}

The checked `[[x1_runs]]` of a report config (see `report_settings`), which need no
batch: each a `"cycle"` with `cycles`, a `"breakthrough"` with `duration` and
`chunk_duration` (s), or a `"css"`, at `ncells`, `max_dt` and `first_dt` (s) and
`keep_step_pattern`; `length` is the cycles, the duration (s) or 1 solve, and
`chunk_duration` is `missing` except for a breakthrough.
"""
function x1_run_settings(config::AbstractDict)
    runs = get(config, "x1_runs", nothing)
    (runs isa AbstractVector && !isempty(runs) && all(run -> run isa AbstractDict, runs)) ||
        throw(ArgumentError("the config needs one or more [[x1_runs]] tables, got $(repr(runs))"))
    return map(enumerate(runs)) do (k, run)
        where_ = "x1_runs[$k]"
        kind = get(run, "kind", nothing)
        haskey(X1_ENTRIES, kind) ||
            throw(ArgumentError("[$where_] kind must be \"cycle\", \"breakthrough\" or \"css\", got $(repr(kind))"))
        check_known_entries(run, X1_ENTRIES[kind]; table_name = where_)
        run_length = kind == "cycle" ? Float64(positive_integer(run, "cycles"; table_name = where_)) :
            kind == "breakthrough" ? positive_real(run, "duration", "s"; table_name = where_) : 1.0
        chunk_duration = kind == "breakthrough" ? positive_real(run, "chunk_duration", "s"; table_name = where_) : missing
        ncells = positive_integer(run, "ncells"; table_name = where_)
        (; kind, ncells, length = run_length, chunk_duration, time_stepping(run; table_name = where_)...)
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
    csv_columns(path::AbstractString) -> Dict{String, Vector{String}}

The columns of a comma-separated file with a header line, by name, as text; a last line
without a newline (an interrupted append) is left out, and `incomplete_outputs` names
the file.
"""
function csv_columns(path::AbstractString)
    lines = read_output(path).lines
    isempty(lines) && throw(ArgumentError("$(repr(path)) has no header line"))
    header = split(first(lines), ',')
    rows = [split(line, ',') for line in lines[2:end]]
    return Dict(String(name) => [String(row[k]) for row in rows] for (k, name) in enumerate(header))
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

The schedule of an X1 `run`, from the one Mocca builds for it (`Mocca.cycle_schedule`):
`report_steps`, the report steps of its largest call, the ones that set its memory;
`calls`, its calls (one per cycle; one per chunk of a breakthrough, cut by
`chunk_ranges` at its `chunk_duration`; one solve of the Newton route); and
`total_report_steps`, the report steps of all its calls, which set its warm time. For a
Newton-route run they are those of one cycle; its cost is taken per solve
(`warm_cost`).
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
    calls = run.kind == "cycle" ? Int(run.length) : 1
    return (; report_steps = length(dt), calls, total_report_steps = length(dt) * calls)
end

"""
    measured_members(run::NamedTuple, members::AbstractVector) -> Vector

The `members` that measured the kind of X1 `run` (`MEASURED_BY`) at its `max_dt`.
"""
measured_members(run::NamedTuple, members::AbstractVector) =
    [m for m in members if m.kind == MEASURED_BY[run.kind] && m.max_dt == run.max_dt]

"""
    grid_value(run::NamedTuple, members::AbstractVector, value::Function) -> NamedTuple{(:value, :basis)}

`value(m)` for the X1 `run` from the `members` that measured it (`measured_members`) and
recorded it: the median over those at the run's `ncells`, `"measured"`; else linear in
`ncells` between the nearest measured grids below and above, `"interpolated"`; else
`missing`, `"not measured"`.
"""
function grid_value(run::NamedTuple, members::AbstractVector, value::Function)
    matching = [m for m in measured_members(run, members) if value(m) !== missing]
    by_grid = Dict(n => median_range([value(m) for m in matching if m.ncells == n]).median for n in unique(m.ncells for m in matching))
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
which.
"""
function warm_cost(run::NamedTuple, members::AbstractVector)
    css = run.kind == "css"
    (; value, basis) = grid_value(run, members, css ? (m -> m.per_solve) : (m -> m.per_step))
    return (; per_unit = value, unit = css ? "solve" : "report step", basis)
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
    makespan_basis_text(c::Integer, slowdown_measured::Bool, time_not_measured::AbstractVector{<:Integer}) -> String

What the X1 makespan at concurrency `c` rests on: all X1 runs, or "not measured" with
everything that is missing named, the slowdown at `c` if `slowdown_measured` is false and
the X1 runs numbered `time_not_measured`, which have no measured time, if there are any.
"""
function makespan_basis_text(c::Integer, slowdown_measured::Bool, time_not_measured::AbstractVector{<:Integer})
    missing_parts = String[]
    slowdown_measured || push!(missing_parts, "no slowdown at concurrency $c")
    isempty(time_not_measured) || push!(missing_parts, "no time for X1 runs $(join(time_not_measured, ' '))")
    return isempty(missing_parts) ? "all X1 runs" : "not measured: " * join(missing_parts, "; ")
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Write the throughput report of the config at `config_path` (`seed`; `[execution]`;
`[report]` and `[[x1_runs]]`, see `report_settings`) from the batches in `root` into a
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
- `x1_projection.csv` and `x1_makespan.csv`: each X1 run's time at concurrency 1 (the
  overhead of the measured members of its kind, the median over them, plus its warm
  cost, per report step × its report steps, or per solve; `warm_cost`), both from the
  completed members at concurrency 1 and X1's thread settings only (`x1_baseline`,
  stated in the column `members`), its memory and
  memory-limited concurrency with their basis (`run_memory`), and at each candidate c
  that `slowdown_batches` measured, the longest-first makespan of all X1 runs on c slots
  with every time × the slowdown at c, and whether c is within the memory limit, with
  that limit's basis. Where any X1 run has no measured time, or c no slowdown, the
  makespan is empty and `makespan_basis` says "not measured" and names what is missing:
  the slowdown, the X1 runs without a time, or both (`makespan_basis_text`).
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
    p = haghpanah2013_parameters()
    schedules = [x1_schedule(run, p) for run in settings.x1_runs]
    run = start_run("throughput_report", config_path; root, repository, purpose = "benchmark report, not a model result")

    throughput = throughput_rows(batches)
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
            throughput_by_workload(throughput),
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
    for (k, (x1, schedule, memory)) in enumerate(zip(settings.x1_runs, schedules, memories))
        cost = warm_cost(x1, single)
        overheads = [m.overhead for m in single if m.kind == MEASURED_BY[x1.kind] && m.overhead !== missing]
        overhead = isempty(overheads) ? missing : median_range(overheads).median
        units = x1.kind == "css" ? 1 : schedule.total_report_steps
        duration = (cost.per_unit === missing || overhead === missing) ? missing : overhead + cost.per_unit * units
        push!(durations, duration)
        push!(
            projection,
            (
                k, x1.kind, x1.ncells, x1.max_dt, x1.length, x1.chunk_duration, schedule.report_steps, schedule.calls,
                schedule.total_report_steps, cost.per_unit, cost.unit, cost.basis, overhead, duration, memory.states,
                memory.need, memory.basis, run_limits[k], X1_BASELINE_TEXT,
            ),
        )
    end
    write_output(
        run, "x1_projection.csv",
        csv_table(
            [
                "run", "kind", "ncells", "max_dt_s", "cycles_duration_s_or_solves", "chunk_duration_s",
                "report_steps_largest_call", "calls", "report_steps_total", "warm_cost_s", "warm_cost_per", "basis",
                "overhead_s", "time_at_concurrency_1_s", "stored_states_per_call", "memory_need_bytes", "memory_basis",
                "memory_limited_concurrency", "members",
            ],
            projection,
        ),
    )
    slowdown = slowdowns([batch for batch in batches if batch.id in settings.slowdown_batches])
    time_not_measured = findall(ismissing, durations)
    makespans = Tuple[]
    for c in sort(settings.concurrency)
        factor = get(slowdown, c, missing)
        makespan_basis = makespan_basis_text(c, factor !== missing, time_not_measured)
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
