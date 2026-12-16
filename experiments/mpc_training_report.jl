# Pilot report of the MPC training-data runs (docs/plans/mpc-interface-and-training-data.md,
# Sec. 2.12, W15): reads run directories of experiments/mpc_training.jl, made on the Mac
# and, where listed, on the cluster, and writes into its own run directory the outputs the
# pilot criteria P1-P11 of Sec. 2.12 are read from, the criteria table, and the launch
# batch configs of Sec. 2.13 (a launcher batch for the Mac and an array manifest for the
# cluster, from committed templates). Writes no model result.
#
#     julia --project experiments/mpc_training_report.jl experiments/configs/mpc_training_report.toml
#
# Times in s, memory in bytes, amounts in mol, specific energy in J kg⁻¹. Statistics over
# cycles use the cycles after the warm-up; costs, memory, balances and mole fractions use
# complete runs only. A criterion whose inputs are absent is "not evaluated", never "pass".
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: config_seed, package_root
using TOML: TOML

# The training script (its config checks and column names) in its own module, since it
# defines its own `main`. Base.include: the tests include this script into a bare Module().
const TRAINING = Module(:TrainingScript)
Base.include(TRAINING, joinpath(@__DIR__, "mpc_training.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "execution.jl"))

const TOP_ENTRIES = ("seed", "execution", "inputs", "criteria", "coverage", "runs", "pairs", "projection")
const INPUT_ENTRIES = (
    "reference_file", "purity_entry", "recovery_entry", "energy_entry", "batch_template", "manifest_template", "pilot_batch",
)
const CRITERIA_ENTRIES = (
    "plant_rule_divisor", "machines_divisor", "b_fp_mol", "memory_fraction", "max_concurrency", "qos_walltime_s",
    "qos_fraction", "mac_total_limit_s", "timeout_factor", "concurrency_slowdown",
)
const COVERAGE_ENTRIES = ("bins", "lags")
const RUN_ENTRIES = ("stem", "mac", "cluster")
const PAIR_ENTRIES = ("kind", "first", "second")
const PAIR_KINDS = ("layout", "hold", "restart")
const PROJECTION_ENTRIES = ("name", "runs", "cycles_after_warmup", "warmup_cycles")
const MACHINES = ("mac", "cluster")
# The outputs of plan Sec. 2.11 (B5) every training run writes besides config.toml and
# provenance.toml; css.csv as well on the Newton route.
const REQUIRED_OUTPUTS = (
    "cycles.csv", "points.csv", "states_index.csv", "feed.csv", "measurements.csv", "decisions.csv", "mismatch.toml",
    "timing.csv", "load_timing.toml",
)
const MIB = 2^20

const RUNS_HEADER = [
    "stem", "machine", "run_directory", "complete", "problems", "hostname", "cpu_model", "total_memory_bytes",
    "maxrss_bytes", "job_memory_bytes", "maxrss_over_job", "cycles", "warmup_cycles", "load_s", "build_s", "newton_s",
    "initial_state_s", "startup_s", "cycle_wall_mean_s", "wall_per_segment_s", "compile_s", "bytes", "bytes_per_cycle",
    "max_residual_ratio", "balance_within_bound", "max_mole_fraction_departure", "newton_converged",
]
const PAIRS_HEADER = [
    "kind", "first", "second", "first_machine", "second_machine", "cycles_compared", "max_abs_diff_Pu",
    "max_abs_diff_Re", "max_abs_diff_E_T_J_kg", "limit_Pu", "limit_Re", "limit_E_T_J_kg", "within",
    "identical_rows",
]
const PROJECTION_HEADER = [
    "kind", "name", "runs", "cycles", "machine", "startup_s", "cost_per_cycle_s", "slowdown", "run_time_s", "total_s",
    "concurrency", "makespan_s",
]
const LAUNCH_HEADER = [
    "machine", "peak_maxrss_bytes", "total_memory_bytes", "memory_limited_concurrency", "concurrency",
    "pilot_concurrency", "slowdown", "cost_runs", "longest_projected_s", "member_timeout_s", "job_memory_bytes",
    "walltime_s", "basis", "written",
]
const CRITERIA_HEADER = ["criterion", "status", "value", "limit", "detail"]

"""
    cell(value::Any) -> String

The text of one CSV cell: empty for `missing` or `nothing`, otherwise `string(value)`
(numbers in full precision).
"""
cell(value::Any) = (value === missing || value === nothing) ? "" : string(value)

"""
    csv_text(header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> String

Comma-separated text with the `header` line and one line per row (a collection of cells).
"""
csv_text(header::AbstractVector{<:AbstractString}, rows::AbstractVector) =
    join([join(header, ','); [join(cell.(row), ',') for row in rows]] .* "\n")

"""
    read_table(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path`, each by column name, as text; its complete lines only
(`read_output`).
"""
function read_table(path::AbstractString)
    lines = read_output(path).lines
    header = split(first(lines), ',')
    return [Dict{String, String}(zip(header, split(line, ','))) for line in lines[2:end]]
end

"""
    number(row::AbstractDict, name::AbstractString) -> Float64

The column `name` of a CSV row as a number.
"""
number(row::AbstractDict, name::AbstractString) = parse(Float64, row[name])

"""
    mean(x::AbstractVector{<:Real}) -> Real

Σ x / n.
"""
mean(x::AbstractVector{<:Real}) = sum(x) / length(x)

"""
    median(x::AbstractVector{<:Real}) -> Real

The middle value of `x`, the mean of the middle two for an even number of values.
"""
function median(x::AbstractVector{<:Real})
    s, n = sort(x), length(x)
    return isodd(n) ? s[div(n + 1, 2)] : (s[div(n, 2)] + s[div(n, 2) + 1]) / 2
end

"""
    sample_variance(x::AbstractVector{<:Real}) -> Union{Missing, Real}

Σ (x - x̄)² / (n - 1); `missing` for fewer than two values.
"""
function sample_variance(x::AbstractVector{<:Real})
    length(x) < 2 && return missing
    m = sum(x) / length(x)
    return sum((x .- m) .^ 2) / (length(x) - 1)
end

"""
    variance_share(part::AbstractVector{<:Real}, whole::AbstractVector{<:Real}) -> Union{Missing, Real}

The sample variance of `part` over that of `whole` (the share of a decision's variance
from its perturbation); `missing` if `whole` has none.
"""
function variance_share(part::AbstractVector{<:Real}, whole::AbstractVector{<:Real})
    v = sample_variance(whole)
    (v === missing || iszero(v)) && return missing
    return sample_variance(part) / v
end

"""
    correlation(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}) -> Union{Missing, Real}

Pearson's correlation Σ dx dy / √(Σ dx² Σ dy²), d the departures from the means; `missing`
if either series is constant or has fewer than two values.
"""
function correlation(x::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    length(x) < 2 && return missing
    dx, dy = x .- mean(x), y .- mean(y)
    denominator = sqrt(sum(dx .^ 2) * sum(dy .^ 2))
    iszero(denominator) && return missing
    return sum(dx .* dy) / denominator
end

"""
    autocorrelation(x::AbstractVector{<:Real}, lag::Integer) -> Union{Missing, Real}

The sample autocorrelation of `x` at `lag`, Σ_{k ≤ n - lag} d_k d_{k+lag} / Σ d_k², d the
departures from the mean; `missing` if `lag` ≥ n or `x` is constant.
"""
function autocorrelation(x::AbstractVector{<:Real}, lag::Integer)
    n = length(x)
    lag >= n && return missing
    d = x .- mean(x)
    denominator = sum(d .^ 2)
    iszero(denominator) && return missing
    return sum(d[1:(n - lag)] .* d[(1 + lag):n]) / denominator
end

"""
    report_settings(config::AbstractDict, root::AbstractString, repository::AbstractString) -> NamedTuple

The checked report config: `inputs` (the plant rule's reference entries from the
reference file, the batch and manifest templates and `pilot_batch`, the Mac batch the
pilot ran, whose largest phase concurrency is `pilot_concurrency`; paths relative to
`repository` or absolute), `criteria` (the numbers of P1-P10 and Sec. 2.13, and
`concurrency_slowdown`, at least 1), `coverage` (`bins`, `lags`),
`runs` (per stem its run directories by machine, names relative to the results `root`,
each refused if it does not exist), `pairs` (`kind` one of layout, hold, restart; `first`
and `second` stems of `runs` with run directories on at least one machine in common) and
`projection` (`name`, `runs`, `cycles_after_warmup`, `warmup_cycles`). Unknown entries are refused everywhere.
"""
function report_settings(config::AbstractDict, root::AbstractString, repository::AbstractString)
    check_known_entries(config, TOP_ENTRIES; table_name = "config")
    config_seed(config)
    execution_settings(config)
    inputs = config_table(config, "inputs")
    check_known_entries(inputs, INPUT_ENTRIES; table_name = "inputs")
    path = (name::AbstractString) -> begin
        value = get(inputs, name, nothing)
        value isa AbstractString || throw(ArgumentError("[inputs] $name must be a path, got $(repr(value))"))
        resolved = joinpath(repository, value)
        isfile(resolved) || throw(ArgumentError("[inputs] $name = $(repr(value)) is not a file"))
        resolved
    end
    reference = Dict(entry.id => entry for entry in load_reference(path("reference_file")))
    atol = (name::AbstractString) -> begin
        id = get(inputs, name, nothing)
        haskey(reference, id) || throw(ArgumentError("[inputs] $name = $(repr(id)) is not an entry of the reference file"))
        reference[id].atol
    end
    atols = (atol("purity_entry"), atol("recovery_entry"), atol("energy_entry"))
    criteria = config_table(config, "criteria")
    check_known_entries(criteria, CRITERIA_ENTRIES; table_name = "criteria")
    real = (name::AbstractString, unit::AbstractString) -> positive_real(criteria, name, unit; table_name = "criteria")
    memory_fraction = real("memory_fraction", "1")
    memory_fraction <= 1 || throw(ArgumentError("[criteria] memory_fraction must be in (0, 1], got $memory_fraction"))
    limits = (;
        plant_rule = atols ./ real("plant_rule_divisor", "1"), machines_rule = atols ./ real("machines_divisor", "1"),
        b_fp = real("b_fp_mol", "mol"), memory_fraction,
        max_concurrency = positive_integer(criteria, "max_concurrency"; table_name = "criteria"),
        qos_walltime = real("qos_walltime_s", "s"), qos_fraction = real("qos_fraction", "1"),
        mac_total_limit = real("mac_total_limit_s", "s"), timeout_factor = real("timeout_factor", "1"),
        concurrency_slowdown = real("concurrency_slowdown", "1"),
    )
    limits.concurrency_slowdown >= 1 ||
        throw(ArgumentError("[criteria] concurrency_slowdown must be at least 1, got $(limits.concurrency_slowdown)"))
    coverage = config_table(config, "coverage")
    check_known_entries(coverage, COVERAGE_ENTRIES; table_name = "coverage")
    lags = get(coverage, "lags", nothing)
    (lags isa AbstractVector && all(l -> l isa Integer && !(l isa Bool) && l >= 1, lags)) ||
        throw(ArgumentError("[coverage] lags must be an array of positive integers, got $(repr(lags))"))
    bins = positive_integer(coverage, "bins"; table_name = "coverage")

    runs_list = get(config, "runs", nothing)
    (runs_list isa AbstractVector && !isempty(runs_list)) ||
        throw(ArgumentError("the report config needs one or more [[runs]], got $(repr(runs_list))"))
    runs = map(enumerate(runs_list)) do (k, run)
        check_known_entries(run, RUN_ENTRIES; table_name = "runs[$k]")
        stem = get(run, "stem", nothing)
        stem isa AbstractString || throw(ArgumentError("[runs[$k]] stem must be a string, got $(repr(stem))"))
        directories = Dict{String, String}()
        for machine in MACHINES
            haskey(run, machine) || continue
            name = run[machine]
            (name isa AbstractString && isdir(joinpath(root, name))) ||
                throw(ArgumentError("[runs[$k]] $machine = $(repr(name)) is not a run directory in the results root $(repr(root))"))
            directories[machine] = name
        end
        isempty(directories) && throw(ArgumentError("[runs[$k]] names no run directory (mac or cluster)"))
        (; stem = String(stem), directories)
    end
    allunique(run.stem for run in runs) || throw(ArgumentError("[[runs]] lists a stem twice"))
    machines_of = Dict(run.stem => Set(keys(run.directories)) for run in runs)
    pairs = map(enumerate(get(config, "pairs", []))) do (k, pair)
        check_known_entries(pair, PAIR_ENTRIES; table_name = "pairs[$k]")
        kind = get(pair, "kind", nothing)
        kind in PAIR_KINDS || throw(ArgumentError("[pairs[$k]] kind must be one of $(join(PAIR_KINDS, ", ")), got $(repr(kind))"))
        for side in ("first", "second")
            haskey(machines_of, get(pair, side, nothing)) ||
                throw(ArgumentError("[pairs[$k]] $side = $(repr(get(pair, side, nothing))) is not a stem of [[runs]]"))
        end
        isempty(intersect(machines_of[pair["first"]], machines_of[pair["second"]])) && throw(
            ArgumentError("[pairs[$k]] $(repr(pair["first"])) and $(repr(pair["second"])) have run directories on no machine in common"),
        )
        (; kind = String(kind), first = String(pair["first"]), second = String(pair["second"]))
    end
    projection = map(enumerate(get(config, "projection", []))) do (k, set)
        check_known_entries(set, PROJECTION_ENTRIES; table_name = "projection[$k]")
        where_ = "projection[$k]"
        name, warmup = get(set, "name", nothing), get(set, "warmup_cycles", nothing)
        name isa AbstractString || throw(ArgumentError("[$where_] name must be a string, got $(repr(name))"))
        (warmup isa Integer && !(warmup isa Bool) && warmup >= 0) ||
            throw(ArgumentError("[$where_] warmup_cycles must be a non-negative integer, got $(repr(warmup))"))
        after = positive_integer(set, "cycles_after_warmup"; table_name = where_)
        (; name = String(name), runs = positive_integer(set, "runs"; table_name = where_), cycles = Int(warmup) + after)
    end
    return (;
        atols, limits, bins, lags = Int.(lags), runs, pairs, projection,
        batch_template = path("batch_template"), manifest_template = path("manifest_template"),
        pilot_concurrency = pilot_concurrency(TOML.parsefile(path("pilot_batch"))),
    )
end

"""
    pilot_concurrency(batch::AbstractDict) -> Int

The concurrency the pilot's Mac batch config `batch` ran at, the largest of its phases';
`ArgumentError` for a batch without phases or a concurrency that is not a positive integer.
"""
function pilot_concurrency(batch::AbstractDict)
    phases = get(batch, "phases", nothing)
    (phases isa AbstractVector && !isempty(phases)) ||
        throw(ArgumentError("[inputs] pilot_batch must be a launcher batch with [[phases]], got $(repr(phases))"))
    values = [get(phase, "concurrency", nothing) for phase in phases]
    all(c -> c isa Integer && !(c isa Bool) && c >= 1, values) ||
        throw(ArgumentError("[inputs] pilot_batch has a phase concurrency that is not a positive integer: $(repr(values))"))
    return Int(maximum(values))
end

"""
    completeness(directory::AbstractString) -> Vector{String}

The problems of a training run directory that keep it from being complete (P1; the checks
of TD2 that need no simulation): no `end_time` in its provenance; an output of Sec. 2.11
missing (css.csv too on the Newton route); on the Newton route, a css.csv without exactly
one `steady` row; a CSV file whose last line is incomplete;
cycles.csv, decisions.csv or timing.csv without one row per cycle its config runs (from
`[initial] cycle` on for a restart, route "state");
states_index.csv without one row per row of points.csv; state files whose bytes are not
one record of 7N + 27 Float64 per indexed state. Empty if complete.
"""
function completeness(directory::AbstractString)
    problems = String[]
    file = (name::AbstractString) -> joinpath(directory, name)
    haskey(TOML.parsefile(file("provenance.toml")), "end_time") || push!(problems, "no end_time")
    config = TOML.parsefile(file("config.toml"))
    required = [REQUIRED_OUTPUTS...]
    get(get(config, "initial", Dict()), "route", "") == "newton" && push!(required, "css.csv")
    for name in required
        isfile(file(name)) || push!(problems, "missing $name")
    end
    for name in sort!(filter(endswith(".csv"), readdir(directory)))
        read_output(file(name)).incomplete && push!(problems, "incomplete $name")
    end
    if get(get(config, "initial", Dict()), "route", "") == "newton" && isfile(file("css.csv"))
        steady = count(row -> get(row, "phase", "") == "steady", read_table(file("css.csv")))
        steady == 1 || push!(problems, "css.csv has $steady steady rows for one steady state")
    end
    initial = get(config, "initial", Dict())
    first_cycle = get(initial, "route", "") == "state" ? initial["cycle"] : 1
    cycles = config["run"]["cycles"] - first_cycle + 1
    for name in ("cycles.csv", "decisions.csv", "timing.csv")
        isfile(file(name)) || continue
        rows = length(read_table(file(name)))
        rows == cycles || push!(problems, "$name has $rows rows for $cycles cycles")
    end
    if isfile(file("points.csv")) && isfile(file("states_index.csv"))
        index = read_table(file("states_index.csv"))
        length(index) == length(read_table(file("points.csv"))) || push!(problems, "states_index.csv and points.csv differ in rows")
        record = 8 * CO2CaptureAdsorptionModels.state_record_length(config["numerics"]["ncells"])
        files = unique(row["file"] for row in index)
        bytes = sum((isfile(file(f)) ? filesize(file(f)) : 0 for f in files); init = 0)
        bytes == record * length(index) || push!(problems, "state files hold $bytes bytes for $(length(index)) states")
    end
    return problems
end

"""
    newton_outcome(directory::AbstractString) -> Union{Missing, NamedTuple}

`missing` unless the config of the run `directory` takes the Newton route; otherwise
`(; steady, converged, fallback)`: the number of `steady` rows of its css.csv (0 without
the file) and, for exactly one, that row's `converged` and `fallback` ("" otherwise). P5.
"""
function newton_outcome(directory::AbstractString)
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    get(get(config, "initial", Dict()), "route", "") == "newton" || return missing
    css = joinpath(directory, "css.csv")
    steady = isfile(css) ? filter(row -> get(row, "phase", "") == "steady", read_table(css)) : Dict{String, String}[]
    length(steady) == 1 || return (; steady = length(steady), converged = "", fallback = "")
    return (; steady = 1, converged = only(steady)["converged"], fallback = only(steady)["fallback"])
end

"""
    newton_problem(outcome::NamedTuple) -> String

Why the Newton route of a run fails P5, from its `newton_outcome`: no single steady row,
not converged below `tol`, or a fallback that reached its cap; empty if it passes.
"""
function newton_problem(outcome::NamedTuple)
    outcome.steady == 1 || return "css.csv has $(outcome.steady) steady rows"
    outcome.converged == "true" || return "Newton's method did not converge"
    outcome.fallback == "cap" && return "the fallback reached its cap"
    return ""
end

"""
    launch_kind(settings::NamedTuple) -> Bool

Whether a run with these `mpc_training_settings` is of the kind the launch runs, whose
costs the projections pool: on the interface's layout, from the Newton start, and with
the nominal hold interval, the coarse decision interval (tools/mpc_training_design.toml;
plan Sec. 8, default 7) for a parametric feed. Not the Mocca-layout run, a restart or the
run with the hold interval halved.
"""
function launch_kind(settings::NamedTuple)
    settings.layout === :interface && settings.initial === :newton || return false
    return settings.feed.kind !== :parametric || settings.feed.design.hold == settings.timing.coarse
end

"""
    mole_fraction_departure(directory::AbstractString, index::AbstractVector{<:AbstractDict}, ncells::Integer) -> Float64

The largest |y_CO2 + y_N2 - 1| (1) over every cell and device port of every state the
run saved (P3), read from the raw records of its state files (the layout of
`write_states`: P (N), y (2 × N, column by column), q, T, T_w, then per device P_in, T_in,
y_in (2), P_out, T_out, y_out (2), F).
"""
function mole_fraction_departure(directory::AbstractString, index::AbstractVector{<:AbstractDict}, ncells::Integer)
    N, L = ncells, CO2CaptureAdsorptionModels.state_record_length(ncells)
    largest = 0.0
    for name in unique(row["file"] for row in index)
        values = ltoh.(reinterpret(Float64, read(joinpath(directory, name))))
        for r in 0:(div(length(values), L) - 1)
            v = view(values, (r * L + 1):((r + 1) * L))
            pairs = [(N + 2k - 1, N + 2k) for k in 1:N]
            for d in 0:2, port in (3, 7)
                push!(pairs, (7N + 9d + port, 7N + 9d + port + 1))
            end
            largest = max(largest, maximum(abs(v[i] + v[j] - 1) for (i, j) in pairs))
        end
    end
    return largest
end

"""
    cycle_ledger(row::AbstractDict) -> Ledger

The ledger of one cycles.csv row, from its `LEDGER_COLUMNS` (mol, J, s).
"""
function cycle_ledger(row::AbstractDict)
    values = [number(row, name) for name in TRAINING.LEDGER_COLUMNS]
    n = zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS))
    j = 0
    for s in eachindex(CYCLE_STEPS), d in eachindex(PLANT_DEVICES), i in 1:2
        n[i, d, s] = values[j += 1]
    end
    steps = length(CYCLE_STEPS)
    return Ledger(n, values[(j + 1):(j + steps)], values[(j + steps + 1):(j + 2steps)])
end

"""
    run_summary(directory::AbstractString, job_memory::Integer, b_fp::Real) -> NamedTuple

What the report reads from one training run directory: `complete` and `problems`
(`completeness`), the provenance's machine and memory, and, for a complete run, its
settings (`mpc_training_settings` of its config.toml), costs, storage (bytes per cycle
run: a restart runs the cycles from its `[initial] cycle` on), balance, mole fractions,
Newton outcome and per-cycle rows; `job_memory` (bytes) is the array task's
request, `b_fp` (mol) the rounding term of the balance bound (P2).
"""
function run_summary(directory::AbstractString, job_memory::Integer, b_fp::Real)
    problems = completeness(directory)
    provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
    base = (; directory, complete = isempty(problems), problems, css_outcome = newton_outcome(directory))
    isempty(problems) || return base
    file = (name::AbstractString) -> joinpath(directory, name)
    settings = TRAINING.mpc_training_settings(TOML.parsefile(file("config.toml")))
    warmup = settings.warmup_cycles
    load = TOML.parsefile(file("load_timing.toml"))
    css_timing = isfile(file("css_timing.csv")) ? read_table(file("css_timing.csv")) : Dict{String, String}[]
    newton = isempty(css_timing) ? missing : number(only(filter(row -> row["index"] == "0", css_timing)), "wall_s")
    initial_state = sum((number(row, "wall_s") for row in css_timing); init = 0.0)
    load_s, build_s = load["loaded"] - load["script_start"], load["built"] - load["loaded"]
    timing = read_table(file("timing.csv"))
    after = filter(row -> parse(Int, row["cycle"]) > warmup, timing)
    walls = [number(row, "wall_s") for row in after]
    cycles = read_table(file("cycles.csv"))
    ratios = [abs(number(row, "residual_$(i)_mol")) / number(row, "bound_mol") for row in cycles for i in ("CO2", "N2")]
    within = all(abs(number(row, "residual_$(i)_mol")) <= number(row, "bound_mol") + b_fp for row in cycles for i in ("CO2", "N2"))
    bytes = sum(filesize, filter(isfile, readdir(directory; join = true)))
    css = isfile(file("css.csv")) ? filter(row -> row["phase"] == "steady", read_table(file("css.csv"))) : Dict{String, String}[]
    maxrss = provenance["maxrss_bytes"]
    return (;
        base..., settings, warmup, hostname = provenance["hostname"], cpu_model = provenance["cpu_model"],
        total_memory = provenance["total_memory_bytes"], maxrss, job_memory, maxrss_over_job = maxrss / job_memory,
        load_s, build_s, newton, initial_state, startup = load_s + build_s + initial_state,
        walls, cycle_wall_mean = isempty(walls) ? missing : mean(walls),
        wall_per_segment = isempty(walls) ? missing : sum(walls) / sum(number(row, "segments") for row in after),
        compile = sum(number(row, "compile_s") for row in timing), bytes, bytes_per_cycle = bytes / length(cycles),
        max_ratio = maximum(ratios), within,
        departure = mole_fraction_departure(directory, read_table(file("states_index.csv")), settings.ncells),
        newton_converged = isempty(css) ? missing : only(css)["converged"],
        cycles = cycles, decisions = read_table(file("decisions.csv")), points = read_table(file("points.csv")),
        lines = Dict(parse(Int, split(line, ',')[1]) => line for line in read_output(file("cycles.csv")).lines[2:end]),
    )
end

"""
    runs_row(stem::AbstractString, machine::AbstractString, name::AbstractString, s::NamedTuple) -> Vector{Any}

The runs.csv row of the run `name` (its directory in the results root) of `stem` on
`machine`, with its summary `s` (`run_summary`); only its completeness for an incomplete
run.
"""
function runs_row(stem::AbstractString, machine::AbstractString, name::AbstractString, s::NamedTuple)
    head = Any[stem, machine, name, s.complete, join(s.problems, "; ")]
    s.complete || return [head; fill(missing, length(RUNS_HEADER) - length(head))]
    return [
        head; s.hostname; s.cpu_model; s.total_memory; s.maxrss; s.job_memory; s.maxrss_over_job; s.settings.cycles;
        s.warmup; s.load_s; s.build_s; s.newton; s.initial_state; s.startup; s.cycle_wall_mean; s.wall_per_segment;
        s.compile; s.bytes; s.bytes_per_cycle; s.max_ratio; s.within; s.departure; s.newton_converged
    ]
end

"""
    cycle_metrics(s::NamedTuple) -> Dict{Int, NTuple{3, Float64}}

Per cycle of a complete run, Pu and Re (1) from cycles.csv and E_T (J kg⁻¹) from its
ledger with the run's own parameters (`cycle_outcome`): the plant rule's three quantities.
"""
function cycle_metrics(s::NamedTuple)
    return Dict(
        parse(Int, row["cycle"]) => (number(row, "Pu"), number(row, "Re"), cycle_outcome(cycle_ledger(row), s.settings.p).E_T)
            for row in s.cycles
    )
end

"""
    pair_row(kind::AbstractString, first::Tuple, second::Tuple, limits::NTuple{3, Real}) -> NamedTuple

The comparison of two runs, each `(stem, machine, summary)`, over the cycles both have:
the largest absolute differences of Pu, Re and E_T, whether each is
within `limits`, and, for a restart pair, whether every common cycles.csv row is
identical as text. Empty if either run is incomplete.
"""
function pair_row(kind::AbstractString, first::Tuple, second::Tuple, limits::NTuple{3, Real})
    a, b = first[3], second[3]
    head = Any[kind, first[1], second[1], first[2], second[2]]
    if !(a.complete && b.complete)
        return (; row = [head; missing; missing; missing; missing; limits...; missing; missing], within = missing, identical = missing)
    end
    ma, mb = cycle_metrics(a), cycle_metrics(b)
    common = sort!(collect(intersect(keys(ma), keys(mb))))
    isempty(common) && return (; row = [head; 0; missing; missing; missing; limits...; missing; missing], within = missing, identical = missing)
    d = [maximum(abs(ma[k][q] - mb[k][q]) for k in common) for q in 1:3]
    within = all(d .<= collect(limits))
    identical = kind == "restart" ? all(k -> a.lines[k] == b.lines[k], common) : missing
    return (; row = [head; length(common); d; limits...; within; identical], within, identical)
end

"""
    coverage_row(stem::AbstractString, machine::AbstractString, s::NamedTuple, bins::Integer, lags::AbstractVector{<:Integer}) -> Vector{Any}

P11 for one complete run, over its cycles after the warm-up: the cells of a `bins` × `bins`
grid over the decision bounds hit by its decisions; the share of the variance of t_ads and
of P_I from the perturbation (decision less baseline); the correlation of t_ads with the
cycle's mean y_feed and with the CO2 inventory (gas and adsorbed) at the start of
adsorption, and that inventory's range (mol); the autocorrelation of Pu, Re, mean
y_feed and mean v_feed at each lag.
"""
function coverage_row(stem::AbstractString, machine::AbstractString, s::NamedTuple, bins::Integer, lags::AbstractVector{<:Integer})
    after = (rows::AbstractVector) -> filter(row -> parse(Int, row["cycle"]) > s.warmup, rows)
    decisions, cycles = after(s.decisions), after(s.cycles)
    column = (rows::AbstractVector, name::AbstractString) -> [number(row, name) for row in rows]
    t, P = column(decisions, "t_ads_s"), column(decisions, "P_I_Pa")
    bounds = s.settings.bounds
    bin = (x::Real, lo::Real, hi::Real) -> clamp(floor(Int, (x - lo) / (hi - lo) * bins) + 1, 1, bins)
    cells = Set((bin(t[k], bounds.t_ads_min, bounds.t_ads_max), bin(P[k], bounds.P_I_min, bounds.P_I_max)) for k in eachindex(t))
    starts = after(filter(row -> row["label"] == "ads_start", s.points))
    inventory = [number(row, "N_bed_CO2_gas_mol") + number(row, "N_bed_CO2_adsorbed_mol") for row in starts]
    row = Any[
        stem, machine, length(decisions), length(cells), bins^2, length(cells) / bins^2,
        variance_share(t .- column(decisions, "baseline_t_ads_s"), t), variance_share(P .- column(decisions, "baseline_P_I_Pa"), P),
        correlation(t, column(cycles, "y_feed_mean")), correlation(t, inventory),
        isempty(inventory) ? missing : minimum(inventory), isempty(inventory) ? missing : maximum(inventory),
    ]
    for lag in lags, name in ("Pu", "Re", "y_feed_mean", "v_feed_mean_m_s")
        push!(row, autocorrelation(column(cycles, name), lag))
    end
    return row
end

"""
    memory_limited_concurrency(peak::Real, total::Real, fraction::Real) -> Int

The largest c with c × `peak` ≤ `fraction` × `total` (bytes): runs of that peak resident
memory that fit together in the fraction of the machine's memory (Sec. 2.13).
"""
function memory_limited_concurrency(peak::Real, total::Real, fraction::Real)
    budget = fraction * total
    c = floor(Int, budget / peak)
    # The division may round across an integer; the defining inequality decides.
    while c > 0 && c * peak > budget
        c -= 1
    end
    while (c + 1) * peak <= budget
        c += 1
    end
    return c
end

"""
    template_members(template::AbstractDict, repository::AbstractString) -> Vector{NamedTuple}

The members of a batch config or array manifest: per member its `name` (the config's file
stem), `replicates` and `cycles` (`[run] cycles` of its config, a path relative to
`repository` or absolute).
"""
function template_members(template::AbstractDict, repository::AbstractString)
    entries = haskey(template, "phases") ? [m for phase in template["phases"] for m in phase["members"]] : template["members"]
    return [
        (; name = splitext(basename(m["config"]))[1], replicates = m["replicates"], cycles = TOML.parsefile(joinpath(repository, m["config"]))["run"]["cycles"])
            for m in entries
    ]
end

"""
    criterion(name::AbstractString, evaluated::Bool, passed::Bool, value::Any, limit::Any, detail::AbstractString, absent::AbstractString) -> Vector{Any}

A criteria.csv row: "pass" or "fail" by `passed` with `value` and `detail` if
`evaluated`; otherwise "not evaluated", no value, and `absent` (what is missing) as the
detail.
"""
function criterion(name::AbstractString, evaluated::Bool, passed::Bool, value::Any, limit::Any, detail::AbstractString, absent::AbstractString)
    evaluated || return Any[name, "not evaluated", missing, limit, absent]
    return Any[name, passed ? "pass" : "fail", value, limit, detail]
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Write the pilot report of the config at `config_path` (`report_settings`) from the run
directories in `root` into a new run directory, and return it. Outputs:
- `runs.csv`: per listed run directory (runs in order, mac before cluster) its
  completeness (P1, `completeness`) and, if complete, machine, total memory, peak
  resident memory and its ratio to the array task's request (`[job] memory_bytes` of the
  manifest template), load and build times, Newton solve (`css_timing.csv` row 0) and
  initial-state times (all of `css_timing.csv`), start-up (their sum), mean wall time per
  cycle after the warm-up, wall time per simulate call (segment) after the warm-up, total
  compilation time, bytes of the directory and per cycle, the largest residual over its
  bound (P2) and whether every residual is within bound + B_fp, the largest |Σy - 1| of
  its saved states (P3), and Newton's convergence (`converged` of the steady row);
- `pairs.csv`: per configured pair (layout P6, hold P9, restart P4) and per stem run on
  both machines (P10), the largest per-cycle differences of Pu, Re and E_T and
  the plant rule (each reference atol over `plant_rule_divisor`; over `machines_divisor`
  for machines), and for a restart whether every common cycles.csv row is identical;
- `coverage.csv`: P11 per complete run (`coverage_row`);
- `projection.csv`: per machine with complete runs of the launch kind (`launch_kind`), from
  the median start-up and the mean wall time per cycle after the warm-up pooled over those
  runs: the projected time of each member of the batch template (run time = start-up +
  cycles × cost × slowdown) and of each configured set, the total, and the makespan, on
  the Mac at the launch concurrency (`ceil(runs / c)` × run time), on the cluster one run
  time. The slowdown is `concurrency_slowdown` on the Mac when the launch concurrency
  exceeds the pilot's (`pilot_concurrency` of `[inputs] pilot_batch`), since the pilot
  measured its cost at its own concurrency; 1 otherwise and on the cluster;
- `launch.csv`, `launch_batch.toml` and `launch_manifest.toml` (Sec. 2.13): the Mac
  concurrency, the smaller of `max_concurrency` and the memory-limited value from the
  largest peak of the complete Mac runs at `memory_fraction` of the Mac's memory, with the
  pilot's concurrency, the slowdown applied and the number of runs the cost pools; the
  member timeout, `timeout_factor` × the longest projected member on the Mac, in whole s;
  the array task's memory, the largest peak of the complete cluster runs (of the Mac runs
  where there is none, said in `basis`) over `memory_fraction`, in whole MiB, and its
  walltime, `timeout_factor` × the longest member at those runs' cost without slowdown, in
  whole s. The two files are the templates with these values;
- `criteria.csv`: P1-P10 pass, fail or not evaluated, P11 reported. P5 over every listed
  run on the Newton route (`newton_problem`); P8 (Mac) only if a set was projected on the
  Mac, P8 (cluster) only if a member or set was projected on the cluster.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = report_settings(config, root, repository)
    apply_execution(config)
    limits = settings.limits
    batch_template = TOML.parsefile(settings.batch_template)
    manifest_template = TOML.parsefile(settings.manifest_template)
    job_memory = manifest_template["job"]["memory_bytes"]
    summaries = [
        (run.stem, machine, run.directories[machine], run_summary(joinpath(root, run.directories[machine]), job_memory, limits.b_fp))
            for run in settings.runs for machine in MACHINES if haskey(run.directories, machine)
    ]
    run = start_run("mpc_training_report", config_path; root, repository, purpose = "pilot report, not a model result")

    write_output(run, "runs.csv", csv_text(RUNS_HEADER, [runs_row(stem, m, name, s) for (stem, m, name, s) in summaries]))
    complete = [(stem, m, s) for (stem, m, _, s) in summaries if s.complete]
    on = (machine::AbstractString) -> [s for (_, m, s) in complete if m == machine]
    find = (stem::AbstractString, machine::AbstractString) -> only((stem, m, s) for (st, m, _, s) in summaries if st == stem && m == machine)

    # Each configured pair on every machine with a run of both its stems (P4 on each machine,
    # plan Sec. 2.3); the settings require at least one.
    on_machine = (stem::AbstractString, machine::AbstractString) -> any(r -> r.stem == stem && haskey(r.directories, machine), settings.runs)
    pair_results = Tuple{String, NamedTuple}[]
    for pair in settings.pairs, machine in MACHINES
        on_machine(pair.first, machine) && on_machine(pair.second, machine) || continue
        push!(pair_results, (pair.kind, pair_row(pair.kind, find(pair.first, machine), find(pair.second, machine), limits.plant_rule)))
    end
    for r in settings.runs
        all(m -> haskey(r.directories, m), MACHINES) || continue
        push!(pair_results, ("machines", pair_row("machines", find(r.stem, "mac"), find(r.stem, "cluster"), limits.machines_rule)))
    end
    write_output(run, "pairs.csv", csv_text(PAIRS_HEADER, [result.row for (_, result) in pair_results]))

    coverage_header = [
        "stem", "machine", "cycles_used", "cells_hit", "cells", "coverage_fraction", "perturbation_share_t_ads",
        "perturbation_share_P_I", "corr_t_ads_y_feed_mean", "corr_t_ads_inventory_CO2", "inventory_CO2_min_mol",
        "inventory_CO2_max_mol",
    ]
    for lag in settings.lags, name in ("Pu", "Re", "y_feed_mean", "v_feed_mean")
        push!(coverage_header, "autocorr_$(name)_lag$lag")
    end
    write_output(run, "coverage.csv", csv_text(coverage_header, [coverage_row(stem, m, s, settings.bins, settings.lags) for (stem, m, s) in complete]))

    # Costs per machine, pooled over the complete runs of the launch kind; the Mac
    # concurrency and the projections.
    members = template_members(batch_template, repository)
    cost = Dict{String, NamedTuple}()
    for machine in MACHINES
        runs = filter(s -> launch_kind(s.settings), on(machine))
        isempty(runs) && continue
        walls = reduce(vcat, (s.walls for s in runs))
        cost[machine] = (; startup = median([s.startup for s in runs]), per_cycle = sum(walls) / length(walls), runs = length(runs))
    end
    mac_runs = on("mac")
    mac = if isempty(mac_runs)
        nothing
    else
        totals = unique(s.total_memory for s in mac_runs)
        length(totals) == 1 || throw(ArgumentError("the complete Mac runs recorded different total memory $(repr(totals)) bytes"))
        peak = maximum(s.maxrss for s in mac_runs)
        c_memory = memory_limited_concurrency(peak, only(totals), limits.memory_fraction)
        c = min(limits.max_concurrency, c_memory)
        # The pilot measured its per-cycle cost at its own concurrency; above it, the
        # launch's processes slow each other down (plan Sec. 2.12).
        (; peak, total = only(totals), c_memory, c, slowdown = c > settings.pilot_concurrency ? limits.concurrency_slowdown : 1.0)
    end
    slowdown = (machine::AbstractString) -> machine == "mac" ? mac.slowdown : 1.0
    run_time = (machine::AbstractString, cycles::Integer) -> cost[machine].startup + cycles * (cost[machine].per_cycle * slowdown(machine))
    projection_rows = Vector{Any}[]
    mac_total = 0.0
    longest = Dict{String, Float64}()
    cluster_longest = 0.0
    projected = Dict(machine => false for machine in MACHINES)
    mac_sets = false
    for machine in MACHINES
        haskey(cost, machine) || continue
        c = machine == "mac" ? mac.c : missing
        makespan = (runs::Integer, time::Real) -> machine == "cluster" ? time : (c >= 1 ? cld(runs, c) * time : missing)
        for m in members
            time = run_time(machine, m.cycles)
            longest[machine] = max(get(longest, machine, 0.0), time)
            push!(projection_rows, Any["member", m.name, m.replicates, m.cycles, machine, cost[machine].startup, cost[machine].per_cycle, slowdown(machine), time, m.replicates * time, c, makespan(m.replicates, time)])
            machine == "cluster" && (cluster_longest = max(cluster_longest, time))
            projected[machine] = true
        end
        for set in settings.projection
            time = run_time(machine, set.cycles)
            span = makespan(set.runs, time)
            machine == "mac" && (mac_total = span === missing ? missing : mac_total + span; mac_sets = true)
            machine == "cluster" && (cluster_longest = max(cluster_longest, time))
            projected[machine] = true
            push!(projection_rows, Any["set", set.name, set.runs, set.cycles, machine, cost[machine].startup, cost[machine].per_cycle, slowdown(machine), time, set.runs * time, c, span])
        end
    end
    write_output(run, "projection.csv", csv_text(PROJECTION_HEADER, projection_rows))

    launch_rows = Vector{Any}[]
    pilot_c = settings.pilot_concurrency
    if mac === nothing
        push!(launch_rows, Any["mac", missing, missing, missing, missing, pilot_c, missing, missing, missing, missing, missing, missing, "not measured: no complete mac run", ""])
    elseif !haskey(longest, "mac")
        reason = haskey(cost, "mac") ? "no member in the batch template" : "no complete mac run of the launch kind"
        push!(launch_rows, Any["mac", mac.peak, mac.total, mac.c_memory, mac.c, pilot_c, mac.slowdown, get(cost, "mac", (; runs = 0)).runs, missing, missing, missing, missing, "not projected: $reason", ""])
    else
        timeout = ceil(Int, limits.timeout_factor * longest["mac"])
        written = ""
        if mac.c >= 1
            batch = deepcopy(batch_template)
            foreach(phase -> phase["concurrency"] = mac.c, batch["phases"])
            batch["member_timeout"] = timeout
            written = "launch_batch.toml"
            header = "# Launch batch (Sec. 2.13) written by experiments/mpc_training_report.jl from the pilot runs: launch.csv.\n"
            write_output(run, written, header * sprint(io -> TOML.print(io, batch; sorted = true)))
        end
        push!(launch_rows, Any["mac", mac.peak, mac.total, mac.c_memory, mac.c, pilot_c, mac.slowdown, cost["mac"].runs, longest["mac"], timeout, missing, missing, "mac pilot runs", written])
    end
    basis_machine = isempty(on("cluster")) ? "mac" : "cluster"
    if isempty(on(basis_machine)) || !haskey(cost, basis_machine) || isempty(members)
        reason = isempty(on(basis_machine)) ? "not measured: no complete run" : "not projected: no complete $basis_machine run of the launch kind or no member"
        push!(launch_rows, Any["cluster", missing, missing, missing, missing, missing, missing, missing, missing, missing, missing, missing, reason, ""])
    else
        peak = maximum(s.maxrss for s in on(basis_machine))
        memory = MIB * ceil(Int, peak / (limits.memory_fraction * MIB))
        # One array task per core: the longest member at the basis runs' own cost, without
        # the Mac's concurrency slowdown.
        task_longest = maximum(cost[basis_machine].startup + m.cycles * cost[basis_machine].per_cycle for m in members)
        walltime = ceil(Int, limits.timeout_factor * task_longest)
        manifest = deepcopy(manifest_template)
        manifest["job"] = Dict{String, Any}("memory_bytes" => memory, "walltime_s" => walltime)
        header = "# Launch array manifest (Sec. 2.13) written by experiments/mpc_training_report.jl from the pilot runs: launch.csv.\n"
        write_output(run, "launch_manifest.toml", header * sprint(io -> TOML.print(io, manifest; sorted = true)))
        basis = basis_machine == "cluster" ? "cluster pilot runs" : "mac pilot runs: no complete cluster run"
        push!(launch_rows, Any["cluster", peak, missing, missing, missing, missing, 1.0, cost[basis_machine].runs, task_longest, missing, memory, walltime, basis, "launch_manifest.toml"])
    end
    write_output(run, "launch.csv", csv_text(LAUNCH_HEADER, launch_rows))

    # The criteria of Sec. 2.12.
    listed = [(stem, m, s) for (stem, m, _, s) in summaries]
    incomplete = [(stem, m, s) for (stem, m, s) in listed if !s.complete]
    rows = Vector{Any}[]
    push!(rows, criterion("P1", !isempty(listed), isempty(incomplete), length(incomplete), 0, join(("$stem ($m): $(join(s.problems, "; "))" for (stem, m, s) in incomplete), "; "), "no run directory listed"))
    runs_complete = last.(complete)
    push!(rows, criterion("P2", !isempty(runs_complete), all(s -> s.within, runs_complete), isempty(runs_complete) ? missing : maximum(s -> s.max_ratio, runs_complete), missing, "", "no complete run"))
    tolerance = CO2CaptureAdsorptionModels.MOLE_FRACTION_SUM_TOLERANCE
    departure = isempty(runs_complete) ? missing : maximum(s -> s.departure, runs_complete)
    push!(rows, criterion("P3", !isempty(runs_complete), departure !== missing && departure <= tolerance, departure, tolerance, "", "no complete run"))
    pair_criterion = function (name::AbstractString, kind::AbstractString, field::Symbol, absent::AbstractString)
        evaluated = [r for (k, r) in pair_results if k == kind && getfield(r, field) !== missing]
        failed = [r for r in evaluated if !getfield(r, field)]
        detail = join(("$(r.row[2])/$(r.row[3])" for r in failed), "; ")
        return criterion(name, !isempty(evaluated), isempty(failed), length(failed), 0, detail, absent)
    end
    push!(rows, pair_criterion("P4", "restart", :identical, "no restart pair"))
    # P5 over every listed run on the Newton route, complete or not: one steady row in
    # css.csv, converged, and no fallback that reached its cap.
    newton_runs = [(stem, m, s.css_outcome) for (stem, m, s) in listed if s.css_outcome !== missing]
    newton_failed = [(stem, m, newton_problem(n)) for (stem, m, n) in newton_runs if !isempty(newton_problem(n))]
    push!(rows, criterion("P5", !isempty(newton_runs), isempty(newton_failed), length(newton_failed), 0, join(("$stem ($m): $why" for (stem, m, why) in newton_failed), "; "), "no run on the Newton route"))
    push!(rows, pair_criterion("P6", "layout", :within, "no layout pair"))
    ratio = isempty(runs_complete) ? missing : maximum(s -> s.maxrss_over_job, runs_complete)
    push!(rows, criterion("P7", !isempty(runs_complete), ratio !== missing && ratio <= limits.memory_fraction, ratio, limits.memory_fraction, "", "no complete run"))
    qos_limit = limits.qos_fraction * limits.qos_walltime
    push!(rows, criterion("P8 (cluster)", projected["cluster"], cluster_longest <= qos_limit, cluster_longest, qos_limit, "", "no member or set projected on the cluster"))
    push!(rows, criterion("P8 (Mac)", mac_sets, mac_total !== missing && mac_total <= limits.mac_total_limit, mac_total, limits.mac_total_limit, "", "no set projected on the Mac"))
    push!(rows, pair_criterion("P9", "hold", :within, "no hold pair"))
    push!(rows, pair_criterion("P10", "machines", :within, "no run on both machines"))
    push!(rows, Any["P11", "reported", missing, missing, "coverage.csv"])
    write_output(run, "criteria.csv", csv_text(CRITERIA_HEADER, rows))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/mpc_training_report.jl <config.toml>")
    main(only(ARGS))
end
