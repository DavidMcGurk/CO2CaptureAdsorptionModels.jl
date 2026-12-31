# Report of the Mac validation of the real-time design (docs/plans/mpc-closed-loop-harness.md,
# amendment 2 of 2026-12-30, design 7, W44; runs and report agreed with the user on
# 2026-12-31): the two measured-delay runs on the idle Mac against their drawn-delay twins on
# the cluster, judged by the thresholds set before the runs. Reads finished runs, from the Mac
# launcher batch and the twins' array check by their IDs and the 12 s timing report by its
# run ID, and writes only into its own run directory:
#
#     julia --project experiments/realtime_check_report.jl experiments/configs/realtime_check_report.toml
#
# Outputs: inputs.toml (the tracked files read, with their SHA-256, and the IDs and values
# used), comparison.csv (the three criteria with their values, limits and pass or fail, and
# the verdict) and cycles.csv (Pu, Re and Re_omega per cycle of each pair, no threshold).
# Delays in s; purity, recovery and Re_omega are fractions.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using TOML: TOML

# Base.include: the reports are included into a bare Module() by the tests.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "execution.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "report_inputs.jl"))

const TOP_ENTRIES = ("seed", "execution", "inputs", "batches", "criteria")
const INPUT_ENTRIES = ("run_list", "timing_report")
const BATCH_ENTRIES = ("mac", "cluster")
const CRITERIA_ENTRIES = ("mean_tolerance_s", "p90_tolerance_s", "overrun_tail")
const REPLICATE_SUFFIX = "-r1"
const COMPARISON_HEADER = ["criterion", "measured", "drawn", "limit", "pass"]
const CYCLES_HEADER = ["draw", "cycle", "Pu_measured", "Pu_drawn", "Re_measured", "Re_drawn", "Re_omega_measured", "Re_omega_drawn"]

"""
    report_settings(config::AbstractDict) -> NamedTuple{(:inputs, :batches, :criteria)}

The checked settings of a report config: `[inputs]` `run_list` (the tracked run list of the
validation set, relative to the repository) and `timing_report` (the run ID of the 12 s
decision-timing report); `[batches]` `mac` (the launcher batch of the measured runs) and
`cluster` (the array check of the drawn twins), run IDs; `[criteria]` `mean_tolerance_s`
(s), `p90_tolerance_s` (s) and `overrun_tail` (1), each finite and positive, the tail below
1. Refuses, naming it, an unknown or missing entry and an empty or `"pending"` ID.
"""
function report_settings(config::AbstractDict)
    check_known_entries(config, TOP_ENTRIES; table_name = "the top level")
    inputs = config_table(config, "inputs")
    check_known_entries(inputs, INPUT_ENTRIES; table_name = "inputs")
    batches = config_table(config, "batches")
    check_known_entries(batches, BATCH_ENTRIES; table_name = "batches")
    for (label, table, entries) in (("inputs", inputs, INPUT_ENTRIES), ("batches", batches, BATCH_ENTRIES)), entry in entries
        value = get(table, entry, nothing)
        (value isa AbstractString && !isempty(value) && value != "pending") ||
            throw(ArgumentError("[$label] $entry = $(repr(value)): name it (a run ID or a tracked path)"))
    end
    criteria = config_table(config, "criteria")
    check_known_entries(criteria, CRITERIA_ENTRIES; table_name = "criteria")
    values = map(CRITERIA_ENTRIES) do entry
        value = get(criteria, entry, nothing)
        (value isa Real && !(value isa Bool) && isfinite(value) && value > 0) ||
            throw(ArgumentError("[criteria] $entry = $(repr(value)) must be a finite positive number"))
        Float64(value)
    end
    values[3] < 1 || throw(ArgumentError("[criteria] overrun_tail = $(values[3]) must be below 1"))
    return (;
        inputs = (; run_list = String(inputs["run_list"]), timing_report = String(inputs["timing_report"])),
        batches = (; mac = String(batches["mac"]), cluster = String(batches["cluster"])),
        criteria = NamedTuple{Symbol.(CRITERIA_ENTRIES)}(values),
    )
end

"""
    quantile_linear(d::AbstractVector{<:Real}, q::Real) -> Real

The `q` quantile of `d` by linear interpolation between order statistics (R type 7, the
definition of `Statistics.quantile`): with `d` sorted and h = (n − 1) q + 1, d[⌊h⌋] + (h −
⌊h⌋)(d[⌊h⌋ + 1] − d[⌊h⌋]). Refuses an empty `d` and a `q` outside [0, 1].
"""
function quantile_linear(d::AbstractVector{<:Real}, q::Real)
    isempty(d) && throw(ArgumentError("no values to take a quantile of"))
    0 <= q <= 1 || throw(ArgumentError("quantile $q is outside [0, 1]"))
    sorted = sort(d)
    h = (length(sorted) - 1) * q + 1
    lo = floor(Int, h)
    lo == length(sorted) && return sorted[end]
    return sorted[lo] + (h - lo) * (sorted[lo + 1] - sorted[lo])
end

"""
    overrun_limit(n::Integer, p::Real, tail::Real) -> Int

The largest k with P(X ≥ k) > `tail` for X ~ Binomial(`n`, `p`) (design 7, criterion iii):
the most overruns among n measured decisions that the drawn delay's overrun rate p
explains. P(X ≥ 0) = 1, so the limit is at least 0.
"""
function overrun_limit(n::Integer, p::Real, tail::Real)
    n >= 0 || throw(ArgumentError("n = $n decisions must not be negative"))
    0 <= p <= 1 || throw(ArgumentError("overrun rate p = $p is outside [0, 1]"))
    pmf = [binomial(big(n), k) * big(p)^k * (1 - big(p))^(n - k) for k in 0:n]
    limit = 0
    for k in 0:n
        sum(pmf[(k + 1):end]) > tail && (limit = k)
    end
    return limit
end

"""
    compare_delays(measured::AbstractVector{<:Real}, drawn::AbstractVector{<:Real}, measured_overruns::Integer, drawn_overruns::Integer, p::Real, criteria::NamedTuple) -> NamedTuple

Design 7's three criteria on the timed delays (s) of the measured and drawn runs: (i) |mean
measured − mean drawn| ≤ `mean_tolerance_s`; (ii) |90th percentile measured − 90th
percentile drawn| ≤ `p90_tolerance_s` (`quantile_linear`); (iii) the measured overruns at
most `overrun_limit(length(measured), p, overrun_tail)`. The drawn overruns are reported,
not judged. Returns the values, the limit, each criterion's pass and `pass`, all three.
"""
function compare_delays(
        measured::AbstractVector{<:Real}, drawn::AbstractVector{<:Real}, measured_overruns::Integer, drawn_overruns::Integer,
        p::Real, criteria::NamedTuple,
    )
    mean = (d::AbstractVector{<:Real}) -> sum(d) / length(d)
    mean_measured, mean_drawn = mean(measured), mean(drawn)
    p90_measured, p90_drawn = quantile_linear(measured, 0.9), quantile_linear(drawn, 0.9)
    limit = overrun_limit(length(measured), p, criteria.overrun_tail)
    mean_pass = abs(mean_measured - mean_drawn) <= criteria.mean_tolerance_s
    p90_pass = abs(p90_measured - p90_drawn) <= criteria.p90_tolerance_s
    overrun_pass = measured_overruns <= limit
    return (;
        mean_measured, mean_drawn, p90_measured, p90_drawn, measured_overruns, drawn_overruns, overrun_limit = limit,
        n_measured = length(measured), n_drawn = length(drawn), mean_pass, p90_pass, overrun_pass,
        pass = mean_pass && p90_pass && overrun_pass,
    )
end

"""
    timed_decisions(directory::AbstractString) -> NamedTuple{(:d, :overruns)}

The delays d_s (s) of the run's timed decisions, the rows of its decisions.csv with a `d_s`,
and the number of them whose `status` is `overrun`. Refuses an incomplete file and a row
whose `d_s` is not a number.
"""
function timed_decisions(directory::AbstractString)
    rows = read_table(joinpath(directory, "decisions.csv"); complete = true)
    timed = [r for r in rows if !isempty(r["d_s"])]
    d = map(timed) do r
        value = tryparse(Float64, r["d_s"])
        value === nothing && throw(ArgumentError("$(basename(directory)): d_s = $(repr(r["d_s"])) is not a number"))
        value
    end
    return (; d, overruns = count(r -> r["status"] == "overrun", timed))
end

"""
    cycle_outcomes(directory::AbstractString) -> Vector{NTuple{4, Any}}

Per row of the run's cycles.csv: (cycle, Pu, Re, Re_omega).
"""
function cycle_outcomes(directory::AbstractString)
    rows = read_table(joinpath(directory, "cycles.csv"); complete = true)
    return [(parse(Int, r["cycle"]), parse(Float64, r["Pu"]), parse(Float64, r["Re"]), parse(Float64, r["Re_omega"])) for r in rows]
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Write the report of the config at `config_path` (`report_settings`) into a new run directory
under `root` and return it. Each run of the tracked run list is read from its batch (the
Mac batch for `mode = "measured"`, the array check for `"drawn"`) by its stem with `-r1`;
it must be a finished run on a clean tree on origin/main whose config.toml is byte for byte
its tracked config. p is the timing report's `[drawn_delay] overrun_rate_upper_95`. The
timed decisions of both draws are pooled per mode for the criteria (`compare_delays`);
cycles.csv pairs each draw's measured and drawn cycles by cycle number. Inputs are checked
before the run directory is made.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = report_settings(config)
    apply_execution(config)
    run_list_path = tracked_file(repository, settings.inputs.run_list)
    run_list = TOML.parsefile(run_list_path)
    t_solve = TOML.parsefile(joinpath(root, settings.inputs.timing_report, "t_solve.toml"))
    p = t_solve["drawn_delay"]["overrun_rate_upper_95"]
    batches = (; measured = load_batch(root, settings.batches.mac), drawn = load_batch(root, settings.batches.cluster))
    runs = Dict{Tuple{String, String}, NamedTuple}()
    config_paths = String[]
    for entry in run_list["runs"]
        mode = entry["mode"]
        mode in ("measured", "drawn") || throw(ArgumentError("$(settings.inputs.run_list): run $(entry["stem"]) has mode $(repr(mode))"))
        run = batch_run(root, getfield(batches, Symbol(mode)), entry["stem"] * REPLICATE_SUFFIX)
        check_clean(run.run_id, run.provenance)
        push!(config_paths, entry["config"])
        file_sha256(joinpath(run.directory, "config.toml")) == file_sha256(tracked_file(repository, entry["config"])) ||
            throw(ArgumentError("run $(run.run_id): config.toml is not $(entry["config"])"))
        draw = splitext(basename(entry["source"]))[1]
        runs[(draw, mode)] = (; run_id = run.run_id, directory = run.directory)
    end
    draws = sort!(unique(first.(collect(keys(runs)))))
    for draw in draws, mode in ("measured", "drawn")
        haskey(runs, (draw, mode)) || throw(ArgumentError("$(settings.inputs.run_list): no $mode run of $draw"))
    end
    timed = Dict(key => timed_decisions(run.directory) for (key, run) in runs)
    pooled = (mode::AbstractString) -> reduce(vcat, [timed[(draw, mode)].d for draw in draws])
    overruns = (mode::AbstractString) -> sum(timed[(draw, mode)].overruns for draw in draws)
    result = compare_delays(pooled("measured"), pooled("drawn"), overruns("measured"), overruns("drawn"), p, settings.criteria)
    c = settings.criteria
    comparison = [
        Any["mean_s", result.mean_measured, result.mean_drawn, c.mean_tolerance_s, result.mean_pass],
        Any["p90_s", result.p90_measured, result.p90_drawn, c.p90_tolerance_s, result.p90_pass],
        Any["overruns", result.measured_overruns, result.drawn_overruns, result.overrun_limit, result.overrun_pass],
        Any["decisions", result.n_measured, result.n_drawn, nothing, nothing],
        Any["verdict", nothing, nothing, nothing, result.pass],
    ]
    cycles = Vector{Any}[]
    for draw in draws
        measured = Dict(o[1] => o for o in cycle_outcomes(runs[(draw, "measured")].directory))
        drawn = Dict(o[1] => o for o in cycle_outcomes(runs[(draw, "drawn")].directory))
        for k in sort!(collect(intersect(keys(measured), keys(drawn))))
            m, d = measured[k], drawn[k]
            push!(cycles, Any[draw, k, m[2], d[2], m[3], d[3], m[4], d[4]])
        end
    end

    run = start_run(
        "realtime_check_report", config_path; root, repository,
        purpose = "report of the Mac validation of the real-time design; reads finished runs, not a model run",
    )
    entries = Dict{String, Any}(
        "results_root" => abspath(root), "mac_batch" => settings.batches.mac, "cluster_check" => settings.batches.cluster,
        "timing_report" => settings.inputs.timing_report, "overrun_rate_upper_95" => p,
        "runs" => Dict(draw * "_" * mode => runs[(draw, mode)].run_id for draw in draws for mode in ("measured", "drawn")),
    )
    write_output(run, "inputs.toml", inputs_text(repository, [settings.inputs.run_list; config_paths]; entries))
    write_output(run, "comparison.csv", csv_text(COMPARISON_HEADER, comparison))
    write_output(run, "cycles.csv", csv_text(CYCLES_HEADER, cycles))
    finish_run(run)
    return run.directory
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

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/realtime_check_report.jl <config.toml>")
    main(only(ARGS))
end
