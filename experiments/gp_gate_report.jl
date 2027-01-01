# The ESCAPE gate report of the PSE Gaussian processes (docs/plans/pse-gaussian-processes.md,
# question 16 (a)-(d); test list 21, Sec. 11.21): applies the gate rule to the candidates
# M2, M3 and M4 and writes the verdict with its evidence. Per candidate the config names,
# under the results root, a run of experiments/gp_single_decisions_report.jl, the
# experiments/gp_evaluate.jl run of the candidate's Pu fit and the Mac timing run of
# experiments/gp_single_decisions.jl. The member runs of each report are pooled again with
# the report's own functions, because the report writes no per-state values; states are
# paired across reports (the two parts of the kept array) by state key. Writes gate.csv,
# differences.csv, verdict.toml and inputs.toml. Loads no simulation code. Every row is
# labelled "perfect state information".
#
#     julia --project experiments/gp_gate_report.jl experiments/configs/gp/gate_report_<name>.toml

# The single-decision report's pooling, rates, recovery and resampled means, so that the
# gate reads the member runs exactly as the report does. Its `main` runs only when
# gp_single_decisions_report.jl is the program.
module DecisionsReport
    Base.include(@__MODULE__, joinpath(@__DIR__, "gp_single_decisions_report.jl"))
end

using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using StableRNGs: StableRNG
using TOML: TOML
# Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "report_inputs.jl"))

const GATE_TOP = ("seed", "state_source", "rule", "candidates")
const GATE_RULE = (
    "alpha", "max_violation_rate", "reported_alphas", "coverage_level", "coverage_range", "max_decision_s", "workers",
    "blas_threads",
)
const GATE_INPUTS = ("decisions_report", "evaluation", "timing")
# Question 16 (d): the candidates. Question 16 (a): the gate judges the full-state results.
const GATE_CANDIDATES = ("M2", "M3", "M4")
const GATE_STATE_SOURCE = "full_state"
# Question 16 (b): the calibration criterion is on Pu's interval.
const GATE_OUTPUT = "Pu"
const GATE_OUTPUTS = ("Pu", "Re", "beta")
const GATE_LABEL = "perfect state information"
const GATE_REFERENCE = "physics"

"""
    GATE_HEADER, DIFFERENCE_HEADER -> Vector{String}

The columns of gate.csv (per candidate: the realised violation rate at alpha (1) with its
interval, states and violations; the Pu coverage median (1); the largest decision time
over every margin and at alpha (s); the mean realised Re_omega at psi_alpha (1) with its
interval; each criterion and the overall qualification; the input and fit run IDs) and of
differences.csv (per pair of qualifying candidates: the mean over the paired states of
Re_omega(a) - Re_omega(b) at psi_alpha (1) with its interval).
"""
const GATE_HEADER = [
    "model", "qualifies", "alpha", "states", "violations", "rate", "rate_lower", "rate_upper", "qualifies_rate",
    "coverage_median", "qualifies_calibration", "max_decision_s", "max_decision_s_alpha", "qualifies_time", "Re_omega_mean",
    "Re_omega_lower", "Re_omega_upper", "decisions_report", "evaluation_run", "timing_run", "fit_Pu", "fit_Re", "fit_beta", "B",
    "seed", "state_source", "label",
]
const DIFFERENCE_HEADER = [
    "model_a", "model_b", "alpha", "states", "mean_difference", "lower", "upper", "B", "seed", "state_source", "label",
]

"""
    results_run_id(path::Any, what::AbstractString) -> String

The run ID of a config entry `results/<run ID>`; an `ArgumentError` naming `what`
otherwise.
"""
function results_run_id(path::Any, what::AbstractString)
    parts = path isa AbstractString ? splitpath(path) : String[]
    ok = length(parts) == 2 && parts[1] == "results" && !(parts[2] in (".", ".."))
    ok || throw(ArgumentError("config $what: $(repr(path)) must be results/<run ID>"))
    return String(parts[2])
end

"""
    real_entry(table::AbstractDict, name::AbstractString) -> Float64

The number `table[name]`; an `ArgumentError` naming the entry otherwise.
"""
function real_entry(table::AbstractDict, name::AbstractString)
    value = table[name]
    (value isa Real && !(value isa Bool)) || throw(ArgumentError("config [rule]: $name must be a number, got $(repr(value))"))
    return Float64(value)
end

"""
    count_entry(table::AbstractDict, name::AbstractString) -> Int

The integer `table[name]`, at least 1; an `ArgumentError` naming the entry otherwise.
"""
function count_entry(table::AbstractDict, name::AbstractString)
    value = table[name]
    (value isa Integer && !(value isa Bool) && value >= 1) ||
        throw(ArgumentError("config [rule]: $name must be an integer >= 1, got $(repr(value))"))
    return Int(value)
end

"""
    gate_settings(config::AbstractDict) -> NamedTuple

The checked config: `seed`, `state_source` (only "full_state", question 16 (a)), `rule`
(`alpha`, `max_violation_rate`, `reported_alphas`, `coverage_level`, `coverage_range`
(lo, hi), `max_decision_s` (s), `workers`, `blas_threads`; the thresholds of question 16
(a)-(c), read from the config and never typed in the script) and `candidates` (model =>
`(; decisions_report, evaluation, timing)` run IDs, exactly M2, M3 and M4, question 16
(d)). `ArgumentError` naming the entry for an unknown or missing entry, another state
source, another candidate or an input that is not `results/<run ID>`.
"""
function gate_settings(config::AbstractDict)
    unknown = sort!([String(k) for k in keys(config) if !(k in GATE_TOP)])
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(unknown)"))
    absent = [e for e in GATE_TOP if !haskey(config, e)]
    isempty(absent) || throw(ArgumentError("config: missing entries $(absent)"))
    seed = CO2CaptureAdsorptionModels.config_seed(config)
    config["state_source"] == GATE_STATE_SOURCE || throw(
        ArgumentError("config: state_source = $(repr(config["state_source"])); the gate judges the full-state results only (question 16 (a))"),
    )
    r = DecisionsReport.report_table(config, "rule", GATE_RULE)
    reported = r["reported_alphas"]
    (reported isa AbstractVector && all(a -> a isa Real && !(a isa Bool), reported)) ||
        throw(ArgumentError("config [rule]: reported_alphas must be a list of numbers, got $(repr(reported))"))
    range = r["coverage_range"]
    (range isa AbstractVector && length(range) == 2 && all(a -> a isa Real && !(a isa Bool), range) && range[1] <= range[2]) ||
        throw(ArgumentError("config [rule]: coverage_range must be [lo, hi] with lo <= hi, got $(repr(range))"))
    rule = (;
        alpha = real_entry(r, "alpha"), max_violation_rate = real_entry(r, "max_violation_rate"),
        reported_alphas = Float64.(reported), coverage_level = real_entry(r, "coverage_level"),
        coverage_range = (Float64(range[1]), Float64(range[2])), max_decision_s = real_entry(r, "max_decision_s"),
        workers = count_entry(r, "workers"), blas_threads = count_entry(r, "blas_threads"),
    )
    table = config["candidates"]
    table isa AbstractDict || throw(ArgumentError("config: no [candidates] table"))
    for m in sort!(collect(String.(keys(table))))
        m in GATE_CANDIDATES ||
            throw(ArgumentError("config [candidates]: $m is not a candidate; the candidates are M2, M3 and M4 (question 16 (d))"))
    end
    for m in GATE_CANDIDATES
        haskey(table, m) || throw(ArgumentError("config [candidates]: missing $m; the candidates are M2, M3 and M4 (question 16 (d))"))
    end
    candidates = Dict{String, NamedTuple}()
    for m in GATE_CANDIDATES
        # Named as the TOML table [candidates.<m>], so that a refusal names it so.
        entry = DecisionsReport.report_table(Dict("candidates.$m" => table[m]), "candidates.$m", GATE_INPUTS)
        ids = Dict(Symbol(i) => results_run_id(entry[i], "[candidates.$m] $i") for i in GATE_INPUTS)
        candidates[m] = (; decisions_report = ids[:decisions_report], evaluation = ids[:evaluation], timing = ids[:timing])
    end
    return (; seed, state_source = String(config["state_source"]), rule, candidates)
end

"""
    qualifies_rate(rate::Real, rule::NamedTuple) -> Bool

Whether a realised violation rate at alpha (1) is at most the rule's `max_violation_rate`.
Question 16 (a).
"""
qualifies_rate(rate::Real, rule::NamedTuple) = rate <= rule.max_violation_rate

"""
    qualifies_calibration(coverage::Real, rule::NamedTuple) -> Bool

Whether a per-run median coverage (1) lies in the closed `coverage_range` of the rule.
Question 16 (b).
"""
qualifies_calibration(coverage::Real, rule::NamedTuple) = rule.coverage_range[1] <= coverage <= rule.coverage_range[2]

"""
    qualifies_time(seconds::Real, rule::NamedTuple) -> Bool

Whether a largest single-decision time (s) is at most the rule's `max_decision_s`.
Question 16 (c).
"""
qualifies_time(seconds::Real, rule::NamedTuple) = seconds <= rule.max_decision_s

"""
    finished_run(root::AbstractString, id::AbstractString, what::AbstractString) -> String

The directory of the run `id` under the results root `root`, after checking that it
exists and finished (an `end_time` in its provenance.toml); `ArgumentError` naming `what`
otherwise.
"""
function finished_run(root::AbstractString, id::AbstractString, what::AbstractString)
    directory = joinpath(root, id)
    isdir(directory) || throw(ArgumentError("$what $id: no run directory $directory"))
    path = joinpath(directory, "provenance.toml")
    (isfile(path) && haskey(TOML.parsefile(path), "end_time")) ||
        throw(ArgumentError("$what $id did not finish: no end_time in its provenance.toml"))
    return directory
end

"""
    same_rows(path::AbstractString, header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> Bool

Whether the CSV file at `path` holds exactly `rows` (cells as the report writes them,
`csv_cell`) under `header`.
"""
function same_rows(path::AbstractString, header::AbstractVector{<:AbstractString}, rows::AbstractVector)
    isfile(path) || return false
    DecisionsReport.csv_fields(first(eachline(path))) == header || return false
    written = [[r[c] for c in header] for r in read_table(path; complete = true)]
    return written == [DecisionsReport.csv_cell.(row) for row in rows]
end

"""
    load_report(root::AbstractString, id::AbstractString) -> NamedTuple

The single-decision report run `id` under `root`, pooled again from its member runs:
its batches, B and seed from inputs.toml; the member runs (`member_runs`, which must be
those inputs.toml lists) and their pools by state source (`pool_members`); for the
full-state pool, if any, the state table, and the report's rates_full_state.csv and
recovery_full_state.csv checked against `rate_rows` and `recovery_rows` of the pool.
`ArgumentError` naming the report otherwise.
"""
function load_report(root::AbstractString, id::AbstractString)
    directory = finished_run(root, id, "the single-decision report")
    inputs = TOML.parsefile(joinpath(directory, "inputs.toml"))
    settings = (; seed = Int(inputs["seed"]), batches = String.(inputs["batches"]), B = Int(inputs["B"]))
    members = DecisionsReport.member_runs(settings, root)
    [m.run_id for m in members] == inputs["member_runs"] ||
        throw(ArgumentError("the single-decision report $id: its batches name other member runs than its inputs.toml"))
    pools = DecisionsReport.pool_members(members)
    pool = get(pools, GATE_STATE_SOURCE, nothing)
    table = nothing
    if pool !== nothing
        table = DecisionsReport.state_table(pool.rows)
        for (name, header, rows) in (
                ("rates_full_state.csv", DecisionsReport.RATES_HEADER, DecisionsReport.rate_rows(table, pool, settings.B, settings.seed)),
                ("recovery_full_state.csv", DecisionsReport.RECOVERY_HEADER, DecisionsReport.recovery_rows(table, pool, settings.B, settings.seed)),
            )
            same_rows(joinpath(directory, name), header, rows) ||
                throw(ArgumentError("the single-decision report $id: its $name differs from what its member runs give"))
        end
    end
    return (; id = String(id), directory, settings, members, pools, pool, table)
end

"""
    report_evidence(report::NamedTuple, m::AbstractString, rule::NamedTuple) -> NamedTuple

Candidate `m`'s evidence from its report (`load_report`): the rates_full_state.csv rows
of `m` at alpha and at each reported alpha; the mean realised Re_omega at psi_alpha of
recovery_full_state.csv; per state that is not plant-failed its realised Re_omega at
psi_alpha (`values`); the interval of the mean, the 2.5 % and 97.5 % `empirical_quantile`
of `resampled_means` on `run_resamples(n_runs, B, StableRNG(seed))` with the report's B
and seed (plan Sec. 8; SD11); and the fit run IDs of `m` in the member runs' sources.toml.
`ArgumentError` naming the candidate for a report without full-state member runs
(question 16 (a)), without model `m` or without the alphas.
"""
function report_evidence(report::NamedTuple, m::AbstractString, rule::NamedTuple)
    report.pool === nothing && throw(
        ArgumentError(
            "candidate $m: the single-decision report $(report.id) has no full_state member runs (state sources: " *
                "$(join(sort!(collect(keys(report.pools))), ", "))); the gate judges the full-state results only (question 16 (a))",
        ),
    )
    pool, table = report.pool, report.table
    m in pool.models ||
        throw(ArgumentError("candidate $m: the single-decision report $(report.id) has no rows of model $m (its models: $(join(pool.models, ", ")))"))
    for a in [rule.alpha; rule.reported_alphas]
        a in pool.alphas ||
            throw(ArgumentError("candidate $m: the single-decision report $(report.id) has no margin at alpha = $a (its alphas: $(join(pool.alphas, ", ")))"))
    end
    alpha = string(rule.alpha)
    rates = Dict((r["model"], r["alpha"]) => r for r in read_table(joinpath(report.directory, "rates_full_state.csv"); complete = true))
    recovery = only(
        r for r in read_table(joinpath(report.directory, "recovery_full_state.csv"); complete = true)
            if (r["quantity"], r["model"], r["alpha"]) == ("Re_omega", m, alpha)
    )
    kept = [k for k in table.states if !(k in table.failed)]
    values = Dict(k => parse(Float64, table.rows[k][(m, alpha)]["Re_omega_realised"]) for k in kept)
    draws = run_resamples(length(table.runs), report.settings.B, StableRNG(report.settings.seed))
    means = DecisionsReport.resampled_means(DecisionsReport.per_run(table, k -> values[k]), draws, "Re_omega")
    return (;
        rate_row = rates[(m, alpha)], reported = Dict(string(a) => rates[(m, string(a))] for a in rule.reported_alphas),
        Re_omega_mean = parse(Float64, recovery["mean"]), Re_omega_lower = empirical_quantile(means, 0.025),
        Re_omega_upper = empirical_quantile(means, 0.975), values, fits = Dict{String, String}(first(pool.members).sources["fits"][m]),
    )
end

"""
    check_reports_pair(reports::AbstractVector{<:NamedTuple}, users::AbstractDict) -> Nothing

Refuse, naming both reports and the first candidate of each (`users`: report ID =>
candidate), reports that differ from the first in their B, bootstrap seed, decisions seed
(the member configs' `seed`), states file or closed-loop config SHA-256, or set of states,
since the paired differences pair states by key with one set of draws (the two parts of
the kept array, test list 13 amended 2026-12-31).
"""
function check_reports_pair(reports::AbstractVector{<:NamedTuple}, users::AbstractDict)
    first_report = first(reports)
    fields = (r::NamedTuple) -> (
        ("B", r.settings.B), ("bootstrap seed", r.settings.seed), ("decisions seed", first(r.pool.members).config["seed"]),
        ("states_sha256", first(r.pool.members).sources["states_sha256"]),
        ("closed_loop_sha256", first(r.pool.members).sources["closed_loop_sha256"]),
    )
    for r in reports[2:end]
        names = "the single-decision reports $(first_report.id) ($(users[first_report.id])) and $(r.id) ($(users[r.id]))"
        for ((name, a), (_, b)) in zip(fields(first_report), fields(r))
            isequal(a, b) ||
                throw(ArgumentError("$names differ in their $name: $(repr(a)) and $(repr(b)); the paired differences need the same states and draws"))
        end
        Set(first_report.table.states) == Set(r.table.states) ||
            throw(ArgumentError("$names differ in their states; the paired differences need the same states"))
    end
    return nothing
end

"""
    evaluation_coverage(root::AbstractString, id::AbstractString, m::AbstractString, fits::AbstractDict, rule::NamedTuple) -> Float64

The per-run median coverage of Pu's central `rule.coverage_level` interval inside the
fit's training range, over all plants (`regions.inside.all."coverage_<level>".median` of
the evaluation run's summary.toml; plan Sec. 6), after checking that the run `id`
finished, was made with state source full_state and evaluates the Pu fit of model `m`
that the single decisions used (`fits`). `ArgumentError` naming the candidate otherwise.
Question 16 (b).
"""
function evaluation_coverage(root::AbstractString, id::AbstractString, m::AbstractString, fits::AbstractDict, rule::NamedTuple)
    directory = finished_run(root, id, "candidate $m: the evaluation run")
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    summary = TOML.parsefile(joinpath(directory, "summary.toml"))
    source = get(get(config, "inputs", Dict()), "state_source", nothing)
    source == GATE_STATE_SOURCE || throw(
        ArgumentError("candidate $m: the evaluation run $id has state_source = $(repr(source)); the gate judges the full-state results only (question 16 (a))"),
    )
    summary["output"] == GATE_OUTPUT ||
        throw(ArgumentError("candidate $m: the evaluation run $id is of output $(summary["output"]), not $GATE_OUTPUT"))
    summary["kind"] == m || throw(ArgumentError("candidate $m: the evaluation run $id is of model $(summary["kind"]), not $m"))
    summary["fit_run"] == fits[GATE_OUTPUT] || throw(
        ArgumentError(
            "candidate $m: the evaluation run $id is of the fit $(summary["fit_run"]), but the single decisions of $m used the $GATE_OUTPUT fit $(fits[GATE_OUTPUT])",
        ),
    )
    key = "coverage_$(rule.coverage_level)"
    entry = get(get(get(get(summary, "regions", Dict()), "inside", Dict()), "all", Dict()), key, Dict())
    haskey(entry, "median") ||
        throw(ArgumentError("candidate $m: the evaluation run $id has no regions.inside.all.$(repr(key)).median in summary.toml"))
    return Float64(entry["median"])
end

"""
    timing_maximum(root::AbstractString, id::AbstractString, m::AbstractString, fits::AbstractDict, closed_loop_sha256::AbstractString, rule::NamedTuple) -> NamedTuple

The largest single-decision time of model `m` (s) in the timing run `id`: `all`, over
every timed search of `m` in decision_timing.csv (every margin), and `alpha`, over its
searches at alpha; checked against decision_timing_summary.csv's `max`. Before that the
run must have finished and be a timing run under full_state, with `julia_threads` equal
to the rule's `workers` (one Julia thread per worker, test list 16) and `blas_threads`
equal to the rule's, rows of `m`, the fits of `m` that the single decisions used (`fits`)
and their closed-loop config (`closed_loop_sha256`). `ArgumentError` naming the candidate
otherwise. Question 16 (c).
"""
function timing_maximum(
        root::AbstractString, id::AbstractString, m::AbstractString, fits::AbstractDict, closed_loop_sha256::AbstractString,
        rule::NamedTuple,
    )
    directory = finished_run(root, id, "candidate $m: the timing run")
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    sources = TOML.parsefile(joinpath(directory, "sources.toml"))
    hardware = TOML.parsefile(joinpath(directory, "hardware.toml"))
    get(config, "purpose", nothing) == "timing" ||
        throw(ArgumentError("candidate $m: the run $id is not a timing run (purpose = $(repr(get(config, "purpose", nothing))))"))
    source = get(sources, "state_source", nothing)
    source == GATE_STATE_SOURCE || throw(
        ArgumentError("candidate $m: the timing run $id has state_source = $(repr(source)); the gate judges the full-state results only (question 16 (a))"),
    )
    hardware["julia_threads"] == rule.workers || throw(
        ArgumentError(
            "candidate $m: the timing run $id has julia_threads = $(hardware["julia_threads"]) in hardware.toml, not the configured workers = $(rule.workers) (question 16 (c); one Julia thread per worker)",
        ),
    )
    hardware["blas_threads"] == rule.blas_threads || throw(
        ArgumentError(
            "candidate $m: the timing run $id has blas_threads = $(hardware["blas_threads"]) in hardware.toml, not the configured blas_threads = $(rule.blas_threads) (question 16 (c))",
        ),
    )
    all_rows = read_table(joinpath(directory, "decision_timing.csv"); complete = true)
    hits = count(r -> parse(Int, r["cache_hits"]) != 0, all_rows)
    hits == 0 || throw(
        ArgumentError("candidate $m: the timing run $id has cache hits in $hits decision_timing.csv rows; question 16 (c) times decisions with the cache off"),
    )
    rows = [r for r in all_rows if r["model"] == m]
    isempty(rows) && throw(ArgumentError("candidate $m: the timing run $id has no decision_timing.csv rows of model $m"))
    timed = get(get(sources, "fits", Dict()), m, Dict())
    for o in GATE_OUTPUTS
        get(timed, o, nothing) == fits[o] || throw(
            ArgumentError("candidate $m: the timing run $id timed the $o fit $(get(timed, o, nothing)), but the single decisions of $m used $(fits[o])"),
        )
    end
    sources["closed_loop_sha256"] == closed_loop_sha256 || throw(
        ArgumentError(
            "candidate $m: the timing run $id used a closed-loop config with SHA-256 $(sources["closed_loop_sha256"]), the single decisions one with SHA-256 $closed_loop_sha256",
        ),
    )
    seconds = [parse(Float64, r["decision_s"]) for r in rows]
    at_alpha = [parse(Float64, r["decision_s"]) for r in rows if r["alpha"] == string(rule.alpha)]
    isempty(at_alpha) && throw(ArgumentError("candidate $m: the timing run $id has no decision_timing.csv rows of model $m at alpha = $(rule.alpha)"))
    summary = [parse(Float64, r["max"]) for r in read_table(joinpath(directory, "decision_timing_summary.csv"); complete = true) if r["model"] == m]
    (!isempty(summary) && maximum(summary) == maximum(seconds)) ||
        throw(ArgumentError("candidate $m: the timing run $id: the largest max of $m in decision_timing_summary.csv differs from decision_timing.csv's"))
    return (; all = maximum(seconds), alpha = maximum(at_alpha), cpu_model = string(get(hardware, "cpu_model", "")))
end

"""
    gate_choice(entries::AbstractVector{<:NamedTuple}, alpha::AbstractString) -> NamedTuple{(:chosen, :branch, :qualifying)}

The rule of question 16 (a) on `entries` (each with `model`, `qualifies`, `on_time`,
`rate` (1) and `Re_omega_mean` (1), in candidate order): several qualify, the one with the
highest mean realised Re_omega at psi_alpha, however small the difference; one qualifies,
it; none, the one with the lowest realised violation rate among the candidates within the
decision-time budget, since one over it cannot run in real time (decided by the user,
2027-01-02), and a refusal when none is within it. The rule does not decide an exact tie at
the top, so a tie is refused, naming the candidates and the value (the user, 2027-01-02).
"""
function gate_choice(entries::AbstractVector{<:NamedTuple}, alpha::AbstractString)
    qualifying = [e.model for e in entries if e.qualifies]
    if length(qualifying) >= 2
        candidates = [e for e in entries if e.qualifies]
        best = maximum(e.Re_omega_mean for e in candidates)
        top = [e.model for e in candidates if e.Re_omega_mean == best]
        length(top) == 1 || throw(
            ArgumentError(
                "the qualifying candidates $(join(top, ", ", " and ")) have the same highest mean realised Re_omega at psi_$alpha ($best); question 16 (a) does not say which to choose",
            ),
        )
        return (; chosen = only(top), branch = "several_qualify_highest_Re_omega", qualifying)
    elseif length(qualifying) == 1
        return (; chosen = only(qualifying), branch = "one_qualifies", qualifying)
    end
    timely = [e for e in entries if e.on_time]
    isempty(timely) && throw(
        ArgumentError(
            "no candidate qualifies and none of $(join([e.model for e in entries], ", ", " and ")) is within the decision-time budget; question 16 (a) as decided on 2027-01-02 chooses only among candidates within it",
        ),
    )
    lowest = minimum(e.rate for e in timely)
    top = [e.model for e in timely if e.rate == lowest]
    length(top) == 1 || throw(
        ArgumentError(
            "no candidate qualifies and $(join(top, ", ", " and ")) have the same lowest realised violation rate at alpha = $alpha ($lowest); question 16 (a) does not say which to choose",
        ),
    )
    return (; chosen = only(top), branch = "none_qualify_lowest_rate", qualifying)
end

"""
    paired_difference(runs::AbstractVector{<:AbstractString}, states::AbstractVector{<:Tuple}, a::AbstractDict, b::AbstractDict, B::Integer, seed::Integer) -> NamedTuple{(:mean, :lower, :upper, :states)}

The mean over the paired states of a[k] - b[k] (realised Re_omega at psi_alpha, 1), the
states `states` in the order of the first report, paired by state key (run, cycle, point);
and its run-level interval, the 2.5 % and 97.5 % `empirical_quantile` of
`resampled_means` of the per-run differences on `run_resamples(length(runs), B,
StableRNG(seed))`, the report's scheme (plan Sec. 8; SD11): `runs` are all runs of the
report's state table, sorted, a run without a paired state keeping an empty vector, as
the report keeps its fully plant-failed runs. Question 16 (a).
"""
function paired_difference(
        runs::AbstractVector{<:AbstractString}, states::AbstractVector{<:Tuple}, a::AbstractDict, b::AbstractDict, B::Integer,
        seed::Integer,
    )
    per_run = [Float64[a[k] - b[k] for k in states if k[1] == run] for run in runs]
    all_values = reduce(vcat, per_run)
    draws = run_resamples(length(runs), B, StableRNG(seed))
    means = DecisionsReport.resampled_means(per_run, draws, "paired difference")
    return (;
        mean = sum(all_values) / length(all_values), lower = empirical_quantile(means, 0.025), upper = empirical_quantile(means, 0.975),
        states = length(all_values),
    )
end

"""
    reference_consistency(reports::AbstractVector{<:NamedTuple}) -> Dict{String, Any}

Whether the physics-only reference rows of the distinct reports agree: the number of
states whose realised Pu or Re_omega differs between the first report and any other, and
`reference_agrees` when none does. Recorded, never used by the rule (the reference of
part 2 repeats part 1's).
"""
function reference_consistency(reports::AbstractVector{<:NamedTuple})
    first_table = first(reports).table
    reference = (t::NamedTuple, k::Tuple) -> (t.rows[k][(GATE_REFERENCE, "")]["Pu_realised"], t.rows[k][(GATE_REFERENCE, "")]["Re_omega_realised"])
    differing = count(k -> any(r -> reference(r.table, k) != reference(first_table, k), reports[2:end]), first_table.states)
    return Dict{String, Any}(
        "reference_reports" => sort!([r.id for r in reports]), "reference_compared" => length(reports) > 1,
        "reference_agrees" => differing == 0, "reference_states_differing" => differing,
    )
end

"""
    gate_evidence(settings::NamedTuple, root::AbstractString) -> NamedTuple

Every input read and checked, before any run directory: each candidate's report
(`load_report`, `report_evidence`), the reports paired (`check_reports_pair`), each
candidate's coverage (`evaluation_coverage`) and decision times (`timing_maximum`), and
the criteria. Returns `(; entries, reports, users, B, seed)`, `entries` in candidate order.
"""
function gate_evidence(settings::NamedTuple, root::AbstractString)
    rule = settings.rule
    loaded = Dict{String, NamedTuple}()
    users = Dict{String, String}()
    order = String[]
    found = Dict{String, NamedTuple}()
    for m in GATE_CANDIDATES
        id = settings.candidates[m].decisions_report
        if !haskey(loaded, id)
            loaded[id] = load_report(root, id)
            users[id] = m
            push!(order, id)
        end
        found[m] = report_evidence(loaded[id], m, rule)
    end
    reports = [loaded[id] for id in order]
    check_reports_pair(reports, users)
    entries = NamedTuple[]
    for m in GATE_CANDIDATES
        c, e = settings.candidates[m], found[m]
        report = loaded[c.decisions_report]
        coverage = evaluation_coverage(root, c.evaluation, m, e.fits, rule)
        closed_loop = first(report.pool.members).sources["closed_loop_sha256"]
        seconds = timing_maximum(root, c.timing, m, e.fits, closed_loop, rule)
        rate = parse(Float64, e.rate_row["rate"])
        on_rate, on_calibration, on_time = qualifies_rate(rate, rule), qualifies_calibration(coverage, rule), qualifies_time(seconds.all, rule)
        push!(
            entries, (;
                model = m, c.decisions_report, c.evaluation, c.timing, report, e..., rate, coverage, seconds, on_rate, on_calibration,
                on_time, qualifies = on_rate && on_calibration && on_time,
            ),
        )
    end
    return (; entries, reports, users, B = first(reports).settings.B, seed = first(reports).settings.seed)
end

"""
    gate_rows(evidence::NamedTuple, rule::NamedTuple) -> Vector{Vector{Any}}

The rows of gate.csv, one per candidate in order M2, M3, M4 (`GATE_HEADER`).
"""
function gate_rows(evidence::NamedTuple, rule::NamedTuple)
    return map(evidence.entries) do e
        Any[
            e.model, e.qualifies, string(rule.alpha), e.rate_row["states"], e.rate_row["violations"], e.rate,
            parse(Float64, e.rate_row["lower"]), parse(Float64, e.rate_row["upper"]), e.on_rate, e.coverage, e.on_calibration, e.seconds.all, e.seconds.alpha, e.on_time,
            e.Re_omega_mean, e.Re_omega_lower, e.Re_omega_upper, e.decisions_report, e.evaluation, e.timing, e.fits["Pu"],
            e.fits["Re"], e.fits["beta"], evidence.B, evidence.seed, GATE_STATE_SOURCE, GATE_LABEL,
        ]
    end
end

"""
    difference_rows(evidence::NamedTuple, qualifying::AbstractVector{<:AbstractString}, rule::NamedTuple) -> Vector{Vector{Any}}

The rows of differences.csv: per pair (a, b) of the qualifying candidates in candidate
order, `paired_difference` over the states that are plant-failed in neither candidate's
report (`DIFFERENCE_HEADER`).
"""
function difference_rows(evidence::NamedTuple, qualifying::AbstractVector{<:AbstractString}, rule::NamedTuple)
    by_model = Dict(e.model => e for e in evidence.entries)
    rows = Vector{Any}[]
    for (i, a) in enumerate(qualifying), b in qualifying[(i + 1):end]
        ea, eb = by_model[a], by_model[b]
        states = [k for k in ea.report.table.states if haskey(ea.values, k) && haskey(eb.values, k)]
        d = paired_difference(ea.report.table.runs, states, ea.values, eb.values, evidence.B, evidence.seed)
        push!(rows, Any[a, b, string(rule.alpha), d.states, d.mean, d.lower, d.upper, evidence.B, evidence.seed, GATE_STATE_SOURCE, GATE_LABEL])
    end
    return rows
end

"""
    verdict_text(settings::NamedTuple, evidence::NamedTuple, choice::NamedTuple) -> String

The text of verdict.toml: the label and state source, the chosen model, the branch of
question 16 (a), the qualifying candidates, the rule's values as used, the reported-only
rates at the other alphas (rate, interval, states, violations), the inputs of each
candidate with its fits, and the reference's consistency across the reports.
"""
function verdict_text(settings::NamedTuple, evidence::NamedTuple, choice::NamedTuple)
    rule = settings.rule
    record = Dict{String, Any}(
        "label" => GATE_LABEL, "state_source" => GATE_STATE_SOURCE, "chosen" => choice.chosen, "branch" => choice.branch,
        "qualifying" => choice.qualifying, "alpha" => rule.alpha,
        "rule" => Dict{String, Any}(
            "alpha" => rule.alpha, "max_violation_rate" => rule.max_violation_rate, "reported_alphas" => rule.reported_alphas,
            "coverage_level" => rule.coverage_level, "coverage_range" => collect(rule.coverage_range),
            "max_decision_s" => rule.max_decision_s, "workers" => rule.workers, "blas_threads" => rule.blas_threads,
        ),
        "reported" => Dict{String, Any}(
            e.model => Dict{String, Any}(
                a => Dict{String, Any}(
                    "rate" => parse(Float64, r["rate"]), "lower" => parse(Float64, r["lower"]), "upper" => parse(Float64, r["upper"]),
                    "states" => parse(Int, r["states"]), "violations" => parse(Int, r["violations"]),
                ) for (a, r) in e.reported
            ) for e in evidence.entries
        ),
        "inputs" => Dict{String, Any}(
            e.model => Dict{String, Any}(
                "decisions_report" => e.decisions_report, "evaluation" => e.evaluation, "timing" => e.timing,
                "fits" => Dict{String, Any}(e.fits), "timing_cpu_model" => e.seconds.cpu_model,
            ) for e in evidence.entries
        ),
        "consistency" => reference_consistency(evidence.reports),
    )
    return "# The ESCAPE gate (PSE GP plan, question 16): the verdict and its inputs.\n" * sprint(io -> TOML.print(io, record; sorted = true))
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Apply the gate rule of question 16 to the candidates of the config at `config_path`, with
their runs read from the results root `root` (`gate_settings`, `gate_evidence`,
`gate_choice`, paired differences), then write gate.csv, differences.csv, verdict.toml
and inputs.toml into a new run directory and return it. Every input is read and checked,
and the choice made, before the run directory is made.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    settings = gate_settings(TOML.parsefile(config_path))
    evidence = gate_evidence(settings, root)
    choice = gate_choice([(; e.model, e.qualifies, e.on_time, e.rate, e.Re_omega_mean) for e in evidence.entries], string(settings.rule.alpha))
    gate = gate_rows(evidence, settings.rule)
    differences = difference_rows(evidence, choice.qualifying, settings.rule)
    verdict = verdict_text(settings, evidence, choice)
    entries = Dict{String, Any}(
        "decisions_reports" => [r.id for r in evidence.reports], "member_runs" => [m.run_id for r in evidence.reports for m in r.members],
        "evaluation_runs" => [e.evaluation for e in evidence.entries], "timing_runs" => unique([e.timing for e in evidence.entries]),
        "B" => evidence.B, "seed" => evidence.seed,
    )
    inputs = inputs_text(repository, String[]; entries)
    run = start_run("gp_gate_report", config_path; root, repository, state_source = settings.state_source)
    write_output(run, "gate.csv", csv_text(GATE_HEADER, gate))
    write_output(run, "differences.csv", csv_text(DIFFERENCE_HEADER, differences))
    write_output(run, "verdict.toml", verdict)
    write_output(run, "inputs.toml", inputs)
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/gp_gate_report.jl <config.toml>")
    main(only(ARGS))
end
