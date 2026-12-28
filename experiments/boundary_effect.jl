# The boundary effect of January design question 16: for the saved launch states of the
# named training runs (experiments/mpc_training.jl), the controller model's one-cycle
# prediction with no segment boundary, as W19 makes it (experiments/mpc_predictions.jl
# `source_predictions`), against the prediction with the soft boundary at tau + t_solve
# that the physics-only controller places (`predicted_outcome`, src/plant/controller.jl),
# from the same restricted state, head ledger, held feed and the cycle's committed
# decision. The source runs, the controller model and the reading of a saved point are
# W19's own code, included from experiments/mpc_predictions.jl. Reads the source runs,
# never writes to them. The source runs are found in [inputs] runs_root, or, when it is
# omitted, in the results root in use (RESULTS_ROOT, else results/).
#
#     julia --project experiments/boundary_effect.jl experiments/configs/boundary_effect.toml
#
# The sample of a source run: its points.csv rows with admissible = true and
# warmup = false, in file order, every stride-th from the first ((k - 1) % stride == 0, k
# counted over those rows). A pair (point, t_solve) is computed only if the point is in
# the adsorption step and elapsed < elapsed + t_solve < t_ads (the committed t_ads of its
# cycle); otherwise it is skipped and counted.
#
# Outputs: pairs.csv (PAIRS_HEADER, one row per computed pair), summary.toml (per t_solve),
# sources.toml (the source runs read) and load_timing.toml. SI units: s, Pa; purity,
# recovery and beta are fractions.
const SCRIPT_START = time()
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
# W19's script: its config reader, source runs, controller model and saved points, and
# through it the closed-loop and training scripts' config readers and writers.
const W19 = Module(:BoundaryEffectPredictions)
Base.include(W19, joinpath(@__DIR__, "mpc_predictions.jl"))
const TRAINING = W19.TRAINING
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using TOML: TOML
const LOADED = time()

const TOP_ENTRIES = ("seed", "t_solve_s", "stride", "inputs", "controller", "execution")
# The entries of a W19 config that this experiment fixes rather than reads: the full-state
# pass, the held feed and one-cycle predictions (the design of question 16 is W19's).
const W19_FIXED = Dict{String, Any}("state_source" => "full_state", "feed_information" => "held", "cycles" => 1)
const OUTCOMES = (:Pu, :Re, :beta)
const MEDIAN_RULE = "median of |d| over the pairs of one t_solve: of an odd count the middle sorted value; of an even count (a + b) / 2, the mean of the two middle sorted values a and b"

"""
    PAIRS_HEADER -> Vector{String}

Columns of `pairs.csv`, one row per computed pair (point, t_solve): the source run's
directory name (`run_id`), the point's cycle, number and label; t_solve (s); the point's
τ (s) and elapsed time in its step (s); the committed decision (`t_ads_s`, s; `P_I_Pa`,
Pa); the predicted purity, recovery and beta (1) without and with the boundary at
elapsed + t_solve; and their differences, with - without.
"""
const PAIRS_HEADER = [
    "run_id", "cycle", "point", "label", "t_solve_s", "tau_s", "elapsed_s", "t_ads_s", "P_I_Pa",
    "Pu_without", "Re_without", "beta_without", "Pu_with", "Re_with", "beta_with", "dPu", "dRe", "dbeta",
]

"""
    boundary_settings(config::AbstractDict) -> NamedTuple

The checked config: `t_solve_s` (`Vector{Float64}`, s; non-empty, each finite and > 0,
no value twice), `stride` (an integer >= 1), and `inputs` and `numerics` as W19's
`prediction_settings` reads `[inputs]`, `[controller]` and `[execution]` (with W19's
`state_source`, `feed_information` and `cycles` fixed to the full-state, held-feed,
one-cycle predictions). Refuses an unknown entry in every table and any invalid value
with an `ArgumentError` naming the entry and value (with its unit where it has one).
Reads no source run.
"""
function boundary_settings(config::AbstractDict)
    TRAINING.check_known_entries(config, TOP_ENTRIES; table_name = "config")
    CO2CaptureAdsorptionModels.config_seed(config)
    t_solve_s = solve_times(get(config, "t_solve_s", nothing))
    stride = get(config, "stride", nothing)
    (stride isa Integer && !(stride isa Bool) && stride >= 1) ||
        throw(ArgumentError("stride must be an integer >= 1, got $(repr(stride))"))
    w19 = Dict{String, Any}(name => config[name] for name in ("seed", "inputs", "controller", "execution") if haskey(config, name))
    (; inputs, numerics) = W19.prediction_settings(merge(w19, W19_FIXED))
    return (; t_solve_s, stride = Int(stride), inputs, numerics)
end

"""
    solve_times(value::Any) -> Vector{Float64}

The config's `t_solve_s` (s): a non-empty array of finite numbers > 0 with no value
twice; an `ArgumentError` naming the offending value in s otherwise.
"""
function solve_times(value::Any)
    value isa AbstractVector || throw(ArgumentError("t_solve_s must be an array of times in s, got $(repr(value))"))
    isempty(value) && throw(ArgumentError("t_solve_s must be a non-empty array of times in s, got an empty array"))
    for t in value
        (t isa Real && !(t isa Bool) && isfinite(t) && t > 0) ||
            throw(ArgumentError("t_solve_s entries must be finite times > 0 s, got $(repr(t)) s"))
    end
    times = Float64.(value)
    allunique(times) || throw(ArgumentError("t_solve_s lists a time twice: $(join(string.(times, " s"), ", "))"))
    return times
end

"""
    boundary_computed(position::CyclePosition, decision::CycleDecision, t_solve::Real) -> Bool

Whether the pair (point at `position`, `t_solve` in s) is computed: the point is in the
adsorption step and elapsed < elapsed + t_solve < `decision.t_ads` (s), so that the
boundary lies inside the adsorption step still to come.
"""
function boundary_computed(position::CyclePosition, decision::CycleDecision, t_solve::Real)
    return position.step === :ads && position.elapsed < position.elapsed + t_solve < decision.t_ads
end

"""
    sample_points(points::AbstractVector{<:AbstractDict}, stride::Integer) -> Vector

The sample of a source run's points.csv rows `points`: those with `admissible = true` and
`warmup = false`, in file order, every `stride`-th from the first ((k - 1) % stride == 0,
k counted over those rows).
"""
function sample_points(points::AbstractVector{<:AbstractDict}, stride::Integer)
    eligible = [point for point in points if point["admissible"] == "true" && point["warmup"] == "false"]
    return [point for (k, point) in enumerate(eligible) if (k - 1) % stride == 0]
end

"""
    new_tally(t_solve_s::AbstractVector{<:Real}) -> Vector{NamedTuple}

One empty tally per value of `t_solve_s` (s): `skipped` and `identical` counters and the
absolute differences `abs_d` of the computed pairs, by outcome.
"""
function new_tally(t_solve_s::AbstractVector{<:Real})
    return [(; skipped = Ref(0), identical = Ref(0), abs_d = Dict(x => Float64[] for x in OUTCOMES)) for _ in t_solve_s]
end

"""
    source_pairs(run::CO2CaptureAdsorptionModels.Run, source::NamedTuple, settings::NamedTuple, tally::AbstractVector) -> Int

Append to `pairs.csv` the computed pairs of one source run (`W19.prediction_sources`) and
return their number, counting skipped pairs and the differences in `tally` (`new_tally`).
For each point of the sample (`sample_points`), on one new controller model of the run
(`W19.prediction_model`): the restricted state, position, head ledger and held feed of
`W19.saved_point`, and the cycle's committed decision (`t_ads_committed_s`, s;
`P_I_committed_Pa`, Pa; cycles.csv). If a pair of the point is computed
(`boundary_computed`): the prediction without a boundary, `predict_cycle(...; cycles = 1)`
as W19; and per computed t_solve the prediction with the boundary,
`predicted_outcome(model, ControllerState(state, position, ledger), feed,
[elapsed + t_solve], decision)`. Every error of either ends the run with that error, its
finished rows kept.
"""
function source_pairs(run::CO2CaptureAdsorptionModels.Run, source::NamedTuple, settings::NamedTuple, tally::AbstractVector)
    (; run_id, directory) = source
    tables = W19.saved_run_tables(directory, run_id)
    model = W19.prediction_model(source, settings.numerics)
    count = 0
    for point in sample_points(tables.points, settings.stride)
        (; state, position, ledger, feed) = W19.saved_point(model, directory, run_id, tables, point, source.ncells)
        cycle = tables.cycles[point["cycle"]]
        decision = CycleDecision(parse(Float64, cycle["t_ads_committed_s"]), parse(Float64, cycle["P_I_committed_Pa"]))
        computed = [boundary_computed(position, decision, t_solve) for t_solve in settings.t_solve_s]
        for i in findall(!, computed)
            tally[i].skipped[] += 1
        end
        any(computed) || continue
        without = predict_cycle(model, state, position, ledger, decision, feed; cycles = 1).cycle.outcome
        controller = ControllerState(state, position, ledger)
        for i in findall(computed)
            t_solve = settings.t_solve_s[i]
            with = predicted_outcome(model, controller, feed, [position.elapsed + t_solve], decision)
            d = Dict(x => getproperty(with, x) - getproperty(without, x) for x in OUTCOMES)
            all(x -> getproperty(with, x) === getproperty(without, x), OUTCOMES) && (tally[i].identical[] += 1)
            for x in OUTCOMES
                push!(tally[i].abs_d[x], abs(d[x]))
            end
            append_output(
                run, "pairs.csv", TRAINING.csv_line(
                    Any[
                        run_id, point["cycle"], point["point"], point["label"], t_solve, point["tau_s"],
                        point["elapsed_s"], decision.t_ads, decision.P_I, without.Pu, without.Re, without.beta,
                        with.Pu, with.Re, with.beta, d[:Pu], d[:Re], d[:beta],
                    ],
                ),
            )
            count += 1
        end
    end
    return count
end

"""
    median_value(values::AbstractVector{<:Real}) -> Real

The median of the non-empty `values` (`MEDIAN_RULE`): the middle sorted value of an odd
count, (a + b) / 2 of the two middle sorted values a, b of an even count.
"""
function median_value(values::AbstractVector{<:Real})
    isempty(values) && throw(ArgumentError("the median of no values is not defined"))
    sorted = sort(values)
    m = length(sorted)
    return isodd(m) ? sorted[(m + 1) ÷ 2] : (sorted[m ÷ 2] + sorted[m ÷ 2 + 1]) / 2
end

"""
    summary_record(t_solve_s::AbstractVector{<:Real}, tally::AbstractVector) -> Dict{String, Any}

The record of `summary.toml`: `median`, the rule (`MEDIAN_RULE`), and per value of
`t_solve_s` (s) in config order a `t_solve` table with `t_solve_s`, `n` (computed pairs),
`skipped`, `identical` (pairs whose Pu, Re and beta are bitwise equal with and without
the boundary) and, when n > 0, `max_abs_d<x>` and `median_abs_d<x>` (1) for x in Pu, Re,
beta.
"""
function summary_record(t_solve_s::AbstractVector{<:Real}, tally::AbstractVector)
    tables = Dict{String, Any}[]
    for (t_solve, entry) in zip(t_solve_s, tally)
        n = length(entry.abs_d[:Pu])
        table = Dict{String, Any}("t_solve_s" => t_solve, "n" => n, "skipped" => entry.skipped[], "identical" => entry.identical[])
        if n > 0
            for x in OUTCOMES
                table["max_abs_d$x"] = maximum(entry.abs_d[x])
                table["median_abs_d$x"] = median_value(entry.abs_d[x])
            end
        end
        push!(tables, table)
    end
    return Dict{String, Any}("median" => MEDIAN_RULE, "t_solve" => tables)
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Run the boundary effect of the config at `config_path` in a new run directory and return
it. Before the run directory is made: the config is checked (`boundary_settings`), the
threads set and every source run read and checked (`W19.prediction_sources`; in
`[inputs] runs_root`, or in `root` when it is omitted), so that an input error leaves no
run directory. Then `load_timing.toml`, `sources.toml` (per source run its `run_id`,
`directory`, `commit`, `dirty` and `end_time`), the pairs of each source run in batch
order (`source_pairs`) and `summary.toml`. If a prediction fails, the error is rethrown
without `finish_run`: the finished rows remain, and the missing `end_time` in
`provenance.toml` marks the run incomplete.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = boundary_settings(config)
    TRAINING.apply_execution(config)
    sources = W19.prediction_sources(settings, repository; root)
    built = time()

    run = start_run("boundary_effect", config_path; root, repository)
    TRAINING.write_load_timing(run, SCRIPT_START, LOADED, built)
    record = Dict{String, Any}(
        "runs" => [
            Dict{String, Any}(
                "run_id" => s.run_id, "directory" => s.directory, "commit" => s.provenance["commit"],
                "dirty" => s.provenance["dirty"], "end_time" => s.provenance["end_time"],
            ) for s in sources
        ],
    )
    write_output(run, "sources.toml", sprint(io -> TOML.print(io, record)))
    create_output(run, "pairs.csv", TRAINING.csv_header(PAIRS_HEADER))
    tally = new_tally(settings.t_solve_s)
    for source in sources
        source_pairs(run, source, settings, tally)
    end
    write_output(run, "summary.toml", sprint(io -> TOML.print(io, summary_record(settings.t_solve_s, tally))))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/boundary_effect.jl <config.toml>")
    main(only(ARGS))
end
