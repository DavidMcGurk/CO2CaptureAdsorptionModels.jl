# Input and inducing-point selection of the PSE Gaussian processes
# (docs/plans/pse-gaussian-processes.md, question 14; test GF3): for one output, greedy
# forward selection of the candidate inputs on M1 (fitted on the fitting runs, scored by
# the mean per-run validation NLPD), then the smallest m within the tolerance of the best.
# Writes selection.csv (every input set tried and its score), inducing.csv (m and its
# score) and chosen.toml (the inputs and m).
#
#     julia --project experiments/gp_selection.jl experiments/configs/gp/selection_<output>.toml
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using StableRNGs: StableRNG
using TOML: TOML

Base.include(@__MODULE__, joinpath(@__DIR__, "common", "gp_common.jl"))

const SELECTION_ENTRIES = ("base", "candidates", "threshold", "selection_inducing", "inducing_counts", "inducing_tolerance")

"""
    selection_settings(config::AbstractDict) -> NamedTuple

The fit settings (`gp_fit_settings`, model M1 scored on the validation runs, fitted on
the fitting runs) and the `[selection]` table: `base` inputs, `candidates` (each a list
of input names added together), `threshold` (nats per sample), `selection_inducing`
(m during selection), `inducing_counts` and `inducing_tolerance`.
"""
function selection_settings(config::AbstractDict)
    settings = gp_fit_settings(config; extra = ("selection",))
    settings.kind == :M1 || throw(ArgumentError("config [model]: selection uses M1"))
    (settings.model["fit_runs"], settings.model["score_runs"]) == ("fitting", "validation") ||
        throw(ArgumentError("config [model]: selection fits on the fitting runs and scores on the validation runs"))
    s = gp_table(config, "selection", SELECTION_ENTRIES)
    candidates = [String.(c) for c in s["candidates"]]
    return (;
        settings, base = String.(s["base"]), candidates, threshold = Float64(s["threshold"]),
        selection_inducing = Int(s["selection_inducing"]), inducing_counts = Int.(s["inducing_counts"]),
        inducing_tolerance = Float64(s["inducing_tolerance"]),
    )
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Run the selection of the config at `config_path` and return its run directory. Every fit
draws its thinning and inducing inputs from a fresh `StableRNG` of the config's seed, so
the input sets are compared on the same samples. The launch inputs are resolved by
`gp_path` with `results_root = root`: a relative path whose first component is `results`
is read from the results root in use, any other relative path from `repository`.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    s = selection_settings(config)
    apply_execution(config)
    runs = gp_launch_runs(s.settings.inputs, repository; results_root = root)
    fitting = gp_run_samples(runs.infos, runs.fitting, runs.summaries)
    scored = gp_run_samples(runs.infos, runs.validation, runs.summaries)
    output = s.settings.model["output"]
    run = start_run("gp_selection", config_path; root, repository)
    score_with = function (inputs::AbstractVector{<:AbstractString}, m::Integer)
        result = gp_fit_once(s.settings, inputs, m, fitting, nothing, run_rng(config))
        return gp_score(result.fit, scored, nothing, output, s.settings.coverage_levels).mean_nlpd
    end
    selected = forward_selection(inputs -> score_with(inputs, s.selection_inducing), s.base, s.candidates, s.threshold)
    write_output(run, "selection.csv", gp_csv(["inputs", "mean_nlpd"], [[join(i, " "), v] for (i, v) in selected.history]))
    scores = Dict(m => score_with(selected.inputs, m) for m in s.inducing_counts)
    m = choose_inducing_count(scores, s.inducing_tolerance)
    write_output(run, "inducing.csv", gp_csv(["m", "mean_nlpd"], [[k, scores[k]] for k in sort!(collect(keys(scores)))]))
    write_output(run, "chosen.toml", sprint(TOML.print, Dict("output" => output, "inputs" => selected.inputs, "inducing" => m)))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[1])
end
