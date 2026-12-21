# One fit of the PSE Gaussian processes (docs/plans/pse-gaussian-processes.md, Secs. 2-7;
# test GF1): one model (M1-M4) for one output, fitted on the thinned samples of the
# fitting or all training runs with fixed inducing inputs (D026), scored on the
# validation or test runs. Writes fit.toml (parameters, optimiser, rho criterion),
# samples.csv and inducing.csv (the keys of the thinned samples and of the inducing
# inputs, run_id,cycle,point), scores.csv (per scored run: n, NLPD, coverage at each
# level) and summary.toml (the mean per-run NLPD).
#
#     julia --project experiments/gp_fit.jl experiments/configs/gp/fit_<name>.toml
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using StableRNGs: StableRNG
using TOML: TOML

Base.include(@__MODULE__, joinpath(@__DIR__, "common", "gp_common.jl"))

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Run the fit of the config at `config_path` and return its run directory. The config's
seed feeds one `StableRNG`, drawn from in this order: thinning, the inducing inputs, the
optimiser's restart points.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = gp_fit_settings(config)
    apply_execution(config)
    runs = gp_launch_runs(settings.inputs, repository)
    fit_stems = settings.model["fit_runs"] == "fitting" ? runs.fitting : union(runs.fitting, runs.validation)
    score_stems = settings.model["score_runs"] == "validation" ? runs.validation : runs.test
    fitting = gp_run_samples(runs.infos, fit_stems)
    scored = gp_run_samples(runs.infos, score_stems)
    table = settings.kind == :M1 ? nothing : read_physics(gp_path(settings.inputs["physics"], repository), settings.inputs["state_source"])
    run = start_run("gp_fit", config_path; root, repository)
    rng = run_rng(config)
    started = time()
    result = gp_fit_once(settings, settings.model["inputs"], settings.model["inducing"], fitting, table, rng)
    seconds = time() - started
    output = settings.model["output"]
    score = gp_score(result.fit, scored, gp_physics(scored, table, settings.kind, output), output, settings.coverage_levels)
    write_output(run, "fit.toml", sprint(TOML.print, gp_fit_record(result.fit, settings, seconds)))
    write_output(run, "samples.csv", sample_keys_csv(result.thinned))
    write_output(run, "inducing.csv", sample_keys_csv(result.thinned[result.inducing]))
    header = vcat(["run_id", "n", "nlpd"], ["coverage_$(c)" for c in settings.coverage_levels])
    write_output(run, "scores.csv", gp_csv(header, score.rows))
    write_output(run, "summary.toml", sprint(TOML.print, Dict("mean_nlpd" => score.mean_nlpd, "scored_runs" => length(score.rows))))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[1])
end
