# One fit of the PSE Gaussian processes (docs/plans/pse-gaussian-processes.md, Secs. 2-7;
# test GF1): one model (M1-M4) for one output, fitted on the thinned samples of the
# fitting or all training runs with fixed inducing inputs (D026), scored on the
# validation or test runs. Writes fit.toml (parameters, optimiser, rho criterion),
# samples.csv and inducing.csv (the keys of the thinned samples and of the inducing
# inputs, run_id,cycle,point), scores.csv (per scored run: n, NLPD, coverage at each
# level) and summary.toml (the mean per-run NLPD). The optimiser's progress log goes to
# standard output, on the cluster the task's log (plan Sec. 11.15). A relative input path whose first
# component is `results` is read from the results root in use (RESULTS_ROOT, else
# results/), as experiments/mpc_predictions.jl reads its source runs; other relative paths
# from the repository (plan Sec. 11.9). With `[fit] start_from`, the first start is the
# parameters of that earlier fit run (plan Sec. 11.17), checked before the run directory is
# made, and fit.toml names it.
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
optimiser's restart points. The fit's progress log (`fit_gp`, plan Sec. 11.15) is written
to standard output; the run directory is unchanged by it.

With `[fit] start_from` (plan Sec. 11.17), the fit's first start is the parameters of that
earlier fit run (`gp_start_source`, `gp_start_checked`: the same kind, or M1 to M3 and M2
to M4 with rho = 0 and beta_2 = 0), the other starts drawn around it; the source is read
and checked after the thinning and the inducing inputs are drawn and before the run
directory is made, so a refused source leaves none. fit.toml then records `start_from`
and `start_heuristic`.

Input paths of the config's `[inputs]` (`gp_path`): absolute as given; relative with first
component `results` (batch, runs_root, physics, physics_runs_root) under `root`, the
results root the run is written to (`RESULTS_ROOT`, else the repository's `results/`), so
that on the cluster the inputs and the run share `RESULTS_ROOT` (plan Sec. 11.9); other
relative paths (run_list, split) under `repository`.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = gp_fit_settings(config)
    apply_execution(config)
    runs = gp_launch_runs(settings.inputs, repository; results_root = root)
    fit_stems = settings.model["fit_runs"] == "fitting" ? runs.fitting : union(runs.fitting, runs.validation)
    score_stems = settings.model["score_runs"] == "validation" ? runs.validation : runs.test
    fitting = gp_run_samples(runs.infos, fit_stems, runs.summaries)
    scored = gp_run_samples(runs.infos, score_stems, runs.summaries)
    table = settings.kind == :M1 ? nothing : gp_physics_table(settings.inputs, repository; results_root = root)
    source = gp_start_source(settings, repository; results_root = root)
    # The thinning and the inducing rows are drawn before the run directory, so that the
    # source can be checked against them; the generator then goes on to the restart points,
    # in the order of gp_fit_once.
    rng = run_rng(config)
    drawn = gp_draw_fit_samples(settings, settings.model["inducing"], fitting, rng)
    start = source === nothing ? nothing : gp_start_checked(source, settings, config, drawn)
    run = start_run("gp_fit", config_path; root, repository)
    started = time()
    params0 = start === nothing ? nothing : start.params
    result = gp_fit_drawn(settings, settings.model["inputs"], drawn, table, rng; start = params0, progress = stdout)
    seconds = time() - started
    output = settings.model["output"]
    score = gp_score(result.fit, scored, gp_physics(scored, table, settings.kind, output), output, settings.coverage_levels)
    write_output(run, "fit.toml", sprint(TOML.print, gp_fit_record(result.fit, settings, seconds; start)))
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
