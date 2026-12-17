# Test tiers, selected by ARGS (see .claude/rules/tests.md):
#   no argument    fast tier
#   "validation"   validation tier (test/validation/)
#   "all"          both
using CO2CaptureAdsorptionModels
using Test

const ROOT = pkgdir(CO2CaptureAdsorptionModels)

"""
    julia_source_files(root::AbstractString) -> Vector{String}

Every `.jl` file under `src/`, `ext/`, `test/`, `experiments/` and `tools/` of `root`, except
`test/reference/`, which the user maintains.
"""
function julia_source_files(root::AbstractString)
    reference = joinpath(root, "test", "reference")
    files = String[]
    for dir in ("src", "ext", "test", "experiments", "tools")
        isdir(joinpath(root, dir)) || continue
        for (path, _, names) in walkdir(joinpath(root, dir))
            (path == reference || startswith(path, joinpath(reference, ""))) && continue
            append!(files, joinpath.(path, filter(endswith(".jl"), names)))
        end
    end
    return files
end

const TIER = if isempty(ARGS)
    "fast"
elseif length(ARGS) == 1 && only(ARGS) in ("validation", "all")
    only(ARGS)
else
    error("test_args must be empty, [\"validation\"] or [\"all\"], got $(repr(ARGS))")
end

if TIER in ("fast", "all")
    # verbose: the summary lists every nested testset with its time, also when all pass,
    # so CI logs show where the time goes.
    @testset "Fast tier" verbose = true begin
        include("quality.jl")
        include("style.jl")
        include("project.jl")
        include("mocca.jl")
        include("runs.jl")
        # A2b: parallel-safe run directories, provenance, appended outputs (PF1, PF2, PF4),
        # the launcher (PF13-PF15) and the throughput report (PF16).
        include("runs_parallel.jl")
        # The launcher's member timeout (TD14 of the MPC plan, W13) is tested there too.
        include("launcher.jl")
        # W14 of the MPC plan: the Slurm job array, its member script, provenance and
        # end-of-batch check (TD12, TD13); uses the throwaway repositories of launcher.jl.
        include("cluster_array.jl")
        include("throughput_report.jl")
        include("reference_loader.jl")
        # X1 refinement analysis (W7): src/refinement.jl on synthetic sequences and Celik Table 1.
        include("refinement.jl")
        # X1: the generated run and batch configs (EB22).
        include("x1_configs.jl")
        include("plant_convergence_configs.jl")
        # W22: the frozen-path check of tools/frozen_path_check.jl; uses the throwaway
        # repositories of runs.jl.
        include("frozen_path_check.jl")
        # The haghpanah2013 case (A2). fixtures.jl builds and simulates one breakthrough and
        # one cycle once; every Mocca-backed file below reuses them.
        include("haghpanah2013/fixtures.jl")
        include("haghpanah2013/parameters.jl")
        include("haghpanah2013/isotherm.jl")
        include("haghpanah2013/transport.jl")
        include("haghpanah2013/builders.jl")
        include("haghpanah2013/metrics.jl")
        include("haghpanah2013/fixtures_invariants.jl")
        # X1 merge B, the paper's bed-end face values and amounts (EB14-EB19, EB26, EB27).
        include("haghpanah2013/faces.jl")
        include("haghpanah2013/extractors.jl")
        # X1, the observables of the error budget (EB9-EB13, EB30).
        include("haghpanah2013/x1_observables.jl")
        include("haghpanah2013/experiment_config.jl")
        include("haghpanah2013/smoke.jl")
        include("haghpanah2013/nominal_retune.jl")
        include("haghpanah2013/feed_node.jl")
        # The iso-purity cell of items 7a and 5 (B) (IP1, IP2, IP7, M1, IS1; official-runs plan Secs. 2.4, 3.7).
        include("haghpanah2013/iso_purity_cell.jl")
        # X1, the raw report (EB33, EB25); EB25 reuses the smoke runs of smoke.jl.
        include("haghpanah2013/x1_report.jl")
        include("haghpanah2013/x1_refinement_report.jl")
        # X1, the combined error with a fine time set (EB36, EB38-EB44; D018); reuses the EB24 helpers.
        include("haghpanah2013/x1_fine_time_report.jl")
        include("haghpanah2013/plant_convergence_report.jl")
        # The Ward and Pini comparison (WC1-WC3): productivity at the Table 6 rows against ward2022 V1.
        include("haghpanah2013/ward2022_comparison.jl")
        # The Mocca reference run (plan docs/plans/mocca-reference-run.md, MR1-MR3).
        include("haghpanah2013/mocca_reference.jl")
        # A2b: restart equivalence and the cycle window (PF7, PF8), the breakthrough in
        # chunks (PF9, which reuses the S1 smoke run), profiling and the cost probe
        # (PF10-PF12).
        include("haghpanah2013/restart.jl")
        include("haghpanah2013/chunks.jl")
        include("haghpanah2013/profiling.jl")
        include("haghpanah2013/convergence_log.jl")
        # X2d, the productivity basis (M5); uses the smoke-run helpers of smoke.jl.
        include("haghpanah2013/productivity_basis.jl")
        # X2b, the steady-state exit velocity and the Darcy group (H3); uses the smoke-run
        # helpers of smoke.jl.
        include("haghpanah2013/exit_velocity.jl")
        # X2c, the stoichiometric time of the breakthrough and the capacity basis (H1, E1);
        # uses the smoke-run helpers of smoke.jl and X2b's rounding_corners.
        include("haghpanah2013/front_time.jl")
        # The plant interface, stage 1 (PI1-PI21, PI39, PI40). plant/fixtures.jl builds the N = 10
        # models and runs once and reuses the haghpanah2013 fixtures and restart helpers.
        include("plant/state.jl")
        include("plant/segments.jl")
        include("plant/node_feed.jl")
        include("plant/ledger.jl")
        include("plant/inventory.jl")
        # The plant interface, stage 2 without simulation: the decision protocol (PI22),
        # measurements (PI25), feed trajectories (TD9) and the excitation policy (TD6, TD7).
        include("plant/timing.jl")
        include("plant/measurement.jl")
        include("plant/feed.jl")
        include("plant/excitation.jl")
        # The plant interface, stage 2, the cycle driver (PI12, PI13 (b), PI23) on the N = 10
        # fixture models.
        include("plant/driver.jl")
        # The training-data generator (W11): its smoke runs and state files (TD2-TD5, TD10,
        # TD11, TD17, TD18); uses the smoke-run helpers of smoke.jl.
        include("mpc_training.jl")
        # The training configs of the pilot (W12; TD1, TD8, no simulation) and the pilot
        # report (W15; TD15), whose smoke run reuses the nominal run of mpc_training.jl.
        include("mpc_training_configs.jl")
        include("mpc_training_report.jl")
        # The feed load relation of the launch design (question 20; FR1-FR8, no simulation).
        include("mpc_feed_relation.jl")
        # The launch's nominal point from the kept retune (NP1-NP5, no simulation).
        include("mpc_nominal_point.jl")
        # Item 6 of the official runs (derivation of omega): the pulse, held, reference and
        # floor runs on the interface (OM5-OM7, OM9) and their configs and manifests (OM8).
        include("omega_pulse.jl")
        include("omega_configs.jl")
        # The iso-purity configs, C2a manifest and item 5 (B), (C) configs (IP4, CM1, CF1; no simulation).
        include("iso_purity_configs.jl")
    end
end

if TIER in ("validation", "all")
    @testset "Validation tier" verbose = true begin
        dir = joinpath(@__DIR__, "validation")
        files = isdir(dir) ? sort!(filter(endswith(".jl"), readdir(dir; join = true))) : String[]
        isempty(files) && @warn "No validation tests: test/validation/ holds no .jl files."
        foreach(include, files)
    end
end
