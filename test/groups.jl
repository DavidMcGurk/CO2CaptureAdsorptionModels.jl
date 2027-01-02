# The fast tier's test files in groups. runtests.jl runs the groups in this order, each file
# in its listed order. Every file under test/ that holds test sets (outside test/validation/
# and test/reference/) is in exactly one group, and no test file includes another file that
# holds test sets: its helpers are in a *_helpers.jl file (or sandbox.jl, a fixtures.jl),
# which holds none. test/groups_check.jl checks both, and the orders of FAST_GROUP_ORDER.

const FAST_GROUPS = [
    # Package quality, provenance, the launcher and the configs: no Mocca fixture.
    "core" => [
        # Aqua, JET and Runic. JET analyses the package with the process's method table,
        # so quality.jl runs before any file that adds methods to package functions
        # (plant/driver.jl) or includes an experiment script that adds Base methods.
        "quality.jl",
        "style.jl",
        "project.jl",
        "mocca.jl",
        "runs.jl",
        # A2b: parallel-safe run directories, provenance, appended outputs (PF1, PF2, PF4),
        # the launcher (PF13-PF15) and the throughput report (PF16).
        "runs_parallel.jl",
        # The launcher's member timeout (TD14 of the MPC plan, W13) is tested there too.
        "launcher.jl",
        # W14 of the MPC plan: the Slurm job array, its member script, provenance and
        # end-of-batch check (TD12, TD13); uses the throwaway repositories of launcher_helpers.jl.
        "cluster_array.jl",
        "throughput_report.jl",
        "reference_loader.jl",
        # Items 7b and 4, the comparator (EC1-EC4): eta(P) of pai2021, the Pai-form step
        # energies and C(d), C and the verdict on synthetic series (no simulation).
        "pai2021/efficiency.jl",
        # X1 refinement analysis (W7): src/refinement.jl on synthetic sequences and Celik Table 1.
        "refinement.jl",
        # X1: the generated run and batch configs (EB22).
        "x1_configs.jl",
        "plant_convergence_configs.jl",
        # W22: the frozen-path check of tools/frozen_path_check.jl; uses the throwaway
        # repositories of runs_helpers.jl.
        "frozen_path_check.jl",
        "haghpanah2013/experiment_config.jl",
        # The Mocca reference run (plan docs/plans/mocca-reference-run.md, MR1-MR3).
        "haghpanah2013/mocca_reference.jl",
        # The training configs of the pilot (W12; TD1, TD8, no simulation).
        "mpc_training_configs.jl",
        # The feed load relation of the launch design (question 20; FR1-FR8, no simulation).
        "mpc_feed_relation.jl",
        # The launch's nominal point from the kept retune (NP1-NP5, no simulation).
        "mpc_nominal_point.jl",
        # Item 6 of the official runs: the configs and manifests of C1 and C2b (OM8).
        "omega_configs.jl",
        # Item 2 of the official runs: the config tool of input authority, its design file and
        # generated configs (IA1 (b)-(g), IA2 (b); no simulation).
        "input_authority_configs.jl",
        # The iso-purity configs, C2a manifest and item 5 (B), (C) configs (IP4, CM1, CF1; no simulation).
        "iso_purity_configs.jl",
        # Item 7b: the plant-reference configs, their snapshot, Mac batch and manifest, and
        # B1's per draw (official-runs tests RF1 (a)-(i), RF2, RF3 (a)-(d); no simulation).
        "plant_reference_configs.jl",
        # The configs of the steady-state gain check across controller max_dt (SG1-SG3,
        # amendment 2026-12-26 of the official-runs plan's Sec. 3.5; no simulation).
        "controller_step_configs.jl",
        # Item 1 of the official runs: the snapshot tool of the Table 6 report config
        # (tools/table6_report_inputs.jl; T6-13), on synthetic results roots (no simulation).
        "table6_report_inputs.jl",
        # PR 2 of the official runs: the shared report inputs, the u_ss(d) map reader, and the
        # item 7a and item 5 reports on fabricated runs (no Mocca, no simulation).
        "report_inputs.jl",
        "uss_map.jl",
        # The baseline rung (harness plan amendment 3 of 2026-12-30): its policy on hand maps and
        # observations (CL62, CL63, CL65) and the map snapshot tool and reader (CL66); no simulation.
        "baseline_policy.jl",
        "uss_map_snapshot.jl",
        "iso_purity_report.jl",
        # The map's diagnostics (amendment 2026-12-22 of the plan's Sec. 3.7; IP9).
        "iso_purity_diagnostics.jl",
        # The interpolation check of the map: its configs (MI1-MI5, no simulation) and its
        # report on fabricated runs (MI6-MI8).
        "map_interpolation_configs.jl",
        "map_interpolation_report.jl",
        "controller_model_report.jl",
        # Its report on fabricated runs (SG4-SG10).
        "controller_step_report.jl",
        # The item 6 report on fabricated runs (docs/derivations/omega.md Sec. 17).
        "omega_report.jl",
        # Option D of item 6 (Sec. 17.4): the report's optional C2b_d input on fabricated runs.
        "omega_option_d_report.jl",
        # Item 2 of the official runs: the input-authority report on fabricated runs (IA2 (c),
        # IA12-IA17; no Mocca).
        "input_authority_report.jl",
        # The closed-loop pilot's generated configs (W28; CL20, no simulation).
        "closed_loop_configs.jl",
        # The January configs (January plan Sec. 6.1, C1 and C5: JC1-JC15, no simulation).
        "closed_loop_january_configs.jl",
        # The Mac validation of the real-time design (closed-loop plan amendment 2, W44; CL61):
        # its configs, the comparison on fabricated delays and the report's smoke run on
        # fabricated runs (no simulation).
        "realtime_check.jl",
        # The UKF gate, PR 2 (filter plan UF27-UF32): the gate sets of
        # tools/closed_loop_design_ukf_gate.toml and the noise snapshot tool (no simulation).
        "ukf_gate_configs.jl",
        # PSE Gaussian processes, test list 1: the data layer, the split tool and the
        # dataset report's smoke run (GD1-GD12), on synthetic run directories; test list 6:
        # the single-decision states and their tool (SD2).
        "gp_data.jl",
        # Test list 2: the sparse GP, the models, metrics, selection and evaluators
        # (GS1-GS14, GSel1-GSel2, GM1-GM3, GE1-GE3, GF1, GF3); test list 6: the run
        # resamples (SD10, SD11) and the inputs and evaluator at a state (SD4, SD5); test
        # list 15: the fit's progress log (FP1-FP4).
        "gp_sparse.jl",
        "gp_models.jl",
        # Test list 17: a fit started from an earlier fit (NS1-NS6).
        "gp_start_from.jl",
        # Test list 18: fit_gp's starts on parallel threads (PS1-PS3), in child processes.
        "gp_parallel_starts.jl",
        # Test list 20: the choice of the kept M3 and M4 fits, the part-2 design and the Pu
        # evaluation configs (KC1-KC11), on fabricated fit runs (no fit, no simulation).
        "gp_kept_fit_choice.jl",
        # Test list 17, amended 2027-01-02: the nested no-correction M4 configs, written from and
        # checked against fabricated M2 fit runs (NN1-NN8).
        "gp_nested_nc_configs.jl",
        # Test lists 3 and 4: the evaluation of a fit (GV1-GV9) and the learning curves (LC1-LC11).
        "gp_evaluate.jl",
        "gp_learning_curve.jl",
        # The figure data of the learning curves (plan Sec. 7, Figure; LF1-LF4), on fixture runs.
        "gp_learning_curve_figure.jl",
        # Test list 5 of the PSE GP plan: the prediction timing of M1 (experiments/gp_timing.jl).
        "gp_timing.jl",
        # Test list 21 of the PSE GP plan: the ESCAPE gate report on fabricated runs (EG1-EG17).
        "gp_gate_report.jl",
        # This file's groups and the helper-only rule.
        "groups_check.jl",
        # The combined count of the groups' logs (tools/fast_tier_counts.jl).
        "fast_tier_counts.jl",
    ],
    # The haghpanah2013 case and the plant interface, on the shared N = 10 fixtures of
    # haghpanah2013/fixtures.jl and plant/fixtures.jl, and the smoke runs of smoke.jl with
    # the files that reuse them.
    "haghpanah2013" => [
        "haghpanah2013/parameters.jl",
        "haghpanah2013/isotherm.jl",
        "haghpanah2013/transport.jl",
        "haghpanah2013/builders.jl",
        "haghpanah2013/metrics.jl",
        "haghpanah2013/fixtures_invariants.jl",
        # X1 merge B, the paper's bed-end face values and amounts (EB14-EB19, EB26, EB27).
        "haghpanah2013/faces.jl",
        "haghpanah2013/extractors.jl",
        # X1, the observables of the error budget (EB9-EB13, EB30).
        "haghpanah2013/x1_observables.jl",
        # The smoke runs, kept in SMOKE_RUNS for the files below that reuse them.
        "haghpanah2013/smoke.jl",
        "haghpanah2013/nominal_retune.jl",
        "haghpanah2013/feed_node.jl",
        # X1, the raw report (EB33, EB25); EB25 copies the smoke runs of smoke.jl.
        "haghpanah2013/x1_report.jl",
        "haghpanah2013/x1_refinement_report.jl",
        # X1, the combined error with a fine time set (EB36, EB38-EB44; D018); reuses the EB24 helpers.
        "haghpanah2013/x1_fine_time_report.jl",
        # Item 1 of the official runs: gap.csv at the Table 6 rows at 0.02 and 0.07 bar (T6-3,
        # T6-4, T6-6 to T6-10, T6-12 (a), (c)) and the committed table6_report.toml (T6-5);
        # reuses the EB24 and EB38 helpers.
        "haghpanah2013/table6_gap_report.jl",
        "haghpanah2013/plant_convergence_report.jl",
        # The Ward and Pini comparison (WC1-WC3): productivity at the Table 6 rows against ward2022 V1.
        "haghpanah2013/ward2022_comparison.jl",
        # A2b: restart equivalence and the cycle window (PF7, PF8), and the breakthrough in
        # chunks (PF9, which reuses the S1 and chunked smoke runs).
        "haghpanah2013/restart.jl",
        "haghpanah2013/chunks.jl",
        # The iterative-convergence record (IR1-IR9); IR8 reuses the smoke runs of smoke.jl.
        "haghpanah2013/convergence_log.jl",
        # X2d, the productivity basis (M5).
        "haghpanah2013/productivity_basis.jl",
        # X2b, the steady-state exit velocity and the Darcy group (H3).
        "haghpanah2013/exit_velocity.jl",
        # X2c, the stoichiometric time of the breakthrough and the capacity basis (H1, E1).
        "haghpanah2013/front_time.jl",
        # The plant interface, stage 1 (PI1-PI21, PI39, PI40). plant/fixtures.jl builds the N = 10
        # models and runs once and reuses the haghpanah2013 fixtures and restart helpers.
        "plant/state.jl",
        "plant/segments.jl",
        "plant/node_feed.jl",
        "plant/ledger.jl",
        "plant/inventory.jl",
        # The plant interface, stage 2 without simulation: the decision protocol (PI22),
        # measurements (PI25), feed trajectories (TD9) and the excitation policy (TD6, TD7).
        "plant/timing.jl",
        "plant/measurement.jl",
        "plant/feed.jl",
        "plant/excitation.jl",
        # The plant interface, stage 2, the cycle driver (PI12, PI13 (b), PI23) on the N = 10
        # fixture models.
        "plant/driver.jl",
        # The breakthrough-threshold rule (W20a, stage 3; PI24) on synthetic observations and
        # on the driver's N = 10 fixture with test-local decision bounds.
        "plant/breakthrough.jl",
        # The plant-to-controller mapping (W16, PR B; PI27-PI29, PI33, CL38, CL44) on N = 100,
        # N = 10 and N = 5 models of the fixture's case.
        "plant/mapping.jl",
        # The derivation's statements about Mocca's energy balance and mole fractions
        # (PB1-PB6, PB10, PB11; CL34-CL36) on the N = 10 breakthrough and plant fixtures.
        "plant/mocca_assumptions.jl",
        # The closed-loop harness (PR A): the closed-loop timing rule (CL1-CL3), the
        # prediction (W17; PI30-PI32, PI41), the input pieces (W24; CL25), NoCorrection (W25;
        # CL5, CL7-CL9, CL26) and FullState (PR B; CL4), the NOMAD wrapper (W30; CL24) and the
        # controller (W26; CL3, CL10-CL15, CL23), on the driver's fixture runs
        # (plant/driver_helpers.jl).
        "plant/closed_loop_timing.jl",
        # W37 of W21c: the modelled delay's pure functions (CL49).
        "plant/delay_model.jl",
        # The real-time deadline design (amendment 2 of 2026-12-30): drawn and measured delays, the hold rule.
        "plant/realtime_delay.jl",
        "plant/predict.jl",
        "plant/inputs.jl",
        "plant/estimator.jl",
        "plant/nomad.jl",
        "plant/controller.jl",
        # W18 (stage 3): the independent state, the filter's transforms and the move into
        # Mocca's bounds with its counts (PI33 extended, PI34, PI42-PI48), on the N = 10
        # test model of plant/fixtures.jl.
        "plant/transforms.jl",
    ],
    # Experiments whose smoke runs reuse none of smoke.jl's.
    "experiments" => [
        # The iso-purity cell of items 7a and 5 (B) (IP1, IP2, IP7, M1, IS1; official-runs plan Secs. 2.4, 3.7).
        "haghpanah2013/iso_purity_cell.jl",
        # A2b: profiling and the cost probe (PF10-PF12).
        "haghpanah2013/profiling.jl",
        # The training-data generator (W11): its smoke runs and state files (TD2-TD5, TD10,
        # TD11, TD17, TD18).
        "mpc_training.jl",
        # The pilot report (W15; TD15), whose smoke run reuses the nominal run of mpc_training.jl.
        "mpc_training_report.jl",
        # The controller-model predictions (W19, stage 3; TD16), from the saved states of
        # mpc_training.jl's nominal run, reused when it exists.
        "mpc_predictions.jl",
        # The W19 pilot's generated configs, batch files and manifest (TD19, plan Sec. 2.15; no simulation).
        "mpc_predictions_configs.jl",
        # The boundary effect of January design question 16 (BE1-BE7): the predictions without
        # and with the soft boundary at tau + t_solve, from TD16's source and prediction runs,
        # reused when they exist.
        "boundary_effect.jl",
        # Item 6 of the official runs (derivation of omega): the pulse, held, reference and
        # floor runs on the interface (OM5-OM7, OM9).
        "omega_pulse.jl",
        # The timing and profile of predict_cycle (W21, stage 3; W21-T1 to W21-T3): its smoke
        # config in two roots, the timed call against a direct one, the config refusals.
        "predict_timing.jl",
        # W21c (CL53): the smoke batch through the launcher's functions, the decision-timing
        # report and the snapshot tool.
        "w21c_batch_smoke.jl",
        # Item 5 (E) of the official runs: the one-cycle gains of the plant and of the
        # controller model at each level (OG3-OG19), on its own N = 10 Newton-start source run.
        "onecycle_gains.jl",
        # Test list 11 of the PSE GP plan (Sec. 11.12): the M1 one-cycle gains against the
        # plant's, on the one-cycle smoke run made above in the same process.
        "gp_onecycle_gains.jl",
    ],
    # Test list 6 of the PSE GP plan, in its own process for the Stop hook's time limit
    # (decided 2026-12-28): the single decisions from known states, their report and
    # member-config tool (SD1, SD3, SD5-SD14; SD12a, SD12b of test list 16). The fixture
    # makes its own TD2 nominal run and W19 rows; when the whole tier runs in one process it
    # reuses those of mpc_training.jl and mpc_predictions.jl (group "experiments", which
    # runs first).
    "gp_decisions" => [
        "gp_single_decisions.jl",
    ],
    # Item 2 of the official runs, method A, in its own process for the Stop hook's time limit
    # (user, 2026-12-30): the steady sensitivities script on its N = 10 / N = 5 smoke run and
    # its refusals (IA1 (a), IA2 (a), IA3 (A), IA5 (A), IA7-IA10).
    "input_authority" => [
        "input_authority_steady.jl",
    ],
    # The closed-loop script and its reports, on the closed-loop smoke runs.
    "closed_loop" => [
        # The closed-loop script (W27; CL6, CL16-CL19, CL39; W35, W36 of W21c: CL47, CL48 (e)),
        # the decision timing (W21b; CL22) and the pilot report (W29; CL21, CL47 (e)), whose
        # smoke run reuses closed_loop.jl's when it exists.
        "closed_loop.jl",
        # The baseline rung through the script (CL64, CL65, CL66 (e), CL67); reuses closed_loop.jl's
        # smoke run for the re-planning rung's columns when it exists.
        "closed_loop_baseline.jl",
        "decision_timing.jl",
        "closed_loop_report.jl",
        # CL55 of the UKF gate (PR 1): the gate criterion of the report on fabricated UKF and
        # NoCorrection runs (CL21's fabrication, closed_loop_report_helpers.jl).
        "closed_loop_report_gate.jl",
        # W37 of W21c: the modelled delay in the driver and the script (CL50); (a) reuses
        # closed_loop.jl's smoke run when it exists.
        "closed_loop_delay.jl",
        # C4 of the January plan (Sec. 6.1, agreed 2026-12-31): the run-time stop and the end
        # hold (RS1-RS7), on nominal and re-planning smoke runs.
        "closed_loop_stop.jl",
        # W39 of W21c: the decision-timing report on fabricated batches (CL52).
        "decision_timing_report.jl",
    ],
    # The filter plan, in its own process for the Stop hook's time limit. W31: the generic
    # UKF core of src/plant/ukf.jl on vectors, with linear callables (UF1, UF2, UF2b,
    # UF6-core, UF10); no Mocca fixture. W32 and W33, the plumbing without the update:
    # propagate's exact stops and their ramp restart, FilterNoise and Q per second,
    # UnscentedFilter and its sigma-point jobs on the worker pool (UF4, UF5, UF8,
    # UF12-UF18), on N = 5 controller models of the plant fixture's case. UF20 and UF24
    # (the reader of W34) are in closed_loop.jl, group "closed_loop". UF11, the smoke closed
    # loop of experiments/closed_loop.jl with the filter (about 2.5 min, measured 2026-12-24).
    "ukf" => [
        "plant/ukf.jl",
        "plant/ukf_estimator.jl",
        "closed_loop_ukf.jl",
    ],
    # The UKF gate, PR 1 (filter plan UF33-UF46, approved 2026-12-28): the noise script
    # experiments/ukf_noise.jl on fabricated inputs and N = 5 models (UF33, UF35, UF36,
    # UF38-UF40, UF42), then on its smoke runs (a closed-loop run from the plant's Newton
    # start and three mpc_training smoke runs, made once per process in ukf_noise_helpers.jl;
    # UF34, UF46, UF37, UF41), and the D033 check experiments/d033_check.jl (UF43-UF45).
    # Its own process, beside group "ukf", for the Stop hook's time limit.
    "ukf_noise" => [
        "ukf_noise.jl",
        "ukf_noise_smoke.jl",
        "d033_check.jl",
    ],
]

# (earlier, later, reason): both files in the same group, `earlier` listed first.
const FAST_GROUP_ORDER = [
    ("haghpanah2013/smoke.jl", "haghpanah2013/x1_report.jl", "EB25 copies SMOKE_RUNS, filled by smoke.jl's test sets"),
    ("haghpanah2013/smoke.jl", "haghpanah2013/chunks.jl", "PF9 reads SMOKE_RUNS, filled by smoke.jl's test sets"),
    ("haghpanah2013/smoke.jl", "haghpanah2013/convergence_log.jl", "IR8 reuses SMOKE_RUNS when smoke.jl has run"),
    ("mpc_training.jl", "mpc_training_report.jl", "TD15 reuses mpc_training.jl's runs when they exist"),
    ("mpc_training.jl", "mpc_predictions.jl", "TD16 reuses mpc_training.jl's nominal run when it exists"),
    ("mpc_predictions.jl", "boundary_effect.jl", "BE2 reuses TD16's prediction run of mpc_predictions.jl when it exists"),
    ("closed_loop.jl", "closed_loop_report.jl", "CL21 reuses closed_loop.jl's smoke run when it exists"),
    ("closed_loop.jl", "closed_loop_delay.jl", "CL50 (a) reuses closed_loop.jl's smoke run when it exists"),
]

# Files that are the first of their group, so that nothing has run before them in the
# group's process: quality.jl, whose JET check sees the process's method table (see the
# comment in "core"). The "core" group runs first when the groups share one process.
const FAST_GROUP_FIRST = ["quality.jl"]
