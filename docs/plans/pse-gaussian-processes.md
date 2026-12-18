# PSE 2027: the four sparse Gaussian processes

Status: approved by the user 2026-12-18; questions 1, 2 and 4-10 answered (Sec. 12), question 3 deferred. No code is written until the test list (Sec. 11, in full with expected values, tolerances and sources) is approved. Every run longer than a few minutes is asked for separately, with its estimate. Line references are to `origin/main` at 142be39. Schedule and working state: `docs/plans/local/pse-gaussian-processes-state.md` (untracked).

**Scope.** Fitting, accuracy, calibration, learning curves, single decisions and timing of the four sparse Gaussian processes (GPs) of the PSE 2027 paper (`docs/setup-todo.md`, MPC section, "PSE 2027"), on the training data of launch 651797. Not in scope: the closed-loop harness, the estimators and the Monte Carlo (MPC pipeline session); the controller-model predictions W19 and the stage 3 interface (`predict_cycle`, the mapping), which this work consumes; analytical physics features, derivative observations and PDE-exact kernels (setup-todo: later or discussed only).

## 1. Purpose and what depends on it

| Consumer | Needs from this work | When |
|---|---|---|
| PSE paper | prediction error against y_feed with the held-out band shaded; calibration inside and outside the training range; learning curves; single-decision results; prediction and decision time per model | results from 28 Dec, cut/keep 5 Jan, due 15 Jan |
| ESCAPE GP-choice gate | single-decision results of physics-in-the-mean and both, on criteria written before the gate (least recovery given up at the target violation rate, acceptable calibration, decision time within budget) | around 3 Jan |
| ESCAPE closed loop | the chosen model's fitted parameters and a prediction function callable by the controller | 4-8 Jan |

## 2. The four models

One two-by-two on the same training samples. Notation: x the GP inputs at a sample (Sec. 4), f_phys(x) the N = 30 controller model's prediction of the same output from the mapped state at tau (W19), y the observed end-of-cycle output.

| Model | Mean | Inputs | Source |
|---|---|---|---|
| M1 black box | constant (or zero after standardising) | x | – |
| M2 physics as kernel input | constant (zero after standardising) | (x, f_phys(x)) | Perdikaris et al. 2017 (NARGP) |
| M3 physics in the mean | f_phys(x) | x | Kennedy and O'Hagan 2001 (model discrepancy; question 2); the ESCAPE hybrid |
| M4 both | f_phys(x) | (x, f_phys(x)) | combination of M2 and M3 |

Each model is fitted separately for each output: Pu, Re (R_1) and beta (setup-todo: separate outputs so the objective can change after training). Re_omega = Re + omega·beta is formed from the two predictions; only means enter the objective, so independent fits suffice (Sec. 12, item 7).

**Sparse approximation.** Inducing-point GP with a Gaussian likelihood. Which approximation (Titsias 2009 collapsed bound, or the stochastic variational form of Hensman et al. 2013 with minibatches), the kernel family, how inducing points are initialised and the number of inducing points are fixed by the method spec (question 2) and by model selection on the validation runs (Sec. 3). Nothing is implemented from memory of these papers: every equation used enters through a verified spec item.

**Within-cycle correlation.** Samples of one cycle share one outcome (training-data plan, Sec. 2.11, B3). Either thinning (one or a few samples per cycle) or a cycle-level noise term (question 5).

## 3. Data, samples and splits

**Source.** The 138 run directories `results/mpc_training_*_1ec2d8c` of launch 651797 (handoff note Sec. 2), read in place, never written. The list of run IDs used is a config value (the array check's `batch.toml` gives them), so a fit names exactly the runs it read.

**Run class.** From each run's `provenance.toml` `run_label` (`mpc_train_launch_<training|test>_rN-r1`), cross-checked against `experiments/configs/mpc_training/launch/run_list.toml` (class, plant, policy); a disagreement stops the load. The excitation column `class` of `cycles.csv` and `decisions.csv` is not the split.

**Samples.** A sample is a row of `points.csv` with `admissible = true` and `warmup = false`, joined to its cycle's outcome in `cycles.csv` (Pu, Re, beta) and decision. Warm-up cycles and non-admissible points are excluded (proposed default, not a question: the training-data plan already flags them for this purpose). Counts are read from the files.

**Splits (all by run).** Test: the 34 test runs, untouched until the final evaluation. Validation and learning-curve subsets of the 104 training runs: question 4.

**First: a dataset report on the launch.** Before any fit, one experiment (`gp_dataset_report`) writes from the 138 directories: sample and cycle counts per run, plant and class; decision and feed coverage against the bounds and the held-out band (reusing `coverage_row` and the autocorrelation and variance-share code of `experiments/mpc_training_report.jl` through `src/` where they need to be shared); outcome ranges; lag autocorrelation of outcomes per run; the share of decision variance from the perturbation. Every count used later in the paper or the plan comes from this report.

## 4. Inputs

Candidates (training-data plan lines 247, 253; setup-todo): t_ads and P_I of the candidate decision; tau; two feed estimates at tau (y_feed, v_feed held value, never the later realised feed); a state summary of the true state at tau (from the saved state or `points.csv`: CO2 inventory, mean temperatures; question 10), the previous cycle's decision and purity; elapsed time in the step; for M2 and M4 the physics prediction. 5-10 inputs. The inputs are chosen once, by model selection on the training runs scored on the validation runs, with the criterion written before the selection, and then held fixed across M1-M4 so that only the physics enters differently (proposed default). Inputs are standardised with training-set statistics stored with the fit.

## 5. Dependency on W19

M2-M4 need f_phys at every sample: W19 (mapping W16 plus `predict_cycle` on N = 30 from every admissible saved state, one-cycle predictions, on the cluster; MPC pipeline session). Agreed with that session (2026-12-18): per run, a table keyed by (run ID, cycle, point) with the predicted Pu, Re, beta and the feed information used at tau (held y_feed and v_feed), for every admissible non-warm-up point of all 138 runs, in run directories `results/mpc_predictions_<UTC timestamp>_<commit>`; exact layout fixed in W19's test list, with the stage 3 PR (opened 23 Dec). Dates (MPC session, 2026-12-18): W19 pilot Sun 27 Dec, official run Mon 28 Dec, results 28-29 Dec, each submission on the user's yes. Until then M1 is fitted first and the M2-M4 code is tested on predictions made from the smoke path. Two-cycle predictions are not requested. A second pass, from no-correction states at the same points and in the same format with the state source recorded, is requested for the no-correction bracket (question 10). Agreed with the MPC session (2026-12-18; the user confirms with W19's test list in the stage 3 PR): one W19 script with a config key for the state source, `full_state` (W16's `restrict_state` of the saved plant state) or `no_correction` (the W25 estimator run open loop through each run from the saved decisions, realised durations and `feed.csv` holds under D012, stopping at each admissible point); the value in config and provenance and a `state_source` column in every row, so the two tables join on (run ID, cycle, point). No-correction initial state: the N = 30 model's own steady state from the run config's `[css]` (closed-loop plan question 4 (a), CL17), then the run's 5 warm-up cycles. Both passes go in the 27 Dec pilot and the 28 Dec run, each on the user's yes; together about 40-45 core-hours (the MPC session's estimate, from a scratch per-cycle cost).

## 6. Accuracy and calibration

On the test runs, per model and output:
- **Error against feed CO2 fraction:** RMSE and mean error of the predictive mean, binned in y_feed at tau, the held-out band 0.12 < y_feed < 0.129 shaded, with f_phys alone as the reference curve; also by plant (nominal, mild, severe).
- **Calibration:** empirical coverage of central predictive intervals at stated levels, and the negative log predictive density, inside and outside the training range, judged by run (per-run coverage, then its spread across runs), as the training-data plan requires.
- **Metric definitions (project definitions, for approval with this plan; question 2).** For test sample i with observed y_i and predictive mean mu_i and standard deviation sigma_i of the observation (noise included):
  - coverage at level c: the fraction of samples with |y_i − mu_i| <= Phi^{-1}((1+c)/2)·sigma_i, Phi the standard normal distribution function; levels c = 0.5, 0.9, 0.95 and 1 − alpha;
  - NLPD: the mean over samples of ½·log(2·pi·sigma_i²) + (y_i − mu_i)²/(2·sigma_i²);
  - both computed per run, then summarised across runs (median and range).

## 7. Learning curves

"In cycles of data from a mismatched plant, starting from training on the nominal model." Proposed: each model first fitted on the nominal-plant training runs; then refitted with k = 0, k1, k2, ... cycles from the training runs of one mismatched plant added, and scored on that plant's test runs. The subsets are by run and nested (question 4). Hyperparameters warm-started from the nominal fit or refitted: stated in the config.

## 8. Single decisions from known states

Per model and for psi = 0 and psi = psi_alpha (alpha: question 6): from a saved state at a decision point of a test run, solve ESCAPE's problem once (maximise predicted Re_omega subject to mu_Pu − psi·sigma_Pu >= Pu_min, over the admissible set U(tau), with the closed-loop plan's optimiser and settings), then simulate that cycle in the plant from the saved state with the chosen decision. Report the realised violation rate (Pu < Pu_min) against alpha and the recovery given up (open question 8 for its reference). Interface (MPC session, 2026-12-18; stable once on `origin/main`, PR A for review 20 Dec, PR B with the mapping about 21 Dec): `search_decision(pool, settings, evaluate, tau, t_solve, in_force, bounds, o; feed)` in `src/plant/controller.jl` maximises Re + omega·beta subject to Pu >= Pu_min, with `evaluate(model, d::CycleDecision) -> (; Pu, Re, beta)` as the plug point, run on a `WorkerPool` worker that owns its model. The chance constraint needs no new interface: each GP evaluator returns Pu = mu_Pu − psi·sigma_Pu and the means of Re and beta. Four evaluators of that signature, one per model:
  - M1: GP means and sigma_Pu from the inputs at tau and d; no physics call;
  - M2: `predicted_outcome(model, controller_state, feed, boundaries, d)` (one `predict_cycle` from the N = 30 state given by W16's `restrict_state` of the saved N = 100 state), then the GP with the physics prediction as inputs;
  - M3: the same physics call, plus the residual GP;
  - M4: the same physics call, both.
  - The physics-only evaluator (the reference) is the harness's own.
  NOMAD receives outputs rounded to 1e-6 (its C interface), immaterial at O(1) Pu and Re. Decision times come from these same calls.
- **Where:** saved states restart bitwise only on the machine type that wrote them, so the plant cycles run on the cluster (training-data plan Sec. 2.13, question 21). The decisions themselves can run on the cluster in the same job.
- **How many states:** 1000, stratified and paired (question 9).
- **Interval on a realised violation rate (project definition, for approval with this plan):** the 2.5 % and 97.5 % quantiles of the rate over B bootstrap resamples, each resample drawing the test runs with replacement and keeping every state of a drawn run; B and the seed in the config.

## 9. Timing

Prediction time per model (one candidate, one block of candidates) and decision time per model (one full single decision), on stated hardware (the Mac, as the setup-todo's online timing rule says), with the physics model's share separated. Written by an experiment, never copied by hand.

## 10. Code, experiments and documents

Language and environment: Julia, this package's environment (question 1). A new dependency (for example a GP package) changes `Project.toml` and `Manifest.toml` and is stated in the PR. Structure:
- `src/gp/` (or the agreed equivalent): data loading and sample selection; the sparse GP (fit, predict mean and variance); the four model wrappers; metrics; each function implementing a published equation tagged `Ref: [bibkey, Eq. n]`.
- Experiments (one script plus one config each, smoke config in the fast tier): `gp_dataset_report`, `gp_fit` (one model, one output, one split; writes the fitted parameters), `gp_evaluate` (accuracy, calibration), `gp_learning_curve`, `gp_single_decisions` (cluster array through the existing W14 wrapper), `gp_timing`.
- Specs: short-form, Titsias 2009, Perdikaris et al. 2017, Kennedy and O'Hagan 2001 (question 2); coverage and NLPD defined in Sec. 6.
- Deviations: any departure from those specs (for example a fixed noise floor, jitter, input warping) in `docs/deviations.md` with the code.
- Tracked plan: this file. State: the local file.

## 11. Test list (outline; the full list with expected values, tolerances and sources comes before code)

- Data: run-class mapping from `run_label` agrees with `run_list.toml` on all 138 (counts 104/34 read from the run list, not typed); sample selection drops exactly the warm-up and non-admissible rows on a constructed `points.csv`; no test run reaches any fit (a split invariant).
- Sparse GP, analytical limits (source tier 2): with inducing points equal to the training inputs, the sparse posterior equals the exact posterior; with one input and a known kernel, the exact posterior mean and variance against closed form; the bound is at most the exact log marginal likelihood.
- Models: M3 with a zero residual reproduces f_phys; M2 with the physics input's lengthscale large reduces to M1 (tier 2).
- Metrics: coverage and NLPD on samples drawn from a known Gaussian with `StableRNG`, sample size and tolerance stated.
- Type stability and generic number types on the prediction path (`@inferred`, ForwardDiff dual through predict).
- Smoke runs of every experiment under `mktempdir()`.
- Each test run once against deliberately wrong code.

## 12. Open questions

Put one at a time, in this order; answers recorded here.

1. **Language and stack.** Julia in this package, or Python on the GPU machine. **Answer (2026-12-18): Julia, in this package's environment, fitting on CPU, no CUDA.** Reasons: prediction must run in Julia anyway (single decisions call `predict_cycle` and NOMAD per candidate, decision time is measured there, and ESCAPE's closed loop uses the chosen GP in the Julia controller); the data size is within CPU reach for a sparse GP (to be confirmed by the first M1 fit); the project rules, `test/style.jl` and `src/runs.jl` provenance apply unchanged, and the Jutul/CUDA KernelAbstractions conflict (setup-todo, Version notes) is avoided. Whether to use AbstractGPs/ApproximateGPs as they are or implement the sparse-GP equations from the spec is decided after question 2. If CPU fits prove too slow, a separate fitting environment outside the workspace is the fallback, put to the user then.
2. **Specs for the GP methods.** Whether short-form specs are wanted, and how short. **Answer (2026-12-18): three short-form specs, only the items the code or tests read: Titsias 2009 (collapsed bound, predictive equations, and the exact-GP equations of its Sec. 2 if printed there, for the analytical-limit tests), Perdikaris et al. 2017 (input augmentation and kernel structure), Kennedy and O'Hagan 2001, JRSS B 63:425-464, doi:10.1111/1467-9868.00294 (observations = rho·f_model + delta, delta a discrepancy GP; chosen over the 2000 Biometrika paper because M3 corrects the physics model against plant data, decided 2026-12-18; the 2000 paper is credited inside Perdikaris et al. and need not be cited). Coverage and NLPD are project definitions approved in this plan (Sec. 6), not specs; no calibration source is cited.** If Titsias 2009 does not print the exact-GP equations, a test-only spec of Rasmussen and Williams 2006, Ch. 2 is added (not necessarily cited in the paper). The user adds the three PDFs to `docs/papers/`. Hensman et al. 2013 only if the collapsed bound proves too slow.
3. **The GPU machine.** Hostname, OS, GPU, CUDA; how the data reach it and results come back; GPU provenance. Deferred by the answer to question 1: needed only if the CPU fallback of question 1 is triggered.
4. **Validation and learning-curve subsets** of the 104 training runs. **Answer (2026-12-18): as recommended.** (a) One validation split, stratified by plant and policy: 10 of the 40 nominal runs (5 feedback, 5 space-filling) and 2 of the 8 runs of each mismatched plant (one per policy), 26 validation and 78 fitting runs, drawn by a config tool with a seeded `StableRNG` and committed; inputs, kernel and inducing-point count chosen on it, then each model refitted on all 104 for the test evaluation. Grouped k-fold is not used (k times the fits). (b) Learning curves: from the nominal-only fit, for each of the 8 mismatched plants add the first n cycles of its training runs in time order, runs in a seeded order, n = 0, 25, 50, 100, 250, 500, 1000, 2000; scored on that plant's 3 test runs; 3 run orders; hyperparameters refitted at each n by default (warm start a config switch); validation runs may be used here since selection is finished; test runs never. Cost-driven fallback: one order and fewer n. Basis (study design, not a spec item): splitting by the independent unit (block or grouped validation) when samples are dependent, Roberts et al. 2017, Ecography 40:913-929, doi:10.1111/ecog.02881; learning curves as error against training-set size, Viering and Loog 2023, IEEE TPAMI 45:7799-7819, doi:10.1109/TPAMI.2022.3220744. Neither needs citing in the paper unless a reviewer asks.
5. **Within-cycle correlation:** thinning or a cycle-level noise term. **Answer (2026-12-18): thinning, for fitting only.** Each training cycle contributes one sample: one of its admissible recording points, chosen at random with a seeded `StableRNG` (seed in the fit config, chosen points written to the fit's run directory). Reason: the samples of a cycle share one target (its end-of-cycle Pu, Re, beta), so fitting all of them as independent observations overstates the data about nine-fold and would make intervals too narrow; a cycle-level noise term makes the noise block-diagonal, outside Titsias 2009, needing an own derivation and a deviation. Learning-curve n in cycles is then n samples. Evaluation uses every admissible sample of the test runs. Check: one M1 fit per output with three samples per cycle (seeded, distinct tau), test accuracy and calibration compared with the one-per-cycle fit; droppable if time is short. W19 still predicts every admissible sample (cheap on the cluster; keeps the check and re-draws possible).
6. **Risk level alpha** for the single decisions. **Answer (2026-12-18): headline alpha = 0.05 (psi_alpha = Phi^{-1}(0.95)), sweep alpha = 0.01 and 0.10, a stated assumption with rationale (conventional level; violation counts measurable at a few hundred states); the same values as ESCAPE's risk sweep, confirmed with the MPC session (theirs adopted if different).** Per state and model: one search and one plant cycle for each of psi = 0 and the three psi_alpha; candidate predictions cached across the four searches (they do not depend on psi). Offline evaluation from saved states, not real-time control.
   Notation (decided 2026-12-18): the accepted risk is alpha (the formal statement's symbol; epsilon is the bed voidage in the haghpanah2013 spec); the safety margin is psi_alpha = Phi^{-1}(1 − alpha), Phi the standard normal distribution function, code name `psi`, replacing z_{1-alpha} (z is the bed coordinate; kappa is the formal statement's kernel). The formal statement still writes z_{1-alpha}; it is the user's document.
7. **Re_omega's variance.** Resolved without a question (2026-12-18): the chance constraint is on Pu only and the objective uses the predicted mean of Re_omega, which needs only the means of Re and beta; no Re-beta covariance is used. Re, beta and Pu are fitted independently and calibration is reported per output.
8. **Recovery given up:** against the same model's psi = 0 decision realised in the plant, or against the best decision for that state found on the plant. **Answer (2026-12-18): (a), plus absolute realised Re_omega.** Recovery given up = realised Re_omega of the model's psi = 0 decision minus realised Re_omega of its psi_alpha decision, from the same state; each model's realised Re_omega at each alpha is also reported in absolute terms, so models are compared directly. Gate criterion wording for ESCAPE (written before any result): among the models whose realised violation rate meets alpha, the one with the highest realised Re_omega. The plant-optimal reference (b) is left for after January.
9. **Number of single-decision states** and their selection. **Answer (2026-12-18): 1000 states from the 34 test runs, the same states for all four models (paired), drawn with a seeded `StableRNG` by a committed tool: 500 with y_feed at tau inside the held-out band, 500 in the training range; about equal numbers per test run, at most one state per cycle, chosen cycles spaced apart; tau at random among the cycle's admissible decision points. Per state: 4 models × 4 margins (psi = 0 and three psi_alpha) = 16 decisions and 16 plant cycles. Intervals on violation rates: run-level bootstrap (Sec. 8). Cost confirmed by a small pilot before the array is asked for. Fallback: 500 states (250 per stratum), dropping alpha = 0.01 first.**

10. **State information.** Full state knowledge (the true plant state mapped onto N = 30) for f_phys, or estimated states. **Answer (2026-12-18): full state knowledge for January, logged as an unrealistic simplification to improve later.** All four models get the same information: M2-M4 through f_phys from the mapped true state, M1 through a summary of the same true state at tau (for example the bed CO2 inventory and mean bed and wall temperatures), so that a physics advantage is not hidden-information advantage. Every result is labelled as under perfect state information, an upper bound on what physics adds. Logged as D024 in `docs/deviations.md` with this plan's PR (text below). Later work (not January): f_phys from UKF state estimates, the formal statement's own setup.
    - **Amended (2026-12-18): the no-correction bracket is committed for PSE**, reassessed if time is too tight. A second W19 pass gives f_phys from no-correction states (the N = 30 model run open loop through each run from the measured feed and the run's decisions, no measurement updates; the harness's `NoCorrection` estimator); M2-M4 are fitted and evaluated under both state sources, and M1's state summary is taken from the same source as the physics models' state in each bracket. Order of work: M3 first under both brackets (it is ESCAPE's default model), then M4, then M2; any cut for time falls on M2 and M4 under no correction. The paper presents the two as indicating the likely range of a state estimator's results (a UKF uses the measurements and is expected, not guaranteed, to fall between them), and says state estimation is the improvement. The no-correction-trained M3 also matches ESCAPE's fallback estimator if the UKF misses its gate (the MPC session's Monte Carlo plan decides the pairing).
    - Deviation text (as logged in D024): "The GP training data, the PSE evaluation and the single decisions start the N = 30 controller model from the true plant state mapped onto its grid (full state knowledge), and give the black-box model a summary of the true state. A real plant observes only its measurements; the formal statement's residual includes the error of the state estimate, which this omits. Results under full state knowledge are an upper bound on the benefit of physics; a no-correction bracket (open-loop states from the measured feed) gives the other end. Reason: no estimated states exist before the UKF gate (30 Dec 2026, hard limit 2 Jan 2027), after the training-data predictions (W19, 28 Dec). To improve: f_phys and state summaries from UKF estimates computed offline over the training runs from the saved measurement series with seeded noise; or the no-correction bracket."

## 13. Risks

| Risk | Fallback |
|---|---|
| W19 results arrive 28-29 Dec, leaving 29-31 Dec for M2-M4 fits and checks | M2-M4 code, tests and selection settings finished on M1 and the smoke predictions before 28 Dec, so the fits are runs only; the 31 Dec date is at risk for calibration checks of M2-M4, to be raised with the user if so |
| W19 late beyond 29 Dec | M1 complete first; M2-M4 on the runs whose predictions exist, labelled; PSE cut/keep on 5 Jan decides |
| Fits too slow on CPU | thinning; fewer inducing points; the GPU machine (question 3) |
| Inputs or kernel chosen on the test runs by accident | the split invariant test; selection only on validation runs |
| Single-decision cluster jobs late over the closure | sized and submitted before 24 Dec where possible; restarts asked for with estimates |
