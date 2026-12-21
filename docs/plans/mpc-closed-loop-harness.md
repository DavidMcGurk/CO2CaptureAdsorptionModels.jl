# MPC study: closed-loop harness, estimator interface and pilot

Status: draft for approval, 2026-12-13, revised the same day after four reviews. A short plan under the approved parent plan `docs/plans/mpc-interface-and-training-data.md` (here "the parent"; its questions 10 and 25, and the row Mon 14 Dec of its schedule, kept outside the repository). No code is written and no run is started until this plan and its test list (Sec. 4) are approved and the questions of Sec. 8 that block each item are answered. Every run longer than a few minutes is asked for separately with its estimate, and every `sbatch` is submitted only with approval for that submission.

**Scope.** What the closed-loop pilot needs, and nothing the January study can add later:

- the estimator interface, with the two cases of the bracket: `FullState` (the plant state through the plant-to-controller mapping) and `NoCorrection` (the controller model run open loop, without measurement correction), fixed so that the UKF fits behind it;
- a physics-only controller: the Mocca model at N = 30 (W17's `predict_cycle`) and the mesh adaptive direct search (MADS) of NOMAD 4 over t_ads and P_I (question 6);
- the harness: closed-loop runs on the cycle driver `run_cycle`, one config per run, through the launcher or the cluster job array (W14);
- the causality rule for decision timing (the finding of 2026-12-13, restated in Sec. 2.1) and how the solve time t_solve is measured (W21b);
- the pilot, with its criteria written here before it runs.

W16 (mapping) and W17 (prediction) are the parent's (Secs. 2.8, 2.9; tests PI27–PI32); this plan uses them, places them in its PRs (Sec. 6) and does not restate them.

This plan does not:
- build the filter: the UKF gets its own plan around 18 Dec, and this plan fixes only the interface it must fit (Sec. 2.2);
- build the Gaussian processes (fitted by 31 Dec), the breakthrough rule (built in stage 3; its parent question 25 is put here as question 10), the u_ss rung or the noise models (PI26);
- fix the January Monte Carlo design (scenarios, run counts, risk level α, ω): its own short plan, drafted Wed 23 Dec from the pilot report (Sec. 6);
- build January's modelled per-decision delay (question 2 (d)): per-plan delays in `src/plant/timing.jl` and the driver, their tests, and W21b's fit of the cost model are stage 3 work, planned with the January design; the causality rule of question 1 then reads fine, coarse ≥ d_k for every decision k;
- change the plant numerics, `test/reference/`, `docs/papers/` (the user adds the PDFs of question 6's sources) or existing `results/`, or any spec in `docs/specs/` (no spec or settings note for NOMAD; step 1b as amended 2026-12-18); the frozen path stays byte-identical (W22, PI37);
- use a scratch number as a result, a config value or a test value. Scratch figures below are labelled and used for sizing only.

**Sources.** The parent on `origin/main` at 8adbcaf, with its nominal-point decision of 2026-12-14 on `mpc/pilot-outcome` (21abebb, PR #59, Sec. 2.14); the stage 2 code at 8adbcaf, `src/plant/` (D = `driver.jl`, T = `timing.jl`) and `tools/mpc_training_design.toml` (the training pilot's design file); `docs/setup-todo.md`, MPC section (read only); `docs/derivations/plant-interface.md` (part 1, verified 2026-12-10; part 2 not yet drafted); `docs/deviations.md` (D001–D019; next free ID D020); `docs/specs/` (celik2008, eca2019, estupinanperez2019, haghpanah2013, pai2020, ward2022). Scratch = `docs/investigations/mpc-bench-{2,3,5,6}/` (gitignored, not citable).

## 1. Purpose, and what depends on this work

| Consumer | Needs from this plan | When |
|---|---|---|
| Closed-loop pilot (cluster) | harness, both estimators, physics-only controller, pilot configs and report | phase A 19–20 Dec, phase B 21–22 Dec (question 9) |
| UKF (its own plan, ~18 Dec) | `estimate` and `EstimatorInput` (Sec. 2.2) | gate 30 Dec, hard limit 2 Jan |
| The bracket (if the UKF misses the gate) | `FullState`, `NoCorrection` | 4–8 Jan |
| Hybrid and stochastic MPC rungs | the controller with its candidate evaluator swappable for a Gaussian-process-corrected one | after 31 Dec |
| January Monte Carlo (4–8 Jan) | harness, configs as an array, the pilot's cost and variance figures | 4–8 Jan |
| ESCAPE's "decision and filter times against the time available" | the t_solve rule, W21b, its January re-measurement | January |

## 2. Design

### 2.1 Causality of the decision timing

**The finding of 2026-12-13 (working log outside the repository), restated.** In `run_cycle` the plant stops at each decision point τ, the policy is called, and its plan takes effect at τ + t_solve (rule 2). When fine < t_solve the rules allow plans pending together (PI22, `test/plant/timing.jl`:144–157). Then:
1. **One leak to the policy:** the policy state returned at a decision point τ is passed in at the next decision point, τ_next (D:471), although the computation started at τ would still be running.
2. **One schedule decision from a pending plan:** the next decision time, fine or coarse interval and commitment, is chosen from `latest_accepted`, which includes a plan still pending (D:474; T:188–201). The policy never sees it.

What the policy is shown is causal: `Observation.in_force` comes from `plan_in_force` (T:310–316), and the ledger, samples and optional state are the plant's at τ. The stop is resolved by effect time (`resolve_stop`, T:378–397), also causal. In simulation the plant waits during a decision, so results are defined either way. What is at stake is the real-time claim and the core-hours, since every decision point costs a full search.

**Rule (question 1 (a); the items below that depend on it are marked "if 1 (a)").** Closed-loop runs require fine ≥ t_solve and coarse ≥ t_solve. Then τ_next ≥ τ + t_solve at every decision point τ, so at most one decision is in flight; the plan and policy state of τ exist by τ + t_solve ≤ τ_next; and the choice of τ_next is needed only at τ_next. Both items above become causal without a change to `run_cycle`. Checked in three places, each an error, never an adjustment: `check_closed_loop_timing` before the run; inside `ClosedLoopPolicy.plan`, against its own history of returned plans in the cycle (τ_prev + t_solve ≤ τ for every earlier decision point τ_prev of the cycle), which fills the `causal` column of `decisions.csv`; and after each cycle on `CycleRecord.plans`. Training runs are not affected: their decision points are recording points under a pre-drawn decision (parent Sec. 2.11).

The analysis that led to question 2 (a′): with fine = t_solve = 4 s, coarse 10 s and window 10 s, a fine point is held only when the stop is 8–10 s away (T:198–200). At the nominal stop of 63.2 s the points would be 20, 30, 40 and 50 s; at 50 s the stop is 13.2 s away, outside the window, and 60 + 4 > 63.2, so the fine interval would never be entered and P_I would be committed about 13 s before blowdown. The setup-todo's design (updates about 5 s apart, the stop committed about 4 s before blowdown) needs coarse near t_solve. The pilot therefore uses fine = coarse = t_solve (Pilot timing, below): at the nominal stop the decision points are 20, 24, …, 60 s, one every t_solve.

**Solve time (question 2).** t_solve is the time a solve takes: how long a full decision takes on stated hardware (setup-todo, Cluster item 4: online times on the Mac with parallel candidate evaluation; cluster jobs measure throughput only).

**W21b, written beforehand.** Script `experiments/decision_timing.jl`, its config and smoke config; a kept run on the Mac from a merge commit on `origin/main`, asked first (under 15 min), with no batch running and mains power. Criterion:
- What is timed: the full decision (`estimator_input`, `estimate`, search) at the first decision point τ = start, from the nominal plant's Newton start state at the design feed, with the search forced to its full candidate budget (NOMAD's evaluation budget, MAX_BB_EVAL, with the minimum mesh and frame sizes set below any reachable value so that the budget, not the mesh, ends the search; parameter names checked against NOMAD's documentation in W30): the most work a decision can do at the pilot's settings. Estimator `NoCorrection`, the costlier of the pilot's two (it advances its own controller model between decisions, where `FullState` only maps the plant state), which also keeps W21b in PR A; controller numerics of parent question 23; a stated thread count with one `CycleModel` per worker.
- Repeats: 2 decisions discarded for compilation, then 10 timed (PROVISIONAL count).
- Statistic: the maximum of the 10 (question 2 (a)).
- Result: t_solve = the larger of t_solve_launch, the t_solve of the training launch's recording (parent question 20), and the smallest admissible value (a multiple of `max_dt` of both models, `check_timing`) at or above that maximum. `tools/closed_loop_configs.jl` reads it from the tracked snapshot of W21b's kept run (`tools/decision_timing_snapshot.jl`; decision 2 of 2026-12-18); it is never typed. Under (a′) fine and coarse equal t_solve, so a larger t_solve spaces the decisions further apart; if it would leave fewer than two decision points before the nominal stop, that is put as a choice with the figures.
- Note: NOMAD evaluates its candidates in blocks of a fixed size; blocks run in sequence, so in two variables, with polls of a few points, the block rounds set much of the time (setup-todo, Manipulated variables: re-solving every 5 s needs a parallel local search).

**t_solve stays at or above t_solve_launch.** The training samples are valid only for t_ads ≥ τ + t_solve_launch (parent Sec. 2.11, B3: a sample needs t_ads ≥ τ + t_solve). A closed-loop t_solve below t_solve_launch would ask the models for decisions the samples do not cover. A measured decision faster than t_solve_launch leaves t_solve at t_solve_launch, which is still a valid real-time claim.

**W21b's t_solve is provisional.** It has no filter update and no Gaussian process (scratch, mpc-bench-3: UKF update 0.41 s on 10 threads, 2.68 s on one core). For January the delay is modelled per decision (question 2 (d), built in stage 3): W21c re-fits and checks the cost model, overhead and cost per candidate, with the January estimator and rung, and the same cost model serves every rung compared, so timing does not confound the comparison. W21c also checks two throughput conditions: the estimator's cost per sampling interval is at most the interval, and the cycle-end call finishes before the next cycle's first decision point. Known limitation, recorded 2026-12-21 (choice 1 of PR B): phase B adopts W21b's snapshot, t_solve = 9 s (`tools/closed_loop_t_solve.toml`), although r7 (`results/closed_loop_20261219T192549.357Z_4520429`, the Mac, one worker and one thread, the severe plant) took longer than 9 s for many decisions, so W21b's first decision point from the nominal plant's Newton start was not the most work a decision can do. Phase B runs on the cluster, where wall times are cost data only, and the real-time claim is W21c's: W21c times decisions at several points of the severe plant.

**In the pilot's runs** (fixed t_solve, (a′)) the real-time check is that candidates per decision are at most the budget W21b timed (`decisions.csv`); in January's, under (d), each decision's delay follows from its own count. Single-core wall times go to `decision_timing.csv` as cost data and are not compared with the Mac's times.

Scratch sizing (not a value of this plan): about 100 candidates took 27–32 s on one core (mpc-bench-6) and 4.73 s on 10 threads (mpc-bench-3). With MADS starting from the plan in force, a cycle's first decision, whose start is the previous cycle's plan, is expected to take the most evaluations; no scratch report measured that, and W21b times the full budget.

**Pilot timing.** PROVISIONAL, labelled in the configs: the training pilot's start (20 s) and t_solve (4 s; design file `[timing]`), with decisions back to back (question 2, (a′)): fine = coarse = t_solve, so a new decision starts when the previous one takes effect, the least spacing the rule of question 1 (a) allows. Stated condition: the pilot's t_solve equals t_solve_launch from parent question 20; if question 20 sets another value, the pilot follows it.

### 2.2 Estimator interface

The parent's interface (Sec. 1, row "Estimator"), with one change (question 3): the third argument is an `EstimatorInput`, not the policy's `Observation`. `estimate(estimator::Estimator, estimator_state::Any, input::EstimatorInput) -> (ControllerState, estimator_state)`.

| Object | Holds |
|---|---|
| `Estimator` | abstract; `FullState`, `NoCorrection`, later the UKF |
| `EstimatorInput` | the time span since the previous call; the `InputPiece`s over it; the measurement series over it; the plant state and plant ledger at its end only for `FullState`, otherwise nothing |
| `InputPiece` | step, step-local start and end (s), the commanded `CycleDecision`, and the measured `FeedInput`: what the feed signal reports (parent Sec. 2.7), noise-free in the pilot. It is read from the segment records, which hold the same value. A feed-noise model, once approved, is applied by the harness |
| `ControllerState` | the state on the controller grid (a `PlantState`; device primaries only where the estimator's own model produced them), its `CyclePosition`, and `head`, the `Ledger` of the cycle so far as the estimator knows it (parent Sec. 2.9) |

**What reaches an estimator is built in one place.** `estimator_input(observation, estimator)` in `estimator.jl` is the only place an `Observation` becomes an `EstimatorInput`. The ledger and state pass only for `FullState`. Measurement noise, once a model is approved (PI26), is added there from the run's noise stream. The harness sets `state_access = true` only for `FullState` and refuses it otherwise (CL6). CL5 checks that `NoCorrection` gives bitwise the same results when the plant state and ledger are poisoned.

**Additions to stage 2 (question 3).**
- (i) `Observation` gains `inputs`, the input pieces since the previous estimator call. Only `observe` (D:385) constructs `Observation`, so no existing test changes.
- (ii) Today an observation holds only the samples since the previous decision point of the cycle (D:380–386), so a filter would propagate blind through the end of adsorption, blowdown and evacuation. A cycle-end call closes this gap. `ClosedLoopPolicy` is the only caller of `estimate`: in `plan` at decision points, and in `end_cycle`, which the harness calls between cycles with the input built from `CycleRecord` (the samples after the last decision point, the pieces of the rest of the cycle).

`run_cycle`'s signature and records do not change.

**FullState.** Returns `restrict_state` (W16) of the plant state at τ, without device primaries; flows are then flagged unavailable (parent Sec. 2.7) and exist only after a propagation (parent Sec. 2.10). `head` is the plant's ledger. It keeps no memory. An input without a state is an error.

**NoCorrection.** Runs its own controller model open loop, with `advance` (W3, stage 1) through the input pieces since its last call, one segment per piece, passing positions back as returned (as TD18). It lands at τ, or at the cycle end for the cycle-end call. `head` is its own ledger. It reads no plant state, ledger or measurement; it uses only the measured feed (a measured input, setup-todo, Plant).

Piece boundaries are moved to the controller's step grid by D012's rule: the grid point at or before them. Without this, a plant hold on the 1/8 s grid would start a segment off the controller's 1 s grid, and the growth limit would refuse it (D004; parent Sec. 4, answered 2026-12-11 (ii)). When the two grids are the same, the move does nothing. Its clock starts at the first warm-up cycle. Its initial state is set by question 4.

**What the UKF needs, and gets.** The 6N state and transforms (W18; parent question 24), the input pieces between calls, the measurement series across cycle boundaries (addition (ii)), the measured feed, and noise added in `estimator_input`. Its `estimator_state` holds mean, covariance and its own models.

### 2.3 Physics-only controller

**Problem at a decision point τ.** Over 𝒰(τ) = {(t_ads, P_I): t_ads in [max(t_ads^min, τ + t_solve), t_ads^max], P_I in [P_I^min, P_I^max] ∩ [P_L, P_H]} (`DecisionBounds`, `check_decision`; the intersection with [P_L, P_H] is `check_decision`'s, not the formal statement's), maximise the predicted objective subject to predicted Pu ≥ Pu_min.
- Each candidate is one `predict_cycle` call (W17) from the `ControllerState` at τ, with its `head`, `cycles = 1`.
- The feed is the measured feed at τ, held over the prediction (no forecast in the pilot). The measured feed at τ is the `FeedInput` of the segment ending at τ: under D012 a hold starting in (τ, τ + `max_dt`) is applied from τ, so the plant's feed can change at τ itself.
- Between τ and τ + t_solve the plan in force cannot end the step (T:200), so a prediction that runs the candidate from τ follows the protocol.
- The prediction places segment boundaries where the plant will, as far as they are known at τ: the effect time τ + t_solve and the recording times, moved to the controller grid as in Sec. 2.2.

- Notation follows the user's formal statement of the controller problem (supervisor-approved LaTeX document; setup-todo, 2026-12-11):
  - Pu and Re, purity and recovery of one cycle, [haghpanah2013, Eqs. (60), (61)] (through `cycle_outcome`).
  - β = ΔN_bed/n_fed, the change over the cycle in the bed's CO2 (gas and adsorbed) per mole of CO2 fed. Decided by the user on 2026-12-13: β is defined from the cycle's stream totals, as in the formal statement, β = (n_fed − n^evac_CO2 − n^raff_CO2 − n^bd_CO2)/n_fed. The inventory form of the verified derivation (part 1, INV-1 and INV-4; its question 1, answer (a)) is kept as a check: the two differ by r_CO2/n_fed (INV-5), at most (B_k + B_fp)/n_fed in magnitude (INV-6). This departs from the derivation's answer to its question 1, which only the user can update. The code that computes β waits for its own approved test list.
  - Re_ω = Re + ω β, with ω the weight of the objective below.
  - t_solve, the time a solve takes: a plan returned at τ takes effect at τ + t_solve (parent Sec. 2.4). t_solve_launch is the t_solve of the training launch (Sec. 2.1).
  - α the accepted risk; 𝒰(τ) the admissible set.
  - Code names. Pu, Re and β name the fields of `src/plant/` and every MPC run output, this plan's `decisions.csv` and `candidates.csv` included: an explicit exception, decided by the user on 2026-12-13, to the spec-naming rule of `.claude/rules/julia-code.md`. The Haghpanah-layer functions `purity` and `recovery` keep the spec's names, and `cycle_outcome`'s docstring maps them (Ref: [haghpanah2013, Eqs. (60), (61)]). In code, configs and output columns the names are keyboard-typable (the MPC layer's ASCII convention, decided 2026-12-13): `beta`, `Re_omega`, `omega`, `tau`; Greek letters stay in prose.
- Pu_min = 0.90: the study's purity target (setup-todo, Controller), a config value.
- Objective (question 5, answered (b)). Maximise the predicted Re_ω = Re + ω β (the formal statement; the user's decision of 2026-12-08, provisional until an official closed-loop comparison). ω is derived, not tuned: the fraction of extra bed CO2 that later cycles capture, to be measured on the final model at several feeds; until then the pilot uses ω = 0.7, PROVISIONAL (the scratch estimate, mpc-bench-6), labelled in every config and output. Re and β are predicted and saved separately for every candidate, so ω changes no prediction; it changes which candidate is chosen, so runs under another ω are new runs.
- Merit and infeasible mode (question 7). The decision is NOMAD's best feasible point, the highest predicted objective among evaluated candidates with predicted Pu ≥ Pu_min. If no evaluated candidate is feasible, it is NOMAD's best infeasible point, the one with the smallest constraint violation, which with the one constraint is the highest predicted purity; the decision is flagged "infeasible mode". `merit` ranks the candidates of `candidates.csv` the same way, as a check on NOMAD's choice.

**Search (question 6, answered 2026-12-14).** The mesh adaptive direct search (MADS; Audet and Dennis 2006) with the progressive barrier for the purity constraint (Audet and Dennis 2009), as implemented in NOMAD 4 (Audet et al. 2022), called from Julia through NOMAD's public C interface (`NOMAD_jll`, NOMAD 4.5.1 in NOMAD.jl 3.0.0; installed and checked on the Mac, Julia 1.13.4, 2026-12-14; the Linux build is checked on the cluster before W26). A short-form spec of these sources (the settings used, the constraint violation and how the best feasible and infeasible points are chosen) is drafted from the PDFs before W26 and verified by the user; NOMAD's own documentation for the parameter names. Amended 2026-12-15 (draft PR #63 closed as too long): no spec of these papers. Amended 2026-12-18: no settings note either; NOMAD is a pinned package, its settings are config values, and the behaviour W30 relies on is stated in its docstring and checked by CL24 (step 1b). Decided 2026-12-19 (the user, decision (a), after PR A's CI failed CL24 (d) on Linux): the C interface hands outputs to NOMAD with six decimals, so a constraint in (0, 5e-7), Pu up to 5e-7 below Pu_min, reached NOMAD as 0 and could be chosen as feasible; the wrapper now hands a positive constraint below 1e-6 over as 1e-6 (`transferred_constraint`), so NOMAD's feasible set is the evaluator's (c ≤ 0); the record keeps the evaluator's values. CL24 (d') checks it on any machine.
- Variables, scaled by the bound half-widths of `[decision_offsets]`: a = (t_ads − t_ads,nom)/20 s, p = (P_I − P_I,nom)/20 000 Pa (the design file's PROVISIONAL additive offsets), over the box 𝒰(τ), whose lower bound on a follows τ + t_solve. The letters a and p are used neither by the formal statement nor by `docs/specs/haghpanah2013.md`.
- Outputs of one candidate (one `predict_cycle` call): the objective −Re_ω (NOMAD minimises) and the constraint Pu_min − Pu ≤ 0 as a progressive-barrier output ("PB").
- Start: the plan in force at τ (at the first decision point of a cycle, the initial plan of rule 0). Budget (maximum evaluations), initial and minimum mesh or frame sizes, poll directions, block size and seed are config values, PROVISIONAL with the design file; the seed is drawn from the run's seed and the decision's index, so a decision is reproducible on its own.
- Batches: NOMAD's block callback (`Callback_BB_block` of `NomadStdCInterface.h`), which hands the controller a block of candidates; the block size is a config value, never the thread count. The block is evaluated on the worker pool and the outputs are written back in block order, so the decision does not depend on the number of workers (CL12). NOMAD.jl's own `solve` registers no block callback, so the call goes through a small wrapper of the C interface (W30); no NOMAD code is copied or patched.
- Failures: a candidate whose prediction fails (`IncompleteSegment`, or a setter refusal) is returned to NOMAD as a failed evaluation and recorded with its reason; if all fail, no plan is returned (rule 2 keeps the plan in force). Any other exception ends the run. Worker exceptions come back through the channel, so the pool cannot deadlock.
- NOMAD caches evaluations within a decision; nothing is carried between decisions, since the state and so the objective change.
- The same optimiser finds the closed loop's nominal point after the launch: the steady-state optimum, maximum Re_ω subject to Pu ≥ Pu_min at the design feed, each evaluation a steady-state solve (parent plan, nominal point decision of 2026-12-14).

**Parallelism.** One `CycleModel` per task (parent Sec. 2.1, item 11): a fixed pool of long-lived worker tasks, each owning a controller model built serially at start-up, fed through a channel; `Threads.@spawn` per candidate is not used. The estimator owns a separate model; whether the UKF draws on the same pool is the filter plan's choice. Monte Carlo runs use one worker and one thread (`[execution]` = (1, 1)).

**Initial plan (rule 0).** The previous cycle's committed plan, `CycleRecord.plans[source].plan`, or its initial plan when `source` = 0. In the first cycle, the nominal decision. The realised decision is not used: rules 4 and 5 can move it, and a merged t_ads below t_ads_min would make `check_decision` refuse the initial plan (D:442).

### 2.4 Harness

`experiments/closed_loop.jl config.toml`: one run is one config, one plant, one feed trajectory, one mismatch draw, one rung of the ladder and one estimator.
- It reuses the training generator's readers (`exact_table`, `feed_settings`, `mpc_training_settings`, …), moved from `experiments/mpc_training.jl` to `experiments/common/` after the 17 Dec launch and guarded by W22 against the launch commit.
- `start_run` takes the one top-level `seed`. `run_rng(config)` gives the streams in a fixed order: feed first, then measurement noise (unused in the pilot), so that adding noise leaves the feed unchanged. Noise draws are to be indexed by sample run time, fixed with the noise model.
- Rungs and estimators that are compared share a seed (common random numbers), so comparisons are paired.
- Warm-up: the design file's PROVISIONAL 5 cycles after the Newton start, under the run's policy, flagged and excluded from every criterion.
- The loop: `run_cycle` per cycle, the policy state carried between cycles, `end_cycle` between them.

| Rung (setup-todo ladder) | In this plan | Policy and timing |
|---|---|---|
| Fixed nominal operation | yes | `NominalPolicy`, no decision point |
| Physics-only MPC, re-planning | yes | `ClosedLoopPolicy(estimator, controller)`, repeated timing |
| Physics-only MPC, one decision at the start of adsorption (timing variant) | yes | the same, `:single` at τ = 0 |
| Breakthrough rule, u_ss, hybrid and stochastic MPC | no | later; the policy interface takes them unchanged |

**Outputs, appended per cycle** (a killed run keeps its finished cycles):
- `cycles.csv`: the training generator's columns.
- `decisions.csv`, deterministic content only: τ, fine or coarse point, status and reason, the plan, predicted `Pu`, `Re`, `beta` and `Re_omega` of the chosen candidate, infeasible-mode flag, candidates evaluated and failed, `causal`.
- `decision_timing.csv`: per decision, estimator and search wall times and threads.
- `candidates.csv`: every candidate, with τ, t_ads, P_I, its predicted outcome or failure reason.
- `estimates.csv`: per decision point and cycle end, the bed CO2 and N2 inventory, gas and adsorbed (INV-1, verified), of the estimate against the plant state at the same time. Both are mole totals, so no mapping is needed, and the file works without W16. It is computed by the harness and never shown to the estimator. Mean temperatures are added once derivation part 2 is verified.
- Plant states at decision points and cycle ends (`state_io.jl`).
- `timing.csv`, `provenance.toml`, `config.toml`.

**Configs.** `tools/closed_loop_configs.jl` writes the pilot's configs, a launcher batch config and an array manifest from `tools/closed_loop_design.toml`. They are committed, with a byte-for-byte regeneration test, as W12 does. t_solve comes from W21b's run directory once it exists. The array path is W14's, unchanged.

### 2.5 Open choices as configuration

- Timing and solve time: `[timing]`, refused at read time unless fine, coarse ≥ t_solve (if 1 (a)).
- Controller numerics: `[controller.numerics]` (parent question 23).
- Objective, Pu_min, search settings and worker count: `[controller]`.
- Estimator: `[estimator] kind = "full_state" | "no_correction"`.
- Feed forecast: `hold` only for now.

## 3. Code to write

New files under `src/plant/` unless noted.
- Every function implementing a published equation carries `Ref:` and is checked by `spec-verifier`.
- Every argument is annotated (`estimator_state::Any`, `config_path::AbstractString`), and return types are stated only in docstrings (`test/style.jl`).
- No Mocca name beyond the parent's list is used. One dependency is added for the search (question 6): `NOMAD_jll`, whose C library W30 calls through NOMAD's public C interface (NOMAD.jl's own `solve` registers no block callback, so NOMAD.jl itself is not added); `Project.toml` and `Manifest.toml` change in W30, and `Pkg.precompile(; workspace = true)` runs after it.

| # | Item | Functions | Depends on |
|---|---|---|---|
| W17 | parent Sec. 2.9 (PR A) | `predict_cycle`, `CyclePrediction` | parent question 23 (provisional (a)) |
| W16 | parent Sec. 2.8 (PR B) | `restriction_weights`, `restrict_state`, `bed_energy` | derivation part 2 verified, parent question 22 |
| W23 | `timing.jl` addition | `check_closed_loop_timing`, `check_causal(timing, tau, returned)` | question 1 |
| W24 | `driver.jl` additions | `InputPiece`, `Observation.inputs` | question 3 |
| W25 | `estimator.jl` | `Estimator`, `EstimatorInput`, `estimator_input`, `ControllerState`, `estimate`, `initial_estimator_state`, `NoCorrection` (with the snapping of its pieces); `FullState` | W3's `advance`; questions 3, 4; W16 for `FullState` only |
| W26 | `controller.jl` | `ControllerSettings`, `admissible_set`, `merit`, `search_decision` (MADS through W30, failures, infeasible mode), the worker pool, `ClosedLoopPolicy` with `initial_plan`, `plan`, `end_cycle` | W17, W30; questions 5–7 |
| W27 | `experiments/closed_loop.jl`, `closed_loop_smoke.toml`; readers moved to `experiments/common/` | `main(config_path::AbstractString)`; unknown keys refused in every table; question 4 (a)'s start: `newton_route` (`experiments/common/`, which `src/` cannot call) with `[css]` on the controller model, passed to `initial_estimator_state` | W23–W26 |
| W28 | `tools/closed_loop_configs.jl`, `tools/closed_loop_design.toml`, `experiments/configs/closed_loop/pilot/` | configs, batch config, array manifest, W21b's kept-run config; t_solve from the launch design (phase A) or W21b's snapshot (phase B) | W27 |
| W29 | `experiments/closed_loop_report.jl`, its config and smoke config | the criteria of Sec. 5 | W27 |
| W21b | `experiments/decision_timing.jl`, its config and smoke config | the timing of Sec. 2.1 | W26 |
| W30 | `nomad.jl` | the block-evaluation wrapper of NOMAD's C interface (`createNomadProblem` with a block callback, parameters, `solveNomadProblem`, results); `NOMAD_jll` added to `Project.toml` | question 6; step 1b as amended 2026-12-18; the Linux check (done 2026-12-14) |

**Changes to existing files.**
- `src/CO2CaptureAdsorptionModels.jl`: includes and exports.
- `src/plant/driver.jl`: W24, additive. PI12's "what the policy saw" gains an assertion on `inputs`.
- `experiments/mpc_training.jl`: the readers move out, after the launch, guarded by W22.
- `test/runtests.jl`; `SMOKE_CONFIGS` and PF17 gain entries; `experiments/README.md`.

No existing assertion changes.

## 4. Test list

Prefix CL (not in use). Fast tier on the existing N = 10 fixture unless marked, with a coarser controller grid (N = 5); expected values from closed forms, invariants or determinism, never from the code under test. Each test is run once against the mutation in its last column. Tests write only under `mktempdir()`; smoke runs set `RESULTS_ROOT`. "Matched" means the controller model has the plant's grid, numerics, parameters and simulator mode (fresh), so the input snapping is the identity.

| # | Test | Expected value, tolerance | Source | Shown to fail by |
|---|---|---|---|---|
| CL1 | (if 1 (a)) `check_closed_loop_timing`: fine < t_solve, coarse < t_solve refused; fine = t_solve, coarse = t_solve accepted; `:single`, `:none` accepted | errors naming both values in s | Sec. 2.1 | `>` instead of `≥` |
| CL2 | (if 1 (a)) Synthetic protocol runs (`StableRNG`, 200 draws of passing timings and plan sequences, drawn so that at least 50 enter the fine interval, counted): no accepted plan pending at any decision point τ; `plan_in_force(τ) == latest_accepted` before τ | exact; count ≥ 50 | rules 1–3 | window test on the pending plan's stop |
| CL3 | (if 1 (a)) `check_causal` in `ClosedLoopPolicy`, with the pre-check bypassed and fine < t_solve | error naming τ_prev + t_solve and τ in s | Sec. 2.1 | check removed |
| CL4 | `FullState`: estimate equals `restrict_state` of the input's plant state, `head` the plant ledger; input without state refused | bitwise; error | Sec. 2.2 | head from the previous point |
| CL5 | `NoCorrection` over 2 cycles: `run_cycle` called directly (bypassing the harness's refusal) with `state_access = true` and a test wrapper policy that NaN-poisons the observation's state and ledger, against the run with `state_access = false` | every output bitwise equal | Sec. 2.2 | `estimator_input` passes the ledger |
| CL6 | Harness refuses `state_access = true` for any estimator but `FullState` | error naming the estimator | Sec. 2.2 | check removed |
| CL7 | `NoCorrection`, matched, from the plant's start `PlantState` with devices, on the plant's boundaries: estimate at every decision point and cycle end of two cycles | bed bitwise equal to the plant's; `head` identical to the plant's ledger (at τ and at the cycle's end); position equal | determinism (as PI30) | cycle-end call dropped; one segment per step instead of per piece (amended 2026-12-18: adsorption does not read the decision, so a plan applied at τ could not fail the test) |
| CL8 | `NoCorrection` and a prediction, unmatched: N = 10 plant at 1/8 s, N = 5 controller at 1 s, a feed hold off the controller grid | no refusal; every piece boundary the controller-grid point at or before the plant's; controller cycles close within the C1 bound | D012; D004 (growth limit); parent Sec. 4, answered 2026-12-11 (ii) | pieces not snapped |
| CL9 | Over 2 cycles, the samples passed to the estimator, cycle-end calls included, are the run's samples, each once, in order; the pieces tile each cycle | exact | Sec. 2.2 | tail of the last cycle omitted |
| CL10 | `search_decision` on synthetic objectives in (a, p) (no simulation): a concave quadratic with its maximum inside the box; a purity limit cutting the box; an empty feasible set; a maximum on the bound t_ads = τ + t_solve | the maximiser within the final mesh size; the constrained maximiser within it and feasible; infeasible mode at the purity maximiser within it; no candidate evaluated outside 𝒰(τ) | Sec. 2.3; closed form; tolerance the minimum mesh size (MADS stops when the mesh falls below it) | the bound not moved with τ; a candidate projected onto the box |
| CL11 | An evaluator that throws `IncompleteSegment` for chosen candidates, and for all; 3 workers | failures recorded and excluded; no plan when all fail; the call returns | Sec. 2.3 | exception propagates from a worker |
| CL12 | The same decision with 1 and 3 workers, evaluations returning out of order | decision and `candidates.csv` rows bitwise equal | Sec. 2.3; PI14 (c), (d) | results taken in completion order |
| CL13 | Worker pool: distinct `CycleModel`s and `Process`es; a model used from another task errors | `!==`; error | parent Sec. 2.1 item 11; PI15 | one model shared |
| CL14 | Matched closed loop with a test-only estimator that passes the plant's `PlantState` (devices included) and ledger, `:single`, constant feed: per cycle, realised Pu, Re and β against the chosen candidate's prediction. The same with `FullState`: difference reported | bitwise equal; reported, no assertion (parent Sec. 2.1 item 9) | determinism (as PI30) | prediction started at τ + t_solve; effect-time boundary left out |
| CL15 | A feed change after τ + `max_dt` does not change the decision at τ | decisions up to τ bitwise equal to the run without it | causality on the feed (as TD5) | realised later feed used |
| CL16 | Fixed nominal rung through the harness against `run_cycle` with `NominalPolicy` | records bitwise equal | determinism | harness adds a boundary |
| CL17 | Question 4 (a)'s start: the state given to `initial_estimator_state` against a direct `newton_route` call on the controller model with the config's `[css]`; no plant state read | bitwise; `converged` | D010 | the plant's start state passed |
| CL18 | Config reader: unknown key in each table; (if 1 (a)) `[timing]` with fine < t_solve | refused; no run directory made | as TD11 | key check skipped for one table |
| CL19 | Smoke runs (N = 10 plant, N = 5 controller, 2 cycles, small budget) of re-planning with each estimator (`FullState` once W16 exists): outputs complete, rows, `causal` all true, repository unchanged; same config in a second root | complete; byte-identical except `timing.csv`, `decision_timing.csv`, `provenance.toml` | experiment rules | one output not written |
| CL20 | Configs and manifest regenerated; t_solve read from a fabricated W21b run directory by run ID | byte-identical; unique stems; `seed`, `[execution]` in each; t_solve as the rule of Sec. 2.1 | as TD1, TD12 | seed derived differently; t_solve below t_solve_launch |
| CL21 | Report script on fabricated run directories | every criterion of Sec. 5 equal to the hand-computed value; absent inputs "not evaluated", never pass | as TD15 | a criterion read over warm-up cycles |
| CL22 | `decision_timing.jl` smoke run with `NoCorrection` | rows = (2 + repeats); first 2 flagged; candidates per decision = budget, with the mesh-stopping sizes of Sec. 2.1 | Sec. 2.1 | budget not forced |
| CL23 | `@inferred` and Float32/BigFloat genericity of `admissible_set` and `merit` | own type returned | `.claude/rules/julia-code.md` | a Float64 literal array |
| CL24 | W30 on a synthetic problem: the same seed twice; block sizes 1 and 4 with 1 and 3 workers and outputs returned out of order; a failed evaluation | bitwise equal results for equal block size and seed; the failed point never chosen; the search, through NOMAD's C library, runs in Float64 only (an exception to CL23's genericity, stated) | Sec. 2.3 | outputs written in completion order |

**CL24 as written 2026-12-18 (approved that day).** (a) the same seed twice: equal outcomes, record included; NOMAD's status 0 or 1; another seed gives another search. (b) shuffled completion order equals in-order; every record entry equals the function at its point; block sizes 4 and 1. (c) a failed region: no failed point chosen. (d) feasible: the chosen point feasible, its outputs exactly our own evaluation's, its objective within 1e-6 of the record's best feasible (NOMAD compares outputs after the C interface's six-decimal transfer, CPP L586). (e) all infeasible: the same with the least violation. (f) an evaluator exception rethrown after the solve; the next search equals a fresh one. (g) refusals before NOMAD is called. (h) integer inputs converted, Float64 only. (i) a different search in between changes nothing. Found while writing W30: NOMAD's status maps a stop on MIN_FRAME_SIZE to its fall-through −3, so the minimum is set as MIN_MESH_SIZE (a config value, PROVISIONAL); a failed point passes NaN to NOMAD, since NOMAD otherwise parses the outputs written for it. Objective and constraint reach NOMAD rounded to 1e-6 absolute; W26's outputs (−Re_ω, Pu_min − Pu) are O(1), so candidates closer than 1e-6 in both are ties for NOMAD.

**W26 tests as written 2026-12-18 (approved that day; merit kept as question 7 (a)).** CL10 on synthetic candidates in (t_ads, P_I) with closed-form optima (inside; cut by Pu ≥ 0.9 at t_ads ≥ 110 s; empty feasible set with the purity maximiser at the corner; optimum beyond the moving bound τ + t_solve), tolerances 0.05 s and 50 Pa from NOMAD's 1e-6 transfer on the test's curvature, and 5e-4 s below the purity boundary from the same transfer; merit agrees with NOMAD's choice within 1e-6. CL11 failures recorded and excluded, none when all fail, any other exception ends the call. CL12 1 and 3 workers with candidates finishing out of order. CL13 distinct models, one bound per worker. CL3 inside `ClosedLoopPolicy`. CL14 matched with a test-only estimator passing the plant's state and ledger: the chosen candidate's Pu, Re and β bitwise equal to the realised cycle's (`FullState`'s reported difference moves to PR B). CL15 a hold after τ + `max_dt` leaves the decision unchanged, and the feed used is the one measured at τ. CL23 genericity, and decision bounds wider than [P_L, P_H] cut to it. Found while writing them: worker tasks call each job in the latest world (`invokelatest`), since jobs are closures made after the pool started; and a driver defect from stage 2, fixed with its own test: an observation with no sample since the previous decision point (points closer than the sampling interval) had an untyped empty measurement list and could not be built.

**W27 as written 2026-12-18 (approved that day).** Decisions: (A) the training readers are not moved; `closed_loop.jl` loads `mpc_training.jl` into a module, as the omega and report scripts do, so the frozen path is untouched; (B) `state_access` is derived from `[estimator] kind`; (C) each decision's NOMAD seed is `decision_seed(seed, cycle, point)`, the first draw of `StableRNG(10^9 seed + 10^3 cycle + point)` (corrected 2026-12-19 after the review's test: the first form, seed + 10^6 cycle + point, gave runs with neighbouring seeds the same seeds at shifted points). Config: the plant tables of an mpc_training config (no `[excitation]`, no `[layout]`; `[initial]` newton or initial_bed) plus `[estimator] kind`, `[rung] kind` (nominal, replanning, single) and `[controller]` (Pu_min, omega, t_ads_scale, P_I_scale, workers; `numerics`, `css`, `search`). The controller's parameters are the case's with the run's operating departures (the nominal point) and none of its mismatch. Tests: CL6 (the refusal function), CL16 (two nominal cycles bitwise equal to `run_cycle`), CL17 (the start saved as `controller_start.bin` equals a direct Newton route on the controller model; converged), CL18 (13 refusals, no run directory), CL19 (the smoke run: every output, `causal` true, repository unchanged, byte-identical in a second root except the timing and provenance files). Found while writing them: at the last decision point τ + t_solve can reach t_ads_max, leaving the admissible set no width in t_ads; `search_decision` then returns no plan and the plan in force continues (CL10 (v)); a search over P_I alone with t_ads at its maximum would be the alternative.

**W28, W29 and W21b, decided 2026-12-18 (the user; test lists approved that day).**
1. The pilot's values come from the launch design file `tools/mpc_training_design_launch.toml` (the official nominal point of `tools/mpc_nominal_point.toml`, bounds −20/+50 s, the Roeder feed relation, t_solve_launch = 2 s), not the training pilot's design file, so the closed loop and the training data share one design.
2. PR A generates phase A's configs only (r2, r5, r6, r7); phase B's (r1, r3, r4, r8–r10, `full_state`) come with PR B. Phase A uses t_solve = t_solve_launch = 2 s, read from the design file and labelled PROVISIONAL; W21b's kept run follows PR A's merge (Mac, about 15 min, asked) and its result is a tracked snapshot (as `tools/mpc_nominal_point.toml`) that phase B's configs read.
3. PROVISIONAL, measured by phase A (CP5, CP6) before phase B: NOMAD max_evaluations 20, block_size 4, initial_frame_size 0.5 and min_mesh_size 0.01 in the scaled variables (10 s and 10 kPa; 0.2 s and 200 Pa), ORTHO N+1 QUAD; cluster jobs 8 GiB and 12 h.
4. CP4: W28 writes r2's and r6's config bodies byte-identically; CP4's excluded files gain `load_timing.toml` and `controller_css_timing.csv` (time-stamped, as CL19 excludes them).

Defaults recorded with them: feed hold 10 s as the training's; r4's single decision at τ = 0; the controller's min_dt 2^-6 s as the plant's; CP2 excludes warm-up cycles; CP6 selects runs by `[rung] kind`; CP7 compares the plans of `decisions.csv`; CP8's δ band is two-sided; CP9 uses n − 1 and is "not evaluated" in the phase A report; CP1's cluster exit codes and backup are read from a `sacct` export and the backup log named in the report config, otherwise "not evaluated"; W27 honours `states_cycles_per_file` and adds the training's per-cycle feed statistics to `cycles.csv`; W29 reads CSV with quoted fields; W21b's kept run uses 1 worker and 1 thread; under the wrapper's hard cap on evaluations (PR B, decision (a) of 2026-12-19) candidates per decision equal the budget for any block size, so the budget need not be a multiple of the block size.

Tests: CL20 regenerates phase A into a temporary directory, byte-identical to the committed tree, unique stems, `seed` and `[execution]` = (1, 1) in each, each config passing `closed_loop_settings`, r2's and r6's bodies identical, the header listing every PROVISIONAL item, t_solve equal to the design's t_solve_launch, a non-empty output directory and a t_solve below t_solve_launch refused, the phase B path reading t_solve from a fabricated W21b snapshot (mutations: seed derived differently; t_solve below t_solve_launch). CL21: the report on fabricated run directories, every criterion equal to its hand value, a missing input "not evaluated", never a pass (mutation: a criterion read over warm-up cycles). CL22: W21b's smoke run with `NoCorrection` at N = 5: rows = 2 + repeats with the first 2 flagged, candidates per decision = budget, the t_solve rule computed by hand from the rows, the snapshot written (mutation: budget not forced).
| CL25 | W24 (added 2026-12-18, approved that day): (a) the rule-5 trajectory run of `driver.jl` with the plan at 8 s: the observation's pieces (press, 0, t_press), (ads, 0, r₀), (ads, r₀, 8) with the feeds written by hand; (b) on PI12's revision and every-point runs and a run with the revision at the first point (pieces at the next point under two plans): the pieces of all decision points, joined, identical to the segment records up to the last decision time, none missing or repeated, each observation's last piece ending at its decision time; (c) `InputPiece` refuses an unknown step and invalid times, naming the value in s. PI12's "what the policy saw" asserts the pieces at τ = 2 and 6 s | identical; hand values; errors | determinism; Sec. 2.2 | pieces from the cycle's start at every point; every piece under the plan in force at τ; feed from the trajectory's first hold; pieces from the previous segment; each check removed |
| CL26 | W25 (added 2026-12-18, approved that day): `NoCorrection` given an input whose first piece does not start at its position (step and controller-grid point) | `ArgumentError` naming both positions in s; no ministep simulated | Sec. 2.2 | the check removed |

**W29 as written 2026-12-18 (for approval).** `experiments/closed_loop_report.jl`, `closed_loop_report.toml` (a template: run directories and inputs are filled in after phase A) and `closed_loop_report_smoke.toml`. CL21 (`test/closed_loop_report.jl`): four fabricated phase A runs (r2, r5, r6 on the cluster, r7 on the Mac; 3 cycles, the first a warm-up whose values would change every criterion) give every row of `criteria.csv` its hand value, with the per-run tables (`runs.csv`, `cp7.csv`, `cp8.csv`, `delta_band.csv`, `cp9.csv`); a second set (r2b with a plan refused for t_solve, r9 without an end time, failing sacct export, array check and backup log, B_fp, memory fraction, QOS fraction and timed budget set to fail) makes each pass-or-fail criterion fail; a report with one run and no inputs gives "not evaluated", with a reason and no value, for every criterion it cannot read; and the smoke run on CL19's run. Mutations, each killed: a criterion read over warm-up cycles (the approved one); per criterion, exit codes, the array check's flag and the backup ignored, CP1's not-evaluated parts counted as passes, B_fp left out, refusals for t_solve not counted, `decisions.csv` excluded from CP4, `<` in CP5 and CP8's real-time check, CP6 without its machine filter, CP7 on t_ads only, a one-sided δ band, any failure counted as a setter refusal, CP9 with n. Decided while writing it, where Sec. 5 and the decisions above leave it open (each a config entry or a stated rule):
- Warm-up cycles are excluded from every criterion read over cycles (CP2, CP3, CP6–CP9), as Sec. 2.4 says; CP3's "everywhere" is read as every decision after the warm-up. CP1, CP4 and CP5 read whole runs. Only complete runs enter CP2–CP9, as in the training report.
- CP1 is four rows and a summary: outputs complete (provenance `end_time`; every output of Sec. 2.4, the controller's start and Newton file for a controlled rung; no incomplete line; one `cycles.csv` and `timing.csv` row per cycle; `decision_timing.csv`, `estimates.csv`, `candidates.csv` and `states_index.csv` rows and state-file bytes consistent with `decisions.csv`); exit codes from `sacct -P --format=JobID,State,ExitCode` (every allocation row `0:0`, and the row `<array job>_<task>` of each cluster run's provenance present; Mac runs have no exit code here); the array check's `batch.toml` (`failed` false, no problems); the backup log's `backed up and verified (...): <run directory>` line for every run. CP1 passes only if all four pass, fails if any fails, and is otherwise not evaluated. Copied back = the directory is in the results root; the config is refused otherwise.
- CP2's value is the largest |r|/B_k (as P2); the pass is |r| ≤ B_k + B_fp.
- CP3: a refusal for t_solve is a `refused` row whose reason has `admit_plan`'s words "before tau + t_solve"; the value counts those and non-causal rows.
- CP4 compares every other file, `config.toml` included, and the file lists.
- CP5: peak RSS is the provenance's `maxrss_bytes`, the request `[job] memory_bytes` of the array manifest; cluster runs only.
- CP6: `cost_rungs = ["replanning", "single"]` (the rungs with an estimator) and `cost_machine = "cluster"` (the QOS is the cluster's) in the config; the cost is the mean `wall_s` per cycle of `timing.csv`, pooled per (estimator, rung) over runs, × 250; every group within the limit. The January projection with the UKF (180–210 s per cycle, mpc-bench-3) is not computed: it is a scratch figure, which may not be a config value.
- CP7 compares per cycle the (point, t_ads, P_I) of `decisions.csv` as written (bit for bit); differences are Mac less cluster; E_T from `cycle_outcome` of the cycle's ledger; the value is the first differing cycle or "none".
- CP8: setter refusals are failed candidates whose reason is a `CandidateRefused` (an `ArgumentError` raised while simulating the candidate, after its inputs were checked; review of 2026-12-19); decision changes compare the realised (t_ads, P_I) of consecutive cycles; predicted against realised uses the decision that set the stop (`source` > 0); time per decision is `estimate_s` + `search_s`, with `threads` reported beside it; the δ band holds the distinct plans among the successful candidates within δ of the chosen Pu on either side, the chosen one included; distinct plans are successful candidates whose (t_ads, P_I) differ by more than 1e-6 in a scaled variable, each compared in file order with those kept before it (PR B, decision (a) of 2026-12-19: NOMAD evaluates some plans twice). Evidence for 1e-6, from the successful rows of `candidates.csv` of r2, r6 and r7 (results/closed_loop_20261219T210844.107Z_4520429, closed_loop_20261219T210836.263Z_4520429, closed_loop_20261219T192549.357Z_4520429), each decision's pairs in the scaled variables (20 s, 20 kPa): copies of one plan are exactly equal or at most 2.5e-11 apart (up to about 35,000 ulps of t_ads); distinct plans are at least 4.5e-3 apart (to round-off); 1e-6 lies more than four decades above the first and three below the second. The real-time check is its own pass-or-fail row, "CP8 (real time)": the most candidates of any decision against W21b's budget, read from the `[controller.search] max_evaluations` of W21b's run directory (`timed_budget_run`). The snapshot (tools/decision_timing_snapshot.jl) holds only t_solve.toml, so CP8 (real time) reads the budget from W21b's run directory (`timed_budget_run`).
- CP9 is three reported rows (SD of mean Pu, Re, Re_omega over `[sizing]`), evaluated only when every sizing run is listed and complete, two or more; the lag-1 autocorrelation as the training report's.

Fast-tier cost, a hand estimate that has not been measured: the CL simulations are about as heavy as the generator's tests (164 s for their file in stage 2), so about 2–3 min. Stage 3's PI27–PI32 come on top, and stage 2 is at 532 s. That fits within 840 s only once PR #47 (open) merges; today's limit is 8 min. Measured and reported with each PR. No test is dropped or shortened to fit.

## 5. Pilot (question 8)

**Runs.** PROVISIONAL values from the training pilot's design file: the nominal point (the steady-state optimum of Sec. 2.3 if it exists by 18 Dec, otherwise the provisional point, labelled; parent plan, decision of 2026-12-14), the severe draw, bounds, and the feed family's test class (levels with an 1800 s dwell, 900 s ramps over the load range, AR(1) feed noise on). The 5 warm-up cycles after the Newton start are followed by 30 cycles. There is no measurement noise. r2–r7 share seed s1, so they see the same feed (common random numbers: differences between rungs are the controller's, not the feed's); r2 is r6 repeated as a separate task with its own stem, for CP4. r11 (added 2026-12-21) is r6's config at phase B's t_solve, run with phase B on PR B's code, so that CP6 has a `NoCorrection` cost at phase B's timing and r3 compares with a `NoCorrection` run that differs from it only in the estimator.

| Run | Phase | Plant | Feed | Rung | Estimator | Where |
|---|---|---|---|---|---|---|
| r1 | B | nominal | constant, design | MPC, re-planning | `FullState` | cluster |
| r2 | A | as r6, its own config and stem, same seed | | | | cluster |
| r3 | B | severe draw | family, s1 | MPC, re-planning | `FullState` | cluster |
| r4 | B | as r3 | | MPC, one decision at τ = 0 | `FullState` | cluster |
| r5 | A | as r3 | | fixed nominal | – | cluster |
| r6 | A | as r3 | | MPC, re-planning | `NoCorrection` | cluster |
| r7 | A | as r6 | | | | Mac, launcher, `member_timeout` 5 h (PROVISIONAL, about four times the estimate of 1–1.5 h) |
| r8–r10 | B | as r3, seeds s2–s4 | | | `FullState` | cluster |
| r11 | B | as r6, at phase B's t_solve on PR B's code (choice 2 of PR B, 2026-12-21) | | | `NoCorrection` | cluster |

Phase A needs no W16; phase B does (question 9). With fine = coarse (question 2, (a′)) there is no separate fine interval; the report counts decisions per cycle.

**Estimate (scratch-based, replaced by the pilot).** About 0.25 s per one-cycle candidate on one core (mpc-bench-5). About four to five decision points per cycle with the earlier timing, with about 90 candidates at the first and 30 at each later point (the grid-and-compass sizing; MADS's budget is set with the design file, and the pilot measures it). That is about 1 min of decisions plus 2–3 s of plant per cycle, so about 40 min per run including the start. Back-to-back decisions (question 2, (a′)) about double the decisions per cycle: about 1–1.5 h per run, about 12 core-hours for the nine cluster runs, and about 1.5 h of wall time after the queue. r7 takes about 1–1.5 h on the Mac.

**Criteria, written before the pilot.** Read from the run directories by W29; no number copied from program output.

| # | Criterion | Pass | If it fails |
|---|---|---|---|
| CP1 | Completion | every member exits 0, outputs of Sec. 2.4 complete, `array_check` reports no problem, outputs copied back and backed up | fix PR; repeat in the next slot |
| CP2 | Balance | every cycle's CO2 and N2 residual within its bound (INV-6, with B_fp = 1e-12 mol); the largest ratio reported | fix PR |
| CP3 | Causality (if 1 (a)) | `causal` true everywhere; no plan refused for t_solve | fix PR |
| CP4 | Determinism | r2 and r6 byte-identical except `timing.csv`, `decision_timing.csv`, `provenance.toml` | fix PR |
| CP5 | Memory | peak RSS at most 0.75 of the task's request (as P7) | larger request |
| CP6 | Cost | for `FullState` and `NoCorrection` only: measured cost per cycle × 250 cycles (the parent's run length, a stand-in) at most half the 72 h QOS limit. The January projection adds the UKF, about 180–210 s per cycle on one core (mpc-bench-3, scratch), labelled | smaller budget or fewer points, put as a choice |
| CP7 | Mac against cluster (r7, r6) | reported: first cycle whose decisions differ; per-cycle Pu, Re, β, E_T differences. A closed loop can turn round-off into another search path, so no bound follows from P10 | – |
| CP8 | Reported | decisions per cycle; candidates, failed candidates and single-core time per decision; infeasible-mode decisions; stops at the upper bound and merged stops; cycle-to-cycle decision changes; setter refusals; cycles below Pu_min (plant); predicted against realised Pu, Re and β; `NoCorrection`'s inventory errors | – |
| CP9 | Sizing, reported | lag-1 autocorrelation of per-cycle Pu per run; between-run SD of mean Pu, Re and Re_ω over r3, r8–r10 | sets the January design |

Under question 5 (b) the pilot uses January's objective with a provisional ω; if the derived ω differs, the pilot's decisions differ from January's but its costs and checks stand.

## 6. Order of work and dependencies

Each PR is squashed to a few logical commits and merged by merge commit before any kept run. W22 (about 10–25 min) is asked for first, with its estimate, before each PR. PRs: A (W17, W23–W30, W21b's script) and B (W16, `FullState`). This differs from the parent's single stage 3 PR (default 11); W18–W21 stay in the parent's stage 3 PR by 23 Dec.

| # | Work | Needs first |
|---|---|---|
| 1 | This plan; questions 1–10 | stage 2 (PR #46) merged |
| 1b | PDFs of Audet and Dennis (2006, 2009) and Audet et al. (2022) in `docs/papers/` (the user; done); `NOMAD_jll` installed and its small test run on Myriad (Linux; done 2026-12-14, deterministic). Amended 2026-12-15: no spec of the three papers (draft PR #63 closed by the user as too long). Amended 2026-12-18 (the user): no settings note either. NOMAD is used like Jutul, as a pinned package (`NOMAD_jll` 4.5.1+0 in `Manifest.toml`, its hash in each run's provenance), not like Mocca, whose physics a conformance document checks; the settings W30 passes are config values copied into each run; the behaviour W30 depends on (outputs rounded to 6 decimals by the C interface, feasibility h < H_MIN + 1e-13 with h the squared L2 violation, process-wide RNG and cache, the order of the returned solutions) is stated in W30's docstring with the header or source line and checked against the installed binary by CL24 | approval |
| 2 | Tests CL1–CL24, failing until the code exists; derivation part 2 drafted for verification | approval; questions 5–8; launch work first |
| 3 | W17 with PI30–PI32; W23, W24 | parent question 23 (provisional (a)) |
| 4 | W30 (NOMAD wrapper, dependency added, precompile), W25 (`NoCorrection`, question 4 (a)'s start), W26; the filter plan (parent) | step 1b |
| 5 | W27–W29, W21b's script; mutation checks, `spec-verifier`, fast tier, W22; PR A reviewed and merged | – |
| 6 | Phase A: cluster clone moved to the merge commit and precompiled (one-core job, approval); array r2, r5, r6 (approval); r7 on the Mac (asked) from its own worktree at the merge commit, in a slot against the training batches; report; backup | PR A on `origin/main`; cluster dry run (or the training pilot's array) passed; Julia 1.13.4 and depot on Myriad |
| 7 | W16 with PI27–PI29, `FullState`; PR B; W21b on the idle Mac (asked, under 15 min) | derivation part 2 verified and parent question 22 |
| 8 | Phase B: r1, r3, r4, r8–r10 (approval); report | PR B merged |
| 9 | Stage 3 PR (W18–W21; parent) opened. Sec. 2.3 checked against the user's formal statement of the controller problem (the supervisor-approved LaTeX document; setup-todo, 2026-12-11), differences listed for the user. January Monte Carlo design as its own short plan, from the pilot report | pilot reports |
| 10 | UKF gate (the filter plan): the UKF behind `estimate`, CL5 run against it | stage 3 merged |
| 11 | W21c: t_solve re-measured with the January estimator and rung on the idle Mac; January configs regenerated; a one-day closed-loop pilot with the chosen estimator (parent question 10) | gate; Gaussian processes fitted |

The working schedule (dates, estimates and the state of this work) is kept outside the repository, by the user's decision of 2026-12-13 on plans in git (option (b): schedule and working-state sections of plans in untracked companion files under `docs/plans/local/`; whether `docs/plans/` is tracked at all is decided after the 17 Dec launch).

## 7. Deviations and documents

No new row of `docs/deviations.md` is expected: the closed loop departs from no cited method. The estimators, the controller problem, the merit rule and the timing and t_solve rules are project definitions, recorded in this plan; the search is a cited method (MADS with the progressive barrier, NOMAD 4) used through its package, pinned, with its settings in the config (step 1b). Revised in place with the code (this plan's items):
- D004 gains the controller's numerics once parent question 23 is answered;
- D010's code location gains `experiments/closed_loop.jl` (question 4 (a));
- D012's code location gains `NoCorrection`'s snapping of pieces and the controller's held-feed prediction.

Any clamp or projection the estimators turn out to need is a deviation, asked first (D020 is the next ID).

Documents revised afterwards, each only on request: the parent's Secs. 1 and 11; the setup-todo (another session's file); `experiments/README.md` (with the code).

## 8. Open questions

| Needed by | Questions | Blocks |
|---|---|---|
| Mon 14 Dec | 1–4, 8, 9 | the tests; W23–W25; the pilot configs |
| Tue 15 Dec | 5–7 | CL10, CL11; W26 |
| Fri 18 Dec | 10; parent questions 22, 23 (W16, W17, W21b) | stage 3 |
| Before W26 | – (step 1b as amended 2026-12-18) | W30, W26 |
| Tue 15 Dec, noon | parent question 20 (bounds, t_solve_launch; the pilot uses the design file's PROVISIONAL values) | the t_solve rule of Sec. 2.1 |

1. **Causality.**
   - (a) fine ≥ t_solve and coarse ≥ t_solve: one decision in flight, `run_cycle` unchanged, checked before the run, in the policy and after each cycle. The fine branch is then held only when the stop is between fine + t_solve and the window away, so the density of re-planning follows coarse; the setup-todo's updates about 5 s apart need coarse near t_solve, at about twice the decisions.
   - (b) Overlapping decisions with a guard: the harness holds back each policy state until its plan's effect time, and the next decision time is chosen from plans in force only, which changes `run_cycle`. In real time this needs two searches at once.
   - (c) The driver skips points while a decision is in flight: in effect (a), with the configured interval no longer the one used.

   *Recommendation:* (a), with coarse = 10 s for the pilot and coarse for January set from W21b's t_solve. **Answer (2026-12-13): (a).**
2. **Solve time t_solve.**
   - (a) t_solve as Sec. 2.1: the maximum of W21b's 10 repeats at the full budget, never below t_solve_launch. It is provisional until W21c re-measures it with the January estimator and rung, and one t_solve serves every rung compared.
   - (b) As (a) with a stated quantile, overruns counted.
   - (c) Keep 4 s and report measured times against it.

   *Recommendation:* (a), with the Mac's ten threads.

   **Answer (2026-12-14):** the delay must be set by the simulation, not by the wall time of the run (a decision takes about 5 s on the Mac's ten threads and about 30 s on one cluster core, and the plant waits either way), so that a run is reproducible from its commit and seed. Two further options were set out: (a′) back-to-back decisions with a fixed delay, fine = coarse = t_solve, so a new decision starts when the previous one takes effect; (d) back-to-back decisions with a modelled delay per decision, d_k = overhead + cost per candidate × candidates evaluated, both measured once on the Mac by W21b, rounded up to the grid and never below t_solve_launch, the next decision starting at τ + d_k. (e), the measured wall time, was rejected as not reproducible. **The pilot uses (a′)** with t_solve as in (a); no change to the stage 2 timing code. **January uses (d)**, built in stage 3 after the launch: per-plan delays in `src/plant/timing.jl` and the driver, with tests, and W21b fitting and checking the cost model. For parent question 20: t_solve_launch is set to the smallest delay the closed loop is to use, since no delay may fall below it (the training samples cover only t_ads ≥ τ + t_solve_launch).
3. **What an estimator receives.** (a) `EstimatorInput` built by `estimator_input`, `Observation.inputs`, and the cycle-end call through `end_cycle` (Sec. 2.2). (b) The stage 2 `Observation` as is: no samples after the last decision point, and plant ledger in every observation. *Recommendation:* (a). **Answer (2026-12-14): (a).**
4. **NoCorrection's initial state.** (a) The controller model's own cyclic steady state at nominal decisions and the design feed (`newton_route`, `[css]`, in the harness script; D010). (b) The plant's start state mapped once (W16), which ties phase A to W16. *Recommendation:* (a). **Answer (2026-12-14): (a).**
5. **Objective for the pilot.**
   - (a) Maximise Re subject to predicted Pu ≥ 0.90, labelled as a pilot-only departure from the decision of 2026-12-08 (Re_ω).
   - (b) Re_ω now, as in the formal statement, with ω = 0.7 stated as a PROVISIONAL assumption until ω is derived.

   *Recommendation:* (b), since ω = 0 drove t_ads to its lower bound in the scratch checks, so a pilot under Re would behave unlike January. **Answer (2026-12-13): (b), ω = 0.7 provisional.**
6. **Search.** (a) Grid and compass search of Sec. 2.3; PROVISIONAL settings (n_t × n_P = 8 × 8, h, h_min, h_later, budgets) with the design file on Tue 15. (b) Nelder–Mead through a new dependency (`Project.toml`, `Manifest.toml`). (c) Grid only. *Recommendation:* (a). **Answer (2026-12-14): MADS via NOMAD 4.** The user asked for a standard optimiser with parallel batches rather than a project-defined search. A survey of the Julia packages (read from their sources, 2026-12-14) found: NOMAD 4 (MADS, progressive barrier; native constraint; deterministic by seed; batches through its C block interface, not exposed by NOMAD.jl); BOSS.jl (constrained Bayesian optimisation with kriging-believer batches; heavy dependencies, pre-1.0, determinism only through the global random number generator, overhead comparable to the 0.25 s evaluations); PRIMA.jl COBYLA (deterministic, serial); and ruled out DirectSearch.jl, BlackBoxOptim, BayesianOptimization.jl, Surrogates.jl, Metaheuristics.jl and CMA-ES for this problem. Fallback: COBYLA.
7. **Merit and infeasible mode.** (a) The merit rule of Sec. 2.3: no feasible candidate leads to the highest predicted purity, flagged. (b) Keep the plan in force. (c) The nominal decision. *Recommendation:* (a), provisional; its frequency is reported (CP8). **Answer (2026-12-14): (a).** **Reconsidered 2026-12-18, kept (a).** Alternatives weighed: (b) the highest Re_ω among candidates within δ of the best predicted Pu; (c) a penalty Re_ω − λ(Pu_min − Pu)⁺. Exploratory probes of 2026-12-15 (not kept) showed purity still rising steeply at the box's corner (long t_ads, low P_I) and recovery nearly flat (0.867–0.888 over the box), so (b) would differ from (a) by about 1–2 s of t_ads and a negligible recovery. CP8 gains one reported column: for each infeasible-mode decision, the difference in predicted Re_ω between the chosen candidate and the best candidate within δ = 0.0015 of its Pu (PROVISIONAL); if the pilot shows a material gap, (b) is reconsidered before January.
8. **Pilot runs and criteria.** (a) As Sec. 5. (b) Without r8–r10 (no between-run variance for the January design). (c) `FullState` runs only. *Recommendation:* (a). **Answer (2026-12-14): (a).** With question 2's (a′) (fine = coarse = t_solve), CP8 reports decisions per cycle instead of fine points, and the estimate of Sec. 5 is roughly doubled.
9. **Pilot dates.** (a) One pilot 19–20 Dec with everything merged on Sat 19, which needs part 2 verified and question 22 by Thu 17. (b) Two phases: A (no W16) 19–20 Dec, B (`FullState`) 21–22 Dec. (c) The whole pilot 21–22 Dec, with no slot for a second one before the closure. *Recommendation:* (b); it fits the estimate and keeps a cluster run before 21 Dec (setup-todo, Cluster item 3). **Answer (2026-12-13): (b), provisionally, pending the working schedule (kept outside the repository, Sec. 6).**
10. **Breakthrough rule (parent question 25, scheduled with this plan).** Event time (a) the first sample at or above the threshold plus the latency, or (b) the crossing found by re-running the last interval. *Recommendation:* the parent's: (a) now, with a short-form spec of Gutierrez-Ortega et al. (2023) before the ESCAPE draft. The rule (W20, PI24) is built in stage 3 by 23 Dec, so the rung exists for 4–8 Jan. **Answer (2026-12-14): (a), without a spec of Gutierrez-Ortega et al. (2023):** the rule is this project's own (the first sampled measurement at or above the threshold, plus the latency), so the paper is cited as related work only; a short-form spec is drafted only if a threshold value or a method is taken from it.

## 9. Risks

| Risk | Fallback |
|---|---|
| Launch work of 15–17 Dec leaves less time than the working schedule assumes | phase A to 21–22 Dec, phase B to 22–23 Dec |
| Derivation part 2 or W16 late | phase B moves; phase A unaffected |
| Cluster dry run not passed by Sat 19 (not recorded as passed on 13 Dec) | phase A on the Mac (about 4 × 1–1.5 h single-core, against the training batches); this misses the purpose of setup-todo Cluster item 3 |
| Myriad's SGE-to-Slurm migration or changes over UCL's closure | January runs start with a two-task smoke array (W14) before any batch |
| The Mac runs the training batches, so W21b cannot run idle | W21b in a gap between batches; the pilot keeps the PROVISIONAL t_solve |
| A decision costs far more than the scratch sizing | smaller budgets, fewer points or a larger t_solve, put as a choice with the pilot's figures |
| MADS stalls on solver noise | the minimum mesh size above the prediction's noise, reported (scratch, mpc-bench-6 C19: floor 9.75e-8 points at tolerance 1e-6 against 1e-8) |
| NOMAD's block interface or its Linux build fails | COBYLA (Powell 1994, PRIMA.jl), serial, as the fallback of question 6 |
| A mapped or estimated state refused by the setter | reported, the run stops; no clamp (parent Sec. 2.8; question 24 for the UKF) |
| Mac and cluster closed loops diverge | expected under CP7; one machine type per compared set (parent question 21) |
| PR #47 not merged, or the tier passes 840 s | the choice (parallel runner, planned after the launch, or a higher limit) put with PR A; no test cut |

## 10. State of this work

The state of this work is kept with the working schedule outside the repository (Sec. 6).
