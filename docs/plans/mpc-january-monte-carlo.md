# MPC study: January Monte Carlo design

Status: draft, revised 2026-12-27 after a check, and on 2026-12-30 for two decisions taken since: the UKF missed its gate (29 Dec; the user accepted it, so January has no UKF), and January's controller runs the real-time design of the harness plan's amendments 1 and 2 of 2026-12-30 (the current search at block 4 on 4 workers, a deadline t_solve = 12 s, each plan taking effect after a delay drawn from the Mac's measured solve times, median about 7.6 s; an overrun holds the plan in force). The revised parts are marked "Revised 2026-12-30". A short plan under `docs/plans/mpc-closed-loop-harness.md` (here "the harness plan"), which calls for it in Sec. 1 ("fix the January Monte Carlo design (scenarios, run counts, risk level α, ω): its own short plan") and in Sec. 6, row 9 ("January Monte Carlo design as its own short plan, from the pilot report"). It was due Wed 23 Dec. It has to be settled by Wed 30 Dec so that the January configs (harness plan row 11c) can be generated on Thu 31 Dec and the runs can start on Mon 4 Jan.

It also carries item 3 of `docs/plans/mpc-official-runs.md` (here "the official-runs plan", Sec. 6.3, the closed-loop objective comparison), which was folded into the January runs on 2026-12-27.

**Scope.** Which runs January makes, how many, what they cost, and how each paper's comparisons are computed from them. This plan writes no code, starts no run, and sets no value that a kept run or snapshot supplies: t_solve comes from W21c's snapshot, ω from `omega.toml`, and the map from `map.csv`. Each code item (Sec. 6) gets its own test list before any code is written. Every cluster array is asked for separately.

**Numbers.** Values measured in the pilot are cited by run ID and file and are not copied in as results. Every figure in Sec. 3.4 and Sec. 4 is sizing arithmetic (scratch), labelled as such. W21c's report replaces the cost inputs on Wed 30.

**Sources.**
- The harness plan, `docs/plans/mpc-ukf-filter.md` (the filter plan), `docs/plans/mpc-interface-and-training-data.md` (the parent), the official-runs plan and its test list `docs/plans/mpc-official-runs-tests.md`, and `docs/plans/pse-gaussian-processes.md` (the GP plan), all at 62d4fc1.
- `tools/mpc_training_design_launch.toml` (the launch design) and `tools/closed_loop_design_phase_b.toml`.
- The MPC section of `docs/setup-todo.md` and the working schedules in `docs/plans/local/` (read only).
- The kept runs named in the text, in `results/`.

## 1. Purpose: what each paper needs from January

| Paper (deadline) | Needs from January | Does not need |
|---|---|---|
| ESCAPE 37 (17 Jan 2027; has priority) | Closed-loop Monte Carlo over the ablation ladder: fixed nominal; breakthrough rule; $`u_{ss}(\hat d)`$ once per cycle (can be dropped); physics-only MPC; hybrid MPC with the GP mean; hybrid stochastic MPC with a chance constraint; a timing variant of the top controller (one decision at the start of adsorption). | — |
| PSE 2027 (15 Jan 2027) | No closed loop. Its kept single-decision array names one official January closed-loop config and reads its controller settings from it (Sec. 3.9). Same risk levels as ESCAPE (GP plan question 6). | Any closed-loop figure or table (setup-todo: no figure or table appears in both papers) |
| Item 3, closed-loop objective comparison (ESCAPE methods; official-runs plan Sec. 1 table and Sec. 6.3) | Physics-only MPC at $`Re_\omega`$ (the official ω) against Re (ω = 0) and fixed nominal, on the nominal plant and `severe1`, 4 seeds per plant (question 4) plus 1 repeat, each run ending in a settled-capture hold of L cycles. Criteria K0–K4. | — |

ESCAPE's results, as listed in the MPC section of the setup-todo:
- **Monte Carlo table**, by controller and mismatch level: purity-violation fraction; recovery against the best steady state for the same feed, and time-averaged capture; energy relative to fixed nominal, with the constant-efficiency assumption stated; productivity, with its basis stated.
- **Violation fraction against recovery**, with the stochastic MPC traced over its risk level α.
- **Trajectories for one load change**: a diagnostic plot only (source fixed in Sec. 3.5).
- **Decision and filter times** against the time available.
- **One GP test-error number**: taken from the chosen model's kept fit, not from January.

Results are due 8–10 Jan, so that writing has 8–17 Jan. PSE results run to 5 Jan. If ESCAPE is at risk on 5 Jan, PSE is cut (setup-todo, status lines).

## 2. Already fixed

Decided earlier, restated here and not asked again.

| Item | Value or rule | Decided | Source |
|---|---|---|---|
| Plant | N = 100, `max_dt` 1/8 s | 2026-12-08 | setup-todo, Plant |
| Manipulated variables | t_ads and P_I; P_L, P_H and the other step durations fixed | 2026-12-05 | setup-todo |
| Mismatch levels | uniform $`1 + h(2u - 1)`$ on five isotherm fields, h = 0.05 and 0.15 (PROVISIONAL, stated assumptions), design seed 20261217. Which draws January uses is open (question 1). | 2026-12-15 | launch design `[mismatch.levels]`; parent question 20 |
| Feed family | Load 0.5–1 mapped to $`y_{feed}`$ and flow factor (`[feed]` tables, Roeder 2014); ramp 5 %/min (ieaghg2012); 1800 s dwell and AR(1) noise (PROVISIONAL, unsourced); the launch's test class, which crosses the whole relation and enters the held-out band 0.12 < $`y_{feed}`$ < 0.129 | 2026-12-15 | launch design `[feed]`, `[held_out]`, `[classes.test]` |
| Warm-up | 5 warm-up cycles (PROVISIONAL, flagged, excluded). The scored length is open (questions 2 and 5). | 2026-12-15 | launch design `[run] warmup_cycles`; harness Sec. 2.4 |
| Controller | Maximise predicted $`Re_\omega = Re + \omega\beta`$ subject to predicted $`Pu \ge Pu_{min}`$ = 0.90; MADS through NOMAD 4.5.1, budget 20, block 4; merit (a) | 2026-12-14, 18, 25 | harness Sec. 2.3; questions 6, 7, 12 |
| Controller numerics | N = 30, `max_dt` 1 s, `first_dt` 0.05 s, `min_dt` 1/64 s; the sign of dRe/dt_ads at 1 s is a stated limitation | 2026-12-27 | harness-state; kept check `controller_step_report_20261227T094940.606Z_3079e01` |
| t_solve and delay | Revised 2026-12-30: the deadline t_solve = 12 s at 4 workers and the drawn delay, from the January snapshot of the 12 s report (`tools/closed_loop_t_solve_january.toml`) | 2026-12-30 | harness Sec. 2.1, amendments 1 and 2 of 2026-12-30; row 11c |
| ω | Constant form, exact value read by run ID from `results/omega_report_20261221T164918.024Z_0cea9f0/omega.toml`, through its tracked copy `tools/closed_loop_omega_january.toml` (Sec. 6.1, decision C, 2026-12-31); refused if `form = "none"` | 2026-12-26 | official-runs plan Sec. 9; decision pack |
| Map for the baseline rung | `map.csv` of `iso_purity_report_20261223T115157.198Z_2692ee2`, target t2, through `map_lookup` once per cycle. t2 is 0.90 plus item 5 (A)'s bias, so the map aims at plant purity 0.90 at the nominal point. Bilinear interpolation kept; its purity undershoot between nodes on different P_I levels is a stated limitation. | 2026-12-16, 24 | official-runs plan question 4 (b); decision pack |
| Nominal point | `tools/mpc_nominal_point.toml` (the retune) | 2026-12-15 | parent question 20 |
| Estimators | Revised 2026-12-30: `FullState` and `NoCorrection`, both built, each on every model-based rung (question 22); the UKF missed its gate on 2026-12-29 | 2026-12-30 | parent question 10; filter plan question 6; question 22 |
| GP model in the hybrid rungs | M3 (physics in the mean), or M4 if the gate of about 3 Jan favours it | setup-todo, Models | GP plan :12 |
| Risk levels | Headline α = 0.05, swept at 0.01 and 0.10, as PSE; under a cut, 0.01 goes first | 2026-12-18 | GP plan question 6 and question 9's fallback |
| Paired comparisons | Rungs and estimators compared on a scenario share its seed (common random numbers) | 2026-12-13 | harness Sec. 2.4 |
| Execution | One single-threaded process per member, `[execution]` = (1, 1); a timeout on every batch; the full study on the cluster | — | harness Sec. 2.1; setup-todo, Evaluation |
| Evaluation reference | B1: each draw's own plant steady state at the six on-relation load points, projected (question 13), scored at the cycle's scoring feed, with settled plateaus as a check. B1 belongs to item 7b and waits for this plan (RD5). | 2026-12-16, 23 | official-runs plan question 5, Sec. 6.4 |
| Item 3 | Nominal plus `severe1`; re-planning, falling back to τ = 0; $`\delta_{res}`$ = max(2 × SD of paired differences across seeds, repeat-pair difference), also used for K2 | 2026-12-16 | official-runs plan question 7 (a) |
| Item 3 rungs | An ω = 0 physics-only rung identical apart from ω; 4 seeds per plant (question 4, answered 2026-12-27) and 1 repeat; an end hold of L cycles, L fixed before any closed-loop output is seen | 2026-12-27 | harness-state; official-runs state |

**Recorded by this plan, not asked** (keep-current or already asked for):
- **The repeat.** One repeat of the R4 member on the nominal plant at the first seed, as item 3 asked, with `NoCorrection` (revised 2026-12-30: one estimator suffices for a repeatability check).
- **Seed rule.** C1 uses the closed-loop tool's existing `[seeds]` rule (`tools/closed_loop_configs.jl`: per-run `seed_start`, `attempts`, `clear_of`). The January design file lists one `seed_start` per seed index, spaced 1000 apart from a fresh block start, and `clear_of` names the launch run list, the phase B configs and item 6's configs, so the block is disjoint from them as item 3 requires. The launch's start-and-stride rule (`tools/mpc_training_configs.jl`) is not reimplemented.
- **Which members carry the end hold.** Only item 3's members: R1, R4 and R5 on the nominal plant and `severe1`, and the repeat; R4 and R5 with both estimators (question 22), so that item 3's comparison pairs within each estimator. The other rungs pair with them over the common scoring window (Sec. 3.3).
- **Myriad limits.** A check, not a question: on Myriad's login node, `sacctmgr show qos` and `scontrol show partition` give the QOS walltime limit and the running-job limit for this account. The 72 h QOS limit is re-checked there, since it was read before the Slurm migration. UCL support is closed until about 4 Jan, so it is not asked.

## 3. The design

### 3.1 Scenarios

A scenario is one plant (one mismatch draw) and one run seed. The seed fixes the feed trajectory and, once a noise model exists, the measurement noise. Every rung that runs on a scenario uses the same seed, and the seed indices are shared across plants (question 3), so plants are compared on the same feeds.

**Recommended set** (questions 1, 3 and 4): 18 scenarios.

| Level | Draw | Seen in GP training? | Seeds | Role |
|---|---|---|---|---|
| nominal | `nominal` | yes | s1–s4 | ESCAPE; item 3 |
| mild | `mild1` | yes | s1–s2 | ESCAPE |
| mild | `mild5` (new draw) | no | s1–s4 | ESCAPE |
| severe | `severe1` | yes | s1–s4 | ESCAPE; item 3 |
| severe | `severe5` (new draw) | no | s1–s4 | ESCAPE |

- **New draws.** `mild5` and `severe5` are appended to the launch's `[[plants]]` list, so they continue the design seed's stream; C1's test checks that the first nine plants' factors are unchanged.
- **Why new draws.** The GP was fitted on training runs of `mild1`–`mild4` and `severe1`–`severe4` (GP plan question 4 and test GD8). Scoring the hybrid rungs only on those draws would test them on mismatch they have seen. With one seen and one unseen draw per level, the table can show both, and "draws seen in GP training; feed trajectories unseen" is stated for the seen ones.
- **Feeds.** The launch's test class, so every run crosses the load range and enters the held-out band.

### 3.2 Rungs and estimators

"MPC" members are the expensive ones (Sec. 4).

| Rung | Policy | Scenarios | Estimator | Starts | Notes |
|---|---|---|---|---|---|
| R1. Fixed nominal | `NominalPolicy` (built) | all 18 | none | Mon 4 Jan | ESCAPE baseline; item 3 rival |
| R2. Breakthrough rule | `BreakthroughRule` (built; not wired into configs) | all 18 | none (measured signal) | Tue 5–Wed 6 Jan | values: question 18 |
| R3. Baseline map, $`u_{ss}(\hat d)`$ | new policy (Sec. 3.7) | all 18 | none (measured feed) | Tue 5–Wed 6 Jan | can be dropped if code time is short |
| R4. Physics-only MPC, $`Re_\omega`$, re-planning | `ClosedLoopPolicy` (built) | all 18, plus 1 repeat of nominal s1 | `FullState` and `NoCorrection` (question 22) | Mon 4 Jan | ESCAPE rung; item 3's $`c_1`$ |
| R5. Physics-only MPC, Re (ω = 0), re-planning | as R4, ω = 0 in the design | nominal and `severe1` (8) | as R4 | Mon 4 Jan | item 3 only |
| R6. Physics-only MPC, τ = 0 | `:single` (built) | nominal and `severe1` (8) | as R4 | Mon 4 Jan | timing comparison (question 19) |
| R7. Hybrid MPC, GP mean (ψ = 0) | new rung (C6) | all 18 | as R4; training source: question 24 | about Tue 5 Jan | ESCAPE |
| R8. Hybrid stochastic MPC, α = 0.05 | as R7, $`\psi_\alpha = \Phi^{-1}(1 - \alpha)`$ | all 18 | as R7 | about Tue 5 Jan | ESCAPE's top controller |
| R9. R8 at α = 0.01 and 0.10 | as R8 | `severe1` s1–s4 (4 per α) | as R7 | about Tue 5 Jan | the trade-off curve |
| R10. R8 with one decision at τ = 0 | as R8, `:single` | nominal and `severe1`, s1–s2 (4) | as R7 | about Tue 5 Jan | ESCAPE timing variant |

Under the chance constraint, predicted Pu is $`\mu_{Pu} - \psi\,\sigma_{Pu}`$ (`gp_evaluator`, `src/gp/inputs.jl`). The code name is `psi`; ε and z are not used, because they already mean voidage and the bed coordinate.

**Estimator rules (revised 2026-12-30).**
- R1–R3 use no estimator.
- The UKF missed its gate (filter plan, question 6, "Gate result": a sigma point failed in the first cycle of the 5 + 30 run; the user accepted the failure on 2026-12-29). January uses the bracket estimators, `FullState` and `NoCorrection` (parent question 10), so questions 12, 21 and 23 lapse, and question 22 decides (needed now). The UKF's configs, noise run and D033 check are kept for a later return to the filter.
- R4–R10 each run twice, with `FullState` and with `NoCorrection` (question 22, answered 2026-12-30); every comparison pairs members of the same estimator and seed, and "better than" claims use the `NoCorrection` members only.

**Timing (revised 2026-12-30).** R4–R10 run the real-time design (harness plan, amendment 2 of 2026-12-30): the deadline t_solve = 12 s from the January snapshot of the 12 s report, `[timing] delay = "drawn"` with the snapshot's fit and residual pool, and the hold rule for an overrun. R6 and R10's single decision at τ = 0 takes effect after its own drawn delay. W21c's 5 s and 10 s cases in Sec. 4 and question 7 are superseded by this.

**R2's latency** is t_solve from the snapshot, 12 s: `BreakthroughRule` refuses a latency shorter than t_solve (harness Sec. 2.4, `BreakthroughRule` as built, rule 3).

**The GP rungs (R7–R10) start after the rest.** Needed first: the gate (about 3 Jan); the chosen model's fits; a `gp_timing` run of that model (t_GP re-check, harness row 12); C6 merged. Their configs are generated after the gate. Known differences between GP training and closed-loop use are listed with C6 (Sec. 6).

### 3.3 Scoring window, run length and the end hold

**The feed is a function of run time, not of cycle number.** It is generated over `[feed] duration` in run time (`experiments/mpc_training.jl`, `feed_settings`), and a rung with longer t_ads reaches a given cycle later. Counting the scored part in cycles would let rungs on the same scenario see different stretches of the load trajectory, and the paired difference would mix the controller's effect with feed coverage. So (question 5, recommended):

- **Scoring window in run time.** Let $`c_{max}`$ be the longest possible cycle (t_press + t_ads_max + t_bd + t_evac, from the decision bounds) and $`c_{nom}`$ the nominal cycle. The window is
```math
T_0 = 5\,c_{max}, \qquad T_1 = T_0 + W\,c_{nom}
```
  with W the scored length in nominal cycles (question 2). A cycle is scored if it starts at or after $`T_0`$ and ends at or before $`T_1`$. Every rung on a scenario is scored over the same $`[T_0, T_1]`$; the number of scored cycles differs between rungs and is reported.
- **Stopping in time.** A member stops at the first cycle end at or after its stop time ($`T_1`$, or the end of the hold below). `[run] cycles` becomes an upper bound written by C1, and `[feed] duration` covers it. The stop rule is new driver code (C4), outside the frozen path.

**Item 3's end hold** (question 6, recommended (a)):
- The hold starts at the fixed run time $`T_1`$ of item 3's window (W = 250), the same for every item 3 member on a scenario.
- Its level is the noiseless load relation at the trajectory's load at $`T_1`$ (`load_relation(design, load_at(...))`, `src/plant/feed.jl`), so the seed fixes it and every rung holds the same level. The feed's own noise is off during the hold. Measurement noise is absent throughout January (question 10's answer, as its code C9 was not merged by Thu 31).
- The hold lasts L cycles (question 7), counted from the first cycle that starts at or after $`T_1`$.
- **How it is built.** C1 writes the item 3 members' feed as `kind = "table"`: the same parametric draw (same generator, same seed) up to $`T_1`$, then the hold. A test checks that the table equals the parametric draw on $`[0, T_1)`$ exactly, so the item 3 members pair with the parametric members of the same scenario over every common window. The parametric generator and the frozen path are not changed.
- **Names.** The existing `[feed] hold = 10.0` is the feed hold interval. The new entries get distinct names, proposed in C4's test list as `[run] score_start_s`, `score_end_s` and `end_hold_cycles`.
- **Scoring.** S1 is capture over the hold once settled (K1). S2 is capture over item 3's window with the bed change at ω. Raw whole-run capture is never ranked (official-runs plan Sec. 6.3).

**L replaces the stale definition.** The official-runs plan (:317) defines L as "the largest $`k_{stop}`$ of item 6". Item 6's derivation dropped $`k_{stop}`$ (`docs/derivations/omega.md` Sec. 17, Option A), so L is undefined. Question 7 sets it, as a dated amendment to the official-runs plan Sec. 6.3, before any closed-loop output is seen.

**K1's tolerance** is NOMAD's minimum mesh size in the January configs' `[controller.search]`, read from the config, not typed: 0.01 in the scaled variables, which at the current scales is 0.2 s in t_ads and 200 Pa in P_I (harness, W28 decision 3). If W40 changes the search, K1 reads the adopted value.

### 3.4 Statistics, fixed before the runs

- **Unit of analysis: the run.** Per-cycle Pu is autocorrelated within a run (lag-1 values in `cp9.csv` of `closed_loop_report_20261223T081247.628Z_904dfd4` and of `closed_loop_report_20261223T170858.096Z_8cc27ec`), so each metric is one number per run, and cycles are never counted as independent.
- **Paired differences.** For a metric m, rungs A and B and scenario s, $`\Delta_s = m_A(s) - m_B(s)`$. Per mismatch level the report gives n, the mean of $`\Delta_s`$, each $`\Delta_s`$, and a 95 % paired-t interval with n − 1 degrees of freedom.
- **One rung's own fraction** (for example R8's realised violation fraction): a run-level bootstrap over the scenarios of a level, `run_bootstrap` as PSE uses it (GP plan SD10), B and seed in the report config.
- **What α can show.** α is a per-decision predicted probability under the GP's uncertainty. With mismatch and estimation error, the realised per-cycle fraction is not expected to equal α. ESCAPE reports it beside α with its interval and claims no calibration.
- **Purity shortfall.** Next to the violation fraction, the mean of $`\max(0,\ Pu_{min} - Pu_k)`$ over scored cycles. In the four pilot re-planning runs on the severe draw (r3, r8–r10), `mean_Pu` in `cp9.csv` of 904dfd4 is below Pu_min (sizing only), so on `severe` the violation fraction may sit near 1 for physics-only MPC and fail to separate rungs. The shortfall still does.
- **Minimum detectable difference (sizing, scratch).** For a paired t test at 5 % two-sided with 80 % power,
```math
\mathrm{MDD} \approx \frac{\left(t_{0.975,\,n-1} + t_{0.80,\,n-1}\right) s_\Delta}{\sqrt{n}}
```
  which is about $`2.1\,s_\Delta`$ at n = 4 and $`1.2\,s_\Delta`$ at n = 8. Taking $`s_\Delta \le \sqrt 2`$ times the between-run SD of CP9 (`criteria.csv` of 904dfd4, rows "CP9 (SD Pu)" and "CP9 (SD Re)"; 30-cycle pilot runs on one plant) gives about half a percentage point in mean Re at n = 4. This is only an order of magnitude: January's runs are longer and cross more feeds. The January report recomputes it from January's own spread, and states it beside every "no difference" reading.
- **Item 3's** $`\delta_{res}`$ uses the 4 seeds per plant and the repeat. The repeat also gives K0's identity check: byte-identical `decisions.csv` and `cycles.csv`.
- **Batch means** within a run are a reported check only; the batch length is set in the report's test list from the January runs' own autocorrelation, before the report runs.

### 3.5 Metrics

All metrics use the plant's true outputs over the scoring window. The hold counts only for S1.

| Metric | Definition | Paper |
|---|---|---|
| Violation fraction | scored cycles with plant $`Pu < Pu_{min}`$ / scored cycles | ESCAPE; item 3 K2 |
| Purity shortfall | mean of $`\max(0,\ Pu_{min} - Pu_k)`$ | ESCAPE |
| Recovery loss | $`Re_{B1}(\bar d_k) - Re_{\omega,k}`$ (question 15), signed, over all scored cycles; with $`\bar d_k`$ the cycle's scoring feed (question 14) and $`Re_{B1}`$ from question 13. A cycle below Pu_min can give a negative loss; it is kept, and the mean over the cycles that meet Pu_min is reported beside it. | ESCAPE |
| Time-averaged capture | CO2 in the extract over the window / CO2 fed over the window | ESCAPE; item 3 S2 (with the bed change at ω) |
| Energy | [haghpanah2013, Eqs. 66–70], constant efficiency stated, as a ratio to R1 on the same scenario; aggregation: question 27 | ESCAPE |
| Productivity | basis: question 26 | ESCAPE |
| Decision and filter times | `decision_timing.csv`, against t_solve and the delay model | ESCAPE (timing from the Mac's W21c report; cluster wall times are throughput only) |
| S1 | capture over the hold once settled (K1) | item 3 |

**Trade-off figure.** Per mismatch level, violation fraction (and shortfall) against mean recovery loss: R8 at its α values, R7 as ψ = 0, R1–R6 as single points, each with its interval. Sachio et al. 2024: question 25.

**Trajectory plot source,** fixed now from the feed alone: R1, R4 and R8 on nominal s1, over the first ramp after $`T_0`$ in that seed's feed trajectory, with the dwell before and after it.

### 3.6 B1 reference and the scoring feed

- **B1 belongs to item 7b** (official-runs plan Sec. 6.4, amended 2026-12-23: "B1 stays in 7b and waits for the January design"). It is run with 7b's config tool and cell, on each scored mismatched draw, and 7b's nominal-plant cells are reused. Which cells per draw: question 13, agreed with the Official Runs session by Wed 30.
- **Off-relation feeds.** With AR(1) noise a cycle's scoring feed lies off the load relation, so B1 must be defined at any (y, f) near the relation: either bilinear in (y, f) on 7b's grid, or projected onto the relation (question 13). Decided: projected, piecewise-linear between the six on-relation loads, clamped at loads 0.5 and 1.0, with the perpendicular σ-scaled distance reported (question 13, amended 2026-12-28).
- **Projection, as C7b computes it** (wording for the test rows, 2026-12-28, agreed with Official Runs; follows from question 13's answer):
  1. Coordinates are σ-scaled, $`(y/\sigma_y,\ f/\sigma_f)`$, with $`\sigma_y`$ and $`\sigma_f`$ read from the launch design's `[feed]`. The relation is the polyline through the six load points $`(y_{table}[i], f_{table}[i])`$; load is linear along each segment, as `load_relation` interpolates it (D020).
  2. A cycle's scoring feed is projected to the nearest point on that finite polyline. Its load is the load at that point; the reported distance is the σ-scaled distance from the feed to that point. Beyond either end the nearest point is the end node (load 0.5 or 1.0), so the clamp and the distance to the end node follow from the same definition; the clamp changes only the reported distance, not the B1 value.
  3. $`Re_{B1}`$ at the projected load is linear in load between the two neighbouring load points' values (which per-cell value: question 15).
  4. A neighbouring load point without a usable B1 value (7b's `level_limit` = `unreachable`, Re_best empty, or `no_point`), and box-limited points (`box_ceiling`): question 29.
  5. The projection's error, (a) against (b) of question 13, is measured on the nominal plant only, where 7b's full grid exists, and is assumed to hold for the mismatched draws; stated as a limitation.
  6. The January report snapshots each draw's kept 7b report by run ID; each draw's `reference.csv` gives per load point the plant, load, R*(d) and Re_best each with its P_I level and t_ads, and `level_limit`, with the same header as the nominal report.
- **Scoring feed.** `cycles.csv`'s `y_feed_mean` and `v_feed_mean_m_s` are duration-weighted over every step, including steps with no feed, so they are the wrong scoring feed. Question 14 defines the window. The report (C7b) computes it by regenerating each member's feed from its config and the step times in `cycles.csv`; a test checks that the regenerated duration-weighted mean equals `cycles.csv`'s existing column. No run-time column is needed, so nothing here is on the Thu 31 path.

### 3.7 Baseline-rung policy (revised 2026-12-30)

R3's policy is drafted as the harness plan's amendment 3 of 2026-12-30 ("The baseline rung"), for approval with this plan. It keeps this section's earlier design: one lookup per cycle (`map_lookup`, target t2) at τ = 0 on the measured feed (question 17), taking effect at τ + t_solve, so no rung acts faster than a decision is allowed; a refused plan leaves the plan in force, with the reason recorded; `clamped` and `map_P_I_level_span` in `decisions.csv`. One change: the config names a tracked snapshot of the map (its source run ID and SHA-256 in the header), not the report run ID, since `results/` is not on the cluster clone (official-runs plan, Sec. 2).

### 3.8 Measurement noise

The pilot had none, and no noise model was approved (PI26). Question 10 (answered 2026-12-27): noise at Krishnamurthy et al. (2014) Fig. 3 accuracies if C9 is merged by Thu 31, otherwise none, stated. With plant noise, the UKF gate's R is the plant's actual noise plus the grid mismatch, not an assumption. The harness draws noise from the second stream of `run_rng`, so adding noise would leave the feed unchanged.

### 3.9 The config that PSE's single-decision array names

PSE's array reads `Pu_min`, ω, t_solve, the search scales and `[controller.search]` from one January config through `closed_loop_settings` (and its states tool reads t_solve from it; GP plan :227, :233). It refuses `[decision_bounds]` other than the launch's.

- C1 writes identical `[controller]`, `[controller.search]`, `[timing]` and `[decision_bounds]` into every R4 member of both estimator sets; a test checks it. Any R4 member therefore gives PSE the same settings.
- **Date.** PSE's array runs 31 Dec–2 Jan so that the ESCAPE gate (about 3 Jan) has M3/M4 single decisions. So the first January config generated is R4 on the nominal plant at s1, Thu 31 by 10:00 (Wed 30 evening if C1 and the snapshot are both merged by then). Its path goes to the PSE session that hour, and PSE confirms that its array (1000 states × 18 plant cycles) still ends by 2 Jan.

### 3.10 Sachio et al. (2024): comparison basis (question 25)

Draft for checking. Source: Sachio, Ward, Pini and Papathanasiou, "Operability-economics trade-offs in adsorption-based CO2 capture processes", *Communications Engineering* 3:94 (2024), `docs/papers/Sachio et al. - 2024 - Operability-economics trade-offs in adsorption-based CO2 capture processes.pdf`. Page numbers are the article's printed pages 1–10, which are also the PDF pages. **Sachio's Supplementary Information is not in `docs/papers/`.** The main text sends the PDEs (Note 1), the non-dimensional groups (Note 2), the cycle boundary conditions (Note 3), the KPI calculations (Note 4), the isotherm and its parameters (Note 5), the base-case parameters (Note 6), the cost inputs (Notes 7–9), the NSGA-II decision bounds (Note 10), the scale-up and KPIs of the two compared designs (Note 11) and Table S8 to that SI (pp. 6–8). Where the main text leaves something open, a candidate reading is taken from [ward2022] SI (`docs/papers/Ward and Pini - 2022 (SI).pdf`). Sachio's model was "developed during our previous work37,47" (p. 7). Both refs. are Ward & Pini 2022: ref. 37 is the IECR 61:13650 paper, which is our `[ward2022]`; ref. 47 is a different paper (Adsorption 28:161, breakthrough uncertainty quantification) and is not in `docs/papers/`. A ward2022 reading is a candidate only. It is not Sachio's statement.

**What the paper does.** It takes one fixed design of a four-step PVSA process on zeolite 13X for a 1000 MW coal plant and samples three operating decisions over a box with a Sobol sequence of 4096 points. 3458 of them satisfy the pressure filter, written $`p_H > p_I`$ on p. 3 and $`p_H \ge p_I`$ on p. 8; passing it says nothing about purity or recovery. The decisions are feed velocity $`v_F`$, high pressure $`p_H`$ and intermediate pressure $`p_I`$. Each of the 3458 is run to cyclic steady state with the high-fidelity model ("only 3458 forward simulations were required for Sobol sampling", p. 3). An ANN is trained on these samples and used to raise the resolution of the sampled set. Alpha shapes then give the "design space" in which purity ≥ 95 % and recovery ≥ 90 % hold. Around a nominal operating point (NOP), a cuboid "acceptable operating region" (AOR) is grown until a vertex reaches the boundary. Its side lengths are the "multivariate proven acceptable ranges" (MPARs), which serve as the flexibility measure (pp. 2–4, 8). Three designs are compared:
- the cost-optimal point, which is inflexible;
- the same point with the recovery constraint relaxed to 89, 88 and 85 %;
- a "maximum flexibility design" at the centre of the design space, found "using an iterative quasi-random grid search" (p. 5).

The paper reports capture cost, energy, productivity, purity and recovery for each (pp. 3–6). It is **open-loop and static**: every KPI is a CSS value at a fixed decision point, and no controller, time trajectory or disturbance sequence appears. "Flexibility" is the size of a box in decision space that is guaranteed feasible, not a measured violation frequency. The authors leave closed-loop work open: "Such information should be obtained by detailed model-based control studies using realistic process disturbance data as input" (p. 7).

**Their case against varying step times (pp. 2–3).** "We note that we have not considered the cycle step durations … Since the cycle step durations are required to be specified ahead of time in the scale-up of the system, one does not have the freedom to dynamically vary these, as this would compromise the ability of the overall system to continuously accept the full volume of flue gas being produced by the power plant." They contrast this with "a single non-interacting adsorption column, where one has the freedom to freely vary the cycle step durations to control the performance of the process operation39" (p. 3; ref. 39 is Gutierrez-Ortega et al. 2023). This bears directly on our use of $`t_{ads}`$ as a manipulated variable, and a reviewer could raise it. How our case differs: we model and control one column, the single-column case of their ref. 39. Whether a moving $`t_{ads}`$ can be kept in a staggered multi-column schedule (all columns changed together, idle steps or buffer volumes) is not something a single-column model can show. For the user to decide: state it as a limitation in ESCAPE and cite this passage.

**Why $`p_L`$ is fixed.** "there has been no in-depth assessment made in the literature on practically achievable bounds on the low pressure at a large scale. Therefore, here we have opted to fix the low pressure at a commonly reported value" (p. 3).

#### Process: theirs against ours

| Item | Sachio et al. 2024 (as printed) | Ours (January runs) | Match |
|---|---|---|---|
| Sorbent and isotherm | zeolite 13X; "extended dual-site Langmuir isotherm model"; parameters in SI Note 5 (p. 7) | zeolite 13X, dual-site Langmuir, [haghpanah2013, Eqs. 37–39, Table 2] | UNCLEAR (p. 7): the parameters are not in the main text. Candidate: the Haghpanah Table 2 values, since [ward2022] states that it uses "the same conditions and process cycle as presented by Haghpanah et al." (ward2022 p. 13653, as quoted in our spec M1). Not confirmed for Sachio. |
| Cycle | "a typical four-step pressure-vacuum swing adsorption cycle with feed pressurisation37,40. … (1) high-pressure adsorption, (2) forward blowdown, (3) reverse evacuation, and (4) feed pressurisation" (p. 7); ref. 40 is Haghpanah et al. 2013 | the same four steps, [haghpanah2013] | same configuration |
| Decisions varied | "we use the feed velocity (vF), the high-pressure (pH), and the intermediate pressure (pI) as DDs" (p. 2); bounds "pH ∈ [1, 10] bar, pI ∈ [0.05, 5] bar and vF ∈ [0.1, 2] m s−1" (p. 8) | manipulated: $`t_{ads}`$ and $`P_I`$; $`P_L`$, $`P_H`$ and the other step durations fixed (Sec. 2) | differs: their step times are fixed and their $`p_H`$ and $`v_F`$ vary; our $`t_{ads}`$ varies and $`P_H`$ is fixed. Their reason for fixed step times: see above. |
| Fixed values | "pL = 0.03 bar, tads = 50s, and tbd = tevac = 100 s" (p. 8); $`t_{pres}`$ not stated in the main text | Table 6 row at $`P_L`$ = 0.07 bar: $`P_H`$ = 5.73 bar, $`t_{bd}`$ = 54.13 s, $`t_{evac}`$ = 88.45 s, nominal $`P_I`$ = 0.53 bar, $`v_{feed}`$ = 0.15 m s⁻¹ [haghpanah2013, Table 6]; $`t_{ads}`$ from `tools/mpc_nominal_point.toml`; $`t_{press}`$ = 20 s (spec A4) | differs (operating point). $`t_{pres}`$: UNCLEAR (SI Note 6 absent). |
| Operating pressures at their reported points | At the Table 1 points (p. 4): $`p_I`$ = 1.72 bar (NSGA-II) and 1.25 bar (Sobol), both above 1 bar; $`p_H`$ ≈ 3.55 bar. Maximum-flexibility design, **read by eye** from the Fig. 6b box centres (p. 6), approximate: $`p_H`$ ≈ 6.0 bar, $`p_I`$ ≈ 0.77 bar (box about 0.61–0.92 bar), $`v_F`$ ≈ 0.80 m s⁻¹. | $`P_I`$ < 1 bar (vacuum blowdown) | differs at the Table 1 points: there the blowdown ends above atmospheric pressure (our inference, not the paper's statement: no vacuum pump is needed for that step). The flexible design's blowdown is sub-atmospheric, and its point is much closer to our Table 6 point ($`P_H`$ 5.73 bar, $`P_I`$ 0.53 bar) than the cost-optimal one is. |
| Feed | "a dry binary mixture of 15%CO2/85%N2 at a pressure of 1 bar and a temperature of 298 K" (p. 2), fixed. On flow: "Here, we have addressed variability in the flow rate; … Adsorption processes are typically modular in nature and implemented via parallel trains, meaning that this scenario can be addressed by adjusting the number of trains in use at any given time" (p. 7). Their local disturbance proxy is an offset of the decisions themselves: "the smallest disturbance in feed conditions (±0.11% with respect to nominal values of the DDs)" (p. 4). Composition is named but left for future work: "Consideration of other variables (e.g., flue gas composition) within the presented framework will be challenging" (p. 7); Fig. 1 (p. 2) names "variable flue gas feed flow rate and CO2 composition". | dry CO2/N2 at 298.15 K and $`P_f`$ = 1 bar; $`y_{feed}`$ from about 0.123 to 0.150 and flow factor from about 0.61 to 1 with load (launch design `[feed]`), with ramps and AR(1) noise | differs: their composition is fixed and flow variability is handled by the number of trains; ours moves composition and flow together with load, on one column. Their naming of composition variability, left as future work, supports our framing. |
| Column | not in the main text (SI Note 6) | [haghpanah2013, Table 3]: L = 1 m, $`r_{in}`$ = 0.1445 m | UNCLEAR (p. 7). [ward2022] SI Table S2 (SI p. 20, zeolite 13X cost-optimal processes against $`p_L`$) lists optimised column lengths of 1.57–4.18 m. At $`p_L`$ = 0.03 bar it gives L = 3.56 m, but with $`t_{ads}`$ = 67.5 s, $`t_{bd}`$ = 40.5 s and $`t_{evac}`$ = 174 s, not Sachio's 50/100/100 s, so no Table S2 column can be taken as Sachio's base case. Not known for Sachio. |
| Scale | KPIs come from one column; scale-up to parallel trains is used only for cost (p. 7) | one column | same for the process KPIs |
| Model | axially dispersed plug flow, ideal gas; LDF limited by macropore diffusion "adopting the modification of Hassan et al.49"; Darcy's law; gas and wall energy balances; WENO finite volumes; MATLAB ode15s (p. 7) | [haghpanah2013] model (LDF, Darcy, non-isothermal with wall) in Mocca.jl, N = 100 (Sec. 2) | same model family. Whether their LDF coefficient matches [haghpanah2013, Eq. 40] is UNCLEAR (SI Note 5 absent). Their discretisation is WENO; ours is Mocca's. |
| Evaluation state | CSS: "a material balance error of <0.5% over the previous five cycles for both CO2 and N2" (Eq. 1, p. 7) | per cycle, in closed loop, under a moving feed; not CSS | not comparable as a state: theirs are steady-state values, ours are transient time averages |
| Targets | "purity ≥95% and recovery ≥90%" (p. 3); recovery relaxed to 89, 88 and 85 % (p. 4) | $`Pu_{min}`$ = 0.90; recovery measured against B1 (Sec. 3.6) | differs: purity target 95 % against 90 % |

#### Metrics

| Metric | Their definition (as printed) | Where | Units | Against ours |
|---|---|---|---|---|
| Purity | $`Pu_{CO_2}(\%) = 100 \times \dfrac{n^{evac}_{CO_2,out}}{n^{evac}_{CO_2,out} + n^{evac}_{N_2,out}}`$ | Eq. 2, p. 7 | % | **Same** form as [haghpanah2013, Eq. 60]; theirs is in %, ours is a fraction. "Full details of the calculation of all process KPIs are provided in Supplementary Note 4" (p. 7), which is absent. In [ward2022] SI Eqs. 40–41 (SI p. 10) the moles come from column inventories at step ends; at CSS this does not matter, and all their values are CSS values. |
| Recovery | $`Re_{CO_2}(\%) = 100 \times \dfrac{n^{evac}_{CO_2,out}}{n^{pres}_{CO_2,in} + n^{ads}_{CO_2,in}}`$ | Eq. 3, p. 7 | % | **Same** form as [haghpanah2013, Eq. 61]. Ours, per cycle in closed loop, is not at CSS, and our "recovery loss" is measured against B1, not against a fixed 90 % target. |
| Productivity | $`Pr\ (\mathrm{mol\ m^{-3}\ s^{-1}}) = \dfrac{n^{evac}_{CO_2,out}}{V_{bed} \cdot t_{cycle}}`$ | Eq. 4, p. 7 | mol m⁻³ s⁻¹ | **Differs in stated ways.** $`V_{bed}`$ is not defined in the main text: UNCLEAR (p. 7). Candidate: $`V_{bed} = \pi r_{in}^2 L`$, "the volume of the adsorption bed" ([ward2022] SI Eq. 39, SI p. 9), which equals our spec M5 (a). Under that reading it is the same per-cycle form as ours. The basis we use is still open (question 26), and under (b) the two coincide only at a constant cycle time. Their $`t_{cycle}`$ includes a $`t_{pres}`$ that is not stated (UNCLEAR). |
| Specific energy | $`E_T\ (\mathrm{kWh\ tonne^{-1}}) = \dfrac{E_{ads} + E_{bd} + E_{evac} + E_{pres}}{m^{evac}_{CO_2,out}}`$ | Eq. 5, p. 7 | kWh tonne⁻¹ | **Differs in stated ways.** The denominator has the same basis as [haghpanah2013, Eq. 70], CO2 mass in the extract. The step energies and efficiencies are in SI Note 4 (absent): UNCLEAR (p. 7). Candidate: [ward2022] SI Eqs. 45–49 (SI p. 11) use a pressure-dependent vacuum-pump efficiency, "η(p) = 0.8 × 19.55p/(1 + 19.55p)" (Eq. 49), where we use a constant η = 0.72 [haghpanah2013]. We report energy only as a ratio to R1 (Sec. 3.5), so their absolute $`E_T`$ cannot be compared with anything we report. |
| Capture cost | $`C^{cap}_{CO_2}\ (\$\ \mathrm{tonne^{-1}}) = \dfrac{\text{Total annual cost}\ (\$\ \mathrm{yr^{-1}})}{Re_{CO_2} \cdot \dot m^{emitted}_{CO_2}\ (\mathrm{tonne\ yr^{-1}})}`$ | Eq. 6, p. 7; SI Notes 7–9 | $ tonne⁻¹ | **Not comparable**: we compute no cost. |
| AOR size, MPAR | a cuboid around the NOP "expanded outwards until one of its vertices hits the design space boundary"; MPARs are its side lengths (p. 3) | p. 3; Figs. 5a,b and 6a,b | AOR in "bar² m s⁻¹" (Fig. 5a axis), MPAR in ± % of the nominal decision | **Not comparable** to the violation fraction. Theirs is a guaranteed-feasible region of the static decision space, built on an ANN surrogate and an alpha shape. Ours is a frequency of plant purity misses over cycles under a feed trajectory. |
| KPI distributions within the AOR | Figs. 5c and 6c: "Distribution of all monitored KPIs within the identified acceptable operating region. The dashed line represents the mean value of the KPIs, while the blue dash dot line shows the KPI value at the cost-optimal point." (captions, pp. 5–6) | pp. 5–6 | as above | **Not comparable** as distributions. They are spreads over points in decision space, not over time. Probably ANN predictions, not high-fidelity runs (UNCLEAR 8). |

#### Candidate results, with conditions

All of these are CSS values at $`p_L`$ = 0.03 bar, $`t_{ads}`$ = 50 s, $`t_{bd} = t_{evac}`$ = 100 s, with a fixed 15 % CO2 feed at 1 bar and 298 K. Values marked "by eye" are approximate readings of a figure, not printed numbers.

1. **Table 1 (p. 4), cost-optimal points from NSGA-II and from the Sobol sample.** Printed values; no digitising needed. NSGA-II: $`p_H`$ 3.56 bar, $`p_I`$ 1.72 bar, $`v_F`$ 1.44 m s⁻¹, cost 61.67 $ tonne⁻¹, purity 95.0 %, recovery 90.0 %, productivity 2.03 mol m⁻³ s⁻¹, energy 516 kWh tonne⁻¹. Sobol: 3.55, 1.25, 1.40, 62.35, 96.5, 90.4, 1.98, 515. The table's footnote reads "*The percentage change of key performance indicators with respect to the NSGA-II solution." Both are high-fidelity results: the Sobol point is "the sample that has the lowest cost and that meets the purity-recovery performance targets" (p. 3). Both satisfy purity ≥ 95 % and recovery ≥ 90 %. They are not on our figure's axes.
2. **Text on the cost-optimal design (p. 4):** "the smallest disturbance in feed conditions (±0.11% with respect to nominal values of the DDs) would result in a violation of operational constraints." This is a qualitative contrast to a closed-loop violation fraction. It is not a point.
3. **Fig. 2a, b (p. 3), Pareto fronts.** Purity against recovery (unconstrained), and energy against productivity (constrained). Values would need **digitising**. None are quoted here.
4. **Fig. 4 (p. 5) and Fig. 5 (p. 5), relaxed cost-optimal designs at recovery ≥ 89, 88 and 85 %, same NOP.**
   - Printed in the figure: AOR sizes 9.5e-04, 4.3e-03 and 4.6e-03 bar² m s⁻¹ (Fig. 5a), and MPAR labels ±2.7 %, ±4.4 % and ±4.5 % on all three decisions (Fig. 5b).
   - Printed in the text (p. 4): "the size of the AOR formed increased by 4 orders of magnitude" (90 → 89 %); "the AOR size increases substantially (×4.5) when the recovery constraint is relaxed from 89% to 88%, whereas the relative increase is quite modest (7%) with a further relaxation of the constraint down to 85%"; "the 88% recovery case has a mean capture cost of 62.47 $ tonne−1 which is only 2% higher than the cost-optimal solution".
   - By eye from Fig. 5c (p. 5): the recovery distributions of the 88 % and 85 % cases reach down to only about 88.2 % (the lowest axis tick is 88.5 %); the 88 % case's mean energy is about 522 kWh tonne⁻¹. Other KPI means and spreads would need **digitising**.
5. **Fig. 6 (p. 6), maximum-flexibility design against the relaxed design at 88 %.**
   - Printed in the figure: AOR 5.7e-02 against 4.3e-03 (Fig. 6a). MPAR labels for the flexible design: ±7.8 % ($`p_H`$), ±20.1 % ($`p_I`$), ±12.5 % ($`v_F`$); ±4.4 % for each decision of the relaxed design (Fig. 6b).
   - Printed in the text (p. 6): "The most flexible design offers an AOR that is 13-fold larger than that of the relaxed cost-optimal design" (5.7e-02 / 4.3e-03 = 13.3); flexible design "70.16 $ tonne−1, which represents an increase of 12.5% relative to the cost-optimal design" (70.16 / 62.35 = 1.125); "specific capture cost (13% higher) and specific energy consumption (20% greater)" (reference unclear: UNCLEAR 9); "the nominal productivity of the two designs is similar (~2 mol m−3 s−1), but the most flexible design shows a standard deviation of 0.15 mol m−3 s−1, which is 2.5× larger".
   - By eye: NOP $`p_H`$ ≈ 6.0 bar, $`p_I`$ ≈ 0.77 bar, $`v_F`$ ≈ 0.80 m s⁻¹ (Fig. 6b box centres); mean purity about 98 %, mean recovery about 94 %, mean energy about 623 kWh tonne⁻¹ (Fig. 6c dashed lines). Its means lie well above the constraints, as the text says: "the purity and recovery achieved by the process need to exceed the strict requirements to give space around the NOP" (p. 6).
   - The printed NOP values and KPIs are in SI Note 11 and Table S8, which are absent. The Fig. 6c distributions would need **digitising**.
6. **Conclusion (p. 6), relaxation strategy:** "This approach yields moderate flexibility (variation in the operating variables of up to 4.5%), but also demands that the capture rate of the plant decreases during disturbed operation (up to 7%)." This is the paper's nearest analogue to our recovery loss. Its basis is UNCLEAR (see 4 below).
7. **Other sources of numbers (p. 8).** "The data used to generate the design problems … may be obtained from the Imperial College London Research Data repository at https://doi.org/10.14469/hpc/14329. The source data for all figures are available from the corresponding authors upon reasonable request." The design-space code is at https://github.com/stvsach/dside. Either could replace digitising. None has been fetched or checked.

#### UNCLEAR items

1. $`V_{bed}`$ in Eq. 4 (p. 7): bed volume $`\pi r_{in}^2 L`$ ([ward2022] SI Eq. 39) or solid volume. Candidate: bed volume.
2. $`E_{pres}, E_{ads}, E_{bd}, E_{evac}`$ and their efficiencies (p. 7, SI Note 4): constant η or the [ward2022] η(p) of SI Eq. 49.
3. $`t_{pres}`$, the column dimensions and the isotherm parameters (pp. 7–8, SI Notes 5–6).
4. "capture rate … decreases … (up to 7%)" (p. 6). The text does not say what it is measured against. Readings tried against Fig. 5c by eye, where recovery in the 88 % and 85 % cases reaches down to only about 88.2 %:
   - (a) points of recovery below the 90 % target: about 1.8, not 7;
   - (b) relative decrease from the cost-optimal recovery of 90.4 %: about 2.4 %, not 7;
   - (c) spread of the recovery distribution: about 2.5 points, not 7;
   - (d) "capture rate" as CO2 captured per unit time, recovery × feed flow, at the AOR corner with $`v_F`$ at −4.5 %: 0.955 × 88.2 / 90.4 ≈ 0.93, a drop of about 7 %. This matches, but is a by-eye candidate only.

   Also, "7%" on p. 4 means something else: the AOR growth from the 88 % to the 85 % case (4.6e-03 / 4.3e-03).
5. "an AOR that is 63% larger than that of the 89% recovery case" (p. 4) conflicts with the same paragraph's "×4.5" and with Fig. 5a (4.3e-03 / 9.5e-04 = 4.53). Candidate: the 63 % refers to the MPAR half-width (±4.4 % / ±2.7 % = 1.63), not to the AOR volume.
6. Text–figure inconsistency: the flexible design "can now accommodate larger variations in the DDs, namely of up to 10% (pH and vF) and 20% (pI)" (p. 6), but Fig. 6b shows ±12.5 % for $`v_F`$, above 10 %, and ±7.8 % for $`p_H`$. The conclusion's "10–20%" (p. 6) has the same problem. If any MPAR is used, the figure labels should be preferred.
7. Units of AOR size: bar² m s⁻¹ (Fig. 5a axis, p. 5) is consistent with a volume in ($`p_H`$, $`p_I`$, $`v_F`$) space. The Fig. 5a caption says "volume" (p. 5) and the Fig. 6a caption says "size" (p. 6). Nothing conflicts; noted only.
8. Whether the Fig. 5c and 6c values are ANN predictions or high-fidelity simulations (pp. 5–6, 8). The text points to ANN predictions: "No additional high-fidelity model simulations are needed to characterise a new design space under different performance constraints" (p. 4); three ANNs predict purity and recovery, energy and productivity, and capture cost, trained on a 90 %–10 % split of the high-fidelity set (p. 8); from the high-resolution set "the MPARs can be extracted, and distributions of the monitored KPIs can be evaluated" (p. 8). The same applies to the 62.47 $ tonne⁻¹ mean (p. 4). Candidate: ANN predictions.
9. Reference of "specific capture cost (13% higher) and specific energy consumption (20% greater)" (p. 6). The surrounding paragraph compares the flexible design with the relaxed 88 % design (Fig. 6); only the 12.5 % cost figure is stated as "relative to the cost-optimal design". By eye, the flexible design's mean energy (about 623 kWh tonne⁻¹, Fig. 6c) is about 1.21× the cost-optimal 515 and about 1.19× the relaxed design's mean of about 522 (Fig. 5c), so the figures do not settle which reference is meant.

#### Closing list

**Comparable as is**
- None of their results. No printed number lies on the axes of our trade-off figure (violation fraction against mean recovery loss).
- Purity and recovery *definitions* (Eqs. 2–3, p. 7): the same form as [haghpanah2013, Eqs. 60–61], in % rather than as fractions. This makes a text statement possible; it does not make their values plottable beside ours.

**Comparable with stated differences**
- Productivity (Eq. 4, p. 7; Table 1). The form is the same under the $`V_{bed}`$ = bed-volume reading (UNCLEAR 1). Differences to state: a different operating point ($`p_L`$ 0.03 against 0.07 bar, fixed 50/100/100 s steps, and at the Table 1 points $`p_I`$ > 1 bar; the flexible design, by eye, is nearer our Table 6 point but its productivity is only a distribution in Fig. 6c), CSS against closed-loop window averages, and our basis set by question 26.
- Relative energy and cost of the flexible design ("20% greater" energy, "13% higher" cost, against an unstated reference, UNCLEAR 9; "12.5%" cost relative to the cost-optimal design; p. 6), set against our energy ratio to R1. This needs the stated differences: their reference is a static design (cost-optimal or relaxed 88 %, not settled), ours is fixed nominal in closed loop; their efficiencies are unknown (UNCLEAR 2); their energy is at CSS. This would belong in text or the table, not as a point in the figure.
- "capture rate … decreases … (up to 7%)" (p. 6) as the counterpart of our recovery loss. Only once UNCLEAR 4 is resolved; the only reading found to give 7 % (by eye) is captured CO2 per unit time, recovery × feed flow, which is not a recovery loss. State it as an open-loop, worst-case-in-box, CSS quantity against a fixed recovery target, not against a per-feed best steady state (B1).

**Not comparable**
- AOR size and MPARs (Figs. 5a,b and 6a,b): static guaranteed-feasible boxes in decision space. They are not a violation frequency, and their disturbances act on $`p_H`$, $`p_I`$ and $`v_F`$, not on feed composition and flow along a load relation.
- Table 1 purity, recovery and productivity values placed on our figure's axes: they are steady-state design points under purity ≥ 95 % (ours: 0.90), at a different $`p_L`$, $`p_H`$, $`p_I`$ and step schedule, with a fixed feed.
- Absolute $`E_T`$ (Table 1, p. 4): we report energy only as a ratio to R1, and their efficiencies are unknown.
- Capture cost (Eq. 6; Tables and text): we compute none.
- KPI distributions within the AOR (Figs. 5c and 6c): spreads over decision space, probably ANN outputs (UNCLEAR 8), and would need digitising.
- Pareto fronts (Fig. 2): would need digitising, and are unconstrained or at purity ≥ 95 %.

Suggested use, for the user to decide: cite Sachio et al. 2024 in the text as the open-loop, design-side treatment of the same flexibility trade-off ("a trade-off between process economics and process operability", p. 1). It answers it with a feasible operating box at CSS; we answer it with a closed-loop violation frequency. Cite their argument against varying step times (pp. 2–3) with our single-column limitation, and their naming of flue-gas composition variability as future work (p. 7). Plot no point from it unless UNCLEAR 4 is resolved, from the SI, the data repository or the authors' source data.

## 4. Sizing (scratch arithmetic, not results; W21c replaces the inputs on Wed 30)

**Revised 2026-12-30.** The UKF rows below lapse (no UKF), and the real-time design replaces the 5 s and 10 s cases. Its decisions are back to back at the drawn delay, whose mean is about the measured mean on the Mac (7.6 s; `decision_timing_report_20261230T111338.418Z_06f2883`, 4-worker member) rounded up to the 1 s grid, so about one decision per 8 s: close to phase B's 9 s spacing, so the "10 s, bracket" row is the nearest, at about 9/8 of it. On that reading (scratch, assumptions (i)–(vi) below): about 11 h per ESCAPE R4 member, about 26 h per item 3 member with L = 100, about 15 h per GP member, and about 1,300 core-h for the 137 members with one estimator; with both estimators on R4–R10 (question 22, answered 2026-12-30) the model-based members double, about 2,400 core-h in all (B1 not included). C1 replaces this with the January configs' own projection.

**Inputs, cited, for sizing only.**
- Cost per cycle on one cluster core: `cost_per_cycle_s` in `runs.csv` of `closed_loop_report_20261223T081247.628Z_904dfd4` (phase B) and `closed_loop_report_20261223T170858.096Z_8cc27ec` (r12); fixed nominal from `runs.csv` of `closed_loop_report_20261220T093856.525Z_d021d29` (r5).
- The worst phase B re-planning member is r11 (`NoCorrection`), at the phase B spacing of 9 s.
- The UKF's cost per cycle is the scratch figure in harness CP6 ("adds the UKF, about 180–210 s per cycle", mpc-bench-3, not citable). It is read here as an extra on top of the bracket's cost, the larger of the two readings. If it is the total, the UKF rows fall to about the bracket rows.
- 7b's array: 576 members, about 650–780 core-h (setup-todo status, 2026-12-27), used for B1's per-member cost.

**Assumptions** (labelled):
- (i) Cost per cycle scales with decisions per cycle, so with 9 s / t_solve; the UKF extra does not scale.
- (ii) A GP rung costs 1.25 times the physics search, because the physics call stays in the mean; unmeasured.
- (iii) R1–R3 cost what fixed nominal costs.
- (iv) A τ = 0 member costs what r4 did, plus the UKF extra.
- (v) Cycles are counted at the nominal cycle length; a rung with longer t_ads runs fewer cycles in the same window.
- (vi) Members run at once, one per slot; the running-job limit is the Sec. 2 check.

**Per member, hours on one core (scratch).** W = 150 for ESCAPE members, W = 250 plus the hold for item 3's (question 2 (b)); 5 warm-up cycles added.

| t_solve | Estimator | R4, W = 150 | R4/R5 item 3, L = 100 | R4/R5 item 3, L = 50 | R7–R9, W = 150 |
|---|---|---|---|---|---|
| 10 s | bracket | about 10 | about 23 | about 20 | about 13 |
| 10 s | UKF | about 19 | about 44 | about 38 | about 22 |
| 5 s | bracket | about 20 | about 47 | about 40 | about 26 |
| 5 s | UKF | about 30 | about 68 | about 58 | about 35 |

**Members of the recommended design: 137.** 54 cheap (R1–R3 on 18 scenarios); 27 physics MPC (R4 on 18, R5 on 8, the repeat); 8 τ = 0 (R6); 44 GP (R7 and R8 on 18, R9 on 4 at each of two α); 4 GP τ = 0 (R10).

**Core-hours (scratch).**
- At 10 s with the UKF: about 2,100. About 1,050 start Mon 4 (R1, R4–R6), about 1,000 are GP members from about Tue 5, and R2/R3 add about 20.
- At 5 s with the UKF: about 3,100 with L = 100, about 3,000 with L = 50.
- Not in these totals: B1 at question 13 (b), about 250–300 (about 62–75 per draw; 4 mismatched draws × 6 loads × 7b's 9 P_I levels, at 7b's cost per member); the `FullState` R4 reference of question 21 (b), about 60–80; R2's calibration, under 10; and question 22 (a), which doubles R4–R10 and is not costed.
- **Other sessions' arrays on Myriad at the same time:** 7b (576 members, Sat 2 Jan, may still be running Mon 4), PSE's single-decision array (31 Dec–2 Jan), and W19's no-correction pass (to Thu 31). January's Mon 4 block queues behind whatever of these is left.

**Job requests, per block** (set in the January design file, citing their sources):
- **Walltime:** 1.5 × the block's projected member time from W21c's figures, rounded up to whole hours, at most the QOS limit. The pilot's 12 h request (`tools/closed_loop_design_phase_b.toml`) is too short for every MPC block.
- **Memory:** 8 GiB, the pilot's request, at which CP5 passed (peak RSS in `runs.csv` `maxrss_bytes` of the three pilot reports above). A 4 GiB request would not leave CP5's 0.75 margin for the largest pilot member (sizing). The UKF's peak RSS on the cluster is unmeasured: it is checked on the first UKF members (question 23).
- **Half-QOS margin.** CP6's rule asks members to finish within half the 72 h QOS limit, and any excess is "put as a choice". Item 3's members with the hold exceed it at 10 s with the UKF, and most MPC blocks do at 5 s: question 11.

**Wall time (scratch, all members of a block at once).**
- 10 s, UKF: Mon 4 block ends about Wed 6 (item 3's members, about 44 h; ESCAPE R4 members about 19 h). GP block from about Tue 5 ends about Wed 6–Thu 7. Results by Thu 7–Fri 8.
- 5 s, UKF, L = 50: item 3's members end late Wed 6 to Thu 7, the GP block about Thu 7. Results by Fri 8 with no rerun margin; the cut list is applied before submission if the projection passes Fri 8.

**Cut list.** Applied in this order, only before configs are generated or an array is submitted, never after outputs are seen:
1. R9 at α = 0.01 (PSE drops it first).
2. R9 at α = 0.10. The curve then has ψ = 0 and α = 0.05.
3. R10. The timing variant is reported for the physics rung only (R6).
4. R7 and R8 on `severe1` s3–s4 (R4 and R5 keep them for item 3).
5. Item 3's `severe1` members only (the fallback to τ = 0 withdrawn; user, 2026-12-30): R5 on `severe1` goes; R1 and R4 on `severe1` stay as ESCAPE's scored members at W = 150, without the end hold.
6. L from 100 to 50.

R2 and R3 are cut only for code time (Sec. 6), never for compute.

## 5. Schedule and slip rules

| Date | Item | Depends on |
|---|---|---|
| Sun 27 Dec | This plan drafted and revised | — |
| Mon 28 Dec | W19 official (GP); PSE PR 2 (`gp_fixed`, rebuilt `gp_evaluator`) | — |
| Mon 28–Tue 29 Dec | Test lists for C1, C4, C5, C6 and C8 sent to the user together, written against this plan's recommendations and amended if an answer differs; Myriad limits checked (Sec. 2); B1 basis agreed with Official Runs | this draft |
| Tue 29 Dec, day | UKF gate run | filter plan |
| Tue 29–Wed 30 Dec, night | W21c timing batch, idle Mac | PR C |
| Wed 30 Dec (as happened) | W21c report (nothing met 5 s); the 12 s confirmation batch and the real-time design (harness amendments 1–2); UKF gate failed; questions 7, 17 and 22 answered; this plan revised | — |
| Thu 31 Dec–Fri 1 Jan | The real-time PR merged; the 12 s report as a kept run and its January snapshot; the baseline rung (harness amendment 3) built; C1, C4, C5 built after their test lists are approved | snapshot; test lists |
| Fri 1 Jan | PSE's config (R4, nominal, s1) generated and sent to PSE; C1, C4, C5 merged (mutation checks, review, fast tier); configs for R1, R4–R6 with both estimators | C1; snapshot |
| Sat 2 Jan | The no-correction W19 pass for the `no_correction`-trained GP fit (question 24 (b)) | W19 test list |
| About Sun 3 Jan | GP gate; chosen model; t_GP re-check (row 12); GP rung configs | fits; C6 |
| Mon 4 Jan | Two-task smoke array, then R1 and R4–R6 arrays, and B1 (each asked); C2, C3 and R2's calibration start | configs; Myriad |
| About Tue 5 Jan | R7–R10 arrays (asked), `FullState` members with the `full_state` fit, `NoCorrection` members if the `no_correction` fit was kept by Sun 3; PSE cut-or-keep decision | C6 merged; gate |
| Tue 5–Wed 6 Jan | R2 and R3 configs and arrays (about 1 h per member; done within hours) | C2, C3, R3 amendment, question 18 |
| Wed 6–Fri 8 Jan | Members finish; January report and item 3 report as kept runs | C7b, C7c |
| 8–10 Jan | Results to ESCAPE and the thesis | — |
| 11–14 Jan | LAPSE deposit | — |
| 15 Jan / 17 Jan | PSE / ESCAPE | — |

**Slip rules.**
- **No snapshot by Fri 1.** Configs at a fixed 12 s, labelled, regenerated once the snapshot exists (harness row 11c). PSE is told the same hour.
- **C1 not merged by Thu 31 noon.** PSE is told at once; whether its array waits or starts on its labelled smoke config is PSE's choice under its own plan.
- **No `no_correction`-trained GP fit kept by Sun 3.** The GP rungs' `NoCorrection` members are cut and stated (question 22).
- **The R3 amendment or C2 not merged by Wed 6.** R3 is dropped and stated as dropped (the rung the setup-todo allows to be dropped).
- **Question 18 not settled, or C3 not merged, by Wed 6.** R2 is dropped and stated.
- **C6 not merged by about Tue 5 Jan.** Question 20.
- **Projected wall time passes Fri 8.** The cut list, in order, before submission.
- **The smoke array fails on Myriad.** Members are held until it passes. The core-hours do not fit on the Mac, so a failure lasting past Tue 5 is reported as a risk to ESCAPE at the 5 Jan decision.

### 5.1 Failed runs, fixed before any run

A run cannot resume: a killed run keeps only its finished cycles (harness Sec. 2.4).
- **Resubmit once** with the same config, only if its projected end is before Fri 8 noon. The rerun should be byte-identical apart from timing and provenance; the repeat member shows that this holds.
- **A missing member** removes its scenario from the comparisons that pair with that rung only. Each dropped pair is listed.
- **Truncated runs** (killed before $`T_1`$) are excluded, not scored on a prefix, and listed with the cycle they reached.
- **Failures caused by the controller** (for example a plant or solver failure under a decision the controller chose, or every candidate failing) are outcomes: counted and reported per rung, never dropped. Only infrastructure failures (node loss, walltime, out of memory) are resubmitted.
- **No selective rerun** after any output of that rung has been seen.

## 6. Code and tests needed

Each item gets its own test list, with expected values and sources, before any code is written. Sizes are rough. Thu 31 holds only what R1 and R4–R6 need, plus PSE's config.

| Item | Content | Size | Needed by |
|---|---|---|---|
| C1 | January path of `tools/closed_loop_configs.jl` (row 11c). Already built: `january_t_solve` and `check_january_search` (:111–191). To build: `omega.toml` by run ID (refuses `form = "none"`); the plants block with the new draws (first nine unchanged); seed indices from the January design file under the existing `[seeds]` rule; the window and stop times of Sec. 3.3; item 3's table feeds; one config per member; array manifests with per-block walltime and memory; identical controller sections across R4 (Sec. 3.9); byte-for-byte regeneration test. `map.csv` reading moves to C2. | medium | Thu 31 (PSE's config by 10:00) |
| C4 | Driver stop in run time and the end hold (Sec. 3.3): `[run] score_start_s`, `score_end_s`, `end_hold_cycles` (names fixed in the test list); test that an item 3 table feed equals the parametric draw on $`[0, T_1)`$ exactly; stop-time and hold-count tests | small–medium | Thu 31 |
| C5 | R5 through the design file (ω = 0, never from `omega.toml`); the repeat member; test that only ω differs between R4 and R5 configs | small | Thu 31 |
| C8 | Lift the guard on the UKF with `[timing] delay = "modelled"`: n_U in January's delay model (harness-state, row 11a), with tests | small–medium | Thu 31 (only if the UKF passes) |
| C9 | Measurement noise in the plant (question 10): per-signal SD from Krishnamurthy et al. (2014) Fig. 3 as config entries, drawn from the second stream of `run_rng` in `estimator_input` (harness Sec. 2.4) so the feed is unchanged; tests: feed identical with noise on and off, sample SD against the configured SD at a stated sample size, noise off reproduces the pilot bitwise | small | Thu 31 (else question 10 falls back to (a)) |
| C2 | R3 policy and rung kind (Sec. 3.7), `map.csv` by run ID and target, `map_P_I_level_span`; after the harness amendment | small–medium | Wed 6 |
| C3 | R2 wired into the configs; the breakthrough values as config entries | small | Wed 6 |
| C6 | GP rung: adapter from the policy's `candidate(model, controller, feed, boundaries, d)` to `gp_evaluator`; `fixed` at each decision from the estimator's state and the run's history through `gp_fixed`; config table of fit run IDs, model, α and `state_source`; new rung kind. **Depends on PSE's PR 2** (branch `gp/single-decisions-2`, which rebuilds `gp_evaluator` and adds `gp_fixed`, GP plan :222–224). Its test list is sent Mon 28–Tue 29. | medium–large | about Tue 5 Jan |
| C7b | January report: Sec. 3.4 statistics and Sec. 3.5 metrics; the scoring feed regenerated from each config (Sec. 3.6); B1 interpolation (question 13); failed-run listing (Sec. 5.1); K0-style identity of the repeat | medium–large | Wed 6 Jan |
| C7c | `objective_comparison_report.jl` with tests OC1–OC5 (official-runs plan Sec. 6.3) | medium | Wed 6 Jan |

C7a of the first draft is no longer needed: the scoring feed is computed in C7b, and B1's configs come from 7b's tool.

Mutation checks for each test; `spec-verifier` for C7b's Haghpanah equations; fast tier before each merge.

### 6.1 C1 and C5: test list and decisions (agreed with the user 2026-12-31)

The January path of `tools/closed_loop_configs.jl` is a design with `kind = "january"` (`tools/closed_loop_design_january.toml`), written into `experiments/configs/closed_loop/january/`. Test prefix JC (`test/closed_loop_january_configs.jl`, fast tier; decision A's tests in `test/closed_loop_delay.jl`). Already built and tested, not repeated: `january_t_solve`, `check_january_search`, the `[seeds]` acceptance (`accepted_feed_trajectory`), the byte-for-byte pattern.

| Test | Verifies | Expected | Mutation it must fail |
|---|---|---|---|
| JC1 | The new draws `mild5`, `severe5` | Recomputed in the test from `StableRNG(20261217)`: the launch's 40 draws skipped (8 mismatched plants × 5 fields), then 5 at h = 0.05, then 5 at h = 0.15, in the launch's field order; mild within [0.95, 1.05], severe within [0.85, 1.15]; the first nine plants' factors equal the launch run list's bit for bit; the launch design file unchanged (appended in memory) | a fresh stream; mild and severe swapped; an old plant changed |
| JC2 | Each member's plant | nominal: the operating departure only; `mild1`, `severe1`: the launch configs' factors; new plants: JC1's | another plant's factors; a nominal member with mismatch |
| JC3 | Shared seed slots | one seed per slot, the first candidate of its sequence the class range accepts (checked with `accepted_feed_trajectory` on each candidate); every member of a slot has it; the four distinct; none in the launch run list, the earlier closed-loop sets' configs or item 6's configs; sequences 1000 apart | the per-run "seed is another run's" refusal kept; a plant with its own seed; a launch seed reused |
| JC4 | Window and run length, hand case | $`c_{max}`$ 230 s, $`c_{min}`$ 130 s, $`c_{nom}`$ 180 s, W = 3: $`T_0`$ = 1150 s, $`T_1`$ = 1690 s, cycle limit 13 (exact multiple), with L = 2: 15; feed duration 15 × 230 = 3450 s | $`T_0`$ from nominal cycles; off by one at the exact multiple; a feed shorter than the longest run |
| JC5 | Windows across a scenario | one $`T_0`$ per scenario; W = 150 for the headline members; W = 250 and L = 100 for R1, R4, R5 on `nominal` and `severe1` and the repeat, no other member with a hold | a window per member; the hold on the wrong members |
| JC6 | The held-feed members' table | equal to the parametric draw of the same seed and duration piece by piece before $`T_1`$; hand case $`T_1`$ = 1234.5 s off the 10 s grid: the piece from 1230 s keeps its values to 1234.5 s, the hold from 1234.5 s at `load_relation(design, load_at(...))` computed in the test | the hold from the noisy feed; the piece not split; a shift of one piece |
| JC7 | The member set | R1 18; R4 36 (18 × 2 estimators); the repeat 1; R5 16; R6 16: 87 members; R3's 18 added by a design entry once the baseline PR merges | a missing estimator twin; R6 on all 18 |
| JC7 (b) | R3, the map baseline (added 2026-12-31 after the baseline PR #179 merged) | 18 members, one per scenario; `[rung] kind = "baseline"`; `[baseline]` = the design's (`map` `tools/uss_map_january.csv`, `levels` `tools/uss_map_january_levels.csv`, `target` "t2"); `[estimator]` `no_correction`, as R1's; each read by `closed_loop_settings` as the baseline rung; no other member has `[baseline]`: 105 members in all | the baseline given the drawn delay (JC12); `[baseline]` on another rung; the target t1; R3 with another estimator; costed as other than fixed nominal (JC13) |
| JC8 | Identical R4 settings | `[controller]` (but `css`), `[controller.search]`, `[timing]`, `[decision_bounds]`, `[delay_model]` identical across every R4 member of both estimators | one member's search or deadline different |
| JC9 | R5 | each R5 config equals its R4 partner (plant, seed, estimator) but for `[controller] omega`, exactly 0.0 from the design, never from the ω copy | ω read from the copy; another table differing |
| JC10 | The repeat | byte-identical to R4 on `nominal` s1 with `NoCorrection` | any difference |
| JC11 | ω | R4's and R6's ω equal the tracked copy's bit for bit, and the copy equals the source `omega.toml`; `form = "none"` refused before anything is written | ω typed; "none" accepted |
| JC12 | Delay per rung | R4, R5: drawn, the January timing copy's coefficients and pool; R6: drawn (decision A); R1 and R3: fixed, no `[delay_model]` | a drawn delay on R1 or R3 |
| JC13 | Manifests | one per block, every member exactly once; walltime by decision B from the tracked cost copy, whole hours, at most 72 h; memory 8 GiB | a member twice; above 72 h; a typed walltime |
| JC14 | Byte-for-byte | the committed January tree regenerates exactly from the design and the tracked copies; nothing else written | a hand-edited config |
| JC15 | Refusals | a plant name used twice; a slot with no accepted candidate; a window ending beyond the feed; an unknown design entry: each refused naming it, nothing written | each check removed |

**Decisions (user, 2026-12-31, as recommended).**
- **A.** R6's single decision takes the drawn delay: the closed-loop reader accepts `[timing] delay = "drawn"` for `[rung] kind = "single"` (fine = coarse = t_solve is required of re-planning only); still refused for `nominal` (and for the baseline rung, harness amendment 3). Tests CL68 (reader) and CL69 (smoke run) in `test/closed_loop_delay.jl`.
- **B.** Walltime per block = ⌈1.5 × cycle limit × cost per cycle × s / 3600⌉ h, capped at 72 h, with the cost per cycle on one cluster core from `runs.csv` `cost_per_cycle_s` of the matching December member: re-planning `FullState` r3 and re-planning `NoCorrection` r11 of `closed_loop_report_20261223T081247.628Z_904dfd4`, the single decision r4 of the same report, fixed nominal r5 of `closed_loop_report_20261220T093856.525Z_d021d29`; s = 9/8 for re-planning members (January decides about every 8 s against phase B's 9 s), 1 otherwise. Read from a tracked copy (C), never typed.
- **C.** Tracked copies, as the timing copy: `tools/closed_loop_omega_january.toml` (ω from `omega_report_20261221T164918.024Z_0cea9f0/omega.toml`) and `tools/closed_loop_cost_january.toml` (the four costs), each with the source run ID and the source file's SHA-256, written by `tools/closed_loop_january_inputs.jl` from a clean run on origin/main. This replaces "read by run ID" in Sec. 2, because the byte-for-byte test runs where `results/` is absent.

**Recorded, not asked** (keep-current or already answered).
- `mild5` and `severe5` are appended in memory to the launch design's `[[plants]]`; the launch design file is unchanged.
- Question 19: (a), R4 against R6, as the approved member set (JC7) has it.
- Seed slots s1–s4 start at 140001, 141001, 142001, 143001 (the last used is phase B's 139001), 200 attempts each; `clear_of` holds the launch run list, the earlier closed-loop sets' config directories and item 6's configs (seeds read from every config there).
- Measurement noise is off throughout January (question 10's fallback: C9 was not merged by Thu 31).
- R1 carries an `[estimator]` table (`no_correction`) that the fixed policy ignores.
- R3, the map baseline, is costed as fixed nominal operation (decision B: r5 of `closed_loop_report_20261220T093856.525Z_d021d29`), and carries R1's `[estimator]` table, read but not built (harness plan amendment 3, details 9 (d) and 10).

**Settled during the build.** The parametric draw is not prefix-stable in its duration (`feed_trajectory` draws the load levels to the duration before the noise), so every member of a scenario carries the same `[feed] duration`: the longest any January member needs (its cycle limit × $`c_{max}`$). The members' feeds are then identical on every common window, as question 3 (a) requires.
- **The held-feed tables are committed as written** (user, 2026-12-31). The 41 members with the end hold carry their feed as a `kind = "table"` `[feed]` of about 5,800 holds (about 290 KB per config, 12 MB for the tree), as question 6 (a) has it; the tree packs to about 1.8 MB in git, since the 41 tables are only 4 distinct ones, one per seed slot. Rebuilding the table at run time in `experiments/closed_loop.jl` was considered and not taken.

**C6: known differences between GP training and closed-loop use,** each stated as a limitation in ESCAPE or logged as a deviation entry with C6:
- The GP was trained on state summaries of the true N = 100 state (`full_state`) or of no-correction states (D024). In closed loop it gets the estimator's N = 30 state.
- The physics call in W19 and in PSE's single decisions passes no segment boundaries; `ClosedLoopPolicy` passes `[tau + t_solve]` (`src/plant/controller.jl`:524–526). Question 16 (a): the GP rung passes none; the difference from R4's call is quoted from the boundary-effect kept run.
- Training admissibility used t_solve = 2 s; January uses 5 or 10 s, so the decision points the GP sees in closed loop are a subset of those it was trained on.

**Documents to amend in the same change as the related code.**
- Official-runs plan Sec. 6.3: L (question 7), K4 (question 9), the K3 route (question 28), timing ("28–30 Dec or January" becomes January); Sec. 6.4: B1's cells (question 13).
- The harness plan's rung table (R2, R3, R5, R7–R10) and row 12's one-day pilot (question 23).

### 6.1 C4: the run-time stop and the end hold (test list agreed with the user 2026-12-31)

**Entries** (recorded 2026-12-31, as Sec. 3.3 proposes): `[run] score_start_s` and `score_end_s` ($`T_0`$, $`T_1`$, s; both or neither) and `end_hold_cycles` (L, an integer ≥ 0; absent: 0; only with `score_end_s`). They are removed from `[run]` before the training reader sees it, as `plant_config` removes `[timing] delay`, so the frozen path's entry list is unchanged. With none of them a run is as before: every cycle up to `[run] cycles`. With them, `[run] cycles` is an upper bound.

**Stop rule.** With L = 0 a run stops at the first cycle that ends at or after `score_end_s`. With L > 0 the hold is the L cycles from the first cycle that starts at or after `score_end_s`, and the run stops after the last of them. The last state file is written at the stopping cycle. The stop is in the run loop, so every rung obeys it.

**Decision (user, 2026-12-31): a run that reaches `[run] cycles` before its stop** fails with an error naming the stop time (s), the upper bound and the last cycle's end (s). It keeps its finished cycles and is not marked finished, so it is listed as a truncated run (Sec. 5.1). The config tool sets the upper bound from the shortest possible cycle, so reaching it is a config error.

**Recorded without asking (2026-12-31).** No new `cycles.csv` columns: whether a cycle is scored or in the hold follows from its `t_run_start_s`, `t_run_end_s` and the config, and the report computes it. `score_start_s` must be at least `warmup_cycles` × the longest possible cycle (t_press + t_ads_max + t_bd + t_evac), so the warm-up always ends before the window. The feed's length against `cycles` × the longest cycle is already checked by the training reader. The table feed's equality with the parametric draw on $`[0, T_1)`$ is a C1 test (its config tool writes the table); the driver already reads table feeds.

| Test | Verifies | Expected | Source | Mutation it must fail |
|---|---|---|---|---|
| RS1 | the stop without a hold (`stop_cycle`, pure) | cycle ends 130, 260, 390, 520 s: `score_end_s` 390 s stops after cycle 3 (an end on it counts); 391 s after cycle 4; 0.5 s after cycle 1; no cycle yet at or after it: none | by hand; stop rule | "strictly after"; the first cycle that *starts* after `score_end_s` |
| RS2 | the stop after the hold (pure) | cycles of 130 s starting at 0, 130, …, 780 s, `score_end_s` 360 s, L = 2: the hold is the cycles starting at 390 and 520 s, stop after the one ending at 650 s; `score_end_s` exactly 390 s: the same; L = 0 as RS1; the hold not yet complete: none | by hand; stop rule | hold counted from the cycle that contains `score_end_s`; L − 1 or L + 1 cycles |
| RS3 | the stop in a run, fixed nominal rung | the smoke config, nominal rung, `cycles` 6, `score_start_s` the longest cycle, `score_end_s` 2.5 nominal cycles: `cycles.csv` 3 rows, the run finished, the last state file holds cycle 3, the third row ends at or after `score_end_s` and the second before it | the smoke config's step times; stop rule | runs to the upper bound; the last state file written only at the upper bound |
| RS4 | every rung obeys it | the re-planning smoke run (no correction), `cycles` 3, `score_end_s` inside cycle 2 (after the longest first cycle, before twice the shortest): `cycles.csv` 2 rows, the run finished | the smoke config's bounds; stop rule | the stop applied only to the nominal rung |
| RS5 | reaching the upper bound first | nominal rung, `cycles` 2, `score_end_s` after cycle 2's end: an error naming `score_end_s`, the upper bound and cycle 2's end; `cycles.csv` 2 rows; not finished (no `end_time`) | the decision above | finishing normally at the upper bound |
| RS6 | the reader | none of the entries: settings as before, `stop` nothing; `score_end_s` without L: L = 0; refused, naming the entry, its value and unit, before any run directory: `score_start_s` ≥ `score_end_s`; L negative or not an integer; L without `score_end_s`; one of `score_start_s`, `score_end_s` without the other; `score_start_s` before the warm-up's end (`warmup_cycles` × the longest cycle); `score_end_s` beyond the feed's end (table `t_end` or parametric `duration`); a non-finite value | the entries above | each refusal removed |
| RS7 | the frozen path untouched | a config with the entries gives the same training settings as without them; the training reader's `[run]` entry list unchanged | `plant_config` | the entries passed to the training reader; its entry list widened |

## 7. Conflicts found in other documents

Reported here and not changed by this plan:
- **Mismatch levels.** The setup-todo's Plant entry describes the mild level as ±10 % on four parameters, including the heat of adsorption, and calls the severe level open. The launch design (2026-12-15) has ±5 % and ±15 % on isotherm fields only, because the heat of adsorption is out of scope (D002). This plan follows the launch design.
- **Ramp-rate source.** The setup-todo lists it as "still to be found"; the launch design cites Roeder 2014 and ieaghg2012. The dwell and the noise remain unsourced.
- **Nominal point.** Official-runs plan :181 and :407 say the closed loop's nominal point is the harness's NOMAD steady-state optimum. The retune point is used (decision pack). The item 1 PR corrects this.
- **Gate wording.** The GP plan's gate wording differs between :12 and :370. Official Runs is putting this to the user.
- **Measurement noise.** The setup-todo's Disturbances entry lists measurement noise; question 10 (c) includes it at Fig. 3 accuracies if C9 lands by Thu 31; otherwise January states it as a limitation.

## 8. Open questions

Ordered by the date each is needed. Each is one decision.

1. **Mismatched draws** (needed Wed 30).
   - (a) Launch draws only (`mild1`, `mild2`, `severe1`, `severe2`), with "draws seen in GP training; feed trajectories unseen" as a stated limitation.
   - (b) New draws only (`mild5`, `severe5`, …), plus `severe1` for item 3.
   - (c) Both: `mild1` and `severe1` (seen) and `mild5` and `severe5` (new), one of each per level.

   *Recommendation:* (c). The hybrid rungs are then scored on one unseen draw per level, and seen against unseen is shown rather than assumed. Item 3 keeps `severe1`.

   *Answer (2026-12-27):* (c), as recommended.

2. **Scored length for ESCAPE's members** (needed Wed 30).
   - (a) W = 250 nominal cycles for every member.
   - (b) W = 150 for ESCAPE's members; item 3's members keep W = 250 plus the hold, and pair with the others over the first 150.

   *Recommendation:* (b). Within a run, cycles are correlated, so the between-run count matters more than run length. (b) cuts the MPC members by about 40 % (Sec. 4), keeps every block but item 3's under the half-QOS margin at 10 s, and pays for question 4's extra seeds.

   *Answer (2026-12-27):* (b), as recommended.

3. **Seeds shared across plants** (needed Wed 30).
   - (a) Shared: seed index s_j gives the same feed on every plant.
   - (b) Separate seeds per plant.

   *Recommendation:* (a). Differences between mismatch levels are then not mixed with feed differences. The cost is fewer distinct feeds (four); the table states it.

   *Answer (2026-12-27):* (a), as recommended.

4. **Seeds against breadth** (needed Wed 30).
   - (a) The first draft's 14 scenarios on every rung, R9 on 8 per α, R10 on 8.
   - (b) 18 scenarios (Sec. 3.1) for R1–R4, R7 and R8; R9 on `severe1` s1–s4 per α; R10 on 4.

   *Recommendation:* (b). It gives the headline comparisons n = 4, 6 and 8 per level for about the same core-hours, and puts the α sweep where violations occur. Nominal and mild get no sweep; the figure says so.

   *Answer (2026-12-27):* (b), as recommended.

5. **Scoring window** (needed Wed 30).
   - (a) A common run-time window per scenario, with a stop in run time (Sec. 3.3).
   - (b) Count cycles, and state that rungs see different stretches of the feed.

   *Recommendation:* (a). Under (b) a paired difference mixes the controller's effect with feed coverage.

   *Answer (2026-12-27):* (a), as recommended.

6. **How the end hold is built** (needed Wed 30).
   - (a) Item 3's feeds as tables written by C1 from the same generator and seed, the hold at $`T_1`$ at the noiseless relation level, noise off.
   - (b) A new entry in the parametric generator (changes the frozen path; W22 needed).

   *Recommendation:* (a). It leaves the generator untouched, and a test proves the prefix identical.

   *Answer (2026-12-27):* (a), as recommended.

7. **End-hold length L** (needed Wed 30, from W21c's figures, before any output).
   - (a) 100 cycles.
   - (b) 50 cycles.
   - (c) 150 cycles.

   *Recommendation:* (a) if t_solve is 10 s; (b) at 5 s with the UKF, where L = 100 puts item 3's members near the 72 h limit (Sec. 4). K1 needs L cycles of settled decisions after the last ramp.

   *Answer (2026-12-27):* (a) if W21c fixes t_solve at 10 s, (b) if at 5 s with the UKF, as recommended. Fixed from W21c's member wall times on Wed 30, before any output is seen.

   *Revised 2026-12-30 (for the user):* neither case arose: January runs the 12 s real-time design without the UKF, at about one decision per 8 s (Sec. 4). Item 3's members are then about 26 h at L = 100, well inside half the 72 h limit. *Recommendation:* (a), 100 cycles. *Answer (2026-12-30):* (a), 100 cycles.

8. **Interval method** (needed Wed 30, before any run).
   - (a) Paired t on $`\Delta_s`$ with n stated, and a run-level bootstrap for one rung's own fractions (Sec. 3.4).
   - (b) Run-level bootstrap for everything.
   - (c) No interval; show the spread.

   *Recommendation:* (a). At n = 4–8 a bootstrap understates the width of a mean difference, and (c) leaves ESCAPE's comparisons unqualified.

   *Answer (2026-12-27):* (a), as recommended.

9. **K4, sensitivity to ω** (needed Wed 30; an amendment to the official-runs plan Sec. 6.3).
   - (a) K4 is R5 against R4 (ω = 0 against the official ω); other ω values dropped, stated.
   - (b) R4 at two more ω values on the nominal plant, s1–s2 (4 members, about 180 core-h at 10 s with the UKF, scratch).

   *Recommendation:* (a). K4 is reported only, and ω is derived, not tuned.

   *Answer (2026-12-27):* (a), as recommended.

10. **Measurement noise** (needed Wed 30).
    - (a) None, as in the pilot. Stated in ESCAPE as a limitation against the setup-todo's Disturbances entry.
    - (b) Noise at the UKF's provisional R values.

    - (c) Noise at the measurement accuracies of Krishnamurthy et al. (2014) Fig. 3, cited normally (the user checked the figures on 2026-12-27; no spec needed), if C9 is merged by Thu 31; otherwise (a), stated.

    *Recommendation:* (c). The first draft recommended (a) because (b) would turn an unsourced filter setting into the plant's noise, and Krishnamurthy 2014 seemed to need a verified spec. With the citation accepted, a cited noise level exists; what remains is C9.

    *Answer (2026-12-27):* (c), as recommended after the Fig. 3 citation was accepted: noise at Krishnamurthy et al. (2014) Fig. 3 accuracies if C9 is merged by Thu 31; otherwise (a), stated.

11. **Members above half the QOS limit** (needed Wed 30, after W21c).
    - (a) Accept them, with walltime requests at most the QOS limit, stated.
    - (b) A smaller NOMAD budget for those members.
    - (c) Fewer cycles: L = 50, then the cut list.

    *Recommendation:* (a) at 10 s (only item 3's members exceed it); (c) at 5 s with the UKF. (b) would make item 3's controller differ from ESCAPE's.

    *Answer (2026-12-27):* (a) at 10 s, (c) at 5 s with the UKF, as recommended.

12. **UKF with the modelled delay** (needed Thu 31, if the UKF passes its gate). *Lapsed 2026-12-30: the UKF missed its gate.*
    - (a) C8 lifts the guard (n_U in the delay model), on the Thu 31 path.
    - (b) UKF configs at (a′), fixed t_solve, labelled; the `FullState` reference members at (a′) too, so the pair stays matched.

    *Recommendation:* (a) if C8's test list is approved by Tue 29; otherwise (b).

13. **B1 cells per draw** (needed Wed 30; agreed with Official Runs).
    - (a) 7b's full (y, f) grid on each mismatched draw, bilinear in (y, f) as the map (about 650–780 core-h per draw, scratch).
    - (b) 7b's cells at the six on-relation loads on each mismatched draw (about 62–75 core-h per draw, 250–300 for the four, scratch, on 7b's 650–780 core-h for 576 members). A cycle's scoring feed is projected onto the relation (piecewise-linear between the six loads, amended 2026-12-28 below), and its distance off the relation is reported. On the nominal plant, where 7b's full grid exists, (a) and (b) are both computed and their difference is reported as the projection's error.

    *Recommendation:* (b). (a) costs more than the whole ESCAPE ladder.

    *Answer (2026-12-27):* (b), as recommended. **Amended (2026-12-28, the user's choice, relayed by Official Runs):** the projection is piecewise-linear in load between the six on-relation load points, clamped at loads 0.5 and 1.0, not nearest load; the perpendicular σ-scaled distance of each cycle's scoring feed from the relation is reported per cycle. B1 is built by Official Runs as 7b's PR A2: 216 members (4 mismatched draws × 6 loads × 9 P_I levels), about 250–300 core-h, after C1 has landed `mild5` and `severe5` (Thu 31), ready before C7b's scoring on Wed 6. 7b supplies both R*(d) (the tie-rule point's Re) and Re_best (the best recorded Re among M1-passing points with Pu ≥ 0.90) per cell; which one $`Re_{B1}`$ means is part of question 15.

14. **Scoring-feed window** (needed Sat 2 Jan, for C7b's test list).
    - (a) The mean over the steps in which feed enters the column.
    - (b) The existing duration-weighted `cycles.csv` means.

    *Recommendation:* (a). (b) dilutes the feed with steps in which no feed enters.

15. **Recovery measure in the loss** (needed Sat 2 Jan, for C7b's test list).
    - (a) $`Re_{B1} - Re_{\omega,k}`$: B1 is a steady state with β = 0, and $`Re_\omega`$ removes the bed change from the cycle's Re.
    - (b) $`Re_{B1} - Re_k`$, with time-averaged capture as the β-free check.

    *Recommendation:* (a). Per-cycle Re includes the bed change, which B1 does not have.

    Second part (added 2026-12-28, asked by Official Runs for 7b's A2 tests): which per-cell value $`Re_{B1}`$ is.
    - (c) Re_best: the best recorded Re among M1-passing points with Pu ≥ 0.90 (as `re_shortfall` and R3 define it).
    - (d) R*(d): the Re of the point chosen by 7a's tie rule, which can sit below Re_best by up to the Re resolution.

    *Recommendation:* (c). The loss is measured against the best achievable steady state; R* carries a tie-rule offset of up to one Re resolution that would bias every loss downwards. 7b supplies both columns, so (d) is reported beside it as a check.

    *Answer to the second part (2026-12-28, the user's, relayed by Official Runs):* (c), Re_best, with R*(d) reported beside it.

16. **GP rung's physics call** (needed Tue 29, with C6's test list).
    - (a) As in W19 and the single decisions: no segment boundaries.
    - (b) As R4: `[tau + t_solve]`.

    *Recommendation:* (a). The GP mean is then built on the physics term it was trained with; the difference from R4's call is stated.

    *Answer (2026-12-28):* (a). The boundary at τ + t_solve only restarts the integration; the decision is the same on both sides (`predict_step`). A scratch check on pilot launch states found the two calls differ at solver round-off level; the figure quoted in ESCAPE comes from a kept run (`experiments/boundary_effect.jl`, C6's row of Sec. 6 notes it), not from the scratch log.

17. **R3: feed passed to the map** (needed Mon 4; part of the harness amendment).
    - (a) The measured feed at the start of adsorption, held for the cycle, taking effect at τ + t_solve.
    - (b) The previous cycle's mean measured feed over its adsorption step.

    *Recommendation:* (a), the same held-feed convention as the MPC rungs. With no measurement noise (question 10 (a)), the measured and true feeds are equal, so an oracle option adds nothing.

    *Answer (2026-12-30):* (a), as recommended; the harness plan's amendment 3 (the baseline rung) approved with it.

18. **R2: signal, threshold and latency** (needed Mon 4).
    - (a) Outlet CO2 mole fraction at the product end; latency = t_solve; threshold set once by a labelled calibration on the nominal plant at the design feed so that R2 meets $`Pu_{min}`$ there. The calibration (a few one-hour runs, under 10 core-h, scratch) runs Mon 4–Tue 5.
    - (b) A threshold from a cited source, after a short-form spec.
    - (c) Drop R2.

    *Recommendation:* (a). Only the event rule is decided (harness question 10); the calibration is the project's own choice and stated as such.

19. **Decision-timing comparison** (needed Thu 31). The setup-todo asks for one decision at mid-adsorption against one at the start; the harness has re-planning and τ = 0.
    - (a) R4 (re-planning) against R6 (τ = 0) on nominal and `severe1`, and the setup-todo's wording changed to match.
    - (b) A new rung with one decision at mid-adsorption.
    - (c) R10 only.

    *Recommendation:* (a). No new code, and R6 is cheap.

20. **If C6 is not merged by about Tue 5 Jan** (needed Tue 5).
    - (a) R7 and R8 on nominal and `severe1` only, from the day C6 merges.
    - (b) No GP rungs in January; ESCAPE's ladder ends at physics-only MPC, stated.

    *Recommendation:* (a) if C6 merges by Wed 6, otherwise (b). Under (a) with a Wed 6 merge, the GP members (about 22–35 h, scratch) end Thu 7–Fri 8, with no rerun margin and C7b's report after that.

21. **Estimators for R4–R10 if the UKF passes** (needed Sat 2 Jan). *Lapsed 2026-12-30: the UKF missed its gate.*
    - (a) The UKF only.
    - (b) The UKF, plus `FullState` on R4 as an idealised reference (18 cheaper members).

    *Recommendation:* (b). It shows what the estimate costs in recovery and violations.

22. **Estimators if the UKF misses its gate** (needed Sat 2 Jan; now the deciding question, since the UKF missed its gate on 2026-12-29).

    *Answer (user, 2026-12-30): (a), extended.* Every controller that uses a state estimate runs twice, once with `FullState` (the plant's true state; the ceiling, not achievable) and once with `NoCorrection` (the controller's own model run open loop; achievable): R4–R10, including R5 and R6, so that each comparison has a partner with the same estimator. R1–R3 use no state estimate, run once, and serve both comparisons. Claims that one controller beats another are made on the `NoCorrection` members only; the `FullState` members are reported as each controller's ceiling, and the gap between the two as the value of state knowledge. The GP rungs' `NoCorrection` members need the `no_correction`-trained fit (question 24 (b)); if it is not kept by Sun 3 Jan, only those members are cut, stated, and the `FullState` GP members run with the `full_state`-trained fit. The `no_correction` fit is fitted from scratch, not warm-started from the `full_state` hyperparameters (user, 2026-12-30); a kept fit by Sun 3 is at risk (GP session, 2026-12-30). Sizing (Sec. 4, scratch): the model-based members double, about 2,400 core-h in all. The sensor set (question 5 of the filter plan) is not used in January: without a filter no measurement corrects the state; the measured feed and R2's outlet signal still are.
    - (a) Both bracket estimators on every MPC rung, which doubles R4–R10 (not costed).
    - (b) `NoCorrection` on every MPC rung, plus `FullState` on R4 only.
    - (c) `FullState` on every MPC rung.

    *Recommendation:* (b). `NoCorrection` is the realisable side; `FullState` on R4 shows the bracket's other edge.

23. **Closed-loop pilot with the chosen estimator** (harness row 12; needed Thu 31). No closed loop with the UKF has run beyond smoke length. *Lapsed 2026-12-30: the UKF missed its gate; the bracket estimators ran in phase B.*
    - (a) The first 24 h of the R4 UKF members are the pilot: checked for completion rate, peak RSS and the filter gate's estimator-error criterion only. If a check fails, R4–R10 switch to the bracket set generated Thu 31. The rule is fixed now.
    - (b) A separate one-day pilot before Mon 4.
    - (c) Dropped, stated.

    *Recommendation:* (a). (b) does not fit between the gate (Wed 30 to Sat 2) and Mon 4.

24. **GP training source for R7–R10** (needed about Sun 3 Jan).
    - (a) The `full_state`-trained fit.
    - (b) The `no_correction`-trained fit.

    Under the UKF neither matches, and that is stated (D024). Under the bracket, match the estimator.

    *Recommendation:* (a) under the UKF, since a working filter's estimate is closer to the true state. Under the bracket, (b) with `NoCorrection` (question 22 (b)), M3 first, as the GP plan orders the no-correction fits.

25. **Sachio et al. 2024 in the trade-off figure** (needed Tue 29, for a spec in time).
    - (a) The user adds the PDF to `docs/papers/`; a short-form spec of the quoted result is drafted for verification by Wed 6.
    - (b) Cited as related work only, no number quoted.

    *Recommendation:* (a) if the PDF is added by Tue 29, otherwise (b). There is no spec in `docs/specs/` and no PDF yet, so no number from it can be quoted.

    *Answer (2026-12-28):* cited normally, no spec: only published results are quoted, no equation is implemented (as Krishnamurthy et al. 2014 Fig. 3). The user adds the PDF to `docs/papers/`. Before any value is plotted, a note in this plan records their metric definitions (purity, recovery, productivity, energy basis) and their sorbent, cycle and feed conditions with page references, for the user to check; differences are stated beside the point, or the point is dropped if they are too large. Plotted values live in one data file, each with its page, table or figure, never typed into plotting code. Basis: Sec. 3.10 (draft, for the user to check).

26. **Productivity basis** (needed Sat 2 Jan, for C7b's test list).
    - (a) [haghpanah2013, Eq. 71] per cycle, per bed volume (spec item M5 (a)), averaged over scored cycles.
    - (b) Time-averaged over the window: total evacuation CO2 over window time and bed volume.

    *Recommendation:* (b). It equals (a) weighted by cycle time, the unbiased form when cycle time varies. The figure states the basis.

27. **Energy aggregation** (needed Sat 2 Jan, with question 26).
    - (a) Ratio of totals: window energy over window CO2 captured, divided by R1's on the same scenario.
    - (b) Mean of per-cycle $`E_T`$, divided by R1's.

    *Recommendation:* (a), for the same reason as question 26 (b).

28. **Item 3's K3 "changed" outcome after the configs exist** (needed about Wed 6). The official-runs plan asks for a yes or no "by 30 Dec, before the 31 Dec configs", which can no longer happen.
    - (a) Report it as a finding; $`c_1`$ stays the objective for January and both papers.
    - (b) Rerun the headline rungs at the changed objective after the papers.
    - (c) Re-score the January runs only.

    *Recommendation:* (a), with (b) for the thesis. A run set cannot be re-scored into a different controller.

29. **B1 where a load point has no usable value** (needed Sat 2 Jan, for C7b's test list and 7b's A2 tests; added 2026-12-28 at Official Runs' request). 7b marks a load point `unreachable` (no feasible point: Re_best empty) or `no_point`, and marks a point limited by the controller's decision box `box_ceiling`.
    - (a) A cycle whose projected load has a neighbouring point without a value is left out of the recovery loss and counted per rung and scenario; the count is reported beside the mean. `box_ceiling` values are used as they are, since B1 is the best result inside the controller's own box, and the share of cycles scored against one is reported.
    - (b) Use the nearest load point that has a value.
    - (c) Treat an unreachable point as $`Re_{B1}`$ = 0 (no feasible steady state).

    *Recommendation:* (a). (b) scores against a different feed, and (c) invents a value; leaving the cycle out and counting it keeps every reported loss a true one. If whole scenarios lose many cycles, that is itself a result about the mismatched plant.

    *Answer (2026-12-28):* (a).
