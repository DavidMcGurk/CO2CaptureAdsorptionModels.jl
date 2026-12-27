# Remaining official runs for the January 2027 papers

Status: approved by the user on 2026-12-16, with all eight questions of Sec. 7 decided. `docs/derivations/omega.md` (Sec. 3.6) is verified separately. Later changes are recorded in place as dated amendments.

## 1. Purpose and scope

The setup-todo ("Provisional choices and their official justification", rule of 2026-12-05) makes every design choice provisional until an official run on the frozen model, with criteria written before it, or a cited source justifies it. If an official result contradicts a provisional choice, the official result wins and the design changes (setup-todo). The retune (`nominal_retune_20261215T124404.925Z_12936ce`, D021, F22) and the plant grid convergence (`docs/plans/mpc-plant-grid-convergence.md`) are covered elsewhere. This plan covers the other seven runs of "Official runs: schedule update (user, 2026-12-15)".

**Decided by the user, 2026-12-15:**
1. Scope (a). 19–23 Dec: on the cluster, only item 6 (derivation of ω) and item 7a (the $`u_{ss}(d)`$ map from the N = 30 controller model); item 5 (controller model against the plant at the nominal point) on the Mac in the same window. Item 3 (closed-loop objective comparison) moves to 28–30 Dec after the MPC session's harness pilot phase B, or to January. Items 1, 2 and 4 run on the Mac 27–30 Dec or on the cluster in early January; this plan keeps them as later items with method and criteria, and no 18 Dec code.
2. Item 1 reports the model–paper gap only at rows already seen: 0.02 bar and the 0.07 bar row X1 used. The rows not yet seen (0.01, 0.05, 0.1 bar and the others of `docs/plans/haghpanah2013-reproduction.md`'s partition) stay for after X3.
3. Parent question 22 (energy conserved by the state mapping) goes to the user now through the MPC session; derivation part 2 of `docs/derivations/plant-interface.md` is the MPC session's. ω's derivation therefore goes in its own file (Sec. 3.6).
4. The code merged by Fri 18 Dec is only what items 5, 6 and 7a need, plus the steady state at a changed feed (Sec. 2.2).

| # | Run | Justifies | Paper | When |
|---|---|---|---|---|
| 5 | Controller model against the plant at the nominal point | N = 30 controller; parent question 23 | ESCAPE, PSE | Mac: (A) from Thu 17 (PR 0, Sec. 5), (B)–(C) 19–21 Dec |
| 6 | Derivation of $`\omega`$, constant versus $`\omega(\hat d)`$, a model check | the value of $`\omega`$ | ESCAPE methods | cluster, 19–23 Dec |
| 7a | $`u_{ss}(d)`$ map from the controller model | the baseline rung | ESCAPE | cluster, 19–23 Dec |
| 7b | Evaluation reference on the plant | the Monte Carlo yardstick; "no recovery constraint" | ESCAPE | later |
| 1 | Table 6 reproduction at the seen rows | the nominal row | thesis, ESCAPE, PSE case study | later |
| 2 | Input authority at the nominal point | MVs $`t_{ads}`$, $`P_I`$; fixed $`P_L`$, $`P_H`$; D011's impact | ESCAPE | later |
| 3 | Closed-loop objective comparison | maximising $`Re_\omega`$ | ESCAPE methods | 28–30 Dec or January |
| 4 | Energy range at fixed purity | no energy term in the objective | ESCAPE | later, with 7b |

No scratch benchmark (`docs/investigations/mpc-bench*/`) is cited. No number in this plan is copied from program output; values are cited by run ID and file, and config values are read from their files by the config tools.

## 2. Shared machinery (items 5, 6, 7a)

### 2.1 Point, plant, controller model, feed

- **Point.** Every new config tool reads the nominal point from the tracked snapshot `tools/mpc_nominal_point.toml` (written from `nominal.toml` of `nominal_retune_20261215T124404.925Z_12936ce` with its SHA-256), the route the launch uses (`tools/mpc_training_design_launch.toml` `[case] nominal`). `results/` is not on the cluster clone, so no cluster member reads it. Item 5 (A) reuses `tools/plant_convergence_configs.jl`, which reads the same run directly; a test (IP4) checks that both routes give the same `t_ads_factor`.
- **Plant.** The frozen plant of the launch design `[numerics]` and `[css]` (N = 100, `max_dt` ⅛ s, `first_dt` 0.05 `max_dt`, T* = 1e-6, Newton route D010; tag `plant-freeze-2026-12-11`). The plant grid convergence does not re-choose the plant (its plan, Sec. 1). Its report is `x1_report_20261215T204625.470Z_363ff20` (PR #72, merged as 363ff20). The trial shows recovery's bar at (100, ⅛ s) above the V7 atol, which is the flag of that plan's Sec. 5 and goes to the user under X1 question 11 (b), not to this plan. Where this plan sets a difference beside "the plant's bar", it reads the kept report's `targets.csv` by run ID (`x1_report_20261215T204625.470Z_363ff20`), and says if the flag stands. *(Updated 2026-12-23: PR #72 merged as 363ff20.)*
- **Controller model.** N = 30 with parent question 23 (a) numerics: `max_dt` = 1 s, chosen 2026-12-27 (user), kept report `controller_step_report_20261227T094940.606Z_3079e01`; `first_dt` = 0.05 `max_dt`, T*. *(Amended 2026-12-26: the steady-state gain check across controller `max_dt` fixes `first_dt` at 0.05 s at every step, Sec. 3.5 and D004.)* *(Amended 2026-12-27: the one-cycle gains, Sec. 3.5 item 5 (E), use `first_dt` = 0.05 s and, below 1 s, `min_dt` = 1/256 s, D004.)*
- **Feed axes.** Read from the launch design `[feed]` (`y_table`, `flow_table`, `sigma_y`, `sigma_f`, `margin_sigmas`), never typed. The flow follows Roeder and Kather's relation (D020), not ±10 %. Node sets are question 2.
- **Mismatch draws.** Named launch plants (`[[plants]]`, factors drawn from the design seed, levels in `[mismatch.levels]`), for example `mild1` and `severe1`, read from the design file.
- **Decision box.** `[decision_offsets]` of the launch design, relative to the nominal point.
- **Productivity** on basis M5 (a), with a basis column, until decision 8 of `docs/plans/haghpanah2013-reproduction.md` (productivity basis).

### 2.2 Steady state at a changed feed (exact route)

Read from Mocca 27b7e6d (`~/.julia/packages/Mocca/9V8b5`):
- `add_bed!` defaults to `dispersion_velocity = :adsorption`. `Process` then sets the bed's dispersion velocity from the adsorption step's compiled velocity (`process.jl`, `_set_dispersion_velocities!`) and its `AxialDispersion` parameter from it (`bed_dispersion`). Changing the Adsorb velocity would therefore change $`D_L`$.
- Compiled velocities are `rate / (ε A)` of the step's volumetric flow (`steps.jl`, `_flow_rate`, `_interstitial_velocity`), so a numeric `dispersion_velocity = v_feed` is not guaranteed to reproduce the design $`D_L`$ bit for bit.
- `Process(...; parameters = Dict(:Bed => Dict(:AxialDispersion => D)))` is public and overrides the computed value after it is set (`_process_parameters`).
- Steps carry no composition. The feed and extract devices take the role composition `fs.feed.composition` unless `add_device!` is given `boundary = (composition = …,)`, which is then not a default boundary and is not refreshed (`builder.jl`, `_role_boundary`; `process.jl`, `_refresh_default_boundaries!`). Pressurise and Adsorb take the feed device's network boundary.
- With `haghpanah2013_gas` (constant μ and $`D_m`$, Table 3), the feed composition enters neither viscosity, $`D_m`$ nor LDF (`gas_viscosity`, `mass_transfer`). The light product is Mocca's light-product composition whatever the feed.

**Route.** `cycle_process(p; …, feed = nothing)` gains one keyword, `feed::Union{Nothing, FeedInput}`. With `nothing` (every existing caller), the code path is unchanged. *Amended 2026-12-16:* the node build is a second method, `cycle_process(p, feed::FeedInput; …)` in `src/plant/node_feed.jl`, because `FeedInput` is defined after the builders; `cycle_process(p; …)` keeps its body, with the cycle and devices factored into `four_step_cycle` and `CYCLE_DEVICES`. $`D_L`$ is passed as one value for every cell, not per cell, so that Newton's coarse-grid copy, which re-applies `parameters` on half the cells, is still built (Mocca 27b7e6d, `_coarse_copy`; checked by FO2, FO3). The boundary reaches `add_device!` inside `haghpanah2013_flowsheet`, which takes devices as `(name, role, port)` tuples and is shared with `breakthrough_process`; it gains an optional per-device boundary, absent for every existing caller, so the breakthrough path is touched too and is named in FO1. With a node feed ($`y_{feed}`$, $`v_{feed}`$):
- the flowsheet's `Mocca.Feed` stays at the design composition, so the extract device's default boundary and its backflow keep the design composition (as D012);
- the feed device gets `boundary = (composition = [y_feed, 1 − y_feed],)`, so pressurisation and adsorption take the node composition (as D012);
- Adsorb `velocity` is the node $`v_{feed}`$;
- the `Process` gets `parameters = Dict(BED => Dict(:AxialDispersion => D))`, with $`D`$ the `AxialDispersion` of the design process built by the same function without `feed`. $`D_L`$ is then the design value (as D012).

The Newton route's records and metrics (`experiments/common/haghpanah2013.jl`: `cycle_performance` `P_ads`, `Q_ads`; `face_velocity_feed`; the Danckwerts feed composition) take the node velocity and composition where they read the adsorption feed. Reads of $`v_0`$ as the reference velocity ($`D_L`$, Pe, dimensionless time in `extractors.jl`) keep the design value. The interface's Newton start (`newton_route` on `cycle_process`) passes the same `feed`, so a run at a node starts from the steady state of the model it then runs: the interface built at design with a constant `FeedInput` at the node, which is the closed loop's model.

**Deviation.** A new entry (the next free D number at merge) in the same PR. Files: `src/haghpanah2013/builders.jl` `cycle_process` and `haghpanah2013_flowsheet` (optional per-device boundary); `experiments/common/haghpanah2013.jl` (the functions above); the Newton start of the new scripts. It states that at a changed feed, pressurisation and adsorption take the node composition and velocity, while $`D_L`$ and Pe stay at the design $`v_0`$ (Eq. (42)) and the extract backflow keeps the design composition, as D012 does for the interface. Reason: the steady state must be that of the model the interface, the controllers and the pulse runs use. Impact: at the lowest-flow node, the velocity term of Eq. (42) differs from the paper's by the flow factor's departure from 1. This is measured by a diagnostic pair, override against `apply_departures` on `operating.v_feed` (where $`D_L`$ follows the flow), at the lowest-flow node: at N = 30 (in C2a) and on the plant (Mac, with item 5). Their run IDs go into the entry, and into a revision of D012's impact column, whose "±10 % change of flow" no longer holds under D020.

**Tests** (written first, each shown failing once against a wrong expected value):

| Test | Expected | Source |
|---|---|---|
| FO1 | `tools/frozen_path_check.jl` between the PR's base and head: byte-identical (`feed = nothing` and no device boundary everywhere), with the comparison naming explicitly the breakthrough path (`breakthrough_process`) and the css path (`cycle_process`, Newton route) | W22, PI37 (b) |
| FO2 | `feed` at the design values: compiled stages, port conditions and `AxialDispersion` equal the design build bitwise; a difference is reported, not tolerated | construction |
| FO3 | at a node: `AxialDispersion` bitwise the design value; the feed device's inlet composition in the compiled `:press` and `:ads` stages is the node's; the Adsorb rate equals `interstitial_flow_rate(node v_feed)`; the extract outlet composition is the design one; the product outlet is the light product | D012, this route |
| FO4 | same model as the interface: for each step, the compiled stage at the node and `build_segment_stage` on the design build with `FeedInput` at the node, whole step, have equal compositions and valve laws, and flow rates equal to round-off | D012; `src/plant/stages.jl` |
| FO5 | metric path at a node: `Q_ads` = ε A $`v_{feed,node}`$; Pe and $`D_L`$ at the design $`v_0`$ | Eqs. (14), (42); D012 |
| FO6 | a node with $`y_{feed} \notin (0, 1)`$ or $`v_{feed} \le 0`$ is refused, naming the value and unit | input checks |

### 2.3 Layout

Newton steady states are on Mocca's step layout. Interface runs are segmented with `min_dt` (D004, D012); P6 measured the difference (`pairs.csv`, kind `layout`, `mpc_training_report_20261214T150840.292Z_8adbcaf`). Rule: every quantity inside one estimator comes from one layout. Steady-state maps and comparisons (items 5, 7a; later 7b, 4, 2 A) are Newton throughout, as the retune and the nominal point are. Every ω estimator is on the interface throughout (Sec. 3.6): Newton supplies only start states.

### 2.4 Iso-purity cell (7a; later 7b, 4)

For a feed node and a model, on a grid of $`P_I`$ in the box, the cell finds the smallest grid $`t_{ads}`$ in the box with $`Pu \ge Pu_{target}`$ by the retune's `grid_bisection` (NR1–NR4). It records Pu, Re, $`E_T`$ and productivity at every evaluation and at both box ends of $`t_{ads}`$. A $`P_I`$ with no feasible $`t_{ads}`$ is recorded as "infeasible in bounds", not thrown.

**Two targets in one chain.** When a config gives two purity targets (question 4: 0.90 and 0.90 plus item 5 (A)'s bias), one member bisects both: it bisects the first target, then starts the second bisection from the bracket that the recorded evaluations already give for it (the largest recorded $`t_{ads}`$ below the target and the smallest at or above it), so no evaluation is repeated. If item 5 (A)'s run ID is not available when the configs are generated, the second target is written as "pending" and the member bisects the first only (Sec. 5).

**Stated assumption.** At fixed $`P_I`$ and feed, Pu is nondecreasing and Re nonincreasing in $`t_{ads}`$ over the box. The first makes bisection valid; the second makes the smallest feasible $`t_{ads}`$ the Re-optimal one at that $`P_I`$. Both are checked on the recorded evaluations (criterion M6).

## 3. Items in the 19–23 Dec window

### 3.5 Item 5: controller model against the plant

*Amended 2026-12-19 (PR 2 design, decisions of the user and recorded readings):* the report computes and reports the gains of Pu, Re, E_T and productivity; the contradiction rule (i) stays on the Pu gains as written, and a resolved sign difference of an Re gain is reported to the user as a finding with a yes or no on extending rule (i) (user). *Decided 2026-12-21 (user):* rule (i) is not extended to Re; the resolved sign difference of ∂Re/∂t_ads between N = 30 and the plant is reported as a stated limitation of the controller model, to be revisited if the closed-loop results suggest it matters. The triples mix commits (centres c0acde2 and 33efce4, ± runs d7ae9fc): `tools/frozen_path_check.jl` is run between each centre commit and d7ae9fc and reported with PR 2; if it differs, the centres are rerun at the report commit on the Mac (user). *Result 2026-12-20:* `tools/frozen_path_check.jl c0acde2 d7ae9fc` and `33efce4 d7ae9fc`: every smoke run and every common parameter record identical; the only difference is the list of configs without [case], with files added and none removed. The centres are not rerun. Recorded readings: a gain's resolution is max(|c − f|, |c − b|) of its central and one-sided differences; `lower_end_feasible` counts as outcome (ii) like `infeasible_in_bounds`; the verdict of (ii) is at the controller step (1 s), the other steps reported; question 23 (b)'s "moves towards the plant" is a reduction of |t*_30 − t*_plant| by more than `dt_resolution`; a mismatch with the [bias] snapshot is recorded and flagged, not refused; the report owns the plant diagnostic pair (differences only, no criterion); runs are found from batch IDs and member labels.

*Amended 2026-12-26 (steady-state gain check across controller `max_dt`; plan and tests SG1–SG10 approved by the user on 2026-12-26; the test rows are in `docs/plans/mpc-official-runs-tests.md`):* item 5 found ∂Re/∂$`t_{ads}`$ resolved with opposite signs between N = 30 at `max_dt` 1 s and the plant (the stated limitation of 2026-12-21). This check answers one question for the user's choice of January's controller `max_dt`: at `max_dt` = 1, ½, ¼ and ⅛ s, with `first_dt` fixed at 0.05 s (user decision (2), 2026-12-26), what are the N = 30 steady-state gains of Pu, Re, $`E_T`$ and productivity in $`t_{ads}`$ and $`P_I`$, how does each compare in sign with the plant's, and what does one run cost in wall time at each step? It sets no pass or fail criterion: the user picks `max_dt` from the table. It is a direct comparison, not a discretisation-error estimate (D004, amended 2026-12-26). The steady state is computed as the controller's own starting steady state in closed loop (`newton_route` on Mocca's own schedule); the MPC predictions on layout P3 with `min_dt` are checked by the separate one-cycle comparison, in its own PR.
- *Configs.* `tools/controller_step_configs.jl` reads `tools/controller_step_design.toml` (the four steps, the controller design `tools/closed_loop_design_phase_b.toml`, whose `[controller.numerics]` gives N, `first_dt` and `min_dt`, the iso-purity design and the batch's concurrency) and writes `experiments/configs/controller_step/`: for each step k = 1/`max_dt`, the centre and ± the small excitation amplitudes in $`t_{ads}`$ and in $`P_I`$ (item 5 (C)'s expressions, through that tool's `design_point` and `css_config`, with `first_dt` replaced), 20 configs, and one launcher batch. At 1 s they equal item 5's configs entry for entry. Before writing anything it refuses a step that is not 1/k s, a repeated step, a step `check_whole_step_growth` refuses at the controller's `first_dt` and `min_dt`, and a controller whose `nonlinear_tolerance` or steady-state settings (the base launch config's `[css]`, copied into each closed-loop config's `[controller.css]`) differ from the retune config's.
- *Runs.* 20 runs, one batch on the Mac at concurrency 1 (user, 2026-12-26), run whether or not the GP learning-curve run is still going, with the other heavy processes recorded in the report PR. The 1 s level is rerun, not reused (user, 2026-12-26), so that its wall times come from the same batch and it gives a bitwise identity check against item 5's 1 s runs and kept gains. Estimated time: about 40–50 min at concurrency 1 (about 20 min at 3), estimated from the kept item 5 runs `css_cycle_20261216T153413.116Z_c0acde2`, the ± runs of `batch_batch_20261218T164548.426Z_d7ae9fc` and the (A) runs of item 5's equal-decisions batch `batch_batch_20261216T153348.761Z_c0acde2`; the ⅛ s level extrapolated.
- *Plant.* Item 5's, not rerun: the centre is the (100, ⅛ s) member `pg_newton_n100_dt8-r1` of `batch_batch_20261215T150412.430Z_33efce4`, the ± runs `gain_plant_*-r1` of `batch_batch_20261218T164548.426Z_d7ae9fc`. The comparison mixes commits and rests on `tools/frozen_path_check.jl` from 33efce4 and from d7ae9fc to the code PR's head, then to its merge commit. If either differs, the report is still run and labelled "mixed commits, frozen path not verified", and a plant rerun is offered to the user with its cost.
- *Report.* `experiments/controller_step_report.jl` loads `experiments/controller_model_report.jl` into its own module and reuses its rules unchanged (gains and resolutions, rule (i)'s `sign_comparison`, `finding_status`, M1, the bitwise config check); the kept report's code and output do not change. Outputs: `inputs.toml`, `runs.csv`, `gains.csv` (item 5's columns with `first_dt_s`), `comparison.csv`, `timing.csv`, `timing_steps.csv`, `identity.csv` and `summary.toml`. `comparison.csv` writes both rule (i)'s wording and its finding status for every row of Pu, Re, $`E_T`$ and productivity: a relabelling of rule (i)'s outcome, not a new rule. The cycle time it reports is one Mocca call per cycle on Mocca's own schedule, a lower bound on the closed-loop controller's cycle, which segments the cycle and builds a simulator per call; W21c (the MPC session's timing batch) measures the real cost. The 1 s identity is recorded and flagged, never refused.
- *Summary row* (included, labelled a reading aid and no criterion; user, 2026-12-26): a step qualifies when every Pu and Re gain, for both inputs, has status "same sign"; a step with any "resolved sign difference", "sign unresolved" or "not evaluated" Pu or Re row does not. The summary gives the coarsest qualifying step, or "none", and the list of qualifying steps, and says "not consistent across finer steps", naming them, when a finer step than the coarsest qualifying one does not qualify. Recorded reading (the approved test list's first constructed set, SG5): a finer step that does not qualify only because gains there are "not evaluated", every other Pu and Re gain being "same sign", is named in the note but not counted against consistency; a finer step with any "resolved sign difference" or "sign unresolved" Pu or Re gain counts, whatever else is not evaluated there. With no qualifying step there is no consistency to state: the note says "no step qualifies" and `consistent` is absent. $`E_T`$ and productivity are reported, not in the rule.
- *Order.* Code, configs and tests in one PR (the report's smoke config included); the kept report config `experiments/configs/controller_step_report.toml` in a second PR after the batch, naming the batch by its ID; the one-cycle comparison in its own PR (recorded without asking).
- *Batch and frozen path (2026-12-26).* The batch ran from the merge commit of the code PR (70eca53) as `batch_batch_20261226T222255.781Z_70eca53`, concurrency 1. `tools/frozen_path_check.jl 33efce4 5f422c0` and `d7ae9fc 5f422c0` (5f422c0 is the code PR's head, whose tree is identical to 70eca53): every smoke run and every parameter record present at both commits identical; the only differences are the list of configs without [case], configs present at the later commit only, and the root `project_hash` and `deps` lines of `Manifest.toml` (no package version changed). The plant reference is not rerun. The kept report config `experiments/configs/controller_step_report.toml` names the batches and item 5's kept report by ID, written by script.

*Amended 2026-12-27 (item 5 (E), one-cycle gains of the plant and the controller model; plan and tests OG3–OG18 approved by the user on 2026-12-26, re-checked against the code at d55d5ad on 2026-12-27; the test rows are in `docs/plans/mpc-official-runs-tests.md`):* January's controller `max_dt` is chosen, 1 s (user, 2026-12-27; kept report `controller_step_report_20261227T094940.606Z_3079e01`). The MPC acts within one cycle, so the gain it uses is a one-cycle gain from the plant state at a decision time τ, not item 5's steady-state gain. This run is the one-cycle check of that choice at the launch decision points, with the finer levels as context, and writes the GP session's inputs. One-cycle and steady-state gains are reported separately and never mixed (every row of its `gains.csv` is `one_cycle`).
- *Source.* The saved cycle-start state of launch run r1 (member `mpc_train_launch_training_r1-r1` of `array_check_mpc_training_launch_sized_20261217T104641.999Z_1ec2d8c`), the Newton steady state of the frozen plant at the nominal point, found by batch ID and label (`member_run`), clean and on origin/main, its Newton files read under `MPC_NEWTON_OUTPUTS` (`frozen = false`, `converged = true`), its departures equal to `tools/mpc_nominal_point.toml`'s.
- *Runs.* Five plant cycles (N = 100, the source's numerics, timing and recording) under `PrecommittedPolicy` at d0 and d0 ± h in $`t_{ads}`$ and $`P_I`$ (h the source's smallest excitation amplitudes, 2 s and 2000 Pa), design feed held. At every point common to the five cycles (τ = −20, 0, 20, 30, 31.5, 40 and 50 s by the decision-time rule), the N = 30 controller model's prediction for each decision at four levels: `max_dt` 1 s (January's `[controller.numerics]`), ½, ¼ and ⅛ s, all with `first_dt` 0.05 s, the finer three with `min_dt` 1/256 s (D004, amended 2026-12-27); the full-state mapping (W16, D024) and the MPC's boundary at τ + t_solve with the launch t_solve, 2 s (`plan` and `predicted_outcome`, `src/plant/controller.jl`). Gains of Pu, Re and beta by item 5's `gain_estimates` and rule (i)'s `sign_comparison`, unchanged. Script `experiments/onecycle_gains.jl`, kept config `experiments/configs/onecycle_gains/onecycle_gains_nominal.toml` (source IDs written by script).
- *Checks inside the run.* C1 (states, positions, head ledgers and feeds at the common points identical across the five cycles, bit for bit) and C2 (the plant model's self-prediction equals the plant cycle, bit for bit) stop the run; C3 (balance residuals within the driver's bound), C4 (the nominal interface cycle within the pilot's layout difference P6 of the Newton steady state, the report read from D004's Evidence column), C5 (mapping gaps of the bed CO2) and C6 (drift of the nominal cycle from its start state) are recorded and flagged, never refused.
- *Reading rule, stated before the run.* Contradictions are counted only at the launch decision points and the mid-adsorption recording point, τ = 20, 30, 31.5, 40 and 50 s; τ = −20 and 0 s are reported in a separate block, not counted. For each level, the count is the (τ, output, lever) triples of Pu and Re whose comparison with the plant is "contradiction". Where the plant's one-cycle gain is within its resolution, every level compares as "sign unresolved" for that output and lever, and that pair is stated as giving no reading, not as "no contradiction". The run's `reading.toml` states the counts per level, the pairs with no reading, and the coarsest `max_dt` with no resolved Pu or Re contradiction at a counted τ, over the pairs whose plant gain is resolved, labelled "reported; January's `max_dt` already chosen, 1 s", not as a recommendation (test OG19); beta is reported without a rule. The boundary at τ + 2 s is the launch t_solve's; W21c's 5 s target and phase B's 9 s put it elsewhere and are not covered.
- *Frozen path (W22).* The state was written at 1ec2d8c; before the kept run, `tools/frozen_path_check.jl 1ec2d8c <run commit>` on the Mac, recorded with the run. Pass if every smoke run and parameter record present at both commits is identical; accepted and reported: the list of configs without [case], configs present at one commit only, and `Manifest.toml` entries added with no existing package version changed, with the root `project_hash` and `deps` lines. On any other difference, a new source is made at the run commit (`experiments/mpc_training.jl` on the launch r1 config with constant feed, nominal policy and one cycle, launched with a batch ID), which needs one more small PR for its config.
- *Frozen path result (2026-12-27).* The code PR merged as 9dde462 (PR #145). `tools/frozen_path_check.jl 1ec2d8c 9dde462`, run from the clean checkout at 9dde462: every smoke run and every parameter record present at both commits identical; the only differences are the list of configs without [case], configs present at the later commit only, and in `Manifest.toml` the root `project_hash` and `deps` lines and the added FiniteDiff, LineSearches, NLSolversBase, NOMAD_jll, Optim and PositiveFactorizations entries (no package version changed). Pass under the reading above; the tool exits 1 whenever anything differs. No fallback source is needed.
- *Schedule.* Code, configs and tests in one PR (Mon 28, merged with a merge commit); then W22 (10–15 min) and the kept run on the Mac from the merge commit, single thread, about 10 min (estimate), Mon 28 evening or Tue 29 08:00–12:00, before W21c (Tue 29 20:00); delivery of the gains per level and the wall time per prediction to the MPC session, and the run ID with `gp_inputs.csv` to the GP session. If W22 fails, the fallback source moves delivery to Tue 29 afternoon (last safe start 18:00).

**What and why.** The official plant–model error at the nominal point (setup-todo, "Controller model (N = 30)"); the input to parent question 23 (b); the bias the PSE GP learns; and the bias that sets the map's purity target under question 4 (b).

**Method** (Mac):
- (A) At equal decisions: Newton steady state at N = 30 with `max_dt` 1, ½, ¼ s against the plant. Configs come from `tools/plant_convergence_configs.jl` with a new level file `tools/controller_model_levels.toml` (no new code; *amended 2026-12-16:* the tool gained the optional level-file keys `prefix`, `config_dir`, `title` and `batch_title`, whose defaults reproduce the plant-convergence configs byte for byte, tested by PG2; CM0 (a), (b) test the controller-model configs). The level file and its generated configs go through their own PR (PR 0), merged with a merge commit to origin/main on Thu 17 after the plan's approval; the kept run is made from that merge commit (Sec. 5). The plant side is the retune's accepted evaluation and the (100, ⅛ s) member of `batch_batch_20261215T150412.430Z_33efce4`. Reported: ΔPu, ΔRe, Δ$`E_T`$, Δproductivity.
- (B) Constraint location: $`t_{ads}^*`$ at each controller step, by `iso_purity_cell.jl` (PR 1) at the design feed and nominal $`P_I`$, with the decision box (`[decision_offsets]`) as the $`t_{ads}`$ bounds, one config per step; Δ$`t_{ads}^*`$ in s. `nominal_retune.jl` is not used: its `grid_bisection` throws "no bracket" when purity does not cross the target inside its own bracket, which is not the decision box, whereas the cell records "infeasible in bounds" (IP2).
- (C) Local gains ∂Pu/∂$`t_{ads}`$ and ∂Pu/∂$`P_I`$ in both models, by central differences at the small excitation amplitudes of the design file (`[excitation]`); one-sided differences are reported as a linearity check. That is 4 solves per model.
- (D), the one-cycle prediction error from plant states, is the nominal-plant subset of W19 (MPC session).
- These are direct differences, not discretisation-error estimates.

**Criteria, before the run.**
- Contradiction of "N = 30" if (i) a gain's sign differs between the models while, in both models, the gain's magnitude exceeds its resolution, or (ii) $`t_{ads,30}^*`$ at the design feed lies outside the decision box, which (B) records as "infeasible in bounds". A gain's resolution is the spread between its central difference and its two one-sided differences, which (C) already computes. If either model's gain is within its resolution, the pair is reported as "sign unresolved", not as a contradiction. On a contradiction the design changes (setup-todo rule): the change and its cost are put to the user as yes or no. The cost is a controller model at another N or step, with controller predictions recomputed on the launch's saved states.
- Feeds parent question 23 (b): a finer controller step moves $`t_{ads}^*`$ towards the plant's by more than the bisection's resolution. W21's timing then decides that trade (MPC session).
- Reported beside the plant's bar from the PG report.

**Code and tests** (PR 0: the level file and its configs; PR 1: a config tool for (B) and (C) from `tools/mpc_nominal_point.toml`). In PR 2: `experiments/controller_model_report.jl`. CM1: (C)'s configs equal the retune config except the parent question 23 numerics and the perturbation; (B)'s cell configs carry the retune config's model with those numerics, nominal $`P_I`$ and the decision box as bounds. CM2: differences and central-difference gains on synthetic run directories equal the closed form; a constructed pair whose gain in one model lies within its resolution is reported "sign unresolved", not as a contradiction; a cell recorded "infeasible in bounds" is reported as outcome (ii).

### 3.6 Item 6: derivation of ω

*Amended 2026-12-19 (user):* the PR 2 design's pre-check of the C1 and C2b runs found that the verified rules admit no case at any node (k_stop and k_h above K/2 everywhere: a slow multi-mode tail that stays above the solver floors; B_ΔN in C1 far above the measured two-run stream–inventory gap of ΔN_1, g_c of the derivation's Sec. 17; corrected 2026-12-20 from an earlier statement of that gap which did not match the measured g_c; run figures are in the pre-check's output, not copied here). `omega_report.jl` is held: revised estimator options are drafted in `docs/derivations/omega.md` for the user's choice before any ω code is written. The map and controller-model reports go ahead.

*Amended 2026-12-20 (decisions of the user on the redesign, `docs/derivations/omega.md` Sec. 17):* (1) Option A is adopted: the per-case estimate is the held run's value at K, the usability margin is the measured stream–inventory difference with B_ΔN kept as a check, the truncation measure tau_c (OD-39) is reported and not called a bound, and C2 compares at K; no new runs are needed for ω. (2) tau_c enters the margin of rule 6b (and of 6c), so 6b chooses the linear form only if its leave-one-out gain exceeds the median of u_ω,n plus the node's truncation term; this reverses decision 6 (a) of the derivation, for the reason recorded in Sec. 17. (3) Option D is submitted off the critical path: C2b again with a 105-cycle warm-up and K = 300, to test whether C2b's offset from C1 comes from the controller model's grid and time step or from its reference's drift, and to check the truncation directly.

*Amended 2026-12-21 (Option D in the report, `docs/derivations/omega.md` Sec. 17.4):* the Option D analysis is an optional `[inputs] c2b_d` of `omega_report.jl`, the array check of the D runs. With it the report also writes the `option_d_*.csv` tables and nothing else; `omega.toml` and the Option A tables are unaffected. C4 applies to every cycle of a D run, warm-up and cycles beyond K = 100 included (OD-5: a run that fails it in any cycle is invalid), so a D case is admitted at K = 100 only if its runs pass C4 over all their cycles. $`\Delta_c^D`$ (OD-47) uses the D runs' own K as recorded (in the `K` column and in `inputs.toml`), not a K = 300 the report enforces. The report refuses a D set whose y_feed, flow factor, per-case δ or nonlinear tolerances differ from the C2b set at the same node, since D's configs differ from C2b's only in `[run]`.

**What and why.** The official ω in $`Re_\omega = Re + \omega\beta`$, derived, not tuned (decision of 2026-12-08): the fraction of the extra bed CO2 left by a one-cycle change that later cycles capture. It replaces the harness's provisional value and is final before 31 Dec. The January Monte Carlo design plan reads `omega.toml` and does not set ω.

**Where the estimators are defined.** A new file, `docs/derivations/omega.md`, drafted Wed 16 with this plan and verified by the user on Thu 17 with the plan's approval. It is separate from `plant-interface.md`, where part 2 is the MPC session's. It derives every formula below from the stream totals (parent question 27) and INV-5/INV-6. Tests OM1–OM4 cite it. The plan's summary follows.

**Runs** (cluster, array C1), per node n of question 2. Every run uses the plant on the interface with a constant `FeedInput` at the node. It starts with the Newton start at the node (Sec. 2.2; deterministic, so all runs of a node share a bitwise-identical start, checked by OM6). `omega_pulse.jl` takes that start from the same call as `mpc_training.jl`: `newton_route` on `cycle_process` with the launch design's `[css]` and `outputs = MPC_NEWTON_OUTPUTS` (test OM7), so its memory is that of the measured mpc_training start (Sec. 4). Then the launch's warm-up cycles (`[run] warmup_cycles`), then cycles 1 to the cap $`K`$ (question 3), at `NominalPolicy` unless stated:
- reference: nominal decisions throughout;
- pulse ($`\ell`$ ∈ {$`t_{ads}`$, $`P_I`$}, two sizes, ±): `PrecommittedPolicy` with $`u_{nom} + \delta`$ in cycle 1, nominal after;
- held (same cases): $`u_{nom} + \delta`$ committed every cycle;
- floor: the reference and the larger + pulse of each lever, repeated at nonlinear tolerance 1e-8. A floor member reuses the T* Newton start and the T* warm-up bitwise, and switches the interface's nonlinear tolerance to 1e-8 from cycle 1 onward, so that $`\varphi_r`$ measures the solver floor of the cycles only, with no start difference mixed in.

Per node that is 1 + 8 + 8 + 3 = 20 runs. Plus 6c (below), which repeats the same 20-run set, with its own floor runs, for each compared node and plant.

**Estimators** (per case c, cycle k, Δ = changed − reference at the same k; all from `cycles.csv` stream totals):
- $`r_k = \Delta n_{evac,k} - Re_k^{ref}\,\Delta n_{fed,k}`$ (mol): extra CO2 captured beyond the reference's recovery applied to any extra feed.
- $`\Delta N_1 = \Delta(n_{fed,1} - n_{evac,1} - n_{raff,1} - n_{bd,1})`$ (mol): extra CO2 left in the bed by cycle 1 (stream form; inventory form as the INV-5/INV-6 check).
- Floor: $`\varphi_r = \max_k |r_k(T^*) - r_k(10^{-8})|`$ per node and lever (the D016 construction, T* against 1e-8, not repeats, which are bitwise identical); $`\varphi_N`$ likewise for $`\Delta N_1`$.
- Stop: $`k_{stop}`$ is the smallest k with $`|r_j| \le \varphi_r`$ for every j from k + 1 to K: the run is at the noise floor from there. It is computed in the report; runs always go to K. The case is resolved if $`k_{stop} \le K/2`$ (question 3), otherwise "not at floor".
- Held settling: $`k_h`$ is the smallest k with $`|r^{held}_j - r^{held}_{j-1}| \le 2\varphi_r`$ for all j > k (the worst-case sum of the two values' floors, as C2 sums floors, with no free factor); $`r_\infty`$ is the mean of $`r^{held}_k`$ over $`(k_h, K]`$; resolved if $`k_h \le K/2`$.
- Sustained form (official, the user's decision names the held steady state): $`w_{sus} = (r_\infty - r_1)/\Delta N_1`$. By superposition $`r_\infty = \sum_{m\ge1} r_m`$, so this is the later cycles' share. $`r_1`$ and $`\Delta N_1`$ of the held run equal the pulse run's bitwise (same cycle 1; test OM6).
- Pulse form (check): $`w_{pulse} = (\sum_{k=2}^{k_{stop}} r_k + G)/\Delta N_1`$, with tail $`G = r_{k_{stop}}\hat q/(1-\hat q)`$ and $`\hat q`$ the least-squares ratio of successive $`r_k`$ over $`2 \le k \le k_{stop}`$ if $`0 < \hat q < 1`$, else $`G = 0`$.
- Usable: $`|\Delta N_1| > \varphi_N + B_1`$, with $`B_1`$ the INV-6 bound of cycle 1. *Amended 2026-12-16 (omega derivation, Open questions 1 (a)):* $`B_1`$ is the two-run bound (OD-10), $`B_1^{chg} + B_1^{ref} + 2B_{fp} + |O_1^{chg}| + |O_1^{ref}|`$, with the $`O_1`$ measured from the saved per-device amounts; the derivation writes it $`B_{\Delta N}`$.
- Per node: $`\omega_n`$ by least squares through the origin of $`(r_\infty - r_1)`$ on $`\Delta N_1`$ over the node's usable cases, both levers pooled. Uncertainty from the floors that enter $`w_{sus}`$ (the floors of $`r_\infty`$ and $`r_1`$, and $`\varphi_N`$ on $`\Delta N_1`$), derived in `docs/derivations/omega.md`: per case $`u_c = (2\varphi_r + |w_{sus,c}|\,\varphi_N)/|\Delta N_{1,c}|`$, and $`u_n = \max_c u_c`$ over the node's usable cases. The C2 bound $`U_c`$ is not used here: it carries the pulse tail and $`(k_{stop}-1)\varphi_r`$, which do not enter $`w_{sus}`$. *Amended 2026-12-16 (omega derivation, Open questions 7 (b), 8 (b)):* $`u_c`$ is the exact worst case (OD-27), $`(2\varphi_r + |w_{sus,c}|\varphi_N)/(|\Delta N_{1,c}| - \varphi_N)`$; the margin of $`\omega_n`$ in 6b and 6c is $`u_{\omega,n}`$ (OD-32), $`u_n`$ being reported as a per-case summary.

**Criteria, before the run.**
- C1, resolution. Unresolved, not-at-floor or unusable cases are reported and excluded, never refitted.
- C2, superposition. Agree if $`|\sum_{k=2}^{k_{stop}} r_k + G - (r_\infty - r_1)| \le U_c = (k_{stop}-1)\varphi_r + |G| + 2\varphi_r`$: the worst-case sum of the floors and the whole tail, with no free factor. Disagreement is reported; the official form stays $`w_{sus}`$.
- C3, linearity. The spread of $`w_{sus}`$ over sizes, signs and levers within a node against the spread of $`\omega_n`$ across nodes, reported. If it is larger, a decision-independent ω is a stated limitation. *Amended 2026-12-17 (omega derivation, Open questions 9 (a)):* the spread is the range, maximum minus minimum.
- C4, balance. $`|\beta_{stream} - \beta_{inventory}| \le B_k/n_{fed}`$ every cycle (INV-6), else the run is invalid. *Amended 2026-12-16 (omega derivation, Open questions 5 (a)):* the margin is $`(B_k + B_{fp} + |O_k|)/n_{fed}`$ (OD-4), with $`O_k`$ measured; test beta2 of `docs/plans/mpc-interface-and-training-data.md` changes with it, agreed with the MPC session.
- 6b, constant against $`\omega(\hat d)`$, tuned on one set and judged on another. Leave one node out. Predict the held-out $`\omega_n`$ from the other nodes by (i) their mean and (ii) a fit linear in $`(y_{feed}, f)`$. $`\omega(\hat d)`$ (the linear fit on all nodes, with $`\hat d`$ clamped to the node box, the bounding rectangle in $`(y_{feed}, f)`$ of the item 6 nodes) is chosen only if its root-mean-square leave-one-out error is below the constant's by more than the median $`u_n`$. Otherwise the constant is the mean of $`\omega_n`$. With fewer than five usable nodes, it is the constant, labelled. *Amended 2026-12-17 (omega derivation, Open questions 8 (b), 11):* the margin is the median over the usable nodes of $`u_{\omega,n}`$ (OD-32), in place of the median $`u_n`$.
- 6c, model check. The same estimators (i) at N = 30 at every item 6 node and (ii) on `mild1` and `severe1` at the nominal node. Each compared (node, model) repeats the 20-run set above, including its own T*/1e-8 floor runs, and C1 is applied to it with its own $`\varphi_r`$ and $`\varphi_N`$. "Consistent" if $`|\omega_{check} - \omega_n| \le u_n`$ at every compared node. Otherwise reported; the official ω is not changed by the check. *Amended 2026-12-16 (Open questions 8 (b)):* "consistent" if $`|\omega_{check} - \omega_n| \le u_{\omega,n} + u_{\omega,check}`$.
- Output `omega.toml` (constant or coefficients, with the run IDs), its format agreed with the MPC session by 18 Dec.

**Code and tests.** In PR 1: `experiments/omega_pulse.jl` (reference, pulse, held, floor kinds; interface driver), `tools/omega_configs.jl` with a design file, smoke configs. In PR 2: `experiments/omega_report.jl` with pure estimator functions. *Amended 2026-12-16:* a floor member is a reference or pulse config whose `[omega] nonlinear_tolerance` (1e-8, cycles 1 to K) differs from the T* of `[numerics]`, not a separate kind; the tool names it `*_floor_*`. The cycle rows are `mpc_training.jl`'s (`write_cycle`), and `omega_cycles.csv` adds per cycle the CO2 stream totals, the bed CO2 at the start and end of the cycle, $`O_k`$ and $`B_k`$ for the report. C2b's measurement sampling interval is 2 s, since the launch's 1 s is not on the step grid at `max_dt` = 1 s; measurements do not change the state. The tests are OM5–OM9 (OM8 the config tool, OM9 the end-to-end smoke and refusals).

| Test | Expected | Source |
|---|---|---|
| OM1 | $`r_k`$, $`\Delta N_1`$ on a synthetic sequence equal the closed form, including the $`Re^{ref}`$ netting | `docs/derivations/omega.md` |
| OM2 | $`k_{stop}`$, $`k_h`$ and "not at floor" on constructed sequences, including a held sequence sitting at the floor (successive differences up to $`2\varphi_r`$) that is settled; geometric tail of a known series | derivation; closed form |
| OM3 | $`w_{sus}`$, $`w_{pulse}`$, $`\omega_n`$, $`u_c`$ and $`u_n = \max_c u_c`$ by the derivation's formula, and C2, on synthetic cases equal the closed forms. *Amended 2026-12-17 (omega derivation, Open questions 1 (a), 7 (b), 8 (b)):* $`u_c`$ by (OD-27); $`u_{\omega,n}`$ and $`u_{\omega,check}`$ by (OD-32), including a case with $`\lvert w_{sus,c} - 2\omega_n\rvert > \lvert w_{sus,c}\rvert`$; the usability rule (OD-17) with $`B_{\Delta N}`$ just above and just below its threshold, and a case one run's $`B_1`$ would admit but $`B_{\Delta N}`$ rejects; the 6c test (OD-36) on a pair just inside and just outside $`u_{\omega,n} + u_{\omega,check}`$, and a node with an empty admitted set reported "not compared" | derivation |
| OM4 | 6b: a flat node table gives the constant; a strong linear trend gives $`\omega(\hat d)`$; leave-one-out uses no held-out node. *Amended 2026-12-17 (omega derivation, Open questions 4 (a), 11):* a node table whose $`E_{LOO}^{const} - E_{LOO}^{lin}`$ lies just above and just below the median of $`u_{\omega,n}`$ over $`S`$ switches the choice (OD-35); fewer than five usable nodes, or a collinear fold, gives the labelled constant | rule 6b |
| OM5 | a zero perturbation gives bitwise-zero $`r_k`$ | construction |
| OM6 | two members of one node share warm-up cycles bitwise; a floor member's state before cycle 1 equals the reference's bitwise; held and pulse cycle 1 bitwise equal; C4 holds each cycle of a smoke run | CL16 precedent; INV-6 |
| OM7 | `omega_pulse.jl`'s Newton start is the call of `mpc_training.jl` (`newton_route` on `cycle_process`, the launch `[css]`, `MPC_NEWTON_OUTPUTS`): on a smoke config both give a bitwise-equal start state and the same recorded outputs | `experiments/mpc_training.jl` |

### 3.7 Item 7a: the $`u_{ss}(d)`$ map from the controller model

*Amended 2026-12-19 (PR 2 design, recorded readings):* the tie window is the best point's own |recovery_step| (0, exact ties only, where it has none, as at a `lower_end_feasible` point); "nearest the nominal decision" is the Euclidean distance in the harness's scaled variables (scales of `tools/closed_loop_design.toml` [controller]), exact-distance ties to the lower P_I; M6's threshold is the node's chosen-point Re resolution and applies to Pu decreases too, the map's flag is set by the chosen line, and every line's flag and its largest Re increase and Pu decrease are written for the review M6 requires; M3 uses 4-neighbours and P_I; M4 is "not evaluated" until NOMAD's optimum exists; a `stopped_M1` line is excluded with M1 failed at its node; the report owns the N = 30 diagnostic pair (differences only); `map_lookup` lives in the package (`src/plant/uss_map.jl`) for the January config tool and the harness; nodes are labelled `y<i>_f<j>`; the smoke test is IP8. The pre-check found Re increasing with t_ads on 207 of 576 lines against Sec. 2.4's assumption, with no chosen point beaten by a recorded feasible point.

*Amended 2026-12-20 (PR 2, readings of the map report):* ties of exact Re use the largest resolution among the tied best points as the tie window; M6's threshold is 0 where the chosen point has no Re resolution (as at a `lower_end_feasible` point); evaluations that fail M1 are left out of the unreachable rule and of M6, and M1 counts them; a node with no valid evaluation reports M1 failed; `Re_resolution_<t>` may be empty where the chosen point has none, a departure from the format of Sec. 10, to be agreed with the MPC session.

*Amended 2026-12-22 (flag review, user):* the report adds diagnostics, reported with no criterion; `map.csv`, `cells.csv` and the rows M1–M6 of `criteria.csv` are unchanged. `diagnostics.csv` has one row per node and target: `Re_shortfall`, the best recorded Re among the evaluations passing M1 with Pu at or above the target, on the node's lines not `stopped_M1` for that target, minus the map's Re, floored at 0, with that point's P_I level and t_ads (empty at an unreachable node and a node without a point); `Re_increase_feasible`, the largest Re_b − Re_a over the chosen line's recorded evaluations passing M1 with chosen t_ads ≤ t_a < t_b (0 if none; empty where `Re_shortfall` is); `points_above`, the number of the chosen line's recorded evaluations passing M1 above the chosen t_ads; and `at_frontier`, true when the chosen level is not the top P_I level and the next level up is `infeasible_in_bounds` for that target (empty at an unreachable node, whose level is its highest-Pu point). `jumps.csv` has one row per M3 flagged pair, target and node of the pair: the node, its neighbour, both chosen levels, and the continuity cost, the node's chosen Re minus the best Re among its candidates whose level is within one of the neighbour's chosen level (empty when it has none). `criteria.csv` gains, after the M1–M6 rows of both targets, two rows per target with status "reported": the number of nodes at the frontier, and the largest `Re_shortfall` with its node in the detail. M5 counts only points exactly on a box end; `at_frontier` counts the nodes whose level is set by the t_ads box's ceiling. Readings: an exact Re tie for the best recorded point goes to the lower P_I, then the lower t_ads; the continuity cost is not floored and can be negative; at a node without a point every diagnostic is empty; for a pending target `diagnostics.csv` holds only "pending" and the two new rows are "not evaluated"; where the largest `Re_shortfall` is 0, the detail names no node. The tests are IP9 and an extension of IP8.

*Amended 2026-12-23 (user):* `at_frontier` is replaced by `level_limit`, which every row of `diagnostics.csv` carries for a target that is not pending (a pending target's rows still hold only "pending"), naming what bounds the chosen P_I level from above for that target: `box_ceiling` when the next level up is `infeasible_in_bounds` (the former `true`); `interior` when it is `found` or `lower_end_feasible`; `above_stopped_M1` when it is `stopped_M1` (formerly `false`, although its feasibility is unknown); `top_level` at the highest P_I level; `unreachable` at an unreachable node; `no_point` at a node without a point; `unreachable` takes precedence over `top_level`. A node whose P_I lines miss a level between the chosen one and their highest is refused. In code the value is an enum, not text, and the chosen point of a node is a typed record whose map.csv flags (`unreachable`, `on_bound`, `non_monotone`) are always true or false, the point being absent as a whole at a node without a point. The `criteria.csv` row `at_frontier` becomes `level_limit`: value the number of nodes at `box_ceiling`, detail those nodes and the number of nodes at each value. `map.csv`, its format (Sec. 10) and reader, `cells.csv`, `jumps.csv` and the rows M1–M6 are unchanged. The tests are IP9 (d), rewritten, IP3 (c) and (e) on the typed point, and IP8's diagnostics.

**What and why.** The map the baseline rung applies once per cycle (setup-todo, ESCAPE ladder), final by 31 Dec.

**Method** (cluster, array C2a). $`u_{ss}(d) = \arg\max Re`$ subject to $`Pu \ge Pu_{target}`$ (question 4) at the N = 30 Newton steady state over the box, by iso-purity cells (Sec. 2.4) on the 7a nodes (question 2), with 9 $`P_I`$ levels and $`\Delta t_{ads}`$ = 0.01 s. At steady state β = 0, so the map does not depend on ω and runs in parallel with item 6. Each member bisects both purity targets of question 4 in one chain (Sec. 2.4). The same array carries the N = 30 diagnostic pair of Sec. 2.2.
- Tie rule: among points within the Re resolution of the best, the one nearest the nominal decision in the harness's scaled variables. Unreachable cell: the highest-Pu point, flagged, as the harness's infeasible mode.
- Interpolation for the rung: bilinear in $`(y_{feed}, f)`$ over the rectangular node grid; outside it, each coordinate is clamped to the grid.
- Output `map.csv` (node, $`t_{ads}`$, $`P_I`$, Re, Pu, flags, one column set per purity target), the format agreed with the MPC session by 18 Dec.
- The closed loop's nominal point stays the harness's NOMAD steady-state optimum at the design feed (decision of 2026-12-14; harness plan Sec. 2.3, MPC session). 7a's design cell is its cross-check (M4). *Corrected 2026-12-27 (the MPC session's reply of 2026-12-26):* the closed loop's nominal point is the official retune point: `t_ads_s` of `tools/mpc_nominal_point.toml` at the row's $`P_I`$. The January configs (W38's generator) take it through the launch design `tools/mpc_training_design_launch.toml` for the fixed-nominal rung, the MPC's first-cycle plan and NOMAD's start, and the centre of the decision box (harness plan Sec. 4, W28 item 1, decided 2026-12-18: "the official nominal point of `tools/mpc_nominal_point.toml`"). The harness's NOMAD steady-state optimum at the design feed (harness plan Sec. 2.3) was never computed, and no January config reads it. M4 still compares the iso-purity grid optimum with that NOMAD optimum, not with the retune point: it is not evaluated for the January configs and is evaluated, as an a posteriori cross-check of the map's construction, once W30's steady-state optimum exists. It cannot change the January results, since the MPC re-optimises every decision inside the box and its start affects only the excluded warm-up cycles (MPC session's reply of 2026-12-26).

**Criteria, before the run.**
- M1. Every evaluation converged and no fallback capped; a cell with no feasible $`P_I`$ is "Pu target unreachable in the box".
- M2. The Re resolution is the Re change across the final bisection step; the tie rule applies within it.
- M3. Cells whose $`u_{ss}`$ jumps by more than one $`P_I`$ step from a neighbour after the tie rule are flagged; the map is adopted on 26/28 Dec only if every flag is explained.
- M4. At the design feed, the iso-purity grid optimum and NOMAD's optimum (once W30 exists) agree within one $`P_I`$ step and the Re resolution. Otherwise reported for the user's choice before 31 Dec.
- M5. The share of cells on a box bound is reported.
- M6. Monotonicity (Sec. 2.4): a $`P_I`$ line whose recorded Pu decreases, or whose Re increases, with $`t_{ads}`$ between any two recorded evaluations by more than the Re resolution is flagged; its cell's $`u_{ss}`$ is not adopted without review.

**Code and tests** (PR 1, except where marked): `experiments/iso_purity_cell.jl`, its config tool and smoke config. In PR 2: `experiments/iso_purity_report.jl` (writes `map.csv`) and `map_lookup` (interpolation). *Amended 2026-12-16:* M1 in the cell: an evaluation that did not converge, or whose fallback reached its cap, is recorded and stops further bisection in that member, each target then recorded `stopped_M1`; the member still finishes. The N = 30 diagnostic pair of Sec. 2.2 runs through `css_cycle.jl`, which gains an optional `[feed_node]` (absent: unchanged, FO1), at the lowest 7a flow factor and the design $`y_{feed}`$, so that the pair differs only in $`D_L`$; the plant pair goes with item 5 on the Mac. Item 5 (B) bisects the 0.90 target only. The config tool reads `results/` once into the tracked snapshot `tools/iso_purity_inputs.toml` (with the SHA-256 of each file) and generates from tracked files only. *Amended 2026-12-16:* IP3 moves to PR 2 with the report, since the tie rule chooses between the $`P_I`$ levels of a node, which are separate members; PR 1's cells record what it needs.

| Test | Expected | Source |
|---|---|---|
| IP1 | on synthetic monotone functions, the cell finds the known $`t_{ads}^*`$ per $`P_I`$ | NR1–NR4 precedent |
| IP2 | an infeasible $`P_I`$ is recorded, not thrown; NR3 still holds for the retune | construction |
| IP3 | tie rule on a constructed flat ridge picks the point nearest the nominal decision | rule above |
| IP4 | the config tool reads the point from `tools/mpc_nominal_point.toml` and the axes and box from the design file; regeneration byte-identical; same `t_ads_factor` as `plant_convergence_configs.jl` | PG1/PG2 precedent |
| IP5 | a constructed non-monotone Re (and Pu) line is flagged under M6 | M6 |
| IP6 | `map_lookup` reproduces node values, is bilinear between nodes and clamps outside | rule above |
| IP7 | two targets in one chain, on synthetic monotone functions: both known $`t_{ads}^*`$ are found; the second bisection starts from the bracket of the recorded evaluations and repeats none of them; a "pending" second target bisects the first only | Sec. 2.4 |

All tests are written first and shown to fail once against a wrong expected value. The new smoke runs share one test process at a tiny N under `RESULTS_ROOT` = `mktempdir()`. The fast tier is timed in PR 1; if it exceeds the Stop hook's limit, that goes to the user and no test is cut.

## 4. Cluster execution, 19–23 Dec

- **Clone.** `experiments/cluster/README.md` allows one clone, `~/ccam`, at the array's commit, untouched while tasks run, and a pending task reads it when it starts. The training launch (launch commit, from 17 Dec), harness phase A (PR A merge, about 19 Dec) and this plan's arrays (PR 1 merge, 18 Dec) need three commits at once. Question 1.
- **Memory.** Requests come from measured peaks with P7 (peak ≤ 0.75 of request).
  - The css-route Newton solve exceeds the application's 2–4 GB at every plant level measured on the Mac: N = 100 (`iter1_timing.csv` of the retune), N = 50 at 0.02 bar (`provenance.toml` of `css_cycle_20261209T170351.903Z_bb7da09`), N = 400 at ⅟₁₆ and ⅟₃₂ s (`css_cycle_20261211T190536.131Z_5a6b325`, `…168Z_5a6b325`), ⅟₆₄ s (`timing.csv` of `css_cycle_20261215T150438.069Z_33efce4`, NT64, now complete). The application's "up to ~8 GB" clause does not cover the fine steps.
  - Therefore no css-route plant solve goes to the cluster 19–23 Dec: the plant diagnostic pair and item 5 run on the Mac.
  - C1's members are a new script, and the two N = 100 Newton paths measured so far differ: the css-route Newton solve of the retune exceeds 4 GiB on the Mac (`maxrss` in `iter1_timing.csv` of `nominal_retune_20261215T124404.925Z_12936ce`), while the mpc_training start (`newton_route` with `MPC_NEWTON_OUTPUTS`) is measured on both machines just inside P7 at a 4 GiB request (`runs.csv` of `mpc_training_report_20261214T162539.532Z_ce3abf5`). `omega_pulse.jl` therefore takes the mpc_training start (Sec. 3.6, OM7). The floor members, the lowest-flow nodes and the `mild1`/`severe1` starts are not yet measured.
  - Measurement before the manifest's memory is fixed (Fri 18 evening or Sat 19 morning): one full C1 member on the Mac, the floor kind at 1e-8 on the lowest-flow node; its peak memory and walltime are the basis of C1's `[job]`, read from its run directory by the config tool. If P7 fails at 4 GiB, a 5–6 GiB request (inside the application's "up to ~8 GB" clause) is put to the user as a yes or no.
  - The N = 30 cells peak well below that (`timing.csv` of `css_cycle_20261210T183138.939Z_b98f7a2`, Mac).
  - Item 1's refinement sequences run on the Mac later, one machine per sequence.
- **Time.** Every Mac basis is multiplied by the largest per-member cluster/Mac ratio of `newton_s` and `cycle_wall_mean_s` in that `runs.csv` (the cluster is the slower). The config tool computes `walltime_s` from it with a stated operational safety factor of 2; this is not a result criterion. Solve cost is read from `iter*_timing.csv` and `provenance.toml`, not `iterates.csv`.
- **Arrays** (each manifest committed with its configs in PR 1; each submission a yes or no):

| Array | Submit | Members | Size |
|---|---|---|---|
| C1 | Sat 19 | item 6: 20 runs per item 6 node (Sec. 3.6); 6c (ii): 20 runs each on `mild1` and `severe1` at the nominal node, with their own floor runs | one member per run, a Newton start plus K cycles on the plant; basis: the Mac measurement above |
| C2a | Sat 19 | 7a: one member per (node, $`P_I`$), both purity targets in one chain (Sec. 2.4); N = 30 diagnostic pair | basis: the N = 30 solve timings of `css_cycle_20261210T183138.939Z_b98f7a2` |
| C2b | Sat 19 | 6c (i): 20 runs per item 6 node at N = 30, with their own floor runs | basis: the N = 30 interface cost per cycle measured as C1's is, at N = 30 |

Each manifest has its own `[job]` walltime from its own basis. *Amended 2026-12-16:* C1 and C2b are generated now from the rehearsal's basis, labelled provisional, and regenerated from their measurement members (`projection.toml` names the configs); C2b's basis is its own N = 30 measurement member, as C1's. C2a's walltime scales the basis solve by the longest cycle in the box over the basis cycle. *Amended 2026-12-18 (decisions of the user):* (1) C2a's memory basis is one full C2a member measured on the Mac (`tools/iso_purity_design.toml` `[measurement]`, the highest-load corner cell at the middle P_I level), not a single Newton solve; until it has run, the manifest's memory is labelled provisional. (2) One memory rule for every array: the basis peak, a Mac peak scaled by the larger of 1 and the largest cluster/Mac peak ratio of the ratio report, over P7's memory fraction in whole MiB, and never below the default request of 4 GiB (C2a gains the floor; C1 and C2b gain the scaling of a measured Mac peak). The walltime bases are unchanged: the ratio report has no restart runs, and its largest time ratio is a training run's. *Decided 2026-12-18, after the Mac measurement runs (manifests of #98):* C1 is submitted at its measured request for every member (above the application's usual 2–4 GB, within its finest-grid allowance), not with the floor members sized apart; C2a keeps the rule's 4 GiB; C2a keeps its bound-based walltime, not one rescaled from the measured member. The sizes are not worked out in this plan: each config tool writes its projection (`walltime_s` and a core-hour total) into the manifest it generates in PR 1, and that file is the cited figure; the submission yes or no quotes it from there.

- **Priority.** The launch has priority, since it gates GP training. C1 is submitted before C2a, and C2a before C2b. If C2a has not started by Mon 21 noon, it runs on the Mac 21–23 Dec instead, beside the harness's r7 slot; that is a yes or no.
- **Before submission.** Check Myriad's maintenance and closure notices for 19 Dec – 4 Jan. If a window falls in it, members are sized to end before it.
- **After each array.** `array_check.jl`; retry manifests as the README says; copy back and back up (launchd agent).

## 5. Order and timing

1. **Wed 16.** This plan and `docs/derivations/omega.md` to the user.
2. **Thu 17.** Approval, answers to Sec. 7, derivation verified. Morning, after approval: PR 0 (`tools/controller_model_levels.toml` and the configs generated from it), merged with a merge commit to origin/main (its CI is the gate); item 5 (A) then runs on the Mac from that merge commit (kept run) and finishes the same day. PG report when PR #72's CI passes.
3. **Fri 18.** PR 1 merged: the feed override with its deviation entry, FO1–FO6 and the W22 output; `omega_pulse.jl` and `tools/omega_configs.jl`; `iso_purity_cell.jl` (two targets in one chain) and its config tool, which reads item 5 (A)'s run ID for question 4 (b) and writes that target as "pending" if item 5 (A) is late, so PR 1 does not wait for it; item 5 (B)/(C) configs; manifests C1, C2a, C2b. Also: mutation checks, `spec-verifier` on `Ref:`-tagged code, fast tier timed. The `omega.toml` and `map.csv` formats are agreed with the MPC session. Fri 18 evening (or Sat 19 morning): the C1 measurement member on the Mac (Sec. 4), then C1's memory and walltime fixed from it.
4. **Sat 19.** Clone and precompile (question 1), then C1, C2a and C2b (yes or no; a 5–6 GiB request for C1 if P7 failed). Mac: item 5 (B), (C) and the plant diagnostic pair.
5. **Tue 22.** PR 2 (`omega_report.jl`, `iso_purity_report.jl`, `map_lookup`, `controller_model_report.jl`, tests OM1–OM4, IP5–IP6, CM2) after an independent review, put to the user as a merge yes or no. The runs do not need it.
6. **Wed 23.** Reports, one combined summary.
7. **Sat 26 evening or Mon 28.** The user confirms ω, the 6b outcome and the map with yes or no.
8. **27–30 Dec.** Later items on the Mac (Sec. 6); item 3 after phase B.
9. **31 Dec.** January configs read `omega.toml` and `map.csv` by run ID.
10. **From 4 Jan.** Monte Carlo.

**If time runs short.** C1 (item 6 on the plant) first, C2a next, C2b (6c at N = 30) last; within C1, the 6c members on `mild1` and `severe1` are ordered last. Item 5 runs on the Mac either way. If item 5 (A) was late and the 4 (b) target was written "pending", the 4 (b) column of `map.csv` needs a C2a rerun for that target.

## 6. Later items (method, criteria, what is needed later)

### 6.1 Item 1: Table 6 reproduction at the seen rows

**Method.** Rows 0.02 and 0.07 bar only (decision 2), Newton route, X1 error methods unchanged (celik2008, eca2019; D013–D019).
- 0.07 bar reuses X1's TN/TT/TTF at 5a6b325, which descends from the freeze tag. The reuse rests on the frozen-path checks reported with the PRs between the tag and 5a6b325; any PR without one gets the check run before the report.
- 0.02 bar's TR runs (bb7da09) predate the tag, and their diff touches `css_cycle.jl` and `experiments/common/haghpanah2013.jl`. Its sequences are therefore rerun on the Mac at the current commit: N ∈ {50, 100, 200, 400} at ⅛ s, and `max_dt` ∈ {⅟₁₆, ⅟₃₂} s at N = 400. A ⅟₆₄ s level is added if, and only if, the kept PG report shows NT64 resolving purity's time order.
- Ward and Pini's verified values (`test/reference/ward2022.toml`, PR #71) are shown beside each row as "another implementation", with no verdict.

**Criteria.**
- T1. Every entry is reported with gap, bar, decision 1's `within_atol_over_3`, and F18's band (|value − reference| > atol + bar means "not numerical"), logged as a project definition before the run.
- T2 is a re-reading of existing evidence, not a forward criterion: the 0.07 bar row at (100, ⅛ s) meets the V7 purity and recovery bounds (`plant.csv` of `x1_report_20261214T133023.344Z_6fd24a0`, F22).
- T3 (forward). If the converged estimate at 0.07 bar falls below either bound while the plant pair meets it, this is flagged to the user for M24 and X1 question 11 (b). The nominal row is then contradicted, and under the setup-todo rule the user decides the change with its cost.
- T4. Where a row's purity time study is unresolved, raw values are reported and no bar is claimed (D018 F2).

**Needed later.** A level file and configs from `tools/x1_configs.jl`; observable-map rows for the two rows; `gap.csv` in `experiments/x1_report.jl`; tests T6-1–T6-4 as in the draft, restricted to the two rows.

*Amended 2026-12-23 (test list, `docs/plans/mpc-official-runs-tests.md` item 1, decisions Q1–Q5 of the user):*
- Method bullet 1, amended (Q1 (i) (c)): "0.07 bar reuses X1's TN/TT/TTF at 5a6b325" is replaced by a rerun. Only TTF's ⅟₁₆ and ⅟₃₂ s runs are at 5a6b325; TN and TT are at e63e91d and the shared (400, ⅛ s) run at 4c77359, before the freeze tag. The whole 0.07 bar set (TN, TT, TTF and the `FP_newton_table6` tight run, which every bar at both rows uses through D016) is rerun at the item 1 commit, with X1's configs unchanged. The Newton–plain twins TC_plant and TC_finest are left out (Q1 (ii) (b)); D001 keeps its record from the kept X1 report.
- 0.02 bar layout: N sequence `TN_pl0.02bar`, time sequence the shared run alone (PG precedent), fine set `TTF_pl0.02bar` (⅛, ⅟₁₆, ⅟₃₂ s), new config set `TRF`, committed batch `experiments/configs/x1_trf/batch.toml` at concurrency 1. The ⅟₆₄ s rule of Method bullet 2 fires (D004, not D003: NT4 resolved for purity in `x1_report_20261215T204625.470Z_363ff20`), so a (400, ⅟₆₄ s) run is added and reported beside the row as `TT4_pl0.02bar`, not combined (Q2 (b)). *Superseded 2026-12-26 (Q2 (a), the trigger fired):* the fine set `TTF_pl0.02bar` is ⅛ to ⅟₆₄ s, and `TT4_pl0.02bar` is not used; the comment in `experiments/configs/x1_trf/batch.toml` that names `TT4_pl0.02bar` is historical and is kept, since the kept batch's `config.toml` must stay a byte copy of that file (T6-13 (c) (i)).
- Q2 trigger, fixed before the rerun: if the rerun's `refinement.csv` classes TTF for `v7-purity-pl0.07bar` as diverging or oscillatory, a (400, ⅟₆₄ s) run is added at 0.07 bar and D018 is amended at both rows to a four-run fine set, with φ_ot and the observed order from the finest three runs; the report is then rerun. In that case the Method line's "X1 error methods unchanged" becomes "X1 error methods, except D018's four-run fine set". The code supports both layouts (T6-11). *Fired (recorded 2026-12-26):* a dry run of the item 1 report on the 17 runs at 1b76617, in a scratch results root and not kept, classes TTF for `v7-purity-min-pl0.07bar` (the trigger's entry) as diverging. So (a) applies at both rows: set `TRF` gains (400, ⅟₆₄ s) at 0.07 bar, the fine sets `TTF_pl0.02bar` and TTF have four runs (⅛ to ⅟₆₄ s), `TT4_pl0.02bar` is not used, and D018 is amended (test list item 1, Q2; the added run is at eef0607, with the identity rerun of the shared run, Q6 (b), 2026-12-26).
- D016 is amended to name `TN_pl0.02bar`, `TT_pl0.02bar`, `TTF_pl0.02bar` and `TT4_pl0.02bar` and `table6_report.toml`, with the 0.02 bar floor borrowed from `FP_newton_table6`; D018's code location gains `table6_report.toml`. *Superseded 2026-12-26 (Q2 (a), the trigger fired):* the fine set `TTF_pl0.02bar` is ⅛ to ⅟₆₄ s, and `TT4_pl0.02bar` is not used; D016 names the three sequences.
- T1, amended: in F18's band, "value" is the estimate, the value at the finest pair with a run minus that pair's `e_d`, with no fallback to a coarser pair; bar is that pair's bar; gap = estimate − reference, signed; "not numerical" iff |estimate − reference| > atol + bar, strict. For bound entries (V7 purity and recovery minima) the two-sided band is replaced by three states (Q3 (a)): "meets bound" if estimate ≥ value − atol; "shortfall within bar" if value − atol − bar ≤ estimate < value − atol; "shortfall not numerical" below that. Decision 1's fields are copied from `targets.csv`'s `newton` row at the plant pair, and a bound entry uses the same atol/3.
- T2, amended (Q4 (a)): "a re-reading of existing evidence ... (`plant.csv` of `x1_report_20261214T133023.344Z_6fd24a0`, F22)" is replaced by `gap.csv` `plant_meets_bound` at the 0.07 bar plant pair on the rerun TN run, where meeting a bound means φ_plant ≥ value − atol.
- T3 applies to the 0.07 bar row only and is "not evaluated" without an estimate or with an incomplete bar. T4 treats oscillatory fine studies and excluded values as unresolved.
- Method bullet 3, amended (Q5 (a)): the single label "another implementation" is replaced by per-colour labels, blue "another implementation (Ward and Pini)" and orange "Haghpanah et al. as plotted by Ward and Pini (U2)".
- Seen rows: both rows are labelled "calibration fit (seen row)". In `docs/plans/haghpanah2013-reproduction.md`, "Seen and unseen data, fixed before any run", 0.07 bar moves from "Not yet seen" ("the Table 6 rows at 0.05, 0.07 and 0.1 bar") to "Already seen" (plan decision 2; X1's report compared it, F18). That file is edited in the item 1 code PR.
- Run IDs are entered into `table6_report.toml` by script from `batch.toml`, by run label, never typed.
- New and changed files, the `[[gap]]` schema, the `gap.csv` columns and tests T6-1 to T6-12 are as in the test list.


### 6.2 Item 2: input authority at the nominal point

**Method.**
- A. Newton sensitivities per input at two sizes and both signs (question 6). $`P_H`$ is taken on two bases: $`v_{feed}`$ fixed, and molar feed held through the Sec. 2.2 override with $`v_{feed} \times P_{H,nom}/P_H`$ and $`D_L`$ at design. An N = 30 column is added.
- B. One-cycle effects on the interface for $`t_{ads}`$ and $`P_I`$ only, paired against a reference on identical timing, to item 6's floor and stop rule; `FeedInput` carries the molar basis there.
- The $`P_H`$/$`P_L`$ swaps and D011's anchored-evacuation measurement are deferred: the helper is not in scope. The paper states that $`P_L`$'s deferral rests on scope and the bound argument.

**Criteria** ($`s^*`$ and $`f^*`$ of question 6):
- C2.1. $`t_{ads}`$ and $`P_I`$ are confirmed as within-cycle MVs if the cycle-1 purity effect has the sustained effect's sign and a cycle-1 share ≥ $`s^*`$ at both sizes and signs, and the effect resolves (two-size ratio within the floor-derived band).
- C2.2. $`P_L`$ stays a deferred two-cycle decision if its cycle-1 purity effect opposes its sustained effect, or its cycle-2 recovery effect cancels at least half its cycle-1 recovery effect. Otherwise the paper rests the deferral on scope and the bound argument only.
- C2.3. $`P_H`$ stays fixed if on the molar basis its sustained purity effect per relative change is smaller than $`P_I`$'s by $`f^*`$, and with $`v_{feed}`$ fixed its cycle-2 recovery effect opposes cycle 1. Otherwise the paper rests $`P_H`$ on the multi-bed argument alone.
- C2.4. D011's impact column gets the run ID and the measured difference, labelled resolved or unresolved against the floor of C.

 On a contradiction the design changes (setup-todo rule): the change, what it costs the launch's data (the MVs it trained on) and the alternatives go to the user as yes or no. Nothing is decided "whatever the result".

**Needed later.** `input_authority_steady.jl`, the one-cycle kind in `omega_pulse.jl`, tests IA1–IA4. IA5 is split: (A) against the override, (B) against `FeedInput`.

*Amended 2026-12-23 (test list, `docs/plans/mpc-official-runs-tests.md` item 2, decisions 1–6 of the user):*
- Method A: one config and one run with many Newton solves; `[departures]` holds `operating.t_ads` = F (the nominal snapshot's factor) and the script composes each perturbation. Inputs t_ads, P_I, P_L, P_H (both bases), t_press, t_bd and t_evac (durations reported with no criterion). Metrics Pu, Re, E_T and productivity (basis M5 (a), with a basis column); β is left out (zero at CSS) and kept in B's paired effects. Floor φ_A by the D016 construction (decision 5 (a)): the nominal and the larger + perturbation of t_ads, P_I and P_H (molar) re-solved per column with `[numerics] nonlinear_tolerance` and `[css] confirm_nonlinear_tolerance` at 1e-8, `[css] tol` staying at 1e-9. A sustained sign, or a sensitivity S per relative change, counts only above φ_A (per relative change, φ_A/s); otherwise the case is unresolved and the lever is not confirmed.
- Method B, amended (decision 3 (a)): "to item 6's floor and stop rule" becomes "to item 6's floor", because omega.md Sec. 17 supersedes the $`k_{stop}`$ rule. B runs on the plant (N = 100, ⅛ s) for K = 100 cycles after 5 warm-up cycles and reports cycle-1, cycle-2 and cumulative effects, with no settledness verdict. The one-cycle kind of "Needed later" is the existing `pulse` kind; `omega_pulse.jl` is not changed. B's reference and floor reference are rerun at item 2's commit (decision 6 (a)).
- C2.1, share: $`s_c = \Delta Pu_{1,c} / \Delta Pu_{sus,c}`$, with the denominator A's Newton sustained effect on the plant column at the same relative perturbation (decision 1 (a)). This one ratio mixes layouts, an exception to the Sec. 2.3 rule recorded here.
- C2.1, amended (decision 2 (b)): "and the effect resolves (two-size ratio within the floor-derived band)" becomes "and $`\lvert\Delta Pu_1\rvert > \varphi_{Pu,\ell}`$, B's cycle-1 floor (ID3), at both sizes for that sign". The two-size ratio and its floor interval are reported with no criterion. This changes an approved criterion before the first run.
- C2.3, amended (decision 4 (a)): the clause "and with $`v_{feed}`$ fixed its cycle-2 recovery effect opposes cycle 1" is removed and stated as not measured under the deferral. $`P_H`$ stays fixed if, on the molar basis, $`\lvert S_{P_I}\rvert \ge f^* \lvert S_{P_H,molar}\rvert`$ on the plant column at all four (size, sign), inclusive, with both S above φ_A/s. "Otherwise the paper rests $`P_H`$ on the multi-bed argument alone" stands. This changes an approved criterion before the first run.
- C2.2 and C2.4, amended: "not evaluated (deferred, plan Sec. 6.2)". This replaces C2.4's "the run ID and the measured difference, labelled resolved or unresolved"; D011's impact column is revised to "not measured; anchored-evacuation helper deferred (plan Sec. 6.2)" in the same PR. The paper rests $`P_L`$'s deferral on scope and the bound argument.
- D023's entry is revised in the same PR for the molar basis ($`D_L`$ at design while v changes with $`P_H`$, ID6).
- Definitions ID1–ID7, new files and tests IA1–IA5, IA7–IA17 (IA6 retired) are as in the test list.


### 6.3 Item 3: closed-loop objective comparison (28–30 Dec or January)

**Method.** Physics-only MPC (harness PR A/B) on the frozen plant.
- Candidates: $`c_1`$ = $`Re_\omega`$ at the official ω read from `omega.toml` (final by 28 Dec, so no ω grid is needed), and the rival objective forms Re (ω = 0) and fixed nominal operation. Other ω values are run only as K4 sensitivity and can never be adopted (ω is derived, not tuned).
- Scenarios: the launch's test-class load-following draws, each ending in a constant hold of L = the largest $`k_{stop}`$ of item 6 (read by run ID), from a seed block disjoint from the launch, the pilots and item 6. Plants and timing: question 7.
- S1: capture once settled. S2: whole-run capture with the bed change at ω. Raw whole-run capture is never ranked.
- Sized from phase A's measured cost per cycle (CP6). If the projected cluster wall time exceeds the 28–30 Dec window, the severe plant is dropped first, then τ = 0.

**Criteria.**
- K0. Exit, balance, causality and repeat identity hold, else no ranking.
- K1. Settled if, over the last L cycles, $`|\Delta t_{ads}|`$ and $`|\Delta P_I|`$ stay within NOMAD's minimum mesh size (harness config) and the fitted slope's total change over L is within it too.
- K2. A candidate cannot be declared better if its purity-violation fraction exceeds $`c_1`$'s by more than $`\delta_{res}`$ (question 7's rule applied to the violation fraction).
- K3. Confirmed / changed / inconclusive:
  - confirmed if no rival beats $`c_1`$ on S1 by more than $`\delta_{res}`$ in any scenario;
  - changed if one rival beats it on S1 in every nominal-plant scenario, does not lose on S2 by more than $`\delta_{res}`$, and passes K2 (then a yes or no to the user by 30 Dec, before the 31 Dec configs);
  - otherwise inconclusive: $`c_1`$ is kept and the result is stated as a limitation.
- K4 (reported only): sensitivity to ω.

**Needed later.** Design file and config tool (extending W28), `objective_comparison_report.jl`, tests OC1–OC5. OC5's source is parent question 27 (β from stream totals).

### 6.4 Items 7b and 4: plant reference and energy range at fixed purity

**Method.**
- 7b: iso-purity cells on the plant at the 7a node grid, one member per (node, $`P_I`$), $`\Delta t_{ads}`$ = 0.01 s at the design cell and 0.05 s elsewhere. The Monte Carlo reference follows question 5.
- R3: per flow node, $`y_{feed}`$ is bisected for the lowest feed at which $`R^* \ge 0.90`$ is reachable. "No recovery constraint" rests on the maximisation argument whatever R3 finds; R3 quantifies the infeasible region.
- The feed assigned to a cycle in scoring is the cycle-mean true feed, with settled plateaus as a check.
- Item 4 reads 7b's cells: $`R_E(d)`$ = (max − min of $`E_T`$ along the iso-purity curve) / $`E_T`$ at nominal $`P_I`$.

**Criteria.**
- "No energy term" stands if $`\max_d R_E(d)`$ is within the comparator of question 8. Otherwise flagged; the user chooses between energy as a reported outcome and an energy-term variant.
- The PG $`E_T`$ bar, converted to the same relative basis, is only a resolution check on $`R_E`$.
- Without a verified comparator the outcome is "range reported, no verdict".

**Needed later.** The 7b config tool (the 7a cell script reused), ER1–ER2, and the January per-draw cost estimated from 7b's timing.

*Amended 2026-12-23 (test list, `docs/plans/mpc-official-runs-tests.md` items 7b and 4, decisions 1–5 of the user):*
- R_E(d): `infeasible_in_bounds` and `stopped_M1` levels and M1-failing evaluations are not on the iso-purity curve and are excluded and counted (RD3). `lower_end_feasible` levels are excluded and counted too, and a node whose nominal level is not on the curve gets no R_E, is named, and is left out of $`\max_d`$ (decision 1 (a)).
- The cell writes the per-step energy series (Q, P, dt) at the steady cycle behind `[cell] energy_series`, so that the comparator is computed from stored output (decision 2 (a)); 7a and item 5 outputs are unchanged.
- R3, amended: one member per (flow node, $`P_I`$ level) bisects $`y_{feed}`$ with dy = the launch design's $`\sigma_y`$; the node's value is the minimum over its lines; reach monotone in y is checked on the 7b grid (decision 3 (a)). In the Method line, "$`R^* \ge 0.90`$" becomes "$`Re_{best} \ge 0.90`$", the best recorded Re among M1-passing points with Pu ≥ 0.90 (decision 4 (a)). R3 is reported with no criterion row (RD6). The Method line's "whatever R3 finds" is a logical argument (the maximisation), not a result-independent decision about R3; it is pointed out here for confirmation.
- Criteria, resolution check, amended (decision 5 (b)): "The PG $`E_T`$ bar, converted to the same relative basis, is only a resolution check on $`R_E`$" becomes: resolved iff $`R_E > 2 b_{rel} + 2 \max \lvert E_{T,step} \rvert / E_{T,nom}`$, with $`b_{rel}`$ the PG bar on the relative basis, applied at every node as a stated assumption (it was measured only at the design-feed nominal point). On the current inputs it is "not available": the kept PG report `x1_report_20261215T204625.470Z_363ff20` has no E_T bar at (100, ⅛ s) (D004, D018).
- Comparator: the user identified Pai, Prasad and Rajendran 2021 as doi 10.1021/acssuschemeng.0c08933 on 2026-12-23 (PDF in `docs/papers/`); its short-form spec `pai2021` is drafted on branch `docs/pai2021-spec`. The formula is decided once the spec is verified; until then the outcome is "range reported, no verdict".
- B1 stays in 7b and waits for the January design (RD5). The cycle-mean feed's averaging window is defined in the January plan.
- "ER1–ER2" in "Needed later" becomes ER1–ER5. `tools/frozen_path_check.jl` `SCRIPTS` is extended with the smoke configs of `iso_purity_cell`, `nominal_retune`, `omega_pulse` and `closed_loop` (RF4 (d)). Readings RD1–RD14, new files and tests RF, RY, ER and EC are as in the test list.


## 7. Open questions (real choices only, each with a recommendation)

1. **Cluster clones for three commits at once.**
   - (a) One clone per commit, `~/ccam-<sha>`, sharing the default depot, each with its own one-core precompile job and `--project` set to it. The README is amended with the MPC session, and each clone move or precompile is its own yes or no.
   - (b) One clone; this plan's arrays wait until the launch and phase A have no task pending.
   - (c) Items 6 and 7a on the Mac.

   *Recommendation:* (a). (b) serialises three sessions' work into 19–23 Dec; (c) costs several Mac days. **Decided 2026-12-16: (a).** The README amendment is agreed with the MPC session before 18 Dec (Sec. 9).
2. **Feed nodes.**
   - (a) From the launch design. 7a uses a rectangular (y, f) grid whose axes are the relation's six table values plus one node beyond each end at `margin_sigmas` × σ (8 × 8 = 64 nodes; bilinear interpolation, clamped outside). Item 6 uses the six on-relation loads plus six off-relation nodes: at loads 0.5, 0.75 and 1.0, the anti-diagonal pair ($`y \mp`$ `margin_sigmas` $`\sigma_y`$, $`f \pm`$ `margin_sigmas` $`\sigma_f`$), which gives 6b a second direction (12 nodes). All nodes are computed by the config tool from the design file: the pairs at the end loads lie slightly outside the 0.12–0.15 range in $`y_{feed}`$, and at load 1.0 one has a flow factor above 1; they are the $`\hat d`$ margin and are labelled so. Load 0.75 is not a table node: its (y, f) is the relation's linear interpolation, `load_relation` in `src/plant/feed.jl` (D020). 6b's node box is the bounding rectangle of the item 6 nodes.
   - (b) On-relation only (6 nodes for each item), with ω and the map as functions of load.

   *Recommendation:* (a). The estimator's $`\hat d`$ leaves the relation by up to the noise margin, and a linear $`\omega(y, f)`$ cannot be identified from collinear nodes. **Decided 2026-12-16: (a).**
3. **ω run design.**
   - (a) Sizes are the two excitation amplitudes per lever (`[excitation]`, what the controller moves and the training covers); the reference decision is the nominal point at every node; cap K = 100 cycles after the pulse; "resolved" if $`k_{stop} \le K/2`$.
   - (b) As (a), with sizes the large excitation amplitude and the box half-width, so that $`\Delta N_1`$ is surely above the floor.
   - (c) As (a), with the reference decision at 7a's $`u_{ss}(d)`$ per node. Item 6 then waits for C2a and runs 21–23 Dec.

   *Recommendation:* (a). The K/2 rule asks the below-floor stretch to be at least as long as the decay; K is a stated assumption that the rule checks. **Decided 2026-12-16: (a).**
4. **Map's purity target.**
   - (a) 0.90.
   - (b) 0.90 + ($`Pu_{30} - Pu_{plant}`$) at the nominal decisions from item 5 (A), read by run ID, so that the map aims at plant purity 0.90 at the nominal point.

   `map.csv` carries both column sets either way; the question is which the rung reads. *Recommendation:* (b). With (a) the baseline rung misses the constraint by the model's bias by construction. **Decided 2026-12-16: (b).**
5. **Monte Carlo evaluation reference (7b, later).**
   - (B1) The plant's own steady state per mismatch draw, at the January draws' load points.
   - (B2) The nominal plant only.

   *Recommendation:* (B1), decided now. B2 mixes the mismatch's shift of the optimum into the control loss, and a December diagnostic against the Re resolution would decide nothing. **Decided 2026-12-16: (B1).** The loss of each draw is measured against the optimum of that draw's own (mismatched) plant, as self-optimizing control defines loss against the true optimum.
6. **Item 2 sizes and thresholds.**
   - (a) ±5 % and ±10 % of each nominal value; $`s^*`$ = 0.5 (the plain "acts mainly in its own cycle"); $`f^*`$ = 2, all stated assumptions.
   - (b) Fractions of the decision box for $`t_{ads}`$ and $`P_I`$, percentages for the rest, with $`s^*`$ = 0.8.

   *Recommendation:* (a). **Decided 2026-12-16: (a), provisionally.** The sizes, $`s^*`$ and $`f^*`$ may be revised until item 2's first run, and not after it: criteria are fixed before the runs they judge.
7. **Item 3 plants, timing and resolution.**
   - (a) Nominal plus `severe1`; re-planning timing, falling back to τ = 0 by the sizing rule of Sec. 6.3; $`\delta_{res}`$ = max(2 × the standard deviation of paired differences across seeds, the repeat-pair difference), used for K2 too.
   - (b) Nominal plant only, τ = 0.

   *Recommendation:* (a). **Decided 2026-12-16: (a).**
8. **Item 4 comparator.**
   - (a) The variation of $`E_T`$ along the same iso-purity curve under Pai, Prasad and Rajendran 2021's pressure-dependent pump efficiency. A short-form spec is drafted now and verified when the user can; until then the outcome is "range reported, no verdict".
   - (b) A stated relative threshold, chosen now.

   *Recommendation:* (a). It tests the argument actually made (setup-todo, "No energy term"). **Decided 2026-12-16: (a).**

## 8. Recorded, not asked

- Steady state at a changed feed: the route, deviation entry and tests of Sec. 2.2; D012's impact column revised to cite the diagnostic pair.
- Point read from `tools/mpc_nominal_point.toml`; the plant is not re-chosen by the PG report; the PG flag goes to X1 question 11 (b).
- Layout rule of Sec. 2.3: all ω estimators on the interface, with $`R_0`$ replaced by the reference run's own per-cycle Re; held runs on the interface, not Newton.
- Floor from T*/1e-8 pairs (D016 construction), three runs per node; floor members reuse the T* Newton start and warm-up bitwise and run at 1e-8 from cycle 1 (OM6 checks the state before cycle 1); the C2 bound as the worst-case sum of floors; usability from $`\varphi_N`$ and INV-6. *Amended 2026-12-16 (omega derivation, Open questions 1 (a)):* the usability margin is the two-run bound $`B_{\Delta N}`$ (OD-10); see Sec. 3.6.
- Held settling tested against $`2\varphi_r`$; $`u_n`$ from the floors that enter $`w_{sus}`$, per case $`(2\varphi_r + |w_{sus}|\varphi_N)/|\Delta N_1|`$, maximum over the node's cases (the first of the two options the review offered; a pooled value was the other), derived in `docs/derivations/omega.md`, not the C2 bound. *Amended 2026-12-16 (omega derivation, Open questions 7 (b), 8 (b)):* $`u_c`$ is the exact worst case (OD-27), $`(2\varphi_r + |w_{sus}|\varphi_N)/(|\Delta N_1| - \varphi_N)`$, and the margin of $`\omega_n`$ in 6b and 6c is $`u_{\omega,n}`$ (OD-32); see Sec. 3.6.
- `omega_pulse.jl` takes its Newton start from `mpc_training.jl`'s call (OM7); C1's memory and walltime from one Mac member (floor kind, lowest-flow node) before the manifest is fixed.
- 6c repeats the 20-run set, with its own floor runs and C1, per compared node and plant.
- Item 6 off-relation node at load 0.75 from the relation's interpolation (`load_relation`, `src/plant/feed.jl`), the first of the review's options (the other was table load 0.7 or 0.8); end-load pairs slightly outside 0.12–0.15, labelled as the $`\hat d`$ margin.
- Per-node pooling of both levers by least squares through the origin; lever disagreement reported under C3; 6b by leave-one-node-out; 6c at N = 30 at every node and on `mild1`, `severe1` at the nominal node.
- ω's derivation in its own file, verified Thu 17, apart from `plant-interface.md` part 2 (MPC session; parent question 22 to the user now).
- 7a: 9 $`P_I`$ levels, $`\Delta t_{ads}`$ = 0.01 s, tie rule nearest the nominal decision, the highest-Pu point when unreachable, M6 monotonicity check; "S1" in M4 renamed the iso-purity grid optimum.
- Closed loop's nominal point: the harness's NOMAD steady-state optimum (decision of 2026-12-14); 7a's design cell is its cross-check. *Corrected 2026-12-27 (the MPC session's reply of 2026-12-26):* the closed loop's nominal point is the official retune point: `t_ads_s` of `tools/mpc_nominal_point.toml` at the row's $`P_I`$. The January configs (W38's generator) take it through the launch design `tools/mpc_training_design_launch.toml` for the fixed-nominal rung, the MPC's first-cycle plan and NOMAD's start, and the centre of the decision box (harness plan Sec. 4, W28 item 1, decided 2026-12-18: "the official nominal point of `tools/mpc_nominal_point.toml`"). The harness's NOMAD steady-state optimum at the design feed (harness plan Sec. 2.3) was never computed, and no January config reads it. M4 still compares the iso-purity grid optimum with that NOMAD optimum, not with the retune point: it is not evaluated for the January configs and is evaluated, as an a posteriori cross-check of the map's construction, once W30's steady-state optimum exists. It cannot change the January results, since the MPC re-optimises every decision inside the box and its start affects only the excluded warm-up cycles (MPC session's reply of 2026-12-26).
- Item 5: (A)–(C) at 1, ½, ¼ s; gains by central differences at the small excitation amplitudes; (D) in W19. A sign difference counts only when both gains exceed their resolution (the central/one-sided spread), else "sign unresolved". (B) by `iso_purity_cell.jl` with the decision box as bounds (the first of the review's options; the other was writing the box into retune configs and treating "no bracket" as outcome (ii)).
- Item 5 (A) starts Thu 17, before the user's 19–23 Dec window, as a scheduling choice: PR 1's config tool reads its run ID for question 4 (b). It goes through its own PR 0, merged with a merge commit, and runs from that commit; if it is late, the 4 (b) target is "pending" and PR 1 does not wait. (B), (C) stay in the window.
- Item 7b (the plant evaluation reference) runs later, with item 4, because no css-route plant solve goes to the cluster 19–23 Dec.
- Iso-purity cells bisect both purity targets in one chain (IP7); C2 split into C2a (cells, N = 30 diagnostic pair) and C2b (6c at N = 30), each with its own walltime; array sizes cited from the manifests' projections, not worked out here.
- Every contradiction follows the setup-todo rule (official result wins), put to the user as yes or no with its cost; no "whatever the result".
- Item 1: 0.07 bar reused on the frozen-path evidence, 0.02 bar rerun on the Mac; the ⅟₆₄ s rule; F18's band beside atol/3; Ward and Pini beside each row.
- Item 2: one-cycle effects for $`t_{ads}`$ and $`P_I`$ only; $`P_H`$ molar basis through the override (A) and `FeedInput` (B); D011's anchored measurement deferred.
- Item 3: rivals are the objective forms only; $`c_1`$ at the official ω; an "inconclusive" outcome; L from item 6; settledness from NOMAD's minimum mesh.
- Monte Carlo scoring feed: the cycle-mean true feed, with settled plateaus as a check.
- Memory and walltime rules of Sec. 4; no css-route plant solve on the cluster 19–23 Dec.
- Three PRs: PR 0 (item 5 (A) level file and configs) Thu 17, PR 1 (run code) Fri 18, PR 2 (reports) Tue 22 as a merge yes or no.
- Smoke tests in one process at tiny N; fast tier timed in PR 1, nothing cut.
- Cut order if time runs short: C1, then C2a, then C2b; within C1, the `mild1`/`severe1` members last.

## 9. Dependencies on the MPC session

- Agree before 18 Dec: the clone arrangement (question 1) and the README amendment; launch priority; the `omega.toml` and `map.csv` formats; the order of commits.
  - **Agreed with the MPC training session on 2026-12-16.**
    - `~/ccam` stays the MPC training clone, moved only by that session.
    - New arrays use `~/ccam-<short sha>` at a clean origin/main commit, each with its own one-core precompile job; the build and test rule applies per clone.
    - Each clone move or precompile is its own yes or no to the user.
    - Because the depot is shared, a precompile job never runs while another clone's tasks are starting.
    - The README amendment goes in PR 1, for that session to check. It also documents the sized-manifest step of the MPC plan Sec. 2.13: the report's manifest is copied unchanged into `experiments/configs/cluster/<set stem>_sized.toml`, checked by SHA-256, and committed before submission.
    - Priority: launch, then C1, C2a, C2b.
    - Formats: sent with PR 1 on Fri 18.
- 7a's M4 needs W30 (PR A) and the harness's statement of which model the NOMAD steady-state optimum uses.
- Item 5 (D) is W19's nominal subset.
- Item 3 needs PR A, PR B, W21b's kept run, and phase B's CP1–CP4 and CP6.
- The January config tool reads `omega.toml` (constant or coefficients) and `map.csv` (with `map_lookup`). The January Monte Carlo design plan does not set ω.

## 10. Output formats for the MPC session (agreed with the MPC session 2026-12-16)

Written once per report run by the reports of PR 2 into their run directories. The January config tool snapshots each into a tracked copy recording the source run ID and the source file's SHA-256, as `tools/mpc_nominal_point.toml` does. Units SI; numbers in full precision; nothing in either file is typed by hand.

**`omega.toml`** (`experiments/omega_report.jl`):

```toml
report_run = "<run ID of the report>"
form = "constant"              # or "linear" (rule 6b)
omega = 0.0                    # 1; the official value when form = "constant", else absent
source_batches = ["…"]         # array check directories of C1 and C2b read by the report

[linear]                       # only when form = "linear": omega(d) = a0 + a_y y_feed + a_f flow_factor
a0 = 0.0
a_y = 0.0
a_f = 0.0
y_feed_range = [0.0, 0.0]      # the node box of 6b; d is clamped to it before evaluation
flow_factor_range = [0.0, 0.0]

[rule_6b]
rmse_loo_constant = 0.0
rmse_loo_linear = 0.0
median_u_n = 0.0
usable_nodes = 0               # fewer than five: form = "constant", labelled
label = ""                     # e.g. "fewer than five usable nodes"

[check_6c]
consistent = true              # |omega_check − omega_n| ≤ u_n at every compared node; reported only

[[nodes]]                      # one per item 6 node
label = "…"
y_feed = 0.0
flow_factor = 0.0
omega_n = 0.0                  # absent if the node has no usable case
u_n = 0.0
usable_cases = 0
excluded_cases = 0
```

**`map.csv`** (`experiments/iso_purity_report.jl`), one row per 7a node, ordered by `y_feed` then `flow_factor`; header comment lines, each starting with `#`, name the report run and the C2a batch (read with `CSV.File(…; comment = "#")`):
- `node`, `y_feed` (1), `flow_factor` (1);
- for each purity target `t1` (0.90) and `t2` (0.90 plus item 5 (A)'s bias, question 4 (b); the column set the baseline rung reads): `Pu_target_<t>` (1), `t_ads_<t>_s`, `P_I_<t>_Pa`, `Re_<t>`, `Pu_<t>` (1), `Re_resolution_<t>` (1, M2), and the flags `unreachable_<t>` (no feasible point: the highest-Pu point is given), `on_bound_<t>` (M5), `jump_<t>` (M3) and `non_monotone_<t>` (M6), each `true` or `false`;
- `t2_pending` (`true` or `false`): if the `t2` target was "pending" at generation (Sec. 5), it is `true` and every `t2` column is empty, so that each column keeps one type.

`map_lookup(map, y_feed, flow_factor; target = "t2")` (PR 2) returns `(; t_ads, P_I, clamped)`: $`t_{ads}`$ (s) and $`P_I`$ (Pa) by bilinear interpolation over the rectangular node grid, each coordinate clamped to the grid outside it (Sec. 3.7), and `clamped`, `true` if either coordinate was clamped (the harness records it per decision). For a pending target it throws an `ArgumentError`. A flagged node's values are interpolated as they are; the flags are for the review of Sec. 3.7 M3, M6.

*Amended 2026-12-20 (PR 2; agreed with the MPC session the same day):* the formats as the reports write them, against which the January config tool and the harness's `map_lookup` callers are tested.
- `map.csv`: (a) `Re_resolution_<t>` may be empty at a node whose chosen point has no resolution (`lower_end_feasible` or unreachable), stated in a comment line of the file; nothing on the consumer side reads it. (b) A node with no recorded evaluation passing M1 has every `<t>` field empty except `Pu_target_<t>`; `read_uss_map` refuses such a map, naming each such node (label, y_feed, flow_factor) and the target, so that the refusal goes to the user as it stands.
- `omega.toml`: (1) `form = "none"`, with no `omega` and no `[linear]`, when no node has an admitted case; `report_run` and `source_batches` are always present. The January config tool refuses it, naming the report run: an ω for January is then the user's decision, with no default. (2) `[nodes] u_n` carries the primed u_n', the largest per-case margin u_c' = u_c + τ_c over the node's admitted cases (`docs/derivations/omega.md` OD-42), absent, as `omega_n` is, for a node with no admitted case. (3) `[nodes] usable_cases` counts the admitted cases A_n' (OD-43); `excluded_cases` the rest of the node's 8. (4) `[rule_6b] median_u_n` is the median over the usable nodes of u'_ω,n = u_ω,n + t_n, the margin of rule 6b (OD-45); absent when no node is usable. (5) `rmse_loo_constant` and `rmse_loo_linear` are absent with fewer than five usable nodes; `rmse_loo_linear` is absent when a fold is collinear. (6) `[check_6c] consistent` tests |ω_check − ω_n| ≤ u'_ω,n + u'_ω,check (OD-46) at every compared pair; the table is empty, with no `consistent`, when no pair was compared. The keys the January tool reads keep the names and meanings above: `report_run`, `form`, `omega`, `[linear]` (`a0`, `a_y`, `a_f`, `y_feed_range`, `flow_factor_range`) and `source_batches`; it copies the rest into its snapshot unchanged, with its SHA-256.
