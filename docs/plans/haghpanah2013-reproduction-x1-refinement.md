# W7 / W8b: refinement analysis of X1

Status: approved 2026-12-10 (questions 1–5 answered; test list approved with the flag factor 10 of EB5b, and EB34's inputs typed from celik2008 Sec. 11). Steps 1–2 of `implement-from-spec`: scope, then plan. No code is written until it is approved. Questions are put one at a time; each answer is recorded under its question.

Sources read:
- `docs/specs/celik2008.md` and `docs/specs/eca2019.md`, both with status verified. Every item used below has a signed "Resolved by" or "Verified" cell.
- `test/reference/celik2008.toml` on origin/main (#30), with V9 marked `excluded`.
- The X1 plan on `docs/x1-method-gaps` (M22, M31–M34).
- `experiments/x1_report.jl` and `experiments/configs/x1_report.toml` (W8a, as on main).
- `.claude/rules/*`.

## 1. Scope: the spec items used

| Item | Where verified | Use |
|---|---|---|
| Refinement factors and differences, $`h_1<h_2<h_3`$, $`r_{21}`$, $`r_{32}`$, $`\varepsilon_{21}`$, $`\varepsilon_{32}`$ | celik2008 Sec. 5.3 | every triple |
| Apparent order, Eqs. (3a)–(3c); fixed point per U2 (start from q = 0; stop at $`\lvert p_{k+1}-p_k\rvert \le 10^{-12}\lvert p_k\rvert`$; error after 100 iterations) | celik2008 Secs. 5.4–5.6, 9.1, U2 | order |
| Eq. (7) for a non-constant ratio, solved with celik2008's U2 rule | eca2019 Sec. 5.7, U1 | the same order as Celik's on monotone data (checked in EB1b) |
| Extrapolated value, Eq. (4); $`e_a^{21}`$, $`e_{ext}^{21}`$, $`\mathrm{GCI}_{fine}^{21}`$, Eqs. (5)–(7), reading A1 | celik2008 Secs. 5.7–5.10, A1 | limit, relative errors (EB34) |
| Error of any data point, $`e_d(\phi_k) = \phi_k - \phi_o`$ | eca2019 Eq. (4); Sec. 5.6 ("estimate the discretization error for any of the three data points") | error per level (Q1) |
| Oscillatory convergence, s = −1, reported as oscillatory | celik2008 Eq. (3c); eca2019 U2 (a) | classification |
| "Very close to zero": within the solver part of the noise floor gives "not determined, within noise" | celik2008 U1 | classification (Q3) |
| Observed order, not formal, in the limit | eca2019 A1 (a) | order used, with M33's cap |
| Two-variable (IR) estimate: two triples sharing $`(h_1,\tau_1)`$; $`\phi_{ox}`$ from the time study, $`\phi_{ot}`$ from the grid study; Eq. (10) signed for $`\phi_o`$; the bar sums magnitudes, including $`\lvert e_{it}\rvert`$; estimates, not exact values | eca2019 Eqs. (4), (8)–(10), A2 (b), U3 (a), U4, U5 (b), Sec. 5.12 | combined error, corners |
| Iteration-error estimate on plain cycles: Eqs. (A1)–(A3) with A4 (b), A5 (a), U5 (b) (each λ capped at 2 before averaging), U6 (a) (magnitude), U7 (a) (as printed) | celik2008 Secs. 5.11–5.13; M31 | distance to the cyclic steady state, noise floor (iii) |
| Iteration error at least ten times smaller than the discretisation error, as $`\lvert\delta_{iter}\rvert/\lvert\phi_1\rvert`$ against $`e_{ext}^{21}`$ on the finest grid, for both iteration errors | celik2008 Sec. 8.1, U3 | diagnostic check |
| Step measure $`\tau = \sum\Delta t_i^2/\sum\Delta t_i`$ | X1 plan M32 (project choice) | time sequences |
| No asymptotic-range threshold; order capped at the formal order 1 | X1 plan M33 (project choice; formal order from plan Sec. 2.1, celik2008 Sec. 4 row 3) | classification |
| Points near a front classified like any other observable | X1 plan M34 | W8b diagnostics |
| Cell size $`h = L/N`$ | eca2019 $`h_i`$ "the typical cell size"; X1's grids are uniform (eca2019 Sec. 2, M1 dropped) | space sequences; only ratios enter |

## 2. Stop-and-ask items

These need a decision before W7. Each is put one at a time, with a recommendation.

- **Q1. Which error estimate the one-third check uses, and the error at levels outside the fine triple.** Decision 1 compares an absolute error with atol/3 (EB6), but Celik's estimates are relative.
  - (a) $`\lvert e_d(\phi_k)\rvert = \lvert\phi_k - \phi_o\rvert`$, with $`\phi_o`$ from Eq. (4) on the fine triple at the order used (capped per M33). It applies at every level, including the coarsest (N = 50), which lies outside the fine triple. eca2019 speaks of "any of the three data points", so extending it to a fourth level is an extension to state. $`\mathrm{GCI}_{fine}^{21}`$ is written beside it as a diagnostic.
  - (b) Celik's GCI in absolute form, $`1.25\lvert\varepsilon_{21}\rvert/(r_{21}^{p}-1)`$. It exists only at the finest level, so it can't serve the coarser pairs A4 needs.
  - *Recommendation:* (a). Log the fourth-level extension with the deviations.
  - **Answer (2026-12-10): (a).**
- **Q2. What "diverging" means.** M33 lists diverging as one of the reasons "the verified specs give" for an unresolved sequence, but neither spec defines it. With the outer absolute value of Celik's Eq. (3a), a sequence whose differences grow under refinement still gets a positive p and a limit.
  - (a) Diverging when s = +1 and $`\lvert\varepsilon_{21}\rvert \ge \lvert\varepsilon_{32}\rvert`$, that is, the change does not shrink towards the fine end.
  - (b) No diverging class, Celik as printed.
  - *Recommendation:* (a), as a project rule logged with the cap. M33's wording is corrected to say this one is not from the specs.
  - **Answer (2026-12-10): (a).** *Generalised the same day (raised by spec-verifier):* with unequal ratios the rule is $`\lvert\varepsilon_{32}/\varepsilon_{21}\rvert \le \ln r_{32}/\ln r_{21}`$ (for s = +1, eca2019 Eq. (7) then has no positive order); with a constant ratio it is the rule above. Test: EB4, unequal-ratio case.
- **Q3. Which solver noise floor applies under U1 to sequences with no FP run of their own.** Solver parts are measured only at the five FP settings: breakthrough (800, ⅛ s); plain (400, ⅛ s) base; Newton (400, ⅛ s) base and at 0.07 bar; Newton (30, 1 s) base. Sequences without one: BT200, CV, C30's plain levels, TR at 0.02 and 0.1 bar.
  - (a) Each sequence takes the solver part of the FP setting of the same kind, route and point:
    - breakthrough → (800, ⅛ s);
    - base plain → plain (400, ⅛ s);
    - base Newton → Newton (400, ⅛ s);
    - Table 6 → Newton (400, ⅛ s) at 0.07 bar;
    - N = 30 → (30, 1 s).
    TR and BT200 are labelled "borrowed".
  - (b) The largest solver part over the FP settings of the same kind.
  - *Recommendation:* (a).
  - **Answer (2026-12-10): (a)**, with the report flagging any sequence whose differences fall within a few times the borrowed floor; for a flagged sequence the missing 1e-8 run is made afterwards (option (c): TR at 0.02 and 0.1 bar, BT200).
- **Q4. Details of item 7, the distance to the cyclic steady state.**
  - How many cycles $`\lambda_{ave}`$ averages over. U5 decided only the cap, and spec Sec. 8.3 lists the number as not given. Recommended: the config's `[noise_floor] last_cycles` (5), with n + 1 = the last cycle.
  - V6 profiles are kept only at cycle 500 and at the D001 cycle (`profile_every = 500`). There are no consecutive per-cycle values, so (A1)–(A3) cannot be evaluated for V6. Recommended: part (iii) for V6 stays a lower bound, labelled as such, and no rerun.
  - (A1)–(A3) are evaluated at cycle 500 only. The D001 offset is measured separately, as now.
  - **Answer (2026-12-10):** (i) $`\lambda_{ave}`$ over the last 5 cycles ending at cycle 500 (`[noise_floor] last_cycles`). (ii) V6: where the same setting was run on both routes (at least FP's (400, ⅛ s) base case), the distance to the cyclic steady state is the measured route difference, plain cycle 500 against the Newton steady state (noise floor part (ii)); elsewhere part (iii) is a lower bound, labelled. For scalar observables with both routes, the report writes the (A1)–(A3) estimate beside the route difference, as a check of the estimate where $`\lambda`$ may be close to 1. (iii) (A1)–(A3) at cycle 500 only; for entries read at the D001 cycle (V7, V8, V11 on the plain route) the report gives the D001 offset plus $`\lvert\delta_{iter}\rvert`$ at cycle 500.
- **Q5. Which steps M32's "from the run's step lengths" means.** `steps.csv` already computes $`\tau`$ from the **scheduled** steps (`Mocca.cycle_schedule`) over the whole cycle or the whole breakthrough. Realised ministep lengths are not stored; they equal the schedule when there are no cuts, and `cuts.csv` flags levels with cuts. Recommended: the scheduled steps, over the whole schedule rather than up to each observable's read time, with M32 reworded to say so. Levels with cuts are flagged, as default 4 already does.
  - **Answer (2026-12-10), refined:** breakthroughs take $`\tau`$ from their actual steps, the time differences of `exit.csv` (one row per accepted ministep, cuts included). Cycles take $`\tau`$ from the scheduled steps, exact where `cuts.csv` shows no extra ministeps; where a cycle has k > 0 extra ministeps, the report writes the interval $`\tau_{sched} - k\,\Delta t_{max}^2/T < \tau_{actual} \le \tau_{sched}`$ (a cut replaces one step by shorter pieces, lowering $`\sum\Delta t_i^2`$ by less than $`\Delta t_{max}^2`$ per extra ministep), flags the level and computes the observed order at both ends of the interval. A Newton run on frozen steps (the fallback) is flagged the same way. Window: the whole cycle or the whole breakthrough. M32 is reworded to say this.
- **Minor.** EB34's inputs ($`N_k`$, $`\phi_k`$) are in the spec (Sec. 11.1–11.3), not in `celik2008.toml`. The test would type them in from the spec, citing it. Alternatively you add them to the reference file; that is your call, because `test/reference/` is yours.

### W8b questions (raised while mapping the report, 2026-12-10)

- **W8b Q1. Which sequences combine into the two-variable error** (eca2019 U3 (a): a shared finest point). (a) A config table `[[combined]]` naming each pair: CN_plain + CT_plain, CN_newton + CT_newton, TN + TT at (400, ⅛ s); BN + BT at (800, ⅛ s), with BN's grid study on its triple ending at 800 (200, 400, 800) and its 1600 level in its own row of `refinement.csv` only; TR, C30 and BT200 one-variable only. (b) Infer the pairs from shared runs. *Recommendation:* (a). **Answer (2026-12-10): (a).**

**CTF fine-time report integration (2026-12-12).** The CTF runs at N = 400 and max_dt = 1/16, 1/32 s extend the one-variable time refinement below 1/8 s. The report uses three separate sequences—plain/base (`CTF_plain`), Newton/base (`CTF_newton`), and Newton/Table 6 at 0.07 bar (`TTF`)—each beginning with its existing 1/8 s run. They are not added to `[[combined]]`: no matching N sequence exists at these finer time steps, so the shared point for the approved two-variable pairs remains (400, 1/8 s). The run IDs and sequence memberships are recorded in `experiments/configs/x1_report.toml`; the CTF batch is `batch_batch_20261211T190508.535Z_5a6b325`.

- **W8b Q2. Which pairs `targets.csv` lists.** (a) Every (N, `max_dt`) of the paired sequences' levels (4 × 4), with the error of Eq. (4) (`pair_error`), each row saying whether the pair was run, whether it lies outside either fine triple (D015), and, where a corner run exists, its measured value against the prediction. (b) Only the pairs on the two sequences and the corner runs. *Recommendation:* (a). **Answer (2026-12-10): (a).**
- **W8b Q3. Which route serves the base-case cycle entries in `targets.csv`.** (a) Both routes, as separate rows: the Newton row with the solver part as its iterative error, the plain row with the solver part plus the distance to the cyclic steady state (the route difference); entries read at the D001 cycle on the plain route are never extrapolated themselves and take the Newton sequences' error plus the D001 offset plus $`\lvert\delta_{iter}\rvert`$ at cycle 500 (question 4 (iii)). (b) Newton only. (c) Plain for the cycle-500 entries, Newton for the rest. *Recommendation:* (a). **Answer (2026-12-10): (a).**
- **W8b Q4. The iterative error $`e_{it}`$ of the bar** (eca2019 U4). Newton route: the solver part (T* against $`10^{-8}`$, own or borrowed). Plain route: the solver part plus the distance to the cyclic steady state, the route difference where a Newton twin exists (question 3). Open case, plain sequences without a twin (C30): (a) $`\lvert\delta_{iter}\rvert`$ at cycle 500 as that distance, labelled as the estimate; (b) left out of the bar, reported as a lower bound in its own column. *Recommendation:* (a). **Answer (2026-12-10): (a).**
- **W8b Q5. How a sequence names its solver noise** (W7 question 3 (a)). (a) A key `noise_set` in each `[[sequences]]` table naming a `[[tolerance_sets]]` entry; the floor is labelled "borrowed", with its source, when that set's T* run is not a member of the sequence. Mapping: BN, BT, BT200 → breakthrough (800, ⅛ s); CN_plain, CT_plain, C30 → plain (400, ⅛ s); CN_newton, CT_newton → Newton (400, ⅛ s) base; TN, TT, TR at 0.02 and 0.1 bar → Newton (400, ⅛ s) at 0.07 bar. (b) Inferred in code. *Recommendation:* (a). **Answer (2026-12-10): (a)**, with C30 → plain (400, ⅛ s) (same kind and route; borrowed across N and step; if flagged, a 1e-8 plain run at N = 30 follows). *Amended 2026-12-10:* the 1e-8 plain run at N = 30, ⅛ s was made at once (PR #35, `experiments/configs/x1_floor/`), so C30 has its own floor.
- **W8b Q6. `bed_end.csv`.** Only runs made after merge B have `bed_end_flows.csv`. (a) Summarise every listed run that has it; variant (b) refined on TR only, the base case "not measured". (b) As (a), and rerun CN_newton (N = 50, 100, 200 at ⅛ s; N = 400 is the FP Newton run, rerun with the residual record) on the merge-B code, so that variant (b) is refined in the base case. *Recommendation:* (b). **Answer (2026-12-10): (b).**
- **W8b Q7. Which TR runs the report uses.** (a) Switch TR_pl0.02bar and TR_pl0.1bar to the 9 Dec reruns (`batch_x1_tr_20261209T154615.929Z_bb7da09`), IDs read from its `batch.toml` by script; W8b compares the files they share with the 7–8 Dec runs byte for byte and reports any difference. (b) Keep the 7–8 Dec runs for refinement, the 9 Dec ones for `bed_end.csv` only. *Recommendation:* (a). **Answer (2026-12-10): (a).**

## 3. Spec item → code (`src/refinement.jl`, generic; every function carries `Ref:`, SI units in the docstring, generic number types)

| Function | Implements |
|---|---|
| `refinement_ratios(h1, h2, h3) -> (r21, r32)`, and `differences(φ1, φ2, φ3) -> (ε21, ε32)` | celik2008 Sec. 5.3 |
| `apparent_order(h1, h2, h3, φ1, φ2, φ3) -> (p, s)` | celik2008 Eqs. (3a)–(3c), U2; eca2019 Eq. (7), U1 |
| `extrapolated_value(r21, p, φ1, φ2) -> Real` | celik2008 Eq. (4) |
| `approximate_relative_error`, `extrapolated_relative_error`, `gci_fine` | celik2008 Eqs. (5), (6) (A1), (7) |
| `discretisation_error(φk, φo) -> Real` | eca2019 Eq. (4) and Sec. 5.6 (Q1) |
| `classify_sequence(h, φ, noise; formal_order) -> NamedTuple`: class (`resolved`, `oscillatory`, `within_noise`, `diverging`), p on both triples, p used, capped flag, φ_o, $`e_d`$ per level, GCI | celik2008 U1, Eq. (3c); eca2019 U2, A1; M33; Q2 |
| `step_measure(Δt) -> Real`; `step_measure_bounds(Δt_sched, k, Δt_max) -> (lower, upper)` for a cycle with k extra ministeps | M32 (project choice; deviation); Q5 |
| `two_variable_error(space, time) -> NamedTuple`: $`\phi_{ox}`$, $`\phi_{ot}`$, signed $`e_d`$ of Eq. (10), $`\phi_o`$; bar = sum of magnitudes; Eq. (4) at an off-sequence pair as space error at $`h_k`$ plus time error at $`\tau_j`$ | eca2019 Eqs. (4), (8)–(10), A2 (b), U3 (a), U4 |
| `numerical_error_bar(e_x, e_t, e_it) -> Real` | eca2019 Sec. 5.12, U4, U5 (b) |
| `iteration_error(φ_cycles, window) -> NamedTuple` (λ per cycle capped at 2, λ_ave, ε_iter, δ_iter) | celik2008 Eqs. (A1)–(A3), A4 (b), A5 (a), U5 (b), U6 (a), U7 (a); M31 |
| `iteration_error_small(δ_iter, φ1, e_ext21) -> Bool` | celik2008 Sec. 8.1, U3 |
| `one_third_check(errors, atol; offset, bound)` | decision 1; plan Sec. 2.7 (project rule, no `Ref:` to a paper) |

**W8b, in `experiments/x1_report.jl`:**
- `refinement.csv`: per sequence and observable, the levels, h or τ, values, $`p_{coarse}`$, $`p_{fine}`$, p used, capped, class, φ_o, $`e_d`$ per level, GCI, noise used and where it was borrowed from.
- `targets.csv`, `corners.csv`: the combined error by eca2019 IR (Sec. 2.5, now covered), and the corner residual (measured value against φ_o plus the summed errors), with no threshold.
- `noise_floor.csv` part (iii): λ_ave (ρ) and δ_iter, replacing the lower-bound note where Q4 allows. *As implemented (2026-12-10):* a new `css_distance.csv` holds them per plain run and performance observable (λ of the last `last_cycles` changes, λ_ave, ε_iter, δ_iter at the last cycle, the Newton twin and its route difference); `noise_floor.csv` keeps its raw rows and their lower-bound note, since they remain per-cycle changes. V6 profiles have no per-cycle values: their distance is the route difference where a twin exists (Q4 (ii)), else not measured.
- `iterative_error_check.csv`: the U3 rule per observable.
- `bed_end.csv`: the D008/D009 summaries (M30: variant (b) as an observable). *As implemented:* every row of every listed run's `bed_end_flows.csv`, with variant (b) minus the paper's; variant (b) minus the paper's, per step and device, is refined in `refinement.csv` (ids `bed_end_b:<component>:<step>:<device>`) over every sequence whose runs all have the file, including `[[bed_end_sequences]]` (CN_newton's merge-B reruns, W8b question 6).
- `replaced_runs.csv` (W8b question 7): the files the old and new TR runs both hold, byte for byte.
- `x1_report.toml` gains `[refinement]` (`formal_order = 1`, `flag_factor = 10`), `noise_set` per sequence (Q3; W8b question 5), `[[combined]]` (W8b question 1), `[[bed_end_sequences]]` and `[[replaced_runs]]`; a tolerance set `FP_plain_n30` for C30.
- Details fixed by the implementation: `targets.csv` lists the pairs at levels where the entry is read (a near-feed profile point needs N ≥ its `min_ncells`); pairs are ordered for the one-third check by N/`max_dt`, then N; a part of the bar that was not measured leaves it a lower bound, marked incomplete and out of the one-third check (placeholder P1 below); an entry read at the D001 cycle has a `newton` row and a `plain` row, the latter adding the D001 offset and |δ_iter| of the plain twin (W8b question 3); fixed-N entries include the CSS part, borrow a time error where they have no time sequence at their N and get a smallest pair (F4); `refinement.csv` writes each level's lower τ and cut flag, the bracket of the fine order over the cut levels at either end of their τ interval (`p_fine_tau_min`, `p_fine_tau_max`, `class_tau_bracket`; open decision 21), and the slope, front distance and near-front flag as diagnostics; fixed-N entries get rows per route on which they are read, their run at each level matched by route settings and tolerances as `find_pair_run`; the run at a pair of a combination is looked for among the combination's own levels first, then among all runs (two sequences may hold runs with the same settings); an entry read at the D001 cycle on a plain combination or sequence is never extrapolated (W8b question 3): one row with a note in `targets.csv`, no prediction in `corners.csv`, and in `refinement.csv` its classification only; a solver floor is taken only where the two runs' step patterns are the same (as W8a's noise floor part (i)), else U1 is not applied and the row says so; without a measured floor (for example the bed-end observables, whose tolerance sets predate merge B) the classification runs with no noise floor, noted.

### Open for decision (raised by spec-verifier on W8b, 2026-12-10; items 17–20 added from spec-verifier's own list)

Each item is current behaviour, kept until the user decides; one at a time.

**Placeholders (not to be read as decided):**
- **P1 (F1/F3). Bar parts not measured.** A target row whose D001 offset, |δ_iter|, solver floor or distance to the cyclic steady state was not measured (including a Newton level read at a converged fallback cycle, D010, named `css (fallback cycle)`; a pair, with or without a run, whose limit and errors rest on a fine-triple level of the space or time study read at a converged fallback cycle, named `css (fallback level in fine triple)`, likewise for a fixed-N row's time source; and, on the plain route, a route difference to a Newton twin read at a fallback cycle, which is not a measured CSS part, named `css (twin at fallback cycle)`) writes the sum of the measured parts as a lower bound, names the missing parts in `missing_parts`, sets `within_atol_over_3 = "incomplete"` (never true) and is left out of the one-third check. The earlier fill, the largest distance over the combination's runs, is removed; it is one option to put. **Decided 2026-12-11: kept as it is (option (a) of those put: keep; fill every missing part with the largest measured in the combination; fill the solver part only).** Incomplete rows are never passes; decision 1 chooses among complete bars, and a needed pair that is incomplete gets the missing part measured by a short run rather than filled.
- **P2 (F7). The CSS part of the U3 check where a Newton twin exists.** `iterative_error_check.csv` writes both the route difference and Eq. (A3)'s |δ_iter|; the verdict is on Eq. (A3)'s δ_iter only. **Decided 2026-12-11: (b)** (options put: (a) the verdict on Eq. (A3) as U3 resolves it; (b) on the measured route difference where a twin exists, Eq. (A3) only without one; (c) both must pass). Evidence: in `x1_report_20261211T101401.527Z_f2dc74e`, Eq. (A3)'s δ_iter is 88–92 times the route difference in all 28 cases with both, about 1/(1 − λ) with λ ≈ 0.989. A departure from celik2008 U3 as resolved, logged in `docs/deviations.md`; the code change follows. The bearing of the same evidence on U7 (a) is to be revisited separately.

**Reading of the U3 solver-part failures (2026-12-11, agreed with the user).** In `x1_report_20261211T134333.731Z_6ffe030`, every row of `iterative_error_check.csv` whose solver part fails Celik's U3 rule is a point value of V2, V9 or V6 at which the extrapolated relative error e_ext is itself very small; the solver noise there (T* against 10⁻⁸) is a small fraction of the entry's atol/3 in `targets.csv` in every case. The failures therefore say that the discretisation error at those points is smaller still, not that the iteration error matters: no rerun at a tighter T* is made. The figures are read from the two files of that run (the largest ratio of solver noise to atol/3 over the failing rows), not copied here.

**Implementation choices (current behaviour):**
1. A sequence's refinement uses the usable values from its finest level down, stopping at the first level without one; fewer than three gives `missing_values`, and fewer than three levels where the entry applies gives no row. **Confirmed 2026-12-11.**
2. The solver floor's T* run is the noise set's run at the sequence's nonlinear tolerance, compared with the next tighter run of the set. **Confirmed 2026-12-11.**
3. A solver floor is taken only where the two runs' step patterns are the same (W8a part (i)); else U1 is not applied, noted. **Confirmed 2026-12-11.**
4. Without a measured floor the classification runs with no floor (U1 not applied), noted (the bed-end observables, whose tolerance sets predate merge B). **Confirmed 2026-12-11.**
5. A fixed-N entry's solver floor is read from its time source's sequence (`fixed_n_time_source`); a time sequence whose noise set is at another N gives no floor for the entry (P1 then marks the row incomplete), C30's own set FP_plain_n30 is at N = 30 and BT200's own set FP_bt_n200 (added 2026-12-11) at N = 200, so V10 at N = 30 and V9 at N = 200 have a measured floor; when borrowed, the matched limit observable's floor in the source sequence is used. **Confirmed 2026-12-11.**
6. A fixed-N entry with no time sequence at its N borrows from the limit observable read the same way (same source, kind, column, point, cycle and extract) in the nearest of BT200, C30 and the CT sequences on the same route, by |N − N_seq|, the first in config order on a tie. **Confirmed 2026-12-11.**
7. A cycle level's cut count is ministeps minus report steps of the cycle read (`timing.csv`): a plain run's last cycle; a Newton run's read cycle against the schedule's length. **Confirmed 2026-12-11.**
8. The distance of a plain run from the cyclic steady state in the bar: the route difference to its Newton twin at that pair where there is one, else |δ_iter| of Eq. (A3) at its last cycle; a pair with no run has none (P1). **Confirmed 2026-12-11, to revisit with U7** (Eq. (A3) is 88–92 times the measured distance where both exist, so the bars that use it are conservative).
9. Eq. (A3) is evaluated over the last `last_cycles` ratios ending at the last cycle, for performance observables only (profiles have no per-cycle values). **Confirmed 2026-12-11.**
10. On a Newton combination an entry read at the D001 cycle has a `plain` row whose bar adds the D001 offset and |δ_iter| to the Newton row's discretisation error and solver part. **Confirmed 2026-12-11.**
11. Pairs are ordered for the one-third check by N/`max_dt`, then N. **Confirmed 2026-12-11.**
12. `targets.csv` lists the pairs at levels where the entry is read (a near-feed profile point needs N ≥ its `min_ncells`). **Confirmed 2026-12-11.**
13. The front distance of an exit entry is the smallest |τ − τ_c|/w over the `[[front_widths]]` rows on the same column, at the sequence's finest level, from their only crossings; profile and performance entries get none; near is distance ≤ 1. **Confirmed 2026-12-11.**
14. The bed-end observables are variant (b) minus the paper's amount per step and device at each run's last bed-end cycle, refined over every sequence whose runs all have `bed_end_flows.csv`. **Confirmed 2026-12-11.**
15. A corner is predicted from the combination whose shared run is the corner's finest run; with none, the corner gets a row with a note and no prediction; a different Newton `tol` is noted. **Confirmed 2026-12-11.**
16. `replaced_runs.csv` compares every file both runs hold except `provenance.toml`, `timing.csv` and `load_timing.toml`. **Confirmed 2026-12-11.**
17. No combined error when either study of a combination is not `:resolved` (for example a time study within noise); the pairs of that entry get a note and no bar from Eq. (4) (`targets.csv`). **Confirmed 2026-12-11.**
18. τ at a pair (N, `max_dt`) is the level measure of the time sequence's run at that `max_dt` on the shared (finest) grid, not of a run at N itself (`targets.csv`, `pair_error`). **Confirmed 2026-12-11.**
19. `css_distance` (Eq. (A3) on a plain run) is not computed when any per-cycle value in its window is missing; the row then has no δ_iter. **Confirmed 2026-12-11.**
20. `replaced_runs.csv` lists only files both runs hold; a file held by one run only is not listed. **Confirmed 2026-12-11.**
21. The order at both ends of the τ intervals (W7 question 5) is bracketed over every combination of the cut levels at either end of their interval: `p_fine_tau_min`, `p_fine_tau_max`, and `class_tau_bracket` listing the classes reached where they differ from `class`; combinations whose measures do not increase from the finest level are left out, noted ("bracket over all corner combinations"). **Confirmed 2026-12-11.**
22. A corner's residual in `targets.csv` uses τ of the time sequence's run at that `max_dt` (item 18), while `corners.csv` predicts at the corner run's own τ; the two differ for breakthroughs and cut levels. Both are written, each corner row noting it. **Confirmed 2026-12-11.**
23. When two listed runs share a pair's settings, `targets.csv` takes the combination's own level run first, then the first in config order (raised by the implementation, 2026-12-10); fixed-N rows likewise take the source sequence's own level run first; this decides which run's CSS part and fallback status a pair uses. **Confirmed 2026-12-11.**
24. Cut levels do not gate or widen targets: `targets.csv` and `corners.csv` use τ at the upper end of each cut level's interval, and the combined error is gated on the class at the upper ends; `p_fine_tau_min`, `p_fine_tau_max` and `class_tau_bracket` are diagnostics only. Pairs whose time triple has a cut level carry a note. **Confirmed 2026-12-11** (in `x1_report_20261211T101401.527Z_f2dc74e` only TT has cut levels, 4 rows, none changing class at the interval ends and none in a pair's time triple).


(The spec-verifier's own list of 15 was not passed to this branch's author; the list above is the implementation's own account and should be checked against it.)

## 4. Tests (`test/refinement.jl`; fast tier; written first; each run once against the mutation)

Tolerance "round-off" means a few floating-point operations on O(1) values, justified in one comment line in the test.

| # | Test | Expected, tolerance | Source | Mutation |
|---|---|---|---|---|
| EB1 | $`f_0 + C h^p`$, p ∈ {½, 1, 2}, ratio 2, three and four levels | p, $`f_0`$; round-off | celik2008 Eqs. (3)–(4) | expected order 2 for p = 1 |
| EB1b | the same with $`r_{21} \ne r_{32}`$ (e.g. 2 and 1.5) | p and $`f_0`$ recovered; the p found satisfies eca2019 Eq. (7) line 1; round-off. If 100 iterations are reached, the error names the inputs (U2); the test constructs such a case, or states that none was found | celik2008 U2; eca2019 Eq. (7), U1 | q(p) dropped |
| EB2 (rev) | Mocca's schedule rule rebuilt in the test (4 `max_dt` levels, base stages); $`e = C\sum\Delta t_i^2`$ with constant g | p = 1, $`f_0`$; round-off, since e ∝ τ exactly when g is constant | M32 | count-mean step |
| EB2b | the same with a smooth, varying g | $`\lvert p(\tau_{(b)}) - 1\rvert`$ smaller than with `max_dt` and with the count-mean step. Comparative, no copied number | M32 | measure (b) replaced by `max_dt` |
| EB3 (rev) | (i) $`f_0 + C h^{1/2} + D h`$; (ii) $`f_0 + C h + D h^2`$, D > 0, giving p > 1 | (i) class resolved, p used = p_fine (< 1) = closed form $`\log_2(\varepsilon_{32}/\varepsilon_{21})`$, not 1; (ii) capped, p used = 1, $`\phi_o = 2\phi_1 - \phi_2`$, $`e_d(\phi_1) = \phi_2 - \phi_1`$; round-off | M33; eca2019 A1 | cap removed; formal order used in (i) |
| EB4 (rev) | oscillating differences; growing differences (s = +1, $`\lvert\varepsilon_{21}\rvert > \lvert\varepsilon_{32}\rvert`$); equal differences (boundary) | oscillatory (s = −1), no limit used; diverging (Q2: s = +1 and $`\lvert\varepsilon_{21}\rvert \ge \lvert\varepsilon_{32}\rvert`$), no limit; the boundary diverging; raw values kept; exact | celik2008 Eq. (3c); eca2019 U2; Q2 | sign test removed; `>` in place of `≥` |
| EB5 (rev) | $`\lvert\varepsilon_{21}\rvert`$ equal to the noise floor, just above it, and 0 | within noise (inclusive), resolved, within noise; Eqs. (3)–(7) not evaluated; exact | celik2008 U1 | strict < in place of ≤ |
| EB5b (new) | a sequence with no FP setting of its own | the solver floor of the FP setting of the same kind, route and point, labelled "borrowed" with its source; the flag set when the smallest difference is within the flag factor of the borrowed floor, and not set above it; exact | Q3 | own floor taken for a borrowed one; flag never set |
| EB2c (new) | (i) a breakthrough `exit.csv` with one cut step; (ii) a scheduled cycle with k extra ministeps | (i) τ from the time differences of `exit.csv`, not the schedule; (ii) `step_measure_bounds` = $`(\tau_{sched} - k\Delta t_{max}^2/T,\ \tau_{sched})`$, the τ of the cycle with one step halved inside it, and the order reported at both ends; round-off | Q5; M32 | schedule used for the breakthrough; bound without k |
| EB6 | one-third check with the Q1 measure at four pairs; a lower-bound entry; a D001 offset | smallest passing pair or the miss; exact | decision 1; Sec. 2.7 | ≤ atol in place of atol/3 |
| EB7 | fewer than three levels, unsorted or repeated h, non-finite values, h ≤ 0 | `ArgumentError` naming the value and its unit | julia-code rule | check removed |
| EB8 | `@inferred` with Float64 and a dual number | inferred; ∂φ_o/∂f_0 = 1; round-off | julia-code rule | `::Float64` |
| EB31 (rev) | $`f_0 + a h_z + b h_t`$; the same plus $`c\,h_z h_t`$ | $`\phi_{ox}`$, $`\phi_{ot}`$, $`\phi_o`$ from signed Eq. (10) = $`f_0`$; bar = sum of magnitudes; with the cross term, the corner residual at $`(h_k, \tau_j)`$ equals $`c\,(h_k - h_1)(\tau_j - \tau_1)`$ (corrected 2026-12-10 while writing the test: the two extrapolations absorb the cross term at the shared point; first listed as $`c\,h_z h_t`$); round-off | eca2019 Eqs. (8)–(10), A2, U3, U4 | RSS in place of the sum; signed sum in the bar |
| EB32 (rev) | per-cycle values $`\phi^n = \phi_\infty + A\rho^n`$, ρ ∈ {0.5, 0.95}; a series with one ratio > 2 | λ = ρ; δ_iter = $`\lvert\Delta\phi^n/(\rho-1)\rvert/\lvert\rho-1\rvert`$ as printed (U7), positive (U6); the ratio > 2 capped at 2 before averaging (U5 b); round-off | celik2008 Eqs. (A1)–(A3), U5–U7 | cap applied to λ_ave instead of each λ |
| EB35 (new) | U3 check: δ/\|φ₁\| at exactly e_ext/10, below it, and above it | passes, passes, fails | celik2008 Sec. 8.1, U3 | factor 1 in place of 10 |
| EB34 | Celik Table 1, three columns, V9 excluded; h = $`N^{-1/2}`$ by Eq. (2) (r only, A3) | each value within the reference file's atol, read from `celik2008.toml` | celik2008 Sec. 11; reference file | $`r_{32}`$ in place of $`r_{21}`$ in Eq. (4) |
| EB24 (rev) | W8b on synthetic run directories (EB1 forms, one corner, one fixed-N entry, one capped sequence, one oscillatory, one plain run with geometric cycle changes and a Newton twin, one entry read at the D001 cycle) | `refinement.csv`, `targets.csv`, `corners.csv`, `noise_floor.csv` (iii) and `iterative_error_check.csv` equal the closed forms; no space error in the fixed-N budget; for the plain run with a Newton twin, the route difference as V6's distance and the (A1)–(A3) estimate beside it (Q4 (ii)); for the D001 entry, the D001 offset plus $`\lvert\delta_{iter}\rvert`$ at cycle 500 (Q4 (iii)); round-off or exact | W8b; Q4 | fixed-N entry given a space error; D001 entry without δ(500) |
| EB25 | report smoke | headers of the new files | experiments rule | file missing |

A quick check in scratch, not for the docs: Celik's Eqs. (3)–(7) with the U2 rule reproduce all of Table 1 within the reference atol, with r computed from N.

## 5. Reference values

None missing. `celik2008.toml` (#30) holds V1–V15, with V9 excluded. The Table 1 inputs are a minor point (Sec. 2).

## 6. Proposed deviation entries (drafted here, written with W7)

- **D013, step measure** (written with W7).
  - Code location: `src/refinement.jl`, `step_measure`, `step_measure_bounds`; `experiments/x1_report.jl`, `level_measure`, `compute_level_measure` (`steps.csv` of W8a, `step_rows`, writes the scheduled measure only).
  - Cited: eca2019 Eq. (4), τ as "the time step"; Sec. 4 row 12 infers constant steps.
  - What differs: Mocca's stages start with doubling steps, so steps are not equal. τ is the time-weighted step $`\sum\Delta t_i^2/\sum\Delta t_i`$ (M32): for a breakthrough over its actual steps (`exit.csv`); for a cycle over its scheduled steps, exact without cuts, and with k extra ministeps the interval $`(\tau_{sched} - k\Delta t_{max}^2/T,\ \tau_{sched}]`$, the order computed at both ends (Q5).
  - Why: for backward Euler and a slowly varying error weight, this τ is the equal step giving the same error.
  - Effect: removes the start-step bias from the observed time order. The assumption is that the local error weight varies little over the ramps.
  - Evidence: EB2, EB2b, EB2c; `steps.csv`, `cuts.csv`.
- **D014, order capped at the formal order, and the diverging rule** (written with W7).
  - Cited: celik2008 Eqs. (3)–(4); eca2019 A1.
  - What differs: where the observed order exceeds 1, the limit and errors use p = 1 (M33); a monotone sequence whose differences do not shrink is classed diverging (Q2).
  - Why: an observed order above the formal one on a first-order scheme comes from higher-order terms and understates the error; the specs leave divergence undefined.
  - Effect: conservative errors where p > 1.
  - Evidence: EB3, EB4.
- **D015, error at a fourth level** (Q1 (a); written with W7): the error $`\lvert\phi_k - \phi_o\rvert`$ at the level outside the fine triple, with the same φ_o; eca2019 Sec. 5.6 speaks of "any of the three data points".
- **D016, borrowed solver floor** (Q3 (a); written with W8b, which introduces the code): celik2008 U1 takes the solver part of the noise floor of that observable; a sequence with no FP setting of its own borrows the floor of the FP setting of the same kind, route and point, labelled, and is flagged when its smallest difference is within the flag factor of the borrowed floor (a 1e-8 run is then made for it).

## 7. Plan text that predates M31–M34 (to amend with W7, each on request)

- **Sec. 2.5:** "Until a verified source covers it … no combined figure". eca2019 now covers it, so W8b adds the combined error.
- **Sec. 2.6:** "Expected orders" says items 4 and 5 decide and pre-asymptotic means unresolved. Now M33.
- **Sec. 2.7, noise floor (iii):** "only if item 7 …" is now M31. The x1_report `LOWER_BOUND_NOTE` and M14 remark change too.
- **W7 row:** "items 6–7 … if the source covers them"; both are covered now.
- **W8a:** `noise_floor.csv` "ρ with W8b, M14".
- **Test rows:** EB2–EB5, EB31, EB32 as revised above; EB35 is new.
- **Defaults 13 and 19.**
- **Risks row** on the time ratio.
- **M33:** "the reasons the verified specs give … or diverging" (Q2).
- **Validation tier:** EBV1 needed an acceptance criterion from the spec. Neither spec gives one, so it is dropped.
