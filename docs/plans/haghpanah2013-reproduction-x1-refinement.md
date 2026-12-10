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
- `noise_floor.csv` part (iii): λ_ave (ρ) and δ_iter, replacing the lower-bound note where Q4 allows.
- `iterative_error_check.csv`: the U3 rule per observable.
- `bed_end.csv`: the D008/D009 summaries (M30: variant (b) as an observable).
- `x1_report.toml` gains `formal_order = 1` and the per-sequence noise source (Q3).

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
  - Code location: `src/refinement.jl`, `step_measure`; `experiments/x1_report.jl`, `step_rows`.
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
