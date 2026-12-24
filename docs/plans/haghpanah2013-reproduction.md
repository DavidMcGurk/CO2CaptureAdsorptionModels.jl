# Plan: why haghpanah2013 does not reproduce from its stated inputs

Status: approved (2026-11-30). Approval covers the structure: order of work, criteria, seen/unseen partition, misfit measure and hypotheses H0–H8. The A2 test list, the X2a uncertainty model, the written predictions before X3, decisions 6–13 and any run longer than a few minutes each need their own approval. Nothing below has been started.

## 1. Goal and possible outcomes

Build evidence in this repository, reproducible from a commit, that decides between three outcomes for V2–V6 and V9:

1. **Not reproducible** from the paper's stated inputs, with the evidence.
2. **A logged deviation** for a small, physically plausible set of inferred inputs (the next free IDs in `docs/deviations.md`). Inferred values never enter the spec.
3. **Errata**, only where a source confirms them: a published correction, the SI, the thesis behind the paper, a verified spec of a companion paper, or the authors.

The outside report supplies hypotheses only. It and its archive are **untracked, preliminary working material** in `docs/investigations/` (not in git, unreviewed; todo 1(f)): `haghpanah2013-mocca-independent-pass.md` and `conformance-pass-runs.tar.gz`. This plan's results are what count; the report is not reproduced or compared against. None of its numbers becomes a test expectation or a config value, and no experiment reads the archive, so both files can be deleted once conformance Sec. 8, point 1 cites this plan's results instead.

Experiments are numbered X1–X3, so that they are not confused with the spec's erratum IDs E1–E5.

**Positive result for an input.** All of these must hold:
- the input is identified by data named in advance as its calibration data;
- it predicts data not yet seen, without a refit;
- it has support that does not depend on its own calibration data;
- it survives the refined grid and time step.

Inputs the data cannot separate are reported as one equivalence class, not as fitted values.

**Negative result, equally valid.** At the stated inputs the misses exceed the numerical error bar, and either no small set meets the criteria or several non-equivalent sets fit equally well. Outcome (1).

**Seen and unseen data, fixed before any run.**
- **Already seen by the report:** V2, V5, V6, V8, V9, the Figure 4a exit velocities and the Table 6 rows at 0.02, 0.03 and 0.07 bar. Agreement with these is reported as calibration fit, never as confirmation. (Amended 2026-12-23: the 0.07 bar row moved here from "Not yet seen", since X1's report compared it (F18); decision 2 of 2026-12-15 and Sec. 6.1 of `docs/plans/mpc-official-runs.md`, as amended 2026-12-23.)
- **Not yet seen:**
  - the Table 6 rows at 0.05 and 0.1 bar;
  - the 0.01 bar row, which is weak evidence because its set point is on the D006 floor;
  - Figure 9a, once entered in `test/reference/`;
  - any comparisons from new specs (Sec. 2, track B).
- Before X3, each hypothesis gets a written list of its calibration data and the unseen data it must predict, for approval.

## 2. Work in dependency order

### Track A: code, tests and experiments

**A1. Run and provenance infrastructure** (`.claude/rules/experiments.md`)
- `src/runs.jl`:
  - run directory `<name>_<UTC timestamp>_<short commit>/` under `RESULTS_ROOT` or `results/`, refusing an existing directory;
  - a copy of the config;
  - provenance: commit, dirty flag, SHA-256 of `Manifest.toml`, Julia version, thread count, hostname, seed, start and end time.
- `src/reference.jl`:
  - a loader for `test/reference/*.toml` that honours `bound` and `excluded`;
  - excluded entries are listed with their reason (an `@info` naming D006), never `@test_skip` or `@test_broken`.
- Stdlib dependencies TOML, SHA and Dates. These change `Project.toml` and `Manifest.toml`, followed by `Pkg.precompile(; workspace=true)`.
- **Tests first:**
  - a second write to a run directory fails;
  - `RESULTS_ROOT` is honoured;
  - every provenance field is present;
  - the manifest hash equals SHA-256 of the file;
  - the dirty flag is right in a temporary git repo;
  - scoring of synthetic two-sided, lower-bound and excluded entries under `mktempdir()`.

  Each test is first run against a wrong expected value to show it can fail.

**A2. The case built from the spec through Mocca's public API** (skill `implement-from-spec`)
- **Parameters:** structs from spec Secs. 8.1–8.6, in SI units.
- **Isotherm** (changed on 2026-12-01 by Q1 of the A2 test list):
  - an own `AbstractIsotherm` that evaluates Eqs. (37)–(39) itself with R = 8.314 (decision 3), with capacities $\rho_s \times$ Table 2 in mol m⁻³ (E1 (a)), converted once at the input boundary. Delegating to Mocca's `DualSiteLangmuir` would put Mocca's R into the Arrhenius factors, an offset of about 8e-4 (D005);
  - its `compute_enthalpy` returns $\Delta U_{b,i} - RT$ (D002; negative);
  - Mocca's `DualSiteLangmuir` serves only as a cross-check in the tests.
- **LDF:** Mocca's own `LinearDrivingForce`, constructed explicitly with `LinearDrivingForce(; D_m, τ, ϵ_p, d_p)` and passed to `Adsorbent(...; mass_transfer)`. This keeps decision 2(c) withdrawn and needs no own mass transfer code.
- **Builders** for the breakthrough (`Adiabatic()`) and the cycle:
  - feed pressure $P_H$;
  - `ambient_pressure` 1e5 Pa;
  - $T_w$ and $\gamma$ given explicitly;
  - molar heat capacities 30.7 J mol⁻¹ K⁻¹ through `IdealGasConstantCp(cp)` (decision 4);
  - initial states per U3 and U5, within D006;
  - `TimeStepping(...; keep_step_pattern = false)`.
- **Metrics (own code):**
  - Eqs. (60)–(64) with E3, E4, M3;
  - Eqs. (66)–(70) with E5, U8, M4;
  - Eq. (71) with M5 (a) until decision 8 is made;
  - Eq. (72) with M6;
  - the D001 criterion.
- **Extractors:** τ at the reference levels, plateaus, exit $v/v_0$, and step-end profiles at the V6 positions.
- **In the same change:** remove `stale_deps = (ignore = [:Mocca],)` from `test/quality.jl`, and measure the fast tier against its budget of about 2 minutes. If it is over, propose a shared compiled smoke model, or moving heavy smoke runs, for approval.
- **`spec-verifier`** runs on everything that carries a `Ref:` tag.
- **Test list for approval before any code:**

| Test | Expected value, tolerance | Source |
|---|---|---|
| V1 isotherm, 10 entries | value and atol from the reference file | reference |
| Capacity conversion | equals Mocca's `basis = :mass` result | invariant |
| Henry limit of Eq. (37) | closed form, rtol 1e-10 | analytical |
| `compute_enthalpy` at 298.15 K and 360 K | $\Delta U_{b,i} - RT$, rtol 1e-12; negative | analytical |
| Permeability, Eqs. (6)–(7); $D_L$, Eq. (42) | closed form, rtol 1e-12 | analytical |
| Mocca's LDF rate against Eq. (40) written independently | rtol 1e-10 | invariant |
| Metrics on synthetic constant streams, including zero branches and backflow | closed form | analytical |
| One-cycle CO2 and N2 balance at N = 10 | tolerance derived from the solver tolerance; derivation shown for approval | conservation |
| No result depends on $M_{N_2}$ (decision 4) | purity and recovery identical for two values | invariant |
| Smoke configs | run end to end | — |

**Gate G1, before any validation test or X1:** decision 3 is made (decisions 1 and 2 are made).

**A2b. Performance setup, before any intensive run.** No run longer than a few minutes starts before this step and gate G1 are done.
- Profile one breakthrough and one cycle run: where the time goes (compilation, assembly, linear solve, state storage).
- Check what Mocca and Jutul allow with threads, and which settings are safe (`JULIA_NUM_THREADS`, BLAS threads).
- Set up parallel execution of independent runs: one process per run, each with its own run directory and provenance, so that X1 and X3 spread across cores.
- Avoid holding every state of a long run in memory: run one cycle at a time with `restart_state`, keeping only what each experiment needs.
- Measure runs per hour on the Mac (M3 Max, 14 cores), on the CPUs of the GPU machine and on the cluster, and choose where X1 and X3 run.
- A GPU does not help here: each run is a small sparse implicit problem (a few thousand unknowns), and Mocca selects no GPU solver. The GPU becomes relevant for the later optimisation and control work (InfiniteOpt, ExaModels, MadNLPGPU).

**A3. X1, numerical error budget**
- **Sets run** (levels, routes and the 74 configs in the X1 plan, `docs/plans/haghpanah2013-reproduction-x1-error-budget.md`, Sec. 2.3):
  - breakthrough, base case: grid BN and BF, step BT and BT200, combined BC;
  - cycle, base case: grid CN, step CT and combined CC on both routes, the V10 grids CV and step C30 on the plain route, and the fine steps CTF to ⅟₃₂ s on both routes;
  - cycle, Table 6 row at 0.07 bar: grid TN, step TT, combined TC, and CTF's fine steps there (TTF);
  - cycle, MPC point: TM; Table 6 rows at 0.02 and 0.1 bar: TR;
  - solver settings: FP.
- **Output:** observed convergence order and a Richardson estimate for every observable.
- **Rules that follow from it:**
  - effects smaller than the error bar are reported as unresolved;
  - the error bar is the noise floor for X3;
  - V9 and Figure 9a are the like-for-like comparisons for upwinding (but see H7);
  - V2, V5 and V6 are compared with the Richardson limit.
- **Steady state (decision 2):** Mocca's Newton method, checked at two grids against 500 plain cycles and against the D001 criterion, so that the error budget is not an artefact of the method. The departure is logged as D010. The distance of a plain run from the cyclic steady state in its error bar is the route difference to its Newton twin where there is one, else celik2008 Eq. (A3) as read in D019; where a twin exists, the iteration-error check gives its verdict on the route difference (D017).
- **Cost:** measured by the A2b benchmarks and projected per run by the throughput report (`experiments/throughput_report.jl`; X1 plan Sec. 5), which supersede the estimate from the report's logs. Where it runs is chosen in A2b; for the cluster a job script is written and the work stops there.
- **Bed-end flows (D008, D009):** each cycle run also reports the paper's integrands of Eqs. (62)–(64) on its own face values next to Mocca's flows, and the backflow per step through each outlet valve, so the parts of D008 and D009 that do not vanish under refinement are measured separately from the Richardson estimate.
- D001, D003–D005 and D007–D009 cite the X1 report `x1_report_20261214T112122.663Z_f6bcd09`, revised in place under their IDs.

**A4. Validation tests V2–V11 at the stated inputs** (tier `validation`; V10 and V11 added), with the grid and step from X1 and the tolerance rule of decision 1: each test asserts the reference tolerance alone, at a grid and step where X1's estimate of the remaining numerical error is at most one third of that tolerance, cited by run ID in the test's comment. Where that grid is unaffordable, the test runs at the finest affordable grid and reports the miss with the estimated numerical error; the tolerance is never widened. V10's WENO entries are not X1 targets (X1 plan question 16). X1 checks V11 at the Table 6 row at 0.07 bar, and at the other rows per X1 plan question 12. Most tests are expected to fail, and each failure is reported as a result. Precondition (2026-12-15): v2-tau-v1.060-first and v2-tau-v1.125-second are read at a start-up crossing, not at their front, in the X1 report of 2026-12-14 (findings F19). A4 uses neither entry, nor X1's verdicts on them, until the observable map is corrected, with a test that fails on a start-up crossing, and the X1 report has been rerun from that correction.

**A5. X2, analyses that do not use Mocca** (local, seconds). Tests first.
- **X2a, Figure 8 inventory balance.** From the V6 entries, the V5 purity and recovery, and an own Eq. (37). The adsorption feed implied through V5's recovery (IC4) and the purity (IC5) are labelled calibration fit, since V5 is already seen. (Amended 2026-12-03, X2a test list question 1.)
  - Uncertainty in two steps: first, interval bounds from the reading tolerances; then, if those are inconclusive, two parts, a calibration error common to each panel (correlated) and an independent reading error per point, with distributions and sample size stated for approval. `StableRNG` seed in the config. (Amended 2026-12-03, X2a test list question 2.)
  - For the region below the first reading position, readings at $`Z`$ = 0.01 and 0.025 where the overlay resolves the curves, and below them a sensitivity range between a constant and a linear end rule, reported separately; it is not a bound. (Amended 2026-12-03, X2a test list question 4.)
  - **Method check:** the same code on Mocca's own step-end profiles, subsampled at the V6 positions, compared with Mocca's inventories. This measures the method's bias where the truth is known.
  - **Limits:** the balance identifies only the group $v\,t\,\varepsilon/(L(1-\varepsilon)\rho_s\,\Delta q)$, not $v$ alone. The Figure 8b equilibrium check depends only on $q/q_{s,0}$, so it cannot test $\rho_s$ or the loading basis (spec E1).
- **X2b, steady-state exit velocity** against the Figure 4a exit velocity after the heat front (`v2-v-tau6000`), from Eqs. (6)–(7) integrated; the plateau and early exit velocities go to X2e. It also tests the rival "$r_p$ halved everywhere" (pressure drop ×4). (Amended 2026-12-03, X2b test list question 2.)
- **X2c, stoichiometric time of the breakthrough.** Compares the CO2 that the column holds at the feed state, gas and adsorbed, with the CO2 retained over the whole V2 exit curve. Constrains the capacity group $`\frac{1-\varepsilon}{\varepsilon}\,\chi\,\rho_s\,\hat q^*_{CO_2}`$ (spec E1), with $`\hat q^*_{CO_2}`$ the Eq. (37) loading per kg and $`\chi`$ the factor of the basis; $`q_{s,0}`$ cancels, and $`v_{feed}`$ enters only through the final pressure drop, which is what separates it from X2a. (Amended 2026-12-03, X2c test list question 2.)
- **X2d, productivity basis (M5).** From the Table 6 row at 0.02 bar and the printed 0.49 mol m⁻³ s⁻¹: the CO2 per cycle each reading implies, against what the feed and the bed capacity allow. Independent of Mocca. Its result is the input to decision 8.
- **X2e, equilibrium theory of the adiabatic breakthrough** (decision 6): the limit of the paper's verified mass and energy balances with no mass-transfer resistance and no dispersion. It predicts the plateau composition and temperature and the speeds of the CO2 and heat fronts. A Mocca-independent check of $\Delta H$ (H4) and capacity (H1) against V2. It is also a tier-2 test of this package's model, which must approach it as dispersion and mass-transfer resistance vanish.
- **X2f, constant-pattern front width** (decision 6): the LDF front width in the same limit, approximate here because the breakthrough is adiabatic and has dispersion. A scaling check of H2 only, never used to identify it; H7 affects the same width.
- Both derivations are written up in `docs/derivations/haghpanah2013-limits.md`, each step citing the spec's equations, and verified like a spec before any test or analysis uses them.
- Dropped: the printed times in seconds (V3, V4). Spec A3 already records seconds = τ for this case, so the comparison cannot change a decision.

**A6. X3, identifiability and sensitivity**
- **Group map first.** Each input is mapped to the dimensionless groups it changes ($\tau = t v_0/L$, $\alpha_i = k_i L/v_0$, $Pe$, $Pe_h$, the Darcy group, $\psi$, $\Omega$, $\Pi$, $\lambda L/v_0$), and each observable to the groups it constrains. Example: "$v$ ×2 with LDF ×4" is one change of $\alpha$ in the τ-plotted breakthrough.
- **Hypotheses.** Each has a written prediction, its calibration data and a falsifying outcome before any run:

| ID | Hypothesis |
|---|---|
| H0 | Mocca itself (covered by the conformance tables) |
| H1 | Feed amount: $v$, $t_{ads}$, $L$, $\varepsilon$, superficial reading, $\rho_s$, capacity basis (X2a and X2c) |
| H2 | LDF coefficient: the constant 15 in Eq. (40) (60 gives ×4); $r_p$ = 0.5 mm in Eq. (40) only (Table 3's 1 mm being a diameter, ×4); applied through `LinearDrivingForce` ($\tau$, $D_m$ or $d_p$ in the LDF only) |
| H3 | Darcy group: $v$, $r_p$ consistently, $\mu$ (X2b) |
| H4 | $\Delta H$ readings (D002, $\Delta U_b$, $\Delta U_d - RT$, Mocca's built-in) against $C_{p,s}$ and $C_{p,a}$ |
| H5 | Figure 8a temperature: $T_a$, $h_{in}$, $h_{out}$ |
| H6 | Misprints in pressures, $\lambda$ or step times |
| H7 | The paper's UDS differs from Mocca's upwinding, so the V9 front width is not like for like. Test: compare the paper's own V9 − V2 width (UDS-200 against WENO-2000, same panels) with Mocca's UDS-200 width minus its X1 Richardson limit. If they disagree, V9's width cannot identify H2. |
| H8 | The report's combination: feed velocity 2 m s⁻¹, 4 × the Eq. (40) coefficient and $\Delta H_i = \Delta U_{b,i}$, together. A named candidate, judged only on the unseen data of Sec. 1, since it was fitted to the seen data. |

- **Levels.** Generic factors only: ×0.5, ×0.8, ×1.25, ×2, plus the discrete readings. The report's values enter only as the single candidate H8, not as levels.
- **Analysis:**
  - a scaled sensitivity matrix $\partial(r/\sigma)/\partial \ln\theta$ on features (front centre and width, plateaus, CO2 fed, N2 in the extract), where $\sigma$ is the reference atol combined with the X1 error;
  - central differences at ±5 %, checked at ±10 % and against the noise floor, at two points (decision 7): the stated inputs and the H8 candidate;
  - SVD, singular values and null-space directions, with a threshold on the singular values fixed in advance. No named identifiability index, which would need a spec;
  - if the two points' matrices disagree strongly, that marks non-linearity across the range, and it is then decided whether a global method (Morris, with a spec and a dependency) is worth adding.
- **Cross-check:** Mocca's `performance_gradient` covers only its own purity and recovery, and only for inputs that are Jutul parameters or feed and step places. The plan uses it only there.
- Discriminating runs in pairs at equal $\alpha$, then prediction of the unseen data, then confirmation of the finalists by the validation routes: 500 plain cycles for V5 and V6, the D001 criterion for V7 and V8.
- **Cost:** about 150–250 runs, where A2b decides.

**A7. Synthesis.** Outcome classified as (1), (2) or (3). Every table and figure is generated from `results/` at a clean commit.

### Track B: sources already in hand (optional, verified before use)

The existing specs cover their papers' SI where needed. Two sources in `docs/papers/` would still need spec coverage before they can be used:
- **ward2022, SI Sec. S.3** (Table S1, Figure S1; an independent reimplementation at five Table 6 rows): outside the ward2022 spec's current scope ($\Delta H$ only). Extending that scope would let M5 (decision 8) and X3 cite Figure S1.
- **krishnamurthy2014** (same group, same 13X, experimental VSA): no spec yet. Only if the experiments need same-group evidence on the LDF form or $\Delta H$.

Drafted with the `draft-spec` skill; comparisons only after verification.

## 3. Experiments

| Exp | Question | Varied | Compared with | Cost | Where |
|---|---|---|---|---|---|
| X1 | Numerical error | N, `max_dt` | all observables | 74 configs (X1 plan Sec. 2.3); cost in the throughput report | the Mac (X1 plan Sec. 5) |
| X2 | Mocca-independent constraints, incl. M5 | none; uncertainty sampling | V6, V2 (Figure 4a), Table 6 row 0.02 bar | seconds | local |
| X3 | Which inputs, and can they be told apart? | about 20 inputs, generic factors | partition of Sec. 1 | 150–250 runs | chosen in A2b |

## 4. Open questions

1. **Tolerance rule for validation tests. Decided (2026-11-30):** the reference tolerance alone, at a grid and step where the estimated numerical error is at most one third of it, as D003 and D004 require; where that is unaffordable, report the miss with the estimated error, never widen (A4).
2. **Steady-state route for the experiments. Decided (2026-11-30):** Mocca's Newton method for screening (X1, X3). It is checked against the validation routes, 500 plain cycles (V5, V6; decision 2(d) of the conformance doc) and the D001 criterion (V7, V8), at the stated inputs, at each finalist and at two grids in X1. With an own isotherm, Mocca's unexported `saturation_capacity` returns `nothing` (`src/physics/isotherms/isotherms.jl`:35), and the loading floor of its convergence measure falls to `eps()` (`src/operation/css.jl`:30–37). That floor matters only for a component whose loading is near zero everywhere, which is not the case here. The validation tests use the validation routes.
3. **$R$ in D002's $-RT$. Decided 2026-11-30:** the spec's 8.314 (Table 3), in this package's parameter struct and used by every equation this package implements itself. Mocca's 8.3144598 is reachable only through the internal `Mocca.Framework.GAS_CONSTANT`. The model's residual then holds two values of $R$, about $5\times10^{-5}$ apart (about $4\times10^{-6}$ relative in $\Delta H$); stated when D005 is revised with its code location.
4. **$M_{N_2}$. Decided (2026-11-30):** the heat capacities are passed as molar values, 30.7 J mol⁻¹ K⁻¹, through `IdealGasConstantCp(cp)`, so no molar mass enters any equation this package uses. $M_{N_2}$, which the spec does not give, stays at Mocca's default, and the invariance test in A2 shows that no result depends on it. $M_{CO_2}$ (M4) is used by this package's own Eq. (70). Conformance row 'Heat capacities' updated to match.
5. **Approval of the plan. Decided (2026-11-30):** approved, as stated in the status line. The written predictions of each hypothesis are approved separately, before X3.
6. **Mocca-independent derivations. Decided (2026-11-30):** equilibrium theory (X2e) and the constant-pattern width (X2f, labelled approximate) are derived as limits of the paper's verified equations and verified before use. An Ergun term is dropped: the paper states Darcy's law, and the term would be an outside formulation; if H3 does not explain the Figure 4a exit velocity, that is reported as unexplained. Consequence: H2 has only a scaling check independent of Mocca, so a conclusion on the LDF coefficient rests mainly on the unseen data.
7. **Sensitivity method. Decided (2026-11-30):** local central differences with SVD, at the stated inputs and at the H8 candidate (about 80 runs). No new dependency or spec. Morris screening is reconsidered only if the two points disagree strongly; Sobol indices are out of reach at thousands of runs.
8. **M5:** revise to (b) after X2d, or keep (a). **Open until X2d has run (2026-11-30)**; the code implements (a), the spec as verified, until then.
9. **Runs at inputs other than the stated ones. Decided (2026-11-30):**
   - The case builder in `src/` takes an immutable parameter struct built from the spec's tables and changes nothing itself.
   - One helper in `src/` applies changes: it returns a modified copy of the parameters and a list of departures (input, spec value, factor or reading applied).
   - Configs state the departures explicitly (a `[departures]` table, empty for the stated inputs); provenance records the list, and report scripts label runs that have departures.
   - Validation tests assert that the list is empty.
   - The parameter struct keeps the LDF inputs separate from the particle diameter of Eqs. (6) and (42), so that H2's "$r_p$ in Eq. (40) only" goes through `LinearDrivingForce` without changing the pressure drop.
10. **New reference entries. Decided (2026-11-30):** Figure 9a (purity and recovery of the base-case cycle against N, UDS and WENO, p. 4258) becomes target V10. Added since, with V11: the haghpanah2013 spec's scope extended and V10 and V11 added and verified (2847092); digitised with `tools/reference/digitise_haghpanah2013.py` (draft and overlay); the values entered in `test/reference/` (8bf4b5b). Mainly a test of H7, and unseen data for X3, but not independent of V5 on the feed question (same Sec. 6 runs). No further Figure 4a points: V2 already holds the plateaus.
11. **Track B. Decided (2026-11-30):** extend the ward2022 spec's scope to SI Sec. S.3 (Table S1, Figure S1 and its text, the bar values as items to verify) on the next branch, alongside V10, so that it is verified before decision 8. Figure S1 values are labelled as read from a bar chart. krishnamurthy2014 is deferred: drafted only if X3 leaves H2 or H4 unresolved and same-group evidence could settle it.
12. **Contact with others. Decided (2026-11-30):**
   - Mocca.jl issue asking for a settable pressure bound (D006): any time; Claude drafts it later, and the draft is edited and posted by hand.
   - Literature check (a correction notice, the first author's thesis, the group's companion papers): early on the next branch, before any author contact; Claude runs it and reports with citations.
   - The authors: after X2 and the literature check, probably agreed with the supervisor first; the questions are the feed velocity of the Sec. 5–6 runs and the productivity basis.
   - Mocca's maintainers, on their open base-case gap: after X2 at least, ideally X3, with this repository's results, not the outside report.
13. **The final outcome**, and whether each V2–V6 and V9 test stays.

## 5. Risks

| Risk | Mitigation |
|---|---|
| Overfitting: several inputs, few numbers | Calibration and unseen data named in advance; equivalence classes; identifiability analysis |
| Numerical error mistaken for an input effect | X1 before X3; effects below the error bar unresolved; H7 |
| Digitisation error dominating X2a | Correlated plus independent uncertainty; inlet-region bounds; method check |
| Anchoring on the report | No comparison with it; its combination only as H8, judged on unseen data; generic levels in X3 |
| A Mocca artefact blamed on the paper | Conformance tables; H0; H7 |
| Inferred values leaking into the spec or tests | Configs only; a deviation entry only under outcome (2) |
| Fast tier over budget once Mocca loads | Measured in A2; changes proposed for approval |

## 6. What is recorded where

| What | Where |
|---|---|
| Runs with provenance | `results/` |
| New evidence replacing the report's | conformance Sec. 8, point 1, edited on request |
| X1 run IDs; code locations | D003–D009 in `docs/deviations.md`, revised in place |
| Inferred inputs | `docs/deviations.md`, the next free IDs, only under outcome (2) |
| Investigation summary, and whether each test stays | spec Sec. 12, by hand or on request |
| Status | `docs/setup-todo.md`, item 1(c) |
| New reference entries | `test/reference/`, maintained by hand only |
