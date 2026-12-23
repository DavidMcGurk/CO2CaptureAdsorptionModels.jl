# Filter plan: unscented Kalman filter on the N = 30 controller model

Status: draft for approval, 2026-12-18; its three blocking decisions answered the same day (Sec. 6). A short plan under `docs/plans/mpc-interface-and-training-data.md` ("the parent") and beside `docs/plans/mpc-closed-loop-harness.md` ("the harness plan"); it builds the filter the harness plan leaves out. No filter code is written before its tests are shown and the spec of Sec. 2 is verified; every run longer than a few minutes is asked for with its estimate.

**Scope.** An unscented Kalman filter (UKF) on the N = 30 controller model behind the estimator interface of `src/plant/estimator.jl`: state and transforms, propagation, measurement function, noise settings, sigma points, failures, and how it plugs into `estimate`. Out of scope: the noise models of the parent's W20 and PI26, moving horizon estimation, the analyser delay (setup-todo, Plant: "later").

**Sources.** Harness branch at e544062: `src/plant/estimator.jl` (interface, `NoCorrection` and its segmentation), `controller.jl` (`WorkerPool`, `run_jobs`, `plan`), `model.jl` (`advance_until`, `advance_sampled`), `measurement.jl`, `state.jl` (`MOCCA_BOUNDS`, `check_state`). Parent Secs. 2.7, 2.10 and questions 10, 23, 24. `docs/derivations/plant-interface-part2.md` Sec. 4, MEAS-1 to MEAS-5 (verified 2026-12-17, on `origin/main`). `docs/setup-todo.md`, MPC section (read only). The UKF itself: Wan and van der Merwe (2000), "The unscented Kalman filter for nonlinear estimation" (question 2), through a short-form spec (`docs/specs/wan2000.md`); its updates for additive noise from their 2001 chapter, Table 7.3 (`docs/specs/wan2001.md`; wan2000 M1).

## 1. Purpose, and what depends on it

The UKF is the estimation baseline of the January study (setup-todo, Estimation). It is to be working by Wed 30 Dec 2026, hard limit Sat 2 Jan 2027; otherwise the closed loop uses the bracket, `FullState` and `NoCorrection` (parent question 10). The bracket is built anyway (W16, W25), so missing the gate costs nothing in January (question 1 (a), Sec. 6).

| Consumer | Needs | When |
|---|---|---|
| UKF gate | the filter behind `estimate`; UF tests pass; the gate run of Sec. 5 | Wed 30 Dec; hard limit Sat 2 Jan |
| W21c (harness Sec. 2.1) | the January estimator, for t_solve and throughput | Thu 31 Dec – Sun 3 Jan |
| January closed loop | `[estimator] kind = "ukf"` | 4–8 Jan |

## 2. Design

**State and transforms (parent question 24, answered (a) and (ii)).** The 6N independent bed values P, y_CO2, q_CO2, q_N2, T, T_w by cell (180 at N = 30), y_N2 = 1 − y_CO2 filled by the inverse (parent Sec. 2.10). The filter works in transformed variables: logit for y_CO2, log for q_i and for P / (1 Pa), identity for T and T_w. A sigma point mapped back may lie outside Mocca's set (`MOCCA_BOUNDS`; y_N2 can fall below 1e-12 even with y_CO2 inside its bound): `move_into_bounds` (W18) hands the point to Mocca's `restart_state`, which moves the value to the bound, and counts it; the point is then propagated by the refusing setter, so a state that drifts outside the set during a run is still refused. That is a revision of D006, logged in the same change as W18; the counts are written per update. Device primaries are not in the state.

**Spec.** The sigma points and their weights (α, β, κ) come from `docs/specs/wan2000.md`; the predict and update equations, for additive noise, from `docs/specs/wan2001.md` (Table 7.3), the 2000 paper giving only the augmented form (wan2000 M1). The observation sigma points are redrawn from the predicted mean and covariance, not augmented (wan2001 U1). Both specs are short form and verified by the user on 23 Dec. Functions implementing them carry `Ref:` and are checked by `spec-verifier`. No code that implements a spec item is written before the item is verified.

**Process model.** Each sigma point, mapped back to a `PlantState` without devices, is advanced on its worker's own N = 30 model through the input pieces since the last update: one `advance_until` per piece, each end moved to the controller grid as `NoCorrection` does (D012), shared through one helper that both estimators call (`NoCorrection`'s behaviour unchanged; CL7, CL26 re-run). The feed is each piece's measured `FeedInput`, a known input, not a state (setup-todo, Plant). An update time also ends a segment: the grid of the provisional controller numerics (max_dt 1 s, first_dt 0.05 s; parent question 23) has no point at 1 s after a step start, so sample times are made segment ends rather than required to be report-step ends. This revises the parent's `propagate` (Sec. 2.10: `advance_to` over Δ with one feed): the filter propagates piece by piece because the feed changes within Δ.

**Measurement function h(x).** `measure(set, state, step, feed)` on each observation sigma point; these are redrawn (wan2001 U1), so they are not propagated states and carry no device primaries of their own, and without them `measure` reports the outlet and feed flows as unavailable (question 7); no valve law is written again (parent Sec. 2.10). Signals as MEAS-1 to MEAS-5 define them: outlet CO2 fraction and molar flow of the open device, feed CO2 fraction and flow, pressure of the cell containing each position, temperatures interpolated linearly between the N = 30 cell centres. y_feed is the applied feed and does not depend on the state; it is left out of the update. Availability changes with the step and the sign of the flow: an update uses a signal only if the plant flags it available and every observation sigma point does too; the others are left out and counted. Unavailable values are NaN and are never used.

**Update cadence (question 4, open).** Setup-todo (Controller) puts updates about 5 s apart, so that an update and a re-solve fit in the interval. Proposed: an update every k-th sample, k a config value (default 5, PROVISIONAL), with the samples of the interval stacked into one update.

**Noise (question 5, open).** No noise model is approved (PI26). Q (added to the propagated covariance in transformed variables), R (per signal) and P_0 are config values, PROVISIONAL stated assumptions until a source justifies them. Planned sources for R: the MEAS-5 diagnostic at N = 30 (PR B; representation and model error) and the instrument accuracies of Krishnamurthy et al. (2014), Fig. 3, once specified. The pilot runs have no measurement noise.

**Sigma points in parallel.** 2n + 1 = 361 points at n = 180, propagated on the controller's `WorkerPool` (the pool's models have the controller's numerics; `run_jobs` returns results in item order, so the estimate does not depend on the worker count). The filter holds the same pool object as the policy, given at construction; `plan` runs `estimate` and then the search one after the other, so they never overlap. This revises harness Sec. 2.2, which gives the filter "its own models". A propagation that throws (`run_jobs` returns it as a value) ends the update with an error naming the sigma index and time; no clamp, jitter or retry (any of those is a deviation, asked first).

**Head and inventory.** `head` (the cycle's ledger) is folded from the central sigma point's segments; the estimate's bed inventory is computed from the sigma points in physical variables (parent Sec. 2.10).

**Cost.** 361 propagations per update. The only figures are scratch (mpc-bench-3, not citable): about 0.4 s per update on 10 threads, 2.7 s on one core. Each decision point adds its updates since the previous one to the decision's time, which W21c measures; if the update cost does not fit, k (question 4) or the worker count are the levers.

**Deviations.** Logged with W32 as new entries, numbered from the next free one in `docs/deviations.md`, each a stated choice: estimation in transformed variables; the measurement vector of changing size with its availability mask; Q added in transformed variables; head from the central point; bound moves (the D006 revision, with W18).

## 3. Code to write

| # | Item | Functions | Depends on |
|---|---|---|---|
| W31 | `src/plant/ukf.jl`: generic core on vectors, propagation and measurement as callables | `UnscentedWeights`, `sigma_points`, `unscented_predict`, `unscented_update`, masked update | spec verified (Sat 26) |
| W32 | `src/plant/estimator.jl`: `UnscentedFilter` (holds the shared pool), propagating with the shared segmentation helper of W18 (`propagate`); each sigma-point job returns its own `BoundCounts`, and the update merges them with `merge_counts` in item order after `run_jobs` (src/plant/controller.jl:159-172); a failed point stops the update (UF8), so no counts are merged | `UnscentedFilter`, `initial_estimator_state`, `estimate` | W18 (`propagate`, `move_into_bounds`), W31 |
| W33 | noise settings | `FilterNoise` (Q, R, P_0 in the transformed variables' units), checks naming value and unit | question 5 |
| W34 | harness: `[estimator] kind = "ukf"`, `[estimator.ukf]`; filter columns in `estimates.csv`, `decision_timing.csv` | reader branches | W27, W32 |

## 4. Test list

Prefix UF. Fast tier on the N = 10 fixture with an N = 5 controller unless marked. Expected values only from closed forms, invariants or determinism. Round-off bounds: n·eps·Σ|w_i|·max|x| for a weighted sum of n terms (the weights of the spec may be negative). Each test is run once against its mutation.

| # | Test | Expected value, tolerance | Source | Shown to fail by |
|---|---|---|---|---|
| UF1 | Weights and sigma points, n = 3 and 180, random mean and covariance (`StableRNG`) | weights sum to 1; weighted mean and covariance of the points reproduce the inputs within the bound above | the spec | one weight's sign flipped |
| UF2 | Linear-Gaussian limit: f(x) = Ax, h(x) = Hx, 20 steps, random A, H, Q, R | mean and covariance equal a Kalman filter written in closed form in the test, within the bound above | closed form | Q added before propagation |
| UF3 | P_0 = 0, Q = 0, one cycle | all sigma points equal the mean, the update changes the mean by at most the bound above; the estimate equals `NoCorrection` on the same pieces within the transforms' round trip | invariant | update applied with nonzero gain |
| UF4 | CL5 for the UKF: plant state and ledger poisoned | every output bitwise equal | harness Sec. 2.2 | `estimator_input` passes the ledger |
| UF5 | 1 and 3 workers, points finishing out of order | estimate bitwise equal | determinism | results in completion order |
| UF6 | Masking with a hand-made availability pattern | update dimension and excluded count by hand | Sec. 2 | mask from the plant's flags only |
| UF7 | Sigma points around a state with cells on every bound | covered by PI34 (W18): the moved-value counts by hand, the refusing setter accepts the result; no second test | Sec. 2, question 24 (ii) | logit of the wrong component |
| UF8 | One propagation throws `IncompleteSegment` | the update stops; the error names the sigma index and time in s; estimator state unchanged | Sec. 2 | failure dropped and the update continued |
| UF9 | Inventory from the sigma points; with P = 0 equal to the mean's within the bound above | by hand for a two-point example | parent Sec. 2.10 | inventory of the mean used |
| UF10 | `@inferred`; Float32 and BigFloat for W31 | own type returned | julia-code rules | a Float64 literal |
| UF11 | Smoke closed loop with the UKF (N = 10 plant, N = 5 controller, 2 cycles), twice in two roots | outputs complete; byte-identical except timing and provenance files | experiment rules | one output not written |
| UF12 | An update with bound moves at several sigma points, with 1 and 2 workers | the merged `BoundCounts` equal with 1 and 2 workers, merged in item order | determinism; Sec. 2 | one `BoundCounts` shared by the jobs |

UF1–UF2 and UF10 are written before the spec is verified and run once it is; UF3 and UF11 add about 2–4 minutes to the fast tier (61 sigma points at N = 5), measured and reported.

## 5. Order of work

The user: short yes/no answers 19–26 Dec, none on 25 Dec, a few hours on the evening of Sat 26 Dec. Days are estimates.

| Date | Work | Needs |
|---|---|---|
| Fri 18 | this plan; questions 1–3 answered | – |
| Mon 21 | the PDF of Wan and van der Merwe (2000) in `docs/papers/` | the user |
| 21–23 Dec | the short-form spec drafted (in the gaps of PR B and stage 3); W18 with question 24 (a), (ii) | – |
| Thu 24 – Fri 25 | UF tests written (failing); W32, W33, W34 plumbing that implements no spec item; questions 4 and 5 asked as yes/no | – |
| Sat 26 evening | spec verified (about an hour), beside the stage 3 review | the user |
| Sun 27 – Mon 28 | W31; the tests pass; mutation checks; `spec-verifier`; fast tier; PR | stage 3 merged |
| Tue 29 | the gate run (question 6): its machine and slot asked first, since the Mac is busy 27–30 Dec | the user's yes |
| Wed 30 | gate | – |
| Thu 31 – Sat 2 Jan | buffer to the hard limit; otherwise the bracket | – |

## 6. Questions

1. **Pursue the UKF for the 30 Dec gate.** (a) Yes, reduced scope as above; (b) no, January uses the bracket. **Answer (2026-12-18): (a).**
2. **UKF source.** (a) Wan and van der Merwe (2000); (b) Julier and Uhlmann (2004). **Answer (2026-12-18): (a)**; the user adds the PDF by Mon 21. The paper gives only the augmented form; the additive-noise updates come from the same authors' 2001 chapter, Table 7.3 (wan2000 M1, decided 2026-12-23).
3. **Filter state and bounds (parent question 24).** **Answer (2026-12-18): (a) 6N and (ii) transforms with bound moves counted and logged.**
4. **Update cadence.** (a) Every k-th sample, k = 5 PROVISIONAL, samples of the interval stacked (setup-todo's 5 s). (b) Every sample. *Recommendation:* (a). Asked as yes/no by Thu 24.
5. **Q, R, P_0 for the gate.** (a) Diagonal, per variable group or signal, PROVISIONAL stated assumptions; R revised from the MEAS-5 diagnostic and Krishnamurthy et al. once available. (b) Wait for an approved noise model (misses the gate). *Recommendation:* (a). Includes the sensor set: setup-todo lists four thermocouples at 5, 32, 59 and 87 % of the bed and no wall sensor; the launch config has five positions and wall temperatures (PROVISIONAL). Asked as yes/no by Thu 24.
6. **Gate criteria ("working").** (a) The UF tests and CL5 pass, and one closed-loop run (N = 100 plant at one stated severe draw, N = 30 controller, a stated number of cycles after the warm-up, stated hardware) completes with no failed sigma point. (b) As (a), and the UKF's inventory error over that run is no larger than `NoCorrection`'s on the same seed (one seed: a check, not a statistic). *Recommendation:* (b). Asked as yes/no by Thu 24, with the run's estimate.
7. **Device primaries of the observation sigma points (open).** The redrawn points (wan2001 U1) are not propagated, so `measure` has no device primaries for them, and the outlet and feed flows would be unavailable at every point and so left out of every update. (a) Leave the flows out: the update uses the bed-side signals only (outlet composition from the end cell, pressures, temperatures). (b) Give every redrawn point the device primaries of the propagated central point; the flows are then not consistent with each point's bed. (c) Obtain each point's device primaries from its bed state, if Mocca's public API can, which is not yet checked. No recommendation until (c) is checked.

## 7. Risks

| Risk | Fallback |
|---|---|
| Stage 3 (W18) merged after 27 Dec | the gate moves toward the hard limit, then the bracket |
| Spec not verified on Sat 26 | W31 waits; the bracket |
| Sigma points fail in Mocca (spread too wide) | the update stops and reports; any projection, clamp or jitter is a deviation asked first; else the bracket |
| Covariance loses positive definiteness | reported as an error; a square-root form only if the spec covers it |
| Update cost too high for t_solve | k or the worker count, put as a choice with measured figures |
| Any of these by Sat 2 Jan | the bracket; the UKF continues as later thesis work |
