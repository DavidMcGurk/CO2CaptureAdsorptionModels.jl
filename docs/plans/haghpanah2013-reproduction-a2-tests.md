# A2 test list: the haghpanah2013 case built through Mocca's public API

Status: approved 2026-12-01. Step A2 of `docs/plans/haghpanah2013-reproduction.md`.

Sources: the verified spec `docs/specs/haghpanah2013.md`, with `ward2022.md`, `estupinanperez2019.md` and `pai2020.md` where cited; the conformance table `docs/conformance/haghpanah2013-mocca.md`; `docs/deviations.md`; Mocca.jl's installed source at 27b7e6d. Every test is first run against a deliberately wrong implementation or expected value, and the report says so.

## 1. Spec status

- **Signed:** every item A2 uses: the nomenclature, Eqs. (6)–(7), (37)–(42), (57)–(72), the boundary-condition tables 7.1 and 7.5–7.9, parameter tables 8.1–8.6, and E1, E3–E5, U1–U9, M1–M6. Also the companion items behind D001 and D002: estupinanperez2019 Eq. (1), pai2020 9.2, ward2022 SI Eq. (8) and U1.
- **Signed but worded "as candidate":** U3, U5, U9, M2, M3. U4 reads "open, deferred", and D003 settles it. They are used as signed.
- **Signed on 2026-12-01:** U11 (the time origin of τ in Eqs. (57)–(59): the start of each step, drafted from the first note under spec 7.9) and the remaining note under 7.9 (closed ends have zero face velocity). Tests B3 and C4 rest on them.
- **Gate G1** of the plan (a ruling on decision 3, the R in D002's −RT, before any validation test or X1) is met: decision 3 was made on 2026-11-30.

## 2. Spec item to code

| Spec item | Code (proposed) | Notes |
|---|---|---|
| Tables 2, 3, 4 (8.1–8.5); derived values 8.4; Table 6 rows (8.6, A4) | `IsothermParameters`, `ColumnParameters`, `LDFParameters`, `OperatingParameters`, `EnergyParameters`; `haghpanah2013_parameters()`, `table6_operating(P_L)` | immutable, parametric in the number type; field names from the nomenclature; units converted once at the input boundary; `P_0 = P_H`, `T_0 = T_feed`, `v_0 = v_feed`, `q_s0` (U6, E1) as accessors |
| E1 (a): capacities ρ_s × Table 2 in mol m⁻³ | in `Haghpanah2013Isotherm` | `IsothermParameters` holds Table 2 in mol kg⁻¹ (the spec's SI column, checked by P1); the isotherm converts once |
| Decision 9: departures | `Departure`, `apply_departures(params, changes) -> (params, departures)` | LDF inputs kept apart from the particle radius of Eqs. (6), (42) |
| Eqs. (37)–(39), 6.4 | `Haghpanah2013Isotherm <: Mocca.AbstractIsotherm`, `compute_equilibrium` | evaluates Eqs. (37)–(39) itself with R = 8.314 (Q1); Mocca's `DualSiteLangmuir` only as a cross-check in tests |
| M1, D002: ΔH_i = ΔU_b,i − RT | `heat_of_adsorption(p, R, T)`, returned by the wrapper's `compute_enthalpy` | R = 8.314 (decision 3); a Tuple, so StaticArrays is not needed |
| Eqs. (40)–(41), U2 (a) | `ldf_model(p::LDFParameters) -> Mocca.LinearDrivingForce` | `d_p = 2 r_p` from `LDFParameters` |
| Eqs. (6)–(7), (42) | built by Mocca from the parameters | checked by T2 |
| SI Table 2 half-cell rows, Eq. (36): inlet face pressure | `inlet_face_pressure(...)` | for Eq. (67) (Q2) |
| 7.1, U3: breakthrough | `breakthrough_process(params, numerics)` | `Adiabatic()`, `ambient_pressure` 1e5 Pa, molar `IdealGasConstantCp(30.7)` (decision 4), `TimeStepping(...; keep_step_pattern = false)` |
| 7.5–7.9, U5, Table 4: cycle | `cycle_process(params, numerics)` | `WithWall()`, ramps of Eqs. (57)–(59), T_w and γ given explicitly |
| Eqs. (62)–(64), E3, E4 | `step_moles` | mol, E3; evacuation signed towards Z = 0, E4 (b) |
| Eqs. (60)–(61), M3 | `purity`, `recovery` | fractions, unit 1 |
| Eqs. (66)–(69), E5, U8 | `step_energies` | J; pointwise zero branches; face values per Q2 |
| Eq. (70), M4 | `specific_energy` | J kg⁻¹; kWh t⁻¹ only at output |
| Eq. (71), M5 (a), U9 | `productivity` | per bed volume until decision 8 |
| Eq. (72), M6 | `energy_penalty` | constants in `EnergyParameters`, citing M4 and M6 |
| D001 (U7 (iii)) | `css_error`, `css_reached` | minimum cycle count per Q4 |
| V2, V6, V9 definitions; SI Table 1 τ | `crossing_times`, `plateau`, `exit_velocity_ratio`, `profile_at` | linear between cell centres, an error outside them |

Every function implementing a spec item carries `Ref: [haghpanah2013, ...]`, and the `spec-verifier` agent runs on the change.

## 3. Fast-tier tests

The fast tier builds **one shared fixture of each model type**, simulated once and reused:
- an adiabatic breakthrough at N = 10, 200 s;
- one four-step cycle at N = 10.

Each new model type costs about 30 s of compilation. Measured on 2026-12-01: the fast tier now takes 22.6 s; the first N = 10 breakthrough adds 34 s and a cycle after it 18 s. The projected total is 75–85 s, against a budget of about 2 min. JET's time with Mocca loaded is to be measured before the list is final.

### 3.1 Parameters (`test/parameters.jl`)

| # | Test | Expected | Tolerance | Source |
|---|---|---|---|---|
| P1 | Every field of the parameter structs against the "SI value" column of the signed rows of spec 8.1–8.5, parsed from the spec file | each field == the parsed value; the test fails on an unsigned row | exact | spec Tables 2–4 (catches transcription errors, the one place a number enters by hand) |
| P2 | Derived values and rules: `P_0 == P_H`, `T_0 == T_feed`, `v_0 == v_feed`, `q_s0 == q_sb,N2`, `d_p == 2r_p`, `A == π r_in²`, `y_N2 = 1 − y_CO2`; repeated on parameters with P_H, T_feed and v_feed changed by departures, since the base case makes P_H = P_atm, T_feed = T_a and v_feed = 1 m s⁻¹ (added after the mutation check) | identities | exact for copies; rtol 1e-15 for one product (1 ulp) | spec 8.2, 8.4, U6, E1 |
| P3 | `apply_departures`: stated inputs give an equal struct and an empty list; a ×2 on the LDF `D_m` gives a modified copy, one departure (input, spec value, factor), the original unchanged, and D_L unchanged | as stated | exact | decision 9 |
| P4 | Public-boundary validation: non-positive lengths, densities, pressures; porosities outside (0, 1) each throw an error naming the value and its SI unit; a gas whose components are not (CO2, N2) in that order is refused by the builders, naming the names found | throws | n/a | julia-code rule |
| P5 | `table6_operating` for each of the six runnable rows equals the signed spec 8.6 row parsed from the spec file (fails on an unsigned row); pressures in bar × 1e5 as the spec's conversion line states; t_press = 20 s; y_feed and λ equal the base case. A P_L is matched to a row to a relative 1e-12, since 0.07 bar × 1e5 is inexact in floating point (added 2026-12-01 after the A2 review) | parsed values | exact for durations, v_feed, t_press, y_feed, λ; rtol 1e-15 for pressures (one rounding in × 1e5) | spec 8.6, A4, 8.5 |
| P6 | `table6_operating` refuses a P_L that is not a row (4000 Pa), naming the value in Pa, and refuses 500 Pa, citing D006 (added 2026-12-01) | throws | n/a | julia-code rule; D006 |
| P7 | `haghpanah2013_parameters(table6_operating(3000.0))`: every group but `operating` equals the base case; `P_0 == P_H` = 1.76e5 Pa and `v_0 == v_feed` = 0.41 m s⁻¹ follow the row; `haghpanah2013_parameters()` equals `haghpanah2013_parameters` of the base operating group (added 2026-12-01) | identities | exact | spec 8.2, 8.6 |
| P8 | `apply_departures` refuses `(:energy, :P_discharge) => 2.0`, naming the field and that Eqs. (68)-(69) use P_atm; `(:energy, :P_atm) => 2.0` is still accepted (added 2026-12-01 after the A2 review) | throws / accepts | n/a | spec 8.3; Eqs. (68)-(69) |

### 3.2 Isotherm and heat of adsorption (`test/isotherm.jl`)

| # | Test | Expected | Tolerance | Source |
|---|---|---|---|---|
| I1 | E1 conversion and the R offset: the wrapper with ρ_s × Table 2 against Mocca's `dual_site_langmuir(...; basis = :mass)`, through the exported `equilibrium_loading`, on a grid of P (1e3–1e6 Pa), T (280–360 K) and y_CO2 (1e-12, 0.15, 1 − 1e-12). The two differ only by the R in the Arrhenius factors | ratio of loadings equals the closed-form ratio of the site terms with R = 8.314 and 8.3144598 | rtol 1e-12 | spec E1 (a), D005 |
| I2 | Henry limit: q_i*/c_i at Σ b_j c_j ≤ 1e-12 against q_sb,i b_i + q_sd,i d_i, at 298.15 K and 360 K | closed form in the test | rtol 1e-10: first neglected term ≤ 1e-12, plus round-off | Eqs. (37)–(39), R = 8.314 |
| I3 | Eq. (37) at binary states (y_CO2 = 0.15, 0.5, 0.9; P = 1e4, 1e5 Pa; T = 298.15, 360 K), written independently in the test; catches swapped sites or components and a missing competitive term | closed form | rtol 1e-12: same formula, different operation order | Eqs. (37)–(39), R = 8.314 |
| I4 | Saturation limit: q_i* → (q_sb,i + q_sd,i) on the E1 basis at large c | closed form | rtol 1e-10 | Eq. (37), E1 |
| I5 | `compute_enthalpy` at 298.15 K and 360 K, each for two concentration vectors | ΔU_b,i − 8.314·T, independent of C, every entry < 0 | rtol 1e-12: one multiply and one subtract | M1, D002, decision 3 |
| I6 | The enthalpy reaches Mocca's energy balance, with the wrapper's ΔU set to R·T_feed so that ΔH(T_feed) = 0, on the breakthrough fixture's model type (no new type): (a) T == T_feed everywhere; (b) with the D002 values, max T − T_feed > 0 | (a) zero; (b) a positive rise | (a) atol n_steps × 1e-6 K: Mocca's energy convergence bounds the temperature error per step by the nonlinear tolerance | Eqs. (A.3), (A.8), D002 |
| I7 | `@inferred` on the wrapper; with a `ForwardDiff.Dual` temperature, ∂ΔH_i/∂T == −8.314 | exact | exact: a linear function | julia-code rule (needs ForwardDiff) |

### 3.3 Transport (`test/transport.jl`)

| # | Test | Expected | Tolerance | Source |
|---|---|---|---|---|
| T1 | Mocca's `compute_mass_transfer_rate` on the built adsorbent, against k_i = (c_i/q_i*)·15 ε_p (D_m/τ′)/r_p² and rate = k_i(q_i* − q_i), with r_p taken directly from Table 3 (catches a radius/diameter mix-up, ×4); states with c > 0 and at the D006 floor | closed form | rtol 1e-12: same arithmetic reordered (the plan's 1e-10, tightened) | Eqs. (40), (41), (A.4), U2 (a) |
| T2 | Built permeability/ε = (4/150)(ε/(1−ε))² r_p² and D_L = 0.7 D_m + 0.5 v_feed d_p, at the base case **and** at a Table 6 v_feed (0.58 m s⁻¹, since the base case's 1 m s⁻¹ equals Mocca's default), and with D_m doubled by a departure (Table 3's D_m equals Mocca's default diffusivity; added after the mutation check) | closed form | rtol 1e-12 | Eqs. (6)–(7), (A.7), (42) |
| T3 | Decision 9: a ×2 on the LDF radius only multiplies the LDF rate by 1/4 and leaves permeability and D_L unchanged; a ×2 on the bed's particle diameter leaves the LDF rate unchanged | 0.25; unchanged | rtol 1e-14: exact power-of-two scaling | decision 9, H2, H3 |

### 3.4 Builders, initial states and boundaries (`test/builders.jl`)

| # | Test | Expected | Tolerance | Source |
|---|---|---|---|---|
| B1 | Breakthrough initial state: P == P_H and T == T_feed in every cell; q_N2 = Eq. (37) for pure N2 at (P_H, T_feed), written in the test; y_CO2 and q_CO2 at the D006 floors, asserted as ≤ 1e-11 and ≤ 1e-12 relative, never == 0; `Adiabatic()` | as stated | rtol 1e-12 for q_N2; exact for P, T | U3, D006 |
| B2 | Cycle initial state at P_L, T = T_w = T_feed = T_a, `WithWall()` | as B1 | as B1 | U5, D006 |
| B3 | On the cycle fixture: boundary pressures in pressurisation, blowdown and evacuation equal P_H − (P_H − P_L)e^{−λt}, P_I + (P_H − P_I)e^{−λt}, P_L + (P_I − P_L)e^{−λt} at each step's end, with t from the start of the step; stage durations sum to t_press + t_ads + t_bd + t_evac | closed form | rtol 1e-9: device port equations converge to 1e-3 × the nonlinear tolerance | Eqs. (57)–(59), Table 4, U9, U11 (Q3) |
| B4 | The adsorption feed: F / `molar_concentration(P_out, T_in)` equals ε π r_in² v_feed (catches a superficial velocity or a wrong area) | computed in the test from the struct | rtol 1e-9 | Eq. (14), Table 3 |
| B5 | No result depends on M_N2: two cycles differing only in the N2 molar mass give identical device streams and final states | identical | exact: M_N2 enters no residual with molar cp and given μ, D_m | decision 4 |
| B6 | Time stepping: every step ≤ max_dt; steps sum to the cycle time | as stated | rtol 1e-12 | D004, U9 |
| B7 | Time-step inputs checked at the boundary: `haghpanah2013_timestepping` refuses first_dt outside (0, max_dt] and a non-positive max_dt, naming the value and its unit (added 2026-12-01 with the revision of D004) | throws | n/a | julia-code rule, D004 |

### 3.5 Metrics on synthetic data (`test/metrics.jl`)

All expected values are closed forms written in the test from the spec's equations; no number is copied from program output.

| # | Test | Expected | Tolerance | Source |
|---|---|---|---|---|
| M1 | Moles per step on constant streams, Σ F y_up Δt in mol (E3); evacuation positive towards Z = 0 (E4 (b)); a backflow interval with F < 0 is subtracted, its composition from the boundary | closed form | rtol 1e-12 | Eqs. (62)–(64), E3, E4 |
| M2 | Moles on the exponential ramp of Eq. (57): the right-endpoint sum is exact for piecewise-constant data and converges at order 1 as Δt halves | closed form; order 1 ± 0.1 | rtol 1e-12; order from 4 halvings | Eq. (57), quadrature (Q2) |
| M3 | Purity and recovery as fractions, N2 treated like CO2 | closed form | rtol 1e-12 | Eqs. (60), (61), M3 |
| M4 | Step energies: (1/η)(γ/(γ−1)) ε A v P [(P_hi/P_lo)^{(γ−1)/γ} − 1] t; zero while P\|Z=0 ≤ P_f (66), while P\|Z=L ≥ 1 bar (68), while P\|Z=0 ≥ P_atm (69, E5); a step crossing 1 bar counts only the part below (U8 (a)); Eq. (67) as printed, with no zero branch; backflow signed as printed | closed form; == 0 on zero branches | rtol 1e-12 | Eqs. (66)–(69), E4, E5, U8 |
| M5 | The adsorption-step energy uses v̄ = 1 and P̄_0.5 from the SI Table 2 half-cell row, not the feed device's F/c (which gives Q·P_1/P_H); a version built from F/c must fail | closed form | rtol 1e-12 | Eq. (67), Eq. (14), SI Table 2 (Q2) |
| M6 | Specific energy in J kg⁻¹ with M_CO2 = 0.0440095 kg mol⁻¹; 1 kWh t⁻¹ = 3.6e3 J kg⁻¹ only at output | closed form | rtol 1e-12 | Eq. (70), M4 |
| M7 | Productivity per bed volume π r_in² L with t_cycle = Σ step times; energy penalty = E_T · 0.9 · ṁ_CO2 / P_plant (10 000 t/day, 500 MW), computed in the test from the M6 constants | closed form | rtol 1e-12 | Eqs. (71), (72), M5 (a), M6, U9 |
| M8 | D001: CO2 error \|in − out\|/in × 100 per cycle; converged after 5 consecutive cycles below 0.5 %; a cycle at or above 0.5 % resets the count; sequences with 5 below, 4 below, and an interrupted 5 | closed form; true, false, false | rtol 1e-12; exact for the outcome | D001, estupinanperez2019 Eq. (1), pai2020 9.2; no minimum count (Q4) |

### 3.6 Conservation and invariants on the fixtures (`test/fixtures.jl`)

| # | Test | Expected | Tolerance | Source |
|---|---|---|---|---|
| C1 | One-cycle CO2 and N2 balance at N = 10: inventory change minus (feed − product − extract), inventories from Mocca's `component_inventory`, streams from the package's own Eqs. (62)–(64) | 0 | \|E_i\| ≤ B + B_fp, with B = nonlinear tolerance × Σ over steps and cells of the cell's gas moles, computed from the run; B_fp ≈ 1e-12 mol (derivation in Sec. 6) | Eqs. (A.2), (62)–(64) |
| C2 | The same balance on the breakthrough fixture (an open-open step, no extra compilation) | 0 | as C1 | Eqs. (A.2), (62), (63) |
| C3 | Mocca keeps every saved state within its physical bounds on our runs (D006; it checks Mocca behaviour this package relies on, and cannot fail through this package's code): 0 < y_i < 1, \|Σy − 1\| ≤ 1e-12, 0 < q_i < q_sb,i + q_sd,i, P > 0, T > 0; no assertion relies on y == 0 or 1 | bounds hold | 1e-12 on Σy | Eq. (37), D006 |
| C4 | Valve face flow equals the half-cell Darcy flow of Eqs. (34)/(35) at every step of the valve steps: F/c_up == C_v (P_in − P_out), with C_v written in the test | equal | 1e-9 × C_v P_up | Eqs. (34)–(35), SI Table 2 (Q2, Q3) |
| C5 | Own metrics against Mocca's on the cycle fixture: purity and recovery equal `performance(r)`; own productivity / Mocca's == 1 − ε; own moles equal `stream_totals` | equal | rtol 1e-12: same states, independent summation | conformance Sec. 6 |

### 3.7 Extractors (`test/extractors.jl`)

| # | Test | Expected | Tolerance | Source |
|---|---|---|---|---|
| X1 | (a) τ at a level on piecewise-linear data, including first and second crossings, as the V2 entries need; (b) exit v/v_0 = F/(ε A c_N)/v_0 from synthetic device values; (c) a step-end profile at the V6 positions from cell values of a linear profile, exact inside, an error outside the cell centres; (d) a plateau value | closed form | rtol 1e-12: linear interpolation of linear data | V2, V6, V9 definitions, SI Table 1 |
| X2 | Exit y and T read from the product device's inlet port equal the bed's last cell at each step of the breakthrough fixture | equal | rtol 1e-9 (device tolerance) | Eqs. (9), (11), SI Table 2 |

### 3.8 Smoke runs and quality

| # | Test | Expected | Tolerance | Source |
|---|---|---|---|---|
| S1 | `experiments/breakthrough.jl` with its smoke config (N = 10, 200 s), in-process, `RESULTS_ROOT = mktempdir()`: run directory with provenance; departures list empty; outputs finite; nothing written in the repository | runs | n/a | experiments rule |
| S2 | (a) `experiments/cycle.jl` smoke config runs 2 cycles, the second from `restart_state`, with outputs for both cycles; (b) on the cycle fixture, the restarted initial primary variables equal the first run's final ones (checks Mocca's `restart_state`, which `experiments/cycle.jl` relies on) | runs; equal | exact | experiments rule |
| S3 | Config parsing (`experiments/common`, no simulation): `parameter_set = "base"` gives `haghpanah2013_parameters()`; `"table6"` with P_L = 2000 Pa gives `haghpanah2013_parameters(table6_operating(2000.0))` and an empty departures list; `"table6"` without P_L, `"base"` with P_L, an unknown set and an unknown key (`p_L`) are each refused, naming the entry (added 2026-12-01 after the A2 review) | as stated | exact | experiments rule; decision 9 |
| Q1 | Aqua without the Mocca stale-dependency ignore (removed in this change); JET; Runic; the style checker; `@inferred` on the package's own functions; wall time reported against the 2 min budget | pass | n/a | tests rule, plan A2 |

## 4. Validation-tier tests

Reproductions of published values belong in the validation tier (`.claude/rules/tests.md`), even where they run in milliseconds.

| # | Test | Expected | Tolerance | Source |
|---|---|---|---|---|
| VA1 | q* of CO2 and N2, single component, from the built adsorbent, for the 10 `v1-*` entries; T and P parsed strictly from the entries' `conditions`, failing on any mismatch | reference values | atol from the reference file | V1, Eq. (37), E1 |
| VA2 | Eq. (72) applied to `v8-energy-min` against `v8-energy-penalty` (M6: tests the conversion, not the model) | reference value | atol from the reference file | V8, M6 |

## 5. Reference values

None is missing for A2. Optional: the right-axis readings of Figures 12 and 13 ("Energy Penalty [%]": 7.5 at 100 kWh/t, 15.0 at 200 kWh/t, p. 4261), quoted in M6 but not in `test/reference/`, could give the energy-penalty conversion a second check; they are not needed, since VA2 and M7 suffice. Separately, the comments of `test/reference/haghpanah2013.toml` (line 19 and the V8 notes) still say "M5 to M7" where the spec now has M4–M6; no value is affected.

## 6. Departures, numerical choices and deviations

- **Quadrature.** The time integrals of Eqs. (62)–(69) use the right-endpoint rule on the solver's accepted steps, as conformance row 88 does for the moles. The paper integrates continuously. This is a discretisation choice (Q2).
- **Face values for Eqs. (66)–(69) and the exit velocity** (Q2):
  - valve steps: face volumetric flow F/c_up, which equals C_vΔP and needs no choice of R; face pressure the boundary ramp pressure;
  - adsorption: v̄ = 1 (Eq. 14), and P̄_0.5 from the signed SI Table 2 half-cell row, not the end-cell pressure, which would understate E_ads by about 1/(2N) of the inlet overpressure;
  - exit: v/v_0 = F/(ε A c_N)/v_0.
- **D005 understates an effect.** It gives about 5e-5 for "every term with R", but in an Arrhenius factor the relative R difference is multiplied by \|ΔU\|/RT, about 6 to 15: −8.2e-4 in b_CO2, −8.0e-4 in d_CO2, −3.5e-4 in b_N2. Its "negligible against any validation tolerance" is unsupported for V5 (atol 5e-5 on purity). D005 is revised accordingly. With Q1 decided, the isotherm no longer carries this offset; Mocca's gas law, c = P/(RT), keeps its own R.
- **Code locations for D001–D006** are added to those entries once the code exists; entries are revised in place under stable IDs (header of `docs/deviations.md`). Later inferred-input entries take the next free IDs.
- **One-cycle balance bound (C1).** Mocca's gas-balance convergence measure is \|R\|Δt divided by the cell's gas moles, with tolerance 1e-6, checked before each solve. StreamCT adds exactly F·y_up, and the uptake uses q itself. The cycle error of component i is therefore at most the summed residuals, B = 1e-6 × Σ_steps Σ_cells N_gas, plus rounding. Estimated relative size for CO2: about 2e-5.

## 7. Dependencies and scaffolding

- **ForwardDiff** joins `test/Project.toml` with a compat entry; it is already in `Manifest.toml` through Jutul. The wrapper returns Tuples, so StaticArrays does not become a dependency of `src/`.
- **Experiments:** `experiments/breakthrough.jl` and `experiments/cycle.jl`, each with a full config and a `_smoke` config, a `[departures]` table and a seed.
- **Provenance of departures:** decision 9 says provenance records the departures list. `start_run` (A1) gains a keyword argument for it; R7 gains the field, and a new test R19 checks that a non-empty list round-trips into `provenance.toml` as `[[departures]]` tables. `purity`, `recovery` and `productivity` are not exported, since Mocca exports the same names.

## 8. Questions, all decided (2026-12-01)

1. **R in the isotherm:** the wrapper evaluates Eqs. (37)–(39) itself with the spec's R = 8.314 (decision 3), not by delegating to Mocca's `DualSiteLangmuir`, whose Arrhenius factors use 8.3144598 and would shift the isotherm by about 8e-4. Mocca's `DualSiteLangmuir` remains a cross-check in I1. This changes the plan's A2 isotherm bullet.
2. **Energy and exit-velocity mapping:** as in Sec. 6. The face-value rules follow signed spec rows and are documented in the docstrings; the right-endpoint quadrature is logged as a deviation, like D003 and D004.
3. **U11 and the 7.9 note:** signed; τ in Eqs. (57)–(59) runs from the start of each step.
4. **D001 minimum cycle count:** none beyond the five consecutive cycles, so the earliest cyclic steady state is at cycle 5. Stated in D001.
5. **One-cycle balance bound:** \|E_i\| ≤ B + B_fp as derived in Sec. 6, for C1 and C2.
6. V1 and the V8 conversion are in the validation tier.
7. V1's T and P are parsed strictly from `conditions`.
8. Profile positions outside the outer cell centres give an error.
9. Mocca computes D_L (`dispersion_velocity = :adsorption`); T2 reads `p.parameters[:Bed]`.
10. ForwardDiff joins the test workspace.
11. Code names: `P_discharge`, `V_bed`, `t_cycle`, `energy_penalty`, `m_dot_CO2_emitted`, `P_plant`, `capture_fraction`, in `EnergyParameters`, citing M4 and M6.
12. Experiments `breakthrough.jl` and `cycle.jl`; `start_run` records the departures.
13. Superseding deviation entries take the next free IDs.
14. Gate G1 is met (Sec. 1).
15. No Figure 12 or 13 axis readings are added to `test/reference/`.
