# X2d test list: the productivity basis (M5) by an upper bound on recovered CO2

Status: verified, 2026-12-02; questions 1–5 decided. Analysis X2d of `docs/plans/haghpanah2013-reproduction.md` (Sec. 2, A5), for decision 8. The derivation it implements is `docs/derivations/haghpanah2013-x2d-productivity-bound.md`, verified on 2026-12-02.

Every test is first run against a deliberately wrong implementation or expected value, and the report says so.

## 1. Spec status

Every spec item the derivation uses is signed: Eq. (71), M5, U9, A4, E1, E3, E4, V8, V11 (signed 01/12/26), the five Table 6 rows at $`P_L`$ = 0.02, 0.03, 0.05, 0.07 and 0.1 bar (Sec. 8.6), Tables 2–4, Sec. 8.4, Eqs. (6), (8), (9), (13), (14), (35), (37), (38), (40), (54), (57), (58), (62)–(64), (66), (67), (A.2), (A.4), (A.8), Secs. 7.2, 7.6, 9.6, 9.7 (the source of $`y_{feed}`$ and $`t_{press}`$ at every row) and 10.3, U4, U5, U6 and U7. The derivation adds four assumptions, B1–B4, that no spec item proves. They are stated in its Sec. 4.6, and the output is conditional on them.

## 2. Spec item to code

New file `src/haghpanah2013/productivity_basis.jl`. It reuses `ColumnParameters`, `OperatingParameters`, `A`, `t_cycle`, `table6_operating` and `Haghpanah2013Isotherm`/`q_star` from A2, and does not load or call Mocca.

| Item | Code (proposed) | Notes |
|---|---|---|
| M5 (a), (b); Sec. 8.4 | `adsorbent_volume(c::ColumnParameters, basis::Symbol) -> Real` | `:bed` = $`\pi r_{in}^2 L`$, `:solid` = $`(1-\varepsilon)`$ times that, m³; any other symbol is refused |
| Eq. (71) inverted; U9; A4; Sec. 9.7; E3 (a); E4 (b) | `implied_CO2_per_cycle(Pr::Real, V_ads::Real, t_cycle::Real) -> Real` | mol; derivation Sec. 3 |
| E3 as printed (companion); Table 3 rule $`v_0 = v_{feed}`$, U6 | `implied_CO2_per_cycle_E3_printed(Pr::Real, V_ads::Real, t_cycle::Real, L::Real, v_0::Real) -> Real` | mol; $`n_{req}\cdot(L/v_0)`$ with $`L/v_0`$ in s; labelled as the rejected reading |
| B3; Eq. (6) | `bound_pressure(o::OperatingParameters, δ::Real) -> Real` | Pa; $`P_{max} = P_H(1+\delta)`$; refuses $`\delta < 0`$, since $`P_{max} < P_H`$ breaks B3 |
| Eqs. (8), (13), (14), (54); Table 4 via Sec. 9.7 $`y_{feed}`$; U6 | `adsorption_CO2_bound(o::OperatingParameters, c::ColumnParameters, T_min::Real, P_max::Real) -> Real` | mol; derivation Sec. 4.4; $`R`$ is `c.R` |
| Eqs. (37), (38), (A.4); Table 2; E1 (a) | `N2_solid_bound(iso::Haghpanah2013Isotherm, c::ColumnParameters, T_min::Real, P_max::Real) -> Real` | mol m⁻³ of adsorbent, the unit of `q_star`; $`q_{N_2}^{max}`$ of derivation Sec. 4.5, evaluated with the A2 isotherm's `q_star` at $`c_{CO_2} = 0`$, $`c_{N_2} = c_{max}`$, so the bound uses the same Eqs. (37)–(38) code as the model; $`c_{max}`$ uses `c.R`; refuses `c.R != iso.R`, naming both values in Pa m³ mol⁻¹ K⁻¹ |
| Secs. 7.2, 7.6; Eq. (9); U5 | `N2_inventory_bound(iso::Haghpanah2013Isotherm, c::ColumnParameters, T_min::Real, P_max::Real) -> Real` | mol; $`I_{N_2}^{max} = V_{bed}\left[\varepsilon c_{max} + (1-\varepsilon)\,q_{N_2}^{max}\right]`$ with $`q_{N_2}^{max}`$ from `N2_solid_bound`, derivation Sec. 4.5; same `c.R == iso.R` check |
| Derivation Sec. 4.6; Sec. 9.7 / U7 (iii) | `recovered_CO2_bound(o::OperatingParameters, c::ColumnParameters, iso::Haghpanah2013Isotherm, T_min::Real, P_max::Real, s::Real) -> Real` | mol; $`(1+s)`$ times the sum of the two feed terms; same `c.R == iso.R` check |
| Derivation Sec. 5 | `break_even_temperature(n_req::Real, o::OperatingParameters, c::ColumnParameters, iso::Haghpanah2013Isotherm, P_max::Real, s::Real; T_lo::Real, T_hi::Real, atol::Real) -> Real` | K; bisection, because $`n_{max}`$ is monotone in $`T_{min}`$; refuses a bracket without a sign change, naming the bracket in K (direct misuse; the run does not call it then) |
| Derivation Sec. 5 (one-sided outcomes, $`T^*`$ above $`T_{feed}`$) | `break_even_summary(n_req::Real, o::OperatingParameters, c::ColumnParameters, iso::Haghpanah2013Isotherm, P_max::Real, s::Real; T_lo::Real, T_hi::Real, atol::Real) -> NamedTuple` | The run's summary code. Evaluates $`n_{max}`$ at $`T_{lo}`$ and $`T_{hi}`$ first and returns both (mol). If $`n_{req} > n_{max}(T_{lo})`$, `T_star = "below T_lo"`: excluded unless the minimum temperature over the run is below $`T_{lo}`$. If $`n_{req} < n_{max}(T_{hi})`$, `T_star = "above T_hi"`: not excluded at any minimum temperature up to $`T_{hi}`$. Otherwise it calls `break_even_temperature` and returns $`T^*`$ in K. In every case `above_T_feed` is true exactly when $`n_{req} < n_{max}(T_{feed}, P_{max})`$, with $`T_{feed}`$ = `c.T_feed`, and means "not excluded": U5 starts the run at $`T_{feed}`$, so B3 cannot hold for $`T_{min} > T_{feed}`$ |
| Table 6 rows (Sec. 8.6; A4 and Sec. 9.7 for $`t_{press}`$ and $`y_{feed}`$; V11) | `table6_operating(P_L)` from A2, one call per row | the five rows with a productivity (question 2) |
| Run | `experiments/x2d_productivity_basis.jl`, `experiments/configs/x2d_productivity_basis.toml`, `..._smoke.toml` | Writes `n_max_grid.csv` (row, $`T_{min}`$, $`\delta`$, $`n_{max}`$) and `summary.toml` (per row: the productivity, its interval, its reference id and whether printed or digitised; per reading, case and $`\delta`$ at both ends of the interval: $`n_{req}`$ and the fields of `break_even_summary`, that is $`T^*`$ or its one-sided outcome, $`n_{max}`$ at $`T_{lo}`$ and $`T_{hi}`$, and `above_T_feed`) to its run directory. Takes seconds |

Config contents, which together determine the result:
- `[case]`: `spec = "haghpanah2013"`, `parameter_set = "table6"` (the A2 parameter set, one Table 6 row per $`P_L`$), and `reference_file = "test/reference/haghpanah2013.toml"`, the file the productivities are read from;
- the rows, each a $`P_L`$ with the reference id of its productivity (Sec. 7, questions 2 and 3);
- the readings (`bed`, `solid`);
- the $`T_{min}`$ grid, encoded explicitly as start 230 K, stop 298 K, step 1 K, with 298.15 K ($`T_{feed}`$) appended as the last point (question 4);
- the $`\delta`$ values, $`s`$, the bisection bracket and tolerance;
- `seed` (required by `start_run`, unused);
- the empty `[departures]` table of decision 9.

Checks on the rows, each refused with an error that names the offending id, key or value:
- the run parses `P_L = <x> bar` from the reference entry's `conditions` field and refuses a mismatch with the row's $`P_L`$, naming both;
- an unknown reference id; an entry with `excluded` set; an entry whose `unit` is not `mol/(m3 s)`; an entry with `rtol` other than 0, since the interval is $`\mathrm{Pr} \pm \mathrm{atol}`$ (question 2);
- an unknown reading; duplicate rows; a row at a $`P_L`$ with no productivity entry (0.005 or 0.01 bar).

## 3. Fast-tier tests (`test/haghpanah2013/productivity_basis.jl`)

| # | Test | Expected value, tolerance | Source |
|---|---|---|---|
| PB1 | `adsorbent_volume` at the spec parameters; an unknown basis | `:bed` = $`\pi r_{in}^2 L`$, `:solid` = $`(1-\varepsilon)\pi r_{in}^2 L`$, written in the test, rtol 1e-14 (round-off); throws, naming the symbol | M5; Sec. 8.4; closed form |
| PB2 | `implied_CO2_per_cycle` on synthetic values; ratio of the two readings at the spec parameters | product, rtol 1e-14; ratio $`1/(1-\varepsilon)`$, rtol 1e-14 | Eq. (71); closed form |
| PB3 | `implied_CO2_per_cycle_E3_printed` | `implied_CO2_per_cycle` times $`L/v_0`$, rtol 1e-14 | E3; closed form |
| PB4 | `adsorption_CO2_bound` on synthetic values; doubling `P_max`; doubling `T_min` | $`y\,\varepsilon A v t P/(RT)`$ written in the test with $`R`$ = `c.R`, rtol 1e-14; doubles; halves (both rtol 1e-14) | derivation 4.4; closed form |
| PB5 | `N2_solid_bound` and `N2_inventory_bound` at the spec parameters, against the closed forms of derivation 4.5 ($`q_{N_2}^{max}`$ and $`I_{N_2}^{max}`$) written independently in the test from Table 2, Eq. (38) and $`\rho_s`$ (not via `q_star`) | rtol 1e-12 (round-off in `exp`) | Eqs. (37), (38); E1 (a); closed form |
| PB6 | Henry limit: `P_max` small enough that $`b c \approx 10^{-6}`$ | `N2_solid_bound` equals $`\rho_s q_{sb}\,b c`$, rtol 1e-5 (first-order remainder $`b c`$, times 10 for margin) | Eq. (37), limit $`b c \to 0`$ |
| PB7 | Saturation limit: `T_min` low enough that $`b c \approx 10^{6}`$ | `N2_solid_bound` equals $`\rho_s q_{sb}`$, rtol 1e-5 (remainder $`1/(bc)`$, times 10 for margin) | Eq. (37), limit $`b c \to \infty`$ |
| PB8 | `q_star` of the A2 isotherm for N2 on a grid of $`c_{CO_2} \in [0, c_{max}]`$, $`c_{N_2} \in [0, c_{max}]`$, $`T \ge T_{min}`$ | every value at or below `N2_solid_bound(iso, c, T_min, P_max)` (exact comparison; the bound is attained only at $`c_{CO_2} = 0`$, $`c_{N_2} = c_{max}`$, $`T = T_{min}`$) | derivation 4.5; invariant |
| PB9 | Monotonicity of `recovered_CO2_bound` on a grid | strictly decreasing in `T_min`, strictly increasing in `P_max` | derivation 4.6; invariant |
| PB10 | `recovered_CO2_bound` | $`(1+s)`$ times (PB4 term $`+\ y/(1-y)`$ times PB5 inventory), rtol 1e-14; with $`s = 0`$, the plain sum | derivation 4.6; closed form |
| PB11 | `break_even_temperature` with $`n_{req}`$ set to `recovered_CO2_bound` at a chosen $`T_{ref}`$ = 280 K | returns $`T_{ref}`$ within `atol` = 1e-6 K, the bisection tolerance | construction; analytical |
| PB12 | `break_even_temperature` with $`n_{req}`$ outside the bracket's range | throws, naming the bracket in K | julia-code rule: validate at the boundary |
| PB13 | Input validation: non-positive `T_min`, `P_max`, `Pr`, `V_ads`, `t_cycle`, `L`, `v_0` (E3 companion) and `n_req`; negative `s`; negative $`\delta`$ in `bound_pressure`; `T_lo >= T_hi`; non-positive `atol`; `c.R != iso.R` | throws, naming the value and its unit (both values of $`R`$ for the last) | julia-code rule; B3; decision 3 |
| PB14 | Type stability of every new function | `@inferred` passes | julia-code rule |
| PB15 | One-sided outcomes of `break_even_summary`, on $`n_{req}`$ constructed from `recovered_CO2_bound`: slightly above $`n_{max}(T_{lo})`$, slightly below $`n_{max}(T_{hi})`$, and inside the range | `T_star` is `"below T_lo"`, `"above T_hi"` and a number equal to `break_even_temperature` at that $`n_{req}`$ (exact), respectively; the returned $`n_{max}(T_{lo})`$ and $`n_{max}(T_{hi})`$ equal `recovered_CO2_bound` at the bracket ends (exact); no throw in the one-sided cases | derivation Sec. 5; construction |
| PB16 | `above_T_feed` of `break_even_summary`, on $`n_{req}`$ constructed slightly below and slightly above $`n_{max}(T_{feed}, P_{max})`$, including one $`n_{req}`$ that gives `"above T_hi"` | true exactly when $`n_{req} < n_{max}(T_{feed}, P_{max})`$, with $`n_{max}`$ from `recovered_CO2_bound` | derivation Sec. 5; U5; construction |
| PB17 | Config handling: missing key and unknown key (including `spec`, `parameter_set`, `reference_file`); non-empty `[departures]`; a row whose reference entry's `conditions` gives another $`P_L`$; an unknown reference id; an entry with `excluded` set; a `unit` other than `mol/(m3 s)`; `rtol` other than 0; an unknown reading; duplicate rows; a row at 0.005 or 0.01 bar (no productivity); a missing `[execution]` table or key, an unknown key in it, or a thread count that is not a positive integer; a `julia_threads` other than the running process's, refused by `main` before any run directory | each refused, naming the key, id or value (both $`P_L`$ values for a mismatch, both thread counts for `julia_threads`) | experiments rule; decision 9; Sec. 7, questions 2 and 3; A2b W7 |
| PB18 | The full config `experiments/configs/x2d_productivity_basis.toml` loads and passes every check of PB17 | five rows, at 0.02, 0.03, 0.05, 0.07 and 0.1 bar; the $`T_{min}`$ grid starts at 230 K, steps by 1 K to 298 K and ends at 298.15 K (exact) | Sec. 7, questions 2 and 4 |
| PB19 | Smoke run of `experiments/x2d_productivity_basis.jl` with the smoke config (two rows: 0.02 and 0.1 bar), as a temporary copy with this session's `julia_threads` (`smoke_session_config`), `RESULTS_ROOT` under `mktempdir()` | run directory with config copy, provenance, `n_max_grid.csv` and `summary.toml`; for each row the productivity, its interval ends and its `obtained` field equal the reference entry's `value` ± `atol` and `obtained`, read in the test with `load_reference` (exact); `n_max_grid.csv` covers every $`T_{min}`$ and $`\delta`$ of the smoke config, and several of its rows equal `recovered_CO2_bound` called directly (exact); each $`n_{req}`$ in `summary.toml` equals `implied_CO2_per_cycle` or `implied_CO2_per_cycle_E3_printed` called directly (exact); the E3-printed companion at 0.1 bar is recorded one-sided (`"below T_lo"`; the checks of the draft estimated its $`n_{req}`$ well above $`n_{max}`$ at 150 K), so the smoke run exercises that path | experiments rule; smoke; derivation Sec. 5 |
| PB20 | Interval ends: $`T^*`$ at $`\mathrm{Pr} - \mathrm{atol}`$ and $`\mathrm{Pr} + \mathrm{atol}`$ for one case of the 0.02 bar row, read from the PB19 smoke run's `summary.toml`; the test asserts that both are numbers | each equals `break_even_temperature` called directly at that $`n_{req}`$ (exact); $`T^*(\mathrm{Pr} + \mathrm{atol}) < T^*(\mathrm{Pr} - \mathrm{atol})`$, because a larger required amount needs a colder bed | derivation Sec. 4.6, monotonicity |
| PB21 | Corners of the interval (question 5) for one row and case: $`T^*`$ at all eight combinations of Pr ± atol, $`v_{feed}`$ ± h and $`P_H`$ ± h, computed directly in the test | the run's lowest and highest $`T^*`$ equal the minimum and maximum over the eight (exact, same code path), and are attained at the two corners named in question 5 | derivation Sec. 4.6, monotonicity in $`v_{feed}`$, $`P_H`$ and $`\mathrm{Pr}`$ |

Test ids are PB1–PB20, so that they do not clash with the plan's analyses X1–X3 or the derivation's assumptions B1–B4.

The quality checks (`test/style.jl`, Aqua, JET) cover the new file without changes.

## 4. Validation-tier tests

None. X2d reproduces no published value. Its output goes to decision 8, not into a test.

## 5. Reference values

None missing. The productivities and their tolerances are read from `test/reference/haghpanah2013.toml`: `v8-productivity` (0.02 bar) and `v11-productivity-pl0.03bar`, `-pl0.05bar`, `-pl0.07bar` and `-pl0.1bar`. Nothing is added to `test/reference/`.

## 6. Departures, numerical choices and deviations

- No departure from the cited method: X2d evaluates spec equations and the derivation's bound, and does not simulate the model.
- **Numerical choice:** bisection for $`T^*`$, with the tolerance in the config. It is not a deviation.
- No entry in `docs/deviations.md`. B1–B4 are assumptions of the analysis, not changes to the model, and are stated with its result.

No new dependency. `Project.toml` and `Manifest.toml` do not change.

## 7. Open questions

1. **Go ahead with X2d in this conditional form?**
   - The checks on the first draft showed that the result depends on B3, the minimum temperature, which no verified item bounds.
   - Reading (a) is excluded only if the bed stays above a break-even temperature somewhat below the feed temperature. Reading (b) is never excluded.
   - The analysis is also joint with E3, H1 and E1/$`\rho_s`$. Options:
     - (a) run it as drafted, reporting break-even temperatures, and add later, as labelled model output, the minimum temperature of a simulation at this row (after A2b);
     - (b) drop X2d and decide M5 on the other evidence (ward2022 U2);
     - (c) look for a tighter bound first.

   Recommendation: (a). It is cheap. It states exactly what would have to be true for (a) to be excluded. With U2 it gives two independent lines of evidence for decision 8.

   **Decided on 2026-12-02: (a).** X2d runs as drafted, reporting break-even temperatures. The minimum temperature of a simulation at this row is added after A2b, labelled as model output.

   Note (the decision is unchanged): the two statements in the context above, on where readings (a) and (b) break even, are hand estimates at the 0.02 bar row under E3 (a) only. They do not cover the E3-as-printed companion or the four rows added by question 2, and they are superseded by the run. Whether the simulated minimum temperature is added at all five rows, not only at 0.02 bar, is a proposal to be put after A2b, not part of this decision.
2. **Rows.** The plan names the 0.02 bar row, the only one with a printed productivity (V8). The V11 entries give digitised productivities for the 0.03–0.1 bar rows. Using them adds four rows, each with the entry's digitisation tolerance carried as an interval on $`\mathrm{Pr}`$, and a reading excluded at several rows is stronger evidence. Recommendation: include them, labelled as digitised.

   **Decided on 2026-12-02: include all five rows.** The rows are 0.02 bar (`v8-productivity`, printed) and 0.03, 0.05, 0.07 and 0.1 bar (`v11-productivity-pl*`, digitised). At 0.02 bar the printed V8 value is used, not the digitised V11 point. Every row carries $`\mathrm{Pr} \pm \mathrm{atol}`$ from its reference entry: half the last digit for V8, the digitisation tolerance for V11. $`n_{req}`$ and $`T^*`$ are reported at both ends of that interval. The rows at 0.005 and 0.01 bar have no productivity and are not used.

   Note (the decision is unchanged): the run refuses an entry with `rtol` other than 0, naming its id, so that the interval $`\mathrm{Pr} \pm \mathrm{atol}`$ cannot silently be too narrow. Whether the rounding of the Table 6 operating values is also carried is question 5.
3. **Source of the productivity in the run.** Read it from `test/reference/` by id, or type it into the config with its source in a comment. Recommendation: by id, so that the value exists in one place.

   **Decided on 2026-12-02: by id.** The config lists one reference id per row. The run reads `value`, `atol` and `obtained` through `load_reference` and records the id in `summary.toml`. It only reads `test/reference/`.
4. **Grids.** Proposed: $`T_{min}`$ from 230 K to 298.15 K in 1 K steps; $`\delta \in \{0, 0.01, 0.02, 0.05\}`$; $`s`$ = 0.005; bisection bracket [150 K, 400 K], `atol` 1e-6 K. These set the range of the report, not a physical value. Recommendation: as proposed.

   **Decided on 2026-12-02: as proposed.**

   Note (the decision is unchanged): 1 K steps from 230 K do not land on 298.15 K. The config therefore encodes the grid explicitly as 230 K to 298 K in 1 K steps with 298.15 K ($`T_{feed}`$) appended, and PB18 checks that the grid ends at 298.15 K. Where the bracket gives no root, the run records a one-sided outcome instead of $`T^*`$, and a $`T^*`$ above $`T_{feed}`$ is flagged as not excluded (Sec. 2, `break_even_summary`; derivation Sec. 5). The bracket itself stays [150 K, 400 K].
5. **Rounding of the Table 6 operating values.** Table 6 prints $`t_{ads}`$, $`t_{bd}`$, $`t_{evac}`$ to 0.01 s, and $`P_I`$, $`P_H`$ and $`v_{feed}`$ to 0.01 bar or 0.01 m s⁻¹. The productivity already carries an interval (question 2). Of the operating values, $`v_{feed}`$ matters most: it enters the adsorption term linearly, and its relative rounding (half of 0.01 m s⁻¹) grows as $`v_{feed}`$ falls, from below 1 % at 0.02 bar to several per cent at 0.1 bar ($`v_{feed}`$ = 0.11 m s⁻¹). The step times are printed to four or five significant figures and $`P_H`$ to three. Options:
   - (a) carry half the last printed digit of $`v_{feed}`$ and $`P_H`$ as intervals too, and report $`T^*`$ at the combination of interval ends that gives the widest range;
   - (b) use the operating values as printed, as the V7 validation does, and state that their rounding is not carried.

   Recommendation: (a). It costs nothing at run time. At the low-$`v_{feed}`$ rows the rounding of $`v_{feed}`$ is comparable to the digitisation tolerance on $`\mathrm{Pr}`$, so leaving it out would understate the uncertainty there. The step times are left as printed, because their relative rounding is far below that of $`\mathrm{Pr}`$.

   **Decided on 2026-12-02: (a).** $`v_{feed}`$ and $`P_H`$ carry half their last printed digit, 0.005 m s⁻¹ and 0.005 bar (500 Pa), as intervals; the step times are used as printed.

   Note (the decision is unchanged): $`n_{max}`$ increases with $`v_{feed}`$ and $`P_H`$, and $`n_{req}`$ does not depend on them except in the E3-as-printed companion, where it falls as $`v_{feed}`$ rises. $`T^*`$ therefore increases with $`v_{feed}`$ and $`P_H`$ and falls with $`\mathrm{Pr}`$. Its range is spanned by two corners: (Pr − atol, $`v_{feed}`$ + h, $`P_H`$ + h) for the highest $`T^*`$ and (Pr + atol, $`v_{feed}`$ − h, $`P_H`$ − h) for the lowest. The run evaluates both corners and records them, with the corner values, in `summary.toml`. The half-digits are config keys with their source (the printed precision of Table 6). The perturbed operating values are built as copies of `table6_operating(P_L)`; they are not config departures, and `[departures]` stays empty.
