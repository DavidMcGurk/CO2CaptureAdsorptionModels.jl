# Test lists for official-run items 1, 2 and 4

Status: for approval, 2026-12-23. Written against main at 2692ee2. Every decision is answered (2026-12-23) except items 7b and 4 decision 6, which waits for the pai2021 spec; the answers are recorded in the plan amendment of 2026-12-23 (`docs/plans/mpc-official-runs.md` Secs. 6.1, 6.2, 6.4).

These are the test lists that `docs/plans/mpc-official-runs.md` Sec. 6 ("Needed later") asks for, for item 1 (Table 6 reproduction at the seen rows, Sec. 6.1), item 2 (input authority at the nominal point, Sec. 6.2) and items 7b and 4 (plant reference and energy range at fixed purity, Sec. 6.4). Item 3 waits for the MPC session's harness phase B.

Each section has the same parts: the test tables (expected value, tolerance, source, tier), the decisions that change what is built (each with a recommendation; rows written to the recommended option are marked), the items recorded without asking, what is blocked, the reference values needed, the plan amendment the section needs, and the planned mutation checks. Decision labels are local to their section: item 1 uses Q1 to Q6, items 2 and 4 use numbers.

"The 15 Dec draft" is the pre-approval draft of the plan (15 Dec), whose test rows (T6-1 to T6-4, IA1 to IA6, ER1 to ER2) the approved plan names but did not keep; the lists below give their current meanings.

No code is written for any item until its list is approved and its decisions are recorded in a dated amendment of the plan.


## Item 1: Table 6 reproduction at the seen rows (plan Sec. 6.1)

**Scope.** This list covers what plan Sec. 6.1 "Needed later" asks for. It is limited to the 0.02 and 0.07 bar rows (plan decision 2 of 2026-12-15):
- a new level set and its configs for the 0.02 bar fine steps, and a committed batch for the 0.02 bar rerun;
- observable-map rows at 0.02 bar for V7, V8 and V11;
- a report config `experiments/configs/table6_report.toml` for `experiments/x1_report.jl`;
- a new output `gap.csv` (criteria T1, T3 and T4, and T2 under Q4), with Ward and Pini's values beside each row.

All tests are fast tier. They use fabricated run directories and no Mocca simulation, except the `Mocca.cycle_schedule` calls the existing helpers already make. The runs themselves are not tests.

**IDs.** T6-1 to T6-4 keep the meanings of the 15 Dec draft (configs, map, `gap.csv` closed forms, refusals), restricted to the two rows. T6-5 to T6-12 are new. `grep -rn "T6-" test/` returns nothing. The A2 IDs T1 to T3 in `test/haghpanah2013/transport.jl` (:104, :121, :147) are a different family. The new test file header says so. The plan's T1 to T4 are criteria, not tests.

**Names used below.** Q1 to Q5 are this list's open decisions. "Plan decision 2" is the 2026-12-15 scope decision. "Decision 1" is the reproduction plan's atol/3 rule. New set name: `TRF` (0.02 bar fine steps). Report combination at 0.02 bar: `C_table6_002`, with sequences `TN_pl0.02bar` (rerun N sequence), `TT_pl0.02bar` (the shared run alone, as `NT` in `plant_convergence_report.toml`), `TTF_pl0.02bar` (1/8, 1/16, 1/32 s) and `TT4_pl0.02bar` (1/8 to 1/64 s, reported only, Q2 (b)). Amended 2026-12-26: Q2's trigger fired (2026-12-26, Q2 below), so (a) applies at both rows: `TTF_pl0.02bar` is 1/8, 1/16, 1/32 and 1/64 s, and `TT4_pl0.02bar` is not used.

**`[[gap]]` schema** (needed by T6-4 and T6-5):
- `point`: a map point label, `table6_002` or `table6_007`;
- `combined`: a `[[combined]]` name;
- `plant_ncells` (1) and `plant_max_dt` (s): the plant pair;
- `entries`: reference ids of the map at that point;
- `reported_beside` (optional, Q2 (b) only; not used by `table6_report.toml` since Q2 (a) applies, 2026-12-26, but kept in the schema, which supports both layouts): names of `[[sequences]]` at `point` that are reported beside the row and not combined, e.g. `["TT4_pl0.02bar"]`. `gap.csv` reads each one's class from `refinement.csv` by this name;
- `[[gap.beside]]`: `entry` (a gap entry) and `ids` (ward2022 ids).
- The Ward file path is a new optional `[inputs]` key, `beside_reference_file`. It is required when any `[[gap.beside]]` exists.

**`gap.csv` columns:** combined, point, row_label, id, unit, bound, basis, reference_value, atol, plant_ncells, plant_max_dt_s, plant_run, plant_commit, plant_manifest_sha256, plant_value, plant_meets_bound, finest_ncells, finest_max_dt_s, finest_run, finest_commit, finest_manifest_sha256, finest_value, e_d, finest_bar, finest_missing_parts, estimate, gap, bar, missing_parts, within_atol_over_3, smallest_pair, smallest_pair_met, band, t3_flag, then per Ward colour (blue, orange): id, value, atol, label, basis; and note.

Amended 2026-12-24: `finest_bar` and `finest_missing_parts` added. They are targets.csv's `newton` row at the finest pair with a run, the bar and missing parts F18's band uses (T1, amended 2026-12-23), so the band can be recomputed from its row; `bar` and `missing_parts` stay at the plant pair, for `within_atol_over_3`. **Answer (user, 2026-12-24): (a), add the two columns.**

### A. Configs: `tools/x1_levels.toml` to `tools/x1_configs.jl` to `experiments/configs/x1/`, and the batch
File: `test/x1_configs.jl`, group `core`.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| T6-1 (a) | Regeneration from the committed level file with set `TRF` | EB22 still reproduces `experiments/configs/x1/` and `run_list/x1_runs.toml` byte for byte. EB22's two hard-coded counts (test/x1_configs.jl:378, :390, comments :375, :382) and M22's two (:421 committed configs, :438 run list; header comment :413) change from 82 to 85: 82 plus the three `TRF` levels at `table6_002`, (400, 1/16), (400, 1/32) and (400, 1/64 s). Under Q2 (a) the count is 86, with (400, 1/64 s) at `table6_007` added. The comment beside each count names the plan amendment that adds `TRF`. (Q2) Amended 2026-12-26: Q2's trigger fired (2026-12-26, Q2 below), so (a) applies at both rows; the count is 86, the fourth `TRF` level being (400, 1/64 s) at `table6_007`. | exact | plan Sec. 6.1, Method bullet 2 and the 1/64 s rule; D004 (NT4 resolved for purity) | fast |
| T6-1 (b) | Each `TRF` config is TR's (400, 1/8 s) config with only the step changed | Its parsed TOML equals that of `x1_tr_newton_n400_dt8_pl0.02bar.toml` in every key except `numerics.max_dt` and `numerics.first_dt`. The set of `max_dt` values is {1/16, 1/32, 1/64} s, all exact binary fractions. `first_dt` equals `first_dt_factor` times `max_dt`, with the factor read from the level file. Amended 2026-12-26 (Q2 (a)): this holds for the three `TRF` configs at 0.02 bar. The fourth, at 0.07 bar, parses equal to `x1_ctf_newton_n400_dt16_pl0.07bar.toml` in every key except `numerics.max_dt` (1/64 s) and `numerics.first_dt` (the factor times `max_dt`), with `case.P_L` read from the level file's `table6_007` point. | exact (parsed values) | plan Sec. 6.1, Method bullet 2; level file `first_dt_factor` | fast |
| T6-1 (c) | The same numerics as X1's fine steps at 0.07 bar | The 1/16 s and 1/32 s configs equal `x1_ctf_newton_n400_dt16_pl0.07bar.toml` and `..._dt32_pl0.07bar.toml` in every parsed key except `case.P_L`. That key reads 2000.0 Pa against 7000.0 Pa, both read from the level file's `points` tables. | exact | plan Sec. 6.1, Method line ("X1 error methods unchanged"); D018 | fast |
| T6-1 (d) | The committed batch `experiments/configs/x1_trf/batch.toml` (hand-listed, as `x1_tw/batch.toml` and `x1_fine/batch.toml`) | Its members equal, as a set, the `config` of each `run_list/x1_runs.toml` entry with set `TR` or `TRF` at `parameter_set = "table6"` and P_L 2000 Pa, read from the run list. Each member appears once, with `script = "experiments/css_cycle.jl"` and `replicates = 1`. No member is at another P_L. Under Q2 (a) (2026-12-26) `TRF`'s 0.07 bar config is in its own batch, T6-1 (f), because this batch has run. | exact (sets of paths) | plan Sec. 6.1 bullet 2; level file comment :94-95 (per-set batches); x1_tw precedent | fast |

The new configs need no new script-check test. EB23 (`check_by_scripts`, test/x1_configs.jl:315-345, called at :406) runs `css_cycle.jl`'s checks at the current commit on every config the level file generates, so it covers them.

### B. Observable map: `tools/x1_observables.toml` (extends EB10's `expected_map_row`)
File: `test/haghpanah2013/x1_observables.jl`, group `haghpanah2013`.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| T6-2 (a) | The seven 0.02 bar entries are mapped | `v7-energy-pl0.02bar`, `v7-purity-min-pl0.02bar`, `v7-recovery-min-pl0.02bar`, `v8-energy-min`, `v8-productivity`, `v8-energy-penalty` and `v11-productivity-pl0.02bar` each appear once as an `[[observables]]` row and never as `[[not_covered]]`. Each row has source `performance`, kind `performance`, cycle `d001` and class `limit`. The columns are `E_T_J_per_kg`, `purity`, `recovery`, `E_T_J_per_kg`, `productivity_mol_m3_s`, `energy_penalty` and `productivity_mol_m3_s`. The two productivity rows have basis `M5 (a)`. The expected point comes from the reference entry, not from a typed value: the `-pl0.02bar` suffix, or for `v8-*` the `P_L = 0.02 bar` in `conditions` (haghpanah2013.toml:2390, :2403, :2416), maps to `table6_002`. | exact | reference ids, read with `load_reference`; spec V7, V8, V11, M4, M5, M6 (verified; spec :853); map default 16 as amended by M16 | fast |
| T6-2 (b) | The seen/unseen partition is kept | Every V7 and V11 entry at 0.005, 0.01, 0.03, 0.05 and 0.1 bar stays `[[not_covered]]`. Its reason cites question 12 and plan decision 2, and also D006 for an entry the reference file excludes, as `expected_not_covered_reasons` requires today (x1_observables.jl:131-144). No `[[observables]]` row has a Table 6 point other than `table6_002` or `table6_007`. EB10's count still holds: mapped plus not covered equals the X1 targets. | exact | plan decision 2; D006; reproduction plan :27-33 | fast |

### C. `gap.csv` two-sided entries (energy, productivity, energy penalty): closed forms
File: new `test/haghpanah2013/table6_gap_report.jl`, group `haghpanah2013`, listed after `x1_fine_time_report.jl`. Helpers go in `table6_gap_report_helpers.jl`, which holds no test sets.

Fixtures. `eb24_tau` and `eb24_offset` (x1_refinement_report_helpers.jl:28-38) take a `P_L` argument in Pa. They now hard-code `table6_operating(7000.0)`. Each entry e's runs use φ = c_e + s_e (A h + B τ + K τ²), with A = EB24_A, B = EB24_B (x1_refinement_report_helpers.jl:12-13) and K = EB38_K (x1_fine_time_report.jl:20), as in EB38 (x1_fine_time_report.jl:6-12). The tight run differs from the T* run by s_e × EB24_NOISE. N = 20, 40, 80 at 1 s; a fine set of 1, 0.5 and 0.25 s at N = 80. At `table6_007` the time sequence is 4, 2, 1 s (TT layout). At `table6_002` it is the shared run alone (PG layout). The solver floor is a tolerance-set pair at the `table6_007` fixture point, borrowed at `table6_002` (D016). The plant pair is set in `[[gap]]` as (40, 1 s). τ_a < τ_b are the fine set's two finest step measures at N = 80 at the row's P_L. They come from `Mocca.cycle_schedule`, as `eb24_tau` computes them.

Scale per entry. The unscaled constants give bars of about 1e-2 to 3e-1, far below atol/3 of the energy entries (6 J/kg; 600 J/kg for v8-energy-min). So each entry carries its own scale s_e (in the entry's unit): s_e = f_e × atol_e / (3 b̂(40, 1 s)). Here b̂ is the unscaled closed-form bar at the plant pair (T6-3 (b) with s_e = 1), atol_e is read from the reference file, and f_e is 0.9 or 1.1. At each row at least one entry has f_e = 0.9 (plant pair within atol/3) and one has 1.1 (not within). c_e is placed near the entry's reference value, read from the file (T6-3 (c) fixes it exactly). Before the report runs, the helper asserts two things for every entry. First, the first pair in the order fails atol/3 and some pair meets it, so `smallest_pair` is neither the first pair nor the fallback. Second, s_e K τ_a τ_b ≥ 1e3 tol_e.

Tolerance for every closed form in C: absolute tol_e = 1e-12 × |reference value| in the entry's unit, rtol 0. Float64 spacing at |c_e| ≈ |reference| is about 2.2e-16 |c_e|, so tol_e allows about 4500 ulps. That covers round-off over a few dozen operations with cancellation in `gap` and `e_d`. It is a chosen bound, not round-off itself: Float64 round-off at 1.4e6 J/kg is about 3e-10 J/kg per operation. The order iteration's fixed point (1e-12, EB38 :264) acts on the order and moves e_space by less than 1e-12 e_space. EB38's tolerance (rtol 1e-8, atol 1e-10, :265) is not reused, because it covers values of order 30 only. With the guard s_e K τ_a τ_b ≥ 1e3 tol_e, the tolerance separates c_e − s_e K τ_a τ_b from c_e, and from the finest value with no e_d subtracted.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| T6-3 (a) | Estimate and gap (T1) | `estimate` = φ(finest pair with a run) − that pair's `e_d` = c_e − s_e K τ_a τ_b. The space part cancels exactly, and the capped fine limit carries −K τ_a τ_b (EB38 header). This holds at both rows. `gap` = estimate − reference value, signed, in the entry's unit. | tol_e, as stated above | F18 claim (findings :204), to be logged; eca2019 Eqs. (4), (8)-(10); D018 | fast |
| T6-3 (b) | Bar and decision 1's fields at the plant pair, from closed forms | `bar` = s_e [A h(40) + e_time(τ(80, 1 s))] + noise, where e_time(τ_j) = B τ_j + K τ_j² + K τ_a τ_b, and noise = \|φ(tight) − φ(T*)\| from the fixture (EB38 :295-296 pattern). `within_atol_over_3` = (bar ≤ atol/3), computed in the test with atol from the reference file. At each row it is true for the f_e = 0.9 entry and false for the 1.1 entry. `smallest_pair` and `smallest_pair_met` come from the closed-form bars over the fixture pairs, ordered by N/max_dt then N (EB38 `smallest`, :403). At every entry `smallest_pair` is not the first pair in the order. A separate wiring check, labelled as such, finds these fields bitwise equal to `targets.csv`'s `newton` row at the same pair. | tol_e for the closed forms; wiring exact | decision 1; X1 plan default 12; EB38 | fast |
| T6-3 (c) | F18 band thresholds | c_e is set so that \|gap\| = (atol + bar_finest)(1 ± 1e-2). The + case gives `band` = "not numerical". The − case gives "within band" (strict >). | margin 1e-2 relative. At 0.07 bar energy this is at least 0.18 J/kg, about 1e5 times tol_e (1.4e-6 J/kg). | plan T1 wording; F18, to be logged | fast |
| T6-3 (d) | Route at 0.07 bar | The 0.07 bar fixture has a Newton–plain twin at the finest pair (TC_finest layout), so `targets.csv` has both `newton` and `plain` rows. `gap.csv` copies the `newton` row only. A mutation that reads the `plain` row fails. This is a fixture test and holds under either answer to Q1 (ii). | exact | plan Sec. 6.1 "Newton route"; D010; x1_report.toml:306-314 | fast |
| T6-3 (e) | Row label and basis | Every row has `row_label` = "calibration fit (seen row)". The productivity rows have `basis` = `M5 (a)`, read from the map row. Other rows leave `basis` empty. | exact | reproduction plan :28; plan decision 2; plan Sec. 2.1 (basis column until decision 8) | fast |

### D. Refusals at the boundary of `[[gap]]`
File: `table6_gap_report.jl`.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| T6-4 | Refusals | Each case raises an `ArgumentError` naming the value (and its unit where it has one). No run directory is written. The cases:<br>(i) a `point` outside the constant `GAP_POINTS = ("table6_002", "table6_007")`, e.g. `table6_003`, with a message naming the point and plan decision 2. A separate check finds `GAP_POINTS` among the level file's point labels;<br>(ii) a combination whose runs sit at another point than `point`, with a message naming the run, its point and its P_L in Pa (e.g. "3000.0 Pa"). The 0.005 bar row cannot be built: `table6_operating`'s D006 refusal stays covered by P6 (parameters.jl:423-432);<br>(iii) an entry id that is not a map row at `point` with an atol, e.g. `v7-energy-pl0.07bar` in the 0.02 bar row (both points named);<br>(iv) a reference `bound` that is neither absent nor `"lower"` (id and value named);<br>(v) a plant pair (N, max_dt in s) that is not a run of the combination's space or time levels;<br>(vi) a `combined` that names no `[[combined]]` entry;<br>(vii) a beside id that is absent from the ward2022 file;<br>(viii) a beside id whose unit differs from the gap entry's (both units named);<br>(ix) a beside id from another Table 6 row than `point`, e.g. `v1-productivity-blue-pl0.07bar` in the 0.02 bar row. The row is read from the id suffix and from `conditions`;<br>(x) `beside_reference_file` that is absent, or outside `test/reference/`;<br>(xi) `[[gap.beside]]` without `beside_reference_file`;<br>(xii) an unknown key in `[[gap]]` or `[[gap.beside]]`;<br>(xiii) a `reported_beside` name that is not a `[[sequences]]` entry, or whose runs sit at another point than `point` (name, run and point named). Kept as it is under Q2 (a) (2026-12-26): it is a fixture test, and the `reported_beside` key and its checks stay supported by the code. | exact (exception type, message contains) | julia-code rule (inputs checked at the boundary); plan decision 2; D006 | fast |

### E. The committed report config `experiments/configs/table6_report.toml`
File: `table6_gap_report.jl`. It reads both committed configs and no `results/`.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| T6-5 (a) | 0.07 bar is X1's configuration, rerun (Q1 (i) (c)) | These parse equal to the entries of the same name in `experiments/configs/x1_report.toml` in every key except `runs`: `[[sequences]]` TN, TT, TTF; `[[tolerance_sets]]` FP_newton_table6; `[[combined]]` C_table6 (time sequence TT); and `[plant]`. Each entry's `runs` has the same length as X1's, and runs shared between entries (the (400, 1/8 s) run) are shared in the same positions. Each run's `config.toml` parses equal to that of the X1 run in the same position, and each run's `provenance.toml` commit is one commit, not any X1 run's commit. Under Q1 (ii) carry-over, `[[newton_plain]]` TC_plant and TC_finest follow the same rule. Under Q1 (ii) leave-out, they are absent from `table6_report.toml`. No run ID is typed into the test. (Q1)<br>**Answer (user, 2026-12-26): `[plant]` is left out of `table6_report.toml`, so T6-5 (a) is amended to have no `[plant]`.** It only feeds `plant.csv`, X1's plant-numerics study, and `gap.csv` reads its plant pair from `[[gap]]`; the same reasoning as Q1 (ii) (b). For the follow-up config PR.<br>**Answer (user, 2026-12-26): the clauses on each rerun run's `config.toml` and provenance commit are checked against a tracked snapshot written by a tool (precedent: `iso_purity_configs.jl` `snapshot_inputs`).** The snapshot holds each rerun's config SHA-256 and commit, and the config SHA-256 of the X1 run in the same position. T6-5 (a) checks the snapshot. For the follow-up config PR.<br>Under Q2 (a) (2026-12-26), TTF at 0.07 bar has four runs against X1's three: its first three are in X1's positions and the fourth is the `TRF` (400, 1/64 s) run at 0.07 bar, which has no X1 run in its position (see T6-5 (c) and Q6). | exact | plan Sec. 6.1, Method bullet 1; Q1 | fast |
| T6-5 (b) | X1 error methods unchanged | `[refinement]`, `[noise_floor]`, `[peclet]` and the keys `observable_map` and `reference_file` of `[inputs]` equal `x1_report.toml`'s, as parsed values. `beside_reference_file` = `test/reference/ward2022.toml`. | exact | plan Sec. 6.1, Method line (celik2008, eca2019; D013-D019) | fast |
| T6-5 (c) | The 0.02 bar layout and its solver floor | `C_table6_002` has space `TN_pl0.02bar` (4 runs), time `TT_pl0.02bar` (its finest run only) and time_fine `TTF_pl0.02bar` (3 runs, starting at that run). Each 0.02 bar sequence has `noise_set = "FP_newton_table6"`. Under Q2 (b), `TT4_pl0.02bar` has 4 runs, the first three equal to `TTF_pl0.02bar`'s, and is in no `[[combined]]`. The `table6_002` `[[gap]]` has `reported_beside = ["TT4_pl0.02bar"]`. (Q2)<br>Restated 2026-12-26 for the (a) layout, since Q2's trigger fired: `C_table6_002` has space `TN_pl0.02bar` (4 runs), time `TT_pl0.02bar` (its finest run only) and time_fine `TTF_pl0.02bar` (4 runs: the shared (400, 1/8 s) run, then 1/16, 1/32 and 1/64 s). There is no `TT4_pl0.02bar` sequence and no `reported_beside` in either `[[gap]]`. At 0.07 bar, `C_table6`'s time_fine TTF has 4 runs: the shared (400, 1/8 s) run, X1's 1/16 and 1/32 s levels and the `TRF` (400, 1/64 s) run at 0.07 bar. Each 0.02 bar sequence has `noise_set = "FP_newton_table6"`. | exact | D016; D018; plant_convergence_report.toml:25-39 (NT, NTF, NT4 precedent) | fast |
| T6-5 (d) | `[[gap]]` entries | Two `[[gap]]` tables, at `table6_002` (C_table6_002) and `table6_007` (C_table6). Their entries are the map rows at each point: 7 and 4. `plant_ncells` and `plant_max_dt` equal `tools/mpc_training_design_launch.toml` `[numerics]` `ncells` and `max_dt`, read from the file. The settings pass `x1_report_settings` (T6-4's checks) without error. | exact | plan Sec. 2.1 (frozen plant); plan decision 2 | fast |

### F. Lower-bound entries, T3 and T4
File: `table6_gap_report.jl`.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| T6-6 (a) | `plant_meets_bound` (V7 purity and recovery minima; also T2 at 0.07 bar under Q4 (a)) | true when φ_plant ≥ value − atol. This test uses its own fixture: a separate combination with its own run directories, not section C's sequences, so section C's purity closed forms stay intact. In it the plant run's purity is written directly as the parsed value − atol, outside the construction. Julia's `string(::Float64)` round-trips, so the inclusive case is bitwise. The value − atol − 1e-2 atol case gives false. | exact at the inclusive threshold; 1e-2 atol margin | reference file one-sided comment (haghpanah2013.toml:2205); M24 reread (X1 plan :403) | fast |
| T6-6 (b) | `band` for lower-bound entries (Q3 (a)) | "meets bound" if estimate ≥ value − atol. "shortfall within bar" if value − atol − bar ≤ estimate < value − atol. "shortfall not numerical" below that. Each threshold is tested at ±1e-2 atol, and the estimate is built as in T6-3 (a), with the section C fixtures and scale. (Q3) | 1e-2 atol margins | Q3; plan T1 amendment | fast |
| T6-7 | `t3_flag` (0.07 bar row; purity and recovery) | `true` only when the plant meets the bound and the estimate < value − atol, among the four cases (plant meets or fails, estimate below or not). The four cases give `true` once and `false` three times. At the 0.02 bar row the flag is "not applicable". With no estimate (T6-8) or an incomplete bar it is "not evaluated", never false. | exact | plan T3; X1 plan M24 and question 11 (b) | fast |
| T6-8 (a) | T4: diverging fine triple | A diverging fine time triple (D014 (b), as EB39) writes `plant_value` and `finest_value`. `estimate`, `gap`, `bar`, `within_atol_over_3` and `band` are empty. `note` names the sequence and "diverging" and cites D018 F2. | exact | D018 (c); plan T4 | fast |
| T6-8 (b) | No bar: oscillatory fine triple | The same empty fields, with "oscillatory" in the note, using EB39's construction (EB39_OSC, x1_fine_time_report.jl:22). This is the case of v7-energy-pl0.07bar (TTF oscillatory, X1 plan :403). | exact | D018 (c) | fast |
| T6-8 (c) | Incomplete bar | Where `targets.csv`'s `missing_parts` is not empty, `band` = "incomplete", never "not numerical" or "within band", and `t3_flag` = "not evaluated". | exact | refinement plan P1 | fast |
| T6-8 (d) | Finest value excluded | The fixture excludes the value of the fine set's finest run, which is the finest pair's run. EB40 excludes a value the same way (x1_fine_time_report.jl:353), but there at a coarse time level (x80_2 at 2 s), not at the finest. The fine study's class then becomes `missing_values`, and `measured_pair_error` writes no e_d at that pair (x1_report.jl:2234-2236). `estimate`, `gap`, `bar` and `band` are empty. The note names the pair, the exclusion and the class `missing_values`. No other pair's value is used. This is the T4 path of (a) and (b), reached through an excluded value, and checks that there is no fallback. | exact | F18 definition (no fallback); D018 (c) | fast |
| T6-8 (e) | Four-level class beside purity (Q2 (b)) | At 0.02 bar, where `TTF_pl0.02bar` is unresolved for purity, the note also names the class of each `reported_beside` sequence (`TT4_pl0.02bar`), read from `refinement.csv` by that name, and says "reported, not combined". Without `reported_beside`, the note names no other sequence. (Q2) Kept as it is under Q2 (a) (2026-12-26): it is a fixture test, and the code path stays supported; `table6_report.toml` no longer uses `reported_beside`, so in the item 1 report the note takes the without-`reported_beside` path. | exact | D004 (NT4 precedent); Q2 | fast |

### G. Ward and Pini beside each row, and traceability
File: `table6_gap_report.jl`.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| T6-9 (a) | Beside values, labels and basis | Beside `v8-productivity` and `v11-productivity-pl<row>` are V1 blue and orange. Beside `v7-energy-pl<row>` and `v8-energy-min` are V2 blue and orange. Value and atol are bitwise equal to the parsed `test/reference/ward2022.toml`. Labels (Q5): under Q5 (a), blue "another implementation (Ward and Pini)" and orange "Haghpanah et al. as plotted by Ward and Pini (U2)"; under Q5 (b), both "another implementation". Basis: blue productivity "bed volume, SI Eq. (39)"; orange productivity "bed volume, Haghpanah Figure 12 x (1 - epsilon) (U2)". Blue E_T has the note "pump efficiency eta(p), Eq. (11), differs". Orange E_T has the note "Table 6 energy as plotted (U2)". (Q5) | exact (bitwise against the parsed file) | plan Sec. 6.1 bullet 3; ward2022 V1, V2, U2 (verified); ward2022.toml notes :9-13; ward2022 spec :20, :135; F25 | fast |
| T6-9 (b) | No verdict | Purity, recovery and energy penalty rows have empty beside fields. The header has no column that compares a Ward value with the model (no difference, no within). | exact | plan Sec. 6.1 bullet 3 | fast |
| T6-10 | Traceability of mixed commits | Each row names its plant and finest run IDs, and each run's `commit` and `manifest_sha256` from its `provenance.toml`, both equal to the fabricated provenance. `inputs.toml` holds the SHA-256 of the observable map, the reference file and the ward2022 file, each equal to the hash the test computes over the file's bytes. | exact | CLAUDE.md Experiments; plan Sec. 6.1 reuse; #102 and #110 changed Manifest.toml | fast |

### H. A four-run `time_fine` (used if Q2's trigger fires)
File: `test/haghpanah2013/x1_fine_time_report.jl`. Built now (Q2's answer); the config uses it only if the trigger fires.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| T6-11 | Four-run fine set | A `time_fine` of 4 runs from the time sequence's finest run is accepted. φ_ot and p_t come from the finest three runs. The 1/8 s level has `outside_fine_triples = true`, and its e_time = φ(h1, τ_1/8) − φ_ox equals the closed form. The shared level is the set's first run. EB36 (v) (:230-233), which refuses four runs, is amended: one run and five runs are refused, with the count named. | rtol 1e-8, atol 1e-10 at EB38 magnitudes | D018 amendment; D015; eca2019 Eqs. (4), (8)-(10) | fast |

### I. Integration and smoke

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| T6-12 (a) | Item 1 report end to end on synthetic runs, labelled an integration test (the existing smoke runs are at the base point) | `x1_report.jl` `main` runs on the section C fixtures, with `RESULTS_ROOT = mktempdir()` and a config of the T6-5 layout. Every output, `gap.csv` included, is written with its header. The config copy equals the input. `provenance.toml` has an `end_time`. The repository's files are unchanged. File: `table6_gap_report.jl`. | exact | experiments rule; tests rule | fast |
| T6-12 (b) | X1 and PG configs unchanged: `gap.csv` with header only | EB25's smoke config has no `[[gap]]`, so it writes `gap.csv` with only its header, as every report output does (x1_report.jl:2639-2645). `gap.csv` is added to `EB_REPORT_HEADERS` (x1_report_helpers.jl:12). Files: `test/haghpanah2013/x1_report.jl`, `x1_report_helpers.jl`. | exact | report output convention | fast |

### Decisions for the user

**Q1. Evidence for reusing the 0.07 bar runs.** The plan says TN/TT/TTF are "at 5a6b325, which descends from the freeze tag". Only TTF's 1/16 and 1/32 s runs are at 5a6b325. TN and TT are at e63e91d, and the shared (400, 1/8 s) run is at 4c77359, both before the tag (x1_report.toml:143-173). The plan's reuse (mpc-official-runs.md:241) names only TN, TT and TTF. A carried-over X1 configuration would also reuse runs the plan does not name:
- the solver floor `FP_newton_table6`'s tight run `css_cycle_20261207T094913.086Z_4c77359` (x1_report.toml:350-351). It enters every bar at both rows, because 0.02 bar borrows the floor (D016);
- `[[newton_plain]]` TC_plant (Newton `css_cycle_20261207T201449.683Z_e63e91d`, plain `cycle_20261207T180536.550Z_e63e91d`) and TC_finest (plain `cycle_20261207T180536.640Z_e63e91d`, with TN's finest run) (x1_report.toml:307-314). `gap.csv` reads no plain row (D010), so they feed only `d001.csv`.

The recorded evidence covers runs up to the tag. `identity.csv` of `css_cycle_20261210T183139.044Z_b98f7a2` and `...183139.113Z_b98f7a2` finds the plant pair (`202412.158Z_e63e91d`) and the shared run (`093546.291Z_4c77359`) identical to the originals. No b98f7a2 `identity.csv` covers the tight run or the TC runs: the others cover base-point runs. From b98f7a2 to the tag the route changed only in `src/runs.jl` and `array_manifest.jl`. After the tag, #46 and #91 changed the Newton route and the feed node.

Q1 (i), evidence for TN, TT, TTF and the tight run:
- (a) Reuse on the frozen-path check alone, the item 5 rule (plan :86). Run `tools/frozen_path_check.jl` from e63e91d, 4c77359 and 5a6b325 to the item 1 run commit. Reuse if every compared record and smoke run is identical; otherwise rerun. This is smoke-scale evidence only (frozen_path_check.jl:4-10), and for the tight run it is the only evidence.
- (b) As (a), plus run-scale identity. Rerun three 0.07 bar configs at the item 1 commit with `[convergence_log]` identity against the kept runs (the W3 mechanism): (100, 1/8 s), (400, 1/8 s), and the tight (400, 1/8 s) run of `FP_newton_table6`. If all three are identical, reuse. If any differs, stop and report; the user decides.
- (c) Rerun TN, TT, TTF and the tight run at the item 1 commit.
- *Recommendation:* (b). It keeps the approved reuse and adds run-scale identity after #46 and #91 at the three runs that the plant value, the shared point and every bar's solver part depend on. Each of the three kept runs finished within minutes (start and end times in their `provenance.toml`).
- **Answer (2026-12-23): (c).** The user chose (b), or (c) if rerunning the set is short. It is short: the ten runs (TN 4, TT 3 more, TTF 2 more, the tight run) each finished in minutes to about half an hour, as their `provenance.toml` start and end times show, and they run concurrently. The 0.07 bar row then reuses no run, and the frozen-path check and identity reruns are not needed.

Q1 (ii), the TC twins, which the plan's reuse does not name:
- (a) Carry them over. Under (i) (c) they are then rerun with the set (three more runs, one of them plain).
- (b) Leave them out of `table6_report.toml`. `d001.csv` then has no 0.07 bar rows. D001 keeps its record from the kept X1 report, and `gap.csv` is unaffected.
- *Recommendation:* (b). The item 1 criteria do not read them, so rerunning them adds runs that no criterion uses.
- **Answer (2026-12-23): (b).**
- Rows that depend on Q1: T6-5 (a); Blocked item 1.

**Q2. How the 1/64 s level enters at 0.02 bar.** The plan's rule adds the level, because D004 records NT4 resolved for purity. Whether the level enters the bar is not stated.
- (a) Amend D018: a four-run `time_fine`, with φ_ot from the finest three. Add a (400, 1/64 s) run at 0.07 bar so that T3 can be checked for purity there.
- (b) Keep D018's three runs. Report a four-level sequence `TT4_pl0.02bar` beside the row, named in `[[gap]] reported_beside` and not combined, as the PG report did with NT4 (D004). Purity then falls under T4 where its triple is unresolved.
- *Recommendation:* (b). The approved method line says "X1 error methods unchanged". (a) changes them and adds a run to the 0.07 bar set. The cost of (b): if TTF stays diverging, T3 cannot be checked for purity at the nominal row. This is the case T4 foresees. (a) is the route if T3 for purity is wanted.
- **Answer (2026-12-23): (b), then (a) if the 0.07 bar fine steps do not resolve purity.** The 0.07 bar set is rerun first (Q1 (i) (c)) and the report run under (b). If `refinement.csv` then classes TTF for `v7-purity-pl0.07bar` as diverging or oscillatory (D018 classes), the (400, 1/64 s) run is added at 0.07 bar and (a) applies at both rows: D018 is amended to a four-run `time_fine` with φ_ot from the finest three, and the report is rerun. An added level helps only if the bar can use it, which is why the extra run comes with (a) and not alone. The trigger names one entry and one class test, fixed before the rerun, so the choice of method does not follow the values. Recorded without asking: T6-11 is built now, so the code supports both layouts, and the trigger picks the config.
- Rows that depend on Q2: T6-1 (a), T6-1 (d), T6-4 (xiii), T6-5 (c), T6-8 (e) under (b); T6-11 is built either way and used under (a).
- **The trigger fired (recorded 2026-12-26).** A dry run of the item 1 report on the 17 runs at 1b76617 (batches `batch_batch_20261225T174109.301Z_1b76617` and `batch_batch_20261225T225638.296Z_1b76617`), in a scratch results root and not kept, wrote a `refinement.csv` that classes sequence TTF for `v7-purity-min-pl0.07bar` as diverging (class copied by script). The answer's `v7-purity-pl0.07bar` is read as `v7-purity-min-pl0.07bar`, the only V7 purity entry at 0.07 bar in the reference file and the map. So (a) applies at both rows: the (400, 1/64 s) run is added at 0.07 bar (set `TRF`, `x1_trf_newton_n400_dt64_pl0.07bar.toml`); D018 is amended to a four-run `time_fine` with φ_ox and p_t from the finest three (code T6-11); the time_fine at each row is four runs (1/8, 1/16, 1/32, 1/64 s at N = 400); at 0.02 bar the 1/64 s run joins `TTF_pl0.02bar`, and `TT4_pl0.02bar` and `reported_beside` are not used; the report is rerun.
- How the rows that depend on Q2 change under (a): T6-1 (a) the counts are 86; T6-1 (b) gains the 0.07 bar `TRF` config (against X1's 1/16 s CTF config there); T6-1 (d) the batch gains that config; T6-5 (c) is restated for the (a) layout. T6-4 (xiii) and T6-8 (e) are fixture-only tests of code paths the code still supports (`reported_beside` stays in the schema), so they stay as they are. T6-11 is now used by the config.

**Q3. F18's band for lower-bound entries (V7 purity and recovery minima).** Plan T1 applies the two-sided |value − reference| > atol + bar to every entry.
- (a) Three states: "meets bound", "shortfall within bar" and "shortfall not numerical" (T6-6 (b)). This amends plan T1 for bound entries.
- (b) The two-sided band, as T1 is written.
- *Recommendation:* (a). Under (b), a purity well above a "≥ 90 %" bound would read "not numerical".
- **Answer (2026-12-23): (a).**
- Rows that depend on Q3: T6-6 (b). T6-7 uses `plant_meets_bound` and the value − atol comparison, which hold under either option.

**Q4. Where T2 is read from (an amendment of plan T2).** The literal reading of plan T2 (mpc-official-runs.md:247) is "a re-reading of existing evidence": the 0.07 bar row at (100, 1/8 s) meets the V7 purity and recovery bounds, read from `plant.csv` of `x1_report_20261214T133023.344Z_6fd24a0` (F22). `plant.csv` has no reference or bound column (x1_report.jl:141-144). Comparing it with the bounds is therefore done by hand.
- (a) Amend T2: read it from `gap.csv`'s `plant_meets_bound` at the 0.07 bar plant pair, on the rerun TN run, in the item 1 report.
- (b) Keep T2 as written: cite `plant.csv` of the kept report and F22. `gap.csv` still writes `plant_meets_bound`, because T3 needs it, but T2 does not cite it.
- *Recommendation:* (a). It replaces a hand comparison with a run output on the same run, which is what F18's "Next" asks for.
- **Answer (2026-12-23): (a).**
- Rows that depend on Q4: T6-6 (a) (the T2 part of its label only). Plan amendment item T2.

**Q5. How Ward and Pini's orange bars are labelled (an amendment of plan Sec. 6.1, bullet 3).** The literal reading of the plan is that Ward and Pini's verified values are shown beside each row "as 'another implementation'", both colours alike. The orange bars are Haghpanah et al.'s own modelling as Ward and Pini plot it. Orange E_T is the Table 6 energy, and orange productivity is Haghpanah's Figure 12 value times (1 − ε) (ward2022.toml notes :10-13; ward2022 U2; F25).
- (a) Per-colour labels: blue "another implementation (Ward and Pini)", orange "Haghpanah et al. as plotted by Ward and Pini (U2)".
- (b) Both colours "another implementation", as the plan is written.
- *Recommendation:* (a). Under (b) the orange label states something the verified U2 contradicts.
- **Answer (2026-12-23): (a).**
- Rows that depend on Q5: T6-9 (a).

**Q6. The commit of the added 0.07 bar run (2026-12-26).** Q2 (a) adds `x1_trf_newton_n400_dt64_pl0.07bar.toml`. It cannot run at 1b76617, the commit of the 17 runs, because its config is committed after it. Q1 (i) (c) chose a rerun so that the 0.07 bar row reuses no run and needs no frozen-path check; T6-5 (a) asks that the rerun runs share one commit.
- (a) Rerun both batches, `experiments/configs/x1_table6_007/batch.toml` and `experiments/configs/x1_trf/batch.toml` (18 runs), at the commit that adds the config, so that every run of both rows is from one commit, as Q1 (i) (c) intended.
- (b) Run the added config alone at that commit and keep the 17 runs at 1b76617, with the run-scale identity check of Q1 (i) (b) on the shared (400, 1/8 s) run at 0.07 bar; T6-10 traces the mixed commits.
- *Recommendation:* (a). It keeps Q1 (i) (c)'s reason (one commit, no frozen-path evidence) and costs only run time; the merges since 1b76617 (#133, #134) changed package code.
- **Answer (user, 2026-12-26): (b),** provided every result can be replicated from one commit on main. The added config runs at the merge commit of the PR that adds it, in its own batch `experiments/configs/x1_table6_007_dt64/batch.toml` with the identity rerun of the shared (400, 1/8 s) run at 0.07 bar (`[convergence_log] kept_run`, the `x1_itconv` precedent; T6-1 (f)). If its `identity.csv` finds every result file byte-identical to the kept run at 1b76617, every item 1 run is reproducible at that merge commit: the code `css_cycle.jl` reaches is unchanged since 1b76617 (the diff touches `src/plant/driver.jl`, an optional provenance key in `src/runs.jl` and an export), and the identity rerun confirms it at run scale. If any file differs, stop and report; the user decides. T6-5 (a)'s commit clause becomes: the rerun runs share commit 1b76617, the added run is at the merge commit, and the snapshot records both with the identity result.
- Rows that depend on Q6: T6-5 (a) (commit clause; snapshot), T6-10; Blocked item 5.

### Recorded without asking (written into the plan amendment)
- **F18 band.** `estimate` = value at the combination's finest pair with a run, minus that pair's `e_d` (F18 claim, findings :204). `bar` is that pair's bar. "Not numerical" means \|estimate − reference\| > atol + bar, strict. `gap` = estimate − reference, signed. The plan's T1 asks for this to be logged before the run.
- **No fallback.** If the finest pair has no `e_d` (value excluded) or its fine study is unresolved (diverging, oscillatory or missing values), there is no estimate and no band, and a note says why (D018 (c)).
- **Decision 1's fields** are copied from `targets.csv`'s `newton` row at the plant pair. A lower-bound entry uses the same atol/3.
- **Meets bound** means φ ≥ value − atol (reference file comment; M24 reread).
- **T3** applies to the 0.07 bar row only. It is "not evaluated" without an estimate or with an incomplete bar.
- **Route.** `gap.csv` reads `route = newton` rows (D010). If the TC twins are kept (Q1 (ii) (a)), they give plain rows at 0.07 bar. `gap.csv` does not use them, and `d001.csv` keeps reporting the D001 offsets as in X1 (D001 records the offset above atol/3 for v7-energy-pl0.07bar). At 0.02 bar there are no twins, and the plain rows stay incomplete.
- **0.07 bar config.** X1's entries for this row are carried over unchanged except their runs, which are rerun at the item 1 commit (Q1 (i) (c)), with time sequence TT as in C_table6. The TC twins follow Q1 (ii).
- **0.02 bar layout.** The time sequence is the shared run alone (PG precedent), with a three-run fine set. Under Q2 (a) (trigger fired, 2026-12-26), a four-run fine set (1/8 to 1/64 s).
- **Solver floor at 0.02 bar.** Borrowed from `FP_newton_table6` (D016, EB5b flag). D016 is amended to name the new 0.02 bar sequences and `table6_report.toml`. D018's code location gains `table6_report.toml`. Its tight run is rerun with the 0.07 bar set (Q1 (i) (c)).
- **The 1/64 s rule fires.** Source: D004 (not D003) and `refinement.csv` of `x1_report_20261215T204625.470Z_363ff20` (NT4 resolved for purity).
- **Seen rows.** Both rows have `row_label` "calibration fit (seen row)". The reproduction plan's partition (:30) still lists 0.07 bar as not yet seen. Plan decision 2 calls it seen, and X1's report compared it (F18). The amendment records this change in the reproduction plan.
- **Ward and Pini.** Basis and notes as in T6-9. The labels follow Q5. Orange E_T is shown, labelled as the Table 6 energy, because the plan says "verified values beside each row". The path is `[inputs] beside_reference_file`, and its SHA-256 goes into `inputs.toml`.
- **Schema.** The `[[gap]]` schema is as above, `reported_beside` included. The scope constant `GAP_POINTS` uses map point labels, with a source comment (plan decision 2, 2026-12-15).
- **Batch.** The committed batch `experiments/configs/x1_trf/batch.toml` lists the four TR 0.02 bar configs and `TRF`'s. Concurrency is 1, as TR's batch. Under Q2 (a) (2026-12-26), `TRF`'s 0.07 bar config is in `experiments/configs/x1_table6_007_dt64/batch.toml` with the identity rerun (Q6 (b); T6-1 (f)).
- **Run IDs.** They are entered into `table6_report.toml` by script from `batch.toml`, by run label (x1_report.toml precedent).
- **Plan Sec. 2.1** "Its report is pending (PR #72)" is stale. #72 merged as 363ff20, and D003 and D004 cite the kept report.

### Blocked
1. Running the item 1 report waits for the 0.07 bar set to be rerun at the item 1 commit (Q1 (i) (c)).
2. T6-5 can run only once `table6_report.toml` names the 0.02 bar run IDs. `check_time_fine` refuses an empty fine set (x1_report.jl:537). The config is committed in a PR after the runs, as in the ward2022 comparison (docs/plans/ward2022-comparison.md:22, :41). Until then T6-5 has nothing to read.
3. The definitions in "Recorded without asking" (F18 band, no fallback, T3 and T4 readings) and the answers to Q3 to Q5 must be committed in the plan amendment before the tests land. The plan's T1 says "logged as a project definition before the run".
4. The four-run layout (Q2 (a)) waits for the 0.07 bar rerun's TTF class for purity (Q2's trigger). Resolved 2026-12-26: the trigger fired, (a) applies.
5. The run of `x1_trf_newton_n400_dt64_pl0.07bar.toml` and the identity rerun (Q6 (b)) wait for this PR's merge; `table6_report.toml` waits for them.

No spec item that item 1 uses is unverified: haghpanah2013 V7, V8, V11, M4, M5, M6; ward2022 V1, V2, U2; celik2008; eca2019.

### Reference values needed
None. Every entry exists with value, unit and atol:
- `test/reference/haghpanah2013.toml`: v7-*-pl0.02bar (:2186, :2198, :2212), v7-*-pl0.07bar (:2306, :2318, :2332), v8-* (:2388, :2401, :2414), v11-productivity-pl0.07bar (:3018) and -pl0.02bar (:3057).
- `test/reference/ward2022.toml`: v1 at 0.07 bar (:47, :59) and 0.02 bar (:122, :134); v2 at 0.07 bar (:173, :185) and 0.02 bar (:245, :257).

One note for the file's maintainer, with no change asked: the comments under v8-energy-min, v8-productivity and v8-energy-penalty say "needs M5", "M6" and "M7". The spec's rows for these items are M4 (molar mass), M5 (adsorbent volume) and M6 (energy penalty).

### Plan amendment needed
- Sec. 6.1, reuse: TN and TT predate the tag, so the 0.07 bar set (TN, TT, TTF and the `FP_newton_table6` tight run, plus the TC twins under Q1 (ii) (a)) is rerun at the item 1 commit instead of reused (Q1 (i) (c), 2026-12-23).
- Sec. 6.1, method: set `TRF`, the 1/64 s level (D004 source), and the 0.02 bar layout (N sequence, shared run, three-run fine set, four-level reported sequence under Q2 (b)).
- Sec. 6.1, bullet 3: the Ward and Pini labels under Q5 (a).
- T1: the F18 band, estimate and gap definitions; the no-fallback rule; Q3's answer for bound entries.
- T2: Q4's answer (read from `gap.csv` `plant_meets_bound` under (a)).
- T3: 0.07 bar only; "not evaluated" cases.
- T4: oscillatory and excluded-value cases treated as unresolved.
- `gap.csv` columns and the `[[gap]]` schema (with `reported_beside`); `beside_reference_file`; Ward basis and notes.
- The seen-row label, and the change to the reproduction plan's partition for 0.07 bar.
- D016 and D018 amended for the new sequences and config. D018 amended for four runs only under Q2 (a). Q2 (a) applies (2026-12-26): D018 amended for four runs, and the plan's Sec. 6.1 records that the trigger fired.
- EB22 counts (:378, :390) and M22 counts (:421, :438) from 82 to 85, or 86 under Q2 (a), each with a comment naming the amendment. TRF configs are at T* = 1e-6 with no FP or TC prefix, so M22's per-file tolerance checks still hold. EB36 (v) only under Q2 (a). `EB_REPORT_HEADERS` gains `gap.csv`.
- Sec. 2.1: drop "pending (PR #72)".

### Mutation checks
- T6-1: shift one `TRF` config's `first_dt` by one ulp, or swap its `P_L` to 7000 Pa, or drop one member from `batch.toml`; (b), (c) or (d) must fail.
- T6-2: map `v8-energy-penalty` to `E_T_J_per_kg`, map `v8-productivity` to point `base`, add a `table6_010` row, or drop D006 from an excluded entry's reason; (a) or (b) must fail.
- T6-3: compute the estimate as finest value + `e_d`, as the finest value with no `e_d` subtracted, or as c_e (dropping −K τ_a τ_b); compare the bar with atol instead of atol/3; use ≥ for > in the band; or copy the `plain` row. (a), (b), (c) or (d) must fail.
- T6-4: remove the `GAP_POINTS` check, the beside-row check or the `reported_beside` check; (i), (ix) or (xiii) must pass the bad input and the test fail.
- T6-5: drop one TN run ID from `table6_report.toml`, or set `formal_order = 2.0`; (a) or (b) must fail.
- T6-6: use > for ≥ in `plant_meets_bound`; the inclusive case must fail.
- T6-7: return false instead of "not evaluated" without an estimate; the T4 case must fail.
- T6-8: write "within band" for a non-empty `missing_parts`, fall back to the next pair on an excluded finest value, or name `TT4_pl0.02bar` without reading `reported_beside`; (c), (d) or (e) must fail.
- T6-9: read the blue value into the orange column, or give orange the blue label under Q5 (a); (a) must fail.
- T6-10: write the report's own commit or manifest hash in place of the run's; the test must fail.
- T6-11: take φ_ot from the coarsest three of four levels; the closed form must fail.
- T6-12: write `gap.csv` without its header, or into the repository; (a) must fail. Skip `gap.csv` when there is no `[[gap]]`; (b) must fail.


## Item 2: input authority at the nominal point (plan Sec. 6.2)

**Scope.** This list covers the code that plan Sec. 6.2 needs for item 2, at the nominal point (`tools/mpc_nominal_point.toml`, design feed, Table 6 row at $`P_L`$ = 7000 Pa).
- (A) `experiments/input_authority_steady.jl` (new). One run per config, holding many Newton solves (the `nominal_retune.jl` precedent, nominal_retune.jl:141-175). Each solve is one (input, basis, size, sign, column). There are two columns: the plant and N = 30. $`P_H`$ is taken on two bases: $`v_{feed}`$ fixed, and molar feed through the Sec. 2.2 override, with $`v_{feed}\,(P_{H,nom}/P_H)`$ and $`D_L`$ at design.
- (B) One-cycle runs on the interface for $`t_{ads}`$ and $`P_I`$ on the plant column. They use the existing `pulse` kind of `experiments/omega_pulse.jl` (omega_pulse.jl:7), and `omega_pulse.jl` is not changed.
- A config tool `tools/input_authority_configs.jl` with design file `tools/input_authority_design.toml` (new; to be added to Sec. 6.2 by the amendment).
- A report `experiments/input_authority_report.jl` with pure functions for C2.1 and C2.3 and the deferred statuses (new; to be added by the amendment).

Item 2 has no published values, so no test reads `test/reference/`. Every expected value is one of three kinds: a construction (bitwise identity of shared computations), a closed form on constructed inputs, or an invariant. All tests are in the fast tier.

The ID prefix `IA` is not used in `test/`, `experiments/`, `tools/` or `src/` (grep). IA1 to IA5 keep the meanings of the 15 Dec draft that the approved plan names (Sec. 6.2, "Needed later"). IA6 (the draft's state swap) is retired and not reused. New rows start at IA7. `docs/derivations/haghpanah2013-x2a-inventory-balance.md` uses IA1 to IA10 as assumption labels, so citations should read "test IAn".

Rows marked **(decision n)** are written to the recommended option of decision n below.

### Config tool: `tools/input_authority_configs.jl` + `tools/input_authority_design.toml` → `test/input_authority_configs.jl` (group core, no simulation)

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| IA1 (b) | (B) the pulse size is relative | `[omega] delta` = s × u_nom for lever t_ads (s) and P_I (Pa). u_nom = `nominal_decision(p)` (stages.jl:158) of the config's own case and departures. s ∈ {±size} | exact (same expression) | plan Sec. 7 q. 6 (a) | fast |
| IA1 (c) | the point, sizes, $`s^*`$, $`f^*`$ and numerics are read, not typed | Every config's `[departures] operating.t_ads` equals the snapshot's `t_ads_factor`, and its header names the snapshot SHA. Sizes, $`s^*`$ and $`f^*`$ come from the design file. Plant `[numerics]`, `[css]` and `[timing]` come from the launch design (`tools/mpc_training_design_launch.toml`). The N = 30 column comes from the design file's `[controller]`, whose values equal plan Sec. 2.1 (ncells 30, max_dt 1 s, first_dt_factor 0.05). A second generation into an empty directory is byte-identical to the first. Every file's first line is the generated note naming the design file | exact / byte-identical | plan Secs. 2.1, 7 q. 6; omega_configs.jl:200 (`generated_note`); IP4, OM8 precedent | fast |
| IA1 (d) | "paired against a reference on identical timing" by construction | for every (B) changed config, `TOML.parsefile` with the `omega` key removed `isequal`s the reference's. The header lines differ only in the member label | exact | plan Sec. 6.2 B (mpc-official-runs.md:257) | fast |
| IA1 (e) | the thresholds travel with the runs | every (A) and (B) config carries `[criteria]` `sizes`, `s_star`, `f_star` equal to the design file's | exact | plan Sec. 7 q. 6 ("not after the first run") | fast |
| IA1 (f) | the column of each run | every (B) config's `[numerics]` and `[css]` equal the launch plant's (N = 100, max_dt ⅛ s). The (A) config carries the plant column and the design's `[controller]` column | exact | plan Sec. 2.1; item 6 C1 precedent (om_c1_*.toml header: "on the plant (N = 100, max_dt 0.125 s)") | fast |
| IA1 (g) | the (B) reference matches item 6's nominal reference | the generated (B) reference and floor-reference configs equal `experiments/configs/omega/c1/om_c1_l100_on_reference.toml` and `om_c1_l100_on_floor_reference.toml`, as parsed tables, in `[case]`, `[numerics]`, `[initial]`, `[css]`, `[decision_bounds]`, `[timing]`, `[recording]`, `[measurements]`, `[feed]`, `[feed_node]`, `[excitation]`, `[departures]`, `[omega]` and `[run]` **(decisions 3, 6)** | exact | plan Sec. 6.2 B ("item 6's floor"); C1 configs at 07f8a5f | fast |
| IA2 (b) | config-tool refusals, each naming the entry, its value and its SI unit | sizes that are not two distinct values in (0, 1); $`s^*`$ ∉ (0, 1]; $`f^*`$ not positive and finite; a snapshot whose one departure is not `operating.t_ads`, or whose `spec_value` differs from `table6_operating(7000.0).t_ads`; a case other than haghpanah2013 table6 at $`P_L`$ = 7000 Pa; a (B) pulse whose changed decision leaves `[decision_bounds]` (built in the test from the launch box with a size that crosses it) | error text matched | julia-code.md; iso_purity_report.jl:303-312 precedent; check_decision (stages.jl:247-252) | fast |

### Steady sensitivities: `experiments/input_authority_steady.jl` → `test/input_authority_steady.jl` (group experiments; Newton at N = 10 and N = 5; `RESULTS_ROOT` in `mktempdir()`)

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| IA1 (a) | the script composes each perturbation with the retune departure | The script's composition function is called on the smoke p and the config's departures. For t_ads, the applied departures hold exactly one `operating.t_ads` entry with factor F × (1 + s). For any other input they hold `operating.t_ads` = F and `(group, field) => 1 + s`. `p.operating.t_ads` is compared with (spec_value × F) × (1 + s), where spec_value and F are read from the snapshot (as iso_purity_report.jl:314). The test never uses the printed `t_ads_s` | factor: exact (same expression). Value: rtol 3 eps(Float64), because four roundings of at most eps/2 each bound the difference by 2 eps(1 + O(eps)) | D021; nominal_retune.jl:157 precedent; apply_departures (parameters.jl:944, one entry per input) | fast |
| IA2 (a) | script refusals at the public boundary, before a run directory is made, each naming the entry, its value and its SI unit | All values are computed in the test from the smoke p. (1) A P_I size that takes $`P_I(1-s)`$ below $`P_L`$ (0.9 at the Table 6 row) is refused, naming P_I and P_L in Pa. (2) A P_H size that takes $`P_H(1-s)`$ below $`P_I`$ (0.95 at the row) is refused. (3) An unknown input is refused. (4) A basis given for an input other than P_H, or an unknown basis, is refused. (5) A config `[departures]` naming an input that the config perturbs (for example `operating.P_I`) is refused. (6) A config `operating.t_ads` factor different from the snapshot's `t_ads_factor` is refused. (7) The sensitivity function refuses s = 0 (no 0/0). (8) Config sizes that are not two distinct values in (0, 1) (cases: 0, 1, −0.05, a repeated size) are refused, as the config tool refuses them (IA2 (b)), so that a hand-written config does not reach its Newton solves. Each case except (7), which calls the function directly, checks that no run directory is left behind | error text matched | julia-code.md; OperatingParameters checks positivity only, not ordering (parameters.jl:323-336); OM9 (b) precedent | fast |
| IA3 (A) | a zero perturbation changes nothing | s = 0 is passed directly to the script's evaluation function, on both bases. Sizes of 0 are refused at the config boundary (by the config tool, IA2 (b), and by the script's config check, IA2 (a) case 8), not by the evaluation function. The departure factor is F × 1.0 = F. On the molar basis, $`v' = v \times (P_{H,nom}/P_H) = v \times 1.0`$. The test asserts the raw differences m(0) − m_nom == 0.0 for every metric; it does not form S. Byte-identical against the nominal solve: the `iter<k>_` performance, step-end profiles, css and bed-end-flow files. For the timing file, only the index, ministeps and report_steps columns are compared, because it holds wall times. The molar basis builds through `cycle_process(p, FeedInput)`, so the identity rests on FO2 (same compiled model) and OM7 (same Newton outputs through the node route) | bitwise | construction; FO2; OM7 (test/omega_pulse.jl:339-345); OM_CSS_FILES (test/omega_pulse.jl:27) | fast |
| IA5 (A) | molar basis through the Sec. 2.2 override | **P_H factor 2.0 (dyadic).** The Adsorb `VolumetricFlow` rate == `interstitial_flow_rate(bed, v/2)`, and rate × P_H == rate_nom × P_H,nom. `AxialDispersion` == `design_axial_dispersion(cycle_process(p_nom; …))`. The feed composition is the design one. **P_H factor 1.05.** rate == `interstitial_flow_rate(bed, v * (P_Hnom/P_H))`, bitwise (as FO3), and rate × P_H ≈ rate_nom × P_H,nom. **v_feed fixed.** The rate == the nominal rate | Factor 2.0 and `AxialDispersion`: bitwise. Scaling by a power of two is exact. D_L does not depend on P_H because `haghpanah2013_gas` gives the constant D_m (builders.jl:68), Mocca's `axial_diffusivity` returns it (gas.jl:423), and the override takes D from the design build of the same p at unchanged v (node_feed.jl:44-45). A difference is reported, not tolerated (as FO2). The 1.05 identity: rtol 5 eps(Float64), because 8 roundings (ratio, v′, ε·v′, ·A, ·P_H; ε·v, ·A, ·P_Hnom) of at most eps/2 bound it by 4 eps(1 + O(eps)) | plan Sec. 6.2 A; D023; FO3 (test/plant/node_feed.jl:112); Mocca builder.jl:289-293 | fast |
| IA7 | sensitivity arithmetic (`sensitivities.csv`) | On constructed steady rows with dyadic values, for each metric m ∈ {Pu, Re, E_T, productivity}: the per-relative-change sensitivity is $`S = (m(s) - m(0))/s`$, and the per-unit sensitivity is $`S/u_{nom}`$ (s⁻¹ or Pa⁻¹), for each (input, basis, size, sign, column). Molar rows also carry the realised feed ratio n_CO2_in(s)/n_CO2_in(0) from `n_CO2_in_mol`. β is not a column. The productivity basis column reads "M5 (a)" | exact (dyadic inputs) | closed form; plan Sec. 6.2 A; plan Sec. 2.1 (productivity basis) | fast |
| IA8 | each Newton solve converged, and the script applies the check | **(a) Function.** The script's outcome check, called on constructed arguments, refuses converged = false and fallback = "cap". The refusal names the input, basis, size, sign and column. **(b) Wiring, forced non-convergence.** A copy of the smoke config, written in the test under `mktempdir()`, with `[css] tol` = `nextfloat(0.0)` (positive, so the config check accepts it) and `[css] max_cycles` = 1. Mocca's Anderson stages then stop after one cycle (`max_cycles` bounds only those stages, newton_route.jl:106), and the Newton stages (at most 30 iterations each, Mocca process.jl:495) cannot bring the cycle change below tol. The run is refused at its first solve (the nominal, plant column) with the outcome check's text, and `sensitivities.csv` holds no row for that solve (or is not written). The Newton route is deterministic, so the outcome is the same on every run. Up to three stages of 30 Newton iterations at N = 10 is the cost; its wall time is measured when the test is written and reported, and the test stays in the fast tier. If Mocca's last stage throws a solver failure instead (process.jl:498 rethrows it), the test fails, and that is reported. **(c) Smoke.** Every row of the IA10 smoke records converged = true, and its converged and fallback equal the `steady` row of its own `iter<k>_css.csv` (newton_route.jl:24, 356). fallback = "cap" cannot be forced from a config, because it needs frozen steps, and those come from Mocca's step control (newton_route.jl:298, 336). So (b) shows that the check is called with the route's converged, and (c) shows that the recorded fallback is the route's | error text matched; smoke: exact | nominal_retune.jl:128-133 (`check_outcome`) and :175 (the call on `route.result.converged`, `route.fallback`) precedent | fast |
| IA9 | the floor members of A **(decision 5)** | The floor solves are the nominal and the larger + perturbation of t_ads, P_I and P_H (molar), per column. Each has the same p, process and Newton settings as its T* solve, field by field, except two fields at 1e-8: `[numerics] nonlinear_tolerance`, which `newton_route` uses for the Newton stage and the fallback cycles (newton_route.jl:273, 293, 341), and `[css] confirm_nonlinear_tolerance` (:313, :326). `[css] tol` (1e-9) and every other field are equal to the T* solve's. They are labelled as floor rows in `sensitivities.csv` | exact | D016 construction; plan Sec. 8 (floor from T*/1e-8 pairs) | fast |
| IA10 | smoke run end to end | `experiments/configs/input_authority_steady_smoke.toml`: the Table 6 row at 0.07 bar at N = 10 (the row and grid of `nominal_retune_smoke.toml`, which has no snapshot because it is the retune itself), through the snapshot as every config at the nominal point is (`[departures] operating.t_ads` = F, om_c1_l100_on_reference.toml:107-108). Plant column N = 10, second column N = 5, inputs t_ads, P_I and P_H on both bases, two sizes, both signs, and the floor members **(decision 5)**. The run directory under `RESULTS_ROOT` holds the config, commit, Manifest hash, seed and `mismatch.toml`, plus `sensitivities.csv` and every `iter<k>_*` file. Every number is finite. Each row's applied departures equal IA1 (a)'s closed form. Each row records the realised inputs (the `p.operating` values). Molar rows also record v′ and the flow factor P_Hnom/P_H, and their departures name `operating.P_H`. The repository is unchanged (`smoke_repository_files`) | exact | smoke conventions; omega_pulse.jl:306-309 (provenance) and OM9 (a) precedent | fast |

### One-cycle runs (B) on the interface

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| IA3 (B) | zero perturbation in the paired effects. File: `test/omega_pulse.jl`, group experiments | The report's pure paired-effects function is loaded through the sandbox. It is called on the cycles.csv of the OM smoke runs Z (delta 0) and R, with Z's own p, not through the whole report. ΔPu, ΔRe, Δβ, ΔE_T and Δproductivity are all 0.0 at every k | bitwise | construction; OM5 (test/omega_pulse.jl:268-279, which covers only the `n_*` columns) | fast |
| IA4 | the reference is fixed nominal operation. File: `test/plant/driver.jl`, group haghpanah2013 | `run_cycle` runs under `PrecommittedPolicy(nominal_decision(p))` and under `NominalPolicy()`, on the same plant-fixture model, state and timing, for two cycles. The states (`state_record`), ledgers and returned positions are `isequal` | bitwise | `initial_plan` and `plan` give the same result for both policies (driver.jl:123-124, 137-138); CL16 precedent | fast |
| IA5 (B) | molar basis through `FeedInput` is the override's model. File: `test/plant/node_feed.jl`, group haghpanah2013. It is a construction test that plan Sec. 6.2 "Needed later" names. No item 2 run uses it, because B has no P_H run | On a plant model at P_H factor 2.0 with `constant_feed(FeedInput(y, v * (P_Hnom/P_H)))`, for each step, `segment_stage` over the whole step matches the compiled stage of `cycle_process(p_dep, FeedInput(y, v'))`: compositions, valve laws and port fields are equal. The interface rate equals the Mocca rate. `AxialDispersion` is the design value | factor 2.0: bitwise. Factor 1.05: rtol 4 eps(Float64), the comparison FO4 makes (node_feed.jl:145) | plan Sec. 6.2 B, "Needed later"; D012; FO4 | fast |
| IA11 | identical timing within a pair. File: `test/omega_pulse.jl`, group experiments. The OM smoke pairs are enough here: identical timing comes from the driver and from the config pairing (IA1 (d)), not from the point | **t_ads pair (P, R), k ≥ 2.** Equal: the realised step durations and committed decision in cycles.csv, (step, elapsed_s, label) in points.csv, and the `segments` count in timing.csv. t_run_s and tau_s are not compared, because the longer cycle 1 shifts them. **k = 1.** Equal: t_press, t_bd and t_evac realised, and the points in pressurisation. P's stop is not merged: cycles.csv gives `merged` = false for P at k = 1 (asserted), because the committed stop (base t_ads + delta, read from the config) lies more than min_gap after the last kept boundary before it (at the smoke's 2 s sampling interval and 1 s steps). P's realised t_ads == committed. The merged branch of rule 5 is not reached by any pair here; it is covered by the existing driver test "Rule 5 moves the stop onto an earlier boundary" (test/plant/driver.jl:272-286). **P_I pair (new OM member Q: a P_I pulse with delta from the smoke's own nominal, and R).** Every cycle is equal in the realised step durations, `t_ads_committed_s`, (step, elapsed_s, label) in points.csv, the `segments` count in timing.csv, and t_run_s, because P_I enters neither `next_decision_time` nor `resolve_stop`. `P_I_committed_Pa` is equal at k ≥ 2 and differs by delta at k = 1 (`changed_decision`, omega_pulse.jl:88), and that difference is asserted | bitwise | plan Sec. 6.2 B; timing.jl:231-244, 421-439; cycles.csv `merged`, `t_ads_committed_s`, `P_I_committed_Pa` (mpc_training.jl:90-92, 105) | fast |

### Report: `experiments/input_authority_report.jl` → `test/input_authority_report.jl` (group core, fabricated runs, no Mocca)

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| IA2 (c) | report refusals, each naming the run and the entry | Refused: a set with a missing floor member. A pair whose changed and reference configs differ outside `[omega]` (for example `[numerics]`, `[timing]`, `[run]` or the seed). A pair with different warm-up. A pair whose reference is not the set's reference run. Report-config thresholds or sizes that differ from the runs' `[criteria]` | error text matched | plan Sec. 6.2 B; plan Sec. 7 q. 6 | fast |
| IA12 | paired effects per cycle | On fabricated cycles.csv pairs, $`\Delta m_k = m_k^{chg} - m_k^{ref}`$ at the same k = cycle − warmup, for Pu, Re and β read from the file. Two metrics are checked per run against their closed forms, with inputs from the test's p. E_T against Eq. (70): (sum of the four step energies)/(n_evac,CO2 × M_CO2), M_CO2 from `p.energy` (M4). Productivity against Eq. (71), basis M5 (a): n_evac,CO2/(π r_in² L t_cycle), with t_cycle the sum of the realised step durations (U9). The differences of the report's per-run values are checked as the construction. ΔRe_2 is reported | Pu, Re, β differences: bitwise. E_T: rtol 6 eps(Float64), because 5 roundings per side (3 additions, ×M_CO2, ÷) of at most eps/2 each bound the difference by 5 eps(1 + O(eps)) (the four energies are non-negative, so the sum adds no cancellation). Productivity: rtol 9 eps(Float64), because 8 roundings per side (r², π·, ·L, 3 additions in t_cycle, ·t_cycle, ÷) bound it by 8 eps(1 + O(eps)). Differences: bitwise | [haghpanah2013, Eqs. (70), (71)] (signed by the user 26/11/26); [haghpanah2013, M4, M5 (a), U9] (signed by the user 27/11/26); ledger.jl:256-277 | fast |
| IA13 | floor of the cycle-1 effects of B | $`\varphi_{Pu,\ell} = \lvert \Delta Pu_1^{T^*} - \Delta Pu_1^{10^{-8}}\rvert`$ for the larger + pulse of lever ℓ, each Δ taken against the reference at the same tolerance. It is applied to all four cases of ℓ. The same holds for Re | exact (dyadic) | D016 construction; item 6's three floor runs (C1 `floor_reference`, `floor_pulse_tads_l_p`, `floor_pulse_pi_l_p`) | fast |
| IA14 | C2.1 on constructed inputs **(decisions 1, 2, 5)** | Per lever, over the 4 (size, sign) cases, with $`s^*`$ = 0.5 read from the config. Case results: share exactly 0.5 passes; share 0.5 − 2^-20 fails; opposite sign of ΔPu_1 and ΔPu_sus fails. $`\lvert\Delta Pu_1\rvert \le \varphi_{Pu,\ell}`$ at either size for that sign gives "unresolved", and the lever is not confirmed. $`\lvert\Delta Pu_{sus}\rvert \le \varphi_A`$ gives "sustained sign unresolved", and the lever is not confirmed. ΔPu_sus = 0.0 means the share is not computed, no Inf or NaN is written, and the lever is not confirmed. If all four cases pass, the lever is confirmed. Re-running with $`s^*`$ = 0.75 from the config flips the 0.5 case. Reported, not judged: ρ = e10/e5 and its floor interval $`[(\lvert e_{10}\rvert - \varphi)/(\lvert e_5\rvert + \varphi),\ (\lvert e_{10}\rvert + \varphi)/(\lvert e_5\rvert - \varphi)]`$ on dyadic e5, e10 and φ. If $`\lvert e_5\rvert \le \varphi`$, the upper end is written "unbounded" | exact (dyadic) | plan Sec. 6.2 C2.1 (mpc-official-runs.md:261); Sec. 7 q. 6 (a); plan Sec. 8 item 5 precedent (sign counts only above resolution) | fast |
| IA15 | C2.3 sustained clause **(decisions 4, 5)** | On the plant column, for each (size, sign), the case passes iff $`\lvert S_{P_I}\rvert \ge f^*\lvert S_{P_H,molar}\rvert`$, with S per relative change. Ratio exactly $`f^*`$ = 2 passes; $`f^*(1 - 2^{-20})`$ fails. All 4 cases are required. If either $`\lvert S\rvert`$ is at or below its floor $`\varphi_A/s`$, the case is "unresolved". Re-running with $`f^*`$ = 3 from the config flips the boundary case. The N = 30 column is reported, with no verdict. The cycle-2 clause is written "not measured (deferred, plan Sec. 6.2)" | exact (dyadic) | plan Sec. 6.2 C2.3 (mpc-official-runs.md:263) | fast |
| IA16 | deferred clauses carry a status, not a verdict | `criteria.csv` gives status "not evaluated (deferred, plan Sec. 6.2)" for C2.2 and C2.4, and for C2.3's cycle-2 clause, with no outcome text. Two different fabricated input sets give the same rows | exact string | plan Sec. 6.2 bullet 3 (mpc-official-runs.md:258) | fast |
| IA17 | report smoke | On a fabricated set under `mktempdir()` (steady rows for both columns, B pairs with floor members, `[criteria]` in every config), the report writes `effects.csv` (cycle 1, cycle 2 and cumulative, **(decision 3)**), `sensitivities_summary.csv`, `criteria.csv` and an inputs record naming the run IDs. The repository is unchanged | exact | IP8 precedent; smoke conventions | fast |

### Decisions for the user

1. **Denominator of the cycle-1 share in C2.1.**
   - (a) A's Newton sustained effect, plant column, at the same relative perturbation. Each paired difference stays within one layout and has no truncation. This one ratio mixes layouts, so the Sec. 2.3 rule ("every quantity inside one estimator comes from one layout") is amended for it.
   - (b) Interface held runs at K: 8 more plant runs per lever set, plus a truncation measure on Pu by analogy with OD-39. This needs a new definition and carries the slow-mode tail of omega.md Sec. 17.
   - *Recommendation:* (a). It is the 15 Dec draft's definition, and it needs no new estimator.
   - **Answer (2026-12-23): (a).**
   - Rows: IA14 (sustained-sign cases), IA9.
2. **Meaning of "the effect resolves (two-size ratio within the floor-derived band)".**
   - (a) The literal reading of the approved text: the linear value 2 lies inside ρ's floor interval. With matching signs and $`\lvert e_5\rvert > \varphi`$, that is the same as $`\lvert\lvert e_{10}\rvert - 2\lvert e_5\rvert\rvert \le 3\varphi`$. Any curvature above solver precision fails it, so C2.1 would likely reject both levers on curvature alone. That would be a contradiction under the setup-todo rule.
   - (b) An amendment that removes the linearity clause: the effect resolves iff $`\lvert\Delta Pu_1\rvert > \varphi`$ at both sizes for that sign. ρ and its floor interval are reported. This changes an approved criterion and is recorded as such, not as an interpretation.
   - *Recommendation:* (b), recorded explicitly as an amendment of C2.1 before the first run. Sec. 7 q. 6 does not cover it: q. 6 lets only "the sizes, $`s^*`$ and $`f^*`$" be revised before item 2's first run (mpc-official-runs.md:338). Removing a clause of C2.1 is a change of an approved criterion, so it needs its own approval as an amendment.
   - Rows: IA14. Under (a), IA14 instead gets band cases: dyadic e5, e10 and φ with 2 just inside and just outside the interval.
   - **Answer (2026-12-23): (b), recorded as an amendment of C2.1 before the first run.**
3. **B's run length, now that item 6's $`k_{stop}`$ rule is superseded (omega.md Sec. 17, verified 21 Dec).**
   - (a) K = 100 after 5 warm-up cycles, as C1. Cycle-1, cycle-2 and cumulative effects are reported. No criterion uses $`k_{stop}`$, and no settledness verdict is given.
   - (b) K = 2 (cycles 1 and 2 only). This is cheaper but has no cumulative column.
   - *Recommendation:* (a). The table stays comparable with item 6, and IA1 (g) can cross-check the reference against C1.
   - **Answer (2026-12-23): (a).**
   - Rows: IA1 (g), IA17.
4. **C2.3 under the approved deferral.** C2.3 needs both clauses, but the cycle-2 clause ($`P_H`$ one-cycle run with $`v_{feed}`$ fixed) has no data under Sec. 6.2 bullet 3. As written, C2.3 can then never hold, so its outcome is fixed before the run. That conflicts with "Nothing is decided whatever the result" (mpc-official-runs.md:266).
   - (a) Amend C2.3 to its sustained clause. $`P_H`$ stays fixed if, on the molar basis, its sustained purity effect per relative change is smaller than $`P_I`$'s by $`f^*`$. The cycle-2 clause is stated as not measured. Otherwise the paper rests $`P_H`$ on the multi-bed argument alone.
   - (b) The literal reading of the approved text: keep C2.3 as written, and state now that $`P_H`$ rests on the multi-bed argument alone. The sustained comparison is reported with no verdict (as bullet 3 already does for $`P_L`$).
   - *Recommendation:* (a). The run keeps a forward criterion for $`P_H`$ that it can contradict.
   - **Answer (2026-12-23): (a), recorded as an amendment of C2.3.**
   - Rows: IA15, IA16.
5. **Floor of A (resolution of the sustained sign and of the C2.3 sensitivities).**
   - (a) The D016 construction at A's setting: the nominal and the larger + perturbation of t_ads, P_I and P_H (molar) re-solved with `[numerics] nonlinear_tolerance` and `[css] confirm_nonlinear_tolerance` at 1e-8, per column (4 extra solves per column). These are the two fields that D016's FP set changes between T* and 1e-8 (experiments/configs/x1/x1_fp_newton_n30_dt1_tol1e-6.toml against ..._tol1e-8.toml). `[css] tol` stays at 1e-9, so the floor measures the nonlinear-solve part of Newton's error, not the part set by the CSS stop. A sign or an S counts only above this floor.
   - (b) No floor. A stated assumption that A's differences are far above Newton's error, reported only.
   - *Recommendation:* (a). It follows plan Sec. 8's item 5 rule that a sign counts only when it exceeds its resolution.
   - Rows: IA9, IA10 (floor members), IA14 (sustained-sign cases), IA15 (unresolved cases).
   - **Answer (2026-12-23): (a).**
6. **B's reference and floor reference: rerun or reuse C1's.** `src/plant` has changed since the C1 configs (c67b58b after 07f8a5f).
   - (a) Rerun both at item 2's commit, so every pair comes from one commit. This costs two more plant runs (N = 100, 105 cycles each).
   - (b) Reuse C1's l100_on reference and floor reference. `tools/frozen_path_check.jl` is run between their commit and item 2's commit and reported. If it differs, they are rerun at item 2's commit. This is the precedent the user decided for item 5's triples, which mix commits (mpc-official-runs.md:86).
   - *Recommendation:* (b). It follows the user's item 5 precedent, and the frozen-path check decides whether the reuse holds. The plan gives no rule that a pair must come from one commit.
   - Rows: IA1 (g) (the config cross-check, either way), IA2 (c) (the pair's reference is the set's reference run), IA17 (the inputs record names the reference runs).
   - **Answer (2026-12-23): (a).** The recommendation changed to (a) once the cost was read: the C1 reference and floor reference finished in under 35 min each on Myriad (start and end times in their `provenance.toml`), so the rerun is short and every pair comes from one commit. No frozen-path check is needed for B.

### Recorded without asking (to go into the plan amendment)

- **Deferral.**
  - The swap helpers and D011's anchored-evacuation variant stay out of scope (Sec. 6.2 bullet 3; Sec. 8, "D011's anchored measurement deferred").
  - C2.2 is "not evaluated". The paper rests $`P_L`$'s deferral on scope and the bound argument, as bullet 3 already states.
- **C2.4.** The D011 impact column (docs/deviations.md, D011 row, "to be measured by the official one-cycle-effects run") is revised in the same PR to "not measured; anchored-evacuation helper deferred (plan Sec. 6.2)". This is a document change, so it goes on the PR checklist and not into a test.
- **Layout of A.** One config and one run with many Newton solves (CLAUDE.md "one script plus one config"; nominal_retune.jl precedent).
  - The config's `[departures]` holds `operating.t_ads` = F, as every config at the nominal point does (om_c1_l100_on_reference.toml:107-108).
  - The script composes each perturbation. `sensitivities.csv` belongs to the script.
- **Inputs of A.** The 15 Dec draft list: t_ads, P_I, P_L, P_H (both bases), t_press, t_bd and t_evac. The approved "per input" restricts only B to t_ads and P_I (mpc-official-runs.md:257). The durations are reported with no criterion. A is Newton only, so the interface's step-grid and min_gap rules do not apply to it (`cycle_process` takes no min_gap, node_feed.jl:22).
- **Metric set of A.** Pu, Re, E_T and productivity (basis M5 (a), with a basis column), plus the realised feed ratio on molar rows.
  - β is left out. `PERFORMANCE_HEADER` has no β (experiments/common/haghpanah2013.jl:329-333), and β is zero at CSS up to the tolerance.
  - β stays in B's paired effects (cycles.csv `beta`).
- **One-cycle kind.** The existing `pulse` kind is the one-cycle kind (omega_pulse.jl:7, "in cycle 1 only"), with delta = s × u_nom written by the config tool.
- **No P_H run in B.** Plan :257 says "for t_ads and P_I only". IA5 (B) is kept only as the construction test that "Needed later" names.
- **Column of B.** B runs on the plant (N = 100, ⅛ s), as item 6 C1 does. C2.1's share uses A's plant column, and the N = 30 column is reported.
- **Floor of B (ID3).** Item 6's construction (plan :257, "to item 6's floor"): a reference, a t_ads larger + pulse and a P_I larger + pulse, each at 1e-8.
- **Criteria provenance.** `[criteria]` sizes, `s_star` and `f_star` are written into every run config, and the report refuses a mismatch (Sec. 7 q. 6, "fixed before the runs they judge").
- **Definitions.** They are labelled ID1 to ID7 (item 2 definitions), because the plan already uses P6 (the layout measurement, mpc-official-runs.md:72) and P7 (the memory check, :199, :226), and the code uses "layout P3" (src/plant/driver.jl:237, :299). `ID[0-9]` occurs nowhere in docs/, src/, experiments/, tools/ or test/ (grep).
  - ID1, cycle-1 share: $`s_c = \Delta Pu_{1,c}/\Delta Pu_{sus,c}`$ per (lever, size, sign). The test against $`s^*`$ is inclusive (the plan's "≥").
  - ID5, C2.3 comparison: $`\lvert S_{P_I}\rvert \ge f^*\lvert S_{P_H,molar}\rvert`$, per relative change, on the plant column, at all 4 (size, sign), inclusive.
  - ID6, molar basis: the nominal molar rate at the feed pressure, $`\varepsilon A v P_H/(R T_{feed})`$, is held, with $`v' = v\,(P_{H,nom}/P_H)`$ computed ratio first. The realised inflow follows the inlet face pressure, so its ratio is reported, not asserted. D023's entry is revised for D_L at design while v changes with $`P_H`$.
  - ID7, per relative change: uses the committed s, and the realised inputs are reported.
- **Newton outcomes.** A solve that does not converge, or whose fallback reaches its cap, stops the run (`check_outcome` precedent, called at nominal_retune.jl:175).
- **Smoke point.** The steady smoke uses the Table 6 row at 0.07 bar at N = 10 (the row and grid of `nominal_retune_smoke.toml`), with the snapshot's F in `[departures]` as every config at the nominal point (om_c1_l100_on_reference.toml:107-108), so the refusal cases are computed at the official row.
- **Numbering.** IA6 is retired. New rows are IA7 to IA17.

### Blocked

- IA14 and IA15 cannot be fixed until decisions 1, 2, 4 and 5 are made and the amendment is recorded. IA9 depends on decision 5. IA1 (g) and IA17's cumulative column depend on decision 3. B's reference and floor reference are generated and rerun at item 2's commit (decision 6 (a)).
- B's run length and settledness cannot be tested as "item 6's stop rule": omega.md Sec. 17 (verified 21 Dec) found that the $`k_{stop} \le K/2`$ rule admits no case (decision 3).
- The Sec. 2.3 layout rule blocks C2.1's share as it stands, until decision 1 is made.
- No unverified spec item is used. Eqs. (70) and (71), M4, M5 and U9 are signed in `docs/specs/haghpanah2013.md`.

### Reference values needed

None. Item 2 compares the model with itself (sensitivities and paired differences), and no published value enters a test.

### Plan amendment needed

- Sec. 6.2 "Needed later" adds: `tools/input_authority_configs.jl`, `tools/input_authority_design.toml` (with `[controller]` and `[criteria]`), `experiments/input_authority_report.jl`, `experiments/configs/input_authority_steady_smoke.toml`, the OM smoke member Q (P_I pulse), and tests IA1 to IA5 and IA7 to IA17 (IA5 split (A)/(B); IA6 retired).
- The one-cycle kind is the existing `pulse` kind. `omega_pulse.jl` is not changed.
- A's layout (one run, many solves; F in `[departures]`, the perturbation composed by the script), its inputs and its metric set (no β).
- B runs on the plant. Its run length follows decision 3. Its reference and floor reference are rerun at item 2's commit (decision 6 (a)).
- Definitions ID1, ID3, ID5, ID6 and ID7 as recorded above. ID2 follows decision 2 and ID4 follows decision 5.
- The C2.3 amendment, or the stated outcome, per decision 4. If decision 2 (b) is taken, the C2.1 amendment that removes the ratio clause, approved as an amendment in its own right (Sec. 7 q. 6 covers only the sizes, $`s^*`$ and $`f^*`$). If decision 1 (a) is taken, the Sec. 2.3 exception.
- C2.2 and C2.4 are "not evaluated (deferred)". The D011 impact column is revised in the same PR. The D023 entry is revised for the molar basis.

### Mutation checks

- IA1 (a): compose as F + s instead of F × (1 + s) → fails. Use the snapshot's `t_ads_s` as the nominal → fails.
- IA1 (b): write delta = s (absolute) → fails.
- IA1 (c): type `t_ads_factor` in the tool, then change the snapshot copy in a temp directory → fails.
- IA1 (d): give the changed config a different `[timing] fine` → fails.
- IA1 (e): drop `f_star` from one config → fails.
- IA1 (f): write the N = 30 numerics into a B config → fails.
- IA1 (g): give the B reference `warmup_cycles` = 4 → fails.
- IA2 (a): remove the $`P_H \ge P_I`$ ordering check → the 0.95-size case runs, and the test fails. Remove the script's size check → the size-0 config makes a run directory, and case 8 fails.
- IA2 (b): accept $`s^*`$ = 0 → fails.
- IA2 (c): skip the warm-up comparison of a pair → fails.
- IA3 (A): replace the 1.0 factor by nextfloat(1.0) → fails.
- IA3 (B): set Z's delta to 2^-30 s → nonzero effects, fails.
- IA4: give `PrecommittedPolicy` a t_ads one ulp above nominal → fails.
- IA5 (A): build the override without `parameters` (D_L left to Mocca) → `AxialDispersion` differs, fails. Use $`v\,P_H/P_{H,nom}`$ → fails.
- IA5 (B): build the plant at P_Hnom instead of the departed P_H → port fields differ, fails.
- IA7: divide by (1 + s) instead of s → fails.
- IA8: let the outcome check ignore fallback = "cap" → (a) fails. Remove the call of the outcome check from the evaluation function → the forced run goes on past its first solve, and (b) fails. Record a constant fallback "none" in `sensitivities.csv` → (c) fails only if a smoke solve falls back; otherwise this mutation is not caught, which is the stated limit of (c).
- IA9: run the floor solves at T* → the field-by-field check fails. Set `[css] tol` to 1e-8 in the floor solves → fails.
- IA10: point the output at the repository instead of `RESULTS_ROOT` → the repository check fails.
- IA11: make `resolve_stop` merge every stop onto the last kept boundary before it → P's realised t_ads at k = 1 moves below committed and `merged` = true, fails. Expect `P_I_committed_Pa` of Q equal to R's at k = 1 → fails, as expected for that wrong expectation. Compare t_run_s of the t_ads pair at k ≥ 2 → fails, as expected for that wrong expectation.
- IA12: subtract with the cycle index shifted by one → fails. Use M_CO2 = 0.044 → the E_T check fails.
- IA13: take the floor from the smaller pulse → fails.
- IA14: use > instead of ≥ → the exactly-0.5 case fails. Hard-code 0.5 → the $`s^*`$ = 0.75 case fails. Divide by ΔPu_sus = 0.0 → Inf in the output, fails.
- IA15: use per-unit S → fails. Hard-code 2 → the $`f^*`$ = 3 case fails.
- IA16: write an outcome text for C2.3's cycle-2 clause → fails.
- IA17: drop `criteria.csv` → fails.


## Items 7b and 4: plant reference, R3 and energy range at fixed purity (plan Sec. 6.4)

**Scope.**
- 7b runs the 7a cell script (`experiments/iso_purity_cell.jl`) on the frozen plant over the 7a node grid. Each (node, P_I) gets one member, with dt_ads = 0.01 s at the design cell and 0.05 s elsewhere (plan line 293).
- 7b needs four pieces of code: a config tool with its own snapshot, a cluster manifest and a Mac batch file; a 7b report that reads one-target plant cells at two resolutions; a per-flow-node y_feed search for R3; and, under decision 2, an energy series written by the cell.
- Item 4 reads 7b's cells and computes R_E(d) (line 296), with criteria rows ER1 to ER5 and a resolution check.
- The comparator of question 8 (a), Pai, Prasad and Rajendran 2021, is doi 10.1021/acssuschemeng.0c08933 (identified by the user, 2026-12-23; PDF in `docs/papers/`). Its short-form spec `pai2021` is a draft on branch `docs/pai2021-spec`, and the energy expressions it needs are in the paper's Supporting Information, not yet in `docs/papers/`. Its tests (EC) are blocked until the spec is verified. Until it exists the item 4 outcome is "range reported, no verdict" (line 301; ER3).
- The B1 Monte Carlo reference (question 5, lines 293 and 330) is part of 7b. It is defined at the January draws' load points, and the January Monte Carlo design does not exist yet. It is therefore listed under Blocked. This list covers 7b's node-grid run on the nominal plant, which line 293 asks for in its own right.
- No test reproduces a published value, so there is no validation-tier test. Everything is in the fast tier except RF4 (d) and RF8, which are pre-merge checks outside the tiers. Only RF4 and RY5 simulate, as smoke runs at tiny N. Everything a test writes goes under `mktempdir()`.
- ID families: RF (7b tool and report), RY (R3) and EC (comparator) are unused in `test/`, `docs/`, `tools/`, `experiments/` and `src/`. ER appears only at plan line 303. The project definitions in "Recorded without asking" are labelled RD1 to RD14. RD is unused.
- The 7a report cannot read 7b cells as it stands, so the 7b reader is new or refactored code (RF5). Four things stop it. `read_cell` requires `target2.toml` (`experiments/iso_purity_report.jl:171-177`). `node_grid` requires one `dt_resolution` across cells (:267-268) and reads `summaries[2]` (:253, :270). `c2a_members` requires the N = 30 pair (:125-127). `EVALUATION_COLUMNS` (:35) has no `E_T_J_per_kg` or `wall_s`.

### A. 7b config tool and snapshot
Proposed `tools/plant_reference_configs.jl`, which reuses `design_point`, `model_tables` and `cell_config` of `tools/iso_purity_configs.jl`. Its input is the new `tools/plant_reference_design.toml`, and its snapshot is the new `tools/plant_reference_inputs.toml`.
Test file `test/plant_reference_configs.jl`, group `core` of `test/groups.jl`.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| RF1 (a) | Node grid and members | The test rebuilds the axes from `tools/mpc_training_design_launch.toml` [feed] without calling `design_point`, as IP4 (a) does (`test/iso_purity_configs.jl:131-133`): y_axis = [y_table[1] - m sigma_y; y_table; y_table[end] + m sigma_y], and f_axis the same way with flow_table and sigma_f, where m = margin_sigmas. There are 8 x 8 x 9 = 576 configs, and the set of [feed_node] values is the product of these two axes. Cross-artefact check: each member's P_I departure and t_ads box equal those of the committed 7a config with the same indices (`experiments/configs/iso_purity/c2a/cell_y<i>_f<j>_p<k>.toml`). The only [departures] entry is `operating.P_I`. | exact (`==`; the axes are formed by the same arithmetic on the same file values) | plan line 293; question 2 (a), line 314 | fast |
| RF1 (b) | Resolution pattern and design-node rule | The 9 members at the design node have `dt_resolution` equal to the input's design value, and the other 567 have the input's other value. The input file holds 0.01 s and 0.05 s. The design members are exactly the 9 at the node that `design_node` returns when the test calls it as `design_node((; y_axis, f_axis), nominal)`. Here y_axis and f_axis are the sorted unique [feed_node] y_feed and flow_factor of the generated configs, and nominal = `nominal_decision` of the nominal snapshot that the launch design's [case] nominal names (`tools/mpc_nominal_point.toml`), with the generated configs' [case]. `design_node` (`experiments/iso_purity_report.jl:326-332`) reads only `grid.y_axis` and `grid.f_axis`, so the two axes stand in for `node_grid`, which needs finished runs. `nominal_decision` (:303) and `design_node` move to one shared file, `experiments/common/design_node.jl`. The tool, the 7a report and the 7b report all include that file and none defines its own rule, so the tool and the reports cannot pick different nodes. RF8 shows that the 7a report is unchanged by the move. | exact | plan line 293; RD2 | fast |
| RF1 (c) | Plant numerics | The test checks this mapping against the launch design. ncells = [numerics] ncells. max_dt = [numerics] max_dt. first_dt === first_dt_factor * max_dt. nonlinear_tolerance = [numerics] nonlinear_tolerance = [css] nonlinear_tolerance. keep_step_pattern = [css] keep_step_pattern. Each key of `CELL_CSS_ENTRIES` (`experiments/iso_purity_cell.jl:25-28`) equals the design's [css] key of the same name. A consistency check, not an independent source: each member's [numerics] and [css] also equal `model_tables` of `experiments/configs/nominal_retune.toml` at (100, 0.125 s). The tool builds its configs with `model_tables` (`tools/iso_purity_configs.jl:359-361`), so this check only confirms the call. The launch-design mapping above is the expected value. min_dt and simulator are not compared (RD14). | exact (`===`) | plan Sec. 2.1 "Plant"; `tools/mpc_training_design_launch.toml` [numerics], [css] | fast |
| RF1 (d) | One target; configs accepted by the cell | [cell] target_purity = 0.90 with no `second_target_purity`. Every config passes `cell_settings`. The nominal t_ads (the nominal snapshot's factor times the row's t_ads) lies on both grids, so `grid_steps(t_low, t_nom, dt)` does not throw at 0.01 s or at 0.05 s. | exact | RD1; `experiments/common/iso_purity.jl` `grid_steps` | fast |
| RF1 (e) | Input refusals | `ArgumentError` naming y_feed (1) and flow factor (1) when the design feed is not a node. `ArgumentError` naming the value in s when a design or other resolution is <= 0 or off the box grid. An existing output directory is refused before anything is written. | exact (throws) | `.claude/rules/julia-code.md` input validation | fast |
| RF2 | Regeneration | Two generations are byte-identical, and equal to the committed configs, manifest and Mac batch file. | bitwise | IP4 (b) precedent | fast |
| RF3 (a) | Snapshot of the plant timing basis (RD7) and the PG bar (RD11) | On a synthetic results root, `tools/plant_reference_inputs.toml` records the plant run's load_build_s (built - script_start of load_timing.toml), compile_s (sum of timing.csv compile_s), solve_s (sum of wall_s - compile_s) and maxrss_bytes, with the SHA-256 of timing.csv, load_timing.toml and config.toml, by the rule of `snapshot_inputs` (`tools/iso_purity_configs.jl:209-222`). It refuses: a run that is not finished clean; a run whose config is not at the plant numerics (ncells 100, max_dt 0.125 s), naming both values; a file whose SHA-256 changed since the snapshot; and a [measurement] member that is not a 7b config. A measurement run whose config SHA-256 differs from the generated member is also refused. PG part (ER4): from a synthetic PG report named by run ID, [pg_bar] records the report's run ID and the SHA-256 of its targets.csv and observables.csv. It also records `bar`, `note`, `unit`, `ncells`, `max_dt_s` and `run` of the targets.csv row keyed on (combined `C_nominal`, route `newton`, id `v7-energy-pl0.07bar`, ncells, max_dt_s), with (ncells, max_dt_s) taken from the generated 7b configs' [numerics], not typed (the kept file has one row per pair, so the key must include the pair), and `value` and `unit` of the observables.csv row with that `run` and `id`. It refuses: a PG file whose SHA-256 changed since the snapshot; no matching row, or more than one, for that full key in either file; and a unit other than J/kg, naming the value. | exact (binary-fraction times; PG fields as written) | plan Sec. 4 (amended 2026-12-18); IP4 (d) precedent; decision 5; RD11 | fast |
| RF3 (b) | Projection on a synthetic snapshot | Evaluation bound per member: `chain_evaluation_bound(7000, 1)` = 15 at the design node, `chain_evaluation_bound(1400, 1)` = 13 elsewhere (box width 70 s, `cell_y7_f7_p5.toml` t_ads_low/high). `walltime_s` is the closed form of IP4 (d) on the larger bound, with the snapshot's plant timing basis. Core-hours are given per resolution class. Memory is labelled PROVISIONAL until a measured 7b member is read. | exact (integer ceilings, binary-fraction times) | plan Sec. 4; IP4 (d) | fast |
| RF3 (c) | Mac batch file | `plant_reference/batch.toml` lists the 576 members, each once, with the input's concurrency, in the schema of `experiments/launch.jl` (as `item5/batch.toml` of the 7a tool). | exact | plan line 10 (Mac 27-30 Dec or cluster); RD7 | fast |

### B. Energy series written by the cell (decision 2 (a))
Test file `test/haghpanah2013/iso_purity_cell.jl`, group `experiments`. RF4 (d) is a pre-merge check outside the tiers.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| RF4 (a) | `iter<k>_energy_series.csv` (step, Q m3 s-1, P Pa, dt s, P_1 Pa at the steady cycle; P_1 is the first-cell pressure at the step end, written on ads rows and empty elsewhere), written only when `[cell] energy_series = true` (decision 2) | A write/read consistency check, not a physics check: `E_press`, `E_ads`, `E_bd` and `E_evac` applied to the parsed series, with the spec's eta and gamma, equal the same evaluation's `performance.csv` `E_*_J` bitwise. The physics is covered by M4 to M6 (`test/haghpanah2013/metrics.jl:133-251`). | bitwise: the same functions on vectors that round-trip through `repr` | haghpanah2013 Eqs. (66)-(69), Table 3 (verified); `src/haghpanah2013/metrics.jl` `step_energy` | fast (smoke, tiny N) |
| RF4 (b) | The adsorption series is the special construction | The ads rows have Q = c.eps * A(c) * v_feed at the node, computed in the test from the parameters, and P = `inlet_face_pressure(P_1, v_feed, ncells, c)` (`src/haghpanah2013/metrics.jl:109`) of the series' own P_1 column (RF4 (a)), as the metrics row forms it from the step-end states. P_1 is finite and positive on every ads row and empty on every other row. A series taken from `face_flow` fails. | bitwise | `experiments/common/haghpanah2013.jl:367-378`; M5; FO5 | fast (smoke, tiny N) |
| RF4 (c) | Series from the same cycle as the steady row | On fabricated files: with `frozen = false` the series read is cycle 0's. With `frozen = true` it is the last fallback cycle's, the row `steady_row` takes (`experiments/iso_purity_cell.jl:118-124`). A series without the steady row's cycle is refused, naming the run ID and cycle. | exact | question 14 (b); `steady_row` | fast |
| RF4 (d) | Frozen path without the flag | `tools/frozen_path_check.jl` between the PR's base and head is byte-identical. Its `SCRIPTS` (now cycle, css_cycle, breakthrough, mpc_training) is extended with the smoke configs of every other `newton_route` caller: iso_purity_cell, nominal_retune, omega_pulse, closed_loop. | bitwise | FO1, W22 precedent | pre-merge, outside tiers |
| RF4 (e) | The new key is the only one added | `CELL_ENTRIES` gains only `energy_series`. An unknown [cell] entry is still refused, and a non-Bool `energy_series` is refused, naming the value. | exact (throws) | IP-S precedent | fast |

### C. 7b report
Proposed `experiments/plant_reference_report.jl`. It reuses the 7a report's `node_choice`, rules and diagnostics, with `node_grid` taking a per-node resolution and one or two targets.
Test file `test/plant_reference_report.jl`, with fabricated runs from `test/plant_reference_report_helpers.jl`, group `core`. RF8 is outside the tiers.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| RF5 (a) | Resolution and numerics pattern | It accepts exactly the RF1 (b) pattern. It refuses each of the following, naming the run ID and the value in s or the entry: a 0.05 s member at the design node; a 0.01 s member elsewhere; a member at other [numerics] or [css] (all [css] keys compared across members); a second target; a missing or duplicate cell. It needs no N = 30 pair. | exact (throws / accepts) | plan line 293; RD2 | fast |
| RF5 (b) | One-target cells | A cell with `target1.toml` only is accepted by the 7b reader. The 7a `read_cell` still refuses it, and IP8 is unchanged. | exact | `experiments/iso_purity_cell.jl:288-290`; `experiments/iso_purity_report.jl:171-177` | fast |
| RF5 (c) | Columns item 4 and RF7 need | `E_T_J_per_kg` and `wall_s` of evaluations.csv are read and must be finite. A missing or non-finite value is refused, naming the column, the run ID and the evaluation. | exact (throws) | input validation | fast |
| RF5 (d) | Provenance and batch kinds | A dirty run is refused, naming the run ID. So is a run not on origin/main. Every missing run directory is named in one error before any provenance is read. Batches from `experiments/array_check.jl` and from `experiments/launch.jl` are both accepted through `load_batch`. | exact (throws / accepts) | `experiments/iso_purity_report.jl:104-150`; plan line 10; RD13 | fast |
| RF6 (a) | Smoke run on a synthetic 7b check (3 x 3 nodes x 3 levels, binary-fraction values, `RESULTS_ROOT` = `mktempdir()`) | `reference.csv` gives per node: R*(d), the chosen point's Re under the 7a rules (tie rule, unreachable rule, M1-M6); Re_best, the best recorded feasible Re as `re_shortfall` (`experiments/iso_purity_report.jl:627`); and E_T_step (ER5). All equal the constructed values. `energy_range.csv` and `criteria.csv` rows are as in ER1 to ER5. IP3, IP5, IP8 and IP9 pass unchanged. | exact (binary fractions) | plan Secs. 3.7, 6.4; IP8 precedent | fast |
| RF6 (b) | Report config and run directory | Unknown or missing config entries are refused before a run directory exists. The run directory is written once. Provenance records the commit, the Manifest.toml hash and the seed. A refusal leaves no run directory. | exact | `experiments/README.md`; "Report refusals" precedent (`test/iso_purity_report.jl:597`) | fast |
| RF7 | Timing summary for the January per-draw cost | Per member: load_build_s (built - script_start of load_timing.toml), the sum of `wall_s`, and their total. `wall_s` is the `newton_route` time only (`experiments/iso_purity_cell.jl:174-176`). Mean and maximum of each per resolution class, and the evaluation count. Checked against a synthetic load_timing.toml and evaluations.csv. | exact (binary fractions) | plan line 303; RD10 | fast |
| RF8 | The refactored 7a report reproduces the kept one | Rerun the 7a report config at the new commit into a temporary RESULTS_ROOT that reads `results/`. Then compare map.csv (except its first comment line, `# report_run = ...`), cells.csv, criteria.csv, diagnostics.csv, jumps.csv, pair.csv and inputs.toml with `iso_purity_report_20261223T115157.198Z_2692ee2` byte for byte. pair.csv is included because the refactor touches the N = 30 pair requirement of `c2a_members` and `pair_rows`. inputs.toml holds tracked-file SHA-256s, the values used and the fixed input run IDs (c2a_check, nominal_run, pair runs), but not the report's own run ID or any time, so it is compared too. config.toml and provenance.toml are left out, because they carry the commit and start time. | bitwise | frozen-path precedent (FO1) | pre-merge, outside tiers (results/ is not in CI) |

### D. Item 4: R_E(d), its criteria rows and resolution check (in the 7b report)
Test file `test/plant_reference_report.jl`, group `core`.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| ER1 (a) | R_E on a synthetic node with all 9 levels found | Constructed E_T values (J kg-1) with max - min = 3 * 2^14 and E_T at the nominal level = 2^20 give R_E = 3 * 2^-6. | exact (`==`, binary fractions) | plan line 296 | fast |
| ER1 (b) | Scale invariance | Multiplying every E_T by 2^3 gives a bitwise-equal R_E. | bitwise | invariant: R_E is a ratio of energies | fast |
| ER1 (c) | Nominal level | The nominal P_I is the Table 6 row's P_I (`table6_operating(P_L)`) and equals level 5 of 9 bitwise. A grid with no level equal to it is refused, naming P_I in Pa. | exact | RD4 | fast |
| ER1 (d) | max_d R_E | The largest R_E over nodes with a defined R_E, and its node label, on a 3 x 3 synthetic grid. | exact | plan line 299 | fast |
| ER1 (e) | Curve with one point | A curve holding only the nominal level gives R_E = 0. | exact | closed form | fast |
| ER2 (a) | Points off the curve | `infeasible_in_bounds` and `stopped_M1` levels, and evaluations failing M1, are left out of the curve. Their recorded E_T is constructed above the curve's max and does not change R_E. `n_infeasible` and `n_stopped` per node equal the constructed counts. | exact | RD3 | fast |
| ER2 (b) | `lower_end_feasible` levels (decision 1) | Excluded and counted in `n_lower_end`. | exact | decision 1 | fast |
| ER2 (c) | Nominal level not on the curve (decision 1) | R_E is empty with status `nominal_not_on_curve`. The node is left out of max_d and named in the criteria detail. | exact | decision 1 | fast |
| ER2 (d) | Unreachable node; node without a point | R_E is empty with status `unreachable` or `no_point`, and the node is counted. | exact | plan Sec. 3.7 M1 (unreachable rule) | fast |
| ER2 (e) | Refusal | An E_T <= 0, missing or non-finite at a curve point is refused, naming the run ID and the value in J kg-1. | exact (throws) | input validation | fast |
| ER3 | Verdict without a comparator | `criteria.csv` row `no_energy_term`: status `no verdict`, value max_d R_E, detail "range reported, no verdict: comparator of question 8 (a) not verified". Never `pass` or `flag`. | exact (text) | plan line 301; question 8 (a) | fast |
| ER4 (a) | Resolution check with a bar, on a synthetic [pg_bar] snapshot (decision 5) | [pg_bar] `bar` = 2^10 J kg-1 (from targets.csv) with [pg_bar] `value` = 2^20 J kg-1 (from observables.csv for that row's run and id) gives b_rel = 2^-10. The node threshold is 2 b_rel + 2 max_k abs(E_T_step_k) / E_T_nom. With E_T_step = 0: a node with R_E = 3 * 2^-6 is `resolved`; one with R_E = 2^-9 = 2 b_rel is `not resolved` (strict >); one with 2^-10 is `not resolved`. With max abs(E_T_step) = 2^12 and E_T_nom = 2^20, the threshold rises by 2^-7. | exact (binary fractions) | plan line 300; decision 5 | fast |
| ER4 (b) | Bar input of the report | The 7b report reads the bar and its denominator only from [pg_bar] of the tracked snapshot `tools/plant_reference_inputs.toml` (RF3 (a)), never from `results/`, and records the snapshot's SHA-256 in inputs.toml. The snapshot is named in the report config. b_rel = [pg_bar] `bar` / [pg_bar] `value`. A [pg_bar] with a missing field, or whose (ncells, max_dt_s) differ from the cells' [numerics], is refused, naming the field or both values. | exact (throws / reads) | decision 5; RD11 | fast |
| ER4 (c) | Empty bar | An empty `bar` gives the criteria row `resolution_check` with status `not available` and [pg_bar] `note` (the targets.csv `note`) copied into the detail. The row is never dropped. | exact (text) | plan line 300 | fast |
| ER4 (d) | Current inputs | The committed snapshot's [pg_bar] names `x1_report_20261215T204625.470Z_363ff20` and holds its row at (100, 0.125 s) with `bar` empty (D004, D018). Given it and synthetic cells, the report writes `resolution_check` as `not available`, with the row's `note` in the detail. The test reads only the committed snapshot, so it runs without `results/`. | exact | `results/x1_report_20261215T204625.470Z_363ff20/targets.csv` line 5, read into the snapshot by RF3 (a) | fast |
| ER5 | E_T grid step per curve point | E_T_step = E_T(found) - E_T(below), with both values from evaluations.csv by `evaluation` and `evaluation_below` of `target1.toml`. Its abs maximum per node is written beside R_E, labelled with the node's dt_resolution. The value is empty for a `lower_end_feasible` point and for a point with no point below. | exact (binary fractions) | RD12; `experiments/iso_purity_cell.jl:232-240` | fast |

### E. R3: lowest y_feed per flow node at which 0.90 recovery is reachable (decisions 3 (a), 4 (a))
Proposed config tool `tools/r3_configs.jl` and script `experiments/r3_reach.jl`, with one member per (flow node, P_I level). An "evaluation" of R3 is one t_ads line: an iso-purity chain at one (y, f, P_I) at 0.05 s, with at most `chain_evaluation_bound(1400, 1)` = 13 plant solves.
Test files: `test/r3_reach.jl`, group `core` (RY1 to RY4, RY6 to RY9); `test/haghpanah2013/r3_reach_smoke.jl`, group `experiments` (RY5).

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| RY1 | Bracket per (flow node, P_I level) line from the 7b grid | Each line's pattern over the 8 y nodes is the RY4 (a) predicate on that line's own 7b members, one per (node, P_I) (line 293). The bracket is that line's own. Pattern [F, F, T, T, T, T, T, T] gives the bracket (y2, y3). All T gives status "reachable at the lowest node", lowest y = y1, and no member. All F gives status "unreachable on the axis", no value and no member. A non-monotone pattern [F, T, F, T, ...] is flagged, and the bracket is (the largest unreachable node below the smallest reachable one, that reachable node). Mixed column: level k is all F and level k' is [F, F, T, ...]. Level k gets its status and no member, level k' gets (y2, y3), and the flow node's value comes from k' alone. The flow node's value is the minimum over its lines that have a value. Its status is "unreachable on the axis" iff every line's is. | exact | plan line 294; decision 3 (a); RD9 | fast |
| RY2 | y grid in the bracket | n = ceil((y_b - y_a)/dy). The ends equal the node values bitwise, and the spacing is (y_b - y_a)/n <= dy. dy is read from `tools/mpc_training_design_launch.toml` [feed] sigma_y, not typed. dy <= 0 is refused, naming the value with unit 1. | exact | decision 3 | fast |
| RY3 | Bisection on a synthetic monotone reach function | Finds the smallest grid y with reach true. Uses at most ceil(log2 n) evaluations inside the bracket and repeats none. The bracket ends are the line's own 7b members (RY1), unreachable at y_a and reachable at y_b on that line by construction, and are not re-evaluated. A line that stops `stopped_M1` stops the member, and the member is recorded as stopped. | exact | IP1/IP7 precedent; plan Sec. 3.7 M1 | fast |
| RY4 (a) | Reach predicate (decision 4) | True iff some M1-passing evaluation has Pu >= 0.90 and Re >= 0.90, with equality counting (Re_best >= 0.90). Constructed cases at 0.90 - 2^-20, 0.90 and 0.90 + 2^-20. The node's value is the minimum over its P_I lines of each line's lowest y. | exact | plan line 294 (threshold); haghpanah2013 V7 as background only | fast |
| RY4 (b) | Agreement with the 7b reference | At a synthetic node where the 7a-rule chosen point is the best recorded one, R3's reach at the node equals `R*(d) >= 0.90` from RF6. | exact | decision 4 | fast |
| RY5 | R3 member end to end | Smoke config at tiny N, with two y points in a constructed bracket. It writes `r3.toml` (status, lowest y, lines evaluated, solves) under `RESULTS_ROOT` = `mktempdir()`, with commit, Manifest.toml hash and seed in provenance. | structure exact | `experiments/README.md` smoke rule | fast (smoke) |
| RY6 | R3 config tool | One member per (flow node, P_I level) line that has a bracket. That is the 72 lines (8 flow nodes x 9 levels) minus the lines to which RY1 gives a status (all T or all F). On a synthetic snapshot with constructed patterns, the member set and count equal the constructed ones, and each member carries its own line's bracket. The bracket comes from a tracked snapshot of the 7b report, with its run ID and SHA-256 recorded. Regeneration is byte-identical. | bitwise | IP4 (b) precedent | fast |
| RY7 | R3 input refusals | Refused before a run directory exists, each naming the value with its unit: a y outside the bracket or outside (0, 1); a flow factor that is not a 7b node; a P_I that is not a 7b level; [numerics] or [css] differing from 7b's "elsewhere" members; an existing output directory. | exact (throws) | input validation; RD8 | fast |
| RY8 | R3 cost projection | On a synthetic snapshot: members x ceil(log2 n_max) lines x 13 solves x the RF3 (a) basis, with walltime and core-hours by the IP4 (d) closed form. | exact (integer ceilings, binary fractions) | plan Sec. 4 | fast |
| RY9 | R3 reported, no criterion | The R3 table is written per flow node (lowest y or the RY1 status, and the line it comes from) and per line (lowest y or status, the monotonicity flag, lines evaluated, and the dt_resolution of each bracket end, RD8). No `criteria.csv` row exists for R3. | exact | plan line 294; RD6 | fast |

### F. Comparator (blocked until a verified short-form spec exists)
Test file `test/pai2021/efficiency.jl`. The group is set when the spec exists.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| EC1 | eta(P) function | The values of `test/reference/pai2021.toml` at their stated pressures. | read from the file | the spec (absent) | fast |
| EC2 | Constant-efficiency limit | With eta(P) set to the constant eta of haghpanah2013 Table 3, the Pai-form step energies equal `step_energy`. The Pai form sums x_k/eta(P_k) inside the sum, while `step_energy` divides once at the end (`src/haghpanah2013/metrics.jl:141`). | rtol = n_steps * eps(Float64): the round-off of moving one division into an n-term sum | analytical limit | fast |
| EC3 | Comparator C(d) on synthetic series (decision 6) | Under decision 6 (b), the literal reading: C(d) = R_E_Pai(d), (max - min of E_T_Pai over the curve points) / E_T_Pai(nom). Under (a), the amendment: C(d) = max over curve points k of abs(E_T_Pai(k)/E_T_Pai(nom) - E_T_const(k)/E_T_const(nom)). Either way C = max_d C(d), in closed form on binary fractions. Only the chosen form is implemented. | exact | decision 6; question 8 (a) | fast |
| EC4 | Verdict with a comparator | `pass` if max_d R_E <= C (EC3), otherwise `flag`, naming the node of max_d R_E. Equality counts as within. | exact | plan line 299 | fast |

### Decisions for the user

1. **Which points enter R_E(d).**
   - (a) Only levels whose line is `found`. `lower_end_feasible` levels (Pu above the target at the box's lower end, so not at fixed purity) are excluded and counted. A node whose nominal level is not on the curve gets an empty R_E, is counted and named, and is left out of max_d.
   - (b) Include `lower_end_feasible` points, labelled, and normalise a node without a nominal point by its nearest level.
   - Recommendation: (a). An at-bound point is not at the target purity, and a substitute denominator would be a new definition.
   - Rows: ER2 (b), ER2 (c) (decision 1).
   - **Answer (2026-12-23): (a).**
2. **Per-step energy series from the cell.** Should the cell write (Q, P, dt) at the steady cycle before 7b runs, behind `[cell] energy_series`, so that 7a and item 5 outputs stay byte-identical?
   - (a) Yes.
   - (b) No.
   - Recommendation: (a). Today's outputs hold only step totals (`bed_end_flows.csv`) and step-end profiles. Without a series, the Pai comparator later needs up to 576 more plant solves.
   - Rows: RF4 (a)-(e) (decision 2).
   - **Answer (2026-12-23): (a).**
3. **R3 structure and resolution.**
   - (a) One member per (flow node, P_I level) bisects y_feed on its own, all in one array. The node's lowest y is the minimum over its lines. This assumes each line's reach is monotone in y, which is checked on the 7b grid.
   - (b) Per flow node, each y point is a full 9-level cell, in about 4 sequential submissions.
   - For both, dy = the launch design's sigma_y, read from the file.
   - Recommendation: (a) with dy = sigma_y. It needs one submission instead of about four, and resolving below the feed noise has no use.
   - Rows: RY2, RY3, RY4 (a), RY5-RY8 (decision 3).
   - **Answer (2026-12-23): (a), with dy = sigma_y.**
4. **The recovery quantity R3 tests.**
   - (a) Re_best: the best recorded Re among M1-passing points with Pu >= 0.90, as `re_shortfall` defines it.
   - (b) R*(d): the 7a-rule chosen point's Re, which the tie rule can place below the best by up to the Re resolution.
   - Recommendation: (a). Line 294 asks where 0.90 is "reachable", and setup-todo line 96 calls it the lowest feed "at which 90 % recovery is reachable", which is a question of existence. R3 reports the quantity as Re_best, not as R*, and RY4 (b) checks that the two agree where they must.
   - Rows: RY4 (a), RY4 (b) (decision 4).
   - **Answer (2026-12-23): (a).**
5. **Resolution check of R_E.** Plan line 300 names the PG E_T bar. The kept PG report has none at (100, 1/8 s) (ER4 (d)).
   - (a) PG bar only: resolved iff R_E > 2 b_rel, with b_rel applied at every node as a stated assumption. On the current report the check is `not available`. E_T_step is reported with no role.
   - (b) As (a), with the t_ads grid term added: resolved iff R_E > 2 b_rel + 2 max abs(E_T_step)/E_T_nom. It is still `not available` while the bar is empty.
   - (c) As (b), with a substitute bar while the PG bar is empty, for example plant.csv's `difference` at (100, 0.125) plus `e_it_solver`.
   - Recommendation: (b). The grid term is measured in the same run at every node and at both resolutions. Without it, a range that the t_ads grid alone produces could count as resolved. (c) would override D004's finding that E_T has no combined bar.
   - The factor 2 follows because the error of a difference of two values is at most twice the bar, and the denominator's error is second order. The bar was measured only at the design-feed nominal point.
   - Rows: ER4 (a)-(d) (decision 5).
   - **Answer (2026-12-23): (b).**
6. **Comparator formula for question 8 (a).** This is needed only once the Pai spec is verified, so it can be asked then. The approved text is question 8 (a), decided 2026-12-16 (plan line 345), with Sec. 6.4 Criteria (line 299). The comparator is "the variation of E_T along the same iso-purity curve under Pai, Prasad and Rajendran 2021's pressure-dependent pump efficiency", and "no energy term" stands if max_d R_E(d) is within it.
   - (b) The literal reading of the approved text. C(d) = R_E_Pai(d), which is R_E (line 296) recomputed with Pai's eta(P) at the same curve points. The verdict compares max_d R_E(d) with C = max_d C(d).
   - (a) A plan amendment to question 8 (a), not a reading of it. C(d) = max over curve points k of abs(E_T_Pai(k)/E_T_Pai(nom) - E_T_const(k)/E_T_const(nom)). This is the error that the efficiency model puts on the relative curve, against which R_E is the signal. The verdict compares max_d R_E(d) with C = max_d C(d).
   - Recommendation: (a), as a dated amendment to question 8 (a). It tests the setup-todo argument that the range is below the energy model's own error, and a uniform efficiency error cancels in it, as it does in R_E. (b) compares two ranges, not a range with an error. Without an amendment, (b) applies.
   - Rows: EC3, EC4 (decision 6).

### Recorded without asking
- RD1. 7b bisects one target, Pu >= 0.90 on the plant. Question 4 (b)'s bias aims the N = 30 map at plant purity 0.90 (plan line 326), so it does not apply on the plant itself.
- RD2. "Design cell" means the 9 members at the design node, one per P_I level. Plan lines 172 and 178 use 7a's design cell as M4's cross-check, "the iso-purity grid optimum at the design feed", which needs every level. The node is found by `design_node`, which moves with `nominal_decision` to `experiments/common/design_node.jl`, included by the tool and both reports (RF1 (b)). The resolutions are read from the input file. 7b has its own report and leaves map.csv and the 7a report outputs unchanged (RF8).
- RD3. The iso-purity curve at node d is, for each P_I level, that line's bisection point (target 1, status `found`), not the map's tie-chosen point. E_T is read from `target1.toml`. Points with Pu below the target (`infeasible_in_bounds`), `stopped_M1` lines and M1-failing evaluations are not on the curve (line 296, "along the iso-purity curve"), so they are excluded and counted. The approved plan only names ER1-ER2 (line 303).
- RD4. "Nominal P_I" is the Table 6 row's P_I. The nominal snapshot departs only in t_ads (`tools/iso_purity_configs.jl:309-310`). It is level 5 of 9 (`experiments/configs/iso_purity/c2a/cell_y7_f7_p5.toml:32`, P_I factor 1.0).
- RD5. B1 (question 5) is part of 7b (line 293). Question 5 defines it at the January draws' load points (line 330), so it waits for the January Monte Carlo design. The node-grid run on the nominal plant is the rest of line 293 and goes ahead now.
- RD6. R3 is reported only, with no criterion row. Line 294 rests "no recovery constraint" on the maximisation argument "whatever R3 finds". That is a logical argument and not a result-independent decision about R3. The wording is pointed out here so that it can be confirmed.
- RD7. Manifest timing basis: the plant run `css_cycle_20261215T153222.330Z_33efce4` (item 5 (A)). Its timing.csv and load_timing.toml are read into a new snapshot `tools/plant_reference_inputs.toml` by the rule of `snapshot_inputs`. `tools/iso_purity_inputs.toml` [bias] holds only that run's purities and hashes, and its [timing] is the N = 30 run. The memory basis is one measured 7b member on the Mac (Sec. 4, amended 2026-12-18). The tool writes both a cluster manifest and a Mac batch file, because line 10 leaves the machine open. The machine is a scheduling yes or no later.
- RD8. R3 lines run at 7b's "elsewhere" numerics (0.05 s). Line 293 sets 0.01 s only at the design cell. A bracket end at the design node (y index 7 of 8) is a 0.01 s 7b member. It is taken as it is, not re-solved at 0.05 s, and the R3 table labels each end with its dt_resolution (RY9).
- RD9. R3's search range is the 7b y axis. Each (flow node, P_I) line has its own bracket from its own 7b members, as in RY1. Monotonicity of reach in y along each line is checked on the 7b grid and reported.
- RD10. The per-member cost is reported as load_build_s plus the sum of wall_s, with each part also given on its own.
- RD11. b_rel's bar comes from targets.csv `bar` and its denominator from observables.csv `value` of the same run and id. targets.csv has no value column. The snapshot tool reads both into [pg_bar] of `tools/plant_reference_inputs.toml` with their SHA-256 (RF3 (a)). The 7b report reads only that snapshot (ER4 (b)), as the 7a report reads the nominal point through `tools/mpc_nominal_point.toml`.
- RD12. E_T_step (ER5) is reported per curve point and per node in every case. Its role in the check is decision 5.
- RD13. 7b runs are accepted from both batch kinds, with the 7a provenance rules (clean tree, on origin/main).
- RD14. The launch design's `min_dt` and `simulator` are interface-only (plan Sec. 2.3; the cells are Newton on the step layout), so RF1 (c) does not compare them.

### Blocked
- **Comparator spec.** The paper is Pai, Prasad and Rajendran, ACS Sustainable Chem. Eng. 9 (2021) 3838–3849, doi 10.1021/acssuschemeng.0c08933 (identified by the user, 2026-12-23). Table 1 (p. 3840) prints the vacuum pump efficiency as a function of pressure. The short-form spec `docs/specs/pai2021.md` is a draft on branch `docs/pai2021-spec`. Its open items are the energy expressions in which η enters (in the Supporting Information, not yet in `docs/papers/`), the unit of η, the pressure it takes, whether the compressor uses it, and its range (spec M1, A1–A3, U1–U3). The paper prints no η value at a stated pressure (spec M2). EC1-EC4 and any verdict on "no energy term" are blocked until the spec is verified.
  - The spec must contain: the eta(P) formula with its pressure variable (instantaneous suction or face pressure), units and range of validity; what happens outside that range (extrapolating would be a deviation); the steps it applies to (blowdown and evacuation only, or the compressor too); the discharge pressure; and the printed values for EC1.
- **Resolution check on current inputs.** The kept PG report has no E_T bar at (100, 1/8 s). At `C_nominal` / newton / `v7-energy-pl0.07bar` / (100, 0.125), `bar`, `bar_discretisation`, `e_space` and `e_time` are empty. The note reads "no combined error: space study resolved; fine time study NTF oscillatory (D018)", in line with D004. `missing_parts` is empty because no combined error was formed. ER4 therefore gives `not available` on the real run under decisions 5 (a) and (b).
- **B1 per-draw references.** These need the January Monte Carlo design and its load points (RD5).
- **Cycle-mean scoring feed** (line 295). No 7b or item 4 test covers it. January scoring would read `y_feed_mean` and `v_feed_mean_m_s` of cycles.csv (`experiments/mpc_training.jl:573`, `feed_statistics`). These are duration-weighted over every segment, including blowdown and evacuation, when no feed enters. The January plan has to define the averaging window and how a cycle's mean feed maps to a B1 load-point reference.
- **January per-draw cost.** It needs the January load-point count. RF7 supplies the per-member basis only.
- **Under decision 2 (b) only:** the comparator would later need plant re-solves of every curve point (up to 576).

### Reference values needed
- `test/reference/pai2021.toml`: values for EC1. The paper prints no η value at a stated pressure, only the expression of Table 1 (spec pai2021 M2), so what the file holds (the printed coefficients, or values computed from them) is the user's decision once the spec is verified.
- No other reference value is needed. ER, RF and RY use closed forms and constructed values. The PG report and the plant run are read by run ID through snapshots.

### Plan amendment needed
- Record RD1-RD14 as dated amendments to Sec. 6.4. Record the definitions of ER1-ER5 (R_E, exclusions, verdict row, resolution check, E_T_step), replacing the bare "ER1-ER2" of line 303.
- Record the answers to decisions 1 to 5, and decision 6 when the spec is verified. If decision 6 is (a), record it as a dated amendment to question 8 (a).
- State that the resolution check is `not available` on `x1_report_20261215T204625.470Z_363ff20` (no E_T bar at (100, 1/8 s); D004, D018).
- Name the new files: `experiments/common/design_node.jl` (`nominal_decision` and `design_node` moved from `experiments/iso_purity_report.jl`), `tools/plant_reference_configs.jl`, `tools/plant_reference_design.toml`, `tools/plant_reference_inputs.toml`, `experiments/plant_reference_report.jl`, `tools/r3_configs.jl` and `experiments/r3_reach.jl`. Also the extension of `tools/frozen_path_check.jl` `SCRIPTS`, and the new cell key `energy_series` (decision 2 (a)).
- State that B1 stays in 7b and waits for the January design (RD5), and that the cycle-mean feed window is defined in the January plan.
- Point out line 294's "whatever R3 finds" (RD6) for confirmation.
- The paper identity and DOI of the Pai comparator (identified by the user, 2026-12-23).

### Mutation checks
- RF1 (a): drop one flow-axis node in the tool. The count and set assertions fail.
- RF1 (b): give the design node 0.05 s, or have the tool pick the node one flow index away from the one `design_node` returns. The design-member assertion fails.
- RF1 (c): write first_dt = max_dt. The mapping assertion fails.
- RF1 (d): emit `second_target_purity`. The no-second-target assertion fails.
- RF1 (e): remove the design-node check. `@test_throws` fails.
- RF2: add a timestamp comment to one config. The byte comparison fails.
- RF3 (a): read the N = 30 [timing] of `tools/iso_purity_inputs.toml`. The basis and SHA assertions fail. Take observables.csv `value` of another id. The [pg_bar] value assertion fails.
- RF3 (b): use the bound 13 at the design node. The walltime closed form fails.
- RF3 (c): list one member twice. The member-set assertion fails.
- RF4 (a): sum the series with eta = 1. The bitwise equality fails.
- RF4 (b): write the ads series from `face_flow`, or write P_1 on every row. The Q and P assertions, or the empty-P_1 assertion, fail.
- RF4 (c): always take cycle 0's series. The frozen case fails.
- RF4 (d): change one byte of a smoke output without the flag. The frozen-path check reports a difference.
- RF4 (e): accept any [cell] key. The unknown-entry refusal fails.
- RF5 (a): accept any resolution. The refusal tests fail.
- RF5 (b): require target2.toml in the 7b reader. The one-target acceptance fails.
- RF5 (c): skip the E_T column check. `@test_throws` fails.
- RF5 (d): skip the dirty check. `@test_throws` fails.
- RF6 (a): write the tie-chosen Re as Re_best. The constructed reference fails.
- RF6 (b): create the run directory before checking the config. The no-directory assertion fails.
- RF7: sum only wall_s as the member total. The total assertion fails.
- RF8: change the 7a tie rule in the refactor, or drop the pair requirement. The byte comparison of map.csv, or of pair.csv, with the kept report fails.
- ER1 (a): divide by the curve's mean. The value 3 * 2^-6 fails.
- ER1 (b): add a fixed J kg-1 floor to the range. The invariance fails.
- ER1 (c): take level 4 as nominal. Both the value and the refusal fail.
- ER1 (d): take the minimum over nodes. The max assertion fails.
- ER1 (e): return an empty R_E for a single point. The 0 assertion fails.
- ER2 (a): include an infeasible line's highest-Pu point. R_E changes and the test fails.
- ER2 (b): include `lower_end_feasible` levels. The count and value fail.
- ER2 (c): substitute the nearest level as the denominator. The empty-status assertion fails.
- ER2 (d): give an unreachable node R_E = 0. The status assertion fails.
- ER2 (e): accept E_T = 0. `@test_throws` fails.
- ER3: emit `pass` when R_E < 0.02. The status text fails.
- ER4 (a): use >= instead of >, or drop the grid term. The equality node and the raised threshold fail.
- ER4 (b): accept a [pg_bar] at (100, 0.05 s). The refusal fails.
- ER4 (c): drop the row when the bar is empty. The row-present assertion fails.
- ER4 (d): treat an empty bar as 0. The status `not available` fails.
- ER5: take E_T_step from the box's lower end. The constructed value fails.
- RY1: take the bracket from the highest unreachable node overall, or from the column's pattern (any level reaches). The non-monotone case, or the mixed-column case, fails.
- RY2: use floor for n, or type dy = 0.001. The spacing assertion, or the read-from-file assertion with a changed design value, fails.
- RY3: re-evaluate the bracket ends. The no-repeat assertion fails.
- RY4 (a): use > 0.90. The equality case fails.
- RY4 (b): use the chosen Re with a tie offset. The agreement case fails.
- RY5: write outside RESULTS_ROOT. The temp-root assertion fails.
- RY6: leave members unsorted, or give a member to an all-F line. The byte comparison, or the member count, fails.
- RY7: accept a flow factor off the 7b axis. `@test_throws` fails.
- RY8: drop the ceil. The integer closed form fails.
- RY9: emit a `criteria.csv` row for R3. The no-row assertion fails.
- EC1-EC4: planned when the spec exists. Each test is first run against a wrong expected value.


## Item 5 follow-up: steady-state gains across controller `max_dt` (plan Sec. 3.5, amendment 2026-12-26)

**Scope.** The check of the plan's amendment of 2026-12-26: at `max_dt` = 1, ½, ¼ and ⅛ s with `first_dt` fixed at 0.05 s, the N = 30 steady-state gains of Pu, Re, E_T and productivity in t_ads and P_I against item 5's plant gains, and one run's wall time at each step. Approved by the user on 2026-12-26 with the plan.

All tests are fast tier. The config tests generate into `mktempdir()` and simulate nothing. The report tests use fabricated run directories with dyadic values (`test/controller_step_report_helpers.jl`, fixtures only), so every gain, resolution, time and median is exact; nothing reads `results/` or writes into the repository. "Exact" means `===` or byte comparison.

### A. Configs: `tools/controller_step_design.toml` to `tools/controller_step_configs.jl` to `experiments/configs/controller_step/`
File: `test/controller_step_configs.jl`, group `core`.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| SG1 (a) | Each step's configs: `[numerics]` is the retune config's with `ncells` and `first_dt` from phase B's `[controller.numerics]` and `max_dt` the step; seed, `[case]`, `[css]` and `[execution]` are the retune config's; the departures are item 5's expressions | `first_dt` === phase B's value at all four steps; `max_dt` === the step; t_ads factor === (t_nom ± h_t)/row t_ads; P_I factor === (row P_I ± h_P)/row P_I, with t_ads === the nominal factor | exact | user decision (2), 2026-12-26; plan Sec. 3.5 (C); `tools/closed_loop_design_phase_b.toml` | fast |
| SG1 (b) | At 1 s each generated config equals the committed item 5 config entry for entry (centre against `controller_model/cm_newton_n30_dt1.toml`, ± against `iso_purity/item5/gain_n30_*.toml`) | parsed TOML equal (`isequal`, bitwise) | exact | plan amendment 2026-12-26, the reuse argument | fast |
| SG1 (c) | `batch.toml` lists the 20 configs once each, with `css_cycle.jl` and one replicate; concurrency from the design file; `prepare = true`; the retune's seed | 20 distinct members, equal as a set to the generated configs; a design copy with concurrency 2 gives 2 | exact | experiments rule; launcher format of item 5's batch | fast |
| SG1 (d) | Every generated config is accepted by `css_cycle_settings` (parse only, no simulation) | no error | none | `experiments/css_cycle.jl` | fast |
| SG2 | Regeneration twice into temporary directories is byte-identical, and equal to the committed `experiments/configs/controller_step/` | equal byte for byte | exact | precedent of PG2 and IP4 (b) | fast |
| SG3 | The tool's refusals, each before anything is written, naming the key, value and unit | `ArgumentError` for: an existing output directory; a step that is not 1/k s (0.3 s); a repeated step; a step `check_whole_step_growth` refuses at phase B's `first_dt` and `min_dt` (1/32 s); phase B's `min_dt` above its `first_dt`; phase B's `nonlinear_tolerance` not the retune's; a base `[css]` entry not the retune's (`tol`); the base `[css] keep_step_pattern` not the retune's `[numerics]` one | none | plan amendment 2026-12-26; `experiments/closed_loop.jl` `controller_numerics`; `tools/closed_loop_configs.jl` | fast |

### B. Report: `experiments/controller_step_report.jl`
File: `test/controller_step_report.jl`, group `core`.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| SG4 | Gains per step on fabricated runs: each step's centre and ± runs in their slots, the lever's amplitude per input, the plant triple from item 5's batches | `central`, `forward`, `backward` and `resolution` of the 40 `gains.csv` rows equal the closed forms g, g + e/h, g − e/h and \|e\|/h of the fixture | exact (dyadic) | plan Sec. 3.5 (C); amendment 2026-12-19 (resolution) | fast |
| SG5 | Comparison with the plant per step and the summary rule, on three constructed sets. First: at 1 s a resolved opposite sign of ∂Re/∂t_ads; at ½ s that gain within its resolution; at ¼ s every Pu and Re gain the same sign (with resolved opposite signs of ∂E_T/∂t_ads and ∂productivity/∂t_ads, outside the rule); at ⅛ s one P_I run failing M1. Second: ½ s all the same sign, ¼ s one resolved sign difference (∂Pu/∂P_I), ⅛ s all the same sign. Third: 1 s as the first, ½ s and ⅛ s all the same sign, ¼ s a resolved sign difference of ∂Re/∂t_ads beside one P_I run failing M1 | First: statuses "resolved sign difference", "sign unresolved", "same sign", "not evaluated", both columns per row; E_T and productivity rows not in the rule; summary ¼ s, qualifying [¼ s], consistent, ⅛ s named as not evaluated in the note and in `not_evaluated_finer_max_dt_s`. Second: summary ½ s, qualifying [½ s, ⅛ s], "not consistent across finer steps" naming ¼ s. Third: summary ½ s, not consistent, ¼ s in `inconsistent_max_dt_s` and not in `not_evaluated_finer_max_dt_s`. No qualifying step gives "none", the note "no step qualifies" and no `consistent` key | exact | plan Sec. 3.5 Criteria (i); amendments 2026-12-19 and 2026-12-26 | fast |
| SG6 | Wall times per run and per step, from fixture `timing.csv`, `load_timing.toml` and provenance | hand values: run time = end − start; Newton = row 0 wall − compile; scheduled cycle = median of rows C + 1 to 2C; Newton-step cycle = median of rows 1 to C; per-step medians over five runs; the lower-bound label in `timing.csv`, `timing_steps.csv` and `summary.toml` | exact (dyadic times) | user decision (2), 2026-12-26; `newton_route` docstring (row meaning) | fast |
| SG7 | Each run's `config.toml` is checked bitwise against the expected model, and a mismatch is refused before the run directory, naming the run and the first differing key | refused: a ½ s run with scaled `first_dt`; a ± run at the wrong amplitude; a run filed under the wrong step; the plant's centre at N = 30 | none | plan Sec. 3.5 CM1 content | fast |
| SG7 (b) | Every committed `experiments/configs/controller_step/*.toml` equals the report's `step_model` at its step and slot, on the repository's tracked inputs (the smoke config's `[inputs]`, the step design's steps and `config_dir`), and no other config is there | parsed TOML equal (`first_difference` none, bitwise); the 20 names are the directory's configs | exact | plan Sec. 3.5, amendment 2026-12-26; ties the tool's route to the point to the report's | fast |
| SG8 | Batch and provenance refusals, before the run directory | refused: a dirty run; a run not on origin/main; a missing `end_time`; a member exit code other than 0; a batch whose members are not the committed `batch.toml`'s (another batch's ID) | none | experiments rule; `experiments/common/report_inputs.jl` | fast |
| SG9 | Identity of the 1 s rerun against item 5's runs and kept gains | identical fixture: every row `identical`; item 5's centre purity one ulp off: `differs`, naming `purity`, and the n30 Pu gain rows naming `value_centre`; the report still writes every output | exact | plan amendment 2026-12-26, the reuse argument, point 4 | fast |
| SG10 | Smoke run of `controller_step_report_smoke.toml` on a fixture repository and a separate results root under `mktempdir()` | every output with its header; `inputs.toml` lists every tracked file and every run-directory file read with its SHA-256; nothing written outside the run directory; a second run into the same directory (the same start time) refused | none | experiments rule | fast |

Existing checks that also apply: `test/style.jl`, `test/groups_check.jl`, Aqua and the formatter. The kept item 5 report's tests (CM2), item 5's config tests (IP4) and the controller-model config tests (CM0) pass unchanged; nothing they test is edited.

### Mutation checks
- SG1: scale `first_dt` with `max_dt` (item 5's rule), take h from the second `[excitation]` entry, swap ±, or run P_I without the nominal t_ads; (a) must fail. Write a departure in an algebraically equal but not bitwise-equal form, or take `[css]` from another file; (b) must fail. Drop or repeat a member, or type the concurrency in the tool; (c) must fail. Misspell a key (`first_dt_s`); (d) must fail.
- SG2: write the files unsorted, write the output directory's absolute path in a header, or edit a committed file; the test must fail.
- SG3: remove each check; the growth check replaced by `first_dt ≤ step` alone must fail on phase B's `min_dt` above its `first_dt`.
- SG4: swap plus and minus, take step k's centre from 1 s, use h_P for t_ads, or read the plant triple from the N = 30 batch; the test must fail.
- SG5: count "sign unresolved" as qualifying, pick the finest step, count an M1 failure as evaluated, put E_T or productivity in the rule, drop the consistency note, drop the not-evaluated finer steps, let a "not evaluated" row excuse a step that also has a resolved sign difference, or write `consistent` when no step qualifies; the test must fail.
- SG6: leave the compile time in, use rows 1 to C for the scheduled cycle, take a mean for the median (per run or per step: one run per step is an outlier), read a sibling run's timing, or drop the label; the test must fail.
- SG7: remove the config check, or leave `first_dt` out of the comparison; the test must fail. (b): edit a committed config by one ulp, keep item 5's scaled `first_dt` in `step_model`, or swap ± in the report's P_I departures; the test must fail.
- SG8: remove each check; the test must fail.
- SG9: use `isapprox` for `isequal`, skip the comparison, or refuse a difference instead of flagging it; the test must fail.
- SG10: drop an output, change a header, or read a file without recording it; the test must fail.


## Item 5 (E): one-cycle gains of the plant and the controller model (plan Sec. 3.5, amendment 2026-12-27)

**Scope.** The kept run of the plan's item 5 (E) amendment: from the plant's nominal CSS (the cycle-start state of launch run r1), five plant cycles at d0 and d0 ± h, the controller model's prediction at each level (max_dt 1, ½, ¼ and ⅛ s at N = 30, first_dt 0.05 s) at every common τ with the MPC's boundary at τ + t_solve, the one-cycle gains of Pu, Re and beta in t_ads and P_I, and the GP session's inputs. Test list OG3–OG18 approved by the user on 2026-12-26 with the plan; OG19 (the reading rule's output) and the added assertions of OG5, OG6 and OG12 come from the review of the implementation on 2026-12-27 and were approved by the user the same day; re-checked against the code at d55d5ad on 2026-12-27 (D004's "Evidence" column, `pairs.csv` by `first_machine` and `second_machine`, a field-wise bitwise state comparison, `bd_end` for the P_I lever), with no approved expected value changed.

All OG tests are fast tier, in `test/onecycle_gains.jl` (group `experiments`), with fixtures in `test/onecycle_gains_helpers.jl`. The smoke tests run `experiments/onecycle_gains.jl` with `experiments/configs/onecycle_gains_smoke.toml` on a source made in the test's temporary root: an N = 10 Newton-start run of `experiments/mpc_training.jl` (the TD17 recipe), found through a launcher-schema `batch.toml`, with its provenance rewritten clean and on origin/main; a throwaway repository holds a deviations-style record and nominal-point files, and a fabricated layout report gives C4's bound. The tests also run the five plant cycles themselves from the source's saved state, so states the script does not write can be compared. Nothing reads `results/` or writes into the repository. "Exact" means `===` or byte comparison. The checks inside the kept run (C1 to C6) are listed in the plan, Sec. 4.

| ID | Verifies | Expected value | Tolerance | Source | Tier |
|---|---|---|---|---|---|
| OG3 | `gain_estimates` on closed forms with dyadic values a = 1, b = 1/4, h = 2, u ∈ {−2, 0, 2}: linear x = a + b·u; quadratic with k = 1/8 | linear: c = f = b (backward) = b, resolution 0; quadratic: c = b, resolution = \|k\|·h = 1/4 | exact (dyadic) | algebra of central and one-sided differences | fast |
| OG4 | Common τ set of the kept source from the launch r1 config's timing, recording and bounds and t_ads = nominal ± h_t by the decision-time rule, written in the test; the script's `common_taus` on the timing alone gives the same set | {−20, 0, 20, 30, 31.5, 40, 50} s | exact | interface plan Sec. 2.4 rules 1–3; `next_decision_time` | fast |
| OG5 | C1 on the smoke run: `points.csv`'s common points are the rule's set for every decision; at them the written columns (position, inventory, temperatures, held feed, head ledger) are identical across the five cycles, and so are the states of the test's own cycles; checks.csv's C1 rows pass; the τ admissible in every cycle's own records are the same set; at `ads_end` (t_ads lever) and `bd_end` (P_I lever) the states differ, and the script's comparators `identical_states` and `identical_ledgers` return false there and on a state and a ledger that differ only in the sign of one zero, true on identical ones | `==`; `!=` | bitwise | `predict_cycle` docstring; `run_cycle` segment rule | fast |
| OG6 | C2 on the smoke run: each self-prediction's Pu, Re and beta equal the nominal plant cycle's, which equal the test's own nominal cycle's; each row's `boundaries_s` equals the test's nominal cycle's adsorption segment ends after the point, strictly inside (elapsed, t_ads); the boundaries shifted by one segment change a self-prediction (precondition) | `===` | bitwise | `predict_cycle` docstring; PI30, PI31 | fast |
| OG7 | Head ledger: zero at `cycle_start`; the written head at the last common point combined with the later segments' `segment_ledger`s in order equals `record.ledger` | `===` per field | bitwise (the driver's fold order) | `write_cycle`, `run_segments!` | fast |
| OG8 | Each controller prediction equals `predict_cycle(restrict_state(cm, x), position, head, d, feed; boundaries)` recomputed in the test from the written points, with `boundaries = filter(b -> b < d.t_ads, [τ + t_solve])` for τ ≥ 0 and none at the cycle start (t_solve from the source config), and the written boundary equal to it; leaving the boundary out changes a prediction (precondition) | `===` | bitwise | TD16 (c); `predicted_outcome`, `plan` (`src/plant/controller.jl`) | fast |
| OG9 | Each mapped state has the level's cell count (5 in the smoke run, the `ncells` column of `predictions.csv`), and the C5 values in `checks.csv` equal a recomputation from `restrict_state` and `bed_inventory` | `===` | bitwise | W16; C5; PI28 | fast |
| OG10 | `gains.csv` equals `gain_estimates` of the written outcomes; the plant's rows one per output and lever with no τ; each level's comparison equals `sign_comparison` against the plant; every row `one_cycle` | `===` | bitwise | plan Sec. 2.5 | fast |
| OG11 | `gp_inputs.csv`: N_bed_CO2 = gas[1] + adsorbed[1] of `bed_inventory`; T_mean and T_w_mean from `mean_temperatures`; t_ads_previous, P_I_previous = `nominal_decision(p)`; Pu_previous_newton = `purity` of the source's `css_performance.csv` cycle-0 row, read in the test; Pu_previous_interface = the nominal cycle's Pu; y and v = `nominal_feed(p)`; each decision's Pu, Re and beta | `===` | bitwise | `chosen.toml` inputs; `cycle_outcome`; `MPC_NEWTON_OUTPUTS` | fast |
| OG12 | C4 on fabricated inputs: the report ID is the one distinct `mpc_training_report_*` ID in the Evidence column of D004's row (a decoy in another column and in other rows is ignored); the bound is read from its `pairs.csv`, kind `layout`, `first_machine` = `second_machine` = the configured machine; a difference above it is flagged, not refused | the layout row's `max_abs_diff_Pu` and `max_abs_diff_Re`; "flagged" and "pass"; `ArgumentError` for zero or two cited IDs, for no matching row and for a `pairs.csv` without a column C4 reads (naming it) | exact (dyadic) | plan Sec. 4; re-check item 8 | fast (no simulation) |
| OG13 | Kept config: dt1's numerics equal `[controller.numerics]` of `tools/closed_loop_design_phase_b.toml` and of `tools/closed_loop_design_w21c.toml`; dt2, dt4, dt8 have max_dt ½, ¼, ⅛ s, min_dt 2⁻⁸ s, first_dt 0.05 s and dt1's tolerance and simulator; 30 cells at every level; every level accepted by `controller_numerics`; `departures_from` names `tools/mpc_nominal_point.toml` | equal | exact | user decisions 2 and 3 of 26 Dec; plan open questions 1, 2; harness plan Sec. 3 | fast (no simulation) |
| OG14 | Smoke run: finishes, writes every output, complete (final newline) and finite, with the columns the tests read; `provenance.toml` has `end_time`; only its run directory is in the results root; nothing in the repository or the fixture repository changed | true | exact | smoke conventions (TD16 (d)) | fast |
| OG15 | Reproducibility: the same smoke config in a second results root writes the same `plant_cycles.csv`, `points.csv`, `predictions.csv`, `gains.csv` and `gp_inputs.csv` | identical (timing columns `wall_s`, `compile_s`, `maxrss_bytes` left out) | exact | as TD16 (e) | fast |
| OG16 | Refusals, before a run directory is made, each naming the entry and value: unknown or missing entry; batch failed, member missing, run unfinished, label mismatch, run dirty or not on origin/main; `newton_start_row`: no `css.csv`, two `steady` rows, `frozen` true, `converged` false, no `css_performance.csv`, no or two cycle-0 rows, no `purity` or `recovery` column; no `cycle_start` record; source departures differing from `departures_from` (a departure when `"none"` is named, none when a file is named, an extra departure, a different factor), a departure other than `operating.*`, a column departure; feed kind other than `design`; perturbed decision outside the bounds; a level failing `controller_numerics`; duplicate level labels; level ncells above the plant's; empty common τ set | `ArgumentError`, results root empty | exact | smoke conventions (TD16 (i)) | fast |
| OG17 | Each plant cycle's realised t_ads and P_I equal its labelled decision, d0 ± h, computed in the test from `nominal_decision(p)` and the source's `[excitation]` amplitudes; each prediction row's decision equals that of its label | `===` | bitwise | plan Sec. 2.2 | fast |
| OG19 | Reading rule (plan Sec. 5) in `reading.toml`: the counted τ are the common τ at or after the timing's `start` or at a recording time, the others (cycle start, start of adsorption) apart, both non-empty in the smoke run; per output (Pu, Re) and lever, `plant_resolved` and "no reading" where the plant gain is unresolved; per level its max_dt and the number of "contradiction" comparisons at the counted and at the uncounted τ, recomputed from `predictions.csv` and `plant_cycles.csv` with `gain_estimates` and `sign_comparison`; the coarsest qualifying level and its max_dt, or "none"; the label "coarsest max_dt with no resolved Pu/Re contradiction (reported; January's max_dt already chosen, 1 s)" | `==`, `===` | exact | plan Sec. 5; re-check item 1 | fast |
| OG18 | Policy: every plant cycle's plan statuses are all `none`, one per plan record; its segment ends equal those of `run_cycle(..., PrecommittedPolicy(d), ...)` run in the test from the same state; no segment ends at τ + t_solve of a decision point unless that time is a decision, recording or step-end time (precondition: some τ + t_solve is none of these) | `===`; none | bitwise | `PrecommittedPolicy`; `run_cycle` segment rule, effect times (`effect_time`) | fast |

Existing checks that also apply: `test/style.jl`, `test/groups_check.jl`, Aqua and the formatter. TD16, PI28, PI30 and PI31 pass unchanged; nothing they test is edited.

### Mutation checks
- OG3, OG4: a wrong expected value (one-character change); the test must fail.
- OG5: drop the recording time from the recorded points; OG4 (through `common_taus`) and OG5 must fail.
- OG6: give the self-check the nominal cycle's boundaries shifted by one segment; OG6 must fail.
- OG7: take the head ledger one segment short; OG7 must fail (OG8 recomputes from the written head ledger, so it would not see this).
- OG8: v_feed × (1 + 1e-12) in the prediction, or omit the boundary at τ + t_solve; OG8 must fail (and OG6 for the feed).
- OG9: map with the plant's cell count instead of the controller's; OG9 must fail.
- OG10: swap the forward and backward differences when writing `gains.csv`; OG10 must fail.
- OG11: set Pu_previous from a perturbed cycle; OG11 must fail.
- OG12: read the E_T limit column instead of Pu in C4; OG12 must fail.
- OG13: set dt2's min_dt to 1/64; OG13 must fail.
- OG14: write the run under the repository instead of the results root; OG14 must fail.
- OG15: write a time-dependent value (`time_ns()`) into a compared column of `points.csv`; OG15 must fail.
- OG16: remove the label check; OG16's label-mismatch case must fail.
- OG17: swap the plus and minus decisions at simulation time, or run all five cycles at d0; OG17 must fail.
- OG19: count the start of adsorption (τ = 0) among the counted τ; OG19 must fail.
- OG18: use `SingleDecision` with the perturbed decision returned at the first decision point instead of `PrecommittedPolicy`; OG18 must fail (OG5 would pass: `admit_plan` accepts any plan within the bounds, so all five cycles get the same effect-time boundary).
