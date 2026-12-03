# Findings: reproducing haghpanah2013

A dated log of what the runs and analyses of `docs/plans/haghpanah2013-reproduction.md` show, and how they are read. It holds interpretations; the data stay in the run directories under `results/` (backed up to OneDrive), and every number is read from those, never copied here by hand.

**Format of an entry.**
- **Claim:** the finding, in words.
- **Evidence:** run IDs, reference entries by id, figure files and the scripts that made them.
- **Caveats:** what the claim depends on and what could overturn it.
- **Status:** provisional, supported, or superseded (with the entry that supersedes it). Entries are never deleted; a later entry supersedes an earlier one.
- **Next:** what would move the status.

Paper values are cited by their reference-entry id in `test/reference/haghpanah2013.toml`; literature values are quoted with their source. Figures named here are in the OneDrive folder `Thesis Data/CO2CaptureAdsorptionModels.jl Backups/figures/<date>-…/` with the script, its inputs and a `manifest.toml` of SHA-256 hashes; the figure scripts are not yet in the repository (see "Open items").

**Identifiers.** Entries use the project's identifiers, prefixed with the document they come from:

| Identifier | Meaning | Document |
|---|---|---|
| spec E1–E5, A1–A4, U1–U11, M1–M6 | errata, ambiguities, unstated and missing items of the paper, with their verified resolutions, e.g. spec E3 (a) | `docs/specs/haghpanah2013.md`, Sec. 12 |
| V1–V11 | validation targets; their values are the entries `v<n>-*` | spec, Sec. 11; `test/reference/haghpanah2013.toml` |
| D001–D009 | departures of this package from the paper's method | `docs/deviations.md` |
| plan H0–H8, X1–X3, X2a–X2f, A1–A6, decision n | hypotheses, experiments and analyses, plan steps, decisions | `docs/plans/haghpanah2013-reproduction.md` |
| A2b W1–W14, K1–K6 | A2b work items and benchmarks | `docs/plans/haghpanah2013-reproduction-a2b-performance.md` |
| X2d B1–B4 | assumptions of the X2d bound | `docs/derivations/haghpanah2013-x2d-productivity-bound.md`, Sec. 4.6 |
| ward2022 U2 | an unstated item of the ward2022 spec | `docs/specs/ward2022.md` |

---

## F1 (2026-12-02). The productivity basis (M5): the bed-volume reading is excluded only conditionally

- **Claim:** under spec E3 (a), the solid-volume reading of the adsorbent volume in Eq. (71) (spec M5) is never excluded by the X2d bound at any of the five Table 6 rows that have a productivity (0.02–0.1 bar; the rows at 0.005 and 0.01 bar have none). The bed-volume reading is excluded only at the two VSA rows (0.02 and 0.03 bar), and only if the bed's minimum temperature over the run stays above that row's break-even temperature and the pressure stays below $`P_H(1+\delta)`$. At 0.03 bar this holds only for the smaller pressure allowances swept: at the largest, the break-even temperature of one rounding corner lies above the feed temperature, so the reading is not excluded there. At the PVSA rows (0.05–0.1 bar) the bound is too loose to exclude it. Under the printed form of E3 (Eq. (64) without the factor $`L/v_0`$), the CO2 per cycle implied by each printed productivity is larger by $`L/v_0`$, which is not 1 s at the Table 6 rows; both readings would then need very cold beds at every row, which supports the spec's resolution E3 (a).
- **Evidence:** run `x2d_productivity_basis_20261202T135641Z_ec1012b` (`summary.toml`: break-even temperatures, one-sided outcomes and the `above_T_feed` flags per row, reading, case, δ and rounding corner); derivation `docs/derivations/haghpanah2013-x2d-productivity-bound.md` (verified 2026-12-02); productivities `v8-productivity` and `v11-productivity-pl*`. Together with ward2022 U2 (Ward and Pini plot Haghpanah's productivities times (1 − ε)), the evidence favours the solid-volume reading.
- **Caveats:** an upper bound can exclude a reading but never confirm one. The result rests on X2d B1–B4 (no net CO2 import at the light end, the CSS criterion read as the project's D001 form, temperature and pressure bounds, and the discrete inflow identity), and is joint with spec E3, plan H1 (the feed amount as stated) and spec E1 with ρ_s. At 0.03 bar the break-even lies close to the feed temperature, and above it at the largest δ swept, so the exclusion there depends on bounding the pressure overshoot.
- **Status:** provisional.
- **Next:** the simulated minimum temperature (and maximum pressure) at the 0.02 and 0.03 bar rows, labelled as model output; plan decision 8 is the user's.

## F2 (2026-12-03). At the stated inputs, this model agrees with Mocca's own setup; other reported implementations meet the same purity gap

- **Claim:** the four-step cycle at the stated inputs gives a CO2 purity well below the paper's and a recovery close to it. This package and Mocca's own setup of the same case agree on both to about the second decimal of a percentage point, although they reach the steady state by different routes (500 plain cycles against Mocca's Newton route); so the difference from the paper does not come from this package's layer over Mocca. The values reported in Mocca's documentation and by Subraveti et al. (2024, 2026) lie within a few tenths of a point of them in purity. The Mocca value is the same plant, not an independent check. The Subraveti et al. runs use their own Python code, but their first author is acknowledged in Mocca's README for help developing Mocca, and the two papers may share code; so other implementations meet the same gap, but how independent they are is uncertain. In recovery, the Subraveti et al. values lie somewhat above this package's and Mocca's, and further from the paper's.
- **Evidence:**
  - this package: run `cycle_20261203T123422.393Z_872a988` (`performance.csv`, cycle 500; CSS error of the last cycle in the same file), base case, `experiments/configs/cycle.toml` at 872a988;
  - Mocca's own setup: `Mocca.read_process("haghpanah_2013_four_stage_vsa")`, `cyclic_steady_state`, `performance`, run for the meeting figures on 2026-12-03 (Mocca 27b7e6d; table `mocca_cycle_performance.csv` in the figure folder `2026-12-04-supervisor-meeting/mocca_tables/`). Not a kept run of this package;
  - paper: `v5-purity`, `v5-recovery`;
  - literature (quoted): Mocca.jl docs, `docs/src/processes.md`:58 (79.5 %, 36.7 %); Subraveti, Karimi, Gazzani, Anantharaman (2024), doi:10.69997/sct.137508 (79.64 %, 37.36 %); Subraveti, Karimi, Gazzani (2026), doi:10.1021/acs.iecr.6c00407 (79.7 %, 37.3 %). Mocca's documentation adds that its purity gap "does not change with the grid, the time step or the heat model"; Mocca's README (27b7e6d) acknowledges Gokul Subraveti for assistance developing the code;
  - figures `3_cycle` and `6_cycle_kpis` (folder `2026-12-04-supervisor-meeting`).
- **Caveats:** provisional grid (N = 30); its numerical error is not yet quantified (X1). Agreement with Mocca verifies this package's layer, not the physics, and leaves the departures this package shares with Mocca (D003, D004, D008, D009 in `docs/deviations.md`) as candidates for part of the gap. The literature values are quoted from their sources and are not items of a verified spec; they are two scalars each, not curves.
- **Status:** provisional.
- **Next:** X1's grid and time-step refinement; whether Subraveti et al. published curves that could be digitised.

## F3 (2026-12-03). The step-end profiles: the gas phase and the temperatures differ from the paper more than the adsorbed amounts do

- **Claim:** at cyclic steady state, the adsorbed CO2 along the column at the end of each step differs from the paper's Figure 8 far less in relative terms than the gas composition does; it is still outside the digitisation tolerance at nearly all V6 points (`v6-b-*`), with a different shape along the column. The paper's gas holds more CO2 at the end of the blowdown along the whole column, and at the end of the evacuation everywhere except near the feed end (`v6-c-evacu-z0.05`, `-z0.10`); its bed is warmer during adsorption and blowdown. This package and Mocca's own setup overlap almost exactly in gas composition and, over the feed half of the column, in adsorbed CO2; in the product half their adsorbed CO2 and temperatures differ slightly, possibly from this package's heat-of-adsorption choice (D002) or gas constant (D005; both `docs/deviations.md`), not yet tested. More CO2 in the gas at the start of the evacuation would raise the purity of the product, which is consistent with F2. Hypothesis, not finding: the difference lies mainly in the energy balance or the flows rather than in the isotherm or the capacity.
- **Evidence:** run `cycle_20261203T123422.393Z_872a988` (`step_end_profiles.csv`, cycle 500); Mocca's library process at steady state (table `step_end_profiles.csv` in `2026-12-04-supervisor-meeting/mocca_tables/`); paper: the V6 entries (`v6-*`); figure `5_profiles_vs_mocca`.
- **Caveats:** the localisation is by relative size; against the V6 tolerances, both the adsorbed amounts and the gas composition differ. The V6 values are digitised; the grid is provisional; the profiles are end-of-step snapshots only.
- **Status:** provisional (the localisation is a hypothesis).
- **Next:** plan X2a's inventory balance (decided 2026-12-03) quantifies the step changes against the flows; plan X3 for which inputs move the gas phase.

## F4 (2026-12-03). The breakthrough: plateaus agree; the fronts and the heat front differ

- **Claim:** at the stated inputs, the exit composition and temperature on the plateau between the two fronts agree with the paper, and the first front arrives on time within the tolerances of its temperature and velocity markers (`v2-tau-T1.100-first`, `v2-tau-v1.060-first`), which are wider than the front broadening; the foot of this package's CO2 front arrives well before the paper's (`v2-tau-y0.020`). The fronts are broader than the paper's, the exit velocity is consistently a little lower on every plateau, and the second (heat) front arrives later and broader. Mocca's own breakthrough example changes little between N = 100 and N = 200, but its large adaptive time steps may dominate its front width there, so this does not show how much the spatial grid contributes to the difference from the paper; X1 will. This package's curve differs from Mocca's example in ways its setup differences (heat of adsorption, gas constant, Mocca's large adaptive time steps, exit face against outlet cell) could each explain.
- **Evidence:** run `breakthrough_20261203T123421.464Z_872a988` (`exit.csv`); paper: the V2 entries (`v2-*`); Mocca's example (tables `mocca_breakthrough_N100.csv`, `mocca_breakthrough_N200.csv` in `2026-12-04-supervisor-meeting/mocca_tables/`); figures `1_breakthrough`, `2_fronts`, `4_breakthrough_vs_mocca`.
- **Caveats:** most failed comparisons against the V2 entries concern front shape; they fail by many times the digitisation tolerance, so they are real differences, not tolerance artefacts. Front broadening may come from time discretisation (D004) as well as the spatial scheme (D003). The exit-velocity offset is plan X2b's subject (plan H3, H1); the heat front relates to the heat of adsorption (D002, plan H4).
- **Status:** provisional.
- **Next:** X2b (exit velocity, in progress); X1 (which differences survive refinement); a controlled comparison with Mocca's example that changes one setup difference at a time, if the heat-front difference matters.

## F5 (2026-12-03). Compute cost: the finer grids are far cheaper than the plan assumed

- **Claim:** the benchmarks at the finer grids (K2–K4) show runs one to two orders of magnitude cheaper than the A2b plan's estimates (A2b K2–K4); the Newton route at N = 30 (A2b K1) cost about what the plan estimated. Compilation is the largest part of each benchmark run and of short runs such as the K1 probes; for full-length X1 runs, simulation time dominates. Peak memory per process was about the same in every benchmark at concurrency 1 (K2–K4, the maxrss in each run's `timing.csv`), which suggests that compilation, rather than stored states, dominates it at these lengths; the memory fit against stored states has not run, and the full-length runs at the finest grid are not measured. Of the concurrency levels tried (1, 5, 10, 14), ten runs in parallel gave the highest throughput (K1 pilot and matrix); in the sustained batches, ten held their rate for over half an hour with no thermal warning recorded, and fourteen were slower.
- **Evidence:** batches `batch_k1_pilot_20261203T134446.112Z_872a988`, `batch_k1_matrix_{1..8}_*`, `batch_k1_sustained_c10_20261203T144347.765Z_872a988`, `batch_k1_sustained_c14_20261203T151650.497Z_872a988`, `batch_k2_single_20261203T163138.003Z_872a988`, `batch_k3_single_20261203T163240.891Z_872a988`, `batch_k4_memory_20261203T163347.691Z_872a988` (each with `batch.toml`, `progress.csv`, `power.txt`, and the members' `cost.csv` (K1) or `timing.csv` (K2–K4)); throughput by concurrency for the K1 pilot and matrix in `throughput_report_20261203T144308.240Z_872a988/throughput_by_concurrency.csv` (a report run that stopped later in its memory fit and has no `end_time`; it started before the sustained batches, whose rates come from their own `progress.csv` and `power.txt`).
- **Caveats:** K1 ran on mains power, but the battery level still fell during the sustained batches (`power.txt`), so the adapter may not have covered the load; K2–K4 ran on battery (power mode automatic). The throughput report has not yet completed on all batches. The Newton route at the finest grid (K3N), profiling (K5) and thread invariance at the largest sizes (K6) are still to run.
- **Status:** provisional.
- **Next:** the report fix and a full report run with `memory_fraction` = 0.75; K2 at the memory-limited concurrency, K3N, K5, K6, recording swap use; then the machine decision in A2b plan Sec. 6, citing the report's run ID. A PrecompileTools workload for the fixture and benchmark models, to cut compilation in short runs, is to be proposed.

---

## Open items

- The meeting figure scripts (`meeting_figures.jl`, `mocca_runs.jl`, `mocca_overlay_figures.jl`) live only in the OneDrive figure folder; moving them into the repository as figure scripts that read `results/` would make F2–F4 reproducible from a commit.
