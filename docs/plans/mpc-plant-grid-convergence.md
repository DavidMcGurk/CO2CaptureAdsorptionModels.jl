# Official grid and step convergence of the plant at the nominal point

Status: approved by the user on 2026-12-15, with questions 1 and 2 answered as recommended (Sec. 8).

## 1. Purpose

The plant is frozen at N = 100, `max_dt` = ⅛ s, T* = 1e-6, on the Newton route (X1 plan M24; D003, D004; tag `plant-freeze-2026-12-11`). M24 and D003 leave the choice provisional "until … the official plant grid-convergence run on the frozen model". X1 measured the plant's numerical error at the Table 6 row at 0.07 bar, with $`t_{ads}`$ = 70.93 s. It did not measure it at the MPC nominal point, which has a shorter $`t_{ads}`$ (`docs/plans/mpc-nominal-retune.md`; the TM pair is only two runs, with no error estimate). The setup-todo plans this run for 14–16 Dec.

This run measures, at the retuned nominal point, the plant's discretisation error in purity, recovery, $`E_T`$ and productivity: the grid error at N = 100 and the step error at ⅛ s, with the X1 methods. It does not re-choose the plant. The plant stays frozen, and the numbers become its stated error bar at its operating point. The plant choice becomes final under X1 question 11 (b) once the MPC study sets the chance-constraint margin (M24), and this run's bar is what that check compares against.

## 2. The point and the settings

- **Point.** The nominal point of the kept retune run: the Table 6 row at 0.07 bar with the departure `operating.t_ads` = its factor. The factor is read from that run's `nominal.toml` (`t_ads_factor`) by the config generator, named by run ID in the generator's input, so that no number is typed by hand.
- **Fixed in every run.** `first_dt` = 0.05 `max_dt`, `keep_step_pattern = false`, `nonlinear_tolerance` = T* = 1e-6, and the `[css]` of the retune and X1 Newton runs (`tol` 1e-9, 5 confirmation cycles at T*, `fallback_max_cycles` 500; D010).
- **Route.** Newton only. The MPC plant reaches its steady state on that route, and the plain route at the 0.07 bar row agrees with it well within atol/3 (findings F10).

## 3. Runs

| Set | Levels | Fixed | Runs | Purpose |
|---|---|---|---|---|
| NG | N ∈ {50, 100, 200, 400} | `max_dt` ⅛ s | 4 | grid error at N = 100 (the shared point is (400, ⅛ s)) |
| NT | `max_dt` ∈ {⅟₁₆, ⅟₃₂} s | N = 400 | 2 | step error at ⅛ s, from the fine triple with (400, ⅛ s), as D018 does for the Table 6 row |
| NT64 (question 1) | `max_dt` = ⅟₆₄ s | N = 400 | 1 | a fourth step level, so that purity's time order can be tested: at the Table 6 row its fine triple was diverging (D018, F15) |

That is 6 runs, or 7 with NT64. The retune's own accepted solve is at (100, ⅛ s) and has no `[[newton_plain]]` structure of its own. It is used as a check against NG's (100, ⅛ s) run, which should give the same purity to round-off, and is not a member of the sequences.

**Cost.** The X1 runs at N = 400 and ⅟₁₆, ⅟₃₂ s at the 0.07 bar row (`css_cycle_20261211T190536.131Z_5a6b325`, `css_cycle_20261211T190536.168Z_5a6b325`) give the cost of the finest levels in their `timing.csv`. A ⅟₆₄ s run takes about twice as long as the ⅟₃₂ s one. On the Mac with the launcher, three at a time: NG and NT in an afternoon, and NT64 overnight. The cluster is not needed for 14–16 Dec, and the MPC launch's own machine use is agreed with the MPC session before the batch.

## 4. Analysis

The X1 report script (`experiments/x1_report.jl`) with a new config, `experiments/configs/plant_convergence_report.toml`. It holds sequences NG (`ncells`) and NT (`max_dt`, with `time_fine` per D018), one `[[combined]]` entry at the nominal point, and the FP Newton tolerance set for the solver floor (borrowed, as D016). The report already refines runs that share a point with departures (`point_label`, `+departures`; a sequence must share script and point). The observable map's rows for the 0.07 bar row (v7-purity-min, v7-recovery-min, v7-energy and v11-productivity at pl0.07bar) are read at this point under the `+departures` label, as for the TM runs. The report writes the same tables as X1: `refinement.csv`, `targets.csv` (the bar at every pair, `within_atol_over_3` against the V7 atols as decision 1's interim rule (c)), `corners.csv` and `plant.csv` (`[plant]` at (100, ⅛ s)).

If the report refuses this configuration, for example because `[plant]` or `[[combined]]` need a point without departures, the smallest change that lifts it is made in the same PR, with a test, and stated. No new error method is introduced: everything is celik2008 and eca2019 as verified, with D013–D019.

## 5. Decision criteria, written before the runs

- **Reported for each of purity, recovery, $`E_T`$ and productivity:** at (100, ⅛ s), $`e_{space}`$, $`e_{time}`$, $`e_d`$ and the bar, with the class of each sequence. Where the fine study is not resolved there is no combined error, and the raw values are reported (D018 F2).
- **The plant stays frozen whatever the result.** What the result changes:
  - D003 and D004 cite this report for the plant's error at its operating point;
  - M24 gets a line;
  - the setup-todo's plant line names the bar;
  - a findings entry.
- **Flag to the user, with no automatic action:** if the bar of purity or recovery at (100, ⅛ s) exceeds the V7 atol itself (not atol/3). That would mean the plant's error at its operating point is larger than the rounding of the paper's printed bounds, and the MPC chance-constraint margin of question 11 (b) would have to cover it.
- **Purity's time order.** If NT gives a diverging or oscillatory fine triple for purity, as at the Table 6 row, and NT64 has run, purity is classified on the four step levels (⅛, ⅟₁₆, ⅟₃₂, ⅟₆₄ s) by the same rules. If it is still unresolved, it is reported as unresolved with raw values, and no bar is claimed.

## 6. Code and tests

- **`tools/plant_convergence_configs.jl`:** writes the NG, NT and NT64 configs into `experiments/configs/plant_convergence/`, plus their batch config. It reads `t_ads_factor` from `results/<retune run>/nominal.toml`, named in its input file, and the frozen settings from the retune config. These are tested files, generated, never edited by hand.
- **`experiments/configs/plant_convergence_report.toml`:** the report config, written after the batch: its run IDs are entered from the batch's `batch.toml` by run label, as `experiments/configs/x1_report.toml` records for X1 (amended 2026-12-15: `tools/x1_configs.jl` writes no report config, so there is no tool to reuse).
- **Tests (fast tier, written first):**

| Test | Input | Expected | Source |
|---|---|---|---|
| PG1 | the tool on a temporary retune run directory with a known `nominal.toml` | configs whose `[departures] operating.t_ads` equals that factor, and whose numerics and `[css]` equal the retune config's except N and `max_dt`; the level set as Sec. 3 | construction |
| PG2 | the tool run twice into empty directories | byte-identical output; the committed configs equal a fresh generation | EB22 precedent |
| PG3 | a `nominal.toml` without `t_ads_factor`, or with `monotone = false` | refused, naming the file and the key | input checks |
| PG4 | `x1_report.jl` on synthetic runs with a common departure, one N and one step sequence, and `time_fine` | the combined error at the shared point equals the closed form, as EB24 and EB38 do for points without departures | eca2019 Eqs. (4), (10); D018 |

## 7. Order and timing

1. After this plan is approved: the tool, configs and tests, then a PR, on 15–16 Dec.
2. After merge, and after the retune's kept run: generate the configs from the retune's run ID, commit them, merge, then run NG and NT from `ccam-batch` on 16 Dec, with NT64 overnight if question 1 is (a).
3. The report, the D003/D004 lines, M24 and the findings entry follow on 17 Dec.

The plan of the remaining official runs, due Wed 16 evening, is written in parallel.

## 8. Open questions

1. **A fourth step level (NT64, ⅟₆₄ s at N = 400).** (a) Run it, so that purity's step error can be classified on four levels. (b) Leave it out, and report purity's step error as unresolved if NT's triple is. **Decided 2026-12-15: (a).** *Recommendation:* (a). At the Table 6 row, purity's fine triple was diverging, so without a fourth level the plant's purity bar would likely stay unresolved at the operating point that matters most for the MPC constraint. It costs one overnight run.
2. **The flag threshold.** (a) Flag when a bar exceeds the V7 atol, as Sec. 5 says. (b) Flag at atol/3, decision 1's rule, which recovery already fails at the Table 6 row. **Decided 2026-12-15: (a).** *Recommendation:* (a). Rule (c) at atol/3 is already known to fail on recovery (M24 reread), so flagging at it adds nothing new. The atol itself marks where the plant's error would exceed the rounding of the paper's printed bound.
