# Official retune of the MPC nominal point

Status: approved by the user on 2026-12-15, with questions 1–4 answered as recommended (Sec. 7). Criterion decided the same day: (a). Revised before approval after two reviews (code; claims and rules).

## 1. Purpose

The MPC study's nominal point is the Table 6 row at $`P_L`$ = 0.07 bar with $`t_{ads}`$ shortened from the row's 70.93 s, every other value of the row kept (setup-todo, "Process and nominal point"). The provisional value, 63.2 s, comes from a scratch benchmark at N = 30 (mpc-bench-3), which is not citable. The setup-todo's list of provisional choices names "the official retune (14–16 Dec)" as its official justification. This plan fixes how that retune is done, before any run.

It is not a validation run: the paper prints nothing at this $`t_{ads}`$. It sets where the plant operates.

**Criterion (a), decided 2026-12-15.** $`t_{ads}^{*}`$ is the smallest adsorption time, on a grid of `dt_resolution`, at which the plant's purity at its Newton steady state is at least 90 %, at the design feed, with $`P_I`$ and every other operating value at the Table 6 row. Options put: (a) 90 % in the plant; (a′) a target slightly above 90 %, so that the grid- and step-converged model sits near 90 %; (c) a formal purity error bar from a further time level first. What X1 says about the plant's purity against the converged model at the Table 6 row, which is stated beside the result and not built into the target: the grid part is resolved and shows the plant reading higher on the grid (`refinement.csv` of `x1_report_20261214T133023.344Z_6fd24a0`, sequence TN, column `e_d` at N = 100); the time part is unresolved, because the fine time study is diverging, so there is no combined error (D018; findings F15). No converged purity is therefore claimed.

**Which plant.** The retune solves on Mocca's own step layout through `newton_route`, at the plant's N, `max_dt`, `first_dt` and T*. The MPC plant runs segmented, on the interface's step layout with `min_dt` (D004, D012). The two differ by a time-discretisation difference that the pilot measured, criterion P6, which purity passes (`pairs.csv`, kind `layout`, of `mpc_training_report_20261214T150840.292Z_8adbcaf`). The purity here is that of the Newton steady state on Mocca's layout.

**Role, and relation to the MPC plan.** The MPC plan's decision of 2026-12-14 (`docs/plans/mpc-interface-and-training-data.md`, Sec. 2.14, row "Nominal point") launches the training data at the provisional point and makes the closed loop's nominal point, after the launch, the steady-state optimum: maximum $`Re_\omega`$ subject to $`Pu \ge 0.90`$ at the design feed, over the decisions. The retune here fixes $`t_{ads}`$ alone, with $`P_I`$ at the row. It gives the official justification of the nominal point that the setup-todo lists, the point of the "fixed nominal operation" rung of the ESCAPE ladder, and a reference for the optimiser's point (question 3).

**Tuned and evaluated.** The setup-todo asks that anything tuned on one set of runs be evaluated on another. Purity at $`t_{ads}^{*}`$ is its definition, not an evaluation. Recovery, $`E_T`$ and productivity at the point are reported from the same solve. The point is evaluated independently in the closed-loop runs of the fixed-nominal rung.

## 2. What is fixed

Every entry is written into the retune's own config (the experiments rule: the config path is the script's only argument). A fast test checks the entries against `tools/mpc_training_design.toml`, reading both files, so that the two cannot drift apart (Sec. 5, NR7).

| Item | Value | Source |
|---|---|---|
| Case | `parameter_set = "table6"`, `P_L = 7000.0` Pa | spec Table 6; X1 plan Sec. 2.2 |
| Every operating value except $`t_{ads}`$ | the row's | setup-todo, nominal point |
| $`t_{ads}`$ | per evaluation, the departure `operating.t_ads` = $`t_{ads}`$ over the row's $`t_{ads}`$, applied with `apply_departures`, as the TM runs apply it | `src/haghpanah2013/parameters.jl`; X1 plan question 7 (c) |
| `[numerics]` | `ncells` = 100, `max_dt` = 0.125 s, `first_dt` = 0.00625 s (0.05 `max_dt`), `keep_step_pattern = false`, `nonlinear_tolerance` = 1e-6 | M24; D003; D004; M22; design file (`first_dt_factor` × `max_dt`) |
| `[css]` | `method` "newton", `tol` 1e-9, `handover` 3, `krylov` "auto", `coarse_cells` 40, `max_cycles` 500, `warm_start = false`, `confirm_cycles` 5, `confirm_nonlinear_tolerance` 1e-6, `fallback_max_cycles` 500 | D010; design file `[css]`; X1 levels (`fallback_max_cycles`, question 14 (b), M2) |
| Not used | the design file's `min_dt` and `simulator`: they apply to the segmented interface, not to a Newton solve on Mocca's layout (`cycle_process` takes neither) | `src/haghpanah2013/builders.jl` |
| Purity | `performance.csv` `purity`: Eq. (60), with M3, E3 and E4 as implemented (`src/haghpanah2013/metrics.jl`, `purity`); D007 for the step amounts | spec |

**$`Pu(t)`$ of one evaluation.** The purity of cycle 0 of `performance.csv`, Newton's steady cycle, when the steps were not frozen. When they were, it is the purity of the last fallback cycle, the rule X1 uses (question 14 (b)). An evaluation is accepted only when Mocca's `converged` is true and a fallback, if any, did not end at its cap. Anything else stops the run with an error that names $`t_{ads}`$ in s and the outcome.

## 3. Method

A new experiment, `experiments/nominal_retune.jl`, with one config, `experiments/configs/nominal_retune.toml`, and a smoke config. One run directory, one kept run ID.

1. **Evaluation.** One Newton solve at $`t_{ads} = t`$ through the existing `newton_route` (`experiments/common/newton_route.jl`). Its five outputs go into the same run directory under the prefix `iter<k>_`, through `newton_route`'s `outputs` argument, as `experiments/mpc_training.jl` writes its prefixed Newton files.
2. **Grid.** Candidate times are $`t_{lo} + j \cdot`$ `dt_resolution`, for integer $`j`$, from $`t_{lo}`$ to $`t_{hi}`$. Proposed: $`t_{lo}`$ = 50.00 s, a round value chosen to lie below the target; $`t_{hi}`$ = 70.93 s, the row's own value, whose plant purity is above 90 % (`plant.csv` of the kept X1 report, row (100, ⅛ s), `v7-purity-min-pl0.07bar`); `dt_resolution` = 0.01 s, a round choice. Neither end is taken from the scratch runs.
3. **Bracket.** Both ends are evaluated first. If $`Pu(t_{lo}) \ge 0.90`$ or $`Pu(t_{hi}) < 0.90`$, the run stops with an error naming both times in s and both purities.
4. **Bisection** on the grid. While the bracket spans more than one grid step, evaluate its midpoint (rounded down to the grid), and replace the end on the same side of 0.90. The result is the upper end: the smallest grid point evaluated with $`Pu \ge 0.90`$. Its solve is the nominal point, so no further solve is needed and the stated point is feasible in the plant by construction. Plain bisection needs no published algorithm and no spec. At most $`\lceil \log_2 n \rceil`$ interior solves for $`n`$ grid steps in the bracket, twelve at the proposed values, plus the two ends: up to fourteen solves.
5. **Monotonicity.** Purity is expected to rise with $`t_{ads}`$. The script records every evaluation. If, sorted by $`t_{ads}`$, the evaluated purities are not non-decreasing, the run is flagged (`monotone = false` in `nominal.toml`; the evaluations themselves are in `iterates.csv`), and the flagged result is reported, not adopted.
6. **Reported with the result** (run outputs, not hand values): the purity change between the two final bracket ends, one grid step apart. This is the resolution actually achieved in purity.

## 4. Outputs

In the run directory, besides the provenance and config that every run writes:
- `iterates.csv`: per evaluation, $`k`$, $`t_{ads}`$ (s), the departure factor, purity, recovery, $`E_T`$, productivity, Newton `converged`, `frozen`, the fallback outcome, Newton's iterations, last cycle change, and wall time;
- `nominal.toml`: the interface for later use, with these keys:
  - `t_ads_s`, the grid value, and `t_ads_factor`, the factor applied to the row's $`t_{ads}`$; downstream rebuilds the point from the factor, as `apply_departures` does (the product may differ from the grid value in the last bit);
  - `target_purity` and `dt_resolution_s`;
  - `evaluation`: the $`k`$ of the accepted solve, whose files are `iter<k>_*`;
  - `purity`, `recovery`, `E_T_J_per_kg`, and `productivity_mol_m3_s` with `productivity_basis` = "M5 (a)";
  - `purity_step`: the purity change over the final grid step, and `t_ads_below_s`, the grid point one step below;
  - `monotone` (true or false);
  - a `[[departures]]` table in the form of `departure_tables` (input, spec value 70.93 s, factor).

  The run's provenance holds no departure, since the config has none: the $`t_{ads}`$ departure changes with each evaluation, so it is recorded per evaluation and for the result here.
- every evaluation's full Newton outputs, `iter<k>_performance.csv`, `iter<k>_step_end_profiles.csv`, `iter<k>_css.csv`, `iter<k>_timing.csv` and `iter<k>_bed_end_flows.csv`, as `newton_route` writes them.

Adopting $`t_{ads}^{*}`$ in the MPC design file is not part of this plan. `tools/mpc_training_configs.jl` reads `[case] t_ads` as a number. MPC plan Sec. 2.14 expects it to read the nominal point from the retune's run directory by run ID, which it does not do yet. That change, reading `nominal.toml` by run ID, belongs to the MPC session, and `nominal.toml`'s keys above are its interface. Until then nobody types $`t_{ads}^{*}`$ into a config by hand.

## 5. Tests (fast tier, written first)

Expected values come from closed forms or construction. Everything is written under `mktempdir()`. The bisection takes a function argument, so NR1–NR4 run without Mocca.

| Test | Input | Expected | Source |
|---|---|---|---|
| NR1 | bisection on the grid with $`f(t) = a(t - t_0)`$, $`t_0`$ off the grid; and with $`f(t) = \tanh(b(t - t_0))`$ | the result is the smallest grid point with $`f \ge 0`$, $`\lceil (t_0 - t_{lo})/\Delta \rceil \Delta + t_{lo}`$; it was evaluated; the number of evaluations is at most $`2 + \lceil \log_2 ((t_{hi} - t_{lo})/\Delta) \rceil`$ | closed form |
| NR2 | $`t_0`$ exactly on the grid; $`t_0`$ just above a grid point | the result is $`t_0`$; the next grid point | closed form |
| NR3 | no sign change at the ends (both below, both above); an evaluation reporting `converged = false`, and one with a fallback at its cap | an `ArgumentError` naming the time in s and the outcome; no `nominal.toml` | input checks |
| NR4 | a synthetic $`f`$ with a downward step inside the bracket | `monotone = false` in the result; the evaluated pairs as constructed | construction |
| NR5 | config checks: `dt_resolution` ≤ 0; $`t_{lo} \ge t_{hi}`$; ends off the grid; target outside (0, 1); a missing `[numerics]` or `[css]` entry | refused before a run directory exists, naming the value and its unit | experiments rule |
| NR6 | the script on a small grid (smoke config: table6 row at 0.07 bar, N = 10, `max_dt` = 1 s, `fallback_max_cycles` = 3), labelled a plumbing check | the test first solves the two bracket ends, sets the target to the midpoint of their purities, and writes the smoke config under `mktempdir()`. Then: exit 0; `iterates.csv`, `nominal.toml` and the accepted `iter<k>_*` files with their headers; the reported purity ≥ the target; `nominal.toml`'s `[[departures]]` factor equal to `t_ads_s` over the row's value; nothing written in the repository. *Amended 2026-12-16:* in the validation tier (`test/validation/nominal_retune.jl`), since each evaluation solves to cyclic steady state; the two end purities come from the refused run (a target of 0.999, refused after the two end solves), which replaces the separate end solves | experiments rule; construction |
| NR7 | the retune config and `tools/mpc_training_design.toml` | equal `ncells`, `max_dt`, `nonlinear_tolerance` and every shared `[css]` entry; `first_dt` = `first_dt_factor` × `max_dt` | construction |

Each test is run once against a deliberately wrong version to confirm that it can fail.

## 6. Run, records and timing

- **Run.** From `ccam-batch` at `origin/main` once the code is merged, with `RESULTS_ROOT` naming the main `results/`; one Julia process. Up to fourteen Newton solves at (100, ⅛ s). An evaluation whose steps freeze runs up to `fallback_max_cycles` plain cycles and takes much longer, and a non-converged or capped evaluation stops the run with no `nominal.toml`. The kept TN plant run `css_cycle_20261207T202412.158Z_e63e91d` gives the cost of one such solve in its `timing.csv`. Each solve, with its confirmation cycles, takes minutes, so the run takes on the order of an hour. Asked for before it starts; backed up after.
- **Records.**
  - The run is labelled "not validation", as the TM runs were.
  - The setup-todo's nominal-point line and its provisional-choices entry name the run ID.
  - A findings-log entry gives the result, with X1's statement on purity from Sec. 1.
  - A deviation entry is question 4.
- **Timing.** Code and tests today, 15 Dec, then a PR. The run follows on your go-ahead once it is merged, today or 16 Dec, inside the setup-todo's 14–16 Dec window. The MPC launch does not wait for it (MPC plan Sec. 2.14).

## 7. Open questions

1. **Resolution and bracket.** (a) `dt_resolution` = 0.01 s, $`t_{lo}`$ = 50.00 s, $`t_{hi}`$ = 70.93 s, as Sec. 3 proposes; (b) other values. **Decided 2026-12-15: (a).** *Recommendation:* (a). The grid step only has to be fine against the range over which the closed loop moves $`t_{ads}`$, whose provisional decision bounds are ±20 s about the nominal point (`tools/mpc_training_design.toml`, `t_ads_offset`). The bracket's upper end is the row's own value.
2. **Feasible side.** (a) The smallest grid point with $`Pu \ge 0.90`$, as Sec. 3 does; (b) the grid point nearest to 90 %, which may lie just below. **Decided 2026-12-15: (a).** *Recommendation:* (a). The stated point is then feasible in the plant by construction, at a cost of at most one grid step.
3. **Role.** (a) The retune fixes $`t_{ads}`$ at the row's $`P_I`$, as Sec. 1 describes. That makes it the official nominal point for the fixed-nominal rung, and the reference for the closed-loop optimiser's point, which the MPC plan's decision of 2026-12-14 makes the closed loop's nominal point after the launch. (b) The retune is replaced by that optimiser's point, and this plan is withdrawn. **Decided 2026-12-15: (a).** *Recommendation:* (a). The rung needs a fixed point, and the setup-todo names the retune as the nominal point's official justification.
4. **Deviation entry.** The nominal point is the cited Table 6 row with one printed value changed, and CLAUDE.md lists a changed value among the departures to log. (a) A short entry in the change that adds the run's ID: the Table 6 row at 0.07 bar with $`t_{ads}`$ changed by the retune's factor through `apply_departures`, for the MPC study, not validation; (b) no entry, because the operating point is a design choice of the MPC study, not a departure from a cited method. **Decided 2026-12-15: (a).** *Recommendation:* (a). It costs one row and keeps every departure from a cited value in one place.
