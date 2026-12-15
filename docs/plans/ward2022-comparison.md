# Comparison with Ward and Pini's implementation (ward2022 V1)

Status: approved 2026-12-15, options (a) and (a) below. Raised by an audit of the repository, which asked whether this package's results agree with other implementations of [haghpanah2013].

## 1. Purpose

[ward2022] ran their own model at the five Table 6 rows of [haghpanah2013] (their Table S1) and plotted productivity and $`E_T`$ beside Haghpanah et al.'s (SI Figure S1; spec Sec. 11, V1 and V2; values in `test/reference/ward2022.toml`). That is a verified, digitised set of values from an independent implementation, which this package has not been compared with. The comparison says how closely this package agrees with another group's model of the same case. It is not validation: neither bar is the paper's own result at a stated grid, and Ward and Pini's model departs from [haghpanah2013] in ways their paper only partly states.

## 2. What is compared

- **Productivity**, mol m⁻³ s⁻¹, on the bed volume $`\pi r_{in}^2 L`$: ward2022 Sec. 10.1 (Eq. 9, SI Eq. 39), which is [haghpanah2013] M5 (a) as this package implements it (`productivity_mol_m3_s`). Against the blue bars (Ward and Pini's model) and the orange bars (Haghpanah et al. as Ward and Pini plot them, U2).
- **$`E_T`$**, J kg⁻¹, against the orange bars only. **Decision (a), 2026-12-15:** the blue $`E_T`$ uses Ward and Pini's pressure-dependent vacuum-pump efficiency (their Eq. 11), which is outside the verified spec and this package, so it is not compared. Option (b), extending the spec to Eq. 11 and adding that efficiency as a second energy output, was not chosen.
- At each row, the model at its Newton steady state (decision 2 of the reproduction plan), read at the cycle X1 reads (`load_run` of `experiments/x1_report.jl`: the steady cycle, or a converged fallback's last cycle; runs whose fallback reached its cap or that did not converge are refused).
- The 0.1 bar row uses $`t_{evac}`$ = 128.45 s, ward2022 E1.

## 3. Runs

Each row has the N sequence N = 50, 100, 200, 400 at `max_dt` = ⅛ s on the Newton route, at T*: set TR at 0.02 and 0.1 bar (run 2026-12-09), set TN at 0.07 bar (run 2026-12-07/08), and **a new set TW at 0.03 and 0.05 bar** (`tools/x1_levels.toml`; configs `experiments/configs/x1/x1_tw_*`; batch `experiments/configs/x1_tw/batch.toml`, one run at a time as TR's batch). **Decision (a), 2026-12-15:** the full four-level sequence at the two new rows, so that every row has its own grid error. Option (b), N = 400 only with the grid error borrowed from the other rows, was not chosen. The time error is measured only at the 0.07 bar row (X1, sets TT and TTF) and is not part of this comparison.

## 4. Method and outputs

`experiments/ward2022_comparison.jl`, config `experiments/configs/ward2022_comparison.toml` (written once the TW runs exist) and smoke config `experiments/configs/ward2022_comparison_smoke.toml`.
- Grid error: `classify_sequence` (celik2008 Eqs. (3)–(7); eca2019 Eq. (4)) on each row's productivity over h = L/N, with the solver noise floor and formal order read from a kept X1 report: the solver row of set `FP_newton_table6` for `v11-productivity-pl0.07bar` in its `noise_floor.csv`, and its `[refinement] formal_order` and `flag_factor`. That floor is the 0.07 bar row's own and borrowed at the other rows, as X1 borrows it for TR: deviation D022, with D016's flag written per row. The floor's run must be at the rows' nonlinear tolerance.
- `comparison.csv`, per row: the finest run and its productivity; the class, orders, limit and `e_d` at the finest level; the floor, its run, whether it is borrowed and, where it is, D016's flag; per bar, the value and atol, the difference and relative difference, and whether |difference| ≤ atol + rtol |bar| + |e_d| (empty without `e_d`); $`E_T`$ against the orange bar; a note that this is a comparison between implementations.
- `levels.csv`: every run's N, h, cycle read, productivity and $`E_T`$.

## 5. Tests (fast tier, `test/haghpanah2013/ward2022_comparison.jl`)

| Test | Input | Expected | Source |
|---|---|---|---|
| WC1 | synthetic Newton runs: at 0.07 bar productivity exactly first order in h, the finest run read at a converged fallback's cycle and the floor measured there; at 0.1 bar an oscillating sequence; at 0.02 bar differences within ten floors | `levels.csv` and `comparison.csv` equal the closed forms: the limit and `e_d` of the linear sequence, bar values and atol read from the reference file, differences and verdicts; no limit or verdict for the oscillating row; the floor own at 0.07 bar and borrowed elsewhere, and the 0.02 bar row flagged | closed form; reference file |
| WC2 | a run at another P_L, not converged, at the fallback cap, at another step or tolerance, with departures, unfinished, missing; runs out of order or fewer than three; a label without entries, a repeated label, a P_L that is not the label's; a noise row absent or repeated, or measured at another nonlinear tolerance; an unknown entry | refused, naming the run or entry; no run directory written | experiments rule |
| WC3 | the committed smoke config on synthetic runs in a temporary root | exit, outputs with their headers, provenance with commit, Manifest hash, seed and times; nothing written in the repository | experiments rule |

Each was run against a deliberately wrong version: the verdict without `e_d`, the cycle read, the departures check, the flag's factor and the tolerance check were each caught. The verdict's `rtol` term cannot be: every ward2022 entry has `rtol` = 0.

## 6. Order of work

1. This PR: script, smoke config, tests, set TW and its configs and batch.
2. After it merges: the TW batch from `ccam-batch` at the merge commit (asked first; about 1.5 h on the Mac, as TR's).
3. A PR with `experiments/configs/ward2022_comparison.toml` naming the runs of TR, TN and TW and the kept X1 report; after it merges, the comparison as a kept run, and a findings entry citing it.
