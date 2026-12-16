# Mocca reference run

Status: approved 2026-12-16. Raised by an audit of the repository: findings F2–F4 and F20 compare this package with Mocca's own setup, using tables made on 2026-12-03 by a script kept only on OneDrive (`Thesis Data/CO2CaptureAdsorptionModels.jl Backups/figures/2026-12-04-supervisor-meeting/`, `mocca_runs.jl`), so those comparisons were not reproducible from a commit.

## 1. Purpose

Rerun Mocca's own Haghpanah setup as an ordinary experiment, `experiments/mocca_reference.jl`, so that the findings read a kept run: config path as the only argument, a write-once run directory with provenance, a smoke config tested in the fast tier. A comparison between implementations, not validation.

The meeting figures drawn from these tables and from this package's runs were reviewed on 2026-12-16 and are not moved into the repository: nothing reads them, and the findings rest on the run data, not on the figures. Figures for the thesis will be designed for it. Literature values of other implementations (Subraveti et al. 2024, 2026) wait for their specs, verified separately.

## 2. What runs

Settings in `experiments/configs/mocca_reference.toml`:
- the breakthrough of Mocca 27b7e6d `examples/breakthrough.jl` (adiabatic bed, one adsorption step of 5000 s at 1 m/s, feed 15 % CO2 at 298.15 K and 1 bar, steps chosen by the example's timestep selector) on N = 200, the example's grid, and N = 100, the grid of this package's kept breakthrough run;
- the library process `haghpanah_2013_four_stage_vsa` taken to cyclic steady state by `cyclic_steady_state` with Mocca's defaults (docs/src/vsa_cycle.md).

Outputs, all SI: `breakthrough_N<n>.csv` (time, y_CO2 and T of the outlet cell), `cycle_performance.csv` (purity, recovery, converged, cycles), `step_end_profiles.csv` (the bed of the state nearest the end of each of the four stages of the steady cycle: Z at cell centres, y_CO2, T, q_CO2). The column length, velocity and feed temperature are config entries, so that anything made dimensionless from these tables uses the run's own values.

A trial from the branch took about 1.5 min. Its breakthroughs were byte-identical to the OneDrive tables, and its step-end profiles, purity and recovery equal to round-off.

## 3. Tests (fast tier, `test/haghpanah2013/mocca_reference.jl`)

| Test | Expected | Source |
|---|---|---|
| MR1 | the state nearest each stage end: cumulative times [1, 2, 3.5, 5] s and ends [2, 5] s give [2, 4]; the earlier of two equally near | the OneDrive script's rule, kept |
| MR2 | the committed smoke config read as written; an unknown or missing entry, repeated grids, an incomplete composition, an unknown CSS method or a missing process refused, naming it | experiments rule |
| MR3 | the smoke config (N = 10 for 10 s; one Anderson cycle) in a temporary root: the three tables with their headers, 4 × 30 profile rows at Z = (i − ½)/30 in stage order, provenance; nothing written in the repository | Mocca 27b7e6d |

PF17 checks both committed configs with the script's own settings. The step-end selection was run against an off-by-one version: MR1 caught it; MR3 alone does not, since its checks do not depend on which state is taken.

## 4. After the merge

1. The kept run from `ccam-batch` at the merge commit, `RESULTS_ROOT` the main results folder; checked against the OneDrive tables; backup.
2. A findings PR: F2–F4 and F20 read the kept run instead of the OneDrive tables; the mentions of the OneDrive figures in F2–F4 and F6 removed; the open item closed.
