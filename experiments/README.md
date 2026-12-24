# Experiments

One script per experiment, run with its config as the only argument:

```sh
julia --project experiments/<script>.jl experiments/configs/<config>.toml
```

Each run makes its own directory under the results root (`results/`, or the directory named by `RESULTS_ROOT`) with a copy of the config, the outputs and `provenance.toml` (`src/runs.jl`). The rules are in `.claude/rules/experiments.md`.

| Script | What it runs | Configs |
|---|---|---|
| `breakthrough.jl` | haghpanah2013 breakthrough, in chunks of `chunk_duration` | `breakthrough*.toml` |
| `cycle.jl` | haghpanah2013 four-step cycle, one cycle per call; `css.csv` holds each cycle's `Mocca.cycle_change` and the D001 CSS cycle so far (X1 W3); step-end profiles every `profile_every` cycles, of the last cycle and of the D001 cycle (M3) | `cycle*.toml` |
| `profile.jl` | where the time of a cycle and a breakthrough goes (no model result) | `profile*.toml` |
| `css_cost_probe.jl` | cost of Mocca's Newton route to the cyclic steady state (no model result) | `css_cost_probe*.toml` |
| `css_cycle.jl` | haghpanah2013 cycle to its cyclic steady state by Mocca's Newton route, with confirmation cycles on Newton's and on the scheduled steps (X1, D010) | `css_cycle*.toml` |
| `mpc_training.jl` | MPC training data (MPC plan Sec. 2.11, W11): cycles of the plant interface under a feed trajectory, a mismatch (`[departures]`) and decisions pre-drawn by the excitation policy, from the Newton steady state (`newton_route`, shared with `css_cycle.jl` in `common/newton_route.jl`) or the initial bed, with flagged warm-up cycles; `cycles.csv`, `points.csv`, raw state files `states_<k>.bin` with `states_index.csv`, `feed.csv`, `measurements.csv`, `decisions.csv`, `mismatch.toml` | `mpc_training*.toml` |
| `mpc_training_report.jl` | MPC pilot report (MPC plan Sec. 2.12, W15): per run completeness, cost, start-up and Newton time, memory against the job, bytes per cycle, balance and mole-fraction checks; layout, hold-interval, restart and Mac-against-cluster pairs against the plant rule; coverage and autocorrelation; projections; criteria P1-P11; the launch batch config and array manifest at the concurrency, timeout, memory and walltime of Sec. 2.13 (no model result) | `mpc_training_report*.toml` |
| `closed_loop.jl` | Closed-loop run (closed-loop plan Sec. 2.4, W27): one plant, feed, mismatch, rung (`nominal`, `replanning`, `single`) and estimator (`no_correction` or `full_state`, the latter mapping the plant state to the controller grid by W16); the plant's tables as `mpc_training.jl` reads them, plus `[estimator]`, `[rung]` and `[controller]` (with `numerics`, `css`, `search`); the controller's start from its own Newton steady state (`controller_css*.csv`, `controller_start.bin`); `cycles.csv`, `decisions.csv`, `candidates.csv`, `estimates.csv` (inventories, bed and wall energy of estimate and plant, and the P_c gap, NaN under `no_correction`), `decision_timing.csv`, `timing.csv`, plant states `states_<k>.bin` with `states_index.csv`, `mismatch.toml` | `closed_loop*.toml` |
| `closed_loop_report.jl` | Closed-loop pilot report (closed-loop plan Sec. 5, W29): per run completeness, memory against the array task's request, cost per cycle, balance, causality; criteria CP1-CP9 (`criteria.csv`) with CP1 from a `sacct` export, the array check and the backup log, CP4 on the `[determinism]` pair, CP7 (`cp7.csv`) on the `[machines]` pair, CP8 per run (`cp8.csv`, `delta_band.csv`), CP9 over the `[sizing]` runs (`cp9.csv`); warm-up cycles excluded; absent inputs "not evaluated" (no model result) | `closed_loop_report*.toml` |
| `controller_model_report.jl` | Item 5 (A)-(C) of the official runs (official-runs plan Sec. 3.5, amendment 2026-12-19): the controller model (N = 30) against the plant at the MPC nominal point, from batch IDs and member labels; differences at each controller step beside the plant's bar, question 4 (b)'s bias against `tools/iso_purity_inputs.toml` [bias], the constraint location t_ads* (outcome (ii), question 23 (b)), the gains of Pu, Re, E_T and productivity with rule (i) on Pu, the plant's diagnostic pair (no model result). inputs.toml records the SHA-256 of every tracked input and every run-directory file read. An optional `[inputs] results_root` reads the runs from another root than the output root (the smoke test's use; the kept config omits it) and is recorded in inputs.toml | `controller_model_report*.toml` |
| `map_interpolation_report.jl` | The interpolation check of the item 7a map (official-runs plan Sec. 3.7; kept run approved by the user, 2026-12-23): from a batch ID and member labels, the N = 30 Newton steady state of each point of `tools/map_interpolation_configs.jl` (css_cycle configs at the decision `map_lookup` gives at every node, grid-edge midpoint and cell centre for t2, and along the M3 pairs for both targets) against the purity target, with counts and ranges by target, kind and P_I level step. A diagnostic with no criterion; reads finished runs whose config.toml is the tracked config | `map_interpolation_report*.toml`; points in `map_interpolation/` |
| `omega_report.jl` | Item 6 report, the derivation of ω (official-runs plan Sec. 3.6; `docs/derivations/omega.md` Sec. 17, Option A): reads the omega_pulse runs of arrays C1 and C2b through their array checks (`[inputs] c1`, `c2b`; optional `results_root` to read from another results root); per case w_K = W_h(K), the truncation measure τ_c, the slow-mode check, usability on the measured gap g_c with B_ΔN as a check, C2 at K, the OD-15 report; per node ω_n, u_ω,n, t_n and u_n'; rule 6b with the margin of (OD-45), check 6c (OD-46), C3 and C4; writes `omega.toml` in the format of plan Sec. 10, where `u_n` and `rule_6b.median_u_n` carry the primed quantities of Sec. 17 (to be agreed with the MPC session) and `form = "none"` if no node has an admitted case, and `inputs.toml` with the SHA-256 of every file read (no model result); with the optional `[inputs] c2b_d` (the array check of C2b_d) also the Option D analysis of Sec. 17.4 in `option_d_*.csv` (Sec. 17.3 at the C2b runs' K on D's first cycles with the floors over those cycles, ω_n^D against C1's and C2b's ω_n per node, Δ_c^D against τ_c per case, D's own C4, OA9 and admission; no criterion), which leaves `omega.toml` and the other tables unchanged | `omega_report*.toml` |
| `launch.jl` | a batch of the above, one process per run | `benchmark/batches/*.toml` |
| `mocca_reference.jl` | Mocca's own Haghpanah breakthrough example (per grid) and library four-step process to cyclic steady state, as Mocca publishes them, for the comparisons with Mocca's setup in the findings (F2-F4, F20); outlet-cell breakthroughs, steady purity and recovery, step-end profiles, all SI (a comparison between implementations; nothing of this package's model) | `mocca_reference*.toml` |
| `cluster/slurm_array.jl`, `array_member.jl`, `array_check.jl` | the same as a Slurm job array on Myriad: job script, one array task, end-of-batch check (`cluster/README.md`) | `cluster/*.toml` |
| `throughput_report.jl` | throughput, memory limit and X1 projection from batches in the results root, and one X1 batch config per set (M4) | `throughput_report.toml` |
| `x1_report.jl` | raw X1 report over finished runs in the results root: observables (with the local slope at point entries, and the H7 front widths), per-sequence refinement (including the CTF fine-time sequences), combined errors for the configured `[[combined]]` pairs, which share the grid study's finest point; where a pair names a fine time set (`time_fine`, D018), the time limit and order come from it and the time error at each step is measured, Pe/(2N) and Pe_h/(2N) at the `[peclet]` state, steps, cuts, D001 offsets, Newton against plain, noise floor, each FP tolerance against the tightest (question 5 (c)), plant check (X1 W8a); and `gap.csv`, the gap to the Table 6 rows at 0.02 and 0.07 bar with F18's band and Ward and Pini's values beside each row (item 1, `[[gap]]`) | `x1_report*.toml` |

Every run config has an `[execution]` table: `julia_threads` must equal the Julia thread count of the process (`--threads`), and `blas_threads` sets the BLAS thread count before anything is simulated.

## Batches

`launch.jl` runs a batch config: phases in the listed order, each running its members at most `concurrency` at a time, one Julia process per member, started as

```sh
<julia> --startup-file=no --project=<repository> --threads=<julia_threads> <script> <config>
```

with `OPENBLAS_NUM_THREADS=<blas_threads>`, `GIT_OPTIONAL_LOCKS=0`, `RESULTS_ROOT`, and the run label `CCAM_RUN_LABEL=<config stem>-r<k>` and batch name `CCAM_BATCH`, both recorded in the member's provenance. The batch gets its own run directory, `batch_<config stem>_<stamp>_<commit>/`, with each member's stdout and stderr log, `progress.csv` (one line per member as it exits), on macOS `power.txt` (power, thermal and core state at the start, between phases and at the end; the launcher holds `caffeinate -i` while it runs) and, at the end, `batch.toml`: per member the full command, spawn and exit times, exit code, signal and run directory, and whether the batch `failed`. An optional top-level `member_timeout` (s) stops any member still running after that long: SIGTERM, then SIGKILL 10 s later if it still runs; its record has `timed_out = true` and `timeout_s` (MPC plan W13). A batch fails if a member timed out, exits with an error or a signal, leaves no run directory, or did not record the batch's commit, a clean tree and an `end_time`; `problems` names each such member.

The launcher refuses a repository with uncommitted changes or untracked files before it starts anything. With `prepare = true` it first runs `Pkg.instantiate` and `Pkg.precompile` (both with `workspace = true`) in the repository, records their time and log, and checks that the tree is still clean and `Manifest.toml` unchanged.

### Running a batch from a separate worktree

Runs that count (benchmarks, X1, X3) are made from a separate git worktree at a clean commit on `origin/main`, so that editing the main checkout during a batch cannot mix commits, and every run directory goes to the main `results/`:

```sh
# In the main checkout
git fetch origin
git worktree add --detach ../ccam-batch origin/main

# In the worktree: install and precompile what its Manifest.toml names, then launch
# with RESULTS_ROOT naming the main checkout's results/
cd ../ccam-batch
julia --project -e 'using Pkg; Pkg.instantiate(; workspace=true); Pkg.precompile(; workspace=true)'
RESULTS_ROOT=<main checkout>/results \
    julia --project experiments/launch.jl experiments/configs/benchmark/batches/<batch>.toml

# Afterwards, from the main checkout
git worktree remove ../ccam-batch
```

- Without `RESULTS_ROOT`, the launcher refuses to start from a linked worktree, since its runs would go to the worktree's ignored `results/` and `git worktree remove` would delete them. It logs the results root it uses before the first phase.
- Member scripts and configs must be files tracked by git inside the worktree; a path with `..` out of it, or a file under an ignored directory such as `results/`, is refused, because the batch's commit would not hold it.
- Do not edit, build docs or run tests in the worktree while a batch runs: a new file there makes the tree dirty, and each member records the tree as it finds it.
- Check `on_origin_main = true` in the batch's `provenance.toml`. A batch from a branch commit is exploratory and is not cited, since branch commits may be rewritten.
- The worktree shares the depot (`~/.julia`) with the main checkout. The launcher loads the package, and with it Mocca, as it starts, before the batch directory exists and before `prepare` runs: in a fresh worktree that load precompiles the package, and no record holds that time; if the worktree's `Manifest.toml` names a version that is not yet in the depot, the load fails before `prepare` can install it. Hence the `Pkg.instantiate` and `Pkg.precompile` step above. `prepare = true` then runs both again inside the batch (little is left to do), records their time and log in `batch.toml`, counted in no run, and checks that the tree is still clean and `Manifest.toml` unchanged.
- On the Mac: mains power, Low Power Mode off, the machine otherwise idle (A2b plan, Sec. 5).

## Benchmark configs

`configs/benchmark/` holds the workloads K1-K6 of the A2b plan (Sec. 5) and the K7 probes of the X1 plan (question 15 (a): plain cycles at N = 50 and 400, the Newton route at the Table 6 row at 0.07 bar at N = 400, and an N = 800 breakthrough chunk, all at `max_dt` = 1/8 s with `first_dt` = 0.05 × `max_dt`; and, by M5, the thread-invariance check of K6 at N = 400: the N = 400 cycle probe at one cycle at (`julia_threads`, `blas_threads`) = (1, 1), (4, 1) and (1, 10), whose outputs the throughput report compares by SHA-256), and `configs/benchmark/batches/` the batches that run them; `k7_probes.toml` runs all seven K7 configs. Every workload has empty `[departures]` and `[execution]` = (1, 1) except the thread-invariance workloads of K6 and K7. The K1 matrix is eight batches, one per concurrency level, run in the order of their file names (1, 14, 5, 10, 10, 5, 14, 1). Two batches are not here yet: the sustained K1 batches, written once the K1 matrix has been reported, at its two best concurrency levels; and K2 at the memory-limited concurrency, which `throughput_report.jl` writes into its run directory as `limited_batch.toml`.

`configs/throughput_report.toml` holds the report settings and names the X1 run list, `configs/x1/run_list/x1_runs.toml`, which `tools/x1_configs.jl` generates from `tools/x1_levels.toml` with every distinct run of every X1 set, its case, level, tolerances and `confirm_cycles` (X1 plan W9). Each run is scheduled from its own case; a Newton-route run counts its two sets of confirmation cycles, not the question 14 (b) fallback cycles; a cost outside the measured grids is the least-squares line a + bN over at least two measured grids (M8), not measured where that line falls with N or is not positive at the run's N (M17), and a cost not measured at a run's `max_dt` is scaled from the nearest measured `max_dt` by the number of report steps (question 15 (b)), both labelled "scaled". The report writes the X1 batch configs (M4): one per set, `x1_<set>.toml` in its run directory, with the set's own runs whose configs are committed, at the smaller of the memory-limited concurrency of the cycle and breakthrough runs and the concurrency of highest median completions per hour in the report's own `throughput_by_concurrency.csv` (M18, M20: for each workload measured at two or more concurrencies, its concurrency of highest median completions per hour (the smaller on a tie), and the smallest of those over the workloads; no batch if either is not measured), and the Newton-route runs that do not fit at it, or have no measured memory need, in a concurrency-1 phase after them; `x1_batches.csv` says what each set got. An X1 batch is launched from the repository root with the path of its file in the report's run directory, so its concurrency is never copied by hand and the report's run ID traces it. The settings are the run IDs of the benchmark batches in the results root and `memory_fraction` = 0.75 (A2b plan, Sec. 7, question 7). It is refused where a listed batch has no `batch.toml` in the results root. When the memory batches give no fit (none listed, or fewer than two distinct stored-state counts), `memory.csv` labels the fit "not measured" in `fit_basis` and the report goes on.

## X1 configs

`configs/x1/` and the run list `configs/x1/run_list/x1_runs.toml` are generated by `tools/x1_configs.jl` from the level file `tools/x1_levels.toml` (X1 plan, W1; question 9) and are not edited by hand: test EB22 (`test/x1_configs.jl`) checks them byte for byte against a regeneration. To change a level, edit the level file, remove `configs/x1/` and regenerate:

```sh
julia --project tools/x1_configs.jl tools/x1_levels.toml experiments/configs/x1
```

A run that needs an entry the level file leaves empty (`""`, not decided yet) is not written, and the run list gives no `script` and `config` for it; no entry is empty since T* was set to 1e-6 (X1 plan, decision M22), so every run is written. A run listed by several sets is written once, under the stem of the first set that lists it, and run by that set's batch: the five FP runs at T* are also members of the sets that share their level. The generator writes no batch config: `throughput_report.jl` writes them (M4).

`configs/mpc_training/<set>/` (the run configs of `mpc_training.jl`, `run_list.toml`, the launcher batch `batch/mpc_training_<set>.toml` and the array manifest `cluster/mpc_training_<set>.toml`) is generated by `tools/mpc_training_configs.jl` from the design file `tools/mpc_training_design.toml` (MPC plan W12) and is not edited by hand: test TD1 (`test/mpc_training_configs.jl`) checks it byte for byte. Each run's seed is the first of its documented candidate seeds whose feed trajectory its class range accepts, the rejections counted in the run list; the mismatch factors are drawn from the design seed. Values marked PROVISIONAL in the design file are placeholders for question 20 and are listed in every config's header. To change the design, edit the design file, remove `configs/mpc_training/<set>/` and regenerate:

```
julia --project tools/mpc_training_configs.jl tools/mpc_training_design.toml experiments/configs/mpc_training/pilot
```

`configs/x1_report.toml` names the X1 runs by run ID (their directory names in the results root), coarse to fine per sequence, with the fixed-N runs of set CV, the corners, Newton-plain pairs, FP tolerance sets and plant runs of the X1 plan (Sec. 2.3-2.7, question 11). Its lists are filled as the batches finish; an empty list or `""` is a placeholder and is skipped. The FP tolerance sets hold the runs at 1e-6 and 1e-8, compared against 1e-8 (decision M22), and FP's runs at T* stand as the finest levels of the sequences, the corner and the Newton-plain pair that share their level. The observable map `tools/x1_observables.toml` says which reference entry is read from which output, and which front widths (H7) are read beside them; the reference file is only read.
