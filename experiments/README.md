# Experiments

One script per experiment, run with its config as the only argument:

```sh
julia --project experiments/<script>.jl experiments/configs/<config>.toml
```

Each run makes its own directory under the results root (`results/`, or the directory named by `RESULTS_ROOT`) with a copy of the config, the outputs and `provenance.toml` (`src/runs.jl`). The rules are in `.claude/rules/experiments.md`.

| Script | What it runs | Configs |
|---|---|---|
| `breakthrough.jl` | haghpanah2013 breakthrough, in chunks of `chunk_duration` | `breakthrough*.toml` |
| `cycle.jl` | haghpanah2013 four-step cycle, one cycle per call | `cycle*.toml` |
| `profile.jl` | where the time of a cycle and a breakthrough goes (no model result) | `profile*.toml` |
| `css_cost_probe.jl` | cost of Mocca's Newton route to the cyclic steady state (no model result) | `css_cost_probe*.toml` |
| `launch.jl` | a batch of the above, one process per run | `benchmark/batches/*.toml` |
| `throughput_report.jl` | throughput, memory limit and X1 projection from batches in the results root | `throughput_report.toml` |

Every run config has an `[execution]` table: `julia_threads` must equal the Julia thread count of the process (`--threads`), and `blas_threads` sets the BLAS thread count before anything is simulated.

## Batches

`launch.jl` runs a batch config: phases in the listed order, each running its members at most `concurrency` at a time, one Julia process per member, started as

```sh
<julia> --startup-file=no --project=<repository> --threads=<julia_threads> <script> <config>
```

with `OPENBLAS_NUM_THREADS=<blas_threads>`, `GIT_OPTIONAL_LOCKS=0`, `RESULTS_ROOT`, and the run label `CCAM_RUN_LABEL=<config stem>-r<k>` and batch name `CCAM_BATCH`, both recorded in the member's provenance. The batch gets its own run directory, `batch_<config stem>_<stamp>_<commit>/`, with each member's stdout and stderr log, `progress.csv` (one line per member as it exits), on macOS `power.txt` (power, thermal and core state at the start, between phases and at the end; the launcher holds `caffeinate -i` while it runs) and, at the end, `batch.toml`: per member the full command, spawn and exit times, exit code, signal and run directory, and whether the batch `failed`. A batch fails if a member exits with an error or a signal, leaves no run directory, or did not record the batch's commit, a clean tree and an `end_time`; `problems` names each such member.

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

`configs/benchmark/` holds the workloads K1-K6 of the A2b plan (Sec. 5), and `configs/benchmark/batches/` the batches that run them. Every workload has empty `[departures]` and `[execution]` = (1, 1) except the thread-invariance workloads of K6. The K1 matrix is eight batches, one per concurrency level, run in the order of their file names (1, 14, 5, 10, 10, 5, 14, 1). Two batches are not here yet: the sustained K1 batches, written once the K1 matrix has been reported, at its two best concurrency levels; and K2 at the memory-limited concurrency, which `throughput_report.jl` writes into its run directory as `limited_batch.toml`.

`configs/throughput_report.toml` holds the provisional X1 run list of plan A3 and the report settings: the run IDs of the benchmark batches in the results root and `memory_fraction` = 0.75 (A2b plan, Sec. 7, question 7). It is refused where a listed batch has no `batch.toml` in the results root. When the memory batches give no fit (none listed, or fewer than two distinct stored-state counts), `memory.csv` labels the fit "not measured" in `fit_basis` and the report goes on.
