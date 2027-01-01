# Job arrays on UCL's Myriad (W14)

A batch on the cluster is an array manifest (`experiments/common/array_manifest.jl`): `seed`, a `[job]` table with the memory (`memory_bytes`, a whole number of MiB) and walltime (`walltime_s`) of each task, and `[[members]]` tables with `script`, `config` and `replicates`, as in a launcher batch. Task k runs the k-th member, with the command and environment the launcher would give it (`experiments/array_member.jl`), from the clone's commit. Every member records the batch name `array_<manifest stem>`, its label, `SLURM_ARRAY_JOB_ID`, `SLURM_ARRAY_TASK_ID`, `JULIA_CPU_TARGET` and the run-time target `julia_jit_cpu_target` in its provenance. The design is in `docs/plans/mpc-interface-and-training-data.md`, Sec. 2.13; the cluster facts are in its Sec. 11 (2026-12-10).

The job script is generated from the manifest by `slurm_array.jl` with these settings, which are Myriad's and fixed in the script:

| Setting | Value | Why |
|---|---|---|
| `--qos` | `1cpu72h` for one core, `highcpu48h` for n ≥ 2 | no default QOS; `1cpu72h` is the QOS for one-core jobs, at most 3 days; `highcpu48h` the account's only QOS for several cores on one node, at least 2 cores, at most 2 days (sacctmgr, 2027-01-01); a longer walltime is refused by the generator |
| `--constraint` | `D` | Xeon Gold 6240 nodes; the default partition also holds AMD (T) nodes |
| `--account` | `allusers` | the association's account |
| `--ntasks`, `--cpus-per-task` | 1, n | n is the members' `julia_threads`, which every member of the manifest must share, and the member runs with `--threads=n`; every member must have `blas_threads = 1` |
| `--mem`, `--time` | from `[job]` | `DefMemPerNode` is UNLIMITED, so memory is always given |
| `JULIA_CPU_TARGET` | `cascadelake` | the Gold 6240's single target for the package images |
| `julia -C` | `cascadelake` | the target of the code compiled at run time, which `JULIA_CPU_TARGET` does not set; the member's child inherits it, so every task runs one machine code (recorded as `julia_jit_cpu_target`) |
| `LD_LIBRARY_PATH` | unset | UCL's modules put their own builds of libraries Julia bundles (libcurl, zstd, OpenSSL, zlib) on it, and Julia then fails to load |

Nothing here is submitted by Claude.

## One-time setup (on `myriad-ng.rc.ucl.ac.uk`)

1. **Julia 1.13.4** (the version in `Manifest.toml`; Myriad has no module for it), in home:
   ```sh
   mkdir -p ~/opt && cd ~/opt
   curl -fLO https://julialang-s3.julialang.net/bin/linux/x64/1.13/julia-1.13.4-linux-x86_64.tar.gz
   sha256sum julia-1.13.4-linux-x86_64.tar.gz   # compare with the checksum on julialang.org/downloads
   tar xzf julia-1.13.4-linux-x86_64.tar.gz
   ```
2. **Environment**, the same for the login shell and every job. `julia` on the path is a wrapper in `~/opt/bin` that unsets `LD_LIBRARY_PATH` (see the table) before it starts Julia; the job script calls Julia's own executable and unsets the variable itself. Create the wrapper once, then add the two `export` lines to `~/.bashrc`:
   ```sh
   mkdir -p ~/opt/bin
   printf '%s\n' '#!/bin/bash' 'unset LD_LIBRARY_PATH' 'exec "$HOME/opt/julia-1.13.4/bin/julia" "$@"' > ~/opt/bin/julia
   chmod +x ~/opt/bin/julia
   ```
   ```sh
   export PATH="$HOME/opt/bin:$PATH"
   export JULIA_CPU_TARGET=cascadelake
   ```
   The depot is the default `~/.julia` (do not set `JULIA_DEPOT_PATH`). Home is the scratch: 1 TB, not backed up, so nothing that cannot be rebuilt or copied back lives only there. Package images built under another `JULIA_CPU_TARGET` do not load under this one, so every Julia process on Myriad uses this value.
3. **Clone** at a clean commit on `origin/main`, and make the results root and a folder for job scripts and logs:
   ```sh
   git clone https://github.com/DavidMcGurk/CO2CaptureAdsorptionModels.jl.git ~/ccam
   mkdir -p ~/ccam-results ~/ccam-jobs
   ```
4. **Instantiate and precompile** as a one-core job on a D node (login nodes are for work under 15 minutes):
   ```sh
   cd ~/ccam-jobs
   sbatch --account=allusers --qos=1cpu72h --constraint=D --ntasks=1 --cpus-per-task=1 --mem=8G --time=2:00:00 \
       --job-name=ccam_precompile --output=%x_%j.out \
       --wrap='cd ~/ccam && julia --project -e "using Pkg; Pkg.instantiate(; workspace=true); Pkg.precompile(; workspace=true)"'
   ```
   Afterwards `git -C ~/ccam status --porcelain` must print nothing and `Manifest.toml` must be unchanged. Repeat this step whenever the clone moves to a commit with another `Manifest.toml`.

### More than one commit at once: one clone per commit

`~/ccam` is the MPC training clone, moved only by the session that runs the training arrays. A batch that must run from another commit while tasks of `~/ccam` are pending or running gets its own clone, `~/ccam-<short sha>`, at a clean commit on `origin/main` (agreed between the sessions on 2026-12-16, `docs/plans/mpc-official-runs.md` Sec. 9):

```sh
git clone https://github.com/DavidMcGurk/CO2CaptureAdsorptionModels.jl.git ~/ccam-<short sha>
git -C ~/ccam-<short sha> checkout --detach <commit on origin/main>
```

- Each clone is instantiated and precompiled by its own one-core job, as in step 4 with `~/ccam-<short sha>` in place of `~/ccam` and `--job-name=ccam_precompile_<short sha>`, and the same checks afterwards.
- All clones share the default depot `~/.julia`. A precompile job therefore never runs while tasks of another clone are starting (pending, or in their first minutes): wait until `squeue --me` shows none starting.
- Each clone move or precompile is its own yes or no to the user.
- In the commands below, `~/ccam` stands for the clone of the batch's commit. `slurm_array.jl` runs the tasks from the clone named by `--project`, and the manifest must lie inside that clone; so `--project=$HOME/ccam-<short sha>` and the manifest path `~/ccam-<short sha>/experiments/configs/cluster/<manifest>.toml` must name the same clone. Use the same results root, `~/ccam-results`, for every clone.
- A clone is removed (`rm -rf ~/ccam-<short sha>`, after the user's yes) once its batches are checked and copied back and none of its tasks is pending.

### Sized manifests

A manifest whose `[job]` is sized by a report (for example `launch_manifest.toml` in the run directory of `experiments/mpc_training_report.jl`) is not submitted from the run directory: each task refuses a manifest git does not track. It is copied unchanged into `experiments/configs/cluster/<set stem>_sized.toml`, its SHA-256 is checked against the report's file, and it is committed and merged with a PR that names the report's run ID, before it is submitted (`docs/plans/mpc-interface-and-training-data.md`, Sec. 2.13):

```sh
cp <main checkout>/results/<report run>/launch_manifest.toml experiments/configs/cluster/<set stem>_sized.toml
shasum -a 256 <main checkout>/results/<report run>/launch_manifest.toml experiments/configs/cluster/<set stem>_sized.toml
```

The two hashes must be equal. A manifest written by a config tool with its own sizing (for example the arrays of `docs/plans/mpc-official-runs.md`) is committed with its configs and needs no copy.

## Submitting a batch

The manifest and every member script and config must be committed; the clone must be at that commit and clean (each task refuses a dirty tree, as the launcher does). Do not edit, test or build in `~/ccam` while tasks run.

```sh
git -C ~/ccam fetch && git -C ~/ccam checkout --detach <commit on origin/main>
mkdir -p ~/ccam-jobs/<batch> && cd ~/ccam-jobs/<batch>
RESULTS_ROOT=~/ccam-results julia --project=$HOME/ccam ~/ccam/experiments/cluster/slurm_array.jl \
    ~/ccam/experiments/configs/cluster/<manifest>.toml > job.sh
sbatch job.sh
squeue --me
sacct -j <array job ID> --format=JobID,State,ExitCode,Elapsed,MaxRSS
```

Task logs go to `<job name>_<array job ID>_<index>.out` in the submission folder. The dry run uses `experiments/configs/cluster/smoke.toml` (two smoke runs).

## Checking a batch

When every task has ended:

```sh
cd ~/ccam && RESULTS_ROOT=~/ccam-results julia --project experiments/array_check.jl experiments/configs/cluster/<manifest>.toml
```

It writes `array_check_<manifest stem>_<stamp>_<commit>/` to the results root, with `batch.toml` (per member: run directory, commit, clean tree, `on_origin_main`, `end_time`; `failed` and `problems` as the launcher's batch check defines them, on the run directories at the check's own commit) and `resubmit.txt`, the array indices of the members with a problem. It exits with code 1 if the batch failed. Exit codes and memory are not in it; `sacct` has them.

Run the check at the commit the tasks ran (the clone's HEAD). It counts only the run directories whose provenance records that commit: a directory of the same batch at another commit, such as an abandoned earlier attempt's, is listed in `batch.toml` as `other_commit_directories` and is not a problem, and a member with no directory at that commit is a problem that names the commit. Here it differs from the launcher's batch check, which runs one batch from one commit and counts every directory of its batch.

A task that `squeue` shows as `PENDING` with reason `launch_failed_requeued_held` never started and wrote nothing (`sacct` shows `Restarts=1` and no node). It is not a failure for the retry manifest: release it with `scontrol release <job>_<task>` after the user's yes, and run `array_check.jl` once it has finished.

### Resubmitting failed members

If any member has a problem, the check's run directory also holds a retry manifest, `<stem>_retry<n>.toml` (named in `batch.toml` as `retry_manifest`): the same `seed` and `[job]`, and exactly the members to resubmit, in order, so that its array index k runs the k-th of them. `n` is one more than the largest retry number already beside the manifest; a retry of a retry continues the sequence (`<stem>_retry2`, not `<stem>_retry1_retry1`). Its own stem gives it its own batch name, so a retried member never becomes a second run directory of the original batch. Replicate numbers restart from 1 in the retry's batch. Do not resubmit the original manifest with `--array=…`.

On the Mac (or wherever commits are made), then on Myriad:

```sh
# Mac: copy the retry manifest beside the original, commit, merge to origin/main
scp <UCL user>@myriad-ng.rc.ucl.ac.uk:ccam-results/<check directory>/<stem>_retry<n>.toml experiments/configs/cluster/
git add experiments/configs/cluster/<stem>_retry<n>.toml && git commit -m "Retry manifest for <stem>"
# Myriad: move the clone to that commit, generate and submit as for any batch
git -C ~/ccam fetch && git -C ~/ccam checkout --detach <commit on origin/main>
mkdir -p ~/ccam-jobs/<stem>_retry<n> && cd ~/ccam-jobs/<stem>_retry<n>
RESULTS_ROOT=~/ccam-results julia --project=$HOME/ccam ~/ccam/experiments/cluster/slurm_array.jl \
    ~/ccam/experiments/configs/cluster/<stem>_retry<n>.toml > job.sh
sbatch job.sh
```

Check the retry with `array_check.jl` on the retry manifest, in the clone at the retry's commit. The original batch's check stays as it was; the members' results are the complete ones of the original batch together with those of its retries.

## Copying back

From the Mac, with a copy that only adds (no file in `results/` is overwritten or deleted). Without a user, `myriad-ng.rc.ucl.ac.uk` is sent the Mac's username, which Myriad refuses: name the UCL user, as here and in the retry `scp` above, or use an ssh alias with `User` set. Off campus the direct route times out, so the alias also needs `ProxyJump ssh-gateway.ucl.ac.uk`.

```sh
rsync -a --ignore-existing <UCL user>@myriad-ng.rc.ucl.ac.uk:ccam-results/ <main checkout>/results/
launchctl kickstart -k gui/$(id -u)/local.ccam.results-backup
tail ~/Library/Logs/ccam-results-backup.log
```
