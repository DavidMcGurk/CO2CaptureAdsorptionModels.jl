# Job-script generator for a Slurm job array on UCL's Myriad (MPC plan Sec. 2.13, W14):
# writes to stdout the job script that runs every member of an array manifest
# (experiments/common/array_manifest.jl) as one array task through
# experiments/array_member.jl, with as many cores as the members' Julia threads. Memory
# and walltime come from the manifest's `[job]` table; the QOS, node type and CPU target
# are Myriad's (MYRIAD below, from the cluster facts of 2026-12-10 in the plan's Sec. 11,
# and the multi-core QOS from sacctmgr of 2027-01-01). Run it in the clone the tasks will use,
# with RESULTS_ROOT set, and submit its output (experiments/cluster/README.md):
#
#     RESULTS_ROOT=<results root> julia --project experiments/cluster/slurm_array.jl <manifest.toml> > job.sh
#     sbatch job.sh
Base.include(@__MODULE__, joinpath(@__DIR__, "..", "common", "array_manifest.jl"))

# Myriad (Slurm half, myriad-ng), 2026-12-10: the association's account; the QOS for
# one-core jobs, at most 3 days, as there is no default QOS; node type D, Xeon Gold 6240
# (B nodes have the same CPU, T nodes are AMD in the same partition); the LLVM name of
# that CPU, the single target the depot is built for, so that every task runs the same
# machine code.
# Myriad, sacctmgr of 2027-01-01: the one QOS of account allusers for a job of several
# cores on partition myriad, with MinTRES cpu=2, MaxTRES node=1 and MaxWall 2 days.
const MYRIAD = (;
    account = "allusers", qos = "1cpu72h", constraint = "D", max_walltime_s = 3 * 24 * 3600, cpu_target = "cascadelake",
    multicore_qos = "highcpu48h", multicore_max_walltime_s = 2 * 24 * 3600,
)

"""
    slurm_time(walltime_s::Integer) -> String

A walltime in s as Slurm's `D-HH:MM:SS`.
"""
function slurm_time(walltime_s::Integer)
    minutes, seconds = divrem(walltime_s, 60)
    hours, minutes = divrem(minutes, 60)
    days, hours = divrem(hours, 24)
    return "$days-$(lpad(hours, 2, '0')):$(lpad(minutes, 2, '0')):$(lpad(seconds, 2, '0'))"
end

"""
    job_script(manifest_path::AbstractString; repository::AbstractString = package_root(), root::AbstractString = results_root(), julia::AbstractString = joinpath(Sys.BINDIR, Base.julia_exename())) -> String

The Slurm job script for the manifest at `manifest_path`: one array task per member
(`--array=1-N`), each on n cores of one node of type `MYRIAD.constraint`, where n is the
members' `[execution] julia_threads` (the member runs with `--threads=n`,
experiments/launch.jl), under QOS `MYRIAD.qos` for n = 1 and `MYRIAD.multicore_qos` for
n ≥ 2, with the manifest's memory (`--mem`, in MiB) and walltime (`--time`); it
sets `JULIA_CPU_TARGET`, `GIT_OPTIONAL_LOCKS = 0` and `RESULTS_ROOT = root` and unsets
`LD_LIBRARY_PATH` (UCL's modules put their own copies of Julia's bundled libraries on it),
then runs `experiments/array_member.jl` of `repository` with the Julia executable `julia`
and `-C MYRIAD.cpu_target`, which the member's child inherits (`JULIA_CPU_TARGET` sets
only the package images' target; the code compiled at run time follows `-C`). The task
logs go to `<job name>_<array job ID>_<index>.out` in the submission directory.

Throws an `ArgumentError`, naming the entry, for a manifest the members would refuse
(`read_array_manifest`), members that ask for different numbers of Julia threads, a member
that asks for more than one BLAS thread, or a walltime above the limit of the QOS for n.
"""
function job_script(
        manifest_path::AbstractString;
        repository::AbstractString = package_root(), root::AbstractString = results_root(),
        julia::AbstractString = joinpath(Sys.BINDIR, Base.julia_exename()),
    )
    repository, root, manifest_path = abspath(repository), abspath(root), abspath(manifest_path)
    (; job, members) = read_array_manifest(manifest_path, repository)
    for member in members
        member.blas_threads == 1 || throw(
            ArgumentError(
                "manifest $(repr(manifest_path)): member $(member.label) asks for blas_threads = " *
                    "$(member.blas_threads); an array task runs one BLAS thread",
            ),
        )
    end
    threads = unique(member.julia_threads for member in members)
    length(threads) == 1 || throw(
        ArgumentError(
            "manifest $(repr(manifest_path)): the members ask for different julia_threads (" *
                join(("$(member.label): $(member.julia_threads)" for member in members), ", ") *
                "); every task of one array job has the same number of cores",
        ),
    )
    cpus = only(threads)
    (qos, max_walltime_s) = cpus == 1 ? (MYRIAD.qos, MYRIAD.max_walltime_s) : (MYRIAD.multicore_qos, MYRIAD.multicore_max_walltime_s)
    job.walltime_s <= max_walltime_s || throw(
        ArgumentError(
            "manifest $(repr(manifest_path)): [job] walltime_s = $(job.walltime_s) s exceeds the " *
                "$max_walltime_s s of QOS $qos, the QOS of a task of $cpus core(s)",
        ),
    )
    member_script = joinpath(repository, "experiments", "array_member.jl")
    member_line = Base.shell_escape(julia, "-C", MYRIAD.cpu_target, "--startup-file=no", "--project=$repository", member_script, manifest_path)
    return """
    #!/bin/bash
    # Generated by experiments/cluster/slurm_array.jl from $manifest_path.
    #SBATCH --job-name=$(array_batch_name(manifest_path))
    #SBATCH --account=$(MYRIAD.account)
    #SBATCH --qos=$qos
    #SBATCH --constraint=$(MYRIAD.constraint)
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=$cpus
    #SBATCH --mem=$(div(job.memory_bytes, MIB_BYTES))M
    #SBATCH --time=$(slurm_time(job.walltime_s))
    #SBATCH --array=1-$(length(members))
    #SBATCH --output=%x_%A_%a.out
    set -euo pipefail
    export JULIA_CPU_TARGET=$(MYRIAD.cpu_target)
    export GIT_OPTIONAL_LOCKS=0
    export RESULTS_ROOT=$(Base.shell_escape(root))
    unset LD_LIBRARY_PATH
    exec $member_line "\$SLURM_ARRAY_TASK_ID"
    """
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/cluster/slurm_array.jl <manifest.toml> > job.sh")
    haskey(ENV, "RESULTS_ROOT") || error("set RESULTS_ROOT to the results root on the cluster's scratch")
    print(job_script(only(ARGS)))
end
