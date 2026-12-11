# One task of a cluster job array (MPC plan Sec. 2.13, W14): runs member `index` of an
# array manifest (experiments/common/array_manifest.jl) as the launcher would run it,
# with the command and environment of the launcher's own `member_command`, and exits with
# the member's exit code. The job script of experiments/cluster/slurm_array.jl calls it
# once per array task:
#
#     julia --project experiments/array_member.jl <manifest.toml> $SLURM_ARRAY_TASK_ID
#
# The member's stdout and stderr go to the task's Slurm log; its run directory, in
# RESULTS_ROOT, records the batch name `array_<manifest stem>` and its label, by which
# experiments/array_check.jl finds it.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "array_manifest.jl"))

"""
    array_task(manifest_path::AbstractString, index::Integer; repository::AbstractString = package_root(), root::AbstractString = results_root()) -> NamedTuple{(:member, :command)}

Member `index` (from 1) of the manifest at `manifest_path` and the command that runs it,
`member_command(member, repository, root, array_batch_name(manifest_path))` of the
launcher. Throws an `ArgumentError`, before anything runs, for an index outside 1 to the
number of members, naming it; for a `repository` with uncommitted changes or untracked
files, naming it, as the launcher does; and for a `root` inside a linked worktree when
`RESULTS_ROOT` is not set (`check_results_root`).
"""
function array_task(
        manifest_path::AbstractString, index::Integer;
        repository::AbstractString = package_root(), root::AbstractString = results_root(),
    )
    repository, root = abspath(repository), abspath(root)
    (; members) = read_array_manifest(manifest_path, repository)
    1 <= index <= length(members) || throw(
        ArgumentError("array index $index is outside 1 to $(length(members)), the members of $(repr(manifest_path))"),
    )
    git_dirty(repository) && throw(
        ArgumentError(
            "the repository $(repr(repository)) has uncommitted changes or untracked files; " *
                "a batch runs only from a clean tree (A2b W9), so array index $index was not started",
        ),
    )
    check_results_root(root, repository)
    member = members[index]
    return (; member, command = member_command(member, repository, root, array_batch_name(manifest_path)))
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: julia --project experiments/array_member.jl <manifest.toml> <array index>")
    index = tryparse(Int, ARGS[2])
    index === nothing && error("the array index must be an integer, got $(repr(ARGS[2]))")
    (; member, command) = array_task(ARGS[1], index)
    @info "Array index $index runs member $(member.label) with results root $(results_root())" command
    process = Base.run(ignorestatus(command))
    process.termsignal == 0 || exit(128 + process.termsignal)
    exit(process.exitcode)
end
