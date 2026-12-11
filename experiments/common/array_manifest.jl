# The manifest of a cluster job array (MPC plan Sec. 2.13, W14), read by
# experiments/array_member.jl, experiments/array_check.jl and
# experiments/cluster/slurm_array.jl. It holds `seed` (recorded by array_check; nothing
# draws from it), a `[job]` table with `memory_bytes` and `walltime_s`, the memory and
# walltime of every array task, and `[[members]]` tables with `script`, `config` and
# `replicates` as the launcher's batch members. Array task k (from 1) runs the k-th member
# of the launcher's `batch_plan` for one phase holding these members, so labels,
# replicates and checks are the launcher's.
#
# Base.include: the tests include the scripts into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "..", "launch.jl"))

const MANIFEST_ENTRIES = ("seed", "job", "members")
const JOB_ENTRIES = ("memory_bytes", "walltime_s")
const MIB_BYTES = 2^20

"""
    job_resources(manifest::AbstractDict) -> NamedTuple{(:memory_bytes, :walltime_s), Tuple{Int, Int}}

The `[job]` table of a parsed `manifest`: `memory_bytes`, the memory of one array task in
bytes, a positive whole number of MiB (Slurm's `M`), and `walltime_s`, its walltime in s.
Both are required, since a job without `--mem` gets the whole node's memory on Myriad
(`DefMemPerNode` UNLIMITED). Throws an `ArgumentError` naming the entry and value for a
missing or invalid entry or an unknown one.
"""
function job_resources(manifest::AbstractDict)
    job = config_table(manifest, "job")
    check_known_entries(job, JOB_ENTRIES; table_name = "job")
    memory_bytes = positive_integer(job, "memory_bytes"; table_name = "job")
    memory_bytes % MIB_BYTES == 0 ||
        throw(ArgumentError("[job] memory_bytes must be a whole number of MiB ($MIB_BYTES bytes), got $memory_bytes bytes"))
    walltime_s = positive_integer(job, "walltime_s"; table_name = "job")
    return (; memory_bytes, walltime_s)
end

"""
    array_manifest(manifest::AbstractDict, repository::AbstractString) -> NamedTuple{(:job, :members)}

Check a parsed `manifest` (see the file header) against `repository` and return its
`job` resources (`job_resources`) and its `members` in array order, as the launcher's
`batch_plan` returns the members of one phase. Throws an `ArgumentError` naming the
offending entry for an unknown entry, an invalid `seed` or `[job]`, or any member the
launcher would refuse.
"""
function array_manifest(manifest::AbstractDict, repository::AbstractString)
    check_known_entries(manifest, MANIFEST_ENTRIES; table_name = "manifest")
    job = job_resources(manifest)
    batch = Dict{String, Any}(
        "seed" => get(manifest, "seed", nothing), "prepare" => false,
        "phases" => [Dict{String, Any}("concurrency" => 1, "members" => get(manifest, "members", nothing))],
    )
    return (; job, members = only(batch_plan(batch, repository)).members)
end

"""
    read_array_manifest(path::AbstractString, repository::AbstractString) -> NamedTuple{(:job, :members)}

`array_manifest` of the manifest file at `path`, which is named in any error. The
manifest must be a git-tracked file inside `repository`, as the launcher requires of a
member's script and config (`relative_file`), so that the recorded commit holds it.
"""
function read_array_manifest(path::AbstractString, repository::AbstractString)
    entry = Dict("manifest" => relpath(abspath(path), repository))
    relative_file(entry, "manifest", repository, "[array]")
    try
        return array_manifest(TOML.parsefile(path), repository)
    catch caught
        caught isa ArgumentError || rethrow()
        throw(ArgumentError("manifest $(repr(path)): $(caught.msg)"))
    end
end

"""
    array_batch_name(path::AbstractString) -> String

The batch name (`CCAM_BATCH`) that every member of the manifest at `path` records:
`array_<manifest file stem>`. `experiments/array_check.jl` finds the members' run
directories by it. The prefix is added to every stem, also one that starts with
`array_`, so that distinct manifest stems always give distinct batch names.
"""
array_batch_name(path::AbstractString) = "array_" * splitext(basename(path))[1]

"""
    array_manifest_text(seed::Integer, job::AbstractDict, members::AbstractVector{<:Tuple}) -> String

A manifest as TOML text with `seed`, the `[job]` table `job` and one `[[members]]` table
per `(script, config, replicates)` of `members`, in order. Nothing is checked here; the
manifest is checked where it is read.
"""
function array_manifest_text(seed::Integer, job::AbstractDict, members::AbstractVector{<:Tuple})
    manifest = Dict{String, Any}(
        "seed" => seed, "job" => Dict{String, Any}(job),
        "members" => [
            Dict{String, Any}("script" => script, "config" => config, "replicates" => replicates)
                for (script, config, replicates) in members
        ],
    )
    return sprint(io -> TOML.print(io, manifest; sorted = true))
end

"""
    write_array_manifest(path::AbstractString, seed::Integer, job::AbstractDict, members::AbstractVector{<:Tuple}) -> String

Write `array_manifest_text(seed, job, members)` to the new file `path`, for a generated
list `members`, and return `path`. Throws if `path` exists.
"""
function write_array_manifest(path::AbstractString, seed::Integer, job::AbstractDict, members::AbstractVector{<:Tuple})
    ispath(path) && throw(ArgumentError("manifest file already exists: $(repr(path))"))
    write(path, array_manifest_text(seed, job, members))
    return path
end
