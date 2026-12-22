# End-of-batch check of a cluster job array (MPC plan Sec. 2.13, W14), in place of the
# launcher's, since array tasks have no launcher around them. For an array manifest
# (experiments/common/array_manifest.jl) and a results root it finds each member's run
# directory by the batch name `array_<manifest stem>`, its label and the check's own commit
# (HEAD of the clone; a directory of the same batch at another commit, such as an earlier
# attempt's, is listed but not counted), checks it with the launcher's own functions and
# writes a run directory
# `array_check_<manifest stem>_<stamp>_<commit>/` with `batch.toml`, `resubmit.txt` and,
# if a member needs resubmitting, a retry manifest `<stem>_retry<n>.toml` of exactly those
# members, to be copied beside the manifest, committed and submitted as its own array:
#
#     RESULTS_ROOT=<results root> julia --project experiments/array_check.jl <manifest.toml>
#
# Run it in the clone the tasks used: the commit it records is the batch's commit, as the
# launcher's batch run directory records it. The command line exits with code 1 if the
# batch failed. Smoke manifest: experiments/configs/cluster/smoke.toml.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "array_manifest.jl"))

const RESUBMIT_RECORD = "resubmit.txt"
const RETRY_SUFFIX = r"_retry[0-9]+$"
const MEMBER_PROVENANCE = ("commit", "dirty", "on_origin_main", "end_time")

"""
    retry_members(members::AbstractVector{<:NamedTuple}, repository::AbstractString) -> Vector{Tuple{String, String, Int}}

The `[[members]]` of a retry manifest whose array index k runs the k-th of `members`
(members of a manifest, in array order): one `(script, config, replicates)` per run of
consecutive members with the same script and config, paths relative to `repository`.
Replicate numbers, and so labels, restart from 1 in the retry's own batch.
"""
function retry_members(members::AbstractVector{<:NamedTuple}, repository::AbstractString)
    retry = Tuple{String, String, Int}[]
    for member in members
        script, config = relpath(member.script, repository), relpath(member.config, repository)
        if !isempty(retry) && retry[end][1:2] == (script, config)
            retry[end] = (script, config, retry[end][3] + 1)
        else
            push!(retry, (script, config, 1))
        end
    end
    return retry
end

"""
    retry_file_name(manifest_path::AbstractString) -> String

`<stem>_retry<n>.toml` for the manifest at `manifest_path`, with `<stem>` its file stem
without a trailing `_retry<m>` (a retry of a retry continues the sequence) and `n` one
more than the largest `n` of such files in the manifest's directory, or 1.
"""
function retry_file_name(manifest_path::AbstractString)
    stem = replace(splitext(basename(manifest_path))[1], RETRY_SUFFIX => "")
    taken = Int[]
    for name in readdir(dirname(abspath(manifest_path)))
        (startswith(name, stem * "_retry") && endswith(name, ".toml")) || continue
        number = chop(name; head = length(stem * "_retry"), tail = length(".toml"))
        all(isdigit, number) && !isempty(number) && push!(taken, parse(Int, number))
    end
    return "$(stem)_retry$(maximum(taken; init = 0) + 1).toml"
end

"""
    commit_directories(directories::AbstractDict, commit::AbstractString) -> Tuple{Dict{String, Vector{String}}, Vector{String}}

`directories` (run directories by label, as `member_run_directories` returns them) split
by the `commit` their provenance records: those at `commit`, by label, and the others,
sorted.
"""
function commit_directories(directories::AbstractDict, commit::AbstractString)
    at_commit = Dict{String, Vector{String}}()
    others = String[]
    for (label, found) in directories
        for directory in found
            if get(TOML.parsefile(joinpath(directory, "provenance.toml")), "commit", nothing) == commit
                push!(get!(at_commit, label, String[]), directory)
            else
                push!(others, directory)
            end
        end
    end
    return at_commit, sort!(others)
end

"""
    check_array(manifest_path::AbstractString; repository::AbstractString = package_root(), root::AbstractString = results_root()) -> String

Check the members of the manifest at `manifest_path` (`read_array_manifest`) against the
run directories in `root` and return the check's run directory, made in `root` with
`start_run` (the manifest is its config). Each member's run directory is found as the
launcher finds it (`member_run_directories`, `member_directory!`), among the run
directories whose provenance records the check's own commit, the HEAD of `repository`
(`commit_directories`); the others are listed, not counted, so that an earlier attempt of
the same batch at another commit is no problem, and a member without a directory at that
commit is a problem naming the commit. The launcher's batch check, which runs one batch
from one commit, counts every directory. The records are checked with the launcher's
`batch_problems` against the same commit; exit codes are not known here (Slurm's
accounting has them).

`batch.toml` holds `commit`, `batch`, `failed`, `problems` (the directory problems in
member order, then those of `batch_problems`, as the launcher orders them),
`other_commit_directories` (the batch's run directories at another commit, sorted), `resubmit`
(the array indices of the members with a problem) and one `[[members]]` table per member
with its `index`, `label`, `script`, `config`, `replicate`, its `run_directory` if it has
exactly one, and the `commit`, `dirty`, `on_origin_main` and `end_time` that its
provenance records. `resubmit.txt` holds the indices as `sbatch --array` takes them
(`2,5`), or an empty line.

If any member is to be resubmitted, the run directory also holds the retry manifest
named by `retry_file_name`, with the manifest's `seed` and `[job]` table and the members
of `retry_members` for the members to resubmit, so that its array index k runs the k-th
of them; `batch.toml` names it as `retry_manifest`. Its stem gives it a batch name of its
own, so a retried member is never a second run directory of the original batch.
"""
function check_array(
        manifest_path::AbstractString;
        repository::AbstractString = package_root(), root::AbstractString = results_root(),
    )
    repository, root = abspath(repository), abspath(root)
    (; members) = read_array_manifest(manifest_path, repository)
    batch = array_batch_name(manifest_path)
    run = start_run("array_check_" * splitext(basename(manifest_path))[1], manifest_path; root, repository)
    commit = TOML.parsefile(joinpath(run.directory, "provenance.toml"))["commit"]

    directories, other_commit = commit_directories(member_run_directories(root, batch), commit)
    problems = String[]
    records = Dict{String, Any}()
    tables = Dict{String, Any}[]
    resubmit = Int[]
    for (index, member) in enumerate(members)
        table = Dict{String, Any}(
            "index" => index, "label" => member.label, "script" => relpath(member.script, repository),
            "config" => relpath(member.config, repository), "replicate" => member.replicate,
        )
        provenance, found = member_directory!(table, directories; commit)
        append!(problems, found)
        if provenance !== nothing
            records[member.label] = provenance
            for key in MEMBER_PROVENANCE
                haskey(provenance, key) && (table[key] = provenance[key])
            end
        end
        (provenance === nothing || !isempty(batch_problems(commit, Dict(member.label => provenance)))) &&
            push!(resubmit, index)
        push!(tables, table)
    end
    append!(problems, batch_problems(commit, records))
    failed = !isempty(problems)
    summary = Dict{String, Any}(
        "commit" => commit, "batch" => batch, "failed" => failed, "problems" => problems,
        "other_commit_directories" => other_commit, "resubmit" => resubmit, "members" => tables,
    )
    if !isempty(resubmit)
        parsed = TOML.parsefile(manifest_path)
        retry_name = retry_file_name(manifest_path)
        write_output(run, retry_name, array_manifest_text(parsed["seed"], parsed["job"], retry_members(members[resubmit], repository)))
        summary["retry_manifest"] = retry_name
    end
    write_output(run, BATCH_RECORD, sprint(io -> TOML.print(io, summary; sorted = true)))
    write_output(run, RESUBMIT_RECORD, join(resubmit, ',') * "\n")
    finish_run(run)
    failed && @warn "batch $batch failed; array indices to resubmit: $(join(resubmit, ','))" problems
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/array_check.jl <manifest.toml>")
    directory = check_array(only(ARGS))
    @info "Array check written to $directory"
    TOML.parsefile(joinpath(directory, BATCH_RECORD))["failed"] && exit(1)
end
