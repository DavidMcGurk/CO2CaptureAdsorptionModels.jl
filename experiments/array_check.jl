# End-of-batch check of a cluster job array (MPC plan Sec. 2.13, W14), in place of the
# launcher's, since array tasks have no launcher around them. For an array manifest
# (experiments/common/array_manifest.jl) and a results root it finds each member's run
# directory by the batch name `array_<manifest stem>` and its label, checks it with the
# launcher's own functions and writes a run directory
# `array_check_<manifest stem>_<stamp>_<commit>/` with `batch.toml` and `resubmit.txt`:
#
#     RESULTS_ROOT=<results root> julia --project experiments/array_check.jl <manifest.toml>
#
# Run it in the clone the tasks used: the commit it records is the batch's commit, as the
# launcher's batch run directory records it. The command line exits with code 1 if the
# batch failed. Smoke manifest: experiments/configs/cluster/smoke.toml.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "array_manifest.jl"))

const RESUBMIT_RECORD = "resubmit.txt"
const MEMBER_PROVENANCE = ("commit", "dirty", "on_origin_main", "end_time")

"""
    check_array(manifest_path::AbstractString; repository::AbstractString = package_root(), root::AbstractString = results_root()) -> String

Check the members of the manifest at `manifest_path` (`read_array_manifest`) against the
run directories in `root` and return the check's run directory, made in `root` with
`start_run` (the manifest is its config). Each member's run directory is found as the
launcher finds it (`member_run_directories`, `member_directory!`), and the records are
checked with the launcher's `batch_problems` against the commit of `repository`; exit
codes are not known here (Slurm's accounting has them).

`batch.toml` holds `commit`, `batch`, `failed`, `problems` (the directory problems in
member order, then those of `batch_problems`, as the launcher orders them), `resubmit`
(the array indices of the members with a problem) and one `[[members]]` table per member
with its `index`, `label`, `script`, `config`, `replicate`, its `run_directory` if it has
exactly one, and the `commit`, `dirty`, `on_origin_main` and `end_time` that its
provenance records. `resubmit.txt` holds the indices as `sbatch --array` takes them
(`2,5`), or an empty line.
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

    directories = member_run_directories(root, batch)
    problems = String[]
    records = Dict{String, Any}()
    tables = Dict{String, Any}[]
    resubmit = Int[]
    for (index, member) in enumerate(members)
        table = Dict{String, Any}(
            "index" => index, "label" => member.label, "script" => relpath(member.script, repository),
            "config" => relpath(member.config, repository), "replicate" => member.replicate,
        )
        provenance, found = member_directory!(table, directories)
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
        "resubmit" => resubmit, "members" => tables,
    )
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
