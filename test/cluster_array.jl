# Tests TD12 and TD13 of docs/plans/mpc-interface-and-training-data.md (W14, Sec. 2.13):
# the Slurm job array for Myriad. The array manifest, the member script
# experiments/array_member.jl, the job-script generator experiments/cluster/slurm_array.jl,
# the array-index variables of the provenance and experiments/array_check.jl. Everything
# is written under mktempdir(), in the throwaway repositories of the launcher tests; each
# script is included into a fresh module.
#
# Interfaces these tests fix, where the plan names none:
# - A manifest is a TOML file with `seed`, a `[job]` table with `memory_bytes` (a whole
#   number of MiB) and `walltime_s`, and `[[members]]` tables with `script`, `config` and
#   `replicates`, as a launcher batch member. Array index k (from 1) is the k-th member of
#   the launcher's `batch_plan` for one phase holding these members.
# - The manifest is a git-tracked file inside the repository, as the launcher requires of
#   member scripts and configs (`relative_file`).
# - `write_array_manifest(path, seed, job, members)` writes one from a generated list of
#   `(script, config, replicates)` tuples; `array_manifest(manifest, repository)` checks a
#   parsed one and returns `(; job, members)`; `array_batch_name(path)` is the batch name
#   (`CCAM_BATCH`) every member records.
# - `array_task(manifest_path, index; repository, root)` returns `(; member, command)`.
# - `job_script(manifest_path; repository, root, julia)` returns the job script's text.
# - array_check's `check_array(manifest_path; repository, root)` returns its batch run directory,
#   which holds `batch.toml` and `resubmit.txt` (the array indices to resubmit, as
#   `sbatch --array` takes them).
using CO2CaptureAdsorptionModels
using TOML

@isdefined(launcher_repository) || include("launcher_helpers.jl")

"""
    script_sandbox(path::AbstractString...) -> Module

A fresh module with the script at `experiments/<path...>` included.
"""
function script_sandbox(path::AbstractString...)
    sandbox = Module(gensym(:array))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", path...))
    return sandbox
end

const MIB = 2^20
const TEST_JOB = Dict{String, Any}("memory_bytes" => 4096 * MIB, "walltime_s" => 7200)
const GENERATED_MEMBERS = [("stub.jl", "stub_a.toml", 2), ("stub.jl", "stub_b.toml", 1)]

"""
    array_repository(directory::AbstractString) -> String

`launcher_repository(directory)` with three more member configs committed: `stub_t2.toml`
and `stub_t3.toml`, which ask for two and three Julia threads, and `stub_b2.toml`, which
asks for one Julia thread and two BLAS threads. Return `directory`.
"""
function array_repository(directory::AbstractString)
    launcher_repository(directory)
    write(joinpath(directory, "stub_t2.toml"), replace(STUB_CONFIG, "julia_threads = 1" => "julia_threads = 2"))
    write(joinpath(directory, "stub_t3.toml"), replace(STUB_CONFIG, "julia_threads = 1" => "julia_threads = 3"))
    write(joinpath(directory, "stub_b2.toml"), replace(STUB_CONFIG, "blas_threads = 1" => "blas_threads = 2"))
    test_git(directory, ["add", "."])
    test_git(directory, ["commit", "-q", "-m", "multi-thread members"])
    return directory
end

const MANIFEST_COUNT = Ref(0)

"""
    manifest_file(sandbox::Module, repository::AbstractString, members::AbstractVector{<:Tuple}; job::AbstractDict = TEST_JOB, name::Union{AbstractString, Nothing} = nothing, commit::Bool = true) -> String

A manifest in `repository`, written by the sandbox's `write_array_manifest` with seed 1,
`job` and `members`, and committed there if `commit`; return its path. Its file name is
`name`, or a new `stub_array_<k>.toml`.
"""
function manifest_file(
        sandbox::Module, repository::AbstractString, members::AbstractVector{<:Tuple};
        job::AbstractDict = TEST_JOB, name::Union{AbstractString, Nothing} = nothing, commit::Bool = true,
    )
    path = joinpath(repository, something(name, "stub_array_$(MANIFEST_COUNT[] += 1).toml"))
    Base.invokelatest(sandbox_global(sandbox, :write_array_manifest), path, 1, job, members)
    if commit
        test_git(repository, ["add", basename(path)])
        test_git(repository, ["commit", "-q", "-m", "manifest " * basename(path)])
    end
    return path
end

"""
    in_test_git(f::Function, root::AbstractString) -> Any

`f()` with `RESULTS_ROOT = root` and the isolated git environment of `test_git`.
"""
in_test_git(f::Function, root::AbstractString) = withenv(f, "RESULTS_ROOT" => root, TEST_GIT_ENV...)

"""
    refusal(f::Function) -> Union{String, Nothing}

The message of the `ArgumentError` that `f()` throws, or `nothing` if it returns.
"""
function refusal(f::Function)
    try
        f()
        return nothing
    catch caught
        caught isa ArgumentError ? (return sprint(showerror, caught)) : rethrow()
    end
end

@testset "TD12 (a): the array manifest equals the generated config list; each member's command and environment are the launcher's [MPC plan Sec. 2.13; experiments/launch.jl]" begin
    sandbox = script_sandbox("array_member.jl")
    launcher = launcher_sandbox()
    repository = array_repository(mktempdir())
    root = mktempdir()
    path = manifest_file(sandbox, repository, GENERATED_MEMBERS; name = "stub_array.toml")

    written = TOML.parsefile(path)
    @test [(member["script"], member["config"], member["replicates"]) for member in get(written, "members", [])] ==
        GENERATED_MEMBERS
    @test get(written, "job", nothing) == TEST_JOB
    @test get(written, "seed", nothing) == 1

    plan = in_test_git(root) do
        Base.invokelatest(sandbox_global(launcher, :batch_plan), batch_config(GENERATED_MEMBERS), repository)
    end
    expected = only(plan).members
    manifest = in_test_git(root) do
        Base.invokelatest(sandbox_global(sandbox, :array_manifest), written, repository)
    end
    @test [member.label for member in manifest.members] == ["stub_a-r1", "stub_a-r2", "stub_b-r1"]
    @test manifest.members == expected

    batch = call_sandbox(sandbox, :array_batch_name, path)
    @test batch == "array_stub_array"
    @testset "index $index, $(member.label)" for (index, member) in enumerate(expected)
        task = in_test_git(root) do
            Base.invokelatest(sandbox_global(sandbox, :array_task), path, index; repository, root)
        end
        launched = in_test_git(root) do
            Base.invokelatest(sandbox_global(launcher, :member_command), member, repository, root, batch)
        end
        @test task.member == member
        @test task.command.exec == launched.exec
        @test task.command.env == launched.env
    end

    # Outside 1:N the index is refused, naming it; so is a dirty repository, naming it, as
    # the launcher refuses one.
    @testset "index $index refused" for index in (0, length(expected) + 1)
        message = refusal(
            () -> in_test_git(root) do
                Base.invokelatest(sandbox_global(sandbox, :array_task), path, index; repository, root)
            end
        )
        @test message !== nothing && occursin(string(index), message)
    end
    write(joinpath(repository, "untracked.jl"), "x = 1\n")
    message = refusal(
        () -> in_test_git(root) do
            Base.invokelatest(sandbox_global(sandbox, :array_task), path, 1; repository, root)
        end
    )
    @test message !== nothing && (occursin(repository, message) || occursin(realpath(repository), message))
end

@testset "TD12 (b): the job script, generated from the manifest header, holds the Myriad directives; a header without memory or walltime is refused [MPC plan Sec. 2.13, Sec. 11 of 2026-12-10]" begin
    sandbox = script_sandbox("cluster", "slurm_array.jl")
    repository = array_repository(mktempdir())
    root = mktempdir()
    julia = joinpath(Sys.BINDIR, Base.julia_exename())
    script(path::AbstractString) = in_test_git(root) do
        Base.invokelatest(sandbox_global(sandbox, :job_script), path; repository, root, julia)
    end

    path = manifest_file(sandbox, repository, GENERATED_MEMBERS)
    text = script(path)
    lines = split(text, '\n')
    @test startswith(text, "#!/bin/bash\n")
    # Myriad facts of 2026-12-10: QOS 1cpu72h for one core, node type D (Xeon Gold 6240),
    # --mem always given; 4096 MiB and 7200 s from TEST_JOB; three tasks.
    @testset "$directive" for directive in (
            "#SBATCH --qos=1cpu72h", "#SBATCH --constraint=D", "#SBATCH --mem=4096M",
            "#SBATCH --time=0-02:00:00", "#SBATCH --array=1-3", "#SBATCH --ntasks=1",
            "#SBATCH --cpus-per-task=1",
        )
        @test count(==(directive), lines) == 1
    end
    @test count(line -> startswith(line, "#SBATCH --mem"), lines) == 1
    @test "export JULIA_CPU_TARGET=cascadelake" in lines
    @test "export RESULTS_ROOT=$(Base.shell_escape(root))" in lines

    # TD12 (d): the member runs with -C cascadelake, which its children inherit (TD12 (f),
    # (g)); JULIA_CPU_TARGET alone would leave them at -C native.
    exec_line = "exec " * Base.shell_escape(
        julia, "-C", "cascadelake", "--startup-file=no", "--project=$repository",
        joinpath(repository, "experiments", "array_member.jl"), path,
    ) * " \"\$SLURM_ARRAY_TASK_ID\""
    @test count(==(exec_line), lines) == 1
    # TD12 (e): LD_LIBRARY_PATH unset once, before exec, so that Julia loads its bundled
    # libraries and not the copies of UCL's modules.
    @test count(==("unset LD_LIBRARY_PATH"), lines) == 1
    unset_index, exec_index = findfirst(==("unset LD_LIBRARY_PATH"), lines), findfirst(==(exec_line), lines)
    @test unset_index !== nothing && exec_index !== nothing && unset_index < exec_index

    # D-HH:MM:SS for a walltime over one day: 90061 s = 1 d 1 h 1 min 1 s; 3 days exactly.
    @test "#SBATCH --time=1-01:01:01" in split(script(manifest_file(sandbox, repository, GENERATED_MEMBERS; job = merge(TEST_JOB, Dict("walltime_s" => 90061)))), '\n')
    @test "#SBATCH --time=3-00:00:00" in split(script(manifest_file(sandbox, repository, GENERATED_MEMBERS; job = merge(TEST_JOB, Dict("walltime_s" => 259200)))), '\n')

    refused = (
        "no memory_bytes" => (delete!(copy(TEST_JOB), "memory_bytes"), GENERATED_MEMBERS, ["memory_bytes"]),
        "no walltime_s" => (delete!(copy(TEST_JOB), "walltime_s"), GENERATED_MEMBERS, ["walltime_s"]),
        "memory not whole MiB" => (merge(TEST_JOB, Dict("memory_bytes" => 4096 * MIB + 1)), GENERATED_MEMBERS, ["memory_bytes", string(4096 * MIB + 1)]),
        "walltime above the QOS's 3 days" => (merge(TEST_JOB, Dict("walltime_s" => 259201)), GENERATED_MEMBERS, ["walltime_s", "259201"]),
        "unknown job entry" => (merge(TEST_JOB, Dict("mem" => "4G")), GENERATED_MEMBERS, ["mem"]),
        "member with two BLAS threads" => (TEST_JOB, [("stub.jl", "stub_b2.toml", 1)], ["stub_b2", "blas_threads"]),
        "members with one and three Julia threads" => (TEST_JOB, [("stub.jl", "stub_a.toml", 1), ("stub.jl", "stub_t3.toml", 1)], ["stub_a-r1", "stub_t3-r1", "julia_threads"]),
    )
    @testset "$case refused" for (case, (job, members, named)) in refused
        message = refusal(() -> script(manifest_file(sandbox, repository, members; job)))
        @test message !== nothing && all(name -> occursin(name, message), named)
    end
end

"""
    expected_job_script(path::AbstractString, repository::AbstractString, root::AbstractString, julia::AbstractString; qos::AbstractString, cpus::Integer, time::AbstractString, tasks::Integer) -> String

The job script `job_script` must give for the manifest at `path` with TEST_JOB's memory,
written out line by line from the generator's template as it stood at f85537c (one core,
QOS 1cpu72h), with the QOS, CPU count, walltime and task count as given.
"""
function expected_job_script(
        path::AbstractString, repository::AbstractString, root::AbstractString, julia::AbstractString;
        qos::AbstractString, cpus::Integer, time::AbstractString, tasks::Integer,
    )
    member_line = Base.shell_escape(
        julia, "-C", "cascadelake", "--startup-file=no", "--project=$repository",
        joinpath(repository, "experiments", "array_member.jl"), path,
    )
    name = "array_" * splitext(basename(path))[1]
    return """
    #!/bin/bash
    # Generated by experiments/cluster/slurm_array.jl from $path.
    #SBATCH --job-name=$name
    #SBATCH --account=allusers
    #SBATCH --qos=$qos
    #SBATCH --constraint=D
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=$cpus
    #SBATCH --mem=4096M
    #SBATCH --time=$time
    #SBATCH --array=1-$tasks
    #SBATCH --output=%x_%A_%a.out
    set -euo pipefail
    export JULIA_CPU_TARGET=cascadelake
    export GIT_OPTIONAL_LOCKS=0
    export RESULTS_ROOT=$(Base.shell_escape(root))
    unset LD_LIBRARY_PATH
    exec $member_line "\$SLURM_ARRAY_TASK_ID"
    """
end

@testset "Job script: one-core manifests give the script of f85537c unchanged, byte for byte (regression) [experiments/cluster/slurm_array.jl at f85537c; Myriad QOS 1cpu72h]" begin
    sandbox = script_sandbox("cluster", "slurm_array.jl")
    repository = array_repository(mktempdir())
    root = mktempdir()
    julia = joinpath(Sys.BINDIR, Base.julia_exename())
    path = manifest_file(sandbox, repository, GENERATED_MEMBERS)
    text = in_test_git(root) do
        Base.invokelatest(sandbox_global(sandbox, :job_script), path; repository, root, julia)
    end
    @test text == expected_job_script(path, repository, root, julia; qos = "1cpu72h", cpus = 1, time = "0-02:00:00", tasks = 3)
end

# Myriad, sacctmgr of 2027-01-01: QOS highcpu48h, open to account allusers on partition
# myriad, has MinTRES cpu=2, MaxTRES node=1 and MaxWall 2-00:00:00 = 172800 s; QOS 1cpu72h
# has MaxTRES cpu=1 and MaxWall 3-00:00:00.
@testset "Job script: members with three Julia threads get three cores under QOS highcpu48h, at most 48 h, and run with --threads=3 and one BLAS thread [Myriad sacctmgr 2027-01-01; experiments/launch.jl]" begin
    sandbox = script_sandbox("cluster", "slurm_array.jl")
    member_sandbox = script_sandbox("array_member.jl")
    repository = array_repository(mktempdir())
    root = mktempdir()
    julia = joinpath(Sys.BINDIR, Base.julia_exename())
    script(path::AbstractString) = in_test_git(root) do
        Base.invokelatest(sandbox_global(sandbox, :job_script), path; repository, root, julia)
    end
    members = [("stub.jl", "stub_t3.toml", 2)]

    path = manifest_file(sandbox, repository, members)
    @test script(path) == expected_job_script(path, repository, root, julia; qos = "highcpu48h", cpus = 3, time = "0-02:00:00", tasks = 2)

    at_limit = manifest_file(sandbox, repository, members; job = merge(TEST_JOB, Dict("walltime_s" => 172800)))
    @test script(at_limit) == expected_job_script(at_limit, repository, root, julia; qos = "highcpu48h", cpus = 3, time = "2-00:00:00", tasks = 2)
    message = refusal(() -> script(manifest_file(sandbox, repository, members; job = merge(TEST_JOB, Dict("walltime_s" => 172801)))))
    @test message !== nothing && all(name -> occursin(name, message), ("walltime_s", "172801", "172800", "highcpu48h"))

    task = in_test_git(root) do
        Base.invokelatest(sandbox_global(member_sandbox, :array_task), path, 1; repository, root)
    end
    @test task.member.julia_threads == 3
    @test "--threads=3" in task.command.exec
    @test "OPENBLAS_NUM_THREADS=1" in task.command.env
end

@testset "TD12 (f): a Julia child keeps an explicit -C, and JULIA_CPU_TARGET alone leaves -C native [Base.julia_cmd of Julia $VERSION; MPC plan Sec. 2.13]" begin
    julia = joinpath(Sys.BINDIR, Base.julia_exename())
    probe = "print(join(Base.julia_cmd().exec, '\\n'))"
    child_exec(command::Cmd) = split(readchomp(command), '\n')
    target(exec::AbstractVector{<:AbstractString}) = exec[findfirst(==("-C"), exec) + 1]
    # The host's own LLVM CPU name, valid for -C on any machine the tests run on.
    explicit = child_exec(addenv(`$julia -C $(Sys.CPU_NAME) --startup-file=no -e $probe`, "JULIA_CPU_TARGET" => nothing))
    @test count(==("-C"), explicit) == 1 && target(explicit) == Sys.CPU_NAME
    from_environment = child_exec(addenv(`$julia --startup-file=no -e $probe`, "JULIA_CPU_TARGET" => Sys.CPU_NAME))
    @test count(==("-C"), from_environment) == 1 && target(from_environment) == "native"
end

@testset "TD12 (c): start_run records SLURM_ARRAY_JOB_ID and SLURM_ARRAY_TASK_ID when set, neither when not [MPC plan Sec. 2.13]" begin
    repository = test_repository(mktempdir())
    config = test_config(mktempdir())
    variables = ("SLURM_ARRAY_JOB_ID" => "slurm_array_job_id", "SLURM_ARRAY_TASK_ID" => "slurm_array_task_id")
    set = withenv("SLURM_ARRAY_JOB_ID" => "4242", "SLURM_ARRAY_TASK_ID" => "7") do
        test_start_run("x1", config; root = mktempdir(), repository, start_time = T0)
    end
    record = TOML.parsefile(joinpath(set.directory, "provenance.toml"))
    @test get(record, "slurm_array_job_id", nothing) == "4242"
    @test get(record, "slurm_array_task_id", nothing) == "7"
    unset = withenv((variable => nothing for (variable, _) in variables)...) do
        test_start_run("x1", config; root = mktempdir(), repository, start_time = T0)
    end
    unset_record = TOML.parsefile(joinpath(unset.directory, "provenance.toml"))
    @testset "$key absent" for (_, key) in variables
        @test !haskey(unset_record, key)
    end
end

@testset "W14: a manifest outside the repository or not tracked by git is refused by the member, the generator and the check, naming it [experiments/launch.jl relative_file; MPC plan Sec. 2.13]" begin
    member = script_sandbox("array_member.jl")
    generator = script_sandbox("cluster", "slurm_array.jl")
    check = script_sandbox("array_check.jl")
    repository = array_repository(mktempdir())
    root = mktempdir()
    julia = joinpath(Sys.BINDIR, Base.julia_exename())
    outside = joinpath(mktempdir(), "outside_array.toml")
    Base.invokelatest(sandbox_global(member, :write_array_manifest), outside, 1, TEST_JOB, GENERATED_MEMBERS)
    untracked = manifest_file(member, repository, GENERATED_MEMBERS; name = "untracked_array.toml", commit = false)
    users = (
        "array_task" => path -> Base.invokelatest(sandbox_global(member, :array_task), path, 1; repository, root),
        "job_script" => path -> Base.invokelatest(sandbox_global(generator, :job_script), path; repository, root, julia),
        "check_array" => path -> Base.invokelatest(sandbox_global(check, :check_array), path; repository, root),
    )
    @testset "$user, $case" for (user, call) in users, (case, path, reason) in (
                ("outside", outside, "outside the repository"), ("untracked", untracked, "not tracked"),
            )
        message = refusal(() -> in_test_git(() -> call(path), root))
        @test message !== nothing && occursin(basename(path), message) && occursin(reason, message)
    end
    @test isempty(readdir(root))
end

"""
    fabricated_run(root::AbstractString, label::AbstractString, batch::AbstractString; commit::AbstractString, dirty::Bool = false, finished::Bool = true, name::AbstractString = "stub_" * label) -> String

A run directory `<root>/<name>` with a provenance record as a member of `batch` would
write it, recording `commit`, `dirty` and, if `finished`, an `end_time`. Return it.
"""
function fabricated_run(
        root::AbstractString, label::AbstractString, batch::AbstractString;
        commit::AbstractString, dirty::Bool = false, finished::Bool = true, name::AbstractString = "stub_" * label,
    )
    directory = mkpath(joinpath(root, name))
    record = Dict{String, Any}(
        "commit" => commit, "dirty" => dirty, "on_origin_main" => false, "seed" => 1,
        "start_time" => "2026-12-11T00:00:00.000Z", "run_label" => label, "batch" => batch,
    )
    finished && (record["end_time"] = "2026-12-11T00:00:01.000Z")
    open(io -> TOML.print(io, record), joinpath(directory, "provenance.toml"), "w")
    return directory
end

@testset "TD13: array_check flags unfinished, dirty and missing members as the launcher's batch check does on the run directories at its own commit, lists the others without counting them, and writes the resubmission list [MPC plan Sec. 2.13; experiments/launch.jl; PR B item B8]" begin
    sandbox = script_sandbox("array_check.jl")
    launcher = launcher_sandbox()
    repository = array_repository(mktempdir())
    path = manifest_file(sandbox, repository, [("stub.jl", "stub_a.toml", 5)])
    commit = test_git(repository, ["rev-parse", "HEAD"])
    batch = call_sandbox(sandbox, :array_batch_name, path)
    root = mktempdir()
    fabricated_run(root, "stub_a-r1", batch; commit)
    fabricated_run(root, "stub_a-r2", batch; commit, finished = false)
    other = fabricated_run(root, "stub_a-r3", batch; commit = "f"^40)
    fabricated_run(root, "stub_a-r4", batch; commit, dirty = true)
    # stub_a-r5 has no run directory. A run of another batch with r5's label is not its.
    fabricated_run(root, "stub_a-r5", "array_other"; commit)

    directory = in_test_git(() -> Base.invokelatest(sandbox_global(sandbox, :check_array), path; repository, root), root)
    record = TOML.parsefile(joinpath(directory, "batch.toml"))
    problems = get(record, "problems", String[])

    # The expected list is built from the launcher's functions on the run directories split
    # by commit: array_check keeps those at its own commit (B8). The launcher's batch check
    # counts every directory, so the two checks differ on other-commit directories: the
    # launcher flags stub_a-r3 for its commit, array_check finds no directory of it at HEAD.
    directories = call_sandbox(launcher, :member_run_directories, root, batch)
    recorded_commit = (d::AbstractString) -> TOML.parsefile(joinpath(d, "provenance.toml"))["commit"]
    at_head = Dict(label => filter(d -> recorded_commit(d) == commit, found) for (label, found) in directories)
    expected = String[]
    records = Dict{String, Any}()
    launcher_problems = String[]
    launcher_records = Dict{String, Any}()
    for k in 1:5
        member = Dict{String, Any}("label" => "stub_a-r$k")
        provenance, found = Base.invokelatest(sandbox_global(launcher, :member_directory!), member, at_head; commit)
        append!(expected, found)
        provenance === nothing || (records[member["label"]] = provenance)
        launcher_member = Dict{String, Any}("label" => "stub_a-r$k", "exitcode" => 0, "termsignal" => 0)
        provenance, found = call_sandbox(launcher, :member_outcome!, launcher_member, directories)
        append!(launcher_problems, found)
        provenance === nothing || (launcher_records[launcher_member["label"]] = provenance)
    end
    append!(expected, call_sandbox(launcher, :batch_problems, commit, records))
    append!(launcher_problems, call_sandbox(launcher, :batch_problems, commit, launcher_records))
    @test problems == expected
    @test any(problem -> occursin("stub_a-r3", problem) && occursin("is not the batch's commit", problem), launcher_problems)
    @test problems != launcher_problems
    @test get(record, "failed", nothing) === true
    @test get(record, "commit", nothing) == commit
    @test get(record, "batch", nothing) == batch
    @test realpath.(get(record, "other_commit_directories", String[])) == [realpath(other)]

    @test length(problems) == 4
    @testset "$label: $reason" for (label, reason) in (
            ("stub_a-r2", "end_time"), ("stub_a-r3", "0 run directories at commit $commit"), ("stub_a-r4", "dirty"),
            ("stub_a-r5", "0 run directories at commit $commit"),
        )
        @test count(problem -> occursin(label, problem) && occursin(reason, problem), problems) == 1
    end
    @test !any(problem -> occursin("stub_a-r1", problem), problems)
    @test read(joinpath(directory, "resubmit.txt"), String) == "2,3,4,5\n"
    @test get(record, "resubmit", nothing) == [2, 3, 4, 5]

    members = get(record, "members", [])
    @test [get(member, "index", nothing) for member in members] == 1:5
    @test [get(member, "label", nothing) for member in members] == ["stub_a-r$k" for k in 1:5]
    @test realpath(members[1]["run_directory"]) == realpath(joinpath(root, "stub_stub_a-r1"))
    @test members[1]["commit"] == commit && members[1]["dirty"] === false && haskey(members[1], "end_time")
    @test !haskey(members[2], "end_time")
    @test !haskey(members[3], "run_directory")
    @test !haskey(members[5], "run_directory")

    # Every member complete: the batch passes and nothing is to be resubmitted.
    clean_root = mktempdir()
    for k in 1:5
        fabricated_run(clean_root, "stub_a-r$k", batch; commit)
    end
    clean = in_test_git(() -> Base.invokelatest(sandbox_global(sandbox, :check_array), path; repository, root = clean_root), clean_root)
    clean_record = TOML.parsefile(joinpath(clean, "batch.toml"))
    @test get(clean_record, "failed", nothing) === false
    @test isempty(get(clean_record, "problems", ["missing"]))
    @test isempty(get(clean_record, "other_commit_directories", ["missing"]))
    @test read(joinpath(clean, "resubmit.txt"), String) == "\n"
end

@testset "CL27: array_check matches run directories by its own commit: one label at HEAD and at another commit, a label only at another commit, a replay of phase A's two attempts [closed-loop harness, PR B item B8; LS 2026-12-20]" begin
    sandbox = script_sandbox("array_check.jl")
    repository = array_repository(mktempdir())
    check(manifest::AbstractString, results::AbstractString) =
        in_test_git(() -> Base.invokelatest(sandbox_global(sandbox, :check_array), manifest; repository, root = results), results)

    @testset "(i) one label at HEAD and at another commit: the HEAD directory chosen, the other listed, no problem" begin
        path = manifest_file(sandbox, repository, [("stub.jl", "stub_a.toml", 1)])
        commit = test_git(repository, ["rev-parse", "HEAD"])
        batch = call_sandbox(sandbox, :array_batch_name, path)
        root = mktempdir()
        head = fabricated_run(root, "stub_a-r1", batch; commit, name = "at_head")
        other = fabricated_run(root, "stub_a-r1", batch; commit = "f"^40, name = "at_other")
        record = TOML.parsefile(joinpath(check(path, root), "batch.toml"))
        @test get(record, "failed", nothing) === false
        @test get(record, "problems", ["missing"]) == String[]
        @test get(record, "resubmit", nothing) == Int[]
        @test realpath(only(get(record, "members", []))["run_directory"]) == realpath(head)
        @test realpath.(get(record, "other_commit_directories", String[])) == [realpath(other)]
    end

    @testset "(ii) a label only at another commit: a problem naming the commit, resubmitted" begin
        path = manifest_file(sandbox, repository, [("stub.jl", "stub_a.toml", 1)])
        commit = test_git(repository, ["rev-parse", "HEAD"])
        batch = call_sandbox(sandbox, :array_batch_name, path)
        root = mktempdir()
        other = fabricated_run(root, "stub_a-r1", batch; commit = "f"^40)
        directory = check(path, root)
        record = TOML.parsefile(joinpath(directory, "batch.toml"))
        @test get(record, "failed", nothing) === true
        problems = get(record, "problems", String[])
        @test length(problems) == 1 && occursin("stub_a-r1", only(problems)) && occursin("0 run directories at commit $commit", only(problems))
        @test get(record, "resubmit", nothing) == [1]
        @test read(joinpath(directory, "resubmit.txt"), String) == "1\n"
        @test realpath.(get(record, "other_commit_directories", String[])) == [realpath(other)]
    end

    @testset "(iii) phase A replay: three labels at an earlier commit A and at B = HEAD: clean" begin
        path = manifest_file(sandbox, repository, [("stub.jl", "stub_a.toml", 3)])
        commit_a = test_git(repository, ["rev-parse", "HEAD~1"])
        commit_b = test_git(repository, ["rev-parse", "HEAD"])
        batch = call_sandbox(sandbox, :array_batch_name, path)
        root = mktempdir()
        others = String[]
        for k in 1:3
            push!(others, fabricated_run(root, "stub_a-r$k", batch; commit = commit_a, name = "attempt_a_r$k"))
            fabricated_run(root, "stub_a-r$k", batch; commit = commit_b, name = "attempt_b_r$k")
        end
        record = TOML.parsefile(joinpath(check(path, root), "batch.toml"))
        @test commit_a != commit_b
        @test get(record, "failed", nothing) === false
        @test get(record, "problems", ["missing"]) == String[]
        @test get(record, "resubmit", nothing) == Int[]
        @test sort!(realpath.(get(record, "other_commit_directories", String[]))) == sort!(realpath.(others))
    end
end

# A stub member that names its run directory after its batch and label, so that two
# batches of the same config can share one results root (CL28).
const BATCHED_STUB_SCRIPT = replace(STUB_SCRIPT, "\"stub_\" * label" => "\"stub_\" * ENV[\"CCAM_BATCH\"] * \"_\" * label")

@testset "CL28: two launcher batches of one config at two commits in one results root are both clean and have distinct batch names [experiments/launch.jl main; src/runs.jl; regression guard for PR B item B8]" begin
    @test BATCHED_STUB_SCRIPT != STUB_SCRIPT
    launcher = launcher_sandbox()
    repository = launcher_repository(mktempdir())
    write(joinpath(repository, "stub_batched.jl"), BATCHED_STUB_SCRIPT)
    test_git(repository, ["add", "stub_batched.jl"])
    test_git(repository, ["commit", "-q", "-m", "batched stub"])
    config = write_batch_config(batch_config([("stub_batched.jl", "stub_a.toml", 2)]))
    root = mktempdir()
    first_batch = launch(launcher, config, repository, root)
    write(joinpath(repository, "second.txt"), "second commit\n")
    test_git(repository, ["add", "second.txt"])
    test_git(repository, ["commit", "-q", "-m", "second commit"])
    second_batch = launch(launcher, config, repository, root)
    records = [TOML.parsefile(joinpath(b, "batch.toml")) for b in (first_batch, second_batch)]
    @test [get(r, "failed", nothing) for r in records] == [false, false]
    @test [get(r, "problems", ["missing"]) for r in records] == [String[], String[]]
    @test records[1]["commit"] != records[2]["commit"]
    @test records[1]["batch"] != records[2]["batch"]
end

@testset "W14: check_array writes a retry manifest of exactly the flagged members, under the next free <stem>_retry<n>, and none when all are complete [MPC plan Sec. 2.13; resubmission option (b), 2026-12-11]" begin
    sandbox = script_sandbox("array_check.jl")
    repository = array_repository(mktempdir())
    job = merge(TEST_JOB, Dict("walltime_s" => 5400))
    path = manifest_file(sandbox, repository, [("stub.jl", "stub_a.toml", 3), ("stub.jl", "stub_b.toml", 2)]; job)
    stem = splitext(basename(path))[1]
    commit = test_git(repository, ["rev-parse", "HEAD"])
    batch = call_sandbox(sandbox, :array_batch_name, path)
    root = mktempdir()
    # Indices 1-5 are stub_a-r1, -r2, -r3, stub_b-r1, -r2: 1 unfinished, 3 missing, 5 dirty.
    fabricated_run(root, "stub_a-r1", batch; commit, finished = false)
    fabricated_run(root, "stub_a-r2", batch; commit)
    fabricated_run(root, "stub_b-r1", batch; commit)
    fabricated_run(root, "stub_b-r2", batch; commit, dirty = true)
    check(manifest::AbstractString, results::AbstractString) =
        in_test_git(() -> Base.invokelatest(sandbox_global(sandbox, :check_array), manifest; repository, root = results), results)

    directory = check(path, root)
    @test read(joinpath(directory, "resubmit.txt"), String) == "1,3,5\n"
    record = TOML.parsefile(joinpath(directory, "batch.toml"))
    retry_name = "$(stem)_retry1.toml"
    @test get(record, "retry_manifest", nothing) == retry_name
    retry_path = joinpath(directory, retry_name)
    @test isfile(retry_path)
    retry = TOML.parsefile(retry_path)
    @test [(m["script"], m["config"], m["replicates"]) for m in get(retry, "members", [])] ==
        [("stub.jl", "stub_a.toml", 2), ("stub.jl", "stub_b.toml", 1)]
    @test get(retry, "job", nothing) == job
    @test get(retry, "seed", nothing) == TOML.parsefile(path)["seed"]

    # Committed beside the original, it is a manifest whose index k runs the k-th flagged member.
    committed = joinpath(repository, retry_name)
    cp(retry_path, committed)
    test_git(repository, ["add", retry_name])
    test_git(repository, ["commit", "-q", "-m", "retry manifest"])
    original = in_test_git(() -> Base.invokelatest(sandbox_global(sandbox, :read_array_manifest), path, repository), root)
    retried = in_test_git(() -> Base.invokelatest(sandbox_global(sandbox, :read_array_manifest), committed, repository), root)
    @test [(m.script, m.config) for m in retried.members] == [(m.script, m.config) for m in original.members[[1, 3, 5]]]
    @test retried.job == original.job
    @test call_sandbox(sandbox, :array_batch_name, committed) != batch

    # With <stem>_retry1.toml in the manifest's directory, the next check writes _retry2.
    second = check(path, root)
    @test get(TOML.parsefile(joinpath(second, "batch.toml")), "retry_manifest", nothing) == "$(stem)_retry2.toml"
    @test isfile(joinpath(second, "$(stem)_retry2.toml"))

    # Every member complete at the current commit (the retry manifest's commit moved HEAD):
    # no retry manifest.
    clean_root = mktempdir()
    head = test_git(repository, ["rev-parse", "HEAD"])
    for label in ("stub_a-r1", "stub_a-r2", "stub_a-r3", "stub_b-r1", "stub_b-r2")
        fabricated_run(clean_root, label, batch; commit = head)
    end
    clean = check(path, clean_root)
    @test get(TOML.parsefile(joinpath(clean, "batch.toml")), "failed", nothing) === false
    @test !haskey(TOML.parsefile(joinpath(clean, "batch.toml")), "retry_manifest")
    @test !any(name -> occursin("_retry", name), readdir(clean))
end

@testset "W14 smoke: the dry-run manifest checks and gives a two-task job script on an empty results root [experiments rule; MPC plan Sec. 5]" begin
    manifest = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "cluster", "smoke.toml")
    repository = pkgdir(CO2CaptureAdsorptionModels)
    root = mktempdir()
    directory = withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(script_sandbox("array_check.jl"), :check_array), manifest; repository, root)
    end
    record = TOML.parsefile(joinpath(directory, "batch.toml"))
    @test [member["label"] for member in record["members"]] == ["cycle_smoke-r1", "css_cycle_smoke-r1"]
    @test record["failed"] === true
    @test read(joinpath(directory, "resubmit.txt"), String) == "1,2\n"
    julia = joinpath(Sys.BINDIR, Base.julia_exename())
    text = withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(script_sandbox("cluster", "slurm_array.jl"), :job_script), manifest; repository, root, julia)
    end
    @test "#SBATCH --array=1-2" in split(text, '\n')
end

@testset "Every committed array manifest passes the job script's checks, with as many cores as its members' Julia threads, under the QOS for that count and within its walltime [experiments rule; Myriad sacctmgr 2027-01-01]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    manifests = String[]
    for (directory, _, files) in walkdir(joinpath(repository, "experiments", "configs")), file in files
        path = joinpath(directory, file)
        endswith(file, ".toml") && basename(directory) == "cluster" && haskey(TOML.parsefile(path), "job") && push!(manifests, path)
    end
    @test !isempty(manifests)
    root = mktempdir()
    julia = joinpath(Sys.BINDIR, Base.julia_exename())
    sandbox = script_sandbox("cluster", "slurm_array.jl")
    @testset "$(basename(manifest))" for manifest in manifests
        (text, manifest_members) = withenv("RESULTS_ROOT" => root) do
            (
                Base.invokelatest(sandbox_global(sandbox, :job_script), manifest; repository, root, julia),
                Base.invokelatest(sandbox_global(sandbox, :read_array_manifest), manifest, repository).members,
            )
        end
        lines = split(text, '\n')
        threads = only(unique(member.julia_threads for member in manifest_members))
        (qos, max_walltime_s) = threads == 1 ? ("1cpu72h", 259200) : ("highcpu48h", 172800)
        @test "#SBATCH --cpus-per-task=$threads" in lines
        @test "#SBATCH --qos=$qos" in lines
        @test all(member -> member.blas_threads == 1, manifest_members)
        @test TOML.parsefile(manifest)["job"]["walltime_s"] <= max_walltime_s
    end
end
