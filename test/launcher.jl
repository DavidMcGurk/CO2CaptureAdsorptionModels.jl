# Tests PF13-PF15 of docs/plans/haghpanah2013-reproduction-a2b-performance.md: the
# launcher experiments/launch.jl (W8, W9) with stub children that load no package, its
# batch-end check and its batch-config checks. Everything is written under mktempdir(),
# in throwaway git repositories; the launcher is included into a fresh module.
#
# Interfaces these tests fix, where the plan names none:
# - A batch config holds `seed`, `prepare` and `[[phases]]` tables, each with
#   `concurrency` and `[[phases.members]]` tables with `script` and `config` (paths
#   relative to the repository) and `replicates`.
# - `batch_plan(config::AbstractDict, repository::AbstractString)` returns the phases
#   in order, each with `concurrency` and `members`, each member with its `label`.
# - `batch_problems(commit::AbstractString, records::AbstractDict)` takes each member's
#   provenance record by label and returns one message per member that fails the
#   batch-end check, naming its label.
# - `batch.toml` in the batch run directory holds `failed` and `[[members]]` tables with
#   `label`, `command`, `stdout_log`, `stderr_log`, `spawn_time`, `exit_time`,
#   `exitcode`, `termsignal` and `run_directory`.
# - Members find their run directory through the provenance keys `run_label` and `batch`
#   of PF2; the stubs here write a provenance record of their own with those keys.
using CO2CaptureAdsorptionModels
using TOML

@isdefined(test_repository) || include("runs.jl")
@isdefined(call_sandbox) || include("sandbox.jl")

"""
    launcher_sandbox() -> Module

A fresh module with `experiments/launch.jl` included.
"""
function launcher_sandbox()
    sandbox = Module(gensym(:launch))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "launch.jl"))
    return sandbox
end

# A member that loads no package: it prints to both streams and writes, under
# RESULTS_ROOT, a provenance record with the keys the batch-end check reads and the
# environment the launcher gave it.
const STUB_SCRIPT = raw"""
label = ENV["CCAM_RUN_LABEL"]
println(stdout, "stub stdout ", label)
println(stderr, "stub stderr ", label)
commit = readchomp(`git -C $(@__DIR__) rev-parse HEAD`)
directory = joinpath(ENV["RESULTS_ROOT"], "stub_" * label)
mkdir(directory)
open(joinpath(directory, "provenance.toml"), "w") do io
    println(io, "commit = ", repr(commit))
    println(io, "dirty = false")
    println(io, "seed = 1")
    println(io, "start_time = ", repr("2026-12-02T00:00:00.000Z"))
    println(io, "end_time = ", repr("2026-12-02T00:00:01.000Z"))
    println(io, "run_label = ", repr(label))
    println(io, "batch = ", repr(ENV["CCAM_BATCH"]))
    println(io, "threads = ", Threads.nthreads())
    println(io, "openblas_num_threads = ", repr(get(ENV, "OPENBLAS_NUM_THREADS", "")))
    println(io, "git_optional_locks = ", repr(get(ENV, "GIT_OPTIONAL_LOCKS", "")))
end
"""

# A member that kills itself with SIGKILL before writing anything.
const KILLED_SCRIPT = """
ccall(:kill, Cint, (Cint, Cint), getpid(), 9)
sleep(10)
"""

const STUB_CONFIG = """
seed = 1

[execution]
julia_threads = 1
blas_threads = 1
"""

"""
    launcher_repository(directory::AbstractString) -> String

`test_repository(directory)` with the stub members and their configs committed:
`stub.jl`, `killed.jl`, `stub_a.toml` and `stub_b.toml`. Return `directory`.
"""
function launcher_repository(directory::AbstractString)
    test_repository(directory)
    write(joinpath(directory, "stub.jl"), STUB_SCRIPT)
    write(joinpath(directory, "killed.jl"), KILLED_SCRIPT)
    write(joinpath(directory, "stub_a.toml"), STUB_CONFIG)
    write(joinpath(directory, "stub_b.toml"), STUB_CONFIG)
    test_git(directory, ["add", "."])
    test_git(directory, ["commit", "-q", "-m", "stub members"])
    return directory
end

"""
    batch_config(members::AbstractVector{<:Tuple}; concurrency::Integer = 2) -> Dict{String, Any}

A batch config with one phase of `concurrency` and one member per `(script, config,
replicates)` in `members`, `prepare = false` and `seed = 1`.
"""
function batch_config(members::AbstractVector{<:Tuple}; concurrency::Integer = 2)
    phase = Dict{String, Any}(
        "concurrency" => concurrency,
        "members" => [
            Dict{String, Any}("script" => script, "config" => config, "replicates" => replicates)
                for (script, config, replicates) in members
        ],
    )
    return Dict{String, Any}("seed" => 1, "prepare" => false, "phases" => [phase])
end

"""
    write_batch_config(config::AbstractDict) -> String

`config` written as TOML into a new temporary directory; return its path.
"""
function write_batch_config(config::AbstractDict)
    path = joinpath(mktempdir(), "batch.toml")
    open(io -> TOML.print(io, config), path, "w")
    return path
end

"""
    launch(sandbox::Module, config::AbstractString, repository::AbstractString, root::AbstractString) -> String

The launcher's `main(config; repository, root)` in `sandbox`, with `RESULTS_ROOT` set
to `root` and the isolated git environment of `test_git`. Return the batch directory.
"""
function launch(sandbox::Module, config::AbstractString, repository::AbstractString, root::AbstractString)
    return withenv("RESULTS_ROOT" => root, TEST_GIT_ENV...) do
        Base.invokelatest(sandbox_global(sandbox, :main), config; repository, root)
    end
end

"""
    batch_member_path(batch_directory::AbstractString, path::AbstractString) -> String

A path recorded in `batch.toml`, made absolute against the batch directory.
"""
batch_member_path(batch_directory::AbstractString, path::AbstractString) =
    isabspath(path) ? path : joinpath(batch_directory, path)

@testset "PF13: launcher runs stub members, one process each, and records them [A2b W8]" begin
    sandbox = launcher_sandbox()
    repository = launcher_repository(mktempdir())
    commit = test_git(repository, ["rev-parse", "HEAD"])

    root = mktempdir()
    config = write_batch_config(batch_config([("stub.jl", "stub_a.toml", 2), ("stub.jl", "stub_b.toml", 1)]))
    batch_directory = launch(sandbox, config, repository, root)
    record = TOML.parsefile(joinpath(batch_directory, "batch.toml"))
    members = get(record, "members", [])
    @test sort!([member["label"] for member in members]) == ["stub_a-r1", "stub_a-r2", "stub_b-r1"]
    @testset "$(member["label"])" for member in members
        @test member["exitcode"] == 0
        @test member["termsignal"] == 0
        command = member["command"] isa AbstractVector ? join(member["command"], ' ') : member["command"]
        @test occursin("--startup-file=no", command)
        @test occursin("--project=$repository", command)
        @test occursin("--threads=1", command)
        @test occursin("stub.jl", command)
        @test haskey(member, "spawn_time") && haskey(member, "exit_time")
        stdout_log = batch_member_path(batch_directory, member["stdout_log"])
        stderr_log = batch_member_path(batch_directory, member["stderr_log"])
        @test occursin("stub stdout $(member["label"])", read(stdout_log, String))
        @test occursin("stub stderr $(member["label"])", read(stderr_log, String))
        @test realpath(member["run_directory"]) == realpath(joinpath(root, "stub_" * member["label"]))
        child = TOML.parsefile(joinpath(member["run_directory"], "provenance.toml"))
        @test child["commit"] == commit
        @test child["threads"] == 1
        @test child["openblas_num_threads"] == "1"
        @test child["git_optional_locks"] == "0"
    end
    @test get(record, "failed", nothing) === false

    # A member killed by a signal: recorded, and the batch fails.
    killed_root = mktempdir()
    killed_config = write_batch_config(batch_config([("killed.jl", "stub_a.toml", 1)]; concurrency = 1))
    killed_directory = launch(sandbox, killed_config, repository, killed_root)
    killed_record = TOML.parsefile(joinpath(killed_directory, "batch.toml"))
    killed = only(get(killed_record, "members", [Dict{String, Any}()]))
    @test get(killed, "termsignal", nothing) == 9
    @test get(killed_record, "failed", nothing) === true

    # A dirty repository is refused, naming it, before any member is spawned.
    write(joinpath(repository, "untracked.jl"), "x = 1\n")
    dirty_root = mktempdir()
    message = try
        launch(sandbox, config, repository, dirty_root)
        nothing
    catch caught
        sprint(showerror, caught)
    end
    @test message !== nothing && (occursin(repository, message) || occursin(realpath(repository), message))
    @test !any(startswith("stub_"), readdir(dirty_root))
end

@testset "PF14: the batch-end check names each member with another commit, a dirty tree or no end_time [A2b W8, W9]" begin
    check = sandbox_global(launcher_sandbox(), :batch_problems)
    commit = "0123456789abcdef0123456789abcdef01234567"
    good = Dict{String, Any}("commit" => commit, "dirty" => false, "end_time" => "2026-12-02T00:00:01.000Z")
    records = Dict{String, Any}(
        "good-r1" => good,
        "other_commit-r1" => merge(good, Dict{String, Any}("commit" => "f"^40)),
        "dirty-r1" => merge(good, Dict{String, Any}("dirty" => true)),
        "unfinished-r1" => Dict{String, Any}("commit" => commit, "dirty" => false),
    )
    problems = Base.invokelatest(check, commit, records)
    @test length(problems) == 3
    @testset "$label" for (label, reason) in (("other_commit-r1", "commit"), ("dirty-r1", "dirty"), ("unfinished-r1", "end_time"))
        @test count(problem -> occursin(label, problem) && occursin(reason, problem), problems) == 1
    end
    @test !any(problem -> occursin("good-r1", problem), problems)
    @test isempty(Base.invokelatest(check, commit, Dict{String, Any}("good-r1" => good)))
end

@testset "PF15: batch configs with a bad concurrency, member or key are refused, naming it [A2b W8; julia-code rule]" begin
    plan = sandbox_global(launcher_sandbox(), :batch_plan)
    repository = launcher_repository(mktempdir())
    valid = batch_config([("stub.jl", "stub_a.toml", 2), ("stub.jl", "stub_b.toml", 1)])
    # batch_plan runs git on each member path: in the isolated git environment, as every
    # other git call of these tests, so that variables a git hook sets do not redirect it.
    phases = withenv(() -> Base.invokelatest(plan, valid, repository), TEST_GIT_ENV...)
    @test length(phases) == 1
    @test only(phases).concurrency == 2
    @test [member.label for member in only(phases).members] == ["stub_a-r1", "stub_a-r2", "stub_b-r1"]

    with_phase(change::Function) = (config = deepcopy(valid); change(only(config["phases"])); config)
    refused = (
        "concurrency 0" => (with_phase(phase -> phase["concurrency"] = 0), ["concurrency", "0"]),
        "missing config" => (with_phase(phase -> phase["members"][2]["config"] = "absent.toml"), ["absent.toml"]),
        "config repeated outside replicates" => (
            with_phase(phase -> push!(phase["members"], copy(phase["members"][1]))), ["stub_a.toml"],
        ),
        "replicates 0" => (with_phase(phase -> phase["members"][1]["replicates"] = 0), ["replicates", "0"]),
        "unknown key" => (with_phase(phase -> phase["members"][1]["replicate"] = 2), ["replicate"]),
    )
    @testset "$case" for (case, (config, named)) in refused
        message = try
            withenv(() -> Base.invokelatest(plan, config, repository), TEST_GIT_ENV...)
            nothing
        catch caught
            caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
        end
        @test message !== nothing && all(name -> occursin(name, message), named)
    end
end

@testset "PF15 (b): member paths outside the repository or not tracked by git, and a results root inside a linked worktree without RESULTS_ROOT, are refused, naming them [A2b W8, W9]" begin
    sandbox = launcher_sandbox()
    plan = sandbox_global(sandbox, :batch_plan)
    check_root = sandbox_global(sandbox, :check_results_root)
    parent = mktempdir()
    repository = launcher_repository(mkpath(joinpath(parent, "repository")))
    # A config beside the repository, reached with "..", and one in its ignored directory.
    write(joinpath(parent, "outside.toml"), STUB_CONFIG)
    mkpath(joinpath(repository, "ignored"))
    write(joinpath(repository, "ignored", "stub_c.toml"), STUB_CONFIG)
    @test isempty(test_git(repository, ["status", "--porcelain"]))
    refused = (
        "config outside the repository" => ("stub.jl", "../outside.toml", ["../outside.toml", "outside the repository"]),
        "script outside the repository" => ("sub/../../outside.toml", "stub_a.toml", ["sub/../../outside.toml", "outside the repository"]),
        "config not tracked" => ("stub.jl", "ignored/stub_c.toml", ["ignored/stub_c.toml", "not tracked"]),
    )
    @testset "$case" for (case, (script, config, named)) in refused
        message = try
            withenv(() -> Base.invokelatest(plan, batch_config([(script, config, 1)]), repository), TEST_GIT_ENV...)
            nothing
        catch caught
            caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
        end
        @test message !== nothing && all(name -> occursin(name, message), named)
    end
    # The same members, tracked and inside, are accepted.
    accepted = withenv(() -> Base.invokelatest(plan, batch_config([("stub.jl", "stub_a.toml", 1)]), repository), TEST_GIT_ENV...)
    @test [member.label for member in only(accepted).members] == ["stub_a-r1"]

    # A results root inside a linked worktree is refused unless RESULTS_ROOT is set.
    worktree = joinpath(parent, "worktree")
    test_git(repository, ["worktree", "add", "-q", "--detach", worktree])
    function root_check(root::AbstractString, checked::AbstractString, results_root::Union{AbstractString, Nothing})
        return withenv(() -> Base.invokelatest(check_root, root, checked), "RESULTS_ROOT" => results_root, TEST_GIT_ENV...)
    end
    inside = joinpath(worktree, "results")
    message = try
        root_check(inside, worktree, nothing)
        nothing
    catch caught
        caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
    end
    @test message !== nothing && occursin(inside, message) && occursin("RESULTS_ROOT", message)
    @test root_check(inside, worktree, inside) === nothing
    @test root_check(joinpath(parent, "results"), worktree, nothing) === nothing
    @test root_check(joinpath(repository, "results"), repository, nothing) === nothing
end

# A member that sleeps far longer than TD14's timeout and then exits, so that a timeout
# that is not applied fails the test instead of hanging it. Libc.systemsleep blocks in the
# C library, not on a libuv timer (a stub with `sleep(600)` was once seen not to return).
# Sleeps in a loop, so that only a signal ends it: a single sleep that a SIGTERM interrupts
# returns early on Linux, and the script would then exit 0 although it was killed.
const SLEEPER_SCRIPT = """
deadline = time() + 120
while time() < deadline
    Libc.systemsleep(1)
end
exit(0)
"""

@testset "TD14: a member that outlives the batch's member_timeout is killed, the batch fails and batch.toml is written; a bad timeout is refused [MPC plan W13, Sec. 2.13]" begin
    sandbox = launcher_sandbox()
    repository = launcher_repository(mktempdir())
    write(joinpath(repository, "sleeper.jl"), SLEEPER_SCRIPT)
    test_git(repository, ["add", "sleeper.jl"])
    test_git(repository, ["commit", "-q", "-m", "sleeper member"])
    # Test inputs: the timeout is far below the sleeper's 120 s and far above the start of
    # a stub that loads no package, also on a loaded machine.
    timeout = 30.0
    config = batch_config([("sleeper.jl", "stub_a.toml", 1), ("stub.jl", "stub_b.toml", 1)])
    config["member_timeout"] = timeout
    root = mktempdir()
    started = time()
    batch_directory = launch(sandbox, write_batch_config(config), repository, root)
    elapsed = time() - started
    @test elapsed < 300
    path = joinpath(batch_directory, "batch.toml")
    @test isfile(path)
    record = TOML.parsefile(path)
    @test get(record, "failed", nothing) === true
    members = Dict(member["label"] => member for member in get(record, "members", []))
    @test sort!(collect(keys(members))) == ["stub_a-r1", "stub_b-r1"]
    sleeper, stub = members["stub_a-r1"], members["stub_b-r1"]
    @test sleeper["timed_out"] === true
    @test sleeper["timeout_s"] == timeout
    @test sleeper["termsignal"] != 0 || sleeper["exitcode"] != 0
    @test stub["timed_out"] === false
    @test stub["exitcode"] == 0 && stub["termsignal"] == 0
    problems = get(record, "problems", String[])
    @test any(problem -> occursin("stub_a-r1", problem) && occursin("timed out", problem), problems)
    @test !any(problem -> occursin("stub_b-r1", problem), problems)

    plan = sandbox_global(sandbox, :batch_plan)
    @testset "member_timeout = $(repr(value)) refused" for value in (0.0, -1.0, Inf, "30", true)
        bad = deepcopy(config)
        bad["member_timeout"] = value
        message = try
            withenv(() -> Base.invokelatest(plan, bad, repository), TEST_GIT_ENV...)
            nothing
        catch caught
            caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
        end
        @test message !== nothing && occursin("member_timeout", message)
    end
end

@testset "TD12 (g): child_julia_cmd keeps the parent's -C and gives --startup-file=no once; member_command uses it [MPC plan Sec. 2.13]" begin
    sandbox = launcher_sandbox()
    child = sandbox_global(sandbox, :child_julia_cmd)
    @testset "parent $case" for (case, base) in (
            "with --startup-file=no" => `julia -C some-target -Jsys.so -g1 --startup-file=no`,
            "without --startup-file=no" => `julia -C some-target -Jsys.so -g1`,
        )
        exec = Base.invokelatest(child, base).exec
        @test exec[1:3] == ["julia", "-C", "some-target"]
        @test count(==("--startup-file=no"), exec) == 1
        @test count(==("-C"), exec) == 1
    end

    member = (; label = "stub_a-r1", script = "stub.jl", config = "stub_a.toml", julia_threads = 1, blas_threads = 1)
    command = Base.invokelatest(sandbox_global(sandbox, :member_command), member, mktempdir(), mktempdir(), "batch")
    @test command.exec[2:3] == ["-C", unsafe_string(Base.JLOptions().cpu_target)]
    @test count(==("--startup-file=no"), command.exec) == 1
end
