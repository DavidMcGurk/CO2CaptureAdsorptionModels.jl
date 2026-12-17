# Helpers of the launcher tests (test/launcher.jl): the launcher's sandbox, stub members
# and their repository, and batch configs.
# Holds no test sets, so that a file run on its own, or in another process group of the
# fast tier, can load these helpers without running launcher.jl's tests.
using CO2CaptureAdsorptionModels
using TOML

@isdefined(test_repository) || include("runs_helpers.jl")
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
