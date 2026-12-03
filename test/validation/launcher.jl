# Test PF18 of docs/plans/haghpanah2013-reproduction-a2b-performance.md: the launcher
# experiments/launch.jl (W8) on a temporary clone of HEAD, preparing the clone
# (`prepare = true`) and running both real smoke configs as members. Validation tier:
# it starts Julia processes that load the package. Self-contained, so that it also runs
# alone:
#
#     julia --project=test test/validation/launcher.jl
#
# Everything is written under mktempdir(); the batch config and member keys are those
# fixed by test/launcher.jl (PF13).
using CO2CaptureAdsorptionModels
using Test
using TOML

# Isolates the clone from the user's git configuration and from variables that point git
# at another repository, as in test/runs.jl.
const PF18_GIT_ENV = (
    "GIT_CONFIG_GLOBAL" => "/dev/null", "GIT_CONFIG_NOSYSTEM" => "1", "GIT_DIR" => nothing,
    "GIT_WORK_TREE" => nothing, "GIT_INDEX_FILE" => nothing, "GIT_OBJECT_DIRECTORY" => nothing,
    "GIT_ALTERNATE_OBJECT_DIRECTORIES" => nothing, "GIT_COMMON_DIR" => nothing,
)

"""
    pf18_git(repository::AbstractString, args::AbstractVector{<:AbstractString}) -> String

Standard output of `git -C repository args...` in the isolated environment, without the
trailing newline.
"""
function pf18_git(repository::AbstractString, args::AbstractVector{<:AbstractString})
    command = `git -C $repository -c user.name=test -c user.email=test@example.invalid -c commit.gpgsign=false $args`
    return withenv(() -> readchomp(command), PF18_GIT_ENV...)
end

"""
    pf18_clone() -> String

A clone of this repository's `HEAD` in a new temporary directory; return its path.
"""
function pf18_clone()
    clone = joinpath(mktempdir(), "clone")
    withenv(() -> run(`git clone --quiet --no-hardlinks $(pkgdir(CO2CaptureAdsorptionModels)) $clone`), PF18_GIT_ENV...)
    return clone
end

@testset "PF18: launcher prepares a clone of HEAD and runs both smoke configs [A2b W8, W3]" begin
    clone = pf18_clone()
    commit = pf18_git(clone, ["rev-parse", "HEAD"])
    members = [
        ("experiments/breakthrough.jl", "experiments/configs/breakthrough_smoke.toml"),
        ("experiments/cycle.jl", "experiments/configs/cycle_smoke.toml"),
    ]
    batch = Dict{String, Any}(
        "seed" => 1, "prepare" => true,
        "phases" => [
            Dict{String, Any}(
                "concurrency" => 2,
                "members" => [
                    Dict{String, Any}("script" => script, "config" => config, "replicates" => 1) for (script, config) in members
                ],
            ),
        ],
    )
    config = joinpath(mktempdir(), "batch.toml")
    open(io -> TOML.print(io, batch), config, "w")
    root = mktempdir()
    sandbox = Module(gensym(:launch))
    Base.include(sandbox, joinpath(clone, "experiments", "launch.jl"))
    # The include defines `main` in a world newer than this code's, so it is read in the
    # latest world (world age of global bindings, Julia 1.12), as test/sandbox.jl does.
    launch_main = Base.invokelatest(getfield, sandbox, :main)
    batch_directory = withenv("RESULTS_ROOT" => root, PF18_GIT_ENV...) do
        Base.invokelatest(launch_main, config; repository = clone, root)
    end

    record = TOML.parsefile(joinpath(batch_directory, "batch.toml"))
    @test get(record, "failed", nothing) === false
    recorded = get(record, "members", [])
    @test sort!([member["label"] for member in recorded]) == ["breakthrough_smoke-r1", "cycle_smoke-r1"]
    @testset "$(member["label"])" for member in recorded
        @test member["exitcode"] == 0
        @test member["termsignal"] == 0
        command = member["command"] isa AbstractVector ? join(member["command"], ' ') : member["command"]
        @test occursin("--startup-file=no", command)
        @test occursin("--project=$clone", command)
        @test occursin("--threads=1", command)
        for log in (member["stdout_log"], member["stderr_log"])
            @test isfile(isabspath(log) ? log : joinpath(batch_directory, log))
        end
        directory = member["run_directory"]
        @test isfile(joinpath(directory, "timing.csv"))
        provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
        @test provenance["commit"] == commit
        @test provenance["dirty"] === false
        @test haskey(provenance, "end_time")
        @test get(provenance, "run_label", nothing) == member["label"]
    end
    # Preparing the clone (Pkg.instantiate and Pkg.precompile) left its tree clean.
    @test pf18_git(clone, ["status", "--porcelain", "--untracked-files=normal"]) == ""
end
