# Test PF19 of docs/plans/haghpanah2013-reproduction-a2b-performance.md: the breakthrough
# smoke run through the launcher (W8) at three settings of `[execution]` (W7, decision
# 2), on a temporary clone of HEAD, with byte-identical output CSVs. Covers only the
# smoke size; benchmark K6 covers the largest. Validation tier: it starts Julia
# processes that load the package. Self-contained, so that it also runs alone:
#
#     julia --project=test test/validation/thread_invariance.jl
#
# Everything is written under mktempdir(); the batch config and member keys are those
# fixed by test/launcher.jl (PF13).
using CO2CaptureAdsorptionModels
using SHA
using Test
using TOML

# Isolates the clone from the user's git configuration and from variables that point git
# at another repository, as in test/runs.jl.
const PF19_GIT_ENV = (
    "GIT_CONFIG_GLOBAL" => "/dev/null", "GIT_CONFIG_NOSYSTEM" => "1", "GIT_DIR" => nothing,
    "GIT_WORK_TREE" => nothing, "GIT_INDEX_FILE" => nothing, "GIT_OBJECT_DIRECTORY" => nothing,
    "GIT_ALTERNATE_OBJECT_DIRECTORIES" => nothing, "GIT_COMMON_DIR" => nothing,
)

"""
    pf19_git(repository::AbstractString, args::AbstractVector{<:AbstractString}) -> String

Standard output of `git -C repository args...` in the isolated environment, without the
trailing newline.
"""
function pf19_git(repository::AbstractString, args::AbstractVector{<:AbstractString})
    command = `git -C $repository -c user.name=test -c user.email=test@example.invalid -c commit.gpgsign=false $args`
    return withenv(() -> readchomp(command), PF19_GIT_ENV...)
end

# (julia_threads, blas_threads) of plan PF19.
const PF19_SETTINGS = ((1, 1), (4, 1), (1, 10))

# The model outputs of the breakthrough run; timing.csv and the provenance differ by run.
const PF19_OUTPUTS = ("exit.csv", "final_profiles.csv")

@testset "PF19: breakthrough smoke outputs are byte-identical at (Julia, BLAS) threads (1, 1), (4, 1), (1, 10) [A2b W7; decision 2]" begin
    clone = joinpath(mktempdir(), "clone")
    withenv(() -> run(`git clone --quiet --no-hardlinks $(pkgdir(CO2CaptureAdsorptionModels)) $clone`), PF19_GIT_ENV...)
    smoke = TOML.parsefile(joinpath(clone, "experiments", "configs", "breakthrough_smoke.toml"))
    members = Dict{String, Any}[]
    for (julia_threads, blas_threads) in PF19_SETTINGS
        config = deepcopy(smoke)
        config["execution"] = Dict{String, Any}("julia_threads" => julia_threads, "blas_threads" => blas_threads)
        path = joinpath("experiments", "configs", "pf19_threads_$(julia_threads)_$(blas_threads).toml")
        open(io -> TOML.print(io, config), joinpath(clone, path), "w")
        push!(members, Dict{String, Any}("script" => "experiments/breakthrough.jl", "config" => path, "replicates" => 1))
    end
    # Committed in the clone, so that the launcher finds a clean tree.
    pf19_git(clone, ["add", "experiments/configs"])
    pf19_git(clone, ["commit", "-q", "-m", "PF19 thread settings"])
    batch = Dict{String, Any}(
        "seed" => 1, "prepare" => true,
        "phases" => [Dict{String, Any}("concurrency" => 1, "members" => members)],
    )
    config = joinpath(mktempdir(), "batch.toml")
    open(io -> TOML.print(io, batch), config, "w")
    root = mktempdir()
    sandbox = Module(gensym(:launch))
    Base.include(sandbox, joinpath(clone, "experiments", "launch.jl"))
    # The include defines `main` in a world newer than this code's, so it is read in the
    # latest world (world age of global bindings, Julia 1.12), as test/sandbox.jl does.
    launch_main = Base.invokelatest(getfield, sandbox, :main)
    batch_directory = withenv("RESULTS_ROOT" => root, PF19_GIT_ENV...) do
        Base.invokelatest(launch_main, config; repository = clone, root)
    end

    record = TOML.parsefile(joinpath(batch_directory, "batch.toml"))
    @test get(record, "failed", nothing) === false
    recorded = Dict(member["label"] => member for member in get(record, "members", []))
    labels = ["pf19_threads_$(j)_$(b)-r1" for (j, b) in PF19_SETTINGS]
    @test sort!(collect(keys(recorded))) == sort(labels)
    hashes = Dict{String, Vector{String}}()
    for label in labels
        member = get(recorded, label, nothing)
        @test member !== nothing && member["exitcode"] == 0
        member === nothing && continue
        directory = member["run_directory"]
        provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
        julia_threads, blas_threads = PF19_SETTINGS[findfirst(==(label), labels)]
        @test provenance["threads"] == julia_threads
        @test get(provenance, "blas_threads", nothing) == blas_threads
        hashes[label] = [bytes2hex(open(sha256, joinpath(directory, output))) for output in PF19_OUTPUTS]
    end
    # A difference is reported, not tolerated (plan PF19).
    @testset "$output" for (k, output) in enumerate(PF19_OUTPUTS)
        by_label = Dict(label => hashes[label][k] for label in keys(hashes))
        distinct = unique(collect(values(by_label)))
        length(distinct) == 1 || @info "PF19: SHA-256 of $output by thread setting" by_label
        @test length(by_label) == length(labels) && length(distinct) == 1
    end
end
