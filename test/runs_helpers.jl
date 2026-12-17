# Helpers of the run-directory and provenance tests (test/runs.jl): throwaway git
# repositories and configs, and the run started from them.
# Holds no test sets, so that a file run on its own, or in another process group of the
# fast tier, can load these helpers without running runs.jl's tests.
using CO2CaptureAdsorptionModels
using Dates

# Isolates the throwaway repositories from the user's git configuration (signing, hooks,
# default branch, core.abbrev) and from variables that point git at another repository,
# such as those a git hook sets, so the tests behave the same on every machine. The code
# under test runs in the same environment, through test_start_run.
const TEST_GIT_ENV = (
    "GIT_CONFIG_GLOBAL" => "/dev/null", "GIT_CONFIG_NOSYSTEM" => "1", "GIT_DIR" => nothing,
    "GIT_WORK_TREE" => nothing, "GIT_INDEX_FILE" => nothing, "GIT_OBJECT_DIRECTORY" => nothing,
    "GIT_ALTERNATE_OBJECT_DIRECTORIES" => nothing, "GIT_COMMON_DIR" => nothing,
)

"""
    test_git(repository::AbstractString, args::AbstractVector{<:AbstractString}) -> String

Run `git -C repository args...` with an isolated configuration and return its standard
output without the trailing newline.
"""
function test_git(repository::AbstractString, args::AbstractVector{<:AbstractString})
    command = `git -C $repository -c user.name=test -c user.email=test@example.invalid -c commit.gpgsign=false $args`
    return withenv(TEST_GIT_ENV...) do
        readchomp(pipeline(command; stderr = devnull))
    end
end

"""
    test_start_run(name::AbstractString, config::AbstractString; root, repository, start_time, departures, clock) -> Run

`start_run` with the same isolated git environment as `test_git`. Keywords:
`root::AbstractString`, `repository::AbstractString`, `start_time::Union{DateTime,
Nothing} = nothing`, `departures::AbstractVector = Departure[]` and
`clock::Union{Function, Nothing} = nothing`. `start_time` and `clock` are passed to
`start_run` only when given, so that its own defaults apply otherwise.
"""
function test_start_run(
        name::AbstractString, config::AbstractString;
        root::AbstractString, repository::AbstractString, start_time::Union{DateTime, Nothing} = nothing,
        departures::AbstractVector = Departure[], clock::Union{Function, Nothing} = nothing,
    )
    injected = merge(
        start_time === nothing ? NamedTuple() : (; start_time),
        clock === nothing ? NamedTuple() : (; clock),
    )
    return withenv(() -> start_run(name, config; root, repository, departures, injected...), TEST_GIT_ENV...)
end

"""
    test_repository(directory::AbstractString) -> String

Initialise a git repository in `directory` on branch `main` with one commit holding a
`Manifest.toml`, a tracked source file and a `.gitignore` that ignores `ignored/`.
Return `directory`.
"""
function test_repository(directory::AbstractString)
    test_git(directory, ["init", "-q", "-b", "main"])
    write(joinpath(directory, "Manifest.toml"), "# throwaway manifest for the provenance tests\n")
    write(joinpath(directory, "source.jl"), "x = 1\n")
    write(joinpath(directory, ".gitignore"), "ignored/\n")
    test_git(directory, ["add", "."])
    test_git(directory, ["commit", "-q", "-m", "initial"])
    return directory
end

"""
    test_config(directory::AbstractString; seed::Union{Integer, Nothing} = 42) -> String

Write a small config TOML into `directory`, with the given `seed` or none, and return
its path.
"""
function test_config(directory::AbstractString; seed::Union{Integer, Nothing} = 42)
    path = joinpath(directory, "config.toml")
    open(path, "w") do io
        println(io, "# test config")
        seed === nothing || println(io, "seed = ", seed)
        println(io, "name = \"smoke\"\nn_cells = 10")
    end
    return path
end

"""
    directory_contents(directory::AbstractString) -> Dict{String, Vector{UInt8}}

Every file under `directory`, keyed by its path relative to `directory`, with its bytes.
"""
function directory_contents(directory::AbstractString)
    contents = Dict{String, Vector{UInt8}}()
    for (path, _, names) in walkdir(directory), name in names
        file = joinpath(path, name)
        contents[relpath(file, directory)] = read(file)
    end
    return contents
end

const T0 = DateTime(2026, 12, 1, 9, 30, 0)

"""
    fresh_run(; seed::Union{Integer, Nothing} = 42, start_time::DateTime = T0) -> NamedTuple

A throwaway repository, a config and an empty results root, each in its own temporary
directory, and the run started from them.
"""
function fresh_run(; seed::Union{Integer, Nothing} = 42, start_time::DateTime = T0)
    repository = test_repository(mktempdir())
    config = test_config(mktempdir(); seed)
    root = mktempdir()
    run = test_start_run("x1_breakthrough", config; root, repository, start_time)
    return (; repository, config, root, run)
end
