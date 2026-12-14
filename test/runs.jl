# Tests R1-R18 of docs/plans/haghpanah2013-reproduction-a1-tests.md: run directories and
# provenance (.claude/rules/experiments.md). Everything is written under mktempdir();
# tests that need git build a throwaway repository there. The `departures` field of R7 and
# test R19 come from docs/plans/haghpanah2013-reproduction-a2-tests.md (decision 9). The
# millisecond stamp of R3 and the hardware and thread fields of R7 and R11 come from
# docs/plans/haghpanah2013-reproduction-a2b-performance.md (W1, W2; decision 1 (a)), and
# R6 (b) and R20 from its additions in answer to the review of PR #14 (Sec. 4).
using Dates
using SHA
using StableRNGs
using TOML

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

@testset "R1: results_root() honours RESULTS_ROOT; an empty root is refused [experiments rule]" begin
    directory = mktempdir()
    withenv("RESULTS_ROOT" => directory) do
        @test results_root() == directory
    end
    # An empty RESULTS_ROOT or root would silently put runs in the working directory.
    withenv("RESULTS_ROOT" => "") do
        @test_throws ArgumentError results_root()
    end
    repository = test_repository(mktempdir())
    config = test_config(mktempdir())
    working_directory = mktempdir()
    cd(working_directory) do
        @test_throws ArgumentError test_start_run("x1", config; root = "", repository, start_time = T0)
    end
    @test isempty(readdir(working_directory))
end

@testset "R2: results_root() defaults to results/ in the repository [experiments rule]" begin
    withenv("RESULTS_ROOT" => nothing) do
        @test results_root() == joinpath(ROOT, "results")
    end
end

@testset "R3: run directory is <name>_<UTC timestamp to the millisecond>_<short commit> [experiments rule; A2b W1]" begin
    (; repository, root, run) = fresh_run()
    short = test_git(repository, ["rev-parse", "--short", "HEAD"])
    expected = joinpath(root, "x1_breakthrough_20261201T093000.000Z_" * short)
    @test run.directory == expected
    @test isdir(expected)
end

@testset "R4: a second run into the same directory is refused, the first left intact [experiments rule]" begin
    (; repository, config, root, run) = fresh_run()
    before = directory_contents(run.directory)
    @test_throws ArgumentError test_start_run("x1_breakthrough", config; root, repository, start_time = T0)
    @test directory_contents(run.directory) == before
end

@testset "R5: write_output refuses to overwrite a file [experiments rule]" begin
    (; run) = fresh_run()
    path = write_output(run, "purity.csv", "0.9\n")
    @test read(path, String) == "0.9\n"
    @test_throws ArgumentError write_output(run, "purity.csv", "0.1\n")
    @test read(path, String) == "0.9\n"
    # The config copy and the provenance record are outputs too.
    @test_throws ArgumentError write_output(run, "config.toml", "seed = 1\n")
    @test_throws ArgumentError write_output(run, "../escape.csv", "1\n")
end

@testset "R6: the run stores a byte-identical copy of the config [experiments rule]" begin
    (; config, run) = fresh_run()
    @test read(joinpath(run.directory, "config.toml")) == read(config)
end

@testset "R6 (b): a config given as a symbolic link is copied as its bytes, a regular file [experiments rule; PR #14 review]" begin
    repository = test_repository(mktempdir())
    directory = mktempdir()
    config = test_config(directory)
    # A relative link, which a copied link would leave dangling in the run directory.
    link = joinpath(directory, "linked.toml")
    symlink("config.toml", link)
    @test islink(link)
    run = test_start_run("x1_breakthrough", link; root = mktempdir(), repository, start_time = T0)
    copied = joinpath(run.directory, "config.toml")
    @test !islink(copied) && isfile(copied)
    @test read(copied) == read(config)
end

# The hardware and thread fields of A2b W2 that do not come from an environment variable;
# those that do are absent when the variable is unset (PF2).
const PROVENANCE_FIELDS = (
    "commit", "dirty", "on_origin_main", "manifest_sha256", "julia_version", "threads",
    "hostname", "seed", "start_time", "end_time", "departures",
    "cpu_model", "cpu_name", "cpu_threads", "effective_cpu_threads", "total_memory_bytes", "machine",
    "interactive_threads", "gc_threads", "blas_threads", "blas_config", "maxrss_bytes",
    "julia_jit_cpu_target",
)

@testset "R7: every provenance field is present and non-empty [experiments rule; A2b W2]" begin
    (; run) = fresh_run()
    finish_run(run)
    record = TOML.parsefile(joinpath(run.directory, "provenance.toml"))
    @testset "$field" for field in PROVENANCE_FIELDS
        @test haskey(record, field)
        @test !(get(record, field, "") isa AbstractString && isempty(record[field]))
    end
    # A run is finished once.
    @test_throws ArgumentError finish_run(run)
end

@testset "R8: manifest hash is SHA-256 of Manifest.toml [closed form]" begin
    (; repository, run) = fresh_run()
    record = TOML.parsefile(joinpath(run.directory, "provenance.toml"))
    @test record["manifest_sha256"] == bytes2hex(open(sha256, joinpath(repository, "Manifest.toml")))
    # Without a manifest there is nothing to record, and the run is refused.
    repository = test_repository(mktempdir())
    rm(joinpath(repository, "Manifest.toml"))
    test_git(repository, ["commit", "-q", "-am", "drop manifest"])
    @test_throws ArgumentError test_start_run("x1", test_config(mktempdir()); root = mktempdir(), repository, start_time = T0)
end

@testset "R9: dirty flag, counting new unignored files as dirty [experiments rule; DM 2026-12-01]" begin
    repository = test_repository(mktempdir())
    config = test_config(mktempdir())
    root = mktempdir()
    dirty(time::DateTime) = TOML.parsefile(
        joinpath(test_start_run("x1", config; root, repository, start_time = time).directory, "provenance.toml"),
    )["dirty"]
    @test dirty(T0) === false
    write(joinpath(repository, "source.jl"), "x = 2\n")
    @test dirty(T0 + Second(1)) === true
    test_git(repository, ["checkout", "-q", "--", "source.jl"])
    write(joinpath(repository, "new_source.jl"), "y = 1\n")
    @test dirty(T0 + Second(2)) === true
    rm(joinpath(repository, "new_source.jl"))
    mkdir(joinpath(repository, "ignored"))
    write(joinpath(repository, "ignored", "scratch.txt"), "not part of the code\n")
    @test dirty(T0 + Second(3)) === false
end

@testset "R10: commit is git rev-parse HEAD [closed form]" begin
    (; repository, run) = fresh_run()
    record = TOML.parsefile(joinpath(run.directory, "provenance.toml"))
    @test record["commit"] == test_git(repository, ["rev-parse", "HEAD"])
end

@testset "R11: Julia version and thread counts of the running process [closed form; A2b W2]" begin
    (; run) = fresh_run()
    record = TOML.parsefile(joinpath(run.directory, "provenance.toml"))
    @test record["julia_version"] == string(VERSION)
    @test record["threads"] == Threads.nthreads()
    @test get(record, "interactive_threads", nothing) == Threads.nthreads(:interactive)
    @test get(record, "gc_threads", nothing) == Threads.ngcthreads()
    @test record["hostname"] == gethostname()
end

@testset "R12: start and end times are UTC ISO 8601, end not before start [experiments rule]" begin
    (; repository, config) = fresh_run()
    run = test_start_run("x1", config; root = mktempdir(), repository)
    finish_run(run)
    record = TOML.parsefile(joinpath(run.directory, "provenance.toml"))
    format = dateformat"yyyy-mm-ddTHH:MM:SS.sssZ"
    start, finish = DateTime(record["start_time"], format), DateTime(record["end_time"], format)
    @test finish >= start
    # Within a minute of this process's clock in UTC, so local time would be caught
    # anywhere but on a UTC machine.
    @test abs(now(UTC) - start) < Minute(1)
    # An injected start time is recorded as given, and an end before it is refused.
    (; run) = fresh_run()
    @test TOML.parsefile(joinpath(run.directory, "provenance.toml"))["start_time"] == "2026-12-01T09:30:00.000Z"
    @test_throws ArgumentError finish_run(run; end_time = T0 - Second(1))
end

@testset "R13: seed in the record equals the config's seed [experiments rule]" begin
    (; run) = fresh_run(; seed = 20261201)
    @test TOML.parsefile(joinpath(run.directory, "provenance.toml"))["seed"] == 20261201
    @test run.seed == 20261201
end

@testset "R14: a config without seed is refused, naming the key [experiments rule]" begin
    root = mktempdir()
    caught_error = try
        test_start_run("x1", test_config(mktempdir(); seed = nothing); root, repository = test_repository(mktempdir()), start_time = T0)
        nothing
    catch caught
        caught
    end
    @test caught_error isa ArgumentError
    @test caught_error !== nothing && occursin("seed", sprint(showerror, caught_error))
    @test isempty(readdir(root))
end

@testset "R15: run_rng is StableRNG(seed), reproducible across calls [experiments rule]" begin
    config = Dict{String, Any}("seed" => 7)
    @test rand(run_rng(config), 10) == rand(run_rng(config), 10)
    @test rand(run_rng(config), 10) == rand(StableRNG(7), 10)
    @test rand(run_rng(config), 10) != rand(run_rng(Dict{String, Any}("seed" => 8)), 10)
    @test_throws ArgumentError run_rng(Dict{String, Any}("seed" => 1.5))
end

@testset "R16: no run without a recordable commit [experiments rule]" begin
    config = test_config(mktempdir())
    root = mktempdir()
    not_a_repository = mktempdir()
    write(joinpath(not_a_repository, "Manifest.toml"), "\n")
    repository = test_repository(mktempdir())
    no_git = mktempdir()
    for (case, start) in (
            "not a repository" => () -> test_start_run("x1", config; root, repository = not_a_repository, start_time = T0),
            "git not on the PATH" => () -> withenv(() -> test_start_run("x1", config; root, repository, start_time = T0), "PATH" => no_git),
        )
        caught_error = try
            start()
            nothing
        catch caught
            caught
        end
        @test caught_error isa ErrorException
        @test caught_error !== nothing && occursin("cannot record the git commit", sprint(showerror, caught_error))
    end
    @test isempty(readdir(root))
end

@testset "R17: results_root and reference_check are type-stable [julia-code rule]" begin
    withenv("RESULTS_ROOT" => mktempdir()) do
        @inferred results_root()
    end
    withenv("RESULTS_ROOT" => nothing) do
        @inferred results_root()
    end
    # reference_check is covered in reference_loader.jl.
end

@testset "R18: on_origin_main follows the last fetch of origin/main [DM 2026-12-01]" begin
    on_origin_main(repository::AbstractString, time::DateTime) = TOML.parsefile(
        joinpath(test_start_run("x1", test_config(mktempdir()); root = mktempdir(), repository, start_time = time).directory, "provenance.toml"),
    )["on_origin_main"]
    repository = test_repository(mktempdir())
    @test on_origin_main(repository, T0) === false
    remote = mktempdir()
    test_git(remote, ["init", "-q", "--bare", "-b", "main"])
    test_git(repository, ["remote", "add", "origin", remote])
    test_git(repository, ["push", "-q", "origin", "main"])
    @test on_origin_main(repository, T0) === true
    write(joinpath(repository, "source.jl"), "x = 3\n")
    test_git(repository, ["commit", "-q", "-am", "not pushed"])
    @test on_origin_main(repository, T0) === false
end

@testset "R19: start_run records the departures list [decision 9]" begin
    p = haghpanah2013_parameters()
    _, departures = apply_departures(p, [(:ldf, :D_m) => 2.0, (:ldf, :r_p) => 0.5])
    @test length(departures) == 2
    repository = test_repository(mktempdir())
    run = test_start_run("x1", test_config(mktempdir()); root = mktempdir(), repository, start_time = T0, departures)
    finish_run(run)
    record = TOML.parsefile(joinpath(run.directory, "provenance.toml"))
    # One [[departures]] table per change, in order, and kept by finish_run.
    @test record["departures"] == [
        Dict("input" => "ldf.D_m", "spec_value" => p.ldf.D_m, "factor" => 2.0),
        Dict("input" => "ldf.r_p", "spec_value" => p.ldf.r_p, "factor" => 0.5),
    ]
    @test occursin("[[departures]]", read(joinpath(run.directory, "provenance.toml"), String))
    # Without departures the field is an empty array.
    (; run) = fresh_run()
    @test TOML.parsefile(joinpath(run.directory, "provenance.toml"))["departures"] == []
end

@testset "PI38 (c): a component departure is recorded as group.field.component, a scalar one as before [decision 9; docs/plans/mpc-interface-and-training-data.md question 9]" begin
    p = haghpanah2013_parameters()
    _, departures = apply_departures(p, [(:isotherm, :b_0, :CO2) => 1.1, (:ldf, :D_m) => 2.0, (:isotherm, :q_sd, :CO2) => 0.9])
    repository = test_repository(mktempdir())
    run = test_start_run("x1", test_config(mktempdir()); root = mktempdir(), repository, start_time = T0, departures)
    finish_run(run)
    record = TOML.parsefile(joinpath(run.directory, "provenance.toml"))
    @test record["departures"] == [
        Dict("input" => "isotherm.b_0.CO2", "spec_value" => p.isotherm.b_0[1], "factor" => 1.1),
        Dict("input" => "ldf.D_m", "spec_value" => p.ldf.D_m, "factor" => 2.0),
        Dict("input" => "isotherm.q_sd.CO2", "spec_value" => p.isotherm.q_sd[1], "factor" => 0.9),
    ]
end

@testset "R20: provenance.toml is replaced whole through a temporary file, which is never left behind [experiments rule; PR #14 review]" begin
    (; run) = fresh_run()
    path = joinpath(run.directory, "provenance.toml")
    started = TOML.parsefile(path)
    files = sort(readdir(run.directory))
    inode = stat(path).inode
    finish_run(run)
    # A new file renamed over the record, not the record rewritten in place.
    @test stat(path).inode != inode
    @test sort(readdir(run.directory)) == files
    finished = TOML.parsefile(path)
    @test all(key -> finished[key] == started[key], keys(started))
    @test sort!(collect(setdiff(keys(finished), keys(started)))) == ["end_time", "maxrss_bytes"]
    # A write that fails partway (a value TOML cannot print, after one it can) leaves the
    # record as it was and no temporary file.
    before = read(path)
    @test_throws ErrorException CO2CaptureAdsorptionModels.write_provenance(path, Dict{String, Any}("a" => 1, "z" => sin))
    @test read(path) == before
    @test sort(readdir(run.directory)) == files
end
