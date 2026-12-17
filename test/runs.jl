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

@isdefined(test_repository) || include("runs_helpers.jl")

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
