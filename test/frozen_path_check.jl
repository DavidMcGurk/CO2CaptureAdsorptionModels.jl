# Tests of tools/frozen_path_check.jl (docs/plans/mpc-interface-and-training-data.md, W22;
# tests PI37 (b) and PI38 (c)/(f) are the tool's own runs, outside the test tiers): the
# comparison of two run directories and what it excludes as times and provenance, the
# list of smoke runs taken from two commits' files, the parameter records of a configs
# directory, the command of a smoke run, the command line, and the exit status of the
# whole check. Nothing is simulated and no commit of this repository is unpacked. The run
# directories are made under mktempdir() by `start_run` and `finish_run` themselves, in
# two throwaway repositories, so that the excluded provenance is what src/runs.jl writes.
# The whole check runs on a throwaway repository under mktempdir() whose experiment
# scripts are stubs that write a run directory (`stub_repository`).
#
# Expected values: the verdicts follow from how each pair of directories or commits is
# built here (same bytes, one byte changed, one field changed, a file added, a script that
# exits with an error); the parameter record is checked against `haghpanah2013_parameters()`
# times the factor and against `table6_operating`, computed here.
using CO2CaptureAdsorptionModels
using Dates
using TOML

@isdefined(test_repository) || include("runs_helpers.jl")
@isdefined(call_sandbox) || include("sandbox.jl")

"""
    frozen_path_tool() -> Module

A fresh module with `tools/frozen_path_check.jl` included.
"""
function frozen_path_tool()
    sandbox = Module(gensym(:frozen_path_check))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "frozen_path_check.jl"))
    return sandbox
end

"""
    frozen_timing_row(index::Integer, wall::Real, ministeps::Integer) -> String

A line of `timing.csv` in the columns of `TIMING_HEADER` (experiments/common/haghpanah2013.jl):
every time, byte count and memory column derived from `wall`, with `ministeps` ministeps
and 4 report steps.
"""
function frozen_timing_row(index::Integer, wall::Real, ministeps::Integer)
    return "$index,$wall,$(wall / 2),0.0,$(wall / 10),$(round(Int, 1.0e6 * wall)),$ministeps,4,$(round(Int, 1.0e8 * wall))\n"
end

"""
    fabricated_run(; wall, start_time, departures, exit_row, ministeps, extra, seed) -> String

A finished run directory in a new throwaway repository and results root under
`mktempdir()`, written by `start_run`, `write_output` and `finish_run`: `config.toml`,
`provenance.toml`, `load_timing.toml`, `timing.csv`, the data files `exit.csv` and
`performance.csv`, and `extra` if named. Keywords: `wall::Real = 1.5` (s, sets every
time field), `start_time::DateTime`, `departures::AbstractVector = Departure[]`,
`exit_row::AbstractString = "2.0,0.15"`, `ministeps::Integer = 40`,
`extra::Union{AbstractString, Nothing} = nothing`, `seed::Integer = 42`. Return its path.
"""
function fabricated_run(;
        wall::Real = 1.5, start_time::DateTime = DateTime(2026, 12, 9, 10, 0, 0),
        departures::AbstractVector = Departure[], exit_row::AbstractString = "2.0,0.15", ministeps::Integer = 40,
        extra::Union{AbstractString, Nothing} = nothing, seed::Integer = 42,
    )
    repository = test_repository(mktempdir())
    # A second commit whose content depends on the arguments, so that two runs with
    # different times also record different commits, whatever git's clock.
    write(joinpath(repository, "source.jl"), "x = $(repr(wall)) # $(start_time)\n")
    test_git(repository, ["commit", "-q", "-a", "-m", "second"])
    run = test_start_run(
        "cycle", test_config(mktempdir(); seed); root = mktempdir(), repository, start_time, departures,
    )
    write_output(run, "load_timing.toml", "built = $(wall + 3)\nloaded = $(wall + 2)\nscript_start = $wall\n")
    header = "index,wall_s,compile_s,recompile_s,gc_s,bytes,ministeps,report_steps,maxrss_bytes\n"
    write_output(run, "timing.csv", header * frozen_timing_row(1, wall, ministeps) * frozen_timing_row(2, 2wall, ministeps))
    write_output(run, "exit.csv", "t_s,y_CO2\n1.0,0.0\n$exit_row\n")
    write_output(run, "performance.csv", "cycle,purity\n1,0.9012345678901234\n")
    extra === nothing || write_output(run, extra, "extra\n")
    finish_run(run; end_time = start_time + Second(round(Int, 60wall)))
    return run.directory
end

"""
    write_file(root::AbstractString, path::AbstractString, content::AbstractString) -> String

Write `content` to `root`/`path`, making its directory; return the full path.
"""
function write_file(root::AbstractString, path::AbstractString, content::AbstractString)
    full = joinpath(root, path)
    mkpath(dirname(full))
    write(full, content)
    return full
end

"""
    stub_script(purity::AbstractString; exitcode::Integer = 0) -> String

The source of a stub experiment script for the throwaway repository of `stub_repository`:
exits with `exitcode` if that is not 0; otherwise writes one run directory under
`RESULTS_ROOT` with the config, a `provenance.toml` and a `timing.csv` that differ from
run to run in the excluded keys and columns only, and a `performance.csv` holding `purity`.
"""
function stub_script(purity::AbstractString; exitcode::Integer = 0)
    return """
    $(exitcode == 0 ? "" : "exit($exitcode)")
    directory = joinpath(ENV["RESULTS_ROOT"], "run_\$(time_ns())")
    mkpath(directory)
    cp(ARGS[1], joinpath(directory, "config.toml"))
    write(joinpath(directory, "provenance.toml"), "commit = \\"\$(time_ns())\\"\\nseed = 1\\ndepartures = []\\n")
    header = "index,wall_s,compile_s,recompile_s,gc_s,bytes,ministeps,report_steps,maxrss_bytes\\n"
    write(joinpath(directory, "timing.csv"), header * "1,\$(time()),0,0,0,5,40,4,\$(Sys.maxrss())\\n")
    write(joinpath(directory, "performance.csv"), "cycle,purity\\n1,$purity\\n")
    """
end

# experiments/common/haghpanah2013.jl of the throwaway repository: the four names
# `parameter_record` uses, without the package. A [case] with `bad` set has no parameters.
const STUB_COMMON = """
module CCAM
apply_departures(p::Any, departures::Any) = (p, departures)
departure_tables(departures::Any) = [Dict{String, Any}("input" => first(d), "factor" => last(d)) for d in departures]
end
struct StubParameters
    a::Float64
    b::Float64
end
case_parameters(config::AbstractDict) =
    haskey(config["case"], "bad") ? error("bad case") : StubParameters(1.0, get(config["case"], "b", 2.0))
config_departures(config::AbstractDict) = sort!([k => v for (k, v) in get(config, "departures", Dict{String, Any}())])
"""

"""
    stub_repository() -> NamedTuple{(:repository, :base), Tuple{String, String}}

A throwaway git repository under `mktempdir()` with the layout the tool unpacks: an
empty project, the stub experiments/common/haghpanah2013.jl, the stub scripts cycle,
css_cycle and breakthrough, one smoke config with `[case]` for each, and a config without
`[case]`. Returns its path and the hash of the commit `base` that holds this.
"""
function stub_repository()
    repository = test_repository(mktempdir())
    write_file(repository, "Project.toml", "[deps]\n")
    write_file(repository, "experiments/common/haghpanah2013.jl", STUB_COMMON)
    for script in ("cycle", "css_cycle", "breakthrough")
        write_file(repository, "experiments/$script.jl", stub_script("0.91"))
        write_file(repository, "experiments/configs/$(script)_smoke.toml", "seed = 1\n[case]\nb = 2.0\n")
    end
    write_file(repository, "experiments/configs/report.toml", "runs = []\n")
    test_git(repository, ["add", "--all"])
    test_git(repository, ["commit", "-q", "-m", "stub tree"])
    return (; repository, base = test_git(repository, ["rev-parse", "HEAD"]))
end

"""
    stub_variant(change::Function, stub::NamedTuple) -> String

A commit on top of `stub.base` that holds what `change(repository)` did to the working
tree of the stub repository; the hash of that commit. `HEAD` is left detached on it.
"""
function stub_variant(change::Function, stub::NamedTuple)
    test_git(stub.repository, ["checkout", "-q", "--detach", stub.base])
    change(stub.repository)
    test_git(stub.repository, ["add", "--all"])
    test_git(stub.repository, ["commit", "-q", "-m", "variant"])
    return test_git(stub.repository, ["rev-parse", "HEAD"])
end

"""
    stub_check(tool::Module, stub::NamedTuple, a::AbstractString, b::AbstractString; strict::Bool = false, dry_run::Bool = false) -> Tuple{Int, String}

The tool's `check` of the commits `a` and `b` of the stub repository, in the isolated
git environment of `test_git`: its exit status and its report.
"""
function stub_check(tool::Module, stub::NamedTuple, a::AbstractString, b::AbstractString; strict::Bool = false, dry_run::Bool = false)
    io = IOBuffer()
    options = (; dry_run, strict, keep = false, a = String(a), b = String(b))
    status = withenv(() -> call_sandbox(tool, :check, io, stub.repository, options), TEST_GIT_ENV...)
    return status, String(take!(io))
end

@testset "Frozen-path check: comparison of run directories, exclusions and plan [mpc plan W22, PI37 (b), PI38 (c)]" begin
    tool = frozen_path_tool()
    compare(a::AbstractString, b::AbstractString) = call_sandbox(tool, :compare_directories, a, b)
    differs(comparison::NamedTuple; strict::Bool = false) =
        Base.invokelatest(sandbox_global(tool, :comparison_differs), comparison; strict)
    all_files = ["config.toml", "exit.csv", "load_timing.toml", "performance.csv", "provenance.toml", "timing.csv"]
    reference = fabricated_run()

    @testset "identical directories pass" begin
        copy = joinpath(mktempdir(), "copy")
        cp(reference, copy)
        comparison = compare(reference, copy)
        @test comparison.identical == all_files
        @test isempty(comparison.different) && isempty(comparison.only_a) && isempty(comparison.only_b)
        @test !differs(comparison) && !differs(comparison; strict = true)
    end

    @testset "a difference only in times and provenance passes, and the exclusions are listed" begin
        other = fabricated_run(; wall = 2.75, start_time = DateTime(2026, 12, 10, 23, 59, 58))
        # The two runs do differ in the files that hold times and provenance.
        for file in ("provenance.toml", "load_timing.toml", "timing.csv")
            @test read(joinpath(reference, file)) != read(joinpath(other, file))
        end
        records = [TOML.parsefile(joinpath(run, "provenance.toml")) for run in (reference, other)]
        for key in ("commit", "start_time", "end_time")
            @test records[1][key] != records[2][key]
        end
        comparison = compare(reference, other)
        @test comparison.identical == all_files
        @test !differs(comparison; strict = true)
        excluded = Dict(comparison.excluded)
        @test sort!(collect(keys(excluded))) == ["load_timing.toml", "provenance.toml", "timing.csv"]
        @test excluded["load_timing.toml"] == ["key built", "key loaded", "key script_start"]
        @test excluded["timing.csv"] ==
            ["column wall_s", "column compile_s", "column recompile_s", "column gc_s", "column bytes", "column maxrss_bytes"]
        # Every provenance key start_run and finish_run wrote is either compared or listed.
        compared = ["key $key" for key in sandbox_global(tool, :PROVENANCE_COMPARED)]
        @test sort!([excluded["provenance.toml"]; ["key departures", "key seed"]]) == sort!(["key $key" for key in keys(records[1])])
        @test issubset(["key departures", "key seed"], compared)
        @test issubset(["key commit", "key hostname", "key start_time", "key end_time", "key manifest_sha256", "key maxrss_bytes"], excluded["provenance.toml"])
    end

    @testset "one differing byte in a data file fails and names the file" begin
        other = fabricated_run(; exit_row = "2.0,0.16")
        comparison = compare(reference, other)
        @test first.(comparison.different) == ["exit.csv"]
        @test occursin("line 3", only(comparison.different)[2])
        @test comparison.identical == setdiff(all_files, ["exit.csv"])
        @test differs(comparison)
        report = sprint(io -> call_sandbox(tool, :print_comparison, io, "run", comparison))
        @test occursin("DIFFERENT  exit.csv", report)
    end

    @testset "a compared column of timing.csv and a compared provenance key are not excluded" begin
        comparison = compare(reference, fabricated_run(; ministeps = 41))
        @test first.(comparison.different) == ["timing.csv"]
        comparison = compare(reference, fabricated_run(; seed = 43))
        @test first.(comparison.different) == ["config.toml", "provenance.toml"]
    end

    @testset "a changed departures record fails [PI38 (c)]" begin
        base = fabricated_run(; departures = [Departure((:column, :D_m), 1.0e-5, 2.0)])
        same = fabricated_run(; wall = 3.0, departures = [Departure((:column, :D_m), 1.0e-5, 2.0)])
        @test isempty(compare(base, same).different)
        for changed in (
                [Departure((:column, :D_m), 1.0e-5, 2.0000000000000004)], [Departure((:column, :D_m), 1.1e-5, 2.0)],
                [Departure((:ldf, :D_m), 1.0e-5, 2.0)], Departure[],
            )
            comparison = compare(base, fabricated_run(; departures = changed))
            @test first.(comparison.different) == ["provenance.toml"]
            @test differs(comparison)
        end
    end

    @testset "a file present on one side only is reported, and fails only when strict" begin
        other = fabricated_run(; extra = "new_output.csv")
        comparison = compare(reference, other)
        @test comparison.only_a == String[] && comparison.only_b == ["new_output.csv"]
        @test comparison.identical == all_files
        @test !differs(comparison) && differs(comparison; strict = true)
        @test compare(other, reference).only_a == ["new_output.csv"]
        report = sprint(io -> call_sandbox(tool, :print_comparison, io, "run", comparison))
        @test occursin("ONLY AT B  new_output.csv", report)
    end

    @testset "a time file that cannot be read as expected is compared whole" begin
        a, b = mktempdir(), mktempdir()
        write(joinpath(a, "timing.csv"), "index,wall_s\n1,2.0\n2\n")
        write(joinpath(b, "timing.csv"), "index,wall_s\n1,3.0\n2\n")
        write(joinpath(a, "provenance.toml"), "seed = 1\nstart_time = \n")
        write(joinpath(b, "provenance.toml"), "seed = 1\nstart_time =  \n")
        @test first.(compare(a, b).different) == ["provenance.toml", "timing.csv"]
    end

    @testset "first difference: offset, line and lengths" begin
        first_difference(a::AbstractString, b::AbstractString) =
            call_sandbox(tool, :first_difference, Vector{UInt8}(a), Vector{UInt8}(b))
        @test first_difference("ab\ncd\n", "ab\ncd\n") === nothing
        @test first_difference("ab\ncd\n", "ab\ncx\n") == "first difference at byte 5 (line 2); 6 and 6 bytes compared"
        @test first_difference("ab\n", "ab\ncd\n") == "first difference at byte 4 (line 2); 3 and 6 bytes compared"
    end

    @testset "smoke runs: configs present at both commits; the rest listed" begin
        files_a = [
            "experiments/cycle.jl", "experiments/css_cycle.jl", "experiments/breakthrough.jl", "experiments/css_cost_probe.jl",
            "experiments/configs/cycle_smoke.toml", "experiments/configs/cycle.toml", "experiments/configs/css_cycle_smoke.toml",
            "experiments/configs/breakthrough_smoke.toml", "experiments/configs/breakthrough_chunked_smoke.toml",
            "experiments/configs/css_cost_probe_smoke.toml", "experiments/configs/x1/cycle_smoke.toml",
        ]
        files_b = [
            setdiff(files_a, ["experiments/configs/breakthrough_chunked_smoke.toml"]);
            ["experiments/mpc_training.jl", "experiments/configs/mpc_training_smoke.toml", "experiments/configs/cycle_long_smoke.toml"]
        ]
        plan = call_sandbox(tool, :smoke_plan, files_a, files_b)
        @test [(entry.script, entry.config) for entry in plan.runs] == [
            ("experiments/cycle.jl", "experiments/configs/cycle_smoke.toml"),
            ("experiments/css_cycle.jl", "experiments/configs/css_cycle_smoke.toml"),
            ("experiments/breakthrough.jl", "experiments/configs/breakthrough_smoke.toml"),
        ]
        @test plan.only_a == ["experiments/configs/breakthrough_chunked_smoke.toml"]
        @test plan.only_b ==
            ["experiments/configs/cycle_long_smoke.toml", "experiments/mpc_training.jl", "experiments/configs/mpc_training_smoke.toml"]
        @test isempty(plan.absent)
        @test call_sandbox(tool, :smoke_plan, files_a, files_a).absent == ["experiments/mpc_training.jl"]
        both = call_sandbox(tool, :smoke_plan, files_b, files_b)
        @test ("experiments/mpc_training.jl", "experiments/configs/mpc_training_smoke.toml") in
            [(entry.script, entry.config) for entry in both.runs]
        @test isempty(both.only_a) && isempty(both.only_b) && isempty(both.absent)
    end

    @testset "the committed smoke configs of the four scripts are found in this tree" begin
        root = pkgdir(CO2CaptureAdsorptionModels)
        files = [
            ["experiments/configs/$name" for name in readdir(joinpath(root, "experiments", "configs"))];
            ["experiments/$name" for name in readdir(joinpath(root, "experiments")) if endswith(name, ".jl")]
        ]
        found = reduce(vcat, [call_sandbox(tool, :smoke_configs, files, script) for script in sandbox_global(tool, :SCRIPTS)])
        @test issubset(
            ["breakthrough_chunked_smoke.toml", "breakthrough_smoke.toml", "css_cycle_smoke.toml", "cycle_smoke.toml"],
            basename.(found),
        )
        # No smoke config of another script is taken for one of the four.
        @test all(name -> any(script -> startswith(name, script * "_"), sandbox_global(tool, :SCRIPTS)), basename.(found))
        @test !("css_cost_probe_smoke.toml" in basename.(found))
        # A smoke config of a script whose name extends another's goes to the longer one
        # (experiments/mpc_training_report.jl's config is not mpc_training.jl's).
        @test !("mpc_training_report_smoke.toml" in basename.(found))
        synthetic = [
            "experiments/mpc_training.jl", "experiments/mpc_training_report.jl", "experiments/configs/mpc_training_smoke.toml",
            "experiments/configs/mpc_training_mismatch_smoke.toml", "experiments/configs/mpc_training_report_smoke.toml",
        ]
        @test call_sandbox(tool, :smoke_configs, synthetic, "mpc_training") ==
            ["experiments/configs/mpc_training_mismatch_smoke.toml", "experiments/configs/mpc_training_smoke.toml"]
        @test call_sandbox(tool, :smoke_configs, synthetic, "mpc_training_report") == ["experiments/configs/mpc_training_report_smoke.toml"]
    end

    @testset "parameter record of a config: parameters after departures and the provenance record [PI38 (c)]" begin
        common = Module(gensym(:common))
        Base.include(common, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "common", "haghpanah2013.jl"))
        case = Dict{String, Any}("spec" => "haghpanah2013", "parameter_set" => "base")
        record(departures::AbstractDict) = call_sandbox(
            tool, :parameter_record, common, Dict{String, Any}("seed" => 1, "case" => case, "departures" => departures),
        )
        p = haghpanah2013_parameters()
        plain = record(Dict{String, Any}())
        @test startswith(plain, "type = $(typeof(p))\n")
        @test occursin("\nparameters.column.D_m = $(repr(p.column.D_m))\n", plain)
        @test endswith(plain, "\ndepartures = []\n")
        # One line per scalar field of every group, so no parameter is left out.
        fields = sum(group -> fieldcount(typeof(getfield(p, group))), fieldnames(typeof(p)))
        @test count(startswith("parameters."), split(plain, '\n')) == fields
        changed = record(Dict{String, Any}("column" => Dict{String, Any}("D_m" => 2.0)))
        @test occursin("\nparameters.column.D_m = $(repr(2.0 * p.column.D_m))\n", changed)
        parsed = TOML.parse(split(changed, "\n\n"; limit = 2)[2])
        @test parsed == Dict("departures" => [Dict("input" => "column.D_m", "spec_value" => p.column.D_m, "factor" => 2.0)])
        # A [case] reference_file (x2b, x2c, x2d configs) does not change the record.
        with_reference = call_sandbox(
            tool, :parameter_record, common,
            Dict{String, Any}("seed" => 1, "case" => merge(case, Dict("reference_file" => "x.toml")), "departures" => Dict{String, Any}()),
        )
        @test with_reference == plain
        # The parameter lines, which end at the blank line before the record, differ in the
        # changed field only.
        parameter_part(text::AbstractString) = split(split(text, "\n\n"; limit = 2)[1], '\n')
        @test length(parameter_part(plain)) == length(parameter_part(changed)) == fields + 1
        @test count(((a, b),) -> a != b, zip(parameter_part(plain), parameter_part(changed))) == 1
    end

    @testset "unpacking a commit: its files, a commit of its own, and the source repository only read" begin
        source = test_repository(mktempdir())
        commit = test_git(source, ["rev-parse", "HEAD"])
        write(joinpath(source, "source.jl"), "x = 2\n")
        test_git(source, ["commit", "-q", "-a", "-m", "second"])
        head = test_git(source, ["rev-parse", "HEAD"])
        tree = withenv(TEST_GIT_ENV...) do
            call_sandbox(tool, :unpack_commit, source, commit, joinpath(mktempdir(), "tree"))
        end
        # The first commit's file, not the working tree's.
        @test read(joinpath(tree, "source.jl"), String) == "x = 1\n"
        @test read(joinpath(tree, "Manifest.toml")) == read(joinpath(source, "Manifest.toml"))
        @test length(test_git(tree, ["rev-parse", "--verify", "HEAD"])) == 40
        @test isempty(test_git(tree, ["status", "--porcelain", "--untracked-files=normal"]))
        @test test_git(source, ["rev-parse", "HEAD"]) == head
        @test isempty(test_git(source, ["status", "--porcelain", "--untracked-files=normal"]))
        @test length(split(test_git(source, ["worktree", "list"]), '\n')) == 1
    end

    @testset "unpacking with GIT_DIR, GIT_WORK_TREE and GIT_INDEX_FILE naming the source: the source is not written" begin
        source = test_repository(mktempdir())
        commit = test_git(source, ["rev-parse", "HEAD"])
        write(joinpath(source, "source.jl"), "x = 2\n")
        test_git(source, ["commit", "-q", "-a", "-m", "second"])
        head, log = test_git(source, ["rev-parse", "HEAD"]), test_git(source, ["log", "--format=%H %s", "--all"])
        index = read(joinpath(source, ".git", "index"))
        environment = (
            "GIT_CONFIG_GLOBAL" => "/dev/null", "GIT_CONFIG_NOSYSTEM" => "1", "GIT_DIR" => joinpath(source, ".git"),
            "GIT_WORK_TREE" => source, "GIT_INDEX_FILE" => joinpath(source, ".git", "index"),
        )
        tree = withenv(environment...) do
            call_sandbox(tool, :unpack_commit, source, commit, joinpath(mktempdir(), "tree"))
        end
        @test test_git(source, ["rev-parse", "HEAD"]) == head
        @test test_git(source, ["log", "--format=%H %s", "--all"]) == log
        @test read(joinpath(source, ".git", "index")) == index
        @test isempty(test_git(source, ["status", "--porcelain", "--untracked-files=normal"]))
        # The tree is a repository of its own with the one commit, holding the first commit's file.
        @test read(joinpath(tree, "source.jl"), String) == "x = 1\n"
        @test test_git(tree, ["log", "--format=%s"]) == "frozen_path_check: tree of $commit"
        @test !(test_git(tree, ["rev-parse", "HEAD"]) in split(log))
        @test isempty(test_git(tree, ["status", "--porcelain", "--untracked-files=normal"]))
        @test !ispath(tree * ".tar")
    end

    @testset "a git failure reports git's message and nothing of the environment; an unknown commit is a usage error" begin
        source = test_repository(mktempdir())
        secret = "frozen-path-secret-0123"
        caught = withenv(TEST_GIT_ENV..., "FROZEN_PATH_TEST_TOKEN" => secret) do
            try
                call_sandbox(tool, :git_text, source, ["rev-parse", "--verify", "no-such-commit^{commit}"])
            catch error
                error
            end
        end
        @test caught isa ErrorException
        message = sprint(showerror, caught)
        @test occursin("rev-parse --verify no-such-commit^{commit}", message) && occursin("fatal:", message)
        @test !occursin(secret, message) && !occursin("GIT_OPTIONAL_LOCKS", message) && !occursin("PATH=", message)
        @test_throws ErrorException withenv(TEST_GIT_ENV...) do
            call_sandbox(tool, :unpack_commit, source, "no-such-commit", joinpath(mktempdir(), "tree"))
        end
        io = IOBuffer()
        options = (dry_run = true, strict = false, keep = false, a = "no-such-commit", b = "HEAD")
        status = withenv(TEST_GIT_ENV..., "FROZEN_PATH_TEST_TOKEN" => secret) do
            call_sandbox(tool, :check, io, source, options)
        end
        report = String(take!(io))
        @test status == 2
        @test report == "cannot resolve commit no-such-commit\n" * sandbox_global(tool, :USAGE) * "\n"
        # The command line, on this repository (read only): the same status, no environment.
        output = joinpath(mktempdir(), "stdout.txt")
        status = withenv("FROZEN_PATH_TEST_TOKEN" => secret) do
            open(io -> redirect_stdout(() -> call_sandbox(tool, :main, ["--dry-run", "no-such-commit"]), io), output, "w")
        end
        @test status == 2
        @test startswith(read(output, String), "cannot resolve commit no-such-commit\n")
        @test !occursin(secret, read(output, String)) && !occursin("=", replace(read(output, String), r"usage:.*" => ""))
    end

    @testset "command of a smoke run: threads, results root, working directory, and no label, batch or GIT_DIR" begin
        tree, root = mktempdir(), mktempdir()
        write_file(tree, "experiments/configs/cycle_smoke.toml", "seed = 1\n[execution]\njulia_threads = 3\nblas_threads = 2\n")
        write_file(tree, "experiments/configs/css_cycle_smoke.toml", "seed = 1\n")
        command(config::AbstractString) = withenv("CCAM_RUN_LABEL" => "label", "CCAM_BATCH" => "batch", "GIT_DIR" => "/nowhere/.git", "GIT_WORK_TREE" => "/nowhere") do
            call_sandbox(tool, :smoke_command, tree, "experiments/cycle.jl", config, root)
        end
        with_execution = command("experiments/configs/cycle_smoke.toml")
        @test with_execution.dir == tree
        @test with_execution.exec[(end - 1):end] ==
            [joinpath(tree, "experiments", "cycle.jl"), joinpath(tree, "experiments", "configs", "cycle_smoke.toml")]
        @test "--threads=3" in with_execution.exec && "--project=$tree" in with_execution.exec && "--startup-file=no" in with_execution.exec
        @test count(startswith("--threads"), with_execution.exec) == 1
        environment = with_execution.env
        @test "RESULTS_ROOT=$root" in environment && "OPENBLAS_NUM_THREADS=2" in environment && "GIT_OPTIONAL_LOCKS=0" in environment
        for name in ("CCAM_RUN_LABEL", "CCAM_BATCH", sandbox_global(tool, :GIT_VARIABLES_UNSET)...)
            @test !any(startswith("$name="), environment)
        end
        # The rest of the environment is inherited.
        @test any(startswith("PATH="), environment)
        without_execution = command("experiments/configs/css_cycle_smoke.toml")
        @test "--threads=1" in without_execution.exec && "OPENBLAS_NUM_THREADS=1" in without_execution.env
    end

    @testset "parameter records of a configs directory: which configs, the lists, errors named and independent of the tree's path [PI38 (c)/(f)]" begin
        case = "[case]\nspec = \"haghpanah2013\"\nparameter_set = "
        configs = Dict(
            "base.toml" => "seed = 1\n$(case)\"base\"\n[departures]\n",
            "departed.toml" => "seed = 1\n$(case)\"base\"\n[departures]\ncolumn.D_m = 2.0\n",
            "sub/rows.toml" => "seed = 1\n$(case)\"table6\"\nreference_file = \"x.toml\"\n[[rows]]\nP_L = 2.0e3\n[[rows]]\nP_L = 1.0e4\n[departures]\n",
            "sub/unknown_set.toml" => "seed = 1\n$(case)\"other\"\n[departures]\n",
            "no_rows.toml" => "seed = 1\n$(case)\"table6\"\n[departures]\n",
            "broken.toml" => "seed = 1\n[case\n",
            "report.toml" => "runs = [\"a\"]\n",
            "notes.txt" => "not a config\n",
        )
        trees = [joinpath(mktempdir(), name) for name in ("first", "second_tree_with_a_longer_path")]
        outs = [mktempdir(), mktempdir()]
        written = map(trees, outs) do tree, out
            mkpath(joinpath(tree, "experiments"))
            cp(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "common"), joinpath(tree, "experiments", "common"))
            foreach(((path, content),) -> write_file(tree, joinpath("experiments", "configs", path), content), pairs(configs))
            call_sandbox(tool, :dump_parameters, tree, out)
        end
        files = call_sandbox(tool, :directory_files, outs[1])
        @test written == [6, 6]
        @test files == [
            "_errors.txt", "_without_case.txt", "base.toml.txt", "broken.toml.txt", "departed.toml.txt", "no_rows.toml.txt",
            "sub/rows.toml.txt", "sub/unknown_set.toml.txt",
        ]
        text(file::AbstractString) = read(joinpath(outs[1], file), String)
        @test text("_without_case.txt") == "report.toml\n"
        # The records are the same bytes whatever the tree's path, the error records too.
        comparison = compare(outs[1], outs[2])
        @test comparison.identical == files && isempty(comparison.different) && isempty(comparison.only_a) && isempty(comparison.only_b)
        p = haghpanah2013_parameters()
        @test occursin("\nparameters.column.D_m = $(repr(p.column.D_m))\n", text("base.toml.txt"))
        @test occursin("\nparameters.column.D_m = $(repr(2.0 * p.column.D_m))\n", text("departed.toml.txt"))
        @test endswith(text("base.toml.txt"), "\ndepartures = []\n") && !endswith(text("departed.toml.txt"), "\ndepartures = []\n")
        # One record per [[rows]] entry, at that row's Table 6 operating point.
        rows = text("sub/rows.toml.txt")
        @test count("type = ", rows) == 2 && count("departures = []", rows) == 2
        for (index, P_L) in enumerate((2.0e3, 1.0e4))
            part = split(rows, "# [[rows]] ")[index + 1]
            @test startswith(part, "$index: [case] P_L = $(repr(P_L))\n")
            row = haghpanah2013_parameters(table6_operating(P_L))
            @test occursin("\nparameters.operating.P_L = $(repr(P_L))\n", part)
            @test occursin("\nparameters.operating.t_ads = $(repr(row.operating.t_ads))\n", part)
            @test occursin("\nparameters.operating.t_evac = $(repr(row.operating.t_evac))\n", part)
        end
        # Errors: one record and one line of the list each, with <tree> for the tree's path.
        errors = split(text("_errors.txt"), '\n'; keepempty = false)
        @test first.(split.(errors, ": "; limit = 2)) == ["broken.toml", "no_rows.toml", "sub/unknown_set.toml"]
        for file in ("broken.toml", "no_rows.toml", "sub/unknown_set.toml")
            @test "$file: $(chomp(text(file * ".txt")))" in errors
            @test startswith(text(file * ".txt"), "error = \"")
        end
        @test occursin("<tree>/experiments/configs/broken.toml", text("broken.toml.txt"))
        @test !occursin(trees[1], text("broken.toml.txt")) && !occursin(realpath(trees[1]), text("broken.toml.txt"))
        @test occursin("needs P_L", text("no_rows.toml.txt")) && occursin("\\\"other\\\"", text("sub/unknown_set.toml.txt"))
        listed = call_sandbox(tool, :error_configs, outs[1])
        @test first.(listed) == ["broken.toml", "no_rows.toml", "sub/unknown_set.toml"]
        @test last.(listed) == [chomp(text(file * ".txt")) for file in first.(listed)]
        @test isempty(call_sandbox(tool, :error_configs, mktempdir()))
    end

    @testset "required scripts and the verdict line" begin
        files = [
            "experiments/cycle.jl", "experiments/css_cycle.jl", "experiments/breakthrough.jl",
            "experiments/configs/cycle_smoke.toml", "experiments/configs/css_cycle_smoke.toml", "experiments/configs/breakthrough_smoke.toml",
        ]
        uncovered(a::AbstractVector{<:AbstractString}, b::AbstractVector{<:AbstractString}) =
            call_sandbox(tool, :uncovered_scripts, call_sandbox(tool, :smoke_plan, a, b))
        @test isempty(uncovered(files, files))
        @test uncovered(files, setdiff(files, ["experiments/configs/breakthrough_smoke.toml"])) == ["experiments/breakthrough.jl"]
        @test uncovered(setdiff(files, ["experiments/css_cycle.jl"]), files) == ["experiments/css_cycle.jl"]
        @test uncovered(String[], String[]) == ["experiments/cycle.jl", "experiments/css_cycle.jl", "experiments/breakthrough.jl"]
        result_line(failed::Bool, counts::NamedTuple) = call_sandbox(tool, :result_line, failed, counts)
        @test result_line(false, (runs = 4, records = 108, one_sided = 0, one_sided_files = 0)) ==
            "RESULT: identical on the frozen path in 4 runs and 108 records"
        @test result_line(false, (runs = 4, records = 108, one_sided = 2, one_sided_files = 0)) ==
            "RESULT: identical in 4 runs and 108 records; 2 configs/scripts at one commit only were not compared"
        @test result_line(false, (runs = 4, records = 108, one_sided = 0, one_sided_files = 1)) ==
            "RESULT: identical in 4 runs and 108 records; 1 output files at one commit only were not compared"
        @test result_line(true, (runs = 0, records = 0, one_sided = 3, one_sided_files = 0)) ==
            "RESULT: DIFFERENT (or a step failed); 0 runs and 0 records compared; 3 configs/scripts at one commit only were not compared"
    end

    @testset "the whole check on a throwaway repository with stub scripts: exit status and verdict [PI37 (b), PI38 (c)/(f)]" begin
        stub = stub_repository()
        changed_output = stub_variant(repository -> write_file(repository, "experiments/breakthrough.jl", stub_script("0.92")), stub)
        new_config = stub_variant(stub) do repository
            write_file(repository, "experiments/configs/cycle_long_smoke.toml", "seed = 2\n[case]\nb = 2.0\n")
        end
        new_file = stub_variant(stub) do repository
            write_file(repository, "experiments/cycle.jl", stub_script("0.91") * "write(joinpath(directory, \"extra.csv\"), \"x\\n\")\n")
        end
        failing_script = stub_variant(repository -> write_file(repository, "experiments/css_cycle.jl", stub_script("0.91"; exitcode = 3)), stub)
        changed_parameters = stub_variant(stub) do repository
            write_file(repository, "experiments/configs/cycle_smoke.toml", "seed = 1\n[case]\nb = 2.0000000000000004\n")
        end
        bad_config = stub_variant(repository -> write_file(repository, "experiments/configs/sub/bad.toml", "[case]\nbad = true\n"), stub)
        no_smoke = stub_variant(repository -> rm(joinpath(repository, "experiments", "configs", "breakthrough_smoke.toml")), stub)
        no_records = stub_variant(stub) do repository
            foreach(script -> write_file(repository, "experiments/configs/$(script)_smoke.toml", "seed = 1\n"), ("cycle", "css_cycle", "breakthrough"))
        end
        head = test_git(stub.repository, ["rev-parse", "HEAD"])

        status, report = stub_check(tool, stub, stub.base, stub.base)
        @test status == 0
        @test endswith(report, "RESULT: identical on the frozen path in 3 runs and 3 records\n")
        @test !occursin("FAILED", report) && !occursin("NOT CHECKED", report) && !occursin("DIFFERENT  ", report)
        @test occursin("(PI38): 5 identical, 0 different, 0 only at A, 0 only at B", report)
        @test count("identical  provenance.toml  (excluded: key commit)", report) == 3

        status, report = stub_check(tool, stub, stub.base, changed_output)
        @test status == 1
        @test occursin("experiments/breakthrough.jl experiments/configs/breakthrough_smoke.toml: 3 identical, 1 different", report)
        # 0.91 and 0.92 first differ in the byte after "cycle,purity\n1,0.9".
        byte = ncodeunits("cycle,purity\n1,0.9") + 1
        @test count("DIFFERENT  ", report) == 1
        @test occursin("  DIFFERENT  performance.csv: first difference at byte $byte (line 2)", report)
        @test endswith(report, "RESULT: DIFFERENT (or a step failed); 3 runs and 3 records compared\n")

        status, report = stub_check(tool, stub, stub.base, changed_parameters)
        @test status == 1
        @test occursin("  DIFFERENT  cycle_smoke.toml.txt: ", report) && occursin("  DIFFERENT  config.toml: ", report)

        status, report = stub_check(tool, stub, stub.base, new_config)
        @test status == 0
        @test occursin("  ONLY AT B, not run: experiments/configs/cycle_long_smoke.toml", report)
        @test occursin("  ONLY AT B  cycle_long_smoke.toml.txt", report)
        @test endswith(report, "RESULT: identical in 3 runs and 3 records; 1 configs/scripts at one commit only were not compared\n")
        status, report = stub_check(tool, stub, stub.base, new_config; strict = true)
        @test status == 1
        @test endswith(
            report, "RESULT: DIFFERENT (or a step failed); 3 runs and 3 records compared; 1 configs/scripts at one commit only were not compared\n",
        )

        status, report = stub_check(tool, stub, new_file, stub.base)
        @test status == 0
        @test occursin("  ONLY AT A  extra.csv", report)
        @test endswith(report, "RESULT: identical in 3 runs and 3 records; 1 output files at one commit only were not compared\n")

        status, report = stub_check(tool, stub, stub.base, failing_script)
        @test status == 1
        @test occursin("FAILED: experiments/css_cycle.jl experiments/configs/css_cycle_smoke.toml at B: exit code 3", report)
        @test occursin("FAILED: no smoke run of experiments/css_cycle.jl was compared", report)
        @test !occursin("at A: exit code", report) && !occursin("DIFFERENT  ", report)
        @test endswith(report, "RESULT: DIFFERENT (or a step failed); 2 runs and 3 records compared\n")

        # The same error record at both commits is not a pass.
        status, report = stub_check(tool, stub, bad_config, bad_config)
        @test status == 1
        @test occursin("  NOT CHECKED at A  sub/bad.toml: error = \"bad case\"", report)
        @test occursin("  NOT CHECKED at B  sub/bad.toml: error = \"bad case\"", report)
        @test occursin("FAILED: 1 config(s) gave no parameter record", report) && !occursin("DIFFERENT  ", report)
        @test endswith(report, "RESULT: DIFFERENT (or a step failed); 3 runs and 3 records compared\n")

        status, report = stub_check(tool, stub, no_records, no_records)
        @test status == 1
        @test occursin("FAILED: no parameter record was compared", report)
        @test endswith(report, "RESULT: DIFFERENT (or a step failed); 3 runs and 0 records compared\n")

        # A required script without a smoke config at both commits: known from the plan.
        status, report = stub_check(tool, stub, stub.base, stub.base; dry_run = true)
        @test status == 0 && !occursin("REQUIRED", report)
        status, report = stub_check(tool, stub, stub.base, no_smoke; dry_run = true)
        @test status == 1
        @test occursin("  REQUIRED, but no smoke run at both commits: experiments/breakthrough.jl", report)
        status, report = stub_check(tool, stub, stub.base, no_smoke)
        @test status == 1
        @test occursin("FAILED: no smoke run of experiments/breakthrough.jl was compared", report)
        # The removed smoke config has a record at A only, so two records are at both.
        @test occursin("  ONLY AT A  breakthrough_smoke.toml.txt", report)
        @test endswith(
            report, "RESULT: DIFFERENT (or a step failed); 2 runs and 2 records compared; 1 configs/scripts at one commit only were not compared\n",
        )

        # The checks left the stub repository as it was.
        @test test_git(stub.repository, ["rev-parse", "HEAD"]) == head
        @test isempty(test_git(stub.repository, ["status", "--porcelain", "--untracked-files=normal"]))
    end

    @testset "command line" begin
        parse_arguments(args::AbstractVector{<:AbstractString}) = call_sandbox(tool, :parse_arguments, args)
        @test parse_arguments(["e63e91d"]) == (dry_run = false, strict = false, keep = false, a = "e63e91d", b = "HEAD")
        @test parse_arguments(["--dry-run", "abc", "--strict", "def", "--keep"]) ==
            (dry_run = true, strict = true, keep = true, a = "abc", b = "def")
        @test_throws ArgumentError parse_arguments(String[])
        @test_throws ArgumentError parse_arguments(["a", "b", "c"])
        @test_throws ArgumentError parse_arguments(["--fast", "a"])
        @test call_sandbox(tool, :main, ["--fast", "a"]) == 2
    end
end
