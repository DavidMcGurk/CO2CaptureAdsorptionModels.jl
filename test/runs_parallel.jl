# Tests PF1, PF2 and PF4 of docs/plans/haghpanah2013-reproduction-a2b-performance.md:
# run directories that cannot collide (W1, decision 1 (a)), the hardware, thread and job
# fields of the provenance (W2, decision 2) and outputs appended while a run goes (W4,
# decision 3). Everything is written under mktempdir(), in throwaway git repositories.
#
# Interfaces these tests fix, where the plan names none:
# - `start_run(...; clock)`: `clock()` returns a UTC `DateTime`; called once, and again
#   only while the run directory it names exists.
# - provenance keys: `cpu_model`, `cpu_name`, `cpu_threads`, `effective_cpu_threads`,
#   `total_memory_bytes`, `machine`, `interactive_threads`, `gc_threads`,
#   `blas_threads`, `blas_config`; from the environment `julia_cpu_target`,
#   `openblas_num_threads`, `slurm_job_id`, `slurm_array_task_id`, `pbs_jobid`,
#   `lsb_jobid`, `run_label` (CCAM_RUN_LABEL) and `batch` (CCAM_BATCH), as strings;
#   `maxrss_bytes` written by `finish_run`.
# - `create_output(run, file, header)` and `append_output(run, file, rows)` take whole
#   lines as a `String` ending in a newline; `read_output(path)` returns
#   `(; lines, incomplete)`, the complete lines and whether a final line lacks its newline.
using CO2CaptureAdsorptionModels
using Dates
using LinearAlgebra: BLAS
using TOML

@isdefined(test_repository) || include("runs_helpers.jl")

const CCAM_RUNS = CO2CaptureAdsorptionModels

"""
    sequence_clock(times::AbstractVector{DateTime}) -> Function

A clock for `start_run` that returns `times` in order and then repeats the last one.
"""
function sequence_clock(times::AbstractVector{DateTime})
    remaining = collect(times)
    return () -> length(remaining) > 1 ? popfirst!(remaining) : only(remaining)
end

"""
    provenance_record(run::Run) -> Dict{String, Any}

The parsed `provenance.toml` of `run`.
"""
provenance_record(run::Run) = TOML.parsefile(joinpath(run.directory, "provenance.toml"))

@testset "PF1: runs started in the same millisecond get distinct directories; an injected start time is not retried [experiments rule (write-once); A2b W1]" begin
    repository = test_repository(mktempdir())
    config = test_config(mktempdir())
    root = mktempdir()
    short = test_git(repository, ["rev-parse", "--short", "HEAD"])
    clock = sequence_clock([T0, T0, T0 + Millisecond(1)])
    first_run = test_start_run("x1", config; root, repository, clock)
    second_run = test_start_run("x1", config; root, repository, clock)
    @test first_run.directory == joinpath(root, "x1_20261201T093000.000Z_" * short)
    @test second_run.directory == joinpath(root, "x1_20261201T093000.001Z_" * short)
    @test provenance_record(second_run)["start_time"] == "2026-12-01T09:30:00.001Z"
    @test sort!(readdir(root)) == sort!(basename.([first_run.directory, second_run.directory]))

    # An injected start time names one directory only: the repeat is refused.
    injected_root = mktempdir()
    injected = test_start_run("x1", config; root = injected_root, repository, start_time = T0)
    before = directory_contents(injected.directory)
    @test_throws ArgumentError test_start_run("x1", config; root = injected_root, repository, start_time = T0)
    @test directory_contents(injected.directory) == before
    @test readdir(injected_root) == [basename(injected.directory)]
end

const ENVIRONMENT_FIELDS = (
    "JULIA_CPU_TARGET" => "julia_cpu_target", "OPENBLAS_NUM_THREADS" => "openblas_num_threads",
    "SLURM_JOB_ID" => "slurm_job_id", "SLURM_ARRAY_TASK_ID" => "slurm_array_task_id",
    "PBS_JOBID" => "pbs_jobid", "LSB_JOBID" => "lsb_jobid",
    "CCAM_RUN_LABEL" => "run_label", "CCAM_BATCH" => "batch",
)

@testset "PF2: hardware, thread and job fields of the provenance [A2b W2; closed form]" begin
    repository = test_repository(mktempdir())
    config = test_config(mktempdir())
    run = test_start_run("x1", config; root = mktempdir(), repository, start_time = T0)
    finish_run(run)
    record = provenance_record(run)
    expected = (
        "cpu_model" => Sys.cpu_info()[1].model,
        "cpu_name" => Sys.CPU_NAME,
        "cpu_threads" => Sys.CPU_THREADS,
        "effective_cpu_threads" => Sys.EFFECTIVE_CPU_THREADS,
        "total_memory_bytes" => Sys.total_memory(),
        "machine" => Sys.MACHINE,
        "interactive_threads" => Threads.nthreads(:interactive),
        "gc_threads" => Threads.ngcthreads(),
        "blas_threads" => BLAS.get_num_threads(),
        "blas_config" => string(BLAS.get_config()),
    )
    @testset "$key" for (key, value) in expected
        @test get(record, key, nothing) == value
    end
    maxrss = get(record, "maxrss_bytes", nothing)
    @test maxrss isa Integer && maxrss > 0

    @testset "$variable set" for (variable, key) in ENVIRONMENT_FIELDS
        value = "pf2-" * lowercase(variable)
        set = withenv(variable => value) do
            test_start_run("x1", config; root = mktempdir(), repository, start_time = T0)
        end
        @test get(provenance_record(set), key, nothing) == value
    end
    # Every variable unset at once: no key is written for any of them.
    unset = withenv((variable => nothing for (variable, _) in ENVIRONMENT_FIELDS)...) do
        test_start_run("x1", config; root = mktempdir(), repository, start_time = T0)
    end
    finish_run(unset)
    unset_record = provenance_record(unset)
    @testset "$variable unset" for (variable, key) in ENVIRONMENT_FIELDS
        @test !haskey(unset_record, key)
    end
end

@testset "TD12 (h): the provenance records the CPU target of the running process, julia_jit_cpu_target [MPC plan Sec. 2.13]" begin
    repository = test_repository(mktempdir())
    config = test_config(mktempdir())
    # JULIA_CPU_TARGET sets only the package images' target; the code compiled at run time
    # follows -C, which Base.JLOptions() holds (TD12 (f)).
    run = withenv("JULIA_CPU_TARGET" => "td12h-environment") do
        test_start_run("x1", config; root = mktempdir(), repository, start_time = T0)
    end
    record = provenance_record(run)
    @test get(record, "julia_jit_cpu_target", nothing) == unsafe_string(Base.JLOptions().cpu_target)
    @test get(record, "julia_cpu_target", nothing) == "td12h-environment"
end

@testset "PF4: outputs are appended only to files the run created, in whole lines [experiments rule (write-once); A2b W4]" begin
    repository = test_repository(mktempdir())
    config = test_config(mktempdir())
    root = mktempdir()
    run = test_start_run("x1", config; root, repository, start_time = T0)
    other = test_start_run("x1", config; root, repository, start_time = T0 + Second(1))
    path = joinpath(run.directory, "timing.csv")

    CCAM_RUNS.create_output(run, "timing.csv", "index,wall_s\n")
    CCAM_RUNS.append_output(run, "timing.csv", "1,0.5\n")
    CCAM_RUNS.append_output(run, "timing.csv", "2,0.25\n3,0.125\n")
    @test read(path, String) == "index,wall_s\n1,0.5\n2,0.25\n3,0.125\n"
    # A file is created once.
    @test_throws ArgumentError CCAM_RUNS.create_output(run, "timing.csv", "index,wall_s\n")
    @test read(path, String) == "index,wall_s\n1,0.5\n2,0.25\n3,0.125\n"

    # A row without its newline is refused and nothing of it is written.
    before = read(path)
    @test_throws ArgumentError CCAM_RUNS.append_output(run, "timing.csv", "4,0.0625")
    @test read(path) == before

    # An existing file this run did not create: one written by another process, and
    # the run's own config copy and provenance record.
    foreign = joinpath(run.directory, "foreign.csv")
    write(foreign, "a\n1\n")
    @testset "refuses $file" for file in ("foreign.csv", "config.toml", "provenance.toml")
        bytes = read(joinpath(run.directory, file))
        @test_throws ArgumentError CCAM_RUNS.append_output(run, file, "2\n")
        @test read(joinpath(run.directory, file)) == bytes
    end

    # A file of another run, by its plain name and by a path into that run's directory.
    CCAM_RUNS.create_output(other, "exit.csv", "t_s\n")
    other_path = joinpath(other.directory, "exit.csv")
    other_bytes = read(other_path)
    @test_throws ArgumentError CCAM_RUNS.append_output(run, "exit.csv", "1.0\n")
    @test_throws ArgumentError CCAM_RUNS.append_output(run, joinpath("..", basename(other.directory), "exit.csv"), "1.0\n")
    @test read(other_path) == other_bytes
    @test !ispath(joinpath(run.directory, "exit.csv"))

    # Readers flag a final line without its newline as incomplete and leave it out.
    complete = CCAM_RUNS.read_output(path)
    @test complete.lines == ["index,wall_s", "1,0.5", "2,0.25", "3,0.125"]
    @test complete.incomplete === false
    truncated = joinpath(mktempdir(), "truncated.csv")
    write(truncated, "index,wall_s\n1,0.5\n2,0.2")
    truncated_bytes = read(truncated)
    partial = CCAM_RUNS.read_output(truncated)
    @test partial.lines == ["index,wall_s", "1,0.5"]
    @test partial.incomplete === true
    @test read(truncated) == truncated_bytes
end
