# Test PF16 of docs/plans/haghpanah2013-reproduction-a2b-performance.md: the arithmetic
# of experiments/throughput_report.jl (W13) on synthetic batch records with integer-second
# times and a synthetic run list, against closed forms written here. Every injected value
# makes every result exactly representable, so the comparisons are exact. PF16 (c)-(f)
# read synthetic member and batch run directories written under mktempdir(), and (f) and
# (i) run the report's `main` into such a directory; nothing is written in the repository.
# PF16 (i) covers question 7 of the plan (decided 2026-12-03): `memory_fraction` required
# in (0, 1], and the memory fit reported as not measured when it cannot be made.
#
# Interfaces this file fixes, where the plan names none (times in s from the batch start,
# memory in bytes):
# - `completions_per_hour(spawns, exits; completed)`: the completed members over (last exit
#   - first spawn), per hour; `completed` flags each member, all by default (PF16 (h)).
# - `busy_completions_per_hour(spawns, exits, c; completed)`: completions per hour over the
#   window when all c slots are busy, from the c-th spawn to the first exit after the last
#   spawn, counting the exits in (start, end] of the completed members.
# - `median_range(values)`: `(; median, min, max)`.
# - `maxrss_fit(states, maxrss)`: least-squares line `(; intercept, slope)`.
# - `memory_limited_concurrency(fit, states, memory_fraction, total_memory)`: the largest c
#   with c × (intercept + slope × states) ≤ memory_fraction × total_memory.
# - `limited_batch_config(batch, c)`: `batch` with every phase's concurrency set to c.
# - `memory_limited_batch(batch, c)`: `limited_batch_config(batch, c)` with n = 3c members
#   per phase (plan Sec. 5, Procedure), split over the phase's member entries through
#   their `replicates`, the first entries taking one more where 3c does not divide.
# - `list_schedule_makespan(durations, c)`: the makespan of longest-first list scheduling
#   on c slots.
# - `run_memory(run, schedule, missing, members)`: the memory need without a maxrss fit,
#   `missing` for a cycle or breakthrough, whose basis starts "maxrss fit not measured".
#
# EB29 (docs/plans/haghpanah2013-reproduction-x1-error-budget.md, W9) checks the X1 run
# list: each run's schedule from its own case (`parameter_set`, `P_L`, `departures`), the
# Newton route's two sets of `confirm_cycles` counted, and costs at a `max_dt` no member
# measured scaled by the number of report steps and labelled "scaled" (question 15 (b)).
# The run list is read from `[report] x1_runs_file` or an inline `[[x1_runs]]`, not both.
# EB29 (M8): outside the measured grids, the cost per report step and per solve is the
# least-squares line a + bN over the grid medians (`scaled_value`), labelled "scaled";
# EB29 (M17): where that line falls with N (b < 0) or is not positive at the run's N, the
# cost is not measured, with the reasons. EB29 (M4): the report writes one batch config
# per X1 set into its run directory, `x1_<set>.toml`, with the set's own runs (those whose
# first set it is) at the batch concurrency and, in a concurrency-1 phase, the Newton runs
# that do not fit at it or have no measured need (`x1_set_batches`); `x1_batches.csv`
# says what each set got. EB29 (M18): the batch concurrency is the smaller of the
# memory-limited concurrency of the cycle and breakthrough runs (`batch_concurrency`) and
# the concurrency of highest median completions per hour (`throughput_concurrency`, M20:
# for each workload measured at two or more concurrencies, its concurrency of highest
# median completions per hour (the smaller on a tie), and the smallest of those over the
# workloads), combined by `capped_concurrency`; with either not measured, no batch.
using CO2CaptureAdsorptionModels
using Dates: DateTime, Second
using LinearAlgebra: BLAS
using Mocca: Mocca
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

"""
    report_sandbox() -> Module

A fresh module with `experiments/throughput_report.jl` included.
"""
function report_sandbox()
    sandbox = Module(gensym(:report))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "throughput_report.jl"))
    return sandbox
end

@testset "PF16: throughput, busy-window rate, spread, memory-limited concurrency and makespan from synthetic records [A2b W13; closed form]" begin
    sandbox = report_sandbox()
    call = (name, args...) -> call_sandbox(sandbox, name, args...)

    # Six members on c = 2 slots, each spawned when a slot frees:
    #   slot 1: 0-64, 64-192, 192-320, 320-512;   slot 2: 0-256, 256-768.
    spawns = [0, 0, 64, 192, 256, 320]
    exits = [64, 256, 192, 320, 768, 512]
    # n / wall: 6 completions over 768 s, 6 × 3600 / 768 per hour.
    @test call(:completions_per_hour, spawns, exits) == 28.125
    # Busy window: from the 2nd spawn (0 s) to the first exit after the last spawn
    # (512 s); exits at 64, 192, 256, 320 and 512 s fall in (0, 512]: 5 × 3600 / 512.
    @test call(:busy_completions_per_hour, spawns, exits, 2) == 35.15625

    # Median and range over four repetitions.
    @test call(:median_range, [3.0, 1.0, 2.0, 10.0]) == (; median = 2.5, min = 1.0, max = 10.0)
    @test call(:median_range, [4.0, 1.0, 2.0]) == (; median = 2.0, min = 1.0, max = 4.0)

    # maxrss against stored states on the line 1e9 B + 5e5 B per state.
    fit = call(:maxrss_fit, [0, 1000, 2000], [1.0e9, 1.5e9, 2.0e9])
    @test fit.intercept == 1.0e9
    @test fit.slope == 5.0e5
    # 0.75 × 32e9 B = 24e9 B: at 2000 states each run needs 2e9 B, so 12 fit; at 3000
    # states 2.5e9 B, so 9.6, of which 9 fit.
    @test call(:memory_limited_concurrency, fit, 2000, 0.75, 32.0e9) == 12
    @test call(:memory_limited_concurrency, fit, 3000, 0.75, 32.0e9) == 9

    # The limit as a batch config for the launcher: only the concurrency changes.
    batch = Dict{String, Any}(
        "seed" => 1, "prepare" => true,
        "phases" => [
            Dict{String, Any}(
                "concurrency" => 1,
                "members" => [Dict{String, Any}("script" => "experiments/breakthrough.jl", "config" => "b.toml", "replicates" => 3)],
            ),
            Dict{String, Any}(
                "concurrency" => 4,
                "members" => [Dict{String, Any}("script" => "experiments/cycle.jl", "config" => "c.toml", "replicates" => 2)],
            ),
        ],
    )
    limited = deepcopy(batch)
    foreach(phase -> phase["concurrency"] = 9, limited["phases"])
    @test call(:limited_batch_config, batch, 9) == limited
    @test batch["phases"][1]["concurrency"] == 1

    # Longest first on 2 slots, durations 7, 5, 4, 3, 3, 2 s: 7 | 5; 4 → 9; 3 → 10;
    # 3 → 12; 2 → 12: makespan 12 s.
    @test call(:list_schedule_makespan, [3, 7, 2, 5, 3, 4], 2) == 12
    # As many slots as runs: the longest run.
    @test call(:list_schedule_makespan, [3, 7, 2, 5, 3, 4], 6) == 7
    @test call(:list_schedule_makespan, [3, 7, 2, 5, 3, 4], 1) == 24
end

@testset "PF16 (b): the batch config at the memory-limited concurrency c runs n = 3c members per phase [A2b W13; plan Sec. 5, Procedure; closed form]" begin
    sandbox = report_sandbox()
    call = (name, args...) -> call_sandbox(sandbox, name, args...)
    member(config::AbstractString, replicates::Integer) =
        Dict{String, Any}("script" => "experiments/breakthrough.jl", "config" => config, "replicates" => replicates)
    # K2 as committed: one phase at c = 1 with one member entry of 1 replicate.
    batch = Dict{String, Any}(
        "seed" => 1, "prepare" => true,
        "phases" => [
            Dict{String, Any}("concurrency" => 1, "members" => [member("a.toml", 1)]),
            Dict{String, Any}("concurrency" => 2, "members" => [member("b.toml", 5), member("c.toml", 1)]),
            Dict{String, Any}("concurrency" => 1, "members" => [member("d.toml", 2), member("e.toml", 2), member("f.toml", 2)]),
        ],
    )
    # At c = 5, n = 15: one entry takes 15; two take 8 and 7; three take 5 each.
    expected = deepcopy(batch)
    foreach(phase -> phase["concurrency"] = 5, expected["phases"])
    for (phase, replicates) in zip(expected["phases"], ([15], [8, 7], [5, 5, 5]))
        foreach((entry, r) -> entry["replicates"] = r, phase["members"], replicates)
    end
    limited = call(:memory_limited_batch, batch, 5)
    @test limited == expected
    @test [sum(entry["replicates"] for entry in phase["members"]) for phase in limited["phases"]] == [15, 15, 15]
    @test batch["phases"][1]["members"][1]["replicates"] == 1
    @test batch["phases"][1]["concurrency"] == 1
    # At c = 1, n = 3: three entries take one each; four entries cannot, which is refused.
    @test [entry["replicates"] for entry in call(:memory_limited_batch, batch, 1)["phases"][3]["members"]] == [1, 1, 1]
    crowded = deepcopy(batch)
    push!(crowded["phases"][3]["members"], member("g.toml", 1))
    message = try
        call(:memory_limited_batch, crowded, 1)
        nothing
    catch caught
        caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
    end
    @test message !== nothing && occursin("4 member entries", message) && occursin("n = 3", message)
end

"""
    synthetic_member(root::AbstractString, name::AbstractString, files::AbstractDict) -> String

A synthetic member run directory `name` in `root`, holding each entry of `files`
(file name => text, or a Dict written as TOML). Return its path.
"""
function synthetic_member(root::AbstractString, name::AbstractString, files::AbstractDict)
    directory = mkpath(joinpath(root, name))
    for (file, content) in files
        path = joinpath(directory, file)
        content isa AbstractDict ? open(io -> TOML.print(io, content), path, "w") : write(path, content)
    end
    return directory
end

"""
    synthetic_batch(root::AbstractString) -> NamedTuple

Three synthetic members of one batch phase at concurrency 1 in `root`, with
integer-second times from 2026-01-01T00:00:00 (s), so that every derived value is exact:
`cycle_a` (N = 10, `max_dt` 1 s; two calls, a `performance.csv` whose last line lacks
its newline), `cycle_b` (N = 20, `max_dt` 1 s; two calls) and `probe` (the cost probe at
N = 60, `max_dt` 1 s, solved on 30 and then 60 cells), each with an `end_time` in its
provenance. Returns the member records of `batch.toml` and the batch's own directory
`batch_1`, with its `batch.toml` written.
"""
function synthetic_batch(root::AbstractString)
    execution = Dict("julia_threads" => 1, "blas_threads" => 1)
    timing_header = "index,wall_s,compile_s,recompile_s,gc_s,bytes,ministeps,report_steps,maxrss_bytes\n"
    load_timing = Dict("script_start" => 0.0, "loaded" => 2.0, "built" => 4.0)
    cycle_config = (ncells::Integer) -> Dict(
        "seed" => 1, "execution" => execution, "numerics" => Dict("ncells" => ncells, "max_dt" => 1.0),
    )
    provenance = (maxrss::Integer) -> Dict(
        "maxrss_bytes" => maxrss, "total_memory_bytes" => 32_000_000_000, "end_time" => "2026-01-01T00:02:00.000Z",
    )
    a = synthetic_member(
        root, "cycle_a", Dict(
            "config.toml" => cycle_config(10), "provenance.toml" => provenance(1_150_000_000),
            "load_timing.toml" => load_timing,
            "timing.csv" => timing_header * "1,30.0,6.0,0.0,0.0,0,150,100,0\n2,20.0,0.0,0.0,0.0,0,125,100,0\n",
            "performance.csv" => "cycle,purity\n1,0.5",
        ),
    )
    b = synthetic_member(
        root, "cycle_b", Dict(
            "config.toml" => cycle_config(20), "provenance.toml" => provenance(1_300_000_000),
            "load_timing.toml" => load_timing,
            "timing.csv" => timing_header * "1,40.0,8.0,0.0,0.0,0,300,200,0\n2,30.0,0.0,0.0,0.0,0,250,200,0\n",
        ),
    )
    probe = synthetic_member(
        root, "probe", Dict(
            "config.toml" => Dict(
                "seed" => 1, "execution" => execution, "discretisation" => Dict("ncells" => 60, "max_dt" => 1.0),
            ),
            "provenance.toml" => provenance(1_500_000_000),
            "cost.csv" => "wall_s,compile_s,maxrss_bytes,plain_cycles,newton_iterations,converged,grid_ncells," *
                "grid_plain_cycles,grid_newton_iterations,grid_s\n20.0,8.0,0,3,7,true,30 60,3 0,5 2,12.0 6.0\n",
        ),
    )
    member = (label::AbstractString, script::AbstractString, exit_time::AbstractString, directory::AbstractString) -> Dict{String, Any}(
        "label" => label, "script" => script, "config" => "configs/$(first(split(label, '-'))).toml", "phase" => 1,
        "concurrency" => 1, "exitcode" => 0, "termsignal" => 0,
        "spawn_time" => "2026-01-01T00:00:00.000Z", "exit_time" => exit_time, "run_directory" => directory,
    )
    members = [
        member("cycle_a-r1", "experiments/cycle.jl", "2026-01-01T00:01:40.000Z", a),
        member("cycle_b-r1", "experiments/cycle.jl", "2026-01-01T00:02:00.000Z", b),
        member("probe-r1", "experiments/css_cost_probe.jl", "2026-01-01T00:01:00.000Z", probe),
    ]
    batch = synthetic_member(root, "batch_1", Dict("batch.toml" => Dict("failed" => false, "members" => members)))
    return (; members, batch)
end

@testset "PF16 (c): member_summary of cycle runs and a cost probe from synthetic run directories [A2b W13; closed form]" begin
    sandbox = report_sandbox()
    call = (name, args...) -> call_sandbox(sandbox, name, args...)
    root = mktempdir()
    (; members) = synthetic_batch(root)
    origin = DateTime(2026, 1, 1)
    a, _, probe = [call(:member_summary, root, member, origin, 1) for member in members]

    # Cycle run: spawn 0 s, exit 100 s; calls of 30 s (6 s compiling) and 20 s, of 100
    # report steps and 150 and 125 ministeps; load 2 s, build 2 s.
    @test (a.kind, a.ncells, a.max_dt, a.wall) == ("cycle", 10, 1.0, 100.0)
    @test (a.load, a.build, a.cold, a.warm, a.compile) == (2.0, 2.0, 30.0, [20.0], 6.0)
    @test a.per_step == 20.0 / 100
    @test a.warm_basis == "warm calls"
    @test (a.stored_states, a.step_ratio) == (150, 1.5)
    # 100 s from spawn to exit less 30 + 20 s in the calls; load + build + compilation.
    @test (a.outside_calls, a.overhead) == (50.0, 10.0)
    @test a.per_solve === missing && a.target_grid_s === missing && a.newton_grids == ""
    @test a.incomplete_output == "performance.csv"
    @test (a.maxrss, a.total_memory) == (1_150_000_000, 32_000_000_000)
    @test a.finished && probe.finished

    # Cost probe: spawn 0 s, exit 60 s; one solve of 20 s, 8 s of it compiling; on 30
    # cells 3 plain cycles, 5 iterations, 12 s, then on its own 60 cells 0, 2 and 6 s.
    @test (probe.kind, probe.ncells, probe.max_dt) == ("css_cost_probe", 60, 1.0)
    @test (probe.cold, probe.compile, probe.per_solve) == (20.0, 8.0, 12.0)
    @test probe.warm_basis == "solve less its compilation time"
    @test probe.newton_grids == "30 60"
    @test (probe.target_grid_s, probe.target_grid_plain_cycles, probe.target_grid_newton_iterations) == (6.0, 0, 2)
    # No load_timing.toml: the overhead is the time outside the solve plus its compilation.
    @test probe.load === missing
    @test (probe.outside_calls, probe.overhead) == (40.0, 48.0)
    @test probe.stored_states === missing && probe.step_ratio === missing
    @test probe.incomplete_output == ""

    # Above twice the median of the values that are present: median of 10, 12, 48 is 12.
    @test call(:flagged, 48.0, [10.0, 12.0, 48.0])
    @test !call(:flagged, 24.0, [10.0, 12.0, 48.0])
    @test !call(:flagged, missing, [10.0, 12.0, 48.0])
    @test call(:flagged, 5.0, [missing, 2.0])
end

@testset "PF16 (d): warm cost, memory need and schedule of X1 runs, the Newton route included [A2b W13; closed form]" begin
    sandbox = report_sandbox()
    call = (name, args...) -> call_sandbox(sandbox, name, args...)
    probe = (ncells::Integer, max_dt::Real, per_solve::Real, maxrss::Real) -> (; kind = "css_cost_probe", ncells, max_dt, per_solve, maxrss, per_step = missing, step_ratio = missing)
    probes = [probe(30, 1.0, 10.0, 1.0e9), probe(30, 1.0, 14.0, 1.0e9), probe(90, 1.0, 42.0, 3.0e9), probe(90, 0.5, 99.0, 9.0e9)]
    css = (ncells::Integer, max_dt::Real) -> (; kind = "css", ncells, max_dt)
    # Per solve: median of 10 and 14 s at N = 30; linear in N between 12 s (N = 30) and
    # 42 s (N = 90), 27 s at N = 60; no probe above N = 90 or at max_dt 0.25 s.
    @test call(:warm_cost, css(30, 1.0), probes) == (; per_unit = 12.0, unit = "solve", basis = "measured")
    @test call(:warm_cost, css(60, 1.0), probes) == (; per_unit = 27.0, unit = "solve", basis = "interpolated")
    @test isequal(call(:warm_cost, css(120, 1.0), probes), (; per_unit = missing, unit = "solve", basis = "not measured"))
    @test isequal(call(:warm_cost, css(30, 0.25), probes), (; per_unit = missing, unit = "solve", basis = "not measured"))

    fit = (; intercept = 1.0e9, slope = 1.0e6)
    schedule = (; report_steps = 100, calls = 2, total_report_steps = 200)
    # The Newton route needs the probes' maxrss, 2e9 B halfway between 1e9 and 3e9 B.
    memory = call(:run_memory, css(60, 1.0), schedule, fit, probes)
    @test memory.need == 2.0e9 && memory.states === missing && occursin("interpolated", memory.basis)
    memory = call(:run_memory, css(30, 0.25), schedule, fit, probes)
    @test memory.need === missing && occursin("not measured", memory.basis)

    cycle = (ncells::Integer, step_ratio::Real) -> (; kind = "cycle", ncells, max_dt = 1.0, step_ratio, maxrss = missing, per_step = missing, per_solve = missing)
    cycles = [cycle(10, 1.5), cycle(30, 2.5)]
    plain = (ncells::Integer, max_dt::Real) -> (; kind = "cycle", ncells, max_dt)
    # 100 report steps × 1.5 ministeps each at N = 10; × 2.0 at N = 20, halfway; on the
    # line 1e9 B + 1e6 B per state.
    memory = call(:run_memory, plain(10, 1.0), schedule, fit, cycles)
    @test (memory.states, memory.need) == (150.0, 1.15e9)
    @test !occursin("upper bound", memory.basis)
    memory = call(:run_memory, plain(20, 1.0), schedule, fit, cycles)
    @test (memory.states, memory.need) == (200.0, 1.2e9)
    # No ratio measured at max_dt 0.5 s: the report steps alone, a lower bound on the
    # states, so the concurrency limit it gives is an upper bound.
    memory = call(:run_memory, plain(10, 0.5), schedule, fit, cycles)
    @test (memory.states, memory.need) == (100, 1.1e9)
    @test occursin("upper bound", memory.basis)

    # Schedules with first_dt = max_dt = 1 s: Mocca's stage rule (Mocca 27b7e6d,
    # src/operation/schedule.jl:75-87) then gives each stage ceil(duration / max_dt) equal
    # steps, 200 of 1 s for a 200 s breakthrough, cut at the first report-step end at or
    # after each multiple of chunk_duration.
    p = haghpanah2013_parameters()
    run = (kind::AbstractString, run_length::Real, chunk_duration::Any) -> (; kind, ncells = 10, length = run_length, chunk_duration, max_dt = 1.0, first_dt = 1.0, keep_step_pattern = false, confirm_cycles = 1)
    @test call(:x1_schedule, run("breakthrough", 200.0, 60.0), p) == (; report_steps = 60, calls = 4, total_report_steps = 200)
    @test call(:x1_schedule, run("breakthrough", 200.0, 200.0), p) == (; report_steps = 200, calls = 1, total_report_steps = 200)
    o = p.operating
    steps = sum(t -> ceil(Int, t / 1.0), (o.t_press, o.t_ads, o.t_bd, o.t_evac))
    @test call(:x1_schedule, run("cycle", 3.0, missing), p) == (; report_steps = steps, calls = 3, total_report_steps = 3 * steps)
    # The Newton route: the solve, then confirm_cycles cycles on Newton's own steps and as
    # many on the scheduled steps (X1 plan W9, question 14; changed from one call of one
    # cycle's report steps when W9 made the confirmation cycles count, as EB29 checks).
    @test call(:x1_schedule, run("css", 1.0, missing), p) == (; report_steps = steps, calls = 3, total_report_steps = 2 * steps)
end

@testset "PF16 (e): report_settings accepts Newton-route X1 runs and requires chunk_duration of a breakthrough [A2b W13; julia-code rule]" begin
    sandbox = report_sandbox()
    call = (name, args...) -> call_sandbox(sandbox, name, args...)
    root, repository = mktempdir(), mktempdir()
    mkpath(joinpath(root, "batch_1"))
    write(joinpath(root, "batch_1", "batch.toml"), "")
    write(joinpath(repository, "limited.toml"), "")
    settings_of = (x1_runs::AbstractVector) -> Dict{String, Any}(
        "report" => Dict{String, Any}(
            "batches" => ["batch_1"], "memory_batches" => ["batch_1"], "slowdown_batches" => ["batch_1"],
            "concurrency" => [1, 2], "memory_fraction" => 0.5, "limited_batch" => "limited.toml",
        ),
        "x1_runs" => x1_runs,
    )
    entry = (kind::AbstractString, extra::Pair...) -> Dict{String, Any}(
        "kind" => kind, "ncells" => 30, "max_dt" => 1.0, "first_dt" => 0.05, "keep_step_pattern" => false,
        "parameter_set" => "base", extra...,
    )
    settings = call(
        :report_settings,
        settings_of([entry("css", "confirm_cycles" => 5), entry("breakthrough", "duration" => 100.0, "chunk_duration" => 25.0)]),
        root, repository,
    )
    css, breakthrough = settings.x1_runs
    @test (css.kind, css.ncells, css.length, css.max_dt, css.first_dt, css.keep_step_pattern) == ("css", 30, 1.0, 1.0, 0.05, false)
    @test css.chunk_duration === missing
    @test (breakthrough.length, breakthrough.chunk_duration) == (100.0, 25.0)
    refused = (
        "breakthrough without chunk_duration" => (entry("breakthrough", "duration" => 100.0), ["chunk_duration"]),
        "css with chunk_duration" => (entry("css", "confirm_cycles" => 5, "chunk_duration" => 25.0), ["chunk_duration"]),
        "unknown kind" => (entry("plain"), ["\"plain\"", "css"]),
    )
    @testset "$case" for (case, (x1, named)) in refused
        message = try
            call(:report_settings, settings_of([x1]), root, repository)
            nothing
        catch caught
            caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
        end
        @test message !== nothing && all(name -> occursin(name, message), named)
    end
end

@testset "PF16 (f): the report names X1 runs not measured in memory.csv and x1_makespan.csv, and flags members, from synthetic batches [A2b W13; closed form]" begin
    sandbox = report_sandbox()
    root = mktempdir()
    synthetic_batch(root)
    repository = pkgdir(CO2CaptureAdsorptionModels)
    config = Dict{String, Any}(
        "seed" => 1,
        "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => BLAS.get_num_threads()),
        "report" => Dict{String, Any}(
            "batches" => ["batch_1"], "memory_batches" => ["batch_1"], "slowdown_batches" => ["batch_1"],
            "concurrency" => [1, 2], "memory_fraction" => 0.5,
            "limited_batch" => "experiments/configs/benchmark/batches/k2_single.toml",
        ),
        # Run 1 is measured by cycle_a, run 2 by the probe; no member measured max_dt 0.5 s.
        "x1_runs" => [
            Dict{String, Any}("kind" => "cycle", "ncells" => 10, "max_dt" => 1.0, "first_dt" => 1.0, "keep_step_pattern" => false, "cycles" => 2, "parameter_set" => "base"),
            Dict{String, Any}("kind" => "css", "ncells" => 60, "max_dt" => 1.0, "first_dt" => 1.0, "keep_step_pattern" => false, "parameter_set" => "base", "confirm_cycles" => 5),
            Dict{String, Any}("kind" => "css", "ncells" => 60, "max_dt" => 0.5, "first_dt" => 0.5, "keep_step_pattern" => false, "parameter_set" => "base", "confirm_cycles" => 5),
        ],
    )
    config_path = joinpath(mktempdir(), "report.toml")
    open(io -> TOML.print(io, config), config_path, "w")
    # The report reads the batches from, and writes its run directory into, the same root.
    directory = Base.invokelatest(sandbox_global(sandbox, :main), config_path; root, repository)
    @test realpath(dirname(directory)) == realpath(root)
    table = (file::AbstractString) -> begin
        lines = readlines(joinpath(directory, file))
        header = split(first(lines), ',')
        [Dict(zip(header, split(line, ','))) for line in lines[2:end]]
    end

    members = Dict(row["label"] => row for row in table("members.csv"))
    @test [members[label]["incomplete_output"] for label in ("cycle_a-r1", "cycle_b-r1", "probe-r1")] == ["performance.csv", "", ""]
    # Overheads 10, 12 and 48 s: only the probe's is above twice the median, 12 s.
    @test [members[label]["overhead_above_twice_median"] for label in ("cycle_a-r1", "cycle_b-r1", "probe-r1")] == ["false", "false", "true"]

    # Memory need: run 1 at 1e9 B + 1e6 B × (100 report steps × 1.5) = 1.15e9 B, 13 in
    # 0.5 × 32e9 B; run 2 the probe's 1.5e9 B, 10; run 3 not measured and excluded.
    memory = only(table("memory.csv"))
    # Two distinct state counts, so the fit is measured: through (150, 1.15e9 B) and
    # (300, 1.3e9 B), the probe storing none, 1e9 B + 1e6 B per state (PF16 (i)).
    @test memory["fit_basis"] == "measured"
    @test (memory["fit_points"], memory["fit_ncells"]) == ("2", "10 20")
    @test (parse(Float64, memory["intercept_bytes"]), parse(Float64, memory["slope_bytes_per_state"])) == (1.0e9, 1.0e6)
    @test memory["total_memory_bytes"] == "32000000000"
    @test (memory["limiting_x1_run"], memory["memory_limited_concurrency"]) == ("2", "10")
    @test memory["x1_runs_memory_not_measured"] == "3"
    @test occursin("excludes X1 runs 3", memory["limit_basis"]) && occursin("not measured", memory["limit_basis"])
    makespan = table("x1_makespan.csv")
    @test [row["concurrency"] for row in makespan] == ["1", "2"]
    @test all(row -> row["makespan_s"] == "" && row["memory_limit_basis"] == memory["limit_basis"], makespan)
    # c = 1 has a slowdown and lacks the times of runs 2 and 3; c = 2 lacks both, and both
    # are named. Runs 2 and 3 have no time because no plain cycle measured the cost per
    # report step of their confirmation cycles at N = 60 (X1 plan W9; changed from "runs 3"
    # when W9 made the confirmation cycles count, as EB29 checks, M1). Since M8 the line
    # a + bN through cycle_a's 0.2 s and cycle_b's 0.15 s per report step (N = 10, 20) is
    # tried outside them, but it falls with N and is not positive at N = 60, so there is
    # still no cost (EB29 (M8), (M17)).
    @test makespan[1]["makespan_basis"] == "not measured: no time for X1 runs 2 3"
    @test makespan[2]["makespan_basis"] == "not measured: no slowdown at concurrency 2; no time for X1 runs 2 3"
    @test makespan[1]["within_memory_limit"] == "true"
    @test startswith(read(joinpath(directory, "limited_batch.toml"), String), "# Memory-limited concurrency 10 (memory.csv): excludes X1 runs 3")
    # Every member completed, so none is excluded; X1's runs rest on the stated members.
    @test isempty(table("excluded_members.csv"))
    # The one phase: three members, all completed and none named as excluded (PF16 (h)).
    throughput = only(table("throughput.csv"))
    @test (throughput["members"], throughput["completed_members"], throughput["excluded_members"]) == ("3", "3", "")
    # `members` is the last column; the basis texts before it hold commas, so the field is
    # read from the end of each line.
    projection_lines = readlines(joinpath(directory, "x1_projection.csv"))
    @test last(split(first(projection_lines), ',')) == "members"
    @test length(projection_lines) == 4 && all(
        line -> last(split(line, ',')) == "completed members at concurrency 1 with julia_threads = 1 and blas_threads = 1",
        projection_lines[2:end],
    )

    # The basis of the makespan in each of the four cases.
    basis = (c, measured, not_measured) -> call_sandbox(sandbox, :makespan_basis_text, c, measured, not_measured)
    @test basis(4, true, Int[]) == "all X1 runs"
    @test basis(4, false, Int[]) == "not measured: no slowdown at concurrency 4"
    @test basis(4, true, [2, 5]) == "not measured: no time for X1 runs 2 5"
    @test basis(4, false, [2, 5]) == "not measured: no slowdown at concurrency 4; no time for X1 runs 2 5"
end

@testset "PF16 (g): throughput by workload and concurrency, never across workloads; X1 from completed single-threaded members at concurrency 1; failed members excluded and named [A2b W13; decision 2; closed form]" begin
    sandbox = report_sandbox()
    call = (name, args...) -> call_sandbox(sandbox, name, args...)

    # The workload of a phase: its distinct scripts and configs, sorted.
    record = (script::AbstractString, config::AbstractString) -> Dict{String, Any}("script" => script, "config" => config)
    records = [record("b.jl", "b.toml"), record("a.jl", "a.toml"), record("b.jl", "b.toml")]
    @test call(:phase_workload, records) == "a.jl a.toml; b.jl b.toml"

    # Rows of throughput_rows: batch, phase, workload, c, members, failed, wall (s),
    # completions per hour, busy-window completions per hour. Two probe phases at c = 1
    # (48 and 52 per hour, one of a failed batch), one long workload at c = 1 (6 per
    # hour) and one probe phase at c = 2 (90 per hour, no busy window).
    rows = [
        ("k1_a", 1, "probe", 1, 3, false, 225.0, 48.0, 40.0),
        ("k1_b", 1, "probe", 1, 3, true, 207.0, 52.0, 44.0),
        ("k3", 1, "long", 1, 1, false, 600.0, 6.0, 6.0),
        ("k1_c", 1, "probe", 2, 6, false, 240.0, 90.0, missing),
    ]
    @test isequal(
        call(:throughput_by_workload, rows),
        [
            ("long", 1, 1, 0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0),
            ("probe", 1, 2, 1, 50.0, 48.0, 52.0, 42.0, 40.0, 44.0),
            ("probe", 2, 1, 0, 90.0, 90.0, 90.0, missing, missing, missing),
        ],
    )

    # Members as member_summary gives them, with only the fields used here.
    member = (label::AbstractString; c::Integer = 1, threads::Tuple = (1, 1), wall::Real = 10.0, per_step::Real = 0.25, exitcode::Integer = 0, termsignal::Integer = 0, finished::Bool = true) -> (;
        label, kind = "cycle", ncells = 10, max_dt = 1.0, per_step, per_solve = missing, concurrency = c,
        julia_threads = threads[1], blas_threads = threads[2], exitcode, termsignal, finished, wall,
    )
    @test call(:completed_member, member("ok"))
    @test !call(:completed_member, member("error"; exitcode = 1))
    @test !call(:completed_member, member("killed"; termsignal = 9))
    @test !call(:completed_member, member("unfinished"; finished = false))

    # X1's baseline: of these, only "k4" and "k6_1_1" (concurrency 1, (1, 1), completed).
    members = [
        member("k4"; per_step = 0.5), member("k6_1_1"; per_step = 0.25),
        member("k6_4_1"; threads = (4, 1), per_step = 0.125), member("k6_1_10"; threads = (1, 10), per_step = 0.125),
        member("k1_c2"; c = 2, per_step = 0.125), member("killed"; termsignal = 9, per_step = 0.125),
    ]
    @test [m.label for m in call(:x1_baseline, members)] == ["k4", "k6_1_1"]
    # Warm cost per report step: the median of 0.5 and 0.25 s; over all six members it
    # would be 0.125 s.
    x1 = (; kind = "cycle", ncells = 10, max_dt = 1.0)
    @test call(:warm_cost, x1, call(:x1_baseline, members)) == (; per_unit = 0.375, unit = "report step", basis = "measured")

    # Slowdown from completed members only: at c = 1 the median of 10, 12 and 14 s; at
    # c = 2 the median of 24 and 30 s, the killed member's 3 s and the unfinished
    # member's 2 s left out: 27 / 12. At c = 3 no member completed: no slowdown.
    batch = (id::AbstractString, members::AbstractVector) -> (; id, members)
    batches = [
        batch("c1", [member("a"; wall = 10.0), member("b"; wall = 12.0), member("c"; wall = 14.0)]),
        batch(
            "c2", [
                member("d"; c = 2, wall = 24.0), member("e"; c = 2, wall = 30.0),
                member("f"; c = 2, wall = 3.0, termsignal = 9), member("g"; c = 2, wall = 2.0, finished = false),
            ],
        ),
        batch("c3", [member("h"; c = 3, wall = 5.0, exitcode = 1)]),
    ]
    @test call(:slowdowns, batches) == Dict(1 => 1.0, 2 => 2.25)
    # Each excluded member is named with its reasons.
    @test call(:excluded_member_rows, batches) == [
        ("c2", "f", 2, 0, 9, true, "termsignal=9"),
        ("c2", "g", 2, 0, 0, false, "no_end_time"),
        ("c3", "h", 3, 1, 0, true, "exitcode=1"),
    ]
end

@testset "PF16 (h): completions per hour count only completed members, over the wall time of the whole phase, and name the others [A2b W13, corrected 2026-12-03; closed form]" begin
    sandbox = report_sandbox()
    # The six members on c = 2 slots of PF16: slot 1: 0-64, 64-192, 192-320, 320-512;
    # slot 2: 0-256, 256-768. The member at 64-192 s is killed (signal 9) and the one at
    # 320-512 s exits without an end_time; both held their slot until they exited.
    spawns = [0.0, 0.0, 64.0, 192.0, 256.0, 320.0]
    exits = [64.0, 256.0, 192.0, 320.0, 768.0, 512.0]
    completed = [true, true, false, true, true, false]
    # 4 completions over the whole phase, 768 s: 4 × 3600 / 768 per hour.
    @test Base.invokelatest(sandbox_global(sandbox, :completions_per_hour), spawns, exits; completed) == 18.75
    # The busy window of all members, (0, 512] as in PF16; of the exits in it, those of
    # completed members are at 64, 256 and 320 s: 3 × 3600 / 512.
    @test Base.invokelatest(sandbox_global(sandbox, :busy_completions_per_hour), spawns, exits, 2; completed) == 21.09375
    # No member completed: none per hour.
    @test Base.invokelatest(sandbox_global(sandbox, :completions_per_hour), spawns, exits; completed = falses(6)) == 0
    # One flag too few is refused, naming the three lengths.
    message = try
        Base.invokelatest(sandbox_global(sandbox, :completions_per_hour), spawns, exits; completed = completed[1:5])
        nothing
    catch caught
        caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
    end
    @test message !== nothing && occursin("6, 6 and 5", message)

    # throughput_rows on one batch of two phases: these six members, then one completed
    # member at c = 1 from 800 to 900 s (36 per hour over its window and its wall time).
    member = (label::AbstractString, c::Integer, spawn::Real, exit::Real, termsignal::Integer, finished::Bool) -> (;
        label, concurrency = c, spawn, exit, exitcode = 0, termsignal, finished,
    )
    members = [member("m$k", 2, spawns[k], exits[k], k == 3 ? 9 : 0, k != 6) for k in 1:6]
    push!(members, member("n1", 1, 800.0, 900.0, 0, true))
    record = (phase::Integer, config::AbstractString) -> Dict{String, Any}(
        "phase" => phase, "script" => "experiments/cycle.jl", "config" => config,
    )
    records = [[record(1, "c.toml") for _ in 1:6]; record(2, "d.toml")]
    batch = (; id = "k1", record = Dict{String, Any}("failed" => false, "members" => records), members)
    rows = call_sandbox(sandbox, :throughput_rows, [batch])
    @test rows == [
        ("k1", 1, "experiments/cycle.jl c.toml", 2, 6, false, 768.0, 18.75, 21.09375, 4, "m3 m6"),
        ("k1", 2, "experiments/cycle.jl d.toml", 1, 1, false, 100.0, 36.0, 36.0, 1, ""),
    ]
    # The members left out are those excluded_member_rows names, with their reasons.
    @test split(rows[1][11]) == [row[2] for row in call_sandbox(sandbox, :excluded_member_rows, [batch])]
end

"""
    report_tables(sandbox::Module, root::AbstractString, report::AbstractDict) -> NamedTuple

Run the report's `main` of `sandbox` on the batches in `root` with PF16 (f)'s execution
settings and three X1 runs, and the `[report]` table `report`. Returns the run
directory and a function that reads one of its CSV files as one Dict per row, by
header name (for files whose cells hold no commas).
"""
function report_tables(sandbox::Module, root::AbstractString, report::AbstractDict)
    config = Dict{String, Any}(
        "seed" => 1,
        "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => BLAS.get_num_threads()),
        "report" => report,
        # Run 1 is measured by cycle_a, run 2 by the probe; no member measured max_dt 0.5 s.
        "x1_runs" => [
            Dict{String, Any}("kind" => "cycle", "ncells" => 10, "max_dt" => 1.0, "first_dt" => 1.0, "keep_step_pattern" => false, "cycles" => 2, "parameter_set" => "base"),
            Dict{String, Any}("kind" => "css", "ncells" => 60, "max_dt" => 1.0, "first_dt" => 1.0, "keep_step_pattern" => false, "parameter_set" => "base", "confirm_cycles" => 5),
            Dict{String, Any}("kind" => "css", "ncells" => 60, "max_dt" => 0.5, "first_dt" => 0.5, "keep_step_pattern" => false, "parameter_set" => "base", "confirm_cycles" => 5),
        ],
    )
    config_path = joinpath(mktempdir(), "report.toml")
    open(io -> TOML.print(io, config), config_path, "w")
    directory = Base.invokelatest(
        sandbox_global(sandbox, :main), config_path; root, repository = pkgdir(CO2CaptureAdsorptionModels),
    )
    table = (file::AbstractString) -> begin
        lines = readlines(joinpath(directory, file))
        header = split(first(lines), ',')
        [Dict(zip(header, split(line, ','))) for line in lines[2:end]]
    end
    return (; directory, table)
end

@testset "PF16 (i): memory_fraction required in (0, 1]; a memory fit without memory batches or with one distinct state count is reported as not measured [A2b W13, question 7 (decided 2026-12-03); closed form]" begin
    sandbox = report_sandbox()
    call = (name, args...) -> call_sandbox(sandbox, name, args...)

    # memory_fraction: required, a number in (0, 1]; each refusal names the entry, the
    # value and its unit. An empty memory_batches is accepted.
    root, repository = mktempdir(), mktempdir()
    mkpath(joinpath(root, "batch_1"))
    write(joinpath(root, "batch_1", "batch.toml"), "")
    write(joinpath(repository, "limited.toml"), "")
    x1 = Dict{String, Any}(
        "kind" => "css", "ncells" => 30, "max_dt" => 1.0, "first_dt" => 0.05, "keep_step_pattern" => false,
        "parameter_set" => "base", "confirm_cycles" => 5,
    )
    report_of = (entries::Pair...) -> Dict{String, Any}(
        "report" => merge(
            Dict{String, Any}(
                "batches" => ["batch_1"], "memory_batches" => ["batch_1"], "slowdown_batches" => ["batch_1"],
                "concurrency" => [1, 2], "limited_batch" => "limited.toml",
            ),
            Dict{String, Any}(entries...),
        ),
        "x1_runs" => [x1],
    )
    @test call(:report_settings, report_of("memory_fraction" => 0.75), root, repository).memory_fraction == 0.75
    @test call(:report_settings, report_of("memory_fraction" => 1), root, repository).memory_fraction == 1
    settings = call(:report_settings, report_of("memory_fraction" => 0.75, "memory_batches" => []), root, repository)
    @test isempty(settings.memory_batches) && settings.batches == ["batch_1"]
    refusal = (config::AbstractDict) -> try
        call(:report_settings, config, root, repository)
        nothing
    catch caught
        caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
    end
    absent = report_of()
    delete!(absent["report"], "memory_fraction")
    @testset "memory_fraction = $(repr(value))" for (value, config) in [
            (nothing, absent); [(v, report_of("memory_fraction" => v)) for v in (0, 0.0, -0.25, 1.5, Inf, NaN, true, "0.75")]
        ]
        message = refusal(config)
        @test message !== nothing && occursin("memory_fraction", message) && occursin("got $(repr(value))", message) &&
            occursin("dimensionless", message)
    end

    # Without a fit, a cycle run has no memory need; a Newton-route run still has the
    # probes' maxrss, 2e9 B halfway between 1e9 and 3e9 B (as in PF16 (d)).
    schedule = (; report_steps = 100, calls = 2, total_report_steps = 200)
    cycles = [(; kind = "cycle", ncells = 10, max_dt = 1.0, step_ratio = 1.5, maxrss = missing, per_step = missing, per_solve = missing)]
    memory = call(:run_memory, (; kind = "cycle", ncells = 10, max_dt = 1.0), schedule, missing, cycles)
    @test memory.need === missing && memory.states == 150.0 && startswith(memory.basis, "maxrss fit not measured")
    probe = (ncells::Integer, maxrss::Real) -> (; kind = "css_cost_probe", ncells, max_dt = 1.0, per_solve = 1.0, maxrss, per_step = missing, step_ratio = missing)
    memory = call(:run_memory, (; kind = "css", ncells = 60, max_dt = 1.0), schedule, missing, [probe(30, 1.0e9), probe(90, 3.0e9)])
    @test memory.need == 2.0e9 && memory.states === missing

    # The report on PF16 (f)'s batch with no memory batch: no fit and no total memory, so
    # no limit; run 2 keeps its measured need, runs 1 and 3 are named as not measured.
    report = Dict{String, Any}(
        "batches" => ["batch_1"], "memory_batches" => [], "slowdown_batches" => ["batch_1"], "concurrency" => [1, 2],
        "memory_fraction" => 0.5, "limited_batch" => "experiments/configs/benchmark/batches/k2_single.toml",
    )
    root = mktempdir()
    (; members) = synthetic_batch(root)
    (; directory, table) = report_tables(sandbox, root, report)
    no_total_memory = "not measured: no total memory recorded by a completed member of memory_batches"
    memory = only(table("memory.csv"))
    @test memory["fit_basis"] == "not measured: memory_batches is empty"
    @test (memory["fit_points"], memory["fit_ncells"], memory["intercept_bytes"], memory["slope_bytes_per_state"]) == ("0", "", "", "")
    @test (memory["total_memory_bytes"], memory["memory_fraction"]) == ("", "0.5")
    @test (memory["limiting_x1_run"], memory["limiting_need_bytes"], memory["memory_limited_concurrency"]) == ("", "", "")
    @test memory["x1_runs_memory_not_measured"] == "1 3"
    @test memory["limit_basis"] == no_total_memory
    @test !isfile(joinpath(directory, "limited_batch.toml"))
    @test all(row -> row["within_memory_limit"] == "" && row["memory_limit_basis"] == no_total_memory, table("x1_makespan.csv"))
    projection_lines = readlines(joinpath(directory, "x1_projection.csv"))
    @test occursin("maxrss fit not measured", projection_lines[2]) && !occursin("maxrss fit not measured", projection_lines[3])
    # The report ran to its end.
    @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")

    # A memory batch of two completed members that both stored cycle_a's 150 states: one
    # distinct count, no fit. The total memory is theirs, 32e9 B, so run 2's 1.5e9 B
    # sets the limit, 0.5 × 32e9 / 1.5e9 = 10.67, of which 10 fit; runs 1 and 3 excluded.
    twins = map(("cycle_a-r2", "cycle_a-r3")) do label
        merge(deepcopy(members[1]), Dict{String, Any}("label" => label))
    end
    synthetic_member(root, "batch_2", Dict("batch.toml" => Dict("failed" => false, "members" => collect(twins))))
    merge!(report, Dict{String, Any}("batches" => ["batch_1", "batch_2"], "memory_batches" => ["batch_2"]))
    (; directory, table) = report_tables(sandbox, root, report)
    memory = only(table("memory.csv"))
    @test memory["fit_basis"] ==
        "not measured: distinct stored-state counts of the completed members of memory_batches: 1; the fit needs at least two"
    @test (memory["fit_points"], memory["fit_ncells"], memory["intercept_bytes"], memory["slope_bytes_per_state"]) == ("2", "10", "", "")
    @test memory["total_memory_bytes"] == "32000000000"
    @test (memory["limiting_x1_run"], parse(Float64, memory["limiting_need_bytes"]), memory["memory_limited_concurrency"]) == ("2", 1.5e9, "10")
    @test memory["x1_runs_memory_not_measured"] == "1 3"
    @test memory["limit_basis"] == "excludes X1 runs 1 3: memory not measured"
    @test startswith(
        read(joinpath(directory, "limited_batch.toml"), String),
        "# Memory-limited concurrency 10 (memory.csv): excludes X1 runs 1 3: memory not measured\n",
    )

    # A memory batch of two completed cost probes, which store no states (they write
    # cost.csv, not timing.csv): no state count, no fit. Their total memory, 32e9 B, is
    # still recorded (plan Sec. 5: the limit is empty only without a completed member),
    # so run 2's 1.5e9 B sets the limit, 10 as above; runs 1 and 3 excluded.
    probes = map(("probe-r2", "probe-r3")) do label
        merge(deepcopy(members[3]), Dict{String, Any}("label" => label))
    end
    synthetic_member(root, "batch_3", Dict("batch.toml" => Dict("failed" => false, "members" => collect(probes))))
    merge!(report, Dict{String, Any}("batches" => ["batch_1", "batch_3"], "memory_batches" => ["batch_3"]))
    (; directory, table) = report_tables(sandbox, root, report)
    memory = only(table("memory.csv"))
    @test memory["fit_basis"] ==
        "not measured: distinct stored-state counts of the completed members of memory_batches: 0; the fit needs at least two"
    @test (memory["fit_points"], memory["fit_ncells"], memory["intercept_bytes"], memory["slope_bytes_per_state"]) == ("0", "", "", "")
    @test memory["total_memory_bytes"] == "32000000000"
    @test (memory["limiting_x1_run"], parse(Float64, memory["limiting_need_bytes"]), memory["memory_limited_concurrency"]) == ("2", 1.5e9, "10")
    @test memory["x1_runs_memory_not_measured"] == "1 3"
    @test memory["limit_basis"] == "excludes X1 runs 1 3: memory not measured"
    @test startswith(
        read(joinpath(directory, "limited_batch.toml"), String),
        "# Memory-limited concurrency 10 (memory.csv): excludes X1 runs 1 3: memory not measured\n",
    )
end

"""
    eb29_batch(root::AbstractString) -> String

A synthetic batch `batch_eb29` in `root` of two completed members at concurrency 1 and
thread settings (1, 1), both at N = 20 and `max_dt` = 1 s, with integer-second times from
2026-01-01T00:00:00 (s): a plain cycle (two calls of 100 report steps, the warm one 25 s,
so 0.25 s per report step; load 2 s, build 2 s, compilation 6 s, overhead 10 s; exit at
100 s) and a cost probe (one solve of 20 s, 8 s of it compiling, so 12 s per solve; exit at
60 s, overhead 40 + 8 = 48 s). Returns the batch's run ID.
"""
function eb29_batch(root::AbstractString)
    execution = Dict("julia_threads" => 1, "blas_threads" => 1)
    provenance = Dict("maxrss_bytes" => 1_000_000_000, "total_memory_bytes" => 32_000_000_000, "end_time" => "2026-01-01T00:02:00.000Z")
    timing_header = "index,wall_s,compile_s,recompile_s,gc_s,bytes,ministeps,report_steps,maxrss_bytes\n"
    cycle = synthetic_member(
        root, "eb29_cycle", Dict(
            "config.toml" => Dict("seed" => 1, "execution" => execution, "numerics" => Dict("ncells" => 20, "max_dt" => 1.0)),
            "provenance.toml" => provenance, "load_timing.toml" => Dict("script_start" => 0.0, "loaded" => 2.0, "built" => 4.0),
            "timing.csv" => timing_header * "1,30.0,6.0,0.0,0.0,0,150,100,0\n2,25.0,0.0,0.0,0.0,0,125,100,0\n",
        ),
    )
    probe = synthetic_member(
        root, "eb29_probe", Dict(
            "config.toml" => Dict("seed" => 1, "execution" => execution, "discretisation" => Dict("ncells" => 20, "max_dt" => 1.0)),
            "provenance.toml" => provenance,
            "cost.csv" => "wall_s,compile_s,maxrss_bytes,plain_cycles,newton_iterations,converged\n20.0,8.0,0,3,7,true\n",
        ),
    )
    member = (label::AbstractString, script::AbstractString, exit_time::AbstractString, directory::AbstractString) -> Dict{String, Any}(
        "label" => label, "script" => script, "config" => "configs/$label.toml", "phase" => 1, "concurrency" => 1,
        "exitcode" => 0, "termsignal" => 0, "spawn_time" => "2026-01-01T00:00:00.000Z", "exit_time" => exit_time,
        "run_directory" => directory,
    )
    members = [
        member("cycle20-r1", "experiments/cycle.jl", "2026-01-01T00:01:40.000Z", cycle),
        member("probe20-r1", "experiments/css_cost_probe.jl", "2026-01-01T00:01:00.000Z", probe),
    ]
    synthetic_member(root, "batch_eb29", Dict("batch.toml" => Dict("failed" => false, "members" => members)))
    return "batch_eb29"
end

@testset "EB29: X1 runs scheduled from their own case, Newton runs counting both sets of confirmation cycles, costs at an unmeasured max_dt labelled \"scaled\" [X1 plan W9, Sec. 2.3; questions 14 (b), 15 (b); closed form]" begin
    sandbox = report_sandbox()
    call = (name, args...) -> call_sandbox(sandbox, name, args...)
    root = mktempdir()
    batch = eb29_batch(root)
    repository = pkgdir(CO2CaptureAdsorptionModels)
    entry = (kind::AbstractString, ncells::Integer, max_dt::Real, extra::Pair...) -> Dict{String, Any}(
        "kind" => kind, "ncells" => ncells, "max_dt" => max_dt, "first_dt" => 0.05 * max_dt, "keep_step_pattern" => false,
        extra...,
    )
    # 1: the Table 6 row at 0.07 bar on the Newton route with 5 confirmation cycles per set;
    # 2, 3: base-case plain cycles at 1 s (measured) and 1/2 s (no member); 4: base-case
    # Newton route at 1/2 s (no member of either kind).
    runs = [
        entry("css", 20, 1.0, "stem" => "eb29_t6", "sets" => ["TN", "TT"], "parameter_set" => "table6", "P_L" => 7000.0, "confirm_cycles" => 5, "nonlinear_tolerance" => 1.0e-8, "confirm_nonlinear_tolerance" => 1.0e-10),
        entry("cycle", 20, 1.0, "parameter_set" => "base", "cycles" => 2),
        entry("cycle", 20, 0.5, "parameter_set" => "base", "cycles" => 2),
        entry("css", 20, 0.5, "parameter_set" => "base", "confirm_cycles" => 5),
    ]
    # The run list is a file of its own, named by [report] x1_runs_file (absolute here, so
    # that it lies outside the repository).
    runs_path = joinpath(mktempdir(), "x1_runs.toml")
    open(io -> TOML.print(io, Dict("x1_runs" => runs)), runs_path, "w")
    report = Dict{String, Any}(
        "batches" => [batch], "memory_batches" => [], "slowdown_batches" => [batch], "concurrency" => [1],
        "memory_fraction" => 0.5, "limited_batch" => "experiments/configs/benchmark/batches/k2_single.toml",
        "x1_runs_file" => runs_path,
    )
    config = Dict{String, Any}(
        "seed" => 1, "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => BLAS.get_num_threads()),
        "report" => report,
    )

    # One cycle's report steps, from Mocca's schedule of each case, computed here.
    cycle_steps = (p::Haghpanah2013Parameters, max_dt::Real) -> length(
        Mocca.cycle_schedule(cycle_process(p; ncells = 20, max_dt, first_dt = 0.05 * max_dt, keep_step_pattern = false))[2],
    )
    base = haghpanah2013_parameters()
    n_t6 = cycle_steps(haghpanah2013_parameters(table6_operating(7000.0)), 1.0)
    n_1, n_05 = cycle_steps(base, 1.0), cycle_steps(base, 0.5)
    # The Table 6 cycle differs in length from the base cycle, so the check below can tell them apart.
    @test n_t6 != n_1

    settings = call(:report_settings, config, root, repository)
    t6 = settings.x1_runs[1]
    @test (t6.kind, t6.stem, t6.sets, t6.parameter_set, t6.P_L, t6.confirm_cycles) == ("css", "eb29_t6", ["TN", "TT"], "table6", 7000.0, 5)
    @test (t6.nonlinear_tolerance, t6.confirm_nonlinear_tolerance) == (1.0e-8, 1.0e-10)
    @test settings.x1_runs[2].P_L === missing && settings.x1_runs[2].confirm_cycles === missing
    @test settings.x1_runs[4].nonlinear_tolerance === missing && settings.x1_runs[4].confirm_nonlinear_tolerance === missing
    # The Newton solve is one call, followed by C cycles on Newton's own steps and C on the
    # scheduled steps (question 14; default 5).
    @test call(:x1_schedule, t6, t6.parameters) == (; report_steps = n_t6, calls = 1 + 2 * 5, total_report_steps = 10 * n_t6)

    config_path = joinpath(mktempdir(), "report.toml")
    open(io -> TOML.print(io, config), config_path, "w")
    directory = Base.invokelatest(sandbox_global(sandbox, :main), config_path; root, repository)
    lines = readlines(joinpath(directory, "x1_projection.csv"))
    header = split(first(lines), ',')
    # The columns up to memory_basis hold no commas.
    k = findfirst(==("memory_basis"), header) - 1
    rows = [Dict(zip(header[1:k], split(line, ',')[1:k])) for line in lines[2:end]]
    @test length(rows) == 4
    number = (row, name) -> parse(Float64, row[name])
    integer = (row, name) -> parse(Int, row[name])

    # Run 1: its own cycle; probe 12 s per solve plus 0.25 s per report step of the 10
    # confirmation cycles, after the probe's overhead of 48 s.
    row = rows[1]
    @test (row["stem"], row["sets"], row["parameter_set"], number(row, "P_L_Pa"), integer(row, "confirm_cycles")) == ("eb29_t6", "TN TT", "table6", 7000.0, 5)
    @test (integer(row, "report_steps_largest_call"), integer(row, "calls"), integer(row, "report_steps_total")) == (n_t6, 11, 10 * n_t6)
    @test (number(row, "warm_cost_s"), row["warm_cost_per"], row["basis"]) == (12.0, "solve", "measured")
    @test (number(row, "confirm_warm_cost_per_report_step_s"), row["confirm_basis"]) == (0.25, "measured")
    @test number(row, "time_at_concurrency_1_s") == 48.0 + (12.0 + 0.25 * (10 * n_t6))
    # The question 14 (b) fallback cycles are not counted, and the row says so.
    @test occursin("fallback", row["not_counted"]) && occursin("not counted", row["not_counted"])

    # Run 2: measured at its max_dt; 2 cycles of the base schedule after the cycle's 10 s.
    row = rows[2]
    @test (integer(row, "calls"), integer(row, "report_steps_total"), row["basis"], row["not_counted"]) == (2, 2 * n_1, "measured", "")
    @test number(row, "time_at_concurrency_1_s") == 10.0 + 0.25 * (2 * n_1)

    # Run 3: no member at 1/2 s; the cost per report step at 1 s, scaled by its own report steps.
    row = rows[3]
    @test row["basis"] == "scaled from max_dt = 1.0 s (measured there)"
    @test number(row, "time_at_concurrency_1_s") == 10.0 + 0.25 * (2 * n_05)

    # Run 4: the solve scaled by the report steps of one cycle at 1/2 s over those at 1 s,
    # the confirmation cycles by the cost per report step at 1 s.
    row = rows[4]
    @test row["basis"] == "scaled from max_dt = 1.0 s (measured there)" && row["confirm_basis"] == row["basis"]
    @test number(row, "warm_cost_s") == 12.0 * (n_05 / n_1)
    @test number(row, "time_at_concurrency_1_s") == 48.0 + (12.0 * (n_05 / n_1) + 0.25 * (10 * n_05))

    # The makespan names the scaled runs.
    makespan = only(readlines(joinpath(directory, "x1_makespan.csv"))[2:end])
    @test endswith(makespan, ",all X1 runs; scaled: X1 runs 3 4")
    @test call(:makespan_basis_text, 1, true, Int[], [3, 4]) == "all X1 runs; scaled: X1 runs 3 4"
    @test call(:makespan_basis_text, 1, true, [2], [3, 4]) == "not measured: no time for X1 runs 2"

    # A departure multiplies the case's input: t_ads halved at the Table 6 row.
    tm = call(:x1_run_settings, Dict("x1_runs" => [merge(runs[1], Dict("departures" => Dict("operating" => Dict("t_ads" => 0.5))))]))
    @test only(tm).parameters.operating.t_ads == 0.5 * table6_operating(7000.0).t_ads

    # Refused: a Newton run without confirm_cycles, P_L on the base case, a run without
    # parameter_set, and a config with both an inline list and x1_runs_file.
    refusal = (config::AbstractDict) -> try
        call(:x1_run_settings, config)
        nothing
    catch caught
        caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
    end
    @testset "refused: $case" for (case, x1, named) in (
            ("css without confirm_cycles", entry("css", 20, 1.0, "parameter_set" => "base"), ["confirm_cycles"]),
            ("P_L on the base case", entry("cycle", 20, 1.0, "parameter_set" => "base", "P_L" => 7000.0, "cycles" => 2), ["P_L"]),
            ("no parameter_set", entry("cycle", 20, 1.0, "cycles" => 2), ["parameter_set"]),
            ("confirm_cycles on a plain cycle", entry("cycle", 20, 1.0, "parameter_set" => "base", "cycles" => 2, "confirm_cycles" => 5), ["confirm_cycles"]),
        )
        message = refusal(Dict("x1_runs" => [x1]))
        @test message !== nothing && all(name -> occursin(name, message), named)
    end
    message = refusal(Dict("x1_runs" => runs, "report" => Dict("x1_runs_file" => runs_path)))
    @test message !== nothing && occursin("x1_runs_file", message) && occursin("[[x1_runs]]", message)
end

@testset "EB29 (M8): cost per report step and per Newton solve across N, a + bN by least squares over the measured grids, applied outside them and labelled \"scaled\" [X1 plan W9; question 15 (b), M8; closed form]" begin
    sandbox = report_sandbox()
    call = (name, args...) -> call_sandbox(sandbox, name, args...)
    member = (kind::AbstractString, ncells::Integer, max_dt::Real; per_step = missing, per_solve = missing) -> (; kind, ncells, max_dt, per_step, per_solve, maxrss = 1.0e9, step_ratio = missing)
    # Plain cycles at max_dt 1 s: per report step 4 s at N = 8, 8 and 10 s at N = 16 (median
    # 9 s) and 8 s at N = 24. Over the grid medians the least-squares line is 3 + 0.25 N
    # (x̄ = 16, ȳ = 7, slope 32/128): 13 s at N = 40 and 4 s at N = 4, neither the line
    # through the end grids (2 + 0.25 N) nor the fit over all four members (3.5 + 0.25 N).
    # One plain cycle at 1/2 s (N = 16, 3 s), one grid: no fit there. Cost probes at 1 s:
    # 4 s per solve at N = 8 and 8 s at N = 24, the line 2 + 0.25 N.
    members = [
        member("cycle", 8, 1.0; per_step = 4.0), member("cycle", 16, 1.0; per_step = 8.0),
        member("cycle", 16, 1.0; per_step = 10.0), member("cycle", 24, 1.0; per_step = 8.0),
        member("cycle", 16, 0.5; per_step = 3.0),
        member("css_cost_probe", 8, 1.0; per_solve = 4.0), member("css_cost_probe", 24, 1.0; per_solve = 8.0),
    ]
    per_step = (m::NamedTuple) -> m.per_step
    plain = (ncells::Integer, max_dt::Real) -> (; kind = "cycle", ncells, max_dt)
    unchanged = (d::Real) -> 1
    fit_basis = "scaled in N: a + bN least squares over N = 8 16 24"
    @test call(:scaled_value, plain(40, 1.0), members, per_step, unchanged) == (; value = 13.0, basis = fit_basis)
    @test call(:scaled_value, plain(4, 1.0), members, per_step, unchanged) == (; value = 4.0, basis = fit_basis)
    # Within the measured grids: measured, or interpolated between the nearest two.
    @test call(:scaled_value, plain(16, 1.0), members, per_step, unchanged) == (; value = 9.0, basis = "measured")
    @test call(:scaled_value, plain(12, 1.0), members, per_step, unchanged) == (; value = 6.5, basis = "interpolated")
    # At 1/2 s: N = 16 measured there; N = 40 not, and one grid gives no fit, so the fit at
    # 1 s scaled across max_dt (here by a ratio of 2).
    @test call(:scaled_value, plain(16, 0.5), members, per_step, unchanged) == (; value = 3.0, basis = "measured")
    @test call(:scaled_value, plain(40, 0.5), members, per_step, (d::Real) -> 2) ==
        (; value = 26.0, basis = "scaled from max_dt = 1.0 s ($fit_basis there)")

    # The Newton route at N = 40: the solve on the probes' line, 12 s, plus 13 s per report
    # step of the plain cycles × the 1000 report steps of its confirmation cycles.
    css = (; kind = "css", ncells = 40, max_dt = 1.0)
    schedule = (; report_steps = 100, calls = 11, total_report_steps = 1000)
    time = call(:x1_warm_time, css, schedule, members)
    @test (time.cost, time.basis) == (12.0, "scaled in N: a + bN least squares over N = 8 24")
    @test (time.confirm_cost, time.confirm_basis) == (13.0, fit_basis)
    @test time.warm == 12.0 + 13.0 * 1000 && time.scaled
    # Memory is not fitted (M8 is about cost): the probes' maxrss stays not measured at N = 40.
    memory = call(:run_memory, css, schedule, missing, members)
    @test memory.need === missing && occursin("not measured", memory.basis)

end

@testset "EB29 (M17): a falling a + bN cost line, or a predicted cost of zero or less, gives no cost [X1 plan W9; M8, M17; closed form]" begin
    sandbox = report_sandbox()
    call = (name, args...) -> call_sandbox(sandbox, name, args...)
    member = (ncells::Integer, per_step::Real) -> (; kind = "cycle", ncells, max_dt = 1.0, per_step, per_solve = missing, maxrss = 1.0e9, step_ratio = missing)
    per_step = (m::NamedTuple) -> m.per_step
    plain = (ncells::Integer) -> (; kind = "cycle", ncells, max_dt = 1.0)
    unchanged = (d::Real) -> 1
    scaled = (members::AbstractVector, ncells::Integer) -> call(:scaled_value, plain(ncells), members, per_step, unchanged)
    over = "a + bN least squares over N = 8 24"

    # Per report step 0.25 s at N = 8 and 0.125 s at N = 24: the line 0.3125 − N / 128
    # falls with N (b < 0). At N = 32 it is still positive, 0.0625 s, which the rule before
    # M17 accepted as "scaled"; it is not measured, with that reason, and no other.
    falling = [member(8, 0.25), member(24, 0.125)]
    result = scaled(falling, 32)
    @test result.value === missing && startswith(result.basis, "not measured") && occursin("falls with N", result.basis)
    @test !occursin("not positive", result.basis)
    # At N = 40 (zero) and 48 (below zero) it is also not positive: both reasons are named.
    @testset "falling and not positive at N = $ncells" for ncells in (40, 48)
        result = scaled(falling, ncells)
        @test result.value === missing && startswith(result.basis, "not measured")
        @test occursin("falls with N", result.basis) && occursin("not positive", result.basis)
    end
    # Within the measured grids the line is not used: interpolation, as before (M17 is
    # about M8's a + bN fit only).
    @test scaled(falling, 16) == (; value = 0.1875, basis = "interpolated")
    # M20: when M17 rejects the line at the run's own max_dt, question 15 (b)'s fallback to
    # the nearest other max_dt is kept. The same falling pair at 1 s and, at 2 s, 0.25 s at
    # N = 8 and 1.25 s at N = 24, the rising line −0.25 + N / 16, 1.75 s at N = 32; with
    # 2 report steps at 1 s for each at 2 s, 3.5 s, "scaled from max_dt = 2.0 s".
    at_dt = (ncells::Integer, max_dt::Real, per_step::Real) -> merge(member(ncells, per_step), (; max_dt))
    two_dts = [falling; at_dt(8, 2.0, 0.25); at_dt(24, 2.0, 1.25)]
    doubled = (d::Real) -> 2
    @test call(:scaled_value, plain(32), two_dts, per_step, doubled) ==
        (; value = 3.5, basis = "scaled from max_dt = 2.0 s (scaled in N: $over there)")

    # A rising line, 0.25 s at N = 8 and 1.25 s at N = 24, is −0.25 + N / 16: zero at
    # N = 4 and below zero at N = 2 (downward extrapolation), not measured for that
    # reason alone; at N = 40 it is 2.25 s, "scaled".
    rising = [member(8, 0.25), member(24, 1.25)]
    @testset "rising and not positive at N = $ncells" for ncells in (4, 2)
        result = scaled(rising, ncells)
        @test result.value === missing && startswith(result.basis, "not measured")
        @test occursin("not positive", result.basis) && !occursin("falls with N", result.basis)
    end
    @test scaled(rising, 40) == (; value = 2.25, basis = "scaled in N: $over")
    # A flat line (b = 0) does not fall: 0.25 s at N = 40, "scaled".
    @test scaled([member(8, 0.25), member(24, 0.25)], 40) == (; value = 0.25, basis = "scaled in N: $over")
end

# The isolated git environment of test/runs.jl (PF15), for the launcher's git checks of
# the X1 batches the report writes.
const EB29_GIT_ENV = (
    "GIT_CONFIG_GLOBAL" => "/dev/null", "GIT_CONFIG_NOSYSTEM" => "1", "GIT_DIR" => nothing,
    "GIT_WORK_TREE" => nothing, "GIT_INDEX_FILE" => nothing, "GIT_OBJECT_DIRECTORY" => nothing,
    "GIT_ALTERNATE_OBJECT_DIRECTORIES" => nothing, "GIT_COMMON_DIR" => nothing,
)

@testset "EB29 (M4): one X1 batch per set in the report's run directory, at the memory-limited concurrency of the cycle and breakthrough runs, with a concurrency-1 phase for the Newton runs above it [X1 plan W9, M4; A2b plan Sec. 5; closed form]" begin
    sandbox = report_sandbox()
    call = (name, args...) -> call_sandbox(sandbox, name, args...)
    root = mktempdir()
    (; members) = synthetic_batch(root)
    # Two more cost probes at 1 s (copies of PF16 (f)'s probe): N = 30 with maxrss 1e9 B and
    # N = 90 with maxrss 2e10 B.
    probes = map(((30, 1_000_000_000), (90, 20_000_000_000))) do (ncells, maxrss)
        directory = joinpath(root, "probe_n$ncells")
        cp(members[3]["run_directory"], directory)
        config = TOML.parsefile(joinpath(directory, "config.toml"))
        config["discretisation"]["ncells"] = ncells
        open(io -> TOML.print(io, config), joinpath(directory, "config.toml"), "w")
        provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
        provenance["maxrss_bytes"] = maxrss
        open(io -> TOML.print(io, provenance), joinpath(directory, "provenance.toml"), "w")
        merge(deepcopy(members[3]), Dict{String, Any}("label" => "probe_n$ncells-r1", "run_directory" => directory))
    end
    synthetic_member(root, "batch_m4", Dict("batch.toml" => Dict("failed" => false, "members" => collect(probes))))
    # Throughput at several concurrencies (M18): one workload, every member a copy of
    # cycle_a's record spawned at the batch start, completing at `exit` s; phases at c ≥ 2
    # only, so that X1's concurrency-1 baseline is unchanged. Completions per hour: n ×
    # 3600 / exit. "batch_tp_memory": c = 2, 2 members at 3600 s (2 per hour), and c = 64, 2
    # at 1800 s (4 per hour): the highest at 64, above the memory limit. "batch_tp_cap": c =
    # 2, 2 at 900 s (8 per hour), c = 3, 3 at 1800 s (6 per hour), c = 64, 2 at 1800 s (4
    # per hour): the highest at 2, below it. "batch_tp_single": c = 2 only, 2 at 3600 s; one
    # concurrency, so no concurrency of highest throughput (M20).
    throughput_batch = (name::AbstractString, phases::AbstractVector) -> begin
        records = Dict{String, Any}[]
        for (phase, (c, n, exit)) in enumerate(phases), k in 1:n
            push!(
                records,
                merge(
                    deepcopy(members[1]), Dict{String, Any}(
                        "label" => "tp_p$(phase)-r$k", "config" => "configs/tp.toml", "phase" => phase, "concurrency" => c,
                        "exit_time" => string(DateTime(2026, 1, 1) + Second(exit), ".000Z"),
                    ),
                ),
            )
        end
        synthetic_member(root, name, Dict("batch.toml" => Dict("failed" => false, "members" => records)))
    end
    throughput_batch("batch_tp_memory", [(2, 2, 3600), (64, 2, 1800)])
    throughput_batch("batch_tp_cap", [(2, 2, 900), (3, 3, 1800), (64, 2, 1800)])
    throughput_batch("batch_tp_single", [(2, 2, 3600)])
    repository = pkgdir(CO2CaptureAdsorptionModels)
    committed = (stem::AbstractString) -> join(["experiments", "configs", "x1", stem * ".toml"], '/')
    scripts = Dict("breakthrough" => "experiments/breakthrough.jl", "cycle" => "experiments/cycle.jl", "css" => "experiments/css_cycle.jl")
    entry = (stem::AbstractString, kind::AbstractString, ncells::Integer, sets::AbstractVector, config::Any, extra::Pair...) -> begin
        run = Dict{String, Any}(
            "stem" => stem, "sets" => sets, "kind" => kind, "ncells" => ncells, "max_dt" => 1.0, "first_dt" => 1.0,
            "keep_step_pattern" => false, "parameter_set" => "base", extra...,
        )
        config === nothing || merge!(run, Dict("script" => scripts[kind], "config" => committed(config)))
        run
    end
    # Committed FP configs stand in for the run configs: the report checks only that they
    # exist, and the launcher that they are tracked and unique.
    runs = [
        entry("m4_bt", "breakthrough", 10, ["SB"], "x1_fp_bt_n800_dt8_tol1e-6", "duration" => 200.0, "chunk_duration" => 60.0),
        entry("m4_cycle", "cycle", 10, ["SC", "SB"], "x1_fp_plain_n400_dt8_tol1e-6", "cycles" => 2),
        entry("m4_newton_fits", "css", 30, ["SC"], "x1_fp_newton_n30_dt1_tol1e-6", "confirm_cycles" => 1),
        entry("m4_newton_alone", "css", 60, ["SC"], "x1_fp_newton_n30_dt1_tol1e-8", "confirm_cycles" => 1),
        entry("m4_newton_unmeasured", "css", 120, ["SC"], "x1_fp_newton_n30_dt1_tol1e-10", "confirm_cycles" => 1),
        entry("m4_newton_big", "css", 90, ["SC"], "x1_fp_newton_n400_dt8_tol1e-6", "confirm_cycles" => 1),
        entry("m4_pending", "cycle", 20, ["SD"], nothing, "cycles" => 2),
    ]
    runs_path = joinpath(mktempdir(), "x1_runs.toml")
    open(io -> TOML.print(io, Dict("x1_runs" => runs)), runs_path, "w")
    report = (throughput::AbstractString) -> begin
        config = Dict{String, Any}(
            "seed" => 1, "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => BLAS.get_num_threads()),
            "report" => Dict{String, Any}(
                "batches" => ["batch_1", "batch_m4", throughput], "memory_batches" => ["batch_1"], "slowdown_batches" => ["batch_1"],
                "concurrency" => [1], "memory_fraction" => 0.5,
                "limited_batch" => "experiments/configs/benchmark/batches/k2_single.toml", "x1_runs_file" => runs_path,
            ),
        )
        config_path = joinpath(mktempdir(), "report.toml")
        open(io -> TOML.print(io, config), config_path, "w")
        Base.invokelatest(sandbox_global(sandbox, :main), config_path; root, repository)
    end
    table = (directory::AbstractString, file::AbstractString) -> begin
        lines = readlines(joinpath(directory, file))
        header = split(first(lines), ',')
        [Dict(zip(header, split(line, ','))) for line in lines[2:end]]
    end
    # Memory binds: the highest throughput is at 64, above the memory limit.
    directory = report("batch_tp_memory")

    # Needs on the fit 1e9 B + 1e6 B per state (PF16 (f)) in 0.5 × 32e9 B = 16e9 B: run 1,
    # 60 report steps per call and no breakthrough ratio (a lower bound), 1.06e9 B; runs 2
    # and 7, one base cycle at 1 s × 1.5 ministeps per report step; the Newton runs the
    # probes' maxrss: 1e9 B at N = 30, 1.5e9 B at N = 60, 2e10 B at N = 90, none above 90.
    o = haghpanah2013_parameters().operating
    n_1 = sum(t -> ceil(Int, t / 1.0), (o.t_press, o.t_ads, o.t_bd, o.t_evac))
    budget = 0.5 * 32.0e9
    fits = (need::Real) -> floor(Int, budget / need)
    limits = [fits(1.0e9 + 1.0e6 * 60), fits(1.0e9 + 1.0e6 * 1.5 * n_1), fits(1.0e9), fits(1.5e9), missing, fits(2.0e10), fits(1.0e9 + 1.0e6 * 1.5 * n_1)]
    # The concurrency is set by the cycle and breakthrough runs alone; the first of the
    # lowest, run 2, names it.
    c = min(limits[1], limits[2], limits[7])
    @test c == limits[2] && limits[1] > c
    # The test's needs place the Newton runs as intended: run 3 fits at c, run 4 does not,
    # run 6 does not fit even alone.
    @test limits[3] >= c > limits[4] >= 1 && limits[6] == 0

    # The throughput cap (M18) is above c, so memory binds.
    @test c < 64
    batch_rows = table(directory, "x1_batches.csv")
    @test [row["set"] for row in batch_rows] == ["SB", "SC", "SD"]
    @test all(row -> row["concurrency"] == string(c) && row["limiting_x1_run"] == "2", batch_rows)
    @test all(row -> (row["memory_limited_concurrency"], row["best_throughput_concurrency"], row["concurrency_bound"]) == (string(c), "64", "memory"), batch_rows)
    @test all(row -> occursin("memory-limited concurrency $c (", row["concurrency_basis"]) && occursin("highest measured throughput 64 (", row["concurrency_basis"]), batch_rows)
    @test [(row["batch_config"], row["runs"], row["runs_alone"], row["runs_excluded"], row["stems_without_config"]) for row in batch_rows] ==
        [("x1_sb.toml", "1", "", "", ""), ("x1_sc.toml", "2 3", "5 4", "6", ""), ("", "", "", "", "m4_pending")]
    @test isempty(batch_rows[1]["reason"]) && isempty(batch_rows[2]["reason"]) && occursin("not written", batch_rows[3]["reason"])
    # memory.csv keeps its limit over all X1 runs with a measured need (PF16): the Newton
    # run at N = 90 that does not fit alone.
    memory = let lines = readlines(joinpath(directory, "memory.csv"))
        Dict(zip(split(lines[1], ','), split(lines[2], ',')))
    end
    @test (memory["limiting_x1_run"], memory["memory_limited_concurrency"]) == ("6", "0")
    @test !isfile(joinpath(directory, "limited_batch.toml"))

    member_of = (k::Integer) -> Dict{String, Any}("script" => runs[k]["script"], "config" => runs[k]["config"], "replicates" => 1)
    expected = Dict(
        "x1_sb.toml" => Dict{String, Any}("seed" => 1, "prepare" => true, "phases" => [Dict{String, Any}("concurrency" => c, "members" => [member_of(1)])]),
        # Longest first in each phase: plain cycles, then Newton, then breakthroughs; N
        # descending.
        "x1_sc.toml" => Dict{String, Any}(
            "seed" => 1, "prepare" => true, "phases" => [
                Dict{String, Any}("concurrency" => c, "members" => [member_of(2), member_of(3)]),
                Dict{String, Any}("concurrency" => 1, "members" => [member_of(5), member_of(4)]),
            ],
        ),
    )
    @test sort!(filter(name -> startswith(name, "x1_") && endswith(name, ".toml"), readdir(directory))) == sort!(collect(keys(expected)))
    launcher = Module(gensym(:launcher))
    Base.include(launcher, joinpath(repository, "experiments", "launch.jl"))
    @testset "$name" for (name, batch) in expected
        path = joinpath(directory, name)
        @test TOML.parsefile(path) == batch
        text = read(path, String)
        # The comment names the concurrency and its basis, the runs alone and those left out.
        @test startswith(text, "# X1 set $(name == "x1_sb.toml" ? "SB" : "SC"): $c at once")
        name == "x1_sc.toml" && @test occursin("m4_newton_alone", text) && occursin("m4_newton_unmeasured", text) &&
            occursin("m4_newton_big", text)
        # launch.jl resolves scripts and configs in the repository, so it is run from there.
        @test occursin("\n# Run from the repository root: julia --project experiments/launch.jl ", text)
        # EB23: the launcher accepts the batch as written.
        phases = withenv(() -> call_sandbox(launcher, :batch_plan, TOML.parsefile(path), repository), EB29_GIT_ENV...)
        @test [length(phase.members) for phase in phases] == [length(phase["members"]) for phase in batch["phases"]]
    end

    # The concurrency and set split as functions: no total memory, no batches; a cycle or
    # breakthrough without a measured need is left out of the concurrency and named.
    kinds = (kinds::AbstractVector) -> [(; kind, stem = "r$k", sets = ["S"], config = "c$k.toml", script = "s.jl", ncells = 10, max_dt = 1.0, nonlinear_tolerance = missing) for (k, kind) in enumerate(kinds)]
    @test isequal(call(:batch_concurrency, kinds(["cycle", "css"]), [missing, 3]).concurrency, missing)
    measured = call(:batch_concurrency, kinds(["cycle", "breakthrough", "css"]), [missing, 4, 2])
    @test (measured.concurrency, measured.limiting) == (4, 2) && occursin("excludes X1 runs 1", measured.basis)
    plan = only(call(:x1_set_batches, kinds(["cycle", "css", "css", "css"]), [4, 4, 3, 0], 4))
    @test (plan.set, plan.runs, plan.runs_alone, plan.runs_excluded, plan.stems_without_config) == ("S", [1, 2], [3], [4], String[])
    @test isempty(only(call(:x1_set_batches, kinds(["cycle"]), [missing], missing)).runs)
    # A set of Newton runs none of which fits at c has only the concurrency-1 phase, and its
    # first comment line says so instead of "c at once".
    newton_only = only(call(:x1_set_batches, kinds(["css", "css"]), [3, missing], 4))
    @test (newton_only.runs, newton_only.runs_alone, newton_only.reason) == (Int[], [1, 2], "")
    text = call(:x1_batch_text, newton_only, kinds(["css", "css"]), 4, (; basis = "basis-C"), 1)
    @test startswith(text, "# X1 set S: no run fits at 4; one at a time (x1_batches.csv: basis-C)")
    @test TOML.parse(text)["phases"] ==
        [Dict{String, Any}("concurrency" => 1, "members" => [Dict{String, Any}("script" => "s.jl", "config" => "c$k.toml", "replicates" => 1) for k in 1:2])]

    # The throughput cap binds (M18): the highest throughput is at 2, below the memory
    # limit c, so every set's batch runs at 2, and the Newton runs that fit at 2, runs 3
    # (N = 30) and 4 (N = 60), run in its first phase, N descending; run 5 (no measured
    # need) runs alone and run 6 (does not fit alone) is left out, as before.
    @test limits[3] >= 2 && limits[4] >= 2 && 2 < c
    capped = report("batch_tp_cap")
    capped_rows = table(capped, "x1_batches.csv")
    @test all(row -> (row["concurrency"], row["memory_limited_concurrency"], row["best_throughput_concurrency"], row["concurrency_bound"]) == ("2", string(c), "2", "throughput"), capped_rows)
    @test all(row -> occursin("memory-limited concurrency $c (", row["concurrency_basis"]) && occursin("highest measured throughput 2 (", row["concurrency_basis"]), capped_rows)
    @test [(row["batch_config"], row["runs"], row["runs_alone"], row["runs_excluded"], row["stems_without_config"]) for row in capped_rows] ==
        [("x1_sb.toml", "1", "", "", ""), ("x1_sc.toml", "2 4 3", "5", "6", ""), ("", "", "", "", "m4_pending")]
    @test TOML.parsefile(joinpath(capped, "x1_sb.toml"))["phases"] == [Dict{String, Any}("concurrency" => 2, "members" => [member_of(1)])]
    @test TOML.parsefile(joinpath(capped, "x1_sc.toml"))["phases"] == [
        Dict{String, Any}("concurrency" => 2, "members" => [member_of(2), member_of(4), member_of(3)]),
        Dict{String, Any}("concurrency" => 1, "members" => [member_of(5)]),
    ]
    @test startswith(read(joinpath(capped, "x1_sc.toml"), String), "# X1 set SC: 2 at once")
    # memory.csv's limit does not change with the cap.
    @test (only(table(capped, "memory.csv"))["memory_limited_concurrency"]) == "0"

    # No workload at two or more concurrencies (M18, M20 (d)): the cap is not measured, so
    # no set gets a batch, and the basis says so.
    single = report("batch_tp_single")
    single_rows = table(single, "x1_batches.csv")
    @test [row["set"] for row in single_rows] == ["SB", "SC", "SD"]
    @test all(row -> (row["batch_config"], row["concurrency"], row["best_throughput_concurrency"], row["concurrency_bound"]) == ("", "", "", ""), single_rows)
    @test all(row -> (row["memory_limited_concurrency"], row["limiting_x1_run"]) == (string(c), "2"), single_rows)
    @test all(row -> row["reason"] == "not written: no batch concurrency of at least 1; see concurrency_basis", single_rows[1:2])
    @test startswith(single_rows[3]["reason"], "not written")
    @test all(row -> startswith(row["concurrency_basis"], "not measured: no concurrency of highest measured throughput"), single_rows)
    @test !any(row -> occursin("no memory-limited concurrency", row["concurrency_basis"]), single_rows)
    @test isempty(filter(name -> startswith(name, "x1_") && endswith(name, ".toml"), readdir(single)))
end

@testset "EB29 (M18): the X1 batch concurrency is the smaller of the memory limit and the concurrency of highest measured throughput [X1 plan W9, M4, M18; closed form]" begin
    sandbox = report_sandbox()
    call = (name, args...) -> call_sandbox(sandbox, name, args...)
    # Rows of throughput_by_workload: workload, c, phases, failed phases, median, smallest
    # and largest completions per hour, the same over busy windows. "probe" at c = 1, 2, 4
    # (50, 90, 70 per hour): highest at 2. "long" at c = 1 only: one concurrency says
    # nothing about the best one, so it is not used (if it were, the cap would be 1).
    row = (workload::AbstractString, c::Integer, rate::Real) -> (workload, c, 2, 0, rate, rate, rate, missing, missing, missing)
    probe = [row("probe", 1, 50.0), row("probe", 2, 90.0), row("probe", 4, 70.0)]
    long = [row("long", 1, 6.0)]
    # "sweep" at c = 1, 8, 16 (10, 40, 40 per hour): highest at 8 and 16, the smaller, 8.
    sweep = [row("sweep", 1, 10.0), row("sweep", 8, 40.0), row("sweep", 16, 40.0)]
    best = (rows::AbstractVector) -> call(:throughput_concurrency, rows)
    @test best(vcat(long, probe)).concurrency == 2
    @test best(vcat(long, sweep)).concurrency == 8
    # Workloads are never compared with each other: each gives its own best concurrency,
    # and the smallest of those is taken.
    @test best(vcat(long, probe, sweep)).concurrency == 2
    # No workload at two or more concurrencies: not measured, and so no batch concurrency.
    none = best(long)
    @test none.concurrency === missing && startswith(none.basis, "not measured")
    @test best(Tuple[]).concurrency === missing

    # Synthetic bases that name neither memory nor throughput, so that the basis of
    # capped_concurrency is seen to name what is missing itself.
    memory = (c::Union{Missing, Integer}) -> (; concurrency = c, limiting = c === missing ? missing : 2, basis = "basis-M")
    throughput = (c::Union{Missing, Integer}) -> (; concurrency = c, basis = "basis-T")
    capped = (m::Union{Missing, Integer}, t::Union{Missing, Integer}) -> call(:capped_concurrency, memory(m), throughput(t))
    # The cap binds; memory binds; both equal.
    limits = capped(12, 2)
    @test (limits.concurrency, limits.memory_concurrency, limits.throughput_concurrency, limits.bound, limits.limiting) == (2, 12, 2, "throughput", 2)
    limits = capped(12, 64)
    @test (limits.concurrency, limits.memory_concurrency, limits.throughput_concurrency, limits.bound) == (12, 12, 64, "memory")
    @test capped(8, 8).concurrency == 8 && capped(8, 8).bound == "memory and throughput"
    # Either not measured: no concurrency, and the basis names what is missing; the bases
    # hold no comma, since x1_batches.csv is written without quoting.
    @testset "not measured: memory $m, throughput $t" for (m, t) in ((missing, 4), (4, missing), (missing, missing))
        limits = capped(m, t)
        @test limits.concurrency === missing && startswith(limits.basis, "not measured")
        @test occursin("no memory-limited concurrency (basis-M)", limits.basis) == (m === missing)
        @test occursin("no concurrency of highest measured throughput (basis-T)", limits.basis) == (t === missing)
        @test occursin("basis-M", limits.basis) == (m === missing) && occursin("basis-T", limits.basis) == (t === missing)
    end
    @test !occursin(',', capped(12, 2).basis) && !occursin(',', best(probe).basis)
end
