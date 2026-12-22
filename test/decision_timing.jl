# Test CL22 of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W21b): the decision-timing
# script experiments/decision_timing.jl on its smoke config (N = 5 controller, NoCorrection),
# and the snapshot tool tools/decision_timing_snapshot.jl. Runs write only under temporary
# results roots.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(DT_RUNS)
    const DT_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "decision_timing.jl")
    const DT_TOOL = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "decision_timing_snapshot.jl")
    const DT_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "decision_timing_smoke.toml")
    const DT_RUNS = Dict{String, Any}()
end

"""
    dt_config(change::Function) -> String

A copy of the smoke config changed by `change(parsed)`, julia_threads set to this
session's, in a new temporary directory under the same file name.
"""
function dt_config(change::Function)
    parsed = TOML.parsefile(DT_SMOKE)
    parsed["execution"]["julia_threads"] = Threads.nthreads()
    change(parsed)
    path = joinpath(mktempdir(), basename(DT_SMOKE))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    dt_main(config::AbstractString, root::AbstractString) -> String

The script's `main(config)` in the shared sandbox with `RESULTS_ROOT` set to `root`.
"""
function dt_main(config::AbstractString, root::AbstractString)
    return withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(shared_sandbox(DT_SCRIPT), :main), config)
    end
end

"""
    dt_rows(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path` by column name (no quoted fields in the files read).
"""
function dt_rows(path::AbstractString)
    lines = filter(!isempty, readlines(path))
    header = split(first(lines), ',')
    return [Dict(zip(header, split(line, ','))) for line in lines[2:end]]
end

"""
    dt_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws; an empty string if it throws nothing.
"""
function dt_refusal(f::Function)
    try
        f()
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

@testset "CL22: the decision timing's smoke run: flagged and timed rows, the whole budget per decision, t_solve by the rule, the snapshot [closed-loop plan Sec. 2.1, W21b]" begin
    smoke = TOML.parsefile(DT_SMOKE)
    discarded, repeats = smoke["decision_timing"]["discarded"], smoke["decision_timing"]["repeats"]
    budget = smoke["controller"]["search"]["max_evaluations"]
    directory = dt_main(dt_config((parsed::AbstractDict) -> nothing), mktempdir())
    rows = dt_rows(joinpath(directory, "timed_decisions.csv"))

    @testset "rows: discarded first, then timed; every decision the whole budget" begin
        @test length(rows) == discarded + repeats
        @test [row["discarded"] for row in rows] == [fill("true", discarded); fill("false", repeats)]
        @test all(row -> parse(Int, row["candidates"]) == budget, rows)
    end

    @testset "t_solve: the larger of t_solve_launch and the smallest admissible value at or above the maximum" begin
        result = TOML.parsefile(joinpath(directory, "t_solve.toml"))
        timed = [parse(Float64, row["total_s"]) for row in rows if row["discarded"] == "false"]
        @test result["maximum_decision_s"] == maximum(timed)
        design = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), smoke["decision_timing"]["design"]))
        @test result["t_solve_launch_s"] == design["timing"]["t_solve"]
        # The rule by hand: both models have max_dt = 1 s, so the admissible values are whole
        # seconds that pass check_timing with fine = coarse = t_solve on the plant numerics.
        @test smoke["numerics"]["max_dt"] == smoke["controller"]["numerics"]["max_dt"] == 1.0
        n = smoke["numerics"]
        timing = smoke["timing"]
        t = max(1.0, ceil(result["maximum_decision_s"]))
        admissible = (x::Real) -> try
            check_timing(DecisionTiming(; start = timing["start"], coarse = x, fine = x, window = timing["window"], t_solve = x, min_gap = timing["min_gap"]); max_dt = n["max_dt"], first_dt = n["first_dt"], min_dt = n["min_dt"])
            true
        catch exception
            exception isa ArgumentError || rethrow()
            false
        end
        while !admissible(t)
            t += 1.0
        end
        @test result["t_solve_s"] == max(design["timing"]["t_solve"], t)
    end

    @testset "the snapshot of a clean run from origin/main; dirty and off-main runs refused" begin
        tool = shared_sandbox(DT_TOOL)
        for (name, dirty, on_main, expected) in (
                ("clean", false, true, ""), ("dirty", true, true, "dirty = true"), ("off origin/main", false, false, "on_origin_main = false"),
            )
            @testset "$name" begin
                copy = joinpath(mktempdir(), basename(directory))
                cp(directory, copy)
                provenance = TOML.parsefile(joinpath(copy, "provenance.toml"))
                provenance["dirty"], provenance["on_origin_main"] = dirty, on_main
                chmod(joinpath(copy, "provenance.toml"), 0o644)
                open(io -> TOML.print(io, provenance), joinpath(copy, "provenance.toml"), "w")
                output = joinpath(mktempdir(), "closed_loop_t_solve.toml")
                message = dt_refusal(() -> call_sandbox(tool, :main, copy, output))
                if isempty(expected)
                    @test message == ""
                    snapshot = TOML.parsefile(output)
                    @test snapshot["run_id"] == basename(directory)
                    @test snapshot["timing"] == TOML.parsefile(joinpath(copy, "t_solve.toml"))
                    @test occursin("do not edit", first(readlines(output)))
                else
                    @test occursin(expected, message)
                    @test !isfile(output)
                end
            end
        end
    end

    @testset "refusals before any run directory: another rung or estimator; an unknown entry" begin
        for (name, change, expected) in (
                ("the nominal rung", (parsed::AbstractDict) -> parsed["rung"]["kind"] = "nominal", "replanning"),
                ("an unknown [decision_timing] entry", (parsed::AbstractDict) -> parsed["decision_timing"]["extra"] = 1, "extra"),
            )
            @testset "$name" begin
                root = mktempdir()
                @test occursin(expected, dt_refusal(() -> dt_main(dt_config(change), root)))
                @test isempty(readdir(root))
            end
        end
    end

    @testset "a budget of 9 with blocks of 4 accepted: under the hard cap every decision evaluates the budget for any block size [PR B, B7]" begin
        parsed = TOML.parsefile(dt_config((parsed::AbstractDict) -> parsed["controller"]["search"]["max_evaluations"] = 9))
        @test dt_refusal(() -> call_sandbox(shared_sandbox(DT_SCRIPT), :decision_timing_settings, parsed, pkgdir(CO2CaptureAdsorptionModels))) == ""
        accepted = call_sandbox(shared_sandbox(DT_SCRIPT), :decision_timing_settings, parsed, pkgdir(CO2CaptureAdsorptionModels))
        @test (accepted.controller.nomad.max_evaluations, accepted.controller.nomad.block_size) == (9, 4)
    end
end
