# Tests RS1-RS7 of docs/plans/mpc-january-monte-carlo.md, Sec. 6.1 (C4, test list agreed with
# the user 2026-12-31): the run-time stop and the end hold of experiments/closed_loop.jl,
# `[run] score_start_s`, `score_end_s` and `end_hold_cycles`. The stop rule on hand cycle
# times (RS1, RS2), in runs of the N = 10 / N = 5 smoke config (RS3-RS5), the reader (RS6)
# and the frozen path (RS7). Runs write only under temporary results roots (RESULTS_ROOT).
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(cl_config) || include("closed_loop_helpers.jl")

"""
    rs_cycle_lengths(config::AbstractDict) -> NamedTuple

The longest, shortest and nominal cycle (s) of the closed-loop `config`: t_press + t_ads +
t_bd + t_evac of its plant's operating point with t_ads `t_ads_max`, `t_ads_min` of
[decision_bounds] and the nominal t_ads.
"""
function rs_cycle_lengths(config::AbstractDict)
    settings = call_sandbox(shared_sandbox(CL_SCRIPT), :closed_loop_settings, config)
    o, b = settings.training.p.operating, settings.training.bounds
    # Summed in the training reader's order (t_press + t_ads + t_bd + t_evac).
    cycle = (t_ads::Real) -> o.t_press + t_ads + o.t_bd + o.t_evac
    return (; longest = cycle(b.t_ads_max), shortest = cycle(b.t_ads_min), nominal = cycle(o.t_ads))
end

"""
    rs_settings_refusal(config::AbstractDict) -> String

The message of the `ArgumentError` that `closed_loop_settings(config)` throws; an empty
string if it throws nothing.
"""
function rs_settings_refusal(config::AbstractDict)
    try
        call_sandbox(shared_sandbox(CL_SCRIPT), :closed_loop_settings, config)
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

"""
    rs_smoke(change::Function) -> Dict{String, Any}

The parsed smoke config changed by `change(parsed)`.
"""
function rs_smoke(change::Function)
    parsed = TOML.parsefile(CL_SMOKE)
    change(parsed)
    return parsed
end

if !@isdefined(RS_LENGTHS)
    # The smoke config's cycle lengths, s (its [case] step times and [decision_bounds]).
    const RS_LENGTHS = rs_cycle_lengths(TOML.parsefile(CL_SMOKE))
end

@testset "RS1: without a hold, a run stops at the first cycle that ends at or after score_end_s [January plan Sec. 6.1, stop rule; by hand]" begin
    sandbox = shared_sandbox(CL_SCRIPT)
    stop = (score_end_s::Real, starts::AbstractVector, ends::AbstractVector) -> call_sandbox(sandbox, :stop_cycle, score_end_s, 0, starts, ends)
    starts, ends = [0.0, 130.0, 260.0, 390.0], [130.0, 260.0, 390.0, 520.0]
    # An end on score_end_s counts.
    @test stop(390.0, starts, ends) == 3
    @test stop(391.0, starts, ends) == 4
    @test stop(0.5, starts, ends) == 1
    # No cycle yet ends at or after it.
    @test stop(600.0, starts, ends) === nothing
    @test stop(390.0, starts[1:2], ends[1:2]) === nothing
end

@testset "RS2: with an end hold of L cycles, a run stops after the L-th cycle from the first that starts at or after score_end_s [January plan Sec. 6.1, stop rule; Sec. 3.3; by hand]" begin
    sandbox = shared_sandbox(CL_SCRIPT)
    stop = (score_end_s::Real, L::Integer, starts::AbstractVector, ends::AbstractVector) -> call_sandbox(sandbox, :stop_cycle, score_end_s, L, starts, ends)
    starts = collect(0.0:130.0:780.0)
    ends = starts .+ 130.0
    # The hold is the cycles starting at 390 and 520 s; the run stops after the one ending at 650 s.
    @test stop(360.0, 2, starts, ends) == 5
    @test ends[5] == 650.0
    # score_end_s on a cycle start: that cycle opens the hold.
    @test stop(390.0, 2, starts, ends) == 5
    # L = 0 is RS1's rule: the cycle ending at 390 s.
    @test stop(360.0, 0, starts, ends) == 3
    # The hold not yet complete.
    @test stop(360.0, 2, starts[1:4], ends[1:4]) === nothing
end

@testset "RS3: the fixed nominal rung stops in a run at the first cycle end at or after score_end_s, finished, its last state file at the stopping cycle [January plan Sec. 6.1; smoke config step times]" begin
    score_end_s = 2.5 * RS_LENGTHS.nominal
    config = cl_config(
        (parsed::AbstractDict) -> begin
            parsed["rung"]["kind"] = "nominal"
            parsed["run"]["cycles"] = 6
            parsed["run"]["score_start_s"] = RS_LENGTHS.longest
            parsed["run"]["score_end_s"] = score_end_s
        end,
    )
    directory = cl_main(config, mktempdir())
    rows = cl_rows(joinpath(directory, "cycles.csv"))
    @test length(rows) == 3
    @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
    @test parse(Float64, rows[3]["t_run_end_s"]) >= score_end_s
    @test parse(Float64, rows[2]["t_run_end_s"]) < score_end_s
    index = cl_rows(joinpath(directory, "states_index.csv"))
    @test maximum(parse(Int, row["cycle"]) for row in index) == 3
    last_files = unique(row["file"] for row in index if row["cycle"] == "3")
    @test length(last_files) == 1 && isfile(joinpath(directory, only(last_files)))
end

@testset "RS4: the re-planning rung (no correction) obeys the same stop [January plan Sec. 6.1, the stop in the run loop; smoke config bounds]" begin
    # Inside cycle 2: after the longest first cycle, before twice the shortest.
    score_end_s = (RS_LENGTHS.longest + 2 * RS_LENGTHS.shortest) / 2
    @test RS_LENGTHS.longest < score_end_s < 2 * RS_LENGTHS.shortest
    config = cl_config(
        (parsed::AbstractDict) -> begin
            parsed["run"]["cycles"] = 3
            parsed["run"]["score_start_s"] = RS_LENGTHS.longest
            parsed["run"]["score_end_s"] = score_end_s
        end,
    )
    directory = cl_main(config, mktempdir())
    @test length(cl_rows(joinpath(directory, "cycles.csv"))) == 2
    @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
end

@testset "RS5: a run that reaches its cycle upper bound before its stop fails naming score_end_s, the bound and the last cycle's end; its cycles are kept and it is not finished [January plan Sec. 6.1, decision of 2026-12-31]" begin
    score_end_s = 3 * RS_LENGTHS.nominal
    config = cl_config(
        (parsed::AbstractDict) -> begin
            parsed["rung"]["kind"] = "nominal"
            parsed["run"]["cycles"] = 2
            parsed["run"]["score_start_s"] = RS_LENGTHS.longest
            parsed["run"]["score_end_s"] = score_end_s
        end,
    )
    root = mktempdir()
    failure = try
        cl_main(config, root)
        nothing
    catch exception
        exception
    end
    @test failure isa ErrorException
    directories = filter(isdir, readdir(root; join = true))
    @test length(directories) == 1
    if failure isa ErrorException && length(directories) == 1
        directory = only(directories)
        rows = cl_rows(joinpath(directory, "cycles.csv"))
        @test length(rows) == 2
        last_end = parse(Float64, rows[2]["t_run_end_s"])
        @test last_end < score_end_s
        @test occursin("score_end_s = $score_end_s s", failure.msg)
        @test occursin("cycles = 2", failure.msg)
        @test occursin("$last_end s", failure.msg)
        @test !haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
    end
end

@testset "RS6: the reader of score_start_s, score_end_s and end_hold_cycles: absent, defaults and refusals naming the entry, its value and unit, before any run directory [January plan Sec. 6.1]" begin
    sandbox = shared_sandbox(CL_SCRIPT)
    settings = (config::AbstractDict) -> call_sandbox(sandbox, :closed_loop_settings, config)
    start_s, end_s = RS_LENGTHS.longest, 2.5 * RS_LENGTHS.nominal
    window = (parsed::AbstractDict) -> (parsed["run"]["score_start_s"] = start_s; parsed["run"]["score_end_s"] = end_s)

    @testset "none of the entries: no stop" begin
        @test settings(rs_smoke((parsed::AbstractDict) -> nothing)).stop === nothing
    end
    @testset "score_end_s without end_hold_cycles: L = 0; with it: L" begin
        @test settings(rs_smoke(window)).stop == (; score_start_s = start_s, score_end_s = end_s, end_hold_cycles = 0)
        held = rs_smoke((parsed::AbstractDict) -> (window(parsed); parsed["run"]["end_hold_cycles"] = 3))
        @test settings(held).stop == (; score_start_s = start_s, score_end_s = end_s, end_hold_cycles = 3)
    end

    table_feed = (t_end::Real) -> Dict{String, Any}("kind" => "table", "t" => [0.0], "y_feed" => [0.15], "flow_factor" => [1.0], "t_end" => t_end)
    parametric_feed = (duration::Real) -> begin
        feed = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "mpc_training_smoke.toml"))["feed"]
        feed["duration"] = duration
        feed
    end
    feed_end = 4 * RS_LENGTHS.longest
    @testset "score_end_s on the feed's end: accepted" begin
        @test settings(rs_smoke((parsed::AbstractDict) -> (window(parsed); parsed["feed"] = table_feed(end_s)))).stop.score_end_s == end_s
        @test settings(rs_smoke((parsed::AbstractDict) -> (window(parsed); parsed["feed"] = parametric_feed(feed_end); parsed["run"]["score_end_s"] = feed_end))).stop.score_end_s == feed_end
    end

    refusals = [
        ("score_start_s at score_end_s", (parsed::AbstractDict) -> (window(parsed); parsed["run"]["score_start_s"] = end_s), ["score_start_s", "score_end_s", "$end_s s"]),
        ("end_hold_cycles negative", (parsed::AbstractDict) -> (window(parsed); parsed["run"]["end_hold_cycles"] = -1), ["end_hold_cycles", "-1"]),
        ("end_hold_cycles not an integer", (parsed::AbstractDict) -> (window(parsed); parsed["run"]["end_hold_cycles"] = 1.5), ["end_hold_cycles", "1.5"]),
        ("end_hold_cycles without score_end_s", (parsed::AbstractDict) -> (parsed["run"]["end_hold_cycles"] = 2), ["end_hold_cycles", "score_end_s"]),
        ("score_start_s without score_end_s", (parsed::AbstractDict) -> (parsed["run"]["score_start_s"] = start_s), ["score_start_s", "score_end_s", "$start_s s"]),
        ("score_end_s without score_start_s", (parsed::AbstractDict) -> (parsed["run"]["score_end_s"] = end_s), ["score_start_s", "score_end_s", "$end_s s"]),
        (
            "score_start_s before the warm-up's end",
            (parsed::AbstractDict) -> (window(parsed); parsed["run"]["score_start_s"] = RS_LENGTHS.longest - 1),
            ["score_start_s", "$(RS_LENGTHS.longest - 1) s", "warmup_cycles", "$(RS_LENGTHS.longest) s"],
        ),
        (
            "score_end_s beyond a table feed's t_end",
            (parsed::AbstractDict) -> (window(parsed); parsed["feed"] = table_feed(end_s - 1)),
            ["score_end_s", "$end_s s", "t_end", "$(end_s - 1) s"],
        ),
        (
            "score_end_s beyond a parametric feed's duration",
            (parsed::AbstractDict) -> (window(parsed); parsed["feed"] = parametric_feed(feed_end); parsed["run"]["score_end_s"] = feed_end + 1),
            ["score_end_s", "$(feed_end + 1) s", "duration", "$feed_end s"],
        ),
        ("score_end_s not finite", (parsed::AbstractDict) -> (window(parsed); parsed["run"]["score_end_s"] = Inf), ["score_end_s", "Inf"]),
        ("score_start_s not a number", (parsed::AbstractDict) -> (window(parsed); parsed["run"]["score_start_s"] = "early"), ["score_start_s", "early"]),
    ]
    for (name, change, needles) in refusals
        @testset "refused: $name" begin
            message = rs_settings_refusal(rs_smoke(change))
            @test !isempty(message)
            for needle in needles
                @test occursin(needle, message)
            end
        end
    end
    @testset "refused before any run directory" begin
        config = cl_config((parsed::AbstractDict) -> (parsed["run"]["end_hold_cycles"] = 2))
        root = mktempdir()
        @test_throws ArgumentError cl_main(config, root)
        @test isempty(readdir(root))
    end
end

@testset "RS7: the frozen path is untouched: the training reader sees [run] without the three entries and keeps its entry list [January plan Sec. 6.1; plant_config]" begin
    sandbox = shared_sandbox(CL_SCRIPT)
    training = sandbox_global(sandbox, :TRAINING)
    @test training.RUN_ENTRIES == ("cycles", "warmup_cycles", "states_cycles_per_file")
    without = rs_smoke((parsed::AbstractDict) -> nothing)
    with = rs_smoke(
        (parsed::AbstractDict) -> begin
            parsed["run"]["score_start_s"] = RS_LENGTHS.longest
            parsed["run"]["score_end_s"] = 2.5 * RS_LENGTHS.nominal
            parsed["run"]["end_hold_cycles"] = 1
        end,
    )
    @test call_sandbox(sandbox, :plant_config, with) == call_sandbox(sandbox, :plant_config, without)
end
