# Tests FR1-FR8 of the feed load relation tool tools/mpc_feed_relation.jl (question 20 of
# docs/plans/mpc-interface-and-training-data.md, approved 2026-12-15). Expected values come
# from the committed digitised readings of roeder2014 Figure 3
# (tools/reference/roeder2014/readings.csv and digitisation_log.txt, parsed here
# independently of the tool) and the printed values V1, V2, V4, V5 of docs/specs/roeder2014.md
# (verified); the ramp time is worked by hand. The tool writes only under mktempdir().
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

const FR_ROOT = dirname(@__DIR__)
const FR_TOOL = joinpath(FR_ROOT, "tools", "mpc_feed_relation.jl")
const FR_READINGS = joinpath(FR_ROOT, "tools", "reference", "roeder2014", "readings.csv")
const FR_LOG = joinpath(FR_ROOT, "tools", "reference", "roeder2014", "digitisation_log.txt")

# docs/specs/roeder2014.md, 11.1 (verified 2026-12-14): V1, V2 in vol%, V4 in kg/s, V5 as a
# fraction of V4.
const FR_V1 = 13.6
const FR_V2 = 10.3
const FR_V4 = 564.7
const FR_V5 = 0.529

# Round-off only: the tool and the test divide the same numbers in a different order.
const FR_RTOL = 1.0e-14

"""
    fr_sandbox() -> Module

A fresh module with tools/mpc_feed_relation.jl included (its command-line entry point does
not run there).
"""
function fr_sandbox()
    sandbox = Module(:FeedRelationSandbox)
    Base.include(sandbox, FR_TOOL)
    return sandbox
end

"""
    fr_readings(path::AbstractString) -> NamedTuple

The digitised readings of `path`, parsed here: `co2` (vol%) and `flow` (kg/s) by load
(thermal-input fraction).
"""
function fr_readings(path::AbstractString)
    co2, flow = Dict{Float64, Float64}(), Dict{Float64, Float64}()
    for line in readlines(path)[2:end]
        load = parse(Float64, match(r"load = ([0-9.]+)", line)[1])
        # The value is the first plain number after the quoted conditions field.
        value = parse(Float64, match(r"load = [0-9.]+\",([0-9.eE+-]+),", line)[1])
        startswith(line, "v3-") ? (co2[load] = 100 * value) : (flow[load] = value)
    end
    return (; co2, flow)
end

"""
    fr_figure_full_co2(path::AbstractString) -> Float64

The figure's 100 % load CO2 point (vol%) as the digitisation log at `path` prints it.
"""
fr_figure_full_co2(path::AbstractString) =
    parse(Float64, match(r"CO2 content at 100 % load: read ([0-9.]+) ", read(path, String))[1])

"""
    fr_design_text(block::AbstractString) -> String

A minimal design file whose [feed] table holds the markers around `block`.
"""
fr_design_text(block::AbstractString) = """
# before
[feed]
kind = "parametric"
# BEGIN feed tables
$block
# END feed tables
sigma_y = 0.001

[other]
x = 1
"""

"""
    fr_relation_file(dir::AbstractString; load_min::Real, load_max::Real) -> String

A relation file in `dir` with y_design 0.15 (haghpanah2013 Table 4), 5 % per minute and
the given load range.
"""
function fr_relation_file(dir::AbstractString; load_min::Real = 0.5, load_max::Real = 1.0)
    path = joinpath(dir, "relation.toml")
    write(
        path, """
        [feed_relation]
        y_design = 0.15
        ramp_rate_per_min = 5.0
        load_min = $load_min
        load_max = $load_max
        """
    )
    return path
end

@testset "Feed relation tool: tools/mpc_feed_relation.jl [roeder2014 V1-V6; ieaghg2012 A3]" verbose = true begin
    sandbox = fr_sandbox()
    readings = fr_readings(FR_READINGS)
    full_figure = fr_figure_full_co2(FR_LOG)

    @testset "FR1: ratios at the digitised loads equal reading / full-load value [roeder2014 V3, V6, V1, V4]" begin
        for (full_co2, denominator) in ((:figure, full_figure), (:printed, FR_V1))
            relation = call_sandbox(sandbox, :feed_relation, FR_READINGS, full_co2)
            for load in sort!(collect(keys(readings.co2)))
                r = only(filter(x -> x.load == load, relation))
                @test isapprox(r.co2, readings.co2[load] / denominator; rtol = FR_RTOL)
                @test isapprox(r.flow, readings.flow[load] / FR_V4; rtol = FR_RTOL)
            end
            @test getfield.(relation, :load) == [0.4; sort!(collect(keys(readings.co2))); 1.0]
        end
    end

    @testset "FR2: end points: ratios 1 at full load, V2 and V5 at 40 % [roeder2014 V1, V2, V4, V5]" begin
        for (full_co2, denominator) in ((:figure, full_figure), (:printed, FR_V1))
            relation = call_sandbox(sandbox, :feed_relation, FR_READINGS, full_co2)
            full, low = relation[end], relation[1]
            @test (full.load, full.co2, full.flow) == (1.0, 1.0, 1.0)
            @test low.load == 0.4
            @test isapprox(low.co2, FR_V2 / denominator; rtol = FR_RTOL)
            @test isapprox(low.flow, FR_V5; rtol = FR_RTOL)
        end
    end

    @testset "FR3: full-load CO2 from the digitisation log (figure) or V1 (printed) [roeder2014 V1, U1]" begin
        @test call_sandbox(sandbox, :figure_full_co2, FR_READINGS) == full_figure
        # The figure's point and V1 differ (spec 11.1, V1), so the choice is visible.
        @test full_figure != FR_V1
        printed = call_sandbox(sandbox, :feed_relation, FR_READINGS, :printed)
        figure = call_sandbox(sandbox, :feed_relation, FR_READINGS, :figure)
        @test isapprox(printed[2].co2 * FR_V1, figure[2].co2 * full_figure; rtol = FR_RTOL)
    end

    @testset "FR4: refusals: unknown denominator; load range not on points of the relation [plan Sec. 2.11]" begin
        @test_throws ArgumentError call_sandbox(sandbox, :feed_relation, FR_READINGS, :wet)
        mktempdir() do dir
            design = joinpath(dir, "design.toml")
            write(design, fr_design_text("old = 1"))
            for (lo, hi) in ((0.55, 1.0), (0.5, 0.95), (0.3, 1.0), (0.5, 1.1))
                relation = fr_relation_file(dir; load_min = lo, load_max = hi)
                @test_throws ArgumentError call_sandbox(sandbox, :main, relation, design, "figure")
            end
            @test_throws ArgumentError call_sandbox(sandbox, :main, fr_relation_file(dir), design, "wet")
            # A refused call leaves the design untouched.
            @test read(design, String) == fr_design_text("old = 1")
        end
    end

    @testset "FR5: ramp time over the load table at 5 % of boiler load per minute [ieaghg2012 A3]" begin
        mktempdir() do dir
            design = joinpath(dir, "design.toml")
            # By hand: 0.5 of load at 0.05 per 60 s takes 0.5 / 0.05 × 60 s = 600 s;
            # 0.6 to 1.0 takes 480 s.
            for (lo, expected) in ((0.5, 600.0), (0.6, 480.0))
                write(design, fr_design_text("old = 1"))
                call_sandbox(sandbox, :main, fr_relation_file(dir; load_min = lo), design, "figure")
                @test isapprox(TOML.parsefile(design)["feed"]["ramp_time"], expected; rtol = FR_RTOL)
            end
        end
    end

    @testset "FR6: only the marked block changes; regeneration is idempotent; y = y_design × CO2 ratio [plan Sec. 2.11; haghpanah2013 Table 4]" begin
        mktempdir() do dir
            design = joinpath(dir, "design.toml")
            write(design, fr_design_text("old = 1"))
            relation = fr_relation_file(dir)
            call_sandbox(sandbox, :main, relation, design, "figure")
            text = read(design, String)
            before, after = split(fr_design_text("old = 1"), r"# BEGIN feed tables\n.*?# END feed tables"s)
            @test startswith(text, before) && endswith(text, after)
            feed = TOML.parsefile(design)["feed"]
            loads = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
            @test feed["load_table"] == loads
            co2 = [load == 1.0 ? full_figure : readings.co2[load] for load in loads]
            @test isapprox(feed["y_table"], 0.15 .* co2 ./ full_figure; rtol = FR_RTOL)
            flow = [load == 1.0 ? FR_V4 : readings.flow[load] for load in loads]
            @test isapprox(feed["flow_table"], flow ./ FR_V4; rtol = FR_RTOL)
            @test feed["kind"] == "parametric" && feed["sigma_y"] == 0.001
            call_sandbox(sandbox, :main, relation, design, "figure")
            @test read(design, String) == text
        end
        # The committed launch design is what the tool writes from the committed inputs.
        mktempdir() do dir
            design = joinpath(dir, "design.toml")
            committed = read(joinpath(FR_ROOT, "tools", "mpc_training_design_launch.toml"), String)
            write(design, committed)
            call_sandbox(sandbox, :main, joinpath(FR_ROOT, "tools", "mpc_feed_relation.toml"), design, "figure")
            @test read(design, String) == committed
        end
    end

    @testset "FR7: a design file without the markers is refused [plan Sec. 2.11]" begin
        mktempdir() do dir
            design = joinpath(dir, "design.toml")
            write(design, "[feed]\nkind = \"parametric\"\n")
            @test_throws ArgumentError call_sandbox(sandbox, :main, fr_relation_file(dir), design, "figure")
            @test read(design, String) == "[feed]\nkind = \"parametric\"\n"
        end
    end

    @testset "FR8: CO2 and flow readings at different loads are refused [roeder2014 V3, V6]" begin
        mktempdir() do dir
            lines = readlines(FR_READINGS)
            # Drop the flow reading at 70 % load.
            kept = filter(line -> !startswith(line, "v6-flow-load070"), lines)
            @test length(kept) == length(lines) - 1
            write(joinpath(dir, "readings.csv"), join(kept, "\n") * "\n")
            cp(FR_LOG, joinpath(dir, "digitisation_log.txt"))
            @test_throws ArgumentError call_sandbox(sandbox, :feed_relation, joinpath(dir, "readings.csv"), :figure)
        end
    end
end
