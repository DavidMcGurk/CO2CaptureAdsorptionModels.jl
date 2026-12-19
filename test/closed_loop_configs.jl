# Test CL20 of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W28): the pilot's configs
# regenerated from tools/closed_loop_design.toml against the committed tree, and the reading
# of t_solve (phase A from the launch design, phase B from W21b's snapshot). No simulation;
# writes only under temporary directories.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(CC_TOOL)
    const CC_TOOL = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "closed_loop_configs.jl")
    const CC_DESIGN = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "closed_loop_design.toml")
    const CC_COMMITTED = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "closed_loop", "pilot")
end

"""
    cc_files(root::AbstractString) -> Vector{String}

The files under `root`, relative to it, sorted.
"""
function cc_files(root::AbstractString)
    files = String[]
    for (path, _, names) in walkdir(root)
        append!(files, relpath.(joinpath.(path, names), root))
    end
    return sort!(files)
end

"""
    cc_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws; an empty string if it throws nothing.
"""
function cc_refusal(f::Function)
    try
        f()
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

@testset "CL20: the pilot's configs regenerate byte for byte; seeds, execution, reader, r2 = r6, PROVISIONAL header, t_solve read never typed [closed-loop plan Sec. 5, W28]" begin
    tool = shared_sandbox(CC_TOOL)
    design = TOML.parsefile(CC_DESIGN)
    repository = pkgdir(CO2CaptureAdsorptionModels)
    output = joinpath(mktempdir(), "pilot")
    Base.invokelatest(sandbox_global(tool, :main), CC_DESIGN, output)

    @testset "byte-identical to the committed tree" begin
        @test cc_files(output) == cc_files(CC_COMMITTED)
        for file in cc_files(CC_COMMITTED)
            @test read(joinpath(output, file)) == read(joinpath(CC_COMMITTED, file))
        end
    end

    base = TOML.parsefile(joinpath(repository, design["base"]))
    launch = TOML.parsefile(joinpath(repository, design["timing"]["design"]))
    closed_loop = sandbox_global(tool, :CLOSED_LOOP)
    stems = [splitext(f)[1] for f in readdir(output) if startswith(f, "closed_loop_") && endswith(f, ".toml")]
    @testset "each config: the base's seed, [execution] = (1, 1), accepted by closed_loop_settings, t_solve the launch's" begin
        @test allunique(stems) && length(stems) == length(design["runs"])
        for stem in stems
            config = TOML.parsefile(joinpath(output, "$stem.toml"))
            @test config["seed"] == base["seed"]
            @test config["execution"]["julia_threads"] == 1 && config["execution"]["blas_threads"] == 1
            @test Base.invokelatest(sandbox_global(closed_loop, :closed_loop_settings), config) isa NamedTuple
            @test config["timing"]["t_solve"] == config["timing"]["fine"] == config["timing"]["coarse"] == launch["timing"]["t_solve"]
        end
    end

    @testset "W21b's kept-run config: the pilot's plant and controller, NoCorrection, one worker and thread, a budget the block divides" begin
        timing = TOML.parsefile(joinpath(output, "decision_timing_pilot.toml"))
        settings = Base.invokelatest(sandbox_global(sandbox_global(tool, :DECISION_TIMING), :decision_timing_settings), timing, repository)
        @test settings.estimator === :no_correction && settings.rung === :replanning && settings.workers == 1
        @test timing["execution"]["julia_threads"] == 1 && timing["seed"] == base["seed"]
        @test (timing["decision_timing"]["discarded"], timing["decision_timing"]["repeats"]) ==
            (design["decision_timing"]["discarded"], design["decision_timing"]["repeats"])
        r6 = TOML.parsefile(joinpath(output, "closed_loop_pilot_r6.toml"))
        @test timing["controller"] == r6["controller"] && timing["case"] == r6["case"] && timing["departures"] == r6["departures"]
    end

    @testset "r2 and r6 byte-identical (CP4); the header lists every PROVISIONAL item" begin
        @test read(joinpath(output, "closed_loop_pilot_r2.toml")) == read(joinpath(output, "closed_loop_pilot_r6.toml"))
        header = filter(startswith("#"), readlines(joinpath(output, "closed_loop_pilot_r2.toml")))
        @test all(item -> any(line -> line == "#   - $item", header), design["provisional"])
    end

    @testset "batch and manifest: the Mac runs and the cluster runs" begin
        batch = TOML.parsefile(joinpath(output, "batch", "closed_loop_pilot.toml"))
        manifest = TOML.parsefile(joinpath(output, "cluster", "closed_loop_pilot.toml"))
        by_machine = (m::AbstractString) -> sort!(["experiments/configs/closed_loop/pilot/closed_loop_pilot_$(r["name"]).toml" for r in design["runs"] if r["machine"] == m])
        @test sort!([m["config"] for m in only(batch["phases"])["members"]]) == by_machine("mac")
        @test sort!([m["config"] for m in manifest["members"]]) == by_machine("cluster")
        @test manifest["job"]["memory_bytes"] == design["cluster"]["memory_bytes"] && manifest["seed"] == base["seed"]
    end

    @testset "refusals: a non-empty output directory" begin
        occupied = mktempdir()
        write(joinpath(occupied, "stale.toml"), "")
        @test occursin("not empty", cc_refusal(() -> Base.invokelatest(sandbox_global(tool, :main), CC_DESIGN, occupied)))
    end

    @testset "phase B: t_solve from a W21b snapshot; below t_solve_launch refused" begin
        fake = mktempdir()
        mkpath(joinpath(fake, "tools"))
        cp(joinpath(repository, design["timing"]["design"]), joinpath(fake, design["timing"]["design"]))
        timing = Dict{String, Any}("t_solve_from" => "snapshot", "design" => design["timing"]["design"], "snapshot" => "tools/snapshot.toml")
        pilot_t_solve = sandbox_global(tool, :pilot_t_solve)
        for (t_solve, accepted) in ((launch["timing"]["t_solve"] + 2.0, true), (launch["timing"]["t_solve"] - 1.0, false))
            snapshot = Dict{String, Any}("run_id" => "decision_timing_fabricated", "timing" => Dict{String, Any}("t_solve_s" => t_solve))
            open(io -> TOML.print(io, snapshot), joinpath(fake, "tools", "snapshot.toml"), "w")
            if accepted
                t = Base.invokelatest(pilot_t_solve, timing, fake)
                @test t.t_solve == t_solve && occursin("decision_timing_fabricated", t.source)
            else
                @test occursin("below t_solve_launch", cc_refusal(() -> Base.invokelatest(pilot_t_solve, timing, fake)))
            end
        end
    end
end
