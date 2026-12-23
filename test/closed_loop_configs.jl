# Tests CL20, CL29, CL30 and CL46 of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W28; PR B items
# B9, B10): the pilot's configs (phase A, tools/closed_loop_design.toml) and phase B's
# (tools/closed_loop_design_phase_b.toml) and phase B's check run r12
# (tools/closed_loop_design_phase_b_check.toml) regenerated against the committed trees, the reading
# of t_solve (phase A from the launch design, phase B from W21b's snapshot) and the committed
# snapshot tools/closed_loop_t_solve.toml. No simulation; writes only under temporary
# directories.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(CC_TOOL)
    const CC_TOOL = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "closed_loop_configs.jl")
    const CC_DESIGN = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "closed_loop_design.toml")
    const CC_COMMITTED = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "closed_loop", "pilot")
    const CC_DESIGN_B = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "closed_loop_design_phase_b.toml")
    const CC_COMMITTED_B = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "closed_loop", "phase_b")
    const CC_SNAPSHOT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "closed_loop_t_solve.toml")
    const CC_LAUNCH = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "mpc_training", "launch")
    const CC_PHASE_B_RUNS = ["r1", "r3", "r4", "r8", "r9", "r10", "r11"]
    const CC_DESIGN_CHECK = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "closed_loop_design_phase_b_check.toml")
    const CC_COMMITTED_CHECK = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "closed_loop", "phase_b_check")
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

"""
    cc_without(config::AbstractDict, names::AbstractString...) -> Dict

`config` without its top-level entries `names`.
"""
cc_without(config::AbstractDict, names::AbstractString...) = Dict(name => value for (name, value) in config if !(name in names))

"""
    cc_write_design(design::AbstractDict) -> String

`design` written as TOML to a new temporary file; return its path.
"""
function cc_write_design(design::AbstractDict)
    path = joinpath(mktempdir(), "closed_loop_design_test.toml")
    open(io -> TOML.print(io, design), path, "w")
    return path
end

@testset "CL29: phase B's configs regenerate byte for byte; seeds read from their sources and accepted; t_solve the snapshot's; runs differ from r3 only as Sec. 5 says; no batch file [closed-loop plan Sec. 5, W28; PR B item B10, choice 2]" begin
    tool = shared_sandbox(CC_TOOL)
    repository = pkgdir(CO2CaptureAdsorptionModels)
    design = TOML.parsefile(CC_DESIGN_B)
    snapshot = TOML.parsefile(CC_SNAPSHOT)
    closed_loop = sandbox_global(tool, :CLOSED_LOOP)
    closed_loop_settings = sandbox_global(closed_loop, :closed_loop_settings)
    config_of = (name::AbstractString) -> TOML.parsefile(joinpath(CC_COMMITTED_B, "closed_loop_phase_b_$name.toml"))
    launch_seed = (n::Integer) -> TOML.parsefile(joinpath(CC_LAUNCH, "mpc_train_launch_test_r$n.toml"))["seed"]
    stem_path = (name::AbstractString) -> "experiments/configs/closed_loop/phase_b/closed_loop_phase_b_$name.toml"

    @testset "the run list of Sec. 5: r1, r3, r4, r8-r10 and r11, all on the cluster; r11 NoCorrection, the others FullState" begin
        @test design["set"] == "phase_b"
        @test [r["name"] for r in design["runs"]] == CC_PHASE_B_RUNS
        @test all(r -> r["machine"] == "cluster", design["runs"])
        @test [r["estimator"] for r in design["runs"]] == [fill("full_state", 6); "no_correction"]
        @test [r["rung"] for r in design["runs"]] == ["replanning", "replanning", "single", "replanning", "replanning", "replanning", "replanning"]
    end

    # Needs closed_loop_settings to accept [estimator] kind = "full_state" (PR B item B2).
    @testset "regenerated byte-identical to the committed tree" begin
        output = joinpath(mktempdir(), "phase_b")
        Base.invokelatest(sandbox_global(tool, :main), CC_DESIGN_B, output)
        @test cc_files(output) == cc_files(CC_COMMITTED_B)
        for file in cc_files(CC_COMMITTED_B)
            @test read(joinpath(output, file)) == read(joinpath(CC_COMMITTED_B, file))
        end
    end

    @testset "the committed tree: one config per run, the run list and the cluster manifest; no batch file, no decision-timing config" begin
        @test cc_files(CC_COMMITTED_B) ==
            sort!([["closed_loop_phase_b_$name.toml" for name in CC_PHASE_B_RUNS]; "run_list.toml"; joinpath("cluster", "closed_loop_phase_b.toml")])
        manifest = TOML.parsefile(joinpath(CC_COMMITTED_B, "cluster", "closed_loop_phase_b.toml"))
        @test [m["config"] for m in manifest["members"]] == stem_path.(CC_PHASE_B_RUNS)
        @test manifest["job"] == design["cluster"]
        run_list = TOML.parsefile(joinpath(CC_COMMITTED_B, "run_list.toml"))
        @test [r["name"] for r in run_list["runs"]] == CC_PHASE_B_RUNS && run_list["t_solve_s"] == snapshot["timing"]["t_solve_s"]
    end

    @testset "$name: [execution] (1, 1), t_solve = fine = coarse = the snapshot's, accepted by closed_loop_settings" for name in CC_PHASE_B_RUNS
        config = config_of(name)
        @test config["execution"]["julia_threads"] == 1 && config["execution"]["blas_threads"] == 1
        @test config["timing"]["t_solve"] == config["timing"]["fine"] == config["timing"]["coarse"] == snapshot["timing"]["t_solve_s"]
        # Needs closed_loop_settings to accept "full_state" for every run but r11 (PR B item B2).
        @test Base.invokelatest(closed_loop_settings, config) isa NamedTuple
    end

    @testset "run differences: r8-r10 from r3 only in seed; r1 the constant feed and the nominal plant; r4 single; r11 NoCorrection, r6 at phase B's t_solve" begin
        r3 = config_of("r3")
        @test r3["estimator"]["kind"] == "full_state" && r3["rung"]["kind"] == "replanning"
        for name in ("r8", "r9", "r10")
            @test cc_without(config_of(name), "seed") == cc_without(r3, "seed")
        end
        r1 = config_of("r1")
        # Precondition: r3's plant has mismatch departures besides the operating point.
        @test sort!(collect(keys(r3["departures"]))) == ["isotherm", "operating"]
        @test r1["feed"] == Dict("kind" => "constant")
        @test r1["departures"] == Dict("operating" => r3["departures"]["operating"])
        @test cc_without(r1, "feed", "departures") == cc_without(r3, "feed", "departures")
        r4 = config_of("r4")
        @test r4["rung"] == Dict("kind" => "single") && cc_without(r4, "rung") == cc_without(r3, "rung")
        r11 = config_of("r11")
        @test r11["estimator"] == Dict("kind" => "no_correction") && cc_without(r11, "estimator") == cc_without(r3, "estimator")
        r6 = TOML.parsefile(joinpath(CC_COMMITTED, "closed_loop_pilot_r6.toml"))
        @test cc_without(r11, "timing") == cc_without(r6, "timing")
        @test cc_without(r11["timing"], "t_solve", "fine", "coarse") == cc_without(r6["timing"], "t_solve", "fine", "coarse")
    end

    @testset "seeds: r3 the r23 launch config's, r8 and r9 the r24 and r25 launch configs', r10 the first accepted from the design's sequence start; each accepted, distinct, r10 clear of the launch's" begin
        @test config_of("r3")["seed"] == launch_seed(23)
        @test config_of("r8")["seed"] == launch_seed(24)
        @test config_of("r9")["seed"] == launch_seed(25)
        # The feed design of the runs, read through r11's config (NoCorrection, readable today).
        feed_design = Base.invokelatest(closed_loop_settings, config_of("r11")).training.feed.design
        streams = sandbox_global(sandbox_global(closed_loop, :TRAINING), :training_streams)
        stream = (seed::Integer) -> Base.invokelatest(streams, Dict{String, Any}("seed" => seed)).feed
        r10 = only(filter(r -> r["name"] == "r10", design["runs"]))
        start = r10["seed_start"]
        candidates = start:(start + design["seeds"]["attempts"] - 1)
        @test config_of("r10")["seed"] == accepted_feed_trajectory(stream, candidates, feed_design).seed
        seeds = [config_of(name)["seed"] for name in ("r3", "r8", "r9", "r10")]
        @test all(seed -> accepted_feed_trajectory(stream, [seed], feed_design).rejections == 0, seeds)
        @test allunique(seeds)
        launch_seeds = [r["seed"] for r in TOML.parsefile(joinpath(CC_LAUNCH, "run_list.toml"))["runs"]]
        @test !(config_of("r10")["seed"] in launch_seeds)
        @test design["seeds"]["clear_of"] == ["experiments/configs/mpc_training/launch/run_list.toml"]
    end

    # The tool's behaviour on designs it can read today: phase B's design with every run on
    # NoCorrection. The seeds, t_solve and missing batch file do not depend on the estimator.
    no_correction = deepcopy(design)
    foreach(r -> r["estimator"] = "no_correction", no_correction["runs"])
    main = sandbox_global(tool, :main)
    @testset "on NoCorrection: seeds from seed_from and seed_start, t_solve the snapshot's, no batch file" begin
        output = joinpath(mktempdir(), "phase_b")
        Base.invokelatest(main, cc_write_design(no_correction), output)
        written = (name::AbstractString) -> TOML.parsefile(joinpath(output, "closed_loop_phase_b_$name.toml"))
        @test [written(name)["seed"] for name in ("r3", "r8", "r9", "r10")] == [config_of(name)["seed"] for name in ("r3", "r8", "r9", "r10")]
        @test [written(name)["seed"] for name in ("r3", "r8", "r9")] == launch_seed.([23, 24, 25])
        @test all(name -> written(name)["timing"]["t_solve"] == snapshot["timing"]["t_solve_s"], CC_PHASE_B_RUNS)
        @test !isdir(joinpath(output, "batch"))
        @test isfile(joinpath(output, "cluster", "closed_loop_phase_b.toml"))
    end

    @testset "refusals: a seed_from run whose seed the class range rejects; r10's sequence on a launch seed" begin
        # A base whose class range is narrowed, so that some seeds are rejected, and a config
        # holding a seed it rejects (found here, the precondition), named by r8's seed_from.
        base = TOML.parsefile(joinpath(repository, design["base"]))
        base["feed"]["y_range"] = [0.1229, 0.155]
        narrowed = joinpath(mktempdir(), "base.toml")
        open(io -> TOML.print(io, base), narrowed, "w")
        feed_design = Base.invokelatest(closed_loop_settings, merge(config_of("r11"), Dict("feed" => base["feed"]))).training.feed.design
        streams = sandbox_global(sandbox_global(closed_loop, :TRAINING), :training_streams)
        rejected = findfirst(seed -> feed_trajectory(Base.invokelatest(streams, Dict{String, Any}("seed" => seed)).feed, feed_design) === nothing, 1:2000)
        @test rejected !== nothing
        seed_file = joinpath(mktempdir(), "rejected.toml")
        write(seed_file, "seed = $rejected\n")
        rejecting = deepcopy(no_correction)
        rejecting["base"] = narrowed
        rejecting["runs"] = [merge(only(filter(r -> r["name"] == "r8", no_correction["runs"])), Dict("seed_from" => seed_file))]
        output = joinpath(mktempdir(), "rejected")
        message = cc_refusal(() -> Base.invokelatest(main, cc_write_design(rejecting), output))
        @test occursin("r8", message) && occursin("$rejected", message) && occursin("class range", message)
        @test !isdir(output)

        colliding = deepcopy(no_correction)
        colliding["runs"] = [merge(only(filter(r -> r["name"] == "r10", no_correction["runs"])), Dict("seed_start" => launch_seed(23)))]
        output = joinpath(mktempdir(), "colliding")
        message = cc_refusal(() -> Base.invokelatest(main, cc_write_design(colliding), output))
        @test occursin("r10", message) && occursin("$(launch_seed(23))", message) && occursin("run_list.toml", message)
        @test !isdir(output)
    end
end

@testset "CL30: the committed W21b snapshot: t_solve by the rule of Sec. 2.1 from its maximum, its budget and block size phase B's [closed-loop plan Sec. 2.1; PR B item B9, choice 1]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    snapshot = TOML.parsefile(CC_SNAPSHOT)
    timing = snapshot["timing"]
    design = TOML.parsefile(CC_DESIGN_B)
    @test snapshot["run_id"] == "decision_timing_20261219T180655.039Z_65a3662"
    @test occursin("do not edit", first(readlines(CC_SNAPSHOT)))
    @test design["timing"]["t_solve_from"] == "snapshot" && joinpath(repository, design["timing"]["snapshot"]) == CC_SNAPSHOT
    search = design["controller"]["search"]
    @test (timing["max_evaluations"], timing["block_size"]) == (search["max_evaluations"], search["block_size"])
    launch = TOML.parsefile(joinpath(repository, timing["design"]))
    @test timing["design"] == design["timing"]["design"] && timing["t_solve_launch_s"] == launch["timing"]["t_solve"]
    # The rule by hand, as CL22: the controller's max_dt (1 s) is the larger and a multiple of
    # the plant's, so the admissible values are whole seconds that pass check_timing with
    # fine = coarse = t_solve on the plant numerics of the base.
    base = TOML.parsefile(joinpath(repository, design["base"]))
    n = base["numerics"]
    @test design["controller"]["numerics"]["max_dt"] == 1.0 && n["max_dt"] < 1.0 && isinteger(1.0 / n["max_dt"])
    b = base["timing"]
    admissible = (x::Real) -> try
        check_timing(DecisionTiming(; start = b["start"], coarse = x, fine = x, window = b["window"], t_solve = x, min_gap = b["min_gap"]); max_dt = n["max_dt"], first_dt = n["first_dt"], min_dt = n["min_dt"])
        true
    catch exception
        exception isa ArgumentError || rethrow()
        false
    end
    t = max(1.0, ceil(timing["maximum_decision_s"]))
    while !admissible(t)
        t += 1.0
    end
    @test timing["t_solve_s"] == max(launch["timing"]["t_solve"], t)
end

@testset "CL46: phase B's check run r12 regenerates byte for byte and is r3 without the isotherm mismatch [closed-loop plan Sec. 5; user, 2026-12-23]" begin
    tool = shared_sandbox(CC_TOOL)
    design = TOML.parsefile(CC_DESIGN_CHECK)
    stem = "experiments/configs/closed_loop/phase_b_check/closed_loop_phase_b_check_r12.toml"

    @testset "the design: set phase_b_check, one run r12" begin
        @test design["set"] == "phase_b_check"
        @test [r["name"] for r in design["runs"]] == ["r12"]
    end

    @testset "regenerated byte-identical to the committed tree" begin
        output = joinpath(mktempdir(), "phase_b_check")
        Base.invokelatest(sandbox_global(tool, :main), CC_DESIGN_CHECK, output)
        @test cc_files(output) == cc_files(CC_COMMITTED_CHECK)
        for file in cc_files(CC_COMMITTED_CHECK)
            @test read(joinpath(output, file)) == read(joinpath(CC_COMMITTED_CHECK, file))
        end
    end

    @testset "r12 is phase B's r3 without [departures.isotherm]; the operating departure and the seed r3's" begin
        r3 = TOML.parsefile(joinpath(CC_COMMITTED_B, "closed_loop_phase_b_r3.toml"))
        r12 = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), stem))
        # Precondition: r3's plant has the isotherm mismatch besides the operating point.
        @test sort!(collect(keys(r3["departures"]))) == ["isotherm", "operating"]
        expected = deepcopy(r3)
        delete!(expected["departures"], "isotherm")
        @test r12 == expected
        @test r12["departures"]["operating"] == r3["departures"]["operating"]
        @test r12["seed"] == r3["seed"]
    end

    @testset "the cluster manifest: one member, r12's config with experiments/closed_loop.jl" begin
        manifest = TOML.parsefile(joinpath(CC_COMMITTED_CHECK, "cluster", "closed_loop_phase_b_check.toml"))
        @test length(manifest["members"]) == 1
        member = only(manifest["members"])
        @test member["config"] == stem && member["script"] == "experiments/closed_loop.jl"
    end
end
