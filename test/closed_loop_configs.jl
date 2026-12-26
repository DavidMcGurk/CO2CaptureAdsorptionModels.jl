# Tests CL20, CL29, CL30, CL46 and CL51 of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W28; PR B items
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

# CL51 (docs/plans/mpc-closed-loop-harness.md, Sec. 4; W38, Sec. 3 "W21c interfaces"): the W21c
# timing batch's configs (tools/closed_loop_design_w21c.toml into w21c/ and w21c_fallback/) and
# its smoke set (tools/closed_loop_design_w21c_smoke.toml into w21c_smoke/). Expected values
# are the plan's: the target 5 s (user, 2026-12-24), the fallback target 10 s (question 15 (d)),
# the worker counts, run order, [run] and budgets of Sec. 2.1 and questions 12 (a) and 14 (a).
if !@isdefined(CC_DESIGN_W21C)
    const CC_DESIGN_W21C = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "closed_loop_design_w21c.toml")
    const CC_DESIGN_W21C_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "closed_loop_design_w21c_smoke.toml")
    const CC_COMMITTED_PARENT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "closed_loop")
    const CC_PREDICT_TIMING = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "predict_timing.jl")
    # Sec. 2.1, Configurations and processes: 1, 2, 4, 8 and 10 workers per search.
    const CC_W21C_WORKERS = [1, 2, 4, 8, 10]
    # Sec. 2.1, Run: each search's 1-worker run first (the CL12 reference), then 10, 8, 4, 2.
    const CC_W21C_RUN_ORDER = [1, 10, 8, 4, 2]
    # W38's search names with their block size and budget: questions 12 (a) and 14 (a).
    const CC_W21C_SEARCHES = (
        current_b4 = (block_size = 4, max_evaluations = 20),
        current_b8 = (block_size = 8, max_evaluations = 20),
        variant_b10 = (block_size = 10, max_evaluations = 40),
    )
end

"""
    cc_w21c_stem(set::AbstractString, search::AbstractString, workers::Integer) -> String

The member stem of W38: `<set>_<search>_w<workers>`.
"""
cc_w21c_stem(set::AbstractString, search::AbstractString, workers::Integer) = "$(set)_$(search)_w$(workers)"

"""
    cc_w21c_path(set::AbstractString, stem::AbstractString) -> String

The repository path of the member config `stem` of the set `set`, as a batch config names it.
"""
cc_w21c_path(set::AbstractString, stem::AbstractString) = "experiments/configs/closed_loop/$set/$stem.toml"

"""
    cc_batch_members(path::AbstractString) -> Vector{Tuple{String, String, Int}}

`(script, config, concurrency)` of every member of the launcher batch config at `path`,
phases in order, members in order within each phase.
"""
function cc_batch_members(path::AbstractString)
    members = Tuple{String, String, Int}[]
    for phase in TOML.parsefile(path)["phases"], member in phase["members"]
        push!(members, (member["script"], member["config"], phase["concurrency"]))
    end
    return members
end

"""
    cc_without_workers(config::AbstractDict) -> Dict

A copy of the run config `config` without `[controller] workers` and
`[execution] julia_threads`, the two entries in which members of one search may differ.
"""
function cc_without_workers(config::AbstractDict)
    stripped = deepcopy(Dict{String, Any}(config))
    delete!(stripped["controller"], "workers")
    delete!(stripped["execution"], "julia_threads")
    return stripped
end

"""
    cc_check_both_numerics(config::AbstractDict) -> Bool

Whether `check_timing` accepts the `[timing]` of the run config `config` on the plant's
`[numerics]` and on the controller's `[controller.numerics]`; an error of `check_timing`
propagates.
"""
function cc_check_both_numerics(config::AbstractDict)
    t = config["timing"]
    timing = DecisionTiming(; start = t["start"], coarse = t["coarse"], fine = t["fine"], window = t["window"], t_solve = t["t_solve"], min_gap = t["min_gap"])
    for n in (config["numerics"], config["controller"]["numerics"])
        check_timing(timing; max_dt = n["max_dt"], first_dt = n["first_dt"], min_dt = n["min_dt"])
    end
    return true
end

@testset "CL51: the W21c batch, fallback and smoke configs regenerate byte for byte; members differ only in workers; t_solve the design's target on both grids; run order of Sec. 2.1; refusals [closed-loop plan Sec. 2.1, W38; as CL20]" begin
    tool = shared_sandbox(CC_TOOL)
    main = sandbox_global(tool, :main)
    closed_loop_settings = sandbox_global(sandbox_global(tool, :CLOSED_LOOP), :closed_loop_settings)
    repository = pkgdir(CO2CaptureAdsorptionModels)
    design = TOML.parsefile(CC_DESIGN_W21C)
    base = TOML.parsefile(joinpath(repository, design["base"]))
    base_seed = CO2CaptureAdsorptionModels.config_seed(base)
    t_solve_launch = TOML.parsefile(joinpath(repository, design["timing"]["design"]))["timing"]["t_solve"]
    set = design["set"]
    fallback_set = "$(set)_fallback"
    committed = joinpath(CC_COMMITTED_PARENT, set)
    committed_fallback = joinpath(CC_COMMITTED_PARENT, fallback_set)
    output = mktempdir()
    Base.invokelatest(main, CC_DESIGN_W21C, output)
    member = (stem::AbstractString) -> TOML.parsefile(joinpath(output, set, "$stem.toml"))
    fallback_member = (stem::AbstractString) -> TOML.parsefile(joinpath(output, fallback_set, "$stem.toml"))
    closed_loop_stems = [cc_w21c_stem(set, String(search), w) for search in keys(CC_W21C_SEARCHES) for w in CC_W21C_WORKERS]

    @testset "CL51 (design): set w21c, target 5 s, fallback 10 s of current_b4 at 1-10 workers, no UKF members yet [Sec. 2.1; questions 12 (a), 15 (d)]" begin
        @test design["kind"] == "w21c" && set == "w21c"
        # The user's target of 2026-12-24 and the fallback target of question 15 (d).
        @test design["timing"]["target_s"] == 5.0
        @test design["fallback"]["target_s"] == 10.0
        @test design["fallback"]["search"] == "current_b4" && design["fallback"]["workers"] == CC_W21C_WORKERS
        @test design["workers"] == CC_W21C_WORKERS
        @test sort!([s["name"] for s in design["searches"]]) == sort!(String.(collect(keys(CC_W21C_SEARCHES))))
        # PR C's design; the follow-up commit that sets ukf_members (Sec. 6, row 11a) adds the UKF members' case here.
        @test design["ukf_members"] == false
        @test design["estimator"] == "no_correction"
        @test design["batch"]["concurrency"] == 1
        # Precondition of the off-grid refusals: the controller's max_dt is 1 s, so 4.9 s and 9.9 s are off its grid.
        @test design["controller"]["numerics"]["max_dt"] == 1.0
        @test t_solve_launch == 2.0
    end

    @testset "CL51 (a): w21c/ and w21c_fallback/ regenerated byte-identical to the committed trees, and nothing else written [Sec. 2.1, W38]" begin
        @test sort!(readdir(output)) == sort!([set, fallback_set])
        expected = sort!(
            [
                ["$stem.toml" for stem in closed_loop_stems]; "$(set)_profile.toml"; "run_list.toml"; joinpath("batch", "closed_loop_$set.toml")
            ]
        )
        @test cc_files(committed) == expected
        @test cc_files(joinpath(output, set)) == cc_files(committed)
        for file in cc_files(committed)
            @test read(joinpath(output, set, file)) == read(joinpath(committed, file))
        end
        expected_fallback = sort!(
            [
                ["$(cc_w21c_stem(fallback_set, "current_b4", w)).toml" for w in CC_W21C_WORKERS];
                "run_list.toml";
                [joinpath("batch", "closed_loop_$(fallback_set)_w$w.toml") for w in CC_W21C_WORKERS]
            ]
        )
        @test cc_files(committed_fallback) == expected_fallback
        @test cc_files(joinpath(output, fallback_set)) == cc_files(committed_fallback)
        for file in cc_files(committed_fallback)
            @test read(joinpath(output, fallback_set, file)) == read(joinpath(committed_fallback, file))
        end
    end

    @testset "CL51 (b): every member: the base's seed, plant and feed; blas_threads 1, julia_threads = workers; NoCorrection, re-planning; 2 warm-up of 8 cycles; accepted by closed_loop_settings [Sec. 2.1]" begin
        for search in keys(CC_W21C_SEARCHES), w in CC_W21C_WORKERS
            config = member(cc_w21c_stem(set, String(search), w))
            @test config["seed"] == base_seed
            for table in ("case", "departures", "feed", "numerics", "decision_bounds", "measurements")
                @test config[table] == base[table]
            end
            @test config["execution"]["blas_threads"] == 1
            @test config["execution"]["julia_threads"] == w && config["controller"]["workers"] == w
            @test config["estimator"]["kind"] == "no_correction" && config["rung"]["kind"] == "replanning"
            # Sec. 2.1, Population: 2 warm-up cycles and 6 timed.
            @test config["run"]["warmup_cycles"] == 2 && config["run"]["cycles"] == 8
            @test Base.invokelatest(closed_loop_settings, config) isa NamedTuple
        end
    end

    @testset "CL51 (c): members of one search differ only in [controller] workers and [execution] julia_threads; block size and budget as questions 12 (a), 14 (a) [Sec. 2.1, W38]" begin
        current = TOML.parsefile(CC_DESIGN_B)["controller"]["search"]
        for (search, expected) in pairs(CC_W21C_SEARCHES)
            reference = member(cc_w21c_stem(set, String(search), 1))
            for w in CC_W21C_WORKERS[2:end]
                @test cc_without_workers(member(cc_w21c_stem(set, String(search), w))) == cc_without_workers(reference)
            end
            s = reference["controller"]["search"]
            @test (s["block_size"], s["max_evaluations"]) == (expected.block_size, expected.max_evaluations)
            # Question 14 (a): initial frame and minimum mesh stay the current search's (phase B's).
            @test (s["initial_frame_size"], s["min_mesh_size"]) == (current["initial_frame_size"], current["min_mesh_size"])
            if search === :variant_b10
                @test s["direction_type"] == "ORTHO 2N"
                @test s["extra"] == Dict("MEGA_SEARCH_POLL" => true, "TRIAL_POINT_MAX_ADD_UP" => 10, "MAX_BLOCK_EVAL" => 6)
                # A Bool, not 1 (true == 1 in Julia, so the comparison above cannot tell them apart).
                @test s["extra"]["MEGA_SEARCH_POLL"] === true
            else
                @test s["direction_type"] == current["direction_type"] && !haskey(s, "extra")
            end
        end
    end

    @testset "CL51 (d): [timing] fine = coarse = t_solve = the design's target, passing check_timing on both models' numerics, at or above t_solve_launch [Sec. 2.1]" begin
        for stem in closed_loop_stems
            config = member(stem)
            t = config["timing"]
            @test t["t_solve"] == t["fine"] == t["coarse"] == design["timing"]["target_s"]
            @test cc_check_both_numerics(config)
            @test t["t_solve"] >= t_solve_launch
        end
    end

    @testset "CL51 (e): the profile is a predict_timing config on the base's plant and seed [Sec. 2.1, Per-candidate profile]" begin
        profile = member("$(set)_profile")
        timing_settings = sandbox_global(shared_sandbox(CC_PREDICT_TIMING), :timing_settings)
        @test Base.invokelatest(timing_settings, profile) isa NamedTuple
        @test profile["departures"] == base["departures"] && profile["seed"] == base_seed
    end

    @testset "CL51 (f): batch order as Sec. 2.1 (profile; variant 1, 10, 8, 4, 2; current b4 1, 10, then 8, 4, 2; current b8), concurrency 1, member_timeout the design's; run_list as W38 [Sec. 2.1, Run]" begin
        order = [
            "$(set)_profile";
            [cc_w21c_stem(set, "variant_b10", w) for w in CC_W21C_RUN_ORDER];
            [cc_w21c_stem(set, "current_b4", w) for w in (1, 10)];
            # The UKF members go here once ukf_members is true (follow-up commit).
            [cc_w21c_stem(set, "current_b4", w) for w in (8, 4, 2)];
            [cc_w21c_stem(set, "current_b8", w) for w in CC_W21C_RUN_ORDER]
        ]
        batch_path = joinpath(output, set, "batch", "closed_loop_$set.toml")
        members = cc_batch_members(batch_path)
        @test [m[2] for m in members] == cc_w21c_path.(set, order)
        @test [m[1] for m in members] == ["experiments/predict_timing.jl"; fill("experiments/closed_loop.jl", length(order) - 1)]
        @test all(m -> m[3] == 1, members)
        batch = TOML.parsefile(batch_path)
        @test batch["member_timeout"] == design["batch"]["member_timeout"] && batch["seed"] == base_seed

        run_list = TOML.parsefile(joinpath(output, set, "run_list.toml"))
        @test run_list["set"] == set && run_list["seed"] == base_seed && run_list["t_solve_s"] == design["timing"]["target_s"]
        @test sort!([m["config"] for m in run_list["members"]]) == sort!(cc_w21c_path.(set, order))
        for entry in run_list["members"]
            if entry["config"] == cc_w21c_path(set, "$(set)_profile")
                @test entry["kind"] == "predict_timing"
                continue
            end
            @test entry["kind"] == "closed_loop"
            search = Symbol(entry["search"])
            @test entry["block_size"] == CC_W21C_SEARCHES[search].block_size
            @test entry["config"] == cc_w21c_path(set, cc_w21c_stem(set, entry["search"], entry["workers"]))
        end
    end

    @testset "CL51 (g): fallback members at fine = coarse = t_solve = 10 s, passing check_timing; otherwise the 5 s member of the same worker count [Sec. 2.1, Fallback target 10 s; question 15 (d)]" begin
        for w in CC_W21C_WORKERS
            fallback = fallback_member(cc_w21c_stem(fallback_set, "current_b4", w))
            five = member(cc_w21c_stem(set, "current_b4", w))
            t = fallback["timing"]
            @test t["t_solve"] == t["fine"] == t["coarse"] == design["fallback"]["target_s"] == 10.0
            @test cc_check_both_numerics(fallback)
            @test cc_without(fallback, "timing") == cc_without(five, "timing")
            @test cc_without(t, "t_solve", "fine", "coarse") == cc_without(five["timing"], "t_solve", "fine", "coarse")
            @test Base.invokelatest(closed_loop_settings, fallback) isa NamedTuple
        end
        @test TOML.parsefile(joinpath(output, fallback_set, "run_list.toml"))["t_solve_s"] == 10.0
    end

    @testset "CL51 (h): each fallback batch config holds the 1-worker member, then its own count; the 1-worker one holds it once [Sec. 2.1, Confirmation batch; W38]" begin
        path = (w::Integer) -> cc_w21c_path(fallback_set, cc_w21c_stem(fallback_set, "current_b4", w))
        for w in CC_W21C_WORKERS
            members = cc_batch_members(joinpath(output, fallback_set, "batch", "closed_loop_$(fallback_set)_w$w.toml"))
            @test [m[2] for m in members] == (w == 1 ? [path(1)] : [path(1), path(w)])
            @test all(m -> m[1] == "experiments/closed_loop.jl", members)
        end
    end

    @testset "CL51 (i): t_solve read from the design: a design at 6 s and fallback 12 s gives members at 6 s and fallback members at 12 s [Sec. 2.1, W38]" begin
        changed = deepcopy(design)
        changed["timing"]["target_s"] = 6.0
        changed["fallback"]["target_s"] = 12.0
        moved = mktempdir()
        Base.invokelatest(main, cc_write_design(changed), moved)
        for stem in closed_loop_stems
            t = TOML.parsefile(joinpath(moved, set, "$stem.toml"))["timing"]
            @test t["t_solve"] == t["fine"] == t["coarse"] == 6.0
        end
        for w in CC_W21C_WORKERS
            t = TOML.parsefile(joinpath(moved, fallback_set, "$(cc_w21c_stem(fallback_set, "current_b4", w)).toml"))["timing"]
            @test t["t_solve"] == t["fine"] == t["coarse"] == 12.0
        end
    end

    @testset "CL51 (j): refused, writing nothing: a target below t_solve_launch (1 s), off the 1 s grid (4.9 s); a fallback off the grid (9.9 s) or below the target (4 s) [Sec. 2.1, W38]" begin
        cases = (
            ("target_s", 1.0, "1.0 s"),
            ("target_s", 4.9, "4.9 s"),
            ("fallback", 9.9, "9.9 s"),
            ("fallback", 4.0, "4.0 s"),
        )
        for (entry, value, named) in cases
            changed = deepcopy(design)
            entry == "target_s" ? (changed["timing"]["target_s"] = value) : (changed["fallback"]["target_s"] = value)
            refused = mktempdir()
            message = cc_refusal(() -> Base.invokelatest(main, cc_write_design(changed), refused))
            @test occursin(named, message)
            if entry == "target_s" && value == 1.0
                @test occursin("t_solve_launch", message)
            end
            @test isempty(readdir(refused))
        end
    end

    @testset "CL51 (k): the smoke set w21c_smoke/ regenerated byte-identical; its two members differ only in workers [W38; CL53]" begin
        smoke = TOML.parsefile(CC_DESIGN_W21C_SMOKE)
        smoke_set = smoke["set"]
        @test smoke_set == "w21c_smoke" && !haskey(smoke, "fallback")
        smoke_output = mktempdir()
        Base.invokelatest(main, CC_DESIGN_W21C_SMOKE, smoke_output)
        @test readdir(smoke_output) == [smoke_set]
        committed_smoke = joinpath(CC_COMMITTED_PARENT, smoke_set)
        stems = [cc_w21c_stem(smoke_set, "current_b2", w) for w in (1, 2)]
        @test cc_files(committed_smoke) ==
            sort!([["$stem.toml" for stem in stems]; "run_list.toml"; joinpath("batch", "closed_loop_$smoke_set.toml")])
        @test cc_files(joinpath(smoke_output, smoke_set)) == cc_files(committed_smoke)
        for file in cc_files(committed_smoke)
            @test read(joinpath(smoke_output, smoke_set, file)) == read(joinpath(committed_smoke, file))
        end
        configs = [TOML.parsefile(joinpath(committed_smoke, "$stem.toml")) for stem in stems]
        @test cc_without_workers(configs[2]) == cc_without_workers(configs[1])
        @test [c["execution"]["julia_threads"] for c in configs] == [1, 2] && all(c -> c["execution"]["blas_threads"] == 1, configs)
        @test all(c -> c["timing"]["t_solve"] == c["timing"]["fine"] == c["timing"]["coarse"] == smoke["timing"]["target_s"], configs)
        @test all(cc_check_both_numerics, configs)
        @test [m[2] for m in cc_batch_members(joinpath(committed_smoke, "batch", "closed_loop_$smoke_set.toml"))] == cc_w21c_path.(smoke_set, stems)
    end
end
