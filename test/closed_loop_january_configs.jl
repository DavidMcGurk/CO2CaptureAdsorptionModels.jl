# Tests JC1-JC15 of docs/plans/mpc-january-monte-carlo.md, Sec. 6.1 (C1 and C5, agreed with
# the user on 2026-12-31): the January path of tools/closed_loop_configs.jl (kind =
# "january", tools/closed_loop_design_january.toml), its committed tree
# experiments/configs/closed_loop/january/, and the tracked copies of tools/closed_loop_january_inputs.jl.
# Expected values by hand, recomputed here from the package's feed and random-number code, or
# read from the launch's files; never from the tool under test. No simulation; writes only
# under temporary directories.
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(JC_TOOL)
    const JC_ROOT = pkgdir(CO2CaptureAdsorptionModels)
    const JC_TOOL = joinpath(JC_ROOT, "tools", "closed_loop_configs.jl")
    const JC_INPUTS = joinpath(JC_ROOT, "tools", "closed_loop_january_inputs.jl")
    const JC_DESIGN = joinpath(JC_ROOT, "tools", "closed_loop_design_january.toml")
    const JC_COMMITTED = joinpath(JC_ROOT, "experiments", "configs", "closed_loop", "january")
    const JC_LAUNCH_DESIGN = joinpath(JC_ROOT, "tools", "mpc_training_design_launch.toml")
    const JC_LAUNCH_RUN_LIST = joinpath(JC_ROOT, "experiments", "configs", "mpc_training", "launch", "run_list.toml")
    # The launch's design seed and its eight mismatched plants (four per level), five fields each.
    const JC_DESIGN_SEED = 20261217
    const JC_LAUNCH_DRAWS = 8 * 5
    # Mismatch half-widths of the launch design's [mismatch.levels].
    const JC_H = (mild = 0.05, severe = 0.15)
    # The approved member set (JC7).
    const JC_COUNTS = Dict("r1" => 18, "r3" => 18, "r4" => 36, "r5" => 16, "r6" => 16)
    # The map baseline's [baseline] table (harness plan amendment 3, details agreed 2026-12-31).
    const JC_BASELINE = Dict("map" => "tools/uss_map_january.csv", "levels" => "tools/uss_map_january_levels.csv", "target" => "t2")
    const JC_REPEATS = 1
end

"""
    jc_files(root::AbstractString) -> Vector{String}

The files under `root`, relative to it, sorted.
"""
function jc_files(root::AbstractString)
    files = String[]
    for (path, _, names) in walkdir(root)
        append!(files, relpath.(joinpath.(path, names), root))
    end
    return sort!(files)
end

"""
    jc_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws; an empty string if it throws nothing.
"""
function jc_refusal(f::Function)
    try
        f()
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

"""
    jc_tool(name::Symbol) -> Any

The global `name` of the config tool, loaded once into its shared sandbox.
"""
jc_tool(name::Symbol) = sandbox_global(shared_sandbox(JC_TOOL), name)

# `name(args...; kwargs...)` of the config tool, through `invokelatest` (anonymous, since a
# keyword splat takes no annotation).
jc_call = (name::Symbol, args...; kwargs...) -> Base.invokelatest(jc_tool(name), args...; kwargs...)

"""
    jc_run_list() -> Dict{String, Any}

The committed January run list.
"""
jc_run_list() = TOML.parsefile(joinpath(JC_COMMITTED, "run_list.toml"))

"""
    jc_config(stem::AbstractString) -> Dict{String, Any}

The committed config of the member `stem`.
"""
jc_config(stem::AbstractString) = TOML.parsefile(joinpath(JC_COMMITTED, "$stem.toml"))

"""
    jc_settings(config::AbstractDict) -> NamedTuple

`closed_loop_settings` of the closed-loop script on `config`.
"""
jc_settings(config::AbstractDict) = Base.invokelatest(sandbox_global(jc_tool(:CLOSED_LOOP), :closed_loop_settings), config)

"""
    jc_feed_stream(seed::Integer) -> StableRNG

The feed stream of a run with `seed` (`training_streams` of experiments/mpc_training.jl).
"""
jc_feed_stream(seed::Integer) = Base.invokelatest(sandbox_global(sandbox_global(jc_tool(:CLOSED_LOOP), :TRAINING), :training_streams), Dict{String, Any}("seed" => seed)).feed

"""
    jc_cycles(settings::NamedTuple) -> NamedTuple

`(; c_max, c_min, c_nom)` (s) of a member: t_press + t_ads + t_bd + t_evac at the decision
bounds' t_ads_max and t_ads_min and at the controller's nominal t_ads.
"""
function jc_cycles(settings::NamedTuple)
    o = settings.training.p.operating
    bounds = settings.training.bounds
    cycle = (t_ads::Real) -> o.t_press + t_ads + o.t_bd + o.t_evac
    return (; c_max = cycle(bounds.t_ads_max), c_min = cycle(bounds.t_ads_min), c_nom = cycle(settings.p_controller.operating.t_ads))
end

"""
    jc_factors(departures::AbstractDict) -> Dict{String, Float64}

The isotherm factors of a `[departures]` table by dotted field name ("isotherm.b_0.CO2").
"""
function jc_factors(departures::AbstractDict)
    factors = Dict{String, Float64}()
    isotherm = get(departures, "isotherm", Dict{String, Any}())
    for (parameter, species) in isotherm, (name, value) in species
        factors["isotherm.$parameter.$name"] = value
    end
    return factors
end

"""
    jc_expected_new_factors() -> Dict{String, Dict{String, Float64}}

The factors of mild5 and severe5 recomputed by hand: `StableRNG(20261217)`, the launch's 40
draws skipped, then five at h = 0.05 (mild5) and five at h = 0.15 (severe5), in the launch
design's field order, each 1 + h (2u - 1).
"""
function jc_expected_new_factors()
    fields = String.(TOML.parsefile(JC_LAUNCH_DESIGN)["mismatch"]["fields"])
    rng = StableRNG(JC_DESIGN_SEED)
    for _ in 1:JC_LAUNCH_DRAWS
        rand(rng)
    end
    mild = Dict(field => 1 + JC_H.mild * (2 * rand(rng) - 1) for field in fields)
    severe = Dict(field => 1 + JC_H.severe * (2 * rand(rng) - 1) for field in fields)
    return Dict("mild5" => mild, "severe5" => severe)
end

"""
    jc_clear_seeds(design::AbstractDict) -> Set{Int}

The seeds of every path of the design's `[seeds] clear_of`: a run list's `[[runs]]` seeds, or
the `seed` of every config under a directory.
"""
function jc_clear_seeds(design::AbstractDict)
    seeds = Set{Int}()
    for entry in design["seeds"]["clear_of"]
        path = joinpath(JC_ROOT, entry)
        if isfile(path)
            union!(seeds, Int(run["seed"]) for run in TOML.parsefile(path)["runs"])
        else
            for (directory, _, names) in walkdir(path), name in filter(endswith(".toml"), names)
                config = TOML.parsefile(joinpath(directory, name))
                haskey(config, "seed") && config["seed"] isa Integer && push!(seeds, config["seed"])
            end
        end
    end
    return seeds
end

"""
    jc_member_windows(run::AbstractDict, design::AbstractDict) -> NamedTuple

`(; W, L)` of a run-list entry by the approved rule: W = 250 and L = 100 for R1, R4, R5 on the
nominal plant and severe1 and the repeat; W = 150 and L = 0 otherwise.
"""
function jc_member_windows(run::AbstractDict, design::AbstractDict)
    window = design["window"]
    objective = run["repeat"] || (run["rung"] in window["objective_rungs"] && run["plant"] in window["objective_plants"])
    return objective ? (; W = window["objective_scored_nominal_cycles"], L = window["end_hold_cycles"]) : (; W = window["scored_nominal_cycles"], L = 0)
end

@testset "JC4: window and run length on a hand case: T_0 = 5 c_max, T_1 = T_0 + W c_nom, cycle limit ceil(T_1 / c_min) + L, feed duration = the longest limit x c_max [January plan Sec. 3.3, Sec. 6.1]" begin
    # Hand case: c_max 230 s, c_min 130 s, c_nom 180 s, W = 3 nominal cycles.
    window = jc_call(:january_window, 230.0, 130.0, 180.0; start_longest_cycles = 5, scored_nominal_cycles = 3, end_hold_cycles = 0)
    @test (window.score_start, window.score_end, window.cycles) == (1150.0, 1690.0, 13)
    held = jc_call(:january_window, 230.0, 130.0, 180.0; start_longest_cycles = 5, scored_nominal_cycles = 3, end_hold_cycles = 2)
    @test (held.score_start, held.score_end, held.cycles) == (1150.0, 1690.0, 15)
    @test jc_call(:january_feed_duration, [13, 15], 230.0) == 3450.0
end

@testset "JC6 (a): the held feed on a hand case: the drawn pieces up to T_1, the piece holding T_1 split there, the hold from T_1 to the end [January plan Sec. 3.3, question 6 (a)]" begin
    t = collect(0.0:10.0:1300.0)
    y = [0.12 + 1.0e-4 * k for k in eachindex(t)]
    f = [0.6 + 1.0e-3 * k for k in eachindex(t)]
    trajectory = CO2CaptureAdsorptionModels.FeedTrajectory(:parametric, t, y, f, 0.15, 1400.0)
    table = jc_call(:held_feed_table, trajectory, (0.14, 0.8), 1234.5)
    kept = findall(<(1234.5), t)
    @test last(t[kept]) == 1230.0
    @test table.t == [t[kept]; 1234.5]
    @test table.y_feed == [y[kept]; 0.14]
    @test table.flow_factor == [f[kept]; 0.8]
    @test table.t_end == 1400.0
    # On a grid point the hold replaces that point's piece.
    on_grid = jc_call(:held_feed_table, trajectory, (0.14, 0.8), 1230.0)
    @test on_grid.t == [t[t .< 1230.0]; 1230.0] && last(on_grid.y_feed) == 0.14
end

@testset "JC13 (a): the walltime rule on a hand case: ceil(1.5 x cycles x cost x spacing / 3600) h, at most the cap [January plan Sec. 6.1, decision B]" begin
    # 100 cycles at 60 s with spacing 9/8: 1.5 x 6750 s = 10125 s, so 3 h.
    @test jc_call(:block_walltime_s, 100, 60.0, 1.125; walltime_factor = 1.5, max_walltime_s = 259200) == 10800
    @test jc_call(:block_walltime_s, 100, 72.0, 1.0; walltime_factor = 1.5, max_walltime_s = 259200) == 10800
    @test jc_call(:block_walltime_s, 1000, 1000.0, 1.0; walltime_factor = 1.5, max_walltime_s = 259200) == 259200
end

@testset "JC11 (a), JC13 (b): the tracked copies: omega and the costs copied as written with run ID and SHA-256; refused for form = \"none\", a dirty or off-main run, a row whose rung differs; nothing written when refused [January plan Sec. 6.1, decisions B and C]" begin
    inputs = shared_sandbox(JC_INPUTS)
    design = TOML.parsefile(JC_DESIGN)
    fabricate = function (; form = "constant", dirty = false, on_main = true, rung = "replanning")
        root = mktempdir()
        omega_dir = mkpath(joinpath(root, design["omega"]["source_run"]))
        write(joinpath(omega_dir, "omega.toml"), "form = \"$form\"\n" * (form == "none" ? "" : "omega = 0.7581903141550147\n"))
        provenance = "dirty = $dirty\non_origin_main = $on_main\n"
        write(joinpath(omega_dir, "provenance.toml"), provenance)
        for report in unique(s["report"] for s in design["cost"]["sources"])
            dir = mkpath(joinpath(root, report))
            write(joinpath(dir, "provenance.toml"), provenance)
            rows = ["id,machine,rung,estimator,cost_per_cycle_s"]
            for s in design["cost"]["sources"]
                s["report"] == report || continue
                push!(rows, "$(s["id"]),cluster,$(s["key"] == "replanning_full_state" ? rung : s["rung"]),$(s["estimator"]),$(length(rows)).0625")
            end
            write(joinpath(dir, "runs.csv"), join(rows, "\n") * "\n")
        end
        return root
    end
    repository = mktempdir()
    mkpath(joinpath(repository, "tools"))
    written = Base.invokelatest(sandbox_global(inputs, :main), JC_DESIGN, fabricate(); repository)
    @test length(written) == 2
    omega = TOML.parsefile(joinpath(repository, design["omega"]["copy"]))
    @test omega["omega"] === 0.7581903141550147 && omega["form"] == "constant" && omega["run_id"] == design["omega"]["source_run"]
    @test length(omega["omega_toml_sha256"]) == 64
    cost = TOML.parsefile(joinpath(repository, design["cost"]["copy"]))
    @test [row["key"] for row in cost["costs"]] == [s["key"] for s in design["cost"]["sources"]]
    # The fabricated costs are 1.0625, 2.0625, ... per report, in row order.
    @test all(row -> row["cost_per_cycle_s"] in (1.0625, 2.0625, 3.0625), cost["costs"])
    @test all(row -> length(row["runs_csv_sha256"]) == 64, cost["costs"])
    for (kwargs, needle) in (
            ((; form = "none"), "none"), ((; dirty = true), "dirty"), ((; on_main = false), "origin/main"),
            ((; rung = "single"), "rung"),
        )
        target = mktempdir()
        mkpath(joinpath(target, "tools"))
        message = jc_refusal(() -> Base.invokelatest(sandbox_global(inputs, :main), JC_DESIGN, fabricate(; kwargs...); repository = target))
        @test occursin(needle, message)
        @test isempty(readdir(joinpath(target, "tools")))
    end
end

@testset "JC1: mild5 and severe5 continue the launch's design stream (40 draws skipped, mild then severe); the first nine plants' factors are the launch run list's bit for bit [January plan Sec. 3.1, question 1 (c)]" begin
    launch = TOML.parsefile(JC_LAUNCH_DESIGN)
    @test length(launch["plants"]) == 9
    design = TOML.parsefile(JC_DESIGN)
    factors = jc_call(:january_plant_factors, launch, design["new_plants"])
    expected = jc_expected_new_factors()
    for name in ("mild5", "severe5")
        @test Dict(factors[name]) == expected[name]
    end
    @test all(v -> 0.95 <= v <= 1.05, values(expected["mild5"]))
    @test all(v -> 0.85 <= v <= 1.15, values(expected["severe5"]))
    for plant in TOML.parsefile(JC_LAUNCH_RUN_LIST)["plants"]
        @test Dict(factors[plant["name"]]) == Dict{String, Float64}(get(plant, "departures", Dict{String, Any}()))
    end
    @test isempty(factors["nominal"])
end

@testset "JC2, JC3, JC5-JC13: the committed January set [January plan Secs. 3.1-3.3, 3.9, 4, 6.1]" begin
    design = TOML.parsefile(JC_DESIGN)
    run_list = jc_run_list()
    runs = run_list["runs"]
    by_stem = Dict(run["stem"] => run for run in runs)
    configs = Dict(run["stem"] => jc_config(run["stem"]) for run in runs)
    launch_plants = Dict(p["name"] => Dict{String, Float64}(get(p, "departures", Dict{String, Any}())) for p in TOML.parsefile(JC_LAUNCH_RUN_LIST)["plants"])
    new_factors = jc_expected_new_factors()
    base = TOML.parsefile(joinpath(JC_ROOT, design["base"]))

    @testset "JC2: each member carries its plant's factors and the operating departure" begin
        for run in runs
            departures = configs[run["stem"]]["departures"]
            @test departures["operating"] == base["departures"]["operating"]
            expected = run["plant"] == "nominal" ? Dict{String, Float64}() : get(launch_plants, run["plant"], get(new_factors, run["plant"], nothing))
            @test jc_factors(departures) == expected
        end
    end

    settings = Dict(stem => jc_settings(config) for (stem, config) in configs)
    first_parametric = first(stem for stem in sort!(collect(keys(configs))) if configs[stem]["feed"]["kind"] == "parametric")
    feed_design = settings[first_parametric].training.feed.design

    @testset "JC3: one seed per slot, the first candidate the class range accepts, shared by every member of the slot, distinct and clear" begin
        starts = design["seeds"]["starts"]
        @test diff(starts) == fill(1000, length(starts) - 1)
        expected = map(starts) do start
            first(seed for seed in start:(start + design["seeds"]["attempts"] - 1) if CO2CaptureAdsorptionModels.feed_trajectory(jc_feed_stream(seed), feed_design) !== nothing)
        end
        @test allunique(expected)
        @test isdisjoint(expected, jc_clear_seeds(design))
        for run in runs
            @test configs[run["stem"]]["seed"] == expected[run["slot"]]
        end
        # Every parametric member draws its feed with the same duration (Sec. 6.1, settled during the build).
        @test all(stem -> configs[stem]["feed"]["kind"] != "parametric" || configs[stem]["feed"]["duration"] == feed_design.duration, keys(configs))
    end

    @testset "JC5: one window start, W = 150 or 250 with the hold on the objective comparison's members only, cycle limit and feed length" begin
        limits = Int[]
        for run in runs
            config, s = configs[run["stem"]], settings[run["stem"]]
            c = jc_cycles(s)
            T_0 = design["window"]["start_longest_cycles"] * c.c_max
            (; W, L) = jc_member_windows(run, design)
            T_1 = T_0 + W * c.c_nom
            @test config["run"]["score_start_s"] == T_0
            @test config["run"]["score_end_s"] == T_1
            @test get(config["run"], "end_hold_cycles", 0) == L
            @test L == 0 || haskey(config["run"], "end_hold_cycles")
            @test config["run"]["cycles"] == ceil(Int, T_1 / c.c_min) + L
            push!(limits, config["run"]["cycles"])
        end
        c = jc_cycles(first(values(settings)))
        @test feed_design.duration == maximum(limits) * c.c_max
        @test count(run -> jc_member_windows(run, design).L > 0, runs) == 8 + 16 + 16 + JC_REPEATS
    end

    @testset "JC6 (b): each held-feed member's table equals its slot's parametric draw before T_1, then the noiseless relation at the load at T_1" begin
        held = [run for run in runs if jc_member_windows(run, design).L > 0]
        @test !isempty(held)
        for run in held
            config = configs[run["stem"]]
            @test config["feed"]["kind"] == "table"
            seed = config["seed"]
            draw = CO2CaptureAdsorptionModels.feed_trajectory(jc_feed_stream(seed), feed_design)
            times, loads = CO2CaptureAdsorptionModels.load_schedule(jc_feed_stream(seed), feed_design)
            T_1 = config["run"]["score_end_s"]
            hold = CO2CaptureAdsorptionModels.load_relation(feed_design, CO2CaptureAdsorptionModels.load_at(times, loads, T_1))
            kept = findall(<(T_1), draw.t)
            @test config["feed"]["t"] == [draw.t[kept]; T_1]
            @test config["feed"]["y_feed"] == [draw.y_feed[kept]; hold[1]]
            @test config["feed"]["flow_factor"] == [draw.flow_factor[kept]; hold[2]]
            @test config["feed"]["t_end"] == feed_design.duration
        end
    end

    @testset "JC7: the member set: R1 18, R3 18, R4 36, R5 16, R6 16 and one repeat" begin
        counts = Dict(rung => count(run -> run["rung"] == rung && !run["repeat"], runs) for rung in keys(JC_COUNTS))
        @test counts == JC_COUNTS
        @test count(run -> run["repeat"], runs) == JC_REPEATS
        @test length(runs) == sum(values(JC_COUNTS)) + JC_REPEATS
        for rung in ("r4", "r5", "r6"), run in runs
            run["rung"] == rung || continue
            twin = [r for r in runs if r["rung"] == rung && r["plant"] == run["plant"] && r["slot"] == run["slot"] && !r["repeat"]]
            @test sort!([r["estimator"] for r in twin]) == ["full_state", "no_correction"]
        end
        @test Set(run["plant"] for run in runs if run["rung"] in ("r5", "r6")) == Set(["nominal", "severe1"])
        @test length(Set((run["plant"], run["slot"]) for run in runs)) == 18
    end

    @testset "JC7 (b): the 18 map-baseline members: one per scenario, [rung] kind baseline, the design's [baseline] (the January map copy at t2), R1's estimator, read by closed_loop_settings as the baseline rung" begin
        @test design["baseline"] == JC_BASELINE
        r3 = [run for run in runs if run["rung"] == "r3"]
        @test Set((run["plant"], run["slot"]) for run in r3) == Set((run["plant"], run["slot"]) for run in runs if run["rung"] == "r1")
        for run in r3
            config = configs[run["stem"]]
            @test run["kind"] == "baseline" && !run["hold"]
            @test config["rung"] == Dict("kind" => "baseline")
            @test config["baseline"] == JC_BASELINE
            @test config["estimator"] == Dict("kind" => "no_correction")
            @test settings[run["stem"]].rung === :baseline && settings[run["stem"]].baseline !== nothing
        end
        @test all(!haskey(configs[run["stem"]], "baseline") for run in runs if run["rung"] != "r3")
    end

    r4 = [stem for stem in keys(configs) if by_stem[stem]["rung"] == "r4"]
    @testset "JC8: every R4 member has the same controller, search, timing, bounds and delay model" begin
        reference = configs[first(r4)]
        strip_css = (c::AbstractDict) -> Dict(k => v for (k, v) in c["controller"] if k != "css")
        for stem in r4
            config = configs[stem]
            @test strip_css(config) == strip_css(reference)
            for table in ("timing", "decision_bounds", "delay_model")
                @test config[table] == reference[table]
            end
        end
    end

    omega = TOML.parsefile(joinpath(JC_ROOT, design["omega"]["copy"]))
    @testset "JC9: each R5 config is its R4 partner but for omega = 0.0" begin
        for run in runs
            run["rung"] == "r5" || continue
            partner = only(r for r in runs if r["rung"] == "r4" && !r["repeat"] && (r["plant"], r["slot"], r["estimator"]) == (run["plant"], run["slot"], run["estimator"]))
            mine, theirs = deepcopy(configs[run["stem"]]), deepcopy(configs[partner["stem"]])
            @test mine["controller"]["omega"] === 0.0
            delete!(mine["controller"], "omega")
            delete!(theirs["controller"], "omega")
            @test mine == theirs
        end
    end

    @testset "JC10: the repeat is byte-identical to R4 on the nominal plant at s1 with NoCorrection" begin
        repeat = only(run for run in runs if run["repeat"])
        partner = only(r for r in runs if r["rung"] == "r4" && !r["repeat"] && (r["plant"], r["slot"], r["estimator"]) == ("nominal", 1, "no_correction"))
        @test read(joinpath(JC_COMMITTED, "$(repeat["stem"]).toml")) == read(joinpath(JC_COMMITTED, "$(partner["stem"]).toml"))
    end

    @testset "JC11 (b): omega of R1, R4 and R6 is the tracked copy's, bit for bit" begin
        @test omega["form"] == "constant" && omega["run_id"] == design["omega"]["source_run"]
        for run in runs
            run["rung"] in ("r1", "r4", "r6") || continue
            @test configs[run["stem"]]["controller"]["omega"] === omega["omega"]
        end
    end

    @testset "JC12: drawn delay for R4, R5, R6 from the January timing copy; fixed for R1 and the map baseline R3" begin
        snapshot = TOML.parsefile(joinpath(JC_ROOT, design["timing"]["snapshot"]))["timing"]["drawn_delay"]
        for run in runs
            config = configs[run["stem"]]
            if run["rung"] in ("r1", "r3")
                @test get(config["timing"], "delay", "fixed") == "fixed" && !haskey(config, "delay_model")
                @test settings[run["stem"]].delay_model === nothing
            else
                @test config["timing"]["delay"] == "drawn"
                @test config["delay_model"]["residuals"] == snapshot["residuals"]
                @test all(config["delay_model"][k] == snapshot[k] for k in ("c_0", "c_r", "c_c", "c_N", "workers", "form"))
                @test settings[run["stem"]].delay_model.kind === :drawn
                @test config["timing"]["t_solve"] == config["timing"]["fine"] == config["timing"]["coarse"] == 12.0
            end
        end
    end

    @testset "JC13 (c): one manifest per block, each member once; walltime by decision B from the cost copy; 8 GiB" begin
        cost = Dict(row["key"] => row for row in TOML.parsefile(joinpath(JC_ROOT, design["cost"]["copy"]))["costs"])
        manifests = filter(endswith(".toml"), readdir(joinpath(JC_COMMITTED, "cluster")))
        listed = String[]
        for name in manifests
            manifest = TOML.parsefile(joinpath(JC_COMMITTED, "cluster", name))
            @test manifest["job"]["memory_bytes"] == design["cluster"]["memory_bytes"] == 8 * 2^30
            stems = [splitext(basename(m["config"]))[1] for m in manifest["members"]]
            append!(listed, stems)
            expected = map(stems) do stem
                run = by_stem[stem]
                # Decision B: the map baseline is costed as fixed nominal operation (r5 of the December pilot).
                key = run["kind"] == "replanning" ? "replanning_$(run["estimator"])" : run["kind"] == "baseline" ? "nominal" : run["kind"]
                spacing = run["kind"] == "replanning" ? 9 / 8 : 1.0
                projected = 1.5 * configs[stem]["run"]["cycles"] * cost[key]["cost_per_cycle_s"] * spacing
                min(cld(projected, 3600) * 3600, 259200)
            end
            @test manifest["job"]["walltime_s"] == maximum(expected)
            @test manifest["job"]["walltime_s"] <= 259200 && manifest["job"]["walltime_s"] % 3600 == 0
        end
        @test sort(listed) == sort([run["stem"] for run in runs])
    end
end

@testset "JC14: the committed January tree regenerates byte for byte from the design and the tracked copies [January plan Sec. 6.1]" begin
    output = joinpath(mktempdir(), "january")
    written = jc_call(:main, JC_DESIGN, output)
    @test sort!(relpath.(written, output)) == jc_files(JC_COMMITTED)
    @test jc_files(output) == jc_files(JC_COMMITTED)
    for file in jc_files(JC_COMMITTED)
        @test read(joinpath(output, file)) == read(joinpath(JC_COMMITTED, file))
    end
end

@testset "JC15: refusals before anything is written: a plant name used twice, a slot with no candidate, a window beyond the feed, an unknown design entry [January plan Sec. 6.1]" begin
    design = TOML.parsefile(JC_DESIGN)
    refused = function (edit::Function)
        changed = deepcopy(design)
        edit(changed)
        path = joinpath(mktempdir(), "closed_loop_design_january.toml")
        open(io -> TOML.print(io, changed), path, "w")
        output = joinpath(mktempdir(), "january")
        message = jc_refusal(() -> jc_call(:main, path, output; repository = JC_ROOT))
        return (; message, written = isdir(output))
    end
    twice = refused(d -> d["new_plants"][1]["name"] = "mild1")
    @test occursin("mild1", twice.message) && !twice.written
    no_candidate = refused(d -> d["seeds"]["attempts"] = 0)
    @test occursin("slot", no_candidate.message) && !no_candidate.written
    unknown = refused(d -> d["bogus"] = 1)
    @test occursin("bogus", unknown.message) && !unknown.written
    beyond = jc_refusal(() -> jc_call(:check_window_in_feed, 2000.0, 1999.5))
    @test occursin("2000.0", beyond) && occursin("1999.5", beyond)
    @test isempty(jc_refusal(() -> jc_call(:check_window_in_feed, 1999.5, 2000.0)))
end
