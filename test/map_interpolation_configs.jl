# Tests MI1-MI5 of the interpolation check of the item 7a map (docs/plans/mpc-official-runs.md,
# Sec. 3.7; kept run approved by the user, 2026-12-23): tools/map_interpolation_configs.jl writes byte-for-byte
# copies of the kept map's files and, from tracked files only, one css_cycle config per point at
# the decision map_lookup gives there, index.csv and the Mac batch. Nothing is simulated;
# everything is written under mktempdir().
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: apply_departures, haghpanah2013_parameters, map_lookup, read_uss_map, table6_operating
using Test
using TOML: TOML

@isdefined(mi_design!) || include("map_interpolation_helpers.jl")
@isdefined(MI_CSS) || (const MI_CSS = shared_sandbox(joinpath(MI_REPOSITORY, "experiments", "css_cycle.jl")))

@testset "MI1: the committed configs, index and batch regenerate byte for byte from the committed snapshot, whose copies have the SHA-256 it records [tool precedent IP4 (b), EB22]" begin
    first_output, second_output = mi_generate(MI_DESIGN), mi_generate(MI_DESIGN)
    @test mi_files(first_output) == mi_files(second_output)
    @test mi_files(first_output) == mi_files(MI_COMMITTED)
    design = TOML.parsefile(MI_DESIGN)
    snap = Base.invokelatest(sandbox_global(MI_TOOL, :load_snapshot), design)
    @test snap.map_run == design["map_run"]
    # The snapshot step copies byte for byte: from a results root holding the committed copies
    # as the map run, it writes the same copies and snapshot.toml.
    directory = mktempdir()
    snapshot_dir = joinpath(MI_REPOSITORY, design["snapshot_dir"])
    run = mkpath(joinpath(directory, "results", design["map_run"]))
    for name in ("map.csv", "diagnostics.csv", "jumps.csv")
        cp(joinpath(snapshot_dir, name), joinpath(run, name))
    end
    committed = TOML.parsefile(joinpath(snapshot_dir, "snapshot.toml"))
    ri_write_toml(joinpath(run, "provenance.toml"), ri_provenance(""; commit = committed["commit"]))
    copy_design = ri_write_toml(joinpath(directory, "map_interpolation_design.toml"), merge(design, Dict("snapshot_dir" => joinpath(directory, "snap"))))
    Base.invokelatest(sandbox_global(MI_TOOL, :snapshot), copy_design, joinpath(directory, "results"))
    @test mi_files(joinpath(directory, "snap")) == mi_files(snapshot_dir)
    # An existing output directory is refused.
    @test_throws ArgumentError Base.invokelatest(sandbox_global(MI_TOOL, :main), MI_DESIGN, mktempdir())
end

@testset "MI2: every config is the C2a template without [cell], with [feed_node] at the index's feed and only the t_ads and P_I departures; css_cycle accepts it; the batch runs every point once [experiments/css_cycle.jl; C2a configs]" begin
    template = TOML.parsefile(MI_TEMPLATE)
    model = filter(kv -> !(first(kv) in ("cell", "feed_node", "departures")), template)
    index = mi_index(MI_COMMITTED)
    design = TOML.parsefile(MI_DESIGN)
    p0 = haghpanah2013_parameters(table6_operating(template["case"]["P_L"]))
    @test length(index) == 253
    @test allunique(p["name"] for p in index)
    for point in index
        config = TOML.parsefile(joinpath(MI_COMMITTED, point["name"] * ".toml"))
        @test sort!(collect(keys(config))) == sort!([collect(keys(model)); "feed_node"; "departures"])
        @test filter(kv -> !(first(kv) in ("feed_node", "departures")), config) == model
        @test config["feed_node"] == Dict("y_feed" => parse(Float64, point["y_feed"]), "flow_factor" => parse(Float64, point["flow_factor"]))
        @test sort!(collect(keys(config["departures"]))) == ["operating"]
        @test sort!(collect(keys(config["departures"]["operating"]))) == ["P_I", "t_ads"]
        changes = Base.invokelatest(sandbox_global(MI_CSS, :config_departures), config)
        settings = Base.invokelatest(sandbox_global(MI_CSS, :css_cycle_settings), config)
        @test settings.ncells == template["numerics"]["ncells"]
        p, _ = apply_departures(p0, changes)
        feed = Base.invokelatest(sandbox_global(MI_CSS, :css_cycle_feed), config, p, changes)
        @test feed.y_feed == config["feed_node"]["y_feed"]
    end
    batch = TOML.parsefile(joinpath(MI_COMMITTED, "batch.toml"))
    @test batch["prepare"] === true && batch["seed"] == template["seed"]
    phase = only(batch["phases"])
    @test phase["concurrency"] == design["batch"]["concurrency"]
    @test [m["config"] for m in phase["members"]] == ["$(design["config_dir"])/$(p["name"]).toml" for p in index]
    @test all(m -> m["script"] == "experiments/css_cycle.jl" && m["replicates"] == 1, phase["members"])
end

@testset "MI3: on a synthetic 3 x 3 map, edge midpoints, cell centres and jump-pair points are the closed-form feeds, their decisions the closed-form bilinear values and map_lookup's, nodes carry their own decisions, and level steps and jump flags follow diagnostics.csv and jumps.csv [map_lookup docstring; closed form]" begin
    design = mi_design!(mktempdir())
    output = mi_generate(design)
    index = mi_index(output)
    m = read_uss_map(joinpath(dirname(design), "snapshot", "map.csv"))
    label = (i, j) -> "y$(i)_f$(j)"
    idx = Dict(label(i, j) => (i, j) for i in 1:3 for j in 1:3)
    # t2: 9 nodes, 12 edge midpoints, 4 centres; the pair's t2 midpoint is its edge midpoint, so
    # the t2 sweep adds w = 1/4, 3/4; t1: the pair's 2 nodes and 3 weights.
    @test length(index) == 9 + 12 + 4 + 2 + 5
    @test [count(p -> p["kind"] == k && p["target"] == t, index) for (k, t) in (("node", "t2"), ("edge", "t2"), ("centre", "t2"), ("jump", "t2"), ("node", "t1"), ("jump", "t1"))] ==
        [9, 12, 4, 2, 2, 3]
    for p in index
        t = p["target"]
        nodes = split(p["nodes"], ';')
        corners = [idx[n] for n in nodes]
        w = p["kind"] == "node" ? 0.0 : parse(Float64, p["w"])
        # The closed form: a node's own values; between two nodes (1 - w) a + w b; a centre the corners' mean.
        value = (v::Function) -> length(corners) == 1 ? v(t, corners[1]...) :
            length(corners) == 2 ? (1 - w) * v(t, corners[1]...) + w * v(t, corners[2]...) : sum(v(t, c...) for c in corners) / 4
        feed_y = (_, i, _) -> MI_Y[i]
        feed_f = (_, _, j) -> MI_F[j]
        y, f = parse(Float64, p["y_feed"]), parse(Float64, p["flow_factor"])
        @test y === value(feed_y)
        @test f === value(feed_f)
        @test parse(Float64, p["t_ads_s"]) === value(mi_t_ads)
        @test parse(Float64, p["P_I_Pa"]) === value(mi_P_I)
        d = map_lookup(m, y, f; target = t)
        @test (d.t_ads, d.P_I, d.clamped) === (value(mi_t_ads), value(mi_P_I), false)
        @test parse(Float64, p["Pu_target"]) === MI_TARGETS[t]
        levels = [mi_level(c...) for c in corners]
        @test parse(Int, p["P_I_level_step"]) == maximum(levels) - minimum(levels)
        @test p["jump_pair"] == string(Tuple(nodes) == MI_PAIR)
    end
    # The jump points of t1 at w = 1/4, 1/2, 3/4 between y1_f2 and y2_f2.
    @test [p["name"] for p in index if p["kind"] == "jump" && p["target"] == "t1"] ==
        ["jump_t1_y1_f2_y2_f2_w25", "jump_t1_y1_f2_y2_f2_w50", "jump_t1_y1_f2_y2_f2_w75"]
    @test count(p -> p["jump_pair"] == "true", index) == 3 + 1 + 2
    @test count(p -> p["P_I_level_step"] == "2", index) == 4 + 4 + 2 + 3
end

@testset "MI4: each departure factor times the Table 6 row's value gives the point's t_ads and P_I to rounding, and apply_departures sets exactly those [experiments/css_cycle.jl apply_departures]" begin
    template = TOML.parsefile(MI_TEMPLATE)
    row = table6_operating(template["case"]["P_L"])
    p0 = haghpanah2013_parameters(row)
    for point in mi_index(MI_COMMITTED)
        config = TOML.parsefile(joinpath(MI_COMMITTED, point["name"] * ".toml"))
        operating = config["departures"]["operating"]
        t_ads, P_I = parse(Float64, point["t_ads_s"]), parse(Float64, point["P_I_Pa"])
        @test operating["t_ads"] === t_ads / row.t_ads
        @test operating["P_I"] === P_I / row.P_I
        @test string(operating["t_ads"]) == point["t_ads_factor"] && string(operating["P_I"]) == point["P_I_factor"]
        p, _ = apply_departures(p0, Base.invokelatest(sandbox_global(MI_CSS, :config_departures), config))
        # One correctly rounded division and one multiplication: at most 2 ulp from the decision.
        @test p.operating.t_ads ≈ t_ads rtol = 2eps()
        @test p.operating.P_I ≈ P_I rtol = 2eps()
        @test (p.operating.t_press, p.operating.t_bd, p.operating.t_evac, p.operating.P_L) ===
            (p0.operating.t_press, p0.operating.t_bd, p0.operating.t_evac, p0.operating.P_L)
    end
end

@testset "MI5: the tool refuses, naming the value, a pending target, an unknown target, a clamped feed, a snapshot copy whose SHA-256 is not recorded, a snapshot of another run, and a map run that is unfinished, dirty or not on origin/main [tool boundary checks]" begin
    generate = sandbox_global(MI_TOOL, :generate)
    pending = mi_design!(mktempdir(); t2_pending = true)
    @test occursin("pending", mi_refusal(() -> Base.invokelatest(generate, pending)))
    unknown = mi_design!(mktempdir(); edits = Dict{String, Any}("full_targets" => ["t3"]))
    @test occursin("\"t3\"", mi_refusal(() -> Base.invokelatest(generate, unknown)))
    # With t2 pending, a design of t1 only generates.
    t1_only = mi_design!(mktempdir(); t2_pending = true, edits = Dict{String, Any}("full_targets" => ["t1"], "jump_targets" => ["t1"]))
    # 25 points of the full set, the pair's w = 1/4, 3/4 (its midpoint is an edge's), index and batch.
    @test length(Base.invokelatest(generate, t1_only)) == 25 + 2 + 2
    m = read_uss_map(joinpath(dirname(t1_only), "snapshot", "map.csv"))
    decision = sandbox_global(MI_TOOL, :point_decision)
    @test occursin("0.0625", mi_refusal(() -> Base.invokelatest(decision, m, "t1", 0.0625, 0.75)))
    @test occursin("1.25", mi_refusal(() -> Base.invokelatest(decision, m, "t1", 0.25, 1.25)))
    @test Base.invokelatest(decision, m, "t1", 0.125, 1.0) == (; t_ads = mi_t_ads("t1", 1, 3), P_I = mi_P_I("t1", 1, 3))
    # A changed copy: one comment line added to map.csv.
    changed = mi_design!(mktempdir())
    open(io -> println(io, "# edited"), joinpath(dirname(changed), "snapshot", "map.csv"), "a")
    @test occursin("map.csv of the snapshot has SHA-256", mi_refusal(() -> Base.invokelatest(generate, changed)))
    other = mi_design!(mktempdir())
    ri_write_toml(other, merge(TOML.parsefile(other), Dict("map_run" => "iso_purity_report_other")))
    @test occursin("iso_purity_report_other", mi_refusal(() -> Base.invokelatest(generate, other)))
    # The snapshot step's refusals.
    snapshot = sandbox_global(MI_TOOL, :snapshot)
    for (edit, message) in (
            (Dict("end_time" => nothing), "did not finish"), (Dict("dirty" => true), "clean tree"),
            (Dict("on_origin_main" => false), "origin/main"),
        )
        directory = mktempdir()
        design = mi_design!(joinpath(directory, "design"))
        record = TOML.parsefile(design)
        run = mkpath(joinpath(directory, "results", record["map_run"]))
        foreach(name -> cp(joinpath(record["snapshot_dir"], name), joinpath(run, name)), ("map.csv", "diagnostics.csv", "jumps.csv"))
        provenance = ri_provenance(""; commit = "0"^40)
        for (key, value) in edit
            value === nothing ? delete!(provenance, key) : (provenance[key] = value)
        end
        ri_write_toml(joinpath(run, "provenance.toml"), provenance)
        before = mi_files(record["snapshot_dir"])
        @test occursin(message, mi_refusal(() -> Base.invokelatest(snapshot, design, joinpath(directory, "results"))))
        @test mi_files(record["snapshot_dir"]) == before
    end
end
