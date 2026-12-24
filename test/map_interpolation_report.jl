# Tests MI6-MI8 of the interpolation check of the item 7a map (docs/plans/mpc-official-runs.md,
# Sec. 3.7; kept run approved by the user, 2026-12-23): experiments/map_interpolation_report.jl on fabricated
# runs of the tool's configs of a synthetic 3 x 3 map (test/map_interpolation_helpers.jl).
# Purities are binary fractions, so every difference is exact. Nothing is simulated; everything
# is written under mktempdir().
using CO2CaptureAdsorptionModels
using Test
using TOML: TOML

@isdefined(mi_report_fixture!) || include("map_interpolation_helpers.jl")

@testset "MI6: Pu - target, meets_target and the map controls per point, and summary.csv's counts and ranges by target, kind and P_I level step [closed form on the fixture's binary fractions]" begin
    paths = mi_report_fixture!(mktempdir())
    run = mi_report(paths)
    points = mi_table(run, "points.csv")
    @test [p["name"] for p in points] == [p["name"] for p in paths.index]
    for (p, point) in zip(points, paths.index)
        delta = mi_delta(point)
        target = parse(Float64, point["Pu_target"])
        @test parse(Float64, p["purity"]) === target + delta
        @test parse(Float64, p["Pu_minus_target"]) === (target + delta) - target
        for column in ("kind", "target", "nodes", "w", "y_feed", "flow_factor", "t_ads_s", "P_I_Pa", "P_I_level_step", "jump_pair")
            @test p[column] == point[column]
        end
        @test parse(Float64, p["recovery"]) === 0.5
        @test (p["run"], p["commit"], p["frozen"]) == (paths.run_ids[p["name"]], paths.commit, "false")
        if p["name"] == "centre_t2_y1_f1"
            @test (p["converged"], p["fallback"], p["m1"], p["meets_target"]) == ("false", "none", "false", "")
        elseif p["name"] == "edge_t2_y2_f3_y3_f3"
            # Converged, but the fallback cycles reached their cap: M1 fails.
            @test (p["converged"], p["fallback"], p["m1"], p["meets_target"]) == ("true", "cap", "false", "")
        else
            # On the target (edge_t2_y1_f1_y1_f2) meets it: Pu >= target.
            @test (p["converged"], p["fallback"], p["m1"], p["meets_target"]) == ("true", "none", "true", string(delta >= 0))
        end
        if point["kind"] == "node"
            map_Pu = mi_map_Pu(point["target"])
            @test parse(Float64, p["map_Pu"]) === map_Pu
            @test parse(Float64, p["Pu_minus_map"]) === (target + delta) - map_Pu
        else
            @test (p["map_Pu"], p["Pu_minus_map"]) == ("", "")
        end
    end
    # The groups of the fixture (mi_delta): t2 has 9 nodes, 8 edges on one level (one on the
    # target, one capped) and 4 two levels apart (one the M3 pair), 4 centres (each holds y2_f2; one fails M1) and the pair's
    # 2 sweep points; t1 the pair's 2 nodes and 3 sweep points.
    expected = [
        ("t1", "jump", "2", "3", "0", "0", "3", -1 / 16, -1 / 16, ""),
        ("t1", "node", "0", "2", "0", "2", "0", 1 / 64, 1 / 64, "0.0"),
        ("t2", "centre", "2", "4", "1", "0", "3", -1 / 32, -1 / 32, ""),
        ("t2", "edge", "0", "8", "1", "7", "0", 0.0, 1 / 128, ""),
        ("t2", "edge", "2", "4", "0", "0", "4", -1 / 16, -1 / 32, ""),
        ("t2", "jump", "2", "2", "0", "0", "2", -1 / 16, -1 / 16, ""),
        ("t2", "node", "0", "9", "0", "9", "0", 1 / 64 - 1 / 256, 1 / 64, string(1 / 256)),
    ]
    summary = mi_table(run, "summary.csv")
    @test length(summary) == length(expected)
    for (s, e) in zip(summary, expected)
        @test (s["target"], s["kind"], s["P_I_level_step"], s["points"], s["m1_failed"], s["meets_target"], s["below_target"]) == e[1:7]
        # Each target is a binary fraction, so Pu - target is the offset exactly.
        @test parse(Float64, s["Pu_minus_target_min"]) === e[8]
        @test parse(Float64, s["Pu_minus_target_max"]) === e[9]
        @test s["Pu_minus_map_max_abs"] == e[10]
    end
end

@testset "MI7: the report refuses, before making a run directory, a point without a run, a member that is not a point, a point named twice, a config.toml that is not the tracked config, an unfinished run, a dirty run, a run not on origin/main and a pending batch ID [report precedent, experiments/common/report_inputs.jl]" begin
    cases = [
        ("a point without a run", (n, r) -> (n == "edge_t2_y1_f1_y2_f1" && (r["skip"] = true); r), "no member labelled \"edge_t2_y1_f1_y2_f1-r1\""),
        (
            "a config.toml that is not the tracked config",
            (n, r) -> (n == "node_t2_y2_f2" && (r["config"] = vcat(r["config"], Vector{UInt8}("\n"))); r), "config.toml is not",
        ),
        ("an unfinished run", (n, r) -> (n == "jump_t1_y1_f2_y2_f2_w50" && delete!(r["provenance"], "end_time"); r), "did not finish"),
        ("a dirty run", (n, r) -> (n == "centre_t2_y2_f2" && (r["provenance"]["dirty"] = true); r), "dirty = true"),
        ("a run not on origin/main", (n, r) -> (n == "node_t1_y1_f2" && (r["provenance"]["on_origin_main"] = false); r), "on_origin_main = false"),
    ]
    for (what, edit, message) in cases
        paths = mi_report_fixture!(mktempdir(); runs = edit)
        found = mi_refusal(() -> mi_report(paths))
        @test occursin(message, found)
        @test isempty(mi_report_runs(paths.root))
    end
    # A member that is not a point.
    paths = mi_report_fixture!(mktempdir())
    batch_path = joinpath(paths.root, TOML.parsefile(MI_SMOKE)["batch"]["id"], "batch.toml")
    record = TOML.parsefile(batch_path)
    push!(record["members"], ri_launcher_member("stray-r1", "css_cycle_stray"))
    ri_write_toml(batch_path, record)
    @test occursin("[\"stray-r1\"] are not points", mi_refusal(() -> mi_report(paths)))
    @test isempty(mi_report_runs(paths.root))
    # A point named twice in the tracked index.
    paths = mi_report_fixture!(mktempdir())
    index_path = joinpath(paths.repository, TOML.parsefile(MI_SMOKE)["inputs"]["index"])
    lines = readlines(index_path)
    write(index_path, join([lines; lines[2]] .* "\n"))
    test_git(paths.repository, ["commit", "-q", "-am", "duplicate"])
    @test occursin("[\"$(paths.index[1]["name"])\"] appear more than once", mi_refusal(() -> mi_report(paths)))
    @test isempty(mi_report_runs(paths.root))
    # A pending batch ID: the committed report config as it was until the batch had run; it now
    # names the batch and is accepted.
    settings = sandbox_global(shared_sandbox(MI_REPORT_SCRIPT), :report_settings)
    committed = TOML.parsefile(joinpath(MI_REPOSITORY, "experiments", "configs", "map_interpolation_report.toml"))
    pending = merge(committed, Dict("batch" => Dict("id" => "pending")))
    @test occursin("\"pending\"", mi_refusal(() -> Base.invokelatest(settings, pending)))
    @test Base.invokelatest(settings, committed).batch == committed["batch"]["id"] != "pending"
    @test committed["inputs"] == TOML.parsefile(MI_SMOKE)["inputs"]
end

@testset "MI8: the smoke config runs end to end under RESULTS_ROOT in mktempdir(), with its outputs, inputs.toml and a finished provenance [experiments rule]" begin
    paths = mi_report_fixture!(mktempdir())
    run = mi_report(paths)
    @test dirname(run) == paths.root
    @test only(mi_report_runs(paths.root)) == basename(run)
    @test issubset(["config.toml", "inputs.toml", "points.csv", "provenance.toml", "summary.csv"], readdir(run))
    @test read(joinpath(run, "config.toml")) == read(MI_SMOKE)
    provenance = TOML.parsefile(joinpath(run, "provenance.toml"))
    @test haskey(provenance, "end_time") && provenance["seed"] == 1
    inputs = TOML.parsefile(joinpath(run, "inputs.toml"))
    @test inputs["batch"] == "batch_mi_smoke" && inputs["points"] == length(paths.index)
    smoke = TOML.parsefile(MI_SMOKE)["inputs"]
    @test [f["path"] for f in inputs["files"]] ==
        [smoke["index"]; smoke["map"]; ["$(dirname(smoke["index"]))/$(p["name"]).toml" for p in paths.index]]
    @test all(f -> f["sha256"] == bytes2hex(open(sha256, joinpath(paths.repository, f["path"]))), inputs["files"])
end
