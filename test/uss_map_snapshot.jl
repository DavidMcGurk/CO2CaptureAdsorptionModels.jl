# Test CL66 of the baseline rung (docs/plans/mpc-closed-loop-harness.md, amendment 3 of
# 2026-12-30, change 8 (B) and detail 9 (b) of 2026-12-31): the snapshot tool
# tools/uss_map_snapshot.jl on fabricated item 7a report directories, the reader
# `read_uss_snapshot` and the committed snapshot pair. Expected values are the fabricated
# files' own bytes and hashes (computed here with SHA.jl), and the reference v_feed of the
# Table 6 row at the fabricated P_L (as the report's `nominal_decision` forms it). Nothing
# reads results/; every file is written under mktempdir().
using CO2CaptureAdsorptionModels
using SHA: sha256
using Test

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(bl_map_csv) || include("baseline_helpers.jl")

if !@isdefined(US_TOOL)
    const US_TOOL = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "uss_map_snapshot.jl")
    const US_COMMITTED_MAP = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "uss_map_january.csv")
    const US_COMMITTED_LEVELS = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "uss_map_january_levels.csv")
    # The kept item 7a report the January snapshot is taken from (official-runs plan, item 7a;
    # decision pack of 26 Dec; harness plan amendment 3).
    const US_KEPT_REPORT = "iso_purity_report_20261223T115157.198Z_2692ee2"
end

"""
    us_parts(path::AbstractString) -> NamedTuple{(:entries, :body)}

The snapshot file at `path` split by hand: `entries`, the `key = value` pairs of its
leading `# snapshot ` lines, and `body`, the bytes after the last of them.
"""
function us_parts(path::AbstractString)
    text = read(path, String)
    entries = Dict{String, String}()
    position = 1
    while startswith(SubString(text, position), "# snapshot")
        stop = findnext('\n', text, position)
        line = text[position:(stop - 1)]
        m = match(r"^# snapshot (\w+) = (.*)$", line)
        m === nothing || (entries[m.captures[1]] = m.captures[2])
        position = stop + 1
    end
    return (; entries, body = text[position:end])
end

"""
    us_run(report::AbstractString) -> NamedTuple

The tool on the report directory `report`, writing into a new temporary directory:
`(; map, levels, error)`, the output paths and the error thrown (`nothing` if none).
"""
function us_run(report::AbstractString)
    dir = mktempdir()
    map, levels = joinpath(dir, "uss_map_january.csv"), joinpath(dir, "uss_map_january_levels.csv")
    error = try
        call_sandbox(shared_sandbox(US_TOOL), :main, report, map, levels)
        nothing
    catch e
        e
    end
    return (; map, levels, error)
end

"""
    us_report(; levels_t2::AbstractMatrix{<:Integer} = [2 3; 4 6], t2_pending::Bool = false, level_column::Bool = true, dirty::Any = false, on_origin_main::Any = true, P_L::Real = 7000.0) -> String

`bl_report` with the hand map of the helpers (t2 pending if `t2_pending`) and its
diagnostics at `levels_t2` (without the P_I_level column unless `level_column`), the
provenance's `dirty` and `on_origin_main` and the inputs' `P_L` (Pa).
"""
function us_report(;
        levels_t2::AbstractMatrix{<:Integer} = [2 3; 4 6], t2_pending::Bool = false, level_column::Bool = true,
        dirty::Any = false, on_origin_main::Any = true, P_L::Real = 7000.0,
    )
    return bl_report(;
        map_text = bl_map_csv(
            BL_Y, BL_F, BL_T2_T_ADS, BL_T2_P_I; t2_pending,
            comments = ["# report_run = iso_purity_report_test", "# units: t_ads s, P_I Pa"],
        ),
        diagnostics_text = bl_diagnostics_csv(BL_Y, BL_F, levels_t2; level_column), dirty, on_origin_main, P_L,
    )
end

"""
    us_tampered(path::AbstractString, from::AbstractString, to::AbstractString) -> String

A copy of the file at `path` with its first `from` replaced by `to`, in a new directory.
"""
function us_tampered(path::AbstractString, from::AbstractString, to::AbstractString)
    copy_path = joinpath(mktempdir(), basename(path))
    text = read(path, String)
    occursin(from, text) || error("$(repr(from)) is not in $path")
    write(copy_path, replace(text, from => to; count = 1))
    return copy_path
end

@testset "CL66 (a): the snapshot tool copies map.csv byte for byte and each node's t2 P_I_level from diagnostics.csv, with the run ID, both SHA-256 and the cells' reference v_feed [harness plan amendment 3, design 5, change 8 (B), detail 9 (b)]" begin
    P_L = 7000.0
    report = us_report(; P_L)
    out = us_run(report)
    @test out.error === nothing
    map_parts, level_parts = us_parts(out.map), us_parts(out.levels)
    map_source = read(joinpath(report, "map.csv"), String)
    diagnostics = read(joinpath(report, "diagnostics.csv"), String)
    # The map's body is map.csv unchanged; its header names the run and both files' hashes.
    @test map_parts.body == map_source
    @test map_parts.entries["source_run"] == basename(report)
    @test map_parts.entries["source_sha256"] == bytes2hex(sha256(map_source))
    @test map_parts.entries["diagnostics_sha256"] == bytes2hex(sha256(diagnostics))
    # The flow factor's reference: the design v_feed of the cells' Table 6 row at P_L.
    @test parse(Float64, map_parts.entries["v_feed_reference_m_s"]) == haghpanah2013_parameters(table6_operating(P_L)).operating.v_feed
    # The levels: one row per node, its t2 P_I_level as diagnostics.csv writes it.
    @test level_parts.entries["source_run"] == basename(report)
    @test level_parts.entries["source_sha256"] == bytes2hex(sha256(diagnostics))
    @test level_parts.entries["target"] == "t2"
    @test level_parts.body == "node,P_I_level\ny1_f1,2\ny1_f2,3\ny2_f1,4\ny2_f2,6\n"
    # The pair reads back: the map, the levels by node, the target, the run and the reference.
    snapshot = read_uss_snapshot(out.map, out.levels)
    @test snapshot.uss_map.t_ads["t2"] == BL_T2_T_ADS
    @test snapshot.levels == [2 3; 4 6]
    @test (snapshot.target, snapshot.source_run) == ("t2", basename(report))
    @test snapshot.v_feed_reference == haghpanah2013_parameters(table6_operating(P_L)).operating.v_feed
end

@testset "CL66 (b): the tool refuses a dirty run, an off-main run, a pending t2 and a diagnostics.csv without P_I_level, writing nothing [harness plan amendment 3, W46; change 8 (B)]" begin
    for (name, report, needle) in (
            ("dirty", us_report(; dirty = true), "dirty"),
            ("off main", us_report(; on_origin_main = false), "on_origin_main"),
            ("pending t2", us_report(; t2_pending = true), "pending"),
            ("no P_I_level", us_report(; level_column = false), "P_I_level"),
        )
        @testset "$name" begin
            out = us_run(report)
            @test out.error isa ArgumentError
            @test out.error isa ArgumentError && occursin(needle, out.error.msg)
            @test !isfile(out.map) && !isfile(out.levels)
        end
    end
end

@testset "CL66 (c): the reader refuses a file whose body does not match its header's SHA-256, a pair of two source runs, and a levels file whose nodes are not the map's [harness plan amendment 3, change 8 (B)]" begin
    out = us_run(us_report())
    @test out.error === nothing
    refusal = (map::AbstractString, levels::AbstractString) -> try
        read_uss_snapshot(map, levels)
        nothing
    catch error
        error
    end
    # One t2 value changed in the map's body: the body no longer has the header's hash.
    changed_map = us_tampered(out.map, "108.0,48000.0", "109.0,48000.0")
    e = refusal(changed_map, out.levels)
    @test e isa ArgumentError && occursin("SHA-256", e.msg) && occursin(changed_map, e.msg)
    # One level changed in the levels body.
    changed_levels = us_tampered(out.levels, "y2_f2,6", "y2_f2,7")
    e = refusal(out.map, changed_levels)
    @test e isa ArgumentError && occursin("SHA-256", e.msg) && occursin(changed_levels, e.msg)
    # A levels file of another source run (its own hashes consistent).
    other = bl_snapshot_pair(; map_text = bl_map_csv(BL_Y, BL_F, BL_T2_T_ADS, BL_T2_P_I), levels = [2 3; 4 6], v_feed_reference = 0.15, source_run = "iso_purity_report_other")
    e = refusal(out.map, other.levels)
    @test e isa ArgumentError && occursin("iso_purity_report_other", e.msg)
    # A levels file missing a node of the map.
    short = bl_snapshot_pair(; map_text = bl_map_csv(BL_Y, BL_F, BL_T2_T_ADS, BL_T2_P_I), levels = reshape([2, 4], 2, 1), v_feed_reference = 0.15)
    e = refusal(short.map, short.levels)
    @test e isa ArgumentError && occursin("y1_f2", e.msg)
end

@testset "CL66 (d): the committed January snapshot pair reads, from the kept item 7a report, at t2, with t2 not pending [harness plan amendment 3, change 8 (B); official-runs plan item 7a]" begin
    @test isfile(US_COMMITTED_MAP) && isfile(US_COMMITTED_LEVELS)
    if isfile(US_COMMITTED_MAP) && isfile(US_COMMITTED_LEVELS)
        snapshot = read_uss_snapshot(US_COMMITTED_MAP, US_COMMITTED_LEVELS)
        @test snapshot.source_run == US_KEPT_REPORT
        @test snapshot.target == "t2"
        @test !("t2" in snapshot.uss_map.pending)
        @test size(snapshot.levels) == (length(snapshot.uss_map.y_feed), length(snapshot.uss_map.flow_factor))
        @test isfinite(snapshot.v_feed_reference) && snapshot.v_feed_reference > 0
        # Written by the tool, never by hand.
        @test startswith(read(US_COMMITTED_MAP, String), "# snapshot: written by tools/uss_map_snapshot.jl")
        @test startswith(read(US_COMMITTED_LEVELS, String), "# snapshot: written by tools/uss_map_snapshot.jl")
    end
end
