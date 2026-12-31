# Helpers of the baseline controller's tests (test/baseline_policy.jl, test/uss_map_snapshot.jl,
# test/closed_loop_baseline.jl; harness plan, amendment 3 of 2026-12-30): hand-made maps in
# the map.csv format of the official-runs plan's Sec. 10, diagnostics.csv files with a
# P_I_level column, fabricated report directories and snapshot pairs, all written under
# mktempdir(). Holds no test sets (test/groups.jl, the helper-only rule).
using CO2CaptureAdsorptionModels
using SHA: sha256
using TOML

if !@isdefined(BL_MAP_HEADER)
    # Plan Sec. 10's header, in its order (as test/uss_map.jl's UM_HEADER).
    const BL_MAP_HEADER = "node,y_feed,flow_factor," *
        "Pu_target_t1,t_ads_t1_s,P_I_t1_Pa,Re_t1,Pu_t1,Re_resolution_t1,unreachable_t1,on_bound_t1,jump_t1,non_monotone_t1," *
        "Pu_target_t2,t_ads_t2_s,P_I_t2_Pa,Re_t2,Pu_t2,Re_resolution_t2,unreachable_t2,on_bound_t2,jump_t2,non_monotone_t2," *
        "t2_pending"
    # The header of the item 7a report's diagnostics.csv (experiments/iso_purity_report.jl).
    const BL_DIAGNOSTICS_HEADER = "node,y_feed,flow_factor,target,target_purity,P_I_level,t_ads_s,Re,Re_shortfall," *
        "best_P_I_level,best_t_ads_s,Re_increase_feasible,points_above,level_limit"
    # A hand 2 x 2 map on binary-exact axes, so that the bilinear values at the cell's centre
    # and on its edges are exact: [i, j] is (y_feed[i], flow_factor[j]). t2's corners are
    # t_ads 100, 104, 108, 112 s and P_I 40, 44, 48, 52 kPa; t1's differ, so that reading t1
    # changes every value.
    const BL_Y = [0.125, 0.1875]
    const BL_F = [0.5, 1.0]
    const BL_T2_T_ADS = [100.0 108.0; 104.0 112.0]
    const BL_T2_P_I = [40000.0 48000.0; 44000.0 52000.0]
    const BL_T1_T_ADS = BL_T2_T_ADS .- 50.0
    const BL_T1_P_I = BL_T2_P_I .- 10000.0
end

"""
    bl_map_csv(ys::AbstractVector{<:Real}, fs::AbstractVector{<:Real}, t2_t_ads::AbstractMatrix{<:Real}, t2_P_I::AbstractMatrix{<:Real}; t1_t_ads::AbstractMatrix{<:Real} = t2_t_ads .- 50, t1_P_I::AbstractMatrix{<:Real} = t2_P_I .- 10000, t2_pending::Bool = false, comments::AbstractVector{<:AbstractString} = ["# report_run = test"]) -> String

The text of a map.csv (Sec. 10) on the axes `ys`, `fs` with the given t_ads (s) and P_I
(Pa) per node [i, j] for t2 and t1, placeholder Re, Pu, resolution and flags, and t2's
fields empty if `t2_pending`; the comment lines first, as the report writes them.
"""
function bl_map_csv(
        ys::AbstractVector{<:Real}, fs::AbstractVector{<:Real}, t2_t_ads::AbstractMatrix{<:Real},
        t2_P_I::AbstractMatrix{<:Real}; t1_t_ads::AbstractMatrix{<:Real} = t2_t_ads .- 50,
        t1_P_I::AbstractMatrix{<:Real} = t2_P_I .- 10000, t2_pending::Bool = false,
        comments::AbstractVector{<:AbstractString} = ["# report_run = test"],
    )
    lines = [comments; BL_MAP_HEADER]
    for i in eachindex(ys), j in eachindex(fs)
        fields = ["y$(i)_f$(j)", string(ys[i]), string(fs[j])]
        append!(fields, ["0.9", string(t1_t_ads[i, j]), string(t1_P_I[i, j]), "0.85", "0.9", "1.0e-6", "false", "false", "false", "false"])
        if t2_pending
            append!(fields, fill("", 10))
        else
            append!(fields, ["0.89", string(t2_t_ads[i, j]), string(t2_P_I[i, j]), "0.85", "0.89", "1.0e-6", "false", "false", "false", "false"])
        end
        push!(fields, string(t2_pending))
        push!(lines, join(fields, ','))
    end
    return join(lines .* "\n")
end

"""
    bl_diagnostics_csv(ys::AbstractVector{<:Real}, fs::AbstractVector{<:Real}, levels_t2::AbstractMatrix{<:Integer}; levels_t1::AbstractMatrix{<:Integer} = levels_t2 .+ 5, level_column::Bool = true) -> String

The text of a diagnostics.csv with one row per node and target (t1, then t2), its
`P_I_level` from `levels_t1` and `levels_t2` [i, j] and placeholders elsewhere; without
the `P_I_level` column if `level_column` is false.
"""
function bl_diagnostics_csv(
        ys::AbstractVector{<:Real}, fs::AbstractVector{<:Real}, levels_t2::AbstractMatrix{<:Integer};
        levels_t1::AbstractMatrix{<:Integer} = levels_t2 .+ 5, level_column::Bool = true,
    )
    header = level_column ? BL_DIAGNOSTICS_HEADER : replace(BL_DIAGNOSTICS_HEADER, ",P_I_level," => ",")
    lines = [header]
    for i in eachindex(ys), j in eachindex(fs), (t, levels) in (("t1", levels_t1), ("t2", levels_t2))
        fields = ["y$(i)_f$(j)", string(ys[i]), string(fs[j]), t, "0.9"]
        level_column && push!(fields, string(levels[i, j]))
        append!(fields, ["100.0", "0.88", "0.0", string(levels[i, j]), "100.0", "0.0", "4", "box_ceiling"])
        push!(lines, join(fields, ','))
    end
    return join(lines .* "\n")
end

"""
    bl_report(; map_text::AbstractString, diagnostics_text::AbstractString, dirty::Any = false, on_origin_main::Any = true, P_L::Real = 7000.0, name::AbstractString = "iso_purity_report_test") -> String

A fabricated item 7a report directory `name` in a new temporary directory, with the given
map.csv and diagnostics.csv, a provenance.toml recording `dirty` and `on_origin_main`,
and an inputs.toml recording `P_L_Pa` (Pa). Returns its path.
"""
function bl_report(;
        map_text::AbstractString, diagnostics_text::AbstractString, dirty::Any = false, on_origin_main::Any = true,
        P_L::Real = 7000.0, name::AbstractString = "iso_purity_report_test",
    )
    dir = joinpath(mktempdir(), name)
    mkpath(dir)
    write(joinpath(dir, "map.csv"), map_text)
    write(joinpath(dir, "diagnostics.csv"), diagnostics_text)
    open(io -> TOML.print(io, Dict{String, Any}("dirty" => dirty, "on_origin_main" => on_origin_main, "commit" => "0"^40)), joinpath(dir, "provenance.toml"), "w")
    open(io -> TOML.print(io, Dict{String, Any}("P_L_Pa" => Float64(P_L))), joinpath(dir, "inputs.toml"), "w")
    return dir
end

"""
    bl_snapshot_pair(; map_text::AbstractString, levels::AbstractMatrix{<:Integer}, v_feed_reference::Real, source_run::AbstractString = "iso_purity_report_test", target::AbstractString = "t2", dir::AbstractString = mktempdir()) -> NamedTuple{(:map, :levels)}

A snapshot pair written directly in the format `read_uss_snapshot` reads (by
`uss_snapshot_text`), for the inputs the snapshot tool refuses to write (a pending t2) and
for the closed-loop smoke runs: the map file holding `map_text` as its body, the levels
file one row per node [i, j] of `levels`. The source hashes are those of the bodies.
"""
function bl_snapshot_pair(;
        map_text::AbstractString, levels::AbstractMatrix{<:Integer}, v_feed_reference::Real,
        source_run::AbstractString = "iso_purity_report_test", target::AbstractString = "t2", dir::AbstractString = mktempdir(),
    )
    map_path, levels_path = joinpath(dir, "uss_map.csv"), joinpath(dir, "uss_map_levels.csv")
    digest = (text::AbstractString) -> bytes2hex(sha256(text))
    write(
        map_path,
        uss_snapshot_text(
            ["source_run" => source_run, "source_sha256" => digest(map_text), "v_feed_reference_m_s" => string(Float64(v_feed_reference))],
            map_text; note = "test snapshot",
        ),
    )
    body = join(["node,P_I_level"; ["y$(i)_f$(j),$(levels[i, j])" for i in axes(levels, 1) for j in axes(levels, 2)]] .* "\n")
    write(
        levels_path,
        uss_snapshot_text(["source_run" => source_run, "source_sha256" => digest("diagnostics"), "target" => target], body; note = "test snapshot"),
    )
    return (; map = map_path, levels = levels_path)
end
