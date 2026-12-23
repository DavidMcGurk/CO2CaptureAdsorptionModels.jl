# Item 7a report, experiments/iso_purity_report.jl (docs/plans/mpc-official-runs.md,
# Sec. 3.7 with its amendment of 2026-12-19, Sec. 10): the tie rule (IP3), the M6
# monotonicity flag (IP5) and the smoke run of the report (IP8) over a synthetic C2a array
# check that test/iso_purity_report_helpers.jl writes under mktempdir(). Every expected
# value is fixed by the construction here or in the helper (binary fractions where a
# comparison is exact), never by running the code under test. Nothing reads results/ and
# nothing in the repository changes.
#
# Interfaces these tests fix, where the plan names none:
# - `scaled_distance(t_ads, P_I, nominal, scales)`, nominal = (; t_ads, P_I), scales =
#   (; t_ads, P_I) in s and Pa: the Euclidean norm of the harness's scaled variables.
# - `tie_choice(candidates, nominal, scales) -> (; choice, window, tie_set)`, candidates
#   with fields t_ads, P_I, Re, Pu, resolution (|recovery_step| or nothing), level.
# - `line_monotonicity(evaluations, threshold) -> (; max_Pu_decrease, max_Re_increase,
#   flagged)`, evaluations with fields t_ads, purity, recovery.
# - `node_choice(lines, target, nominal, scales, t_box, P_box) -> NamedTuple` (point,
#   threshold, line_flags, candidates, tie_set, window), `point` a `MapPoint` (level, t_ads,
#   P_I, Re, Pu, Re_resolution, and the Bool flags unreachable, on_bound, non_monotone) or
#   `nothing` at a node without a point (amendment 2026-12-23), lines with
#   fields level, P_I, run_id, summaries (target<i>.toml as Dicts), evaluations
#   (evaluations.csv rows: evaluation, t_ads, P_I, purity, recovery, converged, fallback, m1_ok).
# - `main(config_path; root, inputs_root = root, repository)`: reads the runs under
#   `inputs_root`, writes its run directory under `root`.
using CO2CaptureAdsorptionModels
using SHA: sha256
using Test
using TOML

@isdefined(shared_sandbox) || include("sandbox.jl")
@isdefined(ipr_c2a) || include("iso_purity_report_helpers.jl")

if !@isdefined(IPR_SCRIPT)
    const IPR_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "iso_purity_report.jl")
    const IPR_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "iso_purity_report_smoke.toml")
    # Plan Sec. 10, verbatim.
    const IPR_MAP_HEADER = "node,y_feed,flow_factor," *
        "Pu_target_t1,t_ads_t1_s,P_I_t1_Pa,Re_t1,Pu_t1,Re_resolution_t1,unreachable_t1,on_bound_t1,jump_t1,non_monotone_t1," *
        "Pu_target_t2,t_ads_t2_s,P_I_t2_Pa,Re_t2,Pu_t2,Re_resolution_t2,unreachable_t2,on_bound_t2,jump_t2,non_monotone_t2," *
        "t2_pending"
end

"""
    ipr(name::Symbol, args::Any...) -> Any

Call the function `name` of experiments/iso_purity_report.jl, included in a sandbox module.
"""
ipr(name::Symbol, args::Any...) = Base.invokelatest(sandbox_global(shared_sandbox(IPR_SCRIPT), name), args...)

"""
    ipr_candidate(level::Integer, t_ads::Real, P_I::Real, Re::Real, resolution::Union{Nothing, Real}) -> NamedTuple

A candidate of the tie rule: one feasible P_I line's point, Pu 0.9.
"""
ipr_candidate(level::Integer, t_ads::Real, P_I::Real, Re::Real, resolution::Union{Nothing, Real}) =
    (; level, t_ads = Float64(t_ads), P_I = Float64(P_I), Re = Float64(Re), Pu = 0.9, resolution)

"""
    ipr_evaluation(t_ads::Real, purity::Real, recovery::Real; P_I::Real = 50000.0, ok::Bool = true) -> NamedTuple

One recorded evaluation as the report reads evaluations.csv.
"""
ipr_evaluation(t_ads::Real, purity::Real, recovery::Real; P_I::Real = 50000.0, ok::Bool = true) = (;
    evaluation = 0, t_ads = Float64(t_ads), P_I = Float64(P_I), purity = Float64(purity), recovery = Float64(recovery),
    converged = ok, fallback = "none", m1_ok = ok,
)

"""
    ipr_csv(path::AbstractString) -> Vector{Dict{String, String}}

The rows of a CSV file without quoted fields, after its `#` comment lines, by column name.
"""
function ipr_csv(path::AbstractString)
    lines = filter(l -> !startswith(l, "#"), readlines(path))
    header = split(first(lines), ',')
    return [Dict(String(h) => String(v) for (h, v) in zip(header, split(l, ','; keepempty = true))) for l in lines[2:end]]
end

"""
    ipr_expected(target::Integer) -> Dict{String, NamedTuple}

The constructed choice at each node for `target`, by node label: the chosen level, t_ads
(s), Re, Pu, Re resolution (`nothing` where there is none) and flags. From the
helper's construction: the levels of highest Re (`IPR_PREFERRED`), except y1_f1, where
level 2 lies inside the best point's resolution and nearer the nominal P_I (the tie rule),
and y3_f3, no feasible line for the first target (the highest-Pu point, level 2 at the
upper end), found there for the second. Jumps (4-neighbours, more than one level): y3_f1
against y3_f2 only. On a bound: levels 1 and 3, the lower end at y2_f2, the upper end at
y3_f3. M6: only y2_f1's chosen line has Re rising by more than its resolution.
"""
function ipr_expected(target::Integer)
    levels = [2 1 2; 1 2 3; 1 3 2]
    expected = Dict{String, NamedTuple}()
    for i in 1:3, j in 1:3
        k = levels[i, j]
        line = ipr_line(i, j, k)
        chosen = line.targets[target]
        unreachable = chosen.t_star === nothing
        t_ads = unreachable ? IPR_T_BOX[2] : chosen.t_star
        at = findfirst(e -> e[1] == t_ads, line.evaluations)
        Re = unreachable ? line.evaluations[at][3] : chosen.Re
        resolution = (unreachable || chosen.status == "lower_end_feasible") ? nothing : abs(Re - line.evaluations[at - 1][3])
        expected["y$(i)_f$(j)"] = (;
            level = k, t_ads, P_I = IPR_P[k], Re, Pu = line.evaluations[at][2], resolution, unreachable,
            on_bound = k != 2 || t_ads in IPR_T_BOX, jump = (i, j) in ((3, 1), (3, 2)), non_monotone = (i, j) == (2, 1),
        )
    end
    return expected
end

"""
    ipr_git_status() -> String

`git status --porcelain` of the package's repository.
"""
ipr_git_status() = read(`git -C $(pkgdir(CO2CaptureAdsorptionModels)) status --porcelain`, String)

"""
    ipr_report(root::AbstractString) -> String

Run the report's `main` on the smoke config with `RESULTS_ROOT` set to `root`, which holds
the synthetic check and receives the run directory (experiments.md); its run directory.
"""
function ipr_report(root::AbstractString)
    main = sandbox_global(shared_sandbox(IPR_SCRIPT), :main)
    return withenv(() -> Base.invokelatest(main, IPR_SMOKE), "RESULTS_ROOT" => root)
end

"""
    ipr_edit_toml(edit::Base.Callable, path::AbstractString) -> Nothing

Rewrite the TOML file at `path` after `edit` changed its parsed Dict in place.
"""
function ipr_edit_toml(edit::Base.Callable, path::AbstractString)
    record = TOML.parsefile(path)
    edit(record)
    ri_write_toml(path, record)
    return nothing
end

"""
    ipr_edit_text(edit::Base.Callable, path::AbstractString) -> Nothing

Rewrite the text file at `path` with `edit` of its text.
"""
function ipr_edit_text(edit::Base.Callable, path::AbstractString)
    write(path, edit(read(path, String)))
    return nothing
end

"""
    ipr_edit_batch(edit::Base.Callable, root::AbstractString; failed::Bool = false) -> Nothing

Rewrite the synthetic check's batch.toml under `root` after `edit` changed its member
tables (a Vector) in place, with `failed` as given.
"""
function ipr_edit_batch(edit::Base.Callable, root::AbstractString; failed::Bool = false)
    ipr_edit_toml(joinpath(root, IPR_CHECK, "batch.toml")) do record
        edit(record["members"])
        record["failed"] = failed
    end
    return nothing
end

@testset "IP3 (a) tie rule on a flat ridge picks the point nearest the nominal decision [mpc-official-runs plan, Sec. 3.7]" begin
    nominal, scales = (; t_ads = 60.0, P_I = 50000.0), (; t_ads = 20.0, P_I = 20000.0)
    res = 2.0^-20
    # Re within res of the best (level 1); scaled distances: levels 1 and 3, |ΔP| = 5000 Pa
    # at t_nom: 0.25; level 2, P_nom and t_nom + 1 s: 0.05, the nearest.
    candidates = [
        ipr_candidate(1, 60.0, 45000.0, 0.75, res), ipr_candidate(2, 61.0, 50000.0, 0.75 - res / 2, res),
        ipr_candidate(3, 60.0, 55000.0, 0.75 - res / 4, res),
    ]
    @test ipr(:scaled_distance, 61.0, 50000.0, nominal, scales) == 0.05
    @test ipr(:scaled_distance, 60.0, 45000.0, nominal, scales) == 0.25
    r = ipr(:tie_choice, candidates, nominal, scales)
    @test r.choice.level == 2
    @test r.window == res
    @test r.tie_set == 3
    # Without the ridge (level 2 far below), the argmax.
    candidates[2] = ipr_candidate(2, 61.0, 50000.0, 0.5, res)
    @test ipr(:tie_choice, candidates, nominal, scales).choice.level == 1
end

@testset "IP3 (b) tie window is the best point's resolution, >= [mpc-official-runs plan, Sec. 3.7 M2, amendment 2026-12-19]" begin
    nominal, scales = (; t_ads = 60.0, P_I = 50000.0), (; t_ads = 20.0, P_I = 20000.0)
    res = 2.0^-20
    best = ipr_candidate(1, 60.0, 40000.0, 0.75, res)
    # c is nearer the nominal point; its gap to the best is just above, then exactly, res.
    outside = ipr_candidate(2, 60.0, 50000.0, 0.75 - res * (1 + 1.0e-6), 2res)
    @test ipr(:tie_choice, [best, outside], nominal, scales).choice.level == 1
    inside = ipr_candidate(2, 60.0, 50000.0, 0.75 - res, 2res)
    r = ipr(:tie_choice, [best, inside], nominal, scales)
    @test r.choice.level == 2 && r.tie_set == 2
    # The window is the best point's own resolution, not the candidate's (2 res).
    @test r.window == res
    # Best point without a resolution (lower_end_feasible): window 0, exact ties only.
    lower_end = ipr_candidate(1, 60.0, 40000.0, 0.75, nothing)
    r = ipr(:tie_choice, [lower_end, ipr_candidate(2, 60.0, 50000.0, 0.75 - 2.0^-40, res)], nominal, scales)
    @test r.choice.level == 1 && r.window == 0 && r.tie_set == 1
    r = ipr(:tie_choice, [lower_end, ipr_candidate(2, 60.0, 50000.0, 0.75, res)], nominal, scales)
    @test r.choice.level == 2 && r.tie_set == 2
    # Equal scaled distance: the lower P_I.
    symmetric = [ipr_candidate(2, 60.0, 55000.0, 0.75, res), ipr_candidate(1, 60.0, 45000.0, 0.75, res)]
    @test ipr(:tie_choice, symmetric, nominal, scales).choice.level == 1
end

@testset "IP3 (d) exact-Re ties of the best point: window the largest of their resolutions, in any order [mpc-official-runs plan, Sec. 3.7 M2]" begin
    nominal, scales = (; t_ads = 60.0, P_I = 50000.0), (; t_ads = 20.0, P_I = 20000.0)
    res = 2.0^-20
    # Two points of exactly the highest Re, one without a resolution (lower_end_feasible),
    # one with res; a third, nearest the nominal decision, res / 2 below them.
    lower_end = ipr_candidate(1, 60.0, 40000.0, 0.75, nothing)
    found = ipr_candidate(2, 60.0, 60000.0, 0.75, res)
    near = ipr_candidate(3, 60.0, 50000.0, 0.75 - res / 2, res)
    for candidates in ([lower_end, found, near], [found, lower_end, near], [near, lower_end, found])
        r = ipr(:tie_choice, candidates, nominal, scales)
        @test r.window == res
        @test r.tie_set == 3
        @test r.choice.level == 3
    end
    # Both tied best points without a resolution: window 0, the third outside.
    other_end = ipr_candidate(2, 60.0, 60000.0, 0.75, nothing)
    for candidates in ([lower_end, other_end, near], [near, other_end, lower_end])
        r = ipr(:tie_choice, candidates, nominal, scales)
        @test (r.window, r.tie_set) == (0.0, 2)
        # Equal scaled distance (|ΔP_I| = 10000 Pa each): the lower P_I.
        @test r.choice.level == 1
    end
end

@testset "IP3 (c) unreachable node, stopped lines, a node with every line stopped [mpc-official-runs plan, Sec. 3.7 M1, amendment 2026-12-19]" begin
    nominal, scales = (; t_ads = 60.0, P_I = 50000.0), (; t_ads = 20.0, P_I = 20000.0)
    t_box, P_box = (40.0, 80.0), (45000.0, 55000.0)
    summary = (status::AbstractString, P_I::Real) -> Dict{String, Any}("status" => status, "target_purity" => 0.9, "P_I_Pa" => P_I)
    line = (level::Integer, P_I::Real, status::AbstractString, evaluations::AbstractVector) -> begin
        (; level, P_I = Float64(P_I), run_id = "run$level", summaries = [summary(status, P_I), summary(status, P_I)], evaluations)
    end
    lines = [
        line(1, 45000.0, "infeasible_in_bounds", [ipr_evaluation(40.0, 0.7, 0.9; P_I = 45000.0), ipr_evaluation(80.0, 0.85, 0.8; P_I = 45000.0)]),
        line(2, 50000.0, "infeasible_in_bounds", [ipr_evaluation(40.0, 0.75, 0.9; P_I = 50000.0), ipr_evaluation(80.0, 0.875, 0.8125; P_I = 50000.0)]),
        line(3, 55000.0, "infeasible_in_bounds", [ipr_evaluation(40.0, 0.7, 0.9; P_I = 55000.0), ipr_evaluation(80.0, 0.8, 0.8; P_I = 55000.0)]),
    ]
    r = ipr(:node_choice, lines, 1, nominal, scales, t_box, P_box).point
    # The highest recorded Pu over all lines: level 2 at the upper end.
    @test (r.level, r.t_ads, r.P_I, r.Pu, r.Re) == (2, 80.0, 50000.0, 0.875, 0.8125)
    @test r.unreachable === true
    @test r.Re_resolution === nothing
    @test r.on_bound === true
    # A stopped_M1 line is excluded: the reachable node takes the other line.
    found = Dict{String, Any}(
        "status" => "found", "target_purity" => 0.9, "P_I_Pa" => 50000.0, "t_ads_s" => 60.0, "purity" => 0.9,
        "recovery" => 0.75, "recovery_step" => -2.0^-20,
    )
    evaluations = [ipr_evaluation(t, p, re) for (t, p, re) in ((40.0, 0.8, 0.875), (59.5, 0.89, 0.75 + 2.0^-20), (60.0, 0.9, 0.75), (80.0, 0.95, 0.5))]
    stopped = line(1, 45000.0, "stopped_M1", [ipr_evaluation(40.0, 0.95, 0.99; P_I = 45000.0, ok = false)])
    reachable = [stopped, (; level = 2, P_I = 50000.0, run_id = "run2", summaries = [found, found], evaluations)]
    r = ipr(:node_choice, reachable, 1, nominal, scales, t_box, P_box).point
    @test (r.level, r.t_ads, r.unreachable, r.Re_resolution) == (2, 60.0, false, 2.0^-20)
    # Flags fixed by the construction: (60 s, 50000 Pa) inside the box; Re falls and Pu
    # rises with t_ads on the line.
    @test (r.on_bound, r.non_monotone) === (false, false)
    # Every line stopped: no point, reported (M1 failed at the node), not refused; the
    # point is absent as a whole.
    r = ipr(:node_choice, [stopped], 1, nominal, scales, t_box, P_box)
    @test r.point === nothing
    @test isempty(r.candidates)
end

@testset "IP3 (e) evaluations failing M1 feed neither the unreachable rule nor M6 [mpc-official-runs plan, Sec. 3.7 M1, M6]" begin
    nominal, scales = (; t_ads = 60.0, P_I = 50000.0), (; t_ads = 20.0, P_I = 20000.0)
    t_box, P_box = (40.0, 80.0), (45000.0, 55000.0)
    summary = (P_I::Real) -> Dict{String, Any}("status" => "infeasible_in_bounds", "target_purity" => 0.9, "P_I_Pa" => P_I)
    line = (level::Integer, P_I::Real, evaluations::AbstractVector) -> begin
        (; level, P_I = Float64(P_I), run_id = "run$level", summaries = [summary(P_I), summary(P_I)], evaluations)
    end
    # Level 2's status for target 1 is infeasible_in_bounds (the second target's bisection
    # stopped the line, as iso_purity_chain records it): its failing evaluation at 60 s has
    # the highest Pu of the node and a Re above the one at 40 s.
    lines = [
        line(1, 45000.0, [ipr_evaluation(40.0, 0.7, 0.9; P_I = 45000.0), ipr_evaluation(80.0, 0.85, 0.8; P_I = 45000.0)]),
        line(
            2, 50000.0, [
                ipr_evaluation(40.0, 0.75, 0.9; P_I = 50000.0), ipr_evaluation(60.0, 0.99, 0.95; P_I = 50000.0, ok = false),
                ipr_evaluation(80.0, 0.875, 0.8125; P_I = 50000.0),
            ],
        ),
        line(3, 55000.0, [ipr_evaluation(40.0, 0.7, 0.9; P_I = 55000.0), ipr_evaluation(80.0, 0.8, 0.8; P_I = 55000.0)]),
    ]
    r = ipr(:node_choice, lines, 1, nominal, scales, t_box, P_box)
    # The highest Pu among the evaluations that pass M1: level 2 at the upper end.
    @test (r.point.level, r.point.t_ads, r.point.P_I, r.point.Pu, r.point.Re) == (2, 80.0, 50000.0, 0.875, 0.8125)
    @test r.point.unreachable === true
    # Without the failing evaluation, level 2's Pu rises and Re falls with t_ads: no flag at threshold 0.
    @test r.threshold == 0
    @test r.point.non_monotone === false
    @test (r.line_flags[2].max_Re_increase, r.line_flags[2].max_Pu_decrease) == (0.0, 0.0)
    # A node whose only evaluations fail M1 has no point: reported, not refused.
    failing = [line(1, 45000.0, [ipr_evaluation(40.0, 0.7, 0.9; P_I = 45000.0, ok = false)])]
    @test ipr(:node_choice, failing, 1, nominal, scales, t_box, P_box).point === nothing
end

@testset "IP5 (a) M6 on Re: any two recorded evaluations, by more than the resolution [mpc-official-runs plan, Sec. 3.7 M6]" begin
    θ = 2.0^-10
    # Adjacent rises θ each, a rise of 2θ between the first and the third; given out of t order.
    rising = [ipr_evaluation(3.0, 0.9, 0.5 + 2θ), ipr_evaluation(1.0, 0.8, 0.5), ipr_evaluation(2.0, 0.85, 0.5 + θ)]
    r = ipr(:line_monotonicity, rising, θ)
    @test r.flagged === true
    @test r.max_Re_increase == 2θ
    @test r.max_Pu_decrease == 0
    # A rise of exactly the threshold is not flagged.
    exact = [ipr_evaluation(1.0, 0.8, 0.5), ipr_evaluation(2.0, 0.85, 0.5 - θ / 2), ipr_evaluation(3.0, 0.9, 0.5 + θ / 2)]
    r = ipr(:line_monotonicity, exact, θ)
    @test r.flagged === false
    @test r.max_Re_increase == θ
    # A monotone line.
    monotone = [ipr_evaluation(1.0, 0.8, 0.5), ipr_evaluation(2.0, 0.85, 0.25), ipr_evaluation(3.0, 0.9, 0.125)]
    r = ipr(:line_monotonicity, monotone, θ)
    @test (r.flagged, r.max_Re_increase, r.max_Pu_decrease) == (false, 0.0, 0.0)
    # Threshold 0 (no resolution at the chosen point): any rise is flagged, none is not.
    @test ipr(:line_monotonicity, exact, 0.0).flagged === true
    @test ipr(:line_monotonicity, monotone, 0.0).flagged === false
    # One evaluation: no pairs.
    @test ipr(:line_monotonicity, monotone[1:1], 0.0).flagged === false
end

@testset "IP5 (b) M6 on Pu: a decrease with t_ads by more than the resolution [mpc-official-runs plan, Sec. 3.7 M6, amendment 2026-12-19]" begin
    θ = 2.0^-10
    falling = [ipr_evaluation(1.0, 0.875, 0.5), ipr_evaluation(2.0, 0.875 + θ, 0.25), ipr_evaluation(3.0, 0.875 - 3θ, 0.125)]
    r = ipr(:line_monotonicity, falling, θ)
    @test r.flagged === true
    @test r.max_Pu_decrease == 4θ
    @test r.max_Re_increase == 0
    @test ipr(:line_monotonicity, falling, 4θ).flagged === false
end

@testset "IP8 smoke run of the report on a synthetic C2a check [mpc-official-runs plan, Secs. 3.7, 10; experiments.md]" begin
    before = ipr_git_status()
    mktempdir() do results
        ipr_c2a(results)
        run_dir = ipr_report(results)
        @test dirname(run_dir) == abspath(results)
        for name in ("map.csv", "cells.csv", "criteria.csv", "diagnostics.csv", "jumps.csv", "pair.csv", "inputs.toml", "provenance.toml", "config.toml")
            @test isfile(joinpath(run_dir, name))
        end

        # map.csv: Sec. 10 comment lines, header and rows.
        lines = readlines(joinpath(run_dir, "map.csv"))
        @test lines[1] == "# report_run = $(basename(run_dir))"
        @test lines[2] == "# c2a_check = $IPR_CHECK"
        comments = count(l -> startswith(l, "#"), lines)
        @test all(startswith("#"), lines[1:comments])
        @test lines[comments + 1] == IPR_MAP_HEADER
        # The empty Re_resolution_<t> is stated as a departure from Sec. 10 in a comment line.
        @test any(l -> occursin("Re_resolution_<t>", l) && occursin("Sec. 10", l), lines[1:comments])
        rows = ipr_csv(joinpath(run_dir, "map.csv"))
        @test [r["node"] for r in rows] == ["y$(i)_f$(j)" for i in 1:3 for j in 1:3]
        for target in 1:2
            t = "t$target"
            expected = ipr_expected(target)
            for r in rows
                e = expected[r["node"]]
                @test parse(Float64, r["Pu_target_$t"]) == IPR_TARGETS[target]
                @test parse(Float64, r["t_ads_$(t)_s"]) == e.t_ads
                @test parse(Float64, r["P_I_$(t)_Pa"]) == e.P_I
                @test parse(Float64, r["Re_$t"]) == e.Re
                @test parse(Float64, r["Pu_$t"]) == e.Pu
                @test (e.resolution === nothing ? r["Re_resolution_$t"] == "" : parse(Float64, r["Re_resolution_$t"]) == e.resolution)
                @test r["unreachable_$t"] == string(e.unreachable)
                @test r["on_bound_$t"] == string(e.on_bound)
                @test r["jump_$t"] == string(e.jump)
                @test r["non_monotone_$t"] == string(e.non_monotone)
            end
        end
        @test all(r -> r["t2_pending"] == "false", rows)
        @test [parse(Float64, r["y_feed"]) for r in rows] == [y for y in IPR_Y for _ in IPR_F]

        # The tie rule acted at y1_f1: the construction's level 2 is nearer the nominal point.
        nominal_point = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "mpc_nominal_point.toml"))
        row = table6_operating(7000.0)
        t_nom, P_nom = nominal_point["nominal"]["t_ads_factor"] * row.t_ads, row.P_I
        scales = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "closed_loop_smoke.toml"))["controller"]
        distance = (t, P) -> hypot((t - t_nom) / scales["t_ads_scale"], (P - P_nom) / scales["P_I_scale"])
        @test distance(ipr_t_star(1, 2), IPR_P[2]) < distance(ipr_t_star(1, 1), IPR_P[1])

        # read_uss_map on the written file reproduces the rows at the nodes.
        m = read_uss_map(joinpath(run_dir, "map.csv"))
        @test m.y_feed == IPR_Y && m.flow_factor == IPR_F && isempty(m.pending)
        for r in rows, t in ("t1", "t2")
            v = map_lookup(m, parse(Float64, r["y_feed"]), parse(Float64, r["flow_factor"]); target = t)
            @test (v.t_ads, v.P_I, v.clamped) == (parse(Float64, r["t_ads_$(t)_s"]), parse(Float64, r["P_I_$(t)_Pa"]), false)
        end

        # cells.csv: every line and target, with the M6 magnitudes.
        cells = ipr_csv(joinpath(run_dir, "cells.csv"))
        @test length(cells) == 27 * 2
        cell = (node, level, target) -> only(filter(c -> (c["node"], c["P_I_level"], c["target"]) == (node, string(level), string(target)), cells))
        @test parse(Float64, cell("y1_f3", 3, 1)["max_Pu_decrease"]) == 2.0^-10
        @test cell("y1_f3", 3, 1)["non_monotone"] == "true"
        @test parse(Float64, cell("y1_f3", 1, 1)["max_Re_increase"]) == 2.0^-20
        @test cell("y1_f3", 1, 1)["non_monotone"] == "false"
        @test parse(Float64, cell("y2_f1", 1, 2)["max_Re_increase"]) == 2.0^-19
        @test cell("y2_f1", 1, 2)["chosen"] == "true" && cell("y2_f1", 2, 2)["chosen"] == "false"
        @test cell("y3_f3", 2, 1)["status"] == "infeasible_in_bounds" && cell("y3_f3", 2, 2)["status"] == "found"
        @test cell("y3_f3", 2, 1)["chosen"] == "true" && cell("y3_f3", 2, 1)["candidate"] == "false"
        @test cell("y1_f1", 2, 1)["run_id"] == ipr_cell_run(1, 1, 2)

        # criteria.csv: M1-M6 per target.
        criteria = Dict((c["criterion"], c["target"]) => c for c in ipr_csv(joinpath(run_dir, "criteria.csv")))
        for t in ("t1", "t2")
            @test criteria[("M1", t)]["status"] == "pass"
            @test criteria[("M3", t)]["status"] == "flagged" && criteria[("M3", t)]["value"] == "2"
            @test parse(Float64, criteria[("M3", t)]["limit"]) == IPR_P[2] - IPR_P[1]
            @test criteria[("M4", t)]["status"] == "not evaluated"
            # The design feed (Table 6's y_feed, the design v_feed, so the fixture's last flow node) is a node.
            y_design = haghpanah2013_parameters(table6_operating(7000.0)).operating.y_feed
            @test occursin("design node y$(findfirst(==(y_design), IPR_Y))_f$(length(IPR_F)):", criteria[("M4", t)]["detail"])
            @test criteria[("M5", t)]["status"] == "reported"
            @test criteria[("M6", t)]["status"] == "flagged" && criteria[("M6", t)]["value"] == "1"
        end
        @test parse(Float64, criteria[("M5", "t1")]["value"]) == 7 / 9
        @test occursin("y3_f3", criteria[("M1", "t1")]["detail"])

        # Diagnostics (amendment 2026-12-22 of Sec. 3.7), from the construction. Re_shortfall:
        # at y1_f1 level 1's t* point lies 2^-21 above the chosen level 2's; at y2_f1 the
        # chosen line's upper end (Pu 0.95) lies 2^-19 above t*; empty at y3_f3 for t1
        # (unreachable); elsewhere 0 at the map's point. Re_increase_feasible: y2_f1's rise
        # of 2^-19 from t* to the upper end, else 0. points_above: the upper end, except at
        # y3_f3, chosen there. level_limit (amendment 2026-12-23): y3_f3 unreachable for t1 and
        # box_ceiling for t2 (level 3 infeasible_in_bounds for both targets); y2_f3 and y3_f2,
        # chosen at level 3 of 3, top_level; the other six interior, the level above found.
        # jumps.csv: the M3 pair y3_f1-y3_f2, each node's candidates within one level
        # of its neighbour's at best one step of Re (2^-7) below its own.
        @test [c["criterion"] * " " * c["target"] for c in ipr_csv(joinpath(run_dir, "criteria.csv"))] == [
            ["$m t$n" for n in 1:2 for m in ("M1", "M2", "M3", "M4", "M5", "M6")];
            ["$m t$n" for n in 1:2 for m in ("level_limit", "Re_shortfall")]
        ]
        @test readlines(joinpath(run_dir, "diagnostics.csv"))[1] ==
            "node,y_feed,flow_factor,target,target_purity,P_I_level,t_ads_s,Re,Re_shortfall,best_P_I_level,best_t_ads_s,Re_increase_feasible,points_above,level_limit"
        diagnostics = ipr_csv(joinpath(run_dir, "diagnostics.csv"))
        @test [(d["node"], d["target"]) for d in diagnostics] == [("y$(i)_f$(j)", "t$n") for i in 1:3 for j in 1:3 for n in 1:2]
        for target in 1:2
            t = "t$target"
            expected = ipr_expected(target)
            for d in filter(d -> d["target"] == t, diagnostics)
                node, e = d["node"], expected[d["node"]]
                @test parse(Float64, d["target_purity"]) == IPR_TARGETS[target]
                @test (d["P_I_level"], parse(Float64, d["t_ads_s"]), parse(Float64, d["Re"])) == (string(e.level), e.t_ads, e.Re)
                shortfall, best_level, best_t, increase = if node == "y3_f3" && target == 1
                    ("", "", "", "")
                elseif node == "y1_f1"
                    (2.0^-21, "1", ipr_t_star(1, 1), 0.0)
                elseif node == "y2_f1"
                    (2.0^-19, "1", IPR_T_BOX[2], 2.0^-19)
                else
                    (0.0, string(e.level), e.t_ads, 0.0)
                end
                @test (shortfall == "" ? d["Re_shortfall"] == "" : parse(Float64, d["Re_shortfall"]) == shortfall)
                @test (best_level == "" ? d["best_P_I_level"] == "" : d["best_P_I_level"] == best_level)
                @test (best_t == "" ? d["best_t_ads_s"] == "" : parse(Float64, d["best_t_ads_s"]) == best_t)
                @test (increase == "" ? d["Re_increase_feasible"] == "" : parse(Float64, d["Re_increase_feasible"]) == increase)
                @test d["points_above"] == (node == "y3_f3" ? "0" : "1")
                @test d["level_limit"] == if node == "y3_f3"
                    target == 1 ? "unreachable" : "box_ceiling"
                elseif node in ("y2_f3", "y3_f2")
                    "top_level"
                else
                    "interior"
                end
            end
            limit_row = criteria[("level_limit", t)]
            @test limit_row["status"] == "reported" && limit_row["limit"] == ""
            @test limit_row["value"] == (target == 1 ? "0" : "1")
            @test limit_row["detail"] == (
                target == 1 ?
                    "box_ceiling (next P_I level up infeasible_in_bounds) at: none; nodes per value: box_ceiling 0; interior 6; above_stopped_M1 0; top_level 2; unreachable 1; no_point 0" :
                    "box_ceiling (next P_I level up infeasible_in_bounds) at: y3_f3; nodes per value: box_ceiling 1; interior 6; above_stopped_M1 0; top_level 2; unreachable 0; no_point 0"
            )
            @test criteria[("Re_shortfall", t)]["status"] == "reported"
            @test parse(Float64, criteria[("Re_shortfall", t)]["value"]) == 2.0^-19
            @test occursin("y2_f1", criteria[("Re_shortfall", t)]["detail"]) && !occursin("y1_f1", criteria[("Re_shortfall", t)]["detail"])
        end
        @test readlines(joinpath(run_dir, "jumps.csv"))[1] == "target,node,neighbour,P_I_level,neighbour_P_I_level,continuity_cost"
        jumps = ipr_csv(joinpath(run_dir, "jumps.csv"))
        @test [(j["target"], j["node"], j["neighbour"], j["P_I_level"], j["neighbour_P_I_level"]) for j in jumps] ==
            [(t, a, b, la, lb) for t in ("t1", "t2") for (a, b, la, lb) in (("y3_f1", "y3_f2", "1", "3"), ("y3_f2", "y3_f1", "3", "1"))]
        @test all(j -> parse(Float64, j["continuity_cost"]) == IPR_RE_STEP, jumps)

        # pair.csv: override minus departures of the steady rows, differences only (amendment 2026-12-19).
        lines = readlines(joinpath(run_dir, "pair.csv"))
        @test first(lines) == "quantity,unit,difference,override_run,departures_run,productivity_basis"
        pair = Dict(r["quantity"] => r for r in ipr_csv(joinpath(run_dir, "pair.csv")))
        @test length(pair) == 4
        for q in (:purity, :recovery, :E_T_J_per_kg, :productivity_mol_m3_s)
            o, d = getfield(IPR_PAIR.override, q), getfield(IPR_PAIR.departures, q)
            r = pair[string(q)]
            @test parse(Float64, r["difference"]) == o - d
            @test (r["override_run"], r["departures_run"]) == (ipr_pair_run("override"), ipr_pair_run("departures"))
            # Plan Sec. 2.1, "Productivity": basis M5 (a), with a basis column.
            @test r["productivity_basis"] == (q === :productivity_mol_m3_s ? "M5 (a)" : "")
        end

        # inputs.toml: the two tracked files with their SHA-256, and the check's ID.
        record = TOML.parsefile(joinpath(run_dir, "inputs.toml"))
        @test record["c2a_check"] == IPR_CHECK
        config = TOML.parsefile(IPR_SMOKE)
        @test [f["path"] for f in record["files"]] == [config["inputs"]["nominal_point"], config["inputs"]["closed_loop_design"]]
        for f in record["files"]
            @test f["sha256"] == bytes2hex(open(sha256, joinpath(pkgdir(CO2CaptureAdsorptionModels), f["path"])))
        end
        @test record["dP_I_Pa"] == IPR_P[2] - IPR_P[1]
        @test record["t_ads_nominal_s"] == t_nom && record["P_I_nominal_Pa"] == P_nom
    end

    # A pending second target and a stopped_M1 line (y1_f3 level 2, chosen otherwise).
    mktempdir() do results
        ipr_c2a(results; pending = true, stopped = [(1, 3, 2)])
        run_dir = ipr_report(results)
        rows = ipr_csv(joinpath(run_dir, "map.csv"))
        @test all(r -> r["t2_pending"] == "true", rows)
        t2_columns = filter(h -> endswith(h, "_t2") || occursin("_t2_", h), split(IPR_MAP_HEADER, ','))
        @test length(t2_columns) == 10
        @test all(r -> all(c -> r[c] == "", t2_columns), rows)
        y1_f3 = only(filter(r -> r["node"] == "y1_f3", rows))
        # Levels 1 and 3 have equal Re; level 1 is nearer the nominal t_ads.
        @test parse(Float64, y1_f3["P_I_t1_Pa"]) == IPR_P[1]
        # level_limit (amendment 2026-12-23): y1_f3's level above, 2, is stopped_M1; the other
        # nodes as in the first run.
        diagnostics_t1 = filter(d -> d["target"] == "t1", ipr_csv(joinpath(run_dir, "diagnostics.csv")))
        @test only(filter(d -> d["node"] == "y1_f3", diagnostics_t1))["level_limit"] == "above_stopped_M1"
        criteria = Dict((c["criterion"], c["target"]) => c for c in ipr_csv(joinpath(run_dir, "criteria.csv")))
        @test criteria[("M1", "t1")]["status"] == "fail"
        @test criteria[("M1", "t1")]["value"] == "1"
        @test occursin("y1_f3", criteria[("M1", "t1")]["detail"])
        @test all(c -> c["status"] == "not evaluated", [criteria[(m, "t2")] for m in ("M1", "M2", "M3", "M4", "M5", "M6")])
        @test all(c -> c["status"] == "not evaluated", [criteria[(m, "t2")] for m in ("level_limit", "Re_shortfall")])
        @test criteria[("level_limit", "t1")]["value"] == "0"
        @test criteria[("level_limit", "t1")]["detail"] ==
            "box_ceiling (next P_I level up infeasible_in_bounds) at: none; nodes per value: box_ceiling 0; interior 5; above_stopped_M1 1; top_level 2; unreachable 1; no_point 0"
        # A pending target's diagnostics rows hold the node, the target and "pending" only.
        diagnostics = filter(d -> d["target"] == "t2", ipr_csv(joinpath(run_dir, "diagnostics.csv")))
        @test length(diagnostics) == 9
        @test all(d -> d["target_purity"] == "pending" && all(c -> d[c] == "", ("P_I_level", "Re_shortfall", "points_above", "level_limit")), diagnostics)
        @test all(j -> j["target"] == "t1", ipr_csv(joinpath(run_dir, "jumps.csv")))
        m = read_uss_map(joinpath(run_dir, "map.csv"))
        @test m.pending == ["t2"]
        @test_throws ArgumentError map_lookup(m, IPR_Y[1], IPR_F[1])
    end

    # Every line of y1_f2 stopped_M1: the node has no point. The report is written, with
    # M1 failed naming the node and every field of its map entry but Pu_target empty, so
    # that read_uss_map refuses the map rather than interpolate across the gap.
    mktempdir() do results
        ipr_c2a(results; stopped = [(1, 2, k) for k in 1:3])
        run_dir = ipr_report(results)
        rows = ipr_csv(joinpath(run_dir, "map.csv"))
        criteria = Dict((c["criterion"], c["target"]) => c for c in ipr_csv(joinpath(run_dir, "criteria.csv")))
        for target in 1:2
            t = "t$target"
            y1_f2 = only(filter(r -> r["node"] == "y1_f2", rows))
            @test parse(Float64, y1_f2["Pu_target_$t"]) == IPR_TARGETS[target]
            @test all(c -> y1_f2[c] == "", [CO2CaptureAdsorptionModels.uss_map_column(n, t) for n in CO2CaptureAdsorptionModels.USS_MAP_TARGET_COLUMNS if n != "Pu_target"])
            # The other nodes keep the construction's entries; y1_f2's neighbours were one level from it.
            expected = ipr_expected(target)
            for r in rows
                r["node"] == "y1_f2" && continue
                e = expected[r["node"]]
                @test parse(Float64, r["t_ads_$(t)_s"]) == e.t_ads && parse(Float64, r["P_I_$(t)_Pa"]) == e.P_I
                @test r["jump_$t"] == string(e.jump)
            end
            @test criteria[("M1", t)]["status"] == "fail"
            @test occursin("no point (no recorded evaluation passing M1 outside stopped_M1 lines) at: y1_f2", criteria[("M1", t)]["detail"])
            # M5 over the nodes with a point: y1_f2's level 1 was on a bound, 7 of 9 -> 6 of 8.
            @test parse(Float64, criteria[("M5", t)]["value"]) == 6 / 8
        end
        cells = ipr_csv(joinpath(run_dir, "cells.csv"))
        @test all(c -> c["chosen"] == "false", filter(c -> c["node"] == "y1_f2", cells))
        # The node without a point has every numeric diagnostic empty and level_limit no_point.
        diagnostics = filter(d -> d["node"] == "y1_f2", ipr_csv(joinpath(run_dir, "diagnostics.csv")))
        @test length(diagnostics) == 2
        @test all(
            d -> all(c -> d[c] == "", ("P_I_level", "t_ads_s", "Re", "Re_shortfall", "best_P_I_level", "best_t_ads_s", "Re_increase_feasible", "points_above")),
            diagnostics,
        )
        @test all(d -> d["level_limit"] == "no_point", diagnostics)
        @test all(t -> occursin("no_point 1", criteria[("level_limit", t)]["detail"]), ("t1", "t2"))
        refusal = try
            read_uss_map(joinpath(run_dir, "map.csv"))
            ""
        catch error
            error isa ArgumentError ? sprint(showerror, error) : "not an ArgumentError: $error"
        end
        @test occursin("target t1 has no point at 1 node(s)", refusal) && occursin("y1_f2 (y_feed", refusal)
    end
    @test ipr_git_status() == before
end

@testset "Report refusals leave no run directory [mpc-official-runs plan, Sec. 3.7, amendment 2026-12-19; experiments.md]" begin
    before = ipr_git_status()
    nan_evaluation = (root::AbstractString) -> begin
        line = ipr_line(1, 1, 1)
        evaluations = [(t, k == 1 ? NaN : p, re, ok) for (k, (t, p, re, ok)) in enumerate(line.evaluations)]
        write(joinpath(root, ipr_cell_run(1, 1, 1), "evaluations.csv"), ipr_evaluations_csv(1, (; line..., evaluations)))
    end
    off_line = (root::AbstractString) -> begin
        # Level 2's evaluations written at level 3's P_I.
        write(joinpath(root, ipr_cell_run(2, 2, 2), "evaluations.csv"), ipr_evaluations_csv(3, ipr_line(2, 2, 2)))
    end
    swap_configs = (root::AbstractString) -> ipr_edit_batch(root) do members
        members[1]["config"], members[2]["config"] = members[2]["config"], members[1]["config"]
    end
    # (spoil of a valid fixture, text the refusal's message must hold)
    refusals = [
        ("failed check", (root::AbstractString) -> ipr_edit_batch(r -> nothing, root; failed = true), "failed = true"),
        (
            "label mismatch", (root::AbstractString) -> ipr_edit_toml(joinpath(root, ipr_cell_run(2, 2, 2), "provenance.toml")) do p
                p["run_label"] = "cell_y2_f2_p3-r1"
            end, "run_label",
        ),
        (
            "missing run directories, named together",
            (root::AbstractString) -> for k in 1:2
                rm(joinpath(root, ipr_cell_run(3, 1, k)); recursive = true)
            end,
            # c2a_members' one message naming every absent run, not the first absent member's.
            "for cell_y3_f1_p1-r1 ($(ipr_cell_run(3, 1, 1))); cell_y3_f1_p2-r1 ($(ipr_cell_run(3, 1, 2)))",
        ),
        (
            "dirty run", (root::AbstractString) -> ipr_edit_toml(joinpath(root, ipr_pair_run("override"), "provenance.toml")) do p
                p["dirty"] = true
            end, "dirty = true",
        ),
        (
            "dirty run the batch records as dirty",
            (root::AbstractString) -> begin
                ipr_edit_batch(m -> (m[end - 1]["dirty"] = true), root)
                ipr_edit_toml(p -> (p["dirty"] = true), joinpath(root, ipr_pair_run("override"), "provenance.toml"))
            end, "the map needs runs from a clean tree",
        ),
        (
            "unknown member config",
            (root::AbstractString) -> ipr_edit_batch(m -> (m[1]["config"] = "experiments/configs/other.toml"), root),
            "neither a cell nor the pair's",
        ),
        (
            "cell config twice", (root::AbstractString) -> ipr_edit_batch(m -> (m[2]["config"] = m[1]["config"]), root),
            "cell config experiments/configs/iso_purity/c2a/cell_y1_f1_p1.toml appears twice",
        ),
        ("pair config twice", (root::AbstractString) -> ipr_edit_batch(m -> (m[end]["config"] = m[end - 1]["config"]), root), "pair config"),
        ("missing pair member", (root::AbstractString) -> ipr_edit_batch(m -> pop!(m), root), "no member with the pair's departures config"),
        ("missing cell", (root::AbstractString) -> ipr_edit_batch(m -> deleteat!(m, 2), root), "26 cells for 3 y_feed x 3 flow_factor x 3 P_I"),
        ("stem against axis indices", swap_configs, "are not at its stem's axis indices"),
        (
            "non-uniform P_I levels",
            (root::AbstractString) -> for i in 1:3, j in 1:3, n in 1:2
                ipr_edit_toml(s -> (s["P_I_Pa"] = 59000.0), joinpath(root, ipr_cell_run(i, j, 3), "target$n.toml"))
            end,
            "not uniformly spaced",
        ),
        (
            "differing box",
            (root::AbstractString) -> ipr_edit_toml(s -> (s["t_ads_high_s"] = 81.0), joinpath(root, ipr_cell_run(2, 2, 2), "target2.toml")),
            "box",
        ),
        (
            "differing target",
            (root::AbstractString) -> ipr_edit_toml(s -> (s["target_purity"] = 0.8997), joinpath(root, ipr_cell_run(2, 2, 2), "target2.toml")),
            "target_purity differs",
        ),
        (
            "second target pending in one cell",
            (root::AbstractString) -> ipr_edit_toml(s -> (s["status"] = "pending"), joinpath(root, ipr_cell_run(2, 2, 2), "target2.toml")),
            "second target is pending, unlike",
        ),
        (
            "differing case",
            (root::AbstractString) -> ipr_edit_toml(c -> (c["case"]["P_L"] = 7001.0), joinpath(root, ipr_cell_run(2, 2, 2), "config.toml")),
            "[case] differs",
        ),
        ("evaluation at another P_I", off_line, "holds a P_I other"),
        (
            "unknown status",
            (root::AbstractString) -> ipr_edit_toml(s -> (s["status"] = "bracketed"), joinpath(root, ipr_cell_run(1, 1, 1), "target1.toml")),
            "is not one of",
        ),
        (
            "candidate below its target",
            (root::AbstractString) -> ipr_edit_toml(s -> (s["purity"] = 0.89), joinpath(root, ipr_cell_run(1, 1, 1), "target1.toml")),
            "below its target",
        ),
        (
            "case other than haghpanah2013 table6",
            (root::AbstractString) -> for i in 1:3, j in 1:3, k in 1:3
                ipr_edit_toml(c -> (c["case"]["parameter_set"] = "table5"), joinpath(root, ipr_cell_run(i, j, k), "config.toml"))
            end,
            "is not haghpanah2013 table6",
        ),
        (
            "pair not converged",
            (root::AbstractString) -> ipr_edit_text(t -> replace(t, ",true,7," => ",false,7,"), joinpath(root, ipr_pair_run("override"), "css.csv")),
            "did not converge",
        ),
        (
            "pair fallback at its cap",
            (root::AbstractString) -> ipr_edit_text(t -> replace(t, ",false,none\n" => ",false,cap\n"), joinpath(root, ipr_pair_run("departures"), "css.csv")),
            "reached its cap",
        ),
        (
            "run not on origin/main",
            (root::AbstractString) -> begin
                ipr_edit_batch(m -> (m[3]["on_origin_main"] = false), root)
                ipr_edit_toml(p -> (p["on_origin_main"] = false), joinpath(root, ipr_cell_run(1, 1, 3), "provenance.toml"))
            end, "on_origin_main = false",
        ),
        ("pair config.toml missing", (root::AbstractString) -> rm(joinpath(root, ipr_pair_run("override"), "config.toml")), "no config.toml"),
        (
            "override at another flow factor than the lowest",
            (root::AbstractString) -> ipr_edit_toml(c -> (c["feed_node"]["flow_factor"] = IPR_F[2]), joinpath(root, ipr_pair_run("override"), "config.toml")),
            "the lowest 7a flow factor",
        ),
        (
            "override at another y_feed than the design",
            (root::AbstractString) -> ipr_edit_toml(c -> (c["feed_node"]["y_feed"] = IPR_Y[2]), joinpath(root, ipr_pair_run("override"), "config.toml")),
            "the lowest 7a flow factor",
        ),
        (
            "override without [feed_node]",
            (root::AbstractString) -> ipr_edit_toml(c -> delete!(c, "feed_node"), joinpath(root, ipr_pair_run("override"), "config.toml")),
            "the lowest 7a flow factor",
        ),
        (
            "override with a v_feed departure",
            (root::AbstractString) -> ipr_edit_toml(c -> (c["departures"]["operating"]["v_feed"] = IPR_F[1]), joinpath(root, ipr_pair_run("override"), "config.toml")),
            "the override needs operating.t_ads",
        ),
        (
            "departures at another v_feed than the lowest flow factor",
            (root::AbstractString) -> ipr_edit_toml(c -> (c["departures"]["operating"]["v_feed"] = IPR_F[2]), joinpath(root, ipr_pair_run("departures"), "config.toml")),
            "the departures run needs operating.t_ads",
        ),
        (
            "departures at another t_ads factor",
            (root::AbstractString) -> ipr_edit_toml(c -> (c["departures"]["operating"]["t_ads"] = 1.0), joinpath(root, ipr_pair_run("departures"), "config.toml")),
            "the departures run needs operating.t_ads",
        ),
        (
            "departures run with a [feed_node]",
            (root::AbstractString) -> ipr_edit_toml(c -> (c["feed_node"] = Dict("y_feed" => IPR_Y[3], "flow_factor" => 1.0)), joinpath(root, ipr_pair_run("departures"), "config.toml")),
            "has a [feed_node]",
        ),
        (
            "pair numerics other than the cells'",
            (root::AbstractString) -> for name in ("override", "departures")
                ipr_edit_toml(c -> (c["numerics"]["ncells"] = 100), joinpath(root, ipr_pair_run(name), "config.toml"))
            end,
            "[numerics] differs from the cells'",
        ),
        (
            "pair members differing outside [feed_node] and [departures]",
            (root::AbstractString) -> ipr_edit_toml(c -> (c["seed"] = 2), joinpath(root, ipr_pair_run("departures"), "config.toml")),
            "differ in seed",
        ),
        (
            "pair case other than the cells'",
            (root::AbstractString) -> for name in ("override", "departures")
                ipr_edit_toml(c -> (c["case"]["P_L"] = 7001.0), joinpath(root, ipr_pair_run(name), "config.toml"))
            end,
            "[case] differs from the cells'",
        ),
        (
            "differing numerics between cells",
            (root::AbstractString) -> ipr_edit_toml(c -> (c["numerics"]["max_dt"] = 0.5), joinpath(root, ipr_cell_run(2, 2, 2), "config.toml")),
            "[numerics] differs",
        ),
        ("NaN in evaluations.csv", nan_evaluation, "is not a finite number"),
        (
            "NaN in a target summary",
            (root::AbstractString) -> ipr_edit_toml(s -> (s["recovery"] = NaN), joinpath(root, ipr_cell_run(1, 1, 1), "target1.toml")),
            "not a finite number",
        ),
        (
            "NaN in the pair's steady row",
            (root::AbstractString) -> ipr_pair_files(joinpath(root, ipr_pair_run("override")), merge(IPR_PAIR.override, (; purity = NaN))),
            "not finite",
        ),
    ]
    for (what, spoil, reason) in refusals
        mktempdir() do results
            ipr_c2a(results)
            spoil(results)
            listing = readdir(results)
            message = try
                ipr_report(results)
                "no refusal"
            catch error
                error isa ArgumentError ? sprint(showerror, error) : "not an ArgumentError: $(sprint(showerror, error))"
            end
            @test occursin(reason, message)
            occursin(reason, message) || @info "refusal $what" message
            @test readdir(results) == listing
        end
    end
    # The departure of the nominal snapshot must be of the cells' Table 6 row's t_ads.
    nominal_point = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "mpc_nominal_point.toml"))
    case = Dict{String, Any}("P_L" => 7000.0, "parameter_set" => "table6", "spec" => "haghpanah2013")
    @test ipr(:nominal_decision, nominal_point, case).P_L == 7000.0
    for (key, value) in (("input", "operating.P_I"), ("spec_value", -1.0), ("factor", 2.0))
        spoiled = deepcopy(nominal_point)
        only(spoiled["nominal"]["departures"])[key] = value
        @test_throws ArgumentError ipr(:nominal_decision, spoiled, case)
    end
    @test ipr_git_status() == before
end
