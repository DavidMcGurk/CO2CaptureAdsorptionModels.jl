# Diagnostics of the item 7a map, experiments/iso_purity_report.jl (docs/plans/mpc-official-runs.md,
# Sec. 3.7, amendments 2026-12-22 and 2026-12-23): Re_shortfall, Re_increase_feasible,
# points_above and level_limit per node and target (diagnostics.csv), and the continuity cost of each node of an
# M3 pair (jumps.csv), reported with no criterion (IP9). Every expected value is fixed by the
# construction here (binary fractions where a comparison is exact), never by running the code
# under test. The smoke run's diagnostics.csv, jumps.csv and criteria rows are tested in IP8
# (test/iso_purity_report.jl).
#
# Interfaces these tests fix, where the plan names none:
# - `re_shortfall(lines, target, target_purity, point) -> (; Re_shortfall, level, t_ads)`,
#   point the node's `MapPoint` (`node_choice`), `nothing` at a node without a point; every
#   field `nothing` at an unreachable node or a node without a point.
# - `re_increase_feasible(line, t_ads) -> Real` and `points_above(line, t_ads) -> Integer` on
#   the chosen line, t_ads the chosen point's (s).
# - `level_limit(lines, target, point) -> LevelLimit`, an enum (module `LevelLimits`):
#   box_ceiling, interior, above_stopped_M1, top_level, unreachable, no_point.
# - `continuity_cost(lines, target, Re, neighbour_level) -> Union{Nothing, Real}`.
# - `jump_rows(grid, choices) -> Vector{Vector{Any}}`, the rows of jumps.csv: target, node,
#   neighbour, P_I_level, neighbour_P_I_level, continuity_cost.
using CO2CaptureAdsorptionModels
using Test

@isdefined(shared_sandbox) || include("sandbox.jl")

if !@isdefined(IPD_SCRIPT)
    const IPD_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "iso_purity_report.jl")
    # The constructed differences: binary fractions, so that differences are exact.
    const IPD_DELTA = 2.0^-10
    const IPD_SLOPE = 2.0^-8
end

"""
    ipd_limit(name::Symbol) -> Any

The value `name` of the script's `LevelLimit` enum.
"""
ipd_limit(name::Symbol) = getfield(sandbox_global(shared_sandbox(IPD_SCRIPT), :LevelLimits), name)

"""
    ipd(name::Symbol, args::Any...) -> Any

Call the function `name` of experiments/iso_purity_report.jl, included in a sandbox module.
"""
ipd(name::Symbol, args::Any...) = Base.invokelatest(sandbox_global(shared_sandbox(IPD_SCRIPT), name), args...)

"""
    ipd_evaluation(t_ads::Real, purity::Real, recovery::Real, P_I::Real; ok::Bool = true) -> NamedTuple

One recorded evaluation as the report reads evaluations.csv (t_ads in s, P_I in Pa).
"""
ipd_evaluation(t_ads::Real, purity::Real, recovery::Real, P_I::Real; ok::Bool = true) = (;
    evaluation = 0, t_ads = Float64(t_ads), P_I = Float64(P_I), purity = Float64(purity), recovery = Float64(recovery),
    converged = ok, fallback = "none", m1_ok = ok,
)

"""
    ipd_line(level::Integer, statuses::NTuple{2, AbstractString}, evaluations::AbstractVector; t_star::Union{Nothing, Real} = nothing) -> NamedTuple

A P_I line as `node_grid` gives it, at P_I = 40000 + 5000 level Pa, with `statuses` per
target, target purities 0.9 and 0.8998, and the recorded `evaluations` given as (t_ads,
purity, recovery) or (t_ads, purity, recovery, m1_ok). A found or lower_end_feasible target
has its point at `t_star` (s), the recorded evaluation there, and for a found one the
recovery step to the evaluation before it.
"""
function ipd_line(
        level::Integer, statuses::NTuple{2, AbstractString}, evaluations::AbstractVector; t_star::Union{Nothing, Real} = nothing,
    )
    P_I = 40000.0 + 5000.0 * level
    recorded = [ipd_evaluation(e[1], e[2], e[3], P_I; ok = length(e) < 4 || e[4]) for e in evaluations]
    summaries = map(enumerate(statuses)) do (n, status)
        s = Dict{String, Any}("status" => String(status), "target_purity" => (0.9, 0.8998)[n], "P_I_Pa" => P_I)
        if status in ("found", "lower_end_feasible")
            at = findfirst(e -> e.t_ads == t_star, recorded)
            merge!(s, Dict{String, Any}("t_ads_s" => t_star, "purity" => recorded[at].purity, "recovery" => recorded[at].recovery))
            status == "found" && (s["recovery_step"] = recorded[at].recovery - recorded[at - 1].recovery)
        end
        s
    end
    return (; level, P_I, run_id = "run$level", summaries, evaluations = recorded)
end

"""
    ipd_point(level::Integer, t_ads::Real, Re::Real; unreachable::Bool = false) -> Any

A node's chosen point, the script's `MapPoint`, at level `level` (P_I as `ipd_line`),
`t_ads` (s) and `Re`; Pu 0.9, no resolution, not on a bound, not non-monotone (fields the
diagnostics do not read).
"""
ipd_point(level::Integer, t_ads::Real, Re::Real; unreachable::Bool = false) =
    ipd(:MapPoint, level, Float64(t_ads), 40000.0 + 5000.0 * level, Float64(Re), 0.9, nothing, unreachable, false, false)

@testset "IP9 (a) Re_shortfall: the best recorded feasible Re above the map's [mpc-official-runs plan, Sec. 3.7, amendment 2026-12-22]" begin
    found = ("found", "found")
    # The map's point: level 1 at t* = 60 s, Re 0.75. Level 2's point is at 62 s with Re 0.5,
    # but it records Re 0.75 + δ at 70 s with Pu above the target: the shortfall is δ there.
    # Not counted: level 2's Re 0.875 at 40 s (Pu below the target), level 2's 0.9375 at
    # 75 s (fails M1), and the stopped_M1 line's 0.96875 at Pu 0.95.
    level1 = ipd_line(1, found, [(40.0, 0.8, 0.875), (59.5, 0.89, 0.75 + 2.0^-20), (60.0, 0.9, 0.75), (80.0, 0.95, 0.5)]; t_star = 60.0)
    level2 = ipd_line(
        2, found, [(40.0, 0.8, 0.875), (62.0, 0.91, 0.5), (70.0, 0.95, 0.75 + IPD_DELTA), (75.0, 0.96, 0.9375, false)]; t_star = 62.0,
    )
    stopped = ipd_line(3, ("stopped_M1", "stopped_M1"), [(50.0, 0.95, 0.96875), (55.0, 0.96, 0.25, false)])
    choice = ipd_point(1, 60.0, 0.75)
    r = ipd(:re_shortfall, [level1, level2, stopped], 1, 0.9, choice)
    @test r.Re_shortfall == IPD_DELTA
    @test (r.level, r.t_ads) == (2, 70.0)
    # A node with no recorded feasible point above the map's Re: 0, at the map's own point.
    r = ipd(:re_shortfall, [level1, stopped], 1, 0.9, choice)
    @test r.Re_shortfall == 0
    @test (r.level, r.t_ads) == (1, 60.0)
    # A map Re above every qualifying evaluation: floored at 0, naming the best of them.
    r = ipd(:re_shortfall, [level1, level2, stopped], 1, 0.9, ipd_point(1, 60.0, 0.75 + 2IPD_DELTA))
    @test r.Re_shortfall == 0
    @test (r.level, r.t_ads) == (2, 70.0)
    # A line stopped_M1 for the second target only: its Re 0.75 + δ at 70 s counts for the
    # first target and not for the second (purity target 0.8998), which keeps the map's point.
    split = ipd_line(2, ("found", "stopped_M1"), [(40.0, 0.8, 0.875), (62.0, 0.91, 0.5), (70.0, 0.95, 0.75 + IPD_DELTA)]; t_star = 62.0)
    r = ipd(:re_shortfall, [level1, split], 1, 0.9, choice)
    @test (r.Re_shortfall, r.level, r.t_ads) == (IPD_DELTA, 2, 70.0)
    r = ipd(:re_shortfall, [level1, split], 2, 0.8998, choice)
    @test (r.Re_shortfall, r.level, r.t_ads) == (0, 1, 60.0)
    # Unreachable node and node without a point: empty.
    r = ipd(:re_shortfall, [level1, level2], 1, 0.9, ipd_point(2, 80.0, 0.5; unreachable = true))
    @test (r.Re_shortfall, r.level, r.t_ads) === (nothing, nothing, nothing)
    r = ipd(:re_shortfall, [stopped], 1, 0.9, nothing)
    @test (r.Re_shortfall, r.level, r.t_ads) === (nothing, nothing, nothing)
end

# Chosen lines at t* = 60 s: an Re rise below t* only; one from 55 s (below) to t*; one of
# δ between 70 s and 80 s, above t*, with a larger rise at 75 s that fails M1; one of δ from
# t* itself to 80 s. Each records one evaluation at the box's upper end, 80 s.
if !@isdefined(IPD_LINES_B)
    const IPD_LINES_B = [
        ipd_line(1, ("found", "found"), [(40.0, 0.8, 0.7), (50.0, 0.85, 0.75), (60.0, 0.9, 0.6875), (80.0, 0.95, 0.625)]; t_star = 60.0),
        ipd_line(1, ("found", "found"), [(40.0, 0.8, 0.8125), (55.0, 0.85, 0.6875), (60.0, 0.9, 0.75), (80.0, 0.95, 0.6875)]; t_star = 60.0),
        ipd_line(
            1, ("found", "found"),
            [(40.0, 0.8, 0.8125), (59.0, 0.85, 0.8), (60.0, 0.9, 0.75), (70.0, 0.92, 0.75 - 2IPD_DELTA), (75.0, 0.93, 0.875, false), (80.0, 0.95, 0.75 - IPD_DELTA)];
            t_star = 60.0,
        ),
        ipd_line(1, ("found", "found"), [(40.0, 0.8, 0.8125), (59.0, 0.85, 0.8), (60.0, 0.9, 0.75), (80.0, 0.95, 0.75 + IPD_DELTA)]; t_star = 60.0),
    ]
end

@testset "IP9 (b) Re_increase_feasible: Re rises on the chosen line at or above the chosen t_ads [mpc-official-runs plan, Sec. 3.7, amendment 2026-12-22]" begin
    @test [ipd(:re_increase_feasible, line, 60.0) for line in IPD_LINES_B] == [0.0, 0.0, IPD_DELTA, IPD_DELTA]
end

@testset "IP9 (c) points_above: recorded M1-passing evaluations above the chosen t_ads [mpc-official-runs plan, Sec. 3.7, amendment 2026-12-22]" begin
    # Above 60 s: 80 s; 80 s; 70 s and 80 s (75 s fails M1); 80 s.
    @test [ipd(:points_above, line, 60.0) for line in IPD_LINES_B] == [1, 1, 2, 1]
    # Every recorded evaluation of the first line lies above 40 s; none above the upper end.
    @test ipd(:points_above, IPD_LINES_B[1], 40.0) == 3
    @test ipd(:points_above, IPD_LINES_B[1], 80.0) == 0
end

@testset "IP9 (d) level_limit: what bounds the chosen P_I level from above [mpc-official-runs plan, Sec. 3.7, amendment 2026-12-23]" begin
    feasible = (level::Integer, Re::Real) -> ipd_line(level, ("found", "found"), [(50.0, 0.85, Re + 2.0^-20), (60.0, 0.9, Re), (80.0, 0.95, Re - 2.0^-6)]; t_star = 60.0)
    # Level 3 is infeasible for the first target and found for the second.
    mixed = ipd_line(3, ("infeasible_in_bounds", "found"), [(50.0, 0.85, 0.8125 + 2.0^-20), (60.0, 0.9, 0.8125), (80.0, 0.89, 0.75)]; t_star = 60.0)
    lines = [feasible(1, 0.75), feasible(2, 0.78125), mixed]
    chosen = ipd_point(2, 60.0, 0.78125)
    @test ipd(:level_limit, lines, 1, chosen) === ipd_limit(:box_ceiling)
    @test ipd(:level_limit, lines, 2, chosen) === ipd_limit(:interior)
    # node_diagnostics passes each target's own status on.
    @test ipd(:node_diagnostics, lines, 1, 0.9, chosen).level_limit === ipd_limit(:box_ceiling)
    @test ipd(:node_diagnostics, lines, 2, 0.8998, chosen).level_limit === ipd_limit(:interior)
    # An unreachable node's level is its highest-Pu point, not one set by the t_ads ceiling,
    # although the level above is infeasible_in_bounds.
    unreachable = ipd_point(2, 80.0, 0.78125; unreachable = true)
    @test ipd(:level_limit, lines, 1, unreachable) === ipd_limit(:unreachable)
    @test ipd(:node_diagnostics, lines, 1, 0.9, unreachable).level_limit === ipd_limit(:unreachable)
    # Also at the highest level: unreachable takes precedence over top_level.
    @test ipd(:level_limit, lines, 1, ipd_point(3, 80.0, 0.75; unreachable = true)) === ipd_limit(:unreachable)
    # A node without a point.
    @test ipd(:level_limit, lines, 1, nothing) === ipd_limit(:no_point)
    @test ipd(:node_diagnostics, lines, 1, 0.9, nothing).level_limit === ipd_limit(:no_point)
    # The top level has no level above.
    top = [feasible(1, 0.75), feasible(2, 0.78125), feasible(3, 0.8125)]
    @test ipd(:level_limit, top, 1, ipd_point(3, 60.0, 0.8125)) === ipd_limit(:top_level)
    # Chosen level 2 with Re above level 3's, which is feasible.
    lower = [feasible(1, 0.75), feasible(2, 0.8125), feasible(3, 0.78125)]
    @test ipd(:level_limit, lower, 1, ipd_point(2, 60.0, 0.8125)) === ipd_limit(:interior)
    # The level above feasible at the box's lower end: feasible, so interior.
    lower_end = ipd_line(3, ("lower_end_feasible", "lower_end_feasible"), [(40.0, 0.9, 0.75), (80.0, 0.95, 0.625)]; t_star = 40.0)
    @test ipd(:level_limit, [feasible(1, 0.75), feasible(2, 0.78125), lower_end], 1, chosen) === ipd_limit(:interior)
    # The level above stopped_M1: neither feasible nor infeasible in bounds.
    stopped = [feasible(1, 0.75), feasible(2, 0.78125), ipd_line(3, ("stopped_M1", "stopped_M1"), [(50.0, 0.85, 0.75)])]
    @test ipd(:level_limit, stopped, 1, chosen) === ipd_limit(:above_stopped_M1)
    # A gap in the levels above the chosen one is refused, naming the missing level.
    gap = [feasible(1, 0.75), feasible(2, 0.78125), feasible(4, 0.75)]
    message = try
        ipd(:level_limit, gap, 1, chosen)
        ""
    catch error
        error isa ArgumentError ? sprint(showerror, error) : "not an ArgumentError: $error"
    end
    @test occursin("P_I level 3", message)
    # Also a gap above the next level up: chosen level 1, level 2 present, level 3 missing.
    message = try
        ipd(:level_limit, gap, 1, ipd_point(1, 60.0, 0.75))
        ""
    catch error
        error isa ArgumentError ? sprint(showerror, error) : "not an ArgumentError: $error"
    end
    @test occursin("P_I level 3", message)
    # One concrete return type. Called directly rather than through `ipd` (invokelatest), so
    # that @inferred sees it; the sandbox was created by an earlier test set.
    level_limit = sandbox_global(shared_sandbox(IPD_SCRIPT), :level_limit)
    @test @inferred(level_limit(lines, 1, chosen)) === ipd_limit(:box_ceiling)
    @test @inferred(level_limit(lines, 1, nothing)) === ipd_limit(:no_point)
end

@testset "IP9 (e) continuity cost of an M3 pair: Re given up to come within one level of the neighbour [mpc-official-runs plan, Sec. 3.7, amendment 2026-12-22]" begin
    # Re linear in the level, slope s; a node whose levels up to `top` are found, the rest
    # infeasible in bounds, chooses `top` (its highest Re).
    Re = (k::Integer) -> 0.5 + IPD_SLOPE * k
    node = (top::Integer) -> [
        k <= top ?
            ipd_line(k, ("found", "found"), [(50.0, 0.85, Re(k) + 2.0^-20), (60.0, 0.9, Re(k)), (80.0, 0.95, Re(k) - 2.0^-6)]; t_star = 60.0) :
            ipd_line(k, ("infeasible_in_bounds", "infeasible_in_bounds"), [(50.0, 0.8, 0.9), (80.0, 0.85, 0.8)]) for k in 1:9
    ]
    lower, upper = node(2), node(5)
    # The upper node's candidates within one level of 2: levels 1-3, best Re(3).
    @test ipd(:continuity_cost, upper, 1, Re(5), 2) == Re(5) - Re(3) == 2IPD_SLOPE
    # The lower node has no candidate within one level of 5.
    @test ipd(:continuity_cost, lower, 1, Re(2), 5) === nothing
    # Not floored: a map Re below the best near candidate's gives a negative cost, Re(2) - Re(3).
    @test ipd(:continuity_cost, upper, 1, Re(2), 2) == -IPD_SLOPE
    # jumps.csv rows of a 1 x 2 grid with chosen levels 2 and 5: both nodes of the pair.
    choices = (levels::AbstractMatrix{<:Integer}) -> Dict(
        1 => (;
            nodes = Dict((1, j) => (; point = ipd_point(levels[1, j], 60.0, Re(levels[1, j]))) for j in 1:2),
            jumps = ipd(:jump_flags, levels),
        ),
    )
    grid = (; y_axis = [0.15], f_axis = [0.5, 1.0], pending = true, targets = [0.9, nothing], lines = Dict((1, 1) => lower, (1, 2) => upper))
    rows = ipd(:jump_rows, grid, choices([2 5]))
    @test length(rows) == 2
    @test rows[1] == Any["t1", "y1_f1", "y1_f2", 2, 5, nothing]
    @test rows[2][1:5] == Any["t1", "y1_f2", "y1_f1", 5, 2] && rows[2][6] == 2IPD_SLOPE
    # A pair at most one level apart is not an M3 pair: no row.
    grid = (; grid..., lines = Dict((1, 1) => lower, (1, 2) => node(3)))
    @test isempty(ipd(:jump_rows, grid, choices([2 3])))
end
