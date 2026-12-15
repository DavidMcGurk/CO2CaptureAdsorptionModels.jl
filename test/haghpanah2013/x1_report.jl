# Tests EB33 and EB25 of docs/plans/haghpanah2013-reproduction-x1-error-budget.md (Sec. 4,
# scripts and configs group, approved 2026-12-04): the raw part of experiments/x1_report.jl
# (W8a) on synthetic run directories with known values, and its smoke config on copies of
# the S1, S2 and EB20 smoke runs. Everything is written under mktempdir(); the reference
# file and the observable map are only read. EB33 also checks noise_floor.csv, which W8a
# lists among the raw outputs, on the same synthetic runs.
#
# Interfaces these tests fix, where the plan and the merge A design name none: the
# columns of every output (the design's Sec. 7.3, with a `note` column in differences.csv
# and peclet.csv and a `role` column in plant.csv); a sequence lists its runs coarse to
# fine and a value of a Newton level whose fallback reached its cap is written without
# differences (question 14 (a)); signed differences (value minus the compared value);
# ratios of step measures as the previous level's over this level's.
#
# Added after the merge A review: a Newton run whose solve did not converge below `tol`
# (css.csv steady row) is not a steady state (D010) and is handled like the cap of
# question 14 (a); a level with no value is written with its reason and no differences;
# a difference from the previous level that skips a level without a usable value names
# the level it is taken from; the difference from the finest level is taken only from the
# sequence's last level; sequences, corners, tolerance sets and the plant check compare
# the full operating point (departures included) and the route settings, a corner noting
# a different Newton `tol`; the run lists `[[fixed_n]]` (plan Sec. 2.3: CV) enter only
# observables.csv; step patterns are the same for breakthroughs whose exit.csv step end
# times agree and for cycles of which neither cycle read was cut (step times of a cycle
# are not recorded), and a comparison of any other pair is discarded; tolerance_choice.csv
# writes each run of a tolerance set against the tightest with atol/30 (question 5 (c));
# d001.csv flags an offset above atol/3; d001.csv, newton_vs_plain.csv and plant.csv carry
# a note.
#
# Added for the decisions during merge A (plan Sec. 7): peclet.csv writes Pe_h at the
# state [peclet] of the report config gives, with its label (M9); plant.csv judges the
# checked entries at atol/3 only and keeps the ratio to the atol (M10); the H7 front widths
# of the map's [[front_widths]] are read from every breakthrough, with the unit of the
# entries their levels come from and no atol, so they enter no atol check (M11);
# observables.csv writes the local slope of the interpolated curve at each point entry
# (M12); tolerance_choice.csv writes whether Newton stalled, that is did not converge
# (M13); the cycle-change rows of noise_floor.csv are labelled a lower bound (M14); the
# near-feed V6 rows of the map are read only where Z N is a face, at any N (M6).
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using TOML: TOML

@isdefined(call_sandbox) || include("../sandbox.jl")

const EB_REPORT_HEADERS = Dict(
    "observables.csv" => [
        "run", "script", "point", "ncells", "max_dt_s", "first_dt_s", "nonlinear_tolerance", "cycle", "id", "value",
        "unit", "slope", "crossings", "startup_crossings", "basis", "note",
    ],
    "differences.csv" => [
        "sequence", "variable", "level", "run", "id", "value", "difference_from_previous", "difference_from_finest",
        "relative_difference_from_finest", "label", "note",
    ],
    "peclet.csv" => ["run", "point", "ncells", "Pe", "Pe_over_2N", "Pe_h", "Pe_h_over_2N", "Pbar", "Tbar", "note"],
    "steps.csv" => [
        "sequence", "run", "ncells", "max_dt_s", "first_dt_s", "report_steps", "count_mean_step_s",
        "time_weighted_step_s", "ratio_count_mean", "ratio_time_weighted", "restart_times_s",
    ],
    "cuts.csv" => ["run", "index", "ministeps", "report_steps", "extra_ministeps", "steady", "frozen"],
    "d001.csv" => [
        "pair", "newton", "plain", "ncells", "max_dt_s", "id", "d001_cycle", "value_d001", "value_last", "value_newton",
        "offset_d001_newton", "offset_d001_last", "offset_last_newton", "atol", "atol_over_3",
        "offset_d001_newton_exceeds_atol_over_3", "note",
    ],
    "newton_vs_plain.csv" => [
        "pair", "id", "value_newton", "value_plain_last", "value_plain_d001", "difference_last", "difference_d001",
        "ministeps_newton", "report_steps", "ministeps_plain_last", "frozen", "note",
    ],
    "noise_floor.csv" => [
        "part", "name", "run", "compared_run", "id", "value", "compared_value", "difference", "cycle", "cycle_change",
        "change_ratio", "note",
    ],
    "plant.csv" => [
        "run", "ncells", "max_dt_s", "id", "role", "value", "finest_value", "difference", "atol", "atol_over_3",
        "ratio_to_atol", "within_atol_over_3", "margin", "ratio_to_margin", "note",
    ],
    "refinement.csv" => [
        "sequence", "variable", "id", "unit", "levels", "h", "h_lower", "cut", "values", "class", "s", "p_fine",
        "p_coarse", "p_used", "capped", "phi_o", "e_d", "gci", "e_ext", "noise", "noise_set", "noise_run", "borrowed",
        "near_noise_floor", "p_fine_tau_min", "p_fine_tau_max", "class_tau_bracket", "slope", "front_distance",
        "near_front", "note",
    ],
    "targets.csv" => [
        "combined", "route", "id", "unit", "class", "atol", "ncells", "max_dt_s", "run", "outside_fine_triples", "e_space",
        "e_time", "e_d", "bar_discretisation", "e_it_solver", "e_it_css", "e_it_css_source", "d001_offset",
        "delta_iter_last", "bar", "missing_parts", "within_atol_over_3", "smallest_pair", "smallest_pair_met",
        "corner_run", "corner_value", "corner_residual", "note",
    ],
    "corners.csv" => [
        "corner", "label", "run", "finest", "combined", "id", "ncells", "max_dt_s", "value", "predicted", "residual", "bar",
        "outside_fine_triples", "note",
    ],
    "css_distance.csv" => [
        "run", "id", "cycle", "window", "lambda", "lambda_ave", "epsilon_iter", "delta_iter", "newton_twin",
        "route_difference", "note",
    ],
    "iterative_error_check.csv" => ["sequence", "id", "part", "delta", "phi_1", "e_ext", "ratio", "limit", "passes", "note"],
    "bed_end.csv" => [
        "run", "cycle", "step", "device", "n_CO2_mocca_mol", "n_CO2_paper_mol", "n_CO2_b_minus_paper_mol", "n_N2_mocca_mol",
        "n_N2_paper_mol", "n_N2_b_minus_paper_mol", "n_backflow_mol", "purity_end_cell", "recovery_end_cell",
    ],
    "replaced_runs.csv" => ["name", "old_run", "new_run", "file", "identical"],
    "tolerance_choice.csv" => [
        "set", "run", "nonlinear_tolerance", "compared_run", "compared_tolerance", "id", "value", "compared_value",
        "difference", "atol", "atol_over_30", "within_atol_over_30", "step_patterns", "newton_converged",
        "newton_stalled", "newton_last_change", "css_tol", "note",
    ],
)

"""
    eb_report_sandbox() -> Module

A fresh module with `experiments/x1_report.jl` included.
"""
function eb_report_sandbox()
    sandbox = Module(gensym(:x1_report))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "x1_report.jl"))
    return sandbox
end

"""
    eb_csv_rows(path::AbstractString) -> NamedTuple

The header and the rows of the comma-separated file at `path`, each row a `Dict` of
column name to field text.
"""
function eb_csv_rows(path::AbstractString)
    lines = readlines(path)
    header = String.(split(first(lines), ','))
    rows = [Dict(zip(header, String.(split(line, ',')))) for line in lines[2:end] if !isempty(line)]
    return (; header, rows)
end

"""
    eb_find(rows::AbstractVector{<:AbstractDict}, keys::Pair...) -> Union{Nothing, Dict{String, String}}

The one row of `rows` whose fields equal each `column => text` of `keys`, or `nothing`
(with a failed test) if there is not exactly one.
"""
function eb_find(rows::AbstractVector{<:AbstractDict}, keys::Pair...)
    found = [row for row in rows if all(row[first(key)] == last(key) for key in keys)]
    @test length(found) == 1
    return length(found) == 1 ? only(found) : nothing
end

# Round-off: the expected values are a few floating-point operations on values of order 1
# to 1e3, as are the script's.
eb_close(field::AbstractString, expected::Real) = isapprox(parse(Float64, field), expected; rtol = 1.0e-10, atol = 1.0e-10)

"""
    eb_value(field::AbstractString, expected::Union{Real, Nothing}) -> Bool

Whether the output `field` holds `expected`: empty for `nothing`, else `eb_close`.
"""
eb_value(field::AbstractString, expected::Union{Real, Nothing}) = expected === nothing ? field == "" : eb_close(field, expected)

# ---- EB33: synthetic run directories ----------------------------------------------

const EB33_MAP_IDS = [
    "v2-y-tau1500", "v2-T-tau1500", "v2-tau-y0.080", "v5-purity", "v6-a-press-z0.10", "v10-uds-purity-n050",
    "v7-energy-pl0.07bar", "v7-purity-min-pl0.07bar", "v7-recovery-min-pl0.07bar", "v11-productivity-pl0.07bar",
]
const EB33_BASE_CYCLE_IDS = ["v5-purity", "v6-a-press-z0.10", "v10-uds-purity-n050"]
const EB33_TABLE6_IDS = ["v7-energy-pl0.07bar", "v7-purity-min-pl0.07bar", "v7-recovery-min-pl0.07bar", "v11-productivity-pl0.07bar"]
const EB33_EXIT_IDS = ["v2-y-tau1500", "v2-T-tau1500", "v2-tau-y0.080"]
# H7 front widths of the map's [[front_widths]] (decision M11): read like the exit rows, but
# not reference entries.
const EB33_H7_IDS = ["h7-width-y0.060-0.120", "h7-width-y0.130-0.145"]
const EB33_H7_LEVELS = Dict("h7-width-y0.060-0.120" => (0.06, 0.12), "h7-width-y0.130-0.145" => (0.13, 0.145))
# [peclet] of the synthetic report config: a state other than the reference one, so that
# the values reach Pe_h (decision M9 sets P̄ = T̄ = 1 in the committed configs).
const EB33_PECLET = Dict{String, Any}("Pbar" => 0.8, "Tbar" => 1.25, "label" => "EB33 synthetic state")
const EB33_PERFORMANCE_COLUMNS = Dict(
    "v5-purity" => "purity", "v10-uds-purity-n050" => "purity", "v7-energy-pl0.07bar" => "E_T_J_per_kg",
    "v7-purity-min-pl0.07bar" => "purity", "v7-recovery-min-pl0.07bar" => "recovery",
    "v11-productivity-pl0.07bar" => "productivity_mol_m3_s",
)
const EB33_STEPS = ("press", "ads", "bd", "evac")
const EB33_CONFIRM = 2          # confirm_cycles of the synthetic Newton runs
const EB33_REPORT_STEPS = 100   # report steps per cycle written into timing.csv and css.csv
const EB33_CSS_TOL = 1.0e-9     # [css] tol of the synthetic Newton runs
const EB33_DURATION = 2000.0    # s, duration of the synthetic breakthroughs

"""
    eb33_runs(atol_purity::Real, atol_recovery::Real) -> Vector{NamedTuple}

The synthetic runs of EB33: seven breakthroughs (a sequence in N whose middle level `bt_n40`
has no crossing of y_CO2 = 0.08, one in the step, a corner, and a tolerance set whose
last run has one more step); base-case plain and Newton cycles at N = 25, 30 and 50, a plain cycle at N = 75 named
only as a fixed-N run (set CV),
with a Newton level at N = 30 whose solve did not converge, one at N = 40 whose fallback
reaches its cap and a frozen Newton level at N = 50 whose fallback converges; a Newton
run at N = 50 with another `tol` (a corner); a Newton tolerance set at N = 25 whose
loosest run did not converge, and a plain tolerance set at N = 50 whose last cycles are
both cut; and at the Table 6 row at 0.07 bar three Newton runs, one not converged, and a
plain run with a D001 cycle and a cut. The Newton run `tn25` differs from `tn50` in
purity by `atol_purity/6` and in recovery by `atol_recovery/2`, so that the plant check
passes one third and the whole atol for the first and only the whole atol for the
second. Optional fields: `converged` (default true), `css_tol` (default `EB33_CSS_TOL`),
`departures` (default none) and `extra_t` (exit times added to a breakthrough's steps).
"""
function eb33_runs(atol_purity::Real, atol_recovery::Real)
    none = Dict{String, Float64}()
    return NamedTuple[
        (; id = "bt_n25", route = :breakthrough, point = :base, ncells = 25, max_dt = 0.5, tol = 1.0e-6, t_f = 1481.0, a = 0.1, ministeps = [10, 10]),
        (; id = "bt_n40", route = :breakthrough, point = :base, ncells = 40, max_dt = 0.5, tol = 1.0e-6, t_f = 2500.0, a = 0.1, ministeps = [10, 10]),
        (; id = "bt_n50", route = :breakthrough, point = :base, ncells = 50, max_dt = 0.5, tol = 1.0e-6, t_f = 1489.0, a = 0.11, ministeps = [10, 10]),
        (; id = "bt_n50_dt1", route = :breakthrough, point = :base, ncells = 50, max_dt = 1.0, tol = 1.0e-6, t_f = 1473.0, a = 0.105, ministeps = [10, 10]),
        (; id = "bt_corner", route = :breakthrough, point = :base, ncells = 10, max_dt = 2.0, tol = 1.0e-6, t_f = 1452.0, a = 0.09, ministeps = [10, 10]),
        (; id = "bt_n50_tight", route = :breakthrough, point = :base, ncells = 50, max_dt = 0.5, tol = 1.0e-8, t_f = 1491.0, a = 0.111, ministeps = [10, 10]),
        (; id = "bt_n50_tighter", route = :breakthrough, point = :base, ncells = 50, max_dt = 0.5, tol = 1.0e-10, t_f = 1492.0, a = 0.112, ministeps = [10, 11], extra_t = [1005.0]),
        (; id = "cp25", route = :plain, point = :base, ncells = 25, max_dt = 1.0, tol = 1.0e-8, cycles = 6, offset = 0.0, errors = fill(1.0, 6), extra = none, cut_cycle = 0),
        (; id = "cp30", route = :plain, point = :base, ncells = 30, max_dt = 1.0, tol = 1.0e-8, cycles = 6, offset = 0.125, errors = fill(1.0, 6), extra = none, cut_cycle = 0),
        (; id = "cp50", route = :plain, point = :base, ncells = 50, max_dt = 1.0, tol = 1.0e-8, cycles = 6, offset = 0.25, errors = fill(1.0, 6), extra = none, cut_cycle = 0),
        (; id = "cv75", route = :plain, point = :base, ncells = 75, max_dt = 1.0, tol = 1.0e-8, cycles = 6, offset = 0.5, errors = fill(1.0, 6), extra = none, cut_cycle = 0),
        (; id = "cp50_cut", route = :plain, point = :base, ncells = 50, max_dt = 1.0, tol = 1.0e-8, cycles = 6, offset = 0.375, errors = fill(1.0, 6), extra = none, cut_cycle = 6),
        (; id = "cp50_cut_tight", route = :plain, point = :base, ncells = 50, max_dt = 1.0, tol = 1.0e-10, cycles = 6, offset = 0.4375, errors = fill(1.0, 6), extra = none, cut_cycle = 6),
        (; id = "cn25", route = :newton, point = :base, ncells = 25, max_dt = 1.0, tol = 1.0e-8, offset = 0.0, frozen = false, fallback_changes = Float64[], extra = none),
        (; id = "cn25_loose", route = :newton, point = :base, ncells = 25, max_dt = 1.0, tol = 1.0e-6, offset = 0.03125, frozen = false, fallback_changes = Float64[], extra = none, converged = false),
        (; id = "cn25_tight", route = :newton, point = :base, ncells = 25, max_dt = 1.0, tol = 1.0e-10, offset = 1.0e-6, frozen = false, fallback_changes = Float64[], extra = none),
        (; id = "cn30", route = :newton, point = :base, ncells = 30, max_dt = 1.0, tol = 1.0e-8, offset = 0.0625, frozen = false, fallback_changes = Float64[], extra = none, converged = false),
        (; id = "cn40", route = :newton, point = :base, ncells = 40, max_dt = 1.0, tol = 1.0e-8, offset = 0.125, frozen = true, fallback_changes = [1.0e-5, 1.0e-6, 1.0e-7], extra = none),
        (; id = "cn50", route = :newton, point = :base, ncells = 50, max_dt = 1.0, tol = 1.0e-8, offset = 0.25, frozen = true, fallback_changes = [1.0e-5, 1.0e-10], extra = none),
        (; id = "cn50_csstol8", route = :newton, point = :base, ncells = 50, max_dt = 1.0, tol = 1.0e-8, offset = 0.3125, frozen = false, fallback_changes = Float64[], extra = none, css_tol = 1.0e-8),
        (; id = "tn25", route = :newton, point = :table6, ncells = 25, max_dt = 1.0, tol = 1.0e-8, offset = 1.5, frozen = false, fallback_changes = Float64[], extra = Dict("purity" => atol_purity / 6, "recovery" => atol_recovery / 2, "E_T_J_per_kg" => 1.0)),
        (; id = "tn30", route = :newton, point = :table6, ncells = 30, max_dt = 1.0, tol = 1.0e-8, offset = 1.25, frozen = false, fallback_changes = Float64[], extra = none, converged = false),
        (; id = "tn50", route = :newton, point = :table6, ncells = 50, max_dt = 1.0, tol = 1.0e-8, offset = 1.5, frozen = false, fallback_changes = Float64[], extra = none),
        (; id = "tp25", route = :plain, point = :table6, ncells = 25, max_dt = 1.0, tol = 1.0e-8, cycles = 8, offset = 2.0, errors = [5.0, 2.0, 0.4, 0.3, 0.2, 0.1, 0.05, 0.6], extra = none, cut_cycle = 8),
    ]
end

"""
    eb33_refused_runs() -> Vector{NamedTuple}

Synthetic runs that only the refused report configs of EB33 name: a Newton run at the MPC
point (the Table 6 row with an `operating.t_ads` departure, set TM) and a plain cycle of 4
cycles (a K7 probe's length) beside the 6 of `cp50`.
"""
function eb33_refused_runs()
    none = Dict{String, Float64}()
    return NamedTuple[
        (; id = "tm25", route = :newton, point = :table6, ncells = 25, max_dt = 1.0, tol = 1.0e-8, offset = 1.5, frozen = false, fallback_changes = Float64[], extra = none, departures = Dict("operating" => Dict("t_ads" => 0.9))),
        (; id = "cp50_4cycles", route = :plain, point = :base, ncells = 50, max_dt = 1.0, tol = 1.0e-8, cycles = 4, offset = 0.25, errors = fill(1.0, 4), extra = none, cut_cycle = 0),
    ]
end

eb33_parameters(run::NamedTuple) = run.point === :base ? haghpanah2013_parameters() : haghpanah2013_parameters(table6_operating(7000.0))
eb33_point(run::NamedTuple) = run.point === :base ? "base" : "table6_007"
eb33_script(run::NamedTuple) = Dict(:breakthrough => "breakthrough", :plain => "cycle", :newton => "css_cycle")[run.route]
eb33_converged(run::NamedTuple) = get(run, :converged, true)
eb33_css_tol(run::NamedTuple) = get(run, :css_tol, EB33_CSS_TOL)

"""
    eb33_last_change(run::NamedTuple) -> Float64

The cycle change of the steady row (the last history entry) of a synthetic Newton run:
below `tol` when it converged, above it when not.
"""
eb33_last_change(run::NamedTuple) = eb33_converged(run) ? 1.0e-10 : 1.0e-6

"""
    eb33_front(t::Real, t_f::Real) -> Real

The synthetic exit y_CO2 at `t` (s) of a front centred at `t_f` (s): 0, then a ramp of
200 s to 0.16.
"""
eb33_front(t::Real, t_f::Real) = 0.16 * clamp((t - (t_f - 100)) / 200, 0.0, 1.0)

"""
    eb33_T(t::Real, a::Real, T_feed::Real) -> Real

The synthetic exit temperature at `t` (s), K: T_feed (1 + a t/2000 s).
"""
eb33_T(t::Real, a::Real, T_feed::Real) = T_feed * (1 + a * t / 2000)

"""
    eb33_front_slope(t::Real, t_f::Real) -> Real

The slope of `eb33_front` (s⁻¹) on the sample segment that starts at `t` (s): 0.16/200 s on
the ramp, 0 off it. The samples are 10 s apart and the ramp's ends are not samples here.
"""
eb33_front_slope(t::Real, t_f::Real) = (t_f - 100 <= t < t_f + 100) ? 0.16 / 200 : 0.0

"""
    eb33_newton_cycles(run::NamedTuple) -> NamedTuple

The cycles of a synthetic Newton run: `all` (0, the confirmation cycles 1 to 2C and the
fallback cycles), the `fallback` outcome (`none`, `converged` or `cap`) and `read`, the
cycle whose values the report reads.
"""
function eb33_newton_cycles(run::NamedTuple)
    n_fallback = length(run.fallback_changes)
    fallback = !run.frozen ? "none" : (last(run.fallback_changes) < EB33_CSS_TOL ? "converged" : "cap")
    read = fallback == "converged" ? 2 * EB33_CONFIRM + n_fallback : 0
    return (; all = collect(0:(2 * EB33_CONFIRM + n_fallback)), fallback, read)
end

"""
    eb33_excluded(run::NamedTuple) -> Bool

Whether the report keeps the values of `run` out of every comparison: a Newton run whose
solve did not converge (D010), or whose fallback reached its cap (question 14 (a)).
"""
eb33_excluded(run::NamedTuple) = run.route === :newton && (!eb33_converged(run) || eb33_newton_cycles(run).fallback == "cap")

"""
    eb33_performance(run::NamedTuple, cycle::Integer, column::AbstractString, header::AbstractVector{<:AbstractString}) -> Float64

The synthetic `performance.csv` value of `column` in `cycle` of `run`: the column's index
plus cycle/8 (or, for a plain run with a field `rho`, minus rho^cycle) plus the run's offset, plus 0.5 on the Newton route and the run's extra for
the column; a plain run's `css_error_percent` is its error of that cycle.
"""
function eb33_performance(run::NamedTuple, cycle::Integer, column::AbstractString, header::AbstractVector{<:AbstractString})
    run.route === :plain && column == "css_error_percent" && return run.errors[cycle]
    newton = run.route === :newton ? 0.5 : 0.0
    # Optional `rho` (W8b's EB24): a plain run approaching its steady value geometrically.
    trend = (run.route === :plain && haskey(run, :rho)) ? -run.rho^cycle : cycle / 8
    return findfirst(==(column), header) + trend + run.offset + newton + get(run.extra, column, 0.0)
end

"""
    eb33_slope(run::NamedTuple, cycle::Integer, step::Integer) -> Float64

The slope s of the synthetic step-end temperature T = T_feed (1 + s Z) of `run` at the
end of step `step` (1 to 4) of `cycle`.
"""
eb33_slope(run::NamedTuple, cycle::Integer, step::Integer) =
    0.01 * step + run.offset + cycle / 64 + (run.route === :newton ? 0.5 : 0.0)

"""
    eb33_write_csv(path::AbstractString, header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> String

Write a comma-separated file with `header` and one line per row of `rows`; return `path`.
"""
function eb33_write_csv(path::AbstractString, header::AbstractVector{<:AbstractString}, rows::AbstractVector)
    open(path, "w") do io
        println(io, join(header, ','))
        for row in rows
            println(io, join((string(field) for field in row), ','))
        end
    end
    return path
end

"""
    eb33_timing(index::Integer, ministeps::Integer, report_steps::Integer) -> Vector{Any}

A `timing.csv` row with the counts `ministeps` and `report_steps`.
"""
eb33_timing(index::Integer, ministeps::Integer, report_steps::Integer) = Any[index, 1.0, 0.0, 0.0, 0.0, 1000, ministeps, report_steps, 1000000]

"""
    eb33_profile_rows(run::NamedTuple, cycle::Integer, T_feed::Real) -> Vector{Vector{Any}}

The `step_end_profiles.csv` rows of `run` in `cycle`: per step, the cell centres with the
linear temperature of `eb33_slope`.
"""
function eb33_profile_rows(run::NamedTuple, cycle::Integer, T_feed::Real)
    rows = Vector{Any}[]
    for (i, step) in enumerate(EB33_STEPS), Z in cell_centres(run.ncells)
        push!(rows, Any[cycle, step, Z, 0.1 * Z, 1 - 0.1 * Z, T_feed * (1 + eb33_slope(run, cycle, i) * Z), 1.0e5, 1.0, 2.0])
    end
    return rows
end

"""
    eb33_write_run(root::AbstractString, run::NamedTuple, header::AbstractVector{<:AbstractString}) -> String

Write the synthetic run directory of `run` under `root`, in the formats of
experiments/breakthrough.jl, cycle.jl and css_cycle.jl: `config.toml`, a finished
`provenance.toml`, the outputs and `timing.csv`. Return the directory.
"""
function eb33_write_run(root::AbstractString, run::NamedTuple, header::AbstractVector{<:AbstractString})
    directory = mkpath(joinpath(root, run.id))
    T_feed = eb33_parameters(run).column.T_feed
    case = run.point === :base ? Dict("spec" => "haghpanah2013", "parameter_set" => "base") :
        Dict("spec" => "haghpanah2013", "parameter_set" => "table6", "P_L" => 7000.0)
    numerics = Dict{String, Any}(
        "ncells" => run.ncells, "max_dt" => run.max_dt, "first_dt" => 0.05 * run.max_dt, "keep_step_pattern" => false,
        "nonlinear_tolerance" => run.tol,
    )
    config = Dict{String, Any}(
        "seed" => 1, "case" => case, "numerics" => numerics,
        "execution" => Dict("julia_threads" => 1, "blas_threads" => 1),
        "departures" => get(run, :departures, Dict{String, Any}()),
    )
    profile_header = ["cycle"; "step"; ["Z", "y_CO2", "y_N2", "T_K", "P_Pa", "q_CO2_mol_m3", "q_N2_mol_m3"]]
    timing_header = ["index", "wall_s", "compile_s", "recompile_s", "gc_s", "bytes", "ministeps", "report_steps", "maxrss_bytes"]
    R = EB33_REPORT_STEPS
    if run.route === :breakthrough
        numerics["duration"], numerics["chunk_duration"] = EB33_DURATION, 1000.0
        t = sort!([collect(10.0:10.0:EB33_DURATION); get(run, :extra_t, Float64[])])
        exit = [Any[x, eb33_front(x, run.t_f), 1 - eb33_front(x, run.t_f), eb33_T(x, run.a, T_feed), 1.0e5, 0.1, 1.0] for x in t]
        eb33_write_csv(joinpath(directory, "exit.csv"), ["t_s", "y_CO2", "y_N2", "T_K", "P_Pa", "F_mol_s", "v_over_v0"], exit)
        eb33_write_csv(joinpath(directory, "timing.csv"), timing_header, [eb33_timing(k, m, 10) for (k, m) in enumerate(run.ministeps)])
    elseif run.route === :plain
        numerics["cycles"] = run.cycles
        config["outputs"] = Dict("profile_every" => run.cycles)
        performance = [Any[k; [eb33_performance(run, k, column, header) for column in header]] for k in 1:run.cycles]
        eb33_write_csv(joinpath(directory, "performance.csv"), ["cycle"; header], performance)
        eb33_write_csv(joinpath(directory, "step_end_profiles.csv"), profile_header, eb33_profile_rows(run, run.cycles, T_feed))
        css = [Any[k, k == 1 ? "" : 0.5^k, something(css_reached(run.errors[1:k]), "")] for k in 1:run.cycles]
        eb33_write_csv(joinpath(directory, "css.csv"), ["cycle", "cycle_change", "d001_cycle"], css)
        timing = [eb33_timing(k, k == run.cut_cycle ? R + 1 : R, R) for k in 1:run.cycles]
        eb33_write_csv(joinpath(directory, "timing.csv"), timing_header, timing)
    else
        C = EB33_CONFIRM
        config["css"] = Dict{String, Any}(
            "method" => "newton", "tol" => eb33_css_tol(run), "handover" => 3, "krylov" => "auto", "coarse_cells" => 40,
            "max_cycles" => 500, "warm_start" => false, "confirm_cycles" => C, "confirm_nonlinear_tolerance" => run.tol,
            "fallback_max_cycles" => 3,
        )
        cycles = eb33_newton_cycles(run)
        n_newton = run.frozen ? R + 2 : R
        performance = [Any[k; [eb33_performance(run, k, column, header) for column in header]] for k in cycles.all]
        eb33_write_csv(joinpath(directory, "performance.csv"), ["cycle"; header], performance)
        profiled = [0:(2C); run.frozen ? [last(cycles.all)] : Int[]]
        profiles = reduce(vcat, [eb33_profile_rows(run, k, T_feed) for k in profiled])
        eb33_write_csv(joinpath(directory, "step_end_profiles.csv"), profile_header, profiles)
        last_change = eb33_last_change(run)
        css = Vector{Any}[Any["history", 1, "", 0.01, "", "", "", "", "", ""], Any["history", 2, "", last_change, "", "", "", "", "", ""]]
        newton_steps, scheduled = [4.0e-11, 2.0e-11], [9.0e-11, 3.0e-11]
        for k in 1:C
            push!(css, Any["confirm_newton_steps", k, k, newton_steps[k], n_newton, n_newton, "", "", "", ""])
        end
        for k in 1:C
            push!(css, Any["confirm_scheduled", k, C + k, scheduled[k], R, R, "", "", "", ""])
        end
        for (k, change) in enumerate(run.fallback_changes)
            push!(css, Any["fallback", k, 2C + k, change, R, R, "", "", "", ""])
        end
        push!(css, Any["steady", "", 0, last_change, n_newton, R, eb33_converged(run), 7, run.frozen, cycles.fallback])
        css_header = ["phase", "index", "cycle", "cycle_change", "ministeps", "report_steps", "converged", "iterations", "frozen", "fallback"]
        eb33_write_csv(joinpath(directory, "css.csv"), css_header, css)
        timing = [[eb33_timing(0, n_newton, R)]; [eb33_timing(k, n_newton, n_newton) for k in 1:C]; [eb33_timing(k, R, R) for k in (C + 1):last(cycles.all)]]
        eb33_write_csv(joinpath(directory, "timing.csv"), timing_header, timing)
    end
    open(io -> TOML.print(io, config), joinpath(directory, "config.toml"), "w")
    provenance = Dict{String, Any}(
        "commit" => "synthetic", "seed" => 1, "start_time" => "2026-12-04T00:00:00.000Z",
        "end_time" => "2026-12-04T00:00:01.000Z", "departures" => Any[],
    )
    open(io -> TOML.print(io, provenance), joinpath(directory, "provenance.toml"), "w")
    return directory
end

"""
    eb33_expected(run::NamedTuple, id::AbstractString, header::AbstractVector{<:AbstractString}; cycle::Union{Integer, Nothing} = nothing) -> Union{Float64, Nothing}

The value the report must read for `id` from the synthetic `run`: the exit values in
closed form (τ = t v_0/L), `nothing` for a crossing the run does not reach; performance and
profile values at `cycle`, by default the cycle the route defines (the last cycle, or the
D001 cycle for a Table 6 row of a plain run; the steady cycle, or the converged
fallback's last cycle, of a Newton run).
"""
function eb33_expected(
        run::NamedTuple, id::AbstractString, header::AbstractVector{<:AbstractString};
        cycle::Union{Integer, Nothing} = nothing,
    )
    p = eb33_parameters(run)
    v0_over_L = p.operating.v_feed / p.column.L
    T_feed = p.column.T_feed
    id == "v2-y-tau1500" && return eb33_front(1500 / v0_over_L, run.t_f)
    id == "v2-T-tau1500" && return eb33_T(1500 / v0_over_L, run.a, T_feed) / T_feed
    # y_CO2 = 0.08 at t_f, on the ramp, if the run lasts that long.
    id == "v2-tau-y0.080" && return run.t_f <= EB33_DURATION ? run.t_f * v0_over_L : nothing
    if id in EB33_H7_IDS
        # Both levels on the ramp of 0.16 over 200 s, if the run reaches it.
        low, high = EB33_H7_LEVELS[id]
        return run.t_f <= EB33_DURATION ? 200 * (high - low) / 0.16 * v0_over_L : nothing
    end
    if cycle === nothing
        cycle = if run.route === :newton
            eb33_newton_cycles(run).read
        elseif id in EB33_TABLE6_IDS
            css_reached(run.errors)
        else
            run.cycles
        end
    end
    id == "v6-a-press-z0.10" && return 1 + eb33_slope(run, cycle, 1) * 0.1
    return eb33_performance(run, cycle, EB33_PERFORMANCE_COLUMNS[id], header)
end

"""
    eb33_slope_expected(run::NamedTuple, id::AbstractString; cycle::Union{Integer, Nothing} = nothing) -> Union{Float64, Nothing}

The local slope the report must write for `id` of `run` (decision M12): per unit τ at a
value at τ (the slope in s⁻¹ times L/v_0), per unit Z at a profile point, `nothing` for
every other row; the cycle as in `eb33_expected`.
"""
function eb33_slope_expected(run::NamedTuple, id::AbstractString; cycle::Union{Integer, Nothing} = nothing)
    p = eb33_parameters(run)
    L_over_v0 = p.column.L / p.operating.v_feed
    t = 1500 * L_over_v0
    id == "v2-y-tau1500" && return eb33_front_slope(t, run.t_f) * L_over_v0
    id == "v2-T-tau1500" && return run.a / 2000 * L_over_v0
    if id == "v6-a-press-z0.10"
        cycle = something(cycle, run.route === :newton ? eb33_newton_cycles(run).read : run.cycles)
        return eb33_slope(run, cycle, 1)
    end
    return nothing
end

"""
    eb33_ids(run::NamedTuple) -> Vector{String}

The ids of the synthetic map that apply to `run`: the exit rows and the H7 front widths to
a breakthrough; at the base case V5, V6 (N ≥ 25) and v10-uds at N = 50; at the Table 6 row
the V7 and V11 rows.
"""
function eb33_ids(run::NamedTuple)
    run.route === :breakthrough && return [EB33_EXIT_IDS; EB33_H7_IDS]
    run.point === :table6 && return EB33_TABLE6_IDS
    return run.ncells == 50 ? EB33_BASE_CYCLE_IDS : EB33_BASE_CYCLE_IDS[1:2]
end

"""
    eb33_schedule(run::NamedTuple) -> Vector{Float64}

The report steps (s) of `run`'s schedule, from `Mocca.cycle_schedule` of a process built
here with the run's settings: the whole breakthrough of 2000 s, or one cycle.
"""
function eb33_schedule(run::NamedTuple)
    p = eb33_parameters(run)
    settings = (; ncells = run.ncells, max_dt = run.max_dt, first_dt = 0.05 * run.max_dt, keep_step_pattern = false)
    process = run.route === :breakthrough ? breakthrough_process(p; duration = EB33_DURATION, settings...) : cycle_process(p; settings...)
    return Mocca.cycle_schedule(process)[2]
end

"""
    eb33_step_patterns(run::NamedTuple, compared::NamedTuple) -> String

Whether the steps behind the values of two synthetic runs of one tolerance set are the
same: for breakthroughs, `same` when their exit.csv step end times agree, else `differ`;
for cycles, from the ministeps and report steps of the cycle read, `differ` when they
differ, `same` when neither was cut, else `not verified`.
"""
function eb33_step_patterns(run::NamedTuple, compared::NamedTuple)
    if run.route === :breakthrough
        return get(run, :extra_t, Float64[]) == get(compared, :extra_t, Float64[]) ? "same" : "differ"
    end
    cut(r::NamedTuple) = r.route === :plain ? r.cut_cycle == r.cycles : (r.frozen && eb33_newton_cycles(r).fallback != "converged")
    cut(run) == cut(compared) || return "differ"
    return cut(run) ? "not verified" : "same"
end

"""
    eb33_differences(rows::AbstractVector, sequences::AbstractVector, by_id::AbstractDict, header::AbstractVector{<:AbstractString}) -> Int

The EB33 checks of the sequence rows of `differences.csv` for `sequences`, each
`(name, variable, run ids)`; return the number of rows checked. A level with no value is
written with its reason and no differences; an excluded level (`eb33_excluded`) without
differences; any other level against the last earlier level with a usable value, naming
that level when it is not the one before, and against the sequence's last level, or
with no difference from the finest level, naming it, when that has no usable value.
"""
function eb33_differences(
        rows::AbstractVector, sequences::AbstractVector, by_id::AbstractDict, header::AbstractVector{<:AbstractString},
    )
    count = 0
    for (name, variable, ids) in sequences
        levels = [by_id[id] for id in ids]
        for id in unique(reduce(vcat, eb33_ids.(levels)))
            present = [run for run in levels if id in eb33_ids(run)]
            finest_run = last(present)
            finest = eb33_excluded(finest_run) ? nothing : eb33_expected(finest_run, id, header)
            previous = nothing
            for (k, run) in enumerate(present)
                count += 1
                row = eb_find(rows, "sequence" => name, "run" => run.id, "id" => id)
                row === nothing && continue
                value = eb33_expected(run, id, header)
                @test row["variable"] == variable
                @test parse(Float64, row["level"]) == (variable == "ncells" ? run.ncells : run.max_dt)
                @test eb_value(row["value"], value)
                @test row["label"] == "not an error estimate"
                if value === nothing
                    # No value at this level: its reason, and no differences.
                    @test row["difference_from_previous"] == row["difference_from_finest"] == ""
                    @test row["relative_difference_from_finest"] == ""
                    @test occursin("crossing", row["note"])
                    continue
                end
                if eb33_excluded(run)
                    # Question 14 (a), or a Newton solve that did not converge (D010): not in the sequence.
                    @test row["difference_from_previous"] == row["difference_from_finest"] == ""
                    @test row["relative_difference_from_finest"] == ""
                    @test occursin(eb33_converged(run) ? "question 14 (a)" : "not converged", row["note"])
                    continue
                end
                bridged = previous !== nothing && previous.run !== present[k - 1]
                if previous === nothing
                    @test row["difference_from_previous"] == ""
                else
                    @test eb_close(row["difference_from_previous"], value - previous.value)
                end
                bridged && @test occursin(previous.run.id, row["note"])
                if finest === nothing
                    @test row["difference_from_finest"] == row["relative_difference_from_finest"] == ""
                    @test occursin(finest_run.id, row["note"])
                else
                    @test eb_close(row["difference_from_finest"], value - finest)
                    # No relative difference from a finest value of 0 (y_CO2 before the front).
                    @test iszero(finest) ? row["relative_difference_from_finest"] == "" :
                        eb_close(row["relative_difference_from_finest"], (value - finest) / finest)
                end
                (!bridged && finest !== nothing) && @test row["note"] == ""
                previous = (; run, value)
            end
        end
    end
    return count
end

"""
    eb33_refused(sandbox::Module, root::AbstractString, config::AbstractDict, words::AbstractVector{<:AbstractString}) -> Nothing

Check that `main` refuses the report config `config` (written under mktempdir()) with an
`ArgumentError` naming each of `words`, and makes no run directory in `root`.
"""
function eb33_refused(sandbox::Module, root::AbstractString, config::AbstractDict, words::AbstractVector{<:AbstractString})
    path = joinpath(mktempdir(), "x1_report_refused.toml")
    open(io -> TOML.print(io, config), path, "w")
    before = sort(readdir(root))
    message = try
        withenv(() -> call_sandbox(sandbox, :main, path), "RESULTS_ROOT" => root)
        nothing
    catch caught
        caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
    end
    @test message !== nothing
    message === nothing || @test all(word -> occursin(word, message), words)
    @test sort(readdir(root)) == before
    return nothing
end

@testset "EB33: x1_report.jl raw part on synthetic run directories equals the constructed values [X1 plan W8a, Sec. 2.4-2.9; decision 1; questions 5 (c), 11, 14; D010]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    common = Module(gensym(:common))
    Base.include(common, joinpath(repository, "experiments", "common", "haghpanah2013.jl"))
    header = sandbox_global(common, :PERFORMANCE_HEADER)
    reference_path = joinpath(repository, "test", "reference", "haghpanah2013.toml")
    reference = Dict(entry.id => entry for entry in load_reference(reference_path))
    runs = eb33_runs(reference["v7-purity-min-pl0.07bar"].atol, reference["v7-recovery-min-pl0.07bar"].atol)
    by_id = Dict(run.id => run for run in [runs; eb33_refused_runs()])

    inputs = mktempdir()
    full_map = TOML.parsefile(joinpath(repository, "tools", "x1_observables.toml"))
    map_rows = [row for row in full_map["observables"] if row["id"] in EB33_MAP_IDS]
    @test sort([row["id"] for row in map_rows]) == sort(EB33_MAP_IDS)
    width_rows = [row for row in get(full_map, "front_widths", Any[]) if row["id"] in EB33_H7_IDS]
    @test sort([row["id"] for row in width_rows]) == sort(EB33_H7_IDS)
    map_path = joinpath(inputs, "observables.toml")
    open(io -> TOML.print(io, Dict("observables" => map_rows, "front_widths" => width_rows, "not_covered" => Any[], "startup_tau" => full_map["startup_tau"])), map_path, "w")

    root = mktempdir()
    foreach(run -> eb33_write_run(root, run, header), [runs; eb33_refused_runs()])
    report_config = Dict{String, Any}(
        "seed" => 1,
        "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => 1),
        "inputs" => Dict("observable_map" => map_path, "reference_file" => reference_path),
        "sequences" => [
            Dict("name" => "BN", "variable" => "ncells", "runs" => ["bt_n25", "bt_n40", "bt_n50"]),
            Dict("name" => "BN_short", "variable" => "ncells", "runs" => ["bt_n25", "bt_n40"]),
            Dict("name" => "BT", "variable" => "max_dt", "runs" => ["bt_n50_dt1", "bt_n50"]),
            Dict("name" => "CN_plain", "variable" => "ncells", "runs" => ["cp25", "cp30", "cp50"]),
            Dict("name" => "CN_newton", "variable" => "ncells", "runs" => ["cn25", "cn30", "cn40", "cn50"]),
        ],
        "fixed_n" => [Dict("name" => "CV", "runs" => ["cv75"])],
        "corners" => [
            Dict("name" => "BC", "label" => "combined-error check", "run" => "bt_corner", "finest" => "bt_n50"),
            Dict("name" => "CC_tol", "label" => "Newton tol check", "run" => "cn25", "finest" => "cn50_csstol8"),
        ],
        "newton_plain" => [
            Dict("name" => "pair25", "newton" => "cn25", "plain" => "cp25"),
            Dict("name" => "pair30", "newton" => "cn30", "plain" => "cp30"),
            Dict("name" => "pair50", "newton" => "cn50", "plain" => "cp50"),
            Dict("name" => "pair_t25", "newton" => "tn25", "plain" => "tp25"),
        ],
        "tolerance_sets" => [
            Dict("name" => "FP_bt", "runs" => ["bt_n50", "bt_n50_tight", "bt_n50_tighter"]),
            Dict("name" => "FP_newton", "runs" => ["cn25_loose", "cn25", "cn25_tight"]),
            Dict("name" => "FP_plain", "runs" => ["cp50_cut", "cp50_cut_tight"]),
        ],
        "noise_floor" => Dict("last_cycles" => 3),
        "peclet" => EB33_PECLET,
        "plant" => Dict(
            "entries" => ["v7-purity-min-pl0.07bar", "v7-recovery-min-pl0.07bar"], "reported" => ["v7-energy-pl0.07bar"],
            "runs" => ["tn25", "tn30"], "finest" => "tn50", "margin" => "",
        ),
    )
    config_path = joinpath(inputs, "x1_report_eb33.toml")
    open(io -> TOML.print(io, report_config), config_path, "w")

    sandbox = eb_report_sandbox()
    directory = withenv(() -> call_sandbox(sandbox, :main, config_path), "RESULTS_ROOT" => root)
    @test isdir(directory)
    @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
    tables = Dict(file => eb_csv_rows(joinpath(directory, file)) for file in keys(EB_REPORT_HEADERS))
    @testset "$file header" for file in sort!(collect(keys(EB_REPORT_HEADERS)))
        @test tables[file].header == EB_REPORT_HEADERS[file]
    end
    # The runs the report config names, every one of the synthetic runs but the refused ones.
    @test sort(TOML.parsefile(joinpath(directory, "inputs.toml"))["runs"]) == sort([run.id for run in runs])

    @testset "observables.csv" begin
        rows = tables["observables.csv"].rows
        @test length(rows) == sum(length(eb33_ids(run)) for run in runs)
        for run in runs, id in eb33_ids(run)
            row = eb_find(rows, "run" => run.id, "id" => id)
            row === nothing && continue
            expected = eb33_expected(run, id, header)
            @test eb_value(row["value"], expected)
            expected === nothing && @test occursin("crossing", row["note"])
            @test row["script"] == eb33_script(run)
            @test row["point"] == eb33_point(run)
            @test parse(Int, row["ncells"]) == run.ncells
            @test parse(Float64, row["max_dt_s"]) == run.max_dt
            @test eb_close(row["first_dt_s"], 0.05 * run.max_dt)
            @test parse(Float64, row["nonlinear_tolerance"]) == run.tol
            # A front width has the unit of the τ entries its levels come from (all "1").
            @test row["unit"] == (id in EB33_H7_IDS ? reference["v2-tau-y0.060"].unit : reference[id].unit)
            @test row["basis"] == (id == "v11-productivity-pl0.07bar" ? "M5 (a)" : "")
            expected_crossings = if id == "v2-tau-y0.080"
                expected === nothing ? "0" : "1"
            elseif id in EB33_H7_IDS
                expected === nothing ? "0 0" : "1 1"
            else
                ""
            end
            @test row["crossings"] == expected_crossings
            # Decision M35: no synthetic exit crosses a level before startup_tau.
            @test row["startup_crossings"] == replace(expected_crossings, "1" => "0")
            # Decision M12: the local slope at a point entry, else empty.
            @test eb_value(row["slope"], eb33_slope_expected(run, id))
            expected_cycle = if run.route === :breakthrough
                ""
            elseif run.route === :newton
                string(eb33_newton_cycles(run).read)
            else
                string(id in EB33_TABLE6_IDS ? css_reached(run.errors) : run.cycles)
            end
            @test row["cycle"] == expected_cycle
            # A Newton solve that did not converge is labelled where its values are written.
            (run.route === :newton && !eb33_converged(run)) && @test occursin("not converged", row["note"])
        end
        # The frozen levels say how they were read: the fallback's last cycle, or excluded at the cap.
        @test occursin("question 14 (b)", eb_find(rows, "run" => "cn50", "id" => "v5-purity")["note"])
        @test occursin("question 14 (a)", eb_find(rows, "run" => "cn40", "id" => "v5-purity")["note"])
        @test eb_find(rows, "run" => "cn25", "id" => "v5-purity")["note"] == ""
    end

    @testset "differences.csv" begin
        rows = tables["differences.csv"].rows
        sequences = [
            ("BN", "ncells", ["bt_n25", "bt_n40", "bt_n50"]), ("BN_short", "ncells", ["bt_n25", "bt_n40"]),
            ("BT", "max_dt", ["bt_n50_dt1", "bt_n50"]), ("CN_plain", "ncells", ["cp25", "cp30", "cp50"]),
            ("CN_newton", "ncells", ["cn25", "cn30", "cn40", "cn50"]),
        ]
        count = eb33_differences(rows, sequences, by_id, header)
        # The bridged and finest-less cases are present at all.
        @test occursin("bt_n25", eb_find(rows, "sequence" => "BN", "run" => "bt_n50", "id" => "v2-tau-y0.080")["note"])
        @test occursin("cn25", eb_find(rows, "sequence" => "CN_newton", "run" => "cn50", "id" => "v5-purity")["note"])
        @test occursin("bt_n40", eb_find(rows, "sequence" => "BN_short", "run" => "bt_n25", "id" => "v2-tau-y0.080")["note"])
        for (corner, label, run_id, finest_id) in (
                ("BC", "combined-error check", "bt_corner", "bt_n50"), ("CC_tol", "Newton tol check", "cn25", "cn50_csstol8"),
            )
            for id in eb33_ids(by_id[run_id])
                count += 1
                row = eb_find(rows, "sequence" => corner, "run" => run_id, "id" => id)
                row === nothing && continue
                value, finest = eb33_expected(by_id[run_id], id, header), eb33_expected(by_id[finest_id], id, header)
                @test row["variable"] == label
                @test row["level"] == "corner"
                @test eb_close(row["value"], value)
                @test row["difference_from_previous"] == ""
                @test eb_close(row["difference_from_finest"], value - finest)
                @test eb_close(row["relative_difference_from_finest"], (value - finest) / finest)
                @test row["label"] == "not an error estimate"
                # A corner against a run at another Newton tol says so (TC's MPC acceptance corner).
                corner == "CC_tol" ? (@test occursin("tol", row["note"])) : (@test row["note"] == "")
            end
        end
        # The [[fixed_n]] run is in observables.csv only.
        @test !any(row -> row["run"] == "cv75", rows)
        @test length(rows) == count
    end

    @testset "peclet.csv: Pe/(2N) from the struct" begin
        rows = tables["peclet.csv"].rows
        @test length(rows) == length(runs)
        for run in runs
            row = eb_find(rows, "run" => run.id)
            row === nothing && continue
            p = eb33_parameters(run)
            v0 = p.operating.v_feed
            Pe = v0 * p.column.L / (0.7 * p.column.D_m + 0.5 * v0 * 2 * p.column.r_p)
            @test row["point"] == eb33_point(run)
            @test parse(Int, row["ncells"]) == run.ncells
            @test eb_close(row["Pe"], Pe)
            @test eb_close(row["Pe_over_2N"], Pe / (2 * run.ncells))
            # Decision M9: Pe_h = ε v_0 L ρ_g C_pg/K_z (SI Table 1) with ρ_g = (P_0/T_0)
            # P̄/(R T̄) (Eq. (54)) at the state of [peclet], P_0 = P_H, T_0 = T_feed, labelled.
            Pbar, Tbar = EB33_PECLET["Pbar"], EB33_PECLET["Tbar"]
            ρ_g = p.operating.P_H / p.column.T_feed * Pbar / (p.column.R * Tbar)
            Pe_h = p.column.ε * v0 * p.column.L * ρ_g * p.column.C_pg / p.column.K_z
            @test eb_close(row["Pe_h"], Pe_h)
            @test eb_close(row["Pe_h_over_2N"], Pe_h / (2 * run.ncells))
            @test (parse(Float64, row["Pbar"]), parse(Float64, row["Tbar"])) == (Pbar, Tbar)
            @test occursin(EB33_PECLET["label"], row["note"])
        end
    end

    @testset "steps.csv" begin
        rows = tables["steps.csv"].rows
        listed = [
            ("BN", ["bt_n25", "bt_n40", "bt_n50"]), ("BN_short", ["bt_n25", "bt_n40"]), ("BT", ["bt_n50_dt1", "bt_n50"]),
            ("CN_plain", ["cp25", "cp30", "cp50"]), ("CN_newton", ["cn25", "cn30", "cn40", "cn50"]), ("BC", ["bt_corner"]),
            ("CC_tol", ["cn25"]),
        ]
        @test length(rows) == sum(length(last(entry)) for entry in listed)
        for (name, ids) in listed
            previous = nothing
            for id in ids
                run = by_id[id]
                row = eb_find(rows, "sequence" => name, "run" => id)
                row === nothing && continue
                dt = eb33_schedule(run)
                count_mean, weighted = sum(dt) / length(dt), sum(dt .^ 2) / sum(dt)
                @test parse(Int, row["ncells"]) == run.ncells
                @test parse(Float64, row["max_dt_s"]) == run.max_dt
                @test eb_close(row["first_dt_s"], 0.05 * run.max_dt)
                @test parse(Int, row["report_steps"]) == length(dt)
                @test eb_close(row["count_mean_step_s"], count_mean)
                @test eb_close(row["time_weighted_step_s"], weighted)
                if previous === nothing
                    @test row["ratio_count_mean"] == row["ratio_time_weighted"] == ""
                else
                    @test eb_close(row["ratio_count_mean"], previous[1] / count_mean)
                    @test eb_close(row["ratio_time_weighted"], previous[2] / weighted)
                end
                if run.route === :breakthrough
                    # One restart, at the first report-step end at or after 1000 s.
                    t = cumsum(dt)
                    @test eb_close(row["restart_times_s"], t[findfirst(>=(1000.0), t)])
                else
                    @test row["restart_times_s"] == "every cycle end (t_cycle = $(CO2CaptureAdsorptionModels.t_cycle(eb33_parameters(run).operating)) s)"
                end
                previous = name in ("BC", "CC_tol") ? nothing : (count_mean, weighted)
            end
        end
    end

    @testset "cuts.csv" begin
        rows = tables["cuts.csv"].rows
        count = 0
        for run in runs
            R = EB33_REPORT_STEPS
            if run.route === :breakthrough
                for (k, m) in enumerate(run.ministeps)
                    count += 1
                    row = eb_find(rows, "run" => run.id, "index" => string(k))
                    row === nothing && continue
                    @test (row["ministeps"], row["report_steps"], row["extra_ministeps"]) == (string(m), "10", string(m - 10))
                    @test (row["steady"], row["frozen"]) == ("breakthrough", "")
                end
            elseif run.route === :plain
                d001 = css_reached(run.errors)
                for k in 1:run.cycles
                    count += 1
                    row = eb_find(rows, "run" => run.id, "index" => string(k))
                    row === nothing && continue
                    extra = k == run.cut_cycle ? 1 : 0
                    @test (row["ministeps"], row["report_steps"], row["extra_ministeps"]) == (string(R + extra), string(R), string(extra))
                    @test row["steady"] == (k == run.cycles ? "last" : (k == d001 ? "d001" : ""))
                    @test row["frozen"] == ""
                end
            else
                cycles = eb33_newton_cycles(run)
                n_newton = run.frozen ? R + 2 : R
                for k in cycles.all
                    count += 1
                    row = eb_find(rows, "run" => run.id, "index" => string(k))
                    row === nothing && continue
                    ministeps, report_steps = k == 0 ? (n_newton, R) : (k <= EB33_CONFIRM ? (n_newton, n_newton) : (R, R))
                    @test (row["ministeps"], row["report_steps"]) == (string(ministeps), string(report_steps))
                    @test row["extra_ministeps"] == string(ministeps - report_steps)
                    steady = k == 0 ? "newton" : (cycles.fallback == "converged" && k == cycles.read ? "fallback" : "")
                    @test row["steady"] == steady
                    @test row["frozen"] == (k == 0 ? string(run.frozen) : "")
                end
            end
        end
        @test length(rows) == count
    end

    @testset "d001.csv" begin
        rows = tables["d001.csv"].rows
        @test length(rows) == length(EB33_TABLE6_IDS)
        newton, plain = by_id["tn25"], by_id["tp25"]
        exceeds = String[]
        for id in EB33_TABLE6_IDS
            row = eb_find(rows, "pair" => "pair_t25", "id" => id)
            row === nothing && continue
            d001 = css_reached(plain.errors)
            value_d001 = eb33_expected(plain, id, header; cycle = d001)
            value_last = eb33_expected(plain, id, header; cycle = plain.cycles)
            value_newton = eb33_expected(newton, id, header)
            @test (row["newton"], row["plain"], row["ncells"], row["d001_cycle"]) == ("tn25", "tp25", "25", string(d001))
            @test parse(Float64, row["max_dt_s"]) == 1.0
            @test eb_close(row["value_d001"], value_d001)
            @test eb_close(row["value_last"], value_last)
            @test eb_close(row["value_newton"], value_newton)
            @test eb_close(row["offset_d001_newton"], value_d001 - value_newton)
            @test eb_close(row["offset_d001_last"], value_d001 - value_last)
            @test eb_close(row["offset_last_newton"], value_last - value_newton)
            @test parse(Float64, row["atol"]) == reference[id].atol
            @test eb_close(row["atol_over_3"], reference[id].atol / 3)
            flag = abs(value_d001 - value_newton) > reference[id].atol / 3
            @test row["offset_d001_newton_exceeds_atol_over_3"] == string(flag)
            push!(exceeds, string(flag))
            @test row["note"] == ""
        end
        # The offsets of these synthetic values give both outcomes of the flag.
        @test Set(exceeds) == Set(["true", "false"])
    end

    @testset "newton_vs_plain.csv" begin
        rows = tables["newton_vs_plain.csv"].rows
        pairs = [("pair25", "cn25", "cp25"), ("pair30", "cn30", "cp30"), ("pair50", "cn50", "cp50"), ("pair_t25", "tn25", "tp25")]
        @test length(rows) == sum(length(eb33_ids(by_id[plain])) for (_, _, plain) in pairs)
        for (name, newton_id, plain_id) in pairs
            newton, plain = by_id[newton_id], by_id[plain_id]
            d001 = css_reached(plain.errors)
            for id in eb33_ids(plain)
                row = eb_find(rows, "pair" => name, "id" => id)
                row === nothing && continue
                value_newton = eb33_expected(newton, id, header)
                value_last = eb33_expected(plain, id, header; cycle = plain.cycles)
                @test eb_close(row["value_newton"], value_newton)
                @test eb_close(row["value_plain_last"], value_last)
                if eb33_excluded(newton)
                    # Not a steady state (D010): its values are written, but not compared.
                    @test row["difference_last"] == row["difference_d001"] == ""
                    @test occursin("not converged", row["note"])
                else
                    @test eb_close(row["difference_last"], value_newton - value_last)
                    @test row["note"] == ""
                end
                if d001 === nothing || id == "v6-a-press-z0.10"
                    # No D001 cycle, or no profiles kept at it.
                    @test row["value_plain_d001"] == row["difference_d001"] == ""
                else
                    value_d001 = eb33_expected(plain, id, header; cycle = d001)
                    @test eb_close(row["value_plain_d001"], value_d001)
                    @test eb_close(row["difference_d001"], value_newton - value_d001)
                end
                R = EB33_REPORT_STEPS
                @test row["ministeps_newton"] == string(newton.frozen && eb33_newton_cycles(newton).fallback != "converged" ? R + 2 : R)
                @test row["report_steps"] == string(R)
                @test row["ministeps_plain_last"] == string(plain.cut_cycle == plain.cycles ? R + 1 : R)
                @test row["frozen"] == string(newton.frozen)
            end
        end
    end

    @testset "noise_floor.csv" begin
        rows = tables["noise_floor.csv"].rows
        # (i) the solver part: consecutive tolerances. The breakthrough set's last pair has
        # other step end times; the Newton set's loosest run did not converge; the plain
        # set's cycles read were both cut, so their steps cannot be matched.
        solver = filter(row -> row["part"] == "solver", rows)
        sets = [
            ("FP_bt", ["bt_n50", "bt_n50_tight", "bt_n50_tighter"]), ("FP_newton", ["cn25_loose", "cn25", "cn25_tight"]),
            ("FP_plain", ["cp50_cut", "cp50_cut_tight"]),
        ]
        count = 0
        for (name, ids) in sets, (run_id, compared_id) in zip(ids[1:(end - 1)], ids[2:end])
            run, compared_run = by_id[run_id], by_id[compared_id]
            patterns = eb33_step_patterns(run, compared_run)
            for id in eb33_ids(run)
                count += 1
                row = eb_find(solver, "run" => run_id, "compared_run" => compared_id, "id" => id)
                row === nothing && continue
                value, compared = eb33_expected(run, id, header), eb33_expected(compared_run, id, header)
                @test row["name"] == name
                @test eb_close(row["value"], value)
                @test eb_close(row["compared_value"], compared)
                if patterns == "differ"
                    @test row["difference"] == ""
                    @test occursin("step patterns differ", row["note"])
                elseif patterns == "not verified"
                    @test row["difference"] == ""
                    @test occursin("not verified", row["note"])
                elseif eb33_excluded(run) || eb33_excluded(compared_run)
                    @test row["difference"] == ""
                    @test occursin("not converged", row["note"])
                else
                    @test eb_close(row["difference"], value - compared)
                    @test row["note"] == ""
                end
            end
        end
        @test length(solver) == count
        # (ii) the route part: Newton against cycle 500 (here the last cycle) of the plain run.
        route = filter(row -> row["part"] == "route", rows)
        pairs = [("pair25", "cn25", "cp25"), ("pair30", "cn30", "cp30"), ("pair50", "cn50", "cp50"), ("pair_t25", "tn25", "tp25")]
        @test length(route) == sum(length(eb33_ids(by_id[plain])) for (_, _, plain) in pairs)
        for (name, newton_id, plain_id) in pairs, id in eb33_ids(by_id[plain_id])
            row = eb_find(route, "name" => name, "id" => id)
            row === nothing && continue
            value = eb33_expected(by_id[newton_id], id, header)
            compared = eb33_expected(by_id[plain_id], id, header; cycle = by_id[plain_id].cycles)
            @test (row["run"], row["compared_run"]) == (newton_id, plain_id)
            if eb33_excluded(by_id[newton_id])
                @test row["difference"] == ""
                @test occursin("not converged", row["note"])
            else
                @test eb_close(row["difference"], value - compared)
            end
        end
        # (iii) the CSS part: the confirmation cycles of each Newton run and the last
        # last_cycles cycles of each plain run, with the ratio to the change before.
        css = filter(row -> row["part"] == "css", rows)
        newton_runs = filter(run -> run.route === :newton, runs)
        plain_runs = filter(run -> run.route === :plain, runs)
        @test length(css) == 2 * EB33_CONFIRM * length(newton_runs) + 3 * length(plain_runs)
        for run in newton_runs
            for (phase, changes, first_cycle) in (("confirm_newton_steps", [4.0e-11, 2.0e-11], 1), ("confirm_scheduled", [9.0e-11, 3.0e-11], 3))
                for k in 1:2
                    row = eb_find(css, "run" => run.id, "name" => phase, "cycle" => string(first_cycle + k - 1))
                    row === nothing && continue
                    @test eb_close(row["cycle_change"], changes[k])
                    k == 1 ? (@test row["change_ratio"] == "") : (@test eb_close(row["change_ratio"], changes[2] / changes[1]))
                    # Decision M14: the change per cycle, not the distance to the steady state.
                    @test occursin("lower bound", row["note"])
                end
            end
        end
        for run in plain_runs, k in (run.cycles - 2):run.cycles
            row = eb_find(css, "run" => run.id, "name" => "last_cycles", "cycle" => string(k))
            row === nothing && continue
            @test eb_close(row["cycle_change"], 0.5^k)
            @test eb_close(row["change_ratio"], 0.5)
            @test occursin("lower bound", row["note"])
        end
    end

    @testset "tolerance_choice.csv: each tolerance against the tightest, atol/30 [question 5 (c); default 18]" begin
        rows = tables["tolerance_choice.csv"].rows
        sets = [
            ("FP_bt", ["bt_n50", "bt_n50_tight", "bt_n50_tighter"]), ("FP_newton", ["cn25_loose", "cn25", "cn25_tight"]),
            ("FP_plain", ["cp50_cut", "cp50_cut_tight"]),
        ]
        count = 0
        for (name, ids) in sets
            tightest = by_id[last(ids)]
            for run_id in ids[1:(end - 1)]
                run = by_id[run_id]
                patterns = eb33_step_patterns(run, tightest)
                # Only reference entries: the H7 front widths have no atol (decision M11).
                for id in filter(id -> haskey(reference, id), eb33_ids(run))
                    count += 1
                    row = eb_find(rows, "set" => name, "run" => run_id, "id" => id)
                    row === nothing && continue
                    value, compared = eb33_expected(run, id, header), eb33_expected(tightest, id, header)
                    atol = reference[id].atol
                    @test row["compared_run"] == tightest.id
                    @test parse(Float64, row["nonlinear_tolerance"]) == run.tol
                    @test parse(Float64, row["compared_tolerance"]) == tightest.tol
                    @test eb_close(row["value"], value)
                    @test eb_close(row["compared_value"], compared)
                    @test parse(Float64, row["atol"]) == atol
                    @test eb_close(row["atol_over_30"], atol / 30)
                    @test row["step_patterns"] == patterns
                    if patterns == "same" && !eb33_excluded(run) && !eb33_excluded(tightest)
                        @test eb_close(row["difference"], value - compared)
                        @test row["within_atol_over_30"] == string(abs(value - compared) < atol / 30)
                        @test row["note"] == ""
                    else
                        @test row["difference"] == row["within_atol_over_30"] == ""
                        @test !isempty(row["note"])
                    end
                    if run.route === :newton
                        @test row["newton_converged"] == string(eb33_converged(run))
                        # Decision M13: Newton stalled when its solve did not converge.
                        @test row["newton_stalled"] == string(!eb33_converged(run))
                        @test eb_close(row["newton_last_change"], eb33_last_change(run))
                        @test parse(Float64, row["css_tol"]) == eb33_css_tol(run)
                    else
                        @test row["newton_converged"] == row["newton_stalled"] == row["newton_last_change"] == row["css_tol"] == ""
                    end
                end
            end
        end
        @test length(rows) == count
        # Both outcomes of the atol/30 test occur, and a non-converged Newton run is flagged.
        @test eb_find(rows, "set" => "FP_newton", "run" => "cn25", "id" => "v5-purity")["within_atol_over_30"] == "true"
        @test eb_find(rows, "set" => "FP_newton", "run" => "cn25_loose", "id" => "v5-purity")["newton_converged"] == "false"
        @test eb_find(rows, "set" => "FP_newton", "run" => "cn25_loose", "id" => "v5-purity")["newton_stalled"] == "true"
        @test !any(row -> row["id"] in EB33_H7_IDS, rows)
    end

    @testset "plant.csv: question 11 (c) as the interim rule at atol/3 (M10), (b) not set" begin
        rows = tables["plant.csv"].rows
        @test length(rows) == 6
        finest = by_id["tn50"]
        for run_id in ("tn25", "tn30"), (id, role, within) in (
                    ("v7-purity-min-pl0.07bar", "checked", "true"),
                    ("v7-recovery-min-pl0.07bar", "checked", "false"),
                    ("v7-energy-pl0.07bar", "reported", ""),
                )
            newton = by_id[run_id]
            row = eb_find(rows, "run" => run_id, "id" => id)
            row === nothing && continue
            value, finest_value = eb33_expected(newton, id, header), eb33_expected(finest, id, header)
            atol = reference[id].atol
            @test (row["role"], row["ncells"]) == (role, string(newton.ncells))
            @test parse(Float64, row["max_dt_s"]) == 1.0
            @test eb_close(row["value"], value)
            @test eb_close(row["finest_value"], finest_value)
            @test parse(Float64, row["atol"]) == atol
            @test eb_close(row["atol_over_3"], atol / 3)
            @test (row["margin"], row["ratio_to_margin"]) == ("not set", "")
            if eb33_excluded(newton)
                @test row["difference"] == row["ratio_to_atol"] == row["within_atol_over_3"] == ""
                @test occursin("not converged", row["note"])
            else
                @test eb_close(row["difference"], value - finest_value)
                @test eb_close(row["ratio_to_atol"], abs(value - finest_value) / atol)
                # Decision M10: |difference| ≤ atol/3; the recovery difference, atol/2, is
                # within the atol but not within its third.
                @test row["within_atol_over_3"] == within
                @test row["note"] == ""
            end
        end
    end

    @testset "refused: runs that differ in point or route settings are not compared [X1 plan Sec. 2.3, 2.5, 2.7]" begin
        # A TM run (MPC point, a departure) as a corner of, or a plant run against, a Table 6 run.
        tm_corner = deepcopy(report_config)
        push!(tm_corner["corners"], Dict("name" => "TM_vs_TN", "label" => "x", "run" => "tm25", "finest" => "tn50"))
        eb33_refused(sandbox, root, tm_corner, ["TM_vs_TN", "point", "tm25"])
        tm_plant = deepcopy(report_config)
        tm_plant["plant"]["runs"] = ["tm25"]
        eb33_refused(sandbox, root, tm_plant, ["tm25", "point"])
        # A sequence of Newton runs at two values of [css] tol.
        tol_sequence = deepcopy(report_config)
        push!(tol_sequence["sequences"], Dict("name" => "CN_two_tols", "variable" => "ncells", "runs" => ["cn25", "cn50_csstol8"]))
        eb33_refused(sandbox, root, tol_sequence, ["CN_two_tols", "css_tol"])
        # A sequence of plain runs of 6 and of 4 cycles.
        cycles_sequence = deepcopy(report_config)
        push!(cycles_sequence["sequences"], Dict("name" => "CN_two_lengths", "variable" => "ncells", "runs" => ["cp25", "cp50_4cycles"]))
        eb33_refused(sandbox, root, cycles_sequence, ["CN_two_lengths", "route", "cycles"])
    end
end

@testset "x1_report configs evaluate Pe_h at the reference state P̄ = T̄ = 1, labelled [X1 plan decision M9]" begin
    for name in ("x1_report.toml", "x1_report_smoke.toml")
        config = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", name))
        peclet = get(config, "peclet", Dict{String, Any}())
        @test (get(peclet, "Pbar", nothing), get(peclet, "Tbar", nothing)) == (1.0, 1.0)
        @test occursin("reference state", get(peclet, "label", ""))
    end
end

@testset "CTF and TTF are the fine time sets of C_plain, C_newton and C_table6, each starting at its combination's shared run; C_breakthrough has none [X1 refinement W8b Q1; D018]" begin
    config = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "x1_report.toml"))
    fine_sequences = filter(
        sequence -> startswith(sequence["name"], "CTF") || sequence["name"] == "TTF",
        config["sequences"],
    )
    @test [
        (sequence["name"], sequence["variable"], sequence["noise_set"], sequence["runs"]) for sequence in fine_sequences
    ] == [
        (
            "CTF_plain", "max_dt", "FP_plain",
            ["cycle_20261206T174328.774Z_4c77359", "cycle_20261211T190534.144Z_5a6b325", "cycle_20261211T190534.272Z_5a6b325"],
        ),
        (
            "CTF_newton", "max_dt", "FP_newton",
            ["css_cycle_20261207T093031.499Z_4c77359", "css_cycle_20261211T190536.156Z_5a6b325", "css_cycle_20261211T190536.111Z_5a6b325"],
        ),
        (
            "TTF", "max_dt", "FP_newton_table6",
            ["css_cycle_20261207T093546.291Z_4c77359", "css_cycle_20261211T190536.131Z_5a6b325", "css_cycle_20261211T190536.168Z_5a6b325"],
        ),
    ]
    @test [
        (combined["name"], combined["space"], combined["time"], get(combined, "time_fine", nothing)) for combined in config["combined"]
    ] == [
        ("C_plain", "CN_plain", "CT_plain", "CTF_plain"),
        ("C_newton", "CN_newton", "CT_newton", "CTF_newton"),
        ("C_table6", "TN", "TT", "TTF"),
        ("C_breakthrough", "BN", "BT", nothing),
    ]
    sequences = Dict(sequence["name"] => sequence for sequence in config["sequences"])
    for combined in filter(combined -> haskey(combined, "time_fine"), config["combined"])
        @test first(sequences[combined["time_fine"]]["runs"]) == last(sequences[combined["time"]]["runs"])
    end
    # Item 31: the Newton-plain twins at CTF's 1/16 and 1/32 s levels, each pair at equal
    # max_dt in its runs' config.toml. The report takes the first entry naming a run, so
    # neither run may appear in any other entry.
    twins = [(entry["newton"], entry["plain"]) for entry in config["newton_plain"]]
    for pair in [
            ("css_cycle_20261211T190536.156Z_5a6b325", "cycle_20261211T190534.144Z_5a6b325"),
            ("css_cycle_20261211T190536.111Z_5a6b325", "cycle_20261211T190534.272Z_5a6b325"),
        ]
        @test filter(twin -> twin[1] == pair[1] || twin[2] == pair[2], twins) == [pair]
    end
end

@testset "M6: V6 rows of the map are read at Z = 0.01 and 0.05 only at N ≥ 100, at Z = 0.025 only at N ≥ 200, each where Z N is a face, fixed-N runs included [X1 plan default 9, decision M6]" begin
    sandbox = eb_report_sandbox()
    repository = pkgdir(CO2CaptureAdsorptionModels)
    reference = Dict(entry.id => entry for entry in load_reference(joinpath(repository, "test", "reference", "haghpanah2013.toml")))
    parsed = TOML.parsefile(joinpath(repository, "tools", "x1_observables.toml"))
    rows = [
        Base.invokelatest(sandbox.observable_row, row, reference, parsed["startup_tau"]) for row in parsed["observables"] if row["source"] == "profiles"
    ]
    # Every cycle N of the X1 level file from 25 up (sets CN, CV, C30, CT, CC, TN, TT, TC, TM,
    # TR, FP) and N = 25, the lowest V6 level of default 9. N = 300 is set CV's fixed-N run,
    # where Z N = 7.5 at Z = 0.025 is a cell centre, not a face.
    levels = [25, 30, 50, 75, 100, 200, 300, 400]
    expected = Dict(0.01 => [100, 200, 300, 400], 0.025 => [200, 400], 0.05 => [100, 200, 300, 400])
    @test length(rows) > 0
    for row in rows
        run_at = (ncells::Integer) -> (; script = "cycle", case_point = row.point, ncells)
        read_at = filter(ncells -> Base.invokelatest(sandbox.applies, row, run_at(ncells)), levels)
        @test (row.id, read_at) == (row.id, get(expected, row.extract.Z, levels))
    end
    # face_only is true or false, and true only on a profile row.
    profile = only(row for row in parsed["observables"] if row["id"] == "v6-a-press-z0.025")
    performance = only(row for row in parsed["observables"] if row["id"] == "v5-purity")
    for bad in (merge(profile, Dict("face_only" => 1)), merge(performance, Dict("face_only" => true)))
        @test_throws "face_only" Base.invokelatest(sandbox.observable_row, bad, reference, parsed["startup_tau"])
    end
end

# ---- EB25: the smoke config in the fast tier ---------------------------------------

@testset "EB25: x1_report.jl runs from its smoke config on copies of the S1, S2 and EB20 smoke runs, every output with its header, nothing written in the repository [X1 plan W8a; experiments rule]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    committed = joinpath(repository, "experiments", "configs", "x1_report_smoke.toml")
    config = smoke_session_config(committed)
    parsed = TOML.parsefile(config)
    root = mktempdir()
    # The smoke runs of this tier, copied under the fixed run IDs the smoke config names.
    copies = ("breakthrough" => "x1_report_smoke_breakthrough", "cycle" => "x1_report_smoke_cycle", "css_cycle" => "x1_report_smoke_css_cycle")
    for (script, id) in copies
        @test haskey(SMOKE_RUNS, script)
        haskey(SMOKE_RUNS, script) && cp(SMOKE_RUNS[script], joinpath(root, id))
    end
    listed = reduce(vcat, [sequence["runs"] for sequence in parsed["sequences"]])
    @test sort(listed) == sort(collect(last.(copies)))
    before = smoke_repository_files(repository)
    directory = withenv(() -> call_sandbox(eb_report_sandbox(), :main, config), "RESULTS_ROOT" => root)
    @test smoke_repository_files(repository) == before
    @test isdir(directory)
    @test realpath(dirname(directory)) == realpath(root)
    @test read(joinpath(directory, "config.toml")) == read(config)
    @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
    @testset "$file" for file in sort!(collect(keys(EB_REPORT_HEADERS)))
        path = joinpath(directory, file)
        @test isfile(path)
        isfile(path) && @test eb_csv_rows(path).header == EB_REPORT_HEADERS[file]
    end
end

# ---- EB45 (d): the report reads the fronts after a start-up transient -------------

@testset "EB45 (d): x1_report.jl reads v/v0 front crossings after the start-up transient and writes the skipped count [X1 plan decision M35; findings F19]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    common = Module(gensym(:common))
    Base.include(common, joinpath(repository, "experiments", "common", "haghpanah2013.jl"))
    header = sandbox_global(common, :PERFORMANCE_HEADER)
    reference_path = joinpath(repository, "test", "reference", "haghpanah2013.toml")
    full_map = TOML.parsefile(joinpath(repository, "tools", "x1_observables.toml"))
    ids = ["v2-tau-v1.060-first", "v2-tau-v1.125-second"]
    map_rows = [row for row in full_map["observables"] if row["id"] in ids]
    @test sort([row["id"] for row in map_rows]) == sort(ids)
    inputs = mktempdir()
    map_path = joinpath(inputs, "observables.toml")
    map = Dict("observables" => map_rows, "front_widths" => Any[], "not_covered" => Any[], "startup_tau" => full_map["startup_tau"])
    open(io -> TOML.print(io, map), map_path, "w")

    # A breakthrough at the base case (v_0/L = 1, so τ = t in s) whose v/v0 starts between
    # 1.060 and 1.125 and rises before it falls (the 1/8 s shape of F19), then has the two
    # fronts: up 0.9 → 1.3 on 480-530 s, down 1.2 → 1.03 on 1300-1900 s.
    root = mktempdir()
    run = (; id = "bt_startup", route = :breakthrough, point = :base, ncells = 50, max_dt = 0.5, tol = 1.0e-6, t_f = 1481.0, a = 0.1, ministeps = [10, 10])
    directory = eb33_write_run(root, run, header)
    knots_t = [0.0, 0.05, 1.0, 480.0, 530.0, 560.0, 1300.0, 1900.0, EB33_DURATION]
    knots_v = [1.09, 5.9, 0.9, 0.9, 1.3, 1.2, 1.2, 1.03, 1.03]
    t = sort!(unique!([knots_t; collect(10.0:10.0:EB33_DURATION)]))
    T_feed = eb33_parameters(run).column.T_feed
    v_at(x::Real) = (
        k = clamp(searchsortedlast(knots_t, x), 1, length(knots_t) - 1);
        knots_v[k] + (x - knots_t[k]) * (knots_v[k + 1] - knots_v[k]) / (knots_t[k + 1] - knots_t[k])
    )
    exit = [Any[x, 0.0, 1.0, T_feed, 1.0e5, 0.1, v_at(x)] for x in t]
    eb33_write_csv(joinpath(directory, "exit.csv"), ["t_s", "y_CO2", "y_N2", "T_K", "P_Pa", "F_mol_s", "v_over_v0"], exit)

    config = Dict{String, Any}(
        "seed" => 1,
        "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => 1),
        "inputs" => Dict("observable_map" => map_path, "reference_file" => reference_path),
        "sequences" => Any[],
        "fixed_n" => [Dict("name" => "BV", "runs" => [run.id])],
        "noise_floor" => Dict("last_cycles" => 3),
        "peclet" => EB33_PECLET,
    )
    config_path = joinpath(inputs, "x1_report_eb45.toml")
    open(io -> TOML.print(io, config), config_path, "w")
    report = withenv(() -> call_sandbox(eb_report_sandbox(), :main, config_path), "RESULTS_ROOT" => root)
    rows = eb_csv_rows(joinpath(report, "observables.csv")).rows
    # Closed forms on the knots; start-up crossings by construction: one of 1.060, two of 1.125.
    expected = Dict(
        "v2-tau-v1.060-first" => (480 + 50 * (1.06 - 0.9) / 0.4, "1"),
        "v2-tau-v1.125-second" => (1300 + 600 * (1.2 - 1.125) / (1.2 - 1.03), "2"),
    )
    @testset "$id" for id in ids
        row = eb_find(rows, "run" => run.id, "id" => id)
        @test row !== nothing
        row === nothing && continue
        value, skipped = expected[id]
        @test eb_close(row["value"], value)
        @test row["crossings"] == "2"
        @test row["startup_crossings"] == skipped
    end
end
