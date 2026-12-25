# Helpers of the raw X1 report tests (test/haghpanah2013/x1_report.jl): the report's
# sandbox and headers, and EB33's synthetic run directories with their expected values.
# Holds no test sets, so that a file run on its own, or in another process group of the
# fast tier, can load these helpers without running x1_report.jl's tests.
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using Test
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
    # Item 1 (docs/plans/mpc-official-runs-tests.md, "gap.csv columns").
    "gap.csv" => [
        "combined", "point", "row_label", "id", "unit", "bound", "basis", "reference_value", "atol", "plant_ncells",
        "plant_max_dt_s", "plant_run", "plant_commit", "plant_manifest_sha256", "plant_value", "plant_meets_bound",
        "finest_ncells", "finest_max_dt_s", "finest_run", "finest_commit", "finest_manifest_sha256", "finest_value", "e_d",
        "finest_bar", "finest_missing_parts", "estimate", "gap", "bar", "missing_parts", "within_atol_over_3", "smallest_pair",
        "smallest_pair_met", "band", "t3_flag", "blue_id", "blue_value", "blue_atol", "blue_label", "blue_basis", "orange_id", "orange_value",
        "orange_atol", "orange_label", "orange_basis", "note",
    ],
    "tolerance_choice.csv" => [
        "set", "run", "nonlinear_tolerance", "compared_run", "compared_tolerance", "id", "value", "compared_value",
        "difference", "atol", "atol_over_30", "within_atol_over_30", "step_patterns", "newton_converged",
        "newton_stalled", "newton_last_change", "css_tol", "note",
    ],
)

"""
    eb_report_sandbox() -> Module

The module with `experiments/x1_report.jl` included, shared within this test process
(`shared_sandbox`).
"""
eb_report_sandbox() = shared_sandbox(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "x1_report.jl"))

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

# A Table 6 run is at the row its optional field `P_L` names (Pa), by default 0.07 bar.
eb33_P_L(run::NamedTuple) = Float64(get(run, :P_L, 7000.0))
eb33_parameters(run::NamedTuple) = run.point === :base ? haghpanah2013_parameters() : haghpanah2013_parameters(table6_operating(eb33_P_L(run)))
eb33_point(run::NamedTuple) = run.point === :base ? "base" : "table6_" * lpad(round(Int, eb33_P_L(run) / 1000), 3, '0')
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
the column; a plain run's `css_error_percent` is its error of that cycle. With the optional
field `values` (column => value), a column it holds has that value in every cycle, written
as given (the item 1 gap tests' closed forms).
"""
function eb33_performance(run::NamedTuple, cycle::Integer, column::AbstractString, header::AbstractVector{<:AbstractString})
    run.route === :plain && column == "css_error_percent" && return run.errors[cycle]
    fixed = get(run, :values, nothing)
    (fixed !== nothing && haskey(fixed, column)) && return fixed[column]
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
`provenance.toml` (its `commit` the run's optional field `commit`, else "synthetic", and
`manifest_sha256` where the run has that field), the outputs and `timing.csv`. Return the
directory.
"""
function eb33_write_run(root::AbstractString, run::NamedTuple, header::AbstractVector{<:AbstractString})
    directory = mkpath(joinpath(root, run.id))
    T_feed = eb33_parameters(run).column.T_feed
    case = run.point === :base ? Dict("spec" => "haghpanah2013", "parameter_set" => "base") :
        Dict("spec" => "haghpanah2013", "parameter_set" => "table6", "P_L" => eb33_P_L(run))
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
        "commit" => get(run, :commit, "synthetic"), "seed" => 1, "start_time" => "2026-12-04T00:00:00.000Z",
        "end_time" => "2026-12-04T00:00:01.000Z", "departures" => Any[],
    )
    haskey(run, :manifest_sha256) && (provenance["manifest_sha256"] = run.manifest_sha256)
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
