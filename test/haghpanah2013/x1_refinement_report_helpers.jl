# Helpers of the X1 refinement report tests (test/haghpanah2013/x1_refinement_report.jl):
# the synthetic errors, step measures and runs of EB24, written by EB33's writer.
# Holds no test sets, so that a file run on its own, or in another process group of the
# fast tier, can load these helpers without running x1_refinement_report.jl's tests.
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using TOML: TOML

@isdefined(eb33_write_run) || include("x1_report_helpers.jl")

# Synthetic errors: value = constant + A h + B τ (h = L/N in m, τ in s), exactly additive.
const EB24_A = 0.3      # 1/m
const EB24_B = 0.02     # 1/s
const EB24_RHO = 0.5    # contraction per cycle of the plain runs
const EB24_NOISE = 1.0e-7
const EB24_CAP_K = 5.0  # 1/m², the second-order term that pushes the observed order above 1
# EB38's constants (test/haghpanah2013/x1_fine_time_report.jl), here so that the item 1 gap
# tests (table6_gap_report.jl) can use them without including a file that holds test sets.
const EB38_K = 0.01             # 1/s², the second-order time term that caps both time studies at order 1
const EB39_OSC = 0.05           # recovery added at nf80_05: CTF_newton oscillatory for v5-recovery
const EB38_T6_ERRORS = [5.0, 2.0, 0.4, 0.3, 0.2, 0.1, 0.05, 0.6]   # EB24's Table 6 plain runs (a D001 cycle)

eb24_L() = haghpanah2013_parameters().column.L
eb24_h(ncells::Integer) = eb24_L() / ncells

"""
    eb24_tau(ncells::Integer, max_dt::Real; table6::Bool = false, P_L::Real = 7000.0) -> Float64

The step measure (s) of one cycle on Mocca's schedule at `max_dt` (s), from
`Mocca.cycle_schedule` of the base cycle, or with `table6` of the Table 6 cycle at the
evacuation pressure `P_L` (Pa; by default the row at 0.07 bar), computed here, not by the
report.
"""
function eb24_tau(ncells::Integer, max_dt::Real; table6::Bool = false, P_L::Real = 7000.0)
    p = table6 ? haghpanah2013_parameters(table6_operating(P_L)) : haghpanah2013_parameters()
    dt = Mocca.cycle_schedule(cycle_process(p; ncells, max_dt, first_dt = 0.05 * max_dt, keep_step_pattern = false))[2]
    return step_measure(dt)
end

eb24_offset(ncells::Integer, max_dt::Real; table6::Bool = false, P_L::Real = 7000.0) =
    EB24_A * eb24_h(ncells) + EB24_B * eb24_tau(ncells, max_dt; table6, P_L)

# The bracket case: levels 1.6, 1.8, 2.0 s at N = 80, the finest cut by EB24_CUTS[1] extra
# ministeps and the middle by EB24_CUTS[2] (written into timing.csv by eb24_cut!).
const EB24_BRACKET_DT = (1.6, 1.8, 2.0)
const EB24_CUTS = (3, 10)

"""
    eb24_bracket_offsets() -> Vector{Tuple{Float64, Float64}}

(max_dt, offset) of the bracket sequence, coarse first: differences 1e-3 and ρ 1e-3 from
the finest, with ρ midway between the diverging thresholds ln r32/ln r21 at the upper τ
and with the finest level at the lower end of its interval, so that the class differs
between the two (diverging at the upper ends, resolved with the finest lowered).
"""
function eb24_bracket_offsets()
    τ = [eb24_tau(80, dt) for dt in EB24_BRACKET_DT]
    T = sum(Mocca.cycle_schedule(cycle_process(haghpanah2013_parameters(); ncells = 80, max_dt = 1.6, first_dt = 0.08, keep_step_pattern = false))[2])
    τ1_low = τ[1] - EB24_CUTS[1] * 1.6^2 / T
    upper = log(τ[3] / τ[2]) / log(τ[2] / τ[1])
    lowered = log(τ[3] / τ[2]) / log(τ[2] / τ1_low)
    ρ = (upper + lowered) / 2
    offsets = [0.0, 1.0e-3, 1.0e-3 * (1 + ρ)]
    return reverse(collect(zip(EB24_BRACKET_DT, offsets)))
end

"""
    eb24_cut!(root::AbstractString, id::AbstractString, extra::Integer) -> Nothing

Rewrite the last row of the synthetic plain run `id`'s timing.csv with `extra` ministeps
more than its report steps (EB33's writer records one at most).
"""
function eb24_cut!(root::AbstractString, id::AbstractString, extra::Integer)
    path = joinpath(root, id, "timing.csv")
    lines = readlines(path)
    fields = split(lines[end], ',')
    fields[7] = string(parse(Int, fields[8]) + extra)
    lines[end] = join(fields, ',')
    write(path, join(lines, '\n') * '\n')
    return nothing
end

"""
    eb24_runs() -> Vector{NamedTuple}

The synthetic runs of EB24 (EB33's fields; `rho` gives plain runs a geometric approach
to their steady values).
"""
function eb24_runs()
    none = Dict{String, Float64}()
    plain = (id::String, n::Integer, dt::Real, offset::Real; tol::Real = 1.0e-6, cycles::Integer = 6, errors::AbstractVector = fill(1.0, 6), point::Symbol = :base) ->
    (; id, route = :plain, point, ncells = n, max_dt = dt, tol, cycles, offset, errors, extra = none, cut_cycle = 0, rho = EB24_RHO)
    newton = (id::String, n::Integer, dt::Real, offset::Real; tol::Real = 1.0e-6, point::Symbol = :base) ->
    (; id, route = :newton, point, ncells = n, max_dt = dt, tol, offset, frozen = false, fallback_changes = Float64[], extra = none)
    t6 = (n::Integer, dt::Real) -> 1.0 + eb24_offset(n, dt; table6 = true)
    frozen_newton = (id::String, n::Integer, dt::Real) ->
    (; id, route = :newton, point = :base, ncells = n, max_dt = dt, tol = 1.0e-6, offset = eb24_offset(n, dt), frozen = true, fallback_changes = [1.0e-5, 1.0e-10], extra = none)
    return NamedTuple[
        # The plain combination: CN_plain (N = 20, 40, 80 at 1 s), CT_plain (N = 80 at 4, 2, 1 s), their T* set and a corner.
        plain("pn20", 20, 1.0, eb24_offset(20, 1.0)), plain("pn40", 40, 1.0, eb24_offset(40, 1.0)),
        plain("pn80", 80, 1.0, eb24_offset(80, 1.0)), plain("pt80_4", 80, 4.0, eb24_offset(80, 4.0)),
        plain("pt80_2", 80, 2.0, eb24_offset(80, 2.0)),
        plain("pn80_tight", 80, 1.0, eb24_offset(80, 1.0) + EB24_NOISE; tol = 1.0e-8),
        plain("pc20_4", 20, 4.0, eb24_offset(20, 4.0)),
        # The Newton twin of pn80 and its tighter run.
        newton("nn80", 80, 1.0, eb24_offset(80, 1.0)), newton("nn80_tight", 80, 1.0, eb24_offset(80, 1.0) + EB24_NOISE; tol = 1.0e-8),
        # A capped sequence (h + K h²) and an oscillatory one, on the Newton route.
        newton("c20", 20, 1.0, eb24_h(20) + EB24_CAP_K * eb24_h(20)^2), newton("c40", 40, 1.0, eb24_h(40) + EB24_CAP_K * eb24_h(40)^2),
        newton("c80", 80, 1.0, eb24_h(80) + EB24_CAP_K * eb24_h(80)^2),
        newton("o20", 20, 1.0, 0.3), newton("o40", 40, 1.0, -0.2), newton("o80", 80, 1.0, 0.1),
        # A plain sequence with differences within ten borrowed floors (EB5b).
        plain("q20", 20, 1.0, 1.5e-6), plain("q40", 40, 1.0, 5.0e-7), plain("q80", 80, 1.0, 0.0),
        # The time sequence at N = 50 for the fixed-N entry v10-uds-purity-n050.
        plain("p50_4", 50, 4.0, EB24_B * eb24_tau(50, 4.0)), plain("p50_2", 50, 2.0, EB24_B * eb24_tau(50, 2.0)),
        plain("p50_1", 50, 1.0, EB24_B * eb24_tau(50, 1.0)),
        # Table 6 at 0.07 bar: TN, TT on the Newton route, a plain twin with a D001 cycle, and the T* set.
        newton("tn20", 20, 1.0, t6(20, 1.0); point = :table6), newton("tn40", 40, 1.0, t6(40, 1.0); point = :table6),
        newton("tn80", 80, 1.0, t6(80, 1.0); point = :table6), newton("tt80_4", 80, 4.0, t6(80, 4.0); point = :table6),
        newton("tt80_2", 80, 2.0, t6(80, 2.0); point = :table6),
        newton("tn80_tight", 80, 1.0, t6(80, 1.0) + 2 * EB24_NOISE; tol = 1.0e-8, point = :table6),
        plain("tp80", 80, 1.0, t6(80, 1.0); cycles = 8, errors = [5.0, 2.0, 0.4, 0.3, 0.2, 0.1, 0.05, 0.6], point = :table6),
        # A plain time sequence with a cut in the last cycle of its middle level (W7 question 5, F6).
        plain("ptc80_4", 80, 4.0, eb24_offset(80, 4.0)), merge(plain("ptc80_2", 80, 2.0, eb24_offset(80, 2.0)), (; cut_cycle = 6)),
        plain("ptc80_1", 80, 1.0, eb24_offset(80, 1.0)),
        # A plain fixed-N run at N = 75 with no time sequence at its N (F4 (b)).
        plain("p75", 75, 1.0, eb24_offset(75, 1.0)),
        # A sequence whose tolerance set's tighter run was cut: the step patterns differ (solver_noise).
        plain("s20", 20, 1.0, eb24_offset(20, 1.0)), plain("s40", 40, 1.0, eb24_offset(40, 1.0)),
        plain("s80", 80, 1.0, eb24_offset(80, 1.0)),
        merge(plain("s80_tight", 80, 1.0, eb24_offset(80, 1.0) + EB24_NOISE; tol = 1.0e-8), (; cut_cycle = 6)),
        # At the fixed-N entry's (50, 1 s): a tighter plain run and a Newton run, which must not be matched to CT50's levels.
        plain("p50_1_tight", 50, 1.0, EB24_B * eb24_tau(50, 1.0) + EB24_NOISE; tol = 1.0e-8),
        newton("n50_1", 50, 1.0, EB24_B * eb24_tau(50, 1.0)),
        # A plain Table 6 combination: the D001 entry is never extrapolated on the plain route.
        plain("tq20", 20, 1.0, t6(20, 1.0); cycles = 8, errors = [5.0, 2.0, 0.4, 0.3, 0.2, 0.1, 0.05, 0.6], point = :table6),
        plain("tq40", 40, 1.0, t6(40, 1.0); cycles = 8, errors = [5.0, 2.0, 0.4, 0.3, 0.2, 0.1, 0.05, 0.6], point = :table6),
        plain("tq80_4", 80, 4.0, t6(80, 4.0); cycles = 8, errors = [5.0, 2.0, 0.4, 0.3, 0.2, 0.1, 0.05, 0.6], point = :table6),
        plain("tq80_2", 80, 2.0, t6(80, 2.0); cycles = 8, errors = [5.0, 2.0, 0.4, 0.3, 0.2, 0.1, 0.05, 0.6], point = :table6),
        # A Newton combination read at converged fallback cycles (D010): its CSS part is not measured (P1).
        (frozen_newton("m20", 20, 1.0)), (frozen_newton("m40", 40, 1.0)), (frozen_newton("m80", 80, 1.0)),
        (frozen_newton("mt80_4", 80, 4.0)), (frozen_newton("mt80_2", 80, 2.0)),
        # A Newton corner with another css_tol (F10's note).
        merge(newton("nn80_tol", 80, 1.0, eb24_offset(80, 1.0)), (; css_tol = 1.0e-8)),
        # A breakthrough sequence for the front diagnostics (F5): fronts centred at t_f (s), EB33's shape.
        (; id = "b25", route = :breakthrough, point = :base, ncells = 25, max_dt = 0.5, tol = 1.0e-6, t_f = 1481.0, a = 0.1, ministeps = [10, 10]),
        (; id = "b40", route = :breakthrough, point = :base, ncells = 40, max_dt = 0.5, tol = 1.0e-6, t_f = 1485.0, a = 0.1, ministeps = [10, 10]),
        (; id = "b50", route = :breakthrough, point = :base, ncells = 50, max_dt = 0.5, tol = 1.0e-6, t_f = 1489.0, a = 0.1, ministeps = [10, 10]),
        # A Newton sequence with bed-end flows (W8b question 6).
        newton("bn20", 20, 1.0, 0.0), newton("bn40", 40, 1.0, 0.0), newton("bn80", 80, 1.0, 0.0),
        # A plain run at (40, 1 s) with a Newton twin read at a fallback cycle (P1: css (twin at fallback cycle)).
        plain("px40", 40, 1.0, eb24_offset(40, 1.0)), frozen_newton("mx40", 40, 1.0),
        # A plain Table 6 corner on the D001 entry's plain combination: no prediction (W8b question 3).
        plain("tqc20_4", 20, 4.0, t6(20, 4.0); cycles = 8, errors = [5.0, 2.0, 0.4, 0.3, 0.2, 0.1, 0.05, 0.6], point = :table6),
        # A duplicate of CT50's level at (50, 1 s), listed first: the source's own level is taken (open decision 23).
        plain("p50_1_dup", 50, 1.0, EB24_B * eb24_tau(50, 1.0)),
        # A Newton time source at N = 80 (CT_newton) and Newton runs at N = 75, one tighter and listed first.
        newton("nt80_4", 80, 4.0, eb24_offset(80, 4.0)), newton("nt80_2", 80, 2.0, eb24_offset(80, 2.0)),
        newton("n75_1", 75, 1.0, eb24_offset(75, 1.0)), newton("n75_1_tight", 75, 1.0, eb24_offset(75, 1.0); tol = 1.0e-8),
        # Two cut levels whose interval ends reach a non-increasing combination and another class (bracket).
        [plain("pb$(round(Int, 10dt))", 80, dt, offset; cycles = 6) for (dt, offset) in eb24_bracket_offsets()]...,
    ]
end

# The bed-end rows written for the bn runs: variant (b) minus the paper's = 0.01 h (CO2), 0.02 h (N2).
const EB24_BED_END_HEADER = [
    "cycle", "step", "device", "n_CO2_mocca_mol", "n_N2_mocca_mol", "n_CO2_paper_mol", "n_N2_paper_mol", "n_CO2_a_mol",
    "n_N2_a_mol", "n_CO2_b_mol", "n_N2_b_mol", "n_CO2_c_mol", "n_N2_c_mol", "n_CO2_d_mol", "n_N2_d_mol", "n_CO2_e_mol",
    "n_N2_e_mol", "n_backflow_mol", "n_CO2_backflow_mol", "n_CO2_end_cell_mol", "n_N2_end_cell_mol", "purity_end_cell",
    "recovery_end_cell",
]

function eb24_write_bed_end(root::AbstractString, run::NamedTuple)
    h = eb24_h(run.ncells)
    row = Any[4, "ads", "V_product", 1.0, 2.0, 1.5, 2.5, 0, 0, 1.5 + 0.01 * h, 2.5 + 0.02 * h, 0, 0, 0, 0, 0, 0, 0.0, 0.0, 0, 0, 0.9, 0.8]
    return eb33_write_csv(joinpath(root, run.id, "bed_end_flows.csv"), EB24_BED_END_HEADER, [row])
end

eb24_rows(table::NamedTuple, keys::Pair...) = [row for row in table.rows if all(row[first(k)] == last(k) for k in keys)]
eb24_list(field::AbstractString) = parse.(Float64, split(field))
