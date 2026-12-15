# Tests EB24 (rev), EB2c (i) and EB5b (borrowed) of
# docs/plans/haghpanah2013-reproduction-x1-refinement.md (Sec. 4) and the W8b questions
# 1-7: the refinement tables of experiments/x1_report.jl (W8b) on synthetic run
# directories written by EB33's writer (test/haghpanah2013/x1_report.jl), whose values
# are closed forms. Everything is written under mktempdir().
#
# Interfaces these tests fix, where the plan names none: the columns of refinement.csv,
# targets.csv, corners.csv, css_distance.csv, iterative_error_check.csv, bed_end.csv and
# replaced_runs.csv (their headers in EB_REPORT_HEADERS); the config tables
# [refinement] (formal_order, flag_factor), [[combined]] (name, space, time),
# [[bed_end_sequences]] (as [[sequences]]), [[replaced_runs]] (name, old, new) and the
# key noise_set of a sequence; lists in one CSV field are space-separated, finest first;
# h = L/N (m) for an N sequence and the step measure τ (s) for a max_dt sequence.
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using TOML: TOML

@isdefined(eb33_write_run) || include("x1_report.jl")

# Synthetic errors: value = constant + A h + B τ (h = L/N in m, τ in s), exactly additive.
const EB24_A = 0.3      # 1/m
const EB24_B = 0.02     # 1/s
const EB24_RHO = 0.5    # contraction per cycle of the plain runs
const EB24_NOISE = 1.0e-7
const EB24_CAP_K = 5.0  # 1/m², the second-order term that pushes the observed order above 1

eb24_L() = haghpanah2013_parameters().column.L
eb24_h(ncells::Integer) = eb24_L() / ncells

"""
    eb24_tau(ncells::Integer, max_dt::Real; table6::Bool = false) -> Float64

The step measure (s) of one cycle on Mocca's schedule at `max_dt` (s), from
`Mocca.cycle_schedule` of the base (or Table 6, 0.07 bar) cycle, computed here, not by the
report.
"""
function eb24_tau(ncells::Integer, max_dt::Real; table6::Bool = false)
    p = table6 ? haghpanah2013_parameters(table6_operating(7000.0)) : haghpanah2013_parameters()
    dt = Mocca.cycle_schedule(cycle_process(p; ncells, max_dt, first_dt = 0.05 * max_dt, keep_step_pattern = false))[2]
    return step_measure(dt)
end

eb24_offset(ncells::Integer, max_dt::Real; table6::Bool = false) =
    EB24_A * eb24_h(ncells) + EB24_B * eb24_tau(ncells, max_dt; table6)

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

@testset "EB24: x1_report.jl W8b tables on synthetic runs equal the closed forms [W7 plan Sec. 4; W8b questions 1-7; celik2008; eca2019]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    common = Module(gensym(:common))
    Base.include(common, joinpath(repository, "experiments", "common", "haghpanah2013.jl"))
    header = sandbox_global(common, :PERFORMANCE_HEADER)
    reference_path = joinpath(repository, "test", "reference", "haghpanah2013.toml")
    reference = Dict(entry.id => entry for entry in load_reference(reference_path))
    runs = eb24_runs()
    by_id = Dict(run.id => run for run in runs)

    inputs = mktempdir()
    full_map = TOML.parsefile(joinpath(repository, "tools", "x1_observables.toml"))
    ids = ["v5-purity", "v10-uds-purity-n050", "v10-uds-purity-n075", "v7-purity-min-pl0.07bar", "v2-y-tau1500", "v6-a-press-z0.10"]
    map_path = joinpath(inputs, "observables.toml")
    rows = [row for row in full_map["observables"] if row["id"] in ids]
    fronts = [row for row in full_map["front_widths"] if row["id"] == "h7-width-y0.060-0.120"]
    open(io -> TOML.print(io, Dict("observables" => rows, "front_widths" => fronts, "not_covered" => Any[], "startup_tau" => full_map["startup_tau"])), map_path, "w")

    root = mktempdir()
    foreach(run -> eb33_write_run(root, run, header), runs)
    foreach(id -> eb24_write_bed_end(root, by_id[id]), ("bn20", "bn40", "bn80"))
    eb24_cut!(root, "pb16", EB24_CUTS[1])
    eb24_cut!(root, "pb18", EB24_CUTS[2])
    # W8b question 7: a replaced run, the same but for a comment in its config copy.
    cp(joinpath(root, "pn40"), joinpath(root, "pn40_new"))
    open(io -> println(io, "# changed"), joinpath(root, "pn40_new", "config.toml"), "a")

    sequence = (name::String, variable::String, members::Vector{String}, set::Union{String, Nothing}) ->
    set === nothing ? Dict{String, Any}("name" => name, "variable" => variable, "runs" => members) :
        Dict{String, Any}("name" => name, "variable" => variable, "runs" => members, "noise_set" => set)
    config = Dict{String, Any}(
        "seed" => 1,
        "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => 1),
        "inputs" => Dict("observable_map" => map_path, "reference_file" => reference_path),
        "sequences" => [
            # One level, no refinement: it puts the 1e-8 run at (50, 1 s) first among the loaded runs,
            # so that matching CT50's level by N and max_dt alone would pick it (item 2).
            sequence("TIGHT50", "max_dt", ["p50_1_tight"], nothing),
            sequence("DUP50", "max_dt", ["p50_1_dup"], nothing),
            sequence("TIGHT75N", "max_dt", ["n75_1_tight"], nothing),
            sequence("CN_plain", "ncells", ["pn20", "pn40", "pn80"], "FP_plain"),
            sequence("CT_plain", "max_dt", ["pt80_4", "pt80_2", "pn80"], "FP_plain"),
            sequence("CAP", "ncells", ["c20", "c40", "c80"], "FP_newton"),
            sequence("OSC", "ncells", ["o20", "o40", "o80"], "FP_newton"),
            sequence("NEAR", "ncells", ["q20", "q40", "q80"], "FP_plain"),
            sequence("CT50", "max_dt", ["p50_4", "p50_2", "p50_1"], "FP_plain"),
            sequence("TN", "ncells", ["tn20", "tn40", "tn80"], "FP_t"),
            sequence("TT", "max_dt", ["tt80_4", "tt80_2", "tn80"], "FP_t"),
            sequence("CTcut", "max_dt", ["ptc80_4", "ptc80_2", "ptc80_1"], "FP_plain"),
            sequence("SP", "ncells", ["s20", "s40", "s80"], "FP_cut"),
            sequence("TQN", "ncells", ["tq20", "tq40", "tp80"], nothing),
            sequence("TQT", "max_dt", ["tq80_4", "tq80_2", "tp80"], nothing),
            sequence("MN", "ncells", ["m20", "m40", "m80"], nothing),
            sequence("MT", "max_dt", ["mt80_4", "mt80_2", "m80"], nothing),
            sequence("BNx", "ncells", ["b25", "b40", "b50"], nothing),
            sequence("CT_newton", "max_dt", ["nt80_4", "nt80_2", "nn80"], "FP_newton"),
            sequence("BRK", "max_dt", ["pb20", "pb18", "pb16"], nothing),
            sequence("CNcut", "ncells", ["pn20", "px40", "ptc80_1"], nothing),
        ],
        "fixed_n" => [Dict("name" => "CV", "runs" => ["p75", "p50_1_tight", "n50_1", "n75_1"])],
        "corners" => [
            Dict("name" => "PC", "label" => "combined-error check", "run" => "pc20_4", "finest" => "pn80"),
            # F10: a corner whose finest run is no combination's shared run.
            Dict("name" => "PC_unmatched", "label" => "no combination", "run" => "pc20_4", "finest" => "pn40"),
            Dict("name" => "NC_tol", "label" => "Newton tol check", "run" => "nn80_tol", "finest" => "nn80"),
            Dict("name" => "TQC", "label" => "plain D001 corner", "run" => "tqc20_4", "finest" => "tp80"),
        ],
        "newton_plain" => [
            Dict("name" => "twin80", "newton" => "nn80", "plain" => "pn80"),
            Dict("name" => "twin_t80", "newton" => "tn80", "plain" => "tp80"),
            Dict("name" => "twin_x40", "newton" => "mx40", "plain" => "px40"),
        ],
        "tolerance_sets" => [
            Dict("name" => "FP_plain", "runs" => ["pn80", "pn80_tight"]),
            Dict("name" => "FP_newton", "runs" => ["nn80", "nn80_tight"]),
            Dict("name" => "FP_t", "runs" => ["tn80", "tn80_tight"]),
            Dict("name" => "FP_cut", "runs" => ["s80", "s80_tight"]),
        ],
        "noise_floor" => Dict("last_cycles" => 3),
        "peclet" => EB33_PECLET,
        "refinement" => Dict("formal_order" => 1.0, "flag_factor" => 10.0),
        "combined" => [
            Dict("name" => "C_plain", "space" => "CN_plain", "time" => "CT_plain"),
            Dict("name" => "C_t", "space" => "TN", "time" => "TT"),
            Dict("name" => "C_tq", "space" => "TQN", "time" => "TQT"),
            Dict("name" => "C_m", "space" => "MN", "time" => "MT"),
            Dict("name" => "C_cut", "space" => "CNcut", "time" => "CTcut"),
        ],
        "bed_end_sequences" => [sequence("BE", "ncells", ["bn20", "bn40", "bn80"], nothing)],
        "replaced_runs" => [Dict("name" => "R", "old" => ["pn40"], "new" => ["pn40_new"])],
    )
    config_path = joinpath(inputs, "x1_report_eb24.toml")
    open(io -> TOML.print(io, config), config_path, "w")
    sandbox = eb_report_sandbox()
    directory = withenv(() -> call_sandbox(sandbox, :main, config_path), "RESULTS_ROOT" => root)
    tables = Dict(file => eb_csv_rows(joinpath(directory, file)) for file in keys(EB_REPORT_HEADERS))
    @testset "$file header" for file in sort!(collect(keys(EB_REPORT_HEADERS)))
        @test tables[file].header == EB_REPORT_HEADERS[file]
    end

    value = (id::String, cycle::Integer) -> eb33_performance(by_id[id], cycle, "purity", header)
    last_value = (id::String) -> value(id, by_id[id].route === :plain ? by_id[id].cycles : 0)
    # The constant of the plain runs at their last cycle: the column index minus rho^6.
    plain_constant = findfirst(==("purity"), header) - EB24_RHO^6
    τ1, τ2, τ4 = eb24_tau(80, 1.0), eb24_tau(80, 2.0), eb24_tau(80, 4.0)
    # Round-off over a few operations on values of order 30, and the fixed point of U2 (1e-12).
    close = (field::AbstractString, expected::Real) -> isapprox(parse(Float64, field), expected; rtol = 1.0e-8, atol = 1.0e-10)

    @testset "refinement.csv" begin
        r = only(eb24_rows(tables["refinement.csv"], "sequence" => "CN_plain", "id" => "v5-purity"))
        @test r["class"] == "resolved"
        @test eb24_list(r["levels"]) == [80, 40, 20]
        @test eb24_list(r["h"]) ≈ [eb24_h(80), eb24_h(40), eb24_h(20)]
        @test close(r["phi_o"], plain_constant + EB24_B * τ1)
        @test eb24_list(r["e_d"]) ≈ [EB24_A * eb24_h(n) for n in (80, 40, 20)] rtol = 1.0e-8
        @test close(r["noise"], abs(value("pn80_tight", 6) - value("pn80", 6)))
        @test (r["noise_set"], r["noise_run"], r["borrowed"], r["near_noise_floor"]) == ("FP_plain", "pn80", "false", "")
        # The time sequence's τ is the step measure of the schedule (D013).
        t = only(eb24_rows(tables["refinement.csv"], "sequence" => "CT_plain", "id" => "v5-purity"))
        @test eb24_list(t["h"]) ≈ [τ1, τ2, τ4]
        # M33 cap; oscillatory class; within-noise is covered in test/refinement.jl.
        cap = only(eb24_rows(tables["refinement.csv"], "sequence" => "CAP", "id" => "v5-purity"))
        @test (cap["class"], cap["capped"], cap["p_used"]) == ("resolved", "true", "1.0")
        osc = only(eb24_rows(tables["refinement.csv"], "sequence" => "OSC", "id" => "v5-purity"))
        @test osc["class"] == "oscillatory" && osc["phi_o"] == ""
        # Bed-end variant (b) minus the paper's, refined on BE, no noise set.
        be = only(eb24_rows(tables["refinement.csv"], "sequence" => "BE", "id" => "bed_end_b:CO2:ads:V_product"))
        @test be["class"] == "resolved" && be["unit"] == "mol"
        @test eb24_list(be["e_d"]) ≈ [0.01 * eb24_h(n) for n in (80, 40, 20)] rtol = 1.0e-8
        @test occursin("no noise_set", be["note"])
        # F6: the cut level's lower τ, the per-level cut flag, and the order at the lower ends.
        cut = only(eb24_rows(tables["refinement.csv"], "sequence" => "CTcut", "id" => "v5-purity"))
        @test cut["cut"] == "false true false"
        schedule = Mocca.cycle_schedule(cycle_process(haghpanah2013_parameters(); ncells = 80, max_dt = 2.0, first_dt = 0.1, keep_step_pattern = false))[2]
        @test eb24_list(cut["h_lower"]) ≈ [τ1, τ2 - 2.0^2 / sum(schedule), τ4] rtol = 1.0e-12
        # The bracket over both ends of the cut level's τ interval holds the order at the upper ends.
        p_min, p_max, p_fine = parse(Float64, cut["p_fine_tau_min"]), parse(Float64, cut["p_fine_tau_max"]), parse(Float64, cut["p_fine"])
        @test p_min <= p_fine <= p_max && p_min < p_max
        @test cut["class_tau_bracket"] == ""
        # F5: the slope and the distance to the exit front in front widths, at BNx's finest level (b50).
        bt = only(eb24_rows(tables["refinement.csv"], "sequence" => "BNx", "id" => "v2-y-tau1500"))
        p0 = haghpanah2013_parameters()
        τ_1, τ_2 = dimensionless_time(1489.0 - 25.0, p0), dimensionless_time(1489.0 + 50.0, p0)   # y_CO2 = 0.06 and 0.12 on EB33's ramp
        distance = abs(1500 - (τ_1 + τ_2) / 2) / abs(τ_2 - τ_1)
        @test close(bt["front_distance"], distance) && bt["near_front"] == string(distance <= 1)
        @test close(bt["slope"], 0.16 / 200 * dimensional_time(1.0, p0))
        # solver_noise: the tighter run of FP_cut was cut, so the step patterns differ and U1 is not applied.
        sp = only(eb24_rows(tables["refinement.csv"], "sequence" => "SP", "id" => "v5-purity"))
        @test sp["noise"] == "" && occursin("step patterns not the same", sp["note"])
        # The bracket with two cut levels: one combination reaches another class, others are left out.
        brk = only(eb24_rows(tables["refinement.csv"], "sequence" => "BRK", "id" => "v5-purity"))
        @test brk["cut"] == "true true false"
        @test brk["class"] == "diverging" && brk["class_tau_bracket"] == "diverging/resolved"
        @test occursin("left out of the bracket", brk["note"]) && brk["p_fine_tau_min"] != ""
        # W8b question 3: the plain D001 entry is classified only, never extrapolated.
        tqn = only(eb24_rows(tables["refinement.csv"], "sequence" => "TQN", "id" => "v7-purity-min-pl0.07bar"))
        @test tqn["phi_o"] == "" && tqn["e_d"] == "" && tqn["gci"] == "" && occursin("never extrapolated", tqn["note"]) && tqn["class"] != ""
    end

    @testset "EB5b (borrowed): a floor from a run outside the sequence is labelled, and flagged within ten floors" begin
        near = only(eb24_rows(tables["refinement.csv"], "sequence" => "NEAR", "id" => "v5-purity"))
        @test (near["borrowed"], near["noise_run"], near["near_noise_floor"]) == ("true", "pn80", "true")
        far = only(eb24_rows(tables["refinement.csv"], "sequence" => "CT50", "id" => "v5-purity"))
        @test (far["borrowed"], far["near_noise_floor"]) == ("true", "false")
    end

    @testset "targets.csv" begin
        target = (combined::String, id::String, n::Integer, dt::Real; route::String = "") -> only(
            eb24_rows(
                tables["targets.csv"], "combined" => combined, "id" => id, "ncells" => string(n), "max_dt_s" => string(dt),
                (isempty(route) ? () : ("route" => route,))...,
            ),
        )
        # 3 × 3 pairs per combination and entry.
        @test length(eb24_rows(tables["targets.csv"], "combined" => "C_plain", "id" => "v5-purity")) == 9
        noise = abs(value("pn80_tight", 6) - value("pn80", 6))
        route_difference = abs(last_value("nn80") - last_value("pn80"))      # 0.5 + rho^6
        delta = EB24_RHO^5                                                  # celik2008 (A1)-(A3) with U7 (b): |Δ|/|λ_ave - 1|
        # A pair with a run and a Newton twin: the route difference as its CSS distance.
        x = target("C_plain", "v5-purity", 80, 1.0)
        @test (x["route"], x["run"], x["outside_fine_triples"]) == ("plain", "pn80", "false")
        @test close(x["e_space"], EB24_A * eb24_h(80)) && close(x["e_time"], EB24_B * τ1)
        @test close(x["e_it_css"], route_difference) && occursin("route difference", x["e_it_css_source"])
        @test close(x["bar"], EB24_A * eb24_h(80) + EB24_B * τ1 + noise + route_difference)
        # A pair with a run and no twin: |δ_iter| at its last cycle, the estimate.
        y = target("C_plain", "v5-purity", 40, 1.0)
        @test close(y["e_it_css"], delta) && occursin("estimate", y["e_it_css_source"])
        # A pair with no run, so no CSS distance: the bar is a lower bound, incomplete, and out of
        # the one-third check (placeholder until the user decides, F1/F3).
        z = target("C_plain", "v5-purity", 20, 2.0)
        @test z["run"] == ""
        @test close(z["e_space"], EB24_A * eb24_h(20)) && close(z["e_time"], EB24_B * τ2)
        @test z["e_it_css"] == "" && z["missing_parts"] == "css" && z["within_atol_over_3"] == "incomplete"
        @test close(z["bar"], EB24_A * eb24_h(20) + EB24_B * τ2 + noise)
        # The corner at (20, 4 s): its residual against Eq. (4) vanishes for additive errors.
        c = target("C_plain", "v5-purity", 20, 4.0)
        @test c["corner_run"] == "pc20_4"
        @test abs(parse(Float64, c["corner_residual"])) < 1.0e-9
        # The D001 entry on the Newton combination: the bar adds the D001 offset and |δ_iter| of the plain twin.
        d001 = css_reached(by_id["tp80"].errors)
        offset = abs(value("tp80", d001) - value("tn80", 0))
        delta_t = EB24_RHO^7
        noise_t = abs(value("tn80_tight", 0) - value("tn80", 0))
        τ1_t = eb24_tau(80, 1.0; table6 = true)
        # W8b question 3: a newton row (solver part only) and a plain row (+ D001 offset + |δ_iter|).
        routes = eb24_rows(tables["targets.csv"], "combined" => "C_t", "id" => "v7-purity-min-pl0.07bar", "ncells" => "80", "max_dt_s" => "1.0")
        @test sort([r["route"] for r in routes]) == ["newton", "plain"]
        wn = target("C_t", "v7-purity-min-pl0.07bar", 80, 1.0; route = "newton")
        @test wn["d001_offset"] == "" && close(wn["bar"], EB24_A * eb24_h(80) + EB24_B * τ1_t + noise_t)
        w = target("C_t", "v7-purity-min-pl0.07bar", 80, 1.0; route = "plain")
        @test close(w["d001_offset"], offset) && close(w["delta_iter_last"], delta_t)
        @test close(w["bar"], EB24_A * eb24_h(80) + EB24_B * τ1_t + noise_t + offset + delta_t)
        # A plain row at a pair whose Newton run has no plain twin: the D001 parts are not measured.
        wx = target("C_t", "v7-purity-min-pl0.07bar", 20, 1.0; route = "plain")
        @test wx["within_atol_over_3"] == "incomplete" && occursin("d001_offset", wx["missing_parts"])
        # The lower-bound entry passes through the one-third check like any other (default 12): the
        # smallest pair is the first complete pair, cheapest first, at or below atol/3, else the miss.
        atol = reference["v7-purity-min-pl0.07bar"].atol
        @test w["within_atol_over_3"] == string(parse(Float64, w["bar"]) <= atol / 3)
        newton_rows = eb24_rows(tables["targets.csv"], "combined" => "C_t", "id" => "v7-purity-min-pl0.07bar", "route" => "newton")
        complete = sort!([r for r in newton_rows if r["missing_parts"] == ""]; by = r -> (parse(Int, r["ncells"]) / parse(Float64, r["max_dt_s"]), parse(Int, r["ncells"])))
        @test !isempty(complete)
        passing = findfirst(r -> parse(Float64, r["bar"]) <= atol / 3, complete)
        chosen, met = passing === nothing ? (last(complete), "false") : (complete[passing], "true")
        @test all(r -> r["smallest_pair"] == "($(chosen["ncells"]); $(chosen["max_dt_s"]) s)" && r["smallest_pair_met"] == met, newton_rows)
        # The fixed-N entry: rows from the max_dt sequence at its N, with no space error.
        f = only(eb24_rows(tables["targets.csv"], "combined" => "CT50", "id" => "v10-uds-purity-n050", "max_dt_s" => "2.0"))
        @test f["e_space"] == ""
        @test close(f["e_time"], EB24_B * eb24_tau(50, 2.0))
        # F4 (a): the plain run's distance to the cyclic steady state is in the bar (no twin: |δ_iter|).
        # CT50's tolerance set (FP_plain) is at N = 80, where v10-uds-purity-n050 is not read, so its
        # solver floor is not measured: the bar is a lower bound and incomplete (placeholder P1).
        @test close(f["e_it_css"], delta) && f["missing_parts"] == "solver" && f["within_atol_over_3"] == "incomplete"
        @test close(f["bar"], EB24_B * eb24_tau(50, 2.0) + delta)
        # F4 (b): N = 75 has no time sequence: the time error of v5-purity in CT_plain (N = 80), labelled.
        g = only(eb24_rows(tables["targets.csv"], "id" => "v10-uds-purity-n075", "route" => "plain", "max_dt_s" => "1.0"))
        @test g["combined"] == "CT_plain" && occursin("borrowed from CT_plain (v5-purity)", g["note"])
        @test close(g["e_time"], EB24_B * τ1) && g["run"] == "p75" && close(g["e_it_css"], delta)
        # F4 (c): the pairs without a run lack the CSS part; the smallest pair is among the complete rows.
        g2 = only(eb24_rows(tables["targets.csv"], "id" => "v10-uds-purity-n075", "route" => "plain", "max_dt_s" => "2.0"))
        @test g2["within_atol_over_3"] == "incomplete" && g2["missing_parts"] == "css"
        @test g["smallest_pair"] == "(75; 1.0 s)"
        # Items 1-2: v10-uds-purity-n050 is read on both routes, each with its own rows; at (50, 1 s) the
        # plain row's run is p50_1 (tolerance 1e-6, as CT50's), never the 1e-8 run or the Newton run.
        f50 = eb24_rows(tables["targets.csv"], "id" => "v10-uds-purity-n050")
        @test sort(unique([r["route"] for r in f50])) == ["newton", "plain"]
        f1 = only(r for r in f50 if r["route"] == "plain" && r["max_dt_s"] == "1.0")
        @test f1["run"] == "p50_1" && close(f1["e_it_css"], delta)
        @test all(r -> r["run"] in ("n50_1", ""), [r for r in f50 if r["route"] == "newton"])
        # Item 5: the D001 entry on a plain combination: one row with a note, no extrapolation.
        tq = only(eb24_rows(tables["targets.csv"], "combined" => "C_tq", "id" => "v7-purity-min-pl0.07bar"))
        @test tq["e_d"] == "" && tq["bar"] == "" && occursin("never extrapolated", tq["note"])
        # Item 7: Newton levels read at a converged fallback cycle: the CSS part is missing (P1).
        m = target("C_m", "v5-purity", 40, 1.0)
        # The combination's own run at the pair, not CAP's c40 with the same settings.
        @test m["run"] == "m40"
        @test occursin("css (fallback cycle)", m["missing_parts"]) && m["within_atol_over_3"] == "incomplete"
        # P1: every level of C_m's fine triples was read at a fallback cycle, so each pair, with or without a run, lacks it.
        m0 = target("C_m", "v5-purity", 20, 2.0)
        @test m0["run"] == "" && occursin("css (fallback level in fine triple)", m0["missing_parts"]) && m0["within_atol_over_3"] == "incomplete"
        # P1: px40's twin mx40 was read at a fallback cycle: its route difference is not a measured CSS part.
        x40 = target("C_cut", "v5-purity", 40, 1.0)
        @test x40["run"] == "px40" && x40["e_it_css"] == "" && occursin("css (twin at fallback cycle)", x40["missing_parts"])
        # Open decision 24: C_cut's time triple holds a cut level (ptc80_2), noted on its pairs.
        @test occursin("open decision 24", x40["note"])
        @test !occursin("open decision 24", target("C_plain", "v5-purity", 40, 1.0)["note"])
        # Fixed N on the Newton route: v10-uds-purity-n075 borrows from CT_newton; its (75, 1 s) run is
        # n75_1, not the 1e-8 run listed before it.
        n75 = only(eb24_rows(tables["targets.csv"], "id" => "v10-uds-purity-n075", "route" => "newton", "max_dt_s" => "1.0"))
        @test n75["combined"] == "CT_newton" && n75["run"] == "n75_1"
        # Open decision 22: the corner row of targets.csv notes which τ its residual uses.
        @test occursin("open decision 22", c["note"])
    end

    @testset "corners.csv" begin
        # W8b question 3: no Eq. (4) prediction for the plain D001 entry at a plain corner.
        tqc = only(eb24_rows(tables["corners.csv"], "corner" => "TQC", "id" => "v7-purity-min-pl0.07bar"))
        @test tqc["predicted"] == "" && occursin("never extrapolated", tqc["note"])
        tol = only(eb24_rows(tables["corners.csv"], "corner" => "NC_tol"))
        @test occursin("Newton tol differs", tol["note"])
        unmatched = only(eb24_rows(tables["corners.csv"], "corner" => "PC_unmatched"))
        @test unmatched["predicted"] == "" && occursin("no combination", unmatched["note"])
        c = only(eb24_rows(tables["corners.csv"], "corner" => "PC", "id" => "v5-purity"))
        @test c["combined"] == "C_plain"
        @test close(c["predicted"], value("pc20_4", 6))
        @test abs(parse(Float64, c["residual"])) < 1.0e-9
    end

    @testset "css_distance.csv and iterative_error_check.csv" begin
        d = only(eb24_rows(tables["css_distance.csv"], "run" => "pn40", "id" => "v5-purity"))
        @test eb24_list(d["lambda"]) ≈ fill(EB24_RHO, 3) rtol = 1.0e-9
        @test close(d["delta_iter"], EB24_RHO^5)
        twin = only(eb24_rows(tables["css_distance.csv"], "run" => "pn80", "id" => "v5-purity"))
        @test twin["newton_twin"] == "nn80"
        @test close(twin["route_difference"], last_value("nn80") - last_value("pn80"))
        checks = eb24_rows(tables["iterative_error_check.csv"], "sequence" => "CN_plain", "id" => "v5-purity")
        @test sort([row["part"] for row in checks]) == ["css_delta_iter", "css_route_difference", "solver"]
        # W8b P2 (b): with a Newton twin, the verdict on the route difference and on the solver
        # part; Eq. (A3)'s δ_iter is written with no verdict.
        for row in checks
            ratio = parse(Float64, row["delta"]) / abs(parse(Float64, row["phi_1"]))
            expected = row["part"] == "css_delta_iter" ? "" : string(ratio <= parse(Float64, row["e_ext"]) / 10)
            @test row["passes"] == expected
        end
        @test occursin("route difference decides", only(r for r in checks if r["part"] == "css_delta_iter")["note"])
        @test close(only(r for r in checks if r["part"] == "css_delta_iter")["delta"], EB24_RHO^5)
        # P2 (b) and D017 for a profile row (V6), which has no per-cycle values: the route
        # difference to the Newton twin decides; Eq. (A3) has no estimate and no verdict.
        profile = eb24_rows(tables["iterative_error_check.csv"], "sequence" => "CT_plain", "id" => "v6-a-press-z0.10")
        @test sort([row["part"] for row in profile]) == ["css_delta_iter", "css_route_difference", "solver"]
        route = only(r for r in profile if r["part"] == "css_route_difference")
        profile_difference = eb33_expected(by_id["nn80"], "v6-a-press-z0.10", header) - eb33_expected(by_id["pn80"], "v6-a-press-z0.10", header)
        @test close(route["delta"], abs(profile_difference))
        ratio = parse(Float64, route["delta"]) / abs(parse(Float64, route["phi_1"]))
        @test route["passes"] == string(ratio <= parse(Float64, route["e_ext"]) / 10)
        estimate = only(r for r in profile if r["part"] == "css_delta_iter")
        @test estimate["delta"] == "" && estimate["passes"] == ""
        # A missing solver floor (SP: its set's step patterns differ) gives no delta and no verdict.
        sp = only(eb24_rows(tables["iterative_error_check.csv"], "sequence" => "SP", "id" => "v5-purity", "part" => "solver"))
        @test sp["delta"] == "" && sp["passes"] == "" && occursin("step patterns", sp["note"])
    end

    @testset "F8: a [[bed_end_sequences]] entry whose runs differ in script is refused" begin
        bad = deepcopy(config)
        bad["bed_end_sequences"] = [sequence("BE_bad", "ncells", ["bn20", "bn40", "pn80"], nothing)]
        bad_path = joinpath(inputs, "x1_report_eb24_bad.toml")
        open(io -> TOML.print(io, bad), bad_path, "w")
        @test_throws ArgumentError withenv(() -> call_sandbox(sandbox, :main, bad_path), "RESULTS_ROOT" => root)
    end

    @testset "bed_end.csv and replaced_runs.csv" begin
        b = only(eb24_rows(tables["bed_end.csv"], "run" => "bn40"))
        @test close(b["n_CO2_b_minus_paper_mol"], 0.01 * eb24_h(40))
        replaced = Dict(row["file"] => row["identical"] for row in tables["replaced_runs.csv"].rows)
        @test replaced["config.toml"] == "false"
        @test replaced["performance.csv"] == "true"
        @test !haskey(replaced, "provenance.toml")
    end
end

@testset "EB2c (i): a breakthrough's step measure comes from its exit.csv steps, cuts included [W7 question 5; D013]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    common = Module(gensym(:common))
    Base.include(common, joinpath(repository, "experiments", "common", "haghpanah2013.jl"))
    header = sandbox_global(common, :PERFORMANCE_HEADER)
    root = mktempdir()
    run = (; id = "bt_cut", route = :breakthrough, point = :base, ncells = 50, max_dt = 0.5, tol = 1.0e-6, t_f = 1489.0, a = 0.1, ministeps = [10, 11], extra_t = [1005.0])
    eb33_write_run(root, run, header)
    sandbox = eb_report_sandbox()
    loaded = call_sandbox(sandbox, :load_run, root, "bt_cut")
    t = loaded.exit["t_s"]
    measure = call_sandbox(sandbox, :level_measure, loaded, "max_dt")
    @test measure.h == step_measure(diff([0.0; t]))
    @test measure.h != step_measure(call_sandbox(sandbox, :run_schedule, loaded))
end

@testset "P1 placeholder: the one-third check skips incomplete bars, so no pass is claimed on a lower bound [W8b, spec-verifier F1/F3]" begin
    sandbox = eb_report_sandbox()
    labels = ["(20; 4.0 s)", "(40; 2.0 s)", "(80; 1.0 s)"]
    # The cheapest pair's bar is a lower bound below atol/3; the next is complete and passes.
    bars = [(; bar = 0.1, missing_parts = "css"), (; bar = 0.2, missing_parts = ""), (; bar = 0.9, missing_parts = "")]
    check = call_sandbox(sandbox, :smallest_complete, labels, bars, [1, 2, 3], 0.75)
    @test (check.pair, check.met) == ("(40; 2.0 s)", true)
    @test call_sandbox(sandbox, :third_status, bars[1], 0.75) == "incomplete"
    @test call_sandbox(sandbox, :smallest_complete, labels[1:1], bars[1:1], [1], 0.75) === nothing
end

@testset "fixed_n_time_source: the nearest N among BT200, C30 and CT on the route, the first in config order on a tie [W8b F4 (b); open decision 6]" begin
    sandbox = eb_report_sandbox()
    extract = (id::String) -> (; id, kind = :performance, column = "purity", basis = "")
    limit = (; id = "lim", class = "limit", source = "performance", point = "base", cycle = "last", ncells = nothing, extract = extract("lim"))
    fixed = (n::Integer) -> (; id = "fx", class = "fixed_n", source = "performance", point = "base", cycle = "last", ncells = n, extract = extract("fx"))
    sequences = [
        (; name = "C30", variable = "max_dt", runs = ["a30"], noise_set = nothing),
        (; name = "CT_plain", variable = "max_dt", runs = ["a80"], noise_set = nothing),
        (; name = "CT_newton", variable = "max_dt", runs = ["n40"], noise_set = nothing),
    ]
    runs = Dict("a30" => (; ncells = 30, script = "cycle"), "a80" => (; ncells = 80, script = "cycle"), "n40" => (; ncells = 40, script = "css_cycle"))
    results = Dict(("C30", "lim") => (; tag = 1), ("CT_plain", "lim") => (; tag = 2), ("CT_newton", "lim") => (; tag = 3))
    choose = (n::Integer, route::String) -> Base.invokelatest(
        sandbox_global(sandbox, :fixed_n_time_source), (; sequences, map = [fixed(n), limit]), runs, fixed(n), results; route,
    )
    @test choose(70, "plain").sequence.name == "CT_plain"      # |70 - 80| < |70 - 30|
    @test choose(20, "plain").sequence.name == "C30"
    @test choose(55, "plain").sequence.name == "C30"           # a tie: the first in config order
    @test choose(55, "plain").borrowed && choose(55, "plain").id == "lim"
    @test choose(55, "newton").sequence.name == "CT_newton"    # only the entry's route
end

@testset "A Newton level's cut count is its steady cycle's ministeps minus the schedule's length [W7 question 5; open decision 7]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    common = Module(gensym(:common))
    Base.include(common, joinpath(repository, "experiments", "common", "haghpanah2013.jl"))
    header = sandbox_global(common, :PERFORMANCE_HEADER)
    root = mktempdir()
    run = (; id = "nk", route = :newton, point = :base, ncells = 20, max_dt = 1.0, tol = 1.0e-6, offset = 0.0, frozen = false, fallback_changes = Float64[], extra = Dict{String, Float64}())
    eb33_write_run(root, run, header)
    sandbox = eb_report_sandbox()
    loaded = call_sandbox(sandbox, :load_run, root, "nk")
    dt = call_sandbox(sandbox, :run_schedule, loaded)
    k = findfirst(==(0), loaded.timing["index"])
    loaded.timing["ministeps"][k] = length(dt) + 3
    measure = call_sandbox(sandbox, :compute_level_measure, loaded, "max_dt")
    @test measure.cut
    @test measure.lower ≈ step_measure(dt) - 3 * 1.0^2 / sum(dt) rtol = 1.0e-12
end
