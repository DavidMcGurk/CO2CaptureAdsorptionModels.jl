# Tests EB36 and EB38-EB44 of docs/plans/haghpanah2013-reproduction-x1-refinement.md (D018,
# decisions F1-F3, items 25-32): the combined error of experiments/x1_report.jl with a fine
# time set (`time_fine` on [[combined]]), on synthetic run directories written by EB33's
# writer, whose values are closed forms. Everything is written under mktempdir().
#
# Construction: every base run has value = constant + A h + B τ + K τ² (h = L/N in m, τ the
# step measure in s), so the space study is first order and both time studies are resolved
# with an observed order above 1, capped at the formal order 1 (M33). Capped, Eq. (4) over
# the two finest levels τ1 < τ2 gives φ_o = (r φ1 - φ2)/(r - 1) with r = τ2/τ1: the B terms
# cancel and K (r τ1² - τ2²)/(r - 1) = -K τ1 τ2, so φ_o = constant + A h - K τ1 τ2 for any
# ratio. The measured time error at a step τ_j on the shared grid (N = 80) is then
# φ(h1, τ_j) - φ_ox = B τ_j + K τ_j² + K τ_a τ_b, with τ_a, τ_b the fine set's two finest
# steps (0.25 and 0.5 s); at the shared step (1 s) this is the fine study's e_d[3].
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using TOML: TOML

@isdefined(eb24_tau) || include("x1_refinement_report_helpers.jl")

# EB38_K, EB39_OSC and EB38_T6_ERRORS are in x1_refinement_report_helpers.jl.
const EB38_X = 1.0e-3           # the synthetic cross term of corner NCF, its non-additive part
const EB39_DIV = (0.35, 0.61)   # purity above the shared run's at 2 and 4 s: CT_div diverging

"""
    eb38_steps(max_dt::Real) -> Int

The report steps of one base cycle on Mocca's schedule at `max_dt` (s), N = 80, as in
`eb24_tau`: a Newton level whose steady cycle takes more ministeps (EB33_REPORT_STEPS) is
cut (open decision 7).
"""
eb38_steps(max_dt::Real) =
    length(Mocca.cycle_schedule(cycle_process(haghpanah2013_parameters(); ncells = 80, max_dt, first_dt = 0.05 * max_dt, keep_step_pattern = false))[2])

"""
    eb38_runs(τ::Function) -> Vector{NamedTuple}

The synthetic runs of EB36 and EB38-EB44 (EB33's fields), with `τ(n, dt; table6)` the step
measure (s) of `eb24_tau`. Base offsets are `eb24_offset` plus EB38_K τ², Table 6 offsets
EB24's `t6` plus EB38_K τ².
"""
function eb38_runs(τ::Function)
    none = Dict{String, Float64}()
    base = (n::Integer, dt::Real) -> EB24_A * eb24_h(n) + EB24_B * τ(n, dt) + EB38_K * τ(n, dt)^2
    t6 = (n::Integer, dt::Real) -> 1.0 + EB24_A * eb24_h(n) + EB24_B * τ(n, dt; table6 = true) + EB38_K * τ(n, dt; table6 = true)^2
    newton = (id::String, n::Integer, dt::Real, offset::Real; tol::Real = 1.0e-6, point::Symbol = :base, extra::AbstractDict = none, converged::Bool = true) ->
    (; id, route = :newton, point, ncells = n, max_dt = dt, tol, offset, frozen = false, fallback_changes = Float64[], extra, converged)
    plain = (id::String, n::Integer, dt::Real, offset::Real; tol::Real = 1.0e-6, point::Symbol = :base, cycles::Integer = 6, errors::AbstractVector = fill(1.0, 6)) ->
    (; id, route = :plain, point, ncells = n, max_dt = dt, tol, cycles, offset, errors, extra = none, cut_cycle = 0, rho = EB24_RHO)
    t6plain = (id::String, n::Integer, dt::Real) -> plain(id, n, dt, t6(n, dt); point = :table6, cycles = 8, errors = EB38_T6_ERRORS)
    # Read at a converged fallback cycle (D010), with the trend cycle/8 of eb33_performance at
    # that cycle cancelled, so that its value is the base offset's.
    frozen = (id::String, dt::Real) -> begin
        run = merge(newton(id, 80, dt, base(80, dt)), (; frozen = true, fallback_changes = [1.0e-5, 1.0e-10]))
        trend = eb33_newton_cycles(run).read / 8
        merge(run, (; extra = Dict("purity" => -trend, "recovery" => -trend)))
    end
    return NamedTuple[
        # CN_newton, CT_newton, CTF_newton and the T* set FP_newton.
        newton("n20", 20, 1.0, base(20, 1.0)), newton("n40", 40, 1.0, base(40, 1.0)), newton("nn80", 80, 1.0, base(80, 1.0)),
        newton("nn80_tight", 80, 1.0, base(80, 1.0) + EB24_NOISE; tol = 1.0e-8),
        newton("nt80_4", 80, 4.0, base(80, 4.0)), newton("nt80_2", 80, 2.0, base(80, 2.0)),
        newton("nf80_05", 80, 0.5, base(80, 0.5); extra = Dict("recovery" => EB39_OSC)), newton("nf80_025", 80, 0.25, base(80, 0.25)),
        # T6-11: a fourth fine level, CTF4 = (1, 0.5, 0.25, 0.125 s).
        newton("nf80_0125", 80, 0.125, base(80, 0.125)),
        # CN_plain, CT_plain, CTF_plain and FP_plain.
        plain("pn20", 20, 1.0, base(20, 1.0)), plain("pn40", 40, 1.0, base(40, 1.0)), plain("pn80", 80, 1.0, base(80, 1.0)),
        plain("pn80_tight", 80, 1.0, base(80, 1.0) + EB24_NOISE; tol = 1.0e-8),
        plain("pt80_4", 80, 4.0, base(80, 4.0)), plain("pt80_2", 80, 2.0, base(80, 2.0)),
        plain("pf80_05", 80, 0.5, base(80, 0.5)), plain("pf80_025", 80, 0.25, base(80, 0.25)),
        # A fine level whose Newton solve did not converge (CTFm: missing values).
        newton("fm80_05", 80, 0.5, base(80, 0.5); converged = false),
        # A coarse set whose 2 s value is above the shared value by EB39_DIV[1], 4 s by EB39_DIV[2] (CT_div: diverging).
        newton("nd80_4", 80, 4.0, base(80, 4.0); extra = Dict("purity" => base(80, 1.0) + EB39_DIV[2] - base(80, 4.0))),
        newton("nd80_2", 80, 2.0, base(80, 2.0); extra = Dict("purity" => base(80, 1.0) + EB39_DIV[1] - base(80, 2.0))),
        # A coarse level whose value is excluded (CTm), and coarse and fine levels read at a converged fallback cycle.
        newton("x80_4", 80, 4.0, base(80, 4.0)), newton("x80_2", 80, 2.0, base(80, 2.0); converged = false),
        frozen("fb80_2", 2.0), frozen("ffb80_05", 0.5),
        # A plain fine set with a cut level (cut by eb24_cut! below), settings as pf80_05 and pf80_025.
        plain("pcut80_05", 80, 0.5, base(80, 0.5)), plain("pcut80_025", 80, 0.25, base(80, 0.25)),
        # Corners: at (20, 4 s) with the cross term EB38_X on τ(80, 4 s), and at 3 s, not a time level.
        newton("nc20_4", 20, 4.0, EB24_A * eb24_h(20) + EB24_B * τ(80, 4.0) + EB38_K * τ(80, 4.0)^2 + EB38_X),
        newton("nc20_3", 20, 3.0, base(20, 3.0)),
        # Fixed N = 75 with no time sequence at its N: Newton (borrows CT_newton) and plain (borrows CT_plain).
        newton("n75_4", 75, 4.0, base(75, 4.0)), newton("n75_2", 75, 2.0, base(75, 2.0)), newton("n75_1", 75, 1.0, base(75, 1.0)),
        plain("p75", 75, 1.0, base(75, 1.0)),
        # CT50, the own-N time sequence of v10-uds-purity-n050 (no combination).
        plain("p50_4", 50, 4.0, EB24_B * τ(50, 4.0)), plain("p50_2", 50, 2.0, EB24_B * τ(50, 2.0)), plain("p50_1", 50, 1.0, EB24_B * τ(50, 1.0)),
        # Table 6 at 0.07 bar, Newton: TN, TT, TTF and FP_t. At tf80_05 and tf80_025 the energy equals
        # tn80's (TTF within noise); at tf80_025 the purity is lowered by twice tn80's step from 0.5 s,
        # so |ε32/ε21| < 1/2, below ln r32/ln r21 ≈ 1 (TTF diverging).
        newton("tn20", 20, 1.0, t6(20, 1.0); point = :table6), newton("tn40", 40, 1.0, t6(40, 1.0); point = :table6),
        newton("tn80", 80, 1.0, t6(80, 1.0); point = :table6),
        newton("tn80_tight", 80, 1.0, t6(80, 1.0) + 2 * EB24_NOISE; tol = 1.0e-8, point = :table6),
        newton("tt80_4", 80, 4.0, t6(80, 4.0); point = :table6), newton("tt80_2", 80, 2.0, t6(80, 2.0); point = :table6),
        newton("tf80_05", 80, 0.5, t6(80, 0.5); point = :table6, extra = Dict("E_T_J_per_kg" => t6(80, 1.0) - t6(80, 0.5))),
        newton(
            "tf80_025", 80, 0.25, t6(80, 0.25); point = :table6,
            extra = Dict("E_T_J_per_kg" => t6(80, 1.0) - t6(80, 0.25), "purity" => -2 * (t6(80, 1.0) - t6(80, 0.5))),
        ),
        # Table 6 plain: tn80's twin with a D001 cycle, and the plain combination C_tq with its corner.
        t6plain("tp80", 80, 1.0), t6plain("tq20", 20, 1.0), t6plain("tq40", 40, 1.0), t6plain("tq80_4", 80, 4.0),
        t6plain("tq80_2", 80, 2.0), t6plain("tq80_05", 80, 0.5), t6plain("tq80_025", 80, 0.25), t6plain("tqc20_4", 20, 4.0),
    ]
end

@testset "EB36, EB38-EB44: x1_report.jl combined errors with a fine time set on synthetic runs equal the closed forms [X1 refinement D018; F1-F3; items 25-32; eca2019]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    common = Module(gensym(:common))
    Base.include(common, joinpath(repository, "experiments", "common", "haghpanah2013.jl"))
    header = sandbox_global(common, :PERFORMANCE_HEADER)
    reference_path = joinpath(repository, "test", "reference", "haghpanah2013.toml")
    reference = Dict(entry.id => entry for entry in load_reference(reference_path))
    # eb24_tau builds a process per call: each (N, max_dt, point) once.
    cache = Dict{Tuple{Int, Float64, Bool}, Float64}()
    τ = (n::Integer, dt::Real; table6::Bool = false) -> get!(() -> eb24_tau(n, dt; table6), cache, (Int(n), Float64(dt), table6))
    runs = eb38_runs(τ)
    by_id = Dict(run.id => run for run in runs)

    inputs = mktempdir()
    full_map = TOML.parsefile(joinpath(repository, "tools", "x1_observables.toml"))
    ids = [
        "v5-purity", "v5-recovery", "v10-uds-purity-n050", "v10-uds-purity-n075", "v10-uds-recovery-n075",
        "v7-energy-pl0.07bar", "v7-purity-min-pl0.07bar", "v7-recovery-min-pl0.07bar",
    ]
    map_path = joinpath(inputs, "observables.toml")
    map_rows = [row for row in full_map["observables"] if row["id"] in ids]
    @test sort([row["id"] for row in map_rows]) == sort(ids)
    open(io -> TOML.print(io, Dict("observables" => map_rows, "front_widths" => Any[], "not_covered" => Any[], "startup_tau" => full_map["startup_tau"])), map_path, "w")

    root = mktempdir()
    foreach(run -> eb33_write_run(root, run, header), runs)
    # A cut coarse level inside CT_plain's triple, and a cut fine level of CTFpc.
    eb24_cut!(root, "pt80_4", EB24_CUTS[1])
    eb24_cut!(root, "pcut80_05", EB24_CUTS[1])

    sequence = (name::String, variable::String, members::Vector{String}, set::Union{String, Nothing}) ->
    set === nothing ? Dict{String, Any}("name" => name, "variable" => variable, "runs" => members) :
        Dict{String, Any}("name" => name, "variable" => variable, "runs" => members, "noise_set" => set)
    combination = (name::String, space::String, time::String, fine::Union{String, Nothing}) ->
    fine === nothing ? Dict{String, Any}("name" => name, "space" => space, "time" => time) :
        Dict{String, Any}("name" => name, "space" => space, "time" => time, "time_fine" => fine)
    config = Dict{String, Any}(
        "seed" => 1,
        "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => 1),
        "inputs" => Dict("observable_map" => map_path, "reference_file" => reference_path),
        "sequences" => [
            sequence("CN_newton", "ncells", ["n20", "n40", "nn80"], "FP_newton"),
            sequence("CT_newton", "max_dt", ["nt80_4", "nt80_2", "nn80"], "FP_newton"),
            sequence("CTF_newton", "max_dt", ["nn80", "nf80_05", "nf80_025"], "FP_newton"),
            # CT_newton's runs for the combination without time_fine (two entries with one time share its time_fine).
            sequence("CTo", "max_dt", ["nt80_4", "nt80_2", "nn80"], "FP_newton"),
            sequence("CN_plain", "ncells", ["pn20", "pn40", "pn80"], "FP_plain"),
            sequence("CT_plain", "max_dt", ["pt80_4", "pt80_2", "pn80"], "FP_plain"),
            sequence("CTF_plain", "max_dt", ["pn80", "pf80_05", "pf80_025"], "FP_plain"),
            sequence("TN", "ncells", ["tn20", "tn40", "tn80"], "FP_t"),
            sequence("TT", "max_dt", ["tt80_4", "tt80_2", "tn80"], "FP_t"),
            sequence("TTF", "max_dt", ["tn80", "tf80_05", "tf80_025"], "FP_t"),
            sequence("CTfm", "max_dt", ["nt80_4", "nt80_2", "nn80"], "FP_newton"),
            sequence("CTFm", "max_dt", ["nn80", "fm80_05", "nf80_025"], "FP_newton"),
            sequence("CT_div", "max_dt", ["nd80_4", "nd80_2", "nn80"], "FP_newton"),
            sequence("CTm", "max_dt", ["x80_4", "x80_2", "nn80"], "FP_newton"),
            sequence("CTfb", "max_dt", ["x80_4", "fb80_2", "nn80"], "FP_newton"),
            sequence("CTffb", "max_dt", ["nt80_4", "nt80_2", "nn80"], "FP_newton"),
            sequence("CTFfb", "max_dt", ["nn80", "ffb80_05", "nf80_025"], "FP_newton"),
            sequence("CTpc", "max_dt", ["pt80_4", "pt80_2", "pn80"], "FP_plain"),
            sequence("CTFpc", "max_dt", ["pn80", "pcut80_05", "pcut80_025"], "FP_plain"),
            sequence("TQN", "ncells", ["tq20", "tq40", "tp80"], nothing),
            sequence("TQT", "max_dt", ["tq80_4", "tq80_2", "tp80"], nothing),
            sequence("TQTF", "max_dt", ["tp80", "tq80_05", "tq80_025"], nothing),
            sequence("CT50", "max_dt", ["p50_4", "p50_2", "p50_1"], "FP_plain"),
            # T6-11: CT_newton's runs, and a four-run fine set from its finest run.
            sequence("CT4o", "max_dt", ["nt80_4", "nt80_2", "nn80"], "FP_newton"),
            sequence("CTF4", "max_dt", ["nn80", "nf80_05", "nf80_025", "nf80_0125"], "FP_newton"),
        ],
        "fixed_n" => [Dict("name" => "CV", "runs" => ["n75_4", "n75_2", "n75_1", "p75"])],
        "corners" => [
            Dict("name" => "NCF", "label" => "combined-error check", "run" => "nc20_4", "finest" => "nn80"),
            Dict("name" => "NCF3", "label" => "off the time levels", "run" => "nc20_3", "finest" => "nn80"),
            Dict("name" => "TQC", "label" => "plain D001 corner", "run" => "tqc20_4", "finest" => "tp80"),
        ],
        "newton_plain" => [
            Dict("name" => "twin80", "newton" => "nn80", "plain" => "pn80"),
            Dict("name" => "twin_t80", "newton" => "tn80", "plain" => "tp80"),
        ],
        "tolerance_sets" => [
            Dict("name" => "FP_newton", "runs" => ["nn80", "nn80_tight"]),
            Dict("name" => "FP_plain", "runs" => ["pn80", "pn80_tight"]),
            Dict("name" => "FP_t", "runs" => ["tn80", "tn80_tight"]),
        ],
        "noise_floor" => Dict("last_cycles" => 3),
        "peclet" => EB33_PECLET,
        "refinement" => Dict("formal_order" => 1.0, "flag_factor" => 10.0),
        "combined" => [
            combination("C_newton", "CN_newton", "CT_newton", "CTF_newton"),
            combination("C_plain", "CN_plain", "CT_plain", "CTF_plain"),
            combination("C_old", "CN_newton", "CTo", nothing),
            combination("C_t6", "TN", "TT", "TTF"),
            combination("C_fmiss", "CN_newton", "CTfm", "CTFm"),
            combination("C_div", "CN_newton", "CT_div", "CTF_newton"),
            combination("C_cmiss", "CN_newton", "CTm", "CTF_newton"),
            combination("C_cfb", "CN_newton", "CTfb", "CTF_newton"),
            combination("C_ffb", "CN_newton", "CTffb", "CTFfb"),
            combination("C_pcut", "CN_plain", "CTpc", "CTFpc"),
            combination("C_tq", "TQN", "TQT", "TQTF"),
            combination("C_four", "CN_newton", "CT4o", "CTF4"),
        ],
    )
    config_path = joinpath(inputs, "x1_report_eb38.toml")
    open(io -> TOML.print(io, config), config_path, "w")
    sandbox = eb_report_sandbox()

    @testset "EB36: [[combined]] time_fine is accepted for a three-run max_dt sequence whose coarsest run is the time sequence's finest run, and refused naming the value otherwise [X1 refinement W8b Q1; D018]" begin
        refused = (change::Function, words::Vector{String}) -> begin
            bad = deepcopy(config)
            change(bad)
            eb33_refused(sandbox, root, bad, words)
        end
        entry = (bad::AbstractDict) -> only(c for c in bad["combined"] if c["name"] == "C_newton")
        add = (bad::AbstractDict, name::String, members::Vector{String}) -> push!(bad["sequences"], sequence(name, "max_dt", members, nothing))
        # (i) no such sequence, (ii) an N sequence, (iii) the time sequence itself.
        refused(bad -> (entry(bad)["time_fine"] = "CTF_none"), ["C_newton", "CTF_none"])
        refused(bad -> (entry(bad)["time_fine"] = "CN_newton"), ["C_newton", "CN_newton"])
        refused(bad -> (entry(bad)["time_fine"] = "CT_newton"), ["C_newton", "CT_newton"])
        # (iv) an empty (placeholder) sequence.
        refused(["C_newton", "CTF_empty"]) do bad
            add(bad, "CTF_empty", String[])
            entry(bad)["time_fine"] = "CTF_empty"
        end
        # (v) one, two and five runs (all directories exist, so only the count can refuse them);
        # four runs are accepted (T6-11, amended for item 1: docs/plans/mpc-official-runs-tests.md).
        refused(["C_newton", "CTF_one", "1"]) do bad
            add(bad, "CTF_one", ["nn80"])
            entry(bad)["time_fine"] = "CTF_one"
        end
        refused(["C_newton", "CTF_two", "2"]) do bad
            add(bad, "CTF_two", ["nn80", "nf80_05"])
            entry(bad)["time_fine"] = "CTF_two"
        end
        refused(["C_newton", "CTF_five", "5"]) do bad
            add(bad, "CTF_five", ["nn80", "nf80_05", "nf80_025", "nf80_0125", "fm80_05"])
            entry(bad)["time_fine"] = "CTF_five"
        end
        # (vi) a coarsest run other than the time sequence's finest.
        refused(["C_newton", "CTF_shift", "nt80_2", "nn80"]) do bad
            add(bad, "CTF_shift", ["nt80_2", "nf80_05", "nf80_025"])
            entry(bad)["time_fine"] = "CTF_shift"
        end
        # (vii) time and time_fine swapped: refused by the coarsest-run check, naming both runs.
        refused(["C_newton", "nt80_4", "nf80_025"]) do bad
            entry(bad)["time"], entry(bad)["time_fine"] = "CTF_newton", "CT_newton"
        end
        # (viii) two entries with the same time and different time_fine (item 25).
        refused(bad -> push!(bad["combined"], combination("C_dup", "CN_newton", "CT_newton", "CTFm")), ["CT_newton", "CTF_newton", "CTFm"])
        # (ix) not a string.
        refused(bad -> (entry(bad)["time_fine"] = 3), ["C_newton", "time_fine", "3"])
        # (x) a misspelled key, refused by the unknown-entry check of [[combined]], which names the table and the key.
        refused(["combined", "time_fines"]) do bad
            entry(bad)["time_fines"] = pop!(entry(bad), "time_fine")
        end
    end

    directory = withenv(() -> call_sandbox(sandbox, :main, config_path), "RESULTS_ROOT" => root)
    tables = Dict(file => eb_csv_rows(joinpath(directory, file)) for file in ("refinement.csv", "targets.csv", "corners.csv"))

    value = (id::String, cycle::Integer, column::String) -> eb33_performance(by_id[id], cycle, column, header)
    τa, τb, τm, τ2, τ4 = (τ(80, dt) for dt in (0.25, 0.5, 1.0, 2.0, 4.0))
    # The measured time error against CTF's capped limit at a step τ_j on N = 80 (header comment).
    e_time = (τj::Real) -> EB24_B * τj + EB38_K * τj^2 + EB38_K * τa * τb
    # Newton purity at its read cycle 0, less the offset (eb33_performance).
    C = findfirst(==("purity"), header) + 0.5
    grid, steps = (20, 40, 80), (4.0, 2.0, 1.0, 0.5, 0.25)
    noise = abs(value("nn80_tight", 0, "purity") - value("nn80", 0, "purity"))
    # Round-off over a few operations on values of order 30, and the fixed point of U2 (1e-12).
    close = (field::AbstractString, expected::Real) -> isapprox(parse(Float64, field), expected; rtol = 1.0e-8, atol = 1.0e-10)
    target = (combined::String, id::String, n::Integer, dt::Real; route::String = "") -> only(
        eb24_rows(
            tables["targets.csv"], "combined" => combined, "id" => id, "ncells" => string(n), "max_dt_s" => string(dt),
            (isempty(route) ? () : ("route" => route,))...,
        ),
    )
    refined = (name::String, id::String) -> only(eb24_rows(tables["refinement.csv"], "sequence" => name, "id" => id))
    empty_fields = ("e_space", "e_time", "e_d", "bar_discretisation", "bar", "within_atol_over_3", "smallest_pair")

    @testset "EB38: with a resolved fine time study, targets.csv takes φ_ox and p_t from it, Eq. (10) at the shared point from its e_d at that level, and the measured time error φ(h1, τ_j) - φ_ox at every coarse and fine level; a combination without time_fine keeps Eq. (4) [eca2019, Eqs. (4), (10); D015; D018; W8b Q1-Q2]" begin
        @test isdir(directory)
        # Item 30: no new columns.
        @test tables["targets.csv"].header == EB_REPORT_HEADERS["targets.csv"]
        @test tables["corners.csv"].header == EB_REPORT_HEADERS["corners.csv"]
        # refinement.csv stays one-variable: the fine set is a sequence, finest first, its shared run level 3.
        fine = refined("CTF_newton", "v5-purity")
        @test eb24_list(fine["levels"]) == [0.25, 0.5, 1.0]
        @test (fine["class"], fine["capped"]) == ("resolved", "true")
        @test close(fine["phi_o"], C + EB24_A * eb24_h(80) - EB38_K * τa * τb)
        coarse = refined("CT_newton", "v5-purity")
        @test (coarse["class"], coarse["capped"]) == ("resolved", "true")
        @test close(coarse["phi_o"], C + EB24_A * eb24_h(80) - EB38_K * τm * τ2)

        @test length(eb24_rows(tables["targets.csv"], "combined" => "C_newton", "id" => "v5-purity")) == 15
        for n in grid, dt in steps
            x = target("C_newton", "v5-purity", n, dt)
            es, et = EB24_A * eb24_h(n), e_time(τ(80, dt))
            @test x["route"] == "newton"
            @test close(x["e_space"], es) && close(x["e_time"], et)
            @test close(x["e_d"], es + et) && close(x["bar_discretisation"], es + et)
            @test close(x["e_it_solver"], noise) && close(x["bar"], es + et + noise) && x["missing_parts"] == ""
            @test occursin("CTF_newton", x["note"]) && occursin("D018", x["note"])
        end
        # The plain combination: the plain constant cancels in both errors.
        for n in grid, dt in steps
            x = target("C_plain", "v5-purity", n, dt)
            @test close(x["e_space"], EB24_A * eb24_h(n)) && close(x["e_time"], e_time(τ(80, dt)))
            @test occursin("CTF_plain", x["note"]) && occursin("D018", x["note"])
        end
        # A fine plain level with no twin: |δ_iter| at its last cycle (as EB24's (40, 1 s)).
        y = target("C_plain", "v5-purity", 80, 0.5)
        @test y["run"] == "pf80_05" && close(y["e_it_css"], EB24_RHO^5) && occursin("estimate", y["e_it_css_source"])

        # Without time_fine: CTo's own capped limit and Eq. (4) with p_t = 1 off its levels.
        old = eb24_rows(tables["targets.csv"], "combined" => "C_old", "id" => "v5-purity")
        @test length(old) == 9
        e_old = EB24_B * τm + EB38_K * τm^2 + EB38_K * τm * τ2
        @test close(target("C_old", "v5-purity", 80, 1.0)["e_time"], e_old)
        @test close(target("C_old", "v5-purity", 20, 2.0)["e_time"], e_old * τ2 / τm)
        @test !any(r -> occursin("D018", r["note"]), old)
    end

    @testset "EB39: the space and fine time studies gate the combined error and the coarse study's class does not: an unresolved fine study gives no error with a note naming it, a diverging coarse study still gives one [X1 plan decision 17; D018]" begin
        @test refined("CTF_newton", "v5-recovery")["class"] == "oscillatory"
        @test refined("CT_newton", "v5-recovery")["class"] == "resolved"
        @test refined("TTF", "v7-purity-min-pl0.07bar")["class"] == "diverging"
        @test refined("TTF", "v7-energy-pl0.07bar")["class"] == "within_noise"
        @test refined("TT", "v7-purity-min-pl0.07bar")["class"] == "resolved"
        @test refined("TT", "v7-energy-pl0.07bar")["class"] == "resolved"
        @test refined("CTFm", "v5-purity")["class"] == "missing_values"
        @test refined("CTfm", "v5-purity")["class"] == "resolved"
        @test refined("CT_div", "v5-purity")["class"] == "diverging"
        # (a)-(c): every pair row, both routes of the Table 6 entries read at the D001 cycle.
        gated = [
            ("C_newton", "v5-recovery", "CTF_newton", "oscillatory", 15),
            ("C_t6", "v7-purity-min-pl0.07bar", "TTF", "diverging", 30),
            ("C_t6", "v7-energy-pl0.07bar", "TTF", "within_noise", 30),
            ("C_fmiss", "v5-purity", "CTFm", "missing_values", 15),
        ]
        for (combined, id, fine, fine_class, n_rows) in gated
            rows = eb24_rows(tables["targets.csv"], "combined" => combined, "id" => id)
            @test length(rows) == n_rows
            n_rows == 30 && @test sort(unique([r["route"] for r in rows])) == ["newton", "plain"]
            for r in rows
                @test all(field -> r[field] == "", empty_fields)
                @test occursin("no combined error", r["note"]) && occursin(fine, r["note"]) && occursin(fine_class, r["note"])
            end
        end
        # (d): CT_div's 2 and 4 s values are the shared value plus EB39_DIV, so e_time there is e_time(τ_m) plus those.
        above = Dict(4.0 => EB39_DIV[2], 2.0 => EB39_DIV[1])
        for n in grid, dt in steps
            x = target("C_div", "v5-purity", n, dt)
            et = haskey(above, dt) ? e_time(τm) + above[dt] : e_time(τ(80, dt))
            @test close(x["e_time"], et) && close(x["e_d"], EB24_A * eb24_h(n) + et)
        end
    end

    @testset "EB40: a coarse time level enters e_time by its value alone: an excluded value leaves its column without an error, a value read at a converged fallback cycle leaves its column's bars lower bounds; the triple rule applies to the space and fine studies [D015; D010; X1 plan P1; D018]" begin
        @test refined("CTm", "v5-purity")["class"] == "missing_values"
        for n in grid, dt in steps
            x = target("C_cmiss", "v5-purity", n, dt)
            if dt == 2.0
                @test x["e_time"] == x["e_d"] == x["bar"] == "" && occursin("x80_2", x["note"])
            else
                @test close(x["e_time"], e_time(τ(80, dt))) && close(x["e_d"], EB24_A * eb24_h(n) + e_time(τ(80, dt)))
            end
        end
        for n in grid, dt in steps
            x = target("C_cfb", "v5-purity", n, dt)
            @test !occursin("fallback level in fine triple", x["missing_parts"])
            if dt == 2.0
                @test occursin("css (fallback level in time error)", x["missing_parts"]) && x["within_atol_over_3"] == "incomplete"
                # The pair's own run is fb80_2 only at N = 80.
                @test occursin("css (fallback cycle)", x["missing_parts"]) == (n == 80)
                @test close(x["e_time"], e_time(τ2))
            else
                @test x["missing_parts"] == ""
            end
        end
        rows = eb24_rows(tables["targets.csv"], "combined" => "C_ffb", "id" => "v5-purity")
        @test length(rows) == 15
        @test all(r -> occursin("css (fallback level in fine triple)", r["missing_parts"]), rows)
    end

    @testset "EB41: pairs cover every grid level × every coarse and fine time level once, outside_fine_triples is measured against the fine triples, the cheapest-first order includes the fine steps, and only a cut fine level is noted [W8b Q2 (a); X1 plan decisions 11, 23, 24; D015; D018]" begin
        rows = eb24_rows(tables["targets.csv"], "combined" => "C_newton", "id" => "v5-purity")
        pairs = [(r["ncells"], r["max_dt_s"]) for r in rows]
        @test length(rows) == 15 && allunique(pairs) && count(==(("80", "1.0")), pairs) == 1
        @test target("C_newton", "v5-purity", 80, 0.5)["run"] == "nf80_05"
        @test target("C_newton", "v5-purity", 80, 0.25)["run"] == "nf80_025"
        for n in (20, 40), dt in (0.5, 0.25)
            x = target("C_newton", "v5-purity", n, dt)
            @test x["run"] == "" && x["missing_parts"] == ""
        end
        @test all(r -> r["outside_fine_triples"] == string(parse(Float64, r["max_dt_s"]) in (2.0, 4.0)), rows)

        # The one-third check over the complete closed-form bars, ordered by N/max_dt, then N.
        atol = reference["v5-purity"].atol
        smallest = (bars::AbstractVector) -> begin
            sorted = sort(bars; by = b -> (b.n / b.dt, b.n))
            k = findfirst(b -> b.bar <= atol / 3, sorted)
            chosen = k === nothing ? last(sorted) : sorted[k]
            ("($(chosen.n); $(chosen.dt) s)", string(k !== nothing))
        end
        newton_bars = [(; n, dt, bar = EB24_A * eb24_h(n) + e_time(τ(80, dt)) + noise) for n in grid for dt in steps]
        expected = smallest(newton_bars)
        @test expected == ("(80; 0.25 s)", "false")
        @test all(r -> (r["smallest_pair"], r["smallest_pair_met"]) == expected, rows)
        # Plain: complete only at pairs with a run; the CSS part the route difference at (80, 1 s), else |δ_iter|.
        noise_p = abs(value("pn80_tight", 6, "purity") - value("pn80", 6, "purity"))
        route_difference = abs(value("nn80", 0, "purity") - value("pn80", 6, "purity"))
        delta = EB24_RHO^5
        with_run = [(20, 1.0), (40, 1.0), [(80, dt) for dt in steps]...]
        plain_bars = [
            (; n, dt, bar = EB24_A * eb24_h(n) + e_time(τ(80, dt)) + noise_p + ((n, dt) == (80, 1.0) ? route_difference : delta))
                for (n, dt) in with_run
        ]
        plain_rows = eb24_rows(tables["targets.csv"], "combined" => "C_plain", "id" => "v5-purity")
        @test length(plain_rows) == 15
        @test all(r -> (r["smallest_pair"], r["smallest_pair_met"]) == smallest(plain_bars), plain_rows)
        x = target("C_plain", "v5-purity", 40, 0.5)
        @test x["missing_parts"] == "css" && x["within_atol_over_3"] == "incomplete"

        # Cut coarse levels give no note: CT_plain's pt80_4 (eb24_cut!) and CT_newton's 2 and 4 s levels,
        # whose steady cycle takes EB33_REPORT_STEPS ministeps, more than the schedule's steps.
        cut = [eb38_steps(dt) < EB33_REPORT_STEPS for dt in (1.0, 2.0, 4.0)]
        @test cut == [false, true, true]
        @test refined("CT_newton", "v5-purity")["cut"] == join(string.(cut), " ")
        @test refined("CT_plain", "v5-purity")["cut"] == "false false true"
        @test !any(r -> occursin("open decision 24", r["note"]), plain_rows)
        @test !any(r -> occursin("open decision 24", r["note"]), rows)
        # The old path still notes them (C_old's time triple is CT_newton's runs).
        @test all(r -> occursin("open decision 24", r["note"]), eb24_rows(tables["targets.csv"], "combined" => "C_old", "id" => "v5-purity"))
        # A cut fine level is noted, and the combination's own level run is taken before pf80_05 (decision 23).
        @test refined("CTFpc", "v5-purity")["cut"] == "false true false"
        pcut = eb24_rows(tables["targets.csv"], "combined" => "C_pcut", "id" => "v5-purity")
        @test length(pcut) == 15 && all(r -> occursin("open decision 24", r["note"]), pcut)
        @test target("C_pcut", "v5-purity", 80, 0.5)["run"] == "pcut80_05"
    end

    @testset "EB42: a corner is predicted with the measured time error at its max_dt, the same in targets.csv and corners.csv, so its residual is the non-additive part alone; without that time level there is no prediction [eca2019, Eq. (4); X1 plan decisions 15, 22; D018]" begin
        corner = (name::String, combined::String, id::String) ->
        only(eb24_rows(tables["corners.csv"], "corner" => name, "combined" => combined, "id" => id))
        space20 = EB24_A * eb24_h(20)
        f4 = EB24_B * τ4 + EB38_K * τ4^2
        c = corner("NCF", "C_newton", "v5-purity")
        # φ_o = C - K τ_a τ_b, plus e_space at N = 20 and e_time at 4 s.
        @test close(c["predicted"], C + space20 + f4)
        @test close(c["residual"], EB38_X)
        @test close(c["bar"], space20 + f4 + EB38_K * τa * τb)
        @test c["outside_fine_triples"] == "true"
        d = corner("NCF", "C_div", "v5-purity")
        @test close(d["residual"], f4 + EB38_X - (EB24_B * τm + EB38_K * τm^2 + EB39_DIV[2]))
        @test isempty(eb24_rows(tables["corners.csv"], "corner" => "NCF", "combined" => "C_newton", "id" => "v5-recovery"))
        # The old path: φ_o = C - K τ_m τ_2 and Eq. (4) at order 1 at the corner run's own τ.
        o = corner("NCF", "C_old", "v5-purity")
        e_old = EB24_B * τm + EB38_K * τm^2 + EB38_K * τm * τ2
        @test close(o["predicted"], C - EB38_K * τm * τ2 + space20 + e_old * τ(20, 4.0) / τm)
        @test occursin("open decision 22", o["note"])
        c3 = corner("NCF3", "C_newton", "v5-purity")
        @test c3["predicted"] == "" && occursin("no time level at", c3["note"]) && occursin("3.0", c3["note"])
        x = target("C_newton", "v5-purity", 20, 4.0)
        @test x["corner_run"] == "nc20_4" && close(x["corner_residual"], parse(Float64, c["residual"]))
        @test !occursin("open decision 22", x["note"])
    end

    @testset "EB43: fixed-N entries borrowing from CT_newton or CT_plain take the time error against their combination's fine limit, gated on the fine class, at the source's levels only, and a source level outside the fine set read at a converged fallback cycle leaves its row incomplete; an own-N source is unchanged [X1 plan Sec. 2.4, F4 (b), P1, item 28; D010; D015; D018]" begin
        rows = eb24_rows(tables["targets.csv"], "id" => "v10-uds-purity-n075", "route" => "newton")
        @test sort([parse(Float64, r["max_dt_s"]) for r in rows]) == [1.0, 2.0, 4.0]
        for r in rows
            dt = parse(Float64, r["max_dt_s"])
            et = e_time(τ(80, dt))
            @test r["combined"] == "CT_newton" && r["e_space"] == ""
            @test close(r["e_time"], et) && close(r["e_d"], et) && close(r["bar_discretisation"], abs(et))
            @test r["outside_fine_triples"] == string(dt != 1.0)
            @test occursin("borrowed from CT_newton (v5-purity)", r["note"]) && occursin("CTF_newton", r["note"])
        end
        recovery = eb24_rows(tables["targets.csv"], "id" => "v10-uds-recovery-n075", "route" => "newton")
        @test length(recovery) == 3
        @test all(r -> r["e_time"] == "" && occursin("CTF_newton", r["note"]) && occursin("oscillatory", r["note"]), recovery)
        p = only(eb24_rows(tables["targets.csv"], "id" => "v10-uds-purity-n075", "route" => "plain", "max_dt_s" => "1.0"))
        @test p["run"] == "p75" && close(p["e_time"], e_time(τm))
        for dt in (4.0, 2.0, 1.0)
            f = only(eb24_rows(tables["targets.csv"], "combined" => "CT50", "id" => "v10-uds-purity-n050", "max_dt_s" => string(dt)))
            @test close(f["e_time"], EB24_B * τ(50, dt))
        end
        # Item 28 at fixed N: CT_newton's 2 s level replaced by fb80_2, read at a converged fallback
        # cycle and not a CTF_newton run, with the same value as nt80_2; only the 2 s row is incomplete.
        fb_config = deepcopy(config)
        only(s for s in fb_config["sequences"] if s["name"] == "CT_newton")["runs"] = ["nt80_4", "fb80_2", "nn80"]
        fb_path = joinpath(mktempdir(), "x1_report_eb43.toml")
        open(io -> TOML.print(io, fb_config), fb_path, "w")
        fb_directory = withenv(() -> call_sandbox(sandbox, :main, fb_path), "RESULTS_ROOT" => root)
        fb_rows = eb24_rows(eb_csv_rows(joinpath(fb_directory, "targets.csv")), "id" => "v10-uds-purity-n075", "route" => "newton")
        @test sort([parse(Float64, r["max_dt_s"]) for r in fb_rows]) == [1.0, 2.0, 4.0]
        for r in fb_rows
            dt = parse(Float64, r["max_dt_s"])
            @test r["combined"] == "CT_newton" && close(r["e_time"], e_time(τ(80, dt)))
            @test occursin("css (fallback level in time error)", r["missing_parts"]) == (dt == 2.0)
            dt == 2.0 && @test r["within_atol_over_3"] == "incomplete"
        end
    end

    @testset "T6-11: a four-run time_fine from the time sequence's finest run is accepted; its limit and order come from the finest three runs, and the shared level, outside the fine triple, takes e_time = φ(h1, τ_m) - φ_ox in closed form [D018 amendment (Q2 (a)); D015; eca2019, Eqs. (4), (8)-(10)]" begin
        τc = τ(80, 0.125)
        # Capped at order 1 over the finest three (0.125, 0.25, 0.5 s): φ_ox = C + A h - K τ_c τ_a.
        e_four = (τj::Real) -> EB24_B * τj + EB38_K * τj^2 + EB38_K * τc * τa
        fine = refined("CTF4", "v5-purity")
        @test eb24_list(fine["levels"]) == [0.125, 0.25, 0.5, 1.0]
        @test (fine["class"], fine["capped"]) == ("resolved", "true")
        @test close(fine["phi_o"], C + EB24_A * eb24_h(80) - EB38_K * τc * τa)
        rows = eb24_rows(tables["targets.csv"], "combined" => "C_four", "id" => "v5-purity")
        @test length(rows) == length(grid) * 6
        for n in grid, dt in (4.0, 2.0, 1.0, 0.5, 0.25, 0.125)
            x = target("C_four", "v5-purity", n, dt)
            es, et = EB24_A * eb24_h(n), e_four(τ(80, dt))
            @test close(x["e_space"], es) && close(x["e_time"], et) && close(x["e_d"], es + et)
            @test x["outside_fine_triples"] == string(!(dt in (0.5, 0.25, 0.125)))
        end
        # The shared level is the set's first run, nn80 at 1 s, outside the fine triple.
        shared = target("C_four", "v5-purity", 80, 1.0)
        @test shared["run"] == "nn80" && shared["outside_fine_triples"] == "true"
        @test occursin("CTF4", shared["note"]) && occursin("D018", shared["note"])
    end

    @testset "EB44: with time_fine, the D001 plain guard still gives one row and no corner prediction, and a Newton combination's plain rows add the D001 parts to the same measured e_time [W8b Q3; D001; D018]" begin
        tq = only(eb24_rows(tables["targets.csv"], "combined" => "C_tq", "id" => "v7-purity-min-pl0.07bar"))
        @test tq["e_d"] == "" && tq["bar"] == "" && occursin("never extrapolated", tq["note"])
        tqc = only(eb24_rows(tables["corners.csv"], "corner" => "TQC", "id" => "v7-purity-min-pl0.07bar"))
        @test tqc["predicted"] == "" && occursin("never extrapolated", tqc["note"])

        id = "v7-recovery-min-pl0.07bar"
        τ6 = (dt::Real) -> τ(80, dt; table6 = true)
        e_time6 = (τj::Real) -> EB24_B * τj + EB38_K * τj^2 + EB38_K * τ6(0.25) * τ6(0.5)
        noise_t = abs(value("tn80_tight", 0, "recovery") - value("tn80", 0, "recovery"))
        for n in grid, dt in steps
            wn, wp = target("C_t6", id, n, dt; route = "newton"), target("C_t6", id, n, dt; route = "plain")
            es, et = EB24_A * eb24_h(n), e_time6(τ6(dt))
            @test close(wn["e_space"], es) && close(wn["e_time"], et)
            @test close(wn["e_d"], es + et) && close(wn["bar_discretisation"], es + et)
            @test all(field -> wp[field] == wn[field], ("e_space", "e_time", "e_d", "bar_discretisation"))
            if (n, dt) != (80, 1.0)
                @test wp["within_atol_over_3"] == "incomplete"
                @test occursin("d001_offset", wp["missing_parts"]) && occursin("delta_iter", wp["missing_parts"])
            end
        end
        d001 = css_reached(by_id["tp80"].errors)
        offset = abs(value("tp80", d001, "recovery") - value("tn80", 0, "recovery"))
        delta_t = EB24_RHO^7
        newton_bar = EB24_A * eb24_h(80) + e_time6(τ6(1.0)) + noise_t
        @test close(target("C_t6", id, 80, 1.0; route = "newton")["bar"], newton_bar)
        w = target("C_t6", id, 80, 1.0; route = "plain")
        @test close(w["d001_offset"], offset) && close(w["delta_iter_last"], delta_t)
        @test close(w["bar"], newton_bar + offset + delta_t) && w["missing_parts"] == ""
    end
end
