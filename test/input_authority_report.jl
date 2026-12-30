# Item 2 report, experiments/input_authority_report.jl (docs/plans/mpc-official-runs.md,
# Sec. 6.2 with its amendment of 2026-12-23; test list docs/plans/mpc-official-runs-tests.md,
# "Item 2", rows IA2 (c) and IA12-IA17; the decisions of 2026-12-30): paired effects per
# cycle and cumulative, the floors of B and A, C2.1, C2.3's sustained clause, the deferred
# clauses, the refusals and the smoke run, on fabricated run directories
# (test/input_authority_report_helpers.jl) under mktempdir(). Every input is dyadic unless
# a comment says otherwise, so each expected value is the closed form evaluated exactly.
# Nothing reads results/ and nothing in the repository changes.
#
# Interfaces these tests fix, where the plan and the test list name none:
# - `paired_effects(changed, reference, p_changed, p_reference, warmup_cycles) ->
#   Vector{NamedTuple}`, changed and reference the cycles.csv rows of two runs as
#   `read_table` returns them: one entry per k = cycle - warmup_cycles >= 1, with fields
#   `k`, `dPu`, `dRe`, `dbeta` (differences of the file's columns), `E_T_changed`,
#   `E_T_reference`, `dE_T` (J kg^-1), `productivity_changed`, `productivity_reference`,
#   `dproductivity` (mol m^-3 s^-1), the per-run values from the ledger columns. Refuses
#   (ArgumentError) two runs whose k differ.
# - `cumulative_effects(changed, reference, p_changed, p_reference, warmup_cycles) ->
#   NamedTuple` (decision 3 of 2026-12-30): each metric from the stream totals of cycles
#   1..K, fields `Pu_changed`, `Pu_reference`, `dPu`, `Re_*`, `dRe`, `E_T_*`, `dE_T`,
#   `productivity_*`, `dproductivity`.
# - `cycle1_floor(dm1_T, dm1_floor)` and `steady_floor(dm_T, dm_floor)`: |dm_T - dm_floor|.
# - `two_size_ratio(e_small, e_large, phi) -> (; rho, lower, upper)`, `upper` the string
#   "unbounded" when |e_small| <= phi.
# - `c21_lever(dPu1, dPu_sus, phi_B, phi_A, s_star) -> (; cases, confirmed)`, dPu1 and
#   dPu_sus keyed by (size, sign) with sign "p" or "m"; `cases[(size, sign)]` has `status`
#   ("pass", "fail", "opposite sign", "unresolved", "sustained sign unresolved") and
#   `share` (`nothing` when not computed).
# - `c23_case(S_PI, S_PH, phi_A_PI, phi_A_PH, size, f_star) -> String` ("pass", "fail",
#   "unresolved"; size > 0) and `c23(cases) -> String` over exactly 4 cases.
# - `main(config_path; root, repository)`: reads the runs under `root`, writes its run
#   directory `input_authority_report_*` under `root`, with effects.csv,
#   sensitivities_summary.csv and criteria.csv (headers IAR_HEADERS) and inputs.toml.
# - The smoke config experiments/configs/input_authority_report_smoke.toml holds `seed`,
#   `[execution]`, `[inputs]` (design, nominal_point, steady_run, b_batch), `[criteria]`
#   (sizes, s_star, f_star) and `[b_runs]` (label -> run ID) with the fixture's IDs.
# - The report reads from the steady run's sensitivities.csv, by name, the columns that
#   test/input_authority_steady.jl fixes (IA7, IA10): `column` ("plant", "controller"),
#   `input` ("nominal" for the nominal rows), `basis` ("fixed_v", "molar"; "" for other
#   inputs), `size`, `sign` (1, -1; 0 for a nominal), `s`, `floor` and, for the metrics
#   purity, recovery, E_T_J_per_kg and productivity_mol_m3_s, m(s) under the metric's name
#   and m(0) under `<metric>_nominal` (IAR_SENSITIVITIES_HEADER). Delta = m(s) - m(0) is
#   taken against the nominal of the same column and tolerance. From the steady run's
#   config.toml it reads the `[criteria]` (decision 1 of 2026-12-30).
# - The report's outputs name a sign "p" (+) or "m" (-), as the B labels do.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(shared_sandbox) || include("sandbox.jl")
@isdefined(iar_write!) || include("input_authority_report_helpers.jl")

if !@isdefined(IAR_HEADERS)
    const IAR_REPORT_INPUTS = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "common", "report_inputs.jl")
    # (sensitivities.csv metric, its name in the report's outputs).
    const IAR_METRIC_NAMES = (
        ("purity", "Pu"), ("recovery", "Re"), ("E_T_J_per_kg", "E_T_J_per_kg"), ("productivity_mol_m3_s", "productivity_mol_m3_s"),
    )
    const IAR_HEADERS = Dict(
        "effects.csv" => [
            "lever", "size", "sign", "floor", "changed_run", "reference_run",
            "dPu_1", "dPu_2", "dPu_cum", "dRe_1", "dRe_2", "dRe_cum", "dbeta_1", "dbeta_2",
            "dE_T_1_J_per_kg", "dE_T_2_J_per_kg", "dE_T_cum_J_per_kg",
            "dproductivity_1_mol_m3_s", "dproductivity_2_mol_m3_s", "dproductivity_cum_mol_m3_s",
            "phi_Pu_1", "phi_Re_1", "rho_Pu_1", "rho_Pu_1_lower", "rho_Pu_1_upper", "productivity_basis",
        ],
        "sensitivities_summary.csv" => [
            "input", "basis", "size", "sign", "column",
            [x * name for (_, name) in IAR_METRIC_NAMES for x in ("d", "S_", "phi_A_", "phi_A_over_s_", "resolved_")]...,
            "productivity_basis",
        ],
        "criteria.csv" => ["criterion", "status", "value", "limit", "detail"],
    )
    const IAR_DEFERRED = "not evaluated (deferred, plan Sec. 6.2)"
    const IAR_NOT_MEASURED = "not measured (deferred, plan Sec. 6.2)"
end

"""
    iar(name::Symbol, args::Any...) -> Any

Call the function `name` of experiments/input_authority_report.jl, included in a sandbox
module.
"""
iar(name::Symbol, args::Any...) = Base.invokelatest(sandbox_global(shared_sandbox(IAR_SCRIPT), name), args...)

"""
    iar_case_criteria(prefix::AbstractString) -> Vector{String}

The criterion names of the 4 (size, sign) cases under `prefix` in criteria.csv.
"""
iar_case_criteria(prefix::AbstractString) = ["$prefix case $(size) $(sign)" for size in IAR_SIZES for sign in ("p", "m")]

"""
    iar_criteria() -> Vector{String}

The criterion column of criteria.csv, in order.
"""
iar_criteria() = [
    "C2.1 t_ads"; iar_case_criteria("C2.1 t_ads"); "C2.1 P_I"; iar_case_criteria("C2.1 P_I"); "C2.2";
    "C2.3 sustained"; iar_case_criteria("C2.3 sustained"); iar_case_criteria("C2.3 controller"); "C2.3 cycle 2"; "C2.4"
]

"""
    iar_table(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path` by column name, as text, read by
experiments/common/report_inputs.jl's `read_table` (quoted cells unquoted).
"""
iar_table(path::AbstractString) = call_sandbox(shared_sandbox(IAR_REPORT_INPUTS), :read_table, path)

"""
    iar_header(path::AbstractString) -> Vector{String}

The header of the CSV file at `path`, read by report_inputs.jl's `csv_fields`.
"""
iar_header(path::AbstractString) = call_sandbox(shared_sandbox(IAR_REPORT_INPUTS), :csv_fields, readline(path))

"""
    iar_git_status() -> String

`git status --porcelain` of the package's repository.
"""
iar_git_status() = read(`git -C $(pkgdir(CO2CaptureAdsorptionModels)) status --porcelain`, String)

"""
    iar_number(row::AbstractDict, column::AbstractString) -> Float64

The number in `column` of a CSV row read as text.
"""
iar_number(row::AbstractDict, column::AbstractString) = parse(Float64, row[column])

"""
    iar_E_T(row::AbstractDict, p::Haghpanah2013Parameters) -> Float64

E_T (J kg^-1) of one cycles.csv row by Eq. (70): the sum of the four step energies over
n_evac,CO2 M_CO2, with M_CO2 from `p.energy` (M4).
"""
function iar_E_T(row::AbstractDict, p::Haghpanah2013Parameters)
    E = iar_number(row, "E_press_J") + iar_number(row, "E_ads_J") + iar_number(row, "E_bd_J") + iar_number(row, "E_evac_J")
    return E / (iar_number(row, "n_CO2_V_extract_evac_mol") * p.energy.M_CO2)
end

"""
    iar_productivity(row::AbstractDict, p::Haghpanah2013Parameters) -> Float64

Productivity (mol m^-3 s^-1) of one cycles.csv row by Eq. (71) on the bed volume
pi r_in^2 L (M5 (a)), with t_cycle the sum of the four realised step durations (U9).
"""
function iar_productivity(row::AbstractDict, p::Haghpanah2013Parameters)
    t_cycle = iar_number(row, "duration_press_s") + iar_number(row, "duration_ads_s") + iar_number(row, "duration_bd_s") +
        iar_number(row, "duration_evac_s")
    return iar_number(row, "n_CO2_V_extract_evac_mol") / (π * p.column.r_in^2 * p.column.L * t_cycle)
end

"""
    iar_cumulative(rows::AbstractVector{<:AbstractDict}, p::Haghpanah2013Parameters) -> NamedTuple{(:Pu, :Re, :E_T, :productivity)}

The four metrics of a run over its cycles k = 1..K (the rows after the warm-up) from the
stream totals (decision 3 of 2026-12-30): Pu and Re from the summed moles (Eqs. (60),
(61)), E_T = sum E / (sum n_evac,CO2 M_CO2) (Eq. (70)), productivity =
sum n_evac,CO2 / (pi r_in^2 L sum t_cycle) (Eq. (71), M5 (a)).
"""
function iar_cumulative(rows::AbstractVector{<:AbstractDict}, p::Haghpanah2013Parameters)
    kept = [r for r in rows if parse(Int, r["cycle"]) > IAR_WARMUP]
    total = name -> sum(iar_number(r, name) for r in kept)
    n_CO2, n_N2 = total("n_CO2_V_extract_evac_mol"), total("n_N2_V_extract_evac_mol")
    fed = total("n_CO2_V_feed_press_mol") + total("n_CO2_V_feed_ads_mol")
    E = total("E_press_J") + total("E_ads_J") + total("E_bd_J") + total("E_evac_J")
    t = total("duration_press_s") + total("duration_ads_s") + total("duration_bd_s") + total("duration_evac_s")
    return (;
        Pu = n_CO2 / (n_CO2 + n_N2), Re = n_CO2 / fed, E_T = E / (n_CO2 * p.energy.M_CO2),
        productivity = n_CO2 / (π * p.column.r_in^2 * p.column.L * t),
    )
end

"""
    iar_reference_label(label::AbstractString) -> String

The reference a B pulse is paired with: the floor reference for a floor pulse.
"""
iar_reference_label(label::AbstractString) = iar_parse(label).floor ? "floor_reference" : "reference"

"""
    iar_no_overflow(directory::AbstractString) -> Bool

Whether no cell of the three CSV outputs of the report run `directory` is Inf or NaN.
"""
iar_no_overflow(directory::AbstractString) = all(
    !(lowercase(cell) in ("inf", "-inf", "+inf", "nan")) for name in ("effects.csv", "sensitivities_summary.csv", "criteria.csv")
        for row in iar_table(joinpath(directory, name)) for cell in values(row)
)

"""
    iar_criteria_rows(directory::AbstractString) -> Dict{String, Dict{String, String}}

The rows of criteria.csv of the report run `directory`, by criterion.
"""
iar_criteria_rows(directory::AbstractString) = Dict(r["criterion"] => r for r in iar_table(joinpath(directory, "criteria.csv")))

@testset "IA12: paired effects per cycle; Pu, Re, beta from cycles.csv, E_T and productivity by Eqs. (70), (71) [haghpanah2013, Eqs. (70), (71); M4, M5 (a), U9; plan Sec. 6.2 B]" begin
    p = iar_parameters(TOML.parsefile(IAR_B_SOURCE))
    for label in ("pulse_tads_l_p", "pulse_pi_s_m", "pulse_tads_s_m", "floor_pulse_pi_l_p")
        changed, reference = iar_cycle_rows(label), iar_cycle_rows(iar_reference_label(label))
        effects = iar(:paired_effects, changed, reference, p, p, IAR_WARMUP)
        @test [e.k for e in effects] == collect(1:IAR_K)
        for e in effects
            chg = only(r for r in changed if parse(Int, r["cycle"]) == e.k + IAR_WARMUP)
            ref = only(r for r in reference if parse(Int, r["cycle"]) == e.k + IAR_WARMUP)
            for (field, column) in ((:dPu, "Pu"), (:dRe, "Re"), (:dbeta, "beta"))
                @test getfield(e, field) === iar_number(chg, column) - iar_number(ref, column)
            end
            # 5 roundings per side (3 additions, x M_CO2, /) of at most eps/2 each: 5 eps (1 + O(eps)).
            @test isapprox(e.E_T_changed, iar_E_T(chg, p); rtol = 6 * eps(Float64))
            @test isapprox(e.E_T_reference, iar_E_T(ref, p); rtol = 6 * eps(Float64))
            # 8 roundings per side (r^2, pi *, * L, 3 additions in t_cycle, * t_cycle, /): 8 eps (1 + O(eps)).
            @test isapprox(e.productivity_changed, iar_productivity(chg, p); rtol = 9 * eps(Float64))
            @test isapprox(e.productivity_reference, iar_productivity(ref, p); rtol = 9 * eps(Float64))
            @test e.dE_T === e.E_T_changed - e.E_T_reference
            @test e.dproductivity === e.productivity_changed - e.productivity_reference
        end
        parts = iar_parse(label)
        # The construction's effect at k = 1 and 2: sigma z c_l 2^(-4(k-1)); Re = Pu/2.
        c = parts.sigma * parts.z * IAR_CYCLE1[parts.code]
        @test effects[1].dPu == c + (parts.floor ? IAR_FLOOR_PULSE_SHIFT - IAR_FLOOR_REFERENCE_SHIFT : 0.0)
        @test effects[2].dRe == (c / 16 + (parts.floor ? IAR_FLOOR_PULSE_SHIFT - IAR_FLOOR_REFERENCE_SHIFT : 0.0)) / 2
    end
    # Two runs whose k differ are refused: a reference one cycle short, or with one warm-up cycle fewer.
    changed, reference = iar_cycle_rows("pulse_pi_l_p"), iar_cycle_rows("reference")
    @test_throws ArgumentError iar(:paired_effects, changed, reference[1:(end - 1)], p, p, IAR_WARMUP)
    @test_throws ArgumentError iar(:paired_effects, changed, reference[2:end], p, p, IAR_WARMUP)
end

@testset "IA17 (decision 3): cumulative effects from the stream totals of cycles 1..K [haghpanah2013, Eqs. (60), (61), (70), (71); M5 (a); decision 3 of 2026-12-30]" begin
    p = iar_parameters(TOML.parsefile(IAR_B_SOURCE))
    for label in ("pulse_tads_l_m", "pulse_pi_s_p", "floor_pulse_tads_l_p")
        changed, reference = iar_cycle_rows(label), iar_cycle_rows(iar_reference_label(label))
        r = iar(:cumulative_effects, changed, reference, p, p, IAR_WARMUP)
        chg, ref = iar_cumulative(changed, p), iar_cumulative(reference, p)
        # Dyadic stream totals: every sum is exact, so only the final division rounds, the same on both sides.
        @test r.Pu_changed === chg.Pu
        @test r.Pu_reference === ref.Pu
        @test r.Re_changed === chg.Re
        @test r.Re_reference === ref.Re
        # Sums exact; 2 roundings per side (x M_CO2, /) of at most eps/2 each: 2 eps (1 + O(eps)).
        @test isapprox(r.E_T_changed, chg.E_T; rtol = 3 * eps(Float64))
        @test isapprox(r.E_T_reference, ref.E_T; rtol = 3 * eps(Float64))
        # Sums exact; 5 roundings per side (r^2, pi *, * L, * t, /): 5 eps (1 + O(eps)).
        @test isapprox(r.productivity_changed, chg.productivity; rtol = 6 * eps(Float64))
        @test isapprox(r.productivity_reference, ref.productivity; rtol = 6 * eps(Float64))
        for m in (:Pu, :Re, :E_T, :productivity)
            @test getfield(r, Symbol("d", m)) === getfield(r, Symbol(m, "_changed")) - getfield(r, Symbol(m, "_reference"))
        end
        # Not the sum of the per-cycle differences (decision 3 (b), not (a)): here ΔPu_cum = Σ ΔPu_k / 3.
        effects = iar(:paired_effects, changed, reference, p, p, IAR_WARMUP)
        @test r.dPu != sum(e.dPu for e in effects)
    end
end

@testset "IA13 and the added φ_A case: floors from the larger + member, |Δ^{T*} − Δ^{1e-8}| [D016 construction; plan Sec. 6.2 A, B]" begin
    @test iar(:cycle1_floor, 2.0^-8, 2.0^-8 + 2.0^-22) == 2.0^-22
    @test iar(:cycle1_floor, -2.0^-7, -2.0^-7 - 2.0^-21) == 2.0^-21
    @test iar(:cycle1_floor, 2.0^-9, 2.0^-9) == 0.0
    @test iar(:steady_floor, 2.0^-7, 2.0^-7 + 2.0^-20) == 2.0^-20
    @test iar(:steady_floor, -2.0^-6, -2.0^-6 + 2.0^-19) == 2.0^-19

    # B: the floor of each lever from its larger + pulse and the floor pair, for Pu and Re.
    p = iar_parameters(TOML.parsefile(IAR_B_SOURCE))
    for (code, _) in IAR_LEVERS
        T = iar(:paired_effects, iar_cycle_rows("pulse_$(code)_l_p"), iar_cycle_rows("reference"), p, p, IAR_WARMUP)
        F = iar(:paired_effects, iar_cycle_rows("floor_pulse_$(code)_l_p"), iar_cycle_rows("floor_reference"), p, p, IAR_WARMUP)
        @test iar(:cycle1_floor, T[1].dPu, F[1].dPu) == IAR_PHI_B
        @test iar(:cycle1_floor, T[1].dRe, F[1].dRe) == IAR_PHI_B / 2
    end

    # A: φ_A per (input, column, metric) from the larger + T* row and its floor row.
    rows = iar_a_rows()
    for column in IAR_COLUMNS, (input, basis) in IAR_FLOOR_INPUTS, m in IAR_METRICS
        T = only(r for r in rows if (r.column, r.input, r.basis, r.size, r.sign, r.floor) == (column, input, basis, IAR_SIZES[2], 1, false))
        F = only(r for r in rows if (r.column, r.input, r.basis, r.floor) == (column, input, basis, true))
        @test iar(:steady_floor, iar_a_delta(T, m), iar_a_delta(F, m)) == IAR_FLOOR_SHIFT[m]
    end
    # The floor from the smaller + member would differ (the IA13 mutation "take the floor from the smaller pulse").
    T_small = only(r for r in rows if (r.column, r.input, r.size, r.sign, r.floor) == ("plant", "t_ads", IAR_SIZES[1], 1, false))
    F = only(r for r in rows if (r.column, r.input, r.floor) == ("plant", "t_ads", true))
    @test iar(:steady_floor, iar_a_delta(T_small, "purity"), iar_a_delta(F, "purity")) != IAR_FLOOR_SHIFT["purity"]
end

@testset "IA14: C2.1 per lever on constructed inputs, share ≥ s*, resolution by φ_B and φ_A [plan Sec. 6.2 C2.1 as amended 2026-12-23; Sec. 7 q. 6 (a); decisions 1, 2, 5]" begin
    small, large = IAR_SIZES
    cases = [(small, "p"), (small, "m"), (large, "p"), (large, "m")]
    sustained = Dict((s, g) => (g == "p" ? 1.0 : -1.0) * (s == small ? 1.0 : 2.0) * 2.0^-6 for (s, g) in cases)
    half = Dict(key => value / 2 for (key, value) in sustained)
    phi_B, phi_A = 2.0^-12, 2.0^-14

    r = iar(:c21_lever, half, sustained, phi_B, phi_A, 0.5)
    @test r.confirmed === true
    for key in cases
        @test r.cases[key].status == "pass"
        @test r.cases[key].share == 0.5
    end

    below = copy(half)
    below[(large, "m")] = sustained[(large, "m")] * (0.5 - 2.0^-20)
    r = iar(:c21_lever, below, sustained, phi_B, phi_A, 0.5)
    @test r.cases[(large, "m")].status == "fail"
    @test r.cases[(large, "m")].share == 0.5 - 2.0^-20
    @test all(r.cases[key].status == "pass" for key in cases if key != (large, "m"))
    @test r.confirmed === false

    # s* read as given: 0.75 flips the exactly-0.5 cases.
    r = iar(:c21_lever, half, sustained, phi_B, phi_A, 0.75)
    @test all(r.cases[key].status == "fail" for key in cases)
    @test r.confirmed === false

    opposite = copy(half)
    opposite[(small, "p")] = -half[(small, "p")]
    r = iar(:c21_lever, opposite, sustained, phi_B, phi_A, 0.5)
    @test r.cases[(small, "p")].status == "opposite sign"
    @test r.confirmed === false

    # |ΔPu_1| ≤ φ_B (here equal) at either size makes both cases of that sign unresolved.
    unresolved = copy(half)
    unresolved[(small, "p")] = phi_B
    r = iar(:c21_lever, unresolved, sustained, phi_B, phi_A, 0.5)
    @test r.cases[(small, "p")].status == "unresolved"
    @test r.cases[(large, "p")].status == "unresolved"
    @test r.cases[(small, "m")].status == "pass"
    @test r.cases[(large, "m")].status == "pass"
    @test r.confirmed === false

    # |ΔPu_sus| ≤ φ_A (here equal), and ΔPu_sus = 0.0: no share, the lever not confirmed.
    for value in (-phi_A, 0.0)
        weak = copy(sustained)
        weak[(large, "m")] = value
        r = iar(:c21_lever, half, weak, phi_B, phi_A, 0.5)
        @test r.cases[(large, "m")].status == "sustained sign unresolved"
        @test r.cases[(large, "m")].share === nothing
        @test r.confirmed === false
    end
    # Precedence: an unresolved sustained sign before an unresolved cycle-1 effect.
    weak = copy(sustained)
    weak[(small, "p")] = 0.0
    r = iar(:c21_lever, unresolved, weak, phi_B, phi_A, 0.5)
    @test r.cases[(small, "p")].status == "sustained sign unresolved"
    @test r.cases[(small, "p")].share === nothing

    missing_case = copy(half)
    delete!(missing_case, (large, "m"))
    @test_throws ArgumentError iar(:c21_lever, missing_case, sustained, phi_B, phi_A, 0.5)

    # ρ = e10/e5 and its floor interval, reported only.
    ratio = iar(:two_size_ratio, 0.5, 1.75, 0.25)
    @test (ratio.rho, ratio.lower, ratio.upper) == (3.5, 2.0, 8.0)
    ratio = iar(:two_size_ratio, -0.5, -1.75, 0.25)
    @test (ratio.rho, ratio.lower, ratio.upper) == (3.5, 2.0, 8.0)
    # The lower end as computed, negative here, with no clamp.
    ratio = iar(:two_size_ratio, 0.75, 0.125, 0.25)
    @test (ratio.rho, ratio.lower, ratio.upper) == (0.125 / 0.75, -0.125, 0.75)
    for e_small in (0.25, 0.125)
        ratio = iar(:two_size_ratio, e_small, 1.75, 0.25)
        @test ratio.upper == "unbounded"
        @test ratio.lower == (1.75 - 0.25) / (e_small + 0.25)
    end
end

@testset "IA15: C2.3 sustained clause |S_PI| ≥ f* |S_PH,molar| per relative change, floors φ_A/s [plan Sec. 6.2 C2.3 as amended 2026-12-23; decisions 4, 5]" begin
    size, phi = IAR_SIZES[1], 2.0^-20
    @test iar(:c23_case, 2.0^-2, 2.0^-3, phi, phi, size, 2.0) == "pass"
    @test iar(:c23_case, 2.0^-2 * (1 - 2.0^-20), 2.0^-3, phi, phi, size, 2.0) == "fail"
    @test iar(:c23_case, -2.0^-2, 2.0^-3, phi, phi, size, 2.0) == "pass"
    @test iar(:c23_case, 2.0^-2, -2.0^-3, phi, phi, size, 2.0) == "pass"
    # f* read as given: 3 flips the boundary case.
    @test iar(:c23_case, 2.0^-2, 2.0^-3, phi, phi, size, 3.0) == "fail"
    # |S| at or below its floor φ_A/s (2^-16 here) for either input.
    @test iar(:c23_case, 2.0^-2, phi / size, phi, phi, size, 2.0) == "unresolved"
    @test iar(:c23_case, 2.0^-2, 0.0, phi, phi, size, 2.0) == "unresolved"
    @test iar(:c23_case, phi / size, 2.0^-30, phi, phi, size, 2.0) == "unresolved"
    @test iar(:c23_case, 2.0^-2, 2.0^-3, phi, 2.0^-3 * size, size, 2.0) == "unresolved"

    @test iar(:c23, ["pass", "pass", "pass", "pass"]) == "pass"
    @test iar(:c23, ["pass", "fail", "pass", "pass"]) == "fail"
    @test iar(:c23, ["pass", "unresolved", "pass", "pass"]) == "unresolved"
    @test iar(:c23, ["unresolved", "fail", "pass", "pass"]) == "fail"
    @test_throws ArgumentError iar(:c23, ["pass", "pass", "pass"])
end

@testset "IA17: the smoke config holds the fixture's run IDs and dyadic criteria [IP8 precedent; plan item 2 re-check C4]" begin
    config = TOML.parsefile(IAR_SMOKE_CONFIG)
    @test sort!(collect(keys(config))) == ["b_runs", "criteria", "execution", "inputs", "seed"]
    @test config["seed"] isa Integer
    @test config["execution"] == Dict("julia_threads" => 1, "blas_threads" => 1)
    @test config["inputs"] == Dict(
        "design" => IAR_TRACKED[1], "nominal_point" => IAR_TRACKED[2], "steady_run" => IAR_STEADY_RUN, "b_batch" => IAR_BATCH,
    )
    @test config["criteria"] == Dict("sizes" => IAR_SIZES, "s_star" => IAR_S_STAR, "f_star" => IAR_F_STAR)
    @test config["b_runs"] == Dict(label => iar_b_run(label) for label in IAR_B_LABELS)
end

@testset "IA17, IA13, IA14, IA15: report smoke on a fabricated set [IP8 precedent; plan Sec. 6.2; decisions 1, 3 of 2026-12-30; smoke conventions]" begin
    before = iar_git_status()
    mktempdir() do directory
        paths = iar_write!(directory)
        run_dir = iar_main(paths)
        @test dirname(run_dir) == abspath(paths.root)
        @test iar_report_runs(paths.root) == [basename(run_dir)]
        for name in ("effects.csv", "sensitivities_summary.csv", "criteria.csv", "inputs.toml", "provenance.toml", "config.toml")
            @test isfile(joinpath(run_dir, name))
        end
        for (name, header) in IAR_HEADERS
            @test iar_header(joinpath(run_dir, name)) == header
        end
        @test iar_no_overflow(run_dir)

        # effects.csv: per pulse, the paired and cumulative effects as the pure functions give them.
        p = paths.p
        effects = iar_table(joinpath(run_dir, "effects.csv"))
        pulses = filter(label -> iar_parse(label).kind == "pulse", IAR_B_LABELS)
        @test length(effects) == length(pulses)
        dPu1 = Dict{Tuple{String, Float64, String}, Float64}()
        for label in pulses
            parts = iar_parse(label)
            size, sign = IAR_SIZES[parts.z], parts.sigma == 1 ? "p" : "m"
            row = only(
                r for r in effects if (r["lever"], iar_number(r, "size"), r["sign"], r["floor"]) == (parts.lever, size, sign, string(parts.floor))
            )
            reference = iar_reference_label(label)
            @test row["changed_run"] == iar_b_run(label)
            @test row["reference_run"] == iar_b_run(reference)
            @test row["productivity_basis"] == "M5 (a)"
            changed_rows, reference_rows = iar_cycle_rows(label), iar_cycle_rows(reference)
            paired = iar(:paired_effects, changed_rows, reference_rows, p, p, IAR_WARMUP)
            cumulative = iar(:cumulative_effects, changed_rows, reference_rows, p, p, IAR_WARMUP)
            for k in 1:2
                @test iar_number(row, "dPu_$k") === paired[k].dPu
                @test iar_number(row, "dRe_$k") === paired[k].dRe
                @test iar_number(row, "dbeta_$k") === paired[k].dbeta
                @test iar_number(row, "dE_T_$(k)_J_per_kg") === paired[k].dE_T
                @test iar_number(row, "dproductivity_$(k)_mol_m3_s") === paired[k].dproductivity
            end
            @test iar_number(row, "dPu_cum") === cumulative.dPu
            @test iar_number(row, "dRe_cum") === cumulative.dRe
            @test iar_number(row, "dE_T_cum_J_per_kg") === cumulative.dE_T
            @test iar_number(row, "dproductivity_cum_mol_m3_s") === cumulative.dproductivity
            if parts.floor
                @test all(row[c] == "" for c in ("phi_Pu_1", "phi_Re_1", "rho_Pu_1", "rho_Pu_1_lower", "rho_Pu_1_upper"))
            else
                # The construction's cycle-1 effect, and the lever's floor from its larger + pulse on all 4 cases (IA13).
                @test iar_number(row, "dPu_1") == parts.sigma * parts.z * IAR_CYCLE1[parts.code]
                @test iar_number(row, "phi_Pu_1") == IAR_PHI_B
                @test iar_number(row, "phi_Re_1") == IAR_PHI_B / 2
                dPu1[(parts.lever, size, sign)] = iar_number(row, "dPu_1")
            end
        end
        for r in effects
            r["floor"] == "false" || continue
            e_small, e_large = dPu1[(r["lever"], IAR_SIZES[1], r["sign"])], dPu1[(r["lever"], IAR_SIZES[2], r["sign"])]
            ratio = iar(:two_size_ratio, e_small, e_large, IAR_PHI_B)
            @test iar_number(r, "rho_Pu_1") === ratio.rho
            @test iar_number(r, "rho_Pu_1_lower") === ratio.lower
            @test iar_number(r, "rho_Pu_1_upper") === ratio.upper
        end

        # sensitivities_summary.csv: one row per T* row of A; φ_A from the larger + floor pair (the added case).
        summary = iar_table(joinpath(run_dir, "sensitivities_summary.csv"))
        starred = [r for r in paths.a_rows if !r.floor && r.input != "nominal"]
        @test length(summary) == length(starred)
        for a in starred
            row = only(
                r for r in summary
                    if (r["input"], r["basis"], iar_number(r, "size"), r["sign"], r["column"]) == (a.input, a.basis, a.size, a.sign == 1 ? "p" : "m", a.column)
            )
            @test row["productivity_basis"] == "M5 (a)"
            floored = (a.input, a.basis) in IAR_FLOOR_INPUTS
            for (metric, name) in IAR_METRIC_NAMES
                delta = iar_a_delta(a, metric)
                @test iar_number(row, "d" * name) === delta
                @test iar_number(row, "S_" * name) === delta / a.s
                if floored
                    phi = IAR_FLOOR_SHIFT[metric]
                    @test iar_number(row, "phi_A_" * name) === phi
                    @test iar_number(row, "phi_A_over_s_" * name) === phi / a.size
                    @test row["resolved_" * name] == string(abs(delta) > phi)
                else
                    @test row["phi_A_" * name] == "" && row["phi_A_over_s_" * name] == "" && row["resolved_" * name] == ""
                end
            end
        end

        # criteria.csv: C2.1 confirms t_ads (share 1/2 = s*) and not P_I (share 1/4); C2.3's ratio is f* exactly.
        @test [r["criterion"] for r in iar_table(joinpath(run_dir, "criteria.csv"))] == iar_criteria()
        criteria = iar_criteria_rows(run_dir)
        @test criteria["C2.1 t_ads"]["status"] == "confirmed"
        @test criteria["C2.1 P_I"]["status"] == "not confirmed"
        for name in iar_case_criteria("C2.1 t_ads")
            @test criteria[name]["status"] == "pass"
            @test iar_number(criteria[name], "value") == 0.5
            @test iar_number(criteria[name], "limit") == IAR_S_STAR
        end
        for name in iar_case_criteria("C2.1 P_I")
            @test criteria[name]["status"] == "fail"
            @test iar_number(criteria[name], "value") == 0.25
        end
        @test criteria["C2.3 sustained"]["status"] == "pass"
        @test all(criteria[name]["status"] == "pass" for name in iar_case_criteria("C2.3 sustained"))
        @test all(iar_number(criteria[name], "limit") == IAR_F_STAR for name in iar_case_criteria("C2.3 sustained"))
        @test all(criteria[name]["status"] == "reported" for name in iar_case_criteria("C2.3 controller"))

        # inputs.toml names the runs and the criteria used, and the tracked files read.
        inputs = TOML.parsefile(joinpath(run_dir, "inputs.toml"))
        @test inputs["steady_run"] == IAR_STEADY_RUN
        @test inputs["b_batch"] == IAR_BATCH
        @test inputs["b_runs"] == Dict(label => iar_b_run(label) for label in IAR_B_LABELS)
        @test inputs["criteria"] == Dict("sizes" => IAR_SIZES, "s_star" => IAR_S_STAR, "f_star" => IAR_F_STAR)
        @test [f["path"] for f in inputs["files"]] == collect(IAR_TRACKED)
    end
    @test iar_git_status() == before
end

@testset "IA14, IA15: s* and f* read from the A run's [criteria] flip the boundary cases; ΔPu_sus = 0.0 writes no share [decision 1 of 2026-12-30; plan Sec. 7 q. 6]" begin
    mktempdir() do directory
        paths = iar_write!(directory; s_star = 0.75)
        criteria = iar_criteria_rows(iar_main(paths))
        @test criteria["C2.1 t_ads"]["status"] == "not confirmed"
        @test all(criteria[name]["status"] == "fail" for name in iar_case_criteria("C2.1 t_ads"))
        @test all(iar_number(criteria[name], "limit") == 0.75 for name in iar_case_criteria("C2.1 t_ads"))
        @test criteria["C2.3 sustained"]["status"] == "pass"
    end
    mktempdir() do directory
        paths = iar_write!(directory; f_star = 3.0)
        criteria = iar_criteria_rows(iar_main(paths))
        @test criteria["C2.3 sustained"]["status"] == "fail"
        @test all(criteria[name]["status"] == "fail" for name in iar_case_criteria("C2.3 sustained"))
        @test criteria["C2.1 t_ads"]["status"] == "confirmed"
    end
    mktempdir() do directory
        paths = iar_write!(directory; zero_sustained = true)
        run_dir = iar_main(paths)
        criteria = iar_criteria_rows(run_dir)
        name = "C2.1 t_ads case $(IAR_SIZES[1]) p"
        @test criteria[name]["status"] == "sustained sign unresolved"
        @test criteria[name]["value"] == ""
        @test criteria["C2.1 t_ads"]["status"] == "not confirmed"
        @test all(criteria[n]["status"] == "pass" for n in iar_case_criteria("C2.1 t_ads") if n != name)
        @test iar_no_overflow(run_dir)
        row = only(
            r for r in iar_table(joinpath(run_dir, "sensitivities_summary.csv"))
                if (r["input"], r["column"], iar_number(r, "size"), r["sign"]) == ("t_ads", "plant", IAR_SIZES[1], "p")
        )
        @test iar_number(row, "dPu") === 0.0
        @test row["resolved_Pu"] == "false"
    end
end

@testset "IA16: deferred clauses carry a status, not a verdict [plan Sec. 6.2 bullet 3; decision 4; amendment 2026-12-23]" begin
    deferred = ["C2.2", "C2.3 cycle 2", "C2.4"]
    rows = Dict{String, Vector{Dict{String, String}}}()
    for (variant, keywords) in (("default", (;)), ("other", (; f_star = 3.0, zero_sustained = true)))
        mktempdir() do directory
            criteria = iar_criteria_rows(iar_main(iar_write!(directory; keywords...)))
            rows[variant] = [criteria[name] for name in deferred]
        end
    end
    @test rows["default"] == rows["other"]
    for row in rows["default"]
        @test row["status"] == IAR_DEFERRED
        @test row["value"] == ""
        @test row["limit"] == ""
        @test !occursin(r"pass|fail|holds|confirmed"i, row["detail"])
    end
    @test only(r for r in rows["default"] if r["criterion"] == "C2.3 cycle 2")["detail"] == IAR_NOT_MEASURED
end

@testset "IA2 (c): report refusals before a run directory, naming the run and the entry [plan Sec. 6.2 B; Sec. 7 q. 6; decision 1 of 2026-12-30]" begin
    run_of = label -> iar_b_run(label)
    edit_run = (label, file, edit) -> (paths -> iar_edit_toml!(edit, joinpath(paths.runs[label], file)))
    edit_config = edit -> (paths -> iar_edit_toml!(edit, paths.config))
    edit_steady = edit -> (paths -> iar_edit_toml!(edit, joinpath(paths.steady, "config.toml")))
    drop_a_floor = paths -> begin
        rows = [r for r in paths.a_rows if !(r.floor && r.input == "P_I" && r.column == "plant")]
        write(joinpath(paths.steady, "sensitivities.csv"), iar_sensitivities_csv(rows))
    end
    cases = [
        ("a missing B floor member", edit_config(c -> delete!(c["b_runs"], "floor_pulse_pi_l_p")), ["floor_pulse_pi_l_p"]),
        ("a missing A floor row", drop_a_floor, [IAR_STEADY_RUN, "P_I", "floor"]),
        ("configs differ in [numerics]", edit_run("pulse_tads_s_p", "config.toml", c -> c["numerics"]["max_dt"] = 0.25), [run_of("pulse_tads_s_p"), "numerics"]),
        ("configs differ in [timing]", edit_run("pulse_tads_s_p", "config.toml", c -> c["timing"]["fine"] = 1.0), [run_of("pulse_tads_s_p"), "timing"]),
        ("configs differ in [run]", edit_run("pulse_pi_s_p", "config.toml", c -> c["run"]["states_cycles_per_file"] = 5), [run_of("pulse_pi_s_p"), "run"]),
        ("configs differ in the seed", edit_run("pulse_pi_l_m", "config.toml", c -> c["seed"] = 2), [run_of("pulse_pi_l_m"), "seed"]),
        ("a different warm-up length", edit_run("pulse_pi_l_m", "omega.toml", o -> o["warmup_cycles"] = IAR_WARMUP + 1), [run_of("pulse_pi_l_m"), "warmup_cycles"]),
        ("a different Newton start", edit_run("pulse_tads_l_m", "omega.toml", o -> o["newton_start_state_sha256"] = "cc"), [run_of("pulse_tads_l_m"), "newton_start_state_sha256"]),
        ("a different cycle-1 start", edit_run("floor_pulse_tads_l_p", "omega.toml", o -> o["cycle1_start_state_sha256"] = "cc"), [run_of("floor_pulse_tads_l_p"), "cycle1_start_state_sha256"]),
        ("a reference that is not the set's", edit_config(c -> c["b_runs"]["reference"] = run_of("floor_reference")), ["reference", run_of("floor_reference")]),
        ("a floor pair at another tolerance", edit_run("floor_reference", "omega.toml", o -> o["cycle_nonlinear_tolerance"] = 1.0e-6), [run_of("floor_reference"), "nonlinear_tolerance"]),
        # Config and omega.toml agree and the floor flag holds, so only the pair check can refuse it.
        (
            "a floor reference at another floor tolerance than its pulses",
            paths -> (
                edit_run("floor_reference", "config.toml", c -> c["omega"]["nonlinear_tolerance"] = 1.0e-7)(paths);
                edit_run("floor_reference", "omega.toml", o -> o["cycle_nonlinear_tolerance"] = 1.0e-7)(paths)
            ),
            [run_of("floor_pulse_tads_l_p"), run_of("floor_reference"), "nonlinear_tolerance"],
        ),
        ("an A run at another [departures]", edit_steady(c -> c["departures"]["operating"]["t_ads"] = nextfloat(c["departures"]["operating"]["t_ads"])), [IAR_STEADY_RUN, run_of("reference"), "departures"]),
        ("an A run at another [case]", edit_steady(c -> c["case"]["P_L"] = nextfloat(c["case"]["P_L"])), [IAR_STEADY_RUN, run_of("reference"), "case"]),
        ("s* other than the A run's", edit_config(c -> c["criteria"]["s_star"] = 0.25), [IAR_STEADY_RUN, "s_star"]),
        ("f* other than the A run's", edit_config(c -> c["criteria"]["f_star"] = 4.0), [IAR_STEADY_RUN, "f_star"]),
        ("sizes other than the A run's", edit_config(c -> c["criteria"]["sizes"] = [IAR_SIZES[1], 2.0^-2]), [IAR_STEADY_RUN, "sizes"]),
        ("a t_ads delta one ulp off s u_nom", edit_run("pulse_tads_s_p", "omega.toml", o -> o["delta"] = nextfloat(o["delta"])), [run_of("pulse_tads_s_p"), "delta"]),
        ("a P_I delta one ulp off s u_nom", edit_run("pulse_pi_l_m", "omega.toml", o -> o["delta"] = nextfloat(o["delta"])), [run_of("pulse_pi_l_m"), "delta"]),
    ]
    for (name, edit, needles) in cases
        mktempdir() do directory
            paths = iar_write!(directory)
            edit(paths)
            message = iar_refusal(paths)
            @testset "$name" begin
                @test !isempty(message)
                @test all(needle -> occursin(needle, message), needles)
                @test isempty(iar_report_runs(paths.root))
            end
        end
    end
end
