# Item 6 of the official runs, the derivation of ω (docs/plans/mpc-official-runs.md, Sec. 3.6
# with its amendments of 2026-12-16, -17, -19 and -20; docs/derivations/omega.md, Secs. 1-16
# and Sec. 17, Option A): tests OM1-OM4 as amended, the tests of Sec. 17.3, and OM10, the
# smoke run and refusals of experiments/omega_report.jl on fabricated run directories
# (test/omega_report_helpers.jl) under mktempdir(). Every input below is dyadic unless a
# comment says otherwise, so each expected value is the closed form evaluated exactly.
# Nothing reads results/ and nothing in the repository changes.
#
# Interfaces these tests fix, where the derivation names only the formulas:
# - `netted_capture(n_evac_chg, n_fed_chg, n_evac_ref, n_fed_ref) -> Vector` (OD-6),
#   `stream_bed_change`, `extra_bed_CO2`, `two_run_bound`, `measured_gap`,
#   `balance_within(N, dN_bed, n_fed, B_k, B_fp, O_k) -> (; difference, margin, within)`,
#   `solver_floors(r_T, r_floor, dN1_T, dN1_floor) -> (; phi_r, k_phi_r, phi_N)`;
# - `held_partial(r_held, delta_N1)`, `pulse_partial(r_pulse, delta_N1)` (OD-37),
#   `truncation_measure(W_h)` (OD-39), `q_max(K)`, `slow_mode(r_held) -> (; q_hat, settled, label)`
#   (OD-40), `is_usable(delta_N1, phi_N, g_c)` (OD-41), `case_uncertainty`, `case_margin`,
#   `node_truncation` (OD-27, OD-42), `admission(usable, settled, c4_valid) -> (; admitted, reasons)`
#   (OD-43), `superposition_at_K(r_held, r_pulse, phi_r) -> (; D, U, agree)` (OD-44);
# - `case_estimates(pulse, held, reference, floors, b_fp; c4_valid)` and `node_summary(cases)`;
# - `node_omega`, `node_omega_uncertainty` (OD-31, OD-32), `spread`, `affine_fit`,
#   `loo_predictions`, `choose_form`, `rule_6b(labels, y, f, omega, margins)` (OD-33, OD-34,
#   OD-45), `node_box`, `check_6c` and `check_6c_summary` (OD-46), `beta_departure` (OD-15),
#   `option_d_truncation(W_h, K_short)` (OD-47);
# - `main(config_path; root, repository)` with the outputs of OMR_HEADERS and omega.toml.
using CO2CaptureAdsorptionModels
using Test
using LinearAlgebra: cond
using TOML

@isdefined(shared_sandbox) || include("sandbox.jl")
@isdefined(omr_write!) || include("omega_report_helpers.jl")

if !@isdefined(OMR_HEADERS)
    const OMR_HEADERS = Dict(
        "runs.csv" => [
            "run_id", "label", "array", "plant", "node", "case", "kind", "lever", "delta", "delta_unit", "floor",
            "cycle_nonlinear_tolerance", "K", "warmup_cycles", "y_feed", "flow_factor", "commit", "c4_valid",
            "c4_failed_cycles", "c4_max_ratio",
        ],
        "balance.csv" => ["run_id", "cycle", "k", "beta_stream", "beta_inventory", "abs_difference", "margin", "within"],
        "floors.csv" => [
            "array", "plant", "node", "lever", "pulse_run", "reference_run", "floor_pulse_run", "floor_reference_run",
            "delta", "delta_unit", "phi_r_mol", "k_of_phi_r", "phi_N_mol", "runs_c4_valid",
        ],
        "cases.csv" => [
            "array", "plant", "node", "case", "lever", "size", "sign", "delta", "delta_unit", "pulse_run", "held_run",
            "reference_run", "delta_n_fed_1_mol", "r_1_mol", "delta_N1_mol", "delta_N1_pulse_mol",
            "delta_N1_pulse_equal", "delta_N1_inventory_mol", "g_c_mol", "B_dN_mol", "g_c_within_B_dN", "phi_r_mol",
            "phi_N_mol", "usable", "w_K", "W_p_K", "tau_c", "q_hat_c", "q_max", "settled", "slow_mode_label", "c4_valid",
            "pulse_c4_valid", "floor_c4_valid", "admitted", "excluded_reasons", "u_c", "u_c_prime", "D_K_mol", "U_K_mol", "c2_agree", "held_pulse_cycle1_equal",
            "beta_1_ref", "delta_css_mol", "e_beta_ratio", "e_beta_bound_per_omega_mol",
        ],
        "sequences.csv" => ["array", "plant", "node", "case", "k", "Re_ref", "r_pulse_mol", "r_held_mol", "W_h", "W_p"],
        "nodes.csv" => [
            "array", "plant", "node", "y_feed", "flow_factor", "admitted_cases", "excluded_cases", "omega_n",
            "u_omega_n", "t_n", "u_omega_n_prime", "u_n_prime", "w_K_range", "delta_css_1_mol", "delta_css_max_mol",
            "runs_c4_valid", "warmup_equal", "cycle1_hash_equal", "newton_hash_equal", "held_pulse_cycle1_equal",
        ],
        "rule_6b.csv" => [
            "node", "y_feed", "flow_factor", "omega_n", "u_omega_n", "t_n", "u_omega_n_prime", "loo_constant",
            "loo_linear", "fold_collinear",
        ],
        "check_6c.csv" => [
            "model", "node", "omega_n", "u_omega_n_prime", "omega_check", "u_omega_check_prime", "abs_difference",
            "margin", "status",
        ],
        "criteria.csv" => ["criterion", "status", "value", "limit", "detail"],
    )
    const OMR_CRITERIA = [
        "C1 admitted (OD-43): c1 nominal", "C1 admitted (OD-43): c1 mild1", "C1 admitted (OD-43): c1 severe1",
        "C1 admitted (OD-43): c2b nominal", "C2 at K (OD-44)", "C3 linearity (range)", "C4 balance (OD-5)",
        "g_c <= B_dN (check)", "OA9 bitwise", "6b (OD-45)", "6c (OD-46)", "OA3 reference drift (OD-15)",
    ]
    const OMR_OMEGA_TOP = ["report_run", "form", "omega", "source_batches", "rule_6b", "check_6c", "nodes"]
    const OMR_NODE_KEYS = ["label", "y_feed", "flow_factor", "omega_n", "u_n", "usable_cases", "excluded_cases"]
end

"""
    om(name::Symbol, args::Any...) -> Any

Call the function `name` of experiments/omega_report.jl, included in a sandbox module.
"""
om(name::Symbol, args::Any...) = Base.invokelatest(sandbox_global(shared_sandbox(OMR_SCRIPT), name), args...)

"""
    om_case(pulse::NamedTuple, held::NamedTuple, reference::NamedTuple, floors::NamedTuple, b_fp::Real; c4_valid::Bool, floor_c4_valid::Bool) -> NamedTuple

The report's `case_estimates` on these arguments.
"""
om_case(
    pulse::NamedTuple, held::NamedTuple, reference::NamedTuple, floors::NamedTuple, b_fp::Real; c4_valid::Bool,
    floor_c4_valid::Bool,
) = Base.invokelatest(
    sandbox_global(shared_sandbox(OMR_SCRIPT), :case_estimates), pulse, held, reference, floors, b_fp; c4_valid, floor_c4_valid,
)

"""
    om_series(n_fed::AbstractVector{<:Real}, n_evac::AbstractVector{<:Real}, n_raff::AbstractVector{<:Real}, n_bd::AbstractVector{<:Real}; gap::AbstractVector{<:Real} = zero(n_fed), bound::Real = 2.0^-10) -> NamedTuple

The per-cycle series of one run over k = 1..K as `case_estimates` takes them: the stream
totals, N in the order of (OD-3), the inventory change N + `gap`, O = 0 and B = `bound`.
"""
function om_series(
        n_fed::AbstractVector{<:Real}, n_evac::AbstractVector{<:Real}, n_raff::AbstractVector{<:Real},
        n_bd::AbstractVector{<:Real}; gap::AbstractVector{<:Real} = zero(n_fed), bound::Real = 2.0^-10,
    )
    N = n_fed .- n_evac .- n_raff .- n_bd
    return (; n_fed, n_evac, n_raff, n_bd, N, dN_bed = N .+ gap, O = zero(n_fed), B = fill(bound, length(n_fed)))
end

@testset "OM1 (a), (b): r_k with the Re^ref netting, ΔN_1, B_ΔN and g_c [omega derivation, OD-2, OD-3, OD-6, OD-7, OD-10, OD-41]" begin
    # Cycle 1: Re^ref = 3/4; cycle 2: Re^ref = 1/2.
    r = om(:netted_capture, [3.5, 4.75], [4.5, 8.5], [3.0, 4.0], [4.0, 8.0])
    @test r == [1 / 2 - (3 / 4) * (1 / 2), 3 / 4 - (1 / 2) * (1 / 2)]
    @test r == [1 / 8, 1 / 2]
    @test_throws ArgumentError om(:netted_capture, [1.0], [1.0, 2.0], [1.0], [1.0])
    @test_throws ArgumentError om(:netted_capture, [1.0], [1.0], [1.0], [0.0])
    @test om(:stream_bed_change, 8.0, 4.0, 2.0, 1.0) == 1.0
    @test om(:extra_bed_CO2, 3 / 2, 1 / 2) == 1.0
    @test om(:two_run_bound, 2.0^-10, 2.0^-9, 2.0^-40, -2.0^-12, 2.0^-11) == 2.0^-10 + 2.0^-9 + 2 * 2.0^-40 + 2.0^-12 + 2.0^-11
    @test om(:measured_gap, 1 / 2, 5 / 8, 1 / 4) == 1 / 8
    @test om(:measured_gap, -1 / 2, -5 / 8, -1 / 4) == 1 / 8
end

@testset "OM1 (c): C4 per cycle with the margin (B_k + B_fp + |O_k|)/n_fed [omega derivation, OD-4, OD-5; decision 5 (a)]" begin
    B, B_fp, O, n_fed = 2.0^-10, 2.0^-30, -2.0^-12, 8.0
    margin = (B + B_fp + abs(O)) / n_fed
    at_margin = om(:balance_within, 1.0, 1.0 + (B + B_fp + abs(O)), n_fed, B, B_fp, O)
    @test at_margin.margin == margin
    @test at_margin.difference == margin
    @test at_margin.within
    @test !om(:balance_within, 1.0, 1.0 + (B + B_fp + abs(O)) + 2.0^-40, n_fed, B, B_fp, O).within
    # Fails against B_k alone, admitted by B_fp + |O_k|.
    only_bound = om(:balance_within, 1.0, 1.0 + B + abs(O), n_fed, B, B_fp, O)
    @test only_bound.difference > B / n_fed
    @test only_bound.within
end

@testset "OM1 (d): solver floors φ_r, φ_N from the T*/1e-8 pair [omega derivation, OD-16]" begin
    floors = om(:solver_floors, [1 / 2, 1 / 4, 1 / 8], [1 / 2 + 2.0^-20, 1 / 4 - 2.0^-18, 1 / 8], 1.0, 1.0 - 2.0^-19)
    @test floors.phi_r == 2.0^-18
    @test floors.k_phi_r == 2
    @test floors.phi_N == 2.0^-19
end

@testset "OM2 (a), (b): W_h, W_p, w_K and τ_c, W_h(K) = W_p(K) on an exactly superposing sequence [omega derivation, OD-37, OD-38, OD-39]" begin
    r_pulse = [1 / 2, 1 / 4, 1 / 8, 1 / 16]
    r_held = [1 / 2, 3 / 4, 7 / 8, 15 / 16]
    W_h = om(:held_partial, r_held, 2.0)
    W_p = om(:pulse_partial, r_pulse, 2.0)
    @test W_h == [0.0, 1 / 8, 3 / 16, 7 / 32]
    @test W_p == [0.0, 1 / 8, 3 / 16, 7 / 32]
    @test last(W_h) == last(W_p) == 7 / 32
    @test om(:truncation_measure, W_h) == 3 / 32
    # The largest movement need not be at K/2.
    @test om(:truncation_measure, [0.0, 1 / 4, 1 / 2, 1 / 4]) == 1 / 4
    @test_throws ArgumentError om(:truncation_measure, [0.0, 1.0, 2.0])
end

"""
    om_held(increments::AbstractVector{<:Real}) -> Vector{Float64}

The held response with r_1 = 0 and r_k − r_{k−1} = `increments[k − 1]`, k = 2..K.
"""
om_held(increments::AbstractVector{<:Real}) = cumsum([0.0; increments])

@testset "OM2 (c): slow-mode check q̂_c ≤ q_max = 2^(-2/K) [omega derivation, OD-40]" begin
    K = 8
    @test om(:q_max, K) ≈ 2.0^(-1 / 4) rtol = eps()
    @test om(:q_max, 4)^2 ≈ 1 / 2 rtol = 4eps()
    # The fit of four logarithms and its exponential carry a few ulps of rounding; q = 1/2 and
    # 15/16 lie far on either side of q_max(8) ≈ 0.841.
    halves = om(:slow_mode, om_held([0.5^k for k in 2:K]))
    @test halves.q_hat ≈ 1 / 2 rtol = 1.0e-12
    @test halves.settled
    slow = om(:slow_mode, om_held([(15 / 16)^k for k in 2:K]))
    @test slow.q_hat ≈ 15 / 16 rtol = 1.0e-12
    @test !slow.settled
    # A negative mode: magnitudes fitted, so q̂_c estimates |q|.
    alternating = om(:slow_mode, om_held([(-1 / 2)^k for k in 2:K]))
    @test alternating.q_hat ≈ 1 / 2 rtol = 1.0e-12
    @test alternating.settled
    # A zero increment among nonzero ones is left out of the fit.
    gappy = om(:slow_mode, om_held([0.0, 0.0, 0.0, 2.0^-5, 0.0, 2.0^-7, 2.0^-8]))
    @test gappy.q_hat ≈ 1 / 2 rtol = 1.0e-12
    @test gappy.settled
    one = om(:slow_mode, om_held([1.0, 1.0, 1.0, 2.0^-5, 0.0, 0.0, 0.0]))
    @test one.q_hat === nothing
    @test !one.settled
    @test one.label == "one nonzero increment"
    flat = om(:slow_mode, om_held([1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0]))
    @test flat.q_hat === nothing
    @test flat.settled
    @test flat.label == "all increments zero"
    @test om(:truncation_measure, om(:held_partial, om_held([1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0]), 1.0)) == 0.0
    @test_throws ArgumentError om(:slow_mode, [0.0, 1.0, 2.0])
end

@testset "OM3 (a): usability on the measured gap g_c, with B_ΔN a check that excludes no case [omega derivation, OD-41, OD-10]" begin
    phi_N, g = 2.0^-8, 1 / 8
    threshold = phi_N + g
    @test om(:is_usable, nextfloat(threshold), phi_N, g)
    @test om(:is_usable, -nextfloat(threshold), phi_N, g)
    @test !om(:is_usable, threshold, phi_N, g)
    @test !om(:is_usable, -threshold, phi_N, g)
    # Usable by (OD-41) where (OD-17), |ΔN_1| > φ_N + B_ΔN, would reject it.
    @test om(:is_usable, 2.0^-6, 2.0^-20, 2.0^-20)
    @test !(2.0^-6 > 2.0^-20 + 2.0^-4)
    # A case whose g_c exceeds B_ΔN: reported, and admitted when C4 holds (passed in).
    K, b_fp = 4, 2.0^-40
    R = [-1 / 2, 1 / 4, 1 / 8, 1 / 64]
    reference = om_series(fill(8.0, K), fill(4.0, K), fill(2.0, K), fill(1.0, K))
    raff = [3 / 2, 2.0, 2.0, 2.0]
    pulse = om_series(fill(8.0, K), 4.0 .+ R, raff, fill(1.0, K))
    held = om_series(fill(8.0, K), 4.0 .+ cumsum(R), raff, fill(1.0, K); gap = [1 / 8, 0.0, 0.0, 0.0])
    floors = (; phi_r = 2.0^-20, phi_N = 2.0^-20)
    c = om_case(pulse, held, reference, floors, b_fp; c4_valid = true, floor_c4_valid = true)
    @test c.delta_N1 == 1.0
    @test c.g_c == 1 / 8
    @test c.B_dN == 2.0^-10 + 2.0^-10 + 2 * b_fp
    @test !c.g_c_within_B_dN
    @test c.usable
    @test c.admitted
    @test isempty(c.reasons)
    # B_k = 1 mol in both runs: B_ΔN ≈ 2 mol exceeds |ΔN_1| = 1 mol, the gap g_c = 0 does not.
    wide_reference = om_series(fill(8.0, K), fill(4.0, K), fill(2.0, K), fill(1.0, K); bound = 1.0)
    wide_held = om_series(fill(8.0, K), 4.0 .+ cumsum(R), raff, fill(1.0, K); bound = 1.0)
    wide = om_case(pulse, wide_held, wide_reference, floors, b_fp; c4_valid = true, floor_c4_valid = true)
    @test wide.B_dN == 2.0 + 2 * b_fp
    @test wide.g_c == 0.0
    @test wide.usable
    @test wide.admitted
end

@testset "OM3 (b): w_K, u_c (OD-27 at w_K), u_c' = u_c + τ_c on a case, and C2 at K [omega derivation, OD-27, OD-38, OD-42, OD-44]" begin
    @test om(:case_uncertainty, 1 / 2, 1 / 2, 2.0^-8, 2.0^-8) == (2 * 2.0^-8 + (1 / 2) * 2.0^-8) / (1 / 2 - 2.0^-8)
    @test om(:case_uncertainty, 1 / 2, -1 / 2, 2.0^-8, 2.0^-8) == (2 * 2.0^-8 + (1 / 2) * 2.0^-8) / (1 / 2 - 2.0^-8)
    @test_throws ArgumentError om(:case_uncertainty, 1 / 2, 2.0^-8, 2.0^-8, 2.0^-8)
    @test om(:case_margin, 1 / 8, 1 / 16) == 3 / 16
    K, b_fp = 4, 2.0^-40
    R = [-1 / 2, 1 / 4, 1 / 8, 1 / 64]
    reference = om_series(fill(8.0, K), fill(4.0, K), fill(2.0, K), fill(1.0, K))
    raff = [3 / 2, 2.0, 2.0, 2.0]
    pulse = om_series(fill(8.0, K), 4.0 .+ R, raff, fill(1.0, K))
    held = om_series(fill(8.0, K), 4.0 .+ cumsum(R), raff, fill(1.0, K))
    floors = (; phi_r = 2.0^-20, phi_N = 2.0^-20)
    c = om_case(pulse, held, reference, floors, b_fp; c4_valid = true, floor_c4_valid = true)
    @test c.r_pulse == R
    @test c.r_held == [-1 / 2, -1 / 4, -1 / 8, -7 / 64]
    @test c.r_1 == -1 / 2
    @test c.W_h == [0.0, 1 / 4, 3 / 8, 25 / 64]
    @test c.w_K == 25 / 64
    @test c.W_p_K == 25 / 64
    @test c.tau_c == 9 / 64
    @test c.settled
    @test c.u_c == (2 * 2.0^-20 + (25 / 64) * 2.0^-20) / (1.0 - 2.0^-20)
    @test c.u_c_prime == c.u_c + 9 / 64
    @test c.D_K == 0.0
    @test c.U_K == 5 * 2.0^-20
    @test c.c2_agree
    @test c.g_c == 0.0
    @test c.g_c_within_B_dN
    @test c.delta_n_fed_1 == 0.0
    @test c.beta_1_ref == 1 / 8
    @test c.delta_css == 1.0
    @test c.e_beta_ratio == 0.0
    @test c.e_beta_bound_per_omega == 0.0
    # A case with ΔN_1 = 0 has no W_h and no u_c, and is not usable.
    flat_raff = om_series(fill(8.0, K), 4.0 .+ cumsum(R), [5 / 2, 2.0, 2.0, 2.0], fill(1.0, K))
    z = om_case(pulse, flat_raff, reference, floors, b_fp; c4_valid = true, floor_c4_valid = true)
    @test z.delta_N1 == 0.0
    @test z.w_K === nothing
    @test z.u_c === nothing
    @test !z.admitted
end

@testset "OM3 (c): ω_n, u_ω,n with |w − 2ω_n| > |w|, t_n and u'_ω,n [omega derivation, OD-31, OD-32, OD-42]" begin
    x, w = [1.0, 1.0], [0.0, 2.0]
    phi = [2.0^-8, 2.0^-8]
    omega = om(:node_omega, x, w)
    @test omega == 1.0
    @test abs(w[1] - 2omega) > abs(w[1])
    @test om(:node_omega_uncertainty, x, w, omega, phi, phi) == (2.0^-7 + 2 * 2.0^-8 + 2.0^-7 + 0.0) / 2
    @test om(:node_omega_uncertainty, x, w, omega, phi, phi) == 3 * 2.0^-8
    @test om(:node_omega, [1.0, -2.0], [1 / 2, 1 / 4]) == (1 * (1 / 2) + 4 * (1 / 4)) / 5
    @test om(:node_truncation, [1.0, -1.0], [1 / 4, 1 / 8]) == 3 / 16
    @test om(:node_truncation, [1.0, 2.0], [1 / 4, 1 / 16]) == (1 / 4 + 4 * (1 / 16)) / 5
    @test_throws ArgumentError om(:node_omega, Float64[], Float64[])
end

@testset "OM3 (d): admission and its reasons (C1); an excluded case does not enter ω_n; C3 range [omega derivation, OD-43, Sec. 12.3]" begin
    @test om(:admission, true, true, true, true) == (; admitted = true, reasons = String[])
    @test om(:admission, false, true, true, true) == (; admitted = false, reasons = ["unusable"])
    @test om(:admission, true, false, true, true) == (; admitted = false, reasons = ["not settled"])
    @test om(:admission, true, true, false, true) == (; admitted = false, reasons = ["C4 invalid run"])
    # Floors from a run that fails C4 are invalid (OD-5): the lever's cases are excluded.
    @test om(:admission, true, true, true, false) == (; admitted = false, reasons = ["floor run C4 invalid"])
    @test om(:admission, false, false, false, false) ==
        (; admitted = false, reasons = ["unusable", "not settled", "C4 invalid run", "floor run C4 invalid"])
    case = (x, w, tau, admitted) -> (;
        admitted, delta_N1 = x, w_K = w, tau_c = tau, phi_r = 2.0^-8, phi_N = 2.0^-8, u_c_prime = tau + 2.0^-6,
    )
    cases = [case(1.0, 1 / 2, 1 / 8, true), case(-1.0, 1 / 4, 1 / 4, true), case(2.0, 3.0, 1.0, false)]
    s = om(:node_summary, cases)
    @test s.admitted_count == 2
    @test s.omega_n == (1 / 2 + 1 / 4) / 2
    @test s.t_n == (1 / 8 + 1 / 4) / 2
    @test s.u_omega_n == (1 * (2.0^-7 + abs(1 / 2 - 2 * (3 / 8)) * 2.0^-8) + 1 * (2.0^-7 + abs(1 / 4 - 2 * (3 / 8)) * 2.0^-8)) / 2
    @test s.u_omega_n_prime == s.u_omega_n + s.t_n
    @test s.u_n_prime == 1 / 4 + 2.0^-6
    @test s.w_K_range == 1 / 4
    cases[3] = case(2.0, -7.0, 1.0, false)
    @test om(:node_summary, cases).omega_n === s.omega_n
    empty = om(:node_summary, [case(1.0, 1 / 2, 1 / 8, false)])
    @test empty.admitted_count == 0
    @test empty.omega_n === nothing
    @test empty.u_n_prime === nothing
    @test empty.w_K_range === nothing
    @test om(:spread, [1 / 4, 1 / 2, -1 / 8]) == 5 / 8
    @test om(:spread, Float64[]) === nothing
end

@testset "OM3 (e): C2 at K, |D_c^K| ≤ (K + 1) φ_r, and D_c^K/ΔN_1 = W_h(K) − W_p(K) [omega derivation, OD-44]" begin
    r_held = [1 / 2, 3 / 4, 7 / 8, 15 / 16]
    r_pulse = [1 / 2, 1 / 4, 1 / 8, 1 / 16 + 5 * 2.0^-12]
    phi_r = 2.0^-12
    c2 = om(:superposition_at_K, r_held, r_pulse, phi_r)
    @test c2.D == -5 * 2.0^-12
    @test c2.U == 5 * 2.0^-12
    @test c2.agree
    @test c2.D / 2 == last(om(:held_partial, r_held, 2.0)) - last(om(:pulse_partial, r_pulse, 2.0))
    beyond = om(:superposition_at_K, r_held, [1 / 2, 1 / 4, 1 / 8, 1 / 16 + 5 * 2.0^-12 + 2.0^-40], phi_r)
    @test abs(beyond.D) == 5 * 2.0^-12 + 2.0^-40
    @test !beyond.agree
    # On a case whose pulse run's ΔN_1 (1/2 mol, cycle-1 n_raff 2) differs from the held
    # run's (1 mol) while r_1 agrees: W_p takes the held ΔN_1, so the identity holds, and the
    # OA9 check of ΔN_1 is reported.
    K = 4
    R = [-1 / 2, 1 / 4, 1 / 8, 1 / 64 + 2.0^-10]
    reference = om_series(fill(8.0, K), fill(4.0, K), fill(2.0, K), fill(1.0, K))
    pulse = om_series(fill(8.0, K), 4.0 .+ R, [2.0, 2.0, 2.0, 2.0], fill(1.0, K))
    held = om_series(fill(8.0, K), 4.0 .+ cumsum([R[1:3]; 1 / 64]), [3 / 2, 2.0, 2.0, 2.0], fill(1.0, K))
    floors = (; phi_r = 2.0^-20, phi_N = 2.0^-20)
    c = om_case(pulse, held, reference, floors, 2.0^-40; c4_valid = true, floor_c4_valid = true)
    @test c.delta_N1 == 1.0
    @test c.delta_N1_pulse == 1 / 2
    @test !c.delta_N1_pulse_equal
    @test c.r_pulse[1] == c.r_held[1]
    @test c.W_p_K == (1 / 4 + 1 / 8 + 1 / 64 + 2.0^-10) / 1.0
    @test c.D_K == -2.0^-10
    @test c.D_K / c.delta_N1 == c.w_K - c.W_p_K
    same = om_case(om_series(fill(8.0, K), 4.0 .+ R, [3 / 2, 2.0, 2.0, 2.0], fill(1.0, K)), held, reference, floors, 2.0^-40; c4_valid = true, floor_c4_valid = true)
    @test same.delta_N1_pulse_equal
end

@testset "OM3 (f): check 6c on u'_ω,n + u'_ω,check, \"not compared\" for an empty set [omega derivation, OD-46, Sec. 14]" begin
    inside = om(:check_6c, 1 / 2, 1 / 8, 1 / 2 + 3 / 16, 1 / 16)
    @test inside.status == "consistent"
    @test inside.consistent === true
    @test inside.difference == 3 / 16
    @test inside.margin == 3 / 16
    outside = om(:check_6c, 1 / 2, 1 / 8, nextfloat(1 / 2 + 3 / 16), 1 / 16)
    @test outside.status == "inconsistent"
    @test outside.consistent === false
    @test om(:check_6c, nothing, nothing, 1 / 2, 1 / 16).status == "not compared: A_n empty"
    @test om(:check_6c, 1 / 2, 1 / 8, nothing, nothing).status == "not compared: check set empty"
    @test om(:check_6c, nothing, nothing, nothing, nothing).status == "not compared: A_n empty, check set empty"
    @test om(:check_6c, 1 / 2, 1 / 8, nothing, nothing).consistent === nothing
    @test om(:check_6c_summary, ["consistent", "not compared: check set empty"]) === true
    @test om(:check_6c_summary, ["consistent", "inconsistent", "not compared: A_n empty"]) === false
    @test om(:check_6c_summary, ["not compared: A_n empty", "not compared: check set empty"]) === nothing
end

@testset "OM3 (g): OD-15 reporting, δ_css, β_1^ref, the e_β ratio and its bound per |ω| [omega derivation, OD-14, OD-15; decision 2 (a)]" begin
    b = om(:beta_departure, 1.0, 8.0, -1 / 4, 2.0^-10, 2.0^-30, -2.0^-12, 1 / 2, 1 / 4)
    @test b.beta_1_ref == 1 / 8
    @test b.delta_css == 1 / 4
    @test b.e_beta_ratio == 1 / 4
    @test b.e_beta_bound_per_omega == (1 / 2) * (1 / 4 + 2.0^-10 + 2.0^-30 + 2.0^-12) / 8
    @test om(:beta_departure, 1.0, 8.0, -1 / 4, 2.0^-10, 2.0^-30, -2.0^-12, 1 / 2, 0.0).e_beta_ratio === nothing
end

@testset "OM4 (a), (b): 6b on a flat node table gives the constant, on a strong affine trend the linear form [omega derivation, OD-33, OD-34, OD-45]" begin
    labels = ["n$i" for i in 1:6]
    y = [0.0, 1.0, 0.0, 1.0, 2.0, 0.0]
    f = [0.0, 0.0, 1.0, 1.0, 0.0, 2.0]
    flat = om(:rule_6b, labels, y, f, fill(1 / 2, 6), fill(2.0^-10, 6))
    @test flat.form == "constant"
    @test flat.omega == 1 / 2
    @test flat.E_const == 0.0
    @test flat.label == "linear not below constant by the margin"
    @test flat.M_S == 6
    trend = 1 / 4 .+ 2 .* y .+ 3 .* f
    # QR least squares on a 6×3 system of small condition number: rounding only.
    @test cond([ones(6) y f]) < 1.0e4
    fit = om(:affine_fit, y, f, trend)
    @test [fit.a0, fit.a_y, fit.a_f] ≈ [1 / 4, 2.0, 3.0] rtol = 1.0e-10
    linear = om(:rule_6b, labels, y, f, trend, fill(2.0^-30, 6))
    @test linear.form == "linear"
    @test linear.label == ""
    @test [linear.coefficients.a0, linear.coefficients.a_y, linear.coefficients.a_f] ≈ [1 / 4, 2.0, 3.0] rtol = 1.0e-10
    @test linear.E_lin < linear.E_const - linear.margin
    # The same trend with a margin above E_LOO^const keeps the constant.
    wide = om(:rule_6b, labels, y, f, trend, fill(2 * linear.E_const, 6))
    @test wide.form == "constant"
    @test wide.omega == sum(trend) / 6
    @test wide.label == "linear not below constant by the margin"
end

@testset "OM4 (c): leave-one-out uses no held-out node [omega derivation, OD-33]" begin
    y = [0.0, 1.0, 0.0, 1.0, 2.0, 0.0]
    f = [0.0, 0.0, 1.0, 1.0, 0.0, 2.0]
    omega = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0] ./ 8
    loo = om(:loo_predictions, y, f, omega)
    for n in 1:6
        @test loo.constant[n] == (sum(omega) - omega[n]) / 5
        changed = copy(omega)
        changed[n] = 100.0
        moved = om(:loo_predictions, y, f, changed)
        @test moved.constant[n] === loo.constant[n]
        @test moved.linear[n] === loo.linear[n]
    end
end

@testset "OM4 (d): the switch at the median over S of u_ω,n + t_n [omega derivation, OD-45; Sec. 16 item 13 (a)]" begin
    # E_const − E_lin = 1/4: margins a few ulps below 1/4 give linear, 1/4 the constant (strict).
    @test om(:choose_form, 1 / 2, 1 / 4, 1 / 4 - 2.0^-52) == "linear"
    @test !(1 / 4 < 1 / 2 - 1 / 4)
    @test om(:choose_form, 1 / 2, 1 / 4, 1 / 4) == "constant"
    y = [0.0, 1.0, 0.0, 1.0, 2.0]
    f = [0.0, 0.0, 1.0, 1.0, 0.0]
    labels = ["n$i" for i in 1:5]
    u, t = [1 / 4, 0.0, 1 / 8, 1 / 2, 1 / 2], [1 / 8, 1 / 8, 0.0, 1 / 8, 1 / 8]
    # u + t = (3/8, 1/8, 1/8, 5/8, 5/8): the median is the third of the sorted five.
    @test om(:rule_6b, labels, y, f, fill(1.0, 5), u .+ t).margin == 3 / 8
    y6, f6 = [y; 0.0], [f; 2.0]
    u6, t6 = [u; 1 / 4], [t; 1 / 2]
    # u + t = (3/8, 1/8, 1/8, 5/8, 5/8, 3/4): the mean of the third and fourth sorted values.
    @test om(:rule_6b, [labels; "n6"], y6, f6, fill(1.0, 6), u6 .+ t6).margin == (3 / 8 + 5 / 8) / 2
end

@testset "OM4 (e), (f): fewer than five usable nodes, a collinear fold, no usable node; the node box [omega derivation, OD-35, OD-45; decision 4 (a)]" begin
    four = om(:rule_6b, ["a", "b", "c", "d"], [0.0, 1.0, 0.0, 1.0], [0.0, 0.0, 1.0, 1.0], [1.0, 2.0, 3.0, 4.0] ./ 4, fill(2.0^-10, 4))
    @test four.form == "constant"
    @test four.omega == (1.0 + 2.0 + 3.0 + 4.0) / 16
    @test four.label == "fewer than five usable nodes"
    @test four.E_const === nothing
    @test four.E_lin === nothing
    # Without e, the other four lie on f = 0.
    collinear = om(:rule_6b, ["a", "b", "c", "d", "e"], [0.0, 1.0, 2.0, 3.0, 0.0], [0.0, 0.0, 0.0, 0.0, 1.0], [1.0, 2.0, 3.0, 4.0, 5.0], fill(2.0^-10, 5))
    @test collinear.form == "constant"
    @test collinear.label == "collinear fold: e"
    @test collinear.E_lin === nothing
    @test collinear.E_const !== nothing
    @test om(:affine_fit, [0.0, 1.0, 2.0, 3.0], [0.0, 0.0, 0.0, 0.0], [1.0, 2.0, 3.0, 4.0]) === nothing
    none = om(:rule_6b, String[], Float64[], Float64[], Float64[], Float64[])
    @test none.form == "none"
    @test none.omega === nothing
    @test none.label == "no usable node"
    @test none.margin === nothing
    box = om(:node_box, [0.125, 0.15, 0.1], [1.0, 0.5, 0.75])
    @test box.y_feed_range == [0.1, 0.15]
    @test box.flow_factor_range == [0.5, 1.0]
end

@testset "Option D: Δ_c^D = |W_h(300) − W_h(100)| against τ_c(100), on a short analogue [omega derivation, OD-47]" begin
    W_h = [0.0, 1 / 8, 3 / 16, 7 / 32, 15 / 64, 31 / 128, 63 / 256, 127 / 512]
    d = om(:option_d_truncation, W_h, 4)
    @test d.delta_D == 127 / 512 - 7 / 32
    @test d.tau_short == 3 / 32
    @test d.ratio == (15 / 512) / (3 / 32)
    @test d.ratio == 5 / 16
    @test om(:option_d_truncation, [0.0, 1.0, 1.0, 1.0, 1.0, 2.0], 4).ratio === nothing
    @test_throws ArgumentError om(:option_d_truncation, W_h, 9)
end

@testset "OM10 (a): smoke run, every output and omega.toml in the format of plan Sec. 10, on fabricated runs [experiments rule; plan Secs. 3.6, 10; omega derivation, Sec. 17]" begin
    directory = mktempdir()
    # C2b's l050_on: one nonzero held increment in (K/2, K] in every case, so A'_n is empty.
    paths = omr_write!(directory; responses = Dict(("c2b", "nominal", "l050_on") => OMR_ONE_INCREMENT))
    # The runs are read from the fixture's root ([inputs] results_root), the report written to
    # the results root that RESULTS_ROOT names.
    config = TOML.parsefile(paths.config)
    config["inputs"]["results_root"] = paths.root
    ri_write_toml(paths.config, config)
    output = mktempdir()
    status_before = test_git(paths.repository, ["status", "--porcelain"])
    report = withenv("RESULTS_ROOT" => output) do
        main = sandbox_global(shared_sandbox(OMR_SCRIPT), :main)
        withenv(() -> Base.invokelatest(main, paths.config; repository = paths.repository), TEST_GIT_ENV...)
    end
    @test dirname(report) == output
    @test omr_report_runs(paths.root) == String[]
    @test test_git(paths.repository, ["status", "--porcelain"]) == status_before
    for (name, header) in OMR_HEADERS
        @test split(readline(joinpath(report, name)), ',') == header
    end
    @test length(omr_table(report, "runs.csv")) == 520
    @test length(omr_table(report, "balance.csv")) == 520 * (OMR_WARMUP + OMR_K)
    @test length(omr_table(report, "floors.csv")) == 26 * 2
    @test length(omr_table(report, "cases.csv")) == 26 * 8
    @test length(omr_table(report, "sequences.csv")) == 26 * 8 * OMR_K
    @test length(omr_table(report, "nodes.csv")) == 26
    @test length(omr_table(report, "rule_6b.csv")) == 12
    @test [r["criterion"] for r in omr_table(report, "criteria.csv")] == OMR_CRITERIA
    inputs = TOML.parsefile(joinpath(report, "inputs.toml"))
    @test [f["path"] for f in inputs["files"]] == ["tools/omega_design.toml", "experiments/configs/omega/nodes.toml"]
    @test inputs["source_batches"] == ["array_check_omega_smoke_c1", "array_check_omega_smoke_c2b"]
    @test length(inputs["run_files"]) == 2 + 520 * 3

    # Closed forms of the fixture (test/omega_report_helpers.jl): ΔN_1 = s, w_K = 25/64,
    # τ_c = 9/64, φ_r = φ_N = 2^-20, D_c^K = 0 at every case outside C2b's l050_on.
    cases = omr_table(report, "cases.csv")
    c1 = filter(r -> r["array"] == "c1" && r["plant"] == "nominal", cases)
    @test all(r -> parse(Float64, r["w_K"]) == 25 / 64, c1)
    @test all(r -> parse(Float64, r["tau_c"]) == 9 / 64, c1)
    @test all(r -> parse(Float64, r["phi_r_mol"]) == 2.0^-20 && parse(Float64, r["phi_N_mol"]) == 2.0^-20, c1)
    @test all(r -> parse(Float64, r["D_K_mol"]) == 0.0 && r["c2_agree"] == "true", c1)
    @test all(r -> r["admitted"] == "true" && r["excluded_reasons"] == "", c1)
    @test sort(unique(parse(Float64, r["delta_N1_mol"]) for r in c1)) == [-2.0, -1.0, 1.0, 2.0]
    one = filter(r -> r["array"] == "c2b" && r["node"] == "l050_on", cases)
    @test all(r -> r["admitted"] == "false" && r["excluded_reasons"] == "not settled" && r["slow_mode_label"] == "one nonzero increment", one)

    omega = TOML.parsefile(joinpath(report, "omega.toml"))
    @test sort(collect(keys(omega))) == sort(OMR_OMEGA_TOP)
    @test omega["report_run"] == basename(report)
    @test omega["form"] == "constant"
    @test omega["omega"] == 25 / 64
    @test omega["source_batches"] == ["array_check_omega_smoke_c1", "array_check_omega_smoke_c2b"]
    @test omega["rule_6b"]["usable_nodes"] == 12
    @test omega["rule_6b"]["label"] == "linear not below constant by the margin"
    @test omega["rule_6b"]["rmse_loo_constant"] == 0.0
    # u'_ω,n at every node: Σ|x|(2φ_r + |w − 2ω|φ_N)/Σx² + τ_c over x = ±1, ±1, ±2, ±2 (rounding only).
    u_prime = (12 / 20) * (2 * 2.0^-20 + (25 / 64) * 2.0^-20) + 9 / 64
    @test omega["rule_6b"]["median_u_n"] ≈ u_prime rtol = 1.0e-14
    @test omega["check_6c"]["consistent"] === true
    nodes = TOML.parsefile(joinpath(paths.repository, "experiments/configs/omega/nodes.toml"))["nodes"]
    @test [n["label"] for n in omega["nodes"]] == [n["name"] for n in nodes]
    for (entry, node) in zip(omega["nodes"], nodes)
        @test sort(collect(keys(entry))) == sort(OMR_NODE_KEYS)
        @test entry["y_feed"] == node["y_feed"]
        @test entry["flow_factor"] == node["flow_factor"]
        @test entry["omega_n"] == 25 / 64
        @test entry["u_n"] == (2 * 2.0^-20 + (25 / 64) * 2.0^-20) / (1.0 - 2.0^-20) + 9 / 64
        @test entry["usable_cases"] == 8
        @test entry["excluded_cases"] == 0
    end
    text = read(joinpath(report, "omega.toml"), String)
    at = key -> findfirst("\n" * key, text).start
    @test at("report_run =") < at("form =") < at("omega =") < at("source_batches =") < at("[rule_6b]") < at("[check_6c]") < at("[[nodes]]")
    @test occursin("u_n", text) && occursin("primed", text)

    check = omr_table(report, "check_6c.csv")
    @test length(check) == 14
    @test count(r -> r["status"] == "consistent", check) == 13
    @test only(filter(r -> r["status"] != "consistent", check))["status"] == "not compared: check set empty"
    @test only(filter(r -> r["status"] != "consistent", check))["node"] == "l050_on"
    @test sort(unique(r["model"] for r in check)) == ["N30", "mild1", "severe1"]
    criterion = name -> only(filter(r -> r["criterion"] == name, omr_table(report, "criteria.csv")))
    @test criterion("6c (OD-46)")["value"] == "13"
    @test criterion("6c (OD-46)")["limit"] == "14"
    @test criterion("C4 balance (OD-5)")["value"] == "0"
    @test criterion("C1 admitted (OD-43): c2b nominal")["value"] == "88"
    @test criterion("6b (OD-45)")["status"] == "constant"
    @test all(r -> r["delta_N1_pulse_equal"] == "true" && r["pulse_c4_valid"] == "true" && r["floor_c4_valid"] == "true", cases)
    @test all(r -> r["runs_c4_valid"] == "true", omr_table(report, "floors.csv"))
end

@testset "OM10 (b): reported, not refused: OA9 bitwise checks and a C4 failure, whose case is excluded [omega derivation, OD-5, OD-43, OA9]" begin
    directory = mktempdir()
    paths = omr_write!(directory)
    # A warm-up row that differs between two members of the set (its bound B_k doubled).
    omr_edit_csv!(paths.runs[("c1", "om_c1_l060_on_reference")], 0, "bound_mol" => 2.0^-9)
    # C4 fails in cycle 1 of one held run (N_1 = 2 mol, the bed at 65 mol): the inventory
    # change exceeds N_1 by 1/8 mol.
    held = paths.runs[("c1", "om_c1_l100_on_held_tads_s_p")]
    omr_edit_csv!(held, 1, "N_bed_CO2_end_mol" => 67.0 + 1 / 8, "dN_bed_CO2_mol" => 2.0 + 1 / 8)
    # C4 fails in cycle 2 of C2b's reference at l070_on: every case of that set is excluded.
    omr_edit_csv!(paths.runs[("c2b", "om_c2b_l070_on_reference")], 2, "N_bed_CO2_end_mol" => 67.0 + 1 / 8, "dN_bed_CO2_mol" => 1.0 + 1 / 8)
    report = omr_main(paths)
    nodes = omr_table(report, "nodes.csv")
    l070 = only(filter(r -> r["array"] == "c2b" && r["node"] == "l070_on", nodes))
    @test l070["admitted_cases"] == "0"
    @test only(filter(r -> r["model"] == "N30" && r["node"] == "l070_on", omr_table(report, "check_6c.csv")))["status"] ==
        "not compared: check set empty"
    @test all(r -> r["excluded_reasons"] == "C4 invalid run", filter(r -> r["array"] == "c2b" && r["node"] == "l070_on", omr_table(report, "cases.csv")))
    l060 = only(filter(r -> r["array"] == "c1" && r["plant"] == "nominal" && r["node"] == "l060_on", nodes))
    @test l060["warmup_equal"] == "false"
    l100 = only(filter(r -> r["array"] == "c1" && r["plant"] == "nominal" && r["node"] == "l100_on", nodes))
    @test l100["held_pulse_cycle1_equal"] == "false"
    @test l100["runs_c4_valid"] == "19"
    case = only(filter(r -> r["array"] == "c1" && r["plant"] == "nominal" && r["node"] == "l100_on" && r["case"] == "tads_s_p", omr_table(report, "cases.csv")))
    @test case["c4_valid"] == "false"
    @test case["admitted"] == "false"
    @test case["excluded_reasons"] == "C4 invalid run"
    @test parse(Float64, case["g_c_mol"]) == 1 / 8
    @test case["g_c_within_B_dN"] == "false"
    run = only(filter(r -> r["run_id"] == basename(held), omr_table(report, "runs.csv")))
    @test run["c4_valid"] == "false"
    @test run["c4_failed_cycles"] == "1"
    omega = TOML.parsefile(joinpath(report, "omega.toml"))
    entry = only(filter(n -> n["label"] == "l100_on", omega["nodes"]))
    @test entry["usable_cases"] == 7
    @test entry["excluded_cases"] == 1
    criterion = name -> only(filter(r -> r["criterion"] == name, omr_table(report, "criteria.csv")))
    @test criterion("C4 balance (OD-5)")["value"] == "2"
    @test criterion("g_c <= B_dN (check)")["value"] == "1"
    @test criterion("OA9 bitwise")["status"] == "fails"
end

"""
    om_last_cycle_dropped!(run::AbstractString) -> Nothing

Make the run `run` one of K = 3: its last omega_cycles.csv row removed and omega.toml's `K`
set to 3.
"""
function om_last_cycle_dropped!(run::AbstractString)
    omr_edit_toml!(joinpath(run, "omega.toml"), "K" => 3)
    path = joinpath(run, "omega_cycles.csv")
    write(path, join(readlines(path)[1:(end - 1)] .* "\n"))
    return nothing
end

"""
    om_refused(edit!::Function) -> NamedTuple{(:message, :reports)}

Write the default fixture, apply `edit!(paths)` and run the report, expecting a refusal.
Returns the `ArgumentError` message ("" if none) and the report run directories made.
"""
function om_refused(edit!::Function)
    paths = omr_write!(mktempdir())
    edit!(paths)
    return (; message = omr_refusal(paths), reports = omr_report_runs(paths.root))
end

@testset "OM10 (c): refusals before the run directory, each naming the offending value [experiments rule; plan Sec. 3.6, amendment 2026-12-19]" begin
    batch_path = p -> joinpath(p.root, "array_check_omega_smoke_c1", "batch.toml")
    run = (p, stem) -> p.runs[(startswith(stem, "om_c1") ? "c1" : "c2b", stem)]
    toml = (p, stem) -> joinpath(run(p, stem), "omega.toml")
    cases = [
        "batch failed" => (p -> omr_edit_toml!(batch_path(p), "failed" => true), "failed = true"),
        "missing run directory" => (p -> rm(run(p, "om_c1_l050_on_reference"); recursive = true), "no run directory"),
        "run_label" => (p -> omr_edit_toml!(joinpath(run(p, "om_c1_l050_on_reference"), "provenance.toml"), "run_label" => "other-r1"), "run_label \"other-r1\""),
        "dirty run" => (
            p -> begin
                omr_edit_toml!(joinpath(run(p, "om_c1_l050_on_reference"), "provenance.toml"), "dirty" => true)
                record = TOML.parsefile(batch_path(p))
                record["members"][1]["dirty"] = true
                ri_write_toml(batch_path(p), record)
            end, "dirty = true",
        ),
        "end_time" => (p -> omr_edit_toml!(joinpath(run(p, "om_c1_l050_on_reference"), "provenance.toml"), "end_time" => nothing), "end_time"),
        "newton" => (p -> omr_edit_toml!(toml(p, "om_c1_l050_on_reference"), "newton_converged" => false), "newton_converged = false"),
        "kind" => (p -> omr_edit_toml!(toml(p, "om_c1_l050_on_pulse_tads_s_p"), "kind" => "held"), "kind \"held\""),
        "lever" => (p -> omr_edit_toml!(toml(p, "om_c1_l050_on_pulse_tads_s_p"), "lever" => "P_I"), "lever \"P_I\""),
        "sign" => (p -> omr_edit_toml!(toml(p, "om_c1_l050_on_pulse_tads_s_p"), "delta" => -2.0), "delta = -2.0"),
        "floor" => (p -> omr_edit_toml!(toml(p, "om_c1_l050_on_floor_reference"), "floor" => false), "floor = false"),
        "size" => (
            p -> begin
                omr_edit_toml!(toml(p, "om_c1_l050_on_pulse_tads_l_p"), "delta" => 1.0)
                omr_edit_toml!(toml(p, "om_c1_l050_on_pulse_tads_l_m"), "delta" => -1.0)
            end, "size",
        ),
        "floor pulse delta" => (p -> omr_edit_toml!(toml(p, "om_c1_l050_on_floor_pulse_tads_l_p"), "delta" => 5.0), "floor pulse"),
        "K within set" => (p -> om_last_cycle_dropped!(run(p, "om_c1_l050_on_held_pi_s_m")), "differ within the set"),
        "odd K" => (p -> foreach(om_last_cycle_dropped!, [dir for (key, dir) in p.runs if key[1] == "c1"]), "K = 3 is odd"),
        "N_stream" => (p -> omr_edit_csv!(run(p, "om_c1_l050_on_reference"), 2, "N_stream_CO2_mol" => 1.0 + 2.0^-40), "N_stream_CO2_mol"),
        "dN_bed" => (p -> omr_edit_csv!(run(p, "om_c1_l050_on_reference"), 2, "dN_bed_CO2_mol" => 1.0 + 2.0^-40), "dN_bed_CO2_mol"),
        "rows" => (
            p -> begin
                path = joinpath(run(p, "om_c1_l050_on_reference"), "omega_cycles.csv")
                write(path, join(readlines(path)[1:(end - 1)] .* "\n"))
            end, "rows",
        ),
        "changed flag" => (p -> omr_edit_csv!(run(p, "om_c1_l050_on_pulse_tads_s_p"), 2, "changed" => true), "changed"),
        "decision" => (p -> omr_edit_csv!(run(p, "om_c1_l050_on_held_tads_s_p"), 3, "t_ads_s" => 67.0), "t_ads_s"),
        "missing stem" => (
            p -> begin
                record = TOML.parsefile(batch_path(p))
                filter!(m -> m["label"] != "om_c1_l050_on_held_pi_s_m-r1", record["members"])
                ri_write_toml(batch_path(p), record)
            end, "held_pi_s_m",
        ),
        "unknown stem" => (
            p -> begin
                record = TOML.parsefile(batch_path(p))
                record["members"][1]["config"] = "experiments/configs/omega/c1/om_c1_l050_on_other.toml"
                ri_write_toml(batch_path(p), record)
            end, "om_c1_l050_on_other",
        ),
        "unknown run label" => (
            p -> begin
                record = TOML.parsefile(batch_path(p))
                record["members"][1]["config"] = "experiments/configs/omega/c1/om_c1_l050_on_other.toml"
                record["members"][1]["label"] = "om_c1_l050_on_other-r1"
                ri_write_toml(batch_path(p), record)
            end, "stem om_c1_l050_on_other: not an item 6 run label",
        ),
        "node set" => (
            p -> begin
                path = joinpath(p.repository, "experiments/configs/omega/nodes.toml")
                record = TOML.parsefile(path)
                record["nodes"][1]["name"] = "l055_on"
                ri_write_toml(path, record)
                test_git(p.repository, ["commit", "-q", "-am", "nodes"])
            end, "l055_on",
        ),
        # A non-finite number would pass the bitwise checks (NaN === NaN): refused on reading.
        "NaN in omega_cycles.csv" => (p -> omr_edit_csv!(run(p, "om_c1_l050_on_reference"), 2, "O_CO2_mol" => NaN), "O_CO2_mol = \"NaN\""),
        "Inf in omega_cycles.csv" => (p -> omr_edit_csv!(run(p, "om_c1_l050_on_held_pi_s_m"), 3, "bound_mol" => Inf), "bound_mol = \"Inf\""),
        "NaN y_feed" => (p -> omr_edit_toml!(toml(p, "om_c1_l050_on_reference"), "y_feed" => NaN), "y_feed = NaN"),
        "b_fp" => (
            p -> begin
                record = TOML.parsefile(p.config)
                record["criteria"]["b_fp_mol"] = -1.0
                ri_write_toml(p.config, record)
            end, "b_fp_mol",
        ),
    ]
    for (name, (edit!, fragment)) in cases
        refused = om_refused(edit!)
        @test occursin(fragment, refused.message) || (@info "refusal $name" refused.message; false)
        @test refused.reports == String[]
    end
end

@testset "OM10 (d): a floor run failing C4 excludes its lever's cases; the pulse run's C4 is reported, not used for admission [omega derivation, OD-5, OD-16, OD-43]" begin
    paths = omr_write!(mktempdir())
    # l050_on: the t_ads floor pulse fails C4.
    omr_break_c4!(paths.runs[("c1", "om_c1_l050_on_floor_pulse_tads_l_p")], 2)
    # l060_on: the large + P_I pulse, a floor run of P_I and the pulse run of the case pi_l_p.
    omr_break_c4!(paths.runs[("c1", "om_c1_l060_on_pulse_pi_l_p")], 3)
    # l070_on: the floor reference, a floor run of both levers.
    omr_break_c4!(paths.runs[("c1", "om_c1_l070_on_floor_reference")], 1)
    # l080_on: a pulse run that is no floor run.
    omr_break_c4!(paths.runs[("c1", "om_c1_l080_on_pulse_tads_s_m")], 2)
    report = omr_main(paths)
    cases = filter(r -> r["array"] == "c1" && r["plant"] == "nominal", omr_table(report, "cases.csv"))
    at = (node, lever) -> filter(r -> r["node"] == node && (lever == "" || r["lever"] == lever), cases)
    excluded_by_floor = r -> r["floor_c4_valid"] == "false" && r["admitted"] == "false" && r["excluded_reasons"] == "floor run C4 invalid"
    @test all(excluded_by_floor, at("l050_on", "t_ads"))
    @test all(r -> r["floor_c4_valid"] == "true" && r["admitted"] == "true", at("l050_on", "P_I"))
    @test all(r -> r["c4_valid"] == "true" && r["pulse_c4_valid"] == "true", at("l050_on", ""))
    @test all(excluded_by_floor, at("l060_on", "P_I"))
    @test all(r -> r["admitted"] == "true", at("l060_on", "t_ads"))
    @test only(filter(r -> r["pulse_c4_valid"] == "false", at("l060_on", "")))["case"] == "pi_l_p"
    @test all(r -> excluded_by_floor(r) && r["c4_valid"] == "true", at("l070_on", ""))
    @test all(r -> r["admitted"] == "true" && r["floor_c4_valid"] == "true", at("l080_on", ""))
    @test only(filter(r -> r["pulse_c4_valid"] == "false", at("l080_on", "")))["case"] == "tads_s_m"
    floors = filter(r -> r["array"] == "c1" && r["plant"] == "nominal", omr_table(report, "floors.csv"))
    @test sort([(r["node"], r["lever"]) for r in floors if r["runs_c4_valid"] == "false"]) ==
        [("l050_on", "t_ads"), ("l060_on", "P_I"), ("l070_on", "P_I"), ("l070_on", "t_ads")]
    omega = TOML.parsefile(joinpath(report, "omega.toml"))
    usable = Dict(n["label"] => n["usable_cases"] for n in omega["nodes"])
    @test (usable["l050_on"], usable["l060_on"], usable["l070_on"], usable["l080_on"]) == (4, 4, 0, 8)
    @test !haskey(only(filter(n -> n["label"] == "l070_on", omega["nodes"])), "omega_n")
    criterion = name -> only(filter(r -> r["criterion"] == name, omr_table(report, "criteria.csv")))
    admitted = criterion("C1 admitted (OD-43): c1 nominal")
    @test admitted["value"] == string(12 * 8 - 4 - 4 - 8)
    @test occursin("C4 invalid run 0; floor run C4 invalid 16", admitted["detail"])
    @test criterion("C4 balance (OD-5)")["value"] == "4"
end

@testset "OM10 (e): node-dependent responses end to end: 6b picks the linear form and [linear] is the closed-form fit; 6c on a shifted check set uses the primed margins [omega derivation, OD-31, OD-32, OD-42, OD-45, OD-46; plan Sec. 10]" begin
    directory = mktempdir()
    nodes = TOML.parsefile(joinpath(ROOT, "experiments/configs/omega/nodes.toml"))["nodes"]
    plants = TOML.parsefile(joinpath(ROOT, "tools/omega_design.toml"))["omega"]["check_plants"]
    nominal = only(n for n in nodes if n["nominal"])
    # R_2 = a_n at node n, so every case of the set has w_K = R_2 + R_3 + R_4 = a_n + 9/64 and
    # τ_c = 9/64 (test/omega_report_helpers.jl), and ω_n = a_n + 9/64, affine in (y_feed, f).
    a = n -> 16 * n["y_feed"] + 2 * n["flow_factor"] - 3
    response = (n, shift) -> [-1 / 2, a(n) + shift, 1 / 8, 1 / 64]
    # C2b at l080_on is shifted by 1/8: its 6c (i) pair differs by 1/8.
    shifted = "l080_on"
    responses = Dict{Tuple{String, String, String}, Vector{Float64}}()
    for n in nodes
        responses[("c1", "nominal", n["name"])] = response(n, 0.0)
        responses[("c2b", "nominal", n["name"])] = response(n, n["name"] == shifted ? 1 / 8 : 0.0)
    end
    for p in plants
        responses[("c1", p, nominal["name"])] = response(nominal, 0.0)
    end
    paths = omr_write!(directory; responses)
    report = omr_main(paths)
    omega = TOML.parsefile(joinpath(report, "omega.toml"))
    y, f = [n["y_feed"] for n in nodes], [n["flow_factor"] for n in nodes]
    expected = [a(n) + 9 / 64 for n in nodes]
    @test omega["form"] == "linear"
    @test !haskey(omega, "omega")
    # ω_n is a_n + 9/64 up to a few ulps of rounding (a_n is not dyadic); the least-squares
    # fit amplifies that by at most cond([1 y f]) < 1e3, so 1e-10 bounds rounding only.
    @test cond([ones(length(y)) y f]) < 1.0e3
    linear = omega["linear"]
    @test linear["a0"] ≈ -3 + 9 / 64 rtol = 1.0e-10
    @test linear["a_y"] ≈ 16.0 rtol = 1.0e-10
    @test linear["a_f"] ≈ 2.0 rtol = 1.0e-10
    @test linear["y_feed_range"] == [minimum(y), maximum(y)]
    @test linear["flow_factor_range"] == [minimum(f), maximum(f)]
    for (entry, w) in zip(omega["nodes"], expected)
        @test entry["omega_n"] ≈ w rtol = 1.0e-12
    end
    rule = omega["rule_6b"]
    @test rule["usable_nodes"] == 12
    @test rule["label"] == ""
    loo_constant = [(sum(expected) - expected[n]) / 11 for n in 1:12]
    @test rule["rmse_loo_constant"] ≈ sqrt(sum(abs2, loo_constant .- expected) / 12) rtol = 1.0e-10
    # The leave-one-out affine fits of an exactly affine table: rounding only.
    @test rule["rmse_loo_linear"] < 1.0e-12
    # u'_ω,n = (Σ|x|/Σx²)(2φ_r + |w − 2ω_n|φ_N) + t_n with w = ω_n, x = ±1, ±1, ±2, ±2,
    # φ_r = φ_N = 2^-20 and t_n = 9/64; the median of twelve is the mean of the middle two.
    u_prime = w -> (12 / 20) * (2 * 2.0^-20 + abs(w) * 2.0^-20) + 9 / 64
    sorted = sort(u_prime.(expected))
    @test rule["median_u_n"] ≈ (sorted[6] + sorted[7]) / 2 rtol = 1.0e-12
    @test rule["rmse_loo_linear"] < rule["rmse_loo_constant"] - rule["median_u_n"]

    node_rows = omr_table(report, "nodes.csv")
    node_row = (array, node) -> only(filter(r -> (r["array"], r["plant"], r["node"]) == (array, "nominal", node), node_rows))
    c1, c2b = node_row("c1", shifted), node_row("c2b", shifted)
    w = a(only(n for n in nodes if n["name"] == shifted)) + 9 / 64
    check = omr_table(report, "check_6c.csv")
    row = only(filter(r -> r["model"] == "N30" && r["node"] == shifted, check))
    @test parse(Float64, row["omega_n"]) ≈ w rtol = 1.0e-12
    @test parse(Float64, row["omega_check"]) ≈ w + 1 / 8 rtol = 1.0e-12
    @test parse(Float64, row["abs_difference"]) ≈ 1 / 8 rtol = 1.0e-10
    @test row["u_omega_n_prime"] == c1["u_omega_n_prime"]
    @test row["u_omega_check_prime"] == c2b["u_omega_n_prime"]
    @test parse(Float64, row["u_omega_n_prime"]) ≈ u_prime(w) rtol = 1.0e-12
    @test parse(Float64, row["u_omega_check_prime"]) ≈ u_prime(w + 1 / 8) rtol = 1.0e-12
    @test parse(Float64, row["margin"]) == parse(Float64, row["u_omega_n_prime"]) + parse(Float64, row["u_omega_check_prime"])
    @test row["status"] == "consistent"
    # Consistent through the truncation terms only: u_ω,n + u_ω,check is near 2^-18.
    @test parse(Float64, row["abs_difference"]) > parse(Float64, c1["u_omega_n"]) + parse(Float64, c2b["u_omega_n"])
    others = filter(r -> r !== row, check)
    @test length(others) == 13
    @test all(r -> r["status"] == "consistent" && parse(Float64, r["abs_difference"]) == 0.0, others)
    @test omega["check_6c"]["consistent"] === true
    criterion = name -> only(filter(r -> r["criterion"] == name, omr_table(report, "criteria.csv")))
    @test criterion("6b (OD-45)")["status"] == "linear"
    @test criterion("C3 linearity (range)")["status"] == "no limitation"
end

@testset "OM10 (f): no C1 node with an admitted case: form = \"none\" end to end [omega derivation, OD-45, Sec. 13; plan Sec. 10]" begin
    directory = mktempdir()
    nodes = TOML.parsefile(joinpath(ROOT, "experiments/configs/omega/nodes.toml"))["nodes"]
    # One nonzero held increment in (K/2, K] at every C1 nominal set: no case settles (OD-40).
    responses = Dict(("c1", "nominal", n["name"]) => OMR_ONE_INCREMENT for n in nodes)
    paths = omr_write!(directory; responses)
    report = omr_main(paths)
    omega = TOML.parsefile(joinpath(report, "omega.toml"))
    @test sort(collect(keys(omega))) == sort(["report_run", "form", "source_batches", "rule_6b", "check_6c", "nodes"])
    @test omega["form"] == "none"
    @test omega["rule_6b"] == Dict{String, Any}("usable_nodes" => 0, "label" => "no usable node")
    @test omega["check_6c"] == Dict{String, Any}()
    for entry in omega["nodes"]
        @test sort(collect(keys(entry))) == sort(["label", "y_feed", "flow_factor", "usable_cases", "excluded_cases"])
        @test entry["usable_cases"] == 0
        @test entry["excluded_cases"] == 8
    end
    @test isempty(omr_table(report, "rule_6b.csv"))
    check = omr_table(report, "check_6c.csv")
    @test length(check) == 14
    @test all(r -> r["status"] == "not compared: A_n empty", check)
    criterion = name -> only(filter(r -> r["criterion"] == name, omr_table(report, "criteria.csv")))
    @test criterion("6b (OD-45)")["status"] == "none"
    @test criterion("6c (OD-46)")["status"] == "not compared"
    @test criterion("C3 linearity (range)")["status"] == "not evaluated"
end
