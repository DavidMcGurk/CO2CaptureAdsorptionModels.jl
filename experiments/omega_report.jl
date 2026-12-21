# Report of item 6 of the official runs, the derivation of ω (docs/plans/mpc-official-runs.md,
# Sec. 3.6 with its amendments of 2026-12-16, -17, -19 and -20; docs/derivations/omega.md,
# Sec. 17, Option A, as adopted on 2026-12-20, with Secs. 1-16 where Sec. 17 keeps them).
# Reads the finished omega_pulse runs of arrays C1 and C2b through their array checks and
# writes, only into its own run directory, omega.toml (plan Sec. 10) and the tables it is
# read from:
#
#     julia --project experiments/omega_report.jl experiments/configs/omega_report.toml
#
# Per case (lever, size, sign) of a 20-run set (array, plant, node): r_k (OD-6) of the pulse
# and held runs, ΔN_1 (OD-7), the measured gap g_c and usability (OD-41) with B_ΔN (OD-10)
# kept as a check, the partial forms W_h and W_p (OD-37), the estimate w_K = W_h(K) (OD-38),
# the truncation measure τ_c (OD-39, a measure, not a bound), the slow-mode check (OD-40),
# u_c (OD-27 at w_K) and the margin u_c' (OD-42), admission (OD-43), C2 at K (OD-44) and the
# OD-15 reporting. Per set: the floors (OD-16), C4 (OD-5) on every cycle of every run, the
# OA9 bitwise checks, ω_n (OD-31), u_ω,n (OD-32), t_n and u'_ω,n (OD-42), u_n' and the C3
# range. Over the 12 C1 nominal-plant nodes: rule 6b with the margin of (OD-45); check 6c
# (OD-46) at the 12 C2b nodes and the check plants at the nominal node. The rules Sec. 17
# drops (k_stop, k_h, q̂ of OD-20, G, r̄_∞, w_pulse, w_sus, A_n, D_c, U_c) are not computed.
# SI units: mol; ω, β, Re and the partial forms are fractions (1).
#
# Option D (Sec. 17.4), only when the config names the array check of C2b_d ([inputs]
# c2b_d): Sec. 17.3 at K_short = the C2b runs' K on D's cycles 1..K_short after its longer
# warm-up, with the floors over k ≤ K_short; ω_n^D against C1's and C2b's ω_n per node
# (differences, no criterion); per case Δ_c^D = |W_h(K) − W_h(K_short)| against τ_c(K_short)
# (OD-47, no criterion); D's own C4, OA9 and admission. D changes no other output: omega.toml
# and the tables of Option A are those of the same config without it.
#
# Outputs: inputs.toml, runs.csv, balance.csv, floors.csv, cases.csv, sequences.csv,
# nodes.csv, rule_6b.csv, check_6c.csv, criteria.csv and omega.toml; with D also
# option_d_runs.csv, option_d_floors.csv, option_d_cases.csv, option_d_sequences.csv,
# option_d_nodes.csv, option_d_truncation.csv, option_d_comparison.csv and
# option_d_criteria.csv. The omega.toml of each input run is omega_pulse.jl's own record of
# that run, a different file.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using LinearAlgebra: rank
using TOML: TOML

# Base.include: the reports are included into a bare Module() by the tests.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "execution.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "report_inputs.jl"))

const TOP_ENTRIES = ("seed", "execution", "inputs", "criteria")
const INPUT_ENTRIES = ("c1", "c2b", "design", "nodes")
const TRACKED_INPUTS = ("design", "nodes")
const CRITERIA_ENTRIES = ("b_fp_mol",)
const ARRAYS = ("c1", "c2b")
# The optional input of Option D (Sec. 17.4), the array check of C2b_d.
const OPTION_D = "c2b_d"
# The omega.toml entries of each run in which a D set must equal C2b's set at its node.
const OPTION_D_MATCH_FIELDS = ("y_feed", "flow_factor", "delta", "warmup_nonlinear_tolerance", "cycle_nonlinear_tolerance")
# (stem code, lever of omega.toml, unit and decision column of omega_cycles.csv).
const LEVERS = (("tads", "t_ads", "s", "t_ads_s"), ("pi", "P_I", "Pa", "P_I_Pa"))
const CASES = [(code, size, sign) for (code, _, _, _) in LEVERS for size in ("s", "l") for sign in ("p", "m")]
const CASE_LABELS = ["$(code)_$(size)_$(sign)" for (code, size, sign) in CASES]
const SET_LABELS = [
    "reference"; "floor_reference"; ["floor_pulse_$(code)_l_p" for (code, _, _, _) in LEVERS];
    ["pulse_" * c for c in CASE_LABELS]; ["held_" * c for c in CASE_LABELS]
]
const NODE_PATTERN = r"^(l\d{3}_(?:on|ym_fp|yp_fm))_(.+)$"
const NUMBER_COLUMNS = (
    "nonlinear_tolerance", "t_ads_s", "P_I_Pa", "n_fed_CO2_mol", "n_evac_CO2_mol", "n_raff_CO2_mol", "n_bd_CO2_mol",
    "N_stream_CO2_mol", "N_bed_CO2_start_mol", "N_bed_CO2_end_mol", "dN_bed_CO2_mol", "O_CO2_mol", "bound_mol",
)
# Rule 6b chooses between the forms only with at least five usable nodes.
# Ref: [omega derivation, OD-35, OD-45]
const MIN_NODES_6B = 5
const PLANNED_6C = "planned"
const EXCLUSION_REASONS = ("unusable", "not settled", "C4 invalid run", "floor run C4 invalid")

const RUNS_HEADER = [
    "run_id", "label", "array", "plant", "node", "case", "kind", "lever", "delta", "delta_unit", "floor",
    "cycle_nonlinear_tolerance", "K", "warmup_cycles", "y_feed", "flow_factor", "commit", "c4_valid",
    "c4_failed_cycles", "c4_max_ratio",
]
const BALANCE_HEADER = ["run_id", "cycle", "k", "beta_stream", "beta_inventory", "abs_difference", "margin", "within"]
const FLOORS_HEADER = [
    "array", "plant", "node", "lever", "pulse_run", "reference_run", "floor_pulse_run", "floor_reference_run", "delta",
    "delta_unit", "phi_r_mol", "k_of_phi_r", "phi_N_mol", "runs_c4_valid",
]
const CASES_HEADER = [
    "array", "plant", "node", "case", "lever", "size", "sign", "delta", "delta_unit", "pulse_run", "held_run",
    "reference_run", "delta_n_fed_1_mol", "r_1_mol", "delta_N1_mol", "delta_N1_pulse_mol", "delta_N1_pulse_equal",
    "delta_N1_inventory_mol", "g_c_mol", "B_dN_mol", "g_c_within_B_dN", "phi_r_mol", "phi_N_mol", "usable", "w_K", "W_p_K",
    "tau_c", "q_hat_c", "q_max", "settled", "slow_mode_label", "c4_valid", "pulse_c4_valid", "floor_c4_valid", "admitted",
    "excluded_reasons", "u_c", "u_c_prime", "D_K_mol",
    "U_K_mol", "c2_agree", "held_pulse_cycle1_equal", "beta_1_ref", "delta_css_mol", "e_beta_ratio",
    "e_beta_bound_per_omega_mol",
]
const SEQUENCES_HEADER = ["array", "plant", "node", "case", "k", "Re_ref", "r_pulse_mol", "r_held_mol", "W_h", "W_p"]
const NODES_HEADER = [
    "array", "plant", "node", "y_feed", "flow_factor", "admitted_cases", "excluded_cases", "omega_n", "u_omega_n", "t_n",
    "u_omega_n_prime", "u_n_prime", "w_K_range", "delta_css_1_mol", "delta_css_max_mol", "runs_c4_valid",
    "warmup_equal", "cycle1_hash_equal", "newton_hash_equal", "held_pulse_cycle1_equal",
]
const RULE_6B_HEADER = [
    "node", "y_feed", "flow_factor", "omega_n", "u_omega_n", "t_n", "u_omega_n_prime", "loo_constant", "loo_linear",
    "fold_collinear",
]
const CHECK_6C_HEADER = [
    "model", "node", "omega_n", "u_omega_n_prime", "omega_check", "u_omega_check_prime", "abs_difference", "margin",
    "status",
]
const CRITERIA_HEADER = ["criterion", "status", "value", "limit", "detail"]
const OPTION_D_TRUNCATION_HEADER = [
    "array", "plant", "node", "case", "lever", "admitted", "delta_N1_mol", "K_short", "K", "W_h_K_short", "W_h_K",
    "delta_D", "tau_c_K_short", "ratio",
]
const OPTION_D_COMPARISON_HEADER = [
    "node", "y_feed", "flow_factor", "admitted_cases_D", "omega_n_D", "u_omega_n_prime_D", "omega_n_c1",
    "u_omega_n_prime_c1", "omega_n_c2b", "u_omega_n_prime_c2b", "D_minus_c1", "D_minus_c2b",
]
# The keys of omega.toml in the order of plan Sec. 10 (TOML.print sorts by this order).
const OMEGA_KEY_ORDER = [
    "report_run", "form", "omega", "source_batches", "linear", "a0", "a_y", "a_f", "y_feed_range", "flow_factor_range",
    "rule_6b", "rmse_loo_constant", "rmse_loo_linear", "median_u_n", "usable_nodes", "check_6c", "consistent", "nodes",
    "label", "y_feed", "flow_factor", "omega_n", "u_n", "usable_cases", "excluded_cases",
]
const OMEGA_HEADER = """
# ω of item 6 (docs/plans/mpc-official-runs.md, Sec. 3.6 and the format of Sec. 10), by the
# estimator of docs/derivations/omega.md, Sec. 17 (Option A). Departures from the format of
# Sec. 10, pending the MPC session's agreement:
# 1. form = "none", with no omega and no [linear], when no node has an admitted case (Sec. 13);
#    Sec. 10 allows only "constant" or "linear".
# 2. [nodes] u_n carries the primed u_n', the largest per-case margin u_c' = u_c + tau_c over the node's
#    admitted cases (OD-42), and is absent, as omega_n is, for a node with no admitted case.
# 3. [nodes] usable_cases counts the admitted cases A_n' (OD-43: usable, settled, C4 valid in
#    the held run and the reference, C4 valid in the lever's floor runs); excluded_cases the
#    other cases of the node's 8.
# 4. [rule_6b] median_u_n is the median over the usable nodes of u'_omega,n = u_omega,n + t_n,
#    the margin of rule 6b (OD-45); absent when no node is usable.
# 5. [rule_6b] rmse_loo_constant and rmse_loo_linear are absent with fewer than five usable
#    nodes, and rmse_loo_linear is absent when a fold is collinear (the label names it).
# 6. [check_6c] consistent tests |omega_check - omega_n| <= u'_omega,n + u'_omega,check
#    (OD-46) at every compared pair; the table is empty, with no consistent, when no pair was
#    compared.
"""
# --- Estimators (pure; generic in the number type) -------------------------------------

"""
    netted_capture(n_evac_chg::AbstractVector{<:Real}, n_fed_chg::AbstractVector{<:Real}, n_evac_ref::AbstractVector{<:Real}, n_fed_ref::AbstractVector{<:Real}) -> Vector{<:Real}

r_k = (n_evac,k^chg − n_evac,k^ref) − Re_k^ref (n_fed,k^chg − n_fed,k^ref) (mol) over the
cycles given, with Re_k^ref = n_evac,k^ref / n_fed,k^ref (1). Amounts of CO2 in mol.
`ArgumentError` for unequal lengths or a reference n_fed that is not positive.

Ref: [omega derivation, OD-2, OD-6]
"""
function netted_capture(
        n_evac_chg::AbstractVector{<:Real}, n_fed_chg::AbstractVector{<:Real}, n_evac_ref::AbstractVector{<:Real},
        n_fed_ref::AbstractVector{<:Real},
    )
    length(n_evac_chg) == length(n_fed_chg) == length(n_evac_ref) == length(n_fed_ref) ||
        throw(ArgumentError("netted_capture: the four sequences have lengths $(length.((n_evac_chg, n_fed_chg, n_evac_ref, n_fed_ref)))"))
    all(>(0), n_fed_ref) || throw(ArgumentError("netted_capture: a reference n_fed is not positive (mol)"))
    return [
        (n_evac_chg[k] - n_evac_ref[k]) - (n_evac_ref[k] / n_fed_ref[k]) * (n_fed_chg[k] - n_fed_ref[k])
            for k in eachindex(n_evac_chg)
    ]
end

"""
    stream_bed_change(n_fed::Real, n_evac::Real, n_raff::Real, n_bd::Real) -> Real

N = n_fed − n_evac − n_raff − n_bd (mol), the stream form of the bed's CO2 change over a
cycle, in the order of experiments/omega_pulse.jl's `stream_change`.

Ref: [omega derivation, OD-1, OD-3]
"""
stream_bed_change(n_fed::Real, n_evac::Real, n_raff::Real, n_bd::Real) = n_fed - n_evac - n_raff - n_bd

"""
    extra_bed_CO2(N1_chg::Real, N1_ref::Real) -> Real

ΔN_1 = N_1^chg − N_1^ref (mol), the extra bed CO2 left by cycle 1, stream form.

Ref: [omega derivation, OD-7]
"""
extra_bed_CO2(N1_chg::Real, N1_ref::Real) = N1_chg - N1_ref

"""
    two_run_bound(B1_chg::Real, B1_ref::Real, B_fp::Real, O1_chg::Real, O1_ref::Real) -> Real

B_ΔN = B_1^chg + B_1^ref + 2 B_fp + |O_1^chg| + |O_1^ref| (mol), the worst-case bound of the
gap between the stream and inventory forms of ΔN_1; under Sec. 17 a check, not the margin.

Ref: [omega derivation, OD-10; Sec. 17.3, usability]
"""
two_run_bound(B1_chg::Real, B1_ref::Real, B_fp::Real, O1_chg::Real, O1_ref::Real) =
    B1_chg + B1_ref + 2B_fp + abs(O1_chg) + abs(O1_ref)

"""
    measured_gap(delta_N1::Real, dN_bed1_chg::Real, dN_bed1_ref::Real) -> Real

g_c = |ΔN_1 − Δ(ΔN_bed,CO2,1)| (mol), the measured two-run gap between the stream form
`delta_N1` and the inventory form (the changed run's cycle-1 inventory change less the
reference's).

Ref: [omega derivation, OD-41]
"""
measured_gap(delta_N1::Real, dN_bed1_chg::Real, dN_bed1_ref::Real) = abs(delta_N1 - (dN_bed1_chg - dN_bed1_ref))

"""
    balance_within(N_stream::Real, dN_bed::Real, n_fed::Real, B_k::Real, B_fp::Real, O_k::Real) -> NamedTuple{(:difference, :margin, :within)}

C4 of one cycle: `difference` = |N/n_fed − ΔN_bed/n_fed| (1) against `margin` =
(B_k + B_fp + |O_k|)/n_fed (1), `within` = difference ≤ margin. Amounts in mol.

Ref: [omega derivation, OD-4, OD-5]; decision 5 (a)
"""
function balance_within(N_stream::Real, dN_bed::Real, n_fed::Real, B_k::Real, B_fp::Real, O_k::Real)
    difference = abs(N_stream / n_fed - dN_bed / n_fed)
    margin = (B_k + B_fp + abs(O_k)) / n_fed
    return (; difference, margin, within = difference <= margin)
end

"""
    solver_floors(r_T::AbstractVector{<:Real}, r_floor::AbstractVector{<:Real}, delta_N1_T::Real, delta_N1_floor::Real) -> NamedTuple{(:phi_r, :k_phi_r, :phi_N)}

φ_r = max_k |r_k(T*) − r_k(1e-8)| (mol), the cycle k where it is reached (the first such),
and φ_N = |ΔN_1(T*) − ΔN_1(1e-8)| (mol); each r and ΔN_1 formed against the reference at its
own tolerance.

Ref: [omega derivation, OD-16]
"""
function solver_floors(r_T::AbstractVector{<:Real}, r_floor::AbstractVector{<:Real}, delta_N1_T::Real, delta_N1_floor::Real)
    length(r_T) == length(r_floor) || throw(ArgumentError("solver_floors: r sequences of lengths $(length(r_T)) and $(length(r_floor))"))
    differences = abs.(r_T .- r_floor)
    phi_r, k_phi_r = findmax(differences)
    return (; phi_r, k_phi_r, phi_N = abs(delta_N1_T - delta_N1_floor))
end

"""
    is_usable(delta_N1::Real, phi_N::Real, g_c::Real) -> Bool

|ΔN_1| > φ_N + g_c, strictly (mol).

Ref: [omega derivation, OD-41]
"""
is_usable(delta_N1::Real, phi_N::Real, g_c::Real) = abs(delta_N1) > phi_N + g_c

"""
    held_partial(r_held::AbstractVector{<:Real}, delta_N1::Real) -> Vector{<:Real}

W_h(k) = (r_k^held − r_1)/ΔN_1 (1) for k = 1..K, with r_1 the held run's own (OA9).
`r_held` in mol, `delta_N1` in mol, not zero.

Ref: [omega derivation, OD-37]
"""
function held_partial(r_held::AbstractVector{<:Real}, delta_N1::Real)
    iszero(delta_N1) && throw(ArgumentError("held_partial: ΔN_1 = 0 mol"))
    return [(r - first(r_held)) / delta_N1 for r in r_held]
end

"""
    pulse_partial(r_pulse::AbstractVector{<:Real}, delta_N1::Real) -> Vector{<:Real}

W_p(k) = (Σ_{j=2}^{k} r_j)/ΔN_1 (1) for k = 1..K (W_p(1) = 0), the sum taken in order.
`r_pulse` in mol, `delta_N1` in mol, not zero.

Ref: [omega derivation, OD-37]
"""
function pulse_partial(r_pulse::AbstractVector{<:Real}, delta_N1::Real)
    iszero(delta_N1) && throw(ArgumentError("pulse_partial: ΔN_1 = 0 mol"))
    sums = accumulate(+, [zero(first(r_pulse)); r_pulse[2:end]])
    return sums ./ delta_N1
end

"""
    half_window(K::Integer) -> Int

K/2 for an even K, so that K/2 is a cycle index; `ArgumentError` for an odd K.

Ref: [omega derivation, Sec. 17.3 ("Let K be even")]
"""
function half_window(K::Integer)
    (K >= 2 && iseven(K)) || throw(ArgumentError("K = $K is odd or below 2: K/2 must be a cycle index (omega derivation, Sec. 17.3)"))
    return K ÷ 2
end

"""
    truncation_measure(W_h::AbstractVector{<:Real}) -> Real

τ_c = max_{K/2 ≤ k ≤ K} |W_h(k) − W_h(K)| (1), K = length(W_h), even. A measure of the
truncation W_h(∞) − W_h(K), not a bound on it.

Ref: [omega derivation, OD-39]
"""
function truncation_measure(W_h::AbstractVector{<:Real})
    K = length(W_h)
    return maximum(abs(W_h[k] - W_h[K]) for k in half_window(K):K)
end

"""
    q_max(K::Integer) -> Real

q_max = 2^(-2/K) (1), the slow-mode limit under which |e_K| ≤ τ_c for one real mode.

Ref: [omega derivation, OD-40]
"""
q_max(K::Integer) = exp2(-2 / K)

"""
    slow_mode(r_held::AbstractVector{<:Real}) -> NamedTuple{(:q_hat, :settled, :label)}

The slow-mode check of a held response `r_held` (mol, k = 1..K, K even): the increments
d_k = r_k − r_{k−1} over K/2 < k ≤ K; the zero ones are left out; with two or more left,
q̂_c = exp of the least-squares slope of ln|d_k| on k, and the case is settled if
q̂_c ≤ q_max(K). All increments zero: settled, no q̂_c ("all increments zero"). Exactly one
nonzero: not settled, no q̂_c ("one nonzero increment"). q̂_c enters only this check.

Ref: [omega derivation, OD-40]
"""
function slow_mode(r_held::AbstractVector{<:Real})
    K = length(r_held)
    h = half_window(K)
    window = [(k, r_held[k] - r_held[k - 1]) for k in (h + 1):K]
    points = [(k, log(abs(d))) for (k, d) in window if !iszero(d)]
    isempty(points) && return (; q_hat = nothing, settled = true, label = "all increments zero")
    length(points) == 1 && return (; q_hat = nothing, settled = false, label = "one nonzero increment")
    k_mean = sum(first, points) / length(points)
    y_mean = sum(last, points) / length(points)
    slope = sum((k - k_mean) * (y - y_mean) for (k, y) in points) / sum((k - k_mean)^2 for (k, _) in points)
    q_hat = exp(slope)
    return (; q_hat, settled = q_hat <= q_max(K), label = "")
end

"""
    case_uncertainty(w::Real, delta_N1::Real, phi_r::Real, phi_N::Real) -> Real

u_c = (2φ_r + |w| φ_N)/(|ΔN_1| − φ_N) (1), the exact worst case of the solver error of the
estimate `w` (here w_K) under OA1 and OA2; floors and ΔN_1 in mol. `ArgumentError` if
|ΔN_1| ≤ φ_N.

Ref: [omega derivation, OD-27; Sec. 17.3 (w = w_K)]
"""
function case_uncertainty(w::Real, delta_N1::Real, phi_r::Real, phi_N::Real)
    abs(delta_N1) > phi_N || throw(ArgumentError("case_uncertainty: |ΔN_1| = $(abs(delta_N1)) mol is not above φ_N = $phi_N mol"))
    return (2phi_r + abs(w) * phi_N) / (abs(delta_N1) - phi_N)
end

"""
    case_margin(u_c::Real, tau_c::Real) -> Real

u_c' = u_c + τ_c (1), a margin, not an error bound.

Ref: [omega derivation, OD-42]
"""
case_margin(u_c::Real, tau_c::Real) = u_c + tau_c

"""
    admission(usable::Bool, settled::Bool, c4_valid::Bool, floor_c4_valid::Bool) -> NamedTuple{(:admitted, :reasons)}

A case is admitted if it is usable (OD-41), settled (OD-40), C4 holds in both its runs
(`c4_valid`) and C4 holds in the three runs its lever's floors come from (`floor_c4_valid`);
`reasons` lists the failed conditions as "unusable", "not settled", "C4 invalid run",
"floor run C4 invalid".

Two readings, not settled by the derivation's text. "Both runs" of (OD-43) is read as the
held run and the reference, the two runs w_K = W_h(K) is formed from (OD-37, OD-38); the
pulse run's C4 enters only W_p and C2 (OD-44), which are reported, and is reported per case
(cases.csv `pulse_c4_valid`), not used for admission. A run that fails C4 is invalid (OD-5),
so floors φ_r, φ_N (OD-16) taken from an invalid run are not used: the floors of a lever
come from its large + pulse, its floor pulse and the floor reference, and if C4 fails in any
of them, every case of that lever in the set is excluded ("floor run C4 invalid").

Ref: [omega derivation, OD-43, OD-5, OD-16]
"""
function admission(usable::Bool, settled::Bool, c4_valid::Bool, floor_c4_valid::Bool)
    reasons = String[]
    usable || push!(reasons, "unusable")
    settled || push!(reasons, "not settled")
    c4_valid || push!(reasons, "C4 invalid run")
    floor_c4_valid || push!(reasons, "floor run C4 invalid")
    return (; admitted = isempty(reasons), reasons)
end

"""
    superposition_at_K(r_held::AbstractVector{<:Real}, r_pulse::AbstractVector{<:Real}, phi_r::Real) -> NamedTuple{(:D, :U, :agree)}

C2 at K: D = r_K^held − Σ_{k=1}^{K} r_k^pulse (mol, the sum in order), U = (K + 1) φ_r (mol),
agree = |D| ≤ U.

Ref: [omega derivation, OD-44]
"""
function superposition_at_K(r_held::AbstractVector{<:Real}, r_pulse::AbstractVector{<:Real}, phi_r::Real)
    K = length(r_pulse)
    length(r_held) == K || throw(ArgumentError("superposition_at_K: held and pulse sequences of lengths $(length(r_held)) and $K"))
    D = last(r_held) - foldl(+, r_pulse)
    U = (K + 1) * phi_r
    return (; D, U, agree = abs(D) <= U)
end

"""
    beta_departure(N1_ref::Real, n_fed1_ref::Real, dN_bed1_ref::Real, B1_ref::Real, B_fp::Real, O1_ref::Real, delta_n_fed1::Real, delta_N1::Real) -> NamedTuple{(:beta_1_ref, :delta_css, :e_beta_ratio, :e_beta_bound_per_omega)}

The OD-15 report of one case: β_1^ref = N_1^ref/n_fed,1^ref (1); δ_css = |ΔN_bed,CO2,1^ref|
(mol); the ratio |β_1^ref Δn_fed,1/ΔN_1| (1), `nothing` when ΔN_1 = 0; and the bound of
|e_β| per |ω*|, |Δn_fed,1| (δ_css + B_1^ref + B_fp + |O_1^ref|)/n_fed,1^ref (mol). Reported
with no criterion.

Ref: [omega derivation, OD-14, OD-15]; decision 2 (a)
"""
function beta_departure(
        N1_ref::Real, n_fed1_ref::Real, dN_bed1_ref::Real, B1_ref::Real, B_fp::Real, O1_ref::Real, delta_n_fed1::Real,
        delta_N1::Real,
    )
    beta_1_ref = N1_ref / n_fed1_ref
    delta_css = abs(dN_bed1_ref)
    e_beta_ratio = iszero(delta_N1) ? nothing : abs(beta_1_ref * delta_n_fed1 / delta_N1)
    e_beta_bound_per_omega = abs(delta_n_fed1) * (delta_css + B1_ref + B_fp + abs(O1_ref)) / n_fed1_ref
    return (; beta_1_ref, delta_css, e_beta_ratio, e_beta_bound_per_omega)
end

"""
    case_estimates(pulse::NamedTuple, held::NamedTuple, reference::NamedTuple, floors::NamedTuple, b_fp::Real; c4_valid::Bool, floor_c4_valid::Bool) -> NamedTuple

Every per-case quantity of Sec. 17.3 from the cycles k = 1..K of the pulse, held and
reference runs (each with vectors `n_fed`, `n_evac`, `n_raff`, `n_bd`, `N`, `dN_bed`, `O`,
`B`, mol) and the lever's `floors` (`phi_r`, `phi_N`, mol): r of both runs (OD-6); ΔN_1, g_c
and B_ΔN from the held run; usability (OD-41); W_h, W_p, w_K, τ_c (OD-37 to OD-39) and the
slow mode (OD-40), `nothing` where ΔN_1 = 0; u_c and u_c' (OD-27, OD-42), `nothing` where
|ΔN_1| ≤ φ_N; admission (OD-43) with `c4_valid` (C4 of the held run and the reference) and
`floor_c4_valid` (C4 of the lever's floor runs); C2 at K (OD-44); the OD-15 report.

W_p is divided by the held run's ΔN_1, as W_h is, a reading of (OD-37), whose two forms
share one ΔN_1. The pulse run's ΔN_1 equals it bitwise under OA9, and its check is reported
(`delta_N1_pulse`, `delta_N1_pulse_equal`), not refused. With one ΔN_1,
D_c^K/ΔN_1 = W_h(K) − W_p(K) (OD-44) holds in exact arithmetic whenever the held and pulse
runs' r_1 agree (the OA9 row check), also where the pulse run's ΔN_1 does not.

Ref: [omega derivation, Sec. 17.3; OD-37, OD-44, OA9]
"""
function case_estimates(
        pulse::NamedTuple, held::NamedTuple, reference::NamedTuple, floors::NamedTuple, b_fp::Real; c4_valid::Bool,
        floor_c4_valid::Bool,
    )
    r_pulse = netted_capture(pulse.n_evac, pulse.n_fed, reference.n_evac, reference.n_fed)
    r_held = netted_capture(held.n_evac, held.n_fed, reference.n_evac, reference.n_fed)
    delta_N1 = extra_bed_CO2(held.N[1], reference.N[1])
    delta_N1_pulse = extra_bed_CO2(pulse.N[1], reference.N[1])
    delta_N1_inventory = held.dN_bed[1] - reference.dN_bed[1]
    g_c = measured_gap(delta_N1, held.dN_bed[1], reference.dN_bed[1])
    B_dN = two_run_bound(held.B[1], reference.B[1], b_fp, held.O[1], reference.O[1])
    usable = is_usable(delta_N1, floors.phi_N, g_c)
    W_h = iszero(delta_N1) ? nothing : held_partial(r_held, delta_N1)
    W_p = iszero(delta_N1) ? nothing : pulse_partial(r_pulse, delta_N1)
    w_K = W_h === nothing ? nothing : last(W_h)
    tau_c = W_h === nothing ? nothing : truncation_measure(W_h)
    slow = slow_mode(r_held)
    u_c = (W_h !== nothing && abs(delta_N1) > floors.phi_N) ? case_uncertainty(w_K, delta_N1, floors.phi_r, floors.phi_N) : nothing
    u_c_prime = u_c === nothing ? nothing : case_margin(u_c, tau_c)
    decision = admission(usable, slow.settled, c4_valid, floor_c4_valid)
    c2 = superposition_at_K(r_held, r_pulse, floors.phi_r)
    delta_n_fed_1 = held.n_fed[1] - reference.n_fed[1]
    beta = beta_departure(
        reference.N[1], reference.n_fed[1], reference.dN_bed[1], reference.B[1], b_fp, reference.O[1], delta_n_fed_1, delta_N1,
    )
    return (;
        r_pulse, r_held, r_1 = r_held[1], delta_N1, delta_N1_pulse, delta_N1_pulse_equal = delta_N1_pulse === delta_N1,
        delta_N1_inventory, g_c, B_dN,
        g_c_within_B_dN = g_c <= B_dN, usable, W_h, W_p, w_K, W_p_K = W_p === nothing ? nothing : last(W_p), tau_c,
        q_hat = slow.q_hat, settled = slow.settled, slow_label = slow.label, u_c, u_c_prime, decision.admitted,
        decision.reasons, D_K = c2.D, U_K = c2.U, c2_agree = c2.agree, delta_n_fed_1, beta.beta_1_ref, beta.delta_css,
        beta.e_beta_ratio, beta.e_beta_bound_per_omega, floors.phi_r, floors.phi_N,
    )
end

"""
    node_omega(x::AbstractVector{<:Real}, w::AbstractVector{<:Real}) -> Real

ω_n = Σ x_c² w_c / Σ x_c² (1) over the admitted cases, x_c = ΔN_1,c (mol) and w_c = w_K,c,
both levers pooled. `ArgumentError` for an empty set.

Ref: [omega derivation, OD-31; Sec. 17.3]
"""
function node_omega(x::AbstractVector{<:Real}, w::AbstractVector{<:Real})
    (isempty(x) || length(x) != length(w)) && throw(ArgumentError("node_omega: $(length(x)) weights for $(length(w)) estimates"))
    return sum(x[c]^2 * w[c] for c in eachindex(x)) / sum(abs2, x)
end

"""
    node_omega_uncertainty(x::AbstractVector{<:Real}, w::AbstractVector{<:Real}, omega::Real, phi_r::AbstractVector{<:Real}, phi_N::AbstractVector{<:Real}) -> Real

u = Σ |x_c| (2φ_r,c + |w_c − 2ω| φ_N,c) / Σ x_c² (1), the first-order bound of the solver
error of ω (OD-31), each case with its own lever floors (mol); u_ω,n with ω = ω_n, u_ω,check
with the check's own set and estimate.

Ref: [omega derivation, OD-32]
"""
function node_omega_uncertainty(
        x::AbstractVector{<:Real}, w::AbstractVector{<:Real}, omega::Real, phi_r::AbstractVector{<:Real},
        phi_N::AbstractVector{<:Real},
    )
    isempty(x) && throw(ArgumentError("node_omega_uncertainty: no admitted case"))
    return sum(abs(x[c]) * (2phi_r[c] + abs(w[c] - 2omega) * phi_N[c]) for c in eachindex(x)) / sum(abs2, x)
end

"""
    node_truncation(x::AbstractVector{<:Real}, tau::AbstractVector{<:Real}) -> Real

t_n = Σ x_c² τ_c / Σ x_c² (1) over the admitted cases, x_c = ΔN_1,c (mol).

Ref: [omega derivation, OD-42]
"""
function node_truncation(x::AbstractVector{<:Real}, tau::AbstractVector{<:Real})
    isempty(x) && throw(ArgumentError("node_truncation: no admitted case"))
    return sum(x[c]^2 * tau[c] for c in eachindex(x)) / sum(abs2, x)
end

"""
    spread(values::AbstractVector{<:Real}) -> Union{Nothing, Real}

The range, maximum minus minimum, of `values`; `nothing` when empty. C3's spread.

Ref: [omega derivation, Sec. 12.3]; decision 9 (a)
"""
spread(values::AbstractVector{<:Real}) = isempty(values) ? nothing : maximum(values) - minimum(values)

"""
    node_summary(cases::AbstractVector) -> NamedTuple

Over the admitted cases of a set (`admitted`, `delta_N1`, `w_K`, `tau_c`, `phi_r`, `phi_N`,
`u_c_prime` of each): their number, ω_n (OD-31), u_ω,n (OD-32), t_n and u'_ω,n = u_ω,n + t_n
(OD-42), u_n' = max u_c' (OD-42, reported), and the C3 range of w_K; each `nothing` when no
case is admitted.

Ref: [omega derivation, OD-31, OD-32, OD-42, Sec. 12.3; Sec. 17.3]
"""
function node_summary(cases::AbstractVector)
    admitted = [c for c in cases if c.admitted]
    isempty(admitted) && return (;
        admitted_count = 0, omega_n = nothing, u_omega_n = nothing, t_n = nothing, u_omega_n_prime = nothing,
        u_n_prime = nothing, w_K_range = nothing,
    )
    x = [c.delta_N1 for c in admitted]
    w = [c.w_K for c in admitted]
    omega_n = node_omega(x, w)
    u_omega_n = node_omega_uncertainty(x, w, omega_n, [c.phi_r for c in admitted], [c.phi_N for c in admitted])
    t_n = node_truncation(x, [c.tau_c for c in admitted])
    return (;
        admitted_count = length(admitted), omega_n, u_omega_n, t_n, u_omega_n_prime = u_omega_n + t_n,
        u_n_prime = maximum(c.u_c_prime for c in admitted), w_K_range = spread(w),
    )
end

"""
    affine_fit(y_feed::AbstractVector{<:Real}, f::AbstractVector{<:Real}, omega::AbstractVector{<:Real}) -> Union{Nothing, NamedTuple{(:a0, :a_y, :a_f)}}

The unweighted least-squares fit ω = a0 + a_y y_feed + a_f f (all 1), or `nothing` when
[1 y_feed f] has rank below 3 (`LinearAlgebra.rank` at its default tolerance): the nodes
do not determine the affine fit.

Ref: [omega derivation, OD-33]; decision 4 (a)
"""
function affine_fit(y_feed::AbstractVector{<:Real}, f::AbstractVector{<:Real}, omega::AbstractVector{<:Real})
    A = [ones(length(y_feed)) y_feed f]
    (length(y_feed) >= 3 && rank(A) == 3) || return nothing
    a = A \ omega
    return (; a0 = a[1], a_y = a[2], a_f = a[3])
end

"""
    loo_predictions(y_feed::AbstractVector{<:Real}, f::AbstractVector{<:Real}, omega::AbstractVector{<:Real}) -> NamedTuple{(:constant, :linear)}

For each node n, the predictions of ω_n from the other nodes only: their mean, and the
affine fit on them evaluated at (y_feed,n, f_n), `nothing` where those nodes do not
determine it.

Ref: [omega derivation, OD-33]
"""
function loo_predictions(y_feed::AbstractVector{<:Real}, f::AbstractVector{<:Real}, omega::AbstractVector{<:Real})
    M = length(omega)
    constant = Vector{Any}(undef, M)
    linear = Vector{Any}(undef, M)
    for n in 1:M
        others = [m for m in 1:M if m != n]
        constant[n] = sum(omega[others]) / (M - 1)
        fit = affine_fit(y_feed[others], f[others], omega[others])
        linear[n] = fit === nothing ? nothing : fit.a0 + fit.a_y * y_feed[n] + fit.a_f * f[n]
    end
    return (; constant, linear)
end

"""
    median_value(x::AbstractVector{<:Real}) -> Real

The median of a non-empty `x`: the middle value of the sorted values, or the mean of the
two middle values for an even count.
"""
function median_value(x::AbstractVector{<:Real})
    isempty(x) && throw(ArgumentError("median_value: no values"))
    y = sort(x)
    n = length(y)
    return isodd(n) ? y[(n + 1) ÷ 2] : (y[n ÷ 2] + y[n ÷ 2 + 1]) / 2
end

"""
    choose_form(E_const::Real, E_lin::Real, margin::Real) -> String

"linear" if E_LOO^lin < E_LOO^const − margin, strictly, else "constant".

Ref: [omega derivation, OD-45]
"""
choose_form(E_const::Real, E_lin::Real, margin::Real) = E_lin < E_const - margin ? "linear" : "constant"

"""
    rule_6b(labels::AbstractVector{<:AbstractString}, y_feed::AbstractVector{<:Real}, f::AbstractVector{<:Real}, omega::AbstractVector{<:Real}, margins::AbstractVector{<:Real}) -> NamedTuple

Rule 6b over the usable nodes S (`labels`, their y_feed and f, ω_n and the per-node margins
u'_ω,n = u_ω,n + t_n): M_S = 0 gives form "none" ("no usable node"); otherwise the margin
is the median of `margins`, and with M_S < 5 the form is the constant, the mean of ω_n,
labelled; with M_S ≥ 5 the leave-one-out RMS errors are formed (OD-33, OD-34), a fold whose
other nodes do not determine the affine fit gives the constant, labelled "collinear fold:
<nodes>", and otherwise `choose_form`. Returns `form`, `omega` (constant) or `coefficients`
(linear), `E_const`, `E_lin`, `margin`, `label`, `M_S` and the per-fold `loo`.

Ref: [omega derivation, OD-33, OD-34, OD-35, OD-45]; decisions 4 (a), 11 (a), 13 (a)
"""
function rule_6b(
        labels::AbstractVector{<:AbstractString}, y_feed::AbstractVector{<:Real}, f::AbstractVector{<:Real},
        omega::AbstractVector{<:Real}, margins::AbstractVector{<:Real},
    )
    M_S = length(omega)
    length(labels) == length(y_feed) == length(f) == length(margins) == M_S ||
        throw(ArgumentError("rule_6b: node vectors of unequal lengths"))
    M_S == 0 && return (;
        form = "none", omega = nothing, coefficients = nothing, E_const = nothing, E_lin = nothing, margin = nothing,
        label = "no usable node", M_S, loo = nothing,
    )
    margin = median_value(margins)
    constant = sum(omega) / M_S
    M_S < MIN_NODES_6B && return (;
        form = "constant", omega = constant, coefficients = nothing, E_const = nothing, E_lin = nothing, margin,
        label = "fewer than five usable nodes", M_S, loo = nothing,
    )
    loo = loo_predictions(y_feed, f, omega)
    E_const = sqrt(sum((loo.constant[n] - omega[n])^2 for n in 1:M_S) / M_S)
    collinear = [labels[n] for n in 1:M_S if loo.linear[n] === nothing]
    if !isempty(collinear)
        return (;
            form = "constant", omega = constant, coefficients = nothing, E_const, E_lin = nothing, margin,
            label = "collinear fold: $(join(collinear, ", "))", M_S, loo,
        )
    end
    E_lin = sqrt(sum((loo.linear[n] - omega[n])^2 for n in 1:M_S) / M_S)
    form = choose_form(E_const, E_lin, margin)
    form == "constant" && return (;
        form, omega = constant, coefficients = nothing, E_const, E_lin, margin,
        label = "linear not below constant by the margin", M_S, loo,
    )
    return (; form, omega = nothing, coefficients = affine_fit(y_feed, f, omega), E_const, E_lin, margin, label = "", M_S, loo)
end

"""
    node_box(y_feed::AbstractVector{<:Real}, f::AbstractVector{<:Real}) -> NamedTuple{(:y_feed_range, :flow_factor_range)}

The bounding rectangle in (y_feed, f) (1) of the item 6 nodes, each as [min, max].

Ref: [mpc-official-runs plan, Sec. 3.6, 6b]; [omega derivation, OD-35]
"""
node_box(y_feed::AbstractVector{<:Real}, f::AbstractVector{<:Real}) =
    (; y_feed_range = [minimum(y_feed), maximum(y_feed)], flow_factor_range = [minimum(f), maximum(f)])

"""
    check_6c(omega_n::Union{Nothing, Real}, u_n::Union{Nothing, Real}, omega_check::Union{Nothing, Real}, u_check::Union{Nothing, Real}) -> NamedTuple{(:status, :consistent, :difference, :margin)}

Check 6c at one pair: consistent if |ω_check − ω_n| ≤ u'_ω,n + u'_ω,check (`u_n`, `u_check`,
1). Where either set has no admitted case (`nothing`), the pair is "not compared", naming
the empty set, and `consistent` is `nothing`.

Ref: [omega derivation, OD-46, Sec. 14]
"""
function check_6c(
        omega_n::Union{Nothing, Real}, u_n::Union{Nothing, Real}, omega_check::Union{Nothing, Real},
        u_check::Union{Nothing, Real},
    )
    empty = String[]
    omega_n === nothing && push!(empty, "A_n empty")
    omega_check === nothing && push!(empty, "check set empty")
    isempty(empty) ||
        return (; status = "not compared: " * join(empty, ", "), consistent = nothing, difference = nothing, margin = nothing)
    difference = abs(omega_check - omega_n)
    margin = u_n + u_check
    consistent = difference <= margin
    return (; status = consistent ? "consistent" : "inconsistent", consistent, difference, margin)
end

"""
    check_6c_summary(statuses::AbstractVector{<:AbstractString}) -> Union{Nothing, Bool}

The `consistent` of omega.toml from the pairs' statuses: `false` if any pair is
inconsistent, `true` if at least one is compared and none is, `nothing` (key absent) if no
pair is compared.

Ref: [omega derivation, OD-46, Sec. 14]
"""
function check_6c_summary(statuses::AbstractVector{<:AbstractString})
    "inconsistent" in statuses && return false
    return "consistent" in statuses ? true : nothing
end

"""
    option_d_truncation(W_h::AbstractVector{<:Real}, K_short::Integer) -> NamedTuple{(:delta_D, :tau_short, :ratio)}

Option D's direct check of τ_c on one held run to K = length(W_h): Δ_c^D = |W_h(K) −
W_h(K_short)| (1), τ_c(K_short) by (OD-39) on W_h(1..K_short), and their ratio (`nothing`
when τ_c(K_short) = 0). Reported with no criterion.

Ref: [omega derivation, OD-47]
"""
function option_d_truncation(W_h::AbstractVector{<:Real}, K_short::Integer)
    K_short < length(W_h) || throw(ArgumentError("option_d_truncation: K_short = $K_short is not below K = $(length(W_h))"))
    delta_D = abs(last(W_h) - W_h[K_short])
    tau_short = truncation_measure(W_h[1:K_short])
    return (; delta_D, tau_short, ratio = iszero(tau_short) ? nothing : delta_D / tau_short)
end

# --- Inputs ----------------------------------------------------------------------------

"""
    report_settings(config::AbstractDict) -> NamedTuple{(:inputs, :b_fp)}

The checked config: `[inputs]` (`c1`, `c2b`, the array-check run IDs; `design` and
`nodes`, tracked files relative to the repository; optional `results_root`, the root the
runs are read from when it is not the output root; optional `c2b_d`, the array-check run
ID of Option D) and `[criteria] b_fp_mol` (B_fp of
INV-6, mol, finite and ≥ 0). Refuses missing, unknown or invalid entries; requires the
top-level `seed` and checks `[execution]`.
"""
function report_settings(config::AbstractDict)
    unknown = setdiff(keys(config), TOP_ENTRIES)
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(sort!(collect(unknown)))"))
    CO2CaptureAdsorptionModels.config_seed(config)
    execution_settings(config)
    inputs = get(config, "inputs", nothing)
    inputs isa AbstractDict || throw(ArgumentError("config: no [inputs] table"))
    unknown = setdiff(keys(inputs), INPUT_ENTRIES, ("results_root", OPTION_D))
    isempty(unknown) || throw(ArgumentError("config [inputs]: unknown entries $(sort!(collect(unknown)))"))
    for key in [collect(INPUT_ENTRIES); [k for k in ("results_root", OPTION_D) if haskey(inputs, k)]]
        value = get(inputs, key, nothing)
        (value isa AbstractString && !isempty(value)) ||
            throw(ArgumentError("config [inputs] $key = $(repr(value)); a non-empty string is needed"))
    end
    criteria = get(config, "criteria", nothing)
    criteria isa AbstractDict || throw(ArgumentError("config: no [criteria] table"))
    Set(keys(criteria)) == Set(CRITERIA_ENTRIES) ||
        throw(ArgumentError("config [criteria]: entries $(sort!(collect(keys(criteria)))), not $(collect(CRITERIA_ENTRIES))"))
    b_fp = criteria["b_fp_mol"]
    (b_fp isa Real && isfinite(b_fp) && b_fp >= 0) ||
        throw(ArgumentError("config [criteria] b_fp_mol = $(repr(b_fp)) mol; a finite value ≥ 0 is needed"))
    return (; inputs, b_fp)
end

"""
    parse_stem(stem::AbstractString, array::AbstractString, plants::AbstractVector{<:AbstractString}) -> NamedTuple{(:plant, :node, :label)}

The parts of a config stem `om_<array>_[<plant>_]<node>_<label>` (tools/omega_configs.jl):
the plant ("nominal" or one of `plants`), the node and the run label (`SET_LABELS`).
Refuses any other stem, naming it.
"""
function parse_stem(stem::AbstractString, array::AbstractString, plants::AbstractVector{<:AbstractString})
    prefix = "om_$(array)_"
    startswith(stem, prefix) || throw(ArgumentError("stem $stem does not start with $prefix"))
    rest = stem[(length(prefix) + 1):end]
    plant = "nominal"
    for p in plants
        if startswith(rest, p * "_")
            plant, rest = p, rest[(length(p) + 2):end]
            break
        end
    end
    m = match(NODE_PATTERN, rest)
    (m === nothing || !(m.captures[2] in SET_LABELS)) && throw(ArgumentError("stem $stem: not an item 6 run label"))
    return (; plant, node = String(m.captures[1]), label = String(m.captures[2]))
end

"""
    expected_run(label::AbstractString) -> NamedTuple{(:kind, :lever, :sign, :floor, :code, :size)}

What the run label of a set says about its run: kind ("reference", "pulse" or "held"),
lever ("none", "t_ads" or "P_I"), sign of delta (0, 1 or −1), floor, and the stem code and
size of the change.
"""
function expected_run(label::AbstractString)
    floor = startswith(label, "floor_")
    core = floor ? label[7:end] : label
    core == "reference" && return (; kind = "reference", lever = "none", sign = 0, floor, code = "", size = "")
    kind, code, size, sign = split(core, '_')
    lever = only(l[2] for l in LEVERS if l[1] == code)
    return (; kind = String(kind), lever, sign = sign == "p" ? 1 : -1, floor, code = String(code), size = String(size))
end

"""
    read_cycles(run_id::AbstractString, path::AbstractString, record::AbstractDict, expected::NamedTuple) -> NamedTuple

The rows of a run's omega_cycles.csv (as text, for the bitwise checks) and its columns as
numbers, after checking: `warmup_cycles + K` complete rows, `cycle` 1, 2, …, `k` = cycle −
warmup_cycles, `warmup` = (k ≤ 0), `changed` as the run's kind implies, the warm-up rows at
the warm-up tolerance and the others at the cycle tolerance of `record` (the run's
omega.toml), every number finite, N_stream_CO2_mol = n_fed − n_evac − n_raff − n_bd and
dN_bed_CO2_mol = end − start bitwise. Refuses, naming the run, the column and the value.

Ref: [omega derivation, OD-3]; experiments/omega_pulse.jl `OMEGA_CYCLES_HEADER`
"""
function read_cycles(run_id::AbstractString, path::AbstractString, record::AbstractDict, expected::NamedTuple)
    rows = read_table(path; complete = true)
    K, warmup = record["K"], record["warmup_cycles"]
    length(rows) == warmup + K ||
        throw(ArgumentError("run $run_id: omega_cycles.csv has $(length(rows)) rows, not warmup_cycles + K = $warmup + $K"))
    numbers = Dict(column => Float64[] for column in NUMBER_COLUMNS)
    for (n, row) in enumerate(rows)
        k = n - warmup
        row["cycle"] == string(n) || throw(ArgumentError("run $run_id: row $n has cycle $(row["cycle"])"))
        row["k"] == string(k) || throw(ArgumentError("run $run_id: cycle $n has k = $(row["k"]), not $k"))
        row["warmup"] == string(k <= 0) || throw(ArgumentError("run $run_id: cycle $n has warmup = $(row["warmup"])"))
        changed = k >= 1 && (expected.kind == "held" || (expected.kind == "pulse" && k == 1))
        row["changed"] == string(changed) ||
            throw(ArgumentError("run $run_id: cycle k = $k has changed = $(row["changed"]), a $(expected.kind) run has $changed"))
        for column in NUMBER_COLUMNS
            value = tryparse(Float64, row[column])
            (value === nothing || !isfinite(value)) &&
                throw(ArgumentError("run $run_id: cycle k = $k has $column = $(repr(row[column])), not a finite number"))
            push!(numbers[column], value)
        end
        tolerance = k <= 0 ? record["warmup_nonlinear_tolerance"] : record["cycle_nonlinear_tolerance"]
        numbers["nonlinear_tolerance"][n] == tolerance ||
            throw(ArgumentError("run $run_id: cycle k = $k ran at nonlinear_tolerance $(row["nonlinear_tolerance"]), omega.toml says $tolerance"))
        N = stream_bed_change(
            numbers["n_fed_CO2_mol"][n], numbers["n_evac_CO2_mol"][n], numbers["n_raff_CO2_mol"][n], numbers["n_bd_CO2_mol"][n],
        )
        N === numbers["N_stream_CO2_mol"][n] ||
            throw(ArgumentError("run $run_id: cycle k = $k has N_stream_CO2_mol = $(row["N_stream_CO2_mol"]), not n_fed − n_evac − n_raff − n_bd = $N mol"))
        d = numbers["N_bed_CO2_end_mol"][n] - numbers["N_bed_CO2_start_mol"][n]
        d === numbers["dN_bed_CO2_mol"][n] ||
            throw(ArgumentError("run $run_id: cycle k = $k has dN_bed_CO2_mol = $(row["dN_bed_CO2_mol"]), not end − start = $d mol"))
    end
    cycles = (warmup + 1):(warmup + K)
    series = (;
        n_fed = numbers["n_fed_CO2_mol"][cycles], n_evac = numbers["n_evac_CO2_mol"][cycles],
        n_raff = numbers["n_raff_CO2_mol"][cycles], n_bd = numbers["n_bd_CO2_mol"][cycles],
        N = numbers["N_stream_CO2_mol"][cycles], dN_bed = numbers["dN_bed_CO2_mol"][cycles], O = numbers["O_CO2_mol"][cycles],
        B = numbers["bound_mol"][cycles],
    )
    return (; rows, numbers, series)
end

"""
    load_run(root::AbstractString, batch::NamedTuple, member::AbstractDict, array::AbstractString, plants::AbstractVector{<:AbstractString}) -> NamedTuple

One member of the array check `batch`: its stem (the member config's name), checked
provenance (`batch_run`; finished, label, commit; `dirty = false` and `on_origin_main =
true`), its omega.toml checked against the stem (kind, lever, sign of delta, floor;
`newton_converged = true`) and its cycles (`read_cycles`). Refuses, naming the run.
"""
function load_run(
        root::AbstractString, batch::NamedTuple, member::AbstractDict, array::AbstractString,
        plants::AbstractVector{<:AbstractString},
    )
    config = get(member, "config", nothing)
    config isa AbstractString || throw(ArgumentError("batch $(batch.id): member $(member["label"]) has no config"))
    stem = splitext(basename(config))[1]
    startswith(member["label"], stem * "-") ||
        throw(ArgumentError("batch $(batch.id): member $(member["label"]) is not a replicate of its config $stem"))
    parts = parse_stem(stem, array, plants)
    run = batch_run(root, batch, member["label"])
    for (key, value) in (("dirty", false), ("on_origin_main", true))
        get(run.provenance, key, nothing) === value ||
            throw(ArgumentError("run $(run.run_id): $key = $(repr(get(run.provenance, key, nothing))), a kept result needs $value"))
    end
    path = joinpath(run.directory, "omega.toml")
    isfile(path) || throw(ArgumentError("run $(run.run_id): no omega.toml"))
    record = TOML.parsefile(path)
    expected = expected_run(parts.label)
    get(record, "newton_converged", nothing) === true ||
        throw(ArgumentError("run $(run.run_id): newton_converged = $(repr(get(record, "newton_converged", nothing)))"))
    get(record, "kind", nothing) == expected.kind ||
        throw(ArgumentError("run $(run.run_id): kind $(repr(get(record, "kind", nothing))), the stem $stem says $(repr(expected.kind))"))
    get(record, "lever", nothing) == expected.lever ||
        throw(ArgumentError("run $(run.run_id): lever $(repr(get(record, "lever", nothing))), the stem $stem says $(repr(expected.lever))"))
    delta = get(record, "delta", nothing)
    (delta isa Real && isfinite(delta) && sign(delta) == expected.sign) ||
        throw(ArgumentError("run $(run.run_id): delta = $(repr(delta)), the stem $stem needs the sign $(expected.sign)"))
    get(record, "floor", nothing) === expected.floor ||
        throw(ArgumentError("run $(run.run_id): floor = $(repr(get(record, "floor", nothing))), the stem $stem says $(expected.floor)"))
    for key in ("K", "warmup_cycles")
        value = get(record, key, nothing)
        (value isa Integer && value >= (key == "K" ? 1 : 0)) || throw(ArgumentError("run $(run.run_id): $key = $(repr(value))"))
    end
    for key in ("y_feed", "flow_factor", "warmup_nonlinear_tolerance", "cycle_nonlinear_tolerance")
        value = get(record, key, nothing)
        (value isa Real && isfinite(value)) || throw(ArgumentError("run $(run.run_id): $key = $(repr(value))"))
    end
    cycles = read_cycles(run.run_id, joinpath(run.directory, "omega_cycles.csv"), record, expected)
    return (;
        array = String(array), parts.plant, parts.node, parts.label, stem, run.run_id, run.directory,
        member_label = member["label"], commit = run.provenance["commit"], record, expected, cycles.rows, cycles.numbers,
        cycles.series,
    )
end

"""
    group_sets(runs::AbstractVector) -> Dict{Tuple{String, String, String}, Dict{String, Any}}

The runs by set (array, plant, node), each a Dict from run label to run, refusing a set
without exactly the 20 labels of `SET_LABELS` or a label twice, naming the set.
"""
function group_sets(runs::AbstractVector)
    sets = Dict{Tuple{String, String, String}, Dict{String, Any}}()
    for run in runs
        set = get!(sets, (run.array, run.plant, run.node), Dict{String, Any}())
        haskey(set, run.label) && throw(ArgumentError("set $(run.array) $(run.plant) $(run.node): $(run.label) appears twice"))
        set[run.label] = run
    end
    for ((array, plant, node), set) in sets
        missing_labels = setdiff(SET_LABELS, keys(set))
        isempty(missing_labels) ||
            throw(ArgumentError("set $array $plant $node: missing $(join(sort!(collect(missing_labels)), ", "))"))
    end
    return sets
end

"""
    check_set(key::Tuple, set::AbstractDict) -> Int

Refuse, naming the set, a set whose runs differ in K, warmup_cycles, y_feed or flow_factor,
whose K is odd (`half_window`), whose sizes do not order (|δ| of the s runs of a lever equal,
of the l runs equal and larger), whose held run's δ differs from its pulse's, whose floor
pulse's δ differs from the large + pulse's, or whose changed rows' decision is not the
reference's plus δ on the lever and the reference's on the other, bitwise. Returns K.
"""
function check_set(key::Tuple, set::AbstractDict)
    name = join(key, " ")
    reference = set["reference"]
    for field in ("K", "warmup_cycles", "y_feed", "flow_factor")
        found = unique(run.record[field] for run in values(set))
        length(found) == 1 || throw(ArgumentError("set $name: $field values $(found) differ within the set"))
    end
    K = reference.record["K"]
    (K >= 2 && iseven(K)) || throw(ArgumentError("set $name: K = $K is odd or below 2: K/2 must be a cycle index (omega derivation, Sec. 17.3)"))
    for (code, lever, _, column) in LEVERS
        small = unique(abs(set["$(kind)_$(code)_s_$(s)"].record["delta"]) for kind in ("pulse", "held") for s in ("p", "m"))
        large = unique(abs(set["$(kind)_$(code)_l_$(s)"].record["delta"]) for kind in ("pulse", "held") for s in ("p", "m"))
        (length(small) == 1 && length(large) == 1 && only(small) < only(large)) ||
            throw(ArgumentError("set $name: |delta| of the $lever sizes s $(small) and l $(large) do not give one size each, s below l"))
        floor_delta = set["floor_pulse_$(code)_l_p"].record["delta"]
        floor_delta === set["pulse_$(code)_l_p"].record["delta"] ||
            throw(ArgumentError("set $name: the floor pulse of $lever has delta = $floor_delta, the large + pulse $(set["pulse_$(code)_l_p"].record["delta"])"))
    end
    for case in CASE_LABELS
        held, pulse = set["held_" * case], set["pulse_" * case]
        held.record["delta"] === pulse.record["delta"] ||
            throw(ArgumentError("set $name: held_$case has delta = $(held.record["delta"]), pulse_$case $(pulse.record["delta"])"))
    end
    for run in values(set)
        lever_column = run.expected.lever == "none" ? "" : only(l[4] for l in LEVERS if l[2] == run.expected.lever)
        for (n, row) in enumerate(run.rows)
            for (_, _, unit, column) in LEVERS
                base = reference.numbers[column][n]
                expected = row["changed"] == "true" && column == lever_column ? base + run.record["delta"] : base
                run.numbers[column][n] === expected || throw(
                    ArgumentError("run $(run.run_id): cycle k = $(row["k"]) has $column = $(row[column]) $unit, the reference with the run's change gives $expected $unit"),
                )
            end
        end
    end
    return K
end

# --- Per set ---------------------------------------------------------------------------

"""
    run_balance(run::NamedTuple, b_fp::Real) -> NamedTuple{(:cycles, :valid, :failed, :max_ratio)}

C4 (`balance_within`) on every cycle of `run`, warm-up included: the per-cycle results,
whether all hold, the number that fail and the largest difference/margin (`nothing` if a
margin is 0).

Ref: [omega derivation, OD-5]
"""
function run_balance(run::NamedTuple, b_fp::Real)
    x = run.numbers
    cycles = [
        balance_within(
            x["N_stream_CO2_mol"][n], x["dN_bed_CO2_mol"][n], x["n_fed_CO2_mol"][n], x["bound_mol"][n], b_fp, x["O_CO2_mol"][n],
        ) for n in eachindex(run.rows)
    ]
    ratios = [c.difference / c.margin for c in cycles]
    failed = count(c -> !c.within, cycles)
    return (; cycles, valid = failed == 0, failed, max_ratio = all(c -> c.margin > 0, cycles) ? maximum(ratios) : nothing)
end

"""
    set_analysis(key::Tuple, set::AbstractDict, b_fp::Real; balance_runs::AbstractDict = set) -> NamedTuple

A checked 20-run set (`check_set`): C4 of each run (on every cycle of its namesake in
`balance_runs`, the set itself unless Option D passes the untruncated runs), the OA9 bitwise checks (warm-up rows
equal across the set, cycle-1 start and Newton start hashes equal, held and pulse rows of
cycle 1 equal per case; reported, not refused), the floors of each lever (OD-16) with C4 of
the three runs they come from, each case (`case_estimates`; admission as `admission` reads
OD-43) and the node summary (`node_summary`), with the reference's δ_css over k = 1..K (OA3).

Ref: [omega derivation, OD-5, OD-16, OA9, OA3; Sec. 17.3]
"""
function set_analysis(key::Tuple, set::AbstractDict, b_fp::Real; balance_runs::AbstractDict = set)
    K = check_set(key, set)
    reference = set["reference"]
    warmup = reference.record["warmup_cycles"]
    balance = Dict(label => run_balance(balance_runs[label], b_fp) for label in keys(set))
    warmup_equal = all(run.rows[1:warmup] == reference.rows[1:warmup] for run in values(set))
    cycle1_hash_equal = length(unique(run.record["cycle1_start_state_sha256"] for run in values(set))) == 1
    newton_hash_equal = length(unique(run.record["newton_start_state_sha256"] for run in values(set))) == 1
    floors = Dict{String, Any}()
    for (code, lever, unit, _) in LEVERS
        pulse, floor_pulse, floor_reference = set["pulse_$(code)_l_p"], set["floor_pulse_$(code)_l_p"], set["floor_reference"]
        r_T = netted_capture(pulse.series.n_evac, pulse.series.n_fed, reference.series.n_evac, reference.series.n_fed)
        r_floor = netted_capture(floor_pulse.series.n_evac, floor_pulse.series.n_fed, floor_reference.series.n_evac, floor_reference.series.n_fed)
        f = solver_floors(
            r_T, r_floor, extra_bed_CO2(pulse.series.N[1], reference.series.N[1]),
            extra_bed_CO2(floor_pulse.series.N[1], floor_reference.series.N[1]),
        )
        runs_c4_valid = all(balance[label].valid for label in ("pulse_$(code)_l_p", "floor_pulse_$(code)_l_p", "floor_reference"))
        floors[code] = merge(f, (; pulse, floor_pulse, floor_reference, lever, unit, runs_c4_valid))
    end
    cases = Dict{String, Any}()
    for (code, size, s) in CASES
        label = "$(code)_$(size)_$(s)"
        pulse, held = set["pulse_" * label], set["held_" * label]
        c4_valid = balance["held_" * label].valid && balance["reference"].valid
        floor_c4_valid = floors[code].runs_c4_valid
        c = case_estimates(pulse.series, held.series, reference.series, floors[code], b_fp; c4_valid, floor_c4_valid)
        cycle1_equal = held.rows[warmup + 1] == pulse.rows[warmup + 1]
        pulse_c4_valid = balance["pulse_" * label].valid
        cases[label] = merge(c, (; code, size, sign = s, pulse, held, c4_valid, floor_c4_valid, pulse_c4_valid, cycle1_equal))
    end
    summary = node_summary([cases[label] for label in CASE_LABELS])
    dN_ref = reference.series.dN_bed
    return (;
        key, K, set, reference, balance, warmup_equal, cycle1_hash_equal, newton_hash_equal,
        held_pulse_cycle1_equal = all(c.cycle1_equal for c in values(cases)), floors, cases, summary,
        delta_css_1 = abs(dN_ref[1]), delta_css_max = maximum(abs, dN_ref),
        y_feed = reference.record["y_feed"], flow_factor = reference.record["flow_factor"],
    )
end

# --- Option D (Sec. 17.4) ---------------------------------------------------------------

"""
    truncated_run(run::NamedTuple, K_short::Integer) -> NamedTuple

The run `run` (`load_run`) as read up to cycle k = `K_short`: its warm-up rows and cycles
1..K_short of `rows`, `numbers` and `series`, and `record` with `K` = K_short. Everything
else is the run's. `ArgumentError` unless 1 ≤ K_short ≤ the run's K.
"""
function truncated_run(run::NamedTuple, K_short::Integer)
    1 <= K_short <= run.record["K"] ||
        throw(ArgumentError("run $(run.run_id): K_short = $K_short is not within 1..K = $(run.record["K"])"))
    n = run.record["warmup_cycles"] + K_short
    record = merge(run.record, Dict{String, Any}("K" => K_short))
    numbers = Dict(column => values[1:n] for (column, values) in run.numbers)
    series = map(values -> values[1:K_short], run.series)
    return merge(run, (; record, rows = run.rows[1:n], numbers, series))
end

"""
    option_d_set(key::Tuple, set::AbstractDict, b_fp::Real, K_short::Integer) -> NamedTuple{(:analysis, :K, :set, :full)}

Option D on one 20-run set of K cycles (`check_set`), K above `K_short`: `analysis`, the
Sec. 17.3 analysis (`set_analysis`) of the set truncated to cycles 1..K_short
(`truncated_run`), so that w_K, τ_c, the slow mode, ω_n and C2 are taken at K_short and the
floors φ_r, φ_N (OD-16) over k ≤ K_short; and `full`, per case over the K cycles, r of the
pulse and held runs (OD-6), W_h and W_p (OD-37) and `option_d_truncation` (OD-47), each
`nothing` where ΔN_1 = 0; `set` is the untruncated set.

C4 (OD-5) is taken on every cycle of the untruncated runs: a run that fails it anywhere is
invalid, so it is not admitted at K_short either (a reading of OD-5 with OD-43; the
alternative, C4 on the cycles to K_short only, would admit a run that OD-5 calls invalid).

Ref: [omega derivation, Sec. 17.4; OD-5, OD-16, OD-37, OD-43, OD-47]
"""
function option_d_set(key::Tuple, set::AbstractDict, b_fp::Real, K_short::Integer)
    K = check_set(key, set)
    K_short < K || throw(ArgumentError("set $(join(key, " ")): K = $K is not above K_short = $K_short"))
    short = Dict(label => truncated_run(run, K_short) for (label, run) in set)
    analysis = set_analysis(key, short, b_fp; balance_runs = set)
    reference = set["reference"].series
    full = Dict{String, Any}()
    for label in CASE_LABELS
        pulse, held = set["pulse_" * label].series, set["held_" * label].series
        r_pulse = netted_capture(pulse.n_evac, pulse.n_fed, reference.n_evac, reference.n_fed)
        r_held = netted_capture(held.n_evac, held.n_fed, reference.n_evac, reference.n_fed)
        delta_N1 = analysis.cases[label].delta_N1
        W_h = iszero(delta_N1) ? nothing : held_partial(r_held, delta_N1)
        W_p = iszero(delta_N1) ? nothing : pulse_partial(r_pulse, delta_N1)
        truncation = W_h === nothing ? nothing : option_d_truncation(W_h, K_short)
        full[label] = (; r_pulse, r_held, W_h, W_p, truncation)
    end
    return (; analysis, K, set, full)
end

"""
    option_d_difference(omega_D::Union{Nothing, Real}, omega::Union{Nothing, Real}) -> Union{Nothing, Real}

ω_n^D − ω_n (1), `nothing` where either node has no admitted case. Reported with no
criterion (Sec. 17.4).

Ref: [omega derivation, Sec. 17.4]
"""
option_d_difference(omega_D::Union{Nothing, Real}, omega::Union{Nothing, Real}) =
    (omega_D === nothing || omega === nothing) ? nothing : omega_D - omega

# --- Outputs ---------------------------------------------------------------------------

"""
    omega_text(record::AbstractDict) -> String

omega.toml: `OMEGA_HEADER` and `record` with its keys in the order of plan Sec. 10.
"""
function omega_text(record::AbstractDict)
    order = k -> something(findfirst(==(k), OMEGA_KEY_ORDER), length(OMEGA_KEY_ORDER) + 1)
    return OMEGA_HEADER * sprint(io -> TOML.print(io, record; sorted = true, by = order))
end

"""
    run_row(run::NamedTuple, balance::NamedTuple) -> Vector{Any}

The runs.csv row of `run` (`load_run`) with its C4 result `balance` (`run_balance`).
"""
function run_row(run::NamedTuple, balance::NamedTuple)
    r = run
    case = r.expected.kind == "reference" ? "" : "$(r.expected.code)_$(r.expected.size)_$(r.expected.sign == 1 ? "p" : "m")"
    return Any[
        r.run_id, r.member_label, r.array, r.plant, r.node, case, r.record["kind"], r.record["lever"], r.record["delta"],
        r.record["delta_unit"], r.record["floor"], r.record["cycle_nonlinear_tolerance"], r.record["K"],
        r.record["warmup_cycles"], r.record["y_feed"], r.record["flow_factor"], r.commit, balance.valid, balance.failed,
        balance.max_ratio,
    ]
end

"""
    floor_row(a::NamedTuple, code::AbstractString) -> Vector{Any}

The floors.csv row of the lever `code` of the set analysis `a` (`set_analysis`).
"""
function floor_row(a::NamedTuple, code::AbstractString)
    f = a.floors[code]
    return Any[
        a.key..., f.lever, f.pulse.run_id, a.reference.run_id, f.floor_pulse.run_id, f.floor_reference.run_id,
        f.pulse.record["delta"], f.unit, f.phi_r, f.k_phi_r, f.phi_N, f.runs_c4_valid,
    ]
end

"""
    case_row(a::NamedTuple, label::AbstractString) -> Vector{Any}

The cases.csv row of the case `label` of the set analysis `a` (`set_analysis`).
"""
function case_row(a::NamedTuple, label::AbstractString)
    c = a.cases[label]
    return Any[
        a.key..., label, a.floors[c.code].lever, c.size, c.sign, c.held.record["delta"], c.held.record["delta_unit"],
        c.pulse.run_id, c.held.run_id, a.reference.run_id, c.delta_n_fed_1, c.r_1, c.delta_N1, c.delta_N1_pulse,
        c.delta_N1_pulse_equal, c.delta_N1_inventory, c.g_c, c.B_dN, c.g_c_within_B_dN, c.phi_r, c.phi_N, c.usable,
        c.w_K, c.W_p_K, c.tau_c, c.q_hat, q_max(a.K), c.settled, c.slow_label, c.c4_valid, c.pulse_c4_valid,
        c.floor_c4_valid, c.admitted, join(c.reasons, "; "), c.u_c,
        c.u_c_prime, c.D_K, c.U_K, c.c2_agree, c.cycle1_equal, c.beta_1_ref, c.delta_css, c.e_beta_ratio,
        c.e_beta_bound_per_omega,
    ]
end

"""
    sequence_rows(key::Tuple, label::AbstractString, reference::NamedTuple, sequences::NamedTuple) -> Vector{Vector{Any}}

The sequences.csv rows k = 1..length(sequences.r_held) of the case `label` of the set `key`:
Re^ref from the reference's `series`, and `r_pulse`, `r_held`, `W_h`, `W_p` of `sequences`
(the last two `nothing` where ΔN_1 = 0).
"""
function sequence_rows(key::Tuple, label::AbstractString, reference::NamedTuple, sequences::NamedTuple)
    (; r_pulse, r_held, W_h, W_p) = sequences
    return [
        Any[
            key..., label, k, reference.n_evac[k] / reference.n_fed[k], r_pulse[k], r_held[k],
            W_h === nothing ? nothing : W_h[k], W_p === nothing ? nothing : W_p[k],
        ] for k in eachindex(r_held)
    ]
end

"""
    node_row(a::NamedTuple) -> Vector{Any}

The nodes.csv row of the set analysis `a` (`set_analysis`).
"""
function node_row(a::NamedTuple)
    s = a.summary
    return Any[
        a.key..., a.y_feed, a.flow_factor, s.admitted_count, length(CASE_LABELS) - s.admitted_count, s.omega_n,
        s.u_omega_n, s.t_n, s.u_omega_n_prime, s.u_n_prime, s.w_K_range, a.delta_css_1, a.delta_css_max,
        count(b -> b.valid, values(a.balance)), a.warmup_equal, a.cycle1_hash_equal, a.newton_hash_equal,
        a.held_pulse_cycle1_equal,
    ]
end

"""
    oa9_failures(analyses::AbstractVector) -> Vector{String}

Per set analysis whose OA9 bitwise checks do not all hold, "<set>: <the failed checks>".

Ref: [omega derivation, OA9]
"""
oa9_failures(analyses::AbstractVector) = [
    join(a.key, " ") * ": " * join([name for (name, ok) in (("warm-up", a.warmup_equal), ("cycle-1 hash", a.cycle1_hash_equal), ("Newton hash", a.newton_hash_equal), ("held/pulse cycle 1", a.held_pulse_cycle1_equal)) if !ok], ", ")
        for a in analyses if !(a.warmup_equal && a.cycle1_hash_equal && a.newton_hash_equal && a.held_pulse_cycle1_equal)
]

"""
    run_file_records(root::AbstractString, files::AbstractVector{<:AbstractString}) -> Vector{Dict{String, Any}}

`path` (relative to the results root `root`) and `sha256` of each run-directory file read.
"""
run_file_records(root::AbstractString, files::AbstractVector{<:AbstractString}) =
    [Dict{String, Any}("path" => relpath(file, root), "sha256" => file_sha256(file)) for file in files]

"""
    c2b_common(c2b::AbstractVector, field::AbstractString) -> Any

The one value of the omega.toml entry `field` of the references of the C2b set analyses
`c2b` (`set_analysis`). Refuses, naming each value and the sets that have it, if they
differ: Option D reads one K_short and one warm-up of C2b (Sec. 17.4).

Ref: [omega derivation, Sec. 17.4]
"""
function c2b_common(c2b::AbstractVector, field::AbstractString)
    by_value = Dict{Any, Vector{String}}()
    for a in sort(c2b; by = a -> a.key)
        push!(get!(by_value, a.reference.record[field], String[]), join(a.key, " "))
    end
    length(by_value) == 1 && return only(keys(by_value))
    groups = ["$field = $value at $(join(sets, ", "))" for (value, sets) in sort!(collect(by_value); by = first)]
    throw(ArgumentError("the C2b sets differ in $field, which Option D needs to be one value (omega derivation, Sec. 17.4): $(join(groups, "; "))"))
end

"""
    option_d_mismatches(set::AbstractDict, c2b_set::AbstractDict) -> Vector{String}

Per run label of the D set `set` and each of `OPTION_D_MATCH_FIELDS` (y_feed, flow_factor,
delta, the warm-up and cycle nonlinear tolerances) on which its omega.toml differs from that
of the same label in the C2b set `c2b_set` at the same node, "<label> <field> = <D's
value>, C2b <C2b's value>" (delta with its unit). Empty if they all agree: D's configs
differ from C2b's only in `[run]` (Sec. 17.4).

Ref: [omega derivation, Sec. 17.4]
"""
function option_d_mismatches(set::AbstractDict, c2b_set::AbstractDict)
    found = String[]
    for label in SET_LABELS, field in OPTION_D_MATCH_FIELDS
        d, c = set[label].record, c2b_set[label].record
        isequal(d[field], c[field]) && continue
        unit = field == "delta" && !isempty(d["delta_unit"]) ? " $(d["delta_unit"])" : ""
        c_unit = field == "delta" && !isempty(c["delta_unit"]) ? " $(c["delta_unit"])" : ""
        push!(found, "$label $field = $(d[field])$unit, C2b $(c[field])$c_unit")
    end
    return found
end

"""
    option_d_inputs(root::AbstractString, batch_id::AbstractString, analyses::AbstractDict, node_names::AbstractVector{<:AbstractString}, plants::AbstractVector{<:AbstractString}, b_fp::Real) -> NamedTuple{(:batch, :runs, :sets, :K_short)}

Option D's runs, read and checked: every member of the array check `batch_id` under `root`
(`load_run`, array "c2b_d"), one 20-run set at each of `node_names` on the nominal plant
(`group_sets`), K_short and the warm-up the one K and warmup_cycles of the C2b sets in
`analyses` (`c2b_common`), each D set equal to the C2b set at its node in y_feed,
flow_factor, every run's delta and both nonlinear tolerances (`option_d_mismatches`), with
warmup_cycles equal to the C2b sets' warmup_cycles + K_short (Sec. 17.4: D's reference
starts where the present C2b's ends) and K above K_short, and each set's `option_d_set`.
Refuses, naming the set, the field and the values.

Ref: [omega derivation, Sec. 17.4]
"""
function option_d_inputs(
        root::AbstractString, batch_id::AbstractString, analyses::AbstractDict, node_names::AbstractVector{<:AbstractString},
        plants::AbstractVector{<:AbstractString}, b_fp::Real,
    )
    c2b = [a for a in values(analyses) if a.key[1] == "c2b"]
    K_short = c2b_common(c2b, "K")
    warmup_c2b = c2b_common(c2b, "warmup_cycles")
    batch = load_batch(root, batch_id)
    runs = [load_run(root, batch, member, OPTION_D, plants) for member in batch.members]
    sets = group_sets(runs)
    expected = Set([(OPTION_D, "nominal", n) for n in node_names])
    Set(keys(sets)) == expected || throw(
        ArgumentError(
            "the sets of the batch $batch_id differ from nodes.toml: unexpected $(sort!(join.(collect(setdiff(keys(sets), expected)), " "))), missing $(sort!(join.(collect(setdiff(expected, keys(sets))), " ")))",
        ),
    )
    mismatches = String[]
    for key in sort!(collect(keys(sets)))
        found = option_d_mismatches(sets[key], analyses[("c2b", "nominal", key[3])].set)
        isempty(found) || push!(mismatches, "set $(join(key, " ")) against c2b nominal $(key[3]): $(join(found, "; "))")
    end
    isempty(mismatches) || throw(
        ArgumentError(
            "Option D's configs must differ from C2b's only in [run] (omega derivation, Sec. 17.4): $(join(mismatches, " | "))",
        ),
    )
    for (key, set) in sets
        warmup = set["reference"].record["warmup_cycles"]
        warmup == warmup_c2b + K_short || throw(
            ArgumentError(
                "set $(join(key, " ")): warmup_cycles = $warmup, Option D needs C2b's warmup_cycles + K = $warmup_c2b + $K_short = $(warmup_c2b + K_short) (omega derivation, Sec. 17.4)",
            ),
        )
    end
    results = Dict(key => option_d_set(key, sets[key], b_fp, K_short) for key in sort!(collect(keys(sets))))
    return (; batch, runs, sets = results, K_short)
end

"""
    option_d_criteria(d::NamedTuple, compared::Integer) -> Vector{Vector{Any}}

The criteria rows of Option D (`option_d_inputs`), all reported with no criterion except
D's own C4 and OA9: admission at K_short (OD-43), C4 on every cycle of every D run (OD-5),
the OA9 bitwise checks, C2 at K_short (OD-44), the reference drift over k = 1..K_short (OA3),
the number of nodes whose ω_n^D is compared with C1's and C2b's (`compared`), and the
cases with a ratio Δ_c^D/τ_c(K_short) (OD-47), admitted or not since OD-47 is per case, with
its smallest, median and largest value.

Ref: [omega derivation, Sec. 17.4; OD-5, OD-43, OD-44, OD-47, OA3, OA9]
"""
function option_d_criteria(d::NamedTuple, compared::Integer)
    ordered = [d.sets[key] for key in sort!(collect(keys(d.sets)))]
    analyses = [s.analysis for s in ordered]
    cases = [c for a in analyses for c in values(a.cases)]
    reasons = Dict(r => count(c -> r in c.reasons, cases) for r in EXCLUSION_REASONS)
    invalid = [a.set[label].run_id for a in analyses for label in SET_LABELS if !a.balance[label].valid]
    oa9 = oa9_failures(analyses)
    ratios = [t.ratio for s in ordered for f in values(s.full) for t in (f.truncation,) if t !== nothing && t.ratio !== nothing]
    admitted = [c for c in cases if c.admitted]
    return [
        Any[
            "D admitted (OD-43) at K = $(d.K_short)", "reported", length(admitted), length(cases),
            "excluded by reason (a case may have several): " * join(["$r $(reasons[r])" for r in EXCLUSION_REASONS], "; "),
        ],
        Any[
            "D C4 balance (OD-5)", isempty(invalid) ? "holds" : "invalid runs", length(invalid), length(d.runs),
            isempty(invalid) ? "every cycle of every run, warm-up and cycles beyond K_short included" : "invalid: $(join(invalid, ", "))",
        ],
        Any[
            "D OA9 bitwise", isempty(oa9) ? "holds" : "fails", length(oa9), length(analyses),
            isempty(oa9) ? "warm-up rows, cycle-1 and Newton start hashes, held and pulse cycle 1, in every set" : join(oa9, "; "),
        ],
        Any[
            "D C2 at K = $(d.K_short) (OD-44)", "reported", count(c -> c.c2_agree, admitted), length(admitted),
            "agree among admitted cases; among all cases $(count(c -> c.c2_agree, cases))/$(length(cases))",
        ],
        Any[
            "D OA3 reference drift (OD-15)", "reported", maximum(a.delta_css_max for a in analyses), nothing,
            "largest |dN_bed| of a D reference over k = 1..K_short (mol); no criterion",
        ],
        Any[
            "D omega_n against C1 and C2b", "reported", compared, length(analyses),
            "nodes with omega_n^D and both C1's and C2b's omega_n (value); differences in option_d_comparison.csv; no criterion",
        ],
        Any[
            "Option D truncation (OD-47)", "reported", length(ratios), length(cases),
            isempty(ratios) ? "no case with a ratio" :
                "ratio delta_D/tau_c(K_short) over every case with a ratio, admitted or not, as OD-47 is per case (value): min $(minimum(ratios)), median $(median_value(ratios)), max $(maximum(ratios)); no criterion",
        ],
    ]
end

"""
    write_option_d(run::Any, d::NamedTuple, analyses::AbstractDict, node_names::AbstractVector{<:AbstractString}, b_fp::Real) -> Nothing

Write Option D's outputs (`option_d_inputs` result `d`) into the report run `run`: the D
runs as read, with C4 over all their cycles (option_d_runs.csv), the floors, cases and nodes at
K_short in the formats of floors.csv, cases.csv and nodes.csv, the sequences over all K
cycles, Δ_c^D and τ_c(K_short) per case (OD-47), the comparison of ω_n^D with C1's and C2b's
ω_n per node (differences, no criterion) and the criteria.

Ref: [omega derivation, Sec. 17.4; OD-47]
"""
function write_option_d(run::Any, d::NamedTuple, analyses::AbstractDict, node_names::AbstractVector{<:AbstractString}, b_fp::Real)
    ordered = [d.sets[key] for key in sort!(collect(keys(d.sets)))]
    runs_rows = [run_row(s.set[label], s.analysis.balance[label]) for s in ordered for label in SET_LABELS]
    write_output(run, "option_d_runs.csv", csv_text(RUNS_HEADER, runs_rows))
    write_output(run, "option_d_floors.csv", csv_text(FLOORS_HEADER, [floor_row(s.analysis, code) for s in ordered for (code, _, _, _) in LEVERS]))
    write_output(run, "option_d_cases.csv", csv_text(CASES_HEADER, [case_row(s.analysis, label) for s in ordered for label in CASE_LABELS]))
    sequences = [
        row for s in ordered for label in CASE_LABELS
            for row in sequence_rows(s.analysis.key, label, s.set["reference"].series, s.full[label])
    ]
    write_output(run, "option_d_sequences.csv", csv_text(SEQUENCES_HEADER, sequences))
    write_output(run, "option_d_nodes.csv", csv_text(NODES_HEADER, [node_row(s.analysis) for s in ordered]))
    truncation_rows = Vector{Any}[]
    for s in ordered, label in CASE_LABELS
        c, t = s.analysis.cases[label], s.full[label].truncation
        push!(
            truncation_rows, Any[
                s.analysis.key..., label, s.analysis.floors[c.code].lever, c.admitted, c.delta_N1, d.K_short, s.K,
                t === nothing ? nothing : s.full[label].W_h[d.K_short], t === nothing ? nothing : last(s.full[label].W_h),
                t === nothing ? nothing : t.delta_D, t === nothing ? nothing : t.tau_short, t === nothing ? nothing : t.ratio,
            ],
        )
    end
    write_output(run, "option_d_truncation.csv", csv_text(OPTION_D_TRUNCATION_HEADER, truncation_rows))
    comparison_rows = Vector{Any}[]
    for n in node_names
        D, c1, c2b = d.sets[(OPTION_D, "nominal", n)].analysis, analyses[("c1", "nominal", n)], analyses[("c2b", "nominal", n)]
        push!(
            comparison_rows, Any[
                n, D.y_feed, D.flow_factor, D.summary.admitted_count, D.summary.omega_n, D.summary.u_omega_n_prime,
                c1.summary.omega_n, c1.summary.u_omega_n_prime, c2b.summary.omega_n, c2b.summary.u_omega_n_prime,
                option_d_difference(D.summary.omega_n, c1.summary.omega_n), option_d_difference(D.summary.omega_n, c2b.summary.omega_n),
            ],
        )
    end
    write_output(run, "option_d_comparison.csv", csv_text(OPTION_D_COMPARISON_HEADER, comparison_rows))
    compared = count(row -> row[11] !== nothing && row[12] !== nothing, comparison_rows)
    write_output(run, "option_d_criteria.csv", csv_text(CRITERIA_HEADER, option_d_criteria(d, compared)))
    return nothing
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Write the report of the config at `config_path` (`report_settings`) into a new run
directory under `root` and return it, reading the runs from `root`, or from `[inputs]
results_root` when the config names one. Every input is read and checked before the run
directory is made, so that an input error leaves none.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = report_settings(config)
    apply_execution(config)
    inputs, b_fp = settings.inputs, settings.b_fp
    tracked = Dict(name => tracked_file(repository, inputs[name]) for name in TRACKED_INPUTS)
    runs_root = haskey(inputs, "results_root") ?
        (isabspath(inputs["results_root"]) ? inputs["results_root"] : joinpath(repository, inputs["results_root"])) : root
    design = TOML.parsefile(tracked["design"])
    plants = String.(design["omega"]["check_plants"])
    nodes = TOML.parsefile(tracked["nodes"])["nodes"]
    node_names = [String(n["name"]) for n in nodes]
    nominal_node = only(String(n["name"]) for n in nodes if n["nominal"] === true)

    # Runs, from the array checks' members.
    batches = Dict(array => load_batch(runs_root, inputs[array]) for array in ARRAYS)
    runs = [load_run(runs_root, batches[array], member, array, plants) for array in ARRAYS for member in batches[array].members]
    sets = group_sets(runs)
    expected_sets = Set(
        [
            [("c1", "nominal", n) for n in node_names]; [("c1", p, nominal_node) for p in plants];
            [("c2b", "nominal", n) for n in node_names]
        ],
    )
    found = Set(keys(sets))
    found == expected_sets || throw(
        ArgumentError(
            "the sets of the batches differ from nodes.toml and the check plants: unexpected $(sort!(join.(collect(setdiff(found, expected_sets)), " "))), missing $(sort!(join.(collect(setdiff(expected_sets, found)), " ")))",
        ),
    )
    analyses = Dict(key => set_analysis(key, sets[key], b_fp) for key in sort!(collect(keys(sets))))
    # Option D (Sec. 17.4), read and checked only when the config names its array check.
    option_d = haskey(inputs, OPTION_D) ? option_d_inputs(runs_root, inputs[OPTION_D], analyses, node_names, plants, b_fp) : nothing
    official = [analyses[("c1", "nominal", n)] for n in node_names]

    # Rule 6b over the usable nodes S (OD-45) and the node box over all item 6 nodes.
    # Typed so that an empty S (no usable node) still gives numeric vectors; the values are
    # the Float64 numbers read from the runs.
    S = [a for a in official if a.summary.admitted_count > 0]
    omega_S = Float64[a.summary.omega_n for a in S]
    rule = rule_6b(
        String[a.key[3] for a in S], Float64[a.y_feed for a in S], Float64[a.flow_factor for a in S], omega_S,
        Float64[a.summary.u_omega_n_prime for a in S],
    )
    box = node_box([a.y_feed for a in official], [a.flow_factor for a in official])
    across = spread(omega_S)

    # Check 6c (OD-46): (i) C2b against C1 at every node; (ii) the check plants at the nominal node.
    pairs = [
        [("N30", n, analyses[("c1", "nominal", n)], analyses[("c2b", "nominal", n)]) for n in node_names];
        [(p, nominal_node, analyses[("c1", "nominal", nominal_node)], analyses[("c1", p, nominal_node)]) for p in plants]
    ]
    checks = [
        (model, node, a, b, check_6c(a.summary.omega_n, a.summary.u_omega_n_prime, b.summary.omega_n, b.summary.u_omega_n_prime))
            for (model, node, a, b) in pairs
    ]
    consistent = check_6c_summary([c[5].status for c in checks])

    files_read = vcat(
        [joinpath(runs_root, inputs[array], "batch.toml") for array in ARRAYS],
        [joinpath(run.directory, f) for run in runs for f in ("provenance.toml", "omega.toml", "omega_cycles.csv")],
    )
    if option_d !== nothing
        append!(files_read, [joinpath(runs_root, inputs[OPTION_D], "batch.toml")])
        append!(files_read, [joinpath(run.directory, f) for run in option_d.runs for f in ("provenance.toml", "omega.toml", "omega_cycles.csv")])
    end
    run_files = run_file_records(runs_root, files_read)

    # Every input read and checked: the run directory.
    run = start_run(
        "omega_report", config_path; root, repository,
        purpose = "report of item 6, the derivation of omega (Sec. 17, Option A$(option_d === nothing ? "" : ", with the Option D analysis of Sec. 17.4")); reads finished runs, not a model run",
    )
    entries = Dict{String, Any}(
        "results_root" => abspath(runs_root), "source_batches" => [inputs[array] for array in ARRAYS], "b_fp_mol" => b_fp,
        "K" => Dict(array => unique(a.K for a in values(analyses) if a.key[1] == array) for array in ARRAYS),
        "runs" => length(runs), "run_files" => run_files,
    )
    if option_d !== nothing
        entries["option_d_batch"] = inputs[OPTION_D]
        entries["option_d_K"] = unique(s.K for s in values(option_d.sets))
        entries["option_d_K_short"] = option_d.K_short
        entries["option_d_runs"] = length(option_d.runs)
    end
    write_output(run, "inputs.toml", inputs_text(repository, [inputs[name] for name in TRACKED_INPUTS]; entries))

    ordered = [analyses[key] for key in sort!(collect(keys(analyses)))]
    runs_rows = Vector{Any}[]
    balance_rows = Vector{Any}[]
    for a in ordered, label in SET_LABELS
        r, b = a.set[label], a.balance[label]
        push!(runs_rows, run_row(r, b))
        for (n, c) in enumerate(b.cycles)
            x = r.numbers
            push!(
                balance_rows, Any[
                    r.run_id, n, r.rows[n]["k"], x["N_stream_CO2_mol"][n] / x["n_fed_CO2_mol"][n],
                    x["dN_bed_CO2_mol"][n] / x["n_fed_CO2_mol"][n], c.difference, c.margin, c.within,
                ],
            )
        end
    end
    write_output(run, "runs.csv", csv_text(RUNS_HEADER, runs_rows))
    write_output(run, "balance.csv", csv_text(BALANCE_HEADER, balance_rows))

    floors_rows = [floor_row(a, code) for a in ordered for (code, _, _, _) in LEVERS]
    write_output(run, "floors.csv", csv_text(FLOORS_HEADER, floors_rows))

    case_rows = [case_row(a, label) for a in ordered for label in CASE_LABELS]
    sequences = [
        row for a in ordered for label in CASE_LABELS
            for row in sequence_rows(a.key, label, a.reference.series, a.cases[label])
    ]
    write_output(run, "cases.csv", csv_text(CASES_HEADER, case_rows))
    write_output(run, "sequences.csv", csv_text(SEQUENCES_HEADER, sequences))
    write_output(run, "nodes.csv", csv_text(NODES_HEADER, [node_row(a) for a in ordered]))

    rule_rows = Vector{Any}[]
    for (n, a) in enumerate(S)
        s = a.summary
        push!(
            rule_rows, Any[
                a.key[3], a.y_feed, a.flow_factor, s.omega_n, s.u_omega_n, s.t_n, s.u_omega_n_prime,
                rule.loo === nothing ? nothing : rule.loo.constant[n], rule.loo === nothing ? nothing : rule.loo.linear[n],
                rule.loo === nothing ? nothing : rule.loo.linear[n] === nothing,
            ],
        )
    end
    write_output(run, "rule_6b.csv", csv_text(RULE_6B_HEADER, rule_rows))

    check_rows = [
        Any[
            model, node, a.summary.omega_n, a.summary.u_omega_n_prime, b.summary.omega_n, b.summary.u_omega_n_prime,
            c.difference, c.margin, c.status,
        ] for (model, node, a, b, c) in checks
    ]
    write_output(run, "check_6c.csv", csv_text(CHECK_6C_HEADER, check_rows))

    # Criteria and findings.
    criteria = Vector{Any}[]
    for (array, plant) in [("c1", "nominal"); [("c1", p) for p in plants]; ("c2b", "nominal")]
        group = [a for a in ordered if a.key[1] == array && a.key[2] == plant]
        all_cases = [c for a in group for c in values(a.cases)]
        reasons = Dict(r => count(c -> r in c.reasons, all_cases) for r in EXCLUSION_REASONS)
        push!(
            criteria, Any[
                "C1 admitted (OD-43): $array $plant", "reported", count(c -> c.admitted, all_cases), length(all_cases),
                "excluded by reason (a case may have several): " * join(["$r $(reasons[r])" for r in EXCLUSION_REASONS], "; "),
            ],
        )
    end
    every_case = [c for a in ordered for c in values(a.cases)]
    admitted_cases = [c for c in every_case if c.admitted]
    by_lever = join(["$lever $(count(c -> c.admitted && c.code == code && c.c2_agree, every_case))/$(count(c -> c.admitted && c.code == code, every_case))" for (code, lever, _, _) in LEVERS], "; ")
    push!(
        criteria, Any[
            "C2 at K (OD-44)", "reported", count(c -> c.c2_agree, admitted_cases), length(admitted_cases),
            "agree among admitted cases, by lever: $by_lever; among all cases $(count(c -> c.c2_agree, every_case))/$(length(every_case)); a disagreement is reported, the official form stays the held one",
        ],
    )
    within = [(a.key[3], a.summary.w_K_range) for a in S]
    limited = across === nothing ? String[] : [n for (n, r) in within if r > across]
    push!(
        criteria, Any[
            "C3 linearity (range)", isempty(S) ? "not evaluated" : isempty(limited) ? "no limitation" : "stated limitation",
            isempty(within) ? nothing : maximum(last, within), across,
            isempty(limited) ? "largest within-node range of w_K over A'_n against the range of omega_n over S" :
                "within-node range above the across-node range at: $(join(limited, ", "))",
        ],
    )
    invalid = [r.run_id for a in ordered for (label, r) in a.set if !a.balance[label].valid]
    push!(
        criteria, Any[
            "C4 balance (OD-5)", isempty(invalid) ? "holds" : "invalid runs", length(invalid), length(runs),
            isempty(invalid) ? "every cycle of every run, warm-up included" : "invalid: $(join(invalid, ", "))",
        ],
    )
    push!(
        criteria, Any[
            "g_c <= B_dN (check)", "reported", count(c -> !c.g_c_within_B_dN, every_case), length(every_case),
            "cases with g_c above B_dN; the check excludes no case (implied by C4 on both runs)",
        ],
    )
    oa9 = oa9_failures(ordered)
    push!(
        criteria, Any[
            "OA9 bitwise", isempty(oa9) ? "holds" : "fails", length(oa9), length(ordered),
            isempty(oa9) ? "warm-up rows, cycle-1 and Newton start hashes, held and pulse cycle 1, in every set" : join(oa9, "; "),
        ],
    )
    push!(
        criteria, Any[
            "6b (OD-45)", rule.form, rule.M_S, MIN_NODES_6B,
            "label: $(repr(rule.label)); margin = median over S of u_omega_n + t_n = $(something(rule.margin, "none")); collinearity by LinearAlgebra.rank at its default tolerance",
        ],
    )
    compared = count(c -> c[5].consistent !== nothing, checks)
    inconsistent = [join(c[1:2], " ") for c in checks if c[5].consistent === false]
    push!(
        criteria, Any[
            "6c (OD-46)", consistent === nothing ? "not compared" : consistent ? "consistent" : "inconsistent", compared,
            length(checks), "compared pairs (value) of those planned (limit); inconsistent: $(isempty(inconsistent) ? "none" : join(inconsistent, ", ")); reported, the official omega is not changed",
        ],
    )
    push!(
        criteria, Any[
            "OA3 reference drift (OD-15)", "reported", maximum(a.delta_css_max for a in ordered), nothing,
            "largest |dN_bed| of a reference over k = 1..K (mol); per-case e_beta ratio and bound in cases.csv; no criterion (decision 2 (a))",
        ],
    )
    write_output(run, "criteria.csv", csv_text(CRITERIA_HEADER, criteria))

    record = Dict{String, Any}(
        "report_run" => basename(run.directory), "form" => rule.form, "source_batches" => [inputs[array] for array in ARRAYS],
    )
    rule.omega === nothing || (record["omega"] = rule.omega)
    if rule.form == "linear"
        record["linear"] = Dict{String, Any}(
            "a0" => rule.coefficients.a0, "a_y" => rule.coefficients.a_y, "a_f" => rule.coefficients.a_f,
            "y_feed_range" => box.y_feed_range, "flow_factor_range" => box.flow_factor_range,
        )
    end
    rule_record = Dict{String, Any}("usable_nodes" => rule.M_S, "label" => rule.label)
    rule.E_const === nothing || (rule_record["rmse_loo_constant"] = rule.E_const)
    rule.E_lin === nothing || (rule_record["rmse_loo_linear"] = rule.E_lin)
    rule.margin === nothing || (rule_record["median_u_n"] = rule.margin)
    record["rule_6b"] = rule_record
    record["check_6c"] = consistent === nothing ? Dict{String, Any}() : Dict{String, Any}("consistent" => consistent)
    record["nodes"] = [
        begin
            entry = Dict{String, Any}(
                "label" => a.key[3], "y_feed" => a.y_feed, "flow_factor" => a.flow_factor,
                "usable_cases" => a.summary.admitted_count, "excluded_cases" => length(CASE_LABELS) - a.summary.admitted_count,
            )
            a.summary.omega_n === nothing || (entry["omega_n"] = a.summary.omega_n)
            a.summary.u_n_prime === nothing || (entry["u_n"] = a.summary.u_n_prime)
            entry
        end for a in official
    ]
    write_output(run, "omega.toml", omega_text(record))
    option_d === nothing || write_option_d(run, option_d, analyses, node_names, b_fp)
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[1])
end
