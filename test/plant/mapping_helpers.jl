# Helpers of the mapping tests (test/plant/mapping.jl, PI27-PI29, PI33, CL38, CL44) and of
# the closed-loop smoke test that reuses their bounds (test/closed_loop.jl, CL19, CL39):
# the overlaps and conserved cell totals written out from the derivation in BigFloat,
# independently of src/plant/mapping.jl, and the rounding bounds of decision 4 (b).
# Holds no test sets (test/groups.jl, the helper-only rule).
using CO2CaptureAdsorptionModels

"""
    test_overlaps(N_f::Integer, N_c::Integer) -> Matrix{Int}

The overlaps O (N_c × N_f) of the fine and coarse cells of one column, in units of
L/(N_f N_c): fine cell j spans [(j - 1) N_c, j N_c] and coarse cell c spans
[(c - 1) N_f, c N_f]. Written from the geometry of D2 MAP-4 for the tests' references.
"""
function test_overlaps(N_f::Integer, N_c::Integer)
    return [max(0, min(j * N_c, c * N_f) - max((j - 1) * N_c, (c - 1) * N_f)) for c in 1:N_c, j in 1:N_f]
end

"""
    fine_per_coarse(N_f::Integer, N_c::Integer) -> Int

m: the largest number of fine cells that overlap one coarse cell, the length of the
longest sum over fine cells that one coarse value takes.
"""
fine_per_coarse(N_f::Integer, N_c::Integer) = maximum(c -> count(>(0), test_overlaps(N_f, N_c)[c, :]), 1:N_c)

"""
    mapping_ops(m::Integer) -> Int

K of decision 4 (b) for the per-cell totals of `restrict_state` against the exact ones,
with m fine cells per coarse cell at most: the rounded operations on the longest chain,
first order, every term positive, so that the relative errors of factors and of the
terms of a sum add. Counted from MAP-5, MAP-6 and the lower-bound forms (D2:168-186) as
src/plant/mapping.jl evaluates them; the test evaluates its coarse totals in BigFloat:
- n_j = P/(R T): 2; a weight O/N_f rounded: 1.
- C_j per unit volume (MAP-2): solid (q1 + q2, C_pg ×, ρ_s C_ps, +, 1 − ε, ×) 5; gas
  ((y1 + y2) × n_j, ε C_pg, ×) 6; the sum 1: 7.
- q_c, T_w,c: (x − b), w, ×: 3; sum m − 1; + b: 1: m + 3.
- T_c: numerator term w C_j (T_j − b): 11, sum m − 1; denominator term w C_j: 9, sum m − 1;
  ÷ and + b: 2: 2m + 20.
- c̄_i: w (y n): 5, sum m − 1: m + 4; Σ_k c̄_k: m + 5. P_c = (R T_c) Σ_k c̄_k: 3m + 27.
- y_m: numerator term w n (y − b): 6, sum m − 1; denominator term w n: 4, sum m − 1; ÷ and
  + b: 2m + 10. y_o = 1 − y_m relative to y_o ≥ y_m: 2m + 11.
- Gas moles V y_c P_c/(R T_c): the stored T_c cancels; y 2m + 11, P_c/(R T_c) m + 7: 3m + 18.
- Adsorbed moles and wall energy: m + 3.
- Bed energy (MAP-1): solid term q (m + 3) and T_c (2m + 20); gas term P_c (3m + 27) and
  y_1c + y_2c (1): 3m + 28, the longest chain.
"""
mapping_ops(m::Integer) = 3m + 28

"""
    harness_ops(m::Integer) -> Int

K of decision 4 (b) for the column totals that closed_loop.jl writes to estimates.csv,
both in Float64 (`bed_inventory`, `bed_energy`, `wall_energy` of the plant and of the
controller model, on Mocca's cell volumes): `mapping_ops(m)` plus, on each side, the
per-cell evaluation (MAP-1: q1 + q2, C_pg ×, ρ_s C_ps, +, V_s ×, × T, the gas term's five,
the sum: 7; gas moles V_f y P/(R T): 5) and the ulp by which Mocca's cell volume differs
from ε A L/N (plan PI16 note): 8 per side, 16. The N-term sums are the N_f + N_c of B_K.
"""
harness_ops(m::Integer) = mapping_ops(m) + 16

"""
    rounding_bound(N_f::Integer, N_c::Integer, K::Integer) -> Float64

B_K = (N_f + N_c + K) eps, relative (decision 4 (b), 2026-12-21).
"""
rounding_bound(N_f::Integer, N_c::Integer, K::Integer) = (N_f + N_c + K) * eps(Float64)

"""
    relative_gap(value::Real, reference::Real) -> BigFloat

|value − reference| / |reference|, in BigFloat.
"""
relative_gap(value::Real, reference::Real) = abs(big(value) - big(reference)) / abs(big(reference))

"""
    sum_deviation(bed::BedState) -> BigFloat

max_j |y_1j + y_2j − 1| over the cells of `bed`, in BigFloat from the stored values: the
s term of PI28's gas-mole tolerance (D2:186; question 6 (a)).
"""
sum_deviation(bed::BedState) = maximum(j -> abs(big(bed.y[1, j]) + big(bed.y[2, j]) - 1), eachindex(bed.P))

"""
    exact_cell_totals(bed::BedState, column::ColumnParameters, R::Real) -> NamedTuple

The conserved totals of each cell of `bed`, in BigFloat from the stored values, on cells
of the exact volume ΔV = A L/N, A = π r_in² (PA1): `gas` and `adsorbed` (2 × N, mol;
INV-1, the stored y_2), `bed` (N, J; MAP-1, C^M_pg = C_pg (y_1 + y_2)) and `wall` (N, J;
MAP-3, A_w = π (r_out² − r_in²), Δx = L/N). `R` is Mocca's gas constant (J mol⁻¹ K⁻¹).
Ref: [plant-interface derivation part 2, MAP-1, MAP-3; part 1, INV-1, PA1]
"""
function exact_cell_totals(bed::BedState, column::ColumnParameters, R::Real)
    N = length(bed.P)
    big_ = (x::Real) -> BigFloat(x)
    L, r_in, r_out, porosity = big_(column.L), big_(column.r_in), big_(column.r_out), big_(column.ε)
    rho_s, C_ps, C_pg, rho_w, C_pw, R_big = big_(column.ρ_s), big_(column.C_ps), big_(column.C_pg), big_(column.ρ_w), big_(column.C_pw), big_(R)
    dV = big(pi) * r_in^2 * L / N
    V_f, V_s = porosity * dV, (1 - porosity) * dV
    A_w = big(pi) * (r_out^2 - r_in^2)
    P, T, T_w = big_.(bed.P), big_.(bed.T), big_.(bed.T_w)
    y, q = big_.(bed.y), big_.(bed.q)
    gas = [V_f * y[i, j] * P[j] / (R_big * T[j]) for i in 1:2, j in 1:N]
    adsorbed = [V_s * q[i, j] for i in 1:2, j in 1:N]
    energy = [V_s * (rho_s * C_ps + C_pg * (q[1, j] + q[2, j])) * T[j] + C_pg * (y[1, j] + y[2, j]) * V_f * P[j] / R_big for j in 1:N]
    wall = [A_w * (L / N) * rho_w * C_pw * T_w[j] for j in 1:N]
    return (; gas, adsorbed, bed = energy, wall)
end

"""
    coarse_contributions(fine::NamedTuple, N_c::Integer) -> NamedTuple

The fine cells' contributions to each coarse cell of `fine` (`exact_cell_totals` on N_f
cells): Σ_j (O_cj / N_c) x_j for every total, in BigFloat. Fine cell j gives the fraction
O_cj / N_c of its volume to coarse cell c, since Σ_c O_cj = N_c.
"""
function coarse_contributions(fine::NamedTuple, N_c::Integer)
    N_f = length(fine.bed)
    O = test_overlaps(N_f, N_c)
    share = (c::Integer, j::Integer) -> big(O[c, j]) / N_c
    return (;
        gas = [sum(share(c, j) * fine.gas[i, j] for j in 1:N_f) for i in 1:2, c in 1:N_c],
        adsorbed = [sum(share(c, j) * fine.adsorbed[i, j] for j in 1:N_f) for i in 1:2, c in 1:N_c],
        bed = [sum(share(c, j) * fine.bed[j] for j in 1:N_f) for c in 1:N_c],
        wall = [sum(share(c, j) * fine.wall[j] for j in 1:N_f) for c in 1:N_c],
    )
end
