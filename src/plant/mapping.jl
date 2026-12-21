# Plant interface, W16 (closed-loop plan PR B): the plant-to-controller state mapping of
# plan Sec. 2.8, from the verified derivation docs/derivations/plant-interface-part2.md
# (D2): the overlap weights (MAP-4), the bed and wall energies the mapping conserves
# (MAP-1 to MAP-3), the mapped state (MAP-5, MAP-6, in the floating-point forms of
# D2:168-186) and the P_c diagnostic (property 5; question 2 (b)). SI units throughout;
# component order (CO2, N2); cell 1 at z = 0; both grids uniform over one column.

"""
    restriction_weights(N_f::Integer, N_c::Integer) -> NamedTuple

`(; O, w)` for a fine grid of `N_f` and a coarse grid of `N_c` equal cells of one column:
the integer overlaps `O` (N_c × N_f, `Matrix{Int}`) in units of L/(N_f N_c), fine cell j
spanning [(j − 1) N_c, j N_c] and coarse cell c spanning [(c − 1) N_f, c N_f], and the
weights `w = O .// N_f` (`Rational{Int}`, exact), whose rows sum to 1. Rows of `O` sum to
N_f and columns to N_c. `ArgumentError` for a cell count below 1.
Ref: [plant-interface derivation part 2, MAP-4]
"""
function restriction_weights(N_f::Integer, N_c::Integer)
    N_f >= 1 || throw(ArgumentError("the fine grid needs at least one cell, got N_f = $N_f"))
    N_c >= 1 || throw(ArgumentError("the coarse grid needs at least one cell, got N_c = $N_c"))
    O = [max(0, min(j * N_c, c * N_f) - max((j - 1) * N_c, (c - 1) * N_f)) for c in 1:N_c, j in 1:N_f]
    return (; O = Matrix{Int}(O), w = O .// Int(N_f))
end

"""
    bed_energy(bed::BedState, V_f::AbstractVector{<:Real}, V_s::AbstractVector{<:Real}, R::Real, column::ColumnParameters) -> Vector{<:Real}
    bed_energy(model::CycleModel, state::PlantState) -> Vector{<:Real}

The bed energy E_j (J) of each cell of `bed`:
`E_j = V_s[j] (ρ_s C_ps + C_pg (q_1j + q_2j)) T_j + C_pg (y_1j + y_2j) V_f[j] P_j / R`, with
`V_f`, `V_s` the cell fluid and solid volumes (m³), `R` Mocca's gas constant
(J mol⁻¹ K⁻¹, D005), ρ_s (kg m⁻³), C_ps (J kg⁻¹ K⁻¹) and C_pg (J mol⁻¹ K⁻¹) of `column`,
`P` in Pa, `q` in mol per m³ of adsorbent, `T` in K and both stored mole fractions. The
sensible heat of solid and adsorbed phase plus the gas term of Mocca's energy balance;
equal to C_j T_j of MAP-2. Assumes every component's molar heat capacity, gas and
adsorbed, is C_pg (Table 3; D2 PB3, PB4). The second method uses the model's cell
volumes, `R_M` and column. `ArgumentError` naming both lengths unless `V_f` and `V_s`
have one entry per cell, and for `R` not positive.
Ref: [plant-interface derivation part 2, MAP-1, MAP-2]; D005
"""
function bed_energy(
        bed::BedState, V_f::AbstractVector{<:Real}, V_s::AbstractVector{<:Real}, R::Real, column::ColumnParameters,
    )
    N = length(bed.P)
    for (name, V) in ((:V_f, V_f), (:V_s, V_s))
        length(V) == N || throw(ArgumentError("$name has $(length(V)) entries, the bed $N cells"))
    end
    require_positive(:R, R, "J mol⁻¹ K⁻¹")
    rho_s, C_ps, C_pg = column.ρ_s, column.C_ps, column.C_pg
    return [
        V_s[j] * (rho_s * C_ps + C_pg * (bed.q[1, j] + bed.q[2, j])) * bed.T[j] +
            C_pg * (bed.y[1, j] + bed.y[2, j]) * V_f[j] * bed.P[j] / R for j in 1:N
    ]
end

bed_energy(model::CycleModel, state::PlantState) = bed_energy(state.bed, model.V_f, model.V_s, model.R_M, model.p.column)

"""
    wall_energy(bed::BedState, column::ColumnParameters) -> Vector{<:Real}
    wall_energy(model::CycleModel, state::PlantState) -> Vector{<:Real}

The wall energy E_w,j = A_w Δx ρ_w C_pw T_w,j (J) of each cell of `bed`, with
A_w = π (r_out² − r_in²) the wall's cross-sectional area (m², as Mocca's
`WallCrossSectionArea`), Δx = L/N the cell length (m), ρ_w (kg m⁻³), C_pw
(J kg⁻¹ K⁻¹), r_in, r_out and L of `column` and `T_w` in K. The second method uses the
model's column.
Ref: [plant-interface derivation part 2, MAP-3; PB7]
"""
function wall_energy(bed::BedState, column::ColumnParameters)
    N = length(bed.P)
    (; L, r_in, r_out, C_pw) = column
    rho_w = column.ρ_w
    A_w = pi * (r_out^2 - r_in^2)
    return [A_w * (L / N) * rho_w * C_pw * bed.T_w[j] for j in 1:N]
end

wall_energy(model::CycleModel, state::PlantState) = wall_energy(state.bed, model.p.column)

"""
    restrict_state(state::PlantState, N_c::Integer, column::ColumnParameters, R::Real) -> PlantState
    restrict_state(model::CycleModel, state::PlantState) -> PlantState

The plant state `state` on N_f cells mapped onto `N_c` cells of the same column, without
device primaries. Per coarse cell c, with the weights w_cj = O_cj / N_f of
`restriction_weights`, n_j = P_j / (R T_j) (mol m⁻³ of fluid) and C_j the heat capacity
per unit cell volume of MAP-2 (J K⁻¹ m⁻³, from ε, ρ_s, C_ps, C_pg of `column`):
- q_ic = b_q + Σ_j w_cj (q_ij − b_q), T_w,c = b_Tw + Σ_j w_cj (T_w,j − b_Tw);
- T_c = b_T + Σ_j w_cj C_j (T_j − b_T) / Σ_j w_cj C_j;
- c̄_ic = Σ_j w_cj y_ij n_j; of the two components, m has the smaller c̄ (CO2 on a tie),
  y_mc = b_y + Σ_j w_cj n_j (y_mj − b_y) / Σ_j w_cj n_j and the other 1 − y_mc;
- P_c = R T_c (c̄_1c + c̄_2c), derived.
The b are the lower bounds of `MOCCA_BOUNDS` in the state's number type. The mapping
conserves per coarse cell the adsorbed and gas moles of each component (gas moles to a
relative max_j |y_1j + y_2j − 1|), the bed energy (`bed_energy`) and the wall energy
(`wall_energy`). Assumes uniform grids and porosity, every component's molar heat
capacity C_pg (D2 PB3, PB4), and `R` Mocca's gas constant (J mol⁻¹ K⁻¹, D005). Nothing is
clamped: the result is checked (`check_state`), and a mapped value outside Mocca's
bounds, P_c the only one not bounded by construction, is an `ArgumentError` naming it.
The second method maps onto the cells of `model`, the controller's, with its column and
`R_M`. `ArgumentError` from `restriction_weights` and for `R` not positive.
Ref: [plant-interface derivation part 2, MAP-4, MAP-5, MAP-6; Sec. 3, lower-bound forms]; D005; D006
"""
function restrict_state(state::PlantState, N_c::Integer, column::ColumnParameters, R::Real)
    bed = state.bed
    N_f = length(bed.P)
    (; O, w) = restriction_weights(N_f, N_c)
    require_positive(:R, R, "J mol⁻¹ K⁻¹")
    V = promote_type(eltype(bed.P), typeof(R), number_type(column))
    porosity, rho_s, C_ps, C_pg = column.ε, column.ρ_s, column.C_ps, column.C_pg
    b_y, b_q, b_T, b_T_w = V(MOCCA_BOUNDS.y[1]), V(MOCCA_BOUNDS.q[1]), V(MOCCA_BOUNDS.T[1]), V(MOCCA_BOUNDS.T_w[1])
    n = [bed.P[j] / (R * bed.T[j]) for j in 1:N_f]
    C = [(1 - porosity) * (rho_s * C_ps + C_pg * (bed.q[1, j] + bed.q[2, j])) + porosity * C_pg * ((bed.y[1, j] + bed.y[2, j]) * n[j]) for j in 1:N_f]
    P, y, q = Vector{V}(undef, N_c), Matrix{V}(undef, 2, N_c), Matrix{V}(undef, 2, N_c)
    T, T_w = Vector{V}(undef, N_c), Vector{V}(undef, N_c)
    for c in 1:N_c
        q_sum, c_bar = zeros(V, 2), zeros(V, 2)
        T_w_sum, T_num, C_bar = zero(V), zero(V), zero(V)
        for j in 1:N_f
            O[c, j] > 0 || continue
            w_cj = V(w[c, j])
            for i in 1:2
                q_sum[i] += w_cj * (bed.q[i, j] - b_q)
                c_bar[i] += w_cj * (bed.y[i, j] * n[j])
            end
            T_w_sum += w_cj * (bed.T_w[j] - b_T_w)
            T_num += (w_cj * C[j]) * (bed.T[j] - b_T)
            C_bar += w_cj * C[j]
        end
        # Only the fraction with the smaller numerator takes the lower-bound form; the other
        # is one minus it, so neither leaves [b_y, 1 − b_y] (D2:179-187).
        m = c_bar[1] <= c_bar[2] ? 1 : 2
        y_num, n_bar = zero(V), zero(V)
        for j in 1:N_f
            O[c, j] > 0 || continue
            w_cj = V(w[c, j])
            y_num += w_cj * (n[j] * (bed.y[m, j] - b_y))
            n_bar += w_cj * n[j]
        end
        y[m, c] = b_y + y_num / n_bar
        y[3 - m, c] = 1 - y[m, c]
        q[:, c] = b_q .+ q_sum
        T_w[c] = b_T_w + T_w_sum
        T[c] = b_T + T_num / C_bar
        P[c] = R * T[c] * (c_bar[1] + c_bar[2])
    end
    mapped = PlantState(BedState{V}(P, y, q, T, T_w))
    return check_state(mapped)
end

restrict_state(model::CycleModel, state::PlantState) = restrict_state(state, model.numerics.ncells, model.p.column, model.R_M)

"""
    pressure_gap(fine::BedState, coarse::BedState) -> Real

The largest over the coarse cells of |P_c − Σ_j w_cj P_j| (Pa): how far the mapped
pressure of each cell of `coarse`, the state `restrict_state` maps `fine` onto, lies from
the mean of the fine pressures it covers, with the weights of `restriction_weights`. A
diagnostic of the mapping, recorded per mapping (closed-loop estimates.csv).
Ref: [plant-interface derivation part 2, property 5; question 2 (b)]
"""
function pressure_gap(fine::BedState, coarse::BedState)
    N_f, N_c = length(fine.P), length(coarse.P)
    (; O, w) = restriction_weights(N_f, N_c)
    V = promote_type(eltype(fine.P), eltype(coarse.P))
    largest = zero(V)
    for c in 1:N_c
        mean_P = zero(V)
        for j in 1:N_f
            O[c, j] > 0 || continue
            mean_P += V(w[c, j]) * fine.P[j]
        end
        largest = max(largest, abs(coarse.P[c] - mean_P))
    end
    return largest
end
