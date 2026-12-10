# Plant interface, W5: the bed inventory, the mean temperatures and the per-cycle balance
# residual with its bound. SI units throughout; component order (CO2, N2); device order
# PLANT_DEVICES; step order CYCLE_STEPS.

"""
    bed_inventory(bed::BedState, V_f::AbstractVector{<:Real}, V_s::AbstractVector{<:Real}, R::Real) -> NamedTuple
    bed_inventory(model::CycleModel, state::PlantState) -> NamedTuple

The inventory of the bed `bed`, `(; gas, adsorbed)`, each an `NTuple{2}` (CO2, N2) in
mol: `gas[i] = Σ_j V_f[j] y[i, j] P[j] / (R T[j])` and `adsorbed[i] = Σ_j V_s[j] q[i, j]`,
with `V_f` and `V_s` the cell fluid and solid volumes (m³; ε ΔV and (1 − ε) ΔV, PA1), `R`
the gas constant (J mol⁻¹ K⁻¹), `P` in Pa, `T` in K, `q` in mol per m³ of adsorbent
(E1 (a)) and the stored N2 fraction `y[2, j]`, not `1 - y[1, j]`. Assumes an ideal gas and
each quantity constant over a cell. The second method uses the model's `V_f`, `V_s` and
Mocca's gas constant `R_M` (D005). `ArgumentError` naming both lengths unless `V_f` and
`V_s` have one entry per cell, and for `R` not positive.
Ref: [plant-interface derivation, INV-1, PA1]; X2a derivation Sec. 4.1; [haghpanah2013, Eq. (A.2); E1 (a)]; D005
"""
function bed_inventory(bed::BedState, V_f::AbstractVector{<:Real}, V_s::AbstractVector{<:Real}, R::Real)
    N = length(bed.P)
    for (name, V) in ((:V_f, V_f), (:V_s, V_s))
        length(V) == N || throw(ArgumentError("$name has $(length(V)) entries, the bed $N cells"))
    end
    require_positive(:R, R, "J mol⁻¹ K⁻¹")
    gas_moles = i -> sum(j -> V_f[j] * bed.y[i, j] * bed.P[j] / (R * bed.T[j]), 1:N)
    adsorbed_moles = i -> sum(j -> V_s[j] * bed.q[i, j], 1:N)
    return (; gas = (gas_moles(1), gas_moles(2)), adsorbed = (adsorbed_moles(1), adsorbed_moles(2)))
end

bed_inventory(model::CycleModel, state::PlantState) = bed_inventory(state.bed, model.V_f, model.V_s, model.R_M)

"""
    mean_temperatures(bed::BedState) -> NamedTuple

`(; bed, wall)`: the arithmetic means over the cells of the bed temperature `T` and the
wall temperature `T_w` (K), as plan Sec. 2.6 and test PI39 state them. No verified item
defines a mean temperature yet (the measurement definitions of the plant-interface
derivation, part 2, are pending). The bed's cells are of equal volume (PA1), so this
mean equals the volume-weighted one; PA1 says nothing about the wall cells.
"""
function mean_temperatures(bed::BedState)
    N = length(bed.P)
    return (; bed = sum(bed.T) / N, wall = sum(bed.T_w) / N)
end

"""
    balance_residual(ledger::Ledger, start::NamedTuple, stop::NamedTuple) -> NTuple{2, Real}

The balance residual (CO2, N2), mol, over the stretch `ledger` covers:
`r_i = Σ_s n_i(feed, s) − Σ_s n_i(product, s) − Σ_s n_i(extract, s) − ΔN_bed,i`, every sum
over all four steps, closed device–step pairs included, and
`ΔN_bed,i = (gas_i + adsorbed_i)` of `stop` minus that of `start`, where `start` and `stop`
are the `bed_inventory` results (mol) of the states at the two ends of the stretch.
Ref: [plant-interface derivation, INV-3, INV-4, INV-5]; [haghpanah2013, Eqs. (62)-(64)]
"""
function balance_residual(ledger::Ledger, start::NamedTuple, stop::NamedTuple)
    feed, product, extract = device_index(FEED_DEVICE), device_index(PRODUCT_DEVICE), device_index(EXTRACT_DEVICE)
    residual = function (i)
        ΔN_bed = (stop.gas[i] + stop.adsorbed[i]) - (start.gas[i] + start.adsorbed[i])
        return sum(ledger.n[i, feed, :]) - sum(ledger.n[i, product, :]) - sum(ledger.n[i, extract, :]) - ΔN_bed
    end
    return (residual(1), residual(2))
end

"""
    balance_bound(records::AbstractVector{<:SegmentRecord}, tolerance::Real) -> Real

The bound `B_k` (mol) on the balance residual over the segments `records`: the relative
nonlinear tolerance `tolerance` (1) the run was simulated with times the bed's gas moles
`n_gas` summed over every accepted ministep of every record. The rounding term `B_fp` is
not included; the caller adds it (derivation Sec. 6, question 2 (a)). `ArgumentError`
for no records and for `tolerance` not positive.
Ref: [plant-interface derivation, INV-6, PA3-PA7]
"""
function balance_bound(records::AbstractVector{<:SegmentRecord}, tolerance::Real)
    isempty(records) && throw(ArgumentError("balance_bound needs at least one segment record, got none"))
    require_positive(:tolerance, tolerance, "")
    return tolerance * sum(record -> sum(record.n_gas), records)
end
