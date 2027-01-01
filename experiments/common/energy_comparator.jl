# The item 4 energy comparator (docs/plans/mpc-official-runs.md, question 8 (a), amended
# 2026-12-27, decision 6 (a)): how much the specific energy along an iso-purity curve,
# relative to its nominal point, changes when the constant efficiency of haghpanah2013 is
# replaced by the pressure-dependent efficiency of pai2021, and the verdict on "no energy
# term" (plan Sec. 6.4, Criteria). Loads no package, so that tests include it alone.

"""
    PAI2021_STEP_OF_SERIES -> NamedTuple

The pai2021 step (`:press`, `:ads`, `:blo` or `:evac`, the `step` argument of
`pai2021_step_form`) of each step name of the energy series (the `step` column of
`ENERGY_SERIES_HEADER`, experiments/common/newton_route.jl), in the series' step order:
`press` the pressurisation (Eq. (S13)), `ads` the adsorption (Eq. (S10)), `bd` the
blowdown (Eq. (S11)) and `evac` the evacuation (Eq. (S12)).
Ref: [pai2021, Eqs. (S10)-(S13)]
"""
const PAI2021_STEP_OF_SERIES = (press = :press, ads = :ads, bd = :blo, evac = :evac)

"""
    check_specific_energies(E_T::AbstractVector{<:Real}, name::AbstractString) -> Nothing

An `ArgumentError`, naming the series `name`, the position and the value in J kg⁻¹,
unless every specific energy in `E_T` is finite and positive.
"""
function check_specific_energies(E_T::AbstractVector{<:Real}, name::AbstractString)
    for (k, E) in pairs(E_T)
        (isfinite(E) && E > 0) ||
            throw(ArgumentError("$name[$k] = $E J kg⁻¹: a specific energy must be finite and positive"))
    end
    return nothing
end

"""
    comparator_node(E_T_pai::AbstractVector{<:Real}, E_T_const::AbstractVector{<:Real}, nominal::Integer) -> Real

C(d) of one node d, unit 1: the largest, over the curve points k, of
abs(E_T_pai[k] / E_T_pai[nominal] - E_T_const[k] / E_T_const[nominal]), with `E_T_pai`
the specific energies (J kg⁻¹) under the efficiency of pai2021 and `E_T_const` those
under the constant efficiency of haghpanah2013, at the same curve points in the same
order, and `nominal` the index of the nominal point. Refuses series of unequal length,
a `nominal` outside the curve, and a specific energy that is not finite and positive.
Ref: docs/plans/mpc-official-runs.md, question 8 (a), decision 6 (a)
"""
function comparator_node(E_T_pai::AbstractVector{<:Real}, E_T_const::AbstractVector{<:Real}, nominal::Integer)
    length(E_T_pai) == length(E_T_const) || throw(
        ArgumentError("E_T_pai and E_T_const must have equal lengths, got $(length(E_T_pai)) and $(length(E_T_const))"),
    )
    nominal in eachindex(E_T_pai) ||
        throw(ArgumentError("nominal = $nominal is not a curve point index (1 to $(length(E_T_pai)))"))
    check_specific_energies(E_T_pai, "E_T_pai")
    check_specific_energies(E_T_const, "E_T_const")
    return maximum(
        abs(E_T_pai[k] / E_T_pai[nominal] - E_T_const[k] / E_T_const[nominal]) for k in eachindex(E_T_pai, E_T_const)
    )
end

"""
    comparator_max(C_d::AbstractVector{<:Real}, nodes::AbstractVector{<:AbstractString}) -> NamedTuple

C = max_d C(d), unit 1, over the nodes `nodes` with comparators `C_d`, as
`(C = ..., node = ...)`: the largest value and the first node that has it. Refuses an
empty or mismatched node list and a C(d) that is not finite and non-negative.
Ref: docs/plans/mpc-official-runs.md, question 8 (a), decision 6 (a)
"""
function comparator_max(C_d::AbstractVector{<:Real}, nodes::AbstractVector{<:AbstractString})
    isempty(C_d) && throw(ArgumentError("C needs at least one node, got none"))
    length(C_d) == length(nodes) ||
        throw(ArgumentError("C_d and nodes must have equal lengths, got $(length(C_d)) and $(length(nodes))"))
    for (C, node) in zip(C_d, nodes)
        (isfinite(C) && C >= 0) || throw(ArgumentError("C(d) at node $(repr(node)) is $C; it must be finite and non-negative"))
    end
    k = argmax(C_d)
    return (C = C_d[k], node = String(nodes[k]))
end

"""
    comparator_verdict(R_E_max::Real, R_E_node::AbstractString, C::Real, C_node::AbstractString) -> NamedTuple

The verdict on "no energy term" (plan Sec. 6.4, Criteria), as
`(status = ..., value = ..., detail = ...)`: status "pass" if `R_E_max` = max_d R_E
(unit 1), at node `R_E_node`, is at most the comparator `C` (unit 1), at node
`C_node`, and "flag" otherwise; the value is `R_E_max`, and the detail names both
nodes. Refuses an `R_E_max` or a `C` that is NaN, infinite or negative, naming the value
and its node.
Ref: docs/plans/mpc-official-runs.md, Sec. 6.4 Criteria; question 8 (a), decision 6 (a)
"""
function comparator_verdict(R_E_max::Real, R_E_node::AbstractString, C::Real, C_node::AbstractString)
    (isfinite(R_E_max) && R_E_max >= 0) ||
        throw(ArgumentError("max_d R_E = $R_E_max at node $(repr(R_E_node)) must be finite and non-negative"))
    (isfinite(C) && C >= 0) || throw(ArgumentError("C = $C at node $(repr(C_node)) must be finite and non-negative"))
    status = R_E_max <= C ? "pass" : "flag"
    relation = R_E_max <= C ? "at most" : "above"
    detail = "max_d R_E = $R_E_max at node $R_E_node is $relation C = $C at node $C_node"
    return (status = status, value = R_E_max, detail = detail)
end
