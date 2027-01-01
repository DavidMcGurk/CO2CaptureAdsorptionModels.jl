# The nominal decision of the iso-purity tie rule and the design node of a feed-node grid
# (docs/plans/mpc-official-runs.md, Secs. 3.7, 6.4; official-runs tests RF1 (b), RD2): the
# one rule that the 7a report (experiments/iso_purity_report.jl), the plant-reference config
# tool (tools/plant_reference_configs.jl) and the 7b report include, so that they cannot pick
# different nodes. The including module provides `haghpanah2013_parameters` and
# `table6_operating` of CO2CaptureAdsorptionModels.

"""
    nominal_decision(nominal_point::AbstractDict, case::AbstractDict) -> NamedTuple

The nominal decision of the tie rule (plan Sec. 3.7), as tools/iso_purity_configs.jl
`design_point` forms it: the Table 6 row of the cells' `[case]` (`table6_operating(P_L)`,
P_L in Pa), `t_ads` (s) = the snapshot's `[nominal] t_ads_factor` times the row's t_ads,
`P_I` (Pa) = the row's. Returns them with `P_L`, the factor, the snapshot's `run_id` and
the design feed, the row's: `y_design`, its y_feed (1), and `v_design`, its v_feed
(m s⁻¹), the velocity a node's flow factor multiplies (experiments/common/feed_node.jl
`config_feed_node`). Refuses a case other than the haghpanah2013
Table 6 set and a snapshot whose one departure is not of this row's t_ads.
"""
function nominal_decision(nominal_point::AbstractDict, case::AbstractDict)
    (get(case, "spec", nothing) == "haghpanah2013" && get(case, "parameter_set", nothing) == "table6") ||
        throw(ArgumentError("the cells' [case] $(repr(case)) is not haghpanah2013 table6"))
    P_L = case["P_L"]
    row = table6_operating(P_L)
    nominal = nominal_point["nominal"]
    factor = nominal["t_ads_factor"]
    departure = only(nominal["departures"])
    (departure["input"] == "operating.t_ads" && departure["spec_value"] == row.t_ads && departure["factor"] === factor) ||
        throw(ArgumentError("the nominal snapshot's departure $(repr(departure)) is not of the row's t_ads = $(row.t_ads) s"))
    return (;
        t_ads = factor * row.t_ads, P_I = row.P_I, P_L = Float64(P_L), t_ads_factor = factor, run_id = nominal_point["run_id"],
        y_design = haghpanah2013_parameters(row).operating.y_feed, v_design = haghpanah2013_parameters(row).operating.v_feed,
    )
end

"""
    design_node(grid::NamedTuple, nominal::NamedTuple) -> Union{Nothing, NTuple{2, Int}}

The node (i, j) of `grid` (its `y_axis` and `f_axis`, as the 7a report's `node_grid`
returns them) at the design feed of `nominal` (`nominal_decision`): y_feed = `y_design`
and a feed velocity, flow factor times `v_design` as `config_feed_node` forms it, equal to
`v_design`; `nothing` if no node is.
"""
function design_node(grid::NamedTuple, nominal::NamedTuple)
    # The axes are the design file's decimal values read back through TOML; a tolerance far
    # below any axis spacing, only to absorb round-off.
    at = (a::Real, b::Real) -> isapprox(a, b; rtol = 1.0e-9)
    i = findfirst(y -> at(y, nominal.y_design), grid.y_axis)
    j = findfirst(f -> at(f * nominal.v_design, nominal.v_design), grid.f_axis)
    return (i === nothing || j === nothing) ? nothing : (i, j)
end
