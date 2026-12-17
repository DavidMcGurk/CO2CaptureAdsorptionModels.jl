# The Newton steady state at a changed feed (docs/plans/mpc-official-runs.md, Sec. 2.2):
# the four-step cycle with pressurisation and adsorption fed at a feed node, as the plant
# interface applies a constant FeedInput, with the axial dispersion and the extract
# backflow kept at the design build. SI units throughout.

"""
    design_axial_dispersion(process::Mocca.Process) -> Real

The axial dispersion D_L (m² s⁻¹) of the bed of `process`, Mocca's `AxialDispersion`
parameter, which is one value in every cell (Eq. (42) at one velocity); an
`ArgumentError` if the cells differ.
Ref: [haghpanah2013, Eq. (42)]
"""
function design_axial_dispersion(process::Mocca.Process)
    values = unique(process.parameters[BED][:AxialDispersion])
    length(values) == 1 ||
        throw(ArgumentError("the bed's AxialDispersion differs between cells, $(extrema(values)) m² s⁻¹; one value was expected"))
    return only(values)
end

"""
    cycle_process(p::Haghpanah2013Parameters, feed::FeedInput; ncells::Integer, max_dt::Real, first_dt::Real = min(0.05, max_dt), keep_step_pattern::Bool = false, isotherm::Mocca.AbstractIsotherm = haghpanah2013_isotherm(p), gas::Mocca.Gas = haghpanah2013_gas(p)) -> Mocca.Process

The four-step cycle of `cycle_process(p; …)` with pressurisation and adsorption fed at
`feed`, as the plant interface applies a constant `FeedInput` (`build_segment_stage`):
- the feed device's boundary has the composition `[feed.y_feed, 1 - feed.y_feed]` (1)
  at T_feed (K) and P_H (Pa), so pressurisation and adsorption take the node composition;
- adsorption is fed at the interstitial velocity `feed.v_feed` (m s⁻¹);
- the flowsheet's feed stays at the design composition y_feed of `p`, so the extract
  device's default boundary, and its backflow, keep the design composition, and the
  light product is Mocca's from the design feed;
- the axial dispersion D_L (m² s⁻¹) is that of the design build `cycle_process(p; …)`
  with the same arguments, Eq. (42) at the design v_0, set as one value for every cell
  through Mocca's `parameters`, so that Newton's coarse-grid copy carries it too.
The other arguments are those of `cycle_process(p; …)`. Assumes, as `haghpanah2013_gas`
gives, that viscosity, D_m and the LDF coefficients do not depend on the feed composition.
Ref: [haghpanah2013, Secs. 7.5-7.9; Eqs. (42), (57)-(59); Table 4; Assumption 17; U5; U9; U11]; D003; D004; D008; D009; D012; D023
"""
function cycle_process(
        p::Haghpanah2013Parameters, feed::FeedInput; ncells::Integer, max_dt::Real,
        first_dt::Real = min(0.05, max_dt), keep_step_pattern::Bool = false,
        isotherm::Mocca.AbstractIsotherm = haghpanah2013_isotherm(p), gas::Mocca.Gas = haghpanah2013_gas(p),
    )
    design = cycle_process(p; ncells, max_dt, first_dt, keep_step_pattern, isotherm, gas)
    D = design_axial_dispersion(design)
    timestepping = haghpanah2013_timestepping(max_dt, first_dt, keep_step_pattern)
    o, e = p.operating, p.energy
    boundaries = Dict(FEED_DEVICE => (; composition = feed_composition(feed)))
    fs = haghpanah2013_flowsheet(p, gas, isotherm, ncells, Mocca.WithWall(), CYCLE_DEVICES; boundaries)
    return Mocca.Process(
        fs, four_step_cycle(o, feed.v_feed); timestepping, ramp_rate = o.λ,
        ambient_pressure = e.P_atm, pump_efficiency = e.η, heat_capacity_ratio = e.γ,
        initial_state = initial_bed(p, o.P_L), parameters = Dict(BED => Dict(:AxialDispersion => D)),
    )
end
