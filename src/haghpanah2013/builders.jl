# Gas, adsorbent, LDF model and processes of the haghpanah2013 case, built through Mocca's
# public API: the breakthrough of spec 7.1 (U3) and the four-step cycle of 7.5-7.9 (U5).
# Component order everywhere: (CO2, N2).

"""
Name of the single bed of the haghpanah2013 flowsheets.
"""
const BED = :Bed

"""
Feed device, at the bottom of the bed (Z = 0): the feed in pressurisation and adsorption.
"""
const FEED_DEVICE = :V_feed

"""
Light-product device, at the top of the bed (Z = 1): the raffinate in adsorption and the
outflow of the blowdown.
"""
const PRODUCT_DEVICE = :V_product

"""
Extract (vacuum) device, at the bottom of the bed (Z = 0): the outflow of the evacuation.
"""
const EXTRACT_DEVICE = :V_extract

"""
Component names of the gas, in the order every (CO2, N2) pair of the package assumes.
"""
const COMPONENT_NAMES = ("CO2", "N2")

"""
    check_component_order(gas::Mocca.Gas) -> Mocca.Gas

`gas`, or an `ArgumentError` naming the components found if they are not
`("CO2", "N2")` in that order.
"""
function check_component_order(gas::Mocca.Gas)
    Tuple(gas.names) == COMPONENT_NAMES ||
        throw(ArgumentError("gas components must be (\"CO2\", \"N2\") in that order, got $(repr(gas.names))"))
    return gas
end

"""
    ldf_model(p::LDFParameters) -> Mocca.LinearDrivingForce

Mocca's linear driving force with k_i = (c_i/q*_i) 15 ε_p D_p / r_p² and D_p = D_m/τ′,
the ratio c_i/q*_i taken at the local state (U2 (a)); `p` gives ε_p (1), τ′ (1),
D_m (m² s⁻¹) and the particle radius r_p (m), passed to Mocca as the diameter 2 r_p.
Ref: [haghpanah2013, Eqs. (40), (41), (A.4); U2]
"""
function ldf_model(p::LDFParameters)
    return Mocca.LinearDrivingForce(; D_m = p.D_m, τ = p.τ_tort, ϵ_p = p.ε_p, d_p = 2 * p.r_p)
end

"""
    haghpanah2013_gas(p::Haghpanah2013Parameters) -> Mocca.Gas

The CO2/N2 gas: an ideal gas whose components both have the constant molar heat
capacity C_pg (J mol⁻¹ K⁻¹), with constant viscosity μ (Pa s) and molecular diffusivity
D_m (m² s⁻¹) of Table 3. Molar masses are Mocca's; with molar heat capacities and given
μ and D_m they enter no equation of the model (decision 4).
Ref: [haghpanah2013, Table 3; Eqs. (4), (6), (42), (54)]
"""
function haghpanah2013_gas(p::Haghpanah2013Parameters)
    c = p.column
    return Mocca.Gas(
        collect(COMPONENT_NAMES); thermodynamics = Mocca.IdealGasConstantCp([c.C_pg, c.C_pg]),
        viscosity = c.μ, diffusivity = c.D_m,
    )
end

"""
    haghpanah2013_adsorbent(p::Haghpanah2013Parameters; isotherm::Mocca.AbstractIsotherm = haghpanah2013_isotherm(p)) -> Mocca.Adsorbent

The zeolite 13X adsorbent: density ρ_s (kg m⁻³) and heat capacity C_ps (J kg⁻¹ K⁻¹),
the bed's particle diameter 2 r_p (m) of Eqs. (6), (42), and the LDF model of
`ldf_model(p.ldf)` (decision 9), with `isotherm` in the order (CO2, N2). The adsorbed
phase takes the gas heat capacity, which requires C_pa = C_pg (Table 3); an
`ArgumentError` is thrown otherwise.
Ref: [haghpanah2013, Table 3; Eqs. (4), (40), (41)]
"""
function haghpanah2013_adsorbent(p::Haghpanah2013Parameters; isotherm::Mocca.AbstractIsotherm = haghpanah2013_isotherm(p))
    c = p.column
    c.C_pa == c.C_pg || throw(
        ArgumentError(
            "C_pa must equal C_pg = $(c.C_pg) J mol⁻¹ K⁻¹, as the adsorbed phase takes the gas heat capacity, got $(c.C_pa) J mol⁻¹ K⁻¹",
        ),
    )
    return Mocca.Adsorbent(;
        isotherm, density = c.ρ_s, heat_capacity = c.C_ps, particle_diameter = d_p(c),
        particle_porosity = p.ldf.ε_p, tortuosity = p.ldf.τ_tort, adsorbed_heat_capacity = nothing,
        mass_transfer = ldf_model(p.ldf),
    )
end

"""
    haghpanah2013_column(c::ColumnParameters) -> Mocca.Column

The column of Table 3: length L, radii r_in and r_out (m), void fraction ε (1), axial
conductivity K_z (W m⁻¹ K⁻¹), wall density ρ_w (kg m⁻³), heat capacity C_pw
(J kg⁻¹ K⁻¹) and conductivity K_w (W m⁻¹ K⁻¹), heat transfer coefficients h_in, h_out
(W m⁻² K⁻¹) and ambient temperature T_a (K).
Ref: [haghpanah2013, Table 3; Eqs. (4), (5)]
"""
function haghpanah2013_column(c::ColumnParameters)
    return Mocca.Column(;
        length = c.L, radius = c.r_in, outer_radius = c.r_out, porosity = c.ε, axial_conductivity = c.K_z,
        wall = Mocca.Wall(; density = c.ρ_w, heat_capacity = c.C_pw, conductivity = c.K_w),
        inner_heat_transfer = c.h_in, outer_heat_transfer = c.h_out, ambient_temperature = c.T_a,
    )
end

"""
    haghpanah2013_flowsheet(p::Haghpanah2013Parameters, gas::Mocca.Gas, isotherm::Mocca.AbstractIsotherm, ncells::Integer, thermal::Mocca.AbstractThermalModel, devices::Tuple{Vararg{Tuple{Symbol, Symbol, Symbol}}}; boundaries::AbstractDict{Symbol} = Dict{Symbol, NamedTuple}()) -> Mocca.Flowsheet

A flowsheet of one bed of `ncells` cells with the `thermal` model, fed with `gas` of CO2
mole fraction y_feed at T_feed (K) and P_H (Pa), and the `devices` given as
`(name, role, port)`. The axial dispersion is that of Eq. (42) at the adsorption step's
interstitial velocity (Mocca's `dispersion_velocity = :adsorption`). A device named in
`boundaries` gets that entry as Mocca's `boundary` (a NamedTuple of any of `pressure`
(Pa), `temperature` (K), `composition` (1)), which is then not one of Mocca's default
boundaries; every other device gets the default boundary of its role.
Ref: [haghpanah2013, Table 3; Eq. (42); Sec. 7.1]
"""
function haghpanah2013_flowsheet(
        p::Haghpanah2013Parameters, gas::Mocca.Gas, isotherm::Mocca.AbstractIsotherm, ncells::Integer,
        thermal::Mocca.AbstractThermalModel, devices::Tuple{Vararg{Tuple{Symbol, Symbol, Symbol}}};
        boundaries::AbstractDict{Symbol} = Dict{Symbol, NamedTuple}(),
    )
    for name in keys(boundaries)
        any(device -> first(device) == name, devices) ||
            throw(ArgumentError("a boundary is given for $name, which is not a device of the flowsheet"))
    end
    check_component_order(gas)
    require_positive(:ncells, ncells, "")
    o = p.operating
    feed = Mocca.Feed(
        gas; composition = [o.y_feed, y_N2_feed(o)], temperature = p.column.T_feed, pressure = o.P_H,
    )
    fs = Mocca.Flowsheet(gas, feed)
    Mocca.add_bed!(fs, BED, haghpanah2013_adsorbent(p; isotherm), haghpanah2013_column(p.column); ncells, thermal)
    for (name, role, port) in devices
        Mocca.add_device!(fs, name, role; at = (BED, port), boundary = get(boundaries, name, nothing))
    end
    return fs
end

"""
    initial_bed(p::Haghpanah2013Parameters, P::Real) -> Dict{Symbol, Any}

Mocca's `initial_state` setting of a bed of pure N2 at the pressure `P` (Pa), at
T = T_w = T_feed = T_a (K), with the sorbent at equilibrium by the isotherm. Mocca
clamps the zero CO2 fraction and loading to its floors (D006).
Ref: [haghpanah2013, U3, U5]
"""
function initial_bed(p::Haghpanah2013Parameters, P::Real)
    # (y_CO2, y_N2) of a bed saturated with 100 % N2.
    pure_N2 = [0.0, 1.0]
    return Dict{Symbol, Any}(
        BED => (; pressure = P, temperature = p.column.T_feed, wall_temperature = p.column.T_a, composition = pure_N2),
    )
end

"""
    haghpanah2013_timestepping(max_dt::Real, first_dt::Real, keep_step_pattern::Bool) -> Mocca.TimeStepping

Mocca's time stepping: each stage starts with a step of `first_dt` (s), doubling up to
steps of at most `max_dt` (s); `keep_step_pattern` keeps the number of steps of each
stage when its duration changes. An `ArgumentError` names `max_dt` or `first_dt` and
its value in s unless 0 < `first_dt` ≤ `max_dt`.
"""
function haghpanah2013_timestepping(max_dt::Real, first_dt::Real, keep_step_pattern::Bool)
    require_positive(:max_dt, max_dt, "s")
    require_positive(:first_dt, first_dt, "s")
    first_dt <= max_dt ||
        throw(ArgumentError("first_dt must be at most max_dt = $(with_unit(max_dt, "s")), got $(with_unit(first_dt, "s"))"))
    return Mocca.TimeStepping(; max_dt, first_dt, keep_step_pattern)
end

"""
    breakthrough_process(p::Haghpanah2013Parameters; ncells::Integer, duration::Real, max_dt::Real, first_dt::Real = min(0.05, max_dt), keep_step_pattern::Bool = false, isotherm::Mocca.AbstractIsotherm = haghpanah2013_isotherm(p), gas::Mocca.Gas = haghpanah2013_gas(p)) -> Mocca.Process

The dynamic column breakthrough as a Mocca process of one adsorption step of `duration`
(s): an adiabatic column (h_in = h_out = 0) on `ncells` cells, fed at Z = 0 with the
interstitial velocity v_feed (m s⁻¹) of the feed (y_feed, T_feed, P_H), the product end
Z = 1 held at P_H (Pa) through a valve; initially pure N2 at P_H and T_feed in
equilibrium with the sorbent. Time steps of at most `max_dt` (s), each stage starting
with `first_dt` (s; Mocca's default min(0.05 s, `max_dt`)), and with
`keep_step_pattern` as in `Mocca.TimeStepping` (default `false`: the steps of a stage
follow its duration). The pumps and compressors of Mocca's own metrics take P_atm, η and γ.
Mocca discretises and integrates the model (D003, D004), and its feed imposes v_feed
through a volumetric flow rather than at the inlet face (D008). A backflow through the
product valve brings in Mocca's light product at T_feed, not the end cell's gas (D009).
Ref: [haghpanah2013, Sec. 7.1; Eqs. (8)-(14); U3]; D003; D004; D008; D009
"""
function breakthrough_process(
        p::Haghpanah2013Parameters; ncells::Integer, duration::Real, max_dt::Real,
        first_dt::Real = min(0.05, max_dt), keep_step_pattern::Bool = false,
        isotherm::Mocca.AbstractIsotherm = haghpanah2013_isotherm(p), gas::Mocca.Gas = haghpanah2013_gas(p),
    )
    require_positive(:duration, duration, "s")
    timestepping = haghpanah2013_timestepping(max_dt, first_dt, keep_step_pattern)
    o, e = p.operating, p.energy
    devices = ((FEED_DEVICE, :feed, :bottom), (PRODUCT_DEVICE, :product, :top))
    fs = haghpanah2013_flowsheet(p, gas, isotherm, ncells, Mocca.Adiabatic(), devices)
    cycle = Mocca.Cycle([Mocca.Adsorb(duration; velocity = o.v_feed, pressure = o.P_H)])
    return Mocca.Process(
        fs, cycle; timestepping,
        ambient_pressure = e.P_atm, pump_efficiency = e.η, heat_capacity_ratio = e.γ,
        initial_state = initial_bed(p, o.P_H),
    )
end

"""
The devices of the four-step cycle as `(name, role, port)`: the feed and the extract at
the bottom of the bed (Z = 0), the light product at the top (Z = 1).
"""
const CYCLE_DEVICES = ((FEED_DEVICE, :feed, :bottom), (PRODUCT_DEVICE, :product, :top), (EXTRACT_DEVICE, :extract, :bottom))

"""
    four_step_cycle(o::OperatingParameters, v_ads::Real) -> Mocca.Cycle

The four steps of the cycle with the durations t_press, t_ads, t_bd and t_evac (s) of
`o`: feed pressurisation at Z = 0 to P_H with Z = 1 closed, adsorption at the
interstitial feed velocity `v_ads` (m s⁻¹) with Z = 1 held at P_H, forward blowdown at
Z = 1 to P_I with Z = 0 closed, and reverse evacuation at Z = 0 to P_L with Z = 1 closed
(pressures in Pa).
Ref: [haghpanah2013, Secs. 7.6-7.9; Table 4; U5]
"""
function four_step_cycle(o::OperatingParameters, v_ads::Real)
    return Mocca.Cycle(
        [
            Mocca.Pressurise(o.t_press; to = o.P_H, device = FEED_DEVICE),
            Mocca.Adsorb(o.t_ads; velocity = v_ads, pressure = o.P_H, feed_device = FEED_DEVICE, outlet = PRODUCT_DEVICE),
            Mocca.Blowdown(o.t_bd; to = o.P_I, through = :top, device = PRODUCT_DEVICE),
            Mocca.Evacuate(o.t_evac; to = o.P_L, through = :bottom, device = EXTRACT_DEVICE),
        ],
    )
end

"""
    cycle_process(p::Haghpanah2013Parameters; ncells::Integer, max_dt::Real, first_dt::Real = min(0.05, max_dt), keep_step_pattern::Bool = false, isotherm::Mocca.AbstractIsotherm = haghpanah2013_isotherm(p), gas::Mocca.Gas = haghpanah2013_gas(p)) -> Mocca.Process

The four-step VSA cycle as a Mocca process on `ncells` cells, with the column wall:
feed pressurisation at Z = 0 to P_H with Z = 1 closed, adsorption at the interstitial
feed velocity v_feed (m s⁻¹) with Z = 1 held at P_H, forward blowdown at Z = 1 to P_I
with Z = 0 closed, and reverse evacuation at Z = 0 to P_L with Z = 1 closed, for
t_press, t_ads, t_bd and t_evac (s), with no idle time. The boundary pressures (Pa)
follow exponential ramps at λ (s⁻¹) from the start of each step. Initially pure N2 at
P_L, T = T_w = T_feed = T_a, in equilibrium with the sorbent. Time steps of at most
`max_dt` (s), each stage starting with `first_dt` (s; Mocca's default min(0.05 s,
`max_dt`)), and with `keep_step_pattern` as in `Mocca.TimeStepping` (default `false`).
The pumps and compressors of Mocca's own metrics take P_atm, η and γ.
Mocca discretises and integrates the model (D003, D004), and its adsorption feed imposes
v_feed through a volumetric flow rather than at the inlet face (D008). A backflow through
the extract or product valve brings in the feed gas or Mocca's light product at T_feed,
not the end cell's gas (D009).
Ref: [haghpanah2013, Secs. 7.5-7.9; Eqs. (57)-(59); Table 4; U5; U9; U11]; D003; D004; D008; D009
"""
function cycle_process(
        p::Haghpanah2013Parameters; ncells::Integer, max_dt::Real,
        first_dt::Real = min(0.05, max_dt), keep_step_pattern::Bool = false,
        isotherm::Mocca.AbstractIsotherm = haghpanah2013_isotherm(p), gas::Mocca.Gas = haghpanah2013_gas(p),
    )
    timestepping = haghpanah2013_timestepping(max_dt, first_dt, keep_step_pattern)
    o, e = p.operating, p.energy
    fs = haghpanah2013_flowsheet(p, gas, isotherm, ncells, Mocca.WithWall(), CYCLE_DEVICES)
    cycle = four_step_cycle(o, o.v_feed)
    return Mocca.Process(
        fs, cycle; timestepping, ramp_rate = o.λ,
        ambient_pressure = e.P_atm, pump_efficiency = e.η, heat_capacity_ratio = e.γ,
        initial_state = initial_bed(p, o.P_L),
    )
end
