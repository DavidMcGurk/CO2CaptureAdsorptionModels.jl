# Tests FO2-FO5 of docs/plans/mpc-official-runs.md, Sec. 2.2: the Newton steady state at a
# changed feed, `cycle_process(p, feed::FeedInput; …)`. FO1 is the frozen-path check run
# between the PR's base and head (tools/frozen_path_check.jl), reported with the PR; FO6
# (refusal of a node outside the bounds) is with the scripts that read a node from a
# config (test/haghpanah2013/feed_node.jl). Test IA5 (B) of
# docs/plans/mpc-official-runs-tests.md (item 2): the molar basis at a departed P_H through
# a FeedInput is the override's model. On N = 10 models of the plant fixture; nothing is
# written.
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using Test

@isdefined(plant_fixtures) || include("fixtures.jl")

if !@isdefined(FO_NODE)
    # A test node away from the design in both coordinates, inside the launch's feed range.
    const FO_NODE = (y_feed = 0.12, flow_factor = 0.8)
    # Newton's coarse grid of the launch design ([css] coarse_cells); the fixture's 10
    # cells are below it, so the check uses a threshold below 10 to make Mocca build one.
    const FO_COARSE_CELLS = 4
end

"""
    fo_process(p::Haghpanah2013Parameters; feed::Union{Nothing, FeedInput} = nothing) -> Mocca.Process

`cycle_process` of `p` at the plant fixture's numerics, at the design feed (`feed`
`nothing`) or at `feed`.
"""
function fo_process(p::Haghpanah2013Parameters; feed::Union{Nothing, FeedInput} = nothing)
    (; ncells, max_dt, first_dt) = PLANT_NUMERICS
    return feed === nothing ? cycle_process(p; ncells, max_dt, first_dt) : cycle_process(p, feed; ncells, max_dt, first_dt)
end

"""
    fo_port_fields(c::Mocca.PortCondition) -> Tuple

The numbers of a port condition for a bitwise comparison: the pressure's numbers (a ramp's
start, stop (Pa), λ (s⁻¹) and t0 (s), or the constant pressure), the temperature (K) and
the composition (1), with the pressure's type.
"""
function fo_port_fields(c::Mocca.PortCondition)
    P = c.pressure
    pressure = P isa Mocca.ExponentialRamp ? (P.start, P.stop, P.λ, P.t0) : (P,)
    return (typeof(P), pressure..., c.temperature, Tuple(c.composition))
end

"""
    fo_device_fields(settings::Any) -> Tuple

A device's settings in a stage, for a bitwise comparison: its law (type and fields) and
its port conditions (`fo_port_fields`).
"""
function fo_device_fields(settings::Any)
    law = (typeof(settings.law), (getfield(settings.law, f) for f in fieldnames(typeof(settings.law)))...)
    ports = Tuple((port, fo_port_fields(settings[port])) for port in (:inlet, :outlet) if haskey(settings, port))
    return (law, ports)
end

"""
    fo_stage_fields(stage::Mocca.Stage) -> Tuple

The name, duration (s) and, sorted by device, each device's `fo_device_fields` of
`stage`, for a bitwise comparison.
"""
function fo_stage_fields(stage::Mocca.Stage)
    devices = sort!(collect(keys(stage.settings)))
    return (stage.name, stage.duration, ((device, fo_device_fields(stage.settings[device])) for device in devices)...)
end

"""
    fo_boundaries(process::Mocca.Process) -> Vector

Every boundary port of the process's flowsheet network as `(device, port, fo_port_fields)`,
sorted by device and port.
"""
function fo_boundaries(process::Mocca.Process)
    boundaries = process.flowsheet.network.boundaries
    return sort!([(r.name, r.port, fo_port_fields(c)) for (r, c) in boundaries]; by = x -> (x[1], x[2]))
end

@testset "FO2: at the design feed, the node build equals the design build bitwise: stages, boundaries, AxialDispersion, coarse copy [official-runs plan Sec. 2.2]" begin
    (; p) = plant_fixtures()
    design = fo_process(p)
    node = fo_process(p; feed = nominal_feed(p))
    @test length(Mocca.stages(node)) == length(Mocca.stages(design))
    for (a, b) in zip(Mocca.stages(node), Mocca.stages(design))
        @test fo_stage_fields(a) == fo_stage_fields(b)
    end
    @test fo_boundaries(node) == fo_boundaries(design)
    @test node.parameters[BED][:AxialDispersion] == design.parameters[BED][:AxialDispersion]
    @test node.flowsheet.feed.composition == design.flowsheet.feed.composition
    @test node.flowsheet.feed.light_product == design.flowsheet.feed.light_product
    # Newton's coarse-grid start is built for both, with the same AxialDispersion.
    coarse_design, coarse_node = Mocca.Interface._coarse_copy(design, FO_COARSE_CELLS), Mocca.Interface._coarse_copy(node, FO_COARSE_CELLS)
    @test coarse_design !== nothing && coarse_node !== nothing
    @test coarse_node.parameters[BED][:AxialDispersion] == coarse_design.parameters[BED][:AxialDispersion]
end

@testset "FO3: at a node, D_L is the design value, the feed takes the node's composition and velocity, the extract and product keep theirs [official-runs plan Sec. 2.2; D012]" begin
    (; p) = plant_fixtures()
    o = p.operating
    feed = FeedInput(FO_NODE.y_feed, FO_NODE.flow_factor * o.v_feed)
    design = fo_process(p)
    node = fo_process(p; feed)
    @test node.parameters[BED][:AxialDispersion] == design.parameters[BED][:AxialDispersion]
    # A process built by Mocca's own dispersion at the node velocity would differ: the check can fail.
    @test design.parameters[BED][:AxialDispersion] != Mocca.Process(
        node.flowsheet, node.cycle; timestepping = node.timestepping, ramp_rate = o.λ,
    ).parameters[BED][:AxialDispersion]
    stages, design_stages = Mocca.stages(node), Mocca.stages(design)
    press, ads = stages[step_index(:press)], stages[step_index(:ads)]
    @test press.settings[FEED_DEVICE].inlet.composition == [FO_NODE.y_feed, 1 - FO_NODE.y_feed]
    @test ads.settings[FEED_DEVICE].inlet.composition == [FO_NODE.y_feed, 1 - FO_NODE.y_feed]
    @test ads.settings[FEED_DEVICE].law.rate == Mocca.interstitial_flow_rate(node.flowsheet[BED], feed.v_feed)
    # Every other port condition, and every valve law, is the design build's.
    for (a, b) in zip(stages, design_stages)
        for (device, settings) in b.settings
            device == FEED_DEVICE && (a === press || a === ads) && continue
            @test fo_device_fields(a.settings[device]) == fo_device_fields(settings)
        end
    end
    evac = stages[step_index(:evac)]
    @test evac.settings[EXTRACT_DEVICE].outlet.composition == design.flowsheet.feed.composition
    bd = stages[step_index(:bd)]
    @test bd.settings[PRODUCT_DEVICE].outlet.composition == design.flowsheet.feed.light_product
    @test Mocca.Interface._coarse_copy(node, FO_COARSE_CELLS) !== nothing
end

@testset "FO4: at a node, each compiled stage is the interface's whole-step segment stage under a constant FeedInput at the node [official-runs plan Sec. 2.2; D012; src/plant/stages.jl]" begin
    (; p) = plant_fixtures()
    o = p.operating
    feed = FeedInput(FO_NODE.y_feed, FO_NODE.flow_factor * o.v_feed)
    model = plant_model()
    node = fo_process(p; feed)
    decision = nominal_decision(p)
    for (k, step) in enumerate(CYCLE_STEPS)
        compiled = Mocca.stages(node)[k]
        duration = step_duration(o, step, decision)
        segment = segment_stage(model, CyclePosition(1, step, 0.0), duration, decision, feed)
        @test segment.name == compiled.name && segment.duration == compiled.duration
        @test Set(keys(segment.settings)) == Set(keys(compiled.settings))
        for (device, settings) in compiled.settings
            s = segment.settings[device]
            @test typeof(s.law) == typeof(settings.law)
            if settings.law isa Mocca.VolumetricFlow
                # The interface scales the design rate by v_feed/v_0; Mocca computes ε A v_feed.
                @test s.law.rate ≈ settings.law.rate rtol = 4 * eps(Float64)
            else
                @test s.law == settings.law
            end
            for port in (:inlet, :outlet)
                haskey(settings, port) || continue
                @test fo_port_fields(s[port]) == fo_port_fields(settings[port])
            end
        end
    end
end

@testset "FO5: at a node, the metrics take the node's velocity and composition at the feed, and v_0, Pe and D_L of the design [official-runs plan Sec. 2.2; haghpanah2013, Eqs. (14), (36), (42); D012]" begin
    (; p) = plant_fixtures()
    o, c = p.operating, p.column
    feed = FeedInput(FO_NODE.y_feed, FO_NODE.flow_factor * o.v_feed)
    node = fo_process(p; feed)
    steps = Mocca.simulate(node; nonlinear_tolerance = PLANT_NUMERICS.nonlinear_tolerance)
    ncells = PLANT_NUMERICS.ncells
    common = Module(gensym(:fo5))
    Base.include(common, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "common", "haghpanah2013.jl"))
    call = (name::Symbol, args...; kwargs...) -> Base.invokelatest(getfield(common, name), args...; kwargs...)
    CCAM = CO2CaptureAdsorptionModels
    at_node = call(:cycle_performance, steps, node, p, ncells; feed)
    at_design = call(:cycle_performance, steps, node, p, ncells)
    header = getfield(common, :PERFORMANCE_HEADER)
    column = (name::AbstractString) -> findfirst(==(name), header)
    # E_ads of Eq. (67) with Q = ε A v_feed at the node and the inlet face pressure of Eq. (36) at it.
    feed_record = device_record(steps, node, FEED_DEVICE)
    ads = restrict(feed_record, step_windows(o).ads...)
    k_ads = searchsortedfirst.(Ref(feed_record.t), ads.t)
    P_1 = [steps.states[k][BED][:Pressure][1] for k in k_ads]
    Q = fill(c.ε * CCAM.A(c) * feed.v_feed, length(k_ads))
    expected = E_ads(Q, inlet_face_pressure.(P_1, feed.v_feed, ncells, Ref(c)), ads.Δt, p.energy)
    @test at_node[column("E_ads_J")] == expected
    @test at_design[column("E_ads_J")] != expected
    # The moles do not depend on the metric's feed: Mocca's records.
    @test at_node[column("n_CO2_ads_mol")] == at_design[column("n_CO2_ads_mol")]
    # The paper's face values in adsorption at the feed end.
    series = call(:bed_end_series, steps, node, p, :ads, FEED_DEVICE; feed)
    @test all(==(feed.v_feed), series.v)
    vbar = series.v ./ CCAM.v_0(p)
    @test CCAM.v_0(p) == o.v_feed
    for i in 1:2
        y_in = (feed.y_feed, 1 - feed.y_feed)[i]
        @test series.y[i, :] == danckwerts_face_y.(series.y_end[i, :], y_in, vbar, CCAM.Pe(p), 1 / ncells)
    end
    design_series = call(:bed_end_series, steps, node, p, :ads, FEED_DEVICE)
    @test design_series.y != series.y
end

@testset "IA5 (B): molar basis at a departed P_H through FeedInput(y, v P_H,nom/P_H): each whole-step segment stage is the compiled stage of cycle_process(p_dep, FeedInput), D_L the design value [plan Sec. 6.2 B, Needed later; D012; FO4]" begin
    (; p) = plant_fixtures()
    (; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance) = PLANT_NUMERICS
    # P_H factors (test inputs): 2.0, dyadic, so v' = v/2 and the interface's
    # rate (v'/v) equals Mocca's eps v' A bitwise; 1.05, the FO4 comparison.
    @testset "P_H factor $factor" for (factor, rtol) in ((2.0, 0.0), (1.05, 4 * eps(Float64)))
        p_dep, _ = apply_departures(p, [(:operating, :P_H) => factor])
        o = p_dep.operating
        # The nominal molar rate at the feed pressure held: v' = v (P_H,nom / P_H), ratio first (ID6).
        feed = FeedInput(o.y_feed, o.v_feed * (p.operating.P_H / o.P_H))
        model = cycle_model(
            p_dep; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator = :fresh, bounds = plant_bounds(p_dep),
        )
        node = fo_process(p_dep; feed)
        @test node.parameters[BED][:AxialDispersion] == fo_process(p_dep).parameters[BED][:AxialDispersion]
        @test node.parameters[BED][:AxialDispersion] == fo_process(p).parameters[BED][:AxialDispersion]
        @test model.process.parameters[BED][:AxialDispersion] == node.parameters[BED][:AxialDispersion]
        @test node.flowsheet.feed.composition == fo_process(p_dep).flowsheet.feed.composition
        decision = nominal_decision(p_dep)
        for (k, step) in enumerate(CYCLE_STEPS)
            compiled = Mocca.stages(node)[k]
            duration = step_duration(o, step, decision)
            segment = segment_stage(model, CyclePosition(1, step, 0.0), duration, decision, feed)
            @test segment.name == compiled.name && segment.duration == compiled.duration
            @test Set(keys(segment.settings)) == Set(keys(compiled.settings))
            for (device, settings) in compiled.settings
                s = segment.settings[device]
                @test typeof(s.law) == typeof(settings.law)
                if settings.law isa Mocca.VolumetricFlow
                    if iszero(rtol)
                        @test s.law.rate === settings.law.rate
                    else
                        @test s.law.rate ≈ settings.law.rate rtol = rtol
                    end
                else
                    @test s.law == settings.law
                end
                for port in (:inlet, :outlet)
                    haskey(settings, port) || continue
                    @test fo_port_fields(s[port]) == fo_port_fields(settings[port])
                end
            end
        end
    end
end
