# Tests PI4-PI8, PI10, PI11, PI13 (a), (c)-(e), PI14, PI15 and PI40 of
# docs/plans/mpc-interface-and-training-data.md, Sec. 4: segment stages, the step layout,
# incomplete calls, breaks inside a step, run-time decisions, feed changes, the simulator
# mode, the task guard and the one decision per cycle of the plant interface (W2, W3). On N = 10 models of the shared
# fixture's type; nothing is written. PI9 is a report, not a test, and is not here.
#
# Not written yet: PI5's short-remainder cases, whose rule is still open.
using CO2CaptureAdsorptionModels
using Mocca: Mocca

@isdefined(plant_fixtures) || include("fixtures.jl")

if !@isdefined(PLANT_BREAK_RUNS)
    # Relative tolerance on a boundary port pressure and on the feed's volumetric rate:
    # Mocca's port and device-law equations converge to 1e-3 × the nonlinear tolerance
    # (Mocca 27b7e6d, src/devices/device.jl:29).
    const PLANT_PORT_RTOL = 1.0e-3 * PLANT_NUMERICS.nonlinear_tolerance
    # Break time (s) of PI7 and PI8 in every step: a multiple of `max_dt` past the doubling
    # phase, so on the step grid and exact in Float64. A test input.
    const PLANT_BREAK_TIME = 4.0
    # Step-layout inputs (s) of PI5 whose grid points are all exact in Float64.
    const DYADIC_LAYOUT = (max_dt = 1.0, first_dt = 2.0^-4, min_dt = 2.0^-6)
    const PLANT_BREAK_RUNS = Ref{Union{Nothing, NamedTuple}}(nothing)
end

"""
    thrown_message(f::Function, exception::Type{<:Exception}) -> Union{String, Nothing}

The message of the `exception` that calling `f` throws, or `nothing` if it throws
nothing. Any other exception is rethrown.
"""
function thrown_message(f::Function, exception::Type{<:Exception})
    try
        f()
        return nothing
    catch caught
        caught isa exception ? (return sprint(showerror, caught)) : rethrow()
    end
end

"""
    thrown_exception(f::Function) -> Any

What calling `f` throws, or `nothing` if it throws nothing.
"""
function thrown_exception(f::Function)
    try
        f()
        return nothing
    catch caught
        return caught
    end
end

"""
    take_accepted!(rows::AbstractVector) -> Vector{Float64}

The lengths (s) of the accepted ministeps a hook of test/plant/fixtures.jl has pushed
onto `rows`, which is emptied.
"""
function take_accepted!(rows::AbstractVector)
    accepted = Float64[row.dt for row in rows if row.success]
    empty!(rows)
    return accepted
end

"""
    split_ministeps(dt::AbstractVector{<:Real}, records::AbstractVector{<:SegmentRecord}) -> Vector{Vector{Float64}}

The accepted ministep lengths `dt` (s) of consecutive segments divided among their
`records`, each taking as many as it holds ministeps.
"""
function split_ministeps(dt::AbstractVector{<:Real}, records::AbstractVector{<:SegmentRecord})
    stops = cumsum([length(record.dt) for record in records])
    starts = [1; stops[1:(end - 1)] .+ 1]
    return [Float64[dt[k] for k in a:min(b, length(dt))] for (a, b) in zip(starts, stops)]
end

"""
    next_step_start(cycle::Integer, step::Symbol) -> CyclePosition

The start of the step that follows `step` of cycle `cycle`: the canonical form of that
step's end.
"""
function next_step_start(cycle::Integer, step::Symbol)
    k = step_index(step)
    return k == length(CYCLE_STEPS) ? CyclePosition(cycle + 1, first(CYCLE_STEPS), 0.0) : CyclePosition(cycle, CYCLE_STEPS[k + 1], 0.0)
end

"""
    model_grid(model::CycleModel, t_start::Real, t_end::Real) -> Vector{<:Real}

`step_grid` of the segment (`t_start`, `t_end`] (s, step-local) with the model's numerics.
"""
function model_grid(model::CycleModel, t_start::Real, t_end::Real)
    (; max_dt, first_dt, min_dt) = model.numerics
    return step_grid(t_start, t_end; max_dt, first_dt, min_dt)
end

"""
    whole_stage(model::CycleModel, step::Symbol, decision::CycleDecision, feed::FeedInput) -> Mocca.Stage

The segment stage of the whole of `step`, from elapsed = 0 over the step's duration.
"""
function whole_stage(model::CycleModel, step::Symbol, decision::CycleDecision, feed::FeedInput)
    duration = step_duration(model.p.operating, step, decision)
    return segment_stage(model, CyclePosition(1, step, 0.0), duration, decision, feed)
end

"""
    pressure_fields(pressure::Any) -> Tuple

The numbers of a port pressure: `(start, stop, λ, t0)` of a `Mocca.ExponentialRamp`
(Pa, Pa, s⁻¹, s), or the constant pressure itself (Pa).
"""
function pressure_fields(pressure::Any)
    pressure isa Mocca.ExponentialRamp || return (pressure,)
    return (pressure.start, pressure.stop, pressure.λ, pressure.t0)
end

"""
    stage_compositions(stage::Mocca.Stage) -> Vector{Pair{Tuple{Symbol, Symbol}, Any}}

`(device, port) => composition` for every port condition of `stage`, sorted by device
and port.
"""
function stage_compositions(stage::Mocca.Stage)
    found = Pair{Tuple{Symbol, Symbol}, Any}[]
    for (device, settings) in stage.settings, port in (:inlet, :outlet)
        haskey(settings, port) && push!(found, (device, port) => settings[port].composition)
    end
    return sort!(found; by = first)
end

"""
    test_stage_equals(stage::Mocca.Stage, compiled::Mocca.Stage) -> Nothing

Tests that `stage` equals `compiled` exactly: name, duration (s), the devices set, each
device's law as a whole, and each port condition's pressure numbers, temperature (K) and
composition values one by one.
"""
function test_stage_equals(stage::Mocca.Stage, compiled::Mocca.Stage)
    @test stage.name == compiled.name
    @test stage.duration == compiled.duration
    @test Set(keys(stage.settings)) == Set(keys(compiled.settings))
    for (device, expected) in compiled.settings
        haskey(stage.settings, device) || continue
        actual = stage.settings[device]
        @test Set(keys(actual)) == Set(keys(expected))
        @test typeof(actual.law) == typeof(expected.law)
        @test actual.law == expected.law
        for port in (:inlet, :outlet)
            (haskey(expected, port) && haskey(actual, port)) || continue
            a, e = actual[port], expected[port]
            @test typeof(a.pressure) == typeof(e.pressure)
            @test length(pressure_fields(a.pressure)) == length(pressure_fields(e.pressure))
            for (x, y) in zip(pressure_fields(a.pressure), pressure_fields(e.pressure))
                @test x == y
            end
            @test a.temperature == e.temperature
            @test length(a.composition) == length(e.composition)
            for (x, y) in zip(a.composition, e.composition)
                @test x == y
            end
        end
    end
    return nothing
end

"""
    boundary_ramp(o::OperatingParameters, step::Symbol, P_I::Real) -> NamedTuple

`(; device, port, P_start, P_end)` of the valve step `step`: the device whose boundary
port carries the ramp, the `DeviceRecord` field of that port, and the pressures (Pa) the
ramp starts from and tends to. Pressurisation: P_L to P_H at the feed inlet (Eq. (57));
blowdown: P_H to `P_I` at the product outlet (Eq. (58)); evacuation: `P_I` to P_L at the
extract outlet (Eq. (59)); `P_I` is the cycle's intermediate pressure, the one chosen at
run time under D011.
Ref: [haghpanah2013, Eqs. (57)-(59); U11 (a)]; D011
"""
function boundary_ramp(o::OperatingParameters, step::Symbol, P_I::Real)
    step == :press && return (; device = FEED_DEVICE, port = :P_in, P_start = o.P_L, P_end = o.P_H)
    step == :bd && return (; device = PRODUCT_DEVICE, port = :P_out, P_start = o.P_H, P_end = P_I)
    step == :evac && return (; device = EXTRACT_DEVICE, port = :P_out, P_start = P_I, P_end = o.P_L)
    throw(ArgumentError("step must be one of :press, :bd, :evac, got $step"))
end

"""
    test_boundary_follows_ramp(record::SegmentRecord, o::OperatingParameters, P_I::Real, dt::AbstractVector{<:Real}) -> Nothing

Tests that the boundary pressure of the valve step of `record` equals the closed form
`P_end + (P_start - P_end) exp(-λ t)` after every ministep, with `t` the record's start
in the step plus the accumulated accepted ministep lengths `dt` (s) and the ramp of
`boundary_ramp(o, record.step, P_I)`.
Ref: [haghpanah2013, Eqs. (57)-(59); U11 (a)]; D011
"""
function test_boundary_follows_ramp(record::SegmentRecord, o::OperatingParameters, P_I::Real, dt::AbstractVector{<:Real})
    ramp = boundary_ramp(o, record.step, P_I)
    observed = getfield(device_record(record, ramp.device), ramp.port)
    @test !isempty(observed)
    @test length(observed) == length(dt)
    if length(observed) == length(dt)
        expected = ramp_pressure.(ramp.P_start, ramp.P_end, o.λ, record.t_start .+ cumsum(dt))
        @test all(isapprox.(observed, expected; rtol = PLANT_PORT_RTOL))
    end
    return nothing
end

"""
    closed_device_steps() -> Vector{Tuple{Symbol, Symbol}}

The (device, step) pairs in which the device is closed: every pair except the feed
device in pressurisation and adsorption, the product device in adsorption and blowdown
and the extract device in evacuation.
"""
function closed_device_steps()
    open = (
        (FEED_DEVICE, :press), (FEED_DEVICE, :ads), (PRODUCT_DEVICE, :ads), (PRODUCT_DEVICE, :bd),
        (EXTRACT_DEVICE, :evac),
    )
    return [(device, step) for device in PLANT_DEVICES for step in CYCLE_STEPS if !((device, step) in open)]
end

"""
    break_run(model::CycleModel, rows::AbstractVector, state::PlantState, step::Symbol, t_break::Real) -> NamedTuple

One step of cycle 1 at the fixture's nominal decision and feed, from `state` at the
step's start, simulated on `model` three times: `whole`, one call over the whole step
(raw steps) with its record `whole_record`; `head`, a segment up to `t_break` (s); and
`tail`, the records of the rest from the head's returned state. With the states and
positions each returned, and `dt_whole`, `dt_head`, `dt_tail`, the accepted ministep
lengths (s) of each call read from `rows`, which the model's hook fills.
"""
function break_run(model::CycleModel, rows::AbstractVector, state::PlantState, step::Symbol, t_break::Real)
    (; decision, feed) = plant_fixtures()
    start = CyclePosition(1, step, 0.0)
    D = step_duration(model.p.operating, step, decision)
    empty!(rows)
    whole = CO2CaptureAdsorptionModels.simulate_segment(model, state, start, D, decision, feed)
    dt_whole = take_accepted!(rows)
    whole_record = CO2CaptureAdsorptionModels.segment_record(model, start, D, whole, decision, feed)
    head_state, head_position, head = advance(model, state, start, t_break, decision, feed)
    dt_head = take_accepted!(rows)
    tail_state, tail_position, tail = advance_to(model, head_state, head_position, next_step_start(1, step), decision, feed)
    dt_tail = take_accepted!(rows)
    return (;
        model, step, t_break, D, state, whole, whole_record, dt_whole, head_state, head_position, head, dt_head,
        tail_state, tail_position, tail, dt_tail,
    )
end

"""
    plant_break_runs() -> NamedTuple

`fresh` and `reused`: for each simulator mode, the `break_run` of each of the four steps
at `PLANT_BREAK_TIME`, from the fixture's state at the start of that step, on one model
of that mode with the fixture's numerics. Simulated on the first call, then returned
from memory.
"""
function plant_break_runs()
    if PLANT_BREAK_RUNS[] === nothing
        (; states) = plant_fixtures()
        by_mode = map((:fresh, :reused)) do simulator
            rows = NamedTuple[]
            model = plant_model(; simulator, post_ministep_hook = recording_hook(rows))
            map(step -> break_run(model, rows, states[step_index(step)], step, PLANT_BREAK_TIME), CYCLE_STEPS)
        end
        PLANT_BREAK_RUNS[] = (; fresh = by_mode[1], reused = by_mode[2])
    end
    return PLANT_BREAK_RUNS[]
end

"""
    reference_segment(model::CycleModel) -> Tuple{PlantState, CyclePosition, SegmentRecord}

`advance` of the first 4 s of the pressurisation of cycle 1 from the fixture's initial
state, at the nominal decision and feed: the segment PI14 repeats.
"""
function reference_segment(model::CycleModel)
    (; state0, decision, feed) = plant_fixtures()
    return advance(model, state0, CyclePosition(1, :press, 0.0), 4.0, decision, feed)
end

"""
    unrelated_segment(model::CycleModel) -> Tuple{PlantState, CyclePosition, SegmentRecord}

`advance` of the first 3 s of the adsorption of cycle 1 from the fixture's state at the
end of pressurisation: another step, state and length than `reference_segment`.
"""
function unrelated_segment(model::CycleModel)
    (; states, decision, feed) = plant_fixtures()
    return advance(model, states[2], CyclePosition(1, :ads, 0.0), 3.0, decision, feed)
end

"""
    same_segment(a::Tuple, b::Tuple) -> Bool

Whether two `advance` results hold bitwise the same state, devices included, the same
position and the same ministep lengths.
"""
function same_segment(a::Tuple, b::Tuple)
    return bitwise_equal(a[1], b[1]) && a[2] == b[2] && a[3].dt == b[3].dt
end

@testset "PI4: segment stages at nominal decisions and elapsed = 0 equal Mocca's compiled stages; feed rate; D_L [frozen path cycle_process; plan Secs. 2.3, 2.5; haghpanah2013, Eq. (42)]" begin
    (; p, model, decision, feed) = plant_fixtures()
    # The frozen path: the stages Mocca compiled for the shared fixture's own Process,
    # built by `cycle_process` independently of the model's.
    frozen = haghpanah2013_fixtures().cycle_process
    compiled = Mocca.stages(frozen)
    @test length(compiled) == length(CYCLE_STEPS)
    @testset "$step" for step in CYCLE_STEPS
        test_stage_equals(whole_stage(model, step, decision, feed), compiled[step_index(step)])
    end
    # The flow law of the adsorption feed at the nominal feed: Mocca's own rate, bitwise.
    law = whole_stage(model, :ads, decision, feed).settings[FEED_DEVICE].law
    @test law isa Mocca.VolumetricFlow
    @test law.rate == compiled[step_index(:ads)].settings[FEED_DEVICE].law.rate
    # D_L of the model's Process: the frozen path's, exactly, and the parameter set's.
    D_L_model = only(model.process.parameters[BED][:AxialDispersion])
    @test D_L_model == only(frozen.parameters[BED][:AxialDispersion])
    # rtol 1e-12: Eq. (42), one sum of two products, in another operation order; a few ulp.
    @test isapprox(D_L_model, CO2CaptureAdsorptionModels.D_L(model.p); rtol = 1.0e-12)
end

@testset "PI5: step layout P3, segment_steps and step_grid [plan Sec. 2.3, question 3; D004]" begin
    (; max_dt, first_dt, min_dt) = DYADIC_LAYOUT

    @testset "the grid of a step: doubling steps, then multiples of max_dt" begin
        # first_dt = 2⁻⁴ s doubles to 1/8, 1/4, 1/2 s; the next step would be max_dt = 1 s,
        # so the doubling points end at 15/16 s and the multiples of 1 s follow. Exact.
        @test step_grid(0.0, 5.0; max_dt, first_dt, min_dt) == [1 / 16, 3 / 16, 7 / 16, 15 / 16, 1.0, 2.0, 3.0, 4.0, 5.0]
        # Its steps, 1/16, 1/8, 1/4, 1/2, 1/16, 1, ... s, are refused as one call's list
        # (1 s after 1/16 s; testset "a report step more than 10 times ..." below).
        # max_dt = 1/2 s, first_dt = 1/8 s: doubling points 1/8 and 3/8 s, then multiples of 1/2 s.
        @test step_grid(0.0, 2.0; max_dt = 0.5, first_dt = 0.125, min_dt) == [0.125, 0.375, 0.5, 1.0, 1.5, 2.0]
        # first_dt = max_dt: the multiples alone.
        @test step_grid(0.0, 3.0; max_dt = 1.0, first_dt = 1.0, min_dt) == [1.0, 2.0, 3.0]
        # first_dt = 0.05 s, the fixture's: the doubling points are the sums of 0.05, 0.1,
        # 0.2, 0.4, 0.8 s taken left to right, t += h as Mocca's schedule.jl:77-82 does
        # (cumsum adds pairwise and differs in the last bit of the fourth point); the sixth
        # step would be max_dt, so 2 s follows 1.55 s.
        doubling = accumulate(+, [0.05, 0.1, 0.2, 0.4, 0.8])
        @test step_grid(0.0, 4.0; max_dt = 1.0, first_dt = 0.05, min_dt) == [doubling; 2.0; 3.0; 4.0]
    end

    @testset "any cut of a step into segments gives the same grid points" begin
        grid = step_grid(0.0, 5.0; max_dt, first_dt, min_dt)
        pieces = (cuts::Vector{Float64}) -> reduce(
            vcat, [step_grid(a, b; max_dt, first_dt, min_dt) for (a, b) in zip([0.0; cuts], [cuts; 5.0])],
        )
        # Cuts on grid points: the same points, bitwise.
        @test pieces([3 / 16, 15 / 16, 1.0, 3.0]) == grid
        # Cuts at least min_dt from every grid point: the grid points and the cuts.
        off_grid = [1 / 32, 1 / 4, 2.5, 4.75]
        @test pieces(off_grid) == sort([grid; off_grid])
        # The fixture's first_dt: cuts on an accumulated doubling point and on a multiple.
        decimal = (a::Float64, b::Float64) -> step_grid(a, b; max_dt = 1.0, first_dt = 0.05, min_dt)
        @test [decimal(0.0, 0.05 + 0.1); decimal(0.05 + 0.1, 2.0); decimal(2.0, 4.0)] == decimal(0.0, 4.0)
    end

    @testset "a boundary off the grid ends and starts a segment on its own time" begin
        @test step_grid(0.0, 2.5; max_dt, first_dt, min_dt) == [1 / 16, 3 / 16, 7 / 16, 15 / 16, 1.0, 2.0, 2.5]
        @test segment_steps(2.5, 5.0; max_dt, first_dt, min_dt) == [0.5, 1.0, 1.0]
        # No grid point inside the segment: one step.
        @test step_grid(2.25, 2.75; max_dt, first_dt, min_dt) == [2.75]
        @test segment_steps(2.25, 2.75; max_dt, first_dt, min_dt) == [0.5]
    end

    @testset "steps from $t_start s to $t_end s: positive, at most max_dt, summing to the duration" for (t_start, t_end) in
        ((0.0, 15.0), (0.0, 17.3), (4.0, 17.3), (0.3, 0.7))
        numerics = (max_dt = PLANT_NUMERICS.max_dt, first_dt = PLANT_NUMERICS.first_dt, min_dt = PLANT_NUMERICS.min_dt)
        grid = step_grid(t_start, t_end; numerics...)
        steps = segment_steps(t_start, t_end; numerics...)
        @test last(grid) == t_end
        @test steps == diff([t_start; grid])
        @test all(>(0), steps)
        @test all(<=(numerics.max_dt), steps)
        # The fixture's layout keeps every step within Jutul's growth limit of 10.
        @test all(k -> steps[k] <= 10 * steps[k - 1], 2:length(steps))
        # n differences of grid times and n additions, each rounded at the scale of t_end.
        @test abs(sum(steps) - (t_end - t_start)) <= length(steps) * eps(t_end)
    end

    @testset "a report step more than 10 times the one before it in one call is refused, naming both steps [Jutul timestep_max_increase; plan Sec. 11]" begin
        # Jutul clamps a report step's first ministep to timestep_max_increase = 10 times
        # the call's last ministep before it (Jutul 1svOo, src/simulator/timesteps.jl:18-20; config.jl:48).
        refused = (t_start::Real, t_end::Real, layout::NamedTuple) -> thrown_message(() -> segment_steps(t_start, t_end; layout...), ArgumentError)
        fixture = (max_dt = PLANT_NUMERICS.max_dt, first_dt = PLANT_NUMERICS.first_dt, min_dt = PLANT_NUMERICS.min_dt)
        @test fixture.max_dt == 1.0 && fixture.first_dt == 0.05 * fixture.max_dt

        # The dyadic layout's whole step: 1 s after the remainder 1/16 s to the grid.
        message = refused(0.0, 5.0, DYADIC_LAYOUT)
        @test message !== nothing && occursin("$(1 / 16) s", message) && occursin("1.0 s", message)

        # A segment starting off the grid, 1/16 s before the fixture layout's grid point 2 s.
        @test step_grid(1.9375, 4.0; fixture...) == [2.0, 3.0, 4.0]
        message = refused(1.9375, 4.0, fixture)
        @test message !== nothing && occursin("0.0625 s", message) && occursin("1.0 s", message)
        # One ulp before 2 s: the short first step cannot be merged within max_dt.
        t_start = prevfloat(2.0)
        message = refused(t_start, 4.0, fixture)
        @test message !== nothing && occursin("$(2.0 - t_start) s", message) && occursin("1.0 s", message)

        # Exactly 10 times is accepted, as Jutul takes it whole. max_dt = 5/8 s, first_dt =
        # 1/16 s: doubling points 1/16, 3/16, 7/16, 15/16 s, then multiples of 5/8 s. Exact.
        tenfold = (max_dt = 0.625, first_dt = 2.0^-4, min_dt = 2.0^-6)
        @test segment_steps(1.1875, 2.5; tenfold...) == [0.0625, 0.625, 0.625]
        message = refused(1.21875, 2.5, tenfold)
        @test message !== nothing && occursin("0.03125 s", message) && occursin("0.625 s", message)

        # The fixture's layout, first_dt = 0.05 × max_dt, is accepted over a whole step.
        @testset "first_dt = 0.05 × max_dt, max_dt = $max_dt s" for max_dt in (1.0, 0.5)
            steps = segment_steps(0.0, 15.0; max_dt, first_dt = 0.05 * max_dt, min_dt = fixture.min_dt)
            @test all(k -> steps[k] <= 10 * steps[k - 1], 2:length(steps))
        end
    end

    @testset "$(nameof(layout)) refuses its inputs, naming the key and the value in s" for layout in (segment_steps, step_grid)
        @testset "duration = $(t_end - t_start) s" for (t_start, t_end) in ((1.0, 1.0), (2.0, 1.0))
            message = thrown_message(() -> layout(t_start, t_end; max_dt, first_dt, min_dt), ArgumentError)
            @test message !== nothing && occursin("duration", message) && occursin("$(t_end - t_start) s", message)
        end
        message = thrown_message(() -> layout(-1.0, 1.0; max_dt, first_dt, min_dt), ArgumentError)
        @test message !== nothing && occursin("t_start", message) && occursin("-1.0 s", message)
        # max_dt above 1 s (plan Sec. 2.1, item 4; D004).
        @testset "max_dt = $too_long s" for too_long in (nextfloat(1.0), 1.5)
            message = thrown_message(() -> layout(0.0, 5.0; max_dt = too_long, first_dt, min_dt), ArgumentError)
            @test message !== nothing && occursin("max_dt", message) && occursin("$too_long s", message)
        end
        message = thrown_message(() -> layout(0.0, 5.0; max_dt, first_dt = 0.0, min_dt = 0.0), ArgumentError)
        @test message !== nothing && occursin("first_dt", message) && occursin("0.0 s", message)
        message = thrown_message(() -> layout(0.0, 5.0; max_dt, first_dt, min_dt = -1.0), ArgumentError)
        @test message !== nothing && occursin("min_dt", message) && occursin("-1.0 s", message)
        @test_throws ArgumentError layout(0.0, 5.0; max_dt = 0.5, first_dt = 1.0, min_dt)
        @test_throws ArgumentError layout(0.0, 5.0; max_dt, first_dt, min_dt = 2 * first_dt)
    end

    @testset "the model refuses max_dt above 1 s, Mocca's initial_dt" begin
        (; p) = plant_fixtures()
        @test CO2CaptureAdsorptionModels.MAX_REPORT_STEP == MOCCA_INITIAL_DT
        message = thrown_message(ArgumentError) do
            cycle_model(
                p; ncells = PLANT_NUMERICS.ncells, max_dt = 2.0, first_dt = PLANT_NUMERICS.first_dt,
                min_dt = PLANT_NUMERICS.min_dt, nonlinear_tolerance = PLANT_NUMERICS.nonlinear_tolerance,
                simulator = :fresh, bounds = plant_bounds(p),
            )
        end
        @test message !== nothing && occursin("max_dt", message) && occursin("2.0 s", message)

        # max_dt is checked before the whole-step list is built, so the error names it.
        @testset "max_dt = $max_dt s" for max_dt in (0.0, -1.0)
            message = thrown_message(ArgumentError) do
                cycle_model(
                    p; ncells = PLANT_NUMERICS.ncells, max_dt, first_dt = PLANT_NUMERICS.first_dt,
                    min_dt = PLANT_NUMERICS.min_dt, nonlinear_tolerance = PLANT_NUMERICS.nonlinear_tolerance,
                    simulator = :fresh, bounds = plant_bounds(p),
                )
            end
            @test message !== nothing && occursin("max_dt = $max_dt s", message)
        end
    end

    @testset "the model refuses numerics whose whole-step list breaks the 10× rule, naming first_dt and max_dt [Jutul timestep_max_increase; plan Sec. 11; sheet question 11]" begin
        (; p) = plant_fixtures()
        (; ncells, nonlinear_tolerance) = PLANT_NUMERICS
        build = (layout::NamedTuple) -> cycle_model(
            p; ncells, layout..., nonlinear_tolerance, simulator = :fresh, bounds = plant_bounds(p),
        )

        # The dyadic layout, max_dt = 1 s, first_dt = 1/16 s: 1 s after the remainder 1/16 s.
        message = thrown_message(() -> build(DYADIC_LAYOUT), ArgumentError)
        @test message !== nothing
        @testset "names $text" for text in ("first_dt", "0.0625 s", "max_dt", "1.0 s")
            @test message !== nothing && occursin(text, message)
        end

        # The fixture's layout and first_dt = 0.05 × max_dt at max_dt = 0.5 s build.
        fixture = (max_dt = PLANT_NUMERICS.max_dt, first_dt = PLANT_NUMERICS.first_dt, min_dt = PLANT_NUMERICS.min_dt)
        @test build(fixture) isa CycleModel
        @test build((max_dt = 0.5, first_dt = 0.025, min_dt = fixture.min_dt)) isa CycleModel

        # Exactly 10 times builds. max_dt = 5/8 s, first_dt = 3/16 s: grid points 3/16 and
        # 9/16 s, then 5/8 s, so steps of 1/16 s and 5/8 s follow each other. Exact.
        tenfold = (max_dt = 0.625, first_dt = 0.1875, min_dt = fixture.min_dt)
        @test step_grid(0.0, 2.5; tenfold...)[1:3] == [0.1875, 0.5625, 0.625]
        @test segment_steps(0.0, 2.5; tenfold...)[3:4] == [0.0625, 0.625]
        @test build(tenfold) isa CycleModel

        # The last doubling point between max_dt and 2 max_dt: max_dt = 1 s, first_dt =
        # 63/1024 s, last point 1953/1024 s, then 95/1024 s and 1 s steps. Exact. The break
        # lies beyond 2 max_dt, so it is found only by a list that reaches past it.
        late = (max_dt = 1.0, first_dt = 63 / 1024, min_dt = fixture.min_dt)
        grid = step_grid(0.0, 4.0; late...)
        @test 1953 / 1024 in grid
        @test diff([0.0; grid])[(end - 2):end] == [95 / 1024, 1.0, 1.0]
        message = thrown_message(() -> build(late), ArgumentError)
        @test message !== nothing && occursin("first_dt", message) && occursin("max_dt", message)
    end
end

@testset "PI6: a call that does not complete throws IncompleteSegment and returns nothing [plan Sec. 2.1, item 5; Sec. 2.3]" begin
    (; state0, decision, feed, ministeps) = plant_fixtures()
    start = CyclePosition(1, :press, 0.0)
    (; max_dt, first_dt, min_dt) = PLANT_NUMERICS
    requested = segment_steps(0.0, 4.0; max_dt, first_dt, min_dt)
    @test length(requested) >= 3

    @testset "fewer steps than asked: every ministep after the first rejected" begin
        rows = NamedTuple[]
        model = plant_model(; post_ministep_hook = failing_hook(rows, 2))
        before = deepcopy(state0)
        caught = thrown_exception(() -> advance(model, state0, start, 4.0, decision, feed))
        @test caught isa IncompleteSegment
        if caught isa IncompleteSegment
            @test (caught.cycle, caught.step, caught.elapsed) == (1, :press, 0.0)
            # Completion is the count of report steps the model's hook saw completed, not
            # a sum of returned lengths (plan Sec. 11, finding (1)).
            @test caught.requested == length(requested)
            @test 0 < caught.completed < caught.requested
            @test 0 < caught.t_simulated < caught.t_requested
            # Sums of at most n report steps: n additions.
            @test isapprox(caught.t_simulated, sum(requested[1:caught.completed]); rtol = length(requested) * eps())
            @test isapprox(caught.t_requested, 4.0; rtol = length(requested) * eps())
            message = sprint(showerror, caught)
            @test occursin("press", message) && occursin("$(caught.t_simulated) s", message) && occursin("$(caught.t_requested) s", message)
        end
        @test count(row -> row.success, rows) == 1
        @test bitwise_equal(state0, before)
    end

    @testset "no step at all: every ministep rejected" begin
        rows = NamedTuple[]
        model = plant_model(; post_ministep_hook = failing_hook(rows, 1))
        before = deepcopy(state0)
        caught = thrown_exception(() -> advance(model, state0, start, 4.0, decision, feed))
        @test caught isa IncompleteSegment
        if caught isa IncompleteSegment
            @test (caught.completed, caught.requested) == (0, length(requested))
            @test caught.t_simulated == 0
        end
        @test !isempty(rows) && !any(row -> row.success, rows)
        @test bitwise_equal(state0, before)
    end

    @testset "a failure in a later step of advance_to returns nothing of the steps before" begin
        rows = NamedTuple[]
        # The pressurisation completes; the second ministep of the adsorption is the first
        # one rejected (the fixture's nominal pressurisation, same numerics and mode).
        model = plant_model(; post_ministep_hook = failing_hook(rows, length(ministeps[1]) + 2))
        before = deepcopy(state0)
        caught = thrown_exception(() -> advance_to(model, state0, start, CyclePosition(1, :bd, 0.0), decision, feed))
        @test caught isa IncompleteSegment
        if caught isa IncompleteSegment
            @test (caught.cycle, caught.step, caught.elapsed) == (1, :ads, 0.0)
            @test 0 < caught.completed < caught.requested
            @test 0 < caught.t_simulated < caught.t_requested
        end
        @test bitwise_equal(state0, before)
    end
end

@testset "PI7: break inside each step, one call over the step list against head, restart, tail [plan Sec. 2.3; D004; PF7; C1]" begin
    runs = plant_break_runs()
    @testset "$simulator simulator, $(run.step)" for (simulator, run) in [(s, r) for s in (:fresh, :reused) for r in getfield(runs, s)]
        (; model, step, t_break, D, state, whole, whole_record, head_state, head_position, head, tail_state, tail_position, tail) = run
        @test model.numerics.simulator == simulator
        @test 0 < t_break < D
        # The break is on the step grid: the one call and the two segments have the same
        # report steps.
        @test model_grid(model, 0.0, D) == [model_grid(model, 0.0, t_break); model_grid(model, t_break, D)]
        @test head_position == CyclePosition(1, step, t_break)
        @test tail_position == next_step_start(1, step)
        @test length(tail) == 1

        # The head is a prefix of the one call: bitwise at the break.
        n_head = length(head.dt)
        @test 0 < n_head < length(whole.states)
        n_head < length(whole.states) && @test bitwise_equal(get_state(model, whole.states[n_head]).bed, head_state.bed)

        # Ministep lengths from Jutul's ministep reports, exactly equal where the restart
        # takes the first ministep the continued call takes.
        dT = first(diff([t_break; model_grid(model, t_break, D)]))
        @test !isempty(run.dt_head) && !restart_changes_first_ministep(run.dt_head[end], dT)
        @test run.dt_whole == [run.dt_head; run.dt_tail]

        # CO2 and N2 balances of both runs within the C1 bound.
        whole_end = get_state(model, whole.states[end])
        one_call = plant_balance(model, [whole_record], state, whole_end)
        restarted = plant_balance(model, [head; tail], state, tail_state)
        @testset "balance, $name" for (name, balance) in (("one call", one_call), ("head, restart, tail", restarted))
            @test length(balance.residual) == 2
            @test abs(balance.residual[1]) <= balance.bound
            @test abs(balance.residual[2]) <= balance.bound
        end

        # Reported, no threshold (plan question 7): no bound on the difference after the
        # break follows from the solver's tolerance.
        differences = state_differences(whole_end, tail_state)
        @info "PI7: end of $step, one call against head, restart, tail ($simulator simulator)" t_break_s = t_break differences
    end

    @testset "advance refuses a segment whose list breaks the 10× rule, before simulating" begin
        (; model, rows, states, decision, feed) = plant_fixtures()
        # 1/16 s to the fixture layout's grid point 2 s, then 1 s report steps to 4 s.
        start = CyclePosition(1, :ads, 1.9375)
        @test model_grid(model, start.elapsed, 4.0) == [2.0, 3.0, 4.0]
        empty!(rows)
        message = thrown_message(() -> advance(model, states[2], start, 2.0625, decision, feed), ArgumentError)
        @test message !== nothing && occursin("0.0625 s", message) && occursin("1.0 s", message)
        # Ministeps the model's hook saw, accepted or not.
        @test isempty(rows)
        empty!(rows)
    end
end

@testset "PI8: boundary pressure after the first resumed ministep [haghpanah2013, Eqs. (57)-(59); U11 (a)]" begin
    (; p, decision) = plant_fixtures()
    o = p.operating
    @testset "$(run.step)" for run in filter(run -> run.step != :ads, collect(plant_break_runs().fresh))
        ramp = boundary_ramp(o, run.step, decision.P_I)
        record = only(run.tail)
        @test record.t_start == run.t_break
        observed = getfield(device_record(record, ramp.device), ramp.port)
        @test !isempty(observed) && !isempty(run.dt_tail)
        # P_end + (P_start − P_end) exp(−λ (t_el + Δt)), with Δt the first resumed
        # ministep from Jutul's report; PLANT_PORT_RTOL, the port equation's criterion.
        expected = ramp_pressure(ramp.P_start, ramp.P_end, o.λ, run.t_break + first(run.dt_tail))
        @test isapprox(first(observed), expected; rtol = PLANT_PORT_RTOL)
    end
end

@testset "PI10: run-time t_ads, shorter and longer than nominal [haghpanah2013, Eq. (58); plan Sec. 2.4; D011]" begin
    (; p, state0, feed) = plant_fixtures()
    o = p.operating
    rows = NamedTuple[]
    model = plant_model(; post_ministep_hook = recording_hook(rows))
    # Test inputs inside `plant_bounds`: 4 s shorter, on the step grid, and 2.5 s longer,
    # off it.
    @testset "t_ads = $t_ads s" for t_ads in (o.t_ads - 4.0, o.t_ads + 2.5)
        decision = CycleDecision(t_ads, o.P_I)
        @test t_ads != o.t_ads
        empty!(rows)
        _, position, records = advance_to(model, state0, CyclePosition(1, :press, 0.0), CyclePosition(2, :press, 0.0), decision, feed)
        accepted = take_accepted!(rows)
        @test position == CyclePosition(2, :press, 0.0)
        @test [record.step for record in records] == collect(CYCLE_STEPS)
        @test length(accepted) == sum(record -> length(record.dt), records)
        # Exact: a record's ministep lengths are those Jutul ran, from the model's own hook
        # (plan Sec. 11, finding (1)), which the test's hook sees too.
        @test reduce(vcat, [record.dt for record in records]) == accepted
        dt = split_ministeps(accepted, records)
        ads, bd = records[step_index(:ads)], records[step_index(:bd)]

        # Realised durations equal the decision.
        @test (ads.t_start, ads.t_end) == (0.0, t_ads)
        # n ministep lengths from Jutul's reports summed: n additions at the scale of t_ads.
        @test abs(sum(dt[step_index(:ads)]) - t_ads) <= length(dt[step_index(:ads)]) * eps(t_ads)

        # The blowdown's boundary follows Eq. (58) from its own start.
        @test bd.t_start == 0.0
        test_boundary_follows_ramp(bd, o, decision.P_I, dt[step_index(:bd)])

        # The ledger's windows are the realised ones.
        ledger = combine([segment_ledger(model, record) for record in records])
        @test ledger.duration == [o.t_press, t_ads, o.t_bd, o.t_evac]
        # Four durations summed, possibly in another order; a few ulp.
        @test isapprox(cycle_outcome(ledger, p).t_cycle, o.t_press + t_ads + o.t_bd + o.t_evac; rtol = 1.0e-12)
        # Each open pair holds the moles of its whole realised record; exact, because the
        # other segments add zeros to that entry.
        @testset "moles of $device in $step" for (device, step) in ((FEED_DEVICE, :ads), (PRODUCT_DEVICE, :ads), (PRODUCT_DEVICE, :bd))
            whole = component_moles(device_record(records[step_index(step)], device))
            @test all(ledger_moles(ledger, device, step) .== whole)
        end
        # Flow through a device outside its step is zero.
        @testset "no flow through $device in $step" for (device, step) in closed_device_steps()
            @test all(==(0), ledger_moles(ledger, device, step))
        end
    end
end

@testset "PI11: run-time P_I [D011; haghpanah2013, Eqs. (57)-(59); U11 (a)]" begin
    (; p, states, feed) = plant_fixtures()
    o = p.operating
    # A test input: 1.5 × the nominal P_I, inside [P_L, P_H].
    factor = 1.5
    p_chosen, _ = apply_departures(p, [(:operating, :P_I) => factor])
    P_I = p_chosen.operating.P_I
    decision = CycleDecision(o.t_ads, P_I)
    @test o.P_L < P_I < o.P_H && P_I != o.P_I
    rows = NamedTuple[]
    model = plant_model(; post_ministep_hook = recording_hook(rows))

    # Blowdown and evacuation of cycle 1 from the fixture's state at the end of adsorption,
    # then 2 s of the next pressurisation.
    state, position, records = advance_to(model, states[3], CyclePosition(1, :bd, 0.0), CyclePosition(2, :press, 0.0), decision, feed)
    accepted = take_accepted!(rows)
    @test [record.step for record in records] == [:bd, :evac]
    @test length(accepted) == sum(record -> length(record.dt), records)
    dt = split_ministeps(accepted, records)
    @test position == CyclePosition(2, :press, 0.0)
    _, _, press = advance(model, state, position, 2.0, decision, feed)
    dt_press = take_accepted!(rows)

    @testset "(a) blowdown boundary, Eq. (58) with the chosen P_I" begin
        test_boundary_follows_ramp(records[1], o, P_I, dt[1])
    end
    @testset "(b) evacuation boundary, Eq. (59) from the chosen P_I" begin
        test_boundary_follows_ramp(records[2], o, P_I, dt[2])
    end
    @testset "(c) the next pressurisation starts from P_L, Eq. (57)" begin
        ramp = segment_stage(model, CyclePosition(2, :press, 0.0), o.t_press, decision, feed).settings[FEED_DEVICE].inlet.pressure
        @test ramp isa Mocca.ExponentialRamp
        @test (ramp.start, ramp.stop) == (o.P_L, o.P_H)
        test_boundary_follows_ramp(press, o, P_I, dt_press)
    end
    @testset "(d) the nominal P_I gives PI4's stages, $step" for step in CYCLE_STEPS
        compiled = Mocca.stages(haghpanah2013_fixtures().cycle_process)
        test_stage_equals(whole_stage(model, step, CycleDecision(o.t_ads, o.P_I), feed), compiled[step_index(step)])
    end
    @testset "(e) P_I outside [P_L, P_H] or the bounds is refused" begin
        bounds = plant_bounds(p)
        refused = (P::Real, limits::DecisionBounds) -> thrown_message(() -> check_decision(CycleDecision(o.t_ads, P), o, limits), ArgumentError)
        @testset "P_I = $P Pa against $limit" for (P, limit) in
            ((o.P_L / 2, "P_L"), (prevfloat(o.P_L), "P_L"), (2 * o.P_H, "P_H"), (nextfloat(o.P_H), "P_H"))
            message = refused(P, bounds)
            @test message !== nothing && occursin("P_I", message) && occursin("$P Pa", message) && occursin(limit, message)
        end
        # Narrower configured bounds inside [P_L, P_H].
        narrow = DecisionBounds(o.t_ads / 2, 2 * o.t_ads, 1.5 * o.P_L, 0.5 * o.P_H)
        @testset "P_I = $P Pa against $limit" for (P, limit) in ((1.2 * o.P_L, "P_I_min"), (0.8 * o.P_H, "P_I_max"))
            @test o.P_L < P < o.P_H
            message = refused(P, narrow)
            @test message !== nothing && occursin("P_I", message) && occursin("$P Pa", message) && occursin(limit, message)
        end
        # Accepted: the ends of [P_L, P_H], and the nominal P_I inside the narrower bounds.
        @test check_decision(CycleDecision(o.t_ads, o.P_L), o, bounds).P_I == o.P_L
        @test check_decision(CycleDecision(o.t_ads, o.P_H), o, bounds).P_I == o.P_H
        @test check_decision(CycleDecision(o.t_ads, o.P_I), o, narrow).P_I == o.P_I
        # The stage builder and `advance` refuse too, before any simulation.
        outside = CycleDecision(o.t_ads, 2 * o.P_H)
        @test_throws ArgumentError whole_stage(model, :bd, outside, feed)
        @test_throws ArgumentError advance(model, states[3], CyclePosition(1, :bd, 0.0), 1.0, outside, feed)
    end
    @testset "(f) stages equal those Mocca compiles for a cycle built with that P_I, $step" for step in CYCLE_STEPS
        (; ncells, max_dt, first_dt) = PLANT_NUMERICS
        compiled = Mocca.stages(cycle_process(p_chosen; ncells, max_dt, first_dt))
        test_stage_equals(whole_stage(model, step, decision, feed), compiled[step_index(step)])
    end
end

@testset "PI13: feed changes between segments [plan Sec. 2.5; D012; haghpanah2013, Eq. (14), Table 4]" begin
    (; p, state0, decision) = plant_fixtures()
    o, c = p.operating, p.column
    # Test inputs: two feeds other than the nominal one, in composition and velocity.
    feeds = (FeedInput(0.12, 0.9 * o.v_feed), FeedInput(0.2, 1.1 * o.v_feed))
    @test all(feed -> feed.y_feed != o.y_feed && feed.v_feed != o.v_feed, feeds)
    model = plant_model()

    # One cycle: pressurisation and adsorption each cut at a grid time, with the first
    # feed before the cut and the second after it.
    records, applied = SegmentRecord[], FeedInput[]
    state, position = state0, CyclePosition(1, :press, 0.0)
    for (step, cut) in ((:press, 8.0), (:ads, 7.0))
        state, position, head = advance(model, state, position, cut, decision, feeds[1])
        state, position, tail = advance_to(model, state, position, next_step_start(1, step), decision, feeds[2])
        append!(records, [head; tail])
        append!(applied, [feeds[1]; fill(feeds[2], length(tail))])
    end
    state, position, rest = advance_to(model, state, position, CyclePosition(2, :press, 0.0), decision, feeds[2])
    append!(records, rest)
    @test [record.step for record in records] == [:press, :press, :ads, :ads, :bd, :evac]
    @test position == CyclePosition(2, :press, 0.0)

    fed = [(record, feed) for (record, feed) in zip(records, applied) if record.step in (:press, :ads)]
    @test length(fed) == 4
    @testset "(a) applied feed of the record and implied volumetric rate, $(record.step) from $(record.t_start) s" for (record, feed) in fed
        # Exact: the record carries the applied feed itself.
        @test (record.feed_input.y_feed, record.feed_input.v_feed) == (feed.y_feed, feed.v_feed)
        device = record.feed_device
        # `y_up` is the inlet port's composition only where the flow is not negative.
        @test !isempty(device.F) && all(>=(0), device.F)
        # Reported, no threshold (plan Sec. 4, amendment to PI13 (a)): the port composition
        # is solved for, not copied, and may differ from the applied one in the last bit.
        applied_y = (feed.y_feed, 1 - feed.y_feed)
        differences = map(i -> maximum(abs, device.y_up[i, :] .- applied_y[i]; init = 0.0), (1, 2))
        @info "PI13 (a): feed device inlet composition against the applied feed, $(record.step) from $(record.t_start) s" y_feed = feed.y_feed largest_difference_CO2 = differences[1] largest_difference_N2 = differences[2]
        if record.step == :ads
            # Q_feed = ε A v_feed at the bed-side pressure and the feed temperature; the
            # device law converges to PLANT_PORT_RTOL of its flow.
            Q_feed = c.ε * pi * c.r_in^2 * feed.v_feed
            @test all(isapprox.(device.F ./ device.c_up .* device.P_in ./ device.P_out, Q_feed; rtol = PLANT_PORT_RTOL))
        end
    end

    # Exact: the stage's composition is constructed from the feed, not solved for
    # (plan Sec. 4, further assertions agreed 2026-12-09).
    @testset "the stage built for a non-nominal feed carries its composition at the feed inlet, $step, y_feed = $(feed.y_feed)" for step in (:press, :ads), feed in feeds
        @test whole_stage(model, step, decision, feed).settings[FEED_DEVICE].inlet.composition == [feed.y_feed, 1 - feed.y_feed]
    end

    @testset "(c) the balance closes within the C1 bound" begin
        balance = plant_balance(model, records, state0, state)
        @test length(balance.residual) == 2
        @test abs(balance.residual[1]) <= balance.bound
        @test abs(balance.residual[2]) <= balance.bound
    end

    @testset "(d) a returned composition vector is not shared, $step" for step in CYCLE_STEPS
        builder = plant_model()
        compiled = [y for stage in Mocca.stages(builder.process) for (_, y) in stage_compositions(stage)]
        compiled_values = deepcopy(compiled)
        first_call = stage_compositions(whole_stage(builder, step, decision, feeds[1]))
        second_call = stage_compositions(whole_stage(builder, step, decision, feeds[1]))
        @test !isempty(first_call)
        @test first.(first_call) == first.(second_call)
        for ((_, y), (_, y_again)) in zip(first_call, second_call)
            @test y !== y_again
            @test all(shared -> y !== shared, compiled)
        end
        # Overwriting the returned vectors changes neither a later stage nor Mocca's own.
        values = [copy(y) for (_, y) in first_call]
        foreach(((_, y),) -> fill!(y, 0.5), first_call)
        @test [y for (_, y) in stage_compositions(whole_stage(builder, step, decision, feeds[1]))] == values
        @test compiled == compiled_values
    end

    @testset "(e) no feed moles outside the feed steps" begin
        ledger = combine([segment_ledger(model, record) for record in records])
        @test all(==(0), ledger_moles(ledger, FEED_DEVICE, :bd))
        @test all(==(0), ledger_moles(ledger, FEED_DEVICE, :evac))
    end
end

@testset "PI14: simulator set-up and determinism [plan Sec. 2.1, item 10; Sec. 2.3, Simulator use]" begin
    (; state0, decision, feed) = plant_fixtures()
    reused = plant_model(; simulator = :reused)
    reused_first = reference_segment(reused)

    @testset "(a) tolerance fixed when the model is built, $simulator simulator" for simulator in (:fresh, :reused)
        tight = [plant_model(; simulator, nonlinear_tolerance = 1.0e-8) for _ in 1:2]
        loose = plant_model(; simulator, nonlinear_tolerance = 1.0e-6)
        @test all(model -> model.numerics.nonlinear_tolerance == 1.0e-8, tight)
        @test loose.numerics.nonlinear_tolerance == 1.0e-6
        results = map(reference_segment, tight)
        @test same_segment(results[1], results[2])
        @test !bitwise_equal(results[1][1], reference_segment(loose)[1])
    end

    @testset "(b) fresh mode: the same call twice" begin
        model = plant_model(; simulator = :fresh)
        @test same_segment(reference_segment(model), reference_segment(model))
    end

    @testset "(c) reused mode: the same segment before and after an unrelated one" begin
        unrelated_segment(reused)
        @test same_segment(reused_first, reference_segment(reused))
    end

    @testset "(d) reused mode: simulators built from different states" begin
        # `reused` built its simulator from the initial state; this model builds its own
        # from the state at the end of pressurisation.
        other = plant_model(; simulator = :reused)
        unrelated_segment(other)
        @test same_segment(reused_first, reference_segment(other))
    end

    @testset "(e) one state per accepted ministep under a forced cut, $simulator simulator" for simulator in (:fresh, :reused)
        rows = NamedTuple[]
        model = plant_model(; simulator, post_ministep_hook = cutting_hook(rows, 3))
        raw = CO2CaptureAdsorptionModels.simulate_segment(model, state0, CyclePosition(1, :press, 0.0), 4.0, decision, feed)
        (; max_dt, first_dt, min_dt) = PLANT_NUMERICS
        accepted = count(row -> row.success, rows)
        # The cut took place, so there are more ministeps than report steps.
        @test count(row -> !row.success, rows) >= 1
        @test accepted > length(segment_steps(0.0, 4.0; max_dt, first_dt, min_dt))
        @test length(raw.states) == accepted
        @test length(raw.timesteps) == accepted
        # Exact: the lengths are those of the accepted ministeps, from the model's own hook.
        @test raw.timesteps == [row.dt for row in rows if row.success]
    end

    @testset "(f) solver configuration and time scale behind the balance bound, $simulator simulator [plant-interface derivation, PA4, PA6; plan Sec. 11]" for simulator in (:fresh, :reused)
        model = plant_model(; simulator)
        _, cfg = CO2CaptureAdsorptionModels.simulator_setup(model, state0)
        # Jutul's defaults, which Mocca's set-up leaves alone (Jutul 1svOo,
        # src/simulator/config.jl:23, 25, 56, 67; Mocca src/operation/simulator.jl:44-50).
        @test cfg[:min_nonlinear_iterations] == 1
        @test cfg[:check_before_solve] === true
        @test cfg[:tol_factor_final_iteration] == 1
        @test cfg[:post_iteration_hook] === missing
        @test cfg[:post_ministep_hook] !== missing
        @test cfg[:output_substates] === true
        # One tolerance, the model's, for every equation of the bed (Jutul src/models.jl:834-836, 873-882).
        bed_tolerances = cfg[:tolerances][BED]
        @test collect(keys(bed_tolerances)) == [:default]
        @test bed_tolerances[:default] == model.numerics.nonlinear_tolerance
        # TimeScale 1 and no time_scale force on the bed (Mocca src/balances/unit_parameters.jl:14-31).
        @test only(model.process.parameters[BED][:TimeScale]) == 1
        (; max_dt, first_dt, min_dt) = PLANT_NUMERICS
        @testset "forces of $step" for step in CYCLE_STEPS
            D = step_duration(model.p.operating, step, decision)
            forces = CO2CaptureAdsorptionModels.segment_forces(model, CyclePosition(1, step, 0.0), D, decision, feed)
            @test length(forces) == length(segment_steps(0.0, D; max_dt, first_dt, min_dt))
            @test all(force -> force[BED].time_scale === nothing, forces)
        end
    end
end

@testset "PI15: a CycleModel is bound to the task that first advances it [plan Sec. 2.1, item 11; Sec. 2.2]" begin
    (; state0, decision, feed) = plant_fixtures()
    start = CyclePosition(1, :press, 0.0)
    model = plant_model()
    in_other_task = (f::Function) -> begin
        failure = thrown_exception(() -> fetch(Threads.@spawn f()))
        failure isa TaskFailedException ? first(current_exceptions(failure.task)).exception : failure
    end

    # Before any advance, another task may set a state and read the initial one.
    @test in_other_task(() -> set_state(model, state0)) === nothing
    @test in_other_task(() -> initial_plant_state(model)) === nothing

    state, position, _ = advance(model, state0, start, 1.0, decision, feed)
    @testset "$name from a second task" for (name, call) in (
            ("advance", () -> advance(model, state, position, 1.0, decision, feed)),
            ("advance_to", () -> advance_to(model, state, position, CyclePosition(1, :ads, 0.0), decision, feed)),
            ("simulate_segment", () -> CO2CaptureAdsorptionModels.simulate_segment(model, state, position, 2.0, decision, feed)),
            ("set_state", () -> set_state(model, state)),
            ("initial_plant_state", () -> initial_plant_state(model)),
        )
        caught = in_other_task(call)
        @test caught isa ConcurrencyViolationError
        caught isa ConcurrencyViolationError && @test occursin("another task", caught.msg)
    end
    # The task that advanced it goes on.
    @test advance(model, state, position, 1.0, decision, feed)[2] == CyclePosition(1, :press, 2.0)
end

@testset "PI40: one decision per cycle, fixed by the first blowdown segment and held in the position [plan Sec. 2.11, B3, TD5; D011; decisions of 2026-12-09 and 2026-12-11]" begin
    (; p, states, state0, feed) = plant_fixtures()
    o = p.operating
    # Test inputs inside `plant_bounds`: the nominal decision d; d′ with both values
    # changed, d_P with only P_I and d_t with only t_ads changed (PI10's and PI11's).
    d = nominal_decision(p)
    d2 = CycleDecision(o.t_ads - 4.0, 1.5 * o.P_I)
    d_P = CycleDecision(o.t_ads, 1.5 * o.P_I)
    d_t = CycleDecision(o.t_ads + 2.5, o.P_I)
    @test d2.t_ads != d.t_ads && d2.P_I != d.P_I && o.P_L < d2.P_I < o.P_H
    rows = NamedTuple[]
    model = plant_model(; post_ministep_hook = recording_hook(rows))
    # The message and the number of ministeps the hook saw, accepted or not.
    refusal = (call::Function) -> begin
        empty!(rows)
        message = thrown_message(call, ArgumentError)
        return (; message, ministeps = length(rows))
    end
    # Assumes the values are printed as `with_unit` prints them, "$value s" and "$value Pa".
    test_names_both = (message::Union{Nothing, String}, a::CycleDecision, b::CycleDecision) -> begin
        @test message isa String
        for text in ("$(a.t_ads) s", "$(b.t_ads) s", "$(a.P_I) Pa", "$(b.P_I) Pa")
            @test message isa String && occursin(text, message)
        end
    end

    # 3 s of adsorption under d from the fixture's end of pressurisation; (b) and (i) start
    # from here.
    state_a, position_a, _ = advance(model, states[2], CyclePosition(1, :ads, 0.0), 3.0, d, feed)
    # 3 s of blowdown under d from the fixture's end of adsorption; (c)-(g) start from here.
    state_c, position_c, _ = advance(model, states[3], CyclePosition(1, :bd, 0.0), 3.0, d, feed)

    @testset "(a) constructor, equality and hash" begin
        @test CyclePosition(1, :press, 0.0).decision === nothing
        with = CyclePosition(1, :ads, 2.0, d)
        without = CyclePosition(1, :ads, 2.0)
        @test with.decision === d
        @test with == without && without == with
        @test hash(with) == hash(without)
        @test Dict(without => 1)[with] == 1
        @test Dict(with => 1)[without] == 1
    end

    @testset "(b) pressurisation and adsorption do not fix the decision" begin
        state, position, _ = advance(model, state0, CyclePosition(1, :press, 0.0), 2.0, d, feed)
        @test position == CyclePosition(1, :press, 2.0)
        @test position.decision === nothing
        accepted = refusal(() -> advance(model, state, position, o.t_press - 2.0, d2, feed))
        @test accepted.message === nothing && accepted.ministeps > 0
        # A start that carries a decision passes it through, and refuses another one.
        carrying = CyclePosition(1, :press, 0.0, d)
        _, position, _ = advance(model, state0, carrying, 2.0, d, feed)
        @test position == CyclePosition(1, :press, 2.0)
        @test position.decision === d
        refused = refusal(() -> advance(model, state0, carrying, 2.0, d2, feed))
        test_names_both(refused.message, d, d2)
        @test refused.ministeps == 0
        # Two adsorption segments under different plans are both accepted, and neither
        # leaves a decision in the position.
        @test position_a == CyclePosition(1, :ads, 3.0)
        @test position_a.decision === nothing
        empty!(rows)
        _, position, _ = advance(model, state_a, position_a, 1.0, d2, feed)
        @test length(rows) > 0
        @test position == CyclePosition(1, :ads, 4.0)
        @test position.decision === nothing
        # As in pressurisation, an adsorption start that carries a decision passes it
        # through and refuses another one.
        carrying = CyclePosition(1, :ads, 0.0, d)
        _, position, _ = advance(model, states[2], carrying, 2.0, d, feed)
        @test position == CyclePosition(1, :ads, 2.0)
        @test position.decision === d
        refused = refusal(() -> advance(model, states[2], carrying, 2.0, d2, feed))
        test_names_both(refused.message, d, d2)
        @test refused.ministeps == 0
    end

    @testset "(c) blowdown fixes the decision" begin
        @test position_c == CyclePosition(1, :bd, 3.0)
        @test position_c.decision === d
    end

    @testset "(d) a different P_I is refused before anything is simulated" begin
        refused = refusal(() -> advance(model, state_c, position_c, 1.0, d_P, feed))
        test_names_both(refused.message, d, d_P)
        @test refused.ministeps == 0
    end

    @testset "(e) a different t_ads is refused before anything is simulated" begin
        refused = refusal(() -> advance(model, state_c, position_c, 1.0, d_t, feed))
        test_names_both(refused.message, d, d_t)
        @test refused.ministeps == 0
    end

    @testset "(f) a newly built decision with the same values is accepted" begin
        same = CycleDecision(o.t_ads, o.P_I)
        @test (same.t_ads, same.P_I) == (d.t_ads, d.P_I)
        accepted = refusal(() -> advance(model, state_c, position_c, 1.0, same, feed))
        @test accepted.message === nothing && accepted.ministeps > 0
        # The same values in another number type; `position == target` simulates nothing.
        wider = CycleDecision(big(o.t_ads), big(o.P_I))
        accepted = refusal(() -> advance_to(model, state_c, position_c, position_c, wider, feed))
        @test accepted.message === nothing && accepted.ministeps == 0
    end

    # Blowdown from (c)'s position and evacuation of cycle 1 under d, each run to its end;
    # (g), (h).
    state_evac, position_evac, _ = advance(model, state_c, position_c, o.t_bd - 3.0, d, feed)
    state_next, position_next, _ = advance(model, state_evac, position_evac, o.t_evac, d, feed)

    @testset "(g) carried from blowdown into evacuation" begin
        @test position_evac == CyclePosition(1, :evac, 0.0)
        @test position_evac.decision === d
    end

    @testset "(h) cleared at the end of the cycle" begin
        @test position_next == CyclePosition(2, :press, 0.0)
        @test position_next.decision === nothing
        state, position, _ = advance(model, state_next, position_next, o.t_press, d, feed)
        @test position == CyclePosition(2, :ads, 0.0)
        @test position.decision === nothing
        accepted = refusal(() -> advance(model, state, position, 1.0, d2, feed))
        @test accepted.message === nothing && accepted.ministeps > 0
    end

    @testset "(i) a position built without a decision accepts another one" begin
        hand_built = CyclePosition(1, :bd, 3.0)
        @test hand_built == position_c
        _, position, _ = advance(model, state_c, hand_built, 1.0, d2, feed)
        @test position == CyclePosition(1, :bd, 4.0)
        @test position.decision === d2
    end

    @testset "(j) two rollouts from one start on one model, t_ads = $(o.t_ads - 4.0) s and $(o.t_ads + 2.5) s" begin
        start = CyclePosition(1, :ads, 0.0)
        for t_ads in (o.t_ads - 4.0, o.t_ads + 2.5)
            decision = CycleDecision(t_ads, o.P_I)
            _, position, _ = advance(model, states[2], start, 2.0, decision, feed)
            @test position == CyclePosition(1, :ads, 2.0)
            @test position.decision === nothing
        end
        @test start.decision === nothing
        # The same pair in blowdown, P_I = $(o.P_I) Pa and $(1.5 * o.P_I) Pa: each carries its own.
        start = CyclePosition(1, :bd, 0.0)
        for P_I in (o.P_I, 1.5 * o.P_I)
            decision = CycleDecision(o.t_ads, P_I)
            _, position, _ = advance(model, states[3], start, 2.0, decision, feed)
            @test position == CyclePosition(1, :bd, 2.0)
            @test position.decision === decision
        end
        @test start.decision === nothing
    end

    @testset "(k) advance_to returns the position it reached, with its decision" begin
        target = CyclePosition(1, :bd, 5.0)
        state, position, _ = advance_to(model, states[3], CyclePosition(1, :bd, 0.0), target, d, feed)
        @test position == target
        @test position.decision === d
        refused = refusal(() -> advance_to(model, state, position, CyclePosition(1, :evac, 0.0), d2, feed))
        test_names_both(refused.message, d, d2)
        @test refused.ministeps == 0
        # Also when there is nothing to simulate.
        refused = refusal(() -> advance_to(model, state, position, position, d2, feed))
        test_names_both(refused.message, d, d2)
        @test refused.ministeps == 0
        # A target that carries a decision is not what is returned.
        next_cycle = CyclePosition(2, :press, 1.0, d)
        _, reached, _ = advance_to(model, states[4], CyclePosition(1, :evac, 0.0), next_cycle, d, feed)
        @test reached == next_cycle
        @test reached.decision === nothing
    end

    @testset "(l) an adsorption segment under the initial plan, then one under a revised plan from the second decision point tau + t_solve" begin
        # PI12's case (test inputs): the initial plan d until 6 s, the revised plan d′ from
        # there; the step ends at d′.t_ads.
        state, position, _ = advance(model, states[2], CyclePosition(1, :ads, 0.0), 6.0, d, feed)
        @test position == CyclePosition(1, :ads, 6.0)
        @test position.decision === nothing
        empty!(rows)
        _, position, record = advance(model, state, position, d2.t_ads - 6.0, d2, feed)
        @test length(rows) > 0
        @test position == CyclePosition(1, :bd, 0.0)
        @test position.decision === nothing
        @test record.t_end == d2.t_ads
    end
end
