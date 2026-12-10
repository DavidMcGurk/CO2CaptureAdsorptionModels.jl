# Tests PI1-PI3 of docs/plans/mpc-interface-and-training-data.md, Sec. 4 (State): the
# plant state read from and set into Mocca's state, the setter's refusals and the bound
# constants against the installed Mocca, and a state without device primaries: set and
# read back, and resumed. On the shared N = 10 fixtures of test/plant/fixtures.jl; nothing
# is written.
using CO2CaptureAdsorptionModels
using Mocca: Mocca

@isdefined(plant_fixtures) || include("fixtures.jl")

"""
    same_bits(a::AbstractArray, b::AbstractArray) -> Bool

Whether the two arrays have the same size and identical elements (`===`, element by
element).
"""
same_bits(a::AbstractArray, b::AbstractArray) = size(a) == size(b) && all(splat(===), zip(a, b))

"""
    mocca_clamps(process::Mocca.Process, variable::Symbol) -> Tuple

`(lower, upper)`: the values to which the installed Mocca moves `-Inf` and `Inf` in the
bed's primary variable `variable` when `Mocca.restart_state` sets up a copy of the
initial state of `process` with every entry of that variable replaced, in the
variable's SI unit. Every entry must be moved to the same value.
"""
function mocca_clamps(process::Mocca.Process, variable::Symbol)
    clamped = function (value::Real)
        state = deepcopy(Mocca.initial_state(process))
        fill!(state[BED][variable], value)
        return only(unique(Mocca.restart_state(process.model, state)[BED][variable]))
    end
    return clamped(-Inf), clamped(Inf)
end

"""
    bed_with(bed::BedState, changes::Pair...) -> BedState

A copy of `bed` with single entries replaced: each change is
`(field, index...) => value`, for example `(:y, 1, 4) => 0.5` for the CO2 mole fraction
of cell 4, with the value in the field's SI unit.
"""
function bed_with(bed::BedState, changes::Pair...)
    arrays = (; P = copy(bed.P), y = copy(bed.y), q = copy(bed.q), T = copy(bed.T), T_w = copy(bed.T_w))
    for ((field, index...), value) in changes
        arrays[field][index...] = value
    end
    return BedState(arrays...)
end

"""
    refusal_message(model::CycleModel, bed::BedState) -> Union{Nothing, String}

The message of the `ArgumentError` with which `set_state` refuses the state made of
`bed` alone, or `nothing` if it accepts the state.
"""
function refusal_message(model::CycleModel, bed::BedState)
    try
        set_state(model, PlantState(bed))
        return nothing
    catch caught
        return caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
    end
end

@testset "PI1: get → set → get round trip of a mid-step state, bed and devices, is bitwise [identity; Mocca restart_state]" begin
    (; model, steps) = plant_fixtures()
    # A state inside the adsorption step of the nominal cycle, as Mocca returned it.
    states = steps[2].states
    k = cld(length(states), 2)
    @test 1 <= k < length(states)
    mocca = states[k]
    bed_primaries = (
        (:P, :Pressure), (:y, :y), (:q, :AdsorbedConcentration), (:T, :Temperature), (:T_w, :WallTemperature),
    )
    port_scalars = (
        (:P_in, :InletPressure), (:T_in, :InletTemperature), (:P_out, :OutletPressure),
        (:T_out, :OutletTemperature), (:F, :MolarFlow),
    )
    port_compositions = ((:y_in, :InletComposition), (:y_out, :OutletComposition))
    devices = (FEED_DEVICE, PRODUCT_DEVICE, EXTRACT_DEVICE)
    # The two components differ, so a swapped component order cannot pass unseen.
    @test mocca[BED][:y][1, :] != mocca[BED][:y][2, :]
    @test mocca[BED][:AdsorbedConcentration][1, :] != mocca[BED][:AdsorbedConcentration][2, :]

    state = get_state(model, mocca)
    @test state.devices !== nothing
    @test size(state.bed.y) == size(state.bed.q) == (2, PLANT_NUMERICS.ncells)
    @testset "get: bed $field is Mocca's $key" for (field, key) in bed_primaries
        @test same_bits(getfield(state.bed, field), mocca[BED][key])
    end
    @testset "get: device $device" for (i, device) in enumerate(devices)
        read = state.devices[i]
        @testset "$field is Mocca's $key" for (field, key) in port_scalars
            @test getfield(read, field) === only(mocca[device][key])
        end
        @testset "$field is Mocca's $key" for (field, key) in port_compositions
            @test size(mocca[device][key]) == (2, 1)
            @test getfield(read, field) === Tuple(mocca[device][key][:, 1])
        end
    end

    restored = set_state(model, state)
    @testset "set: $key of the bed" for (_, key) in bed_primaries
        @test same_bits(restored[BED][key], mocca[BED][key])
    end
    @testset "set: $key of $device" for device in devices, (_, key) in (port_scalars..., port_compositions...)
        @test same_bits(restored[device][key], mocca[device][key])
    end

    @test bitwise_equal(get_state(model, restored), state)
end

@testset "PI2: the setter refuses values outside Mocca's bounds and mole-fraction sums off one; the bound constants are Mocca's [D006; Mocca framework/variables.jl, balances/sorbent.jl; C3]" begin
    (; p, model) = plant_fixtures()
    # What the installed Mocca clamps to, read from a Process that no plant model owns.
    process = haghpanah2013_fixtures().cycle_process
    mocca = (
        P = mocca_clamps(process, :Pressure), y = mocca_clamps(process, :y),
        q = mocca_clamps(process, :AdsorbedConcentration), T = mocca_clamps(process, :Temperature),
        T_w = mocca_clamps(process, :WallTemperature),
    )

    @testset "the bound constants equal what the installed Mocca clamps to" begin
        @test MOCCA_BOUNDS.P === mocca.P
        @test MOCCA_BOUNDS.y === mocca.y
        @test MOCCA_BOUNDS.q === mocca.q
        @test MOCCA_BOUNDS.T === mocca.T
        @test MOCCA_BOUNDS.T_w === mocca.T_w
        # The tolerance of test C3 (plan Sec. 2.3).
        @test MOLE_FRACTION_SUM_TOLERANCE === 1.0e-12
    end

    # A uniform bed inside every bound. The mole fractions are dyadic, so their sum is
    # one exactly; the loadings are an arbitrary positive test input.
    inside = uniform_bed(
        PLANT_NUMERICS.ncells;
        P = p.operating.P_H, y_CO2 = 0.25, q = (1.0, 1.0), T = p.column.T_feed, T_w = p.column.T_a,
    )
    lower, upper = first, last

    @testset "a state inside the bounds, or on them, is accepted" begin
        @test refusal_message(model, inside) === nothing
        on_bounds = bed_with(
            inside,
            (:P, 2) => lower(mocca.P), (:q, 1, 3) => lower(mocca.q), (:q, 2, 4) => lower(mocca.q),
            (:T, 5) => lower(mocca.T), (:T_w, 6) => lower(mocca.T_w),
            (:y, 1, 7) => lower(mocca.y), (:y, 2, 7) => upper(mocca.y),
            (:y, 1, 8) => upper(mocca.y), (:y, 2, 8) => lower(mocca.y),
        )
        @test refusal_message(model, on_bounds) === nothing
    end

    # One value, the first change of each case, one floating-point number outside its
    # bound, the nearest value Mocca would move. With a mole fraction the other
    # component is put on the opposite bound, so the sum stays within an ulp of one and
    # only the bound is violated.
    outside = (
        ("P", " Pa", 3, ((:P, 3) => prevfloat(lower(mocca.P)),)),
        ("y_CO2", "", 4, ((:y, 1, 4) => prevfloat(lower(mocca.y)), (:y, 2, 4) => upper(mocca.y))),
        ("y_CO2", "", 5, ((:y, 1, 5) => nextfloat(upper(mocca.y)), (:y, 2, 5) => lower(mocca.y))),
        ("y_N2", "", 6, ((:y, 2, 6) => prevfloat(lower(mocca.y)), (:y, 1, 6) => upper(mocca.y))),
        ("y_N2", "", 7, ((:y, 2, 7) => nextfloat(upper(mocca.y)), (:y, 1, 7) => lower(mocca.y))),
        ("q_CO2", " mol m⁻³", 2, ((:q, 1, 2) => prevfloat(lower(mocca.q)),)),
        ("q_N2", " mol m⁻³", 8, ((:q, 2, 8) => prevfloat(lower(mocca.q)),)),
        ("T", " K", 9, ((:T, 9) => prevfloat(lower(mocca.T)),)),
        ("T_w", " K", 10, ((:T_w, 10) => prevfloat(lower(mocca.T_w)),)),
    )
    @testset "refuses $name = $(last(first(changes)))$unit in cell $cell" for (name, unit, cell, changes) in outside
        value = last(first(changes))
        message = something(refusal_message(model, bed_with(inside, changes...)), "")
        @test !isempty(message)
        @test occursin("$name = $(value)$unit", message)
        @test occursin("cell $cell", message)
    end

    # Sums one ulp of 1 apart on either side of the tolerance: with k = ⌊1e-12/eps⌋,
    # 0.25 + (0.75 ± k eps) = 1 ± k eps exactly, within 1e-12 of one, and k + 1 is beyond.
    k = floor(Int, 1.0e-12 / eps(1.0))
    @testset "mole-fraction sum off one by $(side * n) ulp in cell $cell" for (side, cell) in ((1, 5), (-1, 6)), n in (k, k + 1)
        y_N2 = 0.75 + side * n * eps(1.0)
        y_sum = 0.25 + y_N2
        message = refusal_message(model, bed_with(inside, (:y, 2, cell) => y_N2))
        if n == k
            @test abs(y_sum - 1) <= 1.0e-12
            @test message === nothing
        else
            @test abs(y_sum - 1) > 1.0e-12
            @test message !== nothing
            @test occursin("y_CO2 + y_N2 = $y_sum", something(message, ""))
            @test occursin("cell $cell", something(message, ""))
        end
    end
end

@testset "PI3: a state without device primaries is set with the bed unchanged and zero-flow devices, and a run resumed from it closes the CO2 and N2 balance [plan Sec. 2.1, item 9; Mocca setup_flowsheet_state; C1; plant-interface derivation, INV-5, INV-6]" begin
    (; decision, feed, states) = plant_fixtures()
    model = plant_model()
    # Inside the adsorption step: 8 s is a multiple of max_dt past the doubling steps, so
    # the break lies on the step's grid.
    inside, _, _ = advance(model, states[2], CyclePosition(1, :ads, 0.0), 8.0, decision, feed)
    cases = (
        ("at a cycle boundary, through the pressurisation", states[5], CyclePosition(2, :press, 0.0), CyclePosition(2, :ads, 0.0)),
        ("inside the adsorption step, to its end", inside, CyclePosition(1, :ads, 8.0), CyclePosition(1, :bd, 0.0)),
    )
    @testset "$name" for (name, carried, start, target) in cases
        rebuilt = PlantState(carried.bed)
        @test carried.devices !== nothing && rebuilt.devices === nothing
        # Fields of the same shape differ, and so do the two components of y and of q, so
        # bed arrays passed in a wrong order cannot pass unseen.
        @test carried.bed.y[1, :] != carried.bed.y[2, :]
        @test carried.bed.q[1, :] != carried.bed.q[2, :]
        @test carried.bed.y != carried.bed.q
        @test carried.bed.P != carried.bed.T
        @test carried.bed.P != carried.bed.T_w
        @test carried.bed.T != carried.bed.T_w
        restored = get_state(model, set_state(model, rebuilt))
        @testset "set without devices and read back: bed $field is bitwise the input" for field in fieldnames(BedState)
            @test same_bits(getfield(restored.bed, field), getfield(carried.bed, field))
        end
        # Mocca builds a device's state from the bed's end cells with zero flow (plan
        # Sec. 2.1, item 9): an exact zero, so no tolerance.
        @test restored.devices !== nothing
        @testset "rebuilt $device has zero flow" for (i, device) in enumerate(PLANT_DEVICES)
            @test something(restored.devices, ())[i].F == 0
        end
        # The device port attached to the bed is a copy of the bed's end cell there, so
        # devices taken from a state not built from this bed cannot pass. The map is
        # written out from the sources, not read from the flowsheet: the feed device
        # (role :feed) has its outlet on the bottom port, the product and extract devices
        # their inlets on the top and the bottom port (builders.jl, cycle_process; Mocca
        # add_device!), bottom is cell 1 and top cell N (Mocca Framework.ports), and the
        # port takes that cell's Pressure, Temperature and y[:, cell]
        # (Mocca _unit_port_condition). Copies, so no tolerance.
        N = length(carried.bed.P)
        attached = (
            (FEED_DEVICE, (:P_out, :T_out, :y_out), 1),
            (PRODUCT_DEVICE, (:P_in, :T_in, :y_in), N),
            (EXTRACT_DEVICE, (:P_in, :T_in, :y_in), 1),
        )
        # The end cells differ, so a port filled from the other end cannot pass unseen.
        @test N == PLANT_NUMERICS.ncells
        @test carried.bed.y[:, 1] != carried.bed.y[:, N]
        @testset "rebuilt $device: $(join(fields, ", ")) are bitwise the bed's cell $cell" for (i, (device, fields, cell)) in enumerate(attached)
            @test PLANT_DEVICES[i] === device
            rebuilt_device = something(restored.devices, ())[i]
            (P_port, T_port, y_port) = fields
            @test getfield(rebuilt_device, P_port) === carried.bed.P[cell]
            @test getfield(rebuilt_device, T_port) === carried.bed.T[cell]
            @test getfield(rebuilt_device, y_port) === (carried.bed.y[1, cell], carried.bed.y[2, cell])
        end
        stop, _, records = advance_to(model, rebuilt, start, target, decision, feed)
        # C1 bound: the nonlinear tolerance times the bed's gas moles, summed over the
        # accepted ministeps, plus 1e-12 mol of rounding (plant_balance).
        (; residual, bound) = plant_balance(model, records, rebuilt, stop)
        @test length(residual) == 2
        @test abs(residual[1]) <= bound
        @test abs(residual[2]) <= bound
        # Reported, no threshold: rebuilt devices change the result at the level of the
        # solver tolerance (plan Sec. 2.1, item 9), for which no bound has a source.
        stop_carried, _, _ = advance_to(model, carried, start, target, decision, feed)
        @info "PI3: $name; end state with rebuilt against carried devices, largest differences" differences = state_differences(stop_carried, stop) residual_mol = residual bound_mol = bound
    end
end
