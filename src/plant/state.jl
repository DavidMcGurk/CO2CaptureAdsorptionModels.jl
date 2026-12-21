# Plant interface, W1: the plant state (bed and device primaries) as plain arrays, its
# check against Mocca's variable bounds, and its conversion from and into one Mocca
# flowsheet state. Component order (CO2, N2); cell 1 at z = 0; device order
# PLANT_DEVICES. SI units throughout.

"""
    CYCLE_STEPS

The four steps of the cycle in order: pressurisation, adsorption, blowdown, evacuation,
the keys of `step_windows`.
"""
const CYCLE_STEPS = (:press, :ads, :bd, :evac)

"""
    PLANT_DEVICES

The three devices of `cycle_process` in the order the plant state and the records keep
them: feed, product, extract.
"""
const PLANT_DEVICES = (FEED_DEVICE, PRODUCT_DEVICE, EXTRACT_DEVICE)

"""
    MOCCA_BOUNDS

`(lower, upper)` of each bed primary variable as the installed Mocca clamps it, in SI
units: pressure `P` (Pa; Mocca's `si_unit(:bar) * 1e-2`), mole fractions `y` (1),
adsorbed concentrations `q` (mol m⁻³), temperatures `T` and `T_w` (K). Device ports use
the bounds of `P`, `T` and `y`. Sources: Mocca framework/variables.jl and
balances/sorbent.jl (D006).
"""
const MOCCA_BOUNDS = (
    P = (1000.0, Inf), y = (1.0e-12, 1 - 1.0e-12), q = (1.0e-10, Inf), T = (200.0, Inf), T_w = (200.0, Inf),
)

"""
    MOLE_FRACTION_SUM_TOLERANCE

Largest accepted `|y_CO2 + y_N2 - 1|` (1) of a cell or device port, the tolerance of test
C3 (plan Sec. 2.3).
"""
const MOLE_FRACTION_SUM_TOLERANCE = 1.0e-12

"""
    STATE_UNITS

The SI unit string of each state quantity, as the state checks print it.
"""
const STATE_UNITS = (P = "Pa", y = "", q = "mol m⁻³", T = "K", T_w = "K", F = "mol s⁻¹")

"""
    step_index(step::Symbol) -> Int

Position of `step` in `CYCLE_STEPS`; an `ArgumentError` for an unknown step.
"""
function step_index(step::Symbol)
    i = findfirst(==(step), CYCLE_STEPS)
    i === nothing && throw(ArgumentError("unknown cycle step $(repr(step)); the steps are $CYCLE_STEPS"))
    return i
end

"""
    device_index(device::Symbol) -> Int

Position of `device` in `PLANT_DEVICES`; an `ArgumentError` for an unknown device.
"""
function device_index(device::Symbol)
    i = findfirst(==(device), PLANT_DEVICES)
    i === nothing && throw(ArgumentError("unknown device $(repr(device)); the devices are $PLANT_DEVICES"))
    return i
end

"""
    BedState{V <: Real}

The primaries of the bed's N cells: pressure `P` (N, Pa), gas mole fractions `y`
(2 × N, rows CO2 and N2, 1, both stored), adsorbed concentrations `q` (2 × N, mol per m³
of adsorbent, Mocca's `AdsorbedConcentration`), gas temperature `T` and wall
temperature `T_w` (N, K). Cell 1 is at z = 0.

    BedState(P::AbstractVector{<:Real}, y::AbstractMatrix{<:Real}, q::AbstractMatrix{<:Real}, T::AbstractVector{<:Real}, T_w::AbstractVector{<:Real}) -> BedState

Copies the arrays, promoted to one number type. `ArgumentError` naming the field and
both sizes if `y` or `q` is not 2 × N or a vector does not have N = `length(P)` entries,
and for N = 0. Bounds are not checked (`check_state`).
"""
struct BedState{V <: Real}
    P::Vector{V}
    y::Matrix{V}
    q::Matrix{V}
    T::Vector{V}
    T_w::Vector{V}
    function BedState{V}(
            P::AbstractVector{<:Real}, y::AbstractMatrix{<:Real}, q::AbstractMatrix{<:Real},
            T::AbstractVector{<:Real}, T_w::AbstractVector{<:Real},
        ) where {V <: Real}
        N = length(P)
        N > 0 || throw(ArgumentError("a bed state needs at least one cell, got P with 0 entries"))
        for (name, field) in ((:y, y), (:q, q))
            size(field) == (2, N) ||
                throw(ArgumentError("$name must be 2 × $N (components × cells of P), got $(join(size(field), " × "))"))
        end
        for (name, field) in ((:T, T), (:T_w, T_w))
            length(field) == N ||
                throw(ArgumentError("$name must have $N entries (the cells of P), got $(length(field))"))
        end
        return new{V}(Vector{V}(P), Matrix{V}(y), Matrix{V}(q), Vector{V}(T), Vector{V}(T_w))
    end
end

function BedState(
        P::AbstractVector{<:Real}, y::AbstractMatrix{<:Real}, q::AbstractMatrix{<:Real},
        T::AbstractVector{<:Real}, T_w::AbstractVector{<:Real},
    )
    V = promote_type(eltype(P), eltype(y), eltype(q), eltype(T), eltype(T_w))
    return BedState{V}(P, y, q, T, T_w)
end

"""
    DeviceState{V <: Real}

The seven primaries of a flow device (Mocca devices/device.jl): inlet pressure `P_in`
(Pa), temperature `T_in` (K) and composition `y_in` ((CO2, N2), 1); the same at the
outlet, `P_out`, `T_out`, `y_out`; and the molar flow `F` (mol s⁻¹), positive from inlet
to outlet.

    DeviceState(P_in::Real, T_in::Real, y_in::Tuple{Real, Real}, P_out::Real, T_out::Real, y_out::Tuple{Real, Real}, F::Real) -> DeviceState

Promotes every value to one number type.
"""
struct DeviceState{V <: Real}
    P_in::V
    T_in::V
    y_in::NTuple{2, V}
    P_out::V
    T_out::V
    y_out::NTuple{2, V}
    F::V
    function DeviceState{V}(
            P_in::Real, T_in::Real, y_in::Tuple{Real, Real}, P_out::Real, T_out::Real, y_out::Tuple{Real, Real},
            F::Real,
        ) where {V <: Real}
        return new{V}(P_in, T_in, NTuple{2, V}(y_in), P_out, T_out, NTuple{2, V}(y_out), F)
    end
end

function DeviceState(
        P_in::Real, T_in::Real, y_in::Tuple{Real, Real}, P_out::Real, T_out::Real, y_out::Tuple{Real, Real},
        F::Real,
    )
    V = promote_type(typeof(P_in), typeof(T_in), typeof.(y_in)..., typeof(P_out), typeof(T_out), typeof.(y_out)..., typeof(F))
    return DeviceState{V}(P_in, T_in, y_in, P_out, T_out, y_out, F)
end

"""
    PlantState{V <: Real}

The state of the plant: the bed and, optionally, the primaries of the three devices in
the order of `PLANT_DEVICES`. Without devices (`nothing`), setting the state rebuilds
them from the bed with zero flow (Mocca `setup_flowsheet_state`).

    PlantState(bed::BedState) -> PlantState
    PlantState(bed::BedState, devices::NTuple{3, DeviceState}) -> PlantState

The second form promotes the bed and devices to one number type.
"""
struct PlantState{V <: Real}
    bed::BedState{V}
    devices::Union{Nothing, NTuple{3, DeviceState{V}}}
    function PlantState{V}(
            bed::BedState{V}, devices::Union{Nothing, NTuple{3, DeviceState{V}}},
        ) where {V <: Real}
        return new{V}(bed, devices)
    end
end

PlantState(bed::BedState{V}) where {V <: Real} = PlantState{V}(bed, nothing)

function PlantState(bed::BedState, devices::NTuple{3, DeviceState})
    V = promote_type(eltype(bed.P), map(device -> typeof(device.F), devices)...)
    bed_V = BedState{V}(bed.P, bed.y, bed.q, bed.T, bed.T_w)
    devices_V = map(devices) do d
        DeviceState{V}(d.P_in, d.T_in, d.y_in, d.P_out, d.T_out, d.y_out, d.F)
    end
    return PlantState{V}(bed_V, devices_V)
end

"""
    check_value(name::AbstractString, value::Real, bounds::Tuple{Real, Real}, unit::AbstractString, location::AbstractString; check_bounds::Bool = true) -> Real

`value`, or an `ArgumentError` naming `name`, the value with its SI `unit` and
`location` if it is not finite, or else, with `check_bounds`, if it lies outside
`bounds` (`(lower, upper)`, both ends included).
"""
function check_value(
        name::AbstractString, value::Real, bounds::Tuple{Real, Real}, unit::AbstractString, location::AbstractString;
        check_bounds::Bool = true,
    )
    isfinite(value) || throw(ArgumentError("$name = $(with_unit(value, unit)) in $location is not finite"))
    check_bounds || return value
    lower, upper = bounds
    lower <= value <= upper || throw(
        ArgumentError(
            "$name = $(with_unit(value, unit)) in $location is outside Mocca's bounds " *
                with_unit("[$lower, $upper]", unit),
        ),
    )
    return value
end

"""
    check_sum(y_CO2::Real, y_N2::Real, location::AbstractString) -> Real

The sum `y_CO2 + y_N2` (1), or an `ArgumentError` naming it and `location` if it differs
from 1 by more than `MOLE_FRACTION_SUM_TOLERANCE`.
"""
function check_sum(y_CO2::Real, y_N2::Real, location::AbstractString)
    y_sum = y_CO2 + y_N2
    abs(y_sum - 1) <= MOLE_FRACTION_SUM_TOLERANCE || throw(
        ArgumentError(
            "y_CO2 + y_N2 = $y_sum in $location differs from 1 by more than $MOLE_FRACTION_SUM_TOLERANCE",
        ),
    )
    return y_sum
end

"""
    check_state(bed::BedState; check_bounds::Bool = true) -> BedState

`bed`, or an `ArgumentError` for the first value that is not finite or lies outside
`MOCCA_BOUNDS`, checked field by field (`P`, `y`, `q`, `T`, `T_w`; cell 1 to N, CO2
before N2), then for the first cell whose mole fractions sum to 1 only within more than
`MOLE_FRACTION_SUM_TOLERANCE`. The message names the quantity, its value, its SI unit
and the cell. Nothing is clamped or renormalised. With `check_bounds = false` the values
are checked for finiteness only, in the same order, and the sums as before (used by
`move_into_bounds` only). Plan Sec. 2.3; D006.
"""
function check_state(bed::BedState; check_bounds::Bool = true)
    N = length(bed.P)
    components = ("CO2", "N2")
    for (field, bounds, unit) in (
            (:P, MOCCA_BOUNDS.P, STATE_UNITS.P), (:y, MOCCA_BOUNDS.y, STATE_UNITS.y),
            (:q, MOCCA_BOUNDS.q, STATE_UNITS.q), (:T, MOCCA_BOUNDS.T, STATE_UNITS.T),
            (:T_w, MOCCA_BOUNDS.T_w, STATE_UNITS.T_w),
        )
        values = getfield(bed, field)
        for j in 1:N
            if values isa AbstractMatrix
                for i in 1:2
                    check_value("$(field)_$(components[i])", values[i, j], bounds, unit, "cell $j"; check_bounds)
                end
            else
                check_value(string(field), values[j], bounds, unit, "cell $j"; check_bounds)
            end
        end
    end
    for j in 1:N
        check_sum(bed.y[1, j], bed.y[2, j], "cell $j")
    end
    return bed
end

"""
    check_state(state::PlantState; check_bounds::Bool = true) -> PlantState

`state`, or an `ArgumentError` for the first violation: those of `check_state` on the
bed, then for each device of `PLANT_DEVICES` its inlet and then its outlet port (`P` in
Pa, `T` in K, `y_CO2`, `y_N2`, each finite and within `MOCCA_BOUNDS`, then their sum
within `MOLE_FRACTION_SUM_TOLERANCE` of 1), then its flow `F` (mol s⁻¹, finite only:
Mocca's molar flow is unbounded). Nothing is clamped or renormalised. With
`check_bounds = false`, bed and ports are checked for finiteness and sums only, in the
same order. Plan Sec. 2.3; D006.
"""
function check_state(state::PlantState; check_bounds::Bool = true)
    check_state(state.bed; check_bounds)
    state.devices === nothing && return state
    for (name, device) in zip(PLANT_DEVICES, state.devices)
        for (port, P, T, y) in (
                ("inlet", device.P_in, device.T_in, device.y_in), ("outlet", device.P_out, device.T_out, device.y_out),
            )
            location = "device $name, $port port"
            check_value("P", P, MOCCA_BOUNDS.P, STATE_UNITS.P, location; check_bounds)
            check_value("T", T, MOCCA_BOUNDS.T, STATE_UNITS.T, location; check_bounds)
            check_value("y_CO2", y[1], MOCCA_BOUNDS.y, STATE_UNITS.y, location; check_bounds)
            check_value("y_N2", y[2], MOCCA_BOUNDS.y, STATE_UNITS.y, location; check_bounds)
            check_sum(y[1], y[2], location)
        end
        isfinite(device.F) ||
            throw(ArgumentError("F = $(with_unit(device.F, STATE_UNITS.F)) in device $name is not finite"))
    end
    return state
end

"""
    unit_state(mocca_state::AbstractDict, unit::Symbol, keys::Tuple{Vararg{Symbol}}) -> AbstractDict

The state of `unit` in the Mocca flowsheet state `mocca_state`, or an `ArgumentError`
naming the unit, or the first of the primary variables `keys` it lacks.
"""
function unit_state(mocca_state::AbstractDict, unit::Symbol, keys::Tuple{Vararg{Symbol}})
    haskey(mocca_state, unit) || throw(ArgumentError("the Mocca state has no unit $unit"))
    state = mocca_state[unit]
    for key in keys
        haskey(state, key) || throw(ArgumentError("the Mocca state of unit $unit has no primary variable $key"))
    end
    return state
end

const BED_PRIMARIES = (:Pressure, :y, :AdsorbedConcentration, :Temperature, :WallTemperature)
const DEVICE_PRIMARIES = (
    :InletPressure, :InletTemperature, :InletComposition, :OutletPressure, :OutletTemperature, :OutletComposition,
    :MolarFlow,
)

"""
    port_composition(device_state::AbstractDict, key::Symbol, device::Symbol) -> Tuple

The (CO2, N2) mole fractions (1) of the 2 × 1 composition `key` of a Mocca device state,
or an `ArgumentError` naming the device and key if it has another shape.
"""
function port_composition(device_state::AbstractDict, key::Symbol, device::Symbol)
    y = device_state[key]
    size(y) == (2, 1) || throw(ArgumentError("$key of device $device must be 2 × 1, got size $(size(y))"))
    return (y[1, 1], y[2, 1])
end

"""
    read_plant_state(::Type{V}, mocca_state::AbstractDict, ncells::Integer) where {V <: Real} -> PlantState{V}

The plant state held by one Mocca flowsheet state of `cycle_process` (an entry of the
states `Mocca.simulate_process` returns, or `Mocca.initial_state`), in the number type
`V`: copies of the bed's primaries (row 2 of `:y` as stored) and of the seven primaries
of each device of `PLANT_DEVICES`. Reads only the primary-variable keys. `ArgumentError`
naming a missing unit or primary variable, or both cell counts if the bed does not have
`ncells` cells. The worker of `get_state`, which passes the model's number type, since
Mocca's state values are untyped (`Any`). Plan Sec. 2.3.
"""
function read_plant_state(::Type{V}, mocca_state::AbstractDict, ncells::Integer) where {V <: Real}
    bed = unit_state(mocca_state, BED, BED_PRIMARIES)
    N = length(bed[:Pressure])
    N == ncells || throw(ArgumentError("the Mocca state's bed has $N cells, the model $ncells"))
    bed_state = BedState{V}(
        bed[:Pressure], bed[:y], bed[:AdsorbedConcentration], bed[:Temperature], bed[:WallTemperature],
    )
    devices = map(PLANT_DEVICES) do name
        d = unit_state(mocca_state, name, DEVICE_PRIMARIES)
        DeviceState{V}(
            only(d[:InletPressure]), only(d[:InletTemperature]), port_composition(d, :InletComposition, name),
            only(d[:OutletPressure]), only(d[:OutletTemperature]), port_composition(d, :OutletComposition, name),
            only(d[:MolarFlow]),
        )
    end
    return PlantState{V}(bed_state, devices)
end

"""
    bed_primaries(bed::BedState) -> Dict{Symbol, Any}

The bed's primary variables keyed as Mocca keys them, as copies.
"""
function bed_primaries(bed::BedState)
    return Dict{Symbol, Any}(
        :Pressure => copy(bed.P), :y => copy(bed.y), :AdsorbedConcentration => copy(bed.q),
        :Temperature => copy(bed.T), :WallTemperature => copy(bed.T_w),
    )
end

"""
    device_primaries(device::DeviceState) -> Dict{Symbol, Any}

The device's seven primary variables keyed and shaped as Mocca stores them (one entry
per scalar, 2 × 1 compositions).
"""
function device_primaries(device::DeviceState)
    return Dict{Symbol, Any}(
        :InletPressure => [device.P_in], :InletTemperature => [device.T_in],
        :InletComposition => reshape(collect(device.y_in), 2, 1),
        :OutletPressure => [device.P_out], :OutletTemperature => [device.T_out],
        :OutletComposition => reshape(collect(device.y_out), 2, 1), :MolarFlow => [device.F],
    )
end

"""
    mocca_state(process::Mocca.Process, state::PlantState, ncells::Integer; check_bounds::Bool = true) -> Dict{Symbol, Any}

Mocca's state of the flowsheet of `process` holding `state`, for use as `state0`: with
devices, `Mocca.restart_state` of the bed's and devices' primaries; without, the
devices rebuilt from the bed's end cells with zero flow by
`Mocca.setup_flowsheet_state`, then `Mocca.restart_state`. `check_state` first;
`ArgumentError` naming both cell counts if the bed does not have `ncells` cells, and
naming the element type unless `state` is a `PlantState{Float64}` (Mocca's simulation
path is Float64, and Jutul would promote its storage rather than convert). Inputs are
not mutated. The worker of `set_state`, which keeps `check_bounds = true`; with
`check_bounds = false` (`move_into_bounds` only) the state is checked as
`check_state(state; check_bounds = false)`, and `Mocca.restart_state` moves each value
outside `MOCCA_BOUNDS` to its bound (Jutul's `setup_state`). Plan Sec. 2.3; D006.
"""
function mocca_state(process::Mocca.Process, state::PlantState, ncells::Integer; check_bounds::Bool = true)
    check_state(state; check_bounds)
    N = length(state.bed.P)
    N == ncells || throw(ArgumentError("the plant state has $N cells, the model $ncells"))
    state isa PlantState{Float64} ||
        throw(ArgumentError("the plant state must hold Float64 values for Mocca, got element type $(eltype(state.bed.P))"))
    bed = bed_primaries(state.bed)
    primaries = if state.devices === nothing
        Mocca.setup_flowsheet_state(process.flowsheet; (BED => bed,)...)
    else
        Dict{Symbol, Any}(BED => bed, (PLANT_DEVICES .=> device_primaries.(state.devices))...)
    end
    return Mocca.restart_state(process.model, primaries)
end
