# Plant interface, W8 (noise-free part): the candidate measurement signals of plan
# Sec. 2.7 (question 12 (a)) read from a plant state, and their series at the sampling
# times. SI units throughout; positions in m from z = 0 (the feed end); device order
# PLANT_DEVICES. The noise model (`add_noise`) is not part of this file.

"""
    MeasurementSet{V <: Real}

The configured signals: the column length `L` (m), the positions `T_positions` (m) of
the temperature signals, the positions `P_positions` (m) of the pressure signals,
whether the wall temperature is also measured at `T_positions` (`wall`), and the
`sampling_interval` (s). Positions are in metres, so one set applies to every grid of
the column. Plan Sec. 2.7; question 12 (a).

    MeasurementSet(; L::Real, T_positions::AbstractVector{<:Real}, P_positions::AbstractVector{<:Real}, wall::Bool, sampling_interval::Real) -> MeasurementSet

Copies the positions, promoted to one number type. `ArgumentError` naming the value and
its unit for an `L` or `sampling_interval` that is not positive and finite, and for a
position outside [0, `L`].
"""
struct MeasurementSet{V <: Real}
    L::V
    T_positions::Vector{V}
    P_positions::Vector{V}
    wall::Bool
    sampling_interval::V
    function MeasurementSet{V}(
            L::Real, T_positions::AbstractVector{<:Real}, P_positions::AbstractVector{<:Real}, wall::Bool,
            sampling_interval::Real,
        ) where {V <: Real}
        require_positive_finite(:L, L, "m")
        require_positive_finite(:sampling_interval, sampling_interval, "s")
        for (name, positions) in ((:T_positions, T_positions), (:P_positions, P_positions))
            for z in positions
                isfinite(z) && 0 <= z <= L || throw(
                    ArgumentError("$name holds z = $(with_unit(z, "m")), outside [0, L] with L = $(with_unit(L, "m"))"),
                )
            end
        end
        return new{V}(L, Vector{V}(T_positions), Vector{V}(P_positions), wall, sampling_interval)
    end
end

function MeasurementSet(;
        L::Real, T_positions::AbstractVector{<:Real}, P_positions::AbstractVector{<:Real}, wall::Bool,
        sampling_interval::Real,
    )
    V = promote_type(typeof(L), eltype(T_positions), eltype(P_positions), typeof(sampling_interval))
    return MeasurementSet{V}(L, T_positions, P_positions, wall, sampling_interval)
end

"""
    OUTLET_SIGNALS

The names of the signals that do not depend on a position, in the order `measure`
returns them: the CO2 fraction leaving at z = L (product device) and at z = 0 (extract
device), 1; the molar flows of those two devices, mol s⁻¹; the applied feed CO2
fraction, 1; the feed device's molar flow, mol s⁻¹.
"""
const OUTLET_SIGNALS = ("y_out_L", "y_out_0", "F_out_L", "F_out_0", "y_feed", "F_feed")

"""
    signal_names(set::MeasurementSet) -> Vector{String}

The names of the signals of `set` in the order `measure` returns them: `OUTLET_SIGNALS`,
then `P@z` for each pressure position, `T@z` for each temperature position and, if
`set.wall`, `T_w@z` for each, with `z` in m.
"""
function signal_names(set::MeasurementSet)
    names = collect(String, OUTLET_SIGNALS)
    append!(names, ["P@$z" for z in set.P_positions], ["T@$z" for z in set.T_positions])
    set.wall && append!(names, ["T_w@$z" for z in set.T_positions])
    return names
end

"""
    Measurement{V <: Real}

The noise-free values of the signals of a `MeasurementSet` at one time, in the order of
`signal_names` and in their SI units, and per signal whether it is `available`; an
unavailable value is NaN.
"""
struct Measurement{V <: Real}
    values::Vector{V}
    available::Vector{Bool}
end

"""
    cell_containing(z::Real, L::Real, N::Integer) -> Int

The cell (1 to `N`) of a column of length `L` (m) in `N` equal cells that contains the
position `z` (m) in [0, `L`]: cell j spans ((j - 1) L/N, j L/N], and z = 0 is in cell 1.
The computed quotient N z / L can round above N at z = L for some L; the cell is then N,
since z lies in [0, L] (D2 MEAS-4, question 7 (a)).
Ref: [plant-interface derivation part 2, MEAS-4; question 7 (a)]
"""
cell_containing(z::Real, L::Real, N::Integer) = min(Int(N), max(1, ceil(Int, N * z / L)))

"""
    centre_profile(values::AbstractVector{<:Real}, L::Real, z::Real, name::AbstractString) -> Real

`values` of the `N` cells of a column of length `L` (m), interpolated linearly between
the cell centres `(j - 1/2) L / N` (m) at the position `z` (m) (`profile_at`). A `z`
outside the outer centres is refused with an `ArgumentError` naming the signal `name`,
`z`, the range in m and N: profiles are not extrapolated. Plan Sec. 2.7.
"""
function centre_profile(values::AbstractVector{<:Real}, L::Real, z::Real, name::AbstractString)
    N = length(values)
    z_cells = [(j - 1 / 2) * L / N for j in 1:N]
    first(z_cells) <= z <= last(z_cells) || throw(
        ArgumentError(
            "$name at z = $(with_unit(z, "m")) lies outside the cell centres " *
                "[$(first(z_cells)), $(last(z_cells))] m of the $N-cell grid; profiles are not extrapolated",
        ),
    )
    return profile_at(z_cells, values, z)
end

"""
    measure(set::MeasurementSet, state::PlantState, step::Symbol, feed::FeedInput) -> Measurement

The noise-free signals of `set` in a plant `state` reached in `step` (the step whose
segment produced it; a state at the end of a step belongs to that step) under the
applied `feed`, in the order of `signal_names`. The product device is open in `:ads` and
`:bd`, the extract device in `:evac`, the feed device in `:press` and `:ads`.
- Outlet CO2 fraction at z = L and z = 0 (1): with device primaries, the bed-side
  (inlet) composition of the product or extract device, available while the device is
  open with outflow (`F > 0`); without them, the gas of the end cell (N or 1), available
  while the device is open.
- Outlet flows (mol s⁻¹): the device's molar flow, available while it is open and the
  state carries device primaries.
- Feed CO2 fraction (1): `feed.y_feed`, available in feed steps. Feed flow (mol s⁻¹): the
  feed device's molar flow, available in feed steps with device primaries.
- Pressure (Pa) at each pressure position: the pressure of the cell containing it
  (`cell_containing`); temperatures (K) at each temperature position, of the gas and,
  if `set.wall`, of the wall: linear interpolation between cell centres
  (`centre_profile`). Always available.
Unavailable values are NaN. `ArgumentError` for an unknown step and from
`centre_profile`. Plan Sec. 2.7; question 12 (a).
"""
function measure(set::MeasurementSet, state::PlantState, step::Symbol, feed::FeedInput)
    step_index(step)
    bed, devices = state.bed, state.devices
    N, L = length(bed.P), set.L
    V = promote_type(eltype(bed.P), typeof(feed.y_feed), typeof(L))
    missing_value = convert(V, NaN)
    has_devices = devices !== nothing
    product_open, extract_open, feed_open = step in (:ads, :bd), step === :evac, step in (:press, :ads)
    values, available = V[], Bool[]
    record = (value::Real, flag::Bool) -> (push!(values, flag ? value : missing_value); push!(available, flag))
    for (open, d, cell) in ((product_open, 2, N), (extract_open, 3, 1))
        if has_devices
            device = devices[d]
            record(device.y_in[1], open && device.F > 0)
        else
            record(bed.y[1, cell], open)
        end
    end
    for (open, d) in ((product_open, 2), (extract_open, 3))
        record(has_devices ? devices[d].F : missing_value, open && has_devices)
    end
    record(feed.y_feed, feed_open)
    record(has_devices ? devices[1].F : missing_value, feed_open && has_devices)
    for z in set.P_positions
        record(bed.P[cell_containing(z, L, N)], true)
    end
    for z in set.T_positions
        record(centre_profile(bed.T, L, z, "T"), true)
    end
    if set.wall
        for z in set.T_positions
            record(centre_profile(bed.T_w, L, z, "T_w"), true)
        end
    end
    return Measurement{V}(values, available)
end

"""
    value_type(::Type{Measurement{V}}) where {V <: Real} -> Type

The number type `V` of the values of a `Measurement{V}`.
"""
value_type(::Type{Measurement{V}}) where {V <: Real} = V

"""
    MeasurementSeries{V <: Real}

Noise-free signals of one step at its sample times: the `step`, the step-local sample
times `t` (s), the `values` (signals × samples, in the order of `signal_names` and their
SI units; NaN where unavailable) and the `available` flags of the same size.
"""
struct MeasurementSeries{V <: Real}
    step::Symbol
    t::Vector{V}
    values::Matrix{V}
    available::Matrix{Bool}
end

"""
    measurement_series(set::MeasurementSet, step::Symbol, t::AbstractVector{<:Real}, states::AbstractVector{<:PlantState}, feeds::AbstractVector{<:FeedInput}) -> MeasurementSeries

`measure` of `set` at each sample of `step`: the plant `states[k]` at the step-local time
`t[k]` (s) under the applied `feeds[k]`. `ArgumentError` for vectors of unequal length,
times that do not increase strictly, and a time that is not a positive integer multiple
of `set.sampling_interval` (s), compared exactly. Plan Sec. 2.7.
"""
function measurement_series(
        set::MeasurementSet, step::Symbol, t::AbstractVector{<:Real}, states::AbstractVector{<:PlantState},
        feeds::AbstractVector{<:FeedInput},
    )
    n = length(t)
    length(states) == n && length(feeds) == n || throw(
        ArgumentError("t, states and feeds must have equal lengths, got $n, $(length(states)) and $(length(feeds))"),
    )
    for k in 1:n
        t[k] > 0 && is_multiple(t[k], set.sampling_interval) || throw(
            ArgumentError(
                "sample time $(with_unit(t[k], "s")) is not a positive multiple of the sampling interval " *
                    with_unit(set.sampling_interval, "s"),
            ),
        )
        k == 1 || t[k] > t[k - 1] ||
            throw(ArgumentError("sample times must increase, got $(with_unit(t[k], "s")) after $(with_unit(t[k - 1], "s"))"))
    end
    measurements = [measure(set, states[k], step, feeds[k]) for k in 1:n]
    V = promote_type(eltype(t), value_type(eltype(measurements)))
    values = Matrix{V}(undef, length(signal_names(set)), n)
    available = Matrix{Bool}(undef, size(values))
    for (k, m) in enumerate(measurements)
        values[:, k] = m.values
        available[:, k] = m.available
    end
    return MeasurementSeries{V}(step, collect(V, t), values, available)
end
