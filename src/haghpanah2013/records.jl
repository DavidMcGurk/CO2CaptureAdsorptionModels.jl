# Device records: plain arrays read out of a Mocca result, one entry per accepted solver
# step, from which the metrics of metrics.jl are computed. Component order (CO2, N2).

"""
    DeviceRecord{T}

One device of a flowsheet over a run, one entry per accepted solver step `k`.

# Fields
- `t::Vector{T}`: end time of each step, s, cumulative from the start of the run.
- `Δt::Vector{T}`: length of each step, s.
- `F::Vector{T}`: molar flow through the device, mol s⁻¹, positive in the device's own
  direction (into the bed for the feed device, out of the bed for the product and
  extract devices).
- `y_up::Matrix{T}`: 2 × n mole fractions (CO2, N2) of the upstream port of each step,
  the inlet port if `F ≥ 0` and the outlet port otherwise, 1.
- `T_up::Vector{T}`: temperature of the upstream port, K.
- `c_up::Vector{T}`: total molar concentration of the gas at the upstream port, mol m⁻³.
- `P_in::Vector{T}`, `P_out::Vector{T}`: pressures of the device's inlet and outlet
  ports, Pa.

Constructed positionally in field order, `DeviceRecord(t, Δt, F, y_up, T_up, c_up, P_in,
P_out)`, with the entries promoted to a common number type. Every vector must have one
entry per step, `y_up` two rows and one column per step, and every `Δt` must be positive.
"""
struct DeviceRecord{T <: Real}
    t::Vector{T}
    Δt::Vector{T}
    F::Vector{T}
    y_up::Matrix{T}
    T_up::Vector{T}
    c_up::Vector{T}
    P_in::Vector{T}
    P_out::Vector{T}
    function DeviceRecord{T}(
            t::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, F::AbstractVector{<:Real},
            y_up::AbstractMatrix{<:Real}, T_up::AbstractVector{<:Real}, c_up::AbstractVector{<:Real},
            P_in::AbstractVector{<:Real}, P_out::AbstractVector{<:Real},
        ) where {T <: Real}
        n = length(t)
        for (name, values) in ((:Δt, Δt), (:F, F), (:T_up, T_up), (:c_up, c_up), (:P_in, P_in), (:P_out, P_out))
            length(values) == n ||
                throw(ArgumentError("$name must have one entry per step ($n), got $(length(values))"))
        end
        size(y_up) == (2, n) ||
            throw(ArgumentError("y_up must be 2 × $n (CO2, N2 per step), got $(join(size(y_up), " × "))"))
        all(>(0), Δt) || throw(ArgumentError("Δt must be positive, got $(minimum(Δt)) s"))
        return new{T}(t, Δt, F, y_up, T_up, c_up, P_in, P_out)
    end
end

"""
    DeviceRecord(t::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, F::AbstractVector{<:Real}, y_up::AbstractMatrix{<:Real}, T_up::AbstractVector{<:Real}, c_up::AbstractVector{<:Real}, P_in::AbstractVector{<:Real}, P_out::AbstractVector{<:Real}) -> DeviceRecord

A `DeviceRecord` from its fields in order, promoted to a common number type; units as
in the struct's fields.
"""
function DeviceRecord(
        t::AbstractVector{<:Real}, Δt::AbstractVector{<:Real}, F::AbstractVector{<:Real},
        y_up::AbstractMatrix{<:Real}, T_up::AbstractVector{<:Real}, c_up::AbstractVector{<:Real},
        P_in::AbstractVector{<:Real}, P_out::AbstractVector{<:Real},
    )
    T = promote_type(map(eltype, (t, Δt, F, y_up, T_up, c_up, P_in, P_out))...)
    return DeviceRecord{T}(t, Δt, F, y_up, T_up, c_up, P_in, P_out)
end

"""
    SimulatedSteps{S <: AbstractVector, T <: AbstractVector{<:Real}}

The states and lengths of the accepted solver steps of a Mocca simulation, or of a part
of one, as this package's own type, so that no Mocca type is constructed outside Mocca:
for example one chunk of a breakthrough from `Mocca.simulate_process`, or one cycle of a
`Mocca.simulate` result of several cycles.

# Fields
- `states::S`: one Mocca flowsheet state per accepted step, at the end of the step.
- `timesteps::T`: the length of each step, s.

Constructed as `SimulatedSteps(states, timesteps)`. Both must have one entry per step,
and every step length must be positive.
"""
struct SimulatedSteps{S <: AbstractVector, T <: AbstractVector{<:Real}}
    states::S
    timesteps::T
    function SimulatedSteps(states::AbstractVector, timesteps::AbstractVector{<:Real})
        length(states) == length(timesteps) ||
            throw(ArgumentError("need one state per step, got $(length(states)) states and $(length(timesteps)) steps"))
        all(>(0), timesteps) || throw(ArgumentError("step lengths must be positive, got $(minimum(timesteps)) s"))
        return new{typeof(states), typeof(timesteps)}(states, timesteps)
    end
end

"""
    SimulationSteps

The accepted solver steps of a simulation, as functions of this package take them:
either a `SimulatedSteps` or the result `Mocca.simulate` returns, of which only the
fields `states` and `timesteps` (s) are read.
"""
const SimulationSteps = Union{SimulatedSteps, Mocca.ProcessResult}

"""
    device_record(result::SimulationSteps, process::Mocca.Process, device::Symbol) -> DeviceRecord

The record of `device` over every accepted solver step of `result`, a simulation of
`process` (`SimulationSteps`): end times `cumsum(result.timesteps)` and step lengths in
s, Mocca's
`:MolarFlow` in mol s⁻¹, and the composition, temperature (K) and molar concentration
(mol m⁻³) of the upstream port (inlet if the flow is non-negative, outlet otherwise),
with both port pressures in Pa. The concentration is Mocca's ideal-gas
`molar_concentration` of the process gas at the upstream port, so it carries Mocca's gas
constant (D005). The gas must have the two components (CO2, N2). The flows are Mocca's
device flows at the bed ends, not the face values of SI Table 2 (D008); a backflow
through an outlet valve carries the valve's boundary gas (D009).
"""
function device_record(result::SimulationSteps, process::Mocca.Process, device::Symbol)
    states, Δt = result.states, result.timesteps
    isempty(states) && throw(ArgumentError("the result holds no states"))
    length(Δt) == length(states) ||
        throw(ArgumentError("the result holds $(length(states)) states and $(length(Δt)) time steps"))
    haskey(first(states), device) || throw(ArgumentError("the result holds no device $device"))
    ncomponents = size(first(states)[device][:InletComposition], 1)
    ncomponents == 2 ||
        throw(ArgumentError("device $device carries $ncomponents components, expected 2 (CO2, N2)"))

    thermodynamics = process.flowsheet.gas.thermodynamics
    ports = [state[device] for state in states]
    F = [port[:MolarFlow][1] for port in ports]
    forward = F .>= 0
    P_in = [port[:InletPressure][1] for port in ports]
    P_out = [port[:OutletPressure][1] for port in ports]
    T_up = [
        forward[k] ? ports[k][:InletTemperature][1] : ports[k][:OutletTemperature][1]
            for k in eachindex(ports)
    ]
    y_up = stack(
        forward[k] ? ports[k][:InletComposition][:, 1] : ports[k][:OutletComposition][:, 1]
            for k in eachindex(ports)
    )
    P_up = ifelse.(forward, P_in, P_out)
    c_up = Mocca.molar_concentration.(Ref(thermodynamics), P_up, T_up)
    return DeviceRecord(cumsum(Δt), Δt, F, y_up, T_up, c_up, P_in, P_out)
end

"""
    restrict(rec::DeviceRecord, t_start::Real, t_end::Real) -> DeviceRecord

The steps of `rec` that lie in the window (`t_start`, `t_end`], both in s, as a new
record; the end times stay measured from the start of the run. A step belongs to the
window that holds its midpoint `t - Δt/2`. For steps that do not straddle `t_start` or
`t_end` (Mocca divides each stage into steps), these are the steps whose end time lies
in (`t_start`, `t_end`].
"""
function restrict(rec::DeviceRecord, t_start::Real, t_end::Real)
    t_end > t_start || throw(ArgumentError("t_end must exceed t_start, got $t_end s ≤ $t_start s"))
    # The end times are cumulative sums of the steps and carry their rounding: the last
    # step of a stage can end a few ulp after the stage, so the test is on the midpoint.
    k = findall(t_start .< rec.t .- rec.Δt ./ 2 .<= t_end)
    return DeviceRecord(
        rec.t[k], rec.Δt[k], rec.F[k], rec.y_up[:, k], rec.T_up[k], rec.c_up[k], rec.P_in[k], rec.P_out[k],
    )
end

"""
    step_windows(o::OperatingParameters; cycle::Integer = 1) -> NamedTuple

The (start, end) times in s of the pressurisation, adsorption, blowdown and evacuation
steps of cycle number `cycle` (from 1), as a NamedTuple with keys `press`, `ads`, `bd`,
`evac`, measured from the start of the first cycle. The cycles follow each other with no
idle time. Ref: [haghpanah2013, Sec. 7.5; Table 4; U9]
"""
function step_windows(o::OperatingParameters; cycle::Integer = 1)
    cycle >= 1 || throw(ArgumentError("cycle must be at least 1, got $cycle"))
    t_0 = (cycle - 1) * t_cycle(o)
    t_1 = t_0 + o.t_press
    t_2 = t_1 + o.t_ads
    t_3 = t_2 + o.t_bd
    t_4 = t_3 + o.t_evac
    return (press = (t_0, t_1), ads = (t_1, t_2), bd = (t_2, t_3), evac = (t_3, t_4))
end
