# Helpers of the metric tests (test/haghpanah2013/metrics.jl): synthetic device records and
# the compression energy in closed form.
# Holds no test sets, so that a file run on its own, or in another process group of the
# fast tier, can load these helpers without running metrics.jl's tests.
using CO2CaptureAdsorptionModels

"""
    metrics_synthetic_record(Δt::AbstractVector{<:Real}, F::AbstractVector{<:Real}, y_up::AbstractMatrix{<:Real}, T_up::Real, c_up::AbstractVector{<:Real}, P_in::Real, P_out::Real) -> DeviceRecord

A `DeviceRecord` with step durations `Δt` (s), end times `cumsum(Δt)` (s), molar flows
`F` (mol s⁻¹), upstream compositions `y_up` (2 × n), a constant upstream temperature
`T_up` (K), upstream molar concentrations `c_up` (mol m⁻³) and constant port pressures
`P_in`, `P_out` (Pa).
"""
function metrics_synthetic_record(
        Δt::AbstractVector{<:Real}, F::AbstractVector{<:Real}, y_up::AbstractMatrix{<:Real},
        T_up::Real, c_up::AbstractVector{<:Real}, P_in::Real, P_out::Real,
    )
    n = length(Δt)
    return DeviceRecord(
        cumsum(float.(Δt)), float.(collect(Δt)), float.(collect(F)), float.(Matrix(y_up)),
        fill(float(T_up), n), float.(collect(c_up)), fill(float(P_in), n), fill(float(P_out), n),
    )
end

"""
    metrics_constant_record(Δt::AbstractVector{<:Real}, F::Real, y::NTuple{2, Real}, T_up::Real, c_up::Real, P::Real) -> DeviceRecord

`metrics_synthetic_record` for a constant flow `F` (mol s⁻¹), composition `y`, upstream
temperature `T_up` (K), upstream concentration `c_up` (mol m⁻³) and both port pressures
`P` (Pa).
"""
function metrics_constant_record(
        Δt::AbstractVector{<:Real}, F::Real, y::NTuple{2, Real}, T_up::Real, c_up::Real, P::Real,
    )
    n = length(Δt)
    return metrics_synthetic_record(Δt, fill(F, n), repeat([y[1], y[2]], 1, n), T_up, fill(c_up, n), P, P)
end

"""
    metrics_compression_energy(Q::Real, P::Real, ratio::Real, t::Real, e::EnergyParameters) -> Real

(1/η) γ/(γ − 1) Q P [ratio^((γ − 1)/γ) − 1] t, in J: Eqs. (66)-(69) for a constant face
volumetric flow `Q` = ε π r_in² v (m³ s⁻¹), face pressure `P` (Pa) and pressure ratio
`ratio` (P/P_f for Eqs. (66), (67); P_atm/P for Eqs. (68), (69)) held over a time `t` (s).
"""
function metrics_compression_energy(Q::Real, P::Real, ratio::Real, t::Real, e::EnergyParameters)
    return (1 / e.η) * e.γ / (e.γ - 1) * Q * P * (ratio^((e.γ - 1) / e.γ) - 1) * t
end
