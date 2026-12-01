# Tests M1-M8 of docs/plans/haghpanah2013-reproduction-a2-tests.md: cycle metrics of
# haghpanah2013 Eqs. (60)-(72) on synthetic device records and vectors. Every expected
# value is a closed form written here from the spec's equations, with the parameter
# structs' values (or the spec's printed constants) as inputs.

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

@testset "M1: moles per step Σ F y_up Δt, evacuation towards Z = 0, backflow subtracted [haghpanah2013, Eqs. (62)-(64), E3, E4]" begin
    p = haghpanah2013_parameters()
    c = p.column
    o = p.operating
    A = π * c.r_in^2
    P_0, T_0, v_0 = o.P_H, c.T_feed, o.v_feed
    y = (o.y_feed, 1 - o.y_feed)

    # A constant face state away from the reference values, so that P̄, T̄, v̄ ≠ 1.
    P_face, T_face, v_face = 0.6 * P_0, 1.1 * T_0, 0.4 * v_0
    c_face = P_face / (c.R * T_face)
    F = c.ε * A * v_face * c_face
    Δt = [0.5, 1.0, 0.25, 2.0, 1.25]
    t_step = 5.0
    rec = metrics_constant_record(Δt, F, y, T_face, c_face, P_face)
    n = component_moles(rec)
    # Eq. (62) with E3: the dimensionless integral over τ_step = t_step v_0/L times L/v_0.
    P̄, T̄, v̄ = P_face / P_0, T_face / T_0, v_face / v_0
    τ_step = t_step * v_0 / c.L
    for i in 1:2
        expected = P_0 * v_0 / (c.R * T_0) * c.ε * A * (v̄ * y[i] * P̄ / T̄) * τ_step * (c.L / v_0)
        # Same arithmetic reordered: a few ulp.
        @test n[i] ≈ expected rtol = 1.0e-12
    end

    # Extract device in the evacuation: F > 0 is flow out of the bed towards Z = 0 (E4 (b)),
    # with a backflow interval (F < 0) whose composition is the boundary's.
    F_out = 0.03
    y_bed = (0.6, 0.4)
    y_boundary = (0.9, 0.1)
    Δt_out = [1.0, 2.0, 0.5]
    Δt_back = [0.25, 0.75]
    F_back = -0.3 * F_out
    Δt_all = vcat(Δt_out, Δt_back)
    F_all = vcat(fill(F_out, 3), fill(F_back, 2))
    y_all = hcat(repeat([y_bed[1], y_bed[2]], 1, 3), repeat([y_boundary[1], y_boundary[2]], 1, 2))
    c_up = 10.0
    evac = metrics_synthetic_record(Δt_all, F_all, y_all, T_0, fill(c_up, 5), c_up * c.R * T_0, o.P_L)
    n_evac = component_moles(evac)
    for i in 1:2
        forward = F_out * y_bed[i] * 3.5
        expected = forward + F_back * y_boundary[i] * 1.0
        # Same arithmetic reordered: a few ulp.
        @test n_evac[i] ≈ expected rtol = 1.0e-12
        @test 0 < n_evac[i] < forward
    end
end

@testset "M2: right-endpoint sum exact for piecewise-constant flow, order 1 on the Eq. (57) ramp [haghpanah2013, Eq. (57), Q2]" begin
    p = haghpanah2013_parameters()
    c = p.column
    o = p.operating
    A = π * c.r_in^2
    y = (o.y_feed, 1 - o.y_feed)

    # Piecewise-constant flow F_j on pieces of length D_j, each split into solver steps
    # whose ends fall on the piece boundaries.
    F_piece = [0.8, 0.3, 1.1]
    D_piece = [2.0, 3.0, 1.5]
    substeps = [[0.5, 1.5], [1.0, 1.0, 1.0], [0.25, 1.25]]
    Δt = reduce(vcat, substeps)
    F = reduce(vcat, [fill(F_piece[j], length(substeps[j])) for j in 1:3])
    rec = metrics_synthetic_record(Δt, F, repeat([y[1], y[2]], 1, length(Δt)), c.T_feed, fill(40.0, length(Δt)), o.P_H, o.P_H)
    n = component_moles(rec)
    for i in 1:2
        # Exact integral of a piecewise-constant function; only round-off remains.
        @test n[i] ≈ y[i] * sum(F_piece .* D_piece) rtol = 1.0e-12
    end

    # Pressurisation inflow following the ramp of Eq. (57), τ L/v_0 = t from the start of
    # the step (U11): F(t) = F_ref (P_H − P(t))/(P_H − P_L) = F_ref e^{−λt}.
    P_57 = t -> o.P_H - (o.P_H - o.P_L) * exp(-o.λ * t)
    F_ref = c.ε * A * o.v_feed * o.P_H / (c.R * c.T_feed)
    exact = y[1] * F_ref * (1 - exp(-o.λ * o.t_press)) / o.λ
    errors = Float64[]
    for k in 0:4
        nsteps = 30 * 2^k
        h = o.t_press / nsteps
        t_end = h .* (1:nsteps)
        F_ramp = F_ref .* (o.P_H .- P_57.(t_end)) ./ (o.P_H - o.P_L)
        ramp = metrics_synthetic_record(fill(h, nsteps), F_ramp, repeat([y[1], y[2]], 1, nsteps), c.T_feed, fill(40.0, nsteps), o.P_H, o.P_H)
        push!(errors, abs(component_moles(ramp)[1] - exact))
    end
    orders = log2.(errors[1:(end - 1)] ./ errors[2:end])
    @test length(orders) == 4
    for order in orders
        # Right-endpoint rule: error (h/2)(F(0) − F(t_press)) + O(h²); λh ≤ 0.25 here.
        @test abs(order - 1) ≤ 0.1
    end
end

@testset "M3: purity and recovery as fractions, N2 moles as for CO2 [haghpanah2013, Eqs. (60), (61), (64), M3]" begin
    p = haghpanah2013_parameters()
    c = p.column
    o = p.operating
    y_feed = (o.y_feed, 1 - o.y_feed)

    # Evacuation product with two compositions over two intervals.
    F_1, y_1, t_1 = 0.05, (0.7, 0.3), 2.0
    F_2, y_2, t_2 = 0.02, (0.95, 0.05), 3.0
    evac = metrics_synthetic_record(
        [t_1, t_2], [F_1, F_2], hcat([y_1[1], y_1[2]], [y_2[1], y_2[2]]), c.T_feed, [5.0, 3.0], o.P_L, o.P_L,
    )
    n_evac = component_moles(evac)
    n_CO2 = F_1 * y_1[1] * t_1 + F_2 * y_2[1] * t_2
    n_N2 = F_1 * y_1[2] * t_1 + F_2 * y_2[2] * t_2
    # Same arithmetic reordered: a few ulp.
    @test n_evac[2] ≈ n_N2 rtol = 1.0e-12
    # rtol 1e-12: one sum and one quotient, as in Eq. (60); a few ulp.
    @test CO2CaptureAdsorptionModels.purity(n_evac) ≈ n_CO2 / (n_CO2 + n_N2) rtol = 1.0e-12
    @test CO2CaptureAdsorptionModels.purity((n_N2, n_CO2)) ≈ n_N2 / (n_CO2 + n_N2) rtol = 1.0e-12
    @test 0 < CO2CaptureAdsorptionModels.purity(n_evac) < 1

    # Feed in pressurisation and adsorption (Eq. 62).
    press = metrics_constant_record([5.0, 5.0, 5.0], 0.04, y_feed, c.T_feed, 30.0, o.P_H)
    ads = metrics_constant_record([7.5, 7.5], 0.06, y_feed, c.T_feed, 40.0, o.P_H)
    n_press = component_moles(press)[1]
    n_ads = component_moles(ads)[1]
    expected_press = 0.04 * y_feed[1] * 15.0
    expected_ads = 0.06 * y_feed[1] * 15.0
    # rtol 1e-12: same sums and quotient as the closed form, in another order; a few ulp.
    @test CO2CaptureAdsorptionModels.recovery(n_evac[1], n_press, n_ads) ≈ n_CO2 / (expected_press + expected_ads) rtol = 1.0e-12
    @test 0 < CO2CaptureAdsorptionModels.recovery(n_evac[1], n_press, n_ads) < 1
end

@testset "M4: step energies with pointwise zero branches [haghpanah2013, Eqs. (66)-(69), E4, E5, U8]" begin
    p = haghpanah2013_parameters()
    c = p.column
    e = p.energy
    A = π * c.r_in^2
    Q = c.ε * A * 0.8
    Δt = [1.0, 0.5, 2.0, 1.5]
    t = 5.0
    n = length(Δt)
    above = 1.5e5
    below = 0.6e5
    @test above > e.P_f && above > e.P_atm && below < e.P_f && below < e.P_atm

    # rtol 1e-12 throughout M4: the closed form of Eqs. (66)-(69) summed over steps of
    # constant Q and P, in another operation order; a few ulp.
    # Eq. (66): as printed above P_f, zero at and below it.
    @test E_press(fill(Q, n), fill(above, n), Δt, e) ≈ metrics_compression_energy(Q, above, above / e.P_f, t, e) rtol = 1.0e-12
    @test E_press(fill(Q, n), fill(below, n), Δt, e) == 0
    @test E_press(fill(Q, n), fill(e.P_f, n), Δt, e) == 0
    # Base-case VSA pressurisation on the Eq. (57) ramp stays at or below P_H = P_f.
    o = p.operating
    t_end = cumsum(fill(1.0, 15))
    P_57 = o.P_H .- (o.P_H - o.P_L) .* exp.(-o.λ .* t_end)
    @test o.P_H ≤ e.P_f
    @test E_press(fill(Q, 15), P_57, fill(1.0, 15), e) == 0
    # A step crossing P_f counts only the part above it (U8 (a)).
    mixed = [below, below, above, above]
    # rtol 1e-12: only the steps above P_f summed, otherwise as above.
    @test E_press(fill(Q, n), mixed, Δt, e) ≈ metrics_compression_energy(Q, above, above / e.P_f, 3.5, e) rtol = 1.0e-12

    # Eq. (67): no zero branch, so below P_f the bracket is negative as printed.
    # rtol 1e-12: same closed form, another operation order; a few ulp.
    @test E_ads(fill(Q, n), fill(above, n), Δt, e) ≈ metrics_compression_energy(Q, above, above / e.P_f, t, e) rtol = 1.0e-12
    expected_below = metrics_compression_energy(Q, below, below / e.P_f, t, e)
    @test expected_below < 0
    # rtol 1e-12: as above, with a negative bracket; a few ulp.
    @test E_ads(fill(Q, n), fill(below, n), Δt, e) ≈ expected_below rtol = 1.0e-12

    # Eq. (68): as printed below 1 bar = P_atm, zero at and above it; crossing counts the part below.
    # rtol 1e-12: same closed form, another operation order; a few ulp.
    @test E_bd(fill(Q, n), fill(below, n), Δt, e) ≈ metrics_compression_energy(Q, below, e.P_atm / below, t, e) rtol = 1.0e-12
    @test E_bd(fill(Q, n), fill(above, n), Δt, e) == 0
    @test E_bd(fill(Q, n), fill(e.P_atm, n), Δt, e) == 0
    crossing = [above, above, below, below]
    # rtol 1e-12: only the steps below P_atm summed; a few ulp.
    @test E_bd(fill(Q, n), crossing, Δt, e) ≈ metrics_compression_energy(Q, below, e.P_atm / below, 3.5, e) rtol = 1.0e-12

    # Eq. (69) with E5 (a): zero at and above P_atm; Q positive towards Z = 0 (E4 (b)).
    # rtol 1e-12: same closed form, another operation order; a few ulp.
    @test E_evac(fill(Q, n), fill(below, n), Δt, e) ≈ metrics_compression_energy(Q, below, e.P_atm / below, t, e) rtol = 1.0e-12
    @test E_evac(fill(Q, n), fill(below, n), Δt, e) > 0
    @test E_evac(fill(Q, n), fill(above, n), Δt, e) == 0
    @test E_evac(fill(Q, n), fill(e.P_atm, n), Δt, e) == 0
    # rtol 1e-12: only the steps below P_atm summed; a few ulp.
    @test E_evac(fill(Q, n), crossing, Δt, e) ≈ metrics_compression_energy(Q, below, e.P_atm / below, 3.5, e) rtol = 1.0e-12
    # Backflow (Q < 0) signed as printed: it subtracts.
    Q_back = [Q, Q, -0.25 * Q, Q]
    expected_back = metrics_compression_energy(Q, below, e.P_atm / below, 1.0 + 0.5 + 1.5, e) +
        metrics_compression_energy(-0.25 * Q, below, e.P_atm / below, 2.0, e)
    # rtol 1e-12: two closed-form terms of opposite sign, neither much larger; a few ulp.
    @test E_evac(Q_back, fill(below, n), Δt, e) ≈ expected_back rtol = 1.0e-12
end

@testset "M5: adsorption energy from v̄ = 1 and the half-cell inlet pressure, not from F/c [haghpanah2013, Eqs. (14), (36), (67), SI Table 2, Q2]" begin
    p = haghpanah2013_parameters()
    c = p.column
    o = p.operating
    e = p.energy
    A = π * c.r_in^2
    ncells = 10
    P_0, v_0 = o.P_H, o.v_feed
    # A synthetic end-cell pressure above P_H, as in the adsorption step whose product end
    # is held at P_H; any value ≠ P_H separates the two versions below.
    P_1 = 1.03 * o.P_H

    # Eq. (36) in its printed dimensionless form, v̄_0.5 = 1 (Eq. 14), ΔZ = 1/N.
    ΔZ = 1 / ncells
    group = (4 / 150) * (c.ε / (1 - c.ε))^2 * c.r_p^2 * P_0 / (c.μ * v_0 * c.L)
    P_05 = P_0 * (P_1 / P_0 + 1 * (ΔZ / 2) / group)
    # Same formula, different operation order and scaling.
    @test inlet_face_pressure(P_1, o.v_feed, ncells, c) ≈ P_05 rtol = 1.0e-12

    nsteps = 15
    h = o.t_ads / nsteps
    Δt = fill(h, nsteps)
    Q = c.ε * A * o.v_feed
    P_face = fill(inlet_face_pressure(P_1, o.v_feed, ncells, c), nsteps)
    expected = metrics_compression_energy(Q, P_05, P_05 / e.P_f, o.t_ads, e)
    # rtol 1e-12: Eq. (67) summed over equal steps against the product with t_ads; a few ulp.
    @test E_ads(fill(Q, nsteps), P_face, Δt, e) ≈ expected rtol = 1.0e-12

    # A volumetric-flow feed device: F = Q P_1/(R T), upstream concentration at P_H, so
    # F/c_up = Q P_1/P_H ≠ Q. An energy built from it must not match Eq. (67).
    F = Q * P_1 / (c.R * c.T_feed)
    c_up = o.P_H / (c.R * c.T_feed)
    feed = metrics_constant_record(Δt, F, (o.y_feed, 1 - o.y_feed), c.T_feed, c_up, o.P_H)
    Q_from_F = face_flow(feed)
    # rtol 1e-12: F/c_up against Q P_1/P_H, the same quotient reordered; a few ulp.
    @test Q_from_F ≈ fill(Q * P_1 / o.P_H, nsteps) rtol = 1.0e-12
    @test expected != 0
    # rtol 1e-12, as above: the F/c version differs by P_1/P_H − 1 = 3e-2, far outside it.
    @test !isapprox(E_ads(Q_from_F, P_face, Δt, e), expected; rtol = 1.0e-12)
end

@testset "M6: specific energy in J kg⁻¹; kWh t⁻¹ only at output [haghpanah2013, Eq. (70), M4]" begin
    p = haghpanah2013_parameters()
    e = p.energy
    # M4: M_CO2 = 44.0095 g mol⁻¹ (NIST), a printed spec constant used as input.
    M_CO2 = 0.0440095
    E_total = 2.5e6
    n_CO2_evac = 12.0
    expected = E_total / (n_CO2_evac * M_CO2)
    # rtol 1e-12: one product and one quotient, in another order; a few ulp.
    @test E_T(E_total, n_CO2_evac, e) ≈ expected rtol = 1.0e-12
    # 1 kWh = 3.6e6 J, 1 t = 1e3 kg; rtol 1e-12: one multiply and one divide; a few ulp.
    @test kWh_per_t(expected) ≈ expected * 1.0e3 / 3.6e6 rtol = 1.0e-12
    @test kWh_per_t(3.6e3) ≈ 1 rtol = 1.0e-12
end

@testset "M7: productivity per bed volume over the cycle time; energy penalty [haghpanah2013, Eqs. (71), (72), M5, M6, U9]" begin
    p = haghpanah2013_parameters()
    c = p.column
    o = p.operating
    e = p.energy
    t_cycle = o.t_press + o.t_ads + o.t_bd + o.t_evac
    # rtol 1e-12: a sum of four durations, possibly in another order; a few ulp.
    @test CO2CaptureAdsorptionModels.t_cycle(o) ≈ t_cycle rtol = 1.0e-12
    n_CO2_evac = 3.2
    # rtol 1e-12: one quotient by a product with π, in another operation order; a few ulp.
    @test CO2CaptureAdsorptionModels.productivity(n_CO2_evac, c, t_cycle) ≈ n_CO2_evac / (π * c.r_in^2 * c.L * t_cycle) rtol = 1.0e-12

    # M6: 90 % capture of 10 000 t CO2 per day from a 500 MW plant, in SI.
    m_dot_CO2_emitted = 10_000 * 1.0e3 / 86_400
    P_plant = 500.0e6
    E_specific = 5.0e5
    # rtol 1e-12: three products and one quotient, in another order; a few ulp.
    @test energy_penalty(E_specific, e) ≈ E_specific * 0.9 * m_dot_CO2_emitted / P_plant rtol = 1.0e-12
end

@testset "M8: CSS after 5 consecutive cycles with CO2 balance error below 0.5 % [D001, estupinanperez2019, Eq. (1), pai2020 9.2, Q4]" begin
    for (n_in, n_out) in ((2.0, 1.99), (2.0, 2.03), (1.0, 0.25))
        # rtol 1e-12: one difference, one quotient and × 100, in another order; a few ulp.
        @test css_error(n_in, n_out) ≈ abs(n_in - n_out) / n_in * 100 rtol = 1.0e-12
    end

    n_in = fill(1.0, 6)
    n_out = [0.9, 0.996, 1.004, 0.998, 1.001, 0.9999]
    errors = css_error.(n_in, n_out)
    # rtol 1e-12: as above, elementwise.
    @test errors ≈ abs.(n_in .- n_out) ./ n_in .* 100 rtol = 1.0e-12
    @test css_reached(errors) == 6

    # Five consecutive below 0.5 %: reached at the fifth of them.
    @test css_reached([4.0, 1.5, 0.45, 0.3, 0.2, 0.1, 0.05]) == 7
    # No minimum cycle count beyond the five (Q4).
    @test css_reached([0.4, 0.3, 0.2, 0.1, 0.05]) == 5
    # Four below only.
    @test css_reached([4.0, 0.4, 0.3, 0.2, 0.1]) === nothing
    # A cycle at 0.5 % (not strictly below) resets the count.
    interrupted = [0.4, 0.3, 0.5, 0.2, 0.1, 0.05, 0.01]
    @test css_reached(interrupted) === nothing
    @test css_reached(vcat(interrupted, 0.02)) == 8
    @test css_reached([0.4, 0.3, 0.6, 0.2, 0.1, 0.05, 0.01]) === nothing
end
