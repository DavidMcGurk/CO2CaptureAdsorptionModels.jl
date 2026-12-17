# Tests EB14-EB19 (with EB15 (b), (c), EB17 (b) and EB19 (b)), EB26 and EB27 of docs/plans/haghpanah2013-reproduction-x1-error-budget.md
# (Sec. 4, bed-end flows; W4, W5): the paper's face values and bed-end amounts, D008 and
# D009. Expected values are closed forms of the signed spec rows evaluated here on chosen
# inputs, or, for EB17 and EB18, Mocca's own device records on the shared N = 10 cycle
# fixture. Nothing is written.
using CO2CaptureAdsorptionModels
using Mocca: Mocca

isdefined(@__MODULE__, :haghpanah2013_fixtures) || include("fixtures.jl")
@isdefined(call_sandbox) || include("../sandbox.jl")
@isdefined(metrics_synthetic_record) || include("metrics_helpers.jl")

const CCAM_FACES = CO2CaptureAdsorptionModels

"""
    faces_darcy_group(c::ColumnParameters, P_0::Real, v_0::Real) -> Real

[(4/150) (ε/(1-ε))²] r_p² P_0/(μ v_0 L), 1: the group of Eqs. (34)-(36) as the spec
prints it, with P_0 in Pa and v_0 in m s⁻¹.
"""
faces_darcy_group(c::ColumnParameters, P_0::Real, v_0::Real) =
    (4 / 150) * (c.ε / (1 - c.ε))^2 * c.r_p^2 * P_0 / (c.μ * v_0 * c.L)

@testset "EB14: valve face velocity from the end-cell and face pressures [haghpanah2013, Eqs. (6), (34), (35); Sec. 9.3]" begin
    # A Table 6 row, so that v_0 ≠ 1 m s⁻¹ and P_0 enter the dimensionless form.
    p = haghpanah2013_parameters(table6_operating(7000.0))
    c = p.column
    P_0, v_0 = p.operating.P_H, p.operating.v_feed
    @test v_0 != 1
    N = 25
    ΔZ = 1 / N
    K = faces_darcy_group(c, P_0, v_0)
    P_end, P_face = 0.62e5, 0.55e5
    # Eq. (35): v̄_{N+0.5} = -(2/ΔZ) K (P̄_{N+0.5} - P̄_N), outward at Z = 1.
    v_35 = -(2 / ΔZ) * K * (P_face / P_0 - P_end / P_0) * v_0
    # Eq. (34): v̄_0.5 = -(2/ΔZ) K (P̄_1 - P̄_0.5), along +Z, so outward at Z = 0 is its negative.
    v_34 = -(2 / ΔZ) * K * (P_end / P_0 - P_face / P_0) * v_0
    # rtol 1e-12 throughout: the same few operations in another order; a few ulp.
    @test face_velocity_valve(P_end, P_face, N, c) ≈ v_35 rtol = 1.0e-12
    @test -face_velocity_valve(P_end, P_face, N, c) ≈ v_34 rtol = 1.0e-12
    @test face_velocity_valve(P_end, P_face, N, c) > 0
    @test face_velocity_valve(P_end, P_end, N, c) == 0
    @test face_velocity_valve(P_face, P_end, N, c) == -face_velocity_valve(P_end, P_face, N, c)
    @test_throws ArgumentError face_velocity_valve(P_end, P_face, 0, c)
    @test_throws ArgumentError face_velocity_valve(-P_end, P_face, N, c)
    @test_throws ArgumentError face_velocity_valve(P_end, 0.0, N, c)
end

@testset "EB15: Danckwerts face composition and temperature at a feed end [haghpanah2013, SI Table 2; Secs. 7.6, 7.7; A2; Eq. (42)]" begin
    y_1, y_feed, vbar, Pe, ΔZ = 0.4, 0.15, 0.8, 300.0, 0.02
    a = vbar * Pe * ΔZ / 2
    # rtol 1e-12: the SI Table 2 row evaluated in another order; a few ulp.
    @test danckwerts_face_y(y_1, y_feed, vbar, Pe, ΔZ) ≈ (y_1 + y_feed * a) / (1 + a) rtol = 1.0e-12
    @test danckwerts_face_y(y_feed, y_feed, vbar, Pe, ΔZ) ≈ y_feed rtol = 1.0e-12
    # T̄_0.5 = (T̄_1 + T̄_feed v̄ Pe_h ΔZ/2)/(1 + v̄ Pe_h ΔZ/2) (A2), in K with T_0 = 298.15 K and
    # T_feed ≠ T_0, so that the T̄_feed of A2 is tested.
    T_0, T_1, T_feed, Pe_h = 298.15, 330.0, 305.0, 5000.0
    a_h = vbar * Pe_h * ΔZ / 2
    expected = T_0 * (T_1 / T_0 + (T_feed / T_0) * a_h) / (1 + a_h)
    @test danckwerts_face_T(T_1, T_feed, vbar, Pe_h, ΔZ) ≈ expected rtol = 1.0e-12
    @test danckwerts_face_T(T_feed, T_feed, vbar, Pe_h, ΔZ) ≈ T_feed rtol = 1.0e-12
    @test_throws ArgumentError danckwerts_face_y(y_1, y_feed, vbar, Pe, 0.0)
    @test_throws ArgumentError danckwerts_face_T(-T_1, T_feed, vbar, Pe_h, ΔZ)
    # A non-positive Péclet number would make 1 + v̄ Pe ΔZ/2 vanish or change sign.
    @test_throws "Pe must be positive, got -300.0 (dimensionless)" danckwerts_face_y(y_1, y_feed, vbar, -Pe, ΔZ)
    @test_throws "Pe_h must be positive, got 0.0 (dimensionless)" danckwerts_face_T(T_1, T_feed, vbar, 0.0, ΔZ)
    @test_throws "y_1 must lie in [0, 1], got 1.2 (dimensionless)" danckwerts_face_y(1.2, y_feed, vbar, Pe, ΔZ)
    @test_throws "y_feed must lie in [0, 1], got -0.15 (dimensionless)" danckwerts_face_y(y_1, -y_feed, vbar, Pe, ΔZ)
    @test danckwerts_face_y(0.0, 1.0, vbar, Pe, ΔZ) ≈ a / (1 + a) rtol = 1.0e-12
end

@testset "EB15 (b): inlet face temperature with Pe_h at the face state [haghpanah2013, SI Table 2; U1 (b); SI Table 1; Eq. (54)]" begin
    p = haghpanah2013_parameters()
    c = p.column
    P_0, T_0 = p.operating.P_H, c.T_feed
    N = 10
    P_face, T_1, vbar = 0.9 * P_0, 330.0, 0.8
    T = inlet_face_temperature(T_1, P_face, vbar, N, p)
    # The SI Table 2 row must hold with Pe_h evaluated at (P̄_0.5, T̄_0.5) itself (U1 (b)).
    Pe_h_face = CCAM_FACES.Pe_h(p, P_face / P_0, T / T_0)
    # rtol 1e-12: a quadratic solved in closed form, checked against the row; a few ulp.
    @test T ≈ danckwerts_face_T(T_1, c.T_feed, vbar, Pe_h_face, 1 / N) rtol = 1.0e-12
    @test c.T_feed < T < T_1
    @test inlet_face_temperature(c.T_feed, P_face, vbar, N, p) ≈ c.T_feed rtol = 1.0e-12
    @test inlet_face_temperature(T_1, P_face, 0.0, N, p) ≈ T_1 rtol = 1.0e-12
end

@testset "EB16: face concentration with this package's gas constant [haghpanah2013, Eq. (54); Table 3; decision 3]" begin
    c = haghpanah2013_parameters().column
    # Table 3: R = 8.314 Pa m³ mol⁻¹ K⁻¹ (D005).
    @test c.R == 8.314
    P, T = 0.55e5, 312.0
    # One product and one quotient: round-off.
    @test face_concentration(P, T, c) ≈ P / (8.314 * T) rtol = 1.0e-14
    @test_throws ArgumentError face_concentration(P, 0.0, c)
end

@testset "EB26: paper_step_amounts, right-endpoint sums of Eqs. (62)-(64) with their prefactor [haghpanah2013, Eqs. (62)-(64); E3; E4; D007]" begin
    p = haghpanah2013_parameters(table6_operating(7000.0))
    c = p.column
    A = π * c.r_in^2
    P_0, T_0, v_0 = p.operating.P_H, c.T_feed, p.operating.v_feed
    prefactor = P_0 * v_0 / (c.R * T_0) * c.ε * A

    # Constant face values away from the reference state.
    Δt = [0.5, 1.0, 0.25, 2.0]
    n = length(Δt)
    v, P, T, y = 0.4 * v_0, 0.6 * P_0, 1.1 * T_0, (0.3, 0.7)
    amounts = paper_step_amounts(Δt, fill(v, n), fill(P, n), fill(T, n), repeat([y[1], y[2]], 1, n), c.R, p)
    τ_step = sum(Δt) * v_0 / c.L
    for i in 1:2
        expected = prefactor * (v / v_0) * y[i] * (P / P_0) / (T / T_0) * τ_step * (c.L / v_0)
        # rtol 1e-12: the same sum in another order; a few ulp.
        @test amounts[i] ≈ expected rtol = 1.0e-12
    end

    # Velocity linear in time on equal steps h, sampled at the step ends t_k = k h: the
    # right-endpoint sum is Σ_k (v_a + s k h) h = n h v_a + s h² n (n + 1)/2.
    h, m = 0.25, 8
    v_a, s = 0.2 * v_0, 0.05 * v_0
    t_end = h .* (1:m)
    v_k = v_a .+ s .* t_end
    linear = paper_step_amounts(fill(h, m), v_k, fill(P, m), fill(T, m), repeat([y[1], y[2]], 1, m), c.R, p)
    sum_v = m * h * v_a + s * h^2 * m * (m + 1) / 2
    for i in 1:2
        expected = prefactor / v_0 * y[i] * (P / P_0) / (T / T_0) * sum_v
        @test linear[i] ≈ expected rtol = 1.0e-12
    end

    @test_throws ArgumentError paper_step_amounts(Δt, fill(v, n - 1), fill(P, n), fill(T, n), repeat([y[1], y[2]], 1, n), c.R, p)
    @test_throws ArgumentError paper_step_amounts(Δt, fill(v, n), fill(P, n), fill(T, n), repeat([y[1], y[2]], 1, n), -c.R, p)
end

@testset "EB27: face velocity of the adsorption feed equals v_feed (v̄ = 1) [haghpanah2013, Eq. (14)]" begin
    for p in (haghpanah2013_parameters(), haghpanah2013_parameters(table6_operating(7000.0)))
        @test face_velocity_feed(p) == p.operating.v_feed
    end
    @test haghpanah2013_parameters(table6_operating(7000.0)).operating.v_feed != 1
end

@testset "EB19: backflow amounts and purity and recovery with the backflow at the end cell's composition [haghpanah2013, SI Table 2, outlet rows; Eqs. (60), (61); D009]" begin
    p = haghpanah2013_parameters()
    o, c = p.operating, p.column
    # Extract device in the evacuation: three outflow steps, then two backflow steps that
    # carry the valve's boundary gas in Mocca.
    F_out, F_back = 0.03, -0.009
    y_bed, y_boundary = (0.6, 0.4), (0.15, 0.85)
    Δt = [1.0, 2.0, 0.5, 0.25, 0.75]
    F = [F_out, F_out, F_out, F_back, F_back]
    y_up = hcat(repeat([y_bed[1], y_bed[2]], 1, 3), repeat([y_boundary[1], y_boundary[2]], 1, 2))
    rec = metrics_synthetic_record(Δt, F, y_up, c.T_feed, fill(10.0, 5), 0.2e5, o.P_L)
    # End cell's composition at each step: different from the port copy in the outflow
    # steps too, so that only the backflow steps are taken from it.
    y_end_out, y_end_back = (0.61, 0.39), (0.7, 0.3)
    y_end = hcat(repeat([y_end_out[1], y_end_out[2]], 1, 3), repeat([y_end_back[1], y_end_back[2]], 1, 2))

    back = backflow_moles(rec)
    # Positive amounts entering the bed through the outlet, at Mocca's composition.
    @test back.n ≈ -F_back * 1.0 rtol = 1.0e-12
    @test back.n_CO2 ≈ -F_back * y_boundary[1] * 1.0 rtol = 1.0e-12

    n_end = outlet_moles(rec, y_end)
    expected = [F_out * y_bed[i] * 3.5 + F_back * y_end_back[i] * 1.0 for i in 1:2]
    # rtol 1e-12: the same sums in another order; a few ulp.
    @test n_end[1] ≈ expected[1] rtol = 1.0e-12
    @test n_end[2] ≈ expected[2] rtol = 1.0e-12
    n_press, n_ads = 0.05, 0.4
    @test CCAM_FACES.purity(n_end) ≈ expected[1] / (expected[1] + expected[2]) rtol = 1.0e-12
    @test CCAM_FACES.recovery(n_end[1], n_press, n_ads) ≈ expected[1] / (n_press + n_ads) rtol = 1.0e-12
    @test_throws ArgumentError outlet_moles(rec, y_end[:, 1:4])

    # No backflow: zero backflow amounts and Mocca's own amounts.
    forward = metrics_synthetic_record(Δt[1:3], F[1:3], y_up[:, 1:3], c.T_feed, fill(10.0, 3), 0.2e5, o.P_L)
    @test backflow_moles(forward).n == 0
    @test outlet_moles(forward, y_end[:, 1:3]) == component_moles(forward)
end

"""
    faces_sandbox() -> Module

A fresh module with experiments/common/haghpanah2013.jl included, where `bed_end_series`
and `bed_end_amounts` (X1 plan W5) live.
"""
function faces_sandbox()
    sandbox = Module(gensym(:bed_end))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "common", "haghpanah2013.jl"))
    return sandbox
end

"""
    faces_fixture_steps(step::Symbol, device::Symbol) -> NamedTuple

On the N = 10 cycle fixture, the record `rec` of `device` restricted to `step`, the
indices `k` of its steps in the fixture's states, and the bed's end cell at that
device's port (`cell`; Z = 1 for the product device, Z = 0 otherwise).
"""
function faces_fixture_steps(step::Symbol, device::Symbol)
    (; p, cycle_process, cycle_result) = haghpanah2013_fixtures()
    whole = device_record(cycle_result, cycle_process, device)
    rec = restrict(whole, step_windows(p.operating)[step]...)
    k = searchsortedfirst.(Ref(whole.t), rec.t)
    ncells = length(first(cycle_result.states)[BED][:Pressure])
    cell = device == PRODUCT_DEVICE ? ncells : 1
    return (; rec, k, cell, ncells)
end

"""
    faces_flow_scale(rec::DeviceRecord, c::ColumnParameters, ncells::Integer, valve::Bool) -> Vector

The flow (mol s⁻¹) each step of `rec` converges against in Mocca (devices/device.jl,
`flow_scale`): for a valve C_v P_up c_up, with C_v = ε π r_in² (K_D/μ) 2N/L the half-cell
Darcy conductance of Eqs. (34)/(35) (test C4); for the feed's volumetric flow, |F|.
"""
function faces_flow_scale(rec::DeviceRecord, c::ColumnParameters, ncells::Integer, valve::Bool)
    valve || return abs.(rec.F)
    C_v = c.ε * π * c.r_in^2 * (4 / 150) * (c.ε / (1 - c.ε))^2 * c.r_p^2 * 2ncells / (c.μ * c.L)
    P_up = ifelse.(rec.F .>= 0, rec.P_in, rec.P_out)
    return max.(C_v .* P_up .* rec.c_up, abs.(rec.F))
end

const FACES_PAIRS = (
    (:press, FEED_DEVICE), (:ads, FEED_DEVICE), (:ads, PRODUCT_DEVICE), (:bd, PRODUCT_DEVICE), (:evac, EXTRACT_DEVICE),
)

@testset "EB15 (c): the feed-end Danckwerts rows refuse a negative face velocity, naming it, and bed_end_series names the step and device [haghpanah2013, SI Table 2; X1 plan M28]" begin
    p = haghpanah2013_parameters()
    vbar = -0.1
    # SI Table 2's feed-end rows apply only for inflow (M28): v̄ < 0 is an error, not a root.
    @test_throws "vbar" danckwerts_face_y(0.4, 0.15, vbar, 300.0, 0.1)
    @test_throws "-0.1 (1)" danckwerts_face_y(0.4, 0.15, vbar, 300.0, 0.1)
    @test_throws "-0.1 (1)" danckwerts_face_T(330.0, 298.15, vbar, 5000.0, 0.1)
    @test_throws "-0.1 (1)" inlet_face_temperature(330.0, 0.9 * p.operating.P_H, vbar, 10, p)
    # v̄ = 0 is allowed: the face takes the first cell's values.
    @test danckwerts_face_y(0.4, 0.15, 0.0, 300.0, 0.1) == 0.4
    @test danckwerts_face_T(330.0, 298.15, 0.0, 5000.0, 0.1) == 330.0

    # The N = 10 cycle with the first cell's pressure at the first pressurisation step raised
    # above the feed ramp, so that the paper's feed-end face velocity is negative there.
    (; cycle_process, cycle_result) = haghpanah2013_fixtures()
    (; rec, k) = faces_fixture_steps(:press, FEED_DEVICE)
    result = deepcopy(cycle_result)
    result.states[k[1]][BED][:Pressure][1] = 2 * rec.P_in[1]
    sandbox = faces_sandbox()
    message = try
        call_sandbox(sandbox, :bed_end_series, result, cycle_process, p, :press, FEED_DEVICE)
        ""
    catch err
        err isa ArgumentError ? err.msg : sprint(showerror, err)
    end
    @test occursin("press", message)
    @test occursin(String(FEED_DEVICE), message)
    @test occursin("m s⁻¹", message)
end

@testset "EB17: the paper's integrand with its five factors set to Mocca's gives Mocca's amounts on the N = 10 cycle [D008 (a)-(c); D009; D005; X1 plan M27; Mocca devices/device.jl:185-191, 212-214, 415-428]" begin
    (; p, cycle_process, cycle_result) = haghpanah2013_fixtures()
    sandbox = faces_sandbox()
    for (step, device) in FACES_PAIRS
        @testset "$step through $device" begin
            (; rec, ncells) = faces_fixture_steps(step, device)
            @test !isempty(rec.F)
            series = call_sandbox(sandbox, :bed_end_series, cycle_result, cycle_process, p, step, device)
            mocca_like = Base.invokelatest(
                sandbox_global(sandbox, :bed_end_amounts), series, p; a = true, b = true, c = true, d = true, e = true,
            )
            own = component_moles(rec)
            valve = !(step == :ads && device == FEED_DEVICE)
            # The device law, the end-cell port copy (read by Mocca where the paper reads the
            # cell) and the port composition each converge to 1e-3 × the nonlinear tolerance
            # 1e-6 of the flow scale (Mocca device.jl:415-428): 3e-9 of it per step.
            bound = 3.0e-9 * sum(faces_flow_scale(rec, p.column, ncells, valve) .* rec.Δt)
            @test abs(mocca_like[1] - own[1]) <= bound
            @test abs(mocca_like[2] - own[2]) <= bound
        end
    end
end

"""
    faces_eq62(Δt::AbstractVector{<:Real}, v::AbstractVector{<:Real}, P::AbstractVector{<:Real}, T::AbstractVector{<:Real}, y::AbstractMatrix{<:Real}, R::Real, c::ColumnParameters) -> NTuple{2, Real}

Eqs. (62)-(64) in dimensional form with the right-endpoint rule (EB26):
ε π r_in² Σ_k Δt_k v_k y_i,k P_k/(R T_k), mol, for (CO2, N2).
"""
function faces_eq62(
        Δt::AbstractVector{<:Real}, v::AbstractVector{<:Real}, P::AbstractVector{<:Real},
        T::AbstractVector{<:Real}, y::AbstractMatrix{<:Real}, R::Real, c::ColumnParameters,
    )
    return Tuple(c.ε * π * c.r_in^2 * sum(Δt .* v .* y[i, :] .* P ./ (R .* T)) for i in 1:2)
end

"""
    faces_synthetic_series(F::AbstractVector{<:Real}; valve::Bool, feed_end::Bool) -> NamedTuple

A `bed_end_series`-shaped series on four steps with flows `F` (mol s⁻¹), in which every
paper's face value differs from Mocca's upstream-port value at every step, the face
velocities take the sign of `F`, and the record's bed-side port pressure `P_in` differs
from both pressures.
"""
function faces_synthetic_series(F::AbstractVector{<:Real}; valve::Bool, feed_end::Bool)
    Δt = [0.5, 1.0, 0.25, 2.0]
    y_up = [0.1 0.12 0.14 0.16; 0.9 0.88 0.86 0.84]
    rec = metrics_synthetic_record(Δt, F, y_up, 298.15, fill(30.0, 4), 1.1e5, 0.2e5)
    return (;
        Δt, rec, y_end = [0.2 0.25 0.3 0.35; 0.8 0.75 0.7 0.65],
        v = sign.(F) .* [0.3, 0.05, 0.2, 0.01], P = [0.9e5, 0.7e5, 0.5e5, 0.3e5], T = [300.0, 305.0, 310.0, 315.0],
        y = [0.2 0.25 0.3 0.35; 0.8 0.75 0.7 0.65], v_mocca = sign.(F) .* [0.31, 0.052, 0.21, 0.011],
        P_up = [0.95e5, 0.69e5, 0.52e5, 0.29e5], T_up = [298.15, 299.0, 297.0, 296.0], y_up,
        R_M = 8.314462618, valve, feed_end,
    )
end

@testset "EB17 (b): each one-factor variant of bed_end_amounts switches only its own factor, on synthetic series [X1 plan M27, Sec. 2.8; D008 (a)-(c); D005; D009; haghpanah2013, Eqs. (62)-(64)]" begin
    p = haghpanah2013_parameters()
    c = p.column
    amounts = sandbox_global(faces_sandbox(), :bed_end_amounts)
    cases = (
        # An outlet valve with backflow at steps 2 and 4: (b) acts on steps 1 and 3 only, (e) on 2 and 4 only.
        "outlet valve" => faces_synthetic_series([0.02, -0.004, 0.03, -0.001]; valve = true, feed_end = false),
        # Pressurisation: (c) replaces both y and T.
        "feed-end valve" => faces_synthetic_series([0.02, 0.004, 0.03, 0.001]; valve = true, feed_end = true),
        # Adsorption feed: (a) replaces v; (c) replaces y and leaves T at T_0.5 (M27).
        "adsorption feed" => faces_synthetic_series([0.02, 0.004, 0.03, 0.001]; valve = false, feed_end = true),
    )
    for (name, s) in cases
        @testset "$name" begin
            outflow = s.rec.F .>= 0
            outlet = !s.feed_end
            # Mocca's form of each factor written out from M27, step by step.
            v_a = s.valve ? s.v : s.v_mocca
            P_b = outlet ? ifelse.(outflow, s.P_up, s.P) : s.P
            y_c = s.feed_end ? s.y_up : s.y
            T_c = s.feed_end && s.valve ? s.T_up : s.T
            T_e = outlet ? ifelse.(outflow, s.T, s.T_up) : s.T
            y_e = outlet ? ifelse.(permutedims(outflow), s.y, s.y_up) : s.y
            R = c.R
            expected = (
                "paper" => ((false, false, false, false, false), faces_eq62(s.Δt, s.v, s.P, s.T, s.y, R, c)),
                "a" => ((true, false, false, false, false), faces_eq62(s.Δt, v_a, s.P, s.T, s.y, R, c)),
                "b" => ((false, true, false, false, false), faces_eq62(s.Δt, s.v, P_b, s.T, s.y, R, c)),
                "c" => ((false, false, true, false, false), faces_eq62(s.Δt, s.v, s.P, T_c, y_c, R, c)),
                "d" => ((false, false, false, true, false), faces_eq62(s.Δt, s.v, s.P, s.T, s.y, s.R_M, c)),
                "e" => ((false, false, false, false, true), faces_eq62(s.Δt, s.v, s.P, T_e, y_e, R, c)),
                "all five" => ((true, true, true, true, true), faces_eq62(s.Δt, v_a, P_b, outlet ? T_e : T_c, outlet ? y_e : y_c, s.R_M, c)),
            )
            for (variant, ((a, b, c_, d, e), n)) in expected
                got = Base.invokelatest(amounts, s, p; a, b, c = c_, d, e)
                # rtol 1e-12: the same sums in another order and scaling; a few ulp.
                @test got[1] ≈ n[1] rtol = 1.0e-12
                @test got[2] ≈ n[2] rtol = 1.0e-12
            end
            # Each variant that M27 gives to this kind of end moves the amounts, so the checks
            # above can tell a factor switched from one left in the paper's form.
            paper = expected[1].second[2]
            moved = outlet ? ("b", "d", "e") : s.valve ? ("c", "d") : ("a", "c", "d")
            for (variant, (_, n)) in expected[2:6]
                @test (variant in moved) == !(n[1] ≈ paper[1] && n[2] ≈ paper[2])
            end
        end
    end
end

@testset "EB19 (b): bed_end_flows on the N = 10 cycle, every column from its own call [X1 plan W5, Sec. 2.8; D008; D009; haghpanah2013, Eqs. (60), (61)]" begin
    (; p, cycle_process, cycle_result) = haghpanah2013_fixtures()
    sandbox = faces_sandbox()
    header = sandbox_global(sandbox, :BED_END_FLOWS_HEADER)
    pairs = sandbox_global(sandbox, :BED_END_PAIRS)
    columns = call_sandbox(sandbox, :bed_end_flows, cycle_result, cycle_process, p)
    @test length(columns) == length(header)
    col(name::AbstractString) = columns[findfirst(==(name), header)]
    amounts = sandbox_global(sandbox, :bed_end_amounts)
    flags = (
        "paper" => (false, false, false, false, false), "a" => (true, false, false, false, false),
        "b" => (false, true, false, false, false), "c" => (false, false, true, false, false),
        "d" => (false, false, false, true, false), "e" => (false, false, false, false, true),
    )
    fed, evac_end = 0.0, (NaN, NaN)
    for (r, (step, device)) in enumerate(pairs)
        series = call_sandbox(sandbox, :bed_end_series, cycle_result, cycle_process, p, step, device)
        @test col("step")[r] == String(step) && col("device")[r] == String(device)
        mocca = component_moles(series.rec)
        @test (col("n_CO2_mocca_mol")[r], col("n_N2_mocca_mol")[r]) == Tuple(mocca)
        for (name, (a, b, c, d, e)) in flags
            n = Base.invokelatest(amounts, series, p; a, b, c, d, e)
            @test (col("n_CO2_$(name)_mol")[r], col("n_N2_$(name)_mol")[r]) == Tuple(n)
        end
        back = backflow_moles(series.rec)
        @test col("n_backflow_mol")[r] == back.n && col("n_CO2_backflow_mol")[r] == back.n_CO2
        end_cell = outlet_moles(series.rec, series.y_end)
        @test (col("n_CO2_end_cell_mol")[r], col("n_N2_end_cell_mol")[r]) == Tuple(end_cell)
        device == FEED_DEVICE && (fed += mocca[1])
        step == :evac && (evac_end = Tuple(end_cell))
    end
    # Eqs. (60), (61) written out; rtol 1e-12: a sum and a quotient, a few ulp.
    @test all(≈(evac_end[1] / (evac_end[1] + evac_end[2]); rtol = 1.0e-12), col("purity_end_cell"))
    @test all(≈(evac_end[1] / fed; rtol = 1.0e-12), col("recovery_end_cell"))
end

@testset "EB18: on pure-outflow valve steps Mocca's amount over the paper's is (P_cell/P_face)(R/R_Mocca) [D008 (b); D005]" begin
    (; p, cycle_process, cycle_result) = haghpanah2013_fixtures()
    sandbox = faces_sandbox()
    R = p.column.R
    for (step, device) in ((:ads, PRODUCT_DEVICE), (:bd, PRODUCT_DEVICE), (:evac, EXTRACT_DEVICE))
        @testset "$step through $device" begin
            (; rec, k, cell, ncells) = faces_fixture_steps(step, device)
            series = call_sandbox(sandbox, :bed_end_series, cycle_result, cycle_process, p, step, device)
            scale = faces_flow_scale(rec, p.column, ncells, true)
            outflow = findall(>(0), rec.F)
            @test !isempty(outflow)
            for j in outflow
                paper = paper_step_amounts(
                    series.Δt[j:j], series.v[j:j], series.P[j:j], series.T[j:j], series.y[:, j:j], R, p,
                )
                P_cell = cycle_result.states[k[j]][BED][:Pressure][cell]
                R_M = rec.P_in[j] / (rec.c_up[j] * rec.T_up[j])
                ratio = (P_cell / rec.P_out[j]) * (R / R_M)
                for i in 1:2
                    mocca = rec.F[j] * rec.y_up[i, j] * rec.Δt[j]
                    # As EB17: 3e-9 of the step's flow scale.
                    @test abs(mocca - ratio * paper[i]) <= 3.0e-9 * scale[j] * rec.Δt[j]
                end
            end
        end
    end
end
