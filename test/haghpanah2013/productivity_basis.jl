# Tests PB1-PB21 of docs/plans/haghpanah2013-reproduction-x2d-tests.md: the upper bound on
# the CO2 recovered per cycle of docs/derivations/haghpanah2013-x2d-productivity-bound.md
# (analysis X2d, decision 8 on M5), its break-even temperature, and the experiment
# experiments/x2d_productivity_basis.jl with its configs. Expected values are closed forms
# written here from the spec's equations and the derivation, values read from
# test/reference/ with load_reference, or the decided values of the test list (Sec. 7).
# Nothing is written in the repository: the smoke run and the synthetic reference file of
# PB17 go under mktempdir().
using CO2CaptureAdsorptionModels
using Test
using TOML

# smoke_run, smoke_run_checks, smoke_repository_files (tests S1-S2) and smoke_session_config.
@isdefined(smoke_run) || include("smoke_helpers.jl")
@isdefined(call_sandbox) || include("../sandbox.jl")

const CCAM = CO2CaptureAdsorptionModels

const PB_CONFIG = joinpath(ROOT, "experiments", "configs", "x2d_productivity_basis.toml")
const PB_SMOKE_CONFIG = joinpath(ROOT, "experiments", "configs", "x2d_productivity_basis_smoke.toml")
const PB_SCRIPT = joinpath(ROOT, "experiments", "x2d_productivity_basis.jl")
const PB_REFERENCE = joinpath(ROOT, "test", "reference", "haghpanah2013.toml")

"""
    pb_parameters(P_L::Real) -> Haghpanah2013Parameters

The parameter set of the Table 6 row at the evacuation pressure `P_L` (Pa), as the run's
`parameter_set = "table6"` selects it.
"""
pb_parameters(P_L::Real) = haghpanah2013_parameters(table6_operating(P_L))

"""
    pb_operating(o::OperatingParameters, v_feed::Real, P_H::Real) -> OperatingParameters

A copy of `o` with the feed velocity `v_feed` (m s⁻¹) and the high pressure `P_H` (Pa)
replaced: a corner of the rounding intervals of question 5.
"""
function pb_operating(o::OperatingParameters, v_feed::Real, P_H::Real)
    return OperatingParameters(P_H, o.P_I, o.P_L, v_feed, o.y_feed, o.λ, o.t_press, o.t_ads, o.t_bd, o.t_evac)
end

"""
    pb_column(c::ColumnParameters, field::Symbol, value::Real) -> ColumnParameters

A copy of `c` with the field `field` set to `value` (in that field's SI unit).
"""
function pb_column(c::ColumnParameters, field::Symbol, value::Real)
    return ColumnParameters((name == field ? value : getfield(c, name) for name in fieldnames(ColumnParameters))...)
end

"""
    pb_b_N2(ip::IsothermParameters, R::Real, T::Real) -> Real

b_N2 = b_0,N2 exp(-ΔU_b,N2/(R T)) in m³ mol⁻¹, at the temperature `T` (K) with the gas
constant `R` (Pa m³ mol⁻¹ K⁻¹). Ref: [haghpanah2013, Eq. (38); Table 2]
"""
pb_b_N2(ip::IsothermParameters, R::Real, T::Real) = ip.b_0[2] * exp(-ip.ΔU_b[2] / (R * T))

"""
    pb_c_max(c::ColumnParameters, T_min::Real, P_max::Real) -> Real

c_max = P_max/(R T_min) in mol m⁻³, derivation Sec. 4.5, with R = `c.R`.
"""
pb_c_max(c::ColumnParameters, T_min::Real, P_max::Real) = P_max / (c.R * T_min)

"""
    pb_q_N2_max(ip::IsothermParameters, c::ColumnParameters, T_min::Real, P_max::Real) -> Real

q_N2^max = ρ_s q_sb,N2 b_N2(T_min) c_max / (1 + b_N2(T_min) c_max) in mol m⁻³ of
adsorbent, derivation Sec. 4.5, from Table 2 (q_sb in mol kg⁻¹, E1 (a)) and Eq. (38).
"""
function pb_q_N2_max(ip::IsothermParameters, c::ColumnParameters, T_min::Real, P_max::Real)
    bc = pb_b_N2(ip, c.R, T_min) * pb_c_max(c, T_min, P_max)
    return c.ρ_s * ip.q_sb[2] * bc / (1 + bc)
end

"""
    pb_I_N2_max(ip::IsothermParameters, c::ColumnParameters, T_min::Real, P_max::Real) -> Real

I_N2^max = π r_in² L [ε c_max + (1 - ε) q_N2^max] in mol, derivation Sec. 4.5.
"""
function pb_I_N2_max(ip::IsothermParameters, c::ColumnParameters, T_min::Real, P_max::Real)
    return π * c.r_in^2 * c.L * (c.ε * pb_c_max(c, T_min, P_max) + (1 - c.ε) * pb_q_N2_max(ip, c, T_min, P_max))
end

"""
    pb_adsorption_term(o::OperatingParameters, c::ColumnParameters, T_min::Real, P_max::Real) -> Real

y_feed ε π r_in² v_feed t_ads P_max/(R T_min) in mol, derivation Sec. 4.4, with R = `c.R`.
"""
function pb_adsorption_term(o::OperatingParameters, c::ColumnParameters, T_min::Real, P_max::Real)
    return o.y_feed * c.ε * π * c.r_in^2 * o.v_feed * o.t_ads * P_max / (c.R * T_min)
end

"""
    pb_n_max(o::OperatingParameters, ip::IsothermParameters, c::ColumnParameters, T_min::Real, P_max::Real, s::Real) -> Real

n_max = (1 + s)[adsorption term + y_feed/(1 - y_feed) I_N2^max] in mol, derivation Sec. 4.6.
"""
function pb_n_max(o::OperatingParameters, ip::IsothermParameters, c::ColumnParameters, T_min::Real, P_max::Real, s::Real)
    y = o.y_feed
    return (1 + s) * (pb_adsorption_term(o, c, T_min, P_max) + y / (1 - y) * pb_I_N2_max(ip, c, T_min, P_max))
end

"""
    pb_caught(f::Function) -> Union{Nothing, Exception}

The exception `f()` throws, or `nothing` if it returns.
"""
function pb_caught(f::Function)
    try
        f()
    catch err
        return err
    end
    return nothing
end

"""
    pb_test_refused(f::Function, fragments::AbstractVector{<:AbstractString}) -> Nothing

Assert that `f()` throws an `ArgumentError` whose message contains every one of
`fragments`.
"""
function pb_test_refused(f::Function, fragments::AbstractVector{<:AbstractString})
    err = pb_caught(f)
    @test err isa ArgumentError
    message = err === nothing ? "" : sprint(showerror, err)
    for fragment in fragments
        @test occursin(fragment, message)
    end
    return nothing
end

"""
    pb_script_sandbox() -> Module

A fresh module with `experiments/x2d_productivity_basis.jl` included (its `main` is not
called).
"""
function pb_script_sandbox()
    sandbox = Module(gensym(:x2d))
    Base.include(sandbox, PB_SCRIPT)
    return sandbox
end

"""
    pb_T_min_grid(bound::AbstractDict) -> Vector{Float64}

The T_min grid (K) the `[bound]` table of a config encodes: `T_min_start` to `T_min_stop`
in steps of `T_min_step`, then `T_min_last` (question 4).
"""
function pb_T_min_grid(bound::AbstractDict)
    return [collect(bound["T_min_start"]:bound["T_min_step"]:bound["T_min_stop"]); bound["T_min_last"]]
end

"""
    pb_corner(entry::ReferenceEntry, o::OperatingParameters, rounding::AbstractDict, corner::AbstractString) -> NTuple{3, Real}

(Pr, v_feed, P_H) at a named corner of question 5: `"highest"` (Pr - atol, v_feed + h,
P_H + h), the corner of the highest T*, or `"lowest"` (Pr + atol, v_feed - h, P_H - h);
Pr ± atol from the reference `entry` (mol m⁻³ s⁻¹), v_feed (m s⁻¹) and P_H (Pa) of the
row's operating group `o`, h from the config's `[rounding]` table.
"""
function pb_corner(entry::ReferenceEntry, o::OperatingParameters, rounding::AbstractDict, corner::AbstractString)
    h_v, h_P = rounding["h_v_feed"], rounding["h_P_H"]
    corner == "highest" && return (entry.value - entry.atol, o.v_feed + h_v, o.P_H + h_P)
    corner == "lowest" && return (entry.value + entry.atol, o.v_feed - h_v, o.P_H - h_P)
    throw(ArgumentError("unknown corner $(repr(corner))"))
end

"""
    pb_n_req(case::AbstractString, Pr::Real, V_ads::Real, o::OperatingParameters, c::ColumnParameters) -> Real

n_req (mol) of the reading with adsorbent volume `V_ads` (m³) at the productivity `Pr`
(mol m⁻³ s⁻¹) for the operating group `o`: `implied_CO2_per_cycle` for `"E3a"`, and the
E3-as-printed companion with L and v_0 = v_feed for `"E3_printed"`.
"""
function pb_n_req(case::AbstractString, Pr::Real, V_ads::Real, o::OperatingParameters, c::ColumnParameters)
    case == "E3a" && return CCAM.implied_CO2_per_cycle(Pr, V_ads, CCAM.t_cycle(o))
    case == "E3_printed" && return CCAM.implied_CO2_per_cycle_E3_printed(Pr, V_ads, CCAM.t_cycle(o), c.L, o.v_feed)
    throw(ArgumentError("unknown case $(repr(case))"))
end

@testset "PB1: adsorbent volume, bed and solid readings [haghpanah2013, M5 (a), (b); Sec. 8.4]" begin
    c = pb_parameters(2.0e3).column
    V_bed = π * c.r_in^2 * c.L
    # Round-off only.
    @test CCAM.adsorbent_volume(c, :bed) ≈ V_bed rtol = 1.0e-14
    @test CCAM.adsorbent_volume(c, :solid) ≈ (1 - c.ε) * V_bed rtol = 1.0e-14
    pb_test_refused(() -> CCAM.adsorbent_volume(c, :particle), ["particle"])
end

@testset "PB2: CO2 per cycle implied by Eq. (71) inverted, and the ratio of the readings [haghpanah2013, Eq. (71); U9; derivation Sec. 3]" begin
    Pr, V_ads, t_cycle = 0.73, 0.041, 312.5
    # Round-off only.
    @test CCAM.implied_CO2_per_cycle(Pr, V_ads, t_cycle) ≈ Pr * V_ads * t_cycle rtol = 1.0e-14

    p = pb_parameters(2.0e3)
    c, o = p.column, p.operating
    t = o.t_press + o.t_ads + o.t_bd + o.t_evac
    n_bed = CCAM.implied_CO2_per_cycle(0.5, CCAM.adsorbent_volume(c, :bed), t)
    n_solid = CCAM.implied_CO2_per_cycle(0.5, CCAM.adsorbent_volume(c, :solid), t)
    @test n_bed / n_solid ≈ 1 / (1 - c.ε) rtol = 1.0e-14
end

@testset "PB3: E3-as-printed companion is the E3 (a) amount times L/v_0 [haghpanah2013, E3; Table 3 v_0 = v_feed; U6]" begin
    Pr, V_ads, t_cycle, L, v_0 = 0.73, 0.041, 312.5, 0.8, 0.37
    expected = CCAM.implied_CO2_per_cycle(Pr, V_ads, t_cycle) * (L / v_0)
    # Round-off only.
    @test CCAM.implied_CO2_per_cycle_E3_printed(Pr, V_ads, t_cycle, L, v_0) ≈ expected rtol = 1.0e-14
end

@testset "PB4: CO2 fed in adsorption is at most y ε A v t P_max/(R T_min) [haghpanah2013, Eqs. (8), (13), (14), (54); derivation Sec. 4.4]" begin
    # Synthetic operating group and a column with R ≠ 8.314, so that a gas constant other
    # than c.R is caught.
    o = OperatingParameters(1.5e5, 3.0e4, 4.0e3, 0.37, 0.2, 0.5, 20.0, 55.0, 30.0, 60.0)
    c = pb_column(pb_parameters(2.0e3).column, :R, 8.0)
    T_min, P_max = 263.0, 1.7e5
    n = CCAM.adsorption_CO2_bound(o, c, T_min, P_max)
    # Round-off only.
    @test n ≈ o.y_feed * c.ε * π * c.r_in^2 * o.v_feed * o.t_ads * P_max / (c.R * T_min) rtol = 1.0e-14
    @test CCAM.adsorption_CO2_bound(o, c, T_min, 2 * P_max) ≈ 2 * n rtol = 1.0e-14
    @test CCAM.adsorption_CO2_bound(o, c, 2 * T_min, P_max) ≈ n / 2 rtol = 1.0e-14
end

@testset "PB5: N2 solid-loading and inventory bounds against the closed forms [haghpanah2013, Eqs. (37), (38); Table 2; E1 (a); derivation Sec. 4.5]" begin
    p = pb_parameters(2.0e3)
    c, iso = p.column, haghpanah2013_isotherm(p)
    for (T_min, P_max) in ((280.0, 1.02e5), (240.0, 1.05e5))
        # Round-off in exp, whose argument is computed in a different order here.
        @test CCAM.N2_solid_bound(iso, c, T_min, P_max) ≈ pb_q_N2_max(p.isotherm, c, T_min, P_max) rtol = 1.0e-12
        @test CCAM.N2_inventory_bound(iso, c, T_min, P_max) ≈ pb_I_N2_max(p.isotherm, c, T_min, P_max) rtol = 1.0e-12
    end
end

@testset "PB6: N2 solid bound in the Henry limit b c → 0 is ρ_s q_sb b c [haghpanah2013, Eq. (37)]" begin
    p = pb_parameters(2.0e3)
    c, iso = p.column, haghpanah2013_isotherm(p)
    T_min = 298.15
    b = pb_b_N2(p.isotherm, c.R, T_min)
    P_max = 1.0e-6 / b * c.R * T_min
    c_max = pb_c_max(c, T_min, P_max)
    @test b * c_max ≈ 1.0e-6 rtol = 1.0e-12
    # Relative remainder b c = 1e-6, times 10 for margin.
    @test CCAM.N2_solid_bound(iso, c, T_min, P_max) ≈ c.ρ_s * p.isotherm.q_sb[2] * b * c_max rtol = 1.0e-5
end

@testset "PB7: N2 solid bound in the saturation limit b c → ∞ is ρ_s q_sb [haghpanah2013, Eq. (37)]" begin
    p = pb_parameters(2.0e3)
    c, iso = p.column, haghpanah2013_isotherm(p)
    T_min, P_max = 85.0, 1.0e5
    bc = pb_b_N2(p.isotherm, c.R, T_min) * pb_c_max(c, T_min, P_max)
    @test 1.0e6 <= bc <= 1.0e7
    # Relative remainder 1/(b c) <= 1e-6, times 10 for margin.
    @test CCAM.N2_solid_bound(iso, c, T_min, P_max) ≈ c.ρ_s * p.isotherm.q_sb[2] rtol = 1.0e-5
end

@testset "PB8: q*_N2 of the model's isotherm never exceeds the N2 solid bound for T ≥ T_min [haghpanah2013, Eqs. (37), (38); derivation Sec. 4.5]" begin
    p = pb_parameters(2.0e3)
    c, iso = p.column, haghpanah2013_isotherm(p)
    T_min, P_max = 270.0, 1.02e5
    bound = CCAM.N2_solid_bound(iso, c, T_min, P_max)
    # c_max as the derivation writes it; the grid includes c_CO2 = 0, c_N2 = c_max and
    # T = T_min, where the bound is attained.
    c_max = pb_c_max(c, T_min, P_max)
    concentrations = c_max .* (0:6) ./ 6
    temperatures = T_min .+ 10.0 .* (0:5)
    for c_CO2 in concentrations, c_N2 in concentrations, T in temperatures
        @test CCAM.q_star(iso, (c_CO2, c_N2), T)[2] <= bound
    end
end

@testset "PB9: the bound decreases strictly in T_min and increases strictly in P_max [derivation Sec. 4.6]" begin
    p = pb_parameters(2.0e3)
    o, c, iso = p.operating, p.column, haghpanah2013_isotherm(p)
    s = 0.005
    temperatures = 230.0:5.0:300.0
    pressures = o.P_H .* (1.0, 1.01, 1.02, 1.05)
    for P_max in pressures
        n = [CCAM.recovered_CO2_bound(o, c, iso, T, P_max, s) for T in temperatures]
        @test all(<(0), diff(n))
    end
    for T in temperatures
        n = [CCAM.recovered_CO2_bound(o, c, iso, T, P_max, s) for P_max in pressures]
        @test all(>(0), diff(n))
    end
end

@testset "PB10: recovered-CO2 bound is (1 + s)(adsorption term + y/(1 - y) N2 inventory) [derivation Secs. 4.3, 4.6; Sec. 9.7, U7 (iii)]" begin
    p = pb_parameters(2.0e3)
    o, c, iso = p.operating, p.column, haghpanah2013_isotherm(p)
    T_min, P_max = 275.0, 1.02e5
    y = o.y_feed
    for s in (0.005, 0.0)
        parts = CCAM.adsorption_CO2_bound(o, c, T_min, P_max) + y / (1 - y) * CCAM.N2_inventory_bound(iso, c, T_min, P_max)
        n = CCAM.recovered_CO2_bound(o, c, iso, T_min, P_max, s)
        # The two terms verified in PB4 and PB5, combined: round-off only.
        @test n ≈ (1 + s) * parts rtol = 1.0e-14
        # Against the closed form written here: round-off in exp, as in PB5.
        @test n ≈ pb_n_max(o, p.isotherm, c, T_min, P_max, s) rtol = 1.0e-12
    end
end

@testset "PB11: break-even temperature recovers T_ref from n_req = n_max(T_ref) [derivation Sec. 5; construction]" begin
    p = pb_parameters(2.0e3)
    o, c, iso = p.operating, p.column, haghpanah2013_isotherm(p)
    P_max, s, T_ref = 1.02e5, 0.005, 280.0
    n_req = CCAM.recovered_CO2_bound(o, c, iso, T_ref, P_max, s)
    T_star = CCAM.break_even_temperature(n_req, o, c, iso, P_max, s; T_lo = 150.0, T_hi = 400.0, atol = 1.0e-6)
    # The bisection tolerance.
    @test T_star ≈ T_ref atol = 1.0e-6
end

@testset "PB12: break-even temperature refuses n_req outside the bracket's range, naming the bracket in K [julia-code rule: validate at the boundary]" begin
    p = pb_parameters(2.0e3)
    o, c, iso = p.operating, p.column, haghpanah2013_isotherm(p)
    P_max, s, T_lo, T_hi = 1.02e5, 0.005, 150.0, 400.0
    n_lo = CCAM.recovered_CO2_bound(o, c, iso, T_lo, P_max, s)
    n_hi = CCAM.recovered_CO2_bound(o, c, iso, T_hi, P_max, s)
    for n_req in (2 * n_lo, n_hi / 2)
        pb_test_refused(["150.0 K", "400.0 K"]) do
            CCAM.break_even_temperature(n_req, o, c, iso, P_max, s; T_lo, T_hi, atol = 1.0e-6)
        end
    end
end

@testset "PB13: input validation names the value and its unit [julia-code rule; B3; decision 3]" begin
    p = pb_parameters(2.0e3)
    o, c, iso = p.operating, p.column, haghpanah2013_isotherm(p)
    T, P, s, n = 280.0, 1.02e5, 0.005, 10.0
    V, t, L, v_0 = 0.05, 400.0, 1.0, 0.58
    bracket = (; T_lo = 150.0, T_hi = 400.0, atol = 1.0e-6)
    # Units as the package writes them (require_positive): "<value> <unit>".
    for bad in (0.0, -1.0)
        @testset "non-positive value $bad" begin
            T_min_bad = ["T_min", "$bad K"]
            P_max_bad = ["P_max", "$bad Pa"]
            pb_test_refused(() -> CCAM.adsorption_CO2_bound(o, c, bad, P), T_min_bad)
            pb_test_refused(() -> CCAM.adsorption_CO2_bound(o, c, T, bad), P_max_bad)
            pb_test_refused(() -> CCAM.N2_solid_bound(iso, c, bad, P), T_min_bad)
            pb_test_refused(() -> CCAM.N2_solid_bound(iso, c, T, bad), P_max_bad)
            pb_test_refused(() -> CCAM.N2_inventory_bound(iso, c, bad, P), T_min_bad)
            pb_test_refused(() -> CCAM.N2_inventory_bound(iso, c, T, bad), P_max_bad)
            pb_test_refused(() -> CCAM.recovered_CO2_bound(o, c, iso, bad, P, s), T_min_bad)
            pb_test_refused(() -> CCAM.recovered_CO2_bound(o, c, iso, T, bad, s), P_max_bad)

            pb_test_refused(() -> CCAM.implied_CO2_per_cycle(bad, V, t), ["Pr", "$bad mol m⁻³ s⁻¹"])
            pb_test_refused(() -> CCAM.implied_CO2_per_cycle(0.5, bad, t), ["V_ads", "$bad m³"])
            pb_test_refused(() -> CCAM.implied_CO2_per_cycle(0.5, V, bad), ["t_cycle", "$bad s"])
            pb_test_refused(() -> CCAM.implied_CO2_per_cycle_E3_printed(bad, V, t, L, v_0), ["Pr", "$bad mol m⁻³ s⁻¹"])
            pb_test_refused(() -> CCAM.implied_CO2_per_cycle_E3_printed(0.5, bad, t, L, v_0), ["V_ads", "$bad m³"])
            pb_test_refused(() -> CCAM.implied_CO2_per_cycle_E3_printed(0.5, V, bad, L, v_0), ["t_cycle", "$bad s"])
            pb_test_refused(() -> CCAM.implied_CO2_per_cycle_E3_printed(0.5, V, t, bad, v_0), ["L", "$bad m"])
            pb_test_refused(() -> CCAM.implied_CO2_per_cycle_E3_printed(0.5, V, t, L, bad), ["v_0", "$bad m s⁻¹"])

            for f in (CCAM.break_even_temperature, CCAM.break_even_summary)
                pb_test_refused(() -> f(bad, o, c, iso, P, s; bracket...), ["n_req", "$bad mol"])
                pb_test_refused(() -> f(n, o, c, iso, bad, s; bracket...), P_max_bad)
                pb_test_refused(() -> f(n, o, c, iso, P, s; bracket..., atol = bad / 1.0e6), ["atol", "$(bad / 1.0e6) K"])
            end
        end
    end

    @testset "negative s and δ" begin
        pb_test_refused(() -> CCAM.recovered_CO2_bound(o, c, iso, T, P, -0.001), ["s", "-0.001"])
        pb_test_refused(() -> CCAM.bound_pressure(o, -0.01), ["δ", "-0.01"])
        for f in (CCAM.break_even_temperature, CCAM.break_even_summary)
            pb_test_refused(() -> f(n, o, c, iso, P, -0.001; bracket...), ["s", "-0.001"])
        end
    end

    @testset "T_lo >= T_hi" begin
        for f in (CCAM.break_even_temperature, CCAM.break_even_summary)
            pb_test_refused(() -> f(n, o, c, iso, P, s; T_lo = 400.0, T_hi = 150.0, atol = 1.0e-6), ["400.0 K", "150.0 K"])
            pb_test_refused(() -> f(n, o, c, iso, P, s; T_lo = 300.0, T_hi = 300.0, atol = 1.0e-6), ["300.0 K"])
        end
    end

    @testset "c.R ≠ iso.R" begin
        other = Haghpanah2013Isotherm(p.isotherm, c.ρ_s, 8.0)
        R_bad = ["8.0", "8.314", "Pa m³ mol⁻¹ K⁻¹"]
        pb_test_refused(() -> CCAM.N2_solid_bound(other, c, T, P), R_bad)
        pb_test_refused(() -> CCAM.N2_inventory_bound(other, c, T, P), R_bad)
        pb_test_refused(() -> CCAM.recovered_CO2_bound(o, c, other, T, P, s), R_bad)
        pb_test_refused(() -> CCAM.break_even_temperature(n, o, c, other, P, s; bracket...), R_bad)
        pb_test_refused(() -> CCAM.break_even_summary(n, o, c, other, P, s; bracket...), R_bad)
    end
end

@testset "PB14: every new function is type-stable [julia-code rule]" begin
    p = pb_parameters(2.0e3)
    o, c, iso = p.operating, p.column, haghpanah2013_isotherm(p)
    T, P, s = 280.0, 1.02e5, 0.005
    bracket = (; T_lo = 150.0, T_hi = 400.0, atol = 1.0e-6)
    @inferred CCAM.adsorbent_volume(c, :bed)
    @inferred CCAM.implied_CO2_per_cycle(0.5, 0.05, 400.0)
    @inferred CCAM.implied_CO2_per_cycle_E3_printed(0.5, 0.05, 400.0, 1.0, 0.58)
    @inferred CCAM.bound_pressure(o, 0.02)
    @inferred CCAM.adsorption_CO2_bound(o, c, T, P)
    @inferred CCAM.N2_solid_bound(iso, c, T, P)
    @inferred CCAM.N2_inventory_bound(iso, c, T, P)
    n_ref = @inferred CCAM.recovered_CO2_bound(o, c, iso, T, P, s)
    @inferred CCAM.break_even_temperature(n_ref, o, c, iso, P, s; bracket...)
    # Inside the bracket's range and both one-sided outcomes.
    n_lo = CCAM.recovered_CO2_bound(o, c, iso, bracket.T_lo, P, s)
    n_hi = CCAM.recovered_CO2_bound(o, c, iso, bracket.T_hi, P, s)
    for n_req in (n_ref, 2 * n_lo, n_hi / 2)
        @inferred CCAM.break_even_summary(n_req, o, c, iso, P, s; bracket...)
    end
end

@testset "PB15: break_even_summary reports one-sided outcomes outside the bracket and T* inside it [derivation Sec. 5; construction]" begin
    p = pb_parameters(2.0e3)
    o, c, iso = p.operating, p.column, haghpanah2013_isotherm(p)
    P, s = 1.02e5, 0.005
    bracket = (; T_lo = 150.0, T_hi = 400.0, atol = 1.0e-6)
    n_lo = CCAM.recovered_CO2_bound(o, c, iso, bracket.T_lo, P, s)
    n_hi = CCAM.recovered_CO2_bound(o, c, iso, bracket.T_hi, P, s)
    n_in = CCAM.recovered_CO2_bound(o, c, iso, 260.0, P, s)

    below = CCAM.break_even_summary(n_lo * (1 + 1.0e-6), o, c, iso, P, s; bracket...)
    @test below.T_star == "below T_lo"
    above = CCAM.break_even_summary(n_hi * (1 - 1.0e-6), o, c, iso, P, s; bracket...)
    @test above.T_star == "above T_hi"
    inside = CCAM.break_even_summary(n_in, o, c, iso, P, s; bracket...)
    @test inside.T_star isa Real
    @test inside.T_star == CCAM.break_even_temperature(n_in, o, c, iso, P, s; bracket...)
    for summary in (below, above, inside)
        @test summary.n_max_T_lo == n_lo
        @test summary.n_max_T_hi == n_hi
    end
end

@testset "PB16: above_T_feed is true exactly when n_req < n_max(T_feed, P_max) [derivation Sec. 5; U5; construction]" begin
    p = pb_parameters(2.0e3)
    o, c, iso = p.operating, p.column, haghpanah2013_isotherm(p)
    P, s = 1.02e5, 0.005
    bracket = (; T_lo = 150.0, T_hi = 400.0, atol = 1.0e-6)
    n_feed = CCAM.recovered_CO2_bound(o, c, iso, c.T_feed, P, s)
    n_lo = CCAM.recovered_CO2_bound(o, c, iso, bracket.T_lo, P, s)
    n_hi = CCAM.recovered_CO2_bound(o, c, iso, bracket.T_hi, P, s)
    cases = (
        "slightly below n_max(T_feed)" => (n_feed * (1 - 1.0e-9), true),
        "equal to n_max(T_feed)" => (n_feed, false),
        "slightly above n_max(T_feed)" => (n_feed * (1 + 1.0e-9), false),
        "above T_hi" => (n_hi / 2, true),
        "below T_lo" => (2 * n_lo, false),
    )
    @testset "$label" for (label, (n_req, expected)) in cases
        summary = CCAM.break_even_summary(n_req, o, c, iso, P, s; bracket...)
        @test summary.above_T_feed === expected
        label == "above T_hi" && @test summary.T_star == "above T_hi"
    end
end

@testset "PB17: the x2d config is refused for a missing, unknown or invalid key, row or reference entry, naming it [experiments rule; decision 9; x2d test list Sec. 7, questions 2 and 3; A2b W7]" begin
    sandbox = pb_script_sandbox()
    settings(config::AbstractDict) = call_sandbox(sandbox, :x2d_settings, config, ROOT)

    # A copy of the reference file under mktempdir() with synthetic entries added; the
    # real file is only read.
    reference = TOML.parsefile(PB_REFERENCE)
    v8 = only(filter(entry -> entry["id"] == "v8-productivity", reference["reference"]))
    synthetic(id::AbstractString, changes::Pair...) = merge(v8, Dict{String, Any}("id" => id, changes...))
    append!(
        reference["reference"], [
            synthetic("pb17-copy-pl0.02bar"),
            synthetic("pb17-excluded-pl0.02bar", "excluded" => "synthetic entry of test PB17"),
            synthetic("pb17-unit-pl0.02bar", "unit" => "mol/(kg s)"),
            synthetic("pb17-rtol-pl0.02bar", "rtol" => 0.01),
            synthetic("pb17-pl0.01bar", "conditions" => "PB17 synthetic: P_L = 0.01 bar"),
            synthetic("pb17-pl0.005bar", "conditions" => "PB17 synthetic: P_L = 0.005 bar"),
        ]
    )
    directory = mktempdir()
    reference_file = joinpath(directory, "synthetic_reference.toml")
    open(io -> TOML.print(io, reference), reference_file, "w")

    base = TOML.parsefile(PB_CONFIG)
    base["case"]["reference_file"] = reference_file
    # The unchanged config and a one-row config pass, so each refusal below comes from
    # its one change.
    @test pb_caught(() -> settings(base)) === nothing
    one_row(P_L::Real, id::AbstractString) = merge(base, Dict{String, Any}("rows" => [Dict{String, Any}("P_L" => P_L, "reference_id" => id)]))
    @test pb_caught(() -> settings(one_row(2.0e3, "v8-productivity"))) === nothing
    @test pb_caught(() -> settings(one_row(2.0e3, "pb17-copy-pl0.02bar"))) === nothing

    @testset "missing key $key" for key in sort!(collect(keys(base)))
        config = deepcopy(base)
        delete!(config, key)
        pb_test_refused(() -> settings(config), [key])
    end
    tables = sort!([key for (key, value) in base if value isa AbstractDict && !isempty(value)])
    @test tables == ["bound", "case", "execution", "numerics", "rounding"]
    @testset "missing key [$table] $key" for table in tables, key in sort!(collect(keys(base[table])))
        config = deepcopy(base)
        delete!(config[table], key)
        pb_test_refused(() -> settings(config), [key])
    end
    @testset "missing key [[rows]] $key" for key in ("P_L", "reference_id")
        config = deepcopy(base)
        delete!(config["rows"][1], key)
        pb_test_refused(() -> settings(config), [key])
    end

    @testset "unknown key at the top level" begin
        config = deepcopy(base)
        config["unknown_entry"] = 1.0
        pb_test_refused(() -> settings(config), ["unknown_entry"])
    end
    @testset "unknown key in [$table]" for table in tables
        config = deepcopy(base)
        config[table]["unknown_entry"] = 1.0
        pb_test_refused(() -> settings(config), ["unknown_entry"])
    end
    @testset "unknown key in [[rows]]" begin
        config = deepcopy(base)
        config["rows"][1]["unknown_entry"] = 1.0
        pb_test_refused(() -> settings(config), ["unknown_entry"])
    end

    changed(table::AbstractString, key::AbstractString, value::Any) =
        merge(base, Dict{String, Any}(table => merge(base[table], Dict{String, Any}(key => value))))
    @testset "invalid [case]" begin
        pb_test_refused(() -> settings(changed("case", "spec", "haghpanah2014")), ["haghpanah2014"])
        pb_test_refused(() -> settings(changed("case", "parameter_set", "base")), ["base"])
        missing_file = joinpath(directory, "missing_reference.toml")
        pb_test_refused(() -> settings(changed("case", "reference_file", missing_file)), ["missing_reference.toml"])
    end

    @testset "non-empty [departures]" begin
        config = merge(base, Dict{String, Any}("departures" => Dict{String, Any}("column" => Dict{String, Any}("ε" => 1.1))))
        pb_test_refused(() -> settings(config), ["departures"])
    end

    @testset "rows and reference entries" begin
        # The entry's P_L as its conditions field writes it, and the row's P_L in Pa as
        # the config gives it.
        pb_test_refused(() -> settings(one_row(2.0e3, "v11-productivity-pl0.03bar")), ["0.03 bar", "2000.0"])
        pb_test_refused(() -> settings(one_row(2.0e3, "no-such-entry")), ["no-such-entry"])
        pb_test_refused(() -> settings(one_row(2.0e3, "pb17-excluded-pl0.02bar")), ["pb17-excluded-pl0.02bar"])
        pb_test_refused(() -> settings(one_row(2.0e3, "pb17-unit-pl0.02bar")), ["pb17-unit-pl0.02bar"])
        pb_test_refused(() -> settings(one_row(2.0e3, "pb17-rtol-pl0.02bar")), ["pb17-rtol-pl0.02bar"])
        pb_test_refused(() -> settings(one_row(1.0e3, "pb17-pl0.01bar")), ["1000.0"])
        pb_test_refused(() -> settings(one_row(5.0e2, "pb17-pl0.005bar")), ["500.0"])
        row = Dict{String, Any}("P_L" => 2.0e3, "reference_id" => "v8-productivity")
        duplicated = merge(base, Dict{String, Any}("rows" => [row, deepcopy(row)]))
        pb_test_refused(() -> settings(duplicated), ["2000.0"])
        pb_test_refused(() -> settings(changed("bound", "readings", ["bed", "particle"])), ["particle"])
    end

    # A missing [execution] table or key, and an unknown key in it, are covered by the
    # loops above; here its thread counts (A2b W7).
    @testset "invalid [execution]" begin
        pb_test_refused(() -> settings(merge(base, Dict{String, Any}("execution" => 1))), ["execution"])
        pb_test_refused(() -> settings(changed("execution", "julia_threads", 0)), ["julia_threads", "0"])
        pb_test_refused(() -> settings(changed("execution", "julia_threads", 2.0)), ["julia_threads", "2.0"])
        pb_test_refused(() -> settings(changed("execution", "blas_threads", -1)), ["blas_threads", "-1"])
        pb_test_refused(() -> settings(changed("execution", "blas_threads", true)), ["blas_threads", "true"])
    end

    @testset "julia_threads other than this process's is refused by main, naming both, before any run directory [A2b W7]" begin
        n = Threads.nthreads()
        config = TOML.parsefile(PB_SMOKE_CONFIG)
        config["execution"]["julia_threads"] = n + 1
        path = joinpath(mktempdir(), basename(PB_SMOKE_CONFIG))
        open(io -> TOML.print(io, config), path, "w")
        root = mktempdir()
        run_main(config_path::AbstractString) = withenv("RESULTS_ROOT" => root) do
            call_sandbox(sandbox, :main, config_path)
        end
        pb_test_refused(() -> run_main(path), [string(n + 1), string(n)])
        @test isempty(readdir(root))
    end
end

@testset "PB18: the full x2d config passes every check, with the five rows and the T_min grid of questions 2 and 4 [x2d test list Sec. 7]" begin
    sandbox = pb_script_sandbox()
    config = TOML.parsefile(PB_CONFIG)
    settings = call_sandbox(sandbox, :x2d_settings, config, ROOT)
    @test config["case"]["reference_file"] == "test/reference/haghpanah2013.toml"
    # 0.02, 0.03, 0.05, 0.07 and 0.1 bar, in Pa.
    @test [row.P_L for row in settings.rows] == [2.0e3, 3.0e3, 5.0e3, 7.0e3, 1.0e4]
    @test [row.reference_id for row in settings.rows] == [
        "v8-productivity", "v11-productivity-pl0.03bar", "v11-productivity-pl0.05bar",
        "v11-productivity-pl0.07bar", "v11-productivity-pl0.1bar",
    ]
    bound = config["bound"]
    @test (bound["T_min_start"], bound["T_min_stop"], bound["T_min_step"], bound["T_min_last"]) == (230.0, 298.0, 1.0, 298.15)
    @test settings.T_min == [collect(230.0:1.0:298.0); 298.15]
    @test settings.T_min[end - 1] == 298.0
    @test last(settings.T_min) == 298.15
end

@testset "PB19-PB21: x2d experiment smoke run and the interval of T* [experiments rule; derivation Secs. 4.6, 5; x2d test list question 5]" begin
    # A copy of the smoke config with this session's julia_threads (smoke.jl).
    session_config = smoke_session_config(PB_SMOKE_CONFIG)
    config = TOML.parsefile(session_config)
    root = mktempdir()
    before = smoke_repository_files(ROOT)
    directory = smoke_run(PB_SCRIPT, session_config, root)

    entries = Dict(entry.id => entry for entry in load_reference(joinpath(ROOT, config["case"]["reference_file"])))
    bound, numerics, rounding = config["bound"], config["numerics"], config["rounding"]
    s = bound["s"]
    bracket = (; T_lo = numerics["T_lo"], T_hi = numerics["T_hi"], atol = numerics["atol"])
    summary_path = joinpath(directory, "summary.toml")
    summary = isfile(summary_path) ? TOML.parsefile(summary_path) : Dict{String, Any}()
    results = get(summary, "results", Dict{String, Any}[])
    result(P_L::Real, reading::AbstractString, case::AbstractString, δ::Real, corner::AbstractString) = only(
        filter(results) do r
            r["P_L"] == P_L && r["reading"] == reading && r["case"] == case && r["delta"] == δ && r["corner"] == corner
        end
    )

    @testset "PB19: run directory, n_max grid and summary match the reference entries and direct calls [experiments rule; smoke]" begin
        smoke_run_checks(directory, root, session_config)
        @test smoke_repository_files(ROOT) == before
        @test isfile(joinpath(directory, "n_max_grid.csv"))
        @test isfile(summary_path)
        @test [row["P_L"] for row in config["rows"]] == [2.0e3, 1.0e4]

        # Per row: the productivity, its interval and how it was obtained, from the entry.
        @test length(summary["rows"]) == length(config["rows"])
        for row in config["rows"]
            entry = entries[row["reference_id"]]
            recorded = only(filter(r -> r["P_L"] == row["P_L"], summary["rows"]))
            @test recorded["reference_id"] == entry.id
            @test recorded["productivity"] == entry.value
            @test recorded["productivity_low"] == entry.value - entry.atol
            @test recorded["productivity_high"] == entry.value + entry.atol
            @test recorded["obtained"] == entry.obtained
        end

        # n_max_grid.csv: every (row, T_min, δ) once, each equal to a direct call.
        lines = filter(!isempty, readlines(joinpath(directory, "n_max_grid.csv")))
        @test split(first(lines), ',') == ["P_L_Pa", "T_min_K", "delta", "n_max_mol"]
        grid = [parse.(Float64, split(line, ',')) for line in lines[2:end]]
        expected_keys = Set(
            (row["P_L"], T, δ) for row in config["rows"] for T in pb_T_min_grid(bound) for δ in bound["delta"]
        )
        @test length(grid) == length(expected_keys)
        @test Set((P_L, T, δ) for (P_L, T, δ, _) in grid) == expected_keys
        for (P_L, T_min, δ, n_max) in grid
            p = pb_parameters(P_L)
            o = p.operating
            @test n_max == CCAM.recovered_CO2_bound(o, p.column, haghpanah2013_isotherm(p), T_min, CCAM.bound_pressure(o, δ), s)
        end

        # summary.toml results: every row, reading, case, δ and corner once; the corner
        # values are the named corners, and n_req equals a direct call.
        readings, cases, corners = bound["readings"], ("E3a", "E3_printed"), ("highest", "lowest")
        expected_results = Set(
            (row["P_L"], reading, case, δ, corner)
                for row in config["rows"] for reading in readings for case in cases for δ in bound["delta"] for corner in corners
        )
        @test length(results) == length(expected_results)
        @test Set((r["P_L"], r["reading"], r["case"], r["delta"], r["corner"]) for r in results) == expected_results
        for r in results
            row = only(filter(row -> row["P_L"] == r["P_L"], config["rows"]))
            entry = entries[row["reference_id"]]
            p = pb_parameters(r["P_L"])
            Pr, v_feed, P_H = pb_corner(entry, p.operating, rounding, r["corner"])
            @test (r["productivity"], r["v_feed"], r["P_H"]) == (Pr, v_feed, P_H)
            o = pb_operating(p.operating, v_feed, P_H)
            V_ads = CCAM.adsorbent_volume(p.column, Symbol(r["reading"]))
            @test r["n_req"] == pb_n_req(r["case"], Pr, V_ads, o, p.column)
        end

        # The E3-as-printed companion at 0.1 bar is one-sided, so the smoke run covers it.
        companion = filter(r -> r["P_L"] == 1.0e4 && r["case"] == "E3_printed", results)
        @test !isempty(companion)
        @test all(r -> r["T_star"] == "below T_lo", companion)
    end

    # One case of the 0.02 bar row: reading (a), E3 (a), δ = 0.
    P_L, reading, case, δ = 2.0e3, "bed", "E3a", 0.0
    p = pb_parameters(P_L)
    c, iso = p.column, haghpanah2013_isotherm(p)

    @testset "PB20: T* at Pr - atol and Pr + atol equal direct calls, and the larger amount needs a colder bed [derivation Sec. 4.6]" begin
        highest = result(P_L, reading, case, δ, "highest")   # Pr - atol
        lowest = result(P_L, reading, case, δ, "lowest")     # Pr + atol
        for r in (highest, lowest)
            @test r["T_star"] isa Real
            o = pb_operating(p.operating, r["v_feed"], r["P_H"])
            T_star = CCAM.break_even_temperature(r["n_req"], o, c, iso, CCAM.bound_pressure(o, δ), s; bracket...)
            @test r["T_star"] == T_star
        end
        @test lowest["T_star"] < highest["T_star"]
    end

    @testset "PB21: the recorded T* range is the range over the eight corners of Pr, v_feed and P_H, at the corners of question 5 [derivation Sec. 4.6]" begin
        highest = result(P_L, reading, case, δ, "highest")
        lowest = result(P_L, reading, case, δ, "lowest")
        entry = entries[only(filter(row -> row["P_L"] == P_L, config["rows"]))["reference_id"]]
        o_row = p.operating
        h_v, h_P = rounding["h_v_feed"], rounding["h_P_H"]
        V_ads = CCAM.adsorbent_volume(c, Symbol(reading))
        T_star = Dict{NTuple{3, Float64}, Float64}()
        for Pr in (entry.value - entry.atol, entry.value + entry.atol),
                v_feed in (o_row.v_feed - h_v, o_row.v_feed + h_v),
                P_H in (o_row.P_H - h_P, o_row.P_H + h_P)
            o = pb_operating(o_row, v_feed, P_H)
            n_req = pb_n_req(case, Pr, V_ads, o, c)
            T_star[(Pr, v_feed, P_H)] = CCAM.break_even_temperature(n_req, o, c, iso, CCAM.bound_pressure(o, δ), s; bracket...)
        end
        @test length(T_star) == 8
        @test highest["T_star"] == maximum(values(T_star))
        @test lowest["T_star"] == minimum(values(T_star))
        @test argmax(T_star) == pb_corner(entry, o_row, rounding, "highest")
        @test argmin(T_star) == pb_corner(entry, o_row, rounding, "lowest")
    end
end
