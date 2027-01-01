# Tests EC1-EC4 (EC5 is the 7b report's) of docs/plans/mpc-official-runs-tests.md (items 7b and 4, F. Comparator):
# the vacuum pump efficiency eta(P) of [pai2021, Table 1], the Pai-form step energies of
# [pai2021, Eqs. (S10)-(S13)] against the constant-efficiency forms of [haghpanah2013,
# Eqs. (66)-(69)], and the comparator C(d), C and the verdict of decision 6 (a). Expected
# values come from test/reference/pai2021.toml, from the spec's expression evaluated in
# exact rational arithmetic, from the verified haghpanah2013 energies, or are binary
# fractions in closed form. Nothing is written.

@isdefined(shared_sandbox) || include("../sandbox.jl")

const PAI2021_REFERENCE = joinpath(ROOT, "test", "reference", "pai2021.toml")
const ENERGY_COMPARATOR = joinpath(ROOT, "experiments", "common", "energy_comparator.jl")

"""
    eta_table1(P_bar::Rational) -> Float64

The expression of [pai2021, Table 1] (spec Sec. 6.1, read as a fraction, A1),
15.84 P / (1 + 19.8 P) with `P_bar` the pressure in bar, evaluated exactly and rounded
once to `Float64`: the expected value of EC1, independent of the code under test.
"""
eta_table1(P_bar::Rational) = Float64(1584 // 100 * P_bar / (1 + 198 // 10 * P_bar))

"""
    with_eta(e::EnergyParameters, η::Real) -> EnergyParameters

A copy of `e` with the constant efficiency `η` (unit 1) in place of e.η.
"""
with_eta(e::EnergyParameters, η::Real) =
    EnergyParameters(e.P_f, e.γ, η, e.P_atm, e.P_discharge, e.M_CO2, e.P_plant, e.m_dot_CO2_emitted, e.capture_fraction)

"""
    with_P_f(e::EnergyParameters, P_f::Real) -> EnergyParameters

A copy of `e` with the feed pressure `P_f` (Pa) in place of e.P_f.
"""
with_P_f(e::EnergyParameters, P_f::Real) =
    EnergyParameters(P_f, e.γ, e.η, e.P_atm, e.P_discharge, e.M_CO2, e.P_plant, e.m_dot_CO2_emitted, e.capture_fraction)

"""
    thrown_message(f::Function) -> String

The message of the `ArgumentError` that `f()` throws, or `""` if it throws nothing or
another kind of error.
"""
function thrown_message(f::Function)
    try
        f()
    catch caught
        return caught isa ArgumentError ? sprint(showerror, caught) : ""
    end
    return ""
end

"""
    comparator(name::Symbol) -> Function

The function `name` of experiments/common/energy_comparator.jl, included once into a
sandbox module, called in the latest world.
"""
comparator(name::Symbol) = (args...) -> call_sandbox(shared_sandbox(ENERGY_COMPARATOR), name, args...)

@testset "EC1 (a): eta(P) at the pressures of test/reference/pai2021.toml [pai2021, Table 1; spec Sec. 6.1, A1, M2]" begin
    # Needs `pressure_Pa` on ReferenceEntry (loader row of the test list).
    entries = load_reference(PAI2021_REFERENCE)
    @test !isempty(entries)
    eff = pai2021_efficiency()
    for entry in entries
        @test entry.excluded === nothing
        @test reference_check(entry, pai2021_eta(eff, entry.pressure_Pa)).status == REFERENCE_PASS
    end
end

@testset "EC1 (b): eta(P) at both ends of the range the paper uses, 0.01 and 5.00 bar [pai2021, Table 1; spec U2]" begin
    eff = pai2021_efficiency()
    # 4 eps: a few floating-point operations and the Pa-to-bar conversion, as the
    # tolerance_basis of test/reference/pai2021.toml.
    rtol = 4 * eps(Float64)
    @test isapprox(pai2021_eta(eff, 1.0e3), eta_table1(1 // 100); rtol = rtol, atol = 0)
    @test isapprox(pai2021_eta(eff, 5.0e5), eta_table1(5 // 1); rtol = rtol, atol = 0)
    @inferred pai2021_eta(eff, 1.0e4)
end

@testset "EC1 (c): eta(P) outside 0.01-5.00 bar is refused without the opt-in, naming value and unit [pai2021, spec U2; decision 9]" begin
    eff = pai2021_efficiency()
    eff_above = pai2021_efficiency(; above_range = true)
    # Above 5 bar: P_H of the Table 6 row at P_L = 0.07 bar (5.73 bar) and the next float above the end.
    for P in (nextfloat(5.0e5), 5.73e5)
        message = thrown_message(() -> pai2021_eta(eff, P))
        @test occursin(string(P), message) && occursin("Pa", message)
    end
    # Below 0.01 bar no decision lifts the range: refused with and without the opt-in.
    for model in (eff, eff_above), P in (prevfloat(1.0e3), 0.0, -1.0e4)
        message = thrown_message(() -> pai2021_eta(model, P))
        @test occursin(string(P), message) && occursin("Pa", message)
    end
end

@testset "EC1 (d): with the opt-in, the Table 1 expression above 5 bar; unchanged inside the range [pai2021, Table 1; decision 9]" begin
    eff = pai2021_efficiency()
    eff_above = pai2021_efficiency(; above_range = true)
    # As EC1 (b).
    rtol = 4 * eps(Float64)
    @test isapprox(pai2021_eta(eff_above, 5.73e5), eta_table1(573 // 100); rtol = rtol, atol = 0)
    @test isapprox(pai2021_eta(eff_above, 6.0e5), eta_table1(6 // 1); rtol = rtol, atol = 0)
    for P in (1.0e3, 1.0e4, 1.0e5, 5.0e5)
        @test pai2021_eta(eff_above, P) === pai2021_eta(eff, P)
    end
end

@testset "EC1 (e): the step energies evaluate eta at each counted P(t), so a P_H above 5 bar needs the opt-in [pai2021, Eq. (S10), A3, A4, U1; decision 9]" begin
    e = haghpanah2013_parameters().energy
    Q = fill(2.0^-10, 4)
    Δt = fill(2.0^-3, 4)
    P = [2.0e5, 4.0e5, 5.73e5, 5.0e5]
    eff = pai2021_efficiency()
    eff_above = pai2021_efficiency(; above_range = true)
    message = thrown_message(() -> pai2021_E_ads(Q, P, Δt, e, P_k -> pai2021_eta(eff, P_k)))
    @test occursin(string(5.73e5), message) && occursin("Pa", message)
    E = pai2021_E_ads(Q, P, Δt, e, P_k -> pai2021_eta(eff_above, P_k))
    @test isfinite(E) && E > 0
end

@testset "EC1 (f): the highest pressure at which eta is evaluated is reported per step [pai2021, U7 (a); decision 9]" begin
    e = haghpanah2013_parameters().energy
    P_atm = e.P_atm
    # Compression steps evaluate eta where P > P_atm, the vacuum steps where P < P_atm (U7 (a)).
    P_ads = [P_atm / 2, 3 * P_atm, 5.73 * P_atm, P_atm, 2 * P_atm]
    P_vac = [P_atm / 4, P_atm / 2, 2 * P_atm, P_atm]
    @test eta_pressure_max(P_ads, e, :ads) == 5.73 * P_atm
    @test eta_pressure_max(P_ads, e, :press) == 5.73 * P_atm
    @test eta_pressure_max(P_vac, e, :blo) == P_atm / 2
    @test eta_pressure_max(P_vac, e, :evac) == P_atm / 2
    # No counted step: compression steps all at or below P_atm, vacuum steps all at or above.
    @test eta_pressure_max([P_atm / 2, P_atm], e, :ads) === nothing
    @test eta_pressure_max([P_atm / 2, P_atm], e, :press) === nothing
    @test eta_pressure_max([2 * P_atm, P_atm], e, :blo) === nothing
    @test eta_pressure_max([2 * P_atm, P_atm], e, :evac) === nothing
    @test_throws ArgumentError eta_pressure_max(P_ads, e, :bd)
end

@testset "EC1 (g): eta is evaluated only where the integrand counts, and the reported maximum is the highest pressure used [pai2021, U7 (a), U4; decision 9]" begin
    e = haghpanah2013_parameters().energy
    P_atm = e.P_atm
    # No step at exactly P_atm, so every step is either counted or not under U7 (a).
    # Compression series: uncounted steps at 5.0e2 Pa (below the U2 lower end) and 5.0e4 Pa.
    # Vacuum series: uncounted steps at 6.0e5 and 5.73e5 Pa (above 5 bar, as a blowdown at
    # z = L starts near P_H, U4) and 2.0e5 Pa.
    P_comp = [5.0e2, 5.0e4, 2.0e5, 4.0e5, 1.5e5]
    P_vac = [6.0e5, 5.73e5, 2.0e5, 5.0e4, 1.0e4, 7.0e4]
    cases = (
        (pai2021_E_press, :press, P_comp, P -> P > P_atm), (pai2021_E_ads, :ads, P_comp, P -> P > P_atm),
        (pai2021_E_blo, :blo, P_vac, P -> P < P_atm), (pai2021_E_evac, :evac, P_vac, P -> P < P_atm),
    )
    eff = pai2021_efficiency()
    for (energy, step, P, counts) in cases
        n = length(P)
        Q = [k * 2.0^-10 for k in 1:n]
        Δt = fill(2.0^-3, n)
        counted = filter(counts, P)
        seen = Float64[]
        energy(Q, P, Δt, e, P_k -> (push!(seen, P_k); e.η))
        @test Set(seen) == Set(counted)
        @test maximum(seen) == eta_pressure_max(P, e, step)

        # Without the opt-in the uncounted steps outside 0.01-5.00 bar are not refused, and
        # the energy equals that of the series without the uncounted steps.
        keep = counts.(P)
        E_full = energy(Q, P, Δt, e, P_k -> pai2021_eta(eff, P_k))
        E_kept = energy(Q[keep], P[keep], Δt[keep], e, P_k -> pai2021_eta(eff, P_k))
        @test isfinite(E_full) && E_full > 0
        # n eps: the round-off of a reassociated sum of n terms of one sign.
        @test isapprox(E_full, E_kept; rtol = n * eps(Float64), atol = 0)
    end
end

@testset "EC2 (a): constant-efficiency limit of the Pai-form step energies, and eta(P) inside the sum [pai2021, Eqs. (S10)-(S13), A4, U7; haghpanah2013, Eqs. (66)-(69)]" begin
    e = haghpanah2013_parameters().energy
    P_atm = e.P_atm
    # The limit needs P_f == P_atm (haghpanah2013 compresses from P_f, pai2021 from P_atm, U5).
    @test e.P_f == P_atm
    eta_const = P_k -> e.η
    n = 16
    Q = [k * 2.0^-10 for k in 1:n]
    Δt = [2.0^-3 + k * 2.0^-6 for k in 1:n]
    # Compression series at or above P_atm (one step at P_atm, bracket 0 in both forms);
    # vacuum series at or below P_atm. Every counted term has one sign, so the round-off
    # of moving one division into the n-term sum is at most n eps relative.
    P_comp = [P_atm * (1 + (k - 1) / 32) for k in 1:n]
    P_vac = [P_atm * (1 - (k - 1) / 32) for k in 1:n]
    rtol = n * eps(Float64)
    @test isapprox(pai2021_E_press(Q, P_comp, Δt, e, eta_const), E_press(Q, P_comp, Δt, e); rtol = rtol, atol = 0)
    @test isapprox(@inferred(pai2021_E_ads(Q, P_comp, Δt, e, eta_const)), E_ads(Q, P_comp, Δt, e); rtol = rtol, atol = 0)
    @test isapprox(@inferred(pai2021_E_blo(Q, P_vac, Δt, e, eta_const)), E_bd(Q, P_vac, Δt, e); rtol = rtol, atol = 0)
    # The accumulator takes the efficiency's value type too: a BigFloat efficiency on Float64
    # series gives a BigFloat, inferred.
    eta_big = P_k -> big(e.η)
    @test @inferred(pai2021_E_ads(Q, P_comp, Δt, e, eta_big)) isa BigFloat
    @test @inferred(pai2021_E_blo(Q, P_vac, Δt, e, eta_big)) isa BigFloat
    @test isapprox(pai2021_E_evac(Q, P_vac, Δt, e, eta_const), E_evac(Q, P_vac, Δt, e); rtol = rtol, atol = 0)

    # eta(P(t)) inside the sum (A4 (b)): two blowdown steps at 0.25 and 0.5 bar give the sum
    # of two one-step constant-efficiency energies, each with eta at its own pressure.
    eff = pai2021_efficiency()
    Q2, Δt2 = [2.0^-9, 3 * 2.0^-10], [2.0^-2, 2.0^-3]
    P2 = [2.5e4, 5.0e4]
    η_1, η_2 = eta_table1(1 // 4), eta_table1(1 // 2)
    expected = E_bd(Q2[1:1], P2[1:1], Δt2[1:1], with_eta(e, η_1)) + E_bd(Q2[2:2], P2[2:2], Δt2[2:2], with_eta(e, η_2))
    # 4 eps for each eta (EC1 (b)), 2 eps for dividing by eta and k_exp separately instead
    # of by their product (metrics.jl:139), 1 eps for the sum of two positive terms.
    @test isapprox(@inferred(pai2021_E_blo(Q2, P2, Δt2, e, P_k -> pai2021_eta(eff, P_k))), expected; rtol = 7 * eps(Float64), atol = 0)
end

@testset "EC2 (b): where the two forms differ: adsorption below P_atm (U7 (a)) and P_f != P_atm (U5) [pai2021, Eqs. (S10), (S13), U5, U7; haghpanah2013, Eqs. (66), (67)]" begin
    e = haghpanah2013_parameters().energy
    P_atm = e.P_atm
    eta_const = P_k -> e.η
    n = 8
    Q = [k * 2.0^-10 for k in 1:n]
    Δt = fill(2.0^-3, n)
    # Adsorption steps below P_atm: pai2021 sets the integrand to 0 (U7 (a)); haghpanah2013
    # Eq. (67) subtracts them, as printed. The Pai form equals Eq. (67) with those steps' flow
    # set to 0, and exceeds Eq. (67) on the full series.
    P = [P_atm * (k <= 3 ? 1 - k / 16 : 1 + k / 16) for k in 1:n]
    Q_counted = [P[k] < P_atm ? 0.0 : Q[k] for k in 1:n]
    E_pai = pai2021_E_ads(Q, P, Δt, e, eta_const)
    # As EC2 (a): the counted terms have one sign.
    @test isapprox(E_pai, E_ads(Q_counted, P, Δt, e); rtol = n * eps(Float64), atol = 0)
    @test E_pai > E_ads(Q, P, Δt, e)

    # The Pai form compresses from P_atm and never reads P_f: with P_f = P_atm / 2 it equals
    # Eq. (66) at P_f = P_atm and differs from Eq. (66) at P_f = P_atm / 2.
    e_half = with_P_f(e, P_atm / 2)
    P_comp = [P_atm * (1 + k / 16) for k in 1:n]
    E_pai_half = pai2021_E_press(Q, P_comp, Δt, e_half, eta_const)
    @test isapprox(E_pai_half, E_press(Q, P_comp, Δt, e); rtol = n * eps(Float64), atol = 0)
    @test !isapprox(E_pai_half, E_press(Q, P_comp, Δt, e_half); rtol = n * eps(Float64), atol = 0)
    # By how much: with κ = (γ-1)/γ, r = P_atm / P_f and x = P_k / P_atm > 1, each Eq. (66)
    # bracket (r x)^κ - 1 exceeds r^κ times the Pai bracket x^κ - 1 by r^κ - 1 > 0, so with
    # all terms of one sign Eq. (66) at P_f = P_atm / 2 exceeds r^κ (> 1) times the Pai form.
    κ = (e.γ - 1) / e.γ
    @test all(>(P_atm), P_comp)
    @test E_press(Q, P_comp, Δt, e_half) > (P_atm / e_half.P_f)^κ * E_pai_half
end

@testset "EC3: comparator C(d) and C = max_d C(d) on binary fractions [mpc-official-runs question 8 (a), decision 6 (a), amended 2026-12-27]" begin
    C_node = comparator(:comparator_node)
    C_max = comparator(:comparator_max)
    # Curve points k = 1:4, nominal k = 2. E_T_Pai / E_T_Pai(nom) = 9/8, 1, 5/4, 7/8;
    # E_T_const / E_T_const(nom) = 17/16, 1, 19/16, 1. Differences 1/16, 0, 1/16, -1/8, so
    # C(d) = 1/8 (the literal reading (b), the range of E_T_Pai over E_T_Pai(nom), is 3/8).
    E_pai = 2.0^20 .* [9 / 8, 1, 5 / 4, 7 / 8]
    E_const = 2.0^19 .* [17 / 16, 1, 19 / 16, 1]
    @test C_node(E_pai, E_const, 2) === 2.0^-3
    # A uniform efficiency factor cancels.
    @test C_node(0.75 .* E_const, E_const, 2) === 0.0
    # Scale invariance of each energy series, each alone and both together.
    @test C_node(2.0^3 .* E_pai, E_const, 2) === C_node(E_pai, E_const, 2)
    @test C_node(E_pai, 2.0^-2 .* E_const, 2) === C_node(E_pai, E_const, 2)
    @test C_node(2.0^3 .* E_pai, 2.0^-2 .* E_const, 2) === C_node(E_pai, E_const, 2)
    # A curve holding only the nominal point.
    @test C_node([2.0^20], [2.0^19], 1) === 0.0

    result = C_max([2.0^-4, 2.0^-3, 2.0^-5], ["y1_f1", "y2_f1", "y3_f1"])
    @test result.C === 2.0^-3
    @test result.node == "y2_f1"

    # Refusals, each naming the offending value.
    @test_throws ArgumentError C_node(E_pai, E_const[1:3], 2)
    @test_throws ArgumentError C_node(E_pai, E_const, 5)
    @test_throws ArgumentError C_node(E_pai, E_const, 0)
    for bad in (0.0, -2.0^19, NaN, Inf)
        E_bad = copy(E_const)
        E_bad[3] = bad
        message = thrown_message(() -> C_node(E_pai, E_bad, 2))
        @test occursin(string(bad), message) && occursin("J kg", message)
        message = thrown_message(() -> C_node(E_bad, E_const, 2))
        @test occursin(string(bad), message) && occursin("J kg", message)
    end
    @test_throws ArgumentError C_max(Float64[], String[])
    @test_throws ArgumentError C_max([2.0^-4, 2.0^-3], ["y1_f1"])
end

@testset "EC4: verdict on no energy term: pass if max_d R_E <= C, otherwise flag naming the node [mpc-official-runs Sec. 6.4 Criteria; question 8 (a), decision 6 (a)]" begin
    verdict = comparator(:comparator_verdict)
    C = 2.0^-3
    # Equality counts as within.
    at = verdict(C, "y4_f2", C, "y2_f1")
    @test at.status == "pass"
    @test at.value === C
    below = verdict(C - 2.0^-10, "y4_f2", C, "y2_f1")
    @test below.status == "pass"
    above = verdict(C + 2.0^-10, "y4_f2", C, "y2_f1")
    @test above.status == "flag"
    @test above.value === C + 2.0^-10
    @test occursin("y4_f2", above.detail) && occursin("y2_f1", above.detail)
    @test all(v -> v.status in ("pass", "flag"), (at, below, above))
    @test_throws ArgumentError verdict(NaN, "y4_f2", C, "y2_f1")
    @test_throws ArgumentError verdict(C, "y4_f2", NaN, "y2_f1")
    # A negative max_d R_E or C is refused, naming the value and its node; zero is accepted.
    message = thrown_message(() -> verdict(-2.0^-10, "y4_f2", C, "y2_f1"))
    @test occursin(string(-2.0^-10), message) && occursin("y4_f2", message)
    message = thrown_message(() -> verdict(C, "y4_f2", -2.0^-10, "y2_f1"))
    @test occursin(string(-2.0^-10), message) && occursin("y2_f1", message)
    @test verdict(0.0, "y4_f2", 0.0, "y2_f1").status == "pass"
end

@testset "Series step names to the pai2021 steps: press, ads, bd, evac to the pressurisation, adsorption, blowdown and evacuation forms [pai2021, Eqs. (S10)-(S13); haghpanah2013, Eqs. (66)-(69); ENERGY_SERIES_HEADER]" begin
    mapping = sandbox_global(shared_sandbox(ENERGY_COMPARATOR), :PAI2021_STEP_OF_SERIES)
    # The step names the energy series writes (official-runs tests RF4 (a)), in its order,
    # and the four pai2021 steps in the same order.
    @test String.(collect(keys(mapping))) == ["press", "ads", "bd", "evac"]
    @test Tuple(values(mapping)) == CO2CaptureAdsorptionModels.PAI2021_STEPS
    # Each mapped step is the matching form: with a constant efficiency and e.P_f == P_atm
    # it gives the haghpanah2013 energy of the series step of the same name (as EC2 (a)).
    e = haghpanah2013_parameters().energy
    P_atm = e.P_atm
    @test e.P_f == P_atm
    n = 4
    Q, Δt = [k * 2.0^-10 for k in 1:n], fill(2.0^-3, n)
    P_comp, P_vac = [P_atm * (1 + k / 8) for k in 1:n], [P_atm * (1 - k / 8) for k in 1:n]
    haghpanah = (press = (E_press, P_comp), ads = (E_ads, P_comp), bd = (E_bd, P_vac), evac = (E_evac, P_vac))
    for (name, (E_h, P)) in pairs(haghpanah)
        # n eps: one division moved into a sum of n terms of one sign (EC2 (a)).
        E_pai = CO2CaptureAdsorptionModels.pai2021_step_energy(Q, P, Δt, e, P_k -> e.η, mapping[name])
        @test isapprox(E_pai, E_h(Q, P, Δt, e); rtol = n * eps(Float64), atol = 0)
    end
end
