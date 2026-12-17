# Tests PI19 (ledger part), PI20 and PI21 of docs/plans/mpc-interface-and-training-data.md,
# Sec. 4: the segment ledger of src/plant/ledger.jl. PI19 and PI21 run on synthetic
# records; PI20 on the nominal cycle of the shared plant fixture. Expected values are one
# pass of the existing functions over the concatenated records (PI19), `cycle_performance`
# on the same states (PI20) and closed forms written here from the spec's equations
# (PI21). Then beta = Delta N_bed / n_fed from the stream totals on a hand-built ledger
# against its exact value, and the type stability of `cycle_outcome` (plan question 27).
# Nothing is written.
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG

@isdefined(plant_fixtures) || include("fixtures.jl")
@isdefined(metrics_compression_energy) || include("../haghpanah2013/metrics_helpers.jl")

"""
    ledger_synthetic_segment(rng::StableRNG, step::Symbol, n::Integer, t_start::Real, feed::FeedInput, p::Haghpanah2013Parameters) -> SegmentRecord

A synthetic segment record of `step` with `n` ministeps, starting at the step-local time
`t_start` (s) under the feed `feed` and the nominal decision of `p`, with values drawn
from `rng`: step lengths in [0.25, 1.25) s; through the open device a flow in
[0.01, 0.05) mol s⁻¹, a CO2 fraction in [0.1, 0.9), a temperature in [290, 310) K, a
concentration in [5, 45) mol m⁻³ and port pressures in [1/2, 3/2) of P_f (pressurisation)
or of P_atm (the other steps), so that both branches of Eqs. (66), (68), (69) occur; and
a first-cell pressure in [1, 1.1) P_f, so that every term of Eq. (67) is positive.
"""
function ledger_synthetic_segment(
        rng::StableRNG, step::Symbol, n::Integer, t_start::Real, feed::FeedInput, p::Haghpanah2013Parameters,
    )
    c, e = p.column, p.energy
    P_ref = step == :press ? e.P_f : e.P_atm
    dt = 0.25 .+ rand(rng, n)
    y_CO2 = 0.1 .+ 0.8 .* rand(rng, n)
    device = synthetic_device(
        dt;
        F = 0.01 .+ 0.04 .* rand(rng, n), y_up = permutedims(hcat(y_CO2, 1 .- y_CO2)),
        T_up = 290 .+ 20 .* rand(rng, n), c_up = 5 .+ 40 .* rand(rng, n),
        P_in = P_ref .* (0.5 .+ rand(rng, n)), P_out = P_ref .* (0.5 .+ rand(rng, n)),
    )
    return synthetic_segment(
        step, dt, device;
        decision = nominal_decision(p), feed, P_1 = e.P_f .* (1 .+ 0.1 .* rand(rng, n)), n_gas = 1 .+ rand(rng, n),
        T_closed = c.T_feed, c_closed = 20.0, P_closed = P_ref, t_start,
    )
end

"""
    ledger_synthetic_cycle(p::Haghpanah2013Parameters) -> NamedTuple

For each step of `CYCLE_STEPS`, three consecutive synthetic segments of 4, 5 and 4
ministeps (`ledger_synthetic_segment`, one `StableRNG(20261208)` drawn in order), the
three at 0.9, 1 and 1.1 times the nominal feed velocity of `p`.
"""
function ledger_synthetic_cycle(p::Haghpanah2013Parameters)
    o = p.operating
    rng = StableRNG(20261208)
    return NamedTuple{CYCLE_STEPS}(
        map(CYCLE_STEPS) do step
            records = SegmentRecord[]
            t_start = 0.0
            for (n, factor) in ((4, 0.9), (5, 1.0), (4, 1.1))
                record = ledger_synthetic_segment(rng, step, n, t_start, FeedInput(o.y_feed, factor * o.v_feed), p)
                push!(records, record)
                t_start += sum(record.dt)
            end
            records
        end
    )
end

"""
    ledger_one_pass_energy(step::Symbol, records::AbstractVector{<:SegmentRecord}, p::Haghpanah2013Parameters, ncells::Integer) -> Real

The energy (J) of `step` from one pass of the existing functions over the concatenated
`records`, the consecutive segments of that step, on a grid of `ncells` cells: `E_press`,
`E_bd`, `E_evac` on the face flow and the boundary-side port pressure of the step's open
device, and `E_ads` on Q = ε A v_feed of each segment's own feed with the inlet face
pressure of Eq. (36) from the first-cell pressure (D007, D012).
"""
function ledger_one_pass_energy(
        step::Symbol, records::AbstractVector{<:SegmentRecord}, p::Haghpanah2013Parameters, ncells::Integer,
    )
    c, e = p.column, p.energy
    if step == :ads
        dt = reduce(vcat, [record.dt for record in records])
        Q = reduce(
            vcat,
            [fill(c.ε * CO2CaptureAdsorptionModels.A(c) * record.feed_input.v_feed, length(record.dt)) for record in records],
        )
        P = reduce(vcat, [inlet_face_pressure.(record.P_1, record.feed_input.v_feed, ncells, Ref(c)) for record in records])
        return E_ads(Q, P, dt, e)
    elseif step == :press
        feed = concatenate([record.feed_device for record in records])
        return E_press(face_flow(feed), feed.P_in, feed.Δt, e)
    elseif step == :bd
        product = concatenate([record.product_device for record in records])
        return E_bd(face_flow(product), product.P_out, product.Δt, e)
    elseif step == :evac
        extract = concatenate([record.extract_device for record in records])
        return E_evac(face_flow(extract), extract.P_out, extract.Δt, e)
    end
    throw(ArgumentError("step must be one of $CYCLE_STEPS, got $step"))
end

"""
    ledger_printed_face_pressure(P_1::Real, v::Real, ncells::Integer, p::Haghpanah2013Parameters) -> Real

Pressure at the inlet face Z = 0, Pa, from the first cell's pressure `P_1` (Pa), the
interstitial inlet velocity `v` (m s⁻¹) and the number of cells `ncells`, written in the
printed dimensionless form P̄_0.5 = P̄_1 + v̄_0.5 (ΔZ/2) / [(4/150) (ε/(1 − ε))² r_p² P_0 /
(μ v_0 L)], with P_0 = P_H, v_0 = the design v_feed, v̄_0.5 = v/v_0 and ΔZ = 1/ncells.
Ref: [haghpanah2013, Eqs. (6), (36); SI Table 2]
"""
function ledger_printed_face_pressure(P_1::Real, v::Real, ncells::Integer, p::Haghpanah2013Parameters)
    c, o = p.column, p.operating
    P_0, v_0 = o.P_H, o.v_feed
    group = (4 / 150) * (c.ε / (1 - c.ε))^2 * c.r_p^2 * P_0 / (c.μ * v_0 * c.L)
    return P_0 * (P_1 / P_0 + (v / v_0) * (1 / ncells / 2) / group)
end

"""
    ledger_vacuum_energy(Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, dt::AbstractVector{<:Real}, e::EnergyParameters) -> Real

Σ_k (1/η) γ/(γ − 1) Q_k P_k [(P_atm/P_k)^((γ − 1)/γ) − 1] Δt_k in J over the steps with
P_k < P_atm; the steps with P_k ≥ P_atm add 0. `Q` is the face volumetric flow (m³ s⁻¹),
`P` the boundary pressure (Pa) at the end of each step of length `dt` (s). The integrals
of Eqs. (68) and (69) with their zero branch applied at each step (U8 (a), E5 (a)), as a
right-endpoint sum (D007).
Ref: [haghpanah2013, Eqs. (68), (69); E5 (a); U8 (a)]
"""
function ledger_vacuum_energy(
        Q::AbstractVector{<:Real}, P::AbstractVector{<:Real}, dt::AbstractVector{<:Real}, e::EnergyParameters,
    )
    return sum(eachindex(Q, P, dt)) do k
        P[k] < e.P_atm ? metrics_compression_energy(Q[k], P[k], e.P_atm / P[k], dt[k], e) : zero(Q[k] * P[k] * dt[k])
    end
end

"""
    ledger_ramp_segment(step::Symbol, dt::AbstractVector{<:Real}, Q::AbstractVector{<:Real}, P_start::Real, P_end::Real, P_I::Real, p::Haghpanah2013Parameters) -> SegmentRecord

A synthetic record of a whole valve step `step` (`:bd` or `:evac`) under the decision
`P_I` (Pa), with ministeps of the lengths `dt` (s): the open device carries the face
flow `Q` (m³ s⁻¹) at a concentration of 20 mol m⁻³, its outlet port follows the ramp
from `P_start` to `P_end` (Pa) at the λ of `p` (`ramp_pressure` at the ministep ends) and
its inlet port lies 0.1 P_atm above the outlet.
"""
function ledger_ramp_segment(
        step::Symbol, dt::AbstractVector{<:Real}, Q::AbstractVector{<:Real},
        P_start::Real, P_end::Real, P_I::Real, p::Haghpanah2013Parameters,
    )
    c, o, e = p.column, p.operating, p.energy
    n = length(dt)
    P_out = ramp_pressure.(P_start, P_end, o.λ, cumsum(dt))
    c_up = fill(20.0, n)
    device = synthetic_device(
        dt;
        F = Q .* c_up, y_up = repeat([o.y_feed, 1 - o.y_feed], 1, n), T_up = fill(c.T_feed, n), c_up,
        P_in = P_out .+ 0.1 * e.P_atm, P_out,
    )
    return synthetic_segment(
        step, dt, device;
        decision = CycleDecision(o.t_ads, P_I), feed = nominal_feed(p), P_1 = fill(o.P_H, n), n_gas = fill(1.0, n),
        T_closed = c.T_feed, c_closed = 20.0, P_closed = o.P_H,
    )
end

@testset "PI19 (ledger): segment ledgers combined equal one pass over the concatenated records [haghpanah2013, Eqs. (62)-(64), (66)-(69); plan Sec. 2.6; D007; D012]" begin
    p = haghpanah2013_parameters()
    ncells = PLANT_NUMERICS.ncells
    segments = ledger_synthetic_cycle(p)
    total = combine([segment_ledger(record, p, ncells) for step in CYCLE_STEPS for record in segments[step]])
    @testset "$step" for step in CYCLE_STEPS
        records = segments[step]
        n = sum(record -> length(record.dt), records)
        # Moles and energies: the same n non-negative terms summed in another association, at most n·eps relative.
        rtol = n * eps(Float64)
        @testset "moles through $device" for device in PLANT_DEVICES
            one_pass = component_moles(concatenate([device_record(record, device) for record in records]))
            moles = ledger_moles(total, device, step)
            @test isapprox(moles[1], one_pass[1]; rtol = rtol)
            @test isapprox(moles[2], one_pass[2]; rtol = rtol)
        end
        E_one_pass = ledger_one_pass_energy(step, records, p, ncells)
        @test E_one_pass > 0
        @test isapprox(total.E[step_index(step)], E_one_pass; rtol = rtol)
        # Each segment's t_end − t_start carries the rounding of t_start + ΣΔt, about an ulp of
        # the step time; three segments, well inside n·eps.
        @test isapprox(total.duration[step_index(step)], sum(record -> sum(record.dt), records); rtol = rtol)
    end
end

@testset "PI20: ledger of a nominal cycle against cycle_performance on the same states [haghpanah2013, Eqs. (60)-(72); plan Sec. 2.6]" begin
    (; p, model, steps, records) = plant_fixtures()
    cycle = cycle_steps(steps)
    ledger = combine([segment_ledger(model, record) for record in records])
    outcome = cycle_outcome(ledger, p)
    named_rows = (
        (:n_press, FEED_DEVICE, :press), (:n_ads, FEED_DEVICE, :ads), (:n_raff, PRODUCT_DEVICE, :ads),
        (:n_bd, PRODUCT_DEVICE, :bd), (:n_evac, EXTRACT_DEVICE, :evac),
    )

    @testset "metrics" begin
        performance = performance_of(cycle, model)
        # Base case: P_H = P_f, so Eq. (66) stays on its zero branch (M4) and the E_press row checks only that.
        @test p.operating.P_H == p.energy.P_f
        @test performance["E_press_J"] == 0
        # Same states, independent summation: rounding only (as C5).
        rtol = 1.0e-12
        @testset "$key" for (key, column) in (
                (:Pu, "purity"), (:Re, "recovery"), (:E_press, "E_press_J"), (:E_ads, "E_ads_J"),
                (:E_bd, "E_bd_J"), (:E_evac, "E_evac_J"), (:productivity, "productivity_mol_m3_s"),
            )
            @test isapprox(outcome[key], performance[column]; rtol = rtol)
        end
    end

    @testset "named rows of the table" begin
        @testset "$key is $device in $step" for (key, device, step) in named_rows
            @test outcome[key] == ledger_moles(ledger, device, step)
        end
    end

    @testset "no flow through a closed device" begin
        table = [(device, step) for device in PLANT_DEVICES for step in CYCLE_STEPS]
        closed = filter(entry -> !any(row -> (row[2], row[3]) == entry, named_rows), table)
        @test length(closed) == 7
        @testset "$device in $step" for (device, step) in closed
            @test ledger_moles(ledger, device, step) == (0, 0)
        end
    end

    @testset "rows of $device sum to its total" for device in PLANT_DEVICES
        whole = device_record(cycle, model.process, device)
        n = length(whole.F)
        @testset "$name" for (i, name) in enumerate(("CO2", "N2"))
            rows = sum(step -> ledger_moles(ledger, device, step)[i], CYCLE_STEPS)
            magnitude = sum(abs, whole.F .* whole.y_up[i, :] .* whole.Δt)
            # The same n terms summed in another association: at most n·eps × Σ|term|.
            @test abs(rows - component_moles(whole)[i]) <= n * eps(typeof(magnitude)) * magnitude
        end
    end
end

@testset "PI21: pressurisation, adsorption, blowdown and evacuation energies of the ledger on synthetic records [haghpanah2013, Eqs. (66)-(69); E5 (a), U8 (a); D012]" begin
    ncells = PLANT_NUMERICS.ncells

    @testset "(a) adsorption with two v_feed pieces [haghpanah2013, Eqs. (14), (36), (67); D012]" begin
        p = haghpanah2013_parameters()
        c, o, e = p.column, p.operating, p.energy
        dt_1, dt_2 = [0.5, 1.0, 0.25, 2.0], [1.0, 1.5, 0.75]
        pieces = (
            (v = 1.1 * o.v_feed, P_1 = 1.03 * o.P_H, dt = dt_1, t_start = 0.0),
            (v = 0.8 * o.v_feed, P_1 = 1.01 * o.P_H, dt = dt_2, t_start = sum(dt_1)),
        )
        results = map(pieces) do piece
            n = length(piece.dt)
            Q = c.ε * pi * c.r_in^2 * piece.v
            # A device whose F/c_up and port pressure are not the Q and P of Eq. (67), as in M5.
            feed_device = synthetic_device(
                piece.dt;
                F = fill(Q * piece.P_1 / (c.R * c.T_feed), n), y_up = repeat([o.y_feed, 1 - o.y_feed], 1, n),
                T_up = fill(c.T_feed, n), c_up = fill(o.P_H / (c.R * c.T_feed), n),
                P_in = fill(o.P_H, n), P_out = fill(o.P_H, n),
            )
            record = synthetic_segment(
                :ads, piece.dt, feed_device;
                decision = nominal_decision(p), feed = FeedInput(o.y_feed, piece.v), P_1 = fill(piece.P_1, n),
                n_gas = fill(1.0, n), T_closed = c.T_feed, c_closed = 20.0, P_closed = o.P_H, piece.t_start,
            )
            P_face = ledger_printed_face_pressure(piece.P_1, piece.v, ncells, p)
            expected = metrics_compression_energy(Q, P_face, P_face / e.P_f, sum(piece.dt), e)
            (; ledger = segment_ledger(record, p, ncells), expected)
        end
        k = step_index(:ads)
        # rtol 1e-12 throughout (a): the closed form of Eq. (67) for a constant Q and P against
        # its sum over the ministeps, in another operation order; a few ulp.
        @test isapprox(results[1].ledger.E[k], results[1].expected; rtol = 1.0e-12)
        @test isapprox(results[2].ledger.E[k], results[2].expected; rtol = 1.0e-12)
        @test isapprox(combine(results[1].ledger, results[2].ledger).E[k], results[1].expected + results[2].expected; rtol = 1.0e-12)
    end

    @testset "(b) blowdown and evacuation with a chosen P_I [haghpanah2013, Eqs. (58), (59), (68), (69); E5 (a), U8 (a)]" begin
        # The base case has P_H = P_atm, so D011 admits no P_I above P_atm there; the
        # Table 6 row at P_L = 0.1 bar has P_H above P_atm and admits both sides.
        base, pvsa = haghpanah2013_parameters(), haghpanah2013_parameters(table6_operating(1.0e4))
        dt = [0.05, 0.1, 0.2, 0.4, 0.75, 1.0, 1.0, 1.5, 2.0, 3.0]
        cases = (
            (name = "base case, P_I below P_atm", p = base, factor = 0.3, bd = :below, evac = :below),
            (name = "Table 6 row, P_I below P_atm", p = pvsa, factor = 0.3, bd = :crossing, evac = :below),
            (name = "Table 6 row, P_I above P_atm", p = pvsa, factor = 1.5, bd = :above, evac = :crossing),
        )
        @testset "$(case.name)" for case in cases
            p = case.p
            c, o, e = p.column, p.operating, p.energy
            P_I = case.factor * e.P_atm
            @test o.P_L < P_I < o.P_H
            @test P_I != o.P_I
            Q = c.ε * pi * c.r_in^2 * o.v_feed .* range(0.9, 0.3; length = length(dt))
            @testset "$step" for (step, P_start, P_end, branch) in
                ((:bd, o.P_H, P_I, case.bd), (:evac, P_I, o.P_L, case.evac))
                record = ledger_ramp_segment(step, dt, Q, P_start, P_end, P_I, p)
                P = ramp_pressure.(P_start, P_end, o.λ, cumsum(dt))
                below = P .< e.P_atm
                E = segment_ledger(record, p, ncells).E[step_index(step)]
                if branch == :above
                    @test !any(below)
                    @test E == 0
                else
                    @test (branch == :below ? all(below) : any(below) && !all(below))
                    # rtol 1e-12: the terms of Eqs. (68), (69) below P_atm, each with its
                    # prefactor, against their sum with one prefactor; a few ulp.
                    @test isapprox(E, ledger_vacuum_energy(Q, P, dt, e); rtol = 1.0e-12)
                end
            end
        end
    end

    @testset "(c) pressurisation above the feed pressure [haghpanah2013, Eq. (66); U8 (a)]" begin
        p = haghpanah2013_parameters()
        c, o, e = p.column, p.operating, p.energy
        dt = [0.5, 1.0, 0.25, 2.0, 1.25]
        n = length(dt)
        Q = c.ε * pi * c.r_in^2 * 0.8 * o.v_feed
        above, below = 1.5 * e.P_f, 0.6 * e.P_f
        # The outlet port lies 0.1 P_f below the inlet, so only the boundary-side port gives
        # the expected value; the varying c_up makes F vary while F/c_up stays Q.
        c_up = collect(range(30.0, 40.0; length = n))
        E_of = (P_in::AbstractVector{<:Real}) -> begin
            device = synthetic_device(
                dt;
                F = Q .* c_up, y_up = repeat([o.y_feed, 1 - o.y_feed], 1, n), T_up = fill(c.T_feed, n), c_up,
                P_in, P_out = P_in .- 0.1 * e.P_f,
            )
            record = synthetic_segment(
                :press, dt, device;
                decision = nominal_decision(p), feed = nominal_feed(p), P_1 = fill(o.P_H, n), n_gas = fill(1.0, n),
                T_closed = c.T_feed, c_closed = 20.0, P_closed = o.P_H,
            )
            segment_ledger(record, p, ncells).E[step_index(:press)]
        end
        # rtol 1e-12 throughout (c): the closed form of Eq. (66) for a constant Q and P against
        # its sum over the ministeps, with Q recovered as F/c_up; a few ulp.
        # As printed above P_f, over the whole record.
        @test isapprox(E_of(fill(above, n)), metrics_compression_energy(Q, above, above / e.P_f, sum(dt), e); rtol = 1.0e-12)
        # Pointwise zero branch (U8 (a)): only the third and fifth ministeps lie above P_f; the
        # one at P_f adds nothing.
        crossing = [below, e.P_f, above, below, above]
        @test isapprox(E_of(crossing), metrics_compression_energy(Q, above, above / e.P_f, dt[3] + dt[5], e); rtol = 1.0e-12)
        # At and below P_f throughout: zero.
        @test E_of([below, e.P_f, below, e.P_f, below]) == 0
    end
end

@testset "beta1: beta from stream totals: hand-built ledger [formal statement, Prediction model; plan question 27]" begin
    p = haghpanah2013_parameters()
    # Test inputs (CO2, N2), mol: n_fed = 0.25 + 0.75 = 1, n_evac = 0.5, n_raff = 0.25 and
    # n_bd = 0.125 of CO2, so beta = (1 - 0.5 - 0.25 - 0.125) / 1 = 0.125. Dyadic values:
    # every difference and the quotient are exact in binary floating point, so tolerance 0.
    moles = (
        (FEED_DEVICE, :press, (0.25, 0.5)), (FEED_DEVICE, :ads, (0.75, 2.0)), (PRODUCT_DEVICE, :ads, (0.25, 2.25)),
        (PRODUCT_DEVICE, :bd, (0.125, 0.125)), (EXTRACT_DEVICE, :evac, (0.5, 0.0625)),
    )
    n = zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS))
    for (device, step, (n_CO2, n_N2)) in moles
        n[1, device_index(device), step_index(step)] = n_CO2
        n[2, device_index(device), step_index(step)] = n_N2
    end
    # Test inputs: step energies (J) and durations (s), positive so that E_T and productivity are defined.
    outcome = cycle_outcome(Ledger(n, [0.0, 1.0e3, 2.0e3, 4.0e3], [15.0, 30.0, 30.0, 40.0]), p)
    @test outcome.n_fed === 1.0
    @test outcome.beta === 0.125
end

@testset "beta4: cycle_outcome is type-stable with its beta field, on the nominal fixture cycle [julia-code rules, Style: @inferred]" begin
    (; p, model, records) = plant_fixtures()
    ledger = combine([segment_ledger(model, record) for record in records])
    outcome = @inferred cycle_outcome(ledger, p)
    @test outcome.beta isa Float64
end
