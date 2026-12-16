# Tests PI16-PI19 and PI39 of docs/plans/mpc-interface-and-training-data.md, Sec. 4 (with
# its amendments of 2026-12-09): the bed inventory (INV-1 of
# docs/derivations/plant-interface.md) against its closed form and against Mocca's, the
# per-cycle balance residual (INV-5) within its bound (INV-6), the additivity of segment
# ledgers and of segment balance residuals, and the mean temperatures against their
# closed form; and, on each PI18 cycle, beta from the stream totals against its inventory
# form within B_k / n_fed (plan question 27). On the shared N = 10 fixtures of
# test/plant/fixtures.jl. Nothing is written.
using CO2CaptureAdsorptionModels
using Mocca: Mocca

@isdefined(plant_fixtures) || include("fixtures.jl")

"""
    inventory_synthetic_step(p::Haghpanah2013Parameters, step::Symbol, P_boundary::Real) -> NamedTuple

`(; parts, whole)` for PI19: `whole` is one synthetic segment record of `step` with nine
ministeps of dyadic lengths (s) from step-local time 0, and `parts` the same ministeps as
three consecutive segment records of three, two and four ministeps. The open device has
a positive flow (mol s⁻¹) and a CO2 fraction that change from ministep to ministep, the
feed temperature of `p` (K) and, on both ports and as first-cell pressure, a pressure
that rises from `P_boundary` (Pa) by 1/64 of it per ministep; its concentration is the
ideal-gas one with the spec's R (mol m⁻³). Decision and feed are the nominal ones of `p`.
Test inputs, not spec values.
"""
function inventory_synthetic_step(p::Haghpanah2013Parameters, step::Symbol, P_boundary::Real)
    dt = [2.0^-4, 2.0^-3, 2.0^-2, 2.0^-1, 1.0, 1.0, 2.0^-1, 2.0^-2, 2.0^-3]
    k = collect(1:length(dt))
    F = 0.01 .* (1 .+ k ./ 16)
    y_CO2 = (1 .+ k) ./ 32
    y_up = permutedims(hcat(y_CO2, 1 .- y_CO2))
    T = p.column.T_feed
    P = P_boundary .* (1 .+ k ./ 64)
    c_up = P ./ (p.column.R * T)
    segment = (ks::AbstractUnitRange{<:Integer}) -> synthetic_segment(
        step, dt[ks],
        synthetic_device(
            dt[ks]; F = F[ks], y_up = y_up[:, ks], T_up = fill(T, length(ks)), c_up = c_up[ks],
            P_in = P[ks], P_out = P[ks],
        );
        decision = nominal_decision(p), feed = nominal_feed(p), P_1 = P[ks], n_gas = ones(length(ks)),
        T_closed = T, c_closed = P_boundary / (p.column.R * T), P_closed = P_boundary,
        t_start = sum(dt[1:(first(ks) - 1)]),
    )
    return (; parts = [segment(1:3), segment(4:5), segment(6:9)], whole = segment(1:9))
end

"""
    inventory_beta_forms(model::CycleModel, records::AbstractVector{<:SegmentRecord}, start::PlantState, stop::PlantState) -> NamedTuple

`(; stream, inventory, B_k, O, bound)` for the cycle the segment records `records`
cover from the state `start` to the state `stop`: beta from the stream totals
(`cycle_outcome`, 1); its inventory form, the CO2 of `stop` minus that of `start` (gas
plus adsorbed, `bed_inventory`; INV-1, INV-4) over n_fed (1); B_k, the `balance_bound` at
the model's nonlinear tolerance (INV-6, mol); O, the signed CO2 of the device-step pairs
the stream totals leave out (feed in bd and evac, less product in press and evac and
extract in press, ads and bd; mol), so that beta - inventory = (r_CO2 - O) / n_fed by
INV-5; and the bound (B_k + B_fp + |O|) / n_fed (1), with B_fp = `PLANT_B_FP`.
"""
function inventory_beta_forms(
        model::CycleModel, records::AbstractVector{<:SegmentRecord}, start::PlantState, stop::PlantState,
    )
    outcome = cycle_outcome(combine([segment_ledger(model, record) for record in records]), model.p)
    first_inventory, last_inventory = bed_inventory(model, start), bed_inventory(model, stop)
    dN_bed = (last_inventory.gas[1] + last_inventory.adsorbed[1]) - (first_inventory.gas[1] + first_inventory.adsorbed[1])
    B_k = balance_bound(records, model.numerics.nonlinear_tolerance)
    ledger = combine([segment_ledger(model, record) for record in records])
    co2 = (device::Symbol, step::Symbol) -> ledger_moles(ledger, device, step)[1]
    O = co2(FEED_DEVICE, :bd) + co2(FEED_DEVICE, :evac) -
        co2(PRODUCT_DEVICE, :press) - co2(PRODUCT_DEVICE, :evac) -
        co2(EXTRACT_DEVICE, :press) - co2(EXTRACT_DEVICE, :ads) - co2(EXTRACT_DEVICE, :bd)
    return (;
        stream = outcome.beta, inventory = dN_bed / outcome.n_fed, B_k, O,
        bound = (B_k + PLANT_B_FP + abs(O)) / outcome.n_fed,
    )
end

"""
    inventory_beta_checks(model::CycleModel, records::AbstractVector{<:SegmentRecord}, start::PlantState, stop::PlantState) -> Nothing

The beta assertions on one cycle (`inventory_beta_forms`): the stream and inventory forms
differ by (r_CO2 - O) / n_fed (INV-5), so by at most (B_k + B_fp + |O|) / n_fed (INV-6):
a closed device's flow is a primary converged to the nonlinear tolerance, not exactly
zero, so O is kept. Margin decided by the user on 2026-12-16 (omega derivation, OD-4).
"""
function inventory_beta_checks(
        model::CycleModel, records::AbstractVector{<:SegmentRecord}, start::PlantState, stop::PlantState,
    )
    @testset "beta2: beta from stream totals against its inventory form within (B_k + B_fp + |O_k|) / n_fed [formal statement, Prediction model; plant-interface derivation, INV-1, INV-4 to INV-6; omega derivation, OD-4]" begin
        forms = inventory_beta_forms(model, records, start, stop)
        @test forms.B_k > 0
        @test abs(forms.stream - forms.inventory) <= forms.bound
    end
    return nothing
end

@testset "PI16: bed inventory of a uniform state against its closed form [plant-interface derivation, INV-1; X2a derivation Sec. 4.1; haghpanah2013, Eq. (A.2); E1 (a); D005]" begin
    (; p, model) = plant_fixtures()
    c = p.column
    N = PLANT_NUMERICS.ncells
    R_M = fixture_gas_constant(model.process, p.operating.P_H, c.T_feed)
    # Test inputs: one uniform state, in Pa, 1, mol per m³ of adsorbent and K.
    P, y, q, T, T_w = 5.0e4, (0.25, 0.75), (1500.0, 250.0), 320.0, 300.0
    bed = uniform_bed(N; P, y_CO2 = y[1], q, T, T_w)
    dV = pi * c.r_in^2 * c.L / N
    gas = ntuple(i -> dV * N * c.ε * y[i] * P / (R_M * T), 2)
    adsorbed = ntuple(i -> dV * N * (1 - c.ε) * q[i], 2)
    # The plan's "round-off" (Sec. 4, amendment of 2026-12-09): an N-term sum of equal positive terms; Mocca's cell volume differs from ε A L / N by an ulp.
    rtol = 2 * N * eps()
    @testset "$name" for (name, inventory) in (
            ("cell volumes eps dV and (1 - eps) dV passed in", bed_inventory(bed, fill(c.ε * dV, N), fill((1 - c.ε) * dV, N), R_M)),
            ("through the model, with Mocca's volumes", bed_inventory(model, PlantState(bed))),
        )
        @testset "$component" for (i, component) in enumerate(("CO2", "N2"))
            @test isapprox(inventory.gas[i], gas[i]; rtol = rtol)
            @test isapprox(inventory.adsorbed[i], adsorbed[i]; rtol = rtol)
        end
    end

    # The stored N2 fraction, not one minus the CO2 fraction (INV-1; PA5): fractions that
    # deliberately do not sum to 1, which bed_inventory does not check.
    y_stored = (0.25, 0.5)
    unsummed = BedState(fill(P, N), repeat(collect(y_stored), 1, N), repeat(collect(q), 1, N), fill(T, N), fill(T_w, N))
    inventory = bed_inventory(unsummed, fill(c.ε * dV, N), fill((1 - c.ε) * dV, N), R_M)
    @test isapprox(inventory.gas[2], dV * N * c.ε * y_stored[2] * P / (R_M * T); rtol = rtol)
end

@testset "PI17: gas plus adsorbed inventory against Mocca.component_inventory on the states of the fixture cycle [plant-interface derivation, INV-1, PA1; independent implementation; D005]" begin
    (; model, steps) = plant_fixtures()
    bed, parameters = model.process.flowsheet[BED], model.process.parameters[BED]
    # Same states, independent summation: rounding only (as C5).
    rtol = 1.0e-12
    @testset "$step" for (step, raw) in zip(CYCLE_STEPS, steps)
        @test !isempty(raw.states)
        own = [bed_inventory(model, get_state(model, state)) for state in raw.states]
        mocca = [Mocca.component_inventory(bed, state[BED], parameters) for state in raw.states]
        @test all(inventory -> length(inventory) == 2, mocca)
        @testset "$component" for (i, component) in enumerate(("CO2", "N2"))
            @test all(isapprox.([inventory.gas[i] + inventory.adsorbed[i] for inventory in own], getindex.(mocca, i); rtol))
        end
    end
end

@testset "PI18: per-cycle CO2 and N2 balance closure with bed_inventory [plant-interface derivation, INV-5, INV-6; conservation; C1]" begin
    (; p, decision, feed, model, steps, records, states) = plant_fixtures()
    o = p.operating
    cycle_start, cycle_end = CyclePosition(1, :press, 0.0), CyclePosition(2, :press, 0.0)

    @testset "nominal cycle" begin
        balance = plant_balance(model, collect(records), states[1], states[end])
        @test abs(balance.residual[1]) <= balance.bound
        @test abs(balance.residual[2]) <= balance.bound
        inventory_beta_checks(model, collect(records), states[1], states[end])
    end

    @testset "balance_bound against the bound of C1 on the nominal cycle [fixtures_invariants.jl, fixture_balance_bound]" begin
        cycle = cycle_steps(steps)
        R_M = fixture_gas_constant(model.process, o.P_H, p.column.T_feed)
        # The same positive terms, one per ministep, summed in another order: n eps for n ministeps.
        rtol = length(cycle.timesteps) * eps()
        # 1e-6 is Mocca's default nonlinear tolerance, the factor fixture_balance_bound carries.
        @test isapprox(balance_bound(collect(records), 1.0e-6), fixture_balance_bound(model.process, cycle, R_M); rtol = rtol)
        # The bound scales with the tolerance passed in (INV-6: the run's τ, not a literal);
        # doubling is exact in binary floating point.
        @test balance_bound(collect(records), 2.0e-6) == 2 * balance_bound(collect(records), 1.0e-6)
    end

    @testset "run-time decisions: shorter t_ads and lower P_I than nominal" begin
        own = plant_model()
        start = initial_plant_state(own)
        # Test inputs inside plant_bounds: three quarters of the nominal t_ads, P_I midway between P_L and its nominal value.
        changed = CycleDecision(3 * o.t_ads / 4, (o.P_L + o.P_I) / 2)
        stop, position, cycle_records = advance_to(own, start, cycle_start, cycle_end, changed, feed)
        @test position == cycle_end
        balance = plant_balance(own, cycle_records, start, stop)
        @test abs(balance.residual[1]) <= balance.bound
        @test abs(balance.residual[2]) <= balance.bound
        inventory_beta_checks(own, cycle_records, start, stop)
    end

    @testset "feed that changes between segments" begin
        own = plant_model()
        start = initial_plant_state(own)
        # Test inputs: ±10 % on the feed's CO2 fraction and velocity, each held over one segment.
        rich_slow = FeedInput(1.1 * o.y_feed, 0.9 * o.v_feed)
        lean_fast = FeedInput(0.9 * o.y_feed, 1.1 * o.v_feed)
        # A whole number of seconds, so that the two break times in the adsorption are exact.
        hold = floor(o.t_ads / 4)
        state, position, press_records = advance_to(own, start, cycle_start, CyclePosition(1, :ads, 0.0), decision, rich_slow)
        state, position, first_hold = advance(own, state, position, hold, decision, lean_fast)
        state, position, second_hold = advance(own, state, position, hold, decision, rich_slow)
        stop, position, rest_records = advance_to(own, state, position, cycle_end, decision, feed)
        @test position == cycle_end
        cycle_records = vcat(press_records, [first_hold], [second_hold], rest_records)
        balance = plant_balance(own, cycle_records, start, stop)
        @test abs(balance.residual[1]) <= balance.bound
        @test abs(balance.residual[2]) <= balance.bound
        inventory_beta_checks(own, cycle_records, start, stop)
    end
end

@testset "PI19: segment ledgers and inventory differences are additive [plan Sec. 2.6; plant-interface derivation, INV-3, PA5; haghpanah2013, Eqs. (62)-(64), (66)-(69)]" begin
    (; p, model, states) = plant_fixtures()
    N = PLANT_NUMERICS.ncells

    @testset "segment ledgers combined against one pass over the concatenated records" begin
        e = p.energy
        # Test inputs: pressures on the side of P_f and P_atm where every energy term counts with one sign.
        synthetic = map(
            (step, P_boundary) -> inventory_synthetic_step(p, step, P_boundary),
            CYCLE_STEPS, (2 * e.P_f, 2 * e.P_f, e.P_atm / 2, e.P_atm / 4),
        )
        combined = combine([segment_ledger(part, p, N) for step in synthetic for part in step.parts])
        @testset "$step" for (step, (; parts, whole)) in zip(CYCLE_STEPS, synthetic)
            one_pass = segment_ledger(whole, p, N)
            s = step_index(step)
            # The same n same-signed terms, one per ministep, summed in another order: n eps.
            rtol = length(whole.dt) * eps()
            @testset "moles through $device" for device in PLANT_DEVICES
                joined = concatenate([device_record(part, device) for part in parts])
                @test length(joined.Δt) == length(whole.dt)
                @test all(isapprox.(ledger_moles(combined, device, step), component_moles(joined); rtol))
            end
            @test any(!iszero, combined.n[:, :, s])
            @test !iszero(one_pass.E[s])
            @test isapprox(combined.E[s], one_pass.E[s]; rtol = rtol)
            @test isapprox(combined.duration[s], sum(whole.dt); rtol = rtol)
        end
    end

    @testset "inventory unchanged by the restart round trip: $name" for (name, carried) in (
            ("devices carried", identity), ("devices rebuilt from the bed", state -> PlantState(state.bed)),
        )
        @testset "state $k" for (k, state) in enumerate(states)
            restarted = get_state(model, set_state(model, carried(state)))
            # Exact: the restart copies the stored primaries (PA5), and the inventory reads nothing else.
            @test bed_inventory(model, restarted) === bed_inventory(model, state)
        end
    end

    @testset "segment balance residuals sum to the residual of the combined ledger [plan Sec. 4, amendment of 2026-12-09; plant-interface derivation, INV-5]" begin
        (; records) = plant_fixtures()
        ledgers = [segment_ledger(model, record) for record in records]
        inventories = [bed_inventory(model, state) for state in states]
        @test length(ledgers) == length(CYCLE_STEPS)
        @test length(inventories) == length(ledgers) + 1
        per_segment = [balance_residual(ledgers[k], inventories[k], inventories[k + 1]) for k in eachindex(ledgers)]
        whole = balance_residual(combine(ledgers), inventories[1], inventories[end])
        largest = ntuple(2) do i
            moved = maximum(ledger -> maximum(abs, ledger.n[i, :, :]), ledgers)
            held = maximum(inventory -> max(abs(inventory.gas[i]), abs(inventory.adsorbed[i])), inventories)
            max(moved, held)
        end
        # Each side adds at most 16 terms per segment (12 ledger entries, 4 inventories), each addition rounded once: n eps of the largest magnitude entering the sums.
        n = 2 * 16 * length(ledgers)
        atol = n .* eps() .* largest
        @testset "$component" for (i, component) in enumerate(("CO2", "N2"))
            @test isapprox(foldl(+, getindex.(per_segment, i)), whole[i]; atol = atol[i], rtol = 0)
        end
        # A segment counted twice shifts the combined residual by that segment's net amount, feed minus product minus extract (INV-5; device order of PLANT_DEVICES), so it must exceed the tolerance of both sides for a component.
        @testset "net amount of $step above twice the tolerance" for (step, ledger) in zip(CYCLE_STEPS, ledgers)
            shift = ntuple(i -> sum(ledger.n[i, 1, :]) - sum(ledger.n[i, 2, :]) - sum(ledger.n[i, 3, :]), 2)
            @test any(i -> abs(shift[i]) > 2 * atol[i], 1:2)
        end
    end
end

@testset "PI39: mean bed and wall temperatures of a uniform, a linear and a quadratic profile against their closed form [plan Sec. 2.6; plan Sec. 4, amendment of 2026-12-09; plant-interface derivation, PA1; arithmetic mean]" begin
    N = PLANT_NUMERICS.ncells
    # Test inputs, in Pa, 1, mol per m³ of adsorbent and K.
    P, y_CO2, q = 5.0e4, 0.25, (1500.0, 250.0)
    # The plan's "round-off": an N-term sum of positive terms and one division, each rounded once; the cell values of the linear and quadratic profiles add at most an ulp each, inside the same N eps.
    rtol = N * eps()

    @testset "uniform profile: the mean is the cell value" begin
        T, T_w = 320.0, 300.0
        means = mean_temperatures(uniform_bed(N; P, y_CO2, q, T, T_w))
        @test isapprox(means.bed, T; rtol = rtol)
        @test isapprox(means.wall, T_w; rtol = rtol)
    end

    @testset "linear profile at the cell centres: the mean is the mean of the two end values" begin
        # T(z) linear from T_0 at z = 0 to T_L at z = L, read at z_j = (j - 1/2) L / N; the wall falls where the bed rises.
        T_0, T_L, T_w0, T_wL = 300.0, 340.0, 310.0, 295.0
        xi = ((1:N) .- 1 / 2) ./ N
        uniform = uniform_bed(N; P, y_CO2, q, T = T_0, T_w = T_w0)
        bed = BedState(uniform.P, uniform.y, uniform.q, T_0 .+ (T_L - T_0) .* xi, T_w0 .+ (T_wL - T_w0) .* xi)
        means = mean_temperatures(bed)
        @test isapprox(means.bed, (T_0 + T_L) / 2; rtol = rtol)
        @test isapprox(means.wall, (T_w0 + T_wL) / 2; rtol = rtol)
    end

    @testset "quadratic profile at the cell centres: the mean is the end value plus (4N² - 1) / (12N²) of the rise" begin
        # T_j = T_0 + (T_L - T_0) ξ_j² with ξ_j = (j - 1/2) / N; Σ_j (2j - 1)² = N (4N² - 1) / 3, so the mean of ξ_j² is (4N² - 1) / (12N²). The mean of the two end cells, which passes the linear profile, fails here.
        T_0, T_L, T_w0, T_wL = 300.0, 340.0, 310.0, 295.0
        xi = ((1:N) .- 1 / 2) ./ N
        uniform = uniform_bed(N; P, y_CO2, q, T = T_0, T_w = T_w0)
        bed = BedState(uniform.P, uniform.y, uniform.q, T_0 .+ (T_L - T_0) .* xi .^ 2, T_w0 .+ (T_wL - T_w0) .* xi .^ 2)
        means = mean_temperatures(bed)
        weight = (4 * N^2 - 1) / (12 * N^2)
        @test isapprox(means.bed, T_0 + (T_L - T_0) * weight; rtol = rtol)
        @test isapprox(means.wall, T_w0 + (T_wL - T_w0) * weight; rtol = rtol)
    end
end
