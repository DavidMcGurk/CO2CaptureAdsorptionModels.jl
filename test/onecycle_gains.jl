# Tests OG3-OG19 of the one-cycle gain comparison (item 5 (E) of the official runs; the
# one-cycle plan, approved 2026-12-26 with its re-check at d55d5ad, recorded as the item 5
# (E) amendment of docs/plans/mpc-official-runs.md Sec. 3.5): experiments/onecycle_gains.jl
# with its smoke config, on the fixture of test/onecycle_gains_helpers.jl (an N = 10
# Newton-start source run of experiments/mpc_training.jl found through a batch.toml, a
# throwaway repository with a deviations-style record, a fabricated layout report), and its
# kept config. Every run writes under mktempdir(); nothing reads results/ and nothing in the
# repository changes. Expected values come from the plan's rules, from the source run's own
# files, from the package's functions called here on the source's saved state (the five
# plant cycles run directly, `og_direct`) and from controller_model_report.jl's gain rules,
# never from the output under test itself.
#
# Interfaces these tests fix, where the plan names none:
# - `main(config_path; root = results_root(), repository = package_root(), runs_root = root)`:
#   the run directory is made under `root`; the source batch, its run and the layout report
#   are read from `runs_root`; tracked files (`[source] departures_from`, docs/deviations.md)
#   from `repository`, which also gives the provenance (`start_run`).
# - Globals of the script: `REPORT` (controller_model_report.jl included), `CLOSED_LOOP`
#   (closed_loop.jl included); `common_taus(timing::DecisionTiming, decisions, bounds,
#   recording, t_press) -> Vector{Float64}`, the sorted τ (s) common to the decisions by the
#   decision-time rule; `layout_bound(deviations, runs_root, record, machine) -> (; report_id,
#   max_abs_diff_Pu, max_abs_diff_Re)`; `layout_check(newton, outcome, bound)`, C4's rows
#   `(; item, value, bound, status)` for item "Pu" and "Re", value |outcome.Pu - newton.purity|
#   (and Re against recovery), status "pass" or "flagged".
# - Decision labels `OG_DECISIONS`; the columns each CSV output holds at least, `OG_COLUMNS`.
#   Floating-point fields are written with `string`, so that they parse back bit for bit;
#   `boundary_s` is empty when a prediction has no boundary; `segment_ends` holds the
#   positions the segments returned, `<step>:<elapsed_s>` joined by `;`; `plan_statuses` the
#   status of each plan record joined by `;`; booleans are `true`/`false`.
# - checks.csv: C1 and C2 one row per common τ with status "pass"; C5 one row per level,
#   common τ and item: "gas_CO2_relative_gap" and "adsorbed_CO2_relative_gap",
#   |N_mapped - N_plant| / |N_plant| of `bed_inventory` (mol), and
#   "mole_fraction_sum_deviation", max_j |y_1j + y_2j - 1| of the plant state, status
#   "recorded".
# - gains.csv: `kind` "one_cycle" on every row; the plant's rows have `model` "plant", an
#   empty `tau_s` and `comparison`; each level's rows have `model` the level label.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(og_fixture) || include("onecycle_gains_helpers.jl")

@testset "OG3: gain_estimates on dyadic closed forms: a linear output gives c = f = b = its slope and resolution 0, a quadratic one c = its slope and resolution |k| h [one-cycle plan Sec. 2.5; algebra of central and one-sided differences]" begin
    gain_estimates = og_report(:gain_estimates)
    # Dyadic inputs: every value and intermediate below is exact in Float64.
    a, b, k, h = 1.0, 0.25, 0.125, 2.0
    u = (-h, 0.0, h)
    linear = Base.invokelatest(gain_estimates, (a + b * x for x in u)..., h)
    @test linear.central == b
    @test linear.forward == b
    @test linear.backward == b
    @test linear.resolution == 0
    quadratic = Base.invokelatest(gain_estimates, (a + b * x + k * x^2 for x in u)..., h)
    @test quadratic.central == b
    @test quadratic.resolution == abs(k) * h
end

@testset "OG4: the common τ set of the kept source by the decision-time rule is {-20, 0, 20, 30, 31.5, 40, 50} s, and the script's common_taus gives it from the timing alone [one-cycle plan Sec. 2.3; mpc-interface plan Sec. 2.4 rules 1-3; next_decision_time]" begin
    launch = TOML.parsefile(OG_LAUNCH_R1)
    settings = call_sandbox(og_training(), :mpc_training_settings, launch)
    p = settings.p
    h_t = Float64(launch["excitation"]["amplitude_t_ads"][1])
    h_P = Float64(launch["excitation"]["amplitude_P_I"][1])
    rule = og_rule_common(launch, p, h_t)
    @test rule == Set([-20.0, 0.0, 20.0, 30.0, 31.5, 40.0, 50.0])
    d0 = nominal_decision(p)
    decisions = [
        d0, CycleDecision(d0.t_ads - h_t, d0.P_I), CycleDecision(d0.t_ads + h_t, d0.P_I),
        CycleDecision(d0.t_ads, d0.P_I - h_P), CycleDecision(d0.t_ads, d0.P_I + h_P),
    ]
    common = call_sandbox(og_sandbox(), :common_taus, settings.timing, decisions, settings.bounds, settings.recording, p.operating.t_press)
    @test issorted(common)
    @test allunique(common)
    @test Set(common) == rule
end

@testset "OG5: C1 on the smoke run: at the common points the five cycles' states, positions, head ledgers and feeds are identical; at a later point that is not common (ads_end for t_ads, bd_end for P_I) the states differ [one-cycle plan Sec. 2.2, C1; predict_cycle docstring; run_cycle segment rule]" begin
    run = og_smoke_run()
    source = og_source()
    expected = og_rule_common(source.config, source.p, source.h_t)
    rows = og_rows(joinpath(run.directory, "points.csv"))
    for label in OG_DECISIONS
        @test Set(parse(Float64, r["tau_s"]) for r in rows if r["decision"] == label && r["common"] == "true") == expected
    end
    # Precondition: a cycle has an admissible point that is not common, so the flag is not
    # merely "admissible".
    @test any(r -> r["admissible"] == "true" && r["common"] == "false", rows)
    # Plan Sec. 2.3: the common set is also the τ admissible in every cycle's own records.
    @test intersect([Set(parse(Float64, r["tau_s"]) for r in rows if r["decision"] == label && r["admissible"] == "true") for label in OG_DECISIONS]...) == expected
    checks = og_rows(joinpath(run.directory, "checks.csv"))
    c1 = filter(r -> r["check"] == "C1", checks)
    @test Set(parse(Float64, r["tau_s"]) for r in c1) == expected
    @test !isempty(c1) && all(r -> r["status"] == "pass", c1)
    for tau in expected
        group = [only(r for r in rows if r["decision"] == label && r["common"] == "true" && parse(Float64, r["tau_s"]) == tau) for label in OG_DECISIONS]
        reference = first(group)
        # Every written column but the decision label and the boundary (which depends on the
        # decision's t_ads): position, inventory, temperatures, held feed, head ledger.
        @test all(r -> og_without(r, ("decision", "boundary_s")) == og_without(reference, ("decision", "boundary_s")), group)
        states = og_point_state.(group)
        @test all(x -> og_identical(x, first(states)), states)
    end
    later = Dict("t_ads_minus" => "ads_end", "t_ads_plus" => "ads_end", "P_I_minus" => "bd_end", "P_I_plus" => "bd_end")
    nominal = only(r for r in rows if r["decision"] == "nominal" && r["label"] == "ads_end")
    nominal_bd = only(r for r in rows if r["decision"] == "nominal" && r["label"] == "bd_end")
    # C1's comparators of the script, which run_cycle's states and ledgers have no `==` for
    # (re-check at d55d5ad, item 5): true on identical inputs, false on these differing ones.
    identical_states, identical_ledgers = sandbox_global(og_sandbox(), :identical_states), sandbox_global(og_sandbox(), :identical_ledgers)
    for (label, point) in later
        row = only(r for r in rows if r["decision"] == label && r["label"] == point)
        reference = point == "ads_end" ? nominal : nominal_bd
        @test row["common"] == "false"
        @test !og_identical(og_point_state(row), og_point_state(reference))
        @test !Base.invokelatest(identical_states, og_point_state(row), og_point_state(reference))
        @test Base.invokelatest(identical_states, og_point_state(reference), deepcopy(og_point_state(reference)))
    end
    # A state and a ledger that differ only in the sign of one zero.
    state = deepcopy(og_point_state(nominal))
    positive, negative = deepcopy(state), deepcopy(state)
    positive.bed.P[1], negative.bed.P[1] = 0.0, -0.0
    @test !Base.invokelatest(identical_states, positive, negative)
    head = og_ledger(nominal)
    @test Base.invokelatest(identical_ledgers, head, og_ledger(nominal))
    @test !Base.invokelatest(identical_ledgers, head, og_ledger(only(r for r in rows if r["decision"] == "nominal" && r["label"] == "cycle_start")))
    zero_n, signed_n = zero(head.n), zero(head.n)
    signed_n[1] = -0.0
    @test !Base.invokelatest(identical_ledgers, Ledger(zero_n, head.E, head.duration), Ledger(signed_n, head.E, head.duration))
end

@testset "OG6: C2 on the smoke run: the self-prediction from the nominal cycle's state at each common τ gives the plant's Pu, Re and beta bit for bit [one-cycle plan C2; predict_cycle docstring; PI30, PI31]" begin
    run = og_smoke_run()
    source = og_source()
    expected = og_rule_common(source.config, source.p, source.h_t)
    outcome = cycle_outcome(og_direct()["nominal"].record.ledger, source.p)
    plant = only(r for r in og_rows(joinpath(run.directory, "plant_cycles.csv")) if r["decision"] == "nominal")
    @test (parse(Float64, plant["Pu"]), parse(Float64, plant["Re"]), parse(Float64, plant["beta"])) === (outcome.Pu, outcome.Re, outcome.beta)
    rows = og_rows(joinpath(run.directory, "self_check.csv"))
    @test length(rows) == length(expected)
    @test Set(parse(Float64, r["tau_s"]) for r in rows) == expected
    for row in rows
        @test parse(Float64, row["Pu"]) === outcome.Pu
        @test parse(Float64, row["Re"]) === outcome.Re
        @test parse(Float64, row["beta"]) === outcome.beta
    end
    c2 = filter(r -> r["check"] == "C2", og_rows(joinpath(run.directory, "checks.csv")))
    @test Set(parse(Float64, r["tau_s"]) for r in c2) == expected
    @test !isempty(c2) && all(r -> r["status"] == "pass", c2)
    # The boundaries C2 used: the test's own nominal cycle's adsorption segment ends after
    # the point, strictly inside (elapsed, t_ads), elapsed 0 from pressurisation.
    record = og_direct()["nominal"].record
    points = Dict(parse(Float64, r["tau_s"]) => r for r in og_rows(joinpath(run.directory, "points.csv")) if r["decision"] == "nominal" && r["common"] == "true")
    shift_mattered = false
    for row in rows
        point = points[parse(Float64, row["tau_s"])]
        elapsed = point["step"] == "ads" ? parse(Float64, point["elapsed_s"]) : 0.0
        ends = [s.t_end for s in record.segments if s.step === :ads && elapsed < s.t_end < record.decision.t_ads]
        @test (isempty(row["boundaries_s"]) ? Float64[] : parse.(Float64, split(row["boundaries_s"], ';'))) == ends
        if !shift_mattered && !isempty(ends)
            # The boundaries shifted by one segment (the first left out): another outcome.
            position = CyclePosition(1, Symbol(point["step"]), parse(Float64, point["elapsed_s"]))
            held = FeedInput(parse(Float64, point["y_feed"]), parse(Float64, point["v_feed_m_s"]))
            shifted = predict_cycle(source.model, og_point_state(point), position, og_ledger(point), source.d0, held; cycles = 1, boundaries = ends[2:end]).cycle.outcome
            shift_mattered = (shifted.Pu, shifted.Re, shifted.beta) !== (outcome.Pu, outcome.Re, outcome.beta)
        end
    end
    # Precondition: boundaries shifted by one segment change a self-prediction, so they cannot pass.
    @test shift_mattered
end

@testset "OG7: head ledger: zero at cycle_start; the head at the last common point combined with the later segments' segment_ledger in order equals the cycle's ledger bit for bit [one-cycle plan Sec. 2.4; write_cycle, run_segments!]" begin
    run = og_smoke_run()
    model = og_source().model
    rows = og_rows(joinpath(run.directory, "points.csv"))
    for label in OG_DECISIONS
        own = filter(r -> r["decision"] == label, rows)
        start = og_ledger(only(r for r in own if r["label"] == "cycle_start"))
        @test all(iszero, start.n) && all(iszero, start.E) && all(iszero, start.duration)
        common = filter(r -> r["common"] == "true", own)
        last_common = common[argmax([parse(Float64, r["tau_s"]) for r in common])]
        (; record, returned) = og_direct()[label]
        n = findlast(==(record.points[parse(Int, last_common["point"])].position), returned)
        # Precondition: segments follow the last common point.
        @test n !== nothing && n < length(record.segments)
        folded = foldl((a, s) -> combine(a, segment_ledger(model, s)), record.segments[(n + 1):end]; init = og_ledger(last_common))
        @test og_identical(folded, record.ledger)
    end
end

@testset "OG8: each controller prediction equals predict_cycle of the restricted state, the written position, head ledger and held feed, the decision, and boundaries filter(b -> b < t_ads, [τ + t_solve]) (none at the cycle start), recomputed here bit for bit [one-cycle plan Sec. 2.4; TD16 (c); predicted_outcome, plan in src/plant/controller.jl]" begin
    run = og_smoke_run()
    source = og_source()
    t_solve = source.config["timing"]["t_solve"]
    expected = og_rule_common(source.config, source.p, source.h_t)
    smoke = TOML.parsefile(run.fixture.config)
    points = Dict(parse(Float64, r["tau_s"]) => r for r in og_rows(joinpath(run.directory, "points.csv")) if r["decision"] == "nominal" && r["common"] == "true")
    predictions = og_rows(joinpath(run.directory, "predictions.csv"))
    @test Set(r["level"] for r in predictions) == Set(l["label"] for l in smoke["levels"])
    boundary_mattered = false
    for level in smoke["levels"]
        model = og_controller_model(level)
        rows = filter(r -> r["level"] == level["label"], predictions)
        @test length(rows) == length(expected) * length(OG_DECISIONS)
        @test Set((parse(Float64, r["tau_s"]), r["decision"]) for r in rows) == Set((tau, d) for tau in expected for d in OG_DECISIONS)
        for row in rows
            tau = parse(Float64, row["tau_s"])
            point = points[tau]
            decision = source.decisions[row["decision"]]
            boundaries = tau >= 0 ? filter(b -> b < decision.t_ads, [tau + t_solve]) : Float64[]
            position = CyclePosition(1, Symbol(point["step"]), parse(Float64, point["elapsed_s"]))
            held = FeedInput(parse(Float64, point["y_feed"]), parse(Float64, point["v_feed_m_s"]))
            state = restrict_state(model, og_point_state(point))
            outcome = predict_cycle(model, state, position, og_ledger(point), decision, held; cycles = 1, boundaries).cycle.outcome
            @test parse(Float64, row["Pu"]) === outcome.Pu
            @test parse(Float64, row["Re"]) === outcome.Re
            @test parse(Float64, row["beta"]) === outcome.beta
            @test isempty(boundaries) ? row["boundary_s"] == "" : parse(Float64, row["boundary_s"]) === only(boundaries)
            if !boundary_mattered && !isempty(boundaries)
                without = predict_cycle(model, state, position, og_ledger(point), decision, held; cycles = 1).cycle.outcome
                boundary_mattered = without.Re !== outcome.Re
            end
        end
    end
    # Precondition: leaving the boundary out changes a prediction, so omitting it cannot pass.
    @test boundary_mattered
end

@testset "OG9: each mapped state has the level's cell count, and the C5 values in checks.csv equal restrict_state and bed_inventory of the plant states, recomputed here bit for bit [W16; one-cycle plan C5; PI28]" begin
    run = og_smoke_run()
    source = og_source()
    expected = og_rule_common(source.config, source.p, source.h_t)
    smoke = TOML.parsefile(run.fixture.config)
    points = Dict(parse(Float64, r["tau_s"]) => r for r in og_rows(joinpath(run.directory, "points.csv")) if r["decision"] == "nominal" && r["common"] == "true")
    predictions = og_rows(joinpath(run.directory, "predictions.csv"))
    c5 = filter(r -> r["check"] == "C5", og_rows(joinpath(run.directory, "checks.csv")))
    for level in smoke["levels"]
        ncells = level["numerics"]["ncells"]
        # Precondition: the level's cells are not the plant's, so mapping with the plant's
        # count is seen.
        @test ncells != source.ncells
        @test all(r -> r["ncells"] == string(ncells), filter(r -> r["level"] == level["label"], predictions))
        model = og_controller_model(level)
        for tau in expected
            x = og_point_state(points[tau])
            mapped = restrict_state(model, x)
            @test length(mapped.bed.P) == ncells
            plant, coarse = bed_inventory(source.model, x), bed_inventory(model, mapped)
            values = Dict(
                "gas_CO2_relative_gap" => abs(coarse.gas[1] - plant.gas[1]) / abs(plant.gas[1]),
                "adsorbed_CO2_relative_gap" => abs(coarse.adsorbed[1] - plant.adsorbed[1]) / abs(plant.adsorbed[1]),
                "mole_fraction_sum_deviation" => maximum(j -> abs(x.bed.y[1, j] + x.bed.y[2, j] - 1), axes(x.bed.y, 2)),
            )
            for (item, value) in values
                row = only(r for r in c5 if r["level"] == level["label"] && parse(Float64, r["tau_s"]) == tau && r["item"] == item)
                @test parse(Float64, row["value"]) === value
                @test row["status"] == "recorded"
            end
        end
    end
end

@testset "OG10: gains.csv equals gain_estimates of the written outcomes, the plant's rows one per output and lever independent of τ, each level's comparison equal to sign_comparison against the plant [one-cycle plan Sec. 2.5; controller_model_report.jl]" begin
    run = og_smoke_run()
    source = og_source()
    expected = og_rule_common(source.config, source.p, source.h_t)
    smoke = TOML.parsefile(run.fixture.config)
    gain_estimates, sign_comparison = og_report(:gain_estimates), og_report(:sign_comparison)
    h = Dict("t_ads" => source.h_t, "P_I" => source.h_P)
    plant = Dict(r["decision"] => r for r in og_rows(joinpath(run.directory, "plant_cycles.csv")))
    predictions = og_rows(joinpath(run.directory, "predictions.csv"))
    gains = og_rows(joinpath(run.directory, "gains.csv"))
    @test all(r -> r["kind"] == "one_cycle", gains)
    @test length(gains) == length(OG_GAIN_OUTPUTS) * length(OG_LEVERS) * (1 + length(smoke["levels"]) * length(expected))
    check = function (row::AbstractDict, g::NamedTuple)
        @test parse(Float64, row["central"]) === g.central
        @test parse(Float64, row["forward"]) === g.forward
        @test parse(Float64, row["backward"]) === g.backward
        @test parse(Float64, row["resolution"]) === g.resolution
        @test row["resolved"] == string(g.resolved)
        return nothing
    end
    for output in OG_GAIN_OUTPUTS, lever in OG_LEVERS
        triple = [parse(Float64, plant[label][output]) for label in ("$(lever)_minus", "nominal", "$(lever)_plus")]
        g_plant = Base.invokelatest(gain_estimates, triple..., h[lever])
        row = only(r for r in gains if r["model"] == "plant" && r["output"] == output && r["lever"] == lever)
        @test row["tau_s"] == ""
        check(row, g_plant)
        plant_side = (; evaluated = all(isfinite, triple), g_plant.central, g_plant.resolved)
        for level in smoke["levels"], tau in expected
            value = label -> parse(
                Float64, only(
                    r[output] for r in predictions if r["level"] == level["label"] && r["decision"] == label && parse(Float64, r["tau_s"]) == tau
                ),
            )
            level_triple = [value(label) for label in ("$(lever)_minus", "nominal", "$(lever)_plus")]
            g = Base.invokelatest(gain_estimates, level_triple..., h[lever])
            row = only(
                r for r in gains if r["model"] == level["label"] && r["output"] == output && r["lever"] == lever && r["tau_s"] != "" &&
                    parse(Float64, r["tau_s"]) == tau
            )
            check(row, g)
            level_side = (; evaluated = all(isfinite, level_triple), g.central, g.resolved)
            @test row["comparison"] == Base.invokelatest(sign_comparison, level_side, plant_side)
        end
    end
end

@testset "OG19: reading.toml applies the reading rule to the smoke run: contradictions of Pu and Re counted per level at the decision points and recording times only, the cycle start and start of adsorption apart, no reading where the plant gain is unresolved, and the coarsest max_dt with none, labelled as reported [one-cycle plan Sec. 5; official-runs plan Sec. 3.5 amendment 2026-12-27; re-check at d55d5ad, item 1]" begin
    run = og_smoke_run()
    source = og_source()
    expected = og_rule_common(source.config, source.p, source.h_t)
    timing = source.config["timing"]
    recording = Float64.(source.config["recording"]["adsorption_times"])
    smoke = TOML.parsefile(run.fixture.config)
    gain_estimates, sign_comparison = og_report(:gain_estimates), og_report(:sign_comparison)
    h = Dict("t_ads" => source.h_t, "P_I" => source.h_P)
    reading = TOML.parsefile(joinpath(run.directory, "reading.toml"))
    # The common τ other than the cycle start and the start of adsorption are the decision
    # points (all at or after `start`) and the recording times.
    counted = Set(tau for tau in expected if tau >= timing["start"] || tau in recording)
    uncounted = setdiff(expected, counted)
    # Precondition: both blocks are present in the smoke run, so a wrong split is seen.
    @test !isempty(counted) && !isempty(uncounted)
    @test Set(reading["counted_tau_s"]) == counted && length(reading["counted_tau_s"]) == length(counted)
    @test Set(reading["uncounted_tau_s"]) == uncounted && length(reading["uncounted_tau_s"]) == length(uncounted)
    @test reading["label"] == "coarsest max_dt with no resolved Pu/Re contradiction (reported; January's max_dt already chosen, 1 s)"
    plant = Dict(r["decision"] => r for r in og_rows(joinpath(run.directory, "plant_cycles.csv")))
    predictions = og_rows(joinpath(run.directory, "predictions.csv"))
    triple = (rows::AbstractVector, output::AbstractString, lever::AbstractString) ->
    [parse(Float64, only(r[output] for r in rows if r["decision"] == label)) for label in ("$(lever)_minus", "nominal", "$(lever)_plus")]
    side = function (values::AbstractVector, lever::AbstractString)
        g = Base.invokelatest(gain_estimates, values..., h[lever])
        return (; evaluated = all(isfinite, values), g.central, g.resolved)
    end
    plant_sides = Dict((output, lever) => side(triple(collect(values(plant)), output, lever), lever) for output in ("Pu", "Re") for lever in OG_LEVERS)
    @test length(reading["pairs"]) == 2 * length(OG_LEVERS)
    for pair in reading["pairs"]
        plant_side = plant_sides[(pair["output"], pair["lever"])]
        resolved = plant_side.evaluated && plant_side.resolved
        @test pair["plant_resolved"] == resolved
        @test pair["reading"] == (resolved ? "read" : "no reading")
    end
    counts = Dict{String, Tuple{Int, Int}}()
    for level in smoke["levels"]
        rows = filter(r -> r["level"] == level["label"], predictions)
        tally = function (taus::AbstractSet)
            return count(
                Base.invokelatest(sign_comparison, side(triple(filter(r -> parse(Float64, r["tau_s"]) == tau, rows), output, lever), lever), plant_sides[(output, lever)]) == "contradiction"
                    for tau in taus for output in ("Pu", "Re") for lever in OG_LEVERS
            )
        end
        counts[level["label"]] = (tally(counted), tally(uncounted))
    end
    @test length(reading["levels"]) == length(smoke["levels"])
    for row in reading["levels"]
        level = only(l for l in smoke["levels"] if l["label"] == row["label"])
        @test row["max_dt_s"] === level["numerics"]["max_dt"]
        @test (row["counted_contradictions"], row["uncounted_contradictions"]) == counts[row["label"]]
    end
    qualifying = any(pair -> pair["plant_resolved"], reading["pairs"]) ? [l for l in smoke["levels"] if first(counts[l["label"]]) == 0] : []
    if isempty(qualifying)
        @test reading["coarsest_level"] == "none" && reading["coarsest_max_dt_s"] == "none"
    else
        coarsest = qualifying[argmax([l["numerics"]["max_dt"] for l in qualifying])]
        @test reading["coarsest_level"] == coarsest["label"]
        @test reading["coarsest_max_dt_s"] === coarsest["numerics"]["max_dt"]
    end
end

@testset "OG11: gp_inputs.csv: N_bed_CO2 = gas[1] + adsorbed[1] of bed_inventory, T_mean and T_w_mean from mean_temperatures, the previous decision nominal_decision(p), Pu_previous_newton the source's css_performance.csv cycle-0 purity, Pu_previous_interface the nominal cycle's Pu, y and v nominal_feed(p), and each decision's Pu, Re, beta [one-cycle plan Sec. 2.6; chosen.toml inputs; cycle_outcome; MPC_NEWTON_OUTPUTS]" begin
    run = og_smoke_run()
    source = og_source()
    direct = og_direct()
    expected = og_rule_common(source.config, source.p, source.h_t)
    performance = og_rows(joinpath(run.fixture.source, "css_performance.csv"))
    newton_purity = parse(Float64, only(r for r in performance if r["cycle"] == "0")["purity"])
    nominal_Pu = cycle_outcome(direct["nominal"].record.ledger, source.p).Pu
    previous, feed = nominal_decision(source.p), nominal_feed(source.p)
    # Precondition: a perturbed cycle's Pu differs from the nominal one's, so taking
    # Pu_previous from it is seen.
    @test any(label -> cycle_outcome(direct[label].record.ledger, source.p).Pu !== nominal_Pu, OG_DECISIONS[2:end])
    points = og_rows(joinpath(run.directory, "points.csv"))
    rows = og_rows(joinpath(run.directory, "gp_inputs.csv"))
    @test length(rows) == length(expected) * length(OG_DECISIONS)
    @test Set((parse(Float64, r["tau_s"]), r["decision"]) for r in rows) == Set((tau, d) for tau in expected for d in OG_DECISIONS)
    for row in rows
        point = only(r for r in points if r["decision"] == row["decision"] && r["common"] == "true" && r["tau_s"] == row["tau_s"])
        x = og_point_state(point)
        inventory, temperatures = bed_inventory(source.model, x), mean_temperatures(x.bed)
        outcome = cycle_outcome(direct[row["decision"]].record.ledger, source.p)
        decision = source.decisions[row["decision"]]
        for (column, value) in (
                ("N_bed_CO2_mol", inventory.gas[1] + inventory.adsorbed[1]), ("T_mean_K", temperatures.bed),
                ("T_w_mean_K", temperatures.wall), ("t_ads_previous_s", previous.t_ads), ("P_I_previous_Pa", previous.P_I),
                ("Pu_previous_newton", newton_purity), ("Pu_previous_interface", nominal_Pu), ("y_feed", feed.y_feed),
                ("v_feed_m_s", feed.v_feed), ("t_ads_s", decision.t_ads), ("P_I_Pa", decision.P_I), ("Pu", outcome.Pu),
                ("Re", outcome.Re), ("beta", outcome.beta),
            )
            @test parse(Float64, row[column]) === value
        end
    end
end

@testset "OG12: C4 on fabricated inputs: the report is the one mpc_training_report_* ID in the Evidence column of D004's row, the bound its pairs.csv layout row on the configured machine; a difference above it is flagged, not refused; zero or two cited IDs, or no such row, are refused [one-cycle plan Sec. 4, C4; re-check at d55d5ad, item 8]" begin
    layout_bound, layout_check = sandbox_global(og_sandbox(), :layout_bound), sandbox_global(og_sandbox(), :layout_check)
    machine = "mac"
    root = mktempdir()
    og_pairs(root, OG_REPORT_ID, machine)
    directory = mktempdir()
    # The decoy cited in D004's effect column and in other rows has no report: reading it fails.
    cited = og_deviations(
        joinpath(directory, "cited.md"); effect = "The pilot (report `$OG_DECOY_ID`) measured it",
        evidence = "tests B6; run: pilot report `$OG_REPORT_ID`; again `$OG_REPORT_ID`",
    )
    bound = Base.invokelatest(layout_bound, cited, root, "D004", machine)
    @test bound.report_id == OG_REPORT_ID
    @test bound.max_abs_diff_Pu === OG_PAIRS_VALUES.layout.Pu
    @test bound.max_abs_diff_Re === OG_PAIRS_VALUES.layout.Re
    none = og_deviations(joinpath(directory, "none.md"); effect = "report `$OG_REPORT_ID`", evidence = "tests B6, B7")
    two = og_deviations(joinpath(directory, "two.md"); effect = "none", evidence = "runs `$OG_REPORT_ID` and `$OG_DECOY_ID`")
    @test_throws ArgumentError Base.invokelatest(layout_bound, none, root, "D004", machine)
    @test_throws ArgumentError Base.invokelatest(layout_bound, two, root, "D004", machine)
    @test_throws ArgumentError Base.invokelatest(layout_bound, cited, root, "D004", "no_such_machine")
    # A pairs.csv without a column C4 reads is refused, naming the column.
    for column in ("kind", "max_abs_diff_Re")
        lacking = mktempdir()
        og_drop_column(og_pairs(lacking, OG_REPORT_ID, machine), column)
        refused = try
            Base.invokelatest(layout_bound, cited, lacking, "D004", machine)
        catch error
            error
        end
        @test refused isa ArgumentError && occursin(column, refused.msg)
    end
    # Dyadic differences: Pu's above its bound, Re's below.
    newton = (; purity = 0.5, recovery = 0.75)
    outcome = (; Pu = 0.5 + 2.0^-4, Re = 0.75 + 2.0^-6)
    rows = Base.invokelatest(layout_check, newton, outcome, bound)
    Pu, Re = only(r for r in rows if r.item == "Pu"), only(r for r in rows if r.item == "Re")
    @test (Pu.value, Pu.bound, Pu.status) === (2.0^-4, bound.max_abs_diff_Pu, "flagged")
    @test (Re.value, Re.bound, Re.status) === (2.0^-6, bound.max_abs_diff_Re, "pass")
end

@testset "OG13: kept config: dt1 is January's [controller.numerics] (phase B and W21c), dt2, dt4 and dt8 have min_dt 2^-8 s and first_dt 0.05 s, every level 30 cells and accepted by controller_numerics, departures_from the tracked nominal point [user decisions 2 and 3 of 2026-12-26; one-cycle plan Sec. 2.4, open questions 1, 2; harness plan Sec. 3]" begin
    kept = TOML.parsefile(OG_KEPT)
    levels = Dict(level["label"] => level for level in kept["levels"])
    @test length(kept["levels"]) == 4
    @test Set(keys(levels)) == Set(["dt1", "dt2", "dt4", "dt8"])
    phase_b = TOML.parsefile(OG_PHASE_B)["controller"]["numerics"]
    @test isequal(levels["dt1"]["numerics"], phase_b)
    @test isequal(levels["dt1"]["numerics"], TOML.parsefile(OG_W21C)["controller"]["numerics"])
    for (label, max_dt) in (("dt2", 0.5), ("dt4", 0.25), ("dt8", 0.125))
        numerics = levels[label]["numerics"]
        @test numerics["max_dt"] === max_dt
        @test numerics["min_dt"] === 2.0^-8
        @test numerics["first_dt"] === 0.05
        # Plan Sec. 2.4: T* and a fresh simulator at every level, as dt1.
        @test numerics["nonlinear_tolerance"] === phase_b["nonlinear_tolerance"]
        @test numerics["simulator"] == phase_b["simulator"]
    end
    @test all(level -> level["numerics"]["ncells"] === 30, kept["levels"])
    controller_numerics = og_closed_loop(:controller_numerics)
    for level in kept["levels"]
        @test Base.invokelatest(controller_numerics, level) isa NamedTuple
    end
    @test kept["source"]["departures_from"] == "tools/mpc_nominal_point.toml"
end

@testset "OG14: the smoke run finishes and writes every output, complete and finite, under its results root, and nothing in the repository changes [smoke conventions, TD16 (d)]" begin
    run = og_smoke_run()
    @test readdir(run.root) == [basename(run.directory)]
    for file in OG_OUTPUTS
        path = joinpath(run.directory, file)
        @test isfile(path)
        isfile(path) && @test endswith(read(path, String), "\n")
    end
    for (file, columns) in OG_COLUMNS
        path = joinpath(run.directory, file)
        table = smoke_csv_table(path)
        @test issubset(columns, table.header)
        @test !isempty(table.rows)
        @test all(row -> length(row) == length(table.header), table.rows)
        @test all(isfinite, smoke_csv_numbers(path))
    end
    @test haskey(TOML.parsefile(joinpath(run.directory, "provenance.toml")), "end_time")
    @test run.before == run.after
    @test run.fixture_before == run.fixture_after
end

@testset "OG15: the same smoke config in a second results root writes the same plant_cycles.csv, points.csv, predictions.csv, gains.csv and gp_inputs.csv, the timing columns left out [reproducibility, as TD16 (e)]" begin
    run = og_smoke_run()
    fixture = run.fixture
    again = og_main(fixture.config; root = mktempdir(), fixture.runs_root, fixture.repository)
    @test again != run.directory
    for file in OG_REPRODUCED
        first_run, second_run = joinpath(run.directory, file), joinpath(again, file)
        if isempty(intersect(smoke_csv_table(first_run).header, OG_TIMING_COLUMNS))
            @test read(second_run) == read(first_run)
        else
            @test og_comparable(second_run) == og_comparable(first_run)
        end
    end
end

@testset "OG16: refusals before a run directory is made, each naming the entry and value [smoke conventions, TD16 (i); one-cycle plan Secs. 2.1-2.4, 3]" begin
    fixture = og_fixture()
    source = og_source()
    levels = TOML.parsefile(fixture.config)["levels"]
    first_label = levels[1]["label"]
    edit_source_toml = (file::AbstractString, change::Function) -> og_copy_runs((run::AbstractString, batch::AbstractString) -> og_edit_toml(joinpath(run, file), change))
    edit_source = (change::Function) -> og_copy_runs((run::AbstractString, batch::AbstractString) -> change(run))
    departures = (table::AbstractDict) -> edit_source_toml("config.toml", c -> c["departures"] = table)
    with_file = (file::AbstractString) -> og_config(c -> c["source"]["departures_from"] = file)
    # The source's t_ads bound just above the nominal decision, so that d0 + h_t is outside it.
    tight = edit_source_toml("config.toml", c -> c["decision_bounds"]["t_ads_max"] = source.d0.t_ads + source.h_t / 2)
    # A t_solve, a multiple of max_dt, so long that no point of any decision is admissible.
    t_solve = ceil(source.config["decision_bounds"]["t_ads_max"] + source.p.operating.t_press) + source.config["numerics"]["max_dt"]
    no_points = edit_source_toml("config.toml", c -> c["timing"]["t_solve"] = t_solve)
    steady = (frozen::AbstractString, converged::AbstractString) -> edit_source(
        run::AbstractString -> og_edit_csv(
            joinpath(run, "css.csv"), function (header::AbstractVector, rows::AbstractVector)
                for row in rows
                    row[findfirst(==("phase"), header)] == "steady" || continue
                    row[findfirst(==("frozen"), header)] = frozen
                    row[findfirst(==("converged"), header)] = converged
                end
                return (header, rows)
            end,
        ),
    )
    # Rows of a CSV file selected by the value of one column.
    duplicate = (file::AbstractString, column::AbstractString, value::AbstractString) -> edit_source(
        run::AbstractString -> og_edit_csv(
            joinpath(run, file), function (header::AbstractVector, rows::AbstractVector)
                k = findfirst(==(column), header)
                return (header, [rows; filter(row -> row[k] == value, rows)])
            end,
        ),
    )
    remove = (file::AbstractString, column::AbstractString, value::AbstractString) -> edit_source(
        run::AbstractString -> og_edit_csv(
            joinpath(run, file), function (header::AbstractVector, rows::AbstractVector)
                k = findfirst(==(column), header)
                return (header, filter(row -> row[k] != value, rows))
            end,
        ),
    )
    cases = [
        # Config entries.
        ("unknown top-level entry", og_config(c -> c["extra"] = 1), fixture.runs_root, ["extra"]),
        ("unknown [source] entry", og_config(c -> c["source"]["extra"] = 1), fixture.runs_root, ["source", "extra"]),
        ("unknown [[levels]] entry", og_config(c -> c["levels"][1]["extra"] = 1), fixture.runs_root, ["extra"]),
        ("missing [source] label", og_config(c -> delete!(c["source"], "label")), fixture.runs_root, ["source", "label"]),
        ("feed kind other than design", og_config(c -> c["feed"]["kind"] = "constant"), fixture.runs_root, ["kind", "constant"]),
        # The batch and its run.
        ("batch failed", fixture.config, og_copy_runs((run::AbstractString, batch::AbstractString) -> og_edit_toml(batch, b -> b["failed"] = true)), ["failed"]),
        ("member missing", og_config(c -> c["source"]["label"] = "no_such_member"), fixture.runs_root, ["no_such_member"]),
        ("run unfinished", fixture.config, edit_source_toml("provenance.toml", r -> delete!(r, "end_time")), ["end_time"]),
        ("label mismatch", fixture.config, edit_source_toml("provenance.toml", r -> r["run_label"] = "other_label"), ["other_label"]),
        ("run dirty", fixture.config, edit_source_toml("provenance.toml", r -> r["dirty"] = true), ["dirty"]),
        ("run not on origin/main", fixture.config, edit_source_toml("provenance.toml", r -> r["on_origin_main"] = false), ["on_origin_main"]),
        # newton_start_row.
        ("no css.csv", fixture.config, edit_source(run::AbstractString -> rm(joinpath(run, "css.csv"))), ["css.csv"]),
        ("two steady rows", fixture.config, duplicate("css.csv", "phase", "steady"), ["css.csv", "steady"]),
        ("steady row frozen", fixture.config, steady("true", "true"), ["frozen", "true"]),
        ("steady row not converged", fixture.config, steady("false", "false"), ["converged", "false"]),
        ("no css_performance.csv", fixture.config, edit_source(run::AbstractString -> rm(joinpath(run, "css_performance.csv"))), ["css_performance.csv"]),
        ("no cycle-0 row", fixture.config, remove("css_performance.csv", "cycle", "0"), ["css_performance.csv"]),
        ("two cycle-0 rows", fixture.config, duplicate("css_performance.csv", "cycle", "0"), ["css_performance.csv"]),
        ("no purity column", fixture.config, edit_source(run::AbstractString -> og_drop_column(joinpath(run, "css_performance.csv"), "purity")), ["purity"]),
        ("no recovery column", fixture.config, edit_source(run::AbstractString -> og_drop_column(joinpath(run, "css_performance.csv"), "recovery")), ["recovery"]),
        # The saved state.
        ("no cycle_start record for the cycle", fixture.config, remove("states_index.csv", "label", "cycle_start"), ["cycle_start"]),
        # Departures against departures_from.
        ("a departure when none is named", fixture.config, departures(Dict{String, Any}("operating" => Dict{String, Any}("P_I" => OG_FACTOR))), ["operating.P_I"]),
        ("no departure when a nominal-point file is named", with_file(OG_FIXTURE_NOMINAL), fixture.runs_root, ["operating.t_ads"]),
        ("an extra departure", with_file(OG_FIXTURE_NOMINAL), departures(Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => OG_FACTOR, "P_I" => OG_FACTOR))), ["operating.P_I"]),
        ("a different factor", with_file(OG_FIXTURE_NOMINAL), departures(Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => OG_OTHER_FACTOR))), ["operating.t_ads", string(OG_OTHER_FACTOR)]),
        ("a departure other than operating.*", with_file(OG_FIXTURE_ISOTHERM), departures(Dict{String, Any}("isotherm" => Dict{String, Any}("b_0" => Dict{String, Any}("CO2" => OG_FACTOR)))), ["isotherm.b_0.CO2"]),
        ("a column departure", with_file(OG_FIXTURE_COLUMN), departures(Dict{String, Any}("column" => Dict{String, Any}("L" => OG_FACTOR))), ["column.L"]),
        # Decisions, levels and points.
        ("perturbed decision outside the bounds", fixture.config, tight, ["t_ads", string(source.d0.t_ads + source.h_t)]),
        ("a level failing controller_numerics", og_config(c -> c["levels"][1]["numerics"]["min_dt"] = 2 * c["levels"][1]["numerics"]["first_dt"]), fixture.runs_root, [first_label, "min_dt"]),
        ("duplicate level labels", og_config(c -> c["levels"][2]["label"] = c["levels"][1]["label"]), fixture.runs_root, [first_label]),
        ("level ncells above the plant's", og_config(c -> c["levels"][1]["numerics"]["ncells"] = source.ncells + 1), fixture.runs_root, ["ncells", string(source.ncells + 1)]),
        ("empty common τ set", fixture.config, no_points, ["common"]),
    ]
    # Precondition: the smoke config has two levels, which the level cases edit.
    @test length(levels) >= 2
    for (what, config, runs_root, needles) in cases
        refused = og_refusal(config; runs_root)
        @testset "$what" begin
            @test refused.error isa ArgumentError
            @test all(needle -> occursin(needle, refused.message), needles)
            @test isempty(refused.root_entries)
        end
    end
end

@testset "OG17: each plant cycle's realised t_ads and P_I equal its labelled decision d0 ± h, and each prediction's decision that of its label [one-cycle plan Sec. 2.2]" begin
    run = og_smoke_run()
    source = og_source()
    plant = og_rows(joinpath(run.directory, "plant_cycles.csv"))
    @test sort([r["decision"] for r in plant]) == sort(collect(OG_DECISIONS))
    for row in plant
        decision = source.decisions[row["decision"]]
        @test (parse(Float64, row["t_ads_s"]), parse(Float64, row["P_I_Pa"])) === (decision.t_ads, decision.P_I)
    end
    predictions = og_rows(joinpath(run.directory, "predictions.csv"))
    @test !isempty(predictions)
    for row in predictions
        decision = source.decisions[row["decision"]]
        @test (parse(Float64, row["t_ads_s"]), parse(Float64, row["P_I_Pa"])) === (decision.t_ads, decision.P_I)
    end
end

@testset "OG18: no plant cycle has an accepted plan; its segment ends equal those of run_cycle under PrecommittedPolicy run here from the same state; no segment ends at a decision point's τ + t_solve unless that time is itself a decision, recording or step-end time [PrecommittedPolicy; run_cycle segment rule, effect times (effect_time)]" begin
    run = og_smoke_run()
    source = og_source()
    t_solve = source.config["timing"]["t_solve"]
    recording = Float64.(source.config["recording"]["adsorption_times"])
    plant = Dict(r["decision"] => r for r in og_rows(joinpath(run.directory, "plant_cycles.csv")))
    bites = false
    for label in OG_DECISIONS
        row = plant[label]
        statuses = split(row["plan_statuses"], ';')
        @test !isempty(row["plan_statuses"]) && all(==("none"), statuses)
        (; record, returned) = og_direct()[label]
        @test length(statuses) == length(record.plans)
        ends = og_segment_ends(row["segment_ends"])
        @test ends == [(at.step, at.elapsed) for at in returned]
        @test all(k -> ends[k][2] === returned[k].elapsed, eachindex(ends, returned))
        taus = [plan.tau for plan in record.plans]
        ads_end = last(s.t_end for s in record.segments if s.step === :ads)
        allowed = Set([taus; recording; ads_end])
        ads_ends = Set(elapsed for (step, elapsed) in ends if step === :ads)
        for tau in taus
            @test !(tau + t_solve in ads_ends) || tau + t_solve in allowed
            bites |= !(tau + t_solve in allowed)
        end
    end
    # Precondition: some τ + t_solve is not otherwise a segment end, so the check can fail.
    @test bites
end
