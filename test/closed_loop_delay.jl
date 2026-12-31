# Test CL50 of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W37 of W21c, PR C): the
# modelled per-decision delay (d) of question 2 (d), as amended, in the driver and the
# closed-loop script. (a), (e), (f) are smoke runs of experiments/closed_loop.jl on
# experiments/configs/closed_loop_smoke.toml (N = 10 plant, N = 5 controller, 2 cycles,
# NoCorrection) under `[timing] delay = "modelled"`; (b) is synthetic protocol runs of the
# pure functions of src/plant/timing.jl; (c) is `run_cycle` on the driver's N = 10 fixture;
# (d) is a config refusal. Interfaces: Sec. 3, "W21c interfaces (for the tests,
# 2026-12-25)". Runs write only under temporary results roots (RESULTS_ROOT). Every time,
# coefficient and plan below is a test input, not a design value; times and coefficients
# are dyadic so that every sum is exact.
using CO2CaptureAdsorptionModels
using StableRNGs
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(w21c_rows) || include("w21c_helpers.jl")
@isdefined(driver_fixtures) || include(joinpath("plant", "driver_helpers.jl"))

if !@isdefined(CLD_RUNS)
    const CLD_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "closed_loop.jl")
    const CLD_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "closed_loop_smoke.toml")
    # Outputs that record time, the machine or the config itself: left out of (a)'s byte
    # comparison. CL19's timed outputs, W35's two new timing files, and config.toml, which
    # differs by `[timing] delay` and `[delay_model]` (Sec. 3, "Not as approved", item 5).
    const CLD_EXEMPT = (
        "provenance.toml", "timing.csv", "decision_timing.csv", "load_timing.toml", "controller_css_timing.csv",
        "cycle_end_timing.csv", "block_timing.csv", "config.toml",
    )
    const CLD_RUNS = Dict{String, Any}()

    """
        LateDelayPolicy

    A test policy for CL50 (c): the initial plan is the nominal one; at every decision
    point it returns the plan in force (accepted, since the nominal stop is well after
    τ + t_solve), and `plan_delay` reports `delay` (s) for it.
    """
    struct LateDelayPolicy <: CyclePolicy
        delay::Float64
    end
end

"""
    initial_plan(policy::LateDelayPolicy, policy_state::Any, nominal::CycleDecision) -> CycleDecision

`nominal`.
"""
CO2CaptureAdsorptionModels.initial_plan(policy::LateDelayPolicy, policy_state::Any, nominal::CycleDecision) = nominal

"""
    plan(policy::LateDelayPolicy, policy_state::Any, observation::Observation) -> Tuple

`(observation.in_force, policy_state)`.
"""
CO2CaptureAdsorptionModels.plan(policy::LateDelayPolicy, policy_state::Any, observation::Observation) =
    (observation.in_force, policy_state)

"""
    plan_delay(policy::LateDelayPolicy, policy_state::Any) -> Real

`policy.delay` (s), whatever the state.
"""
CO2CaptureAdsorptionModels.plan_delay(policy::LateDelayPolicy, policy_state::Any) = policy.delay

"""
    cld_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws; an empty string if it throws
nothing, so that a missing refusal fails the message tests too.
"""
function cld_refusal(f::Function)
    try
        f()
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

"""
    cld_modelled(table::AbstractDict; workers::Integer = 1) -> String

A copy of the smoke config under `[timing] delay = "modelled"` with the `[delay_model]`
table `table` and `[controller] workers = workers`.
"""
function cld_modelled(table::AbstractDict; workers::Integer = 1)
    return w21c_config(; base = CLD_SMOKE) do parsed::AbstractDict
        parsed["timing"]["delay"] = "modelled"
        parsed["delay_model"] = table
        parsed["controller"]["workers"] = workers
    end
end

"""
    cld_run(name::AbstractString, config::Function) -> String

The run directory of the smoke run `name`, made from the config path `config()` in a new
results root on the first call and then returned from memory.
"""
function cld_run(name::AbstractString, config::Function)
    haskey(CLD_RUNS, name) || (CLD_RUNS[name] = w21c_run(config(), mktempdir()))
    return CLD_RUNS[name]
end

"""
    cld_fixed_twin() -> String

The (a′) twin of (a): closed_loop.jl's own smoke run when its tests have run in this
process (`cl_smoke_runs`), otherwise the unchanged smoke config run here.
"""
function cld_fixed_twin()
    @isdefined(cl_smoke_runs) && return cl_smoke_runs().first
    return cld_run("fixed", () -> w21c_config((parsed::AbstractDict) -> nothing; base = CLD_SMOKE))
end

"""
    cld_names(message::AbstractString, value::Real) -> Bool

Whether `message` names `value` in s as `with_unit` prints it, not as the tail of a
longer number (so "2.0 s" is not found in "12.0 s").
"""
cld_names(message::AbstractString, value::Real) = occursin(Regex("(?<![0-9.])" * replace(string(value), "." => "\\.") * " s"), message)

"""
    cld_number(row::AbstractDict, name::AbstractString) -> Float64

The column `name` of a CSV row, parsed as a number.
"""
cld_number(row::AbstractDict, name::AbstractString) = parse(Float64, row[name])

"""
    cld_cycles(rows::AbstractVector{<:AbstractDict}) -> Vector{Vector{Dict{String, String}}}

The rows of decisions.csv split by cycle, each cycle's rows in point order.
"""
function cld_cycles(rows::AbstractVector{<:AbstractDict})
    cycles = unique(row["cycle"] for row in rows)
    return [sort([row for row in rows if row["cycle"] == c]; by = row -> parse(Int, row["point"])) for c in cycles]
end

@testset "CL50 (a): a constant model with c_0 = t_solve reproduces (a') bit for bit, outside the timing, provenance and config files, and W29 gives the same criteria.csv [closed-loop plan Sec. 2.1, question 2 (d) as amended; determinism]" begin
    smoke = TOML.parsefile(CLD_SMOKE)
    t_solve = smoke["timing"]["t_solve"]
    # Precondition: the smoke config's t_solve, 4 s, is a multiple of both max_dt (1 s), so
    # round_delay(c_0 = t_solve) = t_solve and d_k ≡ t_solve, which is (a′).
    @test t_solve == 4.0
    modelled = cld_run("constant", () -> cld_modelled(w21c_delay_table(; c_0 = t_solve)))
    fixed = cld_fixed_twin()
    # The modelled path ran: its config says so, and the twin's does not.
    @test TOML.parsefile(joinpath(modelled, "config.toml"))["timing"]["delay"] == "modelled"
    @test haskey(TOML.parsefile(joinpath(modelled, "config.toml")), "delay_model")
    @test get(TOML.parsefile(joinpath(fixed, "config.toml"))["timing"], "delay", "fixed") == "fixed"
    @test sort(readdir(modelled)) == sort(readdir(fixed))
    for file in readdir(modelled)
        file in CLD_EXEMPT && continue
        @test (file, read(joinpath(modelled, file)) == read(joinpath(fixed, file))) == (file, true)
    end
    decisions = w21c_rows(joinpath(modelled, "decisions.csv"))
    @test !isempty(decisions)
    @test all(row -> cld_number(row, "d_s") == t_solve, decisions)
    @test all(row -> row["causal"] == "true", decisions)
    @test w21c_criteria(modelled) == w21c_criteria(fixed)
end

@testset "CL50 (b): 200 synthetic protocol runs under (d): each plan takes effect at tau_k + d_k, tau_k+1 = tau_k + d_k, nothing pending, the plan in force is the latest accepted, check_causal passes, the earliest stop stays tau + t_solve [closed-loop plan Sec. 2.1, question 2 (d) as amended, rules 1-3; CL2]" begin
    # Test inputs: P_H, P_I, P_L (Pa), v_feed (m s⁻¹), y_feed (1), λ (s⁻¹), step times (s).
    o = OperatingParameters(1.0e5, 2.0e4, 1.0e3, 1.0, 0.15, 0.5, 20.0, 100.0, 30.0, 40.0)
    bounds = DecisionBounds(10.0, 200.0, 1.0e4, 5.0e4)
    # Delays in {2, 3, 4, 5} s, so t_solve = 5 s, the largest; (d) needs fine = coarse = t_solve.
    t_solve = 5.0
    rng = StableRNG(20261225)
    draws, reached, points = 200, 0, 0
    for draw in 1:draws
        timing = DecisionTiming(;
            start = rand(rng, 0:40) / 4, coarse = t_solve, fine = t_solve, window = rand(rng, 0:160) / 4, t_solve,
            min_gap = 0.25,
        )
        initial = CycleDecision(rand(rng, 120:600) / 4, 2.0e4)
        times, records = Float64[], PlanRecord{Float64}[]
        tau = next_decision_time(timing, nothing, initial, bounds)
        tau === nothing || @test tau == timing.start
        while tau !== nothing
            length(times) < 1000 || error("more than 1000 decision points")
            pending = [r for r in records if r.status === :accepted && effect_time(timing, r) > tau]
            @test isempty(pending)
            in_force = plan_in_force(timing, tau, initial, records)
            @test in_force == latest_accepted(initial, records)
            @test check_causal(timing, tau, Float64[r.tau for r in records]; delays = Float64[r.delay for r in records]) === nothing
            # The search's box and admit_plan's refusal still start at tau + t_solve.
            @test earliest_stop(timing, tau) == tau + t_solve
            d = Float64(rand(rng, 2:5))
            # "Not as approved" item 1: the hold rule (tau + t_solve <= the stop of the latest
            # accepted plan, which is the plan in force) leaves no plan in force stopping in
            # [tau + d, tau + t_solve), so early_effect is false at every point.
            @test CO2CaptureAdsorptionModels.plan_stop(in_force, bounds) >= tau + t_solve
            @test !early_effect(timing, tau, d, in_force, bounds)
            push!(times, tau)
            plan = rand(rng, Bool) ? CycleDecision(tau + rand(rng, 0:Int(4 * (200 - tau))) / 4, 2.0e4) : nothing
            record = admit_plan(timing, tau, plan, o, bounds; delay = d)
            @test record.delay == d
            if plan !== nothing
                @test effect_time(timing, record) == tau + d
                expected = plan.t_ads < tau + t_solve || plan.t_ads < bounds.t_ads_min ? :refused : :accepted
                @test record.status === expected
            end
            push!(records, record)
            latest = latest_accepted(initial, records)
            next = next_decision_time(timing, tau, latest, bounds; delay = d)
            if next === nothing
                @test tau + d + t_solve > CO2CaptureAdsorptionModels.plan_stop(latest, bounds)
            else
                @test next == tau + d
            end
            tau = next
        end
        points += length(times)
        # Reaching the last decision point through at least one modelled delay: two or
        # more points held, the protocol then ending by the hold rule (tested above).
        length(times) >= 2 && (reached += 1)
    end
    # At least 50 of the 200 runs pass through modelled delays to their last point.
    @test reached >= 50
    @test points > draws

    @testset "hand cases: early_effect is tau + d <= the stop of the plan in force < tau + t_solve, with rule 4's stop" begin
        timing = DecisionTiming(; start = 20.0, coarse = t_solve, fine = t_solve, window = 10.0, t_solve, min_gap = 0.25)
        plan_at = (t_ads::Real) -> CycleDecision(t_ads, 2.0e4)
        # τ = 20 s, d = 2 s: the window is [22, 25) s.
        @test early_effect(timing, 20.0, 2.0, plan_at(22.0), bounds)
        @test early_effect(timing, 20.0, 2.0, plan_at(24.75), bounds)
        @test !early_effect(timing, 20.0, 2.0, plan_at(25.0), bounds)
        @test !early_effect(timing, 20.0, 2.0, plan_at(21.75), bounds)
        # d = t_solve: an empty window.
        @test !early_effect(timing, 20.0, t_solve, plan_at(22.0), bounds)
        # Rule 4: a plan asking for 30 s under t_ads_max = 23 s stops at 23 s, inside the window.
        capped = DecisionBounds(10.0, 23.0, 1.0e4, 5.0e4)
        @test early_effect(timing, 20.0, 2.0, plan_at(30.0), capped)
        @test !early_effect(timing, 20.0, 2.0, plan_at(30.0), bounds)
    end

    @testset "hand cases: the delay moves the effect time and the next point, not the earliest stop" begin
        timing = DecisionTiming(; start = 20.0, coarse = t_solve, fine = t_solve, window = 10.0, t_solve, min_gap = 0.25)
        # A plan at 23 s is after τ + d = 22 s but before τ + t_solve = 25 s: refused.
        refused = admit_plan(timing, 20.0, CycleDecision(23.0, 2.0e4), o, bounds; delay = 2.0)
        @test refused.status === :refused
        @test occursin("25.0 s", refused.reason)
        accepted = admit_plan(timing, 20.0, CycleDecision(40.0, 2.0e4), o, bounds; delay = 2.0)
        @test accepted.status === :accepted
        @test effect_time(timing, accepted) == 22.0
        @test plan_in_force(timing, 22.0, CycleDecision(30.0, 2.0e4), [accepted]) == CycleDecision(40.0, 2.0e4)
        @test plan_in_force(timing, 21.75, CycleDecision(30.0, 2.0e4), [accepted]) == CycleDecision(30.0, 2.0e4)
        # Without a delay, (a′): the effect time is τ + t_solve.
        fixed = admit_plan(timing, 20.0, CycleDecision(40.0, 2.0e4), o, bounds)
        @test fixed.delay === nothing
        @test effect_time(timing, fixed) == 25.0
        latest = CycleDecision(40.0, 2.0e4)
        @test next_decision_time(timing, 20.0, latest, bounds; delay = 3.0) == 23.0
        @test next_decision_time(timing, 20.0, latest, bounds) == 25.0
        # Held only if 23 + t_solve = 28 s <= the stop.
        @test next_decision_time(timing, 20.0, CycleDecision(28.0, 2.0e4), bounds; delay = 3.0) == 23.0
        @test next_decision_time(timing, 20.0, CycleDecision(27.75, 2.0e4), bounds; delay = 3.0) === nothing
        # check_causal with the earlier plans' delays: tau_prev + d_prev = 22 s.
        @test check_causal(timing, 22.0, [20.0]; delays = [2.0]) === nothing
        message = cld_refusal(() -> check_causal(timing, 21.0, [20.0]; delays = [2.0]))
        @test occursin("tau_prev + d_prev", message)
        @test occursin("22.0 s", message) && occursin("21.0 s", message)
        # Without delays it is CL3's check, against tau_prev + t_solve = 25 s.
        @test_throws ArgumentError check_causal(timing, 22.0, [20.0])
    end
end

@testset "CL50 (c), as amended: a delay above t_solve at run time, check_delay_model bypassed, is an overrun under the hold rule, not an error; every point then follows tau + t_solve [closed-loop plan Sec. 2.1, question 2 (d) as amended; amendment 2 of 2026-12-30, design 3]" begin
    (; feed) = driver_inputs()
    # Decision points from 2 s, t_solve 4 s, fine = coarse = t_solve: the timing of (d) on
    # the fixture's step grid (max_dt 1 s). The policy's delay is 5 s > 4 s at every point.
    timing = DecisionTiming(; start = 2.0, coarse = 4.0, fine = 4.0, window = 3.0, t_solve = 4.0, min_gap = 2.0^-6)
    run = driver_run(LateDelayPolicy(5.0), timing; feed = constant_feed(feed))
    plans = run.record.plans
    @test !isempty(plans)
    @test all(r -> r.status === :overrun && r.delay == 5.0, plans)
    @test [r.tau for r in plans] == [2.0 + 4.0 * (k - 1) for k in eachindex(plans)]
end

@testset "CL50 (d): a config whose model exceeds t_solve at its largest round count is refused before any run directory [closed-loop plan Sec. 2.1, question 2 (d) as amended; W37 check_delay_model]" begin
    smoke = TOML.parsefile(CLD_SMOKE)
    # Precondition: no MAX_BLOCK_EVAL, so the largest round count is max_evaluations = 8
    # blocks of one, 8 rounds at w = 1; t_solve 4 s.
    @test smoke["controller"]["search"]["max_evaluations"] == 8
    @test !haskey(smoke["controller"]["search"], "extra")
    @test smoke["timing"]["t_solve"] == 4.0
    # c_0 + c_r R = -3 + R s: 5 s > 4 s at R = 8, and at most 4 s at any R <= 7, so a check
    # at a smaller count (the mean, for example) would pass it. The span term is 0.
    root = mktempdir()
    message = cld_refusal(() -> w21c_run(cld_modelled(w21c_delay_table(; c_0 = -3.0, c_r = 1.0)), root))
    @test cld_names(message, 5.0)
    @test cld_names(message, 4.0)
    @test occursin(r"\b8\b", message)
    @test isempty(readdir(root))
end

@testset "CL50 (e): a non-constant model gives the same decisions.csv, d_s included, with 1 and 3 workers, each d_s the model's delay at the row's rounds and span [closed-loop plan Sec. 2.1, question 2 (d), question 13 (a); CL12]" begin
    # Form (a), rounds: c_0 + c_r R + c_N span, with w = 2 model workers; s, s per round, s per s.
    c_0, c_r, c_N, w, t_solve_launch = 0.25, 0.25, 2.0^-4, 2, 2.0
    table = () -> w21c_delay_table(; c_0, c_r, c_N, workers = w, t_solve_launch)
    one = cld_run("nonconstant_w1", () -> cld_modelled(table(); workers = 1))
    three = cld_run("nonconstant_w3", () -> cld_modelled(table(); workers = 3))
    @test read(joinpath(one, "decisions.csv")) == read(joinpath(three, "decisions.csv"))

    smoke = TOML.parsefile(CLD_SMOKE)
    start = smoke["timing"]["start"]
    settings = call_sandbox(shared_sandbox(CLD_SCRIPT), :closed_loop_settings, TOML.parsefile(joinpath(one, "config.toml")))
    t_press = settings.training.p.operating.t_press
    # Precondition: the smoke config's parameter set "base" with no departures, so Table 4's
    # t_press of 15 s, and the worst case of (d)'s check, 8 rounds at the first span
    # t_press + start = 19 s: 0.25 + 2 + 19/16 = 3.4375 s <= 4 s.
    @test t_press == haghpanah2013_parameters().operating.t_press == 15.0
    @test c_0 + c_r * 8 + c_N * (t_press + start) <= smoke["timing"]["t_solve"]
    candidates = w21c_rows(joinpath(one, "candidates.csv"))
    for rows in cld_cycles(w21c_rows(joinpath(one, "decisions.csv")))
        for (k, row) in enumerate(rows)
            mine = [r for r in candidates if r["cycle"] == row["cycle"] && r["point"] == row["point"]]
            # Rounds Σ_b ⌈m_b / w⌉ over the decision's blocks (failed candidates included).
            R = sum((count(r -> r["block"] == b, mine) + w - 1) ÷ w for b in unique(r["block"] for r in mine); init = 0)
            @test length(mine) == parse(Int, row["candidates"])
            # The span: t_press + start at a cycle's first decision, the time since the previous point after.
            span = k == 1 ? t_press + start : cld_number(row, "tau_s") - cld_number(rows[k - 1], "tau_s")
            # Rounded up to the 1 s grid (both max_dt), never below t_solve_launch.
            expected = max(t_solve_launch, ceil(c_0 + c_r * R + c_N * span))
            @test (row["cycle"], row["point"], cld_number(row, "d_s")) == (row["cycle"], row["point"], expected)
            k < length(rows) && @test cld_number(rows[k + 1], "tau_s") == cld_number(row, "tau_s") + expected
        end
    end
end

@testset "CL50 (f): a constant model with c_0 = t_solve_launch = 2 s < t_solve: the run completes, causal throughout, decision points 2 s apart, d_s = 2 s [closed-loop plan Sec. 2.1, question 2 (d) as amended, rule 1 (a); CL2]" begin
    smoke = TOML.parsefile(CLD_SMOKE)
    # Preconditions of the spacing below: start 4 s, t_solve 4 s, t_ads_min 10 s.
    @test (smoke["timing"]["start"], smoke["timing"]["t_solve"], smoke["decision_bounds"]["t_ads_min"]) == (4.0, 4.0, 10.0)
    directory = cld_run("launch", () -> cld_modelled(w21c_delay_table(; c_0 = 2.0, t_solve_launch = 2.0)))
    @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
    @test [row["cycle"] for row in w21c_rows(joinpath(directory, "cycles.csv"))] == ["1", "2"]
    decisions = w21c_rows(joinpath(directory, "decisions.csv"))
    @test all(row -> row["causal"] == "true", decisions)
    @test all(row -> cld_number(row, "d_s") == 2.0, decisions)
    cycles = cld_cycles(decisions)
    @test length(cycles) == 2
    for rows in cycles
        # At least two points per cycle: the first at start = 4 s, the next at 6 s is held
        # since 6 + t_solve = 10 s <= every stop (t_ads_min = 10 s), so the spacing is tested.
        @test length(rows) >= 2
        @test cld_number(first(rows), "tau_s") == 4.0
        @test all(k -> cld_number(rows[k + 1], "tau_s") - cld_number(rows[k], "tau_s") == 2.0, 1:(length(rows) - 1))
    end
end

"""
    cld_drawn(table::AbstractDict; workers::Integer = 1, delay::AbstractString = "drawn") -> String

A copy of the smoke config under `[timing] delay = delay` (amendment 2 of 2026-12-30) with
the `[delay_model]` table `table` and `[controller] workers = workers`.
"""
function cld_drawn(table::AbstractDict; workers::Integer = 1, delay::AbstractString = "drawn")
    return w21c_config(; base = CLD_SMOKE) do parsed::AbstractDict
        parsed["timing"]["delay"] = delay
        parsed["delay_model"] = table
        parsed["controller"]["workers"] = workers
    end
end

@testset "CL56 (e): the drawn delay in the script: the same decisions.csv with 1 and 3 workers; each d_s by hand from the row's rounds, span and the residual its own stream draws; an overrun row's plan held and the next point at tau + t_solve [amendment 2 of 2026-12-30, designs 2 and 3; CL12]" begin
    # Form (a) with a residual pool whose 2.5 s entry can take a decision past the smoke
    # config's 4 s deadline; s, s per round, s per s.
    c_0, c_r, c_N, w, t_solve_launch = 0.25, 0.25, 2.0^-4, 2, 2.0
    pool = [-0.5, 0.75, 2.5]
    table = () -> merge(w21c_delay_table(; c_0, c_r, c_N, workers = w, t_solve_launch), Dict{String, Any}("residuals" => pool))
    one = cld_run("drawn_w1", () -> cld_drawn(table(); workers = 1))
    three = cld_run("drawn_w3", () -> cld_drawn(table(); workers = 3))
    @test read(joinpath(one, "decisions.csv")) == read(joinpath(three, "decisions.csv"))

    smoke = TOML.parsefile(CLD_SMOKE)
    start, t_solve = smoke["timing"]["start"], smoke["timing"]["t_solve"]
    seed = CO2CaptureAdsorptionModels.config_seed(smoke)
    settings = call_sandbox(shared_sandbox(CLD_SCRIPT), :closed_loop_settings, TOML.parsefile(joinpath(one, "config.toml")))
    t_press = settings.training.p.operating.t_press
    candidates = w21c_rows(joinpath(one, "candidates.csv"))
    overruns = 0
    for rows in cld_cycles(w21c_rows(joinpath(one, "decisions.csv")))
        for (k, row) in enumerate(rows)
            mine = [r for r in candidates if r["cycle"] == row["cycle"] && r["point"] == row["point"]]
            R = sum((count(r -> r["block"] == b, mine) + w - 1) ÷ w for b in unique(r["block"] for r in mine); init = 0)
            span = k == 1 ? t_press + start : cld_number(row, "tau_s") - cld_number(rows[k - 1], "tau_s")
            # The residual its own stream draws: an index over 1:3 from delay_rng(seed, cycle, point).
            residual = pool[rand(delay_rng(seed, parse(Int, row["cycle"]), parse(Int, row["point"])), 1:3)]
            expected = max(t_solve_launch, ceil(c_0 + c_r * R + c_N * span + residual))
            @test (row["cycle"], row["point"], cld_number(row, "d_s")) == (row["cycle"], row["point"], expected)
            if expected > t_solve
                overruns += 1
                @test row["status"] == "overrun"
                @test row["early_effect"] == "false"
            end
            k < length(rows) && @test cld_number(rows[k + 1], "tau_s") == cld_number(row, "tau_s") + min(expected, t_solve)
        end
    end
    # Precondition that the hold rule was exercised: at least one overrun in the run.
    @test overruns >= 1
end

@testset "CL60 (script): a measured-delay config is read with kind :measured and the drawn twin's residuals ignored; drawn without residuals and modelled with residuals refused [amendment 2 of 2026-12-30, design 7]" begin
    table = merge(w21c_delay_table(; c_0 = 0.25, c_r = 0.25, workers = 2), Dict{String, Any}("residuals" => [0.5]))
    read_settings = (path::AbstractString) -> call_sandbox(shared_sandbox(CLD_SCRIPT), :closed_loop_settings, TOML.parsefile(path))
    measured = read_settings(cld_drawn(table; delay = "measured"))
    @test measured.delay_model.kind === :measured && isempty(measured.delay_model.residuals)
    drawn = read_settings(cld_drawn(table))
    @test drawn.delay_model.kind === :drawn && drawn.delay_model.residuals == [0.5]
    @test occursin("residuals", cld_refusal(() -> read_settings(cld_drawn(w21c_delay_table(; c_0 = 0.25)))))
    @test occursin("residuals", cld_refusal(() -> read_settings(cld_modelled(table))))
end

@testset "CL68: the drawn delay is read for the one-decision rung (single) as for re-planning, and still refused for fixed operation (nominal) [January plan Sec. 6.1, decision A of 2026-12-31]" begin
    table = merge(w21c_delay_table(; c_0 = 0.25, c_r = 0.25, workers = 2), Dict{String, Any}("residuals" => [0.5]))
    read_settings = (path::AbstractString) -> call_sandbox(shared_sandbox(CLD_SCRIPT), :closed_loop_settings, TOML.parsefile(path))
    with_rung = (rung::AbstractString) -> w21c_config(; base = CLD_SMOKE) do parsed::AbstractDict
        parsed["timing"]["delay"] = "drawn"
        parsed["delay_model"] = table
        parsed["rung"]["kind"] = rung
    end
    single = read_settings(with_rung("single"))
    @test single.rung === :single && single.delay_model.kind === :drawn && single.delay_model.residuals == [0.5]
    @test single.timing.points === :single
    refused = cld_refusal(() -> read_settings(with_rung("nominal")))
    @test occursin("drawn", refused) && occursin("nominal", refused)
end

@testset "CL69: a one-decision smoke run under the drawn delay: one decision per cycle at tau = 0, its d_s by hand from its rounds, the span t_press and the residual its own stream draws; held as an overrun above t_solve [January plan Sec. 6.1, decision A; amendment 2 of 2026-12-30, designs 2 and 3]" begin
    # Form (a) with dyadic coefficients and a pool whose 2.5 s entry can pass the smoke config's
    # 4 s deadline; s, s per round, s per s.
    c_0, c_r, c_N, w, t_solve_launch = 0.25, 0.25, 2.0^-4, 2, 2.0
    pool = [-0.5, 0.75, 2.5]
    table = merge(w21c_delay_table(; c_0, c_r, c_N, workers = w, t_solve_launch), Dict{String, Any}("residuals" => pool))
    directory = cld_run(
        "drawn_single", () -> w21c_config(; base = CLD_SMOKE) do parsed::AbstractDict
            parsed["timing"]["delay"] = "drawn"
            parsed["delay_model"] = table
            parsed["rung"]["kind"] = "single"
        end
    )
    @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
    smoke = TOML.parsefile(CLD_SMOKE)
    t_solve = smoke["timing"]["t_solve"]
    seed = CO2CaptureAdsorptionModels.config_seed(smoke)
    settings = call_sandbox(shared_sandbox(CLD_SCRIPT), :closed_loop_settings, TOML.parsefile(joinpath(directory, "config.toml")))
    t_press = settings.training.p.operating.t_press
    candidates = w21c_rows(joinpath(directory, "candidates.csv"))
    cycles = cld_cycles(w21c_rows(joinpath(directory, "decisions.csv")))
    @test length(cycles) == smoke["run"]["cycles"]
    for rows in cycles
        row = only(rows)
        @test cld_number(row, "tau_s") == 0.0
        mine = [r for r in candidates if r["cycle"] == row["cycle"] && r["point"] == row["point"]]
        R = sum((count(r -> r["block"] == b, mine) + w - 1) ÷ w for b in unique(r["block"] for r in mine); init = 0)
        residual = pool[rand(delay_rng(seed, parse(Int, row["cycle"]), parse(Int, row["point"])), 1:3)]
        expected = max(t_solve_launch, ceil(c_0 + c_r * R + c_N * t_press + residual))
        @test cld_number(row, "d_s") == expected
        @test (row["status"] == "overrun") == (expected > t_solve)
    end
end
