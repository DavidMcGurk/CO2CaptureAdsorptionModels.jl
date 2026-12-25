# Test PI24 of docs/plans/mpc-interface-and-training-data.md, Sec. 4 (W20a, stage 3): the
# breakthrough-threshold rule of plan Sec. 2.4 in the form of question 25 (a), answered
# through question 10 of the closed-loop harness plan: the step ends at the first sampled
# measurement at or above the threshold plus the latency. The rule is a project definition
# (plan Sec. 6, "not deviations"), with no spec; its signal, threshold, sampling interval
# and latency are run values, so every value below is a test input, not a design value.
# (a) and (d) run no simulation; (b) and (c) run the cycle driver on N = 10 models of the
# shared fixture's case with test-local decision bounds (t_ads_max = 600 s), since the
# fixture's own bound, 30 s, ends adsorption long before the clean bed breaks through.
# Nothing is written.
#
# Interfaces these tests fix, where the plan names none (W20 scoping brief, ready-now list):
# - `BreakthroughRule(set::MeasurementSet; signal, threshold, latency)`: the signal by its
#   name in `signal_names(set)`, the threshold in that signal's SI unit and the latency (s).
# - Its initial plan, `initial_plan` with the run's decision bounds, is (their t_ads_max,
#   the nominal P_I), so only the rule or rule 4 ends the step; the rule holds no bound of
#   its own that could disagree with the run's.
# - At a decision point it reads the adsorption-step samples of the observation (those
#   taken since the previous decision point); at the first point whose samples hold an
#   available value at or above the threshold it returns (tau + latency, P_I in force).
#   Sampling at the decision points is the run's DecisionTiming (start = coarse = fine =
#   the sampling interval), so tau is the crossing sample's time; a crossing sample before
#   tau (a coarser timing) is refused with an ArgumentError naming tau, the sample's time
#   and the sampling interval, since the stop would be late.
# - The policy state is `nothing`, or the number of the cycle whose stop the rule has
#   returned: no further plan in that cycle, the rule armed again in the next.
# - A latency shorter than the run's t_solve (tau + latency before the observation's
#   earliest stop) is refused with an ArgumentError naming both: its plans would all be refused.
using CO2CaptureAdsorptionModels
using Test

@isdefined(driver_fixtures) || include("driver_helpers.jl")

if !@isdefined(BT_RUNS)
    # The plant runs of PI24 (b) and (c), built on first use.
    const BT_RUNS = Dict{String, Any}()
end

"""
    bt_set() -> MeasurementSet

A measurement set on a 1 m column: two temperature and two pressure positions, the wall,
sampled every 2 s. Test inputs.
"""
bt_set() = MeasurementSet(; L = 1.0, T_positions = [0.25, 0.75], P_positions = [0.0, 1.0], wall = true, sampling_interval = 2.0)

"""
    bt_series(set::MeasurementSet, step::Symbol, t::AbstractVector{<:Real}, signal::AbstractString, values::AbstractVector{<:Real}, available::AbstractVector{Bool}) -> MeasurementSeries{Float64}

A hand-built series of `step` at the times `t` (s): `signal` holds `values` with the flags
`available`; every other signal is 0.5 and available.
"""
function bt_series(
        set::MeasurementSet, step::Symbol, t::AbstractVector{<:Real}, signal::AbstractString,
        values::AbstractVector{<:Real}, available::AbstractVector{Bool},
    )
    names = signal_names(set)
    i = findfirst(==(signal), names)
    matrix = fill(0.5, length(names), length(t))
    flags = trues(length(names), length(t))
    matrix[i, :] = values
    flags[i, :] = available
    return MeasurementSeries{Float64}(step, collect(Float64, t), matrix, Matrix{Bool}(flags))
end

"""
    bt_observation(series::AbstractVector{<:MeasurementSeries}; cycle::Integer, point::Integer, tau::Real, in_force::CycleDecision, t_solve::Real) -> Observation

An observation at the decision point `tau` (s) of `cycle`, its `point`-th, with the plan
`in_force`, the earliest stop `tau + t_solve` (s), the given `series`, no input piece, an
empty ledger and no state.
"""
function bt_observation(
        series::AbstractVector{<:MeasurementSeries}; cycle::Integer, point::Integer, tau::Real, in_force::CycleDecision,
        t_solve::Real,
    )
    ledger = Ledger(zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS)), zeros(4), zeros(4))
    return Observation(
        Int(cycle), Int(point), CyclePosition(Int(cycle), :ads, Float64(tau)), in_force, Float64(tau + t_solve),
        collect(series), InputPiece{Float64}[], ledger, nothing,
    )
end

@testset "PI24 (a): the rule on synthetic samples, a value equal to the threshold stops, unavailable samples never do [plan Sec. 2.4; question 25 (a)]" begin
    set = bt_set()
    threshold, latency, t_solve = 0.075, 3.0, 3.0
    rule = BreakthroughRule(set; signal = "y_out_L", threshold, latency)
    nominal = CycleDecision(15.0, 20000.0)
    # A plan in force whose P_I is not the nominal one: the rule keeps the P_I in force.
    in_force = CycleDecision(600.0, 25000.0)
    observe = (series, cycle, point, tau) -> bt_observation(series; cycle, point, tau, in_force, t_solve)

    @testset "initial plan: the upper bound of the run's decision bounds with the nominal P_I" begin
        for t_ads_max in (450.0, 600.0)
            initial = initial_plan(rule, nothing, nominal, DecisionBounds(5.0, t_ads_max, 1.0e4, 3.0e4))
            @test (initial.t_ads, initial.P_I) == (t_ads_max, 20000.0)
        end
    end

    @testset "no plan from samples below the threshold, unavailable, or outside adsorption" begin
        # Pressurisation samples above the threshold and available: not the adsorption step.
        press = bt_series(set, :press, [2.0, 4.0], "y_out_L", [0.9, 0.9], [true, true])
        below = bt_series(set, :ads, [2.0], "y_out_L", [0.074], [true])
        @test plan(rule, nothing, observe([press, below], 1, 1, 2.0)) === (nothing, nothing)
        # A value above the threshold flagged unavailable never stops the step.
        unavailable = bt_series(set, :ads, [4.0], "y_out_L", [0.9], [false])
        @test plan(rule, nothing, observe([unavailable], 1, 2, 4.0)) === (nothing, nothing)
        not_a_number = bt_series(set, :ads, [6.0], "y_out_L", [NaN], [false])
        @test plan(rule, nothing, observe([not_a_number], 1, 3, 6.0)) === (nothing, nothing)
        # Other signals above the threshold do not count.
        other = bt_series(set, :ads, [8.0], "y_out_0", [0.9], [true])
        other.values[findfirst(==("y_out_L"), signal_names(set)), 1] = 0.0
        @test plan(rule, nothing, observe([other], 1, 4, 8.0)) === (nothing, nothing)
        # No sample at all since the previous point.
        @test plan(rule, nothing, observe(MeasurementSeries{Float64}[], 1, 5, 10.0)) === (nothing, nothing)
    end

    @testset "a sample equal to the threshold: (tau + latency, P_I in force)" begin
        # Two samples since the previous point, the later one equal to the threshold.
        series = bt_series(set, :ads, [10.0, 12.0], "y_out_L", [0.07, threshold], [true, true])
        decision, state = plan(rule, nothing, observe([series], 1, 6, 12.0))
        @test decision isa CycleDecision
        @test (decision.t_ads, decision.P_I) == (12.0 + latency, in_force.P_I)
        @test state == 1
    end

    @testset "a crossing sample before tau is refused, naming tau, its time and the sampling interval" begin
        # The first of two samples since the previous point crosses: tau + latency would be
        # 2 s later than the crossing sample's time plus the latency.
        series = bt_series(set, :ads, [10.0, 12.0], "y_out_L", [0.08, 0.07], [true, true])
        error = try
            plan(rule, nothing, observe([series], 1, 6, 12.0))
            nothing
        catch exception
            exception
        end
        @test error isa ArgumentError
        @test occursin("tau = 12.0 s", error.msg) && occursin("at 10.0 s", error.msg) && occursin("interval 2.0 s", error.msg)
        # The same crossing at the decision point itself is the rule's plan.
        at_tau = bt_series(set, :ads, [10.0], "y_out_L", [0.08], [true])
        decision, state = plan(rule, nothing, observe([at_tau], 1, 5, 10.0))
        @test (decision.t_ads, decision.P_I) == (10.0 + latency, in_force.P_I)
        @test state == 1
    end

    @testset "after its plan, no further plan in the same cycle; armed again in the next" begin
        above = bt_series(set, :ads, [14.0], "y_out_L", [0.1], [true])
        @test plan(rule, 1, observe([above], 1, 7, 14.0)) === (nothing, 1)
        decision, state = plan(rule, 1, observe([above], 2, 7, 14.0))
        @test (decision.t_ads, decision.P_I) == (14.0 + latency, in_force.P_I)
        @test state == 2
    end

    @testset "a latency shorter than t_solve is refused, naming both" begin
        short = BreakthroughRule(set; signal = "y_out_L", threshold, latency = 2.0)
        series = bt_series(set, :ads, [2.0], "y_out_L", [0.0], [true])
        error = try
            plan(short, nothing, observe([series], 1, 1, 2.0))
            nothing
        catch exception
            exception
        end
        @test error isa ArgumentError
        @test occursin("latency = 2.0 s", error.msg) && occursin("t_solve = 3.0 s", error.msg)
    end
end

"""
    bt_model() -> CycleModel

A fresh N = 10 model of the fixture's case with `PLANT_NUMERICS` and test-local bounds:
t_ads in [t_ads/2, 600 s], P_I in [P_L, P_H]. 600 s lets the clean bed break through.
"""
function bt_model()
    (; p) = haghpanah2013_fixtures()
    o = p.operating
    (; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance) = PLANT_NUMERICS
    return cycle_model(
        p; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator = :fresh,
        bounds = DecisionBounds(o.t_ads / 2, 600.0, o.P_L, o.P_H),
    )
end

"""
    bt_run(policy::CyclePolicy; start::Real = 2.0, interval::Real = 2.0) -> NamedTuple

One cycle of `run_cycle` on a new `bt_model` from the fixture's initial state, with the
driver tests' measurements (sampled every 2 s), decision points every `interval` s from
`start` s (by default at the sample times), t_solve 3 s, the design feed, policy state
`nothing`: `(; state, position, policy_state, record)`.
"""
function bt_run(policy::CyclePolicy; start::Real = 2.0, interval::Real = 2.0)
    (; feed, measurements, state0) = driver_inputs()
    timing = DecisionTiming(; start, coarse = interval, fine = interval, window = 0.0, t_solve = 3.0, min_gap = 2.0^-6)
    state, position, policy_state, record = run_cycle(
        bt_model(), state0, CyclePosition(1, :press, 0.0), policy, nothing;
        timing, feed = constant_feed(feed), t_run = 0.0, measurements, recording = Float64[], state_access = false,
    )
    return (; state, position, policy_state, record)
end

"""
    bt_reference() -> NamedTuple

`bt_run` of `PrecommittedPolicy((600 s, nominal P_I))`, the rule's initial plan, built on
first use.
"""
function bt_reference()
    return get!(BT_RUNS, "reference") do
        (; d) = driver_inputs()
        bt_run(PrecommittedPolicy(CycleDecision(600.0, d.P_I)))
    end
end

"""
    bt_ads_signal(record::CycleRecord, name::AbstractString) -> NamedTuple

The adsorption series of `record` and the row `i` of the signal `name` in it.
"""
function bt_ads_signal(record::CycleRecord, name::AbstractString)
    (; measurements) = driver_inputs()
    series = only(filter(s -> s.step === :ads, record.measurements))
    return (; series, i = findfirst(==(name), signal_names(measurements)))
end

@testset "PI24 (b): the rule on the plant stops at the first sample at or above the threshold plus the latency [plan Sec. 2.4; question 25 (a); determinism]" begin
    (; d, measurements) = driver_inputs()
    latency, interval = 3.0, measurements.sampling_interval
    reference = bt_reference()
    (; series, i) = bt_ads_signal(reference.record, "y_out_L")
    # The threshold: the reference's first sample at or above half the feed's CO2 fraction
    # (a test input taken from the reference run, so that one sample equals it exactly).
    y_feed = driver_inputs().p.operating.y_feed
    k_star = findfirst(k -> series.available[i, k] && series.values[i, k] >= y_feed / 2, eachindex(series.t))
    @test k_star !== nothing
    threshold = series.values[i, k_star]
    # Preconditions: every earlier sample is available and below it, and the stop lies
    # before the upper bound.
    @test k_star > 1
    @test all(k -> series.available[i, k] && series.values[i, k] < threshold, 1:(k_star - 1))
    t_star = series.t[k_star]
    @test t_star + latency < 600.0

    rule = BreakthroughRule(measurements; signal = "y_out_L", threshold, latency)
    run = BT_RUNS["rule"] = bt_run(rule)
    ads = bt_ads_signal(run.record, "y_out_L").series

    @testset "the series is the reference's up to and including the crossing sample" begin
        @test identical(first(run.record.measurements), first(reference.record.measurements))
        @test ads.t[1:k_star] == series.t[1:k_star]
        @test identical(ads.values[:, 1:k_star], series.values[:, 1:k_star])
        @test identical(ads.available[:, 1:k_star], series.available[:, 1:k_star])
    end

    @testset "the stop is the crossing sample's time plus the latency, with the nominal P_I" begin
        (; decision, plans, source, upper_bound, merged) = run.record
        @test (decision.t_ads, decision.P_I) == (t_star + latency, d.P_I)
        # One decision point per sample: no plan before the crossing, the rule's plan at it, none after.
        @test [r.tau for r in plans] == series.t[1:k_star]
        @test [r.status for r in plans] == [fill(:none, k_star - 1); :accepted]
        @test (source, upper_bound, merged) == (k_star, false, false)
        @test decision.t_ads - series.t[k_star - 1] <= interval + latency
        @test run.policy_state == 1
        @test last(filter(r -> r.step === :ads, run.record.segments)).t_end == t_star + latency
    end
end

@testset "PI24 (c): no sample reaches the threshold, the step ends at the upper bound t_ads_max with the initial plan's P_I [plan Sec. 2.4, rules 0, 4]" begin
    (; d, measurements, p) = driver_inputs()
    reference = bt_reference()
    (; series, i) = bt_ads_signal(reference.record, "y_out_L")
    # The feed's CO2 fraction, above every sample of the reference (precondition).
    threshold = p.operating.y_feed
    @test all(k -> series.available[i, k] && series.values[i, k] < threshold, eachindex(series.t))
    rule = BreakthroughRule(measurements; signal = "y_out_L", threshold, latency = 3.0)
    run = bt_run(rule)
    (; decision, plans, source, upper_bound) = run.record
    @test (decision.t_ads, decision.P_I) == (600.0, d.P_I)
    @test all(r -> r.status === :none, plans)
    # The initial plan's own stop is t_ads_max, so rule 4 does not move it (resolve_stop's
    # upper_bound flags a plan beyond the bound).
    @test (source, upper_bound) == (0, false)
    @test run.policy_state === nothing
    # The whole cycle is the reference's, bit for bit.
    @test identical(run.record, reference.record)
    @test identical(run.state, reference.state)
end

@testset "PI24 (d): the rule's constructor refuses an unknown signal, a threshold outside its range and a negative latency, naming value and unit [julia-code rules]" begin
    set = bt_set()
    refusal = function (f::Function)
        try
            f()
            return ""
        catch exception
            exception isa ArgumentError || rethrow()
            return exception.msg
        end
    end
    make = (; signal = "y_out_L", threshold = 0.075, latency = 3.0) -> BreakthroughRule(set; signal, threshold, latency)
    @test make() isa BreakthroughRule
    # A signal of the set by name, from its position-dependent signals too.
    @test make(; signal = "T@0.75", threshold = 320.0).signal == "T@0.75"
    @test occursin("\"y_out\"", refusal(() -> make(; signal = "y_out")))
    @test occursin("T@0.5", refusal(() -> make(; signal = "T@0.5", threshold = 320.0)))
    @test occursin("threshold = NaN", refusal(() -> make(; threshold = NaN)))
    @test occursin("threshold = Inf", refusal(() -> make(; threshold = Inf)))
    # A mole fraction outside [0, 1] (unit 1); a pressure or temperature not positive.
    @test occursin(r"threshold = 1\.5 .*\[0, 1\] \(dimensionless\)", refusal(() -> make(; threshold = 1.5)))
    @test occursin(r"threshold = -0\.1 .*\[0, 1\] \(dimensionless\)", refusal(() -> make(; threshold = -0.1)))
    @test occursin("threshold = 0.0 Pa", refusal(() -> make(; signal = "P@1.0", threshold = 0.0)))
    @test occursin("threshold = -1.0 K", refusal(() -> make(; signal = "T_w@0.25", threshold = -1.0)))
    @test make(; signal = "F_out_L", threshold = -1.0e-3).threshold == -1.0e-3
    @test occursin("threshold = Inf mol s⁻¹", refusal(() -> make(; signal = "F_out_L", threshold = Inf)))
    @test occursin("latency = -1.0 s", refusal(() -> make(; latency = -1.0)))
    @test occursin("latency = Inf s", refusal(() -> make(; latency = Inf)))
    @test make(; latency = 0.0).latency == 0.0
end

@testset "PI24 (e): decision points coarser than the sampling interval, so that tau falls after the crossing sample, are refused rather than stopping late [plan Sec. 2.4; question 25 (a)]" begin
    (; measurements) = driver_inputs()
    latency = 3.0
    reference = bt_reference()
    (; series, i) = bt_ads_signal(reference.record, "y_out_L")
    # The crossing sample of PI24 (b), with the threshold midway between it and the sample
    # before, so that round-off from the other segment ends cannot move the crossing.
    y_feed = driver_inputs().p.operating.y_feed
    k_star = findfirst(k -> series.available[i, k] && series.values[i, k] >= y_feed / 2, eachindex(series.t))
    @test k_star !== nothing && k_star > 1
    threshold = (series.values[i, k_star - 1] + series.values[i, k_star]) / 2
    @test series.values[i, k_star - 1] < threshold < series.values[i, k_star]
    t_star = series.t[k_star]
    interval = measurements.sampling_interval
    # Decision points every two sampling intervals, offset so that none is at t_star: the
    # first point after the crossing is t_star + interval (precondition: before the bound).
    start = rem(t_star, 2 * interval) == 0 ? interval : 2 * interval
    @test rem(t_star - start, 2 * interval) == interval
    @test t_star + interval + latency < 600.0
    rule = BreakthroughRule(measurements; signal = "y_out_L", threshold, latency)
    error = try
        bt_run(rule; start, interval = 2 * interval)
        nothing
    catch exception
        exception
    end
    @test error isa ArgumentError
    @test occursin("tau = $(t_star + interval) s", error.msg)
    @test occursin("at $(t_star) s", error.msg)
    @test occursin("interval $(interval) s", error.msg)
end

@testset "PI24 (f): the rule's initial plan follows the run's decision bounds, so a run with another t_ads_max ends there without a crossing [plan Sec. 2.4, rules 0, 4]" begin
    (; d, measurements, p) = driver_inputs()
    # A run whose bound, 40 s, is not the 600 s of bt_model: the rule cannot carry another.
    (; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance) = PLANT_NUMERICS
    o = p.operating
    model = cycle_model(
        p; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator = :fresh,
        bounds = DecisionBounds(o.t_ads / 2, 40.0, o.P_L, o.P_H),
    )
    (; feed, state0) = driver_inputs()
    timing = DecisionTiming(; start = 2.0, coarse = 2.0, fine = 2.0, window = 0.0, t_solve = 3.0, min_gap = 2.0^-6)
    rule = BreakthroughRule(measurements; signal = "y_out_L", threshold = o.y_feed, latency = 3.0)
    _, _, policy_state, record = run_cycle(
        model, state0, CyclePosition(1, :press, 0.0), rule, nothing;
        timing, feed = constant_feed(feed), t_run = 0.0, measurements, recording = Float64[], state_access = false,
    )
    @test (record.initial.t_ads, record.initial.P_I) == (40.0, d.P_I)
    @test (record.decision.t_ads, record.decision.P_I) == (40.0, d.P_I)
    @test policy_state === nothing
end
