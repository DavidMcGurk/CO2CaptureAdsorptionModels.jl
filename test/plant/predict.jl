# Tests PI30-PI32 and PI41 of docs/plans/mpc-interface-and-training-data.md, Sec. 4: the
# prediction function (W17, Sec. 2.9) against the plant's own cycles run by the driver
# (W7), on the N = 10 models of the shared fixture's type. Every expected value is the
# plant's run on the same model and numerics; the source is determinism, so comparisons
# are bitwise (`identical`, `bitwise_equal`). Every decision, time and feed value below is
# a test input, not a design value. Nothing is written.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: snap_to_grid
using Test

@isdefined(driver_fixtures) || include("driver_helpers.jl")

if !@isdefined(PREDICT_FIXTURES)
    const PREDICT_FIXTURES = Ref{Union{Nothing, NamedTuple}}(nothing)
end

"""
    zero_ledger() -> Ledger

The ledger of no segment, in Float64.
"""
zero_ledger() = Ledger(zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS)), zeros(length(CYCLE_STEPS)), zeros(length(CYCLE_STEPS)))

"""
    fold_ledgers(model::CycleModel, start::Ledger, segments::AbstractVector{<:SegmentRecord}) -> Ledger

`start` combined with the ledger of each of `segments` in turn, left to right, as the driver folds them.
"""
function fold_ledgers(model::CycleModel, start::Ledger, segments::AbstractVector{<:SegmentRecord})
    return foldl((ledger, segment) -> combine(ledger, segment_ledger(model, segment)), segments; init = start)
end

"""
    segments_after(record::CycleRecord, tau::Real) -> Vector{<:SegmentRecord}

The segments of `record` after the adsorption time `tau` (s): adsorption segments that start at or after it, then blowdown and evacuation.
"""
function segments_after(record::CycleRecord, tau::Real)
    return filter(s -> s.step in (:bd, :evac) || (s.step === :ads && s.t_start >= tau), record.segments)
end

"""
    segments_before(record::CycleRecord, tau::Real) -> Vector{<:SegmentRecord}

The segments of `record` before the adsorption time `tau` (s): pressurisation and the adsorption segments that end at or before it.
"""
function segments_before(record::CycleRecord, tau::Real)
    return filter(s -> s.step === :press || (s.step === :ads && s.t_end <= tau), record.segments)
end

"""
    layout(segments::AbstractVector{<:SegmentRecord}) -> Vector{Tuple{Symbol, Float64, Float64}}

`(step, t_start, t_end)` of each segment, s step-local.
"""
layout(segments::AbstractVector{<:SegmentRecord}) = [(s.step, Float64(s.t_start), Float64(s.t_end)) for s in segments]

"""
    point_at(record::CycleRecord, label::Symbol, elapsed::Real) -> RecordedPoint

The recorded point of `record` labelled `label` at the adsorption time `elapsed` (s); an error unless there is exactly one.
"""
function point_at(record::CycleRecord, label::Symbol, elapsed::Real)
    return only(filter(q -> q.label === label && q.position.elapsed == elapsed, record.points))
end

"""
    minus(a::Ledger, b::Ledger) -> Ledger

Entry-wise `a - b`: the wrong way of taking a tail from a full ledger, for the fold-order preconditions.
"""
minus(a::Ledger, b::Ledger) = Ledger(a.n .- b.n, a.E .- b.E, a.duration .- b.duration)

"""
    test_cycle(predicted::PredictedCycle, model::CycleModel, record::CycleRecord, tail::AbstractVector{<:SegmentRecord}) -> Nothing

The predicted cycle `predicted` against the plant's cycle `record` whose segments after
the prediction's start are `tail`: the segment layout and the feed applied over each
segment, the tail's ledger folded from zero, the cycle's ledger, the state, inventory and
mean temperatures at the cycle's end, the outcome and the position, bit for bit.
"""
function test_cycle(predicted::PredictedCycle, model::CycleModel, record::CycleRecord, tail::AbstractVector{<:SegmentRecord})
    finish = last(record.points)
    @test finish.label === :cycle_end
    @test layout(predicted.segments) == layout(tail)
    @test length(predicted.segments) == length(tail) &&
        all(k -> identical(predicted.segments[k].feed_input, tail[k].feed_input), eachindex(tail))
    @test identical(predicted.tail, fold_ledgers(model, zero_ledger(), tail))
    @test identical(predicted.ledger, record.ledger)
    @test bitwise_equal(predicted.state, finish.state)
    @test identical(predicted.inventory, finish.inventory)
    @test identical(predicted.temperatures, finish.temperatures)
    @test identical(predicted.outcome, cycle_outcome(record.ledger, model.p))
    @test predicted.position == finish.position == CyclePosition(record.cycle + 1, :press, 0.0)
    @test predicted.position.decision === nothing
    return nothing
end

"""
    test_fold_preconditions(model::CycleModel, record::CycleRecord, head::Ledger, tail::AbstractVector{<:SegmentRecord}) -> Nothing

That the fixture tells the driver's fold from two wrong ones: `combine(head, tail)` is not
the cycle's ledger, and the cycle's ledger minus `head` is not the tail's.
"""
function test_fold_preconditions(model::CycleModel, record::CycleRecord, head::Ledger, tail::AbstractVector{<:SegmentRecord})
    plant_tail = fold_ledgers(model, zero_ledger(), tail)
    @test !identical(combine(head, plant_tail), record.ledger)
    @test !identical(minus(record.ledger, head), plant_tail)
    return nothing
end

"""
    predict_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws; an empty string if it throws nothing.
"""
function predict_refusal(f::Function)
    try
        f()
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

"""
    predict_fixtures() -> NamedTuple

`driver_fixtures()` and the prediction tests' own plant runs: `mid`, PI23's run with the
nominal plan at 8 s; `off_grid`, a precommitted 11.1 s adsorption with a recording time
at 2.3 s; `table`, PI12's timing under the table trajectory `trajectory` with the
recording time `r`; the next cycle's decision `next`. Built on the first call, then
returned from memory.
"""
function predict_fixtures()
    if PREDICT_FIXTURES[] === nothing
        fixtures = driver_fixtures()
        (; p, d, feed, revised, timing) = fixtures
        o = p.operating
        min_gap = timing.min_gap
        constant = constant_feed(feed)
        mid = driver_run(SingleDecision(d), single_decision_timing(; start = 8.0, t_solve = 2.0, min_gap); feed = constant)
        off_grid = driver_run(
            PrecommittedPolicy(CycleDecision(11.1, o.P_I)), no_decision_timing(; min_gap); feed = constant, recording = [2.3],
        )
        # The table run: cycle 1 starts at the run time t_0 = 0.129 s, chosen so that
        # run-time sums are inexact where it matters (asserted in PI30 (g)); decision points
        # at 0, 4 and 8 s (PI12's intervals from 0 s), the plan `revised` at 4 s, in force
        # from 6 s, and a recording time r = 0.15 - 2^-7 s. Holds, run time from each step's
        # start as the driver accumulates it: (4) 0.2 s into adsorption, snapped to the grid
        # point 0.15 s, 2^-7 s (< min_gap) after r and so merged onto it (in the doubling
        # region of the grid, where the step after r keeps the growth limit); (1) 3.2 s,
        # before the decision point at 4 s; (3) 5.37 s, off the grid; (2) 8.5 s, within
        # max_dt after the decision point at 8 s, snapped onto it; (7) exactly 10 s, whose
        # step-local time the driver computes 2 ulp below 10 s and so snaps to 9 s; (5)
        # 5.3 s into blowdown; (6) 7.4 s into evacuation; then 4.3 s into cycle 2's
        # pressurisation and 5.4 s into its adsorption (PI32 (b), under `next`).
        next = CycleDecision(o.t_ads + 2.0, 1.25 * o.P_I)
        r = 0.15 - 2.0^-7
        t_0 = 0.129
        t_ads = t_0 + o.t_press
        t_bd = t_ads + revised.t_ads
        t_evac = t_bd + o.t_bd
        t_cycle_2 = t_evac + o.t_evac
        t = [
            0.0, t_ads + 0.2, t_ads + 3.2, t_ads + 5.37, t_ads + 8.5, t_ads + 10.0, t_bd + 5.3, t_evac + 7.4,
            t_cycle_2 + 4.3, t_cycle_2 + o.t_press + 5.4,
        ]
        y_feed = [0.15, 0.12, 0.18, 0.14, 0.16, 0.2, 0.13, 0.17, 0.11, 0.19]
        factor = [1.0, 0.9, 1.1, 0.95, 1.05, 0.8, 0.85, 1.0, 0.9, 1.1]
        trajectory = table_feed(t, y_feed, factor; v_0 = o.v_feed, t_end = t_cycle_2 + o.t_press + next.t_ads + o.t_bd + o.t_evac + 10.0)
        table_timing = DecisionTiming(; start = 0.0, coarse = 4.0, fine = 2.0, window = 3.0, t_solve = 2.0, min_gap)
        table = driver_run(ScriptedPolicy(Dict(2 => revised)), table_timing; feed = trajectory, recording = [r], t_run = t_0)
        PREDICT_FIXTURES[] = (; fixtures..., min_gap, mid, off_grid, next, r, trajectory, table)
    end
    return PREDICT_FIXTURES[]
end

@testset "PI30: the prediction from the plant's own state against the plant's cycle, bit for bit [plan Sec. 2.9; determinism]" begin
    (; p, d, feed, model, revised, revision, fixed_run, mid, off_grid, r, trajectory, table, min_gap) =
        (; predict_fixtures()..., fixed_run = fixed_nominal_run())
    o = p.operating
    record = revision.record

    @testset "(a) from tau = 6 s, head from the observation, the plant's boundaries [8, 9] s" begin
        observation = revision.policy_state[2]
        @test observation.position == CyclePosition(1, :ads, 6.0)
        head = observation.ledger
        before = segments_before(record, 6.0)
        @test layout(before) == [(:press, 0.0, o.t_press), (:ads, 0.0, 2.0), (:ads, 2.0, 6.0)]
        @test identical(head, fold_ledgers(model, zero_ledger(), before))
        tail = segments_after(record, 6.0)
        boundaries = [s.t_end for s in tail if s.step === :ads && s.t_end < record.decision.t_ads]
        @test boundaries == [8.0, 9.0]
        test_fold_preconditions(model, record, head, tail)
        prediction = predict_cycle(model, observation.state, observation.position, head, revised, feed; boundaries)
        @test prediction.next === nothing
        @test prediction.cycle.t_run_end === nothing
        test_cycle(prediction.cycle, model, record, tail)
    end

    @testset "(b) from tau = 2 s, boundaries [6, 8, 9] s" begin
        observation = revision.policy_state[1]
        @test observation.position == CyclePosition(1, :ads, 2.0)
        head = observation.ledger
        @test identical(head, fold_ledgers(model, zero_ledger(), segments_before(record, 2.0)))
        tail = segments_after(record, 2.0)
        test_fold_preconditions(model, record, head, tail)
        prediction = predict_cycle(model, observation.state, observation.position, head, revised, feed; boundaries = [6.0, 8.0, 9.0])
        test_cycle(prediction.cycle, model, record, tail)
    end

    @testset "(c) from the start of the cycle, zero head, default boundaries: the fixed nominal run" begin
        (; state0) = driver_inputs()
        @test length(fixed_run.record.segments) == length(CYCLE_STEPS)
        prediction = predict_cycle(model, state0, CyclePosition(1, :press, 0.0), zero_ledger(), d, feed)
        test_cycle(prediction.cycle, model, fixed_run.record, fixed_run.record.segments)
    end

    @testset "(d) from the start of the cycle, boundaries [8, 10] s in adsorption: PI23's mid-adsorption run" begin
        (; state0) = driver_inputs()
        @test layout(mid.record.segments)[1:4] == [(:press, 0.0, o.t_press), (:ads, 0.0, 8.0), (:ads, 8.0, 10.0), (:ads, 10.0, o.t_ads)]
        prediction = predict_cycle(model, state0, CyclePosition(1, :press, 0.0), zero_ledger(), d, feed; boundaries = [8.0, 10.0])
        test_cycle(prediction.cycle, model, mid.record, mid.record.segments)
    end

    @testset "(e) t_ads = 11.1 s predicted from a recording point at 2.3 s: the step ends exactly at t_ads" begin
        decision = CycleDecision(11.1, o.P_I)
        # Precondition: elapsed + (t_ads - elapsed) is not t_ads in Float64, so a duration
        # added to the elapsed time would not end the step where the plant ends it.
        @test 2.3 + (11.1 - 2.3) != 11.1
        @test model.bounds.t_ads_min <= decision.t_ads <= model.bounds.t_ads_max
        point = point_at(off_grid.record, :recording, 2.3)
        before = segments_before(off_grid.record, 2.3)
        tail = segments_after(off_grid.record, 2.3)
        @test layout(before) == [(:press, 0.0, o.t_press), (:ads, 0.0, 2.3)]
        @test layout(tail)[1] == (:ads, 2.3, 11.1)
        head = fold_ledgers(model, zero_ledger(), before)
        # Only the second fold-order precondition applies: with one adsorption segment in
        # the tail, combine(head, tail) adds the same terms in the same order as the driver.
        @test !identical(minus(off_grid.record.ledger, head), fold_ledgers(model, zero_ledger(), tail))
        prediction = predict_cycle(model, point.state, point.position, head, decision, feed)
        test_cycle(prediction.cycle, model, off_grid.record, tail)
    end

    @testset "(f) reported: from tau = 6 s with default boundaries (one adsorption segment) against the plant" begin
        observation = revision.policy_state[2]
        tail = segments_after(record, 6.0)
        prediction = predict_cycle(model, observation.state, observation.position, observation.ledger, revised, feed)
        @test layout(prediction.cycle.segments)[1] == (:ads, 6.0, revised.t_ads)
        # Precondition of (a) and (b): the boundaries change the result, so ignoring them can fail.
        @test !identical(prediction.cycle.tail, fold_ledgers(model, zero_ledger(), tail))
        realised, predicted = cycle_outcome(record.ledger, p), prediction.cycle.outcome
        @info "PI30 (f): one-segment prediction minus the plant (reported, no threshold)" Pu = predicted.Pu - realised.Pu Re =
            predicted.Re - realised.Re beta = predicted.beta - realised.beta
    end

    @testset "(g) a piecewise-constant forecast equal to the plant's table trajectory, from tau = 0, 4 and 8 s" begin
        record_g = table.record
        t_step = record_g.t_run + o.t_press
        # Preconditions: run times are inexact, so neither the step start rebuilt from a
        # position's run time nor the cycle's end summed from t_0 is the driver's; hold (3)
        # is off the grid and hold (7) is snapped to 9 s; the plant's adsorption layout and
        # feeds, with hold (4) merged onto r, hold (1) in force at 4 s, hold (2) from 8 s
        # and hold (7) from 9 s.
        @test (t_step + 4.0) - 4.0 != t_step && (t_step + 8.0) - 8.0 != t_step
        @test point_at(record_g, :decision, 4.0).t_run === t_step + 4.0
        @test record_g.t_run + (o.t_press + revised.t_ads + o.t_bd + o.t_evac) != record_g.t_run_end
        @test snap_to_grid(trajectory.t[4] - t_step, model.numerics) != trajectory.t[4] - t_step
        @test snap_to_grid(trajectory.t[6] - t_step, model.numerics) == 9.0
        @test [(q.tau, q.status) for q in record_g.plans] == [(0.0, :none), (4.0, :accepted), (8.0, :none)]
        ads = filter(s -> s.step === :ads, record_g.segments)
        @test [(s.t_start, s.t_end) for s in ads] ==
            [(0.0, r), (r, 3.0), (3.0, 4.0), (4.0, 5.0), (5.0, 6.0), (6.0, 8.0), (8.0, 9.0), (9.0, revised.t_ads)]
        held(k::Integer) = FeedInput(trajectory.y_feed[k], trajectory.flow_factor[k] * trajectory.v_0)
        @test [s.feed_input for s in ads] == [held(1), held(2), held(3), held(3), held(4), held(4), held(5), held(6)]
        @test layout(filter(s -> s.step in (:bd, :evac), record_g.segments)) ==
            [(:bd, 0.0, 5.0), (:bd, 5.0, o.t_bd), (:evac, 0.0, 7.0), (:evac, 7.0, o.t_evac)]
        for (k, tau, boundaries) in ((1, 0.0, [r, 4.0, 6.0, 8.0]), (2, 4.0, [6.0, 8.0]), (3, 8.0, Float64[]))
            @testset "from tau = $tau s" begin
                observation = table.policy_state[k]
                @test observation.position == CyclePosition(1, :ads, tau)
                tail = segments_after(record_g, tau)
                copied = deepcopy(trajectory)
                prediction = predict_cycle(
                    model, observation.state, observation.position, observation.ledger, revised, trajectory;
                    boundaries, t_run = record_g.t_run, min_gap,
                )
                @test identical(trajectory, copied)
                test_cycle(prediction.cycle, model, record_g, tail)
                @test prediction.cycle.t_run_end === record_g.t_run_end
            end
        end
    end

    @testset "(h) a one-hold FeedTrajectory against the same call with its FeedInput" begin
        observation = revision.policy_state[2]
        t_run = record.t_run
        args = (model, observation.state, observation.position, observation.ledger, revised)
        constant = predict_cycle(args..., feed; boundaries = [8.0, 9.0])
        piecewise = predict_cycle(args..., constant_feed(feed); boundaries = [8.0, 9.0], t_run, min_gap)
        for name in (:segments, :tail, :ledger, :outcome, :position, :inventory, :temperatures)
            @test identical(getfield(piecewise.cycle, name), getfield(constant.cycle, name))
        end
        @test bitwise_equal(piecewise.cycle.state, constant.cycle.state)
    end
end

@testset "PI31: the prediction has no hidden state [plan Sec. 2.9; determinism]" begin
    (; p, feed, model, revised, revision) = predict_fixtures()
    o = p.operating
    observation = revision.policy_state[2]
    (; state, position, ledger) = observation
    other = CycleDecision(o.t_ads + 2.0, 1.25 * o.P_I)

    @testset "(a) called twice: the same result, the inputs unchanged" begin
        state_copy, position_copy, head_copy, boundaries = deepcopy(state), deepcopy(position), deepcopy(ledger), [8.0, 9.0]
        first_call = predict_cycle(model, state, position, ledger, revised, feed; boundaries)
        second_call = predict_cycle(model, state, position, ledger, revised, feed; boundaries)
        @test identical(first_call, second_call)
        @test bitwise_equal(state, state_copy)
        @test identical(position, position_copy)
        @test identical(ledger, head_copy)
        @test boundaries == [8.0, 9.0]
    end

    @testset "(b) A, B, A on one model ($simulator simulator)" for simulator in (:fresh, :reused)
        shared = plant_model(; simulator)
        call = (m::CycleModel, decision::CycleDecision) -> predict_cycle(m, state, position, ledger, decision, feed; boundaries = [8.0])
        a_1 = call(shared, revised)
        b = call(shared, other)
        a_2 = call(shared, revised)
        @test identical(a_1, a_2)
        @test identical(b, call(plant_model(; simulator), other))
        @test !identical(a_1.cycle.ledger, b.cycle.ledger)
    end

    @testset "(c) type-stable for cycles = 1 and 2, with one result type" begin
        one_cycle = @inferred predict_cycle(model, state, position, ledger, revised, feed; boundaries = [8.0, 9.0])
        two_cycles = @inferred predict_cycle(model, state, position, ledger, revised, feed; boundaries = [8.0, 9.0], cycles = 2, next_decision = other)
        @test typeof(one_cycle) === typeof(two_cycles)
        (; table, trajectory, min_gap) = predict_fixtures()
        at_4 = table.policy_state[2]
        piecewise = @inferred predict_cycle(
            model, at_4.state, at_4.position, at_4.ledger, revised, trajectory;
            boundaries = [6.0, 8.0], t_run = table.record.t_run, min_gap, cycles = 2, next_decision = other,
        )
        @test piecewise.next.t_run_end isa Float64
    end
end

"""
    driver_next_cycle(model::CycleModel, previous::NamedTuple, next::CycleDecision, feed::FeedTrajectory, min_gap::Real) -> NamedTuple

`(; state, position, record)` of the driver's cycle after the run `previous` under
`PrecommittedPolicy(next)`, with no decision point, on `feed` from `previous`'s end run
time, with `driver_inputs`' measurements.
"""
function driver_next_cycle(model::CycleModel, previous::NamedTuple, next::CycleDecision, feed::FeedTrajectory, min_gap::Real)
    state, position, _, record = run_cycle(
        model, previous.state, previous.position, PrecommittedPolicy(next), nothing;
        timing = no_decision_timing(; min_gap), feed, t_run = previous.record.t_run_end,
        measurements = driver_inputs().measurements, recording = Float64[], state_access = true,
    )
    return (; state, position, record)
end

@testset "PI32: cycles = 2 against the driver's next cycle under next_decision [plan Sec. 2.9; determinism]" begin
    (; p, feed, model, revised, revision, next, trajectory, table, min_gap) = predict_fixtures()
    o = p.operating
    @test next != revised && next != nominal_decision(p)

    @testset "(a) constant feed, from tau = 6 s" begin
        observation = revision.policy_state[2]
        second = driver_next_cycle(model, revision, next, constant_feed(feed), min_gap)
        @test length(second.record.segments) == length(CYCLE_STEPS)
        one = predict_cycle(model, observation.state, observation.position, observation.ledger, revised, feed; boundaries = [8.0, 9.0])
        two = predict_cycle(
            model, observation.state, observation.position, observation.ledger, revised, feed;
            boundaries = [8.0, 9.0], cycles = 2, next_decision = next,
        )
        @test identical(two.cycle, one.cycle)
        test_cycle(two.next, model, second.record, second.record.segments)
        @test two.next.position == CyclePosition(3, :press, 0.0)
    end

    @testset "(b) the table trajectory, holds in cycle 2's pressurisation and adsorption" begin
        observation = table.policy_state[2]
        @test observation.position == CyclePosition(1, :ads, 4.0)
        second = driver_next_cycle(model, table, next, trajectory, min_gap)
        @test layout(second.record.segments) ==
            [(:press, 0.0, 4.0), (:press, 4.0, o.t_press), (:ads, 0.0, 5.0), (:ads, 5.0, next.t_ads), (:bd, 0.0, o.t_bd), (:evac, 0.0, o.t_evac)]
        two = predict_cycle(
            model, observation.state, observation.position, observation.ledger, revised, trajectory;
            boundaries = [6.0, 8.0], cycles = 2, next_decision = next, t_run = table.record.t_run, min_gap,
        )
        test_cycle(two.cycle, model, table.record, segments_after(table.record, 4.0))
        test_cycle(two.next, model, second.record, second.record.segments)
        @test two.cycle.t_run_end === table.record.t_run_end === second.record.t_run
        @test two.next.t_run_end === second.record.t_run_end
    end
end

@testset "PI41: predict_cycle refuses invalid inputs before simulating [plan Sec. 2.9]" begin
    (; p, feed, revised, revision, next, trajectory, table, min_gap, state0) = (; predict_fixtures()..., state0 = driver_inputs().state0)
    o = p.operating
    rows = NamedTuple[]
    model = plant_model(; post_ministep_hook = recording_hook(rows))
    observation = revision.policy_state[2]
    (; state, position, ledger) = observation
    t_run = revision.record.t_run
    base = (; position, decision = revised, feed, kwargs = (; boundaries = [8.0, 9.0]))
    call = (c::NamedTuple) -> () -> predict_cycle(model, state, c.position, ledger, c.decision, c.feed; c.kwargs...)
    short = table_feed(trajectory.t[1:8], trajectory.y_feed[1:8], trajectory.flow_factor[1:8]; v_0 = trajectory.v_0, t_end = revision.record.t_run_end - 1.0)
    cases = [
        ("a position in blowdown", (; base..., position = CyclePosition(1, :bd, 3.0), kwargs = (;)), "pressurisation or adsorption, got step bd"),
        ("a position in evacuation", (; base..., position = CyclePosition(1, :evac, 3.0), kwargs = (;)), "pressurisation or adsorption, got step evac"),
        ("a position at the end of pressurisation", (; base..., position = CyclePosition(1, :press, o.t_press), kwargs = (;)), "elapsed = $(o.t_press) s is not before t_press = $(o.t_press) s"),
        ("a decision above the t_ads bound", (; base..., decision = CycleDecision(2 * o.t_ads + 1.0, o.P_I), kwargs = (;)), "t_ads = $(2 * o.t_ads + 1.0) s is above t_ads_max"),
        ("a next_decision above P_H", (; base..., kwargs = (; base.kwargs..., cycles = 2, next_decision = CycleDecision(o.t_ads, 2 * o.P_H))), "P_I = $(2 * o.P_H) Pa is above P_H"),
        ("t_ads equal to the adsorption time elapsed", (; base..., position = CyclePosition(1, :ads, revised.t_ads), kwargs = (;)), "t_ads = $(revised.t_ads) s is not after the adsorption time elapsed = $(revised.t_ads) s"),
        ("t_ads below the adsorption time elapsed", (; base..., position = CyclePosition(1, :ads, revised.t_ads + 1.0), kwargs = (;)), "t_ads = $(revised.t_ads) s is not after the adsorption time elapsed = $(revised.t_ads + 1.0) s"),
        ("boundaries decreasing", (; base..., kwargs = (; boundaries = [9.0, 8.0])), "boundaries must increase strictly within (6.0 s, $(revised.t_ads) s), got [9.0, 8.0] s"),
        ("boundaries repeated", (; base..., kwargs = (; boundaries = [8.0, 8.0])), "got [8.0, 8.0] s"),
        ("a boundary at the adsorption time elapsed", (; base..., kwargs = (; boundaries = [6.0, 8.0])), "within (6.0 s, $(revised.t_ads) s), got [6.0, 8.0] s"),
        ("a boundary before the adsorption time elapsed", (; base..., kwargs = (; boundaries = [5.0])), "within (6.0 s, $(revised.t_ads) s), got [5.0] s"),
        ("a boundary at t_ads", (; base..., kwargs = (; boundaries = [8.0, revised.t_ads])), "within (6.0 s, $(revised.t_ads) s), got [8.0, $(revised.t_ads)] s"),
        ("a boundary after t_ads", (; base..., kwargs = (; boundaries = [revised.t_ads + 1.0])), "within (6.0 s, $(revised.t_ads) s), got [$(revised.t_ads + 1.0)] s"),
        ("a boundary at 0 s from pressurisation", (; base..., position = CyclePosition(1, :press, 0.0), kwargs = (; boundaries = [0.0])), "within (0.0 s, $(revised.t_ads) s), got [0.0] s"),
        ("a non-finite boundary", (; base..., kwargs = (; boundaries = [NaN])), "within (6.0 s, $(revised.t_ads) s), got [NaN] s"),
        ("boundaries of an abstract number type", (; base..., kwargs = (; boundaries = Real[8.0])), "must be concrete, got Real"),
        ("cycles = 0", (; base..., kwargs = (; base.kwargs..., cycles = 0)), "cycles must be 1 or 2, got 0"),
        ("cycles = 3", (; base..., kwargs = (; base.kwargs..., cycles = 3, next_decision = next)), "cycles must be 1 or 2, got 3"),
        ("cycles = 2 without next_decision", (; base..., kwargs = (; base.kwargs..., cycles = 2)), "cycles = 2 needs next_decision"),
        ("next_decision with cycles = 1", (; base..., kwargs = (; base.kwargs..., next_decision = next)), "next_decision is given with cycles = 1"),
        ("a forecast ending before the cycle", (; base..., feed = short, kwargs = (; base.kwargs..., t_run, min_gap)), "feed forecast ends at t_end = $(short.t_end) s, before the end of the prediction at $(revision.record.t_run_end) s"),
        ("a forecast ending before the cycle, from pressurisation", (; base..., position = CyclePosition(1, :press, 0.0), feed = short, kwargs = (; t_run, min_gap)), "feed forecast ends at t_end = $(short.t_end) s, before the end of the prediction at $(revision.record.t_run_end) s"),
        ("a forecast ending before the second cycle", (; base..., feed = trajectory, kwargs = (; base.kwargs..., t_run, min_gap, cycles = 2, next_decision = CycleDecision(2 * o.t_ads, o.P_I))), "feed forecast ends at t_end = $(trajectory.t_end) s"),
        ("a FeedTrajectory without t_run", (; base..., feed = trajectory, kwargs = (; base.kwargs..., min_gap)), "a FeedTrajectory needs t_run"),
        ("a FeedTrajectory without min_gap", (; base..., feed = trajectory, kwargs = (; base.kwargs..., t_run)), "a FeedTrajectory needs min_gap"),
        ("t_run with a FeedInput", (; base..., kwargs = (; base.kwargs..., t_run = 3.5)), "t_run is given with a FeedInput, got 3.5 s"),
        ("min_gap with a FeedInput", (; base..., kwargs = (; base.kwargs..., min_gap = 0.25)), "min_gap is given with a FeedInput, got 0.25 s"),
        ("t_run negative", (; base..., feed = trajectory, kwargs = (; base.kwargs..., t_run = -1.0, min_gap)), "t_run = -1.0 s, the run time of the cycle's start, must be non-negative and finite"),
        ("t_run infinite", (; base..., feed = trajectory, kwargs = (; base.kwargs..., t_run = Inf, min_gap)), "t_run = Inf s"),
        ("t_run NaN", (; base..., feed = trajectory, kwargs = (; base.kwargs..., t_run = NaN, min_gap)), "t_run = NaN s"),
        ("min_gap negative", (; base..., feed = trajectory, kwargs = (; base.kwargs..., t_run, min_gap = -1.0)), "min_gap must be non-negative and finite, got -1.0 s"),
        ("min_gap infinite", (; base..., feed = trajectory, kwargs = (; base.kwargs..., t_run, min_gap = Inf)), "min_gap must be non-negative and finite, got Inf s"),
    ]
    # Precondition of the second forecast case: cycle 2 under t_ads = 2 t_ads_nominal ends after the trajectory.
    @test revision.record.t_run_end + o.t_press + 2 * o.t_ads + o.t_bd + o.t_evac > trajectory.t_end
    for (name, c, expected) in cases
        @testset "$name" begin
            empty!(rows)
            message = predict_refusal(call(c))
            @test occursin(expected, message)
            @test isempty(rows)
        end
    end

    @testset "accepted: empty boundaries; a forecast ending exactly at the cycle's end with min_gap 0; a boundary below the pressurisation time elapsed" begin
        empty!(rows)
        @test predict_cycle(model, state, position, ledger, revised, feed; boundaries = Float64[]) isa CyclePrediction
        # Positive control: the hook records the prediction's ministeps.
        @test !isempty(rows)
        exact = table_feed(short.t, short.y_feed, short.flow_factor; v_0 = short.v_0, t_end = revision.record.t_run_end)
        @test predict_cycle(model, state, position, ledger, revised, exact; t_run, min_gap = 0.0) isa CyclePrediction
        state_press, position_press, _ = advance(model, state0, CyclePosition(1, :press, 0.0), 10.0, revised, feed)
        @test position_press == CyclePosition(1, :press, 10.0)
        @test predict_cycle(model, state_press, position_press, zero_ledger(), revised, feed; boundaries = [5.0]) isa CyclePrediction
    end
end
