# Test CL25 of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W24, question 3 (a)): the
# input pieces an observation carries, against the driver's own segment records and
# hand-written values, on the N = 10 models of the shared fixture's type. Every time,
# decision and feed value below is a test input, not a design value. Nothing is written.
using CO2CaptureAdsorptionModels
using Test

@isdefined(driver_fixtures) || include("driver_helpers.jl")

"""
    piece_of(segment::SegmentRecord) -> InputPiece

The input piece holding the step, times, decision and applied feed of `segment`.
"""
piece_of(segment::SegmentRecord) = InputPiece(segment.step, segment.t_start, segment.t_end, segment.decision, segment.feed_input)

"""
    inputs_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws; an empty string if it throws nothing.
"""
function inputs_refusal(f::Function)
    try
        f()
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

@testset "CL25: an observation's input pieces are the segments since the previous decision point, with the plan in force and the feed applied [closed-loop plan Sec. 2.2, question 3 (a); W24]" begin
    (; p, d, revision, every_point) = driver_fixtures()
    o = p.operating

    @testset "(a) a hold merged onto a recording point: the pieces carry the feed applied, as written by hand" begin
        # The rule-5 run of driver.jl (a hold 0.2 s into adsorption snapped to 0.15 s and
        # merged onto r_0 = 0.15 - 2^-7 s; the nominal plan at 8 s), with a scripted policy
        # that returns d at the first point, as SingleDecision(d) does, so that the
        # observation is kept.
        r_0 = 0.15 - 2.0^-7
        timing = single_decision_timing(; start = 8.0, t_solve = 2.0, min_gap = 2.0^-6)
        held = [FeedInput(0.15, o.v_feed), FeedInput(0.12, 0.9 * o.v_feed)]
        trajectory = table_feed([0.0, o.t_press + 0.2], [0.15, 0.12], [1.0, 0.9]; v_0 = o.v_feed, t_end = 100.0)
        run = driver_run(ScriptedPolicy(Dict(1 => d)), timing; feed = trajectory, recording = [r_0])
        observation = only(run.policy_state)
        @test observation.position == CyclePosition(1, :ads, 8.0)
        pieces = observation.inputs
        @test [(q.step, q.t_start, q.t_end) for q in pieces] == [(:press, 0.0, o.t_press), (:ads, 0.0, r_0), (:ads, r_0, 8.0)]
        @test [q.feed for q in pieces] == [held[1], held[1], held[2]]
        @test all(q -> (q.decision.t_ads, q.decision.P_I) == (d.t_ads, d.P_I), pieces)
    end

    # PI12's timing with `revised` at the first point, 2 s, in force from 4 s: the pieces
    # at the next point span both plans.
    (; timing, revised) = driver_fixtures()
    early = driver_run(ScriptedPolicy(Dict(1 => revised)), timing; feed = constant_feed(driver_inputs().feed))
    @test length(early.policy_state) >= 2
    second = early.policy_state[2].inputs
    @test [(q.t_start, q.t_end) for q in second] == [(2.0, 4.0), (4.0, early.policy_state[2].position.elapsed)]
    @test [(q.decision.t_ads, q.decision.P_I) for q in second] == [(d.t_ads, d.P_I), (revised.t_ads, revised.P_I)]

    @testset "(b) the pieces of all decision points, joined, are the segments up to the last decision time, none missing or repeated ($name)" for (name, run) in
        (("PI12's revision run", revision), ("PI12's every-point run", every_point), ("the revision at the first point", early))
        observations = run.policy_state
        taus = [q.position.elapsed for q in observations]
        @test issorted(taus) && length(taus) >= 2
        joined = reduce(vcat, [q.inputs for q in observations])
        before = filter(s -> s.step === :press || (s.step === :ads && s.t_end <= last(taus)), run.record.segments)
        @test length(joined) == length(before)
        @test length(joined) == length(before) && all(k -> identical(joined[k], piece_of(before[k])), eachindex(before))
        # Each observation's pieces end at its own decision time.
        @test all(k -> last(observations[k].inputs).t_end == taus[k], eachindex(taus))
    end

    @testset "(c) InputPiece refuses an unknown step and invalid times, naming the value in s" begin
        for (name, make, expected) in (
                ("an unknown step", () -> InputPiece(:purge, 0.0, 1.0, d, FeedInput(0.15, o.v_feed)), "unknown cycle step :purge"),
                ("a negative t_start", () -> InputPiece(:ads, -1.0, 1.0, d, FeedInput(0.15, o.v_feed)), "t_start must be non-negative and finite, got -1.0 s"),
                ("a non-finite t_start", () -> InputPiece(:ads, NaN, 1.0, d, FeedInput(0.15, o.v_feed)), "t_start must be non-negative and finite, got NaN s"),
                ("a non-finite t_end", () -> InputPiece(:ads, 0.0, Inf, d, FeedInput(0.15, o.v_feed)), "t_end must be finite, got Inf s"),
                ("t_end at t_start", () -> InputPiece(:ads, 2.0, 2.0, d, FeedInput(0.15, o.v_feed)), "duration must be positive, got 0.0 s"),
                ("t_end before t_start", () -> InputPiece(:ads, 2.0, 1.5, d, FeedInput(0.15, o.v_feed)), "duration must be positive, got -0.5 s"),
            )
            @testset "$name" begin
                @test occursin(expected, inputs_refusal(make))
            end
        end
        @test InputPiece(:ads, 0.0, 1.0, d, FeedInput(0.15, o.v_feed)) isa InputPiece{Float64}
    end
end
