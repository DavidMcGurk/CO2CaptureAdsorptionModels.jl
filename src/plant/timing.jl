# Plant interface, W6: the decision protocol of plan Sec. 2.4 (rules 0-5, confirmed by
# question 11) as pure functions, testable without a simulation. Every time is local to
# the adsorption step, s (0 at the end of pressurisation).

"""
    DecisionTiming{V <: Real}

When decisions are taken inside the adsorption step: `points` is `:none` (fixed
operation), `:single` (one decision point at `start`) or `:repeated` (re-planning); the
first decision time `start` (s), the `coarse` and `fine` intervals between decision
points (s), the `window` (s) within which the stop of the latest accepted plan switches
to the fine interval, the solve time `t_solve` (s) a plan takes to compute, and the minimum
spacing `min_gap` (s) of segment boundaries (rule 5). Fields a kind does not use hold
zero and are not read. Plan Sec. 2.4.

    DecisionTiming(; start::Real, coarse::Real, fine::Real, window::Real, t_solve::Real, min_gap::Real) -> DecisionTiming

Repeated re-planning. `ArgumentError` naming the key and its value in s for a value
that is not finite, a negative `start`, `window`, `t_solve` or `min_gap`, and a `coarse`
or `fine` that is not positive.
"""
struct DecisionTiming{V <: Real}
    points::Symbol
    start::V
    coarse::V
    fine::V
    window::V
    t_solve::V
    min_gap::V
    function DecisionTiming{V}(
            points::Symbol, start::Real, coarse::Real, fine::Real, window::Real, t_solve::Real, min_gap::Real,
        ) where {V <: Real}
        points in (:none, :single, :repeated) ||
            throw(ArgumentError("points must be :none, :single or :repeated, got $(repr(points))"))
        for (name, value) in ((:start, start), (:window, window), (:t_solve, t_solve), (:min_gap, min_gap))
            isfinite(value) && value >= 0 ||
                throw(ArgumentError("$name must be non-negative and finite, got $(with_unit(value, "s"))"))
        end
        if points === :repeated
            require_positive_finite(:coarse, coarse, "s")
            require_positive_finite(:fine, fine, "s")
        end
        return new{V}(points, start, coarse, fine, window, t_solve, min_gap)
    end
end

function DecisionTiming(; start::Real, coarse::Real, fine::Real, window::Real, t_solve::Real, min_gap::Real)
    V = promote_type(typeof(start), typeof(coarse), typeof(fine), typeof(window), typeof(t_solve), typeof(min_gap))
    return DecisionTiming{V}(:repeated, start, coarse, fine, window, t_solve, min_gap)
end

"""
    single_decision_timing(; start::Real, t_solve::Real, min_gap::Real) -> DecisionTiming

One decision point at `start` (s) with the `t_solve` (s) and the boundary spacing
`min_gap` (s); errors as `DecisionTiming`.
"""
function single_decision_timing(; start::Real, t_solve::Real, min_gap::Real)
    V = promote_type(typeof(start), typeof(t_solve), typeof(min_gap))
    return DecisionTiming{V}(:single, start, zero(V), zero(V), zero(V), t_solve, min_gap)
end

"""
    no_decision_timing(; min_gap::Real) -> DecisionTiming

No decision point (fixed operation under the initial plan), with the boundary spacing
`min_gap` (s); errors as `DecisionTiming`.
"""
function no_decision_timing(; min_gap::Real)
    V = typeof(min_gap)
    return DecisionTiming{V}(:none, zero(V), zero(V), zero(V), zero(V), zero(V), min_gap)
end

"""
    on_step_grid(t::Real; max_dt::Real, first_dt::Real, min_dt::Real) -> Bool

Whether the step-local time `t` (s) is 0 or a report-step end of a step from 0 under
layout P3 (`step_grid` with these numerics, s), compared exactly.
"""
function on_step_grid(t::Real; max_dt::Real, first_dt::Real, min_dt::Real)
    iszero(t) && return true
    return t in step_grid(zero(t), t + 2 * max_dt; max_dt, first_dt, min_dt)
end

"""
    is_multiple(t::Real, step::Real) -> Bool

Whether `t` (s) is an integer multiple of `step` (s), exactly in floating point.
"""
is_multiple(t::Real, step::Real) = isinteger(t / step) && t == round(t / step) * step

"""
    smallest_grid_step(max_dt::Real, first_dt::Real, min_dt::Real) -> Real

The shortest distance (s) between neighbouring points of the step grid of layout P3 from
0 (`step_grid` with these numerics, s), 0 included. Errors of `check_numerics`.
"""
function smallest_grid_step(max_dt::Real, first_dt::Real, min_dt::Real)
    # The doubling points end below 2 max_dt, so the grid up to 4 max_dt holds every
    # distinct spacing; later points are max_dt apart.
    grid = step_grid(zero(max_dt), 4 * max_dt; max_dt, first_dt, min_dt)
    return minimum(diff([zero(eltype(grid)); grid]))
end

"""
    check_timing(timing::DecisionTiming; max_dt::Real, first_dt::Real, min_dt::Real) -> DecisionTiming

`timing`, or an `ArgumentError` naming the value in s, unless its segment boundaries lie
on the step grid of layout P3 with these numerics (s) and rule 5 cannot merge two of its
points: `min_gap` is smaller than the grid's smallest step (`smallest_grid_step`), for
every kind; `start` is 0 or a grid point, and so is the first effect time
`start + t_solve`; for `:repeated`, `coarse`, `fine` and `t_solve` are integer multiples
of `max_dt`, and `start + fine` and `start + coarse` are grid points and multiples of
`max_dt`, so that every later decision time and effect time is one. With the step ends
on the grid too, a feed change snapped to the grid is then never merged onto an earlier
boundary, and applies at most one report step (`max_dt`) early (D012). Errors of
`check_numerics` first. Plan Sec. 2.4, rules 1 and 5; Sec. 2.3; D012.
"""
function check_timing(timing::DecisionTiming; max_dt::Real, first_dt::Real, min_dt::Real)
    check_numerics(max_dt, first_dt, min_dt)
    smallest = smallest_grid_step(max_dt, first_dt, min_dt)
    timing.min_gap < smallest || throw(
        ArgumentError(
            "min_gap = $(with_unit(timing.min_gap, "s")) must be smaller than the smallest step of the step grid, " *
                "$(with_unit(smallest, "s")), so that rule 5 merges no two grid points",
        ),
    )
    timing.points === :none && return timing
    on_step_grid(timing.start; max_dt, first_dt, min_dt) ||
        throw(ArgumentError("start = $(with_unit(timing.start, "s")) is not a point of the step grid"))
    effect = earliest_stop(timing, timing.start)
    on_step_grid(effect; max_dt, first_dt, min_dt) || throw(
        ArgumentError(
            "the effect time start + t_solve = $(with_unit(effect, "s")) (t_solve = $(with_unit(timing.t_solve, "s"))) " *
                "is not a point of the step grid",
        ),
    )
    timing.points === :single && return timing
    is_multiple(timing.t_solve, max_dt) || throw(
        ArgumentError(
            "t_solve = $(with_unit(timing.t_solve, "s")) is not a multiple of max_dt = $(with_unit(max_dt, "s")), " *
                "so the later effect times tau + t_solve are not on the step grid",
        ),
    )
    for (name, interval) in ((:fine, timing.fine), (:coarse, timing.coarse))
        is_multiple(interval, max_dt) || throw(
            ArgumentError("$name = $(with_unit(interval, "s")) is not a multiple of max_dt = $(with_unit(max_dt, "s"))"),
        )
        t = timing.start + interval
        is_multiple(t, max_dt) && on_step_grid(t; max_dt, first_dt, min_dt) || throw(
            ArgumentError(
                "start + $name = $(with_unit(t, "s")) is not a multiple of max_dt = $(with_unit(max_dt, "s")) " *
                    "on the step grid",
            ),
        )
    end
    return timing
end

"""
    check_closed_loop_timing(timing::DecisionTiming) -> DecisionTiming

`timing`, or an `ArgumentError` naming the interval and `t_solve` in s if re-planning
(`:repeated`) has `fine < t_solve` or `coarse < t_solve`. With both at least `t_solve`,
each decision point is at least `t_solve` after the one before, so at most one decision is
in flight and the policy state and next decision time depend only on plans already in
force. `:single` and `:none` are accepted. Closed-loop plan Sec. 2.1, question 1 (a).
"""
function check_closed_loop_timing(timing::DecisionTiming)
    timing.points === :repeated || return timing
    for (name, interval) in ((:fine, timing.fine), (:coarse, timing.coarse))
        interval >= timing.t_solve || throw(
            ArgumentError(
                "closed-loop runs need $name >= t_solve, got $name = $(with_unit(interval, "s")) " *
                    "and t_solve = $(with_unit(timing.t_solve, "s"))",
            ),
        )
    end
    return timing
end

"""
    check_causal(timing::DecisionTiming, tau::Real, returned::AbstractVector{<:Real}; delays::Union{Nothing, AbstractVector{<:Real}} = nothing) -> Nothing

`nothing`, or an `ArgumentError` naming `tau_prev + t_solve` and `tau` (s) if the decision
point `tau` (s) is earlier than `tau_prev + t_solve` for any earlier decision point
`tau_prev` in `returned` (s) of the same cycle: the decision computed at `tau_prev` would
still be running at `tau`. With `delays` (s), one per entry of `returned`, the modelled
delays d_prev of question 2 (d), the check is `tau_prev + d_prev ≤ tau` and the message
names `tau_prev + d_prev`. Closed-loop plan Sec. 2.1, question 1 (a), and Sec. 3, W37.
"""
function check_causal(
        timing::DecisionTiming, tau::Real, returned::AbstractVector{<:Real};
        delays::Union{Nothing, AbstractVector{<:Real}} = nothing,
    )
    delays === nothing || length(delays) == length(returned) || throw(
        ArgumentError("check_causal needs one delay per earlier decision point, got $(length(delays)) for $(length(returned))"),
    )
    for (k, tau_prev) in enumerate(returned)
        ready, name = delays === nothing ? (earliest_stop(timing, tau_prev), "tau_prev + t_solve") :
            (tau_prev + delays[k], "tau_prev + d_prev")
        ready <= tau || throw(
            ArgumentError(
                "decision point tau = $(with_unit(tau, "s")) is before $name = $(with_unit(ready, "s")) " *
                    "of the decision at tau_prev = $(with_unit(tau_prev, "s"))",
            ),
        )
    end
    return nothing
end

"""
    earliest_stop(timing::DecisionTiming, tau::Real) -> Real

The earliest stop (s) a plan computed at the decision time `tau` (s) can ask for,
`tau + t_solve`. Plan Sec. 2.4, rule 2.
"""
earliest_stop(timing::DecisionTiming, tau::Real) = tau + timing.t_solve

"""
    plan_stop(plan::CycleDecision, bounds::DecisionBounds) -> Real

The stop (s) of `plan` as the protocol counts it, `min(plan.t_ads, bounds.t_ads_max)`
(rule 4).
"""
plan_stop(plan::CycleDecision, bounds::DecisionBounds) = min(plan.t_ads, bounds.t_ads_max)

"""
    next_decision_time(timing::DecisionTiming, previous::Union{Nothing, Real}, latest::CycleDecision, bounds::DecisionBounds; delay::Union{Nothing, Real} = nothing) -> Union{Nothing, Real}

The decision time (s) after `previous` (s; `nothing` for the first), or `nothing` if
there is none. The candidate is `timing.start` first; then `previous + fine` if the stop
`s = min(latest.t_ads, t_ads_max)` (s) of the latest accepted plan `latest` (the initial
plan before any is accepted) is within `window` of `previous`, else `previous + coarse`;
with the `delay` d (s) of the plan returned at `previous` (question 2 (d)), `previous + d`,
that plan's effect time. `:single` has only the first point and `:none` none. The
candidate is held only if `candidate + t_solve ≤ s`: otherwise the latest plan is
committed, since no later plan can take effect at or before its stop, or no plan could
take effect before the upper bound. Plan Sec. 2.4, rules 1 and 3; closed-loop plan
Sec. 3, W37.
"""
function next_decision_time(
        timing::DecisionTiming, previous::Union{Nothing, Real}, latest::CycleDecision, bounds::DecisionBounds;
        delay::Union{Nothing, Real} = nothing,
    )
    timing.points === :none && return nothing
    s = plan_stop(latest, bounds)
    candidate = if previous === nothing
        timing.start
    elseif timing.points === :single
        return nothing
    elseif delay !== nothing
        previous + delay
    else
        previous + (s - previous <= timing.window ? timing.fine : timing.coarse)
    end
    return earliest_stop(timing, candidate) <= s ? candidate : nothing
end

"""
    PlanRecord{V <: Real}

What happened at one decision point: its time `tau` (s), the `plan` the policy returned
(the formal statement's u*_k(τ); `nothing` for none), its `status` (`:accepted`,
`:refused` or `:none`), the `reason` for a refusal (empty otherwise) and the modelled
`delay` d_k (s) of the decision under question 2 (d), after which its plan takes effect
(`nothing` under (a′): the plan takes effect at τ + t_solve; `effect_time`). Plan
Sec. 2.4, rule 2; closed-loop plan Sec. 3, W37.

    PlanRecord(tau::Real, plan::Union{Nothing, CycleDecision}, status::Symbol, reason::AbstractString) -> PlanRecord
    PlanRecord(tau::Real, plan::Union{Nothing, CycleDecision}, status::Symbol, reason::AbstractString, delay::Union{Nothing, Real}) -> PlanRecord

`ArgumentError` for another status, for a `plan` that does not match its status, for a
`tau` that is negative or not finite, or for a `delay` that is not positive and finite.
"""
struct PlanRecord{V <: Real}
    tau::V
    plan::Union{Nothing, CycleDecision{V}}
    status::Symbol
    reason::String
    delay::Union{Nothing, V}
    function PlanRecord{V}(
            tau::Real, plan::Union{Nothing, CycleDecision}, status::Symbol, reason::AbstractString,
            delay::Union{Nothing, Real},
        ) where {V <: Real}
        isfinite(tau) && tau >= 0 || throw(ArgumentError("tau must be non-negative and finite, got $(with_unit(tau, "s"))"))
        status in (:accepted, :refused, :none, :overrun) ||
            throw(ArgumentError("status must be :accepted, :refused, :none or :overrun, got $(repr(status))"))
        (status === :none) == (plan === nothing) ||
            throw(ArgumentError("status $(repr(status)) does not match the plan $(repr(plan))"))
        delay === nothing || require_positive_finite(:delay, delay, "s")
        converted = plan === nothing ? nothing : CycleDecision{V}(plan.t_ads, plan.P_I)
        return new{V}(tau, converted, status, reason, delay === nothing ? nothing : V(delay))
    end
end

PlanRecord{V}(tau::Real, plan::Union{Nothing, CycleDecision}, status::Symbol, reason::AbstractString) where {V <: Real} =
    PlanRecord{V}(tau, plan, status, reason, nothing)

function PlanRecord(
        tau::Real, plan::Union{Nothing, CycleDecision}, status::Symbol, reason::AbstractString, delay::Union{Nothing, Real},
    )
    V = plan === nothing ? typeof(tau) : promote_type(typeof(tau), typeof(plan.t_ads))
    V = delay === nothing ? V : promote_type(V, typeof(delay))
    return PlanRecord{V}(tau, plan, status, reason, delay)
end

PlanRecord(tau::Real, plan::Union{Nothing, CycleDecision}, status::Symbol, reason::AbstractString) =
    PlanRecord(tau, plan, status, reason, nothing)

"""
    effect_time(timing::DecisionTiming, record::PlanRecord) -> Real

The time (s) at which the plan of `record` takes effect: `record.tau + record.delay` under
the modelled delay (d), else `earliest_stop(timing, record.tau)`, τ + t_solve (a′).
Closed-loop plan Sec. 2.1, Modelled delay (d); Sec. 3, W37.
"""
effect_time(timing::DecisionTiming, record::PlanRecord) =
    record.delay === nothing ? earliest_stop(timing, record.tau) : record.tau + record.delay

"""
    early_effect(timing::DecisionTiming, tau::Real, delay::Real, in_force::CycleDecision, bounds::DecisionBounds) -> Bool

Whether the plan `in_force` at the decision point `tau` (s) stops (`plan_stop`, rule 4)
in the window [tau + delay, tau + t_solve) (s): the plan returned at `tau` takes effect
at `tau + delay`, before the effect-time boundary tau + t_solve of its prediction, so the
realised step can differ from the predicted one. Closed-loop plan Sec. 2.1, Modelled
delay (d); Sec. 3, W37.
"""
function early_effect(timing::DecisionTiming, tau::Real, delay::Real, in_force::CycleDecision, bounds::DecisionBounds)
    stop = plan_stop(in_force, bounds)
    return tau + delay <= stop < earliest_stop(timing, tau)
end

"""
    admit_plan(timing::DecisionTiming, tau::Real, plan::Union{Nothing, CycleDecision}, o::OperatingParameters, bounds::DecisionBounds; delay::Union{Nothing, Real} = nothing) -> PlanRecord

The record of the `plan` a policy returned at the decision time `tau` (s), with its
modelled `delay` (s; `nothing` under (a′)) stored in it: `:none` for no plan; `:refused`
if `plan.t_ads < tau + t_solve` (s; the reason names both and `t_solve`), whatever the
delay, or if `check_decision(plan, o, bounds)` refuses it (its message); `:accepted`
otherwise. A plan is never adjusted. Plan Sec. 2.4, rule 2; closed-loop plan Sec. 3, W37.
"""
function admit_plan(
        timing::DecisionTiming, tau::Real, plan::Union{Nothing, CycleDecision}, o::OperatingParameters,
        bounds::DecisionBounds; delay::Union{Nothing, Real} = nothing,
    )
    plan === nothing && return PlanRecord(tau, nothing, :none, "", delay)
    earliest = earliest_stop(timing, tau)
    if plan.t_ads < earliest
        reason = "t_ads = $(with_unit(plan.t_ads, "s")) is before tau + t_solve = $(with_unit(earliest, "s")) " *
            "(t_solve = $(with_unit(timing.t_solve, "s")))"
        return PlanRecord(tau, plan, :refused, reason, delay)
    end
    try
        check_decision(plan, o, bounds)
    catch exception
        exception isa ArgumentError || rethrow()
        return PlanRecord(tau, plan, :refused, exception.msg, delay)
    end
    return PlanRecord(tau, plan, :accepted, "", delay)
end

"""
    check_record_order(records::AbstractVector{<:PlanRecord}) -> Nothing

`nothing`, or an `ArgumentError` naming the two times (s) unless the decision times of
`records` increase strictly.
"""
function check_record_order(records::AbstractVector{<:PlanRecord})
    for k in 2:length(records)
        records[k].tau > records[k - 1].tau || throw(
            ArgumentError(
                "decision times must increase, got $(with_unit(records[k].tau, "s")) after " *
                    with_unit(records[k - 1].tau, "s"),
            ),
        )
    end
    return nothing
end

"""
    latest_accepted(initial::CycleDecision, records::AbstractVector{<:PlanRecord}) -> CycleDecision

The plan of the last accepted record, or `initial` if none is accepted.
"""
function latest_accepted(initial::CycleDecision, records::AbstractVector{<:PlanRecord})
    k = findlast(record -> record.status === :accepted, records)
    return k === nothing ? initial : accepted_plan(records[k])
end

"""
    accepted_plan(record::PlanRecord{V}) where {V <: Real} -> CycleDecision{V}

The plan of an accepted or refused `record`; a `TypeError` for a record without a plan.
"""
accepted_plan(record::PlanRecord{V}) where {V <: Real} = record.plan::CycleDecision{V}

"""
    plan_in_force(timing::DecisionTiming, t::Real, initial::CycleDecision, records::AbstractVector{<:PlanRecord}) -> CycleDecision

The plan in force at the time `t` (s): the accepted plan with the latest decision time
τ (s) whose effect time (`effect_time`: τ + t_solve, or τ + d under the modelled delay)
is at most `t`, or `initial`, which is in force from the start of the step without a
solve time. `ArgumentError` unless the decision times of `records` increase strictly.
Plan Sec. 2.4, rules 0 and 3; closed-loop plan Sec. 3, W37.
"""
function plan_in_force(
        timing::DecisionTiming, t::Real, initial::CycleDecision, records::AbstractVector{<:PlanRecord},
    )
    check_record_order(records)
    k = findlast(record -> record.status === :accepted && effect_time(timing, record) <= t, records)
    return k === nothing ? initial : accepted_plan(records[k])
end

"""
    merge_boundaries(times::AbstractVector{<:Real}, min_gap::Real) -> Vector{<:Real}

The segment boundaries `times` (s, sorted) after rule 5: each time less than `min_gap`
(s) after the last time kept is merged onto it (dropped). `ArgumentError` unless `times`
is sorted. Plan Sec. 2.4, rule 5.
"""
function merge_boundaries(times::AbstractVector{<:Real}, min_gap::Real)
    issorted(times) || throw(ArgumentError("segment boundaries must be sorted, got $times s"))
    kept = eltype(times)[]
    for t in times
        (isempty(kept) || t - last(kept) >= min_gap) && push!(kept, t)
    end
    return kept
end

"""
    kept_boundaries(soft::AbstractVector{<:Real}, hard::AbstractVector{<:Real}, min_gap::Real) -> Vector{<:Real}

The segment boundaries (s) rule 5 keeps, in order: every `hard` time (the start of the
step and the decision times), and each `soft` time (hold, recording and effect times)
that lies at least `min_gap` (s) after the last time kept before it and at least
`min_gap` before the next hard time; a soft time that does not is merged onto the earlier
time kept. The cycle driver applies the same rule to its segments. Plan Sec. 2.4, rule 5
(question 11).
"""
function kept_boundaries(soft::AbstractVector{<:Real}, hard::AbstractVector{<:Real}, min_gap::Real)
    T = promote_type(eltype(soft), eltype(hard))
    hard_sorted = sort!(unique!(T.(hard)))
    kept = T[]
    for t in sort!(unique!(T[soft; hard]))
        if t in hard_sorted
            push!(kept, t)
            continue
        end
        k = findfirst(>(t), hard_sorted)
        after_last = isempty(kept) || t - last(kept) >= min_gap
        before_next = k === nothing || hard_sorted[k] - t >= min_gap
        after_last && before_next && push!(kept, t)
    end
    return kept
end

"""
    resolve_stop(timing::DecisionTiming, initial::CycleDecision, records::AbstractVector{<:PlanRecord}, bounds::DecisionBounds, boundaries::AbstractVector{<:Real}) -> NamedTuple

The end of the adsorption step under the protocol, from the initial plan and the records
of every decision point held: `(; decision, source, upper_bound, merged)`. The plans in
force follow each other at their effect times, 0 for `initial` and `effect_time` (s;
τ + t_solve, or τ + d under the modelled delay, W37) for each accepted plan; the step ends at the `t_ads` of the first plan whose `t_ads` (s)
comes before the next plan takes effect (rule 3), the last plan at its own. A stop
after `bounds.t_ads_max` is moved to it, with the `P_I` of the plan in force there
(rule 4). The stop is then merged (rule 5) onto the last boundary before it that
`kept_boundaries` keeps of the other segment `boundaries` (s) of the step, with the start
of the step and the decision times held kept, if it lies less than `min_gap` after it,
keeping the `P_I` (Pa) of the plan that ended the step. `decision` holds the realised stop (s) and
`P_I`; `source` is 0 for `initial`, else the index of the plan's record; `upper_bound`
and `merged` say whether rules 4 and 5 moved the stop. `ArgumentError` unless the
decision times increase strictly. Plan Sec. 2.4, rules 3-5.
"""
function resolve_stop(
        timing::DecisionTiming, initial::CycleDecision, records::AbstractVector{<:PlanRecord}, bounds::DecisionBounds,
        boundaries::AbstractVector{<:Real},
    )
    check_record_order(records)
    accepted = findall(record -> record.status === :accepted, records)
    plan, source = initial, 0
    for k in accepted
        plan.t_ads < effect_time(timing, records[k]) && break
        plan, source = accepted_plan(records[k]), k
    end
    upper_bound = plan.t_ads > bounds.t_ads_max
    stop = upper_bound ? bounds.t_ads_max : plan.t_ads
    P_I = upper_bound ? plan_in_force(timing, stop, initial, records).P_I : plan.P_I
    T = promote_type(typeof(stop), eltype(boundaries))
    hard = sort!(unique!(T[zero(T); [record.tau for record in records if record.tau < stop]]))
    kept = kept_boundaries(T[b for b in boundaries if b < stop], hard, timing.min_gap)
    realised = !isempty(kept) && stop - last(kept) < timing.min_gap ? last(kept) : stop
    return (; decision = CycleDecision(realised, P_I), source, upper_bound, merged = realised != stop)
end

"""
    DelayModel{V <: Real}

The modelled per-decision delay of question 2 (d) (closed-loop plan Sec. 2.1, Modelled
delay (d); question 13), a cost model fitted by W21c's report (W39) and read from a config:
- `form`: `:rounds` (question 13 (a)), d = R(c_0 + (c_r + t_GP) R_k + c_N span_k + n_U t_U),
  or `:candidates` ((b)), d = R(c_0 + c_c n_k + R_k t_GP + c_N span_k + n_U t_U);
- `c_0` (s; an intercept, may be negative), `c_r` (s per round), `c_c` (s per candidate),
  `c_N` (s per s of the plant time the estimator's input covers);
- `t_GP` (s, the GP prediction time of one round) and `t_U` (s, one UKF update at
  `workers`), taken values; `nothing` where not counted;
- `workers`, the Mac's worker count w that sets the rounds R_k = Σ_b ⌈m_b / w⌉;
- `max_dt_plant` and `max_dt_controller` (s), whose larger value is the grid the delay is
  rounded up to (`delay_grid_step`); `t_solve_launch` (s), the least delay; `t_solve` (s),
  the greatest under `:modelled` (checked by `modelled_delay` and `check_delay_model`, not
  here), and the deadline of the hold rule under `:drawn` and `:measured`;
- `kind` (amendment 2 of 2026-12-30): `:modelled` (question 2 (d), W37: the delay is the
  model's), `:drawn` (the model's plus a residual drawn from `residuals`, `drawn_delay`) or
  `:measured` (the decision's own measured time, `measured_delay`; the coefficients unused);
- `residuals` (s): the Mac's residual pool under `:drawn`, empty otherwise.

    DelayModel(; form::Symbol, c_0::Real, c_r::Real = 0, c_c::Real = 0, c_N::Real, t_GP::Union{Nothing, Real} = nothing, t_U::Union{Nothing, Real} = nothing, workers::Integer, max_dt_plant::Real, max_dt_controller::Real, t_solve_launch::Real, t_solve::Real, kind::Symbol = :modelled, residuals::AbstractVector{<:Real} = Float64[]) -> DelayModel

`ArgumentError` naming the field for an unknown form; a value that is not finite; a
negative `c_r`, `c_c`, `c_N`, `t_GP` or `t_U`; `c_c ≠ 0` under `:rounds` or `c_r ≠ 0` under
`:candidates`; `workers < 1`; a `max_dt` that is not positive; two `max_dt` of which
neither is a multiple of the other; a `t_solve_launch` or `t_solve` that is not positive
(d = 0 s would be refused only mid-run, by `PlanRecord`); `t_solve_launch > t_solve`; an
unknown `kind`; under `:drawn` an empty `residuals` or one that is not finite; under the
other kinds a non-empty `residuals`. Closed-loop plan Sec. 3, W37; amendment 2 of
2026-12-30.
"""
struct DelayModel{V <: Real}
    form::Symbol
    c_0::V
    c_r::V
    c_c::V
    c_N::V
    t_GP::Union{Nothing, V}
    t_U::Union{Nothing, V}
    workers::Int
    max_dt_plant::V
    max_dt_controller::V
    t_solve_launch::V
    t_solve::V
    kind::Symbol
    residuals::Vector{V}
end

"""
    DELAY_KINDS -> Tuple{Symbol, Symbol, Symbol}

The kinds of `DelayModel`: `:modelled` (W37), `:drawn` and `:measured` (amendment 2 of
2026-12-30).
"""
const DELAY_KINDS = (:modelled, :drawn, :measured)

function DelayModel(;
        form::Symbol, c_0::Real, c_r::Real = 0, c_c::Real = 0, c_N::Real, t_GP::Union{Nothing, Real} = nothing,
        t_U::Union{Nothing, Real} = nothing, workers::Integer, max_dt_plant::Real, max_dt_controller::Real,
        t_solve_launch::Real, t_solve::Real, kind::Symbol = :modelled, residuals::AbstractVector{<:Real} = Float64[],
    )
    form in (:rounds, :candidates) || throw(ArgumentError("form must be :rounds or :candidates, got $(repr(form))"))
    kind in DELAY_KINDS || throw(ArgumentError("kind must be one of $(join(repr.(DELAY_KINDS), ", ")), got $(repr(kind))"))
    if kind === :drawn
        isempty(residuals) && throw(ArgumentError("residuals must hold at least one residual (s) under kind :drawn"))
        all(isfinite, residuals) || throw(ArgumentError("residuals must be finite (s), got $(residuals[findfirst(!isfinite, residuals)])"))
    else
        isempty(residuals) || throw(ArgumentError("residuals are given ($(length(residuals))), but kind is $(repr(kind)), not :drawn"))
    end
    units = (
        c_0 = "s", c_r = "s", c_c = "s", c_N = "s/s", t_GP = "s", t_U = "s", max_dt_plant = "s", max_dt_controller = "s",
        t_solve_launch = "s", t_solve = "s",
    )
    values = (; c_0, c_r, c_c, c_N, t_GP, t_U, max_dt_plant, max_dt_controller, t_solve_launch, t_solve)
    for (name, value) in pairs(values)
        value === nothing || isfinite(value) || throw(ArgumentError("$name must be finite, got $(with_unit(value, units[name]))"))
    end
    for name in (:c_r, :c_c, :c_N, :t_GP, :t_U)
        value = values[name]
        value === nothing || value >= 0 || throw(ArgumentError("$name must be non-negative, got $(with_unit(value, units[name]))"))
    end
    form === :rounds && !iszero(c_c) && throw(ArgumentError("c_c must be 0 under the form :rounds, got $(with_unit(c_c, "s"))"))
    form === :candidates && !iszero(c_r) &&
        throw(ArgumentError("c_r must be 0 under the form :candidates, got $(with_unit(c_r, "s"))"))
    workers >= 1 || throw(ArgumentError("workers must be at least 1, got $workers"))
    require_positive_finite(:max_dt_plant, max_dt_plant, "s")
    require_positive_finite(:max_dt_controller, max_dt_controller, "s")
    is_multiple(max_dt_plant, max_dt_controller) || is_multiple(max_dt_controller, max_dt_plant) || throw(
        ArgumentError(
            "max_dt_plant = $(with_unit(max_dt_plant, "s")) and max_dt_controller = $(with_unit(max_dt_controller, "s")): " *
                "neither is a multiple of the other",
        ),
    )
    require_positive_finite(:t_solve_launch, t_solve_launch, "s")
    require_positive_finite(:t_solve, t_solve, "s")
    t_solve_launch <= t_solve || throw(
        ArgumentError(
            "t_solve_launch = $(with_unit(t_solve_launch, "s")) must be at most t_solve = $(with_unit(t_solve, "s"))",
        ),
    )
    V = promote_type(
        typeof.((c_0, c_r, c_c, c_N, max_dt_plant, max_dt_controller, t_solve_launch, t_solve))...,
        # The residuals' type counts only when there are residuals (the empty default is Float64).
        (isempty(residuals) ? () : (eltype(residuals),))...,
        (t_GP === nothing ? () : (typeof(t_GP),))..., (t_U === nothing ? () : (typeof(t_U),))...,
    )
    return DelayModel{V}(
        form, c_0, c_r, c_c, c_N, t_GP === nothing ? nothing : V(t_GP), t_U === nothing ? nothing : V(t_U), Int(workers),
        max_dt_plant, max_dt_controller, t_solve_launch, t_solve, kind, Vector{V}(residuals),
    )
end

"""
    DelayCounts{V <: Real}

The counts of one decision that the delay model reads: `blocks`, the candidates of each
block of its search in block order (failed ones included); `span` (s), the plant time the
estimator's input covers; `n_U`, the UKF updates in its estimator call. Closed-loop plan
Sec. 3, W37.

    DelayCounts(; blocks::AbstractVector{<:Integer}, span::Real, n_U::Integer = 0) -> DelayCounts

`ArgumentError` for a negative block count, a `span` that is negative or not finite, or a
negative `n_U`.
"""
struct DelayCounts{V <: Real}
    blocks::Vector{Int}
    span::V
    n_U::Int
end

function DelayCounts(; blocks::AbstractVector{<:Integer}, span::Real, n_U::Integer = 0)
    all(>=(0), blocks) || throw(ArgumentError("block counts must be non-negative, got $blocks"))
    isfinite(span) && span >= 0 || throw(ArgumentError("span must be non-negative and finite, got $(with_unit(span, "s"))"))
    n_U >= 0 || throw(ArgumentError("n_U must be non-negative, got $n_U"))
    return DelayCounts{typeof(span)}(Vector{Int}(blocks), span, Int(n_U))
end

"""
    delay_rounds(blocks::AbstractVector{<:Integer}, workers::Integer) -> Int

The rounds R = Σ_b ⌈m_b / w⌉ of a search whose blocks hold `blocks` candidates m_b, on
`workers` w: each block is evaluated in ⌈m_b / w⌉ rounds, and blocks run one after
another. Closed-loop plan Sec. 2.1 (Decision time), question 13.
"""
function delay_rounds(blocks::AbstractVector{<:Integer}, workers::Integer)
    workers >= 1 || throw(ArgumentError("workers must be at least 1, got $workers"))
    return sum(m -> cld(Int(m), Int(workers)), blocks; init = 0)
end

"""
    delay_grid_step(model::DelayModel) -> Real

The grid (s) a modelled delay is rounded up to: the larger of the two models' `max_dt`, a
multiple of the smaller (checked by `DelayModel`), so that every effect time τ + d is a
report-step end of both models. Closed-loop plan question 13.
"""
delay_grid_step(model::DelayModel) = max(model.max_dt_plant, model.max_dt_controller)

"""
    raw_delay(model::DelayModel, counts::DelayCounts) -> Real

The unrounded delay (s) of a decision with `counts`: under `:rounds`
c_0 + (c_r + t_GP) R + c_N span + n_U t_U, under `:candidates`
c_0 + c_c n + R t_GP + c_N span + n_U t_U, with R = `delay_rounds(counts.blocks,
model.workers)`, n the sum of `counts.blocks`, and a `t_GP` or `t_U` that is not counted
(`nothing`) taken as 0. Closed-loop plan question 13.
"""
function raw_delay(model::DelayModel{V}, counts::DelayCounts) where {V <: Real}
    R = delay_rounds(counts.blocks, model.workers)
    t_GP = model.t_GP === nothing ? zero(V) : model.t_GP
    t_U = model.t_U === nothing ? zero(V) : model.t_U
    estimator = model.c_N * counts.span + counts.n_U * t_U
    return if model.form === :rounds
        model.c_0 + (model.c_r + t_GP) * R + estimator
    else
        model.c_0 + model.c_c * sum(counts.blocks; init = 0) + R * t_GP + estimator
    end
end

"""
    round_delay(model::DelayModel, x::Real) -> Real

`max(t_solve_launch, the smallest multiple of delay_grid_step(model) at or above x)` (s),
for a raw delay `x` (s). Not checked against `t_solve`. Closed-loop plan question 13.
"""
function round_delay(model::DelayModel, x::Real)
    step = delay_grid_step(model)
    k = ceil(x / step)
    # The quotient is rounded: step back or forward so that k step is the least multiple >= x.
    while (k - 1) * step >= x
        k -= 1
    end
    while k * step < x
        k += 1
    end
    return max(model.t_solve_launch, k * step)
end

"""
    modelled_delay(model::DelayModel, counts::DelayCounts) -> Real

The modelled delay d (s) of a decision with `counts`: `round_delay` of `raw_delay`; an
`ArgumentError` naming d and t_solve in s if d > t_solve. Closed-loop plan Sec. 2.1,
Modelled delay (d); question 13.
"""
function modelled_delay(model::DelayModel, counts::DelayCounts)
    d = round_delay(model, raw_delay(model, counts))
    d <= model.t_solve || throw(
        ArgumentError("the modelled delay d = $(with_unit(d, "s")) is above t_solve = $(with_unit(model.t_solve, "s"))"),
    )
    return d
end

"""
    DELAY_STREAM -> Int

The constant that `delay_rng` XORs into a decision's NOMAD seed, so that the delay's draw
comes from a stream of its own and leaves the search's seed unchanged (amendment 2 of
2026-12-30, design 2).
"""
const DELAY_STREAM = 0x005DE1A7

"""
    drawn_delay(model::DelayModel, counts::DelayCounts, rng::StableRNG) -> Real

The drawn delay d (s) of a decision with `counts` under a `:drawn` model: `round_delay` of
`raw_delay(model, counts) + model.residuals[i]`, the index i drawn as `rand(rng, 1:n)`
over the n residuals. Not checked against the deadline `t_solve`: a delay above it is an
overrun, which `run_cycle`'s hold rule handles. `ArgumentError` for another kind.
Closed-loop plan Sec. 3, amendment 2 of 2026-12-30, design 2.
"""
function drawn_delay(model::DelayModel, counts::DelayCounts, rng::StableRNG)
    model.kind === :drawn || throw(ArgumentError("drawn_delay needs a model of kind :drawn, got $(repr(model.kind))"))
    residual = model.residuals[rand(rng, 1:length(model.residuals))]
    return round_delay(model, raw_delay(model, counts) + residual)
end

"""
    measured_delay(model::DelayModel, seconds::Real) -> Real

The measured delay d (s) of a decision whose solve took `seconds` (s) under a `:measured`
model: `round_delay(model, seconds)`. Not checked against the deadline `t_solve`.
`ArgumentError` for another kind, or for `seconds` that is negative or not finite.
Closed-loop plan Sec. 3, amendment 2 of 2026-12-30, design 7.
"""
function measured_delay(model::DelayModel, seconds::Real)
    model.kind === :measured || throw(ArgumentError("measured_delay needs a model of kind :measured, got $(repr(model.kind))"))
    isfinite(seconds) && seconds >= 0 ||
        throw(ArgumentError("the measured decision time must be non-negative and finite, got $(with_unit(seconds, "s")) (seconds)"))
    return round_delay(model, seconds)
end

"""
    check_delay_model(model::DelayModel, worst::DelayCounts) -> DelayModel

`model`, or an `ArgumentError` naming the worst-case delay, its round count and t_solve in
s if the delay of `model` at the worst-case counts `worst` (`worst_case_counts`: the
search's largest round count at the first decision's span), rounded as `round_delay`, is
above t_solve. Closed-loop plan Sec. 2.1, Result and t_solve; Sec. 3, W37.
"""
function check_delay_model(model::DelayModel, worst::DelayCounts)
    d = round_delay(model, raw_delay(model, worst))
    d <= model.t_solve || throw(
        ArgumentError(
            "the worst-case modelled delay d = $(with_unit(d, "s")), at $(delay_rounds(worst.blocks, model.workers)) " *
                "rounds on $(model.workers) workers and a span of $(with_unit(worst.span, "s")), is above " *
                "t_solve = $(with_unit(model.t_solve, "s"))",
        ),
    )
    return model
end
