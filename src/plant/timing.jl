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
    check_causal(timing::DecisionTiming, tau::Real, returned::AbstractVector{<:Real}) -> Nothing

`nothing`, or an `ArgumentError` naming `tau_prev + t_solve` and `tau` (s) if the decision
point `tau` (s) is earlier than `tau_prev + t_solve` for any earlier decision point
`tau_prev` in `returned` (s) of the same cycle: the decision computed at `tau_prev` would
still be running at `tau`. Closed-loop plan Sec. 2.1, question 1 (a).
"""
function check_causal(timing::DecisionTiming, tau::Real, returned::AbstractVector{<:Real})
    for tau_prev in returned
        ready = earliest_stop(timing, tau_prev)
        ready <= tau || throw(
            ArgumentError(
                "decision point tau = $(with_unit(tau, "s")) is before tau_prev + t_solve = $(with_unit(ready, "s")) " *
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
    next_decision_time(timing::DecisionTiming, previous::Union{Nothing, Real}, latest::CycleDecision, bounds::DecisionBounds) -> Union{Nothing, Real}

The decision time (s) after `previous` (s; `nothing` for the first), or `nothing` if
there is none. The candidate is `timing.start` first; then `previous + fine` if the stop
`s = min(latest.t_ads, t_ads_max)` (s) of the latest accepted plan `latest` (the initial
plan before any is accepted) is within `window` of `previous`, else `previous + coarse`.
`:single` has only the first point and `:none` none. The candidate is held only if
`candidate + t_solve ≤ s`: otherwise the latest plan is committed, since no later plan
can take effect at or before its stop, or no plan could take effect before the upper
bound. Plan Sec. 2.4, rules 1 and 3.
"""
function next_decision_time(
        timing::DecisionTiming, previous::Union{Nothing, Real}, latest::CycleDecision, bounds::DecisionBounds,
    )
    timing.points === :none && return nothing
    s = plan_stop(latest, bounds)
    candidate = if previous === nothing
        timing.start
    elseif timing.points === :single
        return nothing
    else
        previous + (s - previous <= timing.window ? timing.fine : timing.coarse)
    end
    return earliest_stop(timing, candidate) <= s ? candidate : nothing
end

"""
    PlanRecord{V <: Real}

What happened at one decision point: its time `tau` (s), the `plan` the policy returned
(the formal statement's u*_k(τ); `nothing` for none), its `status` (`:accepted`,
`:refused` or `:none`) and the `reason` for a refusal (empty otherwise). Plan Sec. 2.4,
rule 2.

    PlanRecord(tau::Real, plan::Union{Nothing, CycleDecision}, status::Symbol, reason::AbstractString) -> PlanRecord

`ArgumentError` for another status, for a `plan` that does not match its status, or for
a `tau` that is negative or not finite.
"""
struct PlanRecord{V <: Real}
    tau::V
    plan::Union{Nothing, CycleDecision{V}}
    status::Symbol
    reason::String
    function PlanRecord{V}(
            tau::Real, plan::Union{Nothing, CycleDecision}, status::Symbol, reason::AbstractString,
        ) where {V <: Real}
        isfinite(tau) && tau >= 0 || throw(ArgumentError("tau must be non-negative and finite, got $(with_unit(tau, "s"))"))
        status in (:accepted, :refused, :none) ||
            throw(ArgumentError("status must be :accepted, :refused or :none, got $(repr(status))"))
        (status === :none) == (plan === nothing) ||
            throw(ArgumentError("status $(repr(status)) does not match the plan $(repr(plan))"))
        converted = plan === nothing ? nothing : CycleDecision{V}(plan.t_ads, plan.P_I)
        return new{V}(tau, converted, status, reason)
    end
end

function PlanRecord(tau::Real, plan::Union{Nothing, CycleDecision}, status::Symbol, reason::AbstractString)
    V = plan === nothing ? typeof(tau) : promote_type(typeof(tau), typeof(plan.t_ads))
    return PlanRecord{V}(tau, plan, status, reason)
end

"""
    admit_plan(timing::DecisionTiming, tau::Real, plan::Union{Nothing, CycleDecision}, o::OperatingParameters, bounds::DecisionBounds) -> PlanRecord

The record of the `plan` a policy returned at the decision time `tau` (s): `:none` for no
plan; `:refused` if `plan.t_ads < tau + t_solve` (s; the reason names both and
`t_solve`) or if `check_decision(plan, o, bounds)` refuses it (its message); `:accepted`
otherwise. A plan is never adjusted. Plan Sec. 2.4, rule 2.
"""
function admit_plan(
        timing::DecisionTiming, tau::Real, plan::Union{Nothing, CycleDecision}, o::OperatingParameters,
        bounds::DecisionBounds,
    )
    plan === nothing && return PlanRecord(tau, nothing, :none, "")
    earliest = earliest_stop(timing, tau)
    if plan.t_ads < earliest
        reason = "t_ads = $(with_unit(plan.t_ads, "s")) is before tau + t_solve = $(with_unit(earliest, "s")) " *
            "(t_solve = $(with_unit(timing.t_solve, "s")))"
        return PlanRecord(tau, plan, :refused, reason)
    end
    try
        check_decision(plan, o, bounds)
    catch exception
        exception isa ArgumentError || rethrow()
        return PlanRecord(tau, plan, :refused, exception.msg)
    end
    return PlanRecord(tau, plan, :accepted, "")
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
τ (s) such that `τ + t_solve ≤ t`, or `initial`, which is in force from the start of the
step without a solve time. `ArgumentError` unless the decision times of `records`
increase strictly. Plan Sec. 2.4, rules 0 and 3.
"""
function plan_in_force(
        timing::DecisionTiming, t::Real, initial::CycleDecision, records::AbstractVector{<:PlanRecord},
    )
    check_record_order(records)
    k = findlast(record -> record.status === :accepted && earliest_stop(timing, record.tau) <= t, records)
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
force follow each other at their effect times, 0 for `initial` and `τ + t_solve` (s)
for each accepted plan; the step ends at the `t_ads` of the first plan whose `t_ads` (s)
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
        plan.t_ads < earliest_stop(timing, records[k].tau) && break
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
