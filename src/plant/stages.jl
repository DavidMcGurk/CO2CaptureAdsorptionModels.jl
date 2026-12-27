# Plant interface, W2: positions in the cycle, the run-time decision and the applied
# feed, the report steps of a segment (step layout P3) and the Mocca stage of a segment.
# SI units throughout; step order CYCLE_STEPS.

"""
    MAX_REPORT_STEP

The largest `max_dt` (s) the interface accepts: Mocca's `initial_dt` of 1 s
(Mocca src/operation/simulator.jl:16), so that the first report step of every call is
taken whole when it converges. Plan Sec. 2.1, item 4; D004.
"""
const MAX_REPORT_STEP = 1.0

"""
    MAX_STEP_GROWTH

The largest ratio (1) of a report step to the one before it in one call: Jutul's default
`timestep_max_increase` (Jutul src/simulator/config.jl:48), which Mocca does not set
(Mocca src/operation/simulator.jl:44-50). Within one call Jutul caps the first ministep
of a report step at this factor times the last ministep before it. Plan Sec. 11,
finding (2).
"""
const MAX_STEP_GROWTH = 10.0

"""
    require_positive_finite(name::Symbol, value::Real, unit::AbstractString) -> Real

`value`, or an `ArgumentError` naming `name`, the value and its SI `unit` unless it is
positive and finite.
"""
function require_positive_finite(name::Symbol, value::Real, unit::AbstractString)
    isfinite(value) && value > 0 ||
        throw(ArgumentError("$name must be positive and finite, got $(with_unit(value, unit))"))
    return value
end

"""
    CycleDecision{V <: Real}

The run-time decision of one cycle, the formal statement's u = (t_ads, P_I): the
adsorption time `t_ads` (s) and the intermediate pressure `P_I` (Pa) the blowdown ends at.

    CycleDecision(t_ads::Real, P_I::Real) -> CycleDecision

Promotes both to one number type; `ArgumentError` unless both are positive and finite.
Plan Sec. 2.4.
"""
struct CycleDecision{V <: Real}
    t_ads::V
    P_I::V
    function CycleDecision{V}(t_ads::Real, P_I::Real) where {V <: Real}
        require_positive_finite(:t_ads, t_ads, "s")
        require_positive_finite(:P_I, P_I, "Pa")
        return new{V}(t_ads, P_I)
    end
end

function CycleDecision(t_ads::Real, P_I::Real)
    return CycleDecision{promote_type(typeof(t_ads), typeof(P_I))}(t_ads, P_I)
end

"""
    CyclePosition{V <: Real, W <: Real}

A time in the cycle: cycle number `cycle` (from 1), the step `step` (one of
`CYCLE_STEPS`) and the time `elapsed` (s) since the start of that step; and `decision`,
the `CycleDecision{W}` of the cycle once a segment of it has used one, otherwise
`nothing`. The end of a step is written as the start of the next one (`elapsed = 0`),
its canonical form. Positions compare and hash on `cycle`, `step` and `elapsed` only,
`elapsed` by value, so a position with and without a decision are `==`, hash alike and
find each other as `Dict` keys.

A segment of `:bd` or `:evac` fixes the decision: the position `advance` and
`advance_to` return carries it, across step boundaries within the cycle. A `:press` or
`:ads` segment passes the start's decision through (none if the start carries none), so
the plan may be revised during adsorption, and the start of the next cycle carries none.
Plan Secs. 2.4, 2.11 and the decisions of 2026-12-09 and 2026-12-11 (PI40); D011.

    CyclePosition(cycle::Integer, step::Symbol, elapsed::Real) -> CyclePosition
    CyclePosition(cycle::Integer, step::Symbol, elapsed::Real, decision::CycleDecision) -> CyclePosition

Without `decision`, the position carries none and `W` is the type of `elapsed`.
`ArgumentError` for `cycle < 1`, an unknown step, or an `elapsed` that is negative or
not finite.
"""
struct CyclePosition{V <: Real, W <: Real}
    cycle::Int
    step::Symbol
    elapsed::V
    decision::Union{Nothing, CycleDecision{W}}
    function CyclePosition{V, W}(
            cycle::Integer, step::Symbol, elapsed::Real, decision::Union{Nothing, CycleDecision{W}},
        ) where {V <: Real, W <: Real}
        cycle >= 1 || throw(ArgumentError("cycle must be at least 1, got $cycle"))
        step_index(step)
        isfinite(elapsed) && elapsed >= 0 ||
            throw(ArgumentError("elapsed must be non-negative and finite, got $(with_unit(elapsed, "s"))"))
        return new{V, W}(cycle, step, elapsed, decision)
    end
end

function CyclePosition(cycle::Integer, step::Symbol, elapsed::Real)
    return CyclePosition{typeof(elapsed), typeof(elapsed)}(cycle, step, elapsed, nothing)
end

function CyclePosition(cycle::Integer, step::Symbol, elapsed::Real, decision::CycleDecision{W}) where {W <: Real}
    return CyclePosition{typeof(elapsed), W}(cycle, step, elapsed, decision)
end

"""
    ==(a::CyclePosition, b::CyclePosition) -> Bool

Whether the two positions have the same cycle, step and elapsed time (s), the time
compared by value. The decisions they carry are not compared.
"""
function Base.:(==)(a::CyclePosition, b::CyclePosition)
    return a.cycle == b.cycle && a.step === b.step && a.elapsed == b.elapsed
end

"""
    hash(position::CyclePosition, h::UInt) -> UInt

A hash consistent with `==` on positions: of the cycle, step and elapsed time only.
"""
function Base.hash(position::CyclePosition, h::UInt)
    # Adding zero maps -0.0 to 0.0, which `==` does not distinguish.
    elapsed = position.elapsed + zero(position.elapsed)
    return hash(elapsed, hash(position.step, hash(position.cycle, hash(:CyclePosition, h))))
end

"""
    check_cycle_decision(position::CyclePosition, decision::CycleDecision) -> CycleDecision

`decision`, or an `ArgumentError` naming both `t_ads` values (s) and both `P_I` values
(Pa) if `position` carries a decision that differs from it. Values compare by `==`, not
by identity or number type. A position that carries no decision accepts any. Plan
Sec. 2.11; D011.
"""
function check_cycle_decision(position::CyclePosition, decision::CycleDecision)
    fixed = position.decision
    fixed === nothing && return decision
    fixed.t_ads == decision.t_ads && fixed.P_I == decision.P_I && return decision
    throw(
        ArgumentError(
            "cycle $(position.cycle) runs under t_ads = $(with_unit(fixed.t_ads, "s")) and " *
                "P_I = $(with_unit(fixed.P_I, "Pa")), fixed by an earlier segment; got t_ads = " *
                "$(with_unit(decision.t_ads, "s")) and P_I = $(with_unit(decision.P_I, "Pa")) " *
                "(one decision per cycle)",
        ),
    )
end

"""
    nominal_decision(p::Haghpanah2013Parameters) -> CycleDecision

The decision of the parameter set itself, `(t_ads, P_I)` of `p.operating` (s, Pa).
"""
nominal_decision(p::Haghpanah2013Parameters) = CycleDecision(p.operating.t_ads, p.operating.P_I)

"""
    FeedInput{V <: Real}

The feed applied over a segment: its CO2 mole fraction `y_feed` (1; the N2 fraction is
`1 - y_feed`) and its interstitial velocity `v_feed` (m s⁻¹).

    FeedInput(y_feed::Real, v_feed::Real) -> FeedInput

Promotes both to one number type; `ArgumentError` unless `y_feed` is finite and within
`MOCCA_BOUNDS.y` and `v_feed` is positive and finite. Plan Sec. 2.5; D006; D012.
"""
struct FeedInput{V <: Real}
    y_feed::V
    v_feed::V
    function FeedInput{V}(y_feed::Real, v_feed::Real) where {V <: Real}
        lower, upper = MOCCA_BOUNDS.y
        isfinite(y_feed) && lower <= y_feed <= upper ||
            throw(ArgumentError("y_feed must be finite and within Mocca's bounds [$lower, $upper], got $y_feed (dimensionless)"))
        require_positive_finite(:v_feed, v_feed, "m s⁻¹")
        return new{V}(y_feed, v_feed)
    end
end

FeedInput(y_feed::Real, v_feed::Real) = FeedInput{promote_type(typeof(y_feed), typeof(v_feed))}(y_feed, v_feed)

"""
    nominal_feed(p::Haghpanah2013Parameters) -> FeedInput

The feed of the parameter set itself, `(y_feed, v_feed)` of `p.operating` (1, m s⁻¹).
"""
nominal_feed(p::Haghpanah2013Parameters) = FeedInput(p.operating.y_feed, p.operating.v_feed)

"""
    DecisionBounds{V <: Real}

The configured range of the run-time decision: `t_ads_min`, `t_ads_max` (s) and
`P_I_min`, `P_I_max` (Pa).

    DecisionBounds(t_ads_min::Real, t_ads_max::Real, P_I_min::Real, P_I_max::Real) -> DecisionBounds

Promotes the four to one number type; `ArgumentError` unless each is positive and each
minimum is at most its maximum.
"""
struct DecisionBounds{V <: Real}
    t_ads_min::V
    t_ads_max::V
    P_I_min::V
    P_I_max::V
    function DecisionBounds{V}(t_ads_min::Real, t_ads_max::Real, P_I_min::Real, P_I_max::Real) where {V <: Real}
        require_positive(:t_ads_min, t_ads_min, "s")
        require_positive(:t_ads_max, t_ads_max, "s")
        require_positive(:P_I_min, P_I_min, "Pa")
        require_positive(:P_I_max, P_I_max, "Pa")
        t_ads_min <= t_ads_max || throw(
            ArgumentError("t_ads_min = $(with_unit(t_ads_min, "s")) exceeds t_ads_max = $(with_unit(t_ads_max, "s"))"),
        )
        P_I_min <= P_I_max || throw(
            ArgumentError("P_I_min = $(with_unit(P_I_min, "Pa")) exceeds P_I_max = $(with_unit(P_I_max, "Pa"))"),
        )
        return new{V}(t_ads_min, t_ads_max, P_I_min, P_I_max)
    end
end

function DecisionBounds(t_ads_min::Real, t_ads_max::Real, P_I_min::Real, P_I_max::Real)
    V = promote_type(typeof(t_ads_min), typeof(t_ads_max), typeof(P_I_min), typeof(P_I_max))
    return DecisionBounds{V}(t_ads_min, t_ads_max, P_I_min, P_I_max)
end

"""
    require_within(name::Symbol, value::Real, unit::AbstractString, lower::Pair{Symbol, <:Real}, upper::Pair{Symbol, <:Real}) -> Real

`value`, or an `ArgumentError` naming `name`, the value with its SI `unit` and the
violated limit, given as `limit_name => limit_value`, unless
`last(lower) ≤ value ≤ last(upper)`.
"""
function require_within(
        name::Symbol, value::Real, unit::AbstractString, lower::Pair{Symbol, <:Real}, upper::Pair{Symbol, <:Real},
    )
    value >= last(lower) || throw(
        ArgumentError("$name = $(with_unit(value, unit)) is below $(first(lower)) = $(with_unit(last(lower), unit))"),
    )
    value <= last(upper) || throw(
        ArgumentError("$name = $(with_unit(value, unit)) is above $(first(upper)) = $(with_unit(last(upper), unit))"),
    )
    return value
end

"""
    check_decision(decision::CycleDecision, o::OperatingParameters, bounds::DecisionBounds) -> CycleDecision

`decision`, or an `ArgumentError` naming the quantity, its value and the violated limit
with its value: `P_I` (Pa) must lie in [`o.P_L`, `o.P_H`] and in [`P_I_min`, `P_I_max`],
checked in that order, and `t_ads` (s) in [`t_ads_min`, `t_ads_max`]. Exact
comparisons, no tolerance. Hand-built stages bypass Mocca's own check of a falling or
rising ramp, so the interface applies it. Plan Sec. 2.4; D011.
"""
function check_decision(decision::CycleDecision, o::OperatingParameters, bounds::DecisionBounds)
    require_within(:P_I, decision.P_I, "Pa", :P_L => o.P_L, :P_H => o.P_H)
    require_within(:P_I, decision.P_I, "Pa", :P_I_min => bounds.P_I_min, :P_I_max => bounds.P_I_max)
    require_within(:t_ads, decision.t_ads, "s", :t_ads_min => bounds.t_ads_min, :t_ads_max => bounds.t_ads_max)
    return decision
end

"""
    step_duration(o::OperatingParameters, step::Symbol, decision::CycleDecision) -> Real

The duration (s) of `step` in a cycle run under `decision`: `o.t_press`,
`decision.t_ads`, `o.t_bd` or `o.t_evac`. `ArgumentError` for an unknown step.
Ref: [haghpanah2013, Table 4; U9]
"""
function step_duration(o::OperatingParameters, step::Symbol, decision::CycleDecision)
    step_index(step)
    return step == :press ? o.t_press : step == :ads ? decision.t_ads : step == :bd ? o.t_bd : o.t_evac
end

"""
    check_numerics(max_dt::Real, first_dt::Real, min_dt::Real) -> Nothing

`nothing`, or an `ArgumentError` naming the key and its value in s unless
`0 < max_dt ≤ MAX_REPORT_STEP`, `0 < first_dt ≤ max_dt` and `0 ≤ min_dt ≤ first_dt`:
the largest and first report step of a step and the shortest step the short-step rule
leaves at a segment's ends. Plan Sec. 2.1, item 4; D004.
"""
function check_numerics(max_dt::Real, first_dt::Real, min_dt::Real)
    0 < max_dt <= MAX_REPORT_STEP || throw(
        ArgumentError(
            "max_dt = $(with_unit(max_dt, "s")) must satisfy 0 < max_dt ≤ MAX_REPORT_STEP = $(with_unit(MAX_REPORT_STEP, "s"))",
        ),
    )
    0 < first_dt <= max_dt || throw(
        ArgumentError(
            "first_dt = $(with_unit(first_dt, "s")) must satisfy 0 < first_dt ≤ max_dt = $(with_unit(max_dt, "s"))",
        ),
    )
    0 <= min_dt <= first_dt || throw(
        ArgumentError(
            "min_dt = $(with_unit(min_dt, "s")) must satisfy 0 ≤ min_dt ≤ first_dt = $(with_unit(first_dt, "s"))",
        ),
    )
    return nothing
end

"""
    check_segment(t_start::Real, t_end::Real) -> Nothing

`nothing`, or an `ArgumentError` naming `t_start` or `t_end` and its value in s if it is
not finite or `t_start` is negative, or naming `duration` and its value in s unless
`t_end > t_start`.
"""
function check_segment(t_start::Real, t_end::Real)
    isfinite(t_start) && t_start >= 0 ||
        throw(ArgumentError("t_start must be non-negative and finite, got $(with_unit(t_start, "s"))"))
    isfinite(t_end) || throw(ArgumentError("t_end must be finite, got $(with_unit(t_end, "s"))"))
    require_positive(:duration, t_end - t_start, "s")
    return nothing
end

"""
    step_grid(t_start::Real, t_end::Real; max_dt::Real, first_dt::Real, min_dt::Real) -> Vector{<:Real}

The end times (s, step-local) of the report steps of the segment (`t_start`, `t_end`]
of a step, the last being `t_end` itself. Step layout P3: the grid of a step does not
depend on its duration. Its doubling points are the running sums `g_k = g_{k-1} + h_k`
of `h_1 = first_dt`, `h_{k+1} = min(2 h_k, max_dt)` while `h_k < max_dt`; then every
multiple `k max_dt` above the last doubling point. The segment takes the grid points
strictly inside it and then `t_end`. Short-step rule, the start first: a first point
less than `min_dt` after `t_start`, and then a last point less than `min_dt` before
`t_end`, is dropped only if the step it merges into stays within `max_dt`; otherwise
the short step is kept. The growth limit is not applied here (`segment_steps`).
Errors are those of `check_segment` and `check_numerics`. Plan Sec. 2.3, layout P3,
and its amendment of 2026-12-09; D004.
"""
function step_grid(t_start::Real, t_end::Real; max_dt::Real, first_dt::Real, min_dt::Real)
    check_segment(t_start, t_end)
    check_numerics(max_dt, first_dt, min_dt)
    V = float(promote_type(typeof(t_start), typeof(t_end), typeof(max_dt), typeof(first_dt), typeof(min_dt)))
    points = V[]
    g, h = zero(V), V(first_dt)
    while h < max_dt && g < t_end
        g += h
        t_start < g < t_end && push!(points, g)
        h = min(2h, V(max_dt))
    end
    lowest = max(g, V(t_start))
    k = max(1, floor(Int, lowest / max_dt))
    while k * V(max_dt) <= lowest
        k += 1
    end
    while k * V(max_dt) < t_end
        push!(points, k * V(max_dt))
        k += 1
    end
    if !isempty(points) && first(points) - t_start < min_dt
        next_end = length(points) > 1 ? points[2] : V(t_end)
        next_end - t_start <= max_dt && popfirst!(points)
    end
    if !isempty(points) && t_end - last(points) < min_dt
        previous_end = length(points) > 1 ? points[end - 1] : V(t_start)
        t_end - previous_end <= max_dt && pop!(points)
    end
    push!(points, V(t_end))
    return points
end

"""
    segment_steps(t_start::Real, t_end::Real; max_dt::Real, first_dt::Real, min_dt::Real) -> Vector{<:Real}

The lengths (s) of the report steps of the segment (`t_start`, `t_end`] of a step, the
differences of `[t_start; step_grid(...)]`. `ArgumentError` from `step_grid`, or, naming
both steps in s and their positions, if a step is more than `MAX_STEP_GROWTH` times the
one before it in the list (Jutul would split it within one call). A step exactly
`MAX_STEP_GROWTH` times its predecessor is accepted; the first step is not limited.
Plan Sec. 2.3; Sec. 11, finding (2); D004.
"""
function segment_steps(t_start::Real, t_end::Real; max_dt::Real, first_dt::Real, min_dt::Real)
    grid = step_grid(t_start, t_end; max_dt, first_dt, min_dt)
    steps = diff([convert(eltype(grid), t_start); grid])
    k = growth_break(steps)
    k === nothing || throw(ArgumentError(growth_message(steps, k)))
    return steps
end

"""
    restarted_grid(t_start::Real, t_end::Real; max_dt::Real, first_dt::Real, min_dt::Real) -> Vector{<:Real}

The end times (s, step-local) of the report steps of the segment (`t_start`, `t_end`] of
a step when the segment restarts the step ramp at `t_start`: layout P3 from 0 over the
segment's length (`step_grid(0, t_end - t_start)`, its short-step rule included), every
point but the last shifted by `t_start`, then `t_end` itself. A shifted point that rounds
to `t_end` or beyond is dropped. The first report step is `first_dt` unless the segment
is shorter than the first doubling point allows. The growth limit is not applied here.
Errors are those of `check_segment` and `step_grid`. Filter plan question 9 (c); D012.
"""
function restarted_grid(t_start::Real, t_end::Real; max_dt::Real, first_dt::Real, min_dt::Real)
    check_segment(t_start, t_end)
    V = float(promote_type(typeof(t_start), typeof(t_end), typeof(max_dt), typeof(first_dt), typeof(min_dt)))
    relative = step_grid(zero(V), V(t_end) - V(t_start); max_dt, first_dt, min_dt)
    points = V[]
    for g in relative[1:(end - 1)]
        point = V(t_start) + g
        point < t_end && push!(points, point)
    end
    push!(points, V(t_end))
    return points
end

"""
    growth_break(steps::AbstractVector{<:Real}) -> Union{Nothing, Int}

The position of the first report step (s) more than `MAX_STEP_GROWTH` times the one
before it in `steps` (s), or `nothing`.
"""
function growth_break(steps::AbstractVector{<:Real})
    for k in 2:length(steps)
        steps[k] > MAX_STEP_GROWTH * steps[k - 1] && return k
    end
    return nothing
end

"""
    growth_message(steps::AbstractVector{<:Real}, k::Integer) -> String

The text naming report step `k` of `steps` (s) and the one before it, with their lengths
in s, as more than `MAX_STEP_GROWTH` times apart.
"""
function growth_message(steps::AbstractVector{<:Real}, k::Integer)
    return "report step $k of $(with_unit(steps[k], "s")) is more than $MAX_STEP_GROWTH times " *
        "report step $(k - 1) of $(with_unit(steps[k - 1], "s"))"
end

"""
    check_whole_step_growth(max_dt::Real, first_dt::Real, min_dt::Real) -> Nothing

`nothing`, or an `ArgumentError` naming `first_dt` and `max_dt` in s and the two
offending report steps, if the report steps of a whole step from 0 s
(`segment_steps`'s list, layout P3) have one more than `MAX_STEP_GROWTH` times the one
before it, which Jutul would split within one call. Errors of `check_numerics` first.
Segments that start off the grid can still be refused by `segment_steps`. Plan Sec. 11,
finding (2); D004.
"""
function check_whole_step_growth(max_dt::Real, first_dt::Real, min_dt::Real)
    check_numerics(max_dt, first_dt, min_dt)
    # The doubling points end below 2 max_dt, so by 4 max_dt the list has reached the
    # multiples of max_dt and every later step is max_dt.
    grid = step_grid(zero(max_dt), 4 * max_dt; max_dt, first_dt, min_dt)
    steps = diff([zero(eltype(grid)); grid])
    k = growth_break(steps)
    k === nothing && return nothing
    throw(
        ArgumentError(
            "first_dt = $(with_unit(first_dt, "s")) and max_dt = $(with_unit(max_dt, "s")) give a whole-step " *
                "report-step list from 0 s that breaks the growth limit: $(growth_message(steps, k))",
        ),
    )
end

"""
    compiled_stages(process::Mocca.Process) -> Vector{Mocca.Stage}

The stages Mocca compiled for the cycle of `process`, in schedule order (`Mocca.stages`,
not exported by Mocca), as a newly allocated vector.
"""
compiled_stages(process::Mocca.Process) = collect(Mocca.Stage, Mocca.stages(process))

"""
    segment_ramp(compiled::Mocca.ExponentialRamp, P_start::Real, P_end::Real, elapsed::Real) -> Mocca.ExponentialRamp

The boundary pressure (Pa) of a valve step for a segment that starts `elapsed` (s) after
the start of the step: from `P_start` towards `P_end` (Pa) at the rate λ (s⁻¹) of the
`compiled` ramp, with its time origin at the start of the step, so that at segment-local
time `t` it is `P_end + (P_start - P_end) exp(-λ (t + elapsed))`.
Ref: [haghpanah2013, Eqs. (57)-(59); U11 (a)]
"""
function segment_ramp(compiled::Mocca.ExponentialRamp, P_start::Real, P_end::Real, elapsed::Real)
    return Mocca.ExponentialRamp(P_start, P_end, compiled.λ; t0 = zero(elapsed) - elapsed)
end

"""
    feed_composition(feed::FeedInput) -> Vector{<:Real}

The feed composition `[y_feed, 1 - y_feed]` (CO2, N2; 1) as a newly allocated vector.
"""
feed_composition(feed::FeedInput) = [feed.y_feed, 1 - feed.y_feed]

"""
    segment_stage(model::CycleModel, position::CyclePosition, duration::Real, decision::CycleDecision, feed::FeedInput) -> Mocca.Stage

The Mocca stage of one segment of the step of `position`, `duration` (s) long and
starting `position.elapsed` (s) after the start of the step, under `decision` and with
the applied `feed`: `build_segment_stage` with the model's operating parameters,
decision bounds and the stage Mocca compiled for that step. The method on `CycleModel`
is defined with the model (`src/plant/model.jl`).
Ref: [haghpanah2013, Eqs. (57)-(59); U11 (a)]; D011; D012
"""
function segment_stage end

"""
    build_segment_stage(o::OperatingParameters, bounds::DecisionBounds, compiled::Mocca.Stage, position::CyclePosition, duration::Real, decision::CycleDecision, feed::FeedInput) -> Mocca.Stage

One Mocca stage, named as the `compiled` stage of the step of `position`, of length
`duration` (s), setting only the devices `compiled` sets:
- `:press`: the feed valve's inlet ramps from `o.P_L` to `o.P_H` (Eq. (57));
- `:ads`: the feed's volumetric flow is the compiled rate (m³ s⁻¹) times
  `feed.v_feed / o.v_feed`; the product valve's outlet is the compiled one;
- `:bd`: the product valve's outlet ramps from `o.P_H` to `decision.P_I` (Eq. (58));
- `:evac`: the extract valve's outlet ramps from `decision.P_I` to `o.P_L` (Eq. (59)).
Each ramp takes λ from the compiled ramp and its time origin at the start of the step
(U11 (a); `segment_ramp`). The feed inlet composition of `:press` and `:ads` is
`[feed.y_feed, 1 - feed.y_feed]`; the other port conditions keep the compiled pressure
(Pa) and temperature (K) and a copy of the compiled composition, so the extract
backflow keeps the build-time feed composition (D012). Every composition is a newly
allocated vector. Valve laws are the compiled ones. `ArgumentError` unless `duration`
is positive and finite, and those of `check_decision`.
Ref: [haghpanah2013, Eqs. (57)-(59); U11 (a)]; D011; D012
"""
function build_segment_stage(
        o::OperatingParameters, bounds::DecisionBounds, compiled::Mocca.Stage, position::CyclePosition,
        duration::Real, decision::CycleDecision, feed::FeedInput,
    )
    require_positive_finite(:duration, duration, "s")
    check_decision(decision, o, bounds)
    step, elapsed, settings = position.step, position.elapsed, compiled.settings
    copied = (c::Mocca.PortCondition) -> Mocca.PortCondition(c.pressure, c.temperature, copy(c.composition))
    devices = if step == :press
        valve = settings[FEED_DEVICE]
        inlet = valve.inlet
        ramp = segment_ramp(inlet.pressure, o.P_L, o.P_H, elapsed)
        (FEED_DEVICE => (law = valve.law, inlet = Mocca.PortCondition(ramp, inlet.temperature, feed_composition(feed))),)
    elseif step == :ads
        flow, product = settings[FEED_DEVICE], settings[PRODUCT_DEVICE]
        law = Mocca.VolumetricFlow(flow.law.rate * (feed.v_feed / o.v_feed))
        inlet = Mocca.PortCondition(flow.inlet.pressure, flow.inlet.temperature, feed_composition(feed))
        (FEED_DEVICE => (law = law, inlet = inlet), PRODUCT_DEVICE => (law = product.law, outlet = copied(product.outlet)))
    elseif step == :bd
        valve = settings[PRODUCT_DEVICE]
        outlet = valve.outlet
        ramp = segment_ramp(outlet.pressure, o.P_H, decision.P_I, elapsed)
        (PRODUCT_DEVICE => (law = valve.law, outlet = Mocca.PortCondition(ramp, outlet.temperature, copy(outlet.composition))),)
    else
        valve = settings[EXTRACT_DEVICE]
        outlet = valve.outlet
        ramp = segment_ramp(outlet.pressure, decision.P_I, o.P_L, elapsed)
        (EXTRACT_DEVICE => (law = valve.law, outlet = Mocca.PortCondition(ramp, outlet.temperature, copy(outlet.composition))),)
    end
    return Mocca.Stage(compiled.name, duration, devices...)
end
