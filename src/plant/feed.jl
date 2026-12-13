# Plant interface, W9: feed trajectories, piecewise constant over holds (plan Sec. 2.5,
# option (b)), and the parametric family of Sec. 2.11 (question 17 (a)): load levels
# joined by linear ramps, mapped through a load table, with correlated first-order
# autoregressive noise, rejected (never clipped) when they leave the run class's range.
# Times in s from the start of the run; y_feed is the CO2 mole fraction (1); the flow
# factor (1) multiplies the reference velocity v_ref (m s⁻¹). D012.

"""
    FeedTrajectory{V <: Real}

A feed held constant between hold starts: its `kind` (`:constant`, `:table` or
`:parametric`), the hold start times `t` (s from the start of the run; `t[1] = 0`,
strictly increasing), the CO2 mole fraction `y_feed` (1) and the flow factor
`flow_factor` (1) held from each, the reference velocity `v_ref` (m s⁻¹) the factor
multiplies, and the end `t_end` (s) of the trajectory (`Inf` for a constant feed).
Plan Secs. 2.5, 2.11; D012.
"""
struct FeedTrajectory{V <: Real}
    kind::Symbol
    t::Vector{V}
    y_feed::Vector{V}
    flow_factor::Vector{V}
    v_ref::V
    t_end::V
    function FeedTrajectory{V}(
            kind::Symbol, t::AbstractVector{<:Real}, y_feed::AbstractVector{<:Real},
            flow_factor::AbstractVector{<:Real}, v_ref::Real, t_end::Real,
        ) where {V <: Real}
        kind in (:constant, :table, :parametric) ||
            throw(ArgumentError("kind must be :constant, :table or :parametric, got $(repr(kind))"))
        n = length(t)
        n >= 1 || throw(ArgumentError("a feed trajectory needs at least one hold, got none"))
        length(y_feed) == n && length(flow_factor) == n || throw(
            ArgumentError("t, y_feed and flow_factor must have equal lengths, got $n, $(length(y_feed)) and $(length(flow_factor))"),
        )
        iszero(first(t)) || throw(ArgumentError("the first hold must start at 0 s, got $(with_unit(first(t), "s"))"))
        all(k -> t[k] > t[k - 1], 2:n) || throw(ArgumentError("hold start times must increase strictly, got $t s"))
        t_end >= last(t) || throw(
            ArgumentError("t_end = $(with_unit(t_end, "s")) precedes the last hold start $(with_unit(last(t), "s"))"),
        )
        lower, upper = MOCCA_BOUNDS.y
        for k in 1:n
            isfinite(y_feed[k]) && lower <= y_feed[k] <= upper || throw(
                ArgumentError("y_feed = $(y_feed[k]) (dimensionless) at $(with_unit(t[k], "s")) is outside Mocca's bounds [$lower, $upper]"),
            )
            require_positive_finite(:flow_factor, flow_factor[k], "")
        end
        require_positive_finite(:v_ref, v_ref, "m s⁻¹")
        return new{V}(kind, t, y_feed, flow_factor, v_ref, t_end)
    end
end

function FeedTrajectory(
        kind::Symbol, t::AbstractVector{<:Real}, y_feed::AbstractVector{<:Real}, flow_factor::AbstractVector{<:Real},
        v_ref::Real, t_end::Real,
    )
    V = promote_type(eltype(t), eltype(y_feed), eltype(flow_factor), typeof(v_ref), typeof(t_end))
    return FeedTrajectory{V}(kind, t, y_feed, flow_factor, v_ref, t_end)
end

"""
    constant_feed(feed::FeedInput) -> FeedTrajectory

The trajectory that holds `feed` for ever: kind `:constant`, one hold from 0 s with the
flow factor 1 on `v_ref = feed.v_feed` (m s⁻¹).
"""
function constant_feed(feed::FeedInput)
    V = typeof(feed.y_feed)
    return FeedTrajectory{V}(:constant, [zero(V)], [feed.y_feed], [one(V)], feed.v_feed, V(Inf))
end

"""
    table_feed(t::AbstractVector{<:Real}, y_feed::AbstractVector{<:Real}, flow_factor::AbstractVector{<:Real}; v_ref::Real, t_end::Real) -> FeedTrajectory

A trajectory of kind `:table` from its hold start times `t` (s), CO2 fractions `y_feed`
(1), flow factors (1), reference velocity `v_ref` (m s⁻¹) and end `t_end` (s). Errors
as `FeedTrajectory`.
"""
function table_feed(
        t::AbstractVector{<:Real}, y_feed::AbstractVector{<:Real}, flow_factor::AbstractVector{<:Real};
        v_ref::Real, t_end::Real,
    )
    return FeedTrajectory(:table, t, y_feed, flow_factor, v_ref, t_end)
end

"""
    hold_index(trajectory::FeedTrajectory, t::Real) -> Int

The hold in force at the time `t` (s): the last hold start at or before `t`.
`ArgumentError` naming `t` and the range in s outside [0, `t_end`].
"""
function hold_index(trajectory::FeedTrajectory, t::Real)
    0 <= t <= trajectory.t_end || throw(
        ArgumentError("t = $(with_unit(t, "s")) lies outside the feed trajectory [0, $(with_unit(trajectory.t_end, "s"))]"),
    )
    return searchsortedlast(trajectory.t, t)
end

"""
    feed_at(trajectory::FeedTrajectory, t::Real) -> FeedInput

The feed in force at the time `t` (s): `FeedInput(y_feed, flow_factor * v_ref)` of the
last hold start at or before `t`. Errors of `hold_index`.
"""
function feed_at(trajectory::FeedTrajectory, t::Real)
    k = hold_index(trajectory, t)
    return FeedInput(trajectory.y_feed[k], trajectory.flow_factor[k] * trajectory.v_ref)
end

"""
    hold_times(trajectory::FeedTrajectory, t_start::Real, t_end::Real) -> Vector{<:Real}

The hold start times (s) strictly inside (`t_start`, `t_end`) (s), where a segment of
the plant has to end (plan Sec. 2.5, option (b)).
"""
hold_times(trajectory::FeedTrajectory, t_start::Real, t_end::Real) = filter(t -> t_start < t < t_end, trajectory.t)

"""
    segment_feed(trajectory::FeedTrajectory, t_start::Real, t_end::Real) -> FeedInput

The feed applied over the segment from `t_start` to `t_end` (s): the trajectory's value
at the segment's start, held. `ArgumentError` naming the times in s if a hold starts
inside the segment, unless `t_end > t_start`, and those of `hold_index` for both ends.
Plan Sec. 2.5, option (b); D012.
"""
function segment_feed(trajectory::FeedTrajectory, t_start::Real, t_end::Real)
    t_end > t_start || throw(ArgumentError("t_end = $(with_unit(t_end, "s")) must exceed t_start = $(with_unit(t_start, "s"))"))
    hold_index(trajectory, t_end)
    inside = hold_times(trajectory, t_start, t_end)
    isempty(inside) || throw(
        ArgumentError(
            "the segment from $(with_unit(t_start, "s")) to $(with_unit(t_end, "s")) contains the hold start(s) $inside s; " *
                "segments end at hold times",
        ),
    )
    return feed_at(trajectory, t_start)
end

"""
    FeedDesign{V <: Real}

The parametric feed family of plan Sec. 2.11 for one run class: the hold interval `hold`
Δ (s) and the trajectory's `duration` (s); the reference velocity `v_ref` (m s⁻¹); the
range `load_range` the load levels are drawn from (load, in the unit of `load_table`),
the time `level_dwell` (s) each level is held and the `ramp_rate` (load s⁻¹) of the
linear ramps between levels; the load relation, `y_table` (1) and `flow_table` (1)
against `load_table`, interpolated linearly; the noise standard deviations `σ_y`,
`σ_f` (1) and time constants `θ_y`, `θ_f` (s) of the first-order autoregressive noises
on y_feed and the flow factor, and the correlation `ρ` (1) of their innovations; and the
run class's ranges `y_range` and `flow_range` (1), outside which a trajectory is
rejected. No number of this family is a cited value (plan Sec. 2.11).

    FeedDesign(; hold::Real, duration::Real, v_ref::Real, load_range::Tuple{Real, Real}, level_dwell::Real, ramp_rate::Real, load_table::AbstractVector{<:Real}, y_table::AbstractVector{<:Real}, flow_table::AbstractVector{<:Real}, σ_y::Real, θ_y::Real, σ_f::Real, θ_f::Real, ρ::Real, y_range::Tuple{Real, Real}, flow_range::Tuple{Real, Real}) -> FeedDesign

`ArgumentError` naming the key and value for: `hold`, `duration`, `v_ref`,
`level_dwell`, `ramp_rate`, `θ_y`, `θ_f` not positive and finite; `σ_y`, `σ_f` negative
or not finite; `|ρ| > 1`; a range whose lower end exceeds its upper end; a `y_range`
outside Mocca's bounds on y or a `flow_range` not above zero; tables of unequal length,
shorter than two, or with loads not strictly increasing; a `load_range` outside the
load table.
"""
struct FeedDesign{V <: Real}
    hold::V
    duration::V
    v_ref::V
    load_range::Tuple{V, V}
    level_dwell::V
    ramp_rate::V
    load_table::Vector{V}
    y_table::Vector{V}
    flow_table::Vector{V}
    σ_y::V
    θ_y::V
    σ_f::V
    θ_f::V
    ρ::V
    y_range::Tuple{V, V}
    flow_range::Tuple{V, V}
end

function FeedDesign(;
        hold::Real, duration::Real, v_ref::Real, load_range::Tuple{Real, Real}, level_dwell::Real, ramp_rate::Real,
        load_table::AbstractVector{<:Real}, y_table::AbstractVector{<:Real}, flow_table::AbstractVector{<:Real},
        σ_y::Real, θ_y::Real, σ_f::Real, θ_f::Real, ρ::Real, y_range::Tuple{Real, Real}, flow_range::Tuple{Real, Real},
    )
    for (name, value, unit) in (
            (:hold, hold, "s"), (:duration, duration, "s"), (:v_ref, v_ref, "m s⁻¹"),
            (:level_dwell, level_dwell, "s"), (:ramp_rate, ramp_rate, "load s⁻¹"), (:θ_y, θ_y, "s"), (:θ_f, θ_f, "s"),
        )
        require_positive_finite(name, value, unit)
    end
    for (name, value) in ((:σ_y, σ_y), (:σ_f, σ_f))
        isfinite(value) && value >= 0 || throw(ArgumentError("$name must be non-negative and finite, got $value (dimensionless)"))
    end
    isfinite(ρ) && abs(ρ) <= 1 || throw(ArgumentError("ρ must lie in [-1, 1], got $ρ (dimensionless)"))
    for (name, range) in ((:load_range, load_range), (:y_range, y_range), (:flow_range, flow_range))
        all(isfinite, range) && range[1] <= range[2] ||
            throw(ArgumentError("$name must be finite with its lower end first, got $range"))
    end
    lower, upper = MOCCA_BOUNDS.y
    lower <= y_range[1] && y_range[2] <= upper ||
        throw(ArgumentError("y_range = $y_range (dimensionless) must lie within Mocca's bounds [$lower, $upper]"))
    flow_range[1] > 0 || throw(ArgumentError("flow_range = $flow_range (dimensionless) must lie above zero"))
    n = length(load_table)
    n >= 2 && length(y_table) == n && length(flow_table) == n || throw(
        ArgumentError(
            "load_table, y_table and flow_table must have equal lengths of at least 2, got $n, " *
                "$(length(y_table)) and $(length(flow_table))",
        ),
    )
    all(k -> load_table[k] > load_table[k - 1], 2:n) ||
        throw(ArgumentError("load_table must increase strictly, got $load_table"))
    first(load_table) <= load_range[1] && load_range[2] <= last(load_table) ||
        throw(ArgumentError("load_range = $load_range must lie within the load table [$(first(load_table)), $(last(load_table))]"))
    V = promote_type(
        typeof(hold), typeof(duration), typeof(v_ref), typeof.(load_range)..., typeof(level_dwell), typeof(ramp_rate),
        eltype(load_table), eltype(y_table), eltype(flow_table), typeof(σ_y), typeof(θ_y), typeof(σ_f), typeof(θ_f),
        typeof(ρ), typeof.(y_range)..., typeof.(flow_range)...,
    )
    return FeedDesign{V}(
        hold, duration, v_ref, load_range, level_dwell, ramp_rate, load_table, y_table, flow_table, σ_y, θ_y, σ_f,
        θ_f, ρ, y_range, flow_range,
    )
end

"""
    ar1_coefficient(Δ::Real, θ::Real) -> Real

The coefficient φ = exp(-Δ/θ) (1) of a first-order autoregressive process sampled every
`Δ` (s) with the time constant `θ` (s). Plan Sec. 2.11.
"""
ar1_coefficient(Δ::Real, θ::Real) = exp(-Δ / θ)

"""
    ar1_noise(x_0::Real, ε::AbstractVector{<:Real}, σ::Real, φ::Real) -> Vector{<:Real}

The values x_1 = `x_0`, x_{k+1} = φ x_k + σ √(1 - φ²) ε_k for the given innovations `ε`
(1): `length(ε) + 1` values in the unit of `σ`. With x_0 drawn with standard deviation
`σ`, the process is stationary with that standard deviation. Plan Sec. 2.11.
"""
function ar1_noise(x_0::Real, ε::AbstractVector{<:Real}, σ::Real, φ::Real)
    x = [float(promote_type(typeof(x_0), eltype(ε), typeof(σ), typeof(φ)))(x_0)]
    for k in eachindex(ε)
        push!(x, φ * x[end] + σ * sqrt(1 - φ^2) * ε[k])
    end
    return x
end

"""
    correlated_innovations(ε₁::AbstractVector{<:Real}, η::AbstractVector{<:Real}, ρ::Real) -> Vector{<:Real}

ε₂ = ρ ε₁ + √(1 - ρ²) η (1), element by element: with `ε₁` and `η` independent standard
normal, ε₂ is standard normal with correlation `ρ` to `ε₁`. `ArgumentError` for unequal
lengths or `|ρ| > 1`. Plan Sec. 2.11.
"""
function correlated_innovations(ε₁::AbstractVector{<:Real}, η::AbstractVector{<:Real}, ρ::Real)
    length(ε₁) == length(η) || throw(ArgumentError("ε₁ and η must have equal lengths, got $(length(ε₁)) and $(length(η))"))
    abs(ρ) <= 1 || throw(ArgumentError("ρ must lie in [-1, 1], got $ρ (dimensionless)"))
    return [ρ * ε₁[k] + sqrt(1 - ρ^2) * η[k] for k in eachindex(ε₁, η)]
end

"""
    feed_innovations(rng::StableRNG, n::Integer, ρ::Real) -> Tuple{Vector, Vector}

`(ε₁, ε₂)`: `n` pairs of standard normal innovations (1) drawn from the stream `rng` (a
`StableRNG`, question 15, so the stream is the same on every Julia version) as
`(ε₁[k], η[k])` for k = 1 to `n`, in that order, with `ε₂ = correlated_innovations(ε₁,
η, ρ)`. Plan Sec. 2.11.
"""
function feed_innovations(rng::StableRNG, n::Integer, ρ::Real)
    ε₁, η = Vector{Float64}(undef, n), Vector{Float64}(undef, n)
    for k in 1:n
        ε₁[k] = randn(rng)
        η[k] = randn(rng)
    end
    return ε₁, correlated_innovations(ε₁, η, ρ)
end

"""
    load_schedule(rng::StableRNG, design::FeedDesign) -> Tuple{Vector, Vector}

`(times, loads)`: the breakpoints (s, load) of the piecewise-linear load over
`design.duration`: the first level, drawn as `lo + (hi - lo) rand(rng)` from
`design.load_range`, is held `level_dwell` from 0 s, then the load ramps at `ramp_rate`
to the next level drawn the same way, which is held `level_dwell`, and so on, until the
breakpoints reach the duration. Levels are drawn one at a time, in order. Plan
Sec. 2.11.
"""
function load_schedule(rng::StableRNG, design::FeedDesign)
    lo, hi = design.load_range
    level = lo + (hi - lo) * rand(rng)
    times, loads = [zero(design.duration)], [level]
    while true
        push!(times, last(times) + design.level_dwell)
        push!(loads, level)
        last(times) >= design.duration && break
        next = lo + (hi - lo) * rand(rng)
        push!(times, last(times) + abs(next - level) / design.ramp_rate)
        push!(loads, next)
        level = next
        last(times) >= design.duration && break
    end
    return times, loads
end

"""
    interpolate(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, x_0::Real, name::AbstractString) -> Real

`y` interpolated linearly in the strictly increasing `x` at `x_0`; `ArgumentError`
naming `name` and the range if `x_0` lies outside it (no extrapolation).
"""
function interpolate(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, x_0::Real, name::AbstractString)
    first(x) <= x_0 <= last(x) ||
        throw(ArgumentError("$name = $x_0 lies outside [$(first(x)), $(last(x))]; it is not extrapolated"))
    k = searchsortedlast(x, x_0)
    k == lastindex(x) && return y[k]
    w = (x_0 - x[k]) / (x[k + 1] - x[k])
    return y[k] + w * (y[k + 1] - y[k])
end

"""
    load_at(times::AbstractVector{<:Real}, loads::AbstractVector{<:Real}, t::Real) -> Real

The load at the time `t` (s) of the piecewise-linear schedule with breakpoints `times`
(s) and `loads`; `ArgumentError` outside the breakpoints.
"""
load_at(times::AbstractVector{<:Real}, loads::AbstractVector{<:Real}, t::Real) = interpolate(times, loads, t, "t")

"""
    load_relation(design::FeedDesign, load::Real) -> Tuple{Real, Real}

`(y_feed, flow_factor)` (1, 1) at `load` by linear interpolation of the design's load
table; `ArgumentError` outside the table. Plan Sec. 2.11.
"""
function load_relation(design::FeedDesign, load::Real)
    return (
        interpolate(design.load_table, design.y_table, load, "load"),
        interpolate(design.load_table, design.flow_table, load, "load"),
    )
end

"""
    feed_trajectory(rng::StableRNG, design::FeedDesign) -> Union{Nothing, FeedTrajectory}

One draw of the parametric family: a trajectory of kind `:parametric` with holds at
t_k = (k - 1) Δ (s), k = 1 to n = ceil(duration/Δ), ending at `design.duration` (s), or
`nothing` if a value leaves the class range (the draw is rejected; nothing is clipped).
Draw order from `rng`: the load levels (`load_schedule`), then `feed_innovations(rng, n,
ρ)`. The noises are `ar1_noise` with x_0 = σ ε[1] (a stationary start) on the
innovations ε[2:n], ε₁ for y_feed and ε₂ for the flow factor, with
φ = `ar1_coefficient(Δ, θ)`; y_k and the flow factor are the load relation at the load
of t_k plus their noise. Plan Sec. 2.11; question 17 (a).
"""
function feed_trajectory(rng::StableRNG, design::FeedDesign)
    Δ = design.hold
    n = ceil(Int, design.duration / Δ)
    times, loads = load_schedule(rng, design)
    ε₁, ε₂ = feed_innovations(rng, n, design.ρ)
    x_y = ar1_noise(design.σ_y * ε₁[1], ε₁[2:n], design.σ_y, ar1_coefficient(Δ, design.θ_y))
    x_f = ar1_noise(design.σ_f * ε₂[1], ε₂[2:n], design.σ_f, ar1_coefficient(Δ, design.θ_f))
    t = [(k - 1) * Δ for k in 1:n]
    relation = [load_relation(design, load_at(times, loads, t_k)) for t_k in t]
    y_feed = first.(relation) .+ x_y
    flow_factor = last.(relation) .+ x_f
    inside = (values::AbstractVector{<:Real}, range::Tuple{Real, Real}) -> all(v -> range[1] <= v <= range[2], values)
    inside(y_feed, design.y_range) && inside(flow_factor, design.flow_range) || return nothing
    return FeedTrajectory(:parametric, t, y_feed, flow_factor, design.v_ref, design.duration)
end

"""
    accepted_feed_trajectory(make_rng::Base.Callable, seeds::AbstractVector{<:Integer}, design::FeedDesign) -> NamedTuple

`(; trajectory, seed, rejections)`: the first trajectory `feed_trajectory(make_rng(seed),
design)` accepts over `seeds` in order, its seed, and the number of seeds rejected before
it. `make_rng` maps a seed to the run's feed stream. `ArgumentError` naming the number
of seeds if every one is rejected. Plan Sec. 2.11 (rejection rule).
"""
function accepted_feed_trajectory(make_rng::Base.Callable, seeds::AbstractVector{<:Integer}, design::FeedDesign)
    for (k, seed) in enumerate(seeds)
        trajectory = feed_trajectory(make_rng(seed), design)
        trajectory === nothing || return (; trajectory, seed, rejections = k - 1)
    end
    throw(ArgumentError("all $(length(seeds)) seeds give trajectories outside the class range"))
end
