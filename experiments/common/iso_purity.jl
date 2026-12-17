# The grid bisection of an iso-purity cell (docs/plans/mpc-official-runs.md, Sec. 2.4):
# for one or two purity targets in one chain, the smallest t_ads on a grid in a box at
# which the purity is at least the target, with no evaluation repeated. Loads no package,
# so that tests and tools/iso_purity_configs.jl include it alone; experiments/
# iso_purity_cell.jl runs it on Newton steady states.

"""
    grid_time(j::Integer, t_low::Real, t_high::Real, Δ::Real, n::Integer) -> Float64

The grid point j of the box [t_low, t_high] (s) at the step Δ (s), n steps: `t_high`
itself for j = n, otherwise t_low + jΔ rounded to 1e-10 s, so that a decimal grid point
is written as it reads (as the retune's `grid_bisection`).
"""
function grid_time(j::Integer, t_low::Real, t_high::Real, Δ::Real, n::Integer)
    j == n && return Float64(t_high)
    return round(t_low + j * Δ; digits = 10)
end

"""
    grid_steps(t_low::Real, t_high::Real, Δ::Real) -> Int

The number of grid steps n = (t_high - t_low)/Δ of the box [t_low, t_high] (s) at the
step Δ (s); an `ArgumentError`, naming the values in s, unless t_low < t_high, Δ does not
exceed the box and t_high lies on the grid.
"""
function grid_steps(t_low::Real, t_high::Real, Δ::Real)
    t_low < t_high || throw(ArgumentError("[cell] t_ads_low = $t_low s must lie below t_ads_high = $t_high s"))
    steps = (t_high - t_low) / Δ
    n = round(Int, steps)
    n >= 1 || throw(ArgumentError("[cell] dt_resolution = $Δ s must not exceed t_ads_high - t_ads_low = $(t_high - t_low) s"))
    # A tolerance far below one grid step and far above the round-off of the decimal ends.
    isapprox(steps, n; atol = 1.0e-6) ||
        throw(ArgumentError("[cell] t_ads_high = $t_high s is not on the grid of dt_resolution = $Δ s from t_ads_low = $t_low s"))
    return n
end

"""
    chain_evaluation_bound(n::Integer, targets::Integer) -> Int

An upper bound on the evaluations of `iso_purity_chain` on a grid of `n` steps with
`targets` targets: the two box ends, and for each target at most ceil(log2 w) bisection
steps from a bracket of w <= n steps.
"""
chain_evaluation_bound(n::Integer, targets::Integer) = 2 + targets * ceil(Int, log2(n))

"""
    iso_purity_chain(evaluate::Any, t_low::Real, t_high::Real, Δ::Real, targets::AbstractVector{<:Real}) -> NamedTuple

The smallest grid t_ads (s) in the box [t_low, t_high] at the step Δ (s) with purity at
least each of `targets` (1), in order, in one chain (plan Sec. 2.4). `evaluate(t, i)`
returns `(; purity, valid)` at t for target i; `valid` is false for an evaluation that
fails criterion M1.

For each target, both box ends are evaluated if not already (the lower first). The upper
end of the bracket is then the smallest recorded grid point with purity at least the
target, the lower end the largest recorded point below it with purity below the target,
and the bracket is halved on the grid until its ends are adjacent. For the first target
that is the retune's bisection; a later target starts from the evaluations already
recorded, so no grid point is evaluated twice. Status of each target: `"found"` (t_ads
above the lower end), `"lower_end_feasible"`, `"infeasible_in_bounds"` (purity below the
target at every recorded point, the upper end included), or `"stopped_M1"`: once an
evaluation is not valid, nothing more is evaluated and it and every later target are
stopped.

Returns `targets`, one NamedTuple per target with `target`, `status`, `t_ads`, `purity`,
`t_below` and `purity_below` (`nothing` where there is none) and the box ends'
`purity_low` and `purity_high`; `evaluations` as `(; t, purity, target)` in order;
`monotone`, whether the recorded purities do not decrease with t; `stopped_at`, the time
of the evaluation that was not valid, or `nothing`; and the grid's `n`.
"""
function iso_purity_chain(evaluate::Any, t_low::Real, t_high::Real, Δ::Real, targets::AbstractVector{<:Real})
    n = grid_steps(t_low, t_high, Δ)
    recorded = Dict{Int, Float64}()
    evaluations = @NamedTuple{t::Float64, purity::Float64, target::Int}[]
    stopped_at = Ref{Union{Nothing, Float64}}(nothing)
    value = (j::Integer, i::Integer) -> begin
        haskey(recorded, j) && return recorded[j]
        t = grid_time(j, t_low, t_high, Δ, n)
        r = evaluate(t, i)
        purity = Float64(r.purity)
        push!(evaluations, (; t, purity, target = Int(i)))
        recorded[j] = purity
        r.valid || (stopped_at[] = t)
        return purity
    end
    stopped = () -> stopped_at[] !== nothing
    results = NamedTuple[]
    for (i, target) in enumerate(targets)
        status = "stopped_M1"
        j_high, j_low = nothing, nothing
        if !stopped()
            value(0, i)
            stopped() || value(n, i)
        end
        if !stopped()
            above = [j for (j, v) in recorded if v >= target]
            if isempty(above)
                status = "infeasible_in_bounds"
            else
                j_high = minimum(above)
                if j_high == 0
                    status = "lower_end_feasible"
                else
                    j_low = maximum(j for (j, v) in recorded if v < target && j < j_high)
                    while j_high - j_low > 1 && !stopped()
                        j = (j_low + j_high) ÷ 2
                        v = value(j, i)
                        stopped() && break
                        v >= target ? (j_high = j) : (j_low = j)
                    end
                    status = stopped() ? "stopped_M1" : "found"
                end
            end
        end
        decided = status in ("found", "lower_end_feasible")
        at = (j::Union{Nothing, Integer}) -> (decided && j !== nothing) ? grid_time(j, t_low, t_high, Δ, n) : nothing
        level = (j::Union{Nothing, Integer}) -> (decided && j !== nothing) ? recorded[j] : nothing
        push!(
            results, (;
                target = Float64(target), status, t_ads = at(j_high), purity = level(j_high), t_below = at(j_low),
                purity_below = level(j_low), purity_low = get(recorded, 0, nothing), purity_high = get(recorded, n, nothing),
            ),
        )
    end
    sorted = sort(evaluations; by = e -> e.t)
    return (; targets = results, evaluations, monotone = issorted([e.purity for e in sorted]), stopped_at = stopped_at[], n)
end
