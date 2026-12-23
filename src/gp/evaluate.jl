# Evaluation of a fitted GP on the test runs (docs/plans/pse-gaussian-processes.md,
# Sec. 6; test list 3): bins in the feed CO2 fraction, the error of the predictive mean
# per bin, plant groups, the evaluation domain and the regions of the training range, and
# per-run calibration with its spread across runs. Project definitions approved with the
# plan (2026-12-23); y_feed is a mole fraction, outputs in their own units.

"""
    feed_bin_edges(lo::Real, hi::Real, width::Real) -> Vector{Float64}

The edges lo, lo + width, ..., hi of the y_feed bins, as a Julia range (so that, for
example, 0.12 and 0.129 of the range 0.119:0.001:0.153 are those literals exactly).
Throws if `width` does not divide hi - lo.
"""
function feed_bin_edges(lo::Real, hi::Real, width::Real)
    width > 0 && hi > lo || throw(ArgumentError("bins need lo < hi and a positive width, got $lo, $hi, $width"))
    edges = collect(Float64, range(lo, hi; step = width))
    edges[end] == hi || throw(ArgumentError("bin width $width does not divide the range $lo to $hi"))
    return edges
end

"""
    feed_bin(y::Real, edges::AbstractVector{<:Real}) -> Int

The bin k of `y` with edges[k] <= y < edges[k + 1] (closed below, open above). Throws,
naming `y`, if it lies outside the edges.
"""
function feed_bin(y::Real, edges::AbstractVector{<:Real})
    k = searchsortedlast(edges, y)
    1 <= k < length(edges) || throw(ArgumentError("y_feed = $y lies outside the bin edges $(first(edges)) to $(last(edges))"))
    return k
end

"""
    prediction_error(y::AbstractVector{<:Real}, mu::AbstractVector{<:Real}) -> NamedTuple

`n`, the mean error mean(mu - y) (positive for over-prediction) and the RMSE
sqrt(mean((mu - y)^2)) of the predictive means `mu` of observations `y` (plan Sec. 6).
"""
function prediction_error(y::AbstractVector{<:Real}, mu::AbstractVector{<:Real})
    n = length(y)
    n == length(mu) && n >= 1 || throw(ArgumentError("one prediction per observation and at least one are needed"))
    e = mu .- y
    return (; n, mean_error = sum(e) / n, rmse = sqrt(sum(abs2, e) / n))
end

"""
    binned_errors(y::AbstractVector{<:Real}, mu::AbstractVector{<:Real}, bins::AbstractVector{<:Integer}, run_ids::AbstractVector{<:AbstractString}) -> Vector{NamedTuple}

`prediction_error` pooled over the samples of each bin that has any, in increasing bin
order: `bin`, `n`, `runs` (the number of distinct runs), `mean_error`, `rmse`.
"""
function binned_errors(
        y::AbstractVector{<:Real}, mu::AbstractVector{<:Real}, bins::AbstractVector{<:Integer}, run_ids::AbstractVector{<:AbstractString},
    )
    length(y) == length(mu) == length(bins) == length(run_ids) || throw(ArgumentError("one bin and one run per sample are needed"))
    return map(sort!(unique(bins))) do b
        idx = findall(==(b), bins)
        e = prediction_error(y[idx], mu[idx])
        (; bin = Int(b), e.n, runs = length(unique(run_ids[idx])), e.mean_error, e.rmse)
    end
end

"""
    plant_group(plant::AbstractString, groups::AbstractDict) -> String

The name of the group of `groups` (name => plants) holding `plant`. Throws if no group or
more than one holds it.
"""
function plant_group(plant::AbstractString, groups::AbstractDict)
    names = [String(name) for (name, plants) in groups if plant in plants]
    length(names) == 1 || throw(ArgumentError("plant $plant is in $(length(names)) groups of $(sort!(collect(keys(groups)))); exactly one is needed"))
    return only(names)
end

"""
    evaluation_region(y::Real, domain::Tuple{Real, Real}, training::Tuple{Real, Real}) -> Symbol

`:below_domain` or `:above_domain` for y_feed `y` outside the closed evaluation `domain`
(0.12 to 0.15, plan Sec. 6); inside it, `:inside` for y in the closed `training` range
(the fit's fitting samples' minimum and maximum), else `:below` or `:above`.
"""
function evaluation_region(y::Real, domain::Tuple{Real, Real}, training::Tuple{Real, Real})
    y < domain[1] && return :below_domain
    y > domain[2] && return :above_domain
    y < training[1] && return :below
    y > training[2] && return :above
    return :inside
end

"""
    run_spread(values::AbstractVector{<:Real}) -> NamedTuple

`median` (the mean of the two middle values for an even count), `min`, `max` and the
number `runs` of per-run values.
"""
function run_spread(values::AbstractVector{<:Real})
    n = length(values)
    n >= 1 || throw(ArgumentError("at least one run is needed"))
    v = sort(values)
    median = isodd(n) ? v[(n + 1) ÷ 2] : (v[n ÷ 2] + v[n ÷ 2 + 1]) / 2
    return (; median, min = v[1], max = v[end], runs = n)
end

"""
    calibration_by_run(y::AbstractVector{<:Real}, mu::AbstractVector{<:Real}, sd::AbstractVector{<:Real}, run_ids::AbstractVector{<:AbstractString}, levels::AbstractVector{<:Real}) -> Vector{NamedTuple}

Per run of `run_ids`, in order of first appearance: `run_id`, `n`, `nlpd` and `coverage`
at each of `levels` (plan Sec. 6) of its samples.
"""
function calibration_by_run(
        y::AbstractVector{<:Real}, mu::AbstractVector{<:Real}, sd::AbstractVector{<:Real},
        run_ids::AbstractVector{<:AbstractString}, levels::AbstractVector{<:Real},
    )
    length(y) == length(mu) == length(sd) == length(run_ids) || throw(ArgumentError("one prediction and one run per observation are needed"))
    return map(unique(run_ids)) do run
        idx = findall(==(run), run_ids)
        (; run_id = String(run), n = length(idx), nlpd = nlpd(y[idx], mu[idx], sd[idx]), coverage = [coverage(y[idx], mu[idx], sd[idx], c) for c in levels])
    end
end
