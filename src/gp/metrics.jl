# Accuracy and calibration metrics of the PSE Gaussian processes
# (docs/plans/pse-gaussian-processes.md, Secs. 6 and 8): coverage of central predictive
# intervals, the negative log predictive density, the run-level bootstrap interval of a
# violation rate, and the margin psi_alpha. Project definitions approved with the plan;
# outputs in their own units, sd the noisy-output predictive standard deviation.

"""
    normal_cdf(z::Real) -> Real

Phi(z) = (1 + erf(z / sqrt(2))) / 2, the standard normal distribution function.
"""
normal_cdf(z::Real) = (1 + erf(z / sqrt(2))) / 2

"""
    normal_quantile(p::Real) -> Real

Phi^-1(p) = sqrt(2) erfinv(2p - 1) for 0 < p < 1.
"""
function normal_quantile(p::Real)
    0 < p < 1 || throw(ArgumentError("a probability in (0, 1) is needed, got $p"))
    return sqrt(2) * erfinv(2p - 1)
end

"""
    margin(alpha::Real) -> Real

psi_alpha = Phi^-1(1 - alpha), the margin of the chance constraint at accepted risk
`alpha` (plan question 6 and notation).
"""
margin(alpha::Real) = normal_quantile(1 - alpha)

"""
    coverage(y::AbstractVector{<:Real}, mu::AbstractVector{<:Real}, sd::AbstractVector{<:Real}, c::Real) -> Real

The fraction of samples with |y - mu| <= Phi^-1((1 + c)/2) sd, the empirical coverage of
central predictive intervals at level `c` (plan Sec. 6).
"""
function coverage(y::AbstractVector{<:Real}, mu::AbstractVector{<:Real}, sd::AbstractVector{<:Real}, c::Real)
    z = normal_quantile((1 + c) / 2)
    return count(i -> abs(y[i] - mu[i]) <= z * sd[i], eachindex(y)) / length(y)
end

"""
    nlpd(y::AbstractVector{<:Real}, mu::AbstractVector{<:Real}, sd::AbstractVector{<:Real}) -> Real

The mean over samples of 1/2 log(2 pi sd^2) + (y - mu)^2 / (2 sd^2), natural log (plan
Sec. 6).
"""
function nlpd(y::AbstractVector{<:Real}, mu::AbstractVector{<:Real}, sd::AbstractVector{<:Real})
    return sum(log(2 * pi * sd[i]^2) / 2 + (y[i] - mu[i])^2 / (2 * sd[i]^2) for i in eachindex(y)) / length(y)
end

"""
    empirical_quantile(values::AbstractVector{<:Real}, q::Real) -> Real

The smallest value v of `values` with ECDF(v) >= q (the inverse of the empirical
distribution function), for 0 < q <= 1.
"""
function empirical_quantile(values::AbstractVector{<:Real}, q::Real)
    0 < q <= 1 || throw(ArgumentError("a quantile level in (0, 1] is needed, got $q"))
    sorted = sort(values)
    return sorted[ceil(Int, q * length(sorted))]
end

"""
    run_resamples(n::Integer, B::Integer, rng::StableRNG) -> Matrix{Int}

The `B` run-level bootstrap resamples of `n` runs (plan Sec. 8): column b holds the
indices of the runs drawn with replacement in resample b, drawn `rand(rng, 1:n)` run by
run within each resample, resample by resample. Throws for n < 1 or B < 1.
"""
function run_resamples(n::Integer, B::Integer, rng::StableRNG)
    n >= 1 || throw(ArgumentError("at least one run is needed, got n = $n"))
    B >= 1 || throw(ArgumentError("at least one resample is needed, got B = $B"))
    draws = Matrix{Int}(undef, n, B)
    for b in 1:B, i in 1:n
        draws[i, b] = rand(rng, 1:n)
    end
    return draws
end

"""
    run_bootstrap(violations::AbstractVector{<:Integer}, counts::AbstractVector{<:Integer}, B::Integer, rng::StableRNG) -> NamedTuple

The run-level bootstrap interval of a violation rate (plan Sec. 8): `rate` =
sum(violations) / sum(counts) over runs, and `lower`, `upper` the 2.5 % and 97.5 %
`empirical_quantile`s of the rate over the `B` resamples of `run_resamples`, each keeping
every state of a drawn run.
"""
function run_bootstrap(violations::AbstractVector{<:Integer}, counts::AbstractVector{<:Integer}, B::Integer, rng::StableRNG)
    n = length(violations)
    n == length(counts) && n >= 1 || throw(ArgumentError("one violation count and one state count per run are needed"))
    draws = run_resamples(n, B, rng)
    rates = [sum(view(violations, view(draws, :, b))) / sum(view(counts, view(draws, :, b))) for b in 1:B]
    return (; rate = sum(violations) / sum(counts), lower = empirical_quantile(rates, 0.025), upper = empirical_quantile(rates, 0.975))
end
