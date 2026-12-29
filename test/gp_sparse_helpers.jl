# Fit helpers of the sparse-GP tests (test/gp_sparse.jl, test/gp_models.jl; test list 2
# of docs/plans/pse-gaussian-processes.md). Holds no test sets.
using CO2CaptureAdsorptionModels
using LinearAlgebra
using StableRNGs: StableRNG

"""
    gp_settings(; iterations::Integer = 500) -> NamedTuple

Fit settings for the tests: unit variances and weights, noise variance 0.1, rho 1,
beta_2 0 (standardised units), g_abstol 1e-6, rho threshold 0.1, flat tolerance 1e-8, flat share 0.01 (plan question 13), jitter 1e-8
(D025), one start (restarts = 1; GS15 tests several), start spread 2.
"""
function gp_settings(; iterations::Integer = 500)
    initial = Dict("variance" => 1.0, "weight" => 1.0, "noise_variance" => 0.1, "rho" => 1.0, "beta_2" => 0.0)
    return (;
        initial, g_abstol = 1.0e-6, iterations, rho_threshold = 0.1, flat_tolerance = 1.0e-8, flat_share = 0.01, jitter = 1.0e-8,
        restarts = 1, start_spread = 2.0,
    )
end

"""
    gp_draw(rng::StableRNG, k::SEKernel, noise::Real, X::AbstractMatrix{<:Real}) -> Vector{Float64}

A draw of y = f + epsilon from the zero-mean GP with kernel `k` and noise variance `noise`
at the rows of `X`.
"""
gp_draw(rng::StableRNG, k::SEKernel, noise::Real, X::AbstractMatrix{<:Real}) =
    cholesky(Symmetric(kernel_matrix(k, X, X) + noise * I)).L * randn(rng, size(X, 1))

"""
    standardised_params(kind::Symbol, fit::GPFit, k::SEKernel, noise::Real, rho::Real, beta_2::Real) -> Vector{Float64}

The generating parameters in the fit's standardised, unconstrained parametrisation: omega_j
x_std_j^2, sigma^2 / y_std^2, rho, (beta_2 + (rho - 1) y_mean) / y_std.
"""
function standardised_params(kind::Symbol, fit::GPFit, k::SEKernel, noise::Real, rho::Real, beta_2::Real)
    s = fit.standardisation
    theta = vcat(log(k.sigma_2_sq / s.y_std^2), log.(k.omega .* s.x_std .^ 2), log(noise / s.y_std^2))
    kind == :M3 && append!(theta, [rho, (beta_2 + (rho - 1) * s.y_mean) / s.y_std])
    return theta
end

"""
    hf_problem(kind::Symbol, X::AbstractMatrix{<:Real}, f::AbstractVector{<:Real}, y::AbstractVector{<:Real}, m::Integer) -> NamedTuple

Model `kind` (M3 or M4) fitted to `X`, `f`, `y` with the first `m` rows as inducing inputs
(`gp_settings()`, start seed 100), and the arguments of the rho criterion at the optimum
where it decided: `params`, standardised `X`, `f`, `y`, the kernel's inducing inputs `Zm`
and the fit's recorded `criterion` (test list 12 of the PSE GP plan, HF1-HF3). If the
criterion fixed rho, the fit's parameters are those of the refit with rho = 1, so `params`
come from the same fit with the thresholds `flat_share` and `rho_threshold` lifted, which
keeps the free optimum (the thresholds act only after the optimisation).
"""
function hf_problem(kind::Symbol, X::AbstractMatrix{<:Real}, f::AbstractVector{<:Real}, y::AbstractVector{<:Real}, m::Integer)
    inputs = ["x$j" for j in axes(X, 2)]
    fit = fit_gp(kind, inputs, X, f, y, 1:m, gp_settings(), StableRNG(100))
    free_fit = fit.rho_criterion.fixed ?
        fit_gp(kind, inputs, X, f, y, 1:m, merge(gp_settings(), (; flat_share = 1.0, rho_threshold = Inf)), StableRNG(100)) : fit
    Xstd, fstd = CO2CaptureAdsorptionModels.standardised(fit.standardisation, X, f)
    ystd = (y .- fit.standardisation.y_mean) ./ fit.standardisation.y_std
    Zm = CO2CaptureAdsorptionModels.gp_design(kind, Xstd, fstd)[1:m, :]
    return (; kind, params = free_fit.params, X = Xstd, f = fstd, y = ystd, Zm, criterion = fit.rho_criterion)
end

"""
    hf_problems() -> Vector{NamedTuple}

The problems of HF1-HF3 (PSE GP plan test list 12): M3 and M4 on n = 200 samples of d = 3
inputs with m = 20 (seeded, HF2), then the two M3 cases of GS12 (f varying; f constant).
"""
function hf_problems()
    rng = StableRNG(1211)
    X = rand(rng, 200, 3) .* 4
    f = sin.(2 .* X[:, 1]) .+ 0.5 .* X[:, 2]
    y = 1.5 .* f .+ 0.2 .+ 0.3 .* sin.(X[:, 3]) .+ 0.05 .* randn(rng, 200)
    rng12 = StableRNG(12)
    X12 = rand(rng12, 200, 1) .* 4
    f12 = sin.(2 .* vec(X12))
    y12 = 1.5 .* f12 .+ 0.2 .+ 0.05 .* randn(rng12, 200)
    return [
        hf_problem(:M3, X, f, y, 20), hf_problem(:M4, X, f, y, 20),
        hf_problem(:M3, X12, f12, y12, 20), hf_problem(:M3, X12, fill(0.7, 200), y12, 20),
    ]
end
