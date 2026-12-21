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
