# Sparse Gaussian-process regression of the PSE Gaussian processes
# (docs/plans/pse-gaussian-processes.md, Sec. 2 and test list 2): the two kernels, the
# exact GP of titsias2009 Sec. 2 (used by the tests' analytical limits), the collapsed
# variational bound of Eq. (9), the optimal inducing distribution of Eq. (10) and the
# approximate predictive of Eq. (6). Inputs are rows of a matrix; outputs a vector. Units
# are those of the inputs and outputs given (the fit standardises both, so in use all are
# dimensionless). Generic in the number type of the parameters, so ForwardDiff can
# differentiate the bound.

"""
    SEKernel{T <: Real}

The covariance of the discrepancy function, c(x, x') = sigma_2_sq exp(-sum_j omega_j
(x_j - x'_j)^2) with a diagonal roughness matrix (kennedy2001 Eq. (12), U5). Fields:
`sigma_2_sq` (the variance sigma_2^2, output unit squared) and `omega` (the roughness
parameters, one per input, input unit^-2).
"""
struct SEKernel{T <: Real}
    sigma_2_sq::T
    omega::Vector{T}
end

"""
    NARGPKernel{T <: Real}

The kernel of g_t (perdikaris2017 Eqs. (2.12), (2.13)) on inputs z = (x, f), f the
lower-fidelity output in the last column: k = sigma_prod_sq exp(-1/2 sum_i w_rho_i
(x_i - x'_i)^2) exp(-1/2 w_f (f - f')^2) + sigma_delta_sq exp(-1/2 sum_i w_delta_i
(x_i - x'_i)^2). One variance `sigma_prod_sq` for the product term (perdikaris2017 U1).
The w are ARD weights (input unit^-2), not lengthscales.
"""
struct NARGPKernel{T <: Real}
    sigma_prod_sq::T
    w_rho::Vector{T}
    w_f::T
    sigma_delta_sq::T
    w_delta::Vector{T}
end

"""
    kernel_value(k::SEKernel, x::AbstractVector{<:Real}, xp::AbstractVector{<:Real}) -> Real

c(x, x') of `k`. Ref: [kennedy2001, Eq. (12)]
"""
function kernel_value(k::SEKernel, x::AbstractVector{<:Real}, xp::AbstractVector{<:Real})
    s = zero(promote_type(eltype(k.omega), eltype(x), eltype(xp)))
    for j in eachindex(x)
        s += k.omega[j] * (x[j] - xp[j])^2
    end
    return k.sigma_2_sq * exp(-s)
end

"""
    kernel_value(k::NARGPKernel, z::AbstractVector{<:Real}, zp::AbstractVector{<:Real}) -> Real

k((x, f), (x', f')) of `k`, f the last element of `z` and `zp`.
Ref: [perdikaris2017, Eqs. (2.12), (2.13)]
"""
function kernel_value(k::NARGPKernel, z::AbstractVector{<:Real}, zp::AbstractVector{<:Real})
    d = length(z) - 1
    T = promote_type(eltype(k.w_rho), eltype(z), eltype(zp))
    s_rho, s_delta = zero(T), zero(T)
    for i in 1:d
        dx2 = (z[i] - zp[i])^2
        s_rho += k.w_rho[i] * dx2
        s_delta += k.w_delta[i] * dx2
    end
    s_f = k.w_f * (z[end] - zp[end])^2
    return k.sigma_prod_sq * exp(-s_rho / 2) * exp(-s_f / 2) + k.sigma_delta_sq * exp(-s_delta / 2)
end

"""
    kernel_matrix(k::Union{SEKernel, NARGPKernel}, X1::AbstractMatrix{<:Real}, X2::AbstractMatrix{<:Real}) -> Matrix

The matrix of `kernel_value` between the rows of `X1` and of `X2`.
"""
function kernel_matrix(k::Union{SEKernel, NARGPKernel}, X1::AbstractMatrix{<:Real}, X2::AbstractMatrix{<:Real})
    return [kernel_value(k, view(X1, i, :), view(X2, j, :)) for i in axes(X1, 1), j in axes(X2, 1)]
end

"""
    kernel_diagonal(k::Union{SEKernel, NARGPKernel}, X::AbstractMatrix{<:Real}) -> Vector

k(x_i, x_i) for each row of `X`.
"""
kernel_diagonal(k::Union{SEKernel, NARGPKernel}, X::AbstractMatrix{<:Real}) =
    [kernel_value(k, view(X, i, :), view(X, i, :)) for i in axes(X, 1)]

"""
    kernel_variance(k::SEKernel) -> Real

k(x, x), the variance of `k` at any input: `sigma_2_sq`.
"""
kernel_variance(k::SEKernel) = k.sigma_2_sq

"""
    kernel_variance(k::NARGPKernel) -> Real

k(z, z), the variance of `k` at any input: `sigma_prod_sq + sigma_delta_sq`.
"""
kernel_variance(k::NARGPKernel) = k.sigma_prod_sq + k.sigma_delta_sq

"""
    gaussian_logpdf(y::AbstractVector{<:Real}, C::AbstractMatrix{<:Real}) -> Real

log N(y | 0, C) = -1/2 y^T C^-1 y - 1/2 log det C - n/2 log(2 pi), natural log, through
the Cholesky factor of `C` (titsias2009 M1, as resolved: the Gaussian density).
"""
function gaussian_logpdf(y::AbstractVector{<:Real}, C::AbstractMatrix{<:Real})
    F = cholesky(Symmetric(C))
    a = F.L \ y
    return -sum(abs2, a) / 2 - sum(log, diag(F.L)) - length(y) * log(2 * pi) / 2
end

"""
    exact_log_marginal(k::Union{SEKernel, NARGPKernel}, sigma2::Real, X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real}) -> Real

log p(y) = log N(y | 0, sigma2 I + K_nn), zero prior mean, `sigma2` the noise
variance. Ref: [titsias2009, Eq. (2)]
"""
function exact_log_marginal(k::Union{SEKernel, NARGPKernel}, sigma2::Real, X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real})
    return gaussian_logpdf(y, sigma2 * I + kernel_matrix(k, X, X))
end

"""
    exact_predict(k::Union{SEKernel, NARGPKernel}, sigma2::Real, X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real}, Xs::AbstractMatrix{<:Real}) -> NamedTuple

The exact posterior at the rows of `Xs`: `mean` m_y(x*) and latent variance
`var_latent` k_y(x*, x*) of Eq. (1), and `var` = k_y + sigma2, the variance of a noisy
output (titsias2009, p. 568). Ref: [titsias2009, Eq. (1)]
"""
function exact_predict(
        k::Union{SEKernel, NARGPKernel}, sigma2::Real, X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real},
        Xs::AbstractMatrix{<:Real},
    )
    F = cholesky(Symmetric(sigma2 * I + kernel_matrix(k, X, X)))
    Ksn = kernel_matrix(k, Xs, X)
    mean = Ksn * (F \ y)
    V = F.L \ permutedims(Ksn)
    var_latent = kernel_diagonal(k, Xs) .- vec(sum(abs2, V; dims = 1))
    return (; mean, var_latent, var = var_latent .+ sigma2)
end

"""
    SparseFactors

The m x m factors shared by the bound and the predictive: `L` (lower Cholesky factor of
K_mm), `V` = L^-1 K_mn / sigma (not the A of Eq. (10)), `LB` (lower Cholesky factor of
I + V V^T) and `c` = LB^-1 V y / sigma.
"""
struct SparseFactors{TL, TV, TB, Tc}
    L::TL
    V::TV
    LB::TB
    c::Tc
end

"""
    sparse_factors(k::Union{SEKernel, NARGPKernel}, sigma2::Real, X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real}, Xm::AbstractMatrix{<:Real}; jitter::Real = 0) -> SparseFactors

The factors of `SparseFactors` for training inputs `X`, outputs `y` and inducing inputs
`Xm`, with K_mm replaced by K_mm + `jitter` k(x, x) I (D025; `jitter` relative to the
kernel variance, 0 for Eq. (9) as printed). A matrix that is still not numerically
positive definite is an error (`PosDefException`).
"""
function sparse_factors(
        k::Union{SEKernel, NARGPKernel}, sigma2::Real, X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real},
        Xm::AbstractMatrix{<:Real}; jitter::Real = 0,
    )
    sigma = sqrt(sigma2)
    L = cholesky(Symmetric(kernel_matrix(k, Xm, Xm) + (jitter * kernel_variance(k)) * I)).L
    V = (L \ kernel_matrix(k, Xm, X)) ./ sigma
    LB = cholesky(Symmetric(I + V * permutedims(V))).L
    c = (LB \ (V * y)) ./ sigma
    return SparseFactors(L, V, LB, c)
end

"""
    collapsed_bound(k::Union{SEKernel, NARGPKernel}, sigma2::Real, X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real}, Xm::AbstractMatrix{<:Real}; jitter::Real = 0) -> Real

F_V(X_m) = log N(y | 0, sigma2 I + Q_nn) - Tr(K_tilde) / (2 sigma2), Q_nn =
K_nm K_mm^-1 K_mn, K_tilde = K_nn - Q_nn, zero prior mean. Evaluated in O(n m^2) with the
factors of `sparse_factors`: with Q_nn = sigma2 V^T V, the matrix determinant lemma
gives log det(sigma2 I + Q_nn) = n log sigma2 + 2 sum log diag LB, the Woodbury
identity gives y^T (sigma2 I + Q_nn)^-1 y = (y^T y - sigma2 c^T c) / sigma2, and
Tr(Q_nn) = sigma2 ||V||_F^2; an algebraic rearrangement of Eq. (9), not an
approximation of it. With `jitter` > 0, K_mm carries the jitter of `sparse_factors`
(D025). Ref: [titsias2009, Eq. (9)]
"""
function collapsed_bound(
        k::Union{SEKernel, NARGPKernel}, sigma2::Real, X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real},
        Xm::AbstractMatrix{<:Real}; jitter::Real = 0,
    )
    F = sparse_factors(k, sigma2, X, y, Xm; jitter)
    n = length(y)
    logdet = n * log(sigma2) + 2 * sum(log, diag(F.LB))
    quad = (sum(abs2, y) - sigma2 * sum(abs2, F.c)) / sigma2
    trace_K_tilde = sum(kernel_diagonal(k, X)) - sigma2 * sum(abs2, F.V)
    return -quad / 2 - logdet / 2 - n * log(2 * pi) / 2 - trace_K_tilde / (2 * sigma2)
end

"""
    sparse_predict(k::Union{SEKernel, NARGPKernel}, sigma2::Real, X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real}, Xm::AbstractMatrix{<:Real}, Xs::AbstractMatrix{<:Real}; jitter::Real = 0) -> NamedTuple

The approximate posterior at the rows of `Xs` with the optimal inducing distribution of
Eq. (10): `mean` m^q_y(x*) and latent variance `var_latent` k^q_y(x*, x*) of Eq. (6), and
`var` = k^q_y + sigma2, the variance of a noisy output (titsias2009 U2). With
T1 = L^-1 K_m* and T2 = LB^-1 T1, Eqs. (6) and (10) give mean = T2^T c and
var_latent = k(x*, x*) - ||T1||^2 + ||T2||^2 (the same algebra as `collapsed_bound`).
With `jitter` > 0, K_mm carries the jitter of `sparse_factors` (D025).
Ref: [titsias2009, Eqs. (6), (10)]
"""
function sparse_predict(
        k::Union{SEKernel, NARGPKernel}, sigma2::Real, X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real},
        Xm::AbstractMatrix{<:Real}, Xs::AbstractMatrix{<:Real}; jitter::Real = 0,
    )
    return sparse_predict(sparse_factors(k, sigma2, X, y, Xm; jitter), k, sigma2, Xm, Xs)
end

"""
    sparse_predict(F::SparseFactors, k::Union{SEKernel, NARGPKernel}, sigma2::Real, Xm::AbstractMatrix{<:Real}, Xs::AbstractMatrix{<:Real}) -> NamedTuple

As the method above, from factors already computed (the fitted model keeps them, with
their jitter).
Ref: [titsias2009, Eqs. (6), (10)]
"""
function sparse_predict(
        F::SparseFactors, k::Union{SEKernel, NARGPKernel}, sigma2::Real, Xm::AbstractMatrix{<:Real},
        Xs::AbstractMatrix{<:Real},
    )
    T1 = F.L \ kernel_matrix(k, Xm, Xs)
    T2 = F.LB \ T1
    mean = permutedims(T2) * F.c
    var_latent = kernel_diagonal(k, Xs) .- vec(sum(abs2, T1; dims = 1)) .+ vec(sum(abs2, T2; dims = 1))
    return (; mean, var_latent, var = var_latent .+ sigma2)
end
