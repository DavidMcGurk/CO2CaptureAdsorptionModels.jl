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

"""
    kernel_parameter_derivatives(k::SEKernel, X1::AbstractMatrix{<:Real}, X2::AbstractMatrix{<:Real}) -> Vector{<:Matrix}

dK/dq for the unconstrained kernel parameters q = (log sigma_2_sq, log omega_1, ...,
log omega_d), K = k(X1, X2): K itself for log sigma_2_sq, and -omega_j (x_j - x'_j)^2 K
for log omega_j (derivatives of kennedy2001 Eq. (12); docs/derivations/gp-bound-gradient.md).
"""
function kernel_parameter_derivatives(k::SEKernel, X1::AbstractMatrix{<:Real}, X2::AbstractMatrix{<:Real})
    K = kernel_matrix(k, X1, X2)
    dK = [K]
    for j in eachindex(k.omega)
        push!(dK, -k.omega[j] .* (view(X1, :, j) .- permutedims(view(X2, :, j))) .^ 2 .* K)
    end
    return dK
end

"""
    kernel_parameter_derivatives(k::NARGPKernel, Z1::AbstractMatrix{<:Real}, Z2::AbstractMatrix{<:Real}) -> Vector{<:Matrix}

dK/dq for q = (log sigma_prod_sq, log w_rho, log w_f, log sigma_delta_sq, log w_delta),
the layout of `gp_unpack`: with T1 the product term and T2 the delta term of Eq. (2.12),
T1 for log sigma_prod_sq, -w (Delta)^2 / 2 T1 for each weight of the product term, T2 for
log sigma_delta_sq and -w_delta,i (Delta x_i)^2 / 2 T2 for log w_delta,i (derivatives of
perdikaris2017 Eqs. (2.12), (2.13); docs/derivations/gp-bound-gradient.md).
"""
function kernel_parameter_derivatives(k::NARGPKernel, Z1::AbstractMatrix{<:Real}, Z2::AbstractMatrix{<:Real})
    d = size(Z1, 2) - 1
    sq = j -> (view(Z1, :, j) .- permutedims(view(Z2, :, j))) .^ 2
    S_rho = sum(k.w_rho[i] .* sq(i) for i in 1:d)
    S_delta = sum(k.w_delta[i] .* sq(i) for i in 1:d)
    T1 = k.sigma_prod_sq .* exp.(-S_rho ./ 2) .* exp.(-k.w_f .* sq(d + 1) ./ 2)
    T2 = k.sigma_delta_sq .* exp.(-S_delta ./ 2)
    dK = [T1]
    append!(dK, [-k.w_rho[i] .* sq(i) ./ 2 .* T1 for i in 1:d])
    push!(dK, -k.w_f .* sq(d + 1) ./ 2 .* T1)
    push!(dK, T2)
    append!(dK, [-k.w_delta[i] .* sq(i) ./ 2 .* T2 for i in 1:d])
    return dK
end

"""
    weighted_parameter_derivatives(k::SEKernel, X1::AbstractMatrix{<:Real}, X2::AbstractMatrix{<:Real}, W::AbstractMatrix{<:Real}) -> Vector{<:Real}

sum_ij (dK/dq)_ij W_ij for each unconstrained kernel parameter q (the contractions of
`kernel_parameter_derivatives` with `W`), in one pass without forming dK/dq. The element
type is that of the kernel's fields, `W` and the inputs promoted, so dual numbers pass
through (`rho_determination`).
"""
function weighted_parameter_derivatives(k::SEKernel, X1::AbstractMatrix{<:Real}, X2::AbstractMatrix{<:Real}, W::AbstractMatrix{<:Real})
    d = length(k.omega)
    T = promote_type(eltype(k.omega), typeof(k.sigma_2_sq), eltype(W), eltype(X1), eltype(X2))
    g = zeros(T, d + 1)
    acc = zeros(T, d)
    for j in axes(X2, 1), i in axes(X1, 1)
        s = zero(T)
        for l in 1:d
            s += k.omega[l] * (X1[i, l] - X2[j, l])^2
        end
        kw = k.sigma_2_sq * exp(-s) * W[i, j]
        g[1] += kw
        for l in 1:d
            acc[l] += (X1[i, l] - X2[j, l])^2 * kw
        end
    end
    g[2:end] .= -k.omega .* acc
    return g
end

"""
    weighted_parameter_derivatives(k::NARGPKernel, Z1::AbstractMatrix{<:Real}, Z2::AbstractMatrix{<:Real}, W::AbstractMatrix{<:Real}) -> Vector{<:Real}

As the method above for the kernel of Eqs. (2.12), (2.13), parameters in the layout of
`gp_unpack`.
"""
function weighted_parameter_derivatives(k::NARGPKernel, Z1::AbstractMatrix{<:Real}, Z2::AbstractMatrix{<:Real}, W::AbstractMatrix{<:Real})
    d = size(Z1, 2) - 1
    T = promote_type(
        typeof(k.sigma_prod_sq), eltype(k.w_rho), typeof(k.w_f), typeof(k.sigma_delta_sq), eltype(k.w_delta),
        eltype(W), eltype(Z1), eltype(Z2),
    )
    g = zeros(T, 2d + 3)
    acc_rho, acc_delta = zeros(T, d), zeros(T, d)
    acc_f = zero(T)
    for j in axes(Z2, 1), i in axes(Z1, 1)
        s_rho, s_delta = zero(T), zero(T)
        for l in 1:d
            dx2 = (Z1[i, l] - Z2[j, l])^2
            s_rho += k.w_rho[l] * dx2
            s_delta += k.w_delta[l] * dx2
        end
        df2 = (Z1[i, d + 1] - Z2[j, d + 1])^2
        t1 = k.sigma_prod_sq * exp(-s_rho / 2) * exp(-k.w_f * df2 / 2) * W[i, j]
        t2 = k.sigma_delta_sq * exp(-s_delta / 2) * W[i, j]
        g[1] += t1
        g[d + 3] += t2
        acc_f += df2 * t1
        for l in 1:d
            dx2 = (Z1[i, l] - Z2[j, l])^2
            acc_rho[l] += dx2 * t1
            acc_delta[l] += dx2 * t2
        end
    end
    g[2:(d + 1)] .= -k.w_rho .* acc_rho ./ 2
    g[d + 2] = -k.w_f * acc_f / 2
    g[(d + 4):(2d + 3)] .= -k.w_delta .* acc_delta ./ 2
    return g
end

"""
    variance_parameter_derivatives(k::Union{SEKernel, NARGPKernel}) -> Vector{<:Real}

d k(x, x) / dq for the unconstrained kernel parameters (the derivative of the diagonal of
K_nn and of the jitter's scale): the variance for its own log, 0 for the weights.
"""
variance_parameter_derivatives(k::SEKernel) = vcat(k.sigma_2_sq, zeros(eltype(k.omega), length(k.omega)))
variance_parameter_derivatives(k::NARGPKernel) =
    vcat(k.sigma_prod_sq, zeros(eltype(k.w_rho), length(k.w_rho) + 1), k.sigma_delta_sq, zeros(eltype(k.w_delta), length(k.w_delta)))

"""
    collapsed_bound_gradient(k::Union{SEKernel, NARGPKernel}, sigma2::Real, X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real}, Xm::AbstractMatrix{<:Real}; jitter::Real = 0) -> NamedTuple

F_V of `collapsed_bound` and its derivatives, in the number type of the kernel, `sigma2`
and `y` (dual numbers pass through, for `rho_determination`): `kernel` (dF_V/dq
for the unconstrained kernel parameters, as `kernel_parameter_derivatives`), `log_sigma2`
(dF_V/d log sigma2) and `y` (dF_V/dy = -C^-1 y, C = sigma2 I + Q_nn), with K_mm carrying
the relative `jitter` (D025). The derivation, from Eq. (9) by matrix calculus, is in
docs/derivations/gp-bound-gradient.md. Ref: [titsias2009, Eq. (9)]
"""
function collapsed_bound_gradient(
        k::Union{SEKernel, NARGPKernel}, sigma2::Real, X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real},
        Xm::AbstractMatrix{<:Real}; jitter::Real = 0,
    )
    n, m = size(X, 1), size(Xm, 1)
    sigma = sqrt(sigma2)
    Kmm = kernel_matrix(k, Xm, Xm) + (jitter * kernel_variance(k)) * I
    Kmn = kernel_matrix(k, Xm, X)
    L = cholesky(Symmetric(Kmm)).L
    V = (L \ Kmn) ./ sigma
    LB = cholesky(Symmetric(I + V * permutedims(V))).L
    c = (LB \ (V * y)) ./ sigma
    trace_Knn = sum(kernel_diagonal(k, X))
    trace_Q = sigma2 * sum(abs2, V)
    bound = -(sum(abs2, y) - sigma2 * sum(abs2, c)) / (2 * sigma2) - n * log(sigma2) / 2 - sum(log, diag(LB)) -
        n * log(2 * pi) / 2 - (trace_Knn - trace_Q) / (2 * sigma2)
    # alpha = C^-1 y (Woodbury), P = K_mm^-1 K_mn, CinvPt = C^-1 P^T.
    alpha = (y .- sigma .* (permutedims(V) * (permutedims(LB) \ c))) ./ sigma2
    P = (permutedims(L) \ V) .* sigma
    Pt = permutedims(P)
    BinvVPt = permutedims(LB) \ (LB \ (V * Pt))
    CinvPt = (Pt .- permutedims(V) * BinvVPt) ./ sigma2
    Palpha = P * alpha
    PCinvPt = P * CinvPt
    PPt = P * Pt
    trace_Cinv = (n - sum(abs2, LB \ V)) / sigma2
    # Per kernel parameter q, with dQ = dK_nm P + P^T dK_mn - P^T dK_mm P, the quadratic,
    # log-determinant and trace terms are contractions of dK_mn and dK_mm with fixed
    # weights (docs/derivations/gp-bound-gradient.md, Eqs. (4)-(8)):
    # grad_q = sum(dK_mn .* W_mn) + sum(dK_mm .* W_mm) + jitter dv_q tr(W_mm) - n dv_q / (2 sigma2).
    W_mn = Palpha * permutedims(alpha) .- permutedims(CinvPt) .+ P ./ sigma2
    W_mm = (PCinvPt .- Palpha * permutedims(Palpha) .- PPt ./ sigma2) ./ 2
    dv = variance_parameter_derivatives(k)
    grad = weighted_parameter_derivatives(k, Xm, X, W_mn) .+ weighted_parameter_derivatives(k, Xm, Xm, W_mm) .+
        (jitter * tr(W_mm)) .* dv .- (n / (2 * sigma2)) .* dv
    log_sigma2 = sigma2 * (sum(abs2, alpha) / 2 - trace_Cinv / 2 + (trace_Knn - trace_Q) / (2 * sigma2^2))
    return (; bound, kernel = grad, log_sigma2, y = -alpha)
end
