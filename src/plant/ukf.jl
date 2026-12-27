# Filter plan W31 (docs/plans/mpc-ukf-filter.md): the generic core of the unscented Kalman
# filter for additive noise, on vectors, with propagation and measurement as callables.
# Sigma points and weights from wan2000 Eq. (15); time and measurement updates from wan2001
# Table 7.3, with the observation sigma points redrawn (wan2001 U1 (c)) and the noise model
# x_k = F(x_{k-1}, u_{k-1}) + v, y_k = H(x_k) + n (wan2001 U2 (a)). Signals left out of an
# update are removed before any arithmetic (D030). Units are those of the system the
# callables describe: "unit of x" for the state, "unit of y" for the observation.

"""
    UnscentedWeights{T<:Real}

The scaling parameters and weights of the unscented transformation for a state of
dimension `L`: `alpha`, `beta`, `kappa` (dimensionless, config values; wan2000 8.1 prints
typical ones), `lambda = alpha^2*(L + kappa) - L`, `gamma = sqrt(L + lambda)`, and the
weights `W_m`, `W_c` of the mean and of the covariance, of the points 0 to 2L in that
order (index i + 1 holds W_i).

Ref: [wan2000, Eq. (15)]; [wan2001, Table 7.3] (gamma = sqrt(L + lambda))
"""
struct UnscentedWeights{T <: Real}
    L::Int
    alpha::T
    beta::T
    kappa::T
    lambda::T
    gamma::T
    W_m::Vector{T}
    W_c::Vector{T}
end

"""
    UnscentedWeights(::Type{T}, L::Integer, alpha::Real, beta::Real, kappa::Real) -> UnscentedWeights{T}

The weights of wan2000 Eq. (15) in type `T` for a state of dimension `L` (count):
`W_0^(m) = lambda/(L + lambda)`, `W_0^(c) = lambda/(L + lambda) + (1 - alpha^2 + beta)`,
`W_i^(m) = W_i^(c) = 1/(2(L + lambda))` for i = 1, ..., 2L, with
`lambda = alpha^2*(L + kappa) - L`. `alpha`, `beta` and `kappa` are dimensionless. L + lambda
is computed once and used for the weights and for gamma, so that the weights and the
spread of the points belong to the same value. An `ArgumentError` names `L` if it is below
1 and `L + lambda` if it is not positive (gamma would not be real).

Ref: [wan2000, Eq. (15)]; [wan2001, Table 7.3] (gamma = sqrt(L + lambda))
"""
function UnscentedWeights(::Type{T}, L::Integer, alpha::Real, beta::Real, kappa::Real) where {T <: Real}
    L >= 1 || throw(ArgumentError("the state dimension L must be at least 1, got L = $L"))
    a, b, k = T(alpha), T(beta), T(kappa)
    lambda = a^2 * (L + k) - L
    L_plus_lambda = L + lambda
    L_plus_lambda > 0 || throw(
        ArgumentError(
            "L + lambda = alpha^2*(L + kappa) must be positive (dimensionless), got " *
                "$L_plus_lambda for L = $L, alpha = $alpha, kappa = $kappa"
        )
    )
    W_i = inv(2 * L_plus_lambda)
    W_m = fill(W_i, 2L + 1)
    W_c = fill(W_i, 2L + 1)
    W_m[1] = lambda / L_plus_lambda
    W_c[1] = lambda / L_plus_lambda + (1 - a^2 + b)
    return UnscentedWeights{T}(Int(L), a, b, k, lambda, sqrt(L_plus_lambda), W_m, W_c)
end

"""
    check_square(A::AbstractMatrix{<:Real}, n::Integer, name::AbstractString, unit::AbstractString) -> Nothing

An `ArgumentError` naming `name` (in `unit`) and its size if `A` is not `n` x `n`.
"""
function check_square(A::AbstractMatrix{<:Real}, n::Integer, name::AbstractString, unit::AbstractString)
    size(A) == (n, n) ||
        throw(ArgumentError("$name is $(size(A, 1)) x $(size(A, 2)), expected $n x $n ($unit)"))
    return nothing
end

"""
    check_symmetric(A::AbstractMatrix{<:Real}, name::AbstractString, unit::AbstractString) -> Nothing

An `ArgumentError` naming `name` (in `unit`) if the noise covariance `A` is not exactly
symmetric: the filter adds it to symmetric sums and later reads one triangle only.
"""
function check_symmetric(A::AbstractMatrix{<:Real}, name::AbstractString, unit::AbstractString)
    A == transpose(A) || throw(ArgumentError("$name is not symmetric ($unit)"))
    return nothing
end

"""
    check_finite(A::AbstractArray{<:Real}, name::AbstractString, unit::AbstractString) -> Nothing

An `ArgumentError` naming the first entry of `A` (in `unit`) that is not finite, as
`name[i]` or `name[i, j]`, and its value.
"""
function check_finite(A::AbstractArray{<:Real}, name::AbstractString, unit::AbstractString)
    k = findfirst(!isfinite, A)
    k === nothing && return nothing
    throw(ArgumentError("$name[$(join(Tuple(CartesianIndices(A)[k]), ", "))] = $(A[k]) ($unit) is not finite"))
end

"""
    sigma_points(x_mean::AbstractVector{<:Real}, P_x::AbstractMatrix{<:Real}, w::UnscentedWeights; name::AbstractString = "P_x", mean_name::AbstractString = "x_mean") -> Matrix

The 2L + 1 sigma points of the mean `x_mean` (unit of x) and covariance `P_x` (unit of x
squared) as the columns of an L x (2L + 1) matrix (unit of x): `X_0 = x_mean` (copied, no
arithmetic), `X_i = x_mean + gamma*S[:, i]` and `X_{L+i} = x_mean - gamma*S[:, i]` for
i = 1, ..., L, with S the lower Cholesky factor of `P_x`, so that
`(gamma*S)*(gamma*S)' = (L + lambda)*P_x` (wan2000 A1 (b), U2 (c)). `P_x` is read as
`Symmetric(P_x, :U)`: a covariance from Eq. (7.63) is symmetric only to round-off, and
only its upper triangle is used. Every entry of `x_mean` and `P_x` must be finite and
`P_x` positive definite; otherwise an `ArgumentError` names the entry or the matrix, by
`mean_name` and `name`. Used for the points of Eq. (7.52) and for the redrawn observation
points of U1 (c).

Ref: [wan2000, Eq. (15); A1 (b); U2 (c)]; [wan2001, Eq. (7.52)]
"""
function sigma_points(
        x_mean::AbstractVector{<:Real}, P_x::AbstractMatrix{<:Real}, w::UnscentedWeights;
        name::AbstractString = "P_x", mean_name::AbstractString = "x_mean",
    )
    L = w.L
    length(x_mean) == L ||
        throw(ArgumentError("$mean_name has $(length(x_mean)) entries, expected L = $L (unit of x)"))
    check_square(P_x, L, name, "unit of x squared")
    check_finite(x_mean, mean_name, "unit of x")
    # A Cholesky factorisation without check reports success on a matrix holding NaN.
    check_finite(P_x, name, "unit of x squared")
    F = cholesky(Symmetric(P_x, :U); check = false)
    issuccess(F) || throw(
        ArgumentError("$name is not positive definite (unit of x squared): its Cholesky factorisation fails")
    )
    S = F.L
    R = promote_type(eltype(x_mean), eltype(S), typeof(w.gamma))
    sigma = Matrix{R}(undef, L, 2L + 1)
    sigma[:, 1] .= x_mean
    for i in 1:L
        spread = w.gamma .* view(S, :, i)
        sigma[:, 1 + i] .= x_mean .+ spread
        sigma[:, 1 + L + i] .= x_mean .- spread
    end
    return sigma
end

"""
    weighted_mean(sigma::AbstractMatrix{<:Real}, W_m::AbstractVector{<:Real}) -> Vector

The weighted mean `sum_i W_m[i]*sigma[:, i]` of the points in the columns of `sigma`
(unit of the points), summed in index order.

Ref: [wan2000, Eq. (17)]
"""
function weighted_mean(sigma::AbstractMatrix{<:Real}, W_m::AbstractVector{<:Real})
    mean = zeros(promote_type(eltype(sigma), eltype(W_m)), size(sigma, 1))
    for i in eachindex(W_m)
        mean .+= W_m[i] .* view(sigma, :, i)
    end
    return mean
end

"""
    weighted_covariance(sigma_a::AbstractMatrix{<:Real}, a_mean::AbstractVector{<:Real}, sigma_b::AbstractMatrix{<:Real}, b_mean::AbstractVector{<:Real}, W_c::AbstractVector{<:Real}) -> Matrix

The weighted (cross-)covariance `sum_i W_c[i]*(a_i - a_mean)*(b_i - b_mean)'` of the
points in the columns of `sigma_a` and `sigma_b` (unit of a times unit of b), each term
summed in index order. With the same points and mean on both sides the result is
symmetric bit for bit.

Ref: [wan2000, Eq. (18)]
"""
function weighted_covariance(
        sigma_a::AbstractMatrix{<:Real}, a_mean::AbstractVector{<:Real},
        sigma_b::AbstractMatrix{<:Real}, b_mean::AbstractVector{<:Real}, W_c::AbstractVector{<:Real},
    )
    d_a = sigma_a .- a_mean
    d_b = sigma_b .- b_mean
    cov = zeros(promote_type(eltype(d_a), eltype(d_b), eltype(W_c)), size(d_a, 1), size(d_b, 1))
    for i in eachindex(W_c)
        W = W_c[i]
        for k in axes(d_b, 1), j in axes(d_a, 1)
            cov[j, k] += W * (d_a[j, i] * d_b[k, i])
        end
    end
    return cov
end

"""
    unscented_predict(propagate::Any, x_hat::AbstractVector{<:Real}, P::AbstractMatrix{<:Real}, R_v::AbstractMatrix{<:Real}, w::UnscentedWeights) -> Tuple{Vector, Matrix, Matrix}

The time update of the additive-noise UKF: the sigma points of `x_hat` (unit of x) and
`P` (unit of x squared) (Eq. 7.52), propagated by `propagate` (Eq. 7.53), and their
weighted mean `x_pred` (Eq. 7.54) and covariance plus `R_v` (unit of x squared),
`P_pred` (Eq. 7.55). Returns `(x_pred, P_pred, sigma_prop)`. `propagate` maps the L x
(2L + 1) matrix of points to the matrix of the propagated points, column by column in
order; the known input u is held by the callable. Assumes additive zero-mean process
noise of covariance `R_v` (wan2001 assumption 1, U2 (a)) and a state represented by a
Gaussian (wan2000 assumption 1). Exceptions of `propagate` are not caught. `R_v` must be
finite and symmetric, `x_hat` and `P` finite, `P` positive definite, and every propagated point
finite; an `ArgumentError` names the offending value (for a propagated point, its entry
and column).

Ref: [wan2001, Eqs. (7.52)-(7.55)]
"""
function unscented_predict(
        propagate::Any, x_hat::AbstractVector{<:Real}, P::AbstractMatrix{<:Real},
        R_v::AbstractMatrix{<:Real}, w::UnscentedWeights,
    )
    L = w.L
    check_square(R_v, L, "R_v", "unit of x squared")
    check_finite(R_v, "R_v", "unit of x squared")
    check_symmetric(R_v, "R_v", "unit of x squared")
    sigma = sigma_points(x_hat, P, w; name = "P", mean_name = "x_hat")
    sigma_prop = propagate(sigma)
    size(sigma_prop) == size(sigma) || throw(
        ArgumentError(
            "propagate returned a $(size(sigma_prop, 1)) x $(size(sigma_prop, 2)) matrix, " *
                "expected $L x $(2L + 1) (unit of x)"
        )
    )
    k = findfirst(!isfinite, sigma_prop)
    k === nothing || throw(
        ArgumentError(
            "propagate returned sigma_prop[$(k[1]), $(k[2])] = $(sigma_prop[k]) (unit of x), not finite, " *
                "for the point in column $(k[2])"
        )
    )
    x_pred = weighted_mean(sigma_prop, w.W_m)
    P_pred = weighted_covariance(sigma_prop, x_pred, sigma_prop, x_pred, w.W_c) + R_v
    return x_pred, P_pred, sigma_prop
end

"""
    unscented_update(measure::Any, x_pred::AbstractVector{<:Real}, P_pred::AbstractMatrix{<:Real}, y::AbstractVector{<:Real}, y_available::AbstractVector{Bool}, R_n::AbstractMatrix{<:Real}, w::UnscentedWeights) -> Tuple{Vector, Matrix, Vector{Bool}}

The measurement update of the additive-noise UKF, with the observation sigma points
redrawn from `x_pred` (unit of x) and `P_pred` (unit of x squared) (U1 (c), in place of
Eq. 7.56), and the m signals of `y` (unit of y) of which only some may be used. `measure`
maps the L x (2L + 1) matrix of points to `(sigma_y, sigma_y_available)`, the m x (2L + 1)
values (Eq. 7.57) and whether each is available. A row is used if `y_available` flags it
and every point flags it available (D030); the rest are left out before any arithmetic,
together with their rows and columns of `R_n` (unit of y squared). On the used rows:
`y_pred` (Eq. 7.58), `P_yy` (Eq. 7.59), `P_xy` (Eq. 7.60), the gain `K = P_xy/P_yy` by a
Cholesky solve (Eq. 7.61), `x_hat` (Eq. 7.62) and `P = P_pred - K*P_yy*K'` as printed
(Eq. 7.63). Returns `(x_hat, P, used)`; `count(!, used)` signals were left out. With no
row used, `x_pred` and `P_pred` are returned unchanged (copied). Assumes additive
zero-mean observation noise of covariance `R_n` (wan2001 assumption 1, U2 (a)). Values of
used rows, `x_pred` and `P_pred` must be finite, also when no row is used; `R_n` must be
finite and symmetric; `P_pred` and `P_yy` positive definite.
An `ArgumentError` names the offending value.

Ref: [wan2001, Eq. (7.56) as resolved in U1 (c), Eqs. (7.57)-(7.63)]; D030
"""
function unscented_update(
        measure::Any, x_pred::AbstractVector{<:Real}, P_pred::AbstractMatrix{<:Real},
        y::AbstractVector{<:Real}, y_available::AbstractVector{Bool}, R_n::AbstractMatrix{<:Real},
        w::UnscentedWeights,
    )
    m = length(y)
    n_s = 2 * w.L + 1
    length(y_available) == m ||
        throw(ArgumentError("y_available has $(length(y_available)) entries, expected length(y) = $m"))
    check_square(R_n, m, "R_n", "unit of y squared")
    check_finite(R_n, "R_n", "unit of y squared")
    check_symmetric(R_n, "R_n", "unit of y squared")
    sigma_obs = sigma_points(x_pred, P_pred, w; name = "P_pred", mean_name = "x_pred")
    sigma_y, sigma_y_available = measure(sigma_obs)
    size(sigma_y) == size(sigma_y_available) == (m, n_s) || throw(
        ArgumentError(
            "measure returned $(size(sigma_y, 1)) x $(size(sigma_y, 2)) values (unit of y) and " *
                "$(size(sigma_y_available, 1)) x $(size(sigma_y_available, 2)) flags, expected " *
                "$m x $n_s (length(y) = $m, 2L + 1 = $n_s)"
        )
    )
    used = Vector{Bool}(undef, m)
    for r in 1:m
        used[r] = y_available[r] && all(view(sigma_y_available, r, :))
    end
    R = promote_type(
        eltype(x_pred), eltype(P_pred), eltype(sigma_obs), eltype(sigma_y), eltype(y),
        eltype(R_n), eltype(w.W_c),
    )
    any(used) || return Vector{R}(x_pred), Matrix{R}(P_pred), used
    S = findall(used)
    for r in S
        isfinite(y[r]) || throw(ArgumentError("y[$r] = $(y[r]) (unit of y) is flagged available but is not finite"))
        for i in 1:n_s
            isfinite(sigma_y[r, i]) || throw(
                ArgumentError("measure value [$r, $i] = $(sigma_y[r, i]) (unit of y) is flagged available but is not finite")
            )
        end
    end
    Y = sigma_y[S, :]
    y_pred = weighted_mean(Y, w.W_m)
    P_yy = weighted_covariance(Y, y_pred, Y, y_pred, w.W_c) + R_n[S, S]
    P_xy = weighted_covariance(sigma_obs, x_pred, Y, y_pred, w.W_c)
    F = cholesky(Symmetric(P_yy, :U); check = false)
    issuccess(F) || throw(
        ArgumentError("P_yy is not positive definite (unit of y squared): its Cholesky factorisation fails")
    )
    K = P_xy / F
    x_hat = x_pred + K * (y[S] - y_pred)
    P = P_pred - K * P_yy * K'
    return convert(Vector{R}, x_hat), convert(Matrix{R}, P), used
end
