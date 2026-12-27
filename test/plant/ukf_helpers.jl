# Helpers of test/plant/ukf.jl (W31): random inputs, the a-priori round-off bounds of the
# unscented transform through a linear map, and the Kalman filter in closed form, evaluated
# in BigFloat. No test sets.
#
# The bounds are first order in eps = eps(T) (= 2u, u the unit round-off), elementwise.
# For the points X_i = mu +- gamma*C[:, i] (X_0 = mu) of wan2000 Eq. (15) with C the
# Cholesky factor, mapped through Y_i = G*X_i + c:
#   Z_i = |mu| + gamma*|C[:, i]|      magnitude of X_i, before cancellation
#   M_i = |G|*Z_i + |c|               magnitude of Y_i
#   E_i = k_point*eps*M_i             error of a computed Y_i: forming X_i (u for gamma*C,
#                                     u for the add), the product G*X_i (gamma_n, Higham
#                                     2002 Sec. 3.5) and the add of c; k_point = n + 2 for
#                                     a computed n-column G, 1 for the points themselves
#   D_j = max_i gamma*(|G|*|C[:, i]|)_j   spread of Y_i - y_mean
# Mean: (n_s + 4)*eps*sum|W_m|*max_i M_i (rounding of the weights and products, recursive
# sum of n_s terms) + sum|W_m|*max_i E_i. Covariance about the computed mean: the Cholesky
# backward error gamma_{L+1}|C||C'| (Higham 2002, Thm 10.3) and the rounding of gamma^2 and
# the weights, (L + 4)*eps*|G||C||C'||G'|; the weighted sum of d*d', (n_s + 4)*eps*sum|W_c|*
# D*D'; the point errors, linear in E because they do not cancel between the points
# (sum|W_c|*(D*E' + E*D')); the error of the mean, which enters only at second order because
# sum_i W_c[i]*(Y_i - y_mean) = 0 in exact arithmetic (sum|W_c|*(E + t_mean)*(E + t_mean)').
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: weighted_covariance, weighted_mean
using LinearAlgebra
using StableRNGs: StableRNG

"""
    random_spd(rng::Any, ::Type{T}, n::Integer) -> Matrix{T}

`G*G'/n + I` with `G` an n x n matrix of standard normal entries, exactly symmetric:
positive definite, with every eigenvalue at least 1.
"""
function random_spd(rng::Any, ::Type{T}, n::Integer) where {T <: Real}
    G = T.(randn(rng, n, n))
    P = G * G' / n + I
    return (P + P') / 2
end

"""
    columnwise_max(A::AbstractMatrix{<:Real}) -> Vector

The largest entry of each row of `A` over its columns (the max over sigma points).
"""
columnwise_max(A::AbstractMatrix{<:Real}) = vec(maximum(A; dims = 2))

"""
    ut_tolerances(G::AbstractMatrix{<:Real}, c::AbstractVector{<:Real}, mu::AbstractVector{<:Real}, C::AbstractMatrix{<:Real}, w::UnscentedWeights, k_point::Integer) -> NamedTuple

First-order round-off bounds (header of this file) of the weighted mean `mean`, the
covariance `cov` about it and the cross-covariance `cross` (points of `mu` against the
mapped points) of the points of `mu` and the Cholesky factor `C`, mapped through
`G*X + c`. Computed in the element type of `w`.
"""
function ut_tolerances(
        G::AbstractMatrix{<:Real}, c::AbstractVector{<:Real}, mu::AbstractVector{<:Real},
        C::AbstractMatrix{<:Real}, w::UnscentedWeights, k_point::Integer,
    )
    T = eltype(w.W_m)
    e = eps(T)
    L = w.L
    n_s = 2L + 1
    absG, absC = T.(abs.(G)), T.(abs.(C))
    Z = hcat(abs.(mu), abs.(mu) .+ w.gamma .* absC, abs.(mu) .+ w.gamma .* absC)
    M = absG * Z .+ abs.(c)
    E_Y = columnwise_max(k_point * e .* M)
    E_X = columnwise_max(e .* Z)
    D_Y = columnwise_max(w.gamma .* (absG * absC))
    D_X = columnwise_max(w.gamma .* absC)
    sum_m, sum_c = sum(abs, w.W_m), sum(abs, w.W_c)
    t_mean = (n_s + 4) * e * sum_m .* columnwise_max(M) .+ sum_m .* E_Y
    GC = absG * absC
    cov = (L + 4) * e .* (GC * GC') .+ (n_s + 4) * e * sum_c .* (D_Y * D_Y') .+
        sum_c .* (D_Y * E_Y' .+ E_Y * D_Y') .+ sum_c .* ((E_Y .+ t_mean) * (E_Y .+ t_mean)')
    cross = (L + 4) * e .* (absC * GC') .+ (n_s + 4) * e * sum_c .* (D_X * D_Y') .+
        sum_c .* (D_X * E_Y' .+ E_X * D_Y') .+ sum_c .* (E_X * (E_Y .+ t_mean)')
    return (; mean = t_mean, cov, cross)
end

"""
    upper_symmetric(P::AbstractMatrix{<:Real}) -> Matrix

`P` with its lower triangle replaced by the transpose of its upper one: the matrix that
`sigma_points` factorises (`Symmetric(P, :U)`).
"""
upper_symmetric(P::AbstractMatrix{<:Real}) = Matrix(Symmetric(P, :U))

"""
    kf_predict(A::AbstractMatrix{<:Real}, c::AbstractVector{<:Real}, x_hat::AbstractVector{<:Real}, P::AbstractMatrix{<:Real}, R_v::AbstractMatrix{<:Real}) -> Tuple{Vector{BigFloat}, Matrix{BigFloat}}

The time update of the Kalman filter for `x_k = A*x_{k-1} + c + v`, in BigFloat from the
given values: `x_pred = A*x_hat + c`, `P_pred = A*P*A' + R_v` (`P` read as
`upper_symmetric(P)`). This is Table 7.3, Eqs. (7.52)-(7.55), of wan2001 for a linear F,
given that the points reproduce the mean and covariance (UF1).
"""
function kf_predict(
        A::AbstractMatrix{<:Real}, c::AbstractVector{<:Real}, x_hat::AbstractVector{<:Real},
        P::AbstractMatrix{<:Real}, R_v::AbstractMatrix{<:Real},
    )
    Ab = big.(A)
    return Ab * big.(x_hat) + big.(c), Ab * big.(upper_symmetric(P)) * Ab' + big.(R_v)
end

"""
    kf_update(Hm::AbstractMatrix{<:Real}, x_pred::AbstractVector{<:Real}, P_pred::AbstractMatrix{<:Real}, y::AbstractVector{<:Real}, R_n::AbstractMatrix{<:Real}, S::AbstractVector{<:Integer}) -> NamedTuple

The measurement update of the Kalman filter for `y = Hm*x + n` restricted to the rows `S`,
in BigFloat: `y_pred = H*x_pred`, `P_yy = H*P_pred*H' + R_n[S, S]`, `P_xy = P_pred*H'`,
`K = P_xy/P_yy`, `x_hat = x_pred + K*(y[S] - y_pred)`, `P = P_pred - K*P_yy*K'`, with
`H = Hm[S, :]` and `P_pred` read as `upper_symmetric(P_pred)`. This is Table 7.3, Eqs.
(7.56) as redrawn (U1 (c)) to (7.63), of wan2001 for a linear H, given that the redrawn
points reproduce `x_pred` and `P_pred` (UF1); for a Gaussian n the rows S are the marginal
of the observation (D030).
"""
function kf_update(
        Hm::AbstractMatrix{<:Real}, x_pred::AbstractVector{<:Real}, P_pred::AbstractMatrix{<:Real},
        y::AbstractVector{<:Real}, R_n::AbstractMatrix{<:Real}, S::AbstractVector{<:Integer},
    )
    H = big.(Hm[S, :])
    Pp = big.(upper_symmetric(P_pred))
    y_pred = H * big.(x_pred)
    P_yy = H * Pp * H' + big.(R_n[S, S])
    P_xy = Pp * H'
    K = P_xy / P_yy
    nu = big.(y[S]) - y_pred
    return (; y_pred, P_yy, P_xy, K, nu, x_hat = big.(x_pred) + K * nu, P = Pp - K * P_yy * K', P_yy_inv = inv(P_yy))
end

"""
    update_tolerances(Hm::AbstractMatrix{<:Real}, x_pred::AbstractVector{<:Real}, P_pred::AbstractMatrix{<:Real}, R_n::AbstractMatrix{<:Real}, S::AbstractVector{<:Integer}, kf::NamedTuple, w::UnscentedWeights) -> NamedTuple

First-order round-off bounds of `x_hat` and `P` of `unscented_update` against `kf`
(`kf_update` on the same inputs). From `ut_tolerances` of the redrawn points through
`H = Hm[S, :]` come the errors of `y_pred`, `P_yy` (plus the add of `R_n`) and `P_xy`. The
solve with the Cholesky factor C_y of `P_yy` acts as a perturbation of `P_yy` by at most
gamma_{3m+1}|C_y||C_y'| (Higham 2002, Thm 10.4), so the gain's error is at most
`(dP_xy + |K|*dP_yy)*|P_yy^-1|`; the products and adds of Eqs. (7.62)-(7.63) add (m + 3)*eps
of the magnitudes of their terms.
"""
function update_tolerances(
        Hm::AbstractMatrix{<:Real}, x_pred::AbstractVector{<:Real}, P_pred::AbstractMatrix{<:Real},
        R_n::AbstractMatrix{<:Real}, S::AbstractVector{<:Integer}, kf::NamedTuple, w::UnscentedWeights,
    )
    T = eltype(w.W_m)
    e = eps(T)
    H = Hm[S, :]
    m, n = size(H)
    C = cholesky(Symmetric(P_pred, :U)).L
    t = ut_tolerances(H, zeros(T, m), x_pred, C, w, n + 2)
    HC = abs.(H) * abs.(C)
    d_yy = t.cov .+ e .* (HC * HC' .+ abs.(R_n[S, S]))
    K, P_yy, nu = T.(abs.(kf.K)), T.(abs.(kf.P_yy)), T.(abs.(kf.nu))
    C_y = abs.(cholesky(Symmetric(T.(kf.P_yy))).L)
    d_K = (t.cross .+ K * (d_yy .+ (3m + 1) * e .* (C_y * C_y'))) * T.(abs.(kf.P_yy_inv))
    KPK = K * P_yy * K'
    tol_x_hat = d_K * nu .+ K * t.mean .+ (m + 2) * e .* (K * nu) .+ e .* T.(abs.(kf.x_hat))
    tol_P = d_K * P_yy * K' .+ K * P_yy * d_K' .+ K * d_yy * K' .+ (m + 3) * e .* KPK .+
        e .* T.(abs.(upper_symmetric(P_pred)))
    return (; x_hat = tol_x_hat, P = tol_P)
end

"""
    within(a::AbstractArray{<:Real}, b::AbstractArray{<:Real}, tol::AbstractArray{<:Real}) -> Bool

Whether `|a - b| <= tol` elementwise, the difference taken in BigFloat.
"""
within(a::AbstractArray{<:Real}, b::AbstractArray{<:Real}, tol::AbstractArray{<:Real}) =
    size(a) == size(b) == size(tol) && all(abs.(big.(a) .- big.(b)) .<= big.(tol))

"""
    linear_system(rng::Any, n::Integer, m::Integer, steps::Integer) -> NamedTuple

A random linear-Gaussian system and a simulated record of it, all Float64: `A` scaled to
spectral norm 0.95, `Hm` (m x n), `R_v`, `R_n` and `P0` from `random_spd`, the known
inputs `c[k] = B*u_k` (B n x 2, u_k standard normal), `x_hat0`, and the observations
`y[k] = Hm*x_k + n_k` of the state `x_k = A*x_{k-1} + c[k] + v_k`, with v_k and n_k drawn
from N(0, R_v) and N(0, R_n).
"""
function linear_system(rng::Any, n::Integer, m::Integer, steps::Integer)
    A = randn(rng, n, n)
    A .*= 0.95 / opnorm(A)
    Hm = randn(rng, m, n)
    R_v, R_n, P0 = random_spd(rng, Float64, n), random_spd(rng, Float64, m), random_spd(rng, Float64, n)
    B = randn(rng, n, 2)
    c = [B * randn(rng, 2) for _ in 1:steps]
    x_hat0 = randn(rng, n)
    x = x_hat0 + cholesky(P0).L * randn(rng, n)
    y = Vector{Vector{Float64}}(undef, steps)
    for k in 1:steps
        x = A * x + c[k] + cholesky(R_v).L * randn(rng, n)
        y[k] = Hm * x + cholesky(R_n).L * randn(rng, m)
    end
    return (; A, Hm, R_v, R_n, P0, c, x_hat0, y)
end

"""
    uf1_checks(rng::Any, ::Type{T}, L::Integer, alpha::Real, beta::Real, kappa::Real) -> NamedTuple

The checks (i)-(v) of UF1 on a random mean and covariance (`random_spd`) of dimension `L`
in type `T`: (i) sum(W_m) = 1 and (ii) sum(W_c) = 2 - alpha^2 + beta (wan2000 8.2), each
within the rounding of the weights and the sum; (iii) the first point is the mean,
bitwise; (iv) the weighted mean and (v) the weighted covariance about it reproduce the
mean and covariance (wan2000 assumption 2, Eqs. (17)-(18)) within `ut_tolerances`.
"""
function uf1_checks(rng::Any, ::Type{T}, L::Integer, alpha::Real, beta::Real, kappa::Real) where {T <: Real}
    w = UnscentedWeights(T, L, alpha, beta, kappa)
    x_mean = T.(randn(rng, L))
    P_x = random_spd(rng, T, L)
    sigma = sigma_points(x_mean, P_x, w)
    e = eps(T)
    n_s = 2L + 1
    sum_m, sum_c = sum(abs, w.W_m), sum(abs, w.W_c)
    m = weighted_mean(sigma, w.W_m)
    cov = weighted_covariance(sigma, m, sigma, m, w.W_c)
    t = ut_tolerances(Matrix{T}(I, L, L), zeros(T, L), x_mean, cholesky(Symmetric(P_x, :U)).L, w, 1)
    return (;
        i = abs(sum(w.W_m) - 1) <= n_s * e * sum_m,
        ii = abs(sum(w.W_c) - (2 - w.alpha^2 + w.beta)) <= (n_s + 2) * e * (sum_c + w.alpha^2 + abs(w.beta)),
        iii = sigma[:, 1] == x_mean,
        iv = within(m, x_mean, t.mean),
        v = within(cov, P_x, t.cov),
    )
end
