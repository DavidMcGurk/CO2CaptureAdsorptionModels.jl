# W31 of docs/plans/mpc-ukf-filter.md: the generic additive-noise UKF core of
# src/plant/ukf.jl (UF1, UF2, UF2b, UF6-core, UF10). Expected values are invariants of the
# unscented transform (wan2000 Eq. (15), 8.2, assumption 2) and, for linear F and H, the
# Kalman filter in closed form, which Table 7.3 of wan2001 reduces to; it is evaluated in
# BigFloat from the filter's own Float64 inputs of each stage. Round-off bounds are first
# order in eps and derived in plant/ukf_helpers.jl. Nothing is written anywhere.
using CO2CaptureAdsorptionModels
using LinearAlgebra
using StableRNGs: StableRNG
using Test

@isdefined(ut_tolerances) || include("ukf_helpers.jl")

@testset "UF1: weights sum to 1 and 2 - alpha^2 + beta; the points reproduce mean and covariance [wan2000 Eq. (15), Eqs. (17)-(18), 8.2]" begin
    # (alpha, beta, kappa) = (1e-3, 2, 0), the typical values of wan2000 8.1 and the
    # hardest case for round-off, and (1, 0, 0): test inputs of an invariant that holds
    # for any admissible values.
    for L in (3, 180), (alpha, beta, kappa) in ((1.0e-3, 2.0, 0.0), (1.0, 0.0, 0.0))
        r = uf1_checks(StableRNG(31 + L), Float64, L, alpha, beta, kappa)
        @test r.i
        @test r.ii
        @test r.iii
        @test r.iv
        @test r.v
    end
end

@testset "UF2: linear-Gaussian limit equals the Kalman filter, stage by stage [wan2001 Table 7.3, Eqs. (7.52)-(7.63); U1 (c), U2 (a)]" begin
    # For F(x) = A*x + c_k and H(x) = Hm*x, sum W_m = 1, X_0 = x_hat and the exact
    # reproduction of mean and covariance by the points (UF1) reduce Eqs. (7.54)-(7.55) to
    # x_pred = A*x_hat + c_k, P_pred = A*P*A' + R_v, and, with the observation points
    # redrawn from (x_pred, P_pred) (U1 (c)), Eqs. (7.58)-(7.63) to y_pred = Hm*x_pred,
    # P_yy = Hm*P_pred*Hm' + R_n (which holds Hm*R_v*Hm' only because of the redraw),
    # P_xy = P_pred*Hm', K = P_xy/P_yy, x_hat = x_pred + K*(y - y_pred),
    # P = P_pred - K*P_yy*K'. Each stage is compared with these from the filter's own
    # inputs, so that round-off does not compound over the 20 steps.
    steps = 20
    for (n, m) in ((3, 2), (20, 7)), alpha in (1.0, 1.0e-3)
        sys = linear_system(StableRNG(100n + m), n, m, steps)
        w = UnscentedWeights(Float64, n, alpha, 2.0, 0.0)
        x_hat, P = sys.x_hat0, sys.P0
        for k in 1:steps
            propagate = X -> sys.A * X .+ sys.c[k]
            x_pred, P_pred, sigma_prop = unscented_predict(propagate, x_hat, P, sys.R_v, w)
            x_exp, P_exp = kf_predict(sys.A, sys.c[k], x_hat, P, sys.R_v)
            C = cholesky(Symmetric(P, :U)).L
            t = ut_tolerances(sys.A, sys.c[k], x_hat, C, w, n + 2)
            AC = abs.(sys.A) * abs.(C)
            # The add of R_v rounds once more.
            tol_P_pred = t.cov .+ eps() .* (AC * AC' .+ abs.(sys.R_v))
            @test size(sigma_prop) == (n, 2n + 1)
            @test within(x_pred, x_exp, t.mean)
            @test within(P_pred, P_exp, tol_P_pred)

            measure = X -> (sys.Hm * X, trues(m, size(X, 2)))
            x_hat, P, used = unscented_update(measure, x_pred, P_pred, sys.y[k], trues(m), sys.R_n, w)
            kf = kf_update(sys.Hm, x_pred, P_pred, sys.y[k], sys.R_n, 1:m)
            tol = update_tolerances(sys.Hm, x_pred, P_pred, sys.R_n, 1:m, kf, w)
            @test used == trues(m)
            @test within(x_hat, kf.x_hat, tol.x_hat)
            @test within(P, kf.P, tol.P)
        end
    end
end

@testset "UF2b: masked update equals the Kalman filter on the kept rows [wan2001 Table 7.3, U2 (a); D030]" begin
    # Availability by hand, per step: rows the plant flags unavailable (y entry NaN) and
    # (row, point) pairs a single observation sigma point flags unavailable (its value
    # NaN). Point 41 is the last of 2L + 1 = 41. Step 5 leaves every row out.
    n, m, steps = 20, 7, 6
    plant_off = [Int[], [2, 5], Int[], [1], [1, 2, 3, 4], Int[]]
    point_off = [Tuple{Int, Int}[], Tuple{Int, Int}[], [(3, 4), (7, 41)], [(1, 1), (6, 10)], [(5, 1), (6, 20), (7, 41)], Tuple{Int, Int}[]]
    kept = [1:7, [1, 3, 4, 6, 7], [1, 2, 4, 5, 6], [2, 3, 4, 5, 7], Int[], 1:7]
    excluded = [0, 2, 2, 2, 7, 0]
    for alpha in (1.0, 1.0e-3)
        sys = linear_system(StableRNG(207), n, m, steps)
        w = UnscentedWeights(Float64, n, alpha, 2.0, 0.0)
        x_hat, P = sys.x_hat0, sys.P0
        for k in 1:steps
            x_pred, P_pred, _ = unscented_predict(X -> sys.A * X .+ sys.c[k], x_hat, P, sys.R_v, w)
            y = copy(sys.y[k])
            y_available = trues(m)
            y[plant_off[k]] .= NaN
            y_available[plant_off[k]] .= false
            measure = function (X)
                Y = sys.Hm * X
                Y_available = trues(size(Y))
                for (r, i) in point_off[k]
                    Y[r, i] = NaN
                    Y_available[r, i] = false
                end
                return Y, Y_available
            end
            x_hat, P, used = unscented_update(measure, x_pred, P_pred, y, y_available, sys.R_n, w)
            @test findall(used) == kept[k]
            @test count(!, used) == excluded[k]
            @test all(isfinite, x_hat) && all(isfinite, P)
            if isempty(kept[k])
                # No arithmetic: the prediction is returned as it is.
                @test x_hat == x_pred
                @test P == P_pred
            else
                kf = kf_update(sys.Hm, x_pred, P_pred, y, sys.R_n, kept[k])
                tol = update_tolerances(sys.Hm, x_pred, P_pred, sys.R_n, kept[k], kf, w)
                @test within(x_hat, kf.x_hat, tol.x_hat)
                @test within(P, kf.P, tol.P)
            end
        end
    end
end

@testset "UF6-core: inputs checked at the public boundary, errors name the value [julia-code rules; plan Risks]" begin
    rng = StableRNG(6)
    w = UnscentedWeights(Float64, 3, 1.0, 2.0, 0.0)
    x, P, R_v, R_n = randn(rng, 3), random_spd(rng, Float64, 3), random_spd(rng, Float64, 3), random_spd(rng, Float64, 2)
    Hm = randn(rng, 2, 3)
    propagate = X -> 0.5 .* X
    measure = X -> (Hm * X, trues(2, size(X, 2)))
    y = randn(rng, 2)

    @test_throws ArgumentError UnscentedWeights(Float64, 0, 1.0, 2.0, 0.0)
    @test_throws "L = 0" UnscentedWeights(Float64, 0, 1.0, 2.0, 0.0)
    # kappa = -L makes L + lambda = alpha^2*(L + kappa) = 0 exactly.
    @test_throws ArgumentError UnscentedWeights(Float64, 3, 1.0e-3, 2.0, -3.0)
    @test_throws "L + lambda" UnscentedWeights(Float64, 3, 1.0e-3, 2.0, -3.0)

    @test_throws "x_mean has 2 entries" sigma_points(zeros(2), P, w)
    @test_throws "P_x is 2 x 2" sigma_points(zeros(3), zeros(2, 2), w)
    @test_throws ArgumentError sigma_points(zeros(3), -P, w)
    @test_throws "P_x is not positive definite" sigma_points(zeros(3), -P, w)

    @test_throws "P is not positive definite" unscented_predict(propagate, x, -P, R_v, w)
    @test_throws "R_v is 2 x 2" unscented_predict(propagate, x, P, R_n, w)
    @test_throws "R_v is not symmetric" unscented_predict(propagate, x, P, R_v + triu(R_v, 1), w)
    @test_throws "propagate returned" unscented_predict(X -> X[:, 1:(end - 1)], x, P, R_v, w)

    @test_throws "P_pred is not positive definite" unscented_update(measure, x, -P, y, trues(2), R_n, w)
    @test_throws "P_yy is not positive definite" unscented_update(measure, x, P, y, trues(2), -100 .* R_n, w)
    @test_throws "measure returned" unscented_update(measure, x, P, randn(rng, 3), trues(3), R_v, w)
    @test_throws "measure returned" unscented_update(X -> (Hm * X, trues(2, 1)), x, P, y, trues(2), R_n, w)
    @test_throws "y_available has 1 entries" unscented_update(measure, x, P, y, trues(1), R_n, w)
    @test_throws "R_n is 3 x 3" unscented_update(measure, x, P, y, trues(2), R_v, w)
    @test_throws "R_n is not symmetric" unscented_update(measure, x, P, y, trues(2), R_n + triu(R_n, 1), w)
    @test_throws "y[1]" unscented_update(measure, x, P, [NaN, 0.0], trues(2), R_n, w)
    @test_throws "measure value [2, 3]" unscented_update(
        X -> (setindex!(Hm * X, NaN, 2, 3), trues(2, size(X, 2))), x, P, y, trues(2), R_n, w,
    )

    # Values that are not finite: a Cholesky factorisation without check reports success on
    # a NaN matrix, so these are refused by their own checks, naming the entry.
    # The NaN is in the upper triangle, the one the factorisation reads.
    P_nan = copy(P)
    P_nan[1, 2] = NaN
    @test_throws ArgumentError sigma_points([0.0, Inf, 0.0], P, w)
    @test_throws "x_mean[2] = Inf" sigma_points([0.0, Inf, 0.0], P, w)
    @test_throws ArgumentError sigma_points(zeros(3), P_nan, w)
    @test_throws "P_x[1, 2] = NaN" sigma_points(zeros(3), P_nan, w)
    @test_throws "x_hat[3] = NaN" unscented_predict(propagate, [x[1], x[2], NaN], P, R_v, w)
    @test_throws "P[1, 2] = NaN" unscented_predict(propagate, x, P_nan, R_v, w)
    @test_throws ArgumentError unscented_predict(X -> setindex!(0.5 .* X, NaN, 2, 4), x, P, R_v, w)
    @test_throws "column 4" unscented_predict(X -> setindex!(0.5 .* X, NaN, 2, 4), x, P, R_v, w)
    @test_throws "[2, 4] = NaN" unscented_predict(X -> setindex!(0.5 .* X, NaN, 2, 4), x, P, R_v, w)
    # With every row left out, the prediction would be returned unchanged.
    @test_throws "x_pred[1] = NaN" unscented_update(measure, [NaN, x[2], x[3]], P, y, falses(2), R_n, w)
    @test_throws "P_pred[1, 2] = NaN" unscented_update(measure, x, P_nan, y, falses(2), R_n, w)
    # A non-finite noise covariance: an Inf passes the symmetry check, and an Inf on a used
    # diagonal of R_n would zero that signal's gain, so both are refused by name.
    R_v_inf, R_n_inf, R_n_nan = copy(R_v), copy(R_n), copy(R_n)
    R_v_inf[2, 2] = Inf
    R_n_inf[1, 1] = Inf
    R_n_nan[2, 2] = NaN
    @test_throws "R_v[2, 2] = Inf" unscented_predict(propagate, x, P, R_v_inf, w)
    @test_throws "R_n[1, 1] = Inf" unscented_update(measure, x, P, y, trues(2), R_n_inf, w)
    @test_throws "R_n[2, 2] = NaN" unscented_update(measure, x, P, y, trues(2), R_n_nan, w)
end

@testset "UF10: generic number types, inferred, own type returned; in BigFloat the values equal the closed-form Kalman filter [julia-code rules; wan2001 Table 7.3]" begin
    # alpha = 1: at alpha = 1e-3 in Float32, n_s*eps*sum|W_m| is about 0.2, so an accuracy
    # check would mean nothing (scoping risks).
    for T in (Float32, BigFloat)
        rng = StableRNG(10)
        w = @inferred UnscentedWeights(T, 3, 1.0, 2.0, 0.0)
        @test w.W_m isa Vector{T} && w.W_c isa Vector{T}
        @test w.alpha isa T && w.beta isa T && w.kappa isa T && w.lambda isa T && w.gamma isa T
        x, P, R_v, R_n = T.(randn(rng, 3)), random_spd(rng, T, 3), random_spd(rng, T, 3), random_spd(rng, T, 2)
        A, Hm = T.(randn(rng, 3, 3)) ./ 4, T.(randn(rng, 2, 3))
        y = T.(randn(rng, 2))
        propagate = X -> A * X
        measure = X -> (Hm * X, trues(2, size(X, 2)))

        sigma = @inferred sigma_points(x, P, w)
        @test sigma isa Matrix{T}
        x_pred, P_pred, sigma_prop = @inferred unscented_predict(propagate, x, P, R_v, w)
        @test x_pred isa Vector{T} && P_pred isa Matrix{T} && sigma_prop isa Matrix{T}
        for y_available in ([true, false], [false, false])
            x_hat, P_new, used = @inferred unscented_update(measure, x_pred, P_pred, y, y_available, R_n, w)
            @test x_hat isa Vector{T} && P_new isa Matrix{T} && used isa Vector{Bool}
        end
        if T === BigFloat
            # Tolerance: UF2's first-order round-off bounds (ukf_helpers.jl) with eps(BigFloat), far below a Float64 step's error.
            x_exp, P_exp = kf_predict(A, zeros(T, 3), x, P, R_v)
            C = cholesky(Symmetric(P, :U)).L
            t = ut_tolerances(A, zeros(T, 3), x, C, w, 3 + 2)
            AC = abs.(A) * abs.(C)
            @test within(x_pred, x_exp, t.mean)
            @test within(P_pred, P_exp, t.cov .+ eps(T) .* (AC * AC' .+ abs.(R_v)))
            x_hat, P_new, _ = unscented_update(measure, x_pred, P_pred, y, trues(2), R_n, w)
            kf = kf_update(Hm, x_pred, P_pred, y, R_n, 1:2)
            tol = update_tolerances(Hm, x_pred, P_pred, R_n, 1:2, kf, w)
            @test within(x_hat, kf.x_hat, tol.x_hat)
            @test within(P_new, kf.P, tol.P)
        end
    end
    # UF1's checks at BigFloat, with eps(BigFloat) in the bounds.
    r = uf1_checks(StableRNG(110), BigFloat, 3, 1.0, 2.0, 0.0)
    @test r.i && r.ii && r.iii && r.iv && r.v
end
