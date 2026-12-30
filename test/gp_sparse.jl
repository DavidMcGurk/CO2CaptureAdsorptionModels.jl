# Test list 2 of docs/plans/pse-gaussian-processes.md, Sec. 11.2: the sparse GP
# (src/gp/sparse.jl), the models (src/gp/models.jl), the metrics (src/gp/metrics.jl) and
# the choice of m (src/gp/inputs.jl): GS1-GS10, GS12, GSel2, GM1-GM3, GE1; test list 12
# (Sec. 11.11), the rho criterion's Hessian: HF1-HF4; test list 15 (Sec. 11.15), the fit's
# progress log: FP1-FP3. Expected values
# are closed forms evaluated here from the specs' equations on inputs small enough to write
# out, or invariants. Nothing is written anywhere.
using CO2CaptureAdsorptionModels
using ForwardDiff
using LinearAlgebra
using StableRNGs: StableRNG
using Test

@isdefined(gp_point_row) || include("gp_helpers.jl")
@isdefined(gp_settings) || include("gp_sparse_helpers.jl")

@testset "GS1: kernel of Eq. (12) against its closed form [kennedy2001 Eq. (12)]" begin
    k = SEKernel(2.0, [0.5, 0.25])
    # Round-off of one exp and a short sum: rtol 1e-14.
    @test isapprox(kernel_value(k, [0.0, 0.0], [1.0, 2.0]), 2 * exp(-1.5); rtol = 1.0e-14)
    @test kernel_value(k, [0.3, -1.2], [0.3, -1.2]) == 2.0
    @test kernel_value(k, [0.0, 0.0], [1.0, 2.0]) == kernel_value(k, [1.0, 2.0], [0.0, 0.0])
end

@testset "GS2: kernel of Eqs. (2.12)-(2.13), one product variance [perdikaris2017 Eqs. (2.12), (2.13); U1]" begin
    k = NARGPKernel(1.5, [0.4, 2.0], 3.0, 0.2, [1.0, 0.5])
    z, zp = [0.0, 1.0, 0.7], [0.5, 0.0, 0.2]
    expected = 1.5 * exp(-(0.4 * 0.25 + 2.0 * 1.0) / 2) * exp(-3.0 * 0.25 / 2) + 0.2 * exp(-(1.0 * 0.25 + 0.5 * 1.0) / 2)
    @test isapprox(kernel_value(k, z, zp), expected; rtol = 1.0e-14)
    @test isapprox(kernel_value(k, z, z), 1.5 + 0.2; rtol = 1.0e-14)
end

@testset "GS3: exact GP against an explicit 2 x 2 solve [titsias2009 Eqs. (1), (2); p. 568]" begin
    s, w, noise = 1.5, 0.8, 0.1
    k = SEKernel(s, [w])
    X, y, xs = reshape([0.0, 1.0], 2, 1), [0.3, -0.2], 0.4
    c11 = s + noise
    c12 = s * exp(-w)
    detC = c11^2 - c12^2
    Cinv = [c11 -c12; -c12 c11] ./ detC
    kstar = [s * exp(-w * 0.16), s * exp(-w * 0.36)]
    mean = dot(kstar, Cinv * y)
    var_latent = s - dot(kstar, Cinv * kstar)
    logp = -dot(y, Cinv * y) / 2 - log(detC) / 2 - log(2pi)
    p = exact_predict(k, noise, X, y, reshape([xs], 1, 1))
    # A 2 x 2 solve with condition number below 10: rtol 1e-12.
    @test isapprox(p.mean[1], mean; rtol = 1.0e-12)
    @test isapprox(p.var_latent[1], var_latent; rtol = 1.0e-12)
    @test isapprox(p.var[1], var_latent + noise; rtol = 1.0e-12)
    @test isapprox(exact_log_marginal(k, noise, X, y), logp; rtol = 1.0e-12)
end

@testset "GS4: the bound is a lower bound of the log marginal likelihood [titsias2009 p. 570]" begin
    rng = StableRNG(1)
    for _ in 1:20
        X, Xm = rand(rng, 30, 2) .* 4, rand(rng, 5, 2) .* 4
        y = randn(rng, 30)
        k = SEKernel(0.5 + rand(rng), 0.2 .+ rand(rng, 2))
        noise = 0.05 + rand(rng) / 2
        logp = exact_log_marginal(k, noise, X, y)
        # Round-off allowance of the two evaluations.
        @test collapsed_bound(k, noise, X, y, Xm) <= logp + 1.0e-10 * abs(logp)
    end
end

@testset "GS5: exactness at X_m = X, and Eqs. (6), (9), (10) as printed [titsias2009 U4 (c); Eqs. (6), (9), (10)]" begin
    k, noise = SEKernel(1.2, [0.5]), 0.1
    X = reshape(collect(0.0:1.5:13.5), :, 1)
    y = sin.(vec(X)) .+ 0.1 .* cos.(3 .* vec(X))
    Xs = reshape(collect(range(-0.5, 14.0; length = 10)), :, 1)
    @test cond(kernel_matrix(k, X, X)) < 1.0e4
    exact = exact_predict(k, noise, X, y, Xs)
    sparse = sparse_predict(k, noise, X, y, X, Xs)
    # cond(K_nn) < 1e4 in double precision: rtol 1e-8.
    @test isapprox(collapsed_bound(k, noise, X, y, X), exact_log_marginal(k, noise, X, y); rtol = 1.0e-8)
    @test isapprox(sparse.mean, exact.mean; rtol = 1.0e-8)
    @test isapprox(sparse.var_latent, exact.var_latent; rtol = 1.0e-8)
    # Eqs. (6), (9), (10) evaluated literally, with explicit inverses, on a small problem.
    rng = StableRNG(4)
    X8, Xm3, Xs4 = rand(rng, 8, 1) .* 5, reshape([0.5, 2.5, 4.5], 3, 1), rand(rng, 4, 1) .* 5
    y8 = randn(rng, 8)
    Knn, Knm, Kmm = kernel_matrix(k, X8, X8), kernel_matrix(k, X8, Xm3), kernel_matrix(k, Xm3, Xm3)
    Kmn = permutedims(Knm)
    Qnn = Knm * inv(Kmm) * Kmn
    C = noise * I + Qnn
    FV = -dot(y8, inv(C) * y8) / 2 - logdet(C) / 2 - 8 * log(2pi) / 2 - tr(Knn - Qnn) / (2 * noise)
    Sigma = inv(Kmm + Kmn * Knm ./ noise)
    mu = Kmm * Sigma * Kmn * y8 ./ noise
    A = Kmm * Sigma * Kmm
    B = inv(Kmm) * A * inv(Kmm)
    Kxm = kernel_matrix(k, Xs4, Xm3)
    mean6 = Kxm * inv(Kmm) * mu
    var6 = [k.sigma_2_sq - dot(Kxm[i, :], inv(Kmm) * Kxm[i, :]) + dot(Kxm[i, :], B * Kxm[i, :]) for i in 1:4]
    p = sparse_predict(k, noise, X8, y8, Xm3, Xs4)
    # Explicit inverses of 3 x 3 and 8 x 8 matrices with moderate condition numbers: rtol 1e-8.
    @test isapprox(collapsed_bound(k, noise, X8, y8, Xm3), FV; rtol = 1.0e-8)
    @test isapprox(p.mean, mean6; rtol = 1.0e-8)
    @test isapprox(p.var_latent, var6; rtol = 1.0e-8)
end

@testset "GS6: noisy-output variance is the latent variance plus sigma^2 [titsias2009 U2]" begin
    rng = StableRNG(6)
    k, noise = SEKernel(0.9, [1.3]), 0.07
    X, Xm, Xs = rand(rng, 20, 1), rand(rng, 4, 1), rand(rng, 5, 1)
    p = sparse_predict(k, noise, X, randn(rng, 20), Xm, Xs)
    @test p.var == p.var_latent .+ noise
end

@testset "GS7: the physics mean enters by centring [titsias2009 U1; kennedy2001 Eqs. (5), (6)]" begin
    p = GPParameters(SEKernel(1.0, [1.0]), 0.1, 1.5, 0.2)
    f = [0.1, -0.4, 0.9]
    @test CO2CaptureAdsorptionModels.gp_target(:M3, 1.5 .* f .+ 0.2, f, p) == zeros(3)
    rng = StableRNG(7)
    X, Xm = rand(rng, 12, 1), rand(rng, 3, 1)
    @test sparse_predict(SEKernel(1.0, [1.0]), 0.1, X, zeros(12), Xm, rand(rng, 4, 1)).mean == zeros(4)
    # A fitted M3: the prediction is y_mean + y_std (rho f_s + beta_2 + m^q).
    X = rand(rng, 80, 1) .* 4
    f = sin.(vec(X))
    y = 1.5 .* f .+ 0.2 .+ 0.1 .* gp_draw(rng, SEKernel(1.0, [1.0]), 0.05, X)
    fit = fit_gp(:M3, ["x"], X, f, y, 1:10, gp_settings(), StableRNG(100))
    Xn = rand(rng, 5, 1) .* 4
    fn = sin.(vec(Xn))
    s, q = fit.standardisation, fit.parameters
    Xs, fs = (Xn .- s.x_mean') ./ s.x_std', (fn .- s.y_mean) ./ s.y_std
    mq = sparse_predict(q.kernel, q.sigma2, fit.Z, fit.r, fit.Zm, Xs; fit.jitter).mean
    # Round-off of the same operations in another order: rtol 1e-12.
    @test isapprox(predict_gp(fit, Xn, fn).mean, s.y_mean .+ s.y_std .* (q.rho .* fs .+ q.beta_2 .+ mq); rtol = 1.0e-12)
end

@testset "GS8: fitting reaches a maximum of the bound [titsias2009 Sec. 3]" begin
    rng = StableRNG(2)
    k, noise = SEKernel(1.0, [0.5, 2.0]), 0.05
    X = rand(rng, 400, 2) .* 3
    y = gp_draw(rng, k, noise, X)
    inducing = sort!(CO2CaptureAdsorptionModels.shuffled_indices(400, rng)[1:40])
    fit = fit_gp(:M1, ["x1", "x2"], X, nothing, y, inducing, gp_settings(), StableRNG(100))
    @test fit.gradient_norm < 1.0e-5
    generating = gp_objective(:M1, standardised_params(:M1, fit, k, noise, 0, 0), fit.Z, nothing, fit.r, fit.Zm; fit.jitter)
    @test gp_objective(:M1, fit.params, fit.Z, nothing, fit.r, fit.Zm; fit.jitter) >= generating
end

@testset "GS9: rho and beta_2 fitted with the hyperparameters [kennedy2001 U4]" begin
    rng = StableRNG(9)
    k, noise = SEKernel(0.3, [1.0]), 0.02
    X = rand(rng, 300, 1) .* 4
    f = sin.(2 .* vec(X))
    y = 1.5 .* f .+ 0.2 .+ gp_draw(rng, k, noise, X)
    fit = fit_gp(:M3, ["x"], X, f, y, sort!(CO2CaptureAdsorptionModels.shuffled_indices(300, rng)[1:30]), gp_settings(), StableRNG(100))
    s = fit.standardisation
    ys, fs = (y .- s.y_mean) ./ s.y_std, (f .- s.y_mean) ./ s.y_std
    @test fit.gradient_norm < 1.0e-5
    generating = gp_objective(:M3, standardised_params(:M3, fit, k, noise, 1.5, 0.2), fit.Z, fs, ys, fit.Zm; fit.jitter)
    @test gp_objective(:M3, fit.params, fit.Z, fs, ys, fit.Zm; fit.jitter) >= generating
end

@testset "GS10: prediction is type-stable and differentiable [julia-code rule]" begin
    rng = StableRNG(10)
    X = rand(rng, 60, 2)
    y = gp_draw(rng, SEKernel(1.0, [1.0, 1.0]), 0.05, X)
    fit = fit_gp(:M1, ["a", "b"], X, nothing, y, 1:8, gp_settings(), StableRNG(100))
    @test (@inferred predict_gp(fit, rand(rng, 3, 2), nothing)) isa NamedTuple
    objective = t -> gp_objective(:M1, t, fit.Z, nothing, fit.r, fit.Zm; fit.jitter)
    theta = fit.params .+ 0.1
    g = ForwardDiff.gradient(objective, theta)
    # The reference is a central difference in 256-bit arithmetic (the code is generic in
    # its number type): step 1e-30, so truncation O(h^2) and round-off O(2^-256 / h) are
    # negligible, and the Float64 gradient's own round-off (amplified by cond(K_mm)) is
    # what the tolerance rtol 1e-6 bounds.
    setprecision(BigFloat, 256) do
        h = big"1e-30"
        for i in eachindex(theta)
            e = zeros(BigFloat, length(theta))
            e[i] = h
            fd = (objective(big.(theta) .+ e) - objective(big.(theta) .- e)) / (2h)
            @test isapprox(g[i], Float64(fd); rtol = 1.0e-6, atol = 1.0e-8)
        end
        dual_x = ForwardDiff.derivative(t -> predict_gp(fit, [t 0.5], nothing).mean[1], 0.3)
        mean_at = t -> CO2CaptureAdsorptionModels.sparse_predict(
            fit.parameters.kernel, big(fit.parameters.sigma2), fit.Z, big.(fit.r), fit.Zm,
            ([t 0.5] .- fit.standardisation.x_mean') ./ fit.standardisation.x_std'; fit.jitter,
        ).mean[1]
        fd_x = (mean_at(big"0.3" + h) - mean_at(big"0.3" - h)) / (2h) * fit.standardisation.y_std
        @test isapprox(dual_x, Float64(fd_x); rtol = 1.0e-6, atol = 1.0e-8)
    end
end

@testset "GS12: the rho criterion [PSE GP plan question 13]" begin
    rng = StableRNG(12)
    X = rand(rng, 200, 1) .* 4
    f = sin.(2 .* vec(X))
    y = 1.5 .* f .+ 0.2 .+ 0.05 .* randn(rng, 200)
    good = fit_gp(:M3, ["x"], X, f, y, 1:20, gp_settings(), StableRNG(100))
    @test !good.rho_criterion.not_maximum && good.rho_criterion.rho_in_flat <= 0.01 && good.rho_criterion.se_rho < 0.1
    @test !good.rho_criterion.fixed
    # f constant on the training inputs: rho and beta_2 enter only through rho f + beta_2.
    flat = fit_gp(:M3, ["x"], X, fill(0.7, 200), y, 1:20, gp_settings(), StableRNG(100))
    @test flat.rho_criterion.poorly_determined && flat.rho_criterion.fixed
    @test flat.parameters.rho == 1.0
    # Each clause of the rule decides alone, on constructed -H with rho the second of three
    # parameters: v = (0, c, s) with c = 0.98 spans a flat direction (eigenvalue 0), the
    # other directions have eigenvalues 1e4, so se_rho from them alone is below 0.1.
    decide = negH -> CO2CaptureAdsorptionModels.rho_decision(negH, 2, gp_settings())
    c, s = 0.98, sqrt(1 - 0.98^2)
    V = [1.0 0.0 0.0; 0.0 c -s; 0.0 s c]
    flat_rho = decide(V * Diagonal([1.0e4, 0.0, 1.0e4]) * V')
    @test flat_rho.rho_in_flat > 0.01 && flat_rho.se_rho < 0.1 && flat_rho.poorly_determined
    saddle = decide(Diagonal([1.0e4, 1.0e4, -1.0]))
    @test saddle.not_maximum && saddle.poorly_determined
    loose = decide(Diagonal([1.0e4, 50.0, 1.0e4]))
    @test !loose.not_maximum && loose.rho_in_flat == 0 && loose.se_rho > 0.1 && loose.poorly_determined
    sharp = decide(Diagonal([1.0e4, 1.0e4, 0.0]))
    @test sharp.rho_in_flat == 0 && sharp.se_rho == 0.01 && !sharp.poorly_determined
end
@testset "HF1: the analytical gradient takes dual-number parameters, both kernels [PSE GP plan test list 12, HF1]" begin
    rng = StableRNG(121)
    for pr in hf_problems()[1:2]
        (; kind, params, X, f, y, Zm) = pr
        v = randn(rng, length(params))
        plain = gp_objective_gradient(kind, params, X, f, y, Zm; jitter = 1.0e-8)
        dual = gp_objective_gradient(kind, ForwardDiff.Dual.(params, v), X, f, y, Zm; jitter = 1.0e-8)
        H = ForwardDiff.hessian(t -> gp_objective(kind, t, X, f, y, Zm; jitter = 1.0e-8), params)
        # BLAS (Float64) and generic (dual) summation orders differ by rounding: about 1e3 eps relative, tolerance 1e-12.
        @test abs(ForwardDiff.value(dual.value) - plain.value) <= 1.0e-12 * abs(plain.value)
        # The same rounding difference carried into the gradient, scaled by its curvature: 1e-12 max|H|.
        @test maximum(abs, ForwardDiff.value.(dual.gradient) .- plain.gradient) <= 1.0e-12 * maximum(abs, H)
        # Two exact derivatives of the same Float64 bound, as HF2: 1e-9 max|H| per unit of sum|v|.
        @test maximum(abs, ForwardDiff.partials.(dual.gradient, 1) .- H * v) <= 1.0e-9 * maximum(abs, H) * sum(abs, v)
    end
end

@testset "HF2: the Hessian as the Jacobian of the gradient equals ForwardDiff's Hessian [PSE GP plan test list 12, HF2]" begin
    for pr in hf_problems()[1:2]
        (; kind, params, X, f, y, Zm) = pr
        H = CO2CaptureAdsorptionModels.gp_objective_hessian(kind, params, X, f, y, Zm; jitter = 1.0e-8)
        reference = ForwardDiff.hessian(t -> gp_objective(kind, t, X, f, y, Zm; jitter = 1.0e-8), params)
        # Two exact derivatives of the same Float64 bound; they differ by the rounding of the sums.
        @test maximum(abs, H .- reference) <= 1.0e-9 * maximum(abs, reference)
    end
end

@testset "HF3: the rho criterion decides the same on both routes [PSE GP plan test list 12, HF3]" begin
    settings = gp_settings()
    for pr in hf_problems()
        (; kind, params, X, f, y, Zm, criterion) = pr
        new = rho_determination(kind, params, X, f, y, Zm, settings)
        # params are those at which the fit's criterion decided (GS12's decision point).
        @test isequal(new, Base.structdiff(criterion, (; fixed = true)))
        H_new = CO2CaptureAdsorptionModels.gp_objective_hessian(kind, params, X, f, y, Zm; settings.jitter)
        H_old = ForwardDiff.hessian(t -> gp_objective(kind, t, X, f, y, Zm; settings.jitter), params)
        old = CO2CaptureAdsorptionModels.rho_decision(-H_old, length(params) - 1, settings)
        flat_set = negH -> (lambda = eigvals(Symmetric(negH)); abs.(lambda) .<= settings.flat_tolerance * maximum(abs, lambda))
        @test flat_set(-H_new) == flat_set(-H_old)
        @test new.not_maximum == old.not_maximum && new.poorly_determined == old.poorly_determined
        # Same Hessian within 1e-9 max|H| (HF2), so se_rho within 1e-9 relative.
        @test (isnan(new.se_rho) && isnan(old.se_rho)) || isapprox(new.se_rho, old.se_rho; rtol = 1.0e-9)
    end
end

@testset "HF4: a dual-number gradient pass allocates at most 3 times a Float64 pass [PSE GP plan test list 12, HF4]" begin
    rng = StableRNG(124)
    # d = 8 gives M3 p = 12 parameters, one full ForwardDiff chunk: there the nested-dual
    # route allocates about 3.8 Float64 passes per parameter in total, above the bound below;
    # at d = 3 (p = 7) its total stays under it, the objective being cheap next to the gradient.
    n, m, d = 2000, 100, 8
    X = randn(rng, n, d)
    f, y = sin.(X[:, 1]) .+ 0.3 .* X[:, 2], randn(rng, n)
    for kind in (:M3, :M4)
        Zm = kind == :M4 ? hcat(X[1:m, :], f[1:m]) : X[1:m, :]
        params = 0.3 .* randn(rng, gp_parameter_count(kind, d))
        dual = ForwardDiff.Dual.(params, Float64.(eachindex(params) .== 1))
        plain_pass = () -> gp_objective_gradient(kind, params, X, f, y, Zm; jitter = 1.0e-8)
        dual_pass = () -> gp_objective_gradient(kind, dual, X, f, y, Zm; jitter = 1.0e-8)
        criterion = () -> rho_determination(kind, params, X, f, y, Zm, gp_settings())
        plain_pass()
        dual_pass()
        criterion()
        plain_bytes = @allocated plain_pass()
        # A chunk-1 dual carries two numbers per entry, plus margin.
        @test (@allocated dual_pass()) <= 3 * plain_bytes
        # The rho criterion makes one chunk-1 pass per parameter, the same bound per pass.
        @test (@allocated criterion()) <= 3 * length(params) * plain_bytes
        # A larger chunk lowers the total above but raises the peak per pass, which @allocated cannot see: check the chunk.
        gradient = t -> gp_objective_gradient(kind, t, X, f, y, Zm; jitter = 1.0e-8).gradient
        @test ForwardDiff.chunksize(CO2CaptureAdsorptionModels.rho_hessian_config(gradient, params)) == 1
    end
end

@testset "GS13: the jitter changes a well-conditioned problem negligibly [D025]" begin
    rng = StableRNG(13)
    k, noise = SEKernel(1.0, [0.3, 0.3]), 0.1
    X, y = rand(rng, 50, 2) .* 6, randn(rng, 50)
    Xm = [0.0 0.0; 3.0 0.0; 6.0 0.0; 0.0 3.0; 3.0 3.0; 6.0 3.0; 0.0 6.0; 3.0 6.0; 6.0 6.0]
    Xs = rand(rng, 5, 2) .* 6
    @test cond(kernel_matrix(k, Xm, Xm)) < 100
    plain, jittered = sparse_predict(k, noise, X, y, Xm, Xs), sparse_predict(k, noise, X, y, Xm, Xs; jitter = 1.0e-8)
    # A relative perturbation 1e-8 of K_mm with cond(K_mm) < 100 moves the results by at
    # most about 1e-6 relative; tolerance 1e-5.
    @test isapprox(collapsed_bound(k, noise, X, y, Xm; jitter = 1.0e-8), collapsed_bound(k, noise, X, y, Xm); rtol = 1.0e-5)
    @test isapprox(jittered.mean, plain.mean; rtol = 1.0e-5)
    @test isapprox(jittered.var, plain.var; rtol = 1.0e-5)
end

@testset "GS14: with the jitter, the factorisation succeeds in the worst case [D025]" begin
    # 1000 inducing inputs within 1e-9 of one point: K_mm is sigma^2 times a matrix of
    # ones to round-off, rank 1. Without jitter the factorisation fails; with 1e-8 its
    # smallest eigenvalue is 1e-8 sigma^2 and its condition number about 1e11.
    rng = StableRNG(14)
    k, noise = SEKernel(2.0, [1.0]), 0.1
    Xm = 0.5 .+ 1.0e-9 .* rand(rng, 1000, 1)
    X, y = rand(rng, 30, 1), randn(rng, 30)
    @test_throws PosDefException collapsed_bound(k, noise, X, y, Xm)
    @test isfinite(collapsed_bound(k, noise, X, y, Xm; jitter = 1.0e-8))
    @test all(isfinite, sparse_predict(k, noise, X, y, Xm, rand(rng, 3, 1); jitter = 1.0e-8).var)
end

@testset "GS15: L-BFGS with seeded restarts keeps the best start [titsias2009 M2; perdikaris2017 M1; D029]" begin
    rng = StableRNG(15)
    X = rand(rng, 150, 2) .* 3
    y = gp_draw(rng, SEKernel(1.0, [0.5, 2.0]), 0.05, X)
    settings = (; gp_settings()..., restarts = 4)
    fit = fit_gp(:M1, ["a", "b"], X, nothing, y, 1:15, settings, StableRNG(7))
    @test length(fit.start_bounds) == 4 && fit.best_start == argmax(fit.start_bounds)
    # The kept parameters give the best start's bound, which no other start exceeds.
    best = gp_objective(:M1, fit.params, fit.Z, nothing, fit.r, fit.Zm; fit.jitter)
    @test isapprox(best, maximum(fit.start_bounds); rtol = 1.0e-12)
    @test all(b -> b <= best + 1.0e-12 * abs(best), fit.start_bounds)
    # The first start is the configured one: a single-start fit reaches the same bound.
    single = fit_gp(:M1, ["a", "b"], X, nothing, y, 1:15, gp_settings(), StableRNG(7))
    @test isapprox(single.start_bounds[1], fit.start_bounds[1]; rtol = 1.0e-12)
    again = fit_gp(:M1, ["a", "b"], X, nothing, y, 1:15, settings, StableRNG(7))
    @test again.start_bounds == fit.start_bounds && again.params == fit.params
end

@testset "GS16: the analytical gradient equals ForwardDiff's [titsias2009 Eq. (9); docs/derivations/gp-bound-gradient.md]" begin
    rng = StableRNG(16)
    X, y = rand(rng, 40, 2) .* 3, randn(rng, 40)
    f = sin.(X[:, 1]) .+ 0.3 .* X[:, 2]
    Xm = rand(rng, 6, 2) .* 3
    for kind in (:M1, :M2, :M3, :M4), jitter in (0.0, 1.0e-8)
        params = 0.3 .* randn(rng, gp_parameter_count(kind, 2))
        Zm = kind in (:M2, :M4) ? hcat(Xm, sin.(Xm[:, 1]) .+ 0.3 .* Xm[:, 2]) : Xm
        g = gp_objective_gradient(kind, params, X, f, y, Zm; jitter)
        reference = ForwardDiff.gradient(t -> gp_objective(kind, t, X, f, y, Zm; jitter), params)
        # Both are exact derivatives of the same function, evaluated in Float64 with
        # moderately conditioned 6 x 6 and 40 x 40 problems: rtol 1e-8.
        @test isapprox(g.value, gp_objective(kind, params, X, f, y, Zm; jitter); rtol = 1.0e-12)
        @test isapprox(g.gradient, reference; rtol = 1.0e-8)
    end
end

@testset "GSel2: the smallest m within the tolerance of the best [PSE GP plan question 14]" begin
    @test choose_inducing_count(Dict(250 => 1.002, 500 => 0.995, 1000 => 0.99), 0.01) == 500
    # "Within" is inclusive: exactly at the tolerance counts (dyadic values, no round-off).
    @test choose_inducing_count(Dict(250 => 1.0, 500 => 0.75, 1000 => 0.5), 0.5) == 250
    @test choose_inducing_count(Dict(250 => 1.0, 500 => 0.95, 1000 => 0.9), 0.01) == 1000
    @test choose_inducing_count(Dict(250 => 1.0, 500 => 1.0, 1000 => 1.0), 0.01) == 250
end

@testset "GM1: coverage of central intervals on draws from the predictive [PSE GP plan Sec. 6]" begin
    rng = StableRNG(21)
    n = 20_000
    mu, sd = randn(rng, n), 0.5 .+ rand(rng, n)
    y = mu .+ sd .* randn(rng, n)
    for c in (0.9, 0.5)
        # n = 20 000 Bernoulli(c) indicators: standard error sqrt(c (1 - c) / n); 4 of them.
        @test abs(coverage(y, mu, sd, c) - c) <= 4 * sqrt(c * (1 - c) / n)
    end
end

@testset "GM2: NLPD against its closed form [PSE GP plan Sec. 6]" begin
    @test isapprox(nlpd([1.0], [1.0], [0.3]), log(2pi * 0.09) / 2; rtol = 1.0e-14)
    y, mu, sd = [0.0, 1.0, -2.0], [0.5, 1.0, -1.0], [1.0, 2.0, 0.5]
    expected = sum(log(2pi * sd[i]^2) / 2 + (y[i] - mu[i])^2 / (2 * sd[i]^2) for i in 1:3) / 3
    @test isapprox(nlpd(y, mu, sd), expected; rtol = 1.0e-14)
end

@testset "GM3: run-level bootstrap interval [PSE GP plan Sec. 8]" begin
    a = run_bootstrap([0, 10], [10, 10], 4000, StableRNG(31))
    @test (a.rate, a.lower, a.upper) == (0.5, 0.0, 1.0)
    b = run_bootstrap([3, 3, 3], [10, 10, 10], 4000, StableRNG(32))
    @test (b.rate, b.lower, b.upper) == (0.3, 0.3, 0.3)
    @test run_bootstrap([0, 10], [10, 10], 4000, StableRNG(31)) == a
end

@testset "SD10, SD11: run_resamples gives draws, run by run within each resample, and its interval is recomputed from them [PSE GP plan Sec. 8; test list 6 SD10, SD11]" begin
    n, B = 4, 3
    draws = run_resamples(n, B, StableRNG(33))
    @test size(draws) == (n, B) && eltype(draws) <: Integer
    # The draw order of run_bootstrap before it became a user of run_resamples
    # (src/gp/metrics.jl:78-84 at origin/main): resample by resample, n draws of
    # rand(rng, 1:n) each, so that GM3's intervals and kept results do not move.
    rng = StableRNG(33)
    @test draws == reshape([rand(rng, 1:n) for _ in 1:(n * B)], n, B)
    violations, counts = [1, 0, 3, 2], [5, 4, 6, 5]
    for (b_count, seed) in ((3, 33), (500, 34))
        resamples = run_resamples(n, b_count, StableRNG(seed))
        rates = [sum(violations[resamples[:, b]]) / sum(counts[resamples[:, b]]) for b in 1:b_count]
        r = run_bootstrap(violations, counts, b_count, StableRNG(seed))
        @test r.rate == 6 / 20
        @test (r.lower, r.upper) == (empirical_quantile(rates, 0.025), empirical_quantile(rates, 0.975))
    end
    @test_throws ArgumentError run_resamples(0, 3, StableRNG(1))
    @test_throws ArgumentError run_resamples(3, 0, StableRNG(1))
end

@testset "GE1: the margin psi_alpha = Phi^-1(1 - alpha) [PSE GP plan question 6]" begin
    for alpha in (0.01, 0.05, 0.1)
        @test isapprox(normal_cdf(margin(alpha)), 1 - alpha; rtol = 1.0e-12)
    end
    @test margin(0.5) == 0.0
end

@testset "FP1: one header, then per pass and start the iterations 0 to n without gaps, n the optimiser's count for that start; a pass-2 block when rho is fixed [PSE GP plan Sec. 11.15, FP1]" begin
    cases = fp_cases()
    @test cases.m1.fit.rho_criterion === nothing
    @test !cases.m3.fit.rho_criterion.fixed && cases.flat.fit.rho_criterion.fixed
    for (name, case) in pairs(cases)
        @testset "$name" begin
            fixed = case.fit.rho_criterion !== nothing && case.fit.rho_criterion.fixed
            # The single-start fits give each start's count: their starts are the fit's own
            # (same final bound), the lifted fits run pass 1 only, the others pass 2 as well.
            for k in 1:2
                @test case.free[k].rho_criterion === nothing || !case.free[k].rho_criterion.fixed
                @test (fixed ? case.single[k] : case.free[k]).start_bounds[1] == case.fit.start_bounds[k]
                fixed && @test case.single[k].rho_criterion.fixed
            end
            log = case.log
            @test log.headers == 1 && !isempty(log.lines) && log.lines[1] == FP_HEADER
            blocks = fp_blocks(log.rows)
            @test [(b.pass, b.start) for b in blocks] == (fixed ? [(1, 1), (1, 2), (2, 1), (2, 2)] : [(1, 1), (1, 2)])
            for b in blocks
                n = (b.pass == 1 ? case.free[b.start] : case.single[b.start]).iterations
                @test [r.iteration for r in b.rows] == 0:n
            end
            last_pass = fixed ? 2 : 1
            chosen = only(b for b in blocks if (b.pass, b.start) == (last_pass, case.fit.best_start))
            @test chosen.rows[end].iteration == case.fit.iterations
        end
    end
end

@testset "FP2: each start's last logged bound is its recorded final bound and the chosen start's last gradient its recorded norm, exactly; elapsed seconds non-negative and non-decreasing [PSE GP plan Sec. 11.15, FP2]" begin
    for (name, case) in pairs(fp_cases())
        @testset "$name" begin
            blocks = fp_blocks(case.log.rows)
            last_pass = maximum(b.pass for b in blocks)
            for b in blocks
                # A pass-1 block followed by a refit is recorded by the lifted single-start fit.
                recorded = b.pass == last_pass ? case.fit.start_bounds[b.start] : case.free[b.start].start_bounds[1]
                @test b.rows[end].bound == recorded
            end
            chosen = only(b for b in blocks if (b.pass, b.start) == (last_pass, case.fit.best_start))
            @test chosen.rows[end].gradient_norm == case.fit.gradient_norm
            elapsed = [r.elapsed_s for r in case.log.rows]
            @test all(>=(0), elapsed) && issorted(elapsed)
        end
    end
end

@testset "FP3: a fit with progress = IOBuffer() equals the fit without the keyword: parameters, bound, iterations, start bounds, best start, rho criterion [PSE GP plan Sec. 11.15, FP3]" begin
    for (name, case) in pairs(fp_cases())
        @testset "$name" begin
            logged, silent = case.fit, case.silent
            @test logged.params == silent.params
            @test logged.start_bounds == silent.start_bounds && logged.best_start === silent.best_start
            @test logged.start_bounds[logged.best_start] === silent.start_bounds[silent.best_start]
            @test logged.iterations === silent.iterations && logged.converged === silent.converged
            @test logged.gradient_norm === silent.gradient_norm
            @test logged.rho_criterion === silent.rho_criterion
        end
    end
end
