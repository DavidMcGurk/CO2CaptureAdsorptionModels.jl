# The four models of the PSE Gaussian processes (docs/plans/pse-gaussian-processes.md,
# Sec. 2): M1 black box, M2 physics as kernel input, M3 physics in the mean, M4 both, each
# for one output. Inputs and outputs are standardised with training statistics; the
# physics prediction f is standardised with the output's statistics, so rho keeps its
# meaning. Positive parameters are optimised as logarithms (a reparametrisation, not a
# change of model). Inducing inputs are a fixed subset of the training inputs (plan
# question 11; logged as a deviation).

const GP_KINDS = (:M1, :M2, :M3, :M4)

"""
    gp_uses_physics_input(kind::Symbol) -> Bool

Whether the kernel of model `kind` takes the physics prediction as an input (M2, M4).
"""
gp_uses_physics_input(kind::Symbol) = kind in (:M2, :M4)

"""
    gp_uses_physics_mean(kind::Symbol) -> Bool

Whether model `kind` has the mean rho f + beta_2 (M3, M4).
"""
gp_uses_physics_mean(kind::Symbol) = kind in (:M3, :M4)

"""
    GPStandardisation{T <: Real}

Training-set statistics: input means `x_mean` and standard deviations `x_std` (one per
input column) and the output's `y_mean` and `y_std`.
"""
struct GPStandardisation{T <: Real}
    x_mean::Vector{T}
    x_std::Vector{T}
    y_mean::T
    y_std::T
end

"""
    sample_sd(v::AbstractVector{<:Real}) -> Real

The sample standard deviation sqrt(sum (v - mean)^2 / (n - 1)).
"""
sample_sd(v::AbstractVector{<:Real}) = sqrt(sum(abs2, v .- sum(v) / length(v)) / (length(v) - 1))

"""
    gp_standardisation(X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real}) -> GPStandardisation

Column means and sample standard deviations of `X`, and those of `y`. Throws if a column
or `y` is constant.
"""
function gp_standardisation(X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real})
    sd = sample_sd
    x_mean = vec(sum(X; dims = 1)) ./ size(X, 1)
    x_std = [sd(view(X, :, j)) for j in axes(X, 2)]
    y_std = sd(y)
    all(s -> s > 0, x_std) || throw(ArgumentError("an input column is constant on the training set"))
    y_std > 0 || throw(ArgumentError("the output is constant on the training set"))
    return GPStandardisation(x_mean, x_std, sum(y) / length(y), y_std)
end

"""
    GPParameters{T <: Real}

The parameters of one model: `kernel` (`SEKernel` for M1, M3; `NARGPKernel` for M2, M4),
`sigma2` (noise variance), and `rho`, `beta_2` (the mean rho f + beta_2 of M3, M4;
rho = 0 and beta_2 = 0 otherwise), all in standardised units.
"""
struct GPParameters{T <: Real, K}
    kernel::K
    sigma2::T
    rho::T
    beta_2::T
end

"""
    gp_parameter_count(kind::Symbol, d::Integer) -> Int

The length of the unconstrained parameter vector of model `kind` with `d` inputs (the
physics input not counted): M1 and M3 d + 2 (log sigma_2^2, log omega, log sigma^2), M2
and M4 2d + 4 (log sigma_prod^2, log w_rho, log w_f, log sigma_delta^2, log w_delta,
log sigma^2), plus 2 (rho, beta_2) for M3 and M4.
"""
function gp_parameter_count(kind::Symbol, d::Integer)
    kind in GP_KINDS || throw(ArgumentError("unknown model $kind; one of $GP_KINDS"))
    base = gp_uses_physics_input(kind) ? 2d + 4 : d + 2
    return base + (gp_uses_physics_mean(kind) ? 2 : 0)
end

"""
    gp_unpack(kind::Symbol, params::AbstractVector{<:Real}, d::Integer) -> GPParameters

The parameters of model `kind` from its unconstrained vector `params` (layout of
`gp_parameter_count`; rho and beta_2 last).
"""
function gp_unpack(kind::Symbol, params::AbstractVector{<:Real}, d::Integer)
    length(params) == gp_parameter_count(kind, d) ||
        throw(ArgumentError("model $kind with $d inputs has $(gp_parameter_count(kind, d)) parameters, got $(length(params))"))
    T = eltype(params)
    if gp_uses_physics_input(kind)
        kernel = NARGPKernel(
            exp(params[1]), exp.(params[2:(d + 1)]), exp(params[d + 2]), exp(params[d + 3]), exp.(params[(d + 4):(2d + 3)]),
        )
        sigma2 = exp(params[2d + 4])
        next = 2d + 5
    else
        kernel = SEKernel(exp(params[1]), exp.(params[2:(d + 1)]))
        sigma2 = exp(params[d + 2])
        next = d + 3
    end
    rho, beta_2 = gp_uses_physics_mean(kind) ? (params[next], params[next + 1]) : (zero(T), zero(T))
    return GPParameters(kernel, sigma2, rho, beta_2)
end

"""
    gp_initial_params(kind::Symbol, d::Integer, initial::AbstractDict) -> Vector{Float64}

The starting vector of model `kind` from the fit config's `[initial]` table: `variance`
(every kernel variance), `weight` (every roughness or ARD weight), `noise_variance`, and
for M3, M4 `rho` and `beta_2`; standardised units.
"""
function gp_initial_params(kind::Symbol, d::Integer, initial::AbstractDict)
    v, w, s = log(initial["variance"]), log(initial["weight"]), log(initial["noise_variance"])
    params = gp_uses_physics_input(kind) ? vcat(v, fill(w, d), w, v, fill(w, d), s) : vcat(v, fill(w, d), s)
    gp_uses_physics_mean(kind) && append!(params, [initial["rho"], initial["beta_2"]])
    return Float64.(params)
end

"""
    gp_start_sources(kind::Symbol) -> Tuple{Vararg{Symbol}}

The kinds of fit whose parameters can be the first start of a fit of model `kind` (PSE GP
plan Sec. 11.17): the same kind (a continuation) and, for M3 and M4, the model without the
physics mean that they extend by rho and beta_2 (M1 and M2: M3 with rho = 0 and beta_2 = 0
is M1, M4 so is M2, by `gp_unpack`, `gp_design` and `gp_target`).
"""
function gp_start_sources(kind::Symbol)
    kind in GP_KINDS || throw(ArgumentError("unknown model $kind; one of $GP_KINDS"))
    return kind == :M3 ? (:M3, :M1) : kind == :M4 ? (:M4, :M2) : (kind,)
end

"""
    gp_start_params(source::Symbol, kind::Symbol, params::AbstractVector{<:Real}, d::Integer) -> Vector{<:Real}

The first start of a fit of model `kind` with `d` inputs from the fitted unconstrained
parameters `params` of a fit of model `source` (standardised units, layout of
`gp_parameter_count`; PSE GP plan Sec. 11.17): `params` for the same kind, `params` with
rho = 0 and beta_2 = 0 appended for M1 to M3 and M2 to M4, where the bound at the start is
the source's. Refuses any other pairing (`gp_start_sources`) and a vector of the wrong length.
"""
function gp_start_params(source::Symbol, kind::Symbol, params::AbstractVector{<:Real}, d::Integer)
    sources = gp_start_sources(kind)
    source in sources || throw(ArgumentError("a fit of model $kind starts from a fit of model $(join(sources, " or ")) only, not $source"))
    length(params) == gp_parameter_count(source, d) ||
        throw(ArgumentError("model $source with $d inputs has $(gp_parameter_count(source, d)) parameters, got $(length(params))"))
    T = float(eltype(params))
    start = collect(T, params)
    source == kind || append!(start, zeros(T, 2))
    return start
end

"""
    gp_design(kind::Symbol, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}}) -> AbstractMatrix

The kernel's input matrix of model `kind`: `X`, with the physics prediction `f` appended
as the last column for M2 and M4 (perdikaris2017 U4 (ii): the prediction of the same
output only).
"""
function gp_design(kind::Symbol, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}})
    gp_uses_physics_input(kind) || gp_uses_physics_mean(kind) || return X
    f === nothing && throw(ArgumentError("model $kind needs the physics prediction"))
    return gp_uses_physics_input(kind) ? hcat(X, f) : X
end

"""
    gp_target(kind::Symbol, y::AbstractVector{<:Real}, f::Union{Nothing, AbstractVector{<:Real}}, p::GPParameters) -> AbstractVector

The output the zero-mean GP models: `y` for M1, M2, and the residual y - (rho f + beta_2)
for M3, M4 (titsias2009 U1; kennedy2001 Eqs. (5), (6)).
"""
function gp_target(kind::Symbol, y::AbstractVector{<:Real}, f::Union{Nothing, AbstractVector{<:Real}}, p::GPParameters)
    gp_uses_physics_mean(kind) || return y
    return y .- (p.rho .* f .+ p.beta_2)
end

"""
    gp_objective(kind::Symbol, params::AbstractVector{<:Real}, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}}, y::AbstractVector{<:Real}, Xm::AbstractMatrix{<:Real}; jitter::Real = 0) -> Real

The collapsed bound F_V of model `kind` at `params` on standardised data, inducing inputs
`Xm` (rows of the kernel's input matrix), K_mm with the relative `jitter` (D025).
Ref: [titsias2009, Eq. (9)]
"""
function gp_objective(
        kind::Symbol, params::AbstractVector{<:Real}, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}},
        y::AbstractVector{<:Real}, Xm::AbstractMatrix{<:Real}; jitter::Real = 0,
    )
    p = gp_unpack(kind, params, size(X, 2))
    return collapsed_bound(p.kernel, p.sigma2, gp_design(kind, X, f), gp_target(kind, y, f, p), Xm; jitter)
end

"""
    gp_objective_gradient(kind::Symbol, params::AbstractVector{<:Real}, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}}, y::AbstractVector{<:Real}, Xm::AbstractMatrix{<:Real}; jitter::Real = 0) -> NamedTuple

`value` F_V of `gp_objective` and its `gradient` with respect to `params` (layout of
`gp_parameter_count`), from `collapsed_bound_gradient`: the kernel parameters, then
log sigma2, then for M3, M4 dF_V/drho = alpha^T f and dF_V/dbeta_2 = sum(alpha), alpha =
C^-1 r for the residual r = y - (rho f + beta_2) (docs/derivations/gp-bound-gradient.md,
Eq. (10)). Ref: [titsias2009, Eq. (9)]
"""
function gp_objective_gradient(
        kind::Symbol, params::AbstractVector{<:Real}, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}},
        y::AbstractVector{<:Real}, Xm::AbstractMatrix{<:Real}; jitter::Real = 0,
    )
    p = gp_unpack(kind, params, size(X, 2))
    g = collapsed_bound_gradient(p.kernel, p.sigma2, gp_design(kind, X, f), gp_target(kind, y, f, p), Xm; jitter)
    gradient = vcat(g.kernel, g.log_sigma2)
    gp_uses_physics_mean(kind) && append!(gradient, [-dot(g.y, f), -sum(g.y)])
    return (; value = g.bound, gradient)
end

"""
    GPFit

A fitted model: `kind`, `jitter` (relative, D025), `inputs` (names), `standardisation`, `params` (unconstrained,
fitted; not the theta of the specs), `parameters` (`GPParameters`), the standardised kernel inputs `Z` and target
`r` of the training samples, the inducing inputs `Zm` (rows of `Z`), their `inducing`
indices, the factors for prediction, the optimiser's `converged`, `iterations` and
`gradient_norm` at the best start, the bound reached from each start (`start_bounds`,
-Inf where none was finite) and the `best_start`, and the rho criterion `rho_criterion` (`nothing` for M1, M2).
"""
struct GPFit{P <: GPParameters, F <: SparseFactors}
    kind::Symbol
    jitter::Float64
    inputs::Vector{String}
    standardisation::GPStandardisation{Float64}
    params::Vector{Float64}
    parameters::P
    Z::Matrix{Float64}
    r::Vector{Float64}
    Zm::Matrix{Float64}
    inducing::Vector{Int}
    factors::F
    converged::Bool
    iterations::Int
    gradient_norm::Float64
    start_bounds::Vector{Float64}
    best_start::Int
    rho_criterion::Union{Nothing, NamedTuple}
end

"""
    standardised(s::GPStandardisation, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}}) -> Tuple

`X` and `f` in standardised units: inputs by their own statistics, `f` by the output's.
"""
function standardised(s::GPStandardisation, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}})
    Xstd = (X .- permutedims(s.x_mean)) ./ permutedims(s.x_std)
    fstd = f === nothing ? nothing : (f .- s.y_mean) ./ s.y_std
    return Xstd, fstd
end

"""
    rho_determination(kind::Symbol, params::AbstractVector{<:Real}, X::AbstractMatrix{<:Real}, f::AbstractVector{<:Real}, y::AbstractVector{<:Real}, Xm::AbstractMatrix{<:Real}, settings::NamedTuple) -> NamedTuple

The rho criterion of plan question 13 (amended 2026-12-21, the eigenvector rule) at the
fitted `params`: H is the Hessian of F_V over all parameters, from `gp_objective_hessian`
(the Jacobian of the analytical gradient, symmetrised; plan Sec. 11.11), with -H =
sum_i lambda_i v_i v_i^T. A direction is flat if |lambda_i| <= `settings.flat_tolerance`
max |lambda|. Returns `rho_in_flat` (the largest |v_rho| over flat directions),
`not_maximum` (some lambda_i < -flat_tolerance max |lambda|), `se_rho` =
sqrt(sum over non-flat i of v_rho,i^2 / lambda_i) (`NaN` if not a maximum) and
`poorly_determined` (rho_in_flat > `settings.flat_share`, or not a maximum, or se_rho >
`settings.rho_threshold`).
"""
function rho_determination(
        kind::Symbol, params::AbstractVector{<:Real}, X::AbstractMatrix{<:Real}, f::AbstractVector{<:Real},
        y::AbstractVector{<:Real}, Xm::AbstractMatrix{<:Real}, settings::NamedTuple,
    )
    H = gp_objective_hessian(kind, params, X, f, y, Xm; settings.jitter)
    return rho_decision(-H, length(params) - 1, settings)
end

"""
    gp_objective_hessian(kind::Symbol, params::AbstractVector{<:Real}, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}}, y::AbstractVector{<:Real}, Xm::AbstractMatrix{<:Real}; jitter::Real = 0) -> Matrix

The Hessian H of F_V (`gp_objective`) with respect to `params`: the ForwardDiff Jacobian,
chunk 1 (one dual-number pass per parameter), of the analytical gradient of
`gp_objective_gradient`, symmetrised as (H + H^T) / 2 (the two triangles differ by
rounding). Ref: [titsias2009, Eq. (9)]
"""
function gp_objective_hessian(
        kind::Symbol, params::AbstractVector{<:Real}, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}},
        y::AbstractVector{<:Real}, Xm::AbstractMatrix{<:Real}; jitter::Real = 0,
    )
    # The Jacobian of the gradient, not ForwardDiff.hessian of F_V: nested duals there grow
    # every n x m intermediate about 80-fold, too much memory at the headline size (plan Sec. 11.11).
    gradient = t -> gp_objective_gradient(kind, t, X, f, y, Xm; jitter).gradient
    H = ForwardDiff.jacobian(gradient, params, rho_hessian_config(gradient, params))
    return (H .+ permutedims(H)) ./ 2
end

"""
    rho_hessian_config(gradient::Any, params::AbstractVector{<:Real}) -> ForwardDiff.JacobianConfig

The ForwardDiff Jacobian configuration of `gp_objective_hessian`: chunk 1, one dual-number
pass per parameter, so that each pass holds only one derivative direction (plan Sec. 11.11).
"""
function rho_hessian_config(gradient::Any, params::AbstractVector{<:Real})
    return ForwardDiff.JacobianConfig(gradient, params, ForwardDiff.Chunk{1}())
end

"""
    rho_decision(negH::AbstractMatrix{<:Real}, r::Integer, settings::NamedTuple) -> NamedTuple

The eigenvector rule of plan question 13 (amended 2026-12-21) on -H, `r` the index of rho:
see `rho_determination`.
"""
function rho_decision(negH::AbstractMatrix{<:Real}, r::Integer, settings::NamedTuple)
    E = eigen(Symmetric(negH))
    scale = maximum(abs, E.values)
    flat = abs.(E.values) .<= settings.flat_tolerance * scale
    rho_in_flat = maximum(abs.(E.vectors[r, flat]); init = 0.0)
    not_maximum = any(E.values .< -settings.flat_tolerance * scale)
    se_rho = not_maximum ? NaN : sqrt(sum(E.vectors[r, i]^2 / E.values[i] for i in eachindex(E.values) if !flat[i]; init = 0.0))
    poorly_determined = rho_in_flat > settings.flat_share || not_maximum || se_rho > settings.rho_threshold
    return (; rho_in_flat, not_maximum, se_rho, poorly_determined)
end

"""
    fit_gp(kind::Symbol, inputs::AbstractVector{<:AbstractString}, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}}, y::AbstractVector{<:Real}, inducing::AbstractVector{<:Integer}, settings::NamedTuple, rng::StableRNG; start::Union{Nothing, AbstractVector{<:Real}} = nothing, progress::IO = devnull, optimise::Function = Optim.optimize) -> GPFit

Fit model `kind` to inputs `X` (columns named `inputs`), physics predictions `f` (M2-M4)
and outputs `y`, inducing inputs the training rows `inducing` (fixed, D026), by
maximising F_V (titsias2009 Eq. (9)) over the hyperparameters, noise variance and, for
M3, M4, rho and beta_2, with Optim's L-BFGS from `settings.restarts` starts and the
analytical gradient of `gp_objective_gradient` (titsias2009 M2, perdikaris2017 M1 as resolved; D029), keeping the
start with the highest bound. The first start is `start` if given (unconstrained
parameters in standardised units, layout of `gp_parameter_count`; the learning curves
start from the nominal fit's, plan Sec. 7; a fit config's `[fit] start_from` from an
earlier fit's, `gp_start_params`, plan Sec. 11.17), otherwise `settings.initial` (see
`gp_initial_params`); the others are drawn from `rng` around the first. All starts are
drawn before any runs; in a process with more than one Julia thread the starts of each pass
run on parallel threads (`Threads.@spawn`), otherwise one after another, with the same fit
either way at the same BLAS thread count (plan Sec. 11.18, PS1, with BLAS on one thread, as
the launcher runs every fit). All starts of a pass hold their working arrays at once, so
peak memory grows with the number of starts. If a start throws, every start of the pass
finishes and the first failed start's exception is raised. `settings`: `initial`,
`restarts`, `start_spread`, `g_abstol`, `iterations`, `rho_threshold`,
`flat_tolerance`, `flat_share` (plan question 13), `jitter` (relative jitter on K_mm,
D025). For M3, M4 the rho criterion is evaluated at the best start; if rho is poorly
determined the model is refitted from the same starts with rho fixed at 1 (recorded in
`rho_criterion.fixed`).
Each start, in both passes, ends at the better of its own start and Optim's returned point
(`gp_better_point`, plan Sec. 11.17 NS9): Optim 2.3.2 returns its last iterate and allows
steps that raise -F_V, so a kept start is reported as not converged, with Optim's
iteration count and a recorded bound equal to that start's iteration-0 log line.
`optimise` is for tests only (plan Sec. 11.17, NS9b): a function with the call shape
`Optim.optimize(objective, gradient!, start, Optim.LBFGS(), options)` returning an Optim
result; the default `Optim.optimize` is the fit described here. With more than one thread it
is called from several tasks at once, so a stand-in must guard any state it shares.

`progress` receives a progress log (plan Sec. 11.15): the header line
`progress,pass,start,iteration,bound,gradient_norm,elapsed_s`, then after the start of each
L-BFGS run and after each of its iterations (Optim's callback) one line with the pass (1,
or 2 for the refit with rho fixed), the start, the iteration (from 0 at each start), the
bound F_V, the largest absolute component of its gradient over the free parameters and
the seconds since `fit_gp` began, each line written whole and flushed; when starts run on
parallel threads, the lines of different starts interleave. Only accepted iterations are logged,
so a run that ends on a failed line search or a rejected non-finite step logs one
iteration fewer than the recorded `iterations`. The callback never stops the
optimiser, so the log does not change the fit; with the default `devnull` no callback is
passed and nothing is written.
"""
function fit_gp(
        kind::Symbol, inputs::AbstractVector{<:AbstractString}, X::AbstractMatrix{<:Real},
        f::Union{Nothing, AbstractVector{<:Real}}, y::AbstractVector{<:Real}, inducing::AbstractVector{<:Integer},
        settings::NamedTuple, rng::StableRNG; start::Union{Nothing, AbstractVector{<:Real}} = nothing, progress::IO = devnull,
        optimise::Function = Optim.optimize,
    )
    started = time_ns()
    length(inputs) == size(X, 2) || throw(ArgumentError("$(length(inputs)) input names for $(size(X, 2)) columns"))
    allunique(inducing) && all(i -> 1 <= i <= size(X, 1), inducing) ||
        throw(ArgumentError("inducing indices must be distinct rows of the training set"))
    start === nothing || length(start) == gp_parameter_count(kind, size(X, 2)) ||
        throw(ArgumentError("start has $(length(start)) parameters; model $kind with $(size(X, 2)) inputs has $(gp_parameter_count(kind, size(X, 2)))"))
    settings.restarts >= 1 || throw(ArgumentError("restarts = $(settings.restarts); at least 1 is needed"))
    s = gp_standardisation(X, y)
    Xstd, fstd = standardised(s, X, f)
    ystd = (y .- s.y_mean) ./ s.y_std
    Z = gp_design(kind, Xstd, fstd)
    Zm = Z[inducing, :]
    params0 = start === nothing ? gp_initial_params(kind, size(X, 2), settings.initial) : collect(Float64, start)
    # The first start is the given start or the configured initial values; the others add uniform offsets
    # in (-start_spread, start_spread) to every unconstrained parameter.
    starts = [k == 1 ? copy(params0) : params0 .+ settings.start_spread .* (2 .* rand(rng, length(params0)) .- 1) for k in 1:settings.restarts]
    logging = progress !== devnull
    logging && (println(progress, "progress,pass,start,iteration,bound,gradient_norm,elapsed_s"); flush(progress))
    # Starts may run on parallel threads (best_of): each line is written whole under this lock.
    progress_lock = ReentrantLock()
    run_fit = function (free::AbstractVector{Bool}, start::AbstractVector{<:Real}, pass::Integer, k::Integer)
        # Optim calls the callback after its initial state (iteration 0) and after each
        # accepted iteration; state.f_x is the minimised -F_V, state.g_x its gradient.
        iteration = Ref(-1)
        log_line = function (state)
            iteration[] += 1
            line = string("progress,", pass, ",", k, ",", iteration[], ",", -state.f_x, ",", maximum(abs, state.g_x), ",", (time_ns() - started) / 1.0e9)
            lock(progress_lock) do
                println(progress, line)
                flush(progress)
            end
            return false
        end
        options = Optim.Options(; g_abstol = settings.g_abstol, iterations = settings.iterations, callback = logging ? log_line : nothing)
        # A copy: convert(Vector{Float64}, start) returns start itself, and writing into it
        # overwrote the start of every Float64 evaluation (found by NS9b, 2026-12-31).
        full = t -> (u = collect(eltype(t), start); u[free] = t; u)
        objective = t -> -gp_objective(kind, full(t), Xstd, fstd, ystd, Zm; settings.jitter)
        # A trial step of the line search can make K_mm numerically singular even with the
        # jitter of D025; such a point is reported as +Inf, so the Hager-Zhang line search
        # shortens the step (LineSearches 7.8.2, hagerzhang.jl). The bound is unchanged
        # where it is evaluated.
        guarded = t -> try
            objective(t)
        catch err
            err isa PosDefException || rethrow()
            convert(eltype(t), Inf)
        end
        # Analytical gradient (docs/derivations/gp-bound-gradient.md), about 30 times
        # cheaper than ForwardDiff at the launch's size; test GS16 checks it against
        # ForwardDiff.
        gradient! = (g, t) -> try
            g .= -gp_objective_gradient(kind, full(t), Xstd, fstd, ystd, Zm; settings.jitter).gradient[free]
        catch err
            err isa PosDefException || rethrow()
            fill!(g, NaN)
        end
        result = optimise(guarded, gradient!, start[free], Optim.LBFGS(), options)
        # Optim 2.3.2 allows steps that raise -F_V (Options allow_f_increases = true) and returns
        # its last iterate, so the result can end below the start; the start is then kept
        # (PSE GP plan Sec. 11.17, NS9; D029).
        chosen = gp_better_point(start[free], guarded(start[free]), Optim.minimizer(result), guarded(Optim.minimizer(result)))
        x, value = chosen.point, chosen.value
        isfinite(value) || return (; params = full(x), converged = false, iterations = Optim.iterations(result), gradient_norm = NaN, bound = -Inf)
        g = gp_objective_gradient(kind, full(x), Xstd, fstd, ystd, Zm; settings.jitter).gradient[free]
        return (; params = full(x), converged = Optim.converged(result) && !chosen.kept_start, iterations = Optim.iterations(result), gradient_norm = maximum(abs, g), bound = -value)
    end
    best_of = function (free::AbstractVector{Bool}, candidates::AbstractVector, pass::Integer)
        runs = if Threads.nthreads() == 1
            [run_fit(free, start, pass, k) for (k, start) in enumerate(candidates)]
        else
            # The starts are independent and drawn before any runs, so running them at the same
            # time gives the same fit (PSE GP plan Sec. 11.18, PS1).
            tasks = [Threads.@spawn run_fit(free, start, pass, k) for (k, start) in enumerate(candidates)]
            # Every start finishes before a failure is raised, so none is left running; the first
            # failed start's exception is then raised, in start order as in the sequential loop.
            for task in tasks
                try
                    wait(task)
                catch
                end
            end
            map(tasks) do task
                try
                    fetch(task)
                catch err
                    err isa TaskFailedException ? throw(err.task.exception) : rethrow()
                end
            end
        end
        bounds = [r.bound for r in runs]
        k = argmax(bounds)
        isfinite(bounds[k]) || throw(ArgumentError("no start of model $kind reached a finite bound"))
        return (; runs[k]..., bounds, best = k)
    end
    free = trues(length(params0))
    fit = best_of(free, starts, 1)
    criterion = nothing
    if gp_uses_physics_mean(kind)
        c = rho_determination(kind, fit.params, Xstd, fstd, ystd, Zm, settings)
        fixed = c.poorly_determined
        if fixed
            free[end - 1] = false
            fit = best_of(free, [(u = copy(st); u[end - 1] = 1.0; u) for st in starts], 2)
        end
        criterion = (; c..., fixed)
    end
    return restore_gp_fit(
        kind, inputs, s, fit.params, settings.jitter, X, f, y, inducing;
        fit.converged, fit.iterations, fit.gradient_norm, start_bounds = fit.bounds, best_start = fit.best, rho_criterion = criterion,
    )
end

"""
    gp_better_point(start::AbstractVector{<:Real}, start_value::Real, point::AbstractVector{<:Real}, value::Real) -> NamedTuple

Of an optimiser's `start` and its returned `point`, with minimised objective values
`start_value` and `value` (-F_V, dimensionless), the one with the lower finite value:
`point` unless it is higher than `start_value` or not finite while `start_value` is.
Returns `point`, `value` and `kept_start` (true when the start is kept). Optim 2.3.2
returns its last iterate and by default allows steps that raise the objective
(`allow_f_increases = true`), so without this a fit could end below its start (PSE GP plan
Sec. 11.17, NS9; D029).
"""
function gp_better_point(start::AbstractVector{<:Real}, start_value::Real, point::AbstractVector{<:Real}, value::Real)
    keep = isfinite(start_value) && (!isfinite(value) || value > start_value)
    return keep ? (; point = collect(start), value = start_value, kept_start = true) : (; point = collect(point), value, kept_start = false)
end

"""
    restore_gp_fit(kind::Symbol, inputs::AbstractVector{<:AbstractString}, s::GPStandardisation, params::AbstractVector{<:Real}, jitter::Real, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}}, y::AbstractVector{<:Real}, inducing::AbstractVector{<:Integer}; converged::Bool, iterations::Integer, gradient_norm::Real, start_bounds::AbstractVector{<:Real}, best_start::Integer, rho_criterion::Union{Nothing, NamedTuple}) -> GPFit

The fit of model `kind` with fitted unconstrained `params` (standardised units; layout
of `gp_parameter_count`), standardisation `s` and `jitter` (dimensionless, relative to
the kernel variance, D025) on training inputs `X` (columns `inputs`, each in its own SI
unit), physics predictions `f` (M2-M4) and outputs `y` (both in the output's unit),
inducing rows `inducing` (distinct rows of `X`): the standardised kernel inputs, the
target (y, or for M3, M4 the residual y - (rho f + beta_2)) and the factors for
prediction, without optimising. Assumes `s` is `gp_standardisation(X, y)` of the same
`X` and `y`, as `fit_gp` gives it and as the run directory of a fit records it. The
keywords are the optimiser's record, kept as given. `fit_gp` ends with it;
`experiments/gp_evaluate.jl` restores a fit from its run directory with it.
Ref: [titsias2009, Eqs. (6), (10); U1]
"""
function restore_gp_fit(
        kind::Symbol, inputs::AbstractVector{<:AbstractString}, s::GPStandardisation, params::AbstractVector{<:Real}, jitter::Real,
        X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}}, y::AbstractVector{<:Real}, inducing::AbstractVector{<:Integer};
        converged::Bool, iterations::Integer, gradient_norm::Real, start_bounds::AbstractVector{<:Real}, best_start::Integer,
        rho_criterion::Union{Nothing, NamedTuple},
    )
    length(inputs) == size(X, 2) || throw(ArgumentError("$(length(inputs)) input names for $(size(X, 2)) columns"))
    allunique(inducing) && all(i -> 1 <= i <= size(X, 1), inducing) ||
        throw(ArgumentError("inducing indices must be distinct rows of the training set"))
    Xstd, fstd = standardised(s, X, f)
    ystd = (y .- s.y_mean) ./ s.y_std
    Z = gp_design(kind, Xstd, fstd)
    Zm = Z[inducing, :]
    p = gp_unpack(kind, params, size(X, 2))
    r = collect(Float64, gp_target(kind, ystd, fstd, p))
    F = sparse_factors(p.kernel, p.sigma2, Z, r, Zm; jitter)
    return GPFit(
        kind, Float64(jitter), String.(inputs), s, collect(Float64, params), p, Z, r, Zm, collect(Int, inducing), F,
        converged, Int(iterations), Float64(gradient_norm), collect(Float64, start_bounds), Int(best_start), rho_criterion,
    )
end

"""
    predict_gp(fit::GPFit, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}}) -> NamedTuple

The predictive `mean` and noisy-output standard deviation `sd` of the fitted model at the
rows of `X` (columns as `fit.inputs`, physics predictions `f` for M2-M4), in the output's
units: mean = y_mean + y_std (rho f_s + beta_2 + m^q), variance = y_std^2 (k^q +
sigma^2). Ref: [titsias2009, Eqs. (6), (10); U1, U2]
"""
function predict_gp(fit::GPFit, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}})
    size(X, 2) == length(fit.inputs) || throw(ArgumentError("$(size(X, 2)) columns for inputs $(fit.inputs)"))
    s, p = fit.standardisation, fit.parameters
    Xstd, fstd = standardised(s, X, f)
    Zstd = gp_design(fit.kind, Xstd, fstd)
    q = sparse_predict(fit.factors, p.kernel, p.sigma2, fit.Zm, Zstd)
    physics = gp_uses_physics_mean(fit.kind) ? p.rho .* fstd .+ p.beta_2 : zero.(q.mean)
    return (; mean = s.y_mean .+ s.y_std .* (physics .+ q.mean), sd = s.y_std .* sqrt.(q.var))
end
