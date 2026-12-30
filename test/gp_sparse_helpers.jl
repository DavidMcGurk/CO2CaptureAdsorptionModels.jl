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

# The progress output of fit_gp (test list 15 of the PSE GP plan, Sec. 11.15; FP1-FP4).
const FP_HEADER = "progress,pass,start,iteration,bound,gradient_norm,elapsed_s"

"""
    fp_progress(text::AbstractString) -> NamedTuple

The progress output in `text` (PSE GP plan Sec. 11.15): `lines`, every line beginning
with `progress,`, in order; `headers`, how many of them equal `FP_HEADER`; and `rows`, one
named tuple (`pass`, `start`, `iteration`, `bound`, `gradient_norm`, `elapsed_s`) per
other such line, in order. A line that does not have the header's seven fields raises an
error.
"""
function fp_progress(text::AbstractString)
    lines = filter(l -> startswith(l, "progress,"), split(text, '\n'))
    rows = map(filter(!=(FP_HEADER), lines)) do line
        c = split(line, ',')
        length(c) == 7 || error("progress line with $(length(c)) fields: $line")
        (;
            pass = parse(Int, c[2]), start = parse(Int, c[3]), iteration = parse(Int, c[4]),
            bound = parse(Float64, c[5]), gradient_norm = parse(Float64, c[6]), elapsed_s = parse(Float64, c[7]),
        )
    end
    return (; lines, headers = count(==(FP_HEADER), lines), rows)
end

"""
    fp_blocks(rows::AbstractVector) -> Vector{NamedTuple}

The runs of consecutive `rows` (from `fp_progress`) with the same pass and start, in order,
each as (`pass`, `start`, `rows`).
"""
function fp_blocks(rows::AbstractVector)
    blocks = NamedTuple[]
    for r in rows
        if isempty(blocks) || (blocks[end].pass, blocks[end].start) != (r.pass, r.start)
            push!(blocks, (; r.pass, r.start, rows = [r]))
        else
            push!(blocks[end].rows, r)
        end
    end
    return blocks
end

"""
    fp_starts(kind::Symbol, d::Integer, settings::NamedTuple, seed::Integer) -> Vector{Vector{Float64}}

The start vectors of a `fit_gp` call of model `kind` with `d` inputs, `settings` and
`StableRNG(seed)`, drawn as its docstring and comment state: the configured initial values,
then `settings.restarts - 1` uniform offsets in (-start_spread, start_spread) drawn in turn
from the generator. FP1 checks the reconstruction against the fit's start bounds.
"""
function fp_starts(kind::Symbol, d::Integer, settings::NamedTuple, seed::Integer)
    p0 = CO2CaptureAdsorptionModels.gp_initial_params(kind, d, settings.initial)
    rng = StableRNG(seed)
    return [k == 1 ? copy(p0) : p0 .+ settings.start_spread .* (2 .* rand(rng, length(p0)) .- 1) for k in 1:settings.restarts]
end

"""
    fp_case(kind::Symbol, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}}, y::AbstractVector{<:Real}, m::Integer, settings::NamedTuple, seed::Integer) -> NamedTuple

Model `kind` fitted to `X`, `f`, `y` with the first `m` rows as inducing inputs,
`settings` and `StableRNG(seed)`, once with `progress = IOBuffer()` (`fit`, its parsed
output `log` from `fp_progress`) and once without the keyword (`silent`); and per start
`k` of `fp_starts`, single-start fits from that start (`progress = IOBuffer()`):
`free[k]`, with the rho thresholds lifted (flat_share = 1, rho_threshold = Inf; only pass
1 runs unless -H is not negative definite), and `single[k]`, with `settings` (for M3 and
M4 whose rho is fixed: pass 1, then pass 2 from that start with rho = 1).
"""
function fp_case(kind::Symbol, X::AbstractMatrix{<:Real}, f::Union{Nothing, AbstractVector{<:Real}}, y::AbstractVector{<:Real}, m::Integer, settings::NamedTuple, seed::Integer)
    inputs = ["x$j" for j in axes(X, 2)]
    call = (s, st, io) -> fit_gp(kind, inputs, X, f, y, 1:m, s, StableRNG(seed); start = st, progress = io)
    io = IOBuffer()
    fit = call(settings, nothing, io)
    log = fp_progress(String(take!(io)))
    silent = fit_gp(kind, inputs, X, f, y, 1:m, settings, StableRNG(seed))
    one = merge(settings, (; restarts = 1))
    lifted = merge(one, (; flat_share = 1.0, rho_threshold = Inf))
    starts = fp_starts(kind, size(X, 2), settings, seed)
    free = [call(lifted, st, IOBuffer()) for st in starts]
    single = [call(one, st, IOBuffer()) for st in starts]
    return (; fit, log, silent, free, single, starts)
end

"""
    fp_cases() -> NamedTuple

The fits of FP1-FP3 (PSE GP plan Sec. 11.15), two starts each: `m1`, M1 on GS15's data
(n = 150, d = 2, m = 15); `m3`, M3 on GS12's identifiable case (rho fitted); `flat`, M3 on
GS12's constant-physics case (rho poorly determined, refitted with rho = 1). The GS12 data
are rebuilt here with GS12's seed and draws. Built once per process and kept in `FP_CASES`,
so FP1-FP3 share the fits.
"""
fp_cases() = get!(build_fp_cases, FP_CASES, :cases)

const FP_CASES = Dict{Symbol, Any}()

"""
    build_fp_cases() -> NamedTuple

The fits of `fp_cases`, built afresh.
"""
function build_fp_cases()
    settings = merge(gp_settings(), (; restarts = 2))
    rng = StableRNG(15)
    X15 = rand(rng, 150, 2) .* 3
    y15 = gp_draw(rng, SEKernel(1.0, [0.5, 2.0]), 0.05, X15)
    rng12 = StableRNG(12)
    X12 = rand(rng12, 200, 1) .* 4
    f12 = sin.(2 .* vec(X12))
    y12 = 1.5 .* f12 .+ 0.2 .+ 0.05 .* randn(rng12, 200)
    return (;
        m1 = fp_case(:M1, X15, nothing, y15, 15, settings, 7),
        m3 = fp_case(:M3, X12, f12, y12, 20, settings, 100),
        flat = fp_case(:M3, X12, fill(0.7, 200), y12, 20, settings, 100),
    )
end
