# Helpers of test list 18 of docs/plans/pse-gaussian-processes.md (Sec. 11.18): fit_gp's
# starts on parallel threads. `ps_probe` runs in a child Julia process with a chosen
# thread count and writes what it saw to a TOML file; test/gp_parallel_starts.jl compares
# the files. Holds no test sets.
using CO2CaptureAdsorptionModels
using LinearAlgebra
using StableRNGs: StableRNG
using TOML

@isdefined(gp_settings) || include("gp_sparse_helpers.jl")

# The seconds a barrier stand-in waits for the other starts of its pass (PS2): far longer
# than three tasks on three threads need to arrive, so only sequential starts reach it.
const PS_BARRIER_WAIT_S = 60.0

"""
    ps_cases() -> Vector{NamedTuple}

The two fits of test list 18, each with 3 starts: FP1-FP3's M1 case (GS15's data, pass 1
only) and flat M3 case (GS12's constant-physics data, whose rho is poorly determined, so
pass 2 runs). Fields `name`, `kind`, `inputs`, `X`, `f`, `y`, `m` (the first `m` rows are
the inducing inputs), `settings`, `seed`.
"""
function ps_cases()
    settings = merge(gp_settings(), (; restarts = 3))
    rng = StableRNG(15)
    X15 = rand(rng, 150, 2) .* 3
    y15 = gp_draw(rng, SEKernel(1.0, [0.5, 2.0]), 0.05, X15)
    rng12 = StableRNG(12)
    X12 = rand(rng12, 200, 1) .* 4
    y12 = 1.5 .* sin.(2 .* vec(X12)) .+ 0.2 .+ 0.05 .* randn(rng12, 200)
    return [
        (; name = "M1", kind = :M1, inputs = ["x1", "x2"], X = X15, f = nothing, y = y15, m = 15, settings, seed = 7),
        (; name = "M3", kind = :M3, inputs = ["x1"], X = X12, f = fill(0.7, 200), y = y12, m = 20, settings, seed = 100),
    ]
end

"""
    ps_bits(x::Real) -> String
    ps_bits(x::AbstractVector{<:Real}) -> Vector{String}

The IEEE bits of a Float64 as a hexadecimal string, so that a TOML file carries the value
exactly.
"""
ps_bits(x::Real) = string(reinterpret(UInt64, Float64(x)); base = 16)
ps_bits(x::AbstractVector{<:Real}) = ps_bits.(x)

"""
    ps_record(fit::GPFit, log::AbstractString) -> Dict{String, Any}

Every fitted field of `fit` that PS1 compares, floats as `ps_bits`, and the progress log
`log` as its lines.
"""
function ps_record(fit::GPFit, log::AbstractString)
    record = Dict{String, Any}(
        "params" => ps_bits(fit.params), "start_bounds" => ps_bits(fit.start_bounds), "best_start" => fit.best_start,
        "converged" => fit.converged, "iterations" => fit.iterations, "gradient_norm" => ps_bits(fit.gradient_norm),
        "log" => String.(filter(!isempty, split(log, '\n'))),
    )
    c = fit.rho_criterion
    c === nothing || (
        record["rho_criterion"] = Dict{String, Any}(
            "rho_in_flat" => ps_bits(c.rho_in_flat), "not_maximum" => c.not_maximum, "se_rho" => ps_bits(c.se_rho),
            "poorly_determined" => c.poorly_determined, "fixed" => c.fixed,
        )
    )
    return record
end

"""
    ps_barrier_stand_in(arrived::Threads.Atomic{Int}, n::Integer, waits::AbstractVector, guard::ReentrantLock) -> Function

A stand-in for `Optim.optimize` with fit_gp's call shape that counts its arrival in
`arrived` and then waits, up to `PS_BARRIER_WAIT_S`, until all `n` starts of its pass have
arrived (pass p's group is arrivals (p - 1) n + 1 to p n). It records in `waits` (under
`guard`) whether the wait ended with the group complete, then returns a genuine Optim
result at its start: L-BFGS on sum((t - start)^2), which stops there at iteration 0.
"""
function ps_barrier_stand_in(arrived::Threads.Atomic{Int}, n::Integer, waits::AbstractVector, guard::ReentrantLock)
    Optim = CO2CaptureAdsorptionModels.Optim
    return function (objective, gradient!, start, method, options)
        v = Threads.atomic_add!(arrived, 1) + 1
        group_end = cld(v, n) * n
        t0 = time()
        while arrived[] < group_end && time() - t0 < PS_BARRIER_WAIT_S
            sleep(0.001)
        end
        lock(() -> push!(waits, arrived[] >= group_end), guard)
        point = collect(start)
        return Optim.optimize(t -> sum(abs2, t .- point), (g, t) -> (g .= 2 .* (t .- point)), point, Optim.LBFGS())
    end
end

"""
    ps_failing_stand_in(starts::AbstractVector, finished::Threads.Atomic{Int}) -> Function

A stand-in for `Optim.optimize` with fit_gp's call shape for PS6: it finds its start's index
k among `starts` (pass 1, all parameters free), sleeps 2 s if k = 3 (so that on parallel
threads start 2 has thrown while start 3 is still running), counts itself in `finished`, then throws
`ErrorException("start k")` for k > 1 and returns a genuine Optim result at its start for
k = 1 (L-BFGS on sum((t - start)^2), which stops there at iteration 0).
"""
function ps_failing_stand_in(starts::AbstractVector, finished::Threads.Atomic{Int})
    Optim = CO2CaptureAdsorptionModels.Optim
    return function (objective, gradient!, start, method, options)
        k = findfirst(==(start), starts)
        k == 3 && sleep(2.0)
        Threads.atomic_add!(finished, 1)
        k == 1 || error("start $k")
        point = collect(start)
        return Optim.optimize(t -> sum(abs2, t .- point), (g, t) -> (g .= 2 .* (t .- point)), point, Optim.LBFGS())
    end
end

"""
    ps_probe(output::AbstractString) -> Nothing

Run in a child process: each case of `ps_cases` fitted by `fit_gp` with a progress log
(PS1, PS3), then with `ps_barrier_stand_in` as the optimiser (PS2), with BLAS on one
thread; writes to `output` the Julia and BLAS thread counts and, per case, `ps_record` of
the fit and the barrier waits; and for the M1 case with `ps_failing_stand_in` (PS6), the
type and message of what fit_gp throws and how many starts had finished by then.
"""
function ps_probe(output::AbstractString)
    LinearAlgebra.BLAS.set_num_threads(1)
    record = Dict{String, Any}("julia_threads" => Threads.nthreads(), "blas_threads" => LinearAlgebra.BLAS.get_num_threads())
    for c in ps_cases()
        log = IOBuffer()
        fit = fit_gp(c.kind, c.inputs, c.X, c.f, c.y, 1:c.m, c.settings, StableRNG(c.seed); progress = log)
        arrived, waits, guard = Threads.Atomic{Int}(0), Bool[], ReentrantLock()
        barrier = fit_gp(
            c.kind, c.inputs, c.X, c.f, c.y, 1:c.m, c.settings, StableRNG(c.seed);
            optimise = ps_barrier_stand_in(arrived, c.settings.restarts, waits, guard),
        )
        record[c.name] = merge(
            ps_record(fit, String(take!(log))),
            Dict{String, Any}("barrier_waits" => waits, "barrier_fixed" => barrier.rho_criterion === nothing ? false : barrier.rho_criterion.fixed),
        )
    end
    c = first(ps_cases())
    finished = Threads.Atomic{Int}(0)
    starts = fp_starts(c.kind, size(c.X, 2), c.settings, c.seed)
    failure = try
        fit_gp(c.kind, c.inputs, c.X, c.f, c.y, 1:c.m, c.settings, StableRNG(c.seed); optimise = ps_failing_stand_in(starts, finished))
        nothing
    catch err
        err
    end
    record["failure"] = Dict{String, Any}(
        "type" => string(typeof(failure)), "message" => failure isa ErrorException ? failure.msg : "", "finished" => finished[],
    )
    open(io -> TOML.print(io, record), output, "w")
    return nothing
end

"""
    ps_child(threads::Integer, output::AbstractString) -> Dict{String, Any}

`ps_probe` in a fresh Julia process with `threads` threads (the project's environment),
returning the parsed record.
"""
function ps_child(threads::Integer, output::AbstractString)
    helpers = joinpath(@__DIR__, "gp_parallel_starts_helpers.jl")
    code = "using CO2CaptureAdsorptionModels; include($(repr(helpers))); ps_probe(ARGS[1])"
    run(`$(Base.julia_cmd()) --startup-file=no --threads=$threads --project=$(Base.active_project()) -e $code $output`)
    return TOML.parsefile(output)
end
