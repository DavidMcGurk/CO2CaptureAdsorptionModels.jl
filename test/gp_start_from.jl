# Test list 17 of docs/plans/pse-gaussian-processes.md (Sec. 11.17): a fit started from an
# earlier fit. On fit_gp: the nested start M1 -> M3 and M2 -> M4 with rho = 0, beta_2 = 0
# (NS1, NS2) and the continuation (NS3), on the data of GS12 and the fits of FP1-FP3; on
# experiments/gp_fit.jl's smoke run with a fixture launch: the same through `[fit]
# start_from` (NS1-NS3), the refusals before any run directory (NS4), the record (NS5) and
# the fit without start_from (NS6). NS7 (the configs) is in
# test/haghpanah2013/experiment_config.jl; NS8 (each test fails on wrong code) is shown by
# runs against altered code, not by a test set. Nothing in the repository changes; the
# smoke runs write under mktempdir(). NS9b checks that fit_gp applies the keep-start rule
# of NS9 with a stand-in optimiser.
#
# Interfaces these tests fix (plan Sec. 11.17, Change): `gp_start_sources(kind)`, the kinds
# a fit of `kind` may start from; `gp_start_params(source, kind, params, d)`, the first
# start of a `kind` fit from a `source` fit's unconstrained parameters; fit.toml's
# `start_from` (the source run as the config names it) and `start_heuristic`, written only
# with `[fit] start_from`.
using CO2CaptureAdsorptionModels
using LinearAlgebra
using StableRNGs: StableRNG
using Test
using TOML

@isdefined(gp_point_row) || include("gp_helpers.jl")
@isdefined(gp_settings) || include("gp_sparse_helpers.jl")
@isdefined(gm_fixture) || include("gp_experiment_helpers.jl")

# The 1e-9 relative tolerance of NS1-NS3 (plan Sec. 11.17): the bound at the same point
# evaluated by the same code twice, so only rounding separates the two.
const NS_RTOL = 1.0e-9

# Inputs of every smoke fit here: the smoke config's four and the state summaries, so that
# a no-correction fit (NS4) has inputs that differ from the full-state ones.
const NS_INPUTS = ["t_ads_s", "P_I_Pa", "tau_s", "y_feed", "N_bed_CO2_mol", "T_mean_K", "T_w_mean_K"]

# GF1's list of a fit run's files.
const NS_RUN_FILES = sort(["provenance.toml", "config.toml", "fit.toml", "samples.csv", "inducing.csv", "scores.csv", "summary.toml"])

"""
    ns_first_row(log::NamedTuple) -> NamedTuple

The progress row (`fp_progress`) of pass 1, start 1, iteration 0.
"""
ns_first_row(log::NamedTuple) = only(r for r in log.rows if (r.pass, r.start, r.iteration) == (1, 1, 0))

"""
    ns_final(bounds::AbstractVector) -> Float64

The highest finite bound of a list of start bounds (numbers or the string "-Inf").
"""
ns_final(bounds::AbstractVector) = maximum(b isa Real ? Float64(b) : -Inf for b in bounds)

"""
    ns_recorded(dir::AbstractString) -> Float64

The bound a gp_fit run recorded in its fit.toml: that of its best start.
"""
function ns_recorded(dir::AbstractString)
    record = TOML.parsefile(joinpath(dir, "fit.toml"))
    return Float64(record["start_bounds"][record["best_start"]])
end

"""
    ns_at_or_above(a::Real, b::Real) -> Bool

Whether `a` >= `b` within `NS_RTOL` relative (fit_gp keeps a start whose optimiser ends
lower, `gp_better_point`, so a fit ends at or above its start up to the bound's rounding).
"""
ns_at_or_above(a::Real, b::Real) = a >= b - NS_RTOL * abs(b)

"""
    ns_fit(parent::AbstractString, name::AbstractString, fixture::NamedTuple; kind::AbstractString = "M1", start_from::Union{Nothing, AbstractString} = nothing, change::Function = identity) -> NamedTuple

The gp_fit smoke run `name` under `parent` on the fixture launch of `ns_fixture` with model
`kind`, its physics table, `NS_INPUTS`, `[fit] start_from` if given, then `change(config)`;
returns its run directory `dir` and its progress log `log` (`fp_progress` of its standard
output).
"""
function ns_fit(
        parent::AbstractString, name::AbstractString, fixture::NamedTuple; kind::AbstractString = "M1",
        start_from::Union{Nothing, AbstractString} = nothing, change::Function = identity,
    )
    edit = function (c::AbstractDict)
        c["model"]["kind"] = kind
        c["model"]["inputs"] = NS_INPUTS
        c["inputs"]["physics"] = fixture.physics
        start_from === nothing || (c["fit"]["start_from"] = start_from)
        return change(c)
    end
    folder = mkpath(joinpath(parent, name))
    out = joinpath(folder, "stdout.txt")
    dir = open(io -> redirect_stdout(() -> gm_smoke("gp_fit.jl", "fit_smoke.toml", folder; fixture = _ -> fixture.launch, change = edit), io), out, "w")
    return (; dir, log = fp_progress(read(out, String)))
end

"""
    ns_refusal(parent::AbstractString, name::AbstractString, fixture::NamedTuple; kind::AbstractString = "M3", start_from::AbstractString, change::Function = identity) -> NamedTuple

The message of the error a gp_fit smoke run as `ns_fit` raises (`message`), and whether
its results root is empty afterwards (`empty`: no run directory was made).
"""
function ns_refusal(
        parent::AbstractString, name::AbstractString, fixture::NamedTuple; kind::AbstractString = "M3",
        start_from::AbstractString, change::Function = identity,
    )
    folder = joinpath(parent, name)
    message = nc_message(() -> ns_fit(parent, name, fixture; kind, start_from, change))
    return (; message, empty = readdir(joinpath(folder, "results")) == String[])
end

const NS_FIXTURE = Dict{Symbol, Any}()

"""
    ns_fixture() -> NamedTuple

Built once per process (kept in `NS_FIXTURE`) under a temporary directory: the fixture
launch (`gm_fixture`), its stub physics as one predictions.csv (`pb_physics`), its
no-correction W19 table (`nc_w19_csv`), and gp_fit smoke runs from scratch of M1, M2 and M3
(`m1`, `m2`, `m3`; `ns_fit`).
"""
function ns_fixture()
    return get!(NS_FIXTURE, :fixture) do
        parent = mktempdir()
        launch = gm_fixture(mkpath(joinpath(parent, "launch")))
        physics = pb_physics(mkpath(joinpath(parent, "physics")), launch).csv
        nc = nc_w19_csv(joinpath(parent, "w19_no_correction.csv"), nc_rows(nc_launch_samples(launch)))
        base = (; parent, launch, physics, nc)
        sources = Dict(Symbol(lowercase(k)) => ns_fit(parent, "source_$k", base; kind = k) for k in ("M1", "M2", "M3"))
        merge(base, (; m1 = sources[:m1], m2 = sources[:m2], m3 = sources[:m3]))
    end
end

"""
    ns_reference(dir::AbstractString; start::Union{Nothing, AbstractVector{<:Real}} = nothing) -> Dict{String, Any}

The fit.toml record, without `fit_seconds`, `start_from` and `start_heuristic`, of the fit
the config of gp_fit run `dir` describes, built here without experiments/gp_fit.jl's main:
the run's seed feeds one `StableRNG`, drawn from for the thinning, the inducing rows and
`fit_gp`'s restart points in that order, the fit's first start `start` if given.
"""
function ns_reference(dir::AbstractString; start::Union{Nothing, AbstractVector{<:Real}} = nothing)
    config = TOML.parsefile(joinpath(dir, "config.toml"))
    settings = pb_call(:gp_fit_settings, config)
    runs = pb_call(:gp_launch_runs, settings.inputs, "/")
    stems = settings.model["fit_runs"] == "fitting" ? runs.fitting : union(runs.fitting, runs.validation)
    fitting = pb_call(:gp_run_samples, runs.infos, stems, runs.summaries)
    rng = run_rng(config)
    thinned = thin_samples(fitting, settings.model["samples_per_cycle"], rng)
    inducing = sort!(CO2CaptureAdsorptionModels.shuffled_indices(length(thinned), rng)[1:settings.model["inducing"]])
    table = settings.kind == :M1 ? nothing : read_physics(settings.inputs["physics"], settings.inputs["state_source"])
    inputs, output = settings.model["inputs"], settings.model["output"]
    f = pb_call(:gp_physics, thinned, table, settings.kind, output)
    fit = fit_gp(settings.kind, inputs, gp_input_matrix(thinned, inputs), f, gp_output(thinned, output), inducing, settings.fit, rng; start)
    return ns_untimed(TOML.parse(sprint(TOML.print, pb_call(:gp_fit_record, fit, settings, 0.0))))
end

"""
    ns_untimed(record::AbstractDict) -> Dict{String, Any}

`record` without `fit_seconds`, `start_from` and `start_heuristic`.
"""
ns_untimed(record::AbstractDict) = Dict{String, Any}(k => v for (k, v) in record if !(k in ("fit_seconds", "start_from", "start_heuristic")))

"""
    ns_edit_fit_toml(dir::AbstractString, change::Function) -> String

Rewrite the fit.toml of the run directory `dir` (a copy under mktempdir()) with
`change(record)` applied; returns `dir`.
"""
function ns_edit_fit_toml(dir::AbstractString, change::Function)
    path = joinpath(dir, "fit.toml")
    record = TOML.parsefile(path)
    change(record)
    open(io -> TOML.print(io, record), path, "w")
    return dir
end

@testset "NS1, NS2: fit_gp of M3 from an M1 fit and of M4 from an M2 fit (rho = 0, beta_2 = 0 appended) logs the source's bound at iteration 0 of start 1 to 1e-9 relative and ends at or above it [PSE GP plan Sec. 11.17, NS1, NS2]" begin
    @test CO2CaptureAdsorptionModels.gp_start_sources(:M1) == (:M1,)
    @test CO2CaptureAdsorptionModels.gp_start_sources(:M2) == (:M2,)
    @test CO2CaptureAdsorptionModels.gp_start_sources(:M3) == (:M3, :M1)
    @test CO2CaptureAdsorptionModels.gp_start_sources(:M4) == (:M4, :M2)
    # GS12's identifiable case (rho fitted at 1.5, residual white noise; seed and draws of GS12).
    rng12 = StableRNG(12)
    X = rand(rng12, 200, 1) .* 4
    f = sin.(2 .* vec(X))
    y = 1.5 .* f .+ 0.2 .+ 0.05 .* randn(rng12, 200)
    settings = merge(gp_settings(), (; restarts = 2))
    for (source, kind) in ((:M1, :M3), (:M2, :M4))
        fs = source == :M1 ? nothing : f
        base = fit_gp(source, ["x1"], X, fs, y, 1:20, settings, StableRNG(100))
        start = CO2CaptureAdsorptionModels.gp_start_params(source, kind, base.params, 1)
        @test start == vcat(base.params, [0.0, 0.0])
        io = IOBuffer()
        nested = fit_gp(kind, ["x1"], X, f, y, 1:20, settings, StableRNG(100); start, progress = io)
        log = fp_progress(String(take!(io)))
        recorded = base.start_bounds[base.best_start]
        @test isapprox(ns_first_row(log).bound, recorded; rtol = NS_RTOL)
        @test !nested.rho_criterion.fixed
        @test ns_at_or_above(ns_final(nested.start_bounds), recorded)
    end
end

@testset "NS3: fit_gp continued from a fit of the same kind begins at its bound (iteration 0 of start 1, 1e-9 relative) and ends at or above it: M1, and M3 whose rho was fixed (pass 2) [PSE GP plan Sec. 11.17, NS3]" begin
    cases = fp_cases()
    settings = merge(gp_settings(), (; restarts = 2))
    rng = StableRNG(15)
    X15 = rand(rng, 150, 2) .* 3
    y15 = gp_draw(rng, SEKernel(1.0, [0.5, 2.0]), 0.05, X15)
    rng12 = StableRNG(12)
    X12 = rand(rng12, 200, 1) .* 4
    y12 = 1.5 .* sin.(2 .* vec(X12)) .+ 0.2 .+ 0.05 .* randn(rng12, 200)
    @test cases.flat.fit.rho_criterion.fixed
    for (kind, X, f, y, m, source) in ((:M1, X15, nothing, y15, 15, cases.m1.fit), (:M3, X12, fill(0.7, 200), y12, 20, cases.flat.fit))
        start = CO2CaptureAdsorptionModels.gp_start_params(kind, kind, source.params, size(X, 2))
        @test start == source.params
        io = IOBuffer()
        again = fit_gp(kind, ["x$j" for j in axes(X, 2)], X, f, y, 1:m, settings, StableRNG(3); start, progress = io)
        recorded = source.start_bounds[source.best_start]
        @test isapprox(ns_first_row(fp_progress(String(take!(io)))).bound, recorded; rtol = NS_RTOL)
        @test ns_at_or_above(ns_final(again.start_bounds), recorded)
    end
end

@testset "NS9: gp_better_point keeps the optimiser's start when its returned point has a higher objective or a non-finite one while the start's is finite, and otherwise returns the point [PSE GP plan Sec. 11.17, NS9; D029]" begin
    better = CO2CaptureAdsorptionModels.gp_better_point
    start, point = [1.0, 2.0], [3.0, 4.0]
    lower = better(start, 5.0, point, 4.0)
    @test lower.point == point && lower.value == 4.0 && !lower.kept_start
    equal = better(start, 5.0, point, 5.0)
    @test equal.point == point && equal.value == 5.0 && !equal.kept_start
    higher = better(start, 5.0, point, 5.0 + 1.0e-12)
    @test higher.point == start && higher.value == 5.0 && higher.kept_start
    for bad in (Inf, NaN)
        kept = better(start, 5.0, point, bad)
        @test kept.point == start && kept.value == 5.0 && kept.kept_start
    end
    neither = better(start, Inf, point, Inf)
    @test neither.point == point && !isfinite(neither.value) && !neither.kept_start
    from_infinite = better(start, Inf, point, 4.0)
    @test from_infinite.point == point && from_infinite.value == 4.0 && !from_infinite.kept_start
    # The returned point is a copy: changing it leaves the inputs unchanged.
    higher.point[1] = 0.0
    @test start == [1.0, 2.0]
end

"""
    ns_stand_in(calls::AbstractVector) -> Function

A stand-in for `Optim.optimize` with the call shape fit_gp uses (objective, gradient!,
start, method, options) whose result ends below its start: the start shifted by the first
of +1, -1, +2, -2 in every component where the objective (-F_V) is finite and higher than
at the start. The result is genuine: Optim's L-BFGS on sum((t - point)^2) from that point,
with its gradient, which is zero there, so Optim stops at iteration 0, converged, at the
point. Each call is recorded in `calls`: the start, the objective there, the point, the
objective there, and the result's minimiser and convergence flag.
"""
function ns_stand_in(calls::AbstractVector)
    Optim = CO2CaptureAdsorptionModels.Optim
    return function (objective, gradient!, start, method, options)
        value = objective(start)
        shifted = (start .+ shift for shift in (1.0, -1.0, 2.0, -2.0))
        point = first(Iterators.filter(t -> (v = objective(t); isfinite(v) && v > value), shifted))
        result = Optim.optimize(t -> sum(abs2, t .- point), (g, t) -> (g .= 2 .* (t .- point)), point, Optim.LBFGS())
        push!(calls, (; start = copy(start), value, point, point_value = objective(point), minimizer = Optim.minimizer(result), converged = Optim.converged(result)))
        return result
    end
end

@testset "NS9b: fit_gp applies gp_better_point to every start: with a stand-in optimiser that ends below each start, every start of pass 1 (M1) and of pass 2 (M3 with rho poorly determined) ends at its start, the start bounds are the starts' own (1e-9 relative), the parameters are the best start's and the fit is not converged [PSE GP plan Sec. 11.17, NS9b; NS9]" begin
    settings = merge(gp_settings(), (; restarts = 2))
    # FP1-FP3's M1 case (GS15's data) and flat M3 case (GS12's constant-physics data).
    rng = StableRNG(15)
    X15 = rand(rng, 150, 2) .* 3
    y15 = gp_draw(rng, SEKernel(1.0, [0.5, 2.0]), 0.05, X15)
    rng12 = StableRNG(12)
    X12 = rand(rng12, 200, 1) .* 4
    y12 = 1.5 .* sin.(2 .* vec(X12)) .+ 0.2 .+ 0.05 .* randn(rng12, 200)
    for (kind, X, f, y, m, seed) in ((:M1, X15, nothing, y15, 15, 7), (:M3, X12, fill(0.7, 200), y12, 20, 100))
        calls = NamedTuple[]
        fit = fit_gp(kind, ["x$j" for j in axes(X, 2)], X, f, y, 1:m, settings, StableRNG(seed); optimise = ns_stand_in(calls))
        Xstd, fstd = CO2CaptureAdsorptionModels.standardised(fit.standardisation, X, f)
        ystd = (y .- fit.standardisation.y_mean) ./ fit.standardisation.y_std
        Zm = CO2CaptureAdsorptionModels.gp_design(kind, Xstd, fstd)[1:m, :]
        bound = p -> CO2CaptureAdsorptionModels.gp_objective(kind, p, Xstd, fstd, ystd, Zm; settings.jitter)
        starts = fp_starts(kind, size(X, 2), settings, seed)
        refit = kind == :M3
        # Pass 2 starts from the same starts with rho (second to last) fixed at 1 and not optimised.
        final = refit ? [(u = copy(st); u[end - 1] = 1.0; u) for st in starts] : starts
        free = [!(refit && j == length(starts[1]) - 1) for j in eachindex(starts[1])]
        @test [c.start for c in calls] == (refit ? vcat(starts, [u[free] for u in final]) : starts)
        # The stand-in's every point is below its start and Optim's result ends there, converged.
        @test all(c.point_value > c.value && c.minimizer == c.point && c.converged for c in calls)
        @test all(isapprox(-c.value, bound(st); rtol = NS_RTOL) for (c, st) in zip(calls, starts))
        own = bound.(final)
        @test length(fit.start_bounds) == length(own) && all(isapprox.(fit.start_bounds, own; rtol = NS_RTOL))
        @test fit.best_start == argmax(own)
        @test fit.params == final[argmax(own)]
        @test !fit.converged
        refit && @test fit.rho_criterion.fixed
    end
end

@testset "NS4: gp_start_params refuses every pairing other than the same kind, M1 to M3 and M2 to M4, with its full message [PSE GP plan Sec. 11.17, NS4]" begin
    for kind in (:M1, :M2, :M3, :M4), source in (:M1, :M2, :M3, :M4)
        allowed = source == kind || (source, kind) in ((:M1, :M3), (:M2, :M4))
        params = zeros(gp_parameter_count(source, 2))
        if allowed
            @test length(CO2CaptureAdsorptionModels.gp_start_params(source, kind, params, 2)) == gp_parameter_count(kind, 2)
        else
            sources = join(CO2CaptureAdsorptionModels.gp_start_sources(kind), " or ")
            @test nc_message(() -> CO2CaptureAdsorptionModels.gp_start_params(source, kind, params, 2)) ==
                "ArgumentError: a fit of model $kind starts from a fit of model $sources only, not $source"
        end
    end
    # A parameter vector of the wrong length for the source model and d, and an unknown kind.
    for (source, kind) in ((:M1, :M1), (:M1, :M3), (:M2, :M4), (:M3, :M3)), extra in (-1, 1)
        n = gp_parameter_count(source, 2)
        @test nc_message(() -> CO2CaptureAdsorptionModels.gp_start_params(source, kind, zeros(n + extra), 2)) ==
            "ArgumentError: model $source with 2 inputs has $n parameters, got $(n + extra)"
    end
    @test nc_message(() -> CO2CaptureAdsorptionModels.gp_start_sources(:M5)) == "ArgumentError: unknown model M5; one of (:M1, :M2, :M3, :M4)"
end

@testset "NS4: [fit] start_from is read from a gp_fit config only, as a non-empty path, and refused in the selection and learning-curve configs, each with its full message [PSE GP plan Sec. 11.17, NS4]" begin
    smoke = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "gp", "fit_smoke.toml"))
    settings = Base.invokelatest(pb_function(:gp_fit_settings), smoke)
    @test settings.start_from === nothing
    with = (value::Any) -> (c = deepcopy(smoke); c["fit"]["start_from"] = value; c)
    @test Base.invokelatest(pb_function(:gp_fit_settings), with("results/gp_fit_x")).start_from == "results/gp_fit_x"
    for extra in ("selection", "learning")
        @test nc_message(() -> Base.invokelatest(pb_function(:gp_fit_settings), with("results/gp_fit_x"); extra = (extra,))) ==
            "ArgumentError: config [fit]: start_from is read by experiments/gp_fit.jl only, not with [$extra]"
    end
    @test nc_message(() -> Base.invokelatest(pb_function(:gp_fit_settings), with(""))) ==
        "ArgumentError: config [fit]: start_from must name a fit run directory, got \"\""
    @test nc_message(() -> Base.invokelatest(pb_function(:gp_fit_settings), with(5))) ==
        "ArgumentError: config [fit]: start_from must name a fit run directory, got 5"
end

@testset "NS1, NS2: gp_fit of M3 with start_from an M1 fit logs at iteration 0 of start 1 the M1 fit's recorded bound (1e-9 relative), is the fit from that start with rho = beta_2 = 0, and ends at or above it; the same for M4 from M2 [PSE GP plan Sec. 11.17, NS1, NS2]" begin
    fixture = ns_fixture()
    mktempdir() do parent
        for (source, kind) in ((fixture.m1, "M3"), (fixture.m2, "M4"))
            run = ns_fit(parent, "$(kind)_from_source", fixture; kind, start_from = source.dir)
            recorded = ns_recorded(source.dir)
            @test isapprox(ns_first_row(run.log).bound, recorded; rtol = NS_RTOL)
            record = TOML.parsefile(joinpath(run.dir, "fit.toml"))
            # NS2 holds when the rho refit is not triggered.
            @test record["rho_criterion"]["fixed"] == false
            @test ns_at_or_above(ns_final(record["start_bounds"]), recorded)
            start = vcat(Float64.(TOML.parsefile(joinpath(source.dir, "fit.toml"))["params"]), [0.0, 0.0])
            @test ns_untimed(record) == ns_reference(run.dir; start)
        end
    end
end

@testset "NS3: gp_fit with start_from a fit of the same kind (M1, M3) begins at its recorded bound (iteration 0 of start 1, 1e-9 relative) and ends at or above it [PSE GP plan Sec. 11.17, NS3]" begin
    fixture = ns_fixture()
    mktempdir() do parent
        for (source, kind) in ((fixture.m1, "M1"), (fixture.m3, "M3"))
            run = ns_fit(parent, "$(kind)_continued", fixture; kind, start_from = source.dir)
            recorded = ns_recorded(source.dir)
            @test isapprox(ns_first_row(run.log).bound, recorded; rtol = NS_RTOL)
            @test ns_at_or_above(ns_final(TOML.parsefile(joinpath(run.dir, "fit.toml"))["start_bounds"]), recorded)
        end
    end
end

@testset "NS4: gp_fit refuses, each with its full message and before any run directory, a pairing other than same kind, M1 to M3 or M2 to M4; other samples, inducing points, inputs or their order, inducing count or seed; another output or jitter; another physics table when both fits use it under one state source; an input or output mean or standard deviation off by more than 1e-12 relative; a missing source run or a missing file in it [PSE GP plan Sec. 11.17, NS4]" begin
    fixture = ns_fixture()
    mktempdir() do parent
        m1, m3 = fixture.m1.dir, fixture.m3.dir
        what = (src::AbstractString) -> "ArgumentError: config [fit]: start_from $src"
        thinned = TOML.parsefile(joinpath(m1, "fit.toml"))["samples"]
        # A copy of the M1 source with one inducing input replaced by a sample that is not one.
        other_inducing = cp(m1, joinpath(parent, "other_inducing"))
        samples = readlines(joinpath(m1, "samples.csv"))
        inducing = readlines(joinpath(m1, "inducing.csv"))
        outside = first(s for s in samples[2:end] if !(s in inducing))
        write(joinpath(other_inducing, "inducing.csv"), join(vcat(inducing[1:(end - 1)], outside), "\n") * "\n")
        # Copies of the M1 source with y_mean, y_std, the first x_mean and the first x_std moved by 1e-11 relative.
        y_mean_off = ns_edit_fit_toml(cp(m1, joinpath(parent, "y_mean_off")), r -> (r["y_mean"] *= 1 + 1.0e-11))
        y_std_off = ns_edit_fit_toml(cp(m1, joinpath(parent, "y_std_off")), r -> (r["y_std"] *= 1 + 1.0e-11))
        x_mean_off = ns_edit_fit_toml(cp(m1, joinpath(parent, "x_mean_off")), r -> (r["x_mean"][1] *= 1 + 1.0e-11))
        x_std_off = ns_edit_fit_toml(cp(m1, joinpath(parent, "x_std_off")), r -> (r["x_std"][1] *= 1 + 1.0e-11))
        # A copy with two samples swapped in samples.csv (the order of the fitting samples).
        swapped = cp(m1, joinpath(parent, "swapped"))
        write(joinpath(swapped, "samples.csv"), join(vcat(samples[1], samples[3], samples[2], samples[4:end]), "\n") * "\n")
        no_fit = mkpath(joinpath(parent, "no_fit_toml"))
        cp(joinpath(m1, "config.toml"), joinpath(no_fit, "config.toml"))
        # Copies of the M1 source without one of the other files the source must hold.
        without = Dict(
            file => (d = cp(m1, joinpath(parent, "no_" * replace(file, "." => "_"))); rm(joinpath(d, file)); d)
                for file in ("config.toml", "samples.csv", "inducing.csv")
        )
        missing_run = joinpath(parent, "no_such_run")
        set = (table::AbstractString, key::AbstractString, value::Any) -> ((c::AbstractDict) -> (c[table][key] = value; c))
        # The source's output and jitter, and another path holding the same physics table.
        m1_record = TOML.parsefile(joinpath(m1, "fit.toml"))
        other_output = first(o for o in ("Pu", "Re", "beta") if o != m1_record["output"])
        other_jitter = 2 * m1_record["jitter"]
        other_physics = cp(fixture.physics, joinpath(parent, "other_physics.csv"))
        m2 = fixture.m2.dir
        physics_of = (src::AbstractString) -> TOML.parsefile(joinpath(src, "config.toml"))["inputs"]
        physics_message = (src::AbstractString, c_physics::AbstractString, c_root::Any) -> begin
            recorded = physics_of(src)
            "$(what(src)) used the physics table $(repr(recorded["physics"])) (physics_runs_root $(repr(get(recorded, "physics_runs_root", nothing)))), " *
                "this fit $(repr(c_physics)) (physics_runs_root $(repr(c_root))); a fit that uses the physics starts from a fit on the same table"
        end
        cases = [
            ("M2", m1, identity, "$(what(m1)) is a fit of model M1; a fit of model M2 starts from a fit of model M2 only"),
            ("M4", m1, identity, "$(what(m1)) is a fit of model M1; a fit of model M4 starts from a fit of model M4 or M2 only"),
            ("M1", m3, identity, "$(what(m3)) is a fit of model M3; a fit of model M1 starts from a fit of model M1 only"),
            (
                "M3", m1, set("model", "inputs", NS_INPUTS[[2, 1, 3, 4, 5, 6, 7]]),
                "$(what(m1)) has inputs $(repr(NS_INPUTS)), this fit $(repr(NS_INPUTS[[2, 1, 3, 4, 5, 6, 7]])); they must be the same, in the same order",
            ),
            (
                "M3", m1, set("model", "inputs", NS_INPUTS[1:6]),
                "$(what(m1)) has inputs $(repr(NS_INPUTS)), this fit $(repr(NS_INPUTS[1:6])); they must be the same, in the same order",
            ),
            ("M3", m1, set("model", "inducing", 5), "$(what(m1)) has 4 inducing inputs, this fit 5"),
            ("M3", m1, c -> (c["seed"] += 1; c), "$(what(m1)) has seed 20261221, this fit 20261222"),
            ("M3", m1, set("model", "output", other_output), "$(what(m1)) is a fit of output $(m1_record["output"]), this fit $other_output"),
            ("M3", m1, set("fit", "jitter", other_jitter), "$(what(m1)) has jitter $(m1_record["jitter"]), this fit $other_jitter"),
            (
                "M4", m2, set("inputs", "physics", other_physics),
                physics_message(m2, other_physics, get(physics_of(m2), "physics_runs_root", nothing)),
            ),
            (
                "M3", m3, set("inputs", "physics", other_physics),
                physics_message(m3, other_physics, get(physics_of(m3), "physics_runs_root", nothing)),
            ),
            (
                "M3", m1, set("model", "fit_runs", "training"),
                "$(what(m1)) was fitted on other samples than this fit (its samples.csv, $thinned samples, differs from this fit's thinned samples)",
            ),
            (
                "M3", swapped, identity,
                "$(what(swapped)) was fitted on other samples than this fit (its samples.csv, $thinned samples, differs from this fit's thinned samples)",
            ),
            ("M3", other_inducing, identity, "$(what(other_inducing)) has other inducing inputs than this fit (its inducing.csv differs from this fit's)"),
            ("M3", x_mean_off, identity, "$(what(x_mean_off)) has a standardisation differing from this fit's by more than 1.0e-12 relative (x_mean)"),
            ("M3", x_std_off, identity, "$(what(x_std_off)) has a standardisation differing from this fit's by more than 1.0e-12 relative (x_std)"),
            ("M3", y_mean_off, identity, "$(what(y_mean_off)) has a standardisation differing from this fit's by more than 1.0e-12 relative (y_mean)"),
            ("M3", y_std_off, identity, "$(what(y_std_off)) has a standardisation differing from this fit's by more than 1.0e-12 relative (y_std)"),
            ("M3", missing_run, identity, "$(what(missing_run)): no run directory $missing_run"),
            ("M3", no_fit, identity, "$(what(no_fit)): no fit.toml in $no_fit"),
            [("M3", d, identity, "$(what(d)): no $file in $d") for (file, d) in sort!(collect(without))]...,
        ]
        for (k, (kind, source, change, expected)) in enumerate(cases)
            refused = ns_refusal(parent, "refused_$k", fixture; kind, start_from = source, change)
            @test refused.message == expected
            @test refused.empty
        end
        # Within the tolerance: the standardisation moved by 1e-14 relative is accepted.
        near = ns_edit_fit_toml(cp(m1, joinpath(parent, "near")), r -> (r["y_std"] *= 1 + 1.0e-14))
        @test TOML.parsefile(joinpath(near, "fit.toml"))["y_std"] != TOML.parsefile(joinpath(m1, "fit.toml"))["y_std"]
        @test isfile(joinpath(ns_fit(parent, "near_run", fixture; kind = "M3", start_from = near).dir, "fit.toml"))
        # Across state sources (a no-correction fit from a full-state fit) the samples and
        # standardisation checks are skipped and the start is recorded as heuristic: the copy
        # with swapped samples and y_std off, refused under full state, is accepted under no correction.
        moved = ns_edit_fit_toml(cp(swapped, joinpath(parent, "moved")), r -> (r["y_std"] *= 1 + 1.0e-6))
        @test ns_refusal(parent, "moved_full_state", fixture; start_from = moved).message ==
            "$(what(moved)) was fitted on other samples than this fit (its samples.csv, $thinned samples, differs from this fit's thinned samples)"
        nc = (c::AbstractDict) -> nc_fit_config(fixture.nc; kind = "M3")(c)
        across = ns_fit(parent, "moved_no_correction", fixture; kind = "M3", start_from = moved, change = nc)
        record = TOML.parsefile(joinpath(across.dir, "fit.toml"))
        @test record["start_from"] == moved && record["start_heuristic"] == true
        # An M1 source uses no physics, so an M3 fit from it on another physics table is accepted.
        @test isfile(joinpath(ns_fit(parent, "m1_other_physics", fixture; kind = "M3", start_from = m1, change = set("inputs", "physics", other_physics)).dir, "fit.toml"))
        # Across state sources the physics table differs by design: an M3 fit under no correction continued from the full-state M3 fit is accepted.
        @test TOML.parsefile(joinpath(ns_fit(parent, "m3_no_correction", fixture; kind = "M3", start_from = m3, change = nc).dir, "fit.toml"))["start_heuristic"] == true
        # The inducing points, inputs, inducing count and seed are still checked across state sources.
        @test ns_refusal(parent, "inducing_no_correction", fixture; start_from = other_inducing, change = nc).message ==
            "$(what(other_inducing)) has other inducing inputs than this fit (its inducing.csv differs from this fit's)"
    end
end

@testset "NS5: fit.toml names the source run as the config does and whether the start is heuristic; the run directory holds exactly GF1's files [PSE GP plan Sec. 11.17, NS5; GF1, FP4]" begin
    fixture = ns_fixture()
    mktempdir() do parent
        # The source named relative to the results root (a results/ path), as the headline configs name it.
        results = dirname(fixture.m1.dir)
        @test basename(results) == "results"
        name = joinpath("results", basename(fixture.m1.dir))
        folder = mkpath(joinpath(parent, "relative"))
        config = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "gp", "fit_smoke.toml"))
        config["model"]["kind"] = "M3"
        config["model"]["inputs"] = NS_INPUTS
        config["inputs"]["physics"] = fixture.physics
        config["fit"]["start_from"] = name
        merge!(config["inputs"], fixture.launch)
        path = joinpath(folder, "fit_ns5.toml")
        open(io -> TOML.print(io, config), path, "w")
        sandbox = Module(gensym(:ns5))
        Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "gp_fit.jl"))
        main = Base.invokelatest(getglobal, sandbox, :main)
        dir = redirect_stdout(() -> Base.invokelatest(main, path; root = results), devnull)
        record = TOML.parsefile(joinpath(dir, "fit.toml"))
        @test record["start_from"] == name && record["start_heuristic"] == false
        @test sort(readdir(dir)) == NS_RUN_FILES
        # Absolute, as the other tests here name it.
        absolute = ns_fit(parent, "absolute", fixture; kind = "M3", start_from = fixture.m1.dir).dir
        @test TOML.parsefile(joinpath(absolute, "fit.toml"))["start_from"] == fixture.m1.dir
        @test TOML.parsefile(joinpath(absolute, "fit.toml"))["start_heuristic"] == false
        @test sort(readdir(absolute)) == NS_RUN_FILES
    end
end

@testset "NS6: without start_from, gp_fit's fit.toml has no start entries and is, its fit time apart, the fit of thinning, inducing rows and fit_gp from the configured start drawn in that order from the seed, entry for entry; samples.csv and inducing.csv as drawn [PSE GP plan Sec. 11.17, NS6]" begin
    fixture = ns_fixture()
    for source in (fixture.m1, fixture.m3)
        lines = filter(l -> !startswith(l, "fit_seconds = "), readlines(joinpath(source.dir, "fit.toml")))
        @test !any(l -> startswith(l, "start_from") || startswith(l, "start_heuristic"), lines)
        record = TOML.parsefile(joinpath(source.dir, "fit.toml"))
        @test ns_untimed(record) == ns_reference(source.dir)
        @test !haskey(record, "start_from") && !haskey(record, "start_heuristic")
        @test sort(readdir(source.dir)) == NS_RUN_FILES
    end
end
