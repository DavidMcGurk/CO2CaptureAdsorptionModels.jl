# Tests UF43, UF44 and UF45 of docs/plans/mpc-ukf-filter.md, Sec. 4 (the D033 tolerance
# check, PR 1 of the UKF gate; test list approved by the user on 2026-12-28): the script
# experiments/d033_check.jl, its verdict on hand cases (UF43), the tolerances it applies to
# every controller model and pool (UF44), and its smoke run (UF45) on the UKF smoke config
# from the start of a closed-loop smoke run copied into a temporary results root
# (test/ukf_noise_helpers.jl). Nothing in the repository changes.
#
# Interfaces these tests fix, in the sandbox of d033_check.jl:
# - `d033_compare(reference, candidate) -> (; shift, sd, change, var)` for `(; mean, var)`
#   of two tolerances' predicted points (diagonal variances): shift = |mean - mean_ref|,
#   sd = sqrt(var_ref), change = |var - var_ref|, var = var_ref;
# - `d033_verdict(comparison, limit) -> (; pass, worst_shift, worst_change)`: pass when every
#   shift <= limit * sd and every change <= limit * var (`<=`, decision 5); the worst
#   variable of each by its ratio;
# - `d033_settings(config, root, repository)`, refusing tolerances not strictly decreasing
#   and a first tolerance other than the closed-loop config's `[controller.numerics]
#   nonlinear_tolerance`; `d033_setup(settings, tolerance) -> (; model, pool, sigma,
#   position, segments)`;
# - `d033_judgement(moments, tolerances, limit) -> (; converged, reference, evaluated,
#   verdict, per_tolerance, label)`: the reference the tightest converged tolerance; with
#   none tighter than the gate's own, not evaluated (no verdict, never a pass);
# - `main(config_path)` writes d033.toml (`tolerances`, `converged`, `reference_tolerance`,
#   `label`, `evaluated`, and `pass` with the worst variables only when evaluated, …) and
#   d033_moments.csv.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: solver_options
using Test
using TOML

@isdefined(un_sandbox) || include("ukf_noise_helpers.jl")

"""
    d033_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws, or "" if it throws none.
"""
function d033_refusal(f::Function)
    try
        f()
    catch caught
        caught isa ArgumentError || rethrow()
        return sprint(showerror, caught)
    end
    return ""
end

@testset "UF43: the D033 verdict on hand cases, ratios exact in binary: mean shift against 1 % of the reference SD, variance change against 1 % of the reference variance, both signs, the worst variable decides [filter plan UF43; decision 5 of 27 Dec]" begin
    verdict = (reference::NamedTuple, candidate::NamedTuple) -> d033_call(:d033_verdict, d033_call(:d033_compare, reference, candidate), 0.01)
    # SD 100: a shift of 1 is 1 %, exactly (0.01 * 100 rounds to 1.0).
    reference = (; mean = [0.0], var = [10000.0])
    @test verdict(reference, (; mean = [1.0], var = [10000.0])).pass
    @test !verdict(reference, (; mean = [1.0 + 2.0^-20], var = [10000.0])).pass
    @test verdict(reference, (; mean = [-1.0], var = [10000.0])).pass
    @test !verdict(reference, (; mean = [-1.0 - 2.0^-20], var = [10000.0])).pass
    # Variance 100: a change of 1 is 1 %.
    reference = (; mean = [0.0], var = [100.0])
    @test verdict(reference, (; mean = [0.0], var = [101.0])).pass
    @test !verdict(reference, (; mean = [0.0], var = [101.0 + 2.0^-16])).pass
    @test verdict(reference, (; mean = [0.0], var = [99.0])).pass
    @test !verdict(reference, (; mean = [0.0], var = [99.0 - 2.0^-16])).pass
    # Many variables: the worst one decides and is named.
    reference = (; mean = [0.0, 0.0, 0.0], var = [10000.0, 100.0, 100.0])
    candidate = (; mean = [1.0, 0.05, 0.0], var = [10000.0, 100.5, 101.0 + 2.0^-16])
    v = verdict(reference, candidate)
    @test !v.pass
    @test v.worst_change == 3
    @test v.worst_shift == 1
    @test verdict(reference, (; mean = [1.0, 0.05, 0.0], var = [10000.0, 100.5, 101.0])).pass
end

@testset "UF44: the D033 check's tolerances are applied: each controller model and its pool at the configured nonlinear_tolerance, in model.numerics and solver_options; refused unless strictly decreasing from the closed-loop config's own; the sigma points bitwise the same at every tolerance [filter plan UF44; decision 5; Jutul models.jl:834-836, multimodel/model.jl:1188-1195; Mocca simulator.jl:14-50, device.jl:424-430]" begin
    root = un_smoke_root(; d033 = true)
    parsed = TOML.parsefile(UN_D033_SMOKE)
    settings = d033_call(:d033_settings, parsed, root, UN_ROOT)
    sigma = Matrix{Float64}[]
    for tolerance in parsed["tolerances"]
        s = d033_call(:d033_setup, settings, tolerance)
        try
            @test s.model.numerics.nonlinear_tolerance == tolerance
            @test solver_options(s.model).nonlinear_tolerance == tolerance
            @test !isempty(s.pool.models)
            @test all(m -> m.numerics.nonlinear_tolerance == tolerance && solver_options(m).nonlinear_tolerance == tolerance, s.pool.models)
            push!(sigma, s.sigma)
        finally
            close(s.pool)
        end
    end
    @test length(sigma) == 3 && sigma[1] == sigma[2] == sigma[3]

    closed_loop = TOML.parsefile(joinpath(UN_ROOT, parsed["closed_loop_config"]))
    gate_tolerance = closed_loop["controller"]["numerics"]["nonlinear_tolerance"]
    for (what, tolerances) in (
            ("equal", [gate_tolerance, gate_tolerance / 10, gate_tolerance / 10]),
            ("increasing", [gate_tolerance, gate_tolerance / 100, gate_tolerance / 10]),
            ("another first value", [2 * gate_tolerance, gate_tolerance / 10, gate_tolerance / 100]),
        )
        changed = deepcopy(parsed)
        changed["tolerances"] = tolerances
        message = d033_refusal(() -> d033_call(:d033_settings, changed, root, UN_ROOT))
        @test occursin("tolerances", message) || occursin("nonlinear_tolerance", message)
    end
end

@testset "UF45: the D033 check's smoke run writes its verdict deterministically, judged against the tightest converged tolerance, repository unchanged; a run compared with itself gives a shift and a variance change of exactly 0 [filter plan UF45; experiment rules; determinism]" begin
    repository = UN_ROOT
    before = smoke_repository_files(repository)
    config = un_smoke_config(identity; source = UN_D033_SMOKE)
    first_run = un_main(UN_D033_SCRIPT, config, un_smoke_root(; d033 = true))
    second_run = un_main(UN_D033_SCRIPT, config, un_smoke_root(; d033 = true))
    @test smoke_repository_files(repository) == before
    for file in UN_D033_OUTPUTS
        @test isfile(joinpath(first_run, file))
    end
    for file in readdir(first_run)
        file in UN_TIMED_OUTPUTS && continue
        @test read(joinpath(first_run, file)) == read(joinpath(second_run, file))
    end
    verdict = TOML.parsefile(joinpath(first_run, "d033.toml"))
    tolerances = TOML.parsefile(UN_D033_SMOKE)["tolerances"]
    @test verdict["tolerances"] == tolerances
    converged = verdict["converged"]
    @test length(converged) == 3 && converged[1]
    reference = findlast(identity, converged)
    tightest = tolerances[reference]
    @test verdict["reference_tolerance"] == tightest
    @test occursin(string(tightest), verdict["label"])
    all(converged) || @test occursin("stalled", verdict["label"])
    @test verdict["evaluated"] == (reference > 1)
    if reference > 1
        # The verdict recomputed from d033_moments.csv (shortest exact form): the gate's
        # tolerance (the first) against the tightest converged one, by the rule of decision 5.
        rows = un_rows(joinpath(first_run, "d033_moments.csv"))
        at = (t::Real) -> filter(r -> parse(Float64, r["tolerance"]) == t, rows)
        gate, ref = at(tolerances[1]), at(tightest)
        @test [r["variable"] for r in gate] == [r["variable"] for r in ref]
        mean = (rs::AbstractVector) -> [parse(Float64, r["mean"]) for r in rs]
        var = (rs::AbstractVector) -> [parse(Float64, r["variance"]) for r in rs]
        limit = verdict["relative_limit"]
        shift, change = abs.(mean(gate) .- mean(ref)), abs.(var(gate) .- var(ref))
        @test verdict["pass"] == (all(shift .<= limit .* sqrt.(var(ref))) && all(change .<= limit .* var(ref)))
        ratio = (a::Real, b::Real) -> iszero(b) ? (iszero(a) ? 0.0 : Inf) : a / b
        shift_ratios, change_ratios = ratio.(shift, sqrt.(var(ref))), ratio.(change, var(ref))
        @test verdict["worst_shift_ratio"] == maximum(shift_ratios)
        @test verdict["worst_change_ratio"] == maximum(change_ratios)
        @test verdict["worst_shift_variable"] == gate[argmax(shift_ratios)]["variable"]
        @test verdict["worst_change_variable"] == gate[argmax(change_ratios)]["variable"]
    else
        @test !haskey(verdict, "pass")
    end

    moments = (; mean = [1.0, -2.5, 300.0], var = [3.0, 0.25, 4.0])
    zero = d033_call(:d033_compare, moments, moments)
    @test all(iszero, zero.shift)
    @test all(iszero, zero.change)

    @testset "the judgement on fabricated moments: against the tightest converged tolerance; not evaluated, never a pass, when none tighter than the gate's converged" begin
        tolerances = [1.0e-6, 1.0e-7, 1.0e-8]
        moment = (mean::AbstractVector, var::AbstractVector) -> (; converged = true, mean, var, failure = "")
        stalled = (; converged = false, mean = Float64[], var = Float64[], failure = "stalled")
        # SD 100 throughout: the gate's mean differs from 1e-7's by 2 (beyond 1 % of the SD)
        # and from 1e-8's by 0.5 (within it), so the reference decides the verdict.
        gate = moment([0.0], [10000.0])
        middle = moment([2.0], [10000.0])
        tight = moment([0.5], [10000.0])
        j = d033_call(:d033_judgement, [gate, middle, tight], tolerances, 0.01)
        @test j.reference == 3 && j.evaluated && j.verdict.pass
        @test occursin("1.0e-8", j.label)
        j = d033_call(:d033_judgement, [gate, middle, stalled], tolerances, 0.01)
        @test j.reference == 2 && j.evaluated && !j.verdict.pass
        @test occursin("1.0e-7", j.label) && occursin("stalled", j.label)
        @test j.per_tolerance[3] === nothing
        j = d033_call(:d033_judgement, [gate, stalled, stalled], tolerances, 0.01)
        @test j.reference == 1 && !j.evaluated && j.verdict === nothing
        @test occursin("not evaluated", j.label)
        @test_throws ErrorException d033_call(:d033_judgement, [stalled, middle, tight], tolerances, 0.01)
    end
end
