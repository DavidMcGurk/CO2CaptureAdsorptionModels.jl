# Tests NR1-NR7 of docs/plans/mpc-nominal-retune.md (Sec. 5): experiments/nominal_retune.jl,
# the official retune of the MPC nominal point. NR1-NR5 check the grid bisection and the
# config checks without Mocca; NR6 runs the script on a small grid with a target set from
# its own end-point solves; NR7 checks the config against the MPC design file. Everything
# is written under mktempdir().
using CO2CaptureAdsorptionModels
using TOML: TOML

@isdefined(call_sandbox) || include("../sandbox.jl")
# smoke_repository_files (NR6) comes from smoke.jl, which runtests.jl includes first.
@isdefined(smoke_repository_files) || include("smoke.jl")

const NR_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
const NR_CONFIG = joinpath(NR_REPOSITORY, "experiments", "configs", "nominal_retune.toml")
const NR_SMOKE = joinpath(NR_REPOSITORY, "experiments", "configs", "nominal_retune_smoke.toml")

"""
    nr_sandbox() -> Module

A fresh module with experiments/nominal_retune.jl included.
"""
function nr_sandbox()
    sandbox = Module(gensym(:nominal_retune))
    Base.include(sandbox, joinpath(NR_REPOSITORY, "experiments", "nominal_retune.jl"))
    return sandbox
end

"""
    nr_session_copy(config::AbstractDict; changes::Tuple = ()) -> String

The config `config` with `[execution] julia_threads` set to this session's thread count
and the `"table.entry" => value` `changes` applied, written under `mktempdir()`; return
its path.
"""
function nr_session_copy(config::AbstractDict; changes::Tuple = ())
    copy = deepcopy(config)
    copy["execution"]["julia_threads"] = Threads.nthreads()
    for (key, value) in changes
        table, entry = split(key, '.')
        copy[table][entry] = value
    end
    path = joinpath(mktempdir(), "nominal_retune.toml")
    open(io -> TOML.print(io, copy), path, "w")
    return path
end

const NR_SANDBOX = nr_sandbox()
nr_bisection(args::Any...) = call_sandbox(NR_SANDBOX, :grid_bisection, args...)

@testset "NR1: grid bisection returns the smallest grid point with f >= target, within 2 + ceil(log2 n) evaluations [nominal retune plan Sec. 3, 5]" begin
    t_low, t_high, Δ = 50.0, 70.93, 0.01
    n = round(Int, (t_high - t_low) / Δ)
    bound = 2 + ceil(Int, log2(n))
    for (name, f) in (("linear", t -> 0.003 * (t - 63.137)), ("tanh", t -> tanh(0.4 * (t - 58.0042))))
        t0 = name == "linear" ? 63.137 : 58.0042
        result = nr_bisection(f, t_low, t_high, Δ, 0.0)
        expected = t_low + ceil((t0 - t_low) / Δ) * Δ
        @test result.t_ads ≈ expected atol = 1.0e-9
        @test f(result.t_ads) >= 0 && f(result.t_ads - Δ) < 0
        @test any(e -> isapprox(first(e), result.t_ads; atol = 1.0e-9), result.evaluations)
        @test length(result.evaluations) <= bound
        @test result.monotone
        @test result.purity == f(result.t_ads)
    end
end

@testset "NR2: a root on the grid is returned itself; one just above a grid point gives the next [nominal retune plan Sec. 3, 5]" begin
    on = nr_bisection(t -> t - 60.0, 50.0, 70.0, 0.5, 0.0)
    @test on.t_ads ≈ 60.0 atol = 1.0e-12
    above = nr_bisection(t -> t - 60.0001, 50.0, 70.0, 0.5, 0.0)
    @test above.t_ads ≈ 60.5 atol = 1.0e-12
    # Against a target rather than zero: the same rule.
    target = nr_bisection(t -> t / 100, 50.0, 70.0, 0.5, 0.6)
    @test target.t_ads ≈ 60.0 atol = 1.0e-12
    # A decimal grid point that 50 + j·0.01 misses in binary: written as it reads.
    @test nr_bisection(t -> t - 63.21, 50.0, 70.93, 0.01, 0.0).t_ads == 63.21
end

@testset "NR3: ends without a sign change, a non-converged Newton solve and a fallback at its cap are refused, naming the time and the outcome [nominal retune plan Sec. 2, 3]" begin
    for (f, value) in ((t -> 0.95, "0.95"), (t -> 0.8, "0.8"))
        error = try
            nr_bisection(f, 50.0, 70.0, 1.0, 0.9)
            nothing
        catch e
            e
        end
        @test error isa ArgumentError
        @test occursin("50.0 s", error.msg) && occursin("70.0 s", error.msg) && occursin(value, error.msg)
    end
    check = (args...) -> call_sandbox(NR_SANDBOX, :check_outcome, args...)
    @test check(63.0, true, "none") === nothing
    @test check(63.0, true, "converged") === nothing
    for (converged, fallback, word) in ((false, "none", "converge"), (true, "cap", "cap"))
        error = try
            check(63.0, converged, fallback)
            nothing
        catch e
            e
        end
        @test error isa ArgumentError
        @test occursin("63.0 s", error.msg) && occursin(word, error.msg)
    end
end

@testset "NR4: a non-monotone purity is flagged [nominal retune plan Sec. 3 (5)]" begin
    # Rises to 0.9 at 55 s, drops back below it from 60 s, and rises again from 65 s.
    f = t -> t < 55 ? 0.85 : (t < 60 ? 0.95 : (t < 65 ? 0.8 : 0.97))
    result = nr_bisection(f, 50.0, 70.0, 1.0, 0.9)
    sorted = sort(result.evaluations; by = first)
    @test result.monotone == issorted(last.(sorted))
    # The bisection evaluates 50, 70, 60, 65, 62, 63 and 64 s: purity at 60 s lies below that at 50 s.
    @test !result.monotone
    @test all(e -> last(e) == f(first(e)), result.evaluations)
end

@testset "NR5: the config checks refuse bad retune and numerics entries before a run directory exists, naming the value and its unit [nominal retune plan Sec. 5; experiments rule]" begin
    config = TOML.parsefile(NR_CONFIG)
    settings = (c::AbstractDict) -> call_sandbox(NR_SANDBOX, :retune_settings, c)
    @test settings(config) isa NamedTuple
    bad = Pair{String, Any}[
        "retune.dt_resolution" => 0.0, "retune.dt_resolution" => -0.01, "retune.t_ads_low" => 80.0,
        "retune.t_ads_high" => 70.935, "retune.target_purity" => 1.0, "retune.target_purity" => 0.0,
    ]
    for (key, value) in bad
        copy = deepcopy(config)
        table, entry = split(key, '.')
        copy[table][entry] = value
        error = try
            settings(copy)
            nothing
        catch e
            e
        end
        @test error isa ArgumentError
        @test occursin(entry, error.msg)
        if entry != "target_purity"
            @test occursin(" s", error.msg)
        end
    end
    for (table, entry) in (("numerics", "max_dt"), ("css", "fallback_max_cycles"), ("retune", "target_purity"))
        copy = deepcopy(config)
        delete!(copy[table], entry)
        @test_throws ArgumentError settings(copy)
    end
    # A t_ads departure in the config would clash with the retune's own.
    copy = deepcopy(config)
    copy["departures"] = Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => 0.9))
    root = mktempdir()
    error = try
        withenv(() -> call_sandbox(NR_SANDBOX, :main, nr_session_copy(copy)), "RESULTS_ROOT" => root)
        nothing
    catch e
        e
    end
    @test error isa ArgumentError && occursin("operating.t_ads", error.msg)
    @test isempty(readdir(root))
end

@testset "NR6: the script on the smoke grid, with a target set from its own end-point solves (plumbing check) [nominal retune plan Sec. 5; experiments rule]" begin
    smoke = TOML.parsefile(NR_SMOKE)
    root = mktempdir()
    retune = smoke["retune"]
    # The target: midway between the purities the smoke model gives at the two ends, from
    # the script's own evaluation in a probe run under the temporary root.
    probe_path = nr_session_copy(smoke)
    settings = call_sandbox(NR_SANDBOX, :retune_settings, smoke)
    p_row = call_sandbox(NR_SANDBOX, :case_parameters, smoke)
    ends = withenv("RESULTS_ROOT" => mktempdir()) do
        probe = CO2CaptureAdsorptionModels.start_run("nominal_retune_probe", probe_path)
        [
            call_sandbox(NR_SANDBOX, :evaluate_t_ads, probe, settings, p_row, Pair[], t, k).purity
                for (k, t) in enumerate((retune["t_ads_low"], retune["t_ads_high"]))
        ]
    end
    @test ends[1] < ends[2]
    target = (ends[1] + ends[2]) / 2
    path = nr_session_copy(smoke; changes = ("retune.target_purity" => target,))
    before = smoke_repository_files(NR_REPOSITORY)
    directory = withenv(() -> call_sandbox(NR_SANDBOX, :main, path), "RESULTS_ROOT" => root)
    after = smoke_repository_files(NR_REPOSITORY)
    @test startswith(directory, root)
    @test isfile(joinpath(directory, "provenance.toml"))
    @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
    nominal = TOML.parsefile(joinpath(directory, "nominal.toml"))
    for key in (
            "t_ads_s", "t_ads_factor", "target_purity", "dt_resolution_s", "evaluation", "purity", "recovery",
            "E_T_J_per_kg", "productivity_mol_m3_s", "productivity_basis", "purity_step", "monotone", "departures",
        )
        @test haskey(nominal, key)
    end
    @test nominal["purity"] >= target
    @test nominal["productivity_basis"] == "M5 (a)"
    Δ, t_low = retune["dt_resolution"], retune["t_ads_low"]
    @test isapprox((nominal["t_ads_s"] - t_low) / Δ, round((nominal["t_ads_s"] - t_low) / Δ); atol = 1.0e-9)
    row_t_ads = table6_operating(smoke["case"]["P_L"]).t_ads
    @test nominal["t_ads_factor"] ≈ nominal["t_ads_s"] / row_t_ads rtol = 1.0e-12
    departure = only(nominal["departures"])
    @test departure["factor"] ≈ nominal["t_ads_factor"] rtol = 1.0e-12
    k = nominal["evaluation"]
    for file in ("performance.csv", "step_end_profiles.csv", "css.csv", "timing.csv", "bed_end_flows.csv")
        @test isfile(joinpath(directory, "iter$(k)_$file"))
    end
    @test first(readlines(joinpath(directory, "iter$(k)_performance.csv"))) ==
        join(["cycle"; sandbox_global(NR_SANDBOX, :PERFORMANCE_HEADER)], ',')
    @test first(readlines(joinpath(directory, "iter$(k)_css.csv"))) == join(sandbox_global(NR_SANDBOX, :CSS_HEADER), ',')
    iterates = readlines(joinpath(directory, "iterates.csv"))
    @test first(iterates) == join(sandbox_global(NR_SANDBOX, :ITERATES_HEADER), ',')
    @test length(iterates) - 1 <= 2 + ceil(Int, log2(round(Int, (retune["t_ads_high"] - t_low) / Δ)))
    # Nothing was written in the repository.
    @test before == after

    # A target outside the end purities: refused after the two end solves, with no nominal.toml.
    refused_root = mktempdir()
    refused = nr_session_copy(smoke; changes = ("retune.target_purity" => (maximum(ends) + 1) / 2,))
    @test_throws ArgumentError withenv(() -> call_sandbox(NR_SANDBOX, :main, refused), "RESULTS_ROOT" => refused_root)
    @test !any(f -> f == "nominal.toml", reduce(vcat, (files for (_, _, files) in walkdir(refused_root)); init = String[]))
end

@testset "NR7: the retune config's numerics and [css] equal the MPC design file's [nominal retune plan Sec. 2]" begin
    retune = TOML.parsefile(NR_CONFIG)
    design = TOML.parsefile(joinpath(NR_REPOSITORY, "tools", "mpc_training_design.toml"))
    n, d = retune["numerics"], design["numerics"]
    @test n["ncells"] == d["ncells"]
    @test n["max_dt"] == d["max_dt"]
    @test n["nonlinear_tolerance"] == d["nonlinear_tolerance"]
    @test n["first_dt"] ≈ d["first_dt_factor"] * d["max_dt"] rtol = 1.0e-12
    shared = intersect(keys(retune["css"]), keys(design["css"]))
    @test issubset(("method", "tol", "handover", "krylov", "coarse_cells", "max_cycles", "warm_start", "confirm_cycles", "confirm_nonlinear_tolerance"), shared)
    for key in shared
        @test retune["css"][key] == design["css"][key]
    end
    @test retune["case"]["parameter_set"] == design["case"]["parameter_set"]
    @test retune["case"]["P_L"] == design["case"]["P_L"]
    # The design file holds keep_step_pattern and the nonlinear tolerance under [css] too.
    @test n["keep_step_pattern"] == design["css"]["keep_step_pattern"]
    @test n["nonlinear_tolerance"] == design["css"]["nonlinear_tolerance"]
    # The bracket's upper end is the row's own t_ads (plan Sec. 3).
    @test retune["retune"]["t_ads_high"] == table6_operating(retune["case"]["P_L"]).t_ads
end
