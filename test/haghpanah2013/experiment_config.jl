# Test S3 of docs/plans/haghpanah2013-reproduction-a2-tests.md: the [case] table of an
# experiment config selects the base case or a Table 6 row. experiments/common is
# included into a fresh module; nothing is simulated, and the only file written is PF17's
# synthetic batch record under mktempdir(). PF3 and PF17 come from
# docs/plans/haghpanah2013-reproduction-a2b-performance.md (W7, W12; decision 2).
#
# Interfaces these tests fix, where the plan names none: experiments/css_cost_probe.jl
# defines `probe_settings(config)`, the checks of its `[discretisation]`, and
# experiments/throughput_report.jl `x1_run_settings(config)`, those of its `[[x1_runs]]`.
# experiments/common defines
# `execution_settings(config) -> (; julia_threads, blas_threads)`, which reads and checks
# `[execution]`, and `apply_execution(config)`, which also refuses a `julia_threads`
# other than `Threads.nthreads()` and sets the BLAS thread count.
using LinearAlgebra: BLAS
using TOML

@isdefined(call_sandbox) || include("../sandbox.jl")
@isdefined(TEST_GIT_ENV) || include("../runs.jl")

"""
    config_sandbox() -> Module

A fresh module with `experiments/common/haghpanah2013.jl` included.
"""
function config_sandbox()
    sandbox = Module(gensym(:config))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "common", "haghpanah2013.jl"))
    return sandbox
end

"""
    case_config(parameter_set::AbstractString, entries::Pair...) -> Dict{String, Any}

A parsed config with `[case]` naming the spec and `parameter_set`, plus `entries`, and an
empty `[departures]` table.
"""
function case_config(parameter_set::AbstractString, entries::Pair...)
    case = Dict{String, Any}("spec" => "haghpanah2013", "parameter_set" => parameter_set, entries...)
    return Dict{String, Any}("case" => case, "departures" => Dict{String, Any}())
end

@testset "S3: [case] selects the base case or a Table 6 row, with an empty departures list [experiments rule; decision 9; haghpanah2013, Table 6 (8.6)]" begin
    sandbox = config_sandbox()
    parameters(config::AbstractDict) = call_sandbox(sandbox, :case_parameters, config)
    departures(config::AbstractDict) = call_sandbox(sandbox, :config_departures, config)

    @test parameters(case_config("base")) == haghpanah2013_parameters()

    table6 = case_config("table6", "P_L" => 2000.0)
    p = parameters(table6)
    @test p == haghpanah2013_parameters(table6_operating(2000.0))
    _, recorded = apply_departures(p, departures(table6))
    @test isempty(recorded)

    refused = (
        "table6 without P_L" => (case_config("table6"), "P_L"),
        "base with P_L" => (case_config("base", "P_L" => 2000.0), "P_L"),
        "unknown set" => (case_config("table7"), "table7"),
        "unknown key" => (case_config("base", "p_L" => 2000.0), "p_L"),
    )
    @testset "$label" for (label, (config, named)) in refused
        err = try
            parameters(config)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin(named, err === nothing ? "" : sprint(showerror, err))
    end
end

"""
    execution_config(entries::Pair...) -> Dict{String, Any}

A parsed config with a `seed` and an `[execution]` table holding `entries`.
"""
function execution_config(entries::Pair...)
    return Dict{String, Any}("seed" => 1, "execution" => Dict{String, Any}(entries...))
end

"""
    thrown_argument_message(f::Function) -> Union{Nothing, String}

The `showerror` text of the `ArgumentError` that `f()` throws, or `nothing` if it
returns. Any other exception is rethrown.
"""
function thrown_argument_message(f::Function)
    try
        f()
    catch caught
        caught isa ArgumentError || rethrow()
        return sprint(showerror, caught)
    end
    return nothing
end

@testset "PF3: [execution] is required, positive and matched to the running process; BLAS threads are set from it [A2b W7; decision 2; julia-code rule]" begin
    sandbox = config_sandbox()
    settings(config::AbstractDict) = call_sandbox(sandbox, :execution_settings, config)
    apply(config::AbstractDict) = call_sandbox(sandbox, :apply_execution, config)
    n = Threads.nthreads()

    @test settings(execution_config("julia_threads" => n, "blas_threads" => 3)) == (; julia_threads = n, blas_threads = 3)
    refused = (
        "no [execution]" => (Dict{String, Any}("seed" => 1), ["execution"]),
        "no julia_threads" => (execution_config("blas_threads" => 1), ["julia_threads"]),
        "no blas_threads" => (execution_config("julia_threads" => n), ["blas_threads"]),
        "julia_threads 0" => (execution_config("julia_threads" => 0, "blas_threads" => 1), ["julia_threads", "0"]),
        "blas_threads -1" => (execution_config("julia_threads" => n, "blas_threads" => -1), ["blas_threads", "-1"]),
        "blas_threads 1.5" => (execution_config("julia_threads" => n, "blas_threads" => 1.5), ["blas_threads", "1.5"]),
    )
    @testset "$case" for (case, (config, named)) in refused
        message = thrown_argument_message(() -> settings(config))
        @test message !== nothing && all(name -> occursin(name, message), named)
    end

    blas_before = BLAS.get_num_threads()
    # A thread count other than the running process's is refused, naming both, and the
    # BLAS count is left alone.
    other = blas_before == 1 ? 2 : 1
    message = thrown_argument_message(() -> apply(execution_config("julia_threads" => n + 1, "blas_threads" => other)))
    @test message !== nothing && occursin(string(n + 1), message) && occursin(string(n), message)
    @test BLAS.get_num_threads() == blas_before
    try
        apply(execution_config("julia_threads" => n, "blas_threads" => other))
        @test BLAS.get_num_threads() == other
    finally
        BLAS.set_num_threads(blas_before)
    end
end

@testset "PF17: benchmark, batch and existing configs pass their own script's config checks, no simulation [A2b W12, W4, W5, W7; as S3]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    configs_directory = joinpath(root, "experiments", "configs")
    benchmark = joinpath(configs_directory, "benchmark")
    @test isdir(benchmark) && any(endswith(".toml"), readdir(benchmark))
    sandbox = config_sandbox()
    call = (name, args...) -> call_sandbox(sandbox, name, args...)
    launcher = Module(gensym(:launch))
    launcher_loaded = try
        Base.include(launcher, joinpath(root, "experiments", "launch.jl"))
        true
    catch caught
        caught isa SystemError || rethrow()
        false
    end
    @test launcher_loaded
    # The X2d configs are checked by their script's x2d_settings: their [case] and
    # [numerics] are not those of the simulation scripts.
    x2d = Module(gensym(:x2d))
    Base.include(x2d, joinpath(root, "experiments", "x2d_productivity_basis.jl"))
    # The X2b configs likewise, by their script's x2b_settings: their [case] holds a
    # reference_file, which case_parameters refuses. A missing script fails the x2b
    # configs only, not the others.
    x2b = Module(gensym(:x2b))
    x2b_loaded = try
        Base.include(x2b, joinpath(root, "experiments", "x2b_exit_velocity.jl"))
        true
    catch caught
        caught isa SystemError || rethrow()
        false
    end
    @test x2b_loaded
    # The X2c configs likewise, by their script's x2c_settings: their [case] holds a
    # reference_file and they have no [numerics]. A missing script fails the x2c configs
    # only, not the others.
    x2c = Module(gensym(:x2c))
    x2c_loaded = try
        Base.include(x2c, joinpath(root, "experiments", "x2c_front_time.jl"))
        true
    catch caught
        caught isa SystemError || rethrow()
        false
    end
    @test x2c_loaded
    # The profile, cost-probe and report configs are checked by their own scripts'
    # checks: profile_cases (which builds the processes and simulates nothing),
    # probe_settings, and report_settings with x1_run_settings.
    script_sandbox = (script::AbstractString) -> begin
        sandbox = Module(gensym(Symbol(script)))
        Base.include(sandbox, joinpath(root, "experiments", script * ".jl"))
        sandbox
    end
    profile, probe, report = script_sandbox.(("profile", "css_cost_probe", "throughput_report"))
    in_script = (sandbox::Module, name::Symbol, args...) -> call_sandbox(sandbox, name, args...)
    x2d_configs = String[]
    x2b_configs = String[]
    x2c_configs = String[]
    files = String[]
    for (path, _, names) in walkdir(configs_directory)
        append!(files, joinpath.(path, filter(endswith(".toml"), names)))
    end
    @testset "$(relpath(file, root))" for file in sort!(files)
        config = TOML.parsefile(file)
        if haskey(config, "phases")
            # batch_plan runs git on each member path: in the isolated git environment of
            # test/runs.jl, as in PF15, so that variables a git hook sets do not redirect it.
            @test launcher_loaded && !isempty(withenv(() -> call_sandbox(launcher, :batch_plan, config, root), TEST_GIT_ENV...))
            continue
        end
        @test CO2CaptureAdsorptionModels.config_seed(config) isa Int
        @test call(:execution_settings, config) isa NamedTuple
        if startswith(basename(file), "x2d_productivity_basis")
            push!(x2d_configs, relpath(file, root))
            @test call_sandbox(x2d, :x2d_settings, config, root) isa NamedTuple
            continue
        end
        if startswith(basename(file), "x2b_exit_velocity")
            push!(x2b_configs, relpath(file, root))
            @test x2b_loaded && call_sandbox(x2b, :x2b_settings, config, root) isa NamedTuple
            continue
        end
        if startswith(basename(file), "x2c_front_time")
            push!(x2c_configs, relpath(file, root))
            @test x2c_loaded && call_sandbox(x2c, :x2c_settings, config, root) isa NamedTuple
            continue
        end
        haskey(config, "case") && @test call(:case_parameters, config) isa Haghpanah2013Parameters
        haskey(config, "departures") && @test call(:config_departures, config) isa AbstractVector
        # Each config is read by one script, known by the tables it holds, and checked by
        # that script's checks below.
        readers = String[]
        haskey(config, "numerics") && push!(readers, "cycle or breakthrough")
        (haskey(config, "cycle") || haskey(config, "breakthrough")) && push!(readers, "profile")
        haskey(config, "discretisation") && push!(readers, "css_cost_probe")
        haskey(config, "report") && push!(readers, "throughput_report")
        @test length(readers) == 1
        if "profile" in readers
            p, _ = call(:apply_departures, call(:case_parameters, config), call(:config_departures, config))
            @test !isempty(in_script(profile, :profile_cases, config, p))
        end
        "css_cost_probe" in readers && @test in_script(probe, :probe_settings, config) isa NamedTuple
        if "throughput_report" in readers
            @test !isempty(in_script(report, :x1_run_settings, config))
            # As committed, the report config lacks the batch run IDs and memory_fraction,
            # and is refused for that (its header says so); with a synthetic batch and a
            # fraction filled in, the rest of [report] passes the script's checks.
            refused = try
                in_script(report, :report_settings, config, mktempdir(), root)
                nothing
            catch caught
                caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
            end
            @test refused !== nothing && occursin("batches", refused)
            batches_root = mktempdir()
            mkpath(joinpath(batches_root, "batch_1"))
            write(joinpath(batches_root, "batch_1", "batch.toml"), "")
            filled = deepcopy(config)
            merge!(
                filled["report"], Dict{String, Any}(
                    "batches" => ["batch_1"], "memory_batches" => ["batch_1"], "slowdown_batches" => ["batch_1"],
                    "memory_fraction" => 0.5,
                ),
            )
            @test in_script(report, :report_settings, filled, batches_root, root) isa NamedTuple
        end
        if haskey(config, "numerics")
            numerics = config["numerics"]
            @test call(:solver_settings, numerics) isa NamedTuple
            # A cycle config keeps profiles every profile_every cycles (W4); a breakthrough
            # config runs in chunks of chunk_duration (W5).
            haskey(numerics, "cycles") && @test call(:positive_integer, call(:config_table, config, "outputs"), "profile_every") >= 1
            haskey(numerics, "duration") && @test call(:positive_real, numerics, "chunk_duration", "s") > 0
        end
    end
    @test x2d_configs == joinpath.("experiments", "configs", ["x2d_productivity_basis.toml", "x2d_productivity_basis_smoke.toml"])
    @test x2b_configs == joinpath.(
        "experiments", "configs", ["x2b_exit_velocity.toml", "x2b_exit_velocity_rp_halved.toml", "x2b_exit_velocity_smoke.toml"],
    )
    @test x2c_configs == joinpath.("experiments", "configs", ["x2c_front_time.toml", "x2c_front_time_smoke.toml"])
end
