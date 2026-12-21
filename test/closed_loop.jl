# Tests CL6 and CL16-CL19 of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W27): the
# closed-loop script experiments/closed_loop.jl, its config reader and its smoke run, on
# the N = 10 plant and N = 5 controller of experiments/configs/closed_loop_smoke.toml.
# Runs write only under temporary results roots (RESULTS_ROOT).
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))

if !@isdefined(CL_RUNS)
    const CL_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "closed_loop.jl")
    const CL_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "closed_loop_smoke.toml")
    # Outputs that record time or the machine: left out of the byte comparison of CL19.
    const CL_TIMED_OUTPUTS = ("provenance.toml", "timing.csv", "decision_timing.csv", "load_timing.toml", "controller_css_timing.csv")
    const CL_OUTPUTS = (
        "cycles.csv", "decisions.csv", "candidates.csv", "estimates.csv", "decision_timing.csv", "timing.csv",
        "states_index.csv", "states_0001.bin", "mismatch.toml", "load_timing.toml", "controller_start.bin",
        "controller_css.csv", "config.toml", "provenance.toml",
    )
    const CL_RUNS = Dict{String, Any}()
end

"""
    cl_config(change::Function) -> String

A copy of the smoke config changed by `change(parsed)` (julia_threads set to this
session's), in a new temporary directory under the same file name.
"""
function cl_config(change::Function)
    parsed = TOML.parsefile(CL_SMOKE)
    parsed["execution"]["julia_threads"] = Threads.nthreads()
    change(parsed)
    path = joinpath(mktempdir(), basename(CL_SMOKE))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    cl_main(config::AbstractString, root::AbstractString) -> String

The script's `main(config)` in the shared sandbox with `RESULTS_ROOT` set to `root`.
"""
function cl_main(config::AbstractString, root::AbstractString)
    return withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(shared_sandbox(CL_SCRIPT), :main), config)
    end
end

"""
    cl_smoke_runs() -> NamedTuple

The smoke config run twice, in two results roots, with the repository's files before and
after: `(; first, second, before, after)`. Run on the first call.
"""
function cl_smoke_runs()
    if !haskey(CL_RUNS, "smoke")
        config = cl_config((parsed::AbstractDict) -> nothing)
        repository = pkgdir(CO2CaptureAdsorptionModels)
        before = smoke_repository_files(repository)
        first_run = cl_main(config, mktempdir())
        second_run = cl_main(config, mktempdir())
        CL_RUNS["smoke"] = (; first = first_run, second = second_run, before, after = smoke_repository_files(repository))
    end
    return CL_RUNS["smoke"]
end

"""
    cl_rows(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path`, by column name (no field holds a comma outside quotes
in the columns read here).
"""
function cl_rows(path::AbstractString)
    lines = filter(!isempty, readlines(path))
    header = split(first(lines), ',')
    return [Dict(zip(header, split(line, ','))) for line in lines[2:end]]
end

"""
    cl_identical(a::Any, b::Any) -> Bool

Whether `a` and `b` have the same type and the same value bit for bit, field by field.
"""
function cl_identical(a::Any, b::Any)
    typeof(a) === typeof(b) || return false
    a isa AbstractArray && return size(a) == size(b) && all(k -> cl_identical(a[k], b[k]), eachindex(a))
    a isa Tuple && return all(k -> cl_identical(a[k], b[k]), eachindex(a))
    a isa AbstractDict && return keys(a) == keys(b) && all(k -> cl_identical(a[k], b[k]), keys(a))
    fieldcount(typeof(a)) == 0 && return a === b
    return all(name -> cl_identical(getfield(a, name), getfield(b, name)), fieldnames(typeof(a)))
end

"""
    cl_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws; an empty string if it throws nothing.
"""
function cl_refusal(f::Function)
    try
        f()
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

@testset "CL6: state access is granted only to FullState [closed-loop plan Sec. 2.2]" begin
    sandbox = shared_sandbox(CL_SCRIPT)
    check = (estimator::Symbol, access::Bool) -> call_sandbox(sandbox, :check_state_access, estimator, access)
    @test occursin("granted only to the full_state estimator, got estimator no_correction", cl_refusal(() -> check(:no_correction, true)))
    @test check(:no_correction, false) === false
    @test check(:full_state, true) === true
end

@testset "CL18: the config reader refuses unknown keys in every table and fine < t_solve, before any run directory [closed-loop plan Sec. 2.4; as TD11]" begin
    cases = (
        ("an unknown top-level table", (parsed::AbstractDict) -> parsed["bogus"] = Dict{String, Any}("a" => 1), "bogus"),
        ("[estimator] extra entry", (parsed::AbstractDict) -> parsed["estimator"]["extra"] = 1, "extra"),
        ("[rung] extra entry", (parsed::AbstractDict) -> parsed["rung"]["extra"] = 1, "extra"),
        ("[controller] extra entry", (parsed::AbstractDict) -> parsed["controller"]["extra"] = 1, "extra"),
        ("[controller.numerics] extra entry", (parsed::AbstractDict) -> parsed["controller"]["numerics"]["extra"] = 1, "controller.numerics"),
        ("[controller.css] extra entry", (parsed::AbstractDict) -> parsed["controller"]["css"]["extra"] = 1, "controller.css"),
        ("[controller.search] extra entry", (parsed::AbstractDict) -> parsed["controller"]["search"]["extra"] = 1, "controller.search"),
        ("[timing] extra entry (a plant table)", (parsed::AbstractDict) -> parsed["timing"]["extra"] = 1, "extra"),
        ("[excitation] present", (parsed::AbstractDict) -> parsed["excitation"] = Dict{String, Any}("policy" => "nominal"), "excitation"),
        ("fine below t_solve", (parsed::AbstractDict) -> parsed["timing"]["fine"] = 2.0, "fine"),
        ("an unknown estimator", (parsed::AbstractDict) -> parsed["estimator"]["kind"] = "ukf", "ukf"),
        ("full_state before the mapping exists", (parsed::AbstractDict) -> parsed["estimator"]["kind"] = "full_state", "full_state"),
        ("an unknown rung", (parsed::AbstractDict) -> parsed["rung"]["kind"] = "stochastic", "stochastic"),
        ("an unknown poll direction", (parsed::AbstractDict) -> parsed["controller"]["search"]["direction_type"] = "SIDEWAYS", "direction_type"),
    )
    for (name, change, expected) in cases
        @testset "$name" begin
            root = mktempdir()
            message = cl_refusal(() -> cl_main(cl_config(change), root))
            @test occursin(expected, message)
            @test isempty(readdir(root))
        end
    end
end

@testset "The single rung decides once, at tau = 0 [closed-loop plan Sec. 2.4, rung table; decision of 2026-12-18]" begin
    sandbox = shared_sandbox(CL_SCRIPT)
    config = TOML.parsefile(cl_config((parsed::AbstractDict) -> parsed["rung"]["kind"] = "single"))
    settings = call_sandbox(sandbox, :closed_loop_settings, config)
    @test settings.timing.points === :single && settings.timing.start == 0
    @test config["timing"]["start"] != 0
end

@testset "The chosen candidate's row when NOMAD evaluated the chosen decision more than once [closed-loop plan Sec. 2.4; r7 failure of 2026-12-19]" begin
    sandbox = shared_sandbox(CL_SCRIPT)
    row = (block::Int, t_ads::Float64, Pu::Float64) -> CandidateRow{Float64}(block, t_ads, 47600.0, true, Pu, 0.89, -0.004, 0.887, "")
    failed = CandidateRow{Float64}(2, 112.69, 47600.0, false, NaN, NaN, NaN, NaN, "IncompleteSegment")
    decision = CycleDecision{Float64}(112.69, 47600.0)
    search = (rows::Vector) -> SearchResult{Float64}(decision, false, nothing, rows, 0, 1, 0)
    # As r7's cycle 1, point 7: one decision in blocks 1 and 3, the same prediction.
    duplicated = search([row(1, 112.69, 0.8995), failed, row(2, 112.29, 0.9001), row(3, 112.69, 0.8995)])
    @test call_sandbox(sandbox, :chosen_candidate, duplicated) === duplicated.rows[1]
    single = search([row(1, 112.29, 0.9), row(2, 112.69, 0.8995)])
    @test call_sandbox(sandbox, :chosen_candidate, single) === single.rows[2]
    @test call_sandbox(sandbox, :chosen_candidate, SearchResult{Float64}(nothing, false, nothing, [row(1, 112.69, 0.8995)], 0, 1, 0)) === nothing
    @test_throws "differ" call_sandbox(sandbox, :chosen_candidate, search([row(1, 112.69, 0.8995), row(3, 112.69, 0.8996)]))
    @test_throws "no successful candidate row" call_sandbox(sandbox, :chosen_candidate, search([failed, row(1, 112.29, 0.9)]))
end

@testset "CL16: the fixed nominal rung through the harness equals run_cycle with NominalPolicy, two cycles [closed-loop plan Sec. 2.4; determinism]" begin
    sandbox = shared_sandbox(CL_SCRIPT)
    config = TOML.parsefile(cl_config((parsed::AbstractDict) -> parsed["rung"]["kind"] = "nominal"))
    settings = call_sandbox(sandbox, :closed_loop_settings, config)
    training = settings.training
    training_module = sandbox_global(sandbox, :TRAINING)
    harness_model = call_sandbox(training_module, :training_model, training)
    direct_model = call_sandbox(training_module, :training_model, training)
    trajectory = constant_feed(nominal_feed(training.p))
    state_h = state_d = initial_plant_state(harness_model)
    position_h = position_d = CyclePosition(1, :press, 0.0)
    t_run = 0.0
    for k in 1:2
        state_h, position_h, _, record_h = Base.invokelatest(
            sandbox_global(sandbox, :harness_cycle), settings, harness_model, state_h, position_h, NominalPolicy(), nothing;
            feed = trajectory, t_run,
        )
        state_d, position_d, _, record_d = run_cycle(
            direct_model, state_d, position_d, NominalPolicy(), nothing;
            timing = no_decision_timing(; min_gap = training.timing.min_gap), feed = trajectory, t_run,
            measurements = training.measurements, recording = training.recording, state_access = false,
        )
        @test cl_identical(record_h, record_d)
        @test cl_identical(state_h, state_d)
        t_run = record_d.t_run_end
    end
end

@testset "CL17: NoCorrection starts from the controller model's own Newton steady state, as a direct Newton route gives it [closed-loop plan Sec. 2.2, question 4 (a); D010]" begin
    (; first) = cl_smoke_runs()
    sandbox = shared_sandbox(CL_SCRIPT)
    config_path = joinpath(first, "config.toml")
    settings = call_sandbox(sandbox, :closed_loop_settings, TOML.parsefile(config_path))
    (; ncells, max_dt, first_dt) = settings.controller_numerics
    css = settings.controller_css
    # The direct route, in a scratch run of its own.
    scratch = start_run("closed_loop_cl17", config_path; root = mktempdir())
    process = cycle_process(settings.p_controller; ncells, max_dt, first_dt, css.keep_step_pattern)
    route = Base.invokelatest(
        sandbox_global(sandbox_global(sandbox, :TRAINING), :newton_route), scratch, process, settings.p_controller,
        (; ncells, css.nonlinear_tolerance, css.css),
    )
    @test route.result.converged
    controller = Base.invokelatest(sandbox_global(sandbox, :controller_model), settings)
    expected = get_state(controller, route.result.state0)
    used = read_state(joinpath(first, "controller_start.bin"), 1, ncells)
    @test length(used.bed.P) == 5
    @test all(name -> isequal(getfield(used.bed, name), getfield(expected.bed, name)), fieldnames(typeof(used.bed)))
    steady = filter(row -> row["phase"] == "steady", cl_rows(joinpath(first, "controller_css.csv")))
    @test only(steady)["converged"] == "true"
end

@testset "CL19: the smoke run of re-planning with NoCorrection writes every output, causal throughout, repository unchanged, byte-identical in a second root [closed-loop plan Sec. 2.4; experiment rules]" begin
    (; first, second, before, after) = cl_smoke_runs()
    @test before == after
    for file in CL_OUTPUTS
        @test isfile(joinpath(first, file))
    end
    cycles = cl_rows(joinpath(first, "cycles.csv"))
    @test [row["cycle"] for row in cycles] == ["1", "2"]
    @test [row["warmup"] for row in cycles] == ["true", "false"]
    decisions = cl_rows(joinpath(first, "decisions.csv"))
    @test !isempty(decisions) && all(row -> row["causal"] == "true", decisions)
    @test all(c -> any(row -> row["cycle"] == c, decisions), ("1", "2"))
    @test length(cl_rows(joinpath(first, "decision_timing.csv"))) == length(decisions)
    @test length(cl_rows(joinpath(first, "estimates.csv"))) == length(decisions) + 2
    @test sum(row -> parse(Int, row["candidates"]), decisions) == length(readlines(joinpath(first, "candidates.csv"))) - 1
    @test length(cl_rows(joinpath(first, "timing.csv"))) == 2
    # Two cycles per state file: one file, indexing every decision point and both cycle ends.
    @test !isfile(joinpath(first, "states_0002.bin"))
    @test length(cl_rows(joinpath(first, "states_index.csv"))) == length(decisions) + 2
    @test all(row -> row["file"] == "states_0001.bin", cl_rows(joinpath(first, "states_index.csv")))
    for file in readdir(first)
        file in CL_TIMED_OUTPUTS && continue
        @test read(joinpath(first, file)) == read(joinpath(second, file))
    end
    @test sort(readdir(first)) == sort(readdir(second))
end
