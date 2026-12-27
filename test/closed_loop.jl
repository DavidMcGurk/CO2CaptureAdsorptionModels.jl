# Tests CL6, CL16-CL19, CL39, CL45 and CL47 (a)-(d), (f), (g) (W35; PR C) of
# docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W27; PR B):
# the closed-loop script experiments/closed_loop.jl, its config reader and its smoke runs
# with each estimator; UF20 and UF24 of docs/plans/mpc-ukf-filter.md (the ukf estimator's
# reader and timing check, W34), on the N = 10 plant and N = 5 controller of
# experiments/configs/closed_loop_smoke.toml. Runs write only under temporary results
# roots (RESULTS_ROOT).
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: on_step_grid
using LinearAlgebra: diagm
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))
@isdefined(test_overlaps) || include(joinpath("plant", "mapping_helpers.jl"))
@isdefined(cl_config) || include("closed_loop_helpers.jl")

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
    cl_full_state_runs() -> NamedTuple

The smoke config with `[estimator] kind = "full_state"` run twice, in two results roots,
with the repository's files before and after: `(; first, second, before, after)`. Run on
the first call.
"""
function cl_full_state_runs()
    if !haskey(CL_RUNS, "full_state")
        config = cl_config((parsed::AbstractDict) -> parsed["estimator"]["kind"] = "full_state")
        repository = pkgdir(CO2CaptureAdsorptionModels)
        before = smoke_repository_files(repository)
        first_run = cl_main(config, mktempdir())
        second_run = cl_main(config, mktempdir())
        CL_RUNS["full_state"] = (; first = first_run, second = second_run, before, after = smoke_repository_files(repository))
    end
    return CL_RUNS["full_state"]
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
        ("an unknown estimator", (parsed::AbstractDict) -> parsed["estimator"]["kind"] = "kalman", "kalman"),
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
    @testset "a temperature position inside the plant grid's centres but outside the controller grid's [plan P Sec. 2.7, superseded note; D2 question 3 (a)]" begin
        parsed = TOML.parsefile(CL_SMOKE)
        L, N_plant, N_controller = 1.0, parsed["numerics"]["ncells"], parsed["controller"]["numerics"]["ncells"]
        z = 0.07
        centres = (N::Integer) -> ((1 - 1 / 2) * L / N, (N - 1 / 2) * L / N)
        # Precondition, from both grids: z lies in the gap between their outer centres.
        @test (N_plant, N_controller) == (10, 5)
        @test centres(N_plant)[1] <= z < centres(N_controller)[1]
        root = mktempdir()
        message = cl_refusal(() -> cl_main(cl_config((parsed::AbstractDict) -> parsed["measurements"]["T_positions"] = [z, 0.25, 0.5, 0.75, 0.9]), root))
        @test occursin("z = 0.07 m", message) && occursin("N = 5", message)
        @test isempty(readdir(root))
    end
    @testset "full_state is accepted, with state access" begin
        sandbox = shared_sandbox(CL_SCRIPT)
        settings = call_sandbox(sandbox, :closed_loop_settings, TOML.parsefile(cl_config((parsed::AbstractDict) -> parsed["estimator"]["kind"] = "full_state")))
        @test settings.estimator === :full_state && settings.state_access === true
    end
end

@testset "CL48 (e): the config reader refuses an unknown key in [controller.search.extra] and a wrong extra value, before any run directory [closed-loop plan Sec. 3, W36]" begin
    with_extra = (extra::AbstractDict) -> (parsed::AbstractDict) -> parsed["controller"]["search"]["extra"] = Dict{String, Any}(extra)
    cases = (
        # Not as the prefix of MEGA_SEARCH_POLL, which a list of the allowed names would contain.
        ("an unknown key in [controller.search.extra]", with_extra(Dict("MEGA_SEARCH_POL" => 1)), r"MEGA_SEARCH_POL(?!L)"),
        ("a name the wrapper sets in [controller.search.extra]", with_extra(Dict("SEED" => 3)), "SEED"),
        ("MAX_BLOCK_EVAL = 0", with_extra(Dict("MAX_BLOCK_EVAL" => 0)), "MAX_BLOCK_EVAL"),
        # The smoke config's poll directions are ORTHO N+1 QUAD: the -7 combination.
        ("TRIAL_POINT_MAX_ADD_UP with ORTHO N+1 QUAD", with_extra(Dict("TRIAL_POINT_MAX_ADD_UP" => 2)), "TRIAL_POINT_MAX_ADD_UP"),
        # `extra` is now a legal entry of [controller.search], so CL18's case no longer tests an unknown key there.
        ("an unknown key under another name in [controller.search]", (parsed::AbstractDict) -> parsed["controller"]["search"]["extras"] = 1, "controller.search"),
        ("extra not a table", (parsed::AbstractDict) -> parsed["controller"]["search"]["extra"] = 1, "controller.search.extra"),
    )
    for (name, change, expected) in cases
        @testset "$name" begin
            root = mktempdir()
            message = cl_refusal(() -> cl_main(cl_config(change), root))
            @test occursin(expected, message)
            @test isempty(readdir(root))
        end
    end
    @testset "a valid table reaches NomadSettings, sorted by name" begin
        sandbox = shared_sandbox(CL_SCRIPT)
        config = cl_config(with_extra(Dict("MEGA_SEARCH_POLL" => true, "MAX_BLOCK_EVAL" => 3)))
        settings = call_sandbox(sandbox, :closed_loop_settings, TOML.parsefile(config))
        @test settings.controller.nomad.extra == Pair{String, String}["MAX_BLOCK_EVAL" => "3", "MEGA_SEARCH_POLL" => "yes"]
        @test isempty(call_sandbox(sandbox, :closed_loop_settings, TOML.parsefile(cl_config((parsed::AbstractDict) -> nothing))).controller.nomad.extra)
    end
end

@testset "UF24: the W34 reader: [estimator] kind = \"ukf\" with its [estimator.ukf] table of exact keys is accepted and builds FilterNoise from block and signal variances; a missing or unknown key, update_every < 1, the table with another kind and the noise errors of FilterNoise are refused naming the key, before any run directory [filter plan W34, W33; question 5 (a) format, PROVISIONAL]" begin
    sandbox = shared_sandbox(CL_SCRIPT)
    @testset "accepted: the settings and the noise matrices, by hand" begin
        parsed = cl_ukf!(TOML.parsefile(cl_config((parsed::AbstractDict) -> nothing)))
        settings = call_sandbox(sandbox, :closed_loop_settings, parsed)
        @test settings.estimator === :ukf && settings.state_access === false
        u = settings.ukf
        @test (u.alpha, u.beta, u.kappa, u.update_every) == (1.0, 2.0, 0.0, 1)
        noise = u.noise
        @test noise isa FilterNoise{Float64}
        N = parsed["controller"]["numerics"]["ncells"]
        @test N == 5
        # Each block's variance on the diagonal of its N cells, zero off the diagonal.
        P0_blocks = parsed["estimator"]["ukf"]["noise"]["P0"]
        R_v_blocks = parsed["estimator"]["ukf"]["noise"]["R_v_rate"]
        @test noise.P0 == diagm([P0_blocks[k] for k in 1:6 for _ in 1:N])
        @test noise.R_v_rate == diagm([R_v_blocks[k] for k in 1:6 for _ in 1:N])
        @test noise.R_n == diagm(parsed["estimator"]["ukf"]["noise"]["R_n"])
        @test size(noise.R_n) == (14, 14)
        @test call_sandbox(sandbox, :closed_loop_settings, TOML.parsefile(cl_config((parsed::AbstractDict) -> nothing))).ukf === nothing
    end
    noise_of = (parsed::AbstractDict) -> parsed["estimator"]["ukf"]["noise"]
    cases = (
        ("a missing key (kappa)", (parsed::AbstractDict) -> delete!(cl_ukf!(parsed)["estimator"]["ukf"], "kappa"), ("estimator.ukf", "kappa")),
        ("an unknown key in [estimator.ukf]", (parsed::AbstractDict) -> (cl_ukf!(parsed)["estimator"]["ukf"]["extra"] = 1), ("estimator.ukf", "extra")),
        ("an unknown key in [estimator.ukf.noise]", (parsed::AbstractDict) -> (noise_of(cl_ukf!(parsed))["extra"] = 1), ("estimator.ukf.noise", "extra")),
        ("a missing [estimator.ukf.noise] key (R_n)", (parsed::AbstractDict) -> delete!(noise_of(cl_ukf!(parsed)), "R_n"), ("estimator.ukf.noise", "R_n")),
        ("no [estimator.ukf] with kind ukf", (parsed::AbstractDict) -> delete!(cl_ukf!(parsed)["estimator"], "ukf"), ("estimator.ukf",)),
        ("update_every = 0", (parsed::AbstractDict) -> (cl_ukf!(parsed)["estimator"]["ukf"]["update_every"] = 0), ("update_every",)),
        ("[estimator.ukf] with kind no_correction", (parsed::AbstractDict) -> (cl_ukf!(parsed)["estimator"]["kind"] = "no_correction"), ("estimator.ukf", "no_correction")),
        ("a P0 block of zero variance (FilterNoise)", (parsed::AbstractDict) -> cl_ukf!(parsed; blocks_P0 = [1.0e-4, 0.0, 1.0e-4, 1.0e-4, 1.0, 1.0]), ("P0 is not positive definite", "logit y_CO2 cell 1")),
        ("a negative R_n variance (FilterNoise)", (parsed::AbstractDict) -> (noise_of(cl_ukf!(parsed))["R_n"][3] = -1.0), ("R_n is not positive definite", "P@0.0")),
        ("an R_n of the wrong length", (parsed::AbstractDict) -> cl_ukf!(parsed; R_n = fill(1.0e-4, 13)), ("estimator.ukf.noise", "R_n", "14")),
        ("a P0 of the wrong length", (parsed::AbstractDict) -> cl_ukf!(parsed; blocks_P0 = fill(1.0e-4, 5)), ("estimator.ukf.noise", "P0", "6")),
    )
    for (name, change, expected) in cases
        @testset "refused: $name" begin
            root = mktempdir()
            message = cl_refusal(() -> cl_main(cl_config(change), root))
            @test all(text -> occursin(text, message), expected)
            all(text -> occursin(text, message), expected) || @info "message" message
            # The modelled-delay guard no longer names the row that kept it (gap fix G8).
            @test !occursin("row 11a", message)
            @test isempty(readdir(root))
        end
    end
end

@testset "UF20: the ukf estimator's timing check: start a positive multiple of the sampling interval, fine and coarse multiples of it, and the decision times on the controller's step grid; [timing] delay = \"modelled\" refused until the delay model counts the filter's updates, naming January's UKF configs (harness Sec. 3, Row 11a, gap fix G8); each refusal names the key and its value before any run directory; the smoke and phase-B timings are accepted [filter plan question 4 (revised 2026-12-24); estimate-step table UF20]" begin
    sandbox = shared_sandbox(CL_SCRIPT)
    smoke = TOML.parsefile(CL_SMOKE)
    c = smoke["controller"]["numerics"]
    controller_grid = (t::Real) -> on_step_grid(t; max_dt = c["max_dt"], first_dt = c["first_dt"], min_dt = c["min_dt"])
    # Preconditions: the smoke config's controller numerics are those named in the row, on
    # whose grid 0.75 and 1.55 s are points and 1 s is not.
    @test (c["max_dt"], c["first_dt"]) == (1.0, 0.05)
    @test controller_grid(0.75) && controller_grid(1.55) && !controller_grid(1.0)
    timing! = (parsed::AbstractDict, entries::Pair...) -> foreach(e -> (parsed["timing"][first(e)] = last(e)), entries)
    cases = (
        ("start = 0", (parsed::AbstractDict) -> timing!(parsed, "start" => 0.0), ("start = 0.0 s",)),
        ("start = 3 with a sampling interval of 2 s", (parsed::AbstractDict) -> timing!(parsed, "start" => 3.0), ("start = 3.0 s", "sampling_interval = 2.0 s")),
        # t_solve 2 s, so that fine >= t_solve holds and only the filter's check refuses.
        ("fine = 3 with a sampling interval of 2 s", (parsed::AbstractDict) -> timing!(parsed, "fine" => 3.0, "t_solve" => 2.0), ("fine = 3.0 s", "sampling_interval = 2.0 s")),
        ("coarse = 5 with a sampling interval of 2 s", (parsed::AbstractDict) -> timing!(parsed, "coarse" => 5.0), ("coarse = 5.0 s", "sampling_interval = 2.0 s")),
        # Plant grid 1, 2, 3, ... (first_dt = max_dt = 1 s), so that only the controller's grid refuses 1 s.
        (
            "start = 1 with a sampling interval of 1 s, off the controller's grid",
            function (parsed::AbstractDict)
                timing!(parsed, "start" => 1.0)
                parsed["measurements"]["sampling_interval"] = 1.0
                parsed["numerics"]["first_dt"] = 1.0
            end,
            ("start = 1.0 s", "controller"),
        ),
        # Plant grid 0.5, 1, 1.5, ... (first_dt = max_dt = 0.5 s), sampling every 0.5 s: 4.5 s
        # passes every check but the controller grid's (max_dt 1 s).
        (
            "fine = 4.5, not a multiple of the controller's max_dt",
            function (parsed::AbstractDict)
                timing!(parsed, "fine" => 4.5, "coarse" => 4.5, "t_solve" => 4.5)
                parsed["measurements"]["sampling_interval"] = 0.5
                parsed["numerics"]["first_dt"] = 0.5
                parsed["numerics"]["max_dt"] = 0.5
            end,
            ("fine = 4.5 s", "controller"),
        ),
        # The smoke timing (fine = coarse = t_solve = 4 s) under a constant 4 s modelled delay,
        # which no_correction accepts; the ukf estimator refuses it until the delay model counts
        # the filter's updates (the guard stays after harness row 11a; its message names
        # January's UKF configs, not the row: Sec. 3, Row 11a, gap fix G8).
        (
            "[timing] delay = \"modelled\"",
            function (parsed::AbstractDict)
                parsed["timing"]["delay"] = "modelled"
                parsed["delay_model"] = Dict{String, Any}(
                    "form" => "rounds", "c_0" => 4.0, "c_r" => 0.0, "c_c" => 0.0, "c_N" => 0.0,
                    "workers" => 1, "t_solve_launch" => 2.0, "source" => "test table (UF20)",
                )
            end,
            ("delay = \"modelled\"", "ukf estimator", "January's UKF configs"),
        ),
    )
    for (name, change, expected) in cases
        @testset "refused: $name; the same timing accepted with no_correction" begin
            root = mktempdir()
            message = cl_refusal(() -> cl_main(cl_config((parsed::AbstractDict) -> change(cl_ukf!(parsed))), root))
            @test all(text -> occursin(text, message), expected)
            all(text -> occursin(text, message), expected) || @info "message" message
            # The modelled-delay guard no longer names the row that kept it (gap fix G8).
            @test !occursin("row 11a", message)
            @test isempty(readdir(root))
            # Control: only the filter's check refuses it.
            settings = call_sandbox(sandbox, :closed_loop_settings, TOML.parsefile(cl_config(change)))
            @test settings.estimator === :no_correction
        end
    end
    @testset "accepted: the smoke timing (start 4 s, every 4 s, sampling every 2 s)" begin
        settings = call_sandbox(sandbox, :closed_loop_settings, TOML.parsefile(cl_config(cl_ukf!)))
        @test settings.estimator === :ukf && settings.timing.start == 4.0
    end
    @testset "accepted: the phase-B config (closed_loop_phase_b_r8.toml) with kind = \"ukf\"" begin
        phase_b = TOML.parsefile(joinpath(dirname(CL_SMOKE), "closed_loop", "phase_b", "closed_loop_phase_b_r8.toml"))
        settings = call_sandbox(sandbox, :closed_loop_settings, cl_ukf!(deepcopy(phase_b)))
        @test settings.estimator === :ukf && settings.timing.start == phase_b["timing"]["start"]
        @test settings.training.measurements.sampling_interval == phase_b["measurements"]["sampling_interval"]
        @test settings.controller_numerics.ncells == 30 && size(settings.ukf.noise.P0) == (180, 180)
    end
end

@testset "CL45: a column departure is refused with full_state, before any run directory, and accepted with no_correction [closed-loop plan, FullState column parameters (b), 2026-12-21; D2 MAP-5/6]" begin
    departing = (estimator::AbstractString, group::AbstractString, field::AbstractString, value::Any) ->
    cl_config() do parsed::AbstractDict
        parsed["estimator"]["kind"] = estimator
        parsed["departures"][group] = Dict{String, Any}(field => value)
    end
    sandbox = shared_sandbox(CL_SCRIPT)
    @testset "column.r_p with full_state: refused" begin
        root = mktempdir()
        message = cl_refusal(() -> cl_main(departing("full_state", "column", "r_p", 1.1), root))
        @test occursin("column.r_p", message) && occursin("full_state", message)
        @test isempty(readdir(root))
    end
    @testset "column.r_p with no_correction: accepted" begin
        settings = call_sandbox(sandbox, :closed_loop_settings, TOML.parsefile(departing("no_correction", "column", "r_p", 1.1)))
        @test settings.estimator === :no_correction
    end
    @testset "isotherm.b_0.CO2 with full_state (phase B's form): accepted" begin
        config = departing("full_state", "isotherm", "b_0", Dict{String, Any}("CO2" => 1.1))
        settings = call_sandbox(sandbox, :closed_loop_settings, TOML.parsefile(config))
        @test settings.estimator === :full_state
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

"""
    cl_number(row::AbstractDict, name::AbstractString) -> Float64

The column `name` of a CSV row read by `cl_rows`, parsed as a Float64.
"""
cl_number(row::AbstractDict, name::AbstractString) = parse(Float64, row[name])

@testset "CL47: W35's timers on CL19's smoke run: input, estimate and search per decision, the cycle-end call, blocks and load [closed-loop plan Sec. 4, CL47; Sec. 2.1 (Throughput); Sec. 3, W35]" begin
    (; first) = cl_smoke_runs()
    smoke = TOML.parsefile(CL_SMOKE)
    timing = smoke["timing"]
    # Precondition of (b): the smoke config departs from no parameter, so t_press is the
    # base case's (haghpanah2013 Table 4, 15 s).
    @test isempty(smoke["departures"]) && smoke["case"]["parameter_set"] == "base"
    t_press = haghpanah2013_parameters().operating.t_press
    decisions = cl_rows(joinpath(first, "decisions.csv"))
    rows = cl_rows(joinpath(first, "decision_timing.csv"))
    cycle_end = cl_rows(joinpath(first, "cycle_end_timing.csv"))
    blocks = cl_rows(joinpath(first, "block_timing.csv"))
    candidates = cl_rows(joinpath(first, "candidates.csv"))
    cycles = cl_rows(joinpath(first, "cycles.csv"))
    walls = cl_rows(joinpath(first, "timing.csv"))
    key = (row::AbstractDict) -> (row["cycle"], row["point"])

    @testset "CL47 (a): decision_timing.csv has one row per decision; input_s finite and >= 0, estimate_s and search_s finite and > 0 [Sec. 3, W35; answer of 2026-12-26]" begin
        @test !isempty(decisions)
        @test map(key, rows) == map(key, decisions)
        # NoCorrection's estimator_input can take less than one tick of time_ns (41.67 ns on
        # the Mac), so input_s may be exactly 0; CL47 (i) shows the timer brackets it.
        for row in rows
            x = cl_number(row, "input_s")
            @test (key(row), "input_s", isfinite(x) && x >= 0) == (key(row), "input_s", true)
        end
        for row in rows, name in ("estimate_s", "search_s")
            x = cl_number(row, name)
            @test (key(row), name, isfinite(x) && x > 0) == (key(row), name, true)
        end
    end

    @testset "CL47 (b): span_s is t_press + start for each cycle's first decision and fine for every later one [Sec. 3, W35; smoke config [timing]; haghpanah2013 Table 4]" begin
        # Exact: t_press (15 s), start and fine (4 s) are whole seconds, so tau and the spans
        # are exact in Float64.
        @test isinteger(t_press) && isinteger(timing["start"]) && isinteger(timing["fine"])
        for c in ("1", "2")
            cycle_rows = filter(row -> row["cycle"] == c, rows)
            @test !isempty(cycle_rows) && cycle_rows[1]["point"] == "1"
            @test cl_number(cycle_rows[1], "span_s") == t_press + timing["start"]
            for row in cycle_rows[2:end]
                @test (key(row), cl_number(row, "span_s")) == (key(row), Float64(timing["fine"]))
            end
        end
        # Precondition: a cycle with a later decision, so the second rule is exercised.
        @test any(row -> row["point"] != "1", rows)
    end

    @testset "CL47 (c): cycle_end_timing.csv has one row per cycle, span_s = realised t_ads - last tau + t_bd + t_evac, times finite and > 0 [Sec. 2.1 (Throughput); cycles.csv step times]" begin
        @test [row["cycle"] for row in cycle_end] == [row["cycle"] for row in cycles] == ["1", "2"]
        for (row, cycle) in zip(cycle_end, cycles)
            last_tau = maximum(cl_number(d, "tau_s") for d in decisions if d["cycle"] == row["cycle"])
            t_ads, t_bd, t_evac = (cl_number(cycle, "duration_$(s)_s") for s in ("ads", "bd", "evac"))
            expected = t_ads - last_tau + t_bd + t_evac
            # The realised t_ads is NOMAD's continuous value; the span is a few rounded
            # additions and subtractions of values of this size.
            @test abs(cl_number(row, "span_s") - expected) <= 4 * eps(Float64) * (t_ads + t_bd + t_evac)
            for name in ("input_s", "estimate_s")
                x = cl_number(row, name)
                @test (row["cycle"], name, isfinite(x) && x > 0) == (row["cycle"], name, true)
            end
        end
    end

    @testset "CL47 (d): per cycle, the decisions' three times and the cycle-end call's two are at most the cycle's wall_s [timed intervals disjoint and nested]" begin
        @test [row["cycle"] for row in walls] == ["1", "2"]
        for wall in walls
            c = wall["cycle"]
            inside = sum(cl_number(row, "input_s") + cl_number(row, "estimate_s") + cl_number(row, "search_s") for row in rows if row["cycle"] == c; init = 0.0)
            ending = only(filter(row -> row["cycle"] == c, cycle_end))
            inside += cl_number(ending, "input_s") + cl_number(ending, "estimate_s")
            @test (c, inside <= cl_number(wall, "wall_s")) == (c, true)
        end
    end

    @testset "CL47 (f): block_timing.csv has one row per block of candidates.csv with its count; 0 < slowest_s <= wall_s; per decision the blocks' wall_s at most search_s [timed intervals disjoint and nested]" begin
        block_key = (row::AbstractDict) -> (row["cycle"], row["point"], row["block"])
        counts = Dict{Tuple{String, String, String}, Int}()
        for row in candidates
            counts[block_key(row)] = get(counts, block_key(row), 0) + 1
        end
        @test !isempty(blocks)
        @test sort(map(block_key, blocks)) == sort(collect(keys(counts)))
        @test allunique(map(block_key, blocks))
        for row in blocks
            @test (block_key(row), parse(Int, row["candidates"])) == (block_key(row), get(counts, block_key(row), -1))
            slowest, wall = cl_number(row, "slowest_s"), cl_number(row, "wall_s")
            @test (block_key(row), 0 < slowest <= wall) == (block_key(row), true)
        end
        # One worker (the smoke config's [controller] workers): a block's candidates run one
        # after another inside its run_jobs call, so a block of two or more takes longer than
        # its slowest candidate.
        @test smoke["controller"]["workers"] == 1
        several = filter(row -> parse(Int, row["candidates"]) >= 2, blocks)
        @test !isempty(several)
        for row in several
            @test (block_key(row), cl_number(row, "slowest_s") < cl_number(row, "wall_s")) == (block_key(row), true)
        end
        for row in rows
            total = sum((cl_number(b, "wall_s") for b in blocks if key(b) == key(row)); init = 0.0)
            @test (key(row), total <= cl_number(row, "search_s")) == (key(row), true)
        end
        # Every block belongs to a timed decision.
        @test issubset(Set(map(key, blocks)), Set(map(key, rows)))
    end

    @testset "CL47 (g): timing.csv's load_1min_start and load_1min_end finite and >= 0 [Sec. 3, W35]" begin
        for row in walls, name in ("load_1min_start", "load_1min_end")
            x = cl_number(row, name)
            @test (row["cycle"], name, isfinite(x) && x >= 0) == (row["cycle"], name, true)
        end
    end
end

"""
    cl_estimate_rows(directory::AbstractString) -> Vector{NamedTuple}

The rows of a smoke run's estimates.csv, each with the plant state of its decision point
or cycle end read from the run's state file (`states_index.csv`, the plant's N = 10 cells).
"""
function cl_estimate_rows(directory::AbstractString)
    index = cl_rows(joinpath(directory, "states_index.csv"))
    N_f = TOML.parsefile(joinpath(directory, "config.toml"))["numerics"]["ncells"]
    return map(cl_rows(joinpath(directory, "estimates.csv"))) do row
        entry = only(filter(r -> r["cycle"] == row["cycle"] && r["point"] == row["point"] && r["label"] == row["call"], index))
        plant = read_state(joinpath(directory, entry["file"]), parse(Int, entry["record"]), N_f)
        (; row, plant)
    end
end

@testset "CL19 (FullState): the smoke run of re-planning with FullState writes every output, causal throughout, repository unchanged, byte-identical in a second root; each estimate's inventory equals the plant's [closed-loop plan Sec. 2.4; D2 property 1; decision 4 (b)]" begin
    (; first, second, before, after) = cl_full_state_runs()
    @test before == after
    for file in CL_OUTPUTS
        @test isfile(joinpath(first, file))
    end
    decisions = cl_rows(joinpath(first, "decisions.csv"))
    @test !isempty(decisions) && all(row -> row["causal"] == "true", decisions)
    @test all(c -> any(row -> row["cycle"] == c, decisions), ("1", "2"))
    rows = cl_estimate_rows(first)
    @test length(rows) == length(decisions) + 2
    N_f, N_c = 10, 5
    # PI28's column bound: B_K with K = harness_ops(m), both totals in Float64 on Mocca's
    # cell volumes (mapping_helpers.jl); gas moles add max_j |s_j − 1| of the plant state.
    B = rounding_bound(N_f, N_c, harness_ops(fine_per_coarse(N_f, N_c)))
    for (; row, plant) in rows
        s = Float64(sum_deviation(plant.bed))
        for name in ("gas_CO2", "gas_N2", "adsorbed_CO2", "adsorbed_N2")
            estimate, reference = parse(Float64, row["estimate_$(name)_mol"]), parse(Float64, row["plant_$(name)_mol"])
            bound = startswith(name, "gas") ? B + s : B
            @test relative_gap(estimate, reference) <= bound
        end
    end
    for file in readdir(first)
        file in CL_TIMED_OUTPUTS && continue
        @test read(joinpath(first, file)) == read(joinpath(second, file))
    end
    @test sort(readdir(first)) == sort(readdir(second))
end

@testset "CL39: estimates.csv's bed and wall energy of estimate and plant, and the P_c gap: FullState rows equal within B_K, NoCorrection rows reported [D2 MAP-1, MAP-3, property 2; question 2 (b); choice 6 (a)]" begin
    N_f, N_c = 10, 5
    B = rounding_bound(N_f, N_c, harness_ops(fine_per_coarse(N_f, N_c)))
    columns = ("E_bed_est_J", "E_bed_plant_J", "E_wall_est_J", "E_wall_plant_J", "P_c_gap_max_Pa")
    full = cl_full_state_runs().first
    header = split(first(readlines(joinpath(full, "estimates.csv"))), ',')
    @test all(in(header), columns)
    for (; row) in cl_estimate_rows(full)
        number = (name::AbstractString) -> parse(Float64, row[name])
        @test relative_gap(number("E_bed_est_J"), number("E_bed_plant_J")) <= B
        @test relative_gap(number("E_wall_est_J"), number("E_wall_plant_J")) <= B
        @test isfinite(number("P_c_gap_max_Pa")) && number("P_c_gap_max_Pa") >= 0
    end
    rows = cl_rows(joinpath(cl_smoke_runs().first, "estimates.csv"))
    @test all(row -> isnan(parse(Float64, row["P_c_gap_max_Pa"])), rows)
    worst = maximum(row -> relative_gap(parse(Float64, row["E_bed_est_J"]), parse(Float64, row["E_bed_plant_J"])), rows)
    @info "CL39 (NoCorrection): largest relative difference of the bed energy, estimate against plant: $(Float64(worst))"
end
