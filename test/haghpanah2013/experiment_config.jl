# Test S3 of docs/plans/haghpanah2013-reproduction-a2-tests.md: the [case] table of an
# experiment config selects the base case or a Table 6 row. experiments/common is
# included into a fresh module; nothing is simulated, and the only files written are PF17's
# synthetic batch records under mktempdir(). PF3 and PF17 come from
# docs/plans/haghpanah2013-reproduction-a2b-performance.md (W7, W12; decision 2). RR3 is
# test list 9 of docs/plans/pse-gaussian-processes.md (Sec. 11.9): the M2-M4 headline fit
# array manifest; HF5 is test list 12 (Sec. 11.11): the M3 and M4 rerun manifest; NS7 is
# test list 17 (Sec. 11.17): the fits started from earlier fits and their manifest; NC11 and
# NC12 are test list 14 (Sec. 11.14): the no-correction fit manifest and configs.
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
@isdefined(TEST_GIT_ENV) || include("../runs_helpers.jl")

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
    experiment_script_module(root::AbstractString, script::AbstractString) -> Module

A fresh module with `experiments/<script>.jl` of the repository at `root` included. A
function, not a closure in the test set, so that its module cannot rebind a variable of
the test set.
"""
function experiment_script_module(root::AbstractString, script::AbstractString)
    script_module = Module(gensym(Symbol(script)))
    Base.include(script_module, joinpath(root, "experiments", script * ".jl"))
    return script_module
end

"""
    batch_members(batch::AbstractString) -> Vector{Tuple{String, String}}

The (script, config) paths of every member of the batch config file `batch`, over all
its phases.
"""
function batch_members(batch::AbstractString)
    return [(m["script"], m["config"]) for phase in TOML.parsefile(batch)["phases"] for m in phase["members"]]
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


@testset "PI38 (e): [departures] reads group.field.component = factor beside group.field = factor [decision 9; docs/plans/mpc-interface-and-training-data.md question 9]" begin
    sandbox = config_sandbox()
    departures(table::AbstractDict) = call_sandbox(sandbox, :config_departures, Dict{String, Any}("departures" => table))

    text = """
    isotherm.q_sd.CO2 = 0.9
    ldf.D_m = 2.0
    isotherm.b_0.CO2 = 1.1
    isotherm.b_0.N2 = 1
    """
    # Sorted by group, field and component, as the scalar entries already are.
    changes = departures(TOML.parse(text))
    @test changes == [
        (:isotherm, :b_0, :CO2) => 1.1, (:isotherm, :b_0, :N2) => 1.0, (:isotherm, :q_sd, :CO2) => 0.9, (:ldf, :D_m) => 2.0,
    ]
    @test all(change -> last(change) isa Float64, changes)
    p = haghpanah2013_parameters()
    changed, _ = apply_departures(p, changes)
    @test changed.isotherm.b_0 == (1.1 * p.isotherm.b_0[1], p.isotherm.b_0[2])
    @test changed.isotherm.q_sd == (0.9 * p.isotherm.q_sd[1], p.isotherm.q_sd[2])

    refused = (
        "component factor not a number" => ("isotherm.b_0.CO2 = \"big\"", "isotherm.b_0.CO2"),
        "component factor a boolean" => ("isotherm.b_0.CO2 = true", "isotherm.b_0.CO2"),
        "a level below the component" => ("isotherm.b_0.CO2.x = 1.1", "isotherm.b_0.CO2"),
        "a pair field with no component" => ("[isotherm.b_0]", "isotherm.b_0"),
        "a scalar field given an empty table" => ("ldf.D_m = {}", "ldf.D_m"),
    )
    for (label, (line, fragment)) in refused
        err = try
            departures(TOML.parse(line))
            nothing
        catch caught
            caught
        end
        @test (label, err isa ArgumentError) == (label, true)
        @test (label, occursin(fragment, err === nothing ? "" : sprint(showerror, err))) == (label, true)
    end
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

# EB23 of docs/plans/haghpanah2013-reproduction-x1-error-budget.md (Sec. 4, W1) extends
# PF17 to the generated X1 configs (experiments/configs/x1/; since M4 the X1 batches are
# written by the throughput report and checked in EB29) and the K7 probe
# configs, and checks every config with a [css] table by css_cycle.jl's css_cycle_settings
# and every config with [inputs] observable_map by x1_report.jl's x1_report_settings.
# The generated X1 run list (experiments/configs/x1/run_list/x1_runs.toml, W9), which is
# not a run config and has no seed, is checked by throughput_report.jl's x1_run_settings.
@testset "PF17: benchmark, batch and existing configs pass their own script's config checks, no simulation [A2b W12, W4, W5, W7; as S3; EB23: X1 W1, W2, W8a]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    configs_directory = joinpath(root, "experiments", "configs")
    benchmark = joinpath(configs_directory, "benchmark")
    @test isdir(benchmark) && any(endswith(".toml"), readdir(benchmark))
    sandbox = config_sandbox()
    config_module = sandbox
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
    # The MPC training configs (W11 of the MPC plan) likewise, by their script's
    # mpc_training_settings: their [numerics] and [css] are not those of cycle.jl or
    # css_cycle.jl. A missing script fails the mpc_training configs only.
    mpc = Module(gensym(:mpc_training))
    mpc_loaded = try
        Base.include(mpc, joinpath(root, "experiments", "mpc_training.jl"))
        true
    catch caught
        caught isa SystemError || rethrow()
        false
    end
    @test mpc_loaded
    # The closed-loop configs (W27 of the closed-loop plan) by their script's
    # closed_loop_settings: an mpc_training config's plant tables plus [estimator], [rung]
    # and [controller], so not readable by mpc_training_settings.
    closed_loop = Module(gensym(:closed_loop))
    closed_loop_loaded = try
        Base.include(closed_loop, joinpath(root, "experiments", "closed_loop.jl"))
        true
    catch caught
        caught isa SystemError || rethrow()
        false
    end
    @test closed_loop_loaded
    # The decision-timing configs (W21b): a closed-loop config plus [decision_timing].
    decision_timing = Module(gensym(:decision_timing))
    decision_timing_loaded = try
        Base.include(decision_timing, joinpath(root, "experiments", "decision_timing.jl"))
        true
    catch caught
        caught isa SystemError || rethrow()
        false
    end
    @test decision_timing_loaded
    # The array manifests of the Slurm wrapper (W14 of the MPC plan; [job] and [[members]],
    # no [phases]) are checked by its own reader, read_array_manifest, which also expands
    # the members with the launcher's batch_plan.
    array = Module(gensym(:array_check))
    Base.include(array, joinpath(root, "experiments", "array_check.jl"))
    # The MPC pilot report configs (W15 of the MPC plan) by their script's report_settings,
    # in a synthetic results root holding a directory for each run they name, as for the
    # throughput report below.
    mpc_report = Module(gensym(:mpc_training_report))
    Base.include(mpc_report, joinpath(root, "experiments", "mpc_training_report.jl"))
    # The closed-loop pilot report configs (W29 of the closed-loop plan) by their script's
    # report_settings, likewise in a synthetic results root with a directory for each run.
    closed_loop_report = Module(gensym(:closed_loop_report))
    Base.include(closed_loop_report, joinpath(root, "experiments", "closed_loop_report.jl"))
    # The controller-model predictions (W19 of the MPC plan) by their script's prediction_settings,
    # which reads no source run.
    mpc_predictions = Module(gensym(:mpc_predictions))
    Base.include(mpc_predictions, joinpath(root, "experiments", "mpc_predictions.jl"))
    # The boundary effect (January design question 16) by its script's boundary_settings,
    # which reads no source run.
    boundary_effect = Module(gensym(:boundary_effect))
    Base.include(boundary_effect, joinpath(root, "experiments", "boundary_effect.jl"))
    # The timing and profile of predict_cycle (W21 of the MPC plan) by its script's
    # timing_settings, which simulates nothing.
    predict_timing = Module(gensym(:predict_timing))
    Base.include(predict_timing, joinpath(root, "experiments", "predict_timing.jl"))
    # W21c's decision-timing report (W39 of the closed-loop plan) by its script's
    # report_settings, which reads no batch.
    decision_timing_report = Module(gensym(:decision_timing_report))
    Base.include(decision_timing_report, joinpath(root, "experiments", "decision_timing_report.jl"))
    gp_report = Module(gensym(:gp_dataset_report))
    Base.include(gp_report, joinpath(root, "experiments", "gp_dataset_report.jl"))
    gp_fit = Module(gensym(:gp_fit))
    Base.include(gp_fit, joinpath(root, "experiments", "gp_fit.jl"))
    gp_selection = Module(gensym(:gp_selection))
    Base.include(gp_selection, joinpath(root, "experiments", "gp_selection.jl"))
    gp_evaluate = Module(gensym(:gp_evaluate))
    Base.include(gp_evaluate, joinpath(root, "experiments", "gp_evaluate.jl"))
    gp_learning = Module(gensym(:gp_learning_curve))
    Base.include(gp_learning, joinpath(root, "experiments", "gp_learning_curve.jl"))
    gp_timing = Module(gensym(:gp_timing))
    Base.include(gp_timing, joinpath(root, "experiments", "gp_timing.jl"))
    # Test list 11 of the PSE GP plan (Sec. 11.12): the one-cycle gain comparison's configs.
    gp_onecycle = Module(gensym(:gp_onecycle_gains))
    Base.include(gp_onecycle, joinpath(root, "experiments", "gp_onecycle_gains.jl"))
    # Test list 6 of the PSE GP plan (Sec. 11.6, SD1): the single-decision configs by the
    # script's decisions_settings (which reads the closed-loop and physics configs, never
    # results/), its report configs by report_settings, the states tool's config by
    # states_settings.
    gp_decisions = Module(gensym(:gp_single_decisions))
    gp_decisions_report = Module(gensym(:gp_single_decisions_report))
    gp_decisions_loaded = try
        Base.include(gp_decisions, joinpath(root, "experiments", "gp_single_decisions.jl"))
        Base.include(gp_decisions_report, joinpath(root, "experiments", "gp_single_decisions_report.jl"))
        true
    catch caught
        caught isa SystemError || rethrow()
        false
    end
    @test gp_decisions_loaded
    gp_states_tool = Module(gensym(:gp_decision_states))
    Base.include(gp_states_tool, joinpath(root, "tools", "gp_decision_states.jl"))
    # The states tool's config lives outside experiments/configs (B6 of the PR 2 design).
    @test call_sandbox(gp_states_tool, :states_settings, TOML.parsefile(joinpath(root, "tools", "gp_decision_states.toml"))) isa NamedTuple
    # Test list 21 of the PSE GP plan (Sec. 11.21, EG1): the gate report's configs by gate_settings.
    gp_gate = Module(gensym(:gp_gate_report))
    Base.include(gp_gate, joinpath(root, "experiments", "gp_gate_report.jl"))
    gp_figure = Module(gensym(:gp_learning_curve_figure))
    Base.include(gp_figure, joinpath(root, "experiments", "gp_learning_curve_figure.jl"))
    # PR 2 of the official runs: the reports of items 6, 7a and 5, each checked by its own settings.
    # The interpolation check's report (official-runs plan Sec. 3.7; user, 2026-12-23) by its own settings.
    map_interpolation_report = Module(gensym(:map_interpolation_report))
    Base.include(map_interpolation_report, joinpath(root, "experiments", "map_interpolation_report.jl"))
    # The Mac validation's report (closed-loop plan amendment 2, W44; 2026-12-31) by its own settings.
    realtime_check_report = Module(gensym(:realtime_check_report))
    Base.include(realtime_check_report, joinpath(root, "experiments", "realtime_check_report.jl"))
    pr2_reports = Dict(
        name => (report_module = Module(gensym(Symbol(name))); Base.include(report_module, joinpath(root, "experiments", name * ".jl")); report_module)
            for name in ("omega_report", "iso_purity_report", "controller_model_report")
    )
    # The report of the steady-state gain check across controller max_dt (official-runs plan
    # Sec. 3.5, amendment 2026-12-26) by its own settings.
    controller_step_report = Module(gensym(:controller_step_report))
    Base.include(controller_step_report, joinpath(root, "experiments", "controller_step_report.jl"))
    # Item 7b's report and item 4's energy range (official-runs plan Sec. 6.4; RF5-RF7, ER, EC5)
    # by its own settings.
    plant_reference_report = shared_sandbox(joinpath(root, "experiments", "plant_reference_report.jl"))
    # The one-cycle gain comparison (official-runs plan Sec. 3.5, item 5 (E), amendment
    # 2026-12-27) by its own settings.
    onecycle_gains = Module(gensym(:onecycle_gains))
    Base.include(onecycle_gains, joinpath(root, "experiments", "onecycle_gains.jl"))
    # The iso-purity cell configs (official-runs plan Sec. 2.4; a [cell] table) by their
    # script's cell_settings.
    iso_purity = shared_sandbox(joinpath(root, "experiments", "iso_purity_cell.jl"))
    # The UKF gate's noise and D033 check configs (filter plan UF41, UF45) by their scripts'
    # settings, which read the source run from the results root last: in an empty root each
    # config passes every other check and is refused naming its source run. The smoke
    # fixtures under configs/ukf_noise/ by the noise script's readers, the smoke closed-loop
    # config by closed_loop_settings.
    ukf_noise = shared_sandbox(joinpath(root, "experiments", "ukf_noise.jl"))
    d033_check = shared_sandbox(joinpath(root, "experiments", "d033_check.jl"))
    # The item 6 run configs (official-runs plan Sec. 3.6; an [omega] table) by their
    # script's omega_settings.
    omega = shared_sandbox(joinpath(root, "experiments", "omega_pulse.jl"))
    # Item 2 of the official runs (plan Sec. 6.2): the steady (A) configs by the steady script's
    # steady_settings, which reads the nominal snapshot through git; the report configs by the
    # report's report_settings, which reads no file. The B configs carry [omega] and the batch
    # [[phases]], so the omega and launcher branches check them.
    input_authority_steady = shared_sandbox(joinpath(root, "experiments", "input_authority_steady.jl"))
    input_authority_report = Module(gensym(:input_authority_report))
    Base.include(input_authority_report, joinpath(root, "experiments", "input_authority_report.jl"))
    # The profile, cost-probe and report configs are checked by their own scripts'
    # checks: profile_cases (which builds the processes and simulates nothing),
    # probe_settings, and report_settings with x1_run_settings.
    profile, probe, report, css_cycle, x1_report, ward2022, mocca_reference = experiment_script_module.(
        Ref(root), ("profile", "css_cost_probe", "throughput_report", "css_cycle", "x1_report", "ward2022_comparison", "mocca_reference")
    )
    # `call` must still reach the shared config module: loading the scripts once rebound it.
    @test sandbox === config_module && isdefined(sandbox, :case_parameters)
    in_script = (sandbox::Module, name::Symbol, args...) -> call_sandbox(sandbox, name, args...)
    x2d_configs = String[]
    x2b_configs = String[]
    x2c_configs = String[]
    mpc_configs = String[]
    ward2022_configs = String[]
    mocca_reference_configs = String[]
    css_configs = String[]
    x1_report_configs = String[]
    batch_configs = String[]
    array_manifests = String[]
    run_lists = String[]
    mpc_report_configs = String[]
    closed_loop_report_configs = String[]
    pr2_report_configs = String[]
    controller_step_report_configs = String[]
    plant_reference_report_configs = String[]
    onecycle_configs = String[]
    map_interpolation_report_configs = String[]
    realtime_check_report_configs = String[]
    gp_configs = String[]
    mpc_prediction_configs = String[]
    mpc_prediction_generated = Dict("batches" => String[], "manifests" => String[])
    boundary_effect_checked = Dict("configs" => String[], "batches" => String[])
    predict_timing_configs = String[]
    decision_timing_report_configs = String[]
    iso_purity_configs = String[]
    ukf_gate_configs = String[]
    omega_configs = String[]
    input_authority_steady_configs = String[]
    input_authority_report_configs = String[]
    omega_data = String[]
    mpc_generated = Dict("configs" => String[], "batches" => String[], "manifests" => String[], "run_lists" => String[])
    closed_loop_generated = Dict(
        "configs" => String[], "decision_timing" => String[], "predict_timing" => String[], "batches" => String[], "manifests" => String[],
        "run_lists" => String[],
    )
    # W21c's run lists (W38) name each member's config and its kind; a member of kind
    # "predict_timing" (the per-candidate profile) is predict_timing.jl's, not closed_loop.jl's
    # (PF17 extended with the user's approval of 2026-12-26).
    member_kinds = Dict{String, String}()
    for (path, _, names) in walkdir(joinpath(configs_directory, "closed_loop"))
        "run_list.toml" in names || continue
        for entry in get(TOML.parsefile(joinpath(path, "run_list.toml")), "members", Dict{String, Any}[])
            member_kinds[normpath(joinpath(root, entry["config"]))] = entry["kind"]
        end
    end
    files = String[]
    for (path, _, names) in walkdir(configs_directory)
        append!(files, joinpath.(path, filter(endswith(".toml"), names)))
    end
    @testset "$(relpath(file, root))" for file in sort!(files)
        config = TOML.parsefile(file)
        # The generated closed-loop pilot (W28, experiments/configs/closed_loop/): run configs by
        # closed_loop_settings, the batch by the launcher, the manifest by its reader, the run
        # list against the configs beside it.
        if occursin(joinpath("configs", "closed_loop", ""), file)
            name = relpath(file, root)
            if haskey(config, "phases")
                @test launcher_loaded && !isempty(withenv(() -> call_sandbox(launcher, :batch_plan, config, root), TEST_GIT_ENV...))
                push!(closed_loop_generated["batches"], name)
            elseif haskey(config, "job") && haskey(config, "members")
                @test !isempty(withenv(() -> call_sandbox(array, :read_array_manifest, file, root), TEST_GIT_ENV...).members)
                push!(closed_loop_generated["manifests"], name)
            elseif basename(file) == "run_list.toml" && haskey(config, "members")
                # W21c's form (W38): one [[members]] per config beside the run list, each named
                # by its config's stem, of kind "closed_loop", "predict_timing" or (row 11a,
                # closed-loop plan Sec. 3, Row 11a, approved 2026-12-27) "ukf", a closed-loop
                # config whose estimator is the UKF.
                directory = dirname(file)
                member_configs = [normpath(joinpath(root, entry["config"])) for entry in config["members"]]
                @test all(isfile, member_configs)
                @test all(==(normpath(directory)) ∘ dirname, member_configs)
                @test sort(basename.(member_configs)) == sort!(filter(f -> endswith(f, ".toml") && f != "run_list.toml", readdir(directory)))
                @test [entry["name"] for entry in config["members"]] == [splitext(basename(c))[1] for c in member_configs]
                @test all(entry -> entry["kind"] in ("closed_loop", "predict_timing", "ukf"), config["members"])
                for entry in config["members"]
                    entry["kind"] == "ukf" || continue
                    @test TOML.parsefile(normpath(joinpath(root, entry["config"])))["estimator"]["kind"] == "ukf"
                end
                push!(closed_loop_generated["run_lists"], name)
            elseif basename(file) == "run_list.toml"
                stems = sort!([splitext(f)[1] for f in readdir(dirname(file)) if startswith(f, "closed_loop_")])
                @test sort!([entry["stem"] for entry in config["runs"]]) == stems
                push!(closed_loop_generated["run_lists"], name)
            elseif startswith(basename(file), "decision_timing")
                @test decision_timing_loaded && call_sandbox(decision_timing, :decision_timing_settings, config, root) isa NamedTuple
                push!(closed_loop_generated["decision_timing"], name)
            elseif get(member_kinds, normpath(file), "closed_loop") == "predict_timing"
                @test call_sandbox(predict_timing, :timing_settings, config) isa NamedTuple
                push!(closed_loop_generated["predict_timing"], name)
            else
                # Phase B's full_state configs need closed_loop_settings to accept full_state (PR B item B2).
                @test closed_loop_loaded && call_sandbox(closed_loop, :closed_loop_settings, config) isa NamedTuple
                push!(closed_loop_generated["configs"], name)
            end
            continue
        end
        # The boundary effect's configs by boundary_settings; its sources.toml, the source runs'
        # [[members]] copied from W19's official batch files, in their form (a label and a run
        # ID, no path).
        if startswith(basename(file), "boundary_effect") || occursin(joinpath("configs", "boundary_effect", ""), file)
            name = relpath(file, root)
            if basename(file) == "sources.toml"
                members = config["members"]
                @test !isempty(members)
                @test all(member -> Set(keys(member)) == Set(["label", "run_directory"]), members)
                @test all(member -> CO2CaptureAdsorptionModels.is_plain_file_name(member["run_directory"]), members)
                push!(boundary_effect_checked["batches"], name)
            else
                @test call_sandbox(boundary_effect, :boundary_settings, config) isa NamedTuple
                push!(boundary_effect_checked["configs"], name)
            end
            continue
        end
        # The generated W19 sets (MPC plan Sec. 2.15, experiments/configs/mpc_predictions/): run
        # configs by prediction_settings, the one-member batch files of source runs (a label and
        # a run ID, no path), the manifest by its reader.
        if occursin(joinpath("configs", "mpc_predictions", ""), file)
            name = relpath(file, root)
            if haskey(config, "job") && haskey(config, "members")
                @test !isempty(withenv(() -> call_sandbox(array, :read_array_manifest, file, root), TEST_GIT_ENV...).members)
                push!(mpc_prediction_generated["manifests"], name)
            elseif basename(dirname(file)) == "batch"
                member = only(config["members"])
                @test Set(keys(member)) == Set(["label", "run_directory"])
                @test CO2CaptureAdsorptionModels.is_plain_file_name(member["run_directory"])
                push!(mpc_prediction_generated["batches"], name)
            else
                @test call_sandbox(mpc_predictions, :prediction_settings, config) isa NamedTuple
                push!(mpc_prediction_configs, name)
            end
            continue
        end
        # The generated MPC training configs (W12 of the MPC plan, experiments/configs/mpc_training/):
        # run configs by mpc_training_settings, the batch by the launcher, the manifest by its
        # reader, the run list against the configs beside it.
        if occursin(joinpath("configs", "mpc_training", ""), file)
            name = relpath(file, root)
            if haskey(config, "phases")
                @test launcher_loaded && !isempty(withenv(() -> call_sandbox(launcher, :batch_plan, config, root), TEST_GIT_ENV...))
                push!(mpc_generated["batches"], name)
            elseif haskey(config, "job") && haskey(config, "members")
                @test !isempty(withenv(() -> call_sandbox(array, :read_array_manifest, file, root), TEST_GIT_ENV...).members)
                push!(mpc_generated["manifests"], name)
            elseif basename(file) == "run_list.toml"
                stems = sort!([splitext(f)[1] for f in readdir(dirname(file)) if startswith(f, "mpc_train_")])
                @test sort!([entry["stem"] for entry in config["runs"]]) == stems
                push!(mpc_generated["run_lists"], name)
            else
                @test CO2CaptureAdsorptionModels.config_seed(config) isa Int
                @test mpc_loaded && call_sandbox(mpc, :mpc_training_settings, config) isa NamedTuple
                push!(mpc_generated["configs"], name)
            end
            continue
        end
        # The item 6 tool's node table and sizing record (tools/omega_configs.jl; their
        # content is tested by OM8): data the tool writes beside its configs, not run configs.
        if occursin(joinpath("configs", "omega", ""), file) && basename(file) in ("nodes.toml", "projection.toml", "projection_c2b_d.toml")
            @test !isempty(config)
            push!(omega_data, relpath(file, root))
            continue
        end
        # The PSE Gaussian processes (docs/plans/pse-gaussian-processes.md, Sec. 11.1): the
        # split tools/gp_split.jl writes (data, regenerated by GD9) and the dataset
        # report's configs, checked by the report's own settings function.
        if occursin(joinpath("configs", "gp", ""), file)
            if startswith(basename(file), "gate_report_")
                @test call_sandbox(gp_gate, :gate_settings, config) isa NamedTuple
            elseif startswith(basename(file), "decisions_report_")
                @test gp_decisions_loaded && call_sandbox(gp_decisions_report, :report_settings, config) isa NamedTuple
            elseif startswith(relpath(file, root), joinpath("experiments", "configs", "gp", "decisions", "")) &&
                    basename(dirname(file)) == "cluster"
                # The generated array manifests of the single decisions (test list 6, SD14), in
                # experiments/configs/gp/decisions/<set>/cluster/ only.
                @test !isempty(withenv(() -> call_sandbox(array, :read_array_manifest, file, root), TEST_GIT_ENV...).members)
                push!(array_manifests, relpath(file, root))
                continue
            elseif startswith(basename(file), "decisions_") || occursin(joinpath("configs", "gp", "decisions", ""), file)
                @test gp_decisions_loaded && call_sandbox(gp_decisions, :decisions_settings, config, root) isa NamedTuple
                # Beyond smoke, the states file is the committed one (tracked by git).
                if get(config, "purpose", "") != "smoke"
                    states = config["inputs"]["states"]
                    @test withenv(() -> success(pipeline(`git -C $root ls-files --error-unmatch -- $states`; stdout = devnull, stderr = devnull)), TEST_GIT_ENV...)
                end
            elseif startswith(basename(file), "fit_")
                @test call_sandbox(gp_fit, :gp_fit_settings, config) isa NamedTuple
            elseif startswith(basename(file), "selection_")
                @test call_sandbox(gp_selection, :selection_settings, config) isa NamedTuple
            elseif startswith(basename(file), "evaluate_")
                @test call_sandbox(gp_evaluate, :evaluate_settings, config) isa NamedTuple
            elseif startswith(basename(file), "learning_figure_")
                # The figure data of the learning curves (plan Sec. 7, Figure; LF4).
                @test call_sandbox(gp_figure, :figure_settings, config) isa NamedTuple
            elseif startswith(basename(file), "learning_")
                @test call_sandbox(gp_learning, :learning_settings, config) isa NamedTuple
            elseif startswith(basename(file), "timing_")
                @test call_sandbox(gp_timing, :timing_settings, config) isa NamedTuple
            elseif startswith(basename(file), "onecycle_")
                @test call_sandbox(gp_onecycle, :onecycle_settings, config) isa NamedTuple
            else
                @test all(k -> config[k] isa AbstractVector, ("fitting", "test", "validation"))
            end
            push!(gp_configs, relpath(file, root))
            continue
        end
        if startswith(basename(file), "predict_timing")
            @test call_sandbox(predict_timing, :timing_settings, config) isa NamedTuple
            push!(predict_timing_configs, relpath(file, root))
            continue
        end
        # Before the W21b branch below, whose prefix "decision_timing" these share.
        if startswith(basename(file), "decision_timing_report")
            @test call_sandbox(decision_timing_report, :report_settings, config) isa NamedTuple
            push!(decision_timing_report_configs, relpath(file, root))
            continue
        end
        if startswith(basename(file), "mpc_predictions")
            @test call_sandbox(mpc_predictions, :prediction_settings, config) isa NamedTuple
            push!(mpc_prediction_configs, relpath(file, root))
            continue
        end
        if startswith(basename(file), "gp_dataset_report")
            @test call_sandbox(gp_report, :report_settings, config) isa NamedTuple
            push!(gp_configs, relpath(file, root))
            continue
        end
        if startswith(basename(file), "mpc_training_report")
            push!(mpc_report_configs, relpath(file, root))
            runs_root = mktempdir()
            for run in config["runs"], machine in ("mac", "cluster")
                haskey(run, machine) && mkpath(joinpath(runs_root, run[machine]))
            end
            @test call_sandbox(mpc_report, :report_settings, config, runs_root, root) isa NamedTuple
            continue
        end
        if startswith(basename(file), "controller_step_report")
            push!(controller_step_report_configs, relpath(file, root))
            @test call_sandbox(controller_step_report, :report_settings, config) isa NamedTuple
            continue
        end
        if startswith(basename(file), "plant_reference_report")
            push!(plant_reference_report_configs, relpath(file, root))
            @test call_sandbox(plant_reference_report, :report_settings, config) isa NamedTuple
            continue
        end
        if startswith(basename(file), "input_authority_report")
            push!(input_authority_report_configs, relpath(file, root))
            @test call_sandbox(input_authority_report, :report_settings, config) isa NamedTuple
            continue
        end
        if startswith(basename(file), "onecycle_gains")
            push!(onecycle_configs, relpath(file, root))
            @test call_sandbox(onecycle_gains, :onecycle_settings, config) isa NamedTuple
            continue
        end
        pr2_name = findfirst(name -> startswith(basename(file), name), collect(keys(pr2_reports)))
        if pr2_name !== nothing
            name = collect(keys(pr2_reports))[pr2_name]
            push!(pr2_report_configs, relpath(file, root))
            @test call_sandbox(pr2_reports[name], :report_settings, config) isa NamedTuple
            continue
        end
        if startswith(basename(file), "realtime_check_report")
            push!(realtime_check_report_configs, relpath(file, root))
            # The kept config names its batches once the runs exist; until then they are
            # "pending", refused, and the rest of the config is checked with named IDs.
            if "pending" in values(config["batches"])
                @test_throws ArgumentError call_sandbox(realtime_check_report, :report_settings, config)
                named = merge(config, Dict("batches" => Dict("mac" => "batch_named", "cluster" => "array_check_named")))
                @test call_sandbox(realtime_check_report, :report_settings, named) isa NamedTuple
            else
                @test call_sandbox(realtime_check_report, :report_settings, config) isa NamedTuple
            end
            continue
        end
        if startswith(basename(file), "map_interpolation_report")
            push!(map_interpolation_report_configs, relpath(file, root))
            # The kept config names its batch once the batch has run; until then its batch ID is
            # "pending", refused, and the rest of the config is checked with any other ID.
            if config["batch"]["id"] == "pending"
                @test_throws ArgumentError call_sandbox(map_interpolation_report, :report_settings, config)
                named = merge(config, Dict("batch" => Dict("id" => "batch_named")))
                @test call_sandbox(map_interpolation_report, :report_settings, named) isa NamedTuple
            else
                @test call_sandbox(map_interpolation_report, :report_settings, config) isa NamedTuple
            end
            continue
        end
        if startswith(basename(file), "closed_loop_report")
            push!(closed_loop_report_configs, relpath(file, root))
            runs_root = mktempdir()
            foreach(run -> mkpath(joinpath(runs_root, run["directory"])), config["runs"])
            # The [inputs] that live in the results root or on one machine are fabricated as
            # the runs are; an absolute path (the backup log) is pointed at a temporary file.
            inputs = get(config, "inputs", Dict{String, Any}())
            if haskey(inputs, "array_check")
                mkpath(joinpath(runs_root, inputs["array_check"]))
            end
            if haskey(inputs, "timed_budget_run")
                timed = mkpath(joinpath(runs_root, inputs["timed_budget_run"]))
                write(joinpath(timed, "config.toml"), "[controller.search]\nmax_evaluations = 1\n")
            end
            for name in ("sacct_export", "backup_log")
                haskey(inputs, name) || continue
                if isabspath(inputs[name])
                    inputs[name] = touch(joinpath(mktempdir(), basename(inputs[name])))
                else
                    touch(joinpath(mkpath(dirname(joinpath(runs_root, inputs[name]))), basename(inputs[name])))
                end
            end
            @test call_sandbox(closed_loop_report, :report_settings, config, runs_root, root) isa NamedTuple
            continue
        end
        if haskey(config, "phases")
            # batch_plan runs git on each member path: in the isolated git environment of
            # test/runs.jl, as in PF15, so that variables a git hook sets do not redirect it.
            @test launcher_loaded && !isempty(withenv(() -> call_sandbox(launcher, :batch_plan, config, root), TEST_GIT_ENV...))
            push!(batch_configs, relpath(file, root))
            continue
        end
        if haskey(config, "job") && haskey(config, "members")
            manifest = withenv(() -> call_sandbox(array, :read_array_manifest, file, root), TEST_GIT_ENV...)
            @test !isempty(manifest.members)
            push!(array_manifests, relpath(file, root))
            continue
        end
        if occursin(joinpath("x1", "run_list"), file)
            push!(run_lists, relpath(file, root))
            @test !isempty(in_script(report, :x1_run_settings, config))
            continue
        end
        if occursin(joinpath("configs", "ukf_noise", ""), file)
            if basename(file) == "smoke_fig3.toml"
                @test call_sandbox(ukf_noise, :read_fig3, file) isa NamedTuple
            elseif basename(file) == "smoke_closed_loop.toml"
                @test closed_loop_loaded && call_sandbox(closed_loop, :closed_loop_settings, config).estimator === :ukf
            else
                @test !isempty(config["plants"]) && all(plant -> plant["name"] isa AbstractString, config["plants"])
            end
            push!(ukf_gate_configs, relpath(file, root))
            continue
        end
        if startswith(basename(file), "ukf_noise") || startswith(basename(file), "d033_check")
            script, reader = startswith(basename(file), "ukf_noise") ? (ukf_noise, :noise_settings) : (d033_check, :d033_settings)
            refused = try
                call_sandbox(script, reader, config, mktempdir(), root)
                nothing
            catch caught
                caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
            end
            @test refused !== nothing && occursin("source_run", refused) && occursin(config["source_run"], refused)
            push!(ukf_gate_configs, relpath(file, root))
            continue
        end
        @test CO2CaptureAdsorptionModels.config_seed(config) isa Int
        @test call(:execution_settings, config) isa NamedTuple
        if haskey(config, "omega")
            push!(omega_configs, relpath(file, root))
            @test call_sandbox(omega, :omega_settings, config) isa NamedTuple
            continue
        end
        if startswith(basename(file), "input_authority_steady")
            push!(input_authority_steady_configs, relpath(file, root))
            @test withenv(() -> call_sandbox(input_authority_steady, :steady_settings, config), TEST_GIT_ENV...) isa NamedTuple
            continue
        end
        if haskey(config, "cell")
            push!(iso_purity_configs, relpath(file, root))
            @test call_sandbox(iso_purity, :cell_settings, config) isa NamedTuple
            @test call(:case_parameters, config) isa Haghpanah2013Parameters
            @test call(:config_departures, config) isa AbstractVector
            continue
        end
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
        if startswith(basename(file), "closed_loop")
            @test closed_loop_loaded && call_sandbox(closed_loop, :closed_loop_settings, config) isa NamedTuple
            continue
        end
        if startswith(basename(file), "decision_timing")
            @test decision_timing_loaded && call_sandbox(decision_timing, :decision_timing_settings, config, root) isa NamedTuple
            continue
        end
        if startswith(basename(file), "mpc_training")
            push!(mpc_configs, relpath(file, root))
            @test mpc_loaded && call_sandbox(mpc, :mpc_training_settings, config) isa NamedTuple
            continue
        end
        # The Ward and Pini comparison reads runs, not a case: checked by its own settings.
        if startswith(basename(file), "ward2022_comparison")
            push!(ward2022_configs, relpath(file, root))
            @test call_sandbox(ward2022, :comparison_settings, config, root) isa NamedTuple
            continue
        end
        # The Mocca reference run runs Mocca's own setup, not a case: checked by its own settings
        # (docs/plans/mocca-reference-run.md).
        if startswith(basename(file), "mocca_reference")
            push!(mocca_reference_configs, relpath(file, root))
            @test call_sandbox(mocca_reference, :breakthrough_settings, config) isa NamedTuple
            @test call_sandbox(mocca_reference, :cycle_settings, config) isa NamedTuple
            continue
        end
        haskey(config, "case") && @test call(:case_parameters, config) isa Haghpanah2013Parameters
        haskey(config, "departures") && @test call(:config_departures, config) isa AbstractVector
        # Each config is read by one script, known by the tables it holds, and checked by
        # that script's checks below.
        readers = String[]
        # A [css] config also has [numerics]: it is css_cycle.jl's, not cycle.jl's.
        haskey(config, "css") && push!(readers, "css_cycle")
        (haskey(config, "numerics") && !haskey(config, "css")) && push!(readers, "cycle or breakthrough")
        (haskey(config, "cycle") || haskey(config, "breakthrough")) && push!(readers, "profile")
        haskey(config, "discretisation") && push!(readers, "css_cost_probe")
        haskey(config, "report") && push!(readers, "throughput_report")
        haskey(get(config, "inputs", Dict()), "observable_map") && push!(readers, "x1_report")
        @test length(readers) == 1
        if "profile" in readers
            p, _ = call(:apply_departures, call(:case_parameters, config), call(:config_departures, config))
            @test !isempty(in_script(profile, :profile_cases, config, p))
        end
        "css_cost_probe" in readers && @test in_script(probe, :probe_settings, config) isa NamedTuple
        if "css_cycle" in readers
            push!(css_configs, relpath(file, root))
            @test in_script(css_cycle, :css_cycle_settings, config) isa NamedTuple
        end
        if "x1_report" in readers
            push!(x1_report_configs, relpath(file, root))
            @test in_script(x1_report, :x1_report_settings, config, root) isa NamedTuple
        end
        if "throughput_report" in readers
            @test !isempty(in_script(report, :x1_run_settings, config))
            # The report config lists batch run IDs that exist only in the results root
            # (amended 2026-12-03, question 7): in an empty root it is refused, naming the
            # batch.toml it lacks; in a synthetic root with a batch.toml for each listed
            # ID it passes the script's checks as committed, memory_fraction included.
            refused = try
                in_script(report, :report_settings, config, mktempdir(), root)
                nothing
            catch caught
                caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
            end
            @test refused !== nothing && occursin("batch.toml", refused) && occursin(first(config["report"]["batches"]), refused)
            batches_root = mktempdir()
            for id in config["report"]["batches"]
                mkpath(joinpath(batches_root, id))
                write(joinpath(batches_root, id, "batch.toml"), "")
            end
            @test in_script(report, :report_settings, config, batches_root, root) isa NamedTuple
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
    @test mocca_reference_configs == joinpath.("experiments", "configs", ["mocca_reference.toml", "mocca_reference_smoke.toml"])
    @test mpc_configs == joinpath.("experiments", "configs", ["mpc_training_mismatch_smoke.toml", "mpc_training_smoke.toml"])
    # The smoke config, the W19 pilot's set and the W19 official set (MPC plan Sec. 2.15): their
    # configs, one-member batch files and manifests. The official set's labels are the launch's
    # members, from the committed launch manifest by the launcher's rule <config stem>-r<replicate>.
    prediction_pilot = joinpath("experiments", "configs", "mpc_predictions", "pilot")
    prediction_labels = ["mpc_train_launch_test_r1-r1", "mpc_train_launch_training_r1-r1"]
    prediction_official = joinpath("experiments", "configs", "mpc_predictions", "official")
    # The no_correction pilot (plan Sec. 4, W19 no-correction pass rows): the pilot's labels;
    # the no_correction official set (rows of 2026-12-31): the official set's labels.
    prediction_open = joinpath("experiments", "configs", "mpc_predictions", "pilot_no_correction")
    prediction_official_open = joinpath("experiments", "configs", "mpc_predictions", "official_no_correction")
    launch_manifest = TOML.parsefile(joinpath(root, "experiments", "configs", "mpc_training", "launch", "cluster", "mpc_training_launch.toml"))
    official_labels = ["$(splitext(basename(m["config"]))[1])-r$k" for m in launch_manifest["members"] for k in 1:m["replicates"]]
    @test mpc_prediction_configs == [
        sort!(joinpath.(prediction_official, ["mpc_predictions_official_$label.toml" for label in official_labels]));
        sort!(joinpath.(prediction_official_open, ["mpc_predictions_official_no_correction_$label.toml" for label in official_labels]));
        joinpath.(prediction_pilot, ["mpc_predictions_pilot_$label.toml" for label in prediction_labels]);
        joinpath.(prediction_open, ["mpc_predictions_pilot_no_correction_$label.toml" for label in prediction_labels]);
        joinpath("experiments", "configs", "mpc_predictions_smoke.toml")
    ]
    @test mpc_prediction_generated["batches"] == [
        sort!(joinpath.(prediction_official, "batch", ["sources_official_$label.toml" for label in official_labels]));
        sort!(joinpath.(prediction_official_open, "batch", ["sources_official_no_correction_$label.toml" for label in official_labels]));
        joinpath.(prediction_pilot, "batch", ["sources_pilot_$label.toml" for label in prediction_labels]);
        joinpath.(prediction_open, "batch", ["sources_pilot_no_correction_$label.toml" for label in prediction_labels])
    ]
    @test mpc_prediction_generated["manifests"] == [
        joinpath(prediction_official, "cluster", "mpc_predictions_official.toml"),
        joinpath(prediction_official_open, "cluster", "mpc_predictions_official_no_correction.toml"),
        joinpath(prediction_pilot, "cluster", "mpc_predictions_pilot.toml"),
        joinpath(prediction_open, "cluster", "mpc_predictions_pilot_no_correction.toml"),
    ]
    # The boundary effect's six-run config, its smoke config and its sources.toml.
    @test boundary_effect_checked["configs"] == joinpath.("experiments", "configs", ["boundary_effect.toml", "boundary_effect_smoke.toml"])
    @test boundary_effect_checked["batches"] == [joinpath("experiments", "configs", "boundary_effect", "sources.toml")]
    # The smoke config only: the kept run's config waits for the user's criterion (W21).
    @test predict_timing_configs == [joinpath("experiments", "configs", "predict_timing_smoke.toml")]
    # W39: the main and confirmation templates, the 12 s batch's config (user, 2026-12-30)
    # and the smoke config (CL53).
    @test decision_timing_report_configs == joinpath.(
        "experiments", "configs",
        ["decision_timing_report.toml", "decision_timing_report_12s.toml", "decision_timing_report_confirmation.toml", "decision_timing_report_smoke.toml"],
    )
    # Item 7b's B1 draws, read from the plant-reference tool's input (its [b1] plants), and
    # RF1 (f)'s closed form of a draw's member count from files (7b PR A2).
    plant_reference_input = TOML.parsefile(joinpath(root, "tools", "plant_reference_design.toml"))
    b1_plants = String.(plant_reference_input["b1"]["plants"])
    b1_members_per_draw = length(TOML.parsefile(joinpath(root, plant_reference_input["design"]))["feed"]["y_table"]) *
        plant_reference_input["cell"]["P_I_levels"]
    # The smoke array and the MPC report's sized manifests, committed as written (MPC plan
    # Sec. 2.13): the rehearsal's from mpc_training_report_rehearsal.toml, the launch's from
    # mpc_training_report_rehearsal_runs.toml (decision of 2026-12-16).
    @test array_manifests == [
        # The M2-M4 headline fits (PSE GP plan Sec. 11.9, RR3), the M3, M4 reruns (Sec. 11.11, HF5),
        # the full-state M3 and M4 fits from the M1 and M2 fits (Sec. 11.17, NS7) and the
        # no-correction fits (Sec. 11.14, NC11), the 3-thread reruns of M4 Pu fits (Sec. 11.18, PS5, PS7)
        # and array_check's retry manifest for member 81 of the kept single decisions, part 1
        # (README "Resubmitting failed members"; 2027-01-01).
        joinpath.("experiments", "configs", "cluster", ["gp_fit_m234_full_state.toml", "gp_fit_m234_no_correction.toml", "gp_fit_m34_full_state.toml", "gp_fit_m34_nested_full_state.toml", "gp_fit_m4_nc_nested.toml", "gp_fit_m4_pu_reruns_threads3.toml", "gp_fit_m4_pu_threads3.toml", "gp_single_decisions_kept_full_state_1_retry1.toml", "mpc_training_launch_sized.toml", "mpc_training_rehearsal_sized.toml", "smoke.toml"]);
        # The single decisions' manifests: part 1 of the kept array under full state knowledge,
        # 100 members (test list 13, K3, amended 2026-12-31), and the pilot's (test list 6, SD1
        # PF17 and SD14; B8 of the PR 2 design).
        joinpath("experiments", "configs", "gp", "decisions", "kept_full_state_1", "cluster", "gp_single_decisions_kept_full_state_1.toml");
        joinpath("experiments", "configs", "gp", "decisions", "pilot", "cluster", "gp_single_decisions_pilot.toml");
        joinpath("experiments", "configs", "iso_purity", "cluster", "iso_purity_c2a.toml");
        joinpath.("experiments", "configs", "omega", "cluster", ["omega_c1.toml", "omega_c2b.toml", "omega_c2b_d.toml"]);
        # Item 7b's nominal plant-reference array (official-runs tests RF3 (b); 7b PR A, decision 8 of 2026-12-31)
        # and B1's array per draw of the input's [b1] plants, in path order (RF3 (d); 7b PR A2).
        joinpath.("experiments", "configs", "plant_reference", "cluster", ["plant_reference.toml"; sort(["plant_reference_b1_$plant.toml" for plant in b1_plants])])
    ]
    # Test list 13, K3: the kept part-1 manifest has one task per member config, in member order.
    kept_1 = joinpath(root, "experiments", "configs", "gp", "decisions", "kept_full_state_1", "cluster", "gp_single_decisions_kept_full_state_1.toml")
    @test [m["config"] for m in TOML.parsefile(kept_1)["members"]] ==
        ["experiments/configs/gp/decisions/kept_full_state_1/decisions_kept_full_state_1_$(lpad(k, 3, '0')).toml" for k in 1:100]
    # Item 6: the smoke config, the 280 run configs of C1, the 240 of C2b and the 240 of C2b_d
    # (Option D, plan Sec. 3.6 amended 2026-12-20), and the tool's data.
    @test joinpath("experiments", "configs", "omega_pulse_smoke.toml") in omega_configs
    @test count(file -> occursin(joinpath("omega", "c1", ""), file), omega_configs) == 280
    @test count(file -> occursin(joinpath("omega", "c2b", ""), file), omega_configs) == 240
    @test count(file -> occursin(joinpath("omega", "c2b_d", ""), file), omega_configs) == 240
    @test omega_data == joinpath.("experiments", "configs", "omega", ["nodes.toml", "projection.toml", "projection_c2b_d.toml"])
    # Item 2 (plan Sec. 6.2): the 12 generated B configs, the A config and the steady smoke
    # config, the batch of A and B, and the report's smoke config.
    input_authority = joinpath("experiments", "configs", "input_authority")
    @test count(file -> occursin(joinpath("input_authority", "b", ""), file), omega_configs) == 12
    @test sort(input_authority_steady_configs) ==
        sort([joinpath(input_authority, "input_authority_steady.toml"), joinpath("experiments", "configs", "input_authority_steady_smoke.toml")])
    @test input_authority_report_configs == joinpath.("experiments", "configs", ["input_authority_report.toml", "input_authority_report_smoke.toml"])
    # The smoke config only: the kept 7b report config names its batch once the 7b array has run.
    @test plant_reference_report_configs == [joinpath("experiments", "configs", "plant_reference_report_smoke.toml")]
    @test joinpath(input_authority, "batch.toml") in batch_configs
    # The iso-purity cells: the smoke config, the 7a cells of C2a and item 5 (B)'s.
    @test joinpath("experiments", "configs", "iso_purity_cell_smoke.toml") in iso_purity_configs
    @test count(file -> occursin(joinpath("iso_purity", "c2a", "cell_"), file), iso_purity_configs) == 576
    @test count(file -> occursin(joinpath("iso_purity", "item5", "cell_"), file), iso_purity_configs) == 3
    # Item 7b's nominal plant-reference cells, 8 x 8 nodes x 9 P_I levels (RF1 (a)); the
    # pattern does not match the B1 draws' plant_reference/b1/<plant>/ (7b PR A2).
    @test count(file -> occursin(joinpath("plant_reference", "cell_"), file), iso_purity_configs) == 576
    # B1's cells per draw of the input's [b1] plants: RF1 (f)'s closed form, the on-relation
    # load points of the launch design's [feed] x the input's P_I levels (7b PR A2).
    for plant in b1_plants
        @test count(file -> occursin(joinpath("plant_reference", "b1", plant, "cell_"), file), iso_purity_configs) == b1_members_per_draw
    end
    # The plant grid convergence report (docs/plans/mpc-plant-grid-convergence.md) and item 1's
    # Table 6 report (docs/plans/mpc-official-runs.md Sec. 6.1; T6-5) also run on x1_report.jl.
    @test x1_report_configs == joinpath.(
        "experiments", "configs", ["plant_convergence_report.toml", "table6_report.toml", "x1_report.toml", "x1_report_smoke.toml"],
    )
    @test ward2022_configs == joinpath.("experiments", "configs", ["ward2022_comparison.toml", "ward2022_comparison_smoke.toml"])
    @test ukf_gate_configs == sort!(
        joinpath.(
            "experiments", "configs",
            [
                "d033_check.toml", "d033_check_smoke.toml", "ukf_noise.toml", "ukf_noise_smoke.toml",
                joinpath.("ukf_noise", ["smoke_closed_loop.toml", "smoke_design.toml", "smoke_fig3.toml", "smoke_run_list.toml"])...,
            ],
        ),
    )
    # EB23: every generated X1 config and the K7 probes were among those checked. No X1 batch
    # is committed: the throughput report writes them into its run directory (M4).
    x1 = joinpath(configs_directory, "x1")
    x1_files = String[]
    for (path, _, names) in walkdir(x1)
        append!(x1_files, relpath.(joinpath.(path, filter(endswith(".toml"), names)), root))
    end
    @test !isempty(x1_files) && issubset(x1_files, relpath.(files, root))
    @test !any(file -> occursin(joinpath("x1", "batches"), file), x1_files)
    newton_configs = filter(file -> occursin("_newton_", basename(file)), x1_files)
    @test issubset(
        [joinpath.("experiments", "configs", ["css_cycle.toml", "css_cycle_smoke.toml"]); newton_configs], css_configs,
    )
    # M2: the example config caps question 14 (b)'s fallback at the plain route's 500 cycles,
    # as every X1 Newton config does (EB22); the smoke config keeps a small cap.
    example = joinpath(configs_directory, "css_cycle.toml")
    @test isfile(example) && TOML.parsefile(example)["css"]["fallback_max_cycles"] == 500
    k7_threads = ["k7_cycle_n400_dt8_t1_b1.toml", "k7_cycle_n400_dt8_t4_b1.toml", "k7_cycle_n400_dt8_t1_b10.toml"]
    k7 = joinpath.(
        "experiments", "configs", "benchmark",
        [
            "k7_breakthrough_n800_dt8.toml", "k7_css_probe_n400_dt8_pl0.07bar.toml", "k7_cycle_n400_dt8.toml", "k7_cycle_n50_dt8.toml",
            k7_threads...,
        ],
    )
    @test issubset(k7, relpath.(files, root))
    k7_batch = joinpath("experiments", "configs", "benchmark", "batches", "k7_probes.toml")
    @test k7_batch in batch_configs
    @testset "M5: K7 thread-invariance probes are the N = 400 cycle probe at one cycle, at (1, 1), (4, 1), (1, 10) [X1 plan, M5; as K6]" begin
        # The K7 batch runs every K7 config, the Newton probe at Mocca's defaults among them,
        # and the thread probes through cycle.jl, in K6's order.
        members = batch_members(joinpath(root, k7_batch))
        @test sort!(last.(members)) == sort(k7)
        threads_in_batch = filter(m -> basename(last(m)) in k7_threads, members)
        @test basename.(last.(threads_in_batch)) == k7_threads
        @test all(==(joinpath("experiments", "cycle.jl")) ∘ first, threads_in_batch)
        benchmark_config = (name::AbstractString) -> TOML.parsefile(joinpath(benchmark, name))
        without_execution = (config::AbstractDict) -> filter(entry -> entry.first != "execution", config)
        one_cycle = without_execution(benchmark_config("k7_cycle_n400_dt8.toml"))
        one_cycle["numerics"] = merge(one_cycle["numerics"], Dict("cycles" => 1))
        probes = benchmark_config.(k7_threads)
        # The throughput report compares by SHA-256 the outputs of members whose script and
        # config without [execution] agree (output_sha256_rows), so the three must agree.
        @test all(==(one_cycle) ∘ without_execution, probes)
        @test [(p["execution"]["julia_threads"], p["execution"]["blas_threads"]) for p in probes] == [(1, 1), (4, 1), (1, 10)]
    end
    @test run_lists == [joinpath("experiments", "configs", "x1", "run_list", "x1_runs.toml")]
    # W12 and W15 of the MPC plan: the generated configs of the pilot, the launch (question
    # 20) and the rehearsal (Sec. 2.12; TD1, RH2 check each against its design file), each
    # set with one batch, its manifests and one run list; the report configs, the rehearsal's
    # writing the rehearsal's job from the pilot runs.
    # Test list 6 (Sec. 11.6, Files; B8 of the PR 2 design): the generated pilot set, the
    # report's smoke config, the smoke and timing configs. Test list 13 (Sec. 11.13, K2,
    # amended 2026-12-31): part 1 of the kept array, 1000 states in slices of 10, members
    # numbered to three digits by the member-config tool.
    @test gp_configs == joinpath.(
        "experiments", "configs",
        [
            [joinpath("gp", "decisions", "kept_full_state_1", "decisions_kept_full_state_1_$(lpad(k, 3, '0')).toml") for k in 1:100]...,
            joinpath("gp", "decisions", "pilot", "decisions_pilot_1.toml"), joinpath("gp", "decisions", "pilot", "decisions_pilot_2.toml"),
            joinpath("gp", "decisions_report_smoke.toml"), joinpath("gp", "decisions_smoke.toml"), joinpath("gp", "decisions_timing.toml"),
            joinpath("gp", "evaluate_M1_Pu.toml"), joinpath("gp", "evaluate_M1_Re.toml"), joinpath("gp", "evaluate_M1_beta.toml"),
            joinpath("gp", "evaluate_M2_Pu.toml"), joinpath("gp", "evaluate_smoke.toml"), joinpath("gp", "fit_M1_Pu.toml"), joinpath("gp", "fit_M1_Re.toml"), joinpath("gp", "fit_M1_beta.toml"),
            joinpath("gp", "fit_M2_Pu.toml"), joinpath("gp", "fit_M2_Re.toml"), joinpath("gp", "fit_M2_beta.toml"), joinpath("gp", "fit_M2_no_correction_Pu.toml"), joinpath("gp", "fit_M2_no_correction_Re.toml"), joinpath("gp", "fit_M2_no_correction_beta.toml"), joinpath("gp", "fit_M3_Pu.toml"), joinpath("gp", "fit_M3_Re.toml"), joinpath("gp", "fit_M3_beta.toml"), joinpath("gp", "fit_M3_from_M1_Pu.toml"), joinpath("gp", "fit_M3_from_M1_Re.toml"), joinpath("gp", "fit_M3_from_M1_beta.toml"), joinpath("gp", "fit_M3_no_correction_Pu.toml"), joinpath("gp", "fit_M3_no_correction_Re.toml"), joinpath("gp", "fit_M3_no_correction_beta.toml"), joinpath("gp", "fit_M3_no_correction_from_M1_Pu.toml"), joinpath("gp", "fit_M3_no_correction_from_M1_Re.toml"), joinpath("gp", "fit_M3_no_correction_from_M1_beta.toml"), joinpath("gp", "fit_M4_Pu.toml"), joinpath("gp", "fit_M4_Pu_threads3.toml"), joinpath("gp", "fit_M4_Re.toml"), joinpath("gp", "fit_M4_beta.toml"), joinpath("gp", "fit_M4_from_M2_Pu.toml"), joinpath("gp", "fit_M4_from_M2_Pu_threads3.toml"), joinpath("gp", "fit_M4_from_M2_Re.toml"), joinpath("gp", "fit_M4_from_M2_beta.toml"), joinpath("gp", "fit_M4_no_correction_Pu.toml"), joinpath("gp", "fit_M4_no_correction_Pu_threads3.toml"), joinpath("gp", "fit_M4_no_correction_Re.toml"), joinpath("gp", "fit_M4_no_correction_beta.toml"), joinpath("gp", "fit_M4_no_correction_from_M2_Pu.toml"), joinpath("gp", "fit_M4_no_correction_from_M2_Re.toml"), joinpath("gp", "fit_M4_no_correction_from_M2_beta.toml"), joinpath("gp", "fit_M4_no_correction_nested_Pu.toml"),
            joinpath("gp", "fit_smoke.toml"), joinpath("gp", "gate_report_smoke.toml"), joinpath("gp", "learning_M1_Pu.toml"), joinpath("gp", "learning_M1_Re.toml"),
            joinpath("gp", "learning_M1_beta.toml"), joinpath("gp", "learning_check_cold_M1_Pu.toml"),
            joinpath("gp", "learning_check_cold_M1_Re.toml"), joinpath("gp", "learning_check_cold_M1_beta.toml"),
            joinpath("gp", "learning_check_warm_M1_Pu.toml"), joinpath("gp", "learning_check_warm_M1_Re.toml"),
            joinpath("gp", "learning_check_warm_M1_beta.toml"), joinpath("gp", "learning_figure_M1.toml"), joinpath("gp", "learning_figure_smoke.toml"),
            joinpath("gp", "learning_pilot_cold_Pu.toml"), joinpath("gp", "learning_pilot_warm_Pu.toml"),
            joinpath("gp", "learning_smoke.toml"), joinpath("gp", "onecycle_M1.toml"), joinpath("gp", "onecycle_smoke.toml"),
            joinpath("gp", "selection_Pu.toml"), joinpath("gp", "selection_Re.toml"),
            joinpath("gp", "selection_beta.toml"), joinpath("gp", "selection_smoke.toml"), joinpath("gp", "split.toml"),
            joinpath("gp", "timing_M1.toml"), joinpath("gp", "timing_smoke.toml"),
            "gp_dataset_report.toml", "gp_dataset_report_smoke.toml",
        ],
    )
    @test mpc_report_configs == joinpath.(
        "experiments", "configs",
        [
            "mpc_training_report.toml", "mpc_training_report_rehearsal.toml", "mpc_training_report_rehearsal_runs.toml",
            "mpc_training_report_smoke.toml",
        ],
    )
    # W29 of the closed-loop plan: the pilot report configs of phase A, phase B (PR B item B12)
    # and phase B's check run r12, and the smoke config.
    @test closed_loop_report_configs == joinpath.(
        "experiments", "configs",
        ["closed_loop_report.toml", "closed_loop_report_phase_b.toml", "closed_loop_report_phase_b_check.toml", "closed_loop_report_smoke.toml"],
    )
    # W28 of the closed-loop plan: the generated sets of phase A (pilot; with the Mac batch and
    # W21b's config), phase B (PR B item B10; cluster runs only, so no batch file) and phase B's
    # check run r12 (user, 2026-12-23; cluster only).
    pilot_set = joinpath("experiments", "configs", "closed_loop", "pilot")
    # The Mac validation of the real-time design (amendment 2, W44; 2026-12-31): each of two
    # January draws measured on the Mac and drawn on the cluster.
    realtime_set = joinpath("experiments", "configs", "closed_loop", "realtime_check")
    realtime_configs = joinpath.(
        realtime_set, sort(["closed_loop_realtime_check_r4_$(d)_fs_$m.toml" for d in ("nominal_s1", "severe5_s2") for m in ("drawn", "measured")]),
    )
    phase_b_set = joinpath("experiments", "configs", "closed_loop", "phase_b")
    check_set = joinpath("experiments", "configs", "closed_loop", "phase_b_check")
    # W38 of the closed-loop plan: W21c's timing batch (fifteen configurations, the UKF members
    # of row 11a and the profile), the 10 s fallback's confirmation members with one batch per
    # worker count, and the smoke set.
    w21c_set = joinpath("experiments", "configs", "closed_loop", "w21c")
    fallback_set = joinpath("experiments", "configs", "closed_loop", "w21c_fallback")
    smoke_set = joinpath("experiments", "configs", "closed_loop", "w21c_smoke")
    # The 12 s confirmation batch of the January search at 4 workers (user, 2026-12-30).
    set_12s = joinpath("experiments", "configs", "closed_loop", "w21c_12s")
    # The UKF gate's sets (filter plan question 6, UF27-UF32): 5 + 30 and 5 + 10 cycles, each
    # a UKF run and its NoCorrection twin, cluster only.
    gate_sets = [joinpath("experiments", "configs", "closed_loop", set) for set in ("ukf_gate", "ukf_gate_short")]
    workers = (1, 2, 4, 8, 10)
    # The January set (January plan Sec. 6.1, C1 and C5, 2026-12-31): its members are the run
    # list's (JC7 counts them), one manifest per block.
    january_set = joinpath("experiments", "configs", "closed_loop", "january")
    january_runs = TOML.parsefile(joinpath(root, january_set, "run_list.toml"))
    january_configs = joinpath.(january_set, sort!(["$(run["stem"]).toml" for run in january_runs["runs"]]))
    @test length(january_configs) == 105
    january_manifests = joinpath.(january_set, "cluster", sort!(["closed_loop_january_$(block["name"]).toml" for block in january_runs["blocks"]]))
    @test closed_loop_generated["configs"] == [
        january_configs;
        joinpath.(phase_b_set, sort(["closed_loop_phase_b_$r.toml" for r in ("r1", "r3", "r4", "r8", "r9", "r10", "r11")]));
        joinpath(check_set, "closed_loop_phase_b_check_r12.toml");
        joinpath.(pilot_set, ["closed_loop_pilot_$r.toml" for r in ("r2", "r5", "r6", "r7")]);
        realtime_configs;
        [joinpath(set, "closed_loop_$(basename(set))_$e.toml") for set in gate_sets for e in ("no_correction", "ukf")];
        joinpath.(w21c_set, sort(["w21c_$(s)_w$w.toml" for s in ("current_b4", "current_b8", "ukf_b4", "variant_b10") for w in workers]));
        joinpath.(set_12s, ["w21c_12s_current_b4_w1.toml", "w21c_12s_current_b4_w4.toml"]);
        joinpath.(fallback_set, sort(["w21c_fallback_current_b4_w$w.toml" for w in workers]));
        joinpath.(smoke_set, ["w21c_smoke_current_b2_w1.toml", "w21c_smoke_current_b2_w2.toml"])
    ]
    @test closed_loop_generated["decision_timing"] == [joinpath(pilot_set, "decision_timing_pilot.toml")]
    @test closed_loop_generated["predict_timing"] == [joinpath(w21c_set, "w21c_profile.toml")]
    @test closed_loop_generated["batches"] == [
        joinpath(pilot_set, "batch", "closed_loop_pilot.toml");
        joinpath(realtime_set, "batch", "closed_loop_realtime_check.toml");
        joinpath(w21c_set, "batch", "closed_loop_w21c.toml");
        joinpath(set_12s, "batch", "closed_loop_w21c_12s.toml");
        joinpath.(fallback_set, "batch", sort(["closed_loop_w21c_fallback_w$w.toml" for w in workers]));
        joinpath(smoke_set, "batch", "closed_loop_w21c_smoke.toml")
    ]
    @test closed_loop_generated["manifests"] == [
        january_manifests;
        joinpath(phase_b_set, "cluster", "closed_loop_phase_b.toml");
        joinpath(check_set, "cluster", "closed_loop_phase_b_check.toml");
        joinpath(pilot_set, "cluster", "closed_loop_pilot.toml");
        joinpath(realtime_set, "cluster", "closed_loop_realtime_check.toml");
        [joinpath(set, "cluster", "closed_loop_$(basename(set)).toml") for set in gate_sets]
    ]
    @test closed_loop_generated["run_lists"] == joinpath.(
        [january_set, phase_b_set, check_set, pilot_set, realtime_set, gate_sets..., w21c_set, set_12s, fallback_set, smoke_set], "run_list.toml",
    )
    @test sort(realtime_check_report_configs) ==
        joinpath.("experiments", "configs", ["realtime_check_report.toml", "realtime_check_report_smoke.toml"])
    @test sort(map_interpolation_report_configs) ==
        joinpath.("experiments", "configs", ["map_interpolation_report.toml", "map_interpolation_report_smoke.toml"])
    @test sort(pr2_report_configs) == joinpath.(
        "experiments", "configs",
        sort([name * suffix for name in ("omega_report", "iso_purity_report", "controller_model_report") for suffix in (".toml", "_smoke.toml")]),
    )
    # The kept config joins the smoke config once the batch has run (amendment 2026-12-26).
    @test controller_step_report_configs == [
        joinpath("experiments", "configs", "controller_step_report.toml"),
        joinpath("experiments", "configs", "controller_step_report_smoke.toml"),
    ]
    @test sort(onecycle_configs) == [
        joinpath("experiments", "configs", "onecycle_gains", "onecycle_gains_nominal.toml"),
        joinpath("experiments", "configs", "onecycle_gains_smoke.toml"),
    ]
    pilot = joinpath("experiments", "configs", "mpc_training", "pilot")
    launch = joinpath("experiments", "configs", "mpc_training", "launch")
    rehearsal = joinpath("experiments", "configs", "mpc_training", "rehearsal")
    @test all(set -> any(startswith(set), mpc_generated["configs"]), (pilot, launch, rehearsal))
    @test all(name -> startswith(name, pilot) || startswith(name, launch) || startswith(name, rehearsal), mpc_generated["configs"])
    @test mpc_generated["batches"] == [
        joinpath(launch, "batch", "mpc_training_launch.toml"), joinpath(pilot, "batch", "mpc_training_pilot.toml"),
        joinpath(rehearsal, "batch", "mpc_training_rehearsal.toml"),
    ]
    # The restarts of P4 have their own manifest, submitted after the first (MPC plan Sec. 2.12);
    # the launch has no restarts.
    @test mpc_generated["manifests"] == [
        joinpath(launch, "cluster", "mpc_training_launch.toml");
        joinpath.(pilot, "cluster", ["mpc_training_pilot.toml", "mpc_training_pilot_restart.toml"]);
        joinpath.(rehearsal, "cluster", ["mpc_training_rehearsal.toml", "mpc_training_rehearsal_restart.toml"])
    ]
    @test mpc_generated["run_lists"] == [joinpath(launch, "run_list.toml"), joinpath(pilot, "run_list.toml"), joinpath(rehearsal, "run_list.toml")]
end

@testset "RR3: the M2-M4 headline fit array runs exactly the nine fit configs, each once with one Julia and one BLAS thread, 12 GiB and 72 h per task [PSE GP plan test list 9, RR3]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    array = Module(gensym(:array_check))
    Base.include(array, joinpath(root, "experiments", "array_check.jl"))
    path = joinpath(root, "experiments", "configs", "cluster", "gp_fit_m234_full_state.toml")
    # read_array_manifest applies the array-manifest checks ([job] in whole MiB, members as
    # the launcher's); git runs in the isolated environment of test/runs.jl, as in PF17.
    manifest = withenv(() -> call_sandbox(array, :read_array_manifest, path, root), TEST_GIT_ENV...)
    expected = [normpath(joinpath(root, "experiments", "configs", "gp", "fit_$(m)_$(o).toml")) for m in ("M2", "M3", "M4") for o in ("Pu", "Re", "beta")]
    @test sort([normpath(m.config) for m in manifest.members]) == sort(expected)
    @test all(m -> m.script == normpath(joinpath(root, "experiments", "gp_fit.jl")) && m.replicate == 1, manifest.members)
    @test all(m -> m.julia_threads == 1 && m.blas_threads == 1, manifest.members)
    @test all(m -> m["replicates"] == 1, TOML.parsefile(path)["members"])
    # Plan Sec. 11.9: 12 GiB and 72 h per task (provisional).
    @test manifest.job == (; memory_bytes = 12 * 2^30, walltime_s = 72 * 3600)
end

@testset "HF5: the M3, M4 rerun array runs exactly the six fit configs, each once with one Julia and one BLAS thread [PSE GP plan test list 12, HF5]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    array = Module(gensym(:array_check))
    Base.include(array, joinpath(root, "experiments", "array_check.jl"))
    path = joinpath(root, "experiments", "configs", "cluster", "gp_fit_m34_full_state.toml")
    # The array-manifest checks of read_array_manifest, in the isolated git environment, as RR3.
    manifest = withenv(() -> call_sandbox(array, :read_array_manifest, path, root), TEST_GIT_ENV...)
    expected = [normpath(joinpath(root, "experiments", "configs", "gp", "fit_$(m)_$(o).toml")) for m in ("M3", "M4") for o in ("Pu", "Re", "beta")]
    @test length(manifest.members) == 6
    @test sort([normpath(m.config) for m in manifest.members]) == sort(expected)
    @test all(m -> m.script == normpath(joinpath(root, "experiments", "gp_fit.jl")) && m.replicate == 1, manifest.members)
    @test all(m -> m.julia_threads == 1 && m.blas_threads == 1, manifest.members)
    @test all(m -> m["replicates"] == 1, TOML.parsefile(path)["members"])
end

@testset "NS7: each fit_M3_from_M1_<output>.toml equals fit_M3_<output>.toml except [fit] start_from, the M1 fit run of evaluate_M1_<output>.toml, and each fit_M4_from_M2_<output>.toml equals fit_M4_<output>.toml except start_from, an M2 fit run of array 789672; the manifest runs exactly the six, each once with one Julia and one BLAS thread, 12 GiB and 72 h [PSE GP plan test list 17, NS7]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    gp = joinpath(root, "experiments", "configs", "gp")
    # No committed file names the M2 fits (array 789672 of gp_fit_m234_full_state.toml, commit
    # 4558006) and the fast tier reads no results/, so M4's source is checked by form: a fit run
    # of that array's commit, one per output.
    m2_sources = String[]
    for (m, s) in (("M3", "M1"), ("M4", "M2")), output in ("Pu", "Re", "beta")
        started = TOML.parsefile(joinpath(gp, "fit_$(m)_from_$(s)_$(output).toml"))
        base = TOML.parsefile(joinpath(gp, "fit_$(m)_$(output).toml"))
        @test !haskey(base["fit"], "start_from")
        if s == "M1"
            @test started["fit"]["start_from"] == TOML.parsefile(joinpath(gp, "evaluate_M1_$(output).toml"))["inputs"]["fit_run"]
        else
            @test occursin(r"^results/gp_fit_\d{8}T\d{6}\.\d{3}Z_4558006$", started["fit"]["start_from"])
            push!(m2_sources, started["fit"]["start_from"])
        end
        without = deepcopy(started)
        delete!(without["fit"], "start_from")
        @test without == base
    end
    @test allunique(m2_sources)
    array = Module(gensym(:array_check))
    Base.include(array, joinpath(root, "experiments", "array_check.jl"))
    path = joinpath(root, "experiments", "configs", "cluster", "gp_fit_m34_nested_full_state.toml")
    # The array-manifest checks of read_array_manifest, in the isolated git environment, as RR3.
    manifest = withenv(() -> call_sandbox(array, :read_array_manifest, path, root), TEST_GIT_ENV...)
    expected = [normpath(joinpath(gp, "fit_$(m)_from_$(s)_$(o).toml")) for (m, s) in (("M3", "M1"), ("M4", "M2")) for o in ("Pu", "Re", "beta")]
    @test length(manifest.members) == 6
    @test sort([normpath(m.config) for m in manifest.members]) == sort(expected)
    @test all(m -> m.script == normpath(joinpath(root, "experiments", "gp_fit.jl")) && m.replicate == 1, manifest.members)
    @test all(m -> m.julia_threads == 1 && m.blas_threads == 1, manifest.members)
    @test all(m -> m["replicates"] == 1, TOML.parsefile(path)["members"])
    # Plan Sec. 11.17: 12 GiB and 72 h per task.
    @test manifest.job == (; memory_bytes = 12 * 2^30, walltime_s = 72 * 3600)
end

@testset "PS5: fit_M4_Pu_threads3.toml equals fit_M4_Pu.toml except [execution] julia_threads = 3; its manifest runs it once, with 3 Julia threads and one BLAS thread, 20 GiB and 48 h [PSE GP plan test list 18, PS5]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    gp = joinpath(root, "experiments", "configs", "gp")
    threaded = TOML.parsefile(joinpath(gp, "fit_M4_Pu_threads3.toml"))
    base = TOML.parsefile(joinpath(gp, "fit_M4_Pu.toml"))
    @test base["execution"]["julia_threads"] == 1
    @test threaded["execution"]["julia_threads"] == 3
    without = deepcopy(threaded)
    without["execution"]["julia_threads"] = 1
    @test without == base
    array = Module(gensym(:array_check))
    Base.include(array, joinpath(root, "experiments", "array_check.jl"))
    path = joinpath(root, "experiments", "configs", "cluster", "gp_fit_m4_pu_threads3.toml")
    # The array-manifest checks of read_array_manifest, in the isolated git environment, as RR3.
    manifest = withenv(() -> call_sandbox(array, :read_array_manifest, path, root), TEST_GIT_ENV...)
    @test [normpath(m.config) for m in manifest.members] == [normpath(joinpath(gp, "fit_M4_Pu_threads3.toml"))]
    @test only(manifest.members).script == normpath(joinpath(root, "experiments", "gp_fit.jl"))
    @test only(manifest.members).replicate == 1
    @test only(manifest.members).julia_threads == 3 && only(manifest.members).blas_threads == 1
    @test only(TOML.parsefile(path)["members"])["replicates"] == 1
    # Plan Sec. 11.18: 3 starts at once at about 5 GB each, and the multi-core queue's 48 h limit.
    @test manifest.job == (; memory_bytes = 20 * 2^30, walltime_s = 48 * 3600)
end

@testset "PS7: each of fit_M4_from_M2_Pu and fit_M4_no_correction_Pu _threads3.toml equals its one-thread config except [execution] julia_threads = 3; their manifest runs exactly the two, once each, with 3 Julia threads and one BLAS thread, 20 GiB and 48 h [PSE GP plan test list 18, PS7]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    gp = joinpath(root, "experiments", "configs", "gp")
    names = ["fit_M4_from_M2_Pu", "fit_M4_no_correction_Pu"]
    for name in names
        threaded = TOML.parsefile(joinpath(gp, "$(name)_threads3.toml"))
        base = TOML.parsefile(joinpath(gp, "$(name).toml"))
        @test base["execution"]["julia_threads"] == 1
        @test threaded["execution"]["julia_threads"] == 3
        without = deepcopy(threaded)
        without["execution"]["julia_threads"] = 1
        @test without == base
    end
    array = Module(gensym(:array_check))
    Base.include(array, joinpath(root, "experiments", "array_check.jl"))
    path = joinpath(root, "experiments", "configs", "cluster", "gp_fit_m4_pu_reruns_threads3.toml")
    # The array-manifest checks of read_array_manifest, in the isolated git environment, as RR3.
    manifest = withenv(() -> call_sandbox(array, :read_array_manifest, path, root), TEST_GIT_ENV...)
    @test sort([normpath(m.config) for m in manifest.members]) == sort([normpath(joinpath(gp, "$(n)_threads3.toml")) for n in names])
    @test all(m -> m.script == normpath(joinpath(root, "experiments", "gp_fit.jl")) && m.replicate == 1, manifest.members)
    @test all(m -> m.julia_threads == 3 && m.blas_threads == 1, manifest.members)
    @test all(m -> m["replicates"] == 1, TOML.parsefile(path)["members"])
    # Plan Sec. 11.18: 3 starts at once at about 5 GB each, and the multi-core queue's 48 h limit.
    @test manifest.job == (; memory_bytes = 20 * 2^30, walltime_s = 48 * 3600)
end

@testset "NS7 (nested no correction): each fit_M4_no_correction_nested_<output>.toml is fit_M4_no_correction_<output>.toml plus start_from naming a no-correction M2 fit run (commit 4bf9eef), not the full-state M2 fit of the heuristic start; the manifest runs exactly them, once each, one Julia and one BLAS thread, 12 GiB and 72 h [PSE GP plan test list 17, NS7; Sec. 11.17 amended 2027-01-02]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    gp = joinpath(root, "experiments", "configs", "gp")
    # The no-correction M2 fits (array 845742, commit 4bf9eef) are named by no other committed
    # file and the fast tier reads no results/, so each source is checked by form.
    nested = sort(filter(f -> startswith(f, "fit_M4_no_correction_nested_"), readdir(gp)))
    @test "fit_M4_no_correction_nested_Pu.toml" in nested
    sources = String[]
    for f in nested
        o = replace(f, "fit_M4_no_correction_nested_" => "", ".toml" => "")
        started = TOML.parsefile(joinpath(gp, f))
        scratch = TOML.parsefile(joinpath(gp, "fit_M4_no_correction_$(o).toml"))
        heuristic = TOML.parsefile(joinpath(gp, "fit_M4_no_correction_from_M2_$(o).toml"))
        @test occursin(r"^results/gp_fit_\d{8}T\d{6}\.\d{3}Z_4bf9eef$", started["fit"]["start_from"])
        @test started["fit"]["start_from"] != heuristic["fit"]["start_from"]
        push!(sources, started["fit"]["start_from"])
        rest = deepcopy(started)
        delete!(rest["fit"], "start_from")
        @test rest == scratch
    end
    @test allunique(sources)
    array = Module(gensym(:array_check))
    Base.include(array, joinpath(root, "experiments", "array_check.jl"))
    path = joinpath(root, "experiments", "configs", "cluster", "gp_fit_m4_nc_nested.toml")
    # The array-manifest checks of read_array_manifest, in the isolated git environment, as RR3.
    manifest = withenv(() -> call_sandbox(array, :read_array_manifest, path, root), TEST_GIT_ENV...)
    @test sort([normpath(m.config) for m in manifest.members]) == sort([normpath(joinpath(gp, f)) for f in nested])
    @test all(m -> m.script == normpath(joinpath(root, "experiments", "gp_fit.jl")) && m.replicate == 1, manifest.members)
    @test all(m -> m.julia_threads == 1 && m.blas_threads == 1, manifest.members)
    @test all(m -> m["replicates"] == 1, TOML.parsefile(path)["members"])
    @test manifest.job == (; memory_bytes = 12 * 2^30, walltime_s = 72 * 3600)
end

@testset "NC11: the no-correction fit array runs exactly the fifteen no-correction configs, each once with one Julia and one BLAS thread, 12 GiB and 72 h per task [PSE GP plan test list 14, NC11]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    array = Module(gensym(:array_check))
    Base.include(array, joinpath(root, "experiments", "array_check.jl"))
    path = joinpath(root, "experiments", "configs", "cluster", "gp_fit_m234_no_correction.toml")
    # The array-manifest checks of read_array_manifest, in the isolated git environment, as RR3.
    manifest = withenv(() -> call_sandbox(array, :read_array_manifest, path, root), TEST_GIT_ENV...)
    names = [["fit_$(m)_no_correction_$(o)" for m in ("M2", "M3", "M4") for o in ("Pu", "Re", "beta")]; ["fit_$(m)_no_correction_from_$(s)_$(o)" for (m, s) in (("M3", "M1"), ("M4", "M2")) for o in ("Pu", "Re", "beta")]]
    expected = [normpath(joinpath(root, "experiments", "configs", "gp", "$(n).toml")) for n in names]
    @test length(manifest.members) == 15
    @test sort([normpath(m.config) for m in manifest.members]) == sort(expected)
    @test all(m -> m.script == normpath(joinpath(root, "experiments", "gp_fit.jl")) && m.replicate == 1, manifest.members)
    @test all(m -> m.julia_threads == 1 && m.blas_threads == 1, manifest.members)
    @test all(m -> m["replicates"] == 1, TOML.parsefile(path)["members"])
    # Plan Sec. 11.14: 12 GiB, 72 h per task, as the full-state fits.
    @test manifest.job == (; memory_bytes = 12 * 2^30, walltime_s = 72 * 3600)
end

@testset "NC12: each no-correction M2, M3 and M4 config is its full-state config except the state source and the physics table [PSE GP plan test list 14, NC12; question 10 (amended)]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    gp = joinpath(root, "experiments", "configs", "gp")
    for m in ("M2", "M3", "M4"), o in ("Pu", "Re", "beta")
        full = TOML.parsefile(joinpath(gp, "fit_$(m)_$(o).toml"))
        no_correction = TOML.parsefile(joinpath(gp, "fit_$(m)_no_correction_$(o).toml"))
        @test no_correction["inputs"]["state_source"] == "no_correction"
        @test startswith(no_correction["inputs"]["physics"], "results/")
        @test no_correction["inputs"]["physics"] != full["inputs"]["physics"]
        rest = config -> begin
            kept = deepcopy(config)
            delete!(kept["inputs"], "state_source")
            delete!(kept["inputs"], "physics")
            kept
        end
        @test rest(no_correction) == rest(full)
    end
end

@testset "NS7 (no correction): each no-correction fit started from a full-state fit is its from-scratch config plus start_from naming the full-state M1 or M2 fit of the same output [PSE GP plan test list 17, NS7; decision (iv)]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    gp = joinpath(root, "experiments", "configs", "gp")
    # M1's source is the fit run of its evaluation config. No committed file names the M2 fits
    # (array 789672 of gp_fit_m234_full_state.toml, commit 4558006) and the fast tier reads no
    # results/, so M2's source is checked by form: a fit run of that array's commit, one per output.
    m1 = o -> TOML.parsefile(joinpath(gp, "evaluate_M1_$(o).toml"))["inputs"]["fit_run"]
    m2_sources = String[]
    for (m, s) in (("M3", "M1"), ("M4", "M2")), o in ("Pu", "Re", "beta")
        scratch = TOML.parsefile(joinpath(gp, "fit_$(m)_no_correction_$(o).toml"))
        started = TOML.parsefile(joinpath(gp, "fit_$(m)_no_correction_from_$(s)_$(o).toml"))
        if s == "M1"
            @test started["fit"]["start_from"] == m1(o)
        else
            @test occursin(r"^results/gp_fit_\d{8}T\d{6}\.\d{3}Z_4558006$", started["fit"]["start_from"])
            push!(m2_sources, started["fit"]["start_from"])
        end
        rest = deepcopy(started)
        delete!(rest["fit"], "start_from")
        @test rest == scratch
    end
    @test allunique(m2_sources)
end
