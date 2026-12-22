# Tests CL6, CL16-CL19, CL39 and CL45 of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W27; PR B):
# the closed-loop script experiments/closed_loop.jl, its config reader and its smoke runs
# with each estimator, on the N = 10 plant and N = 5 controller of
# experiments/configs/closed_loop_smoke.toml. Runs write only under temporary results
# roots (RESULTS_ROOT).
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))
@isdefined(test_overlaps) || include(joinpath("plant", "mapping_helpers.jl"))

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
