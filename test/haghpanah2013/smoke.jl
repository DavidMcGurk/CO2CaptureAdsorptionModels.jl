# Tests S1-S2 of docs/plans/haghpanah2013-reproduction-a2-tests.md: smoke runs of
# experiments/breakthrough.jl and experiments/cycle.jl with their smoke configs, each
# included into a fresh module and run in-process with a temporary results root. The
# refusal of configs without the A2b keys, the chunked breakthrough smoke run, PF5 and
# PF6 come from docs/plans/haghpanah2013-reproduction-a2b-performance.md (W3, W4, W5,
# W7); PF5, PF6 and PF9 (d) reuse the smoke run directories, kept in SMOKE_RUNS. EB20 and
# EB21 come from docs/plans/haghpanah2013-reproduction-x1-error-budget.md (W2, W3): EB20
# runs experiments/css_cycle.jl from its smoke config and, on the same fixture, its
# Newton route with a frozen step pattern; EB21 reuses the cycle smoke run, and EB21 (b)
# runs cycle.jl's plain_cycles from a steady state, so that the D001 cycle's profiles are
# kept within a few cycles (plan decision M3).
#
# Interfaces these tests fix, where the plan names none: `timing.csv` has the columns
# of TIMING_HEADER, one row per cycle or chunk; `load_timing.toml` holds `script_start`,
# `loaded` and `built`, each `time()` in s.
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using TOML

isdefined(@__MODULE__, :haghpanah2013_fixtures) || include("fixtures.jl")
@isdefined(call_sandbox) || include("../sandbox.jl")
@isdefined(smoke_repository_files) || include("smoke_helpers.jl")

@testset "smoke_repository_files: a change in docs/plans/local is left out, a change elsewhere in the repository is not [experiments rule; tests rule]" begin
    root = mktempdir()
    mkpath(joinpath(root, "docs", "plans", "local"))
    write(joinpath(root, "docs", "plans", "local", "state.md"), "a")
    write(joinpath(root, "docs", "plans", "plan.md"), "a")
    before = smoke_repository_files(root)
    @test sort(collect(keys(before))) == [joinpath("docs", "plans", "plan.md")]
    write(joinpath(root, "docs", "plans", "local", "state.md"), "ab")
    write(joinpath(root, "docs", "plans", "local", "new.md"), "a")
    @test smoke_repository_files(root) == before
    write(joinpath(root, "docs", "plans", "plan.md"), "ab")
    @test smoke_repository_files(root) != before
end

@testset "Smoke configs as committed run with one Julia thread and one BLAS thread [A2b W7]" begin
    configs = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs")
    @testset "$file" for file in SMOKE_CONFIGS
        execution = get(TOML.parsefile(joinpath(configs, file)), "execution", Dict{String, Any}())
        @test get(execution, "julia_threads", nothing) === 1
        @test get(execution, "blas_threads", nothing) === 1
        # The session copy differs only in julia_threads.
        session = TOML.parsefile(smoke_session_config(joinpath(configs, file)))
        @test session["execution"]["julia_threads"] == Threads.nthreads()
        session["execution"]["julia_threads"] = get(execution, "julia_threads", nothing)
        @test session == TOML.parsefile(joinpath(configs, file))
    end
end

@testset "S1: breakthrough experiment runs from its smoke config, nothing written in the repository [experiments rule; decision 9]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    script = joinpath(repository, "experiments", "breakthrough.jl")
    config = smoke_session_config(joinpath(repository, "experiments", "configs", "breakthrough_smoke.toml"))
    # One chunk: chunk_duration = duration keeps the single call (A2b W5).
    numerics = TOML.parsefile(config)["numerics"]
    @test get(numerics, "chunk_duration", nothing) == numerics["duration"]
    root = mktempdir()
    before = smoke_repository_files(repository)
    directory = smoke_run(script, config, root)
    SMOKE_RUNS["breakthrough"] = directory
    SMOKE_SESSION_CONFIGS["breakthrough"] = config
    smoke_run_checks(directory, root, config)
    @test smoke_repository_files(repository) == before
end

@testset "Chunked breakthrough smoke run: experiments/breakthrough.jl runs from breakthrough_chunked_smoke.toml, nothing written in the repository [A2b W5, PF9 (d); experiments rule]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    script = joinpath(repository, "experiments", "breakthrough.jl")
    committed = joinpath(repository, "experiments", "configs", "breakthrough_chunked_smoke.toml")
    config = smoke_session_config(committed)
    # The settings of the single-chunk smoke config, except chunk_duration.
    chunked, single = TOML.parsefile.(joinpath.(dirname(committed), ["breakthrough_chunked_smoke.toml", "breakthrough_smoke.toml"]))
    @test chunked["numerics"]["chunk_duration"] < chunked["numerics"]["duration"]
    @test delete!(deepcopy(chunked["numerics"]), "chunk_duration") == delete!(deepcopy(single["numerics"]), "chunk_duration")
    @test delete!(deepcopy(chunked), "numerics") == delete!(deepcopy(single), "numerics")
    root = mktempdir()
    before = smoke_repository_files(repository)
    directory = smoke_run(script, config, root)
    SMOKE_RUNS["breakthrough_chunked"] = directory
    SMOKE_SESSION_CONFIGS["breakthrough_chunked"] = config
    smoke_run_checks(directory, root, config)
    @test smoke_repository_files(repository) == before
end

@testset "S2 (a): cycle experiment runs 2 cycles from its smoke config, the second from restart_state [experiments rule; Mocca restart_state]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    script = joinpath(repository, "experiments", "cycle.jl")
    config = smoke_session_config(joinpath(repository, "experiments", "configs", "cycle_smoke.toml"))
    @test TOML.parsefile(config)["numerics"]["cycles"] == 2
    root = mktempdir()
    before = smoke_repository_files(repository)
    directory = smoke_run(script, config, root)
    SMOKE_RUNS["cycle"] = directory
    SMOKE_SESSION_CONFIGS["cycle"] = config
    smoke_run_checks(directory, root, config)
    @test smoke_repository_files(repository) == before
    # Outputs for both cycles: the `cycle` column of the CSV outputs holds cycles 1 and 2.
    columns = [smoke_csv_column(joinpath(directory, f), "cycle") for f in readdir(directory) if endswith(f, ".csv")]
    cycles = reduce(vcat, filter(!isnothing, columns); init = String[])
    @test Set(parse.(Int, cycles)) == Set([1, 2])
end

@testset "S2 (b): Mocca's restart_state carries exactly the final primary variables (experiments/cycle.jl relies on it) [experiments rule; Mocca restart_state]" begin
    # The restart the cycle experiment makes, on the shared one-cycle fixture: the second
    # cycle starts from exactly the primary variables the first one ended with.
    (; cycle_process, cycle_result) = haghpanah2013_fixtures()
    final = cycle_result.states[end]
    state0 = Mocca.restart_state(cycle_process.model, final)
    compared = 0
    for unit in keys(state0), variable in keys(cycle_process.model.models[unit].primary_variables)
        @test state0[unit][variable] == final[unit][variable]
        compared += 1
    end
    @test compared > 0
    restarted = Mocca.simulate(cycle_process; state0)
    @test restarted.cycles == 1
    @test !isempty(restarted.states)
end

@testset "S3 (b): a config without [execution], [outputs] profile_every or [numerics] chunk_duration is refused, naming it, before a run directory is made [A2b W4, W5, W7; experiments rule]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    configs = joinpath(repository, "experiments", "configs")
    cases = (
        ("cycle", "cycle_smoke.toml", "execution", nothing, "execution"),
        ("cycle", "cycle_smoke.toml", "outputs", "profile_every", "profile_every"),
        ("breakthrough", "breakthrough_smoke.toml", "execution", nothing, "execution"),
        ("breakthrough", "breakthrough_smoke.toml", "numerics", "chunk_duration", "chunk_duration"),
    )
    @testset "$script without $named" for (script, file, table, key, named) in cases
        config = joinpath(configs, file)
        @test haskey(TOML.parsefile(config), table)
        root = mktempdir()
        message = try
            smoke_run(joinpath(repository, "experiments", script * ".jl"), smoke_config_without(config, table, key), root)
            nothing
        catch caught
            caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
        end
        @test message !== nothing && occursin(named, message)
        @test isempty(readdir(root))
    end
end

@testset "PF5: timing.csv has one row per cycle and per chunk, and load_timing.toml three ordered times [A2b W3]" begin
    p = haghpanah2013_parameters()
    configs = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs")
    settings(numerics::AbstractDict) = (;
        ncells = numerics["ncells"], max_dt = numerics["max_dt"], first_dt = numerics["first_dt"],
        keep_step_pattern = numerics["keep_step_pattern"],
    )
    cycle_numerics = TOML.parsefile(joinpath(configs, "cycle_smoke.toml"))["numerics"]
    cycle_steps = length(Mocca.cycle_schedule(cycle_process(p; settings(cycle_numerics)...))[2])
    function chunk_report_steps(file::AbstractString)
        numerics = TOML.parsefile(joinpath(configs, file))["numerics"]
        dt = Mocca.cycle_schedule(breakthrough_process(p; duration = numerics["duration"], settings(numerics)...))[2]
        return length.(expected_chunk_ranges(dt, numerics["chunk_duration"]))
    end
    single = chunk_report_steps("breakthrough_smoke.toml")
    chunked = chunk_report_steps("breakthrough_chunked_smoke.toml")
    # The premises: one chunk at chunk_duration = duration, four at 50 s (W5, PF9).
    @test length(single) == 1
    @test length(chunked) == 4
    # Expected report steps per row: each cycle has the whole cycle schedule; each chunk its
    # range of the breakthrough schedule.
    expected = (
        "cycle" => fill(cycle_steps, cycle_numerics["cycles"]),
        "breakthrough" => single,
        "breakthrough_chunked" => chunked,
    )
    @testset "$script" for (script, report_steps) in expected
        @test haskey(SMOKE_RUNS, script)
        directory = get(SMOKE_RUNS, script, mktempdir())
        timing_path = joinpath(directory, "timing.csv")
        @test isfile(timing_path)
        if isfile(timing_path)
            table = smoke_csv_table(timing_path)
            @test table.header == TIMING_HEADER
            @test length(table.rows) == length(report_steps)
            if table.header == TIMING_HEADER && length(table.rows) == length(report_steps)
                @test smoke_csv_values(table, "index", Int) == collect(eachindex(report_steps))
                @test smoke_csv_values(table, "report_steps", Int) == report_steps
                @test all(smoke_csv_values(table, "ministeps", Int) .>= report_steps)
                @test all(smoke_csv_values(table, "wall_s", Float64) .> 0)
            end
        end
        load_path = joinpath(directory, "load_timing.toml")
        @test isfile(load_path)
        if isfile(load_path)
            times = TOML.parsefile(load_path)
            keys_present = all(key -> get(times, key, nothing) isa Real, ("script_start", "loaded", "built"))
            @test keys_present
            keys_present && @test 0 < times["script_start"] <= times["loaded"] <= times["built"]
        end
    end
end

@testset "PF6: row 1 of the cycle smoke run's performance.csv is byte-identical to the fixture cycle's [A2b W3, W4]" begin
    (; p, cycle_process, cycle_result) = haghpanah2013_fixtures()
    repository = pkgdir(CO2CaptureAdsorptionModels)
    # The fixture cycle has the smoke config's settings, so the two rows must agree.
    numerics = TOML.parsefile(joinpath(repository, "experiments", "configs", "cycle_smoke.toml"))["numerics"]
    @test numerics["ncells"] == HAGHPANAH2013_NUMERICS.ncells
    @test numerics["max_dt"] == HAGHPANAH2013_NUMERICS.max_dt
    @test numerics["first_dt"] == min(0.05, HAGHPANAH2013_NUMERICS.max_dt)
    @test numerics["keep_step_pattern"] === false
    @test numerics["nonlinear_tolerance"] == MOCCA_DEFAULT_NONLINEAR_TOLERANCE
    @test haskey(SMOKE_RUNS, "cycle")
    directory = get(SMOKE_RUNS, "cycle", mktempdir())
    # The premise: the smoke run timed and wrote each cycle as it went (W3, W4).
    timing_path = joinpath(directory, "timing.csv")
    @test isfile(timing_path) && length(smoke_csv_table(timing_path).rows) == numerics["cycles"]

    sandbox = Module(gensym(:cycle))
    Base.include(sandbox, joinpath(repository, "experiments", "cycle.jl"))
    performance = call_sandbox(sandbox, :cycle_performance, cycle_result, cycle_process, p, numerics["ncells"])
    header = ["cycle"; sandbox_global(sandbox, :PERFORMANCE_HEADER)]
    expected = call_sandbox(sandbox, :csv_text, header, AbstractVector[[1], ([value] for value in performance)...])
    performance_path = joinpath(directory, "performance.csv")
    @test isfile(performance_path) && startswith(read(performance_path, String), expected)
end

@testset "EB21: the cycle smoke run's css.csv has one Mocca cycle_change per cycle after the first and no D001 cycle within 2 cycles [X1 plan W3, Sec. 2.7; D001]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    cycles = TOML.parsefile(joinpath(repository, "experiments", "configs", "cycle_smoke.toml"))["numerics"]["cycles"]
    @test cycles == 2
    @test haskey(SMOKE_RUNS, "cycle")
    path = joinpath(get(SMOKE_RUNS, "cycle", mktempdir()), "css.csv")
    @test isfile(path)
    if isfile(path)
        table = smoke_csv_table(path)
        @test table.header == ["cycle", "cycle_change", "d001_cycle"]
        @test length(table.rows) == cycles
        @test all(row -> length(row) == length(table.header), table.rows)
        if length(table.rows) == cycles && all(row -> length(row) == 3, table.rows)
            @test [row[1] for row in table.rows] == string.(1:cycles)
            # Cycle 1 has no cycle before it to compare with.
            @test table.rows[1][2] == ""
            change = tryparse(Float64, table.rows[2][2])
            @test change isa Float64 && isfinite(change) && change >= 0
            # D001 needs five consecutive cycles below 0.5 %, so two cycles cannot reach it.
            @test all(row -> row[3] == "", table.rows)
        end
    end
end

@testset "EB21 (b): cycle.jl keeps the step-end profiles of every profile_every-th cycle, of the last cycle and of the D001 cycle, from a steady start at N = 10 [X1 plan W3, M3, Sec. 2.7; D001]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    sandbox = Module(gensym(:cycle))
    Base.include(sandbox, joinpath(repository, "experiments", "cycle.jl"))
    @test isdefined(sandbox, :plain_cycles)
    if isdefined(sandbox, :plain_cycles)
        config = smoke_session_config(joinpath(repository, "experiments", "configs", "cycle_smoke.toml"))
        numerics = TOML.parsefile(config)["numerics"]
        ncells, nonlinear_tolerance = numerics["ncells"], numerics["nonlinear_tolerance"]
        p = haghpanah2013_parameters()
        process = cycle_process(
            p; ncells, max_dt = numerics["max_dt"], first_dt = numerics["first_dt"],
            keep_step_pattern = numerics["keep_step_pattern"],
        )
        # From the initial bed, D001 needs more cycles than the fast tier affords, so the
        # cycles start from the steady state of Mocca's Newton route at its defaults, with
        # Newton's map at css_cycle_smoke.toml's nonlinear tolerance (1e-8, Mocca 27b7e6d
        # src/operation/gradients.jl:99). Test choices: 8 cycles, profiles every 3rd.
        css_config = TOML.parsefile(joinpath(repository, "experiments", "configs", "css_cycle_smoke.toml"))
        steady = Mocca.cyclic_steady_state(
            process; progress = false, nonlinear_tolerance = css_config["numerics"]["nonlinear_tolerance"],
        )
        @test steady.converged
        state0 = Mocca.restart_state(process.model, steady.state0)
        cycles, profile_every = 8, 3
        root = mktempdir()
        before = smoke_repository_files(repository)
        withenv("RESULTS_ROOT" => root) do
            run = start_run("cycle", config)
            Base.invokelatest(
                sandbox_global(sandbox, :plain_cycles), run, process, p, state0;
                ncells, cycles, profile_every, nonlinear_tolerance,
            )
        end
        @test smoke_repository_files(repository) == before
        directory = only(readdir(root; join = true))
        performance = smoke_csv_table(joinpath(directory, "performance.csv"))
        @test length(performance.rows) == cycles
        columns = Dict(name => smoke_csv_values(performance, name, Float64) for name in performance.header)
        d001 = d001_performance(columns)
        # The D001 cycle must be neither a multiple of profile_every nor the last cycle, or
        # the test could not tell the D001 rule from the other two.
        @test d001 !== nothing
        if d001 !== nothing
            @test d001.cycle % profile_every != 0 && d001.cycle < cycles
            css = smoke_csv_table(joinpath(directory, "css.csv"))
            @test [row[3] for row in css.rows] == [c < d001.cycle ? "" : string(d001.cycle) for c in 1:cycles]
            profiles = smoke_csv_table(joinpath(directory, "step_end_profiles.csv"))
            kept = smoke_csv_values(profiles, "cycle", Int)
            expected = sort!(unique!([filter(c -> c % profile_every == 0, 1:cycles); cycles; d001.cycle]))
            @test sort!(unique(kept)) == expected
            # Each kept cycle once: its four step ends, ncells rows each.
            @test all(c -> count(==(c), kept) == 4 * ncells, expected)
            # bed_end_flows.csv for the same cycles (X1 plan default 15, M3), five rows each.
            bed_end_path = joinpath(directory, "bed_end_flows.csv")
            @test isfile(bed_end_path)
            isfile(bed_end_path) && @test smoke_csv_values(smoke_csv_table(bed_end_path), "cycle", Int) == repeat(expected; inner = 5)
            steps = [String(step) for step in keys(step_windows(p.operating))]
            step_column = findfirst(==("step"), profiles.header)
            @test [row[step_column] for row in profiles.rows if parse(Int, row[1]) == d001.cycle] == repeat(steps; inner = ncells)
        end
    end
end

@testset "EB20 (a): css_cycle_settings maps the [css] strings to Mocca's values and refuses an unknown method or krylov, naming it, before a run directory is made [X1 plan W2, Sec. 2.7; julia-code rule]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    committed = joinpath(repository, "experiments", "configs", "css_cycle_smoke.toml")
    sandbox = eb20_script_sandbox()
    @test sandbox !== nothing
    if sandbox !== nothing
        settings = (config::AbstractDict) -> call_sandbox(sandbox, :css_cycle_settings, config)
        parsed = TOML.parsefile(committed)
        s = settings(parsed)
        @test s.css.method === :newton
        @test s.css.krylov === :auto
        @test s.css.coarse_cells == parsed["css"]["coarse_cells"]
        @test s.nonlinear_tolerance == parsed["numerics"]["nonlinear_tolerance"]
        @test s.css.confirm_nonlinear_tolerance == parsed["css"]["confirm_nonlinear_tolerance"]
        none = deepcopy(parsed)
        none["css"]["coarse_cells"] = "none"
        @test settings(none).css.coarse_cells === nothing
        @testset "$key = $(repr(value)) refused" for (key, value) in (("method", "anderson"), ("krylov", "yes"))
            changed = deepcopy(parsed)
            changed["css"][key] = value
            message = try
                settings(changed)
                nothing
            catch caught
                caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
            end
            @test message !== nothing && occursin(key, message) && occursin(value, message)
            # main refuses it as well, and leaves the results root empty.
            path = joinpath(mktempdir(), "css_cycle_smoke.toml")
            session = TOML.parsefile(smoke_session_config(committed))
            session["css"][key] = value
            open(io -> TOML.print(io, session), path, "w")
            root = mktempdir()
            refused = try
                smoke_run(joinpath(repository, "experiments", "css_cycle.jl"), path, root)
                false
            catch caught
                caught isa ArgumentError || rethrow()
                true
            end
            @test refused
            @test isempty(readdir(root))
        end
    end
end

@testset "EB20 (b): the css_cycle smoke run writes the steady cycle, both sets of confirmation cycles and css.csv, with cycle.jl's performance and profile columns, nothing written in the repository [X1 plan W2, Sec. 2.7; decision 2; experiments rule]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    script = joinpath(repository, "experiments", "css_cycle.jl")
    committed = joinpath(repository, "experiments", "configs", "css_cycle_smoke.toml")
    config = smoke_session_config(committed)
    parsed = TOML.parsefile(config)
    numerics, css = parsed["numerics"], parsed["css"]
    @test css["confirm_cycles"] == 2
    p = haghpanah2013_parameters()
    process = cycle_process(
        p; ncells = numerics["ncells"], max_dt = numerics["max_dt"], first_dt = numerics["first_dt"],
        keep_step_pattern = numerics["keep_step_pattern"],
    )
    report_steps = length(Mocca.cycle_schedule(process)[2])
    steps = [String(step) for step in keys(step_windows(p.operating))]
    @test length(steps) == 4

    root = mktempdir()
    before = smoke_repository_files(repository)
    directory = smoke_run(script, config, root)
    SMOKE_RUNS["css_cycle"] = directory
    SMOKE_SESSION_CONFIGS["css_cycle"] = config
    smoke_run_checks(directory, root, config)
    @test smoke_repository_files(repository) == before

    # The config copy beside provenance.toml records the [css] settings, the nonlinear
    # tolerance and the confirmation tolerance (choice C7).
    recorded = TOML.parsefile(joinpath(directory, "config.toml"))
    @test recorded["css"] == css
    @test recorded["numerics"]["nonlinear_tolerance"] == numerics["nonlinear_tolerance"]
    @test recorded["css"]["confirm_nonlinear_tolerance"] == css["confirm_nonlinear_tolerance"]

    # The same columns as cycle.jl writes, from the same constants.
    cycle_sandbox = Module(gensym(:cycle))
    Base.include(cycle_sandbox, joinpath(repository, "experiments", "cycle.jl"))
    performance_header = ["cycle"; sandbox_global(cycle_sandbox, :PERFORMANCE_HEADER)]
    profile_header = ["cycle"; "step"; sandbox_global(cycle_sandbox, :PROFILE_HEADER)]
    @test smoke_csv_table(joinpath(directory, "performance.csv")).header == performance_header
    @test smoke_csv_table(joinpath(directory, "step_end_profiles.csv")).header == profile_header
    if haskey(SMOKE_RUNS, "cycle")
        for file in ("performance.csv", "step_end_profiles.csv")
            @test first(readlines(joinpath(directory, file))) == first(readlines(joinpath(SMOKE_RUNS["cycle"], file)))
        end
    end

    settings = (;
        confirm_cycles = css["confirm_cycles"], ncells = numerics["ncells"], tol = css["tol"],
        fallback_max_cycles = css["fallback_max_cycles"],
    )
    checked = eb20_route_checks(directory, settings, report_steps, steps)
    @test checked !== nothing
    # The confirmation on Newton's own steps starts where Newton's steady cycle starts.
    checked === nothing || eb20_confirmation_repeats_newton(
        directory,
        (; nonlinear_tolerance = numerics["nonlinear_tolerance"], css = (; confirm_nonlinear_tolerance = css["confirm_nonlinear_tolerance"])),
        checked.ministeps,
    )

    load_path = joinpath(directory, "load_timing.toml")
    @test isfile(load_path)
    if isfile(load_path)
        times = TOML.parsefile(load_path)
        @test 0 < times["script_start"] <= times["loaded"] <= times["built"]
    end
end

@testset "EB20 (c): on a frozen step pattern the confirmation runs on Newton's own steps and question 14's fallback cycles follow [X1 plan W2, Sec. 2.7, question 14 (b); Mocca 27b7e6d gradients.jl:467-487]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    sandbox = eb20_script_sandbox()
    @test sandbox !== nothing
    if sandbox !== nothing
        config = smoke_session_config(joinpath(repository, "experiments", "configs", "css_cycle_smoke.toml"))
        parsed = TOML.parsefile(config)
        settings = call_sandbox(sandbox, :css_cycle_settings, parsed)
        p = haghpanah2013_parameters()
        process = cycle_process(
            p; ncells = settings.ncells, max_dt = settings.max_dt, first_dt = settings.first_dt,
            keep_step_pattern = settings.keep_step_pattern,
        )
        report_steps = length(Mocca.cycle_schedule(process)[2])
        steps = [String(step) for step in keys(step_windows(p.operating))]
        # Jutul's max_nonlinear_iterations (default 15, Jutul 0.5.2 src/simulator/config.jl:22),
        # passed to every Mocca call, makes steps that need more Newton iterations fail and be
        # cut. At 6 the fixture's Newton iterate cuts a step near the steady state, so Mocca
        # freezes its steps (Mocca 27b7e6d, src/operation/gradients.jl:485-487); smaller values
        # fail the first cycle, and the larger ones tried take no cut.
        root = mktempdir()
        summary = withenv("RESULTS_ROOT" => root) do
            run = start_run("css_cycle", config)
            Base.invokelatest(
                sandbox_global(sandbox, :newton_route), run, process, p, settings;
                solver_options = (; max_nonlinear_iterations = 6),
            )
        end
        directory = only(readdir(root; join = true))
        @test summary.frozen
        # Without the energy_series output role no series file is written (official-runs
        # tests RF4 (f), decision 8 of 2026-12-31).
        @test !any(name -> endswith(name, "energy_series.csv"), readdir(directory))
        @test length(summary.result.timesteps) > report_steps
        # The four step ends are found in Mocca's result itself, on its frozen ministeps.
        step_ends = Base.invokelatest(sandbox_global(sandbox, :step_end_states), summary.result, p.operating)
        @test first.(step_ends) == steps
        check_settings = (;
            confirm_cycles = settings.css.confirm_cycles, ncells = settings.ncells, tol = settings.css.tol,
            fallback_max_cycles = settings.css.fallback_max_cycles,
        )
        checked = eb20_route_checks(directory, check_settings, report_steps, steps)
        @test checked !== nothing
        if checked !== nothing
            @test checked.steady["frozen"] == "true"
            # The confirmation on Newton's own steps is given result.timesteps.
            @test checked.ministeps == length(summary.result.timesteps)
            @test checked.fallback_cycles >= 1
            # On frozen steps, cuts included, each ministep with its report step's forces.
            eb20_confirmation_repeats_newton(directory, settings, checked.ministeps)
        end
    end
end

@testset "EB21 (c): the cycle smoke run writes bed_end_flows.csv for the kept cycles, Mocca's amounts equal to performance.csv's [X1 plan W3, W5, Sec. 2.8, default 15; D008; D009]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    numerics = TOML.parsefile(joinpath(repository, "experiments", "configs", "cycle_smoke.toml"))
    # profile_every = 1: every cycle's profiles are kept, so every cycle's bed-end rows.
    @test numerics["outputs"]["profile_every"] == 1
    @test haskey(SMOKE_RUNS, "cycle")
    eb21_bed_end_checks(get(SMOKE_RUNS, "cycle", mktempdir()), 1:numerics["numerics"]["cycles"])
end

@testset "EB21b: the css_cycle smoke run writes bed_end_flows.csv for the last cycle of performance.csv, Mocca's amounts equal to its row [X1 plan M26 (a), W2, W5; D008; D009]" begin
    @test haskey(SMOKE_RUNS, "css_cycle")
    directory = get(SMOKE_RUNS, "css_cycle", mktempdir())
    performance_path = joinpath(directory, "performance.csv")
    @test isfile(performance_path)
    if isfile(performance_path)
        last_cycle = last(smoke_csv_values(smoke_csv_table(performance_path), "cycle", Int))
        eb21_bed_end_checks(directory, [last_cycle])
    end
end
