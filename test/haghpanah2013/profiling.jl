# Tests PF10-PF12 of docs/plans/haghpanah2013-reproduction-a2b-performance.md: the
# profiling hook and script (W10) and the Newton cost probe (W11). PF10 runs on the
# shared N = 10 cycle fixture; PF11 and PF12 run the scripts' smoke configs in-process
# with a temporary results root.
#
# Interfaces these tests fix, where the plan names none:
# - experiments/profile.jl defines `profiling_hook(rows::AbstractVector) -> Function`, a
#   `post_ministep_hook` that pushes one NamedTuple per ministep report onto `rows`, with
#   at least the fields of MINISTEP_FIELDS, and returns `(done, report)` unchanged.
# - profile.jl writes `ministeps.csv` with the columns MINISTEP_HEADER and `summary.csv`
#   with the columns SUMMARY_HEADER; `substates` is `true` or `false`.
# - css_cost_probe.jl writes `cost.csv` with the columns COST_HEADER, one row; the
#   `grid_` columns are space-separated lists, one entry per grid solved on, in the order
#   first solved. `css_grid_counts(lines, stamps, ncells, start, stop, iterations)` splits
#   the printout by grid.
# - smoke configs `experiments/configs/profile_smoke.toml` and
#   `experiments/configs/css_cost_probe_smoke.toml`.
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using TOML

@isdefined(haghpanah2013_fixtures) || include("fixtures.jl")
@isdefined(smoke_run) || include("smoke_helpers.jl")
@isdefined(call_sandbox) || include("../sandbox.jl")

const MINISTEP_FIELDS = (
    :success, :dt, :newton_iterations, :linear_iterations, :secondary_time, :equations_time,
    :linear_system_time, :linear_solve_time, :update_time, :convergence_time,
)

const MINISTEP_HEADER = [
    "case", "run", "ministep", "dt_s", "success", "newton_iterations", "linear_iterations", "secondary_s",
    "equations_s", "linear_system_s", "linear_solve_s", "update_s", "convergence_s",
]

const SUMMARY_HEADER = [
    "case", "run", "substates", "wall_s", "compile_s", "maxrss_bytes", "ministeps", "report_steps", "states_stored",
    "newton_iterations", "linear_iterations", "secondary_s", "equations_s", "linear_system_s", "linear_solve_s",
    "update_s", "convergence_s",
]

const COST_HEADER = [
    "wall_s", "compile_s", "maxrss_bytes", "plain_cycles", "newton_iterations", "converged",
    "grid_ncells", "grid_plain_cycles", "grid_newton_iterations", "grid_s",
]

@testset "PF10: the profiling hook leaves the cycle unchanged and stores one row per ministep report [A2b W10]" begin
    (; cycle_process, cycle_result) = haghpanah2013_fixtures()
    sandbox = Module(gensym(:profile))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "profile.jl"))
    rows = Any[]
    hook = call_sandbox(sandbox, :profiling_hook, rows)
    profiled = Mocca.simulate(cycle_process; post_ministep_hook = hook)
    @test profiled.states == cycle_result.states
    @test profiled.timesteps == cycle_result.timesteps
    # Each accepted ministep gives one state; rejected ministeps add rows, not states. The
    # lengths Mocca returns are diff of cumulative times (Jutul utils.jl:800-802) and carry
    # their rounding, so only the count is compared with the rows (A2b question 4,
    # amended 2026-12-02); PF7 (a) and PF9 (b) compare the recorded lengths themselves.
    @test count(row -> row.success, rows) == length(cycle_result.timesteps)
    @test all(row -> all(field -> hasproperty(row, field), MINISTEP_FIELDS), rows)
end

@testset "PF11: profile.jl runs from its smoke config, writes the profile tables and nothing in the repository [A2b W10; experiments rule]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    committed = joinpath(repository, "experiments", "configs", "profile_smoke.toml")
    @test isfile(committed)
    # Without the config there is nothing to run: the failed test above records it.
    if isfile(committed)
        config = smoke_session_config(committed)
        root = mktempdir()
        before = smoke_repository_files(repository)
        directory = smoke_run(joinpath(repository, "experiments", "profile.jl"), config, root)
        smoke_run_checks(directory, root, config)
        @test smoke_repository_files(repository) == before
        ministeps = smoke_csv_table(joinpath(directory, "ministeps.csv"))
        @test ministeps.header == MINISTEP_HEADER
        summary = smoke_csv_table(joinpath(directory, "summary.csv"))
        @test summary.header == SUMMARY_HEADER
        if summary.header == SUMMARY_HEADER
            column = name -> [row[findfirst(==(name), SUMMARY_HEADER)] for row in summary.rows]
            @test Set(column("case")) == Set(["cycle", "breakthrough"])
            @test Set(column("substates")) == Set(["true", "false"])
            # The cost-only run keeps one state per report step, not per ministep.
            without = findall(==("false"), column("substates"))
            @test Set(column("case")[without]) == Set(["cycle", "breakthrough"])
            @test parse.(Int, column("states_stored")[without]) == parse.(Int, column("report_steps")[without])
        end
    end
end

@testset "PF12: css_cost_probe.jl runs from its smoke config, writes only cost.csv and nothing in the repository [A2b W11; experiments rule]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    committed = joinpath(repository, "experiments", "configs", "css_cost_probe_smoke.toml")
    @test isfile(committed)
    # Without the config there is nothing to run: the failed test above records it.
    if isfile(committed)
        config = smoke_session_config(committed)
        root = mktempdir()
        before = smoke_repository_files(repository)
        directory = smoke_run(joinpath(repository, "experiments", "css_cost_probe.jl"), config, root)
        @test smoke_repository_files(repository) == before
        @test realpath(dirname(directory)) == realpath(root)
        @test sort!(readdir(directory)) == ["config.toml", "cost.csv", "provenance.toml"]
        record = TOML.parsefile(joinpath(directory, "provenance.toml"))
        @test get(record, "purpose", nothing) == "cost probe, not a result"
        @test haskey(record, "end_time")
        cost = smoke_csv_table(joinpath(directory, "cost.csv"))
        @test cost.header == COST_HEADER
        @test length(cost.rows) == 1
        if cost.header == COST_HEADER && length(cost.rows) == 1
            row = Dict(zip(COST_HEADER, only(cost.rows)))
            # N = 10 is not above Mocca's 40 coarse cells (Mocca 27b7e6d,
            # src/interface/process.jl:302), so the solve is on its own grid alone, and the
            # per-grid counts are the totals.
            @test row["grid_ncells"] == "10"
            @test row["grid_plain_cycles"] == row["plain_cycles"]
            @test row["grid_newton_iterations"] == row["newton_iterations"]
            @test parse(Float64, row["grid_s"]) > 0
        end
    end
end

@testset "PF12 (b): the Newton cost probe splits the counts and time of a solve by grid from its printout [A2b W11, W13; Mocca 27b7e6d printout; closed form]" begin
    sandbox = Module(gensym(:css))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "css_cost_probe.jl"))
    counts = (args...) -> call_sandbox(sandbox, :css_grid_counts, args...)
    # A printout of a solve at N = 240 as Mocca writes it when not live
    # (src/interface/process.jl:372-508, src/operation/progress.jl): coarse grids 30, 60
    # and 120 first; the 120-cell grid fails from the coarser one and starts again from
    # its initial state. The second entry of each pair is when the line was written (s).
    printout = [
        "Cyclic steady state of the process: 3 plain cycles, then Newton's method on 30 cells to 1.0e-06; from there Newton's method on 60 cells and 120 cells to 1.0e-06 and on 240 cells to 1.0e-09" => 1,
        "  30 cells: 3 plain cycles, then Newton's method" => 2,
        "  Cycles        cycle   1  change 1.0e-02  ▏           3%  0.1 s" => 4,
        "  Cycles          3 cycles      change 1.0e-03             ████████████  done, on to Newton  1.0 s" => 10,
        "  Newton        iteration   1  change 1.0e-04 → 1.0e-06  ▏           3%  0.1 s" => 12,
        "  Newton          5 iterations  change 5.0e-07 < 1.0e-06   ████████████  converged  9.0 s" => 20,
        "  60 cells: Newton's method from the steady state on 30 cells" => 21,
        "  Newton          2 iterations  change 5.0e-07 < 1.0e-06   ████████████  converged  9.0 s" => 30,
        "  120 cells: Newton's method from the steady state on 60 cells" => 31,
        "  Newton          4 iterations  change 5.0e-03 ≥ 1.0e-06   ███         not converged  19 s" => 50,
        "  Newton's method did not converge from the coarser grid; 120 cells from the initial state" => 51,
        "  Cycles          3 cycles      change 1.0e-03             ████████████  done, on to Newton  9.0 s" => 60,
        "  Newton          3 iterations  change 5.0e-07 < 1.0e-06   ████████████  converged  10 s" => 70,
        "  240 cells: Newton's method from the steady state on 120 cells" => 72,
        "  Newton          1 iteration   change 5.0e-10 < 1.0e-09   ████████████  converged  23 s" => 95,
        "Converged after 21 cycles simulated in 1 min 39 s" => 99,
    ]
    lines, stamps = first.(printout), Float64.(last.(printout))
    # Grids in the order first solved; time from the line that starts a grid's work (or
    # the start, 0 s) to the next such line (or the end, 100 s): 30 cells 0-21 s, 60
    # cells 21-31 s, 120 cells 31-72 s, 240 cells 72-100 s.
    expected = [
        (; ncells = 30, plain_cycles = 3, newton_iterations = 5, seconds = 21.0),
        (; ncells = 60, plain_cycles = 0, newton_iterations = 2, seconds = 10.0),
        (; ncells = 120, plain_cycles = 3, newton_iterations = 7, seconds = 41.0),
        (; ncells = 240, plain_cycles = 0, newton_iterations = 1, seconds = 28.0),
    ]
    @test counts(lines, stamps, 240, 0.0, 100.0, 21) == expected
    # Without grid lines (N <= 40) everything is on the grid solved for.
    plain = [lines[3:6]; lines[end]]
    @test counts(plain, Float64[4, 10, 12, 20, 99], 30, 0.0, 100.0, 8) ==
        [(; ncells = 30, plain_cycles = 3, newton_iterations = 5, seconds = 100.0)]
    # Counts that do not add up to Mocca's, or a last grid other than the one solved for,
    # mean the printout was misread.
    refused = (
        "count" => (() -> counts(lines, stamps, 240, 0.0, 100.0, 20), ["21", "20"]),
        "last grid" => (() -> counts(lines, stamps, 480, 0.0, 100.0, 21), ["240", "480"]),
    )
    @testset "$case" for (case, (solve, named)) in refused
        message = try
            solve()
            nothing
        catch caught
            caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
        end
        @test message !== nothing && all(name -> occursin(name, message), named)
    end
end

@testset "PF11 (b): profile.jl makes one unrecorded warm-up call per case before its two recorded passes [A2b W10; closed form]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    committed = joinpath(repository, "experiments", "configs", "profile_smoke.toml")
    @test isfile(committed)
    # Without the config there is nothing to run: the failed test above records it.
    if isfile(committed)
        config = smoke_session_config(committed)
        cycles = TOML.parsefile(config)["cycle"]["cycles"]
        # A stand-in for profile_call that simulates nothing: call n returns one accepted
        # ministep report of length n s, so that each recorded row names its call, and the
        # process's initial state as its last state.
        log = NamedTuple[]
        stand_in = function (process, state0, substates; nonlinear_tolerance)
            push!(log, (; process, substates))
            n = length(log)
            row = (;
                success = true, dt = Float64(n), newton_iterations = 0, linear_iterations = 0, secondary_time = 0.0,
                equations_time = 0.0, linear_system_time = 0.0, linear_solve_time = 0.0, update_time = 0.0,
                convergence_time = 0.0,
            )
            return (; result = (; states = [Mocca.initial_state(process)]), wall = 0.0, compile = 0.0, maxrss = 0, rows = [row])
        end
        root = mktempdir()
        directory = withenv("RESULTS_ROOT" => root) do
            sandbox = Module(gensym(:profile))
            Base.include(sandbox, joinpath(repository, "experiments", "profile.jl"))
            Base.invokelatest(sandbox_global(sandbox, :main), config; call = stand_in)
        end
        # The cycle case makes `cycles` calls per pass, the breakthrough one: each case's
        # calls are one warm-up, the cost-only pass, then the pass with states.
        expected = [false; fill(false, cycles); fill(true, cycles); false; false; true]
        @test [entry.substates for entry in log] == expected
        # The warm-ups are calls 1 and 2 + 2 cycles; every other call is recorded once, in order.
        warm_ups = [1, 2 + 2 * cycles]
        recorded = setdiff(1:length(expected), warm_ups)
        ministeps = smoke_csv_table(joinpath(directory, "ministeps.csv"))
        @test smoke_csv_values(ministeps, "dt_s", Float64) == Float64.(recorded)
        @test smoke_csv_values(ministeps, "run", Int) == [1:(2 * cycles); 1:2]
        summary = smoke_csv_table(joinpath(directory, "summary.csv"))
        @test smoke_csv_values(summary, "run", Int) == [1:(2 * cycles); 1:2]
    end
end
