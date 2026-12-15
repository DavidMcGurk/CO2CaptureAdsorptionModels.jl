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

# The smoke configs as committed set [execution] julia_threads = 1 and blas_threads = 1,
# and the scripts refuse a config whose julia_threads differs from Threads.nthreads()
# (A2b W7). Pkg.test passes the session's thread count on to the tests, so the smoke runs
# use copies with this session's julia_threads (`smoke_session_config`), and the testset
# below checks the committed values.
const SMOKE_CONFIGS = (
    "breakthrough_smoke.toml", "breakthrough_chunked_smoke.toml", "cycle_smoke.toml", "profile_smoke.toml",
    "css_cost_probe_smoke.toml", "x2d_productivity_basis_smoke.toml", "x2b_exit_velocity_smoke.toml",
    "x2c_front_time_smoke.toml", "css_cycle_smoke.toml", "x1_report_smoke.toml", "mpc_training_smoke.toml",
    "mpc_training_mismatch_smoke.toml", "mpc_training_report_smoke.toml", "nominal_retune_smoke.toml", "ward2022_comparison_smoke.toml",
)

"""
    smoke_session_config(config::AbstractString) -> String

A copy of the config at `config`, written into a new temporary directory under the same
file name, with `[execution] julia_threads` set to this session's `Threads.nthreads()`
and every other entry as it is. Return its path.
"""
function smoke_session_config(config::AbstractString)
    parsed = TOML.parsefile(config)
    parsed["execution"]["julia_threads"] = Threads.nthreads()
    path = joinpath(mktempdir(), basename(config))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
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

if !@isdefined(SMOKE_RUNS)
    # Run directory of each smoke run of this tier, keyed by script name.
    const SMOKE_RUNS = Dict{String, String}()
end

"""
    smoke_repository_files(root::AbstractString) -> Dict{String, Tuple{Float64, Int64}}

The modification time and size of every file under the repository `root`, keyed by its
path relative to `root`, leaving out git's own directory and the editor's state.
"""
function smoke_repository_files(root::AbstractString)
    # .git, .claude/.cache and .DS_Store change outside the code under test.
    skipped = (joinpath(root, ".git"), joinpath(root, ".claude", ".cache"))
    files = Dict{String, Tuple{Float64, Int64}}()
    for (path, _, names) in walkdir(root)
        any(dir -> path == dir || startswith(path, joinpath(dir, "")), skipped) && continue
        for name in names
            name == ".DS_Store" && continue
            file = joinpath(path, name)
            info = stat(file)
            files[relpath(file, root)] = (info.mtime, Int64(info.size))
        end
    end
    return files
end

"""
    smoke_csv_numbers(path::AbstractString) -> Vector{Float64}

Every comma-separated field of the file at `path` that parses as a number, `NaN` and
`Inf` included, so that a non-finite output is not lost.
"""
function smoke_csv_numbers(path::AbstractString)
    numbers = Float64[]
    for line in eachline(path), field in split(line, ',')
        number = tryparse(Float64, strip(field))
        number === nothing || push!(numbers, number)
    end
    return numbers
end

"""
    smoke_csv_column(path::AbstractString, name::AbstractString) -> Union{Nothing, Vector{String}}

The fields of the column headed `name` in the comma-separated file at `path`, below its
header line, or `nothing` if the header has no such column.
"""
function smoke_csv_column(path::AbstractString, name::AbstractString)
    lines = filter(!isempty, readlines(path))
    isempty(lines) && return nothing
    column = findfirst(==(name), strip.(split(first(lines), ',')))
    column === nothing && return nothing
    return [String(strip(split(line, ',')[column])) for line in lines[2:end]]
end

"""
    smoke_run(script::AbstractString, config::AbstractString, root::AbstractString) -> String

Include the experiment `script` into a fresh module and call its `main(config)`, with
`RESULTS_ROOT` set to `root` throughout. Return what `main` returns, the run directory.
"""
function smoke_run(script::AbstractString, config::AbstractString, root::AbstractString)
    return withenv("RESULTS_ROOT" => root) do
        sandbox = Module(gensym(:smoke))
        Base.include(sandbox, script)
        # Core.eval both finds and calls `main` in the latest world, after the include.
        Core.eval(sandbox, Expr(:call, :main, config))
    end
end

"""
    smoke_run_checks(directory::AbstractString, root::AbstractString, config::AbstractString) -> Nothing

The checks every smoke run passes: the run directory is the only entry of the temporary
results `root`; it holds the config copy and a finished provenance record with the
config's seed and an empty departures list; it holds at least one CSV output, and every
number in its CSV outputs is finite.
"""
function smoke_run_checks(directory::AbstractString, root::AbstractString, config::AbstractString)
    @test isdir(directory)
    @test realpath(dirname(directory)) == realpath(root)
    @test readdir(root) == [basename(directory)]
    @test read(joinpath(directory, "config.toml")) == read(config)
    record = TOML.parsefile(joinpath(directory, "provenance.toml"))
    @test record["seed"] == TOML.parsefile(config)["seed"]
    @test haskey(record, "end_time")
    @test get(record, "departures", nothing) isa AbstractVector
    @test isempty(get(record, "departures", [nothing]))
    outputs = filter(endswith(".csv"), readdir(directory))
    @test !isempty(outputs)
    for output in outputs
        numbers = smoke_csv_numbers(joinpath(directory, output))
        @test !isempty(numbers)
        @test all(isfinite, numbers)
    end
    return nothing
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

"""
    smoke_config_without(config::AbstractString, table::AbstractString, key::Union{AbstractString, Nothing}) -> String

A copy of the config at `config`, written into a new temporary directory, without the
entry `key` of `[table]`, or without the whole table if `key` is `nothing`, and otherwise
as `smoke_session_config` writes it. Return its path.
"""
function smoke_config_without(config::AbstractString, table::AbstractString, key::Union{AbstractString, Nothing})
    parsed = TOML.parsefile(smoke_session_config(config))
    key === nothing ? delete!(parsed, table) : delete!(parsed[table], key)
    path = joinpath(mktempdir(), basename(config))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    smoke_csv_table(path::AbstractString) -> NamedTuple

The comma-separated file at `path` as `(; header, rows)`: the column names and each
following non-empty line split into its fields.
"""
function smoke_csv_table(path::AbstractString)
    lines = filter(!isempty, readlines(path))
    header = isempty(lines) ? String[] : String.(split(first(lines), ','))
    rows = [String.(split(line, ',')) for line in lines[2:end]]
    return (; header, rows)
end

"""
    smoke_csv_values(table::NamedTuple, name::AbstractString, T::Type{<:Real}) -> Vector

The column `name` of a `smoke_csv_table` result, parsed as `T`.
"""
function smoke_csv_values(table::NamedTuple, name::AbstractString, T::Type{<:Real})
    column = findfirst(==(name), table.header)
    column === nothing && throw(ArgumentError("no column $(repr(name)) in $(repr(table.header))"))
    return [parse(T, row[column]) for row in table.rows]
end

"""
    expected_chunk_ranges(dt::AbstractVector{<:Real}, chunk_duration::Real) -> Vector{UnitRange{Int}}

The report steps `dt` (s) cut as plan A2b W5 states: each chunk ends at the first
report-step end at or after a multiple of `chunk_duration` (s), the last at the end of
the schedule.
"""
function expected_chunk_ranges(dt::AbstractVector{<:Real}, chunk_duration::Real)
    t = cumsum(dt)
    ends = Int[]
    m = 1
    while m * chunk_duration < t[end]
        k = findfirst(>=(m * chunk_duration), t)
        (isempty(ends) || k > ends[end]) && push!(ends, k)
        m += 1
    end
    (isempty(ends) || ends[end] < length(t)) && push!(ends, length(t))
    return [(k == 1 ? 1 : ends[k - 1] + 1):ends[k] for k in eachindex(ends)]
end

# Mocca's default nonlinear tolerance, which the fixtures use (Mocca 27b7e6d,
# src/operation/simulator.jl:4, DEFAULT_NONLINEAR_TOLERANCE, not exported).
const MOCCA_DEFAULT_NONLINEAR_TOLERANCE = 1.0e-6

const TIMING_HEADER = [
    "index", "wall_s", "compile_s", "recompile_s", "gc_s", "bytes", "ministeps", "report_steps", "maxrss_bytes",
]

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

# Columns of css.csv of experiments/css_cycle.jl (X1 plan W2, Sec. 2.7), fixed by EB20: the
# phase of the row (`history`, one per entry of Mocca's history; `confirm_newton_steps`,
# `confirm_scheduled` and `fallback`, one per cycle; `steady`, one row for the steady
# cycle), its index within the phase, its cycle in performance.csv, the cycle change, the
# ministeps taken and report steps given, and on the steady row Mocca's `converged` and
# `iterations`, whether the steps were frozen and the outcome of question 14's fallback.
const EB20_CSS_HEADER = [
    "phase", "index", "cycle", "cycle_change", "ministeps", "report_steps", "converged", "iterations", "frozen", "fallback",
]
const EB20_SUMMARY_COLUMNS = ("converged", "iterations", "frozen", "fallback")

"""
    eb20_script_sandbox() -> Union{Module, Nothing}

A fresh module with experiments/css_cycle.jl included, or `nothing` if the script does
not exist.
"""
function eb20_script_sandbox()
    sandbox = Module(gensym(:css_cycle))
    try
        Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "css_cycle.jl"))
    catch caught
        caught isa SystemError || rethrow()
        return nothing
    end
    return sandbox
end

"""
    eb20_phase_rows(table::NamedTuple, phase::AbstractString) -> Vector{Dict{String, String}}

The rows of `table`, a `smoke_csv_table` of css.csv, whose `phase` is `phase`, each by
column name; rows with another number of fields than the header are left out.
"""
function eb20_phase_rows(table::NamedTuple, phase::AbstractString)
    rows = [Dict(zip(table.header, row)) for row in table.rows if length(row) == length(table.header)]
    return filter(row -> get(row, "phase", nothing) == phase, rows)
end

"""
    eb20_changes(rows::AbstractVector{<:AbstractDict}) -> Vector

The `cycle_change` field of each of `rows`, parsed as a `Float64`, or `nothing` where it
does not parse.
"""
eb20_changes(rows::AbstractVector{<:AbstractDict}) = [tryparse(Float64, row["cycle_change"]) for row in rows]

"""
    eb20_route_checks(directory::AbstractString, settings::NamedTuple, report_steps::Integer, steps::AbstractVector{<:AbstractString}) -> Union{Nothing, NamedTuple}

The checks EB20 makes on the outputs in `directory` of one Newton route of
experiments/css_cycle.jl with the config values `settings` (`confirm_cycles`, `ncells`,
`tol`, `fallback_max_cycles`), `report_steps` scheduled report steps per cycle and the
cycle's `steps` in order. Return `(; steady, ministeps, fallback_cycles)`, the steady
row of css.csv, its ministeps and the number of fallback cycles, or `nothing` if
css.csv cannot be read that far.
"""
function eb20_route_checks(
        directory::AbstractString, settings::NamedTuple, report_steps::Integer, steps::AbstractVector{<:AbstractString},
    )
    (; confirm_cycles, ncells, tol, fallback_max_cycles) = settings
    C = confirm_cycles
    css_path = joinpath(directory, "css.csv")
    @test isfile(css_path)
    isfile(css_path) || return nothing
    table = smoke_csv_table(css_path)
    @test table.header == EB20_CSS_HEADER
    @test all(row -> length(row) == length(EB20_CSS_HEADER), table.rows)
    @test all(row -> row[1] in ("history", "steady", "confirm_newton_steps", "confirm_scheduled", "fallback"), table.rows)

    # Mocca's history, every phase and grid, one row per entry.
    history = eb20_phase_rows(table, "history")
    @test !isempty(history)
    @test [row["index"] for row in history] == string.(1:length(history))
    @test all(c -> c isa Float64 && isfinite(c) && c >= 0, eb20_changes(history))
    @test all(row -> all(row[name] == "" for name in ("cycle", "ministeps", "report_steps", EB20_SUMMARY_COLUMNS...)), history)

    # The steady cycle: converged to tol, with the step counts and the frozen flag.
    steady_rows = eb20_phase_rows(table, "steady")
    @test length(steady_rows) == 1
    (length(steady_rows) == 1 && !isempty(history)) || return nothing
    steady = only(steady_rows)
    @test steady["cycle"] == "0"
    @test steady["cycle_change"] == last(history)["cycle_change"]
    change = tryparse(Float64, steady["cycle_change"])
    @test change isa Float64 && change < tol
    @test steady["converged"] == "true"
    iterations = tryparse(Int, steady["iterations"])
    @test iterations isa Int && iterations >= 1
    @test steady["report_steps"] == string(report_steps)
    ministeps = tryparse(Int, steady["ministeps"])
    @test ministeps isa Int && ministeps >= report_steps
    ministeps isa Int || return nothing
    frozen = ministeps > report_steps
    @test steady["frozen"] == string(frozen)

    # Both sets of confirmation cycles: on Newton's own steps, then on the scheduled steps.
    for (phase, first_cycle, given) in (("confirm_newton_steps", 1, ministeps), ("confirm_scheduled", C + 1, report_steps))
        rows = eb20_phase_rows(table, phase)
        @test length(rows) == C
        @test [row["index"] for row in rows] == string.(1:length(rows))
        @test [row["cycle"] for row in rows] == string.(first_cycle .+ (0:(length(rows) - 1)))
        @test all(row -> row["report_steps"] == string(given), rows)
        taken = [tryparse(Int, row["ministeps"]) for row in rows]
        @test all(n -> n isa Int && n >= given, taken)
        @test all(c -> c isa Float64 && isfinite(c) && c >= 0, eb20_changes(rows))
        @test all(row -> all(row[name] == "" for name in EB20_SUMMARY_COLUMNS), rows)
    end

    # Question 14 (b): plain cycles on the scheduled steps only after a frozen pattern,
    # until the cycle change is below tol or the cap is reached.
    fallback = eb20_phase_rows(table, "fallback")
    if frozen
        @test steady["fallback"] in ("converged", "cap")
        @test 1 <= length(fallback) <= fallback_max_cycles
    else
        @test steady["fallback"] == "none"
        @test isempty(fallback)
    end
    nf = length(fallback)
    @test [row["index"] for row in fallback] == string.(1:nf)
    @test [row["cycle"] for row in fallback] == string.(2C .+ (1:nf))
    @test all(row -> row["report_steps"] == string(report_steps), fallback)
    @test all(row -> all(row[name] == "" for name in EB20_SUMMARY_COLUMNS), fallback)
    fallback_changes = eb20_changes(fallback)
    @test all(c -> c isa Float64 && isfinite(c) && c >= 0, fallback_changes)
    if nf >= 1 && all(c -> c isa Float64, fallback_changes)
        @test all(>=(tol), fallback_changes[1:(end - 1)])
        steady["fallback"] == "converged" && @test last(fallback_changes) < tol
        steady["fallback"] == "cap" && @test nf == fallback_max_cycles && last(fallback_changes) >= tol
    end

    # One performance and timing row per Mocca call: 0 (the solve), 1..C, C+1..2C, then the
    # fallback cycles; profiles for every one of them except the fallback, of which the last.
    cycles = collect(0:(2C + nf))
    performance = smoke_csv_table(joinpath(directory, "performance.csv"))
    @test smoke_csv_values(performance, "cycle", Int) == cycles
    timing = smoke_csv_table(joinpath(directory, "timing.csv"))
    @test timing.header == TIMING_HEADER
    @test smoke_csv_values(timing, "index", Int) == cycles
    @test smoke_csv_values(timing, "report_steps", Int) == [report_steps; fill(ministeps, C); fill(report_steps, C + nf)]
    @test first(smoke_csv_values(timing, "ministeps", Int)) == ministeps
    profiles = smoke_csv_table(joinpath(directory, "step_end_profiles.csv"))
    profile_cycles = nf == 0 ? collect(0:2C) : [collect(0:2C); 2C + nf]
    per_cycle = length(steps) * ncells
    @test smoke_csv_values(profiles, "cycle", Int) == repeat(profile_cycles; inner = per_cycle)
    step_column = findfirst(==("step"), profiles.header)
    @test step_column !== nothing &&
        [row[step_column] for row in profiles.rows] == repeat(repeat(steps; inner = ncells), length(profile_cycles))
    @test smoke_csv_values(profiles, "Z", Float64) == repeat(cell_centres(ncells), length(steps) * length(profile_cycles))
    return (; steady, ministeps, fallback_cycles = nf)
end

"""
    eb20_cycle_rows(directory::AbstractString, cycle::Integer) -> NamedTuple

The fields of `cycle` in performance.csv and step_end_profiles.csv of a css_cycle run in
`directory`, without the cycle column, with the column names of each file.
"""
function eb20_cycle_rows(directory::AbstractString, cycle::Integer)
    table(file::AbstractString) = smoke_csv_table(joinpath(directory, file))
    rows(t::NamedTuple) = [row[2:end] for row in t.rows if row[1] == string(cycle)]
    performance, profiles = table("performance.csv"), table("step_end_profiles.csv")
    return (;
        performance = rows(performance), performance_columns = performance.header[2:end],
        profiles = rows(profiles), profile_columns = profiles.header[2:end],
    )
end

"""
    eb20_fields_agree(a::AbstractVector{<:AbstractString}, b::AbstractVector{<:AbstractString}, columns::AbstractVector{<:AbstractString}, rtol::Real) -> Bool

Whether two rows of a CSV output agree field by field: equal text, or numbers within
`rtol` relative; `css_error_percent`, 100 times a difference of two amounts over one of
them, within 200 `rtol` (%) absolute.
"""
function eb20_fields_agree(
        a::AbstractVector{<:AbstractString}, b::AbstractVector{<:AbstractString}, columns::AbstractVector{<:AbstractString},
        rtol::Real,
    )
    length(a) == length(b) == length(columns) || return false
    return all(zip(a, b, columns)) do (x, y, column)
        x == y && return true
        u, v = tryparse(Float64, x), tryparse(Float64, y)
        (u === nothing || v === nothing) && return false
        column == "css_error_percent" ? abs(u - v) <= 200 * rtol : isapprox(u, v; rtol)
    end
end

"""
    eb20_confirmation_repeats_newton(directory::AbstractString, settings::NamedTuple, ministeps::Integer) -> Nothing

Check that the first confirmation cycle on Newton's own steps (cycle 1) writes the
performance row and step-end profiles of Newton's steady cycle (cycle 0), of `ministeps`
steps, when the confirmation tolerance is the nonlinear tolerance (`settings`, as
`css_cycle_settings` gives them).
"""
function eb20_confirmation_repeats_newton(directory::AbstractString, settings::NamedTuple, ministeps::Integer)
    @test settings.css.confirm_nonlinear_tolerance == settings.nonlinear_tolerance
    newton, confirmation = eb20_cycle_rows(directory, 0), eb20_cycle_rows(directory, 1)
    @test length(newton.performance) == 1 && !isempty(newton.profiles)
    @test length(confirmation.performance) == 1 && length(confirmation.profiles) == length(newton.profiles)
    # Newton's steady cycle is the cycle map's last simulation from result.state0 on its
    # steps, each with its report step's forces, at nonlinear_tolerance (Mocca 27b7e6d,
    # src/operation/gradients.jl:99-107, 463-480); cycle 1 repeats it from that state on
    # result.timesteps, which Jutul returns as differences of cumulative times and so equal
    # to those steps only up to round-off (D004). Each of its `ministeps` steps is solved to
    # nonlinear_tolerance, so the values agree to ministeps × nonlinear_tolerance relative.
    rtol = ministeps * settings.nonlinear_tolerance
    @test length(confirmation.performance) == 1 &&
        eb20_fields_agree(only(confirmation.performance), only(newton.performance), newton.performance_columns, rtol)
    @test length(confirmation.profiles) == length(newton.profiles) &&
        all(eb20_fields_agree.(confirmation.profiles, newton.profiles, Ref(newton.profile_columns), rtol))
    return nothing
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

# Columns of bed_end_flows.csv (X1 plan W3, W5, Sec. 2.8), fixed by EB21 (c) and EB21b: per
# cycle, step and device, Mocca's amounts, the paper's integrand amounts of Eqs. (62)-(64),
# the one-factor variants (a)-(e) of D008, D005 and D009 (M27), the backflow of D009 at Mocca's
# composition, Mocca's amounts with the backflow at the end cell's composition, and the
# cycle's purity and recovery with them (repeated on each row of the cycle).
const EB21_BED_END_HEADER = [
    "cycle", "step", "device",
    "n_CO2_mocca_mol", "n_N2_mocca_mol", "n_CO2_paper_mol", "n_N2_paper_mol",
    "n_CO2_a_mol", "n_N2_a_mol", "n_CO2_b_mol", "n_N2_b_mol", "n_CO2_c_mol", "n_N2_c_mol",
    "n_CO2_d_mol", "n_N2_d_mol", "n_CO2_e_mol", "n_N2_e_mol", "n_backflow_mol", "n_CO2_backflow_mol",
    "n_CO2_end_cell_mol", "n_N2_end_cell_mol", "purity_end_cell", "recovery_end_cell",
]

# The open (step, device) pairs of the cycle, in the order of the rows of one cycle.
const EB21_BED_END_PAIRS = [
    ("press", "V_feed"), ("ads", "V_feed"), ("ads", "V_product"), ("bd", "V_product"), ("evac", "V_extract"),
]

"""
    eb21_bed_end_checks(directory::AbstractString, cycles::AbstractVector{<:Integer}) -> Nothing

Check bed_end_flows.csv of the run in `directory`: its header, five rows for each of
`cycles` in order (`EB21_BED_END_PAIRS`), and Mocca's amounts equal, as text, to the
`n_CO2_press_mol`, `n_CO2_ads_mol`, `n_CO2_evac_mol` and `n_N2_evac_mol` of the same
cycle in performance.csv, which the same sums produce.
"""
function eb21_bed_end_checks(directory::AbstractString, cycles::AbstractVector{<:Integer})
    path = joinpath(directory, "bed_end_flows.csv")
    @test isfile(path)
    isfile(path) || return nothing
    table = smoke_csv_table(path)
    @test table.header == EB21_BED_END_HEADER
    @test all(row -> length(row) == length(EB21_BED_END_HEADER), table.rows)
    table.header == EB21_BED_END_HEADER || return nothing
    @test [row[1] for row in table.rows] == string.(repeat(cycles; inner = length(EB21_BED_END_PAIRS)))
    @test [(row[2], row[3]) for row in table.rows] == repeat(EB21_BED_END_PAIRS, length(cycles))
    performance = smoke_csv_table(joinpath(directory, "performance.csv"))
    column(t::NamedTuple, name::AbstractString) = findfirst(==(name), t.header)
    for cycle in cycles
        perf = only(row for row in performance.rows if row[1] == string(cycle))
        rows = Dict((row[2], row[3]) => row for row in table.rows if row[1] == string(cycle))
        mocca(pair::Tuple, name::AbstractString) = rows[pair][column(table, name)]
        @test mocca(("press", "V_feed"), "n_CO2_mocca_mol") == perf[column(performance, "n_CO2_press_mol")]
        @test mocca(("ads", "V_feed"), "n_CO2_mocca_mol") == perf[column(performance, "n_CO2_ads_mol")]
        @test mocca(("evac", "V_extract"), "n_CO2_mocca_mol") == perf[column(performance, "n_CO2_evac_mol")]
        @test mocca(("evac", "V_extract"), "n_N2_mocca_mol") == perf[column(performance, "n_N2_evac_mol")]
    end
    return nothing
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
