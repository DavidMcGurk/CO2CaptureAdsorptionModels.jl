# Tests S1-S2 of docs/plans/haghpanah2013-reproduction-a2-tests.md: smoke runs of
# experiments/breakthrough.jl and experiments/cycle.jl with their smoke configs, each
# included into a fresh module and run in-process with a temporary results root. The
# refusal of configs without the A2b keys, the chunked breakthrough smoke run, PF5 and
# PF6 come from docs/plans/haghpanah2013-reproduction-a2b-performance.md (W3, W4, W5,
# W7); PF5, PF6 and PF9 (d) reuse the smoke run directories, kept in SMOKE_RUNS.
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
    "x2c_front_time_smoke.toml",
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
