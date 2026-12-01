# Tests S1-S2 of docs/plans/haghpanah2013-reproduction-a2-tests.md: smoke runs of
# experiments/breakthrough.jl and experiments/cycle.jl with their smoke configs, each
# included into a fresh module and run in-process with a temporary results root.
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using TOML

isdefined(@__MODULE__, :haghpanah2013_fixtures) || include("fixtures.jl")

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
    config = joinpath(repository, "experiments", "configs", "breakthrough_smoke.toml")
    root = mktempdir()
    before = smoke_repository_files(repository)
    directory = smoke_run(script, config, root)
    smoke_run_checks(directory, root, config)
    @test smoke_repository_files(repository) == before
end

@testset "S2 (a): cycle experiment runs 2 cycles from its smoke config, the second from restart_state [experiments rule; Mocca restart_state]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    script = joinpath(repository, "experiments", "cycle.jl")
    config = joinpath(repository, "experiments", "configs", "cycle_smoke.toml")
    @test TOML.parsefile(config)["numerics"]["cycles"] == 2
    root = mktempdir()
    before = smoke_repository_files(repository)
    directory = smoke_run(script, config, root)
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
