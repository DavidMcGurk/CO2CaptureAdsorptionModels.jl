# Tests MR1-MR3 of experiments/mocca_reference.jl (plan docs/plans/mocca-reference-run.md):
# the step-end selection (MR1), the config checks (MR2) and the smoke config end to end
# (MR3). Everything is written under mktempdir().
using CO2CaptureAdsorptionModels
using TOML: TOML

@isdefined(call_sandbox) || include("../sandbox.jl")

const MR_ROOT = pkgdir(CO2CaptureAdsorptionModels)
const MR_SMOKE = joinpath(MR_ROOT, "experiments", "configs", "mocca_reference_smoke.toml")

"""
    mr_sandbox() -> Module

The module with experiments/mocca_reference.jl included, shared within this test process.
"""
mr_sandbox() = shared_sandbox(joinpath(MR_ROOT, "experiments", "mocca_reference.jl"))

@testset "MR1: the state nearest each stage end, the earlier of two equally near" begin
    sandbox = mr_sandbox()
    @test call_sandbox(sandbox, :nearest_state_indices, [1.0, 2.0, 3.5, 5.0], [2.0, 5.0]) == [2, 4]
    @test call_sandbox(sandbox, :nearest_state_indices, [1.0, 2.0, 3.5, 5.0], [3.0, 4.5]) == [3, 4]
    @test call_sandbox(sandbox, :nearest_state_indices, [1.0, 3.0], [2.0]) == [1]
end

@testset "MR2: the config checks refuse unknown, missing and malformed entries, naming them" begin
    sandbox = mr_sandbox()
    smoke = TOML.parsefile(MR_SMOKE)
    variant(change::Function) = (config = deepcopy(smoke); change(config); config)
    breakthrough(config::AbstractDict) = call_sandbox(sandbox, :breakthrough_settings, config)
    cycle(config::AbstractDict) = call_sandbox(sandbox, :cycle_settings, config)
    s = breakthrough(smoke)
    @test s.ncells == [10] && s.column_length == 1.0 && s.composition == (CO2 = 0.15, N2 = 0.85)
    @test s.selector == (y = 0.01, Temperature = 10.0, Pressure = 10.0)
    c = cycle(smoke)
    @test c.process == "haghpanah_2013_four_stage_vsa" && c.options == (method = :anderson, max_cycles = 1)
    @test cycle(variant(config -> delete!(delete!(config["cycle"], "method"), "max_cycles"))).options == NamedTuple()
    @test_throws "unknown entries extra" breakthrough(variant(config -> config["breakthrough"]["extra"] = 1))
    @test_throws "is missing column_length" breakthrough(variant(config -> delete!(config["breakthrough"], "column_length")))
    @test_throws "distinct positive integers" breakthrough(variant(config -> config["breakthrough"]["ncells"] = [10, 10]))
    @test_throws "must give CO2 and N2" breakthrough(variant(config -> config["breakthrough"]["composition"] = Dict("CO2" => 0.15)))
    @test_throws "unknown entries extra" cycle(variant(config -> config["cycle"]["extra"] = 1))
    @test_throws "method must be one of" cycle(variant(config -> config["cycle"]["method"] = "picard"))
    @test_throws "is missing process" cycle(variant(config -> delete!(config["cycle"], "process")))
end

@testset "MR3: the smoke config writes its tables and provenance in a temporary root [Mocca 27b7e6d examples/breakthrough.jl]" begin
    sandbox = Module(gensym(:mocca_reference))
    Base.include(sandbox, joinpath(MR_ROOT, "experiments", "mocca_reference.jl"))
    mktempdir() do root
        status_before = read(`git -C $MR_ROOT status --porcelain`, String)
        directory = withenv("RESULTS_ROOT" => root) do
            Base.invokelatest(sandbox_global(sandbox, :main), MR_SMOKE)
        end
        @test read(`git -C $MR_ROOT status --porcelain`, String) == status_before
        @test dirname(directory) == root
        @test sort(readdir(directory)) == ["breakthrough_N10.csv", "config.toml", "cycle_performance.csv", "provenance.toml", "step_end_profiles.csv"]
        breakthrough = readlines(joinpath(directory, "breakthrough_N10.csv"))
        @test first(breakthrough) == "t_s,y_CO2_outlet_cell,T_K_outlet_cell" && length(breakthrough) >= 2
        @test parse(Float64, first(split(last(breakthrough), ','))) ≈ 10.0   # the smoke duration, s; cumulative sum of steps (round-off)
        cycle = readlines(joinpath(directory, "cycle_performance.csv"))
        @test first(cycle) == "purity,recovery,converged,cycles" && length(cycle) == 2
        fields = split(cycle[2], ',')
        @test parse(Bool, fields[3]) isa Bool
        @test all(x -> 0 <= x <= 1, parse.(Float64, fields[1:2]))
        profiles = readlines(joinpath(directory, "step_end_profiles.csv"))
        @test first(profiles) == "step,mocca_stage,Z,y_CO2,T_K,q_CO2_mol_m3"
        # The library process has 30 cells (Mocca models/library/processes/haghpanah_2013_four_stage_vsa.json).
        @test length(profiles) == 1 + 4 * 30
        @test [first(split(line, ',')) for line in profiles[2:30:end]] == ["pressurisation", "adsorption", "blowdown", "evacuation"]
        @test [parse(Float64, split(line, ',')[3]) for line in profiles[2:31]] == [(i - 0.5) / 30 for i in 1:30]
        provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
        @test all(key -> haskey(provenance, key), ("commit", "dirty", "manifest_sha256", "seed", "start_time", "end_time"))
    end
end
