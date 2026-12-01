# Test S3 of docs/plans/haghpanah2013-reproduction-a2-tests.md: the [case] table of an
# experiment config selects the base case or a Table 6 row. experiments/common is
# included into a fresh module; nothing is simulated and nothing is written.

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
    parameters(config::AbstractDict) = Base.invokelatest(getfield(sandbox, :case_parameters), config)
    departures(config::AbstractDict) = Base.invokelatest(getfield(sandbox, :config_departures), config)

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
