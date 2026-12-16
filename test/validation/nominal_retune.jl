# Test NR6 of docs/plans/mpc-nominal-retune.md (Sec. 5): experiments/nominal_retune.jl run end
# to end from its smoke config. Validation tier: each evaluation is a Newton solve to cyclic
# steady state (.claude/rules/tests.md, tiers). NR1-NR5 and NR7 stay in the fast tier
# (test/haghpanah2013/nominal_retune.jl). Self-contained, so that it also runs alone:
#
#     julia --project=test test/validation/nominal_retune.jl
#
# Everything is written under mktempdir().
using CO2CaptureAdsorptionModels
using Test
using TOML: TOML

@isdefined(call_sandbox) || include("../sandbox.jl")
@isdefined(smoke_repository_files) || include("../haghpanah2013/smoke_helpers.jl")
@isdefined(nr_session_copy) || include("../haghpanah2013/nominal_retune_helpers.jl")

@testset "NR6: the script on the smoke grid, with a target set from its own end-point solves (plumbing check) [nominal retune plan Sec. 5; experiments rule]" begin
    smoke = TOML.parsefile(NR_SMOKE)
    retune = smoke["retune"]

    # A target above any purity this smoke model reaches is refused after the two end solves,
    # with no nominal.toml. Those two solves, appended to iterates.csv before the refusal,
    # give the end purities the target of the main run is set from.
    refused_root = mktempdir()
    refused = nr_session_copy(smoke; changes = ("retune.target_purity" => 0.999,))
    @test_throws ArgumentError withenv(() -> call_sandbox(NR_SANDBOX, :main, refused), "RESULTS_ROOT" => refused_root)
    refused_files = [joinpath(path, file) for (path, _, files) in walkdir(refused_root) for file in files]
    @test !any(f -> basename(f) == "nominal.toml", refused_files)
    refused_iterates = only(filter(f -> basename(f) == "iterates.csv", refused_files))
    lines = readlines(refused_iterates)
    @test first(lines) == join(sandbox_global(NR_SANDBOX, :ITERATES_HEADER), ',')
    @test length(lines) == 3
    purity = findfirst(==("purity"), split(first(lines), ','))
    t_ads = findfirst(==("t_ads_s"), split(first(lines), ','))
    rows = [split(line, ',') for line in lines[2:end]]
    @test [parse(Float64, row[t_ads]) for row in rows] == [retune["t_ads_low"], retune["t_ads_high"]]
    ends = [parse(Float64, row[purity]) for row in rows]
    @test ends[1] < ends[2]
    @test ends[2] < 0.999

    root = mktempdir()
    target = (ends[1] + ends[2]) / 2
    path = nr_session_copy(smoke; changes = ("retune.target_purity" => target,))
    before = smoke_repository_files(NR_REPOSITORY)
    directory = withenv(() -> call_sandbox(NR_SANDBOX, :main, path), "RESULTS_ROOT" => root)
    after = smoke_repository_files(NR_REPOSITORY)
    @test startswith(directory, root)
    @test isfile(joinpath(directory, "provenance.toml"))
    @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
    nominal = TOML.parsefile(joinpath(directory, "nominal.toml"))
    for key in (
            "t_ads_s", "t_ads_factor", "target_purity", "dt_resolution_s", "evaluation", "purity", "recovery",
            "E_T_J_per_kg", "productivity_mol_m3_s", "productivity_basis", "purity_step", "monotone", "departures",
        )
        @test haskey(nominal, key)
    end
    @test nominal["purity"] >= target
    @test nominal["productivity_basis"] == "M5 (a)"
    Δ, t_low = retune["dt_resolution"], retune["t_ads_low"]
    @test isapprox((nominal["t_ads_s"] - t_low) / Δ, round((nominal["t_ads_s"] - t_low) / Δ); atol = 1.0e-9)
    row_t_ads = table6_operating(smoke["case"]["P_L"]).t_ads
    @test nominal["t_ads_factor"] ≈ nominal["t_ads_s"] / row_t_ads rtol = 1.0e-12
    departure = only(nominal["departures"])
    @test departure["factor"] ≈ nominal["t_ads_factor"] rtol = 1.0e-12
    k = nominal["evaluation"]
    for file in ("performance.csv", "step_end_profiles.csv", "css.csv", "timing.csv", "bed_end_flows.csv")
        @test isfile(joinpath(directory, "iter$(k)_$file"))
    end
    @test first(readlines(joinpath(directory, "iter$(k)_performance.csv"))) ==
        join(["cycle"; sandbox_global(NR_SANDBOX, :PERFORMANCE_HEADER)], ',')
    @test first(readlines(joinpath(directory, "iter$(k)_css.csv"))) == join(sandbox_global(NR_SANDBOX, :CSS_HEADER), ',')
    iterates = readlines(joinpath(directory, "iterates.csv"))
    @test first(iterates) == join(sandbox_global(NR_SANDBOX, :ITERATES_HEADER), ',')
    @test length(iterates) - 1 <= 2 + ceil(Int, log2(round(Int, (retune["t_ads_high"] - t_low) / Δ)))
    # Nothing was written in the repository.
    @test before == after
end
