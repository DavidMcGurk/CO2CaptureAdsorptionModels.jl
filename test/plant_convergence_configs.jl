# Tests PG1-PG3 of docs/plans/mpc-plant-grid-convergence.md (Sec. 6), and CM0 (a), (b) of
# docs/plans/mpc-official-runs.md (item 5 (A), Sec. 3.5):
# tools/plant_convergence_configs.jl writes the css_cycle configs and the launcher batch of
# the plant grid convergence at the nominal point, taking the frozen settings from the
# retune run's config copy and the t_ads factor from its nominal.toml. Nothing is simulated;
# everything is written under mktempdir().
using CO2CaptureAdsorptionModels
using TOML: TOML

@isdefined(call_sandbox) || include("sandbox.jl")

const PG_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
const PG_LEVELS = joinpath(PG_REPOSITORY, "tools", "plant_convergence_levels.toml")
const PG_COMMITTED = joinpath(PG_REPOSITORY, "experiments", "configs", "plant_convergence")
# Item 5 (A) of docs/plans/mpc-official-runs.md: the same tool on the controller-model level file.
const CM_LEVELS = joinpath(PG_REPOSITORY, "tools", "controller_model_levels.toml")
const CM_COMMITTED = joinpath(PG_REPOSITORY, "experiments", "configs", "controller_model")

"""
    pg_generator() -> Module

A fresh module with tools/plant_convergence_configs.jl included.
"""
function pg_generator()
    sandbox = Module(gensym(:plant_convergence_configs))
    Base.include(sandbox, joinpath(PG_REPOSITORY, "tools", "plant_convergence_configs.jl"))
    return sandbox
end

"""
    pg_retune_root(run::AbstractString, nominal::AbstractDict) -> String

A temporary results root holding a run directory `run` with a copy of the committed
retune config as its config.toml and `nominal` as its nominal.toml; return the root.
"""
function pg_retune_root(run::AbstractString, nominal::AbstractDict)
    root = mktempdir()
    directory = mkpath(joinpath(root, run))
    cp(joinpath(PG_REPOSITORY, "experiments", "configs", "nominal_retune.toml"), joinpath(directory, "config.toml"))
    open(io -> TOML.print(io, nominal), joinpath(directory, "nominal.toml"), "w")
    return root
end

"""
    pg_files(directory::AbstractString) -> Dict{String, Vector{UInt8}}

Every file directly in `directory`, by name, with its bytes.
"""
pg_files(directory::AbstractString) = Dict(name => read(joinpath(directory, name)) for name in readdir(directory))

const PG_GENERATOR = pg_generator()
pg_generate(levels::AbstractString, output::AbstractString, results::AbstractString) =
    Base.invokelatest(sandbox_global(PG_GENERATOR, :main), levels, output; results)

@testset "PG1: the generated configs take the frozen settings from the retune run and its t_ads factor, one per level, and the batch lists them all [plant grid convergence plan Sec. 2, 3, 6]" begin
    levels = TOML.parsefile(PG_LEVELS)
    run = levels["retune_run"]
    factor = 0.8125   # a test factor, exact in binary
    root = pg_retune_root(run, Dict{String, Any}("t_ads_factor" => factor, "monotone" => true))
    output = joinpath(mktempdir(), "configs")
    pg_generate(PG_LEVELS, output, root)
    retune = TOML.parsefile(joinpath(PG_REPOSITORY, "experiments", "configs", "nominal_retune.toml"))
    expected = Set((level["ncells"], level["max_dt"]) for level in levels["levels"])
    configs = [name for name in readdir(output) if name != "batch.toml"]
    @test length(configs) == length(expected)
    css_cycle = Module(gensym(:css_cycle))
    Base.include(css_cycle, joinpath(PG_REPOSITORY, "experiments", "css_cycle.jl"))
    seen = Set{Tuple{Int, Float64}}()
    for name in configs
        config = TOML.parsefile(joinpath(output, name))
        n, dt = config["numerics"]["ncells"], config["numerics"]["max_dt"]
        push!(seen, (n, dt))
        @test config["case"] == retune["case"]
        @test config["css"] == retune["css"]
        @test config["execution"] == retune["execution"]
        @test config["numerics"]["nonlinear_tolerance"] == retune["numerics"]["nonlinear_tolerance"]
        @test config["numerics"]["keep_step_pattern"] == retune["numerics"]["keep_step_pattern"]
        @test config["numerics"]["first_dt"] ≈ dt * retune["numerics"]["first_dt"] / retune["numerics"]["max_dt"] rtol = 1.0e-12
        @test config["departures"] == Dict("operating" => Dict("t_ads" => factor))
        @test config["seed"] == retune["seed"]
        # Each config passes css_cycle.jl's own checks.
        @test call_sandbox(css_cycle, :css_cycle_settings, config) isa NamedTuple
        @test only(call_sandbox(css_cycle, :config_departures, config)) == ((:operating, :t_ads) => factor)
        @test occursin(run, read(joinpath(output, name), String))
    end
    @test seen == expected
    batch = TOML.parsefile(joinpath(output, "batch.toml"))
    members = only(batch["phases"])["members"]
    @test only(batch["phases"])["concurrency"] == levels["concurrency"]
    @test Set(basename(member["config"]) for member in members) == Set(configs)
    @test all(member -> member["script"] == "experiments/css_cycle.jl" && member["replicates"] == 1, members)
    # Longest first: the step levels from the finest, then the grid levels from the finest.
    order = [(m = TOML.parsefile(joinpath(output, basename(member["config"])))["numerics"]; (m["max_dt"], -m["ncells"])) for member in members]
    @test issorted(order)
end

@testset "PG2: the generator is deterministic, and the committed configs are what it writes from their own factor [plant grid convergence plan Sec. 6; EB22 precedent]" begin
    committed = pg_files(PG_COMMITTED)
    @test haskey(committed, "batch.toml")
    factors = unique(
        TOML.parsefile(joinpath(PG_COMMITTED, name))["departures"]["operating"]["t_ads"] for name in keys(committed) if name != "batch.toml"
    )
    factor = only(factors)
    run = TOML.parsefile(PG_LEVELS)["retune_run"]
    root = pg_retune_root(run, Dict{String, Any}("t_ads_factor" => factor, "monotone" => true))
    first_output, second_output = joinpath(mktempdir(), "a"), joinpath(mktempdir(), "b")
    pg_generate(PG_LEVELS, first_output, root)
    pg_generate(PG_LEVELS, second_output, root)
    @test pg_files(first_output) == pg_files(second_output)
    @test pg_files(first_output) == committed
end

@testset "PG3: a missing or non-monotone retune result, or a retune config with departures, is refused, naming the file and the key [plant grid convergence plan Sec. 6]" begin
    run = TOML.parsefile(PG_LEVELS)["retune_run"]
    for (nominal, key) in (
            (Dict{String, Any}("monotone" => true), "t_ads_factor"),
            (Dict{String, Any}("t_ads_factor" => 0.9, "monotone" => false), "monotone"),
            (Dict{String, Any}("t_ads_factor" => 0.9), "monotone"),
        )
        root = pg_retune_root(run, nominal)
        output = joinpath(mktempdir(), "configs")
        error = try
            pg_generate(PG_LEVELS, output, root)
            nothing
        catch e
            e
        end
        @test error isa ArgumentError
        @test occursin("nominal.toml", error.msg) && occursin(key, error.msg)
        @test !isdir(output)
    end
    # No run directory at all.
    error = try
        pg_generate(PG_LEVELS, joinpath(mktempdir(), "configs"), mktempdir())
        nothing
    catch e
        e
    end
    @test error isa ArgumentError && occursin(run, error.msg)
    # A retune config with a departure of its own.
    root = pg_retune_root(run, Dict{String, Any}("t_ads_factor" => 0.9, "monotone" => true))
    config = TOML.parsefile(joinpath(root, run, "config.toml"))
    config["departures"] = Dict{String, Any}("ldf" => Dict{String, Any}("D_m" => 2.0))
    open(io -> TOML.print(io, config), joinpath(root, run, "config.toml"), "w")
    @test_throws ArgumentError pg_generate(PG_LEVELS, joinpath(mktempdir(), "configs"), root)
    # An output directory that exists already.
    @test_throws ArgumentError pg_generate(PG_LEVELS, mktempdir(), pg_retune_root(run, Dict{String, Any}("t_ads_factor" => 0.9, "monotone" => true)))
end

@testset "CM0 (a): the controller-model level file gives N = 30 configs at 1, 1/2 and 1/4 s with the plant's frozen settings, named by its prefix, and a batch in its own directory [official-runs plan Sec. 3.5, item 5 (A)]" begin
    levels = TOML.parsefile(CM_LEVELS)
    run = levels["retune_run"]
    factor = 0.8125   # a test factor, exact in binary
    root = pg_retune_root(run, Dict{String, Any}("t_ads_factor" => factor, "monotone" => true))
    output = joinpath(mktempdir(), "configs")
    pg_generate(CM_LEVELS, output, root)
    retune = TOML.parsefile(joinpath(PG_REPOSITORY, "experiments", "configs", "nominal_retune.toml"))
    @test Set(readdir(output)) == Set(["batch.toml", "cm_newton_n30_dt1.toml", "cm_newton_n30_dt2.toml", "cm_newton_n30_dt4.toml"])
    for (name, dt) in (("cm_newton_n30_dt1.toml", 1.0), ("cm_newton_n30_dt2.toml", 0.5), ("cm_newton_n30_dt4.toml", 0.25))
        text = read(joinpath(output, name), String)
        config = TOML.parsefile(joinpath(output, name))
        @test config["numerics"]["ncells"] == 30
        @test config["numerics"]["max_dt"] == dt
        @test config["numerics"]["first_dt"] ≈ dt * retune["numerics"]["first_dt"] / retune["numerics"]["max_dt"] rtol = 1.0e-12
        @test config["numerics"]["nonlinear_tolerance"] == retune["numerics"]["nonlinear_tolerance"]
        @test config["case"] == retune["case"] && config["css"] == retune["css"] && config["execution"] == retune["execution"]
        @test config["departures"] == Dict("operating" => Dict("t_ads" => factor))
        @test occursin("tools/controller_model_levels.toml", text) && occursin(levels["title"], text) && occursin(run, text)
        # Nothing of the plant grid convergence but the tool's own name: not its directory, not its plan.
        @test !occursin("configs/plant_convergence", text) && !occursin("mpc-plant-grid-convergence", text)
    end
    batch_text = read(joinpath(output, "batch.toml"), String)
    @test startswith(batch_text, "# " * levels["batch_title"])
    members = only(TOML.parsefile(joinpath(output, "batch.toml"))["phases"])["members"]
    @test [member["config"] for member in members] == [
        "experiments/configs/controller_model/cm_newton_n30_dt4.toml",
        "experiments/configs/controller_model/cm_newton_n30_dt2.toml",
        "experiments/configs/controller_model/cm_newton_n30_dt1.toml",
    ]
end

@testset "CM0 (b): the committed controller-model configs are what the tool writes from their own factor [official-runs plan Sec. 3.5; EB22 precedent]" begin
    committed = pg_files(CM_COMMITTED)
    factor = only(unique(TOML.parsefile(joinpath(CM_COMMITTED, name))["departures"]["operating"]["t_ads"] for name in keys(committed) if name != "batch.toml"))
    # The same factor as the committed plant-convergence configs: both come from the kept retune.
    @test factor == only(unique(TOML.parsefile(joinpath(PG_COMMITTED, name))["departures"]["operating"]["t_ads"] for name in readdir(PG_COMMITTED) if name != "batch.toml"))
    root = pg_retune_root(TOML.parsefile(CM_LEVELS)["retune_run"], Dict{String, Any}("t_ads_factor" => factor, "monotone" => true))
    output = joinpath(mktempdir(), "configs")
    pg_generate(CM_LEVELS, output, root)
    @test pg_files(output) == committed
end
