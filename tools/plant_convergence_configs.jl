# Configs of the plant grid convergence at the MPC nominal point
# (docs/plans/mpc-plant-grid-convergence.md, Sec. 6): one experiments/css_cycle.jl config
# per level of the level file, with the frozen settings of the retune run's config copy
# (numerics, [css], [case], [execution], seed; first_dt scaled with max_dt) and the
# departure operating.t_ads = t_ads_factor of its nominal.toml, and the launcher batch.
# Generated files, never edited by hand. Regenerate into an absent directory:
#     julia --project tools/plant_convergence_configs.jl tools/plant_convergence_levels.toml experiments/configs/plant_convergence
# The controller model of item 5 (A) of docs/plans/mpc-official-runs.md uses the same tool:
#     julia --project tools/plant_convergence_configs.jl tools/controller_model_levels.toml experiments/configs/controller_model
using TOML: TOML

"""
    retune_inputs(results::AbstractString, run::AbstractString) -> NamedTuple

The retune run `run` under the results root `results`: its config copy (`config.toml`)
and `t_ads_factor` (1) from its `nominal.toml`. Refuses a missing run or file, a missing
`t_ads_factor`, a result not flagged `monotone = true`, and a config with departures of
its own, naming the file and the key.
"""
function retune_inputs(results::AbstractString, run::AbstractString)
    directory = joinpath(results, run)
    isdir(directory) || throw(ArgumentError("the retune run $run is not under $results"))
    nominal_path = joinpath(directory, "nominal.toml")
    isfile(nominal_path) || throw(ArgumentError("$nominal_path does not exist"))
    nominal = TOML.parsefile(nominal_path)
    factor = get(nominal, "t_ads_factor", nothing)
    (factor isa Real && !(factor isa Bool) && isfinite(factor) && factor > 0) ||
        throw(ArgumentError("$nominal_path: t_ads_factor must be a positive number, got $(repr(factor))"))
    get(nominal, "monotone", nothing) === true ||
        throw(ArgumentError("$nominal_path: monotone must be true (plan Sec. 6), got $(repr(get(nominal, "monotone", nothing)))"))
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    isempty(get(config, "departures", Dict{String, Any}())) ||
        throw(ArgumentError("$(joinpath(directory, "config.toml")): the retune config has departures of its own"))
    return (; config, factor = Float64(factor))
end

"""
    config_name(ncells::Integer, max_dt::Real; prefix::AbstractString = "pg_newton") -> String

The file name of the level (`ncells`, `max_dt` in s): `<prefix>_n<N>_dt<1/max_dt>.toml`.
"""
function config_name(ncells::Integer, max_dt::Real; prefix::AbstractString = "pg_newton")
    steps = round(Int, 1 / max_dt)
    isapprox(steps * max_dt, 1; rtol = 1.0e-12) || throw(ArgumentError("max_dt = $max_dt s is not 1/k s for an integer k"))
    return "$(prefix)_n$(ncells)_dt$(steps).toml"
end

"""
    level_config(retune::AbstractDict, factor::Real, ncells::Integer, max_dt::Real) -> Dict{String, Any}

The css_cycle config of one level: the retune config's seed, `[case]`, `[css]` and
`[execution]`, its `[numerics]` with `ncells`, `max_dt` (s) and `first_dt` scaled by
the retune's `first_dt`/`max_dt`, and `[departures] operating.t_ads = factor`.
"""
function level_config(retune::AbstractDict, factor::Real, ncells::Integer, max_dt::Real)
    numerics = retune["numerics"]
    return Dict{String, Any}(
        "seed" => retune["seed"], "case" => retune["case"], "css" => retune["css"], "execution" => retune["execution"],
        "numerics" => Dict{String, Any}(
            "ncells" => ncells, "max_dt" => max_dt, "first_dt" => max_dt * numerics["first_dt"] / numerics["max_dt"],
            "keep_step_pattern" => numerics["keep_step_pattern"], "nonlinear_tolerance" => numerics["nonlinear_tolerance"],
        ),
        "departures" => Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => factor)),
    )
end

"""
    main(level_file::AbstractString, output::AbstractString; results::AbstractString = "results") -> String

Write the configs and `batch.toml` of the level file into the new directory `output`,
from the retune run it names under the results root `results`; return `output`. Refuses
an existing `output`; the inputs are checked before anything is written. The level file's
optional `prefix`, `config_dir`, `title` and `batch_title` name the configs, the directory
the batch lists them in, and the header lines; their defaults are the plant grid
convergence's.
"""
function main(level_file::AbstractString, output::AbstractString; results::AbstractString = "results")
    ispath(output) && throw(ArgumentError("$output exists; regenerate into an absent directory"))
    levels = TOML.parsefile(level_file)
    run = levels["retune_run"]
    prefix = get(levels, "prefix", "pg_newton")
    config_dir = get(levels, "config_dir", "experiments/configs/plant_convergence")
    title = get(levels, "title", "Plant grid convergence at the MPC nominal point (docs/plans/mpc-plant-grid-convergence.md).")
    batch_title = get(levels, "batch_title", "Batch of the plant grid convergence at the nominal point")
    inputs = retune_inputs(results, run)
    # Longest first: the finest step, then, at equal steps, the finest grid.
    ordered = sort([(level["ncells"], Float64(level["max_dt"])) for level in levels["levels"]]; by = l -> (l[2], -l[1]))
    files = Dict{String, String}()
    for (ncells, max_dt) in ordered
        header = "# Generated by tools/plant_convergence_configs.jl from tools/$(basename(level_file)) and the\n" *
            "# retune run $run (config.toml, nominal.toml); do not edit.\n" *
            "# $title\n"
        files[config_name(ncells, max_dt; prefix)] = header * sprint(io -> TOML.print(io, level_config(inputs.config, inputs.factor, ncells, max_dt); sorted = true))
    end
    members = [
        Dict{String, Any}("config" => "$config_dir/$(config_name(n, dt; prefix))", "replicates" => 1, "script" => "experiments/css_cycle.jl")
            for (n, dt) in ordered
    ]
    batch = Dict{String, Any}("prepare" => true, "seed" => 1, "phases" => [Dict{String, Any}("concurrency" => levels["concurrency"], "members" => members)])
    files["batch.toml"] = "# $batch_title; generated, do not edit.\n" *
        "# Run from the repository root: julia --project experiments/launch.jl $config_dir/batch.toml\n" *
        sprint(io -> TOML.print(io, batch; sorted = true))
    mkpath(output)
    for (name, text) in files
        write(joinpath(output, name), text)
    end
    return output
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) in (2, 3) || error("usage: julia --project tools/plant_convergence_configs.jl <levels.toml> <output directory> [results root]")
    main(ARGS[1], ARGS[2]; results = length(ARGS) == 3 ? ARGS[3] : "results")
end
