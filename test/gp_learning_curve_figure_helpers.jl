# Fixture writers of the learning-curve figure tests (test/gp_learning_curve_figure.jl):
# three small learning-curve run directories (config.toml and curve.csv in the form
# experiments/gp_learning_curve.jl writes them), one per output, whose measure values are
# dyadic, so that each mean over run orders is exact in floating point. Holds no test sets.
using CO2CaptureAdsorptionModels
using TOML

# Two plants (not in alphabetical order, so that the rows' plant order is the config's),
# two sizes and three run orders.
const LF_PLANTS = ["severe1", "mild1"]
const LF_SIZES = [0, 25]
const LF_ORDERS = 3
const LF_DOMAIN = [0.12, 0.15]
const LF_MEASURES = ("mean_nlpd", "rmse", "coverage_0.9", "coverage_0.95")
const LF_CURVE_HEADER = [
    "plant", "order", "n", "samples", "scored_runs", "scored_samples", "mean_nlpd", "rmse", "mean_error",
    "coverage_0.5", "coverage_0.9", "coverage_0.95", "coverage_0.99", "converged", "iterations", "gradient_norm", "bound",
]
# Spread of the three orders' values about their mean.
const LF_SPREAD = 1 / 16

"""
    lf_mean(output::AbstractString, plant::AbstractString, n::Integer, measure::AbstractString) -> Float64

The fixture's mean over run orders of `measure` at (output, plant, n): a sum of dyadic
terms, distinct for every combination of the fixture.
"""
function lf_mean(output::AbstractString, plant::AbstractString, n::Integer, measure::AbstractString)
    o = findfirst(==(output), CO2CaptureAdsorptionModels.GP_OUTPUTS)
    p = findfirst(==(plant), LF_PLANTS)
    k = findfirst(==(n), LF_SIZES)
    j = findfirst(==(measure), LF_MEASURES)
    return o + p / 2 + k / 4 + j / 8
end

"""
    lf_offset(plant::AbstractString, n::Integer, order::Integer) -> Float64

The fixture's offset of run order `order` from the mean: -LF_SPREAD, 0 or +LF_SPREAD,
permuted by plant and n so that the minimum and maximum are not always at the same order.
"""
lf_offset(plant::AbstractString, n::Integer, order::Integer) =
    LF_SPREAD * (mod(order + findfirst(==(plant), LF_PLANTS) + findfirst(==(n), LF_SIZES), 3) - 1)

"""
    lf_config(output::AbstractString; plants::AbstractVector = LF_PLANTS, sizes::AbstractVector = LF_SIZES, orders::Integer = LF_ORDERS, domain::AbstractVector = LF_DOMAIN, kind::AbstractString = "M1") -> Dict{String, Any}

The [model] and [learning] tables of a learning-curve run's config.toml, with the entries
the figure reads and the others of the kept runs' form.
"""
function lf_config(
        output::AbstractString; plants::AbstractVector = LF_PLANTS, sizes::AbstractVector = LF_SIZES, orders::Integer = LF_ORDERS,
        domain::AbstractVector = LF_DOMAIN, kind::AbstractString = "M1",
    )
    model = Dict{String, Any}(
        "kind" => kind, "output" => output, "inputs" => ["t_ads_s", "y_feed"], "inducing" => 4, "samples_per_cycle" => 1,
        "optimise_inducing" => false, "fit_runs" => "training", "score_runs" => "test",
    )
    learning = Dict{String, Any}(
        "plants" => collect(plants), "sizes" => collect(sizes), "orders" => orders, "warm_start" => true, "restarts" => 1,
        "domain" => collect(domain),
    )
    return Dict{String, Any}("seed" => 1, "model" => model, "learning" => learning)
end

"""
    lf_rows(output::AbstractString; plants::AbstractVector = LF_PLANTS, sizes::AbstractVector = LF_SIZES, orders::Integer = LF_ORDERS) -> Vector{Vector{Any}}

The rows of the fixture's curve.csv for `output`, in the script's order (plant, order,
n): each measure `lf_mean + lf_offset`; the columns the figure does not read hold values
far from every measure's.
"""
function lf_rows(
        output::AbstractString; plants::AbstractVector = LF_PLANTS, sizes::AbstractVector = LF_SIZES, orders::Integer = LF_ORDERS,
    )
    value = (plant::AbstractString, n::Integer, order::Integer, measure::AbstractString) ->
    plant in LF_PLANTS && n in LF_SIZES ? lf_mean(output, plant, n, measure) + lf_offset(plant, n, order) : 7.0 + order / 8
    return [
        Any[
            plant, order, n, 20 + n, 2, 10, value(plant, n, order, "mean_nlpd"), value(plant, n, order, "rmse"), -100.0,
            -200.0, value(plant, n, order, "coverage_0.9"), value(plant, n, order, "coverage_0.95"), -300.0, true, 5, 1.0e-5, 400.0,
        ]
            for plant in plants for order in 1:orders for n in sizes
    ]
end

"""
    write_lf_run(directory::AbstractString, config::AbstractDict, rows::AbstractVector) -> String

Write a learning-curve run directory holding `config` as config.toml and `rows` as
curve.csv under LF_CURVE_HEADER; returns `directory`.
"""
function write_lf_run(directory::AbstractString, config::AbstractDict, rows::AbstractVector)
    mkpath(directory)
    open(io -> TOML.print(io, config), joinpath(directory, "config.toml"), "w")
    lines = vcat([join(LF_CURVE_HEADER, ",")], [join(string.(r), ",") for r in rows])
    write(joinpath(directory, "curve.csv"), join(lines, "\n") * "\n")
    return directory
end

"""
    lf_fixture(parent::AbstractString) -> Dict{String, String}

The three fixture runs under `parent`, one per output of GP_OUTPUTS
(`parent/learning_<output>`); returns their directories by output.
"""
function lf_fixture(parent::AbstractString)
    return Dict(
        output => write_lf_run(joinpath(parent, "learning_$(output)"), lf_config(output), lf_rows(output))
            for output in CO2CaptureAdsorptionModels.GP_OUTPUTS
    )
end

"""
    lf_figure_config(parent::AbstractString, runs::AbstractVector{<:AbstractString}; name::AbstractString = "figure") -> String

The committed smoke config of experiments/gp_learning_curve_figure.jl with
`[inputs] learning_runs = runs`, written to `parent/<name>.toml`; returns its path.
"""
function lf_figure_config(parent::AbstractString, runs::AbstractVector{<:AbstractString}; name::AbstractString = "figure")
    config = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "gp", "learning_figure_smoke.toml"))
    config["inputs"]["learning_runs"] = collect(runs)
    path = joinpath(parent, "$(name).toml")
    open(io -> TOML.print(io, config), path, "w")
    return path
end

"""
    lf_sandbox() -> Module

A module holding experiments/gp_learning_curve_figure.jl, for calling its functions.
"""
function lf_sandbox()
    sandbox = Module(gensym(:gp_learning_curve_figure))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "gp_learning_curve_figure.jl"))
    return sandbox
end

"""
    lf_call(sandbox::Module, name::Symbol, args::Any...) -> Any

Call the function `name` of `sandbox` with `args`.
"""
lf_call(sandbox::Module, name::Symbol, args::Any...) = Base.invokelatest(Base.invokelatest(getglobal, sandbox, name), args...)

"""
    lf_run(config_path::AbstractString, root::AbstractString) -> String

Run experiments/gp_learning_curve_figure.jl on `config_path` with the results root
`root`; returns the run directory.
"""
function lf_run(config_path::AbstractString, root::AbstractString)
    main = Base.invokelatest(getglobal, lf_sandbox(), :main)
    return Base.invokelatest(main, config_path; root = mkpath(root))
end
