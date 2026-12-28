# Figure data of the learning curves (docs/plans/pse-gaussian-processes.md, Sec. 7,
# Figure): reads the curve.csv of one kept learning-curve run per output
# (experiments/gp_learning_curve.jl) and writes figure_data.csv, per output, mismatched
# plant, n and measure (mean NLPD, RMSE, coverage at 0.9 and 0.95), the mean over run orders
# and its minimum and maximum. The runs must agree in the settings read from each run's
# config.toml ([model] kind, [learning] plants, sizes, orders and domain) and hold one
# output each of Pu, Re and beta. The drawing is tools/figures/learning_curves.py, which
# only reads figure_data.csv. No randomness: the config's seed is recorded, not drawn from.
#
# Writes figure_data.csv (columns output, plant, n, measure, mean, min, max; rows by output
# Pu, Re, beta, then plant in the runs' order, then n ascending, then measure in the order
# above; values with `string`, which round-trips a Float64) and sources.toml (each run's
# directory, run ID, output and the SHA-256 of its curve.csv and config.toml).
#
#     julia --project experiments/gp_learning_curve_figure.jl experiments/configs/gp/learning_figure_<name>.toml
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using SHA: sha256
using TOML: TOML

Base.include(@__MODULE__, joinpath(@__DIR__, "common", "gp_common.jl"))

const FIGURE_TOP = ("seed", "inputs")
const FIGURE_INPUTS = ("learning_runs",)
# The measures of plan Sec. 7 (Figure), as curve.csv names its columns.
const FIGURE_MEASURES = ("mean_nlpd", "rmse", "coverage_0.9", "coverage_0.95")
# The settings the runs must share: (table, entry) of each run's config.toml.
const FIGURE_SETTINGS = (("model", "kind"), ("learning", "plants"), ("learning", "sizes"), ("learning", "orders"), ("learning", "domain"))

"""
    figure_settings(config::AbstractDict) -> NamedTuple

The checked config of a figure-data run: `learning_runs`, a non-empty list of distinct
learning-curve run directories, absolute or relative (`main` resolves them with `gp_path`:
a relative path whose first component is `results` from the results root in use, any other
from the repository). Refuses
unknown or missing entries and a missing seed.
"""
function figure_settings(config::AbstractDict)
    unknown = setdiff(keys(config), FIGURE_TOP)
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(sort!(collect(unknown)))"))
    CO2CaptureAdsorptionModels.config_seed(config)
    runs = gp_table(config, "inputs", FIGURE_INPUTS)["learning_runs"]
    runs isa AbstractVector && !isempty(runs) && all(r -> r isa AbstractString, runs) && allunique(runs) ||
        throw(ArgumentError("config [inputs]: learning_runs must be a non-empty list of distinct run directories, got $(runs)"))
    return (; learning_runs = String.(runs))
end

"""
    learning_run(directory::AbstractString) -> NamedTuple

The learning-curve run `directory`: its `output` ([model] output) and `settings` (the
entries of FIGURE_SETTINGS, by "table.entry") from its config.toml, read as written (not
through `learning_settings`, so that runs of earlier versions of the script, without
`cold_start`, are read), and `values[(plant, order, n)]`, the FIGURE_MEASURES of each row
of its curve.csv. Refuses a missing file, column or entry, a non-finite or unreadable
value, a row twice, a row outside the configured plants, orders and sizes, and a
(plant, n) without a row for each order.
"""
function learning_run(directory::AbstractString)
    config_path, curve_path = joinpath(directory, "config.toml"), joinpath(directory, "curve.csv")
    isfile(config_path) || throw(ArgumentError("$directory: no config.toml"))
    isfile(curve_path) || throw(ArgumentError("$directory: no curve.csv"))
    config = TOML.parsefile(config_path)
    entry = function (table::AbstractString, name::AbstractString)
        haskey(config, table) && haskey(config[table], name) || throw(ArgumentError("$directory: config.toml has no [$table] $name"))
        return config[table][name]
    end
    output = entry("model", "output")
    settings = Dict("$t.$e" => entry(t, e) for (t, e) in FIGURE_SETTINGS)
    plants, sizes, orders = settings["learning.plants"], settings["learning.sizes"], settings["learning.orders"]
    lines = readlines(curve_path)
    isempty(lines) && throw(ArgumentError("$curve_path: empty"))
    header = split(lines[1], ',')
    column = Dict(String(h) => k for (k, h) in enumerate(header))
    for name in ("plant", "order", "n", FIGURE_MEASURES...)
        haskey(column, name) || throw(ArgumentError("$curve_path: no column $name"))
    end
    values = Dict{Tuple{String, Int, Int}, Vector{Float64}}()
    for (row, line) in enumerate(lines[2:end])
        f = split(line, ',')
        length(f) == length(header) || throw(ArgumentError("$curve_path: row $row has $(length(f)) fields, the header $(length(header))"))
        key = (String(f[column["plant"]]), parse(Int, f[column["order"]]), parse(Int, f[column["n"]]))
        key[1] in plants && 1 <= key[2] <= orders && key[3] in sizes ||
            throw(ArgumentError("$curve_path: row $row (plant $(key[1]), order $(key[2]), n = $(key[3])) is outside the run's plants, orders and sizes"))
        haskey(values, key) && throw(ArgumentError("$curve_path: plant $(key[1]), order $(key[2]), n = $(key[3]) twice"))
        measures = map(FIGURE_MEASURES) do m
            v = tryparse(Float64, f[column[m]])
            v === nothing && throw(ArgumentError("$curve_path: row $row, $m: $(f[column[m]]) is not a number"))
            isfinite(v) || throw(ArgumentError("$curve_path: row $row, $m is $v"))
            v
        end
        values[key] = collect(measures)
    end
    for plant in plants, n in sizes, order in 1:orders
        haskey(values, (plant, order, n)) || throw(ArgumentError("$curve_path: plant $plant, n = $n has no row for order $order"))
    end
    return (; directory = String(directory), output, settings, values)
end

"""
    figure_runs(runs::AbstractVector{<:NamedTuple}) -> Vector

The runs of `runs` (`learning_run`) in the order of GP_OUTPUTS, one per output, after
checking that every run's FIGURE_SETTINGS equal the first run's. Refuses a difference
(naming the setting and both runs), an unknown output, an output in two runs and an
output in none.
"""
function figure_runs(runs::AbstractVector{<:NamedTuple})
    first_run = runs[1]
    for r in runs[2:end], (t, e) in FIGURE_SETTINGS
        a, b = first_run.settings["$t.$e"], r.settings["$t.$e"]
        isequal(a, b) || throw(ArgumentError("the learning runs differ in [$t] $e: $(first_run.directory) has $a, $(r.directory) has $b"))
    end
    by_output = Dict{String, NamedTuple}()
    for r in runs
        r.output in CO2CaptureAdsorptionModels.GP_OUTPUTS || throw(ArgumentError("$(r.directory): output $(r.output) unknown"))
        haskey(by_output, r.output) &&
            throw(ArgumentError("output $(r.output) is in two learning runs: $(by_output[r.output].directory) and $(r.directory)"))
        by_output[r.output] = r
    end
    for output in CO2CaptureAdsorptionModels.GP_OUTPUTS
        haskey(by_output, output) || throw(ArgumentError("output $output: no learning run among $([r.directory for r in runs])"))
    end
    return [by_output[o] for o in CO2CaptureAdsorptionModels.GP_OUTPUTS]
end

"""
    figure_rows(runs::AbstractVector{<:NamedTuple}) -> Vector{Vector{Any}}

The rows of figure_data.csv from the runs of `figure_runs`: for each run (output), plant in
the runs' order, n ascending and measure of FIGURE_MEASURES, the output, plant, n,
measure, and the mean (sum over orders 1, 2, ... divided by their number), minimum and
maximum over run orders of the measure.
"""
function figure_rows(runs::AbstractVector{<:NamedTuple})
    rows = Vector{Any}[]
    for r in runs
        orders = 1:r.settings["learning.orders"]
        for plant in r.settings["learning.plants"], n in sort(r.settings["learning.sizes"]), (j, measure) in enumerate(FIGURE_MEASURES)
            v = [r.values[(plant, o, n)][j] for o in orders]
            push!(rows, Any[r.output, plant, n, measure, sum(v) / length(v), minimum(v), maximum(v)])
        end
    end
    return rows
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Write the figure data of the learning runs of the config at `config_path` and return the
run directory. Every run is read and checked before the run directory is made. The runs
are resolved by `gp_path` with `results_root = root`: a relative path whose first
component is `results` is read from the results root in use, any other relative path from
`repository`; sources.toml lists each as the config gives it.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    settings = figure_settings(TOML.parsefile(config_path))
    runs = figure_runs([learning_run(gp_path(d, repository; results_root = root)) for d in settings.learning_runs])
    rows = figure_rows(runs)
    listed = Dict(gp_path(d, repository; results_root = root) => d for d in settings.learning_runs)
    sources = [
        Dict{String, Any}(
            "output" => r.output, "directory" => listed[r.directory], "run_id" => basename(normpath(r.directory)),
            "curve_sha256" => bytes2hex(open(sha256, joinpath(r.directory, "curve.csv"))),
            "config_sha256" => bytes2hex(open(sha256, joinpath(r.directory, "config.toml"))),
        ) for r in runs
    ]
    run = start_run("gp_learning_curve_figure", config_path; root, repository)
    write_output(run, "figure_data.csv", gp_csv(["output", "plant", "n", "measure", "mean", "min", "max"], rows))
    write_output(run, "sources.toml", sprint(TOML.print, Dict("runs" => sources)))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[1])
end
