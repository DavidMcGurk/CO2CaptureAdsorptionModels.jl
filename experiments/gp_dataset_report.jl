# Dataset report of the PSE Gaussian processes (docs/plans/pse-gaussian-processes.md,
# Sec. 3 and Sec. 11.1): reads the training-data run directories listed in an array
# check's batch.toml, checks every one against the run list, and writes counts, coverage,
# outcome ranges and autocorrelations into its own run directory. Writes no model result
# and never writes to the run directories it reads.
#
#     julia --project experiments/gp_dataset_report.jl experiments/configs/gp_dataset_report.toml
#
# Outputs: counts.csv (per run: class, plant, policy, cycles after warm-up, samples),
# groups.csv (the same summed by class, plant and policy), coverage.csv (per class:
# decision ranges against the bounds, feed range, samples in the held-out band),
# outcomes.csv (per class and plant: ranges of Pu, Re and beta over cycles) and
# autocorrelation.csv (per run: lag autocorrelations of Pu, Re and beta over cycles, and
# the perturbation's share of the variance of each decision). Times in s, pressures in Pa.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using TOML: TOML

# The pilot report's statistics (tested by TD15), in their own module: the script defines
# its own `main`.
const TRAINING_REPORT = Module(:TrainingReport)
Base.include(TRAINING_REPORT, joinpath(@__DIR__, "mpc_training_report.jl"))

const TOP_ENTRIES = ("seed", "inputs", "statistics")
const INPUT_ENTRIES = ("batch", "run_list", "runs_root", "bounds_from", "band_from")
const STATISTICS_ENTRIES = ("lags",)

"""
    checked_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}) -> AbstractDict

The table `name` of the config, refusing a missing table, a missing entry or an unknown one.
"""
function checked_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}})
    haskey(config, name) || throw(ArgumentError("config: no [$name] table"))
    table = config[name]
    unknown = setdiff(keys(table), entries)
    isempty(unknown) || throw(ArgumentError("config [$name]: unknown entries $(sort!(collect(unknown)))"))
    missing_ = setdiff(entries, keys(table))
    isempty(missing_) || throw(ArgumentError("config [$name]: missing entries $(sort!(collect(missing_)))"))
    return table
end

"""
    repository_path(path::AbstractString, repository::AbstractString) -> String

`path` if absolute, otherwise relative to `repository`.
"""
repository_path(path::AbstractString, repository::AbstractString) = isabspath(path) ? String(path) : joinpath(repository, path)

"""
    csv_text(header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> String

CSV text with `header` and one line per row (a vector of values written with `string`).
"""
csv_text(header::AbstractVector{<:AbstractString}, rows::AbstractVector) =
    join(vcat([join(header, ",")], [join(string.(r), ",") for r in rows]), "\n") * "\n"

"""
    after_warmup(directory::AbstractString, file::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file `file` of a run directory with `warmup = false`.
"""
after_warmup(directory::AbstractString, file::AbstractString) =
    filter(r -> r["warmup"] == "false", TRAINING_REPORT.read_table(joinpath(directory, file)))

"""
    column(rows::AbstractVector{<:AbstractDict}, name::AbstractString) -> Vector{Float64}

The column `name` of CSV rows as numbers.
"""
column(rows::AbstractVector{<:AbstractDict}, name::AbstractString) = [parse(Float64, r[name]) for r in rows]

"""
    cycle_series(info::GPRunInfo) -> NamedTuple

The cycles after the warm-up of a run, in order: `Pu`, `Re`, `beta`, the decisions
`t_ads_s`, `P_I_Pa` and their perturbations `delta_t_ads_s`, `delta_P_I_Pa`.
"""
function cycle_series(info::GPRunInfo)
    cycles, decisions = after_warmup(info.directory, "cycles.csv"), after_warmup(info.directory, "decisions.csv")
    col = column
    return (;
        Pu = col(cycles, "Pu"), Re = col(cycles, "Re"), beta = col(cycles, "beta"), t_ads_s = col(decisions, "t_ads_s"),
        P_I_Pa = col(decisions, "P_I_Pa"), delta_t_ads_s = col(decisions, "delta_t_ads_s"),
        delta_P_I_Pa = col(decisions, "delta_P_I_Pa"),
    )
end

"""
    report_settings(config::AbstractDict) -> NamedTuple

The checked config: `inputs` (the `[inputs]` table: `batch`, `run_list`, `runs_root`,
`bounds_from`, `band_from`, paths relative to the repository root or absolute) and `lags`
(the autocorrelation lags in cycles, positive integers). Refuses missing, unknown or
invalid entries; requires the top-level `seed` of every config.
"""
function report_settings(config::AbstractDict)
    unknown = setdiff(keys(config), TOP_ENTRIES)
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(sort!(collect(unknown)))"))
    CO2CaptureAdsorptionModels.config_seed(config)
    inputs = checked_table(config, "inputs", INPUT_ENTRIES)
    all(v -> v isa AbstractString, values(inputs)) || throw(ArgumentError("config [inputs]: every entry is a path"))
    lags = checked_table(config, "statistics", STATISTICS_ENTRIES)["lags"]
    (lags isa AbstractVector && !isempty(lags) && all(l -> l isa Integer && l >= 1, lags)) ||
        throw(ArgumentError("config [statistics]: lags = $(repr(lags)); positive integers are needed"))
    return (; inputs, lags = Int.(lags))
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Run the report for the config at `config_path` and return its run directory. Refuses,
before writing anything, unless every member of the batch has a complete run directory
under `runs_root` whose `run_label` matches the member's label and whose stem and class
agree with the run list, and the class counts equal the run list's.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    settings = report_settings(TOML.parsefile(config_path))
    inputs = settings.inputs
    path = name -> repository_path(inputs[name], repository)
    entries = read_run_list(path("run_list"))
    batch = TOML.parsefile(path("batch"))
    bounds = TOML.parsefile(path("bounds_from"))["decision_bounds"]
    band = Tuple(Float64.(TOML.parsefile(path("band_from"))["held_out"]["y_feed"]))
    infos = GPRunInfo[]
    for member in batch["members"]
        directory = joinpath(path("runs_root"), basename(member["run_directory"]))
        isdir(directory) || throw(ArgumentError("batch member $(member["label"]): no run directory $directory"))
        info = gp_run_info(directory, entries)
        label = TOML.parsefile(joinpath(directory, "provenance.toml"))["run_label"]
        label == member["label"] ||
            throw(ArgumentError("run $(info.run_id): run_label $label, the batch says $(member["label"])"))
        push!(infos, info)
    end
    for class in ("training", "test")
        found, listed = count(i -> i.class == class, infos), count(e -> e.class == class, entries)
        found == listed || throw(ArgumentError("$found $class runs in the batch, $listed in the run list"))
    end
    samples = Dict(i.run_id => gp_samples(i) for i in infos)
    series = Dict(i.run_id => cycle_series(i) for i in infos)

    run = start_run("gp_dataset_report", config_path; root, repository)
    count_rows = [
        [i.run_id, i.stem, i.class, i.plant, i.policy, length(series[i.run_id].Pu), length(samples[i.run_id])] for i in infos
    ]
    write_output(run, "counts.csv", csv_text(["run_id", "stem", "class", "plant", "policy", "cycles", "samples"], count_rows))
    group_rows = Vector{Any}[]
    for key in sort!(unique([(i.class, i.plant, i.policy) for i in infos]))
        members = filter(i -> (i.class, i.plant, i.policy) == key, infos)
        push!(
            group_rows, [
                key..., length(members), sum(i -> length(series[i.run_id].Pu), members),
                sum(i -> length(samples[i.run_id]), members),
            ],
        )
    end
    write_output(run, "groups.csv", csv_text(["class", "plant", "policy", "runs", "cycles", "samples"], group_rows))
    coverage_rows = Vector{Any}[]
    for class in ("training", "test")
        s = reduce(vcat, (samples[i.run_id] for i in infos if i.class == class); init = GPSample{Float64}[])
        isempty(s) && continue
        t, p, y = [x.t_ads_s for x in s], [x.P_I_Pa for x in s], [x.y_feed for x in s]
        push!(
            coverage_rows, [
                class, minimum(t), maximum(t), bounds["t_ads_min"], bounds["t_ads_max"], minimum(p), maximum(p),
                bounds["P_I_min"], bounds["P_I_max"], minimum(y), maximum(y), band[1], band[2],
                count(v -> in_band(v, band), y), length(y),
            ],
        )
    end
    write_output(
        run, "coverage.csv", csv_text(
            [
                "class", "t_ads_min_s", "t_ads_max_s", "t_ads_bound_min_s", "t_ads_bound_max_s", "P_I_min_Pa",
                "P_I_max_Pa", "P_I_bound_min_Pa", "P_I_bound_max_Pa", "y_feed_min", "y_feed_max", "band_lo",
                "band_hi", "samples_in_band", "samples",
            ], coverage_rows,
        ),
    )
    outcome_rows = Vector{Any}[]
    for key in sort!(unique([(i.class, i.plant) for i in infos]))
        members = filter(i -> (i.class, i.plant) == key, infos)
        row = Any[key...]
        for name in (:Pu, :Re, :beta)
            values = reduce(vcat, (getfield(series[i.run_id], name) for i in members))
            append!(row, [minimum(values), maximum(values)])
        end
        push!(outcome_rows, row)
    end
    write_output(
        run, "outcomes.csv",
        csv_text(["class", "plant", "Pu_min", "Pu_max", "Re_min", "Re_max", "beta_min", "beta_max"], outcome_rows),
    )
    lags = settings.lags
    header = vcat(
        ["run_id"], ["$(name)_lag$(l)" for name in ("Pu", "Re", "beta") for l in lags],
        ["share_t_ads", "share_P_I"],
    )
    auto_rows = Vector{Any}[]
    for i in infos
        s = series[i.run_id]
        row = Any[i.run_id]
        for name in (:Pu, :Re, :beta), l in lags
            push!(row, TRAINING_REPORT.autocorrelation(getfield(s, name), l))
        end
        push!(row, TRAINING_REPORT.variance_share(s.delta_t_ads_s, s.t_ads_s))
        push!(row, TRAINING_REPORT.variance_share(s.delta_P_I_Pa, s.P_I_Pa))
        push!(auto_rows, row)
    end
    write_output(run, "autocorrelation.csv", csv_text(header, auto_rows))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[1])
end
