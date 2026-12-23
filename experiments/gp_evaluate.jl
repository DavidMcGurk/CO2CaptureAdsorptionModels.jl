# Evaluation of one fit of the PSE Gaussian processes on the test runs
# (docs/plans/pse-gaussian-processes.md, Sec. 6; test list 3). Restores the fit from its
# run directory (fit.toml, samples.csv, inducing.csv and its config.toml; nothing is
# refitted), predicts every admissible, non-warm-up point of the split's test runs inside
# the evaluation domain, and writes bins.csv (error of the predictive mean per y_feed bin
# and plant group, with the physics prediction alone as reference when a physics table is
# given), calibration.csv (NLPD and coverage per run and region) and summary.toml (the
# excluded counts, the training range and, per region and plant group, the median, min
# and max across runs).
#
#     julia --project experiments/gp_evaluate.jl experiments/configs/gp/evaluate_<name>.toml
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using TOML: TOML

Base.include(@__MODULE__, joinpath(@__DIR__, "common", "gp_common.jl"))

const GV_TOP = ("seed", "execution", "inputs", "evaluation")
const GV_INPUTS = ("fit_run", "physics", "state_source")
const GV_EVALUATION = ("domain", "band", "bin_lo", "bin_hi", "bin_width", "coverage_levels", "groups")
const GV_REGIONS = ("all", "inside", "below", "above", "band")

"""
    evaluate_settings(config::AbstractDict) -> NamedTuple

The checked config of an evaluation: `inputs` (the fit's run directory, an optional
physics table for the reference and its state source), `domain`, `band`, `edges`,
`levels`, `groups`, `execution`. Refuses unknown or missing entries.
"""
function evaluate_settings(config::AbstractDict)
    unknown = setdiff(keys(config), GV_TOP)
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(sort!(collect(unknown)))"))
    CO2CaptureAdsorptionModels.config_seed(config)
    inputs = gp_table(config, "inputs", GV_INPUTS)
    e = gp_table(config, "evaluation", GV_EVALUATION)
    pair = function (name::AbstractString)
        v = e[name]
        length(v) == 2 && v[1] < v[2] || throw(ArgumentError("config [evaluation]: $name must be [lo, hi] with lo < hi"))
        return (Float64(v[1]), Float64(v[2]))
    end
    groups = Dict(String(k) => String.(v) for (k, v) in e["groups"])
    haskey(groups, "all") && throw(ArgumentError("config [evaluation.groups]: the name all is reserved for every plant"))
    return (;
        inputs, domain = pair("domain"), band = pair("band"), edges = feed_bin_edges(e["bin_lo"], e["bin_hi"], e["bin_width"]),
        levels = Float64.(e["coverage_levels"]), groups, execution = execution_settings(config),
    )
end

"""
    restore_fit_run(directory::AbstractString, repository::AbstractString) -> NamedTuple

The fit of the gp_fit run `directory`, restored with `restore_gp_fit` from its
`fit.toml`, the samples of `samples.csv` (in their order) and the inducing rows of
`inducing.csv`. Returns `fit`, the fit's `settings` and `runs` (from its own config) and
its fitting samples `training`.
"""
function restore_fit_run(directory::AbstractString, repository::AbstractString)
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    settings = gp_fit_settings(config)
    record = TOML.parsefile(joinpath(directory, "fit.toml"))
    runs = gp_launch_runs(settings.inputs, repository)
    stems = settings.model["fit_runs"] == "fitting" ? runs.fitting : union(runs.fitting, runs.validation)
    pool = Dict((s.run_id, s.cycle, s.point) => s for s in gp_run_samples(runs.infos, stems))
    keys_of = function (name::AbstractString)
        lines = split(chomp(read(joinpath(directory, name), String)), '\n')
        lines[1] == "run_id,cycle,point" || throw(ArgumentError("$name: unexpected header $(lines[1])"))
        return map(lines[2:end]) do line
            f = split(line, ',')
            (String(f[1]), parse(Int, f[2]), parse(Int, f[3]))
        end
    end
    sample_keys = keys_of("samples.csv")
    missing_key = findfirst(k -> !haskey(pool, k), sample_keys)
    missing_key === nothing || throw(ArgumentError("$directory: sample $(sample_keys[missing_key]) is not among the fit's runs"))
    training = [pool[k] for k in sample_keys]
    position = Dict(k => i for (i, k) in enumerate(sample_keys))
    inducing = [position[k] for k in keys_of("inducing.csv")]
    kind = Symbol(record["kind"])
    inputs = String.(record["inputs"])
    output = record["output"]
    table = kind == :M1 ? nothing : read_physics(gp_path(settings.inputs["physics"], repository), settings.inputs["state_source"])
    s = GPStandardisation(Float64.(record["x_mean"]), Float64.(record["x_std"]), Float64(record["y_mean"]), Float64(record["y_std"]))
    criterion = nothing
    if haskey(record, "rho_criterion")
        c = record["rho_criterion"]
        se = c["se_rho"] == "NaN" ? NaN : Float64(c["se_rho"])
        criterion = (; rho_in_flat = Float64(c["rho_in_flat"]), not_maximum = c["not_maximum"], se_rho = se, poorly_determined = c["poorly_determined"], fixed = c["fixed"])
    end
    bounds = [b == "-Inf" ? -Inf : Float64(b) for b in record["start_bounds"]]
    fit = restore_gp_fit(
        kind, inputs, s, Float64.(record["params"]), Float64(record["jitter"]), gp_input_matrix(training, inputs),
        gp_physics(training, table, kind, output), gp_output(training, output), inducing;
        converged = record["converged"], iterations = record["iterations"], gradient_norm = Float64(record["gradient_norm"]),
        start_bounds = bounds, best_start = record["best_start"], rho_criterion = criterion,
    )
    return (; fit, settings, runs, training, table)
end

"""
    test_samples(runs::NamedTuple) -> Vector

Every admissible, non-warm-up point (`gp_samples`) of the split's test runs, not thinned.
"""
test_samples(runs::NamedTuple) = gp_run_samples(runs.infos, runs.test)

"""
    domain_samples(samples::AbstractVector{<:GPSample}, domain::Tuple{Real, Real}) -> NamedTuple

The samples with domain[1] <= y_feed <= domain[2] (`kept`), the numbers left out
`below` and `above` the domain, and the runs that lost samples at each end
(`runs_below`, `runs_above`, sorted).
"""
function domain_samples(samples::AbstractVector{<:GPSample}, domain::Tuple{Real, Real})
    low = filter(s -> s.y_feed < domain[1], samples)
    high = filter(s -> s.y_feed > domain[2], samples)
    kept = filter(s -> domain[1] <= s.y_feed <= domain[2], samples)
    return (;
        kept, below = length(low), above = length(high),
        runs_below = sort!(unique(s.run_id for s in low)), runs_above = sort!(unique(s.run_id for s in high)),
    )
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Run the evaluation of the config at `config_path` and return its run directory.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = evaluate_settings(config)
    apply_execution(config)
    restored = restore_fit_run(gp_path(settings.inputs["fit_run"], repository), repository)
    fit, output = restored.fit, restored.settings.model["output"]
    reference = isempty(settings.inputs["physics"]) ? nothing :
        read_physics(gp_path(settings.inputs["physics"], repository), settings.inputs["state_source"])
    run = start_run("gp_evaluate", config_path; root, repository)
    domain = domain_samples(test_samples(restored.runs), settings.domain)
    samples = domain.kept
    isempty(samples) && throw(ArgumentError("no test sample lies in the evaluation domain $(settings.domain)"))
    y = gp_output(samples, output)
    p = predict_gp(fit, gp_input_matrix(samples, fit.inputs), gp_physics(samples, restored.table, fit.kind, output))
    f = reference === nothing ? nothing : physics_vector(samples, reference, output)
    training_range = extrema(s.y_feed for s in restored.training)
    info = Dict(i.run_id => i for i in restored.runs.infos)
    plants = [info[s.run_id].plant for s in samples]
    group = [plant_group(pl, settings.groups) for pl in plants]
    region = [evaluation_region(s.y_feed, settings.domain, training_range) for s in samples]
    band = [in_band(s.y_feed, settings.band) for s in samples]
    bins = [feed_bin(s.y_feed, settings.edges) for s in samples]
    run_ids = [s.run_id for s in samples]
    group_names = vcat("all", sort!(collect(keys(settings.groups))))
    in_group = (g::AbstractString) -> g == "all" ? trues(length(samples)) : group .== g

    bin_rows = Vector{Any}[]
    for g in group_names
        idx = findall(in_group(g))
        isempty(idx) && continue
        model_rows = binned_errors(y[idx], p.mean[idx], bins[idx], run_ids[idx])
        physics_rows = f === nothing ? nothing : binned_errors(y[idx], f[idx], bins[idx], run_ids[idx])
        for (k, r) in enumerate(model_rows)
            row = Any[g, settings.edges[r.bin], settings.edges[r.bin + 1], r.n, r.runs, r.mean_error, r.rmse]
            physics_rows === nothing || append!(row, [physics_rows[k].mean_error, physics_rows[k].rmse])
            push!(bin_rows, row)
        end
    end
    bin_header = ["group", "bin_lo", "bin_hi", "n", "runs", "mean_error", "rmse"]
    f === nothing || append!(bin_header, ["physics_mean_error", "physics_rmse"])
    write_output(run, "bins.csv", gp_csv(bin_header, bin_rows))

    in_region = (r::AbstractString) -> r == "all" ? trues(length(samples)) : r == "band" ? band : region .== Symbol(r)
    plant_of = Dict(zip(run_ids, plants))
    cal_rows = Vector{Any}[]
    regions = Dict{String, Any}()
    for r in GV_REGIONS
        per_group = Dict{String, Any}()
        for g in group_names
            idx = findall(in_region(r) .& in_group(g))
            isempty(idx) && continue
            rows = calibration_by_run(y[idx], p.mean[idx], p.sd[idx], run_ids[idx], settings.levels)
            if g == "all"
                for c in rows
                    push!(cal_rows, vcat(Any[c.run_id, plant_of[c.run_id], plant_group(plant_of[c.run_id], settings.groups), r, c.n, c.nlpd], c.coverage))
                end
            end
            spread = (v::AbstractVector{<:Real}) -> (s = run_spread(v); Dict("median" => s.median, "min" => s.min, "max" => s.max))
            entry = Dict{String, Any}("runs" => length(rows), "samples" => length(idx), "nlpd" => spread([c.nlpd for c in rows]))
            for (j, c) in enumerate(settings.levels)
                entry["coverage_$(c)"] = spread([row.coverage[j] for row in rows])
            end
            per_group[g] = entry
        end
        isempty(per_group) || (regions[r] = per_group)
    end
    cal_header = vcat(["run_id", "plant", "group", "region", "n", "nlpd"], ["coverage_$(c)" for c in settings.levels])
    write_output(run, "calibration.csv", gp_csv(cal_header, cal_rows))

    summary = Dict{String, Any}(
        "fit_run" => basename(normpath(gp_path(settings.inputs["fit_run"], repository))), "kind" => string(fit.kind), "output" => output,
        "domain" => collect(settings.domain), "band" => collect(settings.band), "training_range" => collect(training_range),
        "evaluated" => length(samples), "evaluated_runs" => length(unique(run_ids)),
        "excluded" => Dict("below" => domain.below, "above" => domain.above, "runs_below" => domain.runs_below, "runs_above" => domain.runs_above),
        "regions" => regions,
    )
    write_output(run, "summary.toml", sprint(TOML.print, summary))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[1])
end
