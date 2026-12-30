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
physics table for the reference, a predictions.csv or a W19 batch file with its
`physics_runs_root` (`gp_physics_table`), and its state source), `domain`, `band`, `edges`,
`levels`, `groups`, `execution`. Refuses unknown or missing entries, and
`physics_runs_root` without a physics table.
"""
function evaluate_settings(config::AbstractDict)
    unknown = setdiff(keys(config), GV_TOP)
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(sort!(collect(unknown)))"))
    CO2CaptureAdsorptionModels.config_seed(config)
    inputs = gp_table(config, "inputs", GV_INPUTS; optional = GP_INPUTS_OPTIONAL)
    isempty(inputs["physics"]) && haskey(inputs, "physics_runs_root") &&
        throw(ArgumentError("config [inputs]: physics_runs_root is given, but physics is empty (no reference table)"))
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
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Run the evaluation of the config at `config_path` and return its run directory. The fit
run and the physics table, and the paths in the fit's config, are resolved by `gp_path`
with `results_root = root`: a relative path whose first component is `results` is read
from the results root in use, any other relative path from `repository`. Refuses, before
any run directory, an `[inputs] state_source` other than that of the fit run (PSE GP plan
Sec. 11.14, NC8).
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = evaluate_settings(config)
    apply_execution(config)
    fit_run = gp_path(settings.inputs["fit_run"], repository; results_root = root)
    restored = restore_fit_run(fit_run, repository; results_root = root)
    source, fit_source = settings.inputs["state_source"], restored.settings.inputs["state_source"]
    source == fit_source || throw(
        ArgumentError(
            "config [inputs]: state_source = $(repr(source)), but the fit run $fit_run was made with state_source = $(repr(fit_source)); " *
                "an evaluation takes the state source of the fit it restores",
        ),
    )
    fit, output = restored.fit, restored.settings.model["output"]
    reference = isempty(settings.inputs["physics"]) ? nothing : gp_physics_table(settings.inputs, repository; results_root = root)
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
        "fit_run" => basename(normpath(fit_run)), "kind" => string(fit.kind), "output" => output,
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
