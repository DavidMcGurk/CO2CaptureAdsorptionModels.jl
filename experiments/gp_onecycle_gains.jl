# M1 one-cycle gains compared with the plant's (docs/plans/pse-gaussian-processes.md, Sec.
# 11.12, test list 11; exploratory). Reads a one-cycle run of experiments/onecycle_gains.jl
# (its gp_inputs.csv: the inputs of the five one-cycle decisions at each common tau from one
# cycle-start state; its gains.csv: the plant's one-cycle gains and step sizes; its
# reading.toml: the counted tau) and the M1 fits for Pu, Re and beta (restored, not
# refitted). Each fit predicts all rows in one call; M1's gains at each tau use the plant's
# rule and step sizes (controller_model_report.jl `gain_estimates`), and each gain's sign is
# compared with the plant's by rule (i) (`sign_comparison`). Pu and Re are counted, beta is
# reported only. Writes predictions.csv, gains_gp.csv, comparison.csv and inputs.toml.
#
#     julia --project experiments/gp_onecycle_gains.jl experiments/configs/gp/onecycle_<name>.toml
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using TOML: TOML

Base.include(@__MODULE__, joinpath(@__DIR__, "common", "gp_common.jl"))
# Base.include into its own module: the tests include this script into a bare Module().
const REPORT = Module(:GPOneCycleReport)
Base.include(REPORT, joinpath(@__DIR__, "controller_model_report.jl"))

const GG_TOP = ("seed", "purpose", "execution", "inputs", "fits")
const GG_PURPOSES = ("smoke", "kept")
const GG_SLOTS = ("Pu", "Re", "beta")
const GG_COUNTED_OUTPUTS = ("Pu", "Re")
const GG_LEVERS = ("t_ads", "P_I")
const GG_DECISIONS = ("nominal", "t_ads_minus", "t_ads_plus", "P_I_minus", "P_I_plus")
# The columns experiments/onecycle_gains.jl writes to gp_inputs.csv (GP_INPUTS_HEADER).
const GG_ONECYCLE_HEADER = [
    "tau_s", "decision", "t_ads_s", "P_I_Pa", "y_feed", "v_feed_m_s", "N_bed_CO2_mol", "T_mean_K", "T_w_mean_K",
    "t_ads_previous_s", "P_I_previous_Pa", "Pu_previous_newton", "Pu_previous_interface", "Pu", "Re", "beta",
]
const GG_GAINS_HEADER = [
    "kind", "model", "tau_s", "output", "lever", "amplitude", "value_minus", "value_centre", "value_plus", "central",
    "forward", "backward", "resolution", "resolved", "comparison",
]

"""
    onecycle_settings(config::AbstractDict) -> NamedTuple

The checked config: `purpose` ("smoke" or "kept"; kept requires a clean one-cycle run),
`onecycle_run` (run directory of experiments/onecycle_gains.jl), `fits` (a gp_fit run
directory for each of Pu, Re and beta, exactly those) and `execution`. Refuses unknown or
missing entries. Reads no file.
"""
function onecycle_settings(config::AbstractDict)
    unknown = setdiff(keys(config), GG_TOP)
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(sort!(collect(unknown)))"))
    CO2CaptureAdsorptionModels.config_seed(config)
    purpose = get(config, "purpose", nothing)
    purpose in GG_PURPOSES || throw(ArgumentError("config: purpose must be one of $(GG_PURPOSES), got $(repr(purpose))"))
    inputs = gp_table(config, "inputs", ("onecycle_run",))
    run = inputs["onecycle_run"]
    run isa AbstractString && !isempty(run) || throw(ArgumentError("config [inputs]: onecycle_run must be a run directory, got $(repr(run))"))
    fits = gp_table(config, "fits", GG_SLOTS)
    for slot in GG_SLOTS
        fits[slot] isa AbstractString && !isempty(fits[slot]) ||
            throw(ArgumentError("config [fits]: $slot must be a fit run directory, got $(repr(fits[slot]))"))
    end
    return (; purpose, onecycle_run = String(run), fits = Dict(slot => String(fits[slot]) for slot in GG_SLOTS), execution = execution_settings(config))
end

"""
    gp_gain(triple::AbstractVector{<:Real}, h::Real) -> NamedTuple

The one-cycle gain of the values `triple` = (minus, centre, plus) at step `h` (s or Pa) by
the plant's rule, `REPORT.gain_estimates` (controller_model_report.jl): `central`,
`forward`, `backward`, `resolution` (their spread) and `resolved`.
"""
function gp_gain(triple::AbstractVector{<:Real}, h::Real)
    length(triple) == 3 || throw(ArgumentError("a gain needs three values (minus, centre, plus), got $(length(triple))"))
    return REPORT.gain_estimates(triple[1], triple[2], triple[3], h)
end

"""
    onecycle_input_matrix(rows::AbstractVector{<:AbstractDict}, inputs::AbstractVector{<:AbstractString}) -> Matrix{Float64}

The input matrix of the gp_inputs.csv rows `rows` for the fit inputs `inputs`, in that
order (SI units, as written): each input from the column of the same name, Pu_previous
from `Pu_previous_newton` (the Newton steady state is the cycle before the one simulated).
Refuses an input that is not a GP input or has no column.
"""
function onecycle_input_matrix(rows::AbstractVector{<:AbstractDict}, inputs::AbstractVector{<:AbstractString})
    columns = map(inputs) do n
        haskey(CO2CaptureAdsorptionModels.GP_INPUTS, n) || throw(ArgumentError("unknown fit input $(repr(n))"))
        column = n == "Pu_previous" ? "Pu_previous_newton" : n
        column in GG_ONECYCLE_HEADER || throw(ArgumentError("fit input $(repr(n)) has no column in gp_inputs.csv"))
        column
    end
    return Float64[parse(Float64, r[c]) for r in rows, c in columns]
end

"""
    read_onecycle_run(directory::AbstractString, purpose::AbstractString) -> NamedTuple

The one-cycle run `directory`: refused unless its provenance records an `end_time`, and,
for the kept purpose, `dirty = false` and `on_origin_main = true`. Returns its gp_inputs.csv
`rows` (checked: the exact header, known decision labels, the five decisions at each tau,
every tau in `counted_tau_s` or `uncounted_tau_s` of reading.toml, the decisions built from
the step sizes), `taus` (in the order of the rows), the step sizes `h` by lever (s, Pa;
the amplitudes of the plant rows of gains.csv), the `plant` rows by (output, lever),
`counted` and `uncounted` tau and the `files` read.
"""
function read_onecycle_run(directory::AbstractString, purpose::AbstractString)
    name = basename(normpath(directory))
    path = (file::AbstractString) -> joinpath(directory, file)
    isfile(path("provenance.toml")) || throw(ArgumentError("one-cycle run $name: no provenance.toml in $directory"))
    provenance = TOML.parsefile(path("provenance.toml"))
    haskey(provenance, "end_time") || throw(ArgumentError("one-cycle run $name: provenance.toml has no end_time, so it did not finish"))
    purpose == "kept" && REPORT.check_clean(name, provenance)
    header = REPORT.csv_fields(first(readlines(path("gp_inputs.csv"))))
    header == GG_ONECYCLE_HEADER ||
        throw(ArgumentError("one-cycle run $name: gp_inputs.csv columns $(header), expected $(GG_ONECYCLE_HEADER); missing $(setdiff(GG_ONECYCLE_HEADER, header))"))
    rows = REPORT.read_table(path("gp_inputs.csv"); complete = true)
    reading = TOML.parsefile(path("reading.toml"))
    counted, uncounted = Float64.(reading["counted_tau_s"]), Float64.(reading["uncounted_tau_s"])
    plant = Dict{Tuple{String, String}, Dict{String, String}}()
    for r in REPORT.read_table(path("gains.csv"); complete = true)
        r["model"] == "plant" || continue
        (r["kind"] == "one_cycle" && isempty(r["tau_s"])) || throw(ArgumentError("one-cycle run $name: unexpected plant row $(r) in gains.csv"))
        key = (r["output"], r["lever"])
        haskey(plant, key) && throw(ArgumentError("one-cycle run $name: plant row $(key) twice in gains.csv"))
        plant[key] = r
    end
    for slot in GG_SLOTS, lever in GG_LEVERS
        haskey(plant, (slot, lever)) || throw(ArgumentError("one-cycle run $name: no plant row for $slot and $lever in gains.csv"))
    end
    h = Dict(lever => only(unique(parse(Float64, plant[(slot, lever)]["amplitude"]) for slot in GG_SLOTS)) for lever in GG_LEVERS)
    taus = String[]
    for (k, r) in enumerate(rows)
        r["decision"] in GG_DECISIONS || throw(ArgumentError("one-cycle run $name: gp_inputs.csv row $k has unknown decision $(repr(r["decision"]))"))
        tau = parse(Float64, r["tau_s"])
        (tau in counted || tau in uncounted) ||
            throw(ArgumentError("one-cycle run $name: gp_inputs.csv row $k has tau = $tau s, in neither counted_tau_s nor uncounted_tau_s of reading.toml"))
        r["tau_s"] in taus || push!(taus, r["tau_s"])
    end
    for tau in taus
        group = filter(r -> r["tau_s"] == tau, rows)
        sort([r["decision"] for r in group]) == sort(collect(GG_DECISIONS)) ||
            throw(ArgumentError("one-cycle run $name: at tau = $tau s the decisions are $([r["decision"] for r in group]), not the five $(GG_DECISIONS)"))
        decision = Dict(r["decision"] => (parse(Float64, r["t_ads_s"]), parse(Float64, r["P_I_Pa"])) for r in group)
        t0, P0 = decision["nominal"]
        # The decisions as onecycle_gains.jl built them from the step sizes, compared exactly.
        expected = Dict(
            "t_ads_minus" => (t0 - h["t_ads"], P0), "t_ads_plus" => (t0 + h["t_ads"], P0),
            "P_I_minus" => (t0, P0 - h["P_I"]), "P_I_plus" => (t0, P0 + h["P_I"]),
        )
        for (label, d) in expected
            decision[label] == d ||
                throw(ArgumentError("one-cycle run $name: at tau = $tau s the decision $label is (t_ads, P_I) = $(decision[label]) (s, Pa), not $d from the step sizes of gains.csv"))
        end
    end
    files = path.(["gp_inputs.csv", "gains.csv", "reading.toml", "provenance.toml"])
    return (; rows, taus, h, plant, counted, uncounted, files)
end

"""
    check_fit(directory::AbstractString, slot::AbstractString) -> Nothing

Refuse, naming the fit run `directory`, a fit that is not of model M1 or whose output is
not `slot`.
"""
function check_fit(directory::AbstractString, slot::AbstractString)
    isfile(joinpath(directory, "fit.toml")) || throw(ArgumentError("fit for $slot: no fit run at $directory"))
    record = TOML.parsefile(joinpath(directory, "fit.toml"))
    record["kind"] == "M1" || throw(ArgumentError("fit for $slot at $directory: a fit of kind $(record["kind"]), not of model M1"))
    record["output"] == slot || throw(ArgumentError("fit for $slot at $directory: a fit of output $(record["output"]), not $slot"))
    return nothing
end

"""
    outside_inputs(X::AbstractMatrix{<:Real}, training::AbstractMatrix{<:Real}, inputs::AbstractVector{<:AbstractString}) -> Vector{String}

For each row of `X`, the `inputs` whose value lies outside the closed range of the
column in the training input matrix `training`, joined by ';' (empty if none): a box
check per input, not a check of joint support.
"""
function outside_inputs(X::AbstractMatrix{<:Real}, training::AbstractMatrix{<:Real}, inputs::AbstractVector{<:AbstractString})
    lo, hi = vec(minimum(training; dims = 1)), vec(maximum(training; dims = 1))
    return [join([inputs[j] for j in eachindex(inputs) if !(lo[j] <= X[i, j] <= hi[j])], ';') for i in axes(X, 1)]
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Run the comparison of the config at `config_path` and return its run directory. The
one-cycle run and the fit runs are resolved by `gp_path` with `results_root = root`.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = onecycle_settings(config)
    onecycle_dir = gp_path(settings.onecycle_run, repository; results_root = root)
    onecycle = read_onecycle_run(onecycle_dir, settings.purpose)
    fit_dirs = Dict(slot => gp_path(settings.fits[slot], repository; results_root = root) for slot in GG_SLOTS)
    for slot in GG_SLOTS
        check_fit(fit_dirs[slot], slot)
    end
    apply_execution(config)
    restored = Dict(slot => restore_fit_run(fit_dirs[slot], repository; results_root = root) for slot in GG_SLOTS)
    run = start_run("gp_onecycle_gains", config_path; root, repository)
    rows = onecycle.rows
    prediction_rows = Vector{Any}[]
    mean = Dict{Tuple{String, String, String}, Float64}()
    outside = Dict{Tuple{String, String, String}, String}()
    for slot in GG_SLOTS
        fit, name = restored[slot].fit, basename(normpath(fit_dirs[slot]))
        X = onecycle_input_matrix(rows, fit.inputs)
        p = predict_gp(fit, X, nothing)
        flags = outside_inputs(X, gp_input_matrix(restored[slot].training, fit.inputs), fit.inputs)
        for (i, r) in enumerate(rows)
            mean[(slot, r["tau_s"], r["decision"])] = p.mean[i]
            outside[(slot, r["tau_s"], r["decision"])] = flags[i]
            push!(prediction_rows, Any[slot, name, r["tau_s"], r["decision"], p.mean[i], p.sd[i], flags[i], r["Pu_previous_newton"], r["Pu_previous_interface"]])
        end
    end
    plant_side = Dict(
        key => (
            evaluated = all(isfinite, parse.(Float64, [r["value_minus"], r["value_centre"], r["value_plus"]])),
            central = parse(Float64, r["central"]), resolved = parse(Bool, r["resolved"]),
        ) for (key, r) in onecycle.plant
    )
    gain_rows, comparison_rows = Vector{Any}[], Vector{Any}[]
    for tau in onecycle.taus, slot in GG_SLOTS, lever in GG_LEVERS
        labels = ("$(lever)_minus", "nominal", "$(lever)_plus")
        triple = [mean[(slot, tau, l)] for l in labels]
        h = onecycle.h[lever]
        g = gp_gain(triple, h)
        side = (; evaluated = all(isfinite, triple), g.central, g.resolved)
        plant = plant_side[(slot, lever)]
        comparison = REPORT.sign_comparison(side, plant)
        counted = parse(Float64, tau) in onecycle.counted && slot in GG_COUNTED_OUTPUTS
        inside = all(l -> isempty(outside[(slot, tau, l)]), labels)
        push!(gain_rows, Any["one_cycle", "M1", tau, slot, lever, h, triple..., g.central, g.forward, g.backward, g.resolution, g.resolved, comparison])
        push!(comparison_rows, Any[tau, slot, lever, counted, g.central, g.resolved, plant.central, plant.resolved, comparison, inside])
    end
    predictions_header = ["output", "fit_run", "tau_s", "decision", "mean", "sd", "outside_inputs", "Pu_previous_newton", "Pu_previous_interface"]
    write_output(run, "predictions.csv", gp_csv(predictions_header, prediction_rows))
    write_output(run, "gains_gp.csv", gp_csv(GG_GAINS_HEADER, gain_rows))
    comparison_header = ["tau_s", "output", "lever", "counted", "gp_central", "gp_resolved", "plant_central", "plant_resolved", "comparison", "inside_training_range"]
    write_output(run, "comparison.csv", gp_csv(comparison_header, comparison_rows))
    name = basename(normpath(onecycle_dir))
    entries = Dict{String, Any}(
        "onecycle_run" => name, "fit_runs" => Dict(slot => basename(normpath(fit_dirs[slot])) for slot in GG_SLOTS),
        "h_t_s" => onecycle.h["t_ads"], "h_P_Pa" => onecycle.h["P_I"], "counted_tau_s" => onecycle.counted,
        "uncounted_tau_s" => onecycle.uncounted, "counted_outputs" => collect(GG_COUNTED_OUTPUTS),
        "onecycle_files" => [Dict{String, Any}("path" => joinpath(name, basename(f)), "sha256" => REPORT.file_sha256(f)) for f in onecycle.files],
    )
    write_output(run, "inputs.toml", REPORT.inputs_text(repository, String[]; entries))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[1])
end
