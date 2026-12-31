# Single decisions from known states of the PSE Gaussian processes
# (docs/plans/pse-gaussian-processes.md, Sec. 8, plan :82; test list 6, Sec. 11.6). For each
# state of its slice of the states file (tools/gp_decision_states.jl), from the saved N = 100
# plant state of a test run of the launch (experiments/mpc_training.jl), one run:
# 1. builds the GP inputs at tau from the true state (`gp_fixed`; D024, perfect state
#    information);
# 2. simulates the rest of the cycle once under the cycle's committed decision in the source
#    run's own plant and compares it bit for bit with the source run (reproduction.csv); a
#    cycle not reproduced outside the documented exception of src/plant/predict.jl ends the
#    member;
# 3. solves ESCAPE's problem once per GP model and margin (psi = 0 and psi = margin(alpha)
#    for each configured alpha) with `search_decision`, the GP evaluator as the plug point,
#    and once with the physics-only reference (`predicted_outcome` of the controller model)
#    at psi = 0, each from the plan in force (the committed decision) with the source run's
#    bounds and operating point and the study's t_solve;
# 4. simulates the rest of the cycle in the plant once per decision (`predict_cycle` from the
#    full saved state with the regenerated feed and the source boundaries) and records the
#    realised Pu, Re, beta and Re_omega = Re + omega beta.
# t_solve, Pu_min, omega, the scales and the NOMAD settings come from the named closed-loop
# config, the controller numerics from the named mpc_predictions config. With purpose
# "timing" the run instead times one search per state, model and margin on the first k
# states, without plant cycles (plan Sec. 9). Paths in the config, and in the fits'
# configs, are absolute or relative: a relative path whose first component is `results` is
# read from the results root in use (`gp_path` with `results_root`), any other from the
# repository root. Every row is labelled "perfect state information".
#
#     julia --project experiments/gp_single_decisions.jl experiments/configs/gp/decisions_smoke.toml
#
# Outputs: decisions.csv, candidates.csv, reproduction.csv, timing.csv and sources.toml; in
# timing mode decision_timing.csv, decision_timing_summary.csv, hardware.toml and sources.toml.
const SCRIPT_START = time()
# Base.include: the tests include this script into a bare Module(), which has no `include`.
# The W19 script gives the controller model and its config reader, the closed-loop script's
# settings reader and chosen-candidate rule, and the training script's readers.
const PREDICTIONS = Module(:DecisionsPredictions)
Base.include(PREDICTIONS, joinpath(@__DIR__, "mpc_predictions.jl"))
const CLOSED_LOOP = PREDICTIONS.CLOSED_LOOP
const TRAINING = PREDICTIONS.TRAINING
# time_block and timing_statistics of the prediction timing (test list 5).
const GP_TIMING = Module(:DecisionsTiming)
Base.include(GP_TIMING, joinpath(@__DIR__, "gp_timing.jl"))
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root, read_output
using LinearAlgebra: BLAS
using SHA: sha256
using TOML: TOML
# restore_fit_run, gp_path, gp_table and the [execution] checks.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "gp_common.jl"))
const LOADED = time()

const TOP_ENTRIES = ("seed", "purpose", "state_source", "inputs", "fits", "margins", "decisions", "execution")
const INPUT_ENTRIES = ("states", "slice", "closed_loop", "physics")
const MARGIN_ENTRIES = ("alphas",)
const DECISION_ENTRIES = ("workers", "cache")
# For purpose timing the worker count is the closed-loop config's (test list 16).
const TIMING_DECISION_ENTRIES = ("cache",)
const TIMING_ENTRIES = ("states", "warmup")
const PURPOSES = ("smoke", "pilot", "kept", "timing")
const STATE_SOURCES = ("full_state", "no_correction")
const OUTPUTS = ("Pu", "Re", "beta")
const STATES_HEADER = "run_id,cycle,point,stratum"

"""
    DECISIONS_LABEL -> String

The label of every output row and of sources.toml (plan :233, "Every result is labelled as
under perfect state information"; D024).
"""
const DECISIONS_LABEL = "perfect state information"

"""
    MODEL_ORDER, REFERENCE -> Tuple, String

The GP models in output order, and the model name of the physics-only reference.
"""
const MODEL_ORDER = ("M1", "M2", "M3", "M4")
const REFERENCE = "physics"

"""
    DECISIONS_HEADER, CANDIDATES_HEADER, REPRODUCTION_HEADER, TIMING_HEADER, DECISION_TIMING_HEADER, DECISION_TIMING_SUMMARY_HEADER -> Vector{String}

The columns of decisions.csv (one row per state, model and margin: the state; the search;
the chosen decision t_ads_s (s) and P_I_Pa (Pa); its flags; the GP's mu_Pu and sd_Pu and
the predicted Pu, Re, beta and Re_omega at it (1); the realised ones (1); the plant failure
and the labels), candidates.csv (one row per candidate: the harness's candidate columns
with the state key, model and psi, plus the cached mu_Pu, sd_Pu and physics values, 1),
reproduction.csv (one row per state), timing.csv (wall time, s, and the process's peak
resident memory so far, `Sys.maxrss()`, bytes, per task: it never decreases, so it is
not a per-state peak), and in timing mode decision_timing.csv (decision and physics time,
s, per search; the physics time is the union of the physics calls' intervals, SD12c) and
decision_timing_summary.csv (statistics per model and margin, s).
The GP and physics values reach the outputs only through the cache: with `cache = false`,
decisions.csv mu_Pu and sd_Pu and candidates.csv mu_Pu, sd_Pu and physics_* are empty
(plan :227; SD6 compares the other columns). decision_timing.csv `cache_hits` is 0 by
construction, not counted: timing configs refuse the cache and the timed calls build no
memo (SD12).
"""
const DECISIONS_HEADER = [
    "run_id", "cycle", "point", "stratum", "tau_s", "y_feed", "model", "alpha", "psi", "seed", "t_ads_s", "P_I_Pa",
    "infeasible", "no_plan", "no_plan_reason", "status", "refused", "n_candidates", "mu_Pu", "sd_Pu", "Pu_predicted",
    "Re_predicted", "beta_predicted", "Re_omega_predicted", "Pu_realised", "Re_realised", "beta_realised",
    "Re_omega_realised", "plant_failure", "state_source", "label",
]
const CANDIDATES_HEADER = [
    "run_id", "cycle", "point", "model", "psi", "tau_s", "block", "t_ads_s", "P_I_Pa", "ok", "Pu", "Re", "beta", "Re_omega",
    "reason", "mu_Pu", "sd_Pu", "physics_Pu", "physics_Re", "physics_beta", "label",
]
const REPRODUCTION_HEADER = [
    "run_id", "cycle", "point", "Pu_source", "Re_source", "beta_source", "Pu_reproduced", "Re_reproduced",
    "beta_reproduced", "reproduced", "exception", "label",
]
const TIMING_HEADER = ["run_id", "cycle", "point", "task", "model", "psi", "wall_s", "maxrss_bytes", "label"]
const DECISION_TIMING_HEADER = [
    "run_id", "cycle", "point", "model", "alpha", "psi", "warmup", "decision_s", "physics_s", "physics", "physics_calls",
    "cache_hits", "n_candidates", "label",
]
const DECISION_TIMING_SUMMARY_HEADER = [
    "model", "alpha", "psi", "states", "median", "min", "max", "p10", "p90", "physics_share_mean", "label",
]

"""
    csv_row(fields::AbstractVector) -> String

One CSV line of `fields` (already text), ending in a newline.
"""
csv_row(fields::AbstractVector) = join(fields, ',') * "\n"

"""
    text_field(text::AbstractString) -> String

A free-text CSV field: empty if `text` is, otherwise quoted (closed_loop.jl `quoted`).
"""
text_field(text::AbstractString) = isempty(text) ? "" : CLOSED_LOOP.quoted(text)

"""
    file_sha256(path::AbstractString) -> String

The SHA-256 of the file at `path`, in hexadecimal.
"""
file_sha256(path::AbstractString) = bytes2hex(open(sha256, path))

"""
    decisions_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}; label::AbstractString = name) -> AbstractDict

The table `name` of `config` holding exactly `entries`; an `ArgumentError` naming the
table (as `[label]`) and the entries for a missing table, an unknown entry or a missing one.
"""
function decisions_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}; label::AbstractString = name)
    table = get(config, name, nothing)
    table isa AbstractDict || throw(ArgumentError("config: no [$label] table, got $(repr(table))"))
    unknown = sort!([String(k) for k in keys(table) if !(k in entries)])
    isempty(unknown) || throw(ArgumentError("config [$label]: unknown entries $(unknown); the entries are $(join(entries, ", "))"))
    absent = [e for e in entries if !haskey(table, e)]
    isempty(absent) || throw(ArgumentError("config [$label]: missing entries $(absent)"))
    return table
end

"""
    config_path(entry::Any, name::AbstractString, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> String

The path `[inputs] name` = `entry` of an existing file, resolved by `gp_path` (absolute, or
relative to `repository`, or with `results_root` a relative `results/...` path relative to
`results_root`); an `ArgumentError` naming the entry and the path otherwise.
"""
function config_path(entry::Any, name::AbstractString, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    (entry isa AbstractString && !isempty(entry)) || throw(ArgumentError("config [inputs]: $name must be a path, got $(repr(entry))"))
    path = gp_path(entry, repository; results_root)
    isfile(path) || throw(ArgumentError("config [inputs]: $name = $(repr(entry)): no file $path"))
    return path
end

"""
    decisions_settings(config::AbstractDict, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> NamedTuple

The checked config of a run, reading the named closed-loop and physics configs and nothing
else (no fit, no states file); its paths are resolved by `config_path` with `results_root`:
- `seed`, `purpose` (smoke, pilot, kept or timing) and `state_source` (full_state;
  no_correction is refused until W19's no_correction pass exists);
- `states` (`entry` as given, `path`) and `slice` ([first, last] rows, 1-based);
- `closed_loop`: `entry`, `path`, `sha256`, `settings` (`closed_loop_settings`), `t_solve`
  (s), `bounds` (its decision bounds) and `search` (its `ControllerSettings`: Pu_min, omega,
  the scales, NOMAD), from which t_solve, Pu_min, omega, the scales and NOMAD are read;
- `physics`: `entry`, `path`, `sha256` and `numerics`, the `[controller.numerics]` of the
  named mpc_predictions config (`prediction_settings`), which build the controller model;
- `models` (the configured GP models in output order) and `fit_paths` (model => (Pu, Re,
  beta) fit run directories);
- `alphas` (config order) and `psis` (0, then `margin` of each alpha in config order);
- `workers` (`[decisions] workers` as typed; for purpose timing, never typed here, the
  closed-loop config's `[delay_model] workers` when it has a delay model (the Mac
  controller whose delays the runs draw, whereas its `[controller] workers` is the
  cluster's), else its `[controller] workers`, so that the timing run searches with the
  real-time controller's worker count; test list 16, SD12a amended 2026-12-31), `cache`,
  `timing` (`nothing`, or `(; states, warmup)` for purpose timing) and `execution`.
`ArgumentError` naming the table, entry and value for an unknown or missing entry in any
table (also t_solve, omega, Pu_min or NOMAD settings typed here), an unknown purpose or
state source, a model outside M1-M4, a fit table without exactly Pu, Re and beta, alphas
that are not distinct values in (0, 1), workers below 1 or missing for smoke, pilot and
kept, `[timing]` with a purpose other than timing or missing with it, and for timing a
typed `[decisions] workers` (as a typed omega is refused), a cache on, BLAS threads other
than 1 or `[execution] julia_threads` other than the worker count; for pilot and kept,
physics numerics other than the closed-loop config's controller numerics (B2 of the PR 2
design; the fits' physics runs are checked by `fit_runs`). Test list 6, SD1; test list
16, SD12a.
"""
function decisions_settings(config::AbstractDict, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    purpose_value = get(config, "purpose", nothing)
    known = (TOP_ENTRIES..., (purpose_value == "timing" || haskey(config, "timing") ? ("timing",) : ())...)
    unknown = sort!([String(k) for k in keys(config) if !(k in known)])
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(unknown); the entries are $(join(TOP_ENTRIES, ", ")) (and timing)"))
    absent = [e for e in TOP_ENTRIES if !haskey(config, e)]
    isempty(absent) || throw(ArgumentError("config: missing entries $(absent)"))
    seed = CO2CaptureAdsorptionModels.config_seed(config)
    purpose_value in PURPOSES ||
        throw(ArgumentError("config: purpose must be one of $(join(PURPOSES, ", ")), got $(repr(purpose_value))"))
    purpose = String(purpose_value)
    state_source = config["state_source"]
    state_source in STATE_SOURCES ||
        throw(ArgumentError("config: state_source must be one of $(join(STATE_SOURCES, ", ")), got $(repr(state_source))"))
    state_source == "no_correction" && throw(
        ArgumentError(
            "config: state_source = \"no_correction\" is refused: W19's no_correction pass is not implemented " *
                "(experiments/mpc_predictions.jl refuses it), so no physics prediction from that state exists",
        ),
    )

    inputs = decisions_table(config, "inputs", INPUT_ENTRIES)
    states_path = config_path(inputs["states"], "states", repository; results_root)
    slice = inputs["slice"]
    (slice isa AbstractVector && length(slice) == 2 && all(s -> s isa Integer && !(s isa Bool), slice) && 1 <= slice[1] <= slice[2]) ||
        throw(ArgumentError("config [inputs]: slice must be [first, last] rows with 1 <= first <= last, got $(repr(slice))"))
    closed_loop_path = config_path(inputs["closed_loop"], "closed_loop", repository; results_root)
    cl = CLOSED_LOOP.closed_loop_settings(TOML.parsefile(closed_loop_path))
    physics_path = config_path(inputs["physics"], "physics", repository; results_root)
    numerics = PREDICTIONS.prediction_settings(TOML.parsefile(physics_path)).numerics

    fits = get(config, "fits", nothing)
    (fits isa AbstractDict && !isempty(fits)) || throw(ArgumentError("config [fits]: one table per model is needed, got $(repr(fits))"))
    bad = sort!([String(m) for m in keys(fits) if !(m in MODEL_ORDER)])
    isempty(bad) || throw(ArgumentError("config [fits]: unknown models $(bad); the models are $(join(MODEL_ORDER, ", "))"))
    models = [m for m in MODEL_ORDER if haskey(fits, m)]
    fit_paths = Dict{String, NamedTuple}()
    for m in models
        table = decisions_table(fits, m, OUTPUTS; label = "fits.$m")
        for o in OUTPUTS
            (table[o] isa AbstractString && !isempty(table[o])) ||
                throw(ArgumentError("config [fits.$m]: $o must be a fit run directory, got $(repr(table[o]))"))
        end
        fit_paths[m] = (; Pu = String(table["Pu"]), Re = String(table["Re"]), beta = String(table["beta"]))
    end

    margins = decisions_table(config, "margins", MARGIN_ENTRIES)
    alphas = margins["alphas"]
    (alphas isa AbstractVector && !isempty(alphas) && all(a -> a isa Real && !(a isa Bool) && 0 < a < 1, alphas) && allunique(alphas)) ||
        throw(ArgumentError("config [margins]: alphas must be distinct values in (0, 1), got $(repr(alphas))"))
    alphas = Float64.(alphas)

    # A timing run times the real-time controller: with a delay model, the Mac controller of
    # [delay_model] workers whose delays the runs draw (SD12a, amended 2026-12-31).
    timing_workers, timing_source = cl.delay_model === nothing ? (cl.workers, "[controller]") : (cl.delay_model.workers, "[delay_model]")
    typed = get(config, "decisions", nothing)
    (purpose == "timing" && typed isa AbstractDict && haskey(typed, "workers")) && throw(
        ArgumentError(
            "config [decisions]: workers is not typed for purpose timing, got workers = $(repr(typed["workers"])); it is " *
                "read from the closed-loop config's $timing_source workers ($timing_workers in $(inputs["closed_loop"]))",
        ),
    )
    decisions = decisions_table(config, "decisions", purpose == "timing" ? TIMING_DECISION_ENTRIES : DECISION_ENTRIES)
    workers = purpose == "timing" ? timing_workers : decisions["workers"]
    (workers isa Integer && !(workers isa Bool) && workers >= 1) ||
        throw(ArgumentError("config [decisions]: workers must be an integer >= 1, got $(repr(workers))"))
    cache = decisions["cache"]
    cache isa Bool || throw(ArgumentError("config [decisions]: cache must be true or false, got $(repr(cache))"))

    TRAINING.exact_table(config, "execution", TRAINING.EXECUTION_ENTRIES)
    execution = execution_settings(config)

    timing = nothing
    if purpose == "timing"
        haskey(config, "timing") || throw(ArgumentError("config: purpose = \"timing\" needs a [timing] table with states and warmup"))
        table = decisions_table(config, "timing", TIMING_ENTRIES)
        k, warmup = table["states"], table["warmup"]
        (k isa Integer && !(k isa Bool) && k >= 1) || throw(ArgumentError("config [timing]: states must be an integer >= 1, got $(repr(k))"))
        (warmup isa Integer && !(warmup isa Bool) && warmup >= 0) ||
            throw(ArgumentError("config [timing]: warmup must be an integer >= 0, got $(repr(warmup))"))
        cache && throw(ArgumentError("config [decisions]: cache must be false for purpose timing (no cache hits in timed calls)"))
        execution.julia_threads == workers || throw(
            ArgumentError(
                "config [execution]: julia_threads = $(execution.julia_threads) must equal the closed-loop config's " *
                    "$timing_source workers = $workers for purpose timing (one Julia thread per worker)",
            ),
        )
        execution.blas_threads == 1 ||
            throw(ArgumentError("config [execution]: blas_threads must be 1 for purpose timing, got $(execution.blas_threads)"))
        timing = (; states = Int(k), warmup = Int(warmup))
    elseif haskey(config, "timing")
        throw(ArgumentError("config: [timing] is read only with purpose = \"timing\", got purpose = $(repr(purpose))"))
    end

    if purpose in ("pilot", "kept")
        numerics == cl.controller_numerics || throw(
            ArgumentError(
                "config [inputs] physics: the [controller.numerics] of $(inputs["physics"]) ($numerics) differ from the " *
                    "closed-loop config's ($(cl.controller_numerics)); a $purpose run uses the closed loop's controller model",
            ),
        )
    end
    return (;
        seed, purpose, state_source = String(state_source), states = (; entry = String(inputs["states"]), path = states_path),
        slice = (Int(slice[1]), Int(slice[2])),
        closed_loop = (;
            entry = String(inputs["closed_loop"]), path = closed_loop_path, sha256 = file_sha256(closed_loop_path), settings = cl,
            t_solve = cl.training.timing.t_solve, bounds = cl.training.bounds, search = cl.controller,
        ),
        physics = (; entry = String(inputs["physics"]), path = physics_path, sha256 = file_sha256(physics_path), numerics),
        models, fit_paths, alphas, psis = [0.0; [margin(a) for a in alphas]], workers = Int(workers), cache, timing, execution,
    )
end

"""
    read_states(path::AbstractString) -> Vector{NamedTuple}

The rows of the states file at `path` in file order, each `(; run_id, cycle, point,
stratum)`. `ArgumentError` naming the file for a header other than
run_id,cycle,point,stratum, an incomplete last line, a malformed row, a stratum other than
1 or 2, a row listed twice and two rows in one cycle of a run. Test list 6, SD3.
"""
function read_states(path::AbstractString)
    output = read_output(path)
    output.incomplete && throw(ArgumentError("the states file $path is incomplete: its last line has no newline"))
    lines = output.lines
    (!isempty(lines) && lines[1] == STATES_HEADER) ||
        throw(ArgumentError("the states file $path must have the header $STATES_HEADER, got $(repr(isempty(lines) ? "" : lines[1]))"))
    rows = NamedTuple{(:run_id, :cycle, :point, :stratum), Tuple{String, Int, Int, Int}}[]
    seen, cycles = Set{Tuple{String, Int, Int}}(), Set{Tuple{String, Int}}()
    for (n, line) in enumerate(lines[2:end])
        fields = split(line, ',')
        values = length(fields) == 4 ? (String(fields[1]), tryparse(Int, fields[2]), tryparse(Int, fields[3]), tryparse(Int, fields[4])) : nothing
        (values !== nothing && !isempty(values[1]) && all(v -> v !== nothing, values)) ||
            throw(ArgumentError("the states file $path: row $n ($(repr(line))) is not run_id,cycle,point,stratum"))
        run_id, cycle, point, stratum = values
        stratum in (1, 2) || throw(ArgumentError("the states file $path: row $n has stratum $stratum, not 1 or 2"))
        (run_id, cycle, point) in seen &&
            throw(ArgumentError("the states file $path lists run $run_id, cycle $cycle, point $point twice"))
        (run_id, cycle) in cycles &&
            throw(ArgumentError("the states file $path has two rows in run $run_id, cycle $cycle (at most one state per cycle)"))
        push!(seen, (run_id, cycle, point))
        push!(cycles, (run_id, cycle))
        push!(rows, (; run_id, cycle, point, stratum))
    end
    return rows
end

"""
    fit_runs(settings::NamedTuple, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> NamedTuple

The fits of the config, restored and checked: `fits` (model => (; Pu, Re, beta) of
`GPFit`), `ids` (model => output => fit run ID), `restored` (model => output =>
`restore_fit_run`'s result), `runs` (the launch of the fits, `gp_launch_runs`), `fitting`
(the stems each fit was fitted on, its fitting runs, plus its validation runs for
fit_runs = training) and `range` ((min, max) of y_feed, 1, over the fitting samples, equal
for every fit). Before a fit is restored: its fit.toml kind is the model, its output the
output key, its config's state_source the config's, an M2-M4 fit names a physics table and
every input is one of the state's or the decision's. After: all fits name one launch and
have one y_feed range; for purposes pilot and kept, `check_fit_physics` (B2 of the PR 2
design). The fit run directories, the paths in the fits' configs and their launch paths
(compared after resolution) are resolved by `gp_path` with `results_root`. `ArgumentError`
naming the fit and the value otherwise. Test list 6, SD1.
"""
function fit_runs(settings::NamedTuple, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    known_inputs = Set(keys(CO2CaptureAdsorptionModels.GP_INPUTS))
    fits = Dict{String, NamedTuple}()
    ids = Dict{String, Dict{String, String}}()
    restored = Dict{String, Dict{String, Any}}()
    launches, ranges, fitting = Dict{String, Any}(), Dict{String, Any}(), Dict{String, Set{String}}()
    for m in settings.models
        ids[m], restored[m] = Dict{String, String}(), Dict{String, Any}()
        for o in OUTPUTS
            directory = gp_path(getfield(settings.fit_paths[m], Symbol(o)), repository; results_root)
            id = basename(normpath(directory))
            what = "fit $id ([fits.$m] $o)"
            isfile(joinpath(directory, "fit.toml")) || throw(ArgumentError("$what: no fit run at $directory"))
            record = TOML.parsefile(joinpath(directory, "fit.toml"))
            config = TOML.parsefile(joinpath(directory, "config.toml"))
            record["kind"] == m || throw(ArgumentError("$what: a fit of kind $(record["kind"]), not of model $m"))
            record["output"] == o || throw(ArgumentError("$what: a fit of output $(record["output"]), not $o"))
            source = get(get(config, "inputs", Dict()), "state_source", nothing)
            source == settings.state_source ||
                throw(ArgumentError("$what: fitted with state_source $(repr(source)), the config's is $(settings.state_source)"))
            physics = get(get(config, "inputs", Dict()), "physics", "")
            m == "M1" || (physics isa AbstractString && !isempty(physics)) ||
                throw(ArgumentError("$what: names no physics table ([inputs] physics), which model $m needs"))
            for input in record["inputs"]
                input in known_inputs ||
                    throw(ArgumentError("$what: input $input is neither the decision's nor one of the state's (gp_fixed)"))
            end
            r = restore_fit_run(directory, repository; results_root)
            ids[m][o], restored[m][o] = id, r
            inputs = r.settings.inputs
            launches[id] = Tuple(gp_path(inputs[k], repository; results_root) for k in ("batch", "run_list", "runs_root", "split"))
            ranges[id] = extrema(s.y_feed for s in r.training)
            fitting[id] = r.settings.model["fit_runs"] == "fitting" ? Set(r.runs.fitting) : union(r.runs.fitting, r.runs.validation)
        end
        fits[m] = (; Pu = restored[m]["Pu"].fit, Re = restored[m]["Re"].fit, beta = restored[m]["beta"].fit)
    end
    allequal(values(launches)) || throw(
        ArgumentError("the fits name different launches (batch, run list, runs root, split): $(join(("$k: $v" for (k, v) in sort!(collect(launches))), "; "))"),
    )
    allequal(values(ranges)) ||
        throw(ArgumentError("the fits' y_feed ranges differ: $(join(("$k: $v" for (k, v) in sort!(collect(ranges))), "; "))"))
    runs = restored[first(settings.models)]["Pu"].runs
    check_fit_physics(settings, restored, runs, repository; results_root)
    return (; fits, ids, restored, runs, fitting, range = first(values(ranges)))
end

"""
    check_fit_physics(settings::NamedTuple, restored::AbstractDict, runs::NamedTuple, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> Nothing

For purposes pilot and kept (B2 of the PR 2 design): each M2-M4 fit's physics table is the
predictions.csv of a finished mpc_predictions run whose `[controller.numerics]` and
state_source are the config's; for kept, also its source runs are runs of the launch
`runs` (test list 6, SD1: "a W19 table from the launch runs"). A fit whose physics is a
W19 batch file (`physics_is_batch`) has each member run checked so, the members found
under its `physics_runs_root` (required) by `physics_batch_members` with `require_clean` (each
member `dirty = false` and `on_origin_main = true`; test list 8, PB2, PB5). An
`ArgumentError` naming the fit and the table (and the member) otherwise. Smoke and timing
configs are not checked. The tables, batch files and runs roots are resolved by `gp_path`
with `results_root`.
"""
function check_fit_physics(settings::NamedTuple, restored::AbstractDict, runs::NamedTuple, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    settings.purpose in ("pilot", "kept") || return nothing
    launch_ids = Set(i.run_id for i in runs.infos)
    for (m, outputs) in restored, (o, r) in outputs
        m == "M1" && continue
        inputs = r.settings.inputs
        fit = "[fits.$m] $o"
        if physics_is_batch(inputs["physics"])
            batch = gp_path(inputs["physics"], repository; results_root)
            runs_root = get(inputs, "physics_runs_root", "")
            (runs_root isa AbstractString && !isempty(runs_root)) ||
                throw(ArgumentError("$fit: physics $batch is a W19 batch file, which needs physics_runs_root (the folder of its run directories)"))
            members = try
                physics_batch_members(batch, gp_path(runs_root, repository; results_root); require_clean = true)
            catch error
                error isa ArgumentError ? throw(ArgumentError("$fit: $(error.msg)")) : rethrow()
            end
            targets = [("$fit: physics batch $batch, member $(x.label) ($(x.name))", x.directory) for x in members]
        else
            table = gp_path(inputs["physics"], repository; results_root)
            what = "$fit: physics table $table"
            basename(table) == "predictions.csv" && isfile(joinpath(dirname(table), "provenance.toml")) ||
                throw(ArgumentError("$what is not the predictions.csv of an mpc_predictions run"))
            targets = [(what, dirname(table))]
        end
        for (what, directory) in targets
            haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time") ||
                throw(ArgumentError("$what: its run did not finish (no end_time)"))
            predictions = PREDICTIONS.prediction_settings(TOML.parsefile(joinpath(directory, "config.toml")))
            predictions.numerics == settings.physics.numerics ||
                throw(ArgumentError("$what: made with [controller.numerics] $(predictions.numerics), not the config's $(settings.physics.numerics)"))
            String(predictions.state_source) == settings.state_source ||
                throw(ArgumentError("$what: made with state_source $(predictions.state_source), not $(settings.state_source)"))
            settings.purpose == "kept" || continue
            sources = [s["run_id"] for s in TOML.parsefile(joinpath(directory, "sources.toml"))["runs"]]
            all(in(launch_ids), sources) || throw(ArgumentError("$what: its source runs are not all runs of the fits' launch"))
        end
    end
    return nothing
end

"""
    check_feed(run_id::AbstractString, directory::AbstractString, trajectory::FeedTrajectory, cycles::AbstractDict) -> Nothing

That the regenerated feed `trajectory` of the source run `run_id` equals its feed.csv bit
for bit: every row is a hold of the trajectory at its `t_run_s` (s) with `string`-equal
y_feed (1), flow_factor (1) and v_feed (m s^-1), and every hold of the trajectory between
the run's first cycle start and last cycle end (cycles.csv, s) is a row. `ArgumentError`
naming the run and feed.csv otherwise (test list 6, SD1 and SD14 pilot checks).
"""
function check_feed(run_id::AbstractString, directory::AbstractString, trajectory::FeedTrajectory, cycles::AbstractDict)
    rows = TRAINING.csv_rows(joinpath(directory, "feed.csv"))
    for row in rows
        t = parse(Float64, row["t_run_s"])
        k = findfirst(==(t), trajectory.t)
        same = k !== nothing && string(trajectory.y_feed[k]) == row["y_feed"] &&
            string(trajectory.flow_factor[k]) == row["flow_factor"] &&
            string(trajectory.flow_factor[k] * trajectory.v_0) == row["v_feed_m_s"]
        same || throw(
            ArgumentError("source run $run_id: the feed.csv row at t_run_s = $(row["t_run_s"]) s is not a hold of the feed regenerated from its config"),
        )
    end
    numbers = sort!([parse(Int, c) for c in keys(cycles)])
    t_start = parse(Float64, cycles[string(first(numbers))]["t_run_start_s"])
    t_end = parse(Float64, cycles[string(last(numbers))]["t_run_end_s"])
    listed = Set(parse(Float64, row["t_run_s"]) for row in rows)
    for t in trajectory.t
        t_start <= t < t_end && !(t in listed) &&
            throw(ArgumentError("source run $run_id: the regenerated feed has a hold at $t s that feed.csv does not list"))
    end
    return nothing
end

"""
    source_run(info::GPRunInfo, settings::NamedTuple, tables::NamedTuple) -> NamedTuple

A source run of the slice with its `tables` (`saved_run_tables`), read from its directory: `run_id`, `directory`, `provenance`,
`config`, `training` (`mpc_training_settings`), `ncells`, `bounds` (its decision bounds),
`p_controller` (its case with its operating departures only, the controller model's),
`trajectory` (its feed regenerated from its config) and `tables`.
`ArgumentError` naming the run for a run that did not finish, decision bounds other than
the closed-loop config's, a study t_solve that is not a multiple of its max_dt (s), and a
regenerated feed unlike its feed.csv (`check_feed`). Test list 6, SD1.
"""
function source_run(info::GPRunInfo, settings::NamedTuple, tables::NamedTuple)
    (; run_id, directory) = info
    provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
    haskey(provenance, "end_time") || throw(ArgumentError("source run $run_id did not finish: provenance.toml has no end_time"))
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    training = TRAINING.mpc_training_settings(config)
    training.bounds == settings.closed_loop.bounds || throw(
        ArgumentError(
            "source run $run_id: its [decision_bounds] $(training.bounds) differ from the closed-loop config's " *
                "$(settings.closed_loop.bounds) ($(settings.closed_loop.entry)); the search uses the source run's bounds",
        ),
    )
    t_solve, max_dt = settings.closed_loop.t_solve, training.numerics.max_dt
    CO2CaptureAdsorptionModels.is_multiple(t_solve, max_dt) || throw(
        ArgumentError("the study's t_solve = $t_solve s is not a multiple of source run $run_id's max_dt = $max_dt s, so tau + t_solve is off its step grid"),
    )
    departures = TRAINING.config_departures(config)
    CLOSED_LOOP.check_estimator_departures(:full_state, departures)
    operating_only = filter(change -> first(first(change)) === :operating, departures)
    p_controller, _ = apply_departures(TRAINING.case_parameters(config), operating_only)
    trajectory = TRAINING.training_feed(training, TRAINING.training_streams(config).feed)
    check_feed(run_id, directory, trajectory, tables.cycles)
    return (;
        run_id, directory, provenance, config, training, ncells = training.ncells, bounds = training.bounds, p_controller,
        trajectory, tables,
    )
end

"""
    decision_inputs(settings::NamedTuple, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> NamedTuple

Everything a run reads besides its configs, checked before a run directory is made:
`fits`, `fit_ids`, `range` and `fitting` (`fit_runs`), `sources` (run ID => `source_run`)
and `states`, the rows of the slice in file order, each `(; run_id, cycle, point,
stratum, row, cycle_row, sample)` with its points.csv and cycles.csv rows and its
`GPSample`, `states_sha256` and `states_rows`, the states file's row count. A state is
refused, naming it, unless the slice lies
inside the states file and the state's run is a test run of the fits' launch (class test,
stem in the split's test set) and among no fit's fitting runs, and its points.csv row is
a decision point, not in a warm-up cycle, admissible, with committed t_ads >= tau + t_solve
(s; the study's t_solve), and for stratum 2 has y_feed (1) inside the fits' range. The
fits are read by `fit_runs` with `results_root`. Test list 6, SD1 and SD3.
"""
function decision_inputs(settings::NamedTuple, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    fitted = fit_runs(settings, repository; results_root)
    rows = read_states(settings.states.path)
    first_row, last_row = settings.slice
    last_row <= length(rows) || throw(
        ArgumentError("config [inputs] slice = [$first_row, $last_row] lies outside the states file $(settings.states.entry), which has $(length(rows)) rows"),
    )
    infos = Dict(i.run_id => i for i in fitted.runs.infos)
    t_solve = settings.closed_loop.t_solve
    tables = Dict{String, NamedTuple}()
    samples = Dict{String, Dict{Tuple{Int, Int}, GPSample{Float64}}}()
    states = NamedTuple[]
    for state in rows[first_row:last_row]
        (; run_id, cycle, point, stratum) = state
        what = "state run $run_id, cycle $cycle, point $point"
        info = get(infos, run_id, nothing)
        (info !== nothing && info.class == "test" && info.stem in fitted.runs.test) ||
            throw(ArgumentError("$what: not from a test run of the fits' launch"))
        for (id, stems) in sort!(collect(fitted.fitting); by = first)
            info.stem in stems && throw(ArgumentError("$what: run $run_id ($(info.stem)) is among the fitting runs of fit $id"))
        end
        run_tables = get!(() -> PREDICTIONS.saved_run_tables(info.directory, run_id), tables, run_id)
        matches = filter(r -> r["cycle"] == string(cycle) && r["point"] == string(point), run_tables.points)
        length(matches) == 1 || throw(ArgumentError("$what: points.csv has $(length(matches)) rows at that cycle and point, not 1"))
        row = only(matches)
        row["label"] == "decision" || throw(ArgumentError("$what: label $(row["label"]), not a decision point"))
        row["warmup"] == "false" || throw(ArgumentError("$what: in a warm-up cycle"))
        row["admissible"] == "true" || throw(ArgumentError("$what: not admissible in points.csv"))
        haskey(run_tables.cycles, string(cycle)) || throw(ArgumentError("$what: cycle $cycle is not in cycles.csv"))
        cycle_row = run_tables.cycles[string(cycle)]
        tau = parse(Float64, row["tau_s"])
        t_ads = parse(Float64, cycle_row["t_ads_committed_s"])
        t_ads >= tau + t_solve || throw(
            ArgumentError("$what: not admissible at the study's t_solve = $t_solve s: committed t_ads = $t_ads s < tau + t_solve = $(tau + t_solve) s"),
        )
        y_feed = parse(Float64, row["y_feed"])
        lower, upper = fitted.range
        stratum == 2 && !(lower <= y_feed <= upper) &&
            throw(ArgumentError("$what: a stratum 2 row with y_feed = $y_feed outside the fits' range [$lower, $upper]"))
        by_key = get!(() -> Dict((s.cycle, s.point) => s for s in gp_samples(info)), samples, run_id)
        sample = get(by_key, (cycle, point), nothing)
        sample === nothing && throw(ArgumentError("$what: not a sample of the run (gp_samples)"))
        push!(states, (; run_id, cycle, point, stratum, row, cycle_row, sample))
    end
    sources = Dict{String, NamedTuple}()
    for state in states
        haskey(sources, state.run_id) || (sources[state.run_id] = source_run(infos[state.run_id], settings, tables[state.run_id]))
    end
    return (;
        fits = fitted.fits, fit_ids = fitted.ids, range = fitted.range, fitting = fitted.fitting, sources, states,
        states_sha256 = file_sha256(settings.states.path), states_rows = length(rows),
    )
end

"""
    default_hooks() -> NamedTuple

The calls of the script that the tests replace, as `(; load_state, restrict, physics, gp,
plant)`: `read_state`, `restrict_state`, `predicted_outcome`, `gp_candidate_predictions`
and `predict_cycle`. Every such call of the script goes through these.
"""
default_hooks() = (;
    load_state = read_state, restrict = restrict_state, physics = predicted_outcome, gp = gp_candidate_predictions,
    plant = predict_cycle,
)

"""
    MemoEntry

One entry of a `OnceMemo`: `done`, notified when it is filled; its `value` (or the
candidate failure it threw), whether it `failed` and whether it is `filled`.
"""
mutable struct MemoEntry
    const done::Base.Event
    value::Any
    failed::Bool
    filled::Bool
end

"""
    OnceMemo{K}

A per-state memo of candidate predictions keyed by `K`, safe under a `WorkerPool`'s
threads: each key is computed once, a concurrent get of the same key waits for it, and a
candidate failure (`candidate_failure`) is stored and rethrown on every get. With `enabled
= false` it stores nothing. `hits` counts gets served from the memo.

    OnceMemo{K}(enabled::Bool) -> OnceMemo{K}
"""
struct OnceMemo{K}
    enabled::Bool
    lock::ReentrantLock
    entries::Dict{K, MemoEntry}
    hits::Threads.Atomic{Int}
end

OnceMemo{K}(enabled::Bool) where {K} = OnceMemo{K}(enabled, ReentrantLock(), Dict{K, MemoEntry}(), Threads.Atomic{Int}(0))

"""
    memo_get!(f::Function, memo::OnceMemo, key::Any) -> Any

The value of `key` in `memo`, computed as `f()` on its first get. A candidate failure of
`f` is stored and thrown on this and every later get; any other exception removes the
entry and propagates. Without `memo.enabled`, `f()` on every get.
"""
function memo_get!(f::Function, memo::OnceMemo, key::Any)
    memo.enabled || return f()
    entry, owner = lock(memo.lock) do
        found = get(memo.entries, key, nothing)
        found === nothing || return (found, false)
        created = MemoEntry(Base.Event(), nothing, false, false)
        memo.entries[key] = created
        (created, true)
    end
    if owner
        try
            entry.value = f()
        catch exception
            entry.value, entry.failed = exception, true
            if !(exception isa Exception && CO2CaptureAdsorptionModels.candidate_failure(exception))
                lock(() -> delete!(memo.entries, key), memo.lock)
                notify(entry.done)
                rethrow()
            end
        end
        entry.filled = true
        notify(entry.done)
    else
        wait(entry.done)
        Threads.atomic_add!(memo.hits, 1)
    end
    entry.failed && throw(entry.value)
    return entry.value
end

"""
    memo_value(memo::OnceMemo, key::Any) -> Union{Nothing, Some}

`Some(value)` of a filled entry of `memo` that did not fail, else `nothing`.
"""
function memo_value(memo::OnceMemo, key::Any)
    entry = lock(() -> get(memo.entries, key, nothing), memo.lock)
    (entry === nothing || !entry.filled || entry.failed) && return nothing
    return Some(entry.value)
end

"""
    source_controller_settings(settings::NamedTuple, source::NamedTuple) -> ControllerSettings

The search settings at a state of `source`: Pu_min (1), omega (1), the scales (s, Pa) and
NOMAD from the closed-loop config, and as the nominal decision (the origin of the scaled
variables) the source run's operating t_ads (s) and P_I (Pa) with its operating departures
(B11 of the PR 2 design).
"""
function source_controller_settings(settings::NamedTuple, source::NamedTuple)
    c, o = settings.closed_loop.search, source.p_controller.operating
    return ControllerSettings(;
        c.Pu_min, c.omega, t_ads_nominal = o.t_ads, P_I_nominal = o.P_I, c.t_ads_scale, c.P_I_scale, c.nomad,
    )
end

"""
    state_context(inputs::NamedTuple, settings::NamedTuple, state::NamedTuple; hooks::NamedTuple = default_hooks()) -> NamedTuple

The inputs of a state (a row of `inputs.states`): `state`, `source`, `full_state` (the
saved N = 100 state, `hooks.load_state`) and `load_s`, its wall time (s); `position` and
`head` (its points.csv row); `feed_held`, the feed of the segment that ended at tau (y_feed,
1; v_feed, m s^-1); `committed`, the cycle's committed decision (s, Pa), the plan in force;
`tau` (s); `fixed`, the GP inputs of the state (`gp_fixed`); `boundaries`, the elapsed
times (s) of the cycle's adsorption points after tau and before the committed t_ads,
sorted; `t_run`, the cycle's start on the run clock (s); `t_step`, the run time of its
adsorption start (s), as `predict_cycle` accumulates it; `min_gap` (s) and `trajectory`,
the source run's; `bounds` and `o`, the source run's decision bounds and operating point
with its operating departures (the admissible set's); `search` (`source_controller_settings`)
and `seed`, the NOMAD seed `decision_seed(config seed, cycle, point)`, the same for every
model and margin of the state (states of different runs at one cycle and point share it).
"""
function state_context(inputs::NamedTuple, settings::NamedTuple, state::NamedTuple; hooks::NamedTuple = default_hooks())
    source = inputs.sources[state.run_id]
    (; cycle, point, row, cycle_row) = state
    saved = source.tables.states[(string(cycle), string(point))]
    started = time_ns()
    full_state = hooks.load_state(joinpath(source.directory, saved["file"]), parse(Int, saved["record"]), source.ncells)
    load_s = (time_ns() - started) / 1.0e9
    committed = CycleDecision(parse(Float64, cycle_row["t_ads_committed_s"]), parse(Float64, cycle_row["P_I_committed_Pa"]))
    tau = parse(Float64, row["tau_s"])
    boundaries = sort!(
        [
            parse(Float64, r["elapsed_s"]) for r in source.tables.points if
                r["cycle"] == string(cycle) && r["step"] == "ads" && tau < parse(Float64, r["elapsed_s"]) < committed.t_ads
        ],
    )
    t_run = parse(Float64, cycle_row["t_run_start_s"])
    return (;
        state, source, full_state, load_s,
        position = CyclePosition(cycle, Symbol(row["step"]), parse(Float64, row["elapsed_s"])),
        head = PREDICTIONS.point_ledger(row), feed_held = FeedInput(parse(Float64, row["y_feed"]), parse(Float64, row["v_feed_m_s"])),
        committed, tau, fixed = gp_fixed(state.sample), boundaries, t_run,
        t_step = t_run + Float64(source.training.p.operating.t_press), min_gap = Float64(source.training.timing.min_gap),
        trajectory = source.trajectory, bounds = source.bounds, o = source.p_controller.operating,
        search = source_controller_settings(settings, source), seed = decision_seed(settings.seed, cycle, point),
    )
end

"""
    state_pool(context::NamedTuple, settings::NamedTuple) -> WorkerPool

A pool of `settings.workers` workers for one state, each owning `(; controller, plant)`:
a new controller model of the source run (`prediction_model` on the physics config's
numerics) and a new plant model (`training_model`), so that no model is shared between
tasks. `close` it after the state.
"""
function state_pool(context::NamedTuple, settings::NamedTuple)
    source = context.source
    make = () -> (; controller = PREDICTIONS.prediction_model(source, settings.physics.numerics), plant = TRAINING.training_model(source.training))
    return WorkerPool(make, settings.workers)
end

"""
    gp_cached_evaluator(memo::OnceMemo, fits::NamedTuple, fixed::AbstractDict, psi::Real, physics::Union{Nothing, Function}, gp::Function) -> Function

The candidate function `(model, d) -> (; Pu, Re, beta)` of `search_decision` for the fits
of one model at a state with the cache on: the candidate predictions `gp(fits, fixed, d,
prediction)` (`gp_candidate_predictions`; `prediction` is `physics(model, d)`, or `nothing`
without `physics`), computed once per (t_ads, P_I) in `memo`, the model's memo at the state,
since they do not depend on psi; then `gp_evaluator`'s finiteness check and Pu = mu_Pu - psi
sd_Pu, Re = mu_Re, beta = mu_beta (all 1). Plan :227; test list 6, SD5, SD6.
"""
function gp_cached_evaluator(memo::OnceMemo, fits::NamedTuple, fixed::AbstractDict, psi::Real, physics::Union{Nothing, Function}, gp::Function)
    return function (model::Any, d::CycleDecision)
        p = memo_get!(memo, (d.t_ads, d.P_I)) do
            gp(fits, fixed, d, physics === nothing ? nothing : physics(model, d))
        end
        for (name, value) in pairs(p)
            isfinite(value) || throw(CandidateRefused("GP prediction $name = $value at t_ads = $(d.t_ads) s, P_I = $(d.P_I) Pa is not finite"))
        end
        return (; Pu = p.mu_Pu - psi * p.sd_Pu, Re = p.mu_Re, beta = p.mu_beta)
    end
end

"""
    state_physics(memo::OnceMemo, controller::ControllerState, context::NamedTuple, hooks::NamedTuple) -> Function

The physics prediction `(worker, d) -> (; Pu, Re, beta)` at a state: `hooks.physics`
(`predicted_outcome`) of the worker's controller model from the restricted state
`controller` under the candidate `d` and the feed held at tau, with no boundaries (as W19),
once per (t_ads, P_I) in the state's `memo`, shared by M2-M4 and the reference, whose
evaluator it is. Test list 6, SD5, SD6.
"""
function state_physics(memo::OnceMemo, controller::ControllerState, context::NamedTuple, hooks::NamedTuple)
    return (worker::Any, d::CycleDecision) -> memo_get!(memo, (d.t_ads, d.P_I)) do
        hooks.physics(worker.controller, controller, context.feed_held, Float64[], d)
    end
end

"""
    no_plan_reason(search::SearchResult, box::NamedTuple) -> String

Why a search returned no plan: the admissible set `box` (`admissible_set`) has no width,
every candidate failed, or NOMAD returned no point (with its status).
"""
function no_plan_reason(search::SearchResult, box::NamedTuple)
    (first(box.t_ads) < last(box.t_ads) && first(box.P_I) < last(box.P_I)) || return "the admissible set has no width"
    any(r -> r.ok, search.rows) || return "every candidate failed"
    return "NOMAD returned no point (status $(search.status))"
end

"""
    reproduction_exception(numerics::CycleNumerics, trajectory::FeedTrajectory, t_step::Real, boundaries::AbstractVector{<:Real}) -> Bool

Whether the documented exception of `predict_cycle` can apply to a cycle whose adsorption
starts at the run time `t_step` (s) with the soft `boundaries` (s, step-local): a hold of
`trajectory` starts at the run time of a boundary b (h == t_step + b) and its step-local
time rounds below it (`snap_to_grid(h - t_step) < b`), where the plant applies the hold
from b and the prediction from the grid point before (src/plant/predict.jl). Test list 6,
SD8 (B13).
"""
function reproduction_exception(numerics::CycleNumerics, trajectory::FeedTrajectory, t_step::Real, boundaries::AbstractVector{<:Real})
    return any(trajectory.t) do h
        any(b -> h == t_step + b && CO2CaptureAdsorptionModels.snap_to_grid(h - t_step, numerics) < b, boundaries)
    end
end

"""
    plant_cycles(pool::WorkerPool, context::NamedTuple, decisions::AbstractVector{<:CycleDecision}, hooks::NamedTuple) -> Vector

The rest of the state's cycle in the plant under each of `decisions`, one pool job each:
`hooks.plant` (`predict_cycle`) of the worker's plant model from the full saved state,
position and head, with the regenerated trajectory, t_run, min_gap and the boundaries
before the decision's t_ads. Each result is the `PredictedCycle`, or the reason (`String`)
of a plant failure, an `IncompleteSegment` or an `ArgumentError` raised while simulating.
The inputs are checked first on the calling task (`check_prediction`), and their refusal
ends the run, as does any other exception. Test list 6, SD8, SD9.
"""
function plant_cycles(pool::WorkerPool, context::NamedTuple, decisions::AbstractVector{<:CycleDecision}, hooks::NamedTuple)
    before = (d::CycleDecision) -> filter(<(d.t_ads), context.boundaries)
    for d in decisions
        CO2CaptureAdsorptionModels.check_prediction(
            first(pool.models).plant, context.position, d, context.trajectory, 1, nothing, before(d), context.t_run, context.min_gap,
        )
    end
    job = (worker::Any, d::CycleDecision) -> hooks.plant(
        worker.plant, context.full_state, context.position, context.head, d, context.trajectory;
        boundaries = before(d), t_run = context.t_run, min_gap = context.min_gap,
    )
    return map(CO2CaptureAdsorptionModels.run_jobs(pool, job, collect(decisions))) do result
        result isa CapturedException || return result.cycle
        (result.ex isa IncompleteSegment || result.ex isa ArgumentError) || throw(result.ex)
        CO2CaptureAdsorptionModels.failure_reason(result.ex)
    end
end

"""
    state_key(context::NamedTuple) -> Vector{String}

The run_id, cycle and point fields of the state's rows.
"""
state_key(context::NamedTuple) = [context.state.run_id, string(context.state.cycle), string(context.state.point)]

"""
    reproduction_row(context::NamedTuple, result::Any, exception::Bool) -> Tuple{Vector{String}, Bool}

The reproduction.csv row of the state and whether it reproduced the source run: the
reproduction cycle's `PredictedCycle` (`result`; a plant failure's reason does not
reproduce) against cycles.csv, Pu, Re and beta (1) and every ledger column (mol, J, s),
with `===` on the values read back from their text.
"""
function reproduction_row(context::NamedTuple, result::Any, exception::Bool)
    c = context.state.cycle_row
    if result isa AbstractString
        reproduced, values = false, ("NaN", "NaN", "NaN")
    else
        outcome = result.outcome
        ledger = TRAINING.ledger_values(result.ledger)
        reproduced = parse(Float64, c["Pu"]) === outcome.Pu && parse(Float64, c["Re"]) === outcome.Re &&
            parse(Float64, c["beta"]) === outcome.beta &&
            all(k -> parse(Float64, c[TRAINING.LEDGER_COLUMNS[k]]) === ledger[k], eachindex(ledger))
        values = (string(outcome.Pu), string(outcome.Re), string(outcome.beta))
    end
    row = [state_key(context); c["Pu"]; c["Re"]; c["beta"]; values...; string(reproduced); string(exception); DECISIONS_LABEL]
    return row, reproduced
end

"""
    margins(settings::NamedTuple) -> Vector{Tuple{String, Float64}}

The (alpha, psi) of a model's searches in output order: ("", 0) first, then each alpha in
increasing order with psi = `margin(alpha)`.
"""
margins(settings::NamedTuple) = [("", 0.0); [(string(a), margin(a)) for a in sort(settings.alphas)]]

"""
    state_step(context::NamedTuple, settings::NamedTuple, fits::AbstractDict; hooks::NamedTuple = default_hooks()) -> NamedTuple

The member's work on one state (`state_context`), on a new `state_pool`:
1. the restricted state (`hooks.restrict` on a worker's controller model); a state outside
   Mocca's bounds ends the run;
2. the reproduction cycle under the committed decision (`plant_cycles`) against cycles.csv
   (`reproduction_row`), with `reproduction_exception`; not reproduced outside the
   exception, or failed in the plant (also under the exception; decided 2026-12-28), it
   returns that row with `stop = true`, the message naming the state, and nothing else;
3. one `search_decision` per GP model of `fits` (model => (Pu, Re, beta) fits) and margin
   (`margins`), then the reference at psi = 0, each from the committed decision with the
   state's bounds, operating point, settings and seed and the study's t_solve; the
   evaluators share the state's physics memo and each model has its own GP memo (with the
   cache off, `gp_evaluator` and no memo); a search without a plan keeps the committed
   decision, flagged with its reason (`no_plan_reason`);
4. one plant cycle per decision (`plant_cycles`), realised Re_omega = Re + omega beta.
Returns `(; decisions, candidates, reproduction, timing, stop, stop_message)`: the rows of
decisions.csv and candidates.csv in output order, the reproduction.csv row and the
timing.csv rows, each row the vector of its CSV fields in column order, and with `stop` the
error message that ends the member (else ""). Test list 6, SD5-SD9.
"""
function state_step(context::NamedTuple, settings::NamedTuple, fits::AbstractDict; hooks::NamedTuple = default_hooks())
    key = state_key(context)
    timing = Vector{String}[]
    timed_row = (task::AbstractString, model::AbstractString, psi::AbstractString, seconds::Real) ->
    push!(timing, [key; task; model; psi; string(seconds); string(Int(Sys.maxrss())); DECISIONS_LABEL])
    timed_row("load", "", "", context.load_s)
    pool = state_pool(context, settings)
    try
        started = time_ns()
        restricted = only(CO2CaptureAdsorptionModels.run_jobs(pool, (worker::Any, _::Any) -> hooks.restrict(worker.controller, context.full_state), [nothing]))
        restricted isa CapturedException && throw(restricted.ex)
        timed_row("restrict", "", "", (time_ns() - started) / 1.0e9)
        controller = ControllerState(restricted, context.position, context.head)

        started = time_ns()
        reproduction = only(plant_cycles(pool, context, [context.committed], hooks))
        timed_row("reproduction", "", "", (time_ns() - started) / 1.0e9)
        exception = reproduction_exception(first(pool.models).plant.numerics, context.trajectory, context.t_step, context.boundaries)
        reproduction_fields, reproduced = reproduction_row(context, reproduction, exception)
        what = "state run $(context.state.run_id), cycle $(context.state.cycle), point $(context.state.point)"
        stop_message = if reproduction isa AbstractString
            "$what: the reproduction cycle under the committed decision failed in the plant ($reproduction); the member ends"
        elseif !reproduced && !exception
            "$what: the reproduction cycle under the committed decision does not reproduce the source run (reproduction.csv) " *
                "and the documented exception does not apply; the member ends"
        else
            ""
        end
        if !isempty(stop_message)
            return (;
                decisions = Vector{String}[], candidates = Vector{String}[], reproduction = reproduction_fields, timing, stop = true,
                stop_message,
            )
        end

        physics_memo = OnceMemo{NTuple{2, Float64}}(settings.cache)
        physics = state_physics(physics_memo, controller, context, hooks)
        t_solve = settings.closed_loop.t_solve
        search_settings = CO2CaptureAdsorptionModels.with_seed(context.search, context.seed)
        searches = NamedTuple[]
        for m in MODEL_ORDER
            haskey(fits, m) || continue
            gp_memo = OnceMemo{NTuple{2, Float64}}(settings.cache)
            model_physics = m == "M1" ? nothing : physics
            for (alpha, psi) in margins(settings)
                evaluate = settings.cache ? gp_cached_evaluator(gp_memo, fits[m], context.fixed, psi, model_physics, hooks.gp) :
                    gp_evaluator(fits[m], context.fixed, psi, model_physics)
                started = time_ns()
                search = search_decision(pool, search_settings, evaluate, context.tau, t_solve, context.committed, context.bounds, context.o)
                timed_row("search", m, string(psi), (time_ns() - started) / 1.0e9)
                push!(searches, (; model = m, alpha, psi, search, gp_memo))
            end
        end
        started = time_ns()
        search = search_decision(pool, search_settings, physics, context.tau, t_solve, context.committed, context.bounds, context.o)
        timed_row("search", REFERENCE, "0.0", (time_ns() - started) / 1.0e9)
        push!(searches, (; model = REFERENCE, alpha = "", psi = 0.0, search, gp_memo = nothing))

        box = admissible_set(context.tau, t_solve, context.bounds, context.o)
        decisions = [s.search.decision === nothing ? context.committed : s.search.decision for s in searches]
        started = time_ns()
        realised = plant_cycles(pool, context, decisions, hooks)
        timed_row("plant", "", "", (time_ns() - started) / 1.0e9)

        omega = settings.closed_loop.search.omega
        cached = (memo::Union{Nothing, OnceMemo}, k::Tuple) -> memo === nothing ? nothing : memo_value(memo, k)
        decision_rows, candidate_rows = Vector{String}[], Vector{String}[]
        for (s, d, cycle) in zip(searches, decisions, realised)
            (; search) = s
            planned = search.decision !== nothing
            chosen = planned ? CLOSED_LOOP.chosen_candidate(search) : nothing
            gp_value = planned ? cached(s.gp_memo, (d.t_ads, d.P_I)) : nothing
            predicted = chosen === nothing ? fill("", 4) : string.([chosen.Pu, chosen.Re, chosen.beta, chosen.Re_omega])
            failure = cycle isa AbstractString ? cycle : ""
            outcome = cycle isa AbstractString ? (; Pu = NaN, Re = NaN, beta = NaN) : cycle.outcome
            push!(
                decision_rows, [
                    key; string(context.state.stratum); context.state.row["tau_s"]; context.state.row["y_feed"]; s.model; s.alpha;
                    string(s.psi); string(context.seed); string(d.t_ads); string(d.P_I); string(search.infeasible); string(!planned);
                    text_field(planned ? "" : no_plan_reason(search, box)); string(search.status); string(search.refused);
                    string(length(search.rows));
                    gp_value === nothing ? ["", ""] : [string(something(gp_value).mu_Pu), string(something(gp_value).sd_Pu)];
                    predicted; string(outcome.Pu); string(outcome.Re); string(outcome.beta); string(outcome.Re + omega * outcome.beta);
                    text_field(failure); settings.state_source; DECISIONS_LABEL
                ],
            )
            for r in search.rows
                k = (r.t_ads, r.P_I)
                g = cached(s.gp_memo, k)
                p = s.model == "M1" ? nothing : cached(physics_memo, k)
                push!(
                    candidate_rows, [
                        key; s.model; string(s.psi); string(context.tau); string(r.block); string(r.t_ads); string(r.P_I); string(r.ok);
                        string(r.Pu); string(r.Re); string(r.beta); string(r.Re_omega); text_field(r.reason);
                        g === nothing ? ["", ""] : [string(something(g).mu_Pu), string(something(g).sd_Pu)];
                        p === nothing ? ["", "", ""] : [string(something(p).Pu), string(something(p).Re), string(something(p).beta)];
                        DECISIONS_LABEL
                    ],
                )
            end
        end
        return (;
            decisions = decision_rows, candidates = candidate_rows, reproduction = reproduction_fields, timing, stop = false,
            stop_message = "",
        )
    finally
        close(pool)
    end
end

"""
    interval_union_ns(intervals::AbstractVector{<:Tuple{Integer, Integer}}) -> Integer

The length (ns) of the union of the intervals [start, stop] (ns, `time_ns`) in
`intervals`, 0 for none: the time during which at least one of them is open. Intervals
that do not overlap add their lengths. Test list 16, SD12c.
"""
function interval_union_ns(intervals::AbstractVector{<:Tuple{Integer, Integer}})
    total = 0
    isempty(intervals) && return total
    sorted = sort(intervals)
    open_start, open_stop = first(sorted)
    for (start, stop) in sorted[2:end]
        if start > open_stop
            total += Int(open_stop - open_start)
            open_start, open_stop = start, stop
        else
            open_stop = max(open_stop, stop)
        end
    end
    return total + Int(open_stop - open_start)
end

"""
    timed_state(context::NamedTuple, settings::NamedTuple, fits::AbstractDict; hooks::NamedTuple = default_hooks()) -> Vector{Vector{String}}

The decision_timing.csv rows of one state: per GP model of `fits` and margin, then the
reference at psi = 0, `time_block` of one decision with `warmup` untimed calls before the
timed one, each call building `fixed`, the restricted state (`hooks.restrict`, models with
physics only) and the controller state, then one `search_decision` with the cache off.
The physics time is the wall-clock time during which at least one physics call
(`hooks.restrict` or `hooks.physics`) is running: `interval_union_ns` of the calls'
`time_ns` intervals (s), so that calls overlapping on different workers count once; on one
worker it is the sum of their durations. M1's is 0, labelled none. Loading the state is
outside the timed region; no plant cycle is run. Plan Sec. 9; test list 6, SD12; test list
16, SD12c.
"""
function timed_state(context::NamedTuple, settings::NamedTuple, fits::AbstractDict; hooks::NamedTuple = default_hooks())
    warmup, t_solve = settings.timing.warmup, settings.closed_loop.t_solve
    search_settings = CO2CaptureAdsorptionModels.with_seed(context.search, context.seed)
    rows = Vector{String}[]
    pool = state_pool(context, settings)
    try
        cases = [(m, alpha, psi) for m in MODEL_ORDER if haskey(fits, m) for (alpha, psi) in margins(settings)]
        push!(cases, (REFERENCE, "", 0.0))
        for (m, alpha, psi) in cases
            call = function ()
                spans, spans_lock, calls = Tuple{UInt64, UInt64}[], ReentrantLock(), Threads.Atomic{Int}(0)
                fixed = gp_fixed(context.state.sample)
                physics = nothing
                if m != "M1"
                    started = time_ns()
                    restricted = only(CO2CaptureAdsorptionModels.run_jobs(pool, (worker::Any, _::Any) -> hooks.restrict(worker.controller, context.full_state), [nothing]))
                    restricted isa CapturedException && throw(restricted.ex)
                    stopped = time_ns()
                    Base.@lock spans_lock push!(spans, (started, stopped))
                    controller = ControllerState(restricted, context.position, context.head)
                    physics = function (worker::Any, d::CycleDecision)
                        t0 = time_ns()
                        try
                            return hooks.physics(worker.controller, controller, context.feed_held, Float64[], d)
                        finally
                            t1 = time_ns()
                            Base.@lock spans_lock push!(spans, (t0, t1))
                            Threads.atomic_add!(calls, 1)
                        end
                    end
                end
                evaluate = m == REFERENCE ? physics : gp_evaluator(fits[m], fixed, psi, physics)
                search = search_decision(pool, search_settings, evaluate, context.tau, t_solve, context.committed, context.bounds, context.o)
                physics_ns = Base.@lock spans_lock interval_union_ns(spans)
                return (; search, physics_s = physics_ns / 1.0e9, physics_calls = calls[])
            end
            timed = GP_TIMING.time_block(call, warmup, 1)
            result = timed.result
            push!(
                rows, [
                    state_key(context); m; alpha; string(psi); string(warmup); string(only(timed.seconds)); string(result.physics_s);
                    m == "M1" ? "none" : "predicted_outcome"; string(result.physics_calls); "0"; string(length(result.search.rows));
                    DECISIONS_LABEL
                ],
            )
        end
    finally
        close(pool)
    end
    return rows
end

"""
    timing_summary(rows::AbstractVector{<:AbstractVector}) -> Vector{Vector{String}}

The decision_timing_summary.csv rows: per (model, alpha) of the decision_timing.csv `rows`
in their order, the number of states, `timing_statistics` of decision_s (s) and the mean
physics share physics_s / decision_s (1).
"""
function timing_summary(rows::AbstractVector{<:AbstractVector})
    column = (name::AbstractString) -> findfirst(==(name), DECISION_TIMING_HEADER)
    model, alpha, psi = column("model"), column("alpha"), column("psi")
    decision, physics = column("decision_s"), column("physics_s")
    keys_in_order = unique([(r[model], r[alpha], r[psi]) for r in rows])
    return map(keys_in_order) do (m, a, p)
        mine = filter(r -> (r[model], r[alpha]) == (m, a), rows)
        seconds = [parse(Float64, r[decision]) for r in mine]
        share = sum(parse(Float64, r[physics]) / parse(Float64, r[decision]) for r in mine) / length(mine)
        s = GP_TIMING.timing_statistics(seconds)
        [m, a, p, string(length(mine)), string(s.median), string(s.min), string(s.max), string(s.p10), string(s.p90), string(share), DECISIONS_LABEL]
    end
end

"""
    sources_text(settings::NamedTuple, inputs::NamedTuple) -> String

The text of sources.toml (B5 of the PR 2 design), deterministic: the label and
state_source; the states file as given, its SHA-256 and its row count (states_rows, added
2026-12-28), the slice; the closed-loop and
physics configs as given and their SHA-256; Pu_min and omega (1) and t_solve_s (s) read
from the closed-loop config; the fit run IDs by model and output; and per source run of
the slice its run_id, commit, dirty, end_time, hostname and cpu_model.
"""
function sources_text(settings::NamedTuple, inputs::NamedTuple)
    run_ids = unique(s.run_id for s in inputs.states)
    provenance = (id::AbstractString, name::AbstractString) -> get(inputs.sources[id].provenance, name, "")
    record = Dict{String, Any}(
        "label" => DECISIONS_LABEL, "state_source" => settings.state_source, "states" => settings.states.entry,
        "states_sha256" => inputs.states_sha256, "states_rows" => inputs.states_rows, "slice" => collect(settings.slice), "closed_loop" => settings.closed_loop.entry,
        "closed_loop_sha256" => settings.closed_loop.sha256, "physics" => settings.physics.entry,
        "physics_sha256" => settings.physics.sha256, "Pu_min" => settings.closed_loop.search.Pu_min,
        "omega" => settings.closed_loop.search.omega, "t_solve_s" => settings.closed_loop.t_solve,
        "fits" => Dict{String, Any}(m => Dict{String, Any}(ids) for (m, ids) in inputs.fit_ids),
        "runs" => [
            Dict{String, Any}(
                "run_id" => id, "commit" => provenance(id, "commit"), "dirty" => provenance(id, "dirty"),
                "end_time" => provenance(id, "end_time"), "hostname" => provenance(id, "hostname"),
                "cpu_model" => provenance(id, "cpu_model"),
            ) for id in run_ids
        ],
    )
    return sprint(io -> TOML.print(io, record; sorted = true))
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root(), hooks::NamedTuple = default_hooks()) -> String

Run the single decisions of the config at `config_path` in a new run directory and return
it. Before the run directory exists: `decisions_settings`, `apply_execution` (threads) and
`decision_inputs`, so that every refusal leaves no run directory. Then sources.toml and,
per state of the slice in file order, `state_context` and `state_step`, its rows appended
to decisions.csv, candidates.csv, reproduction.csv and timing.csv. A state whose
reproduction cycle does not reproduce the source run outside the documented exception, or
fails in the plant, ends the run with an error naming it, after its reproduction row,
without `finish_run`. With
purpose timing, `timed_state` on the first `[timing] states` states instead, then
decision_timing_summary.csv and hardware.toml. `hooks` replace the script's calls
(`default_hooks`). Input paths are resolved with `results_root = root` (`gp_path`): a
relative path whose first component is `results` is read from the results root in use.
"""
function main(
        config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root(),
        hooks::NamedTuple = default_hooks(),
    )
    config = TOML.parsefile(config_path)
    settings = decisions_settings(config, repository; results_root = root)
    apply_execution(config)
    inputs = decision_inputs(settings, repository; results_root = root)
    run = start_run("gp_single_decisions", config_path; root, repository, state_source = settings.state_source)
    write_output(run, "sources.toml", sources_text(settings, inputs))
    if settings.timing !== nothing
        create_output(run, "decision_timing.csv", csv_row(DECISION_TIMING_HEADER))
        rows = Vector{String}[]
        for state in inputs.states[1:min(settings.timing.states, length(inputs.states))]
            context = state_context(inputs, settings, state; hooks)
            state_rows = timed_state(context, settings, inputs.fits; hooks)
            append_output(run, "decision_timing.csv", join(csv_row.(state_rows)))
            append!(rows, state_rows)
        end
        write_output(run, "decision_timing_summary.csv", join(csv_row.([[DECISION_TIMING_SUMMARY_HEADER]; timing_summary(rows)])))
        hardware = Dict{String, Any}(
            "cpu_model" => Sys.cpu_info()[1].model, "cpu_threads" => Sys.CPU_THREADS, "julia_version" => string(VERSION),
            "blas_config" => string(BLAS.get_config()), "blas_threads" => BLAS.get_num_threads(), "julia_threads" => Threads.nthreads(),
            "warmup" => settings.timing.warmup, "states" => length(unique((r[1], r[2], r[3]) for r in rows)),
        )
        write_output(run, "hardware.toml", sprint(io -> TOML.print(io, hardware; sorted = true)))
        finish_run(run)
        return run.directory
    end
    for (name, header) in (
            ("decisions.csv", DECISIONS_HEADER), ("candidates.csv", CANDIDATES_HEADER), ("reproduction.csv", REPRODUCTION_HEADER),
            ("timing.csv", TIMING_HEADER),
        )
        create_output(run, name, csv_row(header))
    end
    for state in inputs.states
        context = state_context(inputs, settings, state; hooks)
        step = state_step(context, settings, inputs.fits; hooks)
        isempty(step.decisions) || append_output(run, "decisions.csv", join(csv_row.(step.decisions)))
        isempty(step.candidates) || append_output(run, "candidates.csv", join(csv_row.(step.candidates)))
        append_output(run, "reproduction.csv", csv_row(step.reproduction))
        append_output(run, "timing.csv", join(csv_row.(step.timing)))
        step.stop && error(step.stop_message)
    end
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/gp_single_decisions.jl <config.toml>")
    main(only(ARGS))
end
