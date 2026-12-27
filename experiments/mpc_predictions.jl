# Controller-model predictions of the MPC study (plan docs/plans/mpc-interface-and-training-data.md,
# Sec. 2.11 line 248, W19): for every admissible, non-warm-up recording point of the named
# training runs (experiments/mpc_training.jl), the controller model's one-cycle prediction of
# the cycle's outcome from the saved plant state at that point. Pass `state_source =
# "full_state"`: the saved state restricted onto the controller grid (W16, full state
# knowledge; D024), the position and the ledger of the cycle so far from points.csv, the
# cycle's committed decision from cycles.csv, and the feed information available at tau,
# `feed_information = "held"`: the feed of the segment that ended at tau (points.csv), never
# the realised later feed. The controller model is the source run's case with its operating
# departures only (its mismatch is the plant's alone) on [controller.numerics]. Reads the
# source runs, never writes to them. The source runs are found in [inputs] runs_root, or,
# when it is omitted (plan Sec. 2.15), in the results root in use (RESULTS_ROOT, else results/).
#
#     julia --project experiments/mpc_predictions.jl experiments/configs/mpc_predictions_smoke.toml
#
# Outputs: predictions.csv (one row per sample, PREDICTIONS_HEADER; the format
# src/gp/inputs.jl read_physics reads), timing.csv (one row per prediction), sources.toml
# (the source runs read) and load_timing.toml.
const SCRIPT_START = time()
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
# The closed-loop script's controller tables and departure check, and through it the
# training script's config readers and outputs.
const CLOSED_LOOP = Module(:PredictionsClosedLoop)
Base.include(CLOSED_LOOP, joinpath(@__DIR__, "closed_loop.jl"))
const TRAINING = CLOSED_LOOP.TRAINING
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using TOML: TOML
const LOADED = time()

const TOP_ENTRIES = ("seed", "state_source", "feed_information", "cycles", "inputs", "controller", "execution")
const INPUT_ENTRIES = ("batch",)
const OPTIONAL_INPUT_ENTRIES = ("runs_root",)
const CONTROLLER_ENTRIES = ("numerics",)

"""
    PREDICTIONS_HEADER -> Vector{String}

Columns of `predictions.csv`, one row per sample: the source run's directory name
(`run_id`), the point's cycle, number and label; the pass (`state_source`) and the feed
information (`feed_information`); the point's τ (s), step and elapsed time (s) in the
plant, and the controller's elapsed time at the start of the prediction (s); the
committed decision (`t_ads_s`, s; `P_I_Pa`, Pa); the feed the prediction held (y_feed, 1;
v_feed, m s⁻¹); and the predicted purity, recovery and beta (1, `cycle_outcome`).
"""
const PREDICTIONS_HEADER = [
    "run_id", "cycle", "point", "label", "state_source", "feed_information", "tau_s", "step", "elapsed_s",
    "elapsed_controller_s", "t_ads_s", "P_I_Pa", "y_feed_used", "v_feed_used_m_s", "Pu", "Re", "beta",
]

"""
    PREDICTIONS_TIMING_HEADER -> Vector{String}

Columns of `timing.csv`, one row per prediction: its key; wall, compilation,
recompilation and garbage-collection times (s) and bytes allocated of the `predict_cycle`
call, from `@timed`; its segments and accepted ministeps; and the peak resident memory of
the process after it (bytes).
"""
const PREDICTIONS_TIMING_HEADER = [
    "run_id", "cycle", "point", "wall_s", "compile_s", "recompile_s", "gc_s", "bytes", "segments", "ministeps",
    "maxrss_bytes",
]

"""
    prediction_settings(config::AbstractDict) -> NamedTuple

The checked config: `state_source` (`:full_state`), `feed_information` (`:held`),
`cycles` (1), `inputs` (the `[inputs]` table: `batch` and, optionally, `runs_root`, paths
relative to the repository or absolute; without `runs_root` the source runs are found in
the results root in use, plan Sec. 2.15) and `numerics`, the controller model's `[controller.numerics]`
(read as closed_loop.jl reads it). Refuses an unknown or missing entry in every table and
any other value, with an `ArgumentError` naming the table, entry and value. Reads no
source run.
"""
function prediction_settings(config::AbstractDict)
    TRAINING.check_known_entries(config, TOP_ENTRIES; table_name = "config")
    CO2CaptureAdsorptionModels.config_seed(config)
    state_source = get(config, "state_source", nothing)
    state_source == "full_state" || throw(
        ArgumentError(
            "state_source must be \"full_state\" (the no_correction pass is not implemented), got $(repr(state_source))",
        ),
    )
    feed_information = get(config, "feed_information", nothing)
    feed_information == "held" || throw(
        ArgumentError(
            "feed_information must be \"held\", the feed of the segment that ended at tau (no forecast is defined), " *
                "got $(repr(feed_information))",
        ),
    )
    cycles = get(config, "cycles", nothing)
    (cycles isa Integer && !(cycles isa Bool) && cycles == 1) ||
        throw(ArgumentError("cycles must be 1 (one-cycle predictions), got $(repr(cycles))"))
    inputs = TRAINING.config_table(config, "inputs")
    TRAINING.check_known_entries(inputs, (INPUT_ENTRIES..., OPTIONAL_INPUT_ENTRIES...); table_name = "inputs")
    missing_inputs = [name for name in INPUT_ENTRIES if !haskey(inputs, name)]
    isempty(missing_inputs) || throw(ArgumentError("[inputs] lacks the entries $(join(missing_inputs, ", "))"))
    for name in (INPUT_ENTRIES..., OPTIONAL_INPUT_ENTRIES...)
        haskey(inputs, name) || continue
        value = inputs[name]
        (value isa AbstractString && !isempty(value)) ||
            throw(ArgumentError("[inputs] $name must be a path, got $(repr(value))"))
    end
    controller = TRAINING.exact_table(config, "controller", CONTROLLER_ENTRIES)
    numerics = CLOSED_LOOP.controller_numerics(controller)
    TRAINING.exact_table(config, "execution", TRAINING.EXECUTION_ENTRIES)
    TRAINING.execution_settings(config)
    return (; state_source = :full_state, feed_information = :held, cycles = 1, inputs, numerics)
end

"""
    repository_path(path::AbstractString, repository::AbstractString) -> String

`path` if absolute, otherwise relative to `repository`.
"""
repository_path(path::AbstractString, repository::AbstractString) = isabspath(path) ? String(path) : joinpath(repository, path)

"""
    prediction_sources(settings::NamedTuple, repository::AbstractString; root::AbstractString = results_root()) -> Vector{NamedTuple}

The source runs named by the `[[members]]` of the batch file `[inputs] batch`, in its
order, each found in `[inputs] runs_root`, or in the results root `root` when the config
has no `runs_root` (plan Sec. 2.15), by the last component of its `run_directory`
(a trailing separator ignored): per run its `run_id` (that component), `directory`, `provenance`, the plant's `ncells`, the decision
`bounds` and `p_controller`, the case's parameters with the run's operating departures
only. A run whose config has a column departure is refused: the restriction maps the
plant state with the controller's column (closed_loop.jl `check_estimator_departures`).
`ArgumentError` naming the member for a `run_directory` whose last component is not a
directory name (empty, `.`, `..` or the root), a missing directory, a run without `end_time` in
its provenance, a member `label` other than the run's `run_label`, a run listed twice,
and the errors of the training script's config checks on the run's config.
"""
function prediction_sources(settings::NamedTuple, repository::AbstractString; root::AbstractString = results_root())
    path = (name::AbstractString) -> repository_path(settings.inputs[name], repository)
    runs_root = haskey(settings.inputs, "runs_root") ? path("runs_root") : String(root)
    members = get(TOML.parsefile(path("batch")), "members", nothing)
    (members isa AbstractVector && !isempty(members)) ||
        throw(ArgumentError("[inputs] batch $(path("batch")) has no [[members]]"))
    sources = NamedTuple[]
    for member in members
        named = get(member, "run_directory", nothing)
        named isa AbstractString || throw(ArgumentError("a member of [inputs] batch has no run_directory: $(repr(member))"))
        # splitpath drops a trailing separator, which basename would turn into "".
        parts = splitpath(normpath(named))
        run_id = isempty(parts) ? "" : last(parts)
        CO2CaptureAdsorptionModels.is_plain_file_name(run_id) ||
            throw(ArgumentError("batch member run_directory = $(repr(named)) names no run directory"))
        directory = joinpath(runs_root, run_id)
        isdir(directory) || throw(ArgumentError("batch member $run_id: no run directory $directory"))
        any(s -> s.run_id == run_id, sources) && throw(ArgumentError("batch member $run_id is listed twice"))
        provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
        haskey(provenance, "end_time") ||
            throw(ArgumentError("source run $run_id did not finish: provenance.toml has no end_time"))
        if haskey(member, "label")
            label = get(provenance, "run_label", nothing)
            label == member["label"] ||
                throw(ArgumentError("source run $run_id: run_label $(repr(label)), the batch says $(repr(member["label"]))"))
        end
        config = TOML.parsefile(joinpath(directory, "config.toml"))
        training = TRAINING.mpc_training_settings(config)
        departures = TRAINING.config_departures(config)
        CLOSED_LOOP.check_estimator_departures(:full_state, departures)
        operating_only = filter(change -> first(first(change)) === :operating, departures)
        p_controller, _ = apply_departures(TRAINING.case_parameters(config), operating_only)
        push!(sources, (; run_id, directory, provenance, ncells = training.ncells, bounds = training.bounds, p_controller))
    end
    return sources
end

"""
    prediction_model(source::NamedTuple, numerics::NamedTuple) -> CycleModel

A new controller model for the source run `source`: its `p_controller` on `numerics`
(cells, step settings in s, nonlinear tolerance, simulator mode), with its decision bounds.
"""
function prediction_model(source::NamedTuple, numerics::NamedTuple)
    (; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator) = numerics
    return cycle_model(source.p_controller; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator, source.bounds)
end

"""
    point_ledger(row::AbstractDict) -> Ledger{Float64}

The ledger of the cycle up to a recorded point, from the `LEDGER_COLUMNS` of its
points.csv row (mol, J, s), which the training script writes with `string`, so that the
values are read back bit for bit.
"""
function point_ledger(row::AbstractDict)
    values = [parse(Float64, row[name]) for name in TRAINING.LEDGER_COLUMNS]
    steps = length(CYCLE_STEPS)
    moles = 2 * length(PLANT_DEVICES) * steps
    # LEDGER_COLUMNS nest component inside device inside step: column-major order of n.
    n = reshape(values[1:moles], 2, length(PLANT_DEVICES), steps)
    return Ledger(n, values[(moles + 1):(moles + steps)], values[(moles + steps + 1):end])
end

"""
    keyed_rows(rows::AbstractVector{<:AbstractDict}, file::AbstractString, run_id::AbstractString) -> Dict{Tuple{String, String}, Dict{String, String}}

The rows of `file` of a source run by (cycle, point) as text; `ArgumentError` naming the
run and the file if a key is listed twice.
"""
function keyed_rows(rows::AbstractVector{<:AbstractDict}, file::AbstractString, run_id::AbstractString)
    keyed = Dict{Tuple{String, String}, Dict{String, String}}()
    for row in rows
        key = (row["cycle"], row["point"])
        haskey(keyed, key) && throw(ArgumentError("source run $run_id: $file lists cycle $(key[1]), point $(key[2]) twice"))
        keyed[key] = row
    end
    return keyed
end

"""
    source_predictions(run::CO2CaptureAdsorptionModels.Run, source::NamedTuple, settings::NamedTuple) -> Int

Append to `predictions.csv` and `timing.csv` the predictions of one source run and return
their number. The samples are the rows of its points.csv with `admissible = true` and
`warmup = false`, in file order. For each, on a new controller model of the run
(`prediction_model`): the saved state at the point (`states_index.csv`, `read_state` with
the plant's cells) restricted onto the controller grid (`restrict_state`); the position
(cycle, step, elapsed time in s) and the head ledger (`point_ledger`) of the points.csv
row; the cycle's committed decision (`t_ads_committed_s`, s; `P_I_committed_Pa`, Pa;
cycles.csv); and the feed held at τ, the points.csv `y_feed` and `v_feed_m_s` of the
segment that ended there, as a constant `FeedInput`; then `predict_cycle` for
`settings.cycles` cycle. A restricted state outside Mocca's bounds and every error of
`predict_cycle` end the run with that error, its finished rows kept. Plan Sec. 2.11.
"""
function source_predictions(run::CO2CaptureAdsorptionModels.Run, source::NamedTuple, settings::NamedTuple)
    (; run_id, directory) = source
    file = (name::AbstractString) -> joinpath(directory, name)
    points = TRAINING.csv_rows(file("points.csv"))
    states = keyed_rows(TRAINING.csv_rows(file("states_index.csv")), "states_index.csv", run_id)
    cycles = Dict(row["cycle"] => row for row in TRAINING.csv_rows(file("cycles.csv")))
    model = prediction_model(source, settings.numerics)
    count = 0
    for point in points
        (point["admissible"] == "true" && point["warmup"] == "false") || continue
        key = (point["cycle"], point["point"])
        haskey(states, key) || throw(ArgumentError("source run $run_id: no saved state for cycle $(key[1]), point $(key[2])"))
        haskey(cycles, key[1]) || throw(ArgumentError("source run $run_id: cycle $(key[1]) of points.csv is not in cycles.csv"))
        saved, cycle = states[key], cycles[key[1]]
        state = restrict_state(model, read_state(file(saved["file"]), parse(Int, saved["record"]), source.ncells))
        position = CyclePosition(parse(Int, point["cycle"]), Symbol(point["step"]), parse(Float64, point["elapsed_s"]))
        decision = CycleDecision(parse(Float64, cycle["t_ads_committed_s"]), parse(Float64, cycle["P_I_committed_Pa"]))
        feed = FeedInput(parse(Float64, point["y_feed"]), parse(Float64, point["v_feed_m_s"]))
        timed = @timed predict_cycle(model, state, position, point_ledger(point), decision, feed; cycles = settings.cycles)
        predicted = timed.value.cycle
        outcome = predicted.outcome
        append_output(
            run, "predictions.csv", TRAINING.csv_line(
                Any[
                    run_id, point["cycle"], point["point"], point["label"], settings.state_source,
                    settings.feed_information, point["tau_s"], point["step"], point["elapsed_s"], position.elapsed,
                    decision.t_ads, decision.P_I, feed.y_feed, feed.v_feed, outcome.Pu, outcome.Re, outcome.beta,
                ],
            ),
        )
        append_output(
            run, "timing.csv", TRAINING.csv_line(
                Any[
                    run_id, point["cycle"], point["point"], timed.time, timed.compile_time, timed.recompile_time,
                    timed.gctime, timed.bytes, length(predicted.segments), sum(s -> length(s.dt), predicted.segments),
                    Int(Sys.maxrss()),
                ],
            ),
        )
        count += 1
    end
    return count
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Run the predictions of the config at `config_path` in a new run directory and return it.
Before the run directory is made: the config is checked (`prediction_settings`), the
threads set (`apply_execution`) and every source run read and checked
(`prediction_sources`; in `[inputs] runs_root`, or in `root` when it is omitted), so that an input error leaves no run directory. Then
`sources.toml` (per source run its `run_id`, `directory`, `commit`, `dirty` and
`end_time`), `load_timing.toml`, and per source run in batch order its predictions
(`source_predictions`). If a prediction fails, the error is rethrown without
`finish_run`: the finished rows remain, and the missing `end_time` in `provenance.toml`
marks the run incomplete.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = prediction_settings(config)
    TRAINING.apply_execution(config)
    sources = prediction_sources(settings, repository; root)
    built = time()

    run = start_run("mpc_predictions", config_path; root, repository, state_source = String(settings.state_source))
    TRAINING.write_load_timing(run, SCRIPT_START, LOADED, built)
    record = Dict{String, Any}(
        "runs" => [
            Dict{String, Any}(
                "run_id" => s.run_id, "directory" => s.directory, "commit" => s.provenance["commit"],
                "dirty" => s.provenance["dirty"], "end_time" => s.provenance["end_time"],
            ) for s in sources
        ],
    )
    write_output(run, "sources.toml", sprint(io -> TOML.print(io, record)))
    create_output(run, "predictions.csv", TRAINING.csv_header(PREDICTIONS_HEADER))
    create_output(run, "timing.csv", TRAINING.csv_header(PREDICTIONS_TIMING_HEADER))
    for source in sources
        source_predictions(run, source, settings)
    end
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/mpc_predictions.jl <config.toml>")
    main(only(ARGS))
end
