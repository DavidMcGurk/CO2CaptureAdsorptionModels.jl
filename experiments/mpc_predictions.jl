# Controller-model predictions of the MPC study (plan docs/plans/mpc-interface-and-training-data.md,
# Sec. 2.11 line 248, W19): for every admissible, non-warm-up recording point of the named
# training runs (experiments/mpc_training.jl), the controller model's one-cycle prediction of
# the cycle's outcome from a state at that point, with the cycle's committed decision from
# cycles.csv and the feed information available at tau, `feed_information = "held"`: the
# feed of the segment that ended at tau (points.csv), never the realised later feed. Pass
# `state_source = "full_state"`: the saved plant state restricted onto the controller grid
# (W16, full state knowledge; D024), with the position and the ledger of the cycle so far
# from points.csv. Pass `state_source = "no_correction"` (plan Sec. 4, W19 no-correction
# pass rows, 2026-12-30): the controller model's own state and ledger, the model run open
# loop with no correction from the plant from its own initial state through every cycle of
# the run, warm-up included, under the run's decisions and feed holds (`open_loop_replay`). The controller model is the source run's case with its operating
# departures only (its mismatch is the plant's alone) on [controller.numerics]. Reads the
# source runs, never writes to them. The source runs are found in [inputs] runs_root, or,
# when it is omitted (plan Sec. 2.15), in the results root in use (RESULTS_ROOT, else results/).
#
#     julia --project experiments/mpc_predictions.jl experiments/configs/mpc_predictions_smoke.toml
#
# Outputs: predictions.csv (one row per sample, PREDICTIONS_HEADER; the format
# src/gp/inputs.jl read_physics reads), timing.csv (one row per prediction), sources.toml
# (the source runs read) and load_timing.toml; under no_correction from a Newton-route
# source run, its controller model's steady-state files (`open_loop_outputs`).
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
# point_ledger, keyed_rows and the loading of a saved point (state, position, held feed).
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "saved_points.jl"))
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
v_feed, m s⁻¹); the predicted purity, recovery and beta (1, `cycle_outcome`); and
`BED_STATE_COLUMNS` of the state the prediction starts from.
"""
const PREDICTIONS_HEADER = [
    "run_id", "cycle", "point", "label", "state_source", "feed_information", "tau_s", "step", "elapsed_s",
    "elapsed_controller_s", "t_ads_s", "P_I_Pa", "y_feed_used", "v_feed_used_m_s", "Pu", "Re", "beta",
    "N_bed_CO2_gas_mol", "N_bed_CO2_adsorbed_mol", "T_mean_K", "T_w_mean_K",
]

"""
    BED_STATE_COLUMNS -> Vector{String}

The bed-state columns of `predictions.csv`, as the training recorder writes them in
points.csv (`bed_state`): the bed's CO2 in the gas and adsorbed (mol) and the mean bed
and wall temperatures (K).
"""
const BED_STATE_COLUMNS = ["N_bed_CO2_gas_mol", "N_bed_CO2_adsorbed_mol", "T_mean_K", "T_w_mean_K"]

"""
    STATE_SOURCES -> Tuple

The passes: `full_state`, the saved plant state mapped onto the controller grid, and
`no_correction`, the controller model's own open-loop state.
"""
const STATE_SOURCES = ("full_state", "no_correction")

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

The checked config: `state_source` (`:full_state` or `:no_correction`), `feed_information` (`:held`),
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
    state_source in STATE_SOURCES || throw(
        ArgumentError("state_source must be \"full_state\" or \"no_correction\", got $(repr(state_source))"),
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
    return (; state_source = Symbol(state_source), feed_information = :held, cycles = 1, inputs, numerics)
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
only; and `replay`, the inputs of the open-loop replay under `no_correction`
(`replay_inputs`), `nothing` under `full_state` or for `settings` without `state_source`. A run whose config has a column
departure is refused: the restriction maps the plant state with the controller's column
(closed_loop.jl `check_estimator_departures`).
`ArgumentError` naming the member for a `run_directory` whose last component is not a
directory name (empty, `.`, `..` or the root), a missing directory, a run without `end_time` in
its provenance, a member `label` other than the run's `run_label`, a run listed twice,
the errors of the training script's config checks on the run's config, and under
`no_correction` those of `replay_inputs`.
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
        # Settings without a pass (experiments/boundary_effect.jl) read as full_state.
        replay = get(settings, :state_source, :full_state) === :no_correction ?
            replay_inputs(config, training, directory, run_id, p_controller.operating) : nothing
        push!(sources, (; run_id, directory, provenance, ncells = training.ncells, bounds = training.bounds, p_controller, replay))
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
    replay_decision(cycle::AbstractDict) -> CycleDecision{Float64}

The decision the open-loop replay runs a cycle under, from its cycles.csv row: the
realised adsorption time (`t_ads_realised_s`, s) and the committed intermediate pressure
(`P_I_committed_Pa`, Pa).
"""
replay_decision(cycle::AbstractDict) =
    CycleDecision(parse(Float64, cycle["t_ads_realised_s"]), parse(Float64, cycle["P_I_committed_Pa"]))

"""
    step_starts(cycle::AbstractDict) -> Vector{Tuple{Symbol, Float64, Float64}}

Per step of `CYCLE_STEPS`, from a cycles.csv row: `(step, t_step, D)`, the run time of
the step's start (s), summed from `t_run_start_s` as the driver sums it, and its realised
duration `t_<step>_realised_s` (s).
"""
function step_starts(cycle::AbstractDict)
    t = parse(Float64, cycle["t_run_start_s"])
    starts = Tuple{Symbol, Float64, Float64}[]
    for step in CYCLE_STEPS
        D = parse(Float64, cycle["t_$(step)_realised_s"])
        push!(starts, (step, t, D))
        t = t + D
    end
    return starts
end

"""
    step_at(cycle::AbstractDict, t_run::Real) -> Symbol

The step of the cycles.csv row `cycle` in which the run time `t_run` (s) falls (`step_starts`).
"""
function step_at(cycle::AbstractDict, t_run::Real)
    starts = step_starts(cycle)
    k = findlast(s -> s[2] <= t_run, starts)
    return k === nothing ? first(CYCLE_STEPS) : starts[k][1]
end

"""
    replay_inputs(config::AbstractDict, training::NamedTuple, directory::AbstractString, run_id::AbstractString, operating::OperatingParameters) -> NamedTuple

The inputs of the open-loop replay of the source run `run_id` in `directory`, with its
config `config` and training settings `training` (`mpc_training_settings`): `initial`
(the route, `:newton` or `:initial_bed`), `css` (the `[css]` settings, `nothing` without),
`min_gap` (s, `[timing]`), `trajectory`, the run's feed trajectory regenerated from its
config as the training script draws it (`training_streams`, `training_feed`), and
`tables` (`saved_run_tables`). `ArgumentError` for the route `state`, and, naming the
cycle and step, for a cycle whose decision was fixed after its start
(`decision_fixed_t_run_s` other than `t_run_start_s`), a realised step duration other
than `step_duration` of `operating` under `replay_decision`, and a feed.csv that lacks a
hold of the trajectory starting in the cycle, lists one the trajectory does not have, or
differs from it in a value (each written with `string`, so compared as text).
"""
function replay_inputs(
        config::AbstractDict, training::NamedTuple, directory::AbstractString, run_id::AbstractString,
        operating::OperatingParameters,
    )
    training.initial in (:newton, :initial_bed) || throw(
        ArgumentError(
            "source run $run_id: [initial] route $(repr(String(training.initial))); the no_correction pass starts the " *
                "controller model from its own initial state, under the route \"newton\" or \"initial_bed\" only",
        ),
    )
    trajectory = TRAINING.training_feed(training, TRAINING.training_streams(config).feed)
    tables = saved_run_tables(directory, run_id)
    feed = TRAINING.csv_rows(joinpath(directory, "feed.csv"))
    for k in sort!(collect(keys(tables.cycles)); by = c -> parse(Int, c))
        cycle = tables.cycles[k]
        cycle["decision_fixed_t_run_s"] == cycle["t_run_start_s"] || throw(
            ArgumentError(
                "source run $run_id, cycle $k, step press: the decision was fixed at t_run = $(cycle["decision_fixed_t_run_s"]) s, " *
                    "after the cycle's start at $(cycle["t_run_start_s"]) s; the replay runs each cycle under one decision",
            ),
        )
        decision = replay_decision(cycle)
        for (step, _, D) in step_starts(cycle)
            expected = step_duration(operating, step, decision)
            D == expected || throw(
                ArgumentError(
                    "source run $run_id, cycle $k, step $step: the realised duration $(CO2CaptureAdsorptionModels.with_unit(D, "s")) is not the " *
                        "model's $(CO2CaptureAdsorptionModels.with_unit(expected, "s")) under the cycle's decision",
                ),
            )
        end
        t_start, t_end = parse(Float64, cycle["t_run_start_s"]), parse(Float64, cycle["t_run_end_s"])
        listed = filter(row -> row["cycle"] == k, feed)
        holds = [h for h in eachindex(trajectory.t) if t_start <= trajectory.t[h] < t_end]
        for h in holds
            t = string(trajectory.t[h])
            found = filter(row -> row["t_run_s"] == t, listed)
            isempty(found) && throw(
                ArgumentError(
                    "source run $run_id, cycle $k, step $(step_at(cycle, trajectory.t[h])): feed.csv lacks the hold of the " *
                        "run's feed trajectory at t_run = $t s",
                ),
            )
            row = only(found)
            values = (string(trajectory.y_feed[h]), string(trajectory.flow_factor[h]), string(trajectory.flow_factor[h] * trajectory.v_0))
            (row["y_feed"], row["flow_factor"], row["v_feed_m_s"]) == values || throw(
                ArgumentError(
                    "source run $run_id, cycle $k, step $(step_at(cycle, trajectory.t[h])): the hold at t_run = $t s of " *
                        "feed.csv, (y_feed, flow_factor, v_feed_m_s) = $((row["y_feed"], row["flow_factor"], row["v_feed_m_s"])), " *
                        "differs from the run's feed trajectory, $values",
                ),
            )
        end
        for row in listed
            any(h -> string(trajectory.t[h]) == row["t_run_s"], holds) || throw(
                ArgumentError(
                    "source run $run_id, cycle $k, step $(step_at(cycle, parse(Float64, row["t_run_s"]))): feed.csv lists a " *
                        "hold at t_run = $(row["t_run_s"]) s that the run's feed trajectory does not have in the cycle",
                ),
            )
        end
    end
    return (; initial = training.initial, training.css, min_gap = training.timing.min_gap, trajectory, tables)
end

"""
    cycle_pieces(model::CycleModel, trajectory::FeedTrajectory, cycle::AbstractDict, min_gap::Real) -> Vector{InputPiece{Float64}}

The input pieces of the cycle of the cycles.csv row `cycle`, in order, under
`replay_decision`: each step (`step_starts`) cut, as the plant's driver cuts it
(`run_segments!`), at the grid points (`snap_to_grid` on the model's numerics) of the hold
starts of `trajectory` from its start up to its end, after rule 5 against the step's ends
(`segment_ends` with `min_gap`, s), each piece under `applied_feed`. Plan Sec. 2.4 rule 5; D012.
"""
function cycle_pieces(model::CycleModel, trajectory::FeedTrajectory, cycle::AbstractDict, min_gap::Real)
    decision = replay_decision(cycle)
    pieces = InputPiece{Float64}[]
    for (step, t_step, D) in step_starts(cycle)
        t_limit = t_step + D
        soft = Tuple{Float64, Float64}[]
        for h in trajectory.t
            t_step <= h < t_limit || continue
            g = Float64(CO2CaptureAdsorptionModels.snap_to_grid(h - t_step, model.numerics))
            push!(soft, (g, t_step + g))
        end
        t_from = 0.0
        for (t_end, _) in CO2CaptureAdsorptionModels.segment_ends(0.0, D, t_limit, soft, min_gap)
            feed = CO2CaptureAdsorptionModels.applied_feed(trajectory, t_step, t_limit, t_end, model.numerics)
            push!(pieces, InputPiece(step, t_from, t_end, decision, feed))
            t_from = t_end
        end
    end
    return pieces
end

"""
    open_loop_outputs(run_id::AbstractString) -> NamedTuple

The files of the controller model's Newton route for the source run `run_id`, as
`newton_route` takes them: `open_loop_css_<run ID>.csv` and the others prefixed
`open_loop_css_`, suffixed with the run ID, so that several source runs do not collide.
"""
open_loop_outputs(run_id::AbstractString) = (
    performance = "open_loop_css_performance_$run_id.csv", profiles = "open_loop_css_step_end_profiles_$run_id.csv",
    css = "open_loop_css_$run_id.csv", timing = "open_loop_css_timing_$run_id.csv",
    bed_end_flows = "open_loop_css_bed_end_flows_$run_id.csv",
)

"""
    open_loop_start(run::CO2CaptureAdsorptionModels.Run, source::NamedTuple, model::CycleModel, numerics::NamedTuple) -> PlantState

The controller model's own initial state for the source run `source` (with `replay`):
route `newton`, the Newton steady state of a process of the controller's cells and step
settings (`numerics`) with the source run's `[css]` settings, as closed_loop.jl
`controller_start` computes the open-loop estimator's start, its files under
`open_loop_outputs`; route `initial_bed`, Mocca's initial state of `model`, as the plant's.
Closed-loop plan question 4 (a).
"""
function open_loop_start(run::CO2CaptureAdsorptionModels.Run, source::NamedTuple, model::CycleModel, numerics::NamedTuple)
    source.replay.initial === :initial_bed && return initial_plant_state(model)
    (; ncells, max_dt, first_dt) = numerics
    css = source.replay.css
    process = cycle_process(source.p_controller; ncells, max_dt, first_dt, css.keep_step_pattern)
    route = TRAINING.newton_route(
        run, process, source.p_controller, (; ncells, css.nonlinear_tolerance, css.css); outputs = open_loop_outputs(source.run_id),
    )
    return get_state(model, route.result.state0)
end

"""
    open_loop_replay(visit::Function, model::CycleModel, start::PlantState, source::NamedTuple; segment_hook::Any = nothing) -> Int

Run `model` open loop, with no correction, from `start` at the start of cycle 1 through
the cycles of the source run `source` (with `replay`) up to the last that holds a sample
(admissible, not warm-up; earlier cycles, warm-up ones included, are run in full), each
under its `cycle_pieces`, stopping exactly at each sample's step and step-local time
(`input_segments` stops, off the controller grid included, the step ramp restarted after
such a stop, D012), one segment at a time (`advance_segments`, `segment_hook` called with
each record). At each sample, in points.csv order, calls `visit(point, controller)` with
its points.csv row and the `ControllerState` there: the state, the position and the
ledger of the cycle so far, folded from the cycle's segments (`fold_head`, from zero at
the cycle's start). Returns the number of samples visited. `ArgumentError` naming the
run, cycle and point if a sample is not reached; the errors of `advance_segments`.
Closed-loop plan Sec. 2.2 (`NoCorrection`); plan Sec. 4, W19 no-correction pass rows.
"""
function open_loop_replay(visit::Function, model::CycleModel, start::PlantState, source::NamedTuple; segment_hook::Any = nothing)
    (; tables, trajectory, min_gap) = source.replay
    samples = filter(p -> p["admissible"] == "true" && p["warmup"] == "false", tables.points)
    isempty(samples) && return 0
    last_cycle = maximum(p -> parse(Int, p["cycle"]), samples)
    controller = initial_estimator_state(NoCorrection(model), start, CyclePosition(1, :press, 0.0))
    (; state, position) = controller
    zero_head = controller.head
    count = 0
    for k in 1:last_cycle
        haskey(tables.cycles, string(k)) ||
            throw(ArgumentError("source run $(source.run_id): cycle $k is not in cycles.csv"))
        pending = filter(p -> p["cycle"] == string(k), samples)
        stops = [(Symbol(p["step"]), parse(Float64, p["elapsed_s"])) for p in pending]
        pieces = cycle_pieces(model, trajectory, tables.cycles[string(k)], min_gap)
        segments = CO2CaptureAdsorptionModels.input_segments(model, position, pieces, stops)
        head = zero_head
        reached = function ()
            while !isempty(pending) && position.cycle == k && Symbol(first(pending)["step"]) === position.step &&
                    parse(Float64, first(pending)["elapsed_s"]) == position.elapsed
                visit(popfirst!(pending), ControllerState(state, position, head))
                count += 1
            end
            return nothing
        end
        reached()
        for segment in segments
            state, position, records = CO2CaptureAdsorptionModels.advance_segments(model, state, position, [segment]; segment_hook)
            head = CO2CaptureAdsorptionModels.fold_head(model, head, records)
            position.cycle == k && reached()
        end
        isempty(pending) || throw(
            ArgumentError(
                "source run $(source.run_id): the open-loop replay did not reach cycle $k, point $(first(pending)["point"]) " *
                    "(step $(first(pending)["step"]), $(first(pending)["elapsed_s"]) s)",
            ),
        )
    end
    return count
end

"""
    bed_state(model::CycleModel, state::PlantState) -> NTuple{4, Real}

`BED_STATE_COLUMNS` of `state` on `model`, as the training recorder computes them
(src/plant/driver.jl `record_point!`): the CO2 in the gas and adsorbed (mol,
`bed_inventory`) and the mean bed and wall temperatures (K, `mean_temperatures`).
"""
function bed_state(model::CycleModel, state::PlantState)
    (; gas, adsorbed) = bed_inventory(model, state)
    temperatures = mean_temperatures(state.bed)
    return (gas[1], adsorbed[1], temperatures.bed, temperatures.wall)
end

"""
    write_prediction(run::CO2CaptureAdsorptionModels.Run, model::CycleModel, source::NamedTuple, settings::NamedTuple, point::AbstractDict, controller::ControllerState, feed::FeedInput) -> Nothing

Predict one sample and append its rows: `predict_cycle` of `model` from the controller
state `controller` (state, position, ledger of the cycle so far) under the cycle's
committed decision (`t_ads_committed_s`, s; `P_I_committed_Pa`, Pa; cycles.csv) and the
held `feed`, for `settings.cycles` cycle; its row of `predictions.csv` (with `bed_state`
of the starting state) and of `timing.csv`.
"""
function write_prediction(
        run::CO2CaptureAdsorptionModels.Run, model::CycleModel, source::NamedTuple, settings::NamedTuple, point::AbstractDict,
        controller::ControllerState, feed::FeedInput,
    )
    (; state, position, head) = controller
    cycle = source.cycles[point["cycle"]]
    decision = CycleDecision(parse(Float64, cycle["t_ads_committed_s"]), parse(Float64, cycle["P_I_committed_Pa"]))
    timed = @timed predict_cycle(model, state, position, head, decision, feed; cycles = settings.cycles)
    predicted = timed.value.cycle
    outcome = predicted.outcome
    append_output(
        run, "predictions.csv", TRAINING.csv_line(
            Any[
                source.run_id, point["cycle"], point["point"], point["label"], settings.state_source,
                settings.feed_information, point["tau_s"], point["step"], point["elapsed_s"], position.elapsed,
                decision.t_ads, decision.P_I, feed.y_feed, feed.v_feed, outcome.Pu, outcome.Re, outcome.beta,
                bed_state(model, state)...,
            ],
        ),
    )
    append_output(
        run, "timing.csv", TRAINING.csv_line(
            Any[
                source.run_id, point["cycle"], point["point"], timed.time, timed.compile_time, timed.recompile_time,
                timed.gctime, timed.bytes, length(predicted.segments), sum(s -> length(s.dt), predicted.segments),
                Int(Sys.maxrss()),
            ],
        ),
    )
    return nothing
end

"""
    source_predictions(run::CO2CaptureAdsorptionModels.Run, source::NamedTuple, settings::NamedTuple) -> Int

Append to `predictions.csv` and `timing.csv` the predictions of one source run and return
their number. The samples are the rows of its points.csv with `admissible = true` and
`warmup = false`, in file order, each predicted on a new controller model of the run
(`prediction_model`) by `write_prediction`, with the feed held at τ (the row's `y_feed`,
`v_feed_m_s`). Under `full_state`, from the saved state restricted onto the controller
grid, the position and the head ledger of `saved_point` (experiments/common/saved_points.jl);
under `no_correction`, from the controller model's own state, position and ledger at the
sample (`open_loop_replay` from `open_loop_start`). A state outside Mocca's bounds and
every error of the replay and of `predict_cycle` end the run with that error, its finished
rows kept. Plan Sec. 2.11; Sec. 4, W19 no-correction pass rows.
"""
function source_predictions(run::CO2CaptureAdsorptionModels.Run, source::NamedTuple, settings::NamedTuple)
    (; run_id, directory) = source
    tables = source.replay === nothing ? saved_run_tables(directory, run_id) : source.replay.tables
    model = prediction_model(source, settings.numerics)
    held = (point::AbstractDict) -> FeedInput(parse(Float64, point["y_feed"]), parse(Float64, point["v_feed_m_s"]))
    target = merge(source, (; cycles = tables.cycles))
    if settings.state_source === :no_correction
        start = open_loop_start(run, source, model, settings.numerics)
        return open_loop_replay(model, start, source) do point, controller
            write_prediction(run, model, target, settings, point, controller, held(point))
        end
    end
    count = 0
    for point in tables.points
        (point["admissible"] == "true" && point["warmup"] == "false") || continue
        (; state, position, ledger) = saved_point(model, directory, run_id, tables, point, source.ncells)
        write_prediction(run, model, target, settings, point, ControllerState(state, position, ledger), held(point))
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
