# Closed-loop run of the MPC study (docs/plans/mpc-closed-loop-harness.md, W27): one run is
# one config, one plant, one feed trajectory, one mismatch draw ([departures]), one rung and
# one estimator. The plant is the training generator's (W11): its tables are read by
# mpc_training_settings, loaded from that script as the omega and report scripts do (the
# readers are not moved; decision A of 2026-12-18). The rung is the fixed nominal plant
# (`NominalPolicy`), re-planning at the decision points of [timing], or one decision at its
# start, by the physics-only controller (W26) on the controller model of [controller]
# (the case's parameters with the run's operating departures, without its mismatch).
# The estimator is [estimator] kind: FullState (the plant state through the mapping, W16)
# or NoCorrection. Both start from the controller model's own steady state (question 4
# (a)), the Newton route with [controller.css], which FullState holds until its first
# call; the plant starts as [initial] says. Rows are appended per cycle, so a killed run
# keeps its finished cycles; the first `warmup_cycles` are flagged.
#
#     julia --project experiments/closed_loop.jl experiments/configs/closed_loop_smoke.toml
const SCRIPT_START = time()
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
const TRAINING = Module(:ClosedLoopTraining)
Base.include(TRAINING, joinpath(@__DIR__, "mpc_training.jl"))
using CO2CaptureAdsorptionModels
using TOML: TOML
const LOADED = time()

"""
    CLOSED_LOOP_TABLES -> Tuple

The tables a closed-loop config adds to those of an mpc_training config.
"""
const CLOSED_LOOP_TABLES = ("estimator", "controller", "rung")

"""
    CLOSED_LOOP_TOP_ENTRIES -> Tuple

The entries of a closed-loop config: those of an mpc_training config but `[excitation]`
(the decisions are the rung's) and `[layout]` (the interface's layout only), plus
`CLOSED_LOOP_TABLES`.
"""
const CLOSED_LOOP_TOP_ENTRIES = (filter(!in(("excitation", "layout")), collect(TRAINING.TOP_ENTRIES))..., CLOSED_LOOP_TABLES...)

"""
    CONTROLLER_ENTRIES, SEARCH_ENTRIES -> Tuple

The entries of `[controller]`: Pu_min (1), omega (1), the scales of the search variables
`t_ads_scale` (s) and `P_I_scale` (Pa), the worker count, and the tables `numerics` (the
controller model's, entries as an mpc_training `[numerics]`), `css` (its Newton route,
entries as an mpc_training `[css]`) and `search` (`SEARCH_ENTRIES`: NOMAD's budget, initial
frame and minimum mesh sizes in the scaled variables, poll directions, block size).
"""
const CONTROLLER_ENTRIES = ("Pu_min", "omega", "t_ads_scale", "P_I_scale", "workers", "numerics", "css", "search")
const SEARCH_ENTRIES = ("max_evaluations", "initial_frame_size", "min_mesh_size", "direction_type", "block_size")

"""
    ESTIMATOR_KINDS, RUNG_KINDS -> Tuple

The values of `[estimator] kind` and `[rung] kind`.
"""
const ESTIMATOR_KINDS = ("full_state", "no_correction")
const RUNG_KINDS = ("nominal", "replanning", "single")

"""
    CONTROLLER_NEWTON_OUTPUTS -> NamedTuple

The files of the controller model's Newton route, beside the plant's.
"""
const CONTROLLER_NEWTON_OUTPUTS = (
    performance = "controller_css_performance.csv", profiles = "controller_css_step_end_profiles.csv",
    css = "controller_css.csv", timing = "controller_css_timing.csv", bed_end_flows = "controller_css_bed_end_flows.csv",
)

"""
    check_state_access(estimator::Symbol, state_access::Bool) -> Bool

`state_access`, or an `ArgumentError` naming the estimator if the plant state is granted
to any estimator but `:full_state` (closed-loop plan Sec. 2.2; CL6). The harness derives
`state_access` from the estimator (decision B of 2026-12-18), so a config cannot set it.
"""
function check_state_access(estimator::Symbol, state_access::Bool)
    state_access && estimator !== :full_state &&
        throw(ArgumentError("state_access = true is granted only to the full_state estimator, got estimator $estimator"))
    return state_access
end

"""
    check_controller_positions(set::MeasurementSet, N::Integer) -> MeasurementSet

`set`, or an `ArgumentError` naming the position (m) and N for the first temperature
position outside the cell centres [(1/2) L/N, (N − 1/2) L/N] of the controller grid of
`N` cells over the set's length L (m): measurements are refused, not extrapolated, on
the coarser grid (plan Sec. 2.7, superseded note; derivation part 2, question 3 (a)).
"""
function check_controller_positions(set::MeasurementSet, N::Integer)
    L = set.L
    lower, upper = (1 - 1 / 2) * L / N, (N - 1 / 2) * L / N
    for z in set.T_positions
        lower <= z <= upper || throw(
            ArgumentError(
                "[measurements] T_positions: z = $z m lies outside the cell centres [$lower, $upper] m of the " *
                    "controller grid, N = $N; temperatures are not extrapolated",
            ),
        )
    end
    return set
end

"""
    controller_table(controller::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}) -> AbstractDict

The table `[controller.<name>]` holding exactly `entries`; an `ArgumentError` naming the
table and the unknown or missing entries otherwise.
"""
function controller_table(controller::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}})
    label = "controller.$name"
    table = get(controller, name, nothing)
    table isa AbstractDict || throw(ArgumentError("[$label] must be a table, got $(repr(table))"))
    TRAINING.check_known_entries(table, entries; table_name = label)
    missing_entries = [entry for entry in entries if !haskey(table, entry)]
    isempty(missing_entries) || throw(ArgumentError("[$label] lacks the entries $(join(missing_entries, ", "))"))
    return table
end

"""
    controller_numerics(table::AbstractDict) -> NamedTuple

`(; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator)` of `[controller.numerics]`,
read as mpc_training reads `[numerics]`; `ArgumentError` naming the entry and value.
"""
function controller_numerics(table::AbstractDict)
    numerics = controller_table(table, "numerics", TRAINING.NUMERICS_ENTRIES)
    name = "controller.numerics"
    ncells = TRAINING.positive_integer(numerics, "ncells"; table_name = name)
    max_dt = TRAINING.positive_real(numerics, "max_dt", "s"; table_name = name)
    first_dt = TRAINING.positive_real(numerics, "first_dt", "s"; table_name = name)
    min_dt = TRAINING.positive_real(numerics, "min_dt", "s"; table_name = name)
    nonlinear_tolerance = TRAINING.positive_real(numerics, "nonlinear_tolerance", ""; table_name = name)
    simulator = TRAINING.choice(numerics, "simulator", ("fresh", "reused"); table_name = name)
    CO2CaptureAdsorptionModels.check_whole_step_growth(max_dt, first_dt, min_dt)
    return (; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator)
end

"""
    check_estimator_departures(estimator::Symbol, departures::AbstractVector{<:Pair}) -> Nothing

An `ArgumentError` naming the first column departure if the estimator is `:full_state`:
`FullState` maps the plant state with the controller model's column on both grids, so a
plant whose column departs from it would be mapped with the wrong column (decision (b) on
FullState's column parameters, 2026-12-21). `departures` are as `config_departures`
returns them.
"""
function check_estimator_departures(estimator::Symbol, departures::AbstractVector{<:Pair})
    estimator === :full_state || return nothing
    for change in departures
        input = first(change)
        input[1] === :column &&
            throw(ArgumentError("[departures] $(join(input, ".")) is refused with the full_state estimator: it maps the plant state with the controller's column, which has no column departures"))
    end
    return nothing
end

"""
    closed_loop_settings(config::AbstractDict) -> NamedTuple

The settings of a closed-loop config: `training`, mpc_training_settings of its plant tables
(every table but `CLOSED_LOOP_TABLES`, with the nominal excitation), whose `[initial]` route
must be `newton` or `initial_bed`; `estimator` and `rung` (Symbols); `state_access`, derived
(`check_state_access`); `timing`, the rung's (`:nominal` none, `:replanning` the
[timing] of the training tables, checked by `check_closed_loop_timing`, `:single` one point
at tau = 0, the start of adsorption); `p_controller`, the case's parameters with the run's operating departures
only; `controller_numerics`; `controller_css` (as mpc_training's `css`); `controller`, the
`ControllerSettings` with a placeholder NOMAD seed (each decision's is `decision_seed`);
`workers`. `ArgumentError` naming the table, entry and value for every violation, before any
run directory is made, including a temperature position outside the controller grid's
cell centres (`check_controller_positions`).
"""
function closed_loop_settings(config::AbstractDict)
    TRAINING.check_known_entries(config, CLOSED_LOOP_TOP_ENTRIES; table_name = "config")
    training_config = Dict{String, Any}(name => value for (name, value) in config if !(name in CLOSED_LOOP_TABLES))
    training_config["excitation"] = Dict{String, Any}("policy" => "nominal")
    training = TRAINING.mpc_training_settings(training_config)
    training.initial in (:newton, :initial_bed) ||
        throw(ArgumentError("[initial] route must be \"newton\" or \"initial_bed\" in a closed-loop run, got \"$(training.initial)\""))

    estimator_table = TRAINING.exact_table(config, "estimator", ("kind",))
    estimator = TRAINING.choice(estimator_table, "kind", ESTIMATOR_KINDS; table_name = "estimator")
    state_access = check_state_access(estimator, estimator === :full_state)

    rung = TRAINING.choice(TRAINING.exact_table(config, "rung", ("kind",)), "kind", RUNG_KINDS; table_name = "rung")
    t = training.timing
    timing = if rung === :nominal
        no_decision_timing(; min_gap = t.min_gap)
    elseif rung === :replanning
        check_closed_loop_timing(t)
    else
        # The timing-variant rung decides once, at the start of adsorption (tau = 0; Sec. 2.4).
        single_decision_timing(; start = zero(t.start), t_solve = t.t_solve, min_gap = t.min_gap)
    end

    table = TRAINING.exact_table(config, "controller", CONTROLLER_ENTRIES)
    numerics = controller_numerics(table)
    check_controller_positions(training.measurements, numerics.ncells)
    css_table = controller_table(table, "css", TRAINING.CSS_ENTRIES)
    controller_css = (;
        nonlinear_tolerance = TRAINING.positive_real(css_table, "nonlinear_tolerance", ""; table_name = "controller.css"),
        keep_step_pattern = TRAINING.boolean_entry(css_table, "keep_step_pattern"; table_name = "controller.css"),
        css = TRAINING.newton_css_settings(css_table),
    )
    search = controller_table(table, "search", SEARCH_ENTRIES)
    nomad = NomadSettings(;
        max_evaluations = TRAINING.positive_integer(search, "max_evaluations"; table_name = "controller.search"),
        initial_frame_size = TRAINING.real_list(search, "initial_frame_size", ""; table_name = "controller.search", length = 2),
        min_mesh_size = TRAINING.real_list(search, "min_mesh_size", ""; table_name = "controller.search", length = 2),
        direction_type = String(search["direction_type"]), seed = 0,
        block_size = TRAINING.positive_integer(search, "block_size"; table_name = "controller.search"),
    )
    CO2CaptureAdsorptionModels.check_nomad_settings(nomad)
    departures = TRAINING.config_departures(config)
    check_estimator_departures(estimator, departures)
    operating_only = filter(change -> first(first(change)) === :operating, departures)
    p_controller, _ = apply_departures(TRAINING.case_parameters(config), operating_only)
    o = p_controller.operating
    controller = ControllerSettings(;
        Pu_min = TRAINING.finite_real(table, "Pu_min", ""; table_name = "controller"),
        omega = TRAINING.finite_real(table, "omega", ""; table_name = "controller"),
        t_ads_nominal = o.t_ads, P_I_nominal = o.P_I,
        t_ads_scale = TRAINING.positive_real(table, "t_ads_scale", "s"; table_name = "controller"),
        P_I_scale = TRAINING.positive_real(table, "P_I_scale", "Pa"; table_name = "controller"), nomad,
    )
    workers = TRAINING.positive_integer(table, "workers"; table_name = "controller")
    return (;
        training, estimator, rung, state_access, timing, p_controller, controller_numerics = numerics, controller_css,
        controller, workers,
    )
end

"""
    controller_model(settings::NamedTuple) -> CycleModel

A new controller model: `p_controller` on `controller_numerics`, with the plant's decision bounds.
"""
function controller_model(settings::NamedTuple)
    (; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator) = settings.controller_numerics
    return cycle_model(
        settings.p_controller; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator,
        bounds = settings.training.bounds,
    )
end

"""
    controller_start(run::CO2CaptureAdsorptionModels.Run, settings::NamedTuple, model::CycleModel) -> PlantState

Question 4 (a)'s start: the controller model's own cyclic steady state at the nominal
decision and the design feed, the Newton route with `[controller.css]` on a process built
from `p_controller` and `controller_numerics`; its files under `CONTROLLER_NEWTON_OUTPUTS`
(`main` also writes the state to `controller_start.bin`). No plant state is read. D010.
"""
function controller_start(run::CO2CaptureAdsorptionModels.Run, settings::NamedTuple, model::CycleModel)
    (; ncells, max_dt, first_dt) = settings.controller_numerics
    css = settings.controller_css
    process = cycle_process(settings.p_controller; ncells, max_dt, first_dt, css.keep_step_pattern)
    route = TRAINING.newton_route(
        run, process, settings.p_controller, (; ncells, css.nonlinear_tolerance, css.css); outputs = CONTROLLER_NEWTON_OUTPUTS,
    )
    return get_state(model, route.result.state0)
end

"""
    harness_cycle(settings::NamedTuple, model::CycleModel, state::PlantState, position::CyclePosition, policy::CyclePolicy, policy_state::Any; feed::FeedTrajectory, t_run::Real) -> Tuple

One cycle of `run_cycle` under the rung's `policy` and timing, with the training tables'
measurements and recording times and the derived state access.
"""
function harness_cycle(
        settings::NamedTuple, model::CycleModel, state::PlantState, position::CyclePosition, policy::CyclePolicy,
        policy_state::Any; feed::FeedTrajectory, t_run::Real,
    )
    t = settings.training
    return run_cycle(
        model, state, position, policy, policy_state; settings.timing, feed, t_run, t.measurements, t.recording,
        settings.state_access,
    )
end

"""
    check_cycle_causal(timing::DecisionTiming, record::CycleRecord) -> Nothing

`check_causal` of every decision point of `record` against the earlier ones of its cycle
(closed-loop plan Sec. 2.4, the check after each cycle).
"""
function check_cycle_causal(timing::DecisionTiming, record::CycleRecord)
    taus = [r.tau for r in record.plans]
    for k in eachindex(taus)
        check_causal(timing, taus[k], taus[1:(k - 1)])
    end
    return nothing
end

"""
    quoted(text::AbstractString) -> String

`text` as one CSV field: in double quotes, inner quotes doubled, line breaks as spaces.
"""
quoted(text::AbstractString) = "\"" * replace(replace(text, "\"" => "\"\""), r"[\r\n]+" => " ") * "\""

"""
    CYCLE_COLUMNS, DECISION_COLUMNS, CANDIDATE_COLUMNS, ESTIMATE_COLUMNS, DECISION_TIMING_COLUMNS, CYCLE_TIMING_COLUMNS -> Vector{String}

The columns of `cycles.csv`, `decisions.csv`, `candidates.csv`, `estimates.csv`,
`decision_timing.csv` and `timing.csv`; SI units in the names.
"""
const CYCLE_COLUMNS = [
    "cycle", "warmup", "t_run_start_s", "t_run_end_s", "t_ads_s", "P_I_Pa", "source", "upper_bound", "merged",
    TRAINING.LEDGER_COLUMNS..., "Pu", "Re", "beta", "Re_omega", "residual_CO2_mol", "residual_N2_mol", "bound_mol",
    "y_feed_mean", "y_feed_min", "y_feed_max", "v_feed_mean_m_s", "v_feed_min_m_s", "v_feed_max_m_s",
]
const DECISION_COLUMNS = [
    "cycle", "warmup", "point", "tau_s", "status", "reason", "plan_t_ads_s", "plan_P_I_Pa", "Pu", "Re", "beta", "Re_omega",
    "infeasible", "candidates", "failed", "nomad_status", "causal",
]
const CANDIDATE_COLUMNS = ["cycle", "point", "tau_s", "block", "t_ads_s", "P_I_Pa", "ok", "Pu", "Re", "beta", "Re_omega", "reason"]
const ESTIMATE_COLUMNS = [
    "cycle", "warmup", "call", "point", "tau_s", "estimate_gas_CO2_mol", "estimate_gas_N2_mol", "estimate_adsorbed_CO2_mol",
    "estimate_adsorbed_N2_mol", "plant_gas_CO2_mol", "plant_gas_N2_mol", "plant_adsorbed_CO2_mol", "plant_adsorbed_N2_mol",
    "E_bed_est_J", "E_bed_plant_J", "E_wall_est_J", "E_wall_plant_J", "P_c_gap_max_Pa",
]
const DECISION_TIMING_COLUMNS = ["cycle", "point", "estimate_s", "search_s", "threads"]
const CYCLE_TIMING_COLUMNS = ["cycle", "wall_s", "maxrss_bytes"]

"""
    inventory_values(inventory::NamedTuple) -> Vector

`[gas CO2, gas N2, adsorbed CO2, adsorbed N2]` of a `bed_inventory`, mol.
"""
inventory_values(inventory::NamedTuple) = Any[inventory.gas..., inventory.adsorbed...]

"""
    chosen_candidate(search::SearchResult) -> Union{Nothing, CandidateRow}

The candidate row of the search's decision, `nothing` if it chose none. NOMAD can
evaluate one decision more than once in a search (r7, 2026-12-19: the same decision in
blocks 1 and 3), so several successful rows may hold it; each is the same prediction, and
the first is returned. Error, naming the decision, if no successful row holds it or two
of them differ.
"""
function chosen_candidate(search::SearchResult)
    search.decision === nothing && return nothing
    (; t_ads, P_I) = search.decision
    matches = filter(r -> r.ok && (r.t_ads, r.P_I) == (t_ads, P_I), search.rows)
    isempty(matches) && error("no successful candidate row holds the chosen decision t_ads = $t_ads s, P_I = $P_I Pa")
    prediction = (r::CandidateRow) -> (r.Pu, r.Re, r.beta, r.Re_omega)
    all(r -> isequal(prediction(r), prediction(first(matches))), matches) || error(
        "the candidate rows of the chosen decision t_ads = $t_ads s, P_I = $P_I Pa differ: " *
            join(string.(prediction.(matches)), ", "),
    )
    return first(matches)
end

"""
    write_closed_loop_cycle(run::CO2CaptureAdsorptionModels.Run, settings::NamedTuple, model::CycleModel, estimator_model::Union{Nothing, CycleModel}, record::CycleRecord, searches::AbstractVector, controllers::AbstractVector, timings::AbstractVector, wall_s::Real, pending::AbstractVector) -> Nothing

Appends the rows of the cycle `record` to the run's tables: its cycle row; per decision
point its decision row (with the chosen candidate's prediction), candidates, timing and
estimate row; the cycle-end estimate row; its timing row; and the plant states at its
decision points and end to `pending`, written to `states_<n>.bin` and `states_index.csv`
every `states_cycles_per_file` cycles and at the last cycle (as the training generator). `searches`,
`timings` are the cycle's (one per decision point), `controllers` its controller states
(decision points, then the cycle end). An estimate row holds the bed inventory (mol) of
the estimate and of the plant state at the call, their bed and wall energies summed over
the cells (J; `bed_energy`, `wall_energy`) and, for `FullState`, whose estimate is
`restrict_state` of that plant state, `pressure_gap` (Pa; NaN for other estimators).
"""
function write_closed_loop_cycle(
        run::CO2CaptureAdsorptionModels.Run, settings::NamedTuple, model::CycleModel, estimator_model::Union{Nothing, CycleModel},
        record::CycleRecord, searches::AbstractVector, controllers::AbstractVector, timings::AbstractVector, wall_s::Real,
        pending::AbstractVector,
    )
    t, csv_line = settings.training, TRAINING.csv_line
    k, omega = record.cycle, settings.controller.omega
    warmup = k <= t.warmup_cycles
    outcome = cycle_outcome(record.ledger, model.p)
    append_output(
        run, "cycles.csv",
        csv_line(
            Any[
                k, warmup, record.t_run, record.t_run_end, record.decision.t_ads, record.decision.P_I, record.source,
                record.upper_bound, record.merged, TRAINING.ledger_values(record.ledger)..., outcome.Pu, outcome.Re,
                outcome.beta, outcome.Re + omega * outcome.beta, record.residual..., record.bound,
                TRAINING.feed_statistics(record.segments)...,
            ],
        ),
    )
    decisions = filter(q -> q.label === :decision, record.points)
    for (j, plan_record) in enumerate(record.plans)
        search = j <= length(searches) ? searches[j] : nothing
        chosen = search === nothing ? nothing : chosen_candidate(search)
        plan = plan_record.plan
        append_output(
            run, "decisions.csv",
            csv_line(
                Any[
                    k, warmup, j, plan_record.tau, plan_record.status, quoted(plan_record.reason),
                    plan === nothing ? "" : plan.t_ads, plan === nothing ? "" : plan.P_I,
                    chosen === nothing ? "" : chosen.Pu, chosen === nothing ? "" : chosen.Re,
                    chosen === nothing ? "" : chosen.beta, chosen === nothing ? "" : chosen.Re_omega,
                    search === nothing ? "" : search.infeasible, search === nothing ? 0 : length(search.rows),
                    search === nothing ? 0 : count(r -> !r.ok, search.rows), search === nothing ? "" : search.status, true,
                ],
            ),
        )
        search === nothing && continue
        rows = [
            csv_line(Any[k, j, plan_record.tau, r.block, r.t_ads, r.P_I, r.ok, r.Pu, r.Re, r.beta, r.Re_omega, quoted(r.reason)])
                for r in search.rows
        ]
        isempty(rows) || append_output(run, "candidates.csv", join(rows))
        append_output(
            run, "decision_timing.csv",
            csv_line(Any[k, j, timings[j].estimate_s, timings[j].search_s, Threads.nthreads()]),
        )
    end
    if estimator_model !== nothing
        calls = [(("decision", j, decisions[j].position.elapsed, decisions[j].state)) for j in eachindex(decisions)]
        push!(calls, ("cycle_end", 0, 0.0, last(record.points).state))
        for (c, (call, point, tau, plant_state)) in enumerate(calls)
            estimate_state = controllers[c].state
            estimate_inventory = bed_inventory(estimator_model, estimate_state)
            gap = settings.estimator === :full_state ? pressure_gap(plant_state.bed, estimate_state.bed) : NaN
            append_output(
                run, "estimates.csv",
                csv_line(
                    Any[
                        k, warmup, call, point, tau, inventory_values(estimate_inventory)...,
                        inventory_values(bed_inventory(model, plant_state))...,
                        sum(bed_energy(estimator_model, estimate_state)), sum(bed_energy(model, plant_state)),
                        sum(wall_energy(estimator_model, estimate_state)), sum(wall_energy(model, plant_state)), gap,
                    ],
                ),
            )
        end
    end
    append_output(run, "timing.csv", csv_line(Any[k, wall_s, Sys.maxrss()]))
    append!(pending, Tuple[(k, j, "decision", decisions[j].state) for j in eachindex(decisions)])
    push!(pending, (k, 0, "cycle_end", last(record.points).state))
    if k % t.states_cycles_per_file == 0 || k == t.cycles
        TRAINING.write_state_file(run, cld(k, t.states_cycles_per_file), pending, t.ncells)
        empty!(pending)
    end
    return nothing
end

"""
    main(config_path::AbstractString) -> String

One closed-loop run from the config at `config_path` (`closed_loop_settings`, every check
before the run directory is made): the plant's start ([initial]); for the controlled rungs,
the controller model's Newton start (`controller_start`, written to `controller_start.bin`)
given to the estimator of [estimator] kind (`FullState` or `NoCorrection`, on the
controller model), a worker pool of `workers` controller models and `ClosedLoopPolicy`
with the run's seed; then
`cycles` cycles of `harness_cycle`, each followed by `end_cycle`, the causality check of
its decision points (`check_cycle_causal`) and its rows. Returns the run directory.
Closed-loop plan Sec. 2.4.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    settings = closed_loop_settings(config)
    t = settings.training
    TRAINING.apply_execution(config)
    streams = TRAINING.training_streams(config)
    trajectory = TRAINING.training_feed(t, streams.feed)
    model = TRAINING.training_model(t)
    plant_process = t.initial === :newton ?
        cycle_process(t.p; ncells = t.ncells, t.numerics.max_dt, t.numerics.first_dt, t.css.keep_step_pattern) : nothing
    controlled = settings.rung !== :nominal
    estimator_model = controlled ? controller_model(settings) : nothing
    pool = nothing
    try
        pool = controlled ? WorkerPool(() -> controller_model(settings), settings.workers) : nothing
        built = time()
        run = start_run("closed_loop", config_path; departures = t.departures)
        TRAINING.write_load_timing(run, SCRIPT_START, LOADED, built)
        mismatch = Dict{String, Any}("departures" => CO2CaptureAdsorptionModels.departure_tables(t.departures))
        write_output(run, "mismatch.toml", sprint(io -> TOML.print(io, mismatch; sorted = true)))
        state = if t.initial === :newton
            route = TRAINING.newton_route(
                run, plant_process, t.p, (; ncells = t.ncells, t.css.nonlinear_tolerance, t.css.css);
                outputs = TRAINING.MPC_NEWTON_OUTPUTS,
            )
            get_state(model, route.result.state0)
        else
            initial_plant_state(model)
        end
        for (file, columns) in (
                ("cycles.csv", CYCLE_COLUMNS), ("decisions.csv", DECISION_COLUMNS), ("candidates.csv", CANDIDATE_COLUMNS),
                ("estimates.csv", ESTIMATE_COLUMNS), ("decision_timing.csv", DECISION_TIMING_COLUMNS),
                ("timing.csv", CYCLE_TIMING_COLUMNS), ("states_index.csv", TRAINING.STATES_INDEX_HEADER),
            )
            create_output(run, file, TRAINING.csv_header(columns))
        end
        position = CyclePosition(1, :press, 0.0)
        policy, policy_state = NominalPolicy(), nothing
        if controlled
            start = controller_start(run, settings, estimator_model)
            write_states(run, "controller_start.bin", [start])
            estimator = settings.estimator === :full_state ? FullState(estimator_model) : NoCorrection(estimator_model)
            policy = ClosedLoopPolicy(
                estimator, pool, settings.controller, settings.timing, t.bounds,
                settings.p_controller.operating; run_seed = CO2CaptureAdsorptionModels.config_seed(config),
            )
            policy_state = initial_closed_loop_state(policy, start, position)
        end
        t_run, pending = 0.0, Tuple[]
        for k in 1:t.cycles
            searches_before = controlled ? length(policy_state.searches) : 0
            controllers_before = controlled ? length(policy_state.controllers) : 0
            started = time()
            state, next, policy_state, record = harness_cycle(settings, model, state, position, policy, policy_state; feed = trajectory, t_run)
            if controlled
                policy_state = end_cycle(policy, policy_state, record, next)
            end
            check_cycle_causal(settings.timing, record)
            wall_s = time() - started
            searches = controlled ? policy_state.searches[(searches_before + 1):end] : SearchResult[]
            controllers = controlled ? policy_state.controllers[(controllers_before + 1):end] : ControllerState[]
            timings = controlled ? policy_state.timings[(searches_before + 1):end] : NamedTuple[]
            write_closed_loop_cycle(run, settings, model, estimator_model, record, searches, controllers, timings, wall_s, pending)
            position, t_run = next, record.t_run_end
        end
        finish_run(run)
        return run.directory
    finally
        pool === nothing || close(pool)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/closed_loop.jl <config.toml>")
    main(only(ARGS))
end
