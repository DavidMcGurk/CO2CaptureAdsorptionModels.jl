# Pulse, held and reference runs of item 6, the derivation of ω (docs/plans/mpc-official-runs.md,
# Sec. 3.6; docs/derivations/omega.md): one config is one run of the plant on the interface,
# under a constant FeedInput at a feed node ([feed_node]), from the Newton steady state at
# that node (Sec. 2.2), through the launch's warm-up cycles at the nominal decision, then
# cycles k = 1 to K under the run's kind ([omega]):
# - `reference`: the nominal decision in every cycle;
# - `pulse`: the nominal decision plus `delta` on one lever (t_ads or P_I) in cycle 1 only;
# - `held`: the nominal decision plus `delta` in every cycle from cycle 1.
# A floor member is a reference or pulse config whose `[omega] nonlinear_tolerance`, the
# interface's nonlinear tolerance of cycles 1 to K, is not the plant's T* of [numerics]: its
# Newton start and warm-up are those of the T* member, computation for computation.
#
# The Newton start and the cycle rows are experiments/mpc_training.jl's own code, included
# into a submodule (test OM7): `newton_route` on `cycle_process(p, node; …)` with the [css]
# settings and `MPC_NEWTON_OUTPUTS`, and `run_cycle` under `PrecommittedPolicy` written by
# `write_cycle`. Every table of an mpc_training config is read by its `mpc_training_settings`,
# restricted to `[initial] route = "newton"`, `[feed] kind = "constant"` (the trajectory is
# the node, held for ever) and `[excitation] policy = "nominal"`.
#
#     julia --project experiments/omega_pulse.jl experiments/configs/omega_pulse_smoke.toml
const SCRIPT_START = time()
using CO2CaptureAdsorptionModels
using SHA: sha256
using TOML: TOML

# The training-data generator as a library: its `main` runs only as PROGRAM_FILE, and its
# names stay in their own module, so that this script's `main` is its own.
# Base.include: the tests include this script into a bare Module(), which has no `include`.
const TRAINING = Module(:OmegaTraining)
Base.include(TRAINING, joinpath(@__DIR__, "mpc_training.jl"))
Base.include(TRAINING, joinpath(@__DIR__, "common", "feed_node.jl"))
const LOADED = time()

"""
    OMEGA_TOP_ENTRIES -> Tuple

The tables of a config: those of an mpc_training config but `[layout]` (the interface's
layout only), plus `[feed_node]` and `[omega]`.
"""
const OMEGA_TOP_ENTRIES = (filter(!=("layout"), collect(TRAINING.TOP_ENTRIES))..., "feed_node", "omega")

"""
    OMEGA_ENTRIES -> Dict{String, Tuple}

The entries of `[omega]` by kind: `kind`; `lever` and `delta` for a pulse or held run;
`nonlinear_tolerance` (1), the interface's nonlinear tolerance of cycles 1 to K.
"""
const OMEGA_ENTRIES = Dict(
    "reference" => ("kind", "nonlinear_tolerance"),
    "pulse" => ("kind", "lever", "delta", "nonlinear_tolerance"),
    "held" => ("kind", "lever", "delta", "nonlinear_tolerance"),
)

"""
    LEVER_UNITS -> Dict{String, String}

The levers a pulse or held run changes and the SI unit of its `delta`.
"""
const LEVER_UNITS = Dict("t_ads" => "s", "P_I" => "Pa")

"""
    OMEGA_CYCLES_HEADER -> Vector{String}

Columns of `omega_cycles.csv`, one row per cycle, warm-up included: the run's `cycle` (from
1, as `cycles.csv`) and ω's index `k` = cycle − warmup_cycles (k ≤ 0 in the warm-up);
`warmup`; `changed`, whether the decision differs from the nominal one; the interface's
`nonlinear_tolerance` (1) the cycle ran at; the committed decision (`t_ads_s`, s;
`P_I_Pa`, Pa); the CO2 stream totals n_fed, n_evac, n_raff, n_bd (mol, OD-1) and the
stream form N = n_fed − n_evac − n_raff − n_bd (mol, OD-3); the bed's CO2 inventory at the
cycle's start and end and its change, the inventory form (mol, INV-1, INV-4); O, the signed
CO2 of the device–step pairs the stream totals leave out (mol, OD-4); and the balance bound
B_k of the cycle without the rounding term (mol, INV-6, as `bound_mol` of `cycles.csv`).
"""
const OMEGA_CYCLES_HEADER = [
    "cycle", "k", "warmup", "changed", "nonlinear_tolerance", "t_ads_s", "P_I_Pa", "n_fed_CO2_mol", "n_evac_CO2_mol",
    "n_raff_CO2_mol", "n_bd_CO2_mol", "N_stream_CO2_mol", "N_bed_CO2_start_mol", "N_bed_CO2_end_mol", "dN_bed_CO2_mol",
    "O_CO2_mol", "bound_mol",
]

"""
    changed_decision(nominal::CycleDecision, lever::Symbol, delta::Real) -> CycleDecision

`nominal` with `delta` added to its t_ads (s) for `lever = :t_ads`, to its P_I (Pa) for
`:P_I`, and unchanged for `:none`. Plan Sec. 3.6: u_nom + δ.
"""
function changed_decision(nominal::CycleDecision, lever::Symbol, delta::Real)
    lever === :t_ads && return CycleDecision(nominal.t_ads + delta, nominal.P_I)
    lever === :P_I && return CycleDecision(nominal.t_ads, nominal.P_I + delta)
    lever === :none && return nominal
    throw(ArgumentError("lever must be :t_ads, :P_I or :none, got $(repr(lever))"))
end

"""
    omega_settings(config::AbstractDict) -> NamedTuple

The checked settings of a config, without simulating anything: those of
`mpc_training_settings` on every table but `[feed_node]` and `[omega]` (refusing a route
other than `"newton"`, a feed other than `"constant"` and a policy other than `"nominal"`),
plus
- `node`, the `FeedInput` of `[feed_node]` (`config_feed_node`), and `trajectory`, that
  node held for ever (`constant_feed`);
- `kind` (`:reference`, `:pulse` or `:held`), `lever` (`:t_ads`, `:P_I`; `:none` for the
  reference), `delta` (s or Pa; 0 for the reference), `nominal` (the nominal decision of
  the plant, s and Pa) and `changed` (`changed_decision`), checked against the decision
  bounds and [P_L, P_H];
- `cycle_tolerance`, the nonlinear tolerance (1) of cycles 1 to K, and `floor`, whether it
  differs from the T* of `[numerics]`;
- `K`, the cycles after the warm-up, `cycles − warmup_cycles`.
`ArgumentError` naming the table and entry for every violation. Plan Sec. 3.6.
"""
function omega_settings(config::AbstractDict)
    TRAINING.check_known_entries(config, OMEGA_TOP_ENTRIES; table_name = "config")
    training_config = Dict{String, Any}(name => value for (name, value) in config if !(name in ("feed_node", "omega")))
    settings = TRAINING.mpc_training_settings(training_config)
    settings.initial === :newton ||
        throw(ArgumentError("[initial] route must be \"newton\": a run starts from the Newton steady state at its node (plan Sec. 3.6)"))
    settings.feed.kind === :constant ||
        throw(ArgumentError("[feed] kind must be \"constant\": the feed is the node of [feed_node], held for ever"))
    settings.policy === :nominal ||
        throw(ArgumentError("[excitation] must be policy = \"nominal\": [omega] sets every decision change"))
    node = TRAINING.config_feed_node(config, settings.p)

    table = TRAINING.config_table(config, "omega")
    kind = TRAINING.choice(table, "kind", Tuple(sort!(collect(keys(OMEGA_ENTRIES)))); table_name = "omega")
    TRAINING.exact_table(config, "omega", OMEGA_ENTRIES[String(kind)])
    lever, delta = :none, 0.0
    if kind !== :reference
        lever = TRAINING.choice(table, "lever", Tuple(sort!(collect(keys(LEVER_UNITS)))); table_name = "omega")
        delta = TRAINING.finite_real(table, "delta", LEVER_UNITS[String(lever)]; table_name = "omega")
    end
    cycle_tolerance = TRAINING.positive_real(table, "nonlinear_tolerance", "1"; table_name = "omega")
    nominal = nominal_decision(settings.p)
    changed = changed_decision(nominal, lever, delta)
    check_decision(changed, settings.p.operating, settings.bounds)
    return merge(
        settings, (;
            node, trajectory = constant_feed(node), kind, lever, delta, nominal, changed, cycle_tolerance,
            floor = cycle_tolerance != settings.numerics.nonlinear_tolerance, K = settings.cycles - settings.warmup_cycles,
        ),
    )
end

"""
    is_changed(settings::NamedTuple, k::Integer) -> Bool

Whether cycle `k` of ω's numbering (k ≤ 0 in the warm-up) runs the changed decision: never
in the warm-up or for the reference; in cycle 1 for a pulse; in every cycle from 1 for a
held run. Plan Sec. 3.6.
"""
function is_changed(settings::NamedTuple, k::Integer)
    k >= 1 || return false
    settings.kind === :pulse && return k == 1
    return settings.kind === :held
end

"""
    omega_excitation(settings::NamedTuple, k::Integer) -> NamedTuple

The fields of `excited_decision` that `write_cycle` records for cycle `k` of ω's
numbering: the changed decision (s, Pa) with class `:changed` and its offsets `delta`
(s or Pa) if `is_changed`, else the nominal decision with class `:none` and zero offsets;
block and dwell position 0, no limiting.
"""
function omega_excitation(settings::NamedTuple, k::Integer)
    changed = is_changed(settings, k)
    delta = changed ? settings.delta : zero(settings.delta)
    return (;
        decision = changed ? settings.changed : settings.nominal, class = changed ? :changed : :none, block = 0,
        dwell_position = 0, delta_t_ads = settings.lever === :t_ads ? delta : zero(delta),
        delta_P_I = settings.lever === :P_I ? delta : zero(delta), limited_t_ads = :none, limited_P_I = :none,
    )
end

"""
    cycle_models(settings::NamedTuple) -> NamedTuple

`(; warmup, cycles)`: the plant of the warm-up, `training_model(settings)` at the T* of
`[numerics]`, and the plant of cycles 1 to K, the same model unless the run is a floor
member, which gets a second model built the same way at `cycle_tolerance`. The
PlantState is passed from one to the other; nothing else differs (`cycle_model`).
"""
function cycle_models(settings::NamedTuple)
    warmup = TRAINING.training_model(settings)
    settings.floor || return (; warmup, cycles = warmup)
    numerics = merge(settings.numerics, (; nonlinear_tolerance = settings.cycle_tolerance))
    return (; warmup, cycles = TRAINING.training_model(merge(settings, (; numerics))))
end

"""
    left_out_moles(ledger::Ledger, i::Integer) -> Real

O of component `i` (1 for CO2, 2 for N2) over the stretch `ledger` covers (mol): the signed
amount of the device–step pairs the stream totals leave out, feed pairs positive, product
and extract pairs negative: n(feed, bd) + n(feed, evac) − n(product, press) − n(product,
evac) − n(extract, press) − n(extract, ads) − n(extract, bd), each signed as the device's
own direction (`ledger_moles`).
Ref: [omega derivation, OD-4]
"""
function left_out_moles(ledger::Ledger, i::Integer)
    n = (device::Symbol, step::Symbol) -> ledger_moles(ledger, device, step)[i]
    return n(FEED_DEVICE, :bd) + n(FEED_DEVICE, :evac) - n(PRODUCT_DEVICE, :press) - n(PRODUCT_DEVICE, :evac) -
        n(EXTRACT_DEVICE, :press) - n(EXTRACT_DEVICE, :ads) - n(EXTRACT_DEVICE, :bd)
end

"""
    stream_change(outcome::NamedTuple) -> Real

The stream form of the bed's CO2 change over a cycle (mol), n_fed − n_evac − n_raff − n_bd
of CO2, from a `cycle_outcome` result.
Ref: [omega derivation, OD-1, OD-3]
"""
stream_change(outcome::NamedTuple) = outcome.n_fed - outcome.n_evac[1] - outcome.n_raff[1] - outcome.n_bd[1]

"""
    bed_CO2(inventory::NamedTuple) -> Real

The bed's CO2, gas and adsorbed, of a `bed_inventory` result (mol).
Ref: [plant-interface derivation, INV-1]
"""
bed_CO2(inventory::NamedTuple) = inventory.gas[1] + inventory.adsorbed[1]

"""
    omega_cycle_line(settings::NamedTuple, model::CycleModel, cycle::Integer, k::Integer, record::CycleRecord) -> String

The `omega_cycles.csv` line (`OMEGA_CYCLES_HEADER`) of run cycle `cycle`, ω's cycle `k`,
simulated by `model` with the `record` of `run_cycle`.
"""
function omega_cycle_line(settings::NamedTuple, model::CycleModel, cycle::Integer, k::Integer, record::CycleRecord)
    outcome = cycle_outcome(record.ledger, settings.p)
    start, stop = bed_CO2(first(record.points).inventory), bed_CO2(last(record.points).inventory)
    return TRAINING.csv_line(
        Any[
            cycle, k, k <= 0, is_changed(settings, k), model.numerics.nonlinear_tolerance, record.decision.t_ads,
            record.decision.P_I, outcome.n_fed, outcome.n_evac[1], outcome.n_raff[1], outcome.n_bd[1], stream_change(outcome),
            start, stop, stop - start, left_out_moles(record.ledger, 1), record.bound,
        ],
    )
end

"""
    state_sha256(state::PlantState{Float64}) -> String

The SHA-256 (hex) of the state's record as `write_states` stores it, so that two runs'
states can be compared bitwise from their `omega.toml`.
"""
state_sha256(state::PlantState{Float64}) = bytes2hex(sha256(reinterpret(UInt8, CO2CaptureAdsorptionModels.state_record(state))))

"""
    omega_record(settings::NamedTuple, hashes::NamedTuple, route::NamedTuple) -> Dict{String, Any}

The content of `omega.toml`: the kind, lever and delta with its unit, the T* of the
Newton start and the warm-up and the tolerance of cycles 1 to K, `floor`, `warmup_cycles`
and `K`, the node (y_feed, 1; flow factor, 1; v_feed, m s⁻¹), Newton's convergence, and the
SHA-256 of the Newton start state and of the state at the start of cycle 1 (`hashes`).
"""
function omega_record(settings::NamedTuple, hashes::NamedTuple, route::NamedTuple)
    return Dict{String, Any}(
        "kind" => String(settings.kind), "lever" => String(settings.lever), "delta" => settings.delta,
        "delta_unit" => settings.lever === :none ? "" : LEVER_UNITS[String(settings.lever)],
        "warmup_nonlinear_tolerance" => settings.numerics.nonlinear_tolerance,
        "cycle_nonlinear_tolerance" => settings.cycle_tolerance, "floor" => settings.floor,
        "warmup_cycles" => settings.warmup_cycles, "K" => settings.K,
        "y_feed" => settings.node.y_feed, "v_feed_m_s" => settings.node.v_feed,
        "flow_factor" => settings.node.v_feed / settings.p.operating.v_feed,
        "newton_converged" => route.result.converged, "newton_start_state_sha256" => hashes.newton,
        "cycle1_start_state_sha256" => hashes.cycle1,
    )
end

"""
    main(config_path::AbstractString) -> String

Run the config at `config_path` (`omega_settings`) in a new run directory and return it:

1. Before the run directory is made: the settings are checked, the threads set, the two
   plants built (`cycle_models`) and the Newton process at the node built,
   `cycle_process(p, node; ncells, max_dt, first_dt, keep_step_pattern)`, so that an input
   error leaves no run directory.
2. `load_timing.toml`, `mismatch.toml` (the departures).
3. The start: `newton_route` on that process with the `[css]` settings, `outputs =
   MPC_NEWTON_OUTPUTS` and `feed = node` (`css.csv` and the `css_` files), and the plant
   state of its steady state `result.state0` (`get_state`), as experiments/mpc_training.jl
   starts (plan Secs. 2.2, 3.6; test OM7).
4. Run cycles 1 to `cycles`, the first `warmup_cycles` flagged: `run_cycle` under
   `PrecommittedPolicy` of the cycle's decision (`omega_excitation`) with the run's timing,
   the node held for ever as the feed, the measurements and recording times, from the
   position and state the previous cycle returned; the warm-up on the T* plant, cycles 1 to K
   on the second plant of a floor member. Each cycle's rows by `write_cycle` (`cycles.csv`,
   `points.csv`, `decisions.csv`, `measurements.csv`, `feed.csv`, `timing.csv`) and
   `omega_cycles.csv`; the state at each cycle's start, and at the last cycle's end, to
   the state files (`states_index.csv`, every `states_cycles_per_file` cycles).
5. `omega.toml` (`omega_record`), then the run is finished.
If a simulation fails, the error is rethrown without `finish_run`. Plan Sec. 3.6.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    settings = omega_settings(config)
    TRAINING.apply_execution(config)
    models = cycle_models(settings)
    (; p, ncells, node, trajectory) = settings
    newton_process = cycle_process(
        p, node; ncells, settings.numerics.max_dt, settings.numerics.first_dt, settings.css.keep_step_pattern,
    )
    built = time()

    run = start_run("omega_pulse", config_path; departures = settings.departures)
    TRAINING.write_load_timing(run, SCRIPT_START, LOADED, built)
    mismatch = Dict{String, Any}("departures" => CO2CaptureAdsorptionModels.departure_tables(settings.departures))
    write_output(run, "mismatch.toml", sprint(io -> TOML.print(io, mismatch; sorted = true)))
    route_settings = (; ncells, settings.css.nonlinear_tolerance, settings.css.css)
    route = TRAINING.newton_route(run, newton_process, p, route_settings; outputs = TRAINING.MPC_NEWTON_OUTPUTS, feed = node)
    state = get_state(models.warmup, route.result.state0)
    hashes = (; newton = state_sha256(state), cycle1 = "")

    create_output(run, "cycles.csv", TRAINING.csv_header(TRAINING.CYCLES_HEADER))
    create_output(run, "points.csv", TRAINING.csv_header(TRAINING.POINTS_HEADER))
    create_output(run, "decisions.csv", TRAINING.csv_header(TRAINING.DECISIONS_HEADER))
    signals = signal_names(settings.measurements)
    create_output(
        run, "measurements.csv",
        TRAINING.csv_header([TRAINING.MEASUREMENT_KEYS; (s for name in signals for s in (name, name * "_available"))...]),
    )
    create_output(run, "feed.csv", TRAINING.csv_header(TRAINING.FEED_HEADER))
    create_output(run, "timing.csv", TRAINING.csv_header(TRAINING.TRAINING_TIMING_HEADER))
    create_output(run, "states_index.csv", TRAINING.csv_header(TRAINING.STATES_INDEX_HEADER))
    create_output(run, "omega_cycles.csv", TRAINING.csv_header(OMEGA_CYCLES_HEADER))

    nominal = settings.nominal
    baseline = (; decision = nominal, acted = false, limited = :none)
    baseline_in = (; t_ads = nominal.t_ads, Pu_previous = nothing)
    position = CyclePosition(1, :press, 0.0)
    t_run = 0.0
    feed = feed_at(trajectory, t_run)
    pending, file_number = Tuple[], 0
    for cycle in 1:settings.cycles
        k = cycle - settings.warmup_cycles
        model = k >= 1 ? models.cycles : models.warmup
        k == 1 && (hashes = (; hashes.newton, cycle1 = state_sha256(state)))
        excited = omega_excitation(settings, k)
        returned = CyclePosition[]
        hook = (given::CyclePosition, at::CyclePosition) -> (push!(returned, at); nothing)
        timed = @timed run_cycle(
            model, state, position, PrecommittedPolicy(excited.decision), nothing;
            settings.timing, feed = trajectory, t_run, settings.measurements, settings.recording, state_access = false,
            segment_hook = hook,
        )
        state, position, _, record = timed.value
        entry = TRAINING.TrainingCycle(
            cycle, k <= 0, baseline_in, baseline, excited, record, returned, timed, feed, length(record.segments),
        )
        for (point, label, saved) in TRAINING.write_cycle(run, model, settings, trajectory, entry)
            (label === :cycle_start || (label === :cycle_end && cycle == settings.cycles)) &&
                push!(pending, (cycle, point, label, saved))
        end
        append_output(run, "omega_cycles.csv", omega_cycle_line(settings, model, cycle, k, record))
        if cycle % settings.states_cycles_per_file == 0 || cycle == settings.cycles
            TRAINING.write_state_file(run, file_number += 1, pending, ncells)
            empty!(pending)
        end
        feed = last(record.segments).feed_input
        t_run = record.t_run_end
    end
    write_output(run, "omega.toml", sprint(io -> TOML.print(io, omega_record(settings, hashes, route); sorted = true)))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/omega_pulse.jl <config.toml>")
    main(only(ARGS))
end
