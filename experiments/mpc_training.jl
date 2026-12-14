# Training-data generator of the MPC study (plan docs/plans/mpc-interface-and-training-data.md,
# Sec. 2.11, W11): one run is a sequence of cycles of the plant under one feed trajectory
# and one mismatch draw ([departures]), from the Newton steady state of the run's own plant
# (question 13 (a); D010) or, as the fallback (b), from the initial bed, the first
# `warmup_cycles` flagged. Each cycle's decision is drawn before it starts by the
# excitation policy (W10) from the excitation stream, the cycle index and the earlier
# cycles' purities, and the driver (W7) runs it as a precommitted plan with the re-planning
# timing as recording points: no revision inside the cycle (B3). Rows are appended per
# cycle; plant states at every recorded point go to write-once files of a fixed number of
# cycles (question 14 (a)). Two run kinds serve the pilot's criteria (Sec. 2.12): a restart
# from a saved cycle-start state of an earlier run of the same config (`[initial] route =
# "state"`, P4), and a run of the nominal policy on Mocca's own layout (`[layout] mode =
# "mocca"`, one `Mocca.simulate` call per cycle, P6).
#
#     julia --project experiments/mpc_training.jl experiments/configs/mpc_training_smoke.toml
const SCRIPT_START = time()
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "newton_route.jl"))
using StableRNGs: StableRNG
const LOADED = time()

# The tables of a config and the entries of each, every one required; any other is refused
# (plan Sec. 8, default 6). [case] and [departures] are read by case_parameters and
# config_departures, which refuse their own unknown entries.
const TOP_ENTRIES = (
    "seed", "case", "numerics", "run", "initial", "css", "decision_bounds", "timing", "recording", "measurements", "feed",
    "excitation", "execution", "departures", "layout",
)
const NUMERICS_ENTRIES = ("ncells", "max_dt", "first_dt", "min_dt", "nonlinear_tolerance", "simulator")
const RUN_ENTRIES = ("cycles", "warmup_cycles", "states_cycles_per_file")
const INITIAL_ENTRIES = Dict(
    "newton" => ("route",), "initial_bed" => ("route",), "state" => ("route", "source_config", "cycle"),
)
const LAYOUT_ENTRIES = ("mode",)
# The tables a restart may differ in from its source config.
const RESTART_TABLES = ("initial", "css")
const CSS_ENTRIES = (
    "method", "tol", "handover", "krylov", "coarse_cells", "max_cycles", "warm_start", "confirm_cycles",
    "confirm_nonlinear_tolerance", "fallback_max_cycles", "nonlinear_tolerance", "keep_step_pattern",
)
const DECISION_BOUNDS_ENTRIES = ("t_ads_min", "t_ads_max", "P_I_min", "P_I_max")
const TIMING_ENTRIES = ("start", "coarse", "fine", "window", "t_solve", "min_gap")
const RECORDING_ENTRIES = ("adsorption_times",)
const MEASUREMENTS_ENTRIES = ("T_positions", "P_positions", "wall", "sampling_interval")
const FEED_ENTRIES = Dict(
    "constant" => ("kind",),
    "table" => ("kind", "t", "y_feed", "flow_factor", "t_end"),
    "parametric" => (
        "kind", "hold", "duration", "load_range", "level_dwell", "ramp_rate", "load_table", "y_table", "flow_table",
        "sigma_y", "corr_time_y", "sigma_f", "corr_time_f", "rho", "y_range", "flow_range",
    ),
)
const EXCITATION_ENTRIES = ("feedback", "K_baseline", "band", "Pu_target", "shares", "amplitude_t_ads", "amplitude_P_I", "dwell")
const NOMINAL_POLICY_ENTRIES = ("policy",)
const EXECUTION_ENTRIES = ("julia_threads", "blas_threads")

"""
    MPC_NEWTON_OUTPUTS -> NamedTuple

The files of the Newton route in a training run: `css.csv` as in experiments/css_cycle.jl,
the others prefixed `css_`, so that `timing.csv` and the run's own files stay the
training cycles'.
"""
const MPC_NEWTON_OUTPUTS = (
    performance = "css_performance.csv", profiles = "css_step_end_profiles.csv", css = "css.csv",
    timing = "css_timing.csv", bed_end_flows = "css_bed_end_flows.csv",
)

"""
    LEDGER_COLUMNS -> Vector{String}

The ledger columns of `cycles.csv` and `points.csv`: the moles `n_<component>_<device>_<step>_mol`
(mol, signed as the device's own direction) for each step of `CYCLE_STEPS`, device of
`PLANT_DEVICES` and component (CO2, N2), in that nesting; then the step energies
`E_<step>_J` (J) and durations `duration_<step>_s` (s, summed over segments).
"""
const LEDGER_COLUMNS = [
    ["n_$(i)_$(d)_$(s)_mol" for s in CYCLE_STEPS for d in PLANT_DEVICES for i in ("CO2", "N2")];
    ["E_$(s)_J" for s in CYCLE_STEPS];
    ["duration_$(s)_s" for s in CYCLE_STEPS]
]

"""
    CYCLES_HEADER -> Vector{String}

Columns of `cycles.csv`, one row per cycle (plan Sec. 2.11, B5): the cycle, its warm-up
flag and excitation class; its start and end run times (s); the realised step durations
`t_<step>_realised_s` (s, the end of each step's last segment); the committed decision
(`t_ads_committed_s`, s; `P_I_committed_Pa`, Pa), the run time it was fixed (s, drawn at
the cycle's start), the plan that ended adsorption (`decision_source`, 0 for the initial
plan) and whether rules 4 or 5 moved the stop (`upper_bound`, `merged`); the ledger
(`LEDGER_COLUMNS`); the purity `Pu` and recovery `Re` (1, `cycle_outcome`; the run's
`css_performance.csv` of the Newton route keeps the Haghpanah names `purity` and
`recovery` for the same quantities); `beta`, the bed's CO2 change per CO2 fed from the
stream totals, (n_fed - n_evac - n_raff - n_bd) / n_fed of CO2 (1, `cycle_outcome`; the
formal statement's output l = beta, plan question 27); the CO2 and N2 balance residuals and their bound
without the rounding term (mol); and the feed statistics over
the cycle's segments, weighted by their durations: mean, minimum and maximum of y_feed (1)
and of v_feed (m s⁻¹).
"""
const CYCLES_HEADER = [
    "cycle", "warmup", "class", "t_run_start_s", "t_run_end_s", "t_press_realised_s", "t_ads_realised_s",
    "t_bd_realised_s", "t_evac_realised_s",
    "t_ads_committed_s", "P_I_committed_Pa", "decision_fixed_t_run_s", "decision_source", "upper_bound", "merged",
    LEDGER_COLUMNS..., "Pu", "Re", "beta", "residual_CO2_mol", "residual_N2_mol", "bound_mol",
    "y_feed_mean", "y_feed_min", "y_feed_max", "v_feed_mean_m_s", "v_feed_min_m_s", "v_feed_max_m_s",
]

"""
    POINTS_HEADER -> Vector{String}

Columns of `points.csv`, one row per recorded point (plan Sec. 2.11, B3, B5): the cycle,
the point's number in the cycle and its label (`RecordedPoint`), the step and elapsed time
(s) of the plant's position there, the run time (s), τ (s, the time from the start of
adsorption: negative in pressurisation; after adsorption, the realised step durations
added), whether it is `admissible` (a sample point, labelled `cycle_start`, `ads_start`,
`decision` or `recording`, with t_ads ≥ τ + t_solve, where t_ads (s) is the cycle's
committed decision, the realised stop after rules 4 and 5, not a candidate u: the t_ads
part of the formal statement's admissible set 𝒰(τ)), the warm-up flag, the bed inventory
N_bed (mol; gas and adsorbed, CO2 and N2), the mean bed and wall temperatures (K), the
feed applied over the segment that ended there (y_feed, 1; v_feed, m s⁻¹), and the ledger
of the cycle so far (`LEDGER_COLUMNS`).
"""
const POINTS_HEADER = [
    "cycle", "point", "label", "step", "elapsed_s", "t_run_s", "tau_s", "admissible", "warmup",
    "N_bed_CO2_gas_mol", "N_bed_N2_gas_mol", "N_bed_CO2_adsorbed_mol", "N_bed_N2_adsorbed_mol", "T_mean_K",
    "T_w_mean_K", "y_feed", "v_feed_m_s", LEDGER_COLUMNS...,
]

"""
    DECISIONS_HEADER -> Vector{String}

Columns of `decisions.csv`, one row per cycle (plan Sec. 2.11, B2, B5): the cycle, its
warm-up flag and whether the run has feedback; the baseline rule's input (its own previous
t_ads, s, and the previous cycle's purity, 1, empty for the first cycle or without
feedback) and output (whether it acted, its limiting, its t_ads, s, and P_I, Pa); the
perturbation's class, block, position in the block's dwell and offsets (s, Pa), and any
limiting at a bound; the pre-drawn decision (s, Pa); and the number of plans refused in
the cycle.
"""
const DECISIONS_HEADER = [
    "cycle", "warmup", "feedback", "baseline_t_ads_previous_s", "baseline_Pu_previous", "baseline_acted",
    "baseline_limited", "baseline_t_ads_s", "baseline_P_I_Pa", "class", "block", "dwell_position", "delta_t_ads_s",
    "delta_P_I_Pa", "limited_t_ads", "limited_P_I", "t_ads_s", "P_I_Pa", "plans_refused",
]

"""
    TRAINING_TIMING_HEADER -> Vector{String}

Columns of `timing.csv`, one row per cycle: the cycle; wall, compilation, recompilation
and garbage-collection times (s) and bytes allocated of its `run_cycle` (or
`mocca_cycle`), from `@timed`; the accepted ministeps and the segments (Mocca calls) of
the cycle; and the peak resident memory of the process after it (bytes).
"""
const TRAINING_TIMING_HEADER = [
    "cycle", "wall_s", "compile_s", "recompile_s", "gc_s", "bytes", "ministeps", "segments", "maxrss_bytes",
]

# feed.csv: one row per hold start, on the run clock (`t_run_s`, s), unlike the step-local
# `t_s` of measurements.csv.
const FEED_HEADER = ["cycle", "t_run_s", "y_feed", "flow_factor", "v_feed_m_s"]
const STATES_INDEX_HEADER = ["cycle", "point", "label", "file", "record", "values"]
const MEASUREMENT_KEYS = ["cycle", "step", "t_s", "t_run_s"]
# The points of a cycle on Mocca's own layout: its start and the ends of its steps.
const MOCCA_POINT_LABELS = (:cycle_start, :ads_start, :ads_end, :bd_end, :cycle_end)

"""
    exact_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}) -> AbstractDict

The table `[name]` of `config` holding exactly `entries`: an unknown entry is refused
(`check_known_entries`), and so is a missing one, naming them.
"""
function exact_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}})
    table = config_table(config, name)
    check_known_entries(table, entries; table_name = name)
    missing_entries = [entry for entry in entries if !haskey(table, entry)]
    isempty(missing_entries) || throw(ArgumentError("[$name] lacks the entries $(join(missing_entries, ", "))"))
    return table
end

"""
    finite_real(table::AbstractDict, name::AbstractString, unit::AbstractString; table_name::AbstractString, lower::Real = -Inf) -> Float64

The entry `name` of `table`, a finite number in `unit`, at least `lower`; an
`ArgumentError` naming the table, entry and value otherwise.
"""
function finite_real(
        table::AbstractDict, name::AbstractString, unit::AbstractString; table_name::AbstractString, lower::Real = -Inf,
    )
    value = get(table, name, nothing)
    (value isa Real && !(value isa Bool) && isfinite(value) && value >= lower) || throw(
        ArgumentError("[$table_name] $name must be a finite number in $unit of at least $lower, got $(repr(value))"),
    )
    return Float64(value)
end

"""
    real_list(table::AbstractDict, name::AbstractString, unit::AbstractString; table_name::AbstractString, length::Union{Nothing, Integer} = nothing) -> Vector{Float64}

The entry `name` of `table`, an array of finite numbers in `unit` (of `length` entries if
given); an `ArgumentError` naming the table, entry and value otherwise.
"""
function real_list(
        table::AbstractDict, name::AbstractString, unit::AbstractString; table_name::AbstractString,
        length::Union{Nothing, Integer} = nothing,
    )
    value = get(table, name, nothing)
    valid = value isa AbstractVector && all(v -> v isa Real && !(v isa Bool) && isfinite(v), value) &&
        (length === nothing || Base.length(value) == length)
    valid || throw(
        ArgumentError(
            "[$table_name] $name must be an array of $(something(length, "any number of")) finite numbers in $unit, got $(repr(value))",
        ),
    )
    return Float64.(value)
end

"""
    integer_pair(table::AbstractDict, name::AbstractString; table_name::AbstractString) -> NTuple{2, Int}

The entry `name` of `table`, an array of two integers; an `ArgumentError` naming it
otherwise.
"""
function integer_pair(table::AbstractDict, name::AbstractString; table_name::AbstractString)
    value = get(table, name, nothing)
    (value isa AbstractVector && length(value) == 2 && all(v -> v isa Integer && !(v isa Bool), value)) ||
        throw(ArgumentError("[$table_name] $name must be an array of two integers, got $(repr(value))"))
    return (Int(value[1]), Int(value[2]))
end

"""
    choice(table::AbstractDict, name::AbstractString, choices::Tuple{Vararg{AbstractString}}; table_name::AbstractString) -> Symbol

The entry `name` of `table`, one of the strings `choices`, as a `Symbol`; an
`ArgumentError` naming the entry, the value and the choices otherwise.
"""
function choice(table::AbstractDict, name::AbstractString, choices::Tuple{Vararg{AbstractString}}; table_name::AbstractString)
    value = get(table, name, nothing)
    value in choices ||
        throw(ArgumentError("[$table_name] $name must be one of $(join(repr.(choices), ", ")), got $(repr(value))"))
    return Symbol(value)
end

"""
    feed_settings(config::AbstractDict, p::Haghpanah2013Parameters, t_needed::Real) -> NamedTuple

The `[feed]` table: `kind` `"constant"` (the design feed of `p` held for ever),
`"table"` (hold starts `t`, s, `y_feed`, 1, `flow_factor`, 1, end `t_end`, s, written by
the config tool) or `"parametric"` (the family of `FeedDesign`, its keys as there,
`v_0` excepted). The flow factor multiplies the design
v_feed of `p` (D012). Returns `(; kind, trajectory)` for the first two kinds and
`(; kind, design)` for the third; `ArgumentError` naming the entry if the trajectory ends
before `t_needed` (s), the longest the run can last.
"""
function feed_settings(config::AbstractDict, p::Haghpanah2013Parameters, t_needed::Real)
    table = config_table(config, "feed")
    kind = choice(table, "kind", ("constant", "table", "parametric"); table_name = "feed")
    exact_table(config, "feed", FEED_ENTRIES[String(kind)])
    o = p.operating
    if kind === :constant
        return (; kind, trajectory = constant_feed(nominal_feed(p)))
    elseif kind === :table
        trajectory = table_feed(
            real_list(table, "t", "s"; table_name = "feed"), real_list(table, "y_feed", "1"; table_name = "feed"),
            real_list(table, "flow_factor", "1"; table_name = "feed");
            v_0 = o.v_feed, t_end = finite_real(table, "t_end", "s"; table_name = "feed"),
        )
        trajectory.t_end >= t_needed || throw(
            ArgumentError("[feed] t_end = $(trajectory.t_end) s ends before the longest run, $t_needed s"),
        )
        return (; kind, trajectory)
    end
    pair = (name::AbstractString, unit::AbstractString) -> Tuple(real_list(table, name, unit; table_name = "feed", length = 2))
    real = (name::AbstractString, unit::AbstractString) -> finite_real(table, name, unit; table_name = "feed")
    list = (name::AbstractString, unit::AbstractString) -> real_list(table, name, unit; table_name = "feed")
    design = FeedDesign(;
        hold = real("hold", "s"), duration = real("duration", "s"), v_0 = o.v_feed,
        load_range = pair("load_range", "load"), level_dwell = real("level_dwell", "s"),
        ramp_rate = real("ramp_rate", "load/s"), load_table = list("load_table", "load"), y_table = list("y_table", "1"),
        flow_table = list("flow_table", "1"), sigma_y = real("sigma_y", "1"), corr_time_y = real("corr_time_y", "s"),
        sigma_f = real("sigma_f", "1"), corr_time_f = real("corr_time_f", "s"), rho = real("rho", "1"),
        y_range = pair("y_range", "1"), flow_range = pair("flow_range", "1"),
    )
    design.duration >= t_needed ||
        throw(ArgumentError("[feed] duration = $(design.duration) s ends before the longest run, $t_needed s"))
    return (; kind, design)
end

"""
    mpc_training_settings(config::AbstractDict) -> NamedTuple

The checked settings of a training config, without simulating anything; every table
holds exactly its listed entries (TD11):
- `seed`; `[case]` and `[departures]` (the mismatch as explicit factors, question 9 (a)):
  `p`, the plant's parameters, and `departures`;
- `[numerics]`: `ncells` and `numerics`, the plant's `max_dt`, `first_dt`, `min_dt` (s),
  `nonlinear_tolerance` (1) and `simulator` (`"fresh"` or `"reused"`);
- `[run]`: `cycles` (all cycles of the run), `warmup_cycles` (the first cycles, flagged,
  fewer than `cycles`) and `states_cycles_per_file` (cycles per state file);
- `[initial]` `route`: `:newton` (the Newton steady state, question 13 (a), with `[css]`:
  the entries of `newton_css_settings` plus Newton's `nonlinear_tolerance` and
  `keep_step_pattern`, given as `css`), `:initial_bed` (question 13 (b), no `[css]`) or
  `:state` (a restart, P4 of Sec. 2.12, no `[css]`: `source_config`, the path of the
  source run's config, relative to the repository or absolute, and `cycle`, from 1 to
  `cycles`, the cycle whose saved start it continues from), given as `restart`
  (`nothing` otherwise); `first_cycle`, the first cycle the run simulates (`cycle` for a
  restart, else 1);
- `[decision_bounds]`: `bounds` (s, Pa), within [P_L, P_H] for P_I;
- `[timing]`: `timing`, the re-planning `DecisionTiming` (s) on the step grid
  (`check_timing`); each fixed step time `t_press`, `t_bd`, `t_evac` (s) of `p` must lie
  on the grid or at least `min_gap` after the last grid point before it, so that, with
  `check_timing`, rule 5 never merges a feed change's grid point onto an earlier boundary
  and the change stays within `max_dt` (D012). The stop of adsorption needs no such check:
  rule 5 merges a stop within `min_gap` after a grid point onto that point
  (`resolve_stop`), and never moves the feed change;
- `[recording]` `adsorption_times`: `recording`, adsorption-step times (s) besides the
  decision points, increasing, on the step grid and below `t_ads_max`;
- `[measurements]`: `measurements`, a `MeasurementSet` on the column of `p`, its
  temperature positions inside the cell centres of `ncells` cells and its sampling interval
  on the step grid;
- `[feed]`: `feed` (`feed_settings`), long enough for `cycles` cycles at `t_ads_max`;
- `[excitation]`: `policy`, `:excited` with `excitation`, the `ExcitationPolicy` with
  `P_I_nominal` the P_I of `p`, or `:nominal` for the table `policy = "nominal"` alone (the
  nominal decision of `p` in every cycle; `excitation` is `nothing`); `feedback`, whether
  the baseline rule acts (`false` for the nominal policy);
- `[layout]` `mode`, an optional table: `layout`, `:interface` (the segmented driver;
  also without the table) or `:mocca` (one `Mocca.simulate` call per cycle on Mocca's own
  layout, P6 of Sec. 2.12), which is refused unless the policy is nominal, the feed
  `constant`, the simulator `fresh` and the route not `state`;
- `[execution]`: the thread settings.
`ArgumentError` naming the table and entry for every violation. Plan Sec. 2.11.
"""
function mpc_training_settings(config::AbstractDict)
    check_known_entries(config, TOP_ENTRIES; table_name = "config")
    CO2CaptureAdsorptionModels.config_seed(config)
    p, departures = apply_departures(case_parameters(config), config_departures(config))
    o = p.operating

    numerics_table = exact_table(config, "numerics", NUMERICS_ENTRIES)
    ncells = positive_integer(numerics_table, "ncells")
    numerics = (;
        max_dt = positive_real(numerics_table, "max_dt", "s"), first_dt = positive_real(numerics_table, "first_dt", "s"),
        min_dt = positive_real(numerics_table, "min_dt", "s"),
        nonlinear_tolerance = positive_real(numerics_table, "nonlinear_tolerance", "1"),
        simulator = choice(numerics_table, "simulator", ("fresh", "reused"); table_name = "numerics"),
    )
    (; max_dt, first_dt, min_dt) = numerics
    CO2CaptureAdsorptionModels.check_whole_step_growth(max_dt, first_dt, min_dt)

    run_table = exact_table(config, "run", RUN_ENTRIES)
    cycles = positive_integer(run_table, "cycles"; table_name = "run")
    warmup = get(run_table, "warmup_cycles", nothing)
    (warmup isa Integer && !(warmup isa Bool) && 0 <= warmup < cycles) || throw(
        ArgumentError("[run] warmup_cycles must be an integer from 0 to cycles - 1 = $(cycles - 1), got $(repr(warmup))"),
    )
    states_cycles_per_file = positive_integer(run_table, "states_cycles_per_file"; table_name = "run")

    initial = choice(config_table(config, "initial"), "route", ("newton", "initial_bed", "state"); table_name = "initial")
    initial_table = exact_table(config, "initial", INITIAL_ENTRIES[String(initial)])
    restart, first_cycle = nothing, 1
    if initial === :state
        source_config = get(initial_table, "source_config", nothing)
        (source_config isa AbstractString && !isempty(source_config)) ||
            throw(ArgumentError("[initial] source_config must name the source run's config file, got $(repr(source_config))"))
        cycle = get(initial_table, "cycle", nothing)
        (cycle isa Integer && !(cycle isa Bool) && 1 <= cycle <= cycles) || throw(
            ArgumentError("[initial] cycle must be an integer from 1 to cycles = $cycles, got $(repr(cycle))"),
        )
        restart, first_cycle = (; source_config = String(source_config), cycle = Int(cycle)), Int(cycle)
    end
    css = nothing
    if initial === :newton
        css_table = exact_table(config, "css", CSS_ENTRIES)
        css = (;
            nonlinear_tolerance = positive_real(css_table, "nonlinear_tolerance", "1"; table_name = "css"),
            keep_step_pattern = boolean_entry(css_table, "keep_step_pattern"; table_name = "css"),
            css = newton_css_settings(css_table),
        )
    else
        haskey(config, "css") &&
            throw(ArgumentError("[css] is read only with [initial] route = \"newton\"; remove it for route \"$initial\""))
    end

    decision_bounds = exact_table(config, "decision_bounds", DECISION_BOUNDS_ENTRIES)
    bound = (name::AbstractString, unit::AbstractString) -> positive_real(decision_bounds, name, unit; table_name = "decision_bounds")
    bounds = DecisionBounds(bound("t_ads_min", "s"), bound("t_ads_max", "s"), bound("P_I_min", "Pa"), bound("P_I_max", "Pa"))
    o.P_L <= bounds.P_I_min && bounds.P_I_max <= o.P_H || throw(
        ArgumentError("[decision_bounds] P_I_min, P_I_max = $(bounds.P_I_min), $(bounds.P_I_max) Pa must lie in [P_L, P_H] = [$(o.P_L), $(o.P_H)] Pa"),
    )

    timing_table = exact_table(config, "timing", TIMING_ENTRIES)
    interval = (name::AbstractString) -> finite_real(timing_table, name, "s"; table_name = "timing", lower = 0)
    timing = DecisionTiming(;
        start = interval("start"), coarse = interval("coarse"), fine = interval("fine"), window = interval("window"),
        t_solve = interval("t_solve"), min_gap = interval("min_gap"),
    )
    check_timing(timing; max_dt, first_dt, min_dt)
    for (name, duration) in (("t_press", o.t_press), ("t_bd", o.t_bd), ("t_evac", o.t_evac))
        grid = CO2CaptureAdsorptionModels.step_grid(zero(duration), duration; max_dt, first_dt, min_dt = zero(min_dt))
        before = length(grid) > 1 ? grid[end - 1] : zero(duration)
        duration - before >= timing.min_gap || throw(
            ArgumentError(
                "the step time $name = $duration s of [case] with [departures] lies $(duration - before) s after the " *
                    "step-grid point $before s, less than [timing] min_gap = $(timing.min_gap) s: a feed change " *
                    "snapped to that point would be merged onto an earlier boundary, more than max_dt early (D012)",
            ),
        )
    end

    recording = real_list(exact_table(config, "recording", RECORDING_ENTRIES), "adsorption_times", "s"; table_name = "recording")
    for (k, t) in enumerate(recording)
        (t > 0 && t < bounds.t_ads_max && (k == 1 || t > recording[k - 1])) || throw(
            ArgumentError("[recording] adsorption_times must increase within (0, t_ads_max = $(bounds.t_ads_max)) s, got $recording"),
        )
        CO2CaptureAdsorptionModels.on_step_grid(t; max_dt, first_dt, min_dt) ||
            throw(ArgumentError("[recording] adsorption_times holds $t s, not a point of the step grid"))
    end

    measured = exact_table(config, "measurements", MEASUREMENTS_ENTRIES)
    L = p.column.L
    measurements = MeasurementSet(;
        L, T_positions = real_list(measured, "T_positions", "m"; table_name = "measurements"),
        P_positions = real_list(measured, "P_positions", "m"; table_name = "measurements"),
        wall = boolean_entry(measured, "wall"; table_name = "measurements"),
        sampling_interval = positive_real(measured, "sampling_interval", "s"; table_name = "measurements"),
    )
    for z in measurements.T_positions
        (L / (2ncells) <= z <= (ncells - 1 / 2) * L / ncells) || throw(
            ArgumentError("[measurements] T_positions holds $z m, outside the cell centres of the $ncells-cell grid"),
        )
    end
    CO2CaptureAdsorptionModels.check_sampling(
        measurements, CycleNumerics{Float64}(ncells, max_dt, first_dt, min_dt, numerics.nonlinear_tolerance, numerics.simulator),
    )

    t_needed = cycles * (o.t_press + bounds.t_ads_max + o.t_bd + o.t_evac)
    feed = feed_settings(config, p, t_needed)

    policy, excitation = :excited, nothing
    if haskey(config_table(config, "excitation"), "policy")
        policy = choice(exact_table(config, "excitation", NOMINAL_POLICY_ENTRIES), "policy", ("nominal",); table_name = "excitation")
        check_decision(nominal_decision(p), o, bounds)
    else
        excitation_table = exact_table(config, "excitation", EXCITATION_ENTRIES)
        value = (name::AbstractString, unit::AbstractString) -> finite_real(excitation_table, name, unit; table_name = "excitation")
        list = (name::AbstractString, unit::AbstractString, n::Integer) -> Tuple(real_list(excitation_table, name, unit; table_name = "excitation", length = n))
        excitation = ExcitationPolicy(;
            feedback = boolean_entry(excitation_table, "feedback"; table_name = "excitation"),
            K_baseline = value("K_baseline", "s"),
            band = value("band", "1"), Pu_target = value("Pu_target", "1"), P_I_nominal = o.P_I,
            shares = list("shares", "1", 3), amplitude_t_ads = list("amplitude_t_ads", "s", 2),
            amplitude_P_I = list("amplitude_P_I", "Pa", 2), dwell = integer_pair(excitation_table, "dwell"; table_name = "excitation"),
            bounds,
        )
    end

    layout = :interface
    if haskey(config, "layout")
        layout = choice(exact_table(config, "layout", LAYOUT_ENTRIES), "mode", ("interface", "mocca"); table_name = "layout")
    end
    if layout === :mocca
        for (valid, what) in (
                (policy === :nominal, "[excitation] policy = \"nominal\""), (feed.kind === :constant, "[feed] kind = \"constant\""),
                (numerics.simulator === :fresh, "[numerics] simulator = \"fresh\" (Mocca.simulate sets up a simulator per call)"),
                (initial !== :state, "an [initial] route other than \"state\""),
            )
            valid || throw(ArgumentError("[layout] mode = \"mocca\" runs the nominal decision under the design feed and needs $what"))
        end
    end

    exact_table(config, "execution", EXECUTION_ENTRIES)
    execution_settings(config)
    return (;
        p, departures, ncells, numerics, cycles, warmup_cycles = Int(warmup), states_cycles_per_file, initial, css,
        restart, first_cycle, bounds, timing, recording, measurements, feed, policy, excitation,
        feedback = policy === :excited && excitation.feedback, layout,
    )
end

"""
    training_streams(config::AbstractDict) -> NamedTuple

`(; feed, excitation)`: the run's two random streams, each a `StableRNG` seeded by one
`rand(rng, UInt64)` drawn from `rng = run_rng(config)` in this fixed order, the feed's
first (question 15 (a)). Nothing else draws from `run_rng(config)`.
"""
function training_streams(config::AbstractDict)
    rng = run_rng(config)
    feed = StableRNG(rand(rng, UInt64))
    excitation = StableRNG(rand(rng, UInt64))
    return (; feed, excitation)
end

"""
    training_feed(settings::NamedTuple, rng::StableRNG) -> FeedTrajectory

The run's feed trajectory: the given one for the kinds `constant` and `table` (the feed
stream `rng` is not drawn from), or one draw of `feed_trajectory(rng, design)` for
`parametric`; `ArgumentError` if that draw leaves the class range (rejected; the config
tool chooses seeds whose draw is accepted, plan Sec. 2.11).
"""
function training_feed(settings::NamedTuple, rng::StableRNG)
    settings.feed.kind === :parametric || return settings.feed.trajectory
    trajectory = feed_trajectory(rng, settings.feed.design)
    trajectory === nothing && throw(
        ArgumentError("the parametric feed of this seed leaves the class range [feed] y_range or flow_range; it is rejected"),
    )
    return trajectory
end

"""
    training_model(settings::NamedTuple) -> CycleModel

The plant of a training run: `cycle_model` of the settings' parameters, numerics and
decision bounds.
"""
function training_model(settings::NamedTuple)
    (; max_dt, first_dt, min_dt, nonlinear_tolerance, simulator) = settings.numerics
    return cycle_model(
        settings.p; ncells = settings.ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator,
        bounds = settings.bounds,
    )
end

"""
    csv_line(values::AbstractVector) -> String

One CSV line of `values`, each written with `string` (numbers in full precision),
ending in a newline.
"""
csv_line(values::AbstractVector) = join(string.(values), ',') * "\n"

"""
    ledger_values(ledger::Ledger) -> Vector{Float64}

The entries of `ledger` in the order of `LEDGER_COLUMNS`.
"""
function ledger_values(ledger::Ledger)
    moles = [ledger.n[i, d, s] for s in eachindex(CYCLE_STEPS) for d in eachindex(PLANT_DEVICES) for i in 1:2]
    return Float64[moles; ledger.E; ledger.duration]
end

"""
    zero_ledger() -> Ledger{Float64}

The ledger of no segment.
"""
zero_ledger() = Ledger(zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS)), zeros(length(CYCLE_STEPS)), zeros(length(CYCLE_STEPS)))

"""
    point_tau(point::RecordedPoint, durations::NamedTuple) -> Float64

τ of a recorded point (s): its time from the start of adsorption, with the cycle's
realised step `durations` (s): elapsed − t_press in pressurisation, elapsed in
adsorption, and after it t_ads (+ t_bd (+ t_evac at the cycle's end)) plus elapsed.
"""
function point_tau(point::RecordedPoint, durations::NamedTuple)
    point.label === :cycle_end && return durations.ads + durations.bd + durations.evac
    step, elapsed = point.position.step, point.position.elapsed
    step === :press && return elapsed - durations.press
    step === :ads && return elapsed
    step === :bd && return durations.ads + elapsed
    return durations.ads + durations.bd + elapsed
end

"""
    feed_statistics(segments::AbstractVector{<:SegmentRecord}) -> Vector{Float64}

The duration-weighted mean, the minimum and the maximum of the applied y_feed (1) and
then of v_feed (m s⁻¹) over `segments`.
"""
function feed_statistics(segments::AbstractVector{<:SegmentRecord})
    w = [s.t_end - s.t_start for s in segments]
    y = [s.feed_input.y_feed for s in segments]
    v = [s.feed_input.v_feed for s in segments]
    stats = (x::AbstractVector) -> [sum(w .* x) / sum(w), minimum(x), maximum(x)]
    return [stats(y); stats(v)]
end

"""
    TrainingCycle

What `write_cycle` writes for one cycle: its number `k`, `warmup` flag, the baseline's
input `baseline_in` and result `baseline`, the `excited` decision (`excited_decision`),
the `record` of `run_cycle` (or `mocca_cycle`), the `returned` positions of its segments
in order, its `timed` cost, the `feed` applied before its first segment, and the number
of Mocca `calls` that simulated it.
"""
struct TrainingCycle{R <: CycleRecord, F <: FeedInput}
    k::Int
    warmup::Bool
    baseline_in::NamedTuple
    baseline::NamedTuple
    excited::NamedTuple
    record::R
    returned::Vector{CyclePosition}
    timed::NamedTuple
    feed::F
    calls::Int
end

"""
    write_cycle(run::CO2CaptureAdsorptionModels.Run, model::CycleModel, settings::NamedTuple, trajectory::FeedTrajectory, cycle::TrainingCycle) -> Vector{Tuple}

Append the rows of one cycle to `cycles.csv`, `points.csv`, `decisions.csv`,
`measurements.csv`, `feed.csv` (the holds of `trajectory` that start in the cycle) and
`timing.csv`, and return its recorded points as `(point, label, state)`, for the state
files.
"""
function write_cycle(
        run::CO2CaptureAdsorptionModels.Run, model::CycleModel, settings::NamedTuple, trajectory::FeedTrajectory,
        cycle::TrainingCycle,
    )
    (; k, warmup, record, excited) = cycle
    p, t_solve = settings.p, settings.timing.t_solve
    segments = record.segments
    realised = Dict(step => last(s.t_end for s in segments if s.step === step) for step in CYCLE_STEPS)
    durations = (; press = realised[:press], ads = realised[:ads], bd = realised[:bd], evac = realised[:evac])
    outcome = cycle_outcome(record.ledger, p)
    decision = record.decision
    append_output(
        run, "cycles.csv", csv_line(
            Any[
                k; warmup; excited.class; record.t_run; record.t_run_end; durations.press; durations.ads; durations.bd;
                durations.evac; decision.t_ads; decision.P_I; record.t_run; record.source; record.upper_bound; record.merged;
                ledger_values(record.ledger); outcome.Pu; outcome.Re; outcome.beta; record.residual[1]; record.residual[2];
                record.bound; feed_statistics(segments)
            ],
        ),
    )

    # The ledger after each segment, as the driver sums it, and the feed it applied.
    cumulative = accumulate((a, s) -> combine(a, segment_ledger(model, s)), segments; init = zero_ledger())
    lines, saved = String[], Tuple[]
    for (j, point) in enumerate(record.points)
        n = something(findlast(==(point.position), cycle.returned), 0)
        ledger = n == 0 ? zero_ledger() : cumulative[n]
        feed = n == 0 ? cycle.feed : segments[n].feed_input
        tau = point_tau(point, durations)
        sample = point.label in (:cycle_start, :ads_start, :decision, :recording)
        admissible = sample && decision.t_ads >= tau + t_solve
        (; gas, adsorbed) = point.inventory
        push!(
            lines, csv_line(
                Any[
                    k; j; point.label; point.position.step; point.position.elapsed; point.t_run; tau; admissible; warmup;
                    gas[1]; gas[2]; adsorbed[1]; adsorbed[2]; point.temperatures.bed; point.temperatures.wall;
                    feed.y_feed; feed.v_feed; ledger_values(ledger)
                ],
            ),
        )
        push!(saved, (j, point.label, point.state))
    end
    append_output(run, "points.csv", join(lines))

    (; baseline_in, baseline) = cycle
    append_output(
        run, "decisions.csv", csv_line(
            Any[
                k, warmup, settings.feedback, baseline_in.t_ads, something(baseline_in.Pu_previous, ""),
                baseline.acted, baseline.limited, baseline.decision.t_ads, baseline.decision.P_I, excited.class,
                excited.block, excited.dwell_position, excited.delta_t_ads, excited.delta_P_I, excited.limited_t_ads,
                excited.limited_P_I, excited.decision.t_ads, excited.decision.P_I,
                count(plan -> plan.status === :refused, record.plans),
            ],
        ),
    )

    # Measurement samples, with the run time of each from its step's start.
    starts = Dict(:press => record.t_run)
    for (label, step) in ((:ads_start, :ads), (:ads_end, :bd), (:bd_end, :evac))
        starts[step] = first(point.t_run for point in record.points if point.label === label)
    end
    lines = String[]
    for series in record.measurements, j in eachindex(series.t)
        signals = [series.available[i, j] ? series.values[i, j] : "" for i in axes(series.values, 1)]
        fields = Any[k, series.step, series.t[j], starts[series.step] + series.t[j]]
        for i in eachindex(signals)
            push!(fields, signals[i], series.available[i, j])
        end
        push!(lines, csv_line(fields))
    end
    isempty(lines) || append_output(run, "measurements.csv", join(lines))

    holds = [h for h in eachindex(trajectory.t) if record.t_run <= trajectory.t[h] < record.t_run_end]
    isempty(holds) || append_output(
        run, "feed.csv", join(
            csv_line(Any[k, trajectory.t[h], trajectory.y_feed[h], trajectory.flow_factor[h], trajectory.flow_factor[h] * trajectory.v_0])
                for h in holds
        ),
    )

    timed = cycle.timed
    append_output(
        run, "timing.csv", csv_line(
            Any[
                k, timed.time, timed.compile_time, timed.recompile_time, timed.gctime, timed.bytes,
                sum(s -> length(s.dt), segments), cycle.calls, Int(Sys.maxrss()),
            ],
        ),
    )
    return saved
end

"""
    nominal_excitation(p::Haghpanah2013Parameters) -> NamedTuple

The fields of `excited_decision` for a cycle under the nominal policy: the nominal
decision of `p` (s, Pa), class `:none`, block and dwell position 0, no perturbation (s, Pa)
and no limiting.
"""
function nominal_excitation(p::Haghpanah2013Parameters)
    return (;
        decision = nominal_decision(p), class = :none, block = 0, dwell_position = 0, delta_t_ads = 0.0, delta_P_I = 0.0,
        limited_t_ads = :none, limited_P_I = :none,
    )
end

"""
    cycle_decision(settings::NamedTuple, schedule::Union{Nothing, ExcitationSchedule}, k::Integer, baseline::NamedTuple) -> NamedTuple

The decision of cycle `k`: `excited_decision` of the run's policy and `schedule` from the
`baseline`'s decision, or `nominal_excitation` under the nominal policy (no schedule).
"""
function cycle_decision(settings::NamedTuple, schedule::Union{Nothing, ExcitationSchedule}, k::Integer, baseline::NamedTuple)
    settings.policy === :nominal && return nominal_excitation(settings.p)
    return excited_decision(settings.excitation, schedule, k, baseline.decision)
end

"""
    csv_rows(path::AbstractString) -> Vector{Dict{String, String}}

The complete rows of the CSV file at `path` written by this script (`read_output`), each
by column name, as text.
"""
function csv_rows(path::AbstractString)
    lines = read_output(path).lines
    header = split(first(lines), ',')
    return [Dict{String, String}(zip(header, split(line, ','))) for line in lines[2:end]]
end

"""
    restart_key(record::AbstractDict) -> NamedTuple

What a restart's source run must share with the restarted process for the restart to
reproduce it bitwise (P4, plan Sec. 2.12), read from a provenance `record`: `commit`,
`dirty` (a restart from a clean tree, as every kept run is, takes only a clean source), `julia_version`, `cpu_model`,
`julia_jit_cpu_target` (the `-C` target of the code compiled at run time) and
`image_cpu_target`, the target the package images were built for: `julia_cpu_target`
(`JULIA_CPU_TARGET`) when it was set, otherwise the `-C` target, which Julia then uses for
them. The host is not part of it. An entry missing from `record` is `nothing`.
"""
function restart_key(record::AbstractDict)
    jit = get(record, "julia_jit_cpu_target", nothing)
    return (;
        commit = get(record, "commit", nothing), dirty = get(record, "dirty", nothing),
        julia_version = get(record, "julia_version", nothing), cpu_model = get(record, "cpu_model", nothing),
        julia_jit_cpu_target = jit, image_cpu_target = get(record, "julia_cpu_target", jit),
    )
end

"""
    restart_source(config::AbstractDict, settings::NamedTuple, root::AbstractString, repository::AbstractString) -> NamedTuple

What a restart (`[initial] route = "state"`, P4 of plan Sec. 2.12) takes from its source
run, read before its own run directory is made: the source config file
(`settings.restart.source_config`, relative to `repository` or absolute) must equal
`config` outside `RESTART_TABLES`, so that the feed trajectory and the excitation schedule
the run regenerates from its own config and seed are the source's; the source run is the
one directory of the results `root` that holds that config byte for byte, is finished
(`end_time`) and whose `restart_key` equals this process's: the commit of `repository` and its
tree's state (clean or not), the same Julia version, CPU model and CPU targets, on any host, since a
cluster task lands on any node of the type; finished runs of the config that differ in
any of these are passed over before the count. From it, for the cycle `k` =
`settings.restart.cycle`: the saved state at the start of cycle `k` (`states_index.csv`,
`read_state`); the cycle's start run time (s, `cycles.csv`); the feed applied before it
(y_feed, 1; v_feed, m s⁻¹; its `cycle_start` row of `points.csv`); and its row of
`decisions.csv` (the baseline's input and the decision). Returns `(; run, directory,
provenance, state, t_run, feed, decisions, file, record)`, `run` the source's directory
name in `root`. `ArgumentError`, naming the entry, for each of these that fails.
"""
function restart_source(config::AbstractDict, settings::NamedTuple, root::AbstractString, repository::AbstractString)
    (; source_config, cycle) = settings.restart
    path = isabspath(source_config) ? source_config : joinpath(repository, source_config)
    isfile(path) || throw(ArgumentError("[initial] source_config = $(repr(source_config)) is not a file"))
    text = read(path)
    source = TOML.parse(String(copy(text)))
    differing = sort!([key for key in union(keys(source), keys(config)) if !(key in RESTART_TABLES) && get(source, key, nothing) != get(config, key, nothing)])
    isempty(differing) || throw(
        ArgumentError(
            "the config differs from its [initial] source_config $(repr(source_config)) in $(join(differing, ", ")); " *
                "a restart regenerates the feed and the decisions from the source's config and seed, so only " *
                "$(join(RESTART_TABLES, " and ")) may differ",
        ),
    )
    commit = first(CO2CaptureAdsorptionModels.git_commit(repository))
    current = merge(
        CO2CaptureAdsorptionModels.machine_provenance(),
        Dict{String, Any}(
            "commit" => commit, "dirty" => CO2CaptureAdsorptionModels.git_dirty(repository),
            "julia_version" => string(VERSION),
        ),
    )
    here = restart_key(current)
    finished = String[]
    if isdir(root)
        for name in sort!(readdir(root))
            directory = joinpath(root, name)
            isfile(joinpath(directory, "config.toml")) && isfile(joinpath(directory, "provenance.toml")) || continue
            read(joinpath(directory, "config.toml")) == text || continue
            recorded = TOML.parsefile(joinpath(directory, "provenance.toml"))
            haskey(recorded, "end_time") || continue
            # Runs of the same config at another commit or on another machine type (a second
            # pilot, runs copied back from the cluster) are not this run's source.
            restart_key(recorded) == here && push!(finished, name)
        end
    end
    length(finished) == 1 || throw(
        ArgumentError(
            "[initial] source_config = $(repr(source_config)): the results root $(repr(root)) holds " *
                "$(length(finished)) finished runs of that config at commit $commit (tree dirty = $(here.dirty)) with Julia " *
                "$(here.julia_version) on $(here.cpu_model), CPU target $(here.julia_jit_cpu_target) and package-image " *
                "target $(here.image_cpu_target) ($(join(finished, ", "))), not one; a restart reproduces its source " *
                "only on the same code and machine type",
        ),
    )
    run, directory = only(finished), joinpath(root, only(finished))
    provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
    file = (name::AbstractString) -> joinpath(directory, name)
    of_cycle = (rows::AbstractVector) -> filter(row -> row["cycle"] == string(cycle), rows)
    starts = filter(row -> row["label"] == "cycle_start", of_cycle(csv_rows(file("states_index.csv"))))
    length(starts) == 1 ||
        throw(ArgumentError("[initial] cycle = $cycle: the source run $run saved no state at the start of that cycle"))
    index = only(starts)
    state = read_state(file(index["file"]), parse(Int, index["record"]), settings.ncells)
    point = only(filter(row -> row["label"] == "cycle_start", of_cycle(csv_rows(file("points.csv")))))
    return (;
        run, directory, provenance, state, t_run = parse(Float64, only(of_cycle(csv_rows(file("cycles.csv"))))["t_run_start_s"]),
        feed = FeedInput(parse(Float64, point["y_feed"]), parse(Float64, point["v_feed_m_s"])),
        decisions = only(of_cycle(csv_rows(file("decisions.csv")))), file = index["file"], record = parse(Int, index["record"]),
    )
end

"""
    mocca_stage_steps(model::CycleModel) -> Tuple{Vector, Vector{Vector{Float64}}}

The report steps (s) of one cycle of the model's process on Mocca's own layout
(`Mocca.cycle_schedule`: per step `first_dt`, doubling to `max_dt`, then the rest in equal
steps), with the forces, and the same steps step by step (`Mocca.setup_schedule` of each
compiled stage alone). `ErrorException` unless the two agree exactly. Plan Sec. 2.1, items
1 and 2; D004.
"""
function mocca_stage_steps(model::CycleModel)
    process = model.process
    _, dt = Mocca.cycle_schedule(process)
    ts = process.timestepping
    per_stage = [
        Float64.(Mocca.setup_schedule(process.flowsheet, process.model, [stage]; ts.max_dt, ts.first_dt)[2]) for stage in model.stages
    ]
    reduce(vcat, per_stage) == dt || error("Mocca's cycle schedule is not its stages' schedules in order")
    return dt, per_stage
end

"""
    mocca_cycle(model::CycleModel, state::PlantState, k::Integer, t_run::Real) -> NamedTuple

Cycle `k` of the plant on Mocca's own layout (P6 of plan Sec. 2.12; PI9): one
`Mocca.simulate` call on the model's process from `state` (`set_state`), its report steps
those of `mocca_stage_steps`, the nominal decision and the design feed of the process,
with the model's nonlinear tolerance, info level and ministep hook. The ministeps of each
step (by the hook's count of completed report steps) and their exact lengths make one
`SegmentRecord` per step from 0 to the step's duration, whose ledgers make the cycle's;
points are recorded at the cycle's start and the end of each step (`MOCCA_POINT_LABELS`)
with the run times from `t_run` (s) on; the balance residual and its bound as `run_cycle`
writes them. Returns `(; state, position, record, returned)`: the state and position at
the cycle's end, a `CycleRecord` with no plans and no measurements, and the positions
after each step. `IncompleteSegment` if the hook did not count every report step;
Mocca's `SimulationFailure` if the call stopped short. Plan Secs. 2.1, 2.3, 2.6; D004.
"""
function mocca_cycle(model::CycleModel, state::PlantState, k::Integer, t_run::Real)
    p = model.p
    decision, feed = nominal_decision(p), nominal_feed(p)
    dt, per_stage = mocca_stage_steps(model)
    CO2CaptureAdsorptionModels.bind_task!(model)
    state0 = set_state(model, state)
    clock = CO2CaptureAdsorptionModels.reset!(model.hook, dt)
    result = Mocca.simulate(
        model.process; state0, info_level = model.info_level, model.numerics.nonlinear_tolerance, post_ministep_hook = model.hook,
    )
    clock.completed == length(dt) || throw(IncompleteSegment(k, :press, 0.0, clock.completed, length(dt), sum(dt[1:clock.completed]), sum(dt)))
    length(result.states) == length(clock.accepted) ||
        error("Mocca returned $(length(result.states)) states for $(length(clock.accepted)) accepted ministeps")
    V = CO2CaptureAdsorptionModels.record_type(model, decision, feed, t_run)
    positions = [
        CyclePosition(k, :ads, 0.0), CyclePosition(k, :bd, 0.0, decision), CyclePosition(k, :evac, 0.0, decision),
        CyclePosition(k + 1, :press, 0.0),
    ]
    inventory = (s::PlantState) -> bed_inventory(model, s)
    points = RecordedPoint[RecordedPoint(:cycle_start, CyclePosition(k, :press, 0.0), V(t_run), state, inventory(state), mean_temperatures(state.bed))]
    segments, last_state, t, report = SegmentRecord{V}[], state, V(t_run), 0
    for (s, step) in enumerate(CYCLE_STEPS)
        first_ministep = report == 0 ? 1 : clock.ends[report] + 1
        report += length(per_stage[s])
        ministeps = first_ministep:clock.ends[report]
        D = step_duration(p.operating, step, decision)
        steps = SimulatedSteps(result.states[ministeps], clock.accepted[ministeps])
        position = s <= 2 ? CyclePosition(k, step, 0.0) : CyclePosition(k, step, 0.0, decision)
        record = CO2CaptureAdsorptionModels.record_as(V, CO2CaptureAdsorptionModels.segment_record(model, position, D, steps, decision, feed))
        push!(segments, record)
        last_state = get_state(model, result.states[last(ministeps)])
        t += V(D)
        push!(points, RecordedPoint(MOCCA_POINT_LABELS[s + 1], positions[s], t, last_state, inventory(last_state), mean_temperatures(last_state.bed)))
    end
    ledger = combine([segment_ledger(model, record) for record in segments])
    residual = balance_residual(ledger, first(points).inventory, last(points).inventory)
    bound = balance_bound(segments, model.numerics.nonlinear_tolerance)
    measurements = CO2CaptureAdsorptionModels.MeasurementSeries{V}[]
    record = CycleRecord(
        k, V(t_run), t, CycleDecision{V}(decision.t_ads, decision.P_I), PlanRecord{V}[], CycleDecision{V}(decision.t_ads, decision.P_I),
        0, false, false, segments, ledger, points, measurements, (V(residual[1]), V(residual[2])), V(bound),
    )
    return (; state = last_state, position = last(positions), record, returned = positions)
end

"""
    write_state_file(run::CO2CaptureAdsorptionModels.Run, number::Integer, pending::AbstractVector{<:Tuple}, ncells::Integer) -> Nothing

Write the states of `pending`, `(cycle, point, label, state)` in order, to the new file
`states_<number>.bin` (`write_states`, four digits) and append their rows to
`states_index.csv`: cycle, point, label, file, record (from 1) and values per record.
"""
function write_state_file(
        run::CO2CaptureAdsorptionModels.Run, number::Integer, pending::AbstractVector{<:Tuple}, ncells::Integer,
    )
    file = "states_$(lpad(number, 4, '0')).bin"
    write_states(run, file, PlantState[last(entry) for entry in pending])
    values = CO2CaptureAdsorptionModels.state_record_length(ncells)
    rows = [csv_line(Any[entry[1], entry[2], entry[3], file, r, values]) for (r, entry) in enumerate(pending)]
    append_output(run, "states_index.csv", join(rows))
    return nothing
end

"""
    main(config_path::AbstractString; segment_hook::Any = nothing) -> String

Run the training config at `config_path` (`mpc_training_settings`) in a new run
directory and return it:

1. Before the run directory is made: the settings are checked, the threads set
   (`apply_execution`), the two streams taken (`training_streams`), the feed trajectory
   drawn (`training_feed`) and the excitation schedule of all cycles drawn
   (`excitation_schedule`), and the plant model built (`training_model`), so that an input
   error or a rejected trajectory leaves no run directory.
2. `mismatch.toml` (the departures, as the provenance records them) and
   `load_timing.toml`.
3. The initial state: route `newton`, `newton_route` on a process of the plant's cells
   and step settings with the `[css]` settings (`css.csv` and the `css_` files of
   `MPC_NEWTON_OUTPUTS`), from whose steady state `result.state0` the plant starts; route
   `initial_bed`, Mocca's initial state of the plant; route `state` (P4 of Sec. 2.12),
   the saved start of cycle `[initial] cycle` of the source run (`restart_source`, read
   in step 1, so that a missing or ambiguous source leaves no run directory), its run
   time, the feed applied before it and its baseline (the previous t_ads and purity of
   its `decisions.csv` row), from which the run continues with that cycle; its
   regenerated decision must be the source's, and `restart.toml` records the source run
   (its directory in the results root), commit, cycle and state record.
4. Per cycle k: the baseline (cycle 1, and every cycle without feedback: the nominal
   t_ads and `P_I_nominal`; with feedback, `baseline_decision` on its own previous t_ads
   and the purity of cycle k − 1) and the pre-drawn decision `excited_decision` of cycle
   k (the nominal decision under the nominal policy); then, on the interface's layout,
   `run_cycle` under `PrecommittedPolicy` of that decision, with the re-planning timing as
   recording points and the adsorption recording times, or, with `[layout] mode =
   "mocca"`, `mocca_cycle` (one Mocca call, the points of the step ends, no
   measurements), from the position and state the previous cycle returned; then its rows
   (`write_cycle`), and the states of every `states_cycles_per_file` cycles to a state
   file (`write_state_file`), the last file holding the rest.

`segment_hook`, if given, is called by the driver with the given and returned position of
every segment (on the interface's layout; a Mocca-layout run has no segments). If a simulation fails, the error is rethrown without `finish_run`: the
finished cycles' rows remain, and the missing `end_time` in `provenance.toml` marks the
run incomplete. Plan Sec. 2.11.
"""
function main(config_path::AbstractString; segment_hook::Any = nothing)
    config = TOML.parsefile(config_path)
    settings = mpc_training_settings(config)
    apply_execution(config)
    streams = training_streams(config)
    trajectory = training_feed(settings, streams.feed)
    policy = settings.excitation
    schedule = settings.policy === :nominal ? nothing : excitation_schedule(streams.excitation, policy, settings.cycles)
    model = training_model(settings)
    (; p, ncells) = settings
    newton_process = settings.initial === :newton ? cycle_process(
            p; ncells, settings.numerics.max_dt, settings.numerics.first_dt, settings.css.keep_step_pattern,
        ) : nothing
    nominal = CycleDecision(p.operating.t_ads, p.operating.P_I)
    baseline = (; decision = nominal, acted = false, limited = :none)
    Pu_previous = nothing
    source = nothing
    if settings.initial === :state
        source = restart_source(config, settings, results_root(), CO2CaptureAdsorptionModels.package_root())
        row = source.decisions
        baseline = (; decision = CycleDecision(parse(Float64, row["baseline_t_ads_previous_s"]), p.operating.P_I), acted = false, limited = :none)
        Pu_previous = isempty(row["baseline_Pu_previous"]) ? nothing : parse(Float64, row["baseline_Pu_previous"])
        # The decision the run will take in the cycle it restarts from must be the source's.
        k = settings.first_cycle
        decision = cycle_decision(settings, schedule, k, k > 1 && settings.feedback ? baseline_decision(policy, baseline.decision.t_ads, Pu_previous) : baseline).decision
        (string(decision.t_ads), string(decision.P_I)) == (row["t_ads_s"], row["P_I_Pa"]) || throw(
            ArgumentError("the decision of cycle $k regenerated from the config, ($(decision.t_ads) s, $(decision.P_I) Pa), is not the source run's ($(row["t_ads_s"]) s, $(row["P_I_Pa"]) Pa)"),
        )
    end
    built = time()

    run = start_run("mpc_training", config_path; departures = settings.departures)
    write_load_timing(run, SCRIPT_START, LOADED, built)
    mismatch = Dict{String, Any}("departures" => CO2CaptureAdsorptionModels.departure_tables(settings.departures))
    write_output(run, "mismatch.toml", sprint(io -> TOML.print(io, mismatch; sorted = true)))
    state = if settings.initial === :newton
        route_settings = (; ncells, settings.css.nonlinear_tolerance, settings.css.css)
        route = newton_route(run, newton_process, p, route_settings; outputs = MPC_NEWTON_OUTPUTS)
        get_state(model, route.result.state0)
    elseif settings.initial === :state
        restart_record = Dict{String, Any}(
            "source_config" => settings.restart.source_config, "source_run" => source.run,
            "source_commit" => source.provenance["commit"], "source_hostname" => source.provenance["hostname"],
            "source_cpu_model" => get(source.provenance, "cpu_model", ""),
            "source_julia_jit_cpu_target" => get(source.provenance, "julia_jit_cpu_target", ""), "cycle" => settings.restart.cycle,
            "state_file" => source.file, "state_record" => source.record,
        )
        write_output(run, "restart.toml", sprint(io -> TOML.print(io, restart_record; sorted = true)))
        source.state
    else
        initial_plant_state(model)
    end

    create_output(run, "cycles.csv", csv_header(CYCLES_HEADER))
    create_output(run, "points.csv", csv_header(POINTS_HEADER))
    create_output(run, "decisions.csv", csv_header(DECISIONS_HEADER))
    signals = signal_names(settings.measurements)
    create_output(run, "measurements.csv", csv_header([MEASUREMENT_KEYS; (s for name in signals for s in (name, name * "_available"))...]))
    create_output(run, "feed.csv", csv_header(FEED_HEADER))
    create_output(run, "timing.csv", csv_header(TRAINING_TIMING_HEADER))
    create_output(run, "states_index.csv", csv_header(STATES_INDEX_HEADER))

    first_cycle = settings.first_cycle
    position = CyclePosition(first_cycle, :press, 0.0)
    t_run = source === nothing ? 0.0 : source.t_run
    feed = source === nothing ? feed_at(trajectory, t_run) : source.feed
    pending, file_number = Tuple[], 0
    for k in first_cycle:settings.cycles
        baseline_in = (; t_ads = baseline.decision.t_ads, Pu_previous = settings.feedback ? Pu_previous : nothing)
        if k > 1 && settings.feedback
            baseline = baseline_decision(policy, baseline.decision.t_ads, Pu_previous)
        end
        excited = cycle_decision(settings, schedule, k, baseline)
        returned = CyclePosition[]
        if settings.layout === :mocca
            timed = @timed mocca_cycle(model, state, k, t_run)
            (; state, position, record) = timed.value
            append!(returned, timed.value.returned)
            calls = 1
        else
            hook = function (given::CyclePosition, at::CyclePosition)
                push!(returned, at)
                segment_hook === nothing || segment_hook(given, at)
                return nothing
            end
            timed = @timed run_cycle(
                model, state, position, PrecommittedPolicy(excited.decision), nothing;
                settings.timing, feed = trajectory, t_run, settings.measurements, settings.recording, state_access = false,
                segment_hook = hook,
            )
            state, position, _, record = timed.value
            calls = length(record.segments)
        end
        cycle = TrainingCycle(k, k <= settings.warmup_cycles, baseline_in, baseline, excited, record, returned, timed, feed, calls)
        for (point, label, saved) in write_cycle(run, model, settings, trajectory, cycle)
            push!(pending, (k, point, label, saved))
        end
        if k % settings.states_cycles_per_file == 0 || k == settings.cycles
            write_state_file(run, file_number += 1, pending, ncells)
            empty!(pending)
        end
        Pu_previous = cycle_outcome(record.ledger, p).Pu
        feed = last(record.segments).feed_input
        t_run = record.t_run_end
    end
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/mpc_training.jl <config.toml>")
    main(only(ARGS))
end
