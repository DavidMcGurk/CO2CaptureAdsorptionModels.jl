# Timing and profile of the prediction function (plan docs/plans/mpc-interface-and-training-data.md,
# Sec. 2.9, W21): the wall time of `predict_cycle` at a controller model's numerics, for one
# and two cycles under a constant and a piecewise-constant feed, with the profile of every
# ministep of each call (the fields of experiments/profile.jl's `ministep_row`, from the
# model's ministep hook). Each numerics level of the config gets one model; its start is the
# initial bed run through pressurisation and adsorption to tau under the nominal decision and
# the feed of [case] after [departures] (untimed), with that stretch's ledger as the head. Each case's prediction
# is then timed from there under the nominal decision, `discarded + timed` times, the first
# `discarded` flagged (compilation). The timing includes the profiling hook's own cost, a
# few dictionary reads per ministep. Reports only: no criterion is applied.
#
#     julia --project experiments/predict_timing.jl experiments/configs/predict_timing_smoke.toml
#
# Outputs: timed.csv (TIMED_COLUMNS, one row per prediction), outcomes.csv
# (OUTCOME_COLUMNS, no timing), profile.csv (PROFILE_COLUMNS, one row per ministep report),
# summary.csv (SUMMARY_COLUMNS, per level and case over the timed repeats) and
# load_timing.toml.
const SCRIPT_START = time()
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
# The training script's config readers and CSV writers, and the profile script's ministep row.
const TRAINING = Module(:PredictTimingTraining)
Base.include(TRAINING, joinpath(@__DIR__, "mpc_training.jl"))
const PROFILE = Module(:PredictTimingProfile)
Base.include(PROFILE, joinpath(@__DIR__, "profile.jl"))
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using TOML: TOML
const LOADED = time()

const TOP_ENTRIES = (
    "seed", "case", "departures", "decision_bounds", "start", "repeats", "numerics", "cases", "piecewise_feed", "execution",
)
const START_ENTRIES = ("route", "tau")
const REPEAT_ENTRIES = ("discarded", "timed")
const LEVEL_ENTRIES = ("name", TRAINING.NUMERICS_ENTRIES...)
const CASE_ENTRIES = ("name", "cycles", "feed")
const PIECEWISE_ENTRIES = ("t", "y_feed", "flow_factor", "t_end", "min_gap")

"""
    TIMED_COLUMNS -> Vector{String}

Columns of `timed.csv`, one row per prediction: the level, case and repeat, whether the
repeat is discarded; the wall, compilation, recompilation and garbage-collection times (s)
and bytes allocated of the `predict_cycle` call, from `@timed`; and the peak resident
memory of the process after it (bytes).
"""
const TIMED_COLUMNS = ["level", "case", "repeat", "discarded", "wall_s", "compile_s", "recompile_s", "gc_s", "bytes", "maxrss_bytes"]

"""
    OUTCOME_COLUMNS -> Vector{String}

Columns of `outcomes.csv`, one row per prediction, holding no time: the level, case,
repeat, whether discarded, cycles and feed; the segments, accepted and rejected ministeps
of the call; the predicted purity, recovery and beta of the cycle (1, `cycle_outcome`) and,
for two cycles, of the next (empty for one).
"""
const OUTCOME_COLUMNS = [
    "level", "case", "repeat", "discarded", "cycles", "feed", "segments", "ministeps", "rejected", "Pu", "Re", "beta",
    "Pu_next", "Re_next", "beta_next",
]

"""
    PROFILE_COLUMNS -> Vector{String}

Columns of `profile.csv`, one row per ministep report of a prediction, rejected ones
included: the level, case and repeat, the ministep's index in the call, its length (s),
whether accepted, and the fields of `ministep_row` (iterations, then times in s).
"""
const PROFILE_COLUMNS = [
    "level", "case", "repeat", "ministep", "dt_s", "success", "newton_iterations", "linear_iterations", "secondary_s",
    "equations_s", "linear_system_s", "linear_solve_s", "update_s", "convergence_s",
]

"""
    SUMMARY_COLUMNS -> Vector{String}

Columns of `summary.csv`, one row per level and case: the number of timed repeats and the
minimum, median and maximum of their `wall_s` (s). Discarded repeats are left out.
"""
const SUMMARY_COLUMNS = ["level", "case", "repeats", "min_wall_s", "median_wall_s", "max_wall_s"]

"""
    median_of(values::AbstractVector{<:Real}) -> Real

The median of the non-empty `values`: the middle one, or the mean of the two middle ones.
"""
function median_of(values::AbstractVector{<:Real})
    sorted = sort(values)
    n = length(sorted)
    return isodd(n) ? sorted[(n + 1) ÷ 2] : (sorted[n ÷ 2] + sorted[n ÷ 2 + 1]) / 2
end

"""
    entry_tables(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}) -> Vector{AbstractDict}

The array of tables `[[name]]`, non-empty, each holding exactly `entries` (named
`[name.k]` in errors, k from 1), with distinct `name` entries; an `ArgumentError` naming
the table and entry otherwise.
"""
function entry_tables(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}})
    tables = get(config, name, nothing)
    (tables isa AbstractVector && !isempty(tables) && all(t -> t isa AbstractDict, tables)) ||
        throw(ArgumentError("the config needs a non-empty array of tables [[$name]], got $(repr(tables))"))
    for (k, table) in enumerate(tables)
        label = "$name.$k"
        TRAINING.check_known_entries(table, entries; table_name = label)
        missing_entries = [entry for entry in entries if !haskey(table, entry)]
        isempty(missing_entries) || throw(ArgumentError("[$label] lacks the entries $(join(missing_entries, ", "))"))
        (table["name"] isa AbstractString && !isempty(table["name"])) ||
            throw(ArgumentError("[$label] name must be a non-empty string, got $(repr(table["name"]))"))
    end
    names = [table["name"] for table in tables]
    for n in names
        count(==(n), names) == 1 || throw(ArgumentError("[[$name]] name = $(repr(n)) is listed twice"))
    end
    return tables
end

"""
    level_numerics(table::AbstractDict, k::Integer) -> NamedTuple

The level `[numerics.k]`: `name` and `(; ncells, max_dt, first_dt, min_dt,
nonlinear_tolerance, simulator)`, read as closed_loop.jl reads `[controller.numerics]`
(s; 1); `ArgumentError` naming the entry and value, and from `check_whole_step_growth`.
"""
function level_numerics(table::AbstractDict, k::Integer)
    label = "numerics.$k"
    ncells = TRAINING.positive_integer(table, "ncells"; table_name = label)
    max_dt = TRAINING.positive_real(table, "max_dt", "s"; table_name = label)
    first_dt = TRAINING.positive_real(table, "first_dt", "s"; table_name = label)
    min_dt = TRAINING.positive_real(table, "min_dt", "s"; table_name = label)
    nonlinear_tolerance = TRAINING.positive_real(table, "nonlinear_tolerance", ""; table_name = label)
    simulator = TRAINING.choice(table, "simulator", ("fresh", "reused"); table_name = label)
    CO2CaptureAdsorptionModels.check_whole_step_growth(max_dt, first_dt, min_dt)
    return (; name = String(table["name"]), ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator)
end

"""
    timing_settings(config::AbstractDict) -> NamedTuple

The checked config, without simulating anything: `p` (the `[case]` with its `[departures]`)
and `departures` (their records); `bounds` (`[decision_bounds]`, s and Pa), which hold the
nominal decision of `p`; `tau` (`[start]`, s, adsorption step-local, in [0, nominal t_ads)
and on the step grid of every level) from `route = "initial_bed"`, the only route;
`discarded` and `timed` (`[repeats]`, each at least 1); `levels` (`[[numerics]]`,
`level_numerics`); `cases` (`[[cases]]`: `name`, `cycles` 1 or 2, `feed` `:constant` or
`:piecewise`); `piecewise`, `nothing` or `(; trajectory, min_gap)` from `[piecewise_feed]`
(hold starts `t`, s, run time from the cycle's start; `y_feed`, 1; `flow_factor` on the
v_feed of `[case]` after `[departures]` (`p.operating.v_feed`), 1; `t_end`, s, at least the end of the longest case; `min_gap`, s), which is
required exactly when a case uses it. Every table holds exactly its entries. `ArgumentError`
naming the table, entry and value otherwise.
"""
function timing_settings(config::AbstractDict)
    TRAINING.check_known_entries(config, TOP_ENTRIES; table_name = "config")
    CO2CaptureAdsorptionModels.config_seed(config)
    p, departures = apply_departures(TRAINING.case_parameters(config), TRAINING.config_departures(config))
    o = p.operating
    b = TRAINING.exact_table(config, "decision_bounds", TRAINING.DECISION_BOUNDS_ENTRIES)
    bound = (name::AbstractString, unit::AbstractString) -> TRAINING.positive_real(b, name, unit; table_name = "decision_bounds")
    bounds = DecisionBounds(bound("t_ads_min", "s"), bound("t_ads_max", "s"), bound("P_I_min", "Pa"), bound("P_I_max", "Pa"))
    d = check_decision(nominal_decision(p), o, bounds)

    start = TRAINING.exact_table(config, "start", START_ENTRIES)
    TRAINING.choice(start, "route", ("initial_bed",); table_name = "start")
    tau = TRAINING.finite_real(start, "tau", "s"; table_name = "start", lower = 0.0)
    tau < d.t_ads || throw(ArgumentError("[start] tau = $tau s must be before the nominal t_ads = $(d.t_ads) s"))

    repeats = TRAINING.exact_table(config, "repeats", REPEAT_ENTRIES)
    discarded = TRAINING.positive_integer(repeats, "discarded"; table_name = "repeats")
    timed = TRAINING.positive_integer(repeats, "timed"; table_name = "repeats")

    levels = [level_numerics(table, k) for (k, table) in enumerate(entry_tables(config, "numerics", LEVEL_ENTRIES))]
    for level in levels
        (; max_dt, first_dt, min_dt) = level
        CO2CaptureAdsorptionModels.on_step_grid(tau; max_dt, first_dt, min_dt) || throw(
            ArgumentError("[start] tau = $tau s is not a point of the step grid of level $(repr(level.name))"),
        )
    end

    cases = map(enumerate(entry_tables(config, "cases", CASE_ENTRIES))) do (k, table)
        label = "cases.$k"
        cycles = TRAINING.positive_integer(table, "cycles"; table_name = label)
        cycles in (1, 2) || throw(ArgumentError("[$label] cycles must be 1 or 2, got $cycles"))
        feed = TRAINING.choice(table, "feed", ("constant", "piecewise"); table_name = label)
        (; name = String(table["name"]), cycles, feed)
    end

    uses_piecewise = any(case -> case.feed === :piecewise, cases)
    haskey(config, "piecewise_feed") == uses_piecewise || throw(
        ArgumentError(
            "[piecewise_feed] is required exactly when a case has feed = \"piecewise\"; " *
                (uses_piecewise ? "it is missing" : "no case uses it"),
        ),
    )
    piecewise = nothing
    if uses_piecewise
        w = TRAINING.exact_table(config, "piecewise_feed", PIECEWISE_ENTRIES)
        list = (name::AbstractString, unit::AbstractString) -> TRAINING.real_list(w, name, unit; table_name = "piecewise_feed")
        t_end = TRAINING.finite_real(w, "t_end", "s"; table_name = "piecewise_feed")
        trajectory = table_feed(list("t", "s"), list("y_feed", "1"), list("flow_factor", "1"); v_0 = o.v_feed, t_end)
        min_gap = TRAINING.finite_real(w, "min_gap", "s"; table_name = "piecewise_feed", lower = 0.0)
        cycle_length = sum(step -> step_duration(o, step, d), CYCLE_STEPS)
        needed = maximum(case -> case.cycles, cases) * cycle_length
        t_end >= needed || throw(
            ArgumentError("[piecewise_feed] t_end = $t_end s ends before the longest case, $needed s from the cycle's start"),
        )
        piecewise = (; trajectory, min_gap)
    end
    TRAINING.exact_table(config, "execution", TRAINING.EXECUTION_ENTRIES)
    TRAINING.execution_settings(config)
    return (; p, departures, bounds, tau, discarded, timed, levels, cases, piecewise)
end

"""
    timing_model(settings::NamedTuple, level::NamedTuple, rows::AbstractVector) -> CycleModel

A new model of `settings.p` on the numerics of `level` with the decision bounds, carrying
the profiling hook of experiments/profile.jl, which pushes `ministep_row` of every ministep
report onto `rows` and changes nothing.
"""
function timing_model(settings::NamedTuple, level::NamedTuple, rows::AbstractVector)
    (; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator) = level
    return cycle_model(
        settings.p; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator, settings.bounds,
        post_ministep_hook = PROFILE.profiling_hook(rows),
    )
end

"""
    prediction_start(model::CycleModel, settings::NamedTuple) -> NamedTuple

`(; state, position, head)`: the model's initial bed advanced through pressurisation and
adsorption to `settings.tau` (s) under the nominal decision and the feed of `settings.p`
(`nominal_feed`, the `[case]` feed after `[departures]`), the position reached, (1, `:ads`, tau), and the ledger of that stretch.
"""
function prediction_start(model::CycleModel, settings::NamedTuple)
    p = settings.p
    d, feed = nominal_decision(p), nominal_feed(p)
    state, position, press = advance(model, initial_plant_state(model), CyclePosition(1, :press, 0.0), p.operating.t_press, d, feed)
    records = [press]
    if settings.tau > 0
        state, position, ads = advance(model, state, position, settings.tau, d, feed)
        push!(records, ads)
    end
    head = combine([segment_ledger(model, record) for record in records])
    return (; state, position, head)
end

"""
    case_prediction(model::CycleModel, start::NamedTuple, case::NamedTuple, settings::NamedTuple) -> CyclePrediction

`predict_cycle` of `case` from `start` (`prediction_start`): the nominal decision (and as
the next decision for two cycles), `case.cycles`, and `nominal_feed(settings.p)` (after
`[departures]`) or, for
`:piecewise`, the trajectory from run time 0 s with its `min_gap`.
"""
function case_prediction(model::CycleModel, start::NamedTuple, case::NamedTuple, settings::NamedTuple)
    d = nominal_decision(settings.p)
    next_decision = case.cycles == 2 ? d : nothing
    (; state, position, head) = start
    case.feed === :constant &&
        return predict_cycle(model, state, position, head, d, nominal_feed(settings.p); case.cycles, next_decision)
    (; trajectory, min_gap) = settings.piecewise
    return predict_cycle(model, state, position, head, d, trajectory; case.cycles, next_decision, t_run = 0.0, min_gap)
end

"""
    timed_case(model::CycleModel, start::NamedTuple, case::NamedTuple, settings::NamedTuple, rows::AbstractVector) -> NamedTuple

`case_prediction` under `@timed`, with `rows` (the model hook's) emptied first:
`(; prediction, wall, compile, recompile, gc, bytes, maxrss, rows)`, times in s, bytes and
the peak resident memory after the call in bytes, `rows` the ministep rows of the call.
"""
function timed_case(model::CycleModel, start::NamedTuple, case::NamedTuple, settings::NamedTuple, rows::AbstractVector)
    empty!(rows)
    timed = @timed case_prediction(model, start, case, settings)
    return (;
        prediction = timed.value, wall = timed.time, compile = timed.compile_time, recompile = timed.recompile_time,
        gc = timed.gctime, bytes = timed.bytes, maxrss = Int(Sys.maxrss()), rows = copy(rows),
    )
end

"""
    outcome_values(cycle::Union{Nothing, PredictedCycle}) -> Vector{Any}

`[Pu, Re, beta]` of a predicted cycle, or three empty fields for `nothing`.
"""
function outcome_values(cycle::Union{Nothing, PredictedCycle})
    cycle === nothing && return Any["", "", ""]
    return Any[cycle.outcome.Pu, cycle.outcome.Re, cycle.outcome.beta]
end

"""
    write_prediction(run::CO2CaptureAdsorptionModels.Run, level::AbstractString, case::NamedTuple, repeat::Integer, discarded::Bool, result::NamedTuple) -> Float64

Append the rows of one timed prediction `result` (`timed_case`) to `timed.csv`,
`outcomes.csv` and `profile.csv`; return its wall time (s).
"""
function write_prediction(
        run::CO2CaptureAdsorptionModels.Run, level::AbstractString, case::NamedTuple, repeat::Integer, discarded::Bool,
        result::NamedTuple,
    )
    key = Any[level, case.name, repeat]
    append_output(
        run, "timed.csv",
        TRAINING.csv_line(Any[key; discarded; result.wall; result.compile; result.recompile; result.gc; result.bytes; result.maxrss]),
    )
    (; cycle, next) = result.prediction
    segments = next === nothing ? cycle.segments : vcat(cycle.segments, next.segments)
    accepted = count(row -> row.success, result.rows)
    append_output(
        run, "outcomes.csv", TRAINING.csv_line(
            Any[
                key; discarded; case.cycles; String(case.feed); length(segments); accepted; length(result.rows) - accepted;
                outcome_values(cycle); outcome_values(next)
            ],
        ),
    )
    profile = IOBuffer()
    for (k, row) in enumerate(result.rows)
        print(
            profile, TRAINING.csv_line(
                Any[
                    key; k; row.dt; row.success; row.newton_iterations; row.linear_iterations; row.secondary_time;
                    row.equations_time; row.linear_system_time; row.linear_solve_time; row.update_time; row.convergence_time
                ],
            ),
        )
    end
    append_output(run, "profile.csv", String(take!(profile)))
    return result.wall
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

The timing of the config at `config_path` in a new run directory; returns it. Before the
run directory is made: the config is checked (`timing_settings`) and the threads set
(`apply_execution`). Then per level, in config order: a new model (`timing_model`), its
start (`prediction_start`), and for each repeat `1:(discarded + timed)` each case in config
order, timed (`timed_case`) and written (`write_prediction`); then `summary.csv`. An error
ends the run without `finish_run`, its finished rows kept.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = timing_settings(config)
    TRAINING.apply_execution(config)
    built = time()
    run = start_run("predict_timing", config_path; root, repository, settings.departures)
    TRAINING.write_load_timing(run, SCRIPT_START, LOADED, built)
    create_output(run, "timed.csv", TRAINING.csv_header(TIMED_COLUMNS))
    create_output(run, "outcomes.csv", TRAINING.csv_header(OUTCOME_COLUMNS))
    create_output(run, "profile.csv", TRAINING.csv_header(PROFILE_COLUMNS))
    walls = Dict{Tuple{String, String}, Vector{Float64}}()
    for level in settings.levels
        rows = NamedTuple[]
        model = timing_model(settings, level, rows)
        start = prediction_start(model, settings)
        for repeat in 1:(settings.discarded + settings.timed), case in settings.cases
            discarded = repeat <= settings.discarded
            wall = write_prediction(run, level.name, case, repeat, discarded, timed_case(model, start, case, settings, rows))
            discarded || push!(get!(walls, (level.name, case.name), Float64[]), wall)
        end
    end
    summary = IOBuffer()
    print(summary, TRAINING.csv_header(SUMMARY_COLUMNS))
    for level in settings.levels, case in settings.cases
        w = walls[(level.name, case.name)]
        print(summary, TRAINING.csv_line(Any[level.name, case.name, length(w), minimum(w), median_of(w), maximum(w)]))
    end
    write_output(run, "summary.csv", String(take!(summary)))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/predict_timing.jl <config.toml>")
    main(only(ARGS))
end
