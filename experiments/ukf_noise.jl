# The measured noise of the UKF gate (docs/plans/mpc-ukf-filter.md, question 5; decisions 1-3
# of the user, 27 Dec 2026, and the open points answered on 28 Dec 2026; D034, D035): from a
# closed-loop source run (its plant start profile and controller start state), the gate's closed-loop
# config (its controller and update interval) and saved training states, the starting
# covariance P0 (the largest start gap per block, squared), the process noise per second
# R_v_rate (the plant against the controller model over one update interval, the second
# moment about zero per block; the fallback, the RMS start gap squared per cycle duration,
# beside it for the five measured blocks) and the measurement noise R_n (the
# instrument accuracies of Krishnamurthy et al. (2014), Fig. 3, as one standard deviation,
# plus the measured grid mismatch). Every value is in the transformed variables of
# `to_unconstrained` (D031) or in the filter signals' SI units. Writes no model result.
#
#     julia --project experiments/ukf_noise.jl experiments/configs/ukf_noise.toml
const SCRIPT_START = time()
# Base.include: the tests include this script into a bare Module(), which has no `include`.
const LOOP = Module(:UkfNoiseClosedLoop)
Base.include(LOOP, joinpath(@__DIR__, "closed_loop.jl"))
const TRAINING = LOOP.TRAINING
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: TRANSFORMED_VARIABLES, advance_segments, config_seed, filter_rows, filter_signals,
    input_segments, next_step, on_step_grid, package_root, sigma_point_job, signal_units, step_duration, step_index,
    transformed_variable
using LinearAlgebra: Symmetric, eigvals
using StableRNGs: StableRNG
using TOML: TOML
const LOADED = time()

"""
    NOISE_TOP_ENTRIES, NOISE_TABLES -> Tuple

The entries of a noise config, and the entries of each of its tables: `closed_loop_config`
(the gate's closed-loop config, kind "ukf", relative to the repository: its controller and
its update interval update_every × sampling_interval), `[execution]` (threads),
`[measurements]` (the gate's sensor set as fractions of the column length L, and whether
the wall is measured), `[p0]` (the T_w block, K^2), `[q]` (the samples per mismatch draw)
and `[training]` (the run list and design that name the training plants and their levels,
the level used, the runs whose mismatch draw is excluded, and the pool of training run
IDs).
"""
const NOISE_TOP_ENTRIES = ("seed", "source_run", "closed_loop_config", "fig3", "execution", "measurements", "p0", "q", "training")
const NOISE_TABLES = (
    measurements = ("T_fractions", "P_fractions", "wall"), p0 = ("T_w_variance",), q = ("samples_per_draw",),
    training = ("run_list", "design", "level", "exclude_draws_of", "runs"),
)

"""
    SETUP_ASIDE -> Tuple

The top-level entries in which a source run's config may differ from the gate's
closed-loop config (filter plan UF28): `[estimator]`, `[run]`, `[timing]`,
`[measurements]` and `[execution]` (threads only). Every other entry (plant, departures,
feed, seed, `[css]`, `[initial]`, every `[controller*]` table) must be equal, so that the
source's start profiles and controller start are the gate's.
"""
const SETUP_ASIDE = ("estimator", "run", "timing", "measurements", "execution")

"""
    setup_differences(source::AbstractDict, gate::AbstractDict) -> Vector{String}

The top-level entries, outside `SETUP_ASIDE`, in which the parsed configs `source` and
`gate` differ, sorted; empty if they are the same run setup.
"""
function setup_differences(source::AbstractDict, gate::AbstractDict)
    names = setdiff(union(keys(source), keys(gate)), SETUP_ASIDE)
    return sort!([String(k) for k in names if get(source, k, nothing) != get(gate, k, nothing)])
end

"""
    check_source_run(root::AbstractString, source_run::AbstractString, gate::AbstractDict, gate_path::AbstractString) -> String

The directory of the source run `source_run` in the results `root`, checked: a run
directory, complete (an `end_time` in its provenance.toml) and of the same run setup as
the parsed gate config `gate` (at `gate_path`; `setup_differences` empty).
`ArgumentError` naming the run and the cause.
"""
function check_source_run(root::AbstractString, source_run::AbstractString, gate::AbstractDict, gate_path::AbstractString)
    source = joinpath(root, source_run)
    isdir(source) && isfile(joinpath(source, "config.toml")) ||
        throw(ArgumentError("source_run $source_run is not a run directory in the results root $(repr(root))"))
    provenance = joinpath(source, "provenance.toml")
    isfile(provenance) && haskey(TOML.parsefile(provenance), "end_time") ||
        throw(ArgumentError("source_run $source_run has no end_time in its provenance.toml; an incomplete run is no source"))
    differences = setup_differences(TOML.parsefile(joinpath(source, "config.toml")), gate)
    isempty(differences) || throw(
        ArgumentError("source_run $source_run differs from the closed-loop config $gate_path in $(join(differences, ", ")); its starts are not the gate's"),
    )
    return source
end

"""
    ACCURACY_RULE -> String

The rule by which an instrument accuracy becomes a standard deviation in `accuracy_sd`
(open point 9 (a)); an instrument file's `accuracy_to_sd` must begin with it.
"""
const ACCURACY_RULE = "one standard deviation equals the stated accuracy"

"""
    FIG3_TOP_ENTRIES, FIG3_INSTRUMENT_ENTRIES, FIG3_ACCURACY_UNITS, FIG3_SPAN_UNITS -> Tuple

The entries of an instrument file (docs/sources/krishnamurthy2014_fig3.toml), of each of
its `[[instruments]]`, the accuracy units it may use ("percent_full_scale", a percentage
of the span; "degC" and "K", a temperature difference in K) and the span units with their
factors to SI (bar and kPa to Pa, percent to a mole fraction, degC and K to K).
"""
const FIG3_TOP_ENTRIES = ("source", "bibkey", "file", "accuracy_to_sd", "checked_by_user", "instruments", "signals")
const FIG3_INSTRUMENT_ENTRIES = (
    "id", "brand", "quantity", "range_printed", "error_printed", "accuracy", "accuracy_unit", "span", "span_unit", "figure",
)
const FIG3_ACCURACY_UNITS = ("percent_full_scale", "degC", "K")
const FIG3_SPAN_UNITS = (bar = 1.0e5, kPa = 1.0e3, Pa = 1.0, percent = 0.01, degC = 1.0, K = 1.0)

"""
    SIGNAL_SPAN_UNITS -> NamedTuple

Per filter signal type, the span units an instrument measuring it may have: pressures in
a pressure unit, outlet fractions in percent, temperatures in a temperature unit.
"""
const SIGNAL_SPAN_UNITS = (
    P = ("bar", "kPa", "Pa"), T = ("degC", "K"), T_w = ("degC", "K"), y_out_0 = ("percent",), y_out_L = ("percent",),
)

"""
    PROFILE_STEP -> String

The step whose end, in the last profile cycle of a Newton route, is taken as the plant's
start (open point 5): the start advanced by the confirmation cycles, so equal to it within
their recorded cycle changes, not bitwise (decision 2 of 28 Dec 2026, (a); D034).
"""
const PROFILE_STEP = "evac"

"""
    start_profile(path::AbstractString, ncells::Integer) -> BedState{Float64}

The bed at the end of the evacuation of the last cycle of the step-end profiles file at
`path` (`css_step_end_profiles.csv` or the controller's, as the Newton route writes them,
shortest exact form): P (Pa), y (1), q (mol m⁻³) and T (K) of its `ncells` cells in
order, and T_w filled with T, for the mapping only (the profiles hold no T_w; its P0 block
is the config's, open point 5). `ArgumentError` naming the file if it holds no evacuation
rows of its last cycle, or not exactly `ncells` of them with strictly increasing Z.
"""
function start_profile(path::AbstractString, ncells::Integer)
    rows = TRAINING.csv_rows(path)
    isempty(rows) && throw(ArgumentError("$(repr(path)) holds no profile rows"))
    last_cycle = maximum(parse(Int, row["cycle"]) for row in rows)
    selected = filter(row -> parse(Int, row["cycle"]) == last_cycle && row["step"] == PROFILE_STEP, rows)
    isempty(selected) && throw(ArgumentError("$(repr(path)) has no $PROFILE_STEP rows in its last cycle $last_cycle"))
    length(selected) == ncells || throw(
        ArgumentError("$(repr(path)) has $(length(selected)) $PROFILE_STEP rows in its last cycle $last_cycle, expected $ncells cells"),
    )
    Z = [parse(Float64, row["Z"]) for row in selected]
    all(k -> Z[k] > Z[k - 1], 2:length(Z)) ||
        throw(ArgumentError("$(repr(path)): Z of the $PROFILE_STEP rows of its last cycle $last_cycle does not increase strictly"))
    column = (name::AbstractString) -> [parse(Float64, row[name]) for row in selected]
    T = column("T_K")
    y = permutedims(hcat(column("y_CO2"), column("y_N2")))
    q = permutedims(hcat(column("q_CO2_mol_m3"), column("q_N2_mol_m3")))
    return BedState{Float64}(column("P_Pa"), y, q, T, copy(T))
end

"""
    CONTROLLER_START -> String

The file in which the closed loop writes the controller's start state (its Newton start).
"""
const CONTROLLER_START = "controller_start.bin"

"""
    controller_start(directory::AbstractString, ncells::Integer) -> BedState{Float64}

The controller's start bed of the closed-loop run in `directory`, read exactly from
`controller_start.bin` (`read_state`, record 1, `ncells` cells): the state the run starts
from, which no profile row equals bit for bit (decision 2 of 28 Dec 2026, (a)).
`ArgumentError` naming the file if it is missing.
"""
function controller_start(directory::AbstractString, ncells::Integer)
    path = joinpath(directory, CONTROLLER_START)
    isfile(path) || throw(ArgumentError("the source run has no $(repr(path)), the controller's start state"))
    return read_state(path, 1, ncells).bed
end

"""
    start_gap(plant::BedState, controller::BedState, column::ColumnParameters, R::Real) -> Matrix{<:Real}

The start gap, N_c × 5: per controller cell (rows) and block (columns log P, logit y_CO2,
log q_CO2, log q_N2, T; 1, 1, 1, 1 and K), `to_unconstrained` of the plant bed restricted
onto the N_c cells of `controller` (`restrict_state` with the controller's `column` and
gas constant `R`, J mol⁻¹ K⁻¹) less `to_unconstrained` of `controller`. The T_w block is
not measured (open point 5). Decision 1 of 27 Dec 2026; D031; D034.
"""
function start_gap(plant::BedState, controller::BedState, column::ColumnParameters, R::Real)
    N_c = length(controller.P)
    mapped = restrict_state(PlantState(plant), N_c, column, R).bed
    zm, zc = to_unconstrained(mapped), to_unconstrained(controller)
    return [zm[(k - 1) * N_c + c] - zc[(k - 1) * N_c + c] for c in 1:N_c, k in 1:5]
end

"""
    p0_blocks(gap::AbstractMatrix{<:Real}, T_w_variance::Real) -> Vector{<:Real}

The six P0 variances per block: for each column of the start `gap` (`start_gap`) the
largest squared gap over the cells (open point 7, one standard deviation equal to the
largest gap), then `T_w_variance` (K², the config's). Decision 1; D034.
"""
function p0_blocks(gap::AbstractMatrix{<:Real}, T_w_variance::Real)
    size(gap, 2) == 5 || throw(ArgumentError("the start gap has $(size(gap, 2)) blocks, expected 5"))
    return [[maximum(abs2, view(gap, :, k)) for k in 1:5]; T_w_variance]
end

"""
    check_positive_blocks(values::AbstractVector{<:Real}, what::AbstractString) -> Nothing

`ArgumentError` naming `what` and the block (`TRANSFORMED_VARIABLES` name) if a block
variance of `values` is not positive and finite: a zero block makes the diagonal matrix
not positive definite. No floor is added (julia-code rules).
"""
function check_positive_blocks(values::AbstractVector{<:Real}, what::AbstractString)
    for (k, v) in enumerate(values)
        isfinite(v) && v > 0 || throw(
            ArgumentError("$what block $k ($(TRANSFORMED_VARIABLES.names[k])) is $v, not positive: the matrix would not be positive definite"),
        )
    end
    return nothing
end

"""
    cycle_duration(operating::OperatingParameters) -> Real

The cycle duration t_press + t_ads + t_bd + t_evac (s) of the operating parameters.
"""
cycle_duration(operating::OperatingParameters) = operating.t_press + operating.t_ads + operating.t_bd + operating.t_evac

"""
    fallback_rate_blocks(gap::AbstractMatrix{<:Real}, duration::Real) -> Vector{<:Real}

The fallback process noise per second of the five measured blocks (log P, logit y_CO2,
log q_CO2, log q_N2, T; decision 2, fallback; D034): for each column of the start `gap`
the mean over the cells of the squared gap (the RMS squared) divided by the cycle
`duration` (s). The T_w block has no start gap and is not given here: its fallback value
is the user's open choice.
"""
function fallback_rate_blocks(gap::AbstractMatrix{<:Real}, duration::Real)
    size(gap, 2) == 5 || throw(ArgumentError("the start gap has $(size(gap, 2)) blocks, expected 5"))
    duration > 0 || throw(ArgumentError("the cycle duration must be positive, got $(duration) s"))
    N = size(gap, 1)
    return [(sum(abs2, view(gap, :, k)) / N) / duration for k in 1:5]
end

"""
    q_error(plant_end::BedState, controller_end::BedState) -> Vector{<:Real}

The error of the controller model over one interval in the transformed variables (6N,
D031): `to_unconstrained(plant_end) - to_unconstrained(controller_end)`, both on the
controller's N cells (the plant end restricted). Decision 2; D034.
"""
function q_error(plant_end::BedState, controller_end::BedState)
    length(plant_end.P) == length(controller_end.P) || throw(
        ArgumentError("the plant end has $(length(plant_end.P)) cells, the controller end $(length(controller_end.P))"),
    )
    return to_unconstrained(plant_end) .- to_unconstrained(controller_end)
end

"""
    q_statistic(errors::AbstractVector{<:AbstractVector{<:Real}}, N::Integer, dt::Real) -> NamedTuple

The per-block statistics of the interval `errors` (`q_error`, 6N each) over the samples
and the N cells, each a vector of 6 (log P, logit y_CO2, log q_CO2, log q_N2, T, T_w):
`rate`, the second moment about zero divided by the interval `dt` (s; open point 3,
D032); `mean`; `sd`, the population standard deviation about the mean; and
`largest_cell_rate`, the largest over the cells of the per-cell second moment, per s.
D034.
"""
function q_statistic(errors::AbstractVector{<:AbstractVector{<:Real}}, N::Integer, dt::Real)
    isempty(errors) && throw(ArgumentError("no interval errors to take the statistic of"))
    all(e -> length(e) == 6N, errors) || throw(ArgumentError("every error must have 6N = $(6N) entries"))
    dt > 0 || throw(ArgumentError("the interval must be positive, got $dt s"))
    n = length(errors)
    rate, mean, sd, largest = (Float64[] for _ in 1:4)
    for k in 1:6
        cells = ((k - 1) * N + 1):(k * N)
        values = [e[i] for e in errors for i in cells]
        m = sum(values) / length(values)
        push!(rate, (sum(abs2, values) / length(values)) / dt)
        push!(mean, m)
        push!(sd, sqrt(sum(abs2, values .- m) / length(values)))
        push!(largest, maximum(sum(abs2(e[i]) for e in errors) / n for i in cells) / dt)
    end
    return (; rate, mean, sd, largest_cell_rate = largest)
end

"""
    q_moment_matrix(errors::AbstractVector{<:AbstractVector{<:Real}}, dt::Real) -> Matrix{Float64}

The full 6N × 6N matrix of second moments about zero of the interval `errors`, per s:
(1/n) Σ e eᵀ / dt. Its diagonal holds the per-entry values whose block means are the
`rate` of `q_statistic`. A diagnostic only (open point 2).
"""
function q_moment_matrix(errors::AbstractVector{<:AbstractVector{<:Real}}, dt::Real)
    n = length(errors[1])
    M = zeros(n, n)
    for e in errors, j in 1:n, i in 1:n
        M[i, j] += e[i] * e[j]
    end
    return M ./ length(errors) ./ dt
end

"""
    q_covariance(errors::AbstractVector{<:AbstractVector{<:Real}}, dt::Real) -> Matrix{Float64}

The full 6N × 6N sample covariance of the interval `errors` about their mean, per s:
Σ (e − ē)(e − ē)ᵀ / (n − 1) / dt over the n ≥ 2 samples. A diagnostic only (open point
2); unlike `q_moment_matrix` it leaves out the bias ē ēᵀ.
"""
function q_covariance(errors::AbstractVector{<:AbstractVector{<:Real}}, dt::Real)
    n = length(errors)
    n >= 2 || throw(ArgumentError("a sample covariance needs two or more samples, got $n"))
    m = length(errors[1])
    mean = [sum(e[i] for e in errors) / n for i in 1:m]
    C = zeros(m, m)
    for e in errors
        d = e .- mean
        for j in 1:m, i in 1:m
            C[i, j] += d[i] * d[j]
        end
    end
    return C ./ (n - 1) ./ dt
end

"""
    regenerated_feed(config::AbstractDict) -> FeedTrajectory

The feed trajectory of a training run from its config: `training_feed` of its settings
with the feed stream of `training_streams`, as experiments/mpc_training.jl draws it.
"""
function regenerated_feed(config::AbstractDict)
    settings = TRAINING.mpc_training_settings(config)
    return TRAINING.training_feed(settings, TRAINING.training_streams(config).feed)
end

"""
    interval_pieces(trajectory::FeedTrajectory, t_run::Real, position::CyclePosition, decision::CycleDecision, operating::OperatingParameters, dt::Real) -> NamedTuple

The input of one interval of `dt` (s) from `position`, at the run time `t_run` (s):
`pieces`, the `InputPiece`s from `position` to the end of the step that holds the update
time position + dt, under `decision` and the step durations of `operating`, cut at the
hold starts of `trajectory` strictly inside each step (each piece's feed the one in force
at its start, `feed_at`); and `stops`, the one stop at the update time `(step, t)`
(step-local, s; at a step's end written as that step's duration). `ArgumentError` if the
update time lies beyond the end of the cycle. D012; D034.
"""
function interval_pieces(
        trajectory::FeedTrajectory, t_run::Real, position::CyclePosition, decision::CycleDecision,
        operating::OperatingParameters, dt::Real,
    )
    dt > 0 || throw(ArgumentError("the interval must be positive, got $dt s"))
    pieces = InputPiece{Float64}[]
    step, start, t0 = position.step, Float64(position.elapsed), Float64(t_run)
    remaining = Float64(dt)
    while true
        D = Float64(step_duration(operating, step, decision))
        t_stop = step === position.step ? Float64(position.elapsed) + Float64(dt) : remaining
        holds = [h for h in trajectory.t if t0 < h < t0 + (D - start)]
        bounds = [start; [start + (h - t0) for h in holds]; D]
        feeds = [feed_at(trajectory, t0); [feed_at(trajectory, h) for h in holds]]
        for i in 1:(length(bounds) - 1)
            push!(pieces, InputPiece{Float64}(step, bounds[i], bounds[i + 1], decision, feeds[i]))
        end
        t_stop <= D && return (; pieces, stops = [(step, t_stop)])
        remaining = t_stop - D
        t0 += D - start
        step, start = next_step(step), 0.0
        step === :press && throw(
            ArgumentError(
                "the update time $(dt) s after cycle $(position.cycle), step $(position.step), $(position.elapsed) s " *
                    "lies beyond the end of the cycle",
            ),
        )
    end
    return
end

"""
    up_to_stop(segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}, stops::AbstractVector{<:Tuple{Symbol, Real}}) -> Vector

The planned `segments` (`input_segments`) up to the one that ends at the single stop of
`stops`; `ArgumentError` if none does.
"""
function up_to_stop(segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}, stops::AbstractVector{<:Tuple{Symbol, Real}})
    length(stops) == 1 || throw(ArgumentError("an interval has one stop, got $(length(stops))"))
    step, t = only(stops)
    k = findfirst(s -> s[2].step === step && s[1] == t, segments)
    k === nothing && throw(ArgumentError("no planned segment ends at the stop, step $step, $t s"))
    return segments[1:k]
end

"""
    interval_ends(plant_model::CycleModel, controller_model::CycleModel, state::PlantState, position::CyclePosition, pieces::AbstractVector{<:InputPiece}, stops::AbstractVector{<:Tuple{Symbol, Real}}) -> NamedTuple

Both ends of one interval from the saved plant `state` at `position` (decision 2; D034):
`plant_state`, the state itself advanced on `plant_model` through `input_segments` of
`pieces` with the update-time `stops` (D012), up to the stop; `plant`, its bed restricted
onto the controller's cells (`restrict_state`); and `controller`, the bed of
`sigma_point_job` on `controller_model` from `to_unconstrained` of the restricted saved
state, through the controller's segments of the same pieces and stops, up to the stop, as
the filter propagates a sigma point. The errors of `input_segments`, `advance_segments`
and `sigma_point_job`.
"""
function interval_ends(
        plant_model::CycleModel, controller_model::CycleModel, state::PlantState, position::CyclePosition,
        pieces::AbstractVector{<:InputPiece}, stops::AbstractVector{<:Tuple{Symbol, Real}},
    )
    plant_segments = up_to_stop(input_segments(plant_model, position, pieces, stops), stops)
    plant_state, _, _ = advance_segments(plant_model, state, position, plant_segments)
    plant = restrict_state(controller_model, plant_state).bed
    z0 = to_unconstrained(restrict_state(controller_model, state).bed)
    controller_segments = up_to_stop(input_segments(controller_model, position, pieces, stops), stops)
    controller = sigma_point_job(controller_model, 1, z0, position, controller_segments, nothing).state.bed
    return (; plant, controller, plant_state)
end

"""
    departure_key(config::AbstractDict) -> Dict{String, Float64}

The mismatch draw of a run config: its `[departures]` factors but the operating ones, by
their flat names (`"isotherm.b_0.CO2"`, as a training run list writes them).
"""
function departure_key(config::AbstractDict)
    changes = TRAINING.config_departures(config)
    return Dict{String, Float64}(join(string.(first(c)), ".") => last(c) for c in changes if first(first(c)) !== :operating)
end

"""
    run_config(root::AbstractString, id::AbstractString) -> Dict{String, Any}

The parsed config.toml of the run `id` in the results `root`; `ArgumentError` naming the
run if it is not there.
"""
function run_config(root::AbstractString, id::AbstractString)
    path = joinpath(root, id, "config.toml")
    isfile(path) || throw(ArgumentError("run $id: no run directory with a config.toml in the results root $(repr(root))"))
    return TOML.parsefile(path)
end

"""
    select_runs(pool::AbstractVector{<:AbstractString}, exclude::AbstractVector{<:AbstractString}, level::AbstractString, run_list::AbstractString, design::AbstractString, root::AbstractString) -> Vector{NamedTuple}

Per run ID of `pool` (directories in the results `root`) `(; run_id, directory, plant,
level, used, reason)`: its plant, the plant of the run list at `run_list` whose departures
equal the run's mismatch draw (`departure_key`, operating entries aside), and that plant's
level in the design at `design` (`[[plants]]` name and level); `used` if the level is
`level` and its draw is none of the draws of the runs `exclude` (recognised by their
departures, not their names); `reason` otherwise. `ArgumentError` naming the cause: a run
of `exclude` named in `pool`; a run of `exclude` whose draw is no plant of the run list
(it would exclude nothing); a run without a run directory, without an `end_time`, or
whose draw is no plant of the run list; a plant without a level; no run left to use at
`level`. Decision 2; the January rule (per level, never on an evaluated draw).
"""
function select_runs(
        pool::AbstractVector{<:AbstractString}, exclude::AbstractVector{<:AbstractString}, level::AbstractString,
        run_list::AbstractString, design::AbstractString, root::AbstractString,
    )
    for id in pool
        id in exclude && throw(ArgumentError("run $id is in the pool of training runs and in exclude_draws_of; a gate draw's run is never a noise sample"))
    end
    plants = [(String(p["name"]), Dict{String, Float64}(k => Float64(v) for (k, v) in p["departures"])) for p in TOML.parsefile(run_list)["plants"]]
    levels = Dict(String(p["name"]) => String(p["level"]) for p in TOML.parsefile(design)["plants"] if haskey(p, "level"))
    excluded = [(id, departure_key(run_config(root, id))) for id in exclude]
    for (id, key) in excluded
        any(p -> p[2] == key, plants) ||
            throw(ArgumentError("run $id of exclude_draws_of: its departures $(key) are no plant of the run list $(repr(run_list)), so it would exclude nothing"))
    end
    runs = NamedTuple[]
    for id in pool
        directory = joinpath(root, id)
        config = run_config(root, id)
        provenance = joinpath(directory, "provenance.toml")
        isfile(provenance) && haskey(TOML.parsefile(provenance), "end_time") ||
            throw(ArgumentError("run $id has no end_time in its provenance.toml; an incomplete run is not sampled"))
        key = departure_key(config)
        k = findfirst(p -> p[2] == key, plants)
        k === nothing && throw(ArgumentError("run $id: its departures $(key) are no plant of the run list $(repr(run_list))"))
        plant = plants[k][1]
        haskey(levels, plant) || throw(ArgumentError("plant $plant of run $id has no level in the design $(repr(design))"))
        plant_level = levels[plant]
        e = findfirst(x -> x[2] == key, excluded)
        reason = e !== nothing ? "excluded: the mismatch draw of run $(excluded[e][1])" :
            plant_level != level ? "level $plant_level, not $level" : ""
        push!(runs, (; run_id = String(id), directory, plant, level = plant_level, used = isempty(reason), reason))
    end
    any(r -> r.used, runs) || throw(ArgumentError("no training run of the pool is left at level $(repr(level)) after the exclusions"))
    return runs
end

"""
    check_source_draw(source_run::AbstractString, runs::AbstractVector{<:NamedTuple}, root::AbstractString) -> Nothing

`ArgumentError` naming the run if a used training run of `runs` (`select_runs`) has the
mismatch draw of the source run `source_run` (the gate's draw, `departure_key`), read in
the results `root`: the gate draw is never a noise sample (decision 2).
"""
function check_source_draw(source_run::AbstractString, runs::AbstractVector{<:NamedTuple}, root::AbstractString)
    key = departure_key(run_config(root, source_run))
    for r in runs
        r.used && departure_key(run_config(root, r.run_id)) == key && throw(
            ArgumentError("run $(r.run_id) has the mismatch draw of source_run $source_run (the gate's) and would be sampled; add the source run to exclude_draws_of"),
        )
    end
    return nothing
end

"""
    largest_remainder(n::Integer, durations::AbstractVector{<:Real}) -> Vector{Int}

`n` samples allocated over the steps in proportion to their `durations` (s): each its
floor of n d_s / Σ d, the rest one each to the largest remainders, ties to the earlier
step (open point 4).
"""
function largest_remainder(n::Integer, durations::AbstractVector{<:Real})
    quota = [n * d / sum(durations) for d in durations]
    counts = floor.(Int, quota)
    order = sortperm(quota .- counts; rev = true, alg = MergeSort)
    for s in order[1:(n - sum(counts))]
        counts[s] += 1
    end
    return counts
end

"""
    sample_points(run::NamedTuple, controller_numerics::NamedTuple) -> NamedTuple

The candidate samples of a training `run` (`select_runs`): every recorded point of its
points.csv with a saved state (states_index.csv) after its warm-up cycles but the cycle
ends (the next cycle's start), whose position lies on the step grids of both the run's
plant numerics and `controller_numerics` (`max_dt`, `first_dt`, `min_dt`, s), where both
sides' segments can start; as `(; run_id, plant, cycle, point, label, step, elapsed,
t_run)`. Also the run's step `durations` (s, press, ads, bd, evac, its operating
parameters with its operating departures).
"""
function sample_points(run::NamedTuple, controller_numerics::NamedTuple)
    config = TOML.parsefile(joinpath(run.directory, "config.toml"))
    numerics = TRAINING.config_table(config, "numerics")
    real = (name::AbstractString) -> TRAINING.positive_real(numerics, name, "s"; table_name = "numerics")
    plant_grid = (; max_dt = real("max_dt"), first_dt = real("first_dt"), min_dt = real("min_dt"))
    warmup = TRAINING.config_table(config, "run")["warmup_cycles"]
    operating_only = filter(c -> first(first(c)) === :operating, TRAINING.config_departures(config))
    o = first(apply_departures(TRAINING.case_parameters(config), operating_only)).operating
    durations = [o.t_press, o.t_ads, o.t_bd, o.t_evac]
    saved = Set((row["cycle"], row["point"]) for row in TRAINING.csv_rows(joinpath(run.directory, "states_index.csv")))
    on_grids = (t::Real) -> on_step_grid(t; plant_grid...) &&
        on_step_grid(t; controller_numerics.max_dt, controller_numerics.first_dt, controller_numerics.min_dt)
    points = NamedTuple[]
    for row in TRAINING.csv_rows(joinpath(run.directory, "points.csv"))
        cycle = parse(Int, row["cycle"])
        cycle > warmup && row["label"] != "cycle_end" && (row["cycle"], row["point"]) in saved || continue
        elapsed = parse(Float64, row["elapsed_s"])
        on_grids(elapsed) || continue
        push!(
            points, (;
                run_id = run.run_id, plant = run.plant, cycle, point = parse(Int, row["point"]), label = String(row["label"]),
                step = Symbol(row["step"]), elapsed, t_run = parse(Float64, row["t_run_s"]),
            ),
        )
    end
    return (; points, durations)
end

"""
    draw_samples(rng::StableRNG, runs::AbstractVector{<:NamedTuple}, samples_per_draw::Integer, controller_numerics::NamedTuple) -> NamedTuple

The samples for Q (open point 4): per plant (mismatch draw) of the used `runs`
(`select_runs`), in name order, `samples_per_draw` samples stratified by step, allocated
in proportion to each step's share of the cycle (`largest_remainder` of the plant's step
durations, which every run of the plant must share), each step's drawn without
replacement from the candidates of all the plant's runs (`sample_points`, in run, cycle
and point order) with `rng` (a partial Fisher-Yates shuffle) and kept in candidate order.
Returns `(; samples, counts)`, counts `(; plant, step, available, drawn)` per plant and
step. `ArgumentError` naming the plant: no samples left after the warm-up (and the grids);
fewer candidates of a step than its allocation; runs of one plant with different step
durations.

The candidates are the saved states only. A training run saves, outside adsorption, only
the states at step starts (cycle_start for pressurisation, ads_end for blowdown, bd_end
for evacuation), so every pressurisation, blowdown and evacuation sample is the first
interval after its valve switch, not a time within the step; adsorption has its decision
and recording points as well. The per-step statistics (q_by_step.csv) show the effect.
"""
function draw_samples(rng::StableRNG, runs::AbstractVector{<:NamedTuple}, samples_per_draw::Integer, controller_numerics::NamedTuple)
    used = sort!(filter(r -> r.used, collect(runs)); by = r -> r.run_id)
    samples, counts = NamedTuple[], NamedTuple[]
    for plant in sort!(unique(r.plant for r in used))
        candidates = [NamedTuple[] for _ in CYCLE_STEPS]
        durations = nothing
        for run in filter(r -> r.plant == plant, used)
            found = sample_points(run, controller_numerics)
            durations === nothing && (durations = found.durations)
            found.durations == durations || throw(
                ArgumentError("the runs of plant $plant differ in their step durations ($(found.durations) s in run $(run.run_id), $durations s before)"),
            )
            for point in found.points
                push!(candidates[step_index(point.step)], point)
            end
        end
        available = length.(candidates)
        sum(available) > 0 || throw(
            ArgumentError("no samples are left of plant $plant after the warm-up cycles (and the step grids) in its runs"),
        )
        allocation = largest_remainder(samples_per_draw, durations)
        for (s, step) in enumerate(CYCLE_STEPS)
            allocation[s] <= available[s] || throw(
                ArgumentError("plant $plant has $(available[s]) samples in step $step, fewer than the $(allocation[s]) its share of the cycle needs"),
            )
            m, k = available[s], allocation[s]
            order = collect(1:m)
            for i in 1:k
                j = rand(rng, i:m)
                order[i], order[j] = order[j], order[i]
            end
            append!(samples, candidates[s][sort!(order[1:k])])
            push!(counts, (; plant, step, available = m, drawn = k))
        end
    end
    return (; samples, counts)
end

"""
    mismatch_error(set::MeasurementSet, state::PlantState, N_c::Integer, column::ColumnParameters, R::Real, step::Symbol, feed::FeedInput) -> NamedTuple

The grid mismatch of the filter signals of `set` at the plant `state` (open point 10 (a);
D035): `error`, the plant's `measure` (with its devices) less the filter's observation,
`measure` of the state restricted onto `N_c` cells (`restrict_state` with `column` and
`R`, J mol⁻¹ K⁻¹) without devices, in `step` under `feed`, each in its signal's SI unit;
and `compared`, true where both flag the signal available (an outlet fraction only
where the plant has outflow). NaN entries are not compared.
"""
function mismatch_error(
        set::MeasurementSet, state::PlantState, N_c::Integer, column::ColumnParameters, R::Real, step::Symbol, feed::FeedInput,
    )
    rows = filter_rows(set)
    plant = measure(set, state, step, feed)
    mapped = PlantState(restrict_state(state, N_c, column, R).bed)
    observed = measure(set, mapped, step, feed)
    error = plant.values[rows] .- observed.values[rows]
    compared = plant.available[rows] .& observed.available[rows]
    return (; error, compared)
end

"""
    mismatch_statistic(errors::AbstractVector{<:AbstractVector{<:Real}}, compared::AbstractVector{<:AbstractVector{Bool}}) -> NamedTuple

Per signal, `second_moment`, the mean of the squared `errors` over the samples where
`compared` (signal unit squared; NaN if none), and `count`, their number. D035.
"""
function mismatch_statistic(errors::AbstractVector{<:AbstractVector{<:Real}}, compared::AbstractVector{<:AbstractVector{Bool}})
    m = length(first(errors))
    second_moment, count = Float64[], Int[]
    for i in 1:m
        values = [e[i] for (e, c) in zip(errors, compared) if c[i]]
        push!(count, length(values))
        push!(second_moment, isempty(values) ? NaN : sum(abs2, values) / length(values))
    end
    return (; second_moment, count)
end

"""
    read_fig3(path::AbstractString) -> NamedTuple

The instrument file at `path` (docs/sources/krishnamurthy2014_fig3.toml):
`(; instruments, signals, checked_by_user, bibkey, source)`, `instruments` by id, each
`(; id, accuracy, accuracy_unit, span, span_unit, figure)` as written, `signals` the
signal type → instrument id map as written. `ArgumentError` naming the entry: an unknown
entry; an `accuracy_to_sd` that does not begin with the rule `accuracy_sd` implements
(`ACCURACY_RULE`); no `checked_by_user` line (an empty one is read; the user fills it); an instrument
without an id, a positive finite accuracy, a known accuracy unit (`FIG3_ACCURACY_UNITS`),
a two-number span in a known unit (`FIG3_SPAN_UNITS`) or a figure reference; a signal
mapped to an id that is neither an instrument nor "UNCLEAR".
"""
function read_fig3(path::AbstractString)
    parsed = TOML.parsefile(path)
    TRAINING.check_known_entries(parsed, FIG3_TOP_ENTRIES; table_name = "fig3 file")
    rule = get(parsed, "accuracy_to_sd", nothing)
    rule isa AbstractString && startswith(rule, ACCURACY_RULE) || throw(
        ArgumentError("$(repr(path)): accuracy_to_sd = $(repr(rule)) is not the rule the script implements, \"$ACCURACY_RULE\""),
    )
    haskey(parsed, "checked_by_user") && parsed["checked_by_user"] isa AbstractString ||
        throw(ArgumentError("$(repr(path)) has no checked_by_user line for the user's check of the transcription"))
    instruments = Dict{String, NamedTuple}()
    for (k, entry) in enumerate(get(parsed, "instruments", Any[]))
        id = get(entry, "id", nothing)
        id isa AbstractString || throw(ArgumentError("$(repr(path)): instrument $k has no id"))
        TRAINING.check_known_entries(entry, FIG3_INSTRUMENT_ENTRIES; table_name = "instrument $id")
        accuracy = get(entry, "accuracy", nothing)
        accuracy isa Real && isfinite(accuracy) && accuracy > 0 ||
            throw(ArgumentError("instrument $id: accuracy must be a positive finite number, got $(repr(accuracy))"))
        unit = get(entry, "accuracy_unit", nothing)
        unit in FIG3_ACCURACY_UNITS ||
            throw(ArgumentError("instrument $id: unknown accuracy_unit $(repr(unit)); the units are $(join(FIG3_ACCURACY_UNITS, ", "))"))
        span = get(entry, "span", nothing)
        span isa AbstractVector && length(span) == 2 && all(x -> x isa Real, span) && span[2] > span[1] ||
            throw(ArgumentError("instrument $id: span must be two increasing numbers, got $(repr(span))"))
        span_unit = get(entry, "span_unit", nothing)
        span_unit isa AbstractString && haskey(FIG3_SPAN_UNITS, Symbol(span_unit)) ||
            throw(ArgumentError("instrument $id: unknown span_unit $(repr(span_unit)); the units are $(join(keys(FIG3_SPAN_UNITS), ", "))"))
        figure = get(entry, "figure", nothing)
        figure isa AbstractString && !isempty(figure) ||
            throw(ArgumentError("instrument $id has no figure reference (the figure, row and page it is read from)"))
        instruments[id] = (; id = String(id), accuracy = Float64(accuracy), accuracy_unit = String(unit), span = Float64.(span), span_unit = String(span_unit), figure = String(figure))
    end
    signals = Dict{String, String}()
    for (name, value) in get(parsed, "signals", Dict{String, Any}())
        endswith(name, "_candidates") && continue
        value isa AbstractString && (value == "UNCLEAR" || haskey(instruments, value)) ||
            throw(ArgumentError("signal type $name is mapped to $(repr(value)), neither an instrument id nor \"UNCLEAR\""))
        signals[name] = value
    end
    return (;
        instruments, signals, checked_by_user = String(parsed["checked_by_user"]), bibkey = String(get(parsed, "bibkey", "")),
        source = String(get(parsed, "source", "")),
    )
end

"""
    signal_type(signal::AbstractString) -> String

The type of a filter signal name: `y_out_L`, `y_out_0`, or the quantity before `@` (`P`,
`T`, `T_w`).
"""
signal_type(signal::AbstractString) = occursin('@', signal) ? String(first(split(signal, '@'))) : String(signal)

"""
    accuracy_sd(fig3::NamedTuple, signal::AbstractString) -> Float64

The standard deviation of the filter `signal` (its SI unit) from the instrument file
`fig3` (`read_fig3`): the accuracy of the instrument its type is mapped to, taken as one
standard deviation (open point 9 (a)); "% FS" as that percentage of the span's width in
the span unit, converted to SI (`FIG3_SPAN_UNITS`); a temperature accuracy (degC, K) in
K. `ArgumentError` naming the signal: its type not mapped; mapped to "UNCLEAR"; an
instrument whose span unit does not fit the signal (`SIGNAL_SPAN_UNITS`).
"""
function accuracy_sd(fig3::NamedTuple, signal::AbstractString)
    type = signal_type(signal)
    haskey(fig3.signals, type) || throw(ArgumentError("the instrument file maps no instrument to the signal type $type (signal $signal)"))
    id = fig3.signals[type]
    id == "UNCLEAR" && throw(
        ArgumentError("signal $signal: its instrument is UNCLEAR in the instrument file (the user chooses it; the script does not)"),
    )
    instrument = fig3.instruments[id]
    instrument.span_unit in SIGNAL_SPAN_UNITS[Symbol(type)] ||
        throw(ArgumentError("signal $signal is mapped to instrument $id with span unit $(instrument.span_unit), not a unit of this signal"))
    factor = FIG3_SPAN_UNITS[Symbol(instrument.span_unit)]
    instrument.accuracy_unit == "percent_full_scale" &&
        return instrument.accuracy / 100 * (instrument.span[2] - instrument.span[1]) * factor
    type in ("T", "T_w") || throw(ArgumentError("signal $signal: an accuracy in $(instrument.accuracy_unit) is a temperature's"))
    return instrument.accuracy
end

"""
    measurement_noise(fig3::NamedTuple, set::MeasurementSet, mismatch::AbstractVector{<:Real}) -> Vector{Float64}

The diagonal of R_n over the filter signals of `set` (`filter_signals`, their SI units
squared): per signal the square of its accuracy as one standard deviation
(`accuracy_sd`) plus its grid-mismatch second moment `mismatch` (`mismatch_statistic`).
`ArgumentError` naming the signal: a mismatch that is not a finite non-negative number
(none compared), and those of `accuracy_sd`. Decision 3; open points 9 (a), 10 (a); D035.
"""
function measurement_noise(fig3::NamedTuple, set::MeasurementSet, mismatch::AbstractVector{<:Real})
    signals = filter_signals(set)
    length(mismatch) == length(signals) ||
        throw(ArgumentError("$(length(mismatch)) mismatch values for the $(length(signals)) filter signals $(join(signals, ", "))"))
    R_n = Float64[]
    for (signal, m) in zip(signals, mismatch)
        sd = accuracy_sd(fig3, signal)
        isfinite(m) && m >= 0 || throw(ArgumentError("signal $signal: no grid mismatch measured (got $m); no sample compared it"))
        push!(R_n, sd^2 + m)
    end
    return R_n
end

"""
    noise_settings(config::AbstractDict, root::AbstractString, repository::AbstractString) -> NamedTuple

The checked noise config (`NOISE_TOP_ENTRIES`, `NOISE_TABLES`; unknown entries refused
first): `seed`; `loop`, the closed-loop settings of `closed_loop_config` (relative to
`repository`, estimator kind "ukf"), whose controller is the one measured; `interval`, its
update interval update_every × sampling_interval (s), never typed; `source`, the source
run's directory in the results `root` (`check_source_run`: complete and of the gate's run
setup); `fig3`, the instrument file (`read_fig3`, its path relative to `repository`), refused while its
`checked_by_user` is empty or blank (the user's decision of 28 Dec 2026);
`set`, the gate's `MeasurementSet` (the fractions times the controller column's L, m,
with the closed-loop config's sampling interval), checked against the controller grid
(`check_controller_positions`); `T_w_variance` (K²); `samples_per_draw`; and the
`[training]` entries, the run list and design paths relative to `repository`.
`ArgumentError` naming the table, entry and value; the source run is checked last, after
every entry of the config and the files it names.
"""
function noise_settings(config::AbstractDict, root::AbstractString, repository::AbstractString)
    TRAINING.check_known_entries(config, NOISE_TOP_ENTRIES; table_name = "config")
    tables = Dict(String(name) => TRAINING.exact_table(config, String(name), entries) for (name, entries) in pairs(NOISE_TABLES))
    seed = config_seed(config)
    text = (name::AbstractString) -> begin
        value = get(config, name, nothing)
        value isa AbstractString && !isempty(value) || throw(ArgumentError("[config] $name must be a non-empty string, got $(repr(value))"))
        String(value)
    end
    measurements, p0, q, training = tables["measurements"], tables["p0"], tables["q"], tables["training"]
    T_w_variance = TRAINING.positive_real(p0, "T_w_variance", "K^2"; table_name = "p0")
    samples_per_draw = TRAINING.positive_integer(q, "samples_per_draw"; table_name = "q")
    fractions = Dict(
        name => TRAINING.real_list(measurements, name, "1 (of L)"; table_name = "measurements") for name in ("T_fractions", "P_fractions")
    )
    for (name, values) in fractions
        all(f -> 0 <= f <= 1, values) || throw(ArgumentError("[measurements] $name must lie in [0, 1] (fractions of L), got $values"))
    end
    wall = TRAINING.boolean_entry(measurements, "wall"; table_name = "measurements")
    ids = (name::AbstractString) -> begin
        value = training[name]
        value isa AbstractVector && all(v -> v isa AbstractString, value) && allunique(value) ||
            throw(ArgumentError("[training] $name must be an array of distinct run IDs, got $(repr(value))"))
        String[String(v) for v in value]
    end
    level = training["level"]
    level isa AbstractString || throw(ArgumentError("[training] level must be a string, got $(repr(level))"))
    file = (name::AbstractString, value::Any) -> begin
        value isa AbstractString && isfile(joinpath(repository, value)) || throw(ArgumentError("$name = $(repr(value)) is not a file"))
        joinpath(repository, value)
    end
    fig3_file = file("fig3", get(config, "fig3", nothing))
    fig3 = read_fig3(fig3_file)
    isempty(strip(fig3.checked_by_user)) && throw(
        ArgumentError("the instrument file $(repr(fig3_file)) has an empty checked_by_user: the noise run needs the user's check of its transcription (UF47)"),
    )
    run_list, design = file("[training] run_list", training["run_list"]), file("[training] design", training["design"])
    exclude, runs = ids("exclude_draws_of"), ids("runs")
    gate_path = text("closed_loop_config")
    gate = TOML.parsefile(file("closed_loop_config", gate_path))
    loop = LOOP.closed_loop_settings(gate)
    loop.estimator === :ukf || throw(ArgumentError("closed_loop_config $gate_path has [estimator] kind $(loop.estimator), not \"ukf\""))
    sampling_interval = loop.training.measurements.sampling_interval
    interval = loop.ukf.update_every * sampling_interval
    L = loop.p_controller.column.L
    set = MeasurementSet(;
        L, T_positions = fractions["T_fractions"] .* L, P_positions = fractions["P_fractions"] .* L, wall, sampling_interval,
    )
    LOOP.check_controller_positions(set, loop.controller_numerics.ncells)
    source_run = text("source_run")
    source = check_source_run(root, source_run, gate, gate_path)
    return (;
        seed, source_run, source, closed_loop_config = gate_path, loop, fig3_path = String(config["fig3"]), fig3, set,
        T_w_variance, interval, samples_per_draw, run_list, design, level = String(level), exclude, runs,
    )
end

"""
    stop_feed(pieces::AbstractVector{<:InputPiece}, stop::Tuple{Symbol, Real}) -> FeedInput

The feed in force at the `stop` (step, step-local s): that of the first piece of its step
that holds it.
"""
function stop_feed(pieces::AbstractVector{<:InputPiece}, stop::Tuple{Symbol, Real})
    step, t = stop
    return pieces[findfirst(p -> p.step === step && p.t_start <= t <= p.t_end, pieces)].feed
end

"""
    run_inputs(run_id::AbstractString, directory::AbstractString, controller_model::CycleModel) -> NamedTuple

What the samples of one training run need: its plant model (`training_model`), regenerated
feed, committed decision per cycle (cycles.csv), saved-state index by (cycle, point) and
cell count. `ArgumentError` naming the run if its step durations t_press, t_bd and t_evac
differ from the controller model's, so that the two sides' steps would not end together.
"""
function run_inputs(run_id::AbstractString, directory::AbstractString, controller_model::CycleModel)
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    settings = TRAINING.mpc_training_settings(config)
    o, c = settings.p.operating, controller_model.p.operating
    (o.t_press, o.t_bd, o.t_evac) == (c.t_press, c.t_bd, c.t_evac) || throw(
        ArgumentError("run $run_id: its step durations (t_press, t_bd, t_evac) = $((o.t_press, o.t_bd, o.t_evac)) s differ from the controller's $((c.t_press, c.t_bd, c.t_evac)) s"),
    )
    decisions = Dict(
        parse(Int, row["cycle"]) => CycleDecision(parse(Float64, row["t_ads_committed_s"]), parse(Float64, row["P_I_committed_Pa"]))
            for row in TRAINING.csv_rows(joinpath(directory, "cycles.csv"))
    )
    index = Dict(
        (parse(Int, row["cycle"]), parse(Int, row["point"])) => (row["file"], parse(Int, row["record"]))
            for row in TRAINING.csv_rows(joinpath(directory, "states_index.csv"))
    )
    return (; model = TRAINING.training_model(settings), feed = regenerated_feed(config), decisions, index, ncells = settings.ncells, operating = o)
end

"""
    block_rows(values::AbstractVector...) -> Vector{String}

The CSV lines of the six blocks of the transformed variables: block number, name and unit,
then the entries of `values` at that block.
"""
function block_rows(values::AbstractVector...)
    return [TRAINING.csv_line(Any[k, TRANSFORMED_VARIABLES.names[k], TRANSFORMED_VARIABLES.units[k], (v[k] for v in values)...]) for k in 1:6]
end

"""
    plan_sample(sample::NamedTuple, inputs::NamedTuple, dt::Real) -> NamedTuple

What one drawn `sample` (`draw_samples`) needs, from its run's `inputs` (`run_inputs`),
before anything is simulated: `file` and `record` of its saved state, its `position` and
`planned`, the `interval_pieces` of the interval `dt` (s) under the cycle's committed
decision. `ArgumentError` naming the run, cycle and point: no saved state at the point;
no committed decision of the cycle; and those of `interval_pieces`.
"""
function plan_sample(sample::NamedTuple, inputs::NamedTuple, dt::Real)
    key = (sample.cycle, sample.point)
    haskey(inputs.index, key) ||
        throw(ArgumentError("run $(sample.run_id): no saved state at cycle $(sample.cycle), point $(sample.point) in its states_index.csv"))
    haskey(inputs.decisions, sample.cycle) ||
        throw(ArgumentError("run $(sample.run_id): no committed decision of cycle $(sample.cycle) in its cycles.csv"))
    file, record = inputs.index[key]
    position = CyclePosition(sample.cycle, sample.step, sample.elapsed)
    planned = interval_pieces(inputs.feed, sample.t_run, position, inputs.decisions[sample.cycle], inputs.operating, dt)
    return (; file, record, position, planned)
end

"""
    step_statistics(errors::AbstractVector{<:AbstractVector{<:Real}}, steps::AbstractVector{Symbol}, N::Integer, dt::Real) -> Vector{NamedTuple}

Per cycle step with samples (`CYCLE_STEPS` order), `(; step, samples, statistic)`, the
`q_statistic` of the `errors` whose sample started in that step (`steps`, one per error).
A diagnostic of D034: outside adsorption the samples are step starts only (`draw_samples`).
"""
function step_statistics(errors::AbstractVector{<:AbstractVector{<:Real}}, steps::AbstractVector{Symbol}, N::Integer, dt::Real)
    length(errors) == length(steps) || throw(ArgumentError("$(length(errors)) errors for $(length(steps)) steps"))
    result = NamedTuple[]
    for step in CYCLE_STEPS
        chosen = errors[steps .=== step]
        isempty(chosen) && continue
        push!(result, (; step, samples = length(chosen), statistic = q_statistic(chosen, N, dt)))
    end
    return result
end

"""
    matrix_csv(M::AbstractMatrix{<:Real}, labels::AbstractVector{<:AbstractString}) -> String

The CSV text of the square matrix `M` with its row and column `labels`.
"""
function matrix_csv(M::AbstractMatrix{<:Real}, labels::AbstractVector{<:AbstractString})
    return TRAINING.csv_header(["variable"; labels]) * join(TRAINING.csv_line(Any[labels[i], M[i, :]...]) for i in axes(M, 1))
end

"""
    main(config_path::AbstractString) -> String

One noise measurement from the config at `config_path` (`noise_settings`), into a new run
directory in the results root, which is also where the source and training runs are read;
returns the directory. Before the run directory is made: every check of the config, the
run selection (`select_runs`, `check_source_draw`), the draw, every instrument of the
filter signals (`accuracy_sd`), P0 (positive blocks) and, per sample, its run's inputs
and its interval (`plan_sample`). Writes, Q first, so that a refusal of R_n keeps them:
- `q.csv` (rate, mean, SD, largest cell), `q_by_step.csv` (`step_statistics`),
  `q_samples.csv` (per sample its run, point, update time and per-block second moment),
  `q_covariance.csv` (`q_covariance`, about the mean) with `q_eigenvalues.csv`
  (ascending), and `q_moment_matrix.csv` (`q_moment_matrix`, about zero), diagnostics;
  `q_fallback.csv` (`fallback_rate_blocks`, the controller's cycle duration; T_w not
  given); `p0.csv`, `start_gap.csv`; `sample_counts.csv`, `runs.csv` (`select_runs`);
- `mismatch.csv` and `noise.toml`: `[P0] blocks` (`p0_blocks` of the source's start
  gap), `[R_v_rate] measured` (`q_statistic` rate) and `fallback` (five blocks;
  `fallback_T_w` says the T_w block is not given), `[R_n] signals` and `values`
  (`measurement_noise`), with the source run, the closed-loop config, the instrument file
  and its check line;
- `timing.csv` (wall time per sample, s) and `load_timing.toml`.
Per sample: the saved state at its position, the interval of the closed-loop config's
update interval under the cycle's committed decision and the regenerated feed, both ends
(`interval_ends`), the error (`q_error`) and, at the update time, the grid mismatch of the
plant end (`mismatch_error`, the step and feed in force there). D034; D035.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    root, repository = results_root(), package_root()
    settings = noise_settings(config, root, repository)
    TRAINING.apply_execution(config)
    (; loop, set, fig3) = settings
    controller_model = LOOP.controller_model(loop)
    signals = filter_signals(set)
    foreach(signal -> accuracy_sd(fig3, signal), signals)
    runs = select_runs(settings.runs, settings.exclude, settings.level, settings.run_list, settings.design, root)
    check_source_draw(settings.source_run, runs, root)
    rng = StableRNG(settings.seed)
    drawn = draw_samples(rng, runs, settings.samples_per_draw, loop.controller_numerics)
    length(drawn.samples) >= 2 || throw(ArgumentError("$(length(drawn.samples)) samples drawn; the statistics need two or more"))
    column, R, N = controller_model.p.column, controller_model.R_M, controller_model.numerics.ncells
    # The gate's plant grid is the source's (check_source_run: same [numerics]).
    plant_profile = start_profile(joinpath(settings.source, TRAINING.MPC_NEWTON_OUTPUTS.profiles), loop.training.ncells)
    gap = start_gap(plant_profile, controller_start(settings.source, N), column, R)
    P0 = p0_blocks(gap, settings.T_w_variance)
    check_positive_blocks(P0, "P0")
    duration = cycle_duration(controller_model.p.operating)
    fallback = fallback_rate_blocks(gap, duration)
    by_id = Dict(r.run_id => r for r in runs)
    inputs = Dict(id => run_inputs(id, by_id[id].directory, controller_model) for id in unique(s.run_id for s in drawn.samples))
    plans = [plan_sample(sample, inputs[sample.run_id], settings.interval) for sample in drawn.samples]
    built = time()
    run = start_run("ukf_noise", config_path; purpose = "noise settings of the UKF gate, not a model result")
    TRAINING.write_load_timing(run, SCRIPT_START, LOADED, built)

    errors, mismatches, flags, sample_lines, timing_lines = Vector{Float64}[], Vector{Float64}[], Vector{Bool}[], String[], String[]
    for (k, (sample, plan)) in enumerate(zip(drawn.samples, plans))
        started = time()
        r = inputs[sample.run_id]
        state = read_state(joinpath(by_id[sample.run_id].directory, plan.file), plan.record, r.ncells)
        ends = interval_ends(r.model, controller_model, state, plan.position, plan.planned.pieces, plan.planned.stops)
        e = q_error(ends.plant, ends.controller)
        stop = only(plan.planned.stops)
        m = mismatch_error(set, ends.plant_state, N, column, R, first(stop), stop_feed(plan.planned.pieces, stop))
        push!(errors, e)
        push!(mismatches, m.error)
        push!(flags, m.compared)
        moments = [sum(abs2, e[((b - 1) * N + 1):(b * N)]) / N for b in 1:6]
        push!(
            sample_lines, TRAINING.csv_line(
                Any[k, sample.run_id, sample.plant, sample.cycle, sample.point, sample.label, sample.step, sample.elapsed, sample.t_run, first(stop), last(stop), moments...],
            ),
        )
        push!(timing_lines, TRAINING.csv_line(Any[k, sample.run_id, time() - started]))
    end
    write_output(run, "timing.csv", TRAINING.csv_header(["sample", "run_id", "wall_s"]) * join(timing_lines))
    q = q_statistic(errors, N, settings.interval)
    write_output(
        run, "q.csv",
        TRAINING.csv_header(["block", "name", "unit", "rate_per_s", "mean", "sd", "largest_cell_rate_per_s"]) *
            join(block_rows(q.rate, q.mean, q.sd, q.largest_cell_rate)),
    )
    by_step = step_statistics(errors, [s.step for s in drawn.samples], N, settings.interval)
    write_output(
        run, "q_by_step.csv",
        TRAINING.csv_header(["step", "samples", "block", "name", "unit", "rate_per_s", "mean", "sd", "largest_cell_rate_per_s"]) * join(
            TRAINING.csv_line(Any[s.step, s.samples, k, TRANSFORMED_VARIABLES.names[k], TRANSFORMED_VARIABLES.units[k], s.statistic.rate[k], s.statistic.mean[k], s.statistic.sd[k], s.statistic.largest_cell_rate[k]])
                for s in by_step for k in 1:6
        ),
    )
    write_output(
        run, "q_samples.csv",
        TRAINING.csv_header(
            [
                "sample", "run_id", "plant", "cycle", "point", "label", "step", "elapsed_s", "t_run_s", "stop_step", "stop_s",
                ("moment_" * replace(name, " " => "_") for name in TRANSFORMED_VARIABLES.names)...,
            ],
        ) * join(sample_lines),
    )
    labels = [replace(first(transformed_variable(i, N)), " " => "_") for i in 1:(6N)]
    C = q_covariance(errors, settings.interval)
    write_output(run, "q_covariance.csv", matrix_csv(C, labels))
    write_output(
        run, "q_eigenvalues.csv",
        TRAINING.csv_header(["index", "eigenvalue_per_s"]) * join(TRAINING.csv_line(Any[i, v]) for (i, v) in enumerate(eigvals(Symmetric(C)))),
    )
    write_output(run, "q_moment_matrix.csv", matrix_csv(q_moment_matrix(errors, settings.interval), labels))
    write_output(
        run, "q_fallback.csv",
        TRAINING.csv_header(["block", "name", "unit", "rate_per_s", "cycle_duration_s"]) *
            join(block_rows([fallback; ""], [fill(duration, 5); ""])),
    )
    largest_cell = [argmax(abs2.(view(gap, :, k))) for k in 1:5]
    write_output(
        run, "p0.csv",
        TRAINING.csv_header(["block", "name", "unit", "variance", "largest_gap", "cell"]) *
            join(block_rows(P0, [[gap[largest_cell[k], k] for k in 1:5]; ""], [largest_cell; ""])),
    )
    write_output(
        run, "start_gap.csv",
        TRAINING.csv_header(["cell", "log_P", "logit_y_CO2", "log_q_CO2", "log_q_N2", "T_K"]) *
            join(TRAINING.csv_line(Any[c, gap[c, :]...]) for c in axes(gap, 1)),
    )
    write_output(
        run, "sample_counts.csv",
        TRAINING.csv_header(["plant", "step", "available", "drawn"]) * join(TRAINING.csv_line(Any[c.plant, c.step, c.available, c.drawn]) for c in drawn.counts),
    )
    write_output(
        run, "runs.csv",
        TRAINING.csv_header(["run_id", "plant", "level", "used", "reason"]) * join(TRAINING.csv_line(Any[r.run_id, r.plant, r.level, r.used, r.reason]) for r in runs),
    )

    mismatch = mismatch_statistic(mismatches, flags)
    R_n = measurement_noise(fig3, set, mismatch.second_moment)
    units = signal_units(set)[filter_rows(set)]
    write_output(
        run, "mismatch.csv",
        TRAINING.csv_header(["signal", "unit", "accuracy_sd", "mismatch_second_moment", "compared", "R_n"]) *
            join(TRAINING.csv_line(Any[signals[i], units[i], accuracy_sd(fig3, signals[i]), mismatch.second_moment[i], mismatch.count[i], R_n[i]]) for i in eachindex(signals)),
    )
    noise = Dict{String, Any}(
        "source_run" => settings.source_run, "closed_loop_config" => settings.closed_loop_config, "fig3" => settings.fig3_path,
        "fig3_checked_by_user" => fig3.checked_by_user, "samples" => length(errors), "interval_s" => settings.interval,
        "P0" => Dict{String, Any}("blocks" => P0),
        "R_v_rate" => Dict{String, Any}(
            "measured" => q.rate, "fallback" => fallback,
            "fallback_T_w" => "not given: the T_w block has no start gap; its fallback value is the user's open choice",
        ),
        "R_n" => Dict{String, Any}("signals" => signals, "values" => R_n),
    )
    write_output(run, "noise.toml", sprint(io -> TOML.print(io, noise; sorted = true)))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/ukf_noise.jl <config.toml>")
    main(only(ARGS))
end
