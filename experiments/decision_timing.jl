# Decision timing of the closed loop (docs/plans/mpc-closed-loop-harness.md, W21b, Sec.
# 2.1): the wall time of a full decision (estimator_input, estimate, search) of the
# physics-only controller with NoCorrection at the first decision point tau = start, the
# search forced to its whole candidate budget. The config is a closed-loop config
# (closed_loop.jl's reader) plus [decision_timing]. NoCorrection reads only its inputs, so
# the observation's input pieces at tau (pressurisation, then adsorption to tau, under the
# nominal decision and the design feed) are built directly rather than by a plant run; the
# estimator starts from the controller model's own Newton steady state, as in a run. The
# first `discarded` decisions are flagged (compilation) and the statistic is the maximum
# of the `repeats` that follow. Result: t_solve.toml with t_solve = the larger of
# t_solve_launch (the launch design's [timing] t_solve) and the smallest admissible value
# at or above that maximum.
#
#     julia --project experiments/decision_timing.jl experiments/configs/decision_timing_smoke.toml
const SCRIPT_START = time()
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
const CLOSED_LOOP = Module(:DecisionTimingClosedLoop)
Base.include(CLOSED_LOOP, joinpath(@__DIR__, "closed_loop.jl"))
using CO2CaptureAdsorptionModels
using TOML: TOML
const LOADED = time()

"""
    TIMING_ENTRIES -> Tuple

The entries of `[decision_timing]`: `discarded` and `repeats` (decisions flagged for
compilation, then timed), `design` (the design file, relative to the repository, whose
`[timing] t_solve` is t_solve_launch).
"""
const TIMING_ENTRIES = ("discarded", "repeats", "design")

"""
    FORCED_MIN_MESH -> Float64

The minimum mesh size (scaled variables) of the timed searches: below any size the
budget can reach, so that the budget, not the mesh, ends every search (Sec. 2.1).
"""
const FORCED_MIN_MESH = 1.0e-12

"""
    TIMED_COLUMNS -> Vector{String}

The columns of `timed_decisions.csv`.
"""
const TIMED_COLUMNS = ["repeat", "discarded", "estimate_s", "search_s", "total_s", "candidates", "failed", "nomad_status"]

"""
    decision_timing_settings(config::AbstractDict, repository::AbstractString) -> NamedTuple

The closed-loop settings of `config` (without `[decision_timing]`), which must be the
re-planning rung with `no_correction`, and `discarded`, `repeats`, `t_solve_launch` (s, the
`[timing] t_solve` of the design file at `design` under `repository`) and `design`.
`ArgumentError` naming the entry and value otherwise, before any run directory is made.
"""
function decision_timing_settings(config::AbstractDict, repository::AbstractString)
    TRAINING = CLOSED_LOOP.TRAINING
    table = TRAINING.exact_table(config, "decision_timing", TIMING_ENTRIES)
    closed = CLOSED_LOOP.closed_loop_settings(Dict{String, Any}(k => v for (k, v) in config if k != "decision_timing"))
    closed.rung === :replanning ||
        throw(ArgumentError("[rung] kind must be \"replanning\" for the decision timing, got \"$(closed.rung)\""))
    closed.estimator === :no_correction ||
        throw(ArgumentError("[estimator] kind must be \"no_correction\" for the decision timing, got \"$(closed.estimator)\""))
    discarded = TRAINING.positive_integer(table, "discarded"; table_name = "decision_timing")
    repeats = TRAINING.positive_integer(table, "repeats"; table_name = "decision_timing")
    design = String(table["design"])
    path = joinpath(repository, design)
    isfile(path) || throw(ArgumentError("[decision_timing] design = $(repr(design)) is not a file of the repository"))
    t_solve_launch = Float64(TOML.parsefile(path)["timing"]["t_solve"])
    search = closed.controller.nomad
    search.max_evaluations % search.block_size == 0 || throw(
        ArgumentError(
            "[controller.search] max_evaluations = $(search.max_evaluations) must be a multiple of block_size = " *
                "$(search.block_size), so that every timed decision evaluates the whole budget",
        ),
    )
    return (; closed..., discarded, repeats, design, t_solve_launch)
end

"""
    admissible_t_solve(maximum_s::Real, t_solve_launch::Real, settings::NamedTuple) -> Float64

t_solve of Sec. 2.1: the larger of `t_solve_launch` (s) and the smallest value at or above
`maximum_s` (s) that is a multiple of both models' `max_dt` and passes `check_timing` with
fine = coarse = t_solve (question 2 (a')) on the plant's numerics. `ArgumentError` if the
two `max_dt` are not multiples of one another.
"""
function admissible_t_solve(maximum_s::Real, t_solve_launch::Real, settings::NamedTuple)
    plant, controller = settings.training.numerics, settings.controller_numerics
    a, b = minmax(plant.max_dt, controller.max_dt)
    ratio = b / a
    isinteger(ratio) || throw(ArgumentError("max_dt = $(plant.max_dt) s and $(controller.max_dt) s are not multiples of one another"))
    step = b
    t = step * max(1, ceil(Int, maximum_s / step))
    timing = settings.training.timing
    for _ in 1:1000
        candidate = DecisionTiming(; timing.start, coarse = t, fine = t, timing.window, t_solve = t, timing.min_gap)
        try
            check_timing(candidate; plant.max_dt, plant.first_dt, plant.min_dt)
            return Float64(max(t_solve_launch, t))
        catch exception
            exception isa ArgumentError || rethrow()
        end
        t += step
    end
    throw(ArgumentError("no admissible t_solve at or above $maximum_s s within 1000 steps of $step s"))
end

"""
    first_point_input(settings::NamedTuple, model::CycleModel) -> EstimatorInput

The input NoCorrection receives at the first decision point tau = `[timing] start`: the
pieces of pressurisation and of adsorption to tau under the nominal decision and the design
feed, at position (1, ads, tau), with no measurement, plant state or ledger.
"""
function first_point_input(settings::NamedTuple, model::CycleModel)
    p = settings.p_controller
    d, feed = nominal_decision(p), nominal_feed(p)
    tau = settings.training.timing.start
    pieces = [InputPiece(:press, 0.0, p.operating.t_press, d, feed), InputPiece(:ads, 0.0, tau, d, feed)]
    return EstimatorInput(CyclePosition(1, :ads, tau), pieces, MeasurementSeries{Float64}[], nothing, nothing)
end

"""
    main(config_path::AbstractString) -> String

The decision timing of the config at `config_path`: the controller's Newton start, then
`discarded + repeats` full decisions at tau = start, each from that start (estimate through
the first point's input, then `search_decision` on `workers` controller models with the
minimum mesh forced to `FORCED_MIN_MESH` and the seed of the run's first decision,
`decision_seed(seed, 1, 1)`); `timed_decisions.csv` and `t_solve.toml`.
Returns the run directory.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    repository = CO2CaptureAdsorptionModels.package_root()
    settings = decision_timing_settings(config, repository)
    CLOSED_LOOP.TRAINING.apply_execution(config)
    estimator_model = CLOSED_LOOP.controller_model(settings)
    c, n = settings.controller, settings.controller.nomad
    forced = NomadSettings(;
        n.max_evaluations, n.initial_frame_size, min_mesh_size = fill(FORCED_MIN_MESH, length(n.min_mesh_size)),
        n.direction_type, seed = decision_seed(CO2CaptureAdsorptionModels.config_seed(config), 1, 1), n.block_size,
    )
    controller = ControllerSettings(; c.Pu_min, c.omega, c.t_ads_nominal, c.P_I_nominal, c.t_ads_scale, c.P_I_scale, nomad = forced)
    pool = nothing
    try
        pool = WorkerPool(() -> CLOSED_LOOP.controller_model(settings), settings.workers)
        built = time()
        run = start_run("decision_timing", config_path)
        CLOSED_LOOP.TRAINING.write_load_timing(run, SCRIPT_START, LOADED, built)
        create_output(run, "timed_decisions.csv", CLOSED_LOOP.TRAINING.csv_header(TIMED_COLUMNS))
        start = CLOSED_LOOP.controller_start(run, settings, estimator_model)
        estimator = NoCorrection(estimator_model)
        position = CyclePosition(1, :press, 0.0)
        input = first_point_input(settings, estimator_model)
        tau, t_solve = input.position.elapsed, settings.training.timing.t_solve
        o = settings.p_controller.operating
        totals = Float64[]
        for repeat in 1:(settings.discarded + settings.repeats)
            began = time_ns()
            state, _ = estimate(estimator, initial_estimator_state(estimator, start, position), input)
            estimated = time_ns()
            feed = last(input.pieces).feed
            evaluate = (model::Any, d::CycleDecision) -> predicted_outcome(model, state, feed, [tau + t_solve], d)
            search = search_decision(pool, controller, evaluate, tau, t_solve, nominal_decision(settings.p_controller), settings.training.bounds, o; feed)
            searched = time_ns()
            estimate_s, search_s = (estimated - began) / 1.0e9, (searched - estimated) / 1.0e9
            discarded = repeat <= settings.discarded
            discarded || push!(totals, estimate_s + search_s)
            failed = count(r -> !r.ok, search.rows)
            append_output(
                run, "timed_decisions.csv",
                CLOSED_LOOP.TRAINING.csv_line(Any[repeat, discarded, estimate_s, search_s, estimate_s + search_s, length(search.rows), failed, search.status]),
            )
            length(search.rows) == n.max_evaluations || throw(
                ArgumentError(
                    "decision $repeat evaluated $(length(search.rows)) candidates, not the budget $(n.max_evaluations): " *
                        "the search must be forced to its whole budget",
                ),
            )
        end
        maximum_s = maximum(totals)
        result = Dict{String, Any}(
            "maximum_decision_s" => maximum_s, "t_solve_launch_s" => settings.t_solve_launch,
            "t_solve_s" => admissible_t_solve(maximum_s, settings.t_solve_launch, settings),
            "repeats" => settings.repeats, "discarded" => settings.discarded, "workers" => settings.workers,
            "julia_threads" => Threads.nthreads(), "max_evaluations" => n.max_evaluations, "block_size" => n.block_size,
            "design" => settings.design,
        )
        write_output(run, "t_solve.toml", sprint(io -> TOML.print(io, result; sorted = true)))
        finish_run(run)
        return run.directory
    finally
        pool === nothing || close(pool)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/decision_timing.jl <config.toml>")
    main(only(ARGS))
end
