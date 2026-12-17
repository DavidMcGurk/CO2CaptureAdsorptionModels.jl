# Newton route to the cyclic steady state of the haghpanah2013 cycle (X1 plan W2, Sec.
# 2.7; decision 2; D010): `Mocca.cyclic_steady_state` with the `[css]` settings of the
# config, then `confirm_cycles` plain cycles from its steady state on Newton's own steps
# and as many on the scheduled steps, and, if Newton's steps were frozen off the
# schedule, the plain cycles of question 14 (b) on the scheduled steps. Writes the same
# performance and profile rows as experiments/cycle.jl, css.csv, and the bed-end flows of
# the last cycle of performance.csv (X1 plan M26 (a), W5). Each cycle's rows are
# appended as soon as it is simulated (A2b W4).
#
#     julia --project experiments/css_cycle.jl experiments/configs/css_cycle.toml
const SCRIPT_START = time()
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))
# The Newton route itself (`newton_route`), shared with experiments/mpc_training.jl.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "newton_route.jl"))
# The optional feed node (`config_feed_node`), for the diagnostic pair of
# docs/plans/mpc-official-runs.md, Sec. 2.2.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "feed_node.jl"))
const LOADED = time()

"""
    CSS_RESULT_FILES -> Vector{String}

The outputs compared byte for byte with a kept run (`[convergence_log] kept_run`,
`write_identity`): every output that does not record time.
"""
const CSS_RESULT_FILES = ["performance.csv", "css.csv", "step_end_profiles.csv", "bed_end_flows.csv"]

# The entries of [numerics] and [css] (X1 plan W2); any other is refused.
const NUMERICS_ENTRIES = ("ncells", "max_dt", "first_dt", "keep_step_pattern", "nonlinear_tolerance")
const CSS_ENTRIES = (
    "method", "tol", "handover", "krylov", "coarse_cells", "max_cycles", "warm_start", "confirm_cycles",
    "confirm_nonlinear_tolerance", "fallback_max_cycles",
)

"""
    css_cycle_settings(config::AbstractDict) -> NamedTuple

The checked settings of a css_cycle config, without simulating anything: from
`[numerics]`, `ncells` and the solver settings `max_dt`, `first_dt` (s),
`keep_step_pattern` and `nonlinear_tolerance` (1, passed to `Mocca.cyclic_steady_state`,
which hands it to the plain hand-over cycles and Newton's cycle map, and to the fallback
cycles); and `css`, from `[css]`, as `newton_css_settings` reads it (experiments/common/
newton_route.jl). Every entry is required, and an entry of `[numerics]` or `[css]` not
listed here is refused.
"""
function css_cycle_settings(config::AbstractDict)
    numerics = config_table(config, "numerics")
    check_known_entries(numerics, NUMERICS_ENTRIES; table_name = "numerics")
    css = config_table(config, "css")
    check_known_entries(css, CSS_ENTRIES; table_name = "css")
    return (;
        ncells = positive_integer(numerics, "ncells"),
        solver_settings(numerics)...,
        css = newton_css_settings(css),
    )
end

"""
    css_cycle_feed(config::AbstractDict, p::Haghpanah2013Parameters, departures::AbstractVector) -> Union{Nothing, FeedInput}

The feed node of the config's optional `[feed_node]` (`config_feed_node`, on `p` after
the config's `departures`), or `nothing` without that table, the design feed. With the
table, a departure of `operating.v_feed` or `operating.y_feed` is refused, naming it,
since the node sets both (docs/plans/mpc-official-runs.md, Sec. 2.2).
"""
function css_cycle_feed(config::AbstractDict, p::Haghpanah2013Parameters, departures::AbstractVector)
    haskey(config, "feed_node") || return nothing
    for field in (:v_feed, :y_feed)
        any(change -> first(change) == (:operating, field), departures) &&
            throw(ArgumentError("[departures] operating.$field would change the design feed under the [feed_node] table; remove it"))
    end
    return config_feed_node(config, p)
end

"""
    main(config_path::AbstractString) -> String

Run the Newton route (`newton_route`) of the cycle set by the config at `config_path`
(`seed`; `[case]`; `[numerics]` and `[css]`, checked by `css_cycle_settings`;
`[execution]` `julia_threads`, `blas_threads`; `[departures]`; optionally
`[convergence_log]`, `convergence_log_settings`, and `[feed_node]`, `css_cycle_feed`,
which builds the cycle at that node, `cycle_process(p, feed; …)`, and passes it to the
Newton route) in a new run directory and return it.
`load_timing.toml` holds the times at which the script started, had loaded
its packages and had built the process.

The config is checked, the thread settings applied (`apply_execution`) and the process
built before the run directory is made, so an input error leaves no run directory. If a
simulation fails, the error is rethrown without `finish_run`: the outputs keep the rows
written so far, and the missing `end_time` in `provenance.toml` marks the run
incomplete.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    settings = css_cycle_settings(config)
    log_settings = convergence_log_settings(config)
    kept = kept_run_directory(log_settings)
    (; ncells, max_dt, first_dt, keep_step_pattern) = settings
    changes = config_departures(config)
    p, departures = apply_departures(case_parameters(config), changes)
    feed = css_cycle_feed(config, p, changes)
    apply_execution(config)
    process = feed === nothing ? cycle_process(p; ncells, max_dt, first_dt, keep_step_pattern) :
        cycle_process(p, feed; ncells, max_dt, first_dt, keep_step_pattern)
    built = time()

    # The model is deterministic: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("css_cycle", config_path; departures)
    write_load_timing(run, SCRIPT_START, LOADED, built)
    log = log_settings === nothing ? nothing : start_convergence_log(run, log_settings, "cycle")
    newton_route(run, process, p, settings; log, feed)
    log === nothing || finish_convergence_log(run, log)
    write_identity(run, kept, CSS_RESULT_FILES)
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/css_cycle.jl <config.toml>")
    main(only(ARGS))
end
