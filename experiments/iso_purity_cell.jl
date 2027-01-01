# Iso-purity cell (docs/plans/mpc-official-runs.md, Sec. 2.4; items 7a and 5 (B)): for one
# feed node, one model and one P_I, the smallest t_ads on a grid in the box [t_ads_low,
# t_ads_high] at which the purity of the Newton steady state (newton_route, D010) is at
# least each purity target, one or two targets in one chain (iso_purity_chain). The feed
# node is the config's [feed_node] (cycle_process at the node, D023); without it, the design
# feed. P_I and every other operating value are the row's with the config's [departures].
# Each evaluation is one Newton solve whose outputs are written with the prefix iter<k>_;
# evaluations.csv lists the evaluations and target<i>.toml summarises target i. Criterion
# M1 (Sec. 3.7): an evaluation that did not converge or whose fallback reached its cap is
# recorded and stops the cell's bisections, every target then "stopped_M1"; the run still
# finishes. Not a validation run.
#
#     julia --project experiments/iso_purity_cell.jl experiments/configs/iso_purity_cell_smoke.toml
const SCRIPT_START = time()
# Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "newton_route.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "feed_node.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "iso_purity.jl"))
const LOADED = time()

# The entries of [numerics] and [css], as experiments/nominal_retune.jl reads them, and of
# [cell] (plan Sec. 2.4); any other is refused.
const CELL_NUMERICS_ENTRIES = ("ncells", "max_dt", "first_dt", "keep_step_pattern", "nonlinear_tolerance")
const CELL_CSS_ENTRIES = (
    "method", "tol", "handover", "krylov", "coarse_cells", "max_cycles", "warm_start", "confirm_cycles",
    "confirm_nonlinear_tolerance", "fallback_max_cycles",
)
const CELL_ENTRIES = ("target_purity", "second_target_purity", "t_ads_low", "t_ads_high", "dt_resolution", "energy_series")

# The productivity basis of every productivity written (plan Sec. 2.1; M5 (a)).
const PRODUCTIVITY_BASIS = "M5 (a)"

"""
    EVALUATIONS_HEADER -> Vector{String}

Columns of evaluations.csv: the evaluation's number, the target whose bisection asked for
it (1 or 2), t_ads (s), its departure factor (1), P_I (Pa), purity, recovery (1), E_T
(J kg⁻¹), productivity (mol m⁻³ s⁻¹) and its basis, Mocca's `converged`, whether Newton's
steps were frozen, the fallback's outcome, Newton's iterations, the last cycle change (1),
the wall time of the solve (s), and whether the evaluation passes M1 (`m1_ok`).
"""
const EVALUATIONS_HEADER = [
    "evaluation", "target", "t_ads_s", "t_ads_factor", "P_I_Pa", "purity", "recovery", "E_T_J_per_kg",
    "productivity_mol_m3_s", "productivity_basis", "converged", "frozen", "fallback", "newton_iterations",
    "last_cycle_change", "wall_s", "m1_ok",
]

"""
    purity_target(table::AbstractDict, name::AbstractString) -> Float64

The entry `name` of `[cell]`, a purity target (1) strictly between 0 and 1, or an
`ArgumentError` naming it and its value.
"""
function purity_target(table::AbstractDict, name::AbstractString)
    value = get(table, name, nothing)
    (value isa Real && !(value isa Bool) && 0 < value < 1) ||
        throw(ArgumentError("[cell] $name must lie strictly between 0 and 1 (a fraction, 1), got $(repr(value))"))
    return Float64(value)
end

"""
    cell_settings(config::AbstractDict) -> NamedTuple

The checked settings of a cell config, without simulating anything: `ncells` and the
solver settings of `[numerics]` (as `css_cycle_settings` reads them), `css` from `[css]`
(`newton_css_settings`), and from `[cell]` the box's ends `t_ads_low` < `t_ads_high` (s),
its step `dt_resolution` (s), with `t_ads_high` on the grid, `steps`, the number of grid
steps, `targets`, the purity targets (1) to bisect in order, `target_purity` and, if
given as a number, `second_target_purity`, and `second_pending`, whether
`second_target_purity` is `"pending"` (plan Sec. 2.4: the first target only is bisected),
and `energy_series`, whether each evaluation writes its energy series (official-runs
tests RF4, decision 2 (a)): true or false, false when absent. Every entry but
`second_target_purity` and `energy_series` is required, and an unknown entry is refused.
"""
function cell_settings(config::AbstractDict)
    numerics = config_table(config, "numerics")
    check_known_entries(numerics, CELL_NUMERICS_ENTRIES; table_name = "numerics")
    css = config_table(config, "css")
    check_known_entries(css, CELL_CSS_ENTRIES; table_name = "css")
    cell = config_table(config, "cell")
    check_known_entries(cell, CELL_ENTRIES; table_name = "cell")
    targets = [purity_target(cell, "target_purity")]
    second = get(cell, "second_target_purity", nothing)
    second_pending = second == "pending"
    (second === nothing || second_pending) || push!(targets, purity_target(cell, "second_target_purity"))
    t_low = positive_real(cell, "t_ads_low", "s"; table_name = "cell")
    t_high = positive_real(cell, "t_ads_high", "s"; table_name = "cell")
    Δ = positive_real(cell, "dt_resolution", "s"; table_name = "cell")
    steps = grid_steps(t_low, t_high, Δ)
    energy_series = haskey(cell, "energy_series") ? boolean_entry(cell, "energy_series"; table_name = "cell") : false
    return (;
        ncells = positive_integer(numerics, "ncells"), solver_settings(numerics)..., css = newton_css_settings(css),
        targets, second_pending, t_ads_low = t_low, t_ads_high = t_high, dt_resolution = Δ, steps, energy_series,
    )
end

"""
    m1_ok(converged::Bool, fallback::AbstractString) -> Bool

Criterion M1 for one evaluation (plan Sec. 3.7): Newton's method converged (Mocca's
`converged`) and the fallback cycles of question 14 (b) did not reach their cap.
"""
m1_ok(converged::Bool, fallback::AbstractString) = converged && fallback != "cap"

"""
    iterate_outputs(k::Integer; energy_series::Bool = false) -> NamedTuple

The file names of evaluation `k`'s Newton outputs: those of `NEWTON_OUTPUTS` with the
prefix `iter<k>_`, as experiments/nominal_retune.jl writes them, and, if
`energy_series`, the optional role `energy_series` as `iter<k>_energy_series.csv`.
"""
function iterate_outputs(k::Integer; energy_series::Bool = false)
    outputs = NamedTuple{keys(NEWTON_OUTPUTS)}(Tuple("iter$(k)_$name" for name in values(NEWTON_OUTPUTS)))
    return energy_series ? merge(outputs, (; energy_series = "iter$(k)_energy_series.csv")) : outputs
end

"""
    steady_row(path::AbstractString, frozen::Bool) -> Dict{String, Float64}

The steady-state row of a Newton route's performance.csv at `path`, as
experiments/nominal_retune.jl's `performance_row` reads it: cycle 0, Newton's steady
cycle, unless the steps were `frozen`, then the last row, the last fallback cycle
(question 14 (b)).
"""
function steady_row(path::AbstractString, frozen::Bool)
    lines = readlines(path)
    header = split(first(lines), ',')
    rows = [split(line, ',') for line in lines[2:end]]
    row = frozen ? last(rows) : only(r for r in rows if r[1] == "0")
    return Dict(String(name) => parse(Float64, field) for (name, field) in zip(header, row))
end

"""
    cell_process(p::Haghpanah2013Parameters, feed::Union{Nothing, FeedInput}, settings::NamedTuple) -> Mocca.Process

The cycle of `p` with the settings' `ncells`, `max_dt`, `first_dt` (s) and
`keep_step_pattern`: `cycle_process(p, feed; …)` at a feed node, `cycle_process(p; …)`
at the design feed (`feed === nothing`).
"""
function cell_process(p::Haghpanah2013Parameters, feed::Union{Nothing, FeedInput}, settings::NamedTuple)
    (; ncells, max_dt, first_dt, keep_step_pattern) = settings
    feed === nothing && return cycle_process(p; ncells, max_dt, first_dt, keep_step_pattern)
    return cycle_process(p, feed; ncells, max_dt, first_dt, keep_step_pattern)
end

"""
    evaluate_cell(run::CO2CaptureAdsorptionModels.Run, settings::NamedTuple, p_row::Haghpanah2013Parameters, departures::AbstractVector, feed::Union{Nothing, FeedInput}, t_ads::Real, k::Integer) -> NamedTuple

Evaluation `k` at `t_ads` (s): the row `p_row` with the config's `departures` and the
departure `operating.t_ads` = `t_ads` over the row's t_ads, at the feed node `feed` (or
the design feed), solved by `newton_route` with that `feed` into the run's files
`iter<k>_*`, the energy series among them if the settings' `energy_series`. Returns the factor, P_I (Pa), the applied departures, the steady state's
purity, recovery, E_T (J kg⁻¹) and productivity (mol m⁻³ s⁻¹, basis M5 (a)), Newton's
outcome and `m1`, whether it passes M1 (`m1_ok`).
"""
function evaluate_cell(
        run::CO2CaptureAdsorptionModels.Run, settings::NamedTuple, p_row::Haghpanah2013Parameters,
        departures::AbstractVector, feed::Union{Nothing, FeedInput}, t_ads::Real, k::Integer,
    )
    factor = t_ads / p_row.operating.t_ads
    p, applied = apply_departures(p_row, [departures; (:operating, :t_ads) => factor])
    (; ncells, nonlinear_tolerance, css) = settings
    process = cell_process(p, feed, settings)
    outputs = iterate_outputs(k; settings.energy_series)
    timed = @timed newton_route(run, process, p, (; ncells, nonlinear_tolerance, css); outputs, feed)
    route = timed.value
    row = steady_row(joinpath(run.directory, outputs.performance), route.frozen)
    return (;
        t_ads = Float64(t_ads), factor, P_I = p.operating.P_I, applied, purity = row["purity"], recovery = row["recovery"],
        E_T = row["E_T_J_per_kg"], productivity = row["productivity_mol_m3_s"], route.result.converged, route.frozen,
        route.fallback, iterations = route.result.iterations, last_change = last(route.result.history), wall = timed.time,
        m1 = m1_ok(route.result.converged, route.fallback),
    )
end

"""
    target_summaries(settings::NamedTuple, chain::NamedTuple, records::AbstractDict, context::NamedTuple) -> Vector{Dict{String, Any}}

The summary of each target of the cell (plan Sec. 2.4, 3.7), from its `settings`
(`cell_settings`), the `chain` result (`iso_purity_chain`), the evaluation `records` by
t_ads (s) (`evaluate_cell` plus `evaluation`) and the `context` (`P_I` in Pa, `y_feed`,
`flow_factor` (1) and `node`, "node" or "design"). Each holds the target and its status;
for a found or lower-end-feasible target, t_ads (s), its factor (1), evaluation, purity,
recovery, E_T (J kg⁻¹) and productivity (mol m⁻³ s⁻¹) at t_ads, and for a found one the
same at the grid point below (`*_below`) with the purity and recovery steps across it
(M2's Re resolution); for every target, both box ends with their purity and recovery, the
number of evaluations, `monotone_purity` and `monotone_recovery` (Pu nondecreasing and Re
nonincreasing in t over the recorded evaluations, Sec. 2.4's stated assumption, M6) and
`m1`, whether every evaluation passes M1. A second target written `"pending"` gets a
summary with that status only and the context.
"""
function target_summaries(settings::NamedTuple, chain::NamedTuple, records::AbstractDict, context::NamedTuple)
    sorted = [records[t] for t in sort!(collect(keys(records)))]
    base = Dict{String, Any}(
        "P_I_Pa" => context.P_I, "y_feed" => context.y_feed, "flow_factor" => context.flow_factor, "feed" => context.node,
        "t_ads_low_s" => settings.t_ads_low, "t_ads_high_s" => settings.t_ads_high, "dt_resolution_s" => settings.dt_resolution,
        "productivity_basis" => PRODUCTIVITY_BASIS,
    )
    summaries = Dict{String, Any}[]
    for (i, r) in enumerate(chain.targets)
        summary = merge(
            base, Dict{String, Any}(
                "target_index" => i, "target_purity" => r.target, "status" => r.status, "evaluations" => length(records),
                "monotone_purity" => issorted([e.purity for e in sorted]),
                "monotone_recovery" => issorted([e.recovery for e in sorted]; rev = true),
                "m1" => all(e -> e.m1, sorted),
            ),
        )
        for (name, t) in (("low", settings.t_ads_low), ("high", settings.t_ads_high))
            haskey(records, t) || continue
            summary["purity_$name"] = records[t].purity
            summary["recovery_$name"] = records[t].recovery
            summary["evaluation_$name"] = records[t].evaluation
        end
        chain.stopped_at === nothing || (summary["stopped_at_t_ads_s"] = chain.stopped_at)
        if r.t_ads !== nothing
            chosen = records[r.t_ads]
            merge!(
                summary, Dict{String, Any}(
                    "t_ads_s" => chosen.t_ads, "t_ads_factor" => chosen.factor, "evaluation" => chosen.evaluation,
                    "purity" => chosen.purity, "recovery" => chosen.recovery, "E_T_J_per_kg" => chosen.E_T,
                    "productivity_mol_m3_s" => chosen.productivity,
                    "departures" => CO2CaptureAdsorptionModels.departure_tables(chosen.applied),
                ),
            )
        end
        if r.t_below !== nothing
            below = records[r.t_below]
            merge!(
                summary, Dict{String, Any}(
                    "t_ads_below_s" => below.t_ads, "evaluation_below" => below.evaluation, "purity_below" => below.purity,
                    "recovery_below" => below.recovery, "purity_step" => records[r.t_ads].purity - below.purity,
                    "recovery_step" => records[r.t_ads].recovery - below.recovery,
                ),
            )
        end
        push!(summaries, summary)
    end
    settings.second_pending && push!(
        summaries, merge(base, Dict{String, Any}("target_index" => 2, "target_purity" => "pending", "status" => "pending")),
    )
    return summaries
end

"""
    main(config_path::AbstractString) -> String

Run the cell set by the config at `config_path` (`seed`; `[case]`; optionally
`[feed_node]`, `config_feed_node`; `[numerics]`, `[css]` and `[cell]`, checked by
`cell_settings`; `[execution]`; `[departures]`, which may not change `operating.t_ads`,
nor, with a feed node, `operating.v_feed` or `operating.y_feed`) in a new run directory
and return it. The config is checked before the run directory is made. Writes
evaluations.csv, `target<i>.toml` per target and each evaluation's `iter<k>_*` files,
with `iter<k>_energy_series.csv` only under `[cell] energy_series = true`.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    settings = cell_settings(config)
    p_row = case_parameters(config)
    departures = config_departures(config)
    any(change -> first(change) == (:operating, :t_ads), departures) &&
        throw(ArgumentError("[departures] operating.t_ads is set by the cell itself; remove it from the config"))
    node = haskey(config, "feed_node")
    for field in (:v_feed, :y_feed)
        node && any(change -> first(change) == (:operating, field), departures) &&
            throw(ArgumentError("[departures] operating.$field would change the design feed under the [feed_node] table; remove it"))
    end
    p, applied = apply_departures(p_row, departures)
    feed = node ? config_feed_node(config, p) : nothing
    context = (;
        P_I = p.operating.P_I, y_feed = node ? feed.y_feed : p.operating.y_feed,
        flow_factor = node ? config["feed_node"]["flow_factor"] : 1.0, node = node ? "node" : "design",
    )
    apply_execution(config)
    built = time()

    # The model is deterministic: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("iso_purity_cell", config_path; departures = applied)
    write_load_timing(run, SCRIPT_START, LOADED, built)
    create_output(run, "evaluations.csv", csv_header(EVALUATIONS_HEADER))
    records = Dict{Float64, NamedTuple}()
    count = Ref(0)
    evaluate = (t::Real, i::Integer) -> begin
        k = count[] += 1
        r = evaluate_cell(run, settings, p_row, departures, feed, t, k)
        columns = [
            i, r.t_ads, r.factor, r.P_I, r.purity, r.recovery, r.E_T, r.productivity, PRODUCTIVITY_BASIS, r.converged,
            r.frozen, r.fallback, r.iterations, r.last_change, r.wall, r.m1,
        ]
        append_output(run, "evaluations.csv", csv_rows(AbstractVector[[k], ([c] for c in columns)...]))
        records[r.t_ads] = merge(r, (; evaluation = k))
        (; purity = r.purity, valid = r.m1)
    end
    chain = iso_purity_chain(evaluate, settings.t_ads_low, settings.t_ads_high, settings.dt_resolution, settings.targets)
    for (i, summary) in enumerate(target_summaries(settings, chain, records, context))
        write_output(run, "target$i.toml", sprint(io -> TOML.print(io, summary; sorted = true)))
    end
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/iso_purity_cell.jl <config.toml>")
    main(only(ARGS))
end
