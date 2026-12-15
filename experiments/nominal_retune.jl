# Official retune of the MPC nominal point (docs/plans/mpc-nominal-retune.md, approved
# 2026-12-15, criterion (a)): bisection on a grid of adsorption times for the smallest
# t_ads at which the plant's purity at its Newton steady state (newton_route, D010) is at
# least the target, at the Table 6 row with P_I and every other operating value at the
# row. Each evaluation is one Newton solve whose outputs are written with the prefix
# iter<k>_; iterates.csv lists the evaluations and nominal.toml the result. Not a
# validation run.
#
#     julia --project experiments/nominal_retune.jl experiments/configs/nominal_retune.toml
const SCRIPT_START = time()
# Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "newton_route.jl"))
const LOADED = time()

# The entries of [numerics] and [css], as experiments/css_cycle.jl reads them, and of
# [retune] (plan Sec. 2, 3); any other is refused.
const RETUNE_NUMERICS_ENTRIES = ("ncells", "max_dt", "first_dt", "keep_step_pattern", "nonlinear_tolerance")
const RETUNE_CSS_ENTRIES = (
    "method", "tol", "handover", "krylov", "coarse_cells", "max_cycles", "warm_start", "confirm_cycles",
    "confirm_nonlinear_tolerance", "fallback_max_cycles",
)
const RETUNE_ENTRIES = ("target_purity", "t_ads_low", "t_ads_high", "dt_resolution")

"""
    ITERATES_HEADER -> Vector{String}

Columns of iterates.csv (plan Sec. 4): the evaluation's number, t_ads (s), the departure
factor (1), purity, recovery (1), E_T (J kg⁻¹), productivity (mol m⁻³ s⁻¹, basis M5 (a)),
Mocca's `converged`, whether Newton's steps were frozen, the fallback's outcome, Newton's
iterations, the last cycle change (1) and the wall time of the solve (s).
"""
const ITERATES_HEADER = [
    "evaluation", "t_ads_s", "t_ads_factor", "purity", "recovery", "E_T_J_per_kg", "productivity_mol_m3_s",
    "converged", "frozen", "fallback", "newton_iterations", "last_cycle_change", "wall_s",
]

"""
    retune_settings(config::AbstractDict) -> NamedTuple

The checked settings of a retune config, without simulating anything: `ncells` and the
solver settings of `[numerics]` (as `css_cycle_settings` reads them), `css` from `[css]`
(`newton_css_settings`), and from `[retune]` the target purity (1, strictly between 0 and
1), the grid's ends `t_ads_low` < `t_ads_high` (s) and its step `dt_resolution` (s), with
`t_ads_high` on the grid, and `steps`, the number of grid steps. Every entry is required,
and an unknown entry is refused.
"""
function retune_settings(config::AbstractDict)
    numerics = config_table(config, "numerics")
    check_known_entries(numerics, RETUNE_NUMERICS_ENTRIES; table_name = "numerics")
    css = config_table(config, "css")
    check_known_entries(css, RETUNE_CSS_ENTRIES; table_name = "css")
    retune = config_table(config, "retune")
    check_known_entries(retune, RETUNE_ENTRIES; table_name = "retune")
    target = get(retune, "target_purity", nothing)
    (target isa Real && !(target isa Bool) && 0 < target < 1) ||
        throw(ArgumentError("[retune] target_purity must lie strictly between 0 and 1 (a fraction), got $(repr(target))"))
    t_low = positive_real(retune, "t_ads_low", "s"; table_name = "retune")
    t_high = positive_real(retune, "t_ads_high", "s"; table_name = "retune")
    Δ = positive_real(retune, "dt_resolution", "s"; table_name = "retune")
    t_low < t_high || throw(ArgumentError("[retune] t_ads_low = $t_low s must lie below t_ads_high = $t_high s"))
    steps = (t_high - t_low) / Δ
    n = round(Int, steps)
    # A tolerance far below one grid step and far above the round-off of the decimal ends.
    n >= 1 || throw(ArgumentError("[retune] dt_resolution = $Δ s must not exceed t_ads_high - t_ads_low = $(t_high - t_low) s"))
    isapprox(steps, n; atol = 1.0e-6) ||
        throw(ArgumentError("[retune] t_ads_high = $t_high s is not on the grid of dt_resolution = $Δ s from t_ads_low = $t_low s"))
    return (;
        ncells = positive_integer(numerics, "ncells"), solver_settings(numerics)..., css = newton_css_settings(css),
        target_purity = Float64(target), t_ads_low = Float64(t_low), t_ads_high = Float64(t_high),
        dt_resolution = Float64(Δ), steps = n,
    )
end

"""
    grid_bisection(evaluate::Any, t_low::Real, t_high::Real, Δ::Real, target::Real) -> NamedTuple

Bisection on the grid t_low + jΔ (s), j = 0, …, n, n = (t_high - t_low)/Δ (plan Sec. 3):
`evaluate(t)` returns the purity (1) at t. Both ends are evaluated first; unless the
purity is below `target` at `t_low` and at least `target` at `t_high`, an `ArgumentError`
names both times and purities. The bracket is then halved on the grid until its ends are
adjacent. Returns `t_ads`, the upper end (the smallest grid point evaluated with purity at
least `target`, if purity rises with t), its `purity`, `t_below` and `purity_below` at the
lower end one step below, `evaluations` as (t, purity) in the order evaluated, and
`monotone`, whether the evaluated purities do not decrease with t.
"""
function grid_bisection(evaluate::Any, t_low::Real, t_high::Real, Δ::Real, target::Real)
    n = round(Int, (t_high - t_low) / Δ)
    # Rounded to 1e-10 s so that a decimal grid point is written as it reads.
    time_at = (j::Integer) -> j == n ? Float64(t_high) : round(t_low + j * Δ; digits = 10)
    evaluations = Tuple{Float64, Float64}[]
    value = (j::Integer) -> begin
        t = time_at(j)
        v = Float64(evaluate(t))
        push!(evaluations, (t, v))
        v
    end
    v_low, v_high = value(0), value(n)
    (v_low < target && v_high >= target) || throw(
        ArgumentError(
            "no bracket: purity $v_low at t_ads_low = $(time_at(0)) s and $v_high at t_ads_high = $(time_at(n)) s; " *
                "the target $target must lie above the first and at or below the second"
        ),
    )
    j_low, j_high, at_low, at_high = 0, n, v_low, v_high
    while j_high - j_low > 1
        j = (j_low + j_high) ÷ 2
        v = value(j)
        if v >= target
            j_high, at_high = j, v
        else
            j_low, at_low = j, v
        end
    end
    sorted = sort(evaluations; by = first)
    return (;
        t_ads = time_at(j_high), purity = at_high, t_below = time_at(j_low), purity_below = at_low, evaluations,
        monotone = issorted(last.(sorted)),
    )
end

"""
    check_outcome(t_ads::Real, converged::Bool, fallback::AbstractString) -> Nothing

Refuse an evaluation at `t_ads` (s) whose Newton solve did not converge, or whose
fallback cycles of question 14 (b) reached their cap (plan Sec. 2).
"""
function check_outcome(t_ads::Real, converged::Bool, fallback::AbstractString)
    converged || throw(ArgumentError("evaluation at t_ads = $t_ads s: Newton's method did not converge (Mocca's converged = false)"))
    fallback == "cap" &&
        throw(ArgumentError("evaluation at t_ads = $t_ads s: the fallback cycles on the scheduled steps reached their cap without converging"))
    return nothing
end

"""
    iterate_outputs(k::Integer) -> NamedTuple

The file names of evaluation `k`'s Newton outputs: those of `NEWTON_OUTPUTS` with the
prefix `iter<k>_`.
"""
iterate_outputs(k::Integer) = NamedTuple{keys(NEWTON_OUTPUTS)}(Tuple("iter$(k)_$name" for name in values(NEWTON_OUTPUTS)))

"""
    performance_row(path::AbstractString, frozen::Bool) -> Dict{String, Float64}

The row of a Newton route's performance.csv at `path` that is the steady state (plan Sec.
2): cycle 0, Newton's steady cycle, unless the steps were `frozen`, then the last row,
the last fallback cycle (question 14 (b)).
"""
function performance_row(path::AbstractString, frozen::Bool)
    lines = readlines(path)
    header = split(first(lines), ',')
    rows = [split(line, ',') for line in lines[2:end]]
    row = frozen ? last(rows) : only(r for r in rows if r[1] == "0")
    return Dict(String(name) => parse(Float64, field) for (name, field) in zip(header, row))
end

"""
    evaluate_t_ads(run::CO2CaptureAdsorptionModels.Run, settings::NamedTuple, p_row::Haghpanah2013Parameters, departures::AbstractVector, t_ads::Real, k::Integer) -> NamedTuple

Evaluation `k` at `t_ads` (s): the Table 6 row `p_row` with the config's `departures` and
the departure `operating.t_ads` = `t_ads` over the row's t_ads, solved by `newton_route`
into the run's files `iter<k>_*`, and checked by `check_outcome`. Returns the factor, the
applied departures, the steady state's purity, recovery, E_T (J kg⁻¹) and productivity
(mol m⁻³ s⁻¹), and Newton's outcome.
"""
function evaluate_t_ads(
        run::CO2CaptureAdsorptionModels.Run, settings::NamedTuple, p_row::Haghpanah2013Parameters,
        departures::AbstractVector, t_ads::Real, k::Integer,
    )
    factor = t_ads / p_row.operating.t_ads
    p, applied = apply_departures(p_row, [departures; (:operating, :t_ads) => factor])
    (; ncells, max_dt, first_dt, keep_step_pattern, nonlinear_tolerance, css) = settings
    process = cycle_process(p; ncells, max_dt, first_dt, keep_step_pattern)
    outputs = iterate_outputs(k)
    timed = @timed newton_route(run, process, p, (; ncells, nonlinear_tolerance, css); outputs)
    route = timed.value
    check_outcome(t_ads, route.result.converged, route.fallback)
    row = performance_row(joinpath(run.directory, outputs.performance), route.frozen)
    return (;
        t_ads = Float64(t_ads), factor, applied, purity = row["purity"], recovery = row["recovery"],
        E_T = row["E_T_J_per_kg"], productivity = row["productivity_mol_m3_s"], route.result.converged,
        route.frozen, route.fallback, iterations = route.result.iterations,
        last_change = last(route.result.history), wall = timed.time,
    )
end

"""
    main(config_path::AbstractString) -> String

Run the retune set by the config at `config_path` (`seed`; `[case]`; `[numerics]`,
`[css]` and `[retune]`, checked by `retune_settings`; `[execution]`; `[departures]`,
which may not change `operating.t_ads`) in a new run directory and return it. The config
is checked before the run directory is made. Writes iterates.csv, nominal.toml and each
evaluation's `iter<k>_*` files (plan Sec. 4).
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    settings = retune_settings(config)
    p_row = case_parameters(config)
    departures = config_departures(config)
    any(change -> first(change) == (:operating, :t_ads), departures) &&
        throw(ArgumentError("[departures] operating.t_ads is set by the retune itself; remove it from the config"))
    _, applied = apply_departures(p_row, departures)
    apply_execution(config)
    built = time()

    # The model is deterministic: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("nominal_retune", config_path; departures = applied)
    write_load_timing(run, SCRIPT_START, LOADED, built)
    create_output(run, "iterates.csv", csv_header(ITERATES_HEADER))
    records = Dict{Float64, NamedTuple}()
    count = Ref(0)
    evaluate = (t::Real) -> begin
        k = count[] += 1
        r = evaluate_t_ads(run, settings, p_row, departures, t, k)
        columns = [r.t_ads, r.factor, r.purity, r.recovery, r.E_T, r.productivity, r.converged, r.frozen, r.fallback, r.iterations, r.last_change, r.wall]
        append_output(run, "iterates.csv", csv_rows(AbstractVector[[k], ([c] for c in columns)...]))
        records[r.t_ads] = merge(r, (; evaluation = k))
        r.purity
    end
    result = grid_bisection(evaluate, settings.t_ads_low, settings.t_ads_high, settings.dt_resolution, settings.target_purity)
    chosen = records[result.t_ads]
    nominal = Dict{String, Any}(
        "t_ads_s" => chosen.t_ads, "t_ads_factor" => chosen.factor, "target_purity" => settings.target_purity,
        "dt_resolution_s" => settings.dt_resolution, "evaluation" => chosen.evaluation, "purity" => chosen.purity,
        "recovery" => chosen.recovery, "E_T_J_per_kg" => chosen.E_T, "productivity_mol_m3_s" => chosen.productivity,
        "productivity_basis" => "M5 (a)", "purity_step" => result.purity - result.purity_below,
        "t_ads_below_s" => result.t_below, "monotone" => result.monotone,
        "departures" => CO2CaptureAdsorptionModels.departure_tables(chosen.applied),
    )
    write_output(run, "nominal.toml", sprint(io -> TOML.print(io, nominal; sorted = true)))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/nominal_retune.jl <config.toml>")
    main(only(ARGS))
end
