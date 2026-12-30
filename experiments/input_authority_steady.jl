# Item 2 of the official runs, method A (docs/plans/mpc-official-runs.md, Sec. 6.2, amended
# 2026-12-23): the steady sensitivities of purity, recovery, E_T and productivity to each
# operating input at the nominal point (tools/mpc_nominal_point.toml: the Table 6 row with
# the retune's departure operating.t_ads = F, D021). One run of many Newton solves
# (newton_route, D010), as experiments/nominal_retune.jl: each solve is one (input, basis,
# size, sign, column), with the input's value scaled by 1 + s, s = ± a size of
# [criteria] sizes; P_H on two bases, v_feed fixed or a molar feed with v' = v_feed
# (P_H,nom/P_H) and D_L at design (plan Sec. 2.2, D023); two columns, the plant ([numerics])
# and the controller model ([controller]); and floor solves at the tolerances of [floor]
# (decision 5). Each solve k writes the Newton outputs with the prefix iter<k>_ and row k of
# sensitivities.csv. Not a validation run.
#
#     julia --project experiments/input_authority_steady.jl experiments/configs/input_authority/input_authority_steady.toml
#
# Outputs: sensitivities.csv, iter<k>_{performance,step_end_profiles,css,timing,bed_end_flows}.csv,
# nominal_point.toml, mismatch.toml and load_timing.toml. SI units: s, Pa, m s^-1, J kg^-1,
# mol m^-3 s^-1; purity, recovery, sizes and factors are fractions.
const SCRIPT_START = time()
# Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "newton_route.jl"))
# The retune's steady performance row and iterate file names (`performance_row`,
# `iterate_outputs`), and the tracked-file check of the reports (`tracked_file`,
# `file_sha256`), each in its own module so that their names do not meet this script's.
const RETUNE = Module(:SteadyRetune)
Base.include(RETUNE, joinpath(@__DIR__, "nominal_retune.jl"))
const REPORT = Module(:SteadyReportInputs)
Base.include(REPORT, joinpath(@__DIR__, "common", "report_inputs.jl"))
const LOADED = time()

# The repository the snapshot path of [case] nominal is relative to.
const REPOSITORY = dirname(@__DIR__)

# The entries of the config and of its tables; any other is refused.
const STEADY_TOP_ENTRIES = (
    "seed", "case", "numerics", "controller", "css", "criteria", "floor", "inputs", "departures", "execution",
)
const STEADY_CASE_ENTRIES = ("spec", "parameter_set", "P_L", "nominal")
const COLUMN_ENTRIES = ("ncells", "max_dt", "first_dt", "keep_step_pattern", "nonlinear_tolerance")
const STEADY_CSS_ENTRIES = (
    "method", "tol", "handover", "krylov", "coarse_cells", "max_cycles", "warm_start", "confirm_cycles",
    "confirm_nonlinear_tolerance", "fallback_max_cycles",
)
const CRITERIA_ENTRIES = ("sizes", "s_star", "f_star")
const FLOOR_ENTRIES = ("nonlinear_tolerance", "confirm_nonlinear_tolerance", "members")
const INPUT_ENTRIES = ("name", "basis")

"""
    INPUT_UNITS -> NamedTuple

The inputs of A (plan Sec. 6.2 A, amended 2026-12-23), each a field of
`OperatingParameters`, with its SI unit.
"""
const INPUT_UNITS = (t_ads = "s", P_I = "Pa", P_L = "Pa", P_H = "Pa", t_press = "s", t_bd = "s", t_evac = "s")

"""
    P_H_BASES -> Tuple

The bases of P_H (plan Sec. 6.2 A): `fixed_v`, v_feed held, and `molar`, the feed's molar
flow held through v' = v_feed (P_H,nom/P_H) (D023). No other input has a basis.
"""
const P_H_BASES = ("fixed_v", "molar")

"""
    METRICS -> Tuple

The metrics of A by `PERFORMANCE_HEADER` name: purity and recovery (1), E_T (J kg⁻¹) and
productivity (mol m⁻³ s⁻¹, basis M5 (a)). β is not a metric of A.
"""
const METRICS = ("purity", "recovery", "E_T_J_per_kg", "productivity_mol_m3_s")

"""
    SENSITIVITIES_HEADER -> Vector{String}

Columns of sensitivities.csv, one row per solve in the order of `solve_list`: the solve's
number and label (`input`, "nominal" for a nominal solve; `basis`, empty for every input
but P_H; `size` and `sign`, 0 for a nominal; `s` = sign × size; `column`; `floor`); the
applied departure factors (`t_ads_factor`, 1; `input_factor`, 1 + s, empty for a nominal);
the realised inputs `p.operating` (s, Pa); on the molar basis only, the feed velocity v'
(m s⁻¹), the flow factor P_H,nom/P_H (1) and the realised feed ratio
n_CO2_in(s)/n_CO2_in(0) (1); per metric m(s), m(0) of the nominal of the same column and
tolerance, S = (m(s) - m(0))/s and S/u_nom (per s or Pa), S empty for a nominal; the
productivity basis; and the Newton route's outcome: `converged`, `frozen`, `fallback`,
iterations, the last cycle change (1) and the wall time of the solve (s).
"""
const SENSITIVITIES_HEADER = [
    "solve", "input", "basis", "size", "sign", "s", "column", "floor", "t_ads_factor", "input_factor",
    "t_ads_s", "P_I_Pa", "P_H_Pa", "P_L_Pa", "t_press_s", "t_bd_s", "t_evac_s",
    "v_feed_prime_m_s", "flow_factor", "feed_ratio",
    [name for m in METRICS for name in (m, m * "_nominal", "S_" * m, "S_per_unit_" * m)]...,
    "productivity_basis", "converged", "frozen", "fallback", "newton_iterations", "last_cycle_change", "wall_s",
]

"""
    column_settings(config::AbstractDict, name::AbstractString) -> NamedTuple

The column table `[name]` of the config in the css_cycle form: `ncells`, `max_dt` and
`first_dt` (s), `keep_step_pattern` and `nonlinear_tolerance` (1), each required.
"""
function column_settings(config::AbstractDict, name::AbstractString)
    table = config_table(config, name)
    check_known_entries(table, COLUMN_ENTRIES; table_name = name)
    s = solver_settings(table; table_name = name)
    return (;
        ncells = positive_integer(table, "ncells"; table_name = name), s.max_dt, s.first_dt, s.keep_step_pattern,
        s.nonlinear_tolerance,
    )
end

"""
    criteria_settings(config::AbstractDict) -> NamedTuple

The `[criteria]` of the config (decision 1 of 2026-12-30), checked as the config tool
checks the design's: `sizes`, two increasing values 0 < s_1 < s_2 < 1 (1); `s_star` in
(0, 1] (1); `f_star`, a positive finite number (1). Each is required.
"""
function criteria_settings(config::AbstractDict)
    criteria = config_table(config, "criteria")
    check_known_entries(criteria, CRITERIA_ENTRIES; table_name = "criteria")
    sizes = get(criteria, "sizes", nothing)
    number = (x::Any) -> x isa Real && !(x isa Bool) && isfinite(x)
    (
        sizes isa AbstractVector && length(sizes) == 2 && all(number, sizes) && 0 < sizes[1] < sizes[2] < 1
    ) || throw(ArgumentError("[criteria] sizes must be two increasing values 0 < s_1 < s_2 < 1 (1), got $(repr(sizes))"))
    s_star = get(criteria, "s_star", nothing)
    (number(s_star) && 0 < s_star <= 1) || throw(ArgumentError("[criteria] s_star must lie in (0, 1] (1), got $(repr(s_star))"))
    f_star = get(criteria, "f_star", nothing)
    (number(f_star) && f_star > 0) || throw(ArgumentError("[criteria] f_star must be a positive number (1), got $(repr(f_star))"))
    return (; sizes = Float64.(sizes), s_star = Float64(s_star), f_star = Float64(f_star))
end

"""
    input_list(tables::Any, table_name::AbstractString) -> Vector{NamedTuple}

The inputs `(; name, basis)` of an array of tables `[[table_name]]`, each with a `name`
of `INPUT_UNITS` and, for P_H only, a `basis` of `P_H_BASES`; `basis` is "" for the other
inputs. Refuses, naming it, an unknown input or basis, a basis for another input, P_H
without a basis, and an (input, basis) given twice.
"""
function input_list(tables::Any, table_name::AbstractString)
    (tables isa AbstractVector && !isempty(tables) && all(t -> t isa AbstractDict, tables)) ||
        throw(ArgumentError("the config needs a non-empty array of tables [[$table_name]], got $(repr(tables))"))
    inputs = NamedTuple{(:name, :basis), Tuple{String, String}}[]
    for table in tables
        check_known_entries(table, INPUT_ENTRIES; table_name)
        name = get(table, "name", nothing)
        (name isa AbstractString && Symbol(name) in keys(INPUT_UNITS)) || throw(
            ArgumentError("[[$table_name]] name = $(repr(name)) is not an input; the inputs are $(join(keys(INPUT_UNITS), ", "))"),
        )
        basis = get(table, "basis", nothing)
        if name == "P_H"
            basis in P_H_BASES ||
                throw(ArgumentError("[[$table_name]] P_H needs a basis, one of $(join(P_H_BASES, ", ")), got basis = $(repr(basis))"))
        else
            basis === nothing ||
                throw(ArgumentError("[[$table_name]] $name takes no basis (only P_H has one), got basis = $(repr(basis))"))
            basis = ""
        end
        entry = (; name = String(name), basis = String(basis))
        entry in inputs && throw(ArgumentError("[[$table_name]] lists $name$(isempty(basis) ? "" : " ($basis)") twice"))
        push!(inputs, entry)
    end
    return inputs
end

"""
    floor_settings(config::AbstractDict, inputs::AbstractVector{<:NamedTuple}) -> NamedTuple

The `[floor]` of the config (decision 5): the two tolerances (1) of the floor solves,
`nonlinear_tolerance` and `confirm_nonlinear_tolerance`, and `members`, the inputs
(`input_list` of `[[floor.members]]`) whose larger + perturbation is solved at them, each
one of the config's `inputs`.
"""
function floor_settings(config::AbstractDict, inputs::AbstractVector{<:NamedTuple})
    floor = config_table(config, "floor")
    check_known_entries(floor, FLOOR_ENTRIES; table_name = "floor")
    members = input_list(get(floor, "members", nothing), "floor.members")
    for m in members
        m in inputs || throw(
            ArgumentError(
                "[[floor.members]] $(m.name)$(isempty(m.basis) ? "" : " ($(m.basis))") is not one of the config's [[inputs]]",
            ),
        )
    end
    return (;
        nonlinear_tolerance = positive_real(floor, "nonlinear_tolerance", "1"; table_name = "floor"),
        confirm_nonlinear_tolerance = positive_real(floor, "confirm_nonlinear_tolerance", "1"; table_name = "floor"),
        members,
    )
end

"""
    nominal_snapshot(case::AbstractDict, p_row::Haghpanah2013Parameters, repository::AbstractString) -> NamedTuple

The nominal-point snapshot that `[case] nominal` names, relative to `repository` and
tracked by git there (`tracked_file`): `path`, its `sha256`, its `run_id` and
`nominal_toml_sha256`, and `F`, its `t_ads_factor` (1). Refuses a snapshot whose
departures are not one `operating.t_ads` with the factor F and the row's t_ads (s,
`p_row`) as its `spec_value`.
"""
function nominal_snapshot(case::AbstractDict, p_row::Haghpanah2013Parameters, repository::AbstractString)
    path = get(case, "nominal", nothing)
    path isa AbstractString ||
        throw(ArgumentError("[case] nominal must name the nominal-point snapshot, got $(repr(path))"))
    absolute = REPORT.tracked_file(repository, path)
    record = TOML.parsefile(absolute)
    nominal = get(record, "nominal", nothing)
    nominal isa AbstractDict || throw(ArgumentError("the snapshot $path has no [nominal] table"))
    F = get(nominal, "t_ads_factor", nothing)
    (F isa Real && !(F isa Bool) && isfinite(F) && F > 0) ||
        throw(ArgumentError("the snapshot $path: t_ads_factor must be a positive number (1), got $(repr(F))"))
    departures = get(nominal, "departures", nothing)
    (departures isa AbstractVector && length(departures) == 1 && only(departures) isa AbstractDict) ||
        throw(ArgumentError("the snapshot $path must hold one [[nominal.departures]], got $(repr(departures))"))
    d = only(departures)
    get(d, "input", nothing) == "operating.t_ads" ||
        throw(ArgumentError("the snapshot $path departs in input $(repr(get(d, "input", nothing))); only operating.t_ads is expected"))
    get(d, "factor", nothing) === F ||
        throw(ArgumentError("the snapshot $path: departure factor $(repr(get(d, "factor", nothing))) differs from t_ads_factor = $F (1)"))
    get(d, "spec_value", nothing) == p_row.operating.t_ads || throw(
        ArgumentError(
            "the snapshot $path: spec_value = $(repr(get(d, "spec_value", nothing))) s differs from the row's t_ads = $(p_row.operating.t_ads) s",
        ),
    )
    return (;
        path = String(path), sha256 = REPORT.file_sha256(absolute), run_id = string(get(record, "run_id", "")),
        nominal_toml_sha256 = string(get(record, "nominal_toml_sha256", "")), F = Float64(F),
    )
end

"""
    departure_name(change::Pair) -> String

The config name `group.field` (or `group.field.component`) of a departure `change`.
"""
departure_name(change::Pair) = join(string.(first(change)), ".")

"""
    check_departures(departures::AbstractVector{<:Pair}, F::Real, inputs::AbstractVector{<:NamedTuple}) -> Nothing

Refuse a config `[departures]` (as `config_departures` returns them) other than the
snapshot's `operating.t_ads` = `F` (1, exact) alone (D021): one naming an input the
config perturbs, any other departure, and a different or missing t_ads factor, each named
with its value.
"""
function check_departures(departures::AbstractVector{<:Pair}, F::Real, inputs::AbstractVector{<:NamedTuple})
    perturbed = Set(i.name for i in inputs)
    for change in departures
        first(change) == (:operating, :t_ads) && continue
        name = departure_name(change)
        reason = (first(first(change)) == :operating && string(last(first(change))) in perturbed) ?
            "names an input the run perturbs" : "is not the nominal point's departure"
        throw(ArgumentError("[departures] $name = $(last(change)) $reason; only operating.t_ads, the snapshot's factor, is allowed"))
    end
    factors = [last(c) for c in departures if first(c) == (:operating, :t_ads)]
    isempty(factors) && throw(ArgumentError("[departures] needs operating.t_ads = the snapshot's t_ads_factor = $F (1)"))
    only(factors) === Float64(F) ||
        throw(ArgumentError("[departures] operating.t_ads = $(only(factors)) differs from the snapshot's t_ads_factor = $F (1)"))
    return nothing
end

"""
    compose_departures(departures::AbstractVector{<:Pair}, input::AbstractString, s::Real) -> Vector{Pair}

The departures of a solve that perturbs `input` by the relative change `s` (1) at the
nominal point's `departures` (D021): for t_ads the factor F of `operating.t_ads` becomes
F × (1 + s), so that t_ads = (spec_value × F)(1 + s) up to rounding; for any other input
`(:operating, input) => 1 + s` is added beside F. For the nominal solve (`input` =
"nominal", s = 0) the departures are those given. Plan Sec. 6.2 A.
"""
function compose_departures(departures::AbstractVector{<:Pair}, input::AbstractString, s::Real)
    if input == "nominal"
        s == 0 || throw(ArgumentError("the nominal solve has s = 0, got s = $s"))
        return Pair[departures...]
    end
    Symbol(input) in keys(INPUT_UNITS) || throw(ArgumentError("$(repr(input)) is not an input of A"))
    key = (:operating, Symbol(input))
    k = findfirst(change -> first(change) == key, departures)
    composed = Pair[departures...]
    if k === nothing
        push!(composed, key => 1 + s)
    elseif input == "t_ads"
        composed[k] = key => last(departures[k]) * (1 + s)
    else
        throw(ArgumentError("[departures] $(departure_name(departures[k])) names the perturbed input $input"))
    end
    return composed
end

"""
    perturbed_parameters(p_row::Haghpanah2013Parameters, departures::AbstractVector{<:Pair}, input::AbstractString, s::Real) -> Tuple{Haghpanah2013Parameters, Vector{<:Departure}}

The parameters of a solve and their departures: `apply_departures` of the Table 6 row
`p_row` with `compose_departures(departures, input, s)`.
"""
function perturbed_parameters(p_row::Haghpanah2013Parameters, departures::AbstractVector{<:Pair}, input::AbstractString, s::Real)
    return apply_departures(p_row, compose_departures(departures, input, s))
end

"""
    check_ordering(p::Haghpanah2013Parameters, label::NamedTuple) -> Nothing

Refuse a solve, named by `label` (`input`, `s`), whose pressures (Pa) do not satisfy
P_L < P_I < P_H, which `OperatingParameters` does not check (it checks positivity only).
"""
function check_ordering(p::Haghpanah2013Parameters, label::NamedTuple)
    o = p.operating
    solve = "the solve of $(label.input) at s = $(label.s)"
    o.P_L < o.P_I || throw(ArgumentError("$solve: P_I = $(o.P_I) Pa must lie above P_L = $(o.P_L) Pa"))
    o.P_I < o.P_H || throw(ArgumentError("$solve: P_H = $(o.P_H) Pa must lie above P_I = $(o.P_I) Pa"))
    return nothing
end

"""
    steady_settings(config::AbstractDict; repository::AbstractString = REPOSITORY) -> NamedTuple

The checked settings of an A config, without simulating anything and before any run
directory is made: `case` (`[case]`, with `nominal`, the snapshot path relative to
`repository`); `p_row`, the Table 6 row before departures; `departures`, the config's
(`check_departures`: `operating.t_ads` = the snapshot's F alone), `p_nom` and `applied`,
the nominal point and its departures; `snapshot` (`nominal_snapshot`); `columns`, the
plant (`[numerics]`) and controller (`[controller]`) columns (`column_settings`); `css`
(`newton_css_settings`); `criteria` (`criteria_settings`); `inputs` (`[[inputs]]`,
`input_list`); and `floor` (`floor_settings`). Every solve of `solve_list` is checked for
P_L < P_I < P_H (`check_ordering`). An unknown entry is refused.
"""
function steady_settings(config::AbstractDict; repository::AbstractString = REPOSITORY)
    check_known_entries(config, STEADY_TOP_ENTRIES; table_name = "top level")
    case = config_table(config, "case")
    check_known_entries(case, STEADY_CASE_ENTRIES; table_name = "case")
    p_row = case_parameters(Dict{String, Any}("case" => Dict{String, Any}(k => v for (k, v) in case if k != "nominal")))
    criteria = criteria_settings(config)
    inputs = input_list(get(config, "inputs", nothing), "inputs")
    floor = floor_settings(config, inputs)
    columns = (; plant = column_settings(config, "numerics"), controller = column_settings(config, "controller"))
    css_table = config_table(config, "css")
    check_known_entries(css_table, STEADY_CSS_ENTRIES; table_name = "css")
    css = newton_css_settings(css_table)
    snapshot = nominal_snapshot(case, p_row, repository)
    departures = config_departures(config)
    check_departures(departures, snapshot.F, inputs)
    p_nom, applied = apply_departures(p_row, departures)
    settings = (; case, p_row, departures, p_nom, applied, snapshot, columns, css, criteria, inputs, floor)
    for solve in solve_list(settings)
        p, _ = perturbed_parameters(p_row, departures, solve.input, solve.s)
        check_ordering(p, solve)
    end
    return settings
end

"""
    solve_list(settings::NamedTuple) -> Vector{NamedTuple}

The solves of a run (`steady_settings`), in order, each `(; input, basis, size, sign, s,
column, floor, numerics, css)`: per column, plant first, the nominal (input "nominal",
basis "", size 0.0, sign 0, s 0.0); then per input, size and sign (+1, -1), s = sign ×
size; then the floor solves (decision 5), the nominal and the larger + perturbation of each
floor member, equal to their T* solves except `numerics.nonlinear_tolerance` and
`css.confirm_nonlinear_tolerance`, which are the floor's.
"""
function solve_list(settings::NamedTuple)
    (; columns, css, criteria, inputs, floor) = settings
    larger = maximum(criteria.sizes)
    solves = NamedTuple[]
    entry = (input::AbstractString, basis::AbstractString, size::Real, sign::Integer, column::Symbol, at_floor::Bool) -> begin
        numerics = columns[column]
        solve_css = css
        if at_floor
            numerics = merge(numerics, (; floor.nonlinear_tolerance))
            solve_css = merge(css, (; floor.confirm_nonlinear_tolerance))
        end
        (;
            input = String(input), basis = String(basis), size = Float64(size), sign = Int(sign), s = sign * Float64(size),
            column = String(column), floor = at_floor, numerics, css = solve_css,
        )
    end
    for column in keys(columns)
        push!(solves, entry("nominal", "", 0.0, 0, column, false))
        for i in inputs, size in criteria.sizes, sign in (1, -1)
            push!(solves, entry(i.name, i.basis, size, sign, column, false))
        end
        push!(solves, entry("nominal", "", 0.0, 0, column, true))
        for m in floor.members
            push!(solves, entry(m.name, m.basis, larger, 1, column, true))
        end
    end
    return solves
end

"""
    steady_process(p::Haghpanah2013Parameters, numerics::NamedTuple, basis::AbstractString, P_H_nom::Real) -> NamedTuple

The process of a solve and its feed, `(; process, feed)`, on the column `numerics`
(`ncells`, `max_dt` and `first_dt` in s, `keep_step_pattern`). On the molar basis the feed
is `FeedInput(y_feed, v')` with v' = v_feed × (P_H,nom/P_H) (m s⁻¹; P_H,nom and P_H in Pa,
the ratio taken first), so that ε A v' P_H, the molar feed rate at fixed temperature, is
that of the nominal point, with the design composition, and the process is
`cycle_process(p, feed; …)`, which keeps D_L at the design build's (plan Sec. 2.2, Sec.
6.2 A; D023). On any other basis the process is `cycle_process(p; …)`, v_feed of `p`
held, and `feed` is `nothing`.
"""
function steady_process(p::Haghpanah2013Parameters, numerics::NamedTuple, basis::AbstractString, P_H_nom::Real)
    (; ncells, max_dt, first_dt, keep_step_pattern) = numerics
    if basis == "molar"
        o = p.operating
        feed = FeedInput(o.y_feed, o.v_feed * (P_H_nom / o.P_H))
        return (; process = cycle_process(p, feed; ncells, max_dt, first_dt, keep_step_pattern), feed)
    end
    basis in ("", "fixed_v") || throw(ArgumentError("basis must be \"\", \"fixed_v\" or \"molar\", got $(repr(basis))"))
    return (; process = cycle_process(p; ncells, max_dt, first_dt, keep_step_pattern), feed = nothing)
end

"""
    solve_label(label::NamedTuple) -> String

The text naming a solve in errors: its input, basis, size, sign and column, and whether it
is a floor solve.
"""
function solve_label(label::NamedTuple)
    basis = isempty(label.basis) ? "none" : label.basis
    floor = get(label, :floor, false) ? " (floor)" : ""
    return "solve input = $(label.input), basis = $basis, size = $(label.size), sign = $(label.sign), column = $(label.column)$floor"
end

"""
    check_outcome(label::NamedTuple, converged::Bool, fallback::AbstractString) -> Nothing

Refuse a solve, named by `label` (`input`, `basis`, `size`, `sign`, `column`), whose
Newton solve did not converge (Mocca's `converged`), or whose fallback cycles on the
scheduled steps reached their cap (`fallback` = "cap"), as experiments/nominal_retune.jl
refuses an evaluation.
"""
function check_outcome(label::NamedTuple, converged::Bool, fallback::AbstractString)
    converged || throw(ArgumentError("$(solve_label(label)): Newton's method did not converge (Mocca's converged = false)"))
    fallback == "cap" && throw(
        ArgumentError("$(solve_label(label)): the fallback cycles on the scheduled steps reached their cap without converging"),
    )
    return nothing
end

"""
    evaluate_steady(run::CO2CaptureAdsorptionModels.Run, settings::NamedTuple, solve::NamedTuple, k::Integer) -> NamedTuple

Solve `k` of `solve_list` (any s, s = 0 included): the parameters of `perturbed_parameters`,
the process of `steady_process` on the solve's column and basis (P_H,nom of the nominal
point), the Newton route (`newton_route`) into the run's files `iter<k>_*` with the solve's
tolerances, then `check_outcome`. Returns `p`, `applied`, `feed`, `row` (the steady
performance row by `PERFORMANCE_HEADER` name, `performance_row`), `converged`, `frozen`,
`fallback`, `iterations`, `last_change` (1) and `wall` (s).
"""
function evaluate_steady(run::CO2CaptureAdsorptionModels.Run, settings::NamedTuple, solve::NamedTuple, k::Integer)
    p, applied = perturbed_parameters(settings.p_row, settings.departures, solve.input, solve.s)
    (; process, feed) = steady_process(p, solve.numerics, solve.basis, settings.p_nom.operating.P_H)
    outputs = RETUNE.iterate_outputs(k)
    route_settings = (; solve.numerics.ncells, solve.numerics.nonlinear_tolerance, solve.css)
    timed = @timed newton_route(run, process, p, route_settings; outputs, feed)
    route = timed.value
    check_outcome(solve, route.result.converged, route.fallback)
    row = RETUNE.performance_row(joinpath(run.directory, outputs.performance), route.frozen)
    return (;
        p, applied, feed, row, route.result.converged, route.frozen, route.fallback, iterations = route.result.iterations,
        last_change = last(route.result.history), wall = timed.time,
    )
end

"""
    sensitivity(m_s::Real, m_0::Real, s::Real) -> Real

The sensitivity per relative change S = (m(s) - m(0))/s of a metric with value `m_s` at
the relative change `s` (1) and `m_0` at the nominal, in the metric's unit. Refuses s = 0.
Plan Sec. 6.2 A.
"""
function sensitivity(m_s::Real, m_0::Real, s::Real)
    s == 0 && throw(ArgumentError("the sensitivity needs s ≠ 0 (1), got s = $s"))
    return (m_s - m_0) / s
end

"""
    sensitivity_fields(changed::AbstractDict, reference::AbstractDict, s::Real, u_nom::Real, basis::AbstractString) -> Dict{String, Any}

The sensitivities.csv fields of a solve with steady row `changed` at the relative change
`s` (1) against the nominal row `reference` of the same column and tolerance (rows by
`PERFORMANCE_HEADER` name), the input's nominal value `u_nom` (s or Pa): per metric m(s),
m(0), S (`sensitivity`) and S/u_nom; the productivity basis "M5 (a)"; and on the molar
basis the realised feed ratio n_CO2_in(s)/n_CO2_in(0) (1), empty otherwise. Plan Sec. 6.2
A; plan Sec. 2.1.
"""
function sensitivity_fields(changed::AbstractDict, reference::AbstractDict, s::Real, u_nom::Real, basis::AbstractString)
    fields = Dict{String, Any}()
    for m in METRICS
        S = sensitivity(changed[m], reference[m], s)
        fields[m], fields[m * "_nominal"], fields["S_" * m], fields["S_per_unit_" * m] = changed[m], reference[m], S, S / u_nom
    end
    fields["productivity_basis"] = "M5 (a)"
    fields["feed_ratio"] = basis == "molar" ? changed["n_CO2_in_mol"] / reference["n_CO2_in_mol"] : ""
    return fields
end

"""
    sensitivity_line(settings::NamedTuple, solve::NamedTuple, k::Integer, result::NamedTuple, nominal::NamedTuple) -> String

Row `k` of sensitivities.csv (`SENSITIVITIES_HEADER`) for `solve` with its result
(`evaluate_steady`) and the result `nominal` of the nominal solve of the same column and
tolerance; fields that do not apply are empty.
"""
function sensitivity_line(settings::NamedTuple, solve::NamedTuple, k::Integer, result::NamedTuple, nominal::NamedTuple)
    o = result.p.operating
    factor = (key::Tuple{Symbol, Symbol}) -> only(d.factor for d in result.applied if d.input == key)
    fields = Dict{String, Any}(
        "solve" => k, "input" => solve.input, "basis" => solve.basis, "size" => solve.size, "sign" => solve.sign,
        "s" => solve.s, "column" => solve.column, "floor" => solve.floor, "t_ads_factor" => factor((:operating, :t_ads)),
        "t_ads_s" => o.t_ads, "P_I_Pa" => o.P_I, "P_H_Pa" => o.P_H, "P_L_Pa" => o.P_L, "t_press_s" => o.t_press,
        "t_bd_s" => o.t_bd, "t_evac_s" => o.t_evac, "productivity_basis" => "M5 (a)", "converged" => result.converged,
        "frozen" => result.frozen, "fallback" => result.fallback, "newton_iterations" => result.iterations,
        "last_cycle_change" => result.last_change, "wall_s" => result.wall,
    )
    if solve.input == "nominal"
        for m in METRICS
            fields[m], fields[m * "_nominal"] = result.row[m], nominal.row[m]
        end
    else
        fields["input_factor"] = 1 + solve.s
        u_nom = getfield(settings.p_nom.operating, Symbol(solve.input))
        merge!(fields, sensitivity_fields(result.row, nominal.row, solve.s, u_nom, solve.basis))
    end
    if solve.basis == "molar"
        fields["v_feed_prime_m_s"] = result.feed.v_feed
        fields["flow_factor"] = settings.p_nom.operating.P_H / o.P_H
    end
    return join((string(get(fields, name, "")) for name in SENSITIVITIES_HEADER), ',') * "\n"
end

"""
    main(config_path::AbstractString) -> String

Run the steady sensitivities set by the A config at `config_path` (`seed`, `[case]` with
the snapshot path `nominal`, `[numerics]`, `[controller]`, `[css]`, `[criteria]`,
`[[inputs]]`, `[floor]`, `[departures]` and `[execution]`, checked by `steady_settings`
before the run directory is made) in a new run directory and return it. Writes
load_timing.toml, mismatch.toml (the nominal point's departures), nominal_point.toml (the
snapshot's path, SHA-256 and run ID), each solve's `iter<k>_*` files and its row of
sensitivities.csv, appended after the solve passes `check_outcome`. A refused solve stops
the run without `finish_run`.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    settings = steady_settings(config)
    solves = solve_list(settings)
    apply_execution(config)
    built = time()

    # The model is deterministic: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("input_authority_steady", config_path; departures = settings.applied)
    write_load_timing(run, SCRIPT_START, LOADED, built)
    mismatch = Dict{String, Any}("departures" => CO2CaptureAdsorptionModels.departure_tables(settings.applied))
    write_output(run, "mismatch.toml", sprint(io -> TOML.print(io, mismatch; sorted = true)))
    snapshot = Dict{String, Any}(
        "path" => settings.snapshot.path, "sha256" => settings.snapshot.sha256, "run_id" => settings.snapshot.run_id,
        "nominal_toml_sha256" => settings.snapshot.nominal_toml_sha256, "t_ads_factor" => settings.snapshot.F,
    )
    write_output(run, "nominal_point.toml", sprint(io -> TOML.print(io, snapshot; sorted = true)))
    create_output(run, "sensitivities.csv", csv_header(SENSITIVITIES_HEADER))
    nominals = Dict{Tuple{String, Bool}, NamedTuple}()
    for (k, solve) in enumerate(solves)
        result = evaluate_steady(run, settings, solve, k)
        key = (solve.column, solve.floor)
        solve.input == "nominal" && (nominals[key] = result)
        append_output(run, "sensitivities.csv", sensitivity_line(settings, solve, k, result, nominals[key]))
    end
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/input_authority_steady.jl <config.toml>")
    main(only(ARGS))
end
