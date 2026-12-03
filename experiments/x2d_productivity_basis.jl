# Analysis X2d of the haghpanah2013 case, for decision 8 (the productivity basis, M5): at
# each Table 6 row with a productivity, the CO2 per cycle each reading of the adsorbent
# volume implies (Eq. (71) inverted), against the upper bound n_max of
# docs/derivations/haghpanah2013-x2d-productivity-bound.md and its break-even temperature
# T*. The productivities are read by reference id from the config's reference file, which
# is only read. Nothing is simulated and Mocca is not called. Writes n_max_grid.csv and
# summary.toml (test list docs/plans/haghpanah2013-reproduction-x2d-tests.md, Sec. 2).
#
#     julia --project experiments/x2d_productivity_basis.jl experiments/configs/x2d_productivity_basis.toml
using CO2CaptureAdsorptionModels
using TOML: TOML

# execution_settings and apply_execution (A2b W7), without experiments/common/haghpanah2013.jl
# and Mocca. Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "execution.jl"))

const CCAM = CO2CaptureAdsorptionModels

"""
    X2D_KEYS -> Dict{String, Vector{String}}

The entries of each part of an x2d config: the top level, its tables and each `[[rows]]`
table. Every entry is required and no other is accepted.
"""
const X2D_KEYS = Dict(
    "top level" => ["seed", "case", "rows", "bound", "numerics", "rounding", "execution", "departures"],
    "[case]" => ["spec", "parameter_set", "reference_file"],
    "[[rows]]" => ["P_L", "reference_id"],
    "[bound]" => ["readings", "T_min_start", "T_min_stop", "T_min_step", "T_min_last", "delta", "s"],
    "[numerics]" => ["T_lo", "T_hi", "atol"],
    "[rounding]" => ["h_v_feed", "h_P_H"],
    "[execution]" => ["julia_threads", "blas_threads"],
)

"""
    X2D_READINGS -> Tuple{String, String}

The readings of the adsorbent volume of Eq. (71) a config may name: M5 (a) `"bed"` and
M5 (b) `"solid"`, as `adsorbent_volume` takes them.
"""
const X2D_READINGS = ("bed", "solid")

"""
    X2D_CASES -> Tuple{String, String}

The cases of E3 reported for each reading: `"E3a"`, the spec's resolution (amounts in
mol), and `"E3_printed"`, the rejected reading as printed (derivation Sec. 3).
"""
const X2D_CASES = ("E3a", "E3_printed")

"""
    X2D_CORNERS -> Tuple{String, String}

The corners of the intervals on Pr, v_feed and P_H that span the range of T* (test list
question 5): `"highest"` (Pr - atol, v_feed + h, P_H + h) and `"lowest"` (Pr + atol,
v_feed - h, P_H - h).
"""
const X2D_CORNERS = ("highest", "lowest")

"""
    X2D_UNIT -> String

The unit a productivity entry of the reference file must have, mol m⁻³ s⁻¹ as the
reference format writes it.
"""
const X2D_UNIT = "mol/(m3 s)"

"""
    X2D_ROWS_WITHOUT_PRODUCTIVITY -> Tuple{Float64, Float64}

P_L in Pa of the Table 6 rows that have no productivity, printed (V8) or digitised (V11):
0.005 and 0.01 bar (test list question 2).
"""
const X2D_ROWS_WITHOUT_PRODUCTIVITY = (5.0e2, 1.0e3)

"""
    PA_PER_BAR -> Float64

Pascals per bar: converts the P_L of a reference entry's `conditions` to Pa.
"""
const PA_PER_BAR = 1.0e5

"""
    x2d_check_keys(table::AbstractDict, part::AbstractString) -> AbstractDict

`table`, or an `ArgumentError` naming the part of the config and the key, if an entry of
`X2D_KEYS[part]` is missing or an entry not in it is present.
"""
function x2d_check_keys(table::AbstractDict, part::AbstractString)
    known = X2D_KEYS[part]
    for key in known
        haskey(table, key) || throw(ArgumentError("the x2d config's $part has no entry `$key`"))
    end
    unknown = sort!([key for key in keys(table) if !(key in known)])
    isempty(unknown) ||
        throw(ArgumentError("the x2d config's $part has unknown entries $(join(unknown, ", ")); the entries are $(join(known, ", "))"))
    return table
end

"""
    x2d_table(config::AbstractDict, name::AbstractString) -> AbstractDict

The table `[name]` of the config, with its entries checked by `x2d_check_keys`.
"""
function x2d_table(config::AbstractDict, name::AbstractString)
    table = config[name]
    table isa AbstractDict || throw(ArgumentError("the x2d config's `$name` must be a table [$name], got $(repr(table))"))
    return x2d_check_keys(table, "[$name]")
end

"""
    x2d_number(table::AbstractDict, part::AbstractString, key::AbstractString, unit::AbstractString; positive::Bool) -> Float64

The entry `key` of the config `table` (the part `part`) as a finite real number in
`unit`, which must be positive (`positive = true`) or non-negative.
"""
function x2d_number(table::AbstractDict, part::AbstractString, key::AbstractString, unit::AbstractString; positive::Bool)
    value = table[key]
    valid = value isa Real && !(value isa Bool) && isfinite(value) && (positive ? value > 0 : value >= 0)
    valid || throw(
        ArgumentError("the x2d config's $part $key must be a $(positive ? "positive" : "non-negative") number in $unit, got $(repr(value))")
    )
    return Float64(value)
end

"""
    x2d_conditions_P_L(entry::ReferenceEntry) -> Tuple{String, Float64}

The text `"<x> bar"` of `P_L = <x> bar` in the reference entry's `conditions`, and that
P_L in Pa. Throws, naming the entry, if its conditions give no P_L in bar.
"""
function x2d_conditions_P_L(entry::ReferenceEntry)
    found = match(r"P_L = ([0-9]+(?:\.[0-9]*)?(?:[eE][-+]?[0-9]+)?) bar", entry.conditions)
    found === nothing && throw(
        ArgumentError("reference entry $(repr(entry.id)): its conditions $(repr(entry.conditions)) give no \"P_L = <x> bar\"")
    )
    text = only(found.captures)
    return "$text bar", parse(Float64, text) * PA_PER_BAR
end

"""
    x2d_row(raw::Any, entries::AbstractDict{<:AbstractString, <:ReferenceEntry}) -> NamedTuple

One `[[rows]]` table `raw` checked against the reference `entries` by id: its `P_L` (Pa)
and `reference_id`, and the entry. Refused, naming the id or the value: an unknown id; an
entry with `excluded` set, a one-sided `bound`, a unit other than mol/(m3 s), or an `rtol`
other than 0, since the interval is value ± atol; an entry whose conditions give another
P_L (both values named); and a row with no productivity (0.005 or 0.01 bar).
"""
function x2d_row(raw::Any, entries::AbstractDict{<:AbstractString, <:ReferenceEntry})
    raw isa AbstractDict || throw(ArgumentError("each [[rows]] entry of the x2d config must be a table, got $(repr(raw))"))
    x2d_check_keys(raw, "[[rows]]")
    P_L = x2d_number(raw, "[[rows]]", "P_L", "Pa"; positive = true)
    id = raw["reference_id"]
    id isa AbstractString || throw(ArgumentError("the x2d config's [[rows]] reference_id must be a string, got $(repr(id))"))
    haskey(entries, id) || throw(ArgumentError("the x2d config's row at P_L = $P_L Pa names the unknown reference id $(repr(id))"))
    entry = entries[id]
    refuse(reason::AbstractString) = throw(ArgumentError("reference entry $(repr(id)), row P_L = $P_L Pa: $reason"))
    entry.excluded === nothing || refuse("the entry is excluded ($(entry.excluded))")
    entry.bound === nothing || refuse("the entry is a one-sided bound ($(entry.bound)); the run needs value ± atol")
    entry.unit == X2D_UNIT || refuse("the unit is $(repr(entry.unit)), not $(repr(X2D_UNIT))")
    entry.rtol == 0 || refuse("rtol = $(entry.rtol), not 0; the interval Pr ± atol would be too narrow")
    text, P_L_entry = x2d_conditions_P_L(entry)
    # A relative 1e-12, as table6_operating matches P_L: 0.07 bar × 1e5 is not exactly 7000.
    isapprox(P_L, P_L_entry; rtol = 1.0e-12) || refuse("the entry's conditions give P_L = $text, the row P_L = $P_L Pa")
    any(P -> isapprox(P_L, P; rtol = 1.0e-12), X2D_ROWS_WITHOUT_PRODUCTIVITY) &&
        refuse("the Table 6 row at P_L = $P_L Pa has no productivity (test list question 2)")
    return (; P_L, reference_id = String(id), entry)
end

"""
    x2d_settings(config::AbstractDict, repository::AbstractString) -> NamedTuple

The checked settings of a parsed x2d `config`, with its `reference_file` read relative to
the `repository` root (an absolute path is kept):
- `rows`: per row, `P_L` (Pa), `reference_id` and the reference `entry`;
- `readings`; `T_min`, the grid in K (start to stop by step, then the last point);
- `delta` (1), `s` (1); `T_lo`, `T_hi`, `atol` (K); `h_v_feed` (m s⁻¹), `h_P_H` (Pa).

Every key is required and unknown keys are refused, naming them. `[case]` must name the
spec `haghpanah2013`, the parameter set `table6` and an existing reference file;
`[departures]` must be empty; rows are checked by `x2d_row`, must not repeat a P_L, and
the Table 6 row of each must exist; readings must be `bed` or `solid`; the thread counts
of `[execution]` must be positive integers (`execution_settings`, A2b W7). Whether
`julia_threads` matches the running process is checked by `apply_execution` in `main`.
"""
function x2d_settings(config::AbstractDict, repository::AbstractString)
    x2d_check_keys(config, "top level")
    CCAM.config_seed(config)

    case = x2d_table(config, "case")
    case["spec"] == "haghpanah2013" ||
        throw(ArgumentError("the x2d config's [case] spec must be \"haghpanah2013\", got $(repr(case["spec"]))"))
    case["parameter_set"] == "table6" ||
        throw(ArgumentError("the x2d config's [case] parameter_set must be \"table6\", got $(repr(case["parameter_set"]))"))
    reference_file = case["reference_file"]
    reference_file isa AbstractString ||
        throw(ArgumentError("the x2d config's [case] reference_file must be a path, got $(repr(reference_file))"))
    reference_path = joinpath(repository, reference_file)
    isfile(reference_path) ||
        throw(ArgumentError("the x2d config's [case] reference_file $(repr(reference_file)) does not exist ($(repr(reference_path)))"))
    entries = Dict(entry.id => entry for entry in load_reference(reference_path))

    departures = config["departures"]
    (departures isa AbstractDict && isempty(departures)) || throw(
        ArgumentError("the x2d config's [departures] must be an empty table (decision 9), got $(repr(departures))")
    )

    raw_rows = config["rows"]
    (raw_rows isa AbstractVector && !isempty(raw_rows)) ||
        throw(ArgumentError("the x2d config's rows must be one or more [[rows]] tables, got $(repr(raw_rows))"))
    rows = [x2d_row(raw, entries) for raw in raw_rows]
    for (k, row) in enumerate(rows)
        any(other -> isapprox(other.P_L, row.P_L; rtol = 1.0e-12), rows[1:(k - 1)]) &&
            throw(ArgumentError("the x2d config has two rows at P_L = $(row.P_L) Pa"))
        table6_operating(row.P_L)
    end

    bound = x2d_table(config, "bound")
    readings = bound["readings"]
    (readings isa AbstractVector && !isempty(readings) && allunique(readings)) ||
        throw(ArgumentError("the x2d config's [bound] readings must be a non-empty list without repeats, got $(repr(readings))"))
    for reading in readings
        reading in X2D_READINGS ||
            throw(ArgumentError("the x2d config's [bound] readings has the unknown reading $(repr(reading)); the readings are $(join(X2D_READINGS, ", "))"))
    end
    T_min_start = x2d_number(bound, "[bound]", "T_min_start", "K"; positive = true)
    T_min_stop = x2d_number(bound, "[bound]", "T_min_stop", "K"; positive = true)
    T_min_step = x2d_number(bound, "[bound]", "T_min_step", "K"; positive = true)
    T_min_last = x2d_number(bound, "[bound]", "T_min_last", "K"; positive = true)
    T_min_start <= T_min_stop < T_min_last || throw(
        ArgumentError(
            "the x2d config's [bound] needs T_min_start <= T_min_stop < T_min_last, got $T_min_start K, $T_min_stop K and $T_min_last K"
        )
    )
    delta = bound["delta"]
    (delta isa AbstractVector && !isempty(delta) && allunique(delta)) ||
        throw(ArgumentError("the x2d config's [bound] delta must be a non-empty list without repeats, got $(repr(delta))"))
    delta = [x2d_number(Dict("delta" => δ), "[bound]", "delta", "1"; positive = false) for δ in delta]
    s = x2d_number(bound, "[bound]", "s", "1"; positive = false)

    numerics = x2d_table(config, "numerics")
    T_lo = x2d_number(numerics, "[numerics]", "T_lo", "K"; positive = true)
    T_hi = x2d_number(numerics, "[numerics]", "T_hi", "K"; positive = true)
    T_lo < T_hi || throw(ArgumentError("the x2d config's [numerics] needs T_lo < T_hi, got $T_lo K and $T_hi K"))
    atol = x2d_number(numerics, "[numerics]", "atol", "K"; positive = true)

    rounding = x2d_table(config, "rounding")
    h_v_feed = x2d_number(rounding, "[rounding]", "h_v_feed", "m s⁻¹"; positive = true)
    h_P_H = x2d_number(rounding, "[rounding]", "h_P_H", "Pa"; positive = true)

    x2d_table(config, "execution")
    execution_settings(config)

    T_min = [collect(T_min_start:T_min_step:T_min_stop); T_min_last]
    return (;
        rows, readings = String.(readings), T_min, delta, s, T_lo, T_hi, atol, h_v_feed, h_P_H,
    )
end

"""
    x2d_corner(entry::ReferenceEntry, o::OperatingParameters, h_v_feed::Real, h_P_H::Real, corner::AbstractString) -> Tuple{Real, OperatingParameters}

The productivity Pr (mol m⁻³ s⁻¹) and the operating group at a corner of `X2D_CORNERS`:
Pr = value ∓ atol of the reference `entry`, and a copy of the row's group `o` with
v_feed ± `h_v_feed` (m s⁻¹) and P_H ± `h_P_H` (Pa), half the last printed digit of
Table 6 (test list question 5).
"""
function x2d_corner(entry::ReferenceEntry, o::OperatingParameters, h_v_feed::Real, h_P_H::Real, corner::AbstractString)
    sign = corner == "highest" ? 1 : corner == "lowest" ? -1 : throw(ArgumentError("unknown corner $(repr(corner))"))
    Pr = sign == 1 ? entry.value - entry.atol : entry.value + entry.atol
    v_feed = sign == 1 ? o.v_feed + h_v_feed : o.v_feed - h_v_feed
    P_H = sign == 1 ? o.P_H + h_P_H : o.P_H - h_P_H
    return Pr, OperatingParameters(P_H, o.P_I, o.P_L, v_feed, o.y_feed, o.λ, o.t_press, o.t_ads, o.t_bd, o.t_evac)
end

"""
    x2d_n_req(case::AbstractString, Pr::Real, V_ads::Real, o::OperatingParameters, c::ColumnParameters) -> Real

The CO2 per cycle (mol) implied by the productivity `Pr` (mol m⁻³ s⁻¹) for the adsorbent
volume `V_ads` (m³) and the operating group `o`, under the E3 `case` of `X2D_CASES`; the
E3-as-printed companion takes L (m) of `c` and v_0 = v_feed (m s⁻¹) of `o`.
"""
function x2d_n_req(case::AbstractString, Pr::Real, V_ads::Real, o::OperatingParameters, c::ColumnParameters)
    case == "E3a" && return implied_CO2_per_cycle(Pr, V_ads, CCAM.t_cycle(o))
    case == "E3_printed" && return implied_CO2_per_cycle_E3_printed(Pr, V_ads, CCAM.t_cycle(o), c.L, o.v_feed)
    throw(ArgumentError("unknown E3 case $(repr(case))"))
end

"""
    x2d_n_max_grid(settings::NamedTuple) -> String

`n_max_grid.csv`: for each row, T_min of the grid and δ, `recovered_CO2_bound` (mol) at
the row's Table 6 operating group, with P_max = `bound_pressure(o, δ)`. Columns P_L_Pa,
T_min_K, delta, n_max_mol; numbers in full precision.
"""
function x2d_n_max_grid(settings::NamedTuple)
    io = IOBuffer()
    println(io, "P_L_Pa,T_min_K,delta,n_max_mol")
    for row in settings.rows
        p = haghpanah2013_parameters(table6_operating(row.P_L))
        o, c, iso = p.operating, p.column, haghpanah2013_isotherm(p)
        for T_min in settings.T_min, δ in settings.delta
            n_max = recovered_CO2_bound(o, c, iso, T_min, bound_pressure(o, δ), settings.s)
            println(io, join(string.((row.P_L, T_min, δ, n_max)), ','))
        end
    end
    return String(take!(io))
end

"""
    x2d_summary(settings::NamedTuple) -> Dict{String, Any}

The contents of `summary.toml`:
- `rows`: per row, P_L (Pa), the reference id, the productivity and its interval ends
  value ± atol (mol m⁻³ s⁻¹), and whether it was printed or digitised;
- `results`: per row, reading, E3 case, δ and corner, the corner's productivity
  (mol m⁻³ s⁻¹), v_feed (m s⁻¹) and P_H (Pa), P_max (Pa), n_req (mol), and the fields of
  `break_even_summary`: T_star (K, or its one-sided outcome), n_max_T_lo and n_max_T_hi
  (mol), and above_T_feed.
"""
function x2d_summary(settings::NamedTuple)
    rows = Dict{String, Any}[]
    results = Dict{String, Any}[]
    for row in settings.rows
        entry = row.entry
        push!(
            rows, Dict{String, Any}(
                "P_L" => row.P_L, "reference_id" => row.reference_id, "productivity" => entry.value,
                "productivity_low" => entry.value - entry.atol, "productivity_high" => entry.value + entry.atol,
                "obtained" => entry.obtained,
            )
        )
        p = haghpanah2013_parameters(table6_operating(row.P_L))
        c, iso = p.column, haghpanah2013_isotherm(p)
        for reading in settings.readings, case in X2D_CASES, δ in settings.delta, corner in X2D_CORNERS
            Pr, o = x2d_corner(entry, p.operating, settings.h_v_feed, settings.h_P_H, corner)
            n_req = x2d_n_req(case, Pr, adsorbent_volume(c, Symbol(reading)), o, c)
            P_max = bound_pressure(o, δ)
            outcome = break_even_summary(n_req, o, c, iso, P_max, settings.s; settings.T_lo, settings.T_hi, settings.atol)
            push!(
                results, Dict{String, Any}(
                    "P_L" => row.P_L, "reading" => reading, "case" => case, "delta" => δ, "corner" => corner,
                    "productivity" => Pr, "v_feed" => o.v_feed, "P_H" => o.P_H, "P_max" => P_max, "n_req" => n_req,
                    "T_star" => outcome.T_star, "n_max_T_lo" => outcome.n_max_T_lo,
                    "n_max_T_hi" => outcome.n_max_T_hi, "above_T_feed" => outcome.above_T_feed,
                )
            )
        end
    end
    return Dict{String, Any}("rows" => rows, "results" => results)
end

"""
    main(config_path::AbstractString) -> String

Run X2d with the config at `config_path` in a new run directory: check the config
(`x2d_settings`), apply its thread settings (`apply_execution`), compute the n_max grid
and the summary, write `n_max_grid.csv` and `summary.toml`, and return the run
directory. The config is checked, the thread settings applied and every result computed
before the run directory is made, so an input error leaves none.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    settings = x2d_settings(config, pkgdir(CO2CaptureAdsorptionModels))
    apply_execution(config)
    grid = x2d_n_max_grid(settings)
    summary = x2d_summary(settings)
    # Nothing is random: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("x2d_productivity_basis", config_path)
    write_output(run, "n_max_grid.csv", grid)
    write_output(run, "summary.toml", sprint(io -> TOML.print(io, summary; sorted = true)))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/x2d_productivity_basis.jl <config.toml>")
    main(only(ARGS))
end
