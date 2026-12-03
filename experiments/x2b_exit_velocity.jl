# Analysis X2b of the haghpanah2013 case, for hypothesis H3: the steady-state exit velocity
# of the breakthrough (spec Sec. 7.1) in closed form, (X2b-1), against the Figure 4a exit
# velocity after the heat front, read by reference id from the config's reference file,
# which is only read; the interval of the Darcy group β the reading admits, (X2b-2); and the
# same at the two rounding corners of r_p, ε and μ. Derivation:
# docs/derivations/haghpanah2013-x2b-exit-velocity.md; test list:
# docs/plans/haghpanah2013-reproduction-x2b-tests.md (Sec. 2). Every result is conditional
# on SS1 and SS2 (derivation Sec. 5). Readings of T/T0 and y_CO2 at the exit at tau = 6000
# that the config lists (question 3 (b)) are recorded next to the result with whether each
# agrees with SS1; they do not enter the closed form. Nothing is simulated and Mocca is not
# loaded. Writes summary.toml.
#
#     julia --project experiments/x2b_exit_velocity.jl experiments/configs/x2b_exit_velocity.toml
using CO2CaptureAdsorptionModels
using TOML: TOML

# config_table, config_departures (config_checks.jl), execution_settings and
# apply_execution (A2b W7), without experiments/common/haghpanah2013.jl and Mocca.
# Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "execution.jl"))

const CCAM = CO2CaptureAdsorptionModels

"""
    X2B_KEYS -> Dict{String, Vector{String}}

The entries of each part of an x2b config: the top level and its tables. Every entry is
required and no other is accepted. `[departures]` is read by `config_departures` and
checked by `apply_departures`.
"""
const X2B_KEYS = Dict(
    "top level" => ["seed", "case", "comparison", "rounding", "execution", "departures"],
    "[case]" => ["spec", "parameter_set", "reference_file"],
    "[comparison]" => ["reference_id", "exit_T_ids", "exit_y_ids"],
    "[rounding]" => ["h_r_p", "h_eps", "h_mu"],
    "[execution]" => ["julia_threads", "blas_threads"],
)

"""
    X2B_REFERENCE_ID -> String

The one exit-velocity entry X2b compares, v/v0 at the column exit at tau = 6000, after the
heat front: the only one at the full steady state (test list question 2; derivation
Sec. 6).
"""
const X2B_REFERENCE_ID = "v2-v-tau6000"

"""
    X2B_UNIT -> String

The unit every entry X2b reads must have: 1, as the reference format writes it.
"""
const X2B_UNIT = "1"

"""
    X2B_LABEL -> String

The label of every X2b result: the Figure 4a exit velocities are seen data (plan Sec. 1).
"""
const X2B_LABEL = "seen data: calibration fit, not confirmation"

"""
    X2B_CONDITIONAL_ON -> String

The assumptions every X2b result rests on (derivation Sec. 5).
"""
const X2B_CONDITIONAL_ON = "SS1 (steady state at tau = 6000) and SS2 (continuous model), derivation Sec. 5"

"""
    X2B_BETA_INTERVAL -> String

How the interval of β and its factors are to be read (derivation Sec. 4.4; default D1).
"""
const X2B_BETA_INTERVAL = "calibration on seen data; one equivalence class of inputs with the same Darcy group beta"

"""
    x2b_check_keys(table::AbstractDict, part::AbstractString) -> AbstractDict

`table`, or an `ArgumentError` naming the part of the config and the key, if an entry of
`X2B_KEYS[part]` is missing or an entry not in it is present.
"""
function x2b_check_keys(table::AbstractDict, part::AbstractString)
    known = X2B_KEYS[part]
    for key in known
        haskey(table, key) || throw(ArgumentError("the x2b config's $part has no entry `$key`"))
    end
    unknown = sort!([key for key in keys(table) if !(key in known)])
    isempty(unknown) ||
        throw(ArgumentError("the x2b config's $part has unknown entries $(join(unknown, ", ")); the entries are $(join(known, ", "))"))
    return table
end

"""
    x2b_table(config::AbstractDict, name::AbstractString) -> AbstractDict

The table `[name]` of the config, with its entries checked by `x2b_check_keys`.
"""
function x2b_table(config::AbstractDict, name::AbstractString)
    table = config[name]
    table isa AbstractDict || throw(ArgumentError("the x2b config's `$name` must be a table [$name], got $(repr(table))"))
    return x2b_check_keys(table, "[$name]")
end

"""
    x2b_half_digit(rounding::AbstractDict, key::AbstractString, unit::AbstractString) -> Float64

The entry `key` of the config's `[rounding]` table, a half-digit, as a finite
non-negative number in `unit`.
"""
function x2b_half_digit(rounding::AbstractDict, key::AbstractString, unit::AbstractString)
    value = rounding[key]
    (value isa Real && !(value isa Bool) && isfinite(value) && value >= 0) ||
        throw(ArgumentError("the x2b config's [rounding] $key must be a non-negative number in $unit, got $(repr(value))"))
    return Float64(value)
end

"""
    x2b_entry(entries::AbstractDict{<:AbstractString, <:ReferenceEntry}, id::Any, role::AbstractString) -> ReferenceEntry

The reference entry `id` of `entries`, checked for its `role` in the comparison (named in
the errors): refused, naming the id, if it is unknown, excluded, a one-sided bound or not
in unit 1.
"""
function x2b_entry(entries::AbstractDict{<:AbstractString, <:ReferenceEntry}, id::Any, role::AbstractString)
    id isa AbstractString || throw(ArgumentError("the x2b config's $role must be a reference id (a string), got $(repr(id))"))
    haskey(entries, id) || throw(ArgumentError("the x2b config's $role names the unknown reference id $(repr(id))"))
    entry = entries[id]
    refuse(reason::AbstractString) = throw(ArgumentError("reference entry $(repr(id)), the config's $role: $reason"))
    entry.excluded === nothing || refuse("the entry is excluded ($(entry.excluded))")
    entry.bound === nothing ||
        refuse("the entry is a one-sided bound ($(entry.bound)); the comparison is two-sided (derivation Sec. 5)")
    entry.unit == X2B_UNIT || refuse("the unit is $(repr(entry.unit)), not $(repr(X2B_UNIT))")
    return entry
end

"""
    x2b_exit_ids(comparison::AbstractDict, key::AbstractString) -> Vector{String}

The entry `key` of the config's `[comparison]` table, a list of reference ids (possibly
empty), or an `ArgumentError` naming the key.
"""
function x2b_exit_ids(comparison::AbstractDict, key::AbstractString)
    ids = comparison[key]
    (ids isa AbstractVector && all(id -> id isa AbstractString, ids)) ||
        throw(ArgumentError("the x2b config's [comparison] $key must be a list of reference ids, got $(repr(ids))"))
    return String.(ids)
end

"""
    x2b_settings(config::AbstractDict, repository::AbstractString) -> NamedTuple

The checked settings of a parsed x2b `config`, with its `reference_file` read relative to
the `repository` root (an absolute path is kept):
- `stated`: the stated inputs, `haghpanah2013_parameters()`; `p`: the same with the
  config's departures applied; `changes`, the departures as `apply_departures` takes them,
  and `departures`, the list it returns for the stated inputs;
- `entry`: the reference entry compared, `v2-v-tau6000`;
- `exit_readings`: per listed id of `exit_T_ids`, then of `exit_y_ids`, the `entry`, the
  `quantity` (`"T/T0"` or `"y_CO2"`) and the value SS1 `assumed` for it, 1 for T/T0
  (derivation Sec. 3.5) and y_feed of `p` for y_CO2 (Sec. 3.4);
- `h_r_p` (m), `h_ε` (1), `h_μ` (Pa s): the half-digits of `rounding_corners`.

Every key is required and unknown keys are refused, naming them. `[case]` must name the
spec `haghpanah2013`, the parameter set `base` and an existing reference file. The
compared entry must be `v2-v-tau6000` (question 2), and neither excluded, a one-sided
bound, in a unit other than 1, nor with an rtol other than 0. Each exit reading must be
known, not excluded, not a bound and in unit 1, and no id may be listed twice, nor be the
compared entry. Half-digits must be non-negative; departures must name known fields
(`apply_departures`); the thread counts of `[execution]` must be positive integers
(`execution_settings`, A2b W7). Whether `julia_threads` matches the running process is
checked by `apply_execution` in `main`.
"""
function x2b_settings(config::AbstractDict, repository::AbstractString)
    x2b_check_keys(config, "top level")
    CCAM.config_seed(config)

    case = x2b_table(config, "case")
    case["spec"] == "haghpanah2013" ||
        throw(ArgumentError("the x2b config's [case] spec must be \"haghpanah2013\", got $(repr(case["spec"]))"))
    case["parameter_set"] == "base" ||
        throw(ArgumentError("the x2b config's [case] parameter_set must be \"base\", got $(repr(case["parameter_set"]))"))
    reference_file = case["reference_file"]
    reference_file isa AbstractString ||
        throw(ArgumentError("the x2b config's [case] reference_file must be a path, got $(repr(reference_file))"))
    reference_path = joinpath(repository, reference_file)
    isfile(reference_path) ||
        throw(ArgumentError("the x2b config's [case] reference_file $(repr(reference_file)) does not exist ($(repr(reference_path)))"))
    entries = Dict(entry.id => entry for entry in load_reference(reference_path))

    comparison = x2b_table(config, "comparison")
    id = comparison["reference_id"]
    entry = x2b_entry(entries, id, "[comparison] reference_id")
    id == X2B_REFERENCE_ID || throw(
        ArgumentError(
            "the x2b config's [comparison] reference_id is $(repr(id)); X2b compares only $(repr(X2B_REFERENCE_ID)), the exit velocity at the full steady state (test list question 2; derivation Sec. 6)"
        )
    )
    entry.rtol == 0 || throw(
        ArgumentError("reference entry $(repr(id)): rtol = $(entry.rtol), not 0; the comparison uses the interval V ± atol (derivation Sec. 5)")
    )
    T_ids = x2b_exit_ids(comparison, "exit_T_ids")
    y_ids = x2b_exit_ids(comparison, "exit_y_ids")
    seen = Set([String(id)])
    for listed in (T_ids..., y_ids...)
        listed in seen &&
            throw(ArgumentError("the x2b config's [comparison] lists the reference id $(repr(listed)) more than once"))
        push!(seen, listed)
    end
    T_entries = [x2b_entry(entries, listed, "[comparison] exit_T_ids") for listed in T_ids]
    y_entries = [x2b_entry(entries, listed, "[comparison] exit_y_ids") for listed in y_ids]

    rounding = x2b_table(config, "rounding")
    h_r_p = x2b_half_digit(rounding, "h_r_p", "m")
    h_ε = x2b_half_digit(rounding, "h_eps", "1")
    h_μ = x2b_half_digit(rounding, "h_mu", "Pa s")

    x2b_table(config, "execution")
    execution_settings(config)

    stated = haghpanah2013_parameters()
    changes = config_departures(config)
    p, departures = apply_departures(stated, changes)
    # The corners exist for these half-digits, with the departures applied to each.
    for corner in rounding_corners(stated, h_r_p, h_ε, h_μ)
        apply_departures(corner, changes)
    end

    # SS1 takes T/T0 = 1 (derivation Sec. 3.5) and y_CO2 = y_feed (Sec. 3.4) at the exit.
    exit_readings = [
        [(; entry = e, quantity = "T/T0", assumed = one(p.operating.y_feed)) for e in T_entries];
        [(; entry = e, quantity = "y_CO2", assumed = p.operating.y_feed) for e in y_entries]
    ]
    return (; stated, p, changes, departures, entry, exit_readings, h_r_p, h_ε, h_μ)
end

"""
    x2b_corner_table(q::Haghpanah2013Parameters, V::Real, atol::Real) -> Dict{String, Any}

The results at one rounding corner `q`, after the run's departures: its r_p (m), ε (1),
μ (Pa s), β (1), and from `exit_velocity_summary` against the reading `V` with `atol`
(1), the exit velocity, the distance and whether it is consistent with the reading.
"""
function x2b_corner_table(q::Haghpanah2013Parameters, V::Real, atol::Real)
    β = darcy_group(q)
    s = exit_velocity_summary(β, V, atol)
    return Dict{String, Any}(
        "r_p" => q.column.r_p, "eps" => q.column.ε, "mu" => q.column.μ, "beta" => β,
        "v_exit" => s.v_exit, "distance" => s.distance, "consistent" => s.consistent,
    )
end

"""
    x2b_summary(settings::NamedTuple) -> Dict{String, Any}

The contents of `summary.toml` (derivation Sec. 7; test list Sec. 2):
- `label`, `conditional_on` and `beta_interval`: how the results are to be read;
- `reference`: the id, value, atol (1) and how the reading was obtained;
- `nominal`: at the inputs with the run's departures, β, the exit velocity, the distance,
  whether it is consistent, the interval `beta_lo`, `beta_hi` of β the reading admits and
  the same as factors on β (all 1);
- `corners`: `lowest` and `highest`, the corners of `rounding_corners` of the stated
  inputs, each after the run's departures (`x2b_corner_table`); the departure lists
  returned for the corners are discarded, since their spec values would be corner values;
- `excluded`: `excluded_by_reading` on the exit velocities at the two corners;
- `departures`: the departures of the run, as the provenance records them;
- `exit_readings`: per listed reading, its id, quantity, value, atol, rtol, how it was
  obtained, the value SS1 assumes and whether that agrees with the reading by the
  two-sided rule of test/reference/README.md (`reference_check`).
"""
function x2b_summary(settings::NamedTuple)
    entry = settings.entry
    V, atol = entry.value, entry.atol
    β = darcy_group(settings.p)
    s = exit_velocity_summary(β, V, atol)
    nominal = Dict{String, Any}(
        "beta" => β, "v_exit" => s.v_exit, "distance" => s.distance, "consistent" => s.consistent,
        "beta_lo" => s.β_lo, "beta_hi" => s.β_hi, "factor_lo" => s.factor_lo, "factor_hi" => s.factor_hi,
    )
    lowest, highest = map(rounding_corners(settings.stated, settings.h_r_p, settings.h_ε, settings.h_μ)) do corner
        q, _ = apply_departures(corner, settings.changes)
        x2b_corner_table(q, V, atol)
    end
    excluded = excluded_by_reading(lowest["v_exit"], highest["v_exit"], V, atol)
    exit_readings = [
        Dict{String, Any}(
            "reference_id" => r.entry.id, "quantity" => r.quantity, "value" => r.entry.value, "atol" => r.entry.atol,
            "rtol" => r.entry.rtol, "obtained" => r.entry.obtained, "assumed" => r.assumed,
            "agrees" => reference_check(r.entry, r.assumed).status == REFERENCE_PASS,
        ) for r in settings.exit_readings
    ]
    return Dict{String, Any}(
        "label" => X2B_LABEL,
        "conditional_on" => X2B_CONDITIONAL_ON,
        "beta_interval" => X2B_BETA_INTERVAL,
        "reference" => Dict{String, Any}("id" => entry.id, "value" => V, "atol" => atol, "obtained" => entry.obtained),
        "nominal" => nominal,
        "corners" => Dict{String, Any}("lowest" => lowest, "highest" => highest),
        "excluded" => excluded,
        "departures" => CCAM.departure_tables(settings.departures),
        "exit_readings" => exit_readings,
    )
end

"""
    main(config_path::AbstractString) -> String

Run X2b with the config at `config_path` in a new run directory: check the config
(`x2b_settings`), apply its thread settings (`apply_execution`), compute the summary,
write `summary.toml`, and return the run directory. The config is checked, the thread
settings applied and every result computed before the run directory is made, so an input
error leaves none.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    settings = x2b_settings(config, pkgdir(CO2CaptureAdsorptionModels))
    apply_execution(config)
    summary = x2b_summary(settings)
    # Nothing is random: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("x2b_exit_velocity", config_path; departures = settings.departures)
    write_output(run, "summary.toml", sprint(io -> TOML.print(io, summary; sorted = true)))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/x2b_exit_velocity.jl <config.toml>")
    main(only(ARGS))
end
