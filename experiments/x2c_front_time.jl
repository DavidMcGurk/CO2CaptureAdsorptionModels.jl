# Analysis X2c of the haghpanah2013 case, for hypothesis H1 (the capacity basis, spec E1):
# the stoichiometric time Θ_P of the breakthrough at the feed state, (X2c-5), for each
# reading of the basis and at the two rounding corners of ε, and the interval (X2c-6) of
# the final inventory Θ_f, against the CO2 retained over the whole V2 exit curve, Θ_V2 of
# (X2c-8), bounded by (X2c-9) from the V2 entries, which are read by reference id from the
# config's reference file, which is only read; and the break-even excess E* = Θ_f - Θ_V2
# (derivation Sec. 7). The final exit velocity r_f is read from v2-v-tau6000 (question
# 3 (a)). v2-T-tau6000 and v2-y-tau6000, at tau_e, are recorded as the check of J1 and
# enter no bound (question 4 (a)). Derivation:
# docs/derivations/haghpanah2013-x2c-front-time.md; test list and decisions:
# docs/plans/haghpanah2013-reproduction-x2c-tests.md (Sec. 2).
# Every result is conditional on J1-J5 (derivation Sec. 6). Nothing is simulated and Mocca
# is not loaded. Writes summary.toml and envelope.csv.
#
#     julia --project experiments/x2c_front_time.jl experiments/configs/x2c_front_time.toml
using CO2CaptureAdsorptionModels
using TOML: TOML

# config_table, config_departures (config_checks.jl), execution_settings and
# apply_execution (A2b W7), without experiments/common/haghpanah2013.jl and Mocca.
# Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "execution.jl"))

const CCAM = CO2CaptureAdsorptionModels

"""
    X2C_KEYS -> Dict{String, Vector{String}}

The entries of each part of an x2c config: the top level and its tables. Every entry is
required and no other is accepted. `[departures]` must be empty (decision 9).
"""
const X2C_KEYS = Dict(
    "top level" => ["seed", "case", "entries", "reconstruction", "readings", "rounding", "execution", "departures"],
    "[case]" => ["spec", "parameter_set", "reference_file"],
    "[entries]" => [
        "y_fixed", "y_crossings", "v_before", "v_plateau", "T_plateau", "v_final", "T_final", "y_final", "W1_crossings", "W2_crossings",
    ],
    "[reconstruction]" => ["W1_end", "W2_start", "W2_end"],
    "[readings]" => ["readings", "check_readings"],
    "[rounding]" => ["h_eps"],
    "[execution]" => ["julia_threads", "blas_threads"],
)

"""
    X2C_ROLES -> Tuple{Vararg{String}}

The roles of `[entries]` (test list Sec. 2), in the order in which their ids are checked.
`T_final` and `y_final` are the check of J1 at τ_e (question 4): they enter no bound.
"""
const X2C_ROLES = (
    "y_fixed", "y_crossings", "v_before", "v_plateau", "T_plateau", "v_final", "T_final", "y_final", "W1_crossings", "W2_crossings",
)

"""
    X2C_SINGLE_ROLES -> Tuple{Vararg{String}}

The roles of `[entries]` that hold one reference id; every other role holds a list.
"""
const X2C_SINGLE_ROLES = ("v_before", "v_final", "T_final", "y_final")

"""
    X2C_NONEMPTY_ROLES -> Tuple{Vararg{String}}

The list roles that need at least one id: the plateau pairs give g_p, and the W1
crossings give the start of W1 (default D3).
"""
const X2C_NONEMPTY_ROLES = ("v_plateau", "T_plateau", "W1_crossings")

"""
    X2C_ROLE_KINDS -> Dict{String, Tuple{Symbol, Tuple{Vararg{String}}}}

The kind of entry each role takes: its form, `:fixed` (a value at a fixed τ) or
`:crossing` (the τ at which a quantity crosses a level), and the quantities allowed.
"""
const X2C_ROLE_KINDS = Dict(
    "y_fixed" => (:fixed, ("y_CO2",)),
    "y_crossings" => (:crossing, ("y_CO2",)),
    "v_before" => (:fixed, ("v/v0",)),
    "v_plateau" => (:fixed, ("v/v0",)),
    "T_plateau" => (:fixed, ("T/T0",)),
    "v_final" => (:fixed, ("v/v0",)),
    "T_final" => (:fixed, ("T/T0",)),
    "y_final" => (:fixed, ("y_CO2",)),
    "W1_crossings" => (:crossing, ("T/T0", "v/v0")),
    "W2_crossings" => (:crossing, ("T/T0", "v/v0")),
)

"""
    X2C_QUANTITIES -> Tuple{Vararg{String}}

The quantities of the V2 entries, as the start of an entry's `quantity` names them.
"""
const X2C_QUANTITIES = ("y_CO2", "T/T0", "v/v0")

"""
    X2C_READINGS -> Tuple{Vararg{String}}

The readings of the capacity basis a config may list (default D1), the bases of
`capacity_basis_factor`.
"""
const X2C_READINGS = ("particle", "double_voidage", "bulk_density", "no_density")

"""
    X2C_CONDITIONAL_ON -> String

The assumptions every X2c result rests on (derivation Sec. 6), when W2 ends at tau_e.
"""
const X2C_CONDITIONAL_ON = "J1-J5 of derivation Sec. 6 (J1 complete breakthrough at tau_e, J2 the inflow, reported as E*, J3 monotone exit, J4 regions of g, J5 discretised results)"

"""
    X2C_CHECK_LABEL -> String

The label of each check reading in the summary (default D1).
"""
const X2C_CHECK_LABEL = "check of default D1: Theta_P(P_H) only, not compared with Theta_V2"

"""
    X2C_ENVELOPE_HEADER -> String

The header of `envelope.csv`: per interval of the merged breakpoints, its ends, y⁻ and y⁺,
and g⁻ and g⁺ at the lower and at the upper end of r_f (all 1).
"""
const X2C_ENVELOPE_HEADER = "tau_start,tau_end,y_lo,y_hi,g_lo_r_f_lo,g_hi_r_f_lo,g_lo_r_f_hi,g_hi_r_f_hi"

"""
    x2c_check_keys(table::AbstractDict, part::AbstractString) -> AbstractDict

`table`, or an `ArgumentError` naming the part of the config and the key, if an entry of
`X2C_KEYS[part]` is missing or an entry not in it is present.
"""
function x2c_check_keys(table::AbstractDict, part::AbstractString)
    known = X2C_KEYS[part]
    for key in known
        haskey(table, key) || throw(ArgumentError("the x2c config's $part has no entry `$key`"))
    end
    unknown = sort!([key for key in keys(table) if !(key in known)])
    isempty(unknown) ||
        throw(ArgumentError("the x2c config's $part has unknown entries $(join(unknown, ", ")); the entries are $(join(known, ", "))"))
    return table
end

"""
    x2c_table(config::AbstractDict, name::AbstractString) -> AbstractDict

The table `[name]` of the config, with its entries checked by `x2c_check_keys`.
"""
function x2c_table(config::AbstractDict, name::AbstractString)
    table = config[name]
    table isa AbstractDict || throw(ArgumentError("the x2c config's `$name` must be a table [$name], got $(repr(table))"))
    return x2c_check_keys(table, "[$name]")
end

"""
    x2c_number(table::AbstractDict, part::AbstractString, key::AbstractString) -> Float64

The entry `key` of the config's table `part`, a finite number (1).
"""
function x2c_number(table::AbstractDict, part::AbstractString, key::AbstractString)
    value = table[key]
    (value isa Real && !(value isa Bool) && isfinite(value)) ||
        throw(ArgumentError("the x2c config's $part $key must be a number (dimensionless), got $(repr(value))"))
    return Float64(value)
end

"""
    x2c_strings(table::AbstractDict, part::AbstractString, key::AbstractString) -> Vector{String}

The entry `key` of the config's table `part`, a list of strings, without repeats.
"""
function x2c_strings(table::AbstractDict, part::AbstractString, key::AbstractString)
    values = table[key]
    (values isa AbstractVector && all(value -> value isa AbstractString, values)) ||
        throw(ArgumentError("the x2c config's $part $key must be a list of strings, got $(repr(values))"))
    for (k, value) in enumerate(values)
        value in values[1:(k - 1)] && throw(ArgumentError("the x2c config's $part $key lists $(repr(value)) more than once"))
    end
    return String.(values)
end

"""
    x2c_role_ids(entries::AbstractDict, role::AbstractString) -> Vector{String}

The reference ids of `role` in the config's `[entries]` table: one id (a string) for the
roles of `X2C_SINGLE_ROLES`, a list of ids for the others, not empty for the roles of
`X2C_NONEMPTY_ROLES`. Repeats are found by the id checks of `x2c_settings`.
"""
function x2c_role_ids(entries::AbstractDict, role::AbstractString)
    ids = entries[role]
    if role in X2C_SINGLE_ROLES
        ids isa AbstractString ||
            throw(ArgumentError("the x2c config's [entries] $role must be one reference id (a string), got $(repr(ids))"))
        return [String(ids)]
    end
    (ids isa AbstractVector && all(id -> id isa AbstractString, ids)) ||
        throw(ArgumentError("the x2c config's [entries] $role must be a list of reference ids, got $(repr(ids))"))
    (role in X2C_NONEMPTY_ROLES && isempty(ids)) &&
        throw(ArgumentError("the x2c config's [entries] $role must list at least one reference id"))
    return String.(ids)
end

"""
    x2c_kind(entry::ReferenceEntry) -> Tuple{Symbol, String}

The form, `:crossing` or `:fixed`, and the quantity (one of `X2C_QUANTITIES`) of a V2
entry, read from its `quantity` (test list Sec. 2): a crossing entry's starts with "tau at
which" followed by the quantity, a fixed-time entry's with the quantity. An entry whose
quantity names none of them is refused, naming it.
"""
function x2c_kind(entry::ReferenceEntry)
    prefix = "tau at which "
    crossing = startswith(entry.quantity, prefix)
    words = split(chopprefix(entry.quantity, prefix))
    quantity = isempty(words) ? "" : String(first(words))
    quantity in X2C_QUANTITIES || throw(
        ArgumentError(
            "reference entry $(repr(entry.id)): its quantity $(repr(entry.quantity)) names none of $(join(X2C_QUANTITIES, ", "))",
        ),
    )
    return (crossing ? :crossing : :fixed), quantity
end

"""
    x2c_form_name(form::Symbol) -> String

The form of a V2 entry in words.
"""
x2c_form_name(form::Symbol) = form === :fixed ? "fixed-time" : "crossing"

"""
    x2c_parsed(entry::ReferenceEntry, form::Symbol) -> Float64

The τ of a fixed-time entry, from `tau = <x>` in its `conditions`, or the level of a
crossing entry, from `crosses <x>` in its `quantity` (1; test list Sec. 2). Refused,
naming the entry, if it gives none.
"""
function x2c_parsed(entry::ReferenceEntry, form::Symbol)
    text, pattern, field = form === :fixed ? (entry.conditions, r"tau = ([-+0-9.eE]+)", "tau = <x>` in its conditions") :
        (entry.quantity, r"crosses ([-+0-9.eE]+)", "crosses <x>` in its quantity")
    m = match(pattern, text)
    value = m === nothing ? nothing : tryparse(Float64, only(m.captures))
    value === nothing && throw(ArgumentError("reference entry $(repr(entry.id)) gives no `$field: $(repr(text))"))
    return value
end

"""
    x2c_entry(entry::ReferenceEntry, role::AbstractString, y_feed::Real) -> NamedTuple

The checks of one entry alone for its `role` (test list Sec. 2), in this order: not
excluded, not a one-sided bound, unit 1, rtol 0, digitised, conditions starting with
`V2:`, of the kind the role takes, with a parsed τ (fixed-time) or level (crossing), and
for `y_crossings` a level in (0, `y_feed`) (1). Returns `(; id, role, entry, form,
quantity, parsed)`, with `parsed` the τ or the level (1). Each refusal names the id and
the role.
"""
function x2c_entry(entry::ReferenceEntry, role::AbstractString, y_feed::Real)
    refuse(reason::AbstractString) = throw(ArgumentError("reference entry $(repr(entry.id)) ($role): $reason"))
    entry.excluded === nothing || refuse("the entry is excluded ($(entry.excluded))")
    entry.bound === nothing || refuse("the entry is a one-sided bound ($(entry.bound)); X2c needs two-sided intervals (derivation Sec. 5.3)")
    entry.unit == "1" || refuse("the unit is $(repr(entry.unit)), not \"1\"")
    entry.rtol == 0 || refuse("rtol = $(entry.rtol) (dimensionless), not 0; the bounds use the interval value ± atol (derivation Sec. 5.3)")
    entry.obtained == "digitised" || refuse("the entry was obtained $(repr(entry.obtained)), not \"digitised\"")
    startswith(entry.conditions, "V2:") || refuse("its conditions $(repr(entry.conditions)) do not start with \"V2:\"")
    form, quantity = x2c_kind(entry)
    role_form, role_quantities = X2C_ROLE_KINDS[role]
    (form === role_form && quantity in role_quantities) || refuse(
        "it is a $(x2c_form_name(form)) $quantity entry; the role $role takes $(x2c_form_name(role_form)) $(join(role_quantities, " or ")) entries",
    )
    parsed = x2c_parsed(entry, form)
    (role == "y_crossings" && !(0 < parsed < y_feed)) &&
        refuse("its level $parsed (dimensionless) lies outside (0, y_feed) = (0, $y_feed) (dimensionless)")
    return (; id = entry.id, role = String(role), entry, form, quantity, parsed)
end

"""
    x2c_settings(config::AbstractDict, repository::AbstractString) -> NamedTuple

The checked settings of a parsed x2c `config`, with its `reference_file` read relative to
the `repository` root (an absolute path is kept):
- `stated`: the stated inputs, `haghpanah2013_parameters()`, and `y_feed` (1) of them;
- `y_fixed`: (τ, y, atol) per `y_fixed` entry, and `y_crossings`: (τ, level, atol) per
  `y_crossings` entry, in config order (1);
- `g_0`: the band of g before W1, from `v_before` with T/T0 = 1 (J4); `plateau_taus`,
  `plateau_pairs` ((v id, T id), sorted by τ), `g_pairs` (`flow_ratio_bounds` of each
  pair) and `g_p`, their hull (default D9); `r_f`: the interval of `v_final`, and `τ_e`,
  its τ (question 3 (a)); `W_1` from the lowest τ - atol of the `W1_crossings` entries
  (default D3) to `W1_end`, and `W_2` (all 1, each a 2-tuple);
- `readings` and `check_readings` (vectors of Symbols, bases of
  `capacity_basis_factor`), and `h_ε` (1), the half-digit of ε;
- `references`: per id used, in role order, the table recorded in the summary;
- `final_readings`: the check of J1 at τ_e (question 4), the `T_final` reading, then the
  `y_final` reading, each `(; entry, quantity, tau, assumed)` with `quantity` `"T/T0"` or
  `"y_CO2"`, `tau` the entry's parsed τ (equal to τ_e, which the checks require) and the
  value J1 `assumed` there, 1 for T/T0 and `y_feed` of the stated inputs for y_CO2 (all
  1). They enter no bound.

Checks, refusing with an error that names the key, id or value, in this order (FT20):
the keys and value types of the tables (`v_before`, `v_final`, `T_final` and `y_final`
one id each; `[case]` naming the spec `haghpanah2013`, the parameter set `base` and an
existing reference file; the thread counts of `[execution]`, A2b W7; an empty
`[departures]`, decision 9; known readings, in one list only; a non-negative `h_eps`);
the ids of `[entries]` (unknown, listed twice, in two roles); each entry alone
(`x2c_entry`); the order of the windows (W1 start ≤ W1_end ≤ W2_start ≤ W2_end); then
the entries against their regions, the plateau pairs, the crossings inside their
windows, `T_final` and `y_final` at τ_e, τ_e after every entry, and W2 ending at or
before τ_e. Last, the reconstruction itself must fit J3 (`retained_time_interval`).
Whether `julia_threads` matches the running process is checked by `apply_execution` in
`main`.
"""
function x2c_settings(config::AbstractDict, repository::AbstractString)
    # The keys and value types of the tables.
    x2c_check_keys(config, "top level")
    CCAM.config_seed(config)
    case = x2c_table(config, "case")
    entries_table = x2c_table(config, "entries")
    reconstruction = x2c_table(config, "reconstruction")
    readings_table = x2c_table(config, "readings")
    rounding = x2c_table(config, "rounding")
    x2c_table(config, "execution")
    execution_settings(config)
    changes = config_departures(config)
    isempty(changes) || throw(
        ArgumentError(
            "the x2c config's [departures] must be empty: X2c evaluates the stated inputs (decision 9), and the rounding corners are not departures; got $(join(["$group.$field" for ((group, field), _) in changes], ", "))",
        ),
    )

    case["spec"] == "haghpanah2013" ||
        throw(ArgumentError("the x2c config's [case] spec must be \"haghpanah2013\", got $(repr(case["spec"]))"))
    case["parameter_set"] == "base" ||
        throw(ArgumentError("the x2c config's [case] parameter_set must be \"base\", got $(repr(case["parameter_set"]))"))
    reference_file = case["reference_file"]
    reference_file isa AbstractString ||
        throw(ArgumentError("the x2c config's [case] reference_file must be a path, got $(repr(reference_file))"))
    reference_path = joinpath(repository, reference_file)
    isfile(reference_path) ||
        throw(ArgumentError("the x2c config's [case] reference_file $(repr(reference_file)) does not exist ($(repr(reference_path)))"))

    ids = Dict(role => x2c_role_ids(entries_table, role) for role in X2C_ROLES)
    W1_end = x2c_number(reconstruction, "[reconstruction]", "W1_end")
    W2_start = x2c_number(reconstruction, "[reconstruction]", "W2_start")
    W2_end = x2c_number(reconstruction, "[reconstruction]", "W2_end")

    readings = x2c_strings(readings_table, "[readings]", "readings")
    check_readings = x2c_strings(readings_table, "[readings]", "check_readings")
    isempty(readings) && throw(ArgumentError("the x2c config's [readings] readings must list at least one reading"))
    for (key, names) in (("readings", readings), ("check_readings", check_readings)), name in names
        name in X2C_READINGS || throw(
            ArgumentError("the x2c config's [readings] $key names the unknown reading $(repr(name)); the readings are $(join(X2C_READINGS, ", "))"),
        )
    end
    for name in readings
        name in check_readings &&
            throw(ArgumentError("the x2c config's [readings] lists the reading $(repr(name)) in both readings and check_readings"))
    end
    h_eps = rounding["h_eps"]
    (h_eps isa Real && !(h_eps isa Bool) && isfinite(h_eps) && h_eps >= 0) ||
        throw(ArgumentError("the x2c config's [rounding] h_eps must be a non-negative number (dimensionless), got $(repr(h_eps))"))
    h_ε = Float64(h_eps)

    # The ids of [entries]: known, and each in one role, once.
    entries = Dict(entry.id => entry for entry in load_reference(reference_path))
    role_of = Dict{String, String}()
    for role in X2C_ROLES, id in ids[role]
        haskey(entries, id) || throw(ArgumentError("the x2c config's [entries] $role names the unknown reference id $(repr(id))"))
        if haskey(role_of, id)
            role_of[id] == role && throw(ArgumentError("the x2c config's [entries] $role lists the reference id $(repr(id)) more than once"))
            throw(ArgumentError("the x2c config's [entries] lists the reference id $(repr(id)) in two roles, $(role_of[id]) and $role"))
        end
        role_of[id] = role
    end

    # Each entry alone.
    stated = haghpanah2013_parameters()
    y_feed = stated.operating.y_feed
    checked = Dict(role => [x2c_entry(entries[id], role, y_feed) for id in ids[role]] for role in X2C_ROLES)

    # The order of the windows; W1 starts at the lowest τ - atol of its crossings (D3).
    W1_start = minimum(c.entry.value - c.entry.atol for c in checked["W1_crossings"])
    W1_start <= W1_end || throw(
        ArgumentError(
            "the window W1 runs from $W1_start (dimensionless; the lowest tau - atol of W1_crossings, default D3) to W1_end = $W1_end (dimensionless): its ends are out of order",
        ),
    )
    W1_end <= W2_start || throw(
        ArgumentError("the window W1 ends at W1_end = $W1_end (dimensionless), after W2 starts at W2_start = $W2_start (dimensionless)"),
    )
    W2_start <= W2_end || throw(
        ArgumentError(
            "the window W2 runs from W2_start = $W2_start (dimensionless) to W2_end = $W2_end (dimensionless): its ends are out of order",
        ),
    )
    W_1, W_2 = (W1_start, W1_end), (W2_start, W2_end)

    # The entries against their regions (J4).
    before = only(checked["v_before"])
    before.parsed < W1_start || throw(
        ArgumentError(
            "reference entry $(repr(before.id)) (v_before) at tau = $(before.parsed) (dimensionless) lies outside its region, before the start of W1 = $W1_start (dimensionless)",
        ),
    )
    for role in ("v_plateau", "T_plateau"), c in checked[role]
        W1_end < c.parsed < W2_start || throw(
            ArgumentError(
                "reference entry $(repr(c.id)) ($role) at tau = $(c.parsed) (dimensionless) lies outside its region, after the end of W1 = $W1_end (dimensionless) and before the start of W2 = $W2_start (dimensionless)",
            ),
        )
    end
    # The plateau pairs, by τ.
    by_tau = Dict{String, Dict{Float64, String}}()
    for role in ("v_plateau", "T_plateau")
        by_tau[role] = Dict{Float64, String}()
        for c in checked[role]
            haskey(by_tau[role], c.parsed) && throw(
                ArgumentError(
                    "reference entries $(repr(by_tau[role][c.parsed])) and $(repr(c.id)) ($role) are both at tau = $(c.parsed) (dimensionless); a plateau pair needs one of each at its tau",
                ),
            )
            by_tau[role][c.parsed] = c.id
        end
    end
    for (role, other) in (("v_plateau", "T_plateau"), ("T_plateau", "v_plateau")), c in checked[role]
        haskey(by_tau[other], c.parsed) || throw(
            ArgumentError("reference entry $(repr(c.id)) ($role) at tau = $(c.parsed) (dimensionless) has no $other entry at the same tau to pair with (J4)"),
        )
    end
    # The crossings inside their windows.
    for (role, window, name) in (("W1_crossings", W_1, "W1"), ("W2_crossings", W_2, "W2")), c in checked[role]
        lo, hi = c.entry.value - c.entry.atol, c.entry.value + c.entry.atol
        window[1] <= lo && hi <= window[2] || throw(
            ArgumentError(
                "reference entry $(repr(c.id)) ($role): its interval [$lo, $hi] (dimensionless; tau ± atol) is not inside the window $name = [$(window[1]), $(window[2])] (dimensionless)",
            ),
        )
    end
    # τ_e is the τ of v_final. T_final and y_final, the check of J1, lie at τ_e.
    final = only(checked["v_final"])
    τ_e = final.parsed
    for role in ("T_final", "y_final"), c in checked[role]
        c.parsed == τ_e || throw(
            ArgumentError(
                "reference entry $(repr(c.id)) ($role) at tau = $(c.parsed) (dimensionless) lies outside its region: it checks J1 at tau_e = $τ_e (dimensionless), the tau of v_final $(repr(final.id)) (question 4)",
            ),
        )
    end
    # τ_e after every entry; W2 ending at or before it.
    for role in X2C_ROLES, c in checked[role]
        if c.form === :fixed
            c.parsed <= τ_e || throw(
                ArgumentError(
                    "reference entry $(repr(c.id)) ($role) at tau = $(c.parsed) (dimensionless) lies after tau_e = $τ_e (dimensionless), the tau of v_final $(repr(final.id))",
                ),
            )
        else
            reach = c.entry.value + c.entry.atol
            reach <= τ_e || throw(
                ArgumentError(
                    "reference entry $(repr(c.id)) ($role): tau + atol = $reach (dimensionless) lies after tau_e = $τ_e (dimensionless), the tau of v_final $(repr(final.id))",
                ),
            )
        end
    end
    W2_end <= τ_e || throw(ArgumentError("the window W2 ends at W2_end = $W2_end (dimensionless), after tau_e = $τ_e (dimensionless), the tau of v_final $(repr(final.id))"))

    y_fixed = [(c.parsed, c.entry.value, c.entry.atol) for c in checked["y_fixed"]]
    y_crossings = [(c.entry.value, c.parsed, c.entry.atol) for c in checked["y_crossings"]]
    # Before W1, T/T0 = 1 (J4; U3).
    g_0 = flow_ratio_bounds(before.entry.value, before.entry.atol, 1.0, 0.0)
    plateau_taus = sort!(collect(keys(by_tau["v_plateau"])))
    plateau_pairs = [(by_tau["v_plateau"][τ], by_tau["T_plateau"][τ]) for τ in plateau_taus]
    g_pairs = [flow_ratio_bounds(entries[v].value, entries[v].atol, entries[T].value, entries[T].atol) for (v, T) in plateau_pairs]
    g_p = interval_hull(g_pairs)
    r_f = (final.entry.value - final.entry.atol, final.entry.value + final.entry.atol)
    # J1 takes T/T0 = 1 and y_CO2 = y_feed at τ_e (derivation Sec. 6).
    T_final, y_final = only(checked["T_final"]), only(checked["y_final"])
    final_readings = [
        (; entry = T_final.entry, quantity = "T/T0", tau = T_final.parsed, assumed = one(y_feed)),
        (; entry = y_final.entry, quantity = "y_CO2", tau = y_final.parsed, assumed = y_feed),
    ]
    references = [
        Dict{String, Any}(
            "id" => c.id, "role" => c.role, "value" => c.entry.value, "atol" => c.entry.atol,
            (c.form === :fixed ? "tau" : "level") => c.parsed,
        ) for role in X2C_ROLES for c in checked[role]
    ]

    # The corners exist, and the reconstruction fits J3, at both ends of r_f.
    rounding_corners(stated, zero(h_ε), h_ε, zero(h_ε))
    y_env = exit_y_envelopes(y_fixed, y_crossings, y_feed)
    retained_time_interval(y_env, g_0, g_p, r_f, W_1, W_2, τ_e, y_feed)

    return (;
        stated, y_feed, y_fixed, y_crossings, g_0, plateau_taus, plateau_pairs, g_pairs, g_p, r_f, τ_e, W_1, W_2,
        readings = Symbol.(readings), check_readings = Symbol.(check_readings), h_ε, references, final_readings,
    )
end

"""
    x2c_corners(settings::NamedTuple) -> Vector{Pair{String, Haghpanah2013Parameters}}

The two rounding corners of ε of `rounding_corners(stated, 0, h_ε, 0)`, which differ from
the stated inputs in ε only (r_p and μ do not enter Θ_P): `"eps_hi"` at ε + h_ε and
`"eps_lo"` at ε - h_ε (test list Sec. 2; default D5).
"""
function x2c_corners(settings::NamedTuple)
    h_ε = settings.h_ε
    eps_hi, eps_lo = rounding_corners(settings.stated, zero(h_ε), h_ε, zero(h_ε))
    return ["eps_hi" => eps_hi, "eps_lo" => eps_lo]
end

"""
    x2c_reading_table(corner::Haghpanah2013Parameters, basis::Symbol, Θ_V2::AbstractVector{<:NTuple{2, Real}}, settings::NamedTuple) -> Dict{String, Any}

The results of one reading `basis` at one rounding `corner` (derivation Sec. 7): its ε,
Θ_P(P_H), and at each end of r_f (`r_f_lo`, `r_f_hi`) Θ_P(r_f P_H), the interval Θ_f of
(X2c-6) and E* against `Θ_V2` at that end; then the hull of E* over the two ends and the
same divided by τ_e (all 1).
"""
function x2c_reading_table(
        corner::Haghpanah2013Parameters, basis::Symbol, Θ_V2::AbstractVector{<:NTuple{2, Real}}, settings::NamedTuple,
    )
    o, c, iso = corner.operating, corner.column, haghpanah2013_isotherm(corner)
    table = Dict{String, Any}("eps" => c.ε, "Theta_P_H" => stoichiometric_time(o, c, iso, o.P_H; basis))
    E_ends = NTuple{2, Float64}[]
    for (k, (name, r)) in enumerate(zip(("r_f_lo", "r_f_hi"), settings.r_f))
        Θ_f = final_inventory_bounds(o, c, iso, r; basis)
        E = excess_inflow_bounds(Θ_f, Θ_V2[k])
        table[name] = Dict{String, Any}(
            "Theta_P" => stoichiometric_time(o, c, iso, r * o.P_H; basis), "Theta_f" => collect(Θ_f), "E_star" => collect(E),
        )
        push!(E_ends, E)
    end
    E_star = interval_hull(E_ends)
    table["E_star"] = collect(E_star)
    table["E_star_per_tau_e"] = [E_star[1] / settings.τ_e, E_star[2] / settings.τ_e]
    return table
end

"""
    x2c_results(settings::NamedTuple) -> Tuple{Dict{String, Any}, String}

The contents of `summary.toml` and `envelope.csv` (derivation Sec. 7; test list Sec. 2):
- the summary holds `conditional_on`; τ_e; r_f, g_0, g_p, W1 and W2 as [lo, hi];
  `W2_ends_at_tau_e`; the plateau pairs with their τ, ids and interval of g; `Theta_V2`
  at each end of r_f and their hull; per reading and rounding corner the table of
  `x2c_reading_table`; per check reading Θ_P(P_H) at each corner with the label of D1;
  every reference id used with its role, value, atol and parsed τ or level; and
  `final_readings`, the check of J1 at τ_e (question 4): the `T_final` table, then the
  `y_final` table, with the id, quantity, value, atol, rtol, how it was obtained, τ, the
  value J1 assumes and whether that agrees with the reading by the two-sided rule of
  test/reference/README.md (`reference_check`), as X2b's `exit_readings`. These readings
  enter no bound, and a disagreement is recorded, not refused. It records no value of
  (X2b-1);
- `envelope.csv` holds, per interval of the merged breakpoints from 0 to τ_e, y⁻, y⁺ and
  g⁻, g⁺ at each end of r_f, every number as Julia prints it, which reads back exactly.
"""
function x2c_results(settings::NamedTuple)
    s = settings
    y_env = exit_y_envelopes(s.y_fixed, s.y_crossings, s.y_feed)
    bands = [exit_flow_ratio_bands(s.g_0, s.g_p, r, s.W_1, s.W_2) for r in s.r_f]
    Θ_V2 = [retained_time_bounds(y_env, b, s.τ_e, s.y_feed) for b in bands]
    hull = retained_time_interval(y_env, s.g_0, s.g_p, s.r_f, s.W_1, s.W_2, s.τ_e, s.y_feed)
    corners = x2c_corners(s)

    W2_ends_at_tau_e = s.W_2[2] == s.τ_e
    conditional_on = W2_ends_at_tau_e ? X2C_CONDITIONAL_ON :
        X2C_CONDITIONAL_ON * "; and J6 (steady exit flow after W2), since W2 ends before tau_e (default D8)"
    readings = Dict{String, Any}(
        String(basis) => Dict{String, Any}(name => x2c_reading_table(corner, basis, Θ_V2, s) for (name, corner) in corners)
            for basis in s.readings
    )
    check_readings = Dict{String, Any}()
    for basis in s.check_readings
        table = Dict{String, Any}("label" => X2C_CHECK_LABEL)
        for (name, corner) in corners
            o, c = corner.operating, corner.column
            table[name] = Dict{String, Any}("Theta_P_H" => stoichiometric_time(o, c, haghpanah2013_isotherm(corner), o.P_H; basis))
        end
        check_readings[String(basis)] = table
    end
    summary = Dict{String, Any}(
        "conditional_on" => conditional_on,
        "tau_e" => s.τ_e,
        "r_f" => collect(s.r_f), "g_0" => collect(s.g_0), "g_p" => collect(s.g_p),
        "W1" => collect(s.W_1), "W2" => collect(s.W_2), "W2_ends_at_tau_e" => W2_ends_at_tau_e,
        "plateau_pairs" => [
            Dict{String, Any}("tau" => τ, "v_id" => v, "T_id" => T, "g" => collect(g))
                for (τ, (v, T), g) in zip(s.plateau_taus, s.plateau_pairs, s.g_pairs)
        ],
        "Theta_V2" => Dict{String, Any}("r_f_lo" => collect(Θ_V2[1]), "r_f_hi" => collect(Θ_V2[2]), "hull" => collect(hull)),
        "readings" => readings,
        "check_readings" => check_readings,
        "references" => s.references,
        "final_readings" => [
            Dict{String, Any}(
                "reference_id" => r.entry.id, "quantity" => r.quantity, "value" => r.entry.value, "atol" => r.entry.atol,
                "rtol" => r.entry.rtol, "obtained" => r.entry.obtained, "tau" => r.tau, "assumed" => r.assumed,
                "agrees" => reference_check(r.entry, r.assumed).status == REFERENCE_PASS,
            ) for r in s.final_readings
        ],
    )

    points = CCAM.integration_breakpoints(y_env, bands[1], s.τ_e)
    rows = map(1:(length(points) - 1)) do k
        left = points[k]
        values = [
            left, points[k + 1],
            CCAM.step_value(y_env.breakpoints, y_env.y_lo, left), CCAM.step_value(y_env.breakpoints, y_env.y_hi, left),
        ]
        for b in bands
            push!(values, CCAM.step_value(b.breakpoints, b.g_lo, left), CCAM.step_value(b.breakpoints, b.g_hi, left))
        end
        join(string.(values), ",")
    end
    envelope = join([X2C_ENVELOPE_HEADER; rows], "\n") * "\n"
    return summary, envelope
end

"""
    main(config_path::AbstractString) -> String

Run X2c with the config at `config_path` in a new run directory: check the config
(`x2c_settings`), apply its thread settings (`apply_execution`), compute the results,
write `summary.toml` and `envelope.csv`, and return the run directory. The config is
checked, the thread settings applied and every result computed before the run directory
is made, so an input error leaves none.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    settings = x2c_settings(config, pkgdir(CO2CaptureAdsorptionModels))
    apply_execution(config)
    summary, envelope = x2c_results(settings)
    # Nothing is random: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("x2c_front_time", config_path)
    write_output(run, "summary.toml", sprint(io -> TOML.print(io, summary; sorted = true)))
    write_output(run, "envelope.csv", envelope)
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/x2c_front_time.jl <config.toml>")
    main(only(ARGS))
end
