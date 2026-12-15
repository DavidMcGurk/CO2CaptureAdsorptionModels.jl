# Extractors of profiles and breakthrough features: API contract, section "Extractors".
# They turn time series and cell values from the model into the quantities compared with
# the validation targets V2, V6 and V9 (spec Sec. 11.1, 11.2).

"""
    require_same_axes(name_a::Symbol, a::AbstractVector, name_b::Symbol, b::AbstractVector) -> Nothing

Nothing, or an `ArgumentError` naming both vectors and their lengths if their axes differ.
"""
function require_same_axes(name_a::Symbol, a::AbstractVector, name_b::Symbol, b::AbstractVector)
    axes(a) == axes(b) || throw(
        ArgumentError("$name_a and $name_b must have the same axes, got lengths $(length(a)) and $(length(b))"),
    )
    return nothing
end

"""
    require_strictly_increasing(name::Symbol, x::AbstractVector, unit::AbstractString) -> Nothing

Nothing, or an `ArgumentError` naming `name`, the first offending pair of entries and
their SI `unit` if `x` is not strictly increasing.
"""
function require_strictly_increasing(name::Symbol, x::AbstractVector, unit::AbstractString)
    for k in firstindex(x):(lastindex(x) - 1)
        x[k + 1] > x[k] || throw(
            ArgumentError(
                "$name must be strictly increasing, got $(with_unit(x[k], unit)) at index $k " *
                    "followed by $(with_unit(x[k + 1], unit))",
            ),
        )
    end
    return nothing
end

"""
    crossing_times(t::AbstractVector{<:Real}, y::AbstractVector{<:Real}, level::Real) -> Vector{<:Real}

Times, in s, at which the piecewise-linear interpolant of the samples `y` at times `t`
(s) crosses `level` (same unit as `y`), all crossings in increasing order. A crossing is
a change of sign of `y - level`. On a segment whose ends lie on opposite sides it is
found by linear interpolation. Where samples equal to `level` separate two samples on
opposite sides, it is the time of the first of them. A series that touches `level` and
returns to the same side has no crossing there. Breakthrough times of V2 and V9 are
read this way (spec Sec. 11.1).

`t` must be strictly increasing and share its axes with `y`, and `y` must be finite.
"""
function crossing_times(t::AbstractVector{<:Real}, y::AbstractVector{<:Real}, level::Real)
    require_same_axes(:t, t, :y, y)
    require_strictly_increasing(:t, t, "s")
    all(isfinite, y) || throw(ArgumentError("y must be finite, got $(y[findfirst(!isfinite, y)])"))
    τ = float(promote_type(eltype(t), eltype(y), typeof(level)))[]
    last_side, last_k = 0, firstindex(t)
    for k in eachindex(t)
        side = y[k] > level ? 1 : (y[k] < level ? -1 : 0)
        side == 0 && continue
        if last_side != 0 && side != last_side
            if last_k == k - 1
                push!(τ, t[last_k] + (level - y[last_k]) * (t[k] - t[last_k]) / (y[k] - y[last_k]))
            else
                push!(τ, t[last_k + 1])
            end
        end
        last_side, last_k = side, k
    end
    return τ
end

"""
    plateau(t::AbstractVector{<:Real}, y::AbstractVector{<:Real}, t_start::Real, t_end::Real) -> Real

Arithmetic mean of the samples `y` whose times `t` (s) lie in the closed window
[`t_start`, `t_end`] (s), in the unit of `y`. Used for the plateau values of the V2
exit curves (spec Sec. 11.1).

`t` must share its axes with `y`, `t_start ≤ t_end`, and the window must hold at least
one sample.
"""
function plateau(t::AbstractVector{<:Real}, y::AbstractVector{<:Real}, t_start::Real, t_end::Real)
    require_same_axes(:t, t, :y, y)
    t_start <= t_end ||
        throw(ArgumentError("t_start must not exceed t_end, got t_start = $t_start s and t_end = $t_end s"))
    inside = [k for k in eachindex(t) if t_start <= t[k] <= t_end]
    isempty(inside) &&
        throw(ArgumentError("no sample lies in the window [$t_start s, $t_end s]"))
    return sum(y[k] for k in inside) / length(inside)
end

"""
    exit_velocity_ratio(F::Real, c_N::Real, c::ColumnParameters, v_0::Real) -> Real

Dimensionless interstitial velocity at the column exit, v̄ = v/v_0 = F/(ε A c_N)/v_0, 1.
`F` is the molar flow through the exit face, mol s⁻¹; `c_N` the molar gas concentration
at the exit, mol m⁻³; `v_0` the reference velocity, m s⁻¹. The molar flow through a
cross-section is ε A c v, as in the integrand of Eq. (63) with E3; the face value
follows the plan's decision Q2. Ref: [haghpanah2013, SI Table 1 (v̄ = v/v_0); Eq. (63)]
"""
function exit_velocity_ratio(F::Real, c_N::Real, c::ColumnParameters, v_0::Real)
    require_positive(:c_N, c_N, "mol m⁻³")
    require_positive(:v_0, v_0, "m s⁻¹")
    return F / (c.ε * A(c) * c_N) / v_0
end

"""
    profile_at(Z_cells::AbstractVector{<:Real}, values::AbstractVector{<:Real}, Z::Real) -> Real

The cell `values` interpolated linearly between the cell centres `Z_cells` (Z = z/L, 1)
at the position `Z` (1), in the unit of `values`. Used for the step-end profiles of V6
(spec Sec. 11.2). There is no extrapolation (plan decision Q8): a `Z` outside
[`Z_cells[begin]`, `Z_cells[end]`] gives an `ArgumentError`.
Ref: [haghpanah2013, SI Table 1 (Z = z/L)]

`Z_cells` must be strictly increasing and share its axes with `values`.
"""
function profile_at(Z_cells::AbstractVector{<:Real}, values::AbstractVector{<:Real}, Z::Real)
    require_same_axes(:Z_cells, Z_cells, :values, values)
    isempty(Z_cells) && throw(ArgumentError("Z_cells must not be empty"))
    require_strictly_increasing(:Z_cells, Z_cells, "")
    Z_cells[begin] <= Z <= Z_cells[end] || throw(
        ArgumentError(
            "Z must lie between the outer cell centres $(Z_cells[begin]) and $(Z_cells[end]), " *
                "got $Z (dimensionless); profiles are not extrapolated",
        ),
    )
    k = searchsortedlast(Z_cells, Z)
    k == lastindex(Z_cells) && return values[k]
    w = (Z - Z_cells[k]) / (Z_cells[k + 1] - Z_cells[k])
    return values[k] + w * (values[k + 1] - values[k])
end

"""
    cell_centres(ncells::Integer) -> Vector{Float64}

Dimensionless centres Z_j = (j - 1/2)/N, j = 1..N, of the `ncells` = N equal finite
volumes between the inlet face 0.5 at Z = 0 and the outlet face N + 0.5 at Z = 1, 1.
Ref: [haghpanah2013, Sec. 9.1 (Figure 1); SI Table 1 (Z = z/L)]
"""
function cell_centres(ncells::Integer)
    ncells >= 1 || throw(ArgumentError("ncells must be at least 1, got $ncells"))
    return [(j - 1 / 2) / ncells for j in 1:ncells]
end

# ---- Observables of experiment X1 (plan haghpanah2013-reproduction-x1-error-budget, W6) ----

"""
    value_at(t::AbstractVector{<:Real}, y::AbstractVector{<:Real}, t_query::Real) -> Real

The samples `y` at times `t` (s) interpolated linearly at `t_query` (s), in the unit of
`y`: the value of an exit history at a fixed time (V2, V9; spec Sec. 11.1). There is no
extrapolation: a `t_query` outside [`t[begin]`, `t[end]`] gives an `ArgumentError`
naming it and the range in s.

`t` must be non-empty, strictly increasing and share its axes with `y`.
"""
function value_at(t::AbstractVector{<:Real}, y::AbstractVector{<:Real}, t_query::Real)
    require_same_axes(:t, t, :y, y)
    isempty(t) && throw(ArgumentError("t must not be empty"))
    require_strictly_increasing(:t, t, "s")
    t[begin] <= t_query <= t[end] || throw(
        ArgumentError(
            "t_query = $t_query s lies outside the samples [$(t[begin]) s, $(t[end]) s]; values are not extrapolated",
        ),
    )
    k = searchsortedlast(t, t_query)
    k == lastindex(t) && return y[k]
    w = (t_query - t[k]) / (t[k + 1] - t[k])
    return y[k] + w * (y[k + 1] - y[k])
end

"""
    slope_at(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, x_query::Real) -> Real

The local slope dy/dx of the linear interpolant of the samples `y` at the points `x` at
`x_query`, in the unit of `y` per unit of `x`: the slope of the segment `value_at` and
`profile_at` interpolate on there, the one from the last sample at or before `x_query`
to the next (at an inner sample, the segment that starts there; at the last sample, the
last segment). For the slope of an exit curve at a fixed τ or of a step-end profile at a
fixed Z (X1 plan Sec. 2.4, decision M12). There is no extrapolation: an `x_query` outside
[`x[begin]`, `x[end]`] gives an `ArgumentError`.

`x` must hold at least two samples, be strictly increasing and share its axes with `y`.
"""
function slope_at(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, x_query::Real)
    require_same_axes(:x, x, :y, y)
    length(x) >= 2 || throw(ArgumentError("a slope needs at least two samples, got $(length(x))"))
    require_strictly_increasing(:x, x, "")
    x[begin] <= x_query <= x[end] || throw(
        ArgumentError("x_query = $x_query lies outside the samples [$(x[begin]), $(x[end])]; slopes are not extrapolated"),
    )
    k = min(searchsortedlast(x, x_query), lastindex(x) - 1)
    return (y[k + 1] - y[k]) / (x[k + 1] - x[k])
end

"""
    dimensionless_time(t::Real, p::Haghpanah2013Parameters) -> Real

Dimensionless time τ = t v_0/L, 1, of the time `t` in s, with the reference velocity
v_0 = v_feed (m s⁻¹) and the column length L (m) of `p`. In the base case L/v_0 = 1 s, so
τ equals t in s (A3); in a Table 6 row it does not.
Ref: [haghpanah2013, SI Table 1 (τ = t v_0/L); Table 3; A3]
"""
dimensionless_time(t::Real, p::Haghpanah2013Parameters) = t * v_0(p) / p.column.L

"""
    dimensional_time(τ::Real, p::Haghpanah2013Parameters) -> Real

Time t = τ L/v_0, s, of the dimensionless time `τ` (1), with v_0 = v_feed (m s⁻¹) and L
(m) of `p`; the inverse of `dimensionless_time`.
Ref: [haghpanah2013, SI Table 1 (τ = t v_0/L); Table 3]
"""
dimensional_time(τ::Real, p::Haghpanah2013Parameters) = τ * p.column.L / v_0(p)

"""
    dimensionless_temperature(T::Real, p::Haghpanah2013Parameters) -> Real

Dimensionless temperature T̄ = T/T_0, 1, of the temperature `T` in K, with the reference
temperature T_0 = T_feed (K) of `p`. Ref: [haghpanah2013, SI Table 1 (T̄ = T/T_0); Table 3]
"""
dimensionless_temperature(T::Real, p::Haghpanah2013Parameters) = T / T_0(p)

"""
    dimensionless_loading(q::Real, p::Haghpanah2013Parameters) -> Real

Dimensionless solid concentration x = q/q_s,0, 1, of a loading `q` in mol m⁻³ of
adsorbent (Mocca's `AdsorbedConcentration`), with q_s,0 = q_sb,N2 (mol kg⁻¹) converted to
mol m⁻³ of particle by the particle density ρ_s (kg m⁻³) of `p`, as E1 (a) decides.
Ref: [haghpanah2013, SI Table 1 (x_i = q_i/q_s,0); Table 3; E1 (a)]
"""
dimensionless_loading(q::Real, p::Haghpanah2013Parameters) = q / (q_s0(p) * p.column.ρ_s)

"""
    level_crossing(t::AbstractVector{<:Real}, y::AbstractVector{<:Real}, level::Real, crossing::Symbol; t_start::Real) -> NamedTuple

The crossings of `level` (unit of `y`) by the samples `y` at times `t` (s) from `t_start`
(s) on, as `(; t, count, times, skipped)`: `times` the crossing times (s) from
`crossing_times` at or after `t_start`, `count` their number, `skipped` the number of
crossings before `t_start`, and `t` the one `crossing` selects among `times`, in s:
`:first` the first, `:second` the second, `:only` the single crossing when there is
exactly one. `t` is `nothing` when the selected crossing does not exist, so that a report
can write the count instead of failing (plan X1, default 10; spec Sec. 11.1). `t_start`
excludes the crossings of a start-up transient, which are not front crossings (plan X1,
decision M35); it must be finite and non-negative. Any other `crossing` is an
`ArgumentError` naming it.
"""
function level_crossing(t::AbstractVector{<:Real}, y::AbstractVector{<:Real}, level::Real, crossing::Symbol; t_start::Real)
    crossing in (:first, :second, :only) ||
        throw(ArgumentError("crossing must be :first, :second or :only, got $(repr(crossing))"))
    (isfinite(t_start) && t_start >= 0) ||
        throw(ArgumentError("t_start must be finite and non-negative, got $t_start s"))
    all_times = crossing_times(t, y, level)
    times = filter(>=(t_start), all_times)
    skipped = length(all_times) - length(times)
    count = length(times)
    selected = if crossing === :first
        count >= 1 ? times[1] : nothing
    elseif crossing === :second
        count >= 2 ? times[2] : nothing
    else
        count == 1 ? times[1] : nothing
    end
    return (; t = selected, count, times, skipped)
end

"""
    table_column(table::AbstractDict{<:AbstractString, <:AbstractVector}, table_name::AbstractString, column::AbstractString) -> AbstractVector

The column `column` of a parsed CSV `table`, or an `ArgumentError` naming the table and
the missing column.
"""
function table_column(table::AbstractDict{<:AbstractString, <:AbstractVector}, table_name::AbstractString, column::AbstractString)
    haskey(table, column) || throw(ArgumentError("$table_name has no column $(repr(column))"))
    return table[column]
end

"""
    exit_series(exit::AbstractDict{<:AbstractString, <:AbstractVector{<:Real}}, p::Haghpanah2013Parameters, column::AbstractString) -> AbstractVector{<:Real}

The exit history `column` of a parsed `exit.csv` `exit`, dimensionless: `"y_CO2"` (1),
`"T_over_T0"` (T̄ from the column `T_K`, K) or `"v_over_v0"` (1). Any other name is an
`ArgumentError` naming it.
"""
function exit_series(
        exit::AbstractDict{<:AbstractString, <:AbstractVector{<:Real}}, p::Haghpanah2013Parameters,
        column::AbstractString,
    )
    column == "y_CO2" && return table_column(exit, "exit", "y_CO2")
    column == "T_over_T0" && return dimensionless_temperature.(table_column(exit, "exit", "T_K"), Ref(p))
    column == "v_over_v0" && return table_column(exit, "exit", "v_over_v0")
    throw(ArgumentError("unknown column $(repr(column)); the exit columns are \"y_CO2\", \"T_over_T0\", \"v_over_v0\""))
end

"""
    breakthrough_observables(exit::AbstractDict{<:AbstractString, <:AbstractVector{<:Real}}, p::Haghpanah2013Parameters, rows::AbstractVector{<:NamedTuple}) -> Vector{NamedTuple}

The breakthrough observables `rows` read from a parsed `exit.csv` `exit` (columns by name:
`t_s` in s, `y_CO2`, `T_K` in K, `v_over_v0`) of a run with parameters `p`, one
`(; id, value, crossings, startup_crossings, slope, note)` per row, in order (spec Sec.
11.1; plan X1 Sec. 2.4). Each row has an `id`, a `kind`, and a `column` of `exit_series`:
- `kind = :value_at_tau` with `τ` (1): the column at τ, by `value_at` at
  `dimensional_time(τ, p)`;
- `kind = :tau_at_level` with `level` (1), `crossing` (`:first`, `:second`, `:only`) and
  `tau_start` (1): the τ of that crossing among those at τ ≥ `tau_start`, from
  `level_crossing` and `dimensionless_time`;
- `kind = :front_width` with `levels = (level_1, level_2)` and `tau_start` (1):
  τ(level_2) − τ(level_1), each the only crossing of its level at τ ≥ `tau_start`.

Crossings before `tau_start` belong to the start-up transient and are not front crossings
(plan X1, decision M35); a crossing row without `tau_start` is an `ArgumentError`.
`value` is `nothing`, with a `note` saying why, when τ lies outside the run or the named
crossing does not exist; `note` is empty otherwise. `crossings` holds the number of
crossings of each level read at τ ≥ `tau_start` and `startup_crossings` the number before
it (both empty for `:value_at_tau`). `slope` is, for a value at τ, the local slope
d(column)/dτ of the interpolated exit curve there (`slope_at` in s⁻¹ times L/v_0 in s;
plan X1 Sec. 2.4, decision M12), and `nothing` otherwise.
"""
function breakthrough_observables(
        exit::AbstractDict{<:AbstractString, <:AbstractVector{<:Real}}, p::Haghpanah2013Parameters,
        rows::AbstractVector{<:NamedTuple},
    )
    t = table_column(exit, "exit", "t_s")
    return [breakthrough_observable(exit, t, p, row) for row in rows]
end

"""
    breakthrough_observable(exit::AbstractDict{<:AbstractString, <:AbstractVector{<:Real}}, t::AbstractVector{<:Real}, p::Haghpanah2013Parameters, row::NamedTuple) -> NamedTuple

One row of `breakthrough_observables`, with the times `t` (s) of `exit`.
"""
function breakthrough_observable(
        exit::AbstractDict{<:AbstractString, <:AbstractVector{<:Real}}, t::AbstractVector{<:Real},
        p::Haghpanah2013Parameters, row::NamedTuple,
    )
    y = exit_series(exit, p, row.column)
    if row.kind === :value_at_tau
        t_query = dimensional_time(row.τ, p)
        if isempty(t) || !(t[begin] <= t_query <= t[end])
            note = "τ = $(row.τ) lies outside the run" *
                (isempty(t) ? "" : ", τ from $(dimensionless_time(t[begin], p)) to $(dimensionless_time(t[end], p))")
            return (; id = row.id, value = nothing, crossings = Int[], startup_crossings = Int[], slope = nothing, note)
        end
        slope = slope_at(t, y, t_query) * dimensional_time(1, p)
        return (; id = row.id, value = value_at(t, y, t_query), crossings = Int[], startup_crossings = Int[], slope, note = "")
    end
    row.kind in (:tau_at_level, :front_width) ||
        throw(ArgumentError("unknown kind $(repr(row.kind)) in row $(repr(row.id)); the kinds are :value_at_tau, :tau_at_level, :front_width"))
    hasproperty(row, :tau_start) || throw(ArgumentError("row $(repr(row.id)) has no tau_start (plan X1, decision M35)"))
    t_start = dimensional_time(row.tau_start, p)
    if row.kind === :tau_at_level
        c = level_crossing(t, y, row.level, row.crossing; t_start)
        c.t === nothing && return (;
            id = row.id, value = nothing, crossings = [c.count], startup_crossings = [c.skipped], slope = nothing,
            note = "$(c.count) crossings of $(row.column) = $(row.level) after τ = $(row.tau_start); no $(repr(row.crossing)) crossing",
        )
        return (;
            id = row.id, value = dimensionless_time(c.t, p), crossings = [c.count], startup_crossings = [c.skipped],
            slope = nothing, note = "",
        )
    end
    level_1, level_2 = row.levels
    c_1, c_2 = level_crossing(t, y, level_1, :only; t_start), level_crossing(t, y, level_2, :only; t_start)
    crossings, startup_crossings = [c_1.count, c_2.count], [c_1.skipped, c_2.skipped]
    (c_1.t === nothing || c_2.t === nothing) && return (;
        id = row.id, value = nothing, crossings, startup_crossings, slope = nothing,
        note = "$(c_1.count) and $(c_2.count) crossings of $(row.column) = $level_1 and $level_2 after τ = $(row.tau_start); " *
            "a front width needs exactly one of each",
    )
    value = dimensionless_time(c_2.t, p) - dimensionless_time(c_1.t, p)
    return (; id = row.id, value, crossings, startup_crossings, slope = nothing, note = "")
end

const PROFILE_STEPS = ("press", "ads", "bd", "evac")

"""
    profile_series(profiles::AbstractDict{<:AbstractString, <:AbstractVector}, p::Haghpanah2013Parameters, column::AbstractString, rows::AbstractVector{<:Integer}) -> Vector{<:Real}

The step-end profile `column` at the rows `rows` of a parsed `step_end_profiles.csv`
`profiles`, dimensionless: `"T_over_T0"` (T̄ from `T_K`, K), `"x_CO2"` (x from
`q_CO2_mol_m3`, mol m⁻³ of adsorbent, by `dimensionless_loading`) or `"y_CO2"` (1).
"""
function profile_series(
        profiles::AbstractDict{<:AbstractString, <:AbstractVector}, p::Haghpanah2013Parameters,
        column::AbstractString, rows::AbstractVector{<:Integer},
    )
    column == "T_over_T0" && return dimensionless_temperature.(table_column(profiles, "profiles", "T_K")[rows], Ref(p))
    column == "x_CO2" && return dimensionless_loading.(table_column(profiles, "profiles", "q_CO2_mol_m3")[rows], Ref(p))
    column == "y_CO2" && return table_column(profiles, "profiles", "y_CO2")[rows]
    throw(ArgumentError("unknown column $(repr(column)); the profile columns are \"T_over_T0\", \"x_CO2\", \"y_CO2\""))
end

"""
    cycle_observables(performance::AbstractDict{<:AbstractString, <:AbstractVector}, profiles::AbstractDict{<:AbstractString, <:AbstractVector}, p::Haghpanah2013Parameters, rows::AbstractVector{<:NamedTuple}, cycle::Integer) -> Vector{NamedTuple}

The cycle observables `rows` of cycle `cycle` (the `cycle` column of the run's
`performance.csv`: 500, the D001 cycle, or a Newton route's cycle) read from the parsed
`performance.csv` `performance` and `step_end_profiles.csv` `profiles` (columns by name)
of a run with parameters `p`, one `(; id, value, basis, slope, note)` per row, in order (spec
V5–V8, V10, V11, V6; plan X1 Sec. 2.4). Each row has an `id` and a `kind`:
- `kind = :performance` with `column`, a `performance.csv` column (purity and recovery
  as fractions, `E_T_J_per_kg` in J kg⁻¹, `productivity_mol_m3_s` in mol m⁻³ s⁻¹,
  `energy_penalty` 1), and optionally `basis`, written beside the value (M5 (a) for
  productivity);
- `kind = :profile` with `column` (`"T_over_T0"`, `"x_CO2"`, `"y_CO2"`), `step`
  (`"press"`, `"ads"`, `"bd"`, `"evac"`) and `Z` (1): the step-end profile of that cycle
  and step at Z, by `profile_at` on its N cells sorted by Z.

`slope` is, for a profile row, the local slope d(column)/dZ of the interpolated profile at Z
(`slope_at` on the same cells; plan X1 Sec. 2.4, decision M12), and `nothing` otherwise. A
profile row whose cycle and step have no step-end profiles gives `value = nothing` and
a `note` saying so. Throws an `ArgumentError` if `cycle` is not exactly once in
`performance`, for an unknown kind, column or step, or for a Z outside the outer cell
centres of N cells (named with Z and N; profiles are not extrapolated, plan X1 default 9).
"""
function cycle_observables(
        performance::AbstractDict{<:AbstractString, <:AbstractVector},
        profiles::AbstractDict{<:AbstractString, <:AbstractVector}, p::Haghpanah2013Parameters,
        rows::AbstractVector{<:NamedTuple}, cycle::Integer,
    )
    matches = findall(==(cycle), table_column(performance, "performance", "cycle"))
    isempty(matches) && throw(ArgumentError("cycle $cycle is not in the performance table"))
    length(matches) == 1 ||
        throw(ArgumentError("cycle $cycle appears $(length(matches)) times in the performance table"))
    return [cycle_observable(performance, only(matches), profiles, p, row, cycle) for row in rows]
end

"""
    cycle_observable(performance::AbstractDict{<:AbstractString, <:AbstractVector}, k::Integer, profiles::AbstractDict{<:AbstractString, <:AbstractVector}, p::Haghpanah2013Parameters, row::NamedTuple, cycle::Integer) -> NamedTuple

One row of `cycle_observables`, with `k` the index of `cycle` in `performance`.
"""
function cycle_observable(
        performance::AbstractDict{<:AbstractString, <:AbstractVector}, k::Integer,
        profiles::AbstractDict{<:AbstractString, <:AbstractVector}, p::Haghpanah2013Parameters, row::NamedTuple,
        cycle::Integer,
    )
    basis = get(row, :basis, "")
    if row.kind === :performance
        value = table_column(performance, "performance", row.column)[k]
        return (; id = row.id, value, basis, slope = nothing, note = "")
    elseif row.kind === :profile
        row.column in ("T_over_T0", "x_CO2", "y_CO2") || throw(
            ArgumentError("unknown column $(repr(row.column)); the profile columns are \"T_over_T0\", \"x_CO2\", \"y_CO2\""),
        )
        row.step in PROFILE_STEPS ||
            throw(ArgumentError("unknown step $(repr(row.step)); the steps are $(join(repr.(PROFILE_STEPS), ", "))"))
        cycles, steps = table_column(profiles, "profiles", "cycle"), table_column(profiles, "profiles", "step")
        selected = [j for j in eachindex(cycles, steps) if cycles[j] == cycle && steps[j] == row.step]
        isempty(selected) && return (;
            id = row.id, value = nothing, basis, slope = nothing,
            note = "no step-end profiles for cycle $cycle, step $(row.step)",
        )
        Z = table_column(profiles, "profiles", "Z")[selected]
        order = sortperm(Z)
        ncells = length(selected)
        centres = cell_centres(ncells)
        centres[begin] <= row.Z <= centres[end] || throw(
            ArgumentError(
                "Z = $(row.Z) lies outside the cell centres of N = $ncells cells, " *
                    "[$(centres[begin]), $(centres[end])]; profiles are not extrapolated",
            ),
        )
        values = profile_series(profiles, p, row.column, selected)
        Z_sorted, values_sorted = Z[order], values[order]
        value, slope = profile_at(Z_sorted, values_sorted, row.Z), slope_at(Z_sorted, values_sorted, row.Z)
        return (; id = row.id, value, basis, slope, note = "")
    end
    throw(ArgumentError("unknown kind $(repr(row.kind)) in row $(repr(row.id)); the kinds are :performance, :profile"))
end

"""
    d001_performance(performance::AbstractDict{<:AbstractString, <:AbstractVector}) -> Union{Nothing, NamedTuple}

The D001 cyclic steady state of a plain run from its parsed `performance.csv`
`performance`: `nothing`, or `(; cycle, row)` with the cycle `css_reached` finds on the
`css_error_percent` column (percent) and that cycle's performance row as a `Dict` of
column name to value: the criterion of deviation D001. The `cycle` column must count the
cycles 1, 2, 3, ... in order.
"""
function d001_performance(performance::AbstractDict{<:AbstractString, <:AbstractVector})
    cycles = table_column(performance, "performance", "cycle")
    cycles == 1:length(cycles) || throw(
        ArgumentError("the cycle column must count the cycles 1, 2, 3, ... in order, got $(repr(first(cycles, 3))) first"),
    )
    cycle = css_reached(table_column(performance, "performance", "css_error_percent"))
    cycle === nothing && return nothing
    return (; cycle, row = Dict(name => column[cycle] for (name, column) in performance))
end
