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
