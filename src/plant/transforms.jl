# Plant interface, W18: the 6N independent values of a bed state and the filter's
# transforms of them (plan Sec. 2.10), and the move of a state into Mocca's bounds by
# Mocca's `restart_state`, counted per variable and side (question 24 (ii); D006).
# Block order P, y_CO2, q_CO2, q_N2, T, T_w, each over cells 1 to N. SI units throughout.

"""
    BOUND_VARIABLES

The stored bed variables whose moves `move_into_bounds` counts, in the order of the
fields of `BoundCounts`: `P`, `y_CO2`, `y_N2`, `q_CO2`, `q_N2`, `T`, `T_w`.
"""
const BOUND_VARIABLES = (:P, :y_CO2, :y_N2, :q_CO2, :q_N2, :T, :T_w)

"""
    state_cells(x::AbstractVector{<:Real}, what::AbstractString) -> Int

The number of cells N of a vector of 6N values (`what` names it in the error), or an
`ArgumentError` naming its length if that is not a positive multiple of 6.
"""
function state_cells(x::AbstractVector{<:Real}, what::AbstractString)
    Base.require_one_based_indexing(x)
    n = length(x)
    n > 0 && n % 6 == 0 ||
        throw(ArgumentError("a $what needs a positive multiple of 6 entries (6 per cell), got $n"))
    return n ÷ 6
end

"""
    state_block(x::AbstractVector{<:Real}, N::Integer, k::Integer) -> AbstractVector

The `k`-th block of N values of the 6N-vector `x`, as a view.
"""
state_block(x::AbstractVector{<:Real}, N::Integer, k::Integer) = view(x, ((k - 1) * N + 1):(k * N))

"""
    independent_state(bed::BedState{V}) -> Vector{V}

The 6N independent values of `bed` in variable blocks, each over cells 1 to N: `P` (Pa),
`y_CO2` (1), `q_CO2`, `q_N2` (mol m⁻³), `T`, `T_w` (K). The stored `y_N2` is not read.
Plan Sec. 2.10 (state vector); block order W18 choice 4.
"""
function independent_state(bed::BedState)
    N = length(bed.P)
    x = similar(bed.P, 6 * N)
    state_block(x, N, 1) .= bed.P
    state_block(x, N, 2) .= view(bed.y, 1, :)
    state_block(x, N, 3) .= view(bed.q, 1, :)
    state_block(x, N, 4) .= view(bed.q, 2, :)
    state_block(x, N, 5) .= bed.T
    state_block(x, N, 6) .= bed.T_w
    return x
end

"""
    from_independent(x::AbstractVector{<:Real}) -> BedState

The bed of the 6N values `x` in the order of `independent_state`, with `y_N2` filled as
`1 - y_CO2`. N = `length(x) ÷ 6`; an `ArgumentError` naming the length if it is not a
positive multiple of 6. Bounds are not checked. Plan Sec. 2.10.
"""
function from_independent(x::AbstractVector{<:Real})
    N = state_cells(x, "6N-vector of a bed state")
    y_CO2 = state_block(x, N, 2)
    return BedState{eltype(x)}(
        state_block(x, N, 1), vcat(transpose(y_CO2), transpose(1 .- y_CO2)),
        vcat(transpose(state_block(x, N, 3)), transpose(state_block(x, N, 4))), state_block(x, N, 5),
        state_block(x, N, 6),
    )
end

"""
    check_domain(name::AbstractString, values::AbstractVector, unit::AbstractString, lower::Real, upper::Real) -> AbstractVector

`values` (cells 1 to N, real numbers; the element type is left open because a row view of
a `BedState` of unknown number type infers as `Any`), or an `ArgumentError` for the first that is not finite or lies
outside the open interval `(lower, upper)`, naming `name`, the value with its SI `unit`
and the cell.
"""
function check_domain(
        name::AbstractString, values::AbstractVector, unit::AbstractString, lower::Real, upper::Real,
    )
    for (j, value) in enumerate(values)
        isfinite(value) || throw(ArgumentError("$name = $(with_unit(value, unit)) in cell $j is not finite"))
        lower < value < upper || throw(
            ArgumentError(
                "$name = $(with_unit(value, unit)) in cell $j is outside the transform's domain " *
                    with_unit("($lower, $upper)", unit),
            ),
        )
    end
    return values
end

"""
    to_unconstrained(bed::BedState{V}) -> Vector{V}

The filter's transformed variables of `bed`, in the block order of `independent_state`:
log(P / 1 Pa); logit(y_CO2) = log(y_CO2) - log1p(-y_CO2); log(q_i / 1 mol m⁻³);
T and T_w in K unchanged. Values are in SI units, so the references are 1 in those
units. An `ArgumentError` naming the quantity, value, unit and cell for the first value
outside the transform's domain, field by field and cell by cell: P ≤ 0, y_CO2 outside
(0, 1), q ≤ 0, or any value not finite. `MOCCA_BOUNDS` is not checked, and the stored
`y_N2` is not read. Plan Sec. 2.10 (transforms); filter plan Sec. 2.
"""
function to_unconstrained(bed::BedState)
    N = length(bed.P)
    y_CO2 = view(bed.y, 1, :)
    q_CO2, q_N2 = view(bed.q, 1, :), view(bed.q, 2, :)
    check_domain("P", bed.P, STATE_UNITS.P, 0, Inf)
    check_domain("y_CO2", y_CO2, STATE_UNITS.y, 0, 1)
    check_domain("q_CO2", q_CO2, STATE_UNITS.q, 0, Inf)
    check_domain("q_N2", q_N2, STATE_UNITS.q, 0, Inf)
    check_domain("T", bed.T, STATE_UNITS.T, -Inf, Inf)
    check_domain("T_w", bed.T_w, STATE_UNITS.T_w, -Inf, Inf)
    z = similar(bed.P, 6 * N)
    state_block(z, N, 1) .= log.(bed.P)
    state_block(z, N, 2) .= log.(y_CO2) .- log1p.(.-y_CO2)
    state_block(z, N, 3) .= log.(q_CO2)
    state_block(z, N, 4) .= log.(q_N2)
    state_block(z, N, 5) .= bed.T
    state_block(z, N, 6) .= bed.T_w
    return z
end

"""
    from_unconstrained(z::AbstractVector{<:Real}) -> BedState

The bed of the transformed variables `z` (`to_unconstrained`'s order): exp for P (Pa)
and q_i (mol m⁻³), the logistic 1 / (1 + exp(-z)) for y_CO2, identity for T and T_w
(K), and `y_N2` filled as `1 - y_CO2`. An `ArgumentError` naming the length if it is not
a positive multiple of 6, and naming the transformed quantity and cell of the first
entry that is not finite. The result can lie outside `MOCCA_BOUNDS` (`move_into_bounds`).
Plan Sec. 2.10.
"""
function from_unconstrained(z::AbstractVector{<:Real})
    N = state_cells(z, "transformed bed state")
    names = ("log P", "logit y_CO2", "log q_CO2", "log q_N2", "T", "T_w")
    units = (STATE_UNITS.y, STATE_UNITS.y, STATE_UNITS.y, STATE_UNITS.y, STATE_UNITS.T, STATE_UNITS.T_w)
    for k in 1:6, (j, value) in enumerate(state_block(z, N, k))
        isfinite(value) || throw(ArgumentError("$(names[k]) = $(with_unit(value, units[k])) in cell $j is not finite"))
    end
    logit_y = state_block(z, N, 2)
    y_CO2 = @. 1 / (1 + exp(-logit_y))
    return BedState(
        exp.(state_block(z, N, 1)), vcat(transpose(y_CO2), transpose(1 .- y_CO2)),
        vcat(transpose(exp.(state_block(z, N, 3))), transpose(exp.(state_block(z, N, 4)))),
        state_block(z, N, 5), state_block(z, N, 6),
    )
end

"""
    BoundCounts{T <: Real}

The moves of one call of `move_into_bounds`, or of several merged by `merge_counts`, per
stored bed variable of `BOUND_VARIABLES` (named tuples with those names): `lower` and
`upper`, the number of values moved to the lower and to the upper bound of
`MOCCA_BOUNDS`, and `distance`, the largest distance a value of that variable was moved
(zero if none): relative to the bound it was moved to for P, y and q (1), in K for T and
T_w. The upper bounds of P, q, T and T_w are infinite, so their upper counts stay zero.
W18 choice 3; D006.

    BoundCounts(lower::NamedTuple, upper::NamedTuple, distance::NamedTuple) -> BoundCounts
"""
struct BoundCounts{T <: Real}
    lower::NamedTuple{BOUND_VARIABLES, NTuple{7, Int}}
    upper::NamedTuple{BOUND_VARIABLES, NTuple{7, Int}}
    distance::NamedTuple{BOUND_VARIABLES, NTuple{7, T}}
end

"""
    no_moves(::Type{T}) -> BoundCounts{T}

The counts of no move: every count 0 and every distance zero in `T`.
"""
function no_moves(::Type{T}) where {T <: Real}
    zeros = NamedTuple{BOUND_VARIABLES}(ntuple(_ -> 0, length(BOUND_VARIABLES)))
    return BoundCounts(zeros, zeros, NamedTuple{BOUND_VARIABLES}(ntuple(_ -> zero(T), length(BOUND_VARIABLES))))
end

"""
    merge_counts(a::BoundCounts, b::BoundCounts) -> BoundCounts

The counts of `a` and `b` added and the larger of their distances, variable by variable;
associative and commutative, so a merge does not depend on its order. W18 choice 3.
"""
function merge_counts(a::BoundCounts, b::BoundCounts)
    return BoundCounts(map(+, a.lower, b.lower), map(+, a.upper, b.upper), map(max, a.distance, b.distance))
end

"""
    variable_moves(name::Symbol, before::AbstractVector, after::AbstractVector, bounds::Tuple{Real, Real}, relative::Bool) -> Tuple{Int, Int, Real}

`(lower, upper, distance)` for one bed variable: how many values differ between
`before` and `after` (cells 1 to N) and sit in `after` on the lower or the upper bound
of `bounds`, and the largest move, relative to the bound if `relative`, absolute
otherwise. An `ErrorException` naming `name` and the cell if a value was changed to
anything but a bound, which the clamp of Mocca's `restart_state` never does.
"""
function variable_moves(
        name::Symbol, before::AbstractVector, after::AbstractVector, bounds::Tuple{Real, Real},
        relative::Bool,
    )
    lower, upper = bounds
    n_lower, n_upper = 0, 0
    distance = zero(promote_type(eltype(before), eltype(after)))
    for (j, (x, moved)) in enumerate(zip(before, after))
        moved == x && continue
        bound = if moved == lower
            n_lower += 1
            lower
        elseif moved == upper
            n_upper += 1
            upper
        else
            error("$name in cell $j was changed from $x to $moved, which is not one of its bounds $bounds")
        end
        distance = max(distance, relative ? abs(moved - x) / abs(bound) : abs(moved - x))
    end
    return n_lower, n_upper, distance
end

"""
    bound_counts(before::BedState, after::BedState) -> BoundCounts

The moves from `before` to `after` (the bed `Mocca.restart_state` holds) of each
variable of `BOUND_VARIABLES` against `MOCCA_BOUNDS` (`variable_moves`): relative to the
bound for P, y and q, absolute (K) for T and T_w. W18 choice 3.
"""
function bound_counts(before::BedState, after::BedState)
    moves = (
        variable_moves(:P, before.P, after.P, MOCCA_BOUNDS.P, true),
        variable_moves(:y_CO2, view(before.y, 1, :), view(after.y, 1, :), MOCCA_BOUNDS.y, true),
        variable_moves(:y_N2, view(before.y, 2, :), view(after.y, 2, :), MOCCA_BOUNDS.y, true),
        variable_moves(:q_CO2, view(before.q, 1, :), view(after.q, 1, :), MOCCA_BOUNDS.q, true),
        variable_moves(:q_N2, view(before.q, 2, :), view(after.q, 2, :), MOCCA_BOUNDS.q, true),
        variable_moves(:T, before.T, after.T, MOCCA_BOUNDS.T, false),
        variable_moves(:T_w, before.T_w, after.T_w, MOCCA_BOUNDS.T_w, false),
    )
    return BoundCounts(
        NamedTuple{BOUND_VARIABLES}(map(m -> m[1], moves)), NamedTuple{BOUND_VARIABLES}(map(m -> m[2], moves)),
        NamedTuple{BOUND_VARIABLES}(promote(map(m -> m[3], moves)...)),
    )
end

"""
    move_into_bounds(model::CycleModel, state::PlantState) -> Tuple{PlantState, BoundCounts}

`state`'s bed with each finite value outside `MOCCA_BOUNDS` moved to its bound by
Mocca, and the counts of the moves (`BoundCounts`, from comparing the input bed with the
returned one). The bed is set up as `set_state` does (`Mocca.setup_flowsheet_state`, then
`Mocca.restart_state`), but checked with `check_state(state; check_bounds = false)`, so
values outside the bounds reach Jutul's `setup_state`, which clamps each primary
componentwise without renormalising y. That is observed behaviour of a public Mocca
function at the pinned versions (test PI46), not a documented contract. The bed Mocca
then holds is read back (`get_state`) and checked with bounds on. Returns a state without
devices; `set_state` rebuilds them from the moved bed. Inputs are not mutated.

`ArgumentError` for a state with devices (a sigma point carries none), and the errors of
`mocca_state` without the bound check: non-finite values, mole fractions whose sum is
off 1 by more than `MOLE_FRACTION_SUM_TOLERANCE`, a cell count other than the model's,
and a state that is not a `PlantState{Float64}`. A `ConcurrencyViolationError` if the
model is bound to another task. Parent plan question 24 (ii); filter plan Sec. 2; D006.
"""
function move_into_bounds(model::CycleModel, state::PlantState)
    check_task(model)
    state.devices === nothing ||
        throw(ArgumentError("move_into_bounds takes a state without devices (a sigma point), got a state with devices"))
    mocca = mocca_state(model.process, state, model.numerics.ncells; check_bounds = false)
    moved = check_state(get_state(model, mocca).bed)
    return PlantState(moved), bound_counts(state.bed, moved)
end
