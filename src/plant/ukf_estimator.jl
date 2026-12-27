# Filter plan W32 and W33 (docs/plans/mpc-ukf-filter.md), the parts that need no owner
# decision: the noise settings as whole matrices (FilterNoise; the process noise per second,
# scaled by each interval's length, question 11 (a), D032), the unscented filter behind
# the estimator interface (UnscentedFilter, holding the controller's worker pool), its state
# and initial state, and the propagation of its sigma points on the pool, each moved into
# Mocca's bounds and propagated through the input pieces (W18), with the bound moves merged
# in item order and a failed point ending the propagation (SigmaPointFailed); the update
# cadence (update_schedule, question 4 revised 2026-12-24); and `estimate`: one predict per
# update, the points carried across calls after the last update (question 13 (b)), the
# observation function on the filter signals (question 7 (a)), and the controller state
# moved into Mocca's bounds (question 12 (a), with the first-estimate rule (c)). The
# filter works in the transformed variables of `to_unconstrained` (D031). SI units at the
# boundary.

"""
    TRANSFORMED_VARIABLES

The transformed variables of `to_unconstrained`, block by block: their names and units, the
log and logit blocks being dimensionless (P / 1 Pa and q_i / 1 mol m⁻³ under the log).
"""
const TRANSFORMED_VARIABLES = (
    names = ("log P", "logit y_CO2", "log q_CO2", "log q_N2", "T", "T_w"), units = ("1", "1", "1", "1", "K", "K"),
)

"""
    transformed_variable(i::Integer, N::Integer) -> Tuple{String, String}

The label (`"<name> cell <j>"`) and unit of entry `i` of a vector of the transformed
variables of N cells.
"""
function transformed_variable(i::Integer, N::Integer)
    k, j = divrem(i - 1, N)
    return "$(TRANSFORMED_VARIABLES.names[k + 1]) cell $(j + 1)", TRANSFORMED_VARIABLES.units[k + 1]
end

"""
    signal_units(set::MeasurementSet) -> Vector{String}

The SI unit of each signal of `set` in the order of `signal_names`: 1 for the mole
fractions, mol s⁻¹ for the molar flows, Pa for the pressures, K for the temperatures.
"""
function signal_units(set::MeasurementSet)
    units = ["1", "1", STATE_UNITS.F, STATE_UNITS.F, "1", STATE_UNITS.F]
    append!(units, fill(STATE_UNITS.P, length(set.P_positions)), fill(STATE_UNITS.T, length(set.T_positions)))
    set.wall && append!(units, fill(STATE_UNITS.T_w, length(set.T_positions)))
    return units
end

"""
    FILTER_LEFT_OUT

The signals of a `MeasurementSet` the filter never uses: the outlet and feed molar flows,
which the redrawn observation sigma points cannot provide without device primaries
(question 7 (a)), and the applied feed CO2 fraction, which does not depend on the state
(filter plan Sec. 2, Measurement function).
"""
const FILTER_LEFT_OUT = ("F_out_L", "F_out_0", "y_feed", "F_feed")

"""
    filter_rows(set::MeasurementSet) -> Vector{Int}

The indices, in the order of `signal_names`, of the filter signals of `set`: every signal
but `FILTER_LEFT_OUT`.
"""
filter_rows(set::MeasurementSet) = findall(!in(FILTER_LEFT_OUT), signal_names(set))

"""
    filter_signals(set::MeasurementSet) -> Vector{String}

The names of the signals the filter reads, in the order of `signal_names`: the outlet CO2
fractions `y_out_L`, `y_out_0` (1), the pressures `P@z` (Pa), the temperatures `T@z` and,
if `set.wall`, `T_w@z` (K), with z in m. The rows and columns of `R_n` (`FilterNoise`).
"""
filter_signals(set::MeasurementSet) = signal_names(set)[filter_rows(set)]

"""
    product_unit(a::AbstractString, b::AbstractString) -> String

The unit of a product of quantities in the units `a` and `b`: `"1"` for two dimensionless,
the other for one dimensionless, `"(a)^2"` (brackets only around a compound unit) for equal
units, `"a b"` otherwise.
"""
function product_unit(a::AbstractString, b::AbstractString)
    a == "1" && return String(b)
    b == "1" && return String(a)
    a == b && return occursin(' ', a) || occursin('⁻', a) ? "($a)^2" : "$a^2"
    return "$a $b"
end

"""
    rate_unit(unit::AbstractString) -> String

`unit` per second: `"s⁻¹"` for a dimensionless `unit`, `"<unit> s⁻¹"` otherwise.
"""
rate_unit(unit::AbstractString) = unit == "1" ? "s⁻¹" : "$unit s⁻¹"

"""
    check_covariance(A::AbstractMatrix{<:Real}, name::AbstractString, labels::AbstractVector{<:AbstractString}, units::AbstractVector{<:AbstractString}; per_second::Bool = false) -> Nothing

An `ArgumentError` naming `name` if the covariance `A` of the variables `labels` (in
`units`) is not square of their number; naming the entry, its two variables and its unit
(the product of theirs, per second if `per_second`) for the first entry, row by row, that
is not finite, and for the first pair (i, j), i < j, with A[i, j] != A[j, i] (exact
symmetry); and, unless the Cholesky factorisation of `A` succeeds (`cholesky` of its upper
triangle, generic in the number type: LAPACK for Float32 and Float64, Julia's own for
BigFloat), saying that `A` is not positive definite and naming the variable at the pivot
where it fails (question 10 (a)). A singular matrix, a diagonal one with a zero included,
is refused.
"""
function check_covariance(
        A::AbstractMatrix{<:Real}, name::AbstractString, labels::AbstractVector{<:AbstractString},
        units::AbstractVector{<:AbstractString}; per_second::Bool = false,
    )
    n = length(labels)
    unit_of = (u::AbstractString) -> per_second ? rate_unit(u) : String(u)
    size(A) == (n, n) || throw(
        ArgumentError("$name is $(size(A, 1)) x $(size(A, 2)), expected $n x $n ($(join(unique(unit_of.(units)), ", ")) per entry)"),
    )
    entry = (i::Integer, j::Integer) -> "(row $(labels[i]), column $(labels[j]); unit $(unit_of(product_unit(units[i], units[j]))))"
    for i in 1:n, j in 1:n
        isfinite(A[i, j]) || throw(ArgumentError("$name[$i, $j] = $(A[i, j]) is not finite $(entry(i, j))"))
    end
    for j in 1:n, i in 1:(j - 1)
        A[i, j] == A[j, i] || throw(
            ArgumentError("$name[$i, $j] = $(A[i, j]) differs from $name[$j, $i] = $(A[j, i]) $(entry(i, j)): not exactly symmetric"),
        )
    end
    factor = cholesky(Symmetric(A, :U); check = false)
    if !issuccess(factor)
        k = factor.info
        throw(
            ArgumentError(
                "$name is not positive definite: its Cholesky factorisation fails at pivot $k, $(labels[k]) " *
                    "(unit $(unit_of(product_unit(units[k], units[k]))))",
            ),
        )
    end
    return nothing
end

"""
    FilterNoise{T <: Real}

The noise settings of the unscented filter as whole matrices (filter plan W33; the plan's Q,
R and P_0): `R_v_rate`, the process-noise covariance per second, 6N x 6N in the transformed
variables of `to_unconstrained` (block order P, y_CO2, q_CO2, q_N2, T, T_w over cells 1 to
N), whose product with an interval's length (`process_noise`) is the R^v added to the
propagated covariance of that interval (D031, D032); `R_n`, the measurement-noise
covariance, m x m over the m filter signals of a `MeasurementSet` (`filter_signals`: the
flows and y_feed left out, question 7 (a)); `P0`, the covariance of the initial estimate in
the transformed variables. Entry (i, j) of `P0` is in the product of the units of variables
i and j: 1 among the log and logit blocks, K against T or T_w, K^2 among T and T_w; of
`R_v_rate` the same per second (s⁻¹, K s⁻¹, K^2 s⁻¹); of `R_n` the signals' (1, Pa, K).
All three are positive definite (question 10 (a)). No value is chosen here: every entry is
a config value (question 5, open). Ref: [wan2001, Table 7.3 (R^v, R^n), Eq. (7.51)]; D032

    FilterNoise(R_v_rate::AbstractMatrix{<:Real}, R_n::AbstractMatrix{<:Real}, P0::AbstractMatrix{<:Real}, measurements::MeasurementSet) -> FilterNoise

Copies the matrices in one number type. `ArgumentError` naming the matrix for a size that
is not 6N x 6N with N >= 1 (`R_v_rate`, and `P0` the same size) or m x m for the m filter
signals of `measurements` (`R_n`), and from `check_covariance`: an entry that is not finite
or breaks exact symmetry (naming it, its variables and unit), or a matrix that is not
positive definite (naming the variable at the failing pivot).
"""
struct FilterNoise{T <: Real}
    R_v_rate::Matrix{T}
    R_n::Matrix{T}
    P0::Matrix{T}
end

function FilterNoise(
        R_v_rate::AbstractMatrix{<:Real}, R_n::AbstractMatrix{<:Real}, P0::AbstractMatrix{<:Real}, measurements::MeasurementSet,
    )
    n = size(R_v_rate, 1)
    size(R_v_rate, 2) == n || throw(
        ArgumentError("R_v_rate is $n x $(size(R_v_rate, 2)), expected a square 6N x 6N matrix (transformed variables, per s)"),
    )
    N = n > 0 && n % 6 == 0 ? n ÷ 6 : throw(
            ArgumentError("R_v_rate is $n x $n; its size must be a positive multiple of 6, 6N for N cells (transformed variables, per s)"),
        )
    size(P0) == (n, n) ||
        throw(ArgumentError("P0 is $(size(P0, 1)) x $(size(P0, 2)), expected $n x $n like R_v_rate (transformed variables)"))
    variables = [transformed_variable(i, N) for i in 1:n]
    labels, units = first.(variables), last.(variables)
    rows = filter_rows(measurements)
    signals = signal_names(measurements)[rows]
    m = length(signals)
    size(R_n) == (m, m) || throw(
        ArgumentError("R_n is $(size(R_n, 1)) x $(size(R_n, 2)), expected $m x $m for the $m filter signals of the measurement set ($(join(signals, ", ")))"),
    )
    check_covariance(R_v_rate, "R_v_rate", labels, units; per_second = true)
    check_covariance(R_n, "R_n", signals, signal_units(measurements)[rows])
    check_covariance(P0, "P0", labels, units)
    T = promote_type(eltype(R_v_rate), eltype(R_n), eltype(P0))
    return FilterNoise{T}(Matrix{T}(R_v_rate), Matrix{T}(R_n), Matrix{T}(P0))
end

"""
    process_noise(noise::FilterNoise, dt::Real) -> Matrix{<:Real}

R^v of an interval of length `dt` (s): `dt` times `noise.R_v_rate` (per s), entry by entry,
so exactly symmetric and positive definite with `R_v_rate`. The process noise is taken to
grow linearly with the time the sigma points are advanced (question 11 (a), D032).
`ArgumentError` naming `dt` in s unless it is positive and finite.
Ref: [wan2001, Table 7.3, Eq. (7.55) (R^v)]; D032
"""
function process_noise(noise::FilterNoise, dt::Real)
    isfinite(dt) && dt > 0 ||
        throw(ArgumentError("dt = $(with_unit(dt, "s")): the interval length must be positive and finite"))
    return dt .* noise.R_v_rate
end

"""
    interval_length(position::CyclePosition, segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}) -> Real

The process time (s) of the planned `segments` (`(t_end, piece, restart)` of
`input_segments`) from `position`: the sum, in order, of each segment's length, `t_end`
less the end of the segment before (or `position.elapsed`), or less 0 for the first
segment of a new step, so that an interval across a step end is not a step-local
difference. 0 for no segments. Question 11 (a); D032.
"""
function interval_length(position::CyclePosition, segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}})
    T = promote_type(typeof(position.elapsed), fieldtype(eltype(segments), 1))
    step, start, total = position.step, T(position.elapsed), zero(T)
    for (t_end, piece, _) in segments
        if piece.step !== step
            step, start = piece.step, zero(T)
        end
        total += t_end - start
        start = T(t_end)
    end
    return total
end

"""
    update_schedule(series::AbstractVector{<:MeasurementSeries}, pending::Integer, k::Integer, start::CyclePosition, at::CyclePosition) -> Tuple{Vector{<:NamedTuple}, Int}

The filter's updates over one estimator call from `start` to `at`, from the sample times of
the call's `series` alone (no simulation): the samples are counted in cycle order, step by
step, starting from `pending`, the count carried in from the calls before; a sample is an
update when the count reaches `k` (the filter's `update_every`) or when it is the decision
point, the sample at `at` of a call that ends in adsorption; each update sets the count to
0. The samples between updates are not used. No update is forced at a step end or at the
end of a call that does not end in adsorption (the cycle-end call), and the count carries
on across steps, calls and cycles. Returns the updates in order, each `(; step, t, series,
sample)`, its step, step-local time (s) and the index of its series in `series` and of its
sample there, and the count after the call. Filter plan Sec. 2, Update cadence (question 4,
revised 2026-12-24).

The samples are taken to be of `start`'s cycle (an estimator call spans at most the rest of
one cycle). `ArgumentError` naming `k` below 1, `pending` outside 0 to k - 1, and, with the
step and time in s: a sample not strictly after the one before in cycle order; a sample at
or before `start`, or after `at`; and, for a call ending in adsorption, a last sample (or
none) that is not at `at`, so that no decision point is missed, a decision at 0 s of
adsorption included.
"""
function update_schedule(
        series::AbstractVector{<:MeasurementSeries}, pending::Integer, k::Integer, start::CyclePosition, at::CyclePosition,
    )
    k >= 1 || throw(ArgumentError("k = $k samples per update must be at least 1"))
    0 <= pending < k || throw(ArgumentError("pending = $pending samples must be from 0 to k - 1 = $(k - 1)"))
    V = eltype(fieldtype(eltype(series), :t))
    T = promote_type(V, typeof(start.elapsed), typeof(at.elapsed))
    named = (step::Symbol, t::Real) -> "($step, $(with_unit(t, "s")))"
    first_key = (start.cycle, step_index(start.step), T(start.elapsed))
    end_key = (at.cycle, step_index(at.step), T(at.elapsed))
    decision = at.step === :ads
    updates = @NamedTuple{step::Symbol, t::V, series::Int, sample::Int}[]
    count = Int(pending)
    previous = nothing
    for (j, s) in enumerate(series), (i, t) in enumerate(s.t)
        key = (start.cycle, step_index(s.step), T(t))
        previous === nothing || first(previous) < key || throw(
            ArgumentError("the sample $(named(s.step, t)) is not after the sample $(named(last(previous)...)) before it in cycle order"),
        )
        first_key < key || throw(
            ArgumentError("the sample $(named(s.step, t)) is at or before the start of the call's span, $(named(start.step, start.elapsed))"),
        )
        key <= end_key || throw(
            ArgumentError("the sample $(named(s.step, t)) is after the end of the call's span, $(named(at.step, at.elapsed))"),
        )
        count += 1
        if count == k || decision && key == end_key
            push!(updates, (; step = s.step, t, series = j, sample = i))
            count = 0
        end
        previous = (key, (s.step, t))
    end
    if decision && (previous === nothing || first(previous) != end_key)
        got = previous === nothing ? "no sample" : "its last sample at $(named(last(previous)...))"
        throw(
            ArgumentError(
                "the call ends at the decision point $(named(at.step, at.elapsed)) and has $got; " *
                    "the filter updates there with the sample at that time",
            ),
        )
    end
    return updates, count
end

"""
    UnscentedFilter{M <: CycleModel, P <: WorkerPool, S <: MeasurementSet, W <: UnscentedWeights, N <: FilterNoise} <: Estimator

The unscented Kalman filter on the controller model (filter plan W32): the controller
`model`, the controller's worker `pool` (the policy's own; `plan` runs the estimate and
the search one after the other, so they never share it at once), the `measurements` it
reads, the unscented `weights` of the 6N transformed variables (alpha, beta, kappa; wan2000
Eq. 15), `update_every`, k, the number of samples counted per update (`update_schedule`;
question 4 as revised 2026-12-24; D032 for the interval R^v covers), and the `noise`. Filter plan Sec. 2; D031; D032.

    UnscentedFilter(model::CycleModel, pool::WorkerPool, measurements::MeasurementSet, noise::FilterNoise; alpha::Real, beta::Real, kappa::Real, update_every::Integer) -> UnscentedFilter

No setting has a default (config values). `ArgumentError` naming the worker for a pool
model whose numerics differ from `model`'s (cells, report steps, tolerance, simulator),
naming `update_every` if it is below 1, naming `R_v_rate` or `R_n` for a size other than
6N x 6N for the model's N cells or m x m for the m filter signals of `measurements`
(`filter_signals`), and from `UnscentedWeights`.
"""
struct UnscentedFilter{M <: CycleModel, P <: WorkerPool, S <: MeasurementSet, W <: UnscentedWeights, N <: FilterNoise} <: Estimator
    model::M
    pool::P
    measurements::S
    weights::W
    update_every::Int
    noise::N
end

function UnscentedFilter(
        model::CycleModel, pool::WorkerPool, measurements::MeasurementSet, noise::FilterNoise;
        alpha::Real, beta::Real, kappa::Real, update_every::Integer,
    )
    for (k, worker_model) in enumerate(pool.models)
        worker_model isa CycleModel && worker_model.numerics == model.numerics || throw(
            ArgumentError(
                "worker $k of the pool has a model with numerics " *
                    "$(worker_model isa CycleModel ? worker_model.numerics : typeof(worker_model)), " *
                    "the filter's model $(model.numerics); the sigma points are propagated on the pool's models",
            ),
        )
    end
    update_every >= 1 || throw(ArgumentError("update_every = $update_every samples per update must be at least 1"))
    N = model.numerics.ncells
    L = 6 * N
    size(noise.R_v_rate) == (L, L) || throw(
        ArgumentError("R_v_rate is $(size(noise.R_v_rate, 1)) x $(size(noise.R_v_rate, 2)), expected $L x $L, 6N for the model's N = $N cells"),
    )
    m = length(filter_rows(measurements))
    size(noise.R_n) == (m, m) || throw(
        ArgumentError("R_n is $(size(noise.R_n, 1)) x $(size(noise.R_n, 2)), expected $m x $m for the $m filter signals of the filter's measurement set"),
    )
    T = float(promote_type(typeof(alpha), typeof(beta), typeof(kappa)))
    weights = UnscentedWeights(T, L, alpha, beta, kappa)
    return UnscentedFilter(model, pool, measurements, weights, Int(update_every), noise)
end

"""
    FilterUpdate{V <: Real, C <: BoundCounts}

One row of an `UnscentedState`'s log, one per update: the `step` and step-local time `t`
(s) of the update, the length `dt` (s) of its predict, the process time since the last
update (D032; across calls when points were carried, question 13 (b)), the number of
filter signals `used` in the update and of those left out as `unavailable` (D030), and
the bound moves `counts` of the predict's sigma points merged in column order (D006).
"""
struct FilterUpdate{V <: Real, C <: BoundCounts}
    step::Symbol
    t::V
    dt::V
    used::Int
    unavailable::Int
    counts::C
end

"""
    CarriedPoints{V <: Real, S <: PlantState, C <: BoundCounts}

The sigma points of a predict not yet ended by an update, carried from one estimator call
to the next (question 13 (b)): the propagated points `z` (transformed variables, one
column per point, 2L + 1 columns; none, L x 0, when nothing is carried), their end
`states` in column order (with device primaries, as propagated; empty when nothing is
carried), the process time `dt` (s) they have been advanced since they were drawn, and
the bound moves `counts` of their draw (D006). The points were drawn from the `x_hat` and
`P` of the state that carries them.
"""
struct CarriedPoints{V <: Real, S <: PlantState, C <: BoundCounts}
    z::Matrix{V}
    states::Vector{S}
    dt::V
    counts::C
end

"""
    UnscentedState{V <: Real, Q <: CyclePosition, H <: Ledger, R <: FilterUpdate, S <: PlantState, C <: BoundCounts}

The state of an `UnscentedFilter`: the estimate `x_hat` and its covariance `P` in the
transformed variables of `to_unconstrained` (entry units as in `FilterNoise`), at the
last update (or the initial ones); `position`, where the filter's last call ended and the
next one starts; `head`, the ledger of the cycle so far (mol, J, s); `pending`, the number
of samples counted since the last update (question 4, revised 2026-12-24); the `log` of
its updates (`FilterUpdate`); the points `carried` since the last update (`CarriedPoints`,
question 13 (b)); `initial`, the initial plant state while the filter has made no predict
and no update since it was set up, `nothing` afterwards (the first-estimate rule,
question 12 (c)); and `moves`, the bound moves of the controller state of each call
(`controller_estimate`; D006), in call order.
"""
struct UnscentedState{V <: Real, Q <: CyclePosition, H <: Ledger, R <: FilterUpdate, S <: PlantState, C <: BoundCounts}
    x_hat::Vector{V}
    P::Matrix{V}
    position::Q
    head::H
    pending::Int
    log::Vector{R}
    carried::CarriedPoints{V, S, C}
    initial::Union{Nothing, S}
    moves::Vector{C}
end

"""
    initial_estimator_state(estimator::UnscentedFilter, state::PlantState, position::CyclePosition) -> UnscentedState

The filter's state before its first call: `x_hat0 = to_unconstrained(state.bed)`, the
start on the controller grid taken as the expected initial state (Eq. 7.50) in the
transformed variables, `P` a copy of the noise's `P0` (Eq. 7.51), at `position`, the start
of a cycle, with an empty head, no sample pending, an empty log, no points carried,
`state` itself kept for the first-estimate rule (question 12 (c)) and no moves.
`ArgumentError` naming the cell counts for a state not on the model's N cells, naming the
position for one that is not a cycle's start (as `NoCorrection`), and from
`to_unconstrained`.
Ref: [wan2001, Eqs. (7.50), (7.51)]; D031
"""
function initial_estimator_state(estimator::UnscentedFilter, state::PlantState, position::CyclePosition)
    N = estimator.model.numerics.ncells
    length(state.bed.P) == N ||
        throw(ArgumentError("the start state has $(length(state.bed.P)) cells, the filter's model $N"))
    start = initial_estimator_state(NoCorrection(estimator.model), state, position)
    x_hat = to_unconstrained(state.bed)
    P0 = estimator.noise.P0
    V = promote_type(eltype(x_hat), eltype(P0))
    C = BoundCounts{V}
    S = typeof(state)
    carried = CarriedPoints(Matrix{V}(undef, length(x_hat), 0), S[], zero(V), no_moves(V))
    return UnscentedState(Vector{V}(x_hat), Matrix{V}(P0), position, start.head, 0, FilterUpdate{V, C}[], carried, state, C[])
end

"""
    SigmaPointFailed{V <: Real} <: Exception

The propagation of a sigma point failed: the point in column `index` of the sigma-point
matrix (X_{index - 1} of wan2000 Eq. 15), the `step` and step-local time `t` (s) it had
reached (the end of its last segment whose hook returned, or its start), and the `cause`.
Filter plan Sec. 2: the update stops, with no clamp, jitter or retry.
"""
struct SigmaPointFailed{V <: Real} <: Exception
    index::Int
    step::Symbol
    t::V
    cause::Exception
end

function Base.showerror(io::IO, e::SigmaPointFailed)
    print(
        io, "SigmaPointFailed: the sigma point in column $(e.index) (X_$(e.index - 1)) failed after reaching step ",
        "$(e.step) at $(with_unit(e.t, "s")): ", sprint(showerror, e.cause),
    )
    return nothing
end

"""
    point_job(model::CycleModel, index::Integer, start::Function, position::CyclePosition, segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}, point_hook::Any) -> NamedTuple

One point's propagation on a worker's `model`: `start()` gives its state and bound moves,
then the state is advanced from `position` through the planned `segments`
(`advance_segments`, the plan of `input_segments`). Returns `(; z, state, position,
records, counts)`: the end state in the transformed variables, the end state, position and
segment records, and the bound moves. `point_hook`, if given, is called as
`point_hook(index, record)` after each segment. Any exception, of `start()` included, is
rethrown as `SigmaPointFailed` with `index` and the step and time reached.
"""
function point_job(
        model::CycleModel, index::Integer, start::Function, position::CyclePosition,
        segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}, point_hook::Any,
    )
    reached = Ref{Tuple{Symbol, Any}}((position.step, position.elapsed))
    try
        state0, counts = start()
        segment_hook = function (record::SegmentRecord)
            point_hook === nothing || point_hook(index, record)
            reached[] = (record.step, record.t_end)
            return nothing
        end
        state, at, records = advance_segments(model, state0, position, segments; segment_hook)
        return (; z = to_unconstrained(state.bed), state, position = at, records, counts)
    catch exception
        step, t = reached[]
        throw(SigmaPointFailed(Int(index), step, t, exception))
    end
end

"""
    sigma_point_job(model::CycleModel, index::Integer, z::AbstractVector{<:Real}, position::CyclePosition, segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}, point_hook::Any) -> NamedTuple

One sigma point's propagation on a worker's `model` (`point_job`): the bed of the
transformed variables `z` (`from_unconstrained`) moved into Mocca's bounds
(`move_into_bounds`, its counts kept), then advanced from `position` through the planned
`segments`. D006; D031.
"""
function sigma_point_job(
        model::CycleModel, index::Integer, z::AbstractVector{<:Real}, position::CyclePosition,
        segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}, point_hook::Any,
    )
    start = () -> move_into_bounds(model, PlantState(from_unconstrained(z)))
    return point_job(model, index, start, position, segments, point_hook)
end

"""
    propagate_points(estimator::UnscentedFilter, sigma::AbstractMatrix{<:Real}, position::CyclePosition, pieces::AbstractVector{<:InputPiece}; stops::AbstractVector{<:Tuple{Symbol, Real}} = Tuple{Symbol, typeof(position.elapsed)}[], point_hook::Any = nothing) -> NamedTuple

`propagate_points` on the segments `input_segments` plans from `position` through
`pieces` and the exact `stops` on the filter's model, its checks (and their
`ArgumentError`s) made before any point is propagated.
"""
function propagate_points(
        estimator::UnscentedFilter, sigma::AbstractMatrix{<:Real}, position::CyclePosition,
        pieces::AbstractVector{<:InputPiece}; stops::AbstractVector{<:Tuple{Symbol, Real}} = Tuple{Symbol, typeof(position.elapsed)}[],
        point_hook::Any = nothing,
    )
    # The segments' checks once, before any job, so that an input every point would refuse
    # is refused here and not as the failure of the first point.
    segments = input_segments(estimator.model, position, pieces, stops)
    return propagate_points(estimator, sigma, position, segments; point_hook)
end

"""
    propagate_points(estimator::UnscentedFilter, sigma::AbstractMatrix{<:Real}, position::CyclePosition, segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}; point_hook::Any = nothing) -> NamedTuple

The sigma points in the columns of `sigma` (transformed variables, 6N rows) propagated
through the process model F of the filter: each point mapped back to a bed, moved into
Mocca's bounds and advanced from `position` through the planned `segments` (`(t_end,
piece, restart)` of `input_segments` on the filter's model; `sigma_point_job`), one job
per column on the filter's worker pool. Returns `(; z, states, records, position,
counts)`: the propagated points X*_i as the columns of `z` (transformed variables), their
end states and segment records in column order, the position reached (the same for every
point) and the bound moves of every point merged by `merge_counts` in column order. The
results are in column order whatever the order the workers finish in (`run_jobs`). If any
point fails, the `SigmaPointFailed` of the first failing column is thrown and nothing is
merged or returned. The inputs are not mutated. `point_hook(index, record)`, if given,
runs on the worker after each segment of a point. `ArgumentError` for `sigma` without 6N
rows, before any point is propagated. Assumes the filter's model and the pool's models
share numerics (checked when the filter is built).
Ref: [wan2001, Eq. (7.53)]; D006; D031
"""
function propagate_points(
        estimator::UnscentedFilter, sigma::AbstractMatrix{<:Real}, position::CyclePosition,
        segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}; point_hook::Any = nothing,
    )
    L = estimator.weights.L
    size(sigma, 1) == L ||
        throw(ArgumentError("the sigma points have $(size(sigma, 1)) rows, expected L = 6N = $L (transformed variables)"))
    columns = [Vector(sigma[:, i]) for i in axes(sigma, 2)]
    job = (model::Any, i::Integer) -> sigma_point_job(model, i, columns[i], position, segments, point_hook)
    return collect_points(run_jobs(estimator.pool, job, collect(eachindex(columns))))
end

"""
    collect_points(results::AbstractVector) -> NamedTuple

The results of the point jobs of `run_jobs`, in column order, as `(; z, states, records,
position, counts)` (`propagate_points`): the `SigmaPointFailed` of the first failing
column thrown, otherwise the bound moves merged by `merge_counts` in column order.
"""
function collect_points(results::AbstractVector)
    for result in results
        result isa CapturedException && throw(result.ex)
    end
    counts = foldl(merge_counts, [result.counts for result in results])
    z = reduce(hcat, [result.z for result in results])
    states = [result.state for result in results]
    records = [result.records for result in results]
    return (; z, states, records, position = first(results).position, counts)
end

"""
    propagate_states(estimator::UnscentedFilter, states::AbstractVector{<:PlantState}, position::CyclePosition, segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}; point_hook::Any = nothing) -> NamedTuple

Carried points continued (question 13 (b)): their end `states` (`CarriedPoints`, in
column order) advanced further from `position` through the planned `segments`, one job per
point on the filter's worker pool, with no bound move, since they are states Mocca
propagated; a state that drifted outside Mocca's set is refused by the setter. Returns as
`propagate_points`, with no moves counted; the `SigmaPointFailed` of the first failing
column. Assumes the filter's model and the pool's models share numerics.
Ref: [wan2001, Eq. (7.53)]; D031
"""
function propagate_states(
        estimator::UnscentedFilter, states::AbstractVector{<:PlantState}, position::CyclePosition,
        segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}; point_hook::Any = nothing,
    )
    length(states) == 2 * estimator.weights.L + 1 || throw(
        ArgumentError("$(length(states)) carried states, expected 2L + 1 = $(2 * estimator.weights.L + 1)"),
    )
    T = eltype(first(states).bed.P)
    job = (model::Any, i::Integer) -> point_job(model, i, () -> (states[i], no_moves(T)), position, segments, point_hook)
    return collect_points(run_jobs(estimator.pool, job, collect(eachindex(states))))
end

"""
    observe_points(set::MeasurementSet, sigma::AbstractMatrix{<:Real}, step::Symbol, feed::FeedInput) -> Tuple{Matrix{<:Real}, Matrix{Bool}}

The filter's observation function H on the points in the columns of `sigma` (transformed
variables, 6N rows): for each point, `measure` of the bed `from_unconstrained` of its
column, without device primaries, in `step` under the applied `feed`, restricted to the
filter signals (`filter_rows`, in that order; the flows and y_feed left out, question
7 (a)). Without device primaries `measure` reads each outlet CO2 fraction (1) from the
gas of the end cell (N for `y_out_L`, 1 for `y_out_0`), available while its device is
open (`y_out_L` in adsorption and blowdown, `y_out_0` in evacuation); the pressures (Pa)
and temperatures (K) are always available. Returns the m x (2L + 1) values (NaN where
unavailable) and their flags. No bound move: `measure` calls no Mocca. The errors of
`from_unconstrained` and `measure`.
Ref: [wan2001, Eq. (7.57)]; [plant-interface derivation part 2, MEAS-1 to MEAS-5]; D031
"""
function observe_points(set::MeasurementSet, sigma::AbstractMatrix{<:Real}, step::Symbol, feed::FeedInput)
    rows = filter_rows(set)
    points = [measure(set, PlantState(from_unconstrained(Vector(sigma[:, i]))), step, feed) for i in axes(sigma, 2)]
    V = value_type(eltype(points))
    values = Matrix{V}(undef, length(rows), length(points))
    available = Matrix{Bool}(undef, length(rows), length(points))
    for (i, point) in enumerate(points)
        values[:, i] .= view(point.values, rows)
        available[:, i] .= view(point.available, rows)
    end
    return values, available
end

"""
    update_at_sample(estimator::UnscentedFilter, x_pred::AbstractVector{<:Real}, P_pred::AbstractMatrix{<:Real}, series::MeasurementSeries, sample::Integer, feed::FeedInput) -> Tuple{Vector, Matrix, Vector{Bool}}

The filter's measurement update with sample `sample` of `series`: the filter signals of
that sample (`filter_rows`; values in their SI units and the plant's flags), the
observation points redrawn from `x_pred` and `P_pred` (transformed variables) and mapped
by `observe_points` in the series' step under `feed`, and `R_n`, by `unscented_update`.
A signal is used only if the plant and every point flag it available (D030). Returns
`(x_hat, P, used)` over the filter signals.
Ref: [wan2001, Eq. (7.56) as resolved in U1 (c), Eqs. (7.57)-(7.63)]; D030; D031
"""
function update_at_sample(
        estimator::UnscentedFilter, x_pred::AbstractVector{<:Real}, P_pred::AbstractMatrix{<:Real},
        series::MeasurementSeries, sample::Integer, feed::FeedInput,
    )
    set = estimator.measurements
    rows = filter_rows(set)
    y, available = series.values[rows, sample], series.available[rows, sample]
    H = (sigma::AbstractMatrix{<:Real}) -> observe_points(set, sigma, series.step, feed)
    return unscented_update(H, x_pred, P_pred, y, available, estimator.noise.R_n, estimator.weights)
end

"""
    controller_estimate(model::CycleModel, z::AbstractVector{<:Real}) -> Tuple{PlantState, BoundCounts}

The controller state of the filter's estimate `z` (transformed variables): the bed
`from_unconstrained(z)`, without devices, moved into Mocca's bounds by `move_into_bounds`
on the filter's `model`, and the counts of the moves. The round trip of a value on a
bound can land a few ulp outside it (D006), which the refusing setter of the controller's
prediction would refuse. `z` is not changed. Filter plan question 12 (a); D006; D031.
"""
function controller_estimate(model::CycleModel, z::AbstractVector{<:Real})
    return move_into_bounds(model, PlantState(from_unconstrained(z)))
end

"""
    planned_position(model::CycleModel, position::CyclePosition, segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}) -> CyclePosition

The position the planned `segments` end at from `position`, as `advance_until` writes it
(`next_position`: a step's end as the next step at 0 s), without simulating.
"""
function planned_position(model::CycleModel, position::CyclePosition, segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}})
    for (t_end, piece, _) in segments
        D = step_duration(model.p.operating, piece.step, piece.decision)
        position = next_position(position, t_end, D, piece.decision)
    end
    return position
end

"""
    named_position(position::CyclePosition) -> String

`"cycle <c>, step <step>, <elapsed> s"`.
"""
named_position(position::CyclePosition) = "cycle $(position.cycle), step $(position.step), $(with_unit(position.elapsed, "s"))"

"""
    update_groups(segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}, updates::AbstractVector{<:NamedTuple}) -> Tuple{Vector, Vector}

The planned `segments` split at the `updates` of `update_schedule`: one group per update,
the segments since the previous update up to the one that ends at the update's step and
time, and the tail after the last update (possibly empty). `ArgumentError` naming the
update's step and time in s if no segment ends there.
"""
function update_groups(segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}, updates::AbstractVector{<:NamedTuple})
    S = eltype(segments)
    groups = Vector{S}[]
    current = S[]
    k = firstindex(updates)
    for segment in segments
        push!(current, segment)
        if k <= lastindex(updates) && segment[2].step === updates[k].step && segment[1] == updates[k].t
            push!(groups, current)
            current = S[]
            k += 1
        end
    end
    k <= lastindex(updates) && throw(
        ArgumentError("the update at ($(updates[k].step), $(with_unit(updates[k].t, "s"))) does not end a segment of the input's pieces"),
    )
    return groups, current
end

"""
    advance_points(estimator::UnscentedFilter, sigma::Any, carried::CarriedPoints, position::CyclePosition, segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}; point_hook::Any = nothing) -> NamedTuple

The points of a predict advanced through `segments` from `position`: the `carried` points
continued (`propagate_states`) if any are carried, otherwise the sigma points in the
columns of `sigma` drawn and moved (`propagate_points`).
"""
function advance_points(
        estimator::UnscentedFilter, sigma::Any, carried::CarriedPoints, position::CyclePosition,
        segments::AbstractVector{<:Tuple{Real, InputPiece, Bool}}; point_hook::Any = nothing,
    )
    isempty(carried.states) || return propagate_states(estimator, carried.states, position, segments; point_hook)
    return propagate_points(estimator, sigma, position, segments; point_hook)
end

"""
    no_points(carried::CarriedPoints) -> CarriedPoints

No points carried, in the types of `carried`.
"""
function no_points(carried::CarriedPoints)
    V = eltype(carried.z)
    return CarriedPoints(Matrix{V}(undef, size(carried.z, 1), 0), empty(carried.states), zero(V), no_moves(V))
end

"""
    estimate(estimator::UnscentedFilter, estimator_state::UnscentedState, input::EstimatorInput; point_hook::Any = nothing, propagation_hook::Any = nothing) -> Tuple{ControllerState, UnscentedState}

One estimator call of the unscented filter from `estimator_state` through the input's
pieces and samples (filter plan Sec. 2; questions 4, 7, 11, 12, 13):
1. The updates of the call by `update_schedule` from the input's sample times alone (k =
   `update_every`, the count carried in `pending`; the decision point an update), each a
   stop of the planned segments (`input_segments`); every refusal comes before any point
   is propagated.
2. Per update, one predict over the segments since the previous update (Eqs. 7.52-7.55):
   the sigma points of (x_hat, P) moved into Mocca's bounds and propagated, or the points
   carried from the previous call continued (question 13 (b)); R^v = `process_noise` of
   the process time since the last update, carried time included (D032). Then the update
   with the sample at that time (`update_at_sample`; Eqs. 7.56-7.63, D030). The samples
   between updates are not read.
3. After the last update (or with none), the tail to the end of the call: the points are
   propagated and carried in the returned state, with their time and bound moves; x_hat
   and P stay those of the last update (question 13 (b)). A call that ends at a decision
   point has no tail.
4. The head: the cycle's ledger folded from the central point's segment records
   (`fold_head`).
5. The controller state: if no predict and no update has been made since the filter was
   set up (`initial`), the initial plant state itself with no moves (question 12 (c));
   otherwise `controller_estimate` of x_hat, or of the weighted mean of the carried points
   (Eq. 7.54) when points are carried, moved into Mocca's bounds and counted
   (question 12 (a); D006). x_hat is never moved.
Returns the controller state, at the propagated position with the head, and the new
filter state: x_hat, P, the position reached, the head, the count pending, the log with
one `FilterUpdate` per update, the carried points, `initial` (`nothing` after a predict)
and the moves with this call's appended. The input state is not changed; a failure (a
`SigmaPointFailed`, an `ArgumentError` of the core) ends the call with nothing returned.
`input.state` and `input.ledger` are not read. `point_hook(index, record)` and
`propagation_hook(result)` (each predict's or tail's propagation, `propagate_points`'s
result), if given, are for tests.

`ArgumentError`, before any propagation: naming the series and both counts for a series
whose number of signals is not that of the filter's measurement set; naming both
positions when the pieces end, on the controller grid, elsewhere than the input's
position; those of `update_schedule` and `input_segments`.
Ref: [wan2001, Table 7.3, Eqs. (7.52)-(7.63)]; D006; D030; D031; D032
"""
function estimate(
        estimator::UnscentedFilter, estimator_state::UnscentedState, input::EstimatorInput;
        point_hook::Any = nothing, propagation_hook::Any = nothing,
    )
    model, set, w = estimator.model, estimator.measurements, estimator.weights
    s = estimator_state
    m = length(signal_names(set))
    for series in input.measurements
        size(series.values, 1) == m || throw(
            ArgumentError("the series of step $(series.step) has $(size(series.values, 1)) signals, the filter's measurement set $m"),
        )
    end
    plain = input_segments(model, s.position, input.pieces, Tuple{Symbol, typeof(s.position.elapsed)}[])
    reached = planned_position(model, s.position, plain)
    reached == input.position || throw(
        ArgumentError(
            "the input's pieces end, on the controller grid, at $(named_position(reached)); " *
                "the input's position is $(named_position(input.position))",
        ),
    )
    updates, pending = update_schedule(input.measurements, s.pending, estimator.update_every, s.position, input.position)
    segments = input_segments(model, s.position, input.pieces, [(u.step, u.t) for u in updates])
    groups, tail = update_groups(segments, updates)
    input.position.step === :ads && !isempty(tail) &&
        error("a call ending at the decision point $(named_position(input.position)) has segments after its last update")
    x_hat, P, carried, position, head, log = s.x_hat, s.P, s.carried, s.position, s.head, copy(s.log)
    for (group, update) in zip(groups, updates)
        dt = carried.dt + interval_length(position, group)
        propagated = Ref{Any}(nothing)
        F = function (sigma::AbstractMatrix{<:Real})
            propagated[] = advance_points(estimator, sigma, carried, position, group; point_hook)
            return propagated[].z
        end
        x_pred, P_pred, _ = unscented_predict(F, x_hat, P, process_noise(estimator.noise, dt), w)
        result = propagated[]
        propagation_hook === nothing || propagation_hook(result)
        counts = isempty(carried.states) ? result.counts : carried.counts
        feed = last(group)[2].feed
        x_hat, P, used = update_at_sample(estimator, x_pred, P_pred, input.measurements[update.series], update.sample, feed)
        push!(log, FilterUpdate(update.step, update.t, dt, count(used), length(used) - count(used), counts))
        head = fold_head(model, head, first(result.records))
        position = result.position
        carried = no_points(carried)
    end
    if !isempty(tail)
        sigma = isempty(carried.states) ? sigma_points(x_hat, P, w; name = "P", mean_name = "x_hat") : nothing
        result = advance_points(estimator, sigma, carried, position, tail; point_hook)
        propagation_hook === nothing || propagation_hook(result)
        counts = isempty(carried.states) ? result.counts : carried.counts
        carried = CarriedPoints(result.z, result.states, carried.dt + interval_length(position, tail), counts)
        head = fold_head(model, head, first(result.records))
        position = result.position
    end
    initial = isempty(segments) ? s.initial : nothing
    state, moves = if initial !== nothing
        initial, no_moves(eltype(x_hat))
    else
        controller_estimate(model, isempty(carried.states) ? x_hat : weighted_mean(carried.z, w.W_m))
    end
    controller = ControllerState(state, position, head)
    return controller, UnscentedState(x_hat, P, position, head, pending, log, carried, initial, [s.moves; moves])
end

"""
    call_diagnostics(before::UnscentedState, after::UnscentedState) -> NamedTuple

The diagnostics of the filter call from `before` to `after`, which the closed-loop script
writes to `filter_updates.csv`: `(; updates, moves)`, the call's `FilterUpdate` rows (the
rows of `after.log` beyond `before.log`, in order) and the `BoundCounts` of its controller
state (the last of `after.moves`). `ArgumentError` unless `after` is one call on from
`before`: its log begins with `before`'s and it has one more entry of moves. Filter plan
W34; D006.
"""
function call_diagnostics(before::UnscentedState, after::UnscentedState)
    n = length(before.log)
    length(after.log) >= n && after.log[1:n] == before.log || throw(
        ArgumentError("the filter state after the call has a log of $(length(after.log)) updates that does not extend the $n before it"),
    )
    length(after.moves) == length(before.moves) + 1 || throw(
        ArgumentError("the filter state after the call has $(length(after.moves)) controller-state moves, expected $(length(before.moves) + 1)"),
    )
    return (; updates = after.log[(n + 1):end], moves = last(after.moves))
end
