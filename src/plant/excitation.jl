# Plant interface, W10: the excitation policy of the training runs (plan Sec. 2.11, B2;
# question 16 (a)): a cycle-to-cycle baseline rule on t_ads with perturbations of both
# decisions, Latin-hypercube in three amplitude classes, each held for a dwell of whole
# cycles; and the space-filling runs without feedback. Pure functions of an explicit
# random stream. Times in s, pressures in Pa, purities and shares in 1.

"""
    EXCITATION_CLASSES

The amplitude classes of the perturbations, in the order of the policy's shares:
`:small` and `:medium` (perturbations of the given amplitudes around the baseline) and
`:full` (decisions drawn over the full bounds).
"""
const EXCITATION_CLASSES = (:small, :medium, :full)

"""
    ExcitationPolicy{V <: Real}

The excitation of one run: `feedback` (`false` for a space-filling run, whose every block
is of class `:full` and which has no baseline rule); the baseline rule's gain
`K_baseline` (s per unit purity), half-width `band` (1) around the target purity
`Pu_target` (1), and the nominal intermediate pressure `P_I_nominal` (Pa); the `shares`
(1) of the blocks in each of `EXCITATION_CLASSES`; the amplitudes `amplitude_t_ads` (s)
and `amplitude_P_I` (Pa) of the `:small` and `:medium` classes; the range `dwell`
(cycles, `(min, max)`) of a block's length; and the decision `bounds`. No value is a cited one (plan Sec. 2.11).

    ExcitationPolicy(; feedback::Bool, K_baseline::Real, band::Real, Pu_target::Real, P_I_nominal::Real, shares::NTuple{3, Real}, amplitude_t_ads::NTuple{2, Real}, amplitude_P_I::NTuple{2, Real}, dwell::NTuple{2, Integer}, bounds::DecisionBounds) -> ExcitationPolicy

`ArgumentError` naming the key and value for: `K_baseline` not finite; `band` or an
amplitude negative or not finite; `Pu_target` outside (0, 1]; a share negative, or
shares whose sum differs from 1 by more than 4 eps (the rounding of a three-term sum); a
dwell range not `1 ≤ min ≤ max`; `P_I_nominal` outside [`P_I_min`, `P_I_max`].
"""
struct ExcitationPolicy{V <: Real}
    feedback::Bool
    K_baseline::V
    band::V
    Pu_target::V
    P_I_nominal::V
    shares::NTuple{3, V}
    amplitude_t_ads::NTuple{2, V}
    amplitude_P_I::NTuple{2, V}
    dwell::NTuple{2, Int}
    bounds::DecisionBounds{V}
end

function ExcitationPolicy(;
        feedback::Bool, K_baseline::Real, band::Real, Pu_target::Real, P_I_nominal::Real, shares::NTuple{3, Real},
        amplitude_t_ads::NTuple{2, Real}, amplitude_P_I::NTuple{2, Real}, dwell::NTuple{2, Integer},
        bounds::DecisionBounds,
    )
    isfinite(K_baseline) || throw(ArgumentError("K_baseline must be finite, got $(with_unit(K_baseline, "s per unit purity"))"))
    for (name, value, unit) in (
            (:band, band, ""), (:amplitude_t_ads_small, amplitude_t_ads[1], "s"),
            (:amplitude_t_ads_medium, amplitude_t_ads[2], "s"), (:amplitude_P_I_small, amplitude_P_I[1], "Pa"),
            (:amplitude_P_I_medium, amplitude_P_I[2], "Pa"),
        )
        isfinite(value) && value >= 0 ||
            throw(ArgumentError("$name must be non-negative and finite, got $(with_unit(value, unit))"))
    end
    0 < Pu_target <= 1 || throw(ArgumentError("Pu_target must lie in (0, 1], got $Pu_target (dimensionless)"))
    all(share -> isfinite(share) && share >= 0, shares) ||
        throw(ArgumentError("shares must be non-negative and finite, got $shares"))
    # Three shares that sum to 1 in exact arithmetic sum to it within the rounding of two additions.
    abs(sum(shares) - 1) <= 4 * eps(float(typeof(sum(shares)))) ||
        throw(ArgumentError("shares must sum to 1, got $shares with the sum $(sum(shares))"))
    1 <= dwell[1] <= dwell[2] ||
        throw(ArgumentError("dwell must satisfy 1 <= min <= max (cycles), got $dwell"))
    require_within(:P_I_nominal, P_I_nominal, "Pa", :P_I_min => bounds.P_I_min, :P_I_max => bounds.P_I_max)
    V = promote_type(
        typeof(K_baseline), typeof(band), typeof(Pu_target), typeof(P_I_nominal), typeof.(shares)...,
        typeof.(amplitude_t_ads)..., typeof.(amplitude_P_I)..., typeof(bounds.t_ads_min),
    )
    return ExcitationPolicy{V}(
        feedback, K_baseline, band, Pu_target, P_I_nominal, shares, amplitude_t_ads, amplitude_P_I, Int.(dwell),
        DecisionBounds{V}(bounds.t_ads_min, bounds.t_ads_max, bounds.P_I_min, bounds.P_I_max),
    )
end

"""
    limit(value::Real, lower::Real, upper::Real) -> Tuple{Real, Symbol}

`(value, :none)` inside [`lower`, `upper`], else the violated limit and `:lower` or
`:upper`: the limiting of a decision to its bounds, recorded (plan Sec. 2.11).
"""
function limit(value::Real, lower::Real, upper::Real)
    value < lower && return lower, :lower
    value > upper && return upper, :upper
    return value, :none
end

"""
    baseline_decision(policy::ExcitationPolicy, t_ads_previous::Real, Pu_previous::Real) -> NamedTuple

`(; decision, acted, limited)`: the baseline rule's decision for the next cycle from its
own previous `t_ads_previous` (s) and the last cycle's purity `Pu_previous` (1, from the
ledger, noise-free). Outside the band, `|Pu_target - Pu_previous| > band`, the rule acts:
t = t_ads_previous + K_baseline (Pu_target - Pu_previous); inside, t = t_ads_previous.
t is then limited to [`t_ads_min`, `t_ads_max`] (s), `limited` being `:none`, `:lower`
or `:upper`; `P_I` is `P_I_nominal` (Pa). Plan Sec. 2.11 (B2).
"""
function baseline_decision(policy::ExcitationPolicy, t_ads_previous::Real, Pu_previous::Real)
    deviation = policy.Pu_target - Pu_previous
    acted = abs(deviation) > policy.band
    t = acted ? t_ads_previous + policy.K_baseline * deviation : t_ads_previous
    t_ads, limited = limit(t, policy.bounds.t_ads_min, policy.bounds.t_ads_max)
    return (; decision = CycleDecision(t_ads, policy.P_I_nominal), acted, limited)
end

"""
    class_counts(m::Integer, shares::NTuple{3, Real}) -> NTuple{3, Int}

The number of blocks of each class among `m`, apportioned by largest remainder: each
class gets `floor(share m)` and the blocks left go one each to the largest remainders,
ties to the earlier class. Exact when every `share m` is a whole number.
"""
function class_counts(m::Integer, shares::NTuple{3, Real})
    counts = apportion(m, collect(shares))
    return (counts[1], counts[2], counts[3])
end

"""
    apportion(m::Integer, shares::AbstractVector{<:Real}) -> Vector{Int}

`m` items apportioned to `shares` (1) by largest remainder, ties to the earlier entry.
"""
function apportion(m::Integer, shares::AbstractVector{<:Real})
    m >= 0 || throw(ArgumentError("the number to apportion must be non-negative, got $m"))
    quotas = shares .* m
    counts = floor.(Int, quotas)
    left = m - sum(counts)
    order = sortperm(quotas .- counts; rev = true, alg = Base.Sort.DEFAULT_STABLE)
    for k in order[1:left]
        counts[k] += 1
    end
    return counts
end

"""
    space_filling_count(n_runs::Integer, share::Real) -> Int

The number of runs of a set of `n_runs` that are space-filling (no feedback), for the
`share` (1) of such runs, apportioned with the feedback runs by largest remainder
(`apportion`). Plan Sec. 2.11 (B2).
"""
function space_filling_count(n_runs::Integer, share::Real)
    0 <= share <= 1 || throw(ArgumentError("share must lie in [0, 1], got $share (dimensionless)"))
    return apportion(n_runs, [1 - share, share])[2]
end

"""
    ExcitationBlock{V <: Real}

A run of `length` consecutive cycles from cycle `first` under one perturbation: its
`class` (one of `EXCITATION_CLASSES`) and its Latin-hypercube points `lhs_t_ads`,
`lhs_P_I` in [0, 1) of the two decisions.
"""
struct ExcitationBlock{V <: Real}
    first::Int
    length::Int
    class::Symbol
    lhs_t_ads::V
    lhs_P_I::V
    function ExcitationBlock{V}(first::Integer, length::Integer, class::Symbol, lhs_t_ads::Real, lhs_P_I::Real) where {V <: Real}
        first >= 1 && length >= 1 || throw(ArgumentError("first and length must be at least 1, got $first and $length"))
        class in EXCITATION_CLASSES || throw(ArgumentError("class must be one of $EXCITATION_CLASSES, got $(repr(class))"))
        0 <= lhs_t_ads < 1 && 0 <= lhs_P_I < 1 ||
            throw(ArgumentError("lhs_t_ads and lhs_P_I must lie in [0, 1), got $lhs_t_ads and $lhs_P_I"))
        return new{V}(first, length, class, lhs_t_ads, lhs_P_I)
    end
end

function ExcitationBlock(first::Integer, length::Integer, class::Symbol, lhs_t_ads::Real, lhs_P_I::Real)
    return ExcitationBlock{promote_type(typeof(lhs_t_ads), typeof(lhs_P_I))}(first, length, class, lhs_t_ads, lhs_P_I)
end

"""
    ExcitationSchedule{V <: Real}

The perturbations of the `n` excited cycles of a run as consecutive `blocks`.

    ExcitationSchedule(blocks::AbstractVector{<:ExcitationBlock}, n::Integer) -> ExcitationSchedule

`ArgumentError` unless the blocks start at cycle 1 and follow each other without gap or
overlap up to cycle `n`.
"""
struct ExcitationSchedule{V <: Real}
    blocks::Vector{ExcitationBlock{V}}
    n::Int
    function ExcitationSchedule{V}(blocks::AbstractVector{<:ExcitationBlock}, n::Integer) where {V <: Real}
        next = 1
        for block in blocks
            block.first == next ||
                throw(ArgumentError("block at cycle $(block.first) does not follow the previous one, which ends before $next"))
            next += block.length
        end
        next == n + 1 || throw(ArgumentError("the blocks cover $(next - 1) cycles, not $n"))
        converted = [ExcitationBlock{V}(b.first, b.length, b.class, b.lhs_t_ads, b.lhs_P_I) for b in blocks]
        return new{V}(converted, n)
    end
end

function ExcitationSchedule(blocks::AbstractVector{<:ExcitationBlock}, n::Integer)
    V = isempty(blocks) ? Float64 : promote_type((typeof(b.lhs_t_ads) for b in blocks)...)
    return ExcitationSchedule{V}(blocks, n)
end

"""
    latin_hypercube(rng::StableRNG, n::Integer) -> Tuple{Vector{Float64}, Vector{Float64}}

`(lhs_1, lhs_2)`: `n` points of a Latin hypercube in [0, 1)², each coordinate hitting
each of the `n` strata [(i - 1)/n, i/n) once: lhs = (π(i) - 1 + L_i)/n with independent
random permutations π of the two coordinates. Draw order: π for lhs_1 and for lhs_2
(`sortperm(rand(rng, n))` each), then the `n` offsets L of lhs_1 and of lhs_2.
"""
function latin_hypercube(rng::StableRNG, n::Integer)
    order_1, order_2 = sortperm(rand(rng, n)), sortperm(rand(rng, n))
    L_1, L_2 = rand(rng, n), rand(rng, n)
    return (order_1 .- 1 .+ L_1) ./ n, (order_2 .- 1 .+ L_2) ./ n
end

"""
    excitation_schedule(rng::StableRNG, policy::ExcitationPolicy, n::Integer) -> ExcitationSchedule

The perturbation schedule of `n` cycles, a pure function of the stream `rng`, drawn in
this order: (1) the block lengths, `rand(rng, min:max)` of `policy.dwell` one after the
other until the `n` cycles are covered, the last cut to fit; (2) the classes of the `m`
blocks, the labels of `class_counts(m, policy.shares)` (every block `:full` without
feedback) put in the order `sortperm(rand(rng, m))`; (3) for each class in the order of
`EXCITATION_CLASSES` with blocks, a `latin_hypercube` of its blocks, given to them in
cycle order. Plan Sec. 2.11 (B2); question 16 (a).
"""
function excitation_schedule(rng::StableRNG, policy::ExcitationPolicy, n::Integer)
    n >= 1 || throw(ArgumentError("n must be at least 1 cycle, got $n"))
    lengths = Int[]
    while sum(lengths; init = 0) < n
        push!(lengths, min(rand(rng, policy.dwell[1]:policy.dwell[2]), n - sum(lengths; init = 0)))
    end
    m = length(lengths)
    counts = policy.feedback ? class_counts(m, policy.shares) : (0, 0, m)
    labels = reduce(vcat, [fill(class, count) for (class, count) in zip(EXCITATION_CLASSES, counts)])
    classes = labels[sortperm(rand(rng, m))]
    lhs_t_ads, lhs_P_I = zeros(m), zeros(m)
    for class in EXCITATION_CLASSES
        members = findall(==(class), classes)
        isempty(members) && continue
        lhs_t_ads[members], lhs_P_I[members] = latin_hypercube(rng, length(members))
    end
    firsts = cumsum([1; lengths[1:(end - 1)]])
    blocks = [ExcitationBlock(firsts[k], lengths[k], classes[k], lhs_t_ads[k], lhs_P_I[k]) for k in 1:m]
    return ExcitationSchedule{eltype(lhs_t_ads)}(blocks, n)
end

"""
    excited_decision(policy::ExcitationPolicy, schedule::ExcitationSchedule, k::Integer, baseline::CycleDecision) -> NamedTuple

The decision of excited cycle `k` (1 to `schedule.n`) from the `baseline` decision of
that cycle: `(; decision, class, block, dwell_position, delta_t_ads, delta_P_I, limited_t_ads,
limited_P_I)`, with the block's index and the cycle's position in it (from 1). For
`:small` and `:medium`, δ = a (2 lhs - 1) with the class's amplitude a (s, Pa) and the
block's point lhs is added to the baseline's t_ads and P_I, each then limited to the
bounds (`limited_*` as in `baseline_decision`). For `:full`, the decision is
t_ads = t_ads_min + lhs (t_ads_max - t_ads_min) and P_I = P_I_min + lhs (P_I_max -
P_I_min) itself, and δ its difference from the baseline. `ArgumentError` for `k` outside the schedule. Plan Sec. 2.11 (B2).
"""
function excited_decision(policy::ExcitationPolicy, schedule::ExcitationSchedule, k::Integer, baseline::CycleDecision)
    1 <= k <= schedule.n || throw(ArgumentError("cycle $k lies outside the schedule's $(schedule.n) cycles"))
    index = searchsortedlast([block.first for block in schedule.blocks], k)
    block = schedule.blocks[index]
    b = policy.bounds
    if block.class === :full
        t_ads = b.t_ads_min + block.lhs_t_ads * (b.t_ads_max - b.t_ads_min)
        P_I = b.P_I_min + block.lhs_P_I * (b.P_I_max - b.P_I_min)
        limited_t_ads = limited_P_I = :none
        delta_t_ads, delta_P_I = t_ads - baseline.t_ads, P_I - baseline.P_I
    else
        c = block.class === :small ? 1 : 2
        delta_t_ads = policy.amplitude_t_ads[c] * (2 * block.lhs_t_ads - 1)
        delta_P_I = policy.amplitude_P_I[c] * (2 * block.lhs_P_I - 1)
        t_ads, limited_t_ads = limit(baseline.t_ads + delta_t_ads, b.t_ads_min, b.t_ads_max)
        P_I, limited_P_I = limit(baseline.P_I + delta_P_I, b.P_I_min, b.P_I_max)
    end
    return (;
        decision = CycleDecision(t_ads, P_I), class = block.class, block = index, dwell_position = k - block.first + 1,
        delta_t_ads, delta_P_I, limited_t_ads, limited_P_I,
    )
end
