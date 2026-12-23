# Tests of W18 (docs/plans/mpc-interface-and-training-data.md, Secs. 2.10 and 4; the W18
# work list approved on 2026-12-21): the 6N independent state and its inverse, the
# filter's transforms, the move of a state into Mocca's bounds by Mocca's restart_state
# with its counts, and the first-error order of the default checks (PI33 extended,
# PI34 restated, PI42-PI48). PI35 and PI36 (propagate) are in test/plant/estimator.jl. On the
# N = 10 test model of test/plant/fixtures.jl; nothing is written.
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using StableRNGs: StableRNG

@isdefined(plant_fixtures) || include("fixtures.jl")

"""
    identical_entries(a::AbstractArray, b::AbstractArray) -> Bool

Whether the two arrays have the same size and identical elements (`===`, element by
element).
"""
identical_entries(a::AbstractArray, b::AbstractArray) = size(a) == size(b) && all(splat(===), zip(a, b))

"""
    argument_error_message(f::Any) -> Union{Nothing, String}

The message of the `ArgumentError` that calling `f()` throws, or `nothing` if it returns.
Any other exception is rethrown.
"""
function argument_error_message(f::Any)
    try
        f()
        return nothing
    catch caught
        return caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
    end
end

"""
    changed_bed(bed::BedState, changes::Pair...) -> BedState

A copy of `bed` with single entries replaced: each change is `(field, index...) => value`,
for example `(:y, 1, 4) => 0.5` for the CO2 mole fraction of cell 4, in the field's SI
unit.
"""
function changed_bed(bed::BedState, changes::Pair...)
    arrays = (; P = copy(bed.P), y = copy(bed.y), q = copy(bed.q), T = copy(bed.T), T_w = copy(bed.T_w))
    for ((field, index...), value) in changes
        arrays[field][index...] = value
    end
    return BedState(arrays...)
end

"""
    sides(counts::Pair{Symbol, Int}...) -> NamedTuple

The counts per bed variable, in the order `(P, y_CO2, y_N2, q_CO2, q_N2, T, T_w)`, zero
except for those given as `name => count`, for example `sides(:y_N2 => 2)`.
"""
function sides(counts::Pair{Symbol, Int}...)
    zero_counts = (P = 0, y_CO2 = 0, y_N2 = 0, q_CO2 = 0, q_N2 = 0, T = 0, T_w = 0)
    for (name, _) in counts
        haskey(zero_counts, name) || throw(ArgumentError("no bed variable $name"))
    end
    return merge(zero_counts, NamedTuple(counts))
end

"""
    add_sides(a::NamedTuple, b::NamedTuple) -> NamedTuple

The counts of `a` and `b` (both as `sides` returns them) added variable by variable.
"""
add_sides(a::NamedTuple, b::NamedTuple) = map(+, a, b)

"""
    interior_bed(p::Haghpanah2013Parameters) -> BedState

The uniform bed of test PI2 on the N = 10 test grid, inside every bound: `P_H`, mole
fractions (1/4, 3/4) (dyadic, so their sum is one exactly), loadings of 1 mol m⁻³ (an
arbitrary positive test input), `T_feed` and `T_a`.
"""
function interior_bed(p::Haghpanah2013Parameters)
    return uniform_bed(
        PLANT_NUMERICS.ncells; P = p.operating.P_H, y_CO2 = 0.25, q = (1.0, 1.0), T = p.column.T_feed, T_w = p.column.T_a,
    )
end

"""
    on_bounds_bed(p::Haghpanah2013Parameters) -> BedState

The bed `on_bounds` of test PI2 (test/plant/state.jl): `interior_bed` with P in cell 2,
q_CO2 in cell 3, q_N2 in cell 4, T in cell 5 and T_w in cell 6 on their lower bounds, the
mole fractions (b, 1 - b) in cell 7 and (1 - b, b) in cell 8, b = 1e-12. The bound
literals are those of the installed Mocca, which PI2 reads (`mocca_clamps`).
"""
function on_bounds_bed(p::Haghpanah2013Parameters)
    b = 1.0e-12
    return changed_bed(
        interior_bed(p),
        (:P, 2) => 1000.0, (:q, 1, 3) => 1.0e-10, (:q, 2, 4) => 1.0e-10, (:T, 5) => 200.0, (:T_w, 6) => 200.0,
        (:y, 1, 7) => b, (:y, 2, 7) => 1 - b, (:y, 1, 8) => 1 - b, (:y, 2, 8) => b,
    )
end

"""
    dyadic_bed(::Type{V}) where {V <: Real} -> BedState{V}

A bed of two cells in the number type `V` whose values are dyadic and all distinct, so
that every value is exact in Float32, Float64 and BigFloat and `1 - y_CO2` is exact.
"""
function dyadic_bed(::Type{V}) where {V <: Real}
    return BedState{V}(
        V[1024.0, 2048.0], V[0.25 0.375; 0.75 0.625], V[0.5 1.5; 2.5 3.5], V[300.5, 301.5], V[290.25, 291.75],
    )
end

@testset "PI33 (extended): the W18 maps are inferred and keep the input's number type [.claude/rules/julia-code.md]" begin
    @testset "$V" for V in (Float64, Float32, BigFloat)
        bed = dyadic_bed(V)
        x = @inferred independent_state(bed)
        @test eltype(x) === V
        @test (@inferred from_independent(x)) isa BedState{V}
        z = @inferred to_unconstrained(bed)
        @test eltype(z) === V
        @test (@inferred from_unconstrained(z)) isa BedState{V}
    end
end

@testset "PI42: the independent state's block order and its inverse on a hand-built bed [plan Sec. 2.10; W18 choice 4]" begin
    bed = dyadic_bed(Float64)
    # Written by hand from dyadic_bed: P, y_CO2, q_CO2, q_N2, T, T_w, each by cell.
    expected = [1024.0, 2048.0, 0.25, 0.375, 0.5, 1.5, 2.5, 3.5, 300.5, 301.5, 290.25, 291.75]
    x = independent_state(bed)
    @test identical_entries(x, expected)
    back = from_independent(x)
    @test identical_entries(back.P, bed.P)
    @test identical_entries(back.y[1, :], bed.y[1, :])
    @test identical_entries(back.q, bed.q)
    @test identical_entries(back.T, bed.T)
    @test identical_entries(back.T_w, bed.T_w)
    # y_N2 = 1 - y_CO2, exact for these dyadic fractions: 0.75 and 0.625 by hand.
    @test identical_entries(back.y[2, :], [0.75, 0.625])
end

@testset "PI43: closed-form values of the transforms [log, logit and identity; plan Sec. 2.10]" begin
    # P = 1 Pa, q = 1 mol m⁻³, T = 300 K, y_CO2 = 1/2 in cell 1 and 1/4 in cell 2.
    bed = BedState([1.0, 1.0], [0.5 0.25; 0.5 0.75], [1.0 1.0; 1.0 1.0], [300.0, 300.0], [300.0, 300.0])
    z = to_unconstrained(bed)
    @test length(z) == 12
    @test z[1] === 0.0 && z[2] === 0.0
    @test z[5:8] == zeros(4)
    @test z[9:12] == fill(300.0, 4)
    # Platform fact, Base only: logit(1/2) = log(1/2) - log1p(-1/2) is then exactly zero.
    @test log(0.5) == log1p(-0.5)
    @test z[3] == 0
    # Within 2 eps: 1 ulp of log(1/4), 1 ulp of log1p(-1/4), half an ulp of the difference
    # and half an ulp of the expected value's rounding, 5.0e-16 in all; both values lie in
    # [1, 2) in magnitude, where the grid step is eps (W18 test list, PI43).
    expected = Float64(-log(big(3)))
    @test abs(z[4] - expected) <= 2 * eps(1.0)
end

@testset "PI44: the transforms' round trip on random interior beds, within first-order round-off [identity of the inverse]" begin
    rng = StableRNG(18)
    N = 30
    logit = (y::Real) -> log(y) - log1p(-y)
    draw_log = (lo::Real, hi::Real) -> exp(log(lo) + rand(rng) * (log(hi) - log(lo)))
    draw_logit = (lo::Real, hi::Real) -> 1 / (1 + exp(-(logit(lo) + rand(rng) * (logit(hi) - logit(lo)))))
    draw_uniform = (lo::Real, hi::Real) -> lo + rand(rng) * (hi - lo)
    ratio = Dict(name => 0.0 for name in (:P, :y_CO2, :q))
    same_T = Bool[]
    y_N2_filled = Bool[]
    for _ in 1:20
        P = [draw_log(1.0e3, 1.0e6) for _ in 1:N]
        y_CO2 = [draw_logit(1.0e-10, 1 - 1.0e-6) for _ in 1:N]
        q = [draw_log(1.0e-8, 1.0e4) for _ in 1:2, _ in 1:N]
        T = [draw_uniform(250.0, 400.0) for _ in 1:N]
        T_w = [draw_uniform(250.0, 400.0) for _ in 1:N]
        bed = BedState(P, vcat(y_CO2', (1 .- y_CO2)'), q, T, T_w)
        back = from_unconstrained(to_unconstrained(bed))
        # P and q: the error of log x is at most |log x| eps, exp turns it into a relative
        # error and adds 1 ulp; 1 eps more as margin (W18 test list, PI44).
        for (x, r) in ((P, back.P), (q, back.q))
            name = x === P ? :P : :q
            ratio[name] = max(ratio[name], maximum(@. abs(r - x) / x / ((abs(log(x)) + 2) * eps(1.0))))
        end
        # y_CO2: z's error is at most 1.5 eps S, S = |log y| + |log1p(-y)|, scaled by
        # (1 - y) <= 1 on the way back, plus about 2 eps from the logistic.
        S = @. abs(log(y_CO2)) + abs(log1p(-y_CO2))
        ratio[:y_CO2] = max(ratio[:y_CO2], maximum(@. abs(back.y[1, :] - y_CO2) / y_CO2 / ((1.5 * S + 2) * eps(1.0))))
        push!(same_T, identical_entries(back.T, T) && identical_entries(back.T_w, T_w))
        push!(y_N2_filled, identical_entries(back.y[2, :], 1 .- back.y[1, :]))
    end
    @test all(same_T)
    @test all(y_N2_filled)
    @test ratio[:P] <= 1
    @test ratio[:q] <= 1
    @test ratio[:y_CO2] <= 1
end

@testset "PI45: the transforms refuse values outside their domain, naming quantity, value, unit and cell [domain of log and logit; julia-code rules]" begin
    (; p) = haghpanah2013_fixtures()
    inside = interior_bed(p)
    # (quantity as named, unit as printed, cell, changes); the first change is the value.
    invalid = [
        ("P", " Pa", 3, ((:P, 3) => 0.0,)),
        ("P", " Pa", 3, ((:P, 3) => -1.0,)),
        [("y_CO2", "", 4, ((:y, 1, 4) => y, (:y, 2, 4) => 1 - y)) for y in (0.0, 1.0, -0.1, 1.1)]...,
        ("q_CO2", " mol m⁻³", 5, ((:q, 1, 5) => 0.0,)),
        ("q_N2", " mol m⁻³", 6, ((:q, 2, 6) => -1.0,)),
        [
            (name, unit, 7, ((index..., 7) => value,))
                for (name, unit, index) in (
                    ("P", " Pa", (:P,)), ("y_CO2", "", (:y, 1)), ("q_CO2", " mol m⁻³", (:q, 1)),
                    ("q_N2", " mol m⁻³", (:q, 2)), ("T", " K", (:T,)), ("T_w", " K", (:T_w,)),
                ) for value in (NaN, Inf)
        ]...,
    ]
    @testset "to_unconstrained refuses $name = $(last(first(changes)))$unit in cell $cell" for (name, unit, cell, changes) in invalid
        value = last(first(changes))
        message = something(argument_error_message(() -> to_unconstrained(changed_bed(inside, changes...))), "")
        @test occursin("$name = $(value)$unit", message)
        @test occursin("cell $cell", message)
    end
    @testset "to_unconstrained accepts the smallest positive $name" for (name, changes) in (
            ("P", ((:P, 2) => nextfloat(0.0),)), ("q_CO2", ((:q, 1, 2) => nextfloat(0.0),)),
            ("q_N2", ((:q, 2, 2) => nextfloat(0.0),)), ("y_CO2 below 1", ((:y, 1, 2) => prevfloat(1.0), (:y, 2, 2) => 1 - prevfloat(1.0))),
        )
        @test argument_error_message(() -> to_unconstrained(changed_bed(inside, changes...))) === nothing
    end

    z = to_unconstrained(inside)
    N = PLANT_NUMERICS.ncells
    blocks = (("log P", ""), ("logit y_CO2", ""), ("log q_CO2", ""), ("log q_N2", ""), ("T", " K"), ("T_w", " K"))
    @testset "from_unconstrained refuses $quantity = $value$unit in cell 4" for (k, (quantity, unit)) in enumerate(blocks), value in (NaN, Inf, -Inf)
        bad = copy(z)
        bad[(k - 1) * N + 4] = value
        message = something(argument_error_message(() -> from_unconstrained(bad)), "")
        @test occursin("$quantity = $(value)$unit", message)
        @test occursin("cell 4", message)
    end
    @testset "$name refuses a vector of 13 entries" for (name, f) in (("from_unconstrained", from_unconstrained), ("from_independent", from_independent))
        message = something(argument_error_message(() -> f(ones(13))), "")
        @test occursin("13", message)
    end
end

@testset "PI46: move_into_bounds moves each value outside Mocca's bounds to its bound and counts it; the other refusals stay [Mocca restart_state; Jutul setup_state; D006]" begin
    (; p) = haghpanah2013_fixtures()
    model = plant_model()
    inside = interior_bed(p)
    b = 1.0e-12
    @testset "(a) one value outside each bound side, each in its own cell" begin
        y_high = 1 - 1.0e-14
        outside = changed_bed(
            inside,
            (:P, 1) => prevfloat(1000.0),
            (:y, 1, 2) => 1.0e-14, (:y, 2, 2) => y_high,
            (:y, 1, 3) => y_high, (:y, 2, 3) => 1 - y_high,
            (:y, 1, 4) => 1 - b, (:y, 2, 4) => 1 - (1 - b),
            (:q, 1, 5) => 1.0e-11, (:q, 2, 6) => 1.0e-11,
            (:T, 7) => 199.0, (:T_w, 8) => 199.0,
        )
        state = PlantState(outside)
        kept = deepcopy(state)
        # Preconditions: the default checks refuse the input (PI2's path).
        @test argument_error_message(() -> check_state(state)) !== nothing
        @test argument_error_message(() -> set_state(model, state)) !== nothing

        moved, counts = move_into_bounds(model, state)
        # Each listed value on its bound literal, componentwise; y not renormalised, so
        # cell 4 reads (1 - b, b). All other values are the input's.
        expected = changed_bed(
            outside,
            (:P, 1) => 1000.0,
            (:y, 1, 2) => b, (:y, 2, 2) => 1 - b,
            (:y, 1, 3) => 1 - b, (:y, 2, 3) => b,
            (:y, 2, 4) => b,
            (:q, 1, 5) => 1.0e-10, (:q, 2, 6) => 1.0e-10,
            (:T, 7) => 200.0, (:T_w, 8) => 200.0,
        )
        @test moved.devices === nothing
        @test bitwise_equal(moved.bed, expected)
        @test bitwise_equal(state, kept)
        # Counts by hand: y_N2 lower in cells 3 and 4, upper in cell 2.
        @test counts.lower == sides(:P => 1, :y_CO2 => 1, :y_N2 => 2, :q_CO2 => 1, :q_N2 => 1, :T => 1, :T_w => 1)
        @test counts.upper == sides(:y_CO2 => 1, :y_N2 => 1)
        # Largest distance per variable, relative to the bound it moved to (absolute in K
        # for T and T_w; W18 choice 3), written from the inputs above.
        @test counts.distance == (
            P = (1000.0 - prevfloat(1000.0)) / 1000.0,
            y_CO2 = max((b - 1.0e-14) / b, (y_high - (1 - b)) / (1 - b)),
            y_N2 = max((y_high - (1 - b)) / (1 - b), (b - (1 - y_high)) / b, (b - (1 - (1 - b))) / b),
            q_CO2 = (1.0e-10 - 1.0e-11) / 1.0e-10, q_N2 = (1.0e-10 - 1.0e-11) / 1.0e-10,
            T = 1.0, T_w = 1.0,
        )
        # The default setter accepts the result, and Mocca holds it bitwise.
        mocca = set_state(model, moved)
        @test identical_entries(mocca[BED][:Pressure], expected.P)
        @test identical_entries(mocca[BED][:y], expected.y)
        @test identical_entries(mocca[BED][:AdsorbedConcentration], expected.q)
        @test identical_entries(mocca[BED][:Temperature], expected.T)
        @test identical_entries(mocca[BED][:WallTemperature], expected.T_w)
    end

    @testset "(b) refusals that stay" begin
        fields = (
            ("P", " Pa", (:P,)), ("y_CO2", "", (:y, 1)), ("y_N2", "", (:y, 2)), ("q_CO2", " mol m⁻³", (:q, 1)),
            ("q_N2", " mol m⁻³", (:q, 2)), ("T", " K", (:T,)), ("T_w", " K", (:T_w,)),
        )
        @testset "$name = $value$unit in cell 5" for (name, unit, index) in fields, value in (NaN, Inf, -Inf)
            state = PlantState(changed_bed(inside, (index..., 5) => value))
            message = something(argument_error_message(() -> move_into_bounds(model, state)), "")
            @test occursin("$name = $(value)$unit", message)
            @test occursin("cell 5", message)
        end
        @testset "mole fractions summing to 1 + 1e-6 in cell 6" begin
            state = PlantState(changed_bed(inside, (:y, 2, 6) => 0.75 + 1.0e-6))
            message = something(argument_error_message(() -> move_into_bounds(model, state)), "")
            @test occursin("y_CO2 + y_N2 = $(0.25 + (0.75 + 1.0e-6))", message)
            @test occursin("cell 6", message)
        end
        @testset "a bed of 9 cells" begin
            short = uniform_bed(9; P = p.operating.P_H, y_CO2 = 0.25, q = (1.0, 1.0), T = p.column.T_feed, T_w = p.column.T_a)
            message = something(argument_error_message(() -> move_into_bounds(model, PlantState(short))), "")
            @test occursin("9 cells", message)
            @test occursin("$(PLANT_NUMERICS.ncells)", message)
        end
        @testset "a Float32 state" begin
            narrow = BedState{Float32}(inside.P, inside.y, inside.q, inside.T, inside.T_w)
            message = something(argument_error_message(() -> move_into_bounds(model, PlantState(narrow))), "")
            @test occursin("Float32", message)
        end
        @testset "a state with devices" begin
            # Ports inside every bound and zero flow: only the devices' presence is refused.
            port = DeviceState(p.operating.P_H, p.column.T_feed, (0.25, 0.75), p.operating.P_H, p.column.T_feed, (0.25, 0.75), 0.0)
            message = something(argument_error_message(() -> move_into_bounds(model, PlantState(inside, (port, port, port)))), "")
            @test occursin("devices", message)
        end
    end
end

@testset "PI47: the default checks report the first violation in field and cell order, bounds before later non-finite values [check_state docstring; PI2]" begin
    (; p) = haghpanah2013_fixtures()
    model = plant_model()
    inside = interior_bed(p)
    cases = (
        ("P = 999.0 Pa in cell 1", changed_bed(inside, (:P, 1) => 999.0, (:P, 2) => NaN)),
        ("y_CO2 = 1.0e-13 in cell 1", changed_bed(inside, (:y, 1, 1) => 1.0e-13, (:y, 2, 1) => 1 - 1.0e-13, (:q, 1, 3) => NaN)),
    )
    @testset "$first_error" for (first_error, bed) in cases
        @testset "$name" for (name, check) in (
                ("check_state", () -> check_state(bed)), ("check_state of the plant state", () -> check_state(PlantState(bed))),
                ("set_state", () -> set_state(model, PlantState(bed))),
            )
            message = something(argument_error_message(check), "")
            @test occursin(first_error, message)
            @test occursin("outside Mocca's bounds", message)
        end
    end
end

@testset "PI48: merge_counts sums the counts and takes the largest distance, in any order [W18 choice 3]" begin
    a = BoundCounts(sides(:P => 1, :y_N2 => 2), sides(:y_CO2 => 1), (P = 0.5, y_CO2 = 0.25, y_N2 = 0.125, q_CO2 = 0.0, q_N2 = 0.0, T = 2.0, T_w = 0.0))
    b = BoundCounts(sides(:P => 3, :T => 1), sides(:y_N2 => 1), (P = 0.25, y_CO2 = 0.75, y_N2 = 0.0, q_CO2 = 0.5, q_N2 = 0.0, T = 1.0, T_w = 4.0))
    c = BoundCounts(sides(:q_N2 => 4, :T_w => 1), sides(:y_CO2 => 2, :y_N2 => 1), (P = 0.125, y_CO2 = 0.5, y_N2 = 0.25, q_CO2 = 0.0, q_N2 = 1.0, T = 0.5, T_w = 2.0))
    # By hand: the sums of the counts and the largest distance of each variable.
    expected = BoundCounts(
        sides(:P => 4, :y_N2 => 2, :T => 1, :q_N2 => 4, :T_w => 1), sides(:y_CO2 => 3, :y_N2 => 2),
        (P = 0.5, y_CO2 = 0.75, y_N2 = 0.25, q_CO2 = 0.5, q_N2 = 1.0, T = 2.0, T_w = 4.0),
    )
    orders = ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a))
    @testset "order $k" for (k, (x, y, w)) in enumerate(orders)
        @test merge_counts(merge_counts(x, y), w) == expected
        @test merge_counts(x, merge_counts(y, w)) == expected
    end
end

@testset "PI34 (restated): transformed points mapped back are moved into Mocca's bounds, counted by hand, and accepted by the setter [plan Sec. 2.10, question 24 (ii); filter plan UF7; plant-interface derivation part 2]" begin
    (; p) = haghpanah2013_fixtures()
    model = plant_model()
    N = PLANT_NUMERICS.ncells
    b = 1.0e-12
    delta = 1.0e-3
    logit = (y::Real) -> log(y) - log1p(-y)
    logistic = (z::Real) -> 1 / (1 + exp(-z))
    # Index in z of a block's cell, blocks in the order P, y_CO2, q_CO2, q_N2, T, T_w.
    at = (block::Integer, cell::Integer) -> (block - 1) * N + cell
    # The perturbed coordinates: (block, transformed bound value, the counts of an
    # outward point by hand as (lower, upper), the sign that points outward).
    perturbations = (
        ("P", 1, log(1000.0), (sides(:P => 1), sides()), -1),
        ("y_CO2 at b", 2, logit(b), (sides(:y_CO2 => 1), sides(:y_N2 => 1)), -1),
        ("y_CO2 at 1 - b", 2, logit(1 - b), (sides(:y_N2 => 1), sides(:y_CO2 => 1)), 1),
        ("q_CO2", 3, log(1.0e-10), (sides(:q_CO2 => 1), sides()), -1),
        ("q_N2", 4, log(1.0e-10), (sides(:q_N2 => 1), sides()), -1),
        ("T", 5, 200.0, (sides(:T => 1), sides()), -1),
        ("T_w", 6, 200.0, (sides(:T_w => 1), sides()), -1),
    )

    @testset "(a) around an interior bed: $name $(sign > 0 ? "+" : "-") delta" for (name, block, value, outward, toward) in perturbations, sign in (-1, 1)
        cell = 4
        z = to_unconstrained(interior_bed(p))
        z[at(block, cell)] = value + sign * delta
        moved, counts = move_into_bounds(model, PlantState(from_unconstrained(z)))
        lower, upper = sign == toward ? outward : (sides(), sides())
        @test counts.lower == lower
        @test counts.upper == upper
        @test argument_error_message(() -> set_state(model, moved)) === nothing
    end

    on_bounds = on_bounds_bed(p)
    z_on = to_unconstrained(on_bounds)
    # Counts of (b) by cell, by hand: the round trip lands below the bound of P (cell 2),
    # q (cells 3, 4) and y_CO2 = b (cell 7); preconditions below.
    on_bound_cells = Dict(2 => sides(:P => 1), 3 => sides(:q_CO2 => 1), 4 => sides(:q_N2 => 1), 7 => sides(:y_CO2 => 1))
    base_lower = reduce(add_sides, values(on_bound_cells))

    @testset "(b) the on-bound bed's own round trip" begin
        # Platform facts, Base only: the closed forms of the round trip.
        @test exp(log(1000.0)) < 1000.0
        @test exp(log(1.0e-10)) < 1.0e-10
        @test logistic(log(b) - log1p(-b)) < b
        @test 1 - logistic(log(b) - log1p(-b)) == 1 - b
        y_top = logistic(log(1 - b) - log1p(-(1 - b)))
        @test y_top < 1 - b
        @test 1 - y_top > b

        moved, counts = move_into_bounds(model, PlantState(from_unconstrained(z_on)))
        @test counts.lower == base_lower
        @test counts.upper == sides()
        bed = moved.bed
        @test bed.P[2] === 1000.0
        @test bed.q[1, 3] === 1.0e-10
        @test bed.q[2, 4] === 1.0e-10
        @test bed.y[1, 7] === b
        @test bed.T[5] === 200.0
        @test bed.T_w[6] === 200.0
        # Cell 8: y_CO2 within PI44's bound of 1 - b and inside it; y_N2 is 1 - y_CO2.
        S = abs(log(1 - b)) + abs(log1p(-(1 - b)))
        @test bed.y[1, 8] <= 1 - b
        @test abs(bed.y[1, 8] - (1 - b)) / (1 - b) <= (1.5 * S + 2) * eps(1.0)
        @test bed.y[2, 8] === 1 - bed.y[1, 8]
        @test b < bed.y[2, 8] < 1.0002 * b
        @test argument_error_message(() -> set_state(model, moved)) === nothing
    end

    # (c): the same perturbations on the on-bound coordinates of the on-bound bed.
    cells = Dict("P" => 2, "q_CO2" => 3, "q_N2" => 4, "T" => 5, "T_w" => 6, "y_CO2 at b" => 7, "y_CO2 at 1 - b" => 8)
    @testset "(c) around the on-bound bed: $name $(sign > 0 ? "+" : "-") delta" for (name, block, value, outward, toward) in perturbations, sign in (-1, 1)
        cell = cells[name]
        z = copy(z_on)
        z[at(block, cell)] = value + sign * delta
        moved, counts = move_into_bounds(model, PlantState(from_unconstrained(z)))
        # (b)'s counts with this cell's own entries replaced by the point's.
        others = reduce(add_sides, (v for (k, v) in on_bound_cells if k != cell); init = sides())
        lower, upper = sign == toward ? outward : (sides(), sides())
        @test counts.lower == add_sides(others, lower)
        @test counts.upper == upper
        @test argument_error_message(() -> set_state(model, moved)) === nothing
    end
end
