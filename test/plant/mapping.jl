# Tests PI27-PI29 and PI33 (mapping part) of docs/plans/mpc-interface-and-training-data.md,
# Sec. 4, and CL38, CL44 of docs/plans/mpc-closed-loop-harness.md (PR B): the plant-to-
# controller mapping of src/plant/mapping.jl (W16) against the verified derivation
# docs/derivations/plant-interface-part2.md (MAP-1 to MAP-6, properties 1-7, D2:168-186).
# References are written out in BigFloat from the stored values (mapping_helpers.jl);
# tolerances are B_K of decision 4 (b) (2026-12-21). The simulated states come from
# N = 100, N = 10 and N = 5 models of the fixture's base case. Every state below is a
# test input, not a design value. Nothing is written.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: with_number_type
using StableRNGs
using Test

@isdefined(plant_fixtures) || include("fixtures.jl")
@isdefined(test_overlaps) || include("mapping_helpers.jl")

if !@isdefined(MAPPING_STATES)
    const MAPPING_STATES = Dict{String, Any}()
end

"""
    random_bed(rng::Any, N::Integer; P::Tuple{Real, Real} = (1.0e4, 1.5e5), T::Tuple{Real, Real} = (290.0, 350.0)) -> BedState

A bed of `N` cells drawn from `rng`, inside Mocca's bounds: pressures in `P` (Pa), CO2
fractions in [0.01, 0.99] with y_N2 = 1 − y_CO2 (question 6 (a)), loadings in
[1e-3, 5000] mol m⁻³, gas temperatures in `T` (K), wall temperatures in [290, 330] K.
Drawn independently per cell, so the gas moles and heat capacities differ between the
fine cells of a coarse cell. Test inputs.
"""
function random_bed(rng::Any, N::Integer; P::Tuple{Real, Real} = (1.0e4, 1.5e5), T::Tuple{Real, Real} = (290.0, 350.0))
    draw = (range::Tuple{Real, Real}, n::Integer) -> range[1] .+ (range[2] - range[1]) .* rand(rng, n)
    y_CO2 = draw((0.01, 0.99), N)
    q = permutedims(hcat(draw((1.0e-3, 5000.0), N), draw((1.0e-3, 2000.0), N)))
    return BedState(draw(P, N), permutedims(hcat(y_CO2, 1 .- y_CO2)), q, draw(T, N), draw((290.0, 330.0), N))
end

"""
    simulated_state() -> NamedTuple

`(; state, model)`: an N = 100 model of the fixture's base case (`PLANT_NUMERICS` but the
cell count) and its state half a cycle from `initial_plant_state`: through
pressurisation to 7 s of adsorption under the nominal decision and feed (`advance_to`).
Built on the first call.
"""
function simulated_state()
    if !haskey(MAPPING_STATES, "n100")
        (; p) = haghpanah2013_fixtures()
        (; max_dt, first_dt, min_dt, nonlinear_tolerance) = PLANT_NUMERICS
        model = cycle_model(p; ncells = 100, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator = :fresh, bounds = plant_bounds(p))
        state, _, _ = advance_to(
            model, initial_plant_state(model), CyclePosition(1, :press, 0.0), CyclePosition(1, :ads, 7.0),
            nominal_decision(p), nominal_feed(p),
        )
        MAPPING_STATES["n100"] = (; state, model)
    end
    return MAPPING_STATES["n100"]
end

"""
    mapped_totals(fine::BedState, N_c::Integer, column::ColumnParameters, R::Real) -> NamedTuple

`restrict_state` of `fine` onto `N_c` cells, with the exact totals of the coarse state
(`coarse`), the fine cells' contributions to each coarse cell (`contributions`) and the
fine totals (`fine`), all in BigFloat (`exact_cell_totals`).
"""
function mapped_totals(fine::BedState, N_c::Integer, column::ColumnParameters, R::Real)
    mapped = restrict_state(PlantState(fine), N_c, column, R)
    fine_totals = exact_cell_totals(fine, column, R)
    return (;
        mapped, coarse = exact_cell_totals(mapped.bed, column, R), contributions = coarse_contributions(fine_totals, N_c),
        fine = fine_totals,
    )
end

"""
    lower_bound_cells!(bed::BedState, field::Symbol, row::Integer, value::Real, cells::AbstractVector{<:Integer}) -> BedState

`bed` with `field` (row `row` of a 2 × N field, and for `:y` row 3 − `row` set to one
minus it) set to `value` in `cells`. Mutates `bed`'s arrays.
"""
function lower_bound_cells!(bed::BedState, field::Symbol, row::Integer, value::Real, cells::AbstractVector{<:Integer})
    values = getfield(bed, field)
    for j in cells
        if values isa AbstractMatrix
            values[row, j] = value
            field === :y && (values[3 - row, j] = 1 - value)
        else
            values[j] = value
        end
    end
    return bed
end

"""
    plain_means(bed::BedState, column::ColumnParameters, R::Real, N_c::Integer) -> NamedTuple

The weighted means of the CO2 fraction, the CO2 loading and the temperature of each coarse
cell without the lower-bound form, as src/plant/mapping.jl evaluates them with that form
removed (the mutation of PI29): Σ_j w n_j y_j / Σ_j w n_j, Σ_j w q_j and
Σ_j (w C_j) T_j / Σ_j w C_j, in Float64, summed in fine-cell order from zero over the
overlapping cells, with w = O/N_f rounded once and C_j per unit volume as MAP-2 (the
code's expression).
"""
function plain_means(bed::BedState, column::ColumnParameters, R::Real, N_c::Integer)
    N_f = length(bed.P)
    O = test_overlaps(N_f, N_c)
    porosity, rho_s, C_ps, C_pg = column.ε, column.ρ_s, column.C_ps, column.C_pg
    n = [bed.P[j] / (R * bed.T[j]) for j in 1:N_f]
    C = [(1 - porosity) * (rho_s * C_ps + C_pg * (bed.q[1, j] + bed.q[2, j])) + porosity * C_pg * ((bed.y[1, j] + bed.y[2, j]) * n[j]) for j in 1:N_f]
    y, q, T = zeros(N_c), zeros(N_c), zeros(N_c)
    for c in 1:N_c
        num_y = den_y = mean_q = num_T = den_T = 0.0
        for j in 1:N_f
            O[c, j] > 0 || continue
            w = Float64(O[c, j] // N_f)
            num_y += w * (n[j] * bed.y[1, j])
            den_y += w * n[j]
            mean_q += w * bed.q[1, j]
            num_T += (w * C[j]) * bed.T[j]
            den_T += w * C[j]
        end
        y[c], q[c], T[c] = num_y / den_y, mean_q, num_T / den_T
    end
    return (; y, q, T)
end

@testset "PI27: integer overlaps 100 → 30, 10 → 3 and N → N [D2 MAP-4; geometry]" begin
    block_100_30 = [30 30 30 10 0 0 0 0 0 0; 0 0 0 20 30 30 20 0 0 0; 0 0 0 0 0 0 10 30 30 30]
    expected = zeros(Int, 30, 100)
    for k in 0:9
        expected[(3k + 1):(3k + 3), (10k + 1):(10k + 10)] = block_100_30
    end
    (; O, w) = restriction_weights(100, 30)
    @test O isa Matrix{Int} && O == expected
    @test all(==(100), sum(O; dims = 2)) && all(==(30), sum(O; dims = 1))
    @test w == O .// 100
    O_10_3 = restriction_weights(10, 3).O
    @test O_10_3 == [3 3 3 1 0 0 0 0 0 0; 0 0 0 2 3 3 2 0 0 0; 0 0 0 0 0 0 1 3 3 3]
    @test all(==(10), sum(O_10_3; dims = 2)) && all(==(3), sum(O_10_3; dims = 1))
    for N in (1, 5, 10, 30)
        weights = restriction_weights(N, N)
        @test weights.O == [c == j ? N : 0 for c in 1:N, j in 1:N]
        @test weights.w == [c == j ? 1 // 1 : 0 // 1 for c in 1:N, j in 1:N]
    end
    @test_throws ArgumentError restriction_weights(0, 3)
    @test_throws ArgumentError restriction_weights(10, 0)
end

@testset "PI28: the mapping 100 → 30 conserves the moles of each component and phase, the bed energy and the wall energy, per coarse cell and over the column [D2 MAP-1, MAP-3, MAP-5, properties 1, 2, 6; question 6 (a); decision 4 (b)]" begin
    (; state, model) = simulated_state()
    column, R = model.p.column, model.R_M
    N_f, N_c = 100, 30
    # B_K = (N_f + N_c + K) eps relative, K = mapping_ops(m) rounded operations on the
    # longest chain from the stored fine values to one coarse total (mapping_helpers.jl);
    # gas moles add max_j |s_j − 1| (D2:186; question 6 (a)). Decision 4 (b) relaxes
    # the plan's "N·eps relative".
    B = rounding_bound(N_f, N_c, mapping_ops(fine_per_coarse(N_f, N_c)))
    random_state = random_bed(StableRNG(2812), N_f)
    for (name, fine) in (("simulated N = 100 state, 7 s into adsorption", state.bed), ("random in-bounds N = 100 state", random_state))
        @testset "$name" begin
            totals = mapped_totals(fine, N_c, column, R)
            (; mapped, coarse, contributions) = totals
            fine_totals = totals.fine
            s = sum_deviation(fine)
            @info "PI28, $name: max_j |s_j - 1| = $(Float64(s)), bound B_K = $B"
            @test length(mapped.bed.P) == N_c && mapped.devices === nothing
            for (quantity, bound) in (("adsorbed", B), ("gas", B + s))
                for i in 1:2
                    @test all(c -> relative_gap(getfield(coarse, Symbol(quantity))[i, c], getfield(contributions, Symbol(quantity))[i, c]) <= bound, 1:N_c)
                    @test relative_gap(sum(getfield(coarse, Symbol(quantity))[i, :]), sum(getfield(fine_totals, Symbol(quantity))[i, :])) <= bound
                end
            end
            for quantity in (:bed, :wall)
                @test all(c -> relative_gap(getfield(coarse, quantity)[c], getfield(contributions, quantity)[c]) <= B, 1:N_c)
                @test relative_gap(sum(getfield(coarse, quantity)), sum(getfield(fine_totals, quantity))) <= B
            end
            worst = maximum(relative_gap(coarse.bed[c], contributions.bed[c]) for c in 1:N_c)
            @info "PI28, $name: largest relative bed-energy error per coarse cell $(Float64(worst)) against B_K = $B"
        end
    end
    @testset "precondition of mutation (b): a w-weighted mean of y/s misses the gas moles of a coarse cell of the random state by more than the bound" begin
        (; mapped, contributions) = mapped_totals(random_state, N_c, column, R)
        O = test_overlaps(N_f, N_c)
        dV_c = big(pi) * big(column.r_in)^2 * big(column.L) / N_c
        s_j = [big(random_state.y[1, j]) + big(random_state.y[2, j]) for j in 1:N_f]
        bound = B + sum_deviation(random_state)
        misses = map(1:N_c) do c
            y_mutant = sum(big(O[c, j]) / N_f * big(random_state.y[1, j]) / s_j[j] for j in 1:N_f)
            gas = big(column.ε) * dV_c * y_mutant * big(mapped.bed.P[c]) / (big(R) * big(mapped.bed.T[c]))
            relative_gap(gas, contributions.gas[1, c]) > bound
        end
        @test any(misses)
    end
end

@testset "PI29: the mapping's bounds: a uniform state, cells on the y, q and T lower bounds and the upper y bound, a cycle from a mapped state, a state near the pressure bound [D2:168-186; PB9]" begin
    (; model) = simulated_state()
    column, R = model.p.column, model.R_M
    N_f, N_c = 100, 30
    B = rounding_bound(N_f, N_c, mapping_ops(fine_per_coarse(N_f, N_c)))
    b = (; y = MOCCA_BOUNDS.y[1], q = MOCCA_BOUNDS.q[1], T = MOCCA_BOUNDS.T[1])
    @testset "a uniform state maps to itself within B_K (property 7, every coarse cell)" begin
        fine = uniform_bed(N_f; P = 1.2e5, y_CO2 = 0.15, q = (1500.0, 250.0), T = 310.0, T_w = 300.0)
        coarse = restrict_state(PlantState(fine), N_c, column, R).bed
        for name in fieldnames(BedState)
            values, reference = getfield(coarse, name), getfield(fine, name)
            @test all(k -> relative_gap(values[k], reference[1 + (k - 1) % size(reference, 1)]) <= B, eachindex(values))
        end
    end
    # Fine cells 1-7 cover coarse cells 1 (weights 0.3, 0.3, 0.3, 0.1) and 2 (0.2, 0.3, 0.3, 0.2).
    bound_cells = 1:7
    @testset "the CO2 fraction on its lower bound in fine cells 1-7: mapped and accepted" begin
        rng = StableRNG(2901)
        draws = 0
        fine = random_bed(rng, N_f)
        while draws < 200
            draws += 1
            fine = lower_bound_cells!(random_bed(rng, N_f), :y, 1, b.y, bound_cells)
            any(<(b.y), plain_means(fine, column, R, N_c).y[1:2]) && break
        end
        # Precondition: the mean without the lower-bound form falls below b_y, so the
        # mutation that removes the form is refused by the setter.
        @test any(<(b.y), plain_means(fine, column, R, N_c).y[1:2])
        @info "PI29 (y): precondition met at draw $draws"
        mapped = restrict_state(PlantState(fine), N_c, column, R)
        @test check_state(mapped) === mapped
        @test all(>=(b.y), mapped.bed.y[1, 1:2])
    end
    @testset "the CO2 loading on its lower bound in fine cells 1-7: mapped and accepted" begin
        fine = lower_bound_cells!(random_bed(StableRNG(2902), N_f), :q, 1, b.q, bound_cells)
        mapped = restrict_state(PlantState(fine), N_c, column, R)
        @test check_state(mapped) === mapped
        @test all(>=(b.q), mapped.bed.q[1, 1:2])
        # The plain mean of the 100 → 30 weights on b_q is fixed by the weights alone, so
        # no draw changes it: reported, not a precondition that a draw can meet.
        @info "PI29 (q): plain mean below b_q in coarse cell 1 or 2: $(any(<(b.q), plain_means(fine, column, R, N_c).q[1:2]))"
    end
    @testset "the temperature on its lower bound in fine cells 1-7: mapped and accepted" begin
        rng = StableRNG(2903)
        draws = 0
        fine = random_bed(rng, N_f)
        while draws < 200
            draws += 1
            fine = lower_bound_cells!(random_bed(rng, N_f), :T, 1, b.T, bound_cells)
            any(<(b.T), plain_means(fine, column, R, N_c).T[1:2]) && break
        end
        # Precondition, as for y.
        @test any(<(b.T), plain_means(fine, column, R, N_c).T[1:2])
        @info "PI29 (T): precondition met at draw $draws"
        mapped = restrict_state(PlantState(fine), N_c, column, R)
        @test check_state(mapped) === mapped
        @test all(>=(b.T), mapped.bed.T[1:2])
    end
    @testset "the pair (1 − b_y, b_y) on the upper y bound in fine cells 1-7: mapped and accepted" begin
        fine = random_bed(StableRNG(2904), N_f)
        for j in bound_cells
            fine.y[1, j], fine.y[2, j] = 1 - b.y, b.y
        end
        mapped = restrict_state(PlantState(fine), N_c, column, R)
        @test check_state(mapped) === mapped
        @test all(<=(1 - b.y), mapped.bed.y[1, 1:2]) && all(>=(b.y), mapped.bed.y[2, 1:2])
    end
    @testset "a cycle from a mapped state closes its CO2 and N2 balance within the C1 bound (10 → 5)" begin
        (; p, decision, feed, states) = plant_fixtures()
        (; max_dt, first_dt, min_dt, nonlinear_tolerance) = PLANT_NUMERICS
        coarse_model = cycle_model(p; ncells = 5, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator = :fresh, bounds = plant_bounds(p))
        start = restrict_state(coarse_model, last(states))
        stop, position, records = advance_to(coarse_model, start, CyclePosition(1, :press, 0.0), CyclePosition(2, :press, 0.0), decision, feed)
        @test position == CyclePosition(2, :press, 0.0)
        (; residual, bound) = plant_balance(coarse_model, records, start, stop)
        @test all(r -> abs(r) <= bound, residual)
    end
    @testset "a state near the pressure bound: the derived P_c is checked, not clamped, and the outcome reported" begin
        fine = random_bed(StableRNG(2905), 10; P = (1000.0, 1000.5), T = (250.0, 400.0))
        outcome = try
            mapped = restrict_state(PlantState(fine), 5, column, R)
            "accepted, smallest P_c = $(minimum(mapped.bed.P)) Pa"
        catch exception
            exception isa ArgumentError || rethrow()
            exception.msg
        end
        @info "PI29 (pressure near its bound of $(MOCCA_BOUNDS.P[1]) Pa): $outcome"
        @test startswith(outcome, "accepted") || occursin("P = ", outcome)
    end
end

@testset "CL44: bed_energy and wall_energy against MAP-2's C_j T_j and MAP-3 written out [D2 MAP-1 to MAP-3]" begin
    (; model) = simulated_state()
    column, R = model.p.column, model.R_M
    N = 10
    bed = random_bed(StableRNG(4401), N)
    dV = pi * column.r_in^2 * column.L / N
    V_f, V_s = fill(column.ε * dV, N), fill((1 - column.ε) * dV, N)
    # K_E = 14: MAP-1 in the code (solid 5, gas 5, the sum 1: 6) and MAP-2 here (c_i 3,
    # their sum 1, V_f C_pg × 2, solid 4, the sum 1, × T 1: 8); the wall's five-factor
    # product with the same A_w expression is shorter. Relative, first order.
    K_E = 14
    c = [bed.y[i, j] * bed.P[j] / (R * bed.T[j]) for i in 1:2, j in 1:N]
    C = [V_s[j] * (column.ρ_s * column.C_ps + column.C_pg * (bed.q[1, j] + bed.q[2, j])) + V_f[j] * column.C_pg * (c[1, j] + c[2, j]) for j in 1:N]
    A_w = pi * (column.r_out^2 - column.r_in^2)
    E_w = [A_w * (column.L / N) * column.ρ_w * column.C_pw * bed.T_w[j] for j in 1:N]
    E = bed_energy(bed, V_f, V_s, R, column)
    @test length(E) == N && all(j -> relative_gap(E[j], C[j] * bed.T[j]) <= K_E * eps(), 1:N)
    W = wall_energy(bed, column)
    @test length(W) == N && all(j -> relative_gap(W[j], E_w[j]) <= K_E * eps(), 1:N)
    # The model methods use its cell volumes, Mocca's gas constant and its column.
    plant = PlantState(bed)
    small = cycle_model(model.p; ncells = N, PLANT_NUMERICS.max_dt, PLANT_NUMERICS.first_dt, PLANT_NUMERICS.min_dt, PLANT_NUMERICS.nonlinear_tolerance, simulator = :fresh, bounds = plant_bounds(model.p))
    @test bed_energy(small, plant) == bed_energy(bed, small.V_f, small.V_s, small.R_M, small.p.column)
    @test wall_energy(small, plant) == wall_energy(bed, small.p.column)
end

@testset "CL38: the P_c diagnostic on two fine cells mapped to one, unequal temperatures [D2 properties 2, 5; question 2 (b)]" begin
    (; model) = simulated_state()
    column, R = model.p.column, model.R_M
    # The hot cell has the larger pressure, the cold cell the larger heat capacity (loadings).
    fine = BedState([1.0e5, 1.2e5], [0.15 0.12; 0.85 0.88], [4000.0 100.0; 800.0 50.0], [300.0, 400.0], [300.0, 310.0])
    mapped = restrict_state(PlantState(fine), 1, column, R)
    # Property 2 in BigFloat: T_c = Σ_j w C_j T_j / Σ_j w C_j, C_j per unit volume (MAP-2).
    big_ = (x::Real) -> big(x)
    n = [big_(fine.P[j]) / (big_(R) * big_(fine.T[j])) for j in 1:2]
    s = [big_(fine.y[1, j]) + big_(fine.y[2, j]) for j in 1:2]
    C = [(1 - big_(column.ε)) * (big_(column.ρ_s) * big_(column.C_ps) + big_(column.C_pg) * (big_(fine.q[1, j]) + big_(fine.q[2, j]))) + big_(column.ε) * big_(column.C_pg) * s[j] * n[j] for j in 1:2]
    w = [big(1) / 2, big(1) / 2]
    T_c = sum(w[j] * C[j] * big_(fine.T[j]) for j in 1:2) / sum(w[j] * C[j] for j in 1:2)
    # Property 5: P_c − Σ_j w P_j = Σ_j w P_j (s_j T_c / T_j − 1).
    gap = sum(w[j] * big_(fine.P[j]) * (s[j] * T_c / big_(fine.T[j]) - 1) for j in 1:2)
    @test gap < 0
    # (K_P + N_f) eps max_j P_j absolute; K_P = P_c's 3m + 27 (mapping_ops), the mean
    # pressure's m + 1, the difference 1, with m = 2: 37.
    K_P = 37
    @test abs(big(pressure_gap(fine, mapped.bed)) - abs(gap)) <= (K_P + 2) * eps() * maximum(fine.P)
    @test pressure_gap(fine, mapped.bed) > 0
end

@testset "PI33 (mapping): restriction_weights, bed_energy, wall_energy, restrict_state and pressure_gap are type-stable and return the input's number type [julia-code rules]" begin
    (; model) = simulated_state()
    fine64 = random_bed(StableRNG(3301), 10)
    @test (@inferred restriction_weights(10, 5)).O isa Matrix{Int}
    for T in (Float32, BigFloat)
        @testset "$T" begin
            column = with_number_type(T, model.p.column)
            R = T(model.R_M)
            bed = BedState{T}(fine64.P, fine64.y, fine64.q, fine64.T, fine64.T_w)
            dV = T(pi) * column.r_in^2 * column.L / 10
            V_f, V_s = fill(column.ε * dV, 10), fill((1 - column.ε) * dV, 10)
            @test eltype(@inferred bed_energy(bed, V_f, V_s, R, column)) === T
            @test eltype(@inferred wall_energy(bed, column)) === T
            mapped = @inferred restrict_state(PlantState(bed), 5, column, R)
            @test mapped isa PlantState{T}
            @test (@inferred pressure_gap(bed, mapped.bed)) isa T
        end
    end
end
