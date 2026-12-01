# Tests X1-X2 of docs/plans/haghpanah2013-reproduction-a2-tests.md: the extractors that turn
# model output into the quantities of the validation targets V2, V6 and V9, on synthetic
# data with closed-form answers and on the shared breakthrough fixture of
# test/haghpanah2013/fixtures.jl. The reference file is only read.
using CO2CaptureAdsorptionModels: CO2CaptureAdsorptionModels

@isdefined(haghpanah2013_fixtures) || include("fixtures.jl")

"""
    v6_grid_and_positions(entries::AbstractVector{<:ReferenceEntry}) -> Tuple{Int, Vector{Float64}}

The number of cells N and the sorted distinct positions Z of the V6 entries, parsed from
each entry's `conditions` ("...; WENO, N = 1000; Z = 0.05"). Throws an `ArgumentError`
for a V6 entry whose conditions do not parse or for V6 entries on different grids.
"""
function v6_grid_and_positions(entries::AbstractVector{<:ReferenceEntry})
    grids, positions = Int[], Float64[]
    for entry in filter(entry -> startswith(entry.id, "v6-"), entries)
        m = match(r"N = (\d+); Z = ([0-9.]+)$", entry.conditions)
        m === nothing && throw(ArgumentError("V6 entry $(repr(entry.id)): conditions do not give N and Z"))
        push!(grids, parse(Int, m[1]))
        push!(positions, parse(Float64, m[2]))
    end
    length(unique(grids)) == 1 || throw(ArgumentError("V6 entries on more than one grid: $(unique(grids))"))
    return only(unique(grids)), sort!(unique(positions))
end

@testset "X1: extractors on synthetic data [haghpanah2013, V2, V6, V9 definitions, SI Table 1]" begin
    # Linear interpolation of linear data: exact up to rounding.
    rtol = 1.0e-12

    @testset "(a) crossing times at a level, first and second crossings" begin
        t = [0.0, 0.7, 1.9, 3.2, 5.0]
        y = [0.1, 0.9, 0.3, 0.8, 0.2]
        level = 0.5
        # Each segment crosses the level once, rising and falling in turn.
        expected = [t[k] + (level - y[k]) * (t[k + 1] - t[k]) / (y[k + 1] - y[k]) for k in 1:4]
        τ = crossing_times(t, y, level)
        @test length(τ) == 4
        @test all(isapprox.(τ, expected; rtol))
        @test τ[1] ≈ expected[1] rtol = rtol
        @test τ[2] ≈ expected[2] rtol = rtol
        @test issorted(τ)
        @test isempty(crossing_times(t, y, 2.0))
    end

    @testset "(b) exit velocity ratio v/v_0 = F/(ε A c_N)/v_0" begin
        c = haghpanah2013_parameters().column
        c_N = 35.0          # mol m⁻³, synthetic
        v = 1.17            # m s⁻¹, synthetic interstitial velocity at the exit
        v_0 = 0.58          # m s⁻¹, synthetic reference velocity
        F = c.ε * π * c.r_in^2 * c_N * v
        @test exit_velocity_ratio(F, c_N, c, v_0) ≈ v / v_0 rtol = rtol
    end

    @testset "(c) step-end profile at the V6 positions, an error outside the cell centres" begin
        entries = load_reference(joinpath(ROOT, "test", "reference", "haghpanah2013.toml"))
        N, positions = v6_grid_and_positions(entries)
        @test !isempty(positions)
        a, b = 1.3, -0.7    # synthetic linear profile a + b Z
        Z_cells = cell_centres(N)
        @test length(Z_cells) == N
        @test all(isapprox.(Z_cells, [(k - 1 / 2) / N for k in 1:N]; rtol))
        profile = a .+ b .* Z_cells
        @testset "Z = $Z" for Z in positions
            @test profile_at(Z_cells, profile, Z) ≈ a + b * Z rtol = rtol
        end
        @test profile_at(Z_cells, profile, Z_cells[1]) ≈ profile[1] rtol = rtol
        @test profile_at(Z_cells, profile, Z_cells[end]) ≈ profile[end] rtol = rtol
        for Z in (0.0, prevfloat(Z_cells[1]), nextfloat(Z_cells[end]), 1.0)
            @test_throws ArgumentError profile_at(Z_cells, profile, Z)
        end
        # On the N = 10 fixture grid the outermost V6 position lies beyond the last centre (Q8).
        Z_10 = cell_centres(10)
        @test_throws ArgumentError profile_at(Z_10, a .+ b .* Z_10, maximum(positions))
    end

    @testset "(d) plateau: mean over the samples in a closed window" begin
        t = collect(0.0:0.5:10.0)
        a, b = 0.3, 0.02    # synthetic linear signal inside the window
        t_start, t_end = 2.0, 6.0
        # Samples outside the window carry a value far from the plateau.
        y = [t_start <= tk <= t_end ? a + b * tk : 100.0 for tk in t]
        # Evenly spaced samples, both ends included: their mean time is the window's midpoint.
        @test plateau(t, y, t_start, t_end) ≈ a + b * (t_start + t_end) / 2 rtol = rtol
    end
end

@testset "X2: exit y and T at the product device equal the bed's last cell [haghpanah2013, Eqs. (9), (11), SI Table 2]" begin
    (; bt_process, bt_result) = haghpanah2013_fixtures()
    rec = device_record(bt_result, bt_process, PRODUCT_DEVICE)
    @test length(rec.F) == length(bt_result.states)
    # Outflow throughout, so the upstream port is the inlet port at the bed's top end.
    @test all(rec.F .>= 0)
    # Device tolerance: port equations converge to 1e-3 × the nonlinear tolerance 1e-6,
    # absolute in mole fraction (hence rtol on the composition vector) and relative in T.
    rtol = 1.0e-9
    y_ok = [isapprox(rec.y_up[:, k], bt_result.states[k][BED][:y][:, end]; rtol) for k in eachindex(rec.F)]
    T_ok = [isapprox(rec.T_up[k], bt_result.states[k][BED][:Temperature][end]; rtol) for k in eachindex(rec.F)]
    @test all(y_ok)
    @test all(T_ok)
end
