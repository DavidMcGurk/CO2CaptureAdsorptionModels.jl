# Test PI25 of docs/plans/mpc-interface-and-training-data.md, Sec. 4, as made concrete on
# 2026-12-11 (question 12 (a)): the noise-free measurements of Sec. 2.7 on synthetic
# plant states, without a simulation. Every state, position and feed below is a test
# input; positions, profiles and fractions are dyadic so that the closed forms are exact.
# Also CL37 of docs/plans/mpc-closed-loop-harness.md (PR B): `cell_containing` at z = L
# (derivation part 2, question 7 (a)). Nothing is written.
using CO2CaptureAdsorptionModels
using StableRNGs
using Test

"""
    measurement_device(P::Real, y_CO2::Real, F::Real) -> DeviceState

A device state with both ports at the pressure `P` (Pa), 300 K and the mole fractions
`(y_CO2, 1 - y_CO2)`, and the molar flow `F` (mol s⁻¹).
"""
function measurement_device(P::Real, y_CO2::Real, F::Real)
    return DeviceState(P, 300.0, (y_CO2, 1 - y_CO2), P, 300.0, (y_CO2, 1 - y_CO2), F)
end

"""
    measurement_bed(N::Integer, L::Real; T::Function, T_w::Function) -> BedState

A bed of `N` cells on a column of length `L` (m) whose gas and wall temperatures (K) at
the cell centre `z` (m) are `T(z)` and `T_w(z)`; cell `j` has the pressure
`1e5 - 1e3 j` (Pa), the CO2 fraction `j / 16` and fixed loadings (mol m⁻³).
"""
function measurement_bed(N::Integer, L::Real; T::Function, T_w::Function)
    z = [(j - 1 / 2) * L / N for j in 1:N]
    y = [j / 16 for j in 1:N]
    return BedState(
        [1.0e5 - 1.0e3 * j for j in 1:N], permutedims(hcat(y, 1 .- y)), repeat([1500.0, 250.0], 1, N), T.(z), T_w.(z),
    )
end

@testset "PI25: noise-free measurements [plan Sec. 2.7; question 12 (a)]" begin
    N, L = 8, 2.0
    T_linear = (z::Real) -> 300.0 + 16.0 * z
    T_w_linear = (z::Real) -> 290.0 - 8.0 * z
    bed = measurement_bed(N, L; T = T_linear, T_w = T_w_linear)
    devices = (
        measurement_device(1.1e5, 0.15, 0.5), measurement_device(9.0e4, 0.03125, 0.25),
        measurement_device(1.0e4, 0.75, 0.125),
    )
    with_devices, without_devices = PlantState(bed, devices), PlantState(bed)
    T_positions = [0.125, 0.5, 1.0, 1.3125, 1.875]
    set = MeasurementSet(; L, T_positions, P_positions = [0.0, L], wall = true, sampling_interval = 1.0)
    feed = FeedInput(0.125, 1.0)
    names = signal_names(set)
    index = (name::String) -> findfirst(==(name), names)
    value = (m::Measurement, name::String) -> m.values[index(name)]
    available = (m::Measurement, name::String) -> m.available[index(name)]

    @testset "signals in the documented order" begin
        @test names == [
            "y_out_L", "y_out_0", "F_out_L", "F_out_0", "y_feed", "F_feed", "P@0.0", "P@2.0",
            "T@0.125", "T@0.5", "T@1.0", "T@1.3125", "T@1.875",
            "T_w@0.125", "T_w@0.5", "T_w@1.0", "T_w@1.3125", "T_w@1.875",
        ]
    end

    @testset "temperatures at five positions on a linear profile: linear interpolation, exact" begin
        m = measure(set, with_devices, :ads, feed)
        @test [value(m, "T@$z") for z in T_positions] == T_linear.(T_positions)
        @test [value(m, "T_w@$z") for z in T_positions] == T_w_linear.(T_positions)
        @test all(z -> available(m, "T@$z") && available(m, "T_w@$z"), T_positions)
    end

    @testset "values at cell centres are the cell values, exactly" begin
        N_c, L_c = 10, 0.7
        bed_c = measurement_bed(N_c, L_c; T = (z::Real) -> 300.0 + z^2, T_w = (z::Real) -> 280.0 + z^3)
        centres = [(j - 1 / 2) * L_c / N_c for j in (1, 4, 7, 10)]
        set_c = MeasurementSet(; L = L_c, T_positions = centres, P_positions = centres, wall = true, sampling_interval = 1.0)
        m = measure(set_c, PlantState(bed_c), :press, feed)
        cells = [1, 4, 7, 10]
        @test m.values[(6 + 4 + 1):(6 + 4 + 4)] == bed_c.T[cells]
        @test m.values[(6 + 8 + 1):(6 + 8 + 4)] == bed_c.T_w[cells]
        @test m.values[(6 + 1):(6 + 4)] == bed_c.P[cells]
    end

    @testset "pressure at both ends, always available" begin
        for step in CYCLE_STEPS, state in (with_devices, without_devices)
            m = measure(set, state, step, feed)
            @test value(m, "P@0.0") == bed.P[1]
            @test value(m, "P@2.0") == bed.P[N]
            @test available(m, "P@0.0") && available(m, "P@2.0")
        end
    end

    @testset "availability by step with device primaries" begin
        open_product = Dict(:press => false, :ads => true, :bd => true, :evac => false)
        open_extract = Dict(:press => false, :ads => false, :bd => false, :evac => true)
        feed_step = Dict(:press => true, :ads => true, :bd => false, :evac => false)
        for step in CYCLE_STEPS
            m = measure(set, with_devices, step, feed)
            @test available(m, "y_out_L") == open_product[step]
            @test available(m, "F_out_L") == open_product[step]
            @test available(m, "y_out_0") == open_extract[step]
            @test available(m, "F_out_0") == open_extract[step]
            @test available(m, "y_feed") == feed_step[step]
            @test available(m, "F_feed") == feed_step[step]
            for name in ("y_out_L", "y_out_0", "F_out_L", "F_out_0", "y_feed", "F_feed")
                available(m, name) || @test isnan(value(m, name))
            end
        end
        ads, evac = measure(set, with_devices, :ads, feed), measure(set, with_devices, :evac, feed)
        @test value(ads, "y_out_L") == 0.03125
        @test value(ads, "F_out_L") == 0.25
        @test value(ads, "y_feed") == 0.125
        @test value(ads, "F_feed") == 0.5
        @test value(evac, "y_out_0") == 0.75
        @test value(evac, "F_out_0") == 0.125
    end

    @testset "an open device without outflow: composition unavailable, flow available" begin
        backflow = PlantState(bed, (devices[1], measurement_device(9.0e4, 0.03125, -0.25), devices[3]))
        m = measure(set, backflow, :ads, feed)
        @test !available(m, "y_out_L")
        @test available(m, "F_out_L") && value(m, "F_out_L") == -0.25
    end

    @testset "a state without device primaries: flows unavailable, outlet compositions from the end cells" begin
        ads = measure(set, without_devices, :ads, feed)
        @test available(ads, "y_out_L") && value(ads, "y_out_L") == bed.y[1, N]
        @test !available(ads, "F_out_L") && !available(ads, "F_feed")
        @test available(ads, "y_feed") && value(ads, "y_feed") == 0.125
        evac = measure(set, without_devices, :evac, feed)
        @test available(evac, "y_out_0") && value(evac, "y_out_0") == bed.y[1, 1]
        @test !available(evac, "F_out_0")
        @test !available(measure(set, without_devices, :press, feed), "y_out_L")
    end

    @testset "positions outside [0, L] refused; temperatures not extrapolated beyond the cell centres" begin
        @test_throws ArgumentError MeasurementSet(; L, T_positions = [-0.01], P_positions = [0.0], wall = false, sampling_interval = 1.0)
        @test_throws ArgumentError MeasurementSet(; L, T_positions = [1.0], P_positions = [L + 0.01], wall = false, sampling_interval = 1.0)
        @test_throws ArgumentError MeasurementSet(; L, T_positions = [1.0], P_positions = [0.0], wall = false, sampling_interval = 0.0)
        edge = MeasurementSet(; L, T_positions = [0.0], P_positions = [0.0], wall = false, sampling_interval = 1.0)
        @test_throws ArgumentError measure(edge, with_devices, :ads, feed)
        @test_throws ArgumentError measure(set, with_devices, :rest, feed)
    end

    @testset "series sampled every 1 s: one column per sample, times on the sampling grid" begin
        states = [PlantState(measurement_bed(N, L; T = (z::Real) -> 300.0 + k * z, T_w = T_w_linear), devices) for k in 1:3]
        feeds = [FeedInput(0.125, 1.0), FeedInput(0.125, 1.0), FeedInput(0.25, 1.0)]
        series = measurement_series(set, :ads, [1.0, 2.0, 3.0], states, feeds)
        @test series.step === :ads
        @test series.t == [1.0, 2.0, 3.0]
        @test size(series.values) == (length(names), 3)
        for k in 1:3
            m = measure(set, states[k], :ads, feeds[k])
            @test isequal(series.values[:, k], m.values)
            @test series.available[:, k] == m.available
        end
        @test_throws ArgumentError measurement_series(set, :ads, [1.0, 1.5], states[1:2], feeds[1:2])
        @test_throws ArgumentError measurement_series(set, :ads, [2.0, 1.0], states[1:2], feeds[1:2])
        @test_throws ArgumentError measurement_series(set, :ads, [0.0, 1.0], states[1:2], feeds[1:2])
        @test_throws ArgumentError measurement_series(set, :ads, [1.0, 2.0], states, feeds[1:2])
    end
end

@testset "CL37: cell_containing at z = L returns N where N z / L rounds above N, and measure succeeds [D2 MEAS-4; question 7 (a)]" begin
    N = 10
    rng = StableRNG(3701)
    L = 1.0
    draws = 0
    while draws < 10^5
        draws += 1
        L = 0.1 + 9.9 * rand(rng)
        ceil(Int, N * L / L) > N && break
    end
    # Precondition, found by search: the computed quotient N z / L at z = L rounds above N.
    @test ceil(Int, N * L / L) > N
    @info "CL37: L = $L m (draw $draws)"
    @test CO2CaptureAdsorptionModels.cell_containing(L, L, N) == N
    @test CO2CaptureAdsorptionModels.cell_containing(0.0, L, N) == 1
    bed = measurement_bed(N, L; T = (z::Real) -> 300.0 + z, T_w = (z::Real) -> 290.0 + z)
    set = MeasurementSet(; L, T_positions = [L / 2], P_positions = [0.0, L], wall = false, sampling_interval = 1.0)
    m = measure(set, PlantState(bed), :ads, FeedInput(0.15, 1.0))
    names = signal_names(set)
    @test m.values[findfirst(==("P@$L"), names)] === bed.P[N]
end
