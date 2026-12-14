# Test TD9 of docs/plans/mpc-interface-and-training-data.md, Sec. 4, as made concrete on
# 2026-12-11 (question 17 (a)): feed trajectories of Sec. 2.5 (b) and 2.11, without a
# simulation. Every design number below (ranges, ramp rate, load relation, σ, corr_time, ρ, hold)
# is a test input; no number of Sec. 2.11 is a verified value. Nothing is written.
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using Test

"""
    feed_test_design(; y_range::Tuple{Real, Real}, sigma_y::Real) -> FeedDesign

A parametric feed design of test inputs: 10 s holds over 600 s, loads drawn in
[0.25, 0.75] and held 120 s, ramps at 0.005 s⁻¹, the load relation y_feed from 0.125
to 0.25 and the flow factor from 0.75 to 1.25 over loads 0 to 1, noise σ_y (1) on y_feed and
0.02 on the flow factor with corr_time = 60 s for both, correlation 0.5, the class range
`y_range` for y_feed and (0.5, 1.5) for the flow factor, and v_0 = 1 m s⁻¹.
"""
function feed_test_design(; y_range::Tuple{Real, Real}, sigma_y::Real)
    return FeedDesign(;
        hold = 10.0, duration = 600.0, v_0 = 1.0, load_range = (0.25, 0.75), level_dwell = 120.0,
        ramp_rate = 0.005, load_table = [0.0, 1.0], y_table = [0.125, 0.25], flow_table = [0.75, 1.25],
        sigma_y, corr_time_y = 60.0, sigma_f = 0.02, corr_time_f = 60.0, rho = 0.5, y_range, flow_range = (0.5, 1.5),
    )
end

"""
    sample_correlation(a::AbstractVector{<:Real}, b::AbstractVector{<:Real}) -> Real

The Pearson sample correlation of `a` and `b` (1).
"""
function sample_correlation(a::AbstractVector{<:Real}, b::AbstractVector{<:Real})
    da, db = a .- sum(a) / length(a), b .- sum(b) / length(b)
    return sum(da .* db) / sqrt(sum(abs2, da) * sum(abs2, db))
end

@testset "TD9: feed trajectories [plan Secs. 2.5 (b), 2.11; question 17 (a)]" begin
    design = feed_test_design(; y_range = (0.05, 0.3), sigma_y = 0.005)

    @testset "same seed, same trajectory; another seed, another trajectory" begin
        a, b = feed_trajectory(StableRNG(11), design), feed_trajectory(StableRNG(11), design)
        c = feed_trajectory(StableRNG(12), design)
        @test a isa FeedTrajectory && b isa FeedTrajectory && c isa FeedTrajectory
        @test a.kind === :parametric
        @test a.t == b.t && a.y_feed == b.y_feed && a.flow_factor == b.flow_factor
        @test a.v_0 == b.v_0 && a.t_end == b.t_end
        @test a.t == 0.0:10.0:590.0
        @test a.t_end == 600.0
        @test a.y_feed != c.y_feed && a.flow_factor != c.flow_factor
    end

    @testset "the held value is the trajectory's value at the segment's start" begin
        table = table_feed([0.0, 10.0, 20.0], [0.1, 0.15, 0.2], [1.0, 1.25, 0.75]; v_0 = 0.5, t_end = 30.0)
        @test table.kind === :table
        @test segment_feed(table, 0.0, 10.0) == FeedInput(0.1, 0.5)
        @test segment_feed(table, 10.0, 20.0) == FeedInput(0.15, 0.625)
        @test segment_feed(table, 12.5, 20.0) == FeedInput(0.15, 0.625)
        @test segment_feed(table, 20.0, 30.0) == FeedInput(0.2, 0.375)
        @test feed_at(table, 19.75) == FeedInput(0.15, 0.625)
        @test feed_at(table, 30.0) == FeedInput(0.2, 0.375)
        @test hold_times(table, 0.0, 30.0) == [10.0, 20.0]
        @test hold_times(table, 10.0, 20.0) == Float64[]
        @test_throws ArgumentError segment_feed(table, 5.0, 15.0)
        @test_throws ArgumentError segment_feed(table, 20.0, 31.0)
        @test_throws ArgumentError feed_at(table, -1.0)
        @test_throws ArgumentError feed_at(table, 30.5)
        constant = constant_feed(FeedInput(0.15, 1.0))
        @test constant.kind === :constant
        @test segment_feed(constant, 0.0, 1.0e6) == FeedInput(0.15, 1.0)
        @test feed_at(constant, 123.0) == FeedInput(0.15, 1.0)
        @test_throws ArgumentError table_feed([1.0, 10.0], [0.1, 0.1], [1.0, 1.0]; v_0 = 1.0, t_end = 20.0)
        @test_throws ArgumentError table_feed([0.0, 0.0], [0.1, 0.1], [1.0, 1.0]; v_0 = 1.0, t_end = 20.0)
        @test_throws ArgumentError table_feed([0.0, 10.0], [0.1, 1.0], [1.0, 1.0]; v_0 = 1.0, t_end = 20.0)
        @test_throws ArgumentError table_feed([0.0, 10.0], [0.1, 0.1], [1.0, 0.0]; v_0 = 1.0, t_end = 20.0)
        @test_throws ArgumentError table_feed([0.0, 10.0], [0.1, 0.1], [1.0, 1.0]; v_0 = 1.0, t_end = 5.0)
    end

    @testset "AR(1) recurrence noise_{k+1} = a_ar noise_k + sigma sqrt(1 - a_ar^2) eps_k on given innovations, exact" begin
        noise_0, sigma, a_ar = 0.125, 0.25, 0.6
        eps = [0.5, -1.0, 2.0]
        noise = ar1_noise(noise_0, eps, sigma, a_ar)
        expected = [noise_0]
        for k in eachindex(eps)
            push!(expected, a_ar * expected[k] + sigma * sqrt(1 - a_ar^2) * eps[k])
        end
        @test noise == expected
        @test ar1_coefficient(10.0, 60.0) == exp(-10.0 / 60.0)
    end

    @testset "correlated innovations eps_2 = rho eps_1 + sqrt(1 - rho^2) eta on given innovations, exact" begin
        eps_1, eta, rho = [1.0, -0.5, 0.25], [0.25, 2.0, -1.0], 0.6
        @test correlated_innovations(eps_1, eta, rho) == [rho * eps_1[k] + sqrt(1 - rho^2) * eta[k] for k in 1:3]
        @test_throws ArgumentError correlated_innovations(eps_1, eta[1:2], rho)
        @test_throws ArgumentError correlated_innovations(eps_1, eta, 1.5)
    end

    @testset "innovations drawn in pairs (eps_1, eta); sample correlation of n = 10 000 within 3 standard errors of rho" begin
        n, rho = 10_000, 0.6
        rng = StableRNG(2026)
        draws = randn(copy(rng), 2n)
        eps_1, eps_2 = feed_innovations(rng, n, rho)
        @test eps_1 == draws[1:2:end]
        @test eps_2 == correlated_innovations(draws[1:2:end], draws[2:2:end], rho)
        # Standard error of a sample correlation of n pairs from a bivariate normal: (1 - ρ²)/√(n - 1).
        @test abs(sample_correlation(eps_1, eps_2) - rho) <= 3 * (1 - rho^2) / sqrt(n - 1)
    end

    @testset "the trajectory is the load relation plus the AR(1) noises of the drawn innovations, unclipped" begin
        rng = StableRNG(5)
        replay = copy(rng)
        trajectory = feed_trajectory(rng, design)
        times, loads = load_schedule(replay, design)
        n = length(trajectory.t)
        eps_1, eps_2 = feed_innovations(replay, n, design.rho)
        x_y = ar1_noise(design.sigma_y * eps_1[1], eps_1[2:n], design.sigma_y, ar1_coefficient(design.hold, design.corr_time_y))
        x_f = ar1_noise(design.sigma_f * eps_2[1], eps_2[2:n], design.sigma_f, ar1_coefficient(design.hold, design.corr_time_f))
        relation = [load_relation(design, load_at(times, loads, t)) for t in trajectory.t]
        @test trajectory.y_feed == first.(relation) .+ x_y
        @test trajectory.flow_factor == last.(relation) .+ x_f
        @test trajectory.v_0 == design.v_0
    end

    @testset "load levels joined by linear ramps; the load relation interpolated, not extrapolated" begin
        times, loads = load_schedule(StableRNG(3), design)
        @test first(times) == 0.0 && last(times) >= design.duration
        @test all(load -> 0.25 <= load <= 0.75, loads)
        @test issorted(times)
        for k in 1:2:(length(times) - 1)
            @test loads[k + 1] == loads[k]
            @test times[k + 1] == times[k] + design.level_dwell
        end
        for k in 2:2:(length(times) - 1)
            @test times[k + 1] == times[k] + abs(loads[k + 1] - loads[k]) / design.ramp_rate
        end
        @test load_at([0.0, 10.0, 20.0], [0.25, 0.25, 0.75], 15.0) == 0.5
        @test load_relation(design, 0.5) == (0.1875, 1.0)
        @test_throws ArgumentError load_relation(design, 1.5)
    end

    @testset "rejection: a realisation that leaves the class range is rejected, never clipped" begin
        strict = feed_test_design(; y_range = (0.18, 0.19), sigma_y = 0.05)
        @test feed_trajectory(StableRNG(1), strict) === nothing
        @test_throws ArgumentError accepted_feed_trajectory(StableRNG, 1:5, strict)
        # Margins of about 1.5 σ_y to the range: some seeds of 1:200 are rejected, some accepted.
        loose = feed_test_design(; y_range = (0.125, 0.25), sigma_y = 0.02)
        outcomes = [feed_trajectory(StableRNG(seed), loose) for seed in 1:200]
        rejected, accepted = findfirst(isnothing, outcomes), findfirst(!isnothing, outcomes)
        @test rejected !== nothing && accepted !== nothing
        result = accepted_feed_trajectory(StableRNG, [rejected, rejected, accepted, rejected], loose)
        @test result.seed == accepted
        @test result.rejections == 2
        @test result.trajectory.y_feed == outcomes[accepted].y_feed
        @test all(y -> 0.125 <= y <= 0.25, result.trajectory.y_feed)
        @test all(f -> 0.5 <= f <= 1.5, result.trajectory.flow_factor)
    end

    @testset "design checks" begin
        @test_throws ArgumentError feed_test_design(; y_range = (0.3, 0.05), sigma_y = 0.005)
        @test_throws ArgumentError feed_test_design(; y_range = (0.0, 0.3), sigma_y = 0.005)
        @test_throws ArgumentError feed_test_design(; y_range = (0.05, 0.3), sigma_y = -0.005)
    end
end
