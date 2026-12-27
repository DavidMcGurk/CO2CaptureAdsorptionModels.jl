# Test CL49 of docs/plans/mpc-closed-loop-harness.md, Sec. 4: W37's modelled delay (d),
# `modelled_delay` and `check_delay_model`, as pure functions. The form is question 13's:
# (a) d_k = R(c_0 + (c_r + t_GP) R_k + c_N span_k + n_U t_U), (b) d_k = R(c_0 + c_c n_k +
# R_k t_GP + c_N span_k + n_U t_U), with R_k = sum_b ceil(m_b / w) and R(x) = max(t_solve_launch,
# the smallest multiple of both models' max_dt at or above x). Every coefficient, count and
# span below is a test input, not a fitted or design value; they are dyadic so that every
# raw delay is exact in Float32, Float64 and BigFloat. Grid: controller max_dt 1 s, plant
# max_dt 1/8 s; t_solve_launch 2 s; t_solve 5 s (CL49's row). Nothing is written.
using CO2CaptureAdsorptionModels
using Test

const CL49_TYPES = (Float64, Float32, BigFloat)

"""
    cl49_error_message(f::Function) -> String

The message of the `ArgumentError` that `f()` throws; an empty string if it throws
nothing, so that a missing refusal fails the message tests as well as `@test_throws`.
"""
function cl49_error_message(f::Function)
    try
        f()
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

"""
    cl49_model(T::Type{<:Real}; form::Symbol = :rounds, c_0::Real, c_r::Real = 0, c_c::Real = 0, c_N::Real = 0, t_GP::Union{Nothing, Real} = nothing, t_U::Union{Nothing, Real} = nothing, workers::Integer = 4) -> DelayModel

A `DelayModel` in number type `T` on CL49's grid: controller max_dt 1 s, plant max_dt
1/8 s, t_solve_launch 2 s, t_solve 5 s. Coefficients in s, s per round, s per candidate
and s per s of span.
"""
function cl49_model(
        T::Type{<:Real}; form::Symbol = :rounds, c_0::Real, c_r::Real = 0, c_c::Real = 0, c_N::Real = 0,
        t_GP::Union{Nothing, Real} = nothing, t_U::Union{Nothing, Real} = nothing, workers::Integer = 4,
    )
    return DelayModel(;
        form, c_0 = T(c_0), c_r = T(c_r), c_c = T(c_c), c_N = T(c_N),
        t_GP = t_GP === nothing ? nothing : T(t_GP), t_U = t_U === nothing ? nothing : T(t_U),
        workers, max_dt_plant = T(1) / 8, max_dt_controller = T(1), t_solve_launch = T(2), t_solve = T(5),
    )
end

@testset "CL49 (rounds): delay_rounds is the sum over blocks of ceil(m_b / w), not ceil(sum m_b / w) [closed-loop plan question 13 (a)]" begin
    # Hand values: (1, 1, 1) at w = 4 and w = 2: 1 + 1 + 1 = 3 (ceil(3 / 4) = 1 would be the
    # pooled count); (4, 4, 2) at w = 4: 1 + 1 + 1 = 3; at w = 2: 2 + 2 + 1 = 5.
    @test delay_rounds([1, 1, 1], 4) == 3
    @test delay_rounds([1, 1, 1], 2) == 3
    @test delay_rounds([4, 4, 2], 4) == 3
    @test delay_rounds([4, 4, 2], 2) == 5
    @test @inferred(delay_rounds([4, 4, 2], 2)) isa Int
end

@testset "CL49 (grid): the grid step is the larger max_dt, 1 s, not the plant's 1/8 s, in $T [closed-loop plan question 13]" for T in CL49_TYPES
    model = cl49_model(T; c_0 = 1)
    @test delay_grid_step(model) == 1
    @test @inferred(delay_grid_step(model)) isa T
end

@testset "CL49 (rounding): raw 2.3, 3.0, 0.7, 5.0 s give d = 3, 3, 2, 5 s; nextfloat(5) is refused naming d = 6 s and t_solve = 5 s, in $T [closed-loop plan question 13; Sec. 2.1, Modelled delay (d)]" for T in CL49_TYPES
    # The raw delay is c_0 alone (no rounds, zero span). Hand values by R(x) = max(2, ceil(x)):
    # 2.3 -> 3 (floor would give 2; the plant grid alone 2.375); 3.0 -> 3 (on the grid);
    # 0.7 -> 2 (the t_solve_launch floor; ceil alone gives 1); 5.0 -> 5 = t_solve (allowed, d <= t_solve).
    counts = DelayCounts(; blocks = Int[], span = T(0))
    for (raw, expected) in ((T(2.3), 3), (T(3.0), 3), (T(0.7), 2), (T(5.0), 5))
        model = cl49_model(T; c_0 = raw)
        @test raw_delay(model, counts) == raw
        @test round_delay(model, raw) == expected
        @test modelled_delay(model, counts) == expected
        @test @inferred(modelled_delay(model, counts)) isa T
        @test @inferred(round_delay(model, raw)) isa T
    end
    # nextfloat(T(5)) lies just above the grid point 5 s in T: it rounds up to 6 s > t_solve.
    above = nextfloat(T(5))
    model = cl49_model(T; c_0 = above)
    @test raw_delay(model, counts) == above
    @test round_delay(model, above) == 6
    @test_throws ArgumentError modelled_delay(model, counts)
    message = cl49_error_message(() -> modelled_delay(model, counts))
    @test occursin("6.0 s", message)
    @test occursin("t_solve", message)
    @test occursin("5.0 s", message)
end

@testset "CL49 (form a): the GP term is R_k t_GP, once per round, and the estimator term is c_N span_k for NoCorrection plus n_U t_U for the UKF, in $T [closed-loop plan question 13 (a)]" for T in CL49_TYPES
    # c_0 = 1/2 s, c_r = 1/4 s, t_GP = 1/8 s, c_N = 1/32 s per s, span 40 s (t_press + start,
    # a cycle's first decision), blocks (4, 4, 2), 10 candidates.
    base = (; c_0 = 0.5, c_r = 0.25, c_N = 1 / 32)
    first_decision = DelayCounts(; blocks = [4, 4, 2], span = T(40))
    @testset "NoCorrection, w = 2 (R = 5)" begin
        # raw = 1/2 + (1/4 + 1/8) 5 + 40/32 = 0.5 + 1.875 + 1.25 = 3.625 s -> d = 4 s.
        # The GP term per candidate would give 0.5 + 1.25 + 1.25 + 1.25 = 4.25 s -> 5 s.
        model = cl49_model(T; base..., t_GP = 0.125, workers = 2)
        @test raw_delay(model, first_decision) == T(3.625)
        @test modelled_delay(model, first_decision) == 4
        @test @inferred(raw_delay(model, first_decision)) isa T
    end
    @testset "NoCorrection, w = 4 (R = 3)" begin
        # raw = 1/2 + (3/8) 3 + 5/4 = 2.875 s -> d = 3 s.
        model = cl49_model(T; base..., t_GP = 0.125, workers = 4)
        @test raw_delay(model, first_decision) == T(2.875)
        @test modelled_delay(model, first_decision) == 3
    end
    @testset "a later decision, span 5 s, w = 2" begin
        # raw = 1/2 + (3/8) 5 + 5/32 = 2.53125 s -> d = 3 s.
        later = DelayCounts(; blocks = [4, 4, 2], span = T(5))
        model = cl49_model(T; base..., t_GP = 0.125, workers = 2)
        @test raw_delay(model, later) == T(2.53125)
        @test modelled_delay(model, later) == 3
    end
    @testset "UKF: n_U t_U added, w = 2" begin
        # n_U = 8, t_U(2) = 1/16 s: raw = 3.625 + 0.5 = 4.125 s -> d = 5 s = t_solve, allowed.
        ukf = DelayCounts(; blocks = [4, 4, 2], span = T(40), n_U = 8)
        model = cl49_model(T; base..., t_GP = 0.125, t_U = 0.0625, workers = 2)
        @test raw_delay(model, ukf) == T(4.125)
        @test modelled_delay(model, ukf) == 5
        @test @inferred(modelled_delay(model, ukf)) isa T
    end
    @testset "t_GP and t_U absent: not counted" begin
        # raw = 1/2 + (1/4) 5 + 5/4 = 3.0 s -> d = 3 s; n_U = 8 adds nothing without t_U.
        ukf = DelayCounts(; blocks = [4, 4, 2], span = T(40), n_U = 8)
        model = cl49_model(T; base..., workers = 2)
        @test raw_delay(model, ukf) == T(3)
        @test modelled_delay(model, ukf) == 3
        @test @inferred(raw_delay(model, ukf)) isa T
    end
end

@testset "CL49 (form b): candidates, c_0 + c_c n_k + R_k t_GP + c_N span_k + n_U t_U, in $T [closed-loop plan question 13 (b)]" for T in CL49_TYPES
    # c_0 = 1/2 s, c_c = 1/8 s per candidate, t_GP = 1/8 s, c_N = 1/32 s per s, span 40 s,
    # blocks (4, 4, 2): n = 10.
    counts = DelayCounts(; blocks = [4, 4, 2], span = T(40))
    base = (; form = :candidates, c_0 = 0.5, c_c = 0.125, c_N = 1 / 32, t_GP = 0.125)
    # w = 4 (R = 3): 0.5 + 1.25 + 0.375 + 1.25 = 3.375 s -> d = 4 s.
    model = cl49_model(T; base..., workers = 4)
    @test raw_delay(model, counts) == T(3.375)
    @test modelled_delay(model, counts) == 4
    @test @inferred(modelled_delay(model, counts)) isa T
    # w = 2 (R = 5): 0.5 + 1.25 + 0.625 + 1.25 = 3.625 s -> d = 4 s.
    model = cl49_model(T; base..., workers = 2)
    @test raw_delay(model, counts) == T(3.625)
    @test modelled_delay(model, counts) == 4
    # UKF, n_U = 8, t_U = 1/16 s: 3.625 + 0.5 = 4.125 s -> d = 5 s.
    ukf = DelayCounts(; blocks = [4, 4, 2], span = T(40), n_U = 8)
    model = cl49_model(T; base..., t_U = 0.0625, workers = 2)
    @test raw_delay(model, ukf) == T(4.125)
    @test modelled_delay(model, ukf) == 5
end

@testset "CL49 (check_delay_model): the worst case, blocks of one up to the budget for the current search and M ceil(B / w) for the variant at the first decision's span, refused above t_solve and accepted at it, in $T [closed-loop plan Sec. 2.1, Result and t_solve; question 14 (a)]" for T in CL49_TYPES
    first_span = T(40)  # t_press + start = 20 s + 20 s (Sec. 2.1)
    # Test settings: the current search (budget 20, block 4) and question 14 (a)'s variant
    # (block 10, ORTHO 2N, MEGA_SEARCH_POLL yes, TRIAL_POINT_MAX_ADD_UP 10, MAX_BLOCK_EVAL 6, budget 40).
    current = NomadSettings(;
        max_evaluations = 20, initial_frame_size = [0.5, 0.5], min_mesh_size = [1.0e-3, 1.0e-3],
        direction_type = "ORTHO N+1 QUAD", seed = 1, block_size = 4,
    )
    variant = NomadSettings(;
        max_evaluations = 40, initial_frame_size = [0.5, 0.5], min_mesh_size = [1.0e-3, 1.0e-3],
        direction_type = "ORTHO 2N", seed = 1, block_size = 10,
        extra = Pair{String, Any}["MAX_BLOCK_EVAL" => 6, "MEGA_SEARCH_POLL" => true, "TRIAL_POINT_MAX_ADD_UP" => 10],
    )
    @testset "worst-case counts" begin
        worst = worst_case_counts(current, 10, first_span)
        @test worst.blocks == fill(1, 20)
        @test worst.span == 40
        @test worst.n_U == 0
        # M blocks of B, not cut to the budget (6 x 10 = 60 > 40).
        worst = worst_case_counts(variant, 4, first_span)
        @test worst.blocks == fill(10, 6)
        @test worst.span == 40
        @test delay_rounds(worst.blocks, 4) == 18  # 6 ceil(10 / 4)
        @test delay_rounds(worst.blocks, 10) == 6
    end
    # c_0 = 1/2 s, c_r = 1/8 s, t_GP = 1/16 s.
    @testset "current search, 20 rounds: d = 5 s accepted" begin
        # raw = 1/2 + (3/16) 20 + 40/64 = 0.5 + 3.75 + 0.625 = 4.875 s -> d = 5 s = t_solve.
        model = cl49_model(T; c_0 = 0.5, c_r = 0.125, t_GP = 0.0625, c_N = 1 / 64, workers = 10)
        worst = worst_case_counts(current, model.workers, first_span)
        @test modelled_delay(model, worst) == 5
        @test check_delay_model(model, worst) === model
    end
    @testset "current search, 20 rounds: d = 6 s refused" begin
        # raw = 0.5 + 3.75 + 40/32 = 5.5 s -> d = 6 s > 5 s.
        model = cl49_model(T; c_0 = 0.5, c_r = 0.125, t_GP = 0.0625, c_N = 1 / 32, workers = 10)
        worst = worst_case_counts(current, model.workers, first_span)
        @test_throws ArgumentError check_delay_model(model, worst)
        message = cl49_error_message(() -> check_delay_model(model, worst))
        @test occursin("6.0 s", message)
        @test occursin("20", message)
        @test occursin("5.0 s", message)
    end
    @testset "variant, w = 4 (18 rounds): d = 5 s accepted" begin
        # raw = 1/2 + (3/16) 18 + 40/64 = 0.5 + 3.375 + 0.625 = 4.5 s -> d = 5 s.
        model = cl49_model(T; c_0 = 0.5, c_r = 0.125, t_GP = 0.0625, c_N = 1 / 64, workers = 4)
        worst = worst_case_counts(variant, model.workers, first_span)
        @test modelled_delay(model, worst) == 5
        @test check_delay_model(model, worst) === model
    end
    @testset "variant, w = 2 (30 rounds): d = 7 s refused" begin
        # R = 6 ceil(10 / 2) = 30: raw = 0.5 + (3/16) 30 + 0.625 = 6.75 s -> d = 7 s > 5 s.
        model = cl49_model(T; c_0 = 0.5, c_r = 0.125, t_GP = 0.0625, c_N = 1 / 64, workers = 2)
        worst = worst_case_counts(variant, model.workers, first_span)
        @test_throws ArgumentError check_delay_model(model, worst)
        message = cl49_error_message(() -> check_delay_model(model, worst))
        @test occursin("7.0 s", message)
        @test occursin("30", message)
        @test occursin("5.0 s", message)
    end
end

@testset "CL49 (inputs): DelayModel refuses a t_solve_launch of 0 s or below, naming the field and the value in s, in $T [closed-loop plan Sec. 3, W37 input checks; review of 2026-12-26]" for T in CL49_TYPES
    # A t_solve_launch of 0 s or below lets round_delay give d = 0 s, which PlanRecord
    # refuses only mid-run; R(x)'s floor is t_solve_launch (question 13). t_solve <= 0 s
    # would need t_solve_launch <= t_solve <= 0 s, so this one check covers both.
    grid = (; form = :rounds, c_0 = T(-1), c_N = T(0), workers = 1, max_dt_plant = T(1) / 8, max_dt_controller = T(1), t_solve = T(4))
    for t_solve_launch in (T(0), T(-3))
        message = cl49_error_message(() -> DelayModel(; grid..., t_solve_launch))
        @test occursin("t_solve_launch", message)
        @test occursin("$(t_solve_launch) s", message)
    end
    @test DelayModel(; grid..., t_solve_launch = T(2)).t_solve_launch == 2
end
