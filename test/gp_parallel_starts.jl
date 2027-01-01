# Test list 18 of docs/plans/pse-gaussian-processes.md (Sec. 11.18): fit_gp runs its
# starts on parallel threads. Two child processes, with 1 and 3 Julia threads and BLAS on
# one, fit the same two cases (M1, pass 1 only; flat M3, where pass 2 runs): the fits are
# identical (PS1), the starts of each pass run at the same time (PS2), the progress log
# holds the same lines (PS3), and a failing start is raised as in the sequential loop, after
# every start has finished (PS6). PS4 (each test fails on wrong code) is shown by runs
# against altered code, not by a test set. Nothing in the repository changes.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(ps_probe) || include("gp_parallel_starts_helpers.jl")
@isdefined(FP_HEADER) || include("gp_sparse_helpers.jl")

const PS_RECORDS = let dir = mktempdir()
    Dict(n => ps_child(n, joinpath(dir, "threads_$n.toml")) for n in (1, 3))
end

const PS_LINE = r"^progress,[12],[1-9][0-9]*,[0-9]+,[^,]+,[^,]+,[^,]+$"

@testset "PS1: fit_gp with 3 starts gives an identical fit on 1 and on 3 threads (parameters, start bounds, best start, convergence, iterations, gradient norm, rho criterion; bitwise): M1 (pass 1) and flat M3 (pass 2 with rho fixed) [PSE GP plan Sec. 11.18, PS1]" begin
    one, three = PS_RECORDS[1], PS_RECORDS[3]
    @test one["julia_threads"] == 1 && three["julia_threads"] == 3
    @test one["blas_threads"] == 1 && three["blas_threads"] == 1
    for name in ("M1", "M3")
        a, b = one[name], three[name]
        for key in ("params", "start_bounds", "best_start", "converged", "iterations", "gradient_norm")
            @test a[key] == b[key]
        end
        @test length(a["start_bounds"]) == 3
        @test get(a, "rho_criterion", nothing) == get(b, "rho_criterion", nothing)
    end
    @test !haskey(one["M1"], "rho_criterion")
    # The M3 case exercises pass 2.
    @test one["M3"]["rho_criterion"]["fixed"]
end

@testset "PS2: on 3 threads the 3 starts of each pass are all running before any returns: a stand-in optimiser that waits for the others of its pass sees them arrive, in pass 1 (M1, M3) and pass 2 (M3) [PSE GP plan Sec. 11.18, PS2]" begin
    three = PS_RECORDS[3]
    @test three["M1"]["barrier_waits"] == fill(true, 3)
    @test three["M3"]["barrier_fixed"]
    @test three["M3"]["barrier_waits"] == fill(true, 6)
end

@testset "PS3: on 3 threads the progress log has the header once, first, every other line in the 7-field form, and the same lines as on 1 thread once elapsed times are dropped and order is ignored [PSE GP plan Sec. 11.18, PS3; Sec. 11.15]" begin
    for name in ("M1", "M3")
        one, three = PS_RECORDS[1][name]["log"], PS_RECORDS[3][name]["log"]
        @test three[1] == FP_HEADER
        @test count(==(FP_HEADER), three) == 1
        @test all(l -> occursin(PS_LINE, l), three[2:end])
        drop_elapsed = l -> l[1:findlast(',', l)]
        @test sort(drop_elapsed.(three)) == sort(drop_elapsed.(one))
        @test length(three) > 3
    end
end

@testset "PS6: when starts throw, fit_gp raises the first failed start's exception in start order, unwrapped, on 1 and on 3 threads, and on 3 threads only after every start of the pass has finished [PSE GP plan Sec. 11.18, PS6]" begin
    for n in (1, 3)
        failure = PS_RECORDS[n]["failure"]
        @test failure["type"] == "ErrorException"
        @test failure["message"] == "start 2"
    end
    @test PS_RECORDS[1]["failure"]["finished"] == 2
    @test PS_RECORDS[3]["failure"]["finished"] == 3
end
