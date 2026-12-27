# Test UF11 of docs/plans/mpc-ukf-filter.md, Sec. 4 (the estimate-step table, approved
# 2026-12-24): the closed-loop script experiments/closed_loop.jl with the unscented filter
# on its smoke config experiments/configs/closed_loop_ukf_smoke.toml (N = 10 plant, N = 5
# controller, 2 cycles), run twice in two temporary results roots (RESULTS_ROOT). The
# filter's updates written to filter_updates.csv (W34; D006) are checked call by call
# against an independent loop over the sample times that the recorded decision times, the
# sampling interval and update_every give.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))
@isdefined(cl_config) || include("closed_loop_helpers.jl")

"""
    cl_ukf_smoke_runs() -> NamedTuple

The ukf smoke config run twice, in two results roots, with the repository's files before
and after and the wall time of each run (s): `(; first, second, before, after, seconds)`.
Run on the first call.
"""
function cl_ukf_smoke_runs()
    if !haskey(CL_RUNS, "ukf_smoke")
        config = cl_config((parsed::AbstractDict) -> nothing; source = CL_UKF_SMOKE)
        repository = pkgdir(CO2CaptureAdsorptionModels)
        before = smoke_repository_files(repository)
        seconds = Float64[]
        runs = map(1:2) do _
            started = time()
            directory = cl_main(config, mktempdir())
            push!(seconds, time() - started)
            directory
        end
        CL_RUNS["ukf_smoke"] = (; first = runs[1], second = runs[2], before, after = smoke_repository_files(repository), seconds)
    end
    return CL_RUNS["ukf_smoke"]
end

"""
    uf11_expected_updates(t_ads::AbstractVector{<:Real}, taus::AbstractVector{<:AbstractVector{<:Real}}, durations::NamedTuple, sampling::Real, k::Integer) -> Dict{Tuple{Int, String, Int}, Vector{Tuple{String, Float64}}}

The updates of each estimator call of a run, keyed `(cycle, call, point)` (`call`
"decision" with its point 1, 2, ..., or "cycle_end" with point 0), each a list of
`(step, t)` (step-local time, s), by the rule of question 4 (revised 2026-12-24) applied
independently of the package: per cycle `c`, the samples at j `sampling` (s), j = 1, 2, ...,
up to each step's end in the order press, ads, bd, evac, with adsorption lasting `t_ads[c]`
and the other steps `durations` (`t_press`, `t_bd`, `t_evac`, s); the decision calls end at
the times `taus[c]` of adsorption, the cycle-end call at the end of evacuation; the samples
are counted from 0 at the run's start, across calls and cycles, and a sample is an update
when the count reaches `k` or it is the sample at a decision call's end, each update
setting the count to 0.
"""
function uf11_expected_updates(
        t_ads::AbstractVector{<:Real}, taus::AbstractVector{<:AbstractVector{<:Real}}, durations::NamedTuple,
        sampling::Real, k::Integer,
    )
    expected = Dict{Tuple{Int, String, Int}, Vector{Tuple{String, Float64}}}()
    rank = Dict("press" => 1, "ads" => 2, "bd" => 3, "evac" => 4)
    count = 0
    for c in eachindex(t_ads)
        samples = Tuple{String, Float64}[]
        for (step, D) in (("press", durations.t_press), ("ads", t_ads[c]), ("bd", durations.t_bd), ("evac", durations.t_evac))
            j = 1
            while j * sampling <= D
                push!(samples, (step, j * sampling))
                j += 1
            end
        end
        calls = [[("decision", p, (2, Float64(tau))) for (p, tau) in enumerate(taus[c])]; ("cycle_end", 0, (5, 0.0))]
        i = 1
        for (call, point, stop) in calls
            updates = Tuple{String, Float64}[]
            while i <= length(samples) && (rank[samples[i][1]], samples[i][2]) <= stop
                count += 1
                if count == k || call == "decision" && (rank[samples[i][1]], samples[i][2]) == stop
                    push!(updates, samples[i])
                    count = 0
                end
                i += 1
            end
            expected[(c, call, point)] = updates
        end
    end
    return expected
end

@testset "UF11: the smoke closed loop with the UKF (N = 10 plant, N = 5 controller, 2 cycles) writes every output, filter_updates.csv included, with the updates of each call by the rule of question 4, repository unchanged, byte-identical in a second root [filter plan Sec. 4, estimate-step table UF11; W34; D006; experiment rules]" begin
    (; first, second, before, after, seconds) = cl_ukf_smoke_runs()
    @info "UF11: wall time of each ukf smoke run: $(round.(seconds; digits = 1)) s"
    @test before == after
    for file in (CL_OUTPUTS..., "filter_updates.csv")
        @test isfile(joinpath(first, file))
    end
    config = TOML.parsefile(joinpath(first, "config.toml"))
    @test config["estimator"]["kind"] == "ukf"
    cycles = cl_rows(joinpath(first, "cycles.csv"))
    @test [row["cycle"] for row in cycles] == ["1", "2"]
    decisions = cl_rows(joinpath(first, "decisions.csv"))
    @test !isempty(decisions) && all(row -> row["causal"] == "true", decisions)
    @test all(c -> any(row -> row["cycle"] == c, decisions), ("1", "2"))
    @test length(cl_rows(joinpath(first, "estimates.csv"))) == length(decisions) + 2

    @testset "update rows per call equal the independent loop's updates (count, step and time)" begin
        settings = call_sandbox(shared_sandbox(CL_SCRIPT), :closed_loop_settings, config)
        o = settings.training.p.operating
        durations = (; t_press = o.t_press, t_bd = o.t_bd, t_evac = o.t_evac)
        sampling = config["measurements"]["sampling_interval"]
        k = config["estimator"]["ukf"]["update_every"]
        t_ads = [parse(Float64, row["t_ads_s"]) for row in cycles]
        taus = [[parse(Float64, row["tau_s"]) for row in decisions if row["cycle"] == string(c)] for c in 1:2]
        expected = uf11_expected_updates(t_ads, taus, durations, sampling, k)
        # Preconditions, so that the rule is exercised both ways: an update by count away from
        # a decision point, an update at a decision point, and a decision call with an update
        # by count before its decision point (the count carried in from the call before).
        all_updates = [(key, u) for (key, list) in expected for u in list]
        @test any(((key, u),) -> key[2] == "cycle_end" || u[1] != "ads", all_updates)
        @test any(((key, u),) -> key[2] == "decision" && u == ("ads", taus[key[1]][key[3]]), all_updates)
        @test any(((key, list),) -> key[2] == "decision" && length(list) > 1, collect(expected))
        rows = cl_rows(joinpath(first, "filter_updates.csv"))
        @test all(row -> row["row"] in ("update", "estimate"), rows)
        written = Dict{Tuple{Int, String, Int}, Vector{Tuple{String, Float64}}}()
        estimate_rows = Dict{Tuple{Int, String, Int}, Int}()
        for row in rows
            key = (parse(Int, row["cycle"]), String(row["call"]), parse(Int, row["point"]))
            if row["row"] == "update"
                push!(get!(written, key, Tuple{String, Float64}[]), (String(row["step"]), parse(Float64, row["t_s"])))
            else
                estimate_rows[key] = get(estimate_rows, key, 0) + 1
            end
        end
        @test sort!(collect(keys(estimate_rows))) == sort!(collect(keys(expected)))
        @test all(==(1), values(estimate_rows))
        for (key, updates) in sort!(collect(expected))
            @test length(get(written, key, [])) == length(updates)
            @test get(written, key, Tuple{String, Float64}[]) == updates
        end
        @test issubset(keys(written), keys(expected))
        @test length(filter(row -> row["row"] == "update", rows)) == sum(length, values(expected))
    end

    for file in readdir(first)
        file in CL_TIMED_OUTPUTS && continue
        @test read(joinpath(first, file)) == read(joinpath(second, file))
    end
    @test sort(readdir(first)) == sort(readdir(second))
end
