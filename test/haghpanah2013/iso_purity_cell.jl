# Tests IP1, IP2, IP7 and the M1 rule of docs/plans/mpc-official-runs.md (Secs. 2.4, 3.7):
# the iso-purity cell, experiments/iso_purity_cell.jl, and its grid bisection in one chain,
# experiments/common/iso_purity.jl. IP1, IP2, IP7 and M1 run on synthetic purity functions
# without Mocca; IS1 runs the script end to end on its smoke config (N = 10, a three-point
# grid, two Newton solves). Everything is written under mktempdir().
using CO2CaptureAdsorptionModels
using Test
using Mocca: Mocca
using TOML: TOML

@isdefined(call_sandbox) || include("../sandbox.jl")
@isdefined(smoke_repository_files) || include("smoke_helpers.jl")
@isdefined(nr_session_copy) || include("nominal_retune_helpers.jl")

const IP_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
const IP_SMOKE = joinpath(IP_REPOSITORY, "experiments", "configs", "iso_purity_cell_smoke.toml")

if !@isdefined(IP_CHAIN)
    const IP_CHAIN = Module(gensym(:iso_purity))
    Base.include(IP_CHAIN, joinpath(IP_REPOSITORY, "experiments", "common", "iso_purity.jl"))
end
@isdefined(IP_SANDBOX) || (const IP_SANDBOX = shared_sandbox(joinpath(IP_REPOSITORY, "experiments", "iso_purity_cell.jl")))

"""
    ip_chain(f::Any, t_low::Real, t_high::Real, Δ::Real, targets::AbstractVector{<:Real}; valid::Any = (t::Real) -> true) -> NamedTuple

`iso_purity_chain` on the purity function `f(t)` (1 at t in s), each evaluation valid
when `valid(t)`, with the times (s) and target indices it was called with in order
appended as `calls`.
"""
function ip_chain(f::Any, t_low::Real, t_high::Real, Δ::Real, targets::AbstractVector{<:Real}; valid::Any = (t::Real) -> true)
    calls = Tuple{Float64, Int}[]
    evaluate = (t::Real, i::Integer) -> (push!(calls, (t, i)); (; purity = f(t), valid = valid(t)))
    result = call_sandbox(IP_CHAIN, :iso_purity_chain, evaluate, t_low, t_high, Δ, targets)
    return merge(result, (; calls))
end

"""
    ip_expected(t0::Real, t_low::Real, Δ::Real) -> Float64

The smallest grid point t_low + jΔ (s) at or above t0 (s): the closed form of the cell's
answer for a purity that crosses its target at t0 and rises with t.
"""
ip_expected(t0::Real, t_low::Real, Δ::Real) = t_low + ceil((t0 - t_low) / Δ) * Δ

@testset "IP1: on synthetic monotone purities, the cell finds the known smallest grid t_ads with Pu >= target per P_I, within 2 + ceil(log2 n) evaluations [official-runs plan Sec. 2.4, 3.7; NR1-NR4 precedent]" begin
    t_low, t_high, Δ, target = 43.09, 113.09, 0.01, 0.9
    n = round(Int, (t_high - t_low) / Δ)
    bound = 2 + ceil(Int, log2(n))
    # Test inputs: one crossing time (s) per P_I level (Pa), rising with P_I, all inside the box.
    crossings = Dict(33000.0 => 51.2345, 43000.0 => 63.0901, 53000.0 => 70.0, 63000.0 => 88.88888, 73000.0 => 112.5)
    for (P_I, t0) in crossings
        f = t -> target + 0.05 * tanh(0.3 * (t - t0))
        result = ip_chain(f, t_low, t_high, Δ, [target])
        r = only(result.targets)
        @test r.status == "found"
        @test r.t_ads ≈ ip_expected(t0, t_low, Δ) atol = 1.0e-9
        @test f(r.t_ads) >= target && f(r.t_below) < target
        @test r.t_ads - r.t_below ≈ Δ atol = 1.0e-9
        @test r.purity == f(r.t_ads) && r.purity_below == f(r.t_below)
        @test length(result.evaluations) <= bound
        @test result.monotone
        # Both box ends are evaluated, the lower first.
        @test first.(result.calls[1:2]) == [t_low, t_high]
    end
    # A crossing on a grid point is that point; the upper end itself when only it is feasible.
    @test only(ip_chain(t -> t / 100, 50.0, 70.0, 0.5, [0.6]).targets).t_ads ≈ 60.0 atol = 1.0e-12
    upper = only(ip_chain(t -> t >= 70.0 ? 0.95 : 0.85, 50.0, 70.0, 0.5, [0.9]).targets)
    @test upper.status == "found" && upper.t_ads == 70.0
end

@testset "IP2: a P_I with no feasible t_ads in the box is recorded as infeasible in bounds, not thrown; a feasible lower end is recorded as such; the retune's grid_bisection still refuses both (NR3) [official-runs plan Sec. 2.4, 3.5 (B), 3.7]" begin
    t_low, t_high, Δ = 50.0, 70.0, 1.0
    g = t -> 0.8 + t / 1000
    infeasible = ip_chain(g, t_low, t_high, Δ, [0.9])
    r = only(infeasible.targets)
    @test r.status == "infeasible_in_bounds"
    @test first.(infeasible.calls) == [t_low, t_high]
    @test r.purity_low == g(t_low) && r.purity_high == g(t_high)
    @test r.t_ads === nothing
    feasible_low = only(ip_chain(t -> 0.95, t_low, t_high, Δ, [0.9]).targets)
    @test feasible_low.status == "lower_end_feasible"
    @test feasible_low.t_ads == t_low && feasible_low.purity == 0.95
    @test feasible_low.t_below === nothing
    # The retune is unchanged: its bisection refuses the same two cases (NR3).
    for f in (t -> 0.8 + t / 1000, t -> 0.95)
        @test_throws ArgumentError call_sandbox(NR_SANDBOX, :grid_bisection, f, t_low, t_high, Δ, 0.9)
    end
end

"""
    ip_records(result::NamedTuple, f::Any) -> Dict{Float64, NamedTuple}

Synthetic evaluation records of the chain `result`, by t_ads (s), as the script's
`evaluate_cell` returns them: purity `f(t)`, recovery 1 - f(t) (1, falling with t),
E_T and productivity as test values, converged and not frozen.
"""
function ip_records(result::NamedTuple, f::Any)
    return Dict(
        e.t => (;
            t_ads = e.t, factor = e.t / 70.93, P_I = 53000.0, purity = f(e.t), recovery = 1 - f(e.t), E_T = 1.0e6,
            productivity = 0.5, converged = true, frozen = false, fallback = "none", iterations = 10, last_change = 1.0e-12,
            wall = 1.0, evaluation = k, m1 = true, applied = CO2CaptureAdsorptionModels.Departure{Float64}[],
        ) for (k, e) in enumerate(result.evaluations)
    )
end

"""
    ip_context() -> NamedTuple

The node and P_I of a synthetic cell, as `target_summaries` takes them: the design feed.
"""
ip_context() = (; P_I = 53000.0, y_feed = 0.15, flow_factor = 1.0, node = "design")

@testset "IP7: two targets in one chain: both known t_ads found, the second bisection starts from the recorded bracket and repeats no evaluation; a pending second target bisects the first only [official-runs plan Sec. 2.4]" begin
    t_low, t_high, Δ = 43.09, 113.09, 0.01
    n = round(Int, (t_high - t_low) / Δ)
    # Test inputs: a purity rising through both targets, shifted by 0.0037 s so that no
    # crossing falls on a grid point; the second target below, above and far below the
    # first, as item 5 (A)'s bias may give.
    shift = 0.0037
    f = t -> 0.85 + 0.1 * (t - t_low - shift) / (t_high - t_low)
    crossing = (target::Real) -> t_low + shift + (target - 0.85) * (t_high - t_low) / 0.1
    for second in (0.89987, 0.9003, 0.87)
        result = ip_chain(f, t_low, t_high, Δ, [0.9, second])
        first_result, second_result = result.targets
        @test first_result.status == "found" && second_result.status == "found"
        @test first_result.t_ads ≈ ip_expected(crossing(0.9), t_low, Δ) atol = 1.0e-9
        @test second_result.t_ads ≈ ip_expected(crossing(second), t_low, Δ) atol = 1.0e-9
        times = first.(result.calls)
        @test allunique(times)
        # The second bisection's evaluations lie strictly inside the bracket that the
        # evaluations of the first give for the second target.
        before = [(t, f(t)) for (t, i) in result.calls if i == 1]
        above = [t for (t, v) in before if v >= second]
        upper = minimum(above)
        lower = maximum(t for (t, v) in before if v < second && t < upper)
        second_calls = [t for (t, i) in result.calls if i == 2]
        @test all(t -> lower < t < upper, second_calls)
        @test length(second_calls) <= ceil(Int, log2(round(Int, (upper - lower) / Δ)))
        @test length(result.evaluations) <= 2 + 2 * ceil(Int, log2(n))
        @test length(result.evaluations) <= call_sandbox(IP_CHAIN, :chain_evaluation_bound, n, 2)
    end
    # A second target already decided by the first's evaluations needs no evaluation.
    same = ip_chain(f, t_low, t_high, Δ, [0.9, 0.9])
    @test count(c -> c[2] == 2, same.calls) == 0
    @test same.targets[2].t_ads == same.targets[1].t_ads
    # The bound of the projection holds for every pair of crossings on a small grid
    # (brute force over step functions: purity 0.8 below the crossing, 0.95 from it).
    for m in (1, 2, 3, 7, 16, 37)
        worst = 0
        for j1 in 0:(m + 1), j2 in 0:(m + 1)
            g = t -> (j = round(Int, t); 0.5 + (j >= j1 ? 0.2 : 0.0) + (j >= j2 ? 0.2 : 0.0))
            r = ip_chain(g, 0.0, Float64(m), 1.0, [0.85, 0.65])
            @test allunique(first.(r.calls))
            worst = max(worst, length(r.calls))
        end
        @test worst <= call_sandbox(IP_CHAIN, :chain_evaluation_bound, m, 2)
    end
    # Pending: the config's second target "pending" gives one target to bisect and a
    # pending summary.
    config = TOML.parsefile(IP_SMOKE)
    config["cell"]["target_purity"] = 0.9
    config["cell"]["second_target_purity"] = "pending"
    settings = call_sandbox(IP_SANDBOX, :cell_settings, config)
    @test settings.targets == [0.9]
    @test settings.second_pending
    pending = ip_chain(f, t_low, t_high, Δ, settings.targets)
    @test length(pending.targets) == 1 && all(c -> c[2] == 1, pending.calls)
    summaries = call_sandbox(IP_SANDBOX, :target_summaries, settings, pending, ip_records(pending, f), ip_context())
    @test length(summaries) == 2
    @test summaries[2]["status"] == "pending" && summaries[2]["target_purity"] == "pending"
    @test summaries[1]["status"] == "found" && summaries[1]["t_ads_s"] == pending.targets[1].t_ads
end

@testset "IP-M1: a non-converged or capped evaluation is recorded and stops the member's bisections, both targets flagged; a converged evaluation passes [official-runs plan Sec. 3.7 M1; NR3 precedent]" begin
    m1 = (converged::Bool, fallback::AbstractString) -> call_sandbox(IP_SANDBOX, :m1_ok, converged, fallback)
    @test m1(true, "none") && m1(true, "converged")
    @test !m1(false, "none") && !m1(true, "cap") && !m1(false, "cap")
    f = t -> 0.85 + 0.1 * (t - 50.0) / 20.0
    for bad in (50.0, 70.0, 60.0)
        result = ip_chain(f, 50.0, 70.0, 1.0, [0.9, 0.89]; valid = t -> t != bad)
        @test all(r -> r.status == "stopped_M1", result.targets)
        @test last(result.calls)[1] == bad
        @test result.stopped_at == bad
        @test count(c -> c[1] == bad, result.calls) == 1
    end
end

@testset "IP-S: the cell's config checks refuse bad [cell] entries and conflicting departures before a run directory exists, naming the value and its unit [official-runs plan Sec. 2.4; experiments rule]" begin
    config = TOML.parsefile(IP_SMOKE)
    settings = (c::AbstractDict) -> call_sandbox(IP_SANDBOX, :cell_settings, c)
    s = settings(config)
    @test s.targets == [config["cell"]["target_purity"], config["cell"]["second_target_purity"]]
    @test !s.second_pending
    for (entry, value) in (
            ("dt_resolution", 0.0), ("t_ads_low", 200.0), ("t_ads_high", 90.005), ("target_purity", 1.0),
            ("target_purity", -0.1), ("second_target_purity", 1.5), ("second_target_purity", "later"),
        )
        copy = deepcopy(config)
        copy["cell"][entry] = value
        error = try
            settings(copy)
            nothing
        catch e
            e
        end
        @test error isa ArgumentError
        @test occursin(entry, error.msg)
        startswith(entry, "t_ads") || entry == "dt_resolution" ? (@test occursin(" s", error.msg)) : (@test occursin("1", error.msg))
    end
    copy = deepcopy(config)
    delete!(copy["cell"], "second_target_purity")
    @test settings(copy).targets == [config["cell"]["target_purity"]] && !settings(copy).second_pending
    copy["cell"]["extra"] = 1
    @test_throws ArgumentError settings(copy)
    # A departure of t_ads clashes with the cell's own; one of v_feed or y_feed with the node's.
    for (group, entry) in (("operating", "t_ads"), ("operating", "v_feed"), ("operating", "y_feed"))
        copy = deepcopy(config)
        copy["departures"] = Dict{String, Any}(group => Dict{String, Any}(entry => 0.9))
        root = mktempdir()
        error = try
            withenv(() -> call_sandbox(IP_SANDBOX, :main, nr_session_copy(copy)), "RESULTS_ROOT" => root)
            nothing
        catch e
            e
        end
        @test error isa ArgumentError && occursin("$group.$entry", error.msg)
        @test isempty(readdir(root))
    end
end

@testset "IP-N: the cell builds its cycle at the config's feed node (node composition and velocity, design D_L) and at the design feed without one [official-runs plan Sec. 2.2; D023]" begin
    config = TOML.parsefile(IP_SMOKE)
    settings = call_sandbox(IP_SANDBOX, :cell_settings, config)
    p = haghpanah2013_parameters(table6_operating(config["case"]["P_L"]))
    node = Base.invokelatest(sandbox_global(IP_SANDBOX, :config_feed_node), config, p)
    (; ncells, max_dt, first_dt, keep_step_pattern) = settings
    design = cycle_process(p; ncells, max_dt, first_dt, keep_step_pattern)
    at_node = call_sandbox(IP_SANDBOX, :cell_process, p, node, settings)
    at_design = call_sandbox(IP_SANDBOX, :cell_process, p, nothing, settings)
    ads = Mocca.stages(at_node)[step_index(:ads)]
    @test ads.settings[FEED_DEVICE].inlet.composition == [config["feed_node"]["y_feed"], 1 - config["feed_node"]["y_feed"]]
    @test ads.settings[FEED_DEVICE].law.rate == Mocca.interstitial_flow_rate(at_node.flowsheet[BED], config["feed_node"]["flow_factor"] * p.operating.v_feed)
    @test at_node.parameters[BED][:AxialDispersion] == design.parameters[BED][:AxialDispersion]
    design_ads = Mocca.stages(at_design)[step_index(:ads)]
    @test design_ads.settings[FEED_DEVICE].law.rate == Mocca.stages(design)[step_index(:ads)].settings[FEED_DEVICE].law.rate
    @test design_ads.settings[FEED_DEVICE].inlet.composition == Mocca.stages(design)[step_index(:ads)].settings[FEED_DEVICE].inlet.composition
end

@testset "IS1: the cell end to end on its smoke config at a feed node: evaluations.csv, one summary per target, the Newton outputs per evaluation and the provenance are well formed [official-runs plan Sec. 2.4; experiments rule]" begin
    smoke = TOML.parsefile(IP_SMOKE)
    cell = smoke["cell"]
    root = mktempdir()
    path = nr_session_copy(smoke)
    before = smoke_repository_files(IP_REPOSITORY)
    directory = withenv(() -> call_sandbox(IP_SANDBOX, :main, path), "RESULTS_ROOT" => root)
    after = smoke_repository_files(IP_REPOSITORY)
    @test before == after
    @test startswith(directory, root)
    provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
    @test haskey(provenance, "end_time")
    @test TOML.parsefile(joinpath(directory, "config.toml")) == TOML.parsefile(path)
    lines = readlines(joinpath(directory, "evaluations.csv"))
    header = split(first(lines), ',')
    @test header == sandbox_global(IP_SANDBOX, :EVALUATIONS_HEADER)
    rows = [Dict(zip(header, split(line, ','))) for line in lines[2:end]]
    # Target 1 (0) is feasible at the lower end and target 2 (0.999) nowhere in the box:
    # the two ends only, lower first, each with its Newton outputs.
    @test [parse(Float64, r["t_ads_s"]) for r in rows] == [cell["t_ads_low"], cell["t_ads_high"]]
    @test [r["evaluation"] for r in rows] == ["1", "2"]
    for r in rows
        @test r["productivity_basis"] == "M5 (a)"
        @test 0 < parse(Float64, r["purity"]) < 1 && 0 < parse(Float64, r["recovery"]) < 1
        @test parse(Float64, r["P_I_Pa"]) ≈ table6_operating(smoke["case"]["P_L"]).P_I * smoke["departures"]["operating"]["P_I"] rtol = 1.0e-12
        @test r["m1_ok"] == string(r["converged"] == "true" && r["fallback"] != "cap")
        for file in ("performance.csv", "step_end_profiles.csv", "css.csv", "timing.csv", "bed_end_flows.csv")
            @test isfile(joinpath(directory, "iter$(r["evaluation"])_$file"))
        end
    end
    first_summary = TOML.parsefile(joinpath(directory, "target1.toml"))
    second_summary = TOML.parsefile(joinpath(directory, "target2.toml"))
    @test first_summary["status"] == "lower_end_feasible" && first_summary["t_ads_s"] == cell["t_ads_low"]
    @test first_summary["evaluation"] == 1
    @test second_summary["status"] == "infeasible_in_bounds" && !haskey(second_summary, "t_ads_s")
    for summary in (first_summary, second_summary)
        @test summary["y_feed"] == smoke["feed_node"]["y_feed"] && summary["flow_factor"] == smoke["feed_node"]["flow_factor"]
        @test summary["t_ads_low_s"] == cell["t_ads_low"] && summary["t_ads_high_s"] == cell["t_ads_high"]
        @test summary["purity_low"] == parse(Float64, rows[1]["purity"]) && summary["purity_high"] == parse(Float64, rows[2]["purity"])
        @test summary["productivity_basis"] == "M5 (a)"
        @test summary["evaluations"] == 2
        @test summary["m1"] == all(r -> r["m1_ok"] == "true", rows)
    end
end
