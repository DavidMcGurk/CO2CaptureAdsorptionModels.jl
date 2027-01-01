# Tests IP1, IP2, IP7 and the M1 rule of docs/plans/mpc-official-runs.md (Secs. 2.4, 3.7):
# the iso-purity cell, experiments/iso_purity_cell.jl, and its grid bisection in one chain,
# experiments/common/iso_purity.jl. IP1, IP2, IP7 and M1 run on synthetic purity functions
# without Mocca; IS1 runs the script end to end on its smoke config (N = 10, a three-point
# grid, two Newton solves). RF4 (a)-(c), (e), (f) of docs/plans/mpc-official-runs-tests.md
# (items 7b and 4, Sec. B; decision 2 (a), amended 2026-12-31): the per-step energy series
# that the cell writes behind `[cell] energy_series` (an optional `newton_route` output
# role) and its reader `steady_energy_series` (experiments/common/energy_series.jl), on the
# smoke config, on fabricated files and on EB20 (c)'s frozen fixture. Everything is
# written under mktempdir().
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

# The energy series' columns (plan amendment of 2026-12-31, decision 8), in their order.
const IP_SERIES_HEADER = ["cycle", "step", "Q_m3_s", "P_Pa", "P_inlet_port_Pa", "P_outlet_port_Pa", "dt_s", "P_1_Pa"]
# The [cell] entries of experiments/iso_purity_cell.jl:29 at 3d46dcd, before decision 2 (a).
const IP_CELL_ENTRIES_BEFORE = ["target_purity", "second_target_purity", "t_ads_low", "t_ads_high", "dt_resolution"]
@isdefined(IP_LOADED) || (const IP_LOADED = Dict{Symbol, Module}())

"""
    ip_energy_series() -> Module

The module of experiments/common/energy_series.jl, the reader of the energy series, built
on the first call in this process; a missing file fails each test set that needs it.
"""
ip_energy_series() = get!(IP_LOADED, :energy_series) do
    sandbox = Module(gensym(:energy_series))
    Core.eval(sandbox, :(using CO2CaptureAdsorptionModels))
    Base.include(sandbox, joinpath(IP_REPOSITORY, "experiments", "common", "energy_series.jl"))
    sandbox
end

"""
    ip_series(directory::AbstractString, prefix::AbstractString, frozen::Bool) -> NamedTuple

`steady_energy_series(directory, prefix, frozen)` of the reader: the series of the steady
cycle of the run directory `directory`, from its files `<prefix>energy_series.csv` and
`<prefix>performance.csv`.
"""
ip_series(directory::AbstractString, prefix::AbstractString, frozen::Bool) =
    call_sandbox(ip_energy_series(), :steady_energy_series, directory, prefix, frozen)

"""
    ip_step_energies(series::NamedTuple, e::EnergyParameters) -> NTuple{4, Float64}

`E_press`, `E_ads`, `E_bd` and `E_evac` (J) of the rows of `series` of each step, with the
energy parameters `e`.
"""
function ip_step_energies(series::NamedTuple, e::EnergyParameters)
    rows = (step::AbstractString) -> findall(==(step), series.step)
    energy = (f::Function, step::AbstractString) -> f(series.Q_m3_s[rows(step)], series.P_Pa[rows(step)], series.dt_s[rows(step)], e)
    return (energy(E_press, "press"), energy(E_ads, "ads"), energy(E_bd, "bd"), energy(E_evac, "evac"))
end

"""
    ip_series_cycles(path::AbstractString) -> Vector{Int}

The distinct values of the `cycle` column of the energy series file at `path`, in file
order, parsed without the reader.
"""
ip_series_cycles(path::AbstractString) = unique([parse(Int, first(split(line, ','))) for line in readlines(path)[2:end]])

"""
    ip_performance_energies(row::AbstractDict) -> NTuple{4, Float64}

The step energies `E_press_J`, `E_ads_J`, `E_bd_J` and `E_evac_J` (J) of a performance row.
"""
ip_performance_energies(row::AbstractDict) = (row["E_press_J"], row["E_ads_J"], row["E_bd_J"], row["E_evac_J"])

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
    # RF4 (a): without [cell] energy_series no series is written.
    @test !any(name -> endswith(name, "energy_series.csv"), readdir(directory))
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

@testset "RF4 (a), (b): with [cell] energy_series = true each evaluation writes iter<k>_energy_series.csv; its step energies equal performance.csv's bitwise, the ads rows are the special construction, and both port pressures are stored; with false, none is written [haghpanah2013 Eqs. (66)-(69), Table 3; experiments/common/haghpanah2013.jl:368-376, :414-417; decisions 2 (a), 8]" begin
    smoke = TOML.parsefile(IP_SMOKE)
    # The parameters as the cell builds them: the Table 6 row with the config's [departures].
    p_row = haghpanah2013_parameters(table6_operating(smoke["case"]["P_L"]))
    p, _ = apply_departures(p_row, call_sandbox(IP_SANDBOX, :config_departures, smoke))
    c, e = p.column, p.energy
    ncells = smoke["numerics"]["ncells"]
    v = smoke["feed_node"]["flow_factor"] * p.operating.v_feed
    root = mktempdir()
    directory = withenv(() -> call_sandbox(IP_SANDBOX, :main, nr_session_copy(smoke; changes = ("cell.energy_series" => true,))), "RESULTS_ROOT" => root)
    lines = readlines(joinpath(directory, "evaluations.csv"))
    header = split(first(lines), ',')
    evaluations = [Dict(zip(header, split(line, ','))) for line in lines[2:end]]
    @test length(evaluations) == 2
    for r in evaluations
        k, frozen = r["evaluation"], r["frozen"] == "true"
        path = joinpath(directory, "iter$(k)_energy_series.csv")
        @test isfile(path)
        @test split(first(readlines(path)), ',') == IP_SERIES_HEADER
        series = ip_series(directory, "iter$(k)_", frozen)
        row = call_sandbox(IP_SANDBOX, :steady_row, joinpath(directory, "iter$(k)_performance.csv"), frozen)
        @test series.cycle == round(Int, row["cycle"])
        # RF4 (f), decision 1a: the file holds the steady cycle's series and no other cycle's.
        @test ip_series_cycles(path) == [round(Int, row["cycle"])]
        @test Set(series.step) == Set(["press", "ads", "bd", "evac"])
        # RF4 (a): a write/read consistency check, the same functions on round-tripped vectors.
        @test ip_step_energies(series, e) === ip_performance_energies(row)
        # Both device ports on every row; the face pressure of each valve step is its port's.
        @test all(x -> isfinite(x) && x > 0, series.P_inlet_port_Pa) && all(x -> isfinite(x) && x > 0, series.P_outlet_port_Pa)
        for (i, step) in enumerate(series.step)
            step == "press" && @test series.P_Pa[i] === series.P_inlet_port_Pa[i]
            step in ("bd", "evac") && @test series.P_Pa[i] === series.P_outlet_port_Pa[i]
        end
        # RF4 (b): the adsorption rows are ε A v_feed at the node and the inlet face pressure
        # of the row's own P_1 (Eq. (36)); P_1 is written on ads rows only.
        ads = findall(==("ads"), series.step)
        @test !isempty(ads)
        @test all(i -> series.Q_m3_s[i] === c.ε * CO2CaptureAdsorptionModels.A(c) * v, ads)
        @test all(i -> !ismissing(series.P_1_Pa[i]) && isfinite(series.P_1_Pa[i]) && series.P_1_Pa[i] > 0, ads)
        @test all(i -> series.P_Pa[i] === inlet_face_pressure(series.P_1_Pa[i], v, ncells, c), ads)
        @test all(i -> ismissing(series.P_1_Pa[i]), setdiff(eachindex(series.step), ads))
    end
    # With energy_series = false, no series file.
    off_root = mktempdir()
    off = withenv(() -> call_sandbox(IP_SANDBOX, :main, nr_session_copy(smoke; changes = ("cell.energy_series" => false,))), "RESULTS_ROOT" => off_root)
    @test !any(name -> endswith(name, "energy_series.csv"), readdir(off))
end

"""
    ip_fabricated_series(cycles::AbstractVector{<:Integer}, last_cycle::Integer) -> String

A fabricated run directory (named as a run ID) with `iter1_energy_series.csv` holding one
row per step for each of `cycles`, with binary-fraction values that depend on the cycle c
(Q = 2^-(c + 1) m3 s-1, P and the inlet port 2^16 (c + 1) Pa, the outlet port P/4, dt
1/4 s, P_1 = P/2 on the ads row only), and `iter1_performance.csv` with the cycles 0 to
`last_cycle`; return it.
"""
function ip_fabricated_series(cycles::AbstractVector{<:Integer}, last_cycle::Integer)
    directory = mkpath(joinpath(mktempdir(), "iso_purity_cell_20270101T000000.000Z_abc1234"))
    lines = [join(IP_SERIES_HEADER, ',')]
    for cycle in cycles, step in ("press", "ads", "bd", "evac")
        P = 65536.0 * (cycle + 1)
        P_1 = step == "ads" ? repr(P / 2) : ""
        push!(lines, join([cycle, step, repr(0.5^(cycle + 1)), repr(P), repr(P), repr(P / 4), repr(0.25), P_1], ','))
    end
    write(joinpath(directory, "iter1_energy_series.csv"), join(lines, '\n') * "\n")
    write(joinpath(directory, "iter1_performance.csv"), "cycle,purity\n" * join("$c,0.5\n" for c in 0:last_cycle))
    return directory
end

@testset "RF4 (c): the reader takes the series of the cycle steady_row takes: cycle 0 unless frozen, else the last fallback cycle; a series without that cycle is refused, naming the run ID and the cycle [question 14 (b); experiments/iso_purity_cell.jl:126-132]" begin
    directory = ip_fabricated_series([0, 13], 13)
    run_id = basename(directory)
    unfrozen = ip_series(directory, "iter1_", false)
    @test unfrozen.cycle == 0
    @test unfrozen.step == ["press", "ads", "bd", "evac"]
    @test unfrozen.Q_m3_s == fill(0.5, 4) && unfrozen.P_Pa == fill(65536.0, 4) && unfrozen.dt_s == fill(0.25, 4)
    @test unfrozen.P_inlet_port_Pa == fill(65536.0, 4) && unfrozen.P_outlet_port_Pa == fill(16384.0, 4)
    @test isequal(unfrozen.P_1_Pa, [missing, 32768.0, missing, missing])
    frozen = ip_series(directory, "iter1_", true)
    @test frozen.cycle == 13
    @test frozen.Q_m3_s == fill(0.5^14, 4) && frozen.P_Pa == fill(65536.0 * 14, 4)
    @test isequal(frozen.P_1_Pa, [missing, 65536.0 * 7, missing, missing])
    for (cycles, last_cycle, frozen_flag, missing_cycle) in (([0, 12], 13, true, 13), ([13], 13, false, 0))
        incomplete = ip_fabricated_series(cycles, last_cycle)
        caught = try
            ip_series(incomplete, "iter1_", frozen_flag)
            nothing
        catch error
            error
        end
        @test caught isa ArgumentError
        @test caught isa ArgumentError && occursin(basename(incomplete), caught.msg) && occursin("cycle $missing_cycle", caught.msg)
    end
    @test run_id == "iso_purity_cell_20270101T000000.000Z_abc1234"
end

@testset "RF4 (a), (c): the reader's ENERGY_SERIES_COLUMNS (experiments/common/energy_series.jl) equals the writer's ENERGY_SERIES_HEADER (experiments/common/newton_route.jl), both the amended header [decision 8]" begin
    @test sandbox_global(ip_energy_series(), :ENERGY_SERIES_COLUMNS) == sandbox_global(IP_SANDBOX, :ENERGY_SERIES_HEADER)
    @test sandbox_global(IP_SANDBOX, :ENERGY_SERIES_HEADER) == IP_SERIES_HEADER
end

@testset "RF4 (e): CELL_ENTRIES gains only energy_series; it is optional (false when absent), a non-Bool value is refused naming it, and an unknown [cell] entry is still refused [IP-S precedent; decision 2 (a)]" begin
    entries = sandbox_global(IP_SANDBOX, :CELL_ENTRIES)
    @test length(entries) == length(IP_CELL_ENTRIES_BEFORE) + 1
    @test Set(entries) == Set([IP_CELL_ENTRIES_BEFORE; "energy_series"])
    config = TOML.parsefile(IP_SMOKE)
    settings = (c::AbstractDict) -> call_sandbox(IP_SANDBOX, :cell_settings, c)
    @test settings(config).energy_series === false
    for value in (true, false)
        copy = deepcopy(config)
        copy["cell"]["energy_series"] = value
        @test settings(copy).energy_series === value
    end
    for value in ("true", 1, 0.0)
        copy = deepcopy(config)
        copy["cell"]["energy_series"] = value
        caught = try
            settings(copy)
            nothing
        catch error
            error
        end
        @test caught isa ArgumentError && occursin("energy_series", caught.msg) && occursin(repr(value), caught.msg)
    end
    copy = deepcopy(config)
    copy["cell"]["extra"] = true
    @test_throws ArgumentError settings(copy)
end

@testset "RF4 (f): on EB20 (c)'s frozen fixture the series written by newton_route's energy_series role is the last fallback cycle's, the steady row's, and no other cycle's, its step energies equal that row's bitwise; on the same config unfrozen, on a fresh process, it is cycle 0's only [question 14 (b); EB20 (c); decisions 1a, 8]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    sandbox = eb20_script_sandbox()
    @test sandbox !== nothing
    defaults = sandbox_global(sandbox, :NEWTON_OUTPUTS)
    # Without the role, no series: the default outputs have none. That no file is written
    # on this fixture without the role is asserted in EB20 (c) (test/haghpanah2013/smoke.jl).
    @test !haskey(defaults, :energy_series)
    config = smoke_session_config(joinpath(repository, "experiments", "configs", "css_cycle_smoke.toml"))
    settings = call_sandbox(sandbox, :css_cycle_settings, TOML.parsefile(config))
    p = haghpanah2013_parameters()
    process = cycle_process(
        p; ncells = settings.ncells, max_dt = settings.max_dt, first_dt = settings.first_dt,
        keep_step_pattern = settings.keep_step_pattern,
    )
    outputs = merge(defaults, (; energy_series = "energy_series.csv"))
    root = mktempdir()
    # max_nonlinear_iterations = 6 freezes Newton's steps on this fixture (EB20 (c)).
    summary = withenv("RESULTS_ROOT" => root) do
        run = start_run("css_cycle", config)
        Base.invokelatest(
            sandbox_global(sandbox, :newton_route), run, process, p, settings;
            solver_options = (; max_nonlinear_iterations = 6), outputs,
        )
    end
    directory = only(readdir(root; join = true))
    @test summary.frozen
    performance = joinpath(directory, "performance.csv")
    last_cycle = parse(Int, first(split(last(readlines(performance)), ',')))
    @test last_cycle > 0
    # The fallback cycles follow cycle 0 and the 2C confirmation cycles.
    @test last_cycle > 2 * settings.css.confirm_cycles
    series = ip_series(directory, "", true)
    @test series.cycle == last_cycle
    row = call_sandbox(IP_SANDBOX, :steady_row, performance, true)
    @test ip_step_energies(series, p.energy) === ip_performance_energies(row)
    # Decision 1a: no series for cycle 0, the confirmation cycles or earlier fallback cycles.
    @test ip_series_cycles(joinpath(directory, "energy_series.csv")) == [last_cycle]

    # The same config at the solver defaults is not frozen: the series is cycle 0's only,
    # and its step energies equal row 0's bitwise. It runs on a process of its own, built as
    # the first, since Jutul mutates a process's model per simulator.
    unfrozen_process = cycle_process(
        p; ncells = settings.ncells, max_dt = settings.max_dt, first_dt = settings.first_dt,
        keep_step_pattern = settings.keep_step_pattern,
    )
    unfrozen_root = mktempdir()
    unfrozen = withenv("RESULTS_ROOT" => unfrozen_root) do
        run = start_run("css_cycle", config)
        Base.invokelatest(sandbox_global(sandbox, :newton_route), run, unfrozen_process, p, settings; outputs)
    end
    unfrozen_directory = only(readdir(unfrozen_root; join = true))
    # Else the fixture gives no unfrozen case and the assertions below do not test one.
    @test !unfrozen.frozen
    unfrozen_performance = joinpath(unfrozen_directory, "performance.csv")
    @test parse(Int, first(split(last(readlines(unfrozen_performance)), ','))) == 2 * settings.css.confirm_cycles
    @test ip_series_cycles(joinpath(unfrozen_directory, "energy_series.csv")) == [0]
    unfrozen_series = ip_series(unfrozen_directory, "", false)
    unfrozen_row = call_sandbox(IP_SANDBOX, :steady_row, unfrozen_performance, false)
    @test unfrozen_series.cycle == 0 == round(Int, unfrozen_row["cycle"])
    @test ip_step_energies(unfrozen_series, p.energy) === ip_performance_energies(unfrozen_row)
end

@testset "RF4 (f): cycle_performance without the series keyword equals cycle_performance with series = energy_step_series of the same arguments, bitwise, on EB20 (c)'s fixture config [decision 8; experiments/common/haghpanah2013.jl cycle_performance]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    sandbox = eb20_script_sandbox()
    @test sandbox !== nothing
    config = smoke_session_config(joinpath(repository, "experiments", "configs", "css_cycle_smoke.toml"))
    settings = call_sandbox(sandbox, :css_cycle_settings, TOML.parsefile(config))
    p = haghpanah2013_parameters()
    # A process of its own (Jutul mutates a process's model per simulator), one cycle.
    process = cycle_process(
        p; ncells = settings.ncells, max_dt = settings.max_dt, first_dt = settings.first_dt,
        keep_step_pattern = settings.keep_step_pattern,
    )
    result = Mocca.simulate(process)
    performance = sandbox_global(IP_SANDBOX, :cycle_performance)
    series = call_sandbox(IP_SANDBOX, :energy_step_series, result, process, p, settings.ncells)
    by_default = Base.invokelatest(performance, result, process, p, settings.ncells)
    given = Base.invokelatest(performance, result, process, p, settings.ncells; series)
    @test length(by_default) == length(given) == length(sandbox_global(IP_SANDBOX, :PERFORMANCE_HEADER))
    @test reinterpret(UInt64, by_default) == reinterpret(UInt64, given)
end
