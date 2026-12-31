# Tests CL64, CL65 (the recorded columns), CL66 (the run's reference v_feed) and CL67 of the
# baseline rung (docs/plans/mpc-closed-loop-harness.md, amendment 3 of 2026-12-30, with the
# changes and details of 2026-12-31): `[rung] kind = "baseline"` in experiments/closed_loop.jl,
# its config reader, its cycles through `harness_cycle` and its smoke run, on the N = 10
# plant of experiments/configs/closed_loop_smoke.toml with a hand map written as a snapshot
# pair under mktempdir(). Runs write only under temporary results roots (RESULTS_ROOT).
# Expected values: the smoke config's times and feed, the hand map's values through
# `map_lookup` (tested by IP6) and its levels.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(cl_config) || include("closed_loop_helpers.jl")
@isdefined(bl_map_csv) || include("baseline_helpers.jl")

if !@isdefined(CB_LEVELS)
    # The smoke map: one cell around the base feed (y_feed 0.15, flow factor 1 at the base
    # v_feed of 1 m/s), t_ads within the smoke bounds [10, 20] s and above t_solve 4 s, P_I
    # within [15, 30] kPa and away from the nominal 20 kPa, so that the plans differ.
    const CB_T_ADS = [14.0 16.0; 15.0 17.0]
    const CB_P_I = [24000.0 26000.0; 25000.0 27000.0]
    const CB_LEVELS = [2 3; 4 6]
end

"""
    cb_snapshot(; v_feed_reference::Real = 1.0, t2_pending::Bool = false) -> NamedTuple{(:map, :levels)}

The smoke map's snapshot pair (`bl_snapshot_pair`) with the given reference v_feed (m s⁻¹).
"""
function cb_snapshot(; v_feed_reference::Real = 1.0, t2_pending::Bool = false)
    return bl_snapshot_pair(; map_text = bl_map_csv(BL_Y, BL_F, CB_T_ADS, CB_P_I; t2_pending), levels = CB_LEVELS, v_feed_reference)
end

"""
    cb_config(change::Function = (parsed::AbstractDict) -> nothing; snapshot::NamedTuple = cb_snapshot()) -> String

The smoke config as the baseline rung with `[baseline]` naming `snapshot`, at target t2,
then changed by `change(parsed)`.
"""
function cb_config(change::Function = (parsed::AbstractDict) -> nothing; snapshot::NamedTuple = cb_snapshot())
    return cl_config() do parsed
        parsed["rung"]["kind"] = "baseline"
        parsed["baseline"] = Dict{String, Any}("map" => snapshot.map, "levels" => snapshot.levels, "target" => "t2")
        change(parsed)
    end
end

"""
    cb_refusal(config::AbstractString) -> NamedTuple{(:error, :written)}

The script's `main(config)` under a new temporary results root: the error it threw
(`nothing` if none) and whether anything was written to the root.
"""
function cb_refusal(config::AbstractString)
    root = mktempdir()
    error = try
        cl_main(config, root)
        nothing
    catch e
        e
    end
    return (; error, written = !isempty(readdir(root)))
end

"""
    cb_expected_plan() -> CycleDecision

The hand map's t2 decision at the smoke feed (y_feed 0.15, flow factor 1).
"""
function cb_expected_plan()
    snapshot = cb_snapshot()
    lookup = map_lookup(read_uss_snapshot(snapshot.map, snapshot.levels).uss_map, 0.15, 1.0; target = "t2")
    return CycleDecision(lookup.t_ads, lookup.P_I)
end

@testset "CL67: the baseline rung takes effect at the fixed tau + t_solve; a config giving it [timing] delay drawn, modelled or measured is refused before any run directory, naming the delay and the rung [harness plan amendment 3, change 8 (A)]" begin
    for delay in ("drawn", "modelled", "measured")
        @testset "$delay" begin
            refused = cb_refusal(cb_config((parsed::AbstractDict) -> parsed["timing"]["delay"] = delay))
            @test refused.error isa ArgumentError
            @test refused.error isa ArgumentError && occursin("delay", refused.error.msg) &&
                occursin(delay, refused.error.msg) && occursin("baseline", refused.error.msg)
            @test !refused.written
        end
    end
    # "fixed" and an absent entry are accepted: one decision point at tau = 0, effect at t_solve.
    for change in ((parsed::AbstractDict) -> parsed["timing"]["delay"] = "fixed", (parsed::AbstractDict) -> nothing)
        settings = call_sandbox(shared_sandbox(CL_SCRIPT), :closed_loop_settings, TOML.parsefile(cb_config(change)))
        @test settings.rung === :baseline
        @test (settings.timing.points, settings.timing.start, settings.timing.t_solve) == (:single, 0.0, 4.0)
        @test settings.delay_model === nothing
        @test settings.baseline isa BaselinePolicy
    end
end

@testset "CL66 (e) and CL62 (pending): the run is refused before any run directory if the controller's operating v_feed is not the snapshot's reference, naming both in m/s, or if t2 is pending; [baseline] is required with the rung and refused with another [harness plan amendment 3, detail 9 (b), design 1]" begin
    refused = cb_refusal(cb_config(; snapshot = cb_snapshot(; v_feed_reference = 1.25)))
    @test refused.error isa ArgumentError && occursin("1.25", refused.error.msg) && occursin("1.0", refused.error.msg) &&
        occursin("v_feed", refused.error.msg)
    @test !refused.written
    # An operating departure of v_feed moves the controller's v_feed off the reference.
    refused = cb_refusal(cb_config((parsed::AbstractDict) -> parsed["departures"]["operating"] = Dict{String, Any}("v_feed" => 1.25)))
    @test refused.error isa ArgumentError && occursin("1.25", refused.error.msg) && occursin("v_feed", refused.error.msg)
    @test !refused.written
    refused = cb_refusal(cb_config(; snapshot = cb_snapshot(; t2_pending = true)))
    @test refused.error isa ArgumentError && occursin("pending", refused.error.msg)
    @test !refused.written
    refused = cb_refusal(cb_config((parsed::AbstractDict) -> delete!(parsed, "baseline")))
    @test refused.error isa ArgumentError && occursin("[baseline]", refused.error.msg)
    @test !refused.written
    refused = cb_refusal(cb_config((parsed::AbstractDict) -> parsed["rung"]["kind"] = "replanning"))
    @test refused.error isa ArgumentError && occursin("[baseline]", refused.error.msg)
    @test !refused.written
end

@testset "CL64: one lookup per cycle at tau = 0, its plan in force from tau + t_solve with the segments before it under the previous cycle's plan (the nominal decision in the first cycle), no other decision point [harness plan amendment 3, design 1-2; rule 0]" begin
    sandbox = shared_sandbox(CL_SCRIPT)
    settings = call_sandbox(sandbox, :closed_loop_settings, TOML.parsefile(cb_config()))
    training = settings.training
    model = call_sandbox(sandbox_global(sandbox, :TRAINING), :training_model, training)
    trajectory = constant_feed(nominal_feed(training.p))
    policy = settings.baseline
    expected = cb_expected_plan()
    nominal = CycleDecision(training.p.operating.t_ads, training.p.operating.P_I)
    t_solve = settings.timing.t_solve
    state, position, policy_state, t_run = initial_plant_state(model), CyclePosition(1, :press, 0.0), initial_baseline_state(policy), 0.0
    initials = CycleDecision{Float64}[]
    for k in 1:2
        state, next, policy_state, record = Base.invokelatest(
            sandbox_global(sandbox, :harness_cycle), settings, model, state, position, policy, policy_state; feed = trajectory, t_run,
        )
        policy_state = end_cycle(policy, policy_state, record, next)
        push!(initials, record.initial)
        @test length(record.plans) == 1
        @test only(record.plans).tau == 0.0
        @test only(record.plans).status === :accepted
        @test only(record.plans).plan == expected
        @test record.source == 1
        @test record.decision == expected
        ads = filter(s -> s.step === :ads, record.segments)
        @test any(s -> s.t_end == t_solve, ads)
        @test all(s -> s.decision == record.initial, filter(s -> s.t_end <= t_solve, ads))
        @test all(s -> s.decision == expected, filter(s -> s.t_start >= t_solve, ads))
        @test length(policy_state.lookups) == k
        position, t_run = next, record.t_run_end
    end
    # The first cycle starts under the nominal decision, the second under the first's plan.
    @test initials == [nominal, expected]
end

@testset "CL64 (outputs) and CL65 (columns): the baseline smoke run writes one decisions.csv row per cycle at tau = 0 with the plan, the feed, clamped and the cell's level span; builds no controller model or pool; the lookup's time in decision_timing.csv; the four columns empty for the re-planning rung [harness plan amendment 3, designs 1, 6; details 9 (a), (c)]" begin
    config = cb_config((parsed::AbstractDict) -> parsed["run"]["cycles"] = 3)
    run = cl_main(config, mktempdir())
    expected = cb_expected_plan()
    files = readdir(run)
    # No controller model, Newton start or pool outputs.
    @test !any(f -> startswith(f, "controller_"), files)
    rows = cl_rows(joinpath(run, "decisions.csv"))
    @test length(rows) == 3
    @test [r["cycle"] for r in rows] == ["1", "2", "3"]
    for r in rows
        @test (r["point"], r["tau_s"], r["status"]) == ("1", "0.0", "accepted")
        @test parse(Float64, r["plan_t_ads_s"]) == expected.t_ads
        @test parse(Float64, r["plan_P_I_Pa"]) == expected.P_I
        @test parse(Float64, r["d_s"]) == 4.0
        @test r["candidates"] == "0"
        @test r["causal"] == "true"
        @test (r["y_feed_hat"], r["flow_factor_hat"]) == ("0.15", "1.0")
        @test r["clamped"] == "false"
        # The one cell's corners are on levels 2, 3, 4 and 6.
        @test r["map_P_I_level_span"] == "4"
    end
    @test isempty(cl_rows(joinpath(run, "candidates.csv")))
    @test isempty(cl_rows(joinpath(run, "estimates.csv")))
    @test isempty(cl_rows(joinpath(run, "cycle_end_timing.csv")))
    @test isempty(cl_rows(joinpath(run, "block_timing.csv")))
    timing = cl_rows(joinpath(run, "decision_timing.csv"))
    @test length(timing) == 3
    @test all(r -> parse(Float64, r["search_s"]) >= 0 && r["input_s"] == r["estimate_s"] == r["span_s"] == "", timing)
    cycles = cl_rows(joinpath(run, "cycles.csv"))
    @test all(r -> parse(Float64, r["t_ads_s"]) == expected.t_ads && parse(Float64, r["P_I_Pa"]) == expected.P_I, cycles)
    # The re-planning rung's rows: the four columns present and empty.
    replanning = haskey(CL_RUNS, "smoke") ? CL_RUNS["smoke"].first : cl_main(cl_config((parsed::AbstractDict) -> nothing), mktempdir())
    other = cl_rows(joinpath(replanning, "decisions.csv"))
    @test !isempty(other)
    @test all(r -> all(c -> get(r, c, nothing) == "", ("y_feed_hat", "flow_factor_hat", "clamped", "map_P_I_level_span")), other)
end
