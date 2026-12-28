# Tests UF34, UF46, UF37 and UF41 of docs/plans/mpc-ukf-filter.md, Sec. 4 (the UKF gate's
# noise, PR 1; test list approved by the user on 2026-12-28): the noise script
# experiments/ukf_noise.jl on smoke runs made in temporary results roots (test/ukf_noise_helpers.jl):
# a closed-loop run of ukf_noise/smoke_closed_loop.toml (NoCorrection) from the plant's
# Newton start (N = 10 plant, N = 5 controller; the source of the start profiles) and three
# mpc_training smoke runs (N = 10) of the plants of experiments/configs/ukf_noise/. The
# closed-loop script is changed by this PR to write the plant's start state,
# plant_start.bin (UF46, open point 5 (a)). Nothing in the repository changes.
#
# Interfaces these tests fix, in the sandbox of ukf_noise.jl:
# - `controller_start(directory::AbstractString, ncells::Integer) -> BedState`: the bed of
#   the run's controller_start.bin, read exactly (UF34; decision 2 of 28 Dec 2026 (a));
# - `start_profile(path::AbstractString, ncells::Integer) -> BedState`: the evacuation-end
#   rows of the last cycle of a step-end profiles file (Newton route), T_w filled with T
#   (open point 5), refused unless they are `ncells` rows with strictly increasing Z;
# - `regenerated_feed(config::AbstractDict) -> FeedTrajectory`: the training run's feed,
#   `training_feed` of its settings and feed stream;
# - `interval_pieces(trajectory, t_run, position, decision, operating, dt) -> (; pieces,
#   stops)`: the input pieces from `position` (run time `t_run`, s) to the end of the step
#   that holds position + dt, cut at the hold starts of `trajectory` (each piece's feed the
#   one in force at its start), and the one stop at position + dt (the update time);
# - `interval_ends`: the plant side the saved state itself advanced on the plant model
#   through `input_segments(plant, …, stops)` up to the stop, then `restrict_state`; the
#   controller side `sigma_point_job` on `to_unconstrained(restrict_state(saved state))`
#   through the controller's segments up to the stop;
# - `main(config_path)` writes `UN_OUTPUTS`; noise.toml holds `[P0] blocks`, `[R_v_rate]
#   measured` and `fallback` (five blocks), `[R_n] signals` and `values`; runs.csv the pool
#   with `run_id`, `plant`, `level`, `used`, `reason`; q_samples.csv a `run_id`, `step` and
#   per-block second moment `moment_<block>` per sample; q.csv and q_by_step.csv the rate
#   per block, overall and per step.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: input_segments, advance_segments, sigma_point_job, mocca_state
using Mocca: Mocca
using Test
using TOML

@isdefined(un_sandbox) || include("ukf_noise_helpers.jl")

"""
    un_same(a::BedState, b::BedState) -> Bool

Whether the two beds are equal bit for bit in every field.
"""
un_same(a::BedState, b::BedState) = all(isequal(getfield(a, f), getfield(b, f)) for f in (:P, :y, :q, :T, :T_w))

"""
    un_saved_state(directory::AbstractString, cycle::Integer, label::AbstractString, ncells::Integer) -> NamedTuple

The first saved state of `label` in `cycle` of a training run and its points.csv row:
`(; state, row)`.
"""
function un_saved_state(directory::AbstractString, cycle::Integer, label::AbstractString, ncells::Integer)
    index = only(r for r in un_rows(joinpath(directory, "states_index.csv")) if r["cycle"] == string(cycle) && r["label"] == label)
    row = only(r for r in un_rows(joinpath(directory, "points.csv")) if r["cycle"] == string(cycle) && r["point"] == index["point"])
    state = read_state(joinpath(directory, index["file"]), parse(Int, index["record"]), ncells)
    return (; state, row)
end

@testset "UF34: P0's controller start is controller_start.bin's bed, read exactly [filter plan UF34; decision 2 of 28 Dec 2026 (a)]" begin
    source = un_source_run()
    start = read_state(joinpath(source, "controller_start.bin"), 1, 5)
    @test un_same(un_call(:controller_start, source, 5), start.bed)

    @testset "a source run without controller_start.bin is refused, naming the file" begin
        empty = mktempdir()
        message = try
            un_call(:controller_start, empty, 5)
            ""
        catch caught
            caught isa ArgumentError || rethrow()
            sprint(showerror, caught)
        end
        @test occursin("controller_start.bin", message)
    end
end

@testset "UF46: the plant's start row, the evacuation end of the last profile cycle, is the start state written as plant_start.bin within the recorded cycle changes of the scheduled confirmation cycles [filter plan UF46; decision 2 of 28 Dec 2026 (a); D034]" begin
    source = un_source_run()
    @test isfile(joinpath(source, "plant_start.bin"))
    if isfile(joinpath(source, "plant_start.bin"))
        start = read_state(joinpath(source, "plant_start.bin"), 1, 10)
        profile = un_call(:start_profile, joinpath(source, "css_step_end_profiles.csv"), 10)
        css = un_rows(joinpath(source, "css.csv"))
        steady = only(r for r in css if r["phase"] == "steady")
        # The last profile cycle is the last scheduled confirmation cycle only without the fallback cycles.
        @test steady["fallback"] == "none"
        changes = [parse(Float64, r["cycle_change"]) for r in css if r["phase"] == "confirm_scheduled"]
        @test !isempty(changes)
        # The row is the start advanced by these cycles, so (triangle inequality in Mocca's scaled
        # change) within their sum; ×2 covers the drift of Mocca's per-cycle scale, itself of that order.
        tolerance = 2 * sum(changes)
        model = un_model(10)
        row = PlantState(BedState{Float64}(profile.P, profile.y, profile.q, profile.T, start.bed.T_w), start.devices)
        change = Mocca.cycle_change(
            model.process.model, mocca_state(model.process, start, 10), mocca_state(model.process, row, 10),
        )
        @test change <= tolerance
        @test profile.T_w == profile.T
    end

    @testset "the profile rows are checked: a cycle written twice, or another cell count, is refused naming the file" begin
        lines = readlines(joinpath(source, "css_step_end_profiles.csv"))
        header, rows = lines[1], filter(!isempty, lines[2:end])
        last_cycle = maximum(parse(Int, first(split(r, ','))) for r in rows)
        evac = filter(r -> startswith(r, "$last_cycle,evac,"), rows)
        @test length(evac) == 10
        doubled = joinpath(mktempdir(), "doubled.csv")
        write(doubled, join([header; rows; evac], '\n') * "\n")
        message = try
            un_call(:start_profile, doubled, 10)
            ""
        catch caught
            caught isa ArgumentError || rethrow()
            sprint(showerror, caught)
        end
        @test occursin("doubled.csv", message)
        message = try
            un_call(:start_profile, joinpath(source, "css_step_end_profiles.csv"), 11)
            ""
        catch caught
            caught isa ArgumentError || rethrow()
            sprint(showerror, caught)
        end
        @test occursin("expected 11", message)
    end
end

@testset "UF37: the interval is the one the filter sees: the plant end and the controller end equal, bitwise, a step-by-step build from public functions; the regenerated feed equals feed.csv [filter plan UF37; decision 2; filter plan Sec. 2, Process model; D012]" begin
    run = un_training_run(:ukf_noise_smoke_severe_a)
    source = un_source_run()
    loop = shared_sandbox(CL_SCRIPT)
    training = sandbox_global(loop, :TRAINING)
    config = TOML.parsefile(joinpath(run, "config.toml"))
    settings = Base.invokelatest(sandbox_global(training, :mpc_training_settings), config)
    streams = Base.invokelatest(sandbox_global(training, :training_streams), config)
    trajectory = Base.invokelatest(sandbox_global(training, :training_feed), settings, streams.feed)

    @testset "the regenerated feed equals feed.csv as written (shortest exact form)" begin
        regenerated = un_call(:regenerated_feed, config)
        @test regenerated.t == trajectory.t && regenerated.y_feed == trajectory.y_feed
        @test regenerated.flow_factor == trajectory.flow_factor && regenerated.v_0 == trajectory.v_0
        rows = un_rows(joinpath(run, "feed.csv"))
        @test !isempty(rows)
        for row in rows
            h = findfirst(==(parse(Float64, row["t_run_s"])), trajectory.t)
            @test h !== nothing
            h === nothing && continue
            @test row["t_run_s"] == string(trajectory.t[h])
            @test row["y_feed"] == string(trajectory.y_feed[h])
            @test row["flow_factor"] == string(trajectory.flow_factor[h])
        end
    end

    # The sample: the adsorption start of cycle 2 (after the warm-up), on both step grids.
    (; state, row) = un_saved_state(run, 2, "ads_start", 10)
    position = CyclePosition(2, Symbol(row["step"]), parse(Float64, row["elapsed_s"]))
    @test position.step === :ads && position.elapsed == 0.0
    t_run = parse(Float64, row["t_run_s"])
    cycle = only(r for r in un_rows(joinpath(run, "cycles.csv")) if r["cycle"] == "2")
    decision = CycleDecision(parse(Float64, cycle["t_ads_committed_s"]), parse(Float64, cycle["P_I_committed_Pa"]))
    dt = un_smoke_interval()
    @test dt < decision.t_ads

    # The test's own pieces: adsorption from 0 to its end under the decision, cut at the
    # hold starts inside it, each piece's feed the one in force at its start; one stop at dt.
    D = decision.t_ads
    cuts = sort!([h - t_run for h in trajectory.t if t_run < h < t_run + D])
    bounds = [0.0; cuts; D]
    pieces = [InputPiece{Float64}(:ads, bounds[i], bounds[i + 1], decision, feed_at(trajectory, t_run + bounds[i])) for i in 1:(length(bounds) - 1)]
    stops = [(:ads, dt)]

    loop_settings = call_sandbox(loop, :closed_loop_settings, TOML.parsefile(joinpath(source, "config.toml")))
    fresh = () -> (Base.invokelatest(sandbox_global(training, :training_model), settings), call_sandbox(loop, :controller_model, loop_settings))
    plant_model, controller_model = fresh()
    up_to = (segments::AbstractVector) -> segments[1:findfirst(s -> s[2].step === :ads && s[1] == dt, segments)]
    plant_segments = up_to(input_segments(plant_model, position, pieces, stops))
    plant_end, _, _ = advance_segments(plant_model, state, position, plant_segments)
    expected_plant = restrict_state(controller_model, plant_end).bed
    controller_segments = up_to(input_segments(controller_model, position, pieces, stops))
    z0 = to_unconstrained(restrict_state(controller_model, state).bed)
    expected_controller = sigma_point_job(controller_model, 1, z0, position, controller_segments, nothing).state.bed

    planned = un_call(:interval_pieces, trajectory, t_run, position, decision, settings.p.operating, dt)
    @test length(planned.pieces) == length(pieces)
    @test all(
        (a.step, a.t_start, a.t_end, a.decision.t_ads, a.decision.P_I, a.feed.y_feed, a.feed.v_feed) ==
            (b.step, b.t_start, b.t_end, b.decision.t_ads, b.decision.P_I, b.feed.y_feed, b.feed.v_feed) for (a, b) in zip(planned.pieces, pieces)
    )
    @test planned.stops == stops
    plant_model_2, controller_model_2 = fresh()
    ends = un_call(:interval_ends, plant_model_2, controller_model_2, state, position, pieces, stops)
    @test un_same(ends.plant, expected_plant)
    @test un_same(ends.controller, expected_controller)
    # The two sides differ (mismatch draw severe_a against the nominal controller), so a
    # swapped or shared side would not pass.
    @test !un_same(ends.plant, ends.controller)
end

@testset "UF41: the noise script's smoke run writes every output, byte-identical in a second root but for timing and provenance, repository unchanged; P0 traceable to the source run; with level = mild and another exclusion list it uses only the mild runs (January's per-level Q) [filter plan UF41; experiment rules; January reuse]" begin
    repository = UN_ROOT
    before = smoke_repository_files(repository)
    config = un_smoke_config(identity)
    first_run = un_main(UN_SCRIPT, config, un_smoke_root())
    second_run = un_main(UN_SCRIPT, config, un_smoke_root())
    mild_config = un_smoke_config() do parsed
        parsed["training"]["level"] = "mild"
        parsed["training"]["exclude_draws_of"] = String[]
    end
    mild_run = un_main(UN_SCRIPT, mild_config, un_smoke_root())
    @test smoke_repository_files(repository) == before

    for file in UN_OUTPUTS
        @test isfile(joinpath(first_run, file))
    end
    for file in readdir(first_run)
        file in UN_TIMED_OUTPUTS && continue
        @test read(joinpath(first_run, file)) == read(joinpath(second_run, file))
    end
    @test sort(readdir(first_run)) == sort(readdir(second_run))

    noise = TOML.parsefile(joinpath(first_run, "noise.toml"))
    @test length(noise["P0"]["blocks"]) == 6
    @test length(noise["R_v_rate"]["measured"]) == 6
    @test length(noise["R_v_rate"]["fallback"]) == 5
    @test occursin("not given", noise["R_v_rate"]["fallback_T_w"])
    @test noise["interval_s"] == un_smoke_interval()
    @test noise["closed_loop_config"] == TOML.parsefile(UN_SMOKE)["closed_loop_config"]

    @testset "q.csv and q_by_step.csv agree with the per-sample second moments of q_samples.csv" begin
        samples = un_rows(joinpath(first_run, "q_samples.csv"))
        names = ["log_P", "logit_y_CO2", "log_q_CO2", "log_q_N2", "T", "T_w"]
        moment = (s::AbstractDict, k::Integer) -> parse(Float64, s["moment_" * names[k]])
        dt = un_smoke_interval()
        N = 5
        # The script sums over the n samples × N cells in another order and the per-sample
        # moments are means over N: within (n N + 4) roundings, relative (non-negative terms).
        bound = (n::Integer) -> (n * N + 4) * eps()
        overall = Dict(parse(Int, r["block"]) => parse(Float64, r["rate_per_s"]) for r in un_rows(joinpath(first_run, "q.csv")))
        for k in 1:6
            expected = sum(moment(s, k) for s in samples) / length(samples) / dt
            @test isapprox(overall[k], expected; rtol = bound(length(samples)))
        end
        by_step = un_rows(joinpath(first_run, "q_by_step.csv"))
        steps = unique(s["step"] for s in samples)
        @test sort(unique(r["step"] for r in by_step)) == sort(steps)
        for row in by_step
            chosen = filter(s -> s["step"] == row["step"], samples)
            k = parse(Int, row["block"])
            @test parse(Int, row["samples"]) == length(chosen)
            expected = sum(moment(s, k) for s in chosen) / length(chosen) / dt
            @test isapprox(parse(Float64, row["rate_per_s"]), expected; rtol = bound(length(chosen)))
        end
    end
    @test length(noise["R_n"]["values"]) == length(noise["R_n"]["signals"])

    @testset "P0 traceable: the blocks of p0_blocks on the source run's plant start profile and controller_start.bin; R_n over the smoke set's filter signals" begin
        source = un_source_run()
        loop_settings = call_sandbox(shared_sandbox(CL_SCRIPT), :closed_loop_settings, TOML.parsefile(joinpath(source, "config.toml")))
        controller_model = call_sandbox(shared_sandbox(CL_SCRIPT), :controller_model, loop_settings)
        # The smoke config's fractions of L (T 0.25, 0.5, 0.75; P 0 and 1), L read from the column.
        L = controller_model.p.column.L
        set = MeasurementSet(;
            L, T_positions = [0.25 * L, 0.5 * L, 0.75 * L], P_positions = [0.0 * L, 1.0 * L], wall = false,
            sampling_interval = TOML.parsefile(UN_SMOKE_CLOSED_LOOP)["measurements"]["sampling_interval"],
        )
        @test noise["R_n"]["signals"] == CO2CaptureAdsorptionModels.filter_signals(set)
        gap = un_call(
            :start_gap, un_call(:start_profile, joinpath(source, "css_step_end_profiles.csv"), 10),
            read_state(joinpath(source, "controller_start.bin"), 1, 5).bed, controller_model.p.column, controller_model.R_M,
        )
        @test noise["P0"]["blocks"] == un_call(:p0_blocks, gap, TOML.parsefile(UN_SMOKE)["p0"]["T_w_variance"])
    end

    @testset "the level and the exclusions select the runs" begin
        runs = Dict(r["run_id"] => r for r in un_rows(joinpath(first_run, "runs.csv")))
        @test runs["ukf_noise_smoke_severe_a"]["used"] == "true"
        @test runs["ukf_noise_smoke_severe_b"]["used"] == "true"
        @test runs["ukf_noise_smoke_mild"]["used"] == "false"
        samples = un_rows(joinpath(first_run, "q_samples.csv"))
        @test !isempty(samples)
        @test all(s -> s["run_id"] in ("ukf_noise_smoke_severe_a", "ukf_noise_smoke_severe_b"), samples)
        mild_runs = Dict(r["run_id"] => r for r in un_rows(joinpath(mild_run, "runs.csv")))
        @test mild_runs["ukf_noise_smoke_mild"]["used"] == "true"
        @test mild_runs["ukf_noise_smoke_severe_a"]["used"] == "false"
        @test mild_runs["ukf_noise_smoke_severe_b"]["used"] == "false"
        mild_samples = un_rows(joinpath(mild_run, "q_samples.csv"))
        @test !isempty(mild_samples)
        @test all(s -> s["run_id"] == "ukf_noise_smoke_mild", mild_samples)
    end
end

@testset "UF47: the noise script refuses an instrument file whose checked_by_user is empty or blank, naming checked_by_user and the file, before any run directory is made [filter plan UF47; user, 28 Dec 2026]" begin
    smoke_fig3 = joinpath(UN_ROOT, TOML.parsefile(UN_SMOKE)["fig3"])
    for value in ("", "   ")
        unsigned = TOML.parsefile(smoke_fig3)
        unsigned["checked_by_user"] = value
        path = joinpath(mktempdir(), "unsigned_fig3.toml")
        open(io -> TOML.print(io, unsigned), path, "w")
        config = un_smoke_config(parsed -> (parsed["fig3"] = path))
        root = un_smoke_root()
        before = sort!(readdir(root))
        message = try
            un_main(UN_SCRIPT, config, root)
            ""
        catch caught
            caught isa ArgumentError || rethrow()
            sprint(showerror, caught)
        end
        @test occursin("checked_by_user", message)
        @test occursin("unsigned_fig3.toml", message)
        @test sort!(readdir(root)) == before
    end
end
