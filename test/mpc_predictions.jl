# Test TD16 of docs/plans/mpc-interface-and-training-data.md (Sec. 4; W19, stage 3): the
# controller-model predictions experiments/mpc_predictions.jl with its smoke config, from
# the saved states of TD2's nominal smoke run of experiments/mpc_training.jl (reused from
# test/mpc_training.jl when that file ran first in this process, else run here under
# mktempdir()). The full_state pass only: the no_correction pass, the official config and
# the handling of a mapped state that Mocca's bounds refuse wait for the user's answers.
# Every run writes under mktempdir() with RESULTS_ROOT; nothing is written in the
# repository. Expected values come from the source run's own files (points.csv,
# cycles.csv, states_index.csv, feed.csv), from the package's verified functions called
# here on a second model (determinism) and from the config rules, never from the output
# under test itself.
#
# Interfaces these tests fix, where the plan names none (Sec. 2.11, line 248; the scoping
# brief of W19):
# - A config holds `seed`, `state_source` ("full_state"), `feed_information` ("held": the
#   feed of the segment that ended at tau, points.csv y_feed and v_feed_m_s), `cycles` (1),
#   `[inputs]` (`batch`, whose `[[members]]` name the source runs by `run_directory` and
#   optionally `label`, and `runs_root`, where each member's directory is found by its
#   basename; paths relative to the repository or absolute; `runs_root` optional since
#   Sec. 2.15, the results root in use when omitted), `[controller.numerics]`
#   (entries as an mpc_training `[numerics]`) and `[execution]`.
# - The samples are the rows of the source run's points.csv with admissible = true and
#   warmup = false (PSE plan line 58; src/gp/data.jl gp_samples).
# - Outputs: predictions.csv (columns MP_COLUMNS, one row per sample, run_id the source
#   run directory's basename), timing.csv (one row per prediction) and sources.toml (per
#   source run its run_id, directory, commit and end_time), besides config.toml and
#   provenance.toml, which records the config's `state_source`.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(MP_RUNS) || include("mpc_predictions_helpers.jl")

@testset "TD16 (a): one prediction per admissible non-warm-up sample of the source run, keyed by its run directory [plan Sec. 2.11 line 248, TD16; PSE plan line 58; src/gp/inputs.jl read_physics]" begin
    run = mp_prediction_run()
    samples = mp_samples(run.source)
    # Precondition: samples at two labels or more, so that a skipped label is seen.
    @test length(unique(row["label"] for row in samples)) >= 2
    @test any(row -> row["warmup"] == "true" && row["admissible"] == "true", mp_rows(joinpath(run.source, "points.csv")))
    rows = mp_rows(joinpath(run.directory, "predictions.csv"))
    @test smoke_csv_table(joinpath(run.directory, "predictions.csv")).header == MP_COLUMNS
    @test allunique(mp_key.(rows))
    @test Set(mp_key.(rows)) == Set(mp_key.(samples))
    @test all(row -> row["run_id"] == basename(run.source), rows)
    @test all(row -> row["state_source"] == "full_state", rows)
    # The GP consumer reads the table by (run_id, cycle, point).
    table = read_physics(joinpath(run.directory, "predictions.csv"), "full_state")
    @test Set(keys(table)) == Set((basename(run.source), parse(Int, row["cycle"]), parse(Int, row["point"])) for row in samples)
end

@testset "TD16 (b): the feed used is the one held at tau, the feed of the segment that ended there, and is recorded [plan Sec. 2.11 line 248]" begin
    run = mp_prediction_run()
    source = Dict(mp_key(row) => row for row in mp_samples(run.source))
    rows = mp_rows(joinpath(run.directory, "predictions.csv"))
    @test !isempty(rows)
    for row in rows
        point = source[mp_key(row)]
        @test row["feed_information"] == "held"
        @test row["y_feed_used"] == point["y_feed"]
        @test row["v_feed_used_m_s"] == point["v_feed_m_s"]
        @test (row["label"], row["tau_s"], row["step"], row["elapsed_s"]) == (point["label"], point["tau_s"], point["step"], point["elapsed_s"])
        # The full state is mapped at the plant's own position.
        @test row["elapsed_controller_s"] == point["elapsed_s"]
    end
    copied = TOML.parsefile(joinpath(run.directory, "config.toml"))
    @test copied["feed_information"] == "held"
    @test copied["state_source"] == "full_state"
end

@testset "TD16 (c): each prediction is predict_cycle of the restricted saved state, the head ledger, the committed decision and the held feed, bit for bit [plan TD16; determinism as PI30, PI31]" begin
    run = mp_prediction_run()
    source_config = TOML.parsefile(joinpath(run.source, "config.toml"))
    settings = call_sandbox(shared_sandbox(MP_TRAINING_SCRIPT), :mpc_training_settings, source_config)
    # Precondition: no departures, so the controller's parameters are the case's.
    @test isempty(settings.departures)
    numerics = TOML.parsefile(run.config)["controller"]["numerics"]
    model = cycle_model(
        settings.p; ncells = numerics["ncells"], max_dt = numerics["max_dt"], first_dt = numerics["first_dt"],
        min_dt = numerics["min_dt"], nonlinear_tolerance = numerics["nonlinear_tolerance"],
        simulator = Symbol(numerics["simulator"]), bounds = settings.bounds,
    )
    ncells = source_config["numerics"]["ncells"]
    samples = Dict(mp_key(row) => row for row in mp_samples(run.source))
    index = Dict(mp_key(row) => row for row in mp_rows(joinpath(run.source, "states_index.csv")))
    cycles = Dict(row["cycle"] => row for row in mp_rows(joinpath(run.source, "cycles.csv")))
    feed = mp_rows(joinpath(run.source, "feed.csv"))
    # Preconditions: a sample whose cycle has a later hold with another y_feed, so that the
    # realised later feed would change the prediction, and one with a non-zero head ledger.
    later_feed = any(values(samples)) do point
        any(
            hold -> hold["cycle"] == point["cycle"] && parse(Float64, hold["t_run_s"]) > parse(Float64, point["t_run_s"]) &&
                hold["y_feed"] != point["y_feed"], feed,
        )
    end
    @test later_feed
    @test any(point -> any(!iszero, mp_ledger(point).n), values(samples))
    rows = mp_rows(joinpath(run.directory, "predictions.csv"))
    @test length(rows) == length(samples)
    for row in rows
        point, saved, cycle = samples[mp_key(row)], index[mp_key(row)], cycles[row["cycle"]]
        state = restrict_state(model, read_state(joinpath(run.source, saved["file"]), parse(Int, saved["record"]), ncells))
        position = CyclePosition(parse(Int, point["cycle"]), Symbol(point["step"]), parse(Float64, point["elapsed_s"]))
        decision = CycleDecision(parse(Float64, cycle["t_ads_committed_s"]), parse(Float64, cycle["P_I_committed_Pa"]))
        held = FeedInput(parse(Float64, point["y_feed"]), parse(Float64, point["v_feed_m_s"]))
        outcome = predict_cycle(model, state, position, mp_ledger(point), decision, held; cycles = 1).cycle.outcome
        @test parse(Float64, row["Pu"]) === outcome.Pu
        @test parse(Float64, row["Re"]) === outcome.Re
        @test parse(Float64, row["beta"]) === outcome.beta
        @test (row["t_ads_s"], row["P_I_Pa"]) == (cycle["t_ads_committed_s"], cycle["P_I_committed_Pa"])
    end
end

@testset "TD16 (d): the outputs are complete and finite, the run finished, and nothing in the repository changed [plan TD16; smoke conventions]" begin
    run = mp_prediction_run()
    for file in ("predictions.csv", "timing.csv", "sources.toml", "config.toml", "provenance.toml")
        @test isfile(joinpath(run.directory, file))
    end
    provenance = TOML.parsefile(joinpath(run.directory, "provenance.toml"))
    @test haskey(provenance, "end_time")
    # The pass is recorded in the provenance as in the config (PSE plan of 2026-12-18).
    @test get(provenance, "state_source", nothing) == TOML.parsefile(run.config)["state_source"]
    samples = mp_samples(run.source)
    predictions = mp_rows(joinpath(run.directory, "predictions.csv"))
    timing = mp_rows(joinpath(run.directory, "timing.csv"))
    @test length(predictions) == length(samples)
    @test [(r["run_id"], mp_key(r)...) for r in timing] == [(r["run_id"], mp_key(r)...) for r in predictions]
    @test all(isfinite, smoke_csv_numbers(joinpath(run.directory, "predictions.csv")))
    @test all(isfinite, smoke_csv_numbers(joinpath(run.directory, "timing.csv")))
    numeric = filter(!in(("run_id", "label", "state_source", "feed_information", "step")), MP_COLUMNS)
    @test all(row -> all(name -> tryparse(Float64, row[name]) !== nothing, numeric), predictions)
    sources = TOML.parsefile(joinpath(run.directory, "sources.toml"))["runs"]
    source_provenance = TOML.parsefile(joinpath(run.source, "provenance.toml"))
    @test only(sources)["run_id"] == basename(run.source)
    @test only(sources)["commit"] == source_provenance["commit"]
    @test only(sources)["end_time"] == source_provenance["end_time"]
    @test run.before == run.after
end

@testset "TD16 (e): the same config in a second results root writes the same predictions.csv byte for byte [reproducibility, as TD3]" begin
    run = mp_prediction_run()
    again = mp_main(run.config, mktempdir())
    @test again != run.directory
    @test read(joinpath(again, "predictions.csv")) == read(joinpath(run.directory, "predictions.csv"))
end

@testset "TD16 (i): configs and source runs that cannot be read are refused, naming the entry, before a run directory is made [smoke conventions, as TD11]" begin
    source = mp_source_run()
    # Precondition: these numerics break the growth limit.
    @test_throws ArgumentError CO2CaptureAdsorptionModels.check_whole_step_growth(1.0, 0.0625, 0.015625)
    no_end = mp_copy_run(
        source, function (copy::AbstractString)
            path = joinpath(copy, "provenance.toml")
            record = TOML.parsefile(path)
            delete!(record, "end_time")
            open(io -> TOML.print(io, record), path, "w")
            return nothing
        end
    )
    column = mp_copy_run(
        source, function (copy::AbstractString)
            path = joinpath(copy, "config.toml")
            config = TOML.parsefile(path)
            config["departures"] = Dict{String, Any}("column" => Dict{String, Any}("L" => 1.01))
            open(io -> TOML.print(io, config), path, "w")
            return nothing
        end
    )
    missing_run = joinpath(dirname(source), "no_such_run")
    cases = [
        ("unknown top-level entry", mp_config(source, c -> c["extra"] = 1), ["extra"]),
        ("unknown [inputs] entry", mp_config(source, c -> c["inputs"]["extra"] = "x"), ["inputs", "extra"]),
        ("unknown [controller] entry", mp_config(source, c -> c["controller"]["extra"] = 1), ["controller", "extra"]),
        ("unknown [controller.numerics] entry", mp_config(source, c -> c["controller"]["numerics"]["extra"] = 1), ["controller.numerics", "extra"]),
        ("unknown [execution] entry", mp_config(source, c -> c["execution"]["extra"] = 1), ["execution", "extra"]),
        ("state_source unknown", mp_config(source, c -> c["state_source"] = "estimated"), ["state_source", "estimated"]),
        ("feed_information forecast", mp_config(source, c -> c["feed_information"] = "forecast"), ["feed_information", "forecast"]),
        ("cycles 2", mp_config(source, c -> c["cycles"] = 2), ["cycles", "2"]),
        ("numerics breaking the growth limit", mp_config(source, c -> c["controller"]["numerics"]["first_dt"] = 0.0625), ["first_dt", "0.0625"]),
        ("missing source run", mp_config([Dict{String, Any}("run_directory" => missing_run)], dirname(source)), ["no_such_run"]),
        ("source run without end_time", mp_config(no_end), ["end_time", basename(source)]),
        ("member label not the run's", mp_config([Dict{String, Any}("run_directory" => source, "label" => "other_label")], dirname(source)), ["other_label"]),
        ("source run with a column departure", mp_config(column), ["column.L"]),
        ("member naming the root", mp_config([Dict{String, Any}("run_directory" => "/")], dirname(source)), ["run_directory = \"/\"", "names no run directory"]),
        ("member naming .", mp_config([Dict{String, Any}("run_directory" => ".")], dirname(source)), ["run_directory = \".\"", "names no run directory"]),
        ("member naming ..", mp_config([Dict{String, Any}("run_directory" => "..")], dirname(source)), ["run_directory = \"..\"", "names no run directory"]),
        ("member naming the empty path", mp_config([Dict{String, Any}("run_directory" => "")], dirname(source)), ["run_directory = \"\"", "names no run directory"]),
    ]
    for (what, config, needles) in cases
        refused = mp_refusal(config)
        @testset "$what" begin
            @test refused.error isa ArgumentError
            @test all(needle -> occursin(needle, refused.message), needles)
            @test isempty(refused.root_entries)
        end
    end
    @testset "a run_directory with a trailing separator names the same run" begin
        sandbox = shared_sandbox(MP_SCRIPT)
        config = TOML.parsefile(mp_config([Dict{String, Any}("run_directory" => joinpath(source, ""))], dirname(source)))
        settings = call_sandbox(sandbox, :prediction_settings, config)
        found = only(call_sandbox(sandbox, :prediction_sources, settings, pkgdir(CO2CaptureAdsorptionModels)))
        @test found.run_id == basename(source)
        @test found.directory == source
    end
end

@testset "TD16 (g): a config without runs_root reads its source runs from the results root in use, with the same predictions bit for bit [plan Sec. 2.15]" begin
    run = mp_prediction_run()
    # The source run copied into a root of its own, which only RESULTS_ROOT names.
    copy = mp_copy_run(run.source, (::AbstractString) -> nothing)
    config = mp_config(copy, c -> delete!(c["inputs"], "runs_root"))
    @test !haskey(TOML.parsefile(config)["inputs"], "runs_root")
    directory = mp_main(config, dirname(copy))
    @test read(joinpath(directory, "predictions.csv")) == read(joinpath(run.directory, "predictions.csv"))
    @test only(TOML.parsefile(joinpath(directory, "sources.toml"))["runs"])["directory"] == copy
    # In a results root without the source run: refused naming its run ID, before a run directory is made.
    refused = mp_refusal(config)
    @test refused.error isa ArgumentError
    @test occursin(basename(copy), refused.message)
    @test isempty(refused.root_entries)
end

@testset "TD16 (h): an empty runs_root is refused, naming it, before a run directory is made [plan Sec. 2.15]" begin
    refused = mp_refusal(mp_config(mp_source_run(), c -> c["inputs"]["runs_root"] = ""))
    @test refused.error isa ArgumentError
    @test occursin("runs_root", refused.message)
    @test isempty(refused.root_entries)
end

@testset "TD16 (f): from a source run with isotherm and operating departures, the controller model carries the operating departure only, bit for bit [plan Sec. 2.11 line 248; closed-loop plan, controller parameters]" begin
    source = mp_departure_source_run()
    source_config = TOML.parsefile(joinpath(source, "config.toml"))
    training = shared_sandbox(MP_TRAINING_SCRIPT)
    settings = call_sandbox(training, :mpc_training_settings, source_config)
    # Preconditions: the source run carries the two isotherm factors and the operating one.
    name, factor = MP_OPERATING_DEPARTURE
    @test sort!([CO2CaptureAdsorptionModels.departure_name(d) for d in settings.departures]) ==
        sort!(["isotherm.b_0.CO2", "isotherm.q_sd.CO2", "operating.$name"])
    samples = Dict(mp_key(row) => row for row in mp_samples(source))
    @test !isempty(samples)
    config = mp_config(source)
    directory = mp_main(config, mktempdir())
    # The controller's parameters, built here: the case with the operating factor only.
    p_controller, _ = apply_departures(call_sandbox(training, :case_parameters, source_config), [(:operating, Symbol(name)) => factor])
    numerics = TOML.parsefile(config)["controller"]["numerics"]
    model = cycle_model(
        p_controller; ncells = numerics["ncells"], max_dt = numerics["max_dt"], first_dt = numerics["first_dt"],
        min_dt = numerics["min_dt"], nonlinear_tolerance = numerics["nonlinear_tolerance"],
        simulator = Symbol(numerics["simulator"]), bounds = settings.bounds,
    )
    ncells = source_config["numerics"]["ncells"]
    index = Dict(mp_key(row) => row for row in mp_rows(joinpath(source, "states_index.csv")))
    cycles = Dict(row["cycle"] => row for row in mp_rows(joinpath(source, "cycles.csv")))
    rows = mp_rows(joinpath(directory, "predictions.csv"))
    @test Set(mp_key.(rows)) == Set(keys(samples))
    # Precondition: the operating factor changes the prediction, so dropping it cannot pass.
    model_without = cycle_model(
        call_sandbox(training, :case_parameters, source_config); ncells = numerics["ncells"], max_dt = numerics["max_dt"],
        first_dt = numerics["first_dt"], min_dt = numerics["min_dt"], nonlinear_tolerance = numerics["nonlinear_tolerance"],
        simulator = Symbol(numerics["simulator"]), bounds = settings.bounds,
    )
    for row in rows
        point, saved, cycle = samples[mp_key(row)], index[mp_key(row)], cycles[row["cycle"]]
        state = restrict_state(model, read_state(joinpath(source, saved["file"]), parse(Int, saved["record"]), ncells))
        position = CyclePosition(parse(Int, point["cycle"]), Symbol(point["step"]), parse(Float64, point["elapsed_s"]))
        decision = CycleDecision(parse(Float64, cycle["t_ads_committed_s"]), parse(Float64, cycle["P_I_committed_Pa"]))
        held = FeedInput(parse(Float64, point["y_feed"]), parse(Float64, point["v_feed_m_s"]))
        outcome = predict_cycle(model, state, position, mp_ledger(point), decision, held; cycles = 1).cycle.outcome
        @test parse(Float64, row["Pu"]) === outcome.Pu
        @test parse(Float64, row["Re"]) === outcome.Re
        @test parse(Float64, row["beta"]) === outcome.beta
        state_without = restrict_state(model_without, read_state(joinpath(source, saved["file"]), parse(Int, saved["record"]), ncells))
        without = predict_cycle(model_without, state_without, position, mp_ledger(point), decision, held; cycles = 1).cycle.outcome
        @test without.Pu !== outcome.Pu
    end
end

# W19 no-correction pass (plan Sec. 4, "W19 no-correction pass rows", agreed 2026-12-30).

@testset "TD16 (j): state_source = \"no_correction\" is accepted and recorded in the copied config, the provenance and every row [PSE plan Sec. 5; plan Sec. 4, W19 no-correction pass rows]" begin
    sandbox = shared_sandbox(MP_SCRIPT)
    run = mp_open_loop_run()
    @test call_sandbox(sandbox, :prediction_settings, TOML.parsefile(run.config)).state_source === :no_correction
    @test TOML.parsefile(joinpath(run.directory, "config.toml"))["state_source"] == "no_correction"
    @test TOML.parsefile(joinpath(run.directory, "provenance.toml"))["state_source"] == "no_correction"
    rows = mp_rows(joinpath(run.directory, "predictions.csv"))
    @test !isempty(rows)
    @test all(row -> row["state_source"] == "no_correction", rows)
    refused = mp_refusal(mp_config(mp_source_run(), c -> c["state_source"] = "open_loop"))
    @test refused.error isa ArgumentError
    @test occursin("state_source", refused.message) && occursin("open_loop", refused.message)
    @test isempty(refused.root_entries)
end

@testset "TD16 (k): the open-loop start is the controller model's own initial state: under route newton bit for bit closed_loop.jl's controller_start, under initial_bed the model's initial bed; route state refused [closed-loop plan question 4 (a)]" begin
    sandbox = shared_sandbox(MP_SCRIPT)
    training = shared_sandbox(MP_TRAINING_SCRIPT)
    source = mp_source_run()
    # Route newton: a copy of the smoke source run whose config asks for the Newton start with TD17's [css].
    css_smoke = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "css_cycle_smoke.toml"))
    newton = mp_copy_run(
        source, function (copy::AbstractString)
            path = joinpath(copy, "config.toml")
            config = TOML.parsefile(path)
            config["initial"]["route"] = "newton"
            config["css"] = merge(
                css_smoke["css"],
                Dict("nonlinear_tolerance" => css_smoke["numerics"]["nonlinear_tolerance"], "keep_step_pattern" => css_smoke["numerics"]["keep_step_pattern"]),
            )
            open(io -> TOML.print(io, config), path, "w")
            return nothing
        end
    )
    config = mp_open_loop_config(newton)
    settings = call_sandbox(sandbox, :prediction_settings, TOML.parsefile(config))
    found = only(call_sandbox(sandbox, :prediction_sources, settings, pkgdir(CO2CaptureAdsorptionModels)))
    model = call_sandbox(sandbox, :prediction_model, found, settings.numerics)
    started = call_sandbox(sandbox, :open_loop_start, start_run("mp_start", config; root = mktempdir()), found, model, settings.numerics)
    # Expected: the closed loop's open-loop estimator start on the same parameters, numerics and [css].
    source_config = TOML.parsefile(joinpath(newton, "config.toml"))
    css = call_sandbox(training, :mpc_training_settings, source_config).css
    p = call_sandbox(training, :case_parameters, source_config)
    model_b = mp_controller_model(config, newton)
    closed = sandbox_global(sandbox, :CLOSED_LOOP)
    expected = Base.invokelatest(
        closed.controller_start, start_run("mp_start", config; root = mktempdir()),
        (; p_controller = p, controller_numerics = settings.numerics, controller_css = css), model_b,
    )
    @test mp_identical(started, expected)
    # Precondition: the Newton state is not the initial bed, so a start from the bed cannot pass.
    @test !mp_identical(expected, initial_plant_state(model_b))
    # Route initial_bed (the smoke source run): Mocca's initial state of the controller model.
    plain = mp_open_loop_config(source)
    settings = call_sandbox(sandbox, :prediction_settings, TOML.parsefile(plain))
    found = only(call_sandbox(sandbox, :prediction_sources, settings, pkgdir(CO2CaptureAdsorptionModels)))
    model = call_sandbox(sandbox, :prediction_model, found, settings.numerics)
    started = call_sandbox(sandbox, :open_loop_start, start_run("mp_start", plain; root = mktempdir()), found, model, settings.numerics)
    @test mp_identical(started, initial_plant_state(mp_controller_model(plain, source)))
    # Route state: refused, naming the route, before a run directory is made.
    restarted = mp_copy_run(
        source, function (copy::AbstractString)
            path = joinpath(copy, "config.toml")
            config = TOML.parsefile(path)
            config["initial"] = Dict{String, Any}("route" => "state", "source_config" => "experiments/configs/mpc_training_smoke.toml", "cycle" => 2)
            open(io -> TOML.print(io, config), path, "w")
            return nothing
        end
    )
    refused = mp_refusal(mp_open_loop_config(restarted))
    @test refused.error isa ArgumentError
    @test occursin("route", refused.message) && occursin("state", refused.message)
    @test isempty(refused.root_entries)
end

@testset "TD16 (l): the input pieces of a hand-made two-cycle fixture, written out by hand [D012; plan Sec. 2.4 rule 5]" begin
    sandbox = shared_sandbox(MP_SCRIPT)
    source = mp_source_run()
    model = mp_controller_model(mp_open_loop_config(source), source)
    o = model.p.operating
    # Fixture: cycle 1 under t_ads 15 s realised (16 s committed, so that the committed value
    # would show), P_I 20 kPa; cycle 2 under 12 s, 25 kPa. Holds: at 0 s; at the start of
    # adsorption; 3.3 s into adsorption (grid point 3 s); 10.4 s into blowdown (10 s); and
    # 5.7 s into cycle 2's evacuation (5 s). The grid is 0.05, 0.15, 0.35, 0.75, 1.55, 2, 3, ... s.
    d1, d2 = CycleDecision(15.0, 20000.0), CycleDecision(12.0, 25000.0)
    Dp, Dbd, De = step_duration(o, :press, d1), step_duration(o, :bd, d1), step_duration(o, :evac, d1)
    # Preconditions: the holds fall inside their steps.
    @test Dbd > 10.4 && De > 5.7
    T1 = Dp + 15.0 + Dbd + De
    T2 = T1 + Dp + 12.0 + Dbd + De
    t = [0.0, Dp, Dp + 3.3, Dp + 15.0 + 10.4, T1 + Dp + 12.0 + Dbd + 5.7]
    y = [0.1, 0.11, 0.12, 0.13, 0.14]
    f = [1.0, 1.01, 1.02, 1.03, 1.04]
    v_0 = 0.2
    trajectory = table_feed(t, y, f; v_0, t_end = T2 + 1.0)
    feed = (k::Integer) -> FeedInput(y[k], f[k] * v_0)
    row = (start::Real, t_ads_realised::Real, t_ads_committed::Real, P_I::Real) -> Dict{String, String}(
        "t_run_start_s" => string(start), "decision_fixed_t_run_s" => string(start),
        "t_press_realised_s" => string(Dp), "t_ads_realised_s" => string(t_ads_realised), "t_bd_realised_s" => string(Dbd),
        "t_evac_realised_s" => string(De), "t_ads_committed_s" => string(t_ads_committed), "P_I_committed_Pa" => string(P_I),
    )
    expected1 = [
        (:press, 0.0, Dp, d1, feed(1)), (:ads, 0.0, 3.0, d1, feed(2)), (:ads, 3.0, 15.0, d1, feed(3)),
        (:bd, 0.0, 10.0, d1, feed(3)), (:bd, 10.0, Dbd, d1, feed(4)), (:evac, 0.0, De, d1, feed(4)),
    ]
    expected2 = [
        (:press, 0.0, Dp, d2, feed(4)), (:ads, 0.0, 12.0, d2, feed(4)), (:bd, 0.0, Dbd, d2, feed(4)),
        (:evac, 0.0, 5.0, d2, feed(4)), (:evac, 5.0, De, d2, feed(5)),
    ]
    as_tuple = (piece::InputPiece) -> (piece.step, piece.t_start, piece.t_end, piece.decision, piece.feed)
    for (cycle, expected) in ((row(0.0, 15.0, 16.0, 20000.0), expected1), (row(T1, 12.0, 12.0, 25000.0), expected2))
        pieces = call_sandbox(sandbox, :cycle_pieces, model, trajectory, cycle, 0.015625)
        @test as_tuple.(pieces) == expected
    end
end

@testset "TD16 (m): a decision fixed after its cycle's start, a realised duration not the model's and a feed.csv that lacks or changes a hold are refused, naming the cycle and step, before a run directory is made [plan Sec. 4, W19 no-correction pass rows]" begin
    source = mp_source_run()
    cycles = Dict(row["cycle"] => row for row in mp_rows(joinpath(source, "cycles.csv")))
    feed = mp_rows(joinpath(source, "feed.csv"))
    # A hold of cycle 2 after its start, and its step from cycle 2's realised durations, summed here.
    hold = first(filter(r -> r["cycle"] == "2" && parse(Float64, r["t_run_s"]) > parse(Float64, cycles["2"]["t_run_start_s"]), feed))
    t_hold, t = parse(Float64, hold["t_run_s"]), parse(Float64, cycles["2"]["t_run_start_s"])
    hold_step = "press"
    for step in ("press", "ads", "bd", "evac")
        t <= t_hold && (hold_step = step)
        t += parse(Float64, cycles["2"]["t_$(step)_realised_s"])
    end
    edit = (file::AbstractString, change::Function) -> mp_copy_run(source, copy -> mp_edit_csv(joinpath(copy, file), change))
    cases = [
        (
            "decision fixed after the start", edit(
                "cycles.csv", r -> (r["cycle"] == "2" && (r["decision_fixed_t_run_s"] = string(parse(Float64, r["t_run_start_s"]) + 1.0)); r),
            ), ["cycle 2", "step press"],
        ),
        (
            "realised blowdown not the model's", edit(
                "cycles.csv", r -> (r["cycle"] == "2" && (r["t_bd_realised_s"] = string(parse(Float64, r["t_bd_realised_s"]) + 0.5)); r),
            ), ["cycle 2", "step bd"],
        ),
        ("hold missing from feed.csv", edit("feed.csv", r -> r["t_run_s"] == hold["t_run_s"] ? nothing : r), ["cycle 2", "step $hold_step", hold["t_run_s"]]),
        ("hold changed in feed.csv", edit("feed.csv", r -> (r["t_run_s"] == hold["t_run_s"] && (r["y_feed"] = "0.5"); r)), ["cycle 2", "step $hold_step", hold["t_run_s"]]),
    ]
    for (what, copy, needles) in cases
        refused = mp_refusal(mp_open_loop_config(copy))
        @testset "$what" begin
            @test refused.error isa ArgumentError
            @test all(needle -> occursin(needle, refused.message), needles)
            @test isempty(refused.root_entries)
        end
    end
end

@testset "TD16 (n): the replay stops exactly at every sample, off the controller grid included [filter plan question 9 (c)]" begin
    source = mp_off_grid_source_run()
    config = mp_open_loop_config(source)
    numerics = TOML.parsefile(config)["controller"]["numerics"]
    samples = mp_samples(source)
    # Precondition: a sample off the controller's step grid.
    off_grid = filter(samples) do p
        !CO2CaptureAdsorptionModels.on_step_grid(parse(Float64, p["elapsed_s"]); max_dt = numerics["max_dt"], first_dt = numerics["first_dt"], min_dt = numerics["min_dt"])
    end
    @test !isempty(off_grid)
    @test any(p -> parse(Float64, p["elapsed_s"]) == MP_OFF_GRID_TIME, off_grid)
    rows = mp_rows(joinpath(mp_main(config, mktempdir()), "predictions.csv"))
    @test Set(mp_key.(rows)) == Set(mp_key.(samples))
    @test all(row -> parse(Float64, row["elapsed_controller_s"]) === parse(Float64, row["elapsed_s"]), rows)
end

@testset "TD16 (o), (s): at each sample the ledger is the cycle's own segments folded from zero, and the replay runs the warm-up cycles without writing rows for them [closed-loop plan Sec. 2.2; PSE plan Sec. 5]" begin
    run = mp_open_loop_run()
    replay = mp_replay(run.config)
    samples = mp_samples(run.source)
    @test [mp_key(v.point) for v in replay.visits] == mp_key.(samples)
    zero = Ledger(zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS)), zeros(length(CYCLE_STEPS)), zeros(length(CYCLE_STEPS)))
    same = (a::Ledger, b::Ledger) -> all(k -> a.n[k] === b.n[k], eachindex(a.n, b.n)) && all(k -> a.E[k] === b.E[k], eachindex(a.E, b.E)) &&
        all(k -> a.duration[k] === b.duration[k], eachindex(a.duration, b.duration))
    for v in replay.visits
        expected = foldl((a, r) -> combine(a, segment_ledger(replay.model, r)), v.records; init = zero)
        @test same(v.controller.head, expected)
        @test v.controller.position.cycle == parse(Int, v.point["cycle"])
    end
    # Preconditions: a non-zero ledger, and one that is not the plant's of points.csv.
    @test any(v -> any(!iszero, v.controller.head.n), replay.visits)
    @test any(v -> !same(v.controller.head, mp_ledger(v.point)), replay.visits)
    # Warm-up: the source has a warm-up cycle with points; no row for it; the first sample's
    # state is not the start, so the warm-up cycle was run.
    points = mp_rows(joinpath(run.source, "points.csv"))
    warm = filter(p -> p["warmup"] == "true", points)
    @test !isempty(warm)
    rows = mp_rows(joinpath(run.directory, "predictions.csv"))
    @test !any(row -> row["cycle"] in Set(p["cycle"] for p in warm), rows)
    @test !mp_identical(first(replay.visits).controller.state, replay.start)
end

@testset "TD16 (p), (q): each no_correction prediction is predict_cycle from the replayed state, position and ledger with the committed decision and the held feed, and the bed-state columns of both passes are the recorder's of the starting state, bit for bit [PI30, PI31; src/plant/driver.jl record_point!]" begin
    run = mp_open_loop_run()
    replay = mp_replay(run.config)
    model = mp_controller_model(run.config, run.source)
    cycles = Dict(row["cycle"] => row for row in mp_rows(joinpath(run.source, "cycles.csv")))
    rows = Dict(mp_key(row) => row for row in mp_rows(joinpath(run.directory, "predictions.csv")))
    @test length(rows) == length(replay.visits)
    for v in replay.visits
        row, cycle, point = rows[mp_key(v.point)], cycles[v.point["cycle"]], v.point
        decision = CycleDecision(parse(Float64, cycle["t_ads_committed_s"]), parse(Float64, cycle["P_I_committed_Pa"]))
        held = FeedInput(parse(Float64, point["y_feed"]), parse(Float64, point["v_feed_m_s"]))
        (; state, position, head) = v.controller
        outcome = predict_cycle(model, state, position, head, decision, held; cycles = 1).cycle.outcome
        @test parse(Float64, row["Pu"]) === outcome.Pu
        @test parse(Float64, row["Re"]) === outcome.Re
        @test parse(Float64, row["beta"]) === outcome.beta
        inventory, temperatures = bed_inventory(model, state), mean_temperatures(state.bed)
        @test parse.(Float64, [row[c] for c in MP_BED_COLUMNS]) == [inventory.gas[1], inventory.adsorbed[1], temperatures.bed, temperatures.wall]
        @test all(((c, x),) -> parse(Float64, row[c]) === x, zip(MP_BED_COLUMNS, (inventory.gas[1], inventory.adsorbed[1], temperatures.bed, temperatures.wall)))
    end
    # The full_state pass: the restricted saved state's.
    full = mp_prediction_run()
    source_config = TOML.parsefile(joinpath(full.source, "config.toml"))
    index = Dict(mp_key(row) => row for row in mp_rows(joinpath(full.source, "states_index.csv")))
    full_model = mp_controller_model(full.config, full.source)
    for row in mp_rows(joinpath(full.directory, "predictions.csv"))
        saved = index[mp_key(row)]
        state = restrict_state(full_model, read_state(joinpath(full.source, saved["file"]), parse(Int, saved["record"]), source_config["numerics"]["ncells"]))
        inventory, temperatures = bed_inventory(full_model, state), mean_temperatures(state.bed)
        @test all(((c, x),) -> parse(Float64, row[c]) === x, zip(MP_BED_COLUMNS, (inventory.gas[1], inventory.adsorbed[1], temperatures.bed, temperatures.wall)))
    end
end

@testset "TD16 (r): the no_correction table joins the full_state table row for row; only the pass, predictions and bed-state columns differ [PSE plan Sec. 5]" begin
    full = mp_rows(joinpath(mp_prediction_run().directory, "predictions.csv"))
    loop = mp_rows(joinpath(mp_open_loop_run().directory, "predictions.csv"))
    shared = ["run_id", "cycle", "point", "label", "feed_information", "tau_s", "step", "elapsed_s", "elapsed_controller_s", "t_ads_s", "P_I_Pa", "y_feed_used", "v_feed_used_m_s"]
    @test length(loop) == length(full)
    @test [[r[c] for c in shared] for r in loop] == [[r[c] for c in shared] for r in full]
    # Precondition: the passes differ in a prediction.
    @test any(((a, b),) -> a["Pu"] != b["Pu"], zip(loop, full))
end

@testset "TD16 (t): with a controller model equal to the plant, the open-loop bed state equals the plant's points.csv at every sample to a relative 1e-6 [consistency; tests rule 3]" begin
    source = mp_source_run()
    source_config = TOML.parsefile(joinpath(source, "config.toml"))
    # The plant's own cells and numerics; the smoke source run has no mismatch and starts from the initial bed.
    @test isempty(call_sandbox(shared_sandbox(MP_TRAINING_SCRIPT), :mpc_training_settings, source_config).departures)
    @test source_config["initial"]["route"] == "initial_bed"
    config = mp_open_loop_config(source, c -> c["controller"]["numerics"] = Dict{String, Any}(source_config["numerics"]))
    rows = Dict(mp_key(row) => row for row in mp_rows(joinpath(mp_main(config, mktempdir()), "predictions.csv")))
    samples = mp_samples(source)
    @test Set(keys(rows)) == Set(mp_key.(samples))
    # Tolerance: same model, inputs and segmentation but for the plant's extra splits at its
    # recording points, so only solver error at the nonlinear tolerance (1e-6) differs.
    largest = 0.0
    for point in samples, c in MP_BED_COLUMNS
        a, b = parse(Float64, rows[mp_key(point)][c]), parse(Float64, point[c])
        largest = max(largest, abs(a - b) / abs(b))
        @test isapprox(a, b; rtol = 1.0e-6)
    end
    @info "TD16 (t): largest relative difference of the bed-state columns, open loop against the plant" largest
end

@testset "TD16 (u): a failed prediction ends the no_correction run with its finished rows kept and no end_time [experiment rules]" begin
    source = mp_source_run()
    samples = mp_samples(source)
    last_cycle = maximum(p -> parse(Int, p["cycle"]), samples)
    # Preconditions: samples in an earlier cycle; the bound on t_ads is 20 s.
    @test any(p -> parse(Int, p["cycle"]) < last_cycle, samples)
    @test TOML.parsefile(joinpath(source, "config.toml"))["decision_bounds"]["t_ads_max"] == 20.0
    copy = mp_copy_run(source, c -> mp_edit_csv(joinpath(c, "cycles.csv"), r -> (r["cycle"] == string(last_cycle) && (r["t_ads_committed_s"] = "25.0"); r)))
    root = mktempdir()
    caught = try
        mp_main(mp_open_loop_config(copy), root)
        nothing
    catch error
        error
    end
    @test caught isa ArgumentError
    directory = joinpath(root, only(readdir(root)))
    rows = mp_rows(joinpath(directory, "predictions.csv"))
    @test mp_key.(rows) == mp_key.(filter(p -> parse(Int, p["cycle"]) < last_cycle, samples))
    @test !haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
end

@testset "TD16 (v): the no_correction smoke run's outputs are complete and finite, the repository unchanged, and a second results root writes the same predictions.csv [smoke conventions; TD3]" begin
    run = mp_open_loop_run()
    for file in ("predictions.csv", "timing.csv", "sources.toml", "config.toml", "provenance.toml")
        @test isfile(joinpath(run.directory, file))
    end
    @test haskey(TOML.parsefile(joinpath(run.directory, "provenance.toml")), "end_time")
    @test smoke_csv_table(joinpath(run.directory, "predictions.csv")).header == MP_COLUMNS
    @test all(isfinite, smoke_csv_numbers(joinpath(run.directory, "predictions.csv")))
    @test all(isfinite, smoke_csv_numbers(joinpath(run.directory, "timing.csv")))
    @test length(mp_rows(joinpath(run.directory, "predictions.csv"))) == length(mp_samples(run.source))
    @test run.before == run.after
    again = mp_main(run.config, mktempdir())
    @test read(joinpath(again, "predictions.csv")) == read(joinpath(run.directory, "predictions.csv"))
end
