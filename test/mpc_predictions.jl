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

@isdefined(smoke_session_config) || include("haghpanah2013/smoke_helpers.jl")
@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(MP_RUNS)
    const MP_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "mpc_predictions.jl")
    const MP_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "mpc_predictions_smoke.toml")
    const MP_TRAINING_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "mpc_training.jl")
    const MP_TRAINING_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "mpc_training_smoke.toml")
    const MP_TRAINING_MISMATCH = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "mpc_training_mismatch_smoke.toml")
    # The operating departure added to the mismatch smoke config's two isotherm factors for
    # TD16 (f): a test input (the evacuation pressure, which the controller model reads).
    const MP_OPERATING_DEPARTURE = ("P_L", 1.1)
    # The columns of predictions.csv (W19 scoping brief, ready-now list).
    const MP_COLUMNS = [
        "run_id", "cycle", "point", "label", "state_source", "feed_information", "tau_s", "step", "elapsed_s",
        "elapsed_controller_s", "t_ads_s", "P_I_Pa", "y_feed_used", "v_feed_used_m_s", "Pu", "Re", "beta",
    ]
    # The source run and the prediction run, built on first use.
    const MP_RUNS = Dict{String, Any}()
end

"""
    mp_source_run() -> String

The directory of TD2's nominal smoke run of experiments/mpc_training.jl: test/mpc_training.jl's
when that file ran first in this process, else a run of the training smoke config made
here under mktempdir().
"""
function mp_source_run()
    haskey(MP_RUNS, "source") && return MP_RUNS["source"]
    directory = if @isdefined(td_nominal_run)
        Base.invokelatest(td_nominal_run).directory
    else
        sandbox = shared_sandbox(MP_TRAINING_SCRIPT)
        withenv("RESULTS_ROOT" => mktempdir()) do
            Base.invokelatest(sandbox_global(sandbox, :main), smoke_session_config(MP_TRAINING_SMOKE))
        end
    end
    return MP_RUNS["source"] = directory
end

"""
    mp_departure_source_run() -> String

The directory of a run of experiments/mpc_training.jl, made here under mktempdir() on
first use, from a session copy of the mismatch smoke config (two isotherm departures)
with the operating departure `MP_OPERATING_DEPARTURE` added.
"""
function mp_departure_source_run()
    haskey(MP_RUNS, "departure_source") && return MP_RUNS["departure_source"]
    parsed = TOML.parsefile(smoke_session_config(MP_TRAINING_MISMATCH))
    name, factor = MP_OPERATING_DEPARTURE
    parsed["departures"]["operating"] = Dict{String, Any}(name => factor)
    config = joinpath(mktempdir(), basename(MP_TRAINING_MISMATCH))
    open(io -> TOML.print(io, parsed), config, "w")
    sandbox = shared_sandbox(MP_TRAINING_SCRIPT)
    directory = withenv("RESULTS_ROOT" => mktempdir()) do
        Base.invokelatest(sandbox_global(sandbox, :main), config)
    end
    return MP_RUNS["departure_source"] = directory
end

"""
    mp_config(members::AbstractVector{<:AbstractDict}, runs_root::AbstractString, change::Function = identity) -> String

A session copy of the smoke config whose `[inputs]` name a new batch.toml with
`members` and `runs_root`, changed by `change(parsed)` and written into a new temporary
directory.
"""
function mp_config(members::AbstractVector{<:AbstractDict}, runs_root::AbstractString, change::Function = identity)
    directory = mktempdir()
    batch = joinpath(directory, "batch.toml")
    open(io -> TOML.print(io, Dict{String, Any}("members" => members)), batch, "w")
    parsed = TOML.parsefile(smoke_session_config(MP_SMOKE))
    parsed["inputs"]["batch"] = batch
    parsed["inputs"]["runs_root"] = runs_root
    change(parsed)
    path = joinpath(directory, basename(MP_SMOKE))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    mp_config(source::AbstractString, change::Function = identity) -> String

`mp_config` with one member, the run directory `source`, found in its parent directory.
"""
mp_config(source::AbstractString, change::Function = identity) =
    mp_config([Dict{String, Any}("run_directory" => source)], dirname(source), change)

"""
    mp_main(config::AbstractString, root::AbstractString) -> String

The script's `main(config)` in its shared sandbox with `RESULTS_ROOT` set to `root`; the
run directory.
"""
function mp_main(config::AbstractString, root::AbstractString)
    return withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(shared_sandbox(MP_SCRIPT), :main), config)
    end
end

"""
    mp_prediction_run() -> NamedTuple

The smoke run of the predictions on the source run: `(; directory, root, source, config,
before, after)`, with the repository's files before and after it. Run on the first call.
"""
function mp_prediction_run()
    haskey(MP_RUNS, "prediction") && return MP_RUNS["prediction"]
    source = mp_source_run()
    config = mp_config(source)
    root = mktempdir()
    repository = pkgdir(CO2CaptureAdsorptionModels)
    before = smoke_repository_files(repository)
    directory = mp_main(config, root)
    return MP_RUNS["prediction"] = (; directory, root, source, config, before, after = smoke_repository_files(repository))
end

"""
    mp_rows(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path`, each by column name, as text.
"""
function mp_rows(path::AbstractString)
    table = smoke_csv_table(path)
    return [Dict(zip(table.header, row)) for row in table.rows]
end

"""
    mp_samples(source::AbstractString) -> Vector{Dict{String, String}}

The rows of the source run's points.csv with admissible = true and warmup = false.
"""
mp_samples(source::AbstractString) =
    filter(row -> row["admissible"] == "true" && row["warmup"] == "false", mp_rows(joinpath(source, "points.csv")))

"""
    mp_key(row::AbstractDict) -> Tuple{String, String}

The (cycle, point) of a CSV row, as text.
"""
mp_key(row::AbstractDict) = (row["cycle"], row["point"])

"""
    mp_ledger(row::AbstractDict) -> Ledger{Float64}

The ledger of the cycle so far held in the ledger columns of a points.csv row: the moles
`n_<component>_<device>_<step>_mol` (mol), the energies `E_<step>_J` (J) and durations
`duration_<step>_s` (s), read here independently of the scripts.
"""
function mp_ledger(row::AbstractDict)
    n = zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS))
    for (s, step) in enumerate(CYCLE_STEPS), (d, device) in enumerate(PLANT_DEVICES), (i, component) in enumerate(("CO2", "N2"))
        n[i, d, s] = parse(Float64, row["n_$(component)_$(device)_$(step)_mol"])
    end
    E = [parse(Float64, row["E_$(step)_J"]) for step in CYCLE_STEPS]
    duration = [parse(Float64, row["duration_$(step)_s"]) for step in CYCLE_STEPS]
    return Ledger(n, E, duration)
end

"""
    mp_refusal(config::AbstractString) -> NamedTuple

Run the script on `config` in a new results root: `(; error, message, root_entries)`,
the error thrown (or `nothing`), its message and the entries of the root afterwards.
"""
function mp_refusal(config::AbstractString)
    root = mktempdir()
    caught = try
        mp_main(config, root)
        nothing
    catch error
        error
    end
    message = caught === nothing ? "" : sprint(showerror, caught)
    return (; error = caught, message, root_entries = readdir(root))
end

"""
    mp_copy_run(source::AbstractString, change::Function) -> String

A copy of the run directory `source` under a new temporary directory, with the same
basename, after `change(copy)`; its path.
"""
function mp_copy_run(source::AbstractString, change::Function)
    copy = joinpath(mktempdir(), basename(source))
    cp(source, copy)
    change(copy)
    return copy
end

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
        ("state_source no_correction (not yet implemented)", mp_config(source, c -> c["state_source"] = "no_correction"), ["state_source", "no_correction"]),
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
