# Tests BE1-BE7 of the boundary effect (January design question 16): experiments/boundary_effect.jl
# with its smoke config, from the saved states of TD2's nominal smoke run of
# experiments/mpc_training.jl, the source run of TD16 (test/mpc_predictions_helpers.jl;
# reused when test/mpc_training.jl or test/mpc_predictions.jl ran first in this process,
# else run here under mktempdir()). Every run writes under mktempdir() with RESULTS_ROOT;
# nothing is written in the repository. Expected values come from the source run's own
# files (points.csv, cycles.csv, states_index.csv), from W19's predictions of the same
# points (TD16's smoke prediction run), from the package's verified functions called here
# on a second model (determinism), from the committed W19 configs and from the design's
# rules, never from the output under test itself.
#
# Interfaces these tests fix (design approved 2026-12-28):
# - A config holds `seed`, `t_solve_s` (a non-empty array of times > 0, s), `stride` (an
#   integer >= 1), `[inputs]` (`batch`, whose `[[members]]` name the source runs by
#   `run_directory` and optionally `label`, and the optional `runs_root`, as W19's),
#   `[controller.numerics]` (as W19's) and `[execution]`; nothing else.
#   `boundary_settings(config)` returns the checked config with `t_solve_s`, `stride`,
#   `inputs` and `numerics` (the last as W19's `prediction_settings` reads it).
# - The sample of a source run: its points.csv rows with admissible = true and
#   warmup = false, in file order, every stride-th from the first ((k - 1) % stride == 0,
#   k counted over those rows). A pair (point, t_solve) is computed only if the point is
#   in the adsorption step and elapsed < elapsed + t_solve < t_ads (the committed t_ads of
#   its cycle); otherwise it is skipped and counted.
# - pairs.csv (columns BE_COLUMNS): one row per computed pair, by source run in batch
#   order, by point in file order, by t_solve in config order. The columns "without" are
#   predict_cycle(model, state, position, ledger, decision, feed; cycles = 1) as W19; the
#   columns "with" are predicted_outcome(model, ControllerState(state, position, ledger),
#   feed, [elapsed + t_solve], decision); d<x> = <x>_with - <x>_without.
# - summary.toml: `median`, a string stating the rule, and one [[t_solve]] table per value
#   of t_solve_s in config order with `t_solve_s`, `n` (computed pairs), `skipped`,
#   `identical` (pairs whose Pu, Re and beta are bitwise equal with and without) and, when
#   n > 0, `max_abs_d<x>` and `median_abs_d<x>` for x in Pu, Re, beta. The median of an
#   even count is (a + b) / 2 of the two middle values.
using CO2CaptureAdsorptionModels
using SHA
using Test
using TOML

@isdefined(MP_RUNS) || include("mpc_predictions_helpers.jl")

if !@isdefined(BE_RUNS)
    const BE_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "boundary_effect.jl")
    const BE_CONFIGS = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs")
    const BE_SMOKE = joinpath(BE_CONFIGS, "boundary_effect_smoke.toml")
    const BE_CONFIG = joinpath(BE_CONFIGS, "boundary_effect.toml")
    const BE_SOURCES = joinpath(BE_CONFIGS, "boundary_effect", "sources.toml")
    const BE_PILOT = joinpath(BE_CONFIGS, "mpc_predictions", "pilot", "mpc_predictions_pilot_mpc_train_launch_training_r1-r1.toml")
    # The official W19 batch files whose members sources.toml copies, in the design's order
    # (plants nominal, mild1, severe1; a training and a test run each).
    const BE_OFFICIAL_BATCHES = [
        joinpath(BE_CONFIGS, "mpc_predictions", "official", "batch", "sources_official_mpc_train_launch_$(run)-r1.toml") for
            run in ("training_r1", "test_r1", "training_r41", "test_r11", "training_r73", "test_r23")
    ]
    const BE_COLUMNS = [
        "run_id", "cycle", "point", "label", "t_solve_s", "tau_s", "elapsed_s", "t_ads_s", "P_I_Pa",
        "Pu_without", "Re_without", "beta_without", "Pu_with", "Re_with", "beta_with", "dPu", "dRe", "dbeta",
    ]
    const BE_OUTCOMES = ("Pu", "Re", "beta")
    # The smoke runs, built on first use.
    const BE_RUNS = Dict{String, Any}()
end

"""
    be_config(members::AbstractVector{<:AbstractDict}, runs_root::AbstractString, change::Function = identity) -> String

A session copy of the smoke config whose `[inputs]` name a new batch.toml with `members`
and `runs_root`, changed by `change(parsed)` and written into a new temporary directory.
"""
function be_config(members::AbstractVector{<:AbstractDict}, runs_root::AbstractString, change::Function = identity)
    directory = mktempdir()
    batch = joinpath(directory, "batch.toml")
    open(io -> TOML.print(io, Dict{String, Any}("members" => members)), batch, "w")
    parsed = TOML.parsefile(smoke_session_config(BE_SMOKE))
    parsed["inputs"]["batch"] = batch
    parsed["inputs"]["runs_root"] = runs_root
    change(parsed)
    path = joinpath(directory, basename(BE_SMOKE))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    be_config(source::AbstractString, change::Function = identity) -> String

`be_config` with one member, the run directory `source`, found in its parent directory.
"""
be_config(source::AbstractString, change::Function = identity) =
    be_config([Dict{String, Any}("run_directory" => source)], dirname(source), change)

"""
    be_main(config::AbstractString, root::AbstractString) -> String

The script's `main(config)` in its shared sandbox with `RESULTS_ROOT` set to `root`; the
run directory.
"""
function be_main(config::AbstractString, root::AbstractString)
    return withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(shared_sandbox(BE_SCRIPT), :main), config)
    end
end

"""
    be_run() -> NamedTuple

The smoke run on TD16's source run: `(; directory, root, source, config, before, after)`,
with the repository's files before and after it. Run on the first call.
"""
function be_run()
    haskey(BE_RUNS, "smoke") && return BE_RUNS["smoke"]
    source = mp_source_run()
    config = be_config(source)
    root = mktempdir()
    repository = pkgdir(CO2CaptureAdsorptionModels)
    before = smoke_repository_files(repository)
    directory = be_main(config, root)
    return BE_RUNS["smoke"] = (; directory, root, source, config, before, after = smoke_repository_files(repository))
end

"""
    be_sample(source::AbstractString, stride::Integer) -> Vector{Dict{String, String}}

The sample of the source run `source`: its admissible, non-warm-up points.csv rows in file
order, every `stride`-th from the first.
"""
function be_sample(source::AbstractString, stride::Integer)
    rows = mp_samples(source)
    return [row for (k, row) in enumerate(rows) if (k - 1) % stride == 0]
end

"""
    be_computed(point::AbstractDict, t_ads::Real, t_solve::Real) -> Bool

Whether the pair (point, t_solve) is computed under the design's rule: the point is in
the adsorption step and elapsed < elapsed + t_solve < t_ads (s).
"""
function be_computed(point::AbstractDict, t_ads::Real, t_solve::Real)
    elapsed = parse(Float64, point["elapsed_s"])
    return point["step"] == "ads" && elapsed < elapsed + t_solve < t_ads
end

"""
    be_expected(source::AbstractString, t_solve_s::AbstractVector{<:Real}, stride::Integer) -> NamedTuple

From the source run's points.csv and cycles.csv: `pairs`, the (run_id, cycle, point,
t_solve) of the computed pairs in the order of pairs.csv; `computed` and `skipped`, the
counts per value of `t_solve_s` (s); `skipped_ads`, the count per value of the skipped
pairs whose point is in the adsorption step.
"""
function be_expected(source::AbstractString, t_solve_s::AbstractVector{<:Real}, stride::Integer)
    cycles = Dict(row["cycle"] => row for row in mp_rows(joinpath(source, "cycles.csv")))
    pairs = Tuple{String, String, String, Float64}[]
    computed, skipped, skipped_ads = zeros(Int, length(t_solve_s)), zeros(Int, length(t_solve_s)), zeros(Int, length(t_solve_s))
    for point in be_sample(source, stride)
        t_ads = parse(Float64, cycles[point["cycle"]]["t_ads_committed_s"])
        for (i, t_solve) in enumerate(t_solve_s)
            if be_computed(point, t_ads, t_solve)
                computed[i] += 1
                push!(pairs, (basename(source), point["cycle"], point["point"], Float64(t_solve)))
            else
                skipped[i] += 1
                point["step"] == "ads" && (skipped_ads[i] += 1)
            end
        end
    end
    return (; pairs, computed, skipped, skipped_ads)
end

"""
    be_pair_key(row::AbstractDict) -> Tuple{String, String, String, Float64}

The (run_id, cycle, point, t_solve in s) of a pairs.csv row.
"""
be_pair_key(row::AbstractDict) = (row["run_id"], row["cycle"], row["point"], parse(Float64, row["t_solve_s"]))

"""
    be_median(values::AbstractVector{<:Real}) -> Real

The median of a non-empty `values`: the middle value of the sorted values, or (a + b) / 2
of the two middle values a, b for an even count.
"""
function be_median(values::AbstractVector{<:Real})
    sorted = sort(values)
    m = length(sorted)
    return isodd(m) ? sorted[(m + 1) ÷ 2] : (sorted[m ÷ 2] + sorted[m ÷ 2 + 1]) / 2
end

"""
    be_refusal(config::AbstractString) -> NamedTuple

Run the script on `config` in a new results root: `(; error, message, root_entries)`,
the error thrown (or `nothing`), its message and the entries of the root afterwards.
"""
function be_refusal(config::AbstractString)
    root = mktempdir()
    caught = try
        be_main(config, root)
        nothing
    catch error
        error
    end
    message = caught === nothing ? "" : sprint(showerror, caught)
    return (; error = caught, message, root_entries = readdir(root))
end

@testset "BE1: the smoke run end to end: run directory, config copy, provenance, well-formed pairs.csv and summary.toml, repository unchanged [plan: January design question 16; experiments rules]" begin
    run = be_run()
    @test isdir(run.directory)
    @test readdir(run.root) == [basename(run.directory)]
    @test startswith(basename(run.directory), "boundary_effect_")
    @test read(joinpath(run.directory, "config.toml")) == read(run.config)
    provenance = TOML.parsefile(joinpath(run.directory, "provenance.toml"))
    repository = pkgdir(CO2CaptureAdsorptionModels)
    @test provenance["commit"] == readchomp(`git -C $repository rev-parse HEAD`)
    @test provenance["dirty"] isa Bool
    @test provenance["manifest_sha256"] == bytes2hex(open(sha256, joinpath(repository, "Manifest.toml")))
    @test provenance["seed"] == TOML.parsefile(run.config)["seed"]
    @test haskey(provenance, "start_time")
    @test haskey(provenance, "end_time")
    pairs = joinpath(run.directory, "pairs.csv")
    @test smoke_csv_table(pairs).header == BE_COLUMNS
    rows = mp_rows(pairs)
    @test !isempty(rows)
    numeric = filter(!in(("run_id", "label")), BE_COLUMNS)
    @test all(row -> all(name -> tryparse(Float64, row[name]) !== nothing, numeric), rows)
    @test all(isfinite, smoke_csv_numbers(pairs))
    @test all(row -> row["run_id"] == basename(run.source), rows)
    summary = TOML.parsefile(joinpath(run.directory, "summary.toml"))
    @test summary["median"] isa AbstractString && !isempty(summary["median"])
    t_solve_s = TOML.parsefile(run.config)["t_solve_s"]
    @test [table["t_solve_s"] for table in summary["t_solve"]] == t_solve_s
    for table in summary["t_solve"]
        @test all(name -> table[name] isa Integer && table[name] >= 0, ("n", "skipped", "identical"))
    end
    @test run.before == run.after
end

@testset "BE2: the predictions without a boundary equal W19's predictions.csv of TD16's smoke run for the same points, bitwise [plan: January design question 16; W19, TD16]" begin
    run = be_run()
    w19 = mp_prediction_run()
    # Precondition: both smoke configs give the controller model the same numerics.
    @test TOML.parsefile(run.config)["controller"]["numerics"] == TOML.parsefile(w19.config)["controller"]["numerics"]
    @test w19.source == run.source
    predictions = Dict((row["run_id"], mp_key(row)...) => row for row in mp_rows(joinpath(w19.directory, "predictions.csv")))
    rows = mp_rows(joinpath(run.directory, "pairs.csv"))
    @test !isempty(rows)
    for row in rows
        predicted = predictions[(row["run_id"], mp_key(row)...)]
        for x in BE_OUTCOMES
            @test parse(Float64, row["$(x)_without"]) === parse(Float64, predicted[x])
        end
        @test (row["t_ads_s"], row["P_I_Pa"], row["tau_s"], row["elapsed_s"], row["label"]) ==
            (predicted["t_ads_s"], predicted["P_I_Pa"], predicted["tau_s"], predicted["elapsed_s"], predicted["label"])
    end
end

@testset "BE3: the predictions with the boundary equal predicted_outcome with [elapsed + t_solve] from the same state, recomputed here bitwise [plan: January design question 16; predicted_outcome, src/plant/controller.jl]" begin
    run = be_run()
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
    rows = mp_rows(joinpath(run.directory, "pairs.csv"))
    @test !isempty(rows)
    # Precondition: the boundary changes at least one prediction of the smoke source, so a
    # script that leaves it out cannot pass.
    @test any(row -> any(x -> parse(Float64, row["$(x)_with"]) !== parse(Float64, row["$(x)_without"]), BE_OUTCOMES), rows)
    for row in rows
        point, saved, cycle = samples[mp_key(row)], index[mp_key(row)], cycles[row["cycle"]]
        state = restrict_state(model, read_state(joinpath(run.source, saved["file"]), parse(Int, saved["record"]), ncells))
        position = CyclePosition(parse(Int, point["cycle"]), Symbol(point["step"]), parse(Float64, point["elapsed_s"]))
        decision = CycleDecision(parse(Float64, cycle["t_ads_committed_s"]), parse(Float64, cycle["P_I_committed_Pa"]))
        held = FeedInput(parse(Float64, point["y_feed"]), parse(Float64, point["v_feed_m_s"]))
        t_solve = parse(Float64, row["t_solve_s"])
        outcome = predicted_outcome(
            model, ControllerState(state, position, mp_ledger(point)), held, [position.elapsed + t_solve], decision,
        )
        for x in BE_OUTCOMES
            @test parse(Float64, row["$(x)_with"]) === getproperty(outcome, Symbol(x))
        end
        @test (row["t_ads_s"], row["P_I_Pa"]) == (cycle["t_ads_committed_s"], cycle["P_I_committed_Pa"])
        @test (row["tau_s"], row["elapsed_s"], row["label"]) == (point["tau_s"], point["elapsed_s"], point["label"])
    end
end

@testset "BE4: computed and skipped pairs per t_solve equal those derived from the source run's points.csv and cycles.csv under the design's rule, at stride 1 and 3 [plan: January design question 16]" begin
    run = be_run()
    smoke = TOML.parsefile(run.config)
    t_solve_s = Float64.(smoke["t_solve_s"])
    expected = be_expected(run.source, t_solve_s, smoke["stride"])
    # Preconditions: some pairs are computed and some skipped, a skip for the boundary's
    # position (an adsorption-step point) and one for the step occur, so that each part of
    # the rule is exercised.
    @test sum(expected.computed) > 0
    @test sum(expected.skipped_ads) > 0
    @test sum(expected.skipped) > sum(expected.skipped_ads)
    rows = mp_rows(joinpath(run.directory, "pairs.csv"))
    @test be_pair_key.(rows) == expected.pairs
    summary = TOML.parsefile(joinpath(run.directory, "summary.toml"))["t_solve"]
    @test [table["n"] for table in summary] == expected.computed
    @test [table["skipped"] for table in summary] == expected.skipped

    @testset "stride 3" begin
        stride = 3
        # Precondition: the stride leaves points out of the smoke source's sample.
        @test length(be_sample(run.source, stride)) < length(mp_samples(run.source))
        directory = be_main(be_config(run.source, c -> c["stride"] = stride), mktempdir())
        strided = be_expected(run.source, t_solve_s, stride)
        @test be_pair_key.(mp_rows(joinpath(directory, "pairs.csv"))) == strided.pairs
        tables = TOML.parsefile(joinpath(directory, "summary.toml"))["t_solve"]
        @test [table["n"] for table in tables] == strided.computed
        @test [table["skipped"] for table in tables] == strided.skipped
    end
end

@testset "BE5: summary.toml recomputed from pairs.csv matches exactly: counts, identical pairs, max and median of |d| [plan: January design question 16]" begin
    run = be_run()
    rows = mp_rows(joinpath(run.directory, "pairs.csv"))
    summary = TOML.parsefile(joinpath(run.directory, "summary.toml"))
    # The differences are with - without, bitwise.
    for row in rows, x in BE_OUTCOMES
        @test parse(Float64, row["d$x"]) === parse(Float64, row["$(x)_with"]) - parse(Float64, row["$(x)_without"])
    end
    for table in summary["t_solve"]
        selected = filter(row -> parse(Float64, row["t_solve_s"]) === Float64(table["t_solve_s"]), rows)
        @test table["n"] == length(selected)
        identical = count(row -> all(x -> parse(Float64, row["$(x)_with"]) === parse(Float64, row["$(x)_without"]), BE_OUTCOMES), selected)
        @test table["identical"] == identical
        isempty(selected) && continue
        for x in BE_OUTCOMES
            d = [abs(parse(Float64, row["d$x"])) for row in selected]
            @test Float64(table["max_abs_d$x"]) === maximum(d)
            @test Float64(table["median_abs_d$x"]) === be_median(d)
        end
    end
    # Precondition: by the design's rule on the source run, an odd and a non-zero even
    # count occur, so that both median rules are exercised.
    smoke = TOML.parsefile(run.config)
    expected = be_expected(run.source, Float64.(smoke["t_solve_s"]), smoke["stride"]).computed
    @test any(isodd, expected) && any(iseven, filter(>(0), expected))
end

@testset "BE6: the committed config's [controller.numerics] are the W19 pilot config's, and sources.toml's members are the six official W19 batch files' in the design's order [plan: January design question 16; W19 Sec. 2.15]" begin
    config = TOML.parsefile(BE_CONFIG)
    pilot = TOML.parsefile(BE_PILOT)
    @test isequal(config["controller"]["numerics"], pilot["controller"]["numerics"])
    @test config["inputs"]["batch"] == relpath(BE_SOURCES, pkgdir(CO2CaptureAdsorptionModels))
    @test !haskey(config["inputs"], "runs_root")
    members = TOML.parsefile(BE_SOURCES)["members"]
    @test members == [only(TOML.parsefile(batch)["members"]) for batch in BE_OFFICIAL_BATCHES]
    # The script reads the committed config's numerics as W19 reads the pilot's.
    sandbox = shared_sandbox(BE_SCRIPT)
    settings = call_sandbox(sandbox, :boundary_settings, TOML.parsefile(smoke_session_config(BE_CONFIG)))
    w19 = call_sandbox(shared_sandbox(MP_SCRIPT), :prediction_settings, TOML.parsefile(smoke_session_config(BE_PILOT)))
    @test isequal(settings.numerics, w19.numerics)
    @test settings.t_solve_s == Float64.(config["t_solve_s"])
    @test settings.stride == config["stride"]
end

@testset "BE7: a config with an empty t_solve_s, a t_solve <= 0, a stride of 0 or 1.5, or an unknown entry is refused, naming the value and unit, before a run directory is made [plan: January design question 16; experiments rules]" begin
    source = mp_source_run()
    cases = [
        ("t_solve_s empty", be_config(source, c -> c["t_solve_s"] = Float64[]), ["t_solve_s", "empty"]),
        ("a t_solve of 0", be_config(source, c -> c["t_solve_s"] = [2.0, 0.0]), ["t_solve_s", "0.0 s"]),
        ("a negative t_solve", be_config(source, c -> c["t_solve_s"] = [-1.0]), ["t_solve_s", "-1.0 s"]),
        ("stride 0", be_config(source, c -> c["stride"] = 0), ["stride", "got 0"]),
        ("stride 1.5", be_config(source, c -> c["stride"] = 1.5), ["stride", "got 1.5"]),
        ("unknown top-level entry", be_config(source, c -> c["extra"] = 1), ["extra"]),
        ("unknown [inputs] entry", be_config(source, c -> c["inputs"]["extra"] = "x"), ["inputs", "extra"]),
        ("unknown [controller] entry", be_config(source, c -> c["controller"]["extra"] = 1), ["controller", "extra"]),
        ("unknown [controller.numerics] entry", be_config(source, c -> c["controller"]["numerics"]["extra"] = 1), ["controller.numerics", "extra"]),
        ("unknown [execution] entry", be_config(source, c -> c["execution"]["extra"] = 1), ["execution", "extra"]),
    ]
    for (what, config, needles) in cases
        refused = be_refusal(config)
        @testset "$what" begin
            @test refused.error isa ArgumentError
            @test all(needle -> occursin(needle, refused.message), needles)
            @test isempty(refused.root_entries)
        end
    end
end
