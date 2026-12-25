# Tests W21-T1 to W21-T3 (W21 of docs/plans/mpc-interface-and-training-data.md, stage 3;
# the plan names W21 in Sec. 2.9 but lists no test): the timing and profile script
# experiments/predict_timing.jl for `predict_cycle` at a controller model's numerics, with
# its smoke config. No kept run and no criterion: the kept run's criterion, numerics levels,
# start state and machine are the user's decision, so the script only reports. Every run
# writes under mktempdir() with RESULTS_ROOT; nothing is written in the repository.
# Expected values come from determinism (the same inputs on a second model, the same
# config in a second root), the config rules and counts the config fixes, never from the
# timing outputs themselves.
#
# Interfaces these tests fix, where the plan names none (W20-W21 scoping brief):
# - A config holds `seed`, `[case]`, `[departures]`, `[decision_bounds]` (s, Pa),
#   `[start]` (`route = "initial_bed"`, the only route so far, and `tau`, the
#   adsorption step-local start of the timed predictions, s, on each level's step grid),
#   `[repeats]` (`discarded`, flagged compilation runs, and `timed`, each at least 1),
#   `[[numerics]]` (the levels: `name` and the entries of a `[controller.numerics]`),
#   `[[cases]]` (`name`, `cycles` 1 or 2, `feed` "constant" or "piecewise"),
#   `[piecewise_feed]` when a case uses it (`t`, `y_feed`, `flow_factor`, `t_end`, s and 1,
#   and `min_gap`, s) and `[execution]`.
# - Per level: one model, carrying the profiling hook; the start is the initial bed run
#   through pressurisation and adsorption to tau under the nominal decision and design feed
#   (untimed), with that stretch's ledger as head; each prediction is `predict_cycle` from
#   there under the nominal decision (and as next decision), with the design feed or the
#   piecewise trajectory from run time 0. Repeats run case after case, each case once per repeat.
# - Outputs: timed.csv (TIMED_COLUMNS), outcomes.csv (OUTCOME_COLUMNS, no timing),
#   profile.csv (PROFILE_COLUMNS, one row per ministep report), summary.csv (per level and
#   case over the timed repeats: min, median and max of wall_s) and load_timing.toml.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(smoke_session_config) || include("haghpanah2013/smoke_helpers.jl")
@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(identical) || include("plant/driver_helpers.jl")

if !@isdefined(PT_RUNS)
    const PT_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "predict_timing.jl")
    const PT_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "predict_timing_smoke.toml")
    const PT_TIMED_COLUMNS = ["level", "case", "repeat", "discarded", "wall_s", "compile_s", "recompile_s", "gc_s", "bytes", "maxrss_bytes"]
    const PT_OUTCOME_COLUMNS = [
        "level", "case", "repeat", "discarded", "cycles", "feed", "segments", "ministeps", "rejected", "Pu", "Re", "beta",
        "Pu_next", "Re_next", "beta_next",
    ]
    const PT_PROFILE_COLUMNS = [
        "level", "case", "repeat", "ministep", "dt_s", "success", "newton_iterations", "linear_iterations",
        "secondary_s", "equations_s", "linear_system_s", "linear_solve_s", "update_s", "convergence_s",
    ]
    # The profile columns that hold no time: identical between two runs of one config.
    const PT_PROFILE_DETERMINISTIC = 8
    const PT_RUNS = Dict{String, Any}()
end

"""
    pt_config(change::Function = identity) -> String

A session copy of the smoke config (`smoke_session_config`) changed by `change(parsed)`,
in a new temporary directory under the same file name.
"""
function pt_config(change::Function = identity)
    parsed = TOML.parsefile(smoke_session_config(PT_SMOKE))
    change(parsed)
    path = joinpath(mktempdir(), basename(PT_SMOKE))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    pt_main(config::AbstractString, root::AbstractString) -> String

The script's `main(config)` in its shared sandbox with `RESULTS_ROOT` set to `root`.
"""
function pt_main(config::AbstractString, root::AbstractString)
    return withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(shared_sandbox(PT_SCRIPT), :main), config)
    end
end

"""
    pt_runs() -> NamedTuple

The smoke config run twice, each in its own temporary root: `(; config, first, second,
roots, before, after)`, with the repository's files before and after. Run on first use.
"""
function pt_runs()
    haskey(PT_RUNS, "smoke") && return PT_RUNS["smoke"]
    config = pt_config()
    repository = pkgdir(CO2CaptureAdsorptionModels)
    before = smoke_repository_files(repository)
    roots = (mktempdir(), mktempdir())
    first = pt_main(config, roots[1])
    second = pt_main(config, roots[2])
    return PT_RUNS["smoke"] = (; config, first, second, roots, before, after = smoke_repository_files(repository))
end

"""
    pt_rows(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path` by column name, as text.
"""
function pt_rows(path::AbstractString)
    table = smoke_csv_table(path)
    return [Dict(zip(table.header, row)) for row in table.rows]
end

"""
    pt_refusal(config::AbstractString) -> NamedTuple

Run the script on `config` in a new results root: `(; error, message, root_entries)`.
"""
function pt_refusal(config::AbstractString)
    root = mktempdir()
    caught = try
        pt_main(config, root)
        nothing
    catch error
        error
    end
    message = caught === nothing ? "" : sprint(showerror, caught)
    return (; error = caught, message, root_entries = readdir(root))
end

@testset "W21-T1: the smoke config runs in two roots, every case and repeat timed and profiled, the non-timing outputs identical [experiment rules; determinism]" begin
    runs = pt_runs()
    parsed = TOML.parsefile(runs.config)
    levels = [level["name"] for level in parsed["numerics"]]
    cases = [case["name"] for case in parsed["cases"]]
    discarded, timed = parsed["repeats"]["discarded"], parsed["repeats"]["timed"]
    # The smoke config's shape: one level, the four cases, one discarded and two timed repeats.
    @test length(levels) == 1
    @test sort!([(case["cycles"], case["feed"]) for case in parsed["cases"]]) ==
        [(1, "constant"), (1, "piecewise"), (2, "constant"), (2, "piecewise")]
    @test (discarded, timed) == (1, 2)

    for (directory, root) in zip((runs.first, runs.second), runs.roots)
        smoke_run_checks(directory, root, runs.config)
        @test sort!(readdir(directory)) == sort!(
            [
                "config.toml", "provenance.toml", "load_timing.toml", "timed.csv", "outcomes.csv", "profile.csv", "summary.csv",
            ]
        )
        timed_table = smoke_csv_table(joinpath(directory, "timed.csv"))
        @test timed_table.header == PT_TIMED_COLUMNS
        outcome_table = smoke_csv_table(joinpath(directory, "outcomes.csv"))
        @test outcome_table.header == PT_OUTCOME_COLUMNS
        @test smoke_csv_table(joinpath(directory, "profile.csv")).header == PT_PROFILE_COLUMNS
        # One row per level, repeat and case, in that nesting; the first `discarded` repeats flagged.
        expected = [(level, case, string(r), string(r <= discarded)) for level in levels for r in 1:(discarded + timed) for case in cases]
        for table in (timed_table, outcome_table)
            rows = [Dict(zip(table.header, row)) for row in table.rows]
            @test [(row["level"], row["case"], row["repeat"], row["discarded"]) for row in rows] == expected
        end
        # Each prediction's accepted ministeps are its profile rows with success = true,
        # its rejected ones those with success = false, and it has some.
        profile = pt_rows(joinpath(directory, "profile.csv"))
        for row in pt_rows(joinpath(directory, "outcomes.csv"))
            mine = filter(p -> (p["level"], p["case"], p["repeat"]) == (row["level"], row["case"], row["repeat"]), profile)
            @test !isempty(mine)
            @test count(p -> p["success"] == "true", mine) == parse(Int, row["ministeps"]) > 0
            @test count(p -> p["success"] == "false", mine) == parse(Int, row["rejected"])
            @test [p["ministep"] for p in mine] == string.(1:length(mine))
            # Two-cycle cases report the second cycle's outcome; one-cycle cases leave it empty.
            spec = only(filter(c -> c["name"] == row["case"], parsed["cases"]))
            @test row["cycles"] == string(spec["cycles"]) && row["feed"] == spec["feed"]
            @test isempty(row["Pu_next"]) == (spec["cycles"] == 1)
        end
        # summary.csv: per level and case, over the timed repeats only.
        timed_rows = pt_rows(joinpath(directory, "timed.csv"))
        summary = pt_rows(joinpath(directory, "summary.csv"))
        @test [(row["level"], row["case"]) for row in summary] == [(level, case) for level in levels for case in cases]
        for row in summary
            walls = [
                parse(Float64, r["wall_s"]) for r in timed_rows
                    if (r["level"], r["case"], r["discarded"]) == (row["level"], row["case"], "false")
            ]
            @test length(walls) == timed == parse(Int, row["repeats"])
            @test parse(Float64, row["max_wall_s"]) == maximum(walls)
            @test parse(Float64, row["min_wall_s"]) == minimum(walls)
            # The median by its definition: the middle value, or the mean of the two middle ones.
            sorted, n = sort(walls), length(walls)
            middle = isodd(n) ? sorted[(n + 1) ÷ 2] : (sorted[n ÷ 2] + sorted[n ÷ 2 + 1]) / 2
            @test parse(Float64, row["median_wall_s"]) == middle
        end
    end
    # Nothing written in the repository.
    @test runs.after == runs.before
    # The outcomes are byte-identical between the two roots; so are the profile's
    # columns that hold no time.
    @test read(joinpath(runs.first, "outcomes.csv")) == read(joinpath(runs.second, "outcomes.csv"))
    profiles = [smoke_csv_table(joinpath(directory, "profile.csv")).rows for directory in (runs.first, runs.second)]
    @test length(profiles[1]) == length(profiles[2])
    @test [row[1:PT_PROFILE_DETERMINISTIC] for row in profiles[1]] == [row[1:PT_PROFILE_DETERMINISTIC] for row in profiles[2]]
end

@testset "W21-T2: each timed prediction equals a direct predict_cycle call on a second model with the same inputs [determinism; PI31]" begin
    sandbox = shared_sandbox(PT_SCRIPT)
    config = TOML.parsefile(pt_config())
    settings = call_sandbox(sandbox, :timing_settings, config)
    level = only(settings.levels)
    timed_model = call_sandbox(sandbox, :timing_model, settings, level, NamedTuple[])
    start = call_sandbox(sandbox, :prediction_start, timed_model, settings)
    # The second model and its start, built here from the config's values.
    (; p) = settings
    o = p.operating
    n = config["numerics"][1]
    b = config["decision_bounds"]
    direct_model = cycle_model(
        p; ncells = n["ncells"], max_dt = n["max_dt"], first_dt = n["first_dt"], min_dt = n["min_dt"],
        nonlinear_tolerance = n["nonlinear_tolerance"], simulator = Symbol(n["simulator"]),
        bounds = DecisionBounds(b["t_ads_min"], b["t_ads_max"], b["P_I_min"], b["P_I_max"]),
    )
    d, design = nominal_decision(p), nominal_feed(p)
    tau = config["start"]["tau"]
    state, position, press = advance(direct_model, initial_plant_state(direct_model), CyclePosition(1, :press, 0.0), o.t_press, d, design)
    state, position, ads = advance(direct_model, state, position, tau, d, design)
    head = combine([segment_ledger(direct_model, press), segment_ledger(direct_model, ads)])
    @test position == CyclePosition(1, :ads, tau)
    @test identical(start.state, state)
    @test identical(start.head, head)
    w = config["piecewise_feed"]
    piecewise = table_feed(w["t"], w["y_feed"], w["flow_factor"]; v_0 = o.v_feed, t_end = w["t_end"])
    for case in settings.cases
        timed = call_sandbox(sandbox, :timed_case, timed_model, start, case, settings, NamedTuple[])
        next_decision = case.cycles == 2 ? d : nothing
        direct = if case.feed === :constant
            predict_cycle(direct_model, state, position, head, d, design; cycles = case.cycles, next_decision)
        else
            predict_cycle(
                direct_model, state, position, head, d, piecewise; cycles = case.cycles, next_decision, t_run = 0.0,
                min_gap = w["min_gap"],
            )
        end
        @testset "$(case.name)" begin
            @test identical(timed.prediction.cycle.outcome, direct.cycle.outcome)
            @test identical(timed.prediction.cycle.state, direct.cycle.state)
            @test identical(timed.prediction.cycle.segments, direct.cycle.segments)
            @test (timed.prediction.next === nothing) == (case.cycles == 1)
            if case.cycles == 2
                @test identical(timed.prediction.next.outcome, direct.next.outcome)
                @test identical(timed.prediction.next.state, direct.next.state)
            end
        end
    end
end

@testset "W21-T3: config refusals name the entry and value, before any run directory is made [plan W11, unknown keys refused in every table; PF17]" begin
    refused = function (change::Function, needles::AbstractString...)
        outcome = pt_refusal(pt_config(change))
        @test outcome.error isa ArgumentError
        for needle in needles
            @test occursin(needle, outcome.message)
        end
        @test isempty(outcome.root_entries)
        return outcome.message
    end
    @test call_sandbox(shared_sandbox(PT_SCRIPT), :timing_settings, TOML.parsefile(pt_config())) isa NamedTuple
    # An unknown entry in every table.
    refused(c -> c["bogus"] = 1, "[config]", "bogus")
    for name in ("case", "decision_bounds", "start", "repeats", "piecewise_feed", "execution")
        refused(c -> c[name]["bogus"] = 1, "[$name]", "bogus")
    end
    refused(c -> c["numerics"][1]["bogus"] = 1, "[numerics.1]", "bogus")
    refused(c -> c["cases"][2]["bogus"] = 1, "[cases.2]", "bogus")
    # Missing tables and entries.
    refused(c -> delete!(c, "cases"), "[[cases]]")
    refused(c -> c["cases"] = Any[], "[[cases]]")
    refused(c -> delete!(c, "numerics"), "[[numerics]]")
    refused(c -> delete!(c, "piecewise_feed"), "[piecewise_feed]", "piecewise")
    refused(c -> delete!(c["start"], "tau"), "[start]", "tau")
    # Repeats.
    refused(c -> c["repeats"]["timed"] = 0, "[repeats] timed", "0")
    refused(c -> c["repeats"]["discarded"] = 0, "[repeats] discarded", "0")
    # Numerics off the step grid: tau, and a level whose report steps break the growth limit.
    refused(c -> c["start"]["tau"] = 4.3, "tau = 4.3 s", "step grid")
    refused(c -> c["numerics"][1]["first_dt"] = 0.0625, "first_dt = 0.0625 s", "growth limit")
    # Other values.
    refused(c -> c["start"]["route"] = "newton", "[start] route", "newton")
    refused(c -> c["cases"][1]["cycles"] = 3, "[cases.1] cycles", "3")
    refused(c -> c["cases"][1]["feed"] = "ramp", "[cases.1] feed", "ramp")
    refused(c -> c["cases"][2]["name"] = c["cases"][1]["name"], "listed twice")
    refused(c -> c["numerics"] = [c["numerics"][1], c["numerics"][1]], "listed twice")
    refused(c -> c["piecewise_feed"]["t_end"] = 150.0, "[piecewise_feed] t_end = 150.0 s")
    refused(c -> c["start"]["tau"] = 15.0, "tau = 15.0 s")
end

@testset "W21-T4: median_of is the middle value of an odd count and the mean of the two middle ones of an even count, in any order [definition of the median]" begin
    median_of = (values::AbstractVector{<:Real}) -> call_sandbox(shared_sandbox(PT_SCRIPT), :median_of, values)
    @test median_of([7.0]) == 7.0
    @test median_of([3.0, 1.0, 2.0]) == 2.0
    @test median_of([5.0, 1.0, 9.0, 4.0, 2.0]) == 4.0
    @test median_of([4.0, 1.0, 3.0, 2.0]) == 2.5
    @test median_of([10.0, 1.0]) == 5.5
end
