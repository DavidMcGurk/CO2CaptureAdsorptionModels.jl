# Test list 6 of docs/plans/pse-gaussian-processes.md (Sec. 11.6, approved 2026-12-27):
# the single decisions from known states, experiments/gp_single_decisions.jl with its
# configs, its report experiments/gp_single_decisions_report.jl and the member-config tool
# tools/gp_single_decisions_configs.jl; rows SD1, SD3, SD5 (the physics call), SD6-SD14, and
# SD12a, SD12b, SD12c of test list 16 (Sec. 11.16; SD12b and SD12c run their timing in a 2-thread
# child Julia).
# SD2, SD4 and SD5's evaluator rows are in test/gp_data.jl, test/gp_models.jl. Test list 8
# (Sec. 11.8): check_fit_physics with a W19 physics batch (PB5, without the fixture). Test list
# 10 (Sec. 11.10): the fits and their inputs read from the results root in use (RR5). The fixture
# is that of test/gp_single_decisions_helpers.jl, all under mktempdir(); runs write under
# temporary results roots; nothing is written in the repository and nothing reads results/.
# Expected values come from the source runs' own files, the package's verified functions
# called here on second models (`search_decision`, `predicted_outcome`, `predict_cycle`,
# `run_bootstrap`, `run_resamples`), the configs, the plan's rules and hand computations
# on hand-made rows, never from the output under test.
#
# Interfaces these tests fix, where the list names none (PR 2 design of 2026-12-27):
# - experiments/gp_single_decisions.jl defines `decisions_settings(config, repository)`
#   (reads the config, its closed-loop config and its physics config only; fields `seed`,
#   `purpose`, `state_source`, `slice`, `closed_loop` with `path`, `sha256`, `t_solve` (s)
#   and `search` (a `ControllerSettings`: Pu_min, omega, scales, NOMAD), `alphas`, `psis`
#   (0, then `margin` of each alpha in config order), `workers`, `cache`, `timing`);
#   `decision_inputs(settings, repository)` (every other check; fields `fits` (model =>
#   (; Pu, Re, beta) of GPFit), `states` (the slice's rows)); `default_hooks()`, the named
#   tuple `(; load_state, restrict, physics, gp, plant)` of `read_state`, `restrict_state`,
#   `predicted_outcome`, `gp_candidate_predictions` and `predict_cycle`, through which every
#   such call of the script goes; `state_context(inputs, settings, state; hooks)` (fields
#   used here: `tau`, `committed`, `bounds`, `o`); `state_step(context, settings, fits;
#   hooks)` returning `(; decisions, candidates, reproduction, timing, stop, stop_message)`,
#   the rows of the output files as vectors of their CSV fields in column order, and the
#   error message that ends the member when `stop` (else ""); and `main(config;
#   root, repository, hooks)` returning the run directory. M1 makes no physics call and
#   restricts no state; the reference is the physics call at psi = 0.
# - Configs: `seed`, `purpose` (smoke, pilot, kept or timing), `state_source`, `[inputs]`
#   (`states`, `slice` = [first, last] rows, `closed_loop`, `physics` (an mpc_predictions
#   config whose [controller.numerics] is the controller model's; B2 of the design)),
#   `[fits.<model>]` (`Pu`, `Re`, `beta`: fit run directories), `[margins] alphas`,
#   `[decisions]` (`workers`, `cache`; for timing `cache` only, the worker count being the
#   closed-loop config's, test list 16), `[timing]` (`states`, `warmup`; timing only) and
#   `[execution]`.
# - Outputs: decisions.csv, candidates.csv, reproduction.csv, timing.csv (columns
#   `SD_*_COLUMNS` of the helpers; decisions.csv tells predicted and realised values apart
#   by the suffixes _predicted and _realised, B10), sources.toml (label, state_source,
#   states and states_sha256, slice, closed_loop and closed_loop_sha256, physics and
#   physics_sha256, Pu_min, omega, t_solve_s, fits by model and output, runs; B5; and
#   states_rows, the states file's row count, added 2026-12-28) beside
#   config.toml and provenance.toml (with state_source); in timing mode
#   decision_timing.csv, decision_timing_summary.csv and hardware.toml instead.
# - The report: `main(config; root, repository)` on the batches named by
#   decisions_report_*.toml (`seed`, `[inputs] batches`, `[bootstrap] B`), writing
#   rates_<state_source>.csv and recovery_<state_source>.csv per state source.
# - The tool: `main(design, output; repository)` writes decisions_<set>_<k>.toml and
#   cluster/gp_single_decisions_<set>.toml into the empty or absent `output`.
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using Test
using TOML

@isdefined(sd_fixture) || include("gp_single_decisions_helpers.jl")

"""
    sd_keys(rows::AbstractVector{<:AbstractDict}) -> Vector{Tuple{String, String, String, String, String}}

The (run_id, cycle, point, model, alpha) of each decisions.csv row.
"""
sd_keys(rows::AbstractVector{<:AbstractDict}) = [(r["run_id"], r["cycle"], r["point"], r["model"], r["alpha"]) for r in rows]

"""
    sd_expected_keys(states::AbstractVector, models::Tuple, alphas::AbstractVector{<:Real}) -> Vector{Tuple{String, String, String, String, String}}

The decisions.csv keys of `states` ((run_id, cycle, point, stratum) tuples) in the stated
order: per state, each of `models` at psi = 0 then at increasing alpha, then the reference
at psi = 0 (test list 6, Outputs).
"""
function sd_expected_keys(states::AbstractVector, models::Tuple, alphas::AbstractVector{<:Real})
    keys = Tuple{String, String, String, String, String}[]
    for (run, cycle, point, _) in states
        for m in models, a in [nothing; sort(alphas)]
            push!(keys, (run, string(cycle), string(point), m, a === nothing ? "" : string(a)))
        end
        push!(keys, (run, string(cycle), string(point), SD_REFERENCE, ""))
    end
    return keys
end

"""
    sd_identical(a::PlantState, b::PlantState) -> Bool

Whether two plant states hold the same bed values bit for bit.
"""
sd_identical(a::PlantState, b::PlantState) = all(fieldnames(BedState)) do name
    x, y = getfield(a.bed, name), getfield(b.bed, name)
    size(x) == size(y) && all(k -> x[k] === y[k], eachindex(x, y))
end

"""
    sd_controller_model(source::NamedTuple) -> CycleModel

A new controller model of `source` (`sd_source`): its `p_controller` on the
[controller.numerics] of experiments/configs/mpc_predictions_smoke.toml, with its decision bounds.
"""
function sd_controller_model(source::NamedTuple)
    n = TOML.parsefile(SD_W19_SMOKE)["controller"]["numerics"]
    return cycle_model(
        source.p_controller; ncells = n["ncells"], max_dt = n["max_dt"], first_dt = n["first_dt"], min_dt = n["min_dt"],
        nonlinear_tolerance = n["nonlinear_tolerance"], simulator = Symbol(n["simulator"]), bounds = source.settings.bounds,
    )
end

"""
    sd_find_keys(dict::AbstractDict, names::Tuple) -> Vector{String}

The keys among `names` found anywhere in the nested tables of `dict`.
"""
function sd_find_keys(dict::AbstractDict, names::Tuple)
    found = String[]
    for (k, v) in dict
        k in names && push!(found, k)
        v isa AbstractDict && append!(found, sd_find_keys(v, names))
    end
    return found
end

@testset "SD1 (a): the smoke config reads t_solve 5.0 s, omega 0.7, Pu_min, the scales and NOMAD from the named W21c member config, none from itself; psi = 0 and margin(alpha) [plan :82, :227; test list 6 SD1, question 5]" begin
    w21c = TOML.parsefile(SD_W21C)
    # The values the list names (w21c_current_b4_w1.toml :155, :28, :27, :58).
    @test (w21c["timing"]["t_solve"], w21c["controller"]["omega"], w21c["controller"]["Pu_min"]) == (5.0, 0.7, 0.9)
    @test w21c["controller"]["search"]["max_evaluations"] == 20
    committed = TOML.parsefile(SD_SMOKE)
    @test normpath(joinpath(SD_ROOT, committed["inputs"]["closed_loop"])) == normpath(SD_W21C)
    @test committed["purpose"] == "smoke" && committed["state_source"] == "full_state"
    @test isempty(sd_find_keys(committed, ("t_solve", "omega", "Pu_min", "t_ads_scale", "P_I_scale", "max_evaluations", "search", "nomad", "decision_bounds")))
    settings = sd_call(:decisions_settings, committed, SD_ROOT)
    @test settings.closed_loop.t_solve == 5.0
    @test settings.closed_loop.search.omega == 0.7
    @test settings.closed_loop.search.Pu_min == 0.9
    @test settings.closed_loop.search.t_ads_scale == w21c["controller"]["t_ads_scale"]
    @test settings.closed_loop.search.P_I_scale == w21c["controller"]["P_I_scale"]
    @test settings.closed_loop.search.nomad.max_evaluations == 20
    @test settings.closed_loop.search.nomad.block_size == w21c["controller"]["search"]["block_size"]
    @test settings.closed_loop.sha256 == sd_sha256(SD_W21C)
    # Smoke size (SD13): alphas [0.05]; psi = 0 always, then margin of each alpha, exactly.
    @test settings.alphas == [0.05]
    @test settings.psis == [0.0; [margin(a) for a in settings.alphas]]
    @test settings.workers >= 1
end

@testset "SD1 (b): configs are refused, naming the entry, by decisions_settings: unknown or missing entries, values typed that belong to the closed-loop config, alphas, workers, state_source, timing rules [test list 6 SD1; experiment rules]" begin
    base = TOML.parsefile(SD_SMOKE)
    cases = Tuple{String, Function, Vector{String}}[
        ("unknown top-level entry", c -> c["extra"] = 1, ["extra"]),
        ("unknown [inputs] entry", c -> c["inputs"]["extra"] = "x", ["inputs", "extra"]),
        ("missing [inputs] states", c -> delete!(c["inputs"], "states"), ["states"]),
        ("missing [inputs] physics", c -> delete!(c["inputs"], "physics"), ["physics"]),
        ("omega typed in the decisions config", c -> c["decisions"]["omega"] = 0.7, ["omega"]),
        ("t_solve typed in the decisions config", c -> c["t_solve"] = 5.0, ["t_solve"]),
        ("Pu_min typed in the decisions config", c -> c["margins"]["Pu_min"] = 0.9, ["Pu_min"]),
        ("NOMAD settings typed in the decisions config", c -> c["search"] = Dict("max_evaluations" => 20), ["search"]),
        ("unknown [margins] entry", c -> c["margins"]["extra"] = 1, ["margins", "extra"]),
        ("fit table without beta", c -> delete!(c["fits"]["M1"], "beta"), ["M1", "beta"]),
        ("fit table with an unknown output", c -> c["fits"]["M1"]["Re_omega"] = "x", ["Re_omega"]),
        ("unknown model", c -> c["fits"]["M5"] = copy(c["fits"]["M1"]), ["M5"]),
        ("alphas repeated", c -> c["margins"]["alphas"] = [0.05, 0.05], ["alphas"]),
        ("alpha 0", c -> c["margins"]["alphas"] = [0.0], ["alphas", "0.0"]),
        ("alpha 1", c -> c["margins"]["alphas"] = [1.0], ["alphas", "1.0"]),
        ("workers 0", c -> c["decisions"]["workers"] = 0, ["workers"]),
        ("unknown purpose", c -> c["purpose"] = "other", ["purpose", "other"]),
        ("state_source no_correction (W19's pass not implemented)", c -> c["state_source"] = "no_correction", ["no_correction", "not implemented"]),
        ("unknown state_source", c -> c["state_source"] = "estimated", ["state_source", "estimated"]),
        ("[timing] with purpose smoke", c -> c["timing"] = Dict("states" => 1, "warmup" => 1), ["timing"]),
        ("purpose timing without [timing]", c -> (c["purpose"] = "timing"; c["decisions"]["cache"] = false; delete!(c["decisions"], "workers")), ["timing"]),
        ("timing with the cache on", c -> (c["purpose"] = "timing"; c["timing"] = Dict("states" => 1, "warmup" => 1); c["decisions"]["cache"] = true; delete!(c["decisions"], "workers")), ["cache"]),
        ("timing with two Julia threads (one closed-loop worker)", c -> (c["purpose"] = "timing"; c["timing"] = Dict("states" => 1, "warmup" => 1); c["decisions"]["cache"] = false; delete!(c["decisions"], "workers"); c["execution"]["julia_threads"] = 2), ["julia_threads"]),
        ("timing with two BLAS threads", c -> (c["purpose"] = "timing"; c["timing"] = Dict("states" => 1, "warmup" => 1); c["decisions"]["cache"] = false; delete!(c["decisions"], "workers"); c["execution"]["blas_threads"] = 2), ["blas_threads"]),
        ("timing with workers typed (read from the closed-loop config, SD12a)", c -> (c["purpose"] = "timing"; c["timing"] = Dict("states" => 1, "warmup" => 1); c["decisions"]["cache"] = false; c["decisions"]["workers"] = 2), ["workers"]),
        ("closed-loop config missing", c -> c["inputs"]["closed_loop"] = "experiments/configs/closed_loop/no_such.toml", ["no_such.toml"]),
        # B2: the smoke physics config's [controller.numerics] (ncells 5) are not W21c's (ncells 30).
        ("pilot with physics numerics other than the closed loop's (B2)", c -> c["purpose"] = "pilot", ["[controller.numerics]", "pilot"]),
        ("kept with physics numerics other than the closed loop's (B2)", c -> c["purpose"] = "kept", ["[controller.numerics]", "kept"]),
    ]
    for (what, change, needles) in cases
        config = deepcopy(base)
        change(config)
        caught = try
            sd_call(:decisions_settings, config, SD_ROOT)
            nothing
        catch error
            error
        end
        @testset "$what" begin
            @test caught isa ArgumentError
            @test caught !== nothing && all(n -> occursin(n, sprint(showerror, caught)), needles)
        end
    end
    @testset "pilot whose physics config has the closed loop's [controller.numerics] is accepted (B2)" begin
        config = deepcopy(base)
        config["purpose"] = "pilot"
        config["inputs"]["physics"] = sd_physics_config(TOML.parsefile(SD_W21C)["controller"]["numerics"])
        settings = sd_call(:decisions_settings, config, SD_ROOT)
        @test settings.purpose == "pilot"
        @test settings.physics.numerics == settings.closed_loop.settings.controller_numerics
    end
end

@testset "SD1 (c): main refuses, before a run directory is made, fits, states, bounds and timing that do not fit the source runs [test list 6 SD1; plan :82, :227, :233-234; experiment rules]" begin
    fixture = sd_fixture()
    nominal = sd_source(fixture.runs.nominal)
    # Preconditions on the fixture: every listed state admissible at t_solve = 5.0 s; the
    # point (r8, cycle 2, point 7) admissible at the training flag (2 s) but not at 5.0 s.
    for (run, cycle, point, _) in fixture.state_keys
        source = run == fixture.run_ids.nominal ? nominal : sd_source(fixture.runs.departure)
        s = sd_state_inputs(source, cycle, point)
        @test sd_point(source, cycle, point)["label"] == "decision"
        @test s.committed.t_ads >= s.tau + 5.0
    end
    flag_only = sd_state_inputs(nominal, 2, 7)
    @test sd_point(nominal, 2, 7)["admissible"] == "true" && sd_point(nominal, 2, 7)["label"] == "decision"
    @test flag_only.tau + 2.0 <= flag_only.committed.t_ads < flag_only.tau + 5.0
    # A fit run copied and edited: its directory.
    edited_fit = function (directory::AbstractString, edit::Function)
        copy = joinpath(mktempdir(), basename(directory))
        cp(directory, copy)
        edit(copy)
        return copy
    end
    edit_toml = (path::AbstractString, edit::Function) -> sd_write_toml(path, edit(TOML.parsefile(path)))
    m2_no_physics = edited_fit(fixture.fits["M2"]["Pu"], d -> edit_toml(joinpath(d, "config.toml"), c -> (c["inputs"]["physics"] = ""; c)))
    m2_other_source = edited_fit(fixture.fits["M2"]["Pu"], d -> edit_toml(joinpath(d, "config.toml"), c -> (c["inputs"]["state_source"] = "no_correction"; c)))
    m1_unknown_input = edited_fit(
        fixture.fits["M1"]["Pu"], function (d::AbstractString)
            edit_toml(joinpath(d, "fit.toml"), f -> (f["inputs"] = replace(f["inputs"], "y_feed" => "Re_previous"); f))
            edit_toml(joinpath(d, "config.toml"), c -> (c["model"]["inputs"] = replace(c["model"]["inputs"], "y_feed" => "Re_previous"); c))
        end
    )
    states_with = function (rows::Vector{String})
        path = joinpath(mktempdir(), "states.csv")
        write(path, "run_id,cycle,point,stratum\n" * join(rows, "\n") * "\n")
        return path
    end
    # 5.5 s lies on a closed-loop plant grid of max_dt 0.5 s, not on the source runs' (1.0 s).
    @test nominal.config["numerics"]["max_dt"] == 1.0
    t_solve_off_grid = sd_closed_loop(
        joinpath(mktempdir(), "closed_loop_t_solve_5_5.toml"), joinpath(fixture.runs.nominal, "config.toml");
        change = c -> (c["numerics"]["max_dt"] = 0.5; c["timing"]["t_solve"] = c["timing"]["fine"] = c["timing"]["coarse"] = 5.5),
    )
    synthetic_fitting_run = "mpc_training_1_1ec2d8c"
    one_row = (c::AbstractDict) -> (c["inputs"]["slice"] = [1, 1]; c)
    cases = [
        ("a fit whose kind is not its model's", sd_config(; models = ("M1",), fits = Dict("M1" => fixture.fits["M2"])), ["kind", "M2"]),
        ("a fit whose output is not its key", sd_config(; models = ("M1",), change = c -> c["fits"]["M1"]["Pu"] = fixture.fits["M1"]["Re"]), ["output", "Re"]),
        ("an M2 fit with another state_source", sd_config(; models = ("M2",), change = c -> c["fits"]["M2"]["Pu"] = m2_other_source), ["state_source", "no_correction"]),
        ("an M2 fit without physics settings", sd_config(; models = ("M2",), change = c -> c["fits"]["M2"]["Pu"] = m2_no_physics), ["physics"]),
        ("a fit input not in gp_fixed", sd_config(; models = ("M1",), change = c -> c["fits"]["M1"]["Pu"] = m1_unknown_input), ["Re_previous"]),
        ("a state not from a test run", sd_config(; states = states_with(["$synthetic_fitting_run,3,3,1"]), change = one_row), [synthetic_fitting_run, "test"]),
        ("a state from a fit's fitting runs", sd_config(; models = ("M1",), fits = Dict("M1" => fixture.fits_alt)), [fixture.run_ids.nominal, "fitting"]),
        ("[decision_bounds] of the closed-loop config differing from the source runs'", sd_config(; closed_loop = SD_W21C), ["decision_bounds"]),
        ("t_solve not a multiple of the source runs' max_dt", sd_config(; closed_loop = t_solve_off_grid), ["t_solve", "max_dt"]),
        ("a state admissible by the training flag only", sd_config(; states = states_with(["$(fixture.run_ids.nominal),2,7,1"]), change = one_row), ["admissible", "t_solve"]),
        ("a slice outside the states file", sd_config(; change = c -> c["inputs"]["slice"] = [3, 5]), ["slice"]),
        ("state_source no_correction", sd_config(; change = c -> c["state_source"] = "no_correction"), ["no_correction", "not implemented"]),
        ("julia_threads other than the process's", sd_config(; change = c -> c["execution"]["julia_threads"] = Threads.nthreads() + 1), ["julia_threads"]),
    ]
    for (what, config, needles) in cases
        refused = sd_refusal(root -> sd_main(config, root))
        @testset "$what" begin
            @test refused.error isa ArgumentError
            @test all(n -> occursin(n, refused.message), needles)
            @test isempty(refused.root_entries)
        end
    end
    @testset "a source run whose regenerated feed differs from its feed.csv" begin
        feed = joinpath(fixture.runs.nominal, "feed.csv")
        lines = split(read(feed, String), '\n')
        changed = (text::AbstractString) -> begin
            parts = split(text, '\n')
            fields = split(parts[3], ',')
            fields[3] = string(nextfloat(parse(Float64, fields[3])))
            parts[3] = join(fields, ',')
            join(parts, '\n')
        end
        @test split(lines[1], ',')[3] == "y_feed"
        refused = sd_with_change(changed, feed, () -> sd_refusal(root -> sd_main(sd_config(), root)))
        @test refused.error isa ArgumentError
        @test occursin("feed.csv", refused.message) && occursin(fixture.run_ids.nominal, refused.message)
        @test isempty(refused.root_entries)
    end
end

@testset "SD1 (d): the report config is refused, naming the entry, for B < 1, a B that is not an integer, no seed and an unknown or missing entry; the committed smoke config is read as written [test list 6 SD1; experiment rules]" begin
    committed = TOML.parsefile(SD_REPORT_SMOKE)
    settings = call_sandbox(sd_report(), :report_settings, committed)
    @test (settings.seed, settings.B, settings.batches) == (committed["seed"], committed["bootstrap"]["B"], committed["inputs"]["batches"])
    cases = Tuple{String, Function, Vector{String}}[
        ("B = 0", c -> c["bootstrap"]["B"] = 0, ["B", "0"]),
        ("B = -1", c -> c["bootstrap"]["B"] = -1, ["B", "-1"]),
        ("B = 2.5", c -> c["bootstrap"]["B"] = 2.5, ["B", "2.5"]),
        ("B = true", c -> c["bootstrap"]["B"] = true, ["B", "true"]),
        ("no seed", c -> delete!(c, "seed"), ["seed"]),
        ("a negative seed", c -> c["seed"] = -1, ["seed", "-1"]),
        ("no [bootstrap] B", c -> delete!(c["bootstrap"], "B"), ["bootstrap", "B"]),
        ("unknown top-level entry", c -> c["extra"] = 1, ["extra"]),
        ("unknown [bootstrap] entry", c -> c["bootstrap"]["extra"] = 1, ["bootstrap", "extra"]),
        ("no batches", c -> c["inputs"]["batches"] = String[], ["batches"]),
    ]
    for (what, change, needles) in cases
        config = deepcopy(committed)
        change(config)
        caught = try
            call_sandbox(sd_report(), :report_settings, config)
            nothing
        catch error
            error
        end
        @testset "$what" begin
            @test caught isa ArgumentError
            @test caught !== nothing && all(n -> occursin(n, sprint(showerror, caught)), needles)
        end
    end
    @testset "main refuses B = 0 before a run directory is made" begin
        refused = sd_refusal(root -> sd_report_main(sd_report_config(["fixture_batch"]; B = 0), root))
        @test refused.error isa ArgumentError
        @test occursin("B", refused.message)
        @test isempty(refused.root_entries)
    end
end

@testset "SD1 (e): for pilot and kept, every M2-M4 fit's physics table is the predictions.csv of a finished mpc_predictions run with the config's [controller.numerics] and state_source; for kept its source runs are the launch's; M1 is not checked [test list 6 SD1; B2 of the PR 2 design]" begin
    fixture = sd_fixture()
    # Through decision_inputs: the fixture's M2 fits name the stub table physics.csv, which is no mpc_predictions run.
    physics_cl = sd_physics_config(TOML.parsefile(SD_W21C)["controller"]["numerics"])
    for purpose in ("pilot", "kept")
        config = sd_config(; models = ("M1", "M2"), change = c -> (c["purpose"] = purpose; c["inputs"]["physics"] = physics_cl))
        settings = sd_settings(config)
        caught = try
            sd_call(:decision_inputs, settings, SD_ROOT)
            nothing
        catch error
            error
        end
        @testset "$purpose: the fixture's M2 fits are refused" begin
            @test caught isa ArgumentError
            @test caught !== nothing && all(n -> occursin(n, sprint(showerror, caught)), ["[fits.M2]", "physics.csv", "mpc_predictions"])
        end
    end
    @testset "smoke: the fixture's M2 fits are accepted" begin
        settings = sd_settings(sd_config(; models = ("M1", "M2")))
        @test sort!(collect(keys(sd_call(:decision_inputs, settings, SD_ROOT).fits))) == ["M1", "M2"]
    end
    # Each rule on its own, through check_fit_physics on copies of the fixture's W19 smoke run
    # (mpc_predictions_smoke.toml on the nominal source run; its source run ID is r8's).
    smoke = sd_settings(sd_config(; models = ("M1",)))
    w19_copy = function (edit::Function)
        directory = joinpath(mktempdir(), basename(dirname(fixture.w19)))
        cp(dirname(fixture.w19), directory)
        edit(directory)
        return joinpath(directory, "predictions.csv")
    end
    edit_toml = (path::AbstractString, edit::Function) -> sd_write_toml(path, edit(TOML.parsefile(path)))
    unfinished = w19_copy(d -> edit_toml(joinpath(d, "provenance.toml"), p -> (delete!(p, "end_time"); p)))
    other_numerics = w19_copy(d -> edit_toml(joinpath(d, "config.toml"), c -> (c["controller"]["numerics"]["ncells"] += 1; c)))
    renamed = w19_copy(d -> mv(joinpath(d, "predictions.csv"), joinpath(d, "predictions_copy.csv")))
    renamed = joinpath(dirname(renamed), "predictions_copy.csv")
    restored = (table::AbstractString) -> Dict(
        "M1" => Dict("Pu" => (; settings = (; inputs = Dict("physics" => "")))),
        "M2" => Dict("Pu" => (; settings = (; inputs = Dict("physics" => table)))),
    )
    launch = (; infos = [(; run_id = fixture.run_ids.nominal), (; run_id = fixture.run_ids.departure)])
    other_launch = (; infos = [(; run_id = fixture.run_ids.departure)])
    check = function (purpose::AbstractString, table::AbstractString; runs::NamedTuple = launch, state_source::AbstractString = "full_state")
        settings = merge(smoke, (; purpose, state_source))
        return sd_refusal(_ -> sd_call(:check_fit_physics, settings, restored(table), runs, SD_ROOT))
    end
    @test check("kept", w19_copy(identity)).error === nothing
    @test check("pilot", w19_copy(identity)).error === nothing
    @test check("pilot", w19_copy(identity); runs = other_launch).error === nothing
    @test check("smoke", fixture.physics).error === nothing
    cases = [
        ("kept", "a table that is not a predictions.csv", fixture.physics, launch, "full_state", ["[fits.M2] Pu", "mpc_predictions"]),
        ("pilot", "a table that is not a predictions.csv", fixture.physics, launch, "full_state", ["[fits.M2] Pu", "mpc_predictions"]),
        ("kept", "a predictions.csv under another name", renamed, launch, "full_state", ["predictions_copy.csv", "mpc_predictions"]),
        ("kept", "a run without end_time", unfinished, launch, "full_state", ["end_time"]),
        ("pilot", "a run without end_time", unfinished, launch, "full_state", ["end_time"]),
        ("kept", "other [controller.numerics]", other_numerics, launch, "full_state", ["[controller.numerics]"]),
        ("pilot", "other [controller.numerics]", other_numerics, launch, "full_state", ["[controller.numerics]"]),
        ("kept", "another state_source", w19_copy(identity), launch, "no_correction", ["state_source", "no_correction"]),
        ("pilot", "another state_source", w19_copy(identity), launch, "no_correction", ["state_source", "no_correction"]),
        ("kept", "source runs not of the launch", w19_copy(identity), other_launch, "full_state", ["source runs", "launch"]),
    ]
    for (purpose, what, table, runs, state_source, needles) in cases
        refused = check(purpose, table; runs, state_source)
        @testset "$purpose: $what" begin
            @test refused.error isa ArgumentError
            @test all(n -> occursin(n, refused.message), needles)
        end
    end
end

@testset "PB5: check_fit_physics with a W19 physics batch checks every member as it checks a single table, and refuses a member dirty or not on origin/main for pilot and kept only [PSE GP plan test list 8, PB5; test list 6 SD1 (e)]" begin
    script = sd_script()
    predictions = sandbox_global(script, :PREDICTIONS)
    numerics = Base.invokelatest(sandbox_global(predictions, :prediction_settings), TOML.parsefile(SD_W19_SMOKE)).numerics
    parent = mktempdir()
    ids = ["mpc_training_r8_1ec2d8c", "mpc_training_r9_1ec2d8c"]
    rows = [[(; run_id = id, cycle = 3, point = p, Pu = 0.9 + 0.01 * p, Re = 0.8, beta = 0.001) for p in 1:2] for id in ids]
    # A two-member batch whose configs are copies of the smoke physics config (the settings'
    # numerics); `member` changes the batch's member tables, `second` the second run's
    # config and `both` both runs' configs.
    batch_of = function (name::AbstractString; member::Function = (k, m) -> m, second::Function = identity, both::Function = identity, end_time::Bool = true)
        root = mkpath(joinpath(parent, name, "runs"))
        names = ["mpc_predictions_A_3504ad6", "mpc_predictions_B_3504ad6"]
        pb_w19_run(root, names[1], rows[1]; config = SD_W19_SMOKE, change = both)
        pb_w19_run(root, names[2], rows[2]; config = SD_W19_SMOKE, change = c -> second(both(c)), end_time)
        return Dict{String, Any}("physics" => pb_w19_batch(joinpath(parent, name, "batch.toml"), names; change = member), "physics_runs_root" => root)
    end
    restored = (inputs::AbstractDict) -> Dict(
        "M1" => Dict("Pu" => (; settings = (; inputs = Dict("physics" => "")))),
        "M2" => Dict("Pu" => (; settings = (; inputs))),
    )
    launch = (; infos = [(; run_id = id) for id in ids])
    other_launch = (; infos = [(; run_id = ids[1])])
    check = function (purpose::AbstractString, inputs::AbstractDict; runs::NamedTuple = launch, state_source::AbstractString = "full_state")
        settings = (; purpose, state_source, physics = (; numerics))
        return sd_refusal(_ -> call_sandbox(script, :check_fit_physics, settings, restored(inputs), runs, SD_ROOT))
    end
    clean = batch_of("clean")
    dirty = batch_of("dirty"; member = (k, m) -> (k == 2 && (m["dirty"] = true); m))
    off_main = batch_of("off_main"; member = (k, m) -> (k == 2 && (m["on_origin_main"] = false); m))
    @test check("pilot", clean).error === nothing
    @test check("kept", clean).error === nothing
    @test check("pilot", clean; runs = other_launch).error === nothing
    @test check("smoke", dirty).error === nothing
    @test check("smoke", off_main).error === nothing
    other_numerics = batch_of("numerics"; both = c -> (c["controller"]["numerics"]["ncells"] += 1; c))
    cases = [
        ("pilot", "a dirty member", dirty, launch, "full_state", ["[fits.M2] Pu", "w19_member_2", "dirty"]),
        ("kept", "a dirty member", dirty, launch, "full_state", ["[fits.M2] Pu", "w19_member_2", "dirty"]),
        ("pilot", "a member not on origin/main", off_main, launch, "full_state", ["[fits.M2] Pu", "w19_member_2", "on_origin_main"]),
        ("kept", "a member not on origin/main", off_main, launch, "full_state", ["[fits.M2] Pu", "w19_member_2", "on_origin_main"]),
        ("kept", "a member without end_time", batch_of("unfinished"; end_time = false), launch, "full_state", ["[fits.M2] Pu", "w19_member_2", "end_time"]),
        ("pilot", "members with other [controller.numerics] than the config's", other_numerics, launch, "full_state", ["[fits.M2] Pu", "w19_member_1", "[controller.numerics]"]),
        ("kept", "members with other [controller.numerics] than the config's", other_numerics, launch, "full_state", ["[fits.M2] Pu", "w19_member_1", "[controller.numerics]"]),
        ("kept", "another state_source", clean, launch, "no_correction", ["[fits.M2] Pu", "state_source", "no_correction"]),
        ("kept", "a member's source runs not of the launch", clean, other_launch, "full_state", ["[fits.M2] Pu", "w19_member_2", "source runs", "launch"]),
        ("kept", "a batch without physics_runs_root", Dict{String, Any}("physics" => clean["physics"]), launch, "full_state", ["[fits.M2] Pu", "physics_runs_root"]),
    ]
    for (purpose, what, inputs, runs, state_source, needles) in cases
        refused = check(purpose, inputs; runs, state_source)
        @testset "$purpose: $what" begin
            @test refused.error isa ArgumentError
            @test all(n -> occursin(n, refused.message), needles)
        end
    end
end

@testset "SD3: a states file is refused at load for a row not from a test run, not a decision, not admissible at the study's t_solve, in a warm-up cycle, two rows in one cycle, a repeated row, a stratum 2 row outside the fits' range [test list 6 SD3; plan question 9]" begin
    fixture = sd_fixture()
    nominal = sd_source(fixture.runs.nominal)
    r8 = fixture.run_ids.nominal
    # Preconditions read from the source run: (2, 5) is a recording point, (1, 3) a decision
    # point of the warm-up cycle, (2, 3) and (2, 4) decision points of one cycle.
    @test sd_point(nominal, 2, 5)["label"] == "recording" && sd_point(nominal, 2, 5)["admissible"] == "true"
    @test sd_point(nominal, 1, 3)["warmup"] == "true" && sd_point(nominal, 1, 3)["label"] == "decision"
    @test sd_point(nominal, 2, 4)["label"] == "decision"
    # The fits' fitting runs (gm_fixture r1, r2) reach y_feed 0.1451 at most (test/gp_data.jl SD2's hand range); (3, 4) lies above it.
    @test parse(Float64, sd_point(nominal, 3, 4)["y_feed"]) > 0.15
    states_with = function (rows::Vector{String})
        path = joinpath(mktempdir(), "states.csv")
        write(path, "run_id,cycle,point,stratum\n" * join(rows, "\n") * "\n")
        return path
    end
    cases = [
        ("not a test run", ["mpc_training_2_1ec2d8c,3,3,1"], ["mpc_training_2_1ec2d8c", "test"]),
        ("label not decision", ["$r8,2,5,1"], ["decision"]),
        ("admissible by the 2 s training flag only", ["$r8,2,7,1"], ["admissible"]),
        ("warm-up", ["$r8,1,3,1"], ["warm"]),
        ("two rows in one cycle", ["$r8,2,3,1", "$r8,2,4,1"], ["cycle 2"]),
        ("a repeated row", ["$r8,2,3,1", "$r8,2,3,1"], ["twice"]),
        ("a stratum 2 row outside the fits' range", ["$r8,3,4,2"], ["stratum", "range"]),
        ("a header other than run_id,cycle,point,stratum", String[], ["run_id,cycle,point,stratum"]),
    ]
    for (what, rows, needles) in cases
        path = isempty(rows) ? (p = joinpath(mktempdir(), "states.csv"); write(p, "run_id,cycle,point\n$r8,2,3\n"); p) : states_with(rows)
        refused = sd_refusal(root -> sd_main(sd_config(; states = path, change = c -> c["inputs"]["slice"] = [1, max(length(rows), 1)]), root))
        @testset "$what" begin
            @test refused.error isa ArgumentError
            @test all(n -> occursin(n, refused.message), needles)
            @test isempty(refused.root_entries)
        end
    end
    @testset "the committed states file: 500 + 500 rows (or 250 + 250), per-run counts within 1 per stratum except runs with every drawable cycle chosen (committed counts report), at most one row per cycle, the tool config's spacing [plan question 9; SD3 amended 2026-12-27]" begin
        tool = TOML.parsefile(SD_STATES_TOOL_CONFIG)["states"]
        @test isfile(SD_STATES)
        rows = sd_table(SD_STATES)
        @test sd_header(SD_STATES) == ["run_id", "cycle", "point", "stratum"]
        @test (tool["n_in"], tool["n_out"]) in ((500, 500), (250, 250))
        @test count(r -> r["stratum"] == "1", rows) == tool["n_in"]
        @test count(r -> r["stratum"] == "2", rows) == tool["n_out"]
        @test length(rows) == tool["n_in"] + tool["n_out"]
        @test isfile(SD_STATES_COUNTS)
        @test sd_header(SD_STATES_COUNTS) == ["run_id", "stratum_1_cycles", "stratum_2_cycles"]
        drawable = Dict(r["run_id"] => (parse(Int, r["stratum_1_cycles"]), parse(Int, r["stratum_2_cycles"])) for r in sd_table(SD_STATES_COUNTS))
        @test issubset(Set(r["run_id"] for r in rows), keys(drawable))
        per_run = Dict(s => Dict(run => count(r -> r["stratum"] == s && r["run_id"] == run, rows) for run in keys(drawable)) for s in ("1", "2"))
        for run in keys(drawable)
            @test per_run["1"][run] <= drawable[run][1]
            @test per_run["2"][run] <= drawable[run][2]
        end
        # A run behind the others by more than 1 must have run out of drawable cycles. With
        # spacing 1 that is checkable from the counts: stratum 1 is drawn first, so its run
        # has every band cycle chosen; a stratum 2 cycle can only be lost to that run's
        # stratum 1 picks. With a larger spacing no exception is checkable, so none is allowed.
        for (k, stratum) in enumerate(("1", "2"))
            counts = per_run[stratum]
            top = maximum(values(counts))
            for (run, n) in counts
                n >= top - 1 && continue
                @test tool["spacing"] == 1
                @test k == 1 ? n == drawable[run][1] : n >= drawable[run][2] - per_run["1"][run]
            end
        end
        @test allunique([(r["run_id"], r["cycle"]) for r in rows])
        for run in unique(r["run_id"] for r in rows)
            cycles = sort([parse(Int, r["cycle"]) for r in rows if r["run_id"] == run])
            @test all(>=(tool["spacing"]), diff(cycles))
        end
    end
end

@testset "SD5: the physics call per candidate gets restrict_state of the saved state, the feed held at tau, the candidate and no boundaries; its value is predicted_outcome on a second model and the W19 row at the committed decision, bit for bit; M1 makes no physics call [test list 6 SD5; plan :82, questions 4 and 7; GE2]" begin
    fixture = sd_fixture()
    source = sd_source(fixture.runs.nominal)
    run, cycle, point, _ = fixture.state_keys[1]
    @test run == fixture.run_ids.nominal
    s = sd_state_inputs(source, cycle, point)
    model = sd_controller_model(source)
    calls = sd_recorder()
    restricts = sd_recorder()
    physics = function (m::CycleModel, controller::ControllerState, feed::FeedInput, boundaries::AbstractVector{<:Real}, d::CycleDecision)
        value = predicted_outcome(m, controller, feed, boundaries, d)
        calls.push((; controller, feed, boundaries = collect(boundaries), decision = d, value))
        return value
    end
    restrict = function (m::CycleModel, state::PlantState)
        restricted = restrict_state(m, state)
        restricts.push((; state, restricted))
        return restricted
    end
    config = sd_config(; models = ("M1", "M2"), closed_loop = fixture.closed_loop_8, change = c -> c["inputs"]["slice"] = [1, 1])
    out = sd_step(config, 1; hooks = sd_hooks((; physics, restrict)))
    candidates = sd_dicts(out.step.candidates, SD_CANDIDATES_COLUMNS)
    @test !isempty(calls.calls)
    # The restricted state is restrict_state of the full saved state, bit for bit.
    expected_state = restrict_state(model, s.full_state)
    @test !isempty(restricts.calls) && all(r -> sd_identical(r.state, s.full_state) && sd_identical(r.restricted, expected_state), restricts.calls)
    for c in calls.calls
        @test sd_identical(c.controller.state, expected_state)
        @test (c.controller.position.cycle, c.controller.position.step, c.controller.position.elapsed) == (s.position.cycle, s.position.step, s.position.elapsed)
        @test sd_bits(c.controller.head, s.head)
        @test (c.feed.y_feed, c.feed.v_feed) === (s.feed_held.y_feed, s.feed_held.v_feed)
        @test isempty(c.boundaries)
        # Its value equals predicted_outcome on a second model with the same inputs.
        direct = predicted_outcome(model, ControllerState(expected_state, s.position, s.head), s.feed_held, Float64[], c.decision)
        @test (c.value.Pu, c.value.Re, c.value.beta) === (direct.Pu, direct.Re, direct.beta)
    end
    # Each candidate of M2 and of the reference is one physics call's decision; the physics
    # columns of candidates.csv hold its value; M1's physics columns are empty.
    value_of = Dict((c.decision.t_ads, c.decision.P_I) => c.value for c in calls.calls)
    for row in candidates
        key = (parse(Float64, row["t_ads_s"]), parse(Float64, row["P_I_Pa"]))
        if row["model"] == "M1"
            @test (row["physics_Pu"], row["physics_Re"], row["physics_beta"]) == ("", "", "")
        else
            @test haskey(value_of, key)
            v = value_of[key]
            @test (parse(Float64, row["physics_Pu"]), parse(Float64, row["physics_Re"]), parse(Float64, row["physics_beta"])) === (v.Pu, v.Re, v.beta)
        end
        # The reference's candidate Pu, Re and beta are predicted_outcome's, exactly.
        if row["model"] == SD_REFERENCE && row["ok"] == "true"
            v = value_of[key]
            @test (parse(Float64, row["Pu"]), parse(Float64, row["Re"]), parse(Float64, row["beta"])) === (v.Pu, v.Re, v.beta)
        end
    end
    @test Set(keys(value_of)) == Set((parse(Float64, r["t_ads_s"]), parse(Float64, r["P_I_Pa"])) for r in candidates if r["model"] != "M1")
    # At the committed decision, the physics on the recorded inputs equals the W19 smoke row
    # of this (run, cycle, point), bit for bit (mpc_predictions_smoke.toml's numerics).
    w19 = only(filter(r -> (r["run_id"], r["cycle"], r["point"]) == (run, string(cycle), string(point)), sd_table(fixture.w19)))
    first_call = first(calls.calls)
    at_committed = predicted_outcome(model, first_call.controller, first_call.feed, first_call.boundaries, s.committed)
    @test (parse(Float64, w19["Pu"]), parse(Float64, w19["Re"]), parse(Float64, w19["beta"])) === (at_committed.Pu, at_committed.Re, at_committed.beta)

    # M1 makes no physics call: with the cache off, the calls are exactly the reference's
    # candidates, one each.
    calls_m1 = sd_recorder()
    config_m1 = sd_config(; models = ("M1",), closed_loop = fixture.closed_loop_8, change = c -> (c["inputs"]["slice"] = [1, 1]; c["decisions"]["cache"] = false))
    out_m1 = sd_step(config_m1, 1; hooks = sd_hooks((; physics = sd_stub_physics(calls_m1))))
    reference_rows = filter(r -> r["model"] == SD_REFERENCE, sd_dicts(out_m1.step.candidates, SD_CANDIDATES_COLUMNS))
    @test !isempty(reference_rows)
    @test length(calls_m1.calls) == length(reference_rows)
end

@testset "SD5: a non-finite GP mean or sd on the cached path makes a failed candidate row with the output named, and the search continues [test list 6 SD5, question 7; start point finite, decided 2026-12-28]" begin
    fixture = sd_fixture()
    config = sd_config(; models = ("M1",), closed_loop = fixture.closed_loop_8, change = c -> c["inputs"]["slice"] = [1, 1])
    for (name, stub) in (
            ("sd_Pu", (; mu_Pu = 0.95, sd_Pu = NaN, mu_Re = 0.9, mu_beta = 0.01)),
            ("mu_Re", (; mu_Pu = 0.95, sd_Pu = 0.01, mu_Re = Inf, mu_beta = 0.01)),
        )
        # NOMAD stops after a failed start point (status -3, one row), so the stub refuses only
        # candidates away from the search's first evaluated point, which keeps the fit's prediction.
        start = Ref{Union{Nothing, NTuple{2, Float64}}}(nothing)
        gp = function (fits::NamedTuple, fixed::AbstractDict, d::CycleDecision, prediction::Any)
            start[] === nothing && (start[] = (d.t_ads, d.P_I))
            return (d.t_ads, d.P_I) == start[] ? gp_candidate_predictions(fits, fixed, d, prediction) : stub
        end
        out = sd_step(config, 1; hooks = sd_hooks((; gp, physics = sd_stub_physics(sd_recorder()))))
        rows = filter(r -> r["model"] == "M1", sd_dicts(out.step.candidates, SD_CANDIDATES_COLUMNS))
        decisions = filter(r -> r["model"] == "M1", sd_dicts(out.step.decisions, SD_DECISIONS_COLUMNS))
        at_start = (r::AbstractDict) -> (parse(Float64, r["t_ads_s"]), parse(Float64, r["P_I_Pa"])) == start[]
        refused = filter(!at_start, rows)
        @testset "$name" begin
            @test !isempty(rows)
            @test start[] !== nothing
            @test !isempty(refused)
            @test all(r -> r["ok"] == "false" && occursin(name, r["reason"]), refused)
            @test all(r -> all(c -> r[c] == "NaN", ("Pu", "Re", "beta", "Re_omega")), refused)
            @test length(decisions) == 2
            for psi in unique(r["psi"] for r in rows)
                mine = filter(r -> r["psi"] == psi, rows)
                # Each search starts at the finite start point and goes on past its first refusal.
                @test at_start(first(mine)) && first(mine)["ok"] == "true"
                k = findfirst(!at_start, mine)
                @test k !== nothing && k < length(mine)
            end
            @test all(r -> parse(Int, r["n_candidates"]) > 1, decisions)
            # The start point is the only successful candidate, so it is the decision.
            @test all(r -> r["no_plan"] == "false" && (parse(Float64, r["t_ads_s"]), parse(Float64, r["P_I_Pa"])) == start[], decisions)
            @test !out.step.stop
        end
    end
end

@testset "SD6: candidate predictions are cached across psi: one physics call per distinct candidate per state (shared by M2-M4 and the reference), one GP prediction per distinct candidate per model; cache on and off give the same decisions and harness columns [plan :227; test list 6 SD6]" begin
    fixture = sd_fixture()
    config = sd_config(; closed_loop = fixture.closed_loop_8, change = c -> c["inputs"]["slice"] = [1, 1])
    physics_calls = sd_recorder()
    gp_calls = sd_recorder()
    gp = function (fits::NamedTuple, fixed::AbstractDict, d::CycleDecision, prediction::Any)
        gp_calls.push((fits, (d.t_ads, d.P_I)))
        return gp_candidate_predictions(fits, fixed, d, prediction)
    end
    hooks = sd_hooks((; physics = sd_stub_physics(physics_calls), gp))
    on = sd_step(config, 1; hooks)
    candidates = sd_dicts(on.step.candidates, SD_CANDIDATES_COLUMNS)
    key = (r::AbstractDict) -> (parse(Float64, r["t_ads_s"]), parse(Float64, r["P_I_Pa"]))
    physics_keys = Set(key(r) for r in candidates if r["model"] != "M1")
    @test allunique(physics_calls.calls)
    @test Set(physics_calls.calls) == physics_keys
    for m in SD_MODELS
        fits = on.inputs.fits[m]
        model_keys = [k for (f, k) in gp_calls.calls if f === fits]
        @testset "$m" begin
            @test allunique(model_keys)
            @test Set(model_keys) == Set(key(r) for r in candidates if r["model"] == m)
        end
    end
    # Precondition: the searches of different models share candidates (the same start and
    # NOMAD seed), so a memo shared across models or with the physics of M1 would show.
    @test length(physics_keys) < count(r -> r["model"] != "M1", candidates)
    # The memo is the state's: the same state again makes its calls again.
    again = sd_recorder()
    sd_step(config, 1; hooks = sd_hooks((; physics = sd_stub_physics(again))))
    @test Set(again.calls) == physics_keys && allunique(again.calls)
    # Cache off: the same decision rows and harness candidate columns, exactly; the cached
    # columns (mu_Pu, sd_Pu, physics_*) are written only with the cache on (B10 note).
    off = sd_step(sd_config(; closed_loop = fixture.closed_loop_8, change = c -> (c["inputs"]["slice"] = [1, 1]; c["decisions"]["cache"] = false)), 1; hooks = sd_hooks((; physics = sd_stub_physics(sd_recorder()))))
    cached = ("mu_Pu", "sd_Pu", "physics_Pu", "physics_Re", "physics_beta")
    strip = (rows::AbstractVector, header::AbstractVector) -> [Dict(k => v for (k, v) in r if !(k in cached)) for r in sd_dicts(rows, header)]
    @test strip(on.step.decisions, SD_DECISIONS_COLUMNS) == strip(off.step.decisions, SD_DECISIONS_COLUMNS)
    @test strip(on.step.candidates, SD_CANDIDATES_COLUMNS) == strip(off.step.candidates, SD_CANDIDATES_COLUMNS)
    @testset "workers 1 and 2: the same counts and identical files" begin
        runs = map((1, 2)) do workers
            calls = sd_recorder()
            c = sd_config(; models = ("M2",), closed_loop = fixture.closed_loop_8, change = x -> (x["inputs"]["slice"] = [1, 1]; x["decisions"]["workers"] = workers))
            directory = sd_main(c, mktempdir(); hooks = sd_hooks((; physics = sd_stub_physics(calls))))
            (; directory, calls = sort(calls.calls))
        end
        @test runs[1].calls == runs[2].calls
        for file in ("decisions.csv", "candidates.csv", "reproduction.csv", "sources.toml")
            @test read(joinpath(runs[1].directory, file)) == read(joinpath(runs[2].directory, file))
        end
    end
end

@testset "SD7 (a): each decision of the smoke run, the reference's included, equals a direct search_decision on a fresh pool with the same evaluator, tau, t_solve, the committed decision in force, bounds, o and NOMAD seed; it lies in the admissible set and its predicted columns are its candidate rows' [plan :82; controller.jl:233-238; test list 6 SD7]" begin
    fixture = sd_fixture()
    run = sd_smoke_run()
    rows = sd_table(joinpath(run.directory, "decisions.csv"))
    candidates = sd_table(joinpath(run.directory, "candidates.csv"))
    config = TOML.parsefile(run.config)
    fit_module = shared_sandbox(joinpath(SD_ROOT, "experiments", "gp_fit.jl"))
    restore = (d::AbstractString) -> call_sandbox(fit_module, :restore_fit_run, d, SD_ROOT).fit
    fits = Dict(m => (; Pu = restore(fixture.fits[m]["Pu"]), Re = restore(fixture.fits[m]["Re"]), beta = restore(fixture.fits[m]["beta"])) for m in SD_MODELS)
    closed_loop = call_sandbox(shared_sandbox(SD_CLOSED_LOOP_SCRIPT), :closed_loop_settings, TOML.parsefile(fixture.closed_loop))
    t_solve = closed_loop.training.timing.t_solve
    entries = read_run_list(fixture.launch["run_list"])
    @test !isempty(rows)
    for ((run_id, cycle, point, _), directory) in zip(fixture.state_keys[1:2], (fixture.runs.nominal, fixture.runs.departure))
        @test run_id == basename(directory)
        source = sd_source(directory)
        s = sd_state_inputs(source, cycle, point)
        sample = only(filter(x -> (x.cycle, x.point) == (cycle, point), gp_samples(gp_run_info(directory, entries))))
        fixed = gp_fixed(sample)
        o = source.p_controller.operating
        bounds = source.settings.bounds
        seed = decision_seed(config["seed"], cycle, point)
        # The source run's nominal decision as the origin of the scaled variables (B11).
        base = ControllerSettings(;
            Pu_min = closed_loop.controller.Pu_min, omega = closed_loop.controller.omega, t_ads_nominal = o.t_ads, P_I_nominal = o.P_I,
            t_ads_scale = closed_loop.controller.t_ads_scale, P_I_scale = closed_loop.controller.P_I_scale, nomad = closed_loop.controller.nomad,
        )
        settings = CO2CaptureAdsorptionModels.with_seed(base, seed)
        restricted = restrict_state(sd_controller_model(source), s.full_state)
        memo = Dict{Tuple{Float64, Float64}, Any}()
        # Each fresh pool's worker owns its own controller model (one model per task).
        physics = (m::CycleModel, d::CycleDecision) -> get!(memo, (d.t_ads, d.P_I)) do
            predicted_outcome(m, ControllerState(restricted, s.position, s.head), s.feed_held, Float64[], d)
        end
        box = admissible_set(s.tau, t_solve, bounds, o)
        for row in filter(r -> (r["run_id"], r["cycle"], r["point"]) == (run_id, string(cycle), string(point)), rows)
            psi = parse(Float64, row["psi"])
            evaluate = row["model"] == SD_REFERENCE ? physics : gp_evaluator(fits[row["model"]], fixed, psi, row["model"] == "M1" ? nothing : physics)
            pool = WorkerPool(() -> sd_controller_model(source), 1)
            direct = try
                search_decision(pool, settings, evaluate, s.tau, t_solve, s.committed, bounds, o)
            finally
                close(pool)
            end
            @testset "$(row["model"]) psi $(row["psi"]) at $run_id ($cycle, $point)" begin
                @test parse(Int, row["seed"]) == seed
                @test direct.decision !== nothing
                d = CycleDecision(parse(Float64, row["t_ads_s"]), parse(Float64, row["P_I_Pa"]))
                @test (d.t_ads, d.P_I) === (direct.decision.t_ads, direct.decision.P_I)
                @test row["infeasible"] == string(direct.infeasible)
                @test row["no_plan"] == "false"
                @test box.t_ads[1] <= d.t_ads <= box.t_ads[2] && box.P_I[1] <= d.P_I <= box.P_I[2]
                # The decision's candidate rows: at least one successful, all equal, and the
                # predicted columns equal them (closed_loop.jl chosen_candidate; B4).
                mine = filter(
                    c -> (c["run_id"], c["cycle"], c["point"], c["model"], c["psi"]) == (run_id, string(cycle), string(point), row["model"], row["psi"]) &&
                        c["ok"] == "true" && (parse(Float64, c["t_ads_s"]), parse(Float64, c["P_I_Pa"])) == (d.t_ads, d.P_I), candidates,
                )
                @test !isempty(mine)
                @test all(c -> (c["Pu"], c["Re"], c["beta"], c["Re_omega"]) == (row["Pu_predicted"], row["Re_predicted"], row["beta_predicted"], row["Re_omega_predicted"]), mine)
                @test parse(Int, row["n_candidates"]) == length(direct.rows)
            end
        end
    end
end

@testset "SD7 (b): with three alphas a state gets 17 decisions in the stated order and 18 plant cycles [test list 6 SD7, SD9; plan question 9 as amended; B3 of the design]" begin
    fixture = sd_fixture()
    plant_calls = sd_recorder()
    alphas = [0.05, 0.01, 0.1]
    config = sd_config(; closed_loop = fixture.closed_loop_8, change = c -> (c["inputs"]["slice"] = [1, 1]; c["margins"]["alphas"] = alphas))
    out = sd_step(config, 1; hooks = sd_hooks((; physics = sd_stub_physics(sd_recorder()), plant = sd_recording_plant(plant_calls))))
    rows = sd_dicts(out.step.decisions, SD_DECISIONS_COLUMNS)
    run, cycle, point, _ = fixture.state_keys[1]
    # Listed by hand: M1-M4 at psi = 0, alpha 0.01, 0.05, 0.1, then the reference at psi = 0.
    expected = [(run, string(cycle), string(point), m, a) for m in SD_MODELS for a in ("", "0.01", "0.05", "0.1")]
    push!(expected, (run, string(cycle), string(point), SD_REFERENCE, ""))
    @test length(rows) == 17
    @test sd_keys(rows) == expected
    @test all(r -> parse(Float64, r["psi"]) == (r["alpha"] == "" ? 0.0 : margin(parse(Float64, r["alpha"]))), rows)
    @test length(plant_calls.calls) == 18
end

@testset "SD7 (c)-(e): infeasible mode runs NOMAD's least-violation point, flagged; a box without width and all-failed candidates give no plan with their reason, run the committed decision and equal the reproduction cycle [controller.jl:247-250, :276-277; harness question 7, rule 2; test list 6 SD7]" begin
    fixture = sd_fixture()
    config = sd_config(; models = ("M1",), closed_loop = fixture.closed_loop_8, change = c -> c["inputs"]["slice"] = [1, 1])
    @testset "infeasible mode" begin
        plant_calls = sd_recorder()
        gp = (fits::NamedTuple, fixed::AbstractDict, d::CycleDecision, prediction::Any) -> (; mu_Pu = 0.5, sd_Pu = 0.01, mu_Re = 0.9, mu_beta = 0.01)
        physics = (m::Any, c::Any, f::Any, b::AbstractVector{<:Real}, d::CycleDecision) -> (; Pu = 0.5, Re = 0.9, beta = 0.01)
        out = sd_step(config, 1; hooks = sd_hooks((; gp, physics, plant = sd_recording_plant(plant_calls))))
        candidates = sd_dicts(out.step.candidates, SD_CANDIDATES_COLUMNS)
        Pu_min = out.settings.closed_loop.search.Pu_min
        @test !isempty(candidates) && all(r -> parse(Float64, r["Pu"]) < Pu_min, candidates)
        rows = sd_dicts(out.step.decisions, SD_DECISIONS_COLUMNS)
        @test all(r -> r["infeasible"] == "true" && r["no_plan"] == "false", rows)
        planned = Set((c.decision.t_ads, c.decision.P_I) for c in plant_calls.calls)
        @test all(r -> (parse(Float64, r["t_ads_s"]), parse(Float64, r["P_I_Pa"])) in planned, rows)
        @test all(r -> isfinite(parse(Float64, r["Pu_realised"])), rows)
    end
    reproduced = function (out::NamedTuple)
        r = only(sd_dicts([out.step.reproduction], SD_REPRODUCTION_COLUMNS))
        return (r["Pu_reproduced"], r["Re_reproduced"], r["beta_reproduced"])
    end
    @testset "a box without width" begin
        narrow = function (context::NamedTuple)
            b = context.bounds
            return merge(context, (; bounds = DecisionBounds(b.t_ads_min, b.t_ads_max, context.committed.P_I, context.committed.P_I)))
        end
        out = sd_step(config, 1; context_change = narrow, hooks = sd_hooks((; physics = sd_stub_physics(sd_recorder()))))
        box = admissible_set(out.context.tau, out.settings.closed_loop.t_solve, out.context.bounds, out.context.o)
        @test !(box.P_I[1] < box.P_I[2])
        rows = sd_dicts(out.step.decisions, SD_DECISIONS_COLUMNS)
        @test all(r -> r["no_plan"] == "true" && occursin("width", r["no_plan_reason"]), rows)
        @test isempty(out.step.candidates)
        @test all(r -> (r["t_ads_s"], r["P_I_Pa"]) == (string(out.context.committed.t_ads), string(out.context.committed.P_I)), rows)
        @test all(r -> (r["Pu_realised"], r["Re_realised"], r["beta_realised"]) == reproduced(out), rows)
    end
    @testset "every candidate failed" begin
        gp = (fits::NamedTuple, fixed::AbstractDict, d::CycleDecision, prediction::Any) -> throw(CandidateRefused("stub refusal"))
        physics = (m::Any, c::Any, f::Any, b::AbstractVector{<:Real}, d::CycleDecision) -> throw(CandidateRefused("stub refusal"))
        out = sd_step(config, 1; hooks = sd_hooks((; gp, physics)))
        @test !out.step.stop
        candidates = sd_dicts(out.step.candidates, SD_CANDIDATES_COLUMNS)
        @test !isempty(candidates) && all(r -> r["ok"] == "false" && occursin("stub refusal", r["reason"]), candidates)
        rows = sd_dicts(out.step.decisions, SD_DECISIONS_COLUMNS)
        @test all(r -> r["no_plan"] == "true" && occursin("every candidate failed", r["no_plan_reason"]), rows)
        @test all(r -> (r["Pu_realised"], r["Re_realised"], r["beta_realised"]) == reproduced(out), rows)
    end
end

@testset "SD8: the reproduction cycle under the committed decision reproduces the source run's Pu, Re, beta and cycle-end ledger bit for bit, on the nominal and the departure run, with the regenerated feed and the source boundaries [PI30; TD4; test list 6 SD8, question 1]" begin
    fixture = sd_fixture()
    run = sd_smoke_run()
    rows = sd_table(joinpath(run.directory, "reproduction.csv"))
    @test [(r["run_id"], r["cycle"], r["point"]) for r in rows] == [(k[1], string(k[2]), string(k[3])) for k in fixture.state_keys[1:2]]
    for ((run_id, cycle, point, _), directory) in zip(fixture.state_keys[1:2], (fixture.runs.nominal, fixture.runs.departure))
        source = sd_source(directory)
        s = sd_state_inputs(source, cycle, point)
        c = source.cycles[string(cycle)]
        row = only(filter(r -> r["run_id"] == run_id, rows))
        @testset "$run_id" begin
            @test (row["Pu_source"], row["Re_source"], row["beta_source"]) == (c["Pu"], c["Re"], c["beta"])
            @test parse(Float64, row["Pu_reproduced"]) === parse(Float64, c["Pu"])
            @test parse(Float64, row["Re_reproduced"]) === parse(Float64, c["Re"])
            @test parse(Float64, row["beta_reproduced"]) === parse(Float64, c["beta"])
            @test row["reproduced"] == "true" && row["exception"] == "false"
            # The plant call of the committed decision from this state: ledger, boundaries, feed.
            mine = filter(x -> x.position.cycle == cycle && x.position.elapsed == s.position.elapsed && x.kwargs.t_run == s.t_run && (x.decision.t_ads, x.decision.P_I) == (s.committed.t_ads, s.committed.P_I), run.plant_calls)
            @test !isempty(mine)
            call = first(mine)
            @test sd_bits(call.result.cycle.ledger, sd_ledger(c))
            @test collect(call.kwargs.boundaries) == s.boundaries
            @test call.kwargs.min_gap == s.min_gap
            @test sd_identical(call.state, s.full_state)
            # The regenerated feed holds equal feed.csv's rows, and one hold changes y_feed
            # between tau and t_ads (hold 4.0 s, mpc_training_smoke.toml :65).
            trajectory = call.feed
            feed = sd_table(joinpath(directory, "feed.csv"))
            @test all(feed) do f
                k = findfirst(==(parse(Float64, f["t_run_s"])), trajectory.t)
                k !== nothing && string(trajectory.y_feed[k]) == f["y_feed"] && string(trajectory.flow_factor[k]) == f["flow_factor"]
            end
            t_tau = parse(Float64, sd_point(source, cycle, point)["t_run_s"])
            t_end = s.t_run + parse(Float64, c["t_press_realised_s"]) + s.committed.t_ads
            held = parse(Float64, sd_point(source, cycle, point)["y_feed"])
            @test any(f -> t_tau < parse(Float64, f["t_run_s"]) < t_end && parse(Float64, f["y_feed"]) != held, feed)
        end
    end
    @testset "a source Pu moved by one ulp ends the member after its finished rows and that reproduction row, naming the state" begin
        run_id, cycle, point, _ = fixture.state_keys[2]
        path = joinpath(fixture.runs.departure, "cycles.csv")
        moved = function (text::AbstractString)
            lines = split(text, '\n')
            header = split(lines[1], ',')
            k = findfirst(==("Pu"), header)
            for (i, line) in enumerate(lines)
                fields = split(line, ',')
                (i > 1 && !isempty(line) && fields[1] == string(cycle)) || continue
                fields[k] = string(nextfloat(parse(Float64, fields[k])))
                lines[i] = join(fields, ',')
            end
            return join(lines, '\n')
        end
        config = sd_config(; models = ("M1",), change = c -> c["inputs"]["slice"] = [1, 2])
        root_used = Ref("")
        refused = sd_with_change(moved, path, () -> sd_refusal(root -> (root_used[] = root; sd_main(config, root))))
        @test refused.error !== nothing
        @test occursin(run_id, refused.message) && occursin("cycle $cycle", refused.message) && occursin("point $point", refused.message)
        # One run directory, unfinished, with the first state's rows (M1 at psi = 0 and alpha
        # 0.05, the reference) and both reproduction rows, the second not reproduced.
        @test length(refused.root_entries) == 1
        member = joinpath(root_used[], only(refused.root_entries))
        @test !haskey(TOML.parsefile(joinpath(member, "provenance.toml")), "end_time")
        first_run, first_cycle, first_point, _ = fixture.state_keys[1]
        @test sd_keys(sd_table(joinpath(member, "decisions.csv"))) == sd_expected_keys(fixture.state_keys[1:1], ("M1",), [0.05])
        reproduction = sd_table(joinpath(member, "reproduction.csv"))
        @test [(r["run_id"], r["reproduced"], r["exception"]) for r in reproduction] == [(first_run, "true", "false"), (run_id, "false", "false")]
        @test reproduction[2]["Pu_source"] != reproduction[2]["Pu_reproduced"]
    end
end

@testset "SD8 (B13): the documented reproduction exception holds exactly when a hold starts at the run time of a boundary and its step-local time snaps below the boundary [src/plant/predict.jl, predict_cycle; PI30 (g); B13 of the PR 2 design]" begin
    exception = sandbox_global(sd_script(), :reproduction_exception)
    snap = CO2CaptureAdsorptionModels.snap_to_grid
    numerics = CycleNumerics(10, 1.0, 0.05, 0.015625, 1.0e-6, :fresh)
    # A table feed with one hold change at the run time t_step + 10 s, t_step the run time of
    # the adsorption start.
    feed = (t_step::Real) -> FeedTrajectory{Float64}(:table, [0.0, t_step + 10.0], [0.15, 0.12], [1.0, 0.9], 0.02, t_step + 100.0)
    inexact, exact = 15.129, 16.129
    # Preconditions: at 15.129 s the run-time sum is inexact, so the hold's step-local time
    # lies 2 ulp below 10 s and snaps to the grid point 9 s, as hold (7) of PI30 (g); at
    # 16.129 s it is exactly 10 s, a grid point.
    @test (inexact + 10.0) - inexact < 10.0 && snap((inexact + 10.0) - inexact, numerics) == 9.0
    @test (exact + 10.0) - exact == 10.0 && snap(10.0, numerics) == 10.0
    call = (args::Any...) -> Base.invokelatest(exception, args...)
    # The hold starts at the run time of the boundary 10 s and snaps below it.
    @test call(numerics, feed(inexact), inexact, [6.0, 10.0]) === true
    # No boundary at the hold's run time.
    @test call(numerics, feed(inexact), inexact, [6.0, 9.0]) === false
    @test call(numerics, feed(inexact), inexact, Float64[]) === false
    # The hold at a boundary whose step-local time is exact: it snaps onto the boundary.
    @test call(numerics, feed(exact), exact, [6.0, 10.0]) === false
end

@testset "SD8: a plant failure in the reproduction cycle ends the member, also where the documented exception applies, naming the state and the failure [test list 6 SD8; decided 2026-12-28]" begin
    fixture = sd_fixture()
    run_id, cycle, point, _ = fixture.state_keys[1]
    source = sd_source(fixture.runs.nominal)
    s = sd_state_inputs(source, cycle, point)
    config = sd_config(; models = ("M1",), closed_loop = fixture.closed_loop_8, change = c -> c["inputs"]["slice"] = [1, 1])
    failing = function (model::CycleModel, state::PlantState, position::CyclePosition, head::Ledger, d::CycleDecision, feed::Any; kwargs...)
        throw(IncompleteSegment(position.cycle, :ads, 2.0, 0, 1, 2.0, 2.5))
    end
    names_state = (message::AbstractString) ->
    occursin(run_id, message) && occursin("cycle $cycle", message) && occursin("point $point", message) && occursin("IncompleteSegment", message)
    @testset "under the documented exception" begin
        # An adsorption start time (run clock, s) at which the exception's condition (B13) holds
        # for this state's boundaries: a hold starts at t_step + b and its step-local time
        # snaps below b. Searched within 8 ulp of h - b for each hold h and boundary b.
        snap = CO2CaptureAdsorptionModels.snap_to_grid
        covered = (t::Real) -> any(h -> any(b -> h == t + b && snap(h - t, source.plant.numerics) < b, s.boundaries), source.trajectory.t)
        tried = [nextfloat(h - b, k) for h in source.trajectory.t for b in s.boundaries for k in -8:8]
        k = findfirst(covered, tried)
        @test k !== nothing
        out = sd_step(config, 1; hooks = sd_hooks((; plant = failing)), context_change = c -> merge(c, (; t_step = tried[k])))
        reproduction = Dict(zip(SD_REPRODUCTION_COLUMNS, out.step.reproduction))
        @test (reproduction["reproduced"], reproduction["exception"]) == ("false", "true")
        @test all(c -> reproduction[c] == "NaN", ("Pu_reproduced", "Re_reproduced", "beta_reproduced"))
        @test out.step.stop
        @test isempty(out.step.decisions) && isempty(out.step.candidates)
        @test names_state(out.step.stop_message)
    end
    @testset "outside it, through main: the reproduction row, then an error" begin
        root_used = Ref("")
        refused = sd_refusal(root -> (root_used[] = root; sd_main(config, root; hooks = sd_hooks((; plant = failing)))))
        @test refused.error !== nothing
        @test names_state(refused.message)
        @test length(refused.root_entries) == 1
        member = joinpath(root_used[], only(refused.root_entries))
        @test !haskey(TOML.parsefile(joinpath(member, "provenance.toml")), "end_time")
        @test isempty(sd_table(joinpath(member, "decisions.csv")))
        @test [(r["run_id"], r["reproduced"], r["exception"]) for r in sd_table(joinpath(member, "reproduction.csv"))] == [(run_id, "false", "false")]
    end
end

@testset "SD9: the realised outcome equals a direct predict_cycle on a second plant model from the full saved state with the chosen decision, the regenerated feed, t_run, min_gap and the source boundaries; Re_omega = Re + omega beta [plan :82; harness Re_omega; test list 6 SD9, question 6]" begin
    fixture = sd_fixture()
    run = sd_smoke_run()
    rows = sd_table(joinpath(run.directory, "decisions.csv"))
    omega = TOML.parsefile(fixture.closed_loop)["controller"]["omega"]
    for ((run_id, cycle, point, _), directory) in zip(fixture.state_keys[1:2], (fixture.runs.nominal, fixture.runs.departure))
        source = sd_source(directory)
        s = sd_state_inputs(source, cycle, point)
        for row in filter(r -> r["run_id"] == run_id, rows)
            d = CycleDecision(parse(Float64, row["t_ads_s"]), parse(Float64, row["P_I_Pa"]))
            direct = predict_cycle(
                source.plant, s.full_state, s.position, s.head, d, source.trajectory;
                boundaries = filter(<(d.t_ads), s.boundaries), t_run = s.t_run, min_gap = s.min_gap,
            ).cycle.outcome
            Pu, Re, beta = parse(Float64, row["Pu_realised"]), parse(Float64, row["Re_realised"]), parse(Float64, row["beta_realised"])
            @testset "$(row["model"]) psi $(row["psi"]) at $run_id" begin
                @test (Pu, Re, beta) === (direct.Pu, direct.Re, direct.beta)
                @test parse(Float64, row["Re_omega_realised"]) === Re + omega * beta
                @test 0 <= Pu <= 1 && 0 <= Re <= 1
                @test row["plant_failure"] == ""
            end
        end
    end
    # Per state, one plant cycle per decision row plus the reproduction cycle; each from the
    # points.csv head, under a decision of the rows or the committed one.
    for ((run_id, cycle, point, _), directory) in zip(fixture.state_keys[1:2], (fixture.runs.nominal, fixture.runs.departure))
        s = sd_state_inputs(sd_source(directory), cycle, point)
        mine = filter(c -> c.kwargs.t_run == s.t_run, run.plant_calls)
        decided = Set((parse(Float64, r["t_ads_s"]), parse(Float64, r["P_I_Pa"])) for r in rows if r["run_id"] == run_id)
        push!(decided, (s.committed.t_ads, s.committed.P_I))
        @test length(mine) == count(r -> r["run_id"] == run_id, rows) + 1
        @test all(c -> sd_bits(c.head, s.head), mine)
        @test all(c -> (c.decision.t_ads, c.decision.P_I) in decided, mine)
    end
    @testset "an injected plant failure in one model's cycle writes NaN realised values and the reason, and the run continues" begin
        config = sd_config(; models = ("M1",), closed_loop = fixture.closed_loop_8, change = c -> c["inputs"]["slice"] = [1, 1])
        count_calls = Threads.Atomic{Int}(0)
        # Workers 1: the reproduction cycle first, then the decisions in output order; the
        # third call is M1's at alpha 0.05.
        plant = function (model::CycleModel, state::PlantState, position::CyclePosition, head::Ledger, d::CycleDecision, feed::Any; kwargs...)
            Threads.atomic_add!(count_calls, 1) == 2 && throw(IncompleteSegment(position.cycle, :ads, 2.0, 0, 1, 2.0, 2.5))
            return predict_cycle(model, state, position, head, d, feed; kwargs...)
        end
        out = sd_step(config, 1; hooks = sd_hooks((; plant, physics = sd_stub_physics(sd_recorder()))))
        rows = sd_dicts(out.step.decisions, SD_DECISIONS_COLUMNS)
        failed = only(filter(r -> r["plant_failure"] != "", rows))
        @test (failed["model"], failed["alpha"]) == ("M1", "0.05")
        @test occursin("IncompleteSegment", failed["plant_failure"])
        @test all(name -> failed[name] == "NaN", ("Pu_realised", "Re_realised", "beta_realised", "Re_omega_realised"))
        @test all(r -> isfinite(parse(Float64, r["Pu_realised"])), filter(r -> r["plant_failure"] == "", rows))
        @test !out.step.stop
    end
end

"""
    sd_rate_members(root::AbstractString; B::Integer, seed::Integer = 20261227) -> NamedTuple

The hand-made members of SD10 and SD11 in `root`, one per test run (A, B, C; M1 and the
reference, alpha 0.05), with a batch and a report config; `(; config, batch)`.
"""
function sd_rate_members(root::AbstractString; B::Integer, seed::Integer = 20261227)
    row = (run::AbstractString, cycle::Integer, model::AbstractString, alpha::AbstractString, values::Pair...) -> Dict{String, Any}(
        "run_id" => run, "cycle" => cycle, "point" => 3, "model" => model, "alpha" => alpha,
        "psi" => alpha == "" ? 0.0 : margin(parse(Float64, alpha)), values...,
    )
    prev = prevfloat(0.9)
    # Per state: M1 at psi = 0, M1 at alpha 0.05, the reference. Pu_min = 0.9 (sources.toml).
    rows_a = [
        row("rA", 3, "M1", "", "Pu_realised" => 0.9, "Pu_predicted" => 0.85, "Re_omega_realised" => 0.91),
        row("rA", 3, "M1", "0.05", "Pu_realised" => prev, "Pu_predicted" => 0.95, "Re_omega_realised" => 0.88),
        row("rA", 3, SD_REFERENCE, "", "Pu_realised" => 0.95, "Re_omega_realised" => 0.9),
        row("rA", 9, "M1", "", "Pu_realised" => 0.8, "infeasible" => true, "Re_omega_realised" => 0.95),
        row("rA", 9, "M1", "0.05", "Pu_realised" => 0.93, "no_plan" => true, "no_plan_reason" => "every candidate failed", "Re_omega_realised" => 0.9),
        row("rA", 9, SD_REFERENCE, "", "Pu_realised" => 0.85, "Re_omega_realised" => 0.97),
    ]
    rows_b = [
        row("rB", 4, "M1", "", "Pu_realised" => 0.5, "Re_omega_realised" => 0.99),
        row("rB", 4, "M1", "0.05", "Pu_realised" => NaN, "Re_omega_realised" => NaN, "Re_realised" => NaN, "beta_realised" => NaN, "plant_failure" => "IncompleteSegment: stub"),
        row("rB", 4, SD_REFERENCE, "", "Pu_realised" => 0.95, "Re_omega_realised" => 0.9),
        row("rB", 10, "M1", "", "Pu_realised" => 0.91, "Re_omega_realised" => 0.92),
        row("rB", 10, "M1", "0.05", "Pu_realised" => 0.9, "Re_omega_realised" => 0.86),
        row("rB", 10, SD_REFERENCE, "", "Pu_realised" => 0.92, "Re_omega_realised" => 0.93),
    ]
    rows_c = [
        row("rC", 5, "M1", "", "Pu_realised" => 0.92, "Pu_predicted" => 0.89, "Re_omega_realised" => 0.9),
        row("rC", 5, "M1", "0.05", "Pu_realised" => 0.91, "Re_omega_realised" => 0.89),
        row("rC", 5, SD_REFERENCE, "", "Pu_realised" => 0.89, "Re_omega_realised" => 0.94),
        row("rC", 11, "M1", "", "Pu_realised" => 0.95, "Re_omega_realised" => 0.96),
        row("rC", 11, "M1", "0.05", "Pu_realised" => 0.7, "infeasible" => true, "Re_omega_realised" => 0.8),
        row("rC", 11, SD_REFERENCE, "", "Pu_realised" => 0.96, "Re_omega_realised" => 0.9),
    ]
    sd_member(root, "member_a"; label = "sd_a-r1", slice = [1, 2], states_rows = 6, rows = rows_a)
    sd_member(root, "member_b"; label = "sd_b-r1", slice = [3, 4], states_rows = 6, rows = rows_b)
    sd_member(root, "member_c"; label = "sd_c-r1", slice = [5, 6], states_rows = 6, rows = rows_c)
    batch = sd_batch(root, "batch_rates", [("sd_a-r1", "member_a"), ("sd_b-r1", "member_b"), ("sd_c-r1", "member_c")])
    return (; config = sd_report_config([batch]; B, seed), batch)
end

@testset "SD10: the violation indicator is realised Pu < Pu_min; per (model, margin), the reference at psi = 0 included, the counts equal a hand count, flagged rows count, a plant-failed state is out of every denominator; the interval is run_bootstrap over runs [plan :82, :91; test list 6 SD10, question 6]" begin
    for B in (200, 3)
        root = mktempdir()
        members = sd_rate_members(root; B)
        directory = sd_report_main(members.config, root)
        path = joinpath(directory, "rates_full_state.csv")
        @test sd_header(path) == SD_RATES_COLUMNS
        rates = Dict((r["model"], r["alpha"]) => r for r in sd_table(path))
        @test Set(keys(rates)) == Set([("M1", ""), ("M1", "0.05"), (SD_REFERENCE, "")])
        # Hand counts, plant-failed state rB cycle 4 left out (its M1 alpha 0.05 cycle failed):
        # M1 psi 0: rA 3 (0.9, not a violation), rA 9 (0.8, infeasible), rB 10, rC 5, rC 11;
        # M1 alpha 0.05: rA 3 (prevfloat(0.9)), rA 9 (no plan), rB 10 (0.9), rC 5, rC 11
        # (0.7, infeasible); reference: rA 3, rA 9 (0.85), rB 10, rC 5 (0.89), rC 11.
        # Per-run (violations, states) in run order rA, rB, rC.
        expected = Dict(
            ("M1", "") => (; v = [1, 0, 0], n = [2, 1, 2], infeasible = 1, no_plan = 0),
            ("M1", "0.05") => (; v = [1, 0, 1], n = [2, 1, 2], infeasible = 1, no_plan = 1),
            (SD_REFERENCE, "") => (; v = [1, 0, 1], n = [2, 1, 2], infeasible = 0, no_plan = 0),
        )
        seed = 20261227
        for (key, e) in expected
            r = rates[key]
            @testset "$key, B = $B" begin
                @test parse(Int, r["states"]) == sum(e.n) == 5
                @test parse(Int, r["violations"]) == sum(e.v)
                @test parse(Int, r["n_infeasible"]) == e.infeasible
                @test parse(Int, r["n_no_plan"]) == e.no_plan
                @test parse(Int, r["n_plant_failed"]) == 1
                expected_interval = run_bootstrap(e.v, e.n, B, StableRNG(seed))
                @test parse(Float64, r["rate"]) === expected_interval.rate
                @test parse(Float64, r["lower"]) === expected_interval.lower
                @test parse(Float64, r["upper"]) === expected_interval.upper
                @test (parse(Int, r["B"]), parse(Int, r["seed"])) == (B, seed)
                @test r["label"] == SD_LABEL && r["state_source"] == "full_state"
                if B == 3
                    # The rate on each of the 3 resamples, by hand on run_resamples' draws.
                    draws = run_resamples(3, 3, StableRNG(seed))
                    per_draw = [sum(e.v[draws[:, b]]) / sum(e.n[draws[:, b]]) for b in 1:3]
                    @test parse(Float64, r["lower"]) === empirical_quantile(per_draw, 0.025)
                    @test parse(Float64, r["upper"]) === empirical_quantile(per_draw, 0.975)
                end
            end
        end
    end
    @testset "a resample that draws only runs whose states are all plant-failed is refused by rate_rows, not a NaN interval" begin
        row = (run::AbstractString, cycle::Integer, model::AbstractString, alpha::AbstractString, Pu::Real, failure::AbstractString) -> Dict{String, String}(
            "run_id" => run, "cycle" => string(cycle), "point" => "3", "model" => model, "alpha" => alpha,
            "psi" => alpha == "" ? "0.0" : string(margin(parse(Float64, alpha))), "Pu_realised" => string(Pu),
            "infeasible" => "false", "no_plan" => "false", "plant_failure" => failure,
        )
        rows = [
            row("rA", 3, "M1", "", 0.95, ""), row("rA", 3, "M1", "0.05", 0.95, ""), row("rA", 3, SD_REFERENCE, "", 0.95, ""),
            row("rB", 4, "M1", "", 0.95, ""), row("rB", 4, "M1", "0.05", NaN, "IncompleteSegment: stub"), row("rB", 4, SD_REFERENCE, "", 0.95, ""),
        ]
        table = call_sandbox(sd_report(), :state_table, rows)
        pool = (; models = ["M1"], alphas = [0.05], Pu_min = 0.9, state_source = "full_state")
        B, seed = 200, 20261227
        # Precondition: of the 200 resamples of the 2 runs (rA, rB sorted), at least one draws rB twice.
        @test any(b -> all(==(2), run_resamples(2, B, StableRNG(seed))[:, b]), 1:B)
        refused = sd_refusal(_ -> call_sandbox(sd_report(), :rate_rows, table, pool, B, seed))
        @test refused.error isa ArgumentError
        @test occursin("plant-failed", refused.message) && occursin("resample", refused.message)
    end
end

@testset "SD11: recovery given up = realised Re_omega at psi = 0 minus at psi_alpha from the same state; the headline is the mean over states with the median beside it; the interval uses the rate's run_resamples draws; absolute realised Re_omega per (model, margin); no reference rows [plan :230, question 8 (a); test list 6 SD11, questions 3 and 10]" begin
    seed = 20261227
    for B in (200, 3)
        root = mktempdir()
        members = sd_rate_members(root; B)
        directory = sd_report_main(members.config, root)
        path = joinpath(directory, "recovery_full_state.csv")
        @test sd_header(path) == SD_RECOVERY_COLUMNS
        rows = sd_table(path)
        @test all(r -> r["model"] != SD_REFERENCE, rows)
        recovery = only(filter(r -> r["quantity"] == "recovery", rows))
        @test (recovery["model"], recovery["alpha"]) == ("M1", "0.05")
        # By hand, per state in run order (rB cycle 4 plant-failed, left out):
        # rA 3: 0.91 - 0.88; rA 9: 0.95 - 0.9; rB 10: 0.92 - 0.86; rC 5: 0.9 - 0.89; rC 11: 0.96 - 0.8.
        per_run = [[0.91 - 0.88, 0.95 - 0.9], [0.92 - 0.86], [0.9 - 0.89, 0.96 - 0.8]]
        values = reduce(vcat, per_run)
        sorted = sort(values)
        @test parse(Float64, recovery["mean"]) === sum(values) / length(values)
        @test parse(Float64, recovery["median"]) === sorted[3]
        # Precondition: the mean and the median differ.
        @test sum(values) / length(values) != sorted[3]
        @test parse(Int, recovery["states"]) == 5
        draws = run_resamples(3, B, StableRNG(seed))
        means = [(v = reduce(vcat, per_run[draws[:, b]]); sum(v) / length(v)) for b in 1:B]
        @test parse(Float64, recovery["lower"]) === empirical_quantile(means, 0.025)
        @test parse(Float64, recovery["upper"]) === empirical_quantile(means, 0.975)
        # Absolute realised Re_omega per (model, margin), psi = 0 included, M1 only here.
        absolute = Dict((r["model"], r["alpha"]) => r for r in rows if r["quantity"] == "Re_omega")
        @test Set(keys(absolute)) == Set([("M1", ""), ("M1", "0.05")])
        psi0 = [0.91, 0.95, 0.92, 0.9, 0.96]
        a05 = [0.88, 0.9, 0.86, 0.89, 0.8]
        @test parse(Float64, absolute[("M1", "")]["mean"]) === sum(psi0) / 5
        @test parse(Float64, absolute[("M1", "0.05")]["mean"]) === sum(a05) / 5
    end
    @testset "a state missing one of its rows is refused" begin
        root = mktempdir()
        rows = [
            Dict{String, Any}("run_id" => "rA", "cycle" => 3, "point" => 3, "model" => "M1", "alpha" => "", "psi" => 0.0, "Pu_realised" => 0.95, "Re_omega_realised" => 0.9),
            Dict{String, Any}("run_id" => "rA", "cycle" => 3, "point" => 3, "model" => SD_REFERENCE, "alpha" => "", "psi" => 0.0, "Pu_realised" => 0.95, "Re_omega_realised" => 0.9),
        ]
        sd_member(root, "member_a"; label = "sd_a-r1", slice = [1, 1], states_rows = 1, rows)
        batch = sd_batch(root, "batch_missing", [("sd_a-r1", "member_a")])
        refused = sd_refusal(r -> sd_report_main(sd_report_config([batch]), root))
        @test refused.error isa ArgumentError
        @test occursin("rA", refused.message) && occursin("0.05", refused.message)
    end
end

@testset "SD12: the decision time is one search at one psi with fixed, restrict_state and the controller state inside the timed region and the state's loading outside; the physics share sums restrict_state and each physics call; no plant cycle; warm-up untimed, no cache hits [plan :95; test list 6 SD12, question 8; waits decided 2026-12-28]" begin
    fixture = sd_fixture()
    # The timing runs on one Julia thread (setup-todo online timing rule).
    @test Threads.nthreads() == 1
    restricts = Threads.Atomic{Int}(0)
    loads = Threads.Atomic{Int}(0)
    plants = Threads.Atomic{Int}(0)
    # restrict_state and physics calls in call order (one thread, one worker): each timed or
    # warm-up call of a model with physics starts with its restrict_state.
    events = sd_recorder()
    restrict = function (m::CycleModel, state::PlantState)
        Threads.atomic_add!(restricts, 1)
        events.push(:restrict)
        sd_busy(0.05)
        return restrict_state(m, state)
    end
    load_state = function (path::AbstractString, record::Integer, ncells::Integer)
        Threads.atomic_add!(loads, 1)
        sd_busy(5.0)
        return read_state(path, record, ncells)
    end
    stub = sd_stub_physics(sd_recorder())
    physics = function (model::Any, controller::Any, feed::Any, boundaries::AbstractVector{<:Real}, d::CycleDecision)
        events.push(:physics)
        sd_busy(0.02)
        return stub(model, controller, feed, boundaries, d)
    end
    plant = (args...; kwargs...) -> (Threads.atomic_add!(plants, 1); predict_cycle(args...; kwargs...))
    warmup = 1
    config = sd_config(;
        models = ("M1", "M2"), closed_loop = fixture.closed_loop_8,
        change = c -> (c["purpose"] = "timing"; c["decisions"]["cache"] = false; delete!(c["decisions"], "workers"); c["timing"] = Dict("states" => 1, "warmup" => warmup); c["inputs"]["slice"] = [1, 2]),
    )
    directory = sd_main(config, mktempdir(); hooks = sd_hooks((; restrict, load_state, plant, physics)))
    path = joinpath(directory, "decision_timing.csv")
    @test sd_header(path) == SD_DECISION_TIMING_COLUMNS
    rows = sd_table(path)
    run, cycle, point, _ = fixture.state_keys[1]
    # One timed search per (state, model, psi) of the first k = 1 state, the reference at psi = 0.
    @test [(r["run_id"], r["model"], r["alpha"]) for r in rows] ==
        [(run, "M1", ""), (run, "M1", "0.05"), (run, "M2", ""), (run, "M2", "0.05"), (run, SD_REFERENCE, "")]
    @test plants[] == 0
    @test loads[] == 1
    with_physics = filter(r -> r["model"] != "M1", rows)
    @test restricts[] == (warmup + 1) * length(with_physics)
    # The calls split at each restrict_state: one segment per call, warm-up first, so the
    # timed call of the j-th model with physics is segment (warmup + 1) j.
    @test !isempty(events.calls) && first(events.calls) === :restrict
    segments = Vector{Symbol}[]
    for e in events.calls
        e === :restrict ? push!(segments, Symbol[]) : push!(last(segments), e)
    end
    @test length(segments) == (warmup + 1) * length(with_physics)
    timed_calls = Dict(r["model"] * " " * r["alpha"] => count(==(:physics), segments[(warmup + 1) * j]) for (j, r) in enumerate(with_physics))
    for r in rows
        decision_s, physics_s = parse(Float64, r["decision_s"]), parse(Float64, r["physics_s"])
        @test 0 <= physics_s <= decision_s
        @test r["warmup"] == string(warmup) && r["cache_hits"] == "0"
        @test r["label"] == SD_LABEL
        # Loading the state (5 s busy wait, once) is outside the timed region.
        @test decision_s < 5.0
        if r["model"] == "M1"
            @test physics_s == 0 && r["physics"] == "none"
        else
            # restrict_state (50 ms busy wait) and each physics call of the timed search (20 ms
            # busy wait each) are inside, and counted in the physics share.
            n_calls = timed_calls[r["model"] * " " * r["alpha"]]
            @test n_calls >= 1
            @test physics_s >= 0.05 + 0.02 * n_calls && decision_s >= physics_s
            @test parse(Int, r["physics_calls"]) == n_calls
            @test r["physics"] == "predicted_outcome"
        end
    end
    summary = sd_table(joinpath(directory, "decision_timing_summary.csv"))
    gp_timing = shared_sandbox(joinpath(SD_ROOT, "experiments", "gp_timing.jl"))
    for r in rows
        s = only(filter(x -> (x["model"], x["alpha"]) == (r["model"], r["alpha"]), summary))
        stats = call_sandbox(gp_timing, :timing_statistics, [parse(Float64, r["decision_s"])])
        @test (parse(Float64, s["median"]), parse(Float64, s["min"]), parse(Float64, s["max"]), parse(Float64, s["p10"]), parse(Float64, s["p90"])) ===
            (stats.median, stats.min, stats.max, stats.p10, stats.p90)
    end
    hardware = TOML.parsefile(joinpath(directory, "hardware.toml"))
    @test all(k -> haskey(hardware, k), ("cpu_model", "cpu_threads", "julia_version", "blas_config", "blas_threads", "julia_threads", "warmup"))
    @test (hardware["julia_threads"], hardware["blas_threads"], hardware["warmup"]) == (1, 1, warmup)
    @test !isfile(joinpath(directory, "decisions.csv")) && !isfile(joinpath(directory, "reproduction.csv"))
end

@testset "SD12a: a timing run's workers are the closed-loop config's [delay_model] workers when it has a delay model (the January _fs config: 4, not its [controller] workers 1), else its [controller] workers (the W21c configs: 1 and 4); a typed workers is refused naming the entry, julia_threads other than the worker count is refused naming both values; smoke, pilot and kept still need a typed workers [PSE GP plan test list 16 SD12a, amended 2026-12-31; question 16 (c); as SD1's typed-omega refusal]" begin
    timing_config = function (closed_loop::AbstractString, julia_threads::Integer)
        c = TOML.parsefile(SD_SMOKE)
        c["purpose"] = "timing"
        c["timing"] = Dict("states" => 1, "warmup" => 1)
        c["decisions"]["cache"] = false
        delete!(c["decisions"], "workers")
        c["inputs"]["closed_loop"] = closed_loop
        c["execution"]["julia_threads"] = julia_threads
        return c
    end
    refusal = function (config::AbstractDict)
        caught = try
            sd_call(:decisions_settings, config, SD_ROOT)
            nothing
        catch error
            error
        end
        return (; error = caught, message = caught === nothing ? "" : sprint(showerror, caught))
    end
    # The worker counts as the committed closed-loop configs type them: the W21c configs have
    # no [delay_model] and give [controller] workers; the January _fs config runs its
    # controller on 1 worker on the cluster and draws the delays of the Mac controller of
    # [delay_model] workers = 4, which the timing run times (MPC session, 2026-12-31).
    january = joinpath(SD_CONFIGS, "closed_loop", "january", "closed_loop_january_r4_nominal_s1_fs.toml")
    counts = map((SD_W21C, SD_W21C_W4, january)) do path
        typed = TOML.parsefile(path)
        delay = haskey(typed, "delay_model")
        return (; path, delay, controller = typed["controller"]["workers"], n = delay ? typed["delay_model"]["workers"] : typed["controller"]["workers"])
    end
    @test [(c.delay, c.controller, c.n) for c in counts] == [(false, 1, 1), (false, 4, 4), (true, 1, 4)]
    for c in counts
        (; path, delay, controller, n) = c
        @testset "$(basename(path)): $n workers$(delay ? " from [delay_model]" : "")" begin
            settings = sd_call(:decisions_settings, timing_config(path, n), SD_ROOT)
            @test settings.workers === n
            @test settings.closed_loop.settings.workers == controller
            if delay
                @test settings.closed_loop.settings.delay_model.workers == n
            else
                @test settings.closed_loop.settings.delay_model === nothing
            end
            @test settings.timing == (; states = 1, warmup = 1)
            # A typed workers is refused, even one equal to the closed loop's.
            for typed in unique([n, 1, 2])
                config = timing_config(path, n)
                config["decisions"]["workers"] = typed
                refused = refusal(config)
                @test refused.error isa ArgumentError
                @test occursin("[decisions]", refused.message) && occursin("workers", refused.message)
            end
            # julia_threads other than the worker count, naming both values (for the January
            # config, 1 is its [controller] workers).
            for threads in (n + 1, n == 1 ? 3 : 1)
                refused = refusal(timing_config(path, threads))
                @test refused.error isa ArgumentError
                @test occursin("julia_threads = $threads", refused.message) && occursin("workers = $n", refused.message)
            end
        end
    end
    @testset "$purpose still needs a typed workers, and uses it" for purpose in ("smoke", "pilot", "kept")
        base = TOML.parsefile(SD_SMOKE)
        base["purpose"] = purpose
        # Pilot and kept: the closed loop's controller numerics (B2).
        purpose == "smoke" || (base["inputs"]["physics"] = sd_physics_config(TOML.parsefile(SD_W21C)["controller"]["numerics"]))
        base["inputs"]["closed_loop"] = SD_W21C_W4
        typed = deepcopy(base)
        typed["decisions"]["workers"] = 3
        settings = sd_call(:decisions_settings, typed, SD_ROOT)
        # 3 as typed, not the closed loop's 4.
        @test settings.workers === 3
        untyped = deepcopy(base)
        delete!(untyped["decisions"], "workers")
        refused = refusal(untyped)
        @test refused.error isa ArgumentError && occursin("workers", refused.message)
    end
end

@testset "SD12b: a timing run with a 2-worker closed-loop config, in a 2-thread Julia process, searches on a pool of 2 workers and SD12's checks hold (timed region, physics <= decision, warm-up count, zero cache hits), the physics lower bound being 0.05 + 0.02 n / w s with w workers [PSE GP plan test list 16 SD12b, amended 2026-12-31; test list 6 SD12; question 16 (c)]" begin
    fixture = sd_fixture()
    nominal_config = joinpath(fixture.runs.nominal, "config.toml")
    workers = 2
    closed_loop = sd_closed_loop(
        joinpath(mktempdir(), "closed_loop_fixture_8_w2.toml"), nominal_config; max_evaluations = 8,
        change = c -> (c["controller"]["workers"] = workers; c["execution"]["julia_threads"] = workers),
    )
    warmup = 1
    config = sd_config(;
        models = ("M1", "M2"), closed_loop,
        change = c -> (c["purpose"] = "timing"; c["decisions"]["cache"] = false; delete!(c["decisions"], "workers"); c["timing"] = Dict("states" => 1, "warmup" => warmup); c["inputs"]["slice"] = [1, 2]; c["execution"]["julia_threads"] = workers),
    )
    root = mktempdir()
    output = joinpath(mktempdir(), "probe.toml")
    helpers = joinpath(SD_ROOT, "test", "gp_single_decisions_helpers.jl")
    code = "using CO2CaptureAdsorptionModels, Test, TOML; include($(repr(helpers))); sd_timing_probe(ARGS[1], ARGS[2], ARGS[3])"
    child = `$(Base.julia_cmd()) --startup-file=no --threads=$workers --project=$(Base.active_project()) -e $code $config $root $output`
    finished = success(pipeline(child; stdout = devnull, stderr = joinpath(dirname(output), "stderr.txt")))
    finished || print(read(joinpath(dirname(output), "stderr.txt"), String))
    @test finished
    if finished
        probe = TOML.parsefile(output)
        directory = probe["directory"]
        @test probe["julia_threads"] == workers
        # Both workers of the pool were handed calls: each worker owns one controller model.
        @test probe["controllers"] == workers
        hardware = TOML.parsefile(joinpath(directory, "hardware.toml"))
        @test (hardware["julia_threads"], hardware["blas_threads"], hardware["warmup"]) == (workers, 1, warmup)
        path = joinpath(directory, "decision_timing.csv")
        @test sd_header(path) == SD_DECISION_TIMING_COLUMNS
        rows = sd_table(path)
        run, _, _, _ = fixture.state_keys[1]
        @test [(r["run_id"], r["model"], r["alpha"]) for r in rows] ==
            [(run, "M1", ""), (run, "M1", "0.05"), (run, "M2", ""), (run, "M2", "0.05"), (run, SD_REFERENCE, "")]
        @test probe["plants"] == 0
        @test probe["loads"] == 1
        with_physics = filter(r -> r["model"] != "M1", rows)
        @test probe["restricts"] == (warmup + 1) * length(with_physics)
        # run_jobs returns only when all its jobs have, so the calls still split at each
        # restrict_state, one segment per call, warm-up first.
        events = probe["events"]
        @test !isempty(events) && first(events) == "restrict"
        segments = Vector{String}[]
        for e in events
            e == "restrict" ? push!(segments, String[]) : push!(last(segments), e)
        end
        @test length(segments) == (warmup + 1) * length(with_physics)
        timed_calls = Dict(r["model"] * " " * r["alpha"] => count(==("physics"), segments[(warmup + 1) * j]) for (j, r) in enumerate(with_physics))
        for r in rows
            decision_s, physics_s = parse(Float64, r["decision_s"]), parse(Float64, r["physics_s"])
            @test 0 <= physics_s <= decision_s
            @test r["warmup"] == string(warmup) && r["cache_hits"] == "0"
            @test r["label"] == SD_LABEL
            @test decision_s < 5.0
            if r["model"] == "M1"
                @test physics_s == 0 && r["physics"] == "none"
            else
                n_calls = timed_calls[r["model"] * " " * r["alpha"]]
                @test n_calls >= 1
                # restrict_state (50 ms) runs alone; the physics calls (20 ms each) run at most
                # `workers` at a time, so the union of their intervals (SD12c) is at least this.
                @test physics_s >= 0.05 + 0.02 * n_calls / workers
                @test parse(Int, r["physics_calls"]) == n_calls
                @test r["physics"] == "predicted_outcome"
            end
        end
    end
end

@testset "SD12c: the physics time of a timed search is the length of the union of its restrict_state and physics calls' intervals, not the sum of their durations: on 2 workers with overlapping and disjoint stub calls it equals the union to the timer's resolution and is at most the decision time; on 1 worker it equals the sum [PSE GP plan test list 16 SD12c, decided 2026-12-31; review of test list 16]" begin
    @testset "union of hand-made intervals (ns), lengths by hand" begin
        cases = [
            ("none", Tuple{Int, Int}[], 0),
            ("one", [(3, 10)], 7),
            ("disjoint, one worker: the sum", [(0, 10), (20, 25)], 15),
            ("overlapping (sum 25)", [(0, 10), (5, 20)], 20),
            ("started together on two workers (sum 20)", [(0, 10), (0, 10)], 10),
            ("nested (sum 110)", [(0, 100), (10, 20)], 100),
            ("touching", [(0, 10), (10, 15)], 15),
            ("unsorted, overlapping and disjoint (sum 42)", [(30, 40), (0, 10), (5, 12), (35, 50)], 32),
            ("time_ns values", [(UInt64(1_000_000_005), UInt64(1_000_000_009)), (UInt64(1_000_000_007), UInt64(1_000_000_012))], 7),
        ]
        @testset "$name" for (name, intervals, expected) in cases
            @test sd_call(:interval_union_ns, intervals) == expected
            # The test's own union, used on the stub calls below, agrees.
            @test sd_union_ns(intervals) == expected
        end
    end
    fixture = sd_fixture()
    warmup = 1
    timing_change = (workers::Union{Nothing, Integer}) -> function (c::AbstractDict)
        c["purpose"] = "timing"
        c["decisions"]["cache"] = false
        delete!(c["decisions"], "workers")
        c["timing"] = Dict("states" => 1, "warmup" => warmup)
        c["inputs"]["slice"] = [1, 2]
        workers === nothing || (c["execution"]["julia_threads"] = workers)
        return c
    end
    # Per timed search of a model with physics: the stub calls' union U and sum S (ns), and
    # the tolerance. The script's interval of a call encloses the stub's (its time_ns is read
    # before the hook is entered and after it returns), so physics_s >= U / 1e9 exactly; it is
    # longer only by the wrappers' overhead, bounded by 5 ms for restrict_state (handed to a
    # worker task through the pool's channel and back) and 1 ms per physics call (a closure
    # call, try/finally and a lock around the hook).
    searches = function (probe::AbstractDict)
        rows = sd_table(joinpath(probe["directory"], "decision_timing.csv"))
        with_physics = filter(r -> r["model"] != "M1", rows)
        segments = sd_probe_segments(probe)
        @test first(probe["events"]) == "restrict"
        @test length(segments) == (warmup + 1) * length(with_physics)
        out = NamedTuple[]
        for (j, r) in enumerate(with_physics)
            segment = segments[(warmup + 1) * j]
            restrict, calls = first(segment), segment[2:end]
            @test restrict.kind == "restrict" && all(c -> c.kind == "physics", calls)
            n = length(calls)
            @test n >= 1 && parse(Int, r["physics_calls"]) == n
            # restrict_state's interval is disjoint from the physics calls' (it returns before the search).
            @test all(c -> restrict.stop <= c.start, calls)
            U = sd_union_ns([(c.start, c.stop) for c in segment])
            S = sum(c.stop - c.start for c in segment)
            tolerance = 5_000_000 + 1_000_000 * n
            push!(out, (; model = r["model"], alpha = r["alpha"], U, S, tolerance, physics_s = parse(Float64, r["physics_s"]), decision_s = parse(Float64, r["decision_s"])))
        end
        return out
    end
    @testset "2 workers in a 2-thread Julia process: the union of overlapping and disjoint calls" begin
        workers = 2
        closed_loop = sd_closed_loop(
            joinpath(mktempdir(), "closed_loop_fixture_8_w2.toml"), joinpath(fixture.runs.nominal, "config.toml"); max_evaluations = 8,
            change = c -> (c["controller"]["workers"] = workers; c["execution"]["julia_threads"] = workers),
        )
        config = sd_config(; models = ("M1", "M2"), closed_loop, change = timing_change(workers))
        root = mktempdir()
        output = joinpath(mktempdir(), "probe.toml")
        helpers = joinpath(SD_ROOT, "test", "gp_single_decisions_helpers.jl")
        code = "using CO2CaptureAdsorptionModels, Test, TOML; include($(repr(helpers))); sd_timing_probe(ARGS[1], ARGS[2], ARGS[3])"
        child = `$(Base.julia_cmd()) --startup-file=no --threads=$workers --project=$(Base.active_project()) -e $code $config $root $output`
        finished = success(pipeline(child; stdout = devnull, stderr = joinpath(dirname(output), "stderr.txt")))
        finished || print(read(joinpath(dirname(output), "stderr.txt"), String))
        @test finished
        if finished
            probe = TOML.parsefile(output)
            @test probe["julia_threads"] == workers && probe["controllers"] == workers
            timed = searches(probe)
            @test length(timed) == 3
            for t in timed
                @test t.U / 1.0e9 <= t.physics_s <= (t.U + t.tolerance) / 1.0e9
                @test t.physics_s <= t.decision_s
            end
            # The calls overlapped by more than the tolerance in some timed search, so the sum
            # of durations lies outside the range above there.
            @test any(t -> t.S - t.U > t.tolerance, timed)
        end
    end
    @testset "1 worker in this 1-thread process: the union is the sum" begin
        @test Threads.nthreads() == 1
        config = sd_config(; models = ("M1", "M2"), closed_loop = fixture.closed_loop_8, change = timing_change(nothing))
        output = joinpath(mktempdir(), "probe.toml")
        sd_timing_probe(config, mktempdir(), output)
        probe = TOML.parsefile(output)
        @test probe["controllers"] == 1
        timed = searches(probe)
        @test length(timed) == 3
        for t in timed
            # Calls on one worker run one after another: their union is their sum.
            @test t.U == t.S
            @test t.S / 1.0e9 <= t.physics_s <= (t.S + t.tolerance) / 1.0e9
            @test t.physics_s <= t.decision_s
        end
    end
end

@testset "SD13: the smoke run writes exactly the listed columns, 4 (1 + n_alpha) + 1 rows per state in the stated order, the state_source and label on every row and in the provenance, leaves the repository unchanged, and reruns byte for byte [experiment rules; plan :233-234; test list 6 SD13; B3, B5 of the design]" begin
    fixture = sd_fixture()
    run = sd_smoke_run()
    file = (name::AbstractString) -> joinpath(run.directory, name)
    @test sd_header(file("decisions.csv")) == SD_DECISIONS_COLUMNS
    @test sd_header(file("candidates.csv")) == SD_CANDIDATES_COLUMNS
    @test sd_header(file("reproduction.csv")) == SD_REPRODUCTION_COLUMNS
    @test sd_header(file("timing.csv")) == SD_TIMING_COLUMNS
    decisions = sd_table(file("decisions.csv"))
    candidates = sd_table(file("candidates.csv"))
    # 2 states, alphas [0.05]: 4 (1 + 1) + 1 = 9 rows per state, keys listed by hand.
    @test length(decisions) == 2 * 9
    @test sd_keys(decisions) == sd_expected_keys(fixture.state_keys[1:2], SD_MODELS, [0.05])
    @test length(candidates) == sum(parse(Int, r["n_candidates"]) for r in decisions)
    # t_solve 5.0 s and max_evaluations 20 from the W21c copy, not from the decisions config.
    committed = TOML.parsefile(SD_SMOKE)
    @test isempty(sd_find_keys(committed, ("t_solve", "max_evaluations")))
    @test all(r -> parse(Int, r["n_candidates"]) <= 20, decisions) && any(r -> parse(Int, r["n_candidates"]) == 20, decisions)
    for name in ("decisions.csv", "candidates.csv", "reproduction.csv", "timing.csv")
        @test all(r -> r["label"] == SD_LABEL, sd_table(file(name)))
    end
    @test all(r -> r["state_source"] == "full_state", decisions)
    provenance = TOML.parsefile(file("provenance.toml"))
    @test provenance["state_source"] == "full_state" && haskey(provenance, "end_time")
    sources = TOML.parsefile(file("sources.toml"))
    @test sources["label"] == SD_LABEL && sources["state_source"] == "full_state"
    @test sources["states_sha256"] == sd_sha256(fixture.states)
    @test sources["states_rows"] == length(fixture.state_keys)
    @test sources["closed_loop_sha256"] == sd_sha256(fixture.closed_loop)
    @test normpath(sources["closed_loop"]) == normpath(fixture.closed_loop)
    @test sources["physics_sha256"] == sd_sha256(SD_W19_SMOKE)
    @test (sources["t_solve_s"], sources["omega"], sources["Pu_min"]) == (5.0, 0.7, 0.9)
    @test sources["fits"] == Dict(m => Dict(o => basename(fixture.fits[m][o]) for o in ("Pu", "Re", "beta")) for m in SD_MODELS)
    @test sort([r["run_id"] for r in sources["runs"]]) == sort([fixture.run_ids.nominal, fixture.run_ids.departure])
    for r in sources["runs"]
        p = TOML.parsefile(joinpath(fixture.launch["runs_root"], r["run_id"], "provenance.toml"))
        @test (r["commit"], r["end_time"]) == (p["commit"], p["end_time"])
    end
    @test run.before == run.after
    @testset "M1 and the reference: a rerun in another results root and a run on 2 workers write the same files, timing.csv and provenance.toml apart" begin
        a, b, w2 = sd_m1_run("a"), sd_m1_run("b"), sd_m1_run("w2"; workers = 2)
        @test a != b && dirname(a) != dirname(b)
        for name in ("decisions.csv", "candidates.csv", "reproduction.csv", "sources.toml")
            @test read(joinpath(a, name)) == read(joinpath(b, name))
            @test read(joinpath(a, name)) == read(joinpath(w2, name))
        end
        @test read(joinpath(a, "config.toml")) == read(joinpath(b, "config.toml"))
    end
    @testset "a no_correction config is refused with the W19 reason" begin
        refused = sd_refusal(root -> sd_main(sd_config(; change = c -> c["state_source"] = "no_correction"), root))
        @test refused.error isa ArgumentError && occursin("not implemented", refused.message)
        @test isempty(refused.root_entries)
    end
end

@testset "SD14 (a): the member-config tool writes contiguous member slices that partition the design's ranges and a manifest of one task per member, the same bytes on every run; the committed sets regenerate byte for byte [plan Sec. 10 (W14), question 11; test list 6 SD14; TD1 pattern]" begin
    fixture = sd_fixture()
    design = Dict{String, Any}(
        "seed" => 20261227, "set" => "fixture", "purpose" => "pilot", "state_source" => "full_state", "states" => fixture.states,
        "ranges" => [[1, 1], [2, 4]], "slice_size" => 2, "closed_loop" => fixture.closed_loop,
        # A pilot config's controller numerics are the closed-loop config's (B2): the W19 pilot config's, W21c's design.
        "physics" => "experiments/configs/mpc_predictions/pilot/mpc_predictions_pilot_mpc_train_launch_test_r1-r1.toml",
        "alphas" => [0.05, 0.01, 0.1], "workers" => 1, "fits" => Dict{String, Any}("M1" => Dict{String, Any}(fixture.fits["M1"])),
        "provisional" => ["job.memory_bytes", "job.walltime_s"], "job" => Dict{String, Any}("memory_bytes" => 4294967296, "walltime_s" => 3600),
        "execution" => Dict{String, Any}("julia_threads" => 1, "blas_threads" => 1),
    )
    path = sd_write_toml(joinpath(mktempdir(), "gp_single_decisions_design_fixture.toml"), design)
    outputs = [joinpath(mktempdir(), "out") for _ in 1:2]
    tool = shared_sandbox(SD_TOOL)
    for output in outputs
        Base.invokelatest(sandbox_global(tool, :main), path, output; repository = SD_ROOT)
    end
    names = sort!(filter(endswith(".toml"), readdir(outputs[1])))
    # Ranges [1, 1] and [2, 4] in slices of at most 2: [1, 1], [2, 3], [4, 4].
    @test names == ["decisions_fixture_1.toml", "decisions_fixture_2.toml", "decisions_fixture_3.toml"]
    slices = [TOML.parsefile(joinpath(outputs[1], n))["inputs"]["slice"] for n in names]
    @test slices == [[1, 1], [2, 3], [4, 4]]
    @test all(s -> s[1] <= s[2], slices)
    @test reduce(vcat, [collect(s[1]:s[2]) for s in slices]) == collect(1:4)
    manifest = TOML.parsefile(joinpath(outputs[1], "cluster", "gp_single_decisions_fixture.toml"))
    @test length(manifest["members"]) == length(names)
    @testset "a range past the end of the states file (4 rows) is refused, nothing written" begin
        beyond = sd_write_toml(joinpath(mktempdir(), "gp_single_decisions_design_fixture.toml"), merge(design, Dict{String, Any}("ranges" => [[1, 1], [2, 5]])))
        output = joinpath(mktempdir(), "out")
        refused = sd_refusal(_ -> Base.invokelatest(sandbox_global(tool, :main), beyond, output; repository = SD_ROOT))
        @test refused.error isa ArgumentError
        @test all(n -> occursin(n, refused.message), ["ranges", "[2, 5]", "4 rows"])
        @test !ispath(output)
    end
    for (dir_a, dir_b) in ((outputs[1], outputs[2]),), (p, _, files) in walkdir(dir_a), f in files
        @test read(joinpath(p, f)) == read(joinpath(dir_b, relpath(joinpath(p, f), dir_a)))
    end
    # The committed sets: each committed design regenerates its committed directory byte for byte.
    designs = filter(f -> startswith(f, "gp_single_decisions_design_") && endswith(f, ".toml"), readdir(joinpath(SD_ROOT, "tools")))
    @test !isempty(designs)
    for d in designs
        set = TOML.parsefile(joinpath(SD_ROOT, "tools", d))["set"]
        committed = joinpath(SD_CONFIGS, "gp", "decisions", set)
        output = joinpath(mktempdir(), "out")
        Base.invokelatest(sandbox_global(tool, :main), joinpath(SD_ROOT, "tools", d), output; repository = SD_ROOT)
        for (p, _, files) in walkdir(committed), f in files
            @test read(joinpath(p, f)) == read(joinpath(output, relpath(joinpath(p, f), committed)))
        end
        @test sort([relpath(joinpath(p, f), output) for (p, _, fs) in walkdir(output) for f in fs]) ==
            sort([relpath(joinpath(p, f), committed) for (p, _, fs) in walkdir(committed) for f in fs])
    end
end

@testset "SD14 (b): the report refuses members at different commits, with a different states SHA-256, fit run IDs or closed-loop config, a state_source column unlike their sources', other config differences, overlapping or missing states, also before the first and after the last member [plan :234; test list 6 SD14, question 11; states row count 2026-12-28]" begin
    rows_for = function (run::AbstractString, cycles::Vector{Int})
        rows = Dict{String, Any}[]
        for c in cycles, (m, a) in (("M1", ""), ("M1", "0.05"), (SD_REFERENCE, ""))
            push!(rows, Dict{String, Any}("run_id" => run, "cycle" => c, "point" => 3, "model" => m, "alpha" => a, "psi" => a == "" ? 0.0 : margin(0.05), "Pu_realised" => 0.95, "Re_omega_realised" => 0.9 + c / 1000))
        end
        return rows
    end
    cases = [
        ("a different commit", (; commit = "1111111"), ["commit"]),
        ("a different states SHA-256", (; sources = Dict{String, Any}("states_sha256" => repeat("d", 64))), ["states_sha256"]),
        ("different fit run IDs", (; sources = Dict{String, Any}("fits" => Dict{String, Any}("M1" => Dict{String, Any}("Pu" => "other", "Re" => "gp_fit_M1_Re", "beta" => "gp_fit_M1_beta")))), ["fits"]),
        ("a different closed-loop config", (; sources = Dict{String, Any}("closed_loop_sha256" => repeat("e", 64))), ["closed_loop"]),
        ("another config difference than the slice", (; config_change = c -> c["seed"] = 1), ["config"]),
        ("overlapping states", (; slice = [2, 3]), ["overlap"]),
        ("missing states", (; slice = [4, 5], states_rows = 5), ["missing"]),
        # sources.toml records the states file's row count; the pool must start at row 1 and end at its last row.
        ("states missing before the first member", (; slice_a = [2, 3], slice = [4, 5], states_rows = 5), ["missing", "states 1 to 1", "[2, 3]"]),
        ("states missing after the last member", (; states_rows = 6), ["missing", "states 5 to 6", "[3, 4]"]),
        ("a different states row count", (; sources = Dict{String, Any}("states_rows" => 5)), ["states_rows"]),
        ("a last slice past the states file's end", (; states_rows = 3), ["ends past", "[3, 4]", "3 rows"]),
        ("a state_source column unlike the member's sources", (; rows = map(r -> merge(r, Dict{String, Any}("state_source" => "no_correction")), rows_for("rB", [5, 7]))), ["state_source"]),
    ]
    for (what, change, needles) in cases
        root = mktempdir()
        sd_member(
            root, "member_a"; label = "sd_a-r1", slice = get(change, :slice_a, [1, 2]), states_rows = get(change, :states_rows, 4),
            rows = rows_for("rA", [3, 5]),
        )
        sd_member(
            root, "member_b"; label = "sd_b-r1", slice = get(change, :slice, [3, 4]), states_rows = get(change, :states_rows, 4),
            rows = get(change, :rows, rows_for("rB", [5, 7])),
            commit = get(change, :commit, "0000000"), sources = get(change, :sources, Dict{String, Any}()),
            config_change = get(change, :config_change, identity),
        )
        batch = sd_batch(root, "batch", [("sd_a-r1", "member_a"), ("sd_b-r1", "member_b")])
        refused = sd_refusal(r -> sd_report_main(sd_report_config([batch]), root))
        @testset "$what" begin
            @test refused.error isa ArgumentError
            @test all(n -> occursin(n, refused.message), needles)
        end
    end
    @testset "full_state and no_correction members are pooled separately, each into its own rates and recovery files" begin
        root = mktempdir()
        sd_member(root, "member_a"; label = "sd_a-r1", slice = [1, 2], states_rows = 4, rows = rows_for("rA", [3, 5]))
        sd_member(root, "member_b"; label = "sd_b-r1", slice = [3, 4], states_rows = 4, rows = rows_for("rB", [5, 7]))
        nc = (run::AbstractString, cycles::Vector{Int}) -> map(r -> merge(r, Dict{String, Any}("state_source" => "no_correction", "Re_omega_realised" => 0.8)), rows_for(run, cycles))
        sd_member(root, "member_c"; label = "sd_c-r1", slice = [1, 2], states_rows = 4, rows = nc("rA", [3, 5]), state_source = "no_correction")
        sd_member(root, "member_d"; label = "sd_d-r1", slice = [3, 4], states_rows = 4, rows = nc("rB", [5, 7]), state_source = "no_correction")
        both = sd_batch(root, "both", [("sd_a-r1", "member_a"), ("sd_b-r1", "member_b"), ("sd_c-r1", "member_c"), ("sd_d-r1", "member_d")])
        full = sd_batch(root, "full", [("sd_a-r1", "member_a"), ("sd_b-r1", "member_b")])
        nocorr = sd_batch(root, "nocorr", [("sd_c-r1", "member_c"), ("sd_d-r1", "member_d")])
        pooled = sd_report_main(sd_report_config([both]), root)
        alone_full = sd_report_main(sd_report_config([full]), root)
        alone_nc = sd_report_main(sd_report_config([nocorr]), root)
        for kind in ("rates", "recovery")
            @test read(joinpath(pooled, "$(kind)_full_state.csv")) == read(joinpath(alone_full, "$(kind)_full_state.csv"))
            @test read(joinpath(pooled, "$(kind)_no_correction.csv")) == read(joinpath(alone_nc, "$(kind)_no_correction.csv"))
            @test !isfile(joinpath(alone_full, "$(kind)_no_correction.csv"))
        end
    end
end

@testset "SD14 (c): one M1 run over four states and two half-slice runs pooled as (A, B) and as (B, A) give the same rates and recovery [test list 6 SD14, question 11]" begin
    full = sd_m1_run("full"; slice = [1, 4])
    a = sd_m1_run("a")
    b = sd_m1_run("b34"; slice = [3, 4])
    root = mktempdir()
    for directory in (full, a, b)
        cp(directory, joinpath(root, basename(directory)))
    end
    label = (d::AbstractString) -> TOML.parsefile(joinpath(d, "provenance.toml"))["run_label"]
    one = sd_batch(root, "one", [(label(full), basename(full))])
    ab = sd_batch(root, "ab", [(label(a), basename(a)), (label(b), basename(b))])
    ba = sd_batch(root, "ba", [(label(b), basename(b)), (label(a), basename(a))])
    reports = Dict(id => sd_report_main(sd_report_config([id]), root) for id in (one, ab, ba))
    for kind in ("rates_full_state.csv", "recovery_full_state.csv")
        @test read(joinpath(reports[one], kind)) == read(joinpath(reports[ab], kind))
        @test read(joinpath(reports[one], kind)) == read(joinpath(reports[ba], kind))
    end
end

@testset "RR5: with its fits relative results/ paths the smoke config (stub physics, purpose kept) reads them from RESULTS_ROOT and gives the absolute-path run's decisions, candidates, reproduction and sources; fit runs absolute with launch inputs relative do not trip the different-launches check [PSE GP plan test list 10, RR5]" begin
    mktempdir() do parent
        f = sd_rr_fixture(parent)
        outputs = ("Pu", "Re", "beta")
        relative_inputs = (m::AbstractString) -> Dict(k => rr_relative(v, f.results) for (k, v) in f.fit_inputs(m))
        relocate = function (entries::Function)
            for m in f.models, o in outputs
                rr_relocate!(joinpath(f.fits[m][o], "config.toml"), entries(m, o))
            end
        end
        config = function (fits::AbstractDict)
            change = (c::AbstractDict) -> (c["purpose"] = "kept"; c["inputs"]["physics"] = f.physics_config; c["inputs"]["slice"] = [1, 1]; c)
            return sd_config(; models = f.models, fits, change)
        end
        hooks = (; physics = sd_stub_physics(sd_recorder()))
        main = sandbox_global(sd_script(), :main)
        # Case 1: every path absolute, then the fits and every path in their configs relative.
        relocate((m, o) -> f.fit_inputs(m))
        with_absolute = sd_main(config(f.fits), mktempdir(); hooks = sd_hooks(hooks))
        relative_fits = Dict(m => Dict(o => rr_relative(f.fits[m][o], f.results) for o in outputs) for m in f.models)
        @test all(rr_absent, [v for m in f.models for v in values(relative_fits[m])])
        @test all(rr_absent, [v for m in f.models for v in values(relative_inputs(m))])
        relocate((m, o) -> relative_inputs(m))
        relative_config = config(relative_fits)
        with_relative = withenv("RESULTS_ROOT" => f.results) do
            Base.invokelatest(main, relative_config; repository = SD_ROOT, hooks = sd_hooks(hooks))
        end
        @test dirname(with_relative) == f.results
        decisions = sd_table(joinpath(with_relative, "decisions.csv"))
        @test Set(r["model"] for r in decisions) == Set(["M1", "M2", SD_REFERENCE])
        # decisions.csv, candidates.csv and reproduction.csv have no wall-clock column
        # (timing.csv holds the wall times): every column must match.
        for file in ("decisions.csv", "candidates.csv", "reproduction.csv")
            @test read(joinpath(with_relative, file)) == read(joinpath(with_absolute, file))
        end
        timing = [readlines(joinpath(d, "timing.csv")) for d in (with_absolute, with_relative)]
        @test timing[1][1] == timing[2][1] && length(timing[1]) == length(timing[2])
        sources = [TOML.parsefile(joinpath(d, "sources.toml")) for d in (with_absolute, with_relative)]
        @test sources[2]["fits"] == sources[1]["fits"] == Dict(m => Dict(o => basename(f.fits[m][o]) for o in outputs) for m in f.models)
        @test sources[2] == sources[1]
        # Case 2: fit runs absolute, the Pu fits naming the launch by absolute paths and the
        # others by results/ paths, the same files. A load_state hook that throws stops main
        # after every check before the first state.
        sentinel = "RR5: decision_inputs passed"
        stopped = function ()
            try
                withenv("RESULTS_ROOT" => f.results) do
                    stop = sd_hooks(merge(hooks, (; load_state = (path, record, ncells) -> error(sentinel))))
                    Base.invokelatest(main, config(f.fits); repository = SD_ROOT, hooks = stop)
                end
            catch caught
                return sprint(showerror, caught)
            end
            return ""
        end
        relocate((m, o) -> o == "Pu" ? merge(relative_inputs(m), f.launch) : relative_inputs(m))
        message = stopped()
        @test occursin(sentinel, message)
        @test !occursin("different launches", message)
        # Control: with the Pu fits naming the fixture's own launch (other files with the same
        # content), the check fires.
        relocate((m, o) -> o == "Pu" ? merge(relative_inputs(m), sd_fixture().launch) : relative_inputs(m))
        @test occursin("the fits name different launches", stopped())
    end
end
