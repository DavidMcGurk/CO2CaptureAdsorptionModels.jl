# Test list 20 of docs/plans/pse-gaussian-processes.md (Sec. 11.20): choosing the kept M3
# and M4 fits and generating part 2 of the kept single-decision array. tools/gp_kept_fit_choice.jl
# reads a choice file naming, per model (M3, M4) and output, the from-scratch and the nested
# candidate fit by config (plus run where known), finds each run in the results root, picks
# the higher recorded bound (the from-scratch fit on an exact tie), and writes the part-2
# design, a record of the choice and the Pu evaluation configs (question 16 (b)).
#
# Fixtures: a results root under mktempdir() with fabricated gp_fit runs (config.toml from
# the committed fit configs, with fabricated physics tables per model so that a wrong source
# shows; fit.toml with fabricated start bounds). The committed part-1 design and
# evaluate_M1_Pu.toml are read, never written; every output goes under mktempdir(). No fit,
# no simulation. KC12 (each test fails on wrong code) is shown by runs against altered code,
# not by a test set.
using CO2CaptureAdsorptionModels
using Test
using TOML: TOML

@isdefined(call_sandbox) || include("sandbox.jl")

const KC_ROOT = pkgdir(CO2CaptureAdsorptionModels)
const KC_TOOL = joinpath(KC_ROOT, "tools", "gp_kept_fit_choice.jl")
const KC_GENERATOR = joinpath(KC_ROOT, "tools", "gp_single_decisions_configs.jl")
const KC_EVALUATE = joinpath(KC_ROOT, "experiments", "gp_evaluate.jl")
const KC_PART_1 = joinpath(KC_ROOT, "tools", "gp_single_decisions_design_kept_full_state_1.toml")
const KC_TEMPLATE = joinpath(KC_ROOT, "experiments", "configs", "gp", "evaluate_M1_Pu.toml")
const KC_CHOICE = joinpath(KC_ROOT, "tools", "gp_kept_fit_choice_full_state.toml")
const KC_GP = joinpath(KC_ROOT, "experiments", "configs", "gp")
const KC_OUTPUTS = ("Pu", "Re", "beta")
const KC_MODELS = ("M3", "M4")
const KC_SOURCE = Dict("M3" => "M1", "M4" => "M2")
const KC_DESIGN = "tools/gp_single_decisions_design_kept_full_state_2.toml"
const KC_RECORD = "tools/gp_kept_fit_choice_full_state_record.toml"

# `name(args...; kwargs...)` of the tool, called in the latest world (anonymous, since a
# keyword splat cannot carry a type annotation; as jc_call of closed_loop_january_configs.jl).
kc_call = (name::Symbol, args::Any...; kwargs...) -> Base.invokelatest(sandbox_global(shared_sandbox(KC_TOOL), name), args...; kwargs...)

"""
    kc_toml(path::AbstractString, data::AbstractDict) -> String

Write `data` as TOML to `path`, making its directory; return `path`.
"""
function kc_toml(path::AbstractString, data::AbstractDict)
    mkpath(dirname(path))
    open(io -> TOML.print(io, data; sorted = true), path, "w")
    return path
end

"""
    kc_scratch_config(model::AbstractString, output::AbstractString) -> String

The committed from-scratch fit config of `model` and `output`: fit_<model>_<output>.toml,
for M4 Pu the 3-thread rerun's (plan Sec. 11.18).
"""
kc_scratch_config(model::AbstractString, output::AbstractString) =
    joinpath(KC_GP, model == "M4" && output == "Pu" ? "fit_M4_Pu_threads3.toml" : "fit_$(model)_$(output).toml")

"""
    kc_nested_config(model::AbstractString, output::AbstractString) -> String

The committed nested fit config of `model` and `output` (plan Sec. 11.17).
"""
kc_nested_config(model::AbstractString, output::AbstractString) = joinpath(KC_GP, "fit_$(model)_from_$(KC_SOURCE[model])_$(output).toml")

"""
    kc_physics!(config::AbstractDict, model::AbstractString) -> AbstractDict

Give `config` the fabricated physics table of `model`, so that an evaluation config whose
physics came from another fit would show.
"""
function kc_physics!(config::AbstractDict, model::AbstractString)
    config["inputs"]["physics"] = "results/kc_physics_$model/batch.toml"
    config["inputs"]["physics_runs_root"] = "results/kc_runs_$model"
    return config
end

"""
    kc_run!(root::AbstractString, name::AbstractString, config::AbstractDict, record::AbstractDict) -> String

A fabricated gp_fit run `name` under `root`: config.toml (`config`), fit.toml (`record`)
and provenance.toml; returns its `results/...` path.
"""
function kc_run!(root::AbstractString, name::AbstractString, config::AbstractDict, record::AbstractDict)
    kc_toml(joinpath(root, name, "config.toml"), config)
    kc_toml(joinpath(root, name, "fit.toml"), record)
    kc_toml(joinpath(root, name, "provenance.toml"), Dict("commit" => "a"^40, "seed" => config["seed"]))
    return "results/$name"
end

"""
    kc_record(kind::AbstractString, output::AbstractString, bound::Real; start_from::Union{Nothing, AbstractString} = nothing) -> Dict

A fabricated fit.toml whose best start (2 of 3) has bound `bound`; start 1 failed ("-Inf").
"""
function kc_record(kind::AbstractString, output::AbstractString, bound::Real; start_from::Union{Nothing, AbstractString} = nothing)
    record = Dict{String, Any}(
        "kind" => kind, "output" => output, "start_bounds" => Any["-Inf", Float64(bound), Float64(bound) - 1.0], "best_start" => 2,
        "converged" => true,
    )
    start_from === nothing || (record["start_from"] = start_from; record["start_heuristic"] = false)
    return record
end

"""
    kc_fixture(; bounds::AbstractDict = Dict(), change::Function = (key::Tuple, config::AbstractDict, record::AbstractDict) -> nothing, change_choice::Function = (choice::AbstractDict) -> nothing) -> NamedTuple

A results root and choice file under mktempdir(). Per model M3, M4 and output: the source
fit (M1 or M2) and a from-scratch and a nested candidate run, configs from the committed
ones with the model's fabricated physics table, the nested start_from naming the source
run; the M2 Pu run of part 1 (its run ID read from the committed part-1 design). Bounds:
`bounds[(model, output, which)]`, else 1000 (from_scratch) and 2000 (nested). `change(key,
config, record)` edits a candidate (key `(model, output, which)`) before it is written;
`change_choice` edits the choice file. The M3 from-scratch candidates are pinned by run,
the others found by scan. Returns `dir`, `root`, `choice` (path), `output` (absent),
`runs` (key => `results/...` path) and `configs` (key => config path).
"""
function kc_fixture(;
        bounds::AbstractDict = Dict(), change::Function = (key::Tuple, config::AbstractDict, record::AbstractDict) -> nothing,
        change_choice::Function = (choice::AbstractDict) -> nothing,
    )
    dir = mktempdir()
    root = joinpath(dir, "results")
    runs, configs = Dict{Tuple, String}(), Dict{Tuple, String}()
    candidates = Dict{String, Any}()
    for model in KC_MODELS, output in KC_OUTPUTS
        source_kind = KC_SOURCE[model]
        source_config = kc_physics!(TOML.parsefile(joinpath(KC_GP, "fit_$(source_kind)_$(output).toml")), source_kind)
        source = kc_run!(root, "gp_fit_source_$(source_kind)_$output", source_config, kc_record(source_kind, output, 500.0))
        for which in ("from_scratch", "nested")
            key = (model, output, which)
            config = kc_physics!(TOML.parsefile(which == "nested" ? kc_nested_config(model, output) : kc_scratch_config(model, output)), model)
            which == "nested" && (config["fit"]["start_from"] = source)
            record = kc_record(model, output, get(bounds, key, which == "nested" ? 2000.0 : 1000.0); start_from = which == "nested" ? source : nothing)
            change(key, config, record)
            configs[key] = kc_toml(joinpath(dir, "configs", "fit_$(model)_$(output)_$which.toml"), config)
            runs[key] = kc_run!(root, "gp_fit_$(model)_$(output)_$which", config, record)
            entry = Dict{String, Any}("config" => configs[key])
            (model, which) == ("M3", "from_scratch") && (entry["run"] = runs[key])
            candidates[model] = get(candidates, model, Dict{String, Any}())
            candidates[model][output] = get(candidates[model], output, Dict{String, Any}())
            candidates[model][output][which] = entry
        end
    end
    m2_run = TOML.parsefile(KC_PART_1)["fits"]["M2"]["Pu"]
    kc_run!(root, basename(m2_run), kc_physics!(TOML.parsefile(joinpath(KC_GP, "fit_M2_Pu.toml")), "M2"), kc_record("M2", "Pu", 900.0))
    choice = Dict{String, Any}(
        "set" => "kept_full_state_2", "state_source" => "full_state", "part_1" => KC_PART_1, "design" => KC_DESIGN,
        "record" => KC_RECORD, "evaluation_template" => KC_TEMPLATE, "evaluations" => "experiments/configs/gp",
        "evaluate_part_1" => ["M2"], "candidates" => candidates,
    )
    change_choice(choice)
    path = kc_toml(joinpath(dir, "gp_kept_fit_choice_fixture.toml"), choice)
    return (; dir, root, choice = path, output = joinpath(dir, "out"), runs, configs)
end

"""
    kc_main(fixture::NamedTuple; fixed_only::Bool = false) -> Vector{String}

The tool's `main` on the fixture's choice file, results root and output directory.
"""
kc_main(fixture::NamedTuple; fixed_only::Bool = false) =
    kc_call(:main, fixture.choice; root = fixture.root, repository = KC_ROOT, output = fixture.output, fixed_only)

"""
    kc_refusal(fixture::NamedTuple) -> NamedTuple

The exception of `kc_main(fixture)` (`error`, `message`), or `nothing` and "" if none.
"""
function kc_refusal(fixture::NamedTuple)
    try
        kc_main(fixture)
    catch caught
        return (; error = caught, message = caught isa ArgumentError ? caught.msg : sprint(showerror, caught))
    end
    return (; error = nothing, message = "")
end

"""
    kc_files(directory::AbstractString) -> Vector{String}

The files under `directory`, relative to it, sorted; empty if it does not exist.
"""
kc_files(directory::AbstractString) =
    isdir(directory) ? sort!([relpath(joinpath(p, f), directory) for (p, _, fs) in walkdir(directory) for f in fs]) : String[]

"""
    kc_git_status() -> String

`git status --porcelain --untracked-files=all --ignored` of the repository: ignored paths
(results/, figures/) included.
"""
kc_git_status() = read(`git -C $KC_ROOT status --porcelain --untracked-files=all --ignored`, String)

"""
    kc_pin_m4_re(choice::AbstractDict) -> AbstractDict

Pin both M4 Re candidates of a fixture's choice file to their runs: with start_from removed
from the nested config, or added to the from-scratch one, the two configs are equal and a
scan would find both runs.
"""
function kc_pin_m4_re(choice::AbstractDict)
    for which in ("from_scratch", "nested")
        choice["candidates"]["M4"]["Re"][which]["run"] = "results/gp_fit_M4_Re_$which"
    end
    return choice
end

@testset "KC1: of two candidates the one with the higher recorded bound (its best start's) is chosen, in either direction; the record names both runs and bounds [PSE GP plan test list 20; question 16 (d); Sec. 11.17]" begin
    # M3 Pu and M4 Re: nested higher; M3 Re and M4 Pu: from scratch higher; M3 beta and M4
    # beta: the defaults (nested higher).
    bounds = Dict(
        ("M3", "Pu", "from_scratch") => 7447.0, ("M3", "Pu", "nested") => 11969.0,
        ("M3", "Re", "from_scratch") => -100.5, ("M3", "Re", "nested") => -100.75,
        ("M4", "Pu", "from_scratch") => 3.25, ("M4", "Pu", "nested") => 3.0,
        ("M4", "Re", "from_scratch") => 40.0, ("M4", "Re", "nested") => 40.5,
    )
    fixture = kc_fixture(; bounds)
    kc_main(fixture)
    design = TOML.parsefile(joinpath(fixture.output, KC_DESIGN))
    record = TOML.parsefile(joinpath(fixture.output, KC_RECORD))
    expected = Dict(
        ("M3", "Pu") => "nested", ("M3", "Re") => "from_scratch", ("M3", "beta") => "nested",
        ("M4", "Pu") => "from_scratch", ("M4", "Re") => "nested", ("M4", "beta") => "nested",
    )
    for model in KC_MODELS, output in KC_OUTPUTS
        which = expected[(model, output)]
        @test design["fits"][model][output] == fixture.runs[(model, output, which)]
        entry = record[model][output]
        @test entry["chosen"] == which
        @test entry["reason"] == "higher recorded bound"
        for w in ("from_scratch", "nested")
            @test entry[w]["run"] == fixture.runs[(model, output, w)]
            @test entry[w]["config"] == fixture.configs[(model, output, w)]
            @test entry[w]["bound"] == get(bounds, (model, output, w), w == "nested" ? 2000.0 : 1000.0)
            @test entry[w]["best_start"] == 2
        end
        @test entry["nested"]["start_from"] == "results/gp_fit_source_$(KC_SOURCE[model])_$output"
    end
end

@testset "KC2: on an exact tie of recorded bounds the from-scratch fit is chosen [PSE GP plan test list 20, tie rule]" begin
    bounds = Dict((m, o, w) => 1234.5 for m in KC_MODELS for o in KC_OUTPUTS for w in ("from_scratch", "nested"))
    fixture = kc_fixture(; bounds)
    kc_main(fixture)
    design = TOML.parsefile(joinpath(fixture.output, KC_DESIGN))
    record = TOML.parsefile(joinpath(fixture.output, KC_RECORD))
    for model in KC_MODELS, output in KC_OUTPUTS
        @test design["fits"][model][output] == fixture.runs[(model, output, "from_scratch")]
        @test record[model][output]["chosen"] == "from_scratch"
        @test record[model][output]["reason"] == "exact tie of recorded bounds: the from-scratch fit (tie rule)"
    end
    # One ulp apart is not a tie (the rule: equal Float64 values): the higher bound wins.
    b = 43185.89910584196
    bounds = Dict(
        ("M3", "Pu", "from_scratch") => b, ("M3", "Pu", "nested") => nextfloat(b),
        ("M3", "Re", "from_scratch") => b, ("M3", "Re", "nested") => prevfloat(b),
    )
    fixture = kc_fixture(; bounds)
    kc_main(fixture)
    record = TOML.parsefile(joinpath(fixture.output, KC_RECORD))
    @test (record["M3"]["Pu"]["chosen"], record["M3"]["Pu"]["reason"]) == ("nested", "higher recorded bound")
    @test (record["M3"]["Re"]["chosen"], record["M3"]["Re"]["reason"]) == ("from_scratch", "higher recorded bound")
    @test record["M3"]["Pu"]["nested"]["bound"] == nextfloat(b)
end

@testset "KC3: refusals, each before anything is written, with a message naming the candidate and the difference [PSE GP plan test list 20]" begin
    key = ("M4", "Re", "nested")
    other = ("M4", "Re", "from_scratch")
    remove_fit = function (fixture::NamedTuple)
        rm(joinpath(fixture.root, basename(fixture.runs[key]), "fit.toml"))
        return fixture
    end
    cases = [
        "missing fit.toml" => (
            remove_fit(kc_fixture()),
            ["M4 Re", "nested", "gp_fit_M4_Re_nested", "no fit.toml"],
        ),
        "pinned run absent" => (
            kc_fixture(; change_choice = c -> (c["candidates"]["M3"]["Pu"]["from_scratch"]["run"] = "results/gp_fit_absent")),
            ["M3 Pu", "from_scratch", "gp_fit_absent", "no run directory"],
        ),
        "no run matches the config" => (
            kc_fixture(; change_choice = c -> (c["candidates"]["M4"]["Re"]["nested"]["config"] = kc_nested_config("M4", "Re"))),
            ["M4 Re", "nested", "no gp_fit run", "fit_M4_from_M2_Re.toml"],
        ),
        "two runs match the config" => (
            let fixture = kc_fixture()
                cp(joinpath(fixture.root, basename(fixture.runs[key])), joinpath(fixture.root, "gp_fit_M4_Re_nested_copy"))
                fixture
            end,
            ["M4 Re", "nested", "2 gp_fit runs", "gp_fit_M4_Re_nested", "gp_fit_M4_Re_nested_copy", "run"],
        ),
        "pinned run of another config" => (
            kc_fixture(; change_choice = c -> (c["candidates"]["M3"]["Pu"]["from_scratch"]["run"] = "results/gp_fit_M3_Re_from_scratch")),
            ["M3 Pu", "from_scratch", "gp_fit_M3_Re_from_scratch", "config.toml differs from"],
        ),
        "model kind" => (
            kc_fixture(; change = (k, c, r) -> k == key && (c["model"]["kind"] = "M3"; r["kind"] = "M3")),
            ["M4 Re", "nested", "model M3", "not M4"],
        ),
        "output" => (
            kc_fixture(; change = (k, c, r) -> k == key && (c["model"]["output"] = "beta"; r["output"] = "beta")),
            ["M4 Re", "nested", "output beta", "not Re"],
        ),
        "inputs" => (
            kc_fixture(; change = (k, c, r) -> k == key && (c["model"]["inputs"] = reverse(c["model"]["inputs"]))),
            ["M4 Re", "inputs", "differ"],
        ),
        "state_source" => (
            kc_fixture(; change = (k, c, r) -> k == key && (c["inputs"]["state_source"] = "no_correction")),
            ["M4 Re", "state_source", "no_correction", "full_state"],
        ),
        "inducing count" => (
            kc_fixture(; change = (k, c, r) -> k == key && (c["model"]["inducing"] = 500)),
            ["M4 Re", "inducing", "500", "1000"],
        ),
        "seed" => (
            kc_fixture(; change = (k, c, r) -> k == key && (c["seed"] = 1)),
            ["M4 Re", "seed", "1", string(TOML.parsefile(kc_scratch_config("M4", "Re"))["seed"])],
        ),
        "other entries (physics table)" => (
            kc_fixture(; change = (k, c, r) -> k == key && (c["inputs"]["physics"] = "results/kc_other/batch.toml")),
            ["M4 Re", "[inputs]", "differ"],
        ),
        "[model] samples_per_cycle" => (
            kc_fixture(; change = (k, c, r) -> k == key && (c["model"]["samples_per_cycle"] = 2)),
            ["M4 Re", "[model]", "differ"],
        ),
        "[fit] iterations" => (
            kc_fixture(; change = (k, c, r) -> k == key && (c["fit"]["iterations"] = 500)),
            ["M4 Re", "[fit] other than start_from", "differ"],
        ),
        "[fit] restarts" => (
            kc_fixture(; change = (k, c, r) -> k == key && (c["fit"]["restarts"] = 5)),
            ["M4 Re", "[fit] other than start_from", "differ"],
        ),
        "pinned run outside the results root" => (
            let fixture = kc_fixture()
                outside = joinpath(fixture.dir, "elsewhere", "gp_fit_M3_Pu_outside")
                mkpath(dirname(outside))
                cp(joinpath(fixture.root, basename(fixture.runs[("M3", "Pu", "from_scratch")])), outside)
                choice = TOML.parsefile(fixture.choice)
                choice["candidates"]["M3"]["Pu"]["from_scratch"]["run"] = outside
                kc_toml(fixture.choice, choice)
                fixture
            end,
            ["M3 Pu", "from_scratch", "gp_fit_M3_Pu_outside", "does not lie directly under the results root"],
        ),
        "nested start from the wrong kind" => (
            kc_fixture(;
                change = (k, c, r) -> k == key && (c["fit"]["start_from"] = "results/gp_fit_source_M1_Re"; r["start_from"] = "results/gp_fit_source_M1_Re"),
            ),
            ["M4 Re", "nested", "start_from", "gp_fit_source_M1_Re", "model M1", "M2"],
        ),
        "nested without start_from" => (
            kc_fixture(; change = (k, c, r) -> k == key && (delete!(c["fit"], "start_from"); delete!(r, "start_from")), change_choice = kc_pin_m4_re),
            ["M4 Re", "nested", "no [fit] start_from"],
        ),
        "from scratch with start_from" => (
            kc_fixture(; change = (k, c, r) -> k == other && (c["fit"]["start_from"] = "results/gp_fit_source_M2_Re"), change_choice = kc_pin_m4_re),
            ["M4 Re", "from_scratch", "start_from"],
        ),
        "both candidates missing" => (
            kc_fixture(;
                change_choice = c -> (c["candidates"]["M4"]["Re"] = Dict("from_scratch" => Dict("config" => "a.toml", "missing" => "x"), "nested" => Dict("config" => "b.toml", "missing" => "y"))),
            ),
            ["M4 Re", "both candidates are missing"],
        ),
        "best start's bound not finite" => (
            kc_fixture(; change = (k, c, r) -> k == key && (r["best_start"] = 1)),
            ["M4 Re", "nested", "not finite"],
        ),
        "an existing output with other bytes" => (
            let fixture = kc_fixture()
                mkpath(joinpath(fixture.output, "tools"))
                write(joinpath(fixture.output, KC_RECORD), "stale\n")
                fixture
            end,
            ["exists", "gp_kept_fit_choice_full_state_record.toml", "differs"],
        ),
    ]
    @testset "$label" for (label, (fixture, fragments)) in cases
        existing = kc_files(fixture.output)
        refused = kc_refusal(fixture)
        @test refused.error isa ArgumentError
        for fragment in fragments
            @test occursin(fragment, refused.message)
        end
        @test kc_files(fixture.output) == existing
    end
end

@testset "KC4: the part-2 design's shared entries equal part 1's (states, ranges, slices, seed, closed loop, physics, alphas, workers, job, execution, ...); its set is kept_full_state_2 [PSE GP plan Sec. 11.13, amendment of 2026-12-31]" begin
    fixture = kc_fixture()
    kc_main(fixture)
    design = TOML.parsefile(joinpath(fixture.output, KC_DESIGN))
    part_1 = TOML.parsefile(KC_PART_1)
    shared = (d::AbstractDict) -> filter(p -> !(first(p) in ("set", "fits")), d)
    @test shared(design) == shared(part_1)
    @test sort!(collect(keys(design))) == sort!(collect(keys(part_1)))
    @test design["set"] == "kept_full_state_2"
    @test startswith(readline(joinpath(fixture.output, KC_DESIGN)), "# Generated by tools/gp_kept_fit_choice.jl from ")
end

@testset "KC5: the part-2 design holds only the chosen M3 and M4 fits (no M1, no M2) [PSE GP plan Sec. 11.13, amendment of 2026-12-31]" begin
    fixture = kc_fixture()
    kc_main(fixture)
    fits = TOML.parsefile(joinpath(fixture.output, KC_DESIGN))["fits"]
    @test sort!(collect(keys(fits))) == ["M3", "M4"]
    for model in KC_MODELS
        @test sort!(collect(keys(fits[model]))) == sort!(collect(KC_OUTPUTS))
        # Defaults: the nested fit's bound 2000 is above the from-scratch fit's 1000.
        @test all(o -> fits[model][o] == fixture.runs[(model, o, "nested")], KC_OUTPUTS)
    end
end

@testset "KC6: one evaluation config per candidate model's chosen Pu fit (M2 of part 1, M3, M4), in evaluate_M1_Pu.toml's form, physics inputs and seed from the fit's own config; each passes evaluate_settings [PSE GP plan question 16 (b); experiments/gp_evaluate.jl]" begin
    bounds = Dict(("M3", "Pu", "from_scratch") => 3000.0)
    fixture = kc_fixture(; bounds)
    kc_main(fixture)
    template = TOML.parsefile(KC_TEMPLATE)
    chosen = Dict(
        "M2" => TOML.parsefile(KC_PART_1)["fits"]["M2"]["Pu"], "M3" => fixture.runs[("M3", "Pu", "from_scratch")],
        "M4" => fixture.runs[("M4", "Pu", "nested")],
    )
    evaluate = shared_sandbox(KC_EVALUATE)
    names = filter(startswith("experiments/configs/gp/"), kc_files(fixture.output))
    @test names == ["experiments/configs/gp/evaluate_$(m)_Pu.toml" for m in ("M2", "M3", "M4")]
    for (model, run) in chosen
        path = joinpath(fixture.output, "experiments", "configs", "gp", "evaluate_$(model)_Pu.toml")
        config = TOML.parsefile(path)
        fit_config = TOML.parsefile(joinpath(fixture.root, basename(run), "config.toml"))
        @test config["inputs"]["fit_run"] == run
        for name in ("physics", "physics_runs_root", "state_source")
            @test config["inputs"][name] == fit_config["inputs"][name]
        end
        @test config["inputs"]["physics"] == "results/kc_physics_$model/batch.toml"
        @test sort!(collect(keys(config["inputs"]))) == ["fit_run", "physics", "physics_runs_root", "state_source"]
        @test config["seed"] == fit_config["seed"]
        @test config["evaluation"] == template["evaluation"]
        @test config["execution"] == template["execution"]
        @test sort!(collect(keys(config))) == sort!(collect(keys(template)))
        @test call_sandbox(evaluate, :evaluate_settings, config) isa NamedTuple
    end
end

@testset "KC7: the generated part-2 design goes through tools/gp_single_decisions_configs.jl: 100 member configs, each passing decisions_settings, with fits M3 and M4 only, and the manifest [PSE GP plan test list 13, K1-K4]" begin
    fixture = kc_fixture()
    kc_main(fixture)
    generated = joinpath(fixture.dir, "generated")
    generator = shared_sandbox(KC_GENERATOR)
    written = Base.invokelatest(sandbox_global(generator, :main), joinpath(fixture.output, KC_DESIGN), generated; repository = KC_ROOT)
    members = sort!(filter(f -> startswith(f, "decisions_kept_full_state_2_"), readdir(generated)))
    @test members == ["decisions_kept_full_state_2_$(lpad(k, 3, '0')).toml" for k in 1:100]
    @test length(written) == 101
    @test isfile(joinpath(generated, "cluster", "gp_single_decisions_kept_full_state_2.toml"))
    decisions = sandbox_global(generator, :DECISIONS)
    fits = TOML.parsefile(joinpath(fixture.output, KC_DESIGN))["fits"]
    for member in members
        config = TOML.parsefile(joinpath(generated, member))
        @test sort!(collect(keys(config["fits"]))) == ["M3", "M4"]
        @test config["fits"] == fits
        @test call_sandbox(decisions, :decisions_settings, config, KC_ROOT) isa NamedTuple
    end
end

@testset "KC8: nothing is written in the repository; the tool writes exactly the design, the record and the evaluation configs under its output directory [tests rule]" begin
    before = kc_git_status()
    fixture = kc_fixture()
    written = kc_main(fixture)
    @test kc_git_status() == before
    expected = sort!(
        [
            KC_DESIGN, KC_RECORD, "experiments/configs/gp/evaluate_M2_Pu.toml", "experiments/configs/gp/evaluate_M3_Pu.toml",
            "experiments/configs/gp/evaluate_M4_Pu.toml",
        ],
    )
    @test kc_files(fixture.output) == expected
    @test sort!(relpath.(written, fixture.output)) == expected
end

@testset "KC9: a candidate marked missing with a reason: the other is chosen and the record gives the reason [PSE GP plan question 16 (d): the from-scratch fit when the nested one is not back]" begin
    fixture = kc_fixture(;
        change_choice = c -> (c["candidates"]["M4"]["Pu"]["nested"] = Dict("config" => "experiments/configs/gp/fit_M4_from_M2_Pu.toml", "missing" => "timed out")),
    )
    kc_main(fixture)
    record = TOML.parsefile(joinpath(fixture.output, KC_RECORD))["M4"]["Pu"]
    @test TOML.parsefile(joinpath(fixture.output, KC_DESIGN))["fits"]["M4"]["Pu"] == fixture.runs[("M4", "Pu", "from_scratch")]
    @test record["chosen"] == "from_scratch"
    @test record["reason"] == "the nested candidate is missing: timed out"
    @test record["nested"] == Dict("config" => "experiments/configs/gp/fit_M4_from_M2_Pu.toml", "missing" => "timed out")
    # The from-scratch candidate missing (M4 Pu's rerun not back): the nested fit is chosen,
    # also for the evaluation config.
    fixture = kc_fixture(;
        change_choice = c -> (c["candidates"]["M4"]["Pu"]["from_scratch"] = Dict("config" => "experiments/configs/gp/fit_M4_Pu_threads3.toml", "missing" => "not back")),
    )
    kc_main(fixture)
    record = TOML.parsefile(joinpath(fixture.output, KC_RECORD))["M4"]["Pu"]
    nested = fixture.runs[("M4", "Pu", "nested")]
    @test TOML.parsefile(joinpath(fixture.output, KC_DESIGN))["fits"]["M4"]["Pu"] == nested
    @test TOML.parsefile(joinpath(fixture.output, "experiments", "configs", "gp", "evaluate_M4_Pu.toml"))["inputs"]["fit_run"] == nested
    @test record["chosen"] == "nested"
    @test record["reason"] == "the from-scratch candidate is missing: not back"
    @test record["from_scratch"] == Dict("config" => "experiments/configs/gp/fit_M4_Pu_threads3.toml", "missing" => "not back")
end

@testset "KC13: a pair may differ in [execution] and [initial] (unused by a nested start) and is then accepted [PSE GP plan test list 20, the rule]" begin
    fixture = kc_fixture(;
        change = (k, c, r) -> k == ("M3", "beta", "nested") && (c["initial"]["noise_variance"] = 0.5; c["execution"]["julia_threads"] = 2),
    )
    kc_main(fixture)
    @test TOML.parsefile(joinpath(fixture.output, KC_DESIGN))["fits"]["M3"]["beta"] == fixture.runs[("M3", "beta", "nested")]
end

@testset "KC14: choice_settings refuses a malformed choice file, naming the entry [PSE GP plan test list 20]" begin
    base = TOML.parsefile(KC_CHOICE)
    edit = function (f::Function)
        choice = deepcopy(base)
        f(choice)
        return choice
    end
    cases = [
        "run and missing together" => (edit(c -> (c["candidates"]["M3"]["Pu"]["from_scratch"]["missing"] = "x")), ["candidates.M3.Pu.from_scratch", "run and missing"]),
        "unknown candidate entry" => (edit(c -> (c["candidates"]["M4"]["Re"]["nested"]["missng"] = "x")), ["candidates.M4.Re.nested", "missng"]),
        "candidate without config" => (edit(c -> delete!(c["candidates"]["M4"]["Re"]["nested"], "config")), ["candidates.M4.Re.nested", "config"]),
        "an output table missing" => (edit(c -> delete!(c["candidates"]["M4"], "beta")), ["candidates.M4", "Pu, Re, beta"]),
        "a model other than M3, M4" => (edit(c -> (c["candidates"]["M2"] = c["candidates"]["M3"])), ["candidates", "M3, M4"]),
        "evaluate_part_1 naming M3" => (edit(c -> (c["evaluate_part_1"] = ["M3"])), ["evaluate_part_1", "M3"]),
        "set not a plain name" => (edit(c -> (c["set"] = "../x")), ["set", "../x"]),
        "unknown top-level entry" => (edit(c -> (c["extra"] = 1)), ["unknown entries", "extra"]),
        "missing top-level entry" => (edit(c -> delete!(c, "record")), ["lacks", "record"]),
    ]
    @testset "$label" for (label, (choice, fragments)) in cases
        caught = try
            kc_call(:choice_settings, choice)
            nothing
        catch e
            e
        end
        @test caught isa ArgumentError
        message = caught isa ArgumentError ? caught.msg : ""
        for fragment in fragments
            @test occursin(fragment, message)
        end
    end
end

@testset "KC10: fixed_only writes only the part-1 models' evaluation configs and reads no candidate; a rerun over identical outputs succeeds and changes no byte [PSE GP plan test list 20]" begin
    fixture = kc_fixture()
    # fixed_only reads no candidate: removing every candidate run does not matter.
    for (_, run) in fixture.runs
        rm(joinpath(fixture.root, basename(run)); recursive = true)
    end
    kc_main(fixture; fixed_only = true)
    @test kc_files(fixture.output) == ["experiments/configs/gp/evaluate_M2_Pu.toml"]
    fixture = kc_fixture()
    kc_main(fixture)
    bytes = Dict(f => read(joinpath(fixture.output, f)) for f in kc_files(fixture.output))
    kc_main(fixture)
    @test Dict(f => read(joinpath(fixture.output, f)) for f in kc_files(fixture.output)) == bytes
end

@testset "KC11: the committed choice file passes choice_settings and names, per model and output, the from-scratch config (M4 Pu: the 3-thread rerun) and the nested config; the M3 from-scratch runs are part 1's; the committed evaluate_M2_Pu.toml names part 1's M2 Pu fit in evaluate_M1_Pu.toml's form [PSE GP plan test list 20; Secs. 11.17, 11.18]" begin
    choice = TOML.parsefile(KC_CHOICE)
    settings = kc_call(:choice_settings, choice)
    @test settings isa NamedTuple
    part_1 = TOML.parsefile(KC_PART_1)
    @test joinpath(KC_ROOT, choice["part_1"]) == KC_PART_1
    @test choice["design"] == KC_DESIGN
    @test choice["record"] == KC_RECORD
    @test joinpath(KC_ROOT, choice["evaluation_template"]) == KC_TEMPLATE
    @test choice["evaluate_part_1"] == ["M2"]
    for model in KC_MODELS, output in KC_OUTPUTS
        entry = choice["candidates"][model][output]
        @test joinpath(KC_ROOT, entry["from_scratch"]["config"]) == kc_scratch_config(model, output)
        @test joinpath(KC_ROOT, entry["nested"]["config"]) == kc_nested_config(model, output)
        @test isfile(kc_scratch_config(model, output)) && isfile(kc_nested_config(model, output))
        @test !haskey(entry["nested"], "run")
    end
    @test all(o -> choice["candidates"]["M3"][o]["from_scratch"]["run"] == part_1["fits"]["M3"][o], KC_OUTPUTS)
    # M4 Pu's from-scratch fit is the 3-thread rerun, not yet run: found by scan.
    @test !haskey(choice["candidates"]["M4"]["Pu"]["from_scratch"], "run")
    evaluation = TOML.parsefile(joinpath(KC_GP, "evaluate_M2_Pu.toml"))
    template = TOML.parsefile(KC_TEMPLATE)
    @test evaluation["inputs"]["fit_run"] == part_1["fits"]["M2"]["Pu"]
    @test evaluation["evaluation"] == template["evaluation"]
    @test evaluation["execution"] == template["execution"]
    m2 = TOML.parsefile(joinpath(KC_GP, "fit_M2_Pu.toml"))
    # The run's config.toml is the committed fit_M2_Pu.toml (array 789672), so its physics
    # inputs are that file's.
    for name in ("physics", "physics_runs_root", "state_source")
        @test evaluation["inputs"][name] == m2["inputs"][name]
    end
    @test evaluation["seed"] == m2["seed"]
    # Regenerated byte for byte (as SD14 (a)) from the committed choice file, on a results root
    # whose M2 Pu run has the committed fit_M2_Pu.toml as config.toml.
    root = joinpath(mktempdir(), "results")
    run = joinpath(root, basename(part_1["fits"]["M2"]["Pu"]))
    mkpath(run)
    cp(joinpath(KC_GP, "fit_M2_Pu.toml"), joinpath(run, "config.toml"))
    kc_toml(joinpath(run, "fit.toml"), kc_record("M2", "Pu", 900.0))
    output = joinpath(mktempdir(), "out")
    kc_call(:main, KC_CHOICE; root, repository = KC_ROOT, output, fixed_only = true)
    @test read(joinpath(output, "experiments", "configs", "gp", "evaluate_M2_Pu.toml")) == read(joinpath(KC_GP, "evaluate_M2_Pu.toml"))
end
