# Tests SG4-SG10 of the steady-state gain check across controller max_dt (item 5 follow-up;
# docs/plans/mpc-official-runs.md, Sec. 3.5, amendment of 2026-12-26):
# experiments/controller_step_report.jl on synthetic run directories and tracked inputs
# (test/controller_step_report_helpers.jl), under mktempdir(). The fixture's values are
# dyadic, so every gain, resolution, time and median below is exact in floating point and
# is written here as its closed form. Nothing reads results/ and nothing in the
# repository changes.
#
# Interfaces these tests fix, where the plan names none:
# - `main(config_path; root, repository, start_time)`, with the outputs of CSR_HEADERS
#   below, inputs.toml and summary.toml;
# - summary.toml: `label`, `cycle_time_label`, `coarsest_qualifying_max_dt_s` (a step in s
#   or "none"), `qualifying_max_dt_s`, `consistent` (absent when no step qualifies),
#   `inconsistent_max_dt_s`, `not_evaluated_finer_max_dt_s`, `consistency_note`, and one `[[steps]]`
#   table per step with `max_dt_s` and `qualifies`.
using CO2CaptureAdsorptionModels
using Dates: DateTime
using Test
using SHA: sha256
using TOML

@isdefined(shared_sandbox) || include("sandbox.jl")
@isdefined(csr_spec) || include("controller_step_report_helpers.jl")

if !@isdefined(CSR_HEADERS)
    const CSR_HEADERS = Dict(
        "runs.csv" => [
            "role", "label", "run", "batch", "commit", "ncells", "max_dt_s", "first_dt_s", "slot", "lever", "sign",
            "t_ads_factor", "P_I_factor", "converged", "frozen", "fallback", "m1_ok", "purity", "recovery", "E_T_J_per_kg",
            "productivity_mol_m3_s",
        ],
        "gains.csv" => [
            "model", "ncells", "max_dt_s", "first_dt_s", "lever", "quantity", "unit", "gain_unit", "amplitude", "amplitude_unit",
            "run_minus", "run_centre", "run_plus", "commit_minus", "commit_centre", "commit_plus", "value_minus",
            "value_centre", "value_plus", "central", "forward", "backward", "resolution", "resolved", "status", "basis",
        ],
        "comparison.csv" => [
            "max_dt_s", "lever", "quantity", "unit", "gain_unit", "n30_evaluated", "n30_central", "n30_resolution", "n30_resolved",
            "plant_evaluated", "plant_central", "plant_resolution", "plant_resolved", "sign_comparison", "finding_status", "in_summary_rule",
        ],
        "timing.csv" => [
            "label", "run", "max_dt_s", "slot", "confirm_cycles", "run_s", "load_build_s", "compile_s", "newton_s", "newton_ministeps",
            "cycle_scheduled_median_s", "cycle_newton_steps_median_s", "cycle_ministeps_median", "peak_memory_bytes", "cycle_note",
        ],
        "timing_steps.csv" => [
            "max_dt_s", "runs", "concurrency", "run_s_median", "load_build_s_median", "compile_s_median", "newton_s_median",
            "newton_ministeps_median", "cycle_scheduled_median_s", "cycle_newton_steps_median_s", "cycle_ministeps_median",
            "peak_memory_bytes_median", "cycle_note",
        ],
        "identity.csv" => ["kind", "item", "run", "item5_run", "status", "differing"],
    )
end

"""
    csr_run(edit!::Function) -> NamedTuple{(:directory, :root, :spec)}

Build the default fixture in a new temporary directory, apply `edit!` to its spec, write
it and run the report. Returns the report's run directory, the results root and the spec.
"""
function csr_run(edit!::Function)
    directory = mktempdir()
    spec = csr_spec()
    edit!(spec)
    paths = csr_write!(spec, directory)
    return (; directory = csr_main(paths), root = paths.root, spec)
end

"""
    csr_refused(edit!::Function; after!::Function = (paths::NamedTuple) -> nothing) -> NamedTuple{(:message, :reports)}

Build the default fixture with `edit!` applied, write it, apply `after!` to the written
paths, and run the report, expecting a refusal. Returns the `ArgumentError` message (""
if none) and the report run directories made.
"""
function csr_refused(edit!::Function; after!::Function = (paths::NamedTuple) -> nothing)
    directory = mktempdir()
    spec = csr_spec()
    edit!(spec)
    paths = csr_write!(spec, directory)
    after!(paths)
    return (; message = csr_refusal(paths), reports = csr_report_runs(paths.root))
end

"""
    csr_number(row::AbstractDict, column::AbstractString) -> Float64

The number in `column` of a CSV row.
"""
csr_number(row::AbstractDict, column::AbstractString) = parse(Float64, row[column])

"""
    csr_status(directory::AbstractString, max_dt::Real, lever::AbstractString, quantity::AbstractString) -> Dict{String, String}

The comparison.csv row of the report run `directory` at `max_dt` (s), `lever` and `quantity`.
"""
csr_status(directory::AbstractString, max_dt::Real, lever::AbstractString, quantity::AbstractString) =
    only(csr_rows(csr_table(directory, "comparison.csv"), "max_dt_s" => string(max_dt), "lever" => lever, "quantity" => quantity))

@testset "SG4: gains per step and of the plant: each step's centre and ± runs in their slots, the lever's amplitude, the plant triple from item 5's batches [plan Sec. 3.5 (C); amendment 2026-12-19 (resolution); amendment 2026-12-26]" begin
    (; directory, spec) = csr_run(spec -> nothing)
    config, p = spec["config"], spec["point"]
    lines = readlines(joinpath(directory, "gains.csv"))
    @test split(first(lines), ',') == CSR_HEADERS["gains.csv"]
    rows = csr_table(directory, "gains.csv")
    @test length(rows) == 40
    models = [[("n30", key, dt, config["steps"][key], p.first_dt) for (key, dt) in CSR_STEPS]; ("plant", "plant", 0.125, config["plant"], 0.00625)]
    for (model, values, dt, labels, first_dt) in models, lever in CSR_LEVERS, (q, name) in enumerate(CSR_QUANTITIES)
        row = only(csr_rows(rows, "model" => model, "max_dt_s" => string(dt), "lever" => lever, "quantity" => name))
        g = csr_gain(spec["values"][values], lever, q, p.h[lever])
        @test csr_number(row, "central") === g.central
        @test csr_number(row, "forward") === g.forward
        @test csr_number(row, "backward") === g.backward
        @test csr_number(row, "resolution") === g.resolution
        @test row["resolved"] == string(g.resolved)
        @test csr_number(row, "amplitude") === p.h[lever]
        @test csr_number(row, "first_dt_s") === first_dt
        @test row["status"] == "evaluated"
        @test row["run_centre"] == spec["runs"][labels["centre"]]["id"]
        @test row["run_plus"] == spec["runs"][labels["$(lever)_plus"]]["id"]
        @test row["run_minus"] == spec["runs"][labels["$(lever)_minus"]]["id"]
    end
    # The plant's ± runs are item 5's (batch item5), its centre the plant batch's.
    plant_row = first(csr_rows(rows, "model" => "plant"))
    @test plant_row["commit_centre"] == CSR_COMMITS["plant"]
    @test plant_row["commit_plus"] == CSR_COMMITS["item5"]
    @test all(r -> r["commit_centre"] == CSR_COMMITS["step"], csr_rows(rows, "model" => "n30"))
end

@testset "SG5: comparison with the plant per step (both status columns) and the summary rule on two constructed sets [plan Sec. 3.5 Criteria (i); amendments 2026-12-19 and 2026-12-26]" begin
    h_t, h_P = 2.0, 2048.0
    # Set 1: at 1 s a resolved opposite sign of dRe/dt_ads; at 1/2 s that gain within its
    # resolution; at 1/4 s every Pu and Re gain the same sign (and a resolved opposite sign
    # of dE_T/dt_ads, outside the rule); at 1/8 s one P_I run failing M1.
    first_set = (spec::AbstractDict) -> begin
        v = spec["values"]
        csr_slope!(v["dt1"], "t_ads", 2, -2.0^-5, h_t)
        csr_set!(v["dt2"], "e", "t_ads", 2, 2 * 2.0^-5 * h_t)
        csr_slope!(v["dt4"], "t_ads", 3, -2.0^10, h_t)
        csr_slope!(v["dt4"], "t_ads", 4, -2.0^-7, h_t)
        spec["runs"][spec["config"]["steps"]["dt8"]["P_I_plus"]]["converged"] = "false"
    end
    (; directory) = csr_run(first_set)
    expected = (
        (1.0, "t_ads", "Re", "contradiction", "resolved sign difference"),
        (0.5, "t_ads", "Re", "sign unresolved", "sign unresolved"),
        (0.25, "t_ads", "E_T", "contradiction", "resolved sign difference"),
        (0.25, "t_ads", "productivity", "contradiction", "resolved sign difference"),
        (0.125, "P_I", "Pu", "not evaluated", "not evaluated"),
        (0.125, "P_I", "Re", "not evaluated", "not evaluated"),
        (0.125, "t_ads", "Pu", "no contradiction", "same sign"),
    )
    for (dt, lever, quantity, comparison, finding) in expected
        row = csr_status(directory, dt, lever, quantity)
        @test row["sign_comparison"] == comparison
        @test row["finding_status"] == finding
    end
    for lever in CSR_LEVERS, quantity in ("Pu", "Re")
        @test csr_status(directory, 0.25, lever, quantity)["finding_status"] == "same sign"
    end
    @test csr_status(directory, 0.25, "t_ads", "E_T")["in_summary_rule"] == "false"
    @test csr_status(directory, 0.25, "t_ads", "productivity")["in_summary_rule"] == "false"
    @test csr_status(directory, 0.25, "t_ads", "Re")["in_summary_rule"] == "true"
    @test length(csr_table(directory, "comparison.csv")) == 32
    summary = TOML.parsefile(joinpath(directory, "summary.toml"))
    @test summary["coarsest_qualifying_max_dt_s"] === 0.25
    @test summary["qualifying_max_dt_s"] == [0.25]
    @test summary["consistent"] === true
    @test !occursin("not consistent", summary["consistency_note"])
    # 1/8 s fails only through "not evaluated" gains: named, not counted (recorded reading).
    @test summary["inconsistent_max_dt_s"] == Float64[]
    @test summary["not_evaluated_finer_max_dt_s"] == [0.125]
    @test occursin("not evaluated at the finer step(s) 0.125 s", summary["consistency_note"])
    @test [s["qualifies"] for s in summary["steps"]] == [false, false, true, false]
    @test [s["max_dt_s"] for s in summary["steps"]] == [1.0, 0.5, 0.25, 0.125]

    # Set 2: 1 s as set 1, 1/2 s all the same sign, 1/4 s one resolved sign difference
    # (dPu/dP_I), 1/8 s all the same sign.
    second_set = (spec::AbstractDict) -> begin
        v = spec["values"]
        csr_slope!(v["dt1"], "t_ads", 2, -2.0^-5, h_t)
        csr_slope!(v["dt4"], "P_I", 1, 2.0^-16, h_P)
    end
    (; directory) = csr_run(second_set)
    @test csr_status(directory, 0.25, "P_I", "Pu")["finding_status"] == "resolved sign difference"
    summary = TOML.parsefile(joinpath(directory, "summary.toml"))
    @test summary["coarsest_qualifying_max_dt_s"] === 0.5
    @test summary["qualifying_max_dt_s"] == [0.5, 0.125]
    @test summary["consistent"] === false
    @test occursin("not consistent across finer steps", summary["consistency_note"])
    @test occursin("0.25 s", summary["consistency_note"])

    # Set 3: 1 s as set 1, 1/2 s and 1/8 s all the same sign, and at 1/4 s a resolved sign
    # difference of dRe/dt_ads beside one P_I run failing M1: the sign difference counts.
    third_set = (spec::AbstractDict) -> begin
        v = spec["values"]
        csr_slope!(v["dt1"], "t_ads", 2, -2.0^-5, h_t)
        csr_slope!(v["dt4"], "t_ads", 2, -2.0^-5, h_t)
        spec["runs"][spec["config"]["steps"]["dt4"]["P_I_plus"]]["converged"] = "false"
    end
    (; directory) = csr_run(third_set)
    @test csr_status(directory, 0.25, "t_ads", "Re")["finding_status"] == "resolved sign difference"
    @test csr_status(directory, 0.25, "P_I", "Re")["finding_status"] == "not evaluated"
    summary = TOML.parsefile(joinpath(directory, "summary.toml"))
    @test summary["coarsest_qualifying_max_dt_s"] === 0.5
    @test summary["consistent"] === false
    @test summary["inconsistent_max_dt_s"] == [0.25]
    @test summary["not_evaluated_finer_max_dt_s"] == Float64[]
    @test occursin("not consistent across finer steps: 0.25 s", summary["consistency_note"])

    # No step qualifies: "none".
    (; directory) = csr_run(spec -> foreach(k -> csr_slope!(spec["values"][k], "t_ads", 1, -2.0^-6, h_t), ("dt1", "dt2", "dt4", "dt8")))
    summary = TOML.parsefile(joinpath(directory, "summary.toml"))
    @test summary["coarsest_qualifying_max_dt_s"] == "none"
    @test isempty(summary["qualifying_max_dt_s"])
    @test !haskey(summary, "consistent")
    @test summary["consistency_note"] == "no step qualifies"
end

@testset "SG6: wall times per run and per step from timing.csv, load_timing.toml and the provenance, with the lower-bound label [user decision (2) 2026-12-26; newton_route docstring (row meaning)]" begin
    (; directory, spec) = csr_run(spec -> nothing)
    config = spec["config"]
    rows = csr_table(directory, "timing.csv")
    @test split(first(readlines(joinpath(directory, "timing.csv"))), ',') == CSR_HEADERS["timing.csv"]
    @test length(rows) == 20
    for (key, dt) in CSR_STEPS, slot in CSR_SLOTS
        label = config["steps"][key][slot]
        run = spec["runs"][label]
        t = csr_timing(run["timing"])
        j = run["timing"]
        row = only(csr_rows(rows, "label" => label))
        @test row["run"] == run["id"]
        @test csr_number(row, "max_dt_s") === dt
        @test csr_number(row, "run_s") === 64.0 + j
        @test csr_number(row, "load_build_s") === 10.5
        @test csr_number(row, "compile_s") === 16.125
        @test csr_number(row, "newton_s") === 16.0 + j
        @test csr_number(row, "newton_ministeps") == 100 * j
        @test csr_number(row, "cycle_scheduled_median_s") === j / 16
        @test csr_number(row, "cycle_newton_steps_median_s") === 0.5 + j / 64
        @test csr_number(row, "cycle_ministeps_median") == 41 * j
        @test csr_number(row, "peak_memory_bytes") == 2^30 + j
        @test row["confirm_cycles"] == string(CSR_CONFIRM_CYCLES)
        @test row["cycle_note"] == CSR_TIMING_LABEL
        @test t.run_s === 64.0 + j
    end
    steps = csr_table(directory, "timing_steps.csv")
    @test split(first(readlines(joinpath(directory, "timing_steps.csv"))), ',') == CSR_HEADERS["timing_steps.csv"]
    @test length(steps) == 4
    for (i, (_, dt)) in enumerate(CSR_STEPS)
        row = only(csr_rows(steps, "max_dt_s" => string(dt)))
        # Runs j = 5(i - 1) + 1 to 5(i - 1) + 4 and the outlier 5(i - 1) + 21: the median is
        # that of j = 5(i - 1) + 3, the mean that of 5(i - 1) + 6.
        m = 5 * (i - 1) + 3
        @test row["runs"] == "5"
        @test row["concurrency"] == "1"
        @test csr_number(row, "run_s_median") === 64.0 + m
        @test csr_number(row, "newton_s_median") === 16.0 + m
        @test csr_number(row, "cycle_scheduled_median_s") === m / 16
        @test csr_number(row, "cycle_newton_steps_median_s") === 0.5 + m / 64
        @test csr_number(row, "cycle_ministeps_median") == 41 * m
        @test csr_number(row, "peak_memory_bytes_median") == 2^30 + m
        @test row["cycle_note"] == CSR_TIMING_LABEL
    end
    summary = TOML.parsefile(joinpath(directory, "summary.toml"))
    @test summary["cycle_time_label"] == CSR_TIMING_LABEL
    @test summary["steps"][2]["cycle_scheduled_median_s"] === 8 / 16
    @test summary["steps"][2]["newton_s_median"] === 24.0
end

@testset "SG7: each run's config.toml checked bitwise against the expected model, refused before the run directory naming the run and the first differing key [plan Sec. 3.5 CM1 content; amendment 2026-12-26]" begin
    spec0 = csr_spec()
    p = spec0["point"]
    steps = spec0["config"]["steps"]
    run_config = (spec::AbstractDict, label::AbstractString) -> spec["runs"][label]["config"]
    cases = (
        # A 1/2 s run with item 5's scaled first_dt.
        (steps["dt2"]["centre"], "numerics.first_dt", spec -> run_config(spec, steps["dt2"]["centre"])["numerics"]["first_dt"] = 0.025),
        # A ± run at the second excitation amplitude.
        (steps["dt4"]["t_ads_plus"], "departures.operating.t_ads", spec -> run_config(spec, steps["dt4"]["t_ads_plus"])["departures"]["operating"]["t_ads"] = (p.t_nom + 6.0) / p.row.t_ads),
        # A run filed under the wrong step: the 1/4 s and 1/8 s centres swapped in the config.
        (
            steps["dt8"]["centre"], "numerics.max_dt", spec -> begin
                s = spec["config"]["steps"]
                s["dt4"]["centre"], s["dt8"]["centre"] = s["dt8"]["centre"], s["dt4"]["centre"]
            end,
        ),
        # The plant's centre at N = 30.
        (spec0["config"]["plant"]["centre"], "numerics.ncells", spec -> run_config(spec, spec["config"]["plant"]["centre"])["numerics"]["ncells"] = 30),
    )
    for (label, key, edit!) in cases
        (; message, reports) = csr_refused(edit!)
        @test occursin(key, message)
        @test occursin(spec0["runs"][label]["id"], message)
        @test isempty(reports)
    end
end

@testset "SG7 (b): every committed experiments/configs/controller_step config is the report's expected model on the repository's tracked inputs [plan Sec. 3.5, amendment 2026-12-26; tools/controller_step_design.toml]" begin
    # The tool and the report reach the point by separate routes (tools/iso_purity_configs.jl's
    # design_point, item 5's nominal_point); this ties the committed configs to the report.
    report = shared_sandbox(CSR_SCRIPT)
    item5 = sandbox_global(report, :ITEM5)
    call = (m::Module, name::Symbol, args::Any...) -> Base.invokelatest(sandbox_global(m, name), args...)
    repository = pkgdir(CO2CaptureAdsorptionModels)
    read_toml = (path::AbstractString) -> TOML.parsefile(joinpath(repository, path))
    inputs = TOML.parsefile(CSR_SMOKE)["inputs"]
    step_design = read_toml(inputs["step_design"])
    @test step_design["controller_design"] == inputs["controller_design"]
    @test step_design["iso_purity_design"] == inputs["iso_purity_design"]
    numerics = read_toml(inputs["controller_design"])["controller"]["numerics"]
    retune = read_toml(inputs["retune_config"])
    point = call(
        item5, :nominal_point, read_toml(inputs["design"]), read_toml(inputs["nominal_point"]), retune, read_toml(inputs["iso_purity_design"]),
    )
    committed = joinpath(repository, step_design["config_dir"])
    names = String[]
    for max_dt in step_design["steps"], slot in CSR_SLOTS
        name = "step_n$(numerics["ncells"])_dt$(round(Int, 1 / max_dt))_$slot.toml"
        push!(names, name)
        expected = call(report, :step_model, retune, numerics["ncells"], max_dt, numerics["first_dt"], call(report, :slot_departures, point, slot))
        @test call(item5, :first_difference, TOML.parsefile(joinpath(committed, name)), expected, "") === nothing
    end
    @test sort(names) == sort(filter(!=("batch.toml"), readdir(committed)))
end

@testset "SG8: batch and provenance refusals before the run directory [experiments rule; report_inputs.jl]" begin
    spec0 = csr_spec()
    centre = spec0["config"]["steps"]["dt1"]["centre"]
    wrong_batch = (paths::NamedTuple) -> begin
        config = TOML.parsefile(paths.config)
        config["batches"]["step"] = config["batches"]["item5"]
        ri_write_toml(paths.config, config)
    end
    cases = (
        ("dirty", spec -> spec["runs"][centre]["provenance"]["dirty"] = true, (paths::NamedTuple) -> nothing),
        ("on_origin_main", spec -> spec["runs"][spec["config"]["steps"]["dt4"]["P_I_minus"]]["provenance"]["on_origin_main"] = false, (paths::NamedTuple) -> nothing),
        ("end_time", spec -> spec["runs"][spec["config"]["steps"]["dt8"]["t_ads_plus"]]["drop"] = ["end_time"], (paths::NamedTuple) -> nothing),
        ("exitcode", spec -> spec["runs"][spec["config"]["steps"]["dt2"]["P_I_plus"]]["member"]["exitcode"] = 1, (paths::NamedTuple) -> nothing),
        ("experiments/configs/controller_step/batch.toml", spec -> nothing, wrong_batch),
    )
    for (word, edit!, after!) in cases
        (; message, reports) = csr_refused(edit!; after!)
        @test occursin(word, message)
        @test isempty(reports)
    end
end

@testset "SG9: the 1 s rerun against item 5's runs and kept gains: identical, or differs naming the column, never refused [plan Sec. 3.5, amendment 2026-12-26 (the reuse argument, point 4)]" begin
    (; directory) = csr_run(spec -> nothing)
    rows = csr_table(directory, "identity.csv")
    @test split(first(readlines(joinpath(directory, "identity.csv"))), ',') == CSR_HEADERS["identity.csv"]
    @test length(rows) == 5 + 5 + 16
    @test all(r -> r["status"] == "identical" && isempty(r["differing"]), rows)
    @test Set(r["kind"] for r in rows) == Set(["steady", "config", "gain"])

    # Item 5's centre purity one ulp above the rerun's.
    (; directory) = csr_run(spec -> spec["values"]["item5_centre"]["c"] = (nextfloat(spec["values"]["item5_centre"]["c"][1]), spec["values"]["item5_centre"]["c"][2:4]...))
    rows = csr_table(directory, "identity.csv")
    centre = only(csr_rows(rows, "kind" => "steady", "item" => "centre"))
    @test centre["status"] == "differs"
    @test centre["differing"] == "purity"
    # The ± runs' steady rows and every config are unchanged.
    @test all(r -> r["status"] == "identical", filter(r -> r["kind"] == "config" || (r["kind"] == "steady" && r["item"] != "centre"), rows))
    gain = only(csr_rows(rows, "kind" => "gain", "item" => "n30 t_ads Pu"))
    @test gain["status"] == "differs"
    @test occursin("value_centre", gain["differing"])
    @test only(csr_rows(rows, "kind" => "gain", "item" => "plant t_ads Pu"))["status"] == "identical"
    for name in keys(CSR_HEADERS)
        @test isfile(joinpath(directory, name))
    end
    @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
end

@testset "SG10 (smoke): every output with its header, inputs.toml with every file read and its SHA-256, nothing written outside the run directory, a second run into the same directory refused [experiments rule]" begin
    directory = mktempdir()
    spec = csr_spec()
    spec["config"]["inputs"]["results_root"] = joinpath(directory, "results")
    paths = csr_write!(spec, directory)
    before_root, before_repository = directory_contents(paths.root), directory_contents(paths.repository)
    output = mktempdir()
    start_time = DateTime(2026, 1, 1, 12, 0, 0)
    run_directory = csr_main(paths; output_root = output, start_time)
    @test dirname(run_directory) == output
    @test readdir(output) == [basename(run_directory)]
    @test directory_contents(paths.root) == before_root
    @test directory_contents(paths.repository) == before_repository
    for (name, header) in CSR_HEADERS
        @test split(first(readlines(joinpath(run_directory, name))), ',') == header
    end
    for name in ("inputs.toml", "summary.toml", "config.toml", "provenance.toml")
        @test isfile(joinpath(run_directory, name))
    end
    @test Set(readdir(run_directory)) == Set([collect(keys(CSR_HEADERS)); "inputs.toml"; "summary.toml"; "config.toml"; "provenance.toml"])
    @test haskey(TOML.parsefile(joinpath(run_directory, "provenance.toml")), "end_time")
    summary = TOML.parsefile(joinpath(run_directory, "summary.toml"))
    @test summary["label"] == "reported; no criterion"
    @test occursin("W21c", summary["cost_note"])

    inputs = TOML.parsefile(joinpath(run_directory, "inputs.toml"))
    tracked = ("step_design", "controller_design", "iso_purity_design", "design", "nominal_point", "retune_config")
    @test [f["path"] for f in inputs["files"]] == [[spec["config"]["inputs"][k] for k in tracked]; "experiments/configs/controller_step/batch.toml"]
    @test all(f -> f["sha256"] == bytes2hex(open(sha256, joinpath(paths.repository, f["path"]))), inputs["files"])
    @test inputs["results_root"] == joinpath(directory, "results")
    @test inputs["first_dt_s"] === 0.05
    @test inputs["max_dt_s"] == [1.0, 0.5, 0.25, 0.125]
    @test inputs["amplitude_t_ads_s"] === 2.0
    @test inputs["amplitude_P_I_Pa"] === 2048.0
    @test inputs["batches"] == spec["config"]["batches"]
    # Every run-directory file read, with its run and SHA-256 (the kept report's decoy.csv is not read).
    step_ids = [run["id"] for run in values(spec["runs"]) if run["timing"] > 0]
    css_ids = [run["id"] for run in values(spec["runs"])]
    kept = spec["config"]["identity"]["kept_report"]
    expected_files = vcat(
        [joinpath(id, "batch.toml") for id in values(spec["config"]["batches"])],
        [joinpath(id, f) for id in css_ids for f in ("provenance.toml", "config.toml", "css.csv", "performance.csv")],
        [joinpath(id, f) for id in step_ids for f in ("timing.csv", "load_timing.toml")],
        [joinpath(kept, f) for f in ("provenance.toml", "gains.csv")],
    )
    run_files = inputs["run_files"]
    @test length(run_files) == 4 + 30 * 4 + 20 * 2 + 2
    @test sort([f["path"] for f in run_files]) == sort(expected_files)
    @test all(f -> f["run"] == first(splitpath(f["path"])), run_files)
    @test all(f -> f["sha256"] == bytes2hex(open(sha256, joinpath(paths.root, f["path"]))), run_files)

    runs = csr_table(run_directory, "runs.csv")
    @test length(runs) == 20 + 5 + 5
    @test Set(r["role"] for r in runs) == Set(["step", "plant", "identity"])
    @test only(csr_rows(runs, "label" => spec["config"]["plant"]["centre"]))["commit"] == CSR_COMMITS["plant"]

    # A second run into the same directory (the same injected start time) is refused, and
    # the first run is unchanged.
    first_contents = directory_contents(run_directory)
    @test_throws ArgumentError csr_main(paths; output_root = output, start_time)
    @test directory_contents(run_directory) == first_contents
    @test readdir(output) == [basename(run_directory)]
end
