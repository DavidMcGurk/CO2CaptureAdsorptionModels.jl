# Fixtures of the one-cycle gain tests (test/onecycle_gains.jl, OG3-OG19): the smoke source
# (an N = 10 Newton-start run of experiments/mpc_training.jl, found through a launcher-schema
# batch.toml), a throwaway git repository holding a deviations-style record and
# nominal-point files, a fabricated layout report's pairs.csv, the smoke run of
# experiments/onecycle_gains.jl on them, and the five plant cycles run directly in the test
# from the source's saved state, all under directories made with mktempdir(). Nothing reads
# results/ and nothing is written into the repository.
# Holds no test sets.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(smoke_session_config) || include("haghpanah2013/smoke_helpers.jl")
@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(ri_write_toml) || include("report_inputs_helpers.jl")
@isdefined(test_repository) || include("runs_helpers.jl")

if !@isdefined(OG_RUNS)
    const OG_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "onecycle_gains.jl")
    const OG_CONFIGS = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs")
    const OG_SMOKE = joinpath(OG_CONFIGS, "onecycle_gains_smoke.toml")
    const OG_KEPT = joinpath(OG_CONFIGS, "onecycle_gains", "onecycle_gains_nominal.toml")
    const OG_TRAINING_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "mpc_training.jl")
    const OG_TRAINING_SMOKE = joinpath(OG_CONFIGS, "mpc_training_smoke.toml")
    const OG_CSS_SMOKE = joinpath(OG_CONFIGS, "css_cycle_smoke.toml")
    # The launch training config whose run is the kept source (plan Sec. 2.1): its timing,
    # recording, bounds, amplitudes and departures give OG4's τ set without simulating.
    const OG_LAUNCH_R1 = joinpath(OG_CONFIGS, "mpc_training", "launch", "mpc_train_launch_training_r1.toml")
    const OG_PHASE_B = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "closed_loop_design_phase_b.toml")
    const OG_W21C = joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "closed_loop_design_w21c.toml")
    # The five decisions of plan Sec. 2.2, by the labels the outputs use.
    const OG_DECISIONS = ("nominal", "t_ads_minus", "t_ads_plus", "P_I_minus", "P_I_plus")
    const OG_LEVERS = ("t_ads", "P_I")
    const OG_GAIN_OUTPUTS = ("Pu", "Re", "beta")
    # Every file a finished run writes (plan Sec. 3, Outputs), besides nothing else required.
    const OG_OUTPUTS = (
        "config.toml", "provenance.toml", "source.toml", "plant_cycles.csv", "points.csv", "self_check.csv",
        "predictions.csv", "gains.csv", "reading.toml", "gp_inputs.csv", "checks.csv", "inputs.toml", "load_timing.toml",
    )
    # The outputs OG15 compares byte for byte, after the timing columns are taken out.
    const OG_REPRODUCED = ("plant_cycles.csv", "points.csv", "predictions.csv", "gains.csv", "gp_inputs.csv")
    # Columns that record time or memory: left out of OG15's comparison wherever they occur.
    const OG_TIMING_COLUMNS = ("wall_s", "compile_s", "maxrss_bytes")
    # The ledger columns of points.csv, as experiments/mpc_training.jl LEDGER_COLUMNS.
    const OG_LEDGER_COLUMNS = [
        ["n_$(i)_$(d)_$(s)_mol" for s in CYCLE_STEPS for d in PLANT_DEVICES for i in ("CO2", "N2")];
        ["E_$(s)_J" for s in CYCLE_STEPS];
        ["duration_$(s)_s" for s in CYCLE_STEPS]
    ]
    # The columns the tests read from each CSV output (each output may hold more).
    const OG_COLUMNS = Dict(
        "plant_cycles.csv" => [
            "decision", "t_ads_s", "P_I_Pa", "Pu", "Re", "beta", "plan_statuses", "segment_ends", "wall_s", "compile_s",
            "maxrss_bytes",
        ],
        "points.csv" => [
            "decision", "point", "label", "step", "elapsed_s", "tau_s", "admissible", "common", "y_feed", "v_feed_m_s",
            "boundary_s", OG_LEDGER_COLUMNS...,
        ],
        "self_check.csv" => ["tau_s", "Pu", "Re", "beta"],
        "predictions.csv" => [
            "level", "tau_s", "decision", "t_ads_s", "P_I_Pa", "ncells", "boundary_s", "Pu", "Re", "beta", "wall_s", "compile_s",
        ],
        "gains.csv" => [
            "kind", "model", "tau_s", "output", "lever", "central", "forward", "backward", "resolution", "resolved", "comparison",
        ],
        "gp_inputs.csv" => [
            "tau_s", "decision", "t_ads_s", "P_I_Pa", "y_feed", "v_feed_m_s", "N_bed_CO2_mol", "T_mean_K", "T_w_mean_K",
            "t_ads_previous_s", "P_I_previous_Pa", "Pu_previous_newton", "Pu_previous_interface", "Pu", "Re", "beta",
        ],
        "checks.csv" => ["check", "level", "tau_s", "item", "value", "bound", "status"],
    )
    # The fabricated layout report of the smoke fixture and of OG12 (a run ID of the
    # mpc_training_report_* form that exists in no results root but the tests').
    const OG_REPORT_ID = "mpc_training_report_20260101T000000.000Z_0000000"
    const OG_DECOY_ID = "mpc_training_report_20260102T000000.000Z_1111111"
    # The header of a pilot report's pairs.csv (experiments/mpc_training_report.jl).
    const OG_PAIRS_HEADER = [
        "kind", "first", "second", "first_machine", "second_machine", "cycles_compared", "max_abs_diff_Pu", "max_abs_diff_Re",
        "max_abs_diff_E_T_J_kg", "limit_Pu", "limit_Re", "limit_E_T_J_kg", "within", "identical_rows",
    ]
    # Dyadic test inputs of the fabricated pairs.csv: the configured machine's layout row,
    # another machine's layout row and a row of another kind on the configured machine,
    # each column distinct, so that a wrong row or column gives another value.
    const OG_PAIRS_VALUES = (
        layout = (Pu = 2.0^-5, Re = 2.0^-4, E_T = 8.0, limit_Pu = 2.0^-3, limit_Re = 2.0^-2, limit_E_T = 6.0),
        other_machine = (Pu = 2.0^-6, Re = 2.0^-7, E_T = 16.0, limit_Pu = 2.0^-3, limit_Re = 2.0^-2, limit_E_T = 6.0),
        other_kind = (Pu = 2.0^-8, Re = 2.0^-9, E_T = 32.0, limit_Pu = 2.0^-3, limit_Re = 2.0^-2, limit_E_T = 6.0),
    )
    # Tracked files of the fixture repository: a nominal-point file per departure kind of
    # OG16, each in the shape of tools/mpc_nominal_point.toml ([[nominal.departures]]).
    const OG_FIXTURE_NOMINAL = "tools/og_nominal_point.toml"
    const OG_FIXTURE_ISOTHERM = "tools/og_isotherm_point.toml"
    const OG_FIXTURE_COLUMN = "tools/og_column_point.toml"
    # Dyadic departure factors, test inputs (not design values): the fixture files' factor
    # and another one; both keep the smoke source's t_ads and P_I inside its bounds.
    const OG_FACTOR = 1.25
    const OG_OTHER_FACTOR = 1.125
    # Shared state, built on first use: the fixture, the smoke run, the direct cycles.
    const OG_RUNS = Dict{String, Any}()
end

"""
    og_sandbox() -> Module

The module with experiments/onecycle_gains.jl included, shared within the process.
"""
og_sandbox() = shared_sandbox(OG_SCRIPT)

"""
    og_training() -> Module

The module with experiments/mpc_training.jl included, shared within the process.
"""
og_training() = shared_sandbox(OG_TRAINING_SCRIPT)

"""
    og_report(name::Symbol) -> Any

The global `name` of the script's `REPORT` module (experiments/controller_model_report.jl
included into it), read in the latest world.
"""
og_report(name::Symbol) = Base.invokelatest(getfield, sandbox_global(og_sandbox(), :REPORT), name)

"""
    og_closed_loop(name::Symbol) -> Any

The global `name` of the script's `CLOSED_LOOP` module (experiments/closed_loop.jl
included into it), read in the latest world.
"""
og_closed_loop(name::Symbol) = Base.invokelatest(getfield, sandbox_global(og_sandbox(), :CLOSED_LOOP), name)

"""
    og_write(path::AbstractString, text::AbstractString) -> String

Write `text` to `path`, making its directory, and return `path`.
"""
function og_write(path::AbstractString, text::AbstractString)
    mkpath(dirname(path))
    write(path, text)
    return path
end

"""
    og_rows(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path`, each by column name, as text.
"""
function og_rows(path::AbstractString)
    table = smoke_csv_table(path)
    return [Dict(zip(table.header, row)) for row in table.rows]
end

"""
    og_edit_toml(path::AbstractString, change::Function) -> String

Parse the TOML file at `path`, apply `change(parsed)` and write it back; return `path`.
"""
function og_edit_toml(path::AbstractString, change::Function)
    parsed = TOML.parsefile(path)
    change(parsed)
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    og_edit_csv(path::AbstractString, change::Function) -> String

Rewrite the simple comma-separated file at `path` as `change(header, rows)` returns it,
`(header, rows)` with each row a vector of fields; return `path`.
"""
function og_edit_csv(path::AbstractString, change::Function)
    table = smoke_csv_table(path)
    header, rows = change(copy(table.header), [copy(row) for row in table.rows])
    write(path, join([join(header, ','); [join(row, ',') for row in rows]], '\n') * "\n")
    return path
end

"""
    og_drop_column(path::AbstractString, name::AbstractString) -> String

Remove the column `name` from the comma-separated file at `path`; return `path`.
"""
function og_drop_column(path::AbstractString, name::AbstractString)
    return og_edit_csv(
        path, function (header::AbstractVector, rows::AbstractVector)
            k = findfirst(==(name), header)
            k === nothing && throw(ArgumentError("$path has no column $(repr(name))"))
            return (deleteat!(header, k), [deleteat!(row, k) for row in rows])
        end,
    )
end

"""
    og_deviations(path::AbstractString; effect::AbstractString, evidence::AbstractString) -> String

Write a deviations log in the layout of docs/deviations.md to `path`: its title, the
header row (the last column "Evidence") and three rows, D003 and D012 each citing the
decoy report `OG_DECOY_ID` in their Evidence column, and D004 with `effect` in its
"Expected effect on results" column and `evidence` in its Evidence column.
"""
function og_deviations(path::AbstractString; effect::AbstractString, evidence::AbstractString)
    lines = [
        "# Deviations from cited methods",
        "",
        "Fixture of test/onecycle_gains.jl; not the repository's log.",
        "",
        "| ID | Date | Code location | Cited method | What differs | Why | Expected effect on results | Evidence |",
        "|---|---|---|---|---|---|---|---|",
        "| D003 | 2026-11-27 | `src/a.jl` | [fixture] | faces | fixture | none | run: report `$OG_DECOY_ID` |",
        "| D004 | 2026-11-27, revised 2026-12-26 | `src/b.jl` | [fixture] | numerics | fixture | $effect | $evidence |",
        "| D012 | 2026-12-10 | `src/c.jl` | [fixture] | feed | fixture | none | run: report `$OG_DECOY_ID` |",
    ]
    return og_write(path, join(lines, '\n') * "\n")
end

"""
    og_pairs(root::AbstractString, report_id::AbstractString, machine::AbstractString) -> String

Write `root/report_id/pairs.csv` with the header `OG_PAIRS_HEADER` and three rows of
`OG_PAIRS_VALUES`: the layout pair on `machine`, the layout pair on another machine and a
pair of another kind on `machine`; return its path.
"""
function og_pairs(root::AbstractString, report_id::AbstractString, machine::AbstractString)
    row = function (kind::AbstractString, first_machine::AbstractString, second_machine::AbstractString, v::NamedTuple)
        fields = Any[kind, "r7", "r8", first_machine, second_machine, 25, v.Pu, v.Re, v.E_T, v.limit_Pu, v.limit_Re, v.limit_E_T, false, 0]
        return join(string.(fields), ',')
    end
    other = machine == "elsewhere" ? "somewhere" : "elsewhere"
    lines = [
        join(OG_PAIRS_HEADER, ','),
        row("layout", machine, machine, OG_PAIRS_VALUES.layout),
        row("layout", other, other, OG_PAIRS_VALUES.other_machine),
        row("machine", machine, machine, OG_PAIRS_VALUES.other_kind),
    ]
    return og_write(joinpath(root, report_id, "pairs.csv"), join(lines, '\n') * "\n")
end

"""
    og_nominal_point(path::AbstractString, departures::AbstractVector) -> String

Write a nominal-point file in the shape of tools/mpc_nominal_point.toml to `path`, its
`[[nominal.departures]]` one table per `(input, factor)` of `departures`; return `path`.
"""
function og_nominal_point(path::AbstractString, departures::AbstractVector)
    tables = [Dict{String, Any}("input" => input, "factor" => factor, "spec_value" => 1.0) for (input, factor) in departures]
    record = Dict{String, Any}("run_id" => "fixture", "nominal" => Dict{String, Any}("departures" => tables))
    return ri_write_toml(path, record)
end

"""
    og_source_config() -> String

The smoke source's config: a session copy of experiments/configs/mpc_training_smoke.toml
with `[initial] route = "newton"` and the `[css]` table of css_cycle_smoke.toml with its
`[numerics]` `nonlinear_tolerance` and `keep_step_pattern` (the TD17 recipe of
test/mpc_training.jl), one cycle and no warm-up cycle, written into a new temporary
directory.
"""
function og_source_config()
    css_smoke = TOML.parsefile(OG_CSS_SMOKE)
    parsed = TOML.parsefile(smoke_session_config(OG_TRAINING_SMOKE))
    parsed["initial"]["route"] = "newton"
    parsed["css"] = merge(
        css_smoke["css"],
        Dict(
            "nonlinear_tolerance" => css_smoke["numerics"]["nonlinear_tolerance"],
            "keep_step_pattern" => css_smoke["numerics"]["keep_step_pattern"],
        ),
    )
    parsed["run"]["cycles"] = 1
    parsed["run"]["warmup_cycles"] = 0
    path = joinpath(mktempdir(), basename(OG_TRAINING_SMOKE))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    og_fixture() -> NamedTuple

The smoke fixture of the smoke config (`og_build_fixture(OG_SMOKE)`), built on the first
call.
"""
function og_fixture()
    haskey(OG_RUNS, "fixture") && return OG_RUNS["fixture"]
    return OG_RUNS["fixture"] = og_build_fixture(OG_SMOKE)
end

"""
    og_build_fixture(smoke_config::AbstractString) -> NamedTuple

The smoke fixture of the one-cycle config at `smoke_config`: `(; runs_root, repository,
source, batch_id, label, machine, config)`. The source is a run of experiments/mpc_training.jl on
`og_source_config()` in `runs_root`, made with `CCAM_RUN_LABEL` set to the config's
`[source] label`; its provenance.toml is then rewritten clean and on origin/main
(`dirty = false`, `on_origin_main = true`), since a run from a working tree records
neither, and a launcher-schema batch.toml named by the config's `[source] batch` lists it
with the run's commit. `runs_root` also holds the layout report `OG_REPORT_ID` (`og_pairs`
on the config's `[checks] layout_machine`). `repository` is a throwaway
git repository with a Manifest.toml, docs/deviations.md citing `OG_REPORT_ID` in D004's
Evidence column, and the nominal-point files `OG_FIXTURE_*`. `config` is a session copy of
the one-cycle config.
"""
function og_build_fixture(smoke_config::AbstractString)
    smoke = TOML.parsefile(smoke_config)
    batch_id, label = smoke["source"]["batch"], smoke["source"]["label"]
    machine = smoke["checks"]["layout_machine"]
    runs_root = mktempdir()
    source = withenv("RESULTS_ROOT" => runs_root, "CCAM_RUN_LABEL" => label) do
        Base.invokelatest(sandbox_global(og_training(), :main), og_source_config())
    end
    provenance = og_edit_toml(
        joinpath(source, "provenance.toml"), function (record::AbstractDict)
            record["dirty"] = false
            record["on_origin_main"] = true
            record["run_label"] = label
            return nothing
        end,
    )
    commit = TOML.parsefile(provenance)["commit"]
    ri_launcher_batch(runs_root, batch_id, [ri_launcher_member(label, basename(source))]; commit)
    og_pairs(runs_root, OG_REPORT_ID, machine)
    repository = test_repository(mktempdir())
    og_deviations(
        joinpath(repository, "docs", "deviations.md");
        effect = "The pilot (report `$OG_REPORT_ID`, `pairs.csv`, kind `layout`) measured it",
        evidence = "tests B6, B7; run: pilot report `$OG_REPORT_ID`; plant convergence report `x1_report_fixture`",
    )
    og_nominal_point(joinpath(repository, OG_FIXTURE_NOMINAL), [("operating.t_ads", OG_FACTOR)])
    og_nominal_point(joinpath(repository, OG_FIXTURE_ISOTHERM), [("isotherm.b_0.CO2", OG_FACTOR)])
    og_nominal_point(joinpath(repository, OG_FIXTURE_COLUMN), [("column.L", OG_FACTOR)])
    test_git(repository, ["add", "."])
    test_git(repository, ["commit", "-q", "-m", "fixture inputs"])
    config = smoke_session_config(smoke_config)
    return (; runs_root, repository, source, batch_id, label, machine, config)
end

"""
    og_main(config::AbstractString; root::AbstractString, runs_root::AbstractString, repository::AbstractString) -> String

The script's `main(config; root, repository, runs_root)` in its shared sandbox, with the
isolated git environment of the run tests; the run directory.
"""
function og_main(config::AbstractString; root::AbstractString, runs_root::AbstractString, repository::AbstractString)
    main = sandbox_global(og_sandbox(), :main)
    return withenv(() -> Base.invokelatest(main, config; root, repository, runs_root), TEST_GIT_ENV...)
end

"""
    og_smoke_run() -> NamedTuple

The smoke run on the fixture, made on the first call: `(; directory, root, fixture,
before, after, fixture_before, fixture_after)`, with the files of the package repository
and of the fixture repository before and after it.
"""
function og_smoke_run()
    haskey(OG_RUNS, "smoke") && return OG_RUNS["smoke"]
    fixture = og_fixture()
    package = pkgdir(CO2CaptureAdsorptionModels)
    before, fixture_before = smoke_repository_files(package), smoke_repository_files(fixture.repository)
    root = mktempdir()
    directory = og_main(fixture.config; root, fixture.runs_root, fixture.repository)
    after, fixture_after = smoke_repository_files(package), smoke_repository_files(fixture.repository)
    return OG_RUNS["smoke"] = (; directory, root, fixture, before, after, fixture_before, fixture_after)
end

"""
    og_source() -> NamedTuple

The source run's inputs, read here independently of the script: `(; config, settings,
model, x0, p, d0, h_t, h_P, decisions, feed, ncells)`. `settings` is mpc_training's
`mpc_training_settings` of the source's config.toml and `model` its `training_model`; `x0`
the saved state of the smoke config's `[source] point_label` record of `[source] cycle`;
`d0` `nominal_decision(p)`; `h_t` (s) and `h_P` (Pa) the first entries of the source's
`[excitation]` amplitudes; `decisions` the five decisions by label; `feed` the design feed,
held constant.
"""
function og_source()
    haskey(OG_RUNS, "source") && return OG_RUNS["source"]
    fixture = og_fixture()
    smoke = TOML.parsefile(fixture.config)
    config = TOML.parsefile(joinpath(fixture.source, "config.toml"))
    settings = call_sandbox(og_training(), :mpc_training_settings, config)
    model = call_sandbox(og_training(), :training_model, settings)
    cycle, label = string(smoke["source"]["cycle"]), smoke["source"]["point_label"]
    saved = only(r for r in og_rows(joinpath(fixture.source, "states_index.csv")) if r["cycle"] == cycle && r["label"] == label)
    x0 = read_state(joinpath(fixture.source, saved["file"]), parse(Int, saved["record"]), settings.ncells)
    p = settings.p
    d0 = nominal_decision(p)
    h_t = Float64(config["excitation"]["amplitude_t_ads"][1])
    h_P = Float64(config["excitation"]["amplitude_P_I"][1])
    decisions = Dict(
        "nominal" => d0, "t_ads_minus" => CycleDecision(d0.t_ads - h_t, d0.P_I),
        "t_ads_plus" => CycleDecision(d0.t_ads + h_t, d0.P_I), "P_I_minus" => CycleDecision(d0.t_ads, d0.P_I - h_P),
        "P_I_plus" => CycleDecision(d0.t_ads, d0.P_I + h_P),
    )
    feed = constant_feed(nominal_feed(p))
    return OG_RUNS["source"] = (; config, settings, model, x0, p, d0, h_t, h_P, decisions, feed, ncells = settings.ncells)
end

"""
    og_direct() -> Dict{String, NamedTuple}

The five plant cycles run here, on the first call, from the source's saved state with
`run_cycle` under `PrecommittedPolicy` (plan Sec. 2.2), by decision label: `(; record,
returned)`, the cycle record and the positions the segments returned, in order.
"""
function og_direct()
    haskey(OG_RUNS, "direct") && return OG_RUNS["direct"]
    source = og_source()
    (; settings, model, x0, feed) = source
    runs = Dict{String, NamedTuple}()
    for label in OG_DECISIONS
        returned = CyclePosition[]
        hook = (given::CyclePosition, at::CyclePosition) -> (push!(returned, at); nothing)
        _, _, _, record = run_cycle(
            model, x0, CyclePosition(1, :press, 0.0), PrecommittedPolicy(source.decisions[label]), nothing;
            timing = settings.timing, feed, t_run = 0.0, measurements = settings.measurements,
            recording = settings.recording, state_access = false, segment_hook = hook,
        )
        runs[label] = (; record, returned)
    end
    return OG_RUNS["direct"] = runs
end

"""
    og_point_state(row::AbstractDict) -> PlantState

The plant state at the points.csv `row` in the directly run cycle of the row's decision:
the state of record point number `point`, after checking that its label and position are
the row's.
"""
function og_point_state(row::AbstractDict)
    point = og_direct()[row["decision"]].record.points[parse(Int, row["point"])]
    String(point.label) == row["label"] || throw(ArgumentError("point $(row["point"]) is $(point.label), not $(row["label"])"))
    point.position == CyclePosition(1, Symbol(row["step"]), parse(Float64, row["elapsed_s"])) ||
        throw(ArgumentError("point $(row["point"]) of $(row["decision"]) is at $(point.position)"))
    return point.state
end

"""
    og_ledger(row::AbstractDict) -> Ledger{Float64}

The ledger held in the `OG_LEDGER_COLUMNS` of a points.csv row: moles (mol), energies (J)
and durations (s).
"""
function og_ledger(row::AbstractDict)
    n = zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS))
    for (s, step) in enumerate(CYCLE_STEPS), (d, device) in enumerate(PLANT_DEVICES), (i, component) in enumerate(("CO2", "N2"))
        n[i, d, s] = parse(Float64, row["n_$(component)_$(device)_$(step)_mol"])
    end
    E = [parse(Float64, row["E_$(step)_J"]) for step in CYCLE_STEPS]
    duration = [parse(Float64, row["duration_$(step)_s"]) for step in CYCLE_STEPS]
    return Ledger(n, E, duration)
end

"""
    og_bits(x::AbstractArray, y::AbstractArray) -> Bool

Whether two arrays have the same size and the same values bit for bit (`===` per element,
so -0.0 differs from 0.0 and NaN equals NaN).
"""
og_bits(x::AbstractArray, y::AbstractArray) = size(x) == size(y) && all(k -> x[k] === y[k], eachindex(x, y))

"""
    og_identical(a::PlantState, b::PlantState) -> Bool

Whether two plant states hold the same values bit for bit, devices included.
"""
function og_identical(a::PlantState, b::PlantState)
    bed = all(name -> og_bits(getfield(a.bed, name), getfield(b.bed, name)), fieldnames(BedState))
    (a.devices === nothing || b.devices === nothing) && return bed && a.devices === b.devices
    devices = all(zip(a.devices, b.devices)) do (x, y)
        all(name -> getfield(x, name) === getfield(y, name), fieldnames(DeviceState))
    end
    return bed && devices
end

"""
    og_identical(a::Ledger, b::Ledger) -> Bool

Whether two ledgers hold the same moles, energies and durations bit for bit.
"""
og_identical(a::Ledger, b::Ledger) = og_bits(a.n, b.n) && og_bits(a.E, b.E) && og_bits(a.duration, b.duration)

"""
    og_rule_taus(timing::AbstractDict, t_ads::Real, t_ads_max::Real, recording::AbstractVector{<:Real}, t_press::Real) -> Set{Float64}

The τ (s) of the sample points of one cycle admissible for the decision's t_ads (s),
written here from the rule, independently of the package: the decision points (start,
then + coarse while the stop s = min(t_ads, t_ads_max) is more than `window` away, then +
fine, held while τ + t_solve ≤ s), the recording times, the cycle start −t_press and the
start of adsorption 0, each kept if τ + t_solve ≤ t_ads. `timing` is a `[timing]` config
table (s).

Ref: [mpc-interface plan, Sec. 2.4 rules 1-3]
"""
function og_rule_taus(timing::AbstractDict, t_ads::Real, t_ads_max::Real, recording::AbstractVector{<:Real}, t_press::Real)
    s = min(t_ads, t_ads_max)
    decisions = Float64[]
    tau = Float64(timing["start"])
    while tau + timing["t_solve"] <= s
        push!(decisions, tau)
        tau += s - tau <= timing["window"] ? timing["fine"] : timing["coarse"]
    end
    samples = Float64[-t_press; 0.0; decisions; recording]
    return Set(filter(x -> x + timing["t_solve"] <= t_ads, samples))
end

"""
    og_rule_common(config::AbstractDict, p::Any, h_t::Real) -> Set{Float64}

The τ (s) common to the five decisions of plan Sec. 2.2 by `og_rule_taus`, from the
training config `config` (`[timing]`, `[recording]`, `[decision_bounds]`), the nominal
t_ads of the parameters `p` and the amplitude `h_t` (s).
"""
function og_rule_common(config::AbstractDict, p::Any, h_t::Real)
    t_nominal, t_ads_max = nominal_decision(p).t_ads, config["decision_bounds"]["t_ads_max"]
    recording = Float64.(config["recording"]["adsorption_times"])
    sets = [og_rule_taus(config["timing"], t, t_ads_max, recording, p.operating.t_press) for t in (t_nominal - h_t, t_nominal, t_nominal + h_t)]
    return intersect(sets...)
end

"""
    og_config(change::Function) -> String

A session copy of the smoke config changed by `change(parsed)`, in a new temporary
directory.
"""
function og_config(change::Function)
    parsed = TOML.parsefile(og_fixture().config)
    change(parsed)
    path = joinpath(mktempdir(), basename(OG_SMOKE))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    og_copy_runs(change::Function) -> String

A copy of the fixture's results root in a new temporary directory, after
`change(source, batch_file)` on the copy's source run directory and batch.toml; its path.
"""
function og_copy_runs(change::Function)
    fixture = og_fixture()
    copy = joinpath(mktempdir(), "runs")
    cp(fixture.runs_root, copy)
    change(joinpath(copy, basename(fixture.source)), joinpath(copy, fixture.batch_id, "batch.toml"))
    return copy
end

"""
    og_refusal(config::AbstractString; runs_root::AbstractString = og_fixture().runs_root) -> NamedTuple

Run the script on `config` with the fixture repository and `runs_root`, writing into a new
results root: `(; error, message, root_entries)`, the error thrown (or `nothing`), its
message and the entries of the new root afterwards.
"""
function og_refusal(config::AbstractString; runs_root::AbstractString = og_fixture().runs_root)
    root = mktempdir()
    caught = try
        og_main(config; root, runs_root, repository = og_fixture().repository)
        nothing
    catch error
        error
    end
    message = caught === nothing ? "" : sprint(showerror, caught)
    return (; error = caught, message, root_entries = readdir(root))
end

"""
    og_segment_ends(text::AbstractString) -> Vector{Tuple{Symbol, Float64}}

The returned positions written in a `segment_ends` field: `<step>:<elapsed_s>` items
joined by `;`.
"""
og_segment_ends(text::AbstractString) =
    [(Symbol(first(split(item, ':'))), parse(Float64, last(split(item, ':')))) for item in split(text, ';')]

"""
    og_without(row::AbstractDict, names::Any) -> Dict{String, String}

`row` without the columns `names`.
"""
og_without(row::AbstractDict, names::Any) = Dict(k => v for (k, v) in row if !(k in names))

"""
    og_comparable(path::AbstractString) -> Vector{Vector{String}}

The lines of the CSV file at `path`, header included, split into fields, without the
columns `OG_TIMING_COLUMNS`.
"""
function og_comparable(path::AbstractString)
    table = smoke_csv_table(path)
    keep = findall(name -> !(name in OG_TIMING_COLUMNS), table.header)
    return [[table.header[keep]]; [row[keep] for row in table.rows]]
end

"""
    og_controller_model(level::AbstractDict) -> CycleModel

The controller model of a `[[levels]]` table of the smoke config, built here: the source
case with its operating departures only (as experiments/mpc_predictions.jl
`prediction_sources` builds `p_controller`), the level's numerics and the source's
decision bounds.
"""
function og_controller_model(level::AbstractDict)
    source = og_source()
    training = og_training()
    departures = call_sandbox(training, :config_departures, source.config)
    operating_only = filter(change -> first(first(change)) === :operating, departures)
    p_controller, _ = apply_departures(call_sandbox(training, :case_parameters, source.config), operating_only)
    n = level["numerics"]
    return cycle_model(
        p_controller; ncells = n["ncells"], max_dt = n["max_dt"], first_dt = n["first_dt"], min_dt = n["min_dt"],
        nonlinear_tolerance = n["nonlinear_tolerance"], simulator = Symbol(n["simulator"]), bounds = source.settings.bounds,
    )
end
