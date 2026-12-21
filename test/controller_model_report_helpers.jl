# Fixtures of the controller-model report tests (test/controller_model_report.jl, CM2):
# a throwaway git repository holding synthetic tracked inputs (the launch design, the
# nominal-point snapshot, the iso-purity design and inputs, the retune config), and a
# results root with the batches, run directories, retune and plant grid-convergence report
# that experiments/configs/controller_model_report_smoke.toml names, all under
# directories the caller makes with mktempdir(). The fixture is a `Dict` the test edits
# before `cmr_write!` writes it, so that each test changes one thing.
# Holds no test sets.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: table6_operating
using SHA: sha256
using TOML

@isdefined(ri_write_toml) || include("report_inputs_helpers.jl")
@isdefined(test_repository) || include("runs_helpers.jl")

if !@isdefined(CMR_SCRIPT)
    const CMR_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "controller_model_report.jl")
    const CMR_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "controller_model_report_smoke.toml")
    const CMR_COMMITS = Dict(
        "equal_decisions" => "c0acde2000000000000000000000000000000000",
        "plant" => "33efce4000000000000000000000000000000000",
        "item5" => "d7ae9fc000000000000000000000000000000000",
    )
    # The quantities of performance.csv the report reads, in the order of the value tuples.
    const CMR_COLUMNS = ("purity", "recovery", "E_T_J_per_kg", "productivity_mol_m3_s")
end

"""
    cmr_model(retune::AbstractDict, ncells::Integer, max_dt::Real) -> Dict{String, Any}

The seed, `[case]`, `[css]`, `[execution]` and `[numerics]` of a run config at `ncells`
and `max_dt` (s), `first_dt` scaled by the retune's `first_dt`/`max_dt` (the rule of
tools/plant_convergence_configs.jl and tools/iso_purity_configs.jl `model_tables`).
"""
function cmr_model(retune::AbstractDict, ncells::Integer, max_dt::Real)
    numerics = retune["numerics"]
    first_dt = max_dt == numerics["max_dt"] ? numerics["first_dt"] : max_dt * numerics["first_dt"] / numerics["max_dt"]
    return Dict{String, Any}(
        "seed" => retune["seed"], "case" => deepcopy(retune["case"]), "css" => deepcopy(retune["css"]),
        "execution" => deepcopy(retune["execution"]),
        "numerics" => merge(deepcopy(numerics), Dict{String, Any}("ncells" => ncells, "max_dt" => max_dt, "first_dt" => first_dt)),
    )
end

"""
    cmr_css_run(batch::AbstractString, id::AbstractString, config::AbstractDict, values::NTuple{4, Float64}) -> Dict{String, Any}

The fixture entry of one css_cycle run: its batch key, run ID, config, the steady values
(purity, recovery, E_T in J/kg, productivity in mol/(m3 s)) of cycle 0, a different last
row, and the steady css.csv fields.
"""
function cmr_css_run(batch::AbstractString, id::AbstractString, config::AbstractDict, values::NTuple{4, Float64})
    return Dict{String, Any}(
        "kind" => "css", "batch" => batch, "id" => id, "config" => config, "values" => values,
        "last_values" => (0.25, 0.25, 1024.0, 0.125), "frozen" => "false", "converged" => "true", "fallback" => "none",
        "provenance" => Dict{String, Any}(), "member" => Dict{String, Any}(),
    )
end

"""
    cmr_spec() -> Dict{String, Any}

The default fixture, read from the smoke config: tracked inputs with dyadic amplitudes and
resolution, and runs whose values make (A)'s differences, (C)'s gains and (B)'s moves
exact in floating point. Pu gains agree in sign between the models (no contradiction);
the Re gain in t_ads is resolved with opposite signs (a finding); every cell is found.
"""
function cmr_spec()
    config = TOML.parsefile(CMR_SMOKE)
    design = Dict{String, Any}(
        "excitation" => Dict{String, Any}("amplitude_t_ads" => [2.0, 6.0], "amplitude_P_I" => [2048.0, 6144.0]),
        "decision_offsets" => Dict{String, Any}("t_ads_offset" => [-20.0, 50.0], "P_I_offset" => [-20000.0, 20000.0]),
        "feed" => Dict{String, Any}("flow_table" => [0.5, 0.75, 1.0], "sigma_f" => 0.0625, "margin_sigmas" => 2.0),
    )
    retune = Dict{String, Any}(
        "seed" => 1, "case" => Dict{String, Any}("spec" => "haghpanah2013", "parameter_set" => "table6", "P_L" => 7000.0),
        "numerics" => Dict{String, Any}(
            "ncells" => 40, "max_dt" => 0.125, "first_dt" => 0.00625, "keep_step_pattern" => false, "nonlinear_tolerance" => 1.0e-6,
        ),
        "css" => Dict{String, Any}("method" => "newton", "tol" => 1.0e-9, "confirm_cycles" => 5),
        "execution" => Dict{String, Any}("julia_threads" => 1, "blas_threads" => 1),
        # t_ads_low 128 steps of 0.0625 s above the cells' t_ads_low (42.06375 s), so the grids align.
        "retune" => Dict{String, Any}("target_purity" => 0.875, "t_ads_low" => 50.06375, "t_ads_high" => 70.93875, "dt_resolution" => 0.0625),
        "departures" => Dict{String, Any}(),
    )
    iso_design = Dict{String, Any}(
        "controller" => Dict{String, Any}("ncells" => 30, "max_dt" => [1.0, 0.5, 0.25]),
        "cell" => Dict{String, Any}("dt_resolution" => 0.0625, "target_purity" => 0.875, "P_I_levels" => 9),
    )
    row = table6_operating(retune["case"]["P_L"])
    factor = 0.875
    t_nom = factor * row.t_ads
    h_t, h_P = design["excitation"]["amplitude_t_ads"][1], design["excitation"]["amplitude_P_I"][1]
    t_box = round.(t_nom .+ design["decision_offsets"]["t_ads_offset"]; digits = 10)
    nominal = Dict{String, Any}(
        "t_ads_s" => 64.0, "t_ads_factor" => factor, "dt_resolution_s" => 0.0625, "evaluation" => 3, "target_purity" => 0.875,
        "purity" => 0.8125, "recovery" => 0.625,
        "departures" => [Dict{String, Any}("factor" => factor, "input" => "operating.t_ads", "spec_value" => row.t_ads)],
    )
    nominal_departure = Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => factor))
    with = (model, departures) -> merge(deepcopy(model), Dict{String, Any}("departures" => departures))
    n30 = (dt) -> cmr_model(retune, iso_design["controller"]["ncells"], dt)
    plant_model = cmr_model(retune, retune["numerics"]["ncells"], retune["numerics"]["max_dt"])
    t_dep = (s) -> Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => (t_nom + s * h_t) / row.t_ads))
    P_dep = (s) -> Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => factor, "P_I" => (row.P_I + s * h_P) / row.P_I))
    runs = Dict{String, Any}()
    id = (k) -> "css_cycle_20261218T1600$(lpad(k, 2, '0')).000Z_cmrtest"
    steps = iso_design["controller"]["max_dt"]
    a_values = ((0.875, 0.5, 1.5e6, 0.75), (0.84375, 0.5625, 1.375e6, 0.625), (0.828125, 0.59375, 1.3125e6, 0.5625))
    for (k, (label, dt)) in enumerate(zip(config["equal_decisions"]["labels"], steps))
        runs[label] = cmr_css_run("equal_decisions", id(k), with(n30(dt), nominal_departure), a_values[k])
    end
    plant_label = config["plant"]["label"]
    runs[plant_label] = cmr_css_run("plant", id(10), with(plant_model, nominal_departure), (0.8125, 0.625, 1.25e6, 0.5))
    gain_values = Dict(
        "n30" => Dict(
            "t_ads_plus" => (0.9375, 0.4375, 1.625e6, 0.8125), "t_ads_minus" => (0.75, 0.53125, 1.4375e6, 0.6875),
            "P_I_plus" => (0.8125, 0.5625, 1.53125e6, 0.71875), "P_I_minus" => (0.9375, 0.4375, 1.46875e6, 0.78125),
        ),
        "plant" => Dict(
            "t_ads_plus" => (0.875, 0.6875, 1.3125e6, 0.5625), "t_ads_minus" => (0.6875, 0.59375, 1.1875e6, 0.4375),
            "P_I_plus" => (0.75, 0.6875, 1.28125e6, 0.46875), "P_I_minus" => (0.875, 0.5625, 1.21875e6, 0.53125),
        ),
    )
    k = 20
    for model in ("n30", "plant"), (key, label) in config["gains"][model]
        base = model == "n30" ? n30(first(steps)) : plant_model
        lever, sign = startswith(key, "t_ads") ? ("t_ads", key) : ("P_I", key)
        s = endswith(sign, "plus") ? 1 : -1
        departures = lever == "t_ads" ? t_dep(s) : P_dep(s)
        runs[label] = cmr_css_run("item5", id(k), with(base, departures), gain_values[model][key])
        k += 1
    end
    f_axis = minimum(design["feed"]["flow_table"]) - design["feed"]["margin_sigmas"] * design["feed"]["sigma_f"]
    y_design = CO2CaptureAdsorptionModels.haghpanah2013_parameters(row).operating.y_feed
    override = with(plant_model, nominal_departure)
    override["feed_node"] = Dict{String, Any}("y_feed" => y_design, "flow_factor" => f_axis)
    runs[config["pair"]["override"]] = cmr_css_run("item5", id(40), override, (0.90625, 0.71875, 1.0625e6, 0.3125))
    pair_departures = Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => factor, "v_feed" => f_axis))
    runs[config["pair"]["departures"]] =
        cmr_css_run("item5", id(41), with(plant_model, pair_departures), (0.875, 0.75, 1.125e6, 0.375))
    cell_t = (64.25, 64.125, 64.1875)
    for (j, (label, dt)) in enumerate(zip(config["constraint_location"]["labels"], steps))
        cell_config = with(n30(dt), Dict{String, Any}())
        cell_config["cell"] = Dict{String, Any}(
            "t_ads_low" => t_box[1], "t_ads_high" => t_box[2], "dt_resolution" => iso_design["cell"]["dt_resolution"],
            "target_purity" => iso_design["cell"]["target_purity"],
        )
        target = Dict{String, Any}(
            "status" => "found", "t_ads_s" => cell_t[j], "t_ads_below_s" => cell_t[j] - 0.0625, "dt_resolution_s" => 0.0625,
            "purity" => 0.875, "recovery" => 0.5, "E_T_J_per_kg" => 1.5e6, "productivity_mol_m3_s" => 0.75,
            "monotone_purity" => true, "monotone_recovery" => j != 3, "m1" => true, "P_I_Pa" => row.P_I, "feed" => "design",
            "target_index" => 1, "target_purity" => iso_design["cell"]["target_purity"], "productivity_basis" => "M5 (a)",
        )
        runs[label] = Dict{String, Any}(
            "kind" => "cell", "batch" => "item5", "id" => "iso_purity_cell_20261218T1700$(lpad(j, 2, '0')).000Z_cmrtest",
            "config" => cell_config, "target" => target, "provenance" => Dict{String, Any}(), "member" => Dict{String, Any}(),
        )
    end
    targets = [
        Dict("id" => config["plant"]["entries"]["Pu"], "unit" => "1", "bar" => "", "missing_parts" => "", "within" => "", "note" => "no combined error: NTF diverging, D018"),
        Dict("id" => config["plant"]["entries"]["Re"], "unit" => "1", "bar" => "0.0078125", "missing_parts" => "", "within" => "false", "note" => "time limit"),
        Dict("id" => config["plant"]["entries"]["E_T"], "unit" => "J/kg", "bar" => "", "missing_parts" => "", "within" => "", "note" => "oscillatory"),
        Dict("id" => config["plant"]["entries"]["productivity"], "unit" => "mol/(m3 s)", "bar" => "0.00390625", "missing_parts" => "", "within" => "true", "note" => ""),
    ]
    return Dict{String, Any}(
        "config" => config, "design" => design, "retune_config" => retune, "iso_design" => iso_design, "nominal" => nominal,
        "runs" => runs, "targets" => targets, "bias" => Dict{String, Any}(), "nominal_point" => Dict{String, Any}(),
        "retune_values" => (0.8125, 0.625, 1.25e6, 0.5), "retune_provenance" => Dict{String, Any}(), "batches" => Dict{String, Any}(),
        "point" => (; row, factor, t_nom, h_t, h_P, t_box, f_axis, y_design),
    )
end

"""
    cmr_newton(directory::AbstractString, values::NTuple{4, Float64}, last_values::NTuple{4, Float64}, frozen::AbstractString, converged::AbstractString, fallback::AbstractString; prefix::AbstractString = "") -> Nothing

Write `<prefix>performance.csv` (cycle 0 with `values`, cycle 1 with values times 2, and
cycle 2 with `last_values`) and `<prefix>css.csv` with one `steady` row carrying `frozen`,
`converged` and `fallback`, into `directory`.
"""
function cmr_newton(
        directory::AbstractString, values::NTuple{4, Float64}, last_values::NTuple{4, Float64}, frozen::AbstractString,
        converged::AbstractString, fallback::AbstractString; prefix::AbstractString = "",
    )
    mkpath(directory)
    line = (c, v) -> join([string(c); [repr(x) for x in v]], ",") * "\n"
    write(
        joinpath(directory, prefix * "performance.csv"),
        "cycle," * join(CMR_COLUMNS, ",") * "\n" * line(0, values) * line(1, 2 .* values) * line(2, last_values),
    )
    write(
        joinpath(directory, prefix * "css.csv"),
        "phase,index,cycle,cycle_change,ministeps,report_steps,converged,iterations,frozen,fallback\n" *
            "history,1,,0.5,,,,,,\nsteady,,0,1.0e-10,100,100,$converged,7,$frozen,$fallback\n",
    )
    return nothing
end

"""
    cmr_write!(spec::AbstractDict, directory::AbstractString) -> NamedTuple{(:root, :repository, :config)}

Write the fixture `spec` (`cmr_spec`, possibly edited) under `directory`: the results
root `directory/results` with the three batches, every run, the retune (with the retune
config as its config.toml) and the report (a `spec["targets"]` entry's `"run"`, where it
has one, in place of the plant run), then `spec["after_write"](root)` where the
spec has one (a test's edit of the written files);
the repository `directory/repository` with the tracked inputs, the nominal-point
snapshot (with the SHA-256 of the retune's nominal.toml) and the iso-purity inputs
(`[bias]` from the controller-step (A) run and the plant run, then `spec["bias"]`'s
edits); and the config `directory/config.toml`. Returns the three paths.
"""
function cmr_write!(spec::AbstractDict, directory::AbstractString)
    config = spec["config"]
    root = mkpath(joinpath(directory, "results"))
    members = Dict{String, Vector{Dict{String, Any}}}(k => Dict{String, Any}[] for k in keys(CMR_COMMITS))
    for (label, run) in spec["runs"]
        batch_id = config["batches"][run["batch"]]
        commit = CMR_COMMITS[run["batch"]]
        run_directory = ri_run(root, run["id"], merge(ri_provenance(label; commit, batch = batch_id), run["provenance"]))
        ri_write_toml(joinpath(run_directory, "config.toml"), run["config"])
        if run["kind"] == "css"
            cmr_newton(run_directory, run["values"], run["last_values"], run["frozen"], run["converged"], run["fallback"])
        else
            ri_write_toml(joinpath(run_directory, "target1.toml"), run["target"])
        end
        push!(members[run["batch"]], merge(ri_launcher_member(label, run["id"]), run["member"]))
    end
    for (key, list) in members
        batch_id = config["batches"][key]
        ri_launcher_batch(root, batch_id, sort(list; by = m -> m["label"]); commit = CMR_COMMITS[key])
        edits = get(spec["batches"], key, nothing)
        edits === nothing || ri_write_toml(joinpath(root, batch_id, "batch.toml"), merge(TOML.parsefile(joinpath(root, batch_id, "batch.toml")), edits))
    end
    retune_directory = ri_run(
        root, config["plant"]["retune"], merge(ri_provenance(""; commit = "12936ce000000000000000000000000000000000"), spec["retune_provenance"]),
    )
    ri_write_toml(joinpath(retune_directory, "nominal.toml"), spec["nominal"])
    ri_write_toml(joinpath(retune_directory, "config.toml"), spec["retune_config"])
    plant = spec["runs"][config["plant"]["label"]]
    k = spec["nominal"]["evaluation"]
    cmr_newton(retune_directory, spec["retune_values"], plant["last_values"], plant["frozen"], plant["converged"], plant["fallback"]; prefix = "iter$(k)_")
    report = ri_run(root, config["plant"]["pg_report"], ri_provenance(""; commit = "363ff20000000000000000000000000000000000"))
    header = "combined,route,id,unit,class,atol,ncells,max_dt_s,run,bar,missing_parts,within_atol_over_3,note\n"
    numerics = plant["config"]["numerics"]
    lines = String[]
    for t in spec["targets"], (dt, run) in ((numerics["max_dt"], get(t, "run", plant["id"])), (numerics["max_dt"] / 2, ""))
        fields = Any[
            config["plant"]["pg_combined"], config["plant"]["pg_route"], t["id"], t["unit"], "limit", "0.005",
            numerics["ncells"], dt, run, t["bar"], t["missing_parts"], t["within"], t["note"],
        ]
        push!(lines, join([occursin(',', string(f)) ? "\"$f\"" : string(f) for f in fields], ",") * "\n")
    end
    write(joinpath(report, "targets.csv"), header * join(lines))
    write(joinpath(report, "decoy.csv"), "unused\n")

    repository = test_repository(mkpath(joinpath(directory, "repository")))
    nominal_sha = bytes2hex(open(sha256, joinpath(retune_directory, "nominal.toml")))
    snapshot = merge(
        Dict{String, Any}("run_id" => config["plant"]["retune"], "nominal_toml_sha256" => nominal_sha, "nominal" => spec["nominal"]),
        spec["nominal_point"],
    )
    controller = spec["runs"][first(config["equal_decisions"]["labels"])]
    target = spec["iso_design"]["cell"]["target_purity"]
    file_hash = (run, name) -> bytes2hex(open(sha256, joinpath(root, run["id"], name)))
    bias = Dict{String, Any}(
        "status" => "read", "controller_run" => controller["id"], "plant_run" => plant["id"],
        "purity_controller" => controller["values"][1], "purity_plant" => plant["values"][1], "target_purity" => target,
        "second_target_purity" => target + (controller["values"][1] - plant["values"][1]),
        "controller_frozen" => controller["frozen"] == "true", "plant_frozen" => plant["frozen"] == "true",
        "controller_performance_sha256" => file_hash(controller, "performance.csv"),
        "controller_css_sha256" => file_hash(controller, "css.csv"),
        "plant_performance_sha256" => file_hash(plant, "performance.csv"), "plant_css_sha256" => file_hash(plant, "css.csv"),
    )
    inputs = config["inputs"]
    ri_write_toml(joinpath(repository, inputs["design"]), spec["design"])
    ri_write_toml(joinpath(repository, inputs["nominal_point"]), snapshot)
    ri_write_toml(joinpath(repository, inputs["iso_purity_design"]), spec["iso_design"])
    ri_write_toml(joinpath(repository, inputs["iso_purity_inputs"]), Dict{String, Any}("bias" => merge(bias, spec["bias"])))
    ri_write_toml(joinpath(repository, inputs["retune_config"]), spec["retune_config"])
    haskey(spec, "after_write") && spec["after_write"](root)
    test_git(repository, ["add", "."])
    test_git(repository, ["commit", "-q", "-m", "inputs"])
    config_path = ri_write_toml(joinpath(directory, "config.toml"), config)
    return (; root, repository, config = config_path)
end

"""
    cmr_main(paths::NamedTuple; output_root::Union{AbstractString, Nothing} = nothing) -> String

Run the report's `main` on the fixture `paths` (`cmr_write!`) with the isolated git
environment of the run tests, writing into `output_root` (the fixture's results root
when `nothing`), and return the run directory.
"""
function cmr_main(paths::NamedTuple; output_root::Union{AbstractString, Nothing} = nothing)
    main = sandbox_global(shared_sandbox(CMR_SCRIPT), :main)
    root = output_root === nothing ? paths.root : output_root
    return withenv(() -> Base.invokelatest(main, paths.config; root, repository = paths.repository), TEST_GIT_ENV...)
end

"""
    cmr_refusal(paths::NamedTuple) -> String

The message of the `ArgumentError` that the report's `main` throws on the fixture
`paths`, or "" if it throws none.
"""
function cmr_refusal(paths::NamedTuple)
    try
        cmr_main(paths)
    catch error
        error isa ArgumentError && return error.msg
        rethrow()
    end
    return ""
end

"""
    cmr_table(directory::AbstractString, name::AbstractString) -> Vector{Dict{String, String}}

The rows of the output CSV `name` of the report run `directory`, by column name, read
with the shared report reader.
"""
cmr_table(directory::AbstractString, name::AbstractString) =
    Base.invokelatest(sandbox_global(shared_sandbox(CMR_SCRIPT), :read_table), joinpath(directory, name))

"""
    cmr_report_runs(root::AbstractString) -> Vector{String}

The report run directories under the results root `root`.
"""
cmr_report_runs(root::AbstractString) = filter(name -> startswith(name, "controller_model_report_"), readdir(root))
