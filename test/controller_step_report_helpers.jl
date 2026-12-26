# Fixtures of the controller-step report tests (test/controller_step_report.jl, SG4-SG10):
# a throwaway git repository holding synthetic tracked inputs (the step design, phase B's
# design, the iso-purity design, the launch design, the nominal-point snapshot, the retune
# config and the committed step batch), and a results root with the four batches, the 30
# css_cycle runs and the kept item 5 report that experiments/configs/controller_step_report_smoke.toml
# names, all under directories the caller makes with mktempdir(). The fixture is a `Dict`
# the test edits before `csr_write!` writes it, so that each test changes one thing.
#
# A run's `"drop"` entry lists provenance keys left out (a run that did not finish).
# Every run's steady values come from a centre c, a slope g per lever and an offset e per
# lever (`csr_values`): x_centre = c, x_plus = c + g h + e, x_minus = c - g h + e, so that
# the central difference is g, the one-sided ones g + e/h and g - e/h, and the resolution
# |e|/h (`csr_gain`). Every value is dyadic, so all of these are exact in floating point.
# Holds no test sets.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: table6_operating
using Dates: Dates, DateTime, Second
using SHA: sha256
using TOML

@isdefined(ri_write_toml) || include("report_inputs_helpers.jl")
@isdefined(test_repository) || include("runs_helpers.jl")
@isdefined(shared_sandbox) || include("sandbox.jl")

if !@isdefined(CSR_SCRIPT)
    const CSR_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "controller_step_report.jl")
    const CSR_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "controller_step_report_smoke.toml")
    const CSR_COMMITS = Dict(
        "step" => "5e1ec70000000000000000000000000000000000", "plant" => "33efce4000000000000000000000000000000000",
        "item5" => "d7ae9fc000000000000000000000000000000000", "equal_decisions" => "c0acde2000000000000000000000000000000000",
    )
    const CSR_COLUMNS = ("purity", "recovery", "E_T_J_per_kg", "productivity_mol_m3_s")
    const CSR_QUANTITIES = ("Pu", "Re", "E_T", "productivity")
    const CSR_SLOTS = ("centre", "t_ads_plus", "t_ads_minus", "P_I_plus", "P_I_minus")
    const CSR_LEVERS = ("t_ads", "P_I")
    # (key of the config's [steps] table, max_dt in s), coarse to fine.
    const CSR_STEPS = (("dt1", 1.0), ("dt2", 0.5), ("dt4", 0.25), ("dt8", 0.125))
    const CSR_CONFIRM_CYCLES = 3
    const CSR_TIMING_LABEL = "one Mocca call per cycle on Mocca's own schedule: a lower bound on the closed-loop controller cycle, which segments the cycle and builds a simulator per call"
end

"""
    csr_parameters(i::Integer) -> Dict{String, Any}

The value parameters of model `i` (1 to 4 the steps, 5 the plant): its centre `c`, and per
lever the slope `g` (unit per s or per Pa) and the offset `e` of both ± runs, a quarter of
g h, so that every gain is resolved (resolution |g|/4) with the sign of g. Pu, Re, E_T and
productivity rise with t_ads; Pu and productivity fall and Re and E_T rise with P_I.
"""
function csr_parameters(i::Integer)
    c = (0.75 + i / 64, 0.5 + i / 64, 1.5e6 + 1024 * i, 0.5 + i / 128)
    g = Dict("t_ads" => (2.0^-6, 2.0^-5, 2.0^10, 2.0^-7), "P_I" => (-2.0^-16, 2.0^-16, 2.0^-2, -2.0^-17))
    h = Dict("t_ads" => 2.0, "P_I" => 2048.0)
    e = Dict(lever => g[lever] .* h[lever] ./ 4 for lever in CSR_LEVERS)
    return Dict{String, Any}("c" => c, "g" => g, "e" => e)
end

"""
    csr_values(parameters::AbstractDict, slot::AbstractString, h::AbstractDict) -> NTuple{4, Float64}

The steady values of the run in `slot` (`"centre"`, `"t_ads_plus"`, ...) of a model with
`parameters` (`csr_parameters`), at the amplitudes `h` (by lever, s or Pa).
"""
function csr_values(parameters::AbstractDict, slot::AbstractString, h::AbstractDict)
    c = parameters["c"]
    slot == "centre" && return c
    lever = startswith(slot, "t_ads") ? "t_ads" : "P_I"
    s = endswith(slot, "plus") ? 1 : -1
    return c .+ s .* parameters["g"][lever] .* h[lever] .+ parameters["e"][lever]
end

"""
    csr_gain(parameters::AbstractDict, lever::AbstractString, q::Integer, h::Real) -> NamedTuple

The closed forms of the gain of quantity `q` (1 to 4) in `lever` of a model with
`parameters`, at the amplitude `h`: central g, forward g + e/h, backward g - e/h,
resolution |e|/h, resolved |g| > |e|/h.
"""
function csr_gain(parameters::AbstractDict, lever::AbstractString, q::Integer, h::Real)
    g, e = parameters["g"][lever][q], parameters["e"][lever][q]
    return (; central = g, forward = g + e / h, backward = g - e / h, resolution = abs(e) / h, resolved = abs(g) > abs(e) / h)
end

"""
    csr_set!(parameters::AbstractDict, key::AbstractString, lever::AbstractString, q::Integer, value::Real) -> Dict{String, Any}

Set entry `q` of the `key` (`"g"` or `"e"`) tuple of `lever` in `parameters`; return them.
"""
function csr_set!(parameters::AbstractDict, key::AbstractString, lever::AbstractString, q::Integer, value::Real)
    old = parameters[key][lever]
    parameters[key][lever] = ntuple(k -> k == q ? Float64(value) : old[k], 4)
    return parameters
end

"""
    csr_slope!(parameters::AbstractDict, lever::AbstractString, q::Integer, g::Real, h::Real) -> Dict{String, Any}

Set the slope of quantity `q` in `lever` of `parameters` to `g` and its offset to g h / 4
(a resolved gain of sign g at the amplitude `h`); return them.
"""
function csr_slope!(parameters::AbstractDict, lever::AbstractString, q::Integer, g::Real, h::Real)
    csr_set!(parameters, "g", lever, q, g)
    return csr_set!(parameters, "e", lever, q, g * h / 4)
end

"""
    csr_spec() -> Dict{String, Any}

The default fixture, read from the smoke config: tracked inputs with dyadic amplitudes,
and runs whose gains agree in sign between every step and the plant and are all resolved.
`values` holds the parameters of `dt1` to `dt8`, `plant`, `item5` (item 5's 1 s ± runs)
and `item5_centre` (its 1 s centre), the last two equal to `dt1`'s; each step run's
`timing` is its index j (1 to 20), plus 16 for each step's last slot.
"""
function csr_spec()
    config = TOML.parsefile(CSR_SMOKE)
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
        "css" => Dict{String, Any}("method" => "newton", "tol" => 1.0e-9, "confirm_cycles" => CSR_CONFIRM_CYCLES),
        "execution" => Dict{String, Any}("julia_threads" => 1, "blas_threads" => 1),
        "departures" => Dict{String, Any}(),
    )
    controller = Dict{String, Any}(
        "controller" => Dict{String, Any}(
            "numerics" => Dict{String, Any}(
                "ncells" => 30, "max_dt" => 1.0, "first_dt" => 0.05, "min_dt" => 0.015625, "nonlinear_tolerance" => 1.0e-6,
                "simulator" => "fresh",
            ),
        ),
    )
    iso_design = Dict{String, Any}(
        "controller" => Dict{String, Any}("ncells" => 30, "max_dt" => [1.0, 0.5, 0.25]),
        "cell" => Dict{String, Any}("dt_resolution" => 0.0625, "target_purity" => 0.875, "P_I_levels" => 9),
    )
    inputs = config["inputs"]
    step_design = Dict{String, Any}(
        "steps" => [dt for (_, dt) in CSR_STEPS], "controller_design" => inputs["controller_design"],
        "iso_purity_design" => inputs["iso_purity_design"], "config_dir" => "experiments/configs/controller_step",
        "batch" => Dict{String, Any}("concurrency" => 1),
    )
    row = table6_operating(retune["case"]["P_L"])
    factor = 0.875
    t_nom = factor * row.t_ads
    h_t, h_P = design["excitation"]["amplitude_t_ads"][1], design["excitation"]["amplitude_P_I"][1]
    nominal = Dict{String, Any}(
        "run_id" => "nominal_retune_csr_smoke",
        "nominal" => Dict{String, Any}(
            "t_ads_factor" => factor,
            "departures" => [Dict{String, Any}("factor" => factor, "input" => "operating.t_ads", "spec_value" => row.t_ads)],
        ),
    )
    first_dt = controller["controller"]["numerics"]["first_dt"]
    model = (ncells::Integer, max_dt::Real, first::Real) -> Dict{String, Any}(
        "seed" => retune["seed"], "case" => deepcopy(retune["case"]), "css" => deepcopy(retune["css"]),
        "execution" => deepcopy(retune["execution"]),
        "numerics" => merge(deepcopy(retune["numerics"]), Dict{String, Any}("ncells" => ncells, "max_dt" => max_dt, "first_dt" => first)),
    )
    departures = (slot::AbstractString) -> begin
        slot == "centre" && return Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => factor))
        s = endswith(slot, "plus") ? 1 : -1
        startswith(slot, "t_ads") && return Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => (t_nom + s * h_t) / row.t_ads))
        return Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => factor, "P_I" => (row.P_I + s * h_P) / row.P_I))
    end
    with = (m::AbstractDict, slot::AbstractString) -> merge(m, Dict{String, Any}("departures" => departures(slot)))
    css_run = (batch::AbstractString, id::AbstractString, run_config::AbstractDict, values::AbstractString, slot::AbstractString) -> Dict{String, Any}(
        "batch" => batch, "id" => id, "config" => run_config, "values" => values, "slot" => slot, "frozen" => "false",
        "converged" => "true", "fallback" => "none", "provenance" => Dict{String, Any}(), "member" => Dict{String, Any}(),
        "timing" => 0,
    )
    runs = Dict{String, Any}()
    j = 0
    for (key, dt) in CSR_STEPS, slot in CSR_SLOTS
        j += 1
        label = config["steps"][key][slot]
        run = css_run("step", "css_cycle_20261228T0900$(lpad(j, 2, '0')).000Z_5e1ec70", with(model(30, dt, first_dt), slot), key, slot)
        # The last slot's run is each step's outlier (j + 16), so its median and mean differ.
        run["timing"] = slot == last(CSR_SLOTS) ? j + 16 : j
        runs[label] = run
    end
    plant_model = model(retune["numerics"]["ncells"], retune["numerics"]["max_dt"], retune["numerics"]["first_dt"])
    for (k, slot) in enumerate(CSR_SLOTS)
        label = config["plant"][slot]
        batch = slot == "centre" ? "plant" : "item5"
        runs[label] = css_run(batch, "css_cycle_20261215T1500$(lpad(k, 2, '0')).000Z_plant", with(plant_model, slot), "plant", slot)
    end
    item5_dt = 1.0 * retune["numerics"]["first_dt"] / retune["numerics"]["max_dt"]
    for (k, slot) in enumerate(CSR_SLOTS)
        label = config["identity"][slot]
        batch = slot == "centre" ? "equal_decisions" : "item5"
        values = slot == "centre" ? "item5_centre" : "item5"
        runs[label] = css_run(batch, "css_cycle_20261216T1500$(lpad(k, 2, '0')).000Z_item5", with(model(30, 1.0, item5_dt), slot), values, slot)
    end
    values = Dict{String, Any}(key => csr_parameters(i) for (i, (key, _)) in enumerate(CSR_STEPS))
    values["plant"] = csr_parameters(5)
    values["item5"] = csr_parameters(1)
    values["item5_centre"] = csr_parameters(1)
    return Dict{String, Any}(
        "config" => config, "design" => design, "retune_config" => retune, "controller" => controller, "iso_design" => iso_design,
        "step_design" => step_design, "nominal" => nominal, "runs" => runs, "values" => values, "batches" => Dict{String, Any}(),
        "committed_batch" => Dict{String, Any}(), "kept_provenance" => Dict{String, Any}(),
        "point" => (; row, factor, t_nom, h_t, h_P, first_dt, h = Dict("t_ads" => h_t, "P_I" => h_P)),
    )
end

"""
    csr_timing(j::Integer) -> NamedTuple

The timing written into step run `j` (its `timing` index), in s: run time 64 + j; load and build
10.5; row 0 wall 32 + j with compile 16, ministeps 100 j; rows 1 to C (Newton's steps)
walls (0.75, 0.25, 0.5) + j/64, row 1 with compile 0.125; rows C + 1 to 2C (scheduled)
walls (2.0, 0.5, 1.0) j/16, whose median (1.0 j/16) differs from their mean;
ministeps 50 j on Newton's steps and (40 j, 42 j, 41 j) on the scheduled ones; peak
memory 2^30 + j bytes.
"""
function csr_timing(j::Integer)
    return (;
        run_s = 64.0 + j, load_build_s = 10.5, row0_wall = 32.0 + j, row0_compile = 16.0, row0_ministeps = 100 * j,
        newton_walls = (0.75, 0.25, 0.5) .+ j / 64, newton_compile = 0.125, newton_ministeps = 50 * j,
        scheduled_walls = (2.0, 0.5, 1.0) .* (j / 16), scheduled_ministeps = (40 * j, 42 * j, 41 * j), maxrss = 2^30 + j,
    )
end

"""
    csr_newton(directory::AbstractString, values::NTuple{4, Float64}, frozen::AbstractString, converged::AbstractString, fallback::AbstractString) -> Nothing

Write performance.csv (cycle 0 with `values`, cycle 1 with values times 2) and css.csv
with one `steady` row carrying `frozen`, `converged` and `fallback`, into `directory`.
"""
function csr_newton(
        directory::AbstractString, values::NTuple{4, Float64}, frozen::AbstractString, converged::AbstractString, fallback::AbstractString,
    )
    mkpath(directory)
    line = (c::Integer, v::Tuple) -> join([string(c); [repr(x) for x in v]], ",") * "\n"
    write(joinpath(directory, "performance.csv"), "cycle," * join(CSR_COLUMNS, ",") * "\n" * line(0, values) * line(1, 2 .* values))
    write(
        joinpath(directory, "css.csv"),
        "phase,index,cycle,cycle_change,ministeps,report_steps,converged,iterations,frozen,fallback\n" *
            "history,1,,0.5,,,,,,\nsteady,,0,1.0e-10,100,100,$converged,7,$frozen,$fallback\n",
    )
    return nothing
end

"""
    csr_timing_files(directory::AbstractString, j::Integer) -> Nothing

Write timing.csv and load_timing.toml of step run `j` (`csr_timing`) into `directory`.
"""
function csr_timing_files(directory::AbstractString, j::Integer)
    t = csr_timing(j)
    rows = ["0,$(t.row0_wall),$(t.row0_compile),0.0,0.0,1,$(t.row0_ministeps),100,$(t.maxrss)"]
    for (k, wall) in enumerate(t.newton_walls)
        push!(rows, "$k,$wall,$(k == 1 ? t.newton_compile : 0.0),0.0,0.0,1,$(t.newton_ministeps),100,$(t.maxrss)")
    end
    for (k, (wall, ministeps)) in enumerate(zip(t.scheduled_walls, t.scheduled_ministeps))
        push!(rows, "$(CSR_CONFIRM_CYCLES + k),$wall,0.0,0.0,0.0,1,$ministeps,100,$(t.maxrss)")
    end
    write(joinpath(directory, "timing.csv"), "index,wall_s,compile_s,recompile_s,gc_s,bytes,ministeps,report_steps,maxrss_bytes\n" * join(rows .* "\n"))
    ri_write_toml(joinpath(directory, "load_timing.toml"), Dict{String, Any}("script_start" => 1000.0, "loaded" => 1004.0, "built" => 1010.5))
    return nothing
end

"""
    csr_record_time(time::DateTime) -> String

`time` in the provenance format of src/runs.jl.
"""
csr_record_time(time::DateTime) = Dates.format(time, Dates.dateformat"yyyy-mm-dd\THH:MM:SS.sss\Z")

"""
    csr_write!(spec::AbstractDict, directory::AbstractString) -> NamedTuple{(:root, :repository, :config)}

Write the fixture `spec` (`csr_spec`, possibly edited) under `directory`: the results
root `directory/results` with the four batches (then `spec["batches"]`'s edits to each
batch.toml) and every run, and the kept item 5 report with its gains.csv from the closed
forms of `item5` and `plant` (its centre values from `item5_centre` and `plant`); the repository `directory/repository` with the tracked
inputs and the committed step batch (then `spec["committed_batch"]`'s edits); and the
config `directory/config.toml`. Returns the three paths.
"""
function csr_write!(spec::AbstractDict, directory::AbstractString)
    config = spec["config"]
    point = spec["point"]
    root = mkpath(joinpath(directory, "results"))
    config_dir = spec["step_design"]["config_dir"]
    members = Dict{String, Vector{Dict{String, Any}}}(k => Dict{String, Any}[] for k in keys(CSR_COMMITS))
    for (label, run) in spec["runs"]
        batch_id = config["batches"][run["batch"]]
        provenance = ri_provenance(label; commit = CSR_COMMITS[run["batch"]], batch = batch_id)
        j = run["timing"]
        if j > 0
            start = DateTime(2026, 12, 28, 9, 0, 0)
            provenance["start_time"] = csr_record_time(start)
            provenance["end_time"] = csr_record_time(start + Second(round(Int, csr_timing(j).run_s)))
            provenance["maxrss_bytes"] = csr_timing(j).maxrss
        end
        provenance = merge(provenance, run["provenance"])
        foreach(key -> delete!(provenance, key), get(run, "drop", String[]))
        directory_run = ri_run(root, run["id"], provenance)
        ri_write_toml(joinpath(directory_run, "config.toml"), run["config"])
        csr_newton(directory_run, csr_values(spec["values"][run["values"]], run["slot"], point.h), run["frozen"], run["converged"], run["fallback"])
        j > 0 && csr_timing_files(directory_run, j)
        member = ri_launcher_member(label, run["id"])
        if run["batch"] == "step"
            member["script"] = "experiments/css_cycle.jl"
            member["config"] = "$config_dir/$(replace(label, "-r1" => "")).toml"
        end
        push!(members[run["batch"]], merge(member, run["member"]))
    end
    for (key, list) in members
        batch_id = config["batches"][key]
        ri_launcher_batch(root, batch_id, sort(list; by = m -> m["label"]); commit = CSR_COMMITS[key])
        edits = get(spec["batches"], key, nothing)
        edits === nothing || ri_write_toml(joinpath(root, batch_id, "batch.toml"), merge(TOML.parsefile(joinpath(root, batch_id, "batch.toml")), edits))
    end
    kept = ri_run(
        root, config["identity"]["kept_report"],
        merge(ri_provenance(""; commit = "aa9e9dc000000000000000000000000000000000"), spec["kept_provenance"]),
    )
    header = "model,ncells,max_dt_s,lever,quantity,value_minus,value_centre,value_plus,central,forward,backward,resolution,resolved,status\n"
    lines = String[]
    for (model, values, centre, ncells, max_dt) in (("n30", "item5", "item5_centre", 30, 1.0), ("plant", "plant", "plant", 40, 0.125)), lever in CSR_LEVERS
        parameters = spec["values"][values]
        x = (csr_values(parameters, "$(lever)_minus", point.h), spec["values"][centre]["c"], csr_values(parameters, "$(lever)_plus", point.h))
        for (q, name) in enumerate(CSR_QUANTITIES)
            g = csr_gain(parameters, lever, q, point.h[lever])
            fields = Any[model, ncells, max_dt, lever, name, x[1][q], x[2][q], x[3][q], g.central, g.forward, g.backward, g.resolution, g.resolved, "evaluated"]
            push!(lines, join(string.(fields), ",") * "\n")
        end
    end
    write(joinpath(kept, "gains.csv"), header * join(lines))
    write(joinpath(kept, "decoy.csv"), "unused\n")

    repository = test_repository(mkpath(joinpath(directory, "repository")))
    inputs = config["inputs"]
    ri_write_toml(joinpath(repository, inputs["step_design"]), spec["step_design"])
    ri_write_toml(joinpath(repository, inputs["controller_design"]), spec["controller"])
    ri_write_toml(joinpath(repository, inputs["iso_purity_design"]), spec["iso_design"])
    ri_write_toml(joinpath(repository, inputs["design"]), spec["design"])
    ri_write_toml(joinpath(repository, inputs["nominal_point"]), spec["nominal"])
    ri_write_toml(joinpath(repository, inputs["retune_config"]), spec["retune_config"])
    committed = Dict{String, Any}(
        "prepare" => true, "seed" => 1,
        "phases" => [
            Dict{String, Any}(
                "concurrency" => spec["step_design"]["batch"]["concurrency"],
                "members" => [
                    Dict{String, Any}("script" => "experiments/css_cycle.jl", "config" => "$config_dir/$(replace(config["steps"][key][slot], "-r1" => "")).toml", "replicates" => 1)
                        for (key, _) in CSR_STEPS for slot in CSR_SLOTS
                ],
            ),
        ],
    )
    ri_write_toml(joinpath(repository, config_dir, "batch.toml"), merge(committed, spec["committed_batch"]))
    test_git(repository, ["add", "."])
    test_git(repository, ["commit", "-q", "-m", "inputs"])
    config_path = ri_write_toml(joinpath(directory, "config.toml"), config)
    return (; root, repository, config = config_path)
end

"""
    csr_main(paths::NamedTuple; output_root::Union{AbstractString, Nothing} = nothing, start_time::Union{DateTime, Nothing} = nothing) -> String

Run the report's `main` on the fixture `paths` (`csr_write!`) with the isolated git
environment of the run tests, writing into `output_root` (the fixture's results root when
`nothing`) with the injected `start_time` if given, and return the run directory.
"""
function csr_main(
        paths::NamedTuple; output_root::Union{AbstractString, Nothing} = nothing, start_time::Union{DateTime, Nothing} = nothing,
    )
    main = sandbox_global(shared_sandbox(CSR_SCRIPT), :main)
    root = output_root === nothing ? paths.root : output_root
    return withenv(() -> Base.invokelatest(main, paths.config; root, repository = paths.repository, start_time), TEST_GIT_ENV...)
end

"""
    csr_refusal(paths::NamedTuple) -> String

The message of the `ArgumentError` that the report's `main` throws on the fixture
`paths`, or "" if it throws none.
"""
function csr_refusal(paths::NamedTuple)
    try
        csr_main(paths)
    catch error
        error isa ArgumentError && return error.msg
        rethrow()
    end
    return ""
end

"""
    csr_table(directory::AbstractString, name::AbstractString) -> Vector{Dict{String, String}}

The rows of the output CSV `name` of the report run `directory`, by column name, read
with the shared report reader (experiments/common/report_inputs.jl).
"""
function csr_table(directory::AbstractString, name::AbstractString)
    reader = shared_sandbox(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "common", "report_inputs.jl"))
    return Base.invokelatest(sandbox_global(reader, :read_table), joinpath(directory, name))
end

"""
    csr_report_runs(root::AbstractString) -> Vector{String}

The report run directories under the results root `root`.
"""
csr_report_runs(root::AbstractString) = filter(name -> startswith(name, "controller_step_report_"), readdir(root))

"""
    csr_rows(rows::AbstractVector{<:AbstractDict}, pairs::Pair...) -> Vector

The `rows` whose columns equal every `column => value` of `pairs`.
"""
csr_rows(rows::AbstractVector{<:AbstractDict}, pairs::Pair...) = filter(r -> all(r[first(p)] == last(p) for p in pairs), rows)
