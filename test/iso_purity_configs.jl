# Tests IP4 and CM1 of docs/plans/mpc-official-runs.md (Secs. 3.5, 3.7), and CF1 (the
# optional [feed_node] of experiments/css_cycle.jl, Sec. 2.2): tools/iso_purity_configs.jl
# writes the snapshot of the kept runs it reads and, from tracked files only, the configs of
# item 7a (array C2a), item 5 (B), (C) and the diagnostic pairs. Nothing is simulated;
# everything is written under mktempdir().
using CO2CaptureAdsorptionModels
using Test
using TOML: TOML

@isdefined(call_sandbox) || include("sandbox.jl")

const IC_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
const IC_INPUT = joinpath(IC_REPOSITORY, "tools", "iso_purity_design.toml")
const IC_COMMITTED = joinpath(IC_REPOSITORY, "experiments", "configs", "iso_purity")
const IC_RETUNE = joinpath(IC_REPOSITORY, "experiments", "configs", "nominal_retune.toml")
const IC_DESIGN = joinpath(IC_REPOSITORY, "tools", "mpc_training_design_launch.toml")
const IC_NOMINAL = joinpath(IC_REPOSITORY, "tools", "mpc_nominal_point.toml")
const IC_CM_COMMITTED = joinpath(IC_REPOSITORY, "experiments", "configs", "controller_model")

if !@isdefined(IC_TOOL)
    const IC_TOOL = Module(gensym(:iso_purity_configs))
    Base.include(IC_TOOL, joinpath(IC_REPOSITORY, "tools", "iso_purity_configs.jl"))
end
@isdefined(IC_CELL) || (const IC_CELL = shared_sandbox(joinpath(IC_REPOSITORY, "experiments", "iso_purity_cell.jl")))
@isdefined(IC_CSS) || (const IC_CSS = shared_sandbox(joinpath(IC_REPOSITORY, "experiments", "css_cycle.jl")))

"""
    ic_files(directory::AbstractString) -> Dict{String, Vector{UInt8}}

Every file under `directory`, by path relative to it, with its bytes.
"""
ic_files(directory::AbstractString) =
    Dict(relpath(joinpath(path, name), directory) => read(joinpath(path, name)) for (path, _, names) in walkdir(directory) for name in names)

"""
    ic_generate(input::AbstractString) -> String

The tool's configs of the input file at `input`, written into a new temporary directory;
return it.
"""
function ic_generate(input::AbstractString)
    output = joinpath(mktempdir(), "iso_purity")
    Base.invokelatest(sandbox_global(IC_TOOL, :main), input, output)
    return output
end

"""
    ic_write(path::AbstractString, text::AbstractString) -> String

Write `text` to `path`, making its directory; return `path`.
"""
ic_write(path::AbstractString, text::AbstractString) = (mkpath(dirname(path)); write(path, text); path)

"""
    ic_toml(path::AbstractString, data::AbstractDict) -> String

Write `data` as TOML to `path`, making its directory; return `path`.
"""
ic_toml(path::AbstractString, data::AbstractDict) = ic_write(path, sprint(io -> TOML.print(io, data)))

"""
    ic_run(root::AbstractString, run::AbstractString; dirty::Bool = false, finished::Bool = true) -> String

A synthetic run directory `run` under `root` with a provenance that records `dirty` and,
if `finished`, an end time; return it.
"""
function ic_run(root::AbstractString, run::AbstractString; dirty::Bool = false, finished::Bool = true)
    directory = mkpath(joinpath(root, run))
    provenance = Dict{String, Any}("dirty" => dirty, "start_time" => "t0")
    finished && (provenance["end_time"] = "t1")
    ic_toml(joinpath(directory, "provenance.toml"), provenance)
    return directory
end

"""
    ic_results(input::AbstractDict; frozen_plant::Bool = true, controller::Bool = true, controller_dt::Real = 1.0) -> NamedTuple

A temporary results root with synthetic versions of the four runs the input file names,
and the test values written into them: the purities, the timing rows and the runs.csv rows.
"""
function ic_results(input::AbstractDict; frozen_plant::Bool = true, controller::Bool = true, controller_dt::Real = 1.0)
    root = mktempdir()
    runs = input["runs"]
    retune = TOML.parsefile(IC_RETUNE)
    factor = TOML.parsefile(IC_NOMINAL)["nominal"]["t_ads_factor"]
    css_steady = (frozen::Bool) -> "phase,index,cycle,cycle_change,ministeps,report_steps,converged,iterations,frozen,fallback\n" *
        "history,1,,1.0e-3,,,,,,\nsteady,,0,1.0e-12,10,10,true,5,$frozen,$(frozen ? "converged" : "none")\n"
    # Test values: purities exact in binary; the plant's frozen steady row is its last.
    values = (; controller = 0.875, plant_cycle0 = 0.75, plant_last = 0.890625)
    for (run, n, dt, rows, frozen, wanted) in (
            (runs["controller_run"], input["controller"]["ncells"], controller_dt, [(0, values.controller), (1, 0.5)], false, controller),
            (runs["plant_run"], retune["numerics"]["ncells"], retune["numerics"]["max_dt"], [(0, values.plant_cycle0), (1, 0.5), (2, values.plant_last)], frozen_plant, true),
        )
        wanted || continue
        directory = ic_run(root, run)
        config = Dict{String, Any}(
            "numerics" => Dict{String, Any}("ncells" => n, "max_dt" => dt),
            "departures" => Dict{String, Any}("operating" => Dict{String, Any}("t_ads" => factor)),
        )
        ic_toml(joinpath(directory, "config.toml"), config)
        ic_write(joinpath(directory, "css.csv"), css_steady(frozen))
        ic_write(joinpath(directory, "performance.csv"), "cycle,recovery,purity\n" * join("$c,0.9,$p\n" for (c, p) in rows))
    end
    directory = ic_run(root, runs["timing_run"])
    ic_toml(joinpath(directory, "config.toml"), Dict{String, Any}("case" => Dict{String, Any}("spec" => "haghpanah2013", "parameter_set" => "base")))
    ic_toml(joinpath(directory, "load_timing.toml"), Dict{String, Any}("script_start" => 100.0, "loaded" => 104.0, "built" => 110.0))
    ic_write(
        joinpath(directory, "timing.csv"),
        "index,wall_s,compile_s,recompile_s,gc_s,bytes,ministeps,report_steps,maxrss_bytes\n" *
            "0,40.0,30.0,0.0,0.0,1,1,1,1000000000\n1,1.5,0.5,0.0,0.0,1,1,1,1500000000\n2,1.0,0.0,0.0,0.0,1,1,1,1200000000\n",
    )
    directory = ic_run(root, runs["report_run"])
    ic_toml(joinpath(directory, "config.toml"), Dict{String, Any}("criteria" => Dict{String, Any}("memory_fraction" => 0.75)))
    ic_write(
        joinpath(directory, "runs.csv"),
        "stem,machine,maxrss_bytes,newton_s,cycle_wall_mean_s\n" *
            "a,mac,1000,100.0,4.0\na,cluster,1100,250.0,10.0\nb,mac,1000,,2.0\nb,cluster,900,,6.0\n",
    )
    return (; root, values)
end

@testset "IP4 (a): the configs take the point from tools/mpc_nominal_point.toml and the feed axes, decision box and amplitudes from the launch design [official-runs plan Secs. 2.1, 3.7, question 2 (a)]" begin
    output = ic_generate(IC_INPUT)
    input = TOML.parsefile(IC_INPUT)
    design = TOML.parsefile(IC_DESIGN)
    nominal = TOML.parsefile(IC_NOMINAL)["nominal"]
    retune = TOML.parsefile(IC_RETUNE)
    row = table6_operating(retune["case"]["P_L"])
    t_nom = nominal["t_ads_factor"] * row.t_ads
    feed, offsets = design["feed"], design["decision_offsets"]
    m = feed["margin_sigmas"]
    y_axis = [feed["y_table"][1] - m * feed["sigma_y"]; feed["y_table"]; feed["y_table"][end] + m * feed["sigma_y"]]
    f_axis = [feed["flow_table"][1] - m * feed["sigma_f"]; feed["flow_table"]; feed["flow_table"][end] + m * feed["sigma_f"]]
    @test length(y_axis) == 8 && length(f_axis) == 8
    cells = [name for name in readdir(joinpath(output, "c2a")) if startswith(name, "cell_")]
    @test length(cells) == 8 * 8 * input["cell"]["P_I_levels"]
    nodes = Set{Tuple{Float64, Float64}}()
    P_I = Set{Float64}()
    for name in cells
        config = TOML.parsefile(joinpath(output, "c2a", name))
        push!(nodes, (config["feed_node"]["y_feed"], config["feed_node"]["flow_factor"]))
        push!(P_I, config["departures"]["operating"]["P_I"] * row.P_I)
        @test config["cell"]["t_ads_low"] ≈ t_nom + offsets["t_ads_offset"][1] atol = 1.0e-9
        @test config["cell"]["t_ads_high"] ≈ t_nom + offsets["t_ads_offset"][2] atol = 1.0e-9
        @test config["cell"]["dt_resolution"] == input["cell"]["dt_resolution"]
        @test config["cell"]["target_purity"] == input["cell"]["target_purity"]
        @test config["numerics"]["ncells"] == input["controller"]["ncells"] && config["numerics"]["max_dt"] == first(input["controller"]["max_dt"])
    end
    @test nodes == Set(Iterators.product(y_axis, f_axis))
    levels = range(row.P_I + offsets["P_I_offset"][1], row.P_I + offsets["P_I_offset"][2]; length = input["cell"]["P_I_levels"])
    @test length(P_I) == length(levels) && all(p -> any(l -> isapprox(p, l; rtol = 1.0e-12), levels), P_I)
    # Every cell config passes the cell script's own checks.
    for name in cells[1:9:end]
        @test call_sandbox(IC_CELL, :cell_settings, TOML.parsefile(joinpath(output, "c2a", name))) isa NamedTuple
    end
    # Item 5 (C): the small excitation amplitudes, ± each lever.
    a_t, a_P = first(design["excitation"]["amplitude_t_ads"]), first(design["excitation"]["amplitude_P_I"])
    for model in ("n30", "plant"), (sign, s) in (("plus", 1), ("minus", -1))
        t_config = TOML.parsefile(joinpath(output, "item5", "gain_$(model)_t_ads_$sign.toml"))
        @test t_config["departures"]["operating"]["t_ads"] * row.t_ads ≈ t_nom + s * a_t rtol = 1.0e-12
        P_config = TOML.parsefile(joinpath(output, "item5", "gain_$(model)_P_I_$sign.toml"))
        @test P_config["departures"]["operating"]["P_I"] * row.P_I ≈ row.P_I + s * a_P rtol = 1.0e-12
        @test P_config["departures"]["operating"]["t_ads"] === nominal["t_ads_factor"]
    end
end

@testset "IP4 (b): regeneration is byte-identical, and the committed configs and manifest are what the tool writes from the committed snapshot [official-runs plan Sec. 3.7; PG1/PG2 precedent]" begin
    first_output, second_output = ic_generate(IC_INPUT), ic_generate(IC_INPUT)
    @test ic_files(first_output) == ic_files(second_output)
    @test ic_files(first_output) == ic_files(IC_COMMITTED)
    # An existing output directory is refused.
    @test_throws ArgumentError Base.invokelatest(sandbox_global(IC_TOOL, :main), IC_INPUT, mktempdir())
end

@testset "IP4 (c): the same t_ads_factor as tools/plant_convergence_configs.jl gives from the retune run [official-runs plan Secs. 2.1, 3.7]" begin
    nominal = TOML.parsefile(IC_NOMINAL)
    factor = nominal["nominal"]["t_ads_factor"]
    cm = unique(TOML.parsefile(joinpath(IC_CM_COMMITTED, name))["departures"]["operating"]["t_ads"] for name in readdir(IC_CM_COMMITTED) if name != "batch.toml")
    @test only(cm) === factor
    @test nominal["run_id"] == TOML.parsefile(joinpath(IC_REPOSITORY, "tools", "controller_model_levels.toml"))["retune_run"]
    for name in ("c2a/pair_n30_override.toml", "c2a/pair_n30_departures.toml", "item5/gain_n30_P_I_plus.toml", "item5/gain_plant_P_I_minus.toml")
        @test TOML.parsefile(joinpath(IC_COMMITTED, name))["departures"]["operating"]["t_ads"] === factor
    end
end

@testset "IP4 (d): the snapshot reads question 4 (b)'s target, the walltime basis and the measured member from the named runs, pending without them; the manifest's size follows from it [official-runs plan Secs. 3.5 (A), 4 (amended 2026-12-18), 5, question 4 (b)]" begin
    # The committed input names the Mac measurement run, which the synthetic roots below do
    # not hold: the synthetic snapshots use a copy with no measurement run named.
    input = TOML.parsefile(IC_INPUT)
    input["measurement"] = merge(input["measurement"], Dict{String, Any}("run" => ""))
    pending_input = joinpath(mktempdir(), "design.toml")
    open(io -> TOML.print(io, input), pending_input, "w")
    snapshot = (root::AbstractString) -> call_sandbox(IC_TOOL, :snapshot_inputs, pending_input, root)
    synthetic = ic_results(input)
    s = snapshot(synthetic.root)
    # Closed form: the controller's cycle-0 purity and the plant's last row (frozen steps).
    @test s["bias"]["status"] == "read"
    @test s["bias"]["purity_plant"] == synthetic.values.plant_last
    @test s["bias"]["second_target_purity"] == input["cell"]["target_purity"] + (synthetic.values.controller - synthetic.values.plant_last)
    @test s["timing"]["load_build_s"] == 10.0 && s["timing"]["compile_s"] == 30.5 && s["timing"]["solve_s"] == 12.0
    @test s["timing"]["maxrss_bytes"] == 1500000000
    @test s["timing"]["basis_cycle_s"] == let o = haghpanah2013_parameters().operating
        o.t_press + o.t_ads + o.t_bd + o.t_evac
    end
    @test s["ratio"]["time_ratio"] == 3.0 && s["ratio"]["time_ratio_stem"] == "b" && s["ratio"]["time_ratio_quantity"] == "cycle_wall_mean_s"
    @test s["ratio"]["maxrss_ratio"] == 1.1 && s["ratio"]["memory_fraction"] == 0.75
    # Unfrozen plant: its cycle-0 row.
    @test snapshot(ic_results(input; frozen_plant = false).root)["bias"]["purity_plant"] == synthetic.values.plant_cycle0
    # No controller run: pending.
    pending = snapshot(ic_results(input; controller = false).root)
    @test pending["bias"]["status"] == "pending" && pending["bias"]["second_target_purity"] == "pending"
    # A run at other numerics than the input's is refused, not read.
    @test_throws ArgumentError snapshot(ic_results(input; controller_dt = 0.5).root)
    # The projection of the manifest, in closed form from the snapshot.
    point = call_sandbox(IC_TOOL, :design_point, input)
    size = call_sandbox(IC_TOOL, :projection, input, s, point, 10, 2)
    o = point.row
    n = round(Int, (point.t_box[2] - point.t_box[1]) / input["cell"]["dt_resolution"])
    evaluations = 2 + 2 * ceil(Int, log2(n))
    mac = 10.0 + 30.5 + evaluations * (o.t_press + point.t_box[2] + o.t_bd + o.t_evac) / s["timing"]["basis_cycle_s"] * 12.0
    @test size.evaluations == evaluations
    @test size.walltime_s == ceil(Int, mac * 3.0 * input["cluster"]["safety_factor"])
    # Memory (amended 2026-12-18): the basis peak times the peak ratio over P7, at least the
    # default request; 1.5e9 B × 1.1 / 0.75 is below 4 GiB, so the default applies.
    @test size.memory_bytes == max(input["cluster"]["default_memory_bytes"], 2^20 * ceil(Int, 1500000000 * 1.1 / 0.75 / 2^20))
    @test size.memory_bytes == input["cluster"]["default_memory_bytes"] && !size.measured
    @test s["measurement"]["status"] == "pending" && s["measurement"]["member"] == input["measurement"]["member"]
    # A named measurement run is read: its peak is the basis, 5e9 B × 1.1 / 0.75 above the default.
    measured_root = ic_results(input).root
    directory = ic_run(measured_root, "iso_purity_cell_20261218T200000.000Z_0000000")
    ic_toml(joinpath(directory, "provenance.toml"), Dict{String, Any}("dirty" => false, "end_time" => "t1", "maxrss_bytes" => 5_000_000_000))
    ic_write(joinpath(directory, "config.toml"), "# the member's config\n")
    measured_input = joinpath(mktempdir(), "design.toml")
    open(io -> TOML.print(io, merge(input, Dict{String, Any}("measurement" => merge(input["measurement"], Dict{String, Any}("run" => basename(directory)))))), measured_input, "w")
    m = call_sandbox(IC_TOOL, :snapshot_inputs, measured_input, measured_root)
    @test m["measurement"]["status"] == "read" && m["measurement"]["maxrss_bytes"] == 5_000_000_000
    sized = call_sandbox(IC_TOOL, :projection, input, m, point, 10, 2)
    @test sized.measured && sized.memory_bytes == 2^20 * ceil(Int, 5_000_000_000 * 1.1 / 0.75 / 2^20)
    @test sized.walltime_s == size.walltime_s
    # A named run that is not finished is refused.
    ic_run(measured_root, basename(directory); finished = false)
    @test_throws ArgumentError call_sandbox(IC_TOOL, :snapshot_inputs, measured_input, measured_root)
    # The configs step refuses a measurement run whose config is not the member's as generated.
    bad_inputs = joinpath(mktempdir(), "inputs.toml")
    open(io -> TOML.print(io, merge(TOML.parsefile(joinpath(IC_REPOSITORY, input["inputs"])), Dict{String, Any}("measurement" => m["measurement"]))), bad_inputs, "w")
    bad_input = joinpath(mktempdir(), "design.toml")
    open(io -> TOML.print(io, merge(input, Dict{String, Any}("inputs" => bad_inputs))), bad_input, "w")
    @test_throws ArgumentError ic_generate(bad_input)
    @test size.core_hours_walltime == 10 * size.walltime_s / 3600
    # The committed manifest passes the array-manifest checks and lists every C2a config once.
    array = Module(gensym(:array_manifest))
    Base.include(array, joinpath(IC_REPOSITORY, "experiments", "common", "array_manifest.jl"))
    manifest = TOML.parsefile(joinpath(IC_COMMITTED, "cluster", "iso_purity_c2a.toml"))
    @test call_sandbox(array, :job_resources, manifest) isa NamedTuple
    configs = [m["config"] for m in manifest["members"]]
    @test allunique(configs)
    @test Set(basename.(configs)) == Set(readdir(joinpath(IC_COMMITTED, "c2a")))
end

@testset "CM1: (C)'s configs equal the retune config except the parent question 23 numerics and the perturbation; (B)'s cells carry its model with those numerics, nominal P_I and the decision box [official-runs plan Sec. 3.5]" begin
    retune = TOML.parsefile(IC_RETUNE)
    input = TOML.parsefile(IC_INPUT)
    design = TOML.parsefile(IC_DESIGN)
    factor = TOML.parsefile(IC_NOMINAL)["nominal"]["t_ads_factor"]
    row = table6_operating(retune["case"]["P_L"])
    ratio = retune["numerics"]["first_dt"] / retune["numerics"]["max_dt"]
    controller_dt = first(input["controller"]["max_dt"])
    # The tool's output; IP4 (b) checks that the committed configs are this output.
    generated = ic_generate(IC_INPUT)
    for name in readdir(joinpath(generated, "item5"))
        name == "batch.toml" && continue
        config = TOML.parsefile(joinpath(generated, "item5", name))
        for key in ("seed", "case", "css", "execution")
            @test config[key] == retune[key]
        end
        numerics = config["numerics"]
        @test numerics["nonlinear_tolerance"] == retune["numerics"]["nonlinear_tolerance"]
        @test numerics["keep_step_pattern"] == retune["numerics"]["keep_step_pattern"]
        if occursin("plant", name)
            @test numerics == retune["numerics"]
        else
            @test numerics["ncells"] == input["controller"]["ncells"]
            @test numerics["max_dt"] in input["controller"]["max_dt"]
            @test numerics["first_dt"] ≈ ratio * numerics["max_dt"] rtol = 1.0e-12
        end
        if startswith(name, "gain_")
            @test numerics["max_dt"] == (occursin("plant", name) ? retune["numerics"]["max_dt"] : controller_dt)
            operating = config["departures"]["operating"]
            # The perturbation: exactly one lever changed from the nominal point.
            lever = occursin("t_ads", name) ? "t_ads" : "P_I"
            @test Set(keys(operating)) == (lever == "t_ads" ? Set(["t_ads"]) : Set(["t_ads", "P_I"]))
            lever == "P_I" && @test operating["t_ads"] === factor
            lever == "t_ads" && @test operating["t_ads"] != factor
            @test Set(keys(config)) == Set(["seed", "case", "css", "execution", "numerics", "departures"])
            @test call_sandbox(IC_CSS, :css_cycle_settings, config) isa NamedTuple
        elseif startswith(name, "cell_")
            @test isempty(config["departures"]) && !haskey(config, "feed_node")
            @test config["cell"]["t_ads_low"] ≈ factor * row.t_ads + design["decision_offsets"]["t_ads_offset"][1] atol = 1.0e-9
            @test config["cell"]["t_ads_high"] ≈ factor * row.t_ads + design["decision_offsets"]["t_ads_offset"][2] atol = 1.0e-9
            @test config["cell"]["target_purity"] == input["cell"]["target_purity"] && !haskey(config["cell"], "second_target_purity")
            @test call_sandbox(IC_CELL, :cell_settings, config) isa NamedTuple
        end
    end
    @test Set(TOML.parsefile(joinpath(generated, "item5", "cell_n30_dt$(round(Int, 1 / dt)).toml"))["numerics"]["max_dt"] for dt in input["controller"]["max_dt"]) ==
        Set(input["controller"]["max_dt"])
    batch = TOML.parsefile(joinpath(generated, "item5", "batch.toml"))
    members = only(batch["phases"])["members"]
    @test Set(basename(m["config"]) for m in members) == Set(n for n in readdir(joinpath(generated, "item5")) if n != "batch.toml")
end

@testset "CF1: css_cycle.jl's optional [feed_node]: absent gives the design feed, present gives the node, and a v_feed or y_feed departure beside it is refused; the diagnostic pairs differ only in how the flow is changed [official-runs plan Sec. 2.2]" begin
    feed = (config::AbstractDict) -> begin
        p0 = call_sandbox(IC_CSS, :case_parameters, config)
        changes = call_sandbox(IC_CSS, :config_departures, config)
        p, _ = apply_departures(p0, changes)
        call_sandbox(IC_CSS, :css_cycle_feed, config, p, changes)
    end
    smoke = TOML.parsefile(joinpath(IC_REPOSITORY, "experiments", "configs", "css_cycle_smoke.toml"))
    @test feed(smoke) === nothing
    for prefix in ("c2a/pair_n30", "item5/pair_plant")
        override = TOML.parsefile(joinpath(IC_COMMITTED, "$(prefix)_override.toml"))
        departure = TOML.parsefile(joinpath(IC_COMMITTED, "$(prefix)_departures.toml"))
        node = feed(override)
        p = haghpanah2013_parameters(table6_operating(override["case"]["P_L"]))
        @test node == FeedInput(p.operating.y_feed, override["feed_node"]["flow_factor"] * p.operating.v_feed)
        @test feed(departure) === nothing
        @test departure["departures"]["operating"]["v_feed"] == override["feed_node"]["flow_factor"]
        @test override["feed_node"]["flow_factor"] == minimum(
            TOML.parsefile(joinpath(IC_COMMITTED, "c2a", name))["feed_node"]["flow_factor"] for name in readdir(joinpath(IC_COMMITTED, "c2a")) if startswith(name, "cell_")
        )
        @test delete!(copy(override), "feed_node") == delete!(merge(copy(departure), Dict("departures" => override["departures"])), "feed_node")
        @test call_sandbox(IC_CSS, :css_cycle_settings, override) isa NamedTuple
        for field in ("v_feed", "y_feed")
            bad = deepcopy(override)
            bad["departures"]["operating"][field] = 0.9
            error = try
                feed(bad)
                nothing
            catch e
                e
            end
            @test error isa ArgumentError && occursin("operating.$field", error.msg)
        end
    end
end
