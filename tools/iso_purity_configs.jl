# Config tool of the iso-purity cells (docs/plans/mpc-official-runs.md, Secs. 2.2, 2.4,
# 3.5 (B), (C), 3.7, 4), in two steps:
#
# 1. `snapshot` reads the kept runs named in the input file's [runs] under a results root
#    and writes the tracked snapshot `inputs` (tools/iso_purity_inputs.toml) with the SHA-256
#    of every file read: question 4 (b)'s second purity target 0.90 + (Pu_30 - Pu_plant) at
#    the nominal decisions from item 5 (A)'s runs ("pending" if either run is missing or
#    unfinished, Sec. 5), and the walltime basis of array C2a (Sec. 4). The cluster has no
#    results/, and the tests regenerate the configs from the snapshot alone.
# 2. `configs` writes, into an absent directory (experiments/configs/iso_purity), from the
#    input file, the launch design, the nominal-point snapshot it names, the retune config
#    and the snapshot of step 1: `c2a/` (one experiments/iso_purity_cell.jl config per 7a
#    node and P_I level, and the N = 30 diagnostic pair of Sec. 2.2 as css_cycle configs),
#    `cluster/iso_purity_c2a.toml` (the array manifest with its projected walltime, memory
#    and core-hours), and `item5/` (the cells of item 5 (B), the gain configs of (C), the
#    plant's diagnostic pair, and the Mac launcher batch).
#
# Generated files, never edited by hand:
#     julia --project tools/iso_purity_configs.jl snapshot tools/iso_purity_design.toml results
#     julia --project tools/iso_purity_configs.jl configs tools/iso_purity_design.toml experiments/configs/iso_purity
using CO2CaptureAdsorptionModels: CO2CaptureAdsorptionModels, haghpanah2013_parameters, table6_operating
using SHA: sha256
using TOML: TOML

# The bisection's grid and evaluation bound, loaded without a package.
# Base.include: the tests include this file into a bare Module(), which has no `include`.
const CHAIN = Module(:IsoPurityChain)
Base.include(CHAIN, joinpath(@__DIR__, "..", "experiments", "common", "iso_purity.jl"))

const REPOSITORY = normpath(joinpath(@__DIR__, ".."))
const CELL_SCRIPT = "experiments/iso_purity_cell.jl"
const CSS_SCRIPT = "experiments/css_cycle.jl"
const MIB_BYTES = 2^20

"""
    repository_file(name::AbstractString) -> String

The path of `name`, relative to the repository root unless absolute.
"""
repository_file(name::AbstractString) = isabspath(name) ? name : joinpath(REPOSITORY, name)

"""
    file_sha256(path::AbstractString) -> String

The SHA-256 of the file at `path`, in hexadecimal.
"""
file_sha256(path::AbstractString) = bytes2hex(open(sha256, path))

"""
    csv_table(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the comma-separated file at `path`, each by column name, as text.
"""
function csv_table(path::AbstractString)
    lines = filter(!isempty, readlines(path))
    header = split(first(lines), ',')
    return [Dict(String(name) => String(field) for (name, field) in zip(header, split(line, ','))) for line in lines[2:end]]
end

"""
    run_file(results::AbstractString, run::AbstractString, name::AbstractString) -> String

The path of the file `name` of the run `run` under the results root `results`, or an
`ArgumentError` naming it if it does not exist.
"""
function run_file(results::AbstractString, run::AbstractString, name::AbstractString)
    path = joinpath(results, run, name)
    isfile(path) || throw(ArgumentError("$path does not exist"))
    return path
end

"""
    finished_clean(results::AbstractString, run::AbstractString) -> Bool

Whether the run `run` exists under `results` with a provenance that records an
`end_time` and a clean tree (`dirty = false`).
"""
function finished_clean(results::AbstractString, run::AbstractString)
    path = joinpath(results, run, "provenance.toml")
    isfile(path) || return false
    provenance = TOML.parsefile(path)
    return haskey(provenance, "end_time") && get(provenance, "dirty", nothing) === false
end

"""
    steady_purity(results::AbstractString, run::AbstractString) -> NamedTuple

The steady-state purity (1) of the Newton route run `run` under `results`: the row of
cycle 0 of its performance.csv, or its last row if the `steady` row of its css.csv
records frozen steps (as experiments/nominal_retune.jl's `performance_row`), with the
run's config and the SHA-256 of the two files read.
"""
function steady_purity(results::AbstractString, run::AbstractString)
    css_path = run_file(results, run, "css.csv")
    performance_path = run_file(results, run, "performance.csv")
    steady = only(row for row in csv_table(css_path) if row["phase"] == "steady")
    frozen = steady["frozen"] == "true"
    rows = csv_table(performance_path)
    row = frozen ? last(rows) : only(r for r in rows if r["cycle"] == "0")
    return (;
        purity = parse(Float64, row["purity"]), frozen, config = TOML.parsefile(run_file(results, run, "config.toml")),
        performance_sha256 = file_sha256(performance_path), css_sha256 = file_sha256(css_path),
    )
end

"""
    check_bias_run(config::AbstractDict, run::AbstractString, ncells::Integer, max_dt::Real, factor::Real) -> Nothing

Refuse, naming the run, a config whose `[numerics]` is not at `ncells` and `max_dt` (s)
or whose only departure is not `operating.t_ads` by the nominal `factor` (1).
"""
function check_bias_run(config::AbstractDict, run::AbstractString, ncells::Integer, max_dt::Real, factor::Real)
    numerics = config["numerics"]
    (numerics["ncells"] == ncells && numerics["max_dt"] == max_dt) || throw(
        ArgumentError("the run $run is at ncells = $(numerics["ncells"]), max_dt = $(numerics["max_dt"]) s, not $ncells, $max_dt s")
    )
    config["departures"] == Dict("operating" => Dict("t_ads" => factor)) ||
        throw(ArgumentError("the run $run has departures $(config["departures"]), not operating.t_ads = $factor (1), the nominal point"))
    return nothing
end

"""
    run_case_parameters(config::AbstractDict, run::AbstractString) -> CO2CaptureAdsorptionModels.Haghpanah2013Parameters

The parameters of a run config's `[case]` (`"base"`, or `"table6"` at `P_L` in Pa), which
must have no departures; an `ArgumentError` naming the run otherwise.
"""
function run_case_parameters(config::AbstractDict, run::AbstractString)
    isempty(get(config, "departures", Dict{String, Any}())) || throw(ArgumentError("the run $run has departures; the basis needs none"))
    case = config["case"]
    case["parameter_set"] == "base" && return haghpanah2013_parameters()
    case["parameter_set"] == "table6" && return haghpanah2013_parameters(table6_operating(case["P_L"]))
    throw(ArgumentError("the run $run has parameter_set $(repr(case["parameter_set"]))"))
end

"""
    cycle_duration(o::CO2CaptureAdsorptionModels.OperatingParameters) -> Real

The duration of one cycle, t_press + t_ads + t_bd + t_evac (s).
"""
cycle_duration(o::CO2CaptureAdsorptionModels.OperatingParameters) = o.t_press + o.t_ads + o.t_bd + o.t_evac

"""
    machine_ratios(path::AbstractString) -> NamedTuple

From a training report's runs.csv at `path` (`machine` `mac` and `cluster` rows per
`stem`), the largest cluster/Mac ratio over stems of `newton_s` and `cycle_wall_mean_s`
(`time_ratio`, with the stem and quantity it comes from; empty values are skipped) and of
`maxrss_bytes` (`maxrss_ratio`), all 1 (MPC plan Sec. 2.13; official-runs plan Sec. 4).
"""
function machine_ratios(path::AbstractString)
    rows = csv_table(path)
    best = (; time_ratio = 0.0, time_ratio_stem = "", time_ratio_quantity = "")
    maxrss_ratio = 0.0
    for stem in unique(row["stem"] for row in rows)
        mac = only(r for r in rows if r["stem"] == stem && r["machine"] == "mac")
        cluster = only(r for r in rows if r["stem"] == stem && r["machine"] == "cluster")
        for quantity in ("newton_s", "cycle_wall_mean_s")
            (isempty(mac[quantity]) || isempty(cluster[quantity])) && continue
            ratio = parse(Float64, cluster[quantity]) / parse(Float64, mac[quantity])
            ratio > best.time_ratio && (best = (; time_ratio = ratio, time_ratio_stem = stem, time_ratio_quantity = quantity))
        end
        maxrss_ratio = max(maxrss_ratio, parse(Float64, cluster["maxrss_bytes"]) / parse(Float64, mac["maxrss_bytes"]))
    end
    best.time_ratio > 0 || throw(ArgumentError("$path: no stem with newton_s or cycle_wall_mean_s on both machines"))
    return (; best..., maxrss_ratio)
end

"""
    snapshot_inputs(input_path::AbstractString, results::AbstractString) -> Dict{String, Any}

The snapshot of the runs of the input file at `input_path` under the results root
`results` (see the file header): `[bias]` (question 4 (b)), `[timing]` (the Mac basis of
one N = 30 Newton route: load and build time, compile time and solve time without
compilation, in s, the peak memory in bytes and the basis cycle's duration in s) and
`[ratio]` (`machine_ratios` and P7's `memory_fraction` of the report's config) and
`[measurement]` (the measured C2a member and, once its run is named, that run's peak memory
in bytes and the SHA-256 of its config; otherwise `"pending"`). The bias is `"pending"` if
either run is absent or unfinished; the timing and report runs, and a named measurement
run, are required.
"""
function snapshot_inputs(input_path::AbstractString, results::AbstractString)
    input = TOML.parsefile(input_path)
    runs = input["runs"]
    retune = TOML.parsefile(repository_file(input["retune_config"]))
    factor = nominal_factor(input)
    target = input["cell"]["target_purity"]
    controller, plant = runs["controller_run"], runs["plant_run"]
    bias = Dict{String, Any}("controller_run" => controller, "plant_run" => plant, "target_purity" => target)
    if finished_clean(results, controller) && finished_clean(results, plant)
        c, p = steady_purity(results, controller), steady_purity(results, plant)
        check_bias_run(c.config, controller, input["controller"]["ncells"], first(input["controller"]["max_dt"]), factor)
        check_bias_run(p.config, plant, retune["numerics"]["ncells"], retune["numerics"]["max_dt"], factor)
        merge!(
            bias, Dict{String, Any}(
                "status" => "read", "purity_controller" => c.purity, "purity_plant" => p.purity,
                "controller_frozen" => c.frozen, "plant_frozen" => p.frozen,
                "second_target_purity" => target + (c.purity - p.purity),
                "controller_performance_sha256" => c.performance_sha256, "controller_css_sha256" => c.css_sha256,
                "plant_performance_sha256" => p.performance_sha256, "plant_css_sha256" => p.css_sha256,
            ),
        )
    else
        merge!(bias, Dict{String, Any}("status" => "pending", "second_target_purity" => "pending"))
    end
    timing_run = runs["timing_run"]
    finished_clean(results, timing_run) || throw(ArgumentError("the timing run $timing_run is not a finished clean run under $results"))
    timing_path = run_file(results, timing_run, "timing.csv")
    load_path = run_file(results, timing_run, "load_timing.toml")
    timing_config_path = run_file(results, timing_run, "config.toml")
    rows = csv_table(timing_path)
    compile = sum(parse(Float64, r["compile_s"]) for r in rows)
    load = TOML.parsefile(load_path)
    basis = run_case_parameters(TOML.parsefile(timing_config_path), timing_run)
    timing = Dict{String, Any}(
        "run" => timing_run, "load_build_s" => load["built"] - load["script_start"], "compile_s" => compile,
        "solve_s" => sum(parse(Float64, r["wall_s"]) for r in rows) - compile,
        "maxrss_bytes" => maximum(parse(Int, r["maxrss_bytes"]) for r in rows), "basis_cycle_s" => cycle_duration(basis.operating),
        "timing_csv_sha256" => file_sha256(timing_path), "load_timing_sha256" => file_sha256(load_path),
        "config_sha256" => file_sha256(timing_config_path),
    )
    report_run = runs["report_run"]
    finished_clean(results, report_run) || throw(ArgumentError("the report run $report_run is not a finished clean run under $results"))
    runs_path = run_file(results, report_run, "runs.csv")
    report_config_path = run_file(results, report_run, "config.toml")
    ratios = machine_ratios(runs_path)
    ratio = Dict{String, Any}(
        "run" => report_run, "time_ratio" => ratios.time_ratio, "time_ratio_stem" => ratios.time_ratio_stem,
        "time_ratio_quantity" => ratios.time_ratio_quantity, "maxrss_ratio" => ratios.maxrss_ratio,
        "memory_fraction" => TOML.parsefile(report_config_path)["criteria"]["memory_fraction"],
        "runs_csv_sha256" => file_sha256(runs_path), "config_sha256" => file_sha256(report_config_path),
    )
    measurement = Dict{String, Any}("member" => input["measurement"]["member"])
    run = input["measurement"]["run"]
    if isempty(run)
        measurement["status"] = "pending"
    else
        finished_clean(results, run) || throw(ArgumentError("the measurement run $run is not a finished clean run under $results"))
        config_path = run_file(results, run, "config.toml")
        merge!(
            measurement, Dict{String, Any}(
                "status" => "read", "run" => run, "maxrss_bytes" => TOML.parsefile(run_file(results, run, "provenance.toml"))["maxrss_bytes"],
                "config_sha256" => file_sha256(config_path),
            ),
        )
    end
    return Dict{String, Any}("bias" => bias, "timing" => timing, "ratio" => ratio, "measurement" => measurement)
end

"""
    snapshot(input_path::AbstractString, results::AbstractString) -> String

Write `snapshot_inputs(input_path, results)` to the input file's `inputs` path, with a
header naming the tool and the results root's runs, and return that path.
"""
function snapshot(input_path::AbstractString, results::AbstractString)
    input = TOML.parsefile(input_path)
    path = repository_file(input["inputs"])
    inputs = snapshot_inputs(input_path, results)
    open(path, "w") do io
        println(io, "# Written by tools/iso_purity_configs.jl snapshot from tools/$(basename(input_path)) and the runs it names; do not edit.")
        println(io, "# Inputs of the iso-purity configs read from results/ (docs/plans/mpc-official-runs.md, Secs. 3.5 (A), 4).")
        TOML.print(io, inputs; sorted = true)
    end
    return path
end

"""
    nominal_snapshot(input::AbstractDict) -> Dict{String, Any}

The nominal-point snapshot that the launch design's `[case] nominal` names.
"""
function nominal_snapshot(input::AbstractDict)
    design = TOML.parsefile(repository_file(input["design"]))
    return TOML.parsefile(repository_file(design["case"]["nominal"]))
end

"""
    nominal_factor(input::AbstractDict) -> Float64

The nominal `t_ads_factor` (1) of the nominal-point snapshot (`nominal_snapshot`).
"""
nominal_factor(input::AbstractDict) = nominal_snapshot(input)["nominal"]["t_ads_factor"]

"""
    toml_text(header::AbstractVector{<:AbstractString}, data::AbstractDict) -> String

The comment lines `header` and `data` as sorted TOML.
"""
toml_text(header::AbstractVector{<:AbstractString}, data::AbstractDict) =
    join("# " .* header .* "\n") * sprint(io -> TOML.print(io, data; sorted = true))

"""
    design_point(input::AbstractDict) -> NamedTuple

The point and axes of the configs (plan Secs. 2.1, 3.7, question 2 (a)), all read from
files: the retune config, the Table 6 row of its `[case]`, the nominal `t_ads` (s) and its
factor from the nominal snapshot (checked to be a departure of this row's t_ads), the
decision box in t_ads rounded to 1e-10 s and in P_I (Pa), the `P_I_levels` levels across
the P_I box, the feed axes (the relation's table values with one node beyond each end at
`margin_sigmas` times σ), the small excitation amplitudes, and the grid's steps.
"""
function design_point(input::AbstractDict)
    design = TOML.parsefile(repository_file(input["design"]))
    retune = TOML.parsefile(repository_file(input["retune_config"]))
    nominal = nominal_snapshot(input)
    row = table6_operating(retune["case"]["P_L"])
    departure = only(nominal["nominal"]["departures"])
    factor = nominal["nominal"]["t_ads_factor"]
    (departure["input"] == "operating.t_ads" && departure["spec_value"] == row.t_ads && departure["factor"] === factor) ||
        throw(ArgumentError("the nominal snapshot's departure $(repr(departure)) is not of the row's t_ads = $(row.t_ads) s"))
    t_ads = factor * row.t_ads
    offsets = design["decision_offsets"]
    t_box = round.(t_ads .+ offsets["t_ads_offset"]; digits = 10)
    P_box = row.P_I .+ offsets["P_I_offset"]
    levels = input["cell"]["P_I_levels"]
    P_levels = [P_box[1] + k * (P_box[2] - P_box[1]) / (levels - 1) for k in 0:(levels - 1)]
    feed = design["feed"]
    m = feed["margin_sigmas"]
    y_axis = [feed["y_table"][1] - m * feed["sigma_y"]; feed["y_table"]; feed["y_table"][end] + m * feed["sigma_y"]]
    f_axis = [feed["flow_table"][1] - m * feed["sigma_f"]; feed["flow_table"]; feed["flow_table"][end] + m * feed["sigma_f"]]
    excitation = design["excitation"]
    steps = CHAIN.grid_steps(t_box[1], t_box[2], input["cell"]["dt_resolution"])
    return (;
        retune, row, t_ads, factor, t_box, P_box, P_levels, y_axis, f_axis, steps, nominal_run = nominal["run_id"],
        amplitude_t_ads = first(excitation["amplitude_t_ads"]), amplitude_P_I = first(excitation["amplitude_P_I"]),
        y_design = haghpanah2013_parameters(row).operating.y_feed,
    )
end

"""
    model_tables(retune::AbstractDict, ncells::Integer, max_dt::Real) -> Dict{String, Any}

The retune config's seed, `[case]`, `[css]` and `[execution]`, and its `[numerics]` with
`ncells`, `max_dt` (s) and `first_dt` scaled by the retune's `first_dt`/`max_dt`, as
tools/plant_convergence_configs.jl writes a level.
"""
function model_tables(retune::AbstractDict, ncells::Integer, max_dt::Real)
    numerics = retune["numerics"]
    first_dt = max_dt == numerics["max_dt"] ? numerics["first_dt"] : max_dt * numerics["first_dt"] / numerics["max_dt"]
    return Dict{String, Any}(
        "seed" => retune["seed"], "case" => retune["case"], "css" => retune["css"], "execution" => retune["execution"],
        "numerics" => Dict{String, Any}(
            "ncells" => ncells, "max_dt" => max_dt, "first_dt" => first_dt,
            "keep_step_pattern" => numerics["keep_step_pattern"], "nonlinear_tolerance" => numerics["nonlinear_tolerance"],
        ),
    )
end

"""
    cell_config(point::NamedTuple, ncells::Integer, max_dt::Real, Δ::Real, targets::AbstractVector, node::Union{Nothing, Tuple{Real, Real}}, P_I::Union{Nothing, Real}) -> Dict{String, Any}

An iso_purity_cell config: the model (`model_tables`) at `ncells`, `max_dt` (s); `[cell]`
with the decision box in t_ads, the step Δ (s) and the `targets` (the second a number or
`"pending"`); `[feed_node]` at `node` = (y_feed, flow factor) unless `nothing` (the design
feed); and the departure `operating.P_I` = P_I / the row's P_I unless `P_I` is `nothing`
(the row's P_I).
"""
function cell_config(
        point::NamedTuple, ncells::Integer, max_dt::Real, Δ::Real, targets::AbstractVector,
        node::Union{Nothing, Tuple{Real, Real}}, P_I::Union{Nothing, Real},
    )
    config = model_tables(point.retune, ncells, max_dt)
    cell = Dict{String, Any}("t_ads_low" => point.t_box[1], "t_ads_high" => point.t_box[2], "dt_resolution" => Δ, "target_purity" => targets[1])
    length(targets) == 2 && (cell["second_target_purity"] = targets[2])
    config["cell"] = cell
    node === nothing || (config["feed_node"] = Dict{String, Any}("y_feed" => node[1], "flow_factor" => node[2]))
    config["departures"] = P_I === nothing ? Dict{String, Any}() :
        Dict{String, Any}("operating" => Dict{String, Any}("P_I" => P_I / point.row.P_I))
    return config
end

"""
    css_config(point::NamedTuple, ncells::Integer, max_dt::Real, departures::AbstractDict; node::Union{Nothing, Tuple{Real, Real}} = nothing) -> Dict{String, Any}

A css_cycle config: the model (`model_tables`) at `ncells`, `max_dt` (s), the
`operating` departures `departures` (factors, 1) and, if `node` = (y_feed, flow factor)
is given, a `[feed_node]`.
"""
function css_config(
        point::NamedTuple, ncells::Integer, max_dt::Real, departures::AbstractDict; node::Union{Nothing, Tuple{Real, Real}} = nothing,
    )
    config = model_tables(point.retune, ncells, max_dt)
    config["departures"] = Dict{String, Any}("operating" => Dict{String, Any}(departures))
    node === nothing || (config["feed_node"] = Dict{String, Any}("y_feed" => node[1], "flow_factor" => node[2]))
    return config
end

"""
    projection(input::AbstractDict, inputs::AbstractDict, point::NamedTuple, members::Integer, targets::Integer) -> NamedTuple

The projected size of array C2a (plan Sec. 4) from the snapshot `inputs`: the Mac time
of one member, load and build plus compilation once, plus the evaluation bound
(`chain_evaluation_bound` of the grid for `targets` targets) times the basis solve time
scaled by the longest cycle in the box over the basis cycle; times the largest
cluster/Mac time ratio and the input's safety factor, rounded up to whole s, as
`walltime_s`. Memory: the peak of the measured member if the snapshot has read it, else the
basis solve's, times the larger of 1 and the cluster/Mac peak ratio, over P7's memory
fraction, rounded up to whole MiB, and at least the input's `default_memory_bytes` (the rule
of `tools/omega_configs.jl`; plan Sec. 4, amended 2026-12-18). Core-hours of the `members`
one-core tasks at the projected time and at the walltime.
"""
function projection(input::AbstractDict, inputs::AbstractDict, point::NamedTuple, members::Integer, targets::Integer)
    timing, ratio = inputs["timing"], inputs["ratio"]
    evaluations = CHAIN.chain_evaluation_bound(point.steps, targets)
    o = point.row
    longest = o.t_press + point.t_box[2] + o.t_bd + o.t_evac
    scale = longest / timing["basis_cycle_s"]
    mac_s = timing["load_build_s"] + timing["compile_s"] + evaluations * scale * timing["solve_s"]
    cluster_s = mac_s * ratio["time_ratio"]
    safety = input["cluster"]["safety_factor"]
    walltime_s = ceil(Int, cluster_s * safety)
    measured = inputs["measurement"]["status"] == "read"
    peak = measured ? inputs["measurement"]["maxrss_bytes"] : timing["maxrss_bytes"]
    memory_bytes = max(
        input["cluster"]["default_memory_bytes"],
        MIB_BYTES * ceil(Int, peak * max(1.0, ratio["maxrss_ratio"]) / ratio["memory_fraction"] / MIB_BYTES),
    )
    return (;
        evaluations, scale, mac_s, cluster_s, safety, walltime_s, peak, measured, memory_bytes,
        core_hours_projected = members * cluster_s / 3600, core_hours_walltime = members * walltime_s / 3600,
    )
end

"""
    generate(input_path::AbstractString) -> Dict{String, String}

The generated files of the input file at `input_path`, by path relative to the output
directory, with their text (see the file header).
"""
function generate(input_path::AbstractString)
    input = TOML.parsefile(input_path)
    inputs = TOML.parsefile(repository_file(input["inputs"]))
    point = design_point(input)
    source = "tools/$(basename(input_path))"
    config_dir = input["config_dir"]
    ncells = input["controller"]["ncells"]
    steps = input["controller"]["max_dt"]
    controller_dt = first(steps)
    Δ = input["cell"]["dt_resolution"]
    target = input["cell"]["target_purity"]
    second = inputs["bias"]["second_target_purity"]
    note = [
        "Generated by tools/iso_purity_configs.jl from $source and $(input["inputs"]); do not edit.",
        "Nominal point: kept run $(point.nominal_run) (t_ads_factor $(repr(point.factor))), through $(input["design"]).",
    ]
    second_note = inputs["bias"]["status"] == "read" ?
        "Second target (question 4 (b)): $(repr(target)) + Pu_30 - Pu_plant, runs $(inputs["bias"]["controller_run"]) and $(inputs["bias"]["plant_run"])." :
        "Second target (question 4 (b)): pending, item 5 (A)'s runs not read (plan Sec. 5)."
    files = Dict{String, String}()
    cluster_members = Tuple{String, String, Int}[]

    # Item 7a, array C2a: one cell per node and P_I level.
    for (iy, y) in enumerate(point.y_axis), (jf, f) in enumerate(point.f_axis), (k, P_I) in enumerate(point.P_levels)
        name = "c2a/cell_y$(iy)_f$(jf)_p$(k).toml"
        header = [
            note..., "Item 7a iso-purity cell (docs/plans/mpc-official-runs.md, Secs. 2.4, 3.7): node y_feed = $(repr(y)),",
            "flow factor = $(repr(f)) (axis indices $iy, $jf), P_I = $(repr(P_I)) Pa (level $k of $(length(point.P_levels))). $second_note",
        ]
        files[name] = toml_text(header, cell_config(point, ncells, controller_dt, Δ, Any[target, second], (y, f), P_I))
        push!(cluster_members, (CELL_SCRIPT, "$config_dir/$name", 1))
    end
    # The diagnostic pair of Sec. 2.2 at the lowest-flow node at the design y_feed: the node
    # override against the departure of v_feed, at the nominal decisions.
    point.y_design in point.y_axis || throw(ArgumentError("the design y_feed $(point.y_design) is not on the 7a y axis"))
    f_low = minimum(point.f_axis)
    pair = (prefix::AbstractString, n::Integer, max_dt::Real, what::AbstractString) -> begin
        header_for = (kind::AbstractString) -> [
            note..., "Diagnostic pair of Sec. 2.2 ($what), $kind: y_feed = $(repr(point.y_design)) (design),",
            "flow factor = $(repr(f_low)) (the lowest 7a flow), nominal t_ads and P_I.",
        ]
        override = "$(prefix)_override.toml"
        departure = "$(prefix)_departures.toml"
        files[override] = toml_text(
            header_for("node override (D_L at the design v_0)"),
            css_config(point, n, max_dt, Dict("t_ads" => point.factor); node = (point.y_design, f_low)),
        )
        files[departure] = toml_text(
            header_for("departure operating.v_feed (D_L follows the flow)"),
            css_config(point, n, max_dt, Dict("t_ads" => point.factor, "v_feed" => f_low)),
        )
        return [override, departure]
    end
    for name in pair("c2a/pair_n$(ncells)", ncells, controller_dt, "N = $ncells controller model")
        push!(cluster_members, (CSS_SCRIPT, "$config_dir/$name", 1))
    end

    # Item 5 (B): the cell at the design feed and nominal P_I at each controller step, target 0.90.
    batch_members = Tuple{String, String}[]
    for max_dt in steps
        name = "item5/cell_n$(ncells)_dt$(round(Int, 1 / max_dt)).toml"
        header = [note..., "Item 5 (B) (docs/plans/mpc-official-runs.md, Sec. 3.5): t_ads* at the design feed and nominal P_I, N = $ncells, max_dt = $max_dt s."]
        files[name] = toml_text(header, cell_config(point, ncells, max_dt, Δ, Any[target], nothing, nothing))
        push!(batch_members, (CELL_SCRIPT, name))
    end
    # Item 5 (C): ± each lever at the small excitation amplitudes, in both models.
    plant_n, plant_dt = point.retune["numerics"]["ncells"], point.retune["numerics"]["max_dt"]
    for (model, n, max_dt) in (("n$ncells", ncells, controller_dt), ("plant", plant_n, plant_dt))
        for (sign, s) in (("plus", 1), ("minus", -1))
            t_name = "item5/gain_$(model)_t_ads_$sign.toml"
            files[t_name] = toml_text(
                [note..., "Item 5 (C) (Sec. 3.5): t_ads = nominal $(s > 0 ? "+" : "-") $(point.amplitude_t_ads) s, N = $n, max_dt = $max_dt s."],
                css_config(point, n, max_dt, Dict("t_ads" => (point.t_ads + s * point.amplitude_t_ads) / point.row.t_ads)),
            )
            P_name = "item5/gain_$(model)_P_I_$sign.toml"
            files[P_name] = toml_text(
                [note..., "Item 5 (C) (Sec. 3.5): P_I = nominal $(s > 0 ? "+" : "-") $(point.amplitude_P_I) Pa, N = $n, max_dt = $max_dt s."],
                css_config(point, n, max_dt, Dict("t_ads" => point.factor, "P_I" => (point.row.P_I + s * point.amplitude_P_I) / point.row.P_I)),
            )
            append!(batch_members, [(CSS_SCRIPT, t_name), (CSS_SCRIPT, P_name)])
        end
    end
    for name in pair("item5/pair_plant", plant_n, plant_dt, "plant, N = $plant_n, max_dt = $plant_dt s")
        push!(batch_members, (CSS_SCRIPT, name))
    end
    batch = Dict{String, Any}(
        "prepare" => true, "seed" => point.retune["seed"],
        "phases" => [
            Dict{String, Any}(
                "concurrency" => input["batch"]["concurrency"],
                "members" => [Dict{String, Any}("script" => s, "config" => "$config_dir/$c", "replicates" => 1) for (s, c) in batch_members],
            ),
        ],
    )
    files["item5/batch.toml"] = "# Generated by tools/iso_purity_configs.jl from $source; do not edit.\n" *
        "# Item 5 (B), (C) and the plant's diagnostic pair on the Mac. Run from the repository root:\n" *
        "#     julia --project experiments/launch.jl $config_dir/item5/batch.toml\n" * sprint(io -> TOML.print(io, batch; sorted = true))

    # The measured member's run must be of the config generated here.
    measurement = inputs["measurement"]
    haskey(files, "c2a/$(measurement["member"]).toml") ||
        throw(ArgumentError("[measurement] member $(repr(measurement["member"])) is not a C2a cell"))
    if measurement["status"] == "read" && bytes2hex(sha256(files["c2a/$(measurement["member"]).toml"])) != measurement["config_sha256"]
        throw(ArgumentError("the measurement run $(measurement["run"]) is not a run of $(measurement["member"]) as generated"))
    end

    # The C2a manifest with its projected size.
    targets = second == "pending" ? 1 : 2
    size = projection(input, inputs, point, length(cluster_members), targets)
    timing, ratio = inputs["timing"], inputs["ratio"]
    manifest = Dict{String, Any}(
        "seed" => point.retune["seed"],
        "job" => Dict{String, Any}("memory_bytes" => size.memory_bytes, "walltime_s" => size.walltime_s),
        "members" => [Dict{String, Any}("script" => s, "config" => c, "replicates" => r) for (s, c, r) in cluster_members],
    )
    header = [
        "Generated by tools/iso_purity_configs.jl from $source and $(input["inputs"]); do not edit.",
        "Array manifest C2a (docs/plans/mpc-official-runs.md, Secs. 3.7, 4; experiments/cluster/README.md): $(length(cluster_members)) members,",
        "$(length(cluster_members) - 2) iso-purity cells ($(length(point.y_axis)) x $(length(point.f_axis)) nodes x $(length(point.P_levels)) P_I levels) and the N = $ncells diagnostic pair.",
        "Projection (Sec. 4), every number read from the snapshot's files:",
        "  Mac basis, run $(timing["run"]): load and build $(timing["load_build_s"]) s, compilation $(timing["compile_s"]) s, solve $(timing["solve_s"]) s",
        "  per Newton route (timing.csv, load_timing.toml), cycle $(timing["basis_cycle_s"]) s; longest cycle in the box / basis cycle = $(size.scale);",
        "  evaluations per member at most $(size.evaluations) ($targets target(s), $(point.steps) grid steps, chain_evaluation_bound);",
        "  Mac per member $(size.mac_s) s; times the cluster/Mac ratio $(ratio["time_ratio"]) ($(ratio["time_ratio_quantity"]) of $(ratio["time_ratio_stem"]),",
        "  runs.csv of $(ratio["run"])) = $(size.cluster_s) s; times the operational safety factor $(size.safety) = walltime_s $(size.walltime_s).",
        size.measured ?
            "  Memory: peak $(size.peak) bytes of the measured member $(inputs["measurement"]["member"]), run $(inputs["measurement"]["run"])," :
            "  Memory, PROVISIONAL until the measured member $(inputs["measurement"]["member"]) has run on the Mac: peak $(size.peak) bytes of the basis solve,",
        "  times max(1, cluster/Mac peak ratio $(ratio["maxrss_ratio"])) over P7's $(ratio["memory_fraction"]), whole MiB, at least $(input["cluster"]["default_memory_bytes"]) bytes.",
        "  Fallback cycles of question 14 (b) are not in the basis (it was not frozen).",
        "  Core-hours: $(size.core_hours_projected) projected, $(size.core_hours_walltime) at the walltime.",
    ]
    files["cluster/iso_purity_c2a.toml"] = toml_text(header, manifest)
    return files
end

"""
    main(input_path::AbstractString, output::AbstractString) -> String

Write the files of `generate(input_path)` into the new directory `output` and return it;
an existing `output` is refused before anything is written.
"""
function main(input_path::AbstractString, output::AbstractString)
    ispath(output) && throw(ArgumentError("$output exists; regenerate into an absent directory"))
    files = generate(input_path)
    for (name, text) in files
        path = joinpath(output, name)
        mkpath(dirname(path))
        write(path, text)
    end
    return output
end

if abspath(PROGRAM_FILE) == @__FILE__
    usage = "usage: julia --project tools/iso_purity_configs.jl snapshot <input.toml> <results root> | configs <input.toml> <output directory>"
    (length(ARGS) == 3 && ARGS[1] in ("snapshot", "configs")) || error(usage)
    println(ARGS[1] == "snapshot" ? snapshot(ARGS[2], ARGS[3]) : main(ARGS[2], ARGS[3]))
end
