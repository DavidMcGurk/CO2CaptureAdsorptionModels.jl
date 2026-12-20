# Config tool of item 6, the derivation of ω (docs/plans/mpc-official-runs.md, Secs. 3.6, 4;
# questions 2 (a), 3 (a)): reads tools/omega_design.toml and the launch design it names and
# writes into an empty or absent output directory
# - `c1/<stem>.toml`: per item 6 node the 20-run set (1 reference, 8 pulse, 8 held, 3 floor) on
#   the plant (the launch's numerics), then the same set on each 6c (ii) plant (`mild1`,
#   `severe1`) at the nominal node, ordered last;
# - `c2b/<stem>.toml`: 6c (i), the 20-run set at every item 6 node on the controller model;
# - `c2b_d/<stem>.toml`: Option D (plan Sec. 3.6, amended 2026-12-20), the C2b set again with
#   the warm-up and K of the design's `[c2b_d]`;
# - `nodes.toml`: the item 6 nodes with their loads and labels;
# - `cluster/omega_c1.toml`, `cluster/omega_c2b.toml`: the array manifests, each with its
#   `[job]` from its own basis, and `projection.toml`: the basis, the cluster/Mac ratio and
#   the projected walltime, memory and core-hours of each array;
# - `cluster/omega_c2b_d.toml` and `projection_c2b_d.toml`: the manifest of C2b_d and its
#   projection, from C2b's basis with the time of its cycles scaled to C2b_d's cycle count
#   (`scaled_basis`); C2b_d has no measurement member of its own.
# Each config is checked by experiments/omega_pulse.jl's own `omega_settings`. The output for
# the repository is experiments/configs/omega/, committed and checked byte for byte by OM8.
#
#     julia --project tools/omega_configs.jl tools/omega_design.toml experiments/configs/omega [<results root>]
#
# The basis of an array is PROVISIONAL while its `[measurement]` run ID in the design file is
# empty: the rehearsal's Mac start and per-cycle cost and cluster peak in the runs.csv of
# `[cluster] ratio_report`. Once the Mac measurement member (named in projection.toml) has
# run, put its run directory name into `[measurement]`, remove the output directory and run
# the command above again: only that array's manifest and projection.toml change.
using CO2CaptureAdsorptionModels: CO2CaptureAdsorptionModels, FeedDesign, load_relation, results_root
using TOML: TOML

# The launch's config tool (its design checks, nominal point and mismatch draws, with the
# training script as TOOL.TRAINING and the manifest writer as TOOL.ARRAY) and the ω script,
# each in its own module: all define their own `main`.
# Base.include: the tests include this file into a bare Module(), which has no `include`.
const TOOL = Module(:TrainingConfigs)
Base.include(TOOL, joinpath(@__DIR__, "mpc_training_configs.jl"))
const OMEGA = Module(:OmegaPulse)
Base.include(OMEGA, joinpath(@__DIR__, "..", "experiments", "omega_pulse.jl"))
const TRAINING = TOOL.TRAINING

const SCRIPT = "experiments/omega_pulse.jl"
const CONFIG_DIRECTORY = "experiments/configs/omega"
const DESIGN_ENTRIES = ("seed", "launch", "omega", "controller", "cluster", "measurement", "c2b_d")
const OMEGA_DESIGN_ENTRIES = ("K", "off_relation_loads", "floor_nonlinear_tolerance", "check_plants")
const CONTROLLER_ENTRIES = ("ncells", "max_dt", "first_dt_factor", "sampling_interval")
const CLUSTER_ENTRIES = ("default_memory_bytes", "memory_fraction", "safety_factor", "ratio_report")
# The arrays with a measurement member of their own, and Option D's array, sized from C2b's.
const ARRAYS = ("c1", "c2b")
const OPTION_D = "c2b_d"
const OPTION_D_ENTRIES = ("warmup_cycles", "K")
const MIB = 2^20
# The runs.csv columns of a pilot report that the projection reads.
const RUNS_COLUMNS = ("stem", "machine", "complete", "maxrss_bytes", "newton_s", "startup_s", "cycle_wall_mean_s")
const LEVER_NAMES = Dict("t_ads" => "tads", "P_I" => "pi")

"""
    design_path(name::AbstractString) -> String

The file `name` of a design, relative to the repository root or absolute.
"""
design_path(name::AbstractString) = isabspath(name) ? name : joinpath(@__DIR__, "..", name)

"""
    relation_design(launch::AbstractDict, v_0::Real) -> FeedDesign

The launch's feed relation as a `FeedDesign` for `load_relation`: its tables, noise and
margin, the test class's load and feed ranges (the whole relation), the coarse decision
interval as the hold and one hold as the duration (neither is read by `load_relation`), and
the design velocity `v_0` (m s⁻¹).
"""
function relation_design(launch::AbstractDict, v_0::Real)
    feed, class = launch["feed"], launch["classes"]["test"]
    hold = launch["timing"]["coarse"]
    load_table = Float64.(feed["load_table"])
    return FeedDesign(;
        hold, duration = hold, v_0, load_range = Tuple(class["load_range"]), level_dwell = feed["level_dwell"],
        ramp_rate = (last(load_table) - first(load_table)) / feed["ramp_time"], load_table,
        y_table = Float64.(feed["y_table"]), flow_table = Float64.(feed["flow_table"]), sigma_y = feed["sigma_y"],
        corr_time_y = feed["corr_time_y"], sigma_f = feed["sigma_f"], corr_time_f = feed["corr_time_f"], rho = feed["rho"],
        y_range = Tuple(class["y_range"]), flow_range = Tuple(class["flow_range"]),
    )
end

"""
    load_name(load::Real) -> String

The name of a load in node names: `l` and the load in percent, three digits (`l075`).
"""
load_name(load::Real) = "l" * lpad(round(Int, 100 * load), 3, '0')

"""
    item6_nodes(launch::AbstractDict, loads::AbstractVector{<:Real}, design_feed::Tuple{Real, Real}) -> Vector{NamedTuple}

The item 6 nodes of question 2 (a), each `(; name, load, relation, y_feed, flow_factor,
nominal)`: the launch's six table loads on the relation (`relation = "on"`), then per load
of `loads` the anti-diagonal pair (y − m σ_y, f + m σ_f) (`_ym_fp`) and (y + m σ_y,
f − m σ_f) (`_yp_fm`) off it (`"off"`, the d̂ margin), with (y, f) = `load_relation` at the
load (D020) and m = `margin_sigmas`. `nominal` marks the node at `design_feed` (y_feed, 1;
flow factor, 1); `ArgumentError` unless exactly one node is there.
"""
function item6_nodes(launch::AbstractDict, loads::AbstractVector{<:Real}, design_feed::Tuple{Real, Real})
    feed = launch["feed"]
    relation = relation_design(launch, 1.0)
    m = TRAINING.finite_real(feed, "margin_sigmas", "1"; table_name = "feed", lower = 0)
    sigma_y, sigma_f = relation.sigma_y, relation.sigma_f
    nodes = NamedTuple[]
    for (load, y, f) in zip(relation.load_table, relation.y_table, relation.flow_table)
        push!(nodes, (; name = load_name(load) * "_on", load, relation = "on", y_feed = y, flow_factor = f))
    end
    for load in loads
        y, f = load_relation(relation, load)
        push!(nodes, (; name = load_name(load) * "_ym_fp", load, relation = "off", y_feed = y - m * sigma_y, flow_factor = f + m * sigma_f))
        push!(nodes, (; name = load_name(load) * "_yp_fm", load, relation = "off", y_feed = y + m * sigma_y, flow_factor = f - m * sigma_f))
    end
    allunique(n.name for n in nodes) || throw(ArgumentError("two item 6 nodes share a name: $(join((n.name for n in nodes), ", "))"))
    nominal = [(n.y_feed, n.flow_factor) == design_feed for n in nodes]
    count(nominal) == 1 || throw(
        ArgumentError("$(count(nominal)) item 6 nodes lie at the design feed $design_feed (y_feed, flow factor); exactly one is the nominal node of 6c (ii)"),
    )
    return [merge(n, (; nominal = nominal[j])) for (j, n) in enumerate(nodes)]
end

"""
    member_specs(amplitudes::AbstractDict, T_star::Real, T_floor::Real) -> Vector{NamedTuple}

The 20-run set of one node and model (plan Sec. 3.6), each `(; label, kind, lever, delta,
tolerance)`: the reference; the pulses and then the held runs on t_ads and P_I at each
amplitude of `amplitudes` (lever => amplitudes in s or Pa, smallest first), + then −; and
the floor members at `T_floor`, the reference and the larger + pulse of each lever. Every
other run has the tolerance `T_star` (1).
"""
function member_specs(amplitudes::AbstractDict, T_star::Real, T_floor::Real)
    specs = NamedTuple[(; label = "reference", kind = "reference", lever = "", delta = 0.0, tolerance = T_star)]
    for kind in ("pulse", "held"), lever in ("t_ads", "P_I")
        for (j, a) in enumerate(sort(amplitudes[lever])), (sign, s) in ((1.0, "p"), (-1.0, "m"))
            size = j == 1 ? "s" : "l"
            push!(specs, (; label = "$(kind)_$(LEVER_NAMES[lever])_$(size)_$s", kind, lever, delta = sign * a, tolerance = T_star))
        end
    end
    push!(specs, (; label = "floor_reference", kind = "reference", lever = "", delta = 0.0, tolerance = T_floor))
    for lever in ("t_ads", "P_I")
        push!(specs, (; label = "floor_pulse_$(LEVER_NAMES[lever])_l_p", kind = "pulse", lever, delta = maximum(amplitudes[lever]), tolerance = T_floor))
    end
    return specs
end

"""
    run_config(launch::AbstractDict, point::NamedTuple, numerics::NamedTuple, node::NamedTuple, spec::NamedTuple, plant_factors::AbstractVector) -> Vector{Pair{String, Vector{Pair{String, Any}}}}

The tables of one config of experiments/omega_pulse.jl in order: `[case]`, `[css]` and
`[timing]` of the launch; `numerics` (`ncells`, `max_dt`, `first_dt`, s, and
`sampling_interval`, s); the nominal `point` (`t_ads`, s, its factor, the decision `bounds`,
s and Pa, `cycles` and `warmup_cycles`); the feed `node`; the member `spec`; and the plant's
mismatch factors `plant_factors`.
"""
function run_config(
        launch::AbstractDict, point::NamedTuple, numerics::NamedTuple, node::NamedTuple, spec::NamedTuple,
        plant_factors::AbstractVector,
    )
    case, timing = launch["case"], launch["timing"]
    omega = Pair{String, Any}["kind" => spec.kind]
    spec.kind == "reference" || append!(omega, Pair{String, Any}["lever" => spec.lever, "delta" => spec.delta])
    push!(omega, "nonlinear_tolerance" => spec.tolerance)
    measurements = Pair{String, Any}[
        name => (name == "sampling_interval" ? numerics.sampling_interval : launch["measurements"][name]) for name in TRAINING.MEASUREMENTS_ENTRIES
    ]
    return [
        "case" => Pair{String, Any}["spec" => "haghpanah2013", "parameter_set" => case["parameter_set"], "P_L" => case["P_L"]],
        "numerics" => Pair{String, Any}[
            "ncells" => numerics.ncells, "max_dt" => numerics.max_dt, "first_dt" => numerics.first_dt,
            "min_dt" => launch["numerics"]["min_dt"], "nonlinear_tolerance" => launch["numerics"]["nonlinear_tolerance"],
            "simulator" => launch["numerics"]["simulator"],
        ],
        "run" => Pair{String, Any}[
            "cycles" => point.cycles, "warmup_cycles" => point.warmup_cycles,
            "states_cycles_per_file" => launch["run"]["states_cycles_per_file"],
        ],
        "initial" => Pair{String, Any}["route" => "newton"],
        "css" => Pair{String, Any}[name => launch["css"][name] for name in TRAINING.CSS_ENTRIES],
        "decision_bounds" => Pair{String, Any}[
            "t_ads_min" => point.bounds[1][1], "t_ads_max" => point.bounds[1][2], "P_I_min" => point.bounds[2][1],
            "P_I_max" => point.bounds[2][2],
        ],
        "timing" => Pair{String, Any}[name => timing[name] for name in TRAINING.TIMING_ENTRIES],
        "recording" => Pair{String, Any}["adsorption_times" => [TOOL.nearest_grid_time(point.t_ads / 2, numerics.max_dt)]],
        "measurements" => measurements,
        "feed" => Pair{String, Any}["kind" => "constant"],
        "feed_node" => Pair{String, Any}["y_feed" => node.y_feed, "flow_factor" => node.flow_factor],
        "excitation" => Pair{String, Any}["policy" => "nominal"],
        "omega" => omega,
        "execution" => Pair{String, Any}["julia_threads" => 1, "blas_threads" => 1],
        "departures" => Pair{String, Any}["operating.t_ads" => point.t_ads_factor; plant_factors],
    ]
end

"""
    generated_note(source::AbstractString) -> String

The first line of every file the tool writes, naming the design file `source`.
"""
generated_note(source::AbstractString) = "# Generated by tools/omega_configs.jl from $source; do not edit."

"""
    config_text(config::AbstractVector{<:Pair}, header::AbstractVector{<:AbstractString}, seed::Integer, source::AbstractString) -> String

The text of a config: the generated-file note naming `source`, the comment lines `header`,
`seed` and the tables of `config` in order, each entry with its unit where it has one.
"""
function config_text(config::AbstractVector{<:Pair}, header::AbstractVector{<:AbstractString}, seed::Integer, source::AbstractString)
    io = IOBuffer()
    println(io, generated_note(source))
    println(io, "# Regenerate into an empty directory: julia --project tools/omega_configs.jl <design> <directory>")
    for line in header
        println(io, "# ", line)
    end
    println(io, "seed = $seed")
    units = merge(TOOL.UNITS, Dict("y_feed" => "1", "flow_factor" => "1 (on the design v_feed)"))
    for (table, entries) in config
        println(io)
        println(io, "[$table]")
        for (name, value) in entries
            unit = name == "delta" ? (entries[findfirst(e -> first(e) == "lever", entries)][2] == "t_ads" ? "s" : "Pa") : get(units, name, "")
            println(io, name, " = ", TOOL.toml_value(value), isempty(unit) ? "" : "   # $unit")
        end
    end
    return String(take!(io))
end

"""
    read_csv(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path` by column name, as text; an `ArgumentError` naming the
file if it is missing.
"""
function read_csv(path::AbstractString)
    isfile(path) || throw(ArgumentError("no file $(repr(path))"))
    lines = filter(!isempty, readlines(path))
    header = split(first(lines), ',')
    return [Dict{String, String}(zip(header, split(line, ','))) for line in lines[2:end]]
end

"""
    ratio_basis(root::AbstractString, report::AbstractString) -> NamedTuple

From the runs.csv of the pilot report `report` in the results `root` (its complete rows,
`RUNS_COLUMNS` only, kept as text in `source_rows`): `ratio`, the largest per-member
cluster/Mac ratio of `newton_s` and of `cycle_wall_mean_s` over the stems with a complete
row on both machines and both values (with its `stem` and `quantity`); `peak_ratio`, the
largest per-member cluster/Mac ratio of `maxrss_bytes` over the stems with a complete row on
both machines; and the provisional basis of one member, the largest Mac `startup_s` and
`cycle_wall_mean_s` (s) and the largest cluster `maxrss_bytes`. Plan Sec. 4.
"""
function ratio_basis(root::AbstractString, report::AbstractString)
    rows = [Dict(c => get(row, c, "") for c in RUNS_COLUMNS) for row in read_csv(joinpath(root, report, "runs.csv")) if row["complete"] == "true"]
    on = (machine::AbstractString) -> [row for row in rows if row["machine"] == machine]
    ratio, stem, quantity, peak_ratio = 0.0, "", "", 0.0
    for mac in on("mac"), cluster in on("cluster")
        mac["stem"] == cluster["stem"] || continue
        peak_ratio = max(peak_ratio, parse(Float64, cluster["maxrss_bytes"]) / parse(Float64, mac["maxrss_bytes"]))
        for q in ("newton_s", "cycle_wall_mean_s")
            (isempty(mac[q]) || isempty(cluster[q])) && continue
            r = parse(Float64, cluster[q]) / parse(Float64, mac[q])
            r > ratio && ((ratio, stem, quantity) = (r, mac["stem"], q))
        end
    end
    ratio > 0 || throw(ArgumentError("the runs.csv of $(repr(report)) has no stem with complete Mac and cluster rows"))
    value = (machine::AbstractString, q::AbstractString) -> maximum(parse(Float64, row[q]) for row in on(machine))
    return (;
        report, source_rows = rows, ratio, stem, quantity, peak_ratio, mac_startup_s = value("mac", "startup_s"),
        mac_cycle_s = value("mac", "cycle_wall_mean_s"), peak = round(Int, value("cluster", "maxrss_bytes")),
    )
end

"""
    measured_basis(root::AbstractString, run::AbstractString, text::AbstractString) -> NamedTuple

The basis of one member from the measurement member's run directory `run` in the results
`root`, whose config.toml must be `text` byte for byte and whose provenance must be
finished: `mac_member_s` (s), its load and build times (`load_timing.toml`) plus the wall
times of its Newton start (`css_timing.csv`) and its cycles (`timing.csv`), and `peak`, its
`maxrss_bytes`; and the times read, `script_start`, `loaded` and `built` (s), which
projection.toml records with the rest so that the basis can be rebuilt without results/.
`ArgumentError` naming the run otherwise. Plan Sec. 4.
"""
function measured_basis(root::AbstractString, run::AbstractString, text::AbstractString)
    directory = joinpath(root, run)
    isdir(directory) || throw(ArgumentError("[measurement] run $(repr(run)) is not a directory of the results root $(repr(root))"))
    read(joinpath(directory, "config.toml"), String) == text ||
        throw(ArgumentError("[measurement] run $(repr(run)) is not a run of the measurement member's config as generated"))
    provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
    haskey(provenance, "end_time") || throw(ArgumentError("[measurement] run $(repr(run)) is not finished (no end_time)"))
    load = TOML.parsefile(joinpath(directory, "load_timing.toml"))
    walls = (file::AbstractString) -> sum(parse(Float64, row["wall_s"]) for row in read_csv(joinpath(directory, file)))
    load_s, build_s = load["loaded"] - load["script_start"], load["built"] - load["loaded"]
    newton_s, cycles_s = walls("css_timing.csv"), walls("timing.csv")
    return (;
        load_s, build_s, newton_s, cycles_s, mac_member_s = load_s + build_s + newton_s + cycles_s, peak = provenance["maxrss_bytes"],
        script_start = load["script_start"], loaded = load["loaded"], built = load["built"],
    )
end

"""
    scaled_basis(measured::NamedTuple, base_cycles::Integer, cycles::Integer) -> NamedTuple

The measured basis `measured` of a member of `base_cycles` cycles (`measured_basis`) for a
member of the same array set with `cycles` cycles: the wall time of its cycles, `cycles_s`
(s), scaled by `cycles`/`base_cycles`, and `mac_member_s` = load + build + Newton + the
scaled cycle time (s); the load, build and Newton times and the peak unchanged. It takes
the per-cycle wall time of the measured member, warm-up and cycles 1 to K together, for
every cycle of the scaled member. Plan Sec. 4; Option D (Sec. 3.6, amended 2026-12-20).
"""
function scaled_basis(measured::NamedTuple, base_cycles::Integer, cycles::Integer)
    base_cycles > 0 && cycles > 0 || throw(ArgumentError("cycle counts must be positive, got $base_cycles and $cycles"))
    cycles_s = measured.cycles_s * cycles / base_cycles
    return merge(measured, (; cycles_s, mac_member_s = measured.load_s + measured.build_s + measured.newton_s + cycles_s))
end

"""
    array_projection(cluster::AbstractDict, ratio::NamedTuple, members::Integer, cycles::Integer, measured::Union{Nothing, NamedTuple}, source::AbstractString) -> Dict{String, Any}

The projection of one array of `members` members of `cycles` cycles each (plan Sec. 4):
the Mac time of one member, `measured.mac_member_s` (s) or, provisionally, the rehearsal's
Mac start-up plus `cycles` × its per-cycle cost; `projected_member_s` = `ratio.ratio` × that;
`walltime_s` = ceil(`safety_factor` × projected); `memory_bytes`, the basis peak over
`memory_fraction` in whole MiB, at least `default_memory_bytes`, with a measured (Mac) peak
first scaled by the larger of 1 and `ratio.peak_ratio` (the provisional peak is a cluster
peak already); and the core-hours of the projected members and of their walltimes. The
memory rule is the one of `tools/iso_purity_configs.jl` (plan Sec. 4, amended 2026-12-18).
"""
function array_projection(
        cluster::AbstractDict, ratio::NamedTuple, members::Integer, cycles::Integer, measured::Union{Nothing, NamedTuple},
        source::AbstractString,
    )
    record = Dict{String, Any}("members" => members, "cycles_per_member" => cycles)
    if measured === nothing
        mac_member = ratio.mac_startup_s + cycles * ratio.mac_cycle_s
        peak, peak_scale = ratio.peak, 1.0
        merge!(
            record, Dict{String, Any}(
                "basis" => "provisional", "basis_source" => ratio.report, "mac_startup_s" => ratio.mac_startup_s,
                "mac_cycle_s" => ratio.mac_cycle_s, "peak_source" => "largest cluster maxrss_bytes of the report's complete runs",
            )
        )
    else
        mac_member, peak, peak_scale = measured.mac_member_s, measured.peak, max(1.0, ratio.peak_ratio)
        merge!(
            record, Dict{String, Any}(
                "basis" => "measured", "basis_source" => source, "load_s" => measured.load_s, "build_s" => measured.build_s,
                "newton_s" => measured.newton_s, "cycles_s" => measured.cycles_s, "peak_source" => "maxrss_bytes of the measurement run (Mac)",
                "script_start" => measured.script_start, "loaded" => measured.loaded, "built" => measured.built,
            )
        )
    end
    projected = ratio.ratio * mac_member
    walltime = ceil(Int, cluster["safety_factor"] * projected)
    memory = max(cluster["default_memory_bytes"], MIB * ceil(Int, peak * peak_scale / (cluster["memory_fraction"] * MIB)))
    return merge!(
        record, Dict{String, Any}(
            "mac_member_s" => mac_member, "projected_member_s" => projected, "safety_factor" => cluster["safety_factor"],
            "walltime_s" => walltime, "peak_maxrss_bytes" => peak, "peak_scale" => peak_scale, "memory_fraction" => cluster["memory_fraction"],
            "memory_bytes" => memory, "p7_at_default" => peak * peak_scale <= cluster["memory_fraction"] * cluster["default_memory_bytes"],
            "core_hours_projected" => members * projected / 3600, "core_hours_walltime" => members * walltime / 3600,
        )
    )
end

"""
    main(design_file::AbstractString, output::AbstractString; results::AbstractString = results_root()) -> Vector{String}

Write the files of the file header for the design file `design_file` into the directory
`output`, which must be empty or absent, reading the ratio report and any measurement run
from the results root `results`; return the paths written. Nothing is written if the
design or a config is refused.
"""
function main(design_file::AbstractString, output::AbstractString; results::AbstractString = results_root())
    (isdir(output) && !isempty(readdir(output))) &&
        throw(ArgumentError("the output directory $(repr(output)) is not empty; remove it first, so that no stale config is kept"))
    design = TOML.parsefile(design_file)
    source = "tools/" * basename(design_file)
    TRAINING.check_known_entries(design, DESIGN_ENTRIES; table_name = "design")
    seed = CO2CaptureAdsorptionModels.config_seed(design)
    omega = TOOL.design_table(design, "omega", OMEGA_DESIGN_ENTRIES)
    controller = TOOL.design_table(design, "controller", CONTROLLER_ENTRIES)
    cluster = TOOL.design_table(design, "cluster", CLUSTER_ENTRIES)
    measurement = TOOL.design_table(design, "measurement", ARRAYS)
    launch_name = TOOL.entry(design, "launch", "design")
    launch = TOML.parsefile(design_path(launch_name))
    K = TRAINING.positive_integer(omega, "K"; table_name = "omega")
    option_d = TOOL.design_table(design, OPTION_D, OPTION_D_ENTRIES)
    for name in OPTION_D_ENTRIES
        TRAINING.positive_integer(option_d, name; table_name = OPTION_D)
    end

    # The nominal point and decision box as the launch's configs have them (Sec. 2.14).
    case = launch["case"]
    case_config = Dict{String, Any}("case" => Dict{String, Any}("spec" => "haghpanah2013", "parameter_set" => case["parameter_set"], "P_L" => case["P_L"]))
    row = TRAINING.case_parameters(case_config).operating
    (; t_ads, t_ads_factor, nominal_note) = TOOL.nominal_point(case, row.t_ads)
    offsets = launch["decision_offsets"]
    warmup = launch["run"]["warmup_cycles"]
    cycles = warmup + K
    point = (; t_ads, t_ads_factor, cycles, warmup_cycles = warmup, bounds = (t_ads .+ offsets["t_ads_offset"], row.P_I .+ offsets["P_I_offset"]))
    cycles_d = option_d["warmup_cycles"] + option_d["K"]
    point_d = merge(point, (; cycles = cycles_d, warmup_cycles = option_d["warmup_cycles"]))

    nodes = item6_nodes(launch, TRAINING.real_list(omega, "off_relation_loads", "load"; table_name = "omega"), (row.y_feed, 1.0))
    excitation = launch["excitation"]
    specs = member_specs(
        Dict("t_ads" => excitation["amplitude_t_ads"], "P_I" => excitation["amplitude_P_I"]),
        launch["numerics"]["nonlinear_tolerance"], TRAINING.positive_real(omega, "floor_nonlinear_tolerance", "1"; table_name = "omega"),
    )
    factors = TOOL.mismatch_factors(launch)
    plants = String.(omega["check_plants"])
    for name in plants
        haskey(factors, name) && !isempty(factors[name]) ||
            throw(ArgumentError("[omega] check_plants: $(repr(name)) is not a mismatched plant of the launch's [[plants]]"))
    end
    plant_numerics = (;
        ncells = launch["numerics"]["ncells"], max_dt = launch["numerics"]["max_dt"],
        first_dt = launch["numerics"]["first_dt_factor"] * launch["numerics"]["max_dt"],
        sampling_interval = launch["measurements"]["sampling_interval"],
    )
    controller_numerics = (;
        ncells = TRAINING.positive_integer(controller, "ncells"; table_name = "controller"),
        max_dt = TRAINING.positive_real(controller, "max_dt", "s"; table_name = "controller"),
        first_dt = controller["first_dt_factor"] * controller["max_dt"],
        sampling_interval = TRAINING.positive_real(controller, "sampling_interval", "s"; table_name = "controller"),
    )
    provisional_lines = TOOL.provisional_lines(String.(launch["provisional"]))
    nominal_node = only(filter(n -> n.nominal, nodes))
    lowest = argmin(n -> n.flow_factor, nodes)

    # The configs of each array in member order, checked by the script.
    generated = Dict(array => NamedTuple[] for array in (ARRAYS..., OPTION_D))
    sets = [
        [("c1", plant_numerics, "", Pair{String, Float64}[], nodes, point)];
        [("c1", plant_numerics, name, factors[name], [nominal_node], point) for name in plants];
        [("c2b", controller_numerics, "", Pair{String, Float64}[], nodes, point)];
        [(OPTION_D, controller_numerics, "", Pair{String, Float64}[], nodes, point_d)]
    ]
    for (array, numerics, plant, plant_factors, set_nodes, set_point) in sets, node in set_nodes, spec in specs
        stem = "om_$(array)_" * (isempty(plant) ? "" : plant * "_") * "$(node.name)_$(spec.label)"
        model = array == "c1" ? "the plant (N = $(numerics.ncells), max_dt $(numerics.max_dt) s)" :
            "the controller model of 6c (i) (N = $(numerics.ncells), max_dt $(numerics.max_dt) s)"
        header = [
            "Item 6, derivation of omega (docs/plans/mpc-official-runs.md, Sec. 3.6), array $(uppercase(array)), $stem.",
            "Script: $SCRIPT, through the cluster array manifest cluster/omega_$array.toml.",
            "run: $(spec.label) at node $(node.name) (load $(node.load), $(node.relation) the relation" *
                (node.relation == "off" ? ", the d-hat margin" : "") * ") on $model" *
                (isempty(plant) ? ", nominal plant." : ", plant $plant of the launch's [[plants]] (6c (ii))."),
            array == OPTION_D ?
                "Option D (plan Sec. 3.6, amended 2026-12-20): $(set_point.warmup_cycles) warm-up cycles, then K = $(set_point.cycles - set_point.warmup_cycles)." :
                "$(set_point.warmup_cycles) warm-up cycles from the launch, then K = $K (question 3 (a)).",
            "seed: the design seed of $source, recorded for traceability only; nothing draws from it.",
            nominal_note...,
            provisional_lines...,
        ]
        config = run_config(launch, set_point, numerics, node, spec, plant_factors)
        text = config_text(config, header, seed, source)
        OMEGA.omega_settings(TOML.parse(text))
        measure = array != OPTION_D && isempty(plant) && node.name == lowest.name && spec.label == "floor_reference"
        push!(generated[array], (; stem, text, path = "$CONFIG_DIRECTORY/$array/$stem.toml", measure))
    end

    # The projection of each array and its manifest.
    ratio = ratio_basis(results, TOOL.entry(cluster, "ratio_report", "cluster"))
    projection = Dict{String, Any}(
        "ratio" => Dict{String, Any}(
            "report" => ratio.report, "ratio" => ratio.ratio, "stem" => ratio.stem, "quantity" => ratio.quantity,
            "peak_ratio" => ratio.peak_ratio, "source_rows" => [Dict{String, Any}(r) for r in ratio.source_rows],
        ),
    )
    manifests = Dict{String, String}()
    measured_c2b = nothing
    for array in ARRAYS
        members = generated[array]
        member = only(filter(m -> m.measure, members))
        run_id = measurement[array]
        measured = isempty(run_id) ? nothing : measured_basis(results, run_id, member.text)
        array == "c2b" && (measured_c2b = measured)
        record = array_projection(cluster, ratio, length(members), cycles, measured, run_id)
        record["measurement_config"] = member.path
        record["measurement_command"] = "julia --project $SCRIPT $(member.path)"
        projection[array] = record
        job = Dict{String, Any}("memory_bytes" => record["memory_bytes"], "walltime_s" => record["walltime_s"])
        text = TOOL.ARRAY.array_manifest_text(seed, job, [(SCRIPT, m.path, 1) for m in members])
        TOOL.ARRAY.job_resources(TOML.parse(text))
        label = measured === nothing ?
            "# PROVISIONAL [job]: from the rehearsal's runs.csv ($(ratio.report)), not from the measurement member of Sec. 4;\n" *
            "# regenerate with [measurement] $array set once $(member.path) has run on the Mac.\n" :
            "# [job] from the Mac measurement member $run_id (Sec. 4).\n"
        manifests[array] = generated_note(source) * "\n" *
            "# Array manifest $(uppercase(array)) of item 6 (docs/plans/mpc-official-runs.md, Sec. 4); projection in projection.toml.\n" *
            label * text
    end

    # Option D: no measurement member; C2b's basis with its cycles scaled to C2b_d's count.
    run_c2b = measurement["c2b"]
    record_d = array_projection(
        cluster, ratio, length(generated[OPTION_D]), cycles_d,
        measured_c2b === nothing ? nothing : scaled_basis(measured_c2b, cycles, cycles_d), run_c2b,
    )
    rule_d = measured_c2b === nothing ?
        "provisional: the rehearsal's Mac start-up plus cycles_per_member x its per-cycle cost, as C1 and C2b" :
        "C2b's measured member with its cycle wall time scaled to this array's cycle count: mac_member_s = load_s + build_s + newton_s + base_cycles_s x cycles_per_member / base_cycles_per_member; peak and memory as C2b's"
    merge!(
        record_d, Dict{String, Any}(
            "base_array" => "c2b", "base_cycles_per_member" => cycles, "warmup_cycles" => option_d["warmup_cycles"],
            "K" => option_d["K"], "scaling_rule" => rule_d,
        )
    )
    measured_c2b === nothing || merge!(record_d, Dict{String, Any}("basis" => "measured_scaled", "base_cycles_s" => measured_c2b.cycles_s))
    job_d = Dict{String, Any}("memory_bytes" => record_d["memory_bytes"], "walltime_s" => record_d["walltime_s"])
    text_d = TOOL.ARRAY.array_manifest_text(seed, job_d, [(SCRIPT, m.path, 1) for m in generated[OPTION_D]])
    TOOL.ARRAY.job_resources(TOML.parse(text_d))
    label_d = measured_c2b === nothing ?
        "# PROVISIONAL [job]: from the rehearsal's runs.csv ($(ratio.report)), as C2b's; regenerate with [measurement] c2b set.\n" :
        "# [job] from C2b's Mac measurement member $run_c2b (Sec. 4), its cycle wall time scaled from $cycles to $cycles_d cycles\n" *
        "# per member (mac_member_s = load_s + build_s + newton_s + cycles_s x $cycles_d / $cycles); memory from its peak\n" *
        "# scaled by the cluster/Mac peak ratio, at least the default request.\n"
    manifests[OPTION_D] = generated_note(source) * "\n" *
        "# Array manifest C2B_D of item 6, Option D (docs/plans/mpc-official-runs.md, Sec. 3.6 amended 2026-12-20; Sec. 4):\n" *
        "# C2b again with $(option_d["warmup_cycles"]) warm-up cycles and K = $(option_d["K"]); projection in projection_c2b_d.toml.\n" *
        label_d * text_d
    projection_d = Dict{String, Any}(OPTION_D => record_d)

    node_list = Dict{String, Any}(
        "nodes" => [
            Dict{String, Any}(
                "name" => n.name, "load" => n.load, "relation" => n.relation, "y_feed" => n.y_feed, "flow_factor" => n.flow_factor,
                "nominal" => n.nominal, "lowest_flow" => n.name == lowest.name,
            ) for n in nodes
        ],
    )

    written = String[]
    put = function (relative::AbstractString, text::AbstractString)
        path = joinpath(output, relative)
        mkpath(dirname(path))
        write(path, text)
        push!(written, path)
        return nothing
    end
    for array in (ARRAYS..., OPTION_D), m in generated[array]
        put(joinpath(array, "$(m.stem).toml"), m.text)
    end
    put("nodes.toml", generated_note(source) * "\n# The item 6 nodes (question 2 (a)): y_feed (1), flow factor (1) on the design v_feed.\n" * sprint(io -> TOML.print(io, node_list; sorted = true)))
    put("projection.toml", generated_note(source) * "\n# The projection of arrays C1 and C2b (plan Sec. 4): s, bytes, core-hours.\n" * sprint(io -> TOML.print(io, projection; sorted = true)))
    put("projection_c2b_d.toml", generated_note(source) * "\n# The projection of array C2b_d (Option D; plan Sec. 4): s, bytes, core-hours.\n" * sprint(io -> TOML.print(io, projection_d; sorted = true)))
    for array in (ARRAYS..., OPTION_D)
        put(joinpath("cluster", "omega_$array.toml"), manifests[array])
    end
    return written
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) in (2, 3) || error("usage: julia --project tools/omega_configs.jl <design.toml> <output directory> [<results root>]")
    paths = length(ARGS) == 3 ? main(ARGS[1], ARGS[2]; results = ARGS[3]) : main(ARGS[1], ARGS[2])
    println(length(paths), " files written")
end
