# Tests RF1 (a)-(i), RF2 and RF3 (a)-(d) of docs/plans/mpc-official-runs-tests.md (items 7b
# and 4, Sec. A; plan Sec. 6.4 with its amendments of 2026-12-23, 2026-12-28 and 2026-12-31):
# tools/plant_reference_configs.jl writes the snapshot of the plant run and the PG report it
# reads (tools/plant_reference_inputs.toml) and, from tracked files only, the 576 nominal
# iso-purity cells of the plant-reference sweep (item 7b), their Mac batch file and their
# cluster manifest (experiments/configs/plant_reference/), and, for each mismatched draw of
# the input's [b1] plants, B1's 54 cells at the six on-relation load points with their own
# Mac batch file (b1/<plant>/) and cluster manifest (7b PR A2). Nothing is simulated;
# everything is written under mktempdir(), and `snapshot` (which writes the tracked
# snapshot) is never called: the tests call `snapshot_inputs`, which returns the snapshot.
#
# The tool, its input tools/plant_reference_design.toml and experiments/common/design_node.jl
# are loaded inside each test set, so that each test set fails on its own while they are
# missing. The input entries the tests read: `design`, `retune_config`, `inputs`,
# `config_dir`; [cell] `target_purity`, `P_I_levels`, `dt_resolution_design`,
# `dt_resolution_other`; [runs] `plant_run`, `pg_report`; [ratio] `source`; [pg_bar]
# `combined`, `route`, `id`; [measurement] `member`, `run`; [cluster] `safety_factor`,
# `default_memory_bytes`; [batch] `concurrency`; [b1] `plants`, `january_design`.
#
# Expected values: the node axes, the decision box, the numerics and the nominal point are
# read from the launch design, the nominal-point snapshot, the retune config and the
# committed 7a configs, not from the tool; a draw's isotherm factors from
# `january_plant_factors` of the January config tool (tools/closed_loop_configs.jl), the
# function the January configs use (user, 2027-01-01, option (a)); the synthetic results
# root holds binary-fraction times and PG values, so the snapshot's sums and the
# projection's closed form are exact.
using CO2CaptureAdsorptionModels
using SHA: sha256
using Test
using TOML: TOML

@isdefined(call_sandbox) || include("sandbox.jl")

const PR_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
const PR_INPUT = joinpath(PR_REPOSITORY, "tools", "plant_reference_design.toml")
const PR_TOOL_FILE = joinpath(PR_REPOSITORY, "tools", "plant_reference_configs.jl")
const PR_DESIGN_NODE_FILE = joinpath(PR_REPOSITORY, "experiments", "common", "design_node.jl")
const PR_COMMITTED = joinpath(PR_REPOSITORY, "experiments", "configs", "plant_reference")
const PR_C2A = joinpath(PR_REPOSITORY, "experiments", "configs", "iso_purity", "c2a")
const PR_DESIGN = joinpath(PR_REPOSITORY, "tools", "mpc_training_design_launch.toml")
const PR_RETUNE = joinpath(PR_REPOSITORY, "experiments", "configs", "nominal_retune.toml")
const PR_ISO_INPUTS = joinpath(PR_REPOSITORY, "tools", "iso_purity_inputs.toml")
const PR_CELL_SCRIPT = joinpath(PR_REPOSITORY, "experiments", "iso_purity_cell.jl")
const PR_REPORT_SCRIPT = joinpath(PR_REPOSITORY, "experiments", "iso_purity_report.jl")
const PR_RUN_LIST = joinpath(PR_REPOSITORY, "experiments", "configs", "mpc_training", "launch", "run_list.toml")
const PR_JANUARY_TOOL = joinpath(PR_REPOSITORY, "tools", "closed_loop_configs.jl")
const PR_JANUARY_RUN_LIST = joinpath(PR_REPOSITORY, "experiments", "configs", "closed_loop", "january", "run_list.toml")
# The scored mismatched draws of B1 as the plan names them (Sec. 6.4 amended 2026-12-28; RD5).
const PR_PLAN_DRAWS = ("mild1", "severe1", "mild5", "severe5")
# A nominal member's file name, as the 7a tool names its C2a cells.
const PR_CELL_NAME = r"^cell_y(\d+)_f(\d+)_p(\d+)\.toml$"
const PR_MIB = 2^20
# The columns of the PG report's targets.csv and observables.csv
# (results/x1_report_20261215T204625.470Z_363ff20, line 1 of each), in their order.
const PR_TARGETS_HEADER = [
    "combined", "route", "id", "unit", "class", "atol", "ncells", "max_dt_s", "run", "outside_fine_triples", "e_space",
    "e_time", "e_d", "bar_discretisation", "e_it_solver", "e_it_css", "e_it_css_source", "d001_offset", "delta_iter_last",
    "bar", "missing_parts", "within_atol_over_3", "smallest_pair", "smallest_pair_met", "corner_run", "corner_value",
    "corner_residual", "note",
]
const PR_OBSERVABLES_HEADER = [
    "run", "script", "point", "ncells", "max_dt_s", "first_dt_s", "nonlinear_tolerance", "cycle", "id", "value", "unit",
    "slope", "crossings", "startup_crossings", "basis", "note",
]

# Modules loaded on first use within this process; a failed load leaves no entry, so each
# test set that needs a missing file fails on its own.
const PR_LOADED = Dict{Symbol, Module}()

"""
    pr_module(key::Symbol, file::AbstractString; imports::Union{Nothing, Expr} = nothing) -> Module

A fresh module with `file` included (after evaluating `imports` in it, if given), built
on the first call for `key` in this process and reused after.
"""
function pr_module(key::Symbol, file::AbstractString; imports::Union{Nothing, Expr} = nothing)
    return get!(PR_LOADED, key) do
        sandbox = Module(gensym(key))
        imports === nothing || Core.eval(sandbox, imports)
        Base.include(sandbox, file)
        sandbox
    end
end

"""
    pr_tool() -> Module

The module of tools/plant_reference_configs.jl.
"""
pr_tool() = pr_module(:plant_reference_configs, PR_TOOL_FILE)

"""
    pr_iso_tool() -> Module

The module of tools/iso_purity_configs.jl (its `model_tables`).
"""
pr_iso_tool() = pr_module(:iso_purity_configs, joinpath(PR_REPOSITORY, "tools", "iso_purity_configs.jl"))

"""
    pr_chain() -> Module

The module of experiments/common/iso_purity.jl (`grid_steps`, `chain_evaluation_bound`).
"""
pr_chain() = pr_module(:iso_purity_chain, joinpath(PR_REPOSITORY, "experiments", "common", "iso_purity.jl"))

"""
    pr_design_node() -> Module

The module of experiments/common/design_node.jl, with the two package functions it uses.
"""
pr_design_node() = pr_module(
    :design_node, PR_DESIGN_NODE_FILE; imports = :(using CO2CaptureAdsorptionModels: haghpanah2013_parameters, table6_operating),
)

"""
    pr_call(name::Symbol, args::Any...) -> Any

Call the tool's function `name` with `args` in the latest world.
"""
pr_call(name::Symbol, args::Any...) = call_sandbox(pr_tool(), name, args...)

"""
    pr_files(directory::AbstractString) -> Dict{String, Vector{UInt8}}

Every file under `directory`, by path relative to it, with its bytes.
"""
pr_files(directory::AbstractString) =
    Dict(relpath(joinpath(path, name), directory) => read(joinpath(path, name)) for (path, _, names) in walkdir(directory) for name in names)

"""
    pr_generate(input::AbstractString) -> String

The tool's configs of the input file at `input`, written by its `main` into a new
temporary directory; return it.
"""
function pr_generate(input::AbstractString)
    output = joinpath(mktempdir(), "plant_reference")
    pr_call(:main, input, output)
    return output
end

"""
    pr_cells(output::AbstractString) -> Dict{String, Dict{String, Any}}

The parsed nominal member configs directly under `output` (not under `b1/`), by file name.
"""
pr_cells(output::AbstractString) =
    Dict(name => TOML.parsefile(joinpath(output, name)) for name in readdir(output) if occursin(PR_CELL_NAME, name))

"""
    pr_b1_cells(output::AbstractString, plant::AbstractString) -> Dict{String, Dict{String, Any}}

The parsed B1 member configs of the draw `plant` under `output` (`b1/<plant>/`), by file name.
"""
pr_b1_cells(output::AbstractString, plant::AbstractString) = pr_cells(joinpath(output, "b1", plant))

"""
    pr_b1_plants(input::AbstractDict) -> Vector{String}

The draws of the parsed input file's [b1] `plants`.
"""
pr_b1_plants(input::AbstractDict) = String.(input["b1"]["plants"])

"""
    pr_members_per_draw(input::AbstractDict) -> Int

RF1 (f)'s closed form of a draw's member count, from files: the on-relation load points of
the launch design's [feed] times the input's [cell] `P_I_levels`.
"""
pr_members_per_draw(input::AbstractDict) =
    length(TOML.parsefile(joinpath(PR_REPOSITORY, input["design"]))["feed"]["y_table"]) * input["cell"]["P_I_levels"]

"""
    pr_january_design(input::AbstractDict) -> Dict{String, Any}

The parsed January design that the input's [b1] `january_design` names.
"""
pr_january_design(input::AbstractDict) = TOML.parsefile(joinpath(PR_REPOSITORY, input["b1"]["january_design"]))

"""
    pr_draw_factors(input::AbstractDict) -> Dict{String, Vector{Pair{String, Float64}}}

The isotherm factors of every plant by `january_plant_factors` of the January config tool
(tools/closed_loop_configs.jl), the function the January configs use, on the input's launch
design and the [[new_plants]] of the January design the input names.
"""
function pr_draw_factors(input::AbstractDict)
    launch = TOML.parsefile(joinpath(PR_REPOSITORY, input["design"]))
    return call_sandbox(shared_sandbox(PR_JANUARY_TOOL), :january_plant_factors, launch, pr_january_design(input)["new_plants"])
end

"""
    pr_flat(table::AbstractDict, prefix::AbstractString = "") -> Dict{String, Any}

The entries of the nested TOML table `table` by their dotted names (`isotherm.b_0.CO2`),
each name after `prefix` if it is given.
"""
function pr_flat(table::AbstractDict, prefix::AbstractString = "")
    flat = Dict{String, Any}()
    for (key, value) in table
        name = isempty(prefix) ? key : "$prefix.$key"
        value isa AbstractDict ? merge!(flat, pr_flat(value, name)) : (flat[name] = value)
    end
    return flat
end

"""
    pr_write(path::AbstractString, text::AbstractString) -> String

Write `text` to `path`, making its directory; return `path`.
"""
pr_write(path::AbstractString, text::AbstractString) = (mkpath(dirname(path)); write(path, text); path)

"""
    pr_toml(path::AbstractString, data::AbstractDict) -> String

Write `data` as TOML to `path`, making its directory; return `path`.
"""
pr_toml(path::AbstractString, data::AbstractDict) = pr_write(path, sprint(io -> TOML.print(io, data)))

"""
    pr_sha(path::AbstractString) -> String

The SHA-256 of the file at `path`, in hexadecimal.
"""
pr_sha(path::AbstractString) = bytes2hex(open(sha256, path))

"""
    pr_input_with(change::Function; input::AbstractString = PR_INPUT) -> String

A copy of the input file at `input`, parsed, changed in place by `change(dict)` and
written to a new temporary file; return its path.
"""
function pr_input_with(change::Function; input::AbstractString = PR_INPUT)
    parsed = TOML.parsefile(input)
    change(parsed)
    return pr_toml(joinpath(mktempdir(), "plant_reference_design.toml"), parsed)
end

"""
    pr_axes() -> NamedTuple{(:y_axis, :f_axis)}

The 7a node axes rebuilt from the launch design's [feed] without `design_point`, as IP4 (a)
does: the relation's table values with one node beyond each end at `margin_sigmas` σ.
"""
function pr_axes()
    feed = TOML.parsefile(PR_DESIGN)["feed"]
    m = feed["margin_sigmas"]
    y_axis = [feed["y_table"][1] - m * feed["sigma_y"]; feed["y_table"]; feed["y_table"][end] + m * feed["sigma_y"]]
    f_axis = [feed["flow_table"][1] - m * feed["sigma_f"]; feed["flow_table"]; feed["flow_table"][end] + m * feed["sigma_f"]]
    return (; y_axis, f_axis)
end

"""
    pr_nominal_path(input::AbstractDict = TOML.parsefile(PR_INPUT)) -> String

The nominal-point snapshot that the launch design names: the file of `[case] nominal` of
the design that the input's `design` names (tools/mpc_nominal_point.toml at this commit).
"""
function pr_nominal_path(input::AbstractDict = TOML.parsefile(PR_INPUT))
    design = TOML.parsefile(joinpath(PR_REPOSITORY, input["design"]))
    return joinpath(PR_REPOSITORY, design["case"]["nominal"])
end

"""
    pr_factor() -> Float64

The nominal `t_ads_factor` (1) of the nominal-point snapshot (`pr_nominal_path`).
"""
pr_factor() = TOML.parsefile(pr_nominal_path())["nominal"]["t_ads_factor"]

"""
    pr_run(root::AbstractString, run::AbstractString; dirty::Bool = false, finished::Bool = true) -> String

A synthetic run directory `run` under `root` with a provenance that records `dirty` and,
if `finished`, an end time; return it.
"""
function pr_run(root::AbstractString, run::AbstractString; dirty::Bool = false, finished::Bool = true)
    directory = mkpath(joinpath(root, run))
    provenance = Dict{String, Any}("dirty" => dirty, "start_time" => "t0")
    finished && (provenance["end_time"] = "t1")
    pr_toml(joinpath(directory, "provenance.toml"), provenance)
    return directory
end

"""
    pr_csv(header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> String

A comma-separated file with `header` and one line per row of `rows`, each a
`Dict{String, String}` of some columns; the other columns are empty.
"""
pr_csv(header::AbstractVector{<:AbstractString}, rows::AbstractVector) =
    join(header, ',') * "\n" * join((join((get(row, name, "") for name in header), ',') * "\n" for row in rows))

"""
    pr_target_row(; ncells::AbstractString = "100", max_dt::AbstractString = "0.125", id::AbstractString = "v7-energy-pl0.07bar", combined::AbstractString = "C_nominal", route::AbstractString = "newton", bar::AbstractString = "1024.0", unit::AbstractString = "J/kg", run::AbstractString = "css_cycle_PG100", note::AbstractString = "note at 100") -> Dict{String, String}

A row of the synthetic targets.csv.
"""
pr_target_row(;
    ncells::AbstractString = "100", max_dt::AbstractString = "0.125", id::AbstractString = "v7-energy-pl0.07bar",
    combined::AbstractString = "C_nominal", route::AbstractString = "newton", bar::AbstractString = "1024.0",
    unit::AbstractString = "J/kg", run::AbstractString = "css_cycle_PG100", note::AbstractString = "note at 100",
) = Dict(
    "combined" => combined, "route" => route, "id" => id, "unit" => unit, "class" => "limit", "atol" => "18.0",
    "ncells" => ncells, "max_dt_s" => max_dt, "run" => run, "bar" => bar, "note" => note,
)

"""
    pr_observable_row(; run::AbstractString = "css_cycle_PG100", id::AbstractString = "v7-energy-pl0.07bar", value::AbstractString = "1048576.0", unit::AbstractString = "J/kg") -> Dict{String, String}

A row of the synthetic observables.csv.
"""
pr_observable_row(;
    run::AbstractString = "css_cycle_PG100", id::AbstractString = "v7-energy-pl0.07bar", value::AbstractString = "1048576.0",
    unit::AbstractString = "J/kg",
) = Dict("run" => run, "script" => "css_cycle", "cycle" => "0", "id" => id, "value" => value, "unit" => unit)

# The synthetic PG report: the keyed row at (100, 0.125 s) with bar 2^10 J/kg and value 2^20
# J/kg; beside it the same id at (50, 0.125 s) and at (100, 0.0625 s), another id, another
# combined error and another route at (100, 0.125 s), each with other values, so that a key
# without ncells, max_dt_s, the id, the combined error or the route picks another row.
const PR_TARGET_ROWS = [
    pr_target_row(),
    pr_target_row(; ncells = "50", bar = "2048.0", run = "css_cycle_PG50", note = "note at 50"),
    pr_target_row(; max_dt = "0.0625", bar = "16384.0", run = "css_cycle_PG100_dt0.0625", note = "note at 0.0625 s"),
    pr_target_row(; id = "v7-purity-min-pl0.07bar", bar = "0.5", unit = "1", note = "purity"),
    pr_target_row(; combined = "C_other", bar = "4096.0", note = "other combined"),
    pr_target_row(; route = "fixed_step", bar = "8192.0", note = "other route"),
]
const PR_OBSERVABLE_ROWS = [
    pr_observable_row(),
    pr_observable_row(; id = "v7-purity-min-pl0.07bar", value = "0.875", unit = "1"),
    pr_observable_row(; run = "css_cycle_PG50", value = "4194304.0"),
]

"""
    pr_results(input::AbstractDict; ncells::Integer = 100, max_dt::Union{Real, Nothing} = nothing, departures::AbstractDict = Dict("t_ads" => pr_factor()), dirty::Bool = false, finished::Bool = true, targets::AbstractVector = PR_TARGET_ROWS, observables::AbstractVector = PR_OBSERVABLE_ROWS) -> String

A temporary results root with the synthetic plant run and PG report that the input file
`input` names: the plant run at the retune's numerics (with `ncells` cells, and `max_dt` (s) if given), its [case]
and the `operating` `departures`, binary-fraction timing rows (load and build 10 s,
compile 30 + 0.5 s, wall 40 + 1.5 + 1 s, peak 1.5e9 B), and the PG report's two files.
"""
function pr_results(
        input::AbstractDict; ncells::Integer = 100, max_dt::Union{Real, Nothing} = nothing,
        departures::AbstractDict = Dict("t_ads" => pr_factor()),
        dirty::Bool = false, finished::Bool = true, targets::AbstractVector = PR_TARGET_ROWS,
        observables::AbstractVector = PR_OBSERVABLE_ROWS,
    )
    root = mktempdir()
    retune = TOML.parsefile(PR_RETUNE)
    directory = pr_run(root, input["runs"]["plant_run"]; dirty, finished)
    config = Dict{String, Any}(
        "seed" => retune["seed"], "case" => retune["case"], "css" => retune["css"],
        "numerics" => merge(
            retune["numerics"], Dict{String, Any}("ncells" => ncells),
            max_dt === nothing ? Dict{String, Any}() : Dict{String, Any}("max_dt" => max_dt),
        ),
        "departures" => Dict{String, Any}("operating" => Dict{String, Any}(departures)),
    )
    pr_toml(joinpath(directory, "config.toml"), config)
    pr_toml(joinpath(directory, "load_timing.toml"), Dict{String, Any}("script_start" => 100.0, "loaded" => 104.0, "built" => 110.0))
    pr_write(
        joinpath(directory, "timing.csv"),
        "index,wall_s,compile_s,recompile_s,gc_s,bytes,ministeps,report_steps,maxrss_bytes\n" *
            "0,40.0,30.0,0.0,0.0,1,1,1,1000000000\n1,1.5,0.5,0.0,0.0,1,1,1,1500000000\n2,1.0,0.0,0.0,0.0,1,1,1,1200000000\n",
    )
    report = pr_run(root, input["runs"]["pg_report"])
    pr_write(joinpath(report, "targets.csv"), pr_csv(PR_TARGETS_HEADER, targets))
    pr_write(joinpath(report, "observables.csv"), pr_csv(PR_OBSERVABLES_HEADER, observables))
    return root
end

"""
    pr_pending_input() -> Tuple{String, Dict{String, Any}}

A copy of the committed input with no measurement run named (the synthetic roots hold
none), as a path and parsed.
"""
function pr_pending_input()
    path = pr_input_with(input -> (input["measurement"]["run"] = ""))
    return path, TOML.parsefile(path)
end

"""
    pr_snapshot_input(inputs::AbstractDict; change::Function = (input::AbstractDict) -> nothing) -> Tuple{String, Dict{String, Any}}

A copy of the committed input whose `inputs` is a new temporary file holding the snapshot
`inputs`, changed in place by `change(dict)`; its path and parsed form.
"""
function pr_snapshot_input(inputs::AbstractDict; change::Function = (input::AbstractDict) -> nothing)
    snapshot = pr_toml(joinpath(mktempdir(), "plant_reference_inputs.toml"), inputs)
    path = pr_input_with(input -> (input["inputs"] = snapshot; input["measurement"]["run"] = ""; change(input)))
    return path, TOML.parsefile(path)
end

"""
    pr_binding(sandbox::Module, name::Symbol) -> Any

The global `name` of `sandbox`, or of the one module among its globals that defines it
(a tool may include a shared file into a module of its own); an error if neither does.
"""
function pr_binding(sandbox::Module, name::Symbol)
    Base.invokelatest(isdefined, sandbox, name) && return sandbox_global(sandbox, name)
    inner = [
        m for m in (sandbox_global(sandbox, n) for n in Base.invokelatest(names, sandbox; all = true) if Base.invokelatest(isdefined, sandbox, n))
            if m isa Module && m !== sandbox && Base.invokelatest(isdefined, m, name)
    ]
    return sandbox_global(only(inner), name)
end

"""
    pr_error(f::Function) -> Union{Nothing, Exception}

The exception `f()` throws, or `nothing`.
"""
function pr_error(f::Function)
    try
        f()
    catch caught
        return caught
    end
    return nothing
end

@testset "RF1 (a): the nominal plant's 576 members sit on the 7a node grid rebuilt from the launch design, and each carries the P_I departure and t_ads box of the committed 7a cell with the same indices [official-runs plan Sec. 6.4 Method; question 2 (a)]" begin
    output = pr_generate(PR_INPUT)
    input = TOML.parsefile(PR_INPUT)
    (; y_axis, f_axis) = pr_axes()
    @test length(y_axis) == 8 && length(f_axis) == 8
    cells = pr_cells(output)
    @test length(cells) == 8 * 8 * input["cell"]["P_I_levels"] == 576
    # The nominal set is the generated cells outside b1/ (the B1 draws' are RF1 (f)-(i)).
    @test count(p -> occursin(PR_CELL_NAME, basename(p)) && !startswith(p, joinpath("b1", "")), keys(pr_files(output))) == 576
    @test Set((c["feed_node"]["y_feed"], c["feed_node"]["flow_factor"]) for c in values(cells)) == Set(Iterators.product(y_axis, f_axis))
    for (name, config) in cells
        i, j, k = parse.(Int, match(PR_CELL_NAME, name).captures)
        @test (config["feed_node"]["y_feed"], config["feed_node"]["flow_factor"]) == (y_axis[i], f_axis[j])
        c2a = TOML.parsefile(joinpath(PR_C2A, name))
        @test collect(keys(config["departures"])) == ["operating"]
        @test collect(keys(config["departures"]["operating"])) == ["P_I"]
        @test config["departures"]["operating"]["P_I"] == c2a["departures"]["operating"]["P_I"]
        @test config["cell"]["t_ads_low"] == c2a["cell"]["t_ads_low"] && config["cell"]["t_ads_high"] == c2a["cell"]["t_ads_high"]
        @test config["feed_node"] == c2a["feed_node"]
    end
end

@testset "RF1 (b): 0.01 s at the 9 members of the node design_node returns, 0.05 s at the other 567; the node rule lives only in experiments/common/design_node.jl, which the tool and the 7a report include [official-runs plan line 293; RD2]" begin
    output = pr_generate(PR_INPUT)
    input = TOML.parsefile(PR_INPUT)
    design, other = input["cell"]["dt_resolution_design"], input["cell"]["dt_resolution_other"]
    @test design == 0.01 && other == 0.05
    cells = pr_cells(output)
    y_axis = sort!(unique(c["feed_node"]["y_feed"] for c in values(cells)))
    f_axis = sort!(unique(c["feed_node"]["flow_factor"] for c in values(cells)))
    case = only(unique(c["case"] for c in values(cells)))
    rule = pr_design_node()
    # The snapshot is found by following the launch design's [case] nominal pointer.
    @test normpath(joinpath(PR_REPOSITORY, input["design"])) == normpath(PR_DESIGN)
    nominal = call_sandbox(rule, :nominal_decision, TOML.parsefile(pr_nominal_path(input)), case)
    node = call_sandbox(rule, :design_node, (; y_axis, f_axis), nominal)
    # Independent of the moved rule: the design node is that of the nominal 7a cell
    # cell_y7_f7_p5.toml (RD4).
    @test node !== nothing && Tuple(node) == (7, 7)
    at_node = (c::AbstractDict) -> (c["feed_node"]["y_feed"], c["feed_node"]["flow_factor"]) == (y_axis[node[1]], f_axis[node[2]])
    @test count(at_node, values(cells)) == input["cell"]["P_I_levels"] == 9
    for config in values(cells)
        @test config["cell"]["dt_resolution"] === (at_node(config) ? design : other)
    end
    # One rule: the tool's and the 7a report's design_node and two-argument nominal_decision
    # are the methods of experiments/common/design_node.jl, not definitions of their own.
    report = shared_sandbox(PR_REPORT_SCRIPT)
    for sandbox in (pr_tool(), report)
        for (name, types) in ((:design_node, Tuple{NamedTuple, NamedTuple}), (:nominal_decision, Tuple{Dict{String, Any}, Dict{String, Any}}))
            f = pr_binding(sandbox, name)
            file = Base.invokelatest(() -> String(functionloc(which(f, types))[1]))
            @test normpath(file) == normpath(PR_DESIGN_NODE_FILE)
        end
    end
end

@testset "RF1 (c): each member's [numerics] and [css] are the frozen plant's of the launch design (first_dt = first_dt_factor max_dt), and equal model_tables of the retune config at (100, 0.125 s) [official-runs plan Sec. 2.1 Plant; launch design [numerics], [css]; RD14]" begin
    output = pr_generate(PR_INPUT)
    design = TOML.parsefile(PR_DESIGN)
    numerics, css = design["numerics"], design["css"]
    entries = sandbox_global(shared_sandbox(PR_CELL_SCRIPT), :CELL_CSS_ENTRIES)
    same = (a::Any, b::Any) -> a isa AbstractString ? a == b : a === b
    tables = call_sandbox(pr_iso_tool(), :model_tables, TOML.parsefile(PR_RETUNE), numerics["ncells"], numerics["max_dt"])
    for config in values(pr_cells(output))
        n = config["numerics"]
        @test n["ncells"] === numerics["ncells"]
        @test n["max_dt"] === numerics["max_dt"]
        @test n["first_dt"] === numerics["first_dt_factor"] * numerics["max_dt"]
        @test n["nonlinear_tolerance"] === numerics["nonlinear_tolerance"] === css["nonlinear_tolerance"]
        @test n["keep_step_pattern"] === css["keep_step_pattern"]
        @test Set(keys(config["css"])) == Set(entries)
        @test all(key -> same(config["css"][key], css[key]), entries)
        # Consistency with the call that builds them, not an independent source.
        @test config["numerics"] == tables["numerics"] && config["css"] == tables["css"]
    end
end

@testset "RF1 (d): one target 0.90, energy_series = true on every nominal config (decision 2 (a), amended 2026-12-31), every config accepted by the cell, and the nominal t_ads on both grids [RD1; grid_steps; decision 8]" begin
    output = pr_generate(PR_INPUT)
    input = TOML.parsefile(PR_INPUT)
    cell = shared_sandbox(PR_CELL_SCRIPT)
    chain = pr_chain()
    retune = TOML.parsefile(PR_RETUNE)
    t_nom = pr_factor() * table6_operating(retune["case"]["P_L"]).t_ads
    @test input["cell"]["target_purity"] == 0.9
    for config in values(pr_cells(output))
        @test config["cell"]["target_purity"] == input["cell"]["target_purity"]
        @test !haskey(config["cell"], "second_target_purity")
        @test config["cell"]["energy_series"] === true
        settings = call_sandbox(cell, :cell_settings, config)
        @test settings.targets == [0.9] && !settings.second_pending
        @test settings.energy_series === true
        for dt in (input["cell"]["dt_resolution_design"], input["cell"]["dt_resolution_other"])
            @test call_sandbox(chain, :grid_steps, config["cell"]["t_ads_low"], t_nom, dt) isa Integer
        end
    end
end

@testset "RF1 (e): a design feed off the node grid, a resolution <= 0 or off the box grid, an existing output directory, and an unknown, missing or mistyped input table or entry are refused before anything is written, naming the value or entry and its unit [julia-code rule, input validation]" begin
    design = TOML.parsefile(PR_DESIGN)
    for (field, change) in (("y_table", (v::AbstractVector) -> v .+ 1.0e-3), ("flow_table", (v::AbstractVector) -> v .* 0.99))
        moved = deepcopy(design)
        moved["feed"][field] = change(moved["feed"][field])
        moved_path = pr_toml(joinpath(mktempdir(), "design.toml"), moved)
        input = pr_input_with(i -> (i["design"] = moved_path))
        output = joinpath(mktempdir(), "plant_reference")
        caught = pr_error(() -> pr_call(:main, input, output))
        @test caught isa ArgumentError
        @test caught isa ArgumentError && occursin("y_feed", caught.msg) && occursin("flow factor", caught.msg) && occursin("(1)", caught.msg)
        @test !ispath(output)
    end
    for entry in ("dt_resolution_design", "dt_resolution_other"), value in (0.0, -0.05, 0.03)
        input = pr_input_with(i -> (i["cell"][entry] = value))
        output = joinpath(mktempdir(), "plant_reference")
        caught = pr_error(() -> pr_call(:main, input, output))
        @test caught isa ArgumentError && occursin("$value s", caught.msg)
        @test !ispath(output)
    end
    existing = mktempdir()
    @test_throws ArgumentError pr_call(:main, PR_INPUT, existing)
    @test isempty(readdir(existing))

    # The input file's tables and entries (added 2026-12-31, review): an unknown or missing
    # table, an unknown or missing entry and an entry of the wrong type are refused by both
    # steps, naming the table or entry (and the unit where the entry has one), before
    # anything is written and before any run is read.
    pending_path, pending = pr_pending_input()
    root = pr_results(pending)
    cases = (
        ("unknown table", (i::AbstractDict) -> (i["extra"] = Dict{String, Any}("a" => 1)), ["extra"]),
        ("unknown top-level entry", (i::AbstractDict) -> (i["config_directory"] = "x"), ["config_directory"]),
        ("missing table", (i::AbstractDict) -> delete!(i, "batch"), ["[batch]"]),
        ("table given as a value", (i::AbstractDict) -> (i["cluster"] = 2.0), ["cluster", "table"]),
        ("unknown entry", (i::AbstractDict) -> (i["cell"]["dt_resolution"] = 0.01), ["[cell] dt_resolution"]),
        ("missing entry", (i::AbstractDict) -> delete!(i["runs"], "pg_report"), ["[runs] pg_report"]),
        ("missing top-level entry", (i::AbstractDict) -> delete!(i, "retune_config"), ["retune_config"]),
        ("resolution as a string", (i::AbstractDict) -> (i["cell"]["dt_resolution_other"] = "0.05"), ["[cell] dt_resolution_other", "(s)"]),
        ("memory as a float", (i::AbstractDict) -> (i["cluster"]["default_memory_bytes"] = 4.0e9), ["[cluster] default_memory_bytes", "(bytes)"]),
        ("concurrency as a Bool", (i::AbstractDict) -> (i["batch"]["concurrency"] = true), ["[batch] concurrency"]),
        ("key as a number", (i::AbstractDict) -> (i["pg_bar"]["id"] = 7), ["[pg_bar] id"]),
        ("path as a number", (i::AbstractDict) -> (i["design"] = 1), ["design"]),
    )
    @testset "$description" for (description, change, named) in cases
        input = pr_input_with(change; input = pending_path)
        output = joinpath(mktempdir(), "plant_reference")
        caught = pr_error(() -> pr_call(:main, input, output))
        @test caught isa ArgumentError && all(n -> occursin(n, caught.msg), named)
        @test !ispath(output)
        caught = pr_error(() -> pr_call(:snapshot_inputs, input, root))
        @test caught isa ArgumentError && all(n -> occursin(n, caught.msg), named)
    end
    # The committed input and the pending copy pass the check.
    @test pr_call(:read_input, PR_INPUT) == TOML.parsefile(PR_INPUT)
    @test pr_call(:read_input, pending_path) == pending
end

@testset "RF1 (f): [b1] is the plan's four draws, each with 54 members (216 in all), the six on-relation nodes (y_table[i], flow_table[i]) of the launch design at axis indices (i + 1, i + 1) x 9 P_I levels, each equal to the nominal member with the same indices except the isotherm departures and energy_series [plan Sec. 6.4 amended 2026-12-28 and 2027-01-01; RD5; question 2 (a)]" begin
    output = pr_generate(PR_INPUT)
    input = TOML.parsefile(PR_INPUT)
    plants = pr_b1_plants(input)
    @test Set(plants) == Set(PR_PLAN_DRAWS)
    per_draw = pr_members_per_draw(input)
    feed = TOML.parsefile(PR_DESIGN)["feed"]
    nodes = collect(zip(feed["y_table"], feed["flow_table"]))
    @test length(nodes) == 6
    (; y_axis, f_axis) = pr_axes()
    @test all(i -> (y_axis[i + 1], f_axis[i + 1]) == nodes[i], eachindex(nodes))
    n_P = input["cell"]["P_I_levels"]
    names = Set("cell_y$(i + 1)_f$(i + 1)_p$(k).toml" for i in eachindex(nodes) for k in 1:n_P)
    nominal = pr_cells(output)
    @test Set(readdir(joinpath(output, "b1"))) == Set(plants)
    members = 0
    for plant in plants
        cells = pr_b1_cells(output, plant)
        @test length(cells) == per_draw
        @test Set(keys(cells)) == names
        # Nothing else in the draw's directory but its cells and its Mac batch file (RF3 (c)).
        @test Set(readdir(joinpath(output, "b1", plant))) == union(names, Set(["batch.toml"]))
        members += length(cells)
        for (name, config) in cells
            i, j, _ = parse.(Int, match(PR_CELL_NAME, name).captures)
            @test i == j && (config["feed_node"]["y_feed"], config["feed_node"]["flow_factor"]) == nodes[i - 1]
            # Every key of the nominal member but the isotherm departures and energy_series:
            # the feed node, the P_I departure, the t_ads box, the resolution pattern,
            # [numerics], [css], [case] and the seed.
            stripped = deepcopy(config)
            delete!(stripped["departures"], "isotherm")
            delete!(stripped["cell"], "energy_series")
            reference = deepcopy(nominal[name])
            delete!(reference["cell"], "energy_series")
            @test stripped == reference
        end
    end
    # The plan's counts (Sec. 6.4 amended 2026-12-28): 54 per draw, 216 for its four draws.
    @test per_draw == 54
    @test members == length(PR_PLAN_DRAWS) * per_draw == 216
end

@testset "RF1 (g): each B1 config's isotherm departures are january_plant_factors(launch, January [[new_plants]])[plant], field by field and bitwise after the TOML round trip, over exactly [mismatch] fields; each draw is listed with the same factors in its run list, the January one for its [[new_plants]] and the launch one for the launch plants [mismatch_factors; January plan Sec. 3.1, JC1; plan Sec. 6.4 amended 2027-01-01]" begin
    output = pr_generate(PR_INPUT)
    input = TOML.parsefile(PR_INPUT)
    launch = TOML.parsefile(PR_DESIGN)
    january = pr_january_design(input)
    @test january["launch_design"] == input["design"]
    factors = pr_draw_factors(input)
    fields = String.(launch["mismatch"]["fields"])
    @test length(fields) == 5
    new_plants = Set(String(p["name"]) for p in january["new_plants"])
    run_lists = Dict(
        path => Dict(p["name"] => get(p, "departures", Dict{String, Any}()) for p in TOML.parsefile(path)["plants"])
            for path in (PR_RUN_LIST, PR_JANUARY_RUN_LIST)
    )
    for plant in pr_b1_plants(input)
        expected = Dict(factors[plant])
        @test Set(keys(expected)) == Set(fields)
        # A consistency check: the launch or January configs read the same draw; a draw
        # missing from its run list fails here rather than skipping the check.
        listed = run_lists[plant in new_plants ? PR_JANUARY_RUN_LIST : PR_RUN_LIST]
        @test haskey(listed, plant)
        for config in values(pr_b1_cells(output, plant))
            flat = pr_flat(config["departures"]["isotherm"], "isotherm")
            @test Set(keys(flat)) == Set(fields)
            @test all(field -> flat[field] === expected[field], fields)
            @test haskey(listed, plant) && all(field -> flat[field] === listed[plant][field], fields)
        end
    end
end

@testset "RF1 (h): B1 configs carry exactly the 5 isotherm departures and operating.P_I, no t_ads, y_feed or v_feed departure, energy_series = false, and are accepted by the cell, whose applied list names those six inputs with their factors [iso_purity_cell.jl:249-261; parameters.jl apply_departures; plan Sec. 6.4 amended 2026-12-28]" begin
    output = pr_generate(PR_INPUT)
    input = TOML.parsefile(PR_INPUT)
    launch = TOML.parsefile(PR_DESIGN)
    factors = pr_draw_factors(input)
    fields = String.(launch["mismatch"]["fields"])
    cell = shared_sandbox(PR_CELL_SCRIPT)
    nominal = pr_cells(output)
    for plant in pr_b1_plants(input)
        expected = Dict(factors[plant])
        for (name, config) in pr_b1_cells(output, plant)
            flat = pr_flat(config["departures"])
            @test Set(keys(flat)) == union(Set(fields), Set(["operating.P_I"]))
            @test !any(key -> haskey(flat, key), ("operating.t_ads", "operating.y_feed", "operating.v_feed"))
            @test config["cell"]["energy_series"] === false
            @test call_sandbox(cell, :cell_settings, config).energy_series === false
            departures = call_sandbox(cell, :config_departures, config)
            _, applied = apply_departures(call_sandbox(cell, :case_parameters, config), departures)
            applied_factors = Dict(CO2CaptureAdsorptionModels.departure_name(d) => d.factor for d in applied)
            @test length(applied) == 6 && Set(keys(applied_factors)) == Set(keys(flat))
            @test all(field -> applied_factors[field] === expected[field], fields)
            @test applied_factors["operating.P_I"] === nominal[name]["departures"]["operating"]["P_I"]
        end
    end
end

@testset "RF1 (i): a [b1] plant in neither the launch [[plants]] nor the January [[new_plants]], at level none, named twice, non-string or empty, an unknown [b1] entry, and a January design of another launch design are refused before anything is written, naming the entry and its value [julia-code rule, input validation; plan Sec. 6.4 amended 2026-12-28 and 2027-01-01]" begin
    # A January design whose launch_design is not the input's design.
    january = pr_january_design(TOML.parsefile(PR_INPUT))
    january["launch_design"] = "tools/mpc_training_design.toml"
    other_january = pr_toml(joinpath(mktempdir(), "closed_loop_design_january.toml"), january)
    cases = (
        ((b1::AbstractDict) -> (b1["plants"] = ["mild1", "mild99"]), ["plants", "mild99", "[[plants]]", "[[new_plants]]"]),
        ((b1::AbstractDict) -> (b1["plants"] = ["nominal"]), ["plants", "nominal", "\"none\"", "nominal grid"]),
        ((b1::AbstractDict) -> (b1["plants"] = ["severe1", "mild1", "severe1"]), ["plants", "severe1", "twice"]),
        ((b1::AbstractDict) -> (b1["levels"] = ["mild"]), ["[b1] levels", "[\"mild\"]"]),
        ((b1::AbstractDict) -> (b1["plants"] = ["mild1", 17]), ["plants", "17"]),
        ((b1::AbstractDict) -> (b1["plants"] = ["mild1", ""]), ["plants", "\"\""]),
        (
            (b1::AbstractDict) -> (b1["january_design"] = other_january),
            ["january_design", other_january, "launch_design", "tools/mpc_training_design.toml", "tools/mpc_training_design_launch.toml"],
        ),
    )
    for (change, words) in cases
        input = pr_input_with(i -> change(i["b1"]))
        output = joinpath(mktempdir(), "plant_reference")
        caught = pr_error(() -> pr_call(:main, input, output))
        @test caught isa ArgumentError
        @test caught isa ArgumentError && all(word -> occursin(word, caught.msg), words)
        @test !ispath(output)
    end
end

@testset "RF2: regeneration is byte-identical, and the committed configs, batch files and manifests of the nominal grid and of each [b1] draw are what the tool writes from the committed snapshot [IP4 (b) precedent; plan Sec. 6.4 amended 2026-12-28]" begin
    first_output, second_output = pr_generate(PR_INPUT), pr_generate(PR_INPUT)
    @test pr_files(first_output) == pr_files(second_output)
    committed = pr_files(PR_COMMITTED)
    @test pr_files(first_output) == committed
    # For each draw of [b1] plants: its configs, Mac batch file and manifest are committed.
    input = TOML.parsefile(PR_INPUT)
    for plant in pr_b1_plants(input)
        @test count(p -> startswith(p, joinpath("b1", plant, "cell_")), keys(committed)) == pr_members_per_draw(input)
        @test haskey(committed, joinpath("b1", plant, "batch.toml"))
        @test haskey(committed, joinpath("cluster", "plant_reference_b1_$plant.toml"))
    end
end

@testset "RF3 (a): the snapshot records the plant run's timing basis, [ratio] copied from tools/iso_purity_inputs.toml with its SHA-256, basis_cycle_s from the row and the checked t_ads factor, the PG bar's row at the plant numerics, and a measured run's config and provenance SHA-256; refusals [plan Sec. 4 (amended 2026-12-18); IP4 (d) precedent; decision 5; RD11; decision 8]" begin
    input_path, input = pr_pending_input()
    snapshot = (root::AbstractString) -> pr_call(:snapshot_inputs, input_path, root)
    root = pr_results(input)
    s = snapshot(root)
    plant = joinpath(root, input["runs"]["plant_run"])
    report = joinpath(root, input["runs"]["pg_report"])
    retune = TOML.parsefile(PR_RETUNE)
    # [timing]: closed form of the synthetic rows (binary fractions).
    timing = s["timing"]
    @test timing["run"] == input["runs"]["plant_run"]
    @test timing["load_build_s"] == 10.0 && timing["compile_s"] == 30.5 && timing["solve_s"] == 12.0
    @test timing["maxrss_bytes"] == 1500000000
    @test timing["timing_csv_sha256"] == pr_sha(joinpath(plant, "timing.csv"))
    @test timing["load_timing_sha256"] == pr_sha(joinpath(plant, "load_timing.toml"))
    @test timing["config_sha256"] == pr_sha(joinpath(plant, "config.toml"))
    # basis_cycle_s: the cycle of the run's parameters, the row with its checked t_ads factor.
    p, _ = apply_departures(haghpanah2013_parameters(table6_operating(retune["case"]["P_L"])), [(:operating, :t_ads) => pr_factor()])
    o = p.operating
    @test timing["basis_cycle_s"] === o.t_press + o.t_ads + o.t_bd + o.t_evac
    @test timing["basis_cycle_s"] != 100.0
    # [ratio]: copied bitwise, with its source and that file's SHA-256.
    iso_ratio = TOML.parsefile(PR_ISO_INPUTS)["ratio"]
    @test s["ratio"]["source"] == input["ratio"]["source"] == "tools/iso_purity_inputs.toml"
    @test s["ratio"]["source_sha256"] == pr_sha(PR_ISO_INPUTS)
    @test Set(keys(s["ratio"])) == union(Set(keys(iso_ratio)), Set(["source", "source_sha256"]))
    for (key, value) in iso_ratio
        @test value isa AbstractString ? s["ratio"][key] == value : s["ratio"][key] === value
    end
    # [pg_bar]: the row keyed on (combined, route, id, ncells, max_dt_s) at the plant numerics.
    pg = s["pg_bar"]
    @test pg["report_run"] == input["runs"]["pg_report"]
    @test pg["targets_csv_sha256"] == pr_sha(joinpath(report, "targets.csv"))
    @test pg["observables_csv_sha256"] == pr_sha(joinpath(report, "observables.csv"))
    # The key's (ncells, max_dt_s) are the generated nominal configs' [numerics] (RF3 (a)).
    generated = pr_cells(pr_generate(first(pr_snapshot_input(s))))
    plant_numerics = only(unique((c["numerics"]["ncells"], c["numerics"]["max_dt"]) for c in values(generated)))
    @test pg["ncells"] === plant_numerics[1] && pg["max_dt_s"] === plant_numerics[2]
    @test pg["bar"] === 1024.0 && pg["note"] == "note at 100" && pg["unit"] == "J/kg" && pg["run"] == "css_cycle_PG100"
    @test pg["value"] === 1048576.0 && pg["value_unit"] == "J/kg"
    @test s["measurement"]["status"] == "pending" && s["measurement"]["member"] == input["measurement"]["member"]
    # An empty bar is kept as the empty string (ER4 (c), (d)).
    empty_bar = snapshot(pr_results(input; targets = [pr_target_row(; bar = ""); PR_TARGET_ROWS[2:end]]))
    @test empty_bar["pg_bar"]["bar"] == "" && empty_bar["pg_bar"]["note"] == "note at 100"

    # Refusals of the plant run.
    @test_throws ArgumentError snapshot(pr_results(input; dirty = true))
    @test_throws ArgumentError snapshot(pr_results(input; finished = false))
    caught = pr_error(() -> snapshot(pr_results(input; ncells = 50)))
    @test caught isa ArgumentError && occursin(r"\b50\b", caught.msg) && occursin(r"\b100\b", caught.msg)
    # A plant run at another max_dt, 0.0625 s against the plant's 0.125 s, naming both.
    caught = pr_error(() -> snapshot(pr_results(input; max_dt = 0.0625)))
    @test caught isa ArgumentError && occursin("0.0625", caught.msg) && occursin(repr(retune["numerics"]["max_dt"]), caught.msg)
    caught = pr_error(() -> snapshot(pr_results(input; departures = Dict("t_ads" => 0.9))))
    @test caught isa ArgumentError && occursin(input["runs"]["plant_run"], caught.msg) && occursin(r"\b0\.9\b", caught.msg)
    # An extra departure beside t_ads, naming the run and the departure.
    caught = pr_error(() -> snapshot(pr_results(input; departures = Dict("t_ads" => pr_factor(), "v_feed" => 0.9))))
    @test caught isa ArgumentError && occursin(input["runs"]["plant_run"], caught.msg) && occursin("v_feed", caught.msg)
    # Refusals of the PG report: no keyed row, two, and a unit other than J/kg, in either file.
    @test_throws ArgumentError snapshot(pr_results(input; targets = PR_TARGET_ROWS[2:end]))
    @test_throws ArgumentError snapshot(pr_results(input; targets = [PR_TARGET_ROWS; [pr_target_row()]]))
    @test_throws ArgumentError snapshot(pr_results(input; observables = PR_OBSERVABLE_ROWS[2:end]))
    @test_throws ArgumentError snapshot(pr_results(input; observables = [PR_OBSERVABLE_ROWS; [pr_observable_row()]]))
    for (targets, observables) in (
            ([pr_target_row(; unit = "kWh/t"); PR_TARGET_ROWS[2:end]], PR_OBSERVABLE_ROWS),
            (PR_TARGET_ROWS, [pr_observable_row(; unit = "kWh/t"); PR_OBSERVABLE_ROWS[2:end]]),
        )
        caught = pr_error(() -> snapshot(pr_results(input; targets, observables)))
        @test caught isa ArgumentError && occursin("kWh/t", caught.msg)
    end
    # A file whose SHA-256 changed since the snapshot is refused, naming it.
    @test pr_call(:verify_snapshot, s, root) === nothing
    for file in (
            joinpath(plant, "timing.csv"), joinpath(plant, "load_timing.toml"), joinpath(plant, "config.toml"),
            joinpath(report, "targets.csv"), joinpath(report, "observables.csv"),
        )
        changed_root = mktempdir()
        cp(root, changed_root; force = true)
        changed = joinpath(changed_root, relpath(file, root))
        write(changed, read(changed, String) * "\n")
        caught = pr_error(() -> pr_call(:verify_snapshot, s, changed_root))
        @test caught isa ArgumentError && occursin(basename(file), caught.msg)
    end
    # A measurement run named in the input: the snapshot records the SHA-256 of its config and
    # of its provenance, and a change to either since the snapshot is refused, naming it
    # (added 2026-12-31, review).
    measurement_run = "iso_purity_cell_20270101T000000.000Z_0000000"
    measured_root = mktempdir()
    cp(root, measured_root; force = true)
    measurement_directory = mkpath(joinpath(measured_root, measurement_run))
    pr_toml(
        joinpath(measurement_directory, "provenance.toml"),
        Dict{String, Any}("dirty" => false, "start_time" => "t0", "end_time" => "t1", "maxrss_bytes" => 5_000_000_000),
    )
    pr_write(joinpath(measurement_directory, "config.toml"), "seed = 1\n")
    measured_input = pr_input_with(i -> (i["measurement"]["run"] = measurement_run); input = input_path)
    m_snapshot = pr_call(:snapshot_inputs, measured_input, measured_root)
    @test m_snapshot["measurement"]["status"] == "read" && m_snapshot["measurement"]["run"] == measurement_run
    @test m_snapshot["measurement"]["maxrss_bytes"] == 5_000_000_000
    @test m_snapshot["measurement"]["config_sha256"] == pr_sha(joinpath(measurement_directory, "config.toml"))
    @test m_snapshot["measurement"]["provenance_sha256"] == pr_sha(joinpath(measurement_directory, "provenance.toml"))
    @test pr_call(:verify_snapshot, m_snapshot, measured_root) === nothing
    for name in ("config.toml", "provenance.toml")
        changed_root = mktempdir()
        cp(measured_root, changed_root; force = true)
        changed = joinpath(changed_root, measurement_run, name)
        write(changed, read(changed, String) * "\n")
        caught = pr_error(() -> pr_call(:verify_snapshot, m_snapshot, changed_root))
        @test caught isa ArgumentError && occursin(joinpath(measurement_run, name), caught.msg)
    end

    # The configs step refuses a stale [ratio] source, a measurement member that is not a
    # 7b config, and a measurement run whose config is not the member's as generated.
    stale = deepcopy(s)
    stale["ratio"]["source_sha256"] = "0"^64
    @test_throws ArgumentError pr_generate(first(pr_snapshot_input(stale)))
    # The bad member in both the snapshot and the input, so that only membership can refuse it.
    bad_member = deepcopy(s)
    bad_member["measurement"]["member"] = "cell_y9_f1_p1"
    caught = pr_error(() -> pr_generate(first(pr_snapshot_input(bad_member; change = (i::AbstractDict) -> (i["measurement"]["member"] = "cell_y9_f1_p1")))))
    @test caught isa ArgumentError && occursin("cell_y9_f1_p1", caught.msg)
    measured = deepcopy(s)
    measured["measurement"] = Dict{String, Any}(
        "status" => "read", "member" => input["measurement"]["member"], "run" => "iso_purity_cell_20270101T000000.000Z_0000000",
        "maxrss_bytes" => 5_000_000_000, "config_sha256" => "0"^64,
    )
    @test_throws ArgumentError pr_generate(first(pr_snapshot_input(measured)))
end

@testset "RF3 (b): bounds 15 at the design node and 13 elsewhere; walltime_s the IP4 (d) closed form on the larger bound with the snapshot's plant basis; core-hours per resolution class; memory PROVISIONAL until a measured 7b member is read [plan Sec. 4; IP4 (d)]" begin
    input_path, input = pr_pending_input()
    s = pr_call(:snapshot_inputs, input_path, pr_results(input))
    path, input = pr_snapshot_input(s)
    output = pr_generate(path)
    cells = pr_cells(output)
    retune = TOML.parsefile(PR_RETUNE)
    row = table6_operating(retune["case"]["P_L"])
    chain = pr_chain()
    # Grid counts from the committed C2a box (cell_y7_f7_p5.toml t_ads_low/high) and the
    # plan's resolutions, 0.01 s at the design node and 0.05 s elsewhere (plan line 293).
    box = TOML.parsefile(joinpath(PR_C2A, "cell_y7_f7_p5.toml"))["cell"]
    t_low, t_high = box["t_ads_low"], box["t_ads_high"]
    @test cells["cell_y7_f7_p5.toml"]["cell"]["t_ads_low"] == t_low && cells["cell_y7_f7_p5.toml"]["cell"]["t_ads_high"] == t_high
    n_design = round(Int, (t_high - t_low) / 0.01)
    n_other = round(Int, (t_high - t_low) / 0.05)
    @test call_sandbox(chain, :chain_evaluation_bound, n_design, 1) == 15
    @test call_sandbox(chain, :chain_evaluation_bound, n_other, 1) == 13
    timing, ratio, cluster = s["timing"], s["ratio"], input["cluster"]
    scale = (row.t_press + t_high + row.t_bd + row.t_evac) / timing["basis_cycle_s"]
    cluster_s = (e::Integer) -> (timing["load_build_s"] + timing["compile_s"] + e * scale * timing["solve_s"]) * ratio["time_ratio"]
    walltime = ceil(Int, cluster_s(15) * cluster["safety_factor"])
    memory = max(cluster["default_memory_bytes"], PR_MIB * ceil(Int, timing["maxrss_bytes"] * max(1.0, ratio["maxrss_ratio"]) / ratio["memory_fraction"] / PR_MIB))
    projected = pr_call(:projection, input, s)
    @test projected.evaluations_design == 15 && projected.evaluations_other == 13
    @test projected.walltime_s == walltime
    @test projected.core_hours_design == 9 * cluster_s(15) / 3600
    @test projected.core_hours_other == 567 * cluster_s(13) / 3600
    @test !projected.measured && projected.memory_bytes == memory
    manifest_path = joinpath(output, "cluster", "plant_reference.toml")
    manifest = TOML.parsefile(manifest_path)
    @test manifest["job"]["walltime_s"] == walltime && manifest["job"]["memory_bytes"] == memory
    @test occursin("PROVISIONAL", read(manifest_path, String))
    # Swapped resolutions (0.05 s at the design node, 0.01 s elsewhere): the other class's
    # bound, 15, gives the longer time, and walltime_s is the same closed form on it.
    swapped = deepcopy(input)
    swapped["cell"]["dt_resolution_design"], swapped["cell"]["dt_resolution_other"] = input["cell"]["dt_resolution_other"], input["cell"]["dt_resolution_design"]
    swapped_projection = pr_call(:projection, swapped, s)
    @test swapped_projection.evaluations_design == 13 && swapped_projection.evaluations_other == 15
    @test swapped_projection.cluster_s_other > swapped_projection.cluster_s_design
    @test swapped_projection.walltime_s == walltime
    array = pr_module(:array_manifest, joinpath(PR_REPOSITORY, "experiments", "common", "array_manifest.jl"))
    @test call_sandbox(array, :job_resources, manifest) isa NamedTuple
    configs = [m["config"] for m in manifest["members"]]
    @test allunique(configs) && length(configs) == 576
    @test Set(basename.(configs)) == Set(keys(cells))
    @test all(m -> m["script"] == "experiments/iso_purity_cell.jl" && m["replicates"] == 1, manifest["members"])
    # A measured member read into the snapshot: its peak is the memory basis, no PROVISIONAL label.
    member = input["measurement"]["member"]
    measured = deepcopy(s)
    measured["measurement"] = Dict{String, Any}(
        "status" => "read", "member" => member, "run" => "iso_purity_cell_20270101T000000.000Z_0000000",
        "maxrss_bytes" => 5_000_000_000, "config_sha256" => pr_sha(joinpath(output, "$member.toml")),
    )
    # The same input file, so that the member's header (which names the snapshot) is unchanged.
    pr_toml(input["inputs"], measured)
    measured_output = pr_generate(path)
    measured_manifest = joinpath(measured_output, "cluster", "plant_reference.toml")
    @test TOML.parsefile(measured_manifest)["job"]["memory_bytes"] ==
        max(cluster["default_memory_bytes"], PR_MIB * ceil(Int, 5_000_000_000 * max(1.0, ratio["maxrss_ratio"]) / ratio["memory_fraction"] / PR_MIB))
    @test !occursin("PROVISIONAL", read(measured_manifest, String))
    @test TOML.parsefile(measured_manifest)["job"]["walltime_s"] == walltime
end

@testset "RF3 (c): plant_reference/batch.toml lists the 576 nominal members once each, at the input's concurrency, in experiments/launch.jl's schema [plan line 10; RD7]" begin
    output = pr_generate(PR_INPUT)
    input = TOML.parsefile(PR_INPUT)
    batch = TOML.parsefile(joinpath(output, "batch.toml"))
    phase = only(batch["phases"])
    @test phase["concurrency"] == input["batch"]["concurrency"]
    members = phase["members"]
    configs = [m["config"] for m in members]
    @test allunique(configs) && length(configs) == 576
    @test Set(configs) == Set("$(input["config_dir"])/$name" for name in keys(pr_cells(output)))
    @test all(m -> m["script"] == "experiments/iso_purity_cell.jl" && m["replicates"] == 1, members)
    @test !any(c -> occursin("/b1/", c), configs)
end

@testset "RF3 (c), B1 part: each draw's b1/<plant>/batch.toml lists its 54 members once each, at the input's concurrency, in the nominal batch file's schema; no config is in two batch files [plan line 10; RD7; plan Sec. 6.4 amended 2026-12-28]" begin
    output = pr_generate(PR_INPUT)
    input = TOML.parsefile(PR_INPUT)
    nominal = TOML.parsefile(joinpath(output, "batch.toml"))
    listed = [m["config"] for m in only(nominal["phases"])["members"]]
    for plant in pr_b1_plants(input)
        batch = TOML.parsefile(joinpath(output, "b1", plant, "batch.toml"))
        @test Set(keys(batch)) == Set(keys(nominal)) && batch["seed"] == nominal["seed"] && batch["prepare"] == nominal["prepare"]
        phase = only(batch["phases"])
        @test phase["concurrency"] == input["batch"]["concurrency"]
        configs = [m["config"] for m in phase["members"]]
        @test allunique(configs) && length(configs) == pr_members_per_draw(input)
        @test Set(configs) == Set("$(input["config_dir"])/b1/$plant/$name" for name in keys(pr_b1_cells(output, plant)))
        @test all(m -> m["script"] == "experiments/iso_purity_cell.jl" && m["replicates"] == 1, phase["members"])
        append!(listed, configs)
    end
    @test allunique(listed)
end

@testset "RF3 (d): one manifest per draw, cluster/plant_reference_b1_<plant>.toml, lists its 54 configs once each in the nominal manifest's schema; walltime_s the RF3 (b) closed form on the bound 15; core-hours 1 x n_P members at 0.01 s and 5 x n_P at 0.05 s; memory PROVISIONAL [plan Sec. 4; RF3 (b); RF1 (f); IP4 (d)]" begin
    input_path, input = pr_pending_input()
    s = pr_call(:snapshot_inputs, input_path, pr_results(input))
    path, input = pr_snapshot_input(s)
    output = pr_generate(path)
    retune = TOML.parsefile(PR_RETUNE)
    row = table6_operating(retune["case"]["P_L"])
    chain = pr_chain()
    # As RF3 (b): the committed C2a box and the plan's resolutions (plan line 293).
    box = TOML.parsefile(joinpath(PR_C2A, "cell_y7_f7_p5.toml"))["cell"]
    t_low, t_high = box["t_ads_low"], box["t_ads_high"]
    @test call_sandbox(chain, :chain_evaluation_bound, round(Int, (t_high - t_low) / 0.01), 1) == 15
    @test call_sandbox(chain, :chain_evaluation_bound, round(Int, (t_high - t_low) / 0.05), 1) == 13
    timing, ratio, cluster = s["timing"], s["ratio"], input["cluster"]
    scale = (row.t_press + t_high + row.t_bd + row.t_evac) / timing["basis_cycle_s"]
    cluster_s = (e::Integer) -> (timing["load_build_s"] + timing["compile_s"] + e * scale * timing["solve_s"]) * ratio["time_ratio"]
    walltime = ceil(Int, cluster_s(15) * cluster["safety_factor"])
    memory = max(cluster["default_memory_bytes"], PR_MIB * ceil(Int, timing["maxrss_bytes"] * max(1.0, ratio["maxrss_ratio"]) / ratio["memory_fraction"] / PR_MIB))
    # RF1 (f)'s closed form: the six on-relation nodes of the launch design, one of them the
    # design node, each with the input's n_P levels.
    n_P = input["cell"]["P_I_levels"]
    n_nodes = length(TOML.parsefile(PR_DESIGN)["feed"]["y_table"])
    projected = pr_call(:draw_projection, input, s)
    @test projected.evaluations_design == 15 && projected.evaluations_other == 13
    @test projected.walltime_s == walltime
    @test projected.members_design == 1 * n_P && projected.members_other == (n_nodes - 1) * n_P
    @test projected.core_hours_design == 1 * n_P * cluster_s(15) / 3600
    @test projected.core_hours_other == (n_nodes - 1) * n_P * cluster_s(13) / 3600
    @test !projected.measured && projected.memory_bytes == memory
    nominal = TOML.parsefile(joinpath(output, "cluster", "plant_reference.toml"))
    array = pr_module(:array_manifest, joinpath(PR_REPOSITORY, "experiments", "common", "array_manifest.jl"))
    plants = pr_b1_plants(input)
    @test Set(filter(startswith("plant_reference_b1_"), readdir(joinpath(output, "cluster")))) == Set("plant_reference_b1_$plant.toml" for plant in plants)
    for plant in plants
        manifest_path = joinpath(output, "cluster", "plant_reference_b1_$plant.toml")
        manifest = TOML.parsefile(manifest_path)
        @test Set(keys(manifest)) == Set(keys(nominal)) && manifest["seed"] == nominal["seed"]
        @test manifest["job"]["walltime_s"] == walltime && manifest["job"]["memory_bytes"] == memory
        text = read(manifest_path, String)
        @test occursin("PROVISIONAL", text)
        @test occursin(string(1 * n_P * cluster_s(15) / 3600), text) && occursin(string((n_nodes - 1) * n_P * cluster_s(13) / 3600), text)
        @test call_sandbox(array, :job_resources, manifest) isa NamedTuple
        configs = [m["config"] for m in manifest["members"]]
        @test allunique(configs) && length(configs) == pr_members_per_draw(input)
        @test Set(configs) == Set("$(input["config_dir"])/b1/$plant/$name" for name in keys(pr_b1_cells(output, plant)))
        @test all(m -> m["script"] == "experiments/iso_purity_cell.jl" && m["replicates"] == 1, manifest["members"])
    end
end
