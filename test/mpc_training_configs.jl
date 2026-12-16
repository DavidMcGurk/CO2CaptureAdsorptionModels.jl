# Tests TD1 and TD8 of docs/plans/mpc-interface-and-training-data.md, Sec. 4: the config
# tool tools/mpc_training_configs.jl (W12), run into mktempdir(), reproduces the committed
# experiments/configs/mpc_training/pilot/ byte for byte from tools/mpc_training_design.toml,
# and every config, the run list, the launcher batch config and the array manifest carry
# what the design file says (TD1); the feed trajectories of the generated configs,
# regenerated from their seeds without simulation, keep the held-out range (TD8). Expected
# values are computed here from the design file and the verified package functions
# (Table 6, the feed family of TD9), independently of the tool. Nothing is simulated; the
# tool writes only under mktempdir().
#
# Interfaces these tests fix, where the plan names none (Sec. 2.11, B1, B4; Sec. 8,
# default 5):
# - tools/mpc_training_configs.jl defines `main(design_path, output) -> Vector{String}`,
#   the paths written into the empty or absent directory `output`: `<stem>.toml` per run
#   of the design's [[runs]], `run_list.toml` (per run its stem, design name, plant,
#   policy, class, length, cycles, seed, first candidate seed and rejections; per plant
#   its departures; the gaps), `batch/mpc_training_<set>.toml` (launcher) and
#   `cluster/mpc_training_<set>.toml` (array manifest).
# - The run kinds of the pilot's P4 and P6 (plan Sec. 2.12): a run of policy "nominal"
#   (`[excitation] policy = "nominal"`) with `feed = "constant"` (`[feed] kind =
#   "constant"`), optionally `layout = "mocca"` (`[layout] mode = "mocca"`); and a restart,
#   `restart_from` (an earlier run) and `restart_cycle`, whose config is that run's with
#   `[initial] route = "state"`, its config's repository path as `source_config` and the
#   cycle, and no `[css]`, its stem counted in the source's class. Restarts run after
#   their sources: the batch's second phase, and a second array manifest
#   `cluster/mpc_training_<set>_restart.toml` submitted after the first.
# - Stems `mpc_train_<set>_<class>_r<k>`, k counting the runs of a class in design order.
# - Run r (from 1) tries the seeds start + (r - 1) stride + j, j = 0, 1, ...; a run with
#   `seed_from` takes that run's seed. The mismatch factors of a plant at level L are
#   1 + h_L (2u - 1), u one rand() of StableRNG(design seed) per field, plants in order.
# - The held-out range `[held_out] y_feed = [lo, hi]` is the open interval lo < y_feed < hi,
#   at either edge of the feed range: a training y_range ending at or below lo or starting
#   at or above hi, and every test trajectory with a value inside it.
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(TD1_DESIGN)
    const TD1_ROOT = pkgdir(CO2CaptureAdsorptionModels)
    const TD1_DESIGN = joinpath(TD1_ROOT, "tools", "mpc_training_design.toml")
    const TD1_COMMITTED = joinpath(TD1_ROOT, "experiments", "configs", "mpc_training", "pilot")
    const TD1_SCRIPT = "experiments/mpc_training.jl"
    const TD1_SANDBOXES = Dict{String, Module}()
end

"""
    td1_sandbox(path::AbstractString) -> Module

A module with the file at `path` (relative to the repository) included, built once and
shared.
"""
function td1_sandbox(path::AbstractString)
    return get!(TD1_SANDBOXES, path) do
        sandbox = Module(gensym(:td1))
        Base.include(sandbox, joinpath(TD1_ROOT, path))
        sandbox
    end
end

"""
    td1_generate(design::AbstractString, output::AbstractString) -> Vector{String}

The tool's `main(design, output)`.
"""
td1_generate(design::AbstractString, output::AbstractString) =
    call_sandbox(td1_sandbox(joinpath("tools", "mpc_training_configs.jl")), :main, design, output)

"""
    td1_tree_files(directory::AbstractString) -> Dict{String, Vector{UInt8}}

Every file under `directory` by its path relative to it, with its bytes; empty if the
directory does not exist.
"""
function td1_tree_files(directory::AbstractString)
    files = Dict{String, Vector{UInt8}}()
    isdir(directory) || return files
    for (path, _, names) in walkdir(directory), name in names
        files[relpath(joinpath(path, name), directory)] = read(joinpath(path, name))
    end
    return files
end

"""
    td1_training(name::Symbol, args::Any...) -> Any

Call `name` of experiments/mpc_training.jl in the shared sandbox.
"""
td1_training(name::Symbol, args::Any...) = call_sandbox(td1_sandbox(TD1_SCRIPT), name, args...)

"""
    td1_expected_runs(design::AbstractDict) -> Vector{NamedTuple}

The runs of the design file in order, with the stem of default 5 (k counting the runs of
a class) and the candidate seeds of run r.
"""
function td1_expected_runs(design::AbstractDict)
    seeds = design["seeds"]
    counts = Dict{String, Int}()
    specs = Dict{String, AbstractDict}()
    return map(enumerate(design["runs"])) do (r, given)
        # A restart takes everything but its name from the run it restarts.
        run = haskey(given, "restart_from") ? merge(specs[given["restart_from"]], given) : given
        specs[run["name"]] = run
        k = counts[run["class"]] = get(counts, run["class"], 0) + 1
        stem = "mpc_train_$(design["set"])_$(run["class"])_r$k"
        first_candidate = seeds["start"] + (r - 1) * seeds["stride"]
        candidates = first_candidate .+ (0:(seeds["attempts"] - 1))
        (; r, stem, run, candidates)
    end
end

"""
    td1_mismatch(design::AbstractDict) -> Dict{String, Dict{String, Float64}}

Per plant, the factor of each mismatch field: StableRNG(design seed), plants in order,
fields in order, 1 + h (2 rand() - 1) for a plant whose level is not "none".
"""
function td1_mismatch(design::AbstractDict)
    rng = StableRNG(design["seed"])
    factors = Dict{String, Dict{String, Float64}}()
    for plant in design["plants"]
        factors[plant["name"]] = Dict{String, Float64}()
        plant["level"] == "none" && continue
        h = design["mismatch"]["levels"][plant["level"]]
        for field in design["mismatch"]["fields"]
            factors[plant["name"]][field] = 1 + h * (2 * rand(rng) - 1)
        end
    end
    return factors
end

"""
    td1_departures(config::AbstractDict) -> Dict{String, Float64}

The `[departures]` of a parsed config, flattened to "group.field" and
"group.field.component" keys.
"""
function td1_departures(config::AbstractDict)
    flat = Dict{String, Float64}()
    for (group, fields) in config["departures"], (field, entry) in fields
        if entry isa AbstractDict
            for (component, factor) in entry
                flat["$group.$field.$component"] = factor
            end
        else
            flat["$group.$field"] = entry
        end
    end
    return flat
end

"""
    td1_nearest_grid_time(t::Real, max_dt::Real) -> Float64

The multiple of `max_dt` (s) nearest `t` (s), the earlier of two equally near.
"""
function td1_nearest_grid_time(t::Real, max_dt::Real)
    k = 0
    while (k + 1) * max_dt <= t
        k += 1
    end
    lower, upper = k * max_dt, (k + 1) * max_dt
    return t - lower <= upper - t ? lower : upper
end

"""
    td1_trajectory(rng::StableRNG, design::FeedDesign) -> NamedTuple

The parametric feed of plan Sec. 2.11 composed here from the family's parts (TD9): the
load breakpoints, then n innovation pairs, the AR(1) noises from a stationary start, the
load relation at each hold start; `(; t, y_feed, flow_factor)`, nothing checked.
"""
function td1_trajectory(rng::StableRNG, design::FeedDesign)
    n = ceil(Int, design.duration / design.hold)
    times, loads = load_schedule(rng, design)
    eps_1, eps_2 = feed_innovations(rng, n, design.rho)
    x_y = ar1_noise(design.sigma_y * eps_1[1], eps_1[2:n], design.sigma_y, exp(-design.hold / design.corr_time_y))
    x_f = ar1_noise(design.sigma_f * eps_2[1], eps_2[2:n], design.sigma_f, exp(-design.hold / design.corr_time_f))
    t = [(k - 1) * design.hold for k in 1:n]
    relation = [load_relation(design, load_at(times, loads, s)) for s in t]
    return (; t, y_feed = first.(relation) .+ x_y, flow_factor = last.(relation) .+ x_f)
end

"""
    td1_inside(values::AbstractVector{<:Real}, range::Tuple{Real, Real}) -> Bool

Whether every value lies in the closed `range`.
"""
td1_inside(values::AbstractVector{<:Real}, range::Tuple{Real, Real}) = all(v -> range[1] <= v <= range[2], values)

"""
    td1_feed_stream(seed::Integer) -> StableRNG

The feed stream a run with `seed` draws from: the first of `training_streams`.
"""
td1_feed_stream(seed::Integer) = td1_training(:training_streams, Dict{String, Any}("seed" => seed)).feed

"""
    td1_check_generated(design::AbstractDict, directory::AbstractString) -> Nothing

The TD1 checks of the output generated from the parsed `design` into `directory`.
"""
function td1_check_generated(design::AbstractDict, directory::AbstractString)
    set = design["set"]
    expected = td1_expected_runs(design)
    config_files = sort!(filter(endswith(".toml"), readdir(directory)))
    stems = [run.stem for run in expected]
    @test allunique(stems)
    @test config_files == sort!([stems .* ".toml"; "run_list.toml"])
    @test sort!(readdir(directory)) == sort!([config_files; "batch"; "cluster"])
    @test readdir(joinpath(directory, "batch")) == ["mpc_training_$set.toml"]
    restarts = [haskey(run.run, "restart_from") for run in expected]
    @test readdir(joinpath(directory, "cluster")) ==
        (any(restarts) ? ["mpc_training_$set.toml", "mpc_training_$(set)_restart.toml"] : ["mpc_training_$set.toml"])
    run_list = TOML.parsefile(joinpath(directory, "run_list.toml"))
    @test [entry["stem"] for entry in run_list["runs"]] == stems
    @test [entry["name"] for entry in run_list["gaps"]] == [gap["name"] for gap in get(design, "gaps", [])]
    @test run_list["design_seed"] == design["seed"]
    repository_path = (stem::AbstractString) -> "experiments/configs/mpc_training/$set/$stem.toml"

    # Counts as the design says: per class, plant, policy and length.
    for key in ("class", "plant", "policy", "length")
        values = [run.run[key] for run in expected]
        @test sort([entry[key] for entry in run_list["runs"]]) == sort(values)
    end

    factors = td1_mismatch(design)
    @test Dict(plant["name"] => plant["departures"] for plant in run_list["plants"]) == factors
    case, numerics, decision_offsets = design["case"], design["numerics"], design["decision_offsets"]
    row = table6_operating(case["P_L"])
    # The nominal t_ads factor: [case] t_ads over the row's, or the t_ads_factor of the snapshot
    # [case] nominal names, read here from the snapshot file (MPC plan Sec. 2.14; NP3).
    t_ads_factor = haskey(case, "nominal") ?
        TOML.parsefile(joinpath(TD1_ROOT, case["nominal"]))["nominal"]["t_ads_factor"] : case["t_ads"] / row.t_ads
    t_ads = haskey(case, "nominal") ? t_ads_factor * row.t_ads : case["t_ads"]
    t_ads_bounds = t_ads .+ decision_offsets["t_ads_offset"]
    P_I_bounds = row.P_I .+ decision_offsets["P_I_offset"]
    max_dt = numerics["max_dt"]
    seeds_by_name = Dict{String, Int}()
    stems_by_name = Dict(run.run["name"] => run.stem for run in expected)
    for (run, entry) in zip(expected, run_list["runs"])
        spec = run.run
        @testset "$(run.stem)" begin
            path = joinpath(directory, "$(run.stem).toml")
            text = read(path, String)
            config = TOML.parsefile(path)
            # Seed and [execution] in every config, and the script's own checks pass.
            @test CO2CaptureAdsorptionModels.config_seed(config) isa Int
            @test config["execution"] == Dict("julia_threads" => 1, "blas_threads" => 1)
            settings = td1_training(:mpc_training_settings, config)
            @test settings isa NamedTuple
            # The header names the design seed and every provisional entry of the design.
            @test occursin("design seed $(design["seed"])", text)
            @test all(item -> occursin(item, text), design["provisional"])
            # The seed: from the run's own candidates, or the seed of the run it names; a
            # constant feed draws nothing, so the first candidate.
            restart = haskey(spec, "restart_from")
            constant = get(spec, "feed", "parametric") == "constant"
            if restart || haskey(spec, "seed_from")
                @test config["seed"] == seeds_by_name[restart ? spec["restart_from"] : spec["seed_from"]]
                @test entry["rejections"] == 0
            elseif constant
                @test config["seed"] == first(run.candidates)
                @test entry["rejections"] == 0
            else
                @test config["seed"] in run.candidates
                @test entry["first_candidate"] == first(run.candidates)
                @test entry["rejections"] == config["seed"] - first(run.candidates)
            end
            seeds_by_name[spec["name"]] = config["seed"]
            @test entry["seed"] == config["seed"]
            @test entry["config"] == repository_path(run.stem)
            for key in ("name", "plant", "policy", "class", "length")
                @test entry[key] == spec[key]
            end
            @test entry["feed"] == get(spec, "feed", "parametric")
            @test entry["layout"] == get(spec, "layout", "interface")
            @test entry["restart_from"] == get(spec, "restart_from", "")
            @test entry["restart_cycle"] == get(spec, "restart_cycle", 0)
            # [case] and [departures]: the nominal point, and the plant's drawn factors.
            @test config["case"] == Dict("spec" => "haghpanah2013", "parameter_set" => case["parameter_set"], "P_L" => case["P_L"])
            departures = td1_departures(config)
            @test departures == merge(Dict("operating.t_ads" => t_ads_factor), factors[spec["plant"]])
            # [numerics] and [css]: the frozen plant and the Newton start of the design.
            @test config["numerics"] == Dict(
                "ncells" => numerics["ncells"], "max_dt" => max_dt, "first_dt" => numerics["first_dt_factor"] * max_dt,
                "min_dt" => numerics["min_dt"], "nonlinear_tolerance" => numerics["nonlinear_tolerance"],
                "simulator" => numerics["simulator"],
            )
            if restart
                # The source's config with [initial] route "state" and no [css] (P4).
                @test config["initial"] == Dict("route" => "state", "source_config" => repository_path(stems_by_name[spec["restart_from"]]), "cycle" => spec["restart_cycle"])
                @test !haskey(config, "css")
                source = TOML.parsefile(joinpath(directory, "$(stems_by_name[spec["restart_from"]]).toml"))
                @test delete!(delete!(source, "initial"), "css") == delete!(copy(config), "initial")
                @test 1 <= spec["restart_cycle"] <= config["run"]["cycles"]
            else
                @test config["initial"] == Dict("route" => "newton")
                @test config["css"] == design["css"]
            end
            @test get(config, "layout", nothing) == (get(spec, "layout", "interface") == "mocca" ? Dict("mode" => "mocca") : nothing)
            cycles = design["run"]["warmup_cycles"] + design["lengths"][spec["length"]]
            @test config["run"] == Dict(
                "cycles" => cycles, "warmup_cycles" => design["run"]["warmup_cycles"],
                "states_cycles_per_file" => design["run"]["states_cycles_per_file"],
            )
            @test entry["cycles"] == cycles
            @test config["decision_bounds"] == Dict(
                "t_ads_min" => t_ads_bounds[1], "t_ads_max" => t_ads_bounds[2], "P_I_min" => P_I_bounds[1],
                "P_I_max" => P_I_bounds[2],
            )
            @test config["timing"] == design["timing"]
            @test config["recording"] == Dict("adsorption_times" => [td1_nearest_grid_time(t_ads / 2, max_dt)])
            @test config["measurements"] == design["measurements"]
            # [feed]: the class's ranges, the hold of default 7 (halved where the design says),
            # no noise where the design says, long enough for every cycle at t_ads_max plus
            # one hold interval of slack (run time accumulates in floating point).
            feed, class, family = config["feed"], design["classes"][spec["class"]], design["feed"]
            noise = get(spec, "feed_noise", true)
            ramp = (last(family["load_table"]) - first(family["load_table"])) / family["ramp_time"]
            hold = design["timing"]["coarse"] * get(spec, "hold_factor", 1.0)
            parametric = Dict(
                "kind" => "parametric", "hold" => hold,
                "duration" => cycles * (row.t_press + t_ads_bounds[2] + row.t_bd + row.t_evac) + hold,
                "load_range" => class["load_range"], "level_dwell" => family["level_dwell"], "ramp_rate" => ramp,
                "load_table" => family["load_table"], "y_table" => family["y_table"], "flow_table" => family["flow_table"],
                "sigma_y" => noise ? family["sigma_y"] : 0.0, "corr_time_y" => family["corr_time_y"],
                "sigma_f" => noise ? family["sigma_f"] : 0.0, "corr_time_f" => family["corr_time_f"], "rho" => family["rho"],
                "y_range" => class["y_range"], "flow_range" => class["flow_range"],
            )
            @test feed == (constant ? Dict("kind" => "constant") : parametric)
            excitation = design["excitation"]
            @test config["excitation"] == (
                spec["policy"] == "nominal" ? Dict("policy" => "nominal") :
                    merge(excitation, Dict("feedback" => spec["policy"] == "feedback"))
            )
        end
    end
    # Seeds distinct across runs, except a run that takes another's seed.
    own = [entry["seed"] for (run, entry) in zip(expected, run_list["runs"]) if !haskey(run.run, "seed_from") && !haskey(run.run, "restart_from")]
    @test allunique(own)

    # The launcher batch and the array manifest hold every config once, in run order; the
    # restarts in a second phase and a second manifest, after the runs they restart.
    member = (stem::AbstractString) -> Dict("script" => TD1_SCRIPT, "config" => repository_path(stem), "replicates" => 1)
    first_members, restart_members = member.(stems[.!restarts]), member.(stems[restarts])
    phases = [Dict("concurrency" => design["batch"]["concurrency"], "members" => first_members)]
    isempty(restart_members) || push!(phases, Dict("concurrency" => design["batch"]["concurrency"], "members" => restart_members))
    batch = TOML.parsefile(joinpath(directory, "batch", "mpc_training_$set.toml"))
    @test batch == Dict(
        "seed" => design["seed"], "prepare" => design["batch"]["prepare"],
        "member_timeout" => design["batch"]["member_timeout"], "phases" => phases,
    )
    job = Dict("memory_bytes" => design["cluster"]["memory_bytes"], "walltime_s" => design["cluster"]["walltime_s"])
    manifest = TOML.parsefile(joinpath(directory, "cluster", "mpc_training_$set.toml"))
    @test manifest == Dict("seed" => design["seed"], "members" => first_members, "job" => job)
    array = td1_sandbox(joinpath("experiments", "common", "array_manifest.jl"))
    @test call_sandbox(array, :job_resources, manifest) ==
        (; memory_bytes = design["cluster"]["memory_bytes"], walltime_s = design["cluster"]["walltime_s"])
    if !isempty(restart_members)
        second = TOML.parsefile(joinpath(directory, "cluster", "mpc_training_$(set)_restart.toml"))
        @test second == Dict("seed" => design["seed"], "members" => restart_members, "job" => job)
    end
    return nothing
end

"""
    td8_check_held_out(design::AbstractDict, directory::AbstractString) -> Nothing

The TD8 checks over the configs generated from the parsed `design` into `directory`,
without simulation: each run's trajectory regenerated from its seed through the feed
family's parts (`td1_trajectory`) is the one `feed_trajectory` returns, unclipped, within
its class range; no training trajectory enters the held-out range, the open interval lo <
y_feed < hi of `[held_out] y_feed = [lo, hi]` at either edge, and each stays on the side
of it where the training class's y_range lies; every test trajectory enters it; each run's
seed is the first of its candidates whose draw lies inside the class range, every earlier
candidate being rejected by `feed_trajectory` too, and the run list counts them.
"""
function td8_check_held_out(design::AbstractDict, directory::AbstractString)
    lo, hi = design["held_out"]["y_feed"]
    training_y = design["classes"]["training"]["y_range"]
    # The training range lies below a rich-edge band or above a lean-edge one.
    training_side = training_y[2] <= lo ? :below : training_y[1] >= hi ? :above : nothing
    @test training_side !== nothing
    run_list = TOML.parsefile(joinpath(directory, "run_list.toml"))
    for (run, entry) in zip(td1_expected_runs(design), run_list["runs"])
        # A constant feed draws no trajectory (the P6 pair); it holds the design feed.
        get(run.run, "feed", "parametric") == "constant" && continue
        @testset "$(run.stem)" begin
            config = TOML.parsefile(joinpath(directory, "$(run.stem).toml"))
            settings = td1_training(:mpc_training_settings, config)
            family = settings.feed.design
            regenerated = td1_trajectory(td1_feed_stream(config["seed"]), family)
            trajectory = feed_trajectory(td1_feed_stream(config["seed"]), family)
            @test trajectory !== nothing
            # Nothing clipped: the trajectory the run will apply is the composed draw itself.
            @test trajectory.t == regenerated.t
            @test trajectory.y_feed == regenerated.y_feed
            @test trajectory.flow_factor == regenerated.flow_factor
            @test td1_inside(regenerated.y_feed, family.y_range)
            @test td1_inside(regenerated.flow_factor, family.flow_range)
            if run.run["class"] == "training"
                @test !any(y -> lo < y < hi, regenerated.y_feed)
                @test training_side == :below ? all(<=(lo), regenerated.y_feed) : all(>=(hi), regenerated.y_feed)
            else
                @test any(y -> lo < y < hi, regenerated.y_feed)
            end
            # The rejection sequence: every candidate before the run's seed is rejected.
            if !haskey(run.run, "seed_from") && !haskey(run.run, "restart_from")
                accepted = (seed::Integer) -> begin
                    draw = td1_trajectory(td1_feed_stream(seed), family)
                    td1_inside(draw.y_feed, family.y_range) && td1_inside(draw.flow_factor, family.flow_range)
                end
                rejected = collect(first(run.candidates):(config["seed"] - 1))
                @test !any(accepted, rejected)
                @test all(seed -> feed_trajectory(td1_feed_stream(seed), family) === nothing, rejected)
                @test accepted(config["seed"])
                @test entry["rejections"] == length(rejected)
            end
        end
    end
    return nothing
end

"""
    td1_write_design(change::Function) -> String

The committed design file, parsed, changed by `change(parsed)` and written to a new
temporary file; its path.
"""
function td1_write_design(change::Function)
    design = TOML.parsefile(TD1_DESIGN)
    change(design)
    path = joinpath(mktempdir(), "mpc_training_design.toml")
    open(io -> TOML.print(io, design), path, "w")
    return path
end

"""
    td1_refusal(design_path::AbstractString) -> Union{Nothing, String}

The message of the `ArgumentError` the tool throws for the design at `design_path`, or
`nothing` if it writes the configs.
"""
function td1_refusal(design_path::AbstractString)
    try
        td1_generate(design_path, mktempdir())
    catch caught
        caught isa ArgumentError || rethrow()
        return sprint(showerror, caught)
    end
    return nothing
end

"""
    td8_rich_edge!(design::AbstractDict) -> AbstractDict

The parsed `design` with a held-out band at the rich edge of y_feed (test values, not a
design: the pilot's feed numbers before question 29): y_feed 0.10 to 0.20 over the load,
σ_y = 0.005, the band 0.18 < y_feed < 0.22, training on loads 0 to 0.5 below it, test on
the whole load range.
"""
function td8_rich_edge!(design::AbstractDict)
    design["feed"]["y_table"] = [0.1, 0.2]
    design["feed"]["sigma_y"] = 0.005
    design["held_out"]["y_feed"] = [0.18, 0.22]
    design["classes"]["training"]["load_range"] = [0.0, 0.5]
    design["classes"]["training"]["y_range"] = [0.08, 0.18]
    design["classes"]["test"]["load_range"] = [0.0, 1.0]
    design["classes"]["test"]["y_range"] = [0.08, 0.22]
    return design
end

"""
    td8_lean_edge!(design::AbstractDict) -> AbstractDict

`td8_rich_edge!` mirrored to the lean edge (test values, not a design): the band 0.08 <
y_feed < 0.12, training on loads 0.5 to 1 above it, test unchanged. With the 3σ margin
the training relation stays within 0.15 - 0.015 to 0.20 + 0.015, inside 0.12 to 0.22.
"""
function td8_lean_edge!(design::AbstractDict)
    td8_rich_edge!(design)
    design["held_out"]["y_feed"] = [0.08, 0.12]
    design["classes"]["training"]["load_range"] = [0.5, 1.0]
    design["classes"]["training"]["y_range"] = [0.12, 0.22]
    return design
end

@testset "TD1: tools/mpc_training_configs.jl writes the committed pilot configs, run list, batch and manifest from tools/mpc_training_design.toml [plan Secs. 2.11 B1, 2.12, 2.13; default 5; as EB22]" begin
    design = TOML.parsefile(TD1_DESIGN)
    output = mktempdir()
    written = td1_generate(TD1_DESIGN, output)
    generated, committed = td1_tree_files(output), td1_tree_files(TD1_COMMITTED)
    @test !isempty(committed)
    @test sort!(collect(keys(generated))) == sort!(collect(keys(committed)))
    @testset "byte-identical: $name" for name in sort!(collect(keys(committed)))
        @test get(generated, name, nothing) == committed[name]
    end
    @test sort(relpath.(written, output)) == sort!(collect(keys(generated)))
    @testset "committed design" begin
        td1_check_generated(design, output)
    end
    # The pilot of Sec. 2.12: thirteen configs (two plants × two policies × two lengths, the
    # hold pair, the layout pair of P6 and the restart of P4), no gap left.
    @test count(name -> startswith(name, "mpc_train_"), readdir(output)) == 13
    @test isempty(TOML.parsefile(joinpath(output, "run_list.toml"))["gaps"])
    expected = td1_expected_runs(design)
    # P4: one restart, of a 20-cycle run on the nominal plant, from a cycle after its warm-up
    # with cycles after it.
    restart = only(run for run in expected if haskey(run.run, "restart_from"))
    @test (restart.run["plant"], restart.run["length"]) == ("nominal", "short")
    cycles = design["run"]["warmup_cycles"] + design["lengths"]["short"]
    @test design["run"]["warmup_cycles"] < restart.run["restart_cycle"] < cycles
    # P6: one interface/Mocca pair on the nominal plant, nominal policy, constant feed, 20
    # cycles after the warm-up, the configs equal but for [layout].
    layout = [run for run in expected if get(run.run, "feed", "parametric") == "constant"]
    @test sort!([get(run.run, "layout", "interface") for run in layout]) == ["interface", "mocca"]
    @test all(run -> (run.run["plant"], run.run["policy"], run.run["length"]) == ("nominal", "nominal", "short"), layout)
    pair = sort(layout; by = run -> get(run.run, "layout", "interface"))
    configs = [TOML.parsefile(joinpath(output, "$(run.stem).toml")) for run in pair]
    @test configs[1] == delete!(configs[2], "layout")
    # The report config template names both pairs (Sec. 2.12; W15).
    template = read(joinpath(TD1_ROOT, "experiments", "configs", "mpc_training_report.toml"), String)
    @test all(stem -> occursin(stem, template), [restart.stem; only(run.stem for run in expected if run.run["name"] == restart.run["restart_from"]); [run.stem for run in pair]])
    # Stems do not repeat a stem of another config, so that launcher labels stay unique.
    others = String[]
    for (path, _, names) in walkdir(joinpath(TD1_ROOT, "experiments", "configs"))
        startswith(path, TD1_COMMITTED) && continue
        append!(others, filter(endswith(".toml"), names))
    end
    @test isempty(intersect(filter(name -> startswith(name, "mpc_train_"), readdir(output)), others))
    # The output directory must be empty, so that no stale config survives a regeneration.
    @test_throws ArgumentError td1_generate(TD1_DESIGN, output)

    @testset "refusals, each naming the entry" begin
        unknown = td1_write_design(d -> d["feed"]["unknown_entry"] = 1)
        @test (text = td1_refusal(unknown); text !== nothing && occursin("unknown_entry", text))
        # A training class whose range enters the held-out range, at the rich edge.
        entering = td1_write_design(d -> td8_rich_edge!(d)["classes"]["training"]["y_range"] = [0.08, 0.2])
        @test (text = td1_refusal(entering); text !== nothing && occursin("held_out", text))
        # At the lean edge: a training range overlapping the band 0.08 < y_feed < 0.12 from above.
        entering_lean = td1_write_design(d -> td8_lean_edge!(d)["classes"]["training"]["y_range"] = [0.11, 0.22])
        @test (text = td1_refusal(entering_lean); text !== nothing && occursin("[classes.training]", text) && occursin("held_out", text))
        # An inverted held-out band: the open interval lo < y_feed < hi is empty.
        inverted = td1_write_design(d -> d["held_out"]["y_feed"] = [0.13, 0.12])
        @test (text = td1_refusal(inverted); text !== nothing && occursin("[held_out] y_feed", text) && occursin("lo < hi", text))
        # A class load range whose relation plus margin_sigmas σ leaves the class range.
        narrow = td1_write_design(d -> d["classes"]["training"]["load_range"] = [0.0, 0.9])
        @test (text = td1_refusal(narrow); text !== nothing && occursin("margin_sigmas", text))
        # seed_from naming no earlier run.
        dangling = td1_write_design(d -> d["runs"][findlast(run -> haskey(run, "seed_from"), d["runs"])]["seed_from"] = "no_such_run")
        @test (text = td1_refusal(dangling); text !== nothing && occursin("no_such_run", text))
        # A mismatch field the departures refuse (question 9 (a)).
        refused_field = td1_write_design(d -> push!(d["mismatch"]["fields"], "isotherm.q_sb.N2"))
        @test (text = td1_refusal(refused_field); text !== nothing && occursin("q_sb", text))
        # A test run whose class cannot reach the held-out range (B4: test runs cover it), at
        # the rich edge.
        short_test = td1_write_design(d -> td8_rich_edge!(d)["classes"]["test"]["load_range"] = [0.0, 0.5])
        @test (text = td1_refusal(short_test); text !== nothing && occursin("held_out", text))
        # At the lean edge: test loads 0.5 to 1 keep y_feed near 0.15 to 0.20, above the band.
        short_test_lean = td1_write_design(d -> td8_lean_edge!(d)["classes"]["test"]["load_range"] = [0.5, 1.0])
        @test (text = td1_refusal(short_test_lean); text !== nothing && occursin("does not enter the held_out range", text))
        # The run kinds of P4 and P6.
        restart_index = (d::AbstractDict) -> findfirst(run -> haskey(run, "restart_from"), d["runs"])
        mocca_index = (d::AbstractDict) -> findfirst(run -> get(run, "layout", "") == "mocca", d["runs"])
        @testset "refused: $case" for (case, change, word) in (
                ("restart_from naming no earlier run", d -> d["runs"][restart_index(d)]["restart_from"] = "no_such_run", "no_such_run"),
                ("a restart cycle after the last", d -> d["runs"][restart_index(d)]["restart_cycle"] = 1000, "restart_cycle"),
                ("a restart cycle of 0", d -> d["runs"][restart_index(d)]["restart_cycle"] = 0, "restart_cycle"),
                ("a restart with its own plant", d -> d["runs"][restart_index(d)]["plant"] = "nominal", "plant"),
                ("a Mocca layout under the feedback policy", d -> d["runs"][mocca_index(d)]["policy"] = "feedback", "mocca"),
                ("a Mocca layout with a parametric feed", d -> d["runs"][mocca_index(d)]["feed"] = "parametric", "mocca"),
                ("an unknown layout", d -> d["runs"][mocca_index(d)]["layout"] = "segmented", "layout"),
                ("an unknown feed", d -> d["runs"][mocca_index(d)]["feed"] = "table", "feed"),
                ("feed noise with a constant feed", d -> d["runs"][mocca_index(d)]["feed_noise"] = false, "feed_noise"),
                ("a hold factor with a constant feed", d -> d["runs"][mocca_index(d)]["hold_factor"] = 0.5, "hold_factor"),
            )
            @test (text = td1_refusal(td1_write_design(change)); text !== nothing && occursin(word, text))
        end
    end

    # A synthetic design with a narrow class range, so that draws are rejected (test values,
    # not a design): the rejection rule and the checks hold where rejections occur.
    synthetic_path = td1_write_design() do d
        td8_rich_edge!(d)
        d["feed"]["sigma_y"] = 0.02
        d["feed"]["margin_sigmas"] = 1.0
        d["classes"]["training"]["load_range"] = [0.0, 0.3]
        d["classes"]["training"]["y_range"] = [0.08, 0.15]
        d["runs"] = d["runs"][5:8]
        # A restart of a run with rejections: it takes that run's seed.
        push!(d["runs"], Dict{String, Any}("name" => "restart_synthetic", "restart_from" => d["runs"][1]["name"], "restart_cycle" => 3))
    end
    synthetic = TOML.parsefile(synthetic_path)
    synthetic_output = mktempdir()
    td1_generate(synthetic_path, synthetic_output)
    @testset "synthetic design with rejections" begin
        td1_check_generated(synthetic, synthetic_output)
        rejections = [entry["rejections"] for entry in TOML.parsefile(joinpath(synthetic_output, "run_list.toml"))["runs"]]
        @test sum(rejections) > 0
        td8_check_held_out(synthetic, synthetic_output)
    end
end

@testset "TD8: held-out feed range over the generated pilot configs, trajectories regenerated from their seeds, no simulation [plan Sec. 2.11 B4; questions 17, 18]" begin
    @testset "committed pilot" begin
        td8_check_held_out(TOML.parsefile(TD1_DESIGN), TD1_COMMITTED)
    end
    # The band at either edge, whichever edge the committed design uses.
    @testset "$edge-edge test design" for (edge, change) in (("rich", td8_rich_edge!), ("lean", td8_lean_edge!))
        path = td1_write_design(change)
        output = mktempdir()
        td1_generate(path, output)
        td8_check_held_out(TOML.parsefile(path), output)
    end
end

@testset "TD1 and TD8 for the launch: tools/mpc_training_design_launch.toml writes the committed launch configs, each naming its design file, and keeps the held-out range [plan Secs. 2.11 B1, B4, 2.12, 2.13; question 20]" begin
    design_path = joinpath(TD1_ROOT, "tools", "mpc_training_design_launch.toml")
    committed_dir = joinpath(TD1_ROOT, "experiments", "configs", "mpc_training", "launch")
    design = TOML.parsefile(design_path)
    output = mktempdir()
    written = td1_generate(design_path, output)
    generated, committed = td1_tree_files(output), td1_tree_files(committed_dir)
    @test !isempty(committed)
    @test sort!(collect(keys(generated))) == sort!(collect(keys(committed)))
    @testset "byte-identical: $name" for name in sort!(collect(keys(committed)))
        @test get(generated, name, nothing) == committed[name]
    end
    @testset "committed launch design" begin
        td1_check_generated(design, committed_dir)
    end
    @testset "held-out range" begin
        td8_check_held_out(design, committed_dir)
    end
    # Every written file names the design file it came from, not the pilot's.
    note = "# Generated by tools/mpc_training_configs.jl from tools/mpc_training_design_launch.toml; do not edit."
    @testset "source named: $(relpath(path, output))" for path in written
        @test first(readlines(path)) == note
    end
end

@testset "RH1: the rehearsal design is the launch design in every table except seed, set and [[runs]] [plan Sec. 2.12 (clean rehearsal), assumption 9]" begin
    launch = TOML.parsefile(joinpath(TD1_ROOT, "tools", "mpc_training_design_launch.toml"))
    rehearsal = TOML.parsefile(joinpath(TD1_ROOT, "tools", "mpc_training_design_rehearsal.toml"))
    own = ("seed", "set", "runs")
    @test sort!(collect(keys(rehearsal))) == sort!(collect(keys(launch)))
    @testset "$name" for name in sort!(setdiff(collect(keys(launch)), own))
        @test isequal(rehearsal[name], launch[name])
    end
    @test rehearsal["set"] == "rehearsal"
    @test rehearsal["seed"] != launch["seed"]
end

@testset "RH2: tools/mpc_training_design_rehearsal.toml writes the committed rehearsal configs, each naming its design file, and keeps the held-out range [plan Secs. 2.11 B1, B4, 2.12 (clean rehearsal), 2.13; question 21]" begin
    design_path = joinpath(TD1_ROOT, "tools", "mpc_training_design_rehearsal.toml")
    committed_dir = joinpath(TD1_ROOT, "experiments", "configs", "mpc_training", "rehearsal")
    design = TOML.parsefile(design_path)
    output = mktempdir()
    written = td1_generate(design_path, output)
    generated, committed = td1_tree_files(output), td1_tree_files(committed_dir)
    @test !isempty(committed)
    @test sort!(collect(keys(generated))) == sort!(collect(keys(committed)))
    @testset "byte-identical: $name" for name in sort!(collect(keys(committed)))
        @test get(generated, name, nothing) == committed[name]
    end
    @testset "committed rehearsal design" begin
        td1_check_generated(design, committed_dir)
    end
    @testset "held-out range" begin
        td8_check_held_out(design, committed_dir)
    end
    note = "# Generated by tools/mpc_training_configs.jl from tools/mpc_training_design_rehearsal.toml; do not edit."
    @testset "source named: $(relpath(path, output))" for path in written
        @test first(readlines(path)) == note
    end
end
