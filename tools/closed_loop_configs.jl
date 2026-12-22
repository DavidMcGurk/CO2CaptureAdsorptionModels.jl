# Config tool of the closed-loop pilot (docs/plans/mpc-closed-loop-harness.md, Sec. 5, W28;
# decisions of 2026-12-18): reads a design file (tools/closed_loop_design.toml for phase A,
# tools/closed_loop_design_phase_b.toml for phase B) and writes into an empty or absent
# output directory one run config of experiments/closed_loop.jl per run, the run list
# `run_list.toml`, the launcher batch config `batch/closed_loop_<set>.toml` (the Mac runs,
# if any), the cluster array manifest `cluster/closed_loop_<set>.toml` (the cluster runs)
# and, if the design has `[decision_timing]`, W21b's config. Each config is the design's
# `base` (a generated launch config: plant, feed, mismatch, numerics, Newton start, bounds,
# recording, measurements and seed) without its `[excitation]`, with the design's `[run]`,
# its t_solve as fine = coarse = t_solve (question 2 (a')), the run's `[estimator]`,
# `[rung]` and the design's `[controller]`, and the run's overrides: `plant = "nominal"`
# (the base's departures without its mismatch), `feed = "constant"`, and a seed from
# another config (`seed_from`) or the first accepted from a sequence (`seed_start`, with the
# design's `[seeds]`). Every config is checked by closed_loop.jl's `closed_loop_settings`
# before it is written, and the seed of every run with a parametric feed must give a feed
# draw the class range accepts (`accepted_feed_trajectory`), so that a rejected draw is
# caught here rather than by the run. t_solve is read, never typed: from the launch
# design's `[timing] t_solve` (phase A) or from the snapshot of W21b's kept run (phase B),
# never below t_solve_launch. The output for the repository is
# experiments/configs/closed_loop/<set>/, committed, and checked byte for byte by tests CL20
# (phase A) and CL29 (phase B) of test/closed_loop_configs.jl.
#
#     julia --project tools/closed_loop_configs.jl tools/closed_loop_design.toml experiments/configs/closed_loop/pilot
#     julia --project tools/closed_loop_configs.jl tools/closed_loop_design_phase_b.toml experiments/configs/closed_loop/phase_b
using CO2CaptureAdsorptionModels: CO2CaptureAdsorptionModels, accepted_feed_trajectory
using TOML: TOML

# The closed-loop script, whose reader checks every config, and the array-manifest writer,
# each in its own module. Base.include: the tests include this file into a bare Module().
const CLOSED_LOOP = Module(:ClosedLoopScript)
Base.include(CLOSED_LOOP, joinpath(@__DIR__, "..", "experiments", "closed_loop.jl"))
const DECISION_TIMING = Module(:DecisionTimingScript)
Base.include(DECISION_TIMING, joinpath(@__DIR__, "..", "experiments", "decision_timing.jl"))
const ARRAY = Module(:ClosedLoopArrayManifest)
Base.include(ARRAY, joinpath(@__DIR__, "..", "experiments", "common", "array_manifest.jl"))

const SCRIPT = "experiments/closed_loop.jl"
const DESIGN_ENTRIES = ("set", "base", "provisional", "run", "timing", "controller", "decision_timing", "batch", "cluster", "seeds", "runs")
const DECISION_TIMING_ENTRIES = ("discarded", "repeats")
const RUN_ENTRIES = ("cycles", "warmup_cycles", "states_cycles_per_file")
const TIMING_ENTRIES = ("t_solve_from", "design", "snapshot")
const BATCH_ENTRIES = ("concurrency", "member_timeout", "prepare")
const CLUSTER_ENTRIES = ("memory_bytes", "walltime_s")
const SEEDS_ENTRIES = ("attempts", "clear_of")
const RUN_SPEC_ENTRIES = ("name", "rung", "estimator", "machine", "plant", "feed", "seed_from", "seed_start")
const MACHINES = ("cluster", "mac")
const PLANT_OVERRIDES = ("nominal",)
const FEED_OVERRIDES = ("constant",)

"""
    design_table(design::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}) -> AbstractDict

The table `[name]` of the design holding exactly `entries`; an `ArgumentError` naming the
unknown or missing entries otherwise.
"""
function design_table(design::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}})
    return CLOSED_LOOP.TRAINING.exact_table(design, name, entries)
end

"""
    pilot_t_solve(timing::AbstractDict, repository::AbstractString) -> NamedTuple

`(; t_solve, t_solve_launch, source)`: t_solve_launch (s) is the `[timing] t_solve` of the
launch design file `timing["design"]`; t_solve is it (`t_solve_from = "design"`, phase A)
or the `t_solve_s` of the snapshot `timing["snapshot"]` (`"snapshot"`, phase B, written by
tools/decision_timing_snapshot.jl from W21b's kept run). `ArgumentError` for another
source, a missing file, or a t_solve below t_solve_launch (Sec. 2.1).
"""
function pilot_t_solve(timing::AbstractDict, repository::AbstractString)
    design_path = joinpath(repository, timing["design"])
    isfile(design_path) || throw(ArgumentError("[timing] design = $(repr(timing["design"])) is not a file of the repository"))
    t_solve_launch = Float64(TOML.parsefile(design_path)["timing"]["t_solve"])
    from = timing["t_solve_from"]
    if from == "design"
        return (; t_solve = t_solve_launch, t_solve_launch, source = "t_solve_launch of $(timing["design"])")
    elseif from == "snapshot"
        snapshot_path = joinpath(repository, timing["snapshot"])
        isfile(snapshot_path) || throw(ArgumentError("[timing] snapshot = $(repr(timing["snapshot"])) is not a file of the repository"))
        snapshot = TOML.parsefile(snapshot_path)
        t_solve = Float64(snapshot["timing"]["t_solve_s"])
        t_solve >= t_solve_launch || throw(
            ArgumentError("t_solve = $t_solve s of the snapshot $(timing["snapshot"]) is below t_solve_launch = $t_solve_launch s"),
        )
        return (; t_solve, t_solve_launch, source = "W21b run $(snapshot["run_id"]) through $(timing["snapshot"])")
    end
    throw(ArgumentError("[timing] t_solve_from must be \"design\" or \"snapshot\", got $(repr(from))"))
end

"""
    decision_points(start::Real, t_solve::Real, t_ads::Real) -> Int

The decision points tau = start + k t_solve (fine = coarse = t_solve) with tau + t_solve at
or before the nominal stop `t_ads` (s): the points whose plan can still take effect.
"""
decision_points(start::Real, t_solve::Real, t_ads::Real) = start + t_solve > t_ads ? 0 : floor(Int, (t_ads - t_solve - start) / t_solve) + 1

"""
    run_config(base::AbstractDict, design::AbstractDict, spec::AbstractDict, t_solve::Real) -> Dict{String, Any}

The config of the run `spec`: `base` without `[excitation]` and `[layout]`, with the
design's `[run]`, fine = coarse = t_solve = `t_solve` (s) in `[timing]`, `[estimator] kind`
and `[rung] kind` of the run, and the design's `[controller]` tables with the base's
`[css]` as `[controller.css]`; with the run's `plant = "nominal"`, `[departures]` keeps
only its `operating` entries (the nominal point, none of the mismatch), and with
`feed = "constant"`, `[feed]` is `kind = "constant"` (the design feed). The seed is the
base's (`run_seed` sets the run's).
"""
function run_config(base::AbstractDict, design::AbstractDict, spec::AbstractDict, t_solve::Real)
    config = deepcopy(Dict{String, Any}(name => value for (name, value) in base if !(name in ("excitation", "layout"))))
    config["run"] = deepcopy(design["run"])
    config["timing"]["fine"] = t_solve
    config["timing"]["coarse"] = t_solve
    config["timing"]["t_solve"] = t_solve
    config["estimator"] = Dict{String, Any}("kind" => spec["estimator"])
    config["rung"] = Dict{String, Any}("kind" => spec["rung"])
    config["controller"] = deepcopy(design["controller"])
    # The controller's Newton start uses the base's [css] (question 4 (a)), on its own grid.
    config["controller"]["css"] = deepcopy(base["css"])
    if haskey(spec, "plant")
        spec["plant"] in PLANT_OVERRIDES ||
            throw(ArgumentError("plant of run $(spec["name"]) must be one of $(join(PLANT_OVERRIDES, ", ")), got $(repr(spec["plant"]))"))
        operating = get(get(config, "departures", Dict{String, Any}()), "operating", nothing)
        operating === nothing ? delete!(config, "departures") : (config["departures"] = Dict{String, Any}("operating" => operating))
    end
    if haskey(spec, "feed")
        spec["feed"] in FEED_OVERRIDES ||
            throw(ArgumentError("feed of run $(spec["name"]) must be one of $(join(FEED_OVERRIDES, ", ")), got $(repr(spec["feed"]))"))
        config["feed"] = Dict{String, Any}("kind" => spec["feed"])
    end
    return config
end

"""
    run_seed(spec::AbstractDict, base_seed::Integer, settings::NamedTuple, seeds::Union{Nothing, AbstractDict}, repository::AbstractString) -> NamedTuple

`(; seed, note)`: the seed of the run `spec` and its header line (empty for the base's
seed). The seed is the `seed` of the config `spec["seed_from"]` (a repository path), the
first of `seed_start`, `seed_start + 1`, ... (`seeds["attempts"]` of them) whose feed draw
the class range accepts, or `base_seed`. For a parametric feed (`settings`, the run's
`closed_loop_settings`) the seed's draw on the run's feed stream (`training_streams` of
experiments/mpc_training.jl) must be accepted (`accepted_feed_trajectory`, plan Sec.
2.11); an `ArgumentError` naming the run and the seed otherwise.
"""
function run_seed(
        spec::AbstractDict, base_seed::Integer, settings::NamedTuple, seeds::Union{Nothing, AbstractDict}, repository::AbstractString,
    )
    name = spec["name"]
    (haskey(spec, "seed_from") && haskey(spec, "seed_start")) &&
        throw(ArgumentError("run $name gives both seed_from and seed_start; give one"))
    parametric = settings.training.feed.kind === :parametric
    stream = (seed::Integer) -> CLOSED_LOOP.TRAINING.training_streams(Dict{String, Any}("seed" => seed)).feed
    if haskey(spec, "seed_start")
        seeds === nothing && throw(ArgumentError("run $name gives seed_start, so the design needs [seeds]"))
        parametric || throw(ArgumentError("run $name gives seed_start, but its feed is not parametric and draws nothing"))
        start = spec["seed_start"]
        (start isa Integer && start > 0) || throw(ArgumentError("seed_start of run $name must be a positive integer, got $(repr(start))"))
        candidates = start:(start + seeds["attempts"] - 1)
        accepted = try
            accepted_feed_trajectory(stream, candidates, settings.training.feed.design)
        catch caught
            caught isa ArgumentError || rethrow()
            throw(ArgumentError("run $name: no seed of $(first(candidates)) to $(last(candidates)) gives a feed draw inside the class range"))
        end
        note = "seed: candidate $(accepted.rejections + 1) of this run's sequence from $start; $(accepted.rejections) rejected by the class range (Sec. 2.11)."
        return (; accepted.seed, note)
    end
    seed, note = if haskey(spec, "seed_from")
        path = joinpath(repository, spec["seed_from"])
        isfile(path) || throw(ArgumentError("seed_from = $(repr(spec["seed_from"])) of run $name is not a file of the repository"))
        from = CO2CaptureAdsorptionModels.config_seed(TOML.parsefile(path))
        from, "seed: $from, the seed of $(spec["seed_from"]) (seed_from)."
    else
        base_seed, ""
    end
    parametric || return (; seed, note)
    try
        accepted_feed_trajectory(stream, [seed], settings.training.feed.design)
    catch caught
        caught isa ArgumentError || rethrow()
        throw(ArgumentError("run $name: the parametric feed of seed $seed leaves the class range [feed] y_range or flow_range; it is rejected"))
    end
    return (; seed, note)
end

"""
    run_list_seeds(path::AbstractString) -> Vector{Int}

The `seed` of every `[[runs]]` entry of the generated run list at `path`.
"""
run_list_seeds(path::AbstractString) = [Int(run["seed"]) for run in TOML.parsefile(path)["runs"]]

"""
    generated_note(source::AbstractString) -> String

The first line of every file the tool writes.
"""
generated_note(source::AbstractString) = "# Generated by tools/closed_loop_configs.jl from $source; do not edit."

"""
    config_text(config::AbstractDict, header::AbstractVector{<:AbstractString}, source::AbstractString) -> String

The text of a run config: the generated-file note, the comment lines `header`, then the
config as TOML with sorted keys. It names no run, so runs that differ only by their stem
(r2 and r6, CP4) have byte-identical configs; a run's overrides add their own lines to
its header.
"""
function config_text(config::AbstractDict, header::AbstractVector{<:AbstractString}, source::AbstractString)
    io = IOBuffer()
    println(io, generated_note(source))
    println(io, "# Regenerate into an empty directory: julia --project tools/closed_loop_configs.jl <design> <directory>")
    for line in header
        println(io, "# ", line)
    end
    TOML.print(io, config; sorted = true)
    return String(take!(io))
end

"""
    design_runs(design::AbstractDict, source::AbstractString, repository::AbstractString) -> NamedTuple

The runs of the design: `(; set, seed, runs, t_solve, decision_timing)`, each run `(; spec,
stem, text, machine)`, its config built by `run_config` from the base, checked by
`closed_loop_settings`, with its seed from `run_seed`; `seed` is the base's (the runs of
Sec. 5 share it unless the design gives a run its own); `decision_timing` W21b's config, or
`nothing` if the design has no `[decision_timing]`. `ArgumentError` for unknown or missing
design entries, an unknown machine or override, a repeated run name, a config the reader
refuses, a seed whose feed draw the class range rejects, a `seed_start` run whose seed is
another run's or one of the run lists `[seeds] clear_of`, or fewer than two decision points
before the nominal stop (Sec. 2.1: put to the user as a choice).
"""
function design_runs(design::AbstractDict, source::AbstractString, repository::AbstractString)
    CLOSED_LOOP.TRAINING.check_known_entries(design, DESIGN_ENTRIES; table_name = "design")
    set = String(design["set"])
    design_table(design, "run", RUN_ENTRIES)
    timing = design_table(design, "timing", TIMING_ENTRIES)
    base_path = joinpath(repository, design["base"])
    isfile(base_path) || throw(ArgumentError("base = $(repr(design["base"])) is not a file of the repository"))
    base = TOML.parsefile(base_path)
    seed = CO2CaptureAdsorptionModels.config_seed(base)
    t = pilot_t_solve(timing, repository)
    provisional = String.(design["provisional"])
    seeds = haskey(design, "seeds") ? design_table(design, "seeds", SEEDS_ENTRIES) : nothing
    header = [
        "Closed-loop pilot (docs/plans/mpc-closed-loop-harness.md, Sec. 5), set $set; script $SCRIPT.",
        "Plant, feed, mismatch, numerics, Newton start, bounds, recording, measurements and seed from $(design["base"]).",
        "t_solve = $(t.t_solve) s ($(t.source)); fine = coarse = t_solve (question 2 (a')).",
        "PROVISIONAL (closed-loop plan, decisions of 2026-12-18):",
        ("  - " * item for item in provisional)...,
    ]
    names = String[]
    runs = NamedTuple[]
    for spec in design["runs"]
        CLOSED_LOOP.TRAINING.check_known_entries(spec, RUN_SPEC_ENTRIES; table_name = "runs")
        name = String(spec["name"])
        name in names && throw(ArgumentError("run name $(repr(name)) is repeated"))
        push!(names, name)
        spec["machine"] in MACHINES || throw(ArgumentError("machine of run $name must be one of $(join(MACHINES, ", ")), got $(repr(spec["machine"]))"))
        config = run_config(base, design, spec, t.t_solve)
        settings = Base.invokelatest(CLOSED_LOOP.closed_loop_settings, config)
        chosen = Base.invokelatest(run_seed, spec, seed, settings, seeds, repository)
        config["seed"] = chosen.seed
        overrides = String[]
        haskey(spec, "plant") && push!(overrides, "plant: $(spec["plant"]), the base's [departures] without its mismatch (the operating point only).")
        haskey(spec, "feed") && push!(overrides, "feed: $(spec["feed"]), the design feed; it draws nothing from the seed.")
        isempty(chosen.note) || push!(overrides, chosen.note)
        tau0 = config["timing"]["start"]
        nominal_stop = settings.p_controller.operating.t_ads
        spec["rung"] == "replanning" && decision_points(tau0, t.t_solve, nominal_stop) < 2 && throw(
            ArgumentError(
                "t_solve = $(t.t_solve) s leaves $(decision_points(tau0, t.t_solve, nominal_stop)) decision points before the " *
                    "nominal stop at $nominal_stop s (start $tau0 s): put to the user as a choice (Sec. 2.1)",
            ),
        )
        run_header = isempty(overrides) ? header : [header; "This run differs from the base as follows:"; ("  - " * line for line in overrides)...]
        push!(
            runs, (;
                spec, stem = "closed_loop_$(set)_$name", text = config_text(config, run_header, source), machine = spec["machine"],
                seed = chosen.seed,
            ),
        )
    end
    for run in runs
        haskey(run.spec, "seed_start") || continue
        name = run.spec["name"]
        any(other -> other.spec["name"] != name && other.seed == run.seed, runs) &&
            throw(ArgumentError("the seed $(run.seed) of run $name is another run's; change its seed_start"))
        for list in seeds["clear_of"]
            run.seed in run_list_seeds(joinpath(repository, list)) &&
                throw(ArgumentError("the seed $(run.seed) of run $name is a seed of $list; change its seed_start"))
        end
    end
    haskey(design, "decision_timing") || return (; set, seed, runs, t_solve = t.t_solve, decision_timing = nothing)
    timing_spec = Dict{String, Any}("name" => "decision_timing", "rung" => "replanning", "estimator" => "no_correction", "machine" => "mac")
    timing_table = design_table(design, "decision_timing", DECISION_TIMING_ENTRIES)
    timing_config = run_config(base, design, timing_spec, t.t_solve)
    timing_config["decision_timing"] = Dict{String, Any}(
        "discarded" => timing_table["discarded"], "repeats" => timing_table["repeats"], "design" => timing["design"],
    )
    Base.invokelatest(DECISION_TIMING.decision_timing_settings, timing_config, repository)
    timing_header = [
        "W21b's kept run (Sec. 2.1): experiments/decision_timing.jl on the pilot's plant and controller, NoCorrection,";
        "run on the Mac from a merge commit on origin/main, asked first; its t_solve.toml feeds phase B through";
        "tools/decision_timing_snapshot.jl.";
        header
    ]
    decision_timing = (; stem = "decision_timing_$set", text = config_text(timing_config, timing_header, source))
    return (; set, seed, runs, t_solve = t.t_solve, decision_timing)
end

"""
    main(design_path::AbstractString, output::AbstractString; repository::AbstractString = CO2CaptureAdsorptionModels.package_root()) -> Vector{String}

Write the configs of the design file at `design_path` into the directory `output`, which
must be empty or absent, and return the paths written: `<stem>.toml` per run,
`decision_timing_<set>.toml` (W21b's kept run, checked by `decision_timing_settings`; only
if the design has `[decision_timing]`), `run_list.toml`, `batch/closed_loop_<set>.toml`
(the Mac runs, one phase at the design's `[batch]` concurrency; only if a run is on the
Mac, and a `[batch]` without one is refused) and `cluster/closed_loop_<set>.toml` (the
cluster runs, the design's `[cluster]` job). Nothing is written if the design is refused.
"""
function main(design_path::AbstractString, output::AbstractString; repository::AbstractString = CO2CaptureAdsorptionModels.package_root())
    design = TOML.parsefile(design_path)
    (isdir(output) && !isempty(readdir(output))) &&
        throw(ArgumentError("the output directory $(repr(output)) is not empty; remove it first, so that no stale config is kept"))
    source = "tools/" * basename(design_path)
    generated = design_runs(design, source, repository)
    cluster = design_table(design, "cluster", CLUSTER_ENTRIES)
    config_path = (stem::AbstractString) -> "experiments/configs/closed_loop/$(generated.set)/$stem.toml"
    cluster_members = [(SCRIPT, config_path(run.stem), 1) for run in generated.runs if run.machine == "cluster"]
    mac_members = [(SCRIPT, config_path(run.stem), 1) for run in generated.runs if run.machine == "mac"]
    # A batch config with no member is one the launcher refuses, so without Mac runs none is
    # written, and a [batch] table would be unused.
    isempty(mac_members) && haskey(design, "batch") && throw(ArgumentError("the design has [batch] but no run on the Mac; remove [batch]"))
    batch = isempty(mac_members) ? nothing : design_table(design, "batch", BATCH_ENTRIES)
    manifest = ARRAY.array_manifest_text(generated.seed, cluster, cluster_members)
    Base.invokelatest(ARRAY.job_resources, TOML.parse(manifest))
    written = String[]
    mkpath(output)
    for run in generated.runs
        path = joinpath(output, "$(run.stem).toml")
        write(path, run.text)
        push!(written, path)
    end
    run_list = Dict{String, Any}(
        "set" => generated.set, "seed" => generated.seed, "t_solve_s" => generated.t_solve,
        "runs" => [
            Dict{String, Any}(
                "stem" => run.stem, "name" => run.spec["name"], "rung" => run.spec["rung"], "estimator" => run.spec["estimator"],
                "machine" => run.machine, "config" => config_path(run.stem),
            ) for run in generated.runs
        ],
    )
    if generated.decision_timing !== nothing
        path = joinpath(output, "$(generated.decision_timing.stem).toml")
        write(path, generated.decision_timing.text)
        push!(written, path)
    end
    path = joinpath(output, "run_list.toml")
    write(path, generated_note(source) * "\n" * sprint(io -> TOML.print(io, run_list; sorted = true)))
    push!(written, path)
    name = "closed_loop_$(generated.set).toml"
    batch === nothing || push!(written, write_batch(output, name, generated, batch, mac_members, source))
    path = joinpath(mkpath(joinpath(output, "cluster")), name)
    write(path, generated_note(source) * "\n" * "# Array manifest of the cluster runs of set $(generated.set) (experiments/cluster/README.md).\n" * manifest)
    push!(written, path)
    return written
end

"""
    write_batch(output::AbstractString, name::AbstractString, generated::NamedTuple, batch::AbstractDict, mac_members::AbstractVector{<:Tuple}, source::AbstractString) -> String

Write the launcher batch config `batch/<name>` of the Mac runs `mac_members` into
`output`: one phase at the design's `[batch]` concurrency, with its `prepare` and
`member_timeout`, and the seed of `generated`. Returns its path.
"""
function write_batch(
        output::AbstractString, name::AbstractString, generated::NamedTuple, batch::AbstractDict,
        mac_members::AbstractVector{<:Tuple}, source::AbstractString,
    )
    batch_config = Dict{String, Any}(
        "seed" => generated.seed, "prepare" => batch["prepare"], "member_timeout" => batch["member_timeout"],
        "phases" => [
            Dict{String, Any}(
                "concurrency" => batch["concurrency"],
                "members" => [Dict{String, Any}("script" => s, "config" => c, "replicates" => n) for (s, c, n) in mac_members],
            ),
        ],
    )
    path = joinpath(mkpath(joinpath(output, "batch")), name)
    write(
        path, generated_note(source) * "\n" * "# Launcher batch of the Mac runs of set $(generated.set) (PROVISIONAL concurrency and member_timeout).\n" *
            "#     julia --project experiments/launch.jl <this file>\n" * sprint(io -> TOML.print(io, batch_config; sorted = true)),
    )
    return path
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: julia --project tools/closed_loop_configs.jl <design.toml> <output directory>")
    foreach(println, main(ARGS...))
end
