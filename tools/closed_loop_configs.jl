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
#
# January's configs (W39): a design in phase B's form with `[timing] t_solve_from =
# "january_snapshot"` reads t_solve, and the modelled delay (d) where the report allows it,
# from the snapshot of W21c's report (tools/closed_loop_t_solve_january.toml, written by
# tools/decision_timing_snapshot.jl), labelled "W21c report <run ID>" (`january_t_solve`).
#
# A design with `kind = "w21c"` (W21c's timing batch, Sec. 2.1; W38) is written by
# `w21c_main` into sets under the parent directory given, checked by test CL51:
#
#     julia --project tools/closed_loop_configs.jl tools/closed_loop_design_w21c.toml experiments/configs/closed_loop
#     julia --project tools/closed_loop_configs.jl tools/closed_loop_design_w21c_smoke.toml experiments/configs/closed_loop
using CO2CaptureAdsorptionModels: CO2CaptureAdsorptionModels, accepted_feed_trajectory
using SHA: sha256
using TOML: TOML

# The closed-loop script, whose reader checks every config, and the array-manifest writer,
# each in its own module. Base.include: the tests include this file into a bare Module().
const CLOSED_LOOP = Module(:ClosedLoopScript)
Base.include(CLOSED_LOOP, joinpath(@__DIR__, "..", "experiments", "closed_loop.jl"))
const DECISION_TIMING = Module(:DecisionTimingScript)
Base.include(DECISION_TIMING, joinpath(@__DIR__, "..", "experiments", "decision_timing.jl"))
const ARRAY = Module(:ClosedLoopArrayManifest)
Base.include(ARRAY, joinpath(@__DIR__, "..", "experiments", "common", "array_manifest.jl"))
const PREDICT_TIMING = Module(:PredictTimingScript)
Base.include(PREDICT_TIMING, joinpath(@__DIR__, "..", "experiments", "predict_timing.jl"))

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

`(; t_solve, t_solve_launch, source, label, delay_model)`: t_solve_launch (s) is the
`[timing] t_solve` of the launch design file `timing["design"]`; t_solve is it
(`t_solve_from = "design"`, phase A) or the `t_solve_s` of the snapshot
`timing["snapshot"]` (`"snapshot"`, phase B, written by tools/decision_timing_snapshot.jl
from W21b's kept run); `label` is empty and `delay_model` `nothing` (question 2 (a')).
`ArgumentError` for another source (January's `"january_snapshot"` is read by
`january_t_solve`), a missing file, a W21c report's snapshot (`kind = "w21c"`, January's),
or a t_solve below t_solve_launch (Sec. 2.1).
"""
function pilot_t_solve(timing::AbstractDict, repository::AbstractString)
    design_path = joinpath(repository, timing["design"])
    isfile(design_path) || throw(ArgumentError("[timing] design = $(repr(timing["design"])) is not a file of the repository"))
    t_solve_launch = Float64(TOML.parsefile(design_path)["timing"]["t_solve"])
    from = timing["t_solve_from"]
    if from == "design"
        return (; t_solve = t_solve_launch, t_solve_launch, source = "t_solve_launch of $(timing["design"])", label = "", delay_model = nothing)
    elseif from == "snapshot"
        snapshot_path = joinpath(repository, timing["snapshot"])
        isfile(snapshot_path) || throw(ArgumentError("[timing] snapshot = $(repr(timing["snapshot"])) is not a file of the repository"))
        snapshot = TOML.parsefile(snapshot_path)
        get(snapshot["timing"], "kind", nothing) == "w21c" && throw(
            ArgumentError(
                "the snapshot $(timing["snapshot"]) is a W21c report's (kind = \"w21c\"), January's; phase B reads W21b's snapshot",
            ),
        )
        t_solve = Float64(snapshot["timing"]["t_solve_s"])
        t_solve >= t_solve_launch || throw(
            ArgumentError("t_solve = $t_solve s of the snapshot $(timing["snapshot"]) is below t_solve_launch = $t_solve_launch s"),
        )
        return (; t_solve, t_solve_launch, source = "W21b run $(snapshot["run_id"]) through $(timing["snapshot"])", label = "", delay_model = nothing)
    end
    throw(ArgumentError("[timing] t_solve_from must be \"design\", \"snapshot\" or \"january_snapshot\", got $(repr(from))"))
end

"""
    january_t_solve(timing::AbstractDict, repository::AbstractString, numerics::NamedTuple) -> NamedTuple

January's t_solve from the snapshot `timing["snapshot"]` of W21c's report (`kind =
"w21c"`, tools/decision_timing_snapshot.jl; Sec. 2.1, Result and t_solve; Sec. 3, W39):
`(; t_solve, t_solve_launch, source, label, delay_model)`, times in s. `numerics` holds
the base's `timing` table and both models' numerics tables, `plant` and `controller`.
- With `t_solve_s`, unless it is the fallback target unconfirmed (`target` "fallback
  <fallback target>" and `confirmed` not true): t_solve = `t_solve_s`, labelled with the
  snapshot's `target`; the drawn delay of amendment 2 of 2026-12-30 when the snapshot
  holds `[drawn_delay]` (kind "drawn", with a non-empty residual pool, else an
  `ArgumentError`), taking precedence; otherwise the modelled delay (d) only with
  `delay_model_admissible = true`:
  `delay_model` is then the `[delay_model]` config table (W37) of the snapshot's model,
  `t_solve_launch` and the source "W21c report <run ID>".
- Otherwise (no `t_solve_s`, or an unconfirmed fallback): (a') at the snapshot's
  `fallback_target_s`, labelled "target, not met" (question 15, answer of 2026-12-25),
  never (d).
`ArgumentError`, before anything is written, for a snapshot that is not a W21c report's,
a t_solve_launch other than the launch design's, and a t_solve that fails `check_timing`
on either model's numerics (naming the value in s) or lies below t_solve_launch.
"""
function january_t_solve(timing::AbstractDict, repository::AbstractString, numerics::NamedTuple)
    design_path = joinpath(repository, timing["design"])
    isfile(design_path) || throw(ArgumentError("[timing] design = $(repr(timing["design"])) is not a file of the repository"))
    t_solve_launch = Float64(TOML.parsefile(design_path)["timing"]["t_solve"])
    snapshot_path = joinpath(repository, timing["snapshot"])
    isfile(snapshot_path) || throw(ArgumentError("[timing] snapshot = $(repr(timing["snapshot"])) is not a file of the repository"))
    snapshot = TOML.parsefile(snapshot_path)
    entries = snapshot["timing"]
    get(entries, "kind", nothing) == "w21c" ||
        throw(ArgumentError("the snapshot $(timing["snapshot"]) is not a W21c report's (kind = \"w21c\"); t_solve_from = \"january_snapshot\" reads only those"))
    Float64(entries["t_solve_launch_s"]) == t_solve_launch || throw(
        ArgumentError(
            "t_solve_launch_s = $(entries["t_solve_launch_s"]) s of the snapshot $(timing["snapshot"]) is not t_solve_launch = " *
                "$t_solve_launch s of $(timing["design"])",
        ),
    )
    run_id = String(snapshot["run_id"])
    source = "W21c report $run_id"
    fallback_target = Float64(entries["fallback_target_s"])
    fallback_label = "fallback " * (isinteger(fallback_target) ? "$(Int(fallback_target)) s" : "$fallback_target s")
    unconfirmed = get(entries, "target", nothing) == fallback_label && get(entries, "confirmed", nothing) !== true
    met = haskey(entries, "t_solve_s") && !unconfirmed
    t_solve = met ? Float64(entries["t_solve_s"]) : fallback_target
    label = met ? String(entries["target"]) : "target, not met"
    check = Dict{String, Any}(
        "timing" => merge(Dict{String, Any}(numerics.timing), Dict{String, Any}("fine" => t_solve, "coarse" => t_solve, "t_solve" => t_solve)),
        "numerics" => numerics.plant, "controller" => Dict{String, Any}("numerics" => numerics.controller),
    )
    w21c_check_t_solve(check, "t_solve of the January snapshot $(timing["snapshot"]) ($label)")
    t_solve >= t_solve_launch ||
        throw(ArgumentError("t_solve = $t_solve s of the January snapshot $(timing["snapshot"]) is below t_solve_launch = $t_solve_launch s"))
    delay_model = nothing
    if met && haskey(entries, "drawn_delay")
        # The real-time design (amendment 2 of 2026-12-30) replaces the raised model.
        model = entries["drawn_delay"]
        get(model, "kind", nothing) == "drawn" ||
            throw(ArgumentError("[drawn_delay] of the January snapshot $(timing["snapshot"]) has kind $(repr(get(model, "kind", nothing))), not \"drawn\""))
        pool = get(model, "residuals", nothing)
        (pool isa AbstractVector && !isempty(pool)) ||
            throw(ArgumentError("[drawn_delay] of the January snapshot $(timing["snapshot"]) has no residuals, the Mac's residual pool"))
        delay_model = Dict{String, Any}(
            "form" => model["form"], "c_0" => model["c_0"], "c_r" => model["c_r"], "c_c" => model["c_c"], "c_N" => model["c_N"],
            "workers" => model["workers"], "t_solve_launch" => t_solve_launch, "source" => source, "residuals" => Float64.(pool),
        )
        for key in ("t_GP", "t_U")
            haskey(model, key) && (delay_model[key] = model[key])
        end
    elseif met && get(entries, "delay_model_admissible", nothing) === true
        model = entries["delay_model"]
        delay_model = Dict{String, Any}(
            "form" => model["form"], "c_0" => model["c_0"], "c_r" => model["c_r"], "c_c" => model["c_c"], "c_N" => model["c_N"],
            "workers" => model["workers"], "t_solve_launch" => t_solve_launch, "source" => source,
        )
        for key in ("t_GP", "t_U")
            haskey(model, key) && (delay_model[key] = model[key])
        end
    end
    return (; t_solve, t_solve_launch, source = "$source through $(timing["snapshot"])", label, delay_model)
end

"""
    check_january_search(timing::AbstractDict, repository::AbstractString, search::AbstractDict) -> Nothing

Refuse, before anything is written, a January design whose `[controller.search]`
`search` has another `block_size` than the `[chosen]` configuration of the W21c snapshot
`timing["snapshot"]` (where the snapshot has one): its t_solve and cost model were found
on the chosen search (Sec. 2.1, Criterion: the report is re-run with another January
search named in its config). The `ArgumentError` names both block sizes.
"""
function check_january_search(timing::AbstractDict, repository::AbstractString, search::AbstractDict)
    snapshot_path = joinpath(repository, timing["snapshot"])
    isfile(snapshot_path) || return nothing
    chosen = get(TOML.parsefile(snapshot_path)["timing"], "chosen", nothing)
    chosen === nothing && return nothing
    chosen["block_size"] == search["block_size"] || throw(
        ArgumentError(
            "[controller.search] block_size = $(search["block_size"]), but the January snapshot $(timing["snapshot"]) chose " *
                "$(chosen["search"]) at block_size = $(chosen["block_size"]); re-run the report on the January search",
        ),
    )
    return nothing
end

"""
    decision_points(start::Real, t_solve::Real, t_ads::Real) -> Int

The decision points tau = start + k t_solve (fine = coarse = t_solve) with tau + t_solve at
or before the nominal stop `t_ads` (s): the points whose plan can still take effect.
"""
decision_points(start::Real, t_solve::Real, t_ads::Real) = start + t_solve > t_ads ? 0 : floor(Int, (t_ads - t_solve - start) / t_solve) + 1

"""
    run_config(base::AbstractDict, design::AbstractDict, spec::AbstractDict, t_solve::Real; delay_model::Union{Nothing, AbstractDict} = nothing) -> Dict{String, Any}

The config of the run `spec`: `base` without `[excitation]` and `[layout]`, with the
design's `[run]`, fine = coarse = t_solve = `t_solve` (s) in `[timing]` (and, with a
`delay_model` table, `[timing] delay = "modelled"`, or "drawn" when the table holds
`residuals` (amendment 2 of 2026-12-30), and that `[delay_model]`, W37), `[estimator] kind`
and `[rung] kind` of the run, and the design's `[controller]` tables with the base's
`[css]` as `[controller.css]`; with the run's `plant = "nominal"`, `[departures]` keeps
only its `operating` entries (the nominal point, none of the mismatch), and with
`feed = "constant"`, `[feed]` is `kind = "constant"` (the design feed). The seed is the
base's (`run_seed` sets the run's).
"""
function run_config(
        base::AbstractDict, design::AbstractDict, spec::AbstractDict, t_solve::Real;
        delay_model::Union{Nothing, AbstractDict} = nothing,
    )
    config = deepcopy(Dict{String, Any}(name => value for (name, value) in base if !(name in ("excitation", "layout"))))
    config["run"] = deepcopy(design["run"])
    config["timing"]["fine"] = t_solve
    config["timing"]["coarse"] = t_solve
    config["timing"]["t_solve"] = t_solve
    if delay_model !== nothing
        # A table with the Mac's residual pool is the drawn delay of amendment 2 of 2026-12-30.
        config["timing"]["delay"] = haskey(delay_model, "residuals") ? "drawn" : "modelled"
        config["delay_model"] = deepcopy(Dict{String, Any}(delay_model))
    end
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
    t = if get(timing, "t_solve_from", nothing) == "january_snapshot"
        check_january_search(timing, repository, design["controller"]["search"])
        january_t_solve(
            timing, repository, (; timing = base["timing"], plant = base["numerics"], controller = design["controller"]["numerics"]),
        )
    else
        pilot_t_solve(timing, repository)
    end
    provisional = String.(design["provisional"])
    seeds = haskey(design, "seeds") ? design_table(design, "seeds", SEEDS_ENTRIES) : nothing
    header = [
        "Closed-loop pilot (docs/plans/mpc-closed-loop-harness.md, Sec. 5), set $set; script $SCRIPT.",
        "Plant, feed, mismatch, numerics, Newton start, bounds, recording, measurements and seed from $(design["base"]).",
        "t_solve = $(t.t_solve) s ($(t.source)); fine = coarse = t_solve (question 2 (a')).",
        (isempty(t.label) ? String[] : ["Label of t_solve: $(t.label)."])...,
        (t.delay_model === nothing ? String[] : ["Modelled delay (d), question 2 (d): [timing] delay = \"modelled\" with the report's cost model as [delay_model]."])...,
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
        config = run_config(base, design, spec, t.t_solve; delay_model = spec["rung"] == "replanning" ? t.delay_model : nothing)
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
must be empty or absent, and return the paths written (a design with `kind = "w21c"` goes
to `w21c_main`, whose `output` is the parent of its sets): `<stem>.toml` per run,
`decision_timing_<set>.toml` (W21b's kept run, checked by `decision_timing_settings`; only
if the design has `[decision_timing]`), `run_list.toml`, `batch/closed_loop_<set>.toml`
(the Mac runs, one phase at the design's `[batch]` concurrency; only if a run is on the
Mac, and a `[batch]` without one is refused) and `cluster/closed_loop_<set>.toml` (the
cluster runs, the design's `[cluster]` job). Nothing is written if the design is refused.
"""
function main(design_path::AbstractString, output::AbstractString; repository::AbstractString = CO2CaptureAdsorptionModels.package_root())
    design = TOML.parsefile(design_path)
    get(design, "kind", nothing) == "w21c" && return w21c_main(design_path, output; repository)
    get(design, "kind", nothing) == "ukf_gate" && return ukf_gate_main(design_path, output; repository)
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

# W21c's timing batch (docs/plans/mpc-closed-loop-harness.md, Sec. 2.1 "W21c"; W38, Sec. 3
# "W21c interfaces"): a design with `kind = "w21c"`, written by `w21c_main`.
const W21C_DESIGN_ENTRIES = (
    "kind", "set", "base", "estimator", "provisional", "run", "timing", "controller", "searches", "workers", "ukf_members",
    "ukf", "profile", "batch", "fallback",
)
const W21C_REQUIRED_ENTRIES = (
    "kind", "set", "base", "estimator", "provisional", "run", "timing", "controller", "searches", "workers", "ukf_members", "batch",
)
const W21C_TIMING_ENTRIES = ("target_s", "design")
const W21C_CONTROLLER_ENTRIES = ("Pu_min", "omega", "t_ads_scale", "P_I_scale", "numerics")
const W21C_SEARCH_ENTRIES = ("name", "block_size", "max_evaluations", "direction_type", "initial_frame_size", "min_mesh_size")
const W21C_UKF_ENTRIES = ("search", "workers", "cycles", "warmup_cycles")
const W21C_UKF_ESTIMATOR_ENTRIES = ("label", "spread", "beta", "kappa", "update_every", "noise")
const W21C_UKF_NOISE_ENTRIES = ("P0", "R_v_rate", "R_n")
const W21C_UKF_SIGNAL_TYPES = ("y_out", "P", "T", "T_w")
"""
    W21C_UKF_LABEL -> String

The label of the UKF members' estimator settings (closed-loop plan Sec. 3, Row 11a; user,
2026-12-27): they time the filter's update, and the values the gate uses are set later.
"""
const W21C_UKF_LABEL = "timing input, not a design value"
const W21C_PROFILE_ENTRIES = ("repeats", "cases")
const W21C_BATCH_ENTRIES = ("concurrency", "member_timeout", "prepare", "order")
const W21C_FALLBACK_ENTRIES = ("target_s", "search", "workers")
const PREDICT_TIMING_SCRIPT = "experiments/predict_timing.jl"

"""
    w21c_worker_counts(value::Any, name::AbstractString) -> Vector{Int}

`value` as a non-empty list of distinct positive worker counts; an `ArgumentError` naming
the entry `name` otherwise.
"""
function w21c_worker_counts(value::Any, name::AbstractString)
    (value isa AbstractVector && !isempty(value) && all(w -> w isa Integer && !(w isa Bool) && w >= 1, value) && allunique(value)) ||
        throw(ArgumentError("$name must be a non-empty list of distinct positive worker counts, got $(repr(value))"))
    return Int.(value)
end

"""
    w21c_member_config(base::AbstractDict, design::AbstractDict, search::AbstractDict, workers::Integer, t_solve::Real) -> Dict{String, Any}

The closed-loop member config of the search `search` (a `[[searches]]` table) at
`workers` workers: `base` without `[excitation]` and `[layout]` (its plant, feed, mismatch,
numerics, Newton start, bounds, recording, measurements and seed), with the design's
`[run]`, fine = coarse = t_solve = `t_solve` (s) in `[timing]`, the design's estimator,
re-planning, the design's `[controller]` with the base's `[controller.css]`, `workers` and
the search's entries (all but `name`) as `[controller.search]`, and `[execution]`
julia_threads = `workers`, blas_threads = 1.
"""
function w21c_member_config(base::AbstractDict, design::AbstractDict, search::AbstractDict, workers::Integer, t_solve::Real)
    config = deepcopy(Dict{String, Any}(name => value for (name, value) in base if !(name in ("excitation", "layout"))))
    css = get(get(base, "controller", Dict{String, Any}()), "css", nothing)
    css === nothing && throw(ArgumentError("base = $(repr(design["base"])) has no [controller.css], the controller's Newton start"))
    config["run"] = deepcopy(design["run"])
    config["timing"]["fine"] = t_solve
    config["timing"]["coarse"] = t_solve
    config["timing"]["t_solve"] = t_solve
    config["estimator"] = Dict{String, Any}("kind" => design["estimator"])
    config["rung"] = Dict{String, Any}("kind" => "replanning")
    controller = deepcopy(Dict{String, Any}(design["controller"]))
    controller["css"] = deepcopy(css)
    controller["workers"] = workers
    controller["search"] = Dict{String, Any}(name => deepcopy(value) for (name, value) in search if name != "name")
    config["controller"] = controller
    config["execution"] = Dict{String, Any}("julia_threads" => workers, "blas_threads" => 1)
    return config
end

"""
    w21c_check_t_solve(config::AbstractDict, name::AbstractString) -> Dict

`config`, or an `ArgumentError` naming the design entry `name` and the value of
t_solve (s) if `check_timing` refuses the config's `[timing]` on the plant's `[numerics]`
or on the controller's `[controller.numerics]` (Sec. 2.1: both models' numerics).
"""
function w21c_check_t_solve(config::AbstractDict, name::AbstractString)
    t = config["timing"]
    timing = CO2CaptureAdsorptionModels.DecisionTiming(;
        start = t["start"], coarse = t["coarse"], fine = t["fine"], window = t["window"], t_solve = t["t_solve"], min_gap = t["min_gap"],
    )
    for (model, n) in (("plant", config["numerics"]), ("controller", config["controller"]["numerics"]))
        try
            CO2CaptureAdsorptionModels.check_timing(timing; max_dt = n["max_dt"], first_dt = n["first_dt"], min_dt = n["min_dt"])
        catch caught
            caught isa ArgumentError || rethrow()
            throw(
                ArgumentError("$name = $(Float64(t["t_solve"])) s fails check_timing on the $model's numerics: $(caught.msg)"),
            )
        end
    end
    return config
end

"""
    w21c_profile_config(base::AbstractDict, design::AbstractDict) -> Dict{String, Any}

The per-candidate profile (Sec. 2.1): a config of experiments/predict_timing.jl with the
base's seed, `[case]`, `[departures]` and `[decision_bounds]`, the start `route =
"initial_bed"` to tau = the base's `[timing] start` (s, the first decision point), the
design's `[profile]` repeats and cases, one numerics level `controller` at the design's
`[controller.numerics]`, and `[execution]` = (1, 1): one candidate's prediction on one
thread.
"""
function w21c_profile_config(base::AbstractDict, design::AbstractDict)
    profile = design_table(design, "profile", W21C_PROFILE_ENTRIES)
    level = Dict{String, Any}("name" => "controller")
    merge!(level, deepcopy(design["controller"]["numerics"]))
    return Dict{String, Any}(
        "seed" => CO2CaptureAdsorptionModels.config_seed(base),
        "case" => deepcopy(base["case"]),
        "departures" => deepcopy(get(base, "departures", Dict{String, Any}())),
        "decision_bounds" => deepcopy(base["decision_bounds"]),
        "start" => Dict{String, Any}("route" => "initial_bed", "tau" => base["timing"]["start"]),
        "repeats" => deepcopy(profile["repeats"]),
        "numerics" => [level],
        "cases" => deepcopy(profile["cases"]),
        "execution" => Dict{String, Any}("julia_threads" => 1, "blas_threads" => 1),
    )
end

"""
    w21c_ukf_table(design::AbstractDict, search_names::AbstractVector{<:AbstractString}, workers::AbstractVector{<:Integer}) -> NamedTuple

The design's `[ukf]` table (closed-loop plan Sec. 3, Row 11a): `(; search, workers, cycles,
warmup_cycles, label, spread, beta, kappa, update_every, P0, R_v_rate, R_n)`. `search` is
a name of `search_names`, `workers` worker counts of `workers`, `cycles` and
`warmup_cycles` the members' `[run]` (fewer warm-up cycles than cycles); `[ukf.estimator]`
holds the timing inputs (`label` exactly `W21C_UKF_LABEL`; `spread` = alpha^2 L, 1, from
which the tool computes alpha; `beta`, `kappa`, 1; `update_every`, k) and
`[ukf.estimator.noise]` `P0` and `R_v_rate` (six block values each, in the block order of
`TRANSFORMED_VARIABLES`: 1 for the log and logit blocks, K^2 for T and T_w; R_v_rate per s)
and `[ukf.estimator.noise.R_n]`, one variance per signal type of `W21C_UKF_SIGNAL_TYPES`
(1 for y_out, Pa^2 for P, K^2 for T and T_w). `ArgumentError` naming the entry or value for a
missing or unknown entry (`alpha` among the unknown: it is computed, never typed), another
label, a list not of six values, a search or worker count not of the design.
"""
function w21c_ukf_table(design::AbstractDict, search_names::AbstractVector{<:AbstractString}, workers::AbstractVector{<:Integer})
    ukf = get(design, "ukf", nothing)
    ukf isa AbstractDict || throw(ArgumentError("ukf_members is true, but the design has no [ukf] table (the UKF members' search, workers, run and estimator)"))
    CLOSED_LOOP.TRAINING.check_known_entries(ukf, (W21C_UKF_ENTRIES..., "estimator"); table_name = "ukf")
    lacking = [entry for entry in W21C_UKF_ENTRIES if !haskey(ukf, entry)]
    isempty(lacking) || throw(ArgumentError("[ukf] lacks the entries $(join(lacking, ", "))"))
    search = ukf["search"]
    search in search_names || throw(ArgumentError("[ukf] search = $(repr(search)) is not a search of [[searches]]"))
    ukf_workers = w21c_worker_counts(ukf["workers"], "[ukf] workers")
    for w in ukf_workers
        w in workers || throw(ArgumentError("[ukf] workers holds $w, which is not a worker count of the design"))
    end
    cycles = CLOSED_LOOP.TRAINING.positive_integer(ukf, "cycles"; table_name = "ukf")
    warmup_cycles = get(ukf, "warmup_cycles", nothing)
    (warmup_cycles isa Integer && !(warmup_cycles isa Bool) && 0 <= warmup_cycles < cycles) ||
        throw(ArgumentError("[ukf] warmup_cycles must be an integer from 0 to cycles - 1 = $(cycles - 1), got $(repr(warmup_cycles))"))
    haskey(ukf, "estimator") || throw(ArgumentError("[ukf.estimator] is missing: the UKF members' timing inputs"))
    estimator = ukf["estimator"]
    estimator isa AbstractDict && haskey(estimator, "alpha") && throw(
        ArgumentError("[ukf.estimator] alpha is computed by the tool, sqrt(spread / L) (D033), never typed; remove it"),
    )
    estimator = CLOSED_LOOP.nested_table(ukf, "ukf", "estimator", W21C_UKF_ESTIMATOR_ENTRIES)
    estimator["label"] == W21C_UKF_LABEL ||
        throw(ArgumentError("[ukf.estimator] label must be $(repr(W21C_UKF_LABEL)), got $(repr(estimator["label"]))"))
    spread = CLOSED_LOOP.TRAINING.positive_real(estimator, "spread", "1"; table_name = "ukf.estimator")
    beta, kappa = (CLOSED_LOOP.TRAINING.finite_real(estimator, name, "1"; table_name = "ukf.estimator") for name in ("beta", "kappa"))
    update_every = CLOSED_LOOP.TRAINING.positive_integer(estimator, "update_every"; table_name = "ukf.estimator")
    noise = CLOSED_LOOP.nested_table(estimator, "ukf.estimator", "noise", W21C_UKF_NOISE_ENTRIES)
    blocks = (name::AbstractString, unit::AbstractString) ->
    CLOSED_LOOP.TRAINING.real_list(noise, name, unit; table_name = "ukf.estimator.noise", length = 6)
    P0 = blocks("P0", "1 (log and logit blocks) or K^2 (T, T_w)")
    R_v_rate = blocks("R_v_rate", "s⁻¹ (log and logit blocks) or K^2 s⁻¹ (T, T_w)")
    types = CLOSED_LOOP.nested_table(noise, "ukf.estimator.noise", "R_n", W21C_UKF_SIGNAL_TYPES)
    R_n = Dict{String, Float64}(
        type => CLOSED_LOOP.TRAINING.positive_real(types, type, "the unit squared of the signal type"; table_name = "ukf.estimator.noise.R_n")
            for type in W21C_UKF_SIGNAL_TYPES
    )
    return (;
        search = String(search), workers = ukf_workers, cycles, warmup_cycles = Int(warmup_cycles), label = W21C_UKF_LABEL, spread,
        beta, kappa, update_every, P0, R_v_rate, R_n,
    )
end

"""
    signal_type(name::AbstractString) -> String

The type of a filter signal named `name` (`filter_signals`): the name before `@` (`P@z`,
`T@z`, `T_w@z`), or before the end suffix `_L` or `_0` (`y_out_L`, `y_out_0`).
"""
function signal_type(name::AbstractString)
    occursin('@', name) && return String(first(split(name, '@')))
    (endswith(name, "_L") || endswith(name, "_0")) && return String(chop(name; tail = 2))
    throw(ArgumentError("the filter signal $(repr(name)) has no signal type (a name before @, _L or _0)"))
end

"""
    w21c_ukf_member_config(member::AbstractDict, ukf::NamedTuple, ncells::Integer, signals::AbstractVector{<:AbstractString}) -> Dict{String, Any}

The UKF member (Sec. 2.1, UKF members; Sec. 3, Row 11a) made from the closed-loop member
config `member` (`w21c_member_config` of `[ukf] search` at its worker count): `[run]`
cycles and warm-up cycles of `ukf` (`w21c_ukf_table`; one states file), and `[estimator]
kind = "ukf"` with `[estimator.ukf]` alpha = sqrt(spread / L), L = 6 `ncells` (D033: L +
lambda = alpha^2 L = spread at kappa = 0, with `ncells` the controller's cells), beta,
kappa, update_every, and `[estimator.ukf.noise]` P0 and R_v_rate (the six block values)
and R_n, one variance per filter signal of `signals` (`filter_signals` of the member's
`[measurements]`) by its `signal_type`.
"""
function w21c_ukf_member_config(member::AbstractDict, ukf::NamedTuple, ncells::Integer, signals::AbstractVector{<:AbstractString})
    config = deepcopy(Dict{String, Any}(member))
    config["run"] = Dict{String, Any}("cycles" => ukf.cycles, "warmup_cycles" => ukf.warmup_cycles, "states_cycles_per_file" => ukf.cycles)
    R_n = Float64[]
    for name in signals
        type = signal_type(name)
        haskey(ukf.R_n, type) || throw(ArgumentError("the filter signal $name has the type $type, which [ukf.estimator.noise.R_n] does not give"))
        push!(R_n, ukf.R_n[type])
    end
    config["estimator"] = Dict{String, Any}(
        "kind" => "ukf",
        "ukf" => Dict{String, Any}(
            "alpha" => sqrt(ukf.spread / (6 * ncells)), "beta" => ukf.beta, "kappa" => ukf.kappa, "update_every" => ukf.update_every,
            "noise" => Dict{String, Any}("P0" => copy(ukf.P0), "R_v_rate" => copy(ukf.R_v_rate), "R_n" => R_n),
        ),
    )
    return config
end

"""
    w21c_batch_text(seed::Integer, batch::AbstractDict, members::AbstractVector{<:Tuple}, header::AbstractString, source::AbstractString) -> String

The text of a launcher batch config: one phase at the design's `[batch]` concurrency with
`members` (`(script, config)` pairs, repository paths) in run order, one replicate each,
the design's `prepare` and `member_timeout` (s), and `seed` (recorded; nothing draws from
it).
"""
function w21c_batch_text(
        seed::Integer, batch::AbstractDict, members::AbstractVector{<:Tuple}, header::AbstractString, source::AbstractString,
    )
    config = Dict{String, Any}(
        "seed" => seed, "prepare" => batch["prepare"], "member_timeout" => batch["member_timeout"],
        "phases" => [
            Dict{String, Any}(
                "concurrency" => batch["concurrency"],
                "members" => [Dict{String, Any}("script" => s, "config" => c, "replicates" => 1) for (s, c) in members],
            ),
        ],
    )
    return generated_note(source) * "\n" * "# " * header * "\n" * "#     julia --project experiments/launch.jl <this file>\n" *
        sprint(io -> TOML.print(io, config; sorted = true))
end

"""
    w21c_output(output::AbstractString, set::AbstractString) -> String

The directory `<output>/<set>`, which must be empty or absent; an `ArgumentError` otherwise.
"""
function w21c_output(output::AbstractString, set::AbstractString)
    directory = joinpath(output, set)
    (isdir(directory) && !isempty(readdir(directory))) &&
        throw(ArgumentError("the output directory $(repr(directory)) is not empty; remove it first, so that no stale config is kept"))
    return directory
end

"""
    w21c_main(design_path::AbstractString, output::AbstractString; repository::AbstractString) -> Vector{String}

Write the configs of W21c's timing batch (Sec. 2.1; W38) from the design at `design_path`
(`kind = "w21c"`) into `<output>/<set>/` and, if the design has `[fallback]`,
`<output>/<set>_fallback/`, each empty or absent first; `output` is the parent,
experiments/configs/closed_loop for the repository. Return the paths written.

In `<set>/`: one closed-loop member per search and worker count, `<set>_<search>_w<w>.toml`
(`w21c_member_config` at t_solve = the design's `[timing] target_s`, s); with `ukf_members =
true`, one UKF member per `[ukf] workers` count, `<set>_ukf_b<block>_w<w>.toml`
(`w21c_ukf_member_config`, run-list kind "ukf"; Sec. 3, Row 11a); with `[profile]`,
`<set>_profile.toml` (`w21c_profile_config`); `run_list.toml` (`set`, `seed`, `t_solve_s`
and one `[[members]]` per member: `name`, `kind`, `search`, `block_size`, `workers`,
`config`; the `[batch] order` members, then the `skip` members); and
`batch/closed_loop_<set>.toml`, the members in the design's `[batch] order`. A member in the
optional `[batch] skip` list is written and listed but left out of the batch.
In `<set>_fallback/`: the fallback search's members at its worker counts at fine = coarse =
t_solve = `[fallback] target_s` (s), otherwise the 5 s members,
`<set>_fallback_<search>_w<w>.toml`; `run_list.toml`; and per worker count
`batch/closed_loop_<set>_fallback_w<w>.toml` holding the 1-worker member, then that count's
(the 1-worker member once).

Every member is checked by `check_timing` on both models' numerics and by closed_loop.jl's
`closed_loop_settings`, and the profile by predict_timing.jl's `timing_settings`, before
anything is written. `ArgumentError`, writing nothing, naming the value in s for: a target
below t_solve_launch (the `[timing] t_solve` of the launch design `[timing] design`); a
target or fallback target that `check_timing` refuses; a fallback target not above the
target; and for an `order` or `skip` that repeats or adds a member, a member in both or in
neither, unknown or missing
design entries, a repeated search name, a fallback search or worker count not in the
design, a fallback without 1 worker, a `[ukf]` table that `w21c_ukf_table` refuses or none
with `ukf_members = true`, and a non-empty output directory.
"""
function w21c_main(design_path::AbstractString, output::AbstractString; repository::AbstractString)
    design = TOML.parsefile(design_path)
    CLOSED_LOOP.TRAINING.check_known_entries(design, W21C_DESIGN_ENTRIES; table_name = "design")
    missing_entries = [entry for entry in W21C_REQUIRED_ENTRIES if !haskey(design, entry)]
    isempty(missing_entries) || throw(ArgumentError("the W21c design lacks the entries $(join(missing_entries, ", "))"))
    design["kind"] == "w21c" || throw(ArgumentError("w21c_main needs a design with kind = \"w21c\", got $(repr(design["kind"]))"))
    source = "tools/" * basename(design_path)
    set = String(design["set"])
    design_table(design, "run", RUN_ENTRIES)
    timing = design_table(design, "timing", W21C_TIMING_ENTRIES)
    design_table(design, "controller", W21C_CONTROLLER_ENTRIES)
    design["ukf_members"] isa Bool || throw(ArgumentError("ukf_members must be true or false, got $(repr(design["ukf_members"]))"))
    workers = w21c_worker_counts(design["workers"], "workers")

    base_path = joinpath(repository, design["base"])
    isfile(base_path) || throw(ArgumentError("base = $(repr(design["base"])) is not a file of the repository"))
    base = TOML.parsefile(base_path)
    seed = CO2CaptureAdsorptionModels.config_seed(base)
    launch_path = joinpath(repository, timing["design"])
    isfile(launch_path) || throw(ArgumentError("[timing] design = $(repr(timing["design"])) is not a file of the repository"))
    t_solve_launch = Float64(TOML.parsefile(launch_path)["timing"]["t_solve"])
    target = Float64(timing["target_s"])
    target >= t_solve_launch || throw(
        ArgumentError("[timing] target_s = $target s is below t_solve_launch = $t_solve_launch s of $(timing["design"])"),
    )

    searches = design["searches"]
    (searches isa AbstractVector && !isempty(searches) && all(s -> s isa AbstractDict, searches)) ||
        throw(ArgumentError("the design needs a non-empty array of tables [[searches]]"))
    for (k, search) in enumerate(searches)
        CLOSED_LOOP.TRAINING.check_known_entries(search, (W21C_SEARCH_ENTRIES..., "extra"); table_name = "searches.$k")
        lacking = [entry for entry in W21C_SEARCH_ENTRIES if !haskey(search, entry)]
        isempty(lacking) || throw(ArgumentError("[searches.$k] lacks the entries $(join(lacking, ", "))"))
    end
    search_names = [String(search["name"]) for search in searches]
    allunique(search_names) || throw(ArgumentError("a search name is repeated in [[searches]]: $(join(search_names, ", "))"))
    # Read whenever given, so that a design keeping [ukf] with ukf_members = false is still checked.
    ukf = (design["ukf_members"] || haskey(design, "ukf")) ? w21c_ukf_table(design, search_names, workers) : nothing

    provisional = String.(design["provisional"])
    header = (t_solve::Real, what::AbstractString) -> [
        "W21c timing batch (docs/plans/mpc-closed-loop-harness.md, Sec. 2.1), set $set; script $SCRIPT.",
        "Plant, feed, mismatch, numerics, Newton start, bounds, recording, measurements and seed from $(design["base"]).",
        "t_solve = $t_solve s ($what); fine = coarse = t_solve (question 2 (a')).",
        "Members of one search differ only in [controller] workers and [execution] julia_threads (CL12).",
        "PROVISIONAL (closed-loop plan, Sec. 2.1 and questions 12 (a), 14 (a)):",
        ("  - " * item for item in provisional)...,
    ]
    target_header = header(target, "the design's [timing] target_s, the user's target of 2026-12-24")
    config_path = (directory::AbstractString, stem::AbstractString) -> "experiments/configs/closed_loop/$directory/$stem.toml"
    members = NamedTuple[]
    for search in searches, w in workers
        name = String(search["name"])
        stem = "$(set)_$(name)_w$w"
        config = w21c_member_config(base, design, search, w, target)
        w21c_check_t_solve(config, "[timing] target_s")
        Base.invokelatest(CLOSED_LOOP.closed_loop_settings, config)
        push!(
            members, (;
                stem, kind = "closed_loop", script = SCRIPT, search = name, block_size = search["block_size"], workers = w, config,
                text = config_text(config, target_header, source),
            ),
        )
    end
    if design["ukf_members"]
        search = searches[findfirst(==(ukf.search), search_names)]
        ncells = CLOSED_LOOP.TRAINING.positive_integer(design["controller"]["numerics"], "ncells"; table_name = "controller.numerics")
        L = 6 * ncells
        ukf_lines = [
            "UKF member (Sec. 2.1, UKF members; closed-loop plan Sec. 3, Row 11a): the $(ukf.search) member of this worker count with",
            "[estimator] kind = \"ukf\" and $(ukf.warmup_cycles) warm-up of $(ukf.cycles) cycles; it times the filter's update (t_U), and its",
            "decisions do not enter the criterion. Its estimator settings (user, 2026-12-27):",
            "  - estimator.ukf.alpha: $(ukf.label); sqrt(spread / L) with spread = $(ukf.spread) and L = 6 * $ncells = $L (D033)",
            ("  - estimator.ukf.$entry: $(ukf.label)" for entry in ("beta", "kappa", "update_every", "noise.P0", "noise.R_v_rate"))...,
            "  - estimator.ukf.noise.R_n: $(ukf.label); per filter signal from its type ($(join(W21C_UKF_SIGNAL_TYPES, ", ")))",
        ]
        for w in ukf.workers
            member = w21c_member_config(base, design, search, w, target)
            signals = CO2CaptureAdsorptionModels.filter_signals(Base.invokelatest(CLOSED_LOOP.closed_loop_settings, member).training.measurements)
            config = w21c_ukf_member_config(member, ukf, ncells, signals)
            w21c_check_t_solve(config, "[timing] target_s")
            Base.invokelatest(CLOSED_LOOP.closed_loop_settings, config)
            push!(
                members, (;
                    stem = "$(set)_ukf_b$(search["block_size"])_w$w", kind = "ukf", script = SCRIPT, search = ukf.search,
                    block_size = search["block_size"], workers = w, config, text = config_text(config, [target_header; ukf_lines], source),
                ),
            )
        end
    end
    if haskey(design, "profile")
        profile = w21c_profile_config(base, design)
        Base.invokelatest(PREDICT_TIMING.timing_settings, profile)
        profile_header = [
            "W21c per-candidate profile (docs/plans/mpc-closed-loop-harness.md, Sec. 2.1), set $set; script $PREDICT_TIMING_SCRIPT.",
            "The base's plant ($(design["base"])) at the controller numerics, from the initial bed to tau = its [timing] start.",
            "PROVISIONAL (closed-loop plan, Sec. 2.1):",
            ("  - " * item for item in provisional if startswith(item, "profile.") || item == "controller.numerics")...,
        ]
        push!(
            members, (;
                stem = "$(set)_profile", kind = "predict_timing", script = PREDICT_TIMING_SCRIPT, search = "", block_size = 0, workers = 1,
                config = profile, text = config_text(profile, profile_header, source),
            ),
        )
    end

    given = get(design, "batch", nothing)
    with_skip = given isa AbstractDict && haskey(given, "skip")
    batch = design_table(design, "batch", with_skip ? (W21C_BATCH_ENTRIES..., "skip") : W21C_BATCH_ENTRIES)
    names_of = (entry::AbstractString) -> begin
        value = get(batch, entry, String[])
        (value isa AbstractVector && all(o -> o isa AbstractString, value)) ||
            throw(ArgumentError("[batch] $entry must be a list of member names, got $(repr(value))"))
        value
    end
    order, skip = names_of("order"), names_of("skip")
    stems = [member.stem for member in members]
    for (entry, listed) in (("order", order), ("skip", skip)), stem in listed
        stem in stems || throw(ArgumentError("[batch] $entry names $(repr(stem)), which is not a member of set $set"))
        count(==(stem), listed) == 1 || throw(ArgumentError("[batch] $entry repeats the member $(repr(stem))"))
        entry == "skip" && stem in order && throw(ArgumentError("[batch] order and skip both name the member $(repr(stem))"))
    end
    left_out = [stem for stem in stems if !(stem in order) && !(stem in skip)]
    isempty(left_out) || throw(ArgumentError("[batch] order and skip leave out the members $(join(left_out, ", "))"))
    by_stem = Dict(member.stem => member for member in members)

    fallback_set = "$(set)_fallback"
    fallback_members = NamedTuple[]
    fallback_target = nothing
    if haskey(design, "fallback")
        fallback = design_table(design, "fallback", W21C_FALLBACK_ENTRIES)
        fallback_target = Float64(fallback["target_s"])
        fallback_target > target || throw(
            ArgumentError("[fallback] target_s = $fallback_target s is not above the target, [timing] target_s = $target s"),
        )
        name = fallback["search"]
        name in search_names || throw(ArgumentError("[fallback] search = $(repr(name)) is not a search of [[searches]]"))
        fallback_workers = w21c_worker_counts(fallback["workers"], "[fallback] workers")
        for w in fallback_workers
            w in workers || throw(ArgumentError("[fallback] workers holds $w, which is not a worker count of the design"))
        end
        1 in fallback_workers || throw(ArgumentError("[fallback] workers must hold 1, the CL12 reference of every confirmation batch"))
        search = searches[findfirst(==(name), search_names)]
        fallback_header = header(
            fallback_target, "the design's [fallback] target_s, the 10 s fallback of question 15 (d); confirmation batch",
        )
        for w in fallback_workers
            config = w21c_member_config(base, design, search, w, fallback_target)
            w21c_check_t_solve(config, "[fallback] target_s")
            Base.invokelatest(CLOSED_LOOP.closed_loop_settings, config)
            push!(
                fallback_members, (;
                    stem = "$(fallback_set)_$(name)_w$w", kind = "closed_loop", script = SCRIPT, search = name,
                    block_size = search["block_size"], workers = w, config,
                    text = config_text(config, [fallback_header; "Set $fallback_set: the confirmation batch of the fallback target."], source),
                ),
            )
        end
    end

    directory = w21c_output(output, set)
    fallback_directory = isempty(fallback_members) ? nothing : w21c_output(output, fallback_set)
    written = String[]
    write_set = (directory::AbstractString, set_name::AbstractString, set_members::AbstractVector, t_solve::Real) -> begin
        mkpath(directory)
        for member in set_members
            path = joinpath(directory, "$(member.stem).toml")
            write(path, member.text)
            push!(written, path)
        end
        entries = map(set_members) do member
            entry = Dict{String, Any}("name" => member.stem, "kind" => member.kind, "config" => config_path(set_name, member.stem))
            if member.kind in ("closed_loop", "ukf")
                entry["search"] = member.search
                entry["block_size"] = member.block_size
                entry["workers"] = member.workers
            end
            entry
        end
        run_list = Dict{String, Any}("set" => set_name, "seed" => seed, "t_solve_s" => t_solve, "members" => entries)
        path = joinpath(directory, "run_list.toml")
        write(path, generated_note(source) * "\n" * sprint(io -> TOML.print(io, run_list; sorted = true)))
        push!(written, path)
    end
    write_set(directory, set, [by_stem[stem] for stem in [order; skip]], target)
    batch_members = [(by_stem[stem].script, config_path(set, stem)) for stem in order]
    path = joinpath(mkpath(joinpath(directory, "batch")), "closed_loop_$set.toml")
    write(path, w21c_batch_text(seed, batch, batch_members, "Launcher batch of W21c's timing runs, set $set (PROVISIONAL member_timeout).", source))
    push!(written, path)
    fallback_directory === nothing && return written

    write_set(fallback_directory, fallback_set, fallback_members, fallback_target)
    reference = only(member for member in fallback_members if member.workers == 1)
    for member in fallback_members
        listed = member.workers == 1 ? [reference] : [reference, member]
        path = joinpath(mkpath(joinpath(fallback_directory, "batch")), "closed_loop_$(fallback_set)_w$(member.workers).toml")
        text = w21c_batch_text(
            seed, batch, [(m.script, config_path(fallback_set, m.stem)) for m in listed],
            "Confirmation batch of the $(fallback_target) s fallback at $(member.workers) workers, with the 1-worker CL12 reference (question 15 (d)).",
            source,
        )
        write(path, text)
        push!(written, path)
    end
    return written
end

# The UKF gate's sets (docs/plans/mpc-ukf-filter.md, question 6; UF27-UF32): a design
# with `kind = "ukf_gate"`, written by `ukf_gate_main`, checked by test/ukf_gate_configs.jl:
#
#     julia --project tools/closed_loop_configs.jl tools/closed_loop_design_ukf_gate.toml experiments/configs/closed_loop
const UKF_GATE_DESIGN_ENTRIES = ("kind", "base", "reference", "noise", "provisional", "sets", "cluster")
const UKF_GATE_SET_ENTRIES = ("set", "cycles", "warmup_cycles")
# The tables in which the gate's configs may differ from the reference run's (r11's) config
# (UF28): the estimator, the run length, the timing and the sensor set; every other table
# (plant, departures, feed, seed, [css], [controller*]) is the reference's, so its start
# profiles are the gate's starts (user decisions 1 and 4, 27 Dec 2026).
const UKF_GATE_ASIDE = ("estimator", "run", "timing", "measurements")

"""
    ukf_gate_noise(snapshot_path::AbstractString, base_path::AbstractString, repository::AbstractString) -> Dict{String, Any}

The parsed noise snapshot at `snapshot_path` (tools/ukf_gate_noise_snapshot.jl), checked
against the repository: measured on the closed-loop config `base_path` (a repository path,
the design's `base`), and current, the SHA-256 of that config and of its Fig. 3 file equal
to those of the tracked files. `ArgumentError` naming the paths or both hashes otherwise.
"""
function ukf_gate_noise(snapshot_path::AbstractString, base_path::AbstractString, repository::AbstractString)
    isfile(snapshot_path) || throw(ArgumentError("the noise snapshot $(repr(snapshot_path)) is not a file"))
    snapshot = TOML.parsefile(snapshot_path)
    snapshot["closed_loop_config"] == base_path || throw(
        ArgumentError(
            "the noise snapshot $(repr(snapshot_path)) was measured on the closed-loop config $(snapshot["closed_loop_config"]), " *
                "not the design's base $base_path; its controller is not the gate's",
        ),
    )
    for (key, path) in (("closed_loop_config_sha256", snapshot["closed_loop_config"]), ("fig3_sha256", snapshot["fig3"]))
        current = bytes2hex(open(sha256, joinpath(repository, path)))
        snapshot[key] == current || throw(
            ArgumentError("the noise snapshot $(repr(snapshot_path)) is stale: its $key $(snapshot[key]) is not $current, the hash of $path"),
        )
    end
    return snapshot
end

"""
    ukf_gate_configs(base::AbstractDict, snapshot::AbstractDict, cycles::Integer, warmup_cycles::Integer) -> NamedTuple

The gate's two configs `(; ukf, no_correction)` from the W21c UKF member `base` (user
decision 4): `[run]` cycles and warm-up cycles (one states file, as `w21c_ukf_member_config`
sets it, open point 13); `[measurements]` the noise run's sensor set, its fractions of the
column length L (read from the controller's column) as positions in m, its `wall`, and the
base's sampling interval; `[estimator.ukf.noise]` P0, R_v_rate and R_n of `snapshot`, the
base's alpha, beta, kappa and update_every unchanged; the twin the same with `[estimator]
kind = "no_correction"`. Both checked by `closed_loop_settings`; `ArgumentError` if the
filter signals of the sensor set are not the snapshot's `R_n_signals`, naming both.
"""
function ukf_gate_configs(base::AbstractDict, snapshot::AbstractDict, cycles::Integer, warmup_cycles::Integer)
    config = deepcopy(Dict{String, Any}(base))
    config["run"] = Dict{String, Any}("cycles" => cycles, "warmup_cycles" => warmup_cycles, "states_cycles_per_file" => cycles)
    L = Base.invokelatest(CLOSED_LOOP.closed_loop_settings, base).p_controller.column.L
    fractions = snapshot["measurements"]
    config["measurements"] = Dict{String, Any}(
        "T_positions" => fractions["T_fractions"] .* L, "P_positions" => fractions["P_fractions"] .* L, "wall" => fractions["wall"],
        "sampling_interval" => base["measurements"]["sampling_interval"],
    )
    noise = snapshot["noise"]
    config["estimator"]["ukf"]["noise"] = Dict{String, Any}("P0" => noise["P0"], "R_v_rate" => noise["R_v_rate"], "R_n" => noise["R_n"])
    settings = Base.invokelatest(CLOSED_LOOP.closed_loop_settings, config)
    signals = CO2CaptureAdsorptionModels.filter_signals(settings.training.measurements)
    signals == noise["R_n_signals"] || throw(
        ArgumentError("the gate's filter signals $(join(signals, ", ")) are not the noise snapshot's R_n_signals $(join(noise["R_n_signals"], ", "))"),
    )
    twin = deepcopy(config)
    twin["estimator"] = Dict{String, Any}("kind" => "no_correction")
    Base.invokelatest(CLOSED_LOOP.closed_loop_settings, twin)
    return (; ukf = config, no_correction = twin)
end

"""
    ukf_gate_main(design_path::AbstractString, output::AbstractString; repository::AbstractString) -> Vector{String}

Write the UKF gate's sets of the design at `design_path` (`kind = "ukf_gate"`) into
`<output>/<set>/`, each empty or absent: per set `closed_loop_<set>_ukf.toml` and
`closed_loop_<set>_no_correction.toml` (`ukf_gate_configs` of the design's `base` with the
noise snapshot `noise`, `ukf_gate_noise`), `run_list.toml` and the cluster array manifest
`cluster/closed_loop_<set>.toml` (both runs, one replicate each, the design's `[cluster]`
job). Refused, with nothing written: unknown or missing design entries; a base that is not
a UKF config; a `reference` config that differs from the base outside `UKF_GATE_ASIDE`,
naming the tables; a snapshot `ukf_gate_noise` or `ukf_gate_configs` refuses; an output
set directory that is not empty. Returns the paths written.
"""
function ukf_gate_main(design_path::AbstractString, output::AbstractString; repository::AbstractString)
    design = TOML.parsefile(design_path)
    CLOSED_LOOP.TRAINING.check_known_entries(design, UKF_GATE_DESIGN_ENTRIES; table_name = "design")
    for entry in UKF_GATE_DESIGN_ENTRIES
        haskey(design, entry) || throw(ArgumentError("the design $(repr(design_path)) has no $entry"))
    end
    source = "tools/" * basename(design_path)
    base = TOML.parsefile(joinpath(repository, design["base"]))
    get(base["estimator"], "kind", nothing) == "ukf" || throw(ArgumentError("the base $(design["base"]) is not a UKF config ([estimator] kind)"))
    reference = TOML.parsefile(joinpath(repository, design["reference"]))
    differences = sort!([String(k) for k in setdiff(union(keys(base), keys(reference)), UKF_GATE_ASIDE) if get(base, k, nothing) != get(reference, k, nothing)])
    isempty(differences) || throw(
        ArgumentError("the base $(design["base"]) differs from the reference $(design["reference"]) in $(join(differences, ", ")); the reference's starts are not the gate's"),
    )
    snapshot = ukf_gate_noise(joinpath(repository, design["noise"]), design["base"], repository)
    cluster = design_table(design, "cluster", CLUSTER_ENTRIES)
    provisional = String.(design["provisional"])
    header = [
        "UKF gate (docs/plans/mpc-ukf-filter.md, question 6; user decisions of 27 Dec 2026), set SET; script $SCRIPT.",
        "The W21c UKF member $(design["base"]) with the run length, sensor set and noise below; every other table",
        "equals the reference $(design["reference"]) (r11's run setup), whose start profiles gave P0.",
        "Noise from the kept run $(snapshot["run_id"]) (experiments/ukf_noise.jl) through tools/ukf_gate_noise.toml;",
        "R_n from the instrument accuracies of Krishnamurthy et al. (2014), Fig. 3 ($(snapshot["fig3"]), checked by the user",
        "$(snapshot["fig3_checked_by_user"])) plus the measured grid mismatch. Sensor set: the noise run's fractions of L.",
        "  - estimator.ukf.noise.P0: PROVISIONAL; the largest start gap per block of $(snapshot["source_run"]), T_w from the noise config",
        "  - estimator.ukf.noise.R_v_rate: PROVISIONAL; measured, plant against controller over $(snapshot["interval_s"]) s, $(snapshot["samples"]) samples",
        "  - estimator.ukf.noise.R_n: PROVISIONAL; Fig. 3 accuracy as one standard deviation plus the grid mismatch, per signal",
        "  - estimator.ukf.alpha, beta, kappa, update_every: the base's (D033)",
        "PROVISIONAL (filter plan question 6):",
        ("  - " * item for item in provisional)...,
    ]
    generated = NamedTuple[]
    for spec in design["sets"]
        CLOSED_LOOP.TRAINING.check_known_entries(spec, UKF_GATE_SET_ENTRIES; table_name = "sets")
        set = String(spec["set"])
        directory = joinpath(output, set)
        (isdir(directory) && !isempty(readdir(directory))) &&
            throw(ArgumentError("the output directory $(repr(directory)) is not empty; remove it first, so that no stale config is kept"))
        configs = ukf_gate_configs(base, snapshot, spec["cycles"], spec["warmup_cycles"])
        set_header = replace.(header, "set SET" => "set $set")
        push!(generated, (; set, directory, configs, header = set_header))
    end
    written = String[]
    for g in generated
        mkpath(g.directory)
        config_path = (estimator::AbstractString) -> "experiments/configs/closed_loop/$(g.set)/closed_loop_$(g.set)_$estimator.toml"
        runs = Dict{String, Any}[]
        for (estimator, config) in (("ukf", g.configs.ukf), ("no_correction", g.configs.no_correction))
            path = joinpath(g.directory, "closed_loop_$(g.set)_$estimator.toml")
            write(path, config_text(config, g.header, source))
            push!(written, path)
            push!(
                runs, Dict{String, Any}(
                    "stem" => "closed_loop_$(g.set)_$estimator", "name" => estimator, "rung" => config["rung"]["kind"],
                    "estimator" => estimator, "machine" => "cluster", "config" => config_path(estimator),
                ),
            )
        end
        seed = CO2CaptureAdsorptionModels.config_seed(g.configs.ukf)
        run_list = Dict{String, Any}("set" => g.set, "seed" => seed, "t_solve_s" => g.configs.ukf["timing"]["t_solve"], "runs" => runs)
        path = joinpath(g.directory, "run_list.toml")
        write(path, generated_note(source) * "\n" * sprint(io -> TOML.print(io, run_list; sorted = true)))
        push!(written, path)
        manifest = ARRAY.array_manifest_text(seed, cluster, [(SCRIPT, config_path(e), 1) for e in ("ukf", "no_correction")])
        Base.invokelatest(ARRAY.job_resources, TOML.parse(manifest))
        path = joinpath(mkpath(joinpath(g.directory, "cluster")), "closed_loop_$(g.set).toml")
        write(path, generated_note(source) * "\n" * "# Array manifest of the UKF gate's runs, set $(g.set) (experiments/cluster/README.md).\n" * manifest)
        push!(written, path)
    end
    return written
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: julia --project tools/closed_loop_configs.jl <design.toml> <output directory>")
    foreach(println, main(ARGS...))
end
