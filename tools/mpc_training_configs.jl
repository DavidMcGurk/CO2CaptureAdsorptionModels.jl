# Config tool of the MPC training-data runs (docs/plans/mpc-interface-and-training-data.md,
# Sec. 2.11 B1, W12): reads a design file (tools/mpc_training_design.toml) and writes into
# an empty or absent output directory one run config of experiments/mpc_training.jl per
# run of the design, the run list `run_list.toml` (per run its seed and the rejections
# before it; per plant its mismatch factors; the gaps), the launcher batch config
# `batch/mpc_training_<set>.toml` and the cluster array manifest
# `cluster/mpc_training_<set>.toml`; restarts (P4 of Sec. 2.12) run in the batch's second
# phase and from a second manifest, `cluster/mpc_training_<set>_restart.toml`, submitted
# after the first has finished, into the same results root. Each config is checked by the script's own
# `mpc_training_settings` before it is written. Its seed is the first of the run's
# documented candidate seeds whose parametric feed draw the run class's range accepts
# (rejection rule of Sec. 2.11); its mismatch factors are drawn from the design seed. The
# output for the repository is experiments/configs/mpc_training/<set>/, committed, and
# checked byte for byte by test TD1 (test/mpc_training_configs.jl).
#
#     julia --project tools/mpc_training_configs.jl tools/mpc_training_design.toml experiments/configs/mpc_training/pilot
using CO2CaptureAdsorptionModels: CO2CaptureAdsorptionModels, accepted_feed_trajectory, load_relation
using StableRNGs: StableRNG
using TOML: TOML

# The training script, whose config checks, parameters and feed stream the tool uses, and
# the array-manifest writer, each in its own module: both define their own `main`.
# Base.include: the tests include this file into a bare Module(), which has no `include`.
const TRAINING = Module(:TrainingScript)
Base.include(TRAINING, joinpath(@__DIR__, "..", "experiments", "mpc_training.jl"))
const ARRAY = Module(:ArrayManifestWriter)
Base.include(ARRAY, joinpath(@__DIR__, "..", "experiments", "common", "array_manifest.jl"))

const SCRIPT = "experiments/mpc_training.jl"
const DESIGN_ENTRIES = (
    "seed", "set", "provisional", "case", "numerics", "css", "run", "lengths", "decision_offsets", "timing",
    "measurements",
    "feed", "held_out", "classes", "excitation", "mismatch", "plants", "seeds", "batch", "cluster", "runs", "gaps",
)
const CASE_ENTRIES = ("parameter_set", "P_L", "t_ads", "nominal")
const NUMERICS_ENTRIES = ("ncells", "max_dt", "first_dt_factor", "min_dt", "nonlinear_tolerance", "simulator")
const RUN_ENTRIES = ("warmup_cycles", "states_cycles_per_file")
const DECISION_OFFSETS_ENTRIES = ("t_ads_offset", "P_I_offset")
const FEED_ENTRIES = (
    "load_table", "y_table", "flow_table", "level_dwell", "ramp_time", "sigma_y", "corr_time_y", "sigma_f", "corr_time_f",
    "rho", "margin_sigmas",
)
const CLASS_NAMES = ("training", "test")
const CLASS_ENTRIES = ("load_range", "y_range", "flow_range")
const MISMATCH_ENTRIES = ("fields", "levels")
const PLANT_ENTRIES = ("name", "level")
const SEEDS_ENTRIES = ("start", "stride", "attempts")
const BATCH_ENTRIES = ("concurrency", "member_timeout", "prepare")
const CLUSTER_ENTRIES = ("memory_bytes", "walltime_s")
const RUN_SPEC_ENTRIES = (
    "name", "plant", "policy", "class", "length", "feed_noise", "hold_factor", "seed_from", "feed", "layout",
)
# A restart (P4 of plan Sec. 2.12) names only the run it restarts and the cycle.
const RESTART_SPEC_ENTRIES = ("name", "restart_from", "restart_cycle")
const POLICIES = ("feedback", "space_filling", "nominal")
const FEEDS = ("parametric", "constant")
const LAYOUTS = ("interface", "mocca")
const GAP_ENTRIES = ("name", "reason")
# The unit written beside each config entry that has one (the script's docstrings).
const UNITS = Dict(
    "P_L" => "Pa", "max_dt" => "s", "first_dt" => "s", "min_dt" => "s", "t_ads_min" => "s", "t_ads_max" => "s",
    "P_I_min" => "Pa", "P_I_max" => "Pa", "start" => "s", "coarse" => "s", "fine" => "s", "window" => "s",
    "t_solve" => "s", "min_gap" => "s", "adsorption_times" => "s", "T_positions" => "m", "P_positions" => "m",
    "sampling_interval" => "s", "hold" => "s", "duration" => "s", "level_dwell" => "s", "ramp_rate" => "load/s",
    "corr_time_y" => "s", "corr_time_f" => "s", "K_baseline" => "s per unit purity", "amplitude_t_ads" => "s", "amplitude_P_I" => "Pa",
    "dwell" => "cycles",
)

"""
    entry(table::AbstractDict, name::AbstractString, where_::AbstractString) -> Any

The entry `name` of the design table `table`; an `ArgumentError` naming `[where_] name`
if it is missing.
"""
function entry(table::AbstractDict, name::AbstractString, where_::AbstractString)
    haskey(table, name) || throw(ArgumentError("[$where_] lacks the entry $name"))
    return table[name]
end

"""
    design_table(design::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}) -> AbstractDict

The table `[name]` of the design, holding only `entries` (unknown entries refused, naming
them).
"""
function design_table(design::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}})
    table = TRAINING.config_table(design, name)
    TRAINING.check_known_entries(table, entries; table_name = name)
    return table
end

"""
    toml_value(x::Any) -> String

`x` written as a TOML value: strings quoted, numbers in full precision (`repr`), arrays
element by element.
"""
toml_value(x::AbstractString) = repr(String(x))
toml_value(x::Bool) = string(x)
toml_value(x::Integer) = string(x)
toml_value(x::AbstractFloat) = repr(Float64(x))
toml_value(x::AbstractVector) = "[" * join(toml_value.(x), ", ") * "]"

"""
    nearest_grid_time(t::Real, max_dt::Real) -> Float64

The multiple of `max_dt` (s) nearest the time `t` (s), the earlier of two equally near:
the recording point "the grid time nearest half the nominal adsorption step" (Sec. 2.11).
"""
function nearest_grid_time(t::Real, max_dt::Real)
    k = floor(Int, t / max_dt)
    # The division may round across an integer; the multiples decide.
    while k * max_dt > t
        k -= 1
    end
    while (k + 1) * max_dt <= t
        k += 1
    end
    lower, upper = k * max_dt, (k + 1) * max_dt
    return Float64(t - lower <= upper - t ? lower : upper)
end

"""
    mismatch_factors(design::AbstractDict) -> Dict{String, Vector{Pair{String, Float64}}}

The mismatch factors of each plant of the design (plan Sec. 2.11, B1; question 9 (a)):
from `StableRNG(design seed)`, plants in the order of `[[plants]]` and fields in the order
of `[mismatch] fields`, each factor 1 + h (2u - 1) with u one `rand()` and h the plant's
level's half-width (1); no draw for a plant at level "none".
"""
function mismatch_factors(design::AbstractDict)
    mismatch = design_table(design, "mismatch", MISMATCH_ENTRIES)
    fields = String.(entry(mismatch, "fields", "mismatch"))
    levels = entry(mismatch, "levels", "mismatch")
    rng = StableRNG(CO2CaptureAdsorptionModels.config_seed(design))
    factors = Dict{String, Vector{Pair{String, Float64}}}()
    for (k, plant) in enumerate(entry(design, "plants", "design"))
        TRAINING.check_known_entries(plant, PLANT_ENTRIES; table_name = "plants[$k]")
        name, level = entry(plant, "name", "plants[$k]"), entry(plant, "level", "plants[$k]")
        haskey(factors, name) && throw(ArgumentError("[plants[$k]] name $(repr(name)) is used by an earlier plant"))
        factors[name] = Pair{String, Float64}[]
        level == "none" && continue
        haskey(levels, level) || throw(ArgumentError("[plants[$k]] level $(repr(level)) is not among [mismatch.levels] or \"none\""))
        h = TRAINING.finite_real(levels, level, "1"; table_name = "mismatch.levels", lower = 0)
        for field in fields
            push!(factors[name], field => 1 + h * (2 * rand(rng) - 1))
        end
    end
    return factors
end

"""
    class_margin(design::FeedDesign, class::AbstractString, margin::Real) -> Nothing

The rule of Sec. 2.11 for one run's feed `design`: over its load range (the ends and the
load table's knots inside it), the load relation plus and minus `margin` σ stays inside
the class range, for y_feed and the flow factor; an `ArgumentError` naming
`margin_sigmas` and the class otherwise.
"""
function class_margin(design::CO2CaptureAdsorptionModels.FeedDesign, class::AbstractString, margin::Real)
    lo, hi = design.load_range
    loads = [lo; filter(l -> lo < l < hi, design.load_table); hi]
    relation = [load_relation(design, l) for l in loads]
    for (values, sigma, range, name) in (
            (first.(relation), design.sigma_y, design.y_range, "y_feed"), (last.(relation), design.sigma_f, design.flow_range, "flow factor"),
        )
        (minimum(values) - margin * sigma >= range[1] && maximum(values) + margin * sigma <= range[2]) || throw(
            ArgumentError(
                "[classes.$class] load_range = $(design.load_range) gives $name from $(minimum(values)) to " *
                    "$(maximum(values)), which with margin_sigmas = $margin times sigma = $sigma leaves the class range $range",
            ),
        )
    end
    return nothing
end

"""
    nominal_point(case::AbstractDict, row_t_ads::Real) -> NamedTuple

The nominal t_ads of the design's `[case]` (s), as `(; t_ads, t_ads_factor, nominal_note)`:
the factor on the Table 6 row's t_ads `row_t_ads` (s) that each config writes as its
`operating.t_ads` departure, and the header lines naming its source. `[case]` holds exactly
one of `t_ads` (s; the factor is t_ads / row_t_ads, no note) and `nominal`, the path, from
the repository root or absolute, of a snapshot written by tools/mpc_nominal_point.jl of a
kept nominal retune (MPC plan Sec. 2.14): its `t_ads_factor` is taken as it is, and t_ads
= t_ads_factor × row_t_ads, as `apply_departures` rebuilds it. `ArgumentError` otherwise,
or if the snapshot's departure is not of this row's t_ads.
"""
function nominal_point(case::AbstractDict, row_t_ads::Real)
    (haskey(case, "t_ads") == haskey(case, "nominal")) && throw(
        ArgumentError("[case] must hold exactly one of t_ads (s) and nominal (a snapshot of tools/mpc_nominal_point.jl), got $(join(sort!(collect(keys(case))), ", "))")
    )
    if haskey(case, "t_ads")
        t_ads = TRAINING.positive_real(case, "t_ads", "s"; table_name = "case")
        return (; t_ads, t_ads_factor = t_ads / row_t_ads, nominal_note = String[])
    end
    name = entry(case, "nominal", "case")
    path = isabspath(name) ? name : joinpath(@__DIR__, "..", name)
    isfile(path) || throw(ArgumentError("[case] nominal = $(repr(name)): no such snapshot file"))
    snapshot = TOML.parsefile(path)
    nominal = snapshot["nominal"]
    departure = only(nominal["departures"])
    (departure["input"] == "operating.t_ads" && departure["spec_value"] == row_t_ads && departure["factor"] === nominal["t_ads_factor"]) ||
        throw(ArgumentError("[case] nominal = $(repr(name)): its departure $(repr(departure)) is not of this row's t_ads = $row_t_ads s"))
    t_ads_factor = nominal["t_ads_factor"]
    note = [
        "nominal point: kept run $(snapshot["run_id"]) (nominal.toml SHA-256 $(snapshot["nominal_toml_sha256"]), through $name),",
        "t_ads_factor $(repr(t_ads_factor)) on the row's t_ads (Sec. 2.14).",
    ]
    return (; t_ads = t_ads_factor * row_t_ads, t_ads_factor, nominal_note = note)
end

"""
    design_runs(design::AbstractDict, source::AbstractString) -> NamedTuple

The runs of a parsed design file, checked, as `(; runs, gaps, factors, set, seed,
provisional, source)`; `source` is the design file named in each generated file's note
(`generated_note`). Each run is a NamedTuple of `stem` (`mpc_train_<set>_<class>_r<k>`, k
counting the runs of its class in design order), its design `spec` (name, plant, policy,
class, length, feed, layout, restart_from, restart_cycle), `cycles` (warm-up plus the
length's cycles), `seed`, `first_candidate`, `rejections` and `seed_from` (the name of the
run whose seed it takes, or ""), its `config` (`run_config`) and `text`. Run r (from 1)
tries the seeds `start + (r - 1) stride + j`, j = 0 to `attempts - 1`, and takes the first
whose feed draw on the run's feed stream (`training_streams`) `feed_trajectory` accepts
(`accepted_feed_trajectory`); a run with `seed_from` takes that earlier run's seed, which
its own draw must accept. The held-out range is the open interval lo < y_feed < hi of
`[held_out] y_feed = [lo, hi]` (lo < hi, or refused), at either edge of the feed range: a test-class trajectory
that does not enter it is refused, as is a training class whose y_range overlaps it
(neither ending at or below lo nor starting at or above hi) and a class load range that
breaks `class_margin`. A run of `feed = "constant"` (the design feed, P6 of plan Sec.
2.12) draws nothing and takes its first candidate (or its `seed_from`); `feed_noise` and
`hold_factor` are refused for it. `layout = "mocca"` needs the policy "nominal" and the
constant feed. A restart (`restart_from`, an earlier run, and `restart_cycle`, from 1 to
its cycles; P4) takes that run's spec, seed and config with `[initial] route = "state"`,
the source config's repository path and the cycle, and no `[css]`.
"""
function design_runs(design::AbstractDict, source::AbstractString)
    TRAINING.check_known_entries(design, DESIGN_ENTRIES; table_name = "design")
    seed = CO2CaptureAdsorptionModels.config_seed(design)
    set = entry(design, "set", "design")
    (set isa AbstractString && occursin(r"^[a-z][a-z0-9]*$", set)) ||
        throw(ArgumentError("[design] set must be lower-case letters and digits, got $(repr(set))"))
    provisional = String.(entry(design, "provisional", "design"))
    case = design_table(design, "case", CASE_ENTRIES)
    numerics = design_table(design, "numerics", NUMERICS_ENTRIES)
    run_table = design_table(design, "run", RUN_ENTRIES)
    lengths = TRAINING.config_table(design, "lengths")
    decision_offsets = design_table(design, "decision_offsets", DECISION_OFFSETS_ENTRIES)
    # Tables passed into each config as they are: their entries are the script's own.
    design_table(design, "css", TRAINING.CSS_ENTRIES)
    design_table(design, "timing", TRAINING.TIMING_ENTRIES)
    design_table(design, "measurements", TRAINING.MEASUREMENTS_ENTRIES)
    design_table(design, "excitation", Tuple(filter(!=("feedback"), collect(TRAINING.EXCITATION_ENTRIES))))
    family = design_table(design, "feed", FEED_ENTRIES)
    held_out = design_table(design, "held_out", ("y_feed",))
    held_out_y = TRAINING.real_list(held_out, "y_feed", "1"; table_name = "held_out", length = 2)
    classes = TRAINING.config_table(design, "classes")
    TRAINING.check_known_entries(classes, CLASS_NAMES; table_name = "classes")
    for name in CLASS_NAMES
        TRAINING.exact_table(classes, name, CLASS_ENTRIES)
    end
    training_y = TRAINING.real_list(classes["training"], "y_range", "1"; table_name = "classes.training", length = 2)
    lo, hi = held_out_y
    lo < hi || throw(ArgumentError("[held_out] y_feed = $held_out_y must be [lo, hi] with lo < hi, in 1"))
    (training_y[2] <= lo || training_y[1] >= hi) || throw(
        ArgumentError(
            "[classes.training] y_range = $training_y overlaps the held_out range $lo < y_feed < $hi; it must end at or below $lo or start at or above $hi",
        ),
    )
    seeds = design_table(design, "seeds", SEEDS_ENTRIES)
    stride = TRAINING.positive_integer(seeds, "stride"; table_name = "seeds")
    attempts = TRAINING.positive_integer(seeds, "attempts"; table_name = "seeds")
    attempts <= stride || throw(ArgumentError("[seeds] attempts = $attempts must not exceed stride = $stride, so that runs' seeds differ"))
    start = TRAINING.positive_integer(seeds, "start"; table_name = "seeds")
    factors = mismatch_factors(design)

    # The nominal point: the Table 6 row of [case] with t_ads as a departure (as point TM of
    # tools/x1_levels.toml), the bounds relative to it (Sec. 2.14).
    case_config = Dict{String, Any}("case" => Dict{String, Any}("spec" => "haghpanah2013", "parameter_set" => case["parameter_set"], "P_L" => case["P_L"]))
    row = TRAINING.case_parameters(case_config).operating
    (; t_ads, t_ads_factor, nominal_note) = nominal_point(case, row.t_ads)
    t_ads_offset = TRAINING.real_list(decision_offsets, "t_ads_offset", "s"; table_name = "decision_offsets", length = 2)
    P_I_offset = TRAINING.real_list(decision_offsets, "P_I_offset", "Pa"; table_name = "decision_offsets", length = 2)
    bounds = (t_ads .+ t_ads_offset, row.P_I .+ P_I_offset)
    max_dt = TRAINING.positive_real(numerics, "max_dt", "s")
    first_dt = TRAINING.positive_real(numerics, "first_dt_factor", "1") * max_dt
    warmup = entry(run_table, "warmup_cycles", "run")
    margin = TRAINING.finite_real(family, "margin_sigmas", "1"; table_name = "feed", lower = 0)
    load_table = TRAINING.real_list(family, "load_table", "load"; table_name = "feed")
    ramp_rate = (last(load_table) - first(load_table)) / TRAINING.positive_real(family, "ramp_time", "s"; table_name = "feed")

    runs = NamedTuple[]
    counts = Dict{String, Int}()
    seeds_by_name = Dict{String, Int}()
    for (r, spec) in enumerate(entry(design, "runs", "design"))
        where_ = "runs[$r]"
        if haskey(spec, "restart_from")
            TRAINING.check_known_entries(spec, RESTART_SPEC_ENTRIES; table_name = where_)
            name = entry(spec, "name", where_)
            haskey(seeds_by_name, name) && throw(ArgumentError("[$where_] name $(repr(name)) is used by an earlier run"))
            push!(runs, restart_run(runs, spec, where_, counts, set, seed, source))
            seeds_by_name[name] = last(runs).seed
            continue
        end
        TRAINING.check_known_entries(spec, RUN_SPEC_ENTRIES; table_name = where_)
        name = entry(spec, "name", where_)
        haskey(seeds_by_name, name) && throw(ArgumentError("[$where_] name $(repr(name)) is used by an earlier run"))
        plant = entry(spec, "plant", where_)
        haskey(factors, plant) || throw(ArgumentError("[$where_] plant $(repr(plant)) is not among [[plants]]"))
        policy = entry(spec, "policy", where_)
        policy in POLICIES || throw(ArgumentError("[$where_] policy must be one of $(join(POLICIES, ", ")), got $(repr(policy))"))
        class = entry(spec, "class", where_)
        class in CLASS_NAMES || throw(ArgumentError("[$where_] class must be one of $(join(CLASS_NAMES, ", ")), got $(repr(class))"))
        length_name = entry(spec, "length", where_)
        haskey(lengths, length_name) || throw(ArgumentError("[$where_] length $(repr(length_name)) is not among [lengths]"))
        cycles = warmup + TRAINING.positive_integer(lengths, length_name; table_name = "lengths")
        feed_kind = get(spec, "feed", "parametric")
        feed_kind in FEEDS || throw(ArgumentError("[$where_] feed must be one of $(join(FEEDS, ", ")), got $(repr(feed_kind))"))
        layout = get(spec, "layout", "interface")
        layout in LAYOUTS || throw(ArgumentError("[$where_] layout must be one of $(join(LAYOUTS, ", ")), got $(repr(layout))"))
        (layout == "interface" || (policy == "nominal" && feed_kind == "constant")) || throw(
            ArgumentError("[$where_] layout \"mocca\" runs the nominal decision under the design feed: it needs policy \"nominal\" and feed \"constant\""),
        )
        constant = feed_kind == "constant"
        for key in ("feed_noise", "hold_factor")
            constant && haskey(spec, key) && throw(ArgumentError("[$where_] $key applies to a parametric feed, not feed \"constant\""))
        end
        noise = TRAINING.boolean_entry(merge(Dict("feed_noise" => true), spec), "feed_noise"; table_name = where_)
        hold_factor = TRAINING.positive_real(merge(Dict("hold_factor" => 1.0), spec), "hold_factor", "1"; table_name = where_)
        seed_from = get(spec, "seed_from", "")
        (isempty(seed_from) || haskey(seeds_by_name, seed_from)) ||
            throw(ArgumentError("[$where_] seed_from = $(repr(seed_from)) names no earlier run"))
        k = counts[class] = get(counts, class, 0) + 1
        stem = "mpc_train_$(set)_$(class)_r$k"

        config = run_config(
            design, (;
                t_ads_factor, bounds, first_dt, cycles, class, policy, noise, hold_factor, ramp_rate, row, t_ads,
                plant_factors = factors[plant], feed = feed_kind, layout,
            ),
        )
        settings = TRAINING.mpc_training_settings(TOML.parse(config_text(config, (; stem, seed = 0, header = String[], source))))
        first_candidate = start + (r - 1) * stride
        candidates = isempty(seed_from) ? collect(first_candidate:(first_candidate + attempts - 1)) : [seeds_by_name[seed_from]]
        accepted = if constant
            (; seed = first(candidates), rejections = 0)
        else
            feed_design = settings.feed.design
            class_margin(feed_design, class, noise ? margin : 0.0)
            stream = (s::Integer) -> TRAINING.training_streams(Dict{String, Any}("seed" => s)).feed
            try
                accepted_feed_trajectory(stream, candidates, feed_design)
            catch caught
                caught isa ArgumentError || rethrow()
                throw(ArgumentError("[$where_] $name: $(caught.msg) (seeds $(first(candidates)) to $(last(candidates)))"))
            end
        end
        !constant && class == "test" && !any(y -> lo < y < hi, accepted.trajectory.y_feed) && throw(
            ArgumentError(
                "[$where_] $name: the test trajectory of seed $(accepted.seed) does not enter the held_out range " *
                    "$lo < y_feed < $hi (B4); change the design",
            ),
        )
        seeds_by_name[name] = accepted.seed
        kinds = constant ? ", the constant design feed" * (layout == "mocca" ? ", on Mocca's own layout (P6)" : "") : ""
        header = [
            "run $name: plant $plant, policy $policy, class $class, $length_name ($cycles cycles, the first $warmup warm-up)$kinds.",
            "design seed $seed: draws the mismatch factors of [departures]; recorded here for traceability only.",
            if !isempty(seed_from) && constant
                "seed: taken from run $seed_from (seed_from), so that the two configs differ only where the design says."
            elseif !isempty(seed_from)
                "seed: taken from run $seed_from (seed_from), so that both draw the same load levels and decisions."
            elseif constant
                "seed: candidate 1 of this run's sequence from $first_candidate; a constant feed draws nothing."
            else
                "seed: candidate $(accepted.rejections + 1) of this run's sequence from $first_candidate; $(accepted.rejections) rejected (Sec. 2.11)."
            end,
        ]
        text = config_text(config, (; stem, seed = accepted.seed, header = [header; nominal_note; provisional_lines(provisional)], source))
        push!(
            runs, (;
                stem, spec = (; name, plant, policy, class, length = length_name, feed = feed_kind, layout, restart_from = "", restart_cycle = 0),
                cycles, seed = accepted.seed, first_candidate = isempty(seed_from) ? first_candidate : accepted.seed,
                rejections = accepted.rejections, seed_from, noise, hold = constant ? 0.0 : settings.feed.design.hold, config,
                provisional, nominal_note, text,
            ),
        )
    end
    gaps = map(enumerate(get(design, "gaps", []))) do (k, gap)
        TRAINING.check_known_entries(gap, GAP_ENTRIES; table_name = "gaps[$k]")
        (; name = entry(gap, "name", "gaps[$k]"), reason = entry(gap, "reason", "gaps[$k]"))
    end
    return (; runs, gaps, factors, set, seed, provisional, source)
end

"""
    provisional_lines(provisional::AbstractVector{<:AbstractString}) -> Vector{String}

The header lines of a config that list the design's provisional entries.
"""
provisional_lines(provisional::AbstractVector{<:AbstractString}) =
    ["PROVISIONAL (question 20; placeholders, not cited or decided values):"; ["  - $item" for item in provisional]]

"""
    restart_run(runs::AbstractVector, spec::AbstractDict, where_::AbstractString, counts::AbstractDict, set::AbstractString, design_seed::Integer, design_source::AbstractString) -> NamedTuple

The restart `spec` (`name`, `restart_from`, `restart_cycle`) of the design's `[[runs]]`
entry `where_`, after the `runs` made so far, as `design_runs` returns a run: the run
`restart_from` names, with its stem counted in its class (`counts`, updated), its seed,
and its config with `[initial] route = "state"`, `source_config` the source config's
repository path and `cycle` = `restart_cycle` (1 to the source's cycles), without `[css]`
(P4 of plan Sec. 2.12; the restart regenerates the feed and the decisions from them).
`design_source` is the design file named in the config's note (`generated_note`).
`ArgumentError` naming the entry otherwise.
"""
function restart_run(
        runs::AbstractVector, spec::AbstractDict, where_::AbstractString, counts::AbstractDict, set::AbstractString,
        design_seed::Integer, design_source::AbstractString,
    )
    from = entry(spec, "restart_from", where_)
    k = findfirst(run -> run.spec.name == from, runs)
    k === nothing && throw(ArgumentError("[$where_] restart_from = $(repr(from)) names no earlier run"))
    source = runs[k]
    cycle = get(spec, "restart_cycle", nothing)
    (cycle isa Integer && !(cycle isa Bool) && 1 <= cycle <= source.cycles) ||
        throw(ArgumentError("[$where_] restart_cycle must be an integer from 1 to the $(source.cycles) cycles of $from, got $(repr(cycle))"))
    name, class = entry(spec, "name", where_), source.spec.class
    n = counts[class] = get(counts, class, 0) + 1
    stem = "mpc_train_$(set)_$(class)_r$n"
    initial = "initial" => Pair{String, Any}["route" => "state", "source_config" => config_path(set, source.stem), "cycle" => Int(cycle)]
    config = [(table == "initial" ? initial : table => entries) for (table, entries) in source.config if table != "css"]
    (; plant, policy) = source.spec
    header = [
        "run $name: a restart of run $from ($(source.stem)) from the saved start of its cycle $cycle (P4, Sec. 2.12),",
        "the cycles $cycle to $(source.cycles) of plant $plant, policy $policy, class $class, $(source.spec.length), in a new process.",
        "Every table but [initial] is the source's: the feed and the decisions are regenerated from them and the seed.",
        "design seed $design_seed: draws the mismatch factors of [departures]; recorded here for traceability only.",
    ]
    text = config_text(config, (; stem, seed = source.seed, header = [header; source.nominal_note; provisional_lines(source.provisional)], source = design_source))
    TRAINING.mpc_training_settings(TOML.parse(text))
    return (;
        stem, spec = merge(source.spec, (; name, restart_from = from, restart_cycle = Int(cycle))), source.cycles, source.seed,
        first_candidate = source.seed, rejections = 0, seed_from = "", source.noise, source.hold, config, source.provisional, source.nominal_note, text,
    )
end

"""
    config_path(set::AbstractString, stem::AbstractString) -> String

The repository path of the generated config `stem` of the design set `set`.
"""
config_path(set::AbstractString, stem::AbstractString) = "experiments/configs/mpc_training/$set/$stem.toml"

"""
    run_config(design::AbstractDict, run::NamedTuple) -> Vector{Pair{String, Vector{Pair{String, Any}}}}

The tables of one run config in order, each a list of `entry => value`, from the design
and the run's derived values `run`: the bounds (s, Pa), `first_dt` (s), `cycles`, its
class, policy, feed noise, hold factor, `ramp_rate` (load s⁻¹), the Table 6 row's
operating parameters `row`, the nominal `t_ads` (s), its plant's factors, its `feed`
kind (`[feed] kind = "constant"` for "constant") and `layout` (a `[layout]` table for
"mocca" only, so that the configs of earlier designs stay as they were). The policy
"nominal" is `[excitation] policy = "nominal"`.
"""
function run_config(design::AbstractDict, run::NamedTuple)
    case, numerics, family, timing = design["case"], design["numerics"], design["feed"], design["timing"]
    class = design["classes"][run.class]
    o = run.row
    t_ads_max = run.bounds[1][2]
    hold = timing["coarse"] * run.hold_factor
    # One hold interval of slack: the run time accumulates in floating point, so the last
    # cycle can end a rounding error after cycles × the longest cycle.
    feed = Pair{String, Any}[
        "kind" => "parametric", "hold" => hold,
        "duration" => run.cycles * (o.t_press + t_ads_max + o.t_bd + o.t_evac) + hold,
        "load_range" => class["load_range"], "level_dwell" => family["level_dwell"], "ramp_rate" => run.ramp_rate,
        "load_table" => family["load_table"], "y_table" => family["y_table"], "flow_table" => family["flow_table"],
        "sigma_y" => run.noise ? family["sigma_y"] : 0.0, "corr_time_y" => family["corr_time_y"],
        "sigma_f" => run.noise ? family["sigma_f"] : 0.0, "corr_time_f" => family["corr_time_f"], "rho" => family["rho"],
        "y_range" => class["y_range"], "flow_range" => class["flow_range"],
    ]
    run.feed == "constant" && (feed = Pair{String, Any}["kind" => "constant"])
    excitation = design["excitation"]
    excitation_entries = run.policy == "nominal" ? Pair{String, Any}["policy" => "nominal"] : Pair{String, Any}[
            "feedback" => run.policy == "feedback";
            [name => excitation[name] for name in TRAINING.EXCITATION_ENTRIES if name != "feedback" && haskey(excitation, name)]
        ]
    layout = run.layout == "mocca" ? ["layout" => Pair{String, Any}["mode" => "mocca"]] : Pair{String, Vector{Pair{String, Any}}}[]
    return [
        "case" => Pair{String, Any}["spec" => "haghpanah2013", "parameter_set" => case["parameter_set"], "P_L" => case["P_L"]],
        "numerics" => Pair{String, Any}[
            "ncells" => numerics["ncells"], "max_dt" => numerics["max_dt"], "first_dt" => run.first_dt,
            "min_dt" => numerics["min_dt"], "nonlinear_tolerance" => numerics["nonlinear_tolerance"],
            "simulator" => numerics["simulator"],
        ],
        "run" => Pair{String, Any}[
            "cycles" => run.cycles, "warmup_cycles" => design["run"]["warmup_cycles"],
            "states_cycles_per_file" => design["run"]["states_cycles_per_file"],
        ],
        "initial" => Pair{String, Any}["route" => "newton"],
        "css" => Pair{String, Any}[name => design["css"][name] for name in TRAINING.CSS_ENTRIES if haskey(design["css"], name)],
        "decision_bounds" => Pair{String, Any}[
            "t_ads_min" => run.bounds[1][1], "t_ads_max" => t_ads_max, "P_I_min" => run.bounds[2][1], "P_I_max" => run.bounds[2][2],
        ],
        "timing" => Pair{String, Any}[name => timing[name] for name in TRAINING.TIMING_ENTRIES if haskey(timing, name)],
        "recording" => Pair{String, Any}["adsorption_times" => [nearest_grid_time(run.t_ads / 2, numerics["max_dt"])]],
        "measurements" => Pair{String, Any}[
            name => design["measurements"][name] for name in TRAINING.MEASUREMENTS_ENTRIES if haskey(design["measurements"], name)
        ],
        "feed" => feed,
        "excitation" => excitation_entries,
        layout...,
        "execution" => Pair{String, Any}["julia_threads" => 1, "blas_threads" => 1],
        "departures" => Pair{String, Any}["operating.t_ads" => run.t_ads_factor; run.plant_factors],
    ]
end

"""
    generated_note(source::AbstractString) -> String

The first line of every file the tool writes: the note that it is generated, naming the
design file `source` (`tools/<design file name>`, as `main` passes it).
"""
generated_note(source::AbstractString) = "# Generated by tools/mpc_training_configs.jl from $source; do not edit."

"""
    config_text(config::AbstractVector{<:Pair}, run::NamedTuple) -> String

The text of a run config: the generated-file note, the comment lines `run.header`, the
`seed` `run.seed` and the tables of `config` (`run_config`) in order, each entry with its
unit (`UNITS`) where it has one.
"""
function config_text(config::AbstractVector{<:Pair}, run::NamedTuple)
    io = IOBuffer()
    println(io, generated_note(run.source))
    println(io, "# Regenerate into an empty directory: julia --project tools/mpc_training_configs.jl <design> <directory>")
    println(io, "# MPC training data (docs/plans/mpc-interface-and-training-data.md, Secs. 2.11, 2.12), $(run.stem).")
    println(io, "# Script: $SCRIPT, through experiments/launch.jl or the cluster array manifest.")
    for line in run.header
        println(io, "# ", line)
    end
    println(io, "seed = $(run.seed)")
    for (table, entries) in config
        println(io)
        println(io, "[$table]")
        for (name, value) in entries
            println(io, name, " = ", toml_value(value), haskey(UNITS, name) ? "   # $(UNITS[name])" : "")
        end
    end
    return String(take!(io))
end

"""
    run_list_text(generated::NamedTuple) -> String

The run list of the design (`design_runs`'s result): the design seed and set; per run its
stem, design name, plant, policy, class, length, feed kind, layout, `restart_from` and
`restart_cycle` ("" and 0 for a run that is not a restart), cycles, seed, first candidate
seed, rejections, `seed_from`, feed noise, hold interval (s; 0 for a constant feed) and
its config's repository path; per plant its mismatch factors; the gaps with their
reasons.
"""
function run_list_text(generated::NamedTuple)
    record = Dict{String, Any}(
        "design_seed" => generated.seed, "set" => generated.set,
        "runs" => [
            Dict{String, Any}(
                "stem" => run.stem, "name" => run.spec.name, "plant" => run.spec.plant, "policy" => run.spec.policy,
                "class" => run.spec.class, "length" => run.spec.length, "feed" => run.spec.feed, "layout" => run.spec.layout,
                "restart_from" => run.spec.restart_from, "restart_cycle" => run.spec.restart_cycle, "cycles" => run.cycles,
                "seed" => run.seed, "first_candidate" => run.first_candidate, "rejections" => run.rejections,
                "seed_from" => run.seed_from, "feed_noise" => run.noise, "hold_s" => run.hold,
                "config" => config_path(generated.set, run.stem),
            ) for run in generated.runs
        ],
        "plants" => [
            Dict{String, Any}("name" => name, "departures" => Dict{String, Any}(factors)) for (name, factors) in sort!(collect(generated.factors))
        ],
        "gaps" => [Dict{String, Any}("name" => gap.name, "reason" => gap.reason) for gap in generated.gaps],
    )
    header = generated_note(generated.source) * "\n" *
        "# The run list of set $(generated.set): seeds and rejections per run (Sec. 2.11), mismatch factors per plant,\n" *
        "# and the runs no config can express yet (gaps).\n"
    return header * sprint(io -> TOML.print(io, record; sorted = true))
end

"""
    members(generated::NamedTuple; restarts::Bool) -> Vector{Tuple{String, String, Int}}

`(script, config, replicates)` of the runs of `generated` that are restarts (`restarts =
true`) or are not, in run order, with one replicate.
"""
members(generated::NamedTuple; restarts::Bool) =
    [(SCRIPT, config_path(generated.set, run.stem), 1) for run in generated.runs if !isempty(run.spec.restart_from) == restarts]

"""
    batch_text(generated::NamedTuple, batch::AbstractDict) -> String

The launcher batch config of the design: its seed, `prepare`, `member_timeout` (s) and
one phase at `concurrency` with every run that is not a restart, then, if there are
restarts, a second phase with them, so that each runs after its source (the launcher
runs phases in order).
"""
function batch_text(generated::NamedTuple, batch::AbstractDict)
    phase = (restarts::Bool) -> Dict{String, Any}(
        "concurrency" => batch["concurrency"],
        "members" => [Dict{String, Any}("script" => s, "config" => c, "replicates" => n) for (s, c, n) in members(generated; restarts)],
    )
    phases = [phase(false)]
    isempty(members(generated; restarts = true)) || push!(phases, phase(true))
    config = Dict{String, Any}(
        "seed" => generated.seed, "prepare" => batch["prepare"], "member_timeout" => batch["member_timeout"], "phases" => phases,
    )
    header = generated_note(generated.source) * "\n" *
        "# Launcher batch of set $(generated.set) (Mac). Concurrency and member_timeout are the design's PROVISIONAL\n" *
        "# values; the launch batches come from experiments/mpc_training_report.jl (Sec. 2.13).\n" *
        "#     julia --project experiments/launch.jl <this file>\n"
    return header * sprint(io -> TOML.print(io, config; sorted = true))
end

"""
    main(design_path::AbstractString, output::AbstractString) -> Vector{String}

Write the configs of the design file at `design_path` into the directory `output`, which
must be empty or absent, and return the paths written: `<stem>.toml` per run
(`design_runs`), `run_list.toml` (`run_list_text`), `batch/mpc_training_<set>.toml`
(`batch_text`) and `cluster/mpc_training_<set>.toml` (the array manifest of the runs that
are not restarts, written by `array_manifest_text` with the design's `[cluster]` job),
and, if the design has restarts, `cluster/mpc_training_<set>_restart.toml` with them, to
be submitted once the first array has finished, into the same results root. Nothing is
written if the design is refused.
"""
function main(design_path::AbstractString, output::AbstractString)
    design = TOML.parsefile(design_path)
    (isdir(output) && !isempty(readdir(output))) &&
        throw(ArgumentError("the output directory $(repr(output)) is not empty; remove it first, so that no stale config is kept"))
    generated = design_runs(design, "tools/" * basename(design_path))
    batch = design_table(design, "batch", BATCH_ENTRIES)
    cluster = design_table(design, "cluster", CLUSTER_ENTRIES)
    manifest = ARRAY.array_manifest_text(generated.seed, cluster, members(generated; restarts = false))
    ARRAY.job_resources(TOML.parse(manifest))
    restarts = members(generated; restarts = true)
    restart_manifest = isempty(restarts) ? nothing : ARRAY.array_manifest_text(generated.seed, cluster, restarts)
    written = String[]
    mkpath(output)
    for run in generated.runs
        path = joinpath(output, "$(run.stem).toml")
        write(path, run.text)
        push!(written, path)
    end
    path = joinpath(output, "run_list.toml")
    write(path, run_list_text(generated))
    push!(written, path)
    name = "mpc_training_$(generated.set).toml"
    path = joinpath(mkpath(joinpath(output, "batch")), name)
    write(path, batch_text(generated, batch))
    push!(written, path)
    path = joinpath(mkpath(joinpath(output, "cluster")), name)
    write(
        path, generated_note(generated.source) * "\n" *
            "# Array manifest of set $(generated.set) (experiments/cluster/README.md): the configs of the batch's first phase.\n" * manifest,
    )
    push!(written, path)
    if restart_manifest !== nothing
        path = joinpath(output, "cluster", "mpc_training_$(generated.set)_restart.toml")
        write(
            path, generated_note(generated.source) * "\n" *
                "# Array manifest of the restarts of set $(generated.set) (P4, Sec. 2.12): submit it once the array of\n" *
                "# mpc_training_$(generated.set).toml has finished, with the same RESULTS_ROOT, where each finds its source run.\n" *
                restart_manifest,
        )
        push!(written, path)
    end
    return written
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: julia --project tools/mpc_training_configs.jl <design.toml> <output directory>")
    foreach(println, main(ARGS...))
end
