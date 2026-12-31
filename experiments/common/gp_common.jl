# Shared parts of the PSE Gaussian-process experiments (experiments/gp_fit.jl,
# experiments/gp_selection.jl, experiments/gp_evaluate.jl, experiments/gp_learning_curve.jl,
# experiments/gp_timing.jl; docs/plans/pse-gaussian-processes.md, Secs. 3-9): the config
# tables, the runs of the launch with their split, the thinned fitting samples and inducing
# inputs, the validation scores, the evaluation domain, the physics table of a
# predictions.csv or a W19 batch, the state summaries of a no-correction W19 table (plan
# Sec. 11.14) and fits restored from their run directories. Paths in a config are relative
# to the repository root or absolute.
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using TOML: TOML

Base.include(@__MODULE__, joinpath(@__DIR__, "execution.jl"))

const GP_TOP = ("seed", "execution", "inputs", "model", "fit", "initial")
const GP_INPUTS_TABLE = ("batch", "run_list", "runs_root", "split", "physics", "state_source")
# Optional [inputs] entries: the folder of a physics batch's member run directories.
const GP_INPUTS_OPTIONAL = ("physics_runs_root",)
const GP_MODEL = ("kind", "output", "inputs", "inducing", "samples_per_cycle", "optimise_inducing", "fit_runs", "score_runs")
const GP_FIT = ("g_abstol", "iterations", "jitter", "rho_threshold", "flat_tolerance", "flat_share", "restarts", "start_spread", "coverage_levels")
const GP_INITIAL = ("variance", "weight", "noise_variance", "rho", "beta_2")
# Optional [fit] entry of a gp_fit config: an earlier fit run as the first start (plan Sec. 11.17).
const GP_FIT_OPTIONAL = ("start_from",)
# The relative tolerance on the source fit's recorded standardisation (plan Sec. 11.17).
const GP_START_RTOL = 1.0e-12

"""
    gp_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}; optional::Tuple{Vararg{AbstractString}} = ()) -> AbstractDict

The table `name` of a config, refusing a missing table, a missing entry of `entries` or an
entry in neither `entries` nor `optional`.
"""
function gp_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}; optional::Tuple{Vararg{AbstractString}} = ())
    haskey(config, name) || throw(ArgumentError("config: no [$name] table"))
    table = config[name]
    unknown = setdiff(keys(table), entries, optional)
    isempty(unknown) || throw(ArgumentError("config [$name]: unknown entries $(sort!(collect(unknown)))"))
    absent = setdiff(entries, keys(table))
    isempty(absent) || throw(ArgumentError("config [$name]: missing entries $(sort!(collect(absent)))"))
    return table
end

"""
    gp_fit_settings(config::AbstractDict; extra::Tuple{Vararg{AbstractString}} = ()) -> NamedTuple

The checked config of a fit: `inputs`, `model`, `fit` (with the initial values as
`initial`), `execution`. Refuses unknown top-level entries other than `extra`, an
unknown model kind or output, `optimise_inducing = true` (plan question 11: the joint
optimisation is not implemented), `samples_per_cycle` below 1, `fit_runs` other than
fitting or training and `score_runs` other than validation or test, and a physics table
missing for M2-M4. `[inputs] physics_runs_root` is optional (`gp_physics_table`). `[fit]
start_from` is optional in a gp_fit config (no `extra`), a non-empty path of an earlier
fit run (plan Sec. 11.17; `start_from`, `nothing` without it), and refused in the configs
of the other experiments (with `extra`), which do not read it.
"""
function gp_fit_settings(config::AbstractDict; extra::Tuple{Vararg{AbstractString}} = ())
    unknown = setdiff(keys(config), (GP_TOP..., extra...))
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(sort!(collect(unknown)))"))
    CO2CaptureAdsorptionModels.config_seed(config)
    inputs = gp_table(config, "inputs", GP_INPUTS_TABLE; optional = GP_INPUTS_OPTIONAL)
    model = gp_table(config, "model", GP_MODEL)
    fit = gp_table(config, "fit", GP_FIT; optional = GP_FIT_OPTIONAL)
    start_from = get(fit, "start_from", nothing)
    start_from === nothing || isempty(extra) ||
        throw(ArgumentError("config [fit]: start_from is read by experiments/gp_fit.jl only, not with [$(join(extra, "], ["))]"))
    start_from === nothing || (start_from isa AbstractString && !isempty(start_from)) ||
        throw(ArgumentError("config [fit]: start_from must name a fit run directory, got $(repr(start_from))"))
    initial = gp_table(config, "initial", GP_INITIAL)
    kind = Symbol(model["kind"])
    kind in CO2CaptureAdsorptionModels.GP_KINDS || throw(ArgumentError("config [model]: kind $(model["kind"]) unknown"))
    model["output"] in CO2CaptureAdsorptionModels.GP_OUTPUTS || throw(ArgumentError("config [model]: output $(model["output"]) unknown"))
    model["optimise_inducing"] === false ||
        throw(ArgumentError("config [model]: optimise_inducing = true is not implemented (plan question 11)"))
    model["samples_per_cycle"] >= 1 || throw(ArgumentError("config [model]: samples_per_cycle must be at least 1"))
    model["fit_runs"] in ("fitting", "training") || throw(ArgumentError("config [model]: fit_runs is fitting or training"))
    model["score_runs"] in ("validation", "test") || throw(ArgumentError("config [model]: score_runs is validation or test"))
    kind == :M1 || !isempty(inputs["physics"]) || throw(ArgumentError("config [inputs]: model $kind needs a physics table"))
    settings = (;
        initial = Dict{String, Float64}(k => Float64(v) for (k, v) in initial), g_abstol = Float64(fit["g_abstol"]),
        iterations = Int(fit["iterations"]), jitter = Float64(fit["jitter"]), rho_threshold = Float64(fit["rho_threshold"]),
        flat_tolerance = Float64(fit["flat_tolerance"]), flat_share = Float64(fit["flat_share"]),
        restarts = Int(fit["restarts"]), start_spread = Float64(fit["start_spread"]),
    )
    return (;
        inputs, model, kind, fit = settings, coverage_levels = Float64.(fit["coverage_levels"]), execution = execution_settings(config),
        start_from,
    )
end

"""
    gp_path(path::AbstractString, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> String

`path` if absolute, otherwise relative to `repository`; with `results_root`, a relative
path whose first component is `results` is taken relative to `results_root` instead (a
checkout without the run outputs, such as a worktree, reading those of another).
"""
function gp_path(path::AbstractString, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    isabspath(path) && return String(path)
    parts = splitpath(path)
    results_root !== nothing && parts[1] == "results" && return joinpath(results_root, parts[2:end]...)
    return joinpath(repository, path)
end

"""
    gp_launch_runs(inputs::AbstractDict, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> NamedTuple

The runs named by the batch file, matched to the run list (`gp_run_info`), and the split
file's stems: `infos`, `fitting`, `validation`, `test` (sets of stems), and the state
`summaries` that replace the recorded ones in every sample loaded for a GP
(`gp_state_summaries`; `nothing` for full state). `inputs` without a `state_source` (the
launch entries alone) keep the recorded state; every config's `[inputs]` names one
(`gp_fit_settings`). Throws if a run's stem is in no split set. Paths are resolved by
`gp_path` with `results_root`.
"""
function gp_launch_runs(inputs::AbstractDict, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    entries = read_run_list(gp_path(inputs["run_list"], repository; results_root))
    batch = TOML.parsefile(gp_path(inputs["batch"], repository; results_root))
    root = gp_path(inputs["runs_root"], repository; results_root)
    infos = [gp_run_info(joinpath(root, basename(m["run_directory"])), entries) for m in batch["members"]]
    split = TOML.parsefile(gp_path(inputs["split"], repository; results_root))
    sets = (; fitting = Set(split["fitting"]), validation = Set(split["validation"]), test = Set(split["test"]))
    for i in infos
        any(s -> i.stem in s, sets) || throw(ArgumentError("run $(i.run_id): stem $(i.stem) is in no set of the split"))
    end
    summaries = haskey(inputs, "state_source") ? gp_state_summaries(inputs, repository; results_root) : nothing
    return (; infos, sets..., summaries)
end

"""
    gp_run_samples(infos::AbstractVector{GPRunInfo}, stems::AbstractSet) -> Vector

The samples (`gp_samples`) of the runs whose stems are in `stems`, runs in the order of
`infos`, with the recorded state.
"""
gp_run_samples(infos::AbstractVector{GPRunInfo}, stems::AbstractSet) =
    reduce(vcat, (gp_samples(i) for i in infos if i.stem in stems); init = GPSample{Float64}[])

"""
    gp_run_samples(infos::AbstractVector{GPRunInfo}, stems::AbstractSet, summaries::Union{Nothing, AbstractDict}) -> Vector

As `gp_run_samples(infos, stems)`, the state summaries then replaced by those of
`summaries` (`replace_state_summaries`), unless it is `nothing` (full state).
"""
function gp_run_samples(infos::AbstractVector{GPRunInfo}, stems::AbstractSet, summaries::Union{Nothing, AbstractDict})
    samples = gp_run_samples(infos, stems)
    return summaries === nothing ? samples : replace_state_summaries(samples, summaries)
end

"""
    gp_physics(samples::AbstractVector{<:GPSample}, table::Union{Nothing, AbstractDict}, kind::Symbol, output::AbstractString) -> Union{Nothing, Vector{Float64}}

The physics prediction of `output` for each sample, `nothing` for M1.
"""
function gp_physics(samples::AbstractVector{<:GPSample}, table::Union{Nothing, AbstractDict}, kind::Symbol, output::AbstractString)
    kind == :M1 && return nothing
    return physics_vector(samples, table, output)
end

"""
    physics_is_batch(physics::AbstractString) -> Bool

Whether an `[inputs] physics` entry names a W19 batch file (a `.toml` file, the
`batch.toml` of an array check of experiments/mpc_predictions.jl runs) rather than one
predictions.csv.
"""
physics_is_batch(physics::AbstractString) = endswith(lowercase(physics), ".toml")

"""
    physics_batch_members(path::AbstractString, runs_root::AbstractString; require_clean::Bool = false) -> Vector{NamedTuple}

The members of the W19 array-check batch file at `path` (experiments/array_check.jl:
`failed`, `problems`, `[[members]]` with `label`, `run_directory`, `dirty`,
`on_origin_main`), each run directory found under `runs_root` by the basename of its
`run_directory`. Returns per member, in batch order, `label`, `name` (the run directory's
name), `directory`, `predictions` (its predictions.csv), `numerics` (the
`[controller.numerics]` table of its config.toml) and `state_source` (of its
config.toml). An `ArgumentError` naming the batch file and, where one is at fault, the
member's label and run directory name, if the batch file is missing, `failed` is not
false, `problems` is not empty, there are no members, a member's run directory is
missing or has no predictions.csv, config.toml or provenance.toml, its provenance has no
`end_time`, or two members' `[controller.numerics]` or `state_source` differ; with
`require_clean`, also if a member's `dirty` is not false or its `on_origin_main` not true
(pilot and kept purposes, PSE GP plan test list 8, PB2).
"""
function physics_batch_members(path::AbstractString, runs_root::AbstractString; require_clean::Bool = false)
    isfile(path) || throw(ArgumentError("W19 batch $path: no such file"))
    record = TOML.parsefile(path)
    get(record, "failed", nothing) === false ||
        throw(ArgumentError("W19 batch $path: failed = $(repr(get(record, "failed", nothing))), not false"))
    problems = get(record, "problems", nothing)
    (problems isa AbstractVector && isempty(problems)) || throw(ArgumentError("W19 batch $path: problems = $(repr(problems)), not empty"))
    tables = get(record, "members", nothing)
    (tables isa AbstractVector && !isempty(tables)) || throw(ArgumentError("W19 batch $path: no [[members]] tables"))
    members = map(enumerate(tables)) do (k, m)
        label = String(get(m, "label", "member $k"))
        get(m, "run_directory", nothing) isa AbstractString || throw(ArgumentError("W19 batch $path: member $label has no run_directory"))
        name = basename(m["run_directory"])
        what = "W19 batch $path: member $label ($name)"
        if require_clean
            get(m, "dirty", nothing) === false || throw(ArgumentError("$what: dirty = $(repr(get(m, "dirty", nothing))), not false"))
            get(m, "on_origin_main", nothing) === true ||
                throw(ArgumentError("$what: on_origin_main = $(repr(get(m, "on_origin_main", nothing))), not true"))
        end
        directory = joinpath(runs_root, name)
        isdir(directory) || throw(ArgumentError("$what: no run directory $directory"))
        for file in ("predictions.csv", "config.toml", "provenance.toml")
            isfile(joinpath(directory, file)) || throw(ArgumentError("$what: no $file in $directory"))
        end
        haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time") ||
            throw(ArgumentError("$what: its run did not finish (no end_time in provenance.toml)"))
        config = TOML.parsefile(joinpath(directory, "config.toml"))
        numerics = get(get(config, "controller", Dict()), "numerics", nothing)
        (; label, name, directory, predictions = joinpath(directory, "predictions.csv"), numerics, state_source = get(config, "state_source", nothing))
    end
    first_member = first(members)
    for m in members[2:end], (field, entry) in ((:numerics, "[controller.numerics]"), (:state_source, "state_source"))
        getfield(m, field) == getfield(first_member, field) || throw(
            ArgumentError(
                "W19 batch $path: the $entry of member $(m.label) ($(m.name)), $(repr(getfield(m, field))), differs from that of member " *
                    "$(first_member.label) ($(first_member.name)), $(repr(getfield(first_member, field)))",
            ),
        )
    end
    return members
end

"""
    read_physics_batch(path::AbstractString, runs_root::AbstractString, state_source::AbstractString; require_clean::Bool = false, reader::Function = read_physics) -> Dict{Tuple{String, Int, Int}, NamedTuple}

The controller-model predictions of the W19 batch file at `path`: the union of the
`read_physics` tables (rows of `state_source`) of its members' predictions.csv, the
members checked and found under `runs_root` by `physics_batch_members` (with
`require_clean`). With `reader = read_state_summaries`, the union of the members' state
summaries instead (PSE GP plan Sec. 11.14). Refuses, naming the key and both members, a
key in two members.
"""
function read_physics_batch(
        path::AbstractString, runs_root::AbstractString, state_source::AbstractString; require_clean::Bool = false,
        reader::Function = read_physics,
    )
    members = physics_batch_members(path, runs_root; require_clean)
    table = reader(first(members).predictions::String, state_source)
    owner = Dict{Tuple{String, Int, Int}, String}(key => "member $(first(members).label) ($(first(members).name))" for key in keys(table))
    for m in members[2:end]
        what = "member $(m.label) ($(m.name))"
        for (key, value) in reader(m.predictions::String, state_source)
            haskey(table, key) && throw(ArgumentError("W19 batch $path: $key is listed by $(owner[key]) and by $what"))
            table[key] = value
            owner[key] = what
        end
    end
    return table
end

"""
    gp_w19_table(inputs::AbstractDict, repository::AbstractString, reader::Function; results_root::Union{Nothing, AbstractString} = nothing) -> Dict{Tuple{String, Int, Int}, NamedTuple}

The table `reader(predictions, inputs["state_source"])` (`read_physics` or
`read_state_summaries`) of the W19 table that `inputs["physics"]` names: one
predictions.csv, or the union over the members of a W19 batch file (`physics_is_batch`,
`read_physics_batch`) whose member run directories are under
`inputs["physics_runs_root"]`, which a batch requires and a predictions.csv refuses.
Paths are resolved by `gp_path` with `results_root`.
"""
function gp_w19_table(inputs::AbstractDict, repository::AbstractString, reader::Function; results_root::Union{Nothing, AbstractString} = nothing)
    physics, runs_root, source = inputs["physics"], get(inputs, "physics_runs_root", nothing), inputs["state_source"]
    path = gp_path(physics, repository; results_root)
    if !physics_is_batch(physics)
        runs_root === nothing || throw(ArgumentError("config [inputs]: physics_runs_root is given, but physics $physics is not a W19 batch file"))
        return reader(path, source)
    end
    (runs_root isa AbstractString && !isempty(runs_root)) ||
        throw(ArgumentError("config [inputs]: physics $physics is a W19 batch file, which needs physics_runs_root (the folder of its run directories)"))
    return read_physics_batch(path, gp_path(runs_root, repository; results_root), source; reader)
end

"""
    gp_physics_table(inputs::AbstractDict, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> Dict{Tuple{String, Int, Int}, NamedTuple}

The physics table that `inputs["physics"]` names, rows of `inputs["state_source"]`: a
predictions.csv (`read_physics`) or a W19 batch file (`physics_is_batch`,
`read_physics_batch`) whose member run directories are under
`inputs["physics_runs_root"]`, which a batch requires and a predictions.csv refuses
(`gp_w19_table`). Paths are resolved by `gp_path` with `results_root`.
"""
gp_physics_table(inputs::AbstractDict, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) =
    gp_w19_table(inputs, repository, read_physics; results_root)

"""
    gp_state_summaries(inputs::AbstractDict, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> Union{Nothing, Dict{Tuple{String, Int, Int}, NamedTuple}}

The state summaries that replace the recorded ones in the samples of a config with
`[inputs]` `inputs` (PSE GP plan Sec. 11.14): `nothing` for `state_source = "full_state"`
(the plant's recorded state); for `"no_correction"`, the `read_state_summaries` table
(mol, K) of the no-correction W19 table that `inputs["physics"]` names (`gp_w19_table`).
Refuses any other state source, and no correction with an empty `physics`: an M1 config
needs no physics table, but under no correction it must still name the W19 table, or its
samples would keep the plant's true state. Paths are resolved by `gp_path` with
`results_root`.
"""
function gp_state_summaries(inputs::AbstractDict, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    source = inputs["state_source"]
    source == "full_state" && return nothing
    source == "no_correction" ||
        throw(ArgumentError("config [inputs]: state_source must be \"full_state\" or \"no_correction\", got $(repr(source))"))
    isempty(inputs["physics"]) && throw(
        ArgumentError(
            "config [inputs]: state_source = \"no_correction\" takes the state summaries from the no-correction W19 table, " *
                "which physics must name (also for M1); physics is empty",
        ),
    )
    return gp_w19_table(inputs, repository, read_state_summaries; results_root)
end

"""
    gp_score(fit::GPFit, samples::AbstractVector{<:GPSample}, physics::Union{Nothing, Vector{Float64}}, output::AbstractString, levels::AbstractVector{<:Real}) -> NamedTuple

Per run of `samples`: NLPD and coverage at each of `levels` (plan Sec. 6) of the fitted
model's predictions of `output`. Returns `rows` (run_id, n, nlpd, coverage...) and
`mean_nlpd`, the mean over runs of the per-run NLPD.
"""
function gp_score(
        fit::GPFit, samples::AbstractVector{<:GPSample}, physics::Union{Nothing, Vector{Float64}}, output::AbstractString,
        levels::AbstractVector{<:Real},
    )
    X = gp_input_matrix(samples, fit.inputs)
    y = gp_output(samples, output)
    p = predict_gp(fit, X, physics)
    rows = Vector{Any}[]
    for run in unique(s.run_id for s in samples)
        idx = findall(s -> s.run_id == run, samples)
        push!(rows, vcat(Any[run, length(idx), nlpd(y[idx], p.mean[idx], p.sd[idx])], [coverage(y[idx], p.mean[idx], p.sd[idx], c) for c in levels]))
    end
    return (; rows, mean_nlpd = sum(r[3] for r in rows) / length(rows))
end

"""
    gp_fit_once(settings::NamedTuple, inputs_used::AbstractVector{<:AbstractString}, m::Integer, fitting::AbstractVector{<:GPSample}, physics_table::Union{Nothing, AbstractDict}, rng::StableRNG; progress::IO = devnull) -> NamedTuple

Thin `fitting` to `samples_per_cycle` per cycle, draw `m` inducing rows from the thinned
samples and the optimiser's restart points (all from `rng`, in that order) and fit the configured model with inputs
`inputs_used` (`gp_draw_fit_samples`, then `gp_fit_drawn`). Returns `fit`, the `thinned` samples and the `inducing` indices. `progress`
receives `fit_gp`'s progress log (plan Sec. 11.15; nothing with the default `devnull`); it
does not change the fit.
"""
function gp_fit_once(
        settings::NamedTuple, inputs_used::AbstractVector{<:AbstractString}, m::Integer, fitting::AbstractVector{<:GPSample},
        physics_table::Union{Nothing, AbstractDict}, rng::StableRNG; progress::IO = devnull,
    )
    return gp_fit_drawn(settings, inputs_used, gp_draw_fit_samples(settings, m, fitting, rng), physics_table, rng; progress)
end

"""
    gp_draw_fit_samples(settings::NamedTuple, m::Integer, fitting::AbstractVector{<:GPSample}, rng::StableRNG) -> NamedTuple

The first two draws of `gp_fit_once` from `rng`: `fitting` thinned to `samples_per_cycle`
per cycle (`thinned`), then `m` inducing rows of the thinned samples (`inducing`, sorted).
"""
function gp_draw_fit_samples(settings::NamedTuple, m::Integer, fitting::AbstractVector{<:GPSample}, rng::StableRNG)
    thinned = thin_samples(fitting, settings.model["samples_per_cycle"], rng)
    m <= length(thinned) || throw(ArgumentError("$m inducing inputs asked, $(length(thinned)) fitting samples"))
    inducing = sort!(CO2CaptureAdsorptionModels.shuffled_indices(length(thinned), rng)[1:m])
    return (; thinned, inducing)
end

"""
    gp_fit_drawn(settings::NamedTuple, inputs_used::AbstractVector{<:AbstractString}, drawn::NamedTuple, physics_table::Union{Nothing, AbstractDict}, rng::StableRNG; start::Union{Nothing, AbstractVector{<:Real}} = nothing, progress::IO = devnull) -> NamedTuple

The fit of `gp_fit_once` on the samples and inducing rows `drawn` by
`gp_draw_fit_samples`, the optimiser's restart points drawn from `rng` (the third draw),
around `start` if given (unconstrained, standardised; `fit_gp`), otherwise around the
configured initial values. Returns `fit`, the `thinned` samples and the `inducing` indices.
"""
function gp_fit_drawn(
        settings::NamedTuple, inputs_used::AbstractVector{<:AbstractString}, drawn::NamedTuple,
        physics_table::Union{Nothing, AbstractDict}, rng::StableRNG; start::Union{Nothing, AbstractVector{<:Real}} = nothing,
        progress::IO = devnull,
    )
    output = settings.model["output"]
    X = gp_input_matrix(drawn.thinned, inputs_used)
    f = gp_physics(drawn.thinned, physics_table, settings.kind, output)
    fit = fit_gp(settings.kind, inputs_used, X, f, gp_output(drawn.thinned, output), drawn.inducing, settings.fit, rng; start, progress)
    return (; fit, drawn.thinned, drawn.inducing)
end

"""
    gp_start_source(settings::NamedTuple, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> Union{Nothing, NamedTuple}

The fit run that the fit config's `[fit] start_from` names (plan Sec. 11.17), `nothing`
without it: its `name` (as the config gives it), `directory` (resolved by `gp_path` with
`results_root`), `config` (its config.toml), `record` (its fit.toml) and `kind`. Refuses
a missing run directory, a run without config.toml, fit.toml, samples.csv or
inducing.csv, and a fit of a model that the configured model cannot start from
(`gp_start_sources`).
"""
function gp_start_source(settings::NamedTuple, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    name = settings.start_from
    name === nothing && return nothing
    what = "config [fit]: start_from $name"
    directory = gp_path(name, repository; results_root)
    isdir(directory) || throw(ArgumentError("$what: no run directory $directory"))
    for file in ("config.toml", "fit.toml", "samples.csv", "inducing.csv")
        isfile(joinpath(directory, file)) || throw(ArgumentError("$what: no $file in $directory"))
    end
    record = TOML.parsefile(joinpath(directory, "fit.toml"))
    kind = Symbol(record["kind"])
    sources = CO2CaptureAdsorptionModels.gp_start_sources(settings.kind)
    kind in sources ||
        throw(ArgumentError("$what is a fit of model $kind; a fit of model $(settings.kind) starts from a fit of model $(join(sources, " or ")) only"))
    return (; name, directory, config = TOML.parsefile(joinpath(directory, "config.toml")), record, kind)
end

"""
    gp_start_checked(source::NamedTuple, settings::NamedTuple, config::AbstractDict, drawn::NamedTuple) -> NamedTuple

The first start of the fit of `config` (checked `settings`, samples and inducing rows
`drawn` by `gp_draw_fit_samples`) from the earlier fit `source` (`gp_start_source`), after
the checks of plan Sec. 11.17, each refused with a message naming the source: the same
inputs in the same order, inducing count, seed, output and jitter; unless the two state
sources differ and when both models use the physics (M2, M3, M4), the same physics table
(`[inputs] physics` and `physics_runs_root`); then, unless the state sources differ, the
same samples (samples.csv equal to the thinned samples' keys, in order); the
same inducing inputs (inducing.csv); then, unless the state sources differ, every input
and output mean and standard deviation of the thinned samples within `GP_START_RTOL`
relative of the recorded ones. Returns `params` (`gp_start_params`), the source's `name`
and `heuristic` (true when the source's `state_source` differs from the config's: a start
from another state source, whose samples and standardisation are not checked).
"""
function gp_start_checked(source::NamedTuple, settings::NamedTuple, config::AbstractDict, drawn::NamedTuple)
    what = "config [fit]: start_from $(source.name)"
    record, inputs = source.record, settings.model["inputs"]
    recorded_inputs = String.(record["inputs"])
    recorded_inputs == inputs ||
        throw(ArgumentError("$what has inputs $(repr(recorded_inputs)), this fit $(repr(String.(inputs))); they must be the same, in the same order"))
    record["inducing"] == settings.model["inducing"] ||
        throw(ArgumentError("$what has $(record["inducing"]) inducing inputs, this fit $(settings.model["inducing"])"))
    seeds = (CO2CaptureAdsorptionModels.config_seed(source.config), CO2CaptureAdsorptionModels.config_seed(config))
    seeds[1] == seeds[2] || throw(ArgumentError("$what has seed $(seeds[1]), this fit $(seeds[2])"))
    output = settings.model["output"]
    record["output"] == output || throw(ArgumentError("$what is a fit of output $(record["output"]), this fit $output"))
    record["jitter"] == settings.fit.jitter || throw(ArgumentError("$what has jitter $(record["jitter"]), this fit $(settings.fit.jitter)"))
    heuristic = source.config["inputs"]["state_source"] != settings.inputs["state_source"]
    # The physics prediction enters M2 and M4 as a kernel input and M3 and M4 through the mean, so a
    # start equals its source only on the same physics table; an M1 source uses none, and across
    # state sources the table differs by design.
    uses_physics = (kind::Symbol) -> CO2CaptureAdsorptionModels.gp_uses_physics_input(kind) || CO2CaptureAdsorptionModels.gp_uses_physics_mean(kind)
    if !heuristic && uses_physics(source.kind) && uses_physics(settings.kind)
        recorded, current = source.config["inputs"], settings.inputs
        table = (i::AbstractDict) -> (i["physics"], get(i, "physics_runs_root", nothing))
        table(recorded) == table(current) || throw(
            ArgumentError(
                "$what used the physics table $(repr(recorded["physics"])) (physics_runs_root $(repr(get(recorded, "physics_runs_root", nothing)))), " *
                    "this fit $(repr(current["physics"])) (physics_runs_root $(repr(get(current, "physics_runs_root", nothing)))); " *
                    "a fit that uses the physics starts from a fit on the same table",
            ),
        )
    end
    recorded_samples = read(joinpath(source.directory, "samples.csv"), String)
    heuristic || recorded_samples == sample_keys_csv(drawn.thinned) || throw(
        ArgumentError(
            "$what was fitted on other samples than this fit (its samples.csv, $(countlines(IOBuffer(recorded_samples)) - 1) samples, " *
                "differs from this fit's thinned samples)",
        ),
    )
    read(joinpath(source.directory, "inducing.csv"), String) == sample_keys_csv(drawn.thinned[drawn.inducing]) ||
        throw(ArgumentError("$what has other inducing inputs than this fit (its inducing.csv differs from this fit's)"))
    if !heuristic
        s = CO2CaptureAdsorptionModels.gp_standardisation(gp_input_matrix(drawn.thinned, inputs), gp_output(drawn.thinned, output))
        for (field, value) in (("x_mean", s.x_mean), ("x_std", s.x_std), ("y_mean", s.y_mean), ("y_std", s.y_std))
            all(isapprox.(value, Float64.(record[field]); rtol = GP_START_RTOL, atol = 0)) || throw(
                ArgumentError("$what has a standardisation differing from this fit's by more than $GP_START_RTOL relative ($field)"),
            )
        end
    end
    params = CO2CaptureAdsorptionModels.gp_start_params(source.kind, settings.kind, Float64.(record["params"]), length(inputs))
    return (; params, source.name, heuristic)
end

"""
    gp_csv(header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> String

CSV text with `header` and one line per row (values written with `string`).
"""
gp_csv(header::AbstractVector{<:AbstractString}, rows::AbstractVector) =
    join(vcat([join(header, ",")], [join(string.(r), ",") for r in rows]), "\n") * "\n"

"""
    gp_fit_record(fit::GPFit, settings::NamedTuple, seconds::Real; start::Union{Nothing, NamedTuple} = nothing) -> Dict{String, Any}

The TOML record of a fit: model, output, inputs, standardisation, the unconstrained and
named parameters (beta_2 in the output's units, as kennedy2001's; also standardised), the
optimiser's outcome, the rho criterion (M3, M4), the jitter and the
fit time in s (`seconds`; experiments/gp_fit.jl times `gp_fit_drawn`, after the thinning
and the inducing draw). With `start` (`gp_start_checked`), also `start_from`, the source fit run
as the config names it, and `start_heuristic` (plan Sec. 11.17); without it neither.
"""
function gp_fit_record(fit::GPFit, settings::NamedTuple, seconds::Real; start::Union{Nothing, NamedTuple} = nothing)
    p, s = fit.parameters, fit.standardisation
    record = Dict{String, Any}(
        "kind" => string(fit.kind), "output" => settings.model["output"], "inputs" => fit.inputs, "jitter" => fit.jitter,
        "params" => fit.params, "noise_variance" => p.sigma2, "rho" => p.rho, "beta_2" => (1 - p.rho) * s.y_mean + s.y_std * p.beta_2,
        "beta_2_standardised" => p.beta_2,
        "x_mean" => s.x_mean, "x_std" => s.x_std, "y_mean" => s.y_mean, "y_std" => s.y_std, "converged" => fit.converged,
        "iterations" => fit.iterations, "gradient_norm" => fit.gradient_norm,
        "start_bounds" => [isfinite(b) ? b : "-Inf" for b in fit.start_bounds], "best_start" => fit.best_start, "fit_seconds" => Float64(seconds),
        "inducing" => length(fit.inducing), "samples" => size(fit.Z, 1),
    )
    if fit.rho_criterion !== nothing
        c = fit.rho_criterion
        record["rho_criterion"] = Dict{String, Any}(
            "rho_in_flat" => c.rho_in_flat, "not_maximum" => c.not_maximum, "se_rho" => isnan(c.se_rho) ? "NaN" : c.se_rho,
            "poorly_determined" => c.poorly_determined, "fixed" => c.fixed,
        )
    end
    if start !== nothing
        record["start_from"] = start.name
        record["start_heuristic"] = start.heuristic
    end
    return record
end

"""
    domain_samples(samples::AbstractVector{<:GPSample}, domain::Tuple{Real, Real}) -> NamedTuple

The samples with domain[1] <= y_feed <= domain[2] (`kept`), the numbers left out
`below` and `above` the domain, and the runs that lost samples at each end
(`runs_below`, `runs_above`, sorted).
"""
function domain_samples(samples::AbstractVector{<:GPSample}, domain::Tuple{Real, Real})
    low = filter(s -> s.y_feed < domain[1], samples)
    high = filter(s -> s.y_feed > domain[2], samples)
    kept = filter(s -> domain[1] <= s.y_feed <= domain[2], samples)
    return (;
        kept, below = length(low), above = length(high),
        runs_below = sort!(unique(s.run_id for s in low)), runs_above = sort!(unique(s.run_id for s in high)),
    )
end

"""
    restore_fit_run(directory::AbstractString, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> NamedTuple

The fit of the gp_fit run `directory`, restored with `restore_gp_fit` from its
`fit.toml`, the samples of `samples.csv` (in their order) and the inducing rows of
`inducing.csv`, the samples' state summaries those of the fit's config (`gp_launch_runs`:
under no correction, its W19 table's). Returns `fit`, the fit's `settings` and `runs`
(from its own config) and its fitting samples `training`. The paths of the fit's config are resolved by `gp_path`
with `results_root`, its physics table (a predictions.csv or a W19 batch) by
`gp_physics_table`.
"""
function restore_fit_run(directory::AbstractString, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    settings = gp_fit_settings(config)
    record = TOML.parsefile(joinpath(directory, "fit.toml"))
    runs = gp_launch_runs(settings.inputs, repository; results_root)
    stems = settings.model["fit_runs"] == "fitting" ? runs.fitting : union(runs.fitting, runs.validation)
    pool = Dict((s.run_id, s.cycle, s.point) => s for s in gp_run_samples(runs.infos, stems, runs.summaries))
    keys_of = function (name::AbstractString)
        lines = split(chomp(read(joinpath(directory, name), String)), '\n')
        lines[1] == "run_id,cycle,point" || throw(ArgumentError("$name: unexpected header $(lines[1])"))
        return map(lines[2:end]) do line
            f = split(line, ',')
            (String(f[1]), parse(Int, f[2]), parse(Int, f[3]))
        end
    end
    sample_keys = keys_of("samples.csv")
    missing_key = findfirst(k -> !haskey(pool, k), sample_keys)
    missing_key === nothing || throw(ArgumentError("$directory: sample $(sample_keys[missing_key]) is not among the fit's runs"))
    training = [pool[k] for k in sample_keys]
    position = Dict(k => i for (i, k) in enumerate(sample_keys))
    inducing = [position[k] for k in keys_of("inducing.csv")]
    kind = Symbol(record["kind"])
    inputs = String.(record["inputs"])
    output = record["output"]
    table = kind == :M1 ? nothing : gp_physics_table(settings.inputs, repository; results_root)
    s = GPStandardisation(Float64.(record["x_mean"]), Float64.(record["x_std"]), Float64(record["y_mean"]), Float64(record["y_std"]))
    criterion = nothing
    if haskey(record, "rho_criterion")
        c = record["rho_criterion"]
        se = c["se_rho"] == "NaN" ? NaN : Float64(c["se_rho"])
        criterion = (; rho_in_flat = Float64(c["rho_in_flat"]), not_maximum = c["not_maximum"], se_rho = se, poorly_determined = c["poorly_determined"], fixed = c["fixed"])
    end
    bounds = [b == "-Inf" ? -Inf : Float64(b) for b in record["start_bounds"]]
    fit = restore_gp_fit(
        kind, inputs, s, Float64.(record["params"]), Float64(record["jitter"]), gp_input_matrix(training, inputs),
        gp_physics(training, table, kind, output), gp_output(training, output), inducing;
        converged = record["converged"], iterations = record["iterations"], gradient_norm = Float64(record["gradient_norm"]),
        start_bounds = bounds, best_start = record["best_start"], rho_criterion = criterion,
    )
    return (; fit, settings, runs, training, table)
end

"""
    test_samples(runs::NamedTuple) -> Vector

Every admissible, non-warm-up point (`gp_samples`) of the split's test runs, not thinned,
its state summaries replaced by `runs.summaries` (`gp_launch_runs`).
"""
test_samples(runs::NamedTuple) = gp_run_samples(runs.infos, runs.test, runs.summaries)
