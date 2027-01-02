# Choice of the kept M3 and M4 fits and the part-2 design of the kept single-decision array
# (docs/plans/pse-gaussian-processes.md, test list 20, Sec. 11.20; question 16 (d); Sec.
# 11.13 and its amendment of 2026-12-31). Reads a choice file
# (tools/gp_kept_fit_choice_<name>.toml) naming, per model (M3, M4) and output (Pu, Re,
# beta), the from-scratch candidate fit and the nested candidate (M3 started from M1, M4
# from M2; Sec. 11.17), each by its fit config and, where known, its run. A candidate
# without a run is found in the results root (RESULTS_ROOT, else results/): the one gp_fit
# run whose config.toml, parsed, equals the named config. Of each pair the fit with the
# higher recorded bound (its best start's, fit.toml `start_bounds[best_start]`) is chosen;
# on an exact tie, the from-scratch fit. Writes, after every check:
# - the part-2 design (the choice file's `design`): part 1's entries with its own `set` and
#   only the chosen M3 and M4 fits, for tools/gp_single_decisions_configs.jl;
# - the record of the choice (`record`): each candidate's run, bound and best start, and
#   which was chosen and why;
# - one evaluation config of experiments/gp_evaluate.jl per candidate model's chosen Pu fit
#   (question 16 (b)), `<evaluations>/evaluate_<model>_Pu.toml`, for M3, M4 and the part-1
#   models of `evaluate_part_1`, in the form of `evaluation_template`: its [evaluation] and
#   [execution], with seed, physics, physics_runs_root and state_source from the fit run's
#   own config.toml.
# A file that already exists with the same bytes is left as it is; with other bytes the run
# is refused. With `--fixed-only`, only the part-1 models' evaluation configs are written
# and no candidate is read.
#
#     julia --project tools/gp_kept_fit_choice.jl tools/gp_kept_fit_choice_full_state.toml [--fixed-only]
using CO2CaptureAdsorptionModels: package_root, results_root
using TOML: TOML

# experiments/gp_evaluate.jl, whose config check the tool applies to each evaluation config.
# Base.include: the tests include this file into a bare Module(), which has no `include`.
const EVALUATE = Module(:KeptChoiceEvaluate)
Base.include(EVALUATE, joinpath(@__DIR__, "..", "experiments", "gp_evaluate.jl"))

const CHOICE_ENTRIES = ("set", "state_source", "part_1", "design", "record", "evaluation_template", "evaluations", "evaluate_part_1", "candidates")
const OUTPUTS = ("Pu", "Re", "beta")
const CANDIDATES = ("from_scratch", "nested")
# The nested start of each model (plan Sec. 11.17): M3 from M1, M4 from M2.
const NESTED_SOURCE = Dict("M3" => "M1", "M4" => "M2")
const MODELS = ("M3", "M4")
const TIE_REASON = "exact tie of recorded bounds: the from-scratch fit (tie rule)"
const TOOL = "tools/gp_kept_fit_choice.jl"
# The order of part 1's entries in the design file; any other entry follows, sorted.
const DESIGN_ORDER = (
    "seed", "set", "purpose", "state_source", "states", "ranges", "slice_size", "closed_loop", "physics", "alphas", "workers", "provisional",
)

"""
    toml_value(x::Any) -> String

`x` written as a TOML value: strings quoted, numbers in full precision (`repr`), vectors of
those in brackets; an `ArgumentError` naming `x` for any other value.
"""
toml_value(x::AbstractString) = repr(String(x))
toml_value(x::Bool) = string(x)
toml_value(x::Integer) = string(x)
toml_value(x::AbstractFloat) = repr(Float64(x))
toml_value(x::AbstractVector) = "[" * join(toml_value.(x), ", ") * "]"
toml_value(x::Any) = throw(ArgumentError("the value $(repr(x)) ($(typeof(x))) is not a string, Boolean, number or list of them"))

"""
    repository_path(entry::AbstractString, repository::AbstractString) -> String

`entry` as given if absolute, else relative to `repository`.
"""
repository_path(entry::AbstractString, repository::AbstractString) = isabspath(entry) ? entry : joinpath(repository, entry)

"""
    run_path(entry::AbstractString, root::AbstractString, what::AbstractString) -> String

The directory of the run `entry`: absolute as given, or `results/<name>` under the results
root `root`; an `ArgumentError` naming `what` for any other relative path.
"""
function run_path(entry::AbstractString, root::AbstractString, what::AbstractString)
    isabspath(entry) && return entry
    parts = splitpath(entry)
    (length(parts) == 2 && parts[1] == "results") ||
        throw(ArgumentError("$what: the run $(repr(entry)) must be results/<run> or an absolute path"))
    return joinpath(root, parts[2])
end

"""
    choice_settings(choice::AbstractDict) -> NamedTuple

The checked choice file: exactly the entries of `CHOICE_ENTRIES`; `set` a plain name;
`evaluate_part_1` a list of models of part 1 (M1, M2); `candidates` exactly M3 and M4, each
with Pu, Re and beta, each with `from_scratch` and `nested`, each a table with `config` (a
path) and at most one of `run` (a run path) and `missing` (the reason the fit is not
there). `ArgumentError` naming the entry otherwise.
"""
function choice_settings(choice::AbstractDict)
    unknown = sort!([String(k) for k in keys(choice) if !(k in CHOICE_ENTRIES)])
    isempty(unknown) || throw(ArgumentError("the choice file has unknown entries $unknown"))
    absent = [e for e in CHOICE_ENTRIES if !haskey(choice, e)]
    isempty(absent) || throw(ArgumentError("the choice file lacks the entries $(join(absent, ", "))"))
    for e in ("set", "state_source", "part_1", "design", "record", "evaluation_template", "evaluations")
        (choice[e] isa AbstractString && !isempty(choice[e])) || throw(ArgumentError("the choice file's $e must be a non-empty string, got $(repr(choice[e]))"))
    end
    occursin(r"^[A-Za-z0-9_]+$", choice["set"]) || throw(ArgumentError("set must be a plain name, got $(repr(choice["set"]))"))
    part = choice["evaluate_part_1"]
    (part isa AbstractVector && all(m -> m in ("M1", "M2"), part) && allunique(part)) ||
        throw(ArgumentError("evaluate_part_1 must list distinct models of part 1 (M1, M2), got $(repr(part))"))
    candidates = choice["candidates"]
    (candidates isa AbstractDict && sort!(collect(keys(candidates))) == collect(MODELS)) ||
        throw(ArgumentError("candidates must have exactly the tables $(join(MODELS, ", ")), got $(repr(candidates))"))
    for m in MODELS
        (candidates[m] isa AbstractDict && sort(collect(keys(candidates[m]))) == sort(collect(OUTPUTS))) ||
            throw(ArgumentError("candidates.$m must have exactly the tables $(join(OUTPUTS, ", "))"))
        for o in OUTPUTS, c in CANDIDATES
            table = get(candidates[m][o], c, nothing)
            what = "candidates.$m.$o.$c"
            table isa AbstractDict || throw(ArgumentError("$what must be a table, got $(repr(table))"))
            extra = sort!([String(k) for k in keys(table) if !(k in ("config", "run", "missing"))])
            isempty(extra) || throw(ArgumentError("$what has unknown entries $extra; the entries are config, run, missing"))
            (get(table, "config", nothing) isa AbstractString && !isempty(table["config"])) ||
                throw(ArgumentError("$what: config must name a fit config"))
            (haskey(table, "run") && haskey(table, "missing")) && throw(ArgumentError("$what: run and missing exclude each other"))
            for e in ("run", "missing")
                haskey(table, e) && !(table[e] isa AbstractString && !isempty(table[e])) &&
                    throw(ArgumentError("$what: $e must be a non-empty string, got $(repr(table[e]))"))
            end
        end
    end
    return (;
        set = String(choice["set"]), state_source = String(choice["state_source"]), part_1 = String(choice["part_1"]),
        design = String(choice["design"]), record = String(choice["record"]), template = String(choice["evaluation_template"]),
        evaluations = String(choice["evaluations"]), evaluate_part_1 = String.(part), candidates,
    )
end

"""
    matching_runs(config::AbstractDict, root::AbstractString) -> Vector{String}

The names of the gp_fit runs directly under `root` whose config.toml, parsed, equals
`config`, sorted.
"""
function matching_runs(config::AbstractDict, root::AbstractString)
    isdir(root) || return String[]
    names = String[]
    for name in readdir(root)
        startswith(name, "gp_fit_") || continue
        path = joinpath(root, name, "config.toml")
        isfile(path) && TOML.parsefile(path) == config && push!(names, name)
    end
    return sort!(names)
end

"""
    recorded_bound(record::AbstractDict, what::AbstractString) -> Float64

The recorded bound of a fit: fit.toml's `start_bounds[best_start]` (a number, or "-Inf" for
a failed start); an `ArgumentError` naming `what` when it is not finite.
"""
function recorded_bound(record::AbstractDict, what::AbstractString)
    value = record["start_bounds"][record["best_start"]]
    bound = value isa Real ? Float64(value) : -Inf
    isfinite(bound) || throw(ArgumentError("$what: the bound of its best start ($(record["best_start"])) is not finite ($(repr(value)))"))
    return bound
end

"""
    candidate_fit(table::AbstractDict, model::AbstractString, output::AbstractString, which::AbstractString, settings::NamedTuple, root::AbstractString, repository::AbstractString) -> Union{Nothing, NamedTuple}

The candidate `which` (from_scratch or nested) of `model` and `output`, `nothing` if marked
missing: its run (pinned, else the one `matching_runs` of its config), checked to have
fit.toml, the config's model kind and output, the choice's state source, no `[fit]
start_from` from scratch, and when nested a start_from naming a fit run of the model's
nested source (`NESTED_SOURCE`). Returns `run` (`results/<name>`), `directory`, `config`
(its config.toml), `config_entry` (as the choice file names it), `record` (fit.toml),
`bound` (`recorded_bound`) and `start_from`. `ArgumentError` naming the candidate
otherwise.
"""
function candidate_fit(
        table::AbstractDict, model::AbstractString, output::AbstractString, which::AbstractString, settings::NamedTuple,
        root::AbstractString, repository::AbstractString,
    )
    haskey(table, "missing") && return nothing
    what = "$model $output, the $which candidate"
    config_file = repository_path(table["config"], repository)
    isfile(config_file) || throw(ArgumentError("$what: no fit config $config_file"))
    named = TOML.parsefile(config_file)
    directory = if haskey(table, "run")
        path = run_path(table["run"], root, what)
        isdir(path) || throw(ArgumentError("$what: no run directory $path"))
        isfile(joinpath(path, "config.toml")) && TOML.parsefile(joinpath(path, "config.toml")) == named ||
            throw(ArgumentError("$what: the run $(table["run"]): its config.toml differs from $(table["config"]) (or it has none)"))
        path
    else
        found = matching_runs(named, root)
        isempty(found) && throw(ArgumentError("$what: no gp_fit run under $root has a config.toml equal to $(table["config"])"))
        length(found) == 1 || throw(
            ArgumentError("$what: $(length(found)) gp_fit runs under $root have a config.toml equal to $(table["config"]): $(join(found, ", ")); name one as run"),
        )
        joinpath(root, only(found))
    end
    # The design and evaluation configs name the run as results/<name>, read from the results root.
    dirname(normpath(abspath(directory))) == normpath(abspath(root)) ||
        throw(ArgumentError("$what: the run $directory does not lie directly under the results root $root"))
    run = "results/" * basename(normpath(directory))
    what = "$what ($run)"
    isfile(joinpath(directory, "fit.toml")) || throw(ArgumentError("$what: no fit.toml in $directory"))
    record = TOML.parsefile(joinpath(directory, "fit.toml"))
    kind, fit_output = named["model"]["kind"], named["model"]["output"]
    kind == model || throw(ArgumentError("$what is a fit of model $kind, not $model"))
    fit_output == output || throw(ArgumentError("$what is a fit of output $fit_output, not $output"))
    state_source = named["inputs"]["state_source"]
    state_source == settings.state_source ||
        throw(ArgumentError("$what has state_source $(repr(state_source)); the choice is for $(repr(settings.state_source))"))
    start_from = get(named["fit"], "start_from", nothing)
    if which == "from_scratch"
        start_from === nothing || throw(ArgumentError("$what has [fit] start_from = $(repr(start_from)); a from-scratch fit has none"))
    else
        start_from === nothing && throw(ArgumentError("$what has no [fit] start_from; a nested fit starts from a fit of model $(NESTED_SOURCE[model])"))
        source = run_path(start_from, root, what)
        isfile(joinpath(source, "fit.toml")) || throw(ArgumentError("$what: its start_from $start_from has no fit.toml under $root"))
        source_kind = TOML.parsefile(joinpath(source, "fit.toml"))["kind"]
        source_kind == NESTED_SOURCE[model] || throw(
            ArgumentError("$what: its start_from $start_from is a fit of model $source_kind; a nested $model fit starts from a fit of model $(NESTED_SOURCE[model])"),
        )
    end
    return (; run, directory, config = named, config_entry = String(table["config"]), record, bound = recorded_bound(record, what), start_from)
end

"""
    check_pair(a::NamedTuple, b::NamedTuple, model::AbstractString, output::AbstractString) -> Nothing

Refuse the from-scratch candidate `a` and the nested candidate `b` unless their configs
name the same inputs, state source, inducing count and seed, and otherwise the same
[inputs], [model] and [fit] except `start_from` (their bounds are comparable only on the
same samples and inducing inputs); [execution] and [initial] (unused by a nested start) may
differ.
"""
function check_pair(a::NamedTuple, b::NamedTuple, model::AbstractString, output::AbstractString)
    what = "$model $output: the from-scratch candidate $(a.run) and the nested candidate $(b.run)"
    for (name, get_value) in (
            ("inputs", c -> c["model"]["inputs"]), ("state_source", c -> c["inputs"]["state_source"]),
            ("inducing", c -> c["model"]["inducing"]), ("seed", c -> c["seed"]),
        )
        va, vb = get_value(a.config), get_value(b.config)
        va == vb || throw(ArgumentError("$what differ in $name: $(repr(va)) and $(repr(vb))"))
    end
    without_start = (c::AbstractDict) -> filter(p -> first(p) != "start_from", c["fit"])
    a.config["inputs"] == b.config["inputs"] || throw(ArgumentError("$what differ in [inputs]: $(a.config["inputs"]) and $(b.config["inputs"])"))
    a.config["model"] == b.config["model"] || throw(ArgumentError("$what differ in [model]: $(a.config["model"]) and $(b.config["model"])"))
    without_start(a.config) == without_start(b.config) ||
        throw(ArgumentError("$what differ in [fit] other than start_from: $(without_start(a.config)) and $(without_start(b.config))"))
    return nothing
end

"""
    choose(a::Union{Nothing, NamedTuple}, b::Union{Nothing, NamedTuple}, missing_reason::Function) -> Tuple{String, String}

The chosen candidate of the from-scratch `a` and the nested `b` (`nothing` when missing;
not both) and the reason: the higher recorded bound; the from-scratch fit on an exact tie
(the tie rule, plan Sec. 11.20); the other when one is missing (`missing_reason(which)`).
"""
function choose(a::Union{Nothing, NamedTuple}, b::Union{Nothing, NamedTuple}, missing_reason::Function)
    a === nothing && return ("nested", "the from-scratch candidate is missing: $(missing_reason("from_scratch"))")
    b === nothing && return ("from_scratch", "the nested candidate is missing: $(missing_reason("nested"))")
    a.bound == b.bound && return ("from_scratch", TIE_REASON)
    return (a.bound > b.bound ? "from_scratch" : "nested", "higher recorded bound")
end

"""
    source_name(path::AbstractString, repository::AbstractString) -> String

`path` relative to `repository` when inside it, else absolute.
"""
function source_name(path::AbstractString, repository::AbstractString)
    relative = relpath(abspath(path), abspath(repository))
    return (relative == ".." || startswith(relative, ".." * Base.Filesystem.path_separator)) ? abspath(path) : relative
end

"""
    design_text(part_1::AbstractDict, settings::NamedTuple, fits::AbstractDict, source::AbstractString) -> String

The part-2 design: a generated-file note naming the choice file `source`, then every entry
of the part-1 design `part_1` except `set` (the choice's) and `fits` (`fits`: model =>
output => run path, M3 and M4), top-level values in `DESIGN_ORDER` then sorted, then the
fits and part 1's other tables.
"""
function design_text(part_1::AbstractDict, settings::NamedTuple, fits::AbstractDict, source::AbstractString)
    io = IOBuffer()
    println(io, "# Generated by $TOOL from $source; do not edit.")
    println(io, "# Part 2 of the kept single-decision array (docs/plans/pse-gaussian-processes.md, Sec. 11.13 and its")
    println(io, "# amendment of 2026-12-31; test list 20, Sec. 11.20): part 1's design ($(settings.part_1)) with the chosen M3 and")
    println(io, "# M4 fits (record: $(settings.record)). Member configs and manifest:")
    println(io, "#")
    println(io, "#     julia --project tools/gp_single_decisions_configs.jl $(settings.design) experiments/configs/gp/decisions/$(settings.set)")
    design = Dict{String, Any}(k => v for (k, v) in part_1 if k != "fits")
    design["set"] = settings.set
    scalars = [k for k in keys(design) if !(design[k] isa AbstractDict)]
    ordered = [[k for k in DESIGN_ORDER if k in scalars]; sort!([k for k in scalars if !(k in DESIGN_ORDER)])]
    for k in ordered
        println(io, k, " = ", toml_value(design[k]))
    end
    for m in MODELS
        println(io)
        println(io, "[fits.$m]")
        for o in OUTPUTS
            println(io, o, " = ", toml_value(fits[m][o]))
        end
    end
    for k in sort!([k for k in keys(design) if design[k] isa AbstractDict])
        println(io)
        println(io, "[$k]")
        for name in sort!(collect(keys(design[k])))
            println(io, name, " = ", toml_value(design[k][name]))
        end
    end
    return String(take!(io))
end

"""
    candidate_record(fit::Union{Nothing, NamedTuple}, table::AbstractDict) -> Dict{String, Any}

The record of one candidate: config, run, bound, best start (and start_from when nested);
for a missing candidate its config and reason.
"""
function candidate_record(fit::Union{Nothing, NamedTuple}, table::AbstractDict)
    fit === nothing && return Dict{String, Any}("config" => table["config"], "missing" => table["missing"])
    entry = Dict{String, Any}("config" => fit.config_entry, "run" => fit.run, "bound" => fit.bound, "best_start" => fit.record["best_start"])
    fit.start_from === nothing || (entry["start_from"] = fit.start_from)
    return entry
end

"""
    record_text(record::AbstractDict, source::AbstractString) -> String

The record of the choice as TOML with sorted keys, after a note naming the choice file
`source` and the rule.
"""
function record_text(record::AbstractDict, source::AbstractString)
    header = "# Generated by $TOOL from $source; do not edit.\n" *
        "# The choice of the kept M3 and M4 fits (docs/plans/pse-gaussian-processes.md, test list 20, Sec. 11.20;\n" *
        "# question 16 (d)): per model and output, each candidate's run and recorded bound (fit.toml\n" *
        "# start_bounds[best_start]), the chosen candidate and why. Rule: the higher recorded bound; on an exact\n" *
        "# tie, the from-scratch fit.\n"
    return header * sprint(io -> TOML.print(io, record; sorted = true))
end

"""
    evaluation_text(template::AbstractDict, model::AbstractString, run::AbstractString, fit_config::AbstractDict, source::AbstractString) -> String

The evaluation config of the Pu fit `run` of `model`: a generated-file note naming
`source`, the seed of the fit's config `fit_config`, the template's [execution], [inputs]
fit_run and the fit config's physics, physics_runs_root (when it has one) and state_source,
and the template's [evaluation] with its groups.
"""
function evaluation_text(template::AbstractDict, model::AbstractString, run::AbstractString, fit_config::AbstractDict, source::AbstractString)
    io = IOBuffer()
    println(io, "# Generated by $TOOL from $source; do not edit.")
    println(io, "# Evaluation of the kept full-state $model fit of output Pu on the test runs (docs/plans/pse-gaussian-processes.md,")
    println(io, "# Sec. 6; question 16 (b)): the fit run $run.")
    println(io, "# [execution] and [evaluation] as the template's; seed, physics, physics_runs_root and state_source from")
    println(io, "# the fit run's config.toml (the physics table as reference curve).")
    println(io, "seed = ", toml_value(fit_config["seed"]))
    println(io)
    println(io, "[execution]")
    for name in sort!(collect(keys(template["execution"])))
        println(io, name, " = ", toml_value(template["execution"][name]))
    end
    println(io)
    println(io, "[inputs]")
    println(io, "fit_run = ", toml_value(run))
    inputs = fit_config["inputs"]
    println(io, "physics = ", toml_value(inputs["physics"]))
    haskey(inputs, "physics_runs_root") && println(io, "physics_runs_root = ", toml_value(inputs["physics_runs_root"]))
    println(io, "state_source = ", toml_value(inputs["state_source"]))
    println(io)
    println(io, "[evaluation]")
    evaluation = template["evaluation"]
    for name in sort!([k for k in keys(evaluation) if !(evaluation[k] isa AbstractDict)])
        println(io, name, " = ", toml_value(evaluation[name]))
    end
    for k in sort!([k for k in keys(evaluation) if evaluation[k] isa AbstractDict])
        println(io)
        println(io, "[evaluation.$k]")
        for name in sort!(collect(keys(evaluation[k])))
            println(io, name, " = ", toml_value(evaluation[k][name]))
        end
    end
    return String(take!(io))
end

"""
    fixed_run(part_1::AbstractDict, model::AbstractString, root::AbstractString) -> NamedTuple

The Pu fit of part-1 model `model` (the part-1 design's `[fits.<model>] Pu`): its `run`
path and its `config` (config.toml). `ArgumentError` for a missing run, config.toml or
fit.toml.
"""
function fixed_run(part_1::AbstractDict, model::AbstractString, root::AbstractString)
    what = "part 1's $model Pu fit"
    haskey(part_1["fits"], model) || throw(ArgumentError("$what: the part-1 design has no [fits.$model]"))
    run = part_1["fits"][model]["Pu"]
    directory = run_path(run, root, what)
    for file in ("config.toml", "fit.toml")
        isfile(joinpath(directory, file)) || throw(ArgumentError("$what $run: no $file in $directory"))
    end
    return (; run = String(run), config = TOML.parsefile(joinpath(directory, "config.toml")))
end

"""
    main(choice_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root(), output::AbstractString = repository, fixed_only::Bool = false) -> Vector{String}

Check the choice file at `choice_path` (`choice_settings`), find and check every candidate
(`candidate_fit`, `check_pair`) in the results root `root`, choose (`choose`), and write
the part-2 design, the record and the evaluation configs (M3, M4 and `evaluate_part_1`)
at their paths (relative to `output`; inputs relative to `repository`). With `fixed_only`,
only the evaluation configs of `evaluate_part_1`, reading no candidate. Every check runs
and every text is built before anything is written; an existing file with the same bytes
is kept, one with other bytes refuses the run (`ArgumentError`). Returns the paths of the
files (written or kept).
"""
function main(
        choice_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root(),
        output::AbstractString = repository, fixed_only::Bool = false,
    )
    settings = choice_settings(TOML.parsefile(choice_path))
    source = source_name(choice_path, repository)
    part_1 = TOML.parsefile(repository_path(settings.part_1, repository))
    template = TOML.parsefile(repository_path(settings.template, repository))
    texts = Pair{String, String}[]
    evaluation_path = (m::AbstractString) -> joinpath(output, settings.evaluations, "evaluate_$(m)_Pu.toml")
    evaluations = Pair{String, String}[]
    for m in settings.evaluate_part_1
        fit = fixed_run(part_1, m, root)
        push!(evaluations, evaluation_path(m) => evaluation_text(template, m, fit.run, fit.config, source))
    end
    if !fixed_only
        fits = Dict{String, Dict{String, String}}()
        record = Dict{String, Any}()
        for m in MODELS
            fits[m] = Dict{String, String}()
            record[m] = Dict{String, Any}()
            for o in OUTPUTS
                tables = settings.candidates[m][o]
                a = candidate_fit(tables["from_scratch"], m, o, "from_scratch", settings, root, repository)
                b = candidate_fit(tables["nested"], m, o, "nested", settings, root, repository)
                (a === nothing && b === nothing) && throw(ArgumentError("$m $o: both candidates are missing"))
                (a === nothing || b === nothing) || check_pair(a, b, m, o)
                which, reason = choose(a, b, w::AbstractString -> tables[w]["missing"])
                chosen = which == "from_scratch" ? a : b
                fits[m][o] = chosen.run
                record[m][o] = Dict{String, Any}(
                    "chosen" => which, "reason" => reason, "from_scratch" => candidate_record(a, tables["from_scratch"]),
                    "nested" => candidate_record(b, tables["nested"]),
                )
                o == "Pu" && push!(evaluations, evaluation_path(m) => evaluation_text(template, m, chosen.run, chosen.config, source))
            end
        end
        push!(texts, joinpath(output, settings.design) => design_text(part_1, settings, fits, source))
        push!(texts, joinpath(output, settings.record) => record_text(record, source))
    end
    append!(texts, evaluations)
    for (path, text) in evaluations
        try
            EVALUATE.evaluate_settings(TOML.parse(text))
        catch caught
            caught isa ArgumentError || rethrow()
            throw(ArgumentError("the evaluation config $path: $(caught.msg)"))
        end
    end
    for (path, text) in texts
        isfile(path) && read(path, String) != text &&
            throw(ArgumentError("$path exists and differs from what the choice gives; remove it first, so that no stale file is kept"))
    end
    for (path, text) in texts
        isfile(path) && continue
        mkpath(dirname(path))
        write(path, text)
    end
    return first.(texts)
end

if abspath(PROGRAM_FILE) == @__FILE__
    (length(ARGS) == 1 || (length(ARGS) == 2 && ARGS[2] == "--fixed-only")) ||
        error("usage: julia --project tools/gp_kept_fit_choice.jl <choice.toml> [--fixed-only]")
    foreach(println, main(ARGS[1]; fixed_only = length(ARGS) == 2))
end
