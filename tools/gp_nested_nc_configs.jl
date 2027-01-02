# The no-correction M4 fit configs with a nested start (docs/plans/pse-gaussian-processes.md,
# Sec. 11.17, amended 2027-01-02): experiments/configs/gp/fit_M4_no_correction_nested_<output>.toml,
# each fit_M4_no_correction_<output>.toml with [fit] start_from naming the no-correction M2 fit
# run of the same output. That run is found in the results root (RESULTS_ROOT, else results/):
# the one gp_fit run whose config.toml, parsed, equals fit_M2_no_correction_<output>.toml, and
# which has finished as an M2 fit of that output with no start of its own. An output whose M2 fit
# is not back (no matching run, or only an unfinished one) is left out and named. A file that
# already exists with the same bytes is left as it is; with other bytes the run is refused.
# With `--check`, nothing is written: each committed nested config must be byte for byte what
# the tool would write now from the results root, so its start_from names the one finished,
# clean, from-scratch M2 fit of its output; run it before an array that runs them is submitted.
# It reads the results root it is given (locally, results/), not the cluster's: the cluster's
# copy of the source run is the one the job reads, so it must be the same run.
#
#     julia --project tools/gp_nested_nc_configs.jl [--check]
using CO2CaptureAdsorptionModels: package_root, results_root
using TOML: TOML

const OUTPUTS = ("Pu", "Re", "beta")
const GP_CONFIGS = joinpath("experiments", "configs", "gp")
# The line of the from-scratch config after which start_from goes: the end of its [fit] table.
const ANCHOR = "start_spread = 2.0        # uniform offsets of the other starts, unconstrained scale (D029)\n"

"""
    source_config(output::AbstractString, repository::AbstractString) -> Dict{String, Any}

The parsed fit_M2_no_correction_<output>.toml of the repository at `repository`.
"""
source_config(output::AbstractString, repository::AbstractString) =
    TOML.parsefile(joinpath(repository, GP_CONFIGS, "fit_M2_no_correction_$(output).toml"))

"""
    finished(directory::AbstractString) -> Bool

Whether the run at `directory` has finished and is complete as a start: provenance.toml with an
`end_time`, and fit.toml, samples.csv and inducing.csv (the files a nested start reads).
"""
function finished(directory::AbstractString)
    provenance = joinpath(directory, "provenance.toml")
    isfile(provenance) && haskey(TOML.parsefile(provenance), "end_time") || return false
    return all(f -> isfile(joinpath(directory, f)), ("fit.toml", "samples.csv", "inducing.csv"))
end

"""
    check_source(directory::AbstractString, output::AbstractString, repository::AbstractString) -> Nothing

An `ArgumentError` naming the run unless the run at `directory` is the no-correction M2 fit of
`output`: its config.toml, parsed, equals fit_M2_no_correction_<output>.toml; it has finished
(`finished`); its provenance records `dirty = false` and `on_origin_main = true` (kept runs
only from tidy commits on origin/main); and its fit.toml records kind M2, output `output` and
no start_from.
"""
function check_source(directory::AbstractString, output::AbstractString, repository::AbstractString)
    what = "the $output source $(basename(normpath(directory)))"
    isdir(directory) || throw(ArgumentError("$what: no run directory $directory"))
    config = joinpath(directory, "config.toml")
    (isfile(config) && TOML.parsefile(config) == source_config(output, repository)) ||
        throw(ArgumentError("$what: its config.toml differs from fit_M2_no_correction_$(output).toml (or it has none)"))
    finished(directory) ||
        throw(ArgumentError("$what: the run has not finished (no provenance end_time, or no fit.toml, samples.csv or inducing.csv)"))
    provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
    (get(provenance, "dirty", nothing) === false && get(provenance, "on_origin_main", nothing) === true) ||
        throw(ArgumentError("$what: its provenance does not record dirty = false and on_origin_main = true"))
    record = TOML.parsefile(joinpath(directory, "fit.toml"))
    get(record, "kind", nothing) == "M2" || throw(ArgumentError("$what: fit.toml records kind $(repr(get(record, "kind", nothing))), not M2"))
    get(record, "output", nothing) == output ||
        throw(ArgumentError("$what: fit.toml records output $(repr(get(record, "output", nothing))), not $output"))
    haskey(record, "start_from") && throw(ArgumentError("$what: fit.toml records a start_from ($(record["start_from"])); the source must be fitted from scratch"))
    return nothing
end

"""
    find_source(output::AbstractString, root::AbstractString, repository::AbstractString) -> Union{Nothing, String}

The name of the no-correction M2 fit run of `output` directly under `root`: the one gp_fit run
whose config.toml, parsed, equals fit_M2_no_correction_<output>.toml, checked by `check_source`.
`nothing` if no run matches or the only matches have not finished; an `ArgumentError` if two or
more finished runs match.
"""
function find_source(output::AbstractString, root::AbstractString, repository::AbstractString)
    isdir(root) || return nothing
    want = source_config(output, repository)
    names = String[]
    for name in sort(readdir(root))
        startswith(name, "gp_fit_") || continue
        config = joinpath(root, name, "config.toml")
        isfile(config) && TOML.parsefile(config) == want && finished(joinpath(root, name)) && push!(names, name)
    end
    isempty(names) && return nothing
    length(names) == 1 ||
        throw(ArgumentError("$(length(names)) finished gp_fit runs under $root have a config.toml equal to fit_M2_no_correction_$(output).toml: $(join(names, ", "))"))
    check_source(joinpath(root, only(names)), output, repository)
    return only(names)
end

"""
    nested_text(output::AbstractString, source::AbstractString, repository::AbstractString) -> String

The text of fit_M4_no_correction_nested_<output>.toml: a header, then
fit_M4_no_correction_<output>.toml without its own leading comment block and with
`start_from = "results/<source>"` after the last line of its [fit] table (`ANCHOR`).
"""
function nested_text(output::AbstractString, source::AbstractString, repository::AbstractString)
    text = read(joinpath(repository, GP_CONFIGS, "fit_M4_no_correction_$(output).toml"), String)
    count(ANCHOR, text) == 1 || throw(ArgumentError("fit_M4_no_correction_$(output).toml: the line after which start_from goes is not there exactly once"))
    run = "results/$source"
    head = """
    # M4 fit of output $output under no correction started from the no-correction M2 fit
    # (docs/plans/pse-gaussian-processes.md, Sec. 11.17, amended 2027-01-02): fit_M4_no_correction_$(output).toml
    # with [fit] start_from naming $run, the fit of fit_M2_no_correction_$(output).toml,
    # found by its config (written by tools/gp_nested_nc_configs.jl). The nested start (rho = 0,
    # beta_2 = 0) begins at that fit's bound, so the fit ends at or above it (NS1, NS2, NS9).
    # Decision (iv) as amended: the no-correction M4 fit kept is the highest bound of the
    # from-scratch, the full-state-start and this fit.
    #
    """
    body = replace(text, ANCHOR => ANCHOR * "start_from = \"$run\"  # the no-correction M2 fit of $output: a nested start (Sec. 11.17, amended 2027-01-02)\n")
    lines = split(body, '\n')
    first_setting = findfirst(line -> !startswith(line, "#"), lines)
    return head * join(lines[first_setting:end], '\n')
end

"""
    write_nested(root::AbstractString, repository::AbstractString) -> Vector{String}

Writes fit_M4_no_correction_nested_<output>.toml into the repository at `repository` for each
output whose source `find_source` finds under `root`, and returns one line per output: the file
written or kept, or why it was left out. Refuses, before writing anything, a file that exists
with other bytes.
"""
function write_nested(root::AbstractString, repository::AbstractString)
    texts = Pair{String, String}[]
    lines = String[]
    for output in OUTPUTS
        source = find_source(output, root, repository)
        if source === nothing
            push!(lines, "$output: no finished run of fit_M2_no_correction_$(output).toml under $root; not written")
            continue
        end
        path = joinpath(repository, GP_CONFIGS, "fit_M4_no_correction_nested_$(output).toml")
        push!(texts, path => nested_text(output, source, repository))
        push!(lines, "$output: $(basename(path)) from results/$source")
    end
    for (path, text) in texts
        isfile(path) && read(path, String) != text &&
            throw(ArgumentError("$path exists and differs from what the results root gives; remove it first, so that no stale file is kept"))
    end
    for (path, text) in texts
        isfile(path) || write(path, text)
    end
    return lines
end

"""
    check_nested(root::AbstractString, repository::AbstractString) -> Vector{String}

For each output, checks that the committed fit_M4_no_correction_nested_<output>.toml of the
repository at `repository` is byte for byte `nested_text` of the source `find_source` finds
under `root`: the one finished, clean, from-scratch no-correction M2 fit of that output.
Returns one line per output, naming an output without a committed config as not checked. An
`ArgumentError` naming the config otherwise, or if no nested config is committed.
"""
function check_nested(root::AbstractString, repository::AbstractString)
    lines = String[]
    checked = 0
    for output in OUTPUTS
        name = "fit_M4_no_correction_nested_$(output).toml"
        path = joinpath(repository, GP_CONFIGS, name)
        if !isfile(path)
            push!(lines, "$output: no $name; not checked")
            continue
        end
        named = get(get(TOML.parsefile(path), "fit", Dict()), "start_from", nothing)
        source = find_source(output, root, repository)
        source === nothing &&
            throw(ArgumentError("$name names $(repr(named)), but no finished run of fit_M2_no_correction_$(output).toml is under $root"))
        named == "results/$source" ||
            throw(ArgumentError("$name names $(repr(named)), but the one finished run of fit_M2_no_correction_$(output).toml under $root is results/$source"))
        read(path, String) == nested_text(output, source, repository) ||
            throw(ArgumentError("$name differs from what the tool writes from results/$source; regenerate it"))
        push!(lines, "$output: $name names results/$source, the no-correction M2 fit of $output")
        checked += 1
    end
    checked == 0 && throw(ArgumentError("no fit_M4_no_correction_nested_<output>.toml in $(joinpath(repository, GP_CONFIGS))"))
    return lines
end

if abspath(PROGRAM_FILE) == @__FILE__
    (isempty(ARGS) || ARGS == ["--check"]) || error("usage: julia --project tools/gp_nested_nc_configs.jl [--check]")
    foreach(println, isempty(ARGS) ? write_nested(results_root(), package_root()) : check_nested(results_root(), package_root()))
end
