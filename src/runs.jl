# Run directories and provenance, as required by .claude/rules/experiments.md. Every
# experiment script uses these functions; none re-implements them.

const DIRECTORY_TIME_FORMAT = Dates.dateformat"yyyymmdd\THHMMSS\Z"
const RECORD_TIME_FORMAT = Dates.dateformat"yyyy-mm-dd\THH:MM:SS.sss\Z"
const CONFIG_COPY = "config.toml"
const PROVENANCE_RECORD = "provenance.toml"

"""
    Run

A started run.

# Fields
- `directory::String`: absolute path of the run directory.
- `config::Dict{String, Any}`: the parsed config.
- `seed::Int`: the config's `seed`.
"""
struct Run
    directory::String
    config::Dict{String, Any}
    seed::Int
end

"""
    package_root() -> String

The directory of this package's repository.
"""
package_root() = something(pkgdir(@__MODULE__))

"""
    results_root() -> String

The directory that holds run directories: the `RESULTS_ROOT` environment variable if it
is set, otherwise `results/` in this package's repository. Nothing is created.
"""
function results_root()
    root = get(ENV, "RESULTS_ROOT", nothing)
    root === nothing && return joinpath(package_root(), "results")
    isempty(root) && throw(ArgumentError("RESULTS_ROOT is set but empty; unset it or name a directory"))
    return abspath(root)
end

"""
    config_seed(config::AbstractDict) -> Int

The config's `seed`, an integer from 0 to `typemax(Int)`.
"""
function config_seed(config::AbstractDict)
    haskey(config, "seed") ||
        throw(ArgumentError("the config has no `seed`; every run needs one (.claude/rules/experiments.md)"))
    seed = config["seed"]
    (seed isa Integer && !(seed isa Bool) && 0 <= seed <= typemax(Int)) ||
        throw(ArgumentError("config `seed` must be an integer from 0 to $(typemax(Int)), got $(repr(seed))"))
    return Int(seed)
end

"""
    run_rng(config::AbstractDict) -> StableRNG

The run's random number generator, `StableRNG(seed)` with the config's `seed`. Its
stream is the same on every Julia version.
"""
run_rng(config::AbstractDict) = StableRNG(config_seed(config))

"""
    git_output(repository::AbstractString, args::AbstractVector{<:AbstractString}) -> String

Standard output of `git -C repository args...`, without the trailing newline. Throws an
`ErrorException` with git's own error text if git exits with an error, and a
`Base.IOError` if git cannot be started.
"""
function git_output(repository::AbstractString, args::AbstractVector{<:AbstractString})
    output, errors = IOBuffer(), IOBuffer()
    process = run(pipeline(ignorestatus(`git -C $repository $args`); stdout = output, stderr = errors))
    success(process) ||
        error("`git $(join(args, ' '))` failed in $(repr(repository)): $(strip(String(take!(errors))))")
    return String(chomp(String(take!(output))))
end

"""
    git_commit(repository::AbstractString) -> Tuple{String, String}

The full and the short hash of `HEAD` in `repository`. Throws if either cannot be read,
because a run without its commit cannot be traced to its code.
"""
function git_commit(repository::AbstractString)
    try
        return git_output(repository, ["rev-parse", "--verify", "HEAD"]),
            git_output(repository, ["rev-parse", "--short", "HEAD"])
    catch caught
        caught isa Union{ErrorException, Base.IOError} || rethrow()
        reason = caught isa Base.IOError ? "git could not be started (is it on the PATH?)" : caught.msg
        error("cannot record the git commit of $(repr(repository)), so the run is not started: $reason")
    end
end

"""
    git_dirty(repository::AbstractString) -> Bool

Whether `repository` has changes to tracked files or new files that are not ignored,
whatever the user's `status.showUntrackedFiles` setting.
"""
function git_dirty(repository::AbstractString)
    return !isempty(git_output(repository, ["status", "--porcelain", "--untracked-files=normal"]))
end

"""
    git_on_origin_main(repository::AbstractString) -> Bool

Whether `HEAD` is `refs/remotes/origin/main` or one of its ancestors, as of the last
fetch. `false` if the repository has no such reference.
"""
function git_on_origin_main(repository::AbstractString)
    reference = "refs/remotes/origin/main"
    success(pipeline(`git -C $repository rev-parse --verify --quiet $reference`; stdout = devnull, stderr = devnull)) ||
        return false
    process = run(ignorestatus(pipeline(`git -C $repository merge-base --is-ancestor HEAD $reference`; stderr = devnull)))
    process.exitcode == 0 && return true
    process.exitcode == 1 && return false
    return error("git merge-base --is-ancestor failed in $(repr(repository)) with exit code $(process.exitcode)")
end

"""
    write_provenance(path::AbstractString, record::AbstractDict) -> String

Write the provenance `record` as TOML with sorted keys to `path` and return `path`.
"""
function write_provenance(path::AbstractString, record::AbstractDict)
    open(io -> TOML.print(io, record; sorted = true), path, "w")
    return path
end

"""
    departure_tables(departures::AbstractVector) -> Vector{Dict{String, Any}}

One provenance table per departure, in order: `input` as `"group.field"`, `spec_value` in
the field's SI unit and `factor`. Throws if an entry is not a `Departure`.
"""
function departure_tables(departures::AbstractVector)
    for departure in departures
        departure isa Departure ||
            throw(ArgumentError("departures must be Departure values (see apply_departures), got $(repr(departure))"))
    end
    return Dict{String, Any}[
        Dict{String, Any}(
            "input" => "$(departure.input[1]).$(departure.input[2])",
            "spec_value" => departure.spec_value,
            "factor" => departure.factor,
        ) for departure in departures
    ]
end

"""
    start_run(name::AbstractString, config_path::AbstractString; root, repository, start_time, departures) -> Run

Keywords: `root::AbstractString = results_root()`, `repository::AbstractString =
package_root()`, `start_time::DateTime = now(UTC)`, `departures::AbstractVector =
Departure[]`.

Start a run: create `<root>/<name>_<yyyymmddTHHMMSSZ>_<short commit>/`, copy the config
into it as `config.toml`, and write `provenance.toml` with the git commit of
`repository`, whether its tree is dirty (new files that are not ignored count), whether
the commit is on `origin/main` as of the last fetch, the SHA-256 of
`repository/Manifest.toml`, the Julia version, thread count, hostname, seed and the start
time. `start_time` is a UTC time. The `departures` from the stated inputs (decision 9,
see `apply_departures`) are recorded as `[[departures]]` tables with `input =
"group.field"`, `spec_value` and `factor`; the `departures` field is an empty array when
there are none.

Throws, before anything is written, if `name` is not a plain file name, `root` is empty, the config has
no valid `seed`, an entry of `departures` is not a `Departure`, the commit cannot be read,
or the manifest is missing; and if the run directory already exists, since `results/` is
write-once.
"""
function start_run(
        name::AbstractString, config_path::AbstractString;
        root::AbstractString = results_root(),
        repository::AbstractString = package_root(),
        start_time::DateTime = now(UTC),
        departures::AbstractVector = Departure[],
    )
    (!isempty(name) && name == basename(name) && name ∉ (".", "..")) ||
        throw(ArgumentError("run name must be a plain file name, got $(repr(name))"))
    # An empty root would put the run in the working directory, outside results/.
    isempty(root) && throw(ArgumentError("results root must name a directory, got an empty string"))
    isfile(config_path) || throw(ArgumentError("config file not found: $(repr(config_path))"))
    config = TOML.parsefile(config_path)
    seed = config_seed(config)
    departure_records = departure_tables(departures)
    commit, short_commit = git_commit(repository)
    dirty = git_dirty(repository)
    on_origin_main = git_on_origin_main(repository)
    manifest = joinpath(repository, "Manifest.toml")
    isfile(manifest) || throw(ArgumentError("no Manifest.toml in $(repr(repository)); its hash is part of the provenance"))
    manifest_sha256 = bytes2hex(open(sha256, manifest))

    stamp = Dates.format(start_time, DIRECTORY_TIME_FORMAT)
    directory = joinpath(abspath(root), "$(name)_$(stamp)_$(short_commit)")
    ispath(directory) && throw(ArgumentError("run directory already exists: $(repr(directory)); results are write-once"))
    mkpath(dirname(directory))
    mkdir(directory)
    cp(config_path, joinpath(directory, CONFIG_COPY))
    record = Dict{String, Any}(
        "commit" => commit,
        "dirty" => dirty,
        "on_origin_main" => on_origin_main,
        "manifest_sha256" => manifest_sha256,
        "julia_version" => string(VERSION),
        "threads" => Threads.nthreads(),
        "hostname" => gethostname(),
        "seed" => seed,
        "start_time" => Dates.format(start_time, RECORD_TIME_FORMAT),
        "departures" => departure_records,
    )
    write_provenance(joinpath(directory, PROVENANCE_RECORD), record)
    return Run(directory, config, seed)
end

"""
    finish_run(run::Run; end_time::DateTime = now(UTC)) -> Run

Add the UTC `end_time` to the run's provenance record. Throws if the run is already
finished or `end_time` is before its start time.
"""
function finish_run(run::Run; end_time::DateTime = now(UTC))
    path = joinpath(run.directory, PROVENANCE_RECORD)
    record = TOML.parsefile(path)
    haskey(record, "end_time") && throw(ArgumentError("run $(repr(run.directory)) is already finished"))
    start_time = DateTime(record["start_time"], RECORD_TIME_FORMAT)
    end_time >= start_time ||
        throw(ArgumentError("end time $(end_time) is before the run's start time $(start_time)"))
    record["end_time"] = Dates.format(end_time, RECORD_TIME_FORMAT)
    write_provenance(path, record)
    return run
end

"""
    write_output(run::Run, filename::AbstractString, data::Union{AbstractString, AbstractVector{UInt8}}) -> String

Write `data` to a new file `filename` in the run directory and return its path. Throws
if `filename` is not a plain file name or the file exists, since results are write-once.
"""
function write_output(run::Run, filename::AbstractString, data::Union{AbstractString, AbstractVector{UInt8}})
    (!isempty(filename) && filename == basename(filename) && filename ∉ (".", "..")) ||
        throw(ArgumentError("output file name must be a plain file name, got $(repr(filename))"))
    path = joinpath(run.directory, filename)
    ispath(path) && throw(ArgumentError("output file already exists: $(repr(path)); results are write-once"))
    write(path, data)
    return path
end
