# Run directories and provenance, as required by .claude/rules/experiments.md. Every
# experiment script uses these functions; none re-implements them.

const DIRECTORY_TIME_FORMAT = Dates.dateformat"yyyymmdd\THHMMSS.sss\Z"
const RECORD_TIME_FORMAT = Dates.dateformat"yyyy-mm-dd\THH:MM:SS.sss\Z"
const CONFIG_COPY = "config.toml"
const PROVENANCE_RECORD = "provenance.toml"

# Environment variables recorded in the provenance under these keys when they are set:
# the CPU target of the package images, the BLAS thread count, the scheduler's job IDs
# (for a Slurm job array also the array's job ID and the task's index), and the run label
# and batch name the launcher and the array member set.
const ENVIRONMENT_PROVENANCE = (
    "JULIA_CPU_TARGET" => "julia_cpu_target", "OPENBLAS_NUM_THREADS" => "openblas_num_threads",
    "SLURM_JOB_ID" => "slurm_job_id", "SLURM_ARRAY_JOB_ID" => "slurm_array_job_id",
    "SLURM_ARRAY_TASK_ID" => "slurm_array_task_id",
    "PBS_JOBID" => "pbs_jobid", "LSB_JOBID" => "lsb_jobid",
    "CCAM_RUN_LABEL" => "run_label", "CCAM_BATCH" => "batch",
)

"""
    Run

A started run.

# Fields
- `directory::String`: absolute path of the run directory.
- `config::Dict{String, Any}`: the parsed config.
- `seed::Int`: the config's `seed`.
- `created::Set{String}`: the output files this run created with `create_output`, by
  file name; only these can be appended to.
"""
struct Run
    directory::String
    config::Dict{String, Any}
    seed::Int
    created::Set{String}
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

Write the provenance `record` as TOML with sorted keys to `path` and return `path`. The
record goes to a temporary file `<path>.partial` beside `path`, which is flushed, closed
and then renamed over `path`. A rename within one directory replaces the file whole
(POSIX `rename`, through `Base.Filesystem.rename`), so an interrupted write leaves the
earlier record, never an empty or partial one; if the write throws, the temporary file
is removed.
"""
function write_provenance(path::AbstractString, record::AbstractDict)
    partial = path * ".partial"
    try
        open(partial, "w") do io
            TOML.print(io, record; sorted = true)
            flush(io)
        end
        Base.Filesystem.rename(partial, path)
    catch
        rm(partial; force = true)
        rethrow()
    end
    return path
end

"""
    departure_tables(departures::AbstractVector) -> Vector{Dict{String, Any}}

One provenance table per departure, in order: `input` as `"group.field"`, or
`"group.field.component"` for one component of a pair, `spec_value` in the field's SI unit
and `factor`. Throws if an entry is not a `Departure`.
"""
function departure_tables(departures::AbstractVector)
    for departure in departures
        departure isa Departure ||
            throw(ArgumentError("departures must be Departure values (see apply_departures), got $(repr(departure))"))
    end
    return Dict{String, Any}[
        Dict{String, Any}(
            "input" => departure_name(departure),
            "spec_value" => departure.spec_value,
            "factor" => departure.factor,
        ) for departure in departures
    ]
end


"""
    is_plain_file_name(name::AbstractString) -> Bool

Whether `name` names a file directly inside a directory: not empty, no directory part,
and neither `.` nor `..`.
"""
is_plain_file_name(name::AbstractString) = !isempty(name) && name == basename(name) && name ∉ (".", "..")

"""
    machine_provenance() -> Dict{String, Any}

The hardware, thread and job fields of the provenance, read from the running process:
the CPU model, LLVM CPU name, logical and usable CPU threads, total memory in bytes,
machine triple, interactive and GC thread counts, BLAS thread count and configuration,
the CPU target of the code compiled at run time (`-C`, `julia_jit_cpu_target`), and each variable of `ENVIRONMENT_PROVENANCE` that is set, as a string. A variable that
is not set has no key.
"""
function machine_provenance()
    record = Dict{String, Any}(
        "cpu_model" => Sys.cpu_info()[1].model,
        "cpu_name" => Sys.CPU_NAME,
        "cpu_threads" => Sys.CPU_THREADS,
        "effective_cpu_threads" => Sys.EFFECTIVE_CPU_THREADS,
        "total_memory_bytes" => Int(Sys.total_memory()),
        "machine" => Sys.MACHINE,
        "interactive_threads" => Threads.nthreads(:interactive),
        "gc_threads" => Threads.ngcthreads(),
        "blas_threads" => BLAS.get_num_threads(),
        "blas_config" => string(BLAS.get_config()),
        "julia_jit_cpu_target" => unsafe_string(Base.JLOptions().cpu_target),
    )
    for (variable, key) in ENVIRONMENT_PROVENANCE
        value = get(ENV, variable, nothing)
        value === nothing || (record[key] = value)
    end
    return record
end

"""
    make_new_directory(directory::AbstractString) -> Bool

Create `directory` and return `true`, or return `false` if it already exists. Unlike a
check followed by `mkdir`, two processes cannot both create the same directory.
"""
function make_new_directory(directory::AbstractString)
    try
        mkdir(directory)
    catch caught
        (caught isa Base.IOError && caught.code == Base.UV_EEXIST) || rethrow()
        return false
    end
    return true
end

"""
    run_start_time(start_time::Union{DateTime, Nothing}, clock::Function) -> DateTime

`start_time` if given, otherwise `clock()`, which must return a UTC `DateTime`.
"""
function run_start_time(start_time::Union{DateTime, Nothing}, clock::Function)
    start_time === nothing || return start_time
    time = clock()
    time isa DateTime || throw(ArgumentError("the clock must return a UTC DateTime, got $(repr(time))"))
    return time
end

"""
    create_run_directory(root::AbstractString, name::AbstractString, short_commit::AbstractString, start_time::Union{DateTime, Nothing}, clock::Function) -> Tuple{String, DateTime}

Create the run directory `<root>/<name>_<yyyymmddTHHMMSS.sssZ>_<short_commit>/` and
return its path and the UTC start time that names it. `mkdir` is the guard against a
directory that exists, so that runs started in parallel cannot share one. The time is
`start_time` if given, and then an existing directory is an error; otherwise it is read
from `clock()`, and read again while the directory it names exists.
"""
function create_run_directory(
        root::AbstractString, name::AbstractString, short_commit::AbstractString,
        start_time::Union{DateTime, Nothing}, clock::Function,
    )
    mkpath(root)
    directory_for(stamp_time::DateTime) = joinpath(root, "$(name)_$(Dates.format(stamp_time, DIRECTORY_TIME_FORMAT))_$(short_commit)")
    time = run_start_time(start_time, clock)
    while !make_new_directory(directory_for(time))
        start_time === nothing ||
            throw(ArgumentError("run directory already exists: $(repr(directory_for(time))); results are write-once"))
        time = run_start_time(start_time, clock)
    end
    return directory_for(time), time
end

"""
    start_run(name::AbstractString, config_path::AbstractString; root, repository, start_time, clock, departures, purpose, state_source) -> Run

Keywords: `root::AbstractString = results_root()`, `repository::AbstractString =
package_root()`, `start_time::Union{DateTime, Nothing} = nothing`, `clock::Function =
() -> now(UTC)`, `departures::AbstractVector = Departure[]`,
`purpose::Union{AbstractString, Nothing} = nothing`, `state_source::Union{AbstractString,
Nothing} = nothing`.

Start a run: create `<root>/<name>_<yyyymmddTHHMMSS.sssZ>_<short commit>/`, copy the
config's bytes into it as `config.toml` (a regular file, also when `config_path` is a
symbolic link), and write `provenance.toml` with the git commit of
`repository`, whether its tree is dirty (new files that are not ignored count), whether
the commit is on `origin/main` as of the last fetch, the SHA-256 of
`repository/Manifest.toml`, the Julia version, thread count, hostname, seed and the start
time, and the hardware, thread and job fields of `machine_provenance` (among them the
run label `CCAM_RUN_LABEL` and batch name `CCAM_BATCH` when set). The `departures` from
the stated inputs (decision 9, see `apply_departures`) are recorded as `[[departures]]`
tables with `input = "group.field"` (or `"group.field.component"`), `spec_value` and `factor`; the `departures` field is
an empty array when there are none. A `purpose`, such as `"cost probe, not a result"`
for a run that measures cost only, is recorded as `purpose`; without one the key is
absent. A `state_source`, the state pass of a prediction run such as `"full_state"`, is
recorded as `state_source`; without one the key is absent.

The start time, a UTC time to the millisecond, names the directory. It is `start_time`
when given; otherwise `clock()` is read, and read again while the directory it names
already exists, so that runs started in the same millisecond get distinct directories.

Throws, before anything is written, if `name` is not a plain file name, `root` is empty,
the config has no valid `seed`, an entry of `departures` is not a `Departure`, `purpose`
is empty, the commit
cannot be read, or the manifest is missing; and if the run directory for an injected
`start_time` already exists, since `results/` is write-once.
"""
function start_run(
        name::AbstractString, config_path::AbstractString;
        root::AbstractString = results_root(),
        repository::AbstractString = package_root(),
        start_time::Union{DateTime, Nothing} = nothing,
        clock::Function = () -> now(UTC),
        departures::AbstractVector = Departure[],
        purpose::Union{AbstractString, Nothing} = nothing,
        state_source::Union{AbstractString, Nothing} = nothing,
    )
    is_plain_file_name(name) || throw(ArgumentError("run name must be a plain file name, got $(repr(name))"))
    # An empty root would put the run in the working directory, outside results/.
    isempty(root) && throw(ArgumentError("results root must name a directory, got an empty string"))
    isfile(config_path) || throw(ArgumentError("config file not found: $(repr(config_path))"))
    config = TOML.parsefile(config_path)
    seed = config_seed(config)
    departure_records = departure_tables(departures)
    (purpose === nothing || !isempty(purpose)) ||
        throw(ArgumentError("a run's purpose must describe it, got an empty string"))
    commit, short_commit = git_commit(repository)
    dirty = git_dirty(repository)
    on_origin_main = git_on_origin_main(repository)
    manifest = joinpath(repository, "Manifest.toml")
    isfile(manifest) || throw(ArgumentError("no Manifest.toml in $(repr(repository)); its hash is part of the provenance"))
    manifest_sha256 = bytes2hex(open(sha256, manifest))
    machine = machine_provenance()

    directory, started = create_run_directory(abspath(root), name, short_commit, start_time, clock)
    # The bytes of the config, not a symbolic link to it, which could later dangle or change.
    cp(config_path, joinpath(directory, CONFIG_COPY); follow_symlinks = true)
    record = Dict{String, Any}(
        "commit" => commit,
        "dirty" => dirty,
        "on_origin_main" => on_origin_main,
        "manifest_sha256" => manifest_sha256,
        "julia_version" => string(VERSION),
        "threads" => Threads.nthreads(),
        "hostname" => gethostname(),
        "seed" => seed,
        "start_time" => Dates.format(started, RECORD_TIME_FORMAT),
        "departures" => departure_records,
    )
    merge!(record, machine)
    purpose === nothing || (record["purpose"] = String(purpose))
    state_source === nothing || (record["state_source"] = String(state_source))
    write_provenance(joinpath(directory, PROVENANCE_RECORD), record)
    return Run(directory, config, seed, Set{String}())
end

"""
    finish_run(run::Run; end_time::DateTime = now(UTC)) -> Run

Add the UTC `end_time` and the peak resident memory of this process so far,
`maxrss_bytes` in bytes, to the run's provenance record, which `write_provenance`
replaces whole. Throws if the run is already finished or `end_time` is before its start
time.
"""
function finish_run(run::Run; end_time::DateTime = now(UTC))
    path = joinpath(run.directory, PROVENANCE_RECORD)
    record = TOML.parsefile(path)
    haskey(record, "end_time") && throw(ArgumentError("run $(repr(run.directory)) is already finished"))
    start_time = DateTime(record["start_time"], RECORD_TIME_FORMAT)
    end_time >= start_time ||
        throw(ArgumentError("end time $(end_time) is before the run's start time $(start_time)"))
    record["end_time"] = Dates.format(end_time, RECORD_TIME_FORMAT)
    record["maxrss_bytes"] = Int(Sys.maxrss())
    write_provenance(path, record)
    return run
end

"""
    output_path(run::Run, filename::AbstractString) -> String

The path of output `filename` in the run directory. Throws if `filename` is not a plain
file name.
"""
function output_path(run::Run, filename::AbstractString)
    is_plain_file_name(filename) ||
        throw(ArgumentError("output file name must be a plain file name, got $(repr(filename))"))
    return joinpath(run.directory, filename)
end

"""
    write_output(run::Run, filename::AbstractString, data::Union{AbstractString, AbstractVector{UInt8}}) -> String

Write `data` to a new file `filename` in the run directory and return its path. Throws
if `filename` is not a plain file name or the file exists, since results are write-once.
"""
function write_output(run::Run, filename::AbstractString, data::Union{AbstractString, AbstractVector{UInt8}})
    path = output_path(run, filename)
    ispath(path) && throw(ArgumentError("output file already exists: $(repr(path)); results are write-once"))
    write(path, data)
    return path
end

"""
    check_whole_lines(text::AbstractString, what::AbstractString) -> Nothing

Throw unless `text` is one or more whole lines, that is, not empty and ending in a
newline. `what` names the text in the error.
"""
function check_whole_lines(text::AbstractString, what::AbstractString)
    isempty(text) && throw(ArgumentError("$what must be one or more lines ending in a newline, got an empty string"))
    endswith(text, '\n') ||
        throw(ArgumentError("$what must be whole lines ending in a newline; the last line $(repr(last(split(text, '\n')))) has none"))
    return nothing
end

"""
    create_output(run::Run, filename::AbstractString, header::AbstractString) -> String

Create the output file `filename` in the run directory with the whole lines `header`
and return its path. Only files created this way can be extended with `append_output`.
Throws if `filename` is not a plain file name, the file exists (results are write-once),
or `header` is empty or does not end in a newline.
"""
function create_output(run::Run, filename::AbstractString, header::AbstractString)
    path = output_path(run, filename)
    check_whole_lines(header, "the header of $(repr(filename))")
    ispath(path) && throw(ArgumentError("output file already exists: $(repr(path)); results are write-once"))
    write(path, header)
    push!(run.created, filename)
    return path
end

"""
    append_output(run::Run, filename::AbstractString, rows::AbstractString) -> String

Append the whole lines `rows` to the output file `filename`, which this run created with
`create_output`, in one `write`, flush it, and return its path. A run killed while it
goes then keeps every line appended before. Throws, writing nothing, if `filename` is not
a plain file name, was not created by this run or no longer exists, or if `rows` is
empty or does not end in a newline.
"""
function append_output(run::Run, filename::AbstractString, rows::AbstractString)
    path = output_path(run, filename)
    filename in run.created || throw(
        ArgumentError(
            "output file $(repr(path)) was not created by this run with create_output; " *
                "only those can be appended to, since results are write-once",
        ),
    )
    check_whole_lines(rows, "rows appended to $(repr(filename))")
    isfile(path) || throw(ArgumentError("output file $(repr(path)) was created by this run but no longer exists"))
    open(path, "a") do io
        write(io, rows)
        flush(io)
    end
    return path
end

"""
    read_output(path::AbstractString) -> NamedTuple{(:lines, :incomplete), Tuple{Vector{String}, Bool}}

The complete lines of an output file, without their newlines, and whether its final line
lacks a newline (`incomplete`), as when a run was killed while appending. An incomplete
final line is left out of `lines`. The file is only read.
"""
function read_output(path::AbstractString)
    pieces = split(read(path, String), '\n')
    # The piece after the last newline is empty exactly when the file ends in one.
    incomplete = !isempty(last(pieces))
    lines = String[piece for piece in pieces[1:(end - 1)]]
    return (; lines, incomplete)
end
