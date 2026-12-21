# Launcher of a batch of experiment runs (A2b W8): one Julia process per run, at most
# `concurrency` at a time per phase, from a clean git tree. The batch has its own run
# directory, batch_<config stem>_<stamp>_<commit>/, which holds the batch config, a
# provenance record, the stdout and stderr log of every member and `batch.toml`, the
# record of every member (command, spawn and exit times, exit code, signal, run
# directory). Batches that count are started from a separate worktree at a clean commit
# on origin/main, with RESULTS_ROOT naming the main results/ (experiments/README.md).
#
#     julia --project experiments/launch.jl experiments/configs/benchmark/<batch>.toml
#
# A batch config holds `seed` (recorded; nothing draws from it), `prepare` (true: run
# Pkg.instantiate and Pkg.precompile with workspace = true in the repository before the
# first phase) and one `[[phases]]` table per phase, run in the listed order, each with
# `concurrency` and `[[phases.members]]` tables with `script` and `config` (paths
# relative to the repository) and `replicates`. Replicate k of a member is labelled
# `<config stem>-r<k>`. An optional `member_timeout` (s) kills any member still running
# after that long (MPC plan W13). The launcher loads the package as it starts, before `prepare`
# runs, so a fresh worktree is instantiated and precompiled by hand first
# (experiments/README.md).
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: config_seed, git_dirty, package_root
using Dates: Dates, now, UTC
using SHA: sha256
using TOML: TOML

# Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "config_checks.jl"))

const BATCH_ENTRIES = ("seed", "prepare", "phases", "member_timeout")
const PHASE_ENTRIES = ("concurrency", "members")
const MEMBER_ENTRIES = ("script", "config", "replicates")
const BATCH_RECORD = "batch.toml"
const PROGRESS_RECORD = "progress.csv"
const POWER_RECORD = "power.txt"
# Seconds between the SIGTERM of a member past its timeout and the SIGKILL that follows if
# it is still running.
const TIMEOUT_GRACE = 10.0

"""
    member_timeout(config::AbstractDict) -> Union{Nothing, Float64}

The batch config's optional `member_timeout`, the longest a member may run (s), or
`nothing` without one; an `ArgumentError` naming it unless it is a positive, finite
number (MPC plan W13).
"""
function member_timeout(config::AbstractDict)
    haskey(config, "member_timeout") || return nothing
    value = config["member_timeout"]
    (value isa Real && !(value isa Bool) && isfinite(value) && value > 0) ||
        throw(ArgumentError("[batch] member_timeout must be a positive, finite number of s, got $(repr(value))"))
    return Float64(value)
end

"""
    table_list(table::AbstractDict, name::AbstractString, where_::AbstractString) -> Vector{AbstractDict}

The entry `name` of a batch-config `table`, which must be a non-empty array of tables
(`[[name]]`). `where_` names the table in the error.
"""
function table_list(table::AbstractDict, name::AbstractString, where_::AbstractString)
    list = get(table, name, nothing)
    (list isa AbstractVector && !isempty(list) && all(entry -> entry isa AbstractDict, list)) ||
        throw(ArgumentError("$where_ needs one or more [[$name]] tables, got $name = $(repr(list))"))
    return AbstractDict[entry for entry in list]
end

"""
    relative_file(table::AbstractDict, name::AbstractString, repository::AbstractString, where_::AbstractString) -> String

The entry `name` of a batch-member `table`: a path relative to `repository` of a file
that exists there, lies inside it after normalisation (no `..` out of it) and is tracked
by git, so that the recorded commit holds it and the clean-tree check covers it. Return
the absolute path. `where_` names the member, and the error names the path.
"""
function relative_file(
        table::AbstractDict, name::AbstractString, repository::AbstractString, where_::AbstractString,
    )
    path = get(table, name, nothing)
    (path isa AbstractString && !isempty(path) && !isabspath(path)) ||
        throw(ArgumentError("$where_ $name must be a path relative to the repository, got $(repr(path))"))
    top = normpath(joinpath(repository, ""))
    absolute = normpath(joinpath(repository, path))
    startswith(absolute, top) || throw(
        ArgumentError("$where_ $name $(repr(path)) resolves to $(repr(absolute)), outside the repository $(repr(repository))"),
    )
    isfile(absolute) || throw(ArgumentError("$where_ $name $(repr(path)) is not a file in $(repr(repository))"))
    git_tracked(repository, relpath(absolute, repository)) || throw(
        ArgumentError(
            "$where_ $name $(repr(path)) is not tracked by git in $(repr(repository)), so the batch's commit " *
                "would not hold it; commit it, or move it out of an ignored directory",
        ),
    )
    return absolute
end

"""
    git_tracked(repository::AbstractString, path::AbstractString) -> Bool

Whether the file `path`, relative to `repository`, is tracked by git there
(`git ls-files --error-unmatch`).
"""
function git_tracked(repository::AbstractString, path::AbstractString)
    command = `git -C $repository ls-files --error-unmatch -- $path`
    return success(pipeline(command; stdout = devnull, stderr = devnull))
end

"""
    linked_worktree(repository::AbstractString) -> Bool

Whether `repository` is a linked worktree (`git worktree add`), whose git directory is
not the repository's common one.
"""
function linked_worktree(repository::AbstractString)
    git_dir = CO2CaptureAdsorptionModels.git_output(repository, ["rev-parse", "--path-format=absolute", "--git-dir"])
    common = CO2CaptureAdsorptionModels.git_output(repository, ["rev-parse", "--path-format=absolute", "--git-common-dir"])
    return normpath(git_dir) != normpath(common)
end

"""
    check_results_root(root::AbstractString, repository::AbstractString) -> Nothing

Refuse a results `root` inside `repository` when `repository` is a linked worktree and
the environment variable `RESULTS_ROOT` is not set: runs there would sit in the
worktree's ignored `results/`, unseen by the clean-tree check, and `git worktree remove`
would delete them (A2b W9). Both paths are named in the error.
"""
function check_results_root(root::AbstractString, repository::AbstractString)
    haskey(ENV, "RESULTS_ROOT") && return nothing
    inside = startswith(normpath(joinpath(root, "")), normpath(joinpath(repository, "")))
    (inside && linked_worktree(repository)) && throw(
        ArgumentError(
            "the results root $(repr(root)) is inside the linked worktree $(repr(repository)), and RESULTS_ROOT " *
                "is not set; set RESULTS_ROOT to the main checkout's results/ (experiments/README.md), " *
                "so that removing the worktree cannot delete the runs",
        ),
    )
    return nothing
end

"""
    member_execution(config_path::AbstractString, where_::AbstractString) -> NamedTuple{(:julia_threads, :blas_threads), Tuple{Int, Int}}

The `[execution]` thread settings of the member config at `config_path`
(`execution_settings`), with `where_` and the file named in any error.
"""
function member_execution(config_path::AbstractString, where_::AbstractString)
    try
        return execution_settings(TOML.parsefile(config_path))
    catch caught
        caught isa ArgumentError || rethrow()
        throw(ArgumentError("$where_ config $(repr(config_path)): $(caught.msg)"))
    end
end

"""
    batch_plan(config::AbstractDict, repository::AbstractString) -> Vector{NamedTuple}

Check a parsed batch config and return its phases in order, each a NamedTuple of
`concurrency` (the most members running at once) and `members`, one per replicate, each
a NamedTuple of `label` (`<config stem>-r<k>`), `script` and `config` (absolute paths in
`repository`), `replicate` (k), and the `julia_threads` and `blas_threads` of the
member config's `[execution]` table.

Throws an `ArgumentError` naming the offending entry and value for an unknown entry at
any level, a missing or invalid `seed` or `prepare`, an invalid `member_timeout`
(`member_timeout`), a phase without members, a
`concurrency` or `replicates` below 1, a script or config that is not a git-tracked file in
`repository`, a member config without valid `[execution]` settings, a config listed
more than once in the batch (repeat it through `replicates`), or two configs with the
same file stem, whose labels would be equal.
"""
function batch_plan(config::AbstractDict, repository::AbstractString)
    check_known_entries(config, BATCH_ENTRIES; table_name = "batch")
    config_seed(config)
    prepare = get(config, "prepare", nothing)
    prepare isa Bool || throw(ArgumentError("[batch] prepare must be true or false, got $(repr(prepare))"))
    member_timeout(config)
    seen = Dict{String, String}()
    labels = Dict{String, String}()
    phases = map(enumerate(table_list(config, "phases", "the batch config"))) do (k, phase)
        where_phase = "phases[$k]"
        check_known_entries(phase, PHASE_ENTRIES; table_name = where_phase)
        concurrency = positive_integer(phase, "concurrency"; table_name = where_phase)
        members = NamedTuple{
            (:label, :script, :config, :replicate, :julia_threads, :blas_threads),
            Tuple{String, String, String, Int, Int, Int},
        }[]
        for (j, member) in enumerate(table_list(phase, "members", "[$where_phase]"))
            where_member = "$where_phase.members[$j]"
            check_known_entries(member, MEMBER_ENTRIES; table_name = where_member)
            script = relative_file(member, "script", repository, "[$where_member]")
            config_path = relative_file(member, "config", repository, "[$where_member]")
            replicates = positive_integer(member, "replicates"; table_name = where_member)
            haskey(seen, config_path) && throw(
                ArgumentError(
                    "[$where_member] config $(repr(member["config"])) is already listed at $(seen[config_path]); " *
                        "a config is repeated only through replicates",
                ),
            )
            seen[config_path] = where_member
            stem = splitext(basename(config_path))[1]
            haskey(labels, stem) && throw(
                ArgumentError(
                    "[$where_member] config $(repr(member["config"])) has the file stem $(repr(stem)) of " *
                        "$(repr(labels[stem])), so their run labels would be equal",
                ),
            )
            labels[stem] = config_path
            (; julia_threads, blas_threads) = member_execution(config_path, "[$where_member]")
            for replicate in 1:replicates
                push!(members, (; label = "$stem-r$replicate", script, config = config_path, replicate, julia_threads, blas_threads))
            end
        end
        return (; concurrency, members)
    end
    return phases
end

"""
    batch_problems(commit::AbstractString, records::AbstractDict) -> Vector{String}

The batch-end check (A2b W8, W9): one message per member whose provenance record in
`records` (by label) did not record the batch's `commit`, recorded a tree that was not
clean (`dirty` other than `false`) or has no `end_time`, naming the member's label and
each reason. Members are taken in label order. Empty if every member passes.
"""
function batch_problems(commit::AbstractString, records::AbstractDict)
    problems = String[]
    for label in sort!(collect(keys(records)))
        record = records[label]
        reasons = String[]
        recorded = get(record, "commit", nothing)
        recorded == commit || push!(reasons, "commit $(repr(recorded)) is not the batch's commit $(repr(commit))")
        dirty = get(record, "dirty", nothing)
        dirty === false || push!(reasons, "dirty = $(repr(dirty)), not false")
        haskey(record, "end_time") || push!(reasons, "no end_time, so the run did not finish")
        isempty(reasons) || push!(problems, "member $label: $(join(reasons, "; "))")
    end
    return problems
end

"""
    child_julia_cmd(base::Cmd = Base.julia_cmd()) -> Cmd

The Julia command for a child process: `base`, which by default carries this process's
`-C` CPU target and package-image flags, with `--startup-file=no` added unless `base`
already has it.
"""
function child_julia_cmd(base::Cmd = Base.julia_cmd())
    return "--startup-file=no" in base.exec ? base : `$base --startup-file=no`
end

"""
    member_command(member::NamedTuple, repository::AbstractString, root::AbstractString, batch::AbstractString) -> Cmd

The command that runs batch `member`: `child_julia_cmd()` (so the child uses this
process's CPU target and package-image flags, without a startup file) with `--project=<repository>` and
`--threads=<julia_threads>`, then the member's script and config; its environment adds
`OPENBLAS_NUM_THREADS = blas_threads`, `GIT_OPTIONAL_LOCKS = 0` (so that concurrent
`git status` calls take no index lock), `CCAM_RUN_LABEL`, `CCAM_BATCH = batch` and
`RESULTS_ROOT = root`.
"""
function member_command(
        member::NamedTuple, repository::AbstractString, root::AbstractString, batch::AbstractString,
    )
    command = `$(child_julia_cmd()) --project=$repository --threads=$(member.julia_threads) $(member.script) $(member.config)`
    return addenv(command, member_environment(member, root, batch)...)
end

"""
    member_environment(member::NamedTuple, root::AbstractString, batch::AbstractString) -> Vector{Pair{String, String}}

The environment variables the launcher sets for batch `member` (see `member_command`).
"""
function member_environment(member::NamedTuple, root::AbstractString, batch::AbstractString)
    return [
        "OPENBLAS_NUM_THREADS" => string(member.blas_threads), "GIT_OPTIONAL_LOCKS" => "0",
        "CCAM_RUN_LABEL" => member.label, "CCAM_BATCH" => String(batch), "RESULTS_ROOT" => String(root),
    ]
end

"""
    new_log(run::Run, filename::AbstractString) -> String

The path of a log file `filename` in the batch run directory, which must not exist yet,
since run outputs are write-once.
"""
function new_log(run::Run, filename::AbstractString)
    path = joinpath(run.directory, filename)
    ispath(path) && throw(ArgumentError("log file already exists: $(repr(path)); results are write-once"))
    return path
end

"""
    record_time(time::Dates.DateTime) -> String

`time` (UTC) in the provenance's record format, to the millisecond.
"""
record_time(time::Dates.DateTime) = Dates.format(time, CO2CaptureAdsorptionModels.RECORD_TIME_FORMAT)

"""
    run_member(run::Run, member::NamedTuple, phase::Integer, concurrency::Integer, repository::AbstractString, root::AbstractString; timeout::Union{Nothing, Real}) -> Dict{String, Any}

Run batch `member` of `phase` as a child process (`member_command`), with its stdout and
stderr in the write-once logs `<label>.stdout.log` and `<label>.stderr.log` of the batch
run directory, wait for it, append its line to `progress.csv` and return its record:
label, phase, concurrency, script and config (relative to `repository`), replicate,
command, environment, log names, UTC spawn and exit times, exit code and terminating
signal, and `timed_out`. With a `timeout` (s), a member still running that long after
its spawn is sent SIGTERM, and SIGKILL `TIMEOUT_GRACE` s later if it still runs; its
record then has `timed_out = true`, and `timeout_s` holds the timeout (MPC plan W13).
"""
function run_member(
        run::Run, member::NamedTuple, phase::Integer, concurrency::Integer,
        repository::AbstractString, root::AbstractString; timeout::Union{Nothing, Real},
    )
    batch = basename(run.directory)
    command = member_command(member, repository, root, batch)
    stdout_log, stderr_log = "$(member.label).stdout.log", "$(member.label).stderr.log"
    redirected = pipeline(command; stdout = new_log(run, stdout_log), stderr = new_log(run, stderr_log))
    spawn_time = now(UTC)
    process = Base.run(redirected; wait = false)
    timed_out = Ref(false)
    grace = Ref{Union{Nothing, Timer}}(nothing)
    timer = timeout === nothing ? nothing : Timer(timeout) do _
            process_running(process) || return
            timed_out[] = true
            kill(process, Base.SIGTERM)
            grace[] = Timer(TIMEOUT_GRACE) do _
                process_running(process) && kill(process, Base.SIGKILL)
        end
    end
    wait(process)
    timer === nothing || close(timer)
    grace[] === nothing || close(grace[])
    exit_time = now(UTC)
    record = Dict{String, Any}(
        "label" => member.label, "phase" => phase, "concurrency" => concurrency,
        "script" => relpath(member.script, repository), "config" => relpath(member.config, repository),
        "replicate" => member.replicate, "command" => collect(String, command.exec),
        "environment" => Dict{String, Any}(member_environment(member, root, batch)),
        "stdout_log" => stdout_log, "stderr_log" => stderr_log,
        "spawn_time" => record_time(spawn_time), "exit_time" => record_time(exit_time),
        "exitcode" => Int(process.exitcode), "termsignal" => Int(process.termsignal), "timed_out" => timed_out[],
    )
    timeout === nothing || (record["timeout_s"] = Float64(timeout))
    append_output(
        run, PROGRESS_RECORD,
        join((member.label, phase, record["spawn_time"], record["exit_time"], record["exitcode"], record["termsignal"]), ',') * "\n",
    )
    return record
end

"""
    run_phase(run::Run, phase::NamedTuple, index::Integer, repository::AbstractString, root::AbstractString; timeout::Union{Nothing, Real}) -> Vector{Dict{String, Any}}

Run the members of `phase` (number `index`), at most `phase.concurrency` at a time,
each started when a slot frees, in the listed order, each under the member `timeout` (s,
or `nothing`); return their records (`run_member`) in that order once all have exited.
"""
function run_phase(
        run::Run, phase::NamedTuple, index::Integer, repository::AbstractString, root::AbstractString;
        timeout::Union{Nothing, Real},
    )
    slots = Base.Semaphore(phase.concurrency)
    records = Vector{Dict{String, Any}}(undef, length(phase.members))
    @sync for (k, member) in enumerate(phase.members)
        @async Base.acquire(slots) do
            records[k] = run_member(run, member, index, phase.concurrency, repository, root; timeout)
        end
    end
    return records
end

"""
    command_output(command::Cmd) -> String

The standard output and error of `command`, whatever its exit status, ending in a
newline; a note if it cannot be started.
"""
function command_output(command::Cmd)
    output = IOBuffer()
    try
        Base.run(pipeline(ignorestatus(command); stdout = output, stderr = output))
    catch caught
        caught isa Base.IOError || rethrow()
        return "could not run $(command): $(sprint(showerror, caught))\n"
    end
    text = String(take!(output))
    return endswith(text, '\n') ? text : text * "\n"
end

"""
    record_power(run::Run, moment::AbstractString) -> Nothing

On macOS, append to `power.txt` the power source and battery (`pmset -g batt`), the
thermal state (`pmset -g therm`), the power settings with Low Power Mode (`pmset -g`) and
the performance and efficiency core counts (`sysctl hw.perflevel*`), under a line naming
`moment` and the UTC time. Elsewhere nothing is recorded.
"""
function record_power(run::Run, moment::AbstractString)
    Sys.isapple() || return nothing
    commands = (
        `pmset -g batt`, `pmset -g therm`, `pmset -g`,
        `sysctl hw.perflevel0.name hw.perflevel0.physicalcpu hw.perflevel0.logicalcpu hw.perflevel1.name hw.perflevel1.physicalcpu hw.perflevel1.logicalcpu`,
    )
    text = "## $moment $(record_time(now(UTC)))\n" * join(("\$ $(join(command.exec, ' '))\n" * command_output(command) for command in commands))
    append_output(run, POWER_RECORD, text)
    return nothing
end

"""
    keep_awake() -> Union{Base.Process, Nothing}

On macOS, start `caffeinate -i -w <this process>`, which keeps the machine from idle
sleep while this process lives, and return it; elsewhere, or if it cannot be started,
`nothing`.
"""
function keep_awake()
    Sys.isapple() || return nothing
    try
        return Base.run(pipeline(`caffeinate -i -w $(getpid())`; stdout = devnull, stderr = devnull); wait = false)
    catch caught
        caught isa Base.IOError || rethrow()
        @warn "caffeinate could not be started; the machine may sleep during the batch" exception = caught
        return nothing
    end
end

"""
    manifest_sha256(repository::AbstractString) -> String

The SHA-256 of `repository/Manifest.toml`, in hexadecimal.
"""
manifest_sha256(repository::AbstractString) = bytes2hex(open(sha256, joinpath(repository, "Manifest.toml")))

"""
    prepare_repository(run::Run, repository::AbstractString) -> Dict{String, Any}

Run `Pkg.instantiate` and `Pkg.precompile`, both with `workspace = true`, in
`repository`, in a child process with the same package-image flags as the members, with
its output in `prepare.stdout.log` and `prepare.stderr.log`. Return its record: the logs
and the wall time (s). Throws if it fails, or if afterwards the tree is not clean or
`Manifest.toml` changed, naming the repository.
"""
function prepare_repository(run::Run, repository::AbstractString)
    manifest = manifest_sha256(repository)
    code = "using Pkg; Pkg.instantiate(; workspace = true); Pkg.precompile(; workspace = true)"
    command = `$(child_julia_cmd()) --project=$repository -e $code`
    stdout_log, stderr_log = "prepare.stdout.log", "prepare.stderr.log"
    started = time()
    process = Base.run(pipeline(ignorestatus(command); stdout = new_log(run, stdout_log), stderr = new_log(run, stderr_log)))
    wall_s = time() - started
    success(process) || error("preparing $(repr(repository)) failed with exit code $(process.exitcode); see $stderr_log")
    git_dirty(repository) && error("preparing $(repr(repository)) left its tree dirty; no member was started")
    manifest_sha256(repository) == manifest ||
        error("preparing $(repr(repository)) changed its Manifest.toml; no member was started")
    return Dict{String, Any}(
        "command" => collect(String, command.exec), "stdout_log" => stdout_log, "stderr_log" => stderr_log, "wall_s" => wall_s,
    )
end

"""
    member_run_directories(root::AbstractString, batch::AbstractString) -> Dict{String, Vector{String}}

The run directories in `root` whose provenance records the batch name `batch`, by their
recorded `run_label`. A directory whose `provenance.toml` cannot be parsed is skipped.
"""
function member_run_directories(root::AbstractString, batch::AbstractString)
    found = Dict{String, Vector{String}}()
    for directory in readdir(root; join = true)
        path = joinpath(directory, "provenance.toml")
        isfile(path) || continue
        record = try
            TOML.parsefile(path)
        catch caught
            caught isa TOML.ParserError || rethrow()
            continue
        end
        (get(record, "batch", nothing) == batch && get(record, "run_label", nothing) isa AbstractString) || continue
        push!(get!(found, record["run_label"], String[]), directory)
    end
    return found
end

"""
    member_outcome!(record::AbstractDict, directories::AbstractDict) -> Tuple{Union{Dict{String, Any}, Nothing}, Vector{String}}

Add the member's run directory, found in `directories` by its label, to its `record`,
and return its provenance record (or `nothing`) with the problems found: a member killed
at its timeout (`timed_out`), a non-zero exit code or signal, and no run directory or more
than one (`member_directory!`).
"""
function member_outcome!(record::AbstractDict, directories::AbstractDict)
    label = record["label"]
    problems = String[]
    get(record, "timed_out", false) === true &&
        push!(problems, "member $label: timed out after $(record["timeout_s"]) s and was killed")
    (record["exitcode"] == 0 && record["termsignal"] == 0) ||
        push!(problems, "member $label: exit code $(record["exitcode"]), signal $(record["termsignal"])")
    provenance, found = member_directory!(record, directories)
    return provenance, append!(problems, found)
end

"""
    member_directory!(record::AbstractDict, directories::AbstractDict; commit::Union{Nothing, AbstractString} = nothing) -> Tuple{Union{Dict{String, Any}, Nothing}, Vector{String}}

Add the member's run directory, found in `directories` by the `label` of its `record`, to
the record, and return its provenance record with no problem; or, if there is no run
directory or more than one, `nothing` with the problem, naming the member and, if
`commit` is given (`directories` then holds only the run directories at that commit, as
`experiments/array_check.jl` selects them), the commit. Used by the launcher and by
`experiments/array_check.jl`.
"""
function member_directory!(record::AbstractDict, directories::AbstractDict; commit::Union{Nothing, AbstractString} = nothing)
    label = record["label"]
    found = get(directories, label, String[])
    if length(found) == 1
        record["run_directory"] = only(found)
        return TOML.parsefile(joinpath(only(found), "provenance.toml")), String[]
    end
    at = commit === nothing ? "" : "at commit $commit "
    return nothing, ["member $label: $(length(found)) run directories $(at)record its label and the batch, not 1: $(join(found, ", "))"]
end

"""
    main(config_path::AbstractString; repository::AbstractString = package_root(), root::AbstractString = results_root()) -> String

Run the batch config at `config_path` (see the file header) and return its batch run
directory in `root`. The config is checked (`batch_plan`) and a dirty `repository` is
refused, naming it, before anything is written or spawned, as is a `root` inside a linked
worktree when `RESULTS_ROOT` is not set (`check_results_root`); the resolved `root` is
logged before the first phase. The batch run directory is
then made with `start_run` (its provenance records the batch's commit), the repository
is prepared if `prepare = true` (`prepare_repository`), and the phases run in order
(`run_phase`), on macOS under `caffeinate` with the power state recorded at the start,
between phases and at the end. Each member records its run directory through the
provenance keys `run_label` and `batch`.

At the end `batch.toml` holds `commit`, `batch`, `failed`, `problems`, the `prepare`
record if any, and one `[[members]]` table per member, with its run directory. The
batch is failed if a member timed out, exited with a non-zero code or a signal, has not
exactly one run directory, or fails `batch_problems`; each problem names the member. `main` then
returns normally; the command line exits with code 1.
"""
function main(
        config_path::AbstractString;
        repository::AbstractString = package_root(), root::AbstractString = results_root(),
    )
    repository, root = abspath(repository), abspath(root)
    config = TOML.parsefile(config_path)
    phases = batch_plan(config, repository)
    timeout = member_timeout(config)
    git_dirty(repository) && throw(
        ArgumentError(
            "the repository $(repr(repository)) has uncommitted changes or untracked files; " *
                "a batch runs only from a clean tree (A2b W9), so no member was started",
        ),
    )
    check_results_root(root, repository)
    @info "Batch run directories go to the results root $root"
    run = start_run("batch_" * splitext(basename(config_path))[1], config_path; root, repository)
    commit = TOML.parsefile(joinpath(run.directory, "provenance.toml"))["commit"]
    batch = basename(run.directory)
    create_output(run, PROGRESS_RECORD, "label,phase,spawn_time,exit_time,exitcode,termsignal\n")
    Sys.isapple() && create_output(run, POWER_RECORD, "# Power and thermal state of the machine during batch $batch\n")
    members = Dict{String, Any}[]
    prepared = nothing
    awake = keep_awake()
    try
        record_power(run, "start")
        config["prepare"] && (prepared = prepare_repository(run, repository))
        for (k, phase) in enumerate(phases)
            k > 1 && record_power(run, "before phase $k")
            append!(members, run_phase(run, phase, k, repository, root; timeout))
        end
        record_power(run, "end")
    finally
        awake === nothing || kill(awake)
    end

    directories = member_run_directories(root, batch)
    problems = String[]
    records = Dict{String, Any}()
    for member in members
        record, found = member_outcome!(member, directories)
        append!(problems, found)
        record === nothing || (records[member["label"]] = record)
    end
    append!(problems, batch_problems(commit, records))
    failed = !isempty(problems)
    summary = Dict{String, Any}(
        "commit" => commit, "batch" => batch, "failed" => failed, "problems" => problems, "members" => members,
    )
    prepared === nothing || (summary["prepare"] = prepared)
    write_output(run, BATCH_RECORD, sprint(io -> TOML.print(io, summary; sorted = true)))
    finish_run(run)
    failed && @warn "batch $batch failed" problems
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/launch.jl <batch config.toml>")
    directory = main(only(ARGS))
    TOML.parsefile(joinpath(directory, BATCH_RECORD))["failed"] && exit(1)
end
