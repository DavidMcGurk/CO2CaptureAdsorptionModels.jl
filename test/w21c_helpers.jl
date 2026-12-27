# Helpers of the W21c tests CL47-CL53 (docs/plans/mpc-closed-loop-harness.md, Sec. 3
# "W21c interfaces" and Sec. 4). Holds no test sets. Every fabricated run, batch and
# snapshot is built under mktempdir(); nothing is written in the repository.
using CO2CaptureAdsorptionModels
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(W21C_LAUNCH_SCRIPT)
    const W21C_LAUNCH_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "launch.jl")
end

"""
    w21c_launch(batch_config::AbstractString, root::AbstractString) -> String

Run the committed batch config at `batch_config` into the results root `root` with the
launcher's own functions, and return the batch run directory: `batch_plan`, `start_run`,
`run_phase` per phase (each member a child process, as the launcher starts it),
`member_run_directories` and `member_outcome!`, then `batch.toml` written as the
launcher's `main` writes it. Unlike `main`, it has no clean-tree gate and no
`batch_problems`, since the Stop hook runs the fast tier exactly when the tree has
changes (CL53; item 2 of Sec. 3 "Not as approved, or open"); members started from a dirty
tree record `dirty = true`. `prepare` is not run, and the power record and `caffeinate`
are left out. The member configs must be tracked (or staged) by git.
"""
function w21c_launch(batch_config::AbstractString, root::AbstractString)
    launcher = shared_sandbox(W21C_LAUNCH_SCRIPT)
    repository = pkgdir(CO2CaptureAdsorptionModels)
    root = abspath(root)
    config = TOML.parsefile(batch_config)
    phases = call_sandbox(launcher, :batch_plan, config, repository)
    timeout = call_sandbox(launcher, :member_timeout, config)
    call_sandbox(launcher, :check_results_root, root, repository)
    run = start_run("batch_" * splitext(basename(batch_config))[1], batch_config; root, repository)
    commit = TOML.parsefile(joinpath(run.directory, "provenance.toml"))["commit"]
    batch = basename(run.directory)
    create_output(run, sandbox_global(launcher, :PROGRESS_RECORD), "label,phase,spawn_time,exit_time,exitcode,termsignal\n")
    members = Dict{String, Any}[]
    for (k, phase) in enumerate(phases)
        records = Base.invokelatest(sandbox_global(launcher, :run_phase), run, phase, k, repository, root; timeout)
        append!(members, records)
    end
    directories = call_sandbox(launcher, :member_run_directories, root, batch)
    problems = String[]
    for member in members
        _, found = call_sandbox(launcher, :member_outcome!, member, directories)
        append!(problems, found)
    end
    summary = Dict{String, Any}(
        "commit" => commit, "batch" => batch, "failed" => !isempty(problems), "problems" => problems, "members" => members,
    )
    write_output(run, sandbox_global(launcher, :BATCH_RECORD), sprint(io -> TOML.print(io, summary; sorted = true)))
    finish_run(run)
    return run.directory
end

"""
    w21c_fields(line::AbstractString) -> Vector{String}

The fields of one CSV line, commas inside double quotes kept, the quotes removed and a
doubled quote read as one.
"""
function w21c_fields(line::AbstractString)
    fields, current, inside, previous_quote = String[], Char[], false, false
    for c in line
        if inside
            if c == '"'
                inside, previous_quote = false, true
            else
                push!(current, c)
            end
        elseif c == '"'
            previous_quote && push!(current, '"')
            inside, previous_quote = true, false
        elseif c == ','
            push!(fields, String(current))
            current, previous_quote = Char[], false
        else
            push!(current, c)
            previous_quote = false
        end
    end
    push!(fields, String(current))
    return fields
end

"""
    w21c_rows(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path`, each by column name, as text (quote-aware,
`w21c_fields`).
"""
function w21c_rows(path::AbstractString)
    lines = filter(!isempty, readlines(path))
    header = w21c_fields(first(lines))
    return [Dict(zip(header, w21c_fields(line))) for line in lines[2:end]]
end

"""
    w21c_batch(root::AbstractString, members::AbstractVector{<:NamedTuple}) -> String

A fabricated launcher batch in the results root `root`, from hand rows (CL52), and its
batch run ID. Each member has `label` (the launcher's `<stem>-r1`), `config` (written as
its config.toml) and `tables` (file name => (header, rows), each row a dict by column; a
column a row lacks is written "0", the `reason` column in double quotes, as
experiments/closed_loop.jl writes it); optionally `finished` (default true: an `end_time`
in its provenance) and `exitcode` (default 0). Each member's run directory
`closed_loop_<label>_<batch>` records `batch` and `run_label` in its provenance (clean,
on origin/main), as a launched member does; the batch's directory holds its provenance and
`batch.toml` with one `[[members]]` table per member, its `run_directory` absolute.
"""
function w21c_batch(root::AbstractString, members::AbstractVector{<:NamedTuple})
    root = abspath(mkpath(root))
    batch = "batch_closed_loop_w21c_" * lpad(count(startswith("batch_closed_loop_w21c_"), readdir(root)) + 1, 3, '0')
    provenance = (label::Union{Nothing, AbstractString}, seed::Integer, finished::Bool) -> begin
        record = Dict{String, Any}(
            "start_time" => "2026-12-29T22:00:00.000Z", "seed" => seed, "commit" => "0"^40, "dirty" => false,
            "on_origin_main" => true, "hostname" => "synthetic", "maxrss_bytes" => 2^30,
        )
        finished && (record["end_time"] = "2026-12-30T06:00:00.000Z")
        if label !== nothing
            record["batch"], record["run_label"] = batch, label
        end
        record
    end
    records = Dict{String, Any}[]
    for member in members
        directory = mkpath(joinpath(root, "closed_loop_$(member.label)_$batch"))
        open(io -> TOML.print(io, member.config), joinpath(directory, "config.toml"), "w")
        record = provenance(member.label, member.config["seed"], get(member, :finished, true))
        open(io -> TOML.print(io, record), joinpath(directory, "provenance.toml"), "w")
        for (file, (header, rows)) in member.tables
            open(joinpath(directory, file), "w") do io
                println(io, join(header, ','))
                for row in rows
                    cells = [
                        name == "reason" ? "\"" * replace(string(get(row, name, "")), "\"" => "\"\"") * "\"" : string(get(row, name, "0"))
                            for name in header
                    ]
                    println(io, join(cells, ','))
                end
            end
        end
        stem = replace(member.label, r"-r\d+$" => "")
        push!(
            records, Dict{String, Any}(
                "label" => member.label, "phase" => 1, "concurrency" => 1, "script" => "experiments/closed_loop.jl",
                "config" => "experiments/configs/closed_loop/w21c/$stem.toml", "replicate" => 1,
                "exitcode" => get(member, :exitcode, 0), "termsignal" => 0, "timed_out" => false, "run_directory" => directory,
                "spawn_time" => "2026-12-29T22:00:00.000Z", "exit_time" => "2026-12-30T06:00:00.000Z",
            ),
        )
    end
    directory = mkpath(joinpath(root, batch))
    open(io -> TOML.print(io, provenance(nothing, 1, true)), joinpath(directory, "provenance.toml"), "w")
    summary = Dict{String, Any}("commit" => "0"^40, "batch" => batch, "failed" => false, "problems" => String[], "members" => records)
    open(io -> TOML.print(io, summary; sorted = true), joinpath(directory, "batch.toml"), "w")
    return batch
end

"""
    w21c_snapshot(path::AbstractString, entries::AbstractDict) -> String

A hand January snapshot at `path`, in the form tools/decision_timing_snapshot.jl writes:
`run_id` (the file's name without `.toml`), a placeholder `t_solve_toml_sha256` and
`[timing]` = `entries` (a report's t_solve.toml). Returns `path`.
"""
function w21c_snapshot(path::AbstractString, entries::AbstractDict)
    snapshot = Dict{String, Any}("run_id" => splitext(basename(path))[1], "t_solve_toml_sha256" => "0"^64, "timing" => entries)
    open(path, "w") do io
        println(io, "# A hand snapshot of a W21c report's t_solve.toml (test fixture, written under mktempdir()).")
        TOML.print(io, snapshot; sorted = true)
    end
    return path
end

if !@isdefined(W21C_CLOSED_LOOP_SCRIPT)
    const W21C_CLOSED_LOOP_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "closed_loop.jl")
    const W21C_REPORT_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "closed_loop_report.jl")
    const W21C_REPORT_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "closed_loop_report_smoke.toml")
end

"""
    w21c_config(change::Function; base::AbstractString) -> String

A copy of the config at `base` changed by `change(parsed)`, in a new temporary directory
under the same file name. `[execution] julia_threads` is set to this process's thread
count first, where the config has an `[execution]` table.
"""
function w21c_config(change::Function; base::AbstractString)
    parsed = TOML.parsefile(base)
    haskey(parsed, "execution") && (parsed["execution"]["julia_threads"] = Threads.nthreads())
    change(parsed)
    path = joinpath(mktempdir(), basename(base))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    w21c_run(config::AbstractString, root::AbstractString) -> String

experiments/closed_loop.jl's `main(config)` in the shared sandbox with `RESULTS_ROOT` set
to `root`; the run directory.
"""
function w21c_run(config::AbstractString, root::AbstractString)
    return withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(shared_sandbox(W21C_CLOSED_LOOP_SCRIPT), :main), config)
    end
end

"""
    w21c_criteria(run_directory::AbstractString) -> Vector{UInt8}

The bytes of `criteria.csv` of experiments/closed_loop_report.jl on W29's smoke config
(closed_loop_report_smoke.toml), with the closed-loop run at `run_directory` copied into a
new temporary results root under the directory name the config gives, as CL21 does.
"""
function w21c_criteria(run_directory::AbstractString)
    repository = pkgdir(CO2CaptureAdsorptionModels)
    config = w21c_config((parsed::AbstractDict) -> nothing; base = W21C_REPORT_SMOKE)
    root = mktempdir()
    cp(run_directory, joinpath(root, only(run["directory"] for run in TOML.parsefile(config)["runs"])))
    main = sandbox_global(shared_sandbox(W21C_REPORT_SCRIPT), :main)
    directory = Base.invokelatest(main, config; root, repository)
    return read(joinpath(directory, "criteria.csv"))
end

"""
    w21c_delay_table(; c_0::Real, c_r::Real = 0, c_N::Real = 0, workers::Integer = 1, t_solve_launch::Real = 2) -> Dict{String, Any}

A `[delay_model]` config table of form "rounds" (Sec. 3, W37): `c_0` (s), `c_r` (s per
round), `c_c = 0`, `c_N` (s per s of span), `workers`, `t_solve_launch` (s), no `t_GP` or
`t_U` (not counted), and a test `source`. Coefficients are written as Float64.
"""
function w21c_delay_table(; c_0::Real, c_r::Real = 0, c_N::Real = 0, workers::Integer = 1, t_solve_launch::Real = 2)
    return Dict{String, Any}(
        "form" => "rounds", "c_0" => Float64(c_0), "c_r" => Float64(c_r), "c_c" => 0.0, "c_N" => Float64(c_N),
        "workers" => Int(workers), "t_solve_launch" => Float64(t_solve_launch), "source" => "test table (CL50)",
    )
end
