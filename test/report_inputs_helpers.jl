# Fixtures of the report-input tests (test/report_inputs.jl), shared with the tests of the
# PR 2 reports that read their runs through experiments/common/report_inputs.jl:
# fabricated batch.toml files of both schemas (experiments/array_check.jl and
# experiments/launch.jl) and run directories with provenance.toml, performance.csv and
# css.csv, all written under a directory the caller makes with mktempdir().
# Holds no test sets.
using TOML

"""
    ri_write_toml(path::AbstractString, record::AbstractDict) -> String

Write `record` as TOML with sorted keys to `path`, making its directory, and return `path`.
"""
function ri_write_toml(path::AbstractString, record::AbstractDict)
    mkpath(dirname(path))
    open(io -> TOML.print(io, record; sorted = true), path, "w")
    return path
end

"""
    ri_provenance(label::AbstractString; commit::AbstractString, dirty::Bool = false, batch::AbstractString = "", end_time::Union{AbstractString, Nothing} = "2026-12-18T16:55:30.432Z", on_origin_main::Bool = true) -> Dict{String, Any}

A provenance record as src/runs.jl writes one, with the fields the report-input checks
read: `run_label`, `commit`, `dirty`, `on_origin_main`, `batch` (left out when empty) and
`end_time` (left out when `nothing`, a run that did not finish).
"""
function ri_provenance(
        label::AbstractString; commit::AbstractString, dirty::Bool = false, batch::AbstractString = "",
        end_time::Union{AbstractString, Nothing} = "2026-12-18T16:55:30.432Z", on_origin_main::Bool = true,
    )
    record = Dict{String, Any}(
        "run_label" => label, "commit" => commit, "dirty" => dirty, "on_origin_main" => on_origin_main,
        "start_time" => "2026-12-18T16:42:03.052Z", "seed" => 1,
    )
    isempty(batch) || (record["batch"] = batch)
    end_time === nothing || (record["end_time"] = end_time)
    return record
end

"""
    ri_run(root::AbstractString, run_id::AbstractString, provenance::AbstractDict) -> String

Make the run directory `root/run_id` with its `provenance.toml` and return its path.
"""
function ri_run(root::AbstractString, run_id::AbstractString, provenance::AbstractDict)
    directory = joinpath(root, run_id)
    ri_write_toml(joinpath(directory, "provenance.toml"), provenance)
    return directory
end

"""
    ri_array_check(root::AbstractString, check_id::AbstractString, members::AbstractVector; commit::AbstractString, batch::AbstractString = "array_test", failed::Bool = false, problems::AbstractVector = String[], resubmit::AbstractVector = Int[]) -> String

Write `root/check_id/batch.toml` in the schema of experiments/array_check.jl, with one
`[[members]]` table per entry of `members` (each a `Dict` of member keys; `index` is set
from the position when absent), and return its path.
"""
function ri_array_check(
        root::AbstractString, check_id::AbstractString, members::AbstractVector;
        commit::AbstractString, batch::AbstractString = "array_test", failed::Bool = false,
        problems::AbstractVector = String[], resubmit::AbstractVector = Int[],
    )
    tables = [merge(Dict{String, Any}("index" => k, "replicate" => 1), m) for (k, m) in enumerate(members)]
    record = Dict{String, Any}(
        "batch" => batch, "commit" => commit, "failed" => failed, "problems" => problems,
        "resubmit" => resubmit, "members" => tables,
    )
    return ri_write_toml(joinpath(root, check_id, "batch.toml"), record)
end

"""
    ri_array_member(label::AbstractString, run_id::AbstractString; commit::AbstractString, dirty::Bool = false, end_time::AbstractString = "2026-12-18T16:55:30.432Z", on_origin_main::Bool = true) -> Dict{String, Any}

A member table of an array check's batch.toml, its `run_directory` a cluster path whose
basename is `run_id`.
"""
function ri_array_member(
        label::AbstractString, run_id::AbstractString; commit::AbstractString, dirty::Bool = false,
        end_time::AbstractString = "2026-12-18T16:55:30.432Z", on_origin_main::Bool = true,
    )
    return Dict{String, Any}(
        "label" => label, "run_directory" => "/home/someone/ccam-results/$run_id", "commit" => commit,
        "dirty" => dirty, "end_time" => end_time, "on_origin_main" => on_origin_main,
        "script" => "experiments/css_cycle.jl", "config" => "experiments/configs/test.toml",
    )
end

"""
    ri_launcher_batch(root::AbstractString, batch_id::AbstractString, members::AbstractVector; commit::AbstractString, failed::Bool = false, problems::AbstractVector = String[]) -> String

Write `root/batch_id/batch.toml` in the schema of experiments/launch.jl (no `resubmit`),
with one `[[members]]` table per entry of `members`, and return its path.
"""
function ri_launcher_batch(
        root::AbstractString, batch_id::AbstractString, members::AbstractVector;
        commit::AbstractString, failed::Bool = false, problems::AbstractVector = String[],
    )
    record = Dict{String, Any}(
        "batch" => batch_id, "commit" => commit, "failed" => failed, "problems" => problems,
        "members" => [Dict{String, Any}(m) for m in members],
    )
    return ri_write_toml(joinpath(root, batch_id, "batch.toml"), record)
end

"""
    ri_launcher_member(label::AbstractString, run_id::AbstractString; exitcode::Integer = 0, termsignal::Integer = 0, timed_out::Bool = false) -> Dict{String, Any}

A member table of a launcher batch.toml, its `run_directory` a local absolute path whose
basename is `run_id`.
"""
function ri_launcher_member(
        label::AbstractString, run_id::AbstractString; exitcode::Integer = 0, termsignal::Integer = 0,
        timed_out::Bool = false,
    )
    return Dict{String, Any}(
        "label" => label, "run_directory" => "/Users/someone/results/$run_id", "exitcode" => exitcode,
        "termsignal" => termsignal, "timed_out" => timed_out, "phase" => 1, "replicate" => 1,
    )
end

"""
    ri_newton_files(directory::AbstractString, cycles::AbstractVector{<:Integer}, purities::AbstractVector{<:Real}, frozen::AbstractString; prefix::AbstractString = "", steady_rows::Integer = 1) -> Nothing

Write a Newton route's `<prefix>performance.csv` (columns `cycle`, `purity`,
`E_T_J_per_kg`; one row per entry of `cycles` with that purity and E_T = 1000 times it)
and `<prefix>css.csv` (columns as experiments/common/newton_route.jl's `CSS_HEADER`, with
a `history` row and `steady_rows` rows of phase `steady` whose `frozen` field is `frozen`)
into `directory`.
"""
function ri_newton_files(
        directory::AbstractString, cycles::AbstractVector{<:Integer}, purities::AbstractVector{<:Real},
        frozen::AbstractString; prefix::AbstractString = "", steady_rows::Integer = 1,
    )
    mkpath(directory)
    performance = "cycle,purity,E_T_J_per_kg\n" *
        join(["$c,$(repr(Float64(x))),$(repr(1000 * Float64(x)))\n" for (c, x) in zip(cycles, purities)])
    write(joinpath(directory, prefix * "performance.csv"), performance)
    css = "phase,index,cycle,cycle_change,ministeps,report_steps,converged,iterations,frozen,fallback\n" *
        "history,1,,0.5,,,,,,\n" * join(fill("steady,,0,1.0e-10,100,100,true,7,$frozen,none\n", steady_rows))
    write(joinpath(directory, prefix * "css.csv"), css)
    return nothing
end
