# Snapshot of a kept decision-timing run (closed-loop plan W21b, Sec. 2.1): the run's
# t_solve.toml with its run ID and SHA-256, as a tracked file that tools/closed_loop_configs.jl
# reads for phase B, so that t_solve is never typed (decision 2 of 2026-12-18). Only a
# clean run from a commit on origin/main is adopted.
#
#     julia --project tools/decision_timing_snapshot.jl results/<run ID> tools/closed_loop_t_solve.toml
using SHA: sha256
using TOML: TOML

"""
    TIMING_KEYS -> Tuple

The entries of a run's `t_solve.toml` that the snapshot requires.
"""
const TIMING_KEYS = ("maximum_decision_s", "t_solve_launch_s", "t_solve_s", "repeats", "discarded")

"""
    main(run_dir::AbstractString, output::AbstractString) -> String

Write to `output` the snapshot of the decision-timing run at `run_dir`: `run_id` (the
directory's name), `t_solve_toml_sha256` and `[timing]`, the entries of its `t_solve.toml`
unchanged. Refused, with nothing written, if the run has no `t_solve.toml` or lacks one of
`TIMING_KEYS`, its provenance records a dirty tree or a commit not on origin/main, or
`t_solve_s` is below `t_solve_launch_s`. Returns `output`.
"""
function main(run_dir::AbstractString, output::AbstractString)
    dir = abspath(run_dir)
    run_id = basename(rstrip(dir, '/'))
    path = joinpath(dir, "t_solve.toml")
    isfile(path) || throw(ArgumentError("no t_solve.toml in the run directory $(repr(run_dir))"))
    provenance_path = joinpath(dir, "provenance.toml")
    isfile(provenance_path) || throw(ArgumentError("no provenance.toml in the run directory $(repr(run_dir))"))
    provenance = TOML.parsefile(provenance_path)
    dirty = get(provenance, "dirty", nothing)
    dirty === false || throw(ArgumentError("the run $run_id records dirty = $(repr(dirty)) in its provenance; only a clean run is adopted"))
    on_main = get(provenance, "on_origin_main", nothing)
    on_main === true ||
        throw(ArgumentError("the run $run_id records on_origin_main = $(repr(on_main)); only a run from origin/main is adopted"))
    timing = TOML.parsefile(path)
    missing_keys = [key for key in TIMING_KEYS if !haskey(timing, key)]
    isempty(missing_keys) || throw(ArgumentError("t_solve.toml of $run_id lacks $(join(missing_keys, ", "))"))
    timing["t_solve_s"] >= timing["t_solve_launch_s"] || throw(
        ArgumentError("t_solve_s = $(timing["t_solve_s"]) s of $run_id is below t_solve_launch_s = $(timing["t_solve_launch_s"]) s"),
    )
    snapshot = Dict{String, Any}("run_id" => run_id, "t_solve_toml_sha256" => bytes2hex(open(sha256, path)), "timing" => timing)
    open(output, "w") do io
        println(io, "# Written by tools/decision_timing_snapshot.jl from results/$run_id/t_solve.toml; do not edit.")
        println(io, "# The closed loop's t_solve (docs/plans/mpc-closed-loop-harness.md, Sec. 2.1, W21b).")
        TOML.print(io, snapshot; sorted = true)
    end
    return output
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: julia --project tools/decision_timing_snapshot.jl results/<run ID> <snapshot.toml>")
    println(main(ARGS...))
end
