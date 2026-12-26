# Snapshot of a kept decision-timing run (closed-loop plan W21b, Sec. 2.1): the run's
# t_solve.toml with its run ID and SHA-256, as a tracked file that tools/closed_loop_configs.jl
# reads for phase B, so that t_solve is never typed (decision 2 of 2026-12-18). Only a
# clean run from a commit on origin/main is adopted. A W21c report's t_solve.toml (`kind =
# "w21c"`, experiments/decision_timing_report.jl, W39) is snapshot the same way, into
# tools/closed_loop_t_solve_january.toml, which tools/closed_loop_configs.jl reads for
# January's configs; it may hold no t_solve_s (no target met), and is copied anyway.
#
#     julia --project tools/decision_timing_snapshot.jl results/<run ID> tools/closed_loop_t_solve.toml
#     julia --project tools/decision_timing_snapshot.jl results/<report run ID> tools/closed_loop_t_solve_january.toml
using SHA: sha256
using TOML: TOML

"""
    TIMING_KEYS -> Tuple

The entries of a run's `t_solve.toml` that the snapshot requires.
"""
const TIMING_KEYS = ("maximum_decision_s", "t_solve_launch_s", "t_solve_s", "repeats", "discarded")

"""
    W21C_KEYS -> Tuple

The entries that a W21c report's `t_solve.toml` (`kind = "w21c"`) always holds and the
snapshot requires (closed-loop plan Sec. 3, W39); `t_solve_s` is optional.
"""
const W21C_KEYS = (
    "kind", "mode", "batch", "target_s", "margin_s", "fallback_target_s", "fallback_margin_s", "t_solve_launch_s",
    "t_solve_measured_s", "cl12", "fallback_evaluated", "labels", "delay_model_admissible", "delay_model_status",
    "configurations",
)

"""
    JANUARY_SNAPSHOT -> String

The file name of the January snapshot, the only one a W21c report is written to, and one
W21b's run is never written to (phase B reads W21b's snapshot, January's configs this one).
"""
const JANUARY_SNAPSHOT = "closed_loop_t_solve_january.toml"

"""
    main(run_dir::AbstractString, output::AbstractString) -> String

Write to `output` the snapshot of the decision-timing run at `run_dir`: `run_id` (the
directory's name), `t_solve_toml_sha256` and `[timing]`, the entries of its `t_solve.toml`
unchanged. Refused, with nothing written, if the run has no `t_solve.toml` or lacks one of
`TIMING_KEYS` (`W21C_KEYS` for a W21c report, `kind = "w21c"`, whose `t_solve_s` is
optional), its provenance records a dirty tree or a commit not on origin/main, or
`t_solve_s`, where present, is below `t_solve_launch_s`, or if a W21c report's output is
not named `JANUARY_SNAPSHOT` or a W21b run's is. Returns `output`.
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
    w21c = get(timing, "kind", nothing) == "w21c"
    (basename(output) == JANUARY_SNAPSHOT) == w21c || throw(
        ArgumentError(
            w21c ? "the W21c report $run_id is snapshot only to $JANUARY_SNAPSHOT, not to $(repr(output))" :
                "the W21b run $run_id is not snapshot to $JANUARY_SNAPSHOT, January's W21c snapshot",
        ),
    )
    missing_keys = [key for key in (w21c ? W21C_KEYS : TIMING_KEYS) if !haskey(timing, key)]
    isempty(missing_keys) || throw(ArgumentError("t_solve.toml of $run_id lacks $(join(missing_keys, ", "))"))
    (!haskey(timing, "t_solve_s") || timing["t_solve_s"] >= timing["t_solve_launch_s"]) || throw(
        ArgumentError("t_solve_s = $(timing["t_solve_s"]) s of $run_id is below t_solve_launch_s = $(timing["t_solve_launch_s"]) s"),
    )
    snapshot = Dict{String, Any}("run_id" => run_id, "t_solve_toml_sha256" => bytes2hex(open(sha256, path)), "timing" => timing)
    open(output, "w") do io
        println(io, "# Written by tools/decision_timing_snapshot.jl from results/$run_id/t_solve.toml; do not edit.")
        println(io, "# The closed loop's t_solve (docs/plans/mpc-closed-loop-harness.md, Sec. 2.1, $(w21c ? "W21c" : "W21b")).")
        TOML.print(io, snapshot; sorted = true)
    end
    return output
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: julia --project tools/decision_timing_snapshot.jl results/<run ID> <snapshot.toml>")
    println(main(ARGS...))
end
