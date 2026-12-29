# Snapshot of the kept noise run of the UKF gate (docs/plans/mpc-ukf-filter.md, UF32;
# experiments/ukf_noise.jl): the run's P0, measured R_v_rate and R_n with their run ID,
# commit and hashes, as a tracked file that tools/closed_loop_configs.jl reads for the gate
# sets (tools/closed_loop_design_ukf_gate.toml), so that no noise value is typed. Only a
# clean, ended run from a commit on origin/main that excluded the gate's draw is adopted.
#
#     julia --project tools/ukf_gate_noise_snapshot.jl results/<run ID> tools/ukf_gate_noise.toml
using SHA: sha256
using TOML: TOML

"""
    NOISE_KEYS -> Tuple

The top-level entries of a noise run's `noise.toml` that the snapshot copies unchanged.
"""
const NOISE_KEYS = ("source_run", "closed_loop_config", "fig3", "fig3_checked_by_user", "interval_s", "samples")

"""
    file_sha256(path::AbstractString) -> String

The SHA-256 of the bytes of the file at `path`, in hex.
"""
file_sha256(path::AbstractString) = bytes2hex(open(sha256, path))

"""
    check_gate_draw_excluded(config::AbstractDict, runs_csv::AbstractString, run_id::AbstractString) -> Nothing

`ArgumentError` naming the cause if the noise run `run_id` may have sampled the gate's
draw (decision 2 of 27 Dec 2026): its config's `source_run` is not in `[training]
exclude_draws_of`, or its `runs.csv` (at `runs_csv`) marks no run as excluded for that
source run, or marks a run used whose plant is a plant of an excluded run.
"""
function check_gate_draw_excluded(config::AbstractDict, runs_csv::AbstractString, run_id::AbstractString)
    source = config["source_run"]
    source in config["training"]["exclude_draws_of"] ||
        throw(ArgumentError("noise run $run_id: its source_run $source (the gate draw) is not in [training] exclude_draws_of"))
    lines = readlines(runs_csv)
    first(lines) == "run_id,plant,level,used,reason" || throw(ArgumentError("noise run $run_id: runs.csv has the header $(repr(first(lines)))"))
    rows = [split(line, ','; limit = 5) for line in lines[2:end] if !isempty(line)]
    excluded = Set(r[2] for r in rows if r[4] == "false" && occursin("excluded: the mismatch draw of run $source", r[5]))
    isempty(excluded) && throw(ArgumentError("noise run $run_id: runs.csv excludes no run for the gate draw of $source"))
    for r in rows
        r[4] == "true" && r[2] in excluded &&
            throw(ArgumentError("noise run $run_id: runs.csv uses run $(r[1]) of plant $(r[2]), the gate draw's plant"))
    end
    return nothing
end

"""
    main(run_dir::AbstractString, output::AbstractString; repository::AbstractString = dirname(@__DIR__)) -> String

Write to `output` the snapshot of the noise run at `run_dir`: `run_id` (the directory's
name), `noise_toml_sha256`, the run's `commit` and `manifest_sha256`, the entries
`NOISE_KEYS` of its noise.toml unchanged, `closed_loop_config_sha256` and `fig3_sha256`
(the SHA-256 of those files in `repository`), `exclude_draws_of` and `[measurements]` of
its config, and `[noise]` `P0` (its `[P0] blocks`), `R_v_rate` (its `[R_v_rate]
measured`), `R_n` and `R_n_signals` (its `[R_n] values` and `signals`). Refused, with
nothing written, if the run directory or one of its files is missing, its provenance
records a dirty tree, a commit not on origin/main or no end_time, or it may have sampled
the gate draw (`check_gate_draw_excluded`). Returns `output`.
"""
function main(run_dir::AbstractString, output::AbstractString; repository::AbstractString = dirname(@__DIR__))
    dir = abspath(run_dir)
    run_id = basename(rstrip(dir, '/'))
    isdir(dir) || throw(ArgumentError("no run directory $(repr(run_dir)) for the noise run $run_id"))
    for file in ("noise.toml", "provenance.toml", "config.toml", "runs.csv")
        isfile(joinpath(dir, file)) || throw(ArgumentError("noise run $run_id has no $file"))
    end
    provenance = TOML.parsefile(joinpath(dir, "provenance.toml"))
    get(provenance, "dirty", true) === false || throw(ArgumentError("noise run $run_id: its provenance records a dirty tree"))
    get(provenance, "on_origin_main", false) === true || throw(ArgumentError("noise run $run_id: its commit is not on origin/main"))
    haskey(provenance, "end_time") || throw(ArgumentError("noise run $run_id has no end_time in its provenance.toml"))
    config = TOML.parsefile(joinpath(dir, "config.toml"))
    check_gate_draw_excluded(config, joinpath(dir, "runs.csv"), run_id)
    noise_path = joinpath(dir, "noise.toml")
    noise = TOML.parsefile(noise_path)
    snapshot = Dict{String, Any}(
        "run_id" => run_id, "noise_toml_sha256" => file_sha256(noise_path), "commit" => provenance["commit"],
        "manifest_sha256" => provenance["manifest_sha256"], "exclude_draws_of" => config["training"]["exclude_draws_of"],
        "measurements" => config["measurements"],
        "closed_loop_config_sha256" => file_sha256(joinpath(repository, noise["closed_loop_config"])),
        "fig3_sha256" => file_sha256(joinpath(repository, noise["fig3"])),
        "noise" => Dict{String, Any}(
            "P0" => noise["P0"]["blocks"], "R_v_rate" => noise["R_v_rate"]["measured"], "R_n" => noise["R_n"]["values"],
            "R_n_signals" => noise["R_n"]["signals"],
        ),
    )
    for key in NOISE_KEYS
        snapshot[key] = noise[key]
    end
    text = "# Generated by tools/ukf_gate_noise_snapshot.jl from the kept noise run $run_id; do not edit.\n" *
        "# Read by tools/closed_loop_configs.jl for the UKF gate's sets (filter plan UF32).\n" *
        sprint(io -> TOML.print(io, snapshot; sorted = true))
    write(output, text)
    return output
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: julia --project tools/ukf_gate_noise_snapshot.jl <run directory> <output>")
    println(main(ARGS[1], ARGS[2]))
end
