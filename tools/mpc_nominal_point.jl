# The nominal point of the MPC launch (docs/plans/mpc-interface-and-training-data.md, Sec.
# 2.14): a tracked snapshot of the kept nominal retune's `nominal.toml`
# (docs/plans/mpc-nominal-retune.md, Sec. 4), so that the config tool and the tests read the
# point without the run directory, which is not in git. The snapshot holds the run ID, the
# SHA-256 of `nominal.toml` and its entries unchanged under `[nominal]`.
#
# Usage:
#     julia --project tools/mpc_nominal_point.jl results/<run ID> tools/mpc_nominal_point.toml
using SHA: sha256
using TOML

# The keys of `nominal.toml`, nominal-retune plan Sec. 4.
const NOMINAL_KEYS = (
    "t_ads_s", "t_ads_factor", "target_purity", "dt_resolution_s", "evaluation", "purity", "recovery", "E_T_J_per_kg",
    "productivity_mol_m3_s", "productivity_basis", "purity_step", "t_ads_below_s", "monotone", "departures",
)

"""
    check_nominal(nominal::AbstractDict, path::AbstractString) -> Nothing

Refuse, with an `ArgumentError` naming `path`, a `nominal.toml` that lacks a key of the
retune plan's Sec. 4, is flagged not monotone (Sec. 3, step 5: reported, not adopted), or
whose `[[departures]]` is not exactly one departure of `operating.t_ads` by `t_ads_factor`.
"""
function check_nominal(nominal::AbstractDict, path::AbstractString)
    missing_keys = [key for key in NOMINAL_KEYS if !haskey(nominal, key)]
    isempty(missing_keys) || throw(ArgumentError("$(repr(path)) lacks the keys $(join(missing_keys, ", ")) (nominal-retune plan Sec. 4)"))
    nominal["monotone"] === true ||
        throw(ArgumentError("$(repr(path)) is flagged monotone = $(nominal["monotone"]): a flagged retune is reported, not adopted (nominal-retune plan Sec. 3)"))
    departures = nominal["departures"]
    (
        departures isa AbstractVector && length(departures) == 1 && only(departures) isa AbstractDict &&
            get(only(departures), "input", nothing) == "operating.t_ads" &&
            get(only(departures), "factor", nothing) === nominal["t_ads_factor"]
    ) || throw(
        ArgumentError(
            "$(repr(path)) must hold exactly one departure, operating.t_ads by t_ads_factor = $(nominal["t_ads_factor"]) (1), got $(repr(departures))"
        )
    )
    return nothing
end

"""
    main(run_dir::AbstractString, output::AbstractString) -> String

Write to `output` the snapshot of the retune run at `run_dir`: `run_id` (the directory's
name), `nominal_toml_sha256` and `[nominal]`, the entries of its `nominal.toml` unchanged.
Refused, with nothing written, if the run has no `nominal.toml`, its provenance records a
dirty tree, or `check_nominal` refuses it. Returns `output`.
"""
function main(run_dir::AbstractString, output::AbstractString)
    dir = abspath(run_dir)
    run_id = basename(rstrip(dir, '/'))
    path = joinpath(dir, "nominal.toml")
    isfile(path) || throw(ArgumentError("no nominal.toml in the run directory $(repr(run_dir))"))
    provenance_path = joinpath(dir, "provenance.toml")
    isfile(provenance_path) || throw(ArgumentError("no provenance.toml in the run directory $(repr(run_dir))"))
    dirty = get(TOML.parsefile(provenance_path), "dirty", nothing)
    dirty === false || throw(ArgumentError("the run $run_id records dirty = $(repr(dirty)) in its provenance; only a clean run is adopted"))
    nominal = TOML.parsefile(path)
    check_nominal(nominal, path)
    snapshot = Dict{String, Any}("run_id" => run_id, "nominal_toml_sha256" => bytes2hex(open(sha256, path)), "nominal" => nominal)
    open(output, "w") do io
        println(io, "# Written by tools/mpc_nominal_point.jl from results/$run_id/nominal.toml; do not edit.")
        println(io, "# The nominal point of the MPC launch (docs/plans/mpc-interface-and-training-data.md, Sec. 2.14).")
        TOML.print(io, snapshot; sorted = true)
    end
    return output
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: julia --project tools/mpc_nominal_point.jl results/<run ID> <snapshot.toml>")
    println(main(ARGS...))
end
