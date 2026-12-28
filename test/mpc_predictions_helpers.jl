# Helpers of test TD16 (test/mpc_predictions.jl) that hold no test sets, shared with the
# boundary-effect tests (test/boundary_effect.jl, BE1-BE7): the source run of TD2's
# nominal smoke run of experiments/mpc_training.jl, the smoke prediction run of
# experiments/mpc_predictions.jl, the session configs and the readers of their outputs.
# MP_RUNS holds the runs built on first use, so that files in the same process reuse them.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(smoke_session_config) || include("haghpanah2013/smoke_helpers.jl")
@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(MP_RUNS)
    const MP_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "mpc_predictions.jl")
    const MP_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "mpc_predictions_smoke.toml")
    const MP_TRAINING_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "mpc_training.jl")
    const MP_TRAINING_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "mpc_training_smoke.toml")
    const MP_TRAINING_MISMATCH = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "mpc_training_mismatch_smoke.toml")
    # The operating departure added to the mismatch smoke config's two isotherm factors for
    # TD16 (f): a test input (the evacuation pressure, which the controller model reads).
    const MP_OPERATING_DEPARTURE = ("P_L", 1.1)
    # The columns of predictions.csv (W19 scoping brief, ready-now list).
    const MP_COLUMNS = [
        "run_id", "cycle", "point", "label", "state_source", "feed_information", "tau_s", "step", "elapsed_s",
        "elapsed_controller_s", "t_ads_s", "P_I_Pa", "y_feed_used", "v_feed_used_m_s", "Pu", "Re", "beta",
    ]
    # The source run and the prediction run, built on first use.
    const MP_RUNS = Dict{String, Any}()
end

"""
    mp_source_run() -> String

The directory of TD2's nominal smoke run of experiments/mpc_training.jl: test/mpc_training.jl's
when that file ran first in this process, else a run of the training smoke config made
here under mktempdir().
"""
function mp_source_run()
    haskey(MP_RUNS, "source") && return MP_RUNS["source"]
    directory = if @isdefined(td_nominal_run)
        Base.invokelatest(td_nominal_run).directory
    else
        sandbox = shared_sandbox(MP_TRAINING_SCRIPT)
        withenv("RESULTS_ROOT" => mktempdir()) do
            Base.invokelatest(sandbox_global(sandbox, :main), smoke_session_config(MP_TRAINING_SMOKE))
        end
    end
    return MP_RUNS["source"] = directory
end

"""
    mp_departure_source_run() -> String

The directory of a run of experiments/mpc_training.jl, made here under mktempdir() on
first use, from a session copy of the mismatch smoke config (two isotherm departures)
with the operating departure `MP_OPERATING_DEPARTURE` added.
"""
function mp_departure_source_run()
    haskey(MP_RUNS, "departure_source") && return MP_RUNS["departure_source"]
    parsed = TOML.parsefile(smoke_session_config(MP_TRAINING_MISMATCH))
    name, factor = MP_OPERATING_DEPARTURE
    parsed["departures"]["operating"] = Dict{String, Any}(name => factor)
    config = joinpath(mktempdir(), basename(MP_TRAINING_MISMATCH))
    open(io -> TOML.print(io, parsed), config, "w")
    sandbox = shared_sandbox(MP_TRAINING_SCRIPT)
    directory = withenv("RESULTS_ROOT" => mktempdir()) do
        Base.invokelatest(sandbox_global(sandbox, :main), config)
    end
    return MP_RUNS["departure_source"] = directory
end

"""
    mp_config(members::AbstractVector{<:AbstractDict}, runs_root::AbstractString, change::Function = identity) -> String

A session copy of the smoke config whose `[inputs]` name a new batch.toml with
`members` and `runs_root`, changed by `change(parsed)` and written into a new temporary
directory.
"""
function mp_config(members::AbstractVector{<:AbstractDict}, runs_root::AbstractString, change::Function = identity)
    directory = mktempdir()
    batch = joinpath(directory, "batch.toml")
    open(io -> TOML.print(io, Dict{String, Any}("members" => members)), batch, "w")
    parsed = TOML.parsefile(smoke_session_config(MP_SMOKE))
    parsed["inputs"]["batch"] = batch
    parsed["inputs"]["runs_root"] = runs_root
    change(parsed)
    path = joinpath(directory, basename(MP_SMOKE))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    mp_config(source::AbstractString, change::Function = identity) -> String

`mp_config` with one member, the run directory `source`, found in its parent directory.
"""
mp_config(source::AbstractString, change::Function = identity) =
    mp_config([Dict{String, Any}("run_directory" => source)], dirname(source), change)

"""
    mp_main(config::AbstractString, root::AbstractString) -> String

The script's `main(config)` in its shared sandbox with `RESULTS_ROOT` set to `root`; the
run directory.
"""
function mp_main(config::AbstractString, root::AbstractString)
    return withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(shared_sandbox(MP_SCRIPT), :main), config)
    end
end

"""
    mp_prediction_run() -> NamedTuple

The smoke run of the predictions on the source run: `(; directory, root, source, config,
before, after)`, with the repository's files before and after it. Run on the first call.
"""
function mp_prediction_run()
    haskey(MP_RUNS, "prediction") && return MP_RUNS["prediction"]
    source = mp_source_run()
    config = mp_config(source)
    root = mktempdir()
    repository = pkgdir(CO2CaptureAdsorptionModels)
    before = smoke_repository_files(repository)
    directory = mp_main(config, root)
    return MP_RUNS["prediction"] = (; directory, root, source, config, before, after = smoke_repository_files(repository))
end

"""
    mp_rows(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path`, each by column name, as text.
"""
function mp_rows(path::AbstractString)
    table = smoke_csv_table(path)
    return [Dict(zip(table.header, row)) for row in table.rows]
end

"""
    mp_samples(source::AbstractString) -> Vector{Dict{String, String}}

The rows of the source run's points.csv with admissible = true and warmup = false.
"""
mp_samples(source::AbstractString) =
    filter(row -> row["admissible"] == "true" && row["warmup"] == "false", mp_rows(joinpath(source, "points.csv")))

"""
    mp_key(row::AbstractDict) -> Tuple{String, String}

The (cycle, point) of a CSV row, as text.
"""
mp_key(row::AbstractDict) = (row["cycle"], row["point"])

"""
    mp_ledger(row::AbstractDict) -> Ledger{Float64}

The ledger of the cycle so far held in the ledger columns of a points.csv row: the moles
`n_<component>_<device>_<step>_mol` (mol), the energies `E_<step>_J` (J) and durations
`duration_<step>_s` (s), read here independently of the scripts.
"""
function mp_ledger(row::AbstractDict)
    n = zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS))
    for (s, step) in enumerate(CYCLE_STEPS), (d, device) in enumerate(PLANT_DEVICES), (i, component) in enumerate(("CO2", "N2"))
        n[i, d, s] = parse(Float64, row["n_$(component)_$(device)_$(step)_mol"])
    end
    E = [parse(Float64, row["E_$(step)_J"]) for step in CYCLE_STEPS]
    duration = [parse(Float64, row["duration_$(step)_s"]) for step in CYCLE_STEPS]
    return Ledger(n, E, duration)
end

"""
    mp_refusal(config::AbstractString) -> NamedTuple

Run the script on `config` in a new results root: `(; error, message, root_entries)`,
the error thrown (or `nothing`), its message and the entries of the root afterwards.
"""
function mp_refusal(config::AbstractString)
    root = mktempdir()
    caught = try
        mp_main(config, root)
        nothing
    catch error
        error
    end
    message = caught === nothing ? "" : sprint(showerror, caught)
    return (; error = caught, message, root_entries = readdir(root))
end

"""
    mp_copy_run(source::AbstractString, change::Function) -> String

A copy of the run directory `source` under a new temporary directory, with the same
basename, after `change(copy)`; its path.
"""
function mp_copy_run(source::AbstractString, change::Function)
    copy = joinpath(mktempdir(), basename(source))
    cp(source, copy)
    change(copy)
    return copy
end
