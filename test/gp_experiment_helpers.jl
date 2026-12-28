# Fixture launches and smoke-run helpers of the GP experiment tests (test/gp_models.jl,
# test/gp_evaluate.jl, test/gp_learning_curve.jl). Holds no test sets.
using CO2CaptureAdsorptionModels
using TOML

@isdefined(gp_point_row) || include("gp_helpers.jl")

"""
    gm_fixture(parent::AbstractString) -> Dict{String, String}

A fixture launch for the experiments' smoke runs under `parent`: 4 runs of 12 cycles (2
warm-up), 2 fitting, 1 validation and 1 test, y_feed varying by cycle and point; returns
the paths of the batch, run list, runs root and split.
"""
function gm_fixture(parent::AbstractString)
    runs_root = mkpath(joinpath(parent, "runs"))
    stems = ["mpc_train_fx_training_r1", "mpc_train_fx_training_r2", "mpc_train_fx_training_r3", "mpc_train_fx_test_r1"]
    entries = [gp_run_entry(st, occursin("test", st) ? "test" : "training", "nominal", "feedback") for st in stems]
    list = write_gp_run_list(joinpath(parent, "run_list.toml"), entries)
    members = Tuple{String, String}[]
    for (j, st) in enumerate(stems)
        name = "mpc_training_$(j)_1ec2d8c"
        y = (c, p) -> 0.13 + 0.001 * c + 0.0005 * p + 0.0003 * j
        write_gp_run(runs_root, name, "$st-r1", gp_standard_points(12, 2; y_feed = y))
        push!(members, ("$st-r1", name))
    end
    batch = write_gp_batch(joinpath(parent, "batch.toml"), members)
    split = joinpath(parent, "split.toml")
    open(io -> TOML.print(io, Dict("fitting" => stems[1:2], "validation" => [stems[3]], "test" => [stems[4]])), split, "w")
    return Dict("batch" => batch, "run_list" => list, "runs_root" => runs_root, "split" => split)
end

"""
    lc_fixture(parent::AbstractString) -> Dict{String, String}

A fixture launch for the learning-curve tests under `parent`: 12 cycles per run (2
warm-up), 5 admissible points per cycle. Training runs: nominal r1 (fitting) and r2
(validation); mild1 r3, r4 (fitting) and r5 (validation); severe1 r6 (fitting) and r7
(validation). Test runs: nominal r8; mild1 r9 (y_feed 0.115, 0.12, 0.125, 0.13, 0.135 at
points 1-5) and r10 (0.14, 0.145, 0.15, 0.155, 0.16); severe1 r11 (0.130-0.134). Run IDs
are `mpc_training_<r>_1ec2d8c`. Returns the
paths of the batch, run list, runs root and split.
"""
function lc_fixture(parent::AbstractString)
    runs_root = mkpath(joinpath(parent, "runs"))
    training = [
        ("r1", "nominal", "fitting"), ("r2", "nominal", "validation"), ("r3", "mild1", "fitting"), ("r4", "mild1", "fitting"),
        ("r5", "mild1", "validation"), ("r6", "severe1", "fitting"), ("r7", "severe1", "validation"),
    ]
    test_feed = Dict(
        "r8" => fill(0.14, 5), "r9" => [0.115, 0.12, 0.125, 0.13, 0.135], "r10" => [0.14, 0.145, 0.15, 0.155, 0.16],
        "r11" => [0.13, 0.131, 0.132, 0.133, 0.134],
    )
    test = [("r8", "nominal"), ("r9", "mild1"), ("r10", "mild1"), ("r11", "severe1")]
    stem = (name::AbstractString, class::AbstractString) -> "mpc_train_fx_$(class)_$(name)"
    entries = vcat(
        [gp_run_entry(stem(r, "training"), "training", plant, "feedback") for (r, plant, _) in training],
        [gp_run_entry(stem(r, "test"), "test", plant, "feedback") for (r, plant) in test],
    )
    list = write_gp_run_list(joinpath(parent, "run_list.toml"), entries)
    members = Tuple{String, String}[]
    for (j, (r, _, _)) in enumerate(training)
        name = "mpc_training_$(r)_1ec2d8c"
        y = (c, p) -> 0.13 + 0.001 * c + 0.0005 * p + 0.0003 * j
        write_gp_run(runs_root, name, "$(stem(r, "training"))-r1", gp_standard_points(12, 2; y_feed = y))
        push!(members, ("$(stem(r, "training"))-r1", name))
    end
    for (r, _) in test
        name = "mpc_training_$(r)_1ec2d8c"
        y = (c, p) -> p <= 5 ? test_feed[r][p] : 0.14
        write_gp_run(runs_root, name, "$(stem(r, "test"))-r1", gp_standard_points(12, 2; y_feed = y))
        push!(members, ("$(stem(r, "test"))-r1", name))
    end
    batch = write_gp_batch(joinpath(parent, "batch.toml"), members)
    split = joinpath(parent, "split.toml")
    sets = Dict(
        "fitting" => [stem(r, "training") for (r, _, s) in training if s == "fitting"],
        "validation" => [stem(r, "training") for (r, _, s) in training if s == "validation"],
        "test" => [stem(r, "test") for (r, _) in test],
    )
    open(io -> TOML.print(io, sets), split, "w")
    return Dict("batch" => batch, "run_list" => list, "runs_root" => runs_root, "split" => split)
end

"""
    gm_smoke(script::AbstractString, config_name::AbstractString, parent::AbstractString; fixture::Function = gm_fixture, change::Function = identity) -> String

Run the experiment `script` with its committed smoke config `config_name`, changed by
`change(config)` and with the paths of `fixture(parent)` substituted, results under
`parent`; returns the run directory.
"""
function gm_smoke(script::AbstractString, config_name::AbstractString, parent::AbstractString; fixture::Function = gm_fixture, change::Function = identity)
    root = pkgdir(CO2CaptureAdsorptionModels)
    config = TOML.parsefile(joinpath(root, "experiments", "configs", "gp", config_name))
    change(config)
    merge!(config["inputs"], fixture(parent))
    path = joinpath(parent, config_name)
    open(io -> TOML.print(io, config), path, "w")
    sandbox = Module(gensym(:gm_smoke))
    Base.include(sandbox, joinpath(root, "experiments", script))
    main = Base.invokelatest(getglobal, sandbox, :main)
    return Base.invokelatest(main, path; root = mkpath(joinpath(parent, "results")))
end

# The columns of a W19 predictions.csv (experiments/mpc_predictions.jl); the fixtures fill
# those that read_physics does not read with placeholders.
const PB_W19_HEADER = [
    "run_id", "cycle", "point", "label", "state_source", "feed_information", "tau_s", "step", "elapsed_s",
    "elapsed_controller_s", "t_ads_s", "P_I_Pa", "y_feed_used", "v_feed_used_m_s", "Pu", "Re", "beta",
]

"""
    pb_w19_run(runs_root::AbstractString, name::AbstractString, rows::AbstractVector; config::AbstractString = <W19 pilot member config>, change::Function = identity, state_source::AbstractString = "full_state", end_time::Bool = true, predictions::Bool = true) -> String

A W19 run directory `name` under `runs_root` in the layout experiments/mpc_predictions.jl
writes: predictions.csv (one line per element of `rows`, each with `run_id`, `cycle`,
`point`, `Pu`, `Re`, `beta`, written with `string`; left out if `predictions = false`),
config.toml (the mpc_predictions config at `config`, its `state_source` set and then
`change(config)`), provenance.toml (dirty = false, on_origin_main = true, state_source,
an end_time unless `end_time = false`) and sources.toml (one [[runs]] table per run ID of
`rows`). Returns the directory.
"""
function pb_w19_run(
        runs_root::AbstractString, name::AbstractString, rows::AbstractVector;
        config::AbstractString = joinpath(
            pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "mpc_predictions", "pilot",
            "mpc_predictions_pilot_mpc_train_launch_test_r1-r1.toml",
        ),
        change::Function = identity, state_source::AbstractString = "full_state", end_time::Bool = true, predictions::Bool = true,
    )
    directory = mkpath(joinpath(runs_root, name))
    if predictions
        lines = [join(PB_W19_HEADER, ",")]
        for r in rows
            push!(
                lines, join(
                    [
                        r.run_id, r.cycle, r.point, "ads_start", state_source, "held", "0.0", "ads", "0.0", "0.0", "60.0", "50000.0",
                        "0.15", "0.14", string(r.Pu), string(r.Re), string(r.beta),
                    ], ",",
                ),
            )
        end
        write(joinpath(directory, "predictions.csv"), join(lines, "\n") * "\n")
    end
    parsed = TOML.parsefile(config)
    parsed["state_source"] = state_source
    change(parsed)
    open(io -> TOML.print(io, parsed), joinpath(directory, "config.toml"), "w")
    provenance = Dict{String, Any}("dirty" => false, "on_origin_main" => true, "state_source" => state_source, "commit" => "3504ad6")
    end_time && (provenance["end_time"] = "2026-12-28T12:00:00.000Z")
    open(io -> TOML.print(io, provenance), joinpath(directory, "provenance.toml"), "w")
    sources = [Dict{String, Any}("run_id" => id, "directory" => "/cluster/results/$id") for id in unique(r.run_id for r in rows)]
    open(io -> TOML.print(io, Dict("runs" => sources)), joinpath(directory, "sources.toml"), "w")
    return directory
end

"""
    pb_w19_batch(path::AbstractString, names::AbstractVector{<:AbstractString}; failed::Bool = false, problems::AbstractVector = String[], change::Function = (k, m) -> m) -> String

An array-check batch.toml at `path` (experiments/array_check.jl's fields) with one member
per run directory name of `names`, labelled `w19_member_<k>`, `run_directory` a cluster
path ending in the name, dirty = false and on_origin_main = true, each member table then
replaced by `change(k, member)`. Returns `path`.
"""
function pb_w19_batch(
        path::AbstractString, names::AbstractVector{<:AbstractString}; failed::Bool = false, problems::AbstractVector = String[],
        change::Function = (k, m) -> m,
    )
    members = map(enumerate(names)) do (k, name)
        member = Dict{String, Any}(
            "commit" => "3504ad6", "config" => "experiments/configs/mpc_predictions/official/member_$k.toml", "dirty" => false,
            "end_time" => "2026-12-28T12:00:00.000Z", "index" => k, "label" => "w19_member_$k", "on_origin_main" => true,
            "replicate" => 1, "run_directory" => "/home/user/ccam-results/$name", "script" => "experiments/mpc_predictions.jl",
        )
        change(k, member)
    end
    record = Dict{String, Any}(
        "batch" => "array_mpc_predictions_fixture", "commit" => "3504ad6", "failed" => failed, "other_commit_directories" => String[],
        "problems" => problems, "resubmit" => String[], "members" => members,
    )
    open(io -> TOML.print(io, record), path, "w")
    return path
end

"""
    pb_rows(run_id::AbstractString, cycles::AbstractVector{<:Integer}, offset::Real) -> Vector{NamedTuple}

Physics rows of run `run_id` at points 1 and 2 of each of `cycles`, with values that are
distinct functions of (cycle, point) shifted by `offset`.
"""
function pb_rows(run_id::AbstractString, cycles::AbstractVector{<:Integer}, offset::Real)
    return [
        (; run_id = String(run_id), cycle = c, point = p, Pu = offset + 0.9 + 0.001 * c + 1.0e-5 * p, Re = offset + 0.8 + 0.002 * c / 3 + 1.0e-5 * p, beta = offset + 1.0e-3 * c / 7 - 2.0e-4 * p)
            for c in cycles for p in 1:2
    ]
end

"""
    pb_physics_rows(launch::AbstractDict) -> Vector{Vector{NamedTuple}}

Stub physics rows for every sample of every run of the fixture `launch` (`gm_fixture`,
`lc_fixture`), one vector per run in batch order: each output 0.9 times the sample's
target plus 0.01 sin(tau), as `sd_physics_table`.
"""
function pb_physics_rows(launch::AbstractDict)
    entries = read_run_list(launch["run_list"])
    return map(TOML.parsefile(launch["batch"])["members"]) do member
        info = gp_run_info(joinpath(launch["runs_root"], basename(member["run_directory"])), entries)
        map(gp_samples(info)) do s
            stub = (y::Real) -> 0.9 * y + 0.01 * sin(s.tau_s)
            (; s.run_id, s.cycle, s.point, Pu = stub(s.Pu), Re = stub(s.Re), beta = stub(s.beta))
        end
    end
end

"""
    pb_physics(parent::AbstractString, launch::AbstractDict; members::Integer = 3, config::Union{Nothing, AbstractString} = nothing) -> NamedTuple

The stub physics of `launch` (`pb_physics_rows`) in both forms under `parent`: a W19 batch
of `members` run directories (runs dealt to members in turn, each run's rows kept
together) under `runs_root`, its batch file `batch`, and `csv`, one predictions.csv with
the same lines (header once, members in batch order). With `config`, the members'
config.toml is that mpc_predictions config. Returns `(; batch, runs_root, csv, names)`.
"""
function pb_physics(parent::AbstractString, launch::AbstractDict; members::Integer = 3, config::Union{Nothing, AbstractString} = nothing)
    per_run = pb_physics_rows(launch)
    runs_root = mkpath(joinpath(parent, "w19_runs"))
    names = ["mpc_predictions_2026122$(k)T120000.000Z_3504ad6" for k in 1:members]
    groups = [reduce(vcat, per_run[k:members:end]; init = NamedTuple[]) for k in 1:members]
    for (name, rows) in zip(names, groups)
        config === nothing ? pb_w19_run(runs_root, name, rows) : pb_w19_run(runs_root, name, rows; config)
    end
    batch = pb_w19_batch(joinpath(mkpath(joinpath(parent, "w19_check")), "batch.toml"), names)
    lines = [join(PB_W19_HEADER, ",")]
    for name in names
        append!(lines, split(chomp(read(joinpath(runs_root, name, "predictions.csv"), String)), '\n')[2:end])
    end
    csv = joinpath(parent, "predictions_concatenated.csv")
    write(csv, join(lines, "\n") * "\n")
    return (; batch, runs_root, csv, names)
end

# experiments/common/gp_common.jl included into a module of its own on first use.
const PB_COMMON = Dict{String, Module}()

"""
    pb_function(name::Symbol) -> Function

The function `name` of experiments/common/gp_common.jl, included once into a module of
its own, as the latest world sees it; called with keywords as
`Base.invokelatest(pb_function(name), args...; kwargs...)`.
"""
function pb_function(name::Symbol)
    common = get!(PB_COMMON, "module") do
        m = Module(gensym(:gp_common))
        Base.include(m, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "common", "gp_common.jl"))
        m
    end
    return Base.invokelatest(getglobal, common, name)
end

"""
    pb_call(name::Symbol, args::Any...) -> Any

Call the function `name` of experiments/common/gp_common.jl (`pb_function`) with the
positional `args`.
"""
pb_call(name::Symbol, args::Any...) = Base.invokelatest(pb_function(name), args...)
