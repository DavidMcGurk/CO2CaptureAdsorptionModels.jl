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
