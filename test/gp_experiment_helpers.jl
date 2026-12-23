# Fixture launch and smoke-run helpers of the GP experiment tests (test/gp_models.jl,
# test/gp_evaluate.jl). Holds no test sets.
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
    gm_smoke(script::AbstractString, config_name::AbstractString, parent::AbstractString) -> String

Run the experiment `script` with its committed smoke config `config_name`, the fixture
paths of `gm_fixture` substituted, results under `parent`; returns the run directory.
"""
function gm_smoke(script::AbstractString, config_name::AbstractString, parent::AbstractString)
    root = pkgdir(CO2CaptureAdsorptionModels)
    config = TOML.parsefile(joinpath(root, "experiments", "configs", "gp", config_name))
    merge!(config["inputs"], gm_fixture(parent))
    path = joinpath(parent, config_name)
    open(io -> TOML.print(io, config), path, "w")
    sandbox = Module(gensym(:gm_smoke))
    Base.include(sandbox, joinpath(root, "experiments", script))
    main = Base.invokelatest(getglobal, sandbox, :main)
    return Base.invokelatest(main, path; root = mkpath(joinpath(parent, "results")))
end
