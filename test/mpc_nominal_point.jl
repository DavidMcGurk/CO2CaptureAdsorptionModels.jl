# Tests NP1-NP5 (approved 2026-12-15): the nominal point of the MPC launch read from the
# kept nominal retune (docs/plans/mpc-nominal-retune.md, Sec. 4, `nominal.toml`) by
# tools/mpc_nominal_point.jl into a tracked snapshot, and taken from that snapshot by
# tools/mpc_training_configs.jl (`[case] nominal`; plan mpc-interface-and-training-data.md
# Sec. 2.14). Expected values come from fixture files written here and from Table 6 of
# docs/specs/haghpanah2013.md (t_ads = 70.93 s at 0.07 bar), never from the tools' output.
# Nothing is simulated; everything is written under mktempdir().
using CO2CaptureAdsorptionModels
using SHA: sha256
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

const NP_ROOT = pkgdir(CO2CaptureAdsorptionModels)
const NP_PILOT_DESIGN = joinpath(NP_ROOT, "tools", "mpc_training_design.toml")
# haghpanah2013 Table 6, row at P_L = 0.07 bar: t_ads = 70.93 s (spec 8.6, verified).
const NP_TABLE6_T_ADS = 70.93
# A factor no real run has, so that a value taken from anywhere but the fixture shows.
const NP_FACTOR = 0.875
const NP_RUN_ID = "nominal_retune_20261215T000000.000Z_abcdef0"

"""
    np_sandbox(path::AbstractString) -> Module

A fresh module with the tool at `path` (relative to the repository) included.
"""
function np_sandbox(path::AbstractString)
    sandbox = Module(gensym(:np))
    Base.include(sandbox, joinpath(NP_ROOT, path))
    return sandbox
end

"""
    np_nominal(; changes::AbstractDict) -> Dict{String, Any}

The fixture `nominal.toml` of a retune with the keys of the retune plan, Sec. 4, at the
factor `NP_FACTOR`, with `changes` merged in (a value `nothing` removes the key).
"""
function np_nominal(; changes::AbstractDict = Dict{String, Any}())
    nominal = Dict{String, Any}(
        "t_ads_s" => 61.89, "t_ads_factor" => NP_FACTOR, "target_purity" => 0.9, "dt_resolution_s" => 0.01,
        "evaluation" => 9, "purity" => 0.90002, "recovery" => 0.904, "E_T_J_per_kg" => 1.44e6,
        "productivity_mol_m3_s" => 0.645, "productivity_basis" => "M5 (a)", "purity_step" => 1.6e-5,
        "t_ads_below_s" => 61.88, "monotone" => true,
        "departures" => [Dict{String, Any}("input" => "operating.t_ads", "spec_value" => NP_TABLE6_T_ADS, "factor" => NP_FACTOR)],
    )
    for (key, value) in changes
        value === nothing ? delete!(nominal, key) : (nominal[key] = value)
    end
    return nominal
end

"""
    np_run_dir(parent::AbstractString; nominal::Union{Nothing, AbstractDict}, dirty::Bool) -> String

A fixture run directory `NP_RUN_ID` under `parent` with `nominal` as its `nominal.toml`
(none if `nothing`) and a `provenance.toml` with `dirty`.
"""
function np_run_dir(parent::AbstractString; nominal::Union{Nothing, AbstractDict} = np_nominal(), dirty::Bool = false)
    dir = mkpath(joinpath(parent, NP_RUN_ID))
    nominal === nothing || open(io -> TOML.print(io, nominal), joinpath(dir, "nominal.toml"), "w")
    write(joinpath(dir, "provenance.toml"), "commit = \"abcdef0\"\ndirty = $dirty\n")
    return dir
end

"""
    np_snapshot(run_dir::AbstractString, output::AbstractString) -> Any

tools/mpc_nominal_point.jl's `main(run_dir, output)`.
"""
np_snapshot(run_dir::AbstractString, output::AbstractString) =
    call_sandbox(np_sandbox(joinpath("tools", "mpc_nominal_point.jl")), :main, run_dir, output)

"""
    np_pilot_design(case::AbstractDict) -> String

The pilot design file with its `[case]` replaced by `case`, written under mktempdir().
"""
function np_pilot_design(case::AbstractDict)
    design = TOML.parsefile(NP_PILOT_DESIGN)
    design["case"] = case
    path = joinpath(mktempdir(), "mpc_training_design_np.toml")
    open(io -> TOML.print(io, design), path, "w")
    return path
end

"""
    np_generate(design::AbstractString, output::AbstractString) -> Vector{String}

tools/mpc_training_configs.jl's `main(design, output)`.
"""
np_generate(design::AbstractString, output::AbstractString) =
    call_sandbox(np_sandbox(joinpath("tools", "mpc_training_configs.jl")), :main, design, output)

@testset "Nominal point of the launch from the kept retune: tools/mpc_nominal_point.jl and [case] nominal [nominal-retune plan Sec. 4; MPC plan Sec. 2.14; haghpanah2013 Table 6]" verbose = true begin
    @testset "NP1: the snapshot copies nominal.toml unchanged, with the run ID and the file's SHA-256 [nominal-retune plan Sec. 4]" begin
        mktempdir() do dir
            run_dir = np_run_dir(dir)
            output = joinpath(dir, "snapshot.toml")
            np_snapshot(run_dir, output)
            snapshot = TOML.parsefile(output)
            @test snapshot["run_id"] == NP_RUN_ID
            @test snapshot["nominal_toml_sha256"] == bytes2hex(open(sha256, joinpath(run_dir, "nominal.toml")))
            @test snapshot["nominal"] == TOML.parsefile(joinpath(run_dir, "nominal.toml"))
            @test snapshot["nominal"]["t_ads_factor"] === NP_FACTOR
            # A trailing slash, ".", and a path through ".." name the same run.
            np_snapshot(run_dir * "/", output)
            @test TOML.parsefile(output)["run_id"] == NP_RUN_ID
            cd(() -> np_snapshot(".", output), run_dir)
            @test TOML.parsefile(output)["run_id"] == NP_RUN_ID
            np_snapshot(joinpath(run_dir, "sub", ".."), output)
            @test TOML.parsefile(output)["run_id"] == NP_RUN_ID
        end
    end

    @testset "NP2: refusals: not monotone, a missing key, departures other than one operating.t_ads, no nominal.toml, a dirty run [nominal-retune plan Secs. 3, 4]" begin
        bad = [
            "not monotone" => (; nominal = np_nominal(; changes = Dict{String, Any}("monotone" => false))),
            "missing t_ads_factor" => (; nominal = np_nominal(; changes = Dict{String, Any}("t_ads_factor" => nothing))),
            "missing purity" => (; nominal = np_nominal(; changes = Dict{String, Any}("purity" => nothing))),
            "missing departures" => (; nominal = np_nominal(; changes = Dict{String, Any}("departures" => nothing))),
            "two departures" => (;
                nominal = np_nominal(;
                    changes = Dict{String, Any}(
                        "departures" => [
                            Dict{String, Any}("input" => "operating.t_ads", "spec_value" => NP_TABLE6_T_ADS, "factor" => NP_FACTOR),
                            Dict{String, Any}("input" => "operating.P_I", "spec_value" => 53000.0, "factor" => 1.0),
                        ],
                    ),
                ),
            ),
            "departure on another input" => (;
                nominal = np_nominal(;
                    changes = Dict{String, Any}("departures" => [Dict{String, Any}("input" => "operating.P_I", "spec_value" => 53000.0, "factor" => NP_FACTOR)]),
                ),
            ),
            "departure factor differs from t_ads_factor" => (;
                nominal = np_nominal(;
                    changes = Dict{String, Any}("departures" => [Dict{String, Any}("input" => "operating.t_ads", "spec_value" => NP_TABLE6_T_ADS, "factor" => 0.9)]),
                ),
            ),
            "no nominal.toml" => (; nominal = nothing),
        ]
        @testset "$name" for (name, fixture) in bad
            mktempdir() do dir
                run_dir = np_run_dir(dir; nominal = fixture.nominal)
                output = joinpath(dir, "snapshot.toml")
                @test_throws ArgumentError np_snapshot(run_dir, output)
                @test !isfile(output)
            end
        end
        @testset "dirty run" begin
            mktempdir() do dir
                run_dir = np_run_dir(dir; dirty = true)
                output = joinpath(dir, "snapshot.toml")
                @test_throws ArgumentError np_snapshot(run_dir, output)
                @test !isfile(output)
            end
        end
    end

    mktempdir() do dir
        snapshot = joinpath(dir, "snapshot.toml")
        np_snapshot(np_run_dir(dir), snapshot)
        pilot_case = TOML.parsefile(NP_PILOT_DESIGN)["case"]
        case = Dict{String, Any}("parameter_set" => pilot_case["parameter_set"], "P_L" => pilot_case["P_L"], "nominal" => snapshot)
        output = mkpath(joinpath(dir, "configs"))
        written = np_generate(np_pilot_design(case), output)
        configs = [TOML.parsefile(path) for path in written if startswith(basename(path), "mpc_train_")]
        offsets = TOML.parsefile(NP_PILOT_DESIGN)["decision_offsets"]["t_ads_offset"]

        @testset "NP3: every config's operating.t_ads factor is the snapshot's, bit for bit; the header names the run [MPC plan Sec. 2.14]" begin
            @test length(configs) == 13
            @test all(config -> config["departures"]["operating"]["t_ads"] === NP_FACTOR, configs)
            for path in written
                startswith(basename(path), "mpc_train_") || continue
                @test occursin("nominal point: kept run $NP_RUN_ID", read(path, String))
            end
        end

        @testset "NP4: decision bounds at the design's offsets around factor × 70.93 s [haghpanah2013 Table 6; question 20]" begin
            # By hand: NP_FACTOR × 70.93 s is the adopted t_ads; the bounds add the offsets.
            t_ads = NP_FACTOR * NP_TABLE6_T_ADS
            # Round-off only: the same sum, possibly formed in another order.
            @test all(config -> isapprox(config["decision_bounds"]["t_ads_min"], t_ads + offsets[1]; rtol = 1.0e-14), configs)
            @test all(config -> isapprox(config["decision_bounds"]["t_ads_max"], t_ads + offsets[2]; rtol = 1.0e-14), configs)
        end
    end

    @testset "NP5: refusals: [case] with both t_ads and nominal, with neither, or a snapshot that does not exist [MPC plan Sec. 2.14]" begin
        mktempdir() do dir
            snapshot = joinpath(dir, "snapshot.toml")
            np_snapshot(np_run_dir(dir), snapshot)
            pilot_case = TOML.parsefile(NP_PILOT_DESIGN)["case"]
            base = Dict{String, Any}("parameter_set" => pilot_case["parameter_set"], "P_L" => pilot_case["P_L"])
            cases = [
                "both" => merge(base, Dict{String, Any}("t_ads" => 63.2, "nominal" => snapshot)),
                "neither" => base,
                "missing snapshot" => merge(base, Dict{String, Any}("nominal" => joinpath(dir, "absent.toml"))),
            ]
            @testset "$name" for (name, case) in cases
                output = joinpath(mktempdir(), "configs")
                @test_throws ArgumentError np_generate(np_pilot_design(case), output)
                @test !isdir(output) || isempty(readdir(output))
            end
        end
    end
end
