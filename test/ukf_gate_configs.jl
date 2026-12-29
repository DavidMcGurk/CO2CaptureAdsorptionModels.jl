# Tests UF27-UF32 of docs/plans/mpc-ukf-filter.md (the UKF gate, PR 2; test list approved
# 2026-12-28): the gate's design tools/closed_loop_design_ukf_gate.toml regenerated against
# the committed sets experiments/configs/closed_loop/ukf_gate{,_short}/, the twin, the run
# length and machine, the four-thermocouple set, the weights, and the traceability of the
# noise values through the snapshot tools/ukf_gate_noise.toml of the kept noise run
# (tools/ukf_gate_noise_snapshot.jl, tested on fabricated run directories). No simulation;
# writes only under temporary directories, never reads results/.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: UnscentedWeights, filter_signals
using SHA: sha256
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(UG_TOOL)
    const UG_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
    const UG_TOOL = joinpath(UG_REPOSITORY, "tools", "closed_loop_configs.jl")
    const UG_SNAPSHOT_TOOL = joinpath(UG_REPOSITORY, "tools", "ukf_gate_noise_snapshot.jl")
    const UG_DESIGN = joinpath(UG_REPOSITORY, "tools", "closed_loop_design_ukf_gate.toml")
    const UG_SNAPSHOT = joinpath(UG_REPOSITORY, "tools", "ukf_gate_noise.toml")
    const UG_COMMITTED = joinpath(UG_REPOSITORY, "experiments", "configs", "closed_loop")
    const UG_R11 = joinpath(UG_COMMITTED, "phase_b", "closed_loop_phase_b_r11.toml")
    const UG_NOISE_CONFIG = joinpath(UG_REPOSITORY, "experiments", "configs", "ukf_noise.toml")
    # User decision 4 (27 Dec) and open point 12 (28 Dec): 5 warm-up + 30 cycles, and the
    # 5 + 10 set if the jobs have not started by Tue 29 Dec 14:00.
    const UG_SETS = ("ukf_gate" => (cycles = 35, warmup = 5), "ukf_gate_short" => (cycles = 15, warmup = 5))
end

"""
    ug_files(root::AbstractString) -> Vector{String}

The files under `root`, relative to it, sorted.
"""
function ug_files(root::AbstractString)
    files = String[]
    for (path, _, names) in walkdir(root)
        append!(files, relpath.(joinpath.(path, names), root))
    end
    return sort!(files)
end

"""
    ug_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws; an empty string if it throws nothing.
"""
function ug_refusal(f::Function)
    try
        f()
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

"""
    ug_config(set::AbstractString, estimator::AbstractString) -> Dict{String, Any}

The committed config of the gate set `set` for the estimator `estimator` ("ukf" or
"no_correction"), parsed.
"""
ug_config(set::AbstractString, estimator::AbstractString) =
    TOML.parsefile(joinpath(UG_COMMITTED, set, "closed_loop_$(set)_$(estimator).toml"))

"""
    ug_without(config::AbstractDict, names::AbstractString...) -> Dict

`config` without its top-level entries `names`.
"""
ug_without(config::AbstractDict, names::AbstractString...) = Dict(k => v for (k, v) in config if !(k in names))

"""
    ug_settings(config::AbstractDict) -> NamedTuple

closed_loop.jl's `closed_loop_settings` of `config`, through the config tool's module.
"""
ug_settings(config::AbstractDict) =
    Base.invokelatest(sandbox_global(sandbox_global(shared_sandbox(UG_TOOL), :CLOSED_LOOP), :closed_loop_settings), config)

"""
    ug_copy_inputs(; snapshot::Function = identity, design::Function = identity) -> String

A repository-shaped temporary directory holding copies of the gate's design and snapshot
(each passed through its function, which may change the parsed table) and of every file
they name, so that the tool can be run on changed inputs; returns its path.
"""
function ug_copy_inputs(; snapshot::Function = identity, design::Function = identity)
    root = mktempdir()
    d = design(TOML.parsefile(UG_DESIGN))
    s = snapshot(TOML.parsefile(UG_SNAPSHOT))
    for path in (TOML.parsefile(UG_DESIGN)["base"], TOML.parsefile(UG_DESIGN)["reference"], TOML.parsefile(UG_SNAPSHOT)["fig3"])
        mkpath(dirname(joinpath(root, path)))
        cp(joinpath(UG_REPOSITORY, path), joinpath(root, path); force = true)
    end
    mkpath(joinpath(root, "tools"))
    open(io -> TOML.print(io, s; sorted = true), joinpath(root, d["noise"]), "w")
    open(io -> TOML.print(io, d; sorted = true), joinpath(root, "tools", "closed_loop_design_ukf_gate.toml"), "w")
    return root
end

"""
    ug_generate(root::AbstractString) -> String

The gate sets generated from the design in the repository-shaped directory `root`
(`ug_copy_inputs`) into a new temporary directory; returns that directory.
"""
function ug_generate(root::AbstractString)
    output = mktempdir()
    call_with_repository(shared_sandbox(UG_TOOL), :main, joinpath(root, "tools", "closed_loop_design_ukf_gate.toml"), output; repository = root)
    return output
end

"""
    call_with_repository(sandbox::Module, name::Symbol, design::AbstractString, output::AbstractString; repository::AbstractString) -> Any

`Base.invokelatest` of the global `name` of `sandbox` on `design` and `output` with the
keyword `repository`.
"""
call_with_repository(sandbox::Module, name::Symbol, design::AbstractString, output::AbstractString; repository::AbstractString) =
    Base.invokelatest(sandbox_global(sandbox, name), design, output; repository)

"""
    ug_noise_run(root::AbstractString; id::AbstractString, provenance::Function = identity, config::Function = identity, runs::AbstractString) -> String

A fabricated noise run `id` in `root`: `noise.toml` with invented values that are exact in
binary, `provenance.toml` (clean, on origin/main, ended; through `provenance`),
`config.toml` (the committed noise config, through `config`) and `runs.csv` (`runs`).
Returns its directory.
"""
function ug_noise_run(
        root::AbstractString; id::AbstractString, provenance::Function = identity, config::Function = identity,
        runs::AbstractString = UG_RUNS_CSV,
    )
    directory = mkpath(joinpath(root, id))
    noise = Dict{String, Any}(
        "closed_loop_config" => "experiments/configs/closed_loop/w21c/w21c_ukf_b4_w1.toml",
        "fig3" => "docs/sources/krishnamurthy2014_fig3.toml", "fig3_checked_by_user" => "28/12/26", "interval_s" => 5.0, "samples" => 300,
        "source_run" => "closed_loop_20261222T092633.045Z_376298a",
        "P0" => Dict{String, Any}("blocks" => [0.5, 0.25, 0.125, 0.0625, 0.75, 1.0]),
        "R_n" => Dict{String, Any}(
            "signals" => ["y_out_L", "y_out_0", "P@0.0", "P@1.0", "T@0.05", "T@0.32", "T@0.59", "T@0.87"],
            "values" => [2.0^-15, 2.0^-13, 160000.5, 160000.25, 1.5, 1.25, 1.125, 1.0625],
        ),
        "R_v_rate" => Dict{String, Any}(
            "measured" => [2.0^-16, 2.0^-5, 2.0^-17, 2.0^-5, 0.125, 2.0^-25],
            "fallback" => [2.0^-30, 2.0^-12, 2.0^-16, 2.0^-13, 2.0^-11], "fallback_T_w" => "not given",
        ),
    )
    open(io -> TOML.print(io, noise; sorted = true), joinpath(directory, "noise.toml"), "w")
    prov = provenance(
        Dict{String, Any}(
            "commit" => "0123456789abcdef0123456789abcdef01234567", "dirty" => false, "on_origin_main" => true,
            "end_time" => "2026-12-29T10:09:50.678Z", "manifest_sha256" => "ab"^32, "seed" => 20261228,
        ),
    )
    open(io -> TOML.print(io, prov; sorted = true), joinpath(directory, "provenance.toml"), "w")
    open(io -> TOML.print(io, config(TOML.parsefile(UG_NOISE_CONFIG)); sorted = true), joinpath(directory, "config.toml"), "w")
    write(joinpath(directory, "runs.csv"), runs)
    return directory
end

if !@isdefined(UG_RUNS_CSV)
    const UG_RUNS_CSV = """
    run_id,plant,level,used,reason
    mpc_training_a,severe1,severe,false,excluded: the mismatch draw of run closed_loop_20261222T092633.045Z_376298a
    mpc_training_b,severe2,severe,true,
    mpc_training_c,severe3,severe,true,
    """
end

@testset "UF27: the gate sets regenerate byte for byte from the design and the snapshot, and nothing else is written [experiment rules; as CL20, CL29, CL51]" begin
    output = mktempdir()
    written = call_with_repository(shared_sandbox(UG_TOOL), :main, UG_DESIGN, output; repository = UG_REPOSITORY)
    @test sort!(readdir(output)) == sort!([first(s) for s in UG_SETS])
    for (set, _) in UG_SETS
        expected = sort!(
            [
                "closed_loop_$(set)_ukf.toml", "closed_loop_$(set)_no_correction.toml", "run_list.toml",
                joinpath("cluster", "closed_loop_$set.toml"),
            ]
        )
        @test ug_files(joinpath(UG_COMMITTED, set)) == expected
        @test ug_files(joinpath(output, set)) == expected
        for file in expected
            @test read(joinpath(output, set, file)) == read(joinpath(UG_COMMITTED, set, file))
        end
    end
    @test sort!(relpath.(written, output)) == sort!([joinpath(set, f) for (set, _) in UG_SETS for f in ug_files(joinpath(output, set))])
    @testset "UF27: an output directory that is not empty is refused" begin
        @test occursin("not empty", ug_refusal(() -> call_with_repository(shared_sandbox(UG_TOOL), :main, UG_DESIGN, output; repository = UG_REPOSITORY)))
    end
end

@testset "UF28: the twin and the UKF config differ only in [estimator]; both equal r11's config outside [estimator], [run], [timing] and [measurements] [user decisions 1 and 4, 27 Dec]" begin
    r11 = TOML.parsefile(UG_R11)
    for (set, _) in UG_SETS
        ukf = ug_config(set, "ukf")
        twin = ug_config(set, "no_correction")
        @test ukf["estimator"]["kind"] == "ukf"
        @test twin["estimator"] == Dict("kind" => "no_correction")
        @test twin["estimator"] == r11["estimator"]
        @test ug_without(ukf, "estimator") == ug_without(twin, "estimator")
        for config in (ukf, twin)
            @test ug_without(config, "estimator", "run", "timing", "measurements") == ug_without(r11, "estimator", "run", "timing", "measurements")
        end
    end
    @testset "UF28: a reference config that differs from the base outside those tables is refused, naming the table" begin
        root = ug_copy_inputs()
        reference = joinpath(root, TOML.parsefile(UG_DESIGN)["reference"])
        r = TOML.parsefile(reference)
        r["seed"] = r["seed"] + 1
        open(io -> TOML.print(io, r), reference, "w")
        message = ug_refusal(() -> ug_generate(root))
        @test occursin("seed", message) && occursin("reference", message)
    end
end

@testset "UF29: run length, threads, t_solve and the cluster job [user decision 4, 27 Dec; open points 12 and 13, 28 Dec]" begin
    for (set, n) in UG_SETS
        for estimator in ("ukf", "no_correction")
            config = ug_config(set, estimator)
            @test config["run"] == Dict("cycles" => n.cycles, "warmup_cycles" => n.warmup, "states_cycles_per_file" => n.cycles)
            @test config["execution"] == Dict("julia_threads" => 1, "blas_threads" => 1)
            @test config["controller"]["workers"] == 1
            # The W21c UKF member's target t_solve (user, 2026-12-24), on both grids.
            @test config["timing"]["t_solve"] == config["timing"]["fine"] == config["timing"]["coarse"] == 5.0
        end
        manifest = TOML.parsefile(joinpath(UG_COMMITTED, set, "cluster", "closed_loop_$set.toml"))
        # Decision 4: 8 GiB and 24 h per job, one core.
        @test manifest["job"] == Dict("memory_bytes" => 8 * 2^30, "walltime_s" => 24 * 3600)
        @test [m["config"] for m in manifest["members"]] ==
            ["experiments/configs/closed_loop/$set/closed_loop_$(set)_$e.toml" for e in ("ukf", "no_correction")]
        @test all(m -> m["replicates"] == 1 && m["script"] == "experiments/closed_loop.jl", manifest["members"])
        @test manifest["seed"] == ug_config(set, "ukf")["seed"]
        run_list = TOML.parsefile(joinpath(UG_COMMITTED, set, "run_list.toml"))
        @test [r["estimator"] for r in run_list["runs"]] == ["ukf", "no_correction"]
        @test all(r -> r["machine"] == "cluster", run_list["runs"])
    end
end

@testset "UF30: the four-thermocouple set, pressures at both ends, no wall sensor; 8 filter signals; R_n 8 x 8 [user decision 3; docs/setup-todo.md:88; filter plan question 5, answer of 2026-12-25]" begin
    for (set, _) in UG_SETS, estimator in ("ukf", "no_correction")
        config = ug_config(set, estimator)
        settings = ug_settings(config)
        L = settings.p_controller.column.L
        m = config["measurements"]
        @test m["T_positions"] == [0.05, 0.32, 0.59, 0.87] .* L
        @test m["P_positions"] == [0.0, 1.0] .* L
        @test m["wall"] == false
        @test m["sampling_interval"] == TOML.parsefile(UG_R11)["measurements"]["sampling_interval"]
        set_m = settings.training.measurements
        @test filter_signals(set_m) == ["y_out_L", "y_out_0", "P@$(0.0 * L)", "P@$(1.0 * L)", ("T@$(f * L)" for f in (0.05, 0.32, 0.59, 0.87))...]
        check = sandbox_global(sandbox_global(shared_sandbox(UG_TOOL), :CLOSED_LOOP), :check_controller_positions)
        @test Base.invokelatest(check, set_m, config["controller"]["numerics"]["ncells"]) === set_m
        estimator == "ukf" && @test length(config["estimator"]["ukf"]["noise"]["R_n"]) == 8
    end
    @testset "UF30: a snapshot whose signals are not the generated set's is refused, naming both" begin
        root = ug_copy_inputs(snapshot = s -> (s["noise"]["R_n_signals"][5] = "T@0.1"; s))
        message = ug_refusal(() -> ug_generate(root))
        @test occursin("T@0.1", message) && occursin("T@0.05", message)
    end
end

@testset "UF31: weights as D033: alpha = sqrt(3/180) bitwise, beta 2, kappa 0, accepted by UnscentedWeights [D033; filter plan question 19]" begin
    for (set, _) in UG_SETS
        ukf = ug_config(set, "ukf")["estimator"]["ukf"]
        @test ukf["alpha"] === sqrt(3 / 180)
        @test ukf["beta"] === 2.0
        @test ukf["kappa"] === 0.0
        @test ukf["update_every"] == 5
        @test UnscentedWeights(Float64, 180, ukf["alpha"], ukf["beta"], ukf["kappa"]) isa UnscentedWeights{Float64}
    end
end

@testset "UF32: the gate's noise values are the kept noise run's, through the snapshot [experiment rules; user decisions 1-3]" begin
    snapshot = TOML.parsefile(UG_SNAPSHOT)
    @testset "UF32 (a): every set's UKF config holds the snapshot's P0, R_v_rate (measured) and R_n, bitwise, in the snapshot's signal order" begin
        for (set, _) in UG_SETS
            noise = ug_config(set, "ukf")["estimator"]["ukf"]["noise"]
            @test noise["P0"] == snapshot["noise"]["P0"]
            @test noise["R_v_rate"] == snapshot["noise"]["R_v_rate"]
            @test noise["R_n"] == snapshot["noise"]["R_n"]
            @test filter_signals(ug_settings(ug_config(set, "ukf")).training.measurements) == snapshot["noise"]["R_n_signals"]
        end
    end
    @testset "UF32 (b): the header names the noise run, the snapshot, the Fig. 3 file and figure, and labels each noise value PROVISIONAL" begin
        for (set, _) in UG_SETS
            header = filter(startswith("#"), readlines(joinpath(UG_COMMITTED, set, "closed_loop_$(set)_ukf.toml")))
            text = join(header, "\n")
            @test occursin(snapshot["run_id"], text)
            @test occursin("tools/ukf_gate_noise.toml", text)
            @test occursin(snapshot["fig3"], text)
            @test occursin("Krishnamurthy et al. (2014), Fig. 3", text)
            for entry in ("P0", "R_v_rate", "R_n")
                @test any(l -> occursin("estimator.ukf.noise.$entry", l) && occursin("PROVISIONAL", l), header)
            end
        end
    end
    @testset "UF32 (c): the committed snapshot is current: the hashes of the gate's closed-loop config and the Fig. 3 file are those of the tracked files" begin
        @test snapshot["closed_loop_config"] == TOML.parsefile(UG_DESIGN)["base"]
        @test snapshot["closed_loop_config_sha256"] == bytes2hex(sha256(read(joinpath(UG_REPOSITORY, snapshot["closed_loop_config"]))))
        @test snapshot["fig3_sha256"] == bytes2hex(sha256(read(joinpath(UG_REPOSITORY, snapshot["fig3"]))))
    end
    @testset "UF32 (d): the snapshot tool copies a fabricated noise run's values bitwise, with its run ID, hashes and sensor fractions" begin
        root = mktempdir()
        id = "ukf_noise_20261229T000000.000Z_0123456"
        directory = ug_noise_run(root; id)
        output = joinpath(mktempdir(), "ukf_gate_noise.toml")
        call_with_repository(shared_sandbox(UG_SNAPSHOT_TOOL), :main, directory, output; repository = UG_REPOSITORY)
        written = TOML.parsefile(output)
        noise = TOML.parsefile(joinpath(directory, "noise.toml"))
        @test written["run_id"] == id
        @test written["noise_toml_sha256"] == bytes2hex(sha256(read(joinpath(directory, "noise.toml"))))
        @test written["commit"] == "0123456789abcdef0123456789abcdef01234567"
        @test written["noise"]["P0"] == noise["P0"]["blocks"]
        @test written["noise"]["R_v_rate"] == noise["R_v_rate"]["measured"]
        @test written["noise"]["R_n"] == noise["R_n"]["values"]
        @test written["noise"]["R_n_signals"] == noise["R_n"]["signals"]
        for key in ("source_run", "closed_loop_config", "fig3", "fig3_checked_by_user", "interval_s", "samples")
            @test written[key] == noise[key]
        end
        config = TOML.parsefile(UG_NOISE_CONFIG)
        @test written["measurements"] == config["measurements"]
        @test written["exclude_draws_of"] == config["training"]["exclude_draws_of"]
        @test written["closed_loop_config_sha256"] == bytes2hex(sha256(read(joinpath(UG_REPOSITORY, noise["closed_loop_config"]))))
        @test written["fig3_sha256"] == bytes2hex(sha256(read(joinpath(UG_REPOSITORY, noise["fig3"]))))
    end
    @testset "UF32 (e): the snapshot tool refuses, naming the cause and writing nothing: a missing run; a dirty run or one not on origin/main or not ended; a run that sampled the gate draw" begin
        snap = (directory) -> begin
            output = joinpath(mktempdir(), "ukf_gate_noise.toml")
            message = ug_refusal(() -> call_with_repository(shared_sandbox(UG_SNAPSHOT_TOOL), :main, directory, output; repository = UG_REPOSITORY))
            (message, isfile(output))
        end
        root = mktempdir()
        @test let (m, w) = snap(joinpath(root, "ukf_noise_missing"))
            occursin("ukf_noise_missing", m) && !w
        end
        @test let (m, w) = snap(ug_noise_run(root; id = "dirty", provenance = p -> (p["dirty"] = true; p)))
            occursin("dirty", m) && !w
        end
        @test let (m, w) = snap(ug_noise_run(root; id = "off_main", provenance = p -> (p["on_origin_main"] = false; p)))
            occursin("origin/main", m) && !w
        end
        @test let (m, w) = snap(ug_noise_run(root; id = "unended", provenance = p -> (delete!(p, "end_time"); p)))
            occursin("end_time", m) && !w
        end
        not_excluded = c -> (c["training"]["exclude_draws_of"] = String[]; c)
        @test let (m, w) = snap(ug_noise_run(root; id = "not_excluded", config = not_excluded))
            occursin("closed_loop_20261222T092633.045Z_376298a", m) && occursin("exclude_draws_of", m) && !w
        end
        sampled = replace(UG_RUNS_CSV, "mpc_training_c,severe3" => "mpc_training_c,severe1")
        @test let (m, w) = snap(ug_noise_run(root; id = "sampled", runs = sampled))
            occursin("mpc_training_c", m) && occursin("severe1", m) && !w
        end
    end
    @testset "UF32 (f): the config tool refuses a snapshot measured on another closed-loop config, a stale snapshot, and a zero noise block, naming the cause" begin
        other = ug_copy_inputs(snapshot = s -> (s["closed_loop_config"] = "experiments/configs/closed_loop/w21c/w21c_ukf_b4_w2.toml"; s))
        message = ug_refusal(() -> ug_generate(other))
        @test occursin("w21c_ukf_b4_w2.toml", message) && occursin("w21c_ukf_b4_w1.toml", message)
        stale = ug_copy_inputs(snapshot = s -> (s["fig3_sha256"] = "00"^32; s))
        message = ug_refusal(() -> ug_generate(stale))
        @test occursin("00"^32, message) && occursin(snapshot["fig3_sha256"], message)
        zero = ug_copy_inputs(snapshot = s -> (s["noise"]["P0"][3] = 0.0; s))
        message = ug_refusal(() -> ug_generate(zero))
        @test occursin("P0", message)
    end
end
