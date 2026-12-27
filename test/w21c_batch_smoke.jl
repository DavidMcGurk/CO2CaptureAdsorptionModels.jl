# Test CL53 of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W21c; W38 and W39 end to end):
# the smoke design's two committed closed-loop members (experiments/configs/closed_loop/
# w21c_smoke/) through the launcher's own functions with the committed batch config
# (`w21c_launch`, Sec. 3 "W21c interfaces", item 2 of "Not as approved, or open"), then
# experiments/decision_timing_report.jl on its smoke config naming that batch, then
# tools/decision_timing_snapshot.jl into a temporary file. Everything is written under
# temporary results roots (RESULTS_ROOT) and temporary directories.
using CO2CaptureAdsorptionModels
using SHA: sha256
using Test
using TOML

@isdefined(w21c_launch) || include("w21c_helpers.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))

if !@isdefined(CL53_SMOKE_SET)
    const CL53_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
    const CL53_SMOKE_SET = joinpath(CL53_REPOSITORY, "experiments", "configs", "closed_loop", "w21c_smoke")
    const CL53_BATCH_CONFIG = joinpath(CL53_SMOKE_SET, "batch", "closed_loop_w21c_smoke.toml")
    const CL53_REPORT_SCRIPT = joinpath(CL53_REPOSITORY, "experiments", "decision_timing_report.jl")
    const CL53_REPORT_SMOKE = joinpath(CL53_REPOSITORY, "experiments", "configs", "decision_timing_report_smoke.toml")
    const CL53_SNAPSHOT_TOOL = joinpath(CL53_REPOSITORY, "tools", "decision_timing_snapshot.jl")
    # The smoke design's member stems (W38, Sec. 3 "W21c interfaces").
    const CL53_MEMBER_STEMS = ("w21c_smoke_current_b2_w1", "w21c_smoke_current_b2_w2")
    # The files CL12 compares byte for byte across worker counts (Sec. 2.1, Decision independence).
    const CL53_CL12_FILES = ("decisions.csv", "candidates.csv", "cycles.csv", "estimates.csv")
    # The keys W39 always writes into t_solve.toml (Sec. 3 "W21c interfaces", W39 outputs),
    # written out here rather than read from the tool's W21C_KEYS.
    const CL53_ALWAYS_KEYS = (
        "kind", "mode", "batch", "target_s", "margin_s", "fallback_target_s", "fallback_margin_s",
        "t_solve_launch_s", "t_solve_measured_s", "cl12", "fallback_evaluated", "labels",
        "delay_model_admissible", "delay_model_status", "configurations",
    )
end

"""
    cl53_decoy(member::AbstractString, root::AbstractString, name::AbstractString) -> String

A copy of the member run directory `member` in `root` under the directory name `name`,
with one byte of its `decisions.csv` changed (the last digit, to another digit). Its
provenance still records the member's batch and run label, so a report that found
members by listing the root would take it for a member and see a CL12 difference.
"""
function cl53_decoy(member::AbstractString, root::AbstractString, name::AbstractString)
    decoy = joinpath(root, name)
    cp(member, decoy)
    path = joinpath(decoy, "decisions.csv")
    bytes = read(path)
    k = findlast(byte -> UInt8('0') <= byte <= UInt8('9'), bytes)
    bytes[k] = bytes[k] == UInt8('0') ? UInt8('1') : UInt8('0')
    chmod(path, 0o644)
    write(path, bytes)
    return decoy
end

"""
    cl53_clean_copy(run_directory::AbstractString) -> String

A copy of `run_directory` in a new temporary directory under the same name, its
provenance set to `dirty = false` and `on_origin_main = true`, so that the snapshot tool,
which adopts only a clean run from origin/main, accepts a run made by the tests (as CL22).
"""
function cl53_clean_copy(run_directory::AbstractString)
    copy = joinpath(mktempdir(), basename(run_directory))
    cp(run_directory, copy)
    path = joinpath(copy, "provenance.toml")
    provenance = TOML.parsefile(path)
    provenance["dirty"], provenance["on_origin_main"] = false, true
    chmod(path, 0o644)
    open(io -> TOML.print(io, provenance), path, "w")
    return copy
end

"""
    cl53_without_worker_entries(config::AbstractDict) -> Dict{String, Any}

A deep copy of a member config without `[controller] workers` and
`[execution] julia_threads`, the only entries in which CL12's members may differ.
"""
function cl53_without_worker_entries(config::AbstractDict)
    stripped = deepcopy(Dict{String, Any}(config))
    delete!(stripped["controller"], "workers")
    delete!(stripped["execution"], "julia_threads")
    return stripped
end

@testset "CL53: the W21c smoke batch through the launcher, the report and the snapshot tool: CL12 holds, every t_solve.toml key, the snapshot written, the repository unchanged [closed-loop plan Sec. 2.1, W38, W39; experiment rules; CL19]" begin
    before = smoke_repository_files(CL53_REPOSITORY)
    run_list = TOML.parsefile(joinpath(CL53_SMOKE_SET, "run_list.toml"))
    member_configs = Dict(
        stem => TOML.parsefile(joinpath(CL53_SMOKE_SET, "$stem.toml")) for stem in CL53_MEMBER_STEMS
    )

    @testset "CL53 (a): the committed smoke members are the row's setup: N = 10 plant, N = 5 controller, 1 and 2 workers, block 2, 1 warm-up and 1 timed cycle [closed-loop plan Sec. 4, CL53; W38]" begin
        @test sort([member["name"] for member in run_list["members"]]) == collect(CL53_MEMBER_STEMS)
        for (stem, workers) in zip(CL53_MEMBER_STEMS, (1, 2))
            config = member_configs[stem]
            @test config["numerics"]["ncells"] == 10
            @test config["controller"]["numerics"]["ncells"] == 5
            @test config["controller"]["workers"] == workers
            @test config["execution"]["julia_threads"] == workers
            @test config["execution"]["blas_threads"] == 1
            @test config["controller"]["search"]["block_size"] == 2
            @test (config["run"]["warmup_cycles"], config["run"]["cycles"]) == (1, 2)
        end
        # CL12's precondition (Sec. 2.1): the members differ only in the two worker entries.
        @test cl53_without_worker_entries(member_configs[CL53_MEMBER_STEMS[1]]) ==
            cl53_without_worker_entries(member_configs[CL53_MEMBER_STEMS[2]])
    end

    root = mktempdir()
    batch_directory = w21c_launch(CL53_BATCH_CONFIG, root)
    batch = basename(batch_directory)
    batch_record = TOML.parsefile(joinpath(batch_directory, "batch.toml"))
    member_directories = Dict(
        replace(member["label"], r"-r1$" => "") => get(member, "run_directory", "") for member in batch_record["members"]
    )

    @testset "CL53 (b): the launcher ran both members from the committed batch config, each finished with exit code 0 in its own run directory [A2b W8; closed-loop plan W38]" begin
        @test batch_record["batch"] == batch
        @test batch_record["failed"] == false
        @test isempty(batch_record["problems"])
        @test sort([member["label"] for member in batch_record["members"]]) == ["$stem-r1" for stem in CL53_MEMBER_STEMS]
        @test all(member -> (member["exitcode"], member["termsignal"]) == (0, 0), batch_record["members"])
        @test sort(collect(keys(member_directories))) == collect(CL53_MEMBER_STEMS)
        for (stem, workers) in zip(CL53_MEMBER_STEMS, (1, 2))
            provenance = TOML.parsefile(joinpath(member_directories[stem], "provenance.toml"))
            @test haskey(provenance, "end_time")
            @test provenance["batch"] == batch
            # The 2-worker member must really have run on 2 threads, or CL12 below compares nothing.
            @test provenance["threads"] == workers
        end
    end

    @testset "CL53 (c): CL12 holds: the members' decisions, candidates, cycles and estimates are byte-identical across worker counts [closed-loop plan Sec. 2.1, Decision independence]" begin
        reference, other = (member_directories[stem] for stem in CL53_MEMBER_STEMS)
        for file in CL53_CL12_FILES
            @test read(joinpath(reference, file)) == read(joinpath(other, file))
        end
    end

    # Two copies of the 2-worker member, each with one byte of decisions.csv changed and the
    # batch's name in its provenance, named to sort before and after every real run directory:
    # a report that listed the root instead of reading batch.toml would count three or four
    # members, or find a CL12 difference whichever copy it kept.
    decoys = [
        cl53_decoy(member_directories[CL53_MEMBER_STEMS[2]], root, name) for
            name in ("closed_loop_00000000T000000.000Z_decoy", "closed_loop_99999999T999999.999Z_decoy")
    ]
    @testset "CL53 (d): precondition: the decoy run directories claim the batch and differ in decisions.csv [closed-loop plan Sec. 4, CL53 mutation]" begin
        for decoy in decoys
            provenance = TOML.parsefile(joinpath(decoy, "provenance.toml"))
            @test provenance["batch"] == batch
            @test read(joinpath(decoy, "decisions.csv")) != read(joinpath(member_directories[CL53_MEMBER_STEMS[2]], "decisions.csv"))
        end
    end

    report_config = w21c_config((parsed::AbstractDict) -> parsed["batch"] = batch; base = CL53_REPORT_SMOKE)
    report_parsed = TOML.parsefile(report_config)
    report_directory = withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(shared_sandbox(CL53_REPORT_SCRIPT), :main), report_config)
    end
    t_solve_path = joinpath(report_directory, "t_solve.toml")
    t_solve = TOML.parsefile(t_solve_path)

    @testset "CL53 (e): the report reads the batch's two members through batch.toml and finds CL12 holding [closed-loop plan W39; Sec. 2.1, Decision independence]" begin
        @test normpath(dirname(report_directory)) == normpath(root)
        @test t_solve["cl12"] == true
        configurations = w21c_rows(joinpath(report_directory, "configurations.csv"))
        @test length(configurations) == length(CL53_MEMBER_STEMS)
        @test all(row -> row["cl12"] == "true", configurations)
        # (search, block_size, workers) of each configuration, from the committed run list.
        expected = sort([(member["search"], string(member["block_size"]), string(member["workers"])) for member in run_list["members"]])
        @test sort([(row["search"], row["block_size"], row["workers"]) for row in configurations]) == expected
        @test length(t_solve["configurations"]) == length(CL53_MEMBER_STEMS)
    end

    @testset "CL53 (f): t_solve.toml has every key: the always-written ones, t_solve_s with target and [chosen] together, no main_report in main mode [closed-loop plan Sec. 2.1, Result and t_solve; W39]" begin
        for key in CL53_ALWAYS_KEYS
            @test haskey(t_solve, key)
        end
        @test t_solve["kind"] == "w21c"
        @test t_solve["mode"] == report_parsed["mode"] == "main"
        @test t_solve["batch"] == batch
        criterion = report_parsed["criterion"]
        @test t_solve["target_s"] == criterion["target_s"]
        @test t_solve["margin_s"] == criterion["margin_s"]
        @test t_solve["fallback_target_s"] == criterion["fallback_target_s"]
        @test t_solve["fallback_margin_s"] == criterion["fallback_margin_s"]
        @test t_solve["delay_model_status"] in ("admissible", "refused", "not qualifying", "negative coefficient", "not evaluated")
        @test haskey(t_solve, "target") == haskey(t_solve, "t_solve_s")
        @test haskey(t_solve, "chosen") == haskey(t_solve, "t_solve_s")
        if haskey(t_solve, "chosen")
            @test all(key -> haskey(t_solve["chosen"], key), ("search", "block_size", "workers"))
        end
        get(t_solve, "target", nothing) == "fallback 10 s" && @test haskey(t_solve, "confirmed")
        @test !haskey(t_solve, "main_report")
    end

    snapshot_output = joinpath(mktempdir(), "closed_loop_t_solve_january.toml")
    report_copy = cl53_clean_copy(report_directory)
    returned = call_sandbox(shared_sandbox(CL53_SNAPSHOT_TOOL), :main, report_copy, snapshot_output)

    @testset "CL53 (g): the snapshot is written to the temporary file: the report's run ID, the SHA-256 of its t_solve.toml and its entries unchanged [closed-loop plan W39; W21b snapshot]" begin
        @test returned == snapshot_output
        @test isfile(snapshot_output)
        snapshot = TOML.parsefile(snapshot_output)
        @test snapshot["run_id"] == basename(report_directory)
        @test snapshot["t_solve_toml_sha256"] == bytes2hex(open(sha256, t_solve_path))
        @test snapshot["timing"] == t_solve
    end

    @testset "CL53 (h): the repository is unchanged by the batch, the report and the snapshot [experiment rules; CL19]" begin
        @test smoke_repository_files(CL53_REPOSITORY) == before
    end
end
