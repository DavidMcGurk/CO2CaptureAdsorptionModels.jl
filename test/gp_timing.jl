# Test list 5 of docs/plans/pse-gaussian-processes.md, Sec. 11.5: the prediction timing of
# M1 (plan Sec. 9): the config checks (TM1), the timed call (TM2), the blocks of test
# samples (TM3), the outputs and their statistics (TM4), the warm-up (TM5) and the
# provenance and hardware record (TM6); test list 10 (Sec. 11.10): the fit runs read from the
# results root in use (RR6). Nothing in the repository changes; runs write under mktempdir().
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using Test
using TOML

@isdefined(gp_point_row) || include("gp_helpers.jl")
@isdefined(gm_fixture) || include("gp_experiment_helpers.jl")
@isdefined(rr_results_root) || include("gp_results_root_helpers.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))

const GT_OUTPUTS = ("config.toml", "provenance.toml", "timing.csv", "summary.csv", "blocks.csv", "hardware.toml")

"""
    gt_sandbox() -> Module

A module holding `experiments/gp_timing.jl` (and the shared GP experiment code it
includes), for calling its functions.
"""
function gt_sandbox()
    sandbox = Module(gensym(:gp_timing))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "gp_timing.jl"))
    return sandbox
end

"""
    gt_call(sandbox::Module, name::Symbol, args::Any...) -> Any

Call the function `name` of `sandbox` with `args`.
"""
gt_call(sandbox::Module, name::Symbol, args::Any...) = Base.invokelatest(Base.invokelatest(getglobal, sandbox, name), args...)

"""
    gt_rows(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file `path` as dictionaries keyed by its header.
"""
function gt_rows(path::AbstractString)
    lines = readlines(path)
    header = split(lines[1], ',')
    return [Dict(String(h) => String(v) for (h, v) in zip(header, split(line, ','))) for line in lines[2:end]]
end

"""
    gt_config(fit_runs::AbstractVector{<:AbstractString}) -> Dict{String, Any}

The committed smoke config with `fit_runs` and this process's Julia thread count.
"""
function gt_config(fit_runs::AbstractVector{<:AbstractString})
    config = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "gp", "timing_smoke.toml"))
    config["inputs"]["fit_runs"] = collect(fit_runs)
    config["execution"]["julia_threads"] = Threads.nthreads()
    return config
end

"""
    gt_run(config::AbstractDict, parent::AbstractString, name::AbstractString) -> String

Write `config` under `parent` and run `experiments/gp_timing.jl` on it with the results
root `parent/name`; returns the run directory.
"""
function gt_run(config::AbstractDict, parent::AbstractString, name::AbstractString)
    path = joinpath(parent, "$name.toml")
    open(io -> TOML.print(io, config), path, "w")
    sandbox = gt_sandbox()
    main = Base.invokelatest(getglobal, sandbox, :main)
    return Base.invokelatest(main, path; root = mkpath(joinpath(parent, name)))
end

# One smoke fit (gp_fit.jl on the fixture launch) and one timing run on it, shared by the
# test sets below; a second timing run in another results root for TM6.
const GT_PARENT = mktempdir()
const GT_FIT = gm_smoke("gp_fit.jl", "fit_smoke.toml", joinpath(GT_PARENT, "fit"))
const GT_CONFIG = gt_config([GT_FIT])
const GT_FIRST = gt_run(GT_CONFIG, GT_PARENT, "first")

@testset "TM1: the timing config is checked, a fit other than M1 is refused, before any run directory [plan Sec. 9; experiment rules]" begin
    sandbox = gt_sandbox()
    settings = gt_call(sandbox, :timing_settings, GT_CONFIG)
    @test settings.block_sizes == GT_CONFIG["timing"]["block_sizes"]
    @test settings.warmup == GT_CONFIG["timing"]["warmup"] && settings.repeats == GT_CONFIG["timing"]["repeats"]
    @test settings.fit_runs == [GT_FIT]
    bad = Function[
        c -> c["extra"] = 1,
        c -> c["timing"]["extra"] = 1,
        c -> c["inputs"]["extra"] = 1,
        c -> delete!(c["timing"], "repeats"),
        c -> delete!(c["timing"], "warmup"),
        c -> delete!(c["timing"], "block_sizes"),
        c -> delete!(c["inputs"], "fit_runs"),
        c -> delete!(c, "seed"),
        c -> c["timing"]["block_sizes"] = [2, 1],
        c -> c["timing"]["block_sizes"] = [1, 1],
        c -> c["timing"]["block_sizes"] = [0, 1],
        c -> c["timing"]["block_sizes"] = Int[],
        c -> c["timing"]["block_sizes"] = [1.5, 2],
        c -> c["timing"]["warmup"] = 0,
        c -> c["timing"]["repeats"] = 0,
        c -> c["timing"]["repeats"] = 2.5,
        c -> c["inputs"]["fit_runs"] = String[],
        c -> c["inputs"]["fit_runs"] = [GT_FIT, GT_FIT],
        c -> c["execution"]["blas_threads"] = 2,
    ]
    for change in bad
        config = deepcopy(GT_CONFIG)
        change(config)
        @test_throws ArgumentError gt_call(sandbox, :timing_settings, config)
    end
    # A fit of another kind: the same run directory with kind M3 in fit.toml.
    mktempdir() do parent
        other = joinpath(parent, "fit_m3")
        cp(GT_FIT, other)
        record = TOML.parsefile(joinpath(other, "fit.toml"))
        record["kind"] = "M3"
        open(io -> TOML.print(io, record), joinpath(other, "fit.toml"), "w")
        @test_throws ArgumentError gt_run(gt_config([other]), parent, "refused")
        @test isempty(readdir(joinpath(parent, "refused")))
        # A configuration error is refused before a run directory, too.
        config = gt_config([GT_FIT])
        config["timing"]["repeats"] = 0
        @test_throws ArgumentError gt_run(config, parent, "refused_config")
        @test isempty(readdir(joinpath(parent, "refused_config")))
    end
end

@testset "TM2: each block's predictions in blocks.csv are predict_gp of the restored fit on its rows, exactly [plan Sec. 9; construction]" begin
    sandbox = gt_sandbox()
    restored = gt_call(sandbox, :restore_fit_run, GT_FIT, "/")
    samples = gt_call(sandbox, :test_samples, restored.runs)
    by_key = Dict((s.run_id, s.cycle, s.point) => s for s in samples)
    rows = gt_rows(joinpath(GT_FIRST, "blocks.csv"))
    for w in GT_CONFIG["timing"]["block_sizes"]
        block = sort!(filter(r -> r["w"] == string(w), rows); by = r -> parse(Int, r["position"]))
        @test length(block) == w
        chosen = [by_key[(r["run_id"], parse(Int, r["cycle"]), parse(Int, r["point"]))] for r in block]
        p = predict_gp(restored.fit, gt_call(sandbox, :gp_input_matrix, chosen, restored.fit.inputs), nothing)
        @test parse.(Float64, [r["mean"] for r in block]) == p.mean
        @test parse.(Float64, [r["sd"] for r in block]) == p.sd
    end
end

@testset "TM3: blocks are w distinct test samples drawn by timing_blocks from the run's seeded generator [construction]" begin
    sandbox = gt_sandbox()
    restored = gt_call(sandbox, :restore_fit_run, GT_FIT, "/")
    samples = gt_call(sandbox, :test_samples, restored.runs)
    sizes = GT_CONFIG["timing"]["block_sizes"]
    blocks = gt_call(sandbox, :timing_blocks, length(samples), sizes, run_rng(GT_CONFIG))
    @test length.(blocks) == sizes
    @test all(b -> allunique(b) && all(i -> 1 <= i <= length(samples), b), blocks)
    @test blocks == gt_call(sandbox, :timing_blocks, length(samples), sizes, run_rng(GT_CONFIG))
    @test blocks != gt_call(sandbox, :timing_blocks, length(samples), sizes, StableRNG(GT_CONFIG["seed"] + 1))
    rows = gt_rows(joinpath(GT_FIRST, "blocks.csv"))
    for (w, b) in zip(sizes, blocks)
        written = [(r["run_id"], parse(Int, r["cycle"]), parse(Int, r["point"])) for r in sort!(filter(r -> r["w"] == string(w), rows); by = r -> parse(Int, r["position"]))]
        @test written == [(samples[i].run_id, samples[i].cycle, samples[i].point) for i in b]
    end
    # Every written sample is from the split's test runs.
    test_ids = Set(s.run_id for s in samples)
    @test all(r -> r["run_id"] in test_ids, rows)
    @test test_ids == Set(i.run_id for i in restored.runs.infos if i.stem in restored.runs.test)
    @test_throws ArgumentError gt_call(sandbox, :timing_blocks, 3, [1, 4], StableRNG(1))
end

@testset "TM4: timing.csv, summary.csv and timing_statistics; M1 rows have physics none and share 0 [construction]" begin
    sandbox = gt_sandbox()
    # Listed by hand: sorted 1..10, median (5 + 6) / 2, the 10th and 90th percentiles the
    # 1st and 9th values (empirical_quantile: smallest value with ECDF >= q).
    s = gt_call(sandbox, :timing_statistics, [3.0, 1.0, 4.0, 10.0, 5.0, 9.0, 2.0, 6.0, 8.0, 7.0])
    @test (s.median, s.min, s.max, s.p10, s.p90) == (5.5, 1.0, 10.0, 1.0, 9.0)
    sizes = GT_CONFIG["timing"]["block_sizes"]
    repeats = GT_CONFIG["timing"]["repeats"]
    timing = gt_rows(joinpath(GT_FIRST, "timing.csv"))
    @test length(timing) == length(sizes) * repeats
    seconds = parse.(Float64, [r["seconds"] for r in timing])
    @test all(isfinite, seconds) && all(>(0), seconds)
    summary = gt_rows(joinpath(GT_FIRST, "summary.csv"))
    @test length(summary) == length(sizes)
    for w in sizes
        mine = parse.(Float64, [r["seconds"] for r in timing if r["w"] == string(w)])
        @test length(mine) == repeats
        @test [r["repeat"] for r in timing if r["w"] == string(w)] == string.(1:repeats)
        row = only(filter(r -> r["w"] == string(w), summary))
        st = gt_call(sandbox, :timing_statistics, mine)
        @test parse(Float64, row["median_s"]) == st.median
        @test parse(Float64, row["min_s"]) == st.min && parse(Float64, row["max_s"]) == st.max
        @test parse(Float64, row["p10_s"]) == st.p10 && parse(Float64, row["p90_s"]) == st.p90
        @test parse(Float64, row["median_per_candidate_s"]) == st.median / w
        @test row["kind"] == "M1" && row["physics"] == "none" && parse(Float64, row["physics_s"]) == 0.0
        @test row["fit_run"] == basename(GT_FIT) && parse(Int, row["repeats"]) == repeats
        @test parse(Int, row["warmup"]) == GT_CONFIG["timing"]["warmup"]
    end
end

@testset "TM5: the timed function is called warmup + repeats times and only the last repeats are timed [construction]" begin
    sandbox = gt_sandbox()
    calls = Ref(0)
    slow_from = 4
    # Calls 1-3 (the warm-up) sleep; the timed calls do not, so a timed warm-up would show.
    call = () -> (calls[] += 1; calls[] < slow_from && sleep(0.05); calls[])
    r = gt_call(sandbox, :time_block, call, 3, 5)
    @test calls[] == 8
    @test length(r.seconds) == 5
    @test all(<(0.05), r.seconds)
    @test r.result == 8
end

@testset "TM6: hardware.toml and a second root: same blocks.csv byte for byte, same timing rows apart from the times [experiment rules; online timing rule]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    before = smoke_repository_files(repository)
    second = gt_run(GT_CONFIG, GT_PARENT, "second")
    @test smoke_repository_files(repository) == before
    for file in GT_OUTPUTS
        @test isfile(joinpath(GT_FIRST, file))
    end
    @test sort(readdir(GT_FIRST)) == sort(readdir(second))
    @test read(joinpath(GT_FIRST, "blocks.csv")) == read(joinpath(second, "blocks.csv"))
    strip_times = (path::AbstractString) -> [(r["fit_run"], r["output"], r["w"], r["repeat"]) for r in gt_rows(path)]
    @test strip_times(joinpath(GT_FIRST, "timing.csv")) == strip_times(joinpath(second, "timing.csv"))
    h = TOML.parsefile(joinpath(GT_FIRST, "hardware.toml"))
    @test h["cpu_model"] == Sys.cpu_info()[1].model && !isempty(h["cpu_model"])
    @test h["cpu_threads"] == Sys.CPU_THREADS
    @test h["julia_version"] == string(VERSION)
    @test h["blas_threads"] == 1 && h["julia_threads"] == Threads.nthreads()
    @test !isempty(h["blas_config"])
    @test h["warmup"] == GT_CONFIG["timing"]["warmup"] && h["repeats"] == GT_CONFIG["timing"]["repeats"]
    @test h["fit_runs"] == [basename(GT_FIT)]
end

@testset "RR6: the timing smoke run with its fit run a relative results/ path reads it from RESULTS_ROOT, writes its run there and names the same fit run as the absolute-path run, with the same blocks; its times compared in count and columns only [PSE GP plan test list 10, RR6]" begin
    mktempdir() do parent
        results = rr_results_root(parent)
        # The fit and its fixture launch under the results root.
        fixture_parent = mkpath(joinpath(results, "fits"))
        launch = gm_fixture(fixture_parent)
        fit = gm_smoke("gp_fit.jl", "fit_smoke.toml", fixture_parent; fixture = _ -> launch)
        with_absolute = gt_run(gt_config([fit]), parent, "absolute")
        # The fit's own config then names its launch by results/ paths too, readable only
        # through the results root.
        fit_relative = Dict(k => rr_relative(v, results) for (k, v) in launch)
        relative = rr_relative(fit, results)
        @test all(rr_absent, [relative; collect(values(fit_relative))])
        rr_relocate!(joinpath(fit, "config.toml"), fit_relative)
        path = rr_write(joinpath(parent, "relative.toml"), gt_config([relative]))
        with_relative = rr_run("gp_timing.jl", path, results)
        @test dirname(with_relative) == results
        @test TOML.parsefile(joinpath(with_relative, "config.toml"))["inputs"] == TOML.parsefile(path)["inputs"]
        @test sort(readdir(with_relative)) == sort(collect(GT_OUTPUTS))
        @test TOML.parsefile(joinpath(with_relative, "hardware.toml"))["fit_runs"] == TOML.parsefile(joinpath(with_absolute, "hardware.toml"))["fit_runs"] == [basename(fit)]
        # The blocks are drawn from the seed and predicted without timing: byte for byte.
        @test read(joinpath(with_relative, "blocks.csv")) == read(joinpath(with_absolute, "blocks.csv"))
        # timing.csv and summary.csv: the same header and row count, and every column equal
        # but the wall-clock ones (timing.csv seconds; summary.csv median_s, min_s, max_s,
        # p10_s, p90_s, median_per_candidate_s and physics_s).
        for file in ("timing.csv", "summary.csv")
            a, b = readlines(joinpath(with_absolute, file)), readlines(joinpath(with_relative, file))
            @test a[1] == b[1] && length(a) == length(b)
        end
        untimed_timing = (dir::AbstractString) -> [(r["fit_run"], r["output"], r["w"], r["repeat"]) for r in gt_rows(joinpath(dir, "timing.csv"))]
        @test untimed_timing(with_relative) == untimed_timing(with_absolute)
        untimed = (dir::AbstractString) -> [(r["fit_run"], r["output"], r["kind"], r["w"], r["warmup"], r["repeats"], r["physics"]) for r in gt_rows(joinpath(dir, "summary.csv"))]
        @test untimed(with_relative) == untimed(with_absolute)
        @test all(r -> r["fit_run"] == basename(fit), gt_rows(joinpath(with_relative, "timing.csv")))
    end
end
