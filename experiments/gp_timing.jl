# Prediction timing of the PSE Gaussian processes (docs/plans/pse-gaussian-processes.md,
# Sec. 9; test list 5, Sec. 11.5). For each fit (restored from its run directory; nothing
# is refitted) and each block size w: w samples of the fit's test runs drawn with the run's
# seeded generator, `warmup` untimed calls of predict_gp on the block, then `repeats`
# timed calls. Writes timing.csv (every timed call), summary.csv (statistics per fit and
# w, with the physics share), blocks.csv (each block's samples and predictions) and
# hardware.toml. Only M1 fits for now: M1 has no physics model, so its physics share is 0;
# the timing of the physics prediction of M2-M4 is not decided (plan Sec. 11.5).
#
#     julia --project experiments/gp_timing.jl experiments/configs/gp/timing_<name>.toml
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root, shuffled_indices
using LinearAlgebra: BLAS
using StableRNGs: StableRNG
using TOML: TOML

Base.include(@__MODULE__, joinpath(@__DIR__, "common", "gp_common.jl"))

const GT_TOP = ("seed", "execution", "inputs", "timing")
const GT_INPUTS = ("fit_runs",)
const GT_TIMING = ("block_sizes", "warmup", "repeats")

"""
    timing_settings(config::AbstractDict) -> NamedTuple

The checked config of a timing run: `fit_runs` (run directories of gp_fit runs, distinct,
at least one), `block_sizes` (positive, strictly increasing integers), `warmup` and
`repeats` (at least 1), `execution` (`blas_threads` must be 1). Refuses unknown or
missing entries.
"""
function timing_settings(config::AbstractDict)
    unknown = setdiff(keys(config), GT_TOP)
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(sort!(collect(unknown)))"))
    CO2CaptureAdsorptionModels.config_seed(config)
    inputs = gp_table(config, "inputs", GT_INPUTS)
    t = gp_table(config, "timing", GT_TIMING)
    fit_runs = inputs["fit_runs"]
    fit_runs isa AbstractVector && !isempty(fit_runs) && all(r -> r isa AbstractString, fit_runs) && allunique(fit_runs) ||
        throw(ArgumentError("config [inputs]: fit_runs must be a non-empty list of distinct run directories, got $(fit_runs)"))
    sizes = t["block_sizes"]
    sizes isa AbstractVector && !isempty(sizes) && all(w -> w isa Integer && w >= 1, sizes) && all(diff(sizes) .> 0) ||
        throw(ArgumentError("config [timing]: block_sizes must be positive, strictly increasing integers, got $(sizes)"))
    count = function (name::AbstractString)
        v = t[name]
        v isa Integer && v >= 1 || throw(ArgumentError("config [timing]: $name must be an integer of at least 1, got $v"))
        return Int(v)
    end
    execution = execution_settings(config)
    execution.blas_threads == 1 || throw(ArgumentError("config [execution]: blas_threads must be 1 for the timing (plan Sec. 11.5), got $(execution.blas_threads)"))
    return (; fit_runs = String.(fit_runs), block_sizes = Int.(sizes), warmup = count("warmup"), repeats = count("repeats"), execution)
end

"""
    timing_blocks(n::Integer, block_sizes::AbstractVector{<:Integer}, rng::StableRNG) -> Vector{Vector{Int}}

For each w of `block_sizes`, in order, w distinct indices of 1:n: the first w of a
permutation drawn from `rng` (`shuffled_indices`). Throws if a w exceeds n.
"""
function timing_blocks(n::Integer, block_sizes::AbstractVector{<:Integer}, rng::StableRNG)
    w_max = maximum(block_sizes)
    w_max <= n || throw(ArgumentError("block size $w_max exceeds the $n test samples"))
    return [shuffled_indices(n, rng)[1:w] for w in block_sizes]
end

"""
    time_block(call::Function, warmup::Integer, repeats::Integer) -> NamedTuple

Call `call()` `warmup` times untimed, then `repeats` times, each timed with `time_ns`.
Returns `seconds` (one per timed call) and the last call's `result`.
"""
function time_block(call::Function, warmup::Integer, repeats::Integer)
    for _ in 1:warmup
        call()
    end
    seconds = Vector{Float64}(undef, repeats)
    result = nothing
    for k in 1:repeats
        t0 = time_ns()
        result = call()
        seconds[k] = (time_ns() - t0) / 1.0e9
    end
    return (; seconds, result)
end

"""
    timing_statistics(seconds::AbstractVector{<:Real}) -> NamedTuple

`median`, `min` and `max` (`run_spread`), and `p10` and `p90` (`empirical_quantile` at
0.1 and 0.9) of `seconds`.
"""
function timing_statistics(seconds::AbstractVector{<:Real})
    s = run_spread(seconds)
    return (; s.median, s.min, s.max, p10 = empirical_quantile(seconds, 0.1), p90 = empirical_quantile(seconds, 0.9))
end

"""
    fit_kind(directory::AbstractString) -> String

The model kind recorded in the `fit.toml` of the gp_fit run `directory`.
"""
fit_kind(directory::AbstractString) = TOML.parsefile(joinpath(directory, "fit.toml"))["kind"]

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Run the timing of the config at `config_path` and return its run directory. The fit runs,
and the paths in their configs, are resolved by `gp_path` with `results_root = root`: a
relative path whose first component is `results` is read from the results root in use,
any other relative path from `repository`.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = timing_settings(config)
    directories = [gp_path(r, repository; results_root = root) for r in settings.fit_runs]
    for d in directories
        kind = fit_kind(d)
        kind == "M1" || throw(ArgumentError("$d: a fit of kind $kind; only M1 is timed until the physics prediction's timing is decided (plan Sec. 11.5)"))
    end
    apply_execution(config)
    restored = [restore_fit_run(d, repository; results_root = root) for d in directories]
    run = start_run("gp_timing", config_path; root, repository)
    rng = run_rng(config)
    timing_rows, summary_rows, block_rows = Vector{Any}[], Vector{Any}[], Vector{Any}[]
    for (d, r) in zip(directories, restored)
        fit, output, name = r.fit, r.settings.model["output"], basename(normpath(d))
        samples = test_samples(r.runs)
        blocks = timing_blocks(length(samples), settings.block_sizes, rng)
        for (w, idx) in zip(settings.block_sizes, blocks)
            chosen = samples[idx]
            X = gp_input_matrix(chosen, fit.inputs)
            t = time_block(() -> predict_gp(fit, X, nothing), settings.warmup, settings.repeats)
            for (k, s) in enumerate(t.seconds)
                push!(timing_rows, Any[name, output, w, k, s])
            end
            st = timing_statistics(t.seconds)
            push!(summary_rows, Any[name, output, string(fit.kind), w, settings.warmup, settings.repeats, st.median, st.min, st.max, st.p10, st.p90, st.median / w, "none", 0.0])
            for (j, s) in enumerate(chosen)
                push!(block_rows, Any[name, output, w, j, s.run_id, s.cycle, s.point, t.result.mean[j], t.result.sd[j]])
            end
        end
    end
    write_output(run, "timing.csv", gp_csv(["fit_run", "output", "w", "repeat", "seconds"], timing_rows))
    summary_header = ["fit_run", "output", "kind", "w", "warmup", "repeats", "median_s", "min_s", "max_s", "p10_s", "p90_s", "median_per_candidate_s", "physics", "physics_s"]
    write_output(run, "summary.csv", gp_csv(summary_header, summary_rows))
    write_output(run, "blocks.csv", gp_csv(["fit_run", "output", "w", "position", "run_id", "cycle", "point", "mean", "sd"], block_rows))
    hardware = Dict{String, Any}(
        "cpu_model" => Sys.cpu_info()[1].model, "cpu_threads" => Sys.CPU_THREADS, "julia_version" => string(VERSION),
        "blas_config" => string(BLAS.get_config()), "blas_threads" => BLAS.get_num_threads(), "julia_threads" => Threads.nthreads(),
        "warmup" => settings.warmup, "repeats" => settings.repeats, "fit_runs" => [basename(normpath(d)) for d in directories],
    )
    write_output(run, "hardware.toml", sprint(TOML.print, hardware))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[1])
end
