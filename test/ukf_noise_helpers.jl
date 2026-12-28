# Helpers of the UKF gate tests UF33-UF46 of docs/plans/mpc-ukf-filter.md (test/ukf_noise.jl,
# test/ukf_noise_smoke.jl, test/d033_check.jl): the paths of the noise script
# experiments/ukf_noise.jl, the D033 check experiments/d033_check.jl and their configs; the
# scripts' functions in shared sandboxes; the N = 5 models of the fixture's case; the smoke
# runs the tests share (a closed-loop run from the plant's Newton start, the source of the
# start profiles and the controller, and three mpc_training smoke runs at two mismatch
# levels), made once per process in temporary results roots; fabricated training run
# directories (no simulation) for the sampling rows; and the round-off bounds of
# `restrict_state` on equal grids. Holds no test sets (test/groups.jl, the helper-only rule).
using CO2CaptureAdsorptionModels
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))
@isdefined(cl_config) || include("closed_loop_helpers.jl")
@isdefined(driver_inputs) || include(joinpath("plant", "driver_helpers.jl"))

if !@isdefined(UN_RUNS)
    const UN_ROOT = pkgdir(CO2CaptureAdsorptionModels)
    const UN_SCRIPT = joinpath(UN_ROOT, "experiments", "ukf_noise.jl")
    const UN_D033_SCRIPT = joinpath(UN_ROOT, "experiments", "d033_check.jl")
    const UN_TRAINING_SCRIPT = joinpath(UN_ROOT, "experiments", "mpc_training.jl")
    const UN_CONFIGS = joinpath(UN_ROOT, "experiments", "configs")
    const UN_SMOKE = joinpath(UN_CONFIGS, "ukf_noise_smoke.toml")
    const UN_SMOKE_CLOSED_LOOP = joinpath(UN_CONFIGS, "ukf_noise", "smoke_closed_loop.toml")
    const UN_REAL = joinpath(UN_CONFIGS, "ukf_noise.toml")
    const UN_D033_SMOKE = joinpath(UN_CONFIGS, "d033_check_smoke.toml")
    const UN_D033_REAL = joinpath(UN_CONFIGS, "d033_check.toml")
    const UN_FIG3 = joinpath(UN_ROOT, "docs", "sources", "krishnamurthy2014_fig3.toml")
    const UN_TRAINING_SMOKE = joinpath(UN_CONFIGS, "mpc_training_smoke.toml")
    # The outputs of a noise run (UF41) and of a D033 check run (UF45); the files that
    # record time or the machine are left out of the byte comparison.
    const UN_OUTPUTS = (
        "noise.toml", "p0.csv", "start_gap.csv", "q.csv", "q_by_step.csv", "q_fallback.csv", "q_samples.csv", "q_covariance.csv",
        "q_eigenvalues.csv", "q_moment_matrix.csv", "sample_counts.csv", "runs.csv", "mismatch.csv", "config.toml", "provenance.toml",
    )
    const UN_D033_OUTPUTS = ("d033.toml", "d033_moments.csv", "config.toml", "provenance.toml")
    const UN_TIMED_OUTPUTS = ("provenance.toml", "timing.csv", "load_timing.toml")
    # The training smoke runs: directory name in the smoke root => plant of
    # ukf_noise/smoke_run_list.toml, its departures and seed (smoke inputs).
    const UN_TRAINING_RUNS = (
        ukf_noise_smoke_mild = (plant = "mild_a", departures = Dict("b_0" => Dict("CO2" => 1.02)), seed = 11),
        ukf_noise_smoke_severe_a = (plant = "severe_a", departures = Dict("b_0" => Dict("CO2" => 1.1), "q_sd" => Dict("CO2" => 0.9)), seed = 12),
        ukf_noise_smoke_severe_b = (plant = "severe_b", departures = Dict("b_0" => Dict("CO2" => 0.9)), seed = 13),
    )
    # Runs made once per process, by name.
    const UN_RUNS = Dict{String, Any}()
end

"""
    un_sandbox() -> Module

The noise script experiments/ukf_noise.jl in its shared sandbox.
"""
un_sandbox() = shared_sandbox(UN_SCRIPT)

"""
    un_call(name::Symbol, args::Any...) -> Any

The noise script's function `name` called with `args` in the latest world.
"""
un_call(name::Symbol, args::Any...) = Base.invokelatest(sandbox_global(un_sandbox(), name), args...)

"""
    d033_call(name::Symbol, args::Any...) -> Any

The D033 check script's function `name` called with `args` in the latest world.
"""
d033_call(name::Symbol, args::Any...) = Base.invokelatest(sandbox_global(shared_sandbox(UN_D033_SCRIPT), name), args...)

"""
    un_model(ncells::Integer) -> CycleModel

A new model of the plant fixture's case (`driver_inputs`) on `ncells` cells with the plant
test numerics of `PLANT_NUMERICS` (all but the cell count), fresh simulator. Test inputs.
"""
function un_model(ncells::Integer)
    (; p) = driver_inputs()
    (; max_dt, first_dt, min_dt, nonlinear_tolerance) = PLANT_NUMERICS
    return cycle_model(p; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator = :fresh, bounds = plant_bounds(p))
end

"""
    un_bed(P::AbstractVector{<:Real}, y_CO2::AbstractVector{<:Real}, q_CO2::AbstractVector{<:Real}, q_N2::AbstractVector{<:Real}, T::AbstractVector{<:Real}) -> BedState{Float64}

A bed of the given cell values (Pa, 1, mol m⁻³, K), y_N2 = 1 - y_CO2 and T_w = T (the
profiles' rule, open point 5).
"""
function un_bed(
        P::AbstractVector{<:Real}, y_CO2::AbstractVector{<:Real}, q_CO2::AbstractVector{<:Real},
        q_N2::AbstractVector{<:Real}, T::AbstractVector{<:Real},
    )
    y = Float64[transpose(y_CO2); transpose(1 .- y_CO2)]
    q = Float64[transpose(q_CO2); transpose(q_N2)]
    return BedState{Float64}(Float64.(P), y, q, Float64.(T), Float64.(T))
end

"""
    un_restrict_bound(bed::BedState) -> Vector{Float64}

A first-order bound, per entry of `to_unconstrained`'s 6N vector, on |z(restrict_state(bed))
- z(bed)| when the fine and coarse grids are equal (every weight 1), counted from the
operations of `restrict_state` (mapping.jl:118-145) and of the transforms:
- log P: P_c = R T_c (c̄_1 + c̄_2) with n = P/(R T) (2 roundings), c̄_i = y_i n (1), their sum
  (1), y_1 + y_2 = 1 to 1 ulp (1), T_c (4, below) and R T_c times the sum (2): 11 relative,
  plus one rounding of each log, 2 eps(|log P|);
- logit y_CO2: the smaller fraction's b + n (y − b)/n (4 roundings, absolute ≤ 4 eps), the
  other one minus it (1): |Δy| ≤ 5 eps, so |Δlogit| ≤ 5 eps/(y (1 − y)) + 2 eps(|logit y|);
- log q_i: b + (q − b) (2 roundings): 2 eps + 2 eps(|log q|);
- T: b + (C (T − b))/C (4 roundings): 4 eps(T); T_w: b + (T_w − b) (2): 2 eps(T_w);
each with a factor 2 for the first-order neglect. eps = eps(Float64).
"""
function un_restrict_bound(bed::BedState)
    e = eps(Float64)
    N = length(bed.P)
    logit = (y::Real) -> log(y) - log1p(-y)
    bound = Vector{Float64}(undef, 6 * N)
    for j in 1:N
        y = bed.y[1, j]
        bound[j] = 2 * (11 * e + 2 * eps(abs(log(bed.P[j]))))
        bound[N + j] = 2 * (5 * e / (y * (1 - y)) + 2 * eps(abs(logit(y))))
        bound[2N + j] = 2 * (2 * e + 2 * eps(abs(log(bed.q[1, j]))))
        bound[3N + j] = 2 * (2 * e + 2 * eps(abs(log(bed.q[2, j]))))
        bound[4N + j] = 2 * 4 * eps(bed.T[j])
        bound[5N + j] = 2 * 2 * eps(bed.T_w[j])
    end
    return bound
end

"""
    un_source_run() -> String

The closed-loop smoke run that serves as the noise script's and the D033 check's source:
ukf_noise/smoke_closed_loop.toml (N = 10 plant, N = 5 controller, from the plant's Newton
start with the `[css]` of css_cycle_smoke.toml, as TD17; one cycle, no warm-up) with
`[estimator] kind = "no_correction"`, so that it is the smoke closed-loop config's run
setup outside `[estimator]`; its run directory in a temporary results root. Run on the
first call.
"""
function un_source_run()
    return get!(UN_RUNS, "source") do
        config = cl_config(; source = UN_SMOKE_CLOSED_LOOP) do parsed
            parsed["estimator"] = Dict{String, Any}("kind" => "no_correction")
        end
        cl_main(config, mktempdir())
    end
end

"""
    un_smoke_interval() -> Float64

The update interval of the smoke closed-loop config, update_every × sampling_interval (s),
read from the file.
"""
function un_smoke_interval()
    parsed = TOML.parsefile(UN_SMOKE_CLOSED_LOOP)
    return parsed["estimator"]["ukf"]["update_every"] * parsed["measurements"]["sampling_interval"]
end

"""
    un_training_run(name::Symbol) -> String

The mpc_training smoke run `name` of `UN_TRAINING_RUNS`: mpc_training_smoke.toml (N = 10,
three cycles, the first a warm-up) with the run's seed and `[departures] isotherm` factors,
in a temporary results root; its run directory. Run on the first call.
"""
function un_training_run(name::Symbol)
    return get!(UN_RUNS, String(name)) do
        spec = UN_TRAINING_RUNS[name]
        parsed = TOML.parsefile(UN_TRAINING_SMOKE)
        parsed["execution"]["julia_threads"] = Threads.nthreads()
        parsed["seed"] = spec.seed
        parsed["departures"] = Dict{String, Any}("isotherm" => deepcopy(spec.departures))
        config = joinpath(mktempdir(), "$(name).toml")
        open(io -> TOML.print(io, parsed), config, "w")
        withenv("RESULTS_ROOT" => mktempdir()) do
            Base.invokelatest(sandbox_global(shared_sandbox(UN_TRAINING_SCRIPT), :main), config)
        end
    end
end

"""
    un_smoke_root(; d033::Bool = false) -> String

A new temporary results root holding copies of the smoke runs under the directory names
the smoke configs read: for ukf_noise_smoke.toml the source run as `ukf_noise_smoke_source`
and each training run of `UN_TRAINING_RUNS` under its name; with `d033`, only the source
run, as `d033_check_smoke_source`.
"""
function un_smoke_root(; d033::Bool = false)
    root = mktempdir()
    if d033
        cp(un_source_run(), joinpath(root, "d033_check_smoke_source"))
    else
        cp(un_source_run(), joinpath(root, "ukf_noise_smoke_source"))
        for name in keys(UN_TRAINING_RUNS)
            cp(un_training_run(name), joinpath(root, String(name)))
        end
    end
    return root
end

"""
    un_smoke_config(change::Function; source::AbstractString = UN_SMOKE) -> String

A copy of the smoke config at `source` with this session's julia_threads, changed by
`change(parsed)`, in a new temporary directory under the same file name.
"""
function un_smoke_config(change::Function; source::AbstractString = UN_SMOKE)
    parsed = TOML.parsefile(source)
    parsed["execution"]["julia_threads"] = Threads.nthreads()
    change(parsed)
    path = joinpath(mktempdir(), basename(source))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    un_main(script::AbstractString, config::AbstractString, root::AbstractString) -> String

The script's `main(config)` in its shared sandbox with `RESULTS_ROOT` set to `root`; the
run directory.
"""
function un_main(script::AbstractString, config::AbstractString, root::AbstractString)
    return withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(shared_sandbox(script), :main), config)
    end
end

"""
    un_rows(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path` by column name (fields without commas).
"""
un_rows(path::AbstractString) = cl_rows(path)

"""
    un_fabricated_run(root::AbstractString, name::AbstractString; departures::AbstractDict, cycles::Integer = 3, warmup::Integer = 1, finished::Bool = true) -> String

A training run directory `name` in `root` without simulation, for the sampling rows: its
config.toml (mpc_training_smoke.toml with `cycles`, `warmup` and the `[departures]
isotherm` factors `departures`), a provenance with an end time if `finished`, and
points.csv and states_index.csv with, per cycle k, the points (label, step, elapsed s):
cycle_start (press, 0), ads_start (ads, 0), decision (ads, 0.75), decision (ads, 2.2),
recording (ads, 7.3), ads_end (bd, 0), bd_end (evac, 0), cycle_end (press, 0 of cycle k + 1),
on a run clock of 100 s per cycle. 0.75 s lies on the step grid of the smoke numerics
(max_dt 1 s, first_dt 0.05 s, min_dt 2^-6 s: 0, 0.05, 0.15, 0.35, 0.75, 1.55, then the
multiples of max_dt 2, 3, ...; `step_grid`) and 2.2 s and 7.3 s do not. No state file is
written (the sampling reads none).
"""
function un_fabricated_run(
        root::AbstractString, name::AbstractString; departures::AbstractDict, cycles::Integer = 3, warmup::Integer = 1,
        finished::Bool = true,
    )
    directory = mkpath(joinpath(root, name))
    parsed = TOML.parsefile(UN_TRAINING_SMOKE)
    parsed["run"]["cycles"] = cycles
    parsed["run"]["warmup_cycles"] = warmup
    parsed["departures"] = Dict{String, Any}("isotherm" => deepcopy(departures))
    open(io -> TOML.print(io, parsed), joinpath(directory, "config.toml"), "w")
    provenance = Dict{String, Any}("start_time" => "2026-12-28T08:00:00.000Z", "commit" => "0"^40, "seed" => 1)
    finished && (provenance["end_time"] = "2026-12-28T09:00:00.000Z")
    open(io -> TOML.print(io, provenance), joinpath(directory, "provenance.toml"), "w")
    labels = [
        ("cycle_start", "press", 0.0, 0.0), ("ads_start", "ads", 0.0, 20.0), ("decision", "ads", 0.75, 20.75),
        ("decision", "ads", 2.2, 22.2), ("recording", "ads", 7.3, 27.3), ("ads_end", "bd", 0.0, 35.0),
        ("bd_end", "evac", 0.0, 65.0), ("cycle_end", "press", 0.0, 100.0),
    ]
    points = ["cycle,point,label,step,elapsed_s,t_run_s,warmup"]
    index = ["cycle,point,label,file,record,values"]
    for k in 1:cycles, (j, (label, step, elapsed, t)) in enumerate(labels)
        push!(points, "$k,$j,$label,$step,$elapsed,$(100.0 * (k - 1) + t),$(k <= warmup)")
        push!(index, "$k,$j,$label,states_0001.bin,$((k - 1) * length(labels) + j),97")
    end
    write(joinpath(directory, "points.csv"), join(points, '\n') * "\n")
    write(joinpath(directory, "states_index.csv"), join(index, '\n') * "\n")
    return directory
end

"""
    un_largest_remainder(n::Integer, durations::AbstractVector{<:Real}) -> Vector{Int}

`n` samples allocated over steps in proportion to their `durations` (s): each step its
floor of n d_s / Σ d, the rest one each to the largest remainders, ties to the earlier
step. Written here independently of the script.
"""
function un_largest_remainder(n::Integer, durations::AbstractVector{<:Real})
    quota = [n * d / sum(durations) for d in durations]
    counts = floor.(Int, quota)
    order = sortperm(quota .- counts; rev = true, alg = MergeSort)
    for s in order[1:(n - sum(counts))]
        counts[s] += 1
    end
    return counts
end
