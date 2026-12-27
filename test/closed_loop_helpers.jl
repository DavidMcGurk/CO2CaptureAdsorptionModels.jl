# Helpers of the closed-loop script's tests (test/closed_loop.jl, test/closed_loop_ukf.jl):
# the script and smoke config paths, the outputs of a run, a changed copy of a smoke config,
# the script's main in the shared sandbox under a temporary results root, the rows of a CSV
# output and the [estimator.ukf] table of test inputs. Holds no test sets.
using CO2CaptureAdsorptionModels
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(CL_RUNS)
    const CL_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "closed_loop.jl")
    const CL_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "closed_loop_smoke.toml")
    const CL_UKF_SMOKE = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "closed_loop_ukf_smoke.toml")
    # Outputs that record time or the machine: left out of the byte comparison of CL19.
    # W21c (W35) adds cycle_end_timing.csv and block_timing.csv, timing files like
    # decision_timing.csv (closed-loop plan Sec. 3, Changes to existing files).
    const CL_TIMED_OUTPUTS = (
        "provenance.toml", "timing.csv", "decision_timing.csv", "load_timing.toml", "controller_css_timing.csv",
        "cycle_end_timing.csv", "block_timing.csv",
    )
    const CL_OUTPUTS = (
        "cycles.csv", "decisions.csv", "candidates.csv", "estimates.csv", "decision_timing.csv", "timing.csv",
        "states_index.csv", "states_0001.bin", "mismatch.toml", "load_timing.toml", "controller_start.bin",
        "controller_css.csv", "config.toml", "provenance.toml", "cycle_end_timing.csv", "block_timing.csv",
    )
    const CL_RUNS = Dict{String, Any}()
end

"""
    cl_config(change::Function; source::AbstractString = CL_SMOKE) -> String

A copy of the smoke config at `source` changed by `change(parsed)` (julia_threads set to
this session's), in a new temporary directory under the same file name.
"""
function cl_config(change::Function; source::AbstractString = CL_SMOKE)
    parsed = TOML.parsefile(source)
    parsed["execution"]["julia_threads"] = Threads.nthreads()
    change(parsed)
    path = joinpath(mktempdir(), basename(source))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    cl_main(config::AbstractString, root::AbstractString) -> String

The script's `main(config)` in the shared sandbox with `RESULTS_ROOT` set to `root`.
"""
function cl_main(config::AbstractString, root::AbstractString)
    return withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(shared_sandbox(CL_SCRIPT), :main), config)
    end
end

"""
    cl_rows(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path`, by column name (no field holds a comma outside quotes
in the columns read here).
"""
function cl_rows(path::AbstractString)
    lines = filter(!isempty, readlines(path))
    header = split(first(lines), ',')
    return [Dict(zip(header, split(line, ','))) for line in lines[2:end]]
end

"""
    cl_ukf!(parsed::AbstractDict; blocks_P0::AbstractVector{<:Real} = [1.0e-4, 1.0e-4, 1.0e-4, 1.0e-4, 1.0, 1.0], blocks_R_v_rate::AbstractVector{<:Real} = [1.0e-6, 1.0e-6, 1.0e-6, 1.0e-6, 1.0e-2, 1.0e-2], R_n::Union{Nothing, AbstractVector{<:Real}} = nothing) -> AbstractDict

`parsed` with `[estimator] kind = "ukf"` and an `[estimator.ukf]` table of test inputs
(not design values): weights (1, 2, 0), one sample per update, and `[estimator.ukf.noise]`
with the given block variances of P0 and R_v_rate and, unless `R_n` is given, the variance
1e-4 for every filter signal of `[measurements]` (2 outlet compositions, the pressures,
the temperatures and, with `wall`, the wall temperatures).
"""
function cl_ukf!(
        parsed::AbstractDict; blocks_P0::AbstractVector{<:Real} = [1.0e-4, 1.0e-4, 1.0e-4, 1.0e-4, 1.0, 1.0],
        blocks_R_v_rate::AbstractVector{<:Real} = [1.0e-6, 1.0e-6, 1.0e-6, 1.0e-6, 1.0e-2, 1.0e-2],
        R_n::Union{Nothing, AbstractVector{<:Real}} = nothing,
    )
    m = parsed["measurements"]
    signals = 2 + length(m["P_positions"]) + length(m["T_positions"]) * (m["wall"] ? 2 : 1)
    parsed["estimator"]["kind"] = "ukf"
    parsed["estimator"]["ukf"] = Dict{String, Any}(
        "alpha" => 1.0, "beta" => 2.0, "kappa" => 0.0, "update_every" => 1,
        "noise" => Dict{String, Any}("P0" => blocks_P0, "R_v_rate" => blocks_R_v_rate, "R_n" => something(R_n, fill(1.0e-4, signals))),
    )
    return parsed
end
