# Helpers of the item 2 steady-sensitivity tests (test/input_authority_steady.jl), with no
# test sets: the script's shared sandbox, session copies of the smoke config, refused and
# completed runs under mktempdir() with RESULTS_ROOT, the nominal-point snapshot, and CSV
# readers. The smoke run is made once per process and kept in IA_RUNS.
#
# The interface of experiments/input_authority_steady.jl that the tests call, written
# before the script (test list, item 2, rows IA1 (a)-IA10):
#   steady_settings(config::AbstractDict) -> NamedTuple
#   compose_departures(departures::AbstractVector{<:Pair}, input::AbstractString, s::Real) -> Vector{Pair}
#   perturbed_parameters(p_row::Haghpanah2013Parameters, departures::AbstractVector{<:Pair}, input::AbstractString, s::Real)
#       -> Tuple{Haghpanah2013Parameters, Vector{<:Departure}}  (as apply_departures)
#   steady_process(p::Haghpanah2013Parameters, numerics::NamedTuple, basis::AbstractString, P_H_nom::Real)
#       -> NamedTuple (; process, feed), feed a FeedInput on the molar basis and `nothing` otherwise
#   sensitivity(m_s::Real, m_0::Real, s::Real) -> Real
#   sensitivity_fields(changed::AbstractDict, reference::AbstractDict, s::Real, u_nom::Real, basis::AbstractString)
#       -> AbstractDict, keyed by SENSITIVITIES_HEADER names
#   check_outcome(label::NamedTuple, converged::Bool, fallback::AbstractString) -> Nothing
#   solve_list(settings::NamedTuple) -> Vector{<:NamedTuple}, each entry with `input`, `basis`,
#       `size`, `sign`, `s` (= sign × size), `column` ("plant" or "controller"), `floor`,
#       `numerics` (ncells, max_dt, first_dt, keep_step_pattern, nonlinear_tolerance) and `css`
#       (newton_css_settings); the nominal is input "nominal", size 0.0, sign 0, s 0.0
#   evaluate_steady(run::CO2CaptureAdsorptionModels.Run, settings::NamedTuple, solve::NamedTuple, k::Integer)
#       -> NamedTuple with at least `p`, `applied`, `feed`, `row` (the steady performance row by
#       PERFORMANCE_HEADER name), `converged`, `frozen`, `fallback`; writes iter<k>_* files
#   SENSITIVITIES_HEADER, and main(config_path::AbstractString) -> String.
# Solve k of solve_list writes iter<k>_* and row k of sensitivities.csv. The config holds
# [criteria] (sizes, s_star, f_star; decision 1 of 2026-12-30), [numerics] (plant column),
# [controller] (second column), [css], [[inputs]] (name, and basis for P_H only), [floor]
# (nonlinear_tolerance, confirm_nonlinear_tolerance, [[floor.members]] as [[inputs]]) and
# [departures] operating.t_ads = the snapshot's t_ads_factor.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))

if !@isdefined(IA_RUNS)
    const IA_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
    const IA_SCRIPT = joinpath(IA_REPOSITORY, "experiments", "input_authority_steady.jl")
    const IA_SMOKE = joinpath(IA_REPOSITORY, "experiments", "configs", "input_authority_steady_smoke.toml")
    const IA_RETUNE_SMOKE = joinpath(IA_REPOSITORY, "experiments", "configs", "nominal_retune_smoke.toml")
    # The launch design names the nominal-point snapshot in [case] nominal.
    const IA_LAUNCH = joinpath(IA_REPOSITORY, "tools", "mpc_training_design_launch.toml")
    # The metrics of A (plan Sec. 6.2, amended 2026-12-23), by PERFORMANCE_HEADER name.
    const IA_METRICS = ("purity", "recovery", "E_T_J_per_kg", "productivity_mol_m3_s")
    # Newton-route outputs compared bytewise in IA3 (A); timing.csv holds wall times.
    const IA_NEWTON_FILES = ("performance.csv", "step_end_profiles.csv", "css.csv", "bed_end_flows.csv")
    const IA_RUNS = Dict{String, Any}()
end

"""
    ia_sandbox() -> Module

The shared sandbox of experiments/input_authority_steady.jl.
"""
ia_sandbox() = shared_sandbox(IA_SCRIPT)

"""
    ia_call(name::Symbol, args::Any...) -> Any

Call the script's function `name` with the positional `args` in its shared sandbox.
"""
ia_call(name::Symbol, args::Any...) = call_sandbox(ia_sandbox(), name, args...)

"""
    ia_smoke_config() -> Dict{String, Any}

The committed smoke config, parsed.
"""
ia_smoke_config() = TOML.parsefile(IA_SMOKE)

"""
    ia_config(change::Function) -> String

A copy of the smoke config with this session's `julia_threads`, changed by
`change(parsed)`, written into a new temporary directory under the same file name.
"""
function ia_config(change::Function)
    parsed = ia_smoke_config()
    parsed["execution"]["julia_threads"] = Threads.nthreads()
    change(parsed)
    path = joinpath(mktempdir(), basename(IA_SMOKE))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    ia_main(config::AbstractString) -> NamedTuple

`main(config)` of the script with `RESULTS_ROOT` a new temporary directory:
`(; directory, root, config)`.
"""
function ia_main(config::AbstractString)
    root = mktempdir()
    directory = withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(ia_sandbox(), :main), config)
    end
    return (; directory, root, config)
end

"""
    ia_refusal(config::AbstractString) -> NamedTuple

`main(config)` with `RESULTS_ROOT` a new temporary directory, expected to throw:
`(; error, root)`, `error` the exception or `nothing` if none was thrown.
"""
function ia_refusal(config::AbstractString)
    root = mktempdir()
    error = try
        withenv("RESULTS_ROOT" => root) do
            Base.invokelatest(sandbox_global(ia_sandbox(), :main), config)
        end
        nothing
    catch e
        e
    end
    return (; error, root)
end

"""
    ia_snapshot() -> NamedTuple

The nominal-point snapshot the launch design names: `(; path, spec_value, factor)`, the
row's t_ads (s) of its one departure and its `t_ads_factor` (1).
"""
function ia_snapshot()
    path = joinpath(IA_REPOSITORY, TOML.parsefile(IA_LAUNCH)["case"]["nominal"])
    nominal = TOML.parsefile(path)["nominal"]
    departure = only(nominal["departures"])
    return (; path, spec_value = departure["spec_value"], factor = nominal["t_ads_factor"])
end

"""
    ia_row_parameters(config::AbstractDict) -> Haghpanah2013Parameters

The Table 6 row of the config's `[case] P_L` (Pa), before any departure.
"""
ia_row_parameters(config::AbstractDict) = haghpanah2013_parameters(table6_operating(config["case"]["P_L"]))

"""
    ia_smoke_run() -> NamedTuple

The smoke run of the committed smoke config (session copy), run on first use, with the
repository's files recorded before and after it: `(; directory, root, config, before, after)`.
"""
function ia_smoke_run()
    haskey(IA_RUNS, "smoke") && return IA_RUNS["smoke"]
    before = smoke_repository_files(IA_REPOSITORY)
    run = ia_main(ia_config(parsed::AbstractDict -> nothing))
    IA_RUNS["smoke"] = merge(run, (; before, after = smoke_repository_files(IA_REPOSITORY)))
    return IA_RUNS["smoke"]
end

"""
    ia_table(path::AbstractString) -> NamedTuple

The CSV file at `path`: `(; header, rows)`, each row a vector of its fields as text.
"""
function ia_table(path::AbstractString)
    lines = filter(!isempty, readlines(path))
    return (; header = String.(split(first(lines), ',')), rows = [String.(split(line, ',')) for line in lines[2:end]])
end

"""
    ia_records(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path`, each as a dictionary from column name to text.
"""
function ia_records(path::AbstractString)
    table = ia_table(path)
    return [Dict(zip(table.header, row)) for row in table.rows]
end

"""
    ia_column(path::AbstractString, name::AbstractString) -> Vector{String}

The column `name` of the CSV file at `path`, as text.
"""
function ia_column(path::AbstractString, name::AbstractString)
    table = ia_table(path)
    j = findfirst(==(name), table.header)
    j === nothing && throw(ArgumentError("$path has no column $name"))
    return [row[j] for row in table.rows]
end

"""
    ia_number(text::AbstractString) -> Float64

The number a CSV field holds.
"""
ia_number(text::AbstractString) = parse(Float64, text)

"""
    ia_message(error::Any) -> String

The message of an `ArgumentError`, or an empty string for anything else.
"""
ia_message(error::Any) = error isa ArgumentError ? error.msg : ""
