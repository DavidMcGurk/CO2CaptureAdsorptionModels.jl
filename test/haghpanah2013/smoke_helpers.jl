# Helpers of the smoke-run tests (test/haghpanah2013/smoke.jl) that hold no test sets, so
# that a file run on its own (a validation-tier file, for example), or in another process
# group of the fast tier, can load them without running smoke.jl's tests: the session
# configs, the run and its checks, the CSV readers, and the EB20 and EB21 helpers.
# SMOKE_RUNS is declared here but filled only by smoke.jl's test sets.
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using Test
using TOML

isdefined(@__MODULE__, :haghpanah2013_fixtures) || include("fixtures.jl")
@isdefined(call_sandbox) || include("../sandbox.jl")

"""
    smoke_repository_files(root::AbstractString) -> Dict{String, Tuple{Float64, Int64}}

The modification time and size of every file under the repository `root`, keyed by its
path relative to `root`, leaving out git's own directory, the editor's state and the
untracked working state of the plans (`docs/plans/local/`).
"""
function smoke_repository_files(root::AbstractString)
    # .git, .claude/.cache, .DS_Store and the sessions' plan state files in docs/plans/local
    # change outside the code under test.
    skipped = (joinpath(root, ".git"), joinpath(root, ".claude", ".cache"), joinpath(root, "docs", "plans", "local"))
    files = Dict{String, Tuple{Float64, Int64}}()
    for (path, _, names) in walkdir(root)
        any(dir -> path == dir || startswith(path, joinpath(dir, "")), skipped) && continue
        for name in names
            name == ".DS_Store" && continue
            file = joinpath(path, name)
            info = stat(file)
            files[relpath(file, root)] = (info.mtime, Int64(info.size))
        end
    end
    return files
end

# The smoke configs as committed set [execution] julia_threads = 1 and blas_threads = 1,
# and the scripts refuse a config whose julia_threads differs from Threads.nthreads()
# (A2b W7). Pkg.test passes the session's thread count on to the tests, so the smoke runs
# use copies with this session's julia_threads (`smoke_session_config`), and smoke.jl's
# first test set checks the committed values.
const SMOKE_CONFIGS = (
    "breakthrough_smoke.toml", "breakthrough_chunked_smoke.toml", "cycle_smoke.toml", "profile_smoke.toml",
    "css_cost_probe_smoke.toml", "x2d_productivity_basis_smoke.toml", "x2b_exit_velocity_smoke.toml",
    "x2c_front_time_smoke.toml", "css_cycle_smoke.toml", "x1_report_smoke.toml", "mpc_training_smoke.toml",
    "mpc_training_mismatch_smoke.toml", "mpc_training_report_smoke.toml", "nominal_retune_smoke.toml", "ward2022_comparison_smoke.toml",
    "omega_pulse_smoke.toml", "closed_loop_smoke.toml", "decision_timing_smoke.toml", "closed_loop_report_smoke.toml",
    "mpc_predictions_smoke.toml", "predict_timing_smoke.toml", "boundary_effect_smoke.toml",
)

"""
    smoke_session_config(config::AbstractString) -> String

A copy of the config at `config`, written into a new temporary directory under the same
file name, with `[execution] julia_threads` set to this session's `Threads.nthreads()`
and every other entry as it is. Return its path.
"""
function smoke_session_config(config::AbstractString)
    parsed = TOML.parsefile(config)
    parsed["execution"]["julia_threads"] = Threads.nthreads()
    path = joinpath(mktempdir(), basename(config))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

if !@isdefined(SMOKE_RUNS)
    # Run directory of each smoke run of this tier, keyed by script name.
    const SMOKE_RUNS = Dict{String, String}()
    # The session config each of those runs was made from (`smoke_session_config`), with the
    # same keys, so that a test reusing a run can apply `smoke_run_checks` to it.
    const SMOKE_SESSION_CONFIGS = Dict{String, String}()
end

"""
    smoke_csv_numbers(path::AbstractString) -> Vector{Float64}

Every comma-separated field of the file at `path` that parses as a number, `NaN` and
`Inf` included, so that a non-finite output is not lost.
"""
function smoke_csv_numbers(path::AbstractString)
    numbers = Float64[]
    for line in eachline(path), field in split(line, ',')
        number = tryparse(Float64, strip(field))
        number === nothing || push!(numbers, number)
    end
    return numbers
end

"""
    smoke_csv_column(path::AbstractString, name::AbstractString) -> Union{Nothing, Vector{String}}

The fields of the column headed `name` in the comma-separated file at `path`, below its
header line, or `nothing` if the header has no such column.
"""
function smoke_csv_column(path::AbstractString, name::AbstractString)
    lines = filter(!isempty, readlines(path))
    isempty(lines) && return nothing
    column = findfirst(==(name), strip.(split(first(lines), ',')))
    column === nothing && return nothing
    return [String(strip(split(line, ',')[column])) for line in lines[2:end]]
end

"""
    smoke_run(script::AbstractString, config::AbstractString, root::AbstractString) -> String

Include the experiment `script` into a fresh module and call its `main(config)`, with
`RESULTS_ROOT` set to `root` throughout. Return what `main` returns, the run directory.
"""
function smoke_run(script::AbstractString, config::AbstractString, root::AbstractString)
    return withenv("RESULTS_ROOT" => root) do
        sandbox = Module(gensym(:smoke))
        Base.include(sandbox, script)
        # Core.eval both finds and calls `main` in the latest world, after the include.
        Core.eval(sandbox, Expr(:call, :main, config))
    end
end

"""
    smoke_run_checks(directory::AbstractString, root::AbstractString, config::AbstractString) -> Nothing

The checks every smoke run passes: the run directory is the only entry of the temporary
results `root`; it holds the config copy and a finished provenance record with the
config's seed and an empty departures list; it holds at least one CSV output, and every
number in its CSV outputs is finite.
"""
function smoke_run_checks(directory::AbstractString, root::AbstractString, config::AbstractString)
    @test isdir(directory)
    @test realpath(dirname(directory)) == realpath(root)
    @test readdir(root) == [basename(directory)]
    @test read(joinpath(directory, "config.toml")) == read(config)
    record = TOML.parsefile(joinpath(directory, "provenance.toml"))
    @test record["seed"] == TOML.parsefile(config)["seed"]
    @test haskey(record, "end_time")
    @test get(record, "departures", nothing) isa AbstractVector
    @test isempty(get(record, "departures", [nothing]))
    outputs = filter(endswith(".csv"), readdir(directory))
    @test !isempty(outputs)
    for output in outputs
        numbers = smoke_csv_numbers(joinpath(directory, output))
        @test !isempty(numbers)
        @test all(isfinite, numbers)
    end
    return nothing
end

"""
    smoke_config_without(config::AbstractString, table::AbstractString, key::Union{AbstractString, Nothing}) -> String

A copy of the config at `config`, written into a new temporary directory, without the
entry `key` of `[table]`, or without the whole table if `key` is `nothing`, and otherwise
as `smoke_session_config` writes it. Return its path.
"""
function smoke_config_without(config::AbstractString, table::AbstractString, key::Union{AbstractString, Nothing})
    parsed = TOML.parsefile(smoke_session_config(config))
    key === nothing ? delete!(parsed, table) : delete!(parsed[table], key)
    path = joinpath(mktempdir(), basename(config))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    smoke_csv_table(path::AbstractString) -> NamedTuple

The comma-separated file at `path` as `(; header, rows)`: the column names and each
following non-empty line split into its fields.
"""
function smoke_csv_table(path::AbstractString)
    lines = filter(!isempty, readlines(path))
    header = isempty(lines) ? String[] : String.(split(first(lines), ','))
    rows = [String.(split(line, ',')) for line in lines[2:end]]
    return (; header, rows)
end

"""
    smoke_csv_values(table::NamedTuple, name::AbstractString, T::Type{<:Real}) -> Vector

The column `name` of a `smoke_csv_table` result, parsed as `T`.
"""
function smoke_csv_values(table::NamedTuple, name::AbstractString, T::Type{<:Real})
    column = findfirst(==(name), table.header)
    column === nothing && throw(ArgumentError("no column $(repr(name)) in $(repr(table.header))"))
    return [parse(T, row[column]) for row in table.rows]
end

"""
    expected_chunk_ranges(dt::AbstractVector{<:Real}, chunk_duration::Real) -> Vector{UnitRange{Int}}

The report steps `dt` (s) cut as plan A2b W5 states: each chunk ends at the first
report-step end at or after a multiple of `chunk_duration` (s), the last at the end of
the schedule.
"""
function expected_chunk_ranges(dt::AbstractVector{<:Real}, chunk_duration::Real)
    t = cumsum(dt)
    ends = Int[]
    m = 1
    while m * chunk_duration < t[end]
        k = findfirst(>=(m * chunk_duration), t)
        (isempty(ends) || k > ends[end]) && push!(ends, k)
        m += 1
    end
    (isempty(ends) || ends[end] < length(t)) && push!(ends, length(t))
    return [(k == 1 ? 1 : ends[k - 1] + 1):ends[k] for k in eachindex(ends)]
end

# Mocca's default nonlinear tolerance, which the fixtures use (Mocca 27b7e6d,
# src/operation/simulator.jl:4, DEFAULT_NONLINEAR_TOLERANCE, not exported).
const MOCCA_DEFAULT_NONLINEAR_TOLERANCE = 1.0e-6

const TIMING_HEADER = [
    "index", "wall_s", "compile_s", "recompile_s", "gc_s", "bytes", "ministeps", "report_steps", "maxrss_bytes",
]

# Columns of css.csv of experiments/css_cycle.jl (X1 plan W2, Sec. 2.7), fixed by EB20: the
# phase of the row (`history`, one per entry of Mocca's history; `confirm_newton_steps`,
# `confirm_scheduled` and `fallback`, one per cycle; `steady`, one row for the steady
# cycle), its index within the phase, its cycle in performance.csv, the cycle change, the
# ministeps taken and report steps given, and on the steady row Mocca's `converged` and
# `iterations`, whether the steps were frozen and the outcome of question 14's fallback.
const EB20_CSS_HEADER = [
    "phase", "index", "cycle", "cycle_change", "ministeps", "report_steps", "converged", "iterations", "frozen", "fallback",
]
const EB20_SUMMARY_COLUMNS = ("converged", "iterations", "frozen", "fallback")

"""
    eb20_script_sandbox() -> Union{Module, Nothing}

A fresh module with experiments/css_cycle.jl included, or `nothing` if the script does
not exist.
"""
function eb20_script_sandbox()
    sandbox = Module(gensym(:css_cycle))
    try
        Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "css_cycle.jl"))
    catch caught
        caught isa SystemError || rethrow()
        return nothing
    end
    return sandbox
end

"""
    eb20_phase_rows(table::NamedTuple, phase::AbstractString) -> Vector{Dict{String, String}}

The rows of `table`, a `smoke_csv_table` of css.csv, whose `phase` is `phase`, each by
column name; rows with another number of fields than the header are left out.
"""
function eb20_phase_rows(table::NamedTuple, phase::AbstractString)
    rows = [Dict(zip(table.header, row)) for row in table.rows if length(row) == length(table.header)]
    return filter(row -> get(row, "phase", nothing) == phase, rows)
end

"""
    eb20_changes(rows::AbstractVector{<:AbstractDict}) -> Vector

The `cycle_change` field of each of `rows`, parsed as a `Float64`, or `nothing` where it
does not parse.
"""
eb20_changes(rows::AbstractVector{<:AbstractDict}) = [tryparse(Float64, row["cycle_change"]) for row in rows]

"""
    eb20_route_checks(directory::AbstractString, settings::NamedTuple, report_steps::Integer, steps::AbstractVector{<:AbstractString}) -> Union{Nothing, NamedTuple}

The checks EB20 makes on the outputs in `directory` of one Newton route of
experiments/css_cycle.jl with the config values `settings` (`confirm_cycles`, `ncells`,
`tol`, `fallback_max_cycles`), `report_steps` scheduled report steps per cycle and the
cycle's `steps` in order. Return `(; steady, ministeps, fallback_cycles)`, the steady
row of css.csv, its ministeps and the number of fallback cycles, or `nothing` if
css.csv cannot be read that far.
"""
function eb20_route_checks(
        directory::AbstractString, settings::NamedTuple, report_steps::Integer, steps::AbstractVector{<:AbstractString},
    )
    (; confirm_cycles, ncells, tol, fallback_max_cycles) = settings
    C = confirm_cycles
    css_path = joinpath(directory, "css.csv")
    @test isfile(css_path)
    isfile(css_path) || return nothing
    table = smoke_csv_table(css_path)
    @test table.header == EB20_CSS_HEADER
    @test all(row -> length(row) == length(EB20_CSS_HEADER), table.rows)
    @test all(row -> row[1] in ("history", "steady", "confirm_newton_steps", "confirm_scheduled", "fallback"), table.rows)

    # Mocca's history, every phase and grid, one row per entry.
    history = eb20_phase_rows(table, "history")
    @test !isempty(history)
    @test [row["index"] for row in history] == string.(1:length(history))
    @test all(c -> c isa Float64 && isfinite(c) && c >= 0, eb20_changes(history))
    @test all(row -> all(row[name] == "" for name in ("cycle", "ministeps", "report_steps", EB20_SUMMARY_COLUMNS...)), history)

    # The steady cycle: converged to tol, with the step counts and the frozen flag.
    steady_rows = eb20_phase_rows(table, "steady")
    @test length(steady_rows) == 1
    (length(steady_rows) == 1 && !isempty(history)) || return nothing
    steady = only(steady_rows)
    @test steady["cycle"] == "0"
    @test steady["cycle_change"] == last(history)["cycle_change"]
    change = tryparse(Float64, steady["cycle_change"])
    @test change isa Float64 && change < tol
    @test steady["converged"] == "true"
    iterations = tryparse(Int, steady["iterations"])
    @test iterations isa Int && iterations >= 1
    @test steady["report_steps"] == string(report_steps)
    ministeps = tryparse(Int, steady["ministeps"])
    @test ministeps isa Int && ministeps >= report_steps
    ministeps isa Int || return nothing
    frozen = ministeps > report_steps
    @test steady["frozen"] == string(frozen)

    # Both sets of confirmation cycles: on Newton's own steps, then on the scheduled steps.
    for (phase, first_cycle, given) in (("confirm_newton_steps", 1, ministeps), ("confirm_scheduled", C + 1, report_steps))
        rows = eb20_phase_rows(table, phase)
        @test length(rows) == C
        @test [row["index"] for row in rows] == string.(1:length(rows))
        @test [row["cycle"] for row in rows] == string.(first_cycle .+ (0:(length(rows) - 1)))
        @test all(row -> row["report_steps"] == string(given), rows)
        taken = [tryparse(Int, row["ministeps"]) for row in rows]
        @test all(n -> n isa Int && n >= given, taken)
        @test all(c -> c isa Float64 && isfinite(c) && c >= 0, eb20_changes(rows))
        @test all(row -> all(row[name] == "" for name in EB20_SUMMARY_COLUMNS), rows)
    end

    # Question 14 (b): plain cycles on the scheduled steps only after a frozen pattern,
    # until the cycle change is below tol or the cap is reached.
    fallback = eb20_phase_rows(table, "fallback")
    if frozen
        @test steady["fallback"] in ("converged", "cap")
        @test 1 <= length(fallback) <= fallback_max_cycles
    else
        @test steady["fallback"] == "none"
        @test isempty(fallback)
    end
    nf = length(fallback)
    @test [row["index"] for row in fallback] == string.(1:nf)
    @test [row["cycle"] for row in fallback] == string.(2C .+ (1:nf))
    @test all(row -> row["report_steps"] == string(report_steps), fallback)
    @test all(row -> all(row[name] == "" for name in EB20_SUMMARY_COLUMNS), fallback)
    fallback_changes = eb20_changes(fallback)
    @test all(c -> c isa Float64 && isfinite(c) && c >= 0, fallback_changes)
    if nf >= 1 && all(c -> c isa Float64, fallback_changes)
        @test all(>=(tol), fallback_changes[1:(end - 1)])
        steady["fallback"] == "converged" && @test last(fallback_changes) < tol
        steady["fallback"] == "cap" && @test nf == fallback_max_cycles && last(fallback_changes) >= tol
    end

    # One performance and timing row per Mocca call: 0 (the solve), 1..C, C+1..2C, then the
    # fallback cycles; profiles for every one of them except the fallback, of which the last.
    cycles = collect(0:(2C + nf))
    performance = smoke_csv_table(joinpath(directory, "performance.csv"))
    @test smoke_csv_values(performance, "cycle", Int) == cycles
    timing = smoke_csv_table(joinpath(directory, "timing.csv"))
    @test timing.header == TIMING_HEADER
    @test smoke_csv_values(timing, "index", Int) == cycles
    @test smoke_csv_values(timing, "report_steps", Int) == [report_steps; fill(ministeps, C); fill(report_steps, C + nf)]
    @test first(smoke_csv_values(timing, "ministeps", Int)) == ministeps
    profiles = smoke_csv_table(joinpath(directory, "step_end_profiles.csv"))
    profile_cycles = nf == 0 ? collect(0:2C) : [collect(0:2C); 2C + nf]
    per_cycle = length(steps) * ncells
    @test smoke_csv_values(profiles, "cycle", Int) == repeat(profile_cycles; inner = per_cycle)
    step_column = findfirst(==("step"), profiles.header)
    @test step_column !== nothing &&
        [row[step_column] for row in profiles.rows] == repeat(repeat(steps; inner = ncells), length(profile_cycles))
    @test smoke_csv_values(profiles, "Z", Float64) == repeat(cell_centres(ncells), length(steps) * length(profile_cycles))
    return (; steady, ministeps, fallback_cycles = nf)
end

"""
    eb20_cycle_rows(directory::AbstractString, cycle::Integer) -> NamedTuple

The fields of `cycle` in performance.csv and step_end_profiles.csv of a css_cycle run in
`directory`, without the cycle column, with the column names of each file.
"""
function eb20_cycle_rows(directory::AbstractString, cycle::Integer)
    table(file::AbstractString) = smoke_csv_table(joinpath(directory, file))
    rows(t::NamedTuple) = [row[2:end] for row in t.rows if row[1] == string(cycle)]
    performance, profiles = table("performance.csv"), table("step_end_profiles.csv")
    return (;
        performance = rows(performance), performance_columns = performance.header[2:end],
        profiles = rows(profiles), profile_columns = profiles.header[2:end],
    )
end

"""
    eb20_fields_agree(a::AbstractVector{<:AbstractString}, b::AbstractVector{<:AbstractString}, columns::AbstractVector{<:AbstractString}, rtol::Real) -> Bool

Whether two rows of a CSV output agree field by field: equal text, or numbers within
`rtol` relative; `css_error_percent`, 100 times a difference of two amounts over one of
them, within 200 `rtol` (%) absolute.
"""
function eb20_fields_agree(
        a::AbstractVector{<:AbstractString}, b::AbstractVector{<:AbstractString}, columns::AbstractVector{<:AbstractString},
        rtol::Real,
    )
    length(a) == length(b) == length(columns) || return false
    return all(zip(a, b, columns)) do (x, y, column)
        x == y && return true
        u, v = tryparse(Float64, x), tryparse(Float64, y)
        (u === nothing || v === nothing) && return false
        column == "css_error_percent" ? abs(u - v) <= 200 * rtol : isapprox(u, v; rtol)
    end
end

"""
    eb20_confirmation_repeats_newton(directory::AbstractString, settings::NamedTuple, ministeps::Integer) -> Nothing

Check that the first confirmation cycle on Newton's own steps (cycle 1) writes the
performance row and step-end profiles of Newton's steady cycle (cycle 0), of `ministeps`
steps, when the confirmation tolerance is the nonlinear tolerance (`settings`, as
`css_cycle_settings` gives them).
"""
function eb20_confirmation_repeats_newton(directory::AbstractString, settings::NamedTuple, ministeps::Integer)
    @test settings.css.confirm_nonlinear_tolerance == settings.nonlinear_tolerance
    newton, confirmation = eb20_cycle_rows(directory, 0), eb20_cycle_rows(directory, 1)
    @test length(newton.performance) == 1 && !isempty(newton.profiles)
    @test length(confirmation.performance) == 1 && length(confirmation.profiles) == length(newton.profiles)
    # Newton's steady cycle is the cycle map's last simulation from result.state0 on its
    # steps, each with its report step's forces, at nonlinear_tolerance (Mocca 27b7e6d,
    # src/operation/gradients.jl:99-107, 463-480); cycle 1 repeats it from that state on
    # result.timesteps, which Jutul returns as differences of cumulative times and so equal
    # to those steps only up to round-off (D004). Each of its `ministeps` steps is solved to
    # nonlinear_tolerance, so the values agree to ministeps × nonlinear_tolerance relative.
    rtol = ministeps * settings.nonlinear_tolerance
    @test length(confirmation.performance) == 1 &&
        eb20_fields_agree(only(confirmation.performance), only(newton.performance), newton.performance_columns, rtol)
    @test length(confirmation.profiles) == length(newton.profiles) &&
        all(eb20_fields_agree.(confirmation.profiles, newton.profiles, Ref(newton.profile_columns), rtol))
    return nothing
end

# Columns of bed_end_flows.csv (X1 plan W3, W5, Sec. 2.8), fixed by EB21 (c) and EB21b: per
# cycle, step and device, Mocca's amounts, the paper's integrand amounts of Eqs. (62)-(64),
# the one-factor variants (a)-(e) of D008, D005 and D009 (M27), the backflow of D009 at Mocca's
# composition, Mocca's amounts with the backflow at the end cell's composition, and the
# cycle's purity and recovery with them (repeated on each row of the cycle).
const EB21_BED_END_HEADER = [
    "cycle", "step", "device",
    "n_CO2_mocca_mol", "n_N2_mocca_mol", "n_CO2_paper_mol", "n_N2_paper_mol",
    "n_CO2_a_mol", "n_N2_a_mol", "n_CO2_b_mol", "n_N2_b_mol", "n_CO2_c_mol", "n_N2_c_mol",
    "n_CO2_d_mol", "n_N2_d_mol", "n_CO2_e_mol", "n_N2_e_mol", "n_backflow_mol", "n_CO2_backflow_mol",
    "n_CO2_end_cell_mol", "n_N2_end_cell_mol", "purity_end_cell", "recovery_end_cell",
]

# The open (step, device) pairs of the cycle, in the order of the rows of one cycle.
const EB21_BED_END_PAIRS = [
    ("press", "V_feed"), ("ads", "V_feed"), ("ads", "V_product"), ("bd", "V_product"), ("evac", "V_extract"),
]

"""
    eb21_bed_end_checks(directory::AbstractString, cycles::AbstractVector{<:Integer}) -> Nothing

Check bed_end_flows.csv of the run in `directory`: its header, five rows for each of
`cycles` in order (`EB21_BED_END_PAIRS`), and Mocca's amounts equal, as text, to the
`n_CO2_press_mol`, `n_CO2_ads_mol`, `n_CO2_evac_mol` and `n_N2_evac_mol` of the same
cycle in performance.csv, which the same sums produce.
"""
function eb21_bed_end_checks(directory::AbstractString, cycles::AbstractVector{<:Integer})
    path = joinpath(directory, "bed_end_flows.csv")
    @test isfile(path)
    isfile(path) || return nothing
    table = smoke_csv_table(path)
    @test table.header == EB21_BED_END_HEADER
    @test all(row -> length(row) == length(EB21_BED_END_HEADER), table.rows)
    table.header == EB21_BED_END_HEADER || return nothing
    @test [row[1] for row in table.rows] == string.(repeat(cycles; inner = length(EB21_BED_END_PAIRS)))
    @test [(row[2], row[3]) for row in table.rows] == repeat(EB21_BED_END_PAIRS, length(cycles))
    performance = smoke_csv_table(joinpath(directory, "performance.csv"))
    column(t::NamedTuple, name::AbstractString) = findfirst(==(name), t.header)
    for cycle in cycles
        perf = only(row for row in performance.rows if row[1] == string(cycle))
        rows = Dict((row[2], row[3]) => row for row in table.rows if row[1] == string(cycle))
        mocca(pair::Tuple, name::AbstractString) = rows[pair][column(table, name)]
        @test mocca(("press", "V_feed"), "n_CO2_mocca_mol") == perf[column(performance, "n_CO2_press_mol")]
        @test mocca(("ads", "V_feed"), "n_CO2_mocca_mol") == perf[column(performance, "n_CO2_ads_mol")]
        @test mocca(("evac", "V_extract"), "n_CO2_mocca_mol") == perf[column(performance, "n_CO2_evac_mol")]
        @test mocca(("evac", "V_extract"), "n_N2_mocca_mol") == perf[column(performance, "n_N2_evac_mol")]
    end
    return nothing
end
