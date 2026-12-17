# Tests IR1-IR9 and IR7b of docs/plans/haghpanah2013-reproduction-x1-iterative-convergence.md:
# the record of the Newton residuals of each ministep, for Celik rows 1 and 2
# (celik2008, Sec. 4, rows 1-2; U4). IR1-IR3, IR6 and IR9 run on hand-built data; IR4 and
# IR5 on the shared N = 10 cycle fixture; IR7, IR7b and IR8 on the smoke configs of the
# three scripts with a temporary results root.
#
# Interfaces these tests fix, where the plan names none:
# - experiments/common/haghpanah2013.jl defines `residual_rows(report)`, rows with the
#   fields of RESIDUAL_ROW_FIELDS; `residual_hook(sink)`, which pushes
#   `(; dt, success, rows)` per ministep; `ministep_decrease(entry)`, rows with the fields
#   of DECREASE_ROW_FIELDS, empty for a rejected ministep; `residual_summary(rows)`, rows
#   with the fields of SUMMARY_ROW_FIELDS; `convergence_log_settings(config)`, `nothing`
#   without `[convergence_log]`, else `(; window, kept_run)`; and `identity_rows(directory,
#   kept, files)`, rows `(; file, identical)` with `identical` `true`, `false`, or `nothing`
#   when the kept run has no such file (written `absent`).
# - With `[convergence_log]` the scripts write `newton_residuals.csv`,
#   `residual_decrease.csv` and `residual_summary.csv` with the headers below, whose first
#   column is `cycle` (cycle.jl, css_cycle.jl) or `chunk` (breakthrough.jl); and, with
#   `kept_run`, `identity.csv`.
# - Window "estimates" (question 3 (a′)): cycle.jl, the last cycle and the D001 cycle;
#   css_cycle.jl, the confirmation cycles on Newton's own steps (cycles 1 to
#   confirm_cycles); breakthrough.jl, every chunk, with `newton_residuals.csv` holding only
#   rejected ministeps (question 4). Window "full": every call, the other confirmation
#   set, the fallback and cycle 0 of css_cycle.jl included, and every iteration of the
#   breakthrough.
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using TOML

@isdefined(haghpanah2013_fixtures) || include("fixtures.jl")
@isdefined(smoke_run) || include("smoke_helpers.jl")
@isdefined(call_sandbox) || include("../sandbox.jl")

const RESIDUAL_ROW_FIELDS = (:iteration, :solved, :unit, :equation, :criterion, :component, :residual, :tolerance)
const DECREASE_ROW_FIELDS = (
    :unit, :equation, :criterion, :component, :first, :final, :iterations, :case, :decrease, :tolerance,
)
const SUMMARY_ROW_FIELDS = (
    :unit, :equation, :criterion, :component, :ministeps, :first_zero, :final_zero, :decrease_ge_1e3, :decrease_ge_1e4,
    :min_decrease, :median_decrease,
)
ir_residuals_header(label::AbstractString) = [
    label, "ministep", "t_start_s", "dt_s", "success", "iteration", "solved", "unit", "equation", "criterion",
    "component", "residual", "tolerance",
]
ir_decrease_header(label::AbstractString) = [
    label, "ministep", "t_start_s", "dt_s", "unit", "equation", "criterion", "component", "first", "final",
    "iterations", "case", "decrease", "tolerance",
]
const IR_SUMMARY_HEADER = [
    "unit", "equation", "criterion", "component", "ministeps", "first_zero", "final_zero", "decrease_ge_1e3",
    "decrease_ge_1e4", "min_decrease", "median_decrease",
]
const IR_IDENTITY_HEADER = ["file", "kept_run", "identical"]
const IR_LOG_FILES = ("newton_residuals.csv", "residual_decrease.csv", "residual_summary.csv")

"""
    ir_common_sandbox() -> Module

experiments/common/haghpanah2013.jl included into a fresh module, as the scripts include it.
"""
function ir_common_sandbox()
    sandbox = Module(gensym(:convergence_log))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "common", "haghpanah2013.jl"))
    return sandbox
end

"""
    ir_report(iterations::AbstractVector{<:AbstractDict}; success::Bool, dt::Real) -> Dict{Symbol, Any}

A ministep report with the structure of Jutul 0.5.2 (src/simulator/simulator.jl:587-614):
`:steps` holds one entry per iteration, each with `:solved` and `:errors`; `:errors` maps a
unit to a list of `(name, criterions, tolerances)`, one per equation, each criterion with
`errors` per component and `names` (src/models.jl:850-897; src/multimodel/model.jl:1241-1286).
"""
ir_report(iterations::AbstractVector{<:AbstractDict}; success::Bool, dt::Real) =
    Dict{Symbol, Any}(:steps => collect(iterations), :success => success, :dt => dt)

"""
    ir_iteration(solved::Bool, bed::AbstractVector{<:Real}, valve::Real) -> Dict{Symbol, Any}

One iteration entry with two units: `bed`, an equation `mass_conservation` with criterion
`CNV` over two components (residuals `bed`, tolerance 1e-6) and an equation `energy` with
criterion `ΔT` (residual `bed[1]`, tolerance 1e-3); and `V_feed`, an equation `device_law`
with criterion `Relative` (residual `valve`, tolerance 1e-9).
"""
function ir_iteration(solved::Bool, bed::AbstractVector{<:Real}, valve::Real)
    errors = Dict{Symbol, Any}(
        :bed => [
            (
                name = :mass_conservation,
                criterions = (CNV = (errors = collect(Float64, bed), names = ["CNV_CO2", "CNV_N2"]),),
                tolerances = Dict{Any, Any}(:CNV => 1.0e-6),
            ),
            (
                name = :energy,
                criterions = (ΔT = (errors = [Float64(bed[1])], names = ["ΔT"]),),
                tolerances = Dict{Any, Any}(:ΔT => 1.0e-3),
            ),
        ],
        :V_feed => [
            (
                name = :device_law,
                criterions = (Relative = (errors = [Float64(valve)], names = ["F"]),),
                tolerances = Dict{Any, Any}(:Relative => 1.0e-9),
            ),
        ],
    )
    return Dict{Symbol, Any}(:solved => solved, :errors => errors)
end

@testset "IR1: residual_rows copies every iteration, unit, equation, criterion and component of a ministep report [celik2008, Sec. 4, row 1; U4]" begin
    sandbox = ir_common_sandbox()
    report = ir_report([ir_iteration(true, [1.0, 2.0], 3.0), ir_iteration(false, [4.0, 5.0], 6.0)]; success = true, dt = 0.5)
    rows = call_sandbox(sandbox, :residual_rows, report)
    @test all(row -> all(field -> hasproperty(row, field), RESIDUAL_ROW_FIELDS), rows)
    key = row -> (row.iteration, row.solved, row.unit, row.equation, row.criterion, row.component, row.residual, row.tolerance)
    expected = Set(
        [
            (1, true, "bed", "mass_conservation", "CNV", "CNV_CO2", 1.0, 1.0e-6),
            (1, true, "bed", "mass_conservation", "CNV", "CNV_N2", 2.0, 1.0e-6),
            (1, true, "bed", "energy", "ΔT", "ΔT", 1.0, 1.0e-3),
            (1, true, "V_feed", "device_law", "Relative", "F", 3.0, 1.0e-9),
            (2, false, "bed", "mass_conservation", "CNV", "CNV_CO2", 4.0, 1.0e-6),
            (2, false, "bed", "mass_conservation", "CNV", "CNV_N2", 5.0, 1.0e-6),
            (2, false, "bed", "energy", "ΔT", "ΔT", 4.0, 1.0e-3),
            (2, false, "V_feed", "device_law", "Relative", "F", 6.0, 1.0e-9),
        ],
    )
    @test length(rows) == length(expected)
    @test Set(key.(rows)) == expected
end

@testset "IR2: the rows of residual_rows do not change when the report's error arrays are overwritten [construction]" begin
    sandbox = ir_common_sandbox()
    report = ir_report([ir_iteration(true, [1.0, 2.0], 3.0), ir_iteration(false, [4.0, 5.0], 6.0)]; success = true, dt = 0.5)
    rows = call_sandbox(sandbox, :residual_rows, report)
    before = [row.residual for row in rows]
    for step in report[:steps], (_, equations) in step[:errors], equation in equations, criterion in equation.criterions
        fill!(criterion.errors, NaN)
    end
    @test [row.residual for row in rows] == before
end

@testset "IR3: ministep_decrease is first over final per criterion and component, names the zero cases with no number, none for a rejected ministep [celik2008, Sec. 4, row 1; U4; decided 2026-12-10 (a)]" begin
    sandbox = ir_common_sandbox()
    rows_of = report -> call_sandbox(sandbox, :residual_rows, report)
    decrease_of = entry -> call_sandbox(sandbox, :ministep_decrease, entry)
    # 1000 × 2^-20 over 2^-20 is exactly 1000 in binary; 1e-2/1e-5 would round to 999.9999999999999.
    tiny = 2.0^-20
    three = [ir_iteration(true, [1000 * tiny, 1.0], 0.0), ir_iteration(true, [10 * tiny, 1.0], 0.0), ir_iteration(false, [tiny, 0.0], 0.0)]
    accepted = (; dt = 0.5, success = true, rows = rows_of(ir_report(three; success = true, dt = 0.5)))
    decrease = decrease_of(accepted)
    @test all(row -> all(field -> hasproperty(row, field), DECREASE_ROW_FIELDS), decrease)
    co2 = only(filter(row -> row.component == "CNV_CO2", decrease))
    @test (co2.first, co2.final, co2.iterations, co2.case, co2.decrease) == (1000 * tiny, tiny, 2, "ratio", 1000.0)
    @test co2.tolerance == 1.0e-6
    # First 1, final 0: an unbounded decrease, named, with no number.
    n2 = only(filter(row -> row.component == "CNV_N2", decrease))
    @test (n2.case, n2.decrease) == ("final_zero", nothing)
    # The valve's residual is 0 throughout: satisfied before any solve, no decrease defined.
    valve = only(filter(row -> row.unit == "V_feed", decrease))
    @test (valve.case, valve.decrease) == ("first_zero", nothing)
    summary = call_sandbox(sandbox, :residual_summary, decrease)
    co2_summary = only(filter(row -> row.component == "CNV_CO2", summary))
    @test (co2_summary.decrease_ge_1e3, co2_summary.decrease_ge_1e4) == (1, 0)
    rejected = (; dt = 0.5, success = false, rows = rows_of(ir_report(three[1:2]; success = false, dt = 0.5)))
    @test isempty(decrease_of(rejected))
end

@testset "IR4: the residual hook leaves the N = 10 cycle bitwise unchanged [invariant; plan W1]" begin
    (; cycle_process, cycle_result) = haghpanah2013_fixtures()
    sandbox = ir_common_sandbox()
    sink = Any[]
    hooked = Mocca.simulate(cycle_process; post_ministep_hook = call_sandbox(sandbox, :residual_hook, sink))
    # isequal: bitwise for these Float64 states (-0.0 differs from 0.0, NaN equals NaN).
    @test isequal(hooked.states, cycle_result.states)
    @test isequal(hooked.timesteps, cycle_result.timesteps)
    @test count(entry -> entry.success, sink) == length(cycle_result.timesteps)
    @test all(entry -> hasproperty(entry, :dt) && hasproperty(entry, :rows), sink)
end

@testset "IR5: every accepted ministep of the N = 10 cycle ends below each tolerance, after one more convergence check than solves [Jutul 0.5.2 check_convergence, check_before_solve]" begin
    (; cycle_process) = haghpanah2013_fixtures()
    sandbox = ir_common_sandbox()
    # The profiling hook of experiments/profile.jl counts the iterations independently,
    # from the same reports (ministep_row, Jutul's own count of solved iterations).
    profile = Module(gensym(:profile))
    Base.include(profile, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "profile.jl"))
    sink, profiled = Any[], Any[]
    residual = call_sandbox(sandbox, :residual_hook, sink)
    timing = call_sandbox(profile, :profiling_hook, profiled)
    both = (done, report, args...) -> begin
        residual(done, report, args...)
        timing(done, report, args...)
    end
    Mocca.simulate(cycle_process; post_ministep_hook = both)
    @test length(sink) == length(profiled)
    @test [entry.success for entry in sink] == [row.success for row in profiled]
    for (entry, row) in zip(sink, profiled)
        entry.success && @test length(unique(r.iteration for r in entry.rows)) == row.newton_iterations + 1
    end
    accepted = filter(entry -> entry.success, sink)
    @test !isempty(accepted)
    for entry in accepted
        iterations = sort!(unique(row.iteration for row in entry.rows))
        @test iterations == collect(1:length(iterations))
        last_rows = filter(row -> row.iteration == last(iterations), entry.rows)
        @test all(row -> row.residual < row.tolerance, last_rows)
        # The check that passed solves nothing; every iteration before it solved once.
        @test all(row -> !row.solved, last_rows)
        @test all(row -> row.solved, filter(row -> row.iteration < last(iterations), entry.rows))
        @test count(row -> row.solved, unique(row -> row.iteration, entry.rows)) == length(iterations) - 1
        decrease = call_sandbox(sandbox, :ministep_decrease, entry)
        @test all(row -> row.iterations == length(iterations) - 1, decrease)
    end
end

@testset "IR6: residual_summary counts per criterion and component the ministeps at 1e3 and 1e4 and gives the minimum and median decrease [celik2008, Sec. 4, row 1]" begin
    sandbox = ir_common_sandbox()
    row = (component::AbstractString, case::AbstractString, decrease::Union{Nothing, Real}) -> (;
        unit = "bed", equation = "mass_conservation", criterion = "CNV", component, first = 1.0, final = 1.0,
        iterations = 2, case, decrease, tolerance = 1.0e-6,
    )
    rows = [
        row("CNV_CO2", "ratio", 500.0), row("CNV_CO2", "ratio", 1000.0), row("CNV_CO2", "ratio", 2.0e4),
        row("CNV_CO2", "first_zero", nothing), row("CNV_N2", "ratio", 1.0e5), row("CNV_N2", "final_zero", nothing),
        row("ΔT", "first_zero", nothing),
    ]
    summary = call_sandbox(sandbox, :residual_summary, rows)
    @test all(s -> all(field -> hasproperty(s, field), SUMMARY_ROW_FIELDS), summary)
    fields = s -> (s.ministeps, s.first_zero, s.final_zero, s.decrease_ge_1e3, s.decrease_ge_1e4, s.min_decrease, s.median_decrease)
    # A first_zero ministep is in no count of a decrease; a final_zero one reaches both.
    @test fields(only(filter(s -> s.component == "CNV_CO2", summary))) == (4, 1, 0, 2, 1, 500.0, 1000.0)
    @test fields(only(filter(s -> s.component == "CNV_N2", summary))) == (2, 0, 1, 2, 2, 1.0e5, 1.0e5)
    # No ratio: no minimum or median.
    @test fields(only(filter(s -> s.component == "ΔT", summary))) == (1, 1, 0, 0, 0, nothing, nothing)
end

@testset "IR9: identity_rows compares files byte for byte and names each [construction; plan W3]" begin
    sandbox = ir_common_sandbox()
    kept, same, changed = mktempdir(), mktempdir(), mktempdir()
    for dir in (kept, same, changed)
        write(joinpath(dir, "performance.csv"), "cycle,purity\n1,0.9\n")
    end
    write(joinpath(changed, "performance.csv"), "cycle,purity\n1,0.8\n")
    @test call_sandbox(sandbox, :identity_rows, same, kept, ["performance.csv"]) ==
        [(; file = "performance.csv", identical = true)]
    @test call_sandbox(sandbox, :identity_rows, changed, kept, ["performance.csv"]) ==
        [(; file = "performance.csv", identical = false)]
    # A changed byte outside the header is still a difference.
    write(joinpath(changed, "performance.csv"), "cycle,purity\n1,0.9 \n")
    @test only(call_sandbox(sandbox, :identity_rows, changed, kept, ["performance.csv"])).identical == false
    # A file the kept run does not have (an output added since its commit) is absent, not different.
    write(joinpath(same, "bed_end_flows.csv"), "cycle\n1\n")
    @test call_sandbox(sandbox, :identity_rows, same, kept, ["performance.csv", "bed_end_flows.csv"]) ==
        [(; file = "performance.csv", identical = true), (; file = "bed_end_flows.csv", identical = nothing)]
end

@testset "IR7 (settings): [convergence_log] is optional, refuses an unknown entry by name and takes window and kept_run [plan W2]" begin
    sandbox = ir_common_sandbox()
    settings = config -> call_sandbox(sandbox, :convergence_log_settings, config)
    @test settings(Dict{String, Any}("seed" => 1)) === nothing
    @test settings(Dict{String, Any}("convergence_log" => Dict{String, Any}())) == (; window = :estimates, kept_run = nothing)
    @test settings(Dict{String, Any}("convergence_log" => Dict{String, Any}("window" => "full"))).window == :full
    @test settings(Dict{String, Any}("convergence_log" => Dict{String, Any}("kept_run" => "cycle_x"))).kept_run == "cycle_x"
    message = try
        settings(Dict{String, Any}("convergence_log" => Dict{String, Any}("windw" => "full")))
        ""
    catch error
        sprint(showerror, error)
    end
    @test occursin("windw", message)
    for bad in ("../cycle_x", "")
        @test_throws ArgumentError settings(Dict{String, Any}("convergence_log" => Dict{String, Any}("kept_run" => bad)))
    end
end

@testset "IR7b (settings): an unknown window is refused, naming it and the allowed values [question 3]" begin
    sandbox = ir_common_sandbox()
    message = try
        call_sandbox(sandbox, :convergence_log_settings, Dict{String, Any}("convergence_log" => Dict{String, Any}("window" => "all")))
        ""
    catch error
        sprint(showerror, error)
    end
    @test occursin("\"all\"", message)
    @test occursin("estimates", message) && occursin("full", message)
end

"""
    ir_logged_config(config::AbstractString, log::AbstractDict) -> String

A session copy of the smoke config at `config` (`smoke_session_config`) with the table
`[convergence_log]` set to `log`. Return its path.
"""
function ir_logged_config(config::AbstractString, log::AbstractDict)
    parsed = TOML.parsefile(smoke_session_config(config))
    parsed["convergence_log"] = log
    path = joinpath(mktempdir(), basename(config))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    ir_run(script::AbstractString, config_file::AbstractString, log::Union{AbstractDict, Nothing}) -> String

The run directory of `script` (experiments/) from the committed smoke config
`config_file`, with `[convergence_log]` set to `log`, or without it for `nothing`, in a new
temporary results root.
"""
function ir_run(script::AbstractString, config_file::AbstractString, log::Union{AbstractDict, Nothing})
    repository = pkgdir(CO2CaptureAdsorptionModels)
    committed = joinpath(repository, "experiments", "configs", config_file)
    config = log === nothing ? smoke_session_config(committed) : ir_logged_config(committed, log)
    root = mktempdir()
    directory = smoke_run(joinpath(repository, "experiments", script), config, root)
    if log === nothing
        smoke_run_checks(directory, root, config)
    else
        ir_logged_run_checks(directory, root, config)
    end
    return directory
end

"""
    ir_logged_run_checks(directory::AbstractString, root::AbstractString, config::AbstractString) -> Nothing

The checks of `smoke_run_checks` for a run with `[convergence_log]`, except that
`newton_residuals.csv` may hold its header alone: in the breakthrough's "estimates"
window it holds only rejected ministeps (question 4), and a smoke run may have none.
Every number in every CSV output is finite, and every other CSV output has one.
"""
function ir_logged_run_checks(directory::AbstractString, root::AbstractString, config::AbstractString)
    @test realpath(dirname(directory)) == realpath(root)
    @test readdir(root) == [basename(directory)]
    @test read(joinpath(directory, "config.toml")) == read(config)
    record = TOML.parsefile(joinpath(directory, "provenance.toml"))
    @test record["seed"] == TOML.parsefile(config)["seed"]
    @test haskey(record, "end_time")
    for output in filter(endswith(".csv"), readdir(directory))
        numbers = smoke_csv_numbers(joinpath(directory, output))
        output == "newton_residuals.csv" || @test !isempty(numbers)
        @test all(isfinite, numbers)
    end
    return nothing
end

# The outputs whose bytes must not depend on the record, per script (IR8).
const IR_RESULT_FILES = Dict(
    "cycle.jl" => ["performance.csv", "css.csv", "step_end_profiles.csv", "bed_end_flows.csv"],
    "css_cycle.jl" => ["performance.csv", "css.csv", "step_end_profiles.csv", "bed_end_flows.csv"],
    "breakthrough.jl" => ["exit.csv", "final_profiles.csv"],
)
const IR_SCRIPTS = (
    ("cycle.jl", "cycle_smoke.toml", "cycle"), ("breakthrough.jl", "breakthrough_smoke.toml", "chunk"),
    ("css_cycle.jl", "css_cycle_smoke.toml", "cycle"),
)

"""
    ir_labels(directory::AbstractString, file::AbstractString, label::AbstractString) -> Set{Int}

The distinct values of the column `label` of the CSV `file` in `directory`.
"""
ir_labels(directory::AbstractString, file::AbstractString, label::AbstractString) =
    Set(parse.(Int, something(smoke_csv_column(joinpath(directory, file), label), String[])))

"""
    ir_cycles(directory::AbstractString) -> Vector{Int}

The cycles of `performance.csv` in `directory`, in order.
"""
ir_cycles(directory::AbstractString) = parse.(Int, smoke_csv_column(joinpath(directory, "performance.csv"), "cycle"))

# Run directories of the smoke runs below, by (script, window); `nothing` is the run
# without [convergence_log].
const IR_RUNS = Dict{Tuple{String, Union{String, Nothing}}, String}()

# The key in SMOKE_RUNS of smoke.jl's run of each script of IR_SCRIPTS: the same script
# from the same committed smoke config through `smoke_session_config`, without
# [convergence_log].
const IR_SMOKE_RUN_KEYS = Dict("cycle.jl" => "cycle", "breakthrough.jl" => "breakthrough", "css_cycle.jl" => "css_cycle")

"""
    ir_unlogged_run(script::AbstractString, config_file::AbstractString) -> String

The run directory of `script` from the committed smoke config `config_file` without
`[convergence_log]`: smoke.jl's run of it if smoke.jl's test sets made it earlier in this
process (SMOKE_RUNS), checked again with `smoke_run_checks`; otherwise `ir_run`'s new run.
"""
function ir_unlogged_run(script::AbstractString, config_file::AbstractString)
    key = IR_SMOKE_RUN_KEYS[script]
    haskey(SMOKE_RUNS, key) || return ir_run(script, config_file, nothing)
    directory, config = SMOKE_RUNS[key], SMOKE_SESSION_CONFIGS[key]
    # The run is of the same config as `ir_run` would make: the committed smoke config,
    # copied by `smoke_session_config`.
    committed = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", config_file)
    @test basename(config) == config_file
    @test TOML.parsefile(config) == TOML.parsefile(smoke_session_config(committed))
    smoke_run_checks(directory, dirname(directory), config)
    return directory
end

@testset "IR8: without [convergence_log] no residual file is written [plan W2]" begin
    for (script, config_file, _) in IR_SCRIPTS
        directory = ir_unlogged_run(script, config_file)
        IR_RUNS[(script, nothing)] = directory
        @test !any(file -> isfile(joinpath(directory, file)), (IR_LOG_FILES..., "identity.csv"))
    end
end

@testset "IR7: each script with [convergence_log] writes the three residual files over the window of question 3 and leaves the results byte for byte as without it [plan W2, W3; question 3]" begin
    for (script, config_file, label) in IR_SCRIPTS
        directory = ir_run(script, config_file, Dict{String, Any}("window" => "estimates"))
        IR_RUNS[(script, "estimates")] = directory
        @test haskey(TOML.parsefile(joinpath(directory, "config.toml")), "convergence_log")
        @test smoke_csv_table(joinpath(directory, "newton_residuals.csv")).header == ir_residuals_header(label)
        @test smoke_csv_table(joinpath(directory, "residual_decrease.csv")).header == ir_decrease_header(label)
        @test smoke_csv_table(joinpath(directory, "residual_summary.csv")).header == IR_SUMMARY_HEADER
        @test !isempty(smoke_csv_table(joinpath(directory, "residual_decrease.csv")).rows)
        @test !isempty(smoke_csv_table(joinpath(directory, "residual_summary.csv")).rows)
        unlogged = get(IR_RUNS, (script, nothing), nothing)
        if unlogged !== nothing
            for file in IR_RESULT_FILES[script]
                @test read(joinpath(directory, file)) == read(joinpath(unlogged, file))
            end
        end
        decreased = ir_labels(directory, "residual_decrease.csv", label)
        if script == "cycle.jl"
            # Two cycles: no D001 cycle can be reached (five consecutive cycles are needed),
            # so the window is the last cycle alone.
            @test decreased == Set([last(ir_cycles(directory))])
            @test ir_labels(directory, "newton_residuals.csv", label) == decreased
        elseif script == "css_cycle.jl"
            confirm = TOML.parsefile(joinpath(directory, "config.toml"))["css"]["confirm_cycles"]
            @test decreased == Set(1:confirm)
            @test ir_labels(directory, "newton_residuals.csv", label) == decreased
        else
            @test decreased == Set([1])
            # Only rejected ministeps keep their iterations in the breakthrough (question 4).
            success = smoke_csv_column(joinpath(directory, "newton_residuals.csv"), "success")
            @test all(==("false"), success)
        end
    end
end

@testset "IR7b: window = \"full\" records every call, cycle 0 of the Newton route and every breakthrough iteration included [question 3]" begin
    for (script, config_file, label) in IR_SCRIPTS
        directory = ir_run(script, config_file, Dict{String, Any}("window" => "full"))
        residuals = smoke_csv_table(joinpath(directory, "newton_residuals.csv"))
        @test residuals.header == ir_residuals_header(label)
        if script == "cycle.jl"
            @test ir_labels(directory, "newton_residuals.csv", label) == Set(ir_cycles(directory))
        elseif script == "css_cycle.jl"
            # Cycle 0 (the solve) and every cycle after it.
            @test ir_labels(directory, "newton_residuals.csv", label) == Set(ir_cycles(directory))
        else
            @test any(row -> row[findfirst(==("success"), residuals.header)] == "true", residuals.rows)
        end
        estimates = get(IR_RUNS, (script, "estimates"), nothing)
        if estimates !== nothing
            narrow = smoke_csv_table(joinpath(estimates, "newton_residuals.csv"))
            @test length(residuals.rows) > length(narrow.rows)
            @test issubset(Set(narrow.rows), Set(residuals.rows))
        end
    end
end

@testset "IR9 (script): with kept_run, identity.csv says whether the results equal the kept run's [plan W3]" begin
    unlogged = get(IR_RUNS, ("cycle.jl", nothing), nothing)
    @test unlogged !== nothing
    if unlogged !== nothing
        repository = pkgdir(CO2CaptureAdsorptionModels)
        root = mktempdir()
        kept = joinpath(root, basename(unlogged))
        cp(unlogged, kept)
        committed = joinpath(repository, "experiments", "configs", "cycle_smoke.toml")
        config = ir_logged_config(committed, Dict{String, Any}("kept_run" => basename(unlogged)))
        directory = smoke_run(joinpath(repository, "experiments", "cycle.jl"), config, root)
        identity = smoke_csv_table(joinpath(directory, "identity.csv"))
        @test identity.header == IR_IDENTITY_HEADER
        @test Set(row[1] for row in identity.rows) == Set(IR_RESULT_FILES["cycle.jl"])
        @test all(row -> row[2] == basename(unlogged) && row[3] == "true", identity.rows)
        # A kept run that is not in the results root is refused before a run directory is made.
        missing_config = ir_logged_config(committed, Dict{String, Any}("kept_run" => "cycle_not_there"))
        empty_root = mktempdir()
        @test_throws ArgumentError smoke_run(joinpath(repository, "experiments", "cycle.jl"), missing_config, empty_root)
        @test isempty(readdir(empty_root))
    end
end

@testset "IR7c: cycle.jl's window \"estimates\" holds the D001 cycle and the last cycle, from a steady start at N = 10 [question 3; X1 plan M3; D001]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    sandbox = Module(gensym(:cycle))
    Base.include(sandbox, joinpath(repository, "experiments", "cycle.jl"))
    config = ir_logged_config(
        joinpath(repository, "experiments", "configs", "cycle_smoke.toml"), Dict{String, Any}("window" => "estimates"),
    )
    numerics = TOML.parsefile(config)["numerics"]
    ncells, nonlinear_tolerance = numerics["ncells"], numerics["nonlinear_tolerance"]
    p = haghpanah2013_parameters()
    process = cycle_process(
        p; ncells, max_dt = numerics["max_dt"], first_dt = numerics["first_dt"],
        keep_step_pattern = numerics["keep_step_pattern"],
    )
    # As EB21 (b): from the steady state of Mocca's Newton route, so that D001 is reached
    # within a few cycles; 8 cycles, profiles every 3rd (test choices).
    css_config = TOML.parsefile(joinpath(repository, "experiments", "configs", "css_cycle_smoke.toml"))
    steady = Mocca.cyclic_steady_state(
        process; progress = false, nonlinear_tolerance = css_config["numerics"]["nonlinear_tolerance"],
    )
    state0 = Mocca.restart_state(process.model, steady.state0)
    cycles, profile_every = 8, 3
    root = mktempdir()
    withenv("RESULTS_ROOT" => root) do
        run = start_run("cycle", config)
        settings = Base.invokelatest(sandbox_global(sandbox, :convergence_log_settings), TOML.parsefile(config))
        log = Base.invokelatest(sandbox_global(sandbox, :start_convergence_log), run, settings, "cycle")
        Base.invokelatest(
            sandbox_global(sandbox, :plain_cycles), run, process, p, state0;
            ncells, cycles, profile_every, nonlinear_tolerance, log,
        )
    end
    directory = only(readdir(root; join = true))
    columns = Dict(
        name => smoke_csv_values(smoke_csv_table(joinpath(directory, "performance.csv")), name, Float64)
            for name in smoke_csv_table(joinpath(directory, "performance.csv")).header
    )
    d001 = d001_performance(columns)
    @test d001 !== nothing
    if d001 !== nothing
        # The D001 cycle must differ from the last, or the test could not tell the two rules apart.
        @test d001.cycle < cycles
        @test ir_labels(directory, "residual_decrease.csv", "cycle") == Set([d001.cycle, cycles])
        @test ir_labels(directory, "newton_residuals.csv", "cycle") == Set([d001.cycle, cycles])
    end
end
