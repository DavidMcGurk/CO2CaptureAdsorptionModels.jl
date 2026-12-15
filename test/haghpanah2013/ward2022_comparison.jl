# Tests WC1-WC3 of the Ward and Pini comparison (experiments/ward2022_comparison.jl; plan
# approved 2026-12-15, options (a) productivity only and (a) full grid sequences): this
# package's steady-state productivity at the Table 6 rows against ward2022 V1, Ward and
# Pini's model (blue bars) and Haghpanah et al. as they plot it (orange bars), with the grid
# error of the N sequence (celik2008, classify_sequence), and E_T against the orange bars
# only (the blue E_T uses another pump efficiency, ward2022 Sec. 11 notes). Everything runs
# on synthetic run directories in mktempdir() with manufactured values; the reference file
# is only read.
using CO2CaptureAdsorptionModels
using TOML: TOML

@isdefined(call_sandbox) || include("../sandbox.jl")

const WC_PERFORMANCE_HEADER = [
    "n_CO2_press_mol", "n_CO2_ads_mol", "n_CO2_evac_mol", "n_N2_evac_mol", "n_CO2_in_mol", "n_CO2_out_mol",
    "css_error_percent", "purity", "recovery", "E_press_J", "E_ads_J", "E_bd_J", "E_evac_J", "E_T_J_per_kg",
    "E_T_kWh_per_t", "productivity_mol_m3_s", "energy_penalty",
]
const WC_HEADER = [
    "label", "P_L_Pa", "finest_run", "ncells", "productivity", "class", "p_fine", "p_used", "productivity_limit",
    "e_d", "noise", "noise_run", "noise_borrowed", "near_noise_floor", "blue", "blue_atol", "difference_blue", "relative_difference_blue", "within_blue", "orange",
    "orange_atol", "difference_orange", "relative_difference_orange", "within_orange", "E_T_J_per_kg", "E_T_orange",
    "E_T_orange_atol", "difference_E_T_orange", "note",
]
const WC_LEVELS_HEADER = ["label", "run", "ncells", "h_m", "read_cycle", "productivity", "E_T_J_per_kg"]
const WC_NCELLS = [50, 100, 200, 400]
const WC_NOISE = 1.0e-8   # the synthetic X1 report's solver noise floor (mol m⁻³ s⁻¹)
const WC_FLAG_FACTOR = 10.0   # the synthetic X1 report's [refinement] flag_factor (D016's approved factor)

"""
    wc_sandbox() -> Module

A fresh module with `experiments/ward2022_comparison.jl` included.
"""
function wc_sandbox()
    sandbox = Module(gensym(:ward2022_comparison))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "ward2022_comparison.jl"))
    return sandbox
end

"""
    wc_write_csv(path::AbstractString, header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> Nothing

Write `rows` (each a vector of fields) under `header` as comma-separated text.
"""
function wc_write_csv(path::AbstractString, header::AbstractVector{<:AbstractString}, rows::AbstractVector)
    open(path, "w") do io
        println(io, join(header, ","))
        foreach(row -> println(io, join(string.(row), ",")), rows)
    end
    return nothing
end

"""
    wc_write_run(root::AbstractString, id::AbstractString; P_L::Real, ncells::Integer, productivity::Real, E_T::Real, kwargs...) -> String

A synthetic Newton run (`css_cycle.jl`) at the Table 6 row at `P_L` (Pa) with `ncells`
cells, whose steady cycle has the given productivity (mol m⁻³ s⁻¹) and E_T (J kg⁻¹).
Keywords: `max_dt` (s, 0.125), `tol` (nonlinear tolerance, 1e-6), `converged` (true),
`fallback` ("none", "converged" or "cap"; a converged fallback is read at its last cycle,
5, and cycle 0 then holds other values), `departures` (none), `finished` (true).
"""
function wc_write_run(
        root::AbstractString, id::AbstractString; P_L::Real, ncells::Integer, productivity::Real, E_T::Real,
        max_dt::Real = 0.125, tol::Real = 1.0e-6, converged::Bool = true, fallback::AbstractString = "none",
        departures::AbstractDict = Dict{String, Any}(), finished::Bool = true,
    )
    directory = mkpath(joinpath(root, id))
    config = Dict{String, Any}(
        "seed" => 1,
        "case" => Dict("spec" => "haghpanah2013", "parameter_set" => "table6", "P_L" => P_L),
        "numerics" => Dict(
            "ncells" => ncells, "max_dt" => max_dt, "first_dt" => 0.05 * max_dt, "keep_step_pattern" => false,
            "nonlinear_tolerance" => tol,
        ),
        "execution" => Dict("julia_threads" => 1, "blas_threads" => 1),
        "departures" => departures,
        "css" => Dict{String, Any}(
            "method" => "newton", "tol" => 1.0e-9, "handover" => 3, "krylov" => "auto", "coarse_cells" => 40,
            "max_cycles" => 500, "warm_start" => false, "confirm_cycles" => 2, "confirm_nonlinear_tolerance" => tol,
            "fallback_max_cycles" => 5,
        ),
    )
    open(io -> TOML.print(io, config), joinpath(directory, "config.toml"), "w")
    provenance = Dict{String, Any}("commit" => "synthetic", "seed" => 1, "start_time" => "2026-12-15T00:00:00.000Z", "departures" => Any[])
    finished && (provenance["end_time"] = "2026-12-15T00:00:01.000Z")
    open(io -> TOML.print(io, provenance), joinpath(directory, "provenance.toml"), "w")
    performance_row(cycle::Integer, φ::Real, E::Real) =
        Any[cycle; [name == "productivity_mol_m3_s" ? φ : (name == "E_T_J_per_kg" ? E : 0.0) for name in WC_PERFORMANCE_HEADER]]
    read_cycle = fallback == "converged" ? 5 : 0
    performance = read_cycle == 0 ? [performance_row(0, productivity, E_T)] :
        [performance_row(0, 2 * productivity, 2 * E_T), performance_row(5, productivity, E_T)]
    wc_write_csv(joinpath(directory, "performance.csv"), ["cycle"; WC_PERFORMANCE_HEADER], performance)
    wc_write_csv(
        joinpath(directory, "step_end_profiles.csv"),
        ["cycle", "step", "Z", "y_CO2", "y_N2", "T_K", "P_Pa", "q_CO2_mol_m3", "q_N2_mol_m3"],
        [Any[0, "press", 0.5, 0.1, 0.9, 300.0, 1.0e5, 1.0, 1.0]],
    )
    css_header = ["phase", "index", "cycle", "cycle_change", "ministeps", "report_steps", "converged", "iterations", "frozen", "fallback"]
    css = Vector{Any}[Any["steady", "", 0, 1.0e-10, 100, 100, converged, 7, fallback != "none", fallback]]
    fallback == "none" || push!(css, Any["fallback", 1, 5, 1.0e-10, 100, 100, "", "", "", ""])
    wc_write_csv(joinpath(directory, "css.csv"), css_header, css)
    wc_write_csv(
        joinpath(directory, "timing.csv"),
        ["index", "wall_s", "compile_s", "recompile_s", "gc_s", "bytes", "ministeps", "report_steps", "maxrss_bytes"],
        [Any[0, 1.0, 0.0, 0.0, 0.0, 0, 100, 100, 0]],
    )
    return directory
end

"""
    wc_write_x1_report(root::AbstractString, id::AbstractString; noise::Real, formal_order::Real, noise_run::AbstractString, rows::Integer = 1) -> String

A synthetic X1 report run with `[refinement] formal_order` and `flag_factor` (10) in its
config and `rows` solver rows of set `FP_newton_table6` for `v11-productivity-pl0.07bar`
in `noise_floor.csv`, each measured at the run `noise_run` with the difference `noise`.
"""
function wc_write_x1_report(root::AbstractString, id::AbstractString; noise::Real, formal_order::Real, noise_run::AbstractString, rows::Integer = 1)
    directory = mkpath(joinpath(root, id))
    open(io -> TOML.print(io, Dict("seed" => 1, "refinement" => Dict("formal_order" => formal_order, "flag_factor" => WC_FLAG_FACTOR))), joinpath(directory, "config.toml"), "w")
    open(io -> TOML.print(io, Dict("commit" => "synthetic", "end_time" => "2026-12-15T00:00:01.000Z")), joinpath(directory, "provenance.toml"), "w")
    header = ["part", "name", "run", "compared_run", "id", "value", "compared_value", "difference", "cycle", "cycle_change", "change_ratio", "note"]
    body = [Any["solver", "FP_newton_table6", noise_run, "tighter$k", "v11-productivity-pl0.07bar", 0.68, 0.68 - noise, noise, 0, "", "", ""] for k in 1:rows]
    push!(body, Any["solver", "FP_newton_table6", "a", "b", "v5-purity", 0.8, 0.8, 1.0, 0, "", "", ""])
    wc_write_csv(joinpath(directory, "noise_floor.csv"), header, body)
    return directory
end

"""
    wc_csv(path::AbstractString) -> NamedTuple

The header and rows (each a `Dict` of column to field text) of the CSV file at `path`.
"""
function wc_csv(path::AbstractString)
    lines = readlines(path)
    header = String.(split(first(lines), ','))
    return (; header, rows = [Dict(zip(header, String.(split(line, ',')))) for line in lines[2:end] if !isempty(line)])
end

"""
    wc_config(directory::AbstractString, rows::AbstractVector; noise_id::AbstractString = "v11-productivity-pl0.07bar") -> String

A comparison config in `directory` naming the synthetic X1 report `x1_synthetic` and the
`rows` (each a `Dict` with `label`, `P_L`, `runs`); return its path.
"""
function wc_config(directory::AbstractString, rows::AbstractVector; noise_id::AbstractString = "v11-productivity-pl0.07bar")
    config = Dict{String, Any}(
        "seed" => 1,
        "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => 1),
        "inputs" => Dict(
            "reference_file" => joinpath(pkgdir(CO2CaptureAdsorptionModels), "test", "reference", "ward2022.toml"),
            "x1_report" => "x1_synthetic", "noise_set" => "FP_newton_table6", "noise_id" => noise_id,
        ),
        "rows" => rows,
    )
    path = joinpath(directory, "ward2022_comparison_$(length(readdir(directory))).toml")
    open(io -> TOML.print(io, config), path, "w")
    return path
end

@testset "WC1: comparison.csv and levels.csv on synthetic runs equal the closed forms [ward2022 V1, Sec. 10.1; celik2008 Eqs. (3)-(4); haghpanah2013 M5 (a)]" begin
    reference = Dict(e.id => e for e in load_reference(joinpath(pkgdir(CO2CaptureAdsorptionModels), "test", "reference", "ward2022.toml")))
    root = mktempdir()
    # The floor is measured at the finest 0.07 bar run: that row's own, borrowed by the others (D022).
    wc_write_x1_report(root, "x1_synthetic"; noise = WC_NOISE, formal_order = 1.0, noise_run = "r007_n400")
    L = haghpanah2013_parameters().column.L
    # Row 0.07 bar: productivity exactly first order in h = L/N, so the fine triple's order
    # is 1 and the limit is φ_∞; the finest run's fallback converged (read at its cycle 5).
    φ_∞, slope, E_007 = 0.7, -0.8, 1.45e6
    resolved = [(n, φ_∞ + slope * L / n) for n in WC_NCELLS]
    for (k, (n, φ)) in enumerate(resolved)
        wc_write_run(root, "r007_n$n"; P_L = 7000.0, ncells = n, productivity = φ, E_T = E_007, fallback = k == 4 ? "converged" : "none")
    end
    # Row 0.1 bar: values that alternate in sign of change, finest first 0.709, 0.712, 0.705.
    oscillating = [(50, 0.71), (100, 0.705), (200, 0.712), (400, 0.709)]
    E_010 = 1.8e6
    foreach(((n, φ),) -> wc_write_run(root, "r010_n$n"; P_L = 10000.0, ncells = n, productivity = φ, E_T = E_010), oscillating)
    # Row 0.02 bar: differences between levels of 1e-7, 5e-8 and 2.5e-8, the smallest within
    # WC_FLAG_FACTOR floors, so the row is flagged near the noise floor (D016's rule, D022).
    near = [(n, 0.3 + 1.0e-5 * L / n) for n in WC_NCELLS]
    foreach(((n, φ),) -> wc_write_run(root, "r002_n$n"; P_L = 2000.0, ncells = n, productivity = φ, E_T = 5.0e5), near)
    rows = [
        Dict("label" => "pl0.07bar", "P_L" => 7000.0, "runs" => ["r007_n$n" for n in WC_NCELLS]),
        Dict("label" => "pl0.1bar", "P_L" => 10000.0, "runs" => ["r010_n$n" for n in WC_NCELLS]),
        Dict("label" => "pl0.02bar", "P_L" => 2000.0, "runs" => ["r002_n$n" for n in WC_NCELLS]),
    ]
    config = wc_config(mktempdir(), rows)
    directory = withenv(() -> call_sandbox(wc_sandbox(), :main, config), "RESULTS_ROOT" => root)
    @test isdir(directory)
    comparison, levels = wc_csv(joinpath(directory, "comparison.csv")), wc_csv(joinpath(directory, "levels.csv"))
    @test comparison.header == WC_HEADER
    @test levels.header == WC_LEVELS_HEADER
    close(field::AbstractString, x::Real) = isapprox(parse(Float64, field), x; rtol = 1.0e-10, atol = 1.0e-12)

    @testset "levels.csv" begin
        @test length(levels.rows) == 12
        for (label, prefix, values, E) in (("pl0.07bar", "r007", resolved, E_007), ("pl0.1bar", "r010", oscillating, E_010))
            for (n, φ) in values
                row = only(r for r in levels.rows if r["run"] == "$(prefix)_n$n")
                @test row["label"] == label
                @test parse(Int, row["ncells"]) == n
                @test close(row["h_m"], L / n)
                @test close(row["productivity"], φ)
                @test close(row["E_T_J_per_kg"], E)
                @test row["read_cycle"] == (prefix == "r007" && n == 400 ? "5" : "0")
            end
        end
    end

    @testset "row pl0.07bar: resolved" begin
        row = only(r for r in comparison.rows if r["label"] == "pl0.07bar")
        φ_1 = last(resolved)[2]
        blue, orange = reference["v1-productivity-blue-pl0.07bar"], reference["v1-productivity-orange-pl0.07bar"]
        E_orange = reference["v2-energy-orange-pl0.07bar"]
        @test close(row["P_L_Pa"], 7000.0)
        @test row["finest_run"] == "r007_n400" && row["ncells"] == "400"
        @test close(row["productivity"], φ_1)
        @test row["class"] == "resolved"
        @test close(row["p_used"], 1.0)
        @test close(row["productivity_limit"], φ_∞)
        @test close(row["e_d"], φ_1 - φ_∞)
        @test close(row["noise"], WC_NOISE)
        @test row["noise_run"] == "r007_n400" && row["noise_borrowed"] == "false"
        # D016's flag is for a borrowed floor only.
        @test row["near_noise_floor"] == ""
        @test close(row["blue"], blue.value) && close(row["blue_atol"], blue.atol)
        @test close(row["difference_blue"], φ_1 - blue.value)
        @test close(row["relative_difference_blue"], (φ_1 - blue.value) / blue.value)
        @test row["within_blue"] == string(abs(φ_1 - blue.value) <= blue.atol + blue.rtol * abs(blue.value) + abs(φ_1 - φ_∞))
        @test close(row["orange"], orange.value) && close(row["orange_atol"], orange.atol)
        @test close(row["difference_orange"], φ_1 - orange.value)
        @test close(row["relative_difference_orange"], (φ_1 - orange.value) / orange.value)
        @test row["within_orange"] == string(abs(φ_1 - orange.value) <= orange.atol + orange.rtol * abs(orange.value) + abs(φ_1 - φ_∞))
        @test close(row["E_T_J_per_kg"], E_007)
        @test close(row["E_T_orange"], E_orange.value) && close(row["E_T_orange_atol"], E_orange.atol)
        @test close(row["difference_E_T_orange"], E_007 - E_orange.value)
        @test occursin("not validation", row["note"])
    end

    @testset "row pl0.1bar: oscillatory, no limit and no verdict" begin
        row = only(r for r in comparison.rows if r["label"] == "pl0.1bar")
        blue = reference["v1-productivity-blue-pl0.1bar"]
        @test row["class"] == "oscillatory"
        @test row["productivity_limit"] == "" && row["e_d"] == "" && row["p_used"] == ""
        @test close(row["difference_blue"], 0.709 - blue.value)
        @test row["within_blue"] == "" && row["within_orange"] == ""
        @test row["noise_run"] == "r007_n400" && row["noise_borrowed"] == "true"
        @test row["near_noise_floor"] == "false"
    end

    @testset "row pl0.02bar: borrowed floor, flagged near it [D016's rule; D022]" begin
        row = only(r for r in comparison.rows if r["label"] == "pl0.02bar")
        @test row["noise_borrowed"] == "true"
        @test row["near_noise_floor"] == "true"
    end

    @testset "provenance and inputs" begin
        provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
        @test haskey(provenance, "end_time") && provenance["seed"] == 1
        inputs = TOML.parsefile(joinpath(directory, "inputs.toml"))
        @test inputs["x1_report"] == "x1_synthetic"
        @test sort(inputs["runs"]) == sort(reduce(vcat, [["r$(p)_n$n" for n in WC_NCELLS] for p in ("007", "010", "002")]))
        @test length(inputs["reference_file_sha256"]) == 64
        @test read(joinpath(directory, "config.toml")) == read(config)
    end
end

@testset "WC2: refused inputs, each named in the error [ward2022 V1; experiments rule]" begin
    root = mktempdir()
    wc_write_x1_report(root, "x1_synthetic"; noise = WC_NOISE, formal_order = 1.0, noise_run = "ok_n400")
    for n in WC_NCELLS
        wc_write_run(root, "ok_n$n"; P_L = 7000.0, ncells = n, productivity = 0.7 - 0.8 / n, E_T = 1.45e6)
    end
    wc_write_run(root, "wrong_PL"; P_L = 10000.0, ncells = 400, productivity = 0.7, E_T = 1.0e6)
    wc_write_run(root, "not_converged"; P_L = 7000.0, ncells = 400, productivity = 0.7, E_T = 1.0e6, converged = false)
    wc_write_run(root, "at_cap"; P_L = 7000.0, ncells = 400, productivity = 0.7, E_T = 1.0e6, fallback = "cap")
    wc_write_run(root, "other_dt"; P_L = 7000.0, ncells = 400, productivity = 0.7, E_T = 1.0e6, max_dt = 0.25)
    wc_write_run(root, "other_tol"; P_L = 7000.0, ncells = 400, productivity = 0.7, E_T = 1.0e6, tol = 1.0e-8)
    wc_write_run(root, "departed"; P_L = 7000.0, ncells = 400, productivity = 0.7, E_T = 1.0e6, departures = Dict("operating" => Dict("t_ads" => 0.9)))
    wc_write_run(root, "unfinished"; P_L = 7000.0, ncells = 400, productivity = 0.7, E_T = 1.0e6, finished = false)
    wc_write_x1_report(root, "x1_two_rows"; noise = WC_NOISE, formal_order = 1.0, noise_run = "ok_n400", rows = 2)
    # A floor measured at another nonlinear tolerance than the rows' runs.
    wc_write_x1_report(root, "x1_floor_other_tol"; noise = WC_NOISE, formal_order = 1.0, noise_run = "other_tol")
    configs = mktempdir()
    ok = ["ok_n$n" for n in WC_NCELLS[1:3]]
    row(label::AbstractString, P_L::Real, runs::AbstractVector) = Dict{String, Any}("label" => label, "P_L" => P_L, "runs" => runs)
    refused(config::AbstractString) = withenv(() -> call_sandbox(wc_sandbox(), :main, config), "RESULTS_ROOT" => root)
    @test_throws "wrong_PL" refused(wc_config(configs, [row("pl0.07bar", 7000.0, [ok; "wrong_PL"])]))
    @test_throws "not_converged" refused(wc_config(configs, [row("pl0.07bar", 7000.0, [ok; "not_converged"])]))
    @test_throws "at_cap" refused(wc_config(configs, [row("pl0.07bar", 7000.0, [ok; "at_cap"])]))
    @test_throws "other_dt" refused(wc_config(configs, [row("pl0.07bar", 7000.0, [ok; "other_dt"])]))
    @test_throws "other_tol" refused(wc_config(configs, [row("pl0.07bar", 7000.0, [ok; "other_tol"])]))
    @test_throws "departed" refused(wc_config(configs, [row("pl0.07bar", 7000.0, [ok; "departed"])]))
    @test_throws "unfinished" refused(wc_config(configs, [row("pl0.07bar", 7000.0, [ok; "unfinished"])]))
    # Levels must be distinct and run coarse to fine.
    @test_throws "ok_n100" refused(wc_config(configs, [row("pl0.07bar", 7000.0, ["ok_n50", "ok_n200", "ok_n100"])]))
    @test_throws "three" refused(wc_config(configs, [row("pl0.07bar", 7000.0, ["ok_n50", "ok_n100"])]))
    # A label with no reference entries, a P_L that is not the label's row, a repeated label.
    @test_throws "pl0.04bar" refused(wc_config(configs, [row("pl0.04bar", 4000.0, ok)]))
    @test_throws "7000" refused(wc_config(configs, [row("pl0.07bar", 7000.0, ok), row("pl0.07bar", 7000.0, ok)]))
    @test_throws "10000" refused(wc_config(configs, [row("pl0.07bar", 10000.0, ok)]))
    # The noise floor must be exactly one row of the X1 report.
    @test_throws "v99-none" refused(wc_config(configs, [row("pl0.07bar", 7000.0, ok)]; noise_id = "v99-none"))
    two = wc_config(configs, [row("pl0.07bar", 7000.0, ok)])
    parsed = TOML.parsefile(two)
    parsed["inputs"]["x1_report"] = "x1_two_rows"
    open(io -> TOML.print(io, parsed), two, "w")
    @test_throws "2 rows" refused(two)
    other_floor = wc_config(configs, [row("pl0.07bar", 7000.0, ok)])
    parsed = TOML.parsefile(other_floor)
    parsed["inputs"]["x1_report"] = "x1_floor_other_tol"
    open(io -> TOML.print(io, parsed), other_floor, "w")
    @test_throws "nonlinear tolerance" refused(other_floor)
    # A missing run directory and an unknown entry.
    @test_throws "no_such_run" refused(wc_config(configs, [row("pl0.07bar", 7000.0, [ok; "no_such_run"])]))
    unknown = wc_config(configs, [row("pl0.07bar", 7000.0, ok)])
    parsed = TOML.parsefile(unknown)
    parsed["rows"][1]["extra"] = 1
    open(io -> TOML.print(io, parsed), unknown, "w")
    @test_throws "extra" refused(unknown)
    # Nothing was written for any refused config.
    @test isempty(filter(name -> startswith(name, "ward2022_comparison_"), readdir(root)))
end

@testset "WC3: ward2022_comparison.jl runs from its smoke config on synthetic runs, outputs and provenance well-formed, nothing written in the repository [experiments rule]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    committed = joinpath(repository, "experiments", "configs", "ward2022_comparison_smoke.toml")
    parsed = TOML.parsefile(committed)
    root = mktempdir()
    wc_write_x1_report(root, parsed["inputs"]["x1_report"]; noise = WC_NOISE, formal_order = 1.0, noise_run = last(parsed["rows"][1]["runs"]))
    for row in parsed["rows"], (k, id) in enumerate(row["runs"])
        wc_write_run(root, id; P_L = row["P_L"], ncells = WC_NCELLS[k], productivity = 0.7 - 0.1 / WC_NCELLS[k], E_T = 1.5e6)
    end
    # The committed smoke config names a relative reference file; the copy keeps it.
    config = joinpath(mktempdir(), basename(committed))
    parsed["execution"]["julia_threads"] = Threads.nthreads()
    open(io -> TOML.print(io, parsed), config, "w")
    before = sort!([relpath(joinpath(dir, file), repository) for (dir, _, files) in walkdir(repository) for file in files if !occursin(r"(^|/)(\.git|results)(/|$)", relpath(dir, repository))])
    directory = withenv(() -> call_sandbox(wc_sandbox(), :main, config), "RESULTS_ROOT" => root)
    after = sort!([relpath(joinpath(dir, file), repository) for (dir, _, files) in walkdir(repository) for file in files if !occursin(r"(^|/)(\.git|results)(/|$)", relpath(dir, repository))])
    @test after == before
    @test realpath(dirname(directory)) == realpath(root)
    @test startswith(basename(directory), "ward2022_comparison_")
    @test sort(readdir(directory)) == sort(["comparison.csv", "config.toml", "inputs.toml", "levels.csv", "provenance.toml"])
    provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
    @test all(haskey(provenance, key) for key in ("commit", "dirty", "manifest_sha256", "julia_version", "seed", "start_time", "end_time"))
    @test wc_csv(joinpath(directory, "comparison.csv")).header == WC_HEADER
    @test length(wc_csv(joinpath(directory, "comparison.csv")).rows) == length(parsed["rows"])
    @test wc_csv(joinpath(directory, "levels.csv")).header == WC_LEVELS_HEADER
end
