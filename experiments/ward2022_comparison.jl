# Ward and Pini comparison (plan approved 2026-12-15, options (a) productivity only and (a)
# full grid sequences): this package's steady-state productivity at the Table 6 rows of
# [haghpanah2013], on the bed-volume basis (M5 (a)), against [ward2022] V1: Ward and Pini's
# model (blue bars) and Haghpanah et al. as Ward and Pini plot them (orange bars), with the
# grid error of each row's N sequence (celik2008, `classify_sequence`); E_T is written
# against the orange bars only, since the blue E_T uses a pressure-dependent pump
# efficiency outside this package and the verified spec ([ward2022] Sec. 11 notes). A
# comparison between implementations, not validation. Reads kept runs only; simulates
# nothing.
#
# Run from the repository root: julia --project experiments/ward2022_comparison.jl <config.toml>
# The config's run IDs, and the X1 report it names, are read under the results root
# (`results/`, or the directory RESULTS_ROOT names).

# The X1 report's run reader, so that a Newton run is read at the same cycle and refused
# for the same reasons as in X1 (load_run; question 14; D010). Its `main` runs only when
# x1_report.jl is the program.
module X1Report
    Base.include(@__MODULE__, joinpath(@__DIR__, "x1_report.jl"))
end

using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using SHA: sha256
using TOML: TOML

const CONFIG_ENTRIES = ("seed", "execution", "inputs", "rows")
const INPUT_ENTRIES = ("reference_file", "x1_report", "noise_set", "noise_id")
const ROW_ENTRIES = ("label", "P_L", "runs")
const COMPARISON_NOTE = "comparison between implementations, not validation; blue E_T not compared (another pump efficiency, ward2022 Sec. 11)"

"""
    COMPARISON_HEADER -> Vector{String}

Columns of `comparison.csv`, one line per row of the config: the row's label and low
pressure (Pa); its finest run and N; the productivity there (mol m⁻³ s⁻¹, bed volume,
haghpanah2013 M5 (a)); the class of the N sequence, its fine and used orders, limit and
the error `e_d` at the finest level (`classify_sequence`; empty where the class has none);
the noise floor used, the run it was measured at, whether it is borrowed (that run is not
one of the row's) and, for a borrowed floor, whether the row's smallest difference
between levels is within `flag_factor` floors (`near_noise_floor`; D016's rule, D022;
empty for the row's own floor); per bar, blue then orange,
the value and atol of its reference entry, the difference finest − bar, relative to the
bar, and whether |difference| ≤ atol + rtol |bar| + |e_d| (empty without `e_d`); E_T at the finest run (J kg⁻¹) against the orange energy bar; a
note.
"""
const COMPARISON_HEADER = [
    "label", "P_L_Pa", "finest_run", "ncells", "productivity", "class", "p_fine", "p_used", "productivity_limit",
    "e_d", "noise", "noise_run", "noise_borrowed", "near_noise_floor", "blue", "blue_atol", "difference_blue", "relative_difference_blue", "within_blue", "orange",
    "orange_atol", "difference_orange", "relative_difference_orange", "within_orange", "E_T_J_per_kg", "E_T_orange",
    "E_T_orange_atol", "difference_E_T_orange", "note",
]

"""
    LEVELS_HEADER -> Vector{String}

Columns of `levels.csv`: per row and run, N, h = L/N (m), the cycle read, the
productivity (mol m⁻³ s⁻¹) and E_T (J kg⁻¹) there.
"""
const LEVELS_HEADER = ["label", "run", "ncells", "h_m", "read_cycle", "productivity", "E_T_J_per_kg"]

"""
    reference_ids(label::AbstractString) -> NamedTuple

The ids of the [ward2022] reference entries of a row `label`: the blue and orange
productivity bars (V1) and the orange energy bar (V2).
"""
reference_ids(label::AbstractString) = (;
    blue = "v1-productivity-blue-$label", orange = "v1-productivity-orange-$label",
    energy_orange = "v2-energy-orange-$label",
)

"""
    bar_pressure(entry::ReferenceEntry) -> Real

The low pressure (Pa) of the Table S1 row a [ward2022] entry names in its conditions,
"p_L = <x> bar", converted to Pa; an `ArgumentError` if it names none.
"""
function bar_pressure(entry::ReferenceEntry)
    m = match(r"p_L = ([0-9.]+) bar", entry.conditions)
    m === nothing && throw(ArgumentError("reference entry $(repr(entry.id)) names no p_L in its conditions $(repr(entry.conditions))"))
    return parse(Float64, m[1]) * 1.0e5
end

"""
    comparison_settings(config::AbstractDict, repository::AbstractString) -> NamedTuple

The checked config: `reference_file` (path relative to `repository`, or absolute) with its
entries by id, the X1 report run ID and the noise set and id of its `noise_floor.csv`, and
the `rows`, each with a distinct `label`, its `P_L` (Pa, equal to the p_L of the label's
reference entries) and at least three run IDs, coarse to fine. Unknown or missing entries
are refused.
"""
function comparison_settings(config::AbstractDict, repository::AbstractString)
    X1Report.check_known_entries(config, CONFIG_ENTRIES; table_name = "ward2022_comparison config")
    X1Report.execution_settings(config)
    inputs = X1Report.config_table(config, "inputs")
    X1Report.check_known_entries(inputs, INPUT_ENTRIES; table_name = "inputs")
    reference_file = joinpath(repository, X1Report.text_entry(inputs, "reference_file", "inputs"))
    isfile(reference_file) || throw(ArgumentError("[inputs] reference_file: no file $(repr(reference_file))"))
    reference = Dict(entry.id => entry for entry in load_reference(reference_file))
    tables = get(config, "rows", nothing)
    (tables isa AbstractVector && !isempty(tables) && all(t -> t isa AbstractDict, tables)) ||
        throw(ArgumentError("[[rows]] must be a non-empty array of tables, got $(repr(tables))"))
    rows = map(tables) do table
        X1Report.check_known_entries(table, ROW_ENTRIES; table_name = "rows")
        label = X1Report.text_entry(table, "label", "rows")
        P_L = X1Report.positive_real(table, "P_L", "Pa"; table_name = "rows")
        ids = reference_ids(label)
        for id in ids
            haskey(reference, id) || throw(ArgumentError("[[rows]] label $(repr(label)): no reference entry $(repr(id))"))
            # Round-off only: 0.07 bar × 1e5 Pa/bar is not exactly 7000.0 in floating point.
            isapprox(bar_pressure(reference[id]), P_L; rtol = 1.0e-12) ||
                throw(ArgumentError("[[rows]] label $(repr(label)): P_L = $P_L Pa, but $(repr(id)) is at $(bar_pressure(reference[id])) Pa"))
        end
        runs = get(table, "runs", nothing)
        (runs isa AbstractVector && all(r -> r isa AbstractString && !isempty(r), runs)) ||
            throw(ArgumentError("[[rows]] label $(repr(label)): runs must be a list of run IDs, got $(repr(runs))"))
        length(runs) >= 3 || throw(ArgumentError("[[rows]] label $(repr(label)): an N sequence needs at least three runs, got $(length(runs))"))
        (; label, P_L, runs = String.(runs), ids)
    end
    labels = [row.label for row in rows]
    allunique(labels) || throw(ArgumentError("[[rows]] labels must be distinct, got $(join(labels, ", ")) (P_L $(join([row.P_L for row in rows], ", ")) Pa)"))
    return (;
        reference_file, reference, rows, x1_report = X1Report.text_entry(inputs, "x1_report", "inputs"),
        noise_set = X1Report.text_entry(inputs, "noise_set", "inputs"), noise_id = X1Report.text_entry(inputs, "noise_id", "inputs"),
    )
end

"""
    x1_noise_and_order(root::AbstractString, settings::NamedTuple) -> NamedTuple

From the finished X1 report run `settings.x1_report` under `root`: `noise`, |difference|
of the one `solver` row of `noise_floor.csv` with set `settings.noise_set` and id
`settings.noise_id` (in the unit of that observable); `noise_run`, the run it was measured
at, and `nonlinear_tolerance`, that run's (1), read from its config under `root`; and
`formal_order` and `flag_factor`, the report config's `[refinement]` entries. Anything
else is an `ArgumentError` naming the report.
"""
function x1_noise_and_order(root::AbstractString, settings::NamedTuple)
    directory = joinpath(root, settings.x1_report)
    isdir(directory) || throw(ArgumentError("no X1 report run directory $(repr(settings.x1_report)) in $(repr(root))"))
    haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time") ||
        throw(ArgumentError("X1 report $(repr(settings.x1_report)) did not finish (no end_time)"))
    columns = X1Report.csv_columns(joinpath(directory, "noise_floor.csv"))
    matches = findall(
        k -> columns["part"][k] == "solver" && columns["name"][k] == settings.noise_set && columns["id"][k] == settings.noise_id,
        eachindex(columns["part"]),
    )
    length(matches) == 1 ||
        throw(ArgumentError("X1 report $(repr(settings.x1_report)): $(length(matches)) rows of solver noise for $(settings.noise_set), $(settings.noise_id), not 1"))
    refinement = X1Report.config_table(TOML.parsefile(joinpath(directory, "config.toml")), "refinement")
    formal_order = X1Report.positive_real(refinement, "formal_order", "1"; table_name = "refinement")
    flag_factor = X1Report.positive_real(refinement, "flag_factor", "1"; table_name = "refinement")
    noise_run = columns["run"][only(matches)]
    run_config = joinpath(root, noise_run, "config.toml")
    isfile(run_config) || throw(ArgumentError("X1 report $(repr(settings.x1_report)): its noise run $(repr(noise_run)) has no config in $(repr(root))"))
    numerics = X1Report.config_table(TOML.parsefile(run_config), "numerics")
    nonlinear_tolerance = X1Report.positive_real(numerics, "nonlinear_tolerance", "1")
    return (; noise = abs(parse(Float64, columns["difference"][only(matches)])), noise_run, nonlinear_tolerance, formal_order, flag_factor)
end

"""
    level_values(run::NamedTuple, row::NamedTuple) -> NamedTuple

The values of a Newton run of `row` at the cycle X1 reads (`load_run`'s `read_cycle`):
`productivity` (mol m⁻³ s⁻¹), `E_T` (J kg⁻¹), `read_cycle`, `ncells` and `h` = L/N (m).
Refuses, naming the run, a run that is not a Newton cycle run, is at another operating
point or has departures, did not converge without a converged fallback, or whose fallback
reached its cap (X1 question 14 (a); D010).
"""
function level_values(run::NamedTuple, row::NamedTuple)
    run.script == "css_cycle" || throw(ArgumentError("run $(repr(run.id)) is a $(run.script) run, not a Newton cycle run"))
    (run.point == run.case_point && run.p.operating.P_L == row.P_L && startswith(run.case_point, "table6_")) ||
        throw(ArgumentError("run $(repr(run.id)) is at $(run.point) (P_L = $(run.p.operating.P_L) Pa), not the Table 6 row at $(row.P_L) Pa without departures"))
    run.newton.fallback == "cap" && throw(ArgumentError("run $(repr(run.id)): the Newton fallback reached its cap"))
    (run.newton.converged || run.newton.fallback == "converged") ||
        throw(ArgumentError("run $(repr(run.id)): Newton did not converge and no fallback converged"))
    k = findfirst(==(run.newton.read_cycle), run.performance["cycle"])
    k === nothing && throw(ArgumentError("run $(repr(run.id)) has no performance row of cycle $(run.newton.read_cycle)"))
    return (;
        productivity = run.performance["productivity_mol_m3_s"][k], E_T = run.performance["E_T_J_per_kg"][k],
        read_cycle = run.newton.read_cycle, run.ncells, h = run.p.column.L / run.ncells,
    )
end

"""
    check_sequence(row::NamedTuple, runs::AbstractVector{<:NamedTuple}) -> Nothing

Refuses, naming the run, a row whose runs (coarse to fine) do not have strictly
increasing N, or differ from the first in `max_dt`, `first_dt` (s), nonlinear tolerance,
Newton settings or `tol`: an N sequence varies N only.
"""
function check_sequence(row::NamedTuple, runs::AbstractVector{<:NamedTuple})
    first_run = first(runs)
    settings(run::NamedTuple) = (run.max_dt, run.first_dt, run.keep_step_pattern, run.nonlinear_tolerance, run.route, run.css_tol)
    for (previous, run) in zip(runs[1:(end - 1)], runs[2:end])
        run.ncells > previous.ncells ||
            throw(ArgumentError("[[rows]] $(row.label): run $(repr(run.id)) has N = $(run.ncells), not above $(repr(previous.id))'s $(previous.ncells); list the runs coarse to fine"))
    end
    for run in runs
        settings(run) == settings(first_run) ||
            throw(ArgumentError("[[rows]] $(row.label): run $(repr(run.id)) differs from $(repr(first_run.id)) in max_dt, first_dt (s), tolerance or Newton settings"))
    end
    return nothing
end

"""
    within(difference::Real, entry::ReferenceEntry, e_d::Union{Nothing, Real}) -> Union{Nothing, Bool}

Whether |difference| ≤ atol + rtol |value| of the reference `entry` plus |e_d|, or
`nothing` without an error estimate.
"""
within(difference::Real, entry::ReferenceEntry, e_d::Union{Nothing, Real}) =
    e_d === nothing ? nothing : abs(difference) <= entry.atol + entry.rtol * abs(entry.value) + abs(e_d)

"""
    row_outputs(row::NamedTuple, runs::AbstractVector{<:NamedTuple}, reference::AbstractDict, x1::NamedTuple) -> NamedTuple

The `levels.csv` lines and the `comparison.csv` line of `row` (columns as
`LEVELS_HEADER` and `COMPARISON_HEADER`), from its `runs` (coarse to fine), the reference
entries and the X1 noise floor and formal order `x1`.

A floor measured at another run is borrowed (D022, as D016 for X1).

Ref: [celik2008, Eqs. (3)-(4); U1]; [eca2019, Eq. (4)] through `classify_sequence`; [ward2022, Sec. 10.1, Sec. 11 V1, V2]
"""
function row_outputs(row::NamedTuple, runs::AbstractVector{<:NamedTuple}, reference::AbstractDict, x1::NamedTuple)
    check_sequence(row, runs)
    first(runs).nonlinear_tolerance == x1.nonlinear_tolerance ||
        throw(ArgumentError("[[rows]] $(row.label): its runs are at nonlinear tolerance $(first(runs).nonlinear_tolerance), the X1 noise floor's run $(repr(x1.noise_run)) at $(x1.nonlinear_tolerance)"))
    values = [level_values(run, row) for run in runs]
    levels = [Any[row.label, run.id, v.ncells, v.h, v.read_cycle, v.productivity, v.E_T] for (run, v) in zip(runs, values)]
    finest, φ_1 = last(runs), last(values).productivity
    result = classify_sequence(
        reverse([v.h for v in values]), reverse([v.productivity for v in values]);
        noise = x1.noise, formal_order = x1.formal_order, h_unit = "m",
    )
    e_d = result.e_d === nothing ? nothing : first(result.e_d)
    finest_first = reverse([v.productivity for v in values])
    borrowed = !(x1.noise_run in row.runs)
    # D016's flag, as X1 computes it: only where the floor is borrowed.
    near = borrowed ? near_noise_floor(finest_first, x1.noise; factor = x1.flag_factor) : nothing
    blue, orange, energy = (reference[id] for id in row.ids)
    bar(entry::ReferenceEntry) = Any[
        entry.value, entry.atol, φ_1 - entry.value, (φ_1 - entry.value) / entry.value, within(φ_1 - entry.value, entry, e_d),
    ]
    E_1 = last(values).E_T
    line = Any[
        row.label, row.P_L, finest.id, finest.ncells, φ_1, result.class, result.p_fine, result.p_used, result.φ_o, e_d,
        x1.noise, x1.noise_run, borrowed, near, bar(blue)..., bar(orange)..., E_1, energy.value, energy.atol, E_1 - energy.value, COMPARISON_NOTE,
    ]
    return (; levels, line)
end

"""
    main(config_path::AbstractString) -> String

Read the runs and X1 report the config names under the results root, write
`comparison.csv`, `levels.csv` and `inputs.toml` (the reference file and its SHA-256, the
X1 report and the runs) to a new run directory, and return its path. Every input is
checked before the directory is made.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    settings = comparison_settings(config, package_root())
    X1Report.apply_execution(config)
    root = results_root()
    ids = reduce(vcat, [row.runs for row in settings.rows])
    missing_ids = filter(id -> !isdir(joinpath(root, id)), ids)
    isempty(missing_ids) || throw(ArgumentError("no run directory in $(repr(root)) for $(join(missing_ids, ", "))"))
    x1 = x1_noise_and_order(root, settings)
    outputs = [row_outputs(row, [X1Report.load_run(root, id) for id in row.runs], settings.reference, x1) for row in settings.rows]

    # Nothing is simulated: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("ward2022_comparison", config_path)
    write_output(run, "comparison.csv", X1Report.table_text(COMPARISON_HEADER, [o.line for o in outputs]))
    write_output(run, "levels.csv", X1Report.table_text(LEVELS_HEADER, reduce(vcat, [o.levels for o in outputs])))
    inputs = Dict(
        "reference_file" => settings.reference_file,
        "reference_file_sha256" => bytes2hex(open(sha256, settings.reference_file)),
        "x1_report" => settings.x1_report, "runs" => ids,
    )
    write_output(run, "inputs.toml", sprint(io -> TOML.print(io, inputs; sorted = true)))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/ward2022_comparison.jl <config.toml>")
    main(only(ARGS))
end
