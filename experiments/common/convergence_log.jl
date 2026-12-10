# The record of the Newton residuals of each ministep, for Celik rows 1 and 2 (X1 addendum
# plan, docs/plans/haghpanah2013-reproduction-x1-iterative-convergence.md, W1-W3):
# a `post_ministep_hook` that copies the convergence errors Jutul reports per iteration,
# the decrease from the first iteration to the check that passed, its summary, the
# optional `[convergence_log]` config table and the byte comparison with a kept run.
# Records solver output; implements no equation. Row 2's "selected, critically important,
# variables" are read as these residuals (plan question 5); that reading is entered in
# celik2008 by the user. Included by haghpanah2013.jl.

"""
    CELIK_ROW1_DECREASES -> Tuple{Float64, Float64}

The decreases of the normalised residuals that celik2008 Sec. 4, row 1 asks for: "at
least three (preferably four) orders of magnitude", 10³ and 10⁴ (U4 reads the decrease
per ministep from the first Newton iteration).

Ref: [celik2008, Sec. 4, row 1; Sec. 8.1; U4]
"""
const CELIK_ROW1_DECREASES = (1.0e3, 1.0e4)

"""
    residual_rows(report::AbstractDict) -> Vector{NamedTuple}

The convergence errors of one Jutul ministep report (Jutul 0.5.2): one row per iteration
of `report[:steps]` (src/simulator/simulator.jl:587-614) × unit × equation × criterion ×
component of its `:errors` (src/multimodel/model.jl:1241-1286; src/models.jl:850-897),
with `iteration` (from 1), `solved` (whether the iteration solved a linear system after
its check), `unit`, `equation`, `criterion`, `component` (strings), `residual` (the
criterion's value, Mocca's normalised residual, 1 or K) and `tolerance` (the value it is
checked against). The values are copied to `Float64` at once, so the rows keep nothing of
the report, whose arrays the solver reuses. Every iteration report starts with `:errors`
set to `missing` (src/simulator/simulator.jl:556-568); one still `missing` gives no
rows, a guard only, since with `check_before_solve` the check comes first. Iteration 1's
errors are those of the previous state over the new step, checked before any solve
(`check_before_solve`, src/simulator/config.jl:25). A criterion's `names` may be one
string where it has one row (Jutul's default criterion, src/equations.jl:638-639).

Ref: [celik2008, Sec. 4, row 1; U4]
"""
function residual_rows(report::AbstractDict)
    rows = NamedTuple[]
    for (iteration, step) in enumerate(report[:steps])
        ismissing(get(step, :errors, missing)) && continue
        solved = Bool(get(step, :solved, false))
        for (unit, equations) in pairs(step[:errors]), equation in equations
            for (criterion, values) in pairs(equation.criterions)
                tolerance = Float64(equation.tolerances[criterion])
                names = values.names isa AbstractString ? [values.names] : values.names
                for (k, residual) in enumerate(values.errors)
                    component = k <= length(names) ? string(names[k]) : string(k)
                    push!(
                        rows, (;
                            iteration, solved, unit = string(unit), equation = string(equation.name),
                            criterion = string(criterion), component, residual = Float64(residual), tolerance,
                        ),
                    )
                end
            end
        end
    end
    return rows
end

"""
    residual_hook(sink::AbstractVector) -> Function

A `post_ministep_hook` for Jutul's simulator config (Jutul 0.5.2,
src/simulator/config.jl:66), passed through Mocca's `simulate`, `simulate_process` and
`cyclic_steady_state`: after each ministep, accepted or not, it pushes `(; dt, success,
rows)` onto `sink`, with the ministep's length (s), whether it was accepted and its
`residual_rows`, and returns `(done, report)` unchanged (src/simulator/simulator.jl:619-622),
so that the simulation is not altered. Built as `profiling_hook` of
experiments/profile.jl is, a `Base.Fix1` of `Base.invokelatest`, so that Jutul can call
it from code compiled before the script was included.
"""
function residual_hook(sink::AbstractVector)
    record = (done, report, sim, dt, forces, max_iter, cfg) -> begin
        push!(sink, (; dt = Float64(report[:dt]), success = Bool(report[:success]), rows = residual_rows(report)))
        (done, report)
    end
    return Base.Fix1(Base.invokelatest, record)
end

"""
    ministep_decrease(entry::NamedTuple) -> Vector{NamedTuple}

The decrease of each criterion and component over one ministep `entry` of
`residual_hook`: one row per unit × equation × criterion × component, with `first`, its
residual at iteration 1, `final`, its residual at the last iteration (the check that
passed), `iterations`, the iterations that solved, `case` and `decrease`, and
`tolerance`. `case` is `"ratio"` when `first` and `final` are both above 0, with
`decrease = first / final`; `"first_zero"` when `first` is 0, an equation already exactly
satisfied before any solve, for which no decrease is defined; and `"final_zero"` when
only `final` is 0, an unbounded decrease. In both zero cases `decrease` is `nothing`
(decided 2026-12-10, (a)), so no written number is infinite. Empty for a rejected
ministep: the decrease runs to the check that passed (celik2008 U4).

Ref: [celik2008, Sec. 4, row 1; U4]
"""
function ministep_decrease(entry::NamedTuple)
    (entry.success && !isempty(entry.rows)) || return NamedTuple[]
    last_iteration = maximum(row.iteration for row in entry.rows)
    iterations = count(row -> row.solved, unique(row -> row.iteration, entry.rows))
    key = row -> (row.unit, row.equation, row.criterion, row.component)
    final = Dict(key(row) => row for row in entry.rows if row.iteration == last_iteration)
    decrease = NamedTuple[]
    for row in entry.rows
        row.iteration == 1 || continue
        last_row = final[key(row)]
        case = row.residual == 0 ? "first_zero" : last_row.residual == 0 ? "final_zero" : "ratio"
        ratio = case == "ratio" ? row.residual / last_row.residual : nothing
        push!(
            decrease, (;
                row.unit, row.equation, row.criterion, row.component, first = row.residual,
                final = last_row.residual, iterations, case, decrease = ratio, tolerance = last_row.tolerance,
            ),
        )
    end
    return decrease
end

"""
    residual_summary(rows::AbstractVector) -> Vector{NamedTuple}

Per unit × equation × criterion × component of the `ministep_decrease` rows `rows`, in
the order first met: `ministeps`, their number; `first_zero` and `final_zero`, how many
are of each zero case of `ministep_decrease`; `decrease_ge_1e3` and `decrease_ge_1e4`,
how many of the ministeps with a non-zero first residual reach each decrease of
`CELIK_ROW1_DECREASES` (celik2008 Sec. 4, row 1), a `final_zero` ministep counted as
reaching both; and `min_decrease` and `median_decrease` over the `"ratio"` ministeps,
`nothing` if there are none.

Ref: [celik2008, Sec. 4, row 1; Sec. 8.1; U4]
"""
function residual_summary(rows::AbstractVector)
    groups = Dict{NTuple{4, String}, Vector{Any}}()
    order = NTuple{4, String}[]
    for row in rows
        key = (row.unit, row.equation, row.criterion, row.component)
        haskey(groups, key) || (groups[key] = Any[]; push!(order, key))
        push!(groups[key], row)
    end
    low, high = CELIK_ROW1_DECREASES
    summary = NamedTuple[]
    for key in order
        group = groups[key]
        ratios = Float64[row.decrease for row in group if row.case == "ratio"]
        final_zero = count(row -> row.case == "final_zero", group)
        push!(
            summary, (;
                unit = key[1], equation = key[2], criterion = key[3], component = key[4], ministeps = length(group),
                first_zero = count(row -> row.case == "first_zero", group), final_zero,
                decrease_ge_1e3 = final_zero + count(>=(low), ratios), decrease_ge_1e4 = final_zero + count(>=(high), ratios),
                min_decrease = isempty(ratios) ? nothing : minimum(ratios),
                median_decrease = isempty(ratios) ? nothing : sorted_median(ratios),
            ),
        )
    end
    return summary
end

"""
    sorted_median(values::AbstractVector{<:Real}) -> Real

The median of the non-empty `values`, the mean of the two middle values for an even count.
"""
function sorted_median(values::AbstractVector{<:Real})
    sorted = sort(values)
    n = length(sorted)
    return isodd(n) ? sorted[(n + 1) ÷ 2] : (sorted[n ÷ 2] + sorted[n ÷ 2 + 1]) / 2
end

"""
    CONVERGENCE_LOG_WINDOWS -> Tuple{String, String}

The values of `[convergence_log] window` (question 3): `"estimates"`, the solves the
reported numbers come from, and `"full"`, every ministep of every call.
"""
const CONVERGENCE_LOG_WINDOWS = ("estimates", "full")

"""
    convergence_log_settings(config::AbstractDict) -> Union{Nothing, NamedTuple}

`nothing` if the config has no `[convergence_log]` table; otherwise `(; window,
kept_run)`: `window`, `:estimates` (the default) or `:full`; `kept_run`, the name of the
run directory under the results root whose results the logged run is compared with
(`identity.csv`), or `nothing`. An unknown entry or window value is refused, naming it,
and `kept_run` must be a plain directory name.
"""
function convergence_log_settings(config::AbstractDict)
    haskey(config, "convergence_log") || return nothing
    table = config_table(config, "convergence_log")
    check_known_entries(table, ("window", "kept_run"); table_name = "convergence_log")
    window = get(table, "window", "estimates")
    window in CONVERGENCE_LOG_WINDOWS || throw(
        ArgumentError(
            "[convergence_log] window must be one of $(join(repr.(CONVERGENCE_LOG_WINDOWS), ", ")), got $(repr(window))",
        ),
    )
    kept_run = get(table, "kept_run", nothing)
    if kept_run !== nothing
        (kept_run isa AbstractString && !isempty(kept_run) && basename(kept_run) == kept_run && kept_run ∉ (".", "..")) ||
            throw(ArgumentError("[convergence_log] kept_run must name a run directory, got $(repr(kept_run))"))
        kept_run = String(kept_run)
    end
    return (; window = Symbol(window), kept_run)
end

"""
    kept_run_directory(settings::Union{Nothing, NamedTuple}) -> Union{Nothing, String}

The directory of `settings.kept_run` under the results root (`results_root()`), or
`nothing` without one. Refused, naming it, if it is not a directory there, so that the
check comes before a run directory is made.
"""
function kept_run_directory(settings::Union{Nothing, NamedTuple})
    (settings === nothing || settings.kept_run === nothing) && return nothing
    directory = joinpath(CCAM.results_root(), settings.kept_run)
    isdir(directory) || throw(ArgumentError("[convergence_log] kept_run $(repr(settings.kept_run)) is not a run directory in $(repr(CCAM.results_root()))"))
    return directory
end

"""
    newton_residuals_header(label::AbstractString) -> Vector{String}

Columns of `newton_residuals.csv`, one row per row of `residual_rows`: `label` (`cycle`
or `chunk`), the ministep's number within its call (from 1, rejected ministeps counted),
its start within the call and length (s), whether it was accepted, then the fields of
`residual_rows`. For cycle 0 of css_cycle.jl in window "full", the "call" is the whole
`Mocca.cyclic_steady_state` solve, its internal simulations one after another.
"""
newton_residuals_header(label::AbstractString) = [
    label, "ministep", "t_start_s", "dt_s", "success", "iteration", "solved", "unit", "equation", "criterion",
    "component", "residual", "tolerance",
]

"""
    residual_decrease_header(label::AbstractString) -> Vector{String}

Columns of `residual_decrease.csv`, one row per accepted ministep × criterion × component
(`ministep_decrease`), with the ministep's `label`, number, start and length as in
`newton_residuals_header`; `decrease` is empty unless `case` is `ratio`.
"""
residual_decrease_header(label::AbstractString) = [
    label, "ministep", "t_start_s", "dt_s", "unit", "equation", "criterion", "component", "first", "final",
    "iterations", "case", "decrease", "tolerance",
]

"""
    RESIDUAL_SUMMARY_HEADER -> Vector{String}

Columns of `residual_summary.csv`, the fields of `residual_summary`; the minimum and
median are empty where there is no ratio.
"""
const RESIDUAL_SUMMARY_HEADER = [
    "unit", "equation", "criterion", "component", "ministeps", "first_zero", "final_zero", "decrease_ge_1e3",
    "decrease_ge_1e4", "min_decrease", "median_decrease",
]

"""
    start_convergence_log(run::CO2CaptureAdsorptionModels.Run, settings::NamedTuple, label::AbstractString) -> NamedTuple

Create `newton_residuals.csv` and `residual_decrease.csv` in `run`'s directory, with
first column `label`, and return the log: `settings`, `label` and `decreases`, the
`ministep_decrease` rows so far, for `residual_summary.csv` at the end
(`finish_convergence_log`).
"""
function start_convergence_log(run::CO2CaptureAdsorptionModels.Run, settings::NamedTuple, label::AbstractString)
    create_output(run, "newton_residuals.csv", csv_header(newton_residuals_header(label)))
    create_output(run, "residual_decrease.csv", csv_header(residual_decrease_header(label)))
    return (; settings, label, decreases = NamedTuple[])
end

"""
    append_convergence_log(run::CO2CaptureAdsorptionModels.Run, log::NamedTuple, index::Integer, sink::AbstractVector; iterations::Bool) -> Nothing

Append the ministeps of one call, the `residual_hook` entries `sink`, as `index` (the
cycle or chunk): their `ministep_decrease` rows to `residual_decrease.csv` and to
`log.decreases`, and their rows to `newton_residuals.csv`, every ministep's if
`iterations` and only the rejected ministeps' otherwise. Ministeps are numbered from 1
within the call, and each starts at the sum of the accepted lengths before it (s).
"""
function append_convergence_log(
        run::CO2CaptureAdsorptionModels.Run, log::NamedTuple, index::Integer, sink::AbstractVector; iterations::Bool,
    )
    residual_io, decrease_io = IOBuffer(), IOBuffer()
    t_start = 0.0
    for (ministep, entry) in enumerate(sink)
        lead = (index, ministep, t_start, entry.dt)
        if iterations || !entry.success
            for row in entry.rows
                fields = (
                    lead..., entry.success, row.iteration, row.solved, row.unit, row.equation, row.criterion,
                    row.component, row.residual, row.tolerance,
                )
                println(residual_io, join(string.(fields), ','))
            end
        end
        for row in ministep_decrease(entry)
            push!(log.decreases, row)
            fields = (
                lead..., row.unit, row.equation, row.criterion, row.component, row.first, row.final,
                row.iterations, row.case, something(row.decrease, ""), row.tolerance,
            )
            println(decrease_io, join(string.(fields), ','))
        end
        entry.success && (t_start += entry.dt)
    end
    # append_output refuses an empty append (no rejected ministep, or no accepted one).
    for (file, io) in (("newton_residuals.csv", residual_io), ("residual_decrease.csv", decrease_io))
        text = String(take!(io))
        isempty(text) || append_output(run, file, text)
    end
    return nothing
end

"""
    finish_convergence_log(run::CO2CaptureAdsorptionModels.Run, log::NamedTuple) -> Nothing

Write `residual_summary.csv` (`RESIDUAL_SUMMARY_HEADER`) from `log.decreases`.
"""
function finish_convergence_log(run::CO2CaptureAdsorptionModels.Run, log::NamedTuple)
    summary = residual_summary(log.decreases)
    columns = AbstractVector[
        [something(getproperty(row, Symbol(name)), "") for row in summary] for name in RESIDUAL_SUMMARY_HEADER
    ]
    write_output(run, "residual_summary.csv", csv_text(RESIDUAL_SUMMARY_HEADER, columns))
    return nothing
end

"""
    identity_rows(directory::AbstractString, kept::AbstractString, files::AbstractVector{<:AbstractString}) -> Vector{NamedTuple}

For each of `files`, whether it is byte for byte the same in the run `directory` and the
kept run `kept` (X1 addendum plan W3): `(; file, identical)`, with `identical` `true`,
`false`, or `nothing` if the kept run has no such file (an output added since its commit).
"""
function identity_rows(directory::AbstractString, kept::AbstractString, files::AbstractVector{<:AbstractString})
    return [
        (;
            file = String(file),
            identical = isfile(joinpath(kept, file)) ? read(joinpath(directory, file)) == read(joinpath(kept, file)) : nothing,
        ) for file in files
    ]
end

"""
    write_identity(run::CO2CaptureAdsorptionModels.Run, kept::Union{Nothing, AbstractString}, files::AbstractVector{<:AbstractString}) -> Nothing

Write `identity.csv` (columns `file`, `kept_run`, `identical`, the last `true`, `false` or
`absent`) from `identity_rows` of `run`'s directory against the kept run directory
`kept`; nothing without one. A difference is a result to report, not corrected.
"""
function write_identity(
        run::CO2CaptureAdsorptionModels.Run, kept::Union{Nothing, AbstractString}, files::AbstractVector{<:AbstractString},
    )
    kept === nothing && return nothing
    rows = identity_rows(run.directory, kept, files)
    columns = AbstractVector[
        [row.file for row in rows], fill(basename(kept), length(rows)),
        [row.identical === nothing ? "absent" : string(row.identical) for row in rows],
    ]
    write_output(run, "identity.csv", csv_text(["file", "kept_run", "identical"], columns))
    return nothing
end
