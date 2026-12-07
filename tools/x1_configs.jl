# Generator of the X1 run configs and run list (docs/plans/haghpanah2013-reproduction-x1-error-budget.md,
# W1; question 9 (a)): reads the level file tools/x1_levels.toml and writes one run config
# per distinct run of its sets and the run list run_list/x1_runs.toml of every distinct
# run, written or not, which experiments/throughput_report.jl reads (W9), into an empty or
# absent output directory. It writes no batch config: the throughput report writes the X1
# batches into its run directory at the concurrency it computes (X1 plan, M4).
# The output for the repository is
# experiments/configs/x1/, committed, and checked byte for byte by test EB22
# (test/x1_configs.jl).
#
#     julia --project tools/x1_configs.jl tools/x1_levels.toml experiments/configs/x1
using CO2CaptureAdsorptionModels: CO2CaptureAdsorptionModels, table6_operating
using TOML: TOML

# Base.include: the tests include this file into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "..", "experiments", "common", "config_checks.jl"))

# Where the generated configs live in the repository; the run list names configs by this
# path whatever the output directory, so that a regeneration into mktempdir() is identical.
const X1_CONFIG_DIRECTORY = "experiments/configs/x1"
const ROUTES = ("breakthrough", "plain", "newton")
const ROUTE_SCRIPTS = Dict(
    "breakthrough" => "experiments/breakthrough.jl", "plain" => "experiments/cycle.jl", "newton" => "experiments/css_cycle.jl",
)
const ROUTE_STEMS = Dict("breakthrough" => "bt", "plain" => "plain", "newton" => "newton")
# The kind of each route in the throughput report's run list (experiments/throughput_report.jl).
const ROUTE_KINDS = Dict("breakthrough" => "breakthrough", "plain" => "cycle", "newton" => "css")
const RUN_LIST_PATH = joinpath("run_list", "x1_runs.toml")
const SET_STATUSES = ("approved", "conditional", "after_freeze")
const LEVEL_FILE_ENTRIES = (
    "seed", "T_star", "first_dt_factor", "keep_step_pattern", "breakthrough", "cycle", "css", "execution", "points", "sets",
)
const SET_ENTRIES = (
    "name", "status", "purpose", "routes", "points", "tolerances", "confirm_nonlinear_tolerance", "levels",
)
const LEVEL_ENTRIES = ("routes", "points", "ncells", "max_dt", "css_tol")
const POINT_ENTRIES = ("parameter_set", "P_L", "t_ads", "label")
const CSS_LEVEL_ENTRIES = (
    "method", "tol", "handover", "krylov", "coarse_cells", "max_cycles", "warm_start", "confirm_cycles", "fallback_max_cycles",
)

"""
    pending(value::Any) -> Bool

Whether a level-file entry is written "", not decided yet.
"""
pending(value::Any) = value == ""

"""
    decided_or_pending(check::Function, table::AbstractDict, name::AbstractString) -> Any

The entry `name` of `table`: `""` if not decided yet, otherwise the value `check(table, name)`
returns after checking it.
"""
function decided_or_pending(check::Function, table::AbstractDict, name::AbstractString)
    pending(get(table, name, nothing)) && return ""
    return check(table, name)
end

"""
    power_of_ten_text(x::Real) -> String

`x` written for a stem: `1e<k>` for x = 10^k, the only values stems take (`tol1e-8`).
"""
function power_of_ten_text(x::Real)
    k = round(Int, log10(x))
    x == 10.0^k || throw(ArgumentError("a tolerance in a stem must be a power of ten, got $(repr(x))"))
    return "1e$k"
end

"""
    steps_per_second(max_dt::Real) -> Int

1/`max_dt` (`max_dt` in s), which must be an integer: the `dt<k>` part of a stem.
"""
function steps_per_second(max_dt::Real)
    k = round(Int, 1 / max_dt)
    k * max_dt == 1 || throw(ArgumentError("max_dt must be 1/k s for an integer k, got $(repr(max_dt)) s"))
    return k
end

"""
    level_points(levels::AbstractDict) -> Dict{String, NamedTuple}

The checked `[points]` of the level file: per name, `case` (the `[case]` table of its
configs), `departures` (`operating.t_ads` = the point's `t_ads` over the Table 6 row's, s/s,
for a point with `t_ads`, otherwise none) and `label` (the stem suffix, empty if none).
"""
function level_points(levels::AbstractDict)
    points = Dict{String, NamedTuple}()
    for (name, point) in config_table(levels, "points")
        point isa AbstractDict || throw(ArgumentError("[points] $name must be a table, got $(repr(point))"))
        check_known_entries(point, POINT_ENTRIES; table_name = "points.$name")
        parameter_set = get(point, "parameter_set", nothing)
        parameter_set in ("base", "table6") ||
            throw(ArgumentError("[points.$name] parameter_set must be \"base\" or \"table6\", got $(repr(parameter_set))"))
        case = Pair{String, Any}["spec" => "haghpanah2013", "parameter_set" => parameter_set]
        departures = Pair{String, Float64}[]
        if parameter_set == "table6"
            P_L = positive_real(point, "P_L", "Pa"; table_name = "points.$name")
            push!(case, "P_L" => P_L)
            if haskey(point, "t_ads")
                t_ads = positive_real(point, "t_ads", "s"; table_name = "points.$name")
                push!(departures, "operating.t_ads" => t_ads / table6_operating(P_L).t_ads)
            end
        elseif haskey(point, "P_L") || haskey(point, "t_ads")
            throw(ArgumentError("[points.$name] P_L and t_ads need parameter_set = \"table6\""))
        end
        label = get(point, "label", "")
        label isa AbstractString || throw(ArgumentError("[points.$name] label must be a string, got $(repr(label))"))
        points[name] = (; case, departures, label)
    end
    return points
end

"""
    level_settings(levels::AbstractDict) -> NamedTuple

The checked entries of the level file other than its sets and points: `seed`, `T_star`
(1, or "" while not decided), `first_dt_factor` (1), `keep_step_pattern`, `breakthrough`
(`duration`, `chunk_duration` in s), `cycle` (`cycles`, `profile_every`, the latter
possibly ""), `css` (the `[css]` entries of css_cycle.jl except
`confirm_nonlinear_tolerance`; `fallback_max_cycles` possibly "") and `execution`.
"""
function level_settings(levels::AbstractDict)
    check_known_entries(levels, LEVEL_FILE_ENTRIES; table_name = "level file")
    breakthrough = config_table(levels, "breakthrough")
    cycle = config_table(levels, "cycle")
    css = config_table(levels, "css")
    check_known_entries(breakthrough, ("duration", "chunk_duration"); table_name = "breakthrough")
    check_known_entries(cycle, ("cycles", "profile_every"); table_name = "cycle")
    check_known_entries(css, CSS_LEVEL_ENTRIES; table_name = "css")
    for name in ("method", "handover", "krylov", "coarse_cells", "max_cycles", "warm_start", "confirm_cycles")
        haskey(css, name) && !pending(css[name]) || throw(ArgumentError("[css] $name must be given"))
    end
    return (;
        seed = CO2CaptureAdsorptionModels.config_seed(levels),
        T_star = decided_or_pending((t, n) -> positive_real(t, n, "1"; table_name = "level file"), levels, "T_star"),
        first_dt_factor = positive_real(levels, "first_dt_factor", "1"; table_name = "level file"),
        keep_step_pattern = boolean_entry(levels, "keep_step_pattern"; table_name = "level file"),
        breakthrough = (;
            duration = positive_real(breakthrough, "duration", "s"; table_name = "breakthrough"),
            chunk_duration = positive_real(breakthrough, "chunk_duration", "s"; table_name = "breakthrough"),
        ),
        cycle = (;
            cycles = positive_integer(cycle, "cycles"; table_name = "cycle"),
            profile_every = decided_or_pending((t, n) -> positive_integer(t, n; table_name = "cycle"), cycle, "profile_every"),
        ),
        css = (;
            method = css["method"], handover = css["handover"], krylov = css["krylov"], coarse_cells = css["coarse_cells"],
            max_cycles = css["max_cycles"], warm_start = css["warm_start"], confirm_cycles = css["confirm_cycles"],
            tol = positive_real(css, "tol", "1"; table_name = "css"),
            fallback_max_cycles = decided_or_pending(
                (t, n) -> positive_integer(t, n; table_name = "css"), css, "fallback_max_cycles",
            ),
        ),
        execution = execution_settings(levels),
    )
end

"""
    string_list(table::AbstractDict, name::AbstractString, where_::AbstractString) -> Vector{String}

The entry `name` of `table`, a non-empty array of strings; `where_` names the table.
"""
function string_list(table::AbstractDict, name::AbstractString, where_::AbstractString)
    value = get(table, name, nothing)
    (value isa AbstractVector && !isempty(value) && all(v -> v isa AbstractString, value)) ||
        throw(ArgumentError("[$where_] $name must be a non-empty array of strings, got $(repr(value))"))
    return String.(value)
end

"""
    x1_runs(levels::AbstractDict) -> NamedTuple

Every distinct run of the level file's sets, as `(; runs, sets)`. Each set × level ×
route × point (× tolerance, for the set with `tolerances`) gives a run; runs with equal
route, point, `ncells`, `max_dt` (s), nonlinear tolerance, Newton `tol` and confirmation
tolerance are one run, under the stem of the first set that lists it,
`x1_<set>_<route>_n<N>_dt<1/max_dt>` with `_tol<t>` for the set with `tolerances`,
`_csstol<t>` for a level that gives `css_tol`, and the point's label. A tolerance not
decided yet (T*) is `nothing`, and `pending` names every undecided entry a run needs.
Each run is a NamedTuple of `stem`, `route`, `point`, `sets`, `ncells`, `max_dt`,
`first_dt` (s), `nonlinear_tolerance`, `css_tol`, `confirm_nonlinear_tolerance` (1, or
`nothing`), `pending` and `fp_twins`: for a run at T* while T* is not decided, the stems
of the runs of a set with `tolerances` (FP) that it will be once T* is chosen, those with
its route, point, `ncells`, `max_dt` and Newton `tol` that are confirmed at their own
tolerance as it is at T* (plan Sec. 2.3: "the 5 at the chosen T* become members"); else
empty. `sets` holds per set `name`, `status`, `purpose` and its runs' stems.
"""
function x1_runs(levels::AbstractDict)
    settings = level_settings(levels)
    points = level_points(levels)
    sets_list = get(levels, "sets", nothing)
    (sets_list isa AbstractVector && !isempty(sets_list)) ||
        throw(ArgumentError("the level file needs one or more [[sets]], got $(repr(sets_list))"))
    T_star = pending(settings.T_star) ? nothing : settings.T_star
    runs = NamedTuple[]
    index = Dict{Tuple, Int}()
    sets = NamedTuple[]
    for (k, set) in enumerate(sets_list)
        where_ = "sets[$k]"
        set isa AbstractDict || throw(ArgumentError("[$where_] must be a table, got $(repr(set))"))
        check_known_entries(set, SET_ENTRIES; table_name = where_)
        name = get(set, "name", nothing)
        (name isa AbstractString && occursin(r"^[A-Z][A-Z0-9]*$", name)) ||
            throw(ArgumentError("[$where_] name must be upper-case letters and digits, got $(repr(name))"))
        any(s -> s.name == name, sets) && throw(ArgumentError("[$where_] name $(repr(name)) is used by an earlier set"))
        status = get(set, "status", nothing)
        status in SET_STATUSES || throw(ArgumentError("[$where_] status must be one of $(join(SET_STATUSES, ", ")), got $(repr(status))"))
        purpose = get(set, "purpose", nothing)
        purpose isa AbstractString || throw(ArgumentError("[$where_] purpose must be a string, got $(repr(purpose))"))
        tolerances = haskey(set, "tolerances") ?
            [positive_real(Dict("tolerance" => t), "tolerance", "1"; table_name = "$where_ tolerances") for t in set["tolerances"]] :
            [T_star]
        confirm_given = haskey(set, "confirm_nonlinear_tolerance") ?
            positive_real(set, "confirm_nonlinear_tolerance", "1"; table_name = where_) : nothing
        levels_list = get(set, "levels", nothing)
        (levels_list isa AbstractVector && !isempty(levels_list)) ||
            throw(ArgumentError("[$where_] levels must be a non-empty array of tables, got $(repr(levels_list))"))
        stems = String[]
        for (j, level) in enumerate(levels_list)
            where_level = "$where_.levels[$j]"
            check_known_entries(level, LEVEL_ENTRIES; table_name = where_level)
            routes = string_list(haskey(level, "routes") ? level : set, "routes", where_level)
            level_points_ = string_list(haskey(level, "points") ? level : set, "points", where_level)
            all(in(ROUTES), routes) || throw(ArgumentError("[$where_level] routes must be among $(join(ROUTES, ", ")), got $(repr(routes))"))
            all(p -> haskey(points, p), level_points_) ||
                throw(ArgumentError("[$where_level] points must be among $(join(sort!(collect(keys(points))), ", ")), got $(repr(level_points_))"))
            ncells = positive_integer(level, "ncells"; table_name = where_level)
            max_dt = positive_real(level, "max_dt", "s"; table_name = where_level)
            first_dt = settings.first_dt_factor * max_dt
            css_tol_given = haskey(level, "css_tol") ? positive_real(level, "css_tol", "1"; table_name = where_level) : nothing
            for route in routes, point in level_points_, tolerance in tolerances
                newton = route == "newton"
                (!newton && css_tol_given !== nothing) &&
                    throw(ArgumentError("[$where_level] css_tol applies to the newton route only, got routes $(repr(routes))"))
                css_tol = newton ? something(css_tol_given, settings.css.tol) : nothing
                confirm = newton ? something(confirm_given, Some(tolerance)) : nothing
                key = (route, point, ncells, max_dt, something(tolerance, :T_star), css_tol, something(confirm, :T_star))
                if haskey(index, key)
                    i = index[key]
                    name in runs[i].sets || push!(runs[i].sets, name)
                    push!(stems, runs[i].stem)
                    continue
                end
                stem = "x1_$(lowercase(name))_$(ROUTE_STEMS[route])_n$(ncells)_dt$(steps_per_second(max_dt))"
                haskey(set, "tolerances") && (stem *= "_tol$(power_of_ten_text(tolerance))")
                css_tol_given === nothing || (stem *= "_csstol$(power_of_ten_text(css_tol_given))")
                isempty(points[point].label) || (stem *= "_$(points[point].label)")
                any(run -> run.stem == stem, runs) && throw(ArgumentError("[$where_level] gives the stem $stem of another run"))
                missing_entries = String[]
                tolerance === nothing && push!(missing_entries, "T_star")
                (route == "plain" && pending(settings.cycle.profile_every)) && push!(missing_entries, "cycle.profile_every")
                (newton && pending(settings.css.fallback_max_cycles)) && push!(missing_entries, "css.fallback_max_cycles")
                push!(
                    runs, (;
                        stem, route, point, sets = String[name], ncells, max_dt, first_dt, nonlinear_tolerance = tolerance,
                        css_tol, confirm_nonlinear_tolerance = confirm, pending = missing_entries,
                    ),
                )
                index[key] = length(runs)
                push!(stems, stem)
            end
        end
        push!(sets, (; name, status, purpose, stems = unique(stems)))
    end
    runs = [(; run..., fp_twins = fp_twins(run, runs)) for run in runs]
    return (; runs, sets, settings, points)
end

"""
    fp_twins(run::NamedTuple, runs::AbstractVector{<:NamedTuple}) -> Vector{String}

The stems of the `runs` at a given tolerance that `run`, at T* not yet decided, will be
once T* is chosen: equal route, point, `ncells`, `max_dt` and Newton `tol`, and on the
Newton route confirmed at their own tolerance, as `run` is at T*. Empty for a run whose
tolerance is decided.
"""
function fp_twins(run::NamedTuple, runs::AbstractVector{<:NamedTuple})
    run.nonlinear_tolerance === nothing || return String[]
    identity_of(r::NamedTuple) = (r.route, r.point, r.ncells, r.max_dt, r.css_tol)
    return [
        other.stem for other in runs if other.nonlinear_tolerance !== nothing && identity_of(other) == identity_of(run) &&
            (run.route != "newton" || (run.confirm_nonlinear_tolerance === nothing && other.confirm_nonlinear_tolerance == other.nonlinear_tolerance))
    ]
end

"""
    toml_value(x::Any) -> String

`x` written as a TOML value: strings quoted, numbers in full precision (`repr`).
"""
toml_value(x::AbstractString) = repr(String(x))
toml_value(x::Bool) = string(x)
toml_value(x::Integer) = string(x)
toml_value(x::AbstractFloat) = repr(Float64(x))

"""
    config_text(run::NamedTuple, generated::NamedTuple) -> String

The text of the run config of `run`, an element of `x1_runs(levels).runs`, with the
level file's settings and points in `generated` (`x1_runs`'s result).
"""
function config_text(run::NamedTuple, generated::NamedTuple)
    (; settings, points) = generated
    point = points[run.point]
    io = IOBuffer()
    println(io, "# Generated by tools/x1_configs.jl from tools/x1_levels.toml; do not edit. Regenerate into an")
    println(io, "# empty directory (remove $X1_CONFIG_DIRECTORY first):")
    println(io, "#     julia --project tools/x1_configs.jl tools/x1_levels.toml $X1_CONFIG_DIRECTORY")
    println(io, "# X1 (docs/plans/haghpanah2013-reproduction-x1-error-budget.md, Sec. 2.3), sets: $(join(run.sets, ", ")).")
    println(io, "# Script: $(ROUTE_SCRIPTS[run.route]); run through experiments/launch.jl from the batch of its first set")
    println(io, "# that experiments/throughput_report.jl writes (M4).")
    println(io, "seed = $(settings.seed)")
    println(io)
    println(io, "[case]")
    for (key, value) in point.case
        println(io, key, " = ", toml_value(value), key == "P_L" ? "   # Pa" : "")
    end
    println(io)
    println(io, "[numerics]")
    println(io, "ncells = $(run.ncells)")
    if run.route == "breakthrough"
        println(io, "duration = $(toml_value(settings.breakthrough.duration))   # s")
        println(io, "chunk_duration = $(toml_value(settings.breakthrough.chunk_duration))   # s (default 2)")
    elseif run.route == "plain"
        println(io, "cycles = $(settings.cycle.cycles)")
    end
    println(io, "max_dt = $(toml_value(run.max_dt))   # s")
    println(io, "first_dt = $(toml_value(run.first_dt))   # s, $(toml_value(settings.first_dt_factor)) × max_dt (question 2)")
    println(io, "keep_step_pattern = $(toml_value(settings.keep_step_pattern))")
    tolerance_note = "FP" in run.sets && length(run.sets) == 1 ? "an FP level (question 5 (c))" : "T* (question 5)"
    println(io, "nonlinear_tolerance = $(toml_value(run.nonlinear_tolerance))   # 1, $tolerance_note")
    if run.route == "plain"
        println(io)
        println(io, "[outputs]")
        println(io, "profile_every = $(settings.cycle.profile_every)   # and the last and D001 cycles (M3)")
    elseif run.route == "newton"
        css = settings.css
        println(io)
        println(io, "# Newton's method (X1 plan, default 5; D010).")
        println(io, "[css]")
        println(io, "method = $(toml_value(css.method))")
        println(io, "tol = $(toml_value(run.css_tol))   # cycle change (Mocca.cycle_change), 1")
        for name in (:handover, :krylov, :coarse_cells, :max_cycles, :warm_start, :confirm_cycles)
            println(io, name, " = ", toml_value(getfield(css, name)))
        end
        println(io, "confirm_nonlinear_tolerance = $(toml_value(run.confirm_nonlinear_tolerance))   # 1 (default 6, M15)")
        println(io, "fallback_max_cycles = $(css.fallback_max_cycles)   # question 14 (b), M2")
    end
    println(io)
    println(io, "[execution]")
    println(io, "julia_threads = $(settings.execution.julia_threads)")
    println(io, "blas_threads = $(settings.execution.blas_threads)")
    println(io)
    if isempty(point.departures)
        println(io, "# The stated inputs: no departures.")
        println(io, "[departures]")
    else
        println(io, "# Not a validation run: the MPC point's t_ads over the Table 6 row's (question 7 (c)).")
        println(io, "[departures]")
        for (key, value) in point.departures
            println(io, key, " = ", toml_value(value))
        end
    end
    return String(take!(io))
end

"""
    run_list_text(generated::NamedTuple) -> String

The text of the run list of every run in `generated` (`x1_runs`'s result), written or
not, for experiments/throughput_report.jl's `[report] x1_runs_file`, except a run at T*
that will be one of its `fp_twins`, which is named in a comment instead, so that no run
is costed twice: per run its stem and
sets, its kind (`"breakthrough"`, `"cycle"` or `"css"`), its point's `parameter_set`,
`P_L` (Pa) and `departures`, its level (`ncells`, `max_dt` and `first_dt` in s,
`keep_step_pattern`), its length (`duration` and `chunk_duration` in s, or `cycles`), the
Newton route's `confirm_cycles`, the nonlinear and confirmation tolerances where they
are decided, and, for a run whose config is written (every entry decided), its `script`
and `config` (paths in the repository), from which the throughput report writes the X1
batches (M4).
"""
function run_list_text(generated::NamedTuple)
    (; settings, points) = generated
    io = IOBuffer()
    println(io, "# Generated by tools/x1_configs.jl from tools/x1_levels.toml; do not edit.")
    println(io, "# The X1 run list of experiments/throughput_report.jl ([report] x1_runs_file, X1 plan W9):")
    println(io, "# every distinct run of every set of the level file, whether its config is written or not.")
    twinned = filter(run -> !isempty(run.fp_twins), generated.runs)
    if isempty(twinned)
        println(io, "# A tolerance not decided yet (T*) is left out.")
    else
        println(io, "# A tolerance not decided yet (T*) is left out. While T_star is \"\", a run at T* that will be")
        println(io, "# one of the FP runs once T* is chosen is not listed, so that it is costed once, as that FP run:")
    end
    for run in twinned
        println(io, "#   $(run.stem) (sets $(join(run.sets, ", "))): one of $(join(run.fp_twins, ", "))")
    end
    for run in generated.runs
        isempty(run.fp_twins) || continue
        point = points[run.point]
        println(io)
        println(io, "[[x1_runs]]")
        println(io, "stem = ", toml_value(run.stem))
        println(io, "sets = [", join(toml_value.(run.sets), ", "), "]")
        println(io, "kind = ", toml_value(ROUTE_KINDS[run.route]))
        for (key, value) in point.case
            key == "spec" && continue
            println(io, key, " = ", toml_value(value), key == "P_L" ? "   # Pa" : "")
        end
        for (key, value) in point.departures
            println(io, "departures.", key, " = ", toml_value(value))
        end
        println(io, "ncells = $(run.ncells)")
        if run.route == "breakthrough"
            println(io, "duration = $(toml_value(settings.breakthrough.duration))   # s")
            println(io, "chunk_duration = $(toml_value(settings.breakthrough.chunk_duration))   # s")
        elseif run.route == "plain"
            println(io, "cycles = $(settings.cycle.cycles)")
        end
        println(io, "max_dt = $(toml_value(run.max_dt))   # s")
        println(io, "first_dt = $(toml_value(run.first_dt))   # s")
        println(io, "keep_step_pattern = $(toml_value(settings.keep_step_pattern))")
        run.nonlinear_tolerance === nothing || println(io, "nonlinear_tolerance = $(toml_value(run.nonlinear_tolerance))   # 1")
        if run.route == "newton"
            println(io, "confirm_cycles = $(settings.css.confirm_cycles)")
            run.confirm_nonlinear_tolerance === nothing ||
                println(io, "confirm_nonlinear_tolerance = $(toml_value(run.confirm_nonlinear_tolerance))   # 1")
        end
        if isempty(run.pending)
            println(io, "script = ", toml_value(ROUTE_SCRIPTS[run.route]))
            println(io, "config = ", toml_value("$X1_CONFIG_DIRECTORY/$(run.stem).toml"))
        end
    end
    return String(take!(io))
end

"""
    main(levels_path::AbstractString, output::AbstractString) -> Vector{String}

Write the X1 configs of the level file at `levels_path` into the directory `output`, which
must be empty or absent, and return the paths written: `<stem>.toml` for every run whose
entries are all decided (`x1_runs`) and `run_list/x1_runs.toml`, every run written or not
(`run_list_text`). No batch config is written: experiments/throughput_report.jl writes
one per set into its run directory (M4).
"""
function main(levels_path::AbstractString, output::AbstractString)
    generated = x1_runs(TOML.parsefile(levels_path))
    (isdir(output) && !isempty(readdir(output))) &&
        throw(ArgumentError("the output directory $(repr(output)) is not empty; remove it first, so that no stale config is kept"))
    written = String[]
    for run in generated.runs
        isempty(run.pending) || continue
        mkpath(output)
        path = joinpath(output, "$(run.stem).toml")
        write(path, config_text(run, generated))
        push!(written, path)
    end
    path = joinpath(output, RUN_LIST_PATH)
    mkpath(dirname(path))
    write(path, run_list_text(generated))
    push!(written, path)
    return written
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: julia --project tools/x1_configs.jl <levels.toml> <output directory>")
    foreach(println, main(ARGS...))
end
