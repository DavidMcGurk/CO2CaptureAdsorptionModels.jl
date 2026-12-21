# Fixture writers for the tests of the Gaussian-process data layer (test/gp_data.jl, test
# list 1 of docs/plans/pse-gaussian-processes.md, Sec. 11.1): small synthetic run
# directories of experiments/mpc_training.jl, a run list and an array-check batch file,
# written under a directory the caller makes with mktempdir(), and synthetic samples. Only the columns the data
# layer reads are written, under the names of experiments/mpc_training.jl (lines 70-164).
# Holds no test sets.
using CO2CaptureAdsorptionModels
using TOML

# The point labels of a cycle in recording order, and the ones before the stop of
# adsorption, which alone can be admissible (training-data plan, Sec. 2.11).
const GP_LABELS_BEFORE_STOP = ("cycle_start", "ads_start", "decision", "decision", "recording")
const GP_LABELS_AFTER_STOP = ("ads_end", "bd_end", "cycle_end")
const GP_POINT_COLUMNS = (
    "cycle", "point", "label", "tau_s", "admissible", "warmup", "N_bed_CO2_gas_mol", "N_bed_CO2_adsorbed_mol",
    "T_mean_K", "T_w_mean_K", "y_feed", "v_feed_m_s",
)
const GP_CYCLE_COLUMNS = ("cycle", "warmup", "class", "t_ads_committed_s", "P_I_committed_Pa", "Pu", "Re", "beta")
const GP_DECISION_COLUMNS = ("cycle", "warmup", "t_ads_s", "P_I_Pa", "delta_t_ads_s", "delta_P_I_Pa")

"""
    gp_point_row(cycle::Integer, point::Integer, label::AbstractString, warmup::Bool, admissible::Bool, y_feed::Real) -> Dict{String, Any}

One row of a fixture `points.csv`. Every number is a distinct function of (cycle, point),
so a test can tell which row a value came from.
"""
function gp_point_row(
        cycle::Integer, point::Integer, label::AbstractString, warmup::Bool, admissible::Bool, y_feed::Real,
    )
    return Dict{String, Any}(
        "cycle" => cycle, "point" => point, "label" => label, "tau_s" => 10.0 * point - 20.0,
        "admissible" => admissible, "warmup" => warmup, "N_bed_CO2_gas_mol" => 1.0 + cycle + point / 100,
        "N_bed_CO2_adsorbed_mol" => 50.0 + cycle + point / 100, "T_mean_K" => 300.0 + cycle + point / 100,
        "T_w_mean_K" => 298.0 + cycle + point / 100, "y_feed" => y_feed, "v_feed_m_s" => 0.1 + point / 1000,
    )
end

"""
    gp_cycle_row(cycle::Integer, warmup::Bool) -> Dict{String, Any}

One row of a fixture `cycles.csv`: cycle k has Pu = 0.8 + 0.01k, Re = 0.7 + 0.01k,
beta = 0.001k, t_ads = 60 + k s and P_I = 50 000 + 100k Pa (test GD4).
"""
function gp_cycle_row(cycle::Integer, warmup::Bool)
    return Dict{String, Any}(
        "cycle" => cycle, "warmup" => warmup, "class" => "medium", "t_ads_committed_s" => 60.0 + cycle,
        "P_I_committed_Pa" => 50_000.0 + 100 * cycle, "Pu" => 0.8 + 0.01 * cycle, "Re" => 0.7 + 0.01 * cycle,
        "beta" => 0.001 * cycle,
    )
end

"""
    gp_csv(columns::Tuple{Vararg{AbstractString}}, rows::AbstractVector{<:AbstractDict}) -> String

CSV text with a header and one line per row, values written with `string`, every line
ending in a newline.
"""
function gp_csv(columns::Tuple{Vararg{AbstractString}}, rows::AbstractVector{<:AbstractDict})
    lines = [join(columns, ",")]
    for row in rows
        push!(lines, join((string(row[c]) for c in columns), ","))
    end
    return join(lines, "\n") * "\n"
end

"""
    gp_standard_points(cycles::Integer, warmup_cycles::Integer; y_feed::Function, inadmissible::AbstractVector) -> Vector{Dict{String, Any}}

The `points.csv` rows of `cycles` cycles, the first `warmup_cycles` of them warm-up: per
cycle the five labels before the stop (two decision points), all admissible, then the
three after it, none admissible. `y_feed(cycle, point)` gives the feed fraction of a row;
`inadmissible` lists (cycle, point) pairs before the stop made non-admissible.
"""
function gp_standard_points(
        cycles::Integer, warmup_cycles::Integer; y_feed::Function = (c, p) -> 0.14,
        inadmissible::AbstractVector = Tuple{Int, Int}[],
    )
    rows = Dict{String, Any}[]
    for cycle in 1:cycles
        point = 0
        for label in GP_LABELS_BEFORE_STOP
            point += 1
            admissible = (cycle, point) ∉ inadmissible
            push!(rows, gp_point_row(cycle, point, label, cycle <= warmup_cycles, admissible, y_feed(cycle, point)))
        end
        for label in GP_LABELS_AFTER_STOP
            point += 1
            push!(rows, gp_point_row(cycle, point, label, cycle <= warmup_cycles, false, y_feed(cycle, point)))
        end
    end
    return rows
end

"""
    write_gp_run(parent::AbstractString, name::AbstractString, run_label::AbstractString, points::AbstractVector{<:AbstractDict}; cycles, finished, truncate) -> String

Write a fixture run directory `parent/name` with `provenance.toml` (`run_label`, and
`end_time` when `finished`), `points.csv` from `points` and `cycles.csv` with one row per
cycle in `cycles` (default: every cycle of `points`, warm-up as in `points`). With
`truncate`, the last line of `points.csv` loses its newline. Returns the directory.
"""
function write_gp_run(
        parent::AbstractString, name::AbstractString, run_label::AbstractString,
        points::AbstractVector{<:AbstractDict}; cycles::Union{AbstractVector{<:Integer}, Nothing} = nothing,
        finished::Bool = true, truncate::Bool = false,
    )
    directory = mkpath(joinpath(parent, name))
    provenance = Dict{String, Any}("run_label" => run_label, "start_time" => "2026-12-16T19:59:00.000Z")
    finished && (provenance["end_time"] = "2026-12-16T21:00:00.000Z")
    open(io -> TOML.print(io, provenance), joinpath(directory, "provenance.toml"), "w")
    text = gp_csv(GP_POINT_COLUMNS, points)
    truncate && (text = chop(text) * ",extra")
    write(joinpath(directory, "points.csv"), text)
    warm = Dict(Int(r["cycle"]) => Bool(r["warmup"]) for r in points)
    listed = cycles === nothing ? sort!(collect(keys(warm))) : collect(cycles)
    write(joinpath(directory, "cycles.csv"), gp_csv(GP_CYCLE_COLUMNS, [gp_cycle_row(c, get(warm, c, false)) for c in listed]))
    decisions = [
        Dict{String, Any}(
            "cycle" => c, "warmup" => get(warm, c, false), "t_ads_s" => 60.0 + c, "P_I_Pa" => 50_000.0 + 100 * c,
            "delta_t_ads_s" => (-1)^c * c / 10, "delta_P_I_Pa" => (-1)^c * 10.0 * c,
        ) for c in listed
    ]
    write(joinpath(directory, "decisions.csv"), gp_csv(GP_DECISION_COLUMNS, decisions))
    return directory
end

"""
    gp_run_entry(stem::AbstractString, class::AbstractString, plant::AbstractString, policy::AbstractString) -> Dict{String, Any}

One `[[runs]]` table of a fixture run list, with the keys the data layer reads.
"""
function gp_run_entry(stem::AbstractString, class::AbstractString, plant::AbstractString, policy::AbstractString)
    return Dict{String, Any}(
        "stem" => stem, "class" => class, "plant" => plant, "policy" => policy, "name" => "$(plant)_$(class)",
    )
end

"""
    write_gp_run_list(path::AbstractString, entries::AbstractVector{<:AbstractDict}) -> String

Write a fixture `run_list.toml` with `entries` as its `[[runs]]`. Returns `path`.
"""
function write_gp_run_list(path::AbstractString, entries::AbstractVector{<:AbstractDict})
    open(io -> TOML.print(io, Dict("set" => "fixture", "runs" => entries)), path, "w")
    return path
end

"""
    launch_like_entries() -> Vector{Dict{String, Any}}

A run list with the launch's structure (training-data plan, Sec. 2.12; design file
lines 251-252): the nominal plant with 40 training and 10 test runs, mild1-4 and severe1-4
with 8 training and 3 test runs each, policies alternating feedback and space_filling
within each plant and class. Stems `mpc_train_fixture_<class>_r<k>`.
"""
function launch_like_entries()
    plants = vcat([("nominal", 40, 10)], [("mild$i", 8, 3) for i in 1:4], [("severe$i", 8, 3) for i in 1:4])
    entries = Dict{String, Any}[]
    counter = Dict("training" => 0, "test" => 0)
    for (plant, n_training, n_test) in plants, (class, n) in (("training", n_training), ("test", n_test))
        for j in 1:n
            counter[class] += 1
            policy = isodd(j) ? "feedback" : "space_filling"
            push!(entries, gp_run_entry("mpc_train_fixture_$(class)_r$(counter[class])", class, plant, policy))
        end
    end
    return entries
end

"""
    write_gp_batch(path::AbstractString, members::AbstractVector{<:Tuple{AbstractString, AbstractString}}) -> String

Write a fixture array-check `batch.toml` whose `[[members]]` carry the (label, run
directory) pairs of `members`, the directories as cluster paths whose basenames name the
local run directories. Returns `path`.
"""
function write_gp_batch(path::AbstractString, members::AbstractVector{<:Tuple{AbstractString, AbstractString}})
    tables = [Dict("label" => label, "run_directory" => "/cluster/results/$name") for (label, name) in members]
    open(io -> TOML.print(io, Dict("batch" => "fixture", "problems" => String[], "members" => tables)), path, "w")
    return path
end

"""
    gp_sample(run_id::AbstractString, cycle::Integer, point::Integer; label::AbstractString, y_feed::Real) -> GPSample{Float64}

A synthetic sample whose numbers are distinct functions of (cycle, point), for tests that
need many samples without run directories.
"""
function gp_sample(
        run_id::AbstractString, cycle::Integer, point::Integer; label::AbstractString = "decision", y_feed::Real = 0.14,
    )
    return GPSample(
        String(run_id), Int(cycle), Int(point), String(label), 10.0 * point - 20.0, Float64(y_feed), 0.1 + point / 1000,
        1.0 + cycle, 50.0 + cycle, 300.0 + cycle, 298.0 + cycle, 60.0 + cycle, 50_000.0 + 100 * cycle,
        0.8 + 0.01 * cycle, 0.7 + 0.01 * cycle, 0.001 * cycle, 0.8 + 0.01 * (cycle - 1), 60.0 + cycle - 1,
        50_000.0 + 100 * (cycle - 1),
    )
end
