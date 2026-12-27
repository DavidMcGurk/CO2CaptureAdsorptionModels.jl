# The saved recording points of a training run (experiments/mpc_training.jl), read back as
# a controller model's inputs (MPC plan Sec. 2.11, W19; PSE GP plan test list 6): the
# saved plant state, the position and head ledger of the cycle so far and the feed held at
# tau. Read by experiments/mpc_predictions.jl. Included after `TRAINING`, the module of
# experiments/mpc_training.jl, is defined (its `LEDGER_COLUMNS` and `csv_rows`).

"""
    point_ledger(row::AbstractDict) -> Ledger{Float64}

The ledger of the cycle up to a recorded point, from the `LEDGER_COLUMNS` of its
points.csv row (mol, J, s), which the training script writes with `string`, so that the
values are read back bit for bit.
"""
function point_ledger(row::AbstractDict)
    values = [parse(Float64, row[name]) for name in TRAINING.LEDGER_COLUMNS]
    steps = length(CYCLE_STEPS)
    moles = 2 * length(PLANT_DEVICES) * steps
    # LEDGER_COLUMNS nest component inside device inside step: column-major order of n.
    n = reshape(values[1:moles], 2, length(PLANT_DEVICES), steps)
    return Ledger(n, values[(moles + 1):(moles + steps)], values[(moles + steps + 1):end])
end

"""
    keyed_rows(rows::AbstractVector{<:AbstractDict}, file::AbstractString, run_id::AbstractString) -> Dict{Tuple{String, String}, Dict{String, String}}

The rows of `file` of a source run by (cycle, point) as text; `ArgumentError` naming the
run and the file if a key is listed twice.
"""
function keyed_rows(rows::AbstractVector{<:AbstractDict}, file::AbstractString, run_id::AbstractString)
    keyed = Dict{Tuple{String, String}, Dict{String, String}}()
    for row in rows
        key = (row["cycle"], row["point"])
        haskey(keyed, key) && throw(ArgumentError("source run $run_id: $file lists cycle $(key[1]), point $(key[2]) twice"))
        keyed[key] = row
    end
    return keyed
end

"""
    saved_run_tables(directory::AbstractString, run_id::AbstractString) -> NamedTuple

The tables of the training run `run_id` in `directory`, as text: `points` (the rows of
points.csv in file order), `states` (states_index.csv by (cycle, point), `keyed_rows`)
and `cycles` (cycles.csv by cycle).
"""
function saved_run_tables(directory::AbstractString, run_id::AbstractString)
    file = (name::AbstractString) -> joinpath(directory, name)
    points = TRAINING.csv_rows(file("points.csv"))
    states = keyed_rows(TRAINING.csv_rows(file("states_index.csv")), "states_index.csv", run_id)
    cycles = Dict(row["cycle"] => row for row in TRAINING.csv_rows(file("cycles.csv")))
    return (; points, states, cycles)
end

"""
    saved_point(model::CycleModel, directory::AbstractString, run_id::AbstractString, tables::NamedTuple, point::AbstractDict, ncells::Integer) -> NamedTuple

The controller model's inputs at the recorded point `point` (a points.csv row of
`tables`, from `saved_run_tables`) of the training run `run_id` in `directory`, whose
plant has `ncells` cells: `state`, the saved state (`states_index.csv`, `read_state`)
restricted onto the grid of `model` (`restrict_state`); `position`, the cycle, step and
elapsed time (s) of the row; `ledger`, its head ledger (`point_ledger`); and `feed`, the
feed held at tau, the row's `y_feed` (1) and `v_feed_m_s` (m s^-1) of the segment that
ended there, as a constant `FeedInput`. `ArgumentError` naming the run and the point if
the point has no saved state or its cycle is not in cycles.csv. MPC plan Sec. 2.11.
"""
function saved_point(
        model::CycleModel, directory::AbstractString, run_id::AbstractString, tables::NamedTuple, point::AbstractDict,
        ncells::Integer,
    )
    key = (point["cycle"], point["point"])
    haskey(tables.states, key) || throw(ArgumentError("source run $run_id: no saved state for cycle $(key[1]), point $(key[2])"))
    haskey(tables.cycles, key[1]) || throw(ArgumentError("source run $run_id: cycle $(key[1]) of points.csv is not in cycles.csv"))
    saved = tables.states[key]
    state = restrict_state(model, read_state(joinpath(directory, saved["file"]), parse(Int, saved["record"]), ncells))
    position = CyclePosition(parse(Int, point["cycle"]), Symbol(point["step"]), parse(Float64, point["elapsed_s"]))
    feed = FeedInput(parse(Float64, point["y_feed"]), parse(Float64, point["v_feed_m_s"]))
    return (; state, position, ledger = point_ledger(point), feed)
end
