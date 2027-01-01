# Reader of the energy series that `newton_route` writes under its optional output role
# `energy_series` (experiments/common/newton_route.jl, `ENERGY_SERIES_HEADER`; official-runs
# tests RF4 (a)-(c), (f), decisions 1a, 8): the face values of each step energy of the
# steady cycle only. Self-contained, so that a report can include it alone.

"""
    ENERGY_SERIES_COLUMNS -> Vector{String}

The columns of an energy series file, in order: `cycle`, `step`, `Q_m3_s` (m³ s⁻¹),
`P_Pa`, `P_inlet_port_Pa`, `P_outlet_port_Pa` (Pa), `dt_s` (s) and `P_1_Pa` (Pa, on
`ads` rows only, empty elsewhere).
"""
const ENERGY_SERIES_COLUMNS = ["cycle", "step", "Q_m3_s", "P_Pa", "P_inlet_port_Pa", "P_outlet_port_Pa", "dt_s", "P_1_Pa"]

"""
    steady_series_cycle(path::AbstractString, frozen::Bool) -> Int

The cycle of the steady row of the Newton route's performance file at `path`, the row
`steady_row` of experiments/iso_purity_cell.jl takes: cycle 0, Newton's steady cycle,
unless the steps were `frozen`, then the cycle of the last row, the last fallback cycle
(question 14 (b)).
"""
function steady_series_cycle(path::AbstractString, frozen::Bool)
    frozen || return 0
    lines = readlines(path)
    length(lines) >= 2 || throw(ArgumentError("the performance file $(repr(path)) holds no rows"))
    return parse(Int, first(split(last(lines), ',')))
end

"""
    steady_energy_series(directory::AbstractString, prefix::AbstractString, frozen::Bool) -> NamedTuple

The energy series of the steady cycle of the run directory `directory`, whose name is
the run ID, from its files `<prefix>energy_series.csv` and `<prefix>performance.csv`:
the series of the cycle `steady_series_cycle` gives (cycle 0 unless `frozen`, else the
last fallback cycle). Returns `cycle` and, one entry per row of that cycle in file order,
`step` (strings), `Q_m3_s` (m³ s⁻¹), `P_Pa`, `P_inlet_port_Pa`, `P_outlet_port_Pa` (Pa),
`dt_s` (s), and `P_1_Pa` (Pa, `missing` where empty). A file whose header is not
`ENERGY_SERIES_COLUMNS`, or a series without the steady cycle, is refused, naming the run
ID and the cycle.
"""
function steady_energy_series(directory::AbstractString, prefix::AbstractString, frozen::Bool)
    run_id = basename(normpath(directory))
    cycle = steady_series_cycle(joinpath(directory, "$(prefix)performance.csv"), frozen)
    path = joinpath(directory, "$(prefix)energy_series.csv")
    lines = readlines(path)
    (!isempty(lines) && split(first(lines), ',') == ENERGY_SERIES_COLUMNS) || throw(
        ArgumentError("the energy series $(repr(basename(path))) of run $run_id does not have the columns $ENERGY_SERIES_COLUMNS"),
    )
    rows = [split(line, ',') for line in lines[2:end]]
    selected = [row for row in rows if parse(Int, row[1]) == cycle]
    isempty(selected) && throw(
        ArgumentError(
            "the energy series $(repr(basename(path))) of run $run_id has no rows of cycle $cycle, " *
                "the steady cycle (frozen = $frozen)",
        ),
    )
    column = (j::Integer) -> [parse(Float64, row[j]) for row in selected]
    return (;
        cycle, step = [String(row[2]) for row in selected], Q_m3_s = column(3), P_Pa = column(4),
        P_inlet_port_Pa = column(5), P_outlet_port_Pa = column(6), dt_s = column(7),
        P_1_Pa = Union{Missing, Float64}[isempty(row[8]) ? missing : parse(Float64, row[8]) for row in selected],
    )
end
