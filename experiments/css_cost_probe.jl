# Cost probe of Mocca's Newton route to the cyclic steady state of the haghpanah2013
# cycle (A2b W11), the screening route of X1 and X3 (decision 2). Runs
# `Mocca.cyclic_steady_state` at Mocca's defaults on the grid and time steps of the
# config and writes only what the solve cost: no state and no metric. Not a result.
#
#     julia --project experiments/css_cost_probe.jl experiments/configs/css_cost_probe.toml
# Base.include: the smoke tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))

"""
    COST_HEADER -> Vector{String}

Columns of `cost.csv`, one row: wall and compilation time of the solve (s), from
`@timed`; `Sys.maxrss()` after it (bytes); the cycles simulated outside Newton's method
and Newton's iterations, in all; whether it converged; and the same counts and the time
(s) per grid Mocca solved on (`css_grid_counts`), as space-separated lists in the order
the grids were first solved, the grid's `ncells` first. At more than 40 cells Mocca
solves coarser grids first (Mocca 27b7e6d, src/interface/process.jl:302, 354-380), so
the counts and time on the config's grid, the last one, are those of the solve at the
target grid.
"""
const COST_HEADER = [
    "wall_s", "compile_s", "maxrss_bytes", "plain_cycles", "newton_iterations", "converged",
    "grid_ncells", "grid_plain_cycles", "grid_newton_iterations", "grid_s",
]

# Phases of Mocca's cyclic steady state printout that simulate cycles outside Newton's
# method: plain cycles before it hands over, and Anderson acceleration (or plain
# substitution) as its fallback (Mocca 27b7e6d, src/interface/process.jl:484-491,
# src/operation/css.jl:168).
const CYCLE_PHASES = ("Cycles", "Anderson", "Substitution")

# Lines of Mocca's printout that start the work on a grid (Mocca 27b7e6d,
# src/interface/process.jl:459, 475, 483; `_cells_text` at :563-568).
const GRID_LINES = (
    r"^  (\d+) cells(?: per bed)?: ",
    r"^  Newton's method did not converge from the coarser grid; (\d+) cells(?: per bed)? from the initial state",
)

"""
    StampedLines() -> StampedLines

An `IO` that keeps each line written to it, without its newline, in `lines`, and the
`time()` (s) at which the newline was written in `stamps`, so that a printout can be
split in time by its lines.
"""
mutable struct StampedLines <: IO
    buffer::IOBuffer
    lines::Vector{String}
    stamps::Vector{Float64}
end

StampedLines() = StampedLines(IOBuffer(), String[], Float64[])

"""
    Base.write(io::StampedLines, byte::UInt8) -> Int

Write one byte to `io`; a newline ends the line and stamps it.
"""
function Base.write(io::StampedLines, byte::UInt8)
    if byte == UInt8('\n')
        push!(io.stamps, time())
        push!(io.lines, String(take!(io.buffer)))
    else
        write(io.buffer, byte)
    end
    return 1
end

"""
    css_grid_counts(lines::AbstractVector{<:AbstractString}, stamps::AbstractVector{<:Real}, ncells::Integer, start::Real, stop::Real, iterations::Integer) -> Vector{NamedTuple{(:ncells, :plain_cycles, :newton_iterations, :seconds), Tuple{Int, Int, Int, Float64}}}

The cycles simulated outside Newton's method (`plain_cycles`), Newton's iterations
(`newton_iterations`) and the time (`seconds`, s) of one `Mocca.cyclic_steady_state`
solve on a grid of `ncells` cells, per grid it solved on, in the order the grids were
first solved, from its printout (a `Mocca.CycleProgress` that is not live): the `lines`
and the `time()` (s) each was written, `stamps`, with the solve from `start` to `stop`
(s). The line that ends each phase gives the phase's name and its count of cycles or
iterations (Mocca 27b7e6d, src/operation/progress.jl, `finish_phase!`); a line of
`GRID_LINES` starts the work on the grid it names, and the work before the first such
line is on the first grid named, or on `ncells` if none is. A grid's time runs from the
line that starts its work (or `start`) to the next such line (or `stop`).

Mocca's result counts every grid's cycles and iterations together, as `iterations`
(src/interface/process.jl:424-498), and ends on the grid of `ncells`; if the counts read
do not add up to `iterations`, or the last grid is another, the printout was not read as
expected and an error is thrown.
"""
function css_grid_counts(
        lines::AbstractVector{<:AbstractString}, stamps::AbstractVector{<:Real}, ncells::Integer, start::Real,
        stop::Real, iterations::Integer,
    )
    length(lines) == length(stamps) ||
        throw(ArgumentError("need one time per printout line, got $(length(lines)) lines and $(length(stamps)) times"))
    # The grid of each segment of the printout, and the line that starts it.
    grids, firsts = Int[], Int[1]
    for (k, line) in enumerate(lines), pattern in GRID_LINES
        found = match(pattern, line)
        found === nothing && continue
        push!(grids, parse(Int, found.captures[1]))
        push!(firsts, k)
    end
    # The work before the first grid line is on that grid.
    grids = isempty(grids) ? [Int(ncells)] : [first(grids); grids]
    bounds = [start; stamps[firsts[2:end]]; stop]

    order = unique(grids)
    plain_cycles, newton_iterations, seconds = Dict(g => 0 for g in order), Dict(g => 0 for g in order), Dict(g => 0.0 for g in order)
    for (j, grid) in enumerate(grids)
        seconds[grid] += bounds[j + 1] - bounds[j]
        segment = firsts[j]:(j == length(grids) ? length(lines) : firsts[j + 1] - 1)
        for line in lines[segment]
            found = match(r"^  (\S+)\s+(\d+) (cycles?|iterations?)  ", line)
            found === nothing && continue
            phase, n = found.captures[1], parse(Int, found.captures[2])
            if phase == "Newton"
                newton_iterations[grid] += n
            elseif phase in CYCLE_PHASES
                plain_cycles[grid] += n
            else
                throw(ArgumentError("unknown phase $(repr(phase)) in the printout of the cyclic steady state: $(repr(line))"))
            end
        end
    end

    total = sum(plain_cycles[grid] + newton_iterations[grid] for grid in order)
    total == iterations || throw(
        ArgumentError(
            "the printout of the cyclic steady state gives $total cycles and Newton iterations on the grids " *
                "$(join(order, ", ")), but the result counts $iterations together",
        ),
    )
    last(grids) == ncells || throw(
        ArgumentError("the printout of the cyclic steady state ends on a grid of $(last(grids)) cells, not on the $ncells cells solved for"),
    )
    return [
        (; ncells = grid, plain_cycles = plain_cycles[grid], newton_iterations = newton_iterations[grid], seconds = seconds[grid])
            for grid in order
    ]
end

"""
    probe_settings(config::AbstractDict) -> NamedTuple

The checked `[discretisation]` of a cost-probe config: `ncells` and the time-stepping
settings `max_dt`, `first_dt` (s) and `keep_step_pattern`; no other entry is allowed.
"""
function probe_settings(config::AbstractDict)
    discretisation = config_table(config, "discretisation")
    check_known_entries(
        discretisation, ("ncells", "max_dt", "first_dt", "keep_step_pattern"); table_name = "discretisation",
    )
    ncells = positive_integer(discretisation, "ncells"; table_name = "discretisation")
    return (; ncells, time_stepping(discretisation; table_name = "discretisation")...)
end

"""
    main(config_path::AbstractString) -> String

Probe the cost of the cyclic steady state of the cycle set by the config at
`config_path` (`seed`; `[case]`; `[discretisation]` `ncells` and the time-stepping
settings `max_dt`, `first_dt` (s) and `keep_step_pattern`, checked by `probe_settings`; `[execution]`
`julia_threads`, `blas_threads`; `[departures]`) in a new run directory and return it.

`Mocca.cyclic_steady_state` runs at Mocca's defaults (Newton's method after 3 plain
cycles, to a cycle change of 1e-9; Mocca 27b7e6d, src/interface/process.jl:354-380); the
only keyword given is `progress`, a printout that is not live, written to memory with the
time of each line (`StampedLines`) and read by `css_grid_counts`, which changes no
computation. The config has no `[numerics]`
table, because a `nonlinear_tolerance` passed on would replace the one Mocca's Newton
simulations use (src/operation/gradients.jl:99). The run directory holds the config,
the provenance with `purpose = "cost probe, not a result"`, and `cost.csv`
(`COST_HEADER`); no state or metric is written.

The config is checked, the thread settings applied (`apply_execution`) and the process
built before the run directory is made, so an input error leaves no run directory. If the
solve fails, the error is rethrown without `finish_run`, and the missing `end_time` in
`provenance.toml` marks the run incomplete.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    (; ncells, max_dt, first_dt, keep_step_pattern) = probe_settings(config)
    p, departures = apply_departures(case_parameters(config), config_departures(config))
    apply_execution(config)
    process = cycle_process(p; ncells, max_dt, first_dt, keep_step_pattern)

    # The model is deterministic: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("css_cost_probe", config_path; departures, purpose = "cost probe, not a result")
    printout = StampedLines()
    start = time()
    timed = @timed Mocca.cyclic_steady_state(process; progress = Mocca.CycleProgress(printout; live = false))
    stop = time()
    maxrss = Int(Sys.maxrss())
    result = timed.value
    grids = css_grid_counts(printout.lines, printout.stamps, ncells, start, stop, result.iterations)
    listed = (field::Symbol) -> join((getproperty(grid, field) for grid in grids), ' ')
    columns = AbstractVector[
        [timed.time], [timed.compile_time], [maxrss], [sum(grid.plain_cycles for grid in grids)],
        [sum(grid.newton_iterations for grid in grids)], [result.converged], [listed(:ncells)],
        [listed(:plain_cycles)], [listed(:newton_iterations)], [listed(:seconds)],
    ]
    write_output(run, "cost.csv", csv_text(COST_HEADER, columns))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/css_cost_probe.jl <config.toml>")
    main(only(ARGS))
end
