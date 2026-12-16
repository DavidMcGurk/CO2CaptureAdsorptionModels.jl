# Mocca's own Haghpanah et al. (2013) breakthrough example and library four-step process, run as
# Mocca publishes them (Mocca 27b7e6d, examples/breakthrough.jl; docs/src/vsa_cycle.md), so
# that the comparisons of this package with Mocca's setup in docs/findings/haghpanah2013.md
# (F2-F4, F20) read a kept run (plan docs/plans/mocca-reference-run.md). A comparison between
# implementations, not validation: nothing here uses this package's model. Writes the
# outlet-cell breakthrough per grid, the steady-state purity and recovery, and the bed profiles
# at the end of each stage of the steady cycle, all in SI.
#
#     julia --project experiments/mocca_reference.jl experiments/configs/mocca_reference.toml
# Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "haghpanah2013.jl"))

const CONFIG_ENTRIES = ("seed", "execution", "breakthrough", "cycle")
const BREAKTHROUGH_ENTRIES = ("ncells", "column_length", "duration", "velocity", "composition", "T_feed", "P_feed", "max_dt", "first_dt", "timestep_selector")
const SELECTOR_ENTRIES = ("y", "Temperature", "Pressure")
const CYCLE_ENTRIES = ("process", "method", "max_cycles")
const CSS_METHODS = ("newton", "anderson", "mass_balance")

"""
    STEP_NAMES -> Vector{String}

The names under which the stages of the library process are written, by position in the cycle.
"""
const STEP_NAMES = ["pressurisation", "adsorption", "blowdown", "evacuation"]

"""
    BREAKTHROUGH_HEADER -> Vector{String}

Columns of `breakthrough_N<n>.csv`: time (s), y_CO2 (1) and T (K) of the outlet cell.
"""
const BREAKTHROUGH_HEADER = ["t_s", "y_CO2_outlet_cell", "T_K_outlet_cell"]

"""
    CYCLE_HEADER -> Vector{String}

Columns of `cycle_performance.csv`: purity and recovery (1), whether `cyclic_steady_state`
converged and the cycles or iterations it reports.
"""
const CYCLE_HEADER = ["purity", "recovery", "converged", "cycles"]

"""
    PROFILE_HEADER -> Vector{String}

Columns of `step_end_profiles.csv`: step name (of `STEP_NAMES`, by position in the cycle),
Mocca's name of the stage, Z at the cell centre (1), y_CO2 (1), T (K) and q_CO2 (mol m⁻³).
"""
const PROFILE_HEADER = ["step", "mocca_stage", "Z", "y_CO2", "T_K", "q_CO2_mol_m3"]

"""
    check_entries(table::AbstractDict, known::Any, name::AbstractString) -> Nothing

Refuse an entry of `table`, named `name` in errors, that is not in `known`, or a missing one.
"""
function check_entries(table::AbstractDict, known::Any, name::AbstractString)
    unknown = sort!([key for key in keys(table) if !(key in known)])
    isempty(unknown) || throw(ArgumentError("$name has unknown entries $(join(unknown, ", ")); the entries are $(join(known, ", "))"))
    absent = [key for key in known if !haskey(table, key)]
    isempty(absent) || throw(ArgumentError("$name is missing $(join(absent, ", "))"))
    return nothing
end

"""
    text_value(table::AbstractDict, key::AbstractString, name::AbstractString) -> String

The entry `key` of `table` (named `name` in errors), a non-empty string.
"""
function text_value(table::AbstractDict, key::AbstractString, name::AbstractString)
    value = get(table, key, nothing)
    (value isa AbstractString && !isempty(value)) || throw(ArgumentError("$name $key must be a non-empty string, got $(repr(value))"))
    return String(value)
end

"""
    nearest_state_indices(t::AbstractVector{<:Real}, ends::AbstractVector{<:Real}) -> Vector{Int}

For each stage end time in `ends` (s), the index of the state whose time in `t` (s, the
cumulative sum of the step lengths) is nearest; the earlier of two equally near states.
"""
nearest_state_indices(t::AbstractVector{<:Real}, ends::AbstractVector{<:Real}) = [argmin(abs.(t .- t_end)) for t_end in ends]

"""
    breakthrough_settings(config::AbstractDict) -> NamedTuple

The checked `[breakthrough]` table: `ncells`, distinct positive cell counts; `column_length`
(m) of `Mocca.haghpanah_2013_column`; `duration` (s) and
`velocity` (m s⁻¹) of the one adsorption step; the feed `composition` (CO2, N2 mole fractions,
1), `T_feed` (K) and `P_feed` (Pa); `max_dt` and `first_dt` (s) for `Mocca.TimeStepping`; and
`timestep_selector`, the target changes per step of y (1), Temperature (K) and Pressure (Pa).
"""
function breakthrough_settings(config::AbstractDict)
    table = config_table(config, "breakthrough")
    check_entries(table, BREAKTHROUGH_ENTRIES, "[breakthrough]")
    ncells = table["ncells"]
    (ncells isa AbstractVector && !isempty(ncells) && all(n -> n isa Integer && !(n isa Bool) && n > 0, ncells) && allunique(ncells)) ||
        throw(ArgumentError("[breakthrough] ncells must be a list of distinct positive integers, got $(repr(ncells))"))
    composition = table["composition"]
    (composition isa AbstractDict && sort!(collect(keys(composition))) == ["CO2", "N2"]) ||
        throw(ArgumentError("[breakthrough] composition must give CO2 and N2, got $(repr(composition))"))
    fraction(name::AbstractString) = positive_real(composition, name, "1"; table_name = "breakthrough.composition")
    selector = table["timestep_selector"]
    selector isa AbstractDict || throw(ArgumentError("[breakthrough] timestep_selector must be a table, got $(repr(selector))"))
    check_entries(selector, SELECTOR_ENTRIES, "[breakthrough.timestep_selector]")
    target(name::AbstractString, unit::AbstractString) = positive_real(selector, name, unit; table_name = "breakthrough.timestep_selector")
    value(name::AbstractString, unit::AbstractString) = positive_real(table, name, unit; table_name = "breakthrough")
    return (;
        ncells = Int.(ncells), column_length = value("column_length", "m"), duration = value("duration", "s"), velocity = value("velocity", "m/s"),
        composition = (CO2 = fraction("CO2"), N2 = fraction("N2")), T_feed = value("T_feed", "K"), P_feed = value("P_feed", "Pa"),
        max_dt = value("max_dt", "s"), first_dt = value("first_dt", "s"),
        selector = (y = target("y", "1"), Temperature = target("Temperature", "K"), Pressure = target("Pressure", "Pa")),
    )
end

"""
    cycle_settings(config::AbstractDict) -> NamedTuple

The checked `[cycle]` table: `process`, the name of a Mocca library process, and `options`, the
keywords for `Mocca.cyclic_steady_state`: `method` and `max_cycles` where the table gives them,
Mocca's defaults otherwise.
"""
function cycle_settings(config::AbstractDict)
    table = config_table(config, "cycle")
    unknown = sort!([key for key in keys(table) if !(key in CYCLE_ENTRIES)])
    isempty(unknown) || throw(ArgumentError("[cycle] has unknown entries $(join(unknown, ", ")); the entries are $(join(CYCLE_ENTRIES, ", "))"))
    haskey(table, "process") || throw(ArgumentError("[cycle] is missing process"))
    options = Pair{Symbol, Any}[]
    if haskey(table, "method")
        method = text_value(table, "method", "[cycle]")
        method in CSS_METHODS || throw(ArgumentError("[cycle] method must be one of $(join(CSS_METHODS, ", ")), got $(repr(method))"))
        push!(options, :method => Symbol(method))
    end
    haskey(table, "max_cycles") && push!(options, :max_cycles => positive_integer(table, "max_cycles"; table_name = "cycle"))
    return (; process = text_value(table, "process", "[cycle]"), options = (; options...))
end

"""
    mocca_breakthrough_columns(s::NamedTuple, ncells::Integer) -> Vector{Vector{Float64}}

Mocca's breakthrough example on `ncells` cells with the settings `s` (`breakthrough_settings`):
an adiabatic bed fed for `s.duration` (s) at `s.velocity` (m s⁻¹), steps chosen by the
timestep selector. Returns the columns of `BREAKTHROUGH_HEADER`, one entry per state:
t (s, cumulative step lengths), y_CO2 (1) and T (K) of the outlet cell.
"""
function mocca_breakthrough_columns(s::NamedTuple, ncells::Integer)
    gas = Mocca.haghpanah_2013_gas()
    feed = Mocca.Feed(gas; composition = s.composition, temperature = s.T_feed, pressure = s.P_feed)
    flowsheet = Mocca.Flowsheet(gas, feed)
    Mocca.add_bed!(flowsheet, :Bed, Mocca.load_adsorbent("zeolite_13x_haghpanah_2013"), Mocca.haghpanah_2013_column(; length = s.column_length); ncells, thermal = Mocca.Adiabatic())
    Mocca.add_device!(flowsheet, :V_feed, :feed; at = (:Bed, :bottom))
    Mocca.add_device!(flowsheet, :V_product, :product; at = (:Bed, :top))
    cycle = Mocca.Cycle([Mocca.Adsorb(s.duration; velocity = s.velocity)])
    process = Mocca.Process(flowsheet, cycle; timestepping = Mocca.TimeStepping(max_dt = s.max_dt, first_dt = s.first_dt))
    result = Mocca.simulate(process; timestep_selector_cfg = (Bed = s.selector,))
    return Vector{Float64}[cumsum(result.timesteps), [state[:Bed][:y][1, end] for state in result.states], [state[:Bed][:Temperature][end] for state in result.states]]
end

"""
    mocca_cycle_outputs(s::NamedTuple) -> NamedTuple

The Mocca library process `s.process` taken to cyclic steady state with `s.options`: the line
of `CYCLE_HEADER` and the rows of `PROFILE_HEADER`, the bed of the state nearest
the end of each of the four stages (`nearest_state_indices`) of the last cycle.
"""
function mocca_cycle_outputs(s::NamedTuple)
    process = Mocca.read_process(s.process)
    result = Mocca.cyclic_steady_state(process; progress = false, s.options...)
    performance = Mocca.performance(result)
    stages = Mocca.stages(process)
    length(stages) == length(STEP_NAMES) || throw(ArgumentError("Mocca process $(repr(s.process)) has $(length(stages)) stages, not $(length(STEP_NAMES))"))
    indices = nearest_state_indices(cumsum(result.timesteps), cumsum([stage.duration for stage in stages]))
    rows = Vector{Any}[]
    for (step, stage, k) in zip(STEP_NAMES, stages, indices)
        bed = result.states[k][:Bed]
        N = size(bed[:y], 2)
        for i in 1:N
            push!(rows, Any[step, stage.name, (i - 0.5) / N, bed[:y][1, i], bed[:Temperature][i], bed[:AdsorbedConcentration][1, i]])
        end
    end
    return (; line = Any[performance.purity, performance.recovery, result.converged, result.iterations], rows)
end

"""
    table_text(header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> String

Comma-separated text of `rows` under `header`, numbers in full precision.
"""
table_text(header::AbstractVector{<:AbstractString}, rows::AbstractVector) = join([join(header, ','); [join(string.(row), ',') for row in rows]], '\n') * "\n"

"""
    main(config_path::AbstractString) -> String

Run the breakthroughs and the cycle the config sets (`seed`, `[execution]`, `[breakthrough]`,
`[cycle]`) and write `breakthrough_N<n>.csv` per grid, `cycle_performance.csv` and
`step_end_profiles.csv` to a new run directory; return its path. The config is checked before
anything runs or the directory is made.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    check_entries(config, CONFIG_ENTRIES, "the mocca_reference config")
    breakthrough = breakthrough_settings(config)
    cycle = cycle_settings(config)
    apply_execution(config)
    # Mocca is deterministic here: the seed is recorded in the provenance and nothing draws from it.
    run = start_run("mocca_reference", config_path)
    for ncells in breakthrough.ncells
        write_output(run, "breakthrough_N$(ncells).csv", csv_text(BREAKTHROUGH_HEADER, mocca_breakthrough_columns(breakthrough, ncells)))
    end
    outputs = mocca_cycle_outputs(cycle)
    write_output(run, "cycle_performance.csv", table_text(CYCLE_HEADER, [outputs.line]))
    write_output(run, "step_end_profiles.csv", table_text(PROFILE_HEADER, outputs.rows))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/mocca_reference.jl <config.toml>")
    main(only(ARGS))
end
