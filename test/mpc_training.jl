# Tests TD2-TD5, TD10, TD11, TD17 and TD18 of docs/plans/mpc-interface-and-training-data.md,
# Sec. 4: the training-data generator experiments/mpc_training.jl (W11) with its smoke
# configs, and the state files of src/plant/state_io.jl. The simulated runs are shared as
# agreed on 2026-12-11: one nominal 3-cycle run serves TD2, TD3 (first root), TD4, TD10,
# the beta column check (plan question 27) and TD18; separate runs only for the mismatch config, TD3's second root and other seed, TD5's
# two 2-cycle runs and TD17. Every run writes under mktempdir() with RESULTS_ROOT; nothing
# is written in the repository. Expected values come from the plan's rules, the package's
# own verified functions (the protocol of PI22, the ledger of PI16-PI21, the excitation of
# TD6-TD7) and the run's other outputs, never from the output under test itself.
#
# Interfaces these tests fix, where the plan names none (Sec. 2.11, B5):
# - experiments/mpc_training.jl defines `main(config_path; segment_hook = nothing)`, the
#   hook being passed to `run_cycle` for every cycle; `mpc_training_settings(config)`, the
#   checked settings (`p`, `cycles`, `warmup_cycles`, `timing`, `bounds`, `recording`,
#   `measurements`, `numerics`, `excitation`, `initial`) without simulating;
#   `training_streams(config) -> (; feed, excitation)`, the two StableRNG streams taken
#   from `run_rng(config)` in that order; and `training_model(settings)`.
# - Outputs: `cycles.csv`, `points.csv`, `states_<k>.bin` with `states_index.csv`,
#   `feed.csv`, `measurements.csv`, `decisions.csv`, `mismatch.toml`, `timing.csv`,
#   `load_timing.toml`, and with the Newton start `css.csv` (CSS_HEADER) and the route's
#   other files prefixed `css_`. Column names below (`TD_*`).
# - A state record is 7N + 27 Float64 values, little-endian: P (N), y (2 × N), q (2 × N),
#   T (N), T_w (N), each matrix column by column, then per device of PLANT_DEVICES P_in,
#   T_in, y_in (2), P_out, T_out, y_out (2), F. `read_state(path, record, ncells)` reads the
#   `record`-th state of a file.
# - Unavailable measurement values are empty fields, so that every number written is
#   finite.
# - The two run kinds of the pilot's P4 and P6 (plan Sec. 2.12), tests TD19-TD21:
#   `[initial] route = "state"` with `source_config` (the source run's config file, a path
#   relative to the repository or absolute) and `cycle` (the cycle whose saved
#   cycle-start state the run starts from) continues the one complete run of that config
#   in the results root with this process's restart key (commit, tree state, Julia
#   version, CPU model, CPU targets; any host) from cycle `cycle` and writes `restart.toml`
#   (`source_run`, the source's directory name in the results root, `source_commit`,
#   `source_julia_jit_cpu_target`, `cycle`); every other
#   table equals the source config's, `[css]` absent. `[layout] mode = "mocca"` (an
#   optional table; `"interface"` without it) runs each cycle as one `Mocca.simulate`
#   call on Mocca's own layout, only with `[excitation] policy = "nominal"` (the nominal
#   decision in every cycle, a table of that one entry), `[feed] kind = "constant"`, the
#   simulator `"fresh"` and a route other than `"state"`; it writes every output, with the
#   points of the step ends only, no measurement rows and `segments` = 1 Mocca call per
#   cycle in `timing.csv`.
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using Test
using TOML

@isdefined(smoke_run) || include("haghpanah2013/smoke_helpers.jl")
@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(TD_RUNS)
    const TD_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "mpc_training.jl")
    const TD_CONFIGS = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs")
    const TD_SMOKE = joinpath(TD_CONFIGS, "mpc_training_smoke.toml")
    const TD_MISMATCH_SMOKE = joinpath(TD_CONFIGS, "mpc_training_mismatch_smoke.toml")
    # Rounding term of the balance bound, mol (derivation plant-interface Sec. 6, question
    # 2 (a); A2 plan Sec. 6, decision Q5), as test PI18 adds it.
    const TD_B_FP = 1.0e-12
    # The outputs of Sec. 2.11 (B5) every run writes besides config.toml and provenance.toml.
    const TD_OUTPUTS = (
        "cycles.csv", "points.csv", "states_index.csv", "feed.csv", "measurements.csv", "decisions.csv", "mismatch.toml",
        "timing.csv", "load_timing.toml",
    )
    # Outputs that record time or the machine: left out of the byte comparison of TD3.
    const TD_TIMED_OUTPUTS = ("provenance.toml", "timing.csv", "load_timing.toml", "css_timing.csv")
    const TD_POINT_LABELS = ("cycle_start", "ads_start", "decision", "recording", "ads_end", "bd_end", "cycle_end")
    # Shared runs, built on first use: the nominal smoke run with its hook pairs, and the sandbox.
    const TD_RUNS = Dict{String, Any}()
end

"""
    td_ledger_columns() -> Vector{String}

The ledger columns of `cycles.csv` and `points.csv`: the moles `n_<component>_<device>_<step>_mol`
for each step of `CYCLE_STEPS`, device of `PLANT_DEVICES` and component (CO2, N2), in that
nesting; then `E_<step>_J` and `duration_<step>_s` for each step.
"""
function td_ledger_columns()
    moles = ["n_$(i)_$(d)_$(s)_mol" for s in CYCLE_STEPS for d in PLANT_DEVICES for i in ("CO2", "N2")]
    return [moles; ["E_$(s)_J" for s in CYCLE_STEPS]; ["duration_$(s)_s" for s in CYCLE_STEPS]]
end

"""
    td_sandbox() -> Module

One module with experiments/mpc_training.jl included, shared by the tests that call its
functions.
"""
function td_sandbox()
    haskey(TD_RUNS, "sandbox") && return TD_RUNS["sandbox"]
    sandbox = Module(gensym(:mpc_training))
    Base.include(sandbox, TD_SCRIPT)
    TD_RUNS["sandbox"] = sandbox
    return sandbox
end

"""
    td_main(config::AbstractString, root::AbstractString; segment_hook::Any = nothing) -> String

The script's `main(config; segment_hook)` in the shared sandbox, with `RESULTS_ROOT` set
to `root`; the run directory.
"""
function td_main(config::AbstractString, root::AbstractString; segment_hook::Any = nothing)
    return withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(td_sandbox(), :main), config; segment_hook)
    end
end

"""
    td_config(base::AbstractString, change::Function) -> String

A session copy (`smoke_session_config`) of the config at `base`, changed by
`change(parsed)` and written into a new temporary directory under the same file name.
"""
function td_config(base::AbstractString, change::Function)
    parsed = TOML.parsefile(smoke_session_config(base))
    change(parsed)
    path = joinpath(mktempdir(), basename(base))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    td_nominal_run() -> NamedTuple

The shared nominal smoke run: `(; directory, root, config, pairs, before, after)`, the
`(given, returned)` positions of every segment from the hook, and the repository's files
before and after the run. Run on the first call.
"""
function td_nominal_run()
    if !haskey(TD_RUNS, "nominal")
        config = smoke_session_config(TD_SMOKE)
        root = mktempdir()
        pairs = Tuple{CyclePosition, CyclePosition}[]
        hook = (given::CyclePosition, returned::CyclePosition) -> push!(pairs, (given, returned))
        repository = pkgdir(CO2CaptureAdsorptionModels)
        before = smoke_repository_files(repository)
        directory = td_main(config, root; segment_hook = hook)
        TD_RUNS["nominal"] = (; directory, root, config, pairs, before, after = smoke_repository_files(repository))
    end
    return TD_RUNS["nominal"]
end

"""
    td_table(directory::AbstractString, file::AbstractString) -> NamedTuple

`smoke_csv_table` of `file` in the run `directory`, with `column(name)`, the fields of
column `name` as text.
"""
function td_table(directory::AbstractString, file::AbstractString)
    table = smoke_csv_table(joinpath(directory, file))
    column = function (name::AbstractString)
        k = findfirst(==(name), table.header)
        k === nothing && throw(ArgumentError("$file has no column $(repr(name))"))
        return [row[k] for row in table.rows]
    end
    return (; table.header, table.rows, column)
end

"""
    td_rows(table::NamedTuple, cycle::Integer) -> Vector{Dict{String, String}}

The rows of `table` (`td_table`) whose `cycle` is `cycle`, each by column name.
"""
function td_rows(table::NamedTuple, cycle::Integer)
    rows = [Dict(zip(table.header, row)) for row in table.rows]
    return filter(row -> row["cycle"] == string(cycle), rows)
end

"""
    td_settings(config::AbstractString) -> NamedTuple

The script's `mpc_training_settings` of the parsed config at `config`.
"""
td_settings(config::AbstractString) = call_sandbox(td_sandbox(), :mpc_training_settings, TOML.parsefile(config))

"""
    td_state(directory::AbstractString, cycle::Integer, label::AbstractString, ncells::Integer; occurrence::Integer = 1) -> PlantState

The saved state of the `occurrence`-th point labelled `label` of `cycle`, read through
`states_index.csv` with `read_state`.
"""
function td_state(directory::AbstractString, cycle::Integer, label::AbstractString, ncells::Integer; occurrence::Integer = 1)
    index = td_table(directory, "states_index.csv")
    rows = filter(row -> row["label"] == label, td_rows(index, cycle))
    row = rows[occurrence]
    return read_state(joinpath(directory, row["file"]), parse(Int, row["record"]), ncells)
end

"""
    td_identical(a::PlantState, b::PlantState) -> Bool

Whether two plant states hold the same values bit for bit, devices included.
"""
function td_identical(a::PlantState, b::PlantState)
    bits = (x::AbstractArray, y::AbstractArray) -> size(x) == size(y) && all(k -> x[k] === y[k], eachindex(x, y))
    bed = all(name -> bits(getfield(a.bed, name), getfield(b.bed, name)), fieldnames(BedState))
    (a.devices === nothing || b.devices === nothing) && return bed && a.devices === b.devices
    devices = all(zip(a.devices, b.devices)) do (x, y)
        all(name -> getfield(x, name) === getfield(y, name), fieldnames(DeviceState))
    end
    return bed && devices
end

"""
    td_expected_decisions(settings::NamedTuple, streams::NamedTuple, purities::AbstractVector{<:Real}) -> Vector{CycleDecision}

The pre-drawn decision of every cycle from the excitation stream and the earlier cycles'
purities `purities` (1): the schedule `excitation_schedule(streams.excitation, policy, n)`;
the baseline of cycle 1 the nominal t_ads with `P_I_nominal`, of cycle k > 1 with feedback
`baseline_decision` on the baseline's own previous t_ads and purity k - 1; the cycle's
decision `excited_decision` of that baseline (plan Sec. 2.11, B2 and B3).
"""
function td_expected_decisions(settings::NamedTuple, streams::NamedTuple, purities::AbstractVector{<:Real})
    policy, n = settings.excitation, settings.cycles
    schedule = excitation_schedule(streams.excitation, policy, n)
    baseline = CycleDecision(settings.p.operating.t_ads, policy.P_I_nominal)
    decisions = CycleDecision[]
    for k in 1:n
        if k > 1 && policy.feedback
            baseline = baseline_decision(policy, baseline.t_ads, purities[k - 1]).decision
        end
        push!(decisions, excited_decision(policy, schedule, k, baseline).decision)
    end
    return decisions
end

"""
    td_output_checks(directory::AbstractString, config::AbstractString) -> Nothing

The checks of TD2 on the outputs of one run in `directory` from the config at `config`:
every output of Sec. 2.11 present; one row per cycle in cycles.csv and decisions.csv with
the warm-up flags of the config; per cycle the recording points of the plan in order
(cycle start, τ = 0, each decision point the protocol holds, each configured adsorption
recording time, the ends of adsorption, blowdown and the cycle), with the validity flag
of B3; one saved state of 7N + 27 values per point; the realised (t_ads, P_I) equal to the
pre-drawn decision; measurement samples at every positive multiple of the sampling
interval in each step, each a report-step end of layout P3, unavailable values empty.
"""
function td_output_checks(directory::AbstractString, config::AbstractString)
    settings = td_settings(config)
    (; p, cycles, warmup_cycles, timing, bounds, recording, measurements, numerics) = settings
    o, N = p.operating, settings.ncells
    files = readdir(directory)
    @testset "output $file present" for file in TD_OUTPUTS
        @test file in files
    end
    @test any(f -> occursin(r"^states_\d+\.bin$", f), files)
    @test ("css.csv" in files) == (settings.initial === :newton)

    cycles_table = td_table(directory, "cycles.csv")
    @test cycles_table.column("cycle") == string.(1:cycles)
    @test cycles_table.column("warmup") == string.((1:cycles) .<= warmup_cycles)
    @test issubset(td_ledger_columns(), cycles_table.header)
    decisions_table = td_table(directory, "decisions.csv")
    @test decisions_table.column("cycle") == string.(1:cycles)
    @test decisions_table.column("warmup") == string.((1:cycles) .<= warmup_cycles)

    # The realised decision is the pre-drawn one (no revision, no merge, no upper bound).
    @test cycles_table.column("t_ads_realised_s") == decisions_table.column("t_ads_s")
    @test cycles_table.column("P_I_committed_Pa") == decisions_table.column("P_I_Pa")
    @test all(==("false"), cycles_table.column("merged"))
    @test all(==("false"), cycles_table.column("upper_bound"))
    @test all(==("0"), decisions_table.column("plans_refused"))

    points = td_table(directory, "points.csv")
    index = td_table(directory, "states_index.csv")
    @test length(index.rows) == length(points.rows)
    record_length = 7N + 27
    sizes = sum(filesize(joinpath(directory, f)) for f in files if occursin(r"^states_\d+\.bin$", f))
    @test sizes == 8 * record_length * length(points.rows)
    @test index.column("values") == fill(string(record_length), length(index.rows))
    @test index.column("cycle") == points.column("cycle")
    @test index.column("label") == points.column("label")
    for k in 1:cycles
        t_ads = parse(Float64, only(td_rows(decisions_table, k))["t_ads_s"])
        decision = CycleDecision(t_ads, parse(Float64, only(td_rows(decisions_table, k))["P_I_Pa"]))
        # The decision points the protocol holds under a decision that is never revised.
        taus = Float64[]
        tau = next_decision_time(timing, nothing, decision, bounds)
        while tau !== nothing
            push!(taus, tau)
            tau = next_decision_time(timing, tau, decision, bounds)
        end
        reached = filter(<(t_ads), recording)
        in_ads = sort!([[(tau, "decision") for tau in taus]; [(r, "recording") for r in reached]]; by = x -> (x[1], x[2] == "decision"))
        expected_labels = ["cycle_start"; "ads_start"; last.(in_ads); "ads_end"; "bd_end"; "cycle_end"]
        rows = td_rows(points, k)
        @test [row["label"] for row in rows] == expected_labels
        @test [row["point"] for row in rows] == string.(1:length(rows))
        ads = filter(row -> row["step"] == "ads", rows)
        @test [parse(Float64, row["elapsed_s"]) for row in ads] == [0.0; first.(in_ads)]
        # τ = 0 and mid-adsorption among the points.
        @test any(row -> row["label"] == "ads_start" && row["elapsed_s"] == "0.0", rows)
        @test all(r -> any(row -> row["label"] == "recording" && parse(Float64, row["elapsed_s"]) == r, rows), reached)
        @test all(row -> row["warmup"] == string(k <= warmup_cycles), rows)
        # A sample (state at τ, decision, outcome) is admissible when t_ads ≥ τ + t_solve (B3).
        for row in rows
            tau_point = parse(Float64, row["tau_s"])
            sample = row["label"] in ("cycle_start", "ads_start", "decision", "recording")
            @test row["admissible"] == string(sample && t_ads >= tau_point + timing.t_solve)
        end
        @test parse(Float64, rows[1]["tau_s"]) == -o.t_press
        # The ledger so far: none at the cycle's start, the cycle's whole ledger at its end.
        @test all(name -> parse(Float64, first(rows)[name]) == 0, td_ledger_columns())
        @test all(name -> last(rows)[name] == only(td_rows(cycles_table, k))[name], td_ledger_columns())

        # One sample per positive multiple of the sampling interval in each step, each a
        # report-step end of the layout.
        samples = td_rows(td_table(directory, "measurements.csv"), k)
        cycle_row = only(td_rows(cycles_table, k))
        interval = measurements.sampling_interval
        for step in CYCLE_STEPS
            duration = parse(Float64, cycle_row["t_$(step)_realised_s"])
            times = [parse(Float64, row["t_s"]) for row in samples if row["step"] == String(step)]
            @test times == interval .* (1:floor(Int, duration / interval))
            @test all(t -> CO2CaptureAdsorptionModels.on_step_grid(t; numerics.max_dt, numerics.first_dt, numerics.min_dt), times)
        end
    end
    measurement_table = td_table(directory, "measurements.csv")
    for name in signal_names(measurements)
        values, flags = measurement_table.column(name), measurement_table.column(name * "_available")
        @test all(flag -> flag in ("true", "false"), flags)
        @test all(isempty.(values) .== (flags .== "false"))
    end
    @test length(td_table(directory, "timing.csv").rows) == cycles
    return nothing
end

"""
    td_row_ledger(row::AbstractDict) -> Ledger

The ledger of one cycles.csv row (by column name), from its ledger columns (mol, J, s).
"""
function td_row_ledger(row::AbstractDict)
    values = parse.(Float64, [row[name] for name in td_ledger_columns()])
    n = zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS))
    j = 0
    for s in eachindex(CYCLE_STEPS), d in eachindex(PLANT_DEVICES), i in 1:2
        n[i, d, s] = values[j += 1]
    end
    steps = length(CYCLE_STEPS)
    return Ledger(n, values[(j + 1):(j + steps)], values[(j + steps + 1):(j + 2steps)])
end

"""
    td_nominal_constant!(parsed::AbstractDict) -> AbstractDict

`parsed`, a smoke config, changed to the nominal policy and the constant design feed,
two cycles with one warm-up cycle: the interface twin of a Mocca-layout run.
"""
function td_nominal_constant!(parsed::AbstractDict)
    parsed["excitation"] = Dict{String, Any}("policy" => "nominal")
    parsed["feed"] = Dict{String, Any}("kind" => "constant")
    parsed["run"]["cycles"] = 2
    parsed["run"]["warmup_cycles"] = 1
    return parsed
end

"""
    td_layout_runs() -> NamedTuple

The shared layout pair, `(; interface, mocca)`, each `(; directory, root, config)`: the
nominal-policy, constant-feed smoke run on the interface's layout and the same config
with `[layout] mode = "mocca"`, each in its own results root. Run on the first call.
"""
function td_layout_runs()
    if !haskey(TD_RUNS, "layout")
        run = (config::AbstractString) -> (root = mktempdir(); (; directory = td_main(config, root), root, config))
        interface = run(td_config(TD_SMOKE, td_nominal_constant!))
        mocca = run(td_config(TD_SMOKE, parsed -> td_nominal_constant!(parsed)["layout"] = Dict{String, Any}("mode" => "mocca")))
        TD_RUNS["layout"] = (; interface, mocca)
    end
    return TD_RUNS["layout"]
end

"""
    td_restart_config(source_config::AbstractString, cycle::Integer; change::Function = identity) -> String

A config that restarts the run of the config at `source_config` from the saved start of
`cycle`: that config with `[initial] route = "state"`, then changed by `change(parsed)`.
"""
function td_restart_config(source_config::AbstractString, cycle::Integer; change::Function = identity)
    return td_config(
        source_config, function (parsed::AbstractDict)
            parsed["initial"] = Dict{String, Any}("route" => "state", "source_config" => source_config, "cycle" => cycle)
            return change(parsed)
        end,
    )
end

"""
    td_restart_run() -> NamedTuple

The shared restart run, `(; directory, root, config, source, cycle)`: the nominal smoke
run (`td_nominal_run`, three cycles) copied into a new results root, and the run that
restarts it there from the start of cycle 2. Run on the first call.
"""
function td_restart_run()
    if !haskey(TD_RUNS, "restart")
        source = td_nominal_run()
        root = mktempdir()
        copy = joinpath(root, basename(source.directory))
        cp(source.directory, copy)
        cycle = 2
        config = td_restart_config(source.config, cycle)
        TD_RUNS["restart"] = (; directory = td_main(config, root), root, config, source = copy, cycle)
    end
    return TD_RUNS["restart"]
end

"""
    td_refusal(config::AbstractString, root::AbstractString) -> Union{Nothing, String}

The message of the `ArgumentError` the script's `main` throws for the config at `config`
with the results root `root`, or `nothing` if it runs; any other error is rethrown.
"""
function td_refusal(config::AbstractString, root::AbstractString)
    try
        td_main(config, root)
    catch caught
        caught isa ArgumentError || rethrow()
        return sprint(showerror, caught)
    end
    return nothing
end

@testset "W11 state files: write_states and read_state restore a plant state bit for bit; states without device primaries and broken files are refused [plan Sec. 2.11 B5, question 14 (a); Sec. 2.3]" begin
    N = 3
    # Distinct values in every entry, so that any swap of order or field shows.
    v = (k::Integer) -> 1.0e3 + k + k / 7
    bed = BedState(
        [2.0e4 + k for k in 1:N], [0.25 + k / 100 for i in 1:2, k in 1:N], [v(10i + k) for i in 1:2, k in 1:N],
        [300.0 + k / 3 for k in 1:N], [301.0 + k / 5 for k in 1:N],
    )
    device = (k::Integer) -> DeviceState(1.0e4 + k, 290.0 + k, (0.3 + k / 50, 0.7 - k / 50), 2.0e4 + k, 295.0 + k, (0.1, 0.9), -k / 11)
    states = [PlantState(bed, (device(1), device(2), device(3))), PlantState(bed, (device(4), device(5), device(6)))]
    config = joinpath(mktempdir(), "state_io.toml")
    write(config, "seed = 1\n")
    run = start_run("state_io", config; root = mktempdir())
    path = write_states(run, "states_0001.bin", states)
    @test filesize(path) == 8 * (7N + 27) * length(states)
    # Little-endian Float64 in the documented order: the first value is P of cell 1, the
    # last F of the extract device of the last state.
    raw = ltoh.(reinterpret(Float64, read(path)))
    @test raw[1] === bed.P[1]
    @test raw[N + 1] === bed.y[1, 1] && raw[N + 2] === bed.y[2, 1]
    @test raw[7N + 1] === states[1].devices[1].P_in
    @test raw[end] === states[2].devices[3].F
    @test all(k -> td_identical(read_state(path, k, N), states[k]), eachindex(states))
    @test_throws ArgumentError write_states(run, "states_0001.bin", states)
    @test_throws ArgumentError write_states(run, "states_0002.bin", [PlantState(bed)])
    @test_throws ArgumentError read_state(path, 3, N)
    @test_throws ArgumentError read_state(path, 0, N)
    @test_throws ArgumentError read_state(path, 1, N + 1)
    broken = joinpath(mktempdir(), "states_broken.bin")
    write(broken, read(path)[1:(end - 8)])
    @test_throws ArgumentError read_state(broken, 1, N)
end

@testset "TD2 (a): the nominal smoke run writes every output of Sec. 2.11, nothing in the repository [plan Sec. 2.11 B5; smoke conventions]" begin
    run = td_nominal_run()
    settings = td_settings(run.config)
    # The premises of the agreed smoke run: N = 10, 3 cycles, τ = 0 and mid-adsorption.
    @test settings.ncells == 10
    @test settings.cycles == 3
    @test !isempty(settings.recording)
    @test settings.initial === :initial_bed
    smoke_run_checks(run.directory, run.root, run.config)
    @test run.after == run.before
    td_output_checks(run.directory, run.config)
    mismatch = TOML.parsefile(joinpath(run.directory, "mismatch.toml"))
    @test get(mismatch, "departures", nothing) == []
    # The pre-drawn decisions are those of the excitation policy over the run's streams.
    streams = call_sandbox(td_sandbox(), :training_streams, TOML.parsefile(run.config))
    purities = parse.(Float64, td_table(run.directory, "cycles.csv").column("Pu"))
    decisions = td_table(run.directory, "decisions.csv")
    expected = td_expected_decisions(settings, streams, purities)
    @test parse.(Float64, decisions.column("t_ads_s")) == [d.t_ads for d in expected]
    @test parse.(Float64, decisions.column("P_I_Pa")) == [d.P_I for d in expected]
end

@testset "TD2 (b): the mismatch smoke run writes every output, its departures recorded as the config's factors [plan Sec. 2.11 B1, B5; question 9 (a)]" begin
    config = smoke_session_config(TD_MISMATCH_SMOKE)
    root = mktempdir()
    repository = pkgdir(CO2CaptureAdsorptionModels)
    before = smoke_repository_files(repository)
    directory = td_main(config, root)
    @test smoke_repository_files(repository) == before
    @test readdir(root) == [basename(directory)]
    @test read(joinpath(directory, "config.toml")) == read(config)
    record = TOML.parsefile(joinpath(directory, "provenance.toml"))
    @test haskey(record, "end_time")
    for output in filter(endswith(".csv"), readdir(directory))
        numbers = smoke_csv_numbers(joinpath(directory, output))
        @test !isempty(numbers) && all(isfinite, numbers)
    end
    # The config's factors, by "group.field.component" or "group.field".
    factors = Dict{String, Float64}()
    for (group, fields) in TOML.parsefile(config)["departures"], (field, entry) in fields
        if entry isa AbstractDict
            for (component, factor) in entry
                factors["$group.$field.$component"] = factor
            end
        else
            factors["$group.$field"] = entry
        end
    end
    @test !isempty(factors)
    recorded = Dict(d["input"] => d["factor"] for d in record["departures"])
    @test recorded == factors
    @test TOML.parsefile(joinpath(directory, "mismatch.toml"))["departures"] == record["departures"]
    td_output_checks(directory, config)
    # The premise of the admissibility check: a recording point less than t_solve before the
    # end of adsorption, flagged not admissible, in every cycle (plan Sec. 2.11, B3).
    settings = td_settings(config)
    @test settings.bounds.t_ads_max - settings.timing.t_solve < maximum(settings.recording) < settings.bounds.t_ads_min
    points = td_table(directory, "points.csv")
    late = [r for r in eachindex(points.rows) if points.column("label")[r] == "recording" && parse(Float64, points.column("elapsed_s")[r]) == maximum(settings.recording)]
    @test length(late) == settings.cycles
    @test all(r -> points.column("admissible")[r] == "false", late)
end

@testset "TD3: the same config in a second results root gives byte-identical outputs; another seed changes both streams, which differ from each other [plan Sec. 2.11 B1; question 15 (a)]" begin
    run = td_nominal_run()
    root = mktempdir()
    again = td_main(run.config, root)
    files = sort!(readdir(run.directory))
    @test sort!(readdir(again)) == files
    @testset "$file" for file in filter(!in(TD_TIMED_OUTPUTS), files)
        @test read(joinpath(again, file)) == read(joinpath(run.directory, file))
    end
    # Another seed: the feed trajectory and the excitation both change.
    seed = TOML.parsefile(run.config)["seed"]
    other_config = td_config(run.config, parsed -> parsed["seed"] = seed + 1)
    other = td_main(other_config, mktempdir())
    @test read(joinpath(other, "feed.csv")) != read(joinpath(run.directory, "feed.csv"))
    for column in ("delta_t_ads_s", "t_ads_s")
        @test td_table(other, "decisions.csv").column(column) != td_table(run.directory, "decisions.csv").column(column)
    end
    streams = (config::AbstractString) -> call_sandbox(td_sandbox(), :training_streams, TOML.parsefile(config))
    a, b = streams(run.config), streams(other_config)
    @test rand(a.feed, UInt64) != rand(b.feed, UInt64)
    @test rand(a.excitation, UInt64) != rand(b.excitation, UInt64)
    c = streams(run.config)
    @test rand(c.feed, UInt64, 4) != rand(c.excitation, UInt64, 4)
    # The streams come from the run's seed alone: the same draws on every call.
    d, e = streams(run.config), streams(run.config)
    @test rand(d.feed, UInt64, 4) == rand(e.feed, UInt64, 4)
    @test rand(d.excitation, UInt64, 4) == rand(e.excitation, UInt64, 4)
end

@testset "TD4: a saved cycle-start state, read into a new model and continued with the recorded decision and feed, reproduces the run's later ledger and states bit for bit [plan Secs. 2.3, 2.11; determinism]" begin
    run = td_nominal_run()
    settings = td_settings(run.config)
    N, k = settings.ncells, settings.cycles
    @test k >= 2
    model = call_sandbox(td_sandbox(), :training_model, settings)
    state = td_state(run.directory, k, "cycle_start", N)
    decisions = only(td_rows(td_table(run.directory, "decisions.csv"), k))
    decision = CycleDecision(parse(Float64, decisions["t_ads_s"]), parse(Float64, decisions["P_I_Pa"]))
    holds = td_table(run.directory, "feed.csv")
    cycle_rows = td_table(run.directory, "cycles.csv")
    t_run = parse(Float64, only(td_rows(cycle_rows, k))["t_run_start_s"])
    t_end = parse(Float64, only(td_rows(cycle_rows, k))["t_run_end_s"])
    feed = table_feed(
        parse.(Float64, holds.column("t_run_s")), parse.(Float64, holds.column("y_feed")),
        parse.(Float64, holds.column("flow_factor")); v_0 = settings.p.operating.v_feed, t_end,
    )
    # The premise: the recorded holds rebuild the applied feed values exactly.
    @test parse.(Float64, holds.column("v_feed_m_s")) == feed.flow_factor .* feed.v_0
    final_state, position, _, record = run_cycle(
        model, state, CyclePosition(k, :press, 0.0), PrecommittedPolicy(decision), nothing;
        settings.timing, feed, t_run, settings.measurements, settings.recording, state_access = false,
    )
    row = only(td_rows(cycle_rows, k))
    ledger = record.ledger
    moles = [ledger.n[i, d, s] for s in eachindex(CYCLE_STEPS) for d in eachindex(PLANT_DEVICES) for i in 1:2]
    names = td_ledger_columns()
    @test parse.(Float64, [row[name] for name in names]) == [moles; ledger.E; ledger.duration]
    @test all(j -> parse(Float64, row[names[j]]) === [moles; ledger.E; ledger.duration][j], eachindex(names))
    @test parse(Float64, row["residual_CO2_mol"]) === record.residual[1]
    @test parse(Float64, row["residual_N2_mol"]) === record.residual[2]
    @test td_identical(final_state, td_state(run.directory, k, "cycle_end", N))
    # Every saved point of the continued cycle, in order.
    labels = [row["label"] for row in td_rows(td_table(run.directory, "points.csv"), k)]
    @test [String(point.label) for point in record.points] == labels
    occurrences = Dict{String, Int}()
    @test all(record.points) do point
        label = String(point.label)
        occurrences[label] = get(occurrences, label, 0) + 1
        td_identical(point.state, td_state(run.directory, k, label, N; occurrence = occurrences[label]))
    end
    @test position == CyclePosition(k + 1, :press, 0.0)
end

@testset "TD5: the decision of a cycle is fixed before its adsorption starts: a feed that differs only from then on gives the same decision [plan Sec. 2.11 B3]" begin
    run = td_nominal_run()
    settings = td_settings(run.config)
    o, bounds = settings.p.operating, settings.bounds
    t_end = 2 * (o.t_press + bounds.t_ads_max + o.t_bd + o.t_evac)
    y_0 = o.y_feed
    tabled = (t::AbstractVector, y::AbstractVector, f::AbstractVector) -> function (parsed::AbstractDict)
        parsed["run"]["cycles"] = 2
        parsed["run"]["warmup_cycles"] = 0
        parsed["feed"] = Dict{String, Any}("kind" => "table", "t" => t, "y_feed" => y, "flow_factor" => f, "t_end" => t_end)
    end
    first_config = td_config(run.config, tabled([0.0], [y_0], [1.0]))
    first_run = td_main(first_config, mktempdir())
    # The feed changes at the start of cycle 2's adsorption (test inputs, not a design).
    ads_start = only(filter(row -> row["label"] == "ads_start", td_rows(td_table(first_run, "points.csv"), 2)))
    t_change = parse(Float64, ads_start["t_run_s"])
    second_config = td_config(run.config, tabled([0.0, t_change], [y_0, 1.2 * y_0], [1.0, 1.1]))
    second_run = td_main(second_config, mktempdir())
    first_decisions, second_decisions = td_table(first_run, "decisions.csv"), td_table(second_run, "decisions.csv")
    @test second_decisions.rows == first_decisions.rows
    # The decision the plant realised, not only the one written down.
    first_cycles_table, second_cycles_table = td_table(first_run, "cycles.csv"), td_table(second_run, "cycles.csv")
    for column in ("t_ads_realised_s", "t_ads_committed_s", "P_I_committed_Pa")
        @test second_cycles_table.column(column) == first_cycles_table.column(column)
    end
    # The premise: the feed of cycle 2 and its outcome differ, that of cycle 1 does not.
    first_cycles, second_cycles = td_table(first_run, "cycles.csv"), td_table(second_run, "cycles.csv")
    @test only(td_rows(first_cycles, 1)) == only(td_rows(second_cycles, 1))
    @test only(td_rows(first_cycles, 2))["y_feed_max"] != only(td_rows(second_cycles, 2))["y_feed_max"]
    @test only(td_rows(first_cycles, 2))["Pu"] != only(td_rows(second_cycles, 2))["Pu"]
end

@testset "TD10: per-cycle records close the balance within the bound, Re is the table's recovery, and inventories agree at consecutive cycle boundaries [plan Sec. 2.6; derivation INV-3 to INV-6]" begin
    run = td_nominal_run()
    cycles = td_table(run.directory, "cycles.csv")
    points = td_table(run.directory, "points.csv")
    names = td_ledger_columns()
    inventory = function (row::AbstractDict)
        value = (name::AbstractString) -> parse(Float64, row[name])
        return (; gas = (value("N_bed_CO2_gas_mol"), value("N_bed_N2_gas_mol")), adsorbed = (value("N_bed_CO2_adsorbed_mol"), value("N_bed_N2_adsorbed_mol")))
    end
    n_cycles = length(cycles.rows)
    @test n_cycles >= 2
    for k in 1:n_cycles
        row = only(td_rows(cycles, k))
        values = parse.(Float64, [row[name] for name in names])
        n = zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS))
        j = 0
        for s in eachindex(CYCLE_STEPS), d in eachindex(PLANT_DEVICES), i in 1:2
            n[i, d, s] = values[j += 1]
        end
        ledger = Ledger(n, values[(j + 1):(j + 4)], values[(j + 5):(j + 8)])
        rows = td_rows(points, k)
        start = inventory(only(filter(r -> r["label"] == "cycle_start", rows)))
        stop = inventory(only(filter(r -> r["label"] == "cycle_end", rows)))
        residual = balance_residual(ledger, start, stop)
        @test residual[1] === parse(Float64, row["residual_CO2_mol"])
        @test residual[2] === parse(Float64, row["residual_N2_mol"])
        bound = parse(Float64, row["bound_mol"])
        @test bound > 0
        @test abs(residual[1]) <= bound + TD_B_FP
        @test abs(residual[2]) <= bound + TD_B_FP
        CCAM = CO2CaptureAdsorptionModels
        Re = CCAM.recovery(
            parse(Float64, row["n_CO2_$(EXTRACT_DEVICE)_evac_mol"]), parse(Float64, row["n_CO2_$(FEED_DEVICE)_press_mol"]),
            parse(Float64, row["n_CO2_$(FEED_DEVICE)_ads_mol"]),
        )
        @test Re === parse(Float64, row["Re"])
        # Raffinate and blowdown gas are separate entries of the table.
        @test row["n_CO2_$(PRODUCT_DEVICE)_ads_mol"] != row["n_CO2_$(PRODUCT_DEVICE)_bd_mol"]
        if k < n_cycles
            stop_row = only(filter(r -> r["label"] == "cycle_end", rows))
            next_row = only(filter(r -> r["label"] == "cycle_start", td_rows(points, k + 1)))
            @test all(name -> stop_row[name] == next_row[name], ("N_bed_CO2_gas_mol", "N_bed_N2_gas_mol", "N_bed_CO2_adsorbed_mol", "N_bed_N2_adsorbed_mol", "T_mean_K", "T_w_mean_K", "t_run_s"))
            N = td_settings(run.config).ncells
            @test td_identical(td_state(run.directory, k, "cycle_end", N), td_state(run.directory, k + 1, "cycle_start", N))
        end
    end
end

@testset "beta3: cycles.csv beta: the stream-total formula on the row's own ledger columns, bit for bit [formal statement, Prediction model; plan question 27]" begin
    cycles = td_table(td_nominal_run().directory, "cycles.csv")
    @test "beta" in cycles.header
    @test length(cycles.rows) >= 2
    for k in 1:length(cycles.rows)
        row = only(td_rows(cycles, k))
        n_CO2 = (device, step) -> parse(Float64, row["n_CO2_$(device)_$(step)_mol"])
        # The order of operations of cycle_outcome, so that the two agree to the bit.
        n_fed = n_CO2(FEED_DEVICE, :press) + n_CO2(FEED_DEVICE, :ads)
        beta = (n_fed - n_CO2(EXTRACT_DEVICE, :evac) - n_CO2(PRODUCT_DEVICE, :ads) - n_CO2(PRODUCT_DEVICE, :bd)) / n_fed
        @test parse(Float64, row["beta"]) === beta
    end
end

@testset "TD11: an unknown key in any table, a missing entry or table, is refused, naming it, before a run directory is made [plan Sec. 8, default 6; smoke conventions]" begin
    sandbox = td_sandbox()
    base = TOML.parsefile(smoke_session_config(TD_SMOKE))
    settings = (config::AbstractDict) -> call_sandbox(sandbox, :mpc_training_settings, config)
    message = function (config::AbstractDict)
        try
            settings(config)
        catch caught
            caught isa ArgumentError || rethrow()
            return sprint(showerror, caught)
        end
        return nothing
    end
    @test settings(base) isa NamedTuple
    # The Newton variant: the [css] entries of css_cycle_smoke.toml and the Newton tolerance.
    css_smoke = TOML.parsefile(joinpath(TD_CONFIGS, "css_cycle_smoke.toml"))
    newton = deepcopy(base)
    newton["initial"]["route"] = "newton"
    newton["css"] = merge(
        css_smoke["css"],
        Dict("nonlinear_tolerance" => css_smoke["numerics"]["nonlinear_tolerance"], "keep_step_pattern" => css_smoke["numerics"]["keep_step_pattern"]),
    )
    @test settings(newton) isa NamedTuple
    for config in (base, newton)
        tables = sort!([name for (name, value) in config if value isa AbstractDict && name != "departures"])
        @test "css" in tables || config === base
        @testset "unknown entry in [$table]" for table in tables
            changed = deepcopy(config)
            changed[table]["unknown_entry"] = 1
            text = message(changed)
            @test text !== nothing && occursin("unknown_entry", text) && occursin(table, text)
        end
        @testset "missing $table.$key" for table in tables, key in sort!(collect(keys(config[table])))
            changed = deepcopy(config)
            delete!(changed[table], key)
            text = message(changed)
            @test text !== nothing && occursin(key, text)
        end
        @testset "missing [$table]" for table in tables
            changed = deepcopy(config)
            delete!(changed, table)
            text = message(changed)
            @test text !== nothing && occursin(table, text)
        end
    end
    unknown = deepcopy(base)
    unknown["unknown_table"] = Dict("x" => 1)
    @test (text = message(unknown); text !== nothing && occursin("unknown_table", text))
    with_css = deepcopy(base)
    with_css["css"] = deepcopy(newton["css"])
    @test (text = message(with_css); text !== nothing && occursin("css", text))
    departure = deepcopy(base)
    departure["departures"] = Dict("isotherm" => Dict("b_1" => Dict("CO2" => 1.1)))
    @test (text = message(departure); text !== nothing && occursin("b_1", text))
    # main refuses as well, and leaves the results root empty.
    @testset "main refuses $case" for (case, change) in (
            "an unknown entry" => (parsed::AbstractDict -> parsed["timing"]["unknown_entry"] = 1),
            "a missing entry" => (parsed::AbstractDict -> delete!(parsed["feed"], "kind")),
        )
        config = td_config(TD_SMOKE, change)
        root = mktempdir()
        refused = try
            td_main(config, root)
            false
        catch caught
            caught isa ArgumentError || rethrow()
            true
        end
        @test refused
        @test isempty(readdir(root))
    end
end

@testset "TD17: smoke run from the Newton steady state: converged, cycle change below tol in css.csv, warm-up cycles flagged [D010; plan Sec. 2.11, question 13 (a)]" begin
    css_smoke = TOML.parsefile(joinpath(TD_CONFIGS, "css_cycle_smoke.toml"))
    config = td_config(
        TD_SMOKE, function (parsed::AbstractDict)
            parsed["initial"]["route"] = "newton"
            parsed["css"] = merge(
                css_smoke["css"],
                Dict("nonlinear_tolerance" => css_smoke["numerics"]["nonlinear_tolerance"], "keep_step_pattern" => css_smoke["numerics"]["keep_step_pattern"]),
            )
            parsed["run"]["cycles"] = 2
            parsed["run"]["warmup_cycles"] = 1
        end,
    )
    root = mktempdir()
    directory = td_main(config, root)
    smoke_run_checks(directory, root, config)
    css = smoke_csv_table(joinpath(directory, "css.csv"))
    @test css.header == EB20_CSS_HEADER
    steady = [Dict(zip(css.header, row)) for row in css.rows if first(row) == "steady"]
    @test length(steady) == 1
    if length(steady) == 1
        @test only(steady)["converged"] == "true"
        @test parse(Float64, only(steady)["cycle_change"]) < css_smoke["css"]["tol"]
    end
    @test td_table(directory, "cycles.csv").column("warmup") == ["true", "false"]
    @test td_table(directory, "decisions.csv").column("warmup") == ["true", "false"]
    points = td_table(directory, "points.csv")
    @test points.column("warmup") == string.(parse.(Int, points.column("cycle")) .== 1)
    # The plant starts from the Newton state, not from the initial bed.
    settings = td_settings(config)
    start = td_state(directory, 1, "cycle_start", settings.ncells)
    @test !td_identical(start, initial_plant_state(call_sandbox(td_sandbox(), :training_model, settings)))
    @test all(file -> file in readdir(directory), ("css_performance.csv", "css_timing.csv", "css_step_end_profiles.csv", "css_bed_end_flows.csv"))
    td_output_checks(directory, config)
end

@testset "TD18: the generator passes the plant only positions it returned: every segment after the first starts at the position the previous one returned (===) [plan Sec. 11, 2026-12-09 (D011)]" begin
    run = td_nominal_run()
    pairs = run.pairs
    @test !isempty(pairs)
    @test first(first(pairs)) === CyclePosition(1, :press, 0.0)
    @test all(k -> pairs[k][1] === pairs[k - 1][2], 2:length(pairs))
    # Every cycle of the run is there; a segment returns a position in its own cycle, or the
    # start of the next; and, since the first blowdown segment fixes the cycle's decision
    # (PI40 as amended 2026-12-11), every position given after the start of blowdown carries
    # it, which a position rebuilt from the clock would not.
    cycles = sort!(unique(first(pair).cycle for pair in pairs))
    @test cycles == 1:td_settings(run.config).cycles
    @test all(((given, returned),) -> returned.cycle == given.cycle || returned === CyclePosition(given.cycle + 1, :press, 0.0), pairs)
    after_bd_start = (position::CyclePosition) -> position.step === :evac || (position.step === :bd && position.elapsed > 0)
    @test all(((given, returned),) -> after_bd_start(given) ? given.decision !== nothing : true, pairs)
    @test count(((given, returned),) -> given.step in (:bd, :evac), pairs) >= 2 * length(cycles)
end

@testset "TD19: a run restarted from a saved cycle-start state ([initial] route = \"state\") reproduces the source run's later cycles bit for bit, rows and states [plan Secs. 2.3, 2.12 (P4)]" begin
    run = td_restart_run()
    settings = td_settings(run.config)
    N, k0, n = settings.ncells, run.cycle, settings.cycles
    # The premises: a cycle with cycles before and after it, and a state that is not the first's.
    @test 1 < k0 < n
    @test settings.initial === :state
    @test !td_identical(td_state(run.source, k0, "cycle_start", N), td_state(run.source, 1, "cycle_start", N))
    files = readdir(run.directory)
    @testset "output $file present" for file in TD_OUTPUTS
        @test file in files
    end
    @test !("css.csv" in files)
    @test read(joinpath(run.directory, "config.toml")) == read(run.config)
    @test haskey(TOML.parsefile(joinpath(run.directory, "provenance.toml")), "end_time")
    restart = TOML.parsefile(joinpath(run.directory, "restart.toml"))
    @test restart["source_run"] == basename(run.source)
    @test restart["cycle"] == k0
    source_provenance = TOML.parsefile(joinpath(run.source, "provenance.toml"))
    @test restart["source_commit"] == source_provenance["commit"]
    @test restart["source_julia_jit_cpu_target"] == source_provenance["julia_jit_cpu_target"]
    # Every row of the cycles from k0 on, as text, and nothing else.
    @testset "$file" for file in ("cycles.csv", "points.csv", "decisions.csv", "measurements.csv", "feed.csv")
        restarted, source = td_table(run.directory, file), td_table(run.source, file)
        later = [row for row in source.rows if parse(Int, first(row)) >= k0]
        @test restarted.header == source.header
        @test !isempty(later)
        @test restarted.rows == later
    end
    @test td_table(run.directory, "timing.csv").column("cycle") == string.(k0:n)
    # Every saved state of those cycles, bit for bit.
    index, source_index = td_table(run.directory, "states_index.csv"), td_table(run.source, "states_index.csv")
    key = (row::AbstractVector) -> (row[1], row[2], row[3])
    @test key.(index.rows) == [key(row) for row in source_index.rows if parse(Int, first(row)) >= k0]
    for (cycle, point, label) in key.(index.rows)
        occurrence = count(row -> key(row)[1] == cycle && key(row)[3] == label && parse(Int, row[2]) <= parse(Int, point), index.rows)
        a = td_state(run.directory, parse(Int, cycle), label, N; occurrence)
        b = td_state(run.source, parse(Int, cycle), label, N; occurrence)
        @test td_identical(a, b)
    end
end

@testset "TD20: a run on Mocca's own layout ([layout] mode = \"mocca\") is one Mocca.simulate call per cycle from the saved cycle start and writes the cycles.csv columns of its interface twin [plan Secs. 2.3 (PI9), 2.12 (P6); D004]" begin
    runs = td_layout_runs()
    m, i = runs.mocca, runs.interface
    settings = td_settings(m.config)
    N, n, o = settings.ncells, settings.cycles, settings.p.operating
    @test settings.layout === :mocca
    @test td_settings(i.config).layout === :interface
    # The twin's config differs only by the [layout] table.
    @test delete!(TOML.parsefile(m.config), "layout") == TOML.parsefile(i.config)
    # smoke_run_checks without its premise that every CSV file has rows: on Mocca's layout
    # measurements.csv holds its header only.
    @test readdir(m.root) == [basename(m.directory)]
    @test read(joinpath(m.directory, "config.toml")) == read(m.config)
    @test haskey(TOML.parsefile(joinpath(m.directory, "provenance.toml")), "end_time")
    @testset "$file: finite numbers" for file in filter(f -> endswith(f, ".csv") && f != "measurements.csv", readdir(m.directory))
        numbers = smoke_csv_numbers(joinpath(m.directory, file))
        @test !isempty(numbers) && all(isfinite, numbers)
    end
    files = readdir(m.directory)
    @testset "output $file present" for file in TD_OUTPUTS
        @test file in files
    end
    cycles_m, cycles_i = td_table(m.directory, "cycles.csv"), td_table(i.directory, "cycles.csv")
    @test cycles_m.header == cycles_i.header
    @test cycles_m.column("cycle") == string.(1:n)
    @test cycles_m.column("warmup") == string.((1:n) .<= settings.warmup_cycles)
    # The nominal decision in both runs, with the design feed.
    for table in (cycles_m, cycles_i)
        @test all(==(string(o.t_ads)), table.column("t_ads_realised_s"))
        @test all(==(string(o.P_I)), table.column("P_I_committed_Pa"))
        @test all(==(string(o.y_feed)), table.column("y_feed_min"))
        @test all(==(string(o.y_feed)), table.column("y_feed_max"))
    end
    @test all(==(string(o.t_ads)), td_table(m.directory, "decisions.csv").column("t_ads_s"))
    timing = td_table(m.directory, "timing.csv")
    @test timing.column("segments") == fill("1", n)
    @test isempty(td_table(m.directory, "measurements.csv").rows)
    points = td_table(m.directory, "points.csv")
    for k in 1:n
        @test [row["label"] for row in td_rows(points, k)] == ["cycle_start", "ads_start", "ads_end", "bd_end", "cycle_end"]
    end
    @test length(td_table(m.directory, "states_index.csv").rows) == length(points.rows)

    # Each cycle against Mocca.simulate of the plant's process from the same saved state, on
    # Mocca's own layout: the end state bit for bit (two fresh simulators on one call give
    # the same result, plan Sec. 2.1 item 10), the ministeps, and the cycle's outcome from the
    # experiment layer's cycle_performance (Eqs. (60), (61), (70)).
    model = call_sandbox(td_sandbox(), :training_model, settings)
    header = sandbox_global(td_sandbox(), :PERFORMANCE_HEADER)
    for k in 1:n
        start = td_state(m.directory, k, "cycle_start", N)
        result = Mocca.simulate(model.process; state0 = set_state(model, start), settings.numerics.nonlinear_tolerance)
        @test td_identical(get_state(model, result.states[end]), td_state(m.directory, k, "cycle_end", N))
        @test only(td_rows(timing, k))["ministeps"] == string(length(result.timesteps))
        performance = call_sandbox(td_sandbox(), :cycle_performance, result, model.process, settings.p, N)
        value = (name::AbstractString) -> performance[findfirst(==(name), header)]
        row = only(td_rows(cycles_m, k))
        # The ledger sums the hook's exact ministep lengths, cycle_performance Mocca's lengths
        # as differences of a running sum of about 10² s (plan Sec. 11, finding (1)): a few ulp
        # of the clock against ministeps of at least first_dt = 0.05 s, relative 1e-12 at most
        # per step; another step layout differs at the time-discretisation level.
        @test isapprox(parse(Float64, row["Pu"]), value("purity"); rtol = 1.0e-10)
        @test isapprox(parse(Float64, row["Re"]), value("recovery"); rtol = 1.0e-10)
        @test isapprox(cycle_outcome(td_row_ledger(row), settings.p).E_T, value("E_T_J_per_kg"); rtol = 1.0e-10)
    end
    # The interface's layout is another discretisation in time: its cycles differ.
    @test cycles_m.column("Pu") != cycles_i.column("Pu")
end

@testset "Step times within min_gap after a step-grid point are refused, naming the step, before a run directory is made [D012; plan Sec. 2.4, rule 5]" begin
    sandbox = td_sandbox()
    base = TOML.parsefile(smoke_session_config(TD_SMOKE))
    message = function (config::AbstractDict)
        try
            call_sandbox(sandbox, :mpc_training_settings, config)
        catch caught
            caught isa ArgumentError || rethrow()
            return sprint(showerror, caught)
        end
        return nothing
    end
    departure = (name::AbstractString, factor::Real) ->
    (parsed::AbstractDict) -> parsed["departures"] = Dict{String, Any}("operating" => Dict{String, Any}(name => factor))
    changed = function (name::AbstractString, factor::Real)
        config = deepcopy(base)
        departure(name, factor)(config)
        return config
    end
    @test message(base) === nothing
    # Test inputs: each fixed step time of the base case (t_press 15 s, t_bd 30 s, t_evac
    # 40 s, whole seconds on the smoke grid of max_dt = 1 s) times 1 + 2^-12, which puts it
    # 15/4096, 30/4096 and 40/4096 s after a grid point, all below min_gap = 2^-6 s.
    @testset "[departures] operating.$name = 1 + 2^-12" for name in ("t_press", "t_bd", "t_evac")
        text = message(changed(name, 1 + 2.0^-12))
        @test text !== nothing && occursin("$name = ", text) && occursin("min_gap", text)
        root = mktempdir()
        @test td_refusal(td_config(TD_SMOKE, departure(name, 1 + 2.0^-12)), root) !== nothing
        @test isempty(readdir(root))
    end
    # Step times that pass: on the grid (t_evac × 0.5 = 20 s), and off it but at least
    # min_gap after the grid point before it (t_bd × 1.01, about 0.3 s after 30 s).
    @test message(changed("t_evac", 0.5)) === nothing
    @test message(changed("t_bd", 1.01)) === nothing
end

@testset "TD21: restart and Mocca-layout configs that cannot do what they claim are refused, naming the entry, before a run directory is made [plan Secs. 2.3, 2.12]" begin
    source = td_nominal_run()
    settings = (config::AbstractString) -> td_settings(config)
    # main's refusals, each leaving the results root as it was.
    refused = function (config::AbstractString, root::AbstractString, words::AbstractString...)
        before = readdir(root)
        text = td_refusal(config, root)
        @test text !== nothing && all(word -> occursin(word, text), words)
        @test readdir(root) == before
    end
    with_source = (copies::Integer) -> begin
        root = mktempdir()
        for c in 1:copies
            cp(source.directory, joinpath(root, basename(source.directory) * (c == 1 ? "" : "_copy$c")))
        end
        root
    end
    @testset "restart: no complete run of the source config in the results root" begin
        refused(td_restart_config(source.config, 2), mktempdir(), "source_config")
    end
    @testset "restart: two runs of the source config" begin
        refused(td_restart_config(source.config, 2), with_source(2), "source_config")
    end
    @testset "restart: a config that differs from the source's outside [initial]" begin
        refused(td_restart_config(source.config, 2; change = parsed -> parsed["seed"] += 1), with_source(1), "seed")
    end
    @testset "restart: source_config not a file" begin
        missing_file = joinpath(mktempdir(), "none.toml")
        refused(td_restart_config(source.config, 2; change = parsed -> parsed["initial"]["source_config"] = missing_file), with_source(1), "source_config")
    end
    # Copies of the source run whose provenance names another commit, CPU model or CPU target
    # of the code compiled at run time (fabricated: a second pilot at an older commit, or runs
    # copied back from the cluster).
    foreign = function (root::AbstractString, suffix::AbstractString, key::AbstractString, value::Any)
        directory = joinpath(root, basename(source.directory) * suffix)
        cp(source.directory, directory)
        provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
        @test get(provenance, key, nothing) != value
        value === nothing ? delete!(provenance, key) : (provenance[key] = value)
        open(io -> TOML.print(io, provenance), joinpath(directory, "provenance.toml"), "w")
        return directory
    end
    source_dirty = TOML.parsefile(joinpath(source.directory, "provenance.toml"))["dirty"]
    # The restart key (restart_key): commit, tree state, Julia version, CPU model, the -C
    # target and the package images' target (JULIA_CPU_TARGET); a record without the -C
    # target (runs before it was recorded) matches nothing.
    others = (
        ("_other_commit", "commit", "0"^40), ("_other_cpu", "cpu_model", "another CPU"),
        ("_other_target", "julia_jit_cpu_target", "another-target"), ("_no_target", "julia_jit_cpu_target", nothing),
        ("_other_julia", "julia_version", "0.0.1"), ("_other_images", "julia_cpu_target", "another-image-target"),
        ("_other_tree", "dirty", !source_dirty),
    )
    restart_config = td_restart_config(source.config, 2)
    restart_source = (root::AbstractString) -> call_sandbox(
        td_sandbox(), :restart_source, TOML.parsefile(restart_config), settings(restart_config), root, pkgdir(CO2CaptureAdsorptionModels),
    )
    @testset "restart: the one source run at this commit, CPU model and CPU target is taken among runs from elsewhere" begin
        root = with_source(1)
        for (suffix, key, value) in others
            foreign(root, suffix, key, value)
        end
        @test length(readdir(root)) == 1 + length(others)
        @test restart_source(root).run == basename(source.directory)
    end
    # A cluster task lands on any node of the type: a source run made on another host, with the
    # same commit, CPU model and CPU target, is the source (plan Sec. 2.12, P4).
    @testset "restart: a source run on another host is taken" begin
        root = mktempdir()
        foreign(root, "_other_host", "hostname", "another-host")
        @test restart_source(root).run == basename(source.directory) * "_other_host"
    end
    @testset "restart: the source and a matching run on another host are two sources, refused" begin
        root = with_source(1)
        foreign(root, "_other_host", "hostname", "another-host")
        refused(restart_config, root, "source_config")
    end
    @testset "restart: only runs from elsewhere ($suffix)" for (suffix, key, value) in others
        root = mktempdir()
        foreign(root, suffix, key, value)
        refused(restart_config, root, "source_config")
    end
    message = function (config::AbstractString)
        try
            settings(config)
        catch caught
            caught isa ArgumentError || rethrow()
            return sprint(showerror, caught)
        end
        return nothing
    end
    @testset "settings refuse $case" for (case, change, word) in (
            ("cycle 0", parsed -> parsed["initial"]["cycle"] = 0, "cycle"),
            ("a cycle after the last", parsed -> parsed["initial"]["cycle"] = parsed["run"]["cycles"] + 1, "cycle"),
            ("[css] with route state", parsed -> parsed["css"] = Dict{String, Any}("method" => "newton"), "css"),
            ("no source_config", parsed -> delete!(parsed["initial"], "source_config"), "source_config"),
            ("an unknown [initial] entry", parsed -> parsed["initial"]["unknown_entry"] = 1, "unknown_entry"),
        )
        text = message(td_restart_config(source.config, 2; change))
        @test text !== nothing && occursin(word, text)
    end
    mocca = (change::Function) -> td_config(
        TD_SMOKE, function (parsed::AbstractDict)
            td_nominal_constant!(parsed)
            parsed["layout"] = Dict{String, Any}("mode" => "mocca")
            change(parsed)
        end,
    )
    @testset "mocca layout refuses $case" for (case, change, word) in (
            ("an excited policy", parsed -> parsed["excitation"] = TOML.parsefile(TD_SMOKE)["excitation"], "excitation"),
            ("a parametric feed", parsed -> parsed["feed"] = TOML.parsefile(TD_SMOKE)["feed"], "feed"),
            (
                "a table feed",
                parsed -> parsed["feed"] = Dict{String, Any}("kind" => "table", "t" => [0.0], "y_feed" => [0.15], "flow_factor" => [1.0], "t_end" => 1000.0),
                "feed",
            ),
            ("a reused simulator", parsed -> parsed["numerics"]["simulator"] = "reused", "simulator"),
            ("a restart", parsed -> parsed["initial"] = Dict{String, Any}("route" => "state", "source_config" => source.config, "cycle" => 2), "route"),
        )
        refused(mocca(change), mktempdir(), "mocca", word)
    end
    @testset "refused: $case" for (case, change, word) in (
            ("an unknown [layout] mode", parsed -> parsed["layout"]["mode"] = "segmented", "mode"),
            ("an unknown [layout] entry", parsed -> parsed["layout"]["unknown_entry"] = 1, "unknown_entry"),
            ("a policy other than nominal", parsed -> parsed["excitation"]["policy"] = "space_filling", "policy"),
            ("[excitation] policy with other entries", parsed -> parsed["excitation"]["K_baseline"] = 1.0, "K_baseline"),
        )
        refused(mocca(change), mktempdir(), word)
    end
    # The nominal policy and constant feed run on the interface's layout too (the twin).
    @test settings(td_config(TD_SMOKE, td_nominal_constant!)).layout === :interface
end
