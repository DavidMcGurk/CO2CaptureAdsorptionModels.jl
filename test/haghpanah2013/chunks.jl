# Test PF9 of docs/plans/haghpanah2013-reproduction-a2b-performance.md: the breakthrough
# run in chunks through Mocca.simulate_process (W5, decision 4), on the shared N = 10,
# 200 s breakthrough fixture, and the chunked breakthrough smoke run of smoke.jl
# (breakthrough_chunked_smoke.toml). Nothing is written.
#
# Interface this file fixes, where the plan names none: experiments/breakthrough.jl
# defines `simulate_chunks(process::Mocca.Process, chunk_duration::Real,
# on_chunk::Function; nonlinear_tolerance::Real, simulate::Function =
# Mocca.simulate_process)`. It cuts `Mocca.cycle_schedule(process)` as W5 states, calls
# `simulate(state0, model, dt, parameters, forces; output_substates = true, info_level =
# -1, nonlinear_tolerance)` per chunk, from `Mocca.restart_state` of the last state, and
# after each complete chunk calls `on_chunk(chunk)` with a NamedTuple holding at least
# `index`, `report_steps` (the chunk's report-step lengths, s), `states` and `timesteps`.
# `simulate` is the test seam for the completeness check and for the W10 profiling hook
# (`profiling_hook` and `primary_differences`, from restart.jl).
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using TOML

@isdefined(haghpanah2013_fixtures) || include("fixtures.jl")
# PF9 reads the smoke runs that smoke.jl's test sets keep in SMOKE_RUNS: run on its own,
# this file needs smoke.jl included first (test/groups.jl, FAST_GROUP_ORDER).
@isdefined(expected_chunk_ranges) || include("smoke_helpers.jl")
@isdefined(primary_differences) || include("restart_helpers.jl")
@isdefined(call_sandbox) || include("../sandbox.jl")

"""
    breakthrough_sandbox() -> Module

A fresh module with `experiments/breakthrough.jl` included, which includes
`experiments/common/haghpanah2013.jl`.
"""
function breakthrough_sandbox()
    sandbox = Module(gensym(:breakthrough))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "breakthrough.jl"))
    return sandbox
end

# Four chunks of the 200 s fixture, as in breakthrough_chunked_smoke.toml (plan PF9).
const PF9_CHUNK_DURATION = 50.0

@testset "PF9: breakthrough in 4 chunks through simulate_process against the single fixture call [A2b W5; decision 4, amended 2026-12-02]" begin
    (; p, bt_process, bt_result) = haghpanah2013_fixtures()
    sandbox = breakthrough_sandbox()
    simulate_chunks = sandbox_global(sandbox, :simulate_chunks)
    profile = profile_sandbox()
    hook_for = rows -> call_sandbox(profile, :profiling_hook, rows)
    forces, dt = Mocca.cycle_schedule(bt_process)
    ranges = expected_chunk_ranges(dt, PF9_CHUNK_DURATION)
    @test length(ranges) == 4
    # The single call as the fixture makes it, and each chunk, with the W10 profiling hook
    # (PF10), which records every ministep report: one row list per call.
    single_rows = NamedTuple[]
    single = Mocca.simulate(bt_process; post_ministep_hook = hook_for(single_rows))
    chunk_rows = Vector{NamedTuple}[]
    hooked = function (state0, model, chunk_dt, parameters, chunk_forces; kwargs...)
        rows = NamedTuple[]
        push!(chunk_rows, rows)
        return Mocca.simulate_process(
            state0, model, chunk_dt, parameters, chunk_forces; post_ministep_hook = hook_for(rows), kwargs...,
        )
    end
    chunks = NamedTuple[]
    Base.invokelatest(
        simulate_chunks, bt_process, PF9_CHUNK_DURATION, chunk -> push!(chunks, chunk);
        nonlinear_tolerance = MOCCA_DEFAULT_NONLINEAR_TOLERANCE, simulate = hooked,
    )
    @test length(chunk_rows) == length(chunks) == length(ranges)

    # (a) The report steps are those of the single call, cut where W5 states: exact, by
    # construction.
    @test [chunk.index for chunk in chunks] == collect(eachindex(ranges))
    @test [chunk.report_steps for chunk in chunks] == [dt[range] for range in ranges]
    @test reduce(vcat, (chunk.report_steps for chunk in chunks); init = Float64[]) == dt

    # (b) The lengths of the ministeps Jutul took, from its ministep reports, agree
    # exactly, unless a chunk's call takes another first ministep than the single call at
    # that report step (restart_changes_first_ministep, from restart.jl; Sec. 2, Restart):
    # for a first report step dT up to Mocca's initial_dt of 1 s, when the ministep before
    # it is shorter than dT/10; for a longer dT, unless both settle to the same step. That
    # case is recorded, not asserted. The lengths Mocca returns are diff of cumulative times
    # (Jutul utils.jl:800-802) and carry their rounding, so of those only the count is
    # compared (question 4, amended 2026-12-02).
    taken = rows -> [row.dt for row in rows if row.success]
    dt_single = taken(single_rows)
    dt_chunks = taken.(chunk_rows)
    @test length.(dt_chunks) == [length(chunk.timesteps) for chunk in chunks]
    short = [k for k in 2:length(dt_chunks) if restart_changes_first_ministep(dt_chunks[k - 1][end], first(chunks[k].report_steps))]
    if isempty(short)
        @test reduce(vcat, dt_chunks; init = Float64[]) == dt_single
    else
        @info "PF9 (b), (c): chunks whose call takes another first ministep; ministeps and Newton iterations not compared" chunks = short last_ministeps_s = [dt_chunks[k - 1][end] for k in short] first_report_steps_s = [first(chunks[k].report_steps) for k in short]
    end

    # (c) Asserted: the Newton iterations of every ministep report agree exactly. Reported,
    # no threshold (question 4, amended 2026-12-02): each chunk starts from the primary
    # variables of the last state only (Mocca.restart_state), so the states may differ;
    # the largest difference in each primary variable over all states (in its unit and
    # relative to its scale, as PF7 (c)).
    newton = rows -> [row.newton_iterations for row in rows]
    if isempty(short)
        @test reduce(vcat, newton.(chunk_rows); init = Int[]) == newton(single_rows)
    end
    states = reduce(vcat, (collect(Any, chunk.states) for chunk in chunks); init = Any[])
    @test length(states) == length(single.states)
    compared = length(states) == length(single.states) ? collect(zip(single.states, states)) :
        [(single.states[end], states[end])]
    q_sat = p.column.ρ_s .* (collect(p.isotherm.q_sb) .+ collect(p.isotherm.q_sd))
    per_state = [primary_differences(bt_process, a, b, q_sat) for (a, b) in compared]
    for (j, d) in enumerate(first(per_state))
        absolute = maximum(differences[j].absolute for differences in per_state)
        relative = maximum(differences[j].relative for differences in per_state)
        @info "PF9 (c): largest difference over the states, chunks against one call" d.unit d.variable absolute relative states_compared = length(compared)
    end

    # (d) The chunked smoke run writes one exit.csv row per ministep of the single call.
    # Reported, no threshold: the largest difference in each column against the single
    # call's exit columns.
    @test haskey(SMOKE_RUNS, "breakthrough_chunked")
    directory = get(SMOKE_RUNS, "breakthrough_chunked", mktempdir())
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    # The premise: the smoke run was chunked, as its config asks (W5, PF5).
    @test get(config["numerics"], "chunk_duration", nothing) == PF9_CHUNK_DURATION
    @test config["numerics"]["duration"] == HAGHPANAH2013_NUMERICS.bt_duration
    timing_path = joinpath(directory, "timing.csv")
    @test isfile(timing_path) && length(smoke_csv_table(timing_path).rows) == length(ranges)
    header = ["t_s", "y_CO2", "y_N2", "T_K", "P_Pa", "F_mol_s", "v_over_v0"]
    columns = call_sandbox(sandbox, :exit_columns, bt_result, bt_process, p)
    exit_path = joinpath(directory, "exit.csv")
    table = isfile(exit_path) ? smoke_csv_table(exit_path) : (; header = String[], rows = Vector{String}[])
    @test table.header == header
    @test length(table.rows) == length(dt_single) == length(first(columns))
    if table.header == header && length(table.rows) == length(first(columns))
        for (j, name) in enumerate(header)
            written = [parse(Float64, row[j]) for row in table.rows]
            absolute = maximum(abs, written .- columns[j])
            scale = maximum(abs, columns[j])
            @info "PF9 (d): largest difference in exit.csv, chunked smoke run against one call" name absolute relative = absolute / scale scale
        end
    end

    # (e) A chunk that stops short of its report steps throws the script's own
    # IncompleteChunk, not a Mocca type (decision (b) of 2026-12-02), naming both sums in
    # s, before anything of it is passed on.
    calls = Ref(0)
    stopped = (state0, model, chunk_dt, parameters, chunk_forces; kwargs...) -> (Any[state0], [sum(chunk_dt) / 2])
    message = try
        Base.invokelatest(
            simulate_chunks, bt_process, PF9_CHUNK_DURATION, chunk -> (calls[] += 1);
            nonlinear_tolerance = MOCCA_DEFAULT_NONLINEAR_TOLERANCE, simulate = stopped,
        )
        nothing
    catch caught
        caught isa sandbox_global(sandbox, :IncompleteChunk) ? sprint(showerror, caught) : rethrow()
    end
    @test message !== nothing
    reached, requested = sum(dt[first(ranges)]) / 2, sum(dt[first(ranges)])
    @test message !== nothing && occursin(string(reached), message) && occursin(string(requested), message)
    @test calls[] == 0
end

@testset "PF9 (f): a breakthrough of one chunk writes exactly the end times of device_record as exit.csv t_s, as before A2b [A2b W5; plan Scope]" begin
    (; p, bt_process, bt_result) = haghpanah2013_fixtures()
    sandbox = breakthrough_sandbox()
    # device_record's end times are cumsum of the step lengths (src/haghpanah2013/records.jl).
    t = device_record(bt_result, bt_process, PRODUCT_DEVICE).t
    @test first(call_sandbox(sandbox, :exit_columns, bt_result, bt_process, p)) == t
    # The single-chunk smoke run (chunk_duration = duration, S1) makes the fixture's call
    # through simulate_process with Mocca.simulate's settings; its t_s, as written, are the
    # same Float64 values, exact.
    @test haskey(SMOKE_RUNS, "breakthrough")
    directory = get(SMOKE_RUNS, "breakthrough", mktempdir())
    numerics = TOML.parsefile(joinpath(directory, "config.toml"))["numerics"]
    @test numerics["chunk_duration"] == numerics["duration"] == HAGHPANAH2013_NUMERICS.bt_duration
    exit_path = joinpath(directory, "exit.csv")
    @test isfile(exit_path)
    written = isfile(exit_path) ? smoke_csv_values(smoke_csv_table(exit_path), "t_s", Float64) : Float64[]
    @test written == t
end
