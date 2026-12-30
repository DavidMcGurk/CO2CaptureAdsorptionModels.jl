# Test CL52 of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (W39, PR C): the decision-timing
# report experiments/decision_timing_report.jl on fabricated launcher batches (batch.toml and
# member runs of experiments/closed_loop.jl written by hand, `w21c_batch`), the snapshot tool
# tools/decision_timing_snapshot.jl on the report's file, and tools/closed_loop_configs.jl on
# hand January snapshots (`w21c_snapshot`). Every expected value is written out here from the
# hand inputs by Sec. 2.1's formulas (D_k, D^(10)_k, R_k, T1, T2, the bounds, the choice rule,
# t_solve_measured_s) and question 13's fit; never read from the report. Everything is
# written under mktempdir(); nothing in the repository changes.
#
# Interfaces used, as fixed in Sec. 3, "W21c interfaces (for the tests, 2026-12-25)", W39:
# `main(config_path)` with RESULTS_ROOT, configurations.csv, decision_times.csv,
# throughput.csv, bounds.csv and t_solve.toml. Where that text leaves a detail open, these
# tests assume (stated in the hand-back of the test list):
# - configurations.csv rows are found by `search` and `workers`; decision_times.csv and
#   throughput.csv rows by `member` (the member's stem or launcher label), run `cycle` and
#   `point`;
# - `[delay_model]` holds the coefficients under DelayModel's field names (c_0, c_r, c_c,
#   c_N), c_0 already raised, and the raise as c_0_raise_s;
# - bounds.csv is read only for a row naming the search with a field equal to the bound;
# - t_GP from a gp_timing run: per output (Pu, Re, beta), the largest `max_s` at `w` equal to
#   the configuration's worker count, summed over the outputs, labelled "M1" and "GP time
#   without contention" (item 4 of "Not as approved, or open", accepted 2026-12-25);
# - a 10 s throughput row of a cycle end is the row with that call's 10 s span.
# Parts of CL52 that need the UKF's `update_schedule` (the UKF member of (a), n_U and t_U in
# (c) and (m), the k·Δs = 4 s carry of (m), the "UKF counted" path of (h)) come with the
# follow-up commit of Sec. 6, row 11a (item 3), at the end of this file with row 11a's new
# cases (t)-(x) (Sec. 3, Row 11a); the cases before them have no UKF member and no `[ukf]`,
# the "UKF not counted" path. n_U is written out by UF19's counting rule (filter plan,
# Update cadence): over a call's samples (the multiples of Δs in each step's span) in cycle
# order, the count carried across calls and cycles, an update when the count reaches k or at
# the decision point of a call ending in adsorption, each update resetting the count.
using CO2CaptureAdsorptionModels
using LinearAlgebra: cond, norm
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(w21c_batch) || include("w21c_helpers.jl")

if !@isdefined(DTR_SCRIPT)
    const DTR_ROOT = pkgdir(CO2CaptureAdsorptionModels)
    const DTR_SCRIPT = joinpath(DTR_ROOT, "experiments", "decision_timing_report.jl")
    const DTR_LOOP_SCRIPT = joinpath(DTR_ROOT, "experiments", "closed_loop.jl")
    const DTR_SNAPSHOT_TOOL = joinpath(DTR_ROOT, "tools", "decision_timing_snapshot.jl")
    const DTR_CONFIGS_TOOL = joinpath(DTR_ROOT, "tools", "closed_loop_configs.jl")
    # The batch's base (W38: phase B's r3 config: plant, feed, mismatch, seed).
    const DTR_BASE = joinpath(DTR_ROOT, "experiments", "configs", "closed_loop", "phase_b", "closed_loop_phase_b_r3.toml")
    const DTR_DESIGN_B = joinpath(DTR_ROOT, "tools", "closed_loop_design_phase_b.toml")
    # t_solve_launch (s), as Sec. 2.1 cites it.
    const DTR_T_SOLVE_LAUNCH = TOML.parsefile(joinpath(DTR_ROOT, "tools", "closed_loop_t_solve.toml"))["timing"]["t_solve_launch_s"]
    # Every fabricated member: 1 warm-up and 3 timed cycles (run cycles 2-4); timed cycles 1
    # and 3 fitted, 2 held out (the row's (i)).
    const DTR_CYCLES, DTR_WARMUP = 4, 1
    # Step times of every fabricated cycle (s): start, t_press, t_bd, t_evac. T2's bound is
    # t_press + start = 40 s, and a cycle's first decision spans t_press + start = 40 s.
    const DTR_START, DTR_T_PRESS, DTR_T_BD, DTR_T_EVAC = 20.0, 20.0, 15.0, 20.0
    # The current search at block 4 (phase B's budget 20, question 12 (a)) and the variant of
    # question 14 (a). `taus` are a cycle's decision points (s), `blocks` the candidates per
    # block at each point (the same in every member of a search, so CL12 holds), `t_ads` the
    # realised adsorption time (s).
    const DTR_CURRENT = (;
        name = "current_b4", block_size = 4, max_evaluations = 20, direction_type = "ORTHO N+1 QUAD",
        extra = Dict{String, Any}(), taus = [20.0, 25.0, 30.0], blocks = [[4, 1], [1, 1, 2], [1]], t_ads = 37.5,
    )
    const DTR_VARIANT = (;
        name = "variant_b10", block_size = 10, max_evaluations = 40, direction_type = "ORTHO 2N",
        extra = Dict{String, Any}("MEGA_SEARCH_POLL" => true, "TRIAL_POINT_MAX_ADD_UP" => 10, "MAX_BLOCK_EVAL" => 6),
        taus = [20.0, 25.0, 30.0], blocks = [[10, 6], [10], [4]], t_ads = 37.5,
    )
    # t_GP (s) per worker count from the fabricated M1 gp_timing run (`dtr_gp_run`): the sum
    # over Pu, Re and beta of the largest max_s at that w.
    const DTR_T_GP = Dict(1 => 0.125, 2 => 0.125, 10 => 0.25)
    const DTR_CSV = [
        "decisions.csv" => :DECISION_COLUMNS, "candidates.csv" => :CANDIDATE_COLUMNS, "cycles.csv" => :CYCLE_COLUMNS,
        "estimates.csv" => :ESTIMATE_COLUMNS, "decision_timing.csv" => :DECISION_TIMING_COLUMNS,
        "cycle_end_timing.csv" => :CYCLE_END_TIMING_COLUMNS, "block_timing.csv" => :BLOCK_TIMING_COLUMNS,
        "timing.csv" => :CYCLE_TIMING_COLUMNS,
    ]
    # Every key t_solve.toml always holds (Sec. 3, W39).
    const DTR_ALWAYS = [
        "kind", "mode", "batch", "target_s", "margin_s", "fallback_target_s", "fallback_margin_s", "t_solve_launch_s",
        "t_solve_measured_s", "cl12", "fallback_evaluated", "labels", "delay_model_admissible", "delay_model_status",
        "configurations",
    ]
    const DTR_CACHE = Dict{String, Any}()
end

"""
    dtr_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws; an empty string if it throws nothing.
"""
function dtr_refusal(f::Function)
    try
        f()
    catch exception
        exception isa ArgumentError && return exception.msg
        rethrow()
    end
    return ""
end

"""
    dtr_model(; c_0::Real, c_r::Real, c_N::Real, offsets::AbstractDict = Dict{Tuple{Int, Int}, Float64}()) -> Function

`(cycle, point, R, span) -> (; input, estimate, search)` (s) with y = input + estimate +
search = c_0 + c_r R + c_N span + the hand offset of (cycle, point) (0 if none): question
13's form (a) without its GP term. input = c_N span / 4, estimate = c_N span / 2, search
the rest; with dyadic arguments every value is exact.
"""
function dtr_model(; c_0::Real, c_r::Real, c_N::Real, offsets::AbstractDict = Dict{Tuple{Int, Int}, Float64}())
    return function (cycle::Integer, point::Integer, R::Integer, span::Real)
        input, estimate = c_N * span / 4, c_N * span / 2
        return (; input, estimate, search = c_0 + c_r * R + c_N * span / 4 + get(offsets, (cycle, point), 0.0))
    end
end

"""
    dtr_with(times::Function, changes::AbstractDict) -> Function

`times` with the entries of `changes[(cycle, point)]` (a NamedTuple of input, estimate or
search, s) in place of its own at that call.
"""
function dtr_with(times::Function, changes::AbstractDict)
    return (cycle::Integer, point::Integer, R::Integer, span::Real) ->
    merge(times(cycle, point, R, span), get(changes, (cycle, point), NamedTuple()))
end

"""
    dtr_run_config(search::NamedTuple, workers::Integer; t_solve::Real, controller_max_dt::Real) -> Dict{String, Any}

A member config: phase B's r3 config with NoCorrection, 1 warm-up and 4 cycles, fine =
coarse = t_solve (s), the search's `[controller.search]` (and its `extra`), `workers`
workers and Julia threads, BLAS threads 1, and the controller's max_dt (s). Members of one
search differ only in `[controller] workers` and `[execution] julia_threads`.
"""
function dtr_run_config(search::NamedTuple, workers::Integer; t_solve::Real, controller_max_dt::Real)
    config = TOML.parsefile(DTR_BASE)
    config["estimator"] = Dict{String, Any}("kind" => "no_correction")
    config["run"] = Dict{String, Any}("cycles" => DTR_CYCLES, "warmup_cycles" => DTR_WARMUP, "states_cycles_per_file" => DTR_CYCLES)
    for key in ("fine", "coarse", "t_solve")
        config["timing"][key] = t_solve
    end
    config["controller"]["workers"] = workers
    config["controller"]["numerics"]["max_dt"] = controller_max_dt
    table = Dict{String, Any}(
        "max_evaluations" => search.max_evaluations, "initial_frame_size" => [0.5, 0.5], "min_mesh_size" => [0.01, 0.01],
        "direction_type" => search.direction_type, "block_size" => search.block_size,
    )
    isempty(search.extra) || (table["extra"] = deepcopy(search.extra))
    config["controller"]["search"] = table
    config["execution"] = Dict{String, Any}("julia_threads" => workers, "blas_threads" => 1)
    return config
end

"""
    dtr_member(search::NamedTuple, workers::Integer; times::Function, t_solve::Real = 5.0, controller_max_dt::Real = 1.0, cycle_end::Function = (c::Integer) -> (0.5, 1.0), slowest::Function = (c::Integer, p::Integer, b::Integer) -> 0.25, wall::Union{Nothing, Function} = nothing, loads::Function = (c::Integer) -> (0.5, 0.5), t_bd::Real = DTR_T_BD, t_evac::Real = DTR_T_EVAC) -> NamedTuple

The hand outputs of one closed-loop member of `search` at `workers` workers, for
`w21c_batch`: `label`, `config`, `tables` (file => (header, rows), the headers the
script's column constants), and `stem`, `search`, `workers`, `hand` ((cycle, point) =>
(; input, estimate, search, R, span, blocks)). Per decision point p at tau: the blocks of
`search` (R = sum of cld(m_b, workers), Sec. 2.1), the span t_press + start for the first
and tau - previous tau for later ones, the times `times(cycle, p, R, span)` (s); per block
its slowest candidate `slowest(cycle, p, b)` and wall time `wall(cycle, p, b, m_b)`
(default cld(m_b, workers) times the slowest); per cycle end the input and estimate times
`cycle_end(cycle)` (s) over the span t_ads - last tau + t_bd + t_evac (s, `DTR_T_BD` and
`DTR_T_EVAC` unless given); per cycle the 1-minute loads `loads(cycle)` at its start and end. Decisions, candidates, cycles and
estimates depend on the search only, so they are equal byte for byte across worker counts.
"""
function dtr_member(
        search::NamedTuple, workers::Integer; times::Function, t_solve::Real = 5.0, controller_max_dt::Real = 1.0,
        cycle_end::Function = (c::Integer) -> (0.5, 1.0), slowest::Function = (c::Integer, p::Integer, b::Integer) -> 0.25,
        wall::Union{Nothing, Function} = nothing, loads::Function = (c::Integer) -> (0.5, 0.5), t_bd::Real = DTR_T_BD,
        t_evac::Real = DTR_T_EVAC,
    )
    stem = "w21c_$(search.name)_w$workers"
    rows = Dict(file => Dict{String, Any}[] for (file, _) in DTR_CSV)
    hand = Dict{Tuple{Int, Int}, NamedTuple}()
    last_tau = last(search.taus)
    for c in 1:DTR_CYCLES
        warmup = c <= DTR_WARMUP
        push!(
            rows["cycles.csv"], Dict{String, Any}(
                "cycle" => c, "warmup" => warmup, "t_run_start_s" => 200.0 * (c - 1), "t_run_end_s" => 200.0 * c,
                "t_ads_s" => search.t_ads, "P_I_Pa" => 20000.0, "source" => 1, "upper_bound" => false, "merged" => false,
                "Pu" => 0.9375, "Re" => 0.75, "beta" => 0.0625, "Re_omega" => 0.75 + 0.7 * 0.0625, "residual_CO2_mol" => 0.0,
                "residual_N2_mol" => 0.0, "bound_mol" => 2.0^-20, "duration_press_s" => DTR_T_PRESS,
                "duration_ads_s" => search.t_ads, "duration_bd_s" => t_bd, "duration_evac_s" => t_evac,
                "y_feed_mean" => 0.125, "y_feed_min" => 0.125, "y_feed_max" => 0.125, "v_feed_mean_m_s" => 0.5,
                "v_feed_min_m_s" => 0.5, "v_feed_max_m_s" => 0.5,
            ),
        )
        for (p, tau) in enumerate(search.taus)
            m = search.blocks[p]
            R = sum(cld.(m, workers))
            span = p == 1 ? DTR_T_PRESS + DTR_START : tau - search.taus[p - 1]
            t = times(c, p, R, span)
            hand[(c, p)] = (; t.input, t.estimate, t.search, R, span, blocks = m)
            push!(
                rows["decisions.csv"], Dict{String, Any}(
                    "cycle" => c, "warmup" => warmup, "point" => p, "tau_s" => tau, "status" => "accepted", "reason" => "",
                    "plan_t_ads_s" => search.t_ads, "plan_P_I_Pa" => 20000.0, "Pu" => 0.9375, "Re" => 0.75, "beta" => 0.0625,
                    "Re_omega" => 0.75 + 0.7 * 0.0625, "infeasible" => false, "candidates" => sum(m), "failed" => 0,
                    "nomad_status" => 1, "causal" => true, "d_s" => t_solve, "early_effect" => false,
                ),
            )
            for (b, m_b) in enumerate(m)
                for _ in 1:m_b
                    push!(
                        rows["candidates.csv"], Dict{String, Any}(
                            "cycle" => c, "point" => p, "tau_s" => tau, "block" => b, "t_ads_s" => search.t_ads,
                            "P_I_Pa" => 20000.0, "ok" => true, "Pu" => 0.9375, "Re" => 0.75, "beta" => 0.0625,
                            "Re_omega" => 0.75 + 0.7 * 0.0625, "reason" => "",
                        ),
                    )
                end
                s = slowest(c, p, b)
                push!(
                    rows["block_timing.csv"], Dict{String, Any}(
                        "cycle" => c, "point" => p, "block" => b, "candidates" => m_b, "slowest_s" => s,
                        "wall_s" => wall === nothing ? cld(m_b, workers) * s : wall(c, p, b, m_b),
                    ),
                )
            end
            push!(
                rows["decision_timing.csv"], Dict{String, Any}(
                    "cycle" => c, "point" => p, "estimate_s" => t.estimate, "search_s" => t.search, "threads" => workers,
                    "input_s" => t.input, "span_s" => span,
                ),
            )
        end
        for (call, point, tau) in [[("decision", p, tau) for (p, tau) in enumerate(search.taus)]; ("cycle_end", 0, 0.0)]
            row = Dict{String, Any}("cycle" => c, "warmup" => warmup, "call" => call, "point" => point, "tau_s" => tau, "P_c_gap_max_Pa" => NaN)
            for name in ("gas_CO2", "gas_N2", "adsorbed_CO2", "adsorbed_N2")
                row["estimate_$(name)_mol"], row["plant_$(name)_mol"] = 1.0, 1.0
            end
            push!(rows["estimates.csv"], row)
        end
        input, estimate = cycle_end(c)
        push!(
            rows["cycle_end_timing.csv"], Dict{String, Any}(
                "cycle" => c, "input_s" => input, "estimate_s" => estimate, "threads" => workers,
                "span_s" => search.t_ads - last_tau + t_bd + t_evac,
            ),
        )
        load_start, load_end = loads(c)
        push!(
            rows["timing.csv"], Dict{String, Any}(
                "cycle" => c, "wall_s" => 200.0, "maxrss_bytes" => 2^30, "load_1min_start" => load_start, "load_1min_end" => load_end,
            ),
        )
    end
    loop = shared_sandbox(DTR_LOOP_SCRIPT)
    tables = Dict(file => (collect(String, sandbox_global(loop, constant)), rows[file]) for (file, constant) in DTR_CSV)
    config = dtr_run_config(search, workers; t_solve, controller_max_dt)
    return (; label = "$stem-r1", stem, search = search.name, workers, config, tables, hand)
end

"""
    dtr_hand_D(member::NamedTuple, cycle::Integer, point::Integer; t_GP::Real) -> Float64

D_k of Sec. 2.1 from the member's hand times: input + estimate + search + R t_GP (s), no
UKF term ("UKF not counted").
"""
function dtr_hand_D(member::NamedTuple, cycle::Integer, point::Integer; t_GP::Real)
    h = member.hand[(cycle, point)]
    return h.input + h.estimate + h.search + h.R * t_GP
end

"""
    dtr_hand_max(member::NamedTuple; t_GP::Real) -> Float64

The largest hand D_k over the member's timed cycles (the warm-up excluded).
"""
dtr_hand_max(member::NamedTuple; t_GP::Real) =
    maximum(dtr_hand_D(member, c, p; t_GP) for (c, p) in keys(member.hand) if c > DTR_WARMUP)

"""
    dtr_main_members(; c_0::Real = 0.5, c_r::Real = 0.25, c_N::Real = 0.0625, extra_offsets::AbstractDict = Dict{Int, Dict{Tuple{Int, Int}, Float64}}(), controller_max_dt::Real = 1.0, variant::Bool = true) -> Vector{NamedTuple}

The main batch: the current search at block 4 with 1, 2 and 10 workers and (if `variant`)
the variant with 1 and 10 workers, timed by `dtr_model` with the coefficients given and the
held-out offsets +0.25, -0.125, +0.125 s at points 1-3 of run cycle 3 (timed cycle 2), plus
`extra_offsets[w]` for the current search's member at w. Hand features:
- the current search's warm-up decision (run cycle 1, point 2) has search time 99 s (b);
- loads: run cycle 1 (warm-up) 9 at 1 worker, run cycle 3 4.5 at 2 workers (above 2 + 2),
  run cycle 2 exactly 12 at 10 workers (not above 10 + 2) (k);
- slowest candidates 0.25 s (current, 1 worker; 0.5 s in run cycle 3's first block) and
  0.375 s (variant, 1 worker; 0.75 s there); the variant at 10 workers has one block of
  0.5 s wall time (run cycle 2, point 1, block 1) (l);
- the variant at 10 workers ends run cycle 4 with input 0.5 s and estimate 40 s, T2 failing (f).
"""
function dtr_main_members(;
        c_0::Real = 0.5, c_r::Real = 0.25, c_N::Real = 0.0625,
        extra_offsets::AbstractDict = Dict{Int, Dict{Tuple{Int, Int}, Float64}}(), controller_max_dt::Real = 1.0,
        variant::Bool = true, t_solve::Real = 5.0,
    )
    held_out = Dict((3, 1) => 0.25, (3, 2) => -0.125, (3, 3) => 0.125)
    warm = Dict((1, 2) => (; search = 99.0))
    current = (w::Integer) -> dtr_with(dtr_model(; c_0, c_r, c_N, offsets = merge(held_out, get(extra_offsets, w, Dict()))), warm)
    members = [
        dtr_member(
            DTR_CURRENT, 1; times = current(1), controller_max_dt, t_solve, loads = (c::Integer) -> c == 1 ? (9.0, 0.5) : (0.5, 0.5),
            slowest = (c::Integer, p::Integer, b::Integer) -> (c, p, b) == (3, 1, 1) ? 0.5 : 0.25,
        ),
        dtr_member(DTR_CURRENT, 2; times = current(2), controller_max_dt, t_solve, loads = (c::Integer) -> c == 3 ? (4.5, 0.5) : (0.5, 0.5)),
        dtr_member(DTR_CURRENT, 10; times = current(10), controller_max_dt, t_solve, loads = (c::Integer) -> c == 2 ? (12.0, 0.5) : (0.5, 0.5)),
    ]
    variant || return members
    model = dtr_model(; c_0, c_r, c_N, offsets = held_out)
    push!(
        members,
        dtr_member(
            DTR_VARIANT, 1; times = model, controller_max_dt,
            slowest = (c::Integer, p::Integer, b::Integer) -> (c, p, b) == (3, 1, 1) ? 0.75 : 0.375,
        ),
        dtr_member(
            DTR_VARIANT, 10; times = model, controller_max_dt,
            slowest = (c::Integer, p::Integer, b::Integer) -> (c, p, b) == (2, 1, 1) ? 0.5 : 0.25,
            cycle_end = (c::Integer) -> c == 4 ? (0.5, 40.0) : (0.5, 1.0),
        ),
    )
    return members
end

"""
    dtr_fallback_members(; extra_offsets::AbstractDict = Dict{Int, Dict{Tuple{Int, Int}, Float64}}(), controller_max_dt::Real = 1.0) -> Vector{NamedTuple}

The fallback batch: the current search at block 4 with 1, 2 and 10 workers, no GP, timed
by `dtr_model` with c_0 = 4.4765625 s, c_r = 1/128 s, c_N = 0.125 (first decisions
y = 9.5 + (R - 3)/128 s, later ones about 5.1 s, so nothing qualifies at 5 s); held-out
offsets -0.125, -0.0625 (2 workers only, through input +0.5 s and search -0.5625 s), +0.0625
s at points 1-3 of run cycle 3; at 10 workers run cycle 2's first decision raised by
1/128 s + 1e-6 s, to D^(10) = 9.500001 s; plus `extra_offsets[w]`.
"""
function dtr_fallback_members(;
        extra_offsets::AbstractDict = Dict{Int, Dict{Tuple{Int, Int}, Float64}}(), controller_max_dt::Real = 1.0,
    )
    held_out = Dict((3, 1) => -0.125, (3, 3) => 0.0625)
    offsets = Dict(1 => held_out, 2 => held_out, 10 => merge(held_out, Dict((2, 1) => 1 / 128 + 1.0e-6)))
    # Run cycle 3, point 2 at 2 workers: input 0.15625 + 0.5 s, estimate 0.3125 s, search
    # 4.65625 - 0.5625 s, so y = 5.0625 s, 0.0625 s under the model, while y^(10) =
    # 2 (0.65625 + 0.3125) + 4.09375 = 6.03125 s lies 0.28125 s above it at span 10 s.
    held_out_input = Dict((3, 2) => (; input = 0.65625, search = 4.09375))
    times = (w::Integer) -> dtr_with(
        dtr_model(; c_0 = 4.4765625, c_r = 1 / 128, c_N = 0.125, offsets = merge(offsets[w], get(extra_offsets, w, Dict()))),
        w == 2 ? held_out_input : Dict(),
    )
    return [dtr_member(DTR_CURRENT, w; times = times(w), controller_max_dt) for w in (1, 2, 10)]
end

"""
    dtr_gp_run(root::AbstractString) -> String

A fabricated gp_timing run of M1 in `root` (summary.csv as experiments/gp_timing.jl writes
it): per output Pu, Re, beta and w in 1, 2, 4, 8, 10, max_s and median_s = max_s / 2, with a
second Pu fit at w = 10 of smaller max_s. The largest max_s summed over the outputs is
0.125 s at w = 1 and 2 and 0.25 s at w = 10 (`DTR_T_GP`). Returns its run ID.
"""
function dtr_gp_run(root::AbstractString)
    id = "gp_timing_20261229T000000.000Z_0000000"
    directory = mkpath(joinpath(root, id))
    max_s = Dict(
        "Pu" => Dict(1 => 0.0625, 2 => 0.0625, 4 => 0.0625, 8 => 0.125, 10 => 0.125),
        "Re" => Dict(1 => 0.03125, 2 => 0.03125, 4 => 0.03125, 8 => 0.0625, 10 => 0.0625),
        "beta" => Dict(1 => 0.03125, 2 => 0.03125, 4 => 0.03125, 8 => 0.0625, 10 => 0.0625),
    )
    lines = ["fit_run,output,kind,w,warmup,repeats,median_s,min_s,max_s,p10_s,p90_s,median_per_candidate_s,physics,physics_s"]
    for output in ("Pu", "Re", "beta"), w in (1, 2, 4, 8, 10)
        s = max_s[output][w]
        push!(lines, "gp_fit_M1_$output,$output,M1,$w,2,10,$(s / 2),$(s / 4),$s,$(s / 4),$s,$(s / 2 / w),none,0.0")
    end
    push!(lines, "gp_fit_M1_Pu_b,Pu,M1,10,2,10,0.046875,0.03125,0.09375,0.03125,0.09375,0.0046875,none,0.0")
    write(joinpath(directory, "summary.csv"), join(lines, '\n') * '\n')
    write(joinpath(directory, "hardware.toml"), "julia_threads = 1\nblas_threads = 1\n")
    provenance = Dict{String, Any}(
        "start_time" => "2026-12-29T00:00:00.000Z", "end_time" => "2026-12-29T00:10:00.000Z", "seed" => 1, "commit" => "0"^40,
        "dirty" => false, "hostname" => "synthetic",
    )
    open(io -> TOML.print(io, provenance), joinpath(directory, "provenance.toml"), "w")
    return id
end

"""
    dtr_report_config(path::AbstractString, batch::AbstractString; gp::Union{Nothing, AbstractString} = nothing, mode::AbstractString = "main", main_report::Union{Nothing, AbstractString} = nothing, criterion::AbstractDict = Dict{String, Any}(), ukf::Union{Nothing, AbstractDict} = nothing, extra::AbstractDict = Dict{String, Any}()) -> String

A report config at `path`: `batch` (a batch run ID), January search current_b4, the
criterion of Sec. 2.1 (target 5 s, margin 0.5 s, fallback 10 s, margin 0.5 s, load excess
2) changed by `criterion`, the fit of question 13 (form "rounds", timed cycles 1 and 3
fitted, 2 held out), `[gp] timing_run = gp` if given, `main_report` in confirmation mode,
the table `[ukf]` = `ukf` if given (row 11a, for example `update_every`), and the
top-level entries of `extra` (for example `workers`).
"""
function dtr_report_config(
        path::AbstractString, batch::AbstractString; gp::Union{Nothing, AbstractString} = nothing,
        mode::AbstractString = "main", main_report::Union{Nothing, AbstractString} = nothing,
        criterion::AbstractDict = Dict{String, Any}(), ukf::Union{Nothing, AbstractDict} = nothing,
        extra::AbstractDict = Dict{String, Any}(),
    )
    config = Dict{String, Any}(
        "seed" => 1, "mode" => mode, "batch" => batch, "january_search" => "current_b4",
        "criterion" => merge(
            Dict{String, Any}("target_s" => 5.0, "margin_s" => 0.5, "fallback_target_s" => 10.0, "fallback_margin_s" => 0.5, "load_excess" => 2.0),
            criterion,
        ),
        "fit" => Dict{String, Any}("form" => "rounds", "fitted_cycles" => [1, 3], "held_out_cycles" => [2]),
        "execution" => Dict{String, Any}("julia_threads" => Threads.nthreads(), "blas_threads" => 1),
    )
    gp === nothing || (config["gp"] = Dict{String, Any}("timing_run" => gp))
    main_report === nothing || (config["main_report"] = main_report)
    ukf === nothing || (config["ukf"] = Dict{String, Any}(ukf))
    merge!(config, extra)
    open(io -> TOML.print(io, config), path, "w")
    return path
end

"""
    dtr_report(root::AbstractString, batch::AbstractString; gp::Union{Nothing, AbstractString} = nothing, mode::AbstractString = "main", main_report::Union{Nothing, AbstractString} = nothing, criterion::AbstractDict = Dict{String, Any}(), ukf::Union{Nothing, AbstractDict} = nothing, extra::AbstractDict = Dict{String, Any}()) -> String

The report's `main` in the shared sandbox, with RESULTS_ROOT = `root`, on a config written
by `dtr_report_config` with these keywords in a temporary directory; its run directory.
"""
function dtr_report(
        root::AbstractString, batch::AbstractString; gp::Union{Nothing, AbstractString} = nothing,
        mode::AbstractString = "main", main_report::Union{Nothing, AbstractString} = nothing,
        criterion::AbstractDict = Dict{String, Any}(), ukf::Union{Nothing, AbstractDict} = nothing,
        extra::AbstractDict = Dict{String, Any}(),
    )
    config = dtr_report_config(joinpath(mktempdir(), "decision_timing_report.toml"), batch; gp, mode, main_report, criterion, ukf, extra)
    return withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(shared_sandbox(DTR_SCRIPT), :main), config)
    end
end

"""
    dtr_result(directory::AbstractString) -> Dict{String, Any}

The report's t_solve.toml.
"""
dtr_result(directory::AbstractString) = TOML.parsefile(joinpath(directory, "t_solve.toml"))

"""
    dtr_configuration(directory::AbstractString, search::AbstractString, workers::Integer) -> Dict{String, String}

The configurations.csv row of `search` at `workers` workers.
"""
dtr_configuration(directory::AbstractString, search::AbstractString, workers::Integer) =
    only(filter(r -> r["search"] == search && r["workers"] == string(workers), w21c_rows(joinpath(directory, "configurations.csv"))))

"""
    dtr_rows(directory::AbstractString, file::AbstractString, member::NamedTuple, cycle::Integer) -> Vector{Dict{String, String}}

The rows of `file` (decision_times.csv or throughput.csv) of `member` in run cycle `cycle`.
"""
dtr_rows(directory::AbstractString, file::AbstractString, member::NamedTuple, cycle::Integer) =
    filter(r -> r["member"] in (member.stem, member.label) && r["cycle"] == string(cycle), w21c_rows(joinpath(directory, file)))

"""
    dtr_decision(directory::AbstractString, member::NamedTuple, cycle::Integer, point::Integer) -> Dict{String, String}

The decision_times.csv row of `member`'s decision `point` in run cycle `cycle`.
"""
dtr_decision(directory::AbstractString, member::NamedTuple, cycle::Integer, point::Integer) =
    only(filter(r -> r["point"] == string(point), dtr_rows(directory, "decision_times.csv", member, cycle)))

"""
    dtr_number(row::AbstractDict, column::AbstractString) -> Float64

The column's value as a number.
"""
dtr_number(row::AbstractDict, column::AbstractString) = parse(Float64, row[column])

"""
    dtr_admissible(t_solve::Real, config::AbstractDict) -> Bool

Whether `t_solve` (s) passes `check_timing` with fine = coarse = t_solve and the config's
`[timing]` on both models' numerics (the plant's `[numerics]` and `[controller.numerics]`).
"""
function dtr_admissible(t_solve::Real, config::AbstractDict)
    timing = config["timing"]
    for n in (config["numerics"], config["controller"]["numerics"])
        try
            check_timing(
                DecisionTiming(; start = timing["start"], coarse = t_solve, fine = t_solve, window = timing["window"], t_solve, min_gap = timing["min_gap"]);
                max_dt = n["max_dt"], first_dt = n["first_dt"], min_dt = n["min_dt"],
            )
        catch exception
            exception isa ArgumentError || rethrow()
            return false
        end
    end
    return true
end

"""
    dtr_measured(best::Real, config::AbstractDict) -> Float64

t_solve_measured_s by W21b's rule (Sec. 2.1): the smallest value at or above `best` (s) that
passes `dtr_admissible` on the config's numerics, searched in steps of 1/8 s (the plant's
max_dt, so every admissible value is on this lattice), and never below t_solve_launch.
"""
function dtr_measured(best::Real, config::AbstractDict)
    t = ceil(best * 8) / 8
    while !dtr_admissible(t, config)
        t += 0.125
        t <= 100 || error("no admissible t_solve at or below 100 s")
    end
    return max(DTR_T_SOLVE_LAUNCH, t)
end

"""
    dtr_case(name::AbstractString) -> NamedTuple

The fabricated batch and report of case `name`, built once per session: `(; root, batch,
members, report)`. Cases: "main" (main batch, M1 gp_timing), "main_no_gp", "cl12" (main
batch with one byte changed in the 2-worker run's decisions.csv), "d5" (maxima 4.5 s and
4.500001 s), "g1" (small coefficients, admissible model), "g6_grid" (controller max_dt 0.8 s),
"g6_launch" (target 1.5 s, margin 0.25 s, controller max_dt 0.5 s), "negative" (c_r < 0),
"fallback", "g4" (nothing qualifies at either target), "g7" (controller max_dt 0.8 s), "m"
(the 10 s recomputation).
"""
function dtr_case(name::AbstractString)
    return get!(DTR_CACHE, name) do
        root = mktempdir()
        report = (batch::AbstractString; kwargs...) -> dtr_report(root, batch; kwargs...)
        if name in ("main", "main_no_gp", "cl12")
            members = dtr_main_members()
            batch = w21c_batch(root, members)
            if name == "cl12"
                directory = dtr_member_directory(root, batch, members[2].label)
                text = read(joinpath(directory, "decisions.csv"), String)
                # One byte: the first predicted Pu 0.9375 becomes 0.9376.
                write(joinpath(directory, "decisions.csv"), replace(text, "0.9375" => "0.9376"; count = 1))
            end
            gp = name == "main_no_gp" ? nothing : dtr_gp_run(root)
            return (; root, batch, members, report = report(batch; gp))
        elseif name == "d5"
            # Run cycle 3's first decision: at 2 workers y = 3.75 + 0.375 s, D = 4.125 +
            # 0.375 = 4.5 s; at 10 workers y = 3.5 + 0.5 + 1e-6 s, D = 4.500001 s.
            members = dtr_main_members(; extra_offsets = Dict(2 => Dict((3, 1) => 0.375), 10 => Dict((3, 1) => 0.5 + 1.0e-6)), variant = false)
            batch = w21c_batch(root, members)
            return (; root, batch, members, report = report(batch; gp = dtr_gp_run(root)))
        elseif name == "g1"
            members = dtr_main_members(; c_0 = 0.25, c_r = 1 / 16, c_N = 1 / 32, variant = false)
            batch = w21c_batch(root, members)
            return (; root, batch, members, report = report(batch))
        elseif name == "g6_grid"
            members = dtr_main_members(; controller_max_dt = 0.8, variant = false)
            batch = w21c_batch(root, members)
            return (; root, batch, members, report = report(batch; gp = dtr_gp_run(root)))
        elseif name == "g6_launch"
            members = dtr_main_members(; c_0 = 0.125, c_r = 1 / 64, c_N = 1 / 64, controller_max_dt = 0.5, variant = false, t_solve = 1.5)
            batch = w21c_batch(root, members)
            return (; root, batch, members, report = report(batch; criterion = Dict{String, Any}("target_s" => 1.5, "margin_s" => 0.25)))
        elseif name == "negative"
            members = dtr_main_members(; c_0 = 2.0, c_r = -0.25, c_N = 0.0625, variant = false)
            batch = w21c_batch(root, members)
            return (; root, batch, members, report = report(batch))
        elseif name in ("fallback", "g4", "g7")
            extra_offsets = name == "g4" ? Dict(2 => Dict((4, 1) => 0.125)) : Dict{Int, Dict{Tuple{Int, Int}, Float64}}()
            members = dtr_fallback_members(; extra_offsets, controller_max_dt = name == "g7" ? 0.8 : 1.0)
            batch = w21c_batch(root, members)
            return (; root, batch, members, report = report(batch))
        elseif name == "m"
            # Sec. 2.1 (Fallback target 10 s) at the row's (m) values without the UKF terms:
            # point 1 (first, span 40 s) input 0.25, estimate 1, search 3 s; point 2 (span 5 s)
            # input 0.25, estimate 0.5, search 3 s; point 3 search 3.75 s (D 4.625 s > 4.5 s, so
            # nothing qualifies at 5 s); point 4 search 0.5 s. R = 2, 2, 1, 3 at any worker
            # count (blocks of one and two), t_GP 0.125 s at 1 and 2 workers.
            search = merge(DTR_CURRENT, (; taus = [20.0, 25.0, 30.0, 35.0], blocks = [[1, 1], [1, 1], [1], [1, 1, 1]], t_ads = 40.0))
            times = (c::Integer, p::Integer, R::Integer, span::Real) ->
            (; input = 0.25, estimate = p == 1 ? 1.0 : 0.5, search = (3.0, 3.0, 3.75, 0.5)[p])
            members = [dtr_member(search, w; times) for w in (1, 2)]
            batch = w21c_batch(root, members)
            return (; root, batch, members, report = report(batch; gp = dtr_gp_run(root)))
        end
        error("unknown case $name")
    end
end

"""
    dtr_member_directory(root::AbstractString, batch::AbstractString, label::AbstractString) -> String

The run directory of the member `label` recorded in the batch's batch.toml.
"""
function dtr_member_directory(root::AbstractString, batch::AbstractString, label::AbstractString)
    members = TOML.parsefile(joinpath(root, batch, "batch.toml"))["members"]
    return only(m["run_directory"] for m in members if m["label"] == label)
end

"""
    dtr_edit_batch(edit::Function, root::AbstractString, batch::AbstractString) -> String

Rewrite the batch's batch.toml with `edit(record)` applied to its parsed record (as the
launcher would have written it, for example with `failed` and `problems`); returns `batch`.
"""
function dtr_edit_batch(edit::Function, root::AbstractString, batch::AbstractString)
    path = joinpath(root, batch, "batch.toml")
    record = TOML.parsefile(path)
    edit(record)
    open(io -> TOML.print(io, record; sorted = true), path, "w")
    return batch
end

"""
    dtr_has_labels(result::AbstractDict, present::AbstractVector{<:AbstractString}, absent::AbstractVector{<:AbstractString}) -> Bool

Whether t_solve.toml's labels hold every one of `present` and none of `absent`.
"""
dtr_has_labels(result::AbstractDict, present::AbstractVector{<:AbstractString}, absent::AbstractVector{<:AbstractString}) =
    all(in(result["labels"]), present) && !any(in(result["labels"]), absent)

"""
    dtr_january_configs(snapshot::AbstractString; controller_max_dt::Real = 1.0) -> NamedTuple

tools/closed_loop_configs.jl's `main` on phase B's design reduced to its run r11, read
through `[timing] t_solve_from = "january_snapshot"` from the snapshot at the absolute path
`snapshot`, with the controller's max_dt (s), into a new temporary directory:
`(; output, message)`, the message empty unless the tool refuses.
"""
function dtr_january_configs(snapshot::AbstractString; controller_max_dt::Real = 1.0)
    design = TOML.parsefile(DTR_DESIGN_B)
    design["timing"] = Dict{String, Any}("t_solve_from" => "january_snapshot", "design" => design["timing"]["design"], "snapshot" => snapshot)
    design["runs"] = [only(filter(r -> r["name"] == "r11", design["runs"]))]
    design["controller"]["numerics"]["max_dt"] = controller_max_dt
    directory = mktempdir()
    path = joinpath(directory, "closed_loop_design_january.toml")
    open(io -> TOML.print(io, design), path, "w")
    output = joinpath(directory, "january")
    main = sandbox_global(shared_sandbox(DTR_CONFIGS_TOOL), :main)
    message = dtr_refusal(() -> Base.invokelatest(main, path, output; repository = DTR_ROOT))
    return (; output, message)
end

@testset "CL52 (a): one byte changed in the 2-worker run's decisions.csv: \"CL12 failed\", and no t_solve_s and no cost model for the whole result [closed-loop plan Sec. 2.1, Decision independence]" begin
    main, failed = dtr_result(dtr_case("main").report), dtr_result(dtr_case("cl12").report)
    @test main["cl12"] === true
    @test !("CL12 failed" in main["labels"])
    @test failed["cl12"] === false
    @test "CL12 failed" in failed["labels"]
    # The same batch qualifies at 10 workers on time alone (max D = 4.25 s, as in "main"), so
    # removing only the failing configuration would still give t_solve_s = 5.
    @test dtr_number(dtr_configuration(dtr_case("cl12").report, "current_b4", 10), "max_D_s") == 4.25
    @test !haskey(failed, "t_solve_s")
    @test !haskey(failed, "delay_model")
    @test !haskey(failed, "chosen")
    @test all(in(keys(failed)), DTR_ALWAYS)
    # The UKF member's estimates.csv case comes with the UKF members (item 3).
end

@testset "CL52 (b): a warm-up decision of 99 s is excluded from the maximum [closed-loop plan Sec. 2.1, Population]" begin
    case = dtr_case("main")
    w2 = case.members[2]
    @test w2.hand[(1, 2)].search == 99.0
    # Timed maxima by hand, t_GP 0.125 s at 2 workers: run cycle 3's first decision,
    # 0.625 + 1.25 + (0.5 + 0.75 + 0.625 + 0.25) + 3 * 0.125 = 4.375 s.
    @test dtr_hand_max(w2; t_GP = 0.125) == 4.375
    row = dtr_configuration(case.report, "current_b4", 2)
    @test dtr_number(row, "max_D_s") == 4.375
    @test row["qualifies"] == "true"
    @test isempty(dtr_rows(case.report, "decision_times.csv", w2, 1))
end

@testset "CL52 (c): D_k with the GP term once per round, R_k from the blocks (4, 1): 3 rounds at 2 workers, 2 at 10 [closed-loop plan Sec. 2.1, Decision time]" begin
    case = dtr_case("main")
    w1, w2, w10 = case.members[1:3]
    # Run cycle 2, point 1 (span 40 s): input 0.625, estimate 1.25 s; search 0.5 + 0.25 R +
    # 0.625 s. At w = 2: R = 2 + 1 = 3, D = 0.625 + 1.25 + 1.875 + 3 * 0.125 = 4.125 s. At
    # w = 10: R = 1 + 1 = 2, D = 0.625 + 1.25 + 1.625 + 2 * 0.25 = 4.0 s.
    for (member, R, gp, D) in ((w2, 3, 0.375, 4.125), (w10, 2, 0.5, 4.0))
        row = dtr_decision(case.report, member, 2, 1)
        @test parse(Int, row["R"]) == R
        @test dtr_number(row, "gp_s") == gp
        @test dtr_number(row, "D_s") == D
        @test row["first"] == "true"
    end
    # Every timed decision of the January search against its hand sum (dyadic: exact).
    for member in (w1, w2, w10), c in 2:DTR_CYCLES, p in eachindex(DTR_CURRENT.taus)
        row = dtr_decision(case.report, member, c, p)
        @test parse(Int, row["R"]) == member.hand[(c, p)].R
        @test dtr_number(row, "D_s") == dtr_hand_D(member, c, p; t_GP = DTR_T_GP[member.workers])
        @test dtr_number(row, "input_s") == member.hand[(c, p)].input
        @test dtr_number(row, "estimate_s") == member.hand[(c, p)].estimate
        @test dtr_number(row, "search_s") == member.hand[(c, p)].search
    end
end

@testset "CL52 (d): maxima of exactly 4.5 s qualify and of 4.500001 s do not; at the fallback, 9.5 s and 9.500001 s [closed-loop plan Sec. 2.1, Criterion; Fallback target 10 s]" begin
    d5 = dtr_case("d5")
    @test dtr_hand_max(d5.members[2]; t_GP = 0.125) == 4.5
    @test dtr_hand_max(d5.members[3]; t_GP = 0.25) > 4.5
    at_4_5, above = dtr_configuration(d5.report, "current_b4", 2), dtr_configuration(d5.report, "current_b4", 10)
    @test dtr_number(at_4_5, "max_D_s") == 4.5
    @test at_4_5["qualifies"] == "true"
    # 4.500001 s is not dyadic: the report's sum of four terms may round differently from
    # the one here, by at most 4 ulp of 4.5 s.
    @test isapprox(dtr_number(above, "max_D_s"), 4.500001; atol = 4 * eps(4.5))
    @test above["qualifies"] == "false"
    @test dtr_result(d5.report)["t_solve_s"] == 5.0

    fallback = dtr_case("fallback")
    w1, w2, w10 = fallback.members
    # D^(10) of a first decision is its D (span unchanged): 9.5 s at 2 workers in run cycles
    # 2 and 4; 9.5 - 1/128 + 1/128 + 1e-6 s at 10 workers in run cycle 2; 9.515625 s at 1.
    @test dtr_hand_D(w2, 2, 1; t_GP = 0) == 9.5
    for (member, D10, qualifies) in ((w2, 9.5, "true"), (w10, 9.500001, "false"), (w1, 9.515625, "false"))
        row = dtr_configuration(fallback.report, "current_b4", member.workers)
        @test dtr_number(row, "max_D_s") > 4.5
        @test row["qualifies"] == "false"
        @test isapprox(dtr_number(row, "max_D10_s"), D10; atol = 4 * eps(9.5))
        @test row["qualifies_fallback"] == qualifies
    end
    @test dtr_number(dtr_configuration(fallback.report, "current_b4", 2), "max_D10_s") == 9.5
end

@testset "CL52 (e): two qualifying worker counts of the January search: the fewer workers chosen [closed-loop plan Sec. 2.1, Choice rule]" begin
    case = dtr_case("main")
    # By hand: max D = 5.125 s at 1 worker (run cycle 3, R = 5), 4.375 s at 2, 4.25 s at 10.
    @test [dtr_hand_max(m; t_GP = DTR_T_GP[m.workers]) for m in case.members[1:3]] == [5.125, 4.375, 4.25]
    @test [dtr_configuration(case.report, "current_b4", w)["qualifies"] for w in (1, 2, 10)] == ["false", "true", "true"]
    result = dtr_result(case.report)
    @test result["chosen"] == Dict("search" => "current_b4", "block_size" => 4, "workers" => 2)
    @test result["target"] == "target 5 s"
end

@testset "CL52 (y): `workers` restricts the choice to that worker count: 10 chosen where the rule takes 2; 1 (not qualifying at 5 s) never chosen at 5 s; refused, naming it, for a count without a finished member, a non-integer, 0, and in confirmation mode; the kept 12 s config [user, 2026-12-30; closed-loop plan Sec. 2.1, amendment of 2026-12-30]" begin
    case = dtr_case("main")
    # Precondition, CL52 (e): 2 and 10 workers qualify at 5 s and the rule takes 2.
    @test dtr_result(case.report)["chosen"]["workers"] == 2
    gp = dtr_gp_run(case.root)
    report = (workers::Any) -> dtr_report(case.root, case.batch; gp, extra = Dict{String, Any}("workers" => workers))
    ten = dtr_result(report(10))
    @test ten["chosen"] == Dict("search" => "current_b4", "block_size" => 4, "workers" => 10)
    @test ten["target"] == "target 5 s" && ten["t_solve_s"] == 5.0
    @test ten["workers"] == 10
    # Every configuration is still reported, with its own qualifying flag.
    @test [c["qualifies"] for c in ten["configurations"] if c["search"] == "current_b4"] == [false, true, true]
    one = dtr_result(report(1))
    @test get(one, "target", nothing) != "target 5 s"
    @test get(get(one, "chosen", Dict{String, Any}()), "workers", 1) == 1
    for (workers, named) in ((4, "workers = 4"), (2.5, "workers"), (0, "workers"))
        message = dtr_refusal(() -> report(workers))
        @test occursin(named, message)
    end
    # Confirmation mode confirms the main report's choice, so a `workers` there is refused.
    settings = sandbox_global(shared_sandbox(DTR_SCRIPT), :report_settings)
    confirmation = TOML.parsefile(dtr_report_config(joinpath(mktempdir(), "c.toml"), case.batch; mode = "confirmation", main_report = "decision_timing_report_x", extra = Dict{String, Any}("workers" => 4)))
    @test occursin("workers", dtr_refusal(() -> Base.invokelatest(settings, confirmation)))
    # The kept config of the 12 s batch (user, 2026-12-30): 4 workers, target 12 s, margin
    # 0.5 s, the January search, the M1 GP timing run, accepted by report_settings.
    kept = TOML.parsefile(joinpath(DTR_ROOT, "experiments", "configs", "decision_timing_report_12s.toml"))
    @test kept["workers"] == 4 && kept["january_search"] == "current_b4" && kept["mode"] == "main"
    @test (kept["criterion"]["target_s"], kept["criterion"]["margin_s"]) == (12.0, 0.5)
    @test kept["gp"]["timing_run"] == "gp_timing_20261226T231042.872Z_0e6d7e0"
    @test !haskey(kept, "ukf")
    @test dtr_refusal(() -> Base.invokelatest(settings, kept)) == ""
end

@testset "CL52 (f): T1 and T2 by hand; a cycle end over t_press + start fails T2 and its configuration [closed-loop plan Sec. 2.1, Throughput]" begin
    case = dtr_case("main")
    w2, variant_w10 = case.members[2], case.members[5]
    # Only 5 s rows: the fallback is not evaluated here, since 5 s qualifies ((g)).
    row = (member::NamedTuple, cycle::Integer, call::AbstractString, point::Union{Nothing, Integer}) -> only(
        filter(
            r -> r["call"] == call && (point === nothing || r["point"] == string(point)),
            dtr_rows(case.report, "throughput.csv", member, cycle),
        ),
    )
    # T1, run cycle 2, point 1: input 0.625 + estimate 1.25 = 1.875 s over span 40 s.
    t1 = row(w2, 2, "decision", 1)
    @test (t1["T1_or_T2"], dtr_number(t1, "span_s"), dtr_number(t1, "cost_s"), t1["holds"]) == ("T1", 40.0, 1.875, "true")
    # T1, point 2: 0.078125 + 0.15625 = 0.234375 s over span 5 s.
    t1 = row(w2, 2, "decision", 2)
    @test (t1["T1_or_T2"], dtr_number(t1, "span_s"), dtr_number(t1, "cost_s"), t1["holds"]) == ("T1", 5.0, 0.234375, "true")
    # T2: cycle end over 37.5 - 30 + 15 + 20 = 42.5 s, cost 0.5 + 1 = 1.5 s <= t_press + start = 40 s.
    t2 = row(w2, 2, "cycle_end", nothing)
    @test t2["T1_or_T2"] == "T2"
    @test (dtr_number(t2, "span_s"), dtr_number(t2, "cost_s"), t2["holds"]) == (42.5, 1.5, "true")
    # The variant at 10 workers, run cycle 4: 0.5 + 40 = 40.5 s > 40 s.
    t2 = row(variant_w10, 4, "cycle_end", nothing)
    @test (dtr_number(t2, "cost_s"), t2["holds"]) == (40.5, "false")
    # Its decisions alone would qualify (max D 3.75 + 2 * 0.25 = 4.25 s).
    @test dtr_hand_max(variant_w10; t_GP = 0.25) == 4.25
    configuration = dtr_configuration(case.report, "variant_b10", 10)
    @test dtr_number(configuration, "max_D_s") == 4.25
    @test configuration["qualifies"] == "false"
end

@testset "CL52 (g): t_solve.toml in each case of the result rule, t_solve_measured_s by hand [closed-loop plan Sec. 2.1, Result and t_solve; question 15 (d)]" begin
    always = (result::AbstractDict) -> all(in(keys(result)), DTR_ALWAYS) && result["kind"] == "w21c" && result["mode"] == "main"
    targets = (result::AbstractDict) -> (result["target_s"], result["margin_s"], result["fallback_target_s"], result["fallback_margin_s"])

    @testset "a qualifying worker count with an admissible model: t_solve_s = 5, admissible" begin
        case = dtr_case("g1")
        result = dtr_result(case.report)
        @test always(result)
        # By hand at 1 worker: first decisions y = 0.25 + 5/16 + 40/32 = 1.8125 s (+0.25 s
        # held out), so 1 worker qualifies and is chosen. The model c_0 0.25 + 0.25, c_r
        # 1/16, c_N 1/32 at R = 20 rounds (blocks of one, budget 20) and span 40 s: 0.5 +
        # 1.25 + 1.25 = 3.0 s, at most 5 s.
        @test result["chosen"]["workers"] == 1
        @test result["t_solve_s"] == 5.0
        @test result["delay_model_admissible"] === true
        @test result["delay_model_status"] == "admissible"
        # The best maximum is 10 workers' (R = 2): 0.25 + 2/16 + 40/32 + 0.25 = 1.875 s, so
        # 2 s on the 1 s grid, which is also t_solve_launch.
        best = minimum(dtr_hand_max(m; t_GP = 0) for m in case.members)
        @test best == 1.875
        @test result["t_solve_measured_s"] == dtr_measured(best, case.members[1].config) == 2.0
    end

    @testset "a qualifying worker count with a model check_delay_model refuses: t_solve_s = 5, not admissible; the fallback not evaluated" begin
        case = dtr_case("main")
        result = dtr_result(case.report)
        @test always(result)
        @test targets(result) == (5.0, 0.5, 10.0, 0.5)
        # The model at 2 workers: c_0 0.5 + 0.25, c_r 0.25, t_GP 0.125, c_N 0.0625 at R = 20
        # and span 40 s: 0.75 + 0.375 * 20 + 2.5 = 10.75 s > 5 s.
        @test result["t_solve_s"] == 5.0
        @test result["delay_model_admissible"] === false
        @test result["delay_model_status"] == "refused"
        @test result["fallback_evaluated"] === false
        @test !("fallback, unconfirmed" in result["labels"])
        # The best maximum of the January search is 4.25 s (10 workers): 5 s on the grids.
        best = minimum(dtr_hand_max(m; t_GP = DTR_T_GP[m.workers]) for m in case.members[1:3])
        @test best == 4.25
        @test result["t_solve_measured_s"] == dtr_measured(best, case.members[1].config) == 5.0
    end

    @testset "none qualifying at 5 s, the fallback qualifying, the worst case between 5 s and 10 s: t_solve_s = 10, unconfirmed, admissible against 10 s" begin
        case = dtr_case("fallback")
        result = dtr_result(case.report)
        @test always(result)
        @test result["t_solve_s"] == 10.0
        @test result["target"] == "fallback 10 s"
        @test result["fallback_margin_s"] == 0.5
        @test result["confirmed"] === false
        @test "fallback, unconfirmed" in result["labels"]
        @test result["fallback_evaluated"] === true
        @test result["chosen"] == Dict("search" => "current_b4", "block_size" => 4, "workers" => 2)
        # Worst case at 2 workers: c_0 4.4765625 + 0.28125, R = 20 at 1/128 s, span 40 s at
        # 0.125: 4.7578125 + 0.15625 + 5 = 9.9140625 s, rounded up to 10 s on the 1 s grid:
        # refused against 5 s, admissible against 10 s.
        @test result["delay_model_admissible"] === true
        @test result["delay_model_status"] == "admissible"
        best = minimum(dtr_hand_max(m; t_GP = 0) for m in case.members)
        @test best == 9.5
        @test result["t_solve_measured_s"] == dtr_measured(best, case.members[1].config) == 10.0
    end

    @testset "none qualifying at either target: no t_solve_s, the fallback target and margin written, the model at 10 workers \"not qualifying\"" begin
        case = dtr_case("g4")
        result = dtr_result(case.report)
        @test always(result)
        @test !haskey(result, "t_solve_s")
        @test !haskey(result, "chosen")
        @test (result["fallback_target_s"], result["fallback_margin_s"]) == (10.0, 0.5)
        @test result["fallback_evaluated"] === true
        @test "not qualifying" in result["labels"]
        @test result["delay_model"]["workers"] == 10
        @test result["delay_model"]["label"] == "not qualifying"
        @test result["delay_model_status"] == "not qualifying"
        # By hand: 9.515625 s at 1 worker, 9.625 s at 2 (run cycle 4), 9.500001 s at 10.
        best = minimum(dtr_hand_max(m; t_GP = 0) for m in case.members)
        @test isapprox(best, 9.500001; atol = 4 * eps(9.5))
        @test result["t_solve_measured_s"] == dtr_measured(best, case.members[1].config) == 10.0
    end

    # Off-grid cases. check_timing caps max_dt at 1 s, and with start = 20 s on the grid no
    # dyadic max_dt up to 1 s puts 5 s off it, so the controller's max_dt is 0.8 s: start
    # 20 s = 25 steps, while 5 s and 10 s are not multiples. The values searched lie on the
    # plant's 1/8 s lattice, and a multiple of 0.8 s on it is a multiple of 4 s, so
    # t_solve_measured_s is the first multiple of 4 s at or above the best maximum.
    @testset "5 s off the grid (controller max_dt 0.8 s): no t_solve_s" begin
        case = dtr_case("g6_grid")
        @test !dtr_admissible(5.0, case.members[1].config)
        @test dtr_admissible(5.0, dtr_main_members(; variant = false)[1].config)
        result = dtr_result(case.report)
        @test always(result)
        @test dtr_configuration(case.report, "current_b4", 2)["qualifies"] == "true"
        @test !haskey(result, "t_solve_s")
        # The best maximum 4.25 s (as in "main"): 8 s.
        best = minimum(dtr_hand_max(m; t_GP = DTR_T_GP[m.workers]) for m in case.members)
        @test best == 4.25
        @test dtr_admissible(8.0, case.members[1].config)
        @test result["t_solve_measured_s"] == dtr_measured(best, case.members[1].config) == 8.0
    end

    @testset "a target below t_solve_launch (1.5 s < 2 s, on the 0.5 s grid): no t_solve_s" begin
        case = dtr_case("g6_launch")
        @test dtr_admissible(1.5, case.members[1].config)
        @test 1.5 < DTR_T_SOLVE_LAUNCH
        result = dtr_result(case.report)
        @test always(result)
        # By hand: first decisions 0.125 + R/64 + 0.625 s (+0.25 s held out), at most 1.25 s.
        @test dtr_configuration(case.report, "current_b4", 1)["qualifies"] == "true"
        @test result["target_s"] == 1.5
        @test !haskey(result, "t_solve_s")
        best = minimum(dtr_hand_max(m; t_GP = 0) for m in case.members)
        @test result["t_solve_measured_s"] == dtr_measured(best, case.members[1].config) == DTR_T_SOLVE_LAUNCH
    end

    @testset "10 s off the grid (controller max_dt 0.8 s): the fallback not evaluated, reported; no 5 s result either" begin
        case = dtr_case("g7")
        @test !dtr_admissible(10.0, case.members[1].config)
        @test !dtr_admissible(5.0, case.members[1].config)
        # The same batch on the 1 s grid evaluates the fallback and meets it ("fallback").
        @test dtr_result(dtr_case("fallback").report)["fallback_evaluated"] === true
        result = dtr_result(case.report)
        @test always(result)
        @test result["fallback_evaluated"] === false
        @test !haskey(result, "t_solve_s")
        # The best maximum 9.5 s (as in "fallback"): 12 s.
        best = minimum(dtr_hand_max(m; t_GP = 0) for m in case.members)
        @test best == 9.5
        @test dtr_admissible(12.0, case.members[1].config)
        @test result["t_solve_measured_s"] == dtr_measured(best, case.members[1].config) == 12.0
    end
end

@testset "CL52 (h): \"GP not counted\" without gp_timing; t_GP from M1's file, labelled \"M1\" and \"GP time without contention\"; \"UKF not counted\"; provisional in each [closed-loop plan Sec. 2.1, Decision time]" begin
    no_gp, m1 = dtr_case("main_no_gp"), dtr_case("main")
    without = dtr_result(no_gp.report)
    @test dtr_has_labels(without, ["GP not counted", "UKF not counted", "provisional"], ["M1", "GP time without contention"])
    # Without t_GP, D of run cycle 2's first decision at 2 workers is 0.625 + 1.25 + 1.875 = 3.75 s.
    @test dtr_number(dtr_decision(no_gp.report, no_gp.members[2], 2, 1), "D_s") == 3.75
    @test !haskey(without["delay_model"], "t_GP")
    with = dtr_result(m1.report)
    # gp_timing times one prediction alone on one thread (item 4 of "Not as approved", accepted 2026-12-25).
    @test dtr_has_labels(with, ["M1", "GP time without contention", "UKF not counted", "provisional"], ["GP not counted"])
    # t_GP at the chosen 2 workers: 0.0625 + 0.03125 + 0.03125 = 0.125 s (the largest max_s
    # per output at w = 2, summed; not the medians, which are half).
    @test with["delay_model"]["t_GP"] == 0.125
    @test !haskey(with["delay_model"], "t_U")
end

@testset "CL52 (i): the cost-model fit, form (a), on exact dyadic points; c_0 raised over every timed decision; a negative c_r gives no model; under the fallback c_0 raised over the recomputed decision [closed-loop plan question 13; Sec. 2.1, Result and t_solve]" begin
    @testset "the hand coefficients, the raise and the held-out under-predictions" begin
        case = dtr_case("main")
        w2 = case.members[2]
        model = dtr_result(case.report)["delay_model"]
        # Fitted on the chosen 2 workers, timed cycles 1 and 3 (run cycles 2 and 4): rows
        # (1, R, span) = (1, 3, 40), (1, 3, 5), (1, 1, 5), twice; y = 0.5 + 0.25 R + 0.0625 span.
        A = [Float64[1, w2.hand[(c, p)].R, w2.hand[(c, p)].span] for c in (2, 4) for p in 1:3]
        A = permutedims(reduce(hcat, A))
        coefficients = [0.5, 0.25, 0.0625]
        # Forward error of a least-squares solve with zero residual (the row's tolerance).
        tolerance = 8 * cond(A) * eps()
        @test model["form"] == "rounds"
        @test model["workers"] == 2
        fitted = [model["c_0"] - model["c_0_raise_s"], model["c_r"], model["c_N"]]
        @test norm(fitted - coefficients) <= tolerance * norm(coefficients)
        @test get(model, "c_c", 0.0) == 0.0
        # Held out (run cycle 3): residuals +0.25, -0.125, +0.125 s: 2 under-predictions, the
        # largest 0.25 s; the raise covers every timed decision: 0.25 s. A raise and a
        # residual err by at most |(1, R, span)| times the coefficients' bound.
        bound = tolerance * norm(coefficients) * maximum(norm, eachrow(A))
        @test model["held_out_under_predictions"] == 2
        @test abs(model["largest_under_prediction_s"] - 0.25) <= bound
        @test abs(model["c_0_raise_s"] - 0.25) <= bound
        @test abs(model["c_0"] - 0.75) <= bound
    end

    @testset "a negative c_r: no model written, reported" begin
        case = dtr_case("negative")
        result = dtr_result(case.report)
        # y = 2 - 0.25 R + 0.0625 span: c_r = -0.25 < 0 at any worker count.
        @test !haskey(result, "delay_model")
        @test result["delay_model_status"] == "negative coefficient"
        @test result["delay_model_admissible"] === false
        @test result["t_solve_s"] == 5.0
    end

    @testset "under the fallback: c_0 raised further to cover the recomputed decision" begin
        case = dtr_case("fallback")
        w2 = case.members[2]
        model = dtr_result(case.report)["delay_model"]
        A = permutedims(reduce(hcat, [Float64[1, w2.hand[(c, p)].R, w2.hand[(c, p)].span] for c in (2, 4) for p in 1:3]))
        coefficients = [4.4765625, 1 / 128, 0.125]
        tolerance = 8 * cond(A) * eps()
        fitted = [model["c_0"] - model["c_0_raise_s"], model["c_r"], model["c_N"]]
        @test norm(fitted - coefficients) <= tolerance * norm(coefficients)
        # Measured: the largest held-out under-prediction is 0.0625 s (run cycle 3, point 3).
        # Recomputed at span 10 s (run cycle 3, point 2): y^(10) = 2 (0.65625 + 0.3125) +
        # 4.09375 = 6.03125 s against the model's 4.4765625 + 3/128 + 1.25 = 5.75 s: 0.28125 s.
        h = w2.hand[(3, 2)]
        y10 = (h.input + h.estimate) * 10 / h.span + h.search
        model10 = coefficients[1] + coefficients[2] * h.R + coefficients[3] * 10
        @test (y10, y10 - model10) == (6.03125, 0.28125)
        bound = tolerance * norm(coefficients) * norm([1, h.R, 10])
        @test abs(model["c_0_raise_s"] - 0.28125) <= bound
        @test abs(model["c_0"] - (4.4765625 + 0.28125)) <= bound
    end
end

@testset "CL52 (j): the snapshot tool on the report's file, with and without t_solve_s; closed_loop_configs.jl on January snapshots [closed-loop plan Sec. 2.1, Result and t_solve; question 15]" begin
    tool = shared_sandbox(DTR_SNAPSHOT_TOOL)
    @testset "snapshot of $name" for (name, case) in (("a report with t_solve_s", "main"), ("a report without t_solve_s", "g4"))
        directory = dtr_case(case).report
        copy = joinpath(mktempdir(), basename(directory))
        cp(directory, copy)
        provenance_path = joinpath(copy, "provenance.toml")
        provenance = TOML.parsefile(provenance_path)
        provenance["dirty"], provenance["on_origin_main"] = false, true
        chmod(provenance_path, 0o644)
        open(io -> TOML.print(io, provenance), provenance_path, "w")
        output = joinpath(mktempdir(), "closed_loop_t_solve_january.toml")
        @test dtr_refusal(() -> call_sandbox(tool, :main, copy, output)) == ""
        snapshot = TOML.parsefile(output)
        @test snapshot["run_id"] == basename(directory)
        @test snapshot["timing"] == TOML.parsefile(joinpath(copy, "t_solve.toml"))
        if case == "g4"
            @test !haskey(snapshot["timing"], "t_solve_s")
            @test snapshot["timing"]["fallback_target_s"] == 10.0
        else
            @test snapshot["timing"]["t_solve_s"] == 5.0
        end
    end

    # Hand January snapshots: a model that passes check_delay_model at 5 s and at 10 s on
    # phase B's search (budget 20, block 4, 1 worker): 0.5 + 0.125 * 20 + 0.03125 * 40 = 4.25 s.
    model = Dict{String, Any}(
        "form" => "rounds", "c_0" => 0.5, "c_r" => 0.125, "c_c" => 0.0, "c_N" => 0.03125, "c_0_raise_s" => 0.0, "workers" => 1,
        "held_out_under_predictions" => 0, "largest_under_prediction_s" => 0.0, "label" => "",
    )
    entries = (changes::AbstractDict) -> merge(
        Dict{String, Any}(
            "kind" => "w21c", "mode" => "main", "batch" => "batch_closed_loop_w21c_001", "target_s" => 5.0, "margin_s" => 0.5,
            "fallback_target_s" => 10.0, "fallback_margin_s" => 0.5, "t_solve_launch_s" => DTR_T_SOLVE_LAUNCH,
            "t_solve_measured_s" => 10.0, "cl12" => true, "fallback_evaluated" => false,
            "labels" => ["GP not counted", "UKF not counted", "provisional"], "delay_model_admissible" => false,
            "delay_model_status" => "refused", "configurations" => Dict{String, Any}[], "delay_model" => model,
        ), changes,
    )
    cases = [
        ("5 s, model refused: (a') at 5 s", "decision_timing_report_j_main", Dict{String, Any}("t_solve_s" => 5.0, "target" => "target 5 s"), 5.0, false, ""),
        (
            "5 s, model admissible: (d) at 5 s", "decision_timing_report_j_admissible",
            Dict{String, Any}("t_solve_s" => 5.0, "target" => "target 5 s", "delay_model_admissible" => true, "delay_model_status" => "admissible"),
            5.0, true, "",
        ),
        (
            "fails at both targets: (a') at 10 s, \"target, not met\"", "decision_timing_report_j_both",
            Dict{String, Any}("fallback_evaluated" => true, "labels" => ["not qualifying", "provisional"], "delay_model_status" => "not qualifying"),
            10.0, false, "target, not met",
        ),
        (
            "the main report's unconfirmed fallback: (a') at 10 s, \"target, not met\"", "decision_timing_report_j_unconfirmed",
            Dict{String, Any}(
                "t_solve_s" => 10.0, "target" => "fallback 10 s", "confirmed" => false, "fallback_evaluated" => true,
                "delay_model_admissible" => true, "delay_model_status" => "admissible", "labels" => ["fallback, unconfirmed", "provisional"],
            ),
            10.0, false, "target, not met",
        ),
        (
            "a failed confirmation: (a') at 10 s, \"target, not met\"", "decision_timing_report_j_failed",
            Dict{String, Any}("mode" => "confirmation", "main_report" => "decision_timing_report_j_unconfirmed", "confirmed" => false, "fallback_evaluated" => true),
            10.0, false, "target, not met",
        ),
        (
            "a confirmed fallback: 10 s, \"fallback 10 s\", (d)", "decision_timing_report_j_confirmed",
            Dict{String, Any}(
                "mode" => "confirmation", "main_report" => "decision_timing_report_j_unconfirmed", "t_solve_s" => 10.0,
                "target" => "fallback 10 s", "confirmed" => true, "fallback_evaluated" => true, "delay_model_admissible" => true,
                "delay_model_status" => "admissible",
            ),
            10.0, true, "fallback 10 s",
        ),
    ]
    @testset "configs from $name" for (name, run_id, changes, t_solve, modelled, label) in cases
        snapshot = w21c_snapshot(joinpath(mktempdir(), "$run_id.toml"), entries(changes))
        generated = dtr_january_configs(snapshot)
        @test generated.message == ""
        path = joinpath(generated.output, "closed_loop_phase_b_r11.toml")
        text = read(path, String)
        config = TOML.parsefile(path)
        @test occursin("W21c report $run_id", text)
        @test config["timing"]["t_solve"] == config["timing"]["fine"] == config["timing"]["coarse"] == t_solve
        @test (get(config["timing"], "delay", "fixed") == "modelled") == modelled
        @test haskey(config, "delay_model") == modelled
        if modelled
            for key in ("c_0", "c_r", "c_N")
                @test config["delay_model"][key] == model[key]
            end
            @test config["delay_model"]["workers"] == 1
            @test config["delay_model"]["form"] == "rounds"
            @test config["delay_model"]["t_solve_launch"] == DTR_T_SOLVE_LAUNCH
            @test config["delay_model"]["source"] == "W21c report $run_id"
        end
        isempty(label) || @test occursin(label, text)
    end
end

@testset "CL52 (k): a member whose timed cycle starts with a load above w + 2 is flagged [closed-loop plan Sec. 2.1, Load]" begin
    case = dtr_case("main")
    # 4.5 > 2 + 2 in run cycle 3 at 2 workers; exactly 12 = 10 + 2 at 10 workers (not above);
    # 9 > 1 + 2 at 1 worker only in the warm-up cycle.
    @test [dtr_configuration(case.report, "current_b4", w)["load_flag"] for w in (1, 2, 10)] == ["false", "true", "false"]
    @test dtr_result(case.report)["chosen"]["workers"] == 2
end

@testset "CL52 (l): the unlimited-workers bound of each search and the variant's structural bound, by hand [closed-loop plan Sec. 2.1, If 5 s is not met; Scope of the sample]" begin
    case = dtr_case("main_no_gp")
    rows = w21c_rows(joinpath(case.report, "bounds.csv"))
    names = (search::AbstractString, value::Real) ->
    any(r -> r["search"] == search && any(v -> tryparse(Float64, v) == value, values(r)), rows)
    # Unlimited workers, from the 1-worker runs' block_timing.csv, no GP or UKF term: input +
    # estimate + the sum over blocks of the slowest candidate, largest over timed decisions.
    # Current: run cycle 3, point 1: 0.625 + 1.25 + 0.5 + 0.25 = 2.625 s.
    # Variant: run cycle 3, point 1: 0.625 + 1.25 + 0.75 + 0.375 = 3.0 s.
    @test names("current_b4", 2.625)
    @test names("variant_b10", 3.0)
    # Structural, the variant at 10 workers: M = 6 times the largest round (one block at
    # w >= B; 0.5 s), plus the largest input + estimate (1.875 s): 4.875 s.
    @test names("variant_b10", 4.875)
end

@testset "CL52 (m): the 10 s recomputation: input and estimate scaled by the span, a first decision's span kept, a cycle end 5 s longer [closed-loop plan Sec. 2.1, Fallback target 10 s]" begin
    case = dtr_case("m")
    w2 = case.members[2]
    result = dtr_result(case.report)
    @test result["fallback_evaluated"] === true
    for c in 2:DTR_CYCLES
        # Later decision (point 2): D = 0.25 + 0.5 + 3 + 2 * 0.125 = 4.0 s at 5 s; at 10 s the
        # span doubles, input and estimate double: 0.5 + 1 + 3 + 0.25 = 4.75 s.
        later = dtr_decision(case.report, w2, c, 2)
        @test (dtr_number(later, "span_s"), dtr_number(later, "span10_s")) == (5.0, 10.0)
        @test (dtr_number(later, "D_s"), dtr_number(later, "D10_s")) == (4.0, 4.75)
        # First decision (point 1): span 40 s at both spacings, so D = D^(10) = 0.25 + 1 + 3 +
        # 0.25 = 4.5 s.
        first = dtr_decision(case.report, w2, c, 1)
        @test (dtr_number(first, "span_s"), dtr_number(first, "span10_s")) == (40.0, 40.0)
        @test (dtr_number(first, "D_s"), dtr_number(first, "D10_s")) == (4.5, 4.5)
        # Cycle end: last 5 s point 35 s, last 10 s point 30 s; span 40 - 35 + 35 = 40 s at
        # 5 s, 45 s at 10 s; input 0.5 and estimate 1 s scaled by 45/40: 1.6875 s.
        ends = filter(r -> r["call"] == "cycle_end" && r["T1_or_T2"] == "T2", dtr_rows(case.report, "throughput.csv", w2, c))
        at10 = only(filter(r -> dtr_number(r, "span_s") == 45.0, ends))
        @test dtr_number(at10, "cost_s") == (0.5 + 1.0) * 45 / 40 == 1.6875
        @test at10["holds"] == "true"
    end
    # At 10 s the largest D^(10) is point 3's 0.5 + 1 + 3.75 + 0.125 = 5.375 s <= 9.5 s.
    @test dtr_number(dtr_configuration(case.report, "current_b4", 2), "max_D10_s") == 5.375
    @test result["t_solve_s"] == 10.0
end

"""
    dtr_confirmation_members(; changes::AbstractDict = Dict{Tuple{Int, Int}, NamedTuple}(), workers::Tuple = (1, 2), t_solve::Real = 10.0) -> Vector{NamedTuple}

A confirmation batch (Sec. 2.1): the current search at block 4 with `workers` workers at
fine = coarse = t_solve (s), the fallback batch's plant, feed and seed. Per cycle two
decision points, 20 s (span 40 s, 20 blocks of one, input 0.5, estimate 1, search 8 s: D =
9.5 s) and 30 s (span 10 s, two blocks of one, 0.125, 0.25, 2 s: D = 2.375 s); `changes` at
the 2-worker member only.
"""
function dtr_confirmation_members(;
        changes::AbstractDict = Dict{Tuple{Int, Int}, NamedTuple}(), workers::Tuple = (1, 2), t_solve::Real = 10.0,
    )
    search = merge(DTR_CURRENT, (; taus = [20.0, 30.0], blocks = [fill(1, 20), [1, 1]], t_ads = 40.0))
    base = (c::Integer, p::Integer, R::Integer, span::Real) ->
    p == 1 ? (; input = 0.5, estimate = 1.0, search = 8.0) : (; input = 0.125, estimate = 0.25, search = 2.0)
    return [dtr_member(search, w; times = w == 2 ? dtr_with(base, changes) : base, t_solve) for w in workers]
end

"""
    dtr_main_report(root::AbstractString, batch::AbstractString; id::AbstractString = "decision_timing_report_20261230T080000.000Z_0000000", changes::AbstractDict = Dict{String, Any}(), drop::AbstractVector{<:AbstractString} = String[]) -> String

A hand main report `id` in `root` (its t_solve.toml): the 5 s `batch`'s fallback result,
chosen current_b4 at 2 workers, fallback target 10 s and margin 0.5 s, unconfirmed, with
the cost model c_0 = 2, c_r = 0.25, c_N = 0.0625 at 2 workers (no t_GP), admissible: at its
largest round count (20) and span 40 s it gives 2 + 5 + 2.5 = 9.5 s <= 10 s; the entries of
`changes` replace or add to these, and those named in `drop` are left out. Returns its run ID.
"""
function dtr_main_report(
        root::AbstractString, batch::AbstractString; id::AbstractString = "decision_timing_report_20261230T080000.000Z_0000000",
        changes::AbstractDict = Dict{String, Any}(), drop::AbstractVector{<:AbstractString} = String[],
    )
    directory = mkpath(joinpath(root, id))
    result = Dict{String, Any}(
        "kind" => "w21c", "mode" => "main", "batch" => batch, "target_s" => 5.0, "margin_s" => 0.5, "fallback_target_s" => 10.0,
        "fallback_margin_s" => 0.5, "t_solve_launch_s" => DTR_T_SOLVE_LAUNCH, "t_solve_measured_s" => 10.0, "cl12" => true,
        "fallback_evaluated" => true, "labels" => ["GP not counted", "UKF not counted", "fallback, unconfirmed", "provisional"],
        "delay_model_admissible" => true, "delay_model_status" => "admissible", "configurations" => Dict{String, Any}[],
        "t_solve_s" => 10.0, "target" => "fallback 10 s", "confirmed" => false,
        "chosen" => Dict{String, Any}("search" => "current_b4", "block_size" => 4, "workers" => 2),
        "delay_model" => Dict{String, Any}(
            "form" => "rounds", "c_0" => 2.0, "c_r" => 0.25, "c_c" => 0.0, "c_N" => 0.0625, "c_0_raise_s" => 0.0, "workers" => 2,
            "held_out_under_predictions" => 0, "largest_under_prediction_s" => 0.0, "label" => "",
        ),
    )
    merge!(result, changes)
    foreach(key -> delete!(result, key), drop)
    open(io -> TOML.print(io, result), joinpath(directory, "t_solve.toml"), "w")
    provenance = Dict{String, Any}(
        "start_time" => "2026-12-30T08:00:00.000Z", "end_time" => "2026-12-30T08:01:00.000Z", "seed" => 1, "commit" => "0"^40,
        "dirty" => false, "on_origin_main" => true, "hostname" => "synthetic",
    )
    open(io -> TOML.print(io, provenance), joinpath(directory, "provenance.toml"), "w")
    return id
end

@testset "CL52 (n): confirmation mode on a fabricated 10 s batch, its config naming the hand main report [closed-loop plan Sec. 2.1, Confirmation batch]" begin
    fallback = dtr_case("fallback")
    root = fallback.root
    main_report = get!(() -> dtr_main_report(root, fallback.batch), DTR_CACHE, "n_main")
    confirm = (members::AbstractVector{<:NamedTuple}; edit::Function = (b::AbstractString) -> nothing) -> begin
        batch = w21c_batch(root, members)
        edit(batch)
        dtr_report(root, batch; mode = "confirmation", main_report)
    end
    @testset "maxima of exactly 9.5 s: confirmed" begin
        result = dtr_result(confirm(dtr_confirmation_members()))
        @test result["mode"] == "confirmation"
        @test result["main_report"] == main_report
        @test result["confirmed"] === true
        @test result["t_solve_s"] == 10.0
        @test result["target"] == "fallback 10 s"
        # The main report's model on every decision: first 2 + 0.25 * 20 + 0.0625 * 40 = 9.5 s
        # >= 9.5 s; later 2 + 0.5 + 0.625 = 3.125 s >= 2.375 s: no under-prediction.
        @test result["delay_model_admissible"] === true
    end
    @testset "a maximum of 9.500001 s: not confirmed, no t_solve_s, the fallback target in the file" begin
        result = dtr_result(confirm(dtr_confirmation_members(; changes = Dict((3, 1) => (; search = 8.0 + 1.0e-6)))))
        @test result["confirmed"] === false
        @test !haskey(result, "t_solve_s")
        @test result["fallback_target_s"] == 10.0
    end
    @testset "one decision above the main report's cost model: not admissible" begin
        # Run cycle 3, point 2: D = 0.125 + 0.25 + 2.875 = 3.25 s > 3.125 s.
        result = dtr_result(confirm(dtr_confirmation_members(; changes = Dict((3, 2) => (; search = 2.875)))))
        @test result["confirmed"] === true
        @test result["delay_model_admissible"] === false
    end
    @testset "one byte changed in the chosen count's decisions.csv: \"CL12 failed\" and not confirmed" begin
        members = dtr_confirmation_members()
        edit = function (batch::AbstractString)
            path = joinpath(dtr_member_directory(root, batch, members[2].label), "decisions.csv")
            write(path, replace(read(path, String), "0.9375" => "0.9376"; count = 1))
        end
        result = dtr_result(confirm(members; edit))
        @test "CL12 failed" in result["labels"]
        @test result["confirmed"] === false
        @test !haskey(result, "t_solve_s")
    end
    @testset "a 10 s batch at a worker count other than the main report's: refused, naming the worker count" begin
        message = dtr_refusal(() -> confirm(dtr_confirmation_members(; workers = (1, 4))))
        # The count 4 as a whole number next to "workers", not a digit of another value.
        @test occursin(r"workers\D{0,5}(?<![0-9.])4(?![0-9.])|(?<![0-9.])4 workers", message)
    end
    @testset "a batch whose members are at 5 s: refused, naming t_solve" begin
        message = dtr_refusal(() -> dtr_report(root, fallback.batch; mode = "confirmation", main_report))
        @test occursin("t_solve", message)
        # 5 s as with_unit prints it, not the tail of another value such as 0.5 s.
        @test occursin(r"(?<![0-9.])5\.0 s", message)
    end
    # Controller max_dt 0.8 s, not the approved 3 s: check_timing refuses any max_dt above 1 s
    # (and 20 s is off a 3 s grid), so 3 s would be refused for another reason than 10 s.
    @testset "a snapshot without t_solve_s whose fallback target fails check_timing (controller max_dt 0.8 s): refused naming 10 s, nothing written" begin
        for (name, changes) in (
                ("fails at both", Dict{String, Any}("fallback_evaluated" => true)),
                ("failed confirmation", Dict{String, Any}("mode" => "confirmation", "main_report" => main_report, "confirmed" => false)),
            )
            entries = Dict{String, Any}(
                "kind" => "w21c", "mode" => "main", "batch" => fallback.batch, "target_s" => 5.0, "margin_s" => 0.5,
                "fallback_target_s" => 10.0, "fallback_margin_s" => 0.5, "t_solve_launch_s" => DTR_T_SOLVE_LAUNCH,
                "t_solve_measured_s" => 10.0, "cl12" => true, "fallback_evaluated" => false, "labels" => ["provisional"],
                "delay_model_admissible" => false, "delay_model_status" => "not qualifying", "configurations" => Dict{String, Any}[],
            )
            snapshot = w21c_snapshot(joinpath(mktempdir(), "decision_timing_report_n_$(replace(name, ' ' => '_')).toml"), merge(entries, changes))
            generated = dtr_january_configs(snapshot; controller_max_dt = 0.8)
            @test occursin("10.0 s", generated.message)
            @test !isdir(generated.output) || isempty(readdir(generated.output))
            # The same snapshot on phase B's 1 s grid is accepted, at 10 s.
            @test dtr_january_configs(snapshot).message == ""
        end
    end
end

@testset "CL52 (o): CL12's reference is the 1-worker run: a search without a finished 1-worker member fails CL12, and a confirmation batch without one is refused [closed-loop plan Sec. 2.1, Decision independence; Confirmation batch; review of 2026-12-26]" begin
    @testset "main mode, the 1-worker member not run: \"CL12 failed\", no t_solve_s, no cost model" begin
        root = mktempdir()
        members = [m.workers == 1 ? merge(m, (; exitcode = 1)) : m for m in dtr_main_members(; variant = false)]
        not_run = only(m for m in members if m.workers == 1)
        # The launcher records the not-run member's exit as a problem; that one is allowed.
        batch = dtr_edit_batch(root, w21c_batch(root, members)) do record
            record["failed"] = true
            record["problems"] = ["member $(not_run.label): exit code 1, signal 0"]
        end
        result = dtr_result(dtr_report(root, batch; gp = dtr_gp_run(root)))
        @test result["cl12"] === false
        @test "CL12 failed" in result["labels"]
        @test any(d -> occursin("current_b4", d) && occursin("1-worker", d), result["cl12_differences"])
        @test result["not_run"] == [not_run.stem]
        @test !haskey(result, "t_solve_s")
        @test !haskey(result, "delay_model")
        @test !haskey(result, "chosen")
    end
    @testset "confirmation mode, $name: refused, naming the 1-worker reference" for (name, members) in (
            ("only the chosen 2-worker member", dtr_confirmation_members(; workers = (2,))),
            ("the 1-worker member not run", [m.workers == 1 ? merge(m, (; exitcode = 1)) : m for m in dtr_confirmation_members()]),
        )
        fallback = dtr_case("fallback")
        main_report = get!(() -> dtr_main_report(fallback.root, fallback.batch), DTR_CACHE, "n_main")
        batch = w21c_batch(fallback.root, members)
        message = dtr_refusal(() -> dtr_report(fallback.root, batch; mode = "confirmation", main_report))
        @test occursin("1-worker", message)
    end
end

@testset "CL52 (p): confirmation against a main report without a cost model (negative coefficient) decides 10 s from measured times; the GP term is the main report's [closed-loop plan Sec. 2.1, Confirmation batch; review of 2026-12-26]" begin
    fallback = dtr_case("fallback")
    root = fallback.root
    no_model = get!(DTR_CACHE, "p_no_model") do
        dtr_main_report(
            root, fallback.batch; id = "decision_timing_report_20261230T090000.000Z_0000000", drop = ["delay_model"],
            changes = Dict{String, Any}("delay_model_admissible" => false, "delay_model_status" => "negative coefficient"),
        )
    end
    confirm = (members::AbstractVector{<:NamedTuple}; main_report::AbstractString = no_model, gp::Union{Nothing, AbstractString} = nothing) ->
    dtr_report(root, w21c_batch(root, members); mode = "confirmation", main_report, gp)
    @testset "maxima of exactly 9.5 s: confirmed at 10 s, no model, not admissible" begin
        result = dtr_result(confirm(dtr_confirmation_members()))
        @test result["confirmed"] === true
        @test result["t_solve_s"] == 10.0
        @test result["target"] == "fallback 10 s"
        @test !haskey(result, "delay_model")
        @test result["delay_model_admissible"] === false
        @test result["delay_model_status"] == "negative coefficient"
    end
    @testset "a maximum of 9.500001 s: not confirmed, no t_solve_s" begin
        result = dtr_result(confirm(dtr_confirmation_members(; changes = Dict((3, 1) => (; search = 8.0 + 1.0e-6)))))
        @test result["confirmed"] === false
        @test !haskey(result, "t_solve_s")
    end
    @testset "the main report records its gp_timing run, or none" begin
        @test dtr_result(dtr_case("main").report)["gp_timing_run"] == "gp_timing_20261229T000000.000Z_0000000"
        @test !haskey(dtr_result(dtr_case("main_no_gp").report), "gp_timing_run")
    end
    @testset "a [gp] timing_run other than the main report's: refused, naming it" begin
        gp = dtr_gp_run(root)
        with_gp = get!(DTR_CACHE, "p_with_gp") do
            dtr_main_report(
                root, fallback.batch; id = "decision_timing_report_20261230T100000.000Z_0000000",
                changes = Dict{String, Any}("gp_timing_run" => gp),
            )
        end
        # The main report counted no GP; the confirmation config counts one.
        @test occursin(gp, dtr_refusal(() -> confirm(dtr_confirmation_members(); main_report = get!(() -> dtr_main_report(root, fallback.batch), DTR_CACHE, "n_main"), gp)))
        # The main report counted one; the confirmation config counts none.
        @test occursin(gp, dtr_refusal(() -> confirm(dtr_confirmation_members(); main_report = with_gp)))
        # The same run in both: accepted.
        @test dtr_refusal(() -> confirm(dtr_confirmation_members(); main_report = with_gp, gp)) == ""
    end
end

@testset "CL52 (q): batch.toml problems of a finished member, a problem of no member, and a repeated label are refused [closed-loop plan W39; experiments/launch.jl batch_problems; review of 2026-12-26]" begin
    root = mktempdir()
    members = dtr_main_members(; variant = false)
    for (name, edit, expected) in (
            (
                "a finished member recorded dirty", (record::AbstractDict) -> begin
                    record["failed"] = true
                    record["problems"] = ["member $(members[2].label): dirty = true, not false"]
                end, ["dirty = true", members[2].label],
            ),
            (
                "a problem that names no member", (record::AbstractDict) -> begin
                    record["failed"] = true
                    record["problems"] = ["prepare left the tree dirty"]
                end, ["prepare left the tree dirty"],
            ),
            ("a repeated label", (record::AbstractDict) -> push!(record["members"], deepcopy(record["members"][3])), [members[3].label, "more than once"]),
        )
        @testset "$name" begin
            batch = dtr_edit_batch(edit, root, w21c_batch(root, members))
            message = dtr_refusal(() -> dtr_report(root, batch))
            @test all(text -> occursin(text, message), expected)
        end
    end
end

@testset "CL52 (r): a W21c snapshot is refused by phase B's reader and written only to the January file; a January design whose search's block size is not the report's chosen one is refused [closed-loop plan Sec. 2.1, Result and t_solve; W39; review of 2026-12-26]" begin
    entries = Dict{String, Any}(
        "kind" => "w21c", "mode" => "main", "batch" => "batch_closed_loop_w21c_001", "target_s" => 5.0, "margin_s" => 0.5,
        "fallback_target_s" => 10.0, "fallback_margin_s" => 0.5, "t_solve_launch_s" => DTR_T_SOLVE_LAUNCH, "t_solve_measured_s" => 5.0,
        "cl12" => true, "fallback_evaluated" => false, "labels" => ["GP not counted", "UKF not counted", "provisional"],
        "delay_model_admissible" => false, "delay_model_status" => "refused", "configurations" => Dict{String, Any}[],
        "t_solve_s" => 5.0, "target" => "target 5 s",
    )
    @testset "pilot_t_solve (phase B) refuses a W21c snapshot" begin
        design = TOML.parsefile(DTR_DESIGN_B)
        fake = mktempdir()
        mkpath(dirname(joinpath(fake, design["timing"]["design"])))
        cp(joinpath(DTR_ROOT, design["timing"]["design"]), joinpath(fake, design["timing"]["design"]))
        mkpath(joinpath(fake, "tools"))
        w21c_snapshot(joinpath(fake, "tools", "snapshot.toml"), entries)
        timing = Dict{String, Any}("t_solve_from" => "snapshot", "design" => design["timing"]["design"], "snapshot" => "tools/snapshot.toml")
        message = dtr_refusal(() -> Base.invokelatest(sandbox_global(shared_sandbox(DTR_CONFIGS_TOOL), :pilot_t_solve), timing, fake))
        @test occursin("w21c", message)
    end
    @testset "the snapshot tool writes a W21c report only to closed_loop_t_solve_january.toml, and a W21b run never there" begin
        tool = shared_sandbox(DTR_SNAPSHOT_TOOL)
        clean = (directory::AbstractString) -> begin
            copy = joinpath(mktempdir(), basename(directory))
            cp(directory, copy)
            path = joinpath(copy, "provenance.toml")
            provenance = TOML.parsefile(path)
            provenance["dirty"], provenance["on_origin_main"] = false, true
            chmod(path, 0o644)
            open(io -> TOML.print(io, provenance), path, "w")
            copy
        end
        report = clean(dtr_case("main").report)
        output = joinpath(mktempdir(), "closed_loop_t_solve.toml")
        @test occursin("closed_loop_t_solve_january.toml", dtr_refusal(() -> call_sandbox(tool, :main, report, output)))
        @test !isfile(output)
        w21b = mkpath(joinpath(mktempdir(), "decision_timing_20261220T000000.000Z_0000000"))
        timing = Dict{String, Any}("maximum_decision_s" => 1.5, "t_solve_launch_s" => 2.0, "t_solve_s" => 2.0, "repeats" => 10, "discarded" => 2)
        open(io -> TOML.print(io, timing), joinpath(w21b, "t_solve.toml"), "w")
        provenance = Dict{String, Any}("end_time" => "2026-12-20T01:00:00.000Z", "dirty" => false, "on_origin_main" => true)
        open(io -> TOML.print(io, provenance), joinpath(w21b, "provenance.toml"), "w")
        january = joinpath(mktempdir(), "closed_loop_t_solve_january.toml")
        @test occursin("closed_loop_t_solve_january.toml", dtr_refusal(() -> call_sandbox(tool, :main, w21b, january)))
        @test !isfile(january)
    end
    @testset "a January design at block 4 against a snapshot chosen at block $block_size" for (block_size, accepted) in ((10, false), (4, true))
        chosen = Dict{String, Any}("search" => block_size == 4 ? "current_b4" : "variant_b10", "block_size" => block_size, "workers" => 2)
        snapshot = w21c_snapshot(joinpath(mktempdir(), "decision_timing_report_r_b$block_size.toml"), merge(entries, Dict{String, Any}("chosen" => chosen)))
        generated = dtr_january_configs(snapshot)
        if accepted
            @test generated.message == ""
        else
            @test occursin("block_size", generated.message)
            # Both block sizes as whole numbers, not digits of another value.
            @test occursin(r"(?<![0-9.])10(?![0-9.])", generated.message) && occursin(r"(?<![0-9.])4(?![0-9.])", generated.message)
            @test !isdir(generated.output) || isempty(readdir(generated.output))
        end
    end
end

@testset "CL52 (s): a member of the batch not run labels the result \"incomplete batch\" and \"provisional\", naming the member; a complete batch gets neither from this rule [closed-loop plan Sec. 3, t_solve.toml labels; answer of 2026-12-26]" begin
    # A not-run member as the launcher records it: exit code 1, no end_time, its exit a problem.
    not_run_batch = (root::AbstractString, members::AbstractVector{<:NamedTuple}, stems::AbstractVector{<:AbstractString}) -> begin
        marked = [m.stem in stems ? merge(m, (; exitcode = 1, finished = false)) : m for m in members]
        dtr_edit_batch(root, w21c_batch(root, marked)) do record
            record["failed"] = true
            record["problems"] = ["member $(m.label): exit code 1, signal 0" for m in marked if m.stem in stems]
        end
    end
    @testset "main mode, $name not run" for (name, stem, chosen_workers) in (
            ("the chosen search's 2-worker member", "w21c_current_b4_w2", 10),
            ("the other search's 10-worker member", "w21c_variant_b10_w10", 2),
        )
        root = mktempdir()
        batch = not_run_batch(root, dtr_main_members(), [stem])
        result = dtr_result(dtr_report(root, batch; gp = dtr_gp_run(root)))
        @test dtr_has_labels(result, ["incomplete batch", "provisional"], String[])
        @test result["not_run"] == [stem]
        # The fewest-workers choice among the members that ran, which the label marks as unsafe.
        @test result["chosen"]["workers"] == chosen_workers
    end
    @testset "main mode, the complete batch: no \"incomplete batch\" and no not_run" begin
        result = dtr_result(dtr_case("main").report)
        @test dtr_has_labels(result, String[], ["incomplete batch"])
        @test !haskey(result, "not_run")
    end
    @testset "confirmation mode, the profile member not run" begin
        fallback = dtr_case("fallback")
        main_report = get!(() -> dtr_main_report(fallback.root, fallback.batch), DTR_CACHE, "n_main")
        profile = (; label = "w21c_profile-r1", stem = "w21c_profile", config = Dict{String, Any}("seed" => 1), tables = Dict{String, Any}())
        batch = not_run_batch(fallback.root, [dtr_confirmation_members(); profile], ["w21c_profile"])
        result = dtr_result(dtr_report(fallback.root, batch; mode = "confirmation", main_report))
        @test result["confirmed"] === true
        @test dtr_has_labels(result, ["incomplete batch", "provisional"], String[])
        @test result["not_run"] == ["w21c_profile"]
    end
    @testset "confirmation mode, the complete batch: no \"incomplete batch\"" begin
        fallback = dtr_case("fallback")
        main_report = get!(() -> dtr_main_report(fallback.root, fallback.batch), DTR_CACHE, "n_main")
        result = dtr_result(dtr_report(fallback.root, w21c_batch(fallback.root, dtr_confirmation_members()); mode = "confirmation", main_report))
        @test dtr_has_labels(result, String[], ["incomplete batch"])
        @test !haskey(result, "main_not_run")
    end
    @testset "main mode, the 2-worker member died before its run directory: counted as not run" begin
        # The launcher's member_directory! writes run_directory only for exactly one run
        # directory; it records the exit and the missing directory as problems.
        root = mktempdir()
        stem = "w21c_current_b4_w2"
        marked = [m.stem == stem ? merge(m, (; exitcode = 1, finished = false)) : m for m in dtr_main_members()]
        batch = dtr_edit_batch(root, w21c_batch(root, marked)) do record
            record["failed"] = true
            entry = only(e for e in record["members"] if startswith(e["label"], stem * "-"))
            rm(entry["run_directory"]; recursive = true)
            delete!(entry, "run_directory")
            record["problems"] = [
                "member $(entry["label"]): exit code 1, signal 0",
                "member $(entry["label"]): 0 run directories record its label and the batch, not 1: ",
            ]
        end
        result = dtr_result(dtr_report(root, batch; gp = dtr_gp_run(root)))
        @test dtr_has_labels(result, ["incomplete batch", "provisional"], String[])
        @test result["not_run"] == [stem]
        @test result["chosen"]["workers"] == 10
    end
    @testset "confirmation mode, the main report's batch incomplete, the confirmation batch complete: the main report's incompleteness carried" begin
        # A main report whose 5 s batch lacked current_b4 at 2 workers, so it chose 10 workers.
        fallback = dtr_case("fallback")
        root = fallback.root
        main_report = get!(DTR_CACHE, "s_main_incomplete") do
            dtr_main_report(
                root, fallback.batch; id = "decision_timing_report_20261230T080000.000Z_0000001",
                changes = Dict{String, Any}(
                    "labels" => ["GP not counted", "UKF not counted", "incomplete batch", "fallback, unconfirmed", "provisional"],
                    "not_run" => ["w21c_current_b4_w2"],
                    "chosen" => Dict{String, Any}("search" => "current_b4", "block_size" => 4, "workers" => 10),
                    "delay_model" => Dict{String, Any}(
                        "form" => "rounds", "c_0" => 2.0, "c_r" => 0.25, "c_c" => 0.0, "c_N" => 0.0625, "c_0_raise_s" => 0.0,
                        "workers" => 10, "held_out_under_predictions" => 0, "largest_under_prediction_s" => 0.0, "label" => "",
                    ),
                ),
            )
        end
        batch = w21c_batch(root, dtr_confirmation_members(; workers = (1, 10)))
        result = dtr_result(dtr_report(root, batch; mode = "confirmation", main_report))
        @test result["confirmed"] === true
        @test !haskey(result, "not_run")
        @test dtr_has_labels(result, ["incomplete batch", "provisional"], String[])
        @test result["main_not_run"] == ["w21c_current_b4_w2"]
    end
    @testset "the provisional rule: \"incomplete batch\" alone makes a result provisional; none of the triggers does not" begin
        is_provisional = sandbox_global(shared_sandbox(DTR_SCRIPT), :is_provisional)
        @test Base.invokelatest(is_provisional, ["incomplete batch"]) === true
        @test Base.invokelatest(is_provisional, ["CL12 failed", "GP time without contention"]) === false
        @test Base.invokelatest(is_provisional, String[]) === false
    end
end

# Row 11a (Sec. 6; Sec. 3, Row 11a): the UKF members and the UKF term. The UKF members are
# fabricated like the others, with [estimator] kind = "ukf" and filter_updates.csv as
# experiments/closed_loop.jl writes it (FILTER_UPDATE_COLUMNS); the report config's [ukf]
# update_every is the k at which n_U is counted on the timed runs' calls, at the base's
# sampling interval Δs = 1 s.
if !@isdefined(DTR_T_U)
    # t_U(w) (s) of the UKF members of the main batch: the largest input + estimate of a timed
    # call with exactly one update (`dtr_ukf_member`).
    const DTR_T_U = Dict(1 => 0.125, 2 => 0.0625, 10 => 0.015625)
    # The (m) search of Sec. 2.1's 10 s recomputation: four decision points, t_ads 40 s.
    const DTR_M_SEARCH = merge(DTR_CURRENT, (; taus = [20.0, 25.0, 30.0, 35.0], blocks = [[1, 1], [1, 1], [1], [1, 1, 1]], t_ads = 40.0))
    # The (m) carry search: decision points 20, 25, ..., 65 s, realised t_ads 67 s, run with
    # t_bd = t_evac = 15 s (t_bd + t_evac = 30 s).
    const DTR_M4_SEARCH = merge(DTR_CURRENT, (; taus = collect(20.0:5.0:65.0), blocks = [p == 1 ? [1, 1] : [1] for p in 1:10], t_ads = 67.0))
end

"""
    dtr_ukf_member(search::NamedTuple, workers::Integer; t_U::Real, updates::Function, update_every::Integer = 5, t_bd::Real = DTR_T_BD, t_evac::Real = DTR_T_EVAC) -> NamedTuple

A UKF member (Sec. 2.1, UKF members) of `search` at `workers` workers for `w21c_batch`:
`dtr_member` with the stem `w21c_ukf_b<block>_w<workers>`, `[estimator] kind = "ukf"` with
`[estimator.ukf]` (k = `update_every`, the timing inputs of row 11a) and
`filter_updates.csv`: per call, `updates(cycle, call, point)` rows `update` and one row
`estimate` (only the number of update rows per call is read; their steps and times are
placeholders). Times (s): a cycle's first decision input 0.5, estimate 2 (many updates);
every later decision input t_U/4, estimate t_U/4, except run cycle 3's last point, t_U/4
and 3 t_U/4 (sum t_U, the largest one-update call), and the warm-up cycle's point 2, 1 and
1 (one update, not timed); search 1; cycle ends input 0.5, estimate 1. So t_U(w) = `t_U`.
"""
function dtr_ukf_member(
        search::NamedTuple, workers::Integer; t_U::Real, updates::Function, update_every::Integer = 5,
        t_bd::Real = DTR_T_BD, t_evac::Real = DTR_T_EVAC,
    )
    last_point = length(search.taus)
    times = (c::Integer, p::Integer, R::Integer, span::Real) ->
    if p == 1
        (; input = 0.5, estimate = 2.0, search = 1.0)
    elseif (c, p) == (DTR_WARMUP, 2)
        (; input = 1.0, estimate = 1.0, search = 1.0)
    elseif (c, p) == (3, last_point)
        (; input = t_U / 4, estimate = 3 * t_U / 4, search = 1.0)
    else
        (; input = t_U / 4, estimate = t_U / 4, search = 1.0)
    end
    member = dtr_member(search, workers; times, t_bd, t_evac)
    stem = "w21c_ukf_b$(search.block_size)_w$workers"
    ncells = member.config["controller"]["numerics"]["ncells"]
    member.config["estimator"] = Dict{String, Any}(
        "kind" => "ukf",
        "ukf" => Dict{String, Any}(
            "alpha" => sqrt(3 / (6 * ncells)), "beta" => 2.0, "kappa" => 0.0, "update_every" => update_every,
            "noise" => Dict{String, Any}(
                "P0" => [1.0e-4, 1.0e-4, 1.0e-4, 1.0e-4, 1.0, 1.0], "R_v_rate" => [1.0e-6, 1.0e-6, 1.0e-6, 1.0e-6, 1.0e-2, 1.0e-2],
                "R_n" => [fill(1.0e-4, 2); fill(1.0e6, 2); fill(1.0, 10)],
            ),
        ),
    )
    rows = Dict{String, Any}[]
    for c in 1:DTR_CYCLES
        for (call, p, tau) in [[("decision", p, tau) for (p, tau) in enumerate(search.taus)]; ("cycle_end", 0, 0.0)]
            n = updates(c, call, p)
            for j in 1:n
                at_tau = call == "decision" && j == n
                push!(
                    rows, Dict{String, Any}(
                        "cycle" => c, "call" => call, "point" => p, "row" => "update", "step" => at_tau ? "ads" : "bd",
                        "t_s" => at_tau ? tau : Float64(j), "dt_s" => 5.0, "used" => 14, "unavailable" => 0,
                    ),
                )
            end
            push!(
                rows, Dict{String, Any}(
                    "cycle" => c, "call" => call, "point" => p, "row" => "estimate", "step" => call == "decision" ? "ads" : "press",
                    "t_s" => tau, "dt_s" => "", "used" => "", "unavailable" => "",
                ),
            )
        end
    end
    columns = collect(String, sandbox_global(shared_sandbox(DTR_LOOP_SCRIPT), :FILTER_UPDATE_COLUMNS))
    member.tables["filter_updates.csv"] = (columns, rows)
    return merge(member, (; label = "$stem-r1", stem, t_U))
end

"""
    dtr_ukf_case(name::AbstractString) -> NamedTuple

The fabricated batch and report of row 11a's case `name`, built once per session: `(; root,
batch, members, report)` (`message` in place of `report` for "none", the refusal). Cases:
"main" (`dtr_main_members` with UKF members at 1, 2 and 10 workers, M1 gp_timing, `[ukf]
update_every = 5`), "cl12" (as "main", one byte changed in the 2-worker UKF member's
estimates.csv), "partial" (the current search at 1, 2 and 10 workers, UKF members at 1 and
2 only), "none" (no UKF member, `[ukf]` given), "m" (Sec. 2.1's 10 s recomputation with
the UKF member present, t_U 0.25 s, k Δs = 5 s), "m4" (the carry at k = 4, Δs = 1 s), and
the gap fixes of row 11a: "cl12_filter" (as "main", one byte changed in the 2-worker UKF
member's filter_updates.csv, G6), "no_table" (as "main" without `[ukf]`, the refusal, G2)
and "no_one_update" (as "main", no timed call of a UKF member with exactly one update, G7);
and from the review of row 11a: "w1_not_run" (as "main", the 1-worker UKF member not run
as the launcher records it) and "t_solve_other" (as "main", the 2-worker UKF member at
t_solve = 6 s, the refusal).
"""
function dtr_ukf_case(name::AbstractString)
    return get!(DTR_CACHE, "ukf_$name") do
        root = mktempdir()
        ukf = Dict{String, Any}("update_every" => name == "m4" ? 4 : 5)
        # UF19 at Δs = 1 s, k = 5 on DTR_CURRENT (taus 20, 25, 30 s; t_ads 37.5 s; t_bd 15 s,
        # t_evac 20 s): run cycle 1's first call, press (0, 20] and ads (0, 20], 40 samples
        # from count 0: 8 updates (the 40th by count and at tau); each later call (tau - 5,
        # tau], 5 samples: 1; the cycle end, ads (30, 37.5] (7 samples) + 15 + 20 = 42
        # samples: 8 updates, count 2 carried; the next first call, 40 samples from 2:
        # updates at samples 3, 8, ..., 38 and at tau (40): 9.
        current = (c::Integer, call::AbstractString, p::Integer) -> call == "cycle_end" ? 8 : p == 1 ? (c == 1 ? 8 : 9) : 1
        if name in ("main", "cl12", "cl12_filter", "no_table", "no_one_update", "w1_not_run", "t_solve_other")
            # "no_one_update": every UKF member alike (so CL12 holds among them), the warm-up
            # cycle as UF19 counts it and every timed later call with two update rows, so no
            # timed call has exactly one update (not UF19's count at k = 5; the report reads
            # only the number of update rows per call for t_U).
            updates = name == "no_one_update" ?
                (c::Integer, call::AbstractString, p::Integer) -> c <= DTR_WARMUP ? current(c, call, p) : call == "cycle_end" ? 8 : p == 1 ? 9 : 2 :
                current
            members = [
                dtr_main_members();
                [dtr_ukf_member(DTR_CURRENT, w; t_U = DTR_T_U[w], updates) for w in (1, 2, 10)]
            ]
            if name == "t_solve_other"
                # The 2-worker UKF member as if generated from a design at a 6 s target.
                for key in ("fine", "coarse", "t_solve")
                    members[end - 1].config["timing"][key] = 6.0
                end
            end
            if name == "w1_not_run"
                # As the launcher records a member that did not run (CL52 (s)): exit code 1,
                # no end_time, its exit a problem of the batch.
                stem = members[end - 2].stem
                members = [m.stem == stem ? merge(m, (; exitcode = 1, finished = false)) : m for m in members]
                batch = dtr_edit_batch(root, w21c_batch(root, members)) do record
                    record["failed"] = true
                    record["problems"] = ["member $(m.label): exit code 1, signal 0" for m in members if m.stem == stem]
                end
            else
                batch = w21c_batch(root, members)
            end
            if name == "t_solve_other"
                message = dtr_refusal(() -> dtr_report(root, batch; gp = dtr_gp_run(root), ukf))
                return (; root, batch, members, message)
            elseif name == "cl12"
                directory = dtr_member_directory(root, batch, members[end - 1].label)
                text = read(joinpath(directory, "estimates.csv"), String)
                # One byte: the first estimated gas CO2 inventory 1.0 becomes 1.5.
                write(joinpath(directory, "estimates.csv"), replace(text, ",1.0," => ",1.5,"; count = 1))
            elseif name == "cl12_filter"
                directory = dtr_member_directory(root, batch, members[end - 1].label)
                text = read(joinpath(directory, "filter_updates.csv"), String)
                # One byte: the first update's measurement count 14 becomes 15 (the number of
                # update rows per call, and so t_U, unchanged).
                write(joinpath(directory, "filter_updates.csv"), replace(text, ",14," => ",15,"; count = 1))
            elseif name == "no_table"
                message = dtr_refusal(() -> dtr_report(root, batch; gp = dtr_gp_run(root)))
                return (; root, batch, members, message)
            end
            return (; root, batch, members, report = dtr_report(root, batch; gp = dtr_gp_run(root), ukf))
        elseif name == "partial"
            members = [
                dtr_main_members(; variant = false);
                [dtr_ukf_member(DTR_CURRENT, w; t_U = DTR_T_U[w], updates = current) for w in (1, 2)]
            ]
            batch = w21c_batch(root, members)
            return (; root, batch, members, report = dtr_report(root, batch; gp = dtr_gp_run(root), ukf))
        elseif name == "none"
            members = dtr_main_members(; variant = false)
            batch = w21c_batch(root, members)
            message = dtr_refusal(() -> dtr_report(root, batch; gp = dtr_gp_run(root), ukf))
            return (; root, batch, members, message)
        elseif name == "m"
            # As dtr_case("m"): point 1 (span 40 s) input 0.25, estimate 1, search 3 s; points
            # 2-4 input 0.25, estimate 0.5, search 3, 3.75, 0.5 s; R = 2, 2, 1, 3. UF19 at k = 5
            # on the UKF members: the cycle end, ads (35, 40] + 15 + 20 = 40 samples, 8
            # updates, count 0 carried; every first call 8, every later call 1.
            times = (c::Integer, p::Integer, R::Integer, span::Real) ->
            (; input = 0.25, estimate = p == 1 ? 1.0 : 0.5, search = (3.0, 3.0, 3.75, 0.5)[p])
            updates = (c::Integer, call::AbstractString, p::Integer) -> call == "cycle_end" ? 8 : p == 1 ? 8 : 1
            members = [
                [dtr_member(DTR_M_SEARCH, w; times) for w in (1, 2)];
                [dtr_ukf_member(DTR_M_SEARCH, w; t_U = 0.25, updates) for w in (1, 2)]
            ]
            batch = w21c_batch(root, members)
            return (; root, batch, members, report = dtr_report(root, batch; gp = dtr_gp_run(root), ukf))
        elseif name == "m4"
            # Point 1 (span 40 s, R = 2) input 0.25, estimate 1, search 3 s; points 2-10 (R =
            # 1) input 0.25, estimate 0.5, search 3 s. The UKF members run at k = 5: the cycle
            # end, ads (65, 67] + 15 + 15 = 32 samples, 6 updates, count 2 carried; the next
            # first call, 40 samples from 2: 9 (8 in run cycle 1, from 0); later calls 1.
            times = (c::Integer, p::Integer, R::Integer, span::Real) ->
            (; input = 0.25, estimate = p == 1 ? 1.0 : 0.5, search = 3.0)
            updates = (c::Integer, call::AbstractString, p::Integer) -> call == "cycle_end" ? 6 : p == 1 ? (c == 1 ? 8 : 9) : 1
            members = [
                [dtr_member(DTR_M4_SEARCH, w; times, t_bd = 15.0, t_evac = 15.0) for w in (1, 2)];
                [dtr_ukf_member(DTR_M4_SEARCH, w; t_U = 0.25, updates, t_bd = 15.0, t_evac = 15.0) for w in (1, 2)]
            ]
            batch = w21c_batch(root, members)
            return (; root, batch, members, report = dtr_report(root, batch; gp = dtr_gp_run(root), ukf))
        end
        error("unknown case $name")
    end
end

@testset "CL52 (a), UKF member: one byte changed in the 2-worker UKF member's estimates.csv: \"CL12 failed\", and no t_solve_s and no cost model for the whole result [closed-loop plan Sec. 2.1, Decision independence, UKF members; Sec. 6, row 11a]" begin
    counted, failed = dtr_result(dtr_ukf_case("main").report), dtr_result(dtr_ukf_case("cl12").report)
    # Precondition: the same batch unchanged holds CL12 and gives a result.
    @test counted["cl12"] === true && haskey(counted, "t_solve_s")
    @test failed["cl12"] === false
    @test "CL12 failed" in failed["labels"]
    @test any(d -> startswith(d, "w21c_ukf_b4_w2: estimates.csv"), get(failed, "cl12_differences", String[]))
    @test !haskey(failed, "t_solve_s")
    @test !haskey(failed, "delay_model")
    @test !haskey(failed, "chosen")
    @test all(in(keys(failed)), DTR_ALWAYS)
end

@testset "CL52 (c), UKF term: D_k = input + estimate + search + R t_GP + n_U t_U(w), n_U by UF19 (9 in a timed cycle's first decision after a carry of 2, 1 in a later one), t_U(w) from the UKF member at w [closed-loop plan Sec. 2.1, Decision time; filter plan UF19; Sec. 6, row 11a]" begin
    case = dtr_ukf_case("main")
    w1, w2, w10 = case.members[1:3]
    # Run cycle 2, point 1: n_U = 9 (`dtr_ukf_case`). At w = 2: 4.125 + 9 * 1/16 = 4.6875 s; at
    # w = 10: 4.0 + 9 * 1/64 = 4.140625 s (the hand sums of CL52 (c) plus the UKF term).
    for (member, ukf_s, D) in ((w2, 0.5625, 4.6875), (w10, 0.140625, 4.140625))
        row = dtr_decision(case.report, member, 2, 1)
        @test row["n_U"] == "9"
        @test dtr_number(row, "ukf_s") == ukf_s
        @test dtr_number(row, "D_s") == D
    end
    for member in (w1, w2, w10), c in 2:DTR_CYCLES, p in eachindex(DTR_CURRENT.taus)
        n_U = p == 1 ? 9 : 1
        row = dtr_decision(case.report, member, c, p)
        @test row["n_U"] == string(n_U)
        @test dtr_number(row, "D_s") == dtr_hand_D(member, c, p; t_GP = DTR_T_GP[member.workers]) + n_U * DTR_T_U[member.workers]
    end
end

@testset "CL52 (h), UKF counted: with [ukf] and a UKF member at every worker count, no \"UKF not counted\"; t_U of the fitted worker count in [delay_model]; provisional (M1) [closed-loop plan Sec. 2.1, Decision time; Sec. 6, row 11a]" begin
    result = dtr_result(dtr_ukf_case("main").report)
    @test dtr_has_labels(result, ["M1", "GP time without contention", "provisional"], ["UKF not counted", "GP not counted"])
    # The choice is 10 workers ((v)), so the model is fitted there: t_U(10) = 1/64 s.
    @test get(get(result, "delay_model", Dict()), "workers", nothing) == 10
    @test get(get(result, "delay_model", Dict()), "t_U", nothing) == DTR_T_U[10]
end

@testset "CL52 (m), UKF member present: n_U = 1 at 5 s and 2 at 10 s in a later decision, 8 at both in a first one; D = 4.25 and 5.25 s, 6.5 s at both; the cycle end's count 8 at 5 s and 9 at 10 s [closed-loop plan Sec. 2.1, Fallback target 10 s; filter plan UF19; Sec. 6, row 11a]" begin
    case = dtr_ukf_case("m")
    w2 = case.members[2]
    result = dtr_result(case.report)
    @test result["fallback_evaluated"] === true
    for c in 2:DTR_CYCLES
        # Later decision (point 2), t_GP 0.125 s, t_U 0.25 s: (20, 25] has 5 samples, one
        # update at tau; at 10 s (20, 30] has 10, updates at 25 and 30. D = 0.25 + 0.5 + 3 +
        # 0.25 + 0.25 = 4.25 s; D^(10) = 0.5 + 1 + 3 + 0.25 + 2 * 0.25 = 5.25 s.
        later = dtr_decision(case.report, w2, c, 2)
        @test (later["n_U"], later["n_U10"]) == ("1", "2")
        @test dtr_number(later, "ukf_s") == 0.25
        @test (dtr_number(later, "D_s"), dtr_number(later, "D10_s")) == (4.25, 5.25)
        # First decision: the cycle end before it (40 samples at 5 s, 45 at 10 s) carries 0
        # at both, so 40 samples give 8 updates: D = D^(10) = 0.25 + 1 + 3 + 0.25 + 2 = 6.5 s.
        first = dtr_decision(case.report, w2, c, 1)
        @test (first["n_U"], first["n_U10"]) == ("8", "8")
        @test (dtr_number(first, "D_s"), dtr_number(first, "D10_s")) == (6.5, 6.5)
        # Cycle end: 40 samples, 8 updates at 5 s (span 40 s, cost 1.5 + 8 * 0.25 = 3.5 s);
        # 45 samples, 9 updates at 10 s (span 45 s, cost 1.5 * 45/40 + 9 * 0.25 = 3.9375 s).
        ends = filter(r -> r["call"] == "cycle_end" && r["T1_or_T2"] == "T2", dtr_rows(case.report, "throughput.csv", w2, c))
        at5 = only(filter(r -> dtr_number(r, "span_s") == 40.0, ends))
        at10 = only(filter(r -> dtr_number(r, "span_s") == 45.0, ends))
        @test dtr_number(at5, "cost_s") == 3.5
        @test dtr_number(at10, "cost_s") == 3.9375
    end
    # At 10 s the largest D^(10) is the first decision's 6.5 s <= 9.5 s.
    @test dtr_number(dtr_configuration(case.report, "current_b4", 2), "max_D10_s") == 6.5
    @test result["t_solve_s"] == 10.0
end

@testset "CL52 (m), carry at k = 4, Δs = 1 s: the cycle end counts 32 samples at 5 s and 37 at 10 s, carrying 0 and 1, so the next first decision has n_U = 10 at 5 s and 11 at 10 s [closed-loop plan Sec. 2.1, Fallback target 10 s; filter plan UF19; Sec. 6, row 11a]" begin
    case = dtr_ukf_case("m4")
    w2 = case.members[2]
    @test dtr_result(case.report)["fallback_evaluated"] === true
    for c in 2:DTR_CYCLES
        # t_press 20 s, start 20 s; last 5 s point 65 s, last 10 s point 60 s; realised t_ads
        # 67 s, t_bd + t_evac 30 s. Cycle end at 5 s: (65, 67] + 30 = 32 samples, 8 updates,
        # count 0; the first call's 40 samples from 0: updates at 4, 8, ..., 40: 10. At 10 s:
        # (60, 67] + 30 = 37 samples, 9 updates, count 1; 40 samples from 1: updates at 3, 7,
        # ..., 39 and at tau (40): 11. D = 0.25 + 1 + 3 + 2 * 0.125 + 10 * 0.25 = 7.0 s,
        # D^(10) = 4.5 + 11 * 0.25 = 7.25 s (span 40 s at both).
        first = dtr_decision(case.report, w2, c, 1)
        @test (first["n_U"], first["n_U10"]) == ("10", "11")
        @test (dtr_number(first, "D_s"), dtr_number(first, "D10_s")) == (7.0, 7.25)
        # Later decisions: 5 samples, updates at the 4th and at tau: 2; at 10 s, 10 samples,
        # updates at the 4th, 8th and at tau: 3. D = 0.25 + 0.5 + 3 + 0.125 + 2 * 0.25 =
        # 4.375 s; D^(10) = 0.5 + 1 + 3 + 0.125 + 3 * 0.25 = 5.375 s.
        for p in 2:10
            later = dtr_decision(case.report, w2, c, p)
            @test (later["n_U"], later["n_U10"]) == ("2", "3")
            @test (dtr_number(later, "D_s"), dtr_number(later, "D10_s")) == (4.375, 5.375)
        end
        # T2: at 5 s span 32 s, cost 1.5 + 8 * 0.25 = 3.5 s; at 10 s span 37 s, cost
        # 1.5 * 37/32 + 9 * 0.25 = 3.984375 s.
        ends = filter(r -> r["call"] == "cycle_end" && r["T1_or_T2"] == "T2", dtr_rows(case.report, "throughput.csv", w2, c))
        @test dtr_number(only(filter(r -> dtr_number(r, "span_s") == 32.0, ends)), "cost_s") == 3.5
        @test dtr_number(only(filter(r -> dtr_number(r, "span_s") == 37.0, ends)), "cost_s") == 3.984375
    end
end

@testset "CL52 (t): report_settings accepts [ukf] update_every and refuses a missing, unknown or non-positive entry naming it; [ukf] on a batch without UKF members is refused naming the batch [Sec. 3, Row 11a, approved 2026-12-27]" begin
    report_settings = sandbox_global(shared_sandbox(DTR_SCRIPT), :report_settings)
    settings_message = (ukf::AbstractDict) -> dtr_refusal(
        () -> Base.invokelatest(
            report_settings, TOML.parsefile(dtr_report_config(joinpath(mktempdir(), "report.toml"), "batch_closed_loop_w21c_001"; ukf)),
        ),
    )
    @test settings_message(Dict("update_every" => 5)) == ""
    for (named, ukf) in (("update_every", Dict{String, Any}()), ("gamma", Dict("update_every" => 5, "gamma" => 1)), ("update_every", Dict("update_every" => 0)))
        message = settings_message(ukf)
        @test occursin(named, message)
        @test !occursin("follow-up commit", message)
    end
    none = dtr_ukf_case("none")
    @test occursin(none.batch, none.message)
    @test occursin("UKF", none.message)
end

@testset "CL52 (u): t_U(w) is the largest input + estimate of a UKF member's timed one-update call (ukf_timing.csv); the UKF members stay out of configurations.csv and decision_times.csv; their own T1 and T2 rows are measured [Sec. 2.1, UKF members; Sec. 3, Row 11a, approved 2026-12-27]" begin
    case = dtr_ukf_case("main")
    ukf_members = case.members[(end - 2):end]
    rows = w21c_rows(joinpath(case.report, "ukf_timing.csv"))
    for member in ukf_members
        row = only(filter(r -> r["member"] in (member.stem, member.label), rows))
        # 6 timed one-update calls (points 2 and 3 of run cycles 2-4); the largest, run cycle
        # 3's last point, t_U/4 + 3 t_U/4 = t_U. Excluded: the warm-up call of 2 s (one
        # update) and the first decisions of 2.5 s (9 updates).
        @test parse(Int, row["workers"]) == member.workers
        @test dtr_number(row, "t_U_s") == DTR_T_U[member.workers]
        @test row["one_update_calls"] == "6"
    end
    stems = Set(m.stem for m in ukf_members)
    @test !any(r -> r["name"] in stems, w21c_rows(joinpath(case.report, "configurations.csv")))
    @test !any(r -> r["member"] in stems || occursin("ukf", r["member"]), w21c_rows(joinpath(case.report, "decision_times.csv")))
    # The 2-worker UKF member, run cycle 2: T1 at point 1, 0.5 + 2 = 2.5 s over 40 s; T2,
    # 0.5 + 1 = 1.5 s over 37.5 - 30 + 15 + 20 = 42.5 s, measured with no added term.
    w2 = ukf_members[2]
    throughput = dtr_rows(case.report, "throughput.csv", w2, 2)
    t1 = only(filter(r -> r["call"] == "decision" && r["point"] == "1", throughput))
    @test (t1["T1_or_T2"], dtr_number(t1, "span_s"), dtr_number(t1, "cost_s"), t1["holds"]) == ("T1", 40.0, 2.5, "true")
    t2 = only(filter(r -> r["call"] == "cycle_end", throughput))
    @test (t2["T1_or_T2"], dtr_number(t2, "span_s"), dtr_number(t2, "cost_s"), t2["holds"]) == ("T2", 42.5, 1.5, "true")
    result = dtr_result(case.report)
    @test get(result, "ukf_update_every", nothing) == 5
    @test get(result, "ukf_members_update_every", nothing) == 5
end

@testset "CL52 (v): T1 and T2 with the UKF term, and the criterion on D with it: 2 workers no longer qualify (4.9375 s), 10 workers do (4.390625 s) and are chosen [closed-loop plan Sec. 2.1, Throughput, Criterion; Sec. 3, Row 11a, approved 2026-12-27]" begin
    case = dtr_ukf_case("main")
    w2 = case.members[2]
    throughput = dtr_rows(case.report, "throughput.csv", w2, 2)
    row = (call::AbstractString, point::AbstractString) -> only(filter(r -> r["call"] == call && r["point"] == point, throughput))
    # T1, run cycle 2: point 1, 0.625 + 1.25 + 9 * 1/16 = 2.4375 s over 40 s; point 2,
    # 0.078125 + 0.15625 + 1/16 = 0.296875 s over 5 s. T2: 0.5 + 1 + 8 * 1/16 = 2.0 s (the
    # cycle end's 42 samples give 8 updates) over 42.5 s.
    @test (dtr_number(row("decision", "1"), "cost_s"), dtr_number(row("decision", "2"), "cost_s")) == (2.4375, 0.296875)
    @test (dtr_number(row("cycle_end", ""), "cost_s"), dtr_number(row("cycle_end", ""), "span_s")) == (2.0, 42.5)
    # Max D: 4.375 + 9/16 = 4.9375 s at 2 workers, 4.25 + 9/64 = 4.390625 s at 10 (run cycle
    # 3's first decision in each; CL52 (e) without the UKF term chose 2 workers).
    two, ten = dtr_configuration(case.report, "current_b4", 2), dtr_configuration(case.report, "current_b4", 10)
    @test (dtr_number(two, "max_D_s"), two["qualifies"]) == (4.9375, "false")
    @test (dtr_number(ten, "max_D_s"), ten["qualifies"]) == (4.390625, "true")
    result = dtr_result(case.report)
    @test get(result, "chosen", nothing) == Dict("search" => "current_b4", "block_size" => 4, "workers" => 10)
    @test get(result, "t_solve_s", nothing) == 5.0
end

@testset "CL52 (w): bounds.csv with the UKF term: unlimited workers 3.265625 s (current) and 3.640625 s (variant), the variant's structural bound at 10 workers 6.515625 s [closed-loop plan Sec. 2.1, If 5 s is not met; Scope of the sample; Sec. 3, Row 11a, approved 2026-12-27]" begin
    case = dtr_ukf_case("main")
    rows = w21c_rows(joinpath(case.report, "bounds.csv"))
    names = (search::AbstractString, value::Real) ->
    any(r -> r["search"] == search && any(v -> tryparse(Float64, v) == value, values(r)), rows)
    # Unlimited, run cycle 3, point 1, t_GP(10) 0.25 s, t_U(10) 1/64 s, n_U 9: current
    # 0.625 + 1.25 + 0.5 + 0.25 + 2 * 0.25 + 9/64 = 3.265625 s; variant 0.625 + 1.25 + 0.75 +
    # 0.375 + 2 * 0.25 + 9/64 = 3.640625 s.
    @test names("current_b4", 3.265625)
    @test names("variant_b10", 3.640625)
    # Structural, the variant at 10 workers: 6 * (0.5 + 0.25) + 1.875 + 9/64 = 6.515625 s.
    @test names("variant_b10", 6.515625)
end

@testset "CL52 (x): [ukf] with UKF members at 1 and 2 workers only, timed members at 1, 2 and 10: \"UKF not counted\" for the whole result, provisional, ukf_s and n_U empty, no t_U [Sec. 3, Row 11a, approved 2026-12-27]" begin
    case = dtr_ukf_case("partial")
    result = dtr_result(case.report)
    @test dtr_has_labels(result, ["UKF not counted", "provisional"], String[])
    @test !haskey(get(result, "delay_model", Dict()), "t_U")
    for member in case.members[1:3]
        row = dtr_decision(case.report, member, 2, 1)
        @test (row["ukf_s"], row["n_U"]) == ("", "")
    end
end

# Row 11a's gap fixes (user, 2026-12-27: "yes, go ahead with row 11a including the gap
# fixes"; Sec. 3, Row 11a, G1-G8).
@testset "CL52 (a), UKF member's filter_updates.csv: one byte changed in the 2-worker UKF member's filter_updates.csv: \"CL12 failed\", and no t_solve_s and no cost model for the whole result [closed-loop plan Sec. 2.1, Decision independence, UKF members; Sec. 3, Row 11a, gap fix G6]" begin
    counted, failed = dtr_result(dtr_ukf_case("main").report), dtr_result(dtr_ukf_case("cl12_filter").report)
    # Precondition: the same batch unchanged holds CL12 and gives a result.
    @test counted["cl12"] === true && haskey(counted, "t_solve_s")
    @test failed["cl12"] === false
    @test "CL12 failed" in failed["labels"]
    @test any(d -> startswith(d, "w21c_ukf_b4_w2: filter_updates.csv"), get(failed, "cl12_differences", String[]))
    @test !haskey(failed, "t_solve_s")
    @test !haskey(failed, "delay_model")
    @test !haskey(failed, "chosen")
    @test all(in(keys(failed)), DTR_ALWAYS)
end

@testset "CL52 (m), UKF member present, T1 rows: a later decision's T1 at 5 s 0.75 + 1 * 0.25 = 1.0 s over 5 s, at 10 s 2 * 0.75 + 2 * 0.25 = 2.0 s over 10 s [closed-loop plan Sec. 2.1, Throughput, Fallback target 10 s; filter plan UF19; Sec. 3, Row 11a, gap fix G3]" begin
    case = dtr_ukf_case("m")
    w2 = case.members[2]
    for c in 2:DTR_CYCLES
        rows = filter(r -> r["call"] == "decision" && r["point"] == "2" && r["T1_or_T2"] == "T1", dtr_rows(case.report, "throughput.csv", w2, c))
        at5 = only(filter(r -> dtr_number(r, "spacing_s") == 5.0, rows))
        at10 = only(filter(r -> dtr_number(r, "spacing_s") == 10.0, rows))
        # Point 2: input 0.25 s and estimate 0.5 s over 5 s, t_U 0.25 s. At 5 s, n_U = 1:
        # 0.75 + 0.25 = 1.0 s. At 10 s, input and estimate doubled and n_U10 = 2:
        # 2 * 0.75 + 2 * 0.25 = 2.0 s.
        @test (dtr_number(at5, "span_s"), dtr_number(at5, "cost_s"), at5["holds"]) == (5.0, 1.0, "true")
        @test (dtr_number(at10, "span_s"), dtr_number(at10, "cost_s"), at10["holds"]) == (10.0, 2.0, "true")
    end
end

@testset "CL52 (t), the kept template and a batch with UKF members: the template without [ukf], as its batch skips the UKF members, accepted by report_settings; the smoke config without [ukf]; a report config without [ukf] on a batch with UKF members refused naming the batch [Sec. 3, Row 11a, gap fix G2; UKF gate failed, user 2026-12-29]" begin
    report_settings = sandbox_global(shared_sandbox(DTR_SCRIPT), :report_settings)
    template = TOML.parsefile(joinpath(DTR_ROOT, "experiments", "configs", "decision_timing_report.toml"))
    # The W21c batch skips its UKF members (user, 2026-12-29), so the template has no [ukf]:
    # the report refuses [ukf] on a batch without UKF members.
    @test !haskey(template, "ukf")
    batch = TOML.parsefile(joinpath(DTR_ROOT, "experiments", "configs", "closed_loop", "w21c", "batch", "closed_loop_w21c.toml"))
    batch_configs = [member["config"] for phase in batch["phases"] for member in phase["members"]]
    run_list = TOML.parsefile(joinpath(DTR_ROOT, "experiments", "configs", "closed_loop", "w21c", "run_list.toml"))
    ukf_configs = [entry["config"] for entry in run_list["members"] if entry["kind"] == "ukf"]
    # Precondition: the run list still lists the UKF members, so the check below can fail.
    @test length(ukf_configs) == 5
    @test isempty(intersect(batch_configs, ukf_configs))
    @test dtr_refusal(() -> Base.invokelatest(report_settings, template)) == ""
    # The smoke batch has no UKF members (Sec. 3, Row 11a), so its config has no [ukf].
    @test !haskey(TOML.parsefile(joinpath(DTR_ROOT, "experiments", "configs", "decision_timing_report_smoke.toml")), "ukf")
    refused = dtr_ukf_case("no_table")
    @test occursin(refused.batch, refused.message)
    @test occursin("[ukf]", refused.message)
end

@testset "CL52 (x), no timed one-update call: UKF members whose timed calls all have two or more updates leave t_U undefined: \"UKF not counted\" and provisional, ukf_s and n_U empty, no t_U, CL12 holding [Sec. 3, Row 11a, gap fix G7]" begin
    case = dtr_ukf_case("no_one_update")
    result = dtr_result(case.report)
    @test result["cl12"] === true
    @test dtr_has_labels(result, ["UKF not counted", "provisional"], String[])
    @test !haskey(get(result, "delay_model", Dict()), "t_U")
    for member in case.members[1:3]
        row = dtr_decision(case.report, member, 2, 1)
        @test (row["ukf_s"], row["n_U"]) == ("", "")
    end
    # Each UKF member: no t_U, no one-update call counted (the warm-up's excluded).
    rows = w21c_rows(joinpath(case.report, "ukf_timing.csv"))
    for member in case.members[(end - 2):end]
        row = only(filter(r -> r["member"] in (member.stem, member.label), rows))
        @test (row["t_U_s"], row["one_update_calls"]) == ("", "0")
    end
end

# From the review of row 11a (2026-12-27): the plan's all-or-nothing rule for a worker count
# without a finished UKF member, the UKF members' t_solve, and n_U10 without a later call.
@testset "CL52 (x), the 1-worker UKF member not run: \"UKF not counted\", \"incomplete batch\" and provisional; CL12 holds and the criterion stands, since the UKF members' missing reference only leaves the UKF term out [Sec. 3, Row 11a, UKF counted; review of row 11a]" begin
    case = dtr_ukf_case("w1_not_run")
    result = dtr_result(case.report)
    @test result["cl12"] === true
    @test !haskey(result, "cl12_differences")
    @test dtr_has_labels(result, ["UKF not counted", "incomplete batch", "provisional"], ["CL12 failed"])
    @test result["not_run"] == ["w21c_ukf_b4_w1"]
    @test !haskey(get(result, "delay_model", Dict()), "t_U")
    # Without the UKF term the choice is CL52 (e)'s, 2 workers, at 5 s.
    @test get(result, "chosen", nothing) == Dict("search" => "current_b4", "block_size" => 4, "workers" => 2)
    @test get(result, "t_solve_s", nothing) == 5.0
    for member in case.members[1:3]
        row = dtr_decision(case.report, member, 2, 1)
        @test (row["ukf_s"], row["n_U"]) == ("", "")
    end
end

@testset "CL52 (t), a UKF member at another t_solve: refused naming the member and its t_solve, 6 s [Sec. 3, Row 11a, the 5 s member of [ukf] search; review of row 11a]" begin
    message = dtr_ukf_case("t_solve_other").message
    @test occursin("w21c_ukf_b4_w2", message)
    @test occursin("t_solve", message)
    # 6 s as the report prints it, not the tail of another value.
    @test occursin(r"(?<![0-9.])6\.0 s", message)
end

@testset "CL52 (m), n_U10 of a later decision in a cycle without a later call at 10 s: refused naming the member and the cycle, not borrowed from another cycle [Sec. 2.1, Fallback target 10 s (the largest count over the later calls of its cycle); review of row 11a]" begin
    spaced_counts = sandbox_global(shared_sandbox(DTR_SCRIPT), :spaced_counts)
    # Run cycle 2 has only its first call at 10 s, run cycle 3 a later one with 2 updates.
    decisions = Dict((2, 1) => (; n = 9, n_ads = 5), (3, 1) => (; n = 9, n_ads = 5), (3, 2) => (; n = 2, n_ads = 2))
    spaced = Base.invokelatest(spaced_counts, (; decisions, cycle_end = Dict(2 => 8, 3 => 8)), "w21c_current_b4_w2")
    @test spaced.first == Dict(2 => 9, 3 => 9)
    @test spaced.later(3) == 2
    message = dtr_refusal(() -> spaced.later(2))
    @test occursin("w21c_current_b4_w2", message)
    @test occursin(r"cycle 2(?![0-9])", message)
end

@testset "CL52 (y): the UKF term over the whole call and over its part after the start of adsorption (n_U_ads, ukf_ads_s), and D_k with the updates made as their samples arrive (D_arrive_s, max_D_arrive_s) [closed-loop plan Sec. 2.1, What the UKF adds to a cycle's first decision; If 5 s is not met; Sec. 3, Row 11a, gap fix G1]" begin
    case = dtr_ukf_case("main")
    w1, w2, w10 = case.members[1:3]
    # UF19 at k = 5, Δs = 1 s (`dtr_ukf_case`): a timed cycle's first call, press (0, 20]
    # and ads (0, 20] from a carry of 2, has updates at samples 3, 8, ..., 38 and at tau
    # (sample 40): n_U = 9; of these, after the start of adsorption (samples 21-40): 23, 28,
    # 33, 38 and 40, n_U_ads = 5. A later call lies in adsorption: n_U_ads = n_U = 1. As
    # they arrive, only the update at tau is on the decision's path: D_arrive = D without
    # the UKF term + 1 * t_U(w).
    for member in (w1, w2, w10), c in 2:DTR_CYCLES, p in eachindex(DTR_CURRENT.taus)
        t_U = DTR_T_U[member.workers]
        n_U_ads = p == 1 ? 5 : 1
        row = dtr_decision(case.report, member, c, p)
        @test row["n_U_ads"] == string(n_U_ads)
        @test dtr_number(row, "ukf_ads_s") == n_U_ads * t_U
        @test dtr_number(row, "D_arrive_s") == dtr_hand_D(member, c, p; t_GP = DTR_T_GP[member.workers]) + t_U
    end
    # Run cycle 2's first decision: at 2 workers ukf_ads_s 5/16 = 0.3125 s, D_arrive
    # 4.125 + 1/16 = 4.1875 s; at 10 workers 5/64 = 0.078125 s, 4.0 + 1/64 = 4.015625 s.
    for (member, ukf_ads, D_arrive) in ((w2, 0.3125, 4.1875), (w10, 0.078125, 4.015625))
        row = dtr_decision(case.report, member, 2, 1)
        @test (dtr_number(row, "ukf_ads_s"), dtr_number(row, "D_arrive_s")) == (ukf_ads, D_arrive)
    end
    # The largest D_arrive, run cycle 3's first decision (its held-out offset +0.25 s): at 1
    # worker 5.125 + 1/8 = 5.25 s, at 2 4.375 + 1/16 = 4.4375 s, at 10 4.25 + 1/64 =
    # 4.265625 s; reported, not in the criterion ((v) keeps max_D_s and the choice).
    for (workers, expected) in ((1, 5.25), (2, 4.4375), (10, 4.265625))
        @test dtr_number(dtr_configuration(case.report, "current_b4", workers), "max_D_arrive_s") == expected
    end
    # "UKF not counted": the columns are empty.
    partial = dtr_ukf_case("partial")
    for member in partial.members[1:3]
        row = dtr_decision(partial.report, member, 2, 1)
        @test (row["n_U_ads"], row["ukf_ads_s"], row["D_arrive_s"]) == ("", "", "")
        @test dtr_configuration(partial.report, "current_b4", member.workers)["max_D_arrive_s"] == ""
    end
end

# CL58 (docs/plans/mpc-closed-loop-harness.md, Sec. 3 "Real-time deadline design", design
# 5): the drawn delay's unraised fit, residual pool and overrun statistics in t_solve.toml.
# The decision inputs (input, estimate, search, R, span) are read from the report's own
# decision_times.csv, whose values CL52 checks by hand; the coefficients are compared with
# the test's own least squares on them.
@testset "CL58: [drawn_delay]: no raise (fitted residuals sum to 0), coefficients by least squares over the pooled fitted cycles, the pool in member then decision order, overruns against the deadline and the Clopper-Pearson bound; pool_batches refusals [amendment 2 of 2026-12-30, design 5]" begin
    @testset "the bound by hand" begin
        overrun_upper_95 = sandbox_global(shared_sandbox(DTR_SCRIPT), :overrun_upper_95)
        # No overrun in 6: 1 - 0.05^(1/6) = 0.3930; one in 20: 0.2161 (both to 4 digits, by
        # bisection outside the code under test).
        @test round(Base.invokelatest(overrun_upper_95, 0, 6); digits = 4) == 0.393
        @test round(Base.invokelatest(overrun_upper_95, 1, 20); digits = 4) == 0.2161
        @test Base.invokelatest(overrun_upper_95, 3, 3) == 1.0
    end
    root = mktempdir()
    gp = dtr_gp_run(root)
    main = w21c_batch(root, dtr_main_members())
    # The twin batch: run cycle 3's first decision of the 2-worker member gets the offset
    # 1.125 s in place of the held-out 0.25 s (`dtr_main_members` merges the offsets), so
    # its D_k is 4.125 + 1.125 = 5.25 s, 0.25 s past the 5 s deadline, and its y is the
    # chosen member's plus 0.875 s.
    twin_members = dtr_main_members(; extra_offsets = Dict(2 => Dict((3, 1) => 1.125)))
    twin = w21c_batch(root, twin_members)
    report = dtr_report(root, main; gp, extra = Dict{String, Any}("pool_batches" => [twin]))
    result = dtr_result(report)
    @test result["chosen"]["workers"] == 2
    drawn = result["drawn_delay"]
    @test drawn["kind"] == "drawn" && drawn["deadline_s"] == 5.0 && drawn["workers"] == 2
    two = dtr_main_members()[2]
    @test (two.search, two.workers) == ("current_b4", 2)
    chosen_stem = filter(r -> r["member"] in (two.stem, two.label), w21c_rows(joinpath(report, "decision_times.csv")))
    @test !isempty(chosen_stem)
    # The pool: the chosen member's timed decisions, then the twin's, one residual each.
    n_chosen = length(chosen_stem)
    @test length(drawn["residuals"]) == drawn["n_decisions"] == 2 * n_chosen
    @test length(drawn["members"]) == 2
    # Overruns of the pooled measured D_k against 5 s: only the twin's 5.25 s.
    @test drawn["overruns"] == 1
    @test drawn["largest_excess_s"] ≈ 0.25 atol = 1.0e-9
    # The coefficients: the test's least squares of y = input + estimate + search on
    # (1, R, span) over the fitted cycles 1 and 3 of both members. The twin's y differ from
    # the chosen member's only by 0.875 s at run cycle 3, point 1 (timed cycle 2).
    point = (r::AbstractDict) -> (;
        cycle = parse(Int, r["cycle"]), R = dtr_number(r, "R"), span = dtr_number(r, "span_s"),
        y = dtr_number(r, "input_s") + dtr_number(r, "estimate_s") + dtr_number(r, "search_s"), run_cycle = r["cycle"], p = r["point"],
    )
    mine = point.(chosen_stem)
    first_timed = minimum(p.cycle for p in mine)
    timed = (p::NamedTuple) -> p.cycle - first_timed + 1
    twins = [(; p..., y = p.y + ((timed(p), parse(Int, p.p)) == (2, 1) ? 0.875 : 0.0)) for p in mine]
    used = [p for p in [mine; twins] if timed(p) in (1, 3)]
    A = reduce(vcat, [[1.0 p.R p.span] for p in used])
    c = A \ [p.y for p in used]
    @test [drawn["c_0"], drawn["c_r"], drawn["c_N"]] ≈ c atol = 1.0e-9
    # No raise: with an intercept, the residuals of the fitted points sum to 0.
    fitted_residuals = [drawn["residuals"][k] for (k, p) in enumerate([mine; twins]) if timed(p) in (1, 3)]
    @test abs(sum(fitted_residuals)) <= 1.0e-9
    @test drawn["residuals"] ≈ [p.y - (c[1] + c[2] * p.R + c[3] * p.span) for p in [mine; twins]] atol = 1.0e-9

    @testset "refusals, naming the entry or the batch" begin
        # A batch whose member of the chosen search and workers differs outside [timing].
        other = w21c_batch(root, dtr_main_members())
        directory = dtr_member_directory(root, other, two.label)
        path = joinpath(directory, "config.toml")
        config = TOML.parsefile(path)
        config["seed"] = config["seed"] + 1
        open(io -> TOML.print(io, config), path, "w")
        message = dtr_refusal(() -> dtr_report(root, main; gp, extra = Dict{String, Any}("pool_batches" => [other])))
        @test occursin(other, message) && occursin("outside [timing]", message)
        @test occursin("own batch", dtr_refusal(() -> dtr_report(root, main; gp, extra = Dict{String, Any}("pool_batches" => [main]))))
        @test occursin("repeats", dtr_refusal(() -> dtr_report(root, main; gp, extra = Dict{String, Any}("pool_batches" => [twin, twin]))))
        settings = sandbox_global(shared_sandbox(DTR_SCRIPT), :report_settings)
        confirmation = TOML.parsefile(dtr_report_config(joinpath(mktempdir(), "c.toml"), main; mode = "confirmation", main_report = "decision_timing_report_x", extra = Dict{String, Any}("pool_batches" => [twin])))
        @test occursin("pool_batches", dtr_refusal(() -> Base.invokelatest(settings, confirmation)))
    end
end

@testset "CL59: a January snapshot with [drawn_delay] gives configs with [timing] delay = \"drawn\" and that model, read by closed_loop_settings as a drawn DelayModel; it takes precedence over an admissible modelled delay; refused without residuals or of another kind [amendment 2 of 2026-12-30, design 6]" begin
    drawn = Dict{String, Any}(
        "kind" => "drawn", "form" => "rounds", "c_0" => 3.25, "c_r" => 0.1875, "c_c" => 0.0, "c_N" => 0.03125, "workers" => 4,
        "residuals" => [-1.5, 0.25, 2.75], "deadline_s" => 12.0, "members" => ["closed_loop_a", "closed_loop_b"],
        "n_decisions" => 3, "overruns" => 0, "largest_excess_s" => 0.0, "overrun_rate_upper_95" => 1 - 0.05^(1 / 3),
    )
    raised = Dict{String, Any}(
        "form" => "rounds", "c_0" => 0.5, "c_r" => 0.125, "c_c" => 0.0, "c_N" => 0.03125, "c_0_raise_s" => 0.0, "workers" => 1,
        "held_out_under_predictions" => 0, "largest_under_prediction_s" => 0.0, "label" => "",
    )
    entries = (changes::AbstractDict) -> merge(
        Dict{String, Any}(
            "kind" => "w21c", "mode" => "main", "batch" => "batch_closed_loop_w21c_12s_001", "target_s" => 12.0, "margin_s" => 0.5,
            "fallback_target_s" => 13.0, "fallback_margin_s" => 0.5, "t_solve_launch_s" => DTR_T_SOLVE_LAUNCH,
            "t_solve_measured_s" => 11.0, "cl12" => true, "fallback_evaluated" => false, "t_solve_s" => 12.0, "target" => "target 12 s",
            "labels" => ["UKF not counted", "provisional"], "delay_model_admissible" => true, "delay_model_status" => "admissible",
            "configurations" => Dict{String, Any}[], "delay_model" => raised, "drawn_delay" => drawn,
        ), changes,
    )
    run_id = "decision_timing_report_j_drawn"
    snapshot = w21c_snapshot(joinpath(mktempdir(), "$run_id.toml"), entries(Dict{String, Any}()))
    generated = dtr_january_configs(snapshot)
    @test generated.message == ""
    config = TOML.parsefile(joinpath(generated.output, "closed_loop_phase_b_r11.toml"))
    @test config["timing"]["t_solve"] == 12.0
    # The drawn model, not the admissible raised one.
    @test config["timing"]["delay"] == "drawn"
    table = config["delay_model"]
    @test table["residuals"] == drawn["residuals"]
    @test [table[k] for k in ("c_0", "c_r", "c_c", "c_N", "workers", "form")] == [drawn[k] for k in ("c_0", "c_r", "c_c", "c_N", "workers", "form")]
    @test table["t_solve_launch"] == DTR_T_SOLVE_LAUNCH && table["source"] == "W21c report $run_id"
    settings = call_sandbox(shared_sandbox(joinpath(DTR_ROOT, "experiments", "closed_loop.jl")), :closed_loop_settings, config)
    model = settings.delay_model
    @test model.kind === :drawn && model.residuals == drawn["residuals"] && model.c_0 == 3.25 && model.t_solve == 12.0
    for (change, named) in (("no residuals", "residuals"), ("kind", "kind"))
        changed = deepcopy(drawn)
        change == "no residuals" ? delete!(changed, "residuals") : (changed["kind"] = "modelled")
        bad = w21c_snapshot(joinpath(mktempdir(), "decision_timing_report_j_bad.toml"), entries(Dict{String, Any}("drawn_delay" => changed)))
        @test occursin(named, dtr_january_configs(bad).message)
    end
end
