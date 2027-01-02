# Fixtures of the 7b report tests (test/plant_reference_report.jl; official-runs tests
# RF5-RF7, ER1-ER5, EC5): fabricated one-target iso-purity cell runs on the plant, as
# experiments/iso_purity_cell.jl writes them (config.toml, provenance.toml, target1.toml,
# evaluations.csv, load_timing.toml and, at the curve points, iter<k>_energy_series.csv and
# iter<k>_performance.csv), a batch of either schema naming them, and a throwaway git
# repository holding the tracked inputs at the smoke config's paths: a synthetic feed design,
# a synthetic January design (its `launch_design` and one new draw), a synthetic 7b tool input, a [pg_bar] snapshot (synthetic, or the committed one), and
# copies of the nominal-point snapshot and the smoke closed-loop config. Every value is
# constructed here; Re, E_T and times are binary fractions or chosen so that the report's
# comparisons are exact, and E_T_Pai of the comparator's series has its own closed form
# (`prr_pai_E_T`), independent of the package's pai2021 code. Holds no test sets.
using CO2CaptureAdsorptionModels
using TOML

@isdefined(shared_sandbox) || include("sandbox.jl")
@isdefined(ri_write_toml) || include("report_inputs_helpers.jl")
@isdefined(test_git) || include("runs_helpers.jl")

if !@isdefined(PRR_Y)
    const PRR_ROOT = pkgdir(CO2CaptureAdsorptionModels)
    const PRR_SCRIPT = joinpath(PRR_ROOT, "experiments", "plant_reference_report.jl")
    const PRR_SMOKE = joinpath(PRR_ROOT, "experiments", "configs", "plant_reference_report_smoke.toml")
    # The nominal grid: 3 x 3 nodes x 3 P_I levels, the design feed (Table 6's y_feed 0.15,
    # flow factor 1) at the corner node y3_f3.
    const PRR_Y = [0.12, 0.135, 0.15]
    const PRR_F = [0.5, 0.75, 1.0]
    # The Table 6 row of the cells' [case] (P_L = 7000 Pa) and its P_I, the nominal level 2.
    const PRR_P_L = 7000.0
    const PRR_P_NOM = table6_operating(PRR_P_L).P_I
    const PRR_P = [PRR_P_NOM - 5000.0, PRR_P_NOM, PRR_P_NOM + 5000.0]
    const PRR_T_BOX = (40.0, 80.0)
    # The synthetic 7b tool input's resolutions (s): the design node and elsewhere.
    const PRR_DT_DESIGN = 0.25
    const PRR_DT_OTHER = 0.5
    const PRR_TARGET = 0.9
    const PRR_T_STAR = 60.0
    const PRR_COMMIT = "7b0c0de7b0c0de7b0c0de7b0c0de7b0c0de7b0c0"
    const PRR_BATCH = "array_plant_reference_smoke"
    const PRR_CHECK = "plant_reference_report_smoke_check"
    # Re at the preferred level, its step per level away from it, and M2's resolution.
    const PRR_RE = 0.84375
    const PRR_RE_STEP = 2.0^-7
    const PRR_RES = 2.0^-20
    # E_T (J kg⁻¹) at the nominal level of every node, the unit of the other levels' offsets,
    # and E_T recorded off the curve (above every curve's maximum).
    const PRR_E_NOM = 2.0^20
    const PRR_E_UNIT = 2.0^14
    const PRR_E_OFF = 2.0^21
    # The plant's case, numerics and css: the committed 7b configs' (the frozen plant), so
    # that the committed snapshot's [pg_bar] (100, 0.125 s) matches (ER4 (d)).
    const PRR_CASE = Dict("P_L" => PRR_P_L, "parameter_set" => "table6", "spec" => "haghpanah2013")
    const PRR_REFERENCE_CONFIG = TOML.parsefile(joinpath(PRR_ROOT, "experiments", "configs", "plant_reference", "cell_y7_f7_p5.toml"))
    const PRR_NUMERICS = PRR_REFERENCE_CONFIG["numerics"]
    const PRR_CSS = PRR_REFERENCE_CONFIG["css"]
    const PRR_EVALUATIONS_HEADER = [
        "evaluation", "target", "t_ads_s", "t_ads_factor", "P_I_Pa", "purity", "recovery", "E_T_J_per_kg",
        "productivity_mol_m3_s", "productivity_basis", "converged", "frozen", "fallback", "newton_iterations",
        "last_cycle_change", "wall_s", "m1_ok",
    ]
    const PRR_SERIES_HEADER = "cycle,step,Q_m3_s,P_Pa,P_inlet_port_Pa,P_outlet_port_Pa,dt_s,P_1_Pa"
    # The comparator's series of one curve point: per step its face pressure (Pa), the
    # blowdown's and evacuation's by P_I level (1-3), so that eta(P) differs between the
    # points of a node and does not cancel in E_T_Pai(k)/E_T_Pai(nom); the pressurisation at
    # 5.73e5 Pa, P_H of the Table 6 row at 0.07 bar, above pai2021's 5 bar range (decision 9).
    # The flow is the point's q (m³ s⁻¹), every dt 1 s, and n_CO2_evac PRR_N_EVAC of cycle 0.
    const PRR_SERIES_P = (press = 5.73e5, ads = 5.0e5, bd = (5.0e4, 4.0e4, 3.0e4), evac = (2.0e4, 1.6e4, 1.2e4))
    const PRR_N_EVAC = 2.0^-3
    # The draw fixture's six-load-point feed design: loads, y_feed and flow factors.
    const PRR_LOADS = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    const PRR_Y_TABLE = [0.12, 0.126, 0.132, 0.138, 0.144, 0.15]
    const PRR_F_TABLE = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    const PRR_MISMATCH_FIELDS = TOML.parsefile(joinpath(PRR_ROOT, "tools", "mpc_training_design_launch.toml"))["mismatch"]["fields"]
    # The smoke config's feed design and January design paths; the January design's new draw
    # (a mild draw in its [[new_plants]], not in the feed design's [[plants]], as mild5 is).
    const PRR_LAUNCH_PATH = "tools/mpc_training_design_launch.toml"
    const PRR_JANUARY_PATH = "tools/closed_loop_design_january.toml"
    const PRR_NEW_PLANT = "drawJ"
    # The nominal fixture's one load point: the centre node.
    const PRR_ONE_LOAD = 0.75
    # Per node (i, j) of the nominal grid: the role, the preferred level (highest Re) and the
    # E_T offsets of levels 1-3 in units of PRR_E_UNIT from PRR_E_NOM.
    const PRR_NOMINAL_NODES = Dict(
        (1, 1) => (; statuses = ("found", "found", "found"), preferred = 3, offsets = (1, 0, 2)),
        (1, 2) => (; statuses = ("found", "found", "infeasible_in_bounds"), preferred = 2, offsets = (-1, 0, 0)),
        (1, 3) => (; statuses = ("stopped_M1", "found", "found"), preferred = 3, offsets = (0, 0, 3)),
        (2, 1) => (; statuses = ("found", "found", "lower_end_feasible"), preferred = 2, offsets = (2, 0, 8)),
        (2, 2) => (; statuses = ("found", "found", "found"), preferred = 1, offsets = (1, 0, -1)),
        (2, 3) => (; statuses = ("found", "lower_end_feasible", "found"), preferred = 3, offsets = (1, 0, 2)),
        (3, 1) => (; statuses = ("infeasible_in_bounds", "infeasible_in_bounds", "infeasible_in_bounds"), preferred = 2, offsets = (0, 0, 0)),
        (3, 2) => (; statuses = ("stopped_M1", "stopped_M1", "stopped_M1"), preferred = 2, offsets = (0, 0, 0)),
        (3, 3) => (; statuses = ("found", "found", "found"), preferred = 1, offsets = (-2, 0, 2)),
    )
    # Per on-relation node n of the draw fixture (node (n + 1, n + 1) of the rebuilt axes).
    const PRR_DRAW_NODES = Dict(
        1 => (; statuses = ("infeasible_in_bounds", "infeasible_in_bounds", "infeasible_in_bounds"), preferred = 2, offsets = (0, 0, 0)),
        2 => (; statuses = ("stopped_M1", "stopped_M1", "stopped_M1"), preferred = 2, offsets = (0, 0, 0)),
        3 => (; statuses = ("found", "found", "infeasible_in_bounds"), preferred = 2, offsets = (1, 0, 0)),
        4 => (; statuses = ("found", "found", "found"), preferred = 1, offsets = (1, 0, -1)),
        5 => (; statuses = ("found", "found", "found"), preferred = 3, offsets = (-1, 0, 1)),
        6 => (; statuses = ("found", "found", "found"), preferred = 1, offsets = (2, 0, -2)),
    )
end

"""
    prr_tie_node(kind::Symbol, node::Tuple{Integer, Integer}) -> Bool

Whether `node` of the fixture `kind` (`:nominal` or `:draw`) is the tie node: level 2's Re
lies 2^-21 below level 1's best, inside M2's resolution, and level 2 (the nominal P_I) is
nearer the nominal decision, so the 7a tie rule picks it and R*(d) < Re_best.
"""
prr_tie_node(kind::Symbol, node::Tuple{Integer, Integer}) = kind === :nominal ? node == (2, 2) : node == (5, 5)

"""
    prr_re(kind::Symbol, node::Tuple{Integer, Integer}, spec::NamedTuple, k::Integer) -> Float64

Re at t* of level `k` of the fixture node `node` (`spec`, one of PRR_NOMINAL_NODES or
PRR_DRAW_NODES): PRR_RE at the preferred level and PRR_RE_STEP lower per level away, except
at the tie node (`prr_tie_node`).
"""
function prr_re(kind::Symbol, node::Tuple{Integer, Integer}, spec::NamedTuple, k::Integer)
    prr_tie_node(kind, node) && return k == 1 ? PRR_RE : k == 2 ? PRR_RE - 2.0^-21 : PRR_RE - PRR_RE_STEP
    return PRR_RE - PRR_RE_STEP * abs(k - spec.preferred)
end

"""
    prr_step(node::Tuple{Integer, Integer}, k::Integer) -> Float64

The constructed E_T step (J kg⁻¹), E_T(t*) - E_T(t* - Δt), of a found line: 2^10 k, except
2^13 at level 1 of y1_f2, which raises that node's resolution threshold above its R_E.
"""
prr_step(node::Tuple{Integer, Integer}, k::Integer) = (node, k) == ((1, 2), 1) ? 2.0^13 : 2.0^10 * k

"""
    prr_line(kind::Symbol, node::Tuple{Integer, Integer}, k::Integer, dt::Real) -> NamedTuple

The constructed line of level `k` at node `node` of fixture `kind`, with the node's
resolution `dt` (s): `status`, `evaluations` as (t_ads, purity, recovery, E_T, ok) in
evaluation order, and for a found or lower-end-feasible line the index of its point
`at` and of the point below `below` (`nothing` at the lower end), else `nothing`.
- found: the box's lower end (Pu 0.85), t* - Δt (Pu 0.89), t* (Pu 0.91, Re, E_T) and the
  upper end (Pu 0.95); E_T at the lower end is 2^16 below E_T(t*), not the step below.
- lower_end_feasible: the lower end (Pu 0.91, Re, E_T) and the upper end.
- infeasible_in_bounds: both ends below the target, E_T PRR_E_OFF; the highest Pu 0.8999
  at level 2's upper end (the unreachable rule's point).
- stopped_M1: the lower end and an evaluation failing M1, E_T PRR_E_OFF.
Level 1 of y1_f1 also records an evaluation failing M1 with E_T PRR_E_OFF (ER2 (a)).
"""
function prr_line(kind::Symbol, node::Tuple{Integer, Integer}, k::Integer, dt::Real)
    spec = kind === :nominal ? PRR_NOMINAL_NODES[node] : PRR_DRAW_NODES[node[1] - 1]
    status = spec.statuses[k]
    t_low, t_high = PRR_T_BOX
    Re = prr_re(kind, node, spec, k)
    E = PRR_E_NOM + PRR_E_UNIT * spec.offsets[k]
    if status == "found"
        evaluations = [
            (t_low, 0.85, Re + 2.0^-6, E - 2.0^16, true), (PRR_T_STAR - dt, 0.89, Re + PRR_RES, E - prr_step(node, k), true),
            (PRR_T_STAR, 0.91, Re, E, true), (t_high, 0.95, Re - 2.0^-6, E + 2.0^16, true),
        ]
        kind === :nominal && (node, k) == ((1, 1), 1) && push!(evaluations, (t_high - dt, 0.96, Re - 2.0^-5, PRR_E_OFF, false))
        return (; status, evaluations, at = 3, below = 2)
    elseif status == "lower_end_feasible"
        return (; status, evaluations = [(t_low, 0.91, Re, E, true), (t_high, 0.95, Re - 2.0^-6, E + 2.0^16, true)], at = 1, below = nothing)
    elseif status == "infeasible_in_bounds"
        Pu_high = k == 2 ? 0.8999 : 0.86
        return (; status, evaluations = [(t_low, 0.8, 0.7, PRR_E_OFF, true), (t_high, Pu_high, 0.7 - 2.0^-6, PRR_E_OFF, true)], at = nothing, below = nothing)
    end
    status == "stopped_M1" || error("unknown status $status")
    return (; status, evaluations = [(t_low, 0.85, Re + 2.0^-6, PRR_E_OFF, true), (50.0, 0.88, Re, PRR_E_OFF, false)], at = nothing, below = nothing)
end

"""
    prr_delta(node::Tuple{Integer, Integer}, k::Integer) -> Float64

The relative departure of the comparator's flow at level `k` of the nominal node `node`:
q = (E_T / E_nom)(1 + δ). 2^-8 k by default; 2^-5 at y1_f3 level 3, the point that sets C;
2^-1 at y2_f1 level 3 (lower_end_feasible, off the curve: the largest point difference of
its node); 1 at y2_f3 level 1 (a node left out of max_d R_E: with its lower-end nominal
point it would carry the largest C(d)).
"""
function prr_delta(node::Tuple{Integer, Integer}, k::Integer)
    (node, k) == ((1, 3), 3) && return 2.0^-5
    (node, k) == ((2, 1), 3) && return 2.0^-1
    (node, k) == ((2, 3), 1) && return 1.0
    return 2.0^-8 * k
end

"""
    prr_series(node::Tuple{Integer, Integer}, k::Integer, E_T::Real) -> NamedTuple

The energy series of the curve point (or lower-end point) at level `k` of nominal node
`node` with specific energy `E_T` (J kg⁻¹): per step of (press, ads, bd, evac) one row, with
flow `q` (m³ s⁻¹, `prr_delta`), its face pressure (Pa) from PRR_SERIES_P at level `k` (the
pressurisation at 6.0e5 Pa at y2_f3 level 1, whose node is left out) and dt 1 s;
`n_CO2_evac` PRR_N_EVAC (mol).
"""
function prr_series(node::Tuple{Integer, Integer}, k::Integer, E_T::Real)
    q = E_T / PRR_E_NOM * (1 + prr_delta(node, k))
    P = Dict(s => (v isa Tuple ? v[k] : v) for (s, v) in pairs(PRR_SERIES_P))
    (node, k) == ((2, 3), 1) && (P[:press] = 6.0e5)
    steps = ["press", "ads", "bd", "evac"]
    return (; step = steps, Q = fill(q, 4), P = [P[Symbol(s)] for s in steps], dt = fill(1.0, 4), n_CO2_evac = PRR_N_EVAC)
end

"""
    prr_eta_table1(P::Real) -> BigFloat

The efficiency (1) of [pai2021, Table 1] at the pressure `P` (Pa, an integer number of Pa),
15.84 P / (1 + 19.8 P) with P in bar, in exact rational arithmetic, for the test's own
closed form (as EC1 (b)); not `pai2021_eta`.
"""
prr_eta_table1(P::Real) = BigFloat(1584 // 100 * (Rational{BigInt}(P) // 100000) / (1 + 198 // 10 * (Rational{BigInt}(P) // 100000)))

"""
    prr_pai_E_T(series::NamedTuple; eta::Function = prr_eta_table1) -> Float64

E_T (J kg⁻¹) of `series` (`prr_series`) under the pai2021 efficiency, as the test's own
closed form in BigFloat, rounded once: γ/(γ-1) Σ_s Q_s P_s [r_s^((γ-1)/γ) - 1] dt_s / η(P_s)
over n_CO2_evac M_CO2 ([pai2021, Eqs. (S10)-(S13)]; [haghpanah2013, Eq. (70)]), with
r = P/P_atm for the press and ads steps and P_atm/P for bd and evac (every step of the
fixture counts: compression above P_atm, vacuum below it), η the Table 1 expression
(`prr_eta_table1`, extended above 5 bar, decision 9), and γ, P_atm and M_CO2 the energy
parameters of the Table 6 row at PRR_P_L. Calls none of the package's pai2021 functions.
`eta` (P in Pa -> BigFloat, 1) replaces the Table 1 expression, for the test's check that
eta does not cancel.
"""
function prr_pai_E_T(series::NamedTuple; eta::Function = prr_eta_table1)
    e = haghpanah2013_parameters(table6_operating(PRR_P_L)).energy
    γ, P_atm = BigFloat(e.γ), BigFloat(e.P_atm)
    κ = (γ - 1) / γ
    total = zero(BigFloat)
    for (s, Q, P, dt) in zip(series.step, series.Q, series.P, series.dt)
        r = s in ("press", "ads") ? BigFloat(P) / P_atm : P_atm / BigFloat(P)
        r > 1 || error("step $s at $P Pa does not count; the fixture's steps all count")
        total += BigFloat(Q) * BigFloat(P) * (r^κ - 1) * BigFloat(dt) / eta(P)
    end
    return Float64(total / κ / (BigFloat(series.n_CO2_evac) * BigFloat(e.M_CO2)))
end

"""
    prr_write_series(directory::AbstractString, evaluation::Integer, series::NamedTuple) -> Nothing

Write `iter<evaluation>_energy_series.csv` (cycle 0, one row per step; the inlet port at
5/4 and the outlet port at 3/4 of the face pressure, so that reading a port in place of
`P_Pa` changes E_T_Pai; P_1 on the ads row only) and `iter<evaluation>_performance.csv`
(cycle 0 with `n_CO2_evac`, and a cycle 1 row with twice that, so that reading the wrong
row changes E_T_Pai).
"""
function prr_write_series(directory::AbstractString, evaluation::Integer, series::NamedTuple)
    rows = [
        join(Any[0, s, repr(q), repr(P), repr(1.25 * P), repr(0.75 * P), repr(dt), s == "ads" ? repr(P - 1.0e3) : ""], ',')
            for (s, q, P, dt) in zip(series.step, series.Q, series.P, series.dt)
    ]
    write(joinpath(directory, "iter$(evaluation)_energy_series.csv"), join([PRR_SERIES_HEADER; rows] .* "\n"))
    write(
        joinpath(directory, "iter$(evaluation)_performance.csv"),
        "cycle,n_CO2_evac_mol,E_T_J_per_kg\n0,$(repr(series.n_CO2_evac)),1.0\n1,$(repr(2 * series.n_CO2_evac)),1.0\n",
    )
    return nothing
end

"""
    prr_load_build(i::Integer, j::Integer, k::Integer) -> Float64

The constructed load-and-build time (s), built - script_start, of member (i, j, k).
"""
prr_load_build(i::Integer, j::Integer, k::Integer) = 16.0 + 0.5 * i + 0.25 * j + 0.125 * k

"""
    prr_wall(i::Integer, j::Integer, k::Integer, evaluation::Integer) -> Float64

The constructed wall time (s) of evaluation `evaluation` of member (i, j, k).
"""
prr_wall(i::Integer, j::Integer, k::Integer, evaluation::Integer) = 2.0 * evaluation + 0.5 * k + 0.25 * (i + j)

"""
    prr_summary(y::Real, f::Real, k::Integer, dt::Real, line::NamedTuple) -> Dict{String, Any}

target1.toml of a line (`prr_line`) at node (y, f), level `k`, resolution `dt` (s), with
the fields experiments/iso_purity_cell.jl `target_summaries` writes.
"""
function prr_summary(y::Real, f::Real, k::Integer, dt::Real, line::NamedTuple)
    e = line.evaluations
    summary = Dict{String, Any}(
        "P_I_Pa" => PRR_P[k], "y_feed" => y, "flow_factor" => f, "feed" => "node", "t_ads_low_s" => PRR_T_BOX[1],
        "t_ads_high_s" => PRR_T_BOX[2], "dt_resolution_s" => dt, "productivity_basis" => "M5 (a)", "target_index" => 1,
        "target_purity" => PRR_TARGET, "status" => line.status, "evaluations" => length(e), "m1" => all(x -> x[5], e),
        "monotone_purity" => issorted([x[2] for x in e]), "monotone_recovery" => issorted([x[3] for x in e]; rev = true),
    )
    line.at === nothing && return summary
    a = e[line.at]
    merge!(
        summary, Dict{String, Any}(
            "t_ads_s" => a[1], "evaluation" => line.at, "purity" => a[2], "recovery" => a[3], "E_T_J_per_kg" => a[4],
            "productivity_mol_m3_s" => 0.5, "t_ads_factor" => a[1] / 64.0,
        ),
    )
    if line.below !== nothing
        b = e[line.below]
        merge!(
            summary, Dict{String, Any}(
                "t_ads_below_s" => b[1], "evaluation_below" => line.below, "purity_below" => b[2], "recovery_below" => b[3],
                "purity_step" => a[2] - b[2], "recovery_step" => a[3] - b[3],
            ),
        )
    end
    return summary
end

"""
    prr_evaluations_csv(k::Integer, member::NTuple{3, Int}, line::NamedTuple) -> String

evaluations.csv of the line at level `k` of member `member` (i, j, k), in
PRR_EVALUATIONS_HEADER's columns; a failing evaluation has `converged = false`.
"""
function prr_evaluations_csv(k::Integer, member::NTuple{3, Int}, line::NamedTuple)
    rows = [
        join(
            Any[
                n, 1, repr(t), repr(t / 64.0), repr(PRR_P[k]), repr(Pu), repr(Re), repr(E), 0.5, "M5 (a)", ok, false, "none",
                10, 1.0e-10, repr(prr_wall(member..., n)), ok,
            ], ',',
        ) for (n, (t, Pu, Re, E, ok)) in enumerate(line.evaluations)
    ]
    return join([join(PRR_EVALUATIONS_HEADER, ','); rows] .* "\n")
end

"""
    prr_run_id(i::Integer, j::Integer, k::Integer) -> String

The run ID of the cell member (i, j, k).
"""
prr_run_id(i::Integer, j::Integer, k::Integer) = "iso_purity_cell_20270102T10$(i)$(j)$(k)0.000Z_7b0c0de"

"""
    prr_draw_factors(design::AbstractDict, january::AbstractDict, plant::AbstractString) -> Vector{Pair{String, Float64}}

`january_plant_factors(design, january["new_plants"])[plant]` of tools/closed_loop_configs.jl
(for a plant of the feed design's [[plants]], `mismatch_factors(design)[plant]` unchanged):
the isotherm factors the fixture writes and the report must check against.
"""
function prr_draw_factors(design::AbstractDict, january::AbstractDict, plant::AbstractString)
    tool = shared_sandbox(joinpath(PRR_ROOT, "tools", "closed_loop_configs.jl"))
    return Base.invokelatest(sandbox_global(tool, :january_plant_factors), design, january["new_plants"])[plant]
end

"""
    prr_january_design(launch_design::AbstractString) -> Dict{String, Any}

The synthetic January design in the schema of tools/closed_loop_design_january.toml, reduced
to what the report reads: `launch_design` and one `[[new_plants]]` entry, PRR_NEW_PLANT at
level "mild".
"""
prr_january_design(launch_design::AbstractString) = Dict{String, Any}(
    "kind" => "january", "launch_design" => launch_design,
    "new_plants" => [Dict{String, Any}("name" => PRR_NEW_PLANT, "level" => "mild")],
)

"""
    prr_feed_design(kind::Symbol) -> Dict{String, Any}

The synthetic feed design in the launch design's schema (seed, [feed], [mismatch],
[[plants]]): for `:nominal` one load point, PRR_ONE_LOAD at the centre node; for `:draw`
the six load points PRR_LOADS at (PRR_Y_TABLE, PRR_F_TABLE), the last (load 1.0) the design
feed. Plants: nominal (none), drawA (mild), drawB (severe).
"""
function prr_feed_design(kind::Symbol)
    feed = kind === :nominal ?
        Dict{String, Any}("load_table" => [PRR_ONE_LOAD], "y_table" => [PRR_Y[2]], "flow_table" => [PRR_F[2]]) :
        Dict{String, Any}("load_table" => PRR_LOADS, "y_table" => PRR_Y_TABLE, "flow_table" => PRR_F_TABLE)
    merge!(feed, Dict{String, Any}("sigma_y" => 0.001, "sigma_f" => 0.02, "margin_sigmas" => 3.0))
    return Dict{String, Any}(
        "seed" => 20270102, "feed" => feed,
        "mismatch" => Dict{String, Any}("fields" => PRR_MISMATCH_FIELDS, "levels" => Dict("mild" => 0.05, "severe" => 0.15)),
        "plants" => [
            Dict("name" => "nominal", "level" => "none"), Dict("name" => "drawA", "level" => "mild"),
            Dict("name" => "drawB", "level" => "severe"),
        ],
    )
end

"""
    prr_rebuilt_axes(design::AbstractDict) -> NamedTuple{(:y_axis, :f_axis)}

The 8 x 8 axes of `design` [feed] as RF1 (a) forms them, for the test's own use:
[y_table[1] - m σ_y; y_table; y_table[end] + m σ_y] and the same for the flow factor.
"""
function prr_rebuilt_axes(design::AbstractDict)
    feed = design["feed"]
    m = feed["margin_sigmas"]
    y_axis = [feed["y_table"][1] - m * feed["sigma_y"]; feed["y_table"]; feed["y_table"][end] + m * feed["sigma_y"]]
    f_axis = [feed["flow_table"][1] - m * feed["sigma_f"]; feed["flow_table"]; feed["flow_table"][end] + m * feed["sigma_f"]]
    return (; y_axis, f_axis)
end

"""
    prr_snapshot(bar::Union{Real, AbstractString}) -> Dict{String, Any}

A synthetic [pg_bar] snapshot at the fixture's numerics (100, 0.125 s): `bar` (J kg⁻¹, or
"" for an empty bar) and `value` 2^20 J kg⁻¹.
"""
prr_snapshot(bar::Union{Real, AbstractString}) = Dict{String, Any}(
    "pg_bar" => Dict{String, Any}(
        "report_run" => "x1_report_synthetic_pg", "run" => "css_cycle_synthetic_pg", "bar" => bar,
        "note" => "synthetic note, no combined error", "unit" => "J/kg", "ncells" => PRR_NUMERICS["ncells"],
        "max_dt_s" => PRR_NUMERICS["max_dt"], "value" => PRR_E_NOM, "value_unit" => "J/kg",
    ),
)

"""
    prr_members(kind::Symbol) -> Vector{NTuple{3, Int}}

The members (i, j, k) of fixture `kind`: the 27 of the 3 x 3 x 3 nominal grid, or the 18
of the draw, (n + 1, n + 1, k) for the six on-relation nodes n.
"""
prr_members(kind::Symbol) = kind === :nominal ? [(i, j, k) for i in 1:3 for j in 1:3 for k in 1:3] :
    [(n + 1, n + 1, k) for n in 1:6 for k in 1:3]

"""
    prr_fixture(directory::AbstractString; kind::Symbol = :nominal, snapshot::Symbol = :bar, launcher::Bool = false, plant::AbstractString = kind === :nominal ? "nominal" : "drawA", written::AbstractString = plant == PRR_NEW_PLANT ? plant : "drawA", launch_design::AbstractString = PRR_LAUNCH_PATH) -> NamedTuple

Write the fixture under `directory`: the throwaway repository `directory/repository` (the
tracked inputs at the smoke config's paths: the synthetic feed design of `kind`, the
synthetic January design (`prr_january_design(launch_design)`), the synthetic 7b tool input, the snapshot (`:bar`, a synthetic [pg_bar] with bar 2^10 J kg⁻¹;
`:empty`, the same with an empty bar; `:committed`, tools/plant_reference_inputs.toml), and
copies of tools/mpc_nominal_point.toml and experiments/configs/closed_loop_smoke.toml); the
config `directory/config.toml` (the smoke config with `plant`); and the results root
`directory/root` with every member's run and the batch PRR_CHECK (an array check, or a
launcher batch if `launcher`). A draw's members carry the isotherm factors of the plant
`written` (`prr_draw_factors`). Returns `root`, `repository`, `config`, `design` (the feed
design), `january` (the January design), `factors` (the written plant's) and `directory`
(run directory by member).
"""
function prr_fixture(
        directory::AbstractString; kind::Symbol = :nominal, snapshot::Symbol = :bar, launcher::Bool = false,
        plant::AbstractString = kind === :nominal ? "nominal" : "drawA",
        written::AbstractString = plant == PRR_NEW_PLANT ? plant : "drawA", launch_design::AbstractString = PRR_LAUNCH_PATH,
    )
    repository = test_repository(mkpath(joinpath(directory, "repository")))
    for path in ("tools/mpc_nominal_point.toml", "experiments/configs/closed_loop_smoke.toml")
        mkpath(dirname(joinpath(repository, path)))
        cp(joinpath(PRR_ROOT, path), joinpath(repository, path))
    end
    design = prr_feed_design(kind)
    ri_write_toml(joinpath(repository, PRR_LAUNCH_PATH), design)
    january = prr_january_design(launch_design)
    ri_write_toml(joinpath(repository, PRR_JANUARY_PATH), january)
    ri_write_toml(
        joinpath(repository, "tools", "plant_reference_design.toml"), Dict{String, Any}(
            "cell" => Dict{String, Any}(
                "target_purity" => PRR_TARGET, "P_I_levels" => 3, "dt_resolution_design" => PRR_DT_DESIGN,
                "dt_resolution_other" => PRR_DT_OTHER,
            ),
        ),
    )
    snapshot_path = joinpath(repository, "tools", "plant_reference_inputs.toml")
    if snapshot === :committed
        cp(joinpath(PRR_ROOT, "tools", "plant_reference_inputs.toml"), snapshot_path)
    else
        ri_write_toml(snapshot_path, prr_snapshot(snapshot === :bar ? 2.0^10 : ""))
    end
    test_git(repository, ["add", "."])
    test_git(repository, ["commit", "-q", "-m", "inputs"])

    config = joinpath(directory, "config.toml")
    settings = TOML.parsefile(PRR_SMOKE)
    settings["inputs"]["plant"] = plant
    ri_write_toml(config, settings)

    factors = kind === :nominal ? Pair{String, Float64}[] : prr_draw_factors(design, january, written)
    y_axis, f_axis = kind === :nominal ? (PRR_Y, PRR_F) : values(prr_rebuilt_axes(design))
    design_index = kind === :nominal ? (3, 3) : (7, 7)
    root = mkpath(joinpath(directory, "root"))
    members = Dict{String, Any}[]
    directories = Dict{NTuple{3, Int}, String}()
    for (i, j, k) in prr_members(kind)
        stem = "cell_y$(i)_f$(j)_p$(k)"
        label = "$stem-r1"
        run_id = prr_run_id(i, j, k)
        dt = (i, j) == design_index ? PRR_DT_DESIGN : PRR_DT_OTHER
        line = prr_line(kind, (i, j), k, dt)
        # A launcher batch records its own ID as its `batch`, an array check the array's name.
        run = ri_run(root, run_id, ri_provenance(label; commit = PRR_COMMIT, batch = launcher ? PRR_CHECK : PRR_BATCH))
        directories[(i, j, k)] = run
        ri_write_toml(joinpath(run, "target1.toml"), prr_summary(y_axis[i], f_axis[j], k, dt, line))
        write(joinpath(run, "evaluations.csv"), prr_evaluations_csv(k, (i, j, k), line))
        start = 1.0e9
        ri_write_toml(
            joinpath(run, "load_timing.toml"),
            Dict{String, Any}("script_start" => start, "loaded" => start + 8.0, "built" => start + prr_load_build(i, j, k)),
        )
        if kind === :nominal && line.at !== nothing
            prr_write_series(run, line.at, prr_series((i, j), k, line.evaluations[line.at][4]))
        end
        departures = Dict{String, Any}("operating" => Dict{String, Any}("P_I" => PRR_P[k] / PRR_P_NOM))
        for (field, factor) in factors
            group, name, component = split(field, '.')
            table = get!(get!(departures, String(group), Dict{String, Any}()), String(name), Dict{String, Any}())
            table[String(component)] = factor
        end
        ri_write_toml(
            joinpath(run, "config.toml"), Dict{String, Any}(
                "seed" => 1, "case" => PRR_CASE, "numerics" => PRR_NUMERICS, "css" => PRR_CSS,
                "execution" => Dict("julia_threads" => 1, "blas_threads" => 1), "departures" => departures,
                "feed_node" => Dict("y_feed" => y_axis[i], "flow_factor" => f_axis[j]),
                "cell" => Dict(
                    "target_purity" => PRR_TARGET, "t_ads_low" => PRR_T_BOX[1], "t_ads_high" => PRR_T_BOX[2], "dt_resolution" => dt,
                    "energy_series" => kind === :nominal,
                ),
            ),
        )
        if launcher
            member = ri_launcher_member(label, run_id)
        else
            member = ri_array_member(label, run_id; commit = PRR_COMMIT)
        end
        dir = kind === :nominal ? "plant_reference" : "plant_reference/b1/$plant"
        member["config"] = "experiments/configs/$dir/$stem.toml"
        member["script"] = "experiments/iso_purity_cell.jl"
        push!(members, member)
    end
    if launcher
        ri_launcher_batch(root, PRR_CHECK, members; commit = PRR_COMMIT)
    else
        ri_array_check(root, PRR_CHECK, members; commit = PRR_COMMIT, batch = PRR_BATCH)
    end
    return (; root, repository, config, design, january, factors, directory = directories)
end

"""
    prr_main(paths::NamedTuple) -> String

Run the report's `main` on the fixture `paths` (`prr_fixture`) with `RESULTS_ROOT` set to
the fixture's results root (which holds the runs and receives the run directory) and the
isolated git environment; its run directory.
"""
function prr_main(paths::NamedTuple)
    main = sandbox_global(shared_sandbox(PRR_SCRIPT), :main)
    return withenv(
        () -> Base.invokelatest(main, paths.config; repository = paths.repository), "RESULTS_ROOT" => paths.root, TEST_GIT_ENV...,
    )
end

"""
    prr_refusal(paths::NamedTuple) -> String

The message of the `ArgumentError` the report's `main` throws on the fixture `paths`, or ""
if it throws none.
"""
function prr_refusal(paths::NamedTuple)
    try
        prr_main(paths)
    catch error
        error isa ArgumentError && return error.msg
        rethrow()
    end
    return ""
end

"""
    prr_report_runs(root::AbstractString) -> Vector{String}

The report run directories under the results root `root` (not the fixture's batch PRR_CHECK).
"""
prr_report_runs(root::AbstractString) = filter(name -> startswith(name, "plant_reference_report_") && name != PRR_CHECK, readdir(root))

"""
    prr_edit_toml(edit::Base.Callable, path::AbstractString) -> Nothing

Rewrite the TOML file at `path` after `edit` changed its parsed Dict in place.
"""
function prr_edit_toml(edit::Base.Callable, path::AbstractString)
    record = TOML.parsefile(path)
    edit(record)
    ri_write_toml(path, record)
    return nothing
end

"""
    prr_edit_batch(edit::Base.Callable, root::AbstractString) -> Nothing

Rewrite the fixture's batch.toml under `root` after `edit` changed its member list in place.
"""
prr_edit_batch(edit::Base.Callable, root::AbstractString) = prr_edit_toml(r -> edit(r["members"]), joinpath(root, PRR_CHECK, "batch.toml"))

"""
    prr_csv(path::AbstractString) -> Vector{Dict{String, String}}

The rows of a CSV file without quoted commas, after its `#` comment lines, by column name.
"""
function prr_csv(path::AbstractString)
    lines = filter(l -> !startswith(l, "#"), readlines(path))
    header = split(first(lines), ',')
    rows = Dict{String, String}[]
    for l in lines[2:end]
        fields = String[]
        buffer, quoted = IOBuffer(), false
        for c in l
            if c == '"'
                quoted = !quoted
            elseif c == ',' && !quoted
                push!(fields, String(take!(buffer)))
            else
                write(buffer, c)
            end
        end
        push!(fields, String(take!(buffer)))
        push!(rows, Dict(String(h) => v for (h, v) in zip(header, fields)))
    end
    return rows
end

"""
    prr_evaluation(evaluation::Integer, t_ads::Real, purity::Real, recovery::Real, E_T::Real; P_I::Real = PRR_P_NOM, ok::Bool = true) -> NamedTuple

One recorded evaluation as the 7b reader returns it (the 7a fields and `E_T`, `wall`,
`frozen`).
"""
prr_evaluation(evaluation::Integer, t_ads::Real, purity::Real, recovery::Real, E_T::Real; P_I::Real = PRR_P_NOM, ok::Bool = true) = (;
    evaluation, t_ads = Float64(t_ads), P_I = Float64(P_I), purity = Float64(purity), recovery = Float64(recovery),
    converged = ok, fallback = "none", m1_ok = ok, E_T = Float64(E_T), wall = 1.0, frozen = false,
)

"""
    prr_unit_line(level::Integer, status::AbstractString, E_T::Real; P_I::Real = PRR_P_NOM, step::Real = 0.0, off::Real = PRR_E_OFF) -> NamedTuple

A line as the 7b grid holds it (level, P_I (Pa), run_id, summaries, evaluations) for the
unit tests of the energy range: found (evaluations 1 (the box's lower end, E_T - 2^16),
2 (below, E_T - `step`), 3 (the point, E_T)), lower_end_feasible (evaluation 1, the point),
infeasible_in_bounds or stopped_M1 (evaluations with E_T `off`, the second failing M1 for
stopped_M1).
"""
function prr_unit_line(
        level::Integer, status::AbstractString, E_T::Real; P_I::Real = PRR_P_NOM, step::Real = 0.0, off::Real = PRR_E_OFF,
    )
    run_id = "iso_purity_cell_unit_$level"
    base = Dict{String, Any}("target_index" => 1, "target_purity" => PRR_TARGET, "status" => status, "P_I_Pa" => P_I)
    if status == "found"
        evaluations = [
            prr_evaluation(1, 40.0, 0.85, 0.9, E_T - 2.0^16; P_I), prr_evaluation(2, 59.5, 0.89, 0.85, E_T - step; P_I),
            prr_evaluation(3, 60.0, 0.91, 0.84, E_T; P_I),
        ]
        summary = merge(
            base, Dict{String, Any}(
                "t_ads_s" => 60.0, "evaluation" => 3, "evaluation_below" => 2, "purity" => 0.91, "recovery" => 0.84,
                "E_T_J_per_kg" => E_T, "recovery_step" => -0.01,
            ),
        )
    elseif status == "lower_end_feasible"
        evaluations = [prr_evaluation(1, 40.0, 0.91, 0.84, E_T; P_I)]
        summary = merge(
            base, Dict{String, Any}("t_ads_s" => 40.0, "evaluation" => 1, "purity" => 0.91, "recovery" => 0.84, "E_T_J_per_kg" => E_T),
        )
    else
        evaluations = [prr_evaluation(1, 40.0, 0.8, 0.9, off; P_I), prr_evaluation(2, 80.0, 0.88, 0.8, off; P_I, ok = status != "stopped_M1")]
        summary = base
    end
    return (; level, P_I = Float64(P_I), run_id, summaries = [summary], evaluations)
end
