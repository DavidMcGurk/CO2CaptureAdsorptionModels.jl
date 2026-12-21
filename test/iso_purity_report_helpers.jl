# Fixtures of the iso-purity report tests (test/iso_purity_report.jl): a synthetic C2a
# array check under a results root the caller makes with mktempdir(), with 3 x 3 feed
# nodes x 3 P_I levels of iso-purity cell run directories (config.toml, provenance.toml,
# target1.toml, target2.toml, evaluations.csv, as experiments/iso_purity_cell.jl writes
# them) and the two runs of the N = 30 diagnostic pair (config.toml, performance.csv, css.csv). Every
# value is constructed here; Re and the M6 magnitudes are binary fractions, so that the
# report's differences and comparisons are exact. Holds no test sets.
using TOML

@isdefined(ri_write_toml) || include("report_inputs_helpers.jl")

if !@isdefined(IPR_Y)
    const IPR_Y = [0.12, 0.135, 0.15]
    const IPR_F = [0.5, 0.75, 1.0]
    const IPR_P = [48000.0, 53000.0, 58000.0]
    const IPR_T_BOX = (50.0, 80.0)
    const IPR_DT = 0.5
    const IPR_TARGETS = (0.9, 0.8998)
    const IPR_COMMIT = "fbdc844cc6237b26b297bec524be094dae64fabf"
    const IPR_BATCH = "array_iso_purity_c2a_smoke"
    const IPR_CHECK = "iso_purity_report_smoke_check"
    # Re of the line at the node's preferred level, and the step between levels.
    const IPR_RE = 0.84375
    const IPR_RE_STEP = 2.0^-7
    # M2's resolution of every found line, |recovery_step|.
    const IPR_RES = 2.0^-20
    # The level of highest Re per node [i, j]; y3_f3 has its own construction (ipr_line).
    const IPR_PREFERRED = [1 1 2; 1 2 3; 1 3 0]
    # Header of evaluations.csv, experiments/iso_purity_cell.jl EVALUATIONS_HEADER.
    const IPR_EVALUATIONS_HEADER = [
        "evaluation", "target", "t_ads_s", "t_ads_factor", "P_I_Pa", "purity", "recovery", "E_T_J_per_kg",
        "productivity_mol_m3_s", "productivity_basis", "converged", "frozen", "fallback", "newton_iterations",
        "last_cycle_change", "wall_s", "m1_ok",
    ]
    # The pair's steady rows: override, departures (binary fractions; E_T in J kg⁻¹,
    # productivity in mol m⁻³ s⁻¹).
    # The model tables every cell and pair config shares (the N = 30 controller model).
    const IPR_CASE = Dict("P_L" => 7000.0, "parameter_set" => "table6", "spec" => "haghpanah2013")
    const IPR_NUMERICS = Dict(
        "ncells" => 30, "max_dt" => 1.0, "first_dt" => 0.05, "keep_step_pattern" => false, "nonlinear_tolerance" => 1.0e-6,
    )
    const IPR_PAIR = (
        override = (purity = 0.8125, recovery = 0.90625, E_T_J_per_kg = 1.441792e6, productivity_mol_m3_s = 0.4375),
        departures = (
            purity = 0.8125 - 2.0^-12, recovery = 0.90625 + 2.0^-11, E_T_J_per_kg = 1.441792e6 + 256.0,
            productivity_mol_m3_s = 0.4375 - 2.0^-13,
        ),
    )
end

"""
    ipr_t_star(j::Integer, k::Integer) -> Float64

The constructed t* (s) of a found line at flow index `j` and P_I level `k`: on the grid
of `IPR_DT` from the box's lower end, above it.
"""
ipr_t_star(j::Integer, k::Integer) = 60.0 + 2.0 * (j - 1) + 0.5 * (k - 1)

"""
    ipr_line(i::Integer, j::Integer, k::Integer; stopped::Bool = false) -> NamedTuple

The constructed line (node (i, j), level k): the recorded `evaluations` as (t_ads,
purity, recovery, ok) in t order, and per target (`targets[1]`, `targets[2]`) its
`status`, `t_star` (s) and `Re` at t*. Re is `IPR_RE` at the node's preferred level
(`IPR_PREFERRED`) and `IPR_RE_STEP` lower per level away from it; every found line has
M2's resolution `IPR_RES`. Special lines:
- y1_f1: level 2's Re lies 2^-21 below level 1's, inside M2's resolution (the tie rule);
- y2_f2 level 2: feasible at the box's lower end (`lower_end_feasible`, no resolution);
- y3_f3: no level reaches the first target (`infeasible_in_bounds`), the highest Pu at
  level 2 at the box's upper end; that point (Pu 0.8999) reaches the second target, found
  there with the grid point below it under the target;
- y2_f1 level 1 (the chosen line): Re at the upper end 2^-19 above Re(t*) (M6 flag);
- y1_f3 level 1: Re at the upper end 2^-20 above Re(t*), exactly the resolution (no flag);
- y1_f3 level 3: Pu at t* − Δt 2^-10 below Pu at the lower end (M6 flag of a line);
- `stopped`: the line's last evaluation fails M1 (`stopped_M1` for both targets).
"""
function ipr_line(i::Integer, j::Integer, k::Integer; stopped::Bool = false)
    t_low, t_high = IPR_T_BOX
    both = (status::AbstractString, t::Union{Nothing, Real}, Re::Union{Nothing, Real}) -> begin
        ntuple(_ -> (; status = String(status), t_star = t, Re), 2)
    end
    if (i, j) == (3, 3)
        if k == 2
            evaluations = [(t_low, 0.8, 0.7, true), (t_high - IPR_DT, 0.8997, 0.7 - IPR_RE_STEP + IPR_RES, true), (t_high, 0.8999, 0.7 - IPR_RE_STEP, true)]
            targets = (
                (; status = "infeasible_in_bounds", t_star = nothing, Re = nothing),
                (; status = "found", t_star = t_high, Re = 0.7 - IPR_RE_STEP),
            )
            return (; evaluations, targets)
        end
        evaluations = [(t_low, 0.8, 0.7, true), (t_high, (0.85, 0.0, 0.86)[k], 0.7 - 2.0^-6, true)]
        return (; evaluations, targets = both("infeasible_in_bounds", nothing, nothing))
    end
    Re = IPR_RE - IPR_RE_STEP * abs(k - IPR_PREFERRED[i, j])
    (i, j, k) == (1, 1, 2) && (Re = IPR_RE - 2.0^-21)
    if (i, j, k) == (2, 2, 2)
        evaluations = [(t_low, 0.91, Re, true), (t_high, 0.95, Re - 2.0^-6, true)]
        return (; evaluations, targets = both("lower_end_feasible", t_low, Re))
    end
    t = ipr_t_star(j, k)
    rise = (i, j, k) == (2, 1, 1) ? 2.0^-19 : (i, j, k) == (1, 3, 1) ? 2.0^-20 : -2.0^-6
    drop = (i, j, k) == (1, 3, 3) ? 2.0^-10 : -0.01
    evaluations = [
        (t_low, 0.85, Re + 2.0^-6, true), (t - IPR_DT, 0.85 - drop, Re + IPR_RES, true), (t, 0.91, Re, true),
        (t_high, 0.95, Re + rise, true),
    ]
    if stopped
        evaluations = sort!([evaluations[1], evaluations[4], (t - IPR_DT, 0.85 - drop, Re + IPR_RES, false)]; by = first)
        return (; evaluations, targets = both("stopped_M1", nothing, nothing))
    end
    return (; evaluations, targets = both("found", t, Re))
end

"""
    ipr_summary(i::Integer, j::Integer, k::Integer, target::Integer, line::NamedTuple, pending::Bool) -> Dict{String, Any}

target<target>.toml of the line, with the fields experiments/iso_purity_cell.jl
`target_summaries` writes: status, target, context and box, and for a found or
lower-end-feasible target t_ads, purity and recovery at t*, for a found one at t* − Δt
with the steps across it. A pending second target has status and context only.
"""
function ipr_summary(i::Integer, j::Integer, k::Integer, target::Integer, line::NamedTuple, pending::Bool)
    base = Dict{String, Any}(
        "P_I_Pa" => IPR_P[k], "y_feed" => IPR_Y[i], "flow_factor" => IPR_F[j], "feed" => "node",
        "t_ads_low_s" => IPR_T_BOX[1], "t_ads_high_s" => IPR_T_BOX[2], "dt_resolution_s" => IPR_DT,
        "productivity_basis" => "M5 (a)", "target_index" => target,
    )
    (target == 2 && pending) && return merge(base, Dict{String, Any}("target_purity" => "pending", "status" => "pending"))
    summary = merge(
        base, Dict{String, Any}(
            "target_purity" => IPR_TARGETS[target], "status" => line.targets[target].status, "evaluations" => length(line.evaluations),
            "m1" => all(e -> e[4], line.evaluations), "monotone_purity" => issorted([e[2] for e in line.evaluations]),
            "monotone_recovery" => issorted([e[3] for e in line.evaluations]; rev = true),
            "purity_low" => line.evaluations[1][2], "purity_high" => line.evaluations[end][2],
            "recovery_low" => line.evaluations[1][3], "recovery_high" => line.evaluations[end][3],
        ),
    )
    (; status, t_star, Re) = line.targets[target]
    t_star === nothing && return summary
    at = findfirst(e -> e[1] == t_star, line.evaluations)
    merge!(
        summary, Dict{String, Any}(
            "t_ads_s" => t_star, "evaluation" => at, "purity" => line.evaluations[at][2], "recovery" => Re,
            "E_T_J_per_kg" => 1.5e6 + k, "productivity_mol_m3_s" => 0.4 + j / 100, "t_ads_factor" => t_star / 70.93,
        ),
    )
    if status == "found"
        below = line.evaluations[at - 1]
        merge!(
            summary, Dict{String, Any}(
                "t_ads_below_s" => below[1], "evaluation_below" => at - 1, "purity_below" => below[2],
                "recovery_below" => below[3], "purity_step" => line.evaluations[at][2] - below[2],
                "recovery_step" => Re - below[3],
            ),
        )
    end
    return summary
end

"""
    ipr_evaluations_csv(k::Integer, line::NamedTuple) -> String

evaluations.csv of the line at level `k`, in `IPR_EVALUATIONS_HEADER`'s columns, one row
per recorded evaluation in t order; a failing evaluation has `converged = false`.
"""
function ipr_evaluations_csv(k::Integer, line::NamedTuple)
    rows = [
        join(
            [
                n, 1, t, t / 70.93, IPR_P[k], purity, recovery, 1.5e6, 0.4, "M5 (a)", ok, false, "none", 10, 1.0e-10,
                1.0, ok,
            ], ',',
        ) for (n, (t, purity, recovery, ok)) in enumerate(line.evaluations)
    ]
    return join([join(IPR_EVALUATIONS_HEADER, ','); rows] .* "\n")
end

"""
    ipr_cell_run(i::Integer, j::Integer, k::Integer) -> String

The run ID of the cell (i, j, k).
"""
ipr_cell_run(i::Integer, j::Integer, k::Integer) = "iso_purity_cell_20261218T16$(i)$(j)$(k)0.000Z_fbdc844"

"""
    ipr_pair_run(name::AbstractString) -> String

The run ID of the pair's `name` run ("override" or "departures").
"""
ipr_pair_run(name::AbstractString) = name == "override" ? "css_cycle_20261218T164621.262Z_fbdc844" :
    "css_cycle_20261218T164625.572Z_fbdc844"

"""
    ipr_pair_files(directory::AbstractString, values::NamedTuple) -> Nothing

The pair run's performance.csv (cycles 0 and 1; cycle 0 the steady row with `values`,
cycle 1 shifted so that a wrong row is seen) and css.csv (one `steady` row, converged,
not frozen, fallback none) in `directory`.
"""
function ipr_pair_files(directory::AbstractString, values::NamedTuple)
    header = "cycle,purity,recovery,E_T_J_per_kg,productivity_mol_m3_s\n"
    row = (c::Integer, s::Real) -> join(
        Any[c, values.purity + s, values.recovery + s, values.E_T_J_per_kg + s, values.productivity_mol_m3_s + s], ',',
    ) * "\n"
    write(joinpath(directory, "performance.csv"), header * row(0, 0.0) * row(1, 0.25))
    write(
        joinpath(directory, "css.csv"),
        "phase,index,cycle,cycle_change,ministeps,report_steps,converged,iterations,frozen,fallback\n" *
            "history,1,,0.5,,,,,,\nsteady,,0,1.0e-10,100,100,true,7,false,none\n",
    )
    return nothing
end

"""
    ipr_pair_config(name::AbstractString) -> Dict{String, Any}

config.toml of the pair's `name` run ("override" or "departures"), as
tools/iso_purity_configs.jl writes the N = 30 pair: the cells' `[case]` and `[numerics]`,
the nominal `operating.t_ads` factor of tools/mpc_nominal_point.toml, and either the
`[feed_node]` at the design y_feed (`IPR_Y[3]`, Table 6's 0.15) and the lowest flow factor
(`IPR_F[1]`), or the departure `operating.v_feed` of that flow factor.
"""
function ipr_pair_config(name::AbstractString)
    factor = TOML.parsefile(joinpath(@__DIR__, "..", "tools", "mpc_nominal_point.toml"))["nominal"]["t_ads_factor"]
    config = Dict{String, Any}("seed" => 1, "case" => IPR_CASE, "numerics" => IPR_NUMERICS)
    if name == "override"
        config["departures"] = Dict("operating" => Dict("t_ads" => factor))
        config["feed_node"] = Dict("y_feed" => IPR_Y[3], "flow_factor" => IPR_F[1])
    else
        config["departures"] = Dict("operating" => Dict("t_ads" => factor, "v_feed" => IPR_F[1]))
    end
    return config
end

"""
    ipr_c2a(root::AbstractString; pending::Bool = false, stopped::AbstractVector = NTuple{3, Int}[], failed::Bool = false) -> String

Write the synthetic C2a array check `IPR_CHECK` under the results root `root`: batch.toml
(schema of experiments/array_check.jl; 27 cell members, then the two pair members) and
every member's run directory. `pending` writes the second target as pending; `stopped`
makes the lines of those cells (i, j, k) `stopped_M1`; `failed` marks the check failed. Returns the path of
batch.toml.
"""
function ipr_c2a(
        root::AbstractString; pending::Bool = false, stopped::AbstractVector = NTuple{3, Int}[], failed::Bool = false,
    )
    members = Dict{String, Any}[]
    for i in eachindex(IPR_Y), j in eachindex(IPR_F), k in eachindex(IPR_P)
        stem = "cell_y$(i)_f$(j)_p$(k)"
        run_id = ipr_cell_run(i, j, k)
        member = ri_array_member("$stem-r1", run_id; commit = IPR_COMMIT)
        member["config"] = "experiments/configs/iso_purity/c2a/$stem.toml"
        member["script"] = "experiments/iso_purity_cell.jl"
        push!(members, member)
        directory = ri_run(root, run_id, ri_provenance("$stem-r1"; commit = IPR_COMMIT, batch = IPR_BATCH))
        line = ipr_line(i, j, k; stopped = (i, j, k) in stopped)
        for target in 1:2
            ri_write_toml(joinpath(directory, "target$target.toml"), ipr_summary(i, j, k, target, line, pending))
        end
        write(joinpath(directory, "evaluations.csv"), ipr_evaluations_csv(k, line))
        ri_write_toml(
            joinpath(directory, "config.toml"), Dict{String, Any}(
                "seed" => 1, "case" => IPR_CASE, "numerics" => IPR_NUMERICS,
                "cell" => Dict(
                    "target_purity" => IPR_TARGETS[1], "second_target_purity" => pending ? "pending" : IPR_TARGETS[2],
                    "t_ads_low" => IPR_T_BOX[1], "t_ads_high" => IPR_T_BOX[2], "dt_resolution" => IPR_DT,
                ),
                "feed_node" => Dict("y_feed" => IPR_Y[i], "flow_factor" => IPR_F[j]),
            ),
        )
    end
    for name in ("override", "departures")
        label = "pair_n30_$name-r1"
        member = ri_array_member(label, ipr_pair_run(name); commit = IPR_COMMIT)
        member["config"] = "experiments/configs/iso_purity/c2a/pair_n30_$name.toml"
        push!(members, member)
        directory = ri_run(root, ipr_pair_run(name), ri_provenance(label; commit = IPR_COMMIT, batch = IPR_BATCH))
        ipr_pair_files(directory, getfield(IPR_PAIR, Symbol(name)))
        ri_write_toml(joinpath(directory, "config.toml"), ipr_pair_config(name))
    end
    return ri_array_check(root, IPR_CHECK, members; commit = IPR_COMMIT, batch = IPR_BATCH, failed)
end
