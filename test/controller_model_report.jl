# Item 5 (A)-(C) of the official runs, the controller model (N = 30) against the plant at
# the MPC nominal point (docs/plans/mpc-official-runs.md, Sec. 3.5 with its amendment of
# 2026-12-19): test CM2 of experiments/controller_model_report.jl on synthetic run
# directories and tracked inputs (test/controller_model_report_helpers.jl), under
# mktempdir(). The fixture's values are dyadic, so every difference, gain and move below is
# exact in floating point and is written here as its closed form. Nothing reads results/
# and nothing in the repository changes.
#
# Interfaces these tests fix, where the plan names none:
# - `gain_estimates(x_minus, x_centre, x_plus, h) -> (; central, forward, backward, resolution, resolved)`;
#   `sign_comparison(model, plant) -> String` on `(; evaluated, central, resolved)`;
#   `constraint_outcome(status, m1) -> String`; `moves_towards_plant(t_controller, t_finer, t_plant, resolution) -> (; move, moves)`;
#   `bias_target(purity_controller, purity_plant, target) -> (; bias, second_target)`.
# - `main(config_path; root, repository)`, the outputs inputs.toml, runs.csv,
#   equal_decisions.csv, bias.toml, constraint_location.csv, gains.csv,
#   diagnostic_pairs.csv and criteria.csv with the headers of CMR_HEADERS below.
using CO2CaptureAdsorptionModels
using Test
using SHA: sha256
using TOML

@isdefined(shared_sandbox) || include("sandbox.jl")
@isdefined(cmr_spec) || include("controller_model_report_helpers.jl")

if !@isdefined(CMR_HEADERS)
    const CMR_HEADERS = Dict(
        "runs.csv" => [
            "role", "label", "run", "batch", "commit", "model", "ncells", "max_dt_s", "first_dt_s", "lever", "sign",
            "t_ads_factor", "P_I_factor", "t_ads_s", "P_I_Pa", "converged", "frozen", "fallback", "newton_iterations",
            "steady_cycle_change", "m1_ok", "status", "purity", "recovery", "E_T_J_per_kg", "productivity_mol_m3_s",
        ],
        "equal_decisions.csv" => [
            "ncells", "max_dt_s", "run", "plant_run", "quantity", "unit", "value_model", "value_plant", "m1_model",
            "m1_plant", "status", "difference", "plant_bar", "plant_bar_missing_parts", "plant_bar_within_atol_over_3", "plant_bar_note", "plant_bar_entry", "basis",
        ],
        "constraint_location.csv" => [
            "ncells", "max_dt_s", "run", "status", "m1", "t_ads_star_s", "t_ads_below_s", "dt_resolution_s", "t_box_low_s",
            "t_box_high_s", "t_ads_star_plant_s", "plant_run", "delta_t_ads_star_s", "outcome_ii", "controller_step",
            "move_towards_plant_s", "moves_towards_plant", "purity", "recovery", "E_T_J_per_kg", "productivity_mol_m3_s",
            "productivity_basis", "monotone_purity", "monotone_recovery",
        ],
        "gains.csv" => [
            "model", "ncells", "max_dt_s", "lever", "quantity", "unit", "gain_unit", "amplitude", "amplitude_unit",
            "run_minus", "run_centre", "run_plus", "commit_minus", "commit_centre", "commit_plus", "value_minus",
            "value_centre", "value_plus", "central", "forward", "backward", "resolution", "resolved", "status", "basis",
        ],
        "diagnostic_pairs.csv" => [
            "model", "ncells", "max_dt_s", "flow_factor", "y_feed", "run_override", "run_departures", "m1_override",
            "m1_departures", "quantity", "unit", "value_override", "value_departures", "status", "difference", "basis",
        ],
        "criteria.csv" => ["criterion", "status", "value", "limit", "detail"],
    )
    const CMR_CRITERIA = [
        "(i) dPu/dt_ads", "(i) dPu/dP_I", "finding: dRe/dt_ads", "finding: dRe/dP_I",
        "(ii) t_ads* at N = 30 in the decision box, controller step", "q23 (b) max_dt = 0.5 s", "q23 (b) max_dt = 0.25 s",
        "plant side: retune evaluation equals the plant run", "bias 4 (b) equals the snapshot", "(D) one-cycle prediction error",
        "N = 30 contradicted",
    ]
end

"""
    cmr(name::Symbol, args::Any...) -> Any

Call the function `name` of experiments/controller_model_report.jl, included in a sandbox
module.
"""
cmr(name::Symbol, args::Any...) = Base.invokelatest(sandbox_global(shared_sandbox(CMR_SCRIPT), name), args...)

"""
    cmr_run(edit!::Function) -> NamedTuple{(:directory, :root, :spec)}

Build the default fixture in a new temporary directory, apply `edit!` to its spec, write
it and run the report. Returns the report's run directory, the results root and the spec.
"""
function cmr_run(edit!::Function)
    directory = mktempdir()
    spec = cmr_spec()
    edit!(spec)
    paths = cmr_write!(spec, directory)
    return (; directory = cmr_main(paths), root = paths.root, spec)
end

"""
    cmr_refused(edit!::Function) -> NamedTuple{(:message, :reports)}

Build the default fixture with `edit!` applied and run the report, expecting a refusal.
Returns the `ArgumentError` message ("" if none) and the report run directories made.
"""
function cmr_refused(edit!::Function)
    directory = mktempdir()
    spec = cmr_spec()
    edit!(spec)
    paths = cmr_write!(spec, directory)
    return (; message = cmr_refusal(paths), reports = cmr_report_runs(paths.root))
end

"""
    cmr_rows(rows::AbstractVector{<:AbstractDict}, column::AbstractString, value::AbstractString) -> Vector

The `rows` whose `column` is `value`.
"""
cmr_rows(rows::AbstractVector{<:AbstractDict}, column::AbstractString, value::AbstractString) = filter(r -> r[column] == value, rows)

"""
    cmr_criterion(directory::AbstractString, name::AbstractString) -> Dict{String, String}

The criteria.csv row `name` of the report run `directory`.
"""
cmr_criterion(directory::AbstractString, name::AbstractString) = only(cmr_rows(cmr_table(directory, "criteria.csv"), "criterion", name))

@testset "CM2 (b), (c), (d), (e), (g), (i): the rules on closed forms [official-runs plan, Sec. 3.5 (A)-(C), Criteria; amendment 2026-12-19]" begin
    # (b) x- = 0.5, x0 = 0.625, x+ = 0.875, h = 2 s: central 0.375/4, forward 0.25/2, backward 0.125/2.
    g = cmr(:gain_estimates, 0.5, 0.625, 0.875, 2.0)
    @test (g.central, g.forward, g.backward) == (0.09375, 0.125, 0.0625)
    @test g.resolution == 0.03125   # max(|c - f|, |c - b|), the amendment's reading
    @test g.resolved === true
    # (c) x- = 0.5, x0 = 0.75, x+ = 0.5625, h = 1: central 0.03125 within its resolution 0.21875.
    u = cmr(:gain_estimates, 0.5, 0.75, 0.5625, 1.0)
    @test (u.central, u.forward, u.backward, u.resolution) == (0.03125, -0.1875, 0.25, 0.21875)
    @test u.resolved === false
    # (c) opposite signs with one side within its resolution: unresolved, not a contradiction.
    resolved_down = cmr(:gain_estimates, 0.75, 0.625, 0.5, 1.0)
    @test resolved_down.central == -0.125 && resolved_down.resolved
    side = (g::NamedTuple, evaluated::Bool) -> (; evaluated, central = g.central, resolved = g.resolved)
    @test cmr(:sign_comparison, side(u, true), side(resolved_down, true)) == "sign unresolved"
    # (d) both resolved, opposite signs; and both resolved, same sign.
    @test cmr(:sign_comparison, side(g, true), side(resolved_down, true)) == "contradiction"
    @test cmr(:sign_comparison, side(g, true), side(g, true)) == "no contradiction"
    # M1: a side that is not evaluated decides nothing, never "no contradiction".
    @test cmr(:sign_comparison, side(g, false), side(resolved_down, true)) == "not evaluated"
    # A gain exactly at its resolution is within it ("exceeds" is strict).
    edge = cmr(:gain_estimates, 0.0, 0.25, 0.25, 1.0)   # central 0.125, forward 0, backward 0.25, resolution 0.125
    @test edge.resolution == 0.125 && edge.resolved === false
    # (e) outcome (ii) from a cell's status (lower_end_feasible as infeasible_in_bounds, amendment 2026-12-19).
    @test cmr(:constraint_outcome, "infeasible_in_bounds", true) == "outside_box"
    @test cmr(:constraint_outcome, "lower_end_feasible", true) == "outside_box"
    @test cmr(:constraint_outcome, "found", true) == "inside_box"
    @test cmr(:constraint_outcome, "found", false) == "not evaluated"
    @test cmr(:constraint_outcome, "stopped_M1", false) == "not evaluated"
    @test cmr(:constraint_outcome, "pending", true) == "not evaluated"
    @test_throws ArgumentError cmr(:constraint_outcome, "unknown", true)
    # (g) question 23 (b): |63.25 - 63| - |63.125 - 63| = 0.125 > 0.0625; equality is not "more than".
    m = cmr(:moves_towards_plant, 63.25, 63.125, 63.0, 0.0625)
    @test m.move == 0.125 && m.moves === true
    e = cmr(:moves_towards_plant, 63.25, 63.1875, 63.0, 0.0625)
    @test e.move == 0.0625 && e.moves === false
    away = cmr(:moves_towards_plant, 63.25, 63.5, 63.0, 0.0625)
    @test away.move == -0.25 && away.moves === false
    # (i) question 4 (b): bias = Pu_30 - Pu_plant, second target = target + bias.
    b = cmr(:bias_target, 0.875, 0.90625, 0.9)
    @test b.bias === -0.03125
    @test b.second_target === 0.9 + -0.03125
    # (A) the sign convention: model minus plant.
    @test cmr(:difference, 0.875, 0.8125) == 0.0625
end

@testset "CM2 (a), (j): differences at each controller step against the plant, with the plant's bar [plan Sec. 3.5 (A); Sec. 2.1 Plant]" begin
    (; directory, spec) = cmr_run(identity)
    rows = cmr_table(directory, "equal_decisions.csv")
    @test length(rows) == 12
    plant_id = spec["runs"]["pg_newton_n100_dt8-r1"]["id"]
    @test all(r -> r["plant_run"] == plant_id && r["ncells"] == "30", rows)
    # Closed forms of model - plant on the fixture's dyadic values (cmr_spec).
    expected = Dict(
        "1.0" => Dict("Pu" => 0.0625, "Re" => -0.125, "E_T" => 250000.0, "productivity" => 0.25),
        "0.5" => Dict("Pu" => 0.03125, "Re" => -0.0625, "E_T" => 125000.0, "productivity" => 0.125),
        "0.25" => Dict("Pu" => 0.015625, "Re" => -0.03125, "E_T" => 62500.0, "productivity" => 0.0625),
    )
    for r in rows
        @test parse(Float64, r["difference"]) == expected[r["max_dt_s"]][r["quantity"]]
    end
    @test all(r -> (r["m1_model"], r["m1_plant"], r["status"]) == ("true", "true", "evaluated"), rows)
    run_dt1 = spec["runs"]["cm_newton_n30_dt1-r1"]["id"]
    @test all(r -> r["run"] == run_dt1, cmr_rows(rows, "max_dt_s", "1.0"))
    units = Dict(r["quantity"] => r["unit"] for r in rows)
    @test units == Dict("Pu" => "1", "Re" => "1", "E_T" => "J/kg", "productivity" => "mol/(m3 s)")
    # (j) the bar's text as targets.csv has it, the note's comma included.
    pu = first(cmr_rows(rows, "quantity", "Pu"))
    @test pu["plant_bar"] == "" && pu["plant_bar_note"] == "no combined error: NTF diverging, D018"
    @test pu["plant_bar_entry"] == "v7-purity-min-pl0.07bar"
    re = first(cmr_rows(rows, "quantity", "Re"))
    @test re["plant_bar"] == "0.0078125" && re["plant_bar_within_atol_over_3"] == "false"
    @test all(r -> r["basis"] == (r["quantity"] == "productivity" ? "M5 (a)" : ""), rows)
    # The plant side: the retune's accepted evaluation is the plant run's steady row.
    @test cmr_criterion(directory, "plant side: retune evaluation equals the plant run")["status"] == "equal"
    (; directory) = cmr_run(spec -> spec["retune_values"] = (0.8125, 0.625, 1.25e6, 0.25))
    @test cmr_criterion(directory, "plant side: retune evaluation equals the plant run")["status"] == "differs"
end

@testset "CM2 (b)-(d): gains of Pu, Re, E_T and productivity, rule (i) on Pu, the Re finding [plan Sec. 3.5 (C), Criteria (i); amendment 2026-12-19]" begin
    (; directory, spec) = cmr_run(identity)
    rows = cmr_table(directory, "gains.csv")
    @test length(rows) == 16   # 2 models x 2 levers x 4 quantities
    row = (model, lever, quantity) -> only(filter(r -> r["model"] == model && r["lever"] == lever && r["quantity"] == quantity, rows))
    # n30, t_ads, Pu: x- = 0.75, x0 = 0.875, x+ = 0.9375, h = 2 s.
    t = row("n30", "t_ads", "Pu")
    @test parse.(Float64, (t["central"], t["forward"], t["backward"], t["resolution"])) == (0.046875, 0.03125, 0.0625, 0.015625)
    @test (t["resolved"], t["status"], t["amplitude"], t["amplitude_unit"], t["gain_unit"]) == ("true", "evaluated", "2.0", "s", "1/s")
    @test t["run_centre"] == spec["runs"]["cm_newton_n30_dt1-r1"]["id"]
    @test t["run_plus"] == spec["runs"]["gain_n30_t_ads_plus-r1"]["id"]
    @test (t["commit_centre"], t["commit_plus"]) == (CMR_COMMITS["equal_decisions"], CMR_COMMITS["item5"])
    # n30, P_I, Pu: x- = 0.9375, x+ = 0.8125, h = 2048 Pa; both one-sided equal the central.
    p = row("n30", "P_I", "Pu")
    @test parse(Float64, p["central"]) == -0.125 / 4096
    @test parse(Float64, p["resolution"]) == 0.0
    @test (p["resolved"], p["amplitude"], p["gain_unit"]) == ("true", "2048.0", "1/Pa")
    # plant, t_ads, Re: x- = 0.59375, x0 = 0.625, x+ = 0.6875: central 0.09375/4.
    r = row("plant", "t_ads", "Re")
    @test parse(Float64, r["central"]) == 0.0234375
    @test parse(Float64, r["resolution"]) == 0.0078125
    @test row("plant", "t_ads", "Pu")["run_centre"] == spec["runs"]["pg_newton_n100_dt8-r1"]["id"]
    # E_T: n30 t_ads, x- = 1.4375e6, x+ = 1.625e6.
    @test parse(Float64, row("n30", "t_ads", "E_T")["central"]) == 46875.0
    @test row("n30", "t_ads", "productivity")["basis"] == "M5 (a)"
    # Rule (i): Pu agrees in sign in both levers; the Re gain in t_ads is resolved with
    # opposite signs (n30 negative, plant positive) and is a finding, not a contradiction.
    @test cmr_criterion(directory, "(i) dPu/dt_ads")["status"] == "no contradiction"
    @test cmr_criterion(directory, "(i) dPu/dP_I")["status"] == "no contradiction"
    @test cmr_criterion(directory, "finding: dRe/dt_ads")["status"] == "resolved sign difference"
    @test cmr_criterion(directory, "finding: dRe/dP_I")["status"] == "same sign"
    @test cmr_criterion(directory, "N = 30 contradicted")["status"] == "no"
    @test !occursin("sign unresolved", cmr_criterion(directory, "N = 30 contradicted")["detail"])

    # (c) n30's Pu gain in t_ads within its resolution, the plant's resolved with the other sign.
    (; directory) = cmr_run() do spec
        spec["runs"]["cm_newton_n30_dt1-r1"]["values"] = (0.75, 0.5, 1.5e6, 0.75)
        spec["runs"]["gain_n30_t_ads_minus-r1"]["values"] = (0.5, 0.53125, 1.4375e6, 0.6875)
        spec["runs"]["gain_n30_t_ads_plus-r1"]["values"] = (0.5625, 0.4375, 1.625e6, 0.8125)
        spec["runs"]["gain_plant_t_ads_minus-r1"]["values"] = (0.875, 0.59375, 1.1875e6, 0.4375)
        spec["runs"]["gain_plant_t_ads_plus-r1"]["values"] = (0.6875, 0.6875, 1.3125e6, 0.5625)
    end
    @test only(filter(r -> r["model"] == "n30" && r["lever"] == "t_ads" && r["quantity"] == "Pu", cmr_table(directory, "gains.csv")))["resolved"] == "false"
    @test cmr_criterion(directory, "(i) dPu/dt_ads")["status"] == "sign unresolved"
    @test cmr_criterion(directory, "N = 30 contradicted")["status"] == "no"
    # An unresolved Pu lever is not a contradiction, and the summary row says which it was.
    @test occursin("sign unresolved: (i) dPu/dt_ads", cmr_criterion(directory, "N = 30 contradicted")["detail"])

    # (d) both resolved, opposite signs: a contradiction of N = 30.
    (; directory) = cmr_run() do spec
        spec["runs"]["gain_plant_t_ads_minus-r1"]["values"] = (0.875, 0.59375, 1.1875e6, 0.4375)
        spec["runs"]["gain_plant_t_ads_plus-r1"]["values"] = (0.6875, 0.6875, 1.3125e6, 0.5625)
    end
    @test cmr_criterion(directory, "(i) dPu/dt_ads")["status"] == "contradiction"
    @test cmr_criterion(directory, "N = 30 contradicted")["status"] == "yes"
end

@testset "CM2 (e), (g): constraint location, outcome (ii) at the controller step, question 23 (b) [plan Sec. 3.5 (B), Criteria (ii); amendment 2026-12-19]" begin
    (; directory, spec) = cmr_run(identity)
    rows = cmr_table(directory, "constraint_location.csv")
    @test [r["max_dt_s"] for r in rows] == ["1.0", "0.5", "0.25"]
    # t*_plant = 64 s (the retune's nominal.toml); cells at 64.25, 64.125 and 64.1875 s.
    @test parse.(Float64, [r["delta_t_ads_star_s"] for r in rows]) == [0.25, 0.125, 0.1875]
    @test all(r -> r["outcome_ii"] == "inside_box" && r["t_ads_star_plant_s"] == "64.0", rows)
    @test [r["controller_step"] for r in rows] == ["true", "false", "false"]
    @test rows[1]["move_towards_plant_s"] == "" && rows[1]["moves_towards_plant"] == ""
    @test parse(Float64, rows[2]["move_towards_plant_s"]) == 0.125 && rows[2]["moves_towards_plant"] == "true"
    @test parse(Float64, rows[3]["move_towards_plant_s"]) == 0.0625 && rows[3]["moves_towards_plant"] == "false"
    @test rows[3]["monotone_recovery"] == "false"   # carried from target1.toml
    p = spec["point"]
    @test parse.(Float64, (rows[1]["t_box_low_s"], rows[1]["t_box_high_s"])) == Tuple(p.t_box)
    @test cmr_criterion(directory, "q23 (b) max_dt = 0.5 s")["status"] == "moves towards plant"
    @test cmr_criterion(directory, "q23 (b) max_dt = 0.25 s")["status"] == "does not move towards plant"
    @test cmr_criterion(directory, "(ii) t_ads* at N = 30 in the decision box, controller step")["status"] == "no contradiction"

    without_point = target -> foreach(k -> delete!(target, k), ("t_ads_s", "t_ads_below_s", "purity", "recovery", "E_T_J_per_kg", "productivity_mol_m3_s"))
    for (status, outcome, verdict, summary) in (
            ("infeasible_in_bounds", "outside_box", "contradiction", "yes"),
            ("lower_end_feasible", "outside_box", "contradiction", "yes"),
            ("stopped_M1", "not evaluated", "not evaluated", "not evaluated"),
        )
        (; directory) = cmr_run() do spec
            target = spec["runs"]["cell_n30_dt1-r1"]["target"]
            target["status"] = status
            status == "lower_end_feasible" || without_point(target)
            status == "stopped_M1" && (target["m1"] = false)
        end
        row = first(cmr_table(directory, "constraint_location.csv"))
        @test row["outcome_ii"] == outcome
        @test cmr_criterion(directory, "(ii) t_ads* at N = 30 in the decision box, controller step")["status"] == verdict
        @test cmr_criterion(directory, "N = 30 contradicted")["status"] == summary
        # Question 23 (b) needs a found t* at the controller step.
        @test cmr_criterion(directory, "q23 (b) max_dt = 0.5 s")["status"] == "not evaluated"
    end
    # Outcome (ii) at a finer step is reported, not a verdict.
    (; directory) = cmr_run() do spec
        target = spec["runs"]["cell_n30_dt4-r1"]["target"]
        target["status"] = "infeasible_in_bounds"
        without_point(target)
    end
    @test last(cmr_table(directory, "constraint_location.csv"))["outcome_ii"] == "outside_box"
    @test cmr_criterion(directory, "(ii) t_ads* at N = 30 in the decision box, controller step")["status"] == "no contradiction"
    @test cmr_criterion(directory, "q23 (b) max_dt = 0.25 s")["status"] == "not evaluated"
    @test cmr_criterion(directory, "N = 30 contradicted")["status"] == "no"
end

@testset "CM2 (f): the steady row (last row when frozen) and M1 (not evaluated, never pass) [mpc-nominal-retune plan; plan Sec. 3.7 M1, amended 2026-12-16]" begin
    (; directory, spec) = cmr_run() do spec
        spec["runs"]["cm_newton_n30_dt2-r1"]["frozen"] = "true"
        spec["runs"]["gain_n30_t_ads_plus-r1"]["converged"] = "false"
        spec["runs"]["gain_plant_P_I_minus-r1"]["fallback"] = "cap"
    end
    # Frozen: the last performance.csv row (0.25, 0.25, 1024, 0.125) against the plant's cycle 0.
    dt2 = cmr_rows(cmr_table(directory, "equal_decisions.csv"), "max_dt_s", "0.5")
    @test parse(Float64, only(cmr_rows(dt2, "quantity", "Pu"))["difference"]) == 0.25 - 0.8125
    @test parse(Float64, only(cmr_rows(dt2, "quantity", "E_T"))["difference"]) == 1024.0 - 1.25e6
    gains = cmr_table(directory, "gains.csv")
    @test all(r -> r["status"] == "not evaluated", filter(r -> r["model"] == "n30" && r["lever"] == "t_ads", gains))
    @test all(r -> r["status"] == "not evaluated", filter(r -> r["model"] == "plant" && r["lever"] == "P_I", gains))
    @test all(r -> r["status"] == "evaluated", filter(r -> r["model"] == "n30" && r["lever"] == "P_I", gains))
    # A gain that is not evaluated is written as no number: its estimate fields are empty.
    estimates = ("central", "forward", "backward", "resolution", "resolved")
    @test all(r -> all(isempty(r[c]) for c in estimates), filter(r -> r["status"] == "not evaluated", gains))
    @test all(r -> !any(isempty(r[c]) for c in estimates), filter(r -> r["status"] == "evaluated", gains))
    @test cmr_criterion(directory, "(i) dPu/dt_ads")["status"] == "not evaluated"
    @test cmr_criterion(directory, "(i) dPu/dP_I")["status"] == "not evaluated"
    @test cmr_criterion(directory, "N = 30 contradicted")["status"] == "not evaluated"
    # The criteria rows name a side that is not evaluated instead of giving its gain; the
    # evaluated plant side is the central difference (0.875 - 0.6875)/(2 h_t) of its Pu.
    pu_t = cmr_criterion(directory, "(i) dPu/dt_ads")
    @test pu_t["value"] == "n30 not evaluated; plant $((0.875 - 0.6875) / (2 * spec["point"].h_t))"
    @test startswith(pu_t["limit"], "n30 not evaluated; plant ")
    @test startswith(cmr_criterion(directory, "(i) dPu/dP_I")["value"], "n30 ") && endswith(cmr_criterion(directory, "(i) dPu/dP_I")["value"], "; plant not evaluated")
    runs = cmr_table(directory, "runs.csv")
    @test only(cmr_rows(runs, "label", "gain_n30_t_ads_plus-r1"))["m1_ok"] == "false"
    @test only(cmr_rows(runs, "label", "gain_plant_P_I_minus-r1"))["m1_ok"] == "false"
    @test only(cmr_rows(runs, "label", "cm_newton_n30_dt2-r1"))["frozen"] == "true"
end

@testset "CM2 (f), (a), (i): a difference or bias whose inputs fail M1 or are not finite is not evaluated [plan Sec. 3.5 Criteria; Sec. 3.7 M1, amended 2026-12-16]" begin
    # The controller-step (A) run fails M1 (Newton did not converge).
    (; directory) = cmr_run(spec -> spec["runs"]["cm_newton_n30_dt1-r1"]["converged"] = "false")
    rows = cmr_table(directory, "equal_decisions.csv")
    dt1, finer = cmr_rows(rows, "max_dt_s", "1.0"), filter(r -> r["max_dt_s"] != "1.0", rows)
    @test length(dt1) == 4
    @test all(r -> (r["m1_model"], r["m1_plant"], r["status"], r["difference"]) == ("false", "true", "not evaluated", ""), dt1)
    @test all(r -> r["status"] == "evaluated" && !isempty(r["difference"]), finer)
    # The values stay readable; only the difference is withheld.
    @test parse(Float64, only(cmr_rows(dt1, "quantity", "Pu"))["value_model"]) == 0.875
    bias = TOML.parsefile(joinpath(directory, "bias.toml"))
    @test (bias["status"], bias["m1_controller"], bias["m1_plant"]) == ("not evaluated", false, true)
    @test !haskey(bias, "bias") && !haskey(bias, "second_target_purity")
    @test cmr_criterion(directory, "bias 4 (b) equals the snapshot")["status"] == "not evaluated"
    # The plant run fails M1 (fallback at its cap): every difference and the bias.
    (; directory) = cmr_run(spec -> spec["runs"]["pg_newton_n100_dt8-r1"]["fallback"] = "cap")
    rows = cmr_table(directory, "equal_decisions.csv")
    @test all(r -> (r["m1_plant"], r["status"], r["difference"]) == ("false", "not evaluated", ""), rows)
    @test cmr_criterion(directory, "bias 4 (b) equals the snapshot")["status"] == "not evaluated"
    # Both pass: the bias is evaluated.
    (; directory) = cmr_run(identity)
    bias = TOML.parsefile(joinpath(directory, "bias.toml"))
    @test (bias["status"], bias["m1_controller"], bias["m1_plant"]) == ("evaluated", true, true)
    # A NaN steady value in runs that pass M1: that quantity's gain and difference are not
    # evaluated, the others are; identical rows with a NaN are equal on the plant side.
    (; directory) = cmr_run() do spec
        spec["runs"]["gain_n30_t_ads_plus-r1"]["values"] = (0.9375, 0.4375, NaN, 0.8125)
        spec["runs"]["pg_newton_n100_dt8-r1"]["values"] = (0.8125, 0.625, 1.25e6, NaN)
        spec["retune_values"] = (0.8125, 0.625, 1.25e6, NaN)
    end
    gains = cmr_table(directory, "gains.csv")
    status = (model, lever, quantity) -> only(filter(r -> r["model"] == model && r["lever"] == lever && r["quantity"] == quantity, gains))["status"]
    @test status("n30", "t_ads", "E_T") == "not evaluated"
    @test status("n30", "t_ads", "Pu") == "evaluated"
    @test status("plant", "P_I", "productivity") == "not evaluated"
    @test status("plant", "P_I", "Re") == "evaluated"
    estimates = ("central", "forward", "backward", "resolution", "resolved")
    nan_gain = only(filter(r -> r["model"] == "n30" && r["lever"] == "t_ads" && r["quantity"] == "E_T", gains))
    @test all(isempty(nan_gain[c]) for c in estimates)
    @test !any(isempty(c) for c in (nan_gain["value_minus"], nan_gain["value_centre"], nan_gain["value_plus"]))
    rows = cmr_table(directory, "equal_decisions.csv")
    @test all(r -> r["status"] == (r["quantity"] == "productivity" ? "not evaluated" : "evaluated"), rows)
    @test cmr_criterion(directory, "plant side: retune evaluation equals the plant run")["status"] == "equal"
end

@testset "CM2 (i): question 4 (b)'s bias against the [bias] snapshot, recorded and flagged, not refused [plan Sec. 7 question 4 (b); amendment 2026-12-19]" begin
    (; directory) = cmr_run(identity)
    bias = TOML.parsefile(joinpath(directory, "bias.toml"))
    @test bias["bias"] === 0.0625                       # 0.875 - 0.8125
    @test bias["second_target_purity"] === 0.9375        # 0.875 + 0.0625
    @test bias["matches_snapshot"] === true
    @test isempty(bias["mismatches"])
    @test cmr_criterion(directory, "bias 4 (b) equals the snapshot")["status"] == "matches"
    (; directory) = cmr_run(spec -> spec["bias"]["second_target_purity"] = 0.9)
    bias = TOML.parsefile(joinpath(directory, "bias.toml"))
    @test bias["matches_snapshot"] === false
    @test bias["mismatches"] == ["second_target_purity"]
    @test bias["second_target_purity"] === 0.9375
    @test cmr_criterion(directory, "bias 4 (b) equals the snapshot")["status"] == "differs"
    (; directory) = cmr_run(spec -> spec["bias"]["plant_css_sha256"] = repeat("0", 64))
    @test TOML.parsefile(joinpath(directory, "bias.toml"))["mismatches"] == ["plant_css_sha256"]
end

@testset "CM2 (h): departures, amplitudes and model of every run checked bitwise, refused before the run directory [plan Sec. 3.5 CM1 content]" begin
    p = cmr_spec()["point"]
    run_config = (label::AbstractString) -> (spec::AbstractDict) -> spec["runs"][label]["config"]
    cases = (
        # The + run's factor one ulp off (t_nom + h)/row_t_ads.
        ("gain_n30_t_ads_plus-r1", "config departures.operating.t_ads", spec -> run_config("gain_n30_t_ads_plus-r1")(spec)["departures"]["operating"]["t_ads"] = nextfloat((p.t_nom + p.h_t) / p.row.t_ads)),
        # The P_I run's P_I factor at the large amplitude.
        ("gain_plant_P_I_plus-r1", "config departures.operating.P_I", spec -> run_config("gain_plant_P_I_plus-r1")(spec)["departures"]["operating"]["P_I"] = (p.row.P_I + 3 * p.h_P) / p.row.P_I),
        # A ± run at another step than its centre.
        ("gain_n30_P_I_minus-r1", "config numerics.max_dt", spec -> run_config("gain_n30_P_I_minus-r1")(spec)["numerics"]["max_dt"] = 0.5),
        # A (A) run whose [css] differs from the plant's.
        ("cm_newton_n30_dt4-r1", "config css.tol", spec -> run_config("cm_newton_n30_dt4-r1")(spec)["css"]["tol"] = 1.0e-8),
        # The plant run off the retune's model.
        ("pg_newton_n100_dt8-r1", "config numerics.ncells", spec -> run_config("pg_newton_n100_dt8-r1")(spec)["numerics"]["ncells"] = 50),
        # A cell whose box is not the decision box.
        ("cell_n30_dt2-r1", "config cell.t_ads_high", spec -> run_config("cell_n30_dt2-r1")(spec)["cell"]["t_ads_high"] = 120.0),
        # A cell with departures (item 5 (B) is at the design feed and nominal P_I).
        ("cell_n30_dt1-r1", "config departures.operating", spec -> run_config("cell_n30_dt1-r1")(spec)["departures"] = Dict{String, Any}("operating" => Dict{String, Any}("P_I" => 1.25))),
        # The override run of the pair at another y_feed than the design's.
        ("pair_plant_override-r1", "config feed_node.y_feed", spec -> run_config("pair_plant_override-r1")(spec)["feed_node"]["y_feed"] = 0.125),
        # The override run of the pair at another flow factor than the lowest 7a flow.
        ("pair_plant_override-r1", "config feed_node.flow_factor", spec -> run_config("pair_plant_override-r1")(spec)["feed_node"]["flow_factor"] = 0.5),
        # The departures run of the pair at another v_feed factor.
        ("pair_plant_departures-r1", "config departures.operating.v_feed", spec -> run_config("pair_plant_departures-r1")(spec)["departures"]["operating"]["v_feed"] = 0.5),
        # Two (A) runs at the same step.
        ("", "(A) runs are at max_dt", spec -> run_config("cm_newton_n30_dt4-r1")(spec)["numerics"]["max_dt"] = 0.5),
        # Two (B) cells at the same step.
        ("", "(B) runs are at max_dt", spec -> run_config("cell_n30_dt4-r1")(spec)["numerics"]["max_dt"] = 0.5),
        # A cell without [numerics] max_dt: refused naming the run, not a KeyError.
        ("cell_n30_dt2-r1", "no [numerics] max_dt", spec -> delete!(run_config("cell_n30_dt2-r1")(spec)["numerics"], "max_dt")),
    )
    for (label, expected, edit!) in cases
        spec = cmr_spec()
        (; message, reports) = cmr_refused(edit!)
        @test occursin(expected, message)
        isempty(label) || @test occursin(spec["runs"][label]["id"], message)
        @test isempty(reports)
    end
    # The lowest 7a flow is the table's minimum, whatever its order (the pair's override
    # run is at minimum(flow_table) - margin_sigmas σ_f, tools/iso_purity_configs.jl).
    (; directory, spec) = cmr_run(spec -> spec["design"]["feed"]["flow_table"] = [1.0, 0.5, 0.75])
    @test parse(Float64, first(cmr_table(directory, "diagnostic_pairs.csv"))["flow_factor"]) === spec["point"].f_axis
end

@testset "CM2 (k): batch membership, exit codes and clean provenance refused before the run directory [experiments rule; report_inputs.jl]" begin
    cases = (
        # A label that is not a member of its batch.
        ("no member labelled", spec -> spec["config"]["constraint_location"]["labels"][2] = "cell_n30_dt2"),
        # A member that exited with an error.
        ("exitcode", spec -> spec["runs"]["gain_plant_t_ads_minus-r1"]["member"]["exitcode"] = 1),
        # A run from a dirty tree.
        ("dirty", spec -> spec["runs"]["cm_newton_n30_dt2-r1"]["provenance"]["dirty"] = true),
        # A run off origin/main.
        ("on_origin_main", spec -> spec["runs"]["gain_n30_P_I_plus-r1"]["provenance"]["on_origin_main"] = false),
        # The retune not finished cleanly.
        ("dirty", spec -> spec["retune_provenance"]["dirty"] = true),
        # The nominal-point snapshot not of this retune's nominal.toml.
        ("nominal_toml_sha256", spec -> spec["nominal_point"]["nominal_toml_sha256"] = repeat("0", 64)),
        # A batch that failed.
        ("failed", spec -> spec["batches"]["item5"] = Dict{String, Any}("failed" => true)),
        # An unknown config entry.
        ("unknown", spec -> spec["config"]["plant"]["extra"] = 1),
    )
    for (word, edit!) in cases
        (; message, reports) = cmr_refused(edit!)
        @test occursin(word, message)
        @test isempty(reports)
    end
end

@testset "CM2 (m): the plant's bar, the snapshot, target1.toml, the retune's grid and the single runs checked, refused before the run directory [plan Sec. 2.1 Plant; Sec. 3.5 (A), (B); experiments rule]" begin
    spec0 = cmr_spec()
    retune_id, report_id = spec0["config"]["plant"]["retune"], spec0["config"]["plant"]["pg_report"]
    cell_id = spec0["runs"]["cell_n30_dt2-r1"]["id"]
    target = (spec::AbstractDict) -> spec["runs"]["cell_n30_dt2-r1"]["target"]
    without_end_time = (root::AbstractString) -> begin
        path = joinpath(root, retune_id, "provenance.toml")
        provenance = TOML.parsefile(path)
        delete!(provenance, "end_time")
        open(io -> TOML.print(io, provenance), path, "w")
    end
    cases = (
        # targets.csv: the plant's row of an entry names another run, has another unit, or is not one row.
        ("v7-recovery-min-pl0.07bar: run \"css_cycle_other\", not the plant run", spec -> spec["targets"][2]["run"] = "css_cycle_other"),
        ("v7-energy-pl0.07bar: unit \"kJ/kg\", not \"J/kg\"", spec -> spec["targets"][3]["unit"] = "kJ/kg"),
        ("has 2 rows of v7-purity-min-pl0.07bar", spec -> push!(spec["targets"], deepcopy(spec["targets"][1]))),
        # The nominal-point snapshot of another retune, or with another [nominal].
        ("run_id \"nominal_retune_other\", not the retune $retune_id", spec -> spec["nominal_point"]["run_id"] = "nominal_retune_other"),
        ("[nominal] is not", spec -> spec["nominal_point"]["nominal"] = merge(spec["nominal"], Dict{String, Any}("recovery" => 0.5))),
        # The retune's resolution is not the cells' design.
        ("the retune's dt_resolution_s = 0.125 s", spec -> spec["nominal"]["dt_resolution_s"] = 0.125),
        # The retune's grid: another step, or an origin off the cells' grid by a quarter step.
        ("[retune] dt_resolution = 0.125 s", spec -> spec["retune_config"]["retune"]["dt_resolution"] = 0.125),
        ("not on the retune's grid", spec -> spec["retune_config"]["retune"]["t_ads_low"] = 50.078125),
        # target1.toml of a cell: not target 1, not the design feed, not the row's P_I, another resolution.
        ("$cell_id: target1.toml target_index = 2", spec -> target(spec)["target_index"] = 2),
        ("$cell_id: target1.toml feed = \"node\"", spec -> target(spec)["feed"] = "node"),
        ("$cell_id: target1.toml P_I_Pa = 54000.0", spec -> target(spec)["P_I_Pa"] = 54000.0),
        ("$cell_id: target1.toml dt_resolution_s = 0.125 s", spec -> target(spec)["dt_resolution_s"] = 0.125),
        # The single runs: the retune unfinished, the report without provenance.
        ("run $retune_id: provenance.toml has no end_time", spec -> spec["after_write"] = without_end_time),
        ("run $report_id: no provenance.toml", spec -> spec["after_write"] = root -> rm(joinpath(root, report_id, "provenance.toml"))),
        # A member run without its config.toml: refused naming it, not a SystemError.
        ("$(spec0["runs"]["gain_plant_P_I_plus-r1"]["id"]): no config.toml", spec -> spec["after_write"] = root -> rm(joinpath(root, spec0["runs"]["gain_plant_P_I_plus-r1"]["id"], "config.toml"))),
    )
    for (expected, edit!) in cases
        (; message, reports) = cmr_refused(edit!)
        @test occursin(expected, message)
        @test isempty(reports)
    end
end

@testset "CM2 (l): the plant's diagnostic pair, override minus departures, differences only [plan Sec. 2.2; amendment 2026-12-19]" begin
    (; directory, spec) = cmr_run(identity)
    rows = cmr_table(directory, "diagnostic_pairs.csv")
    @test length(rows) == 4
    expected = Dict("Pu" => 0.03125, "Re" => -0.03125, "E_T" => -62500.0, "productivity" => -0.0625)
    for r in rows
        @test parse(Float64, r["difference"]) == expected[r["quantity"]]
        @test r["model"] == "plant" && r["ncells"] == "40" && r["max_dt_s"] == "0.125"
        @test r["run_override"] == spec["runs"]["pair_plant_override-r1"]["id"]
    end
    @test all(r -> (r["m1_override"], r["m1_departures"], r["status"]) == ("true", "true", "evaluated"), rows)
    @test parse(Float64, rows[1]["flow_factor"]) === spec["point"].f_axis
    @test !any(occursin("pair", r["criterion"]) for r in cmr_table(directory, "criteria.csv"))
end

@testset "CM2 (l), (f): a pair difference whose runs fail M1 or whose values are not finite is not evaluated [plan Sec. 2.2; Sec. 3.5 Criteria; Sec. 3.7 M1, amended 2026-12-16]" begin
    # Either member failing M1 withholds every difference; the values stay readable.
    for (label, edit, m1) in (
            ("pair_plant_override-r1", ("converged", "false"), ("false", "true")),
            ("pair_plant_departures-r1", ("fallback", "cap"), ("true", "false")),
        )
        (; directory) = cmr_run(spec -> spec["runs"][label][edit[1]] = edit[2])
        rows = cmr_table(directory, "diagnostic_pairs.csv")
        @test length(rows) == 4
        @test all(r -> (r["m1_override"], r["m1_departures"], r["status"], r["difference"]) == (m1..., "not evaluated", ""), rows)
        @test parse(Float64, only(cmr_rows(rows, "quantity", "Pu"))["value_override"]) == 0.90625
    end
    # A NaN value in runs that pass M1: only that quantity's difference is not evaluated.
    (; directory) = cmr_run(spec -> spec["runs"]["pair_plant_departures-r1"]["values"] = (0.875, NaN, 1.125e6, 0.375))
    rows = cmr_table(directory, "diagnostic_pairs.csv")
    re = only(cmr_rows(rows, "quantity", "Re"))
    @test (re["status"], re["difference"]) == ("not evaluated", "")
    others = filter(r -> r["quantity"] != "Re", rows)
    @test all(r -> r["status"] == "evaluated", others)
    @test parse(Float64, only(cmr_rows(others, "quantity", "Pu"))["difference"]) == 0.90625 - 0.875
end

@testset "CM2 (smoke): every output with its header, the criteria rows, inputs read from a separate results root [experiments rule; plan Sec. 3.5]" begin
    directory = mktempdir()
    spec = cmr_spec()
    spec["config"]["inputs"]["results_root"] = joinpath(directory, "results")
    paths = cmr_write!(spec, directory)
    before = readdir(paths.root)
    output = mktempdir()
    run_directory = cmr_main(paths; output_root = output)
    @test dirname(run_directory) == output
    @test readdir(paths.root) == before
    for (name, header) in CMR_HEADERS
        lines = readlines(joinpath(run_directory, name))
        @test split(first(lines), ',') == header
    end
    @test [r["criterion"] for r in cmr_table(run_directory, "criteria.csv")] == CMR_CRITERIA
    @test cmr_criterion(run_directory, "(D) one-cycle prediction error")["status"] == "not evaluated here"
    for name in ("inputs.toml", "bias.toml", "config.toml", "provenance.toml")
        @test isfile(joinpath(run_directory, name))
    end
    @test haskey(TOML.parsefile(joinpath(run_directory, "provenance.toml")), "end_time")
    inputs = TOML.parsefile(joinpath(run_directory, "inputs.toml"))
    tracked = ("design", "nominal_point", "iso_purity_design", "iso_purity_inputs", "retune_config")
    @test [f["path"] for f in inputs["files"]] == [spec["config"]["inputs"][k] for k in tracked]
    @test inputs["results_root"] == joinpath(directory, "results")
    @test inputs["t_ads_factor"] === spec["point"].factor
    # Every run-directory file read, with its run and SHA-256 (the report's decoy.csv is not read).
    css_ids = [run["id"] for run in values(spec["runs"]) if run["kind"] == "css"]
    cell_ids = [run["id"] for run in values(spec["runs"]) if run["kind"] == "cell"]
    retune_id, report_id = spec["config"]["plant"]["retune"], spec["config"]["plant"]["pg_report"]
    expected_files = vcat(
        [joinpath(id, "batch.toml") for id in values(spec["config"]["batches"])],
        [joinpath(retune_id, f) for f in ("provenance.toml", "config.toml", "nominal.toml", "iter3_css.csv", "iter3_performance.csv")],
        [joinpath(id, f) for id in css_ids for f in ("provenance.toml", "config.toml", "css.csv", "performance.csv")],
        [joinpath(id, f) for id in cell_ids for f in ("provenance.toml", "config.toml", "target1.toml")],
        [joinpath(report_id, f) for f in ("provenance.toml", "targets.csv")],
    )
    run_files = inputs["run_files"]
    @test length(run_files) == 3 + 5 + 4 * 14 + 3 * 3 + 2
    @test sort([f["path"] for f in run_files]) == sort(expected_files)
    @test all(f -> f["run"] == first(splitpath(f["path"])), run_files)
    @test all(f -> f["sha256"] == bytes2hex(open(sha256, joinpath(paths.root, f["path"]))), run_files)
    # runs.csv records each run's commit; the triples mix commits (amendment 2026-12-19).
    runs = cmr_table(run_directory, "runs.csv")
    @test only(cmr_rows(runs, "label", "cm_newton_n30_dt1-r1"))["commit"] == CMR_COMMITS["equal_decisions"]
    @test only(cmr_rows(runs, "label", "pg_newton_n100_dt8-r1"))["commit"] == CMR_COMMITS["plant"]
    @test only(cmr_rows(runs, "label", "gain_plant_P_I_plus-r1"))["commit"] == CMR_COMMITS["item5"]
    @test length(runs) == 3 + 1 + 1 + 3 + 8 + 2   # (A), plant, retune evaluation, cells, gains, pair
    @test only(cmr_rows(runs, "role", "retune_evaluation"))["run"] == spec["config"]["plant"]["retune"]
end
