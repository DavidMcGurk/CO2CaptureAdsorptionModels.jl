# Test CL55 of docs/plans/mpc-closed-loop-harness.md, Sec. 4 (the UKF gate's criterion in
# the closed-loop report, PR 1 of the gate; test list approved by the user on 2026-12-28):
# experiments/closed_loop_report.jl with a `[gate]` table on fabricated UKF and NoCorrection
# runs (CL21's fabrication, test/closed_loop_report_helpers.jl), every value by hand from
# dyadic inputs. Warm-up rows carry errors that would change the result if read.
#
# Interfaces this test fixes: the report config's optional `[gate]` table, `ukf` and `twin`
# (run IDs among `[[runs]]`). With it the report writes gate.csv (`inventory`,
# `ukf_max_mol`, `twin_max_mol`, `ukf_mean_mol`, `twin_mean_mol`, `no_worse`; one row per
# inventory gas_CO2, gas_N2, adsorbed_CO2, adsorbed_N2: the largest and the mean
# |estimate - plant| over estimates.csv after the warm-up, both call kinds, decision and
# cycle_end, open point 8) and a criteria.csv row "Gate": pass if the UKF's largest error is
# no larger than the twin's in every inventory (a tie passes), fail if larger in any or if
# the UKF run is incomplete (a failed sigma point ends the run: SigmaPointFailed is not
# caught by the policy, so it leaves an incomplete run), "not evaluated" (never pass) for a
# twin that is not listed or a pair whose configs differ outside `[estimator]`. Without
# `[gate]`, neither is written (CL21's outputs unchanged).
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(clr_fabricated) || include("closed_loop_report_helpers.jl")

"""
    clg_estimates(errors::AbstractDict) -> Vector{Dict{String, Any}}

estimates.csv rows of a fabricated 3-cycle run (cycle 1 the warm-up; 2, 2 and 3 decisions
and a cycle end per cycle, as `clr_loop_run`), the plant at 1 mol per inventory and the
estimate at 1 + the error: `errors[k]` lists per call of cycle k the four errors (gas CO2,
gas N2, adsorbed CO2, adsorbed N2), the last the cycle end.
"""
function clg_estimates(errors::AbstractDict)
    rows = Dict{String, Any}[]
    for k in 1:3, (c, e) in enumerate(errors[k])
        last_call = c == length(errors[k])
        row = Dict{String, Any}(
            "cycle" => k, "warmup" => k == 1, "call" => last_call ? "cycle_end" : "decision", "point" => last_call ? 0 : c,
            "tau_s" => last_call ? 0.0 : 4.0 * c,
        )
        for (name, error) in zip(("gas_CO2", "gas_N2", "adsorbed_CO2", "adsorbed_N2"), e)
            row["estimate_$(name)_mol"] = 1.0 + error
            row["plant_$(name)_mol"] = 1.0
        end
        push!(rows, row)
    end
    return rows
end

"""
    clg_run(root::AbstractString, name::AbstractString, estimator::AbstractString, errors::AbstractDict; finished::Bool = true) -> String

A fabricated run `name` in `root` (`clr_fabricate` of `clr_loop_run`) with `estimator` and
the estimates of `errors` (`clg_estimates`).
"""
function clg_run(root::AbstractString, name::AbstractString, estimator::AbstractString, errors::AbstractDict; finished::Bool = true)
    run = merge(clr_loop_run(), (; estimator, estimates = clg_estimates(errors)))
    directory = clr_fabricate(root, name, run; maxrss = 2^32, finished)
    loop = shared_sandbox(CLR_LOOP_SCRIPT)
    clr_write_csv(joinpath(directory, "estimates.csv"), sandbox_global(loop, :ESTIMATE_COLUMNS), run.estimates)
    return directory
end

if !@isdefined(CLG_TWIN)
    # The twin's errors (mol): after the warm-up the largest |error| per inventory is 2^-4,
    # 2^-6, 2^-3, 2^-5; cycle 1 (warm-up) has 1 everywhere.
    const CLG_TWIN = Dict(
        1 => [(1.0, 1.0, 1.0, 1.0), (1.0, 1.0, 1.0, 1.0), (1.0, 1.0, 1.0, 1.0)],
        2 => [(2.0^-4, 0.0, 0.0, 0.0), (0.0, -2.0^-6, 2.0^-3, 0.0), (0.0, 0.0, 0.0, 2.0^-5)],
        3 => [(0.0, 0.0, -2.0^-3, 0.0), (2.0^-5, 0.0, 0.0, 0.0), (0.0, 2.0^-6, 0.0, 0.0), (0.0, 0.0, 0.0, -2.0^-5)],
    )
    # The UKF's errors: better in gas CO2 (2^-5) and adsorbed CO2 (2^-4), a tie in gas N2
    # (2^-6) and adsorbed N2 (2^-5, at a cycle end); its warm-up errors (8 mol) would make it
    # worse in every inventory if read.
    const CLG_UKF = Dict(
        1 => [(8.0, 8.0, 8.0, 8.0), (8.0, 8.0, 8.0, 8.0), (8.0, 8.0, 8.0, 8.0)],
        2 => [(2.0^-5, 0.0, 0.0, 0.0), (0.0, 2.0^-6, -2.0^-4, 0.0), (0.0, 0.0, 0.0, 0.0)],
        3 => [(0.0, 0.0, 0.0, 0.0), (-2.0^-6, 0.0, 0.0, 0.0), (0.0, 0.0, 2.0^-5, 0.0), (0.0, 0.0, 0.0, 2.0^-5)],
    )
end

"""
    clg_report(root::AbstractString, runs::AbstractVector, gate::AbstractDict) -> String

The report over the `runs` (id, machine, directory) of `root` with the `[gate]` table
`gate`; its run directory.
"""
function clg_report(root::AbstractString, runs::AbstractVector, gate::AbstractDict)
    config = clr_config(joinpath(mktempdir(), "report.toml"), runs; tables = Dict{String, Any}("gate" => gate))
    return clr_report(config, root)
end

"""
    clg_gate_row(directory::AbstractString) -> Dict{String, String}

The "Gate" row of the report's criteria.csv.
"""
clg_gate_row(directory::AbstractString) = only(filter(r -> r["criterion"] == "Gate", clr_rows(directory, "criteria.csv")))

@testset "CL55: the gate criterion in the closed-loop report: per inventory the largest and the mean |estimate - plant| after the warm-up over both call kinds, by hand; a tie passes, one inventory worse fails, an incomplete UKF run fails; a missing twin or a pair differing outside [estimator] is not evaluated [harness plan CL55; gate rule of 27 Dec; filter plan question 6 (b); open point 8]" begin
    root = mktempdir()
    clg_run(root, "gate_ukf", "ukf", CLG_UKF)
    clg_run(root, "gate_twin", "no_correction", CLG_TWIN)
    pair = [("ukf", "cluster", "gate_ukf"), ("twin", "cluster", "gate_twin")]
    gate = Dict{String, Any}("ukf" => "ukf", "twin" => "twin")

    @testset "pass: two inventories better, two tied; values by hand" begin
        report = clg_report(root, pair, gate)
        rows = Dict(r["inventory"] => r for r in clr_rows(report, "gate.csv"))
        @test sort!(collect(keys(rows))) == sort(["gas_CO2", "gas_N2", "adsorbed_CO2", "adsorbed_N2"])
        # Largest after the warm-up; means over the 7 rows of cycles 2 and 3.
        by_hand = Dict(
            "gas_CO2" => (2.0^-5, 2.0^-4, (2.0^-5 + 2.0^-6) / 7, (2.0^-4 + 2.0^-5) / 7),
            "gas_N2" => (2.0^-6, 2.0^-6, 2.0^-6 / 7, (2.0^-6 + 2.0^-6) / 7),
            "adsorbed_CO2" => (2.0^-4, 2.0^-3, (2.0^-4 + 2.0^-5) / 7, (2.0^-3 + 2.0^-3) / 7),
            "adsorbed_N2" => (2.0^-5, 2.0^-5, 2.0^-5 / 7, (2.0^-5 + 2.0^-5) / 7),
        )
        for (name, (ukf_max, twin_max, ukf_mean, twin_mean)) in by_hand
            row = rows[name]
            @test parse(Float64, row["ukf_max_mol"]) == ukf_max
            @test parse(Float64, row["twin_max_mol"]) == twin_max
            # A sum of dyadic values (exact) divided by 7: one rounding.
            @test isapprox(parse(Float64, row["ukf_mean_mol"]), ukf_mean; rtol = eps())
            @test isapprox(parse(Float64, row["twin_mean_mol"]), twin_mean; rtol = eps())
            @test row["no_worse"] == "true"
        end
        @test clg_gate_row(report)["status"] == "pass"
    end

    @testset "fail: one inventory worse, at a cycle end" begin
        worse = deepcopy(CLG_UKF)
        worse[3][end] = (0.0, 0.0, 0.0, 2.0^-4)
        clg_run(root, "gate_ukf_worse", "ukf", worse)
        report = clg_report(root, [("ukf", "cluster", "gate_ukf_worse"), ("twin", "cluster", "gate_twin")], gate)
        rows = Dict(r["inventory"] => r for r in clr_rows(report, "gate.csv"))
        @test rows["adsorbed_N2"]["no_worse"] == "false"
        @test count(r -> r["no_worse"] == "false", values(rows)) == 1
        @test clg_gate_row(report)["status"] == "fail"
    end

    @testset "fail: an incomplete UKF run (a failed sigma point ends the run)" begin
        clg_run(root, "gate_ukf_incomplete", "ukf", CLG_UKF; finished = false)
        report = clg_report(root, [("ukf", "cluster", "gate_ukf_incomplete"), ("twin", "cluster", "gate_twin")], gate)
        @test clg_gate_row(report)["status"] == "fail"
    end

    @testset "not evaluated: a twin not listed; a pair whose configs differ outside [estimator]" begin
        report = clg_report(root, [("ukf", "cluster", "gate_ukf")], gate)
        @test clg_gate_row(report)["status"] == "not evaluated"
        directory = clg_run(root, "gate_twin_other", "no_correction", CLG_TWIN)
        config = TOML.parsefile(joinpath(directory, "config.toml"))
        config["seed"] = config["seed"] + 1
        open(io -> TOML.print(io, config), joinpath(directory, "config.toml"), "w")
        report = clg_report(root, [("ukf", "cluster", "gate_ukf"), ("twin", "cluster", "gate_twin_other")], gate)
        @test clg_gate_row(report)["status"] == "not evaluated"
        # An incomplete UKF run with a run that is not its twin: the pair is checked first, so
        # this is not evaluated, never a fail of the UKF.
        report = clg_report(root, [("ukf", "cluster", "gate_ukf_incomplete"), ("twin", "cluster", "gate_twin_other")], gate)
        @test clg_gate_row(report)["status"] == "not evaluated"
    end

    @testset "without [gate], no gate.csv and no Gate row" begin
        config = clr_config(joinpath(mktempdir(), "report.toml"), pair)
        report = clr_report(config, root)
        @test !isfile(joinpath(report, "gate.csv"))
        @test !any(r -> r["criterion"] == "Gate", clr_rows(report, "criteria.csv"))
    end
end
