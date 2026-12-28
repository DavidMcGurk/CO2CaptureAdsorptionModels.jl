# Tests CL21 (W29) and CL47 (e) (W35, W37; PR C: the same criteria with W21c's columns and
# files added) of docs/plans/mpc-closed-loop-harness.md, Sec. 4: the pilot report
# experiments/closed_loop_report.jl on fabricated run directories of
# experiments/closed_loop.jl, every criterion CP1-CP9 of Sec. 5 against the value computed
# here by hand from the synthetic inputs (exactly: the inputs are dyadic where a sum or
# difference is taken, so the results do not depend on the order of operations); a
# missing input gives "not evaluated", never "pass"; and its smoke run on the smoke run of
# experiments/closed_loop.jl (CL19's run, shared when test/closed_loop.jl ran first in
# this session). Everything is written under mktempdir(); nothing in the repository changes.
#
# Interfaces these tests fix, where the plan names none: `main(config_path; root =
# results_root(), repository = package_root())` writes runs.csv, cp7.csv, cp8.csv,
# delta_band.csv, cp9.csv and criteria.csv. Warm-up cycles (`[run] warmup_cycles` of each
# run's config) are excluded from every criterion read over cycles (plan Sec. 2.4).
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(clr_fabricated) || include("closed_loop_report_helpers.jl")

@testset "CL21: the closed-loop report on fabricated run directories: every criterion CP1-CP9 as computed by hand, warm-up cycles excluded [closed-loop plan Sec. 5; decisions of 2026-12-18]" begin
    (; root, work, manifest) = clr_fabricated()
    phase_a = [("r2", "cluster", "closed_loop_r2"), ("r5", "cluster", "closed_loop_r5"), ("r6", "cluster", "closed_loop_r6"), ("r7", "mac", "mac/closed_loop_r7")]
    config = clr_config(
        joinpath(work, "closed_loop_report.toml"), phase_a;
        inputs = Dict{String, Any}(
            "array_manifest" => manifest, "array_check" => "array_check_pass", "sacct_export" => "sacct_pass.txt",
            "backup_log" => "backup_pass.log", "timed_budget_run" => "decision_timing_w21b",
        ),
        tables = Dict{String, Any}(
            "determinism" => Dict("runs" => ["r2", "r6"]), "machines" => Dict("runs" => ["r7", "r6"]),
            "sizing" => Dict("runs" => ["r5", "r6"]),
        ),
    )
    repository_before = smoke_repository_files(CLR_ROOT)
    directory = clr_report(config, root)
    @test smoke_repository_files(CLR_ROOT) == repository_before
    @test realpath(dirname(directory)) == realpath(root)
    @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
    criteria = clr_rows(directory, "criteria.csv")
    @test [r["criterion"] for r in criteria] == CLR_CRITERIA
    status = clr_criteria(directory)
    s = (x::Any) -> string(x)

    # CP1: four runs complete, every sacct allocation row exits 0:0 and names r2, r5 and r6,
    # the array check passed, every run directory backed up.
    for name in ("CP1 (outputs)", "CP1 (exit codes)", "CP1 (array_check)", "CP1 (backup)", "CP1")
        @test status[name] == ("pass", "0")
    end
    # CP2 over cycles 2 and 3 only: the largest |r| / B is r6's (2^-20 + 2^-50) / 2^-20,
    # within B + B_fp; cycle 1's residual of 1 mol is left out.
    @test status["CP2"] == ("pass", s((2.0^-20 + 2.0^-50) / 2.0^-20))
    # CP3: after the warm-up every decision causal and the only refusal is for a bound
    # (cycle 1 has a non-causal decision and a refusal for t_solve).
    @test status["CP3"] == ("pass", "0")
    # CP4: r2 and r6 differ only in timing.csv, decision_timing.csv, provenance.toml,
    # load_timing.toml, controller_css_timing.csv and css_timing.csv.
    @test status["CP4"] == ("pass", "0")
    # CP5 over the cluster runs: the largest peak is r2's 6 GiB of the 8 GiB request, 0.75,
    # at the limit; r7's 8 GiB on the Mac has no request.
    cp5 = only(r for r in criteria if r["criterion"] == "CP5")
    @test (cp5["status"], cp5["value"], cp5["limit"]) == ("pass", "0.75", "0.75")
    # CP6: re-planning NoCorrection on the cluster, r2 (48, 32 s) and r6 (40, 24 s) after
    # the warm-up: 36 s per cycle × 250 = 9000 s against half of 72 h.
    cp6 = only(r for r in criteria if r["criterion"] == "CP6")
    @test (cp6["status"], cp6["value"], cp6["limit"]) == ("pass", "9000.0", "129600.0")
    # CP7 (r7, r6): cycle 2's plans equal, cycle 3's differ in P_I only (cycle 1's, which
    # differ in t_ads, are the warm-up).
    @test status["CP7"] == ("reported", "3")
    # CP8: the largest number of candidates per decision after the warm-up is 8 (cycle 1
    # has 10), the budget of W21b's stand-in run 8.
    cp8 = only(r for r in criteria if r["criterion"] == "CP8 (real time)")
    @test (cp8["status"], cp8["value"], cp8["limit"]) == ("pass", "8", "8")
    @test status["CP8"][1] == "reported"
    # CP9 over r5 and r6: means after the warm-up Pu 0.84375, 0.90625; Re 0.5, 0.6875;
    # Re_omega 0.5, 0.75; sample SD with n - 1 = 1.
    sd = (a::Real, b::Real) -> (m = (a + b) / 2; sqrt(((a - m)^2 + (b - m)^2) / (2 - 1)))
    @test status["CP9 (SD Pu)"] == ("reported", s(sd(0.84375, 0.90625)))
    @test status["CP9 (SD Re)"] == ("reported", s(sd(0.5, 0.6875)))
    @test status["CP9 (SD Re_omega)"] == ("reported", s(sd(0.5, 0.75)))

    runs = Dict(r["id"] => r for r in clr_rows(directory, "runs.csv"))
    @test sort!(collect(keys(runs))) == ["r2", "r5", "r6", "r7"]
    r6 = runs["r6"]
    @test (r6["machine"], r6["rung"], r6["estimator"], r6["complete"], r6["problems"]) == ("cluster", "replanning", "no_correction", "true", "")
    @test (r6["cycles"], r6["warmup_cycles"], r6["maxrss_bytes"], r6["job_memory_bytes"], r6["maxrss_over_job"]) == ("3", "1", s(2^32), s(2^33), "0.5")
    @test (r6["cost_per_cycle_s"], r6["max_residual_ratio"], r6["balance_within_bound"]) == ("32.0", s((2.0^-20 + 2.0^-50) / 2.0^-20), "true")
    @test (r6["noncausal_decisions"], r6["t_solve_refusals"]) == ("0", "0")
    @test (runs["r5"]["rung"], runs["r5"]["max_residual_ratio"], runs["r5"]["cost_per_cycle_s"]) == ("nominal", "0.25", "2.5")
    @test (runs["r7"]["machine"], runs["r7"]["job_memory_bytes"], runs["r7"]["maxrss_over_job"]) == ("mac", "", "")

    # CP8, reported per run over cycles 2 and 3 (clr_loop_run's docstring).
    rows = Dict(r["id"] => r for r in clr_rows(directory, "cp8.csv"))
    r6 = rows["r6"]
    expected = Dict(
        "cycles_used" => "2", "decisions" => "5", "decisions_per_cycle_mean" => s(5 / 2), "decisions_per_cycle_min" => "2",
        "decisions_per_cycle_max" => "3", "candidates_mean" => s(20 / 5), "candidates_max" => "8", "failed_mean" => s(4 / 5),
        "failed_max" => "3", "decision_time_mean_s" => s(7.125 / 5), "decision_time_max_s" => "2.25", "threads_max" => "1",
        "infeasible_decisions" => "1", "upper_bound_stops" => "1", "merged_stops" => "1", "decision_changes" => "1",
        "refused_plans" => "1", "setter_refusals" => "2", "cycles_below_Pu_min" => "1", "prediction_cycles" => "2",
        "Pu_error_max" => s(2.0^-6), "Re_error_max" => "0.125", "beta_error_max" => "0.0625",
        "inventory_error_gas_CO2_max_mol" => s(2.0^-8), "inventory_error_gas_N2_max_mol" => s(2.0^-12),
        "inventory_error_adsorbed_CO2_max_mol" => s(2.0^-6), "inventory_error_adsorbed_N2_max_mol" => "0.0",
        "delta_band_decisions" => "1", "delta_band_gap_max" => s(0.84375 - 0.8),
    )
    for (name, value) in expected
        @test (name, r6[name]) == (name, value)
    end
    r5 = rows["r5"]
    @test (r5["decisions"], r5["cycles_below_Pu_min"], r5["decision_changes"], r5["prediction_cycles"]) == ("0", "2", "0", "0")
    @test (r5["candidates_max"], r5["decision_time_mean_s"], r5["inventory_error_gas_CO2_max_mol"]) == ("", "", "")
    # The δ band of question 7, two-sided, of distinct plans: the chosen Pu 0.875 with 0.876
    # and 0.874 inside it, 0.873 outside; the repeats and the near copy are not counted;
    # the best Re_omega inside 0.84375.
    band = only(r for r in clr_rows(directory, "delta_band.csv") if r["id"] == "r6")
    @test (band["cycle"], band["point"], band["Pu"], band["Re_omega"]) == ("2", "1", "0.875", "0.8")
    @test (band["band_candidates"], band["band_best_Re_omega"], band["gap_Re_omega"]) == ("3", "0.84375", s(0.84375 - 0.8))

    # CP7 per cycle after the warm-up, r7 less r6; E_T = E / (n_CO2,evac M_CO2) with 1 mol.
    M_CO2 = haghpanah2013_parameters().energy.M_CO2
    cp7 = clr_rows(directory, "cp7.csv")
    @test [(r["first"], r["second"], r["cycle"], r["decisions_equal"]) for r in cp7] == [("r7", "r6", "2", "true"), ("r7", "r6", "3", "false")]
    @test [(r["diff_Pu"], r["diff_Re"], r["diff_beta"], r["diff_E_T_J_kg"]) for r in cp7] ==
        [("0.0", "0.0", "0.0", "0.0"), (s(2.0^-10), "0.0", s(-2.0^-9), s(1000.5 / M_CO2 - 1000.0 / M_CO2))]

    # CP9's per-run rows: two cycles after the warm-up, so the lag-1 autocorrelation of Pu
    # is Σ d_k d_{k+1} / Σ d_k² = -x² / 2x² = -0.5.
    cp9 = Dict(r["id"] => r for r in clr_rows(directory, "cp9.csv"))
    @test (cp9["r6"]["cycles_used"], cp9["r6"]["autocorr_Pu_lag1"], cp9["r6"]["mean_Pu"], cp9["r6"]["mean_Re"], cp9["r6"]["mean_Re_omega"]) ==
        ("2", "-0.5", "0.90625", "0.6875", "0.75")
    @test (cp9["r5"]["mean_Pu"], cp9["r5"]["mean_Re"], cp9["r5"]["mean_Re_omega"]) == ("0.84375", "0.5", "0.5")
end

@testset "CL21: every criterion that can fail fails on fabricated runs that break it, each counted by hand [closed-loop plan Sec. 5]" begin
    (; root, work, manifest) = clr_fabricated()
    runs = [
        ("r2", "cluster", "closed_loop_r2"), ("r2b", "cluster", "closed_loop_r2b"), ("r5", "cluster", "closed_loop_r5"),
        ("r6", "cluster", "closed_loop_r6"), ("r7", "mac", "mac/closed_loop_r7"), ("r9", "cluster", "closed_loop_r9"),
    ]
    config = clr_config(
        joinpath(work, "closed_loop_report_failing.toml"), runs;
        inputs = Dict{String, Any}(
            "array_manifest" => manifest, "array_check" => "array_check_fail", "sacct_export" => "sacct_fail.txt",
            "backup_log" => "backup_fail.log", "timed_budget_run" => "decision_timing_w21b_7",
        ),
        # B_fp below r6's 2^-50 mol over its bound; half the memory request; 1 % of 72 h.
        criteria = Dict{String, Any}("b_fp_mol" => 1.0e-16, "memory_fraction" => 0.5, "qos_fraction" => 0.01),
        tables = Dict{String, Any}("determinism" => Dict("runs" => ["r2b", "r6"])),
    )
    directory = clr_report(config, root)
    status = clr_criteria(directory)
    s = (x::Any) -> string(x)
    # r9 has no end time; task 2 (r5) exited 1; the array check failed with one problem;
    # r5 is not in the backup log.
    @test status["CP1 (outputs)"] == ("fail", "1")
    @test occursin("r9", only(r for r in clr_rows(directory, "criteria.csv") if r["criterion"] == "CP1 (outputs)")["detail"])
    @test status["CP1 (exit codes)"] == ("fail", "1")
    @test status["CP1 (array_check)"] == ("fail", "1")
    @test status["CP1 (backup)"] == ("fail", "1")
    @test status["CP1"] == ("fail", "4")
    @test status["CP2"] == ("fail", s((2.0^-20 + 2.0^-50) / 2.0^-20))
    # r2b's plan at cycle 2, point 2 refused for t_solve.
    @test status["CP3"] == ("fail", "1")
    # r2b and r6 differ in decisions.csv (and in the excluded files).
    @test status["CP4"] == ("fail", "1")
    @test occursin("decisions.csv", only(r for r in clr_rows(directory, "criteria.csv") if r["criterion"] == "CP4")["detail"])
    @test status["CP5"] == ("fail", "0.75")
    # r2, r2b (48, 32 s each) and r6 (40, 24 s): 224 / 6 s per cycle × 250 against 2592 s;
    # r9 is incomplete.
    @test status["CP6"] == ("fail", s(224 / 6 * 250))
    @test status["CP8 (real time)"] == ("fail", "8")
    # Not configured here: CP7's and CP9's runs.
    @test status["CP7"][1] == "not evaluated"
    @test all(name -> status[name][1] == "not evaluated", ("CP9 (SD Pu)", "CP9 (SD Re)", "CP9 (SD Re_omega)"))
end

@testset "CL21: a criterion whose inputs are absent is \"not evaluated\", never \"pass\" [closed-loop plan Sec. 5; decisions of 2026-12-18]" begin
    (; root, work) = clr_fabricated()
    # The nominal run only; no [inputs]; CP4's, CP7's and CP9's runs not listed (phase A has
    # no r3, r8-r10).
    config = clr_config(
        joinpath(work, "closed_loop_report_absent.toml"), [("r5", "cluster", "closed_loop_r5")];
        tables = Dict{String, Any}(
            "determinism" => Dict("runs" => ["r2", "r6"]), "machines" => Dict("runs" => ["r7", "r6"]),
            "sizing" => Dict("runs" => ["r3", "r8", "r9", "r10"]),
        ),
    )
    directory = clr_report(config, root)
    rows = clr_rows(directory, "criteria.csv")
    @test [r["criterion"] for r in rows] == CLR_CRITERIA
    status = Dict(r["criterion"] => r["status"] for r in rows)
    @test status["CP1 (outputs)"] == "pass"
    @test status["CP2"] == "pass"
    @test status["CP8"] == "reported"
    for name in setdiff(CLR_CRITERIA, ["CP1 (outputs)", "CP2", "CP8"])
        @test (name, status[name]) == (name, "not evaluated")
    end
    # The reason is given, and no value.
    for r in rows
        r["status"] == "not evaluated" || continue
        @test r["value"] == ""
        @test !isempty(r["detail"])
    end
end

@testset "CL21: smoke run of experiments/closed_loop_report.jl on the smoke run of closed_loop.jl [closed-loop plan Sec. 5; smoke conventions]" begin
    source = if @isdefined(cl_smoke_runs)
        cl_smoke_runs().first
    else
        session = TOML.parsefile(CLR_LOOP_SMOKE)
        session["execution"]["julia_threads"] = Threads.nthreads()
        path = joinpath(mktempdir(), basename(CLR_LOOP_SMOKE))
        open(io -> TOML.print(io, session), path, "w")
        withenv("RESULTS_ROOT" => mktempdir()) do
            Base.invokelatest(sandbox_global(shared_sandbox(CLR_LOOP_SCRIPT), :main), path)
        end
    end
    parsed = TOML.parsefile(CLR_SMOKE)
    parsed["execution"]["julia_threads"] = Threads.nthreads()
    config = joinpath(mktempdir(), basename(CLR_SMOKE))
    open(io -> TOML.print(io, parsed), config, "w")
    root = mktempdir()
    cp(source, joinpath(root, only(run["directory"] for run in parsed["runs"])))
    repository_before = smoke_repository_files(CLR_ROOT)
    directory = clr_report(config, root)
    @test smoke_repository_files(CLR_ROOT) == repository_before
    @test read(joinpath(directory, "config.toml")) == read(config)
    @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
    for file in ("runs.csv", "cp7.csv", "cp8.csv", "delta_band.csv", "cp9.csv", "criteria.csv")
        @test isfile(joinpath(directory, file))
    end
    rows = clr_rows(directory, "criteria.csv")
    @test [r["criterion"] for r in rows] == CLR_CRITERIA
    status = Dict(r["criterion"] => r["status"] for r in rows)
    # One complete Mac run of re-planning with NoCorrection, no inputs and no pairs.
    for name in ("CP1 (outputs)", "CP2", "CP3")
        @test (name, status[name]) == (name, "pass")
    end
    @test status["CP8"] == "reported"
    for name in setdiff(CLR_CRITERIA, ["CP1 (outputs)", "CP2", "CP3", "CP8"])
        @test (name, status[name]) == (name, "not evaluated")
    end
    run = only(clr_rows(directory, "runs.csv"))
    @test (run["complete"], run["rung"], run["estimator"]) == ("true", "replanning", "no_correction")
    @test only(clr_rows(directory, "cp8.csv"))["cycles_used"] == "1"
end

if !@isdefined(CLR_PRE_W21C_COLUMNS)
    # The columns of the three tables W21c extends, as experiments/closed_loop.jl wrote them
    # before W21c (commit bf241cd): W35 and W37 append their columns at the end.
    const CLR_PRE_W21C_COLUMNS = Dict(
        "decisions.csv" => [
            "cycle", "warmup", "point", "tau_s", "status", "reason", "plan_t_ads_s", "plan_P_I_Pa", "Pu", "Re", "beta",
            "Re_omega", "infeasible", "candidates", "failed", "nomad_status", "causal",
        ],
        "decision_timing.csv" => ["cycle", "point", "estimate_s", "search_s", "threads"],
        "timing.csv" => ["cycle", "wall_s", "maxrss_bytes"],
    )
    # CL21's phase A runs (clr_fabricated), each with the factor of its W21c timings: r2's
    # differ from r6's, so that CP4 must leave the new timing files out to pass.
    const CLR_W21C_RUNS = [("closed_loop_r2", 2.0), ("closed_loop_r5", 1.0), ("closed_loop_r6", 1.0), ("mac/closed_loop_r7", 1.0)]
end

"""
    clr_w21c_root(with_w21c::Bool) -> String

A copy of CL21's fabricated results root (`clr_fabricated`) in a new temporary directory,
its phase A runs rewritten: with `with_w21c` false, decisions.csv, decision_timing.csv and
timing.csv in their pre-W21c columns and no cycle_end_timing.csv or block_timing.csv; with
it true, the W35 and W37 columns of closed_loop.jl filled with hand values that are not
zero (decisions: d_s 4 s = the smoke t_solve, early_effect false; decisions' input_s
0.0625 s, span_s 19 s at a cycle's first point and 4 s after; loads 1.5 and 2.5), and
cycle_end_timing.csv (one row per cycle of a controlled run) and block_timing.csv (one row
per block of candidates.csv), every time scaled by the run's factor in `CLR_W21C_RUNS`.
"""
function clr_w21c_root(with_w21c::Bool)
    root = joinpath(mktempdir(), "root")
    cp(clr_fabricated().root, root)
    loop = shared_sandbox(CLR_LOOP_SCRIPT)
    constant = (symbol::Symbol) -> sandbox_global(loop, symbol)
    for (name, scale) in CLR_W21C_RUNS
        directory = joinpath(root, name)
        tables = Dict(file => clr_rows(directory, file) for file in keys(CLR_PRE_W21C_COLUMNS))
        if !with_w21c
            for (file, columns) in CLR_PRE_W21C_COLUMNS
                clr_write_csv(joinpath(directory, file), columns, tables[file])
            end
            rm(joinpath(directory, "cycle_end_timing.csv"); force = true)
            rm(joinpath(directory, "block_timing.csv"); force = true)
            continue
        end
        for row in tables["decisions.csv"]
            row["d_s"], row["early_effect"] = "4.0", "false"
        end
        for row in tables["decision_timing.csv"]
            row["input_s"] = string(0.0625 * scale)
            row["span_s"] = row["point"] == "1" ? "19.0" : "4.0"
        end
        for row in tables["timing.csv"]
            row["load_1min_start"], row["load_1min_end"] = string(1.5 * scale), string(2.5 * scale)
        end
        clr_write_csv(joinpath(directory, "decisions.csv"), constant(:DECISION_COLUMNS), tables["decisions.csv"])
        clr_write_csv(joinpath(directory, "decision_timing.csv"), constant(:DECISION_TIMING_COLUMNS), tables["decision_timing.csv"])
        clr_write_csv(joinpath(directory, "timing.csv"), constant(:CYCLE_TIMING_COLUMNS), tables["timing.csv"])
        controlled = !isempty(tables["decisions.csv"])
        cycle_end = [
            Dict{String, Any}(
                "cycle" => row["cycle"], "input_s" => 0.03125 * scale, "estimate_s" => 0.25 * scale, "span_s" => 70.0,
                "threads" => 1,
            ) for row in clr_rows(directory, "cycles.csv") if controlled
        ]
        clr_write_csv(joinpath(directory, "cycle_end_timing.csv"), constant(:CYCLE_END_TIMING_COLUMNS), cycle_end)
        counts = Dict{Tuple{String, String, String}, Int}()
        for row in clr_rows(directory, "candidates.csv")
            block = (row["cycle"], row["point"], row["block"])
            counts[block] = get(counts, block, 0) + 1
        end
        blocks = [
            Dict{String, Any}(
                "cycle" => k, "point" => j, "block" => b, "candidates" => m, "wall_s" => 0.5 * scale, "slowest_s" => 0.25 * scale,
            ) for ((k, j, b), m) in sort!(collect(counts))
        ]
        clr_write_csv(joinpath(directory, "block_timing.csv"), constant(:BLOCK_TIMING_COLUMNS), blocks)
    end
    return root
end

@testset "CL47 (e): the closed-loop report gives the same criteria.csv on CL21's runs with W21c's columns and files added, and CL21's hand values [closed-loop plan Sec. 4, CL47; Sec. 3, Changes to existing files]" begin
    (; manifest) = clr_fabricated()
    phase_a = [("r2", "cluster", "closed_loop_r2"), ("r5", "cluster", "closed_loop_r5"), ("r6", "cluster", "closed_loop_r6"), ("r7", "mac", "mac/closed_loop_r7")]
    config = clr_config(
        joinpath(mktempdir(), "closed_loop_report_w21c.toml"), phase_a;
        inputs = Dict{String, Any}(
            "array_manifest" => manifest, "array_check" => "array_check_pass", "sacct_export" => "sacct_pass.txt",
            "backup_log" => "backup_pass.log", "timed_budget_run" => "decision_timing_w21b",
        ),
        tables = Dict{String, Any}(
            "determinism" => Dict("runs" => ["r2", "r6"]), "machines" => Dict("runs" => ["r7", "r6"]),
            "sizing" => Dict("runs" => ["r5", "r6"]),
        ),
    )
    roots = Dict(with_w21c => clr_w21c_root(with_w21c) for with_w21c in (false, true))
    # Precondition: the two roots differ as intended.
    @test isfile(joinpath(roots[true], "closed_loop_r6", "block_timing.csv"))
    @test !isfile(joinpath(roots[false], "closed_loop_r6", "block_timing.csv"))
    @test !occursin("input_s", readline(joinpath(roots[false], "closed_loop_r6", "decision_timing.csv")))
    @test occursin("input_s", readline(joinpath(roots[true], "closed_loop_r6", "decision_timing.csv")))
    directories = Dict(with_w21c => clr_report(config, roots[with_w21c]) for with_w21c in (false, true))
    # The roots differ only in their paths, which a detail may name.
    criteria = map((false, true)) do with_w21c
        root = roots[with_w21c]
        text = read(joinpath(directories[with_w21c], "criteria.csv"), String)
        foldl((t, r) -> replace(t, r => "<root>"), unique([realpath(root), root]); init = text)
    end
    @test criteria[1] == criteria[2]
    # CL21's hand values (CL21's first test set), on the runs with W21c's columns.
    status = clr_criteria(directories[true])
    s = (x::Any) -> string(x)
    for name in ("CP1 (outputs)", "CP1 (exit codes)", "CP1 (array_check)", "CP1 (backup)", "CP1", "CP3", "CP4")
        @test (name, status[name]) == (name, ("pass", "0"))
    end
    @test status["CP2"] == ("pass", s((2.0^-20 + 2.0^-50) / 2.0^-20))
    @test status["CP5"] == ("pass", "0.75")
    @test status["CP6"] == ("pass", "9000.0")
    @test status["CP7"] == ("reported", "3")
    @test status["CP8 (real time)"] == ("pass", "8")
    sd = (a::Real, b::Real) -> (m = (a + b) / 2; sqrt(((a - m)^2 + (b - m)^2) / (2 - 1)))
    @test status["CP9 (SD Pu)"] == ("reported", s(sd(0.84375, 0.90625)))
    @test status["CP9 (SD Re)"] == ("reported", s(sd(0.5, 0.6875)))
    @test status["CP9 (SD Re_omega)"] == ("reported", s(sd(0.5, 0.75)))
end
