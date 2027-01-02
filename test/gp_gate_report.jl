# Test list 21 of docs/plans/pse-gaussian-processes.md (Sec. 11.21): the ESCAPE gate report,
# experiments/gp_gate_report.jl, which applies the rule of question 16 (a)-(d) to M2, M3
# and M4. Inputs are fabricated under mktempdir() by test/gp_gate_report_helpers.jl: member
# runs of the single decisions and their batch, report runs made by the report's own
# `main`, and evaluation and timing runs. Expected values come from question 16, the
# fabricated inputs and hand computations on them, and the package's verified
# `run_resamples` and `empirical_quantile` (Sec. 8), never from the gate's output. Nothing
# reads results/ and nothing in the repository changes.
#
# Interfaces these tests fix, where the plan names none:
# - `gate_settings(config) -> (; seed, state_source, rule, candidates)`, `rule` with fields
#   `alpha`, `max_violation_rate`, `reported_alphas`, `coverage_level`, `coverage_range`,
#   `max_decision_s`, `workers`, `blas_threads`;
# - `qualifies_rate(rate, rule)`, `qualifies_calibration(coverage, rule)`,
#   `qualifies_time(seconds, rule)` -> Bool;
# - `main(config; root, repository) -> String`, the run directory.
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using Test
using TOML

@isdefined(gg_scenario) || include("gp_gate_report_helpers.jl")

const GG_STATUS_BEFORE = gg_git_status()

@testset "EG1: config checks, before any run directory [test list 21 EG1; experiment rules]" begin
    smoke = TOML.parsefile(GG_SMOKE)
    settings = gg_call(:gate_settings, smoke)
    @test settings.state_source == "full_state"
    @test Set(keys(settings.candidates)) == Set(GG_CANDIDATES)
    @test settings.candidates["M3"].evaluation == "gp_evaluate_fixture_M3"
    refused = function (change::Function, message::AbstractString)
        config = deepcopy(smoke)
        change(config)
        caught = try
            gg_call(:gate_settings, config)
            nothing
        catch e
            e
        end
        ok = caught isa ArgumentError && caught.msg == message
        ok || @info "refusal differs" expected = message got = caught
        return ok
    end
    @test refused(c -> c["extra"] = 1, "config: unknown entries [\"extra\"]")
    @test refused(c -> delete!(c, "rule"), "config: missing entries [\"rule\"]")
    @test refused(c -> c["rule"]["alpha_extra"] = 0.1, "config [rule]: unknown entries [\"alpha_extra\"]")
    @test refused(c -> delete!(c["rule"], "max_decision_s"), "config [rule]: missing entries [\"max_decision_s\"]")
    @test refused(c -> delete!(c["candidates"]["M2"], "timing"), "config [candidates.M2]: missing entries [\"timing\"]")
    @test refused(
        c -> c["candidates"]["M2"]["evaluation"] = "gp_evaluate_x",
        "config [candidates.M2] evaluation: \"gp_evaluate_x\" must be results/<run ID>",
    )
    @test refused(
        c -> c["candidates"]["M2"]["evaluation"] = "results/a/b",
        "config [candidates.M2] evaluation: \"results/a/b\" must be results/<run ID>",
    )
end

@testset "EG2: every committed gate config holds the thresholds of question 16 [test list 21 EG2; question 16 (a)-(c)]" begin
    directory = joinpath(GG_ROOT, "experiments", "configs", "gp")
    configs = filter(f -> startswith(f, "gate_report_") && endswith(f, ".toml"), readdir(directory))
    @test "gate_report_smoke.toml" in configs
    for name in configs
        rule = TOML.parsefile(joinpath(directory, name))["rule"]
        # Question 16 (a): alpha 0.05 decides, rate at most 0.05; 0.01 and 0.10 reported.
        @test rule["alpha"] == 0.05
        @test rule["max_violation_rate"] == 0.05
        @test rule["reported_alphas"] == [0.01, 0.1]
        # Question 16 (b): Pu's central 0.90 interval, median coverage within [0.85, 0.95].
        @test rule["coverage_level"] == 0.9
        @test rule["coverage_range"] == [0.85, 0.95]
        # Question 16 (c): at most 12 s - 0.5 s = 11.5 s, the January worker count 4, one BLAS thread.
        @test rule["max_decision_s"] == 11.5
        @test rule["workers"] == 4
        @test rule["blas_threads"] == 1
        @test TOML.parsefile(joinpath(directory, name))["state_source"] == "full_state"
    end
end

const GG_RULE = gg_call(:gate_settings, TOML.parsefile(GG_SMOKE)).rule

@testset "EG3: the violation rate at its boundary, 0.05 qualifies [test list 21 EG3; question 16 (a)]" begin
    @test gg_call(:qualifies_rate, 0.05, GG_RULE)
    @test !gg_call(:qualifies_rate, nextfloat(0.05), GG_RULE)
    @test gg_call(:qualifies_rate, 0.0, GG_RULE)
    # 1 violation in 20 states is 0.05 exactly; 2 in 20 is 0.1.
    s = gg_scenario(violations = Dict("M2" => 1, "M3" => 2), Re_omega = Dict("M2" => k -> 0.75, "M3" => k -> 0.8, "M4" => k -> 0.5))
    run = gg_main(s.config, s.root)
    gate = gg_gate(run)
    @test parse(Float64, gate["M2"]["rate"]) == 0.05
    @test gate["M2"]["qualifies_rate"] == "true" && gate["M2"]["qualifies"] == "true"
    @test gate["M3"]["qualifies_rate"] == "false" && gate["M3"]["qualifies"] == "false"
    @test gate["M4"]["qualifies_rate"] == "true"
    verdict = gg_verdict(run)
    @test verdict["chosen"] == "M2"
    @test verdict["branch"] == "several_qualify_highest_Re_omega"
    @test verdict["qualifying"] == ["M2", "M4"]
end

@testset "EG4: calibration at its boundary, [0.85, 0.95] closed [test list 21 EG4; question 16 (b)]" begin
    @test gg_call(:qualifies_calibration, 0.85, GG_RULE) && gg_call(:qualifies_calibration, 0.95, GG_RULE)
    @test !gg_call(:qualifies_calibration, prevfloat(0.85), GG_RULE) && !gg_call(:qualifies_calibration, nextfloat(0.95), GG_RULE)
    Re = Dict("M2" => k -> 0.5, "M3" => k -> 0.625, "M4" => k -> 0.75)
    for (outside, label) in ((prevfloat(0.85), "below"), (nextfloat(0.95), "above"))
        s = gg_scenario(coverage = Dict("M2" => 0.85, "M3" => 0.95, "M4" => outside), Re_omega = Re)
        run = gg_main(s.config, s.root)
        gate = gg_gate(run)
        @test parse(Float64, gate["M2"]["coverage_median"]) == 0.85 && gate["M2"]["qualifies_calibration"] == "true"
        @test parse(Float64, gate["M3"]["coverage_median"]) == 0.95 && gate["M3"]["qualifies_calibration"] == "true"
        @test parse(Float64, gate["M4"]["coverage_median"]) == outside
        @test gate["M4"]["qualifies_calibration"] == "false" && gate["M4"]["qualifies"] == "false"
        # M4 has the highest Re_omega but fails (b): M3, the higher of the two that qualify.
        @test gg_verdict(run)["chosen"] == "M3"
    end
end

@testset "EG5: decision time at its boundary, 11.5 s qualifies, the largest over every margin [test list 21 EG5; question 16 (c)]" begin
    @test gg_call(:qualifies_time, 11.5, GG_RULE)
    @test !gg_call(:qualifies_time, nextfloat(11.5), GG_RULE)
    above = nextfloat(11.5)
    # M2: 11.5 s in one search at alpha 0.05; M3: just above in a psi = 0 search only; M4: just above at alpha 0.05.
    seconds = (m::AbstractString, a::AbstractString, k::Integer) ->
    (m == "M2" && a == "0.05" && k == 2) ? 11.5 : (m == "M3" && a == "" && k == 1) ? above : (m == "M4" && a == "0.05" && k == 1) ? above : 3.0
    s = gg_scenario(seconds = seconds, Re_omega = Dict("M2" => k -> 0.5, "M3" => k -> 0.75, "M4" => k -> 0.875))
    run = gg_main(s.config, s.root)
    gate = gg_gate(run)
    @test parse(Float64, gate["M2"]["max_decision_s"]) == 11.5 && gate["M2"]["qualifies_time"] == "true"
    @test parse(Float64, gate["M3"]["max_decision_s"]) == above && gate["M3"]["qualifies_time"] == "false"
    @test parse(Float64, gate["M3"]["max_decision_s_alpha"]) == 3.0
    @test parse(Float64, gate["M4"]["max_decision_s"]) == above && gate["M4"]["qualifies_time"] == "false"
    verdict = gg_verdict(run)
    @test verdict["chosen"] == "M2" && verdict["branch"] == "one_qualifies"
end

@testset "EG6: several qualify, the highest mean realised Re_omega at psi_0.05 is chosen [test list 21 EG6; question 16 (a), (d)]" begin
    for (Re, expected) in (
            (Dict("M2" => k -> 0.75, "M3" => k -> 0.5, "M4" => k -> 0.875), "M2"),
            (Dict("M2" => k -> 0.5, "M3" => k -> 0.75, "M4" => k -> 0.875), "M3"),
        )
        # M4 fails on rate (2 of 20), so only M2 and M3 qualify, although M4's Re_omega is highest.
        s = gg_scenario(violations = Dict("M4" => 2), Re_omega = Re)
        verdict = gg_verdict(gg_main(s.config, s.root))
        @test verdict["chosen"] == expected
        @test verdict["branch"] == "several_qualify_highest_Re_omega"
        @test verdict["qualifying"] == ["M2", "M3"]
    end
    s = gg_scenario(Re_omega = Dict("M2" => k -> 0.5, "M3" => k -> 0.625, "M4" => k -> 0.75))
    verdict = gg_verdict(gg_main(s.config, s.root))
    @test verdict["chosen"] == "M4" && verdict["qualifying"] == ["M2", "M3", "M4"]
    # "However small the difference": 2^-40 more in one of 20 states decides.
    s = gg_scenario(Re_omega = Dict("M2" => k -> 0.75, "M3" => k -> k == 1 ? 0.75 + 2.0^-40 : 0.75, "M4" => k -> 0.5))
    verdict = gg_verdict(gg_main(s.config, s.root))
    @test verdict["chosen"] == "M3" && verdict["branch"] == "several_qualify_highest_Re_omega"
    # A candidate that fails ties the top qualifier's mean: the rule compares the qualifying only.
    s = gg_scenario(violations = Dict("M4" => 2), Re_omega = Dict("M2" => k -> 0.75, "M3" => k -> 0.5, "M4" => k -> 0.75))
    verdict = gg_verdict(gg_main(s.config, s.root))
    @test verdict["chosen"] == "M2" && verdict["branch"] == "several_qualify_highest_Re_omega"
    # A tie below the highest decides nothing.
    s = gg_scenario(Re_omega = Dict("M2" => k -> 0.5, "M3" => k -> 0.5, "M4" => k -> 0.75))
    @test gg_verdict(gg_main(s.config, s.root))["chosen"] == "M4"
end

@testset "EG7: one qualifies, it is chosen whatever its Re_omega [test list 21 EG7; question 16 (a)]" begin
    s = gg_scenario(violations = Dict("M2" => 2, "M3" => 2), Re_omega = Dict("M2" => k -> 0.75, "M3" => k -> 0.875, "M4" => k -> 0.25))
    run = gg_main(s.config, s.root)
    verdict = gg_verdict(run)
    @test verdict["chosen"] == "M4"
    @test verdict["branch"] == "one_qualifies"
    @test verdict["qualifying"] == ["M4"]
    @test isempty(gg_table(joinpath(run, "differences.csv")))
    @test gg_header(joinpath(run, "differences.csv")) == GG_DIFFERENCE_COLUMNS
end

@testset "EG8: none qualifies, the lowest realised violation rate among the candidates within the time budget is chosen; a lower rate of a candidate over the budget does not count, and none within it is refused [test list 21 EG8; question 16 (a), decided by the user 2027-01-02]" begin
    # Rates 3/20 = 0.15 (M2), 2/20 = 0.1 (M3), 4/20 = 0.2 (M4); M4 has the highest Re_omega.
    s = gg_scenario(violations = Dict("M2" => 3, "M3" => 2, "M4" => 4), Re_omega = Dict("M2" => k -> 0.75, "M3" => k -> 0.5, "M4" => k -> 0.875))
    run = gg_main(s.config, s.root)
    verdict = gg_verdict(run)
    @test verdict["chosen"] == "M3"
    @test verdict["branch"] == "none_qualify_lowest_rate"
    @test isempty(verdict["qualifying"])
    @test isempty(gg_table(joinpath(run, "differences.csv")))
    # M2 rate 0 fails on time only, M3 rate 0.05 fails on calibration, M4 rate 0.1 fails on rate:
    # M2 cannot run in real time, so M3, the lowest rate among M3 and M4 (decided 2027-01-02).
    s = gg_scenario(
        violations = Dict("M3" => 1, "M4" => 2), coverage = Dict("M3" => 0.5),
        seconds = (m::AbstractString, a::AbstractString, k::Integer) -> m == "M2" ? 12.0 : 3.0,
        Re_omega = Dict("M2" => k -> 0.5, "M3" => k -> 0.75, "M4" => k -> 0.875),
    )
    verdict = gg_verdict(gg_main(s.config, s.root))
    @test verdict["chosen"] == "M3" && verdict["branch"] == "none_qualify_lowest_rate"
    # At the budget (11.5 s) a candidate counts; just over it, it does not.
    s = gg_scenario(
        violations = Dict("M3" => 1, "M4" => 2), coverage = Dict("M3" => 0.5),
        seconds = (m::AbstractString, a::AbstractString, k::Integer) -> m == "M2" ? 11.5 : 3.0,
        Re_omega = Dict("M2" => k -> 0.5, "M3" => k -> 0.75, "M4" => k -> 0.875),
    )
    @test gg_verdict(gg_main(s.config, s.root))["chosen"] == "M2"
    # Every candidate over the budget: refused, naming them.
    s = gg_scenario(
        violations = Dict("M2" => 3, "M3" => 2, "M4" => 4),
        seconds = (m::AbstractString, a::AbstractString, k::Integer) -> 12.0,
    )
    @test gg_refused(
        s.config, s.root,
        "no candidate qualifies and none of M2, M3 and M4 is within the decision-time budget; question 16 (a) as decided on 2027-01-02 chooses only among candidates within it",
    )
end

@testset "EG9: a tie the rule does not decide is refused, naming the candidates [test list 21 EG9; question 16 (a) is silent]" begin
    s = gg_scenario(violations = Dict("M4" => 2), Re_omega = Dict("M2" => k -> 0.75, "M3" => k -> 0.75, "M4" => k -> 0.875))
    @test gg_refused(
        s.config, s.root,
        "the qualifying candidates M2 and M3 have the same highest mean realised Re_omega at psi_0.05 (0.75); question 16 (a) does not say which to choose",
    )
    s = gg_scenario(violations = Dict("M2" => 2, "M3" => 2, "M4" => 3), Re_omega = Dict("M2" => k -> 0.75, "M3" => k -> 0.5, "M4" => k -> 0.875))
    @test gg_refused(
        s.config, s.root,
        "no candidate qualifies and M2 and M3 have the same lowest realised violation rate at alpha = 0.05 (0.1); question 16 (a) does not say which to choose",
    )
end

@testset "EG10: the evidence equals the report's rows and hand computations on the run-level draws [test list 21 EG10; question 16 (a); Sec. 8; SD11]" begin
    B, seed = 40, 20261227
    Re = Dict("M2" => k -> 0.5 + k / 64, "M3" => k -> 0.25 + k / 128, "M4" => k -> 0.75 - k / 256)
    s = gg_scenario(
        violations = Dict("M2" => 1, "M4" => 3), Re_omega = Re, coverage = Dict("M2" => 0.88, "M3" => 0.91, "M4" => 0.93), B = B, seed = seed,
        seconds = (m::AbstractString, a::AbstractString, k::Integer) -> m == "M3" ? 4.25 + k : 2.5,
        reported = (m::AbstractString, a::AbstractString, k::Integer) -> m == "M2" && a == "0.1" && k <= 3,
        # Five runs, so that the 2.5 % and 97.5 % quantiles of 40 draws depend on the draws;
        # state 7 (run r2) is plant-failed and left out of every rate and mean.
        states = gg_states(20, k -> "r$(mod(k, 5))"), failed = (k::Integer) -> k == 7,
    )
    run = gg_main(s.config, s.root)
    gate = gg_gate(run)
    rates = Dict((r["model"], r["alpha"]) => r for r in gg_table(joinpath(s.root, s.report, "rates_full_state.csv")))
    recovery = Dict((r["quantity"], r["model"], r["alpha"]) => r for r in gg_table(joinpath(s.root, s.report, "recovery_full_state.csv")))
    states = gg_states(20, k -> "r$(mod(k, 5))")
    draws = run_resamples(5, B, StableRNG(seed))
    for m in GG_CANDIDATES
        row = gate[m]
        @test parse(Float64, row["rate"]) == parse(Float64, rates[(m, "0.05")]["rate"])
        @test parse(Float64, row["rate_lower"]) == parse(Float64, rates[(m, "0.05")]["lower"])
        @test parse(Float64, row["rate_upper"]) == parse(Float64, rates[(m, "0.05")]["upper"])
        @test row["states"] == "19" && row["states"] == rates[(m, "0.05")]["states"]
        @test row["violations"] == rates[(m, "0.05")]["violations"]
        @test parse(Float64, row["Re_omega_mean"]) == parse(Float64, recovery[("Re_omega", m, "0.05")]["mean"])
        # Runs sorted (r0 to r4, state k in run k mod 5); each draw's mean over the states of its runs.
        per_run = [[Re[m](k) for k in 1:20 if states[k][1] == run && k != 7] for run in ("r0", "r1", "r2", "r3", "r4")]
        means = [(v = reduce(vcat, per_run[draws[:, b]]); sum(v) / length(v)) for b in 1:B]
        @test parse(Float64, row["Re_omega_lower"]) == empirical_quantile(means, 0.025)
        @test parse(Float64, row["Re_omega_upper"]) == empirical_quantile(means, 0.975)
        @test row["decisions_report"] == s.report && row["evaluation_run"] == s.evaluations[m] && row["timing_run"] == s.timing
        @test (row["fit_Pu"], row["fit_Re"], row["fit_beta"]) == ("gp_fit_$(m)_Pu", "gp_fit_$(m)_Re", "gp_fit_$(m)_beta")
        @test row["B"] == string(B) && row["seed"] == string(seed)
    end
    @test parse(Float64, gate["M2"]["rate"]) == 1 / 19 && parse(Float64, gate["M4"]["rate"]) == 3 / 19
    @test parse(Float64, gate["M2"]["Re_omega_mean"]) == sum(0.5 + k / 64 for k in 1:20 if k != 7) / 19
    @test parse(Float64, gate["M2"]["coverage_median"]) == 0.88 && parse(Float64, gate["M4"]["coverage_median"]) == 0.93
    @test parse(Float64, gate["M3"]["max_decision_s"]) == 6.25 && parse(Float64, gate["M2"]["max_decision_s"]) == 2.5
    verdict = gg_verdict(run)
    for m in GG_CANDIDATES, a in ("0.01", "0.1")
        reported = verdict["reported"][m][a]
        @test reported["rate"] == parse(Float64, rates[(m, a)]["rate"])
        @test reported["lower"] == parse(Float64, rates[(m, a)]["lower"])
        @test reported["upper"] == parse(Float64, rates[(m, a)]["upper"])
    end
    @test verdict["reported"]["M2"]["0.1"]["rate"] == 3 / 19
    # With state 7 out, M2's rate is 1/19 > 0.05 and M4's 3/19: only M3 qualifies.
    @test verdict["chosen"] == "M3" && verdict["qualifying"] == ["M3"] && verdict["branch"] == "one_qualifies"
    @test verdict["rule"]["max_decision_s"] == 11.5 && verdict["rule"]["coverage_range"] == [0.85, 0.95]
    @test verdict["inputs"]["M3"]["evaluation"] == s.evaluations["M3"]
    @test all(m -> verdict["inputs"][m]["timing_cpu_model"] == "Apple M2 Pro", GG_CANDIDATES)
end

@testset "EG11: the paired difference against a hand-computed example [test list 21 EG11; question 16 (a); Sec. 8]" begin
    B, seed = 3, 20261227
    states = [("rA", 1, 1), ("rA", 2, 1), ("rB", 3, 1)]
    values = Dict("M2" => [0.75, 0.5, 0.625], "M3" => [0.25, 0.5, 0.5], "M4" => [0.125, 0.125, 0.125])
    Re = Dict(m => (k::Integer) -> values[m][k] for m in GG_CANDIDATES)
    for (violations, pairs) in ((Dict("M4" => 1), [("M2", "M3")]), (Dict{String, Int}(), [("M2", "M3"), ("M2", "M4"), ("M3", "M4")]))
        s = gg_scenario(; violations, Re_omega = Re, B, seed, states, slices = [[1, 3]])
        run = gg_main(s.config, s.root)
        rows = gg_table(joinpath(run, "differences.csv"))
        @test [(r["model_a"], r["model_b"]) for r in rows] == pairs
        draws = run_resamples(2, B, StableRNG(seed))
        for r in rows
            a, b = values[r["model_a"]], values[r["model_b"]]
            d = a .- b
            per_run = [d[1:2], d[3:3]]
            @test parse(Float64, r["mean_difference"]) == sum(d) / 3
            means = [(v = reduce(vcat, per_run[draws[:, j]]); sum(v) / length(v)) for j in 1:B]
            @test parse(Float64, r["lower"]) == empirical_quantile(means, 0.025)
            @test parse(Float64, r["upper"]) == empirical_quantile(means, 0.975)
            @test r["states"] == "3" && r["alpha"] == "0.05" && r["B"] == "3"
        end
        # M2 - M3 by hand: differences 0.5, 0 (rA) and 0.125 (rB), mean 0.625/3.
        @test parse(Float64, rows[1]["mean_difference"]) == 0.625 / 3
    end
end

@testset "EG12: refusals, each with its message, before any run directory [test list 21 EG12; question 16 (a)-(d)]" begin
    s = gg_scenario(Re_omega = Dict("M2" => k -> 0.5, "M3" => k -> 0.625, "M4" => k -> 0.75))
    base = Dict(m => s.candidates[m] for m in GG_CANDIDATES)
    # Candidates in the config (question 16 (d)).
    @test gg_refused(
        gg_config(s.root, base; change = c -> delete!(c["candidates"], "M4")), s.root,
        "config [candidates]: missing M4; the candidates are M2, M3 and M4 (question 16 (d))",
    )
    @test gg_refused(
        gg_config(s.root, merge(base, Dict("M1" => base["M2"]))), s.root,
        "config [candidates]: M1 is not a candidate; the candidates are M2, M3 and M4 (question 16 (d))",
    )
    # State source (question 16 (a)).
    @test gg_refused(
        gg_config(s.root, base; change = c -> c["state_source"] = "no_correction"), s.root,
        "config: state_source = \"no_correction\"; the gate judges the full-state results only (question 16 (a))",
    )
    let root = mktempdir()
        batch = gg_batch(root; state_source = "no_correction")
        report = gg_report(root, [batch])
        timing = gg_timing(root)
        config = gg_config(root, Dict(m => (; decisions_report = report, evaluation = gg_evaluation(root, m), timing) for m in GG_CANDIDATES))
        @test gg_refused(
            config, root,
            "candidate M2: the single-decision report $report has no full_state member runs (state sources: no_correction); the gate judges the full-state results only (question 16 (a))",
        )
    end
    let root = mktempdir()
        report = gg_report(root, [gg_batch(root; Re_omega = (m, a, k) -> m == "M2" ? 0.5 : 0.75)])
        timing = gg_timing(root)
        ev = Dict(m => gg_evaluation(root, m; state_source = m == "M2" ? "no_correction" : "full_state") for m in GG_CANDIDATES)
        @test gg_refused(
            gg_config(root, Dict(m => (; decisions_report = report, evaluation = ev[m], timing) for m in GG_CANDIDATES)), root,
            "candidate M2: the evaluation run gp_evaluate_gg_M2 has state_source = \"no_correction\"; the gate judges the full-state results only (question 16 (a))",
        )
        t2 = gg_timing(root; state_source = "no_correction", id = "timing_nc")
        ev = Dict(m => gg_evaluation(root, m) for m in GG_CANDIDATES)
        @test gg_refused(
            gg_config(root, Dict(m => (; decisions_report = report, evaluation = ev[m], timing = t2) for m in GG_CANDIDATES)), root,
            "candidate M2: the timing run timing_nc has state_source = \"no_correction\"; the gate judges the full-state results only (question 16 (a))",
        )
    end
    # A candidate missing from the report and from the timing run.
    let root = mktempdir()
        report = gg_report(root, [gg_batch(root; models = ["M2", "M3"], Re_omega = (m, a, k) -> m == "M2" ? 0.5 : 0.75)])
        timing = gg_timing(root)
        config = gg_config(root, Dict(m => (; decisions_report = report, evaluation = gg_evaluation(root, m), timing) for m in GG_CANDIDATES))
        @test gg_refused(config, root, "candidate M4: the single-decision report $report has no rows of model M4 (its models: M2, M3)")
    end
    let root = mktempdir()
        report = gg_report(root, [gg_batch(root; Re_omega = (m, a, k) -> m == "M2" ? 0.5 : m == "M3" ? 0.625 : 0.75)])
        timing = gg_timing(root; models = ["M2", "M3"])
        config = gg_config(root, Dict(m => (; decisions_report = report, evaluation = gg_evaluation(root, m), timing) for m in GG_CANDIDATES))
        @test gg_refused(config, root, "candidate M4: the timing run $timing has no decision_timing.csv rows of model M4")
    end
    # An evaluation run of another fit, output or model than the single decisions used.
    gg_evaluation(s.root, "M3"; fit_run = "gp_fit_M3_Pu_nested")
    @test gg_refused(
        s.config, s.root,
        "candidate M3: the evaluation run gp_evaluate_gg_M3 is of the fit gp_fit_M3_Pu_nested, but the single decisions of M3 used the Pu fit gp_fit_M3_Pu",
    )
    gg_evaluation(s.root, "M3"; output = "Re")
    @test gg_refused(s.config, s.root, "candidate M3: the evaluation run gp_evaluate_gg_M3 is of output Re, not Pu")
    gg_evaluation(s.root, "M3"; kind = "M2")
    @test gg_refused(s.config, s.root, "candidate M3: the evaluation run gp_evaluate_gg_M3 is of model M2, not M3")
    gg_evaluation(s.root, "M3")
    # Timing runs: worker count, BLAS threads, fits, closed-loop config.
    for (timing, message) in (
            (gg_timing(s.root; julia_threads = 1, id = "timing_w1"), "candidate M2: the timing run timing_w1 has julia_threads = 1 in hardware.toml, not the configured workers = 4 (question 16 (c); one Julia thread per worker)"),
            (gg_timing(s.root; blas_threads = 2, id = "timing_b2"), "candidate M2: the timing run timing_b2 has blas_threads = 2 in hardware.toml, not the configured blas_threads = 1 (question 16 (c))"),
            (gg_timing(s.root; fits = gg_fits(GG_CANDIDATES; tag = "_other"), id = "timing_fits"), "candidate M2: the timing run timing_fits timed the Pu fit gp_fit_M2_Pu_other, but the single decisions of M2 used gp_fit_M2_Pu"),
            (
                gg_timing(s.root; closed_loop_sha256 = repeat("d", 64), id = "timing_cl"),
                "candidate M2: the timing run timing_cl used a closed-loop config with SHA-256 $(repeat("d", 64)), the single decisions one with SHA-256 $(repeat("b", 64))",
            ),
        )
        config = gg_config(s.root, Dict(m => (; decisions_report = s.report, evaluation = s.evaluations[m], timing) for m in GG_CANDIDATES))
        @test gg_refused(config, s.root, message)
    end
    # A report whose rates file differs from what its member runs give.
    let root = mktempdir()
        report = gg_report(root, [gg_batch(root; Re_omega = (m, a, k) -> m == "M2" ? 0.5 : m == "M3" ? 0.625 : 0.75)])
        path = joinpath(root, report, "rates_full_state.csv")
        write(path, replace(read(path, String), "\nM2,0.05," => "\nM2,0.05,x"; count = 1))
        config = gg_config(root, Dict(m => (; decisions_report = report, evaluation = gg_evaluation(root, m), timing = gg_timing(root)) for m in GG_CANDIDATES))
        @test gg_refused(config, root, "the single-decision report $report: its rates_full_state.csv differs from what its member runs give")
    end
    # More refusals, each on a fresh fixture.
    fresh = () -> gg_scenario(Re_omega = Dict("M2" => k -> 0.5, "M3" => k -> 0.625, "M4" => k -> 0.75))
    let f = fresh()
        path = joinpath(f.root, f.report, "recovery_full_state.csv")
        write(path, replace(read(path, String), "\nRe_omega,M2,0.05," => "\nRe_omega,M2,0.05,x"; count = 1))
        @test gg_refused(f.config, f.root, "the single-decision report $(f.report): its recovery_full_state.csv differs from what its member runs give")
    end
    let f = fresh()
        gg_edit_toml(r -> r["member_runs"] = reverse(r["member_runs"]), joinpath(f.root, f.report, "inputs.toml"))
        @test gg_refused(f.config, f.root, "the single-decision report $(f.report): its batches name other member runs than its inputs.toml")
    end
    let f = fresh()
        gg_edit_toml(r -> delete!(r, "end_time"), joinpath(f.root, f.evaluations["M2"], "provenance.toml"))
        @test gg_refused(f.config, f.root, "candidate M2: the evaluation run $(f.evaluations["M2"]) did not finish: no end_time in its provenance.toml")
    end
    let f = fresh()
        gg_edit_toml(r -> delete!(r, "end_time"), joinpath(f.root, f.timing, "provenance.toml"))
        @test gg_refused(f.config, f.root, "candidate M2: the timing run $(f.timing) did not finish: no end_time in its provenance.toml")
    end
    let f = fresh()
        gg_edit_toml(r -> r["purpose"] = "kept", joinpath(f.root, f.timing, "config.toml"))
        @test gg_refused(f.config, f.root, "candidate M2: the run $(f.timing) is not a timing run (purpose = \"kept\")")
    end
    let f = fresh()
        path = joinpath(f.root, f.timing, "decision_timing_summary.csv")
        # The max (column 7) of M2 at alpha 0.05 written as 4.0 instead of 3.0.
        lines = split(read(path, String), "\n")
        k = findfirst(l -> startswith(l, "M2,0.05,"), lines)
        fields = split(lines[k], ",")
        fields[7] = "4.0"
        lines[k] = join(fields, ",")
        write(path, join(lines, "\n"))
        @test gg_refused(f.config, f.root, "candidate M2: the timing run $(f.timing): the largest max of M2 in decision_timing_summary.csv differs from decision_timing.csv's")
    end
    let f = fresh()
        # Question 16 (c): cache off; one timed search of M4 at psi = 0 shows a cache hit.
        timing = gg_timing(f.root; id = "timing_cache", cache_hits = (m, a, k) -> (m == "M4" && a == "" && k == 2) ? 1 : 0)
        config = gg_config(f.root, Dict(m => (; decisions_report = f.report, evaluation = f.evaluations[m], timing) for m in GG_CANDIDATES))
        @test gg_refused(config, f.root, "candidate M2: the timing run timing_cache has cache hits in 1 decision_timing.csv rows; question 16 (c) times decisions with the cache off")
    end
    # Reports of different candidates with different B: the differences need the same draws.
    let root = mktempdir()
        batch = gg_batch(root; Re_omega = (m, a, k) -> m == "M2" ? 0.5 : m == "M3" ? 0.625 : 0.75)
        r50 = gg_report(root, [batch]; B = 50)
        r60 = gg_report(root, [batch]; B = 60)
        timing = gg_timing(root)
        reports = Dict("M2" => r50, "M3" => r50, "M4" => r60)
        config = gg_config(root, Dict(m => (; decisions_report = reports[m], evaluation = gg_evaluation(root, m), timing) for m in GG_CANDIDATES))
        @test gg_refused(
            config, root,
            "the single-decision reports $r50 (M2) and $r60 (M4) differ in their B: 50 and 60; the paired differences need the same states and draws",
        )
    end
end

@testset "EG16: two parts of the array paired by state key; M3 from the report the config names; the reference compared [test list 21 EG16; question 16 (a), (d); test list 13, amended 2026-12-31]" begin
    B, seed = 3, 20261227
    t = gg_two_parts(; B, seed)
    run = gg_main(t.config, t.root)
    gate, verdict = gg_gate(run), gg_verdict(run)
    # Part 2's M3 (mean 1.25/3), not part 1's (0.875, above M2's 0.625): M2 is chosen.
    @test parse(Float64, gate["M3"]["Re_omega_mean"]) == 1.25 / 3
    @test gate["M3"]["decisions_report"] == t.part2 && gate["M2"]["decisions_report"] == t.part1
    @test (gate["M3"]["fit_Pu"], gate["M3"]["fit_Re"], gate["M3"]["fit_beta"]) == ("gp_fit_M3_Pu_nested", "gp_fit_M3_Re_nested", "gp_fit_M3_beta_nested")
    @test gate["M4"]["qualifies_rate"] == "false"
    @test verdict["chosen"] == "M2" && verdict["qualifying"] == ["M2", "M3"]
    # M2 (part 1) - M3 (part 2) by state key: 0.5, 0 (rA) and 0.125 (rB).
    row = only(gg_table(joinpath(run, "differences.csv")))
    @test (row["model_a"], row["model_b"]) == ("M2", "M3")
    @test parse(Float64, row["mean_difference"]) == 0.625 / 3
    draws = run_resamples(2, B, StableRNG(seed))
    per_run = [[0.5, 0.0], [0.125]]
    means = [(v = reduce(vcat, per_run[draws[:, j]]); sum(v) / length(v)) for j in 1:B]
    @test parse(Float64, row["lower"]) == empirical_quantile(means, 0.025)
    @test parse(Float64, row["upper"]) == empirical_quantile(means, 0.975)
    # The reference of both parts agrees: recorded, not used.
    @test verdict["consistency"]["reference_reports"] == sort([t.part1, t.part2])
    @test verdict["consistency"]["reference_agrees"] == true
    @test verdict["consistency"]["reference_states_differing"] == 0
    # Part 2's reference differs in one state: reported as disagreeing, the verdict unchanged.
    t = gg_two_parts(; part2 = (; reference = (k::Integer) -> k == 2 ? (0.95, 0.71) : (0.95, 0.7)))
    verdict = gg_verdict(gg_main(t.config, t.root))
    @test verdict["consistency"]["reference_agrees"] == false
    @test verdict["consistency"]["reference_states_differing"] == 1
    @test verdict["chosen"] == "M2"
    # One report for every candidate: nothing to compare.
    s = gg_scenario(Re_omega = Dict("M2" => k -> 0.5, "M3" => k -> 0.625, "M4" => k -> 0.75))
    verdict = gg_verdict(gg_main(s.config, s.root))
    @test verdict["consistency"]["reference_reports"] == [s.report]
    @test verdict["consistency"]["reference_agrees"] == true
end

@testset "EG17: parts with different states, decisions seeds or closed-loop configs are refused [test list 21 EG17; test list 13, amended 2026-12-31]" begin
    t = gg_two_parts(; part2 = (; states = [("rA", 1, 1), ("rA", 2, 1), ("rC", 3, 1)]))
    @test gg_refused(
        t.config, t.root,
        "the single-decision reports $(t.part1) (M2) and $(t.part2) (M3) differ in their states; the paired differences need the same states",
    )
    t = gg_two_parts(; part2 = (; decisions_seed = 1))
    @test gg_refused(
        t.config, t.root,
        "the single-decision reports $(t.part1) (M2) and $(t.part2) (M3) differ in their decisions seed: 20261230 and 1; the paired differences need the same states and draws",
    )
    t = gg_two_parts(; seed2 = 1)
    @test gg_refused(
        t.config, t.root,
        "the single-decision reports $(t.part1) (M2) and $(t.part2) (M3) differ in their bootstrap seed: 20261227 and 1; the paired differences need the same states and draws",
    )
    t = gg_two_parts(; part2 = (; states_sha256 = repeat("e", 64)))
    @test gg_refused(
        t.config, t.root,
        "the single-decision reports $(t.part1) (M2) and $(t.part2) (M3) differ in their states_sha256: $(repr(repeat("a", 64))) and $(repr(repeat("e", 64))); the paired differences need the same states and draws",
    )
    t = gg_two_parts(; part2 = (; closed_loop_sha256 = repeat("d", 64)))
    @test gg_refused(
        t.config, t.root,
        "the single-decision reports $(t.part1) (M2) and $(t.part2) (M3) differ in their closed_loop_sha256: $(repr(repeat("b", 64))) and $(repr(repeat("d", 64))); the paired differences need the same states and draws",
    )
end

@testset "EG18: plant-failed states that differ between the parts; states written in another order; a run with no paired state [test list 21 EG18; question 16 (a); Sec. 8; SD11]" begin
    # A seed whose 5 draws of 3 runs never draw run rC alone (part 2 has no kept state there).
    B, seed = 5, 20261228
    t = gg_two_parts_failed(; B, seed)
    run = gg_main(t.config, t.root)
    gate, verdict = gg_gate(run), gg_verdict(run)
    recovery = (id::AbstractString, m::AbstractString) ->
    only(r for r in gg_table(joinpath(t.root, id, "recovery_full_state.csv")) if (r["quantity"], r["model"], r["alpha"]) == ("Re_omega", m, "0.05"))
    # Each candidate over its own part's kept states: M2 without state 2, M3 without states 3 and 5.
    @test parse(Float64, gate["M2"]["Re_omega_mean"]) == (0.75 + 0.625 + 0.25 + 0.875) / 4
    @test parse(Float64, gate["M3"]["Re_omega_mean"]) == (0.25 + 0.5 + 0.125) / 3
    @test parse(Float64, gate["M2"]["Re_omega_mean"]) == parse(Float64, recovery(t.part1, "M2")["mean"])
    @test parse(Float64, gate["M3"]["Re_omega_mean"]) == parse(Float64, recovery(t.part2, "M3")["mean"])
    @test gate["M2"]["states"] == "4" && gate["M3"]["states"] == "3"
    # Runs rA, rB, rC; run rC has no kept state of part 2 and no paired state.
    draws = run_resamples(3, B, StableRNG(seed))
    hand = function (per_run::Vector{Vector{Float64}})
        means = [(v = reduce(vcat, per_run[draws[:, j]]); sum(v) / length(v)) for j in 1:B]
        return (empirical_quantile(means, 0.025), empirical_quantile(means, 0.975))
    end
    @test (parse(Float64, gate["M2"]["Re_omega_lower"]), parse(Float64, gate["M2"]["Re_omega_upper"])) == hand([[0.75], [0.625, 0.25], [0.875]])
    @test (parse(Float64, gate["M3"]["Re_omega_lower"]), parse(Float64, gate["M3"]["Re_omega_upper"])) == hand([[0.25, 0.5], [0.125], Float64[]])
    # The paired difference over states 1 and 4 (kept in both): 0.75 - 0.25 and 0.25 - 0.125.
    row = only(gg_table(joinpath(run, "differences.csv")))
    @test (row["model_a"], row["model_b"], row["states"]) == ("M2", "M3", "2")
    @test parse(Float64, row["mean_difference"]) == (0.5 + 0.125) / 2
    @test (parse(Float64, row["lower"]), parse(Float64, row["upper"])) == hand([[0.5], [0.125], Float64[]])
    # M4 violates in state 1 of its 3 kept states; M2's own mean is the higher.
    @test parse(Float64, gate["M4"]["rate"]) == 1 / 3
    @test verdict["chosen"] == "M2" && verdict["qualifying"] == ["M2", "M3"]
end

@testset "EG13: the run directory's files and columns, the label, and nothing written in the repository [test list 21 EG13; experiment rules]" begin
    s = gg_scenario(Re_omega = Dict("M2" => k -> 0.5, "M3" => k -> 0.625, "M4" => k -> 0.75))
    run = gg_main(s.config, s.root)
    @test sort(readdir(run)) == sort(["config.toml", "provenance.toml", "gate.csv", "differences.csv", "verdict.toml", "inputs.toml"])
    @test gg_header(joinpath(run, "gate.csv")) == GG_GATE_COLUMNS
    @test gg_header(joinpath(run, "differences.csv")) == GG_DIFFERENCE_COLUMNS
    gate = gg_table(joinpath(run, "gate.csv"))
    @test [r["model"] for r in gate] == collect(GG_CANDIDATES)
    @test all(r -> r["label"] == GG_LABEL && r["state_source"] == "full_state", gate)
    @test all(r -> r["label"] == GG_LABEL, gg_table(joinpath(run, "differences.csv")))
    verdict = gg_verdict(run)
    @test verdict["label"] == GG_LABEL && verdict["state_source"] == "full_state"
    @test haskey(TOML.parsefile(joinpath(run, "provenance.toml")), "end_time")
    @test startswith(run, s.root)
    @test gg_git_status() == GG_STATUS_BEFORE
end
