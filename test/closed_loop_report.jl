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

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))

if !@isdefined(CLR_ROOT)
    const CLR_ROOT = pkgdir(CO2CaptureAdsorptionModels)
    const CLR_SCRIPT = joinpath(CLR_ROOT, "experiments", "closed_loop_report.jl")
    const CLR_LOOP_SCRIPT = joinpath(CLR_ROOT, "experiments", "closed_loop.jl")
    const CLR_SMOKE = joinpath(CLR_ROOT, "experiments", "configs", "closed_loop_report_smoke.toml")
    const CLR_LOOP_SMOKE = joinpath(CLR_ROOT, "experiments", "configs", "closed_loop_smoke.toml")
    # The training generator's per-cycle feed statistics, appended to cycles.csv by
    # closed_loop.jl (decision of 2026-12-18); the report reads columns by name only.
    const CLR_FEED_STATISTICS = ["y_feed_mean", "y_feed_min", "y_feed_max", "v_feed_mean_m_s", "v_feed_min_m_s", "v_feed_max_m_s"]
    const CLR_CRITERIA = [
        "CP1 (outputs)", "CP1 (exit codes)", "CP1 (array_check)", "CP1 (backup)", "CP1", "CP2", "CP3", "CP4", "CP5", "CP6",
        "CP7", "CP8 (real time)", "CP8", "CP9 (SD Pu)", "CP9 (SD Re)", "CP9 (SD Re_omega)",
    ]
    const CLR_STATE_BYTES = 8 * (7 * 10 + 27)
    # The fabricated results root, made once per session (`clr_fabricated`).
    const CLR_CACHE = Dict{String, Any}()
end

"""
    clr_report(config::AbstractString, root::AbstractString) -> String

The report's `main(config; root, repository)` in the shared sandbox, with the repository
of this package; the run directory.
"""
function clr_report(config::AbstractString, root::AbstractString)
    main = sandbox_global(shared_sandbox(CLR_SCRIPT), :main)
    return Base.invokelatest(main, config; root, repository = CLR_ROOT)
end

"""
    clr_fields(line::AbstractString) -> Vector{String}

The fields of one CSV line, commas inside double quotes kept, the quotes removed and a
doubled quote read as one.
"""
function clr_fields(line::AbstractString)
    fields, current, inside, previous_quote = String[], Char[], false, false
    for c in line
        if inside
            if c == '"'
                inside, previous_quote = false, true
            else
                push!(current, c)
            end
        elseif c == '"'
            previous_quote && push!(current, '"')
            inside, previous_quote = true, false
        elseif c == ','
            push!(fields, String(current))
            current, previous_quote = Char[], false
        else
            push!(current, c)
            previous_quote = false
        end
    end
    push!(fields, String(current))
    return fields
end

"""
    clr_rows(directory::AbstractString, file::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV `file` in `directory`, each by column name, as text.
"""
function clr_rows(directory::AbstractString, file::AbstractString)
    lines = filter(!isempty, readlines(joinpath(directory, file)))
    header = clr_fields(first(lines))
    return [Dict(zip(header, clr_fields(line))) for line in lines[2:end]]
end

"""
    clr_criteria(directory::AbstractString) -> Dict{String, Tuple{String, String}}

`criterion => (status, value)` of the report's criteria.csv.
"""
clr_criteria(directory::AbstractString) = Dict(r["criterion"] => (r["status"], r["value"]) for r in clr_rows(directory, "criteria.csv"))

"""
    clr_write_csv(path::AbstractString, header::AbstractVector{<:AbstractString}, rows::AbstractVector{<:AbstractDict}) -> Nothing

A CSV file with `header` and one line per row, each column from the row's entry of that
name or "0" if it has none; the `reason` column in double quotes, as closed_loop.jl
writes it.
"""
function clr_write_csv(path::AbstractString, header::AbstractVector{<:AbstractString}, rows::AbstractVector{<:AbstractDict})
    open(path, "w") do io
        println(io, join(header, ','))
        for row in rows
            cells = [name == "reason" ? "\"" * replace(string(get(row, name, "")), "\"" => "\"\"") * "\"" : string(get(row, name, "0")) for name in header]
            println(io, join(cells, ','))
        end
    end
    return nothing
end

"""
    clr_cycle(k::Integer; Pu::Real, Re::Real, beta::Real, Re_omega::Real, residual::Tuple{Real, Real}, bound::Real = 2.0^-20, t_ads::Real = 15.0, P_I::Real = 20000.0, source::Integer = 0, upper::Bool = false, merged::Bool = false, E_evac::Real = 1000.0) -> Dict{String, Any}

A cycles.csv row of cycle `k` (cycle 1 the warm-up): 1 mol of CO2 fed in each of
pressurisation and adsorption, 1 mol each of CO2 and N2 evacuated, `E_evac` J in
evacuation and none in the other steps, steps of 15, 15, 30 and 40 s; other ledger
entries 0.
"""
function clr_cycle(
        k::Integer; Pu::Real, Re::Real, beta::Real, Re_omega::Real, residual::Tuple{Real, Real}, bound::Real = 2.0^-20,
        t_ads::Real = 15.0, P_I::Real = 20000.0, source::Integer = 0, upper::Bool = false, merged::Bool = false,
        E_evac::Real = 1000.0,
    )
    return Dict{String, Any}(
        "cycle" => k, "warmup" => k == 1, "t_run_start_s" => 100.0 * (k - 1), "t_run_end_s" => 100.0 * k, "t_ads_s" => t_ads,
        "P_I_Pa" => P_I, "source" => source, "upper_bound" => upper, "merged" => merged, "Pu" => Pu, "Re" => Re,
        "beta" => beta, "Re_omega" => Re_omega, "residual_CO2_mol" => residual[1], "residual_N2_mol" => residual[2],
        "bound_mol" => bound, "n_CO2_$(FEED_DEVICE)_press_mol" => 1.0, "n_CO2_$(FEED_DEVICE)_ads_mol" => 1.0,
        "n_CO2_$(EXTRACT_DEVICE)_evac_mol" => 1.0, "n_N2_$(EXTRACT_DEVICE)_evac_mol" => 1.0, "E_evac_J" => E_evac,
        "duration_press_s" => 15.0, "duration_ads_s" => 15.0, "duration_bd_s" => 30.0, "duration_evac_s" => 40.0,
        "y_feed_mean" => 0.125, "y_feed_min" => 0.125, "y_feed_max" => 0.125, "v_feed_mean_m_s" => 0.5,
        "v_feed_min_m_s" => 0.5, "v_feed_max_m_s" => 0.5,
    )
end

"""
    clr_decision(k::Integer, j::Integer, tau::Real; status::AbstractString = "accepted", reason::AbstractString = "", plan::Tuple = (), predicted::Tuple = (), infeasible::Any = false, candidates::Integer = 0, failed::Integer = 0, causal::Bool = true) -> Dict{String, Any}

A decisions.csv row: point `j` of cycle `k` at `tau` (s), its plan `(t_ads, P_I)` and the
chosen candidate's predicted `(Pu, Re, beta, Re_omega)`, both empty for none.
"""
function clr_decision(
        k::Integer, j::Integer, tau::Real; status::AbstractString = "accepted", reason::AbstractString = "",
        plan::Tuple = (), predicted::Tuple = (), infeasible::Any = false, candidates::Integer = 0, failed::Integer = 0,
        causal::Bool = true,
    )
    row = Dict{String, Any}(
        "cycle" => k, "warmup" => k == 1, "point" => j, "tau_s" => tau, "status" => status, "reason" => reason,
        "infeasible" => infeasible, "candidates" => candidates, "failed" => failed, "nomad_status" => 1, "causal" => causal,
    )
    for (name, value) in zip(("plan_t_ads_s", "plan_P_I_Pa"), isempty(plan) ? ("", "") : plan)
        row[name] = value
    end
    for (name, value) in zip(("Pu", "Re", "beta", "Re_omega"), isempty(predicted) ? ("", "", "", "") : predicted)
        row[name] = value
    end
    return row
end

"""
    clr_candidate(k::Integer, j::Integer, tau::Real; Pu::Real = NaN, Re_omega::Real = NaN, plan::Tuple = (15.0, 20000.0), reason::AbstractString = "") -> Dict{String, Any}

A candidates.csv row of point `j` of cycle `k`: a failed candidate (NaN outcome) if
`reason` is not empty, otherwise one predicting `Pu` and `Re_omega` (Re 0.5, beta 0).
"""
function clr_candidate(
        k::Integer, j::Integer, tau::Real; Pu::Real = NaN, Re_omega::Real = NaN, plan::Tuple = (15.0, 20000.0),
        reason::AbstractString = "",
    )
    ok = isempty(reason)
    return Dict{String, Any}(
        "cycle" => k, "point" => j, "tau_s" => tau, "block" => 1, "t_ads_s" => plan[1], "P_I_Pa" => plan[2], "ok" => ok,
        "Pu" => Pu, "Re" => ok ? 0.5 : NaN, "beta" => ok ? 0.0 : NaN, "Re_omega" => Re_omega, "reason" => reason,
    )
end

if !@isdefined(CLR_SETTER)
    const CLR_SETTER = "CandidateRefused: ArgumentError: the setter refused y_CO2 = 1.5 in cell 3, outside [0, 1]"
    const CLR_INCOMPLETE = "IncompleteSegment: the segment stopped at 3.0 s, before its end at 5.0 s"
    const CLR_T_SOLVE = "t_ads = 9.0 s is before tau + t_solve = 12.0 s (t_solve = 4.0 s)"
    const CLR_BOUND = "t_ads = 21.0 s is above t_ads_max = 20.0 s, the \"upper\" bound"
end

"""
    clr_loop_run(; c1_t_ads::Real = 15.0, c3_P_I::Real = 22000.0, c3_Pu::Real = 0.9375, c3_beta::Real = 0.125, c3_E::Real = 1000.0, c2p2_status::AbstractString = "accepted", c2p2_reason::AbstractString = "", walls::Tuple = (100.0, 40.0, 24.0), search_scale::Real = 1.0) -> NamedTuple

The outputs of a re-planning NoCorrection run of 3 cycles, cycle 1 the warm-up, written by
hand (r6 of the pilot with the defaults). Per cycle after the warm-up, the values the
criteria read (cycle 1's are chosen so that reading it changes every one of them):
- cycles: Pu 0.875, 0.9375; residual ratios 0.5, 0.25 and 0, 1 + 2^-30 (the last within
  the bound only through B_fp); stops (t_ads, P_I) (16 s, 20 kPa), (16 s, 22 kPa): one
  change; one stop at the upper bound, one merged; one below Pu_min = 0.9.
- decisions (2 and 3): candidates 8, 6 | 2, 3, 1 (largest 8); failed 1, 0 | 0, 3, 0;
  one infeasible-mode decision (cycle 2, point 1); one refused plan, not for t_solve;
  failed candidates that are setter refusals (CandidateRefused): 2.
- predictions against cycles: cycle 2 from point 2 (Pu off by 2^-6), cycle 3 from point 1
  (Re off by 0.125, beta by 0.0625).
- estimates: largest |estimate - plant| 2^-8, 2^-12, 2^-6, 0 mol (gas CO2, gas N2,
  adsorbed CO2, adsorbed N2).
- decision times (estimate + search) 1.75, 2.25, 1.5, 1.0, 0.625 s (`search_scale` 1).
"""
function clr_loop_run(;
        c1_t_ads::Real = 15.0, c3_P_I::Real = 22000.0, c3_Pu::Real = 0.9375, c3_beta::Real = 0.125, c3_E::Real = 1000.0,
        c2p2_status::AbstractString = "accepted", c2p2_reason::AbstractString = "", walls::Tuple = (100.0, 40.0, 24.0),
        search_scale::Real = 1.0,
    )
    cycles = [
        clr_cycle(1; Pu = 0.5, Re = 0.5, beta = 0.0, Re_omega = 0.5, residual = (1.0, 0.0), source = 1, upper = true, merged = true),
        clr_cycle(2; Pu = 0.875, Re = 0.75, beta = 0.0625, Re_omega = 0.8125, residual = (2.0^-21, -2.0^-22), t_ads = 16.0, source = 2, merged = true),
        clr_cycle(
            3; Pu = c3_Pu, Re = 0.625, beta = c3_beta, Re_omega = 0.6875, residual = (0.0, 2.0^-20 + 2.0^-50), t_ads = 16.0,
            P_I = 22000.0, source = 1, upper = true, E_evac = c3_E,
        ),
    ]
    decisions = [
        clr_decision(1, 1, 4.0; plan = (c1_t_ads, 20000.0), predicted = (0.25, 0.5, 0.0, 0.5), infeasible = true, candidates = 10, failed = 1, causal = false),
        clr_decision(1, 2, 8.0; status = "refused", reason = CLR_T_SOLVE, plan = (9.0, 20000.0), predicted = (0.5, 0.5, 0.0, 0.5), candidates = 2),
        clr_decision(2, 1, 4.0; plan = (17.0, 21000.0), predicted = (0.875, 0.75, 0.0625, 0.8), infeasible = true, candidates = 8, failed = 1),
        clr_decision(2, 2, 8.0; status = c2p2_status, reason = c2p2_reason, plan = (16.0, 20000.0), predicted = (0.890625, 0.75, 0.0625, 0.8125), candidates = 6),
        clr_decision(3, 1, 4.0; plan = (16.0, c3_P_I), predicted = (0.9375, 0.5, 0.1875, 0.6875), candidates = 2),
        clr_decision(3, 2, 8.0; status = "none", infeasible = "", candidates = 3, failed = 3),
        clr_decision(3, 3, 12.0; status = "refused", reason = CLR_BOUND, plan = (21.0, 22000.0), predicted = (0.9375, 0.5, 0.0, 0.5), candidates = 1),
    ]
    candidates = [
        # Cycle 1, point 1 (infeasible): the chosen candidate, eight better ones within δ, a setter refusal.
        clr_candidate(1, 1, 4.0; Pu = 0.25, Re_omega = 0.5);
        [clr_candidate(1, 1, 4.0; Pu = 0.25, Re_omega = 0.625, plan = (15.0 + j, 20000.0)) for j in 1:8];
        clr_candidate(1, 1, 4.0; reason = CLR_SETTER);
        [clr_candidate(1, 2, 8.0; Pu = 0.5, Re_omega = 0.5) for _ in 1:2];
        # Cycle 2, point 1 (infeasible, chosen Pu 0.875, Re_omega 0.8): one candidate above
        # and one below within δ = 0.0015 of its Pu, one below outside it, a setter refusal.
        # The band counts distinct plans (scaled separation above 1e-6, scales 5 s and
        # 5 kPa): the exact repeats of the chosen plan and of (15 s, 20.5 kPa), and a copy of
        # the latter 1e-10 s away, are the same plans; the setter refusal at (15 s, 20.5 kPa),
        # listed before its success, is not in the band; (15 s, 20 kPa) shares its t_ads only.
        clr_candidate(2, 1, 4.0; Pu = 0.875, Re_omega = 0.8, plan = (17.0, 21000.0));
        clr_candidate(2, 1, 4.0; Pu = 0.876, Re_omega = 0.8125, plan = (15.0, 20000.0));
        clr_candidate(2, 1, 4.0; reason = CLR_SETTER, plan = (15.0, 20500.0));
        clr_candidate(2, 1, 4.0; Pu = 0.874, Re_omega = 0.84375, plan = (15.0, 20500.0));
        clr_candidate(2, 1, 4.0; Pu = 0.873, Re_omega = 0.9);
        clr_candidate(2, 1, 4.0; Pu = 0.874, Re_omega = 0.84375, plan = (15.0, 20500.0));
        clr_candidate(2, 1, 4.0; Pu = 0.875, Re_omega = 0.8, plan = (17.0, 21000.0));
        clr_candidate(2, 1, 4.0; Pu = 0.874, Re_omega = 0.84375, plan = (15.0 + 1.0e-10, 20500.0));
        [clr_candidate(2, 2, 8.0; Pu = 0.890625, Re_omega = 0.8125) for _ in 1:6];
        [clr_candidate(3, 1, 4.0; Pu = 0.9375, Re_omega = 0.6875) for _ in 1:2];
        clr_candidate(3, 2, 8.0; reason = CLR_INCOMPLETE);
        clr_candidate(3, 2, 8.0; reason = CLR_INCOMPLETE);
        clr_candidate(3, 2, 8.0; reason = CLR_SETTER);
        clr_candidate(3, 3, 12.0; Pu = 0.9375, Re_omega = 0.5)
    ]
    # Errors of the estimate against the plant's 1 mol per entry, by decision point and
    # then the cycle end: (gas CO2, gas N2, adsorbed CO2, adsorbed N2).
    errors = Dict(
        1 => [(1.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0)],
        2 => [(2.0^-10, 0.0, 0.0, 0.0), (0.0, -2.0^-12, 0.0, 0.0), (0.0, 0.0, -2.0^-6, 0.0)],
        3 => [(-2.0^-8, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0)],
    )
    estimates = Dict{String, Any}[]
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
        push!(estimates, row)
    end
    times = [(1.0, 8.0), (0.5, 0.5), (0.25, 1.5), (0.25, 2.0), (0.5, 1.0), (0.25, 0.75), (0.125, 0.5)]
    decision_timing = [
        Dict{String, Any}("cycle" => d["cycle"], "point" => d["point"], "estimate_s" => t[1], "search_s" => search_scale * t[2], "threads" => 1)
            for (d, t) in zip(decisions, times)
    ]
    timing = [Dict{String, Any}("cycle" => k, "wall_s" => walls[k], "maxrss_bytes" => 2^30) for k in 1:3]
    return (; rung = "replanning", estimator = "no_correction", cycles, decisions, candidates, estimates, decision_timing, timing, points = [2, 2, 3])
end

"""
    clr_nominal_run() -> NamedTuple

The outputs of a fixed nominal run of 3 cycles (r5 of the pilot), cycle 1 the warm-up:
no decision; after the warm-up Pu 0.8125, 0.875 (both below Pu_min = 0.9), Re 0.25,
0.75, Re_omega 0.25, 0.75, residual ratios 0.25 at most; wall times 2 and 3 s.
"""
function clr_nominal_run()
    cycles = [
        clr_cycle(1; Pu = 0.25, Re = 0.25, beta = 0.0, Re_omega = 0.25, residual = (0.5, 0.0)),
        clr_cycle(2; Pu = 0.8125, Re = 0.25, beta = 0.0, Re_omega = 0.25, residual = (2.0^-22, 0.0)),
        clr_cycle(3; Pu = 0.875, Re = 0.75, beta = 0.0, Re_omega = 0.75, residual = (0.0, 2.0^-22)),
    ]
    timing = [Dict{String, Any}("cycle" => k, "wall_s" => w, "maxrss_bytes" => 2^30) for (k, w) in enumerate((9.0, 2.0, 3.0))]
    none = Dict{String, Any}[]
    return (; rung = "nominal", estimator = "no_correction", cycles, decisions = none, candidates = none, estimates = none, decision_timing = none, timing, points = [0, 0, 0])
end

"""
    clr_fabricate(root::AbstractString, name::AbstractString, run::NamedTuple; maxrss::Integer, slurm::Union{Nothing, Tuple} = nothing, finished::Bool = true, stamp::Real = 0.0) -> String

The run directory `name` in `root` of `run` (`clr_loop_run`, `clr_nominal_run`): its
config (the closed-loop smoke config with 3 cycles and the run's rung and estimator), a
provenance with `maxrss` (bytes), the Slurm array job and task IDs `slurm` and an end
time if `finished`; the CSV tables; one zero state record per decision point and cycle end,
a state file per cycle; for a controlled rung the controller's start and Newton files.
`stamp` changes the time-stamped files only (load_timing.toml, controller_css_timing.csv).
"""
function clr_fabricate(
        root::AbstractString, name::AbstractString, run::NamedTuple; maxrss::Integer, slurm::Union{Nothing, Tuple} = nothing,
        finished::Bool = true, stamp::Real = 0.0,
    )
    loop = shared_sandbox(CLR_LOOP_SCRIPT)
    constant = (symbol::Symbol) -> sandbox_global(loop, symbol)
    directory = mkpath(joinpath(root, name))
    config = TOML.parsefile(CLR_LOOP_SMOKE)
    config["run"]["cycles"] = 3
    config["rung"]["kind"] = run.rung
    config["estimator"]["kind"] = run.estimator
    open(io -> TOML.print(io, config), joinpath(directory, "config.toml"), "w")
    provenance = Dict{String, Any}(
        "start_time" => "2026-12-19T08:00:00.000Z", "maxrss_bytes" => maxrss, "hostname" => "synthetic", "seed" => 1,
        "commit" => "0"^40,
    )
    finished && (provenance["end_time"] = "2026-12-19T09:00:00.000Z")
    if slurm !== nothing
        provenance["slurm_array_job_id"], provenance["slurm_array_task_id"] = string(slurm[1]), string(slurm[2])
    end
    open(io -> TOML.print(io, provenance), joinpath(directory, "provenance.toml"), "w")
    open(io -> TOML.print(io, Dict("script_start" => stamp, "loaded" => stamp + 1, "built" => stamp + 2)), joinpath(directory, "load_timing.toml"), "w")
    write(joinpath(directory, "mismatch.toml"), "departures = []\n")
    clr_write_csv(joinpath(directory, "cycles.csv"), union(constant(:CYCLE_COLUMNS), CLR_FEED_STATISTICS), run.cycles)
    clr_write_csv(joinpath(directory, "decisions.csv"), constant(:DECISION_COLUMNS), run.decisions)
    clr_write_csv(joinpath(directory, "candidates.csv"), constant(:CANDIDATE_COLUMNS), run.candidates)
    clr_write_csv(joinpath(directory, "estimates.csv"), constant(:ESTIMATE_COLUMNS), run.estimates)
    clr_write_csv(joinpath(directory, "decision_timing.csv"), constant(:DECISION_TIMING_COLUMNS), run.decision_timing)
    clr_write_csv(joinpath(directory, "timing.csv"), constant(:CYCLE_TIMING_COLUMNS), run.timing)
    index = Dict{String, Any}[]
    for k in 1:3
        file = "states_$(lpad(k, 4, '0')).bin"
        labels = [fill("decision", run.points[k]); "cycle_end"]
        for (r, label) in enumerate(labels)
            push!(index, Dict{String, Any}("cycle" => k, "point" => label == "decision" ? r : 0, "label" => label, "file" => file, "record" => r, "values" => 97))
        end
        write(joinpath(directory, file), zeros(UInt8, CLR_STATE_BYTES * length(labels)))
    end
    clr_write_csv(joinpath(directory, "states_index.csv"), sandbox_global(constant(:TRAINING), :STATES_INDEX_HEADER), index)
    if run.rung != "nominal"
        write(joinpath(directory, "controller_start.bin"), zeros(UInt8, 8 * (7 * 5 + 27)))
        write(joinpath(directory, "controller_css.csv"), "phase,converged\nsteady,true\n")
        write(joinpath(directory, "controller_css_timing.csv"), "index,wall_s\n0,$(stamp + 3)\n")
    end
    # The plant's Newton route writes its own time-stamped file (css_timing.csv).
    write(joinpath(directory, "css_timing.csv"), "index,wall_s\n0,$(stamp + 5)\n")
    return directory
end

"""
    clr_timed_run(root::AbstractString, name::AbstractString, budget::Integer) -> String

A stand-in for W21b's run directory `name` in `root`: its config, the closed-loop smoke
config with `[controller.search] max_evaluations = budget`.
"""
function clr_timed_run(root::AbstractString, name::AbstractString, budget::Integer)
    directory = mkpath(joinpath(root, name))
    config = TOML.parsefile(CLR_LOOP_SMOKE)
    config["controller"]["search"]["max_evaluations"] = budget
    open(io -> TOML.print(io, config), joinpath(directory, "config.toml"), "w")
    return directory
end

"""
    clr_config(path::AbstractString, runs::AbstractVector; inputs::AbstractDict = Dict{String, Any}(), criteria::AbstractDict = Dict{String, Any}(), tables::AbstractDict = Dict{String, Any}()) -> String

A report config at `path`: the criteria of the pilot (B_fp 1e-12 mol, memory fraction
0.75, 250 cycles, re-planning and single rungs on the cluster, 72 h QOS, half of it,
δ = 0.0015) changed by `criteria`, the `[[runs]]` `runs` as (id, machine, directory),
`inputs` as `[inputs]` (none if empty) and `tables` added at the top level.
"""
function clr_config(
        path::AbstractString, runs::AbstractVector; inputs::AbstractDict = Dict{String, Any}(),
        criteria::AbstractDict = Dict{String, Any}(), tables::AbstractDict = Dict{String, Any}(),
    )
    config = Dict{String, Any}(
        "seed" => 1, "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => 1),
        "criteria" => merge(
            Dict{String, Any}(
                "b_fp_mol" => 1.0e-12, "memory_fraction" => 0.75, "cost_cycles" => 250, "cost_rungs" => ["replanning", "single"],
                "cost_machine" => "cluster", "qos_walltime_s" => 259200.0, "qos_fraction" => 0.5, "delta_Pu" => 0.0015,
            ), criteria,
        ),
        "runs" => [Dict{String, Any}("id" => id, "machine" => machine, "directory" => directory) for (id, machine, directory) in runs],
    )
    isempty(inputs) || (config["inputs"] = inputs)
    merge!(config, tables)
    open(io -> TOML.print(io, config), path, "w")
    return path
end

"""
    clr_fabricated() -> NamedTuple

The fabricated results root, shared by the tests below: the pilot's phase A runs r2, r5,
r6 (cluster, array job 7001 tasks 1-3) and r7 (Mac), with r2 r6's outputs but for its
time-stamped files and memory; r7 r6's but for cycle 1's and cycle 3's decisions and
cycle 3's Pu, beta and evacuation energy; r2b r2's with a plan refused for t_solve after
the warm-up; r9 r6's without an end time; W21b stand-ins with budgets 8 and 7; an array
manifest of 8 GiB per task; a sacct export, array_check directory and backup log, each
passing and failing. `(; root, work)`.
"""
function clr_fabricated()
    return get!(CLR_CACHE, "fabricated") do
        root, work = mktempdir(), mktempdir()
        clr_fabricate(root, "closed_loop_r6", clr_loop_run(); maxrss = 2^32, slurm = (7001, 3))
        clr_fabricate(
            root, "closed_loop_r2", clr_loop_run(; walls = (200.0, 48.0, 32.0), search_scale = 2.0); maxrss = 2^32 + 2^31,
            slurm = (7001, 1), stamp = 50.0,
        )
        clr_fabricate(root, "closed_loop_r5", clr_nominal_run(); maxrss = 2^31, slurm = (7001, 2))
        clr_fabricate(
            mkpath(joinpath(root, "mac")), "closed_loop_r7",
            clr_loop_run(; c1_t_ads = 15.5, c3_P_I = 22500.0, c3_Pu = 0.9375 + 2.0^-10, c3_beta = 0.125 - 2.0^-9, c3_E = 1000.5, walls = (100.0, 4.0, 4.0));
            maxrss = 2^33,
        )
        clr_fabricate(
            root, "closed_loop_r2b", clr_loop_run(; c2p2_status = "refused", c2p2_reason = CLR_T_SOLVE, walls = (200.0, 48.0, 32.0), search_scale = 2.0);
            maxrss = 2^32 + 2^31, slurm = (7001, 4), stamp = 50.0,
        )
        clr_fabricate(root, "closed_loop_r9", clr_loop_run(); maxrss = 2^32, slurm = (7001, 5), finished = false)
        clr_timed_run(root, "decision_timing_w21b", 8)
        clr_timed_run(root, "decision_timing_w21b_7", 7)
        manifest = joinpath(work, "closed_loop_pilot.toml")
        write(manifest, "seed = 1\n\n[job]\nmemory_bytes = 8589934592\nwalltime_s = 43200\n")
        sacct = (codes::AbstractVector) -> begin
            lines = ["JobID|State|ExitCode"]
            for (task, code) in enumerate(codes)
                push!(lines, "7001_$task|COMPLETED|$code", "7001_$task.batch|COMPLETED|$code")
            end
            join(lines, '\n') * "\n"
        end
        write(joinpath(root, "sacct_pass.txt"), sacct(fill("0:0", 3)))
        write(joinpath(root, "sacct_fail.txt"), sacct(["0:0", "1:0", "0:0", "0:0", "0:0"]))
        for (name, failed, problems) in (("array_check_pass", false, String[]), ("array_check_fail", true, ["member 2: no run directory"]))
            mkpath(joinpath(root, name))
            open(io -> TOML.print(io, Dict("failed" => failed, "problems" => problems)), joinpath(root, name, "batch.toml"), "w")
        end
        backup = (names::AbstractVector) -> join(["2026-12-19T10:00:00Z backed up and verified (finished): $n" for n in names], '\n') * "\n2026-12-19T10:00:01Z done\n"
        write(joinpath(root, "backup_pass.log"), backup(["closed_loop_r2", "closed_loop_r5", "closed_loop_r6", "closed_loop_r7"]))
        write(joinpath(root, "backup_fail.log"), backup(["closed_loop_r2", "closed_loop_r2b", "closed_loop_r6", "closed_loop_r7", "closed_loop_r9"]))
        (; root, work, manifest)
    end
end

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
