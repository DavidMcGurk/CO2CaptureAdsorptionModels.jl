# Helpers of the ESCAPE gate report tests (test/gp_gate_report.jl; test list 21 of
# docs/plans/pse-gaussian-processes.md, Sec. 11.21). Holds no test sets. Every fixture is
# written under mktempdir(): hand-made member runs of experiments/gp_single_decisions.jl
# (provenance.toml, config.toml, sources.toml and a decisions.csv with the columns the
# report reads) and their launcher-schema batch, report runs made by the report's own
# `main`, and hand-made runs of experiments/gp_evaluate.jl (summary.toml) and of the
# single decisions' timing mode (decision_timing.csv, decision_timing_summary.csv,
# hardware.toml, sources.toml). Nothing reads results/.
using CO2CaptureAdsorptionModels
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(GG_ROOT)
    const GG_ROOT = pkgdir(CO2CaptureAdsorptionModels)
    const GG_SCRIPT = joinpath(GG_ROOT, "experiments", "gp_gate_report.jl")
    const GG_REPORT_SCRIPT = joinpath(GG_ROOT, "experiments", "gp_single_decisions_report.jl")
    const GG_REPORT_INPUTS = joinpath(GG_ROOT, "experiments", "common", "report_inputs.jl")
    const GG_SMOKE = joinpath(GG_ROOT, "experiments", "configs", "gp", "gate_report_smoke.toml")
    const GG_REPORT_SMOKE = joinpath(GG_ROOT, "experiments", "configs", "gp", "decisions_report_smoke.toml")
    const GG_LABEL = "perfect state information"
    const GG_CANDIDATES = ("M2", "M3", "M4")
    # Pu_min of the hand-made members' sources.toml: a realised Pu below it is a violation.
    const GG_PU_MIN = 0.9
    const GG_ALPHAS = [0.05, 0.01, 0.1]
    # The columns of decisions.csv that the report reads (experiments/gp_single_decisions_report.jl).
    const GG_DECISION_COLUMNS = [
        "run_id", "cycle", "point", "model", "alpha", "psi", "infeasible", "no_plan", "Pu_realised", "Re_omega_realised",
        "plant_failure", "state_source", "label",
    ]
    const GG_TIMING_COLUMNS = [
        "run_id", "cycle", "point", "model", "alpha", "psi", "warmup", "decision_s", "physics_s", "physics", "physics_calls",
        "cache_hits", "n_candidates", "label",
    ]
    const GG_TIMING_SUMMARY_COLUMNS = [
        "model", "alpha", "psi", "states", "median", "min", "max", "p10", "p90", "physics_share_mean", "label",
    ]
    # The columns of the gate's outputs (test list 21, Outputs).
    const GG_GATE_COLUMNS = [
        "model", "qualifies", "alpha", "states", "violations", "rate", "rate_lower", "rate_upper", "qualifies_rate",
        "coverage_median", "qualifies_calibration", "max_decision_s", "max_decision_s_alpha", "qualifies_time",
        "Re_omega_mean", "Re_omega_lower", "Re_omega_upper", "decisions_report", "evaluation_run", "timing_run", "fit_Pu",
        "fit_Re", "fit_beta", "B", "seed", "state_source", "label",
    ]
    const GG_DIFFERENCE_COLUMNS = [
        "model_a", "model_b", "alpha", "states", "mean_difference", "lower", "upper", "B", "seed", "state_source", "label",
    ]
end

"""
    gg_write_toml(path::AbstractString, data::AbstractDict) -> String

Write `data` as TOML to `path`, making its directory; returns `path`.
"""
function gg_write_toml(path::AbstractString, data::AbstractDict)
    mkpath(dirname(path))
    open(io -> TOML.print(io, data; sorted = true), path, "w")
    return path
end

"""
    gg_csv(path::AbstractString, header::AbstractVector{<:AbstractString}, rows::AbstractVector) -> String

Write a CSV file of `header` and `rows` (each a collection of cells, written by `string`;
no cell holds a comma); returns `path`.
"""
function gg_csv(path::AbstractString, header::AbstractVector{<:AbstractString}, rows::AbstractVector)
    write(path, join([join(header, ","); [join(string.(r), ",") for r in rows]] .* "\n"))
    return path
end

"""
    gg_table(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file at `path` by column name, as report_inputs.jl's `read_table`
reads them.
"""
gg_table(path::AbstractString) = Base.invokelatest(sandbox_global(shared_sandbox(GG_REPORT_INPUTS), :read_table), path; complete = true)

"""
    gg_header(path::AbstractString) -> Vector{String}

The column names of the CSV file at `path`.
"""
gg_header(path::AbstractString) = String.(call_sandbox(shared_sandbox(GG_REPORT_INPUTS), :csv_fields, first(eachline(path))))

"""
    gg_fits(models::Any; tag::AbstractString = "") -> Dict{String, Any}

The fit run IDs of the hand-made runs: model => output => `gp_fit_<model>_<output><tag>`.
"""
gg_fits(models::Any; tag::AbstractString = "") =
    Dict{String, Any}(m => Dict{String, Any}(o => "gp_fit_$(m)_$(o)$(tag)" for o in ("Pu", "Re", "beta")) for m in models)

"""
    gg_provenance(directory::AbstractString; label::AbstractString = "", state_source::AbstractString = "full_state") -> String

A finished run's provenance.toml in `directory`.
"""
function gg_provenance(directory::AbstractString; label::AbstractString = "", state_source::AbstractString = "full_state")
    record = Dict{String, Any}(
        "commit" => "0000000", "dirty" => false, "state_source" => state_source, "start_time" => "2027-01-02T10:00:00.000Z",
        "end_time" => "2027-01-02T11:00:00.000Z",
    )
    isempty(label) || (record["run_label"] = label)
    return gg_write_toml(joinpath(directory, "provenance.toml"), record)
end

"""
    gg_states(n::Integer, run_of::Function) -> Vector{Tuple{String, Int, Int}}

The (run_id, cycle, point) of `n` states: state k in run `run_of(k)`, cycle k, point 1.
"""
gg_states(n::Integer, run_of::Function) = [(run_of(k), k, 1) for k in 1:n]

"""
    gg_batch(root::AbstractString; batch::AbstractString = "gg_batch", models::Vector{String} = collect(GG_CANDIDATES), alphas::Vector{Float64} = GG_ALPHAS, states::AbstractVector{<:Tuple} = gg_states(20, k -> isodd(k) ? "rA" : "rB"), slices::Vector{Vector{Int}} = [[1, 10], [11, 20]], Pu::Function = (m, a, k) -> 0.95, Re_omega::Function = (m, a, k) -> 0.75, failed::Function = (k) -> false, state_source::AbstractString = "full_state", closed_loop_sha256::AbstractString = repeat("b", 64), fits::AbstractDict = gg_fits(models), reference::Function = (k) -> (0.95, 0.7), decisions_seed::Integer = 20261230, states_sha256::AbstractString = repeat("a", 64), row_order::Function = identity) -> String

A launcher-schema batch `root/batch` of hand-made member runs of the single decisions, one
per slice of `states`: per state, rows of each model of `models` at psi = 0 (alpha "")
and each alpha, then the physics-only reference at psi = 0, with realised Pu `Pu(m, a,
k)` and realised Re_omega `Re_omega(m, a, k)` for state k, model m and alpha text a ("" at
psi = 0), the reference's realised (Pu, Re_omega) `reference(k)`, and a plant failure on
every row of state k where `failed(k)`. The members name the fit run IDs `fits` and the
decisions seed `decisions_seed` and the states file SHA-256 `states_sha256`. A member
writes its states in the order `row_order(slice indices)`. Returns the batch ID.
"""
function gg_batch(
        root::AbstractString; batch::AbstractString = "gg_batch", models::Vector{String} = collect(GG_CANDIDATES),
        alphas::Vector{Float64} = GG_ALPHAS, states::AbstractVector{<:Tuple} = gg_states(20, k -> isodd(k) ? "rA" : "rB"),
        slices::Vector{Vector{Int}} = [[1, 10], [11, 20]], Pu::Function = (m, a, k) -> 0.95, Re_omega::Function = (m, a, k) -> 0.75,
        failed::Function = (k) -> false, state_source::AbstractString = "full_state", closed_loop_sha256::AbstractString = repeat("b", 64),
        fits::AbstractDict = gg_fits(models), reference::Function = (k) -> (0.95, 0.7), decisions_seed::Integer = 20261230,
        states_sha256::AbstractString = repeat("a", 64), row_order::Function = identity,
    )
    members = Dict{String, Any}[]
    margins = [("", "0.0"); [(string(a), string(0.1 * a)) for a in sort(alphas)]]
    for (j, slice) in enumerate(slices)
        name = "$(batch)_member_$j"
        label = "$(batch)_$(j)-r1"
        directory = mkpath(joinpath(root, name))
        gg_provenance(directory; label, state_source)
        config = Dict{String, Any}(
            "seed" => decisions_seed, "purpose" => "kept", "state_source" => state_source,
            "inputs" => Dict{String, Any}("states" => "experiments/configs/gp/decision_states.csv", "slice" => slice),
            "fits" => fits, "margins" => Dict{String, Any}("alphas" => alphas),
        )
        gg_write_toml(joinpath(directory, "config.toml"), config)
        sources = Dict{String, Any}(
            "label" => GG_LABEL, "state_source" => state_source, "states" => "experiments/configs/gp/decision_states.csv",
            "states_sha256" => states_sha256, "states_rows" => length(states), "slice" => slice,
            "closed_loop" => "experiments/configs/closed_loop/january/closed_loop_january_r4_nominal_s1_fs.toml",
            "closed_loop_sha256" => closed_loop_sha256, "physics" => "experiments/configs/mpc_predictions_smoke.toml",
            "physics_sha256" => repeat("c", 64), "Pu_min" => GG_PU_MIN, "omega" => 0.7, "t_solve_s" => 12.0,
            "fits" => fits, "runs" => Dict{String, Any}[],
        )
        gg_write_toml(joinpath(directory, "sources.toml"), sources)
        rows = Vector{Any}[]
        for k in row_order(collect(slice[1]:slice[2]))
            (run_id, cycle, point) = states[k]
            cases = [[(m, a, psi) for m in models for (a, psi) in margins]; ("physics", "", "0.0")]
            for (m, a, psi) in cases
                (Pu_k, Re_k) = m == "physics" ? reference(k) : (Pu(m, a, k), Re_omega(m, a, k))
                push!(
                    rows, Any[
                        run_id, cycle, point, m, a, psi, "false", "false", Pu_k, Re_k,
                        failed(k) ? "plant_failure" : "", state_source, GG_LABEL,
                    ],
                )
            end
        end
        gg_csv(joinpath(directory, "decisions.csv"), GG_DECISION_COLUMNS, rows)
        push!(
            members, Dict{String, Any}(
                "label" => label, "run_directory" => "/cluster/results/$name", "exitcode" => 0, "termsignal" => 0,
                "timed_out" => false,
            ),
        )
    end
    gg_write_toml(joinpath(root, batch, "batch.toml"), Dict{String, Any}("failed" => false, "problems" => String[], "members" => members))
    return batch
end

"""
    gg_report(root::AbstractString, batches::Vector{String}; B::Integer = 50, seed::Integer = 20261227) -> String

A run of experiments/gp_single_decisions_report.jl in the results root `root` over
`batches`, made by the report's own `main` from a copy of its smoke config with `B` and
`seed`; returns the run ID.
"""
function gg_report(root::AbstractString, batches::Vector{String}; B::Integer = 50, seed::Integer = 20261227)
    config = TOML.parsefile(GG_REPORT_SMOKE)
    config["inputs"]["batches"] = batches
    config["bootstrap"]["B"] = B
    config["seed"] = seed
    path = gg_write_toml(joinpath(mktempdir(), "decisions_report_gate.toml"), config)
    main = sandbox_global(shared_sandbox(GG_REPORT_SCRIPT), :main)
    directory = withenv(() -> Base.invokelatest(main, path; root, repository = GG_ROOT), "RESULTS_ROOT" => root)
    return basename(directory)
end

"""
    gg_evaluation(root::AbstractString, model::AbstractString; coverage::Real = 0.9, fit_run::AbstractString = "gp_fit_\$(model)_Pu", kind::AbstractString = model, output::AbstractString = "Pu", state_source::AbstractString = "full_state") -> String

A hand-made run `root/gp_evaluate_gg_<model>` of experiments/gp_evaluate.jl: its
provenance, config.toml (`[inputs] fit_run` and `state_source`) and a summary.toml whose
`regions.inside.all."coverage_0.9".median` is `coverage`; returns the run ID.
"""
function gg_evaluation(
        root::AbstractString, model::AbstractString; coverage::Real = 0.9, fit_run::AbstractString = "gp_fit_$(model)_Pu",
        kind::AbstractString = model, output::AbstractString = "Pu", state_source::AbstractString = "full_state",
    )
    id = "gp_evaluate_gg_$model"
    directory = mkpath(joinpath(root, id))
    gg_provenance(directory)
    gg_write_toml(
        joinpath(directory, "config.toml"),
        Dict{String, Any}(
            "seed" => 20261223, "inputs" => Dict{String, Any}("fit_run" => "results/$fit_run", "physics" => "", "state_source" => state_source),
        ),
    )
    spread = (median::Real) -> Dict{String, Any}("median" => median, "min" => 0.5, "max" => 0.99)
    inside = Dict{String, Any}(
        "runs" => 34, "samples" => 1000, "nlpd" => spread(-4.5), "coverage_0.5" => spread(0.6), "coverage_0.9" => spread(coverage),
        "coverage_0.95" => spread(0.93),
    )
    summary = Dict{String, Any}(
        "fit_run" => fit_run, "kind" => kind, "output" => output, "training_range" => [0.1295, 0.1527],
        "regions" => Dict{String, Any}(
            "inside" => Dict{String, Any}("all" => inside, "nominal" => merge(inside, Dict{String, Any}("coverage_0.9" => spread(0.5)))),
            "all" => Dict{String, Any}("all" => merge(inside, Dict{String, Any}("coverage_0.9" => spread(0.6)))),
        ),
    )
    gg_write_toml(joinpath(directory, "summary.toml"), summary)
    return id
end

"""
    gg_timing(root::AbstractString; models::Vector{String} = collect(GG_CANDIDATES), alphas::Vector{Float64} = GG_ALPHAS, seconds::Function = (m, a, k) -> 3.0, julia_threads::Integer = 4, blas_threads::Integer = 1, fits::AbstractDict = gg_fits(models), state_source::AbstractString = "full_state", closed_loop_sha256::AbstractString = repeat("b", 64), id::AbstractString = "gp_single_decisions_timing_gg", cache_hits::Function = (m, a, k) -> 0) -> String

A hand-made timing run `root/id` of experiments/gp_single_decisions.jl: provenance,
config.toml (purpose timing), sources.toml (`fits`, `state_source`, the closed-loop
config and `closed_loop_sha256`), hardware.toml (`julia_threads`, `blas_threads`),
decision_timing.csv with two states, per state one row per model of `models` at psi = 0
and each alpha and one of the reference, `decision_s` = `seconds(m, a, k)` (s), and
decision_timing_summary.csv with the maximum per (model, alpha) of those rows;
`cache_hits(m, a, k)` fills the cache_hits column. Returns the run ID.
"""
function gg_timing(
        root::AbstractString; models::Vector{String} = collect(GG_CANDIDATES), alphas::Vector{Float64} = GG_ALPHAS,
        seconds::Function = (m, a, k) -> 3.0, julia_threads::Integer = 4, blas_threads::Integer = 1, fits::AbstractDict = gg_fits(models),
        state_source::AbstractString = "full_state", closed_loop_sha256::AbstractString = repeat("b", 64),
        id::AbstractString = "gp_single_decisions_timing_gg", cache_hits::Function = (m, a, k) -> 0,
    )
    directory = mkpath(joinpath(root, id))
    gg_provenance(directory; state_source)
    gg_write_toml(
        joinpath(directory, "config.toml"),
        Dict{String, Any}(
            "seed" => 20261227, "purpose" => "timing", "state_source" => state_source,
            "decisions" => Dict{String, Any}("cache" => false),
            "execution" => Dict{String, Any}("julia_threads" => julia_threads, "blas_threads" => blas_threads),
        ),
    )
    gg_write_toml(
        joinpath(directory, "sources.toml"),
        Dict{String, Any}(
            "label" => GG_LABEL, "state_source" => state_source, "fits" => fits,
            "closed_loop" => "experiments/configs/closed_loop/january/closed_loop_january_r4_nominal_s1_fs.toml",
            "closed_loop_sha256" => closed_loop_sha256,
        ),
    )
    gg_write_toml(
        joinpath(directory, "hardware.toml"),
        Dict{String, Any}(
            "cpu_model" => "Apple M2 Pro", "cpu_threads" => 12, "julia_threads" => julia_threads, "blas_threads" => blas_threads,
            "warmup" => 2, "states" => 2,
        ),
    )
    margins = [("", "0.0"); [(string(a), string(0.1 * a)) for a in sort(alphas)]]
    cases = [[(m, a, psi) for m in models for (a, psi) in margins]; ("physics", "", "0.0")]
    rows = Vector{Any}[]
    for k in 1:2, (m, a, psi) in cases
        push!(rows, Any["rA", k, 1, m, a, psi, 2, seconds(m, a, k), 0.0, m == "M1" ? "none" : "predicted_outcome", 0, cache_hits(m, a, k), 8, GG_LABEL])
    end
    gg_csv(joinpath(directory, "decision_timing.csv"), GG_TIMING_COLUMNS, rows)
    summary = [
        Any[m, a, psi, 2, 0.0, 0.0, maximum(seconds(m, a, k) for k in 1:2), 0.0, 0.0, 0.0, GG_LABEL] for (m, a, psi) in cases
    ]
    gg_csv(joinpath(directory, "decision_timing_summary.csv"), GG_TIMING_SUMMARY_COLUMNS, summary)
    return id
end

"""
    gg_config(root::AbstractString, candidates::AbstractDict; change::Function = identity) -> String

A copy of the committed gate smoke config whose `[candidates]` are `candidates` (model =>
(; decisions_report, evaluation, timing) run IDs, written as `results/<run ID>`), then
`change(config)`, written into a new temporary directory; its path.
"""
function gg_config(root::AbstractString, candidates::AbstractDict; change::Function = identity)
    config = TOML.parsefile(GG_SMOKE)
    config["candidates"] = Dict{String, Any}(
        m => Dict{String, Any}(
            "decisions_report" => "results/$(c.decisions_report)", "evaluation" => "results/$(c.evaluation)",
            "timing" => "results/$(c.timing)",
        ) for (m, c) in candidates
    )
    change(config)
    return gg_write_toml(joinpath(mktempdir(), "gate_report_test.toml"), config)
end

"""
    gg_scenario(; violations::AbstractDict = Dict(), Re_omega::AbstractDict = Dict(), coverage::AbstractDict = Dict(), seconds::Function = (m, a, k) -> 3.0, B::Integer = 50, seed::Integer = 20261227, states::AbstractVector{<:Tuple} = gg_states(20, k -> isodd(k) ? "rA" : "rB"), slices::Vector{Vector{Int}} = [[1, 10], [11, 20]], reported::Function = (m, a, k) -> false, failed::Function = (k) -> false) -> NamedTuple

A results root under mktempdir() with one batch of M2, M3 and M4 (and the reference), its
report, an evaluation run per candidate and one timing run, and a gate config naming
them. At alpha 0.05, the first `violations[m]` states of model m (default 0) have realised
Pu 0.85 (a violation), the others 0.95; at the other margins Pu is 0.95 except where
`reported(m, a, k)`. Realised Re_omega of model m at alpha 0.05 in state k is
`Re_omega[m](k)` (default 0.75), and 0.8 elsewhere. The coverage median of m is
`coverage[m]` (default 0.9) and its decision times `seconds`; states where `failed(k)`
have a plant failure. Returns `(; root, config,
report, evaluations, timing, batch)`.
"""
function gg_scenario(;
        violations::AbstractDict = Dict(), Re_omega::AbstractDict = Dict(), coverage::AbstractDict = Dict(),
        seconds::Function = (m, a, k) -> 3.0, B::Integer = 50, seed::Integer = 20261227,
        states::AbstractVector{<:Tuple} = gg_states(20, k -> isodd(k) ? "rA" : "rB"), slices::Vector{Vector{Int}} = [[1, 10], [11, 20]],
        reported::Function = (m, a, k) -> false, failed::Function = (k) -> false,
    )
    root = mktempdir()
    Pu = (m::AbstractString, a::AbstractString, k::Integer) ->
    (a == "0.05" && k <= get(violations, m, 0)) || (a != "0.05" && reported(m, a, k)) ? 0.85 : 0.95
    Re = (m::AbstractString, a::AbstractString, k::Integer) -> a == "0.05" ? get(Re_omega, m, (j::Integer) -> 0.75)(k) : 0.8
    batch = gg_batch(root; states, slices, Pu, Re_omega = Re, failed)
    report = gg_report(root, [batch]; B, seed)
    evaluations = Dict(m => gg_evaluation(root, m; coverage = get(coverage, m, 0.9)) for m in GG_CANDIDATES)
    timing = gg_timing(root; seconds)
    candidates = Dict(m => (; decisions_report = report, evaluation = evaluations[m], timing) for m in GG_CANDIDATES)
    return (; root, config = gg_config(root, candidates), report, evaluations, timing, batch, candidates)
end

"""
    gg_main(config::AbstractString, root::AbstractString) -> String

The gate's `main(config; root, repository)` in its shared sandbox; its run directory.
"""
gg_main(config::AbstractString, root::AbstractString) =
    withenv(() -> Base.invokelatest(sandbox_global(shared_sandbox(GG_SCRIPT), :main), config; root, repository = GG_ROOT), "RESULTS_ROOT" => root)

"""
    gg_call(name::Symbol, args::Any...) -> Any

The function `name` of the gate script's sandbox called with `args`.
"""
gg_call(name::Symbol, args::Any...) = call_sandbox(shared_sandbox(GG_SCRIPT), name, args...)

"""
    gg_gate_runs(root::AbstractString) -> Vector{String}

The gate run directories in the results root `root`.
"""
gg_gate_runs(root::AbstractString) = filter(startswith("gp_gate_report_"), readdir(root))

"""
    gg_refusal(config::AbstractString, root::AbstractString) -> Union{Exception, Nothing}

The exception `gg_main` throws, or `nothing`; afterwards, no gate run directory may exist
in `root` (checked by the caller through `gg_gate_runs`).
"""
function gg_refusal(config::AbstractString, root::AbstractString)
    try
        gg_main(config, root)
    catch caught
        return caught
    end
    return nothing
end

"""
    gg_verdict(directory::AbstractString) -> Dict{String, Any}

The verdict.toml of a gate run.
"""
gg_verdict(directory::AbstractString) = TOML.parsefile(joinpath(directory, "verdict.toml"))

"""
    gg_gate(directory::AbstractString) -> Dict{String, Dict{String, String}}

The gate.csv rows of a gate run by model.
"""
gg_gate(directory::AbstractString) = Dict(r["model"] => r for r in gg_table(joinpath(directory, "gate.csv")))

"""
    gg_edit_toml(change::Function, path::AbstractString) -> String

Parse the TOML file at `path`, apply `change(record)` and write it back; returns `path`.
"""
function gg_edit_toml(change::Function, path::AbstractString)
    record = TOML.parsefile(path)
    change(record)
    return gg_write_toml(path, record)
end

"""
    gg_git_status() -> String

`git status --porcelain --untracked-files=all` of the repository.
"""
gg_git_status() = read(`git -C $GG_ROOT status --porcelain --untracked-files=all`, String)

"""
    gg_refused(config::AbstractString, root::AbstractString, message::AbstractString) -> Bool

Whether the gate refuses `config` in `root` with an `ArgumentError` whose message is
exactly `message`, leaving no gate run directory.
"""
function gg_refused(config::AbstractString, root::AbstractString, message::AbstractString)
    caught = gg_refusal(config, root)
    ok = caught isa ArgumentError && caught.msg == message
    ok || @info "refusal differs" expected = message got = (caught isa ArgumentError ? caught.msg : caught)
    return ok && isempty(gg_gate_runs(root))
end

"""
    gg_two_parts(; part2::NamedTuple = (;), B::Integer = 3, seed::Integer = 20261227, seed2::Integer = seed) -> NamedTuple

A results root with the two parts of the kept array (test list 13, amended 2026-12-31) on
the same 3 states in 2 runs: part 1 runs M1, M2 and a from-scratch M3, part 2 the chosen
M3 (fits `gp_fit_M3_<output>_nested`) and M4, each with the reference, each with its own
report (part 2's with bootstrap seed `seed2`); `part2` overrides keywords of part 2's `gg_batch`. Realised Re_omega at alpha 0.05:
M2 (0.75, 0.5, 0.625), part 1's M3 0.875, part 2's M3 (0.25, 0.5, 0.5), M4 0.75 with a
violation in state 1 (rate 1/3). The gate config takes M2 from part 1 and M3 and M4 from
part 2. Returns `(; root, config, part1, part2)`, the report run IDs as `part1`, `part2`.
"""
function gg_two_parts(; part2::NamedTuple = (;), B::Integer = 3, seed::Integer = 20261227, seed2::Integer = seed)
    root = mktempdir()
    states = [("rA", 1, 1), ("rA", 2, 1), ("rB", 3, 1)]
    M2, M3 = [0.75, 0.5, 0.625], [0.25, 0.5, 0.5]
    b1 = gg_batch(
        root; batch = "part1", models = ["M1", "M2", "M3"], states, slices = [[1, 3]],
        Re_omega = (m, a, k) -> a != "0.05" ? 0.8 : m == "M2" ? M2[k] : m == "M3" ? 0.875 : 0.5,
    )
    nested = merge(gg_fits(["M4"]), gg_fits(["M3"]; tag = "_nested"))
    b2 = gg_batch(
        root; batch = "part2", models = ["M3", "M4"], states, slices = [[1, 3]], fits = nested,
        Re_omega = (m, a, k) -> a != "0.05" ? 0.8 : m == "M3" ? M3[k] : 0.75,
        Pu = (m, a, k) -> (m == "M4" && a == "0.05" && k == 1) ? 0.85 : 0.95, part2...,
    )
    r1, r2 = gg_report(root, [b1]; B, seed), gg_report(root, [b2]; B, seed = seed2)
    timing = gg_timing(root; fits = merge(gg_fits(["M2", "M4"]), gg_fits(["M3"]; tag = "_nested")))
    evaluation = Dict(m => gg_evaluation(root, m; fit_run = m == "M3" ? "gp_fit_M3_Pu_nested" : "gp_fit_$(m)_Pu") for m in GG_CANDIDATES)
    reports = Dict("M2" => r1, "M3" => r2, "M4" => r2)
    config = gg_config(root, Dict(m => (; decisions_report = reports[m], evaluation = evaluation[m], timing) for m in GG_CANDIDATES))
    return (; root, config, part1 = r1, part2 = r2)
end

"""
    gg_two_parts_failed(; B::Integer = 5, seed::Integer = 20261228) -> NamedTuple

Two parts on 5 states in 3 runs (rA: states 1, 2; rB: 3, 4; rC: 5) whose plant-failed
states differ: state 2 fails in part 1 only, states 3 and 5 in part 2 only, so run rC has
no state of part 2's and none paired. Part 2 writes its states in reverse order. Realised
Re_omega at alpha 0.05: M2 (part 1) (0.75, 0.5, 0.625, 0.25, 0.875), M3 (part 2) (0.25,
0.5, 0.5, 0.125, 0.375); M4 (part 2) violates in state 1. Returns `(; root, config,
part1, part2, M2, M3)`.
"""
function gg_two_parts_failed(; B::Integer = 5, seed::Integer = 20261228)
    root = mktempdir()
    states = [("rA", 1, 1), ("rA", 2, 1), ("rB", 3, 1), ("rB", 4, 1), ("rC", 5, 1)]
    M2, M3 = [0.75, 0.5, 0.625, 0.25, 0.875], [0.25, 0.5, 0.5, 0.125, 0.375]
    b1 = gg_batch(
        root; batch = "part1", models = ["M1", "M2", "M3"], states, slices = [[1, 5]], failed = (k) -> k == 2,
        Re_omega = (m, a, k) -> a != "0.05" ? 0.8 : m == "M2" ? M2[k] : m == "M3" ? 0.875 : 0.5,
    )
    nested = merge(gg_fits(["M4"]), gg_fits(["M3"]; tag = "_nested"))
    b2 = gg_batch(
        root; batch = "part2", models = ["M3", "M4"], states, slices = [[1, 5]], fits = nested, failed = (k) -> k in (3, 5),
        row_order = reverse, Re_omega = (m, a, k) -> a != "0.05" ? 0.8 : m == "M3" ? M3[k] : 0.75,
        Pu = (m, a, k) -> (m == "M4" && a == "0.05" && k == 1) ? 0.85 : 0.95,
    )
    r1, r2 = gg_report(root, [b1]; B, seed), gg_report(root, [b2]; B, seed)
    timing = gg_timing(root; fits = merge(gg_fits(["M2", "M4"]), gg_fits(["M3"]; tag = "_nested")))
    evaluation = Dict(m => gg_evaluation(root, m; fit_run = m == "M3" ? "gp_fit_M3_Pu_nested" : "gp_fit_$(m)_Pu") for m in GG_CANDIDATES)
    reports = Dict("M2" => r1, "M3" => r2, "M4" => r2)
    config = gg_config(root, Dict(m => (; decisions_report = reports[m], evaluation = evaluation[m], timing) for m in GG_CANDIDATES))
    return (; root, config, part1 = r1, part2 = r2, M2, M3)
end
