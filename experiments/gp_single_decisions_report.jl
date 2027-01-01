# Report of the single decisions of the PSE Gaussian processes (docs/plans/pse-gaussian-processes.md,
# Sec. 8; test list 6, Sec. 11.6, SD10, SD11, SD14; question 11): pools the member runs of
# experiments/gp_single_decisions.jl named by the batches of its config, separately per
# state source, and writes per state source the realised violation rates
# (rates_<state_source>.csv) and the recovery given up with the absolute realised Re_omega
# (recovery_<state_source>.csv), each with a run-level bootstrap interval from one set of
# `run_resamples` draws. Loads no simulation code. Every row is labelled "perfect state
# information".
#
#     julia --project experiments/gp_single_decisions_report.jl experiments/configs/gp/decisions_report_<name>.toml
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using StableRNGs: StableRNG
using TOML: TOML
# Base.include: the tests include this script into a bare Module(), which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "report_inputs.jl"))

const REPORT_TOP = ("seed", "inputs", "bootstrap")
const REPORT_INPUTS = ("batches",)
const REPORT_BOOTSTRAP = ("B",)
const REPORT_LABEL = "perfect state information"
const REPORT_MODELS = ("M1", "M2", "M3", "M4")
const REPORT_REFERENCE = "physics"

"""
    RATES_HEADER, RECOVERY_HEADER -> Vector{String}

The columns of rates_<state_source>.csv (per model and margin, the reference at psi = 0
included: states, violations, infeasible-mode and no-plan decisions, plant-failed states,
the rate and its interval, 1) and recovery_<state_source>.csv (per quantity, model and
margin: the mean, its interval and the median, 1, over the states).
"""
const RATES_HEADER = [
    "model", "alpha", "psi", "states", "violations", "n_infeasible", "n_no_plan", "n_plant_failed", "rate", "lower", "upper",
    "B", "seed", "state_source", "label",
]
const RECOVERY_HEADER = [
    "quantity", "model", "alpha", "psi", "mean", "lower", "upper", "median", "states", "B", "seed", "state_source", "label",
]

"""
    report_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}}) -> AbstractDict

The table `[name]` of `config` with exactly `entries`; an `ArgumentError` naming the table
and entries otherwise.
"""
function report_table(config::AbstractDict, name::AbstractString, entries::Tuple{Vararg{AbstractString}})
    table = get(config, name, nothing)
    table isa AbstractDict || throw(ArgumentError("config: no [$name] table"))
    unknown = sort!([String(k) for k in keys(table) if !(k in entries)])
    isempty(unknown) || throw(ArgumentError("config [$name]: unknown entries $(unknown)"))
    absent = [e for e in entries if !haskey(table, e)]
    isempty(absent) || throw(ArgumentError("config [$name]: missing entries $(absent)"))
    return table
end

"""
    report_settings(config::AbstractDict) -> NamedTuple

The checked config: `seed` (of the bootstrap), `batches` (batch IDs in the results root,
distinct, at least one) and `B` (bootstrap resamples, at least 1). `ArgumentError` naming
the entry for an unknown or missing entry, no seed or `B < 1`. Test list 6, SD1.
"""
function report_settings(config::AbstractDict)
    unknown = sort!([String(k) for k in keys(config) if !(k in REPORT_TOP)])
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(unknown)"))
    seed = CO2CaptureAdsorptionModels.config_seed(config)
    inputs = report_table(config, "inputs", REPORT_INPUTS)
    batches = inputs["batches"]
    (batches isa AbstractVector && !isempty(batches) && all(b -> b isa AbstractString, batches) && allunique(batches)) ||
        throw(ArgumentError("config [inputs]: batches must be a non-empty list of distinct batch IDs, got $(repr(batches))"))
    B = report_table(config, "bootstrap", REPORT_BOOTSTRAP)["B"]
    (B isa Integer && !(B isa Bool) && B >= 1) || throw(ArgumentError("config [bootstrap]: B must be an integer >= 1, got $(repr(B))"))
    return (; seed, batches = String.(batches), B = Int(B))
end

"""
    member_runs(settings::NamedTuple, root::AbstractString) -> Vector{NamedTuple}

The member runs of the config's batches under the results root `root`, in batch and
member order: per member its `run_id`, `directory`, checked `provenance` (`batch_run`: it
finished, its label and recorded fields match the batch), `config` (config.toml),
`sources` (sources.toml) and `rows` (decisions.csv, complete). `ArgumentError` naming the
member for a run whose decisions.csv rows carry a state_source other than its sources'.
"""
function member_runs(settings::NamedTuple, root::AbstractString)
    members = NamedTuple[]
    for id in settings.batches
        batch = load_batch(root, id)
        for member in batch.members
            run = batch_run(root, batch, member["label"])
            config = TOML.parsefile(joinpath(run.directory, "config.toml"))
            sources = TOML.parsefile(joinpath(run.directory, "sources.toml"))
            rows = read_table(joinpath(run.directory, "decisions.csv"); complete = true)
            bad = findfirst(r -> r["state_source"] != sources["state_source"], rows)
            bad === nothing || throw(
                ArgumentError("member run $(run.run_id): a decisions.csv row has state_source $(rows[bad]["state_source"]), its sources.toml says $(sources["state_source"])"),
            )
            push!(members, (; run.run_id, run.directory, run.provenance, config, sources, rows))
        end
    end
    return members
end

"""
    without_slice(config::AbstractDict) -> Dict{String, Any}

A copy of a member's config without `[inputs] slice`, the one entry members of a pool may
differ in.
"""
function without_slice(config::AbstractDict)
    copied = deepcopy(Dict{String, Any}(config))
    delete!(copied["inputs"], "slice")
    return copied
end

"""
    pool_members(members::AbstractVector{<:NamedTuple}) -> Dict{String, NamedTuple}

The members grouped by state source, each group pooled: `(; state_source, members, rows,
Pu_min, models, alphas)` with the members sorted by their slice's first row and their rows
in that order. Within a group the members must share their commit, states file SHA-256
and row count (`states_rows`), fit run IDs, closed-loop config and its SHA-256, Pu_min and
omega, and their configs without the slice; their slices must be disjoint and cover the
states file from row 1 to its last row without a gap; each
state must have all its rows, one per GP model of the config and margin (psi = 0 and each
alpha) and the reference at psi = 0. `ArgumentError` naming the field, the members or the
state otherwise. Test list 6, SD11, SD14.
"""
function pool_members(members::AbstractVector{<:NamedTuple})
    pools = Dict{String, NamedTuple}()
    for source in sort!(unique(m.sources["state_source"] for m in members))
        group = sort(filter(m -> m.sources["state_source"] == source, members); by = m -> m.sources["slice"][1])
        reference = first(group)
        for m in group[2:end]
            checks = (
                ("commit", get(m.provenance, "commit", nothing), get(reference.provenance, "commit", nothing)),
                ("states_sha256", m.sources["states_sha256"], reference.sources["states_sha256"]),
                ("states_rows", m.sources["states_rows"], reference.sources["states_rows"]),
                ("fits", m.sources["fits"], reference.sources["fits"]),
                ("closed_loop", m.sources["closed_loop"], reference.sources["closed_loop"]),
                ("closed_loop_sha256", m.sources["closed_loop_sha256"], reference.sources["closed_loop_sha256"]),
                ("Pu_min", m.sources["Pu_min"], reference.sources["Pu_min"]),
                ("omega", m.sources["omega"], reference.sources["omega"]),
                ("config without [inputs] slice", without_slice(m.config), without_slice(reference.config)),
            )
            for (name, a, b) in checks
                isequal(a, b) || throw(
                    ArgumentError("members $(reference.run_id) and $(m.run_id) ($source) differ in their $name: $(repr(b)) and $(repr(a))"),
                )
            end
        end
        for (a, b) in zip(group[1:(end - 1)], group[2:end])
            first_b, last_a = b.sources["slice"][1], a.sources["slice"][2]
            first_b <= last_a && throw(ArgumentError("members $(a.run_id) and $(b.run_id) ($source) overlap: slices $(a.sources["slice"]) and $(b.sources["slice"])"))
            first_b == last_a + 1 || throw(
                ArgumentError("members $(a.run_id) and $(b.run_id) ($source): states $(last_a + 1) to $(first_b - 1) of the states file are missing between slices $(a.sources["slice"]) and $(b.sources["slice"])"),
            )
        end
        first_slice, last_slice, n_rows = first(group).sources["slice"], last(group).sources["slice"], reference.sources["states_rows"]
        first_slice[1] == 1 || throw(
            ArgumentError("members ($source): states 1 to $(first_slice[1] - 1) of the states file are missing before the first slice $(first_slice)"),
        )
        last_slice[2] <= n_rows ||
            throw(ArgumentError("members ($source): the last slice $(last_slice) ends past the states file's $n_rows rows"))
        last_slice[2] == n_rows || throw(
            ArgumentError("members ($source): states $(last_slice[2] + 1) to $n_rows of the states file ($n_rows rows) are missing after the last slice $(last_slice)"),
        )
        models = [m for m in REPORT_MODELS if haskey(reference.config["fits"], m)]
        alphas = sort(Float64.(reference.config["margins"]["alphas"]))
        rows = reduce(vcat, (m.rows for m in group))
        expected = [[(m, a) for m in models for a in ["", string.(alphas)...]]; (REPORT_REFERENCE, "")]
        for key in unique(state_key.(rows))
            have = [(r["model"], r["alpha"]) for r in rows if state_key(r) == key]
            for (m, a) in expected
                count(==((m, a)), have) == 1 || throw(
                    ArgumentError("state run $(key[1]), cycle $(key[2]), point $(key[3]) ($source): $(count(==((m, a)), have)) rows for model $m alpha $(isempty(a) ? "none (psi = 0)" : a), not 1"),
                )
            end
            length(have) == length(expected) ||
                throw(ArgumentError("state run $(key[1]), cycle $(key[2]), point $(key[3]) ($source): rows other than its models and margins"))
        end
        pools[source] = (; state_source = source, members = group, rows, Pu_min = Float64(reference.sources["Pu_min"]), models, alphas)
    end
    return pools
end

"""
    state_key(row::AbstractDict) -> Tuple{String, String, String}

The (run_id, cycle, point) of a decisions.csv row.
"""
state_key(row::AbstractDict) = (row["run_id"], row["cycle"], row["point"])

"""
    state_table(rows::AbstractVector{<:AbstractDict}) -> NamedTuple

The pooled rows by state: `states`, the state keys in row order; `runs`, the run IDs
sorted; `rows`, state => (model, alpha) => row; `failed`, the states with a plant failure
in any of their cycles (a non-empty plant_failure), which every rate and recovery leaves
out.
"""
function state_table(rows::AbstractVector{<:AbstractDict})
    states = unique(state_key.(rows))
    by_state = Dict(k => Dict{Tuple{String, String}, Dict{String, String}}() for k in states)
    for r in rows
        by_state[state_key(r)][(r["model"], r["alpha"])] = r
    end
    failed = Set(k for k in states if any(r -> !isempty(r["plant_failure"]), values(by_state[k])))
    return (; states, runs = sort!(unique(k[1] for k in states)), rows = by_state, failed)
end

"""
    per_run(table::NamedTuple, value::Function) -> Vector{Vector}

For each run of `table` in sorted order, `value(state)` of each of its states that is not
plant-failed, in row order.
"""
per_run(table::NamedTuple, value::Function) =
    [[value(k) for k in table.states if k[1] == run && !(k in table.failed)] for run in table.runs]

"""
    margin_keys(pool::NamedTuple) -> Vector{Tuple{String, String}}

The (model, alpha) of the rows of a state in output order: each GP model at psi = 0 ("")
and each alpha in increasing order, then the reference at psi = 0.
"""
margin_keys(pool::NamedTuple) = [[(m, a) for m in pool.models for a in ["", string.(pool.alphas)...]]; (REPORT_REFERENCE, "")]

"""
    rate_rows(table::NamedTuple, pool::NamedTuple, B::Integer, seed::Integer) -> Vector{Vector{Any}}

The rows of rates.csv: per (model, alpha) of `margin_keys`, over the states that are not
plant-failed, the states, the violations (realised Pu < Pu_min, infeasible-mode and no-plan
decisions included), the infeasible-mode and no-plan decisions, the plant-failed states
and `run_bootstrap` of the per-run violation and state counts (runs sorted) with `B` and
`StableRNG(seed)`. `ArgumentError` if a resample draws only runs whose states are all
plant-failed (its rate would be 0/0), as `recovery_rows` refuses its mean. Plan :82, Sec.
8; test list 6, SD10.
"""
function rate_rows(table::NamedTuple, pool::NamedTuple, B::Integer, seed::Integer)
    return map(margin_keys(pool)) do key
        row = (k::Tuple) -> table.rows[k][key]
        violated = per_run(table, k -> parse(Float64, row(k)["Pu_realised"]) < pool.Pu_min)
        v, n = [count(x) for x in violated], [length(x) for x in violated]
        kept = [k for k in table.states if !(k in table.failed)]
        # run_bootstrap's own draws: a resample of runs with no state left would give 0/0.
        draws = run_resamples(length(n), B, StableRNG(seed))
        empty = findfirst(b -> sum(view(n, view(draws, :, b))) == 0, 1:B)
        empty === nothing || throw(
            ArgumentError("model $(key[1]) alpha $(isempty(key[2]) ? "none (psi = 0)" : key[2]): resample $empty draws only runs whose states are all plant-failed; no violation rate"),
        )
        interval = run_bootstrap(v, n, B, StableRNG(seed))
        psi = row(first(table.states))["psi"]
        Any[
            key[1], key[2], psi, sum(n), sum(v), count(k -> row(k)["infeasible"] == "true", kept),
            count(k -> row(k)["no_plan"] == "true", kept), length(table.failed), interval.rate, interval.lower, interval.upper,
            B, seed, pool.state_source, REPORT_LABEL,
        ]
    end
end

"""
    resampled_means(values::AbstractVector{<:AbstractVector}, draws::AbstractMatrix{<:Integer}, what::AbstractString) -> Vector{Float64}

For each resample b (column b of `draws`, the run indices of `run_resamples`), the mean
over the states of the drawn runs of `values` (one vector per run, runs in the order the
draws index), each drawn run's states counted once per draw. `ArgumentError` naming `what`
if a resample draws only runs without values (all their states plant-failed). Plan Sec. 8;
test list 6, SD11; test list 21.
"""
function resampled_means(values::AbstractVector{<:AbstractVector}, draws::AbstractMatrix{<:Integer}, what::AbstractString)
    return map(1:size(draws, 2)) do b
        v = reduce(vcat, values[draws[:, b]])
        isempty(v) && throw(ArgumentError("resample $b draws only runs whose states are all plant-failed; no mean $what"))
        sum(v) / length(v)
    end
end

"""
    recovery_rows(table::NamedTuple, pool::NamedTuple, B::Integer, seed::Integer) -> Vector{Vector{Any}}

The rows of recovery.csv, GP models only: per (model, alpha), the recovery given up of each
state that is not plant-failed, realised Re_omega at psi = 0 minus at psi_alpha (1), with
its mean over the states (the headline), median, and the 2.5 % and 97.5 %
`empirical_quantile`s of the mean over the states of the drawn runs on the
`run_resamples(n_runs, B, StableRNG(seed))` draws, those of the rates; then per (model,
margin), psi = 0 included, the mean and median of the absolute realised Re_omega. Plan
:230, question 8 (a); test list 6, SD11.
"""
function recovery_rows(table::NamedTuple, pool::NamedTuple, B::Integer, seed::Integer)
    realised = (k::Tuple, m::AbstractString, a::AbstractString) -> parse(Float64, table.rows[k][(m, a)]["Re_omega_realised"])
    psi_of = (m::AbstractString, a::AbstractString) -> table.rows[first(table.states)][(m, a)]["psi"]
    draws = run_resamples(length(table.runs), B, StableRNG(seed))
    rows = Vector{Any}[]
    for m in pool.models, a in string.(pool.alphas)
        values = per_run(table, k -> realised(k, m, "") - realised(k, m, a))
        all_values = reduce(vcat, values)
        means = resampled_means(values, draws, "recovery")
        push!(
            rows, Any[
                "recovery", m, a, psi_of(m, a), sum(all_values) / length(all_values), empirical_quantile(means, 0.025),
                empirical_quantile(means, 0.975), run_spread(all_values).median, length(all_values), B, seed, pool.state_source,
                REPORT_LABEL,
            ],
        )
    end
    for m in pool.models, a in ["", string.(pool.alphas)...]
        all_values = reduce(vcat, per_run(table, k -> realised(k, m, a)))
        push!(
            rows, Any[
                "Re_omega", m, a, psi_of(m, a), sum(all_values) / length(all_values), "", "", run_spread(all_values).median,
                length(all_values), B, seed, pool.state_source, REPORT_LABEL,
            ],
        )
    end
    return rows
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Pool the member runs of the config's batches in `root` (`member_runs`, `pool_members`)
and write, per state source, rates_<state_source>.csv and recovery_<state_source>.csv
into a new run directory, with inputs.toml naming the batches, the member runs, B and the
seed. Every input is read and checked before the run directory is made. Returns the run
directory.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    settings = report_settings(TOML.parsefile(config_path))
    members = member_runs(settings, root)
    pools = pool_members(members)
    tables = Dict(s => state_table(p.rows) for (s, p) in pools)
    for (s, t) in tables
        length(t.failed) < length(t.states) || throw(ArgumentError("state source $s: every state is plant-failed"))
    end
    outputs = Dict(s => (rate_rows(tables[s], p, settings.B, settings.seed), recovery_rows(tables[s], p, settings.B, settings.seed)) for (s, p) in pools)
    run = start_run("gp_single_decisions_report", config_path; root, repository)
    for s in sort!(collect(keys(pools)))
        rates, recovery = outputs[s]
        write_output(run, "rates_$s.csv", csv_text(RATES_HEADER, rates))
        write_output(run, "recovery_$s.csv", csv_text(RECOVERY_HEADER, recovery))
    end
    entries = Dict{String, Any}(
        "batches" => settings.batches, "member_runs" => [m.run_id for m in members], "B" => settings.B, "seed" => settings.seed,
    )
    write_output(run, "inputs.toml", inputs_text(repository, String[]; entries))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/gp_single_decisions_report.jl <config.toml>")
    main(only(ARGS))
end
