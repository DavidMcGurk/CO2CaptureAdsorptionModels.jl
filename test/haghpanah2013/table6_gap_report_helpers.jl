# Helpers of test/haghpanah2013/table6_gap_report.jl (item 1 of
# docs/plans/mpc-official-runs-tests.md, section C): the synthetic run directories of the
# gap.csv tests, written by EB33's writer, whose values are closed forms, the report config
# that names them, and the closed forms of the expected fields. Holds no test sets.
#
# Construction (section C): each entry e of a combination has its runs at
# φ = c_e + s_e (A h + B τ + K τ²), h = L/N (m) and τ the step measure (s) at the row's P_L,
# with A = EB24_A, B = EB24_B, K = EB38_K, as EB38 does without the scale. The space study
# (N = 20, 40, 80 at 1 s) is first order and the fine time study (1, 0.5, 0.25 s at N = 80)
# capped at order 1, so the fine limit is φ_ox = c_e + s_e (A h80 - K τ_a τ_b) and the time
# error at τ_j on N = 80 is s_e (B τ_j + K τ_j² + K τ_a τ_b), with τ_a < τ_b the two finest
# steps; the estimate φ(80, 0.25 s) - e_d(80, 0.25 s) is c_e - s_e K τ_a τ_b. The tight run of
# each tolerance set differs from its T* run by s_e EB24_NOISE in each entry's column.
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using SHA: sha256
using TOML: TOML

@isdefined(eb24_tau) || include("x1_refinement_report_helpers.jl")
@isdefined(smoke_repository_files) || include("smoke_helpers.jl")

const T6G_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
const T6G_LEVEL_POINTS = TOML.parsefile(joinpath(T6G_REPOSITORY, "tools", "x1_levels.toml"))["points"]
const T6G_GRID = (20, 40, 80)
const T6G_SHARED_DT = 1.0        # s, the shared step of each combination
const T6G_FINE_DT = (0.5, 0.25)  # s, the fine set's steps below the shared one
const T6G_PLANT = (40, 1.0)      # (N, max_dt in s), the plant pair of section C's [[gap]] tables
const T6G_MARGIN = 1.0e-2        # relative margin at the band thresholds (T6-3 (c), T6-6)
const T6G_TOL = 1.0e-12          # tol_e over |reference value| (section C)
const T6G_GUARD = 1.0e3          # s_e K τ_a τ_b must be at least this many tol_e (section C)

# Section C's entries: (combination, id, f_e, case). f_e = 0.9 puts the plant pair within
# atol/3 and 1.1 outside it. The case places c_e (T6-3 (c), T6-6 (b)): for a two-sided entry
# the estimate is the reference value plus (atol + bar_finest)(1 ± margin), signed (:out_* for
# 1 + margin, "not numerical"; :in_* for 1 - margin, "within band"); for a bound entry it sits
# a margin of atol above or below value - atol (:meets, :within_upper) or value - atol - bar
# (:within_lower, :not_numerical).
const T6G_ENTRIES = [
    ("C7", "v7-energy-pl0.07bar", 0.9, :out_pos),
    ("C7", "v7-purity-min-pl0.07bar", 1.1, :meets),
    ("C7", "v7-recovery-min-pl0.07bar", 0.9, :within_upper),
    ("C7", "v11-productivity-pl0.07bar", 1.1, :in_neg),
    ("Ca", "v7-energy-pl0.02bar", 1.1, :in_pos),
    ("Ca", "v7-purity-min-pl0.02bar", 0.9, :within_lower),
    ("Ca", "v7-recovery-min-pl0.02bar", 1.1, :not_numerical),
    ("Ca", "v11-productivity-pl0.02bar", 0.9, :out_neg),
    ("Cb", "v8-energy-min", 0.9, :out_neg),
    ("Cb", "v8-productivity", 1.1, :in_pos),
    ("Cb", "v8-energy-penalty", 1.1, :out_pos),
]

# The three combinations of section C: the map point, the run prefix, the coarse steps of
# the time sequence (TT layout at 0.07 bar; the shared run alone at 0.02 bar, PG layout) and
# the tolerance set, at the 0.07 bar point (borrowed at 0.02 bar, D016). Entries that share an
# output column (v7-energy and v8-energy-min, v11 and v8 productivity) are in different
# combinations, so that each has its own scale.
const T6G_COMBINATIONS = Dict(
    "C7" => (; point = "table6_007", prefix = "g7", coarse = (4.0, 2.0), set = "FP7", set_prefix = "g7"),
    "Ca" => (; point = "table6_002", prefix = "ga", coarse = (), set = "FPa", set_prefix = "fa"),
    "Cb" => (; point = "table6_002", prefix = "gb", coarse = (), set = "FPb", set_prefix = "fb"),
)

"""
    t6g_P_L(point::AbstractString) -> Float64

P_L (Pa) of the level file's operating point `point` (tools/x1_levels.toml).
"""
t6g_P_L(point::AbstractString) = Float64(T6G_LEVEL_POINTS[point]["P_L"])

const T6G_TAU = Dict{Tuple{Int, Float64, String}, Float64}()

"""
    t6g_tau(ncells::Integer, max_dt::Real, point::AbstractString) -> Float64

The step measure (s) of one cycle at N = `ncells` and `max_dt` (s) at the Table 6 row of
`point` (`eb24_tau` at its P_L), each (N, max_dt, point) built once.
"""
t6g_tau(ncells::Integer, max_dt::Real, point::AbstractString) =
    get!(() -> eb24_tau(ncells, max_dt; table6 = true, P_L = t6g_P_L(point)), T6G_TAU, (Int(ncells), Float64(max_dt), String(point)))

"""
    t6g_unscaled(ncells::Integer, max_dt::Real, point::AbstractString) -> Float64

A h + B τ + K τ² of a run at N = `ncells` and `max_dt` (s) at `point`, in the unit of 1/s
times s and so on: the construction without c_e and s_e.
"""
function t6g_unscaled(ncells::Integer, max_dt::Real, point::AbstractString)
    τ = t6g_tau(ncells, max_dt, point)
    return EB24_A * eb24_h(ncells) + EB24_B * τ + EB38_K * τ^2
end

"""
    t6g_e_time(max_dt::Real, point::AbstractString) -> Float64

The unscaled time error B τ_j + K τ_j² + K τ_a τ_b at the step `max_dt` (s) on N = 80
against the capped fine limit (EB38 header), τ_a and τ_b the fine set's two finest steps.
"""
function t6g_e_time(max_dt::Real, point::AbstractString)
    τ = t6g_tau(80, max_dt, point)
    τa, τb = t6g_tau(80, T6G_FINE_DT[2], point), t6g_tau(80, T6G_FINE_DT[1], point)
    return EB24_B * τ + EB38_K * τ^2 + EB38_K * τa * τb
end

"""
    t6g_steps(combination::NamedTuple) -> Vector{Float64}

The time levels (s) of a section C combination, coarse to fine.
"""
t6g_steps(combination::NamedTuple) = [collect(combination.coarse); T6G_SHARED_DT; collect(T6G_FINE_DT)]

"""
    t6g_entries(reference::AbstractDict, map_rows::AbstractDict) -> Vector{NamedTuple}

Section C's entries with their reference entry (read with `load_reference`), output column
(from the map row), point, scale s_e (f_e atol/(3 b̂(40, 1 s)), b̂ the unscaled bar with the
unscaled noise EB24_NOISE) and c_e, placed by the entry's case with the nominal noise
s_e EB24_NOISE (the margins are 1e8 times larger than the round-off in the read-back noise).
"""
function t6g_entries(reference::AbstractDict, map_rows::AbstractDict)
    return map(T6G_ENTRIES) do (name, id, f, case)
        combination = T6G_COMBINATIONS[name]
        point = combination.point
        entry, row = reference[id], map_rows[id]
        b̂ = EB24_A * eb24_h(T6G_PLANT[1]) + t6g_e_time(T6G_PLANT[2], point) + EB24_NOISE
        s = f * entry.atol / (3 * b̂)
        τa, τb = t6g_tau(80, T6G_FINE_DT[2], point), t6g_tau(80, T6G_FINE_DT[1], point)
        bar_finest = s * (EB24_A * eb24_h(80) + t6g_e_time(T6G_FINE_DT[2], point)) + s * EB24_NOISE
        threshold = entry.value - entry.atol
        estimate = if case === :out_pos
            entry.value + (entry.atol + bar_finest) * (1 + T6G_MARGIN)
        elseif case === :out_neg
            entry.value - (entry.atol + bar_finest) * (1 + T6G_MARGIN)
        elseif case === :in_pos
            entry.value + (entry.atol + bar_finest) * (1 - T6G_MARGIN)
        elseif case === :in_neg
            entry.value - (entry.atol + bar_finest) * (1 - T6G_MARGIN)
        elseif case === :meets
            threshold + T6G_MARGIN * entry.atol
        elseif case === :within_upper
            threshold - T6G_MARGIN * entry.atol
        elseif case === :within_lower
            threshold - bar_finest + T6G_MARGIN * entry.atol
        else
            threshold - bar_finest - T6G_MARGIN * entry.atol
        end
        c = estimate + s * EB38_K * τa * τb
        (; combination = name, id, f, case, entry, column = row["column"], point, s, c, τa, τb)
    end
end

"""
    t6g_value(e::NamedTuple, ncells::Integer, max_dt::Real) -> Float64

φ = c_e + s_e (A h + B τ + K τ²) of entry `e` at N = `ncells` and `max_dt` (s) at its point.
"""
t6g_value(e::NamedTuple, ncells::Integer, max_dt::Real) = e.c + e.s * t6g_unscaled(ncells, max_dt, e.point)

"""
    t6g_newton(id::AbstractString, point::AbstractString, ncells::Integer, max_dt::Real, values::AbstractDict; tol::Real = 1.0e-6, converged::Bool = true, frozen::Bool = false) -> NamedTuple

A synthetic Newton run (EB33's fields) at the Table 6 row of `point`, with the column values
`values` in every cycle, a commit and a manifest hash of its own (T6-10); `frozen` gives it a
converged fallback (read at its last fallback cycle, D010).
"""
function t6g_newton(
        id::AbstractString, point::AbstractString, ncells::Integer, max_dt::Real, values::AbstractDict;
        tol::Real = 1.0e-6, converged::Bool = true, frozen::Bool = false,
    )
    return (;
        id = String(id), route = :newton, point = :table6, P_L = t6g_P_L(point), ncells, max_dt, tol, offset = 0.0, frozen,
        fallback_changes = frozen ? [1.0e-5, 1.0e-10] : Float64[], extra = Dict{String, Float64}(),
        values = Dict{String, Float64}(values), converged, commit = "commit_" * id, manifest_sha256 = bytes2hex(sha256(id)),
    )
end

"""
    t6g_values(entries::AbstractVector{<:NamedTuple}, ncells::Integer, max_dt::Real) -> Dict{String, Float64}

The column values of a run of the combination holding `entries` at N = `ncells` and
`max_dt` (s).
"""
t6g_values(entries::AbstractVector{<:NamedTuple}, ncells::Integer, max_dt::Real) =
    Dict(e.column => t6g_value(e, ncells, max_dt) for e in entries)

"""
    t6g_runs(entries::AbstractVector{<:NamedTuple}) -> Vector{NamedTuple}

Every synthetic run of the item 1 tests: section C's three combinations and their
tolerance sets, and the runs of the separate combinations: plant runs at (80, 2 s) whose
purity and recovery are written directly (T6-6 (a), T6-7), a diverging and oscillatory fine
set (T6-8 (a), (b)), an excluded finest value (T6-8 (d)), a fine level read at a converged
fallback cycle (T6-8 (c)), a plant run at (80, 2 s) read at a converged fallback cycle
(T6-8 (c), added), a diverging fine set at 0.02 bar with a fourth level (T6-8 (e)),
and a plain twin of the 0.07 bar shared run (T6-3 (d)).
"""
function t6g_runs(entries::AbstractVector{<:NamedTuple})
    runs = NamedTuple[]
    of = (name::String) -> [e for e in entries if e.combination == name]
    for (name, combination) in T6G_COMBINATIONS
        own, p, point = of(name), combination.prefix, combination.point
        for n in T6G_GRID
            push!(runs, t6g_newton("$(p)_n$n", point, n, T6G_SHARED_DT, t6g_values(own, n, T6G_SHARED_DT)))
        end
        for dt in [collect(combination.coarse); collect(T6G_FINE_DT)]
            push!(runs, t6g_newton("$(p)_t$(t6g_step_name(dt))", point, 80, dt, t6g_values(own, 80, dt)))
        end
        # The tolerance set at the 0.07 bar point: T* and its tight run, s_e EB24_NOISE apart.
        P7 = "table6_007"
        tstar = name == "C7" ? t6g_values(own, 80, T6G_SHARED_DT) :
            Dict(e.column => e.c + e.s * t6g_unscaled(80, T6G_SHARED_DT, P7) for e in own)
        tight = Dict(e.column => tstar[e.column] + e.s * EB24_NOISE for e in own)
        name == "C7" || push!(runs, t6g_newton("$(combination.set_prefix)_n80", P7, 80, T6G_SHARED_DT, tstar))
        push!(runs, t6g_newton("$(combination.set_prefix)_n80t", P7, 80, T6G_SHARED_DT, tight; tol = 1.0e-8))
    end
    seven, a = of("C7"), of("Ca")
    P7, P2 = "table6_007", "table6_002"
    column = (es::AbstractVector, id::AbstractString) -> only(e for e in es if e.id == id)
    purity, recovery = column(seven, "v7-purity-min-pl0.07bar"), column(seven, "v7-recovery-min-pl0.07bar")
    # T6-6 (a), T6-7: plant runs at (80, 2 s), purity and recovery written as value - atol (inclusive) and
    # a margin of atol below it.
    meets = merge(
        t6g_values(seven, 80, 2.0),
        Dict(e.column => e.entry.value - e.entry.atol for e in (purity, recovery)),
    )
    fails = merge(
        t6g_values(seven, 80, 2.0),
        Dict(e.column => e.entry.value - e.entry.atol - T6G_MARGIN * e.entry.atol for e in (purity, recovery)),
    )
    push!(runs, t6g_newton("g7_p2", P7, 80, 2.0, meets), t6g_newton("g7_q2", P7, 80, 2.0, fails))
    # T6-8 (c), added: g7_p2's values read at a converged fallback cycle, so that only the pairs at
    # 2 s (the plant pair's step) have an incomplete bar.
    push!(runs, t6g_newton("g7_f2", P7, 80, 2.0, meets; frozen = true))
    # T6-8 (a), (b): purity lowered at 0.25 s by twice its step from 1 to 0.5 s (diverging, as EB39's
    # tf80_025); recovery raised at 0.5 s by s_e EB39_OSC (oscillatory, as EB39's nf80_05).
    lowered = (es::AbstractVector, e::NamedTuple) ->
    t6g_value(e, 80, 0.25) - 2 * (t6g_value(e, 80, T6G_SHARED_DT) - t6g_value(e, 80, 0.5))
    push!(
        runs,
        t6g_newton("g7_d05", P7, 80, 0.5, merge(t6g_values(seven, 80, 0.5), Dict(recovery.column => t6g_value(recovery, 80, 0.5) + recovery.s * EB39_OSC))),
        t6g_newton("g7_d025", P7, 80, 0.25, merge(t6g_values(seven, 80, 0.25), Dict(purity.column => lowered(seven, purity)))),
    )
    # T6-8 (d): the finest fine level not converged (excluded, D010); T6-8 (c): the middle fine level
    # read at a converged fallback cycle (P1).
    push!(
        runs, t6g_newton("g7_x025", P7, 80, 0.25, t6g_values(seven, 80, 0.25); converged = false),
        t6g_newton("g7_k05", P7, 80, 0.5, t6g_values(seven, 80, 0.5); frozen = true),
    )
    # T6-8 (e): at 0.02 bar, purity diverging at 0.25 s, and a fourth level at 0.125 s.
    a_purity = column(a, "v7-purity-min-pl0.02bar")
    push!(
        runs,
        t6g_newton("ga_e025", P2, 80, 0.25, merge(t6g_values(a, 80, 0.25), Dict(a_purity.column => lowered(a, a_purity)))),
        t6g_newton("ga_e0125", P2, 80, 0.125, t6g_values(a, 80, 0.125)),
    )
    # T6-3 (d): a plain twin of the 0.07 bar shared run (TC_finest layout), with its values.
    push!(
        runs, (;
            id = "g7_tp80", route = :plain, point = :table6, P_L = t6g_P_L(P7), ncells = 80, max_dt = T6G_SHARED_DT,
            tol = 1.0e-6, cycles = 8, offset = 0.0, errors = EB38_T6_ERRORS, extra = Dict{String, Float64}(),
            cut_cycle = 0, values = t6g_values(seven, 80, T6G_SHARED_DT), commit = "commit_g7_tp80",
            manifest_sha256 = bytes2hex(sha256("g7_tp80")),
        ),
    )
    return runs
end

"""
    t6g_step_name(max_dt::Real) -> String

The run-name suffix of a step (s): 4 for 4 s, 05 for 0.5 s, 025 for 0.25 s, 0125 for 0.125 s.
"""
t6g_step_name(max_dt::Real) = isinteger(max_dt) ? string(Int(max_dt)) : replace(string(max_dt), "." => "")

"""
    t6g_pairs(combination::NamedTuple) -> Vector{Tuple{Int, Float64}}

The pairs (N, max_dt in s) of a section C combination, ordered by N/max_dt, then N (EB38's
`smallest`; `one_third_check`'s order in targets.csv).
"""
t6g_pairs(combination::NamedTuple) = sort([(n, dt) for n in T6G_GRID for dt in t6g_steps(combination)]; by = x -> (x[1] / x[2], x[1]))

"""
    t6g_bar(e::NamedTuple, ncells::Integer, max_dt::Real, noise::Real) -> Float64

The closed-form bar of entry `e` at the pair (N, max_dt in s): s_e (A h + e_time(τ(80, max_dt)))
plus the solver floor `noise` (EB38 :295-296), in the entry's unit.
"""
t6g_bar(e::NamedTuple, ncells::Integer, max_dt::Real, noise::Real) =
    e.s * (EB24_A * eb24_h(ncells) + t6g_e_time(max_dt, e.point)) + noise

"""
    t6g_smallest(e::NamedTuple, noise::Real) -> Tuple{String, String}

`smallest_pair` and `smallest_pair_met` of entry `e` from the closed-form bars over its
combination's pairs in order: the first pair with a bar at most atol/3, or the last pair.
"""
function t6g_smallest(e::NamedTuple, noise::Real)
    pairs = t6g_pairs(T6G_COMBINATIONS[e.combination])
    k = findfirst(x -> t6g_bar(e, x..., noise) <= e.entry.atol / 3, pairs)
    chosen = k === nothing ? last(pairs) : pairs[k]
    return ("($(chosen[1]); $(chosen[2]) s)", string(k !== nothing))
end

"""
    t6g_check_fixture(entries::AbstractVector{<:NamedTuple}) -> Nothing

The assertions section C makes before the report runs: for every entry, the first pair in
the order fails atol/3 and some pair meets it (so `smallest_pair` is neither the first pair
nor the fallback), and s_e K τ_a τ_b ≥ 1e3 tol_e; at each row one entry has f_e = 0.9 and one
1.1. An `ErrorException` names the entry otherwise.
"""
function t6g_check_fixture(entries::AbstractVector{<:NamedTuple})
    for e in entries
        noise = e.s * EB24_NOISE
        pairs = t6g_pairs(T6G_COMBINATIONS[e.combination])
        bars = [t6g_bar(e, x..., noise) for x in pairs]
        first(bars) > e.entry.atol / 3 || error("$(e.id): the first pair $(first(pairs)) meets atol/3")
        any(<=(e.entry.atol / 3), bars) || error("$(e.id): no pair meets atol/3")
        tol = T6G_TOL * abs(e.entry.value)
        e.s * EB38_K * e.τa * e.τb >= T6G_GUARD * tol || error("$(e.id): s_e K τ_a τ_b is below $(T6G_GUARD) tol_e")
    end
    for point in ("table6_002", "table6_007")
        fs = Set(e.f for e in entries if e.point == point)
        fs == Set([0.9, 1.1]) || error("at $point the scales are $(collect(fs)), not both 0.9 and 1.1")
    end
    return nothing
end

"""
    t6g_sequence(name::AbstractString, variable::AbstractString, runs::AbstractVector, set::AbstractString) -> Dict{String, Any}

A `[[sequences]]` table.
"""
t6g_sequence(name::AbstractString, variable::AbstractString, runs::AbstractVector, set::AbstractString) =
    Dict{String, Any}("name" => name, "variable" => variable, "runs" => String.(runs), "noise_set" => set)

"""
    t6g_gap(point::AbstractString, combined::AbstractString, plant::Tuple, entries::AbstractVector; beside::AbstractVector = [], reported_beside::AbstractVector = []) -> Dict{String, Any}

A `[[gap]]` table with the plant pair `plant` = (N, max_dt in s).
"""
function t6g_gap(
        point::AbstractString, combined::AbstractString, plant::Tuple, entries::AbstractVector;
        beside::AbstractVector = Any[], reported_beside::AbstractVector = Any[],
    )
    table = Dict{String, Any}(
        "point" => point, "combined" => combined, "plant_ncells" => plant[1], "plant_max_dt" => plant[2],
        "entries" => String.(entries),
    )
    isempty(beside) || (table["beside"] = [Dict{String, Any}("entry" => entry, "ids" => String.(ids)) for (entry, ids) in beside])
    isempty(reported_beside) || (table["reported_beside"] = String.(reported_beside))
    return table
end

"""
    t6g_ward(quantity::AbstractString, row::AbstractString) -> Vector{String}

The blue and orange ward2022 ids of a V1 (`v1-productivity`) or V2 (`v2-energy`) bar at the
row suffix `row` (e.g. `pl0.02bar`).
"""
t6g_ward(quantity::AbstractString, row::AbstractString) = ["$quantity-blue-$row", "$quantity-orange-$row"]

"""
    t6g_config(map_path::AbstractString) -> Dict{String, Any}

The report config of the item 1 tests (the T6-5 layout, with section C's 0.02 bar row split
over two combinations): the sequences, tolerance sets and twin of `t6g_runs`, and one
`[[gap]]` table per combination.
"""
function t6g_config(map_path::AbstractString)
    seq, n_seq = (name, runs, set) -> t6g_sequence(name, "max_dt", runs, set), (name, runs, set) -> t6g_sequence(name, "ncells", runs, set)
    grid = (p::String) -> ["$(p)_n$n" for n in T6G_GRID]
    sequences = [
        n_seq("TN7", grid("g7"), "FP7"), seq("TT7", ["g7_t4", "g7_t2", "g7_n80"], "FP7"),
        seq("TTF7", ["g7_n80", "g7_t05", "g7_t025"], "FP7"),
        n_seq("TNa", grid("ga"), "FPa"), seq("TTa", ["ga_n80"], "FPa"), seq("TTFa", ["ga_n80", "ga_t05", "ga_t025"], "FPa"),
        n_seq("TNb", grid("gb"), "FPb"), seq("TTb", ["gb_n80"], "FPb"), seq("TTFb", ["gb_n80", "gb_t05", "gb_t025"], "FPb"),
        # T6-6 (a), T6-7: the plant runs at (80, 2 s) in place of g7_t2.
        seq("TTp", ["g7_t4", "g7_p2", "g7_n80"], "FP7"), seq("TTq", ["g7_t4", "g7_q2", "g7_n80"], "FP7"),
        # T6-8 (c), added: the plant run at (80, 2 s) read at a converged fallback cycle.
        seq("TTf", ["g7_t4", "g7_f2", "g7_n80"], "FP7"),
        # T6-8 (a)-(d): TT7's runs with another fine set each.
        seq("TTd", ["g7_t4", "g7_t2", "g7_n80"], "FP7"), seq("TTFd", ["g7_n80", "g7_d05", "g7_d025"], "FP7"),
        seq("TTx", ["g7_t4", "g7_t2", "g7_n80"], "FP7"), seq("TTFx", ["g7_n80", "g7_t05", "g7_x025"], "FP7"),
        seq("TTk", ["g7_t4", "g7_t2", "g7_n80"], "FP7"), seq("TTFk", ["g7_n80", "g7_k05", "g7_t025"], "FP7"),
        # T6-8 (e): at 0.02 bar, a diverging fine set and the four-level sequence reported beside it (Q2 (b)).
        seq("TTe", ["ga_n80"], "FPa"), seq("TTFe", ["ga_n80", "ga_t05", "ga_e025"], "FPa"),
        seq("TT4e", ["ga_n80", "ga_t05", "ga_e025", "ga_e0125"], "FPa"),
    ]
    combined = [
        Dict{String, Any}("name" => name, "space" => space, "time" => time, "time_fine" => fine) for (name, space, time, fine) in (
                ("C7", "TN7", "TT7", "TTF7"), ("Ca", "TNa", "TTa", "TTFa"), ("Cb", "TNb", "TTb", "TTFb"),
                ("C7p", "TN7", "TTp", "TTF7"), ("C7q", "TN7", "TTq", "TTF7"), ("C7d", "TN7", "TTd", "TTFd"),
                ("C7x", "TN7", "TTx", "TTFx"), ("C7k", "TN7", "TTk", "TTFk"), ("C7f", "TN7", "TTf", "TTF7"), ("Cae", "TNa", "TTe", "TTFe"),
            )
    ]
    P7, P2 = "table6_007", "table6_002"
    purity7, recovery7, energy7 = "v7-purity-min-pl0.07bar", "v7-recovery-min-pl0.07bar", "v7-energy-pl0.07bar"
    entries = (name::String) -> [id for (c, id, _, _) in T6G_ENTRIES if c == name]
    gap = [
        t6g_gap(
            P7, "C7", T6G_PLANT, entries("C7");
            beside = [("v11-productivity-pl0.07bar", t6g_ward("v1-productivity", "pl0.07bar")), (energy7, t6g_ward("v2-energy", "pl0.07bar"))],
        ),
        t6g_gap(
            P2, "Ca", T6G_PLANT, entries("Ca");
            beside = [("v11-productivity-pl0.02bar", t6g_ward("v1-productivity", "pl0.02bar")), ("v7-energy-pl0.02bar", t6g_ward("v2-energy", "pl0.02bar"))],
        ),
        t6g_gap(
            P2, "Cb", T6G_PLANT, entries("Cb");
            beside = [("v8-productivity", t6g_ward("v1-productivity", "pl0.02bar")), ("v8-energy-min", t6g_ward("v2-energy", "pl0.02bar"))],
        ),
        t6g_gap(P7, "C7p", (80, 2.0), [purity7, recovery7]),
        t6g_gap(P7, "C7q", (80, 2.0), [purity7, recovery7]),
        t6g_gap(P7, "C7d", T6G_PLANT, [purity7, recovery7]),
        t6g_gap(P7, "C7x", T6G_PLANT, [energy7, purity7]),
        t6g_gap(P7, "C7k", T6G_PLANT, [purity7, recovery7, energy7]),
        t6g_gap(P7, "C7f", (80, 2.0), [purity7, recovery7]),
        t6g_gap(P2, "Cae", T6G_PLANT, ["v7-purity-min-pl0.02bar", "v7-recovery-min-pl0.02bar"]; reported_beside = ["TT4e"]),
    ]
    return Dict{String, Any}(
        "seed" => 1,
        "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => 1),
        "inputs" => Dict(
            "observable_map" => map_path, "reference_file" => joinpath(T6G_REPOSITORY, "test", "reference", "haghpanah2013.toml"),
            "beside_reference_file" => joinpath("test", "reference", "ward2022.toml"),
        ),
        "sequences" => sequences,
        "newton_plain" => [Dict("name" => "TC_finest", "newton" => "g7_n80", "plain" => "g7_tp80")],
        "tolerance_sets" => [
            Dict("name" => "FP7", "runs" => ["g7_n80", "g7_n80t"]), Dict("name" => "FPa", "runs" => ["fa_n80", "fa_n80t"]),
            Dict("name" => "FPb", "runs" => ["fb_n80", "fb_n80t"]),
        ],
        "noise_floor" => Dict("last_cycles" => 3),
        "peclet" => EB33_PECLET,
        "refinement" => Dict("formal_order" => 1.0, "flag_factor" => 10.0),
        "combined" => combined,
        "gap" => gap,
    )
end

"""
    t6g_map(path::AbstractString) -> Dict{String, Dict{String, Any}}

Write the observable map of the item 1 tests to `path`: the committed map's rows of
section C's entries, with its `startup_tau`; return the rows by id.
"""
function t6g_map(path::AbstractString)
    full = TOML.parsefile(joinpath(T6G_REPOSITORY, "tools", "x1_observables.toml"))
    ids = [id for (_, id, _, _) in T6G_ENTRIES]
    rows = [row for row in full["observables"] if row["id"] in ids]
    open(io -> TOML.print(io, Dict("observables" => rows, "front_widths" => Any[], "not_covered" => Any[], "startup_tau" => full["startup_tau"])), path, "w")
    return Dict(row["id"] => row for row in rows)
end

# ---- T6-5: the committed report config and the tracked files it is checked against (no results/).

const T6R_CONFIG = joinpath(T6G_REPOSITORY, "experiments", "configs", "table6_report.toml")
const T6R_SNAPSHOT = joinpath(T6G_REPOSITORY, "tools", "table6_report_inputs.toml")
const T6R_X1 = joinpath(T6G_REPOSITORY, "experiments", "configs", "x1_report.toml")
const T6R_LAUNCH = joinpath(T6G_REPOSITORY, "tools", "mpc_training_design_launch.toml")
const T6R_LEVELS = joinpath(T6G_REPOSITORY, "tools", "x1_levels.toml")
# The entries that carry X1's runs at 0.07 bar (Q1 (i) (c)), by table.
const T6R_X1_ENTRIES = (("sequences", "TN"), ("sequences", "TT"), ("sequences", "TTF"), ("tolerance_sets", "FP_newton_table6"))
# The run-carrying entries of table6_report.toml (plan Sec. 6.1; D016; Q2 (a)).
const T6R_RUN_ENTRIES = (
    T6R_X1_ENTRIES..., ("sequences", "TN_pl0.02bar"), ("sequences", "TT_pl0.02bar"), ("sequences", "TTF_pl0.02bar"),
)

"""
    t6r_inputs() -> NamedTuple

The tracked files T6-5 reads, parsed: the committed `table6_report.toml`, its snapshot
`tools/table6_report_inputs.toml`, `x1_report.toml`, the level file and the launch design.
"""
function t6r_inputs()
    return (;
        config = TOML.parsefile(T6R_CONFIG), snapshot = TOML.parsefile(T6R_SNAPSHOT), x1 = TOML.parsefile(T6R_X1),
        levels = TOML.parsefile(T6R_LEVELS), launch = TOML.parsefile(T6R_LAUNCH),
    )
end

"""
    t6r_entry(config::AbstractDict, kind::AbstractString, name::AbstractString) -> Dict{String, Any}

The one table named `name` in the array of tables `kind` of a parsed report config.
"""
t6r_entry(config::AbstractDict, kind::AbstractString, name::AbstractString) =
    only(table for table in get(config, kind, Any[]) if table["name"] == name)

"""
    t6r_rows(snapshot::AbstractDict, name::AbstractString) -> Vector{Dict{String, Any}}

The snapshot's `[[runs]]` rows of the entry `name`, in position order.
"""
t6r_rows(snapshot::AbstractDict, name::AbstractString) =
    sort!([row for row in snapshot["runs"] if row["entry"] == name]; by = row -> row["position"])

"""
    t6r_without(table::AbstractDict, removed::AbstractVector{<:Pair}) -> Dict{String, Any}

A copy of the parsed `table` without the entries `subtable => key` in `removed`.
"""
function t6r_without(table::AbstractDict, removed::AbstractVector{<:Pair})
    copy_ = deepcopy(Dict{String, Any}(table))
    for (subtable, key) in removed
        delete!(copy_[subtable], key)
    end
    return copy_
end

"""
    t6r_config_of(row::AbstractDict) -> Dict{String, Any}

The committed run config at the snapshot row's `config` path, parsed.
"""
t6r_config_of(row::AbstractDict) = TOML.parsefile(joinpath(T6G_REPOSITORY, row["config"]))
