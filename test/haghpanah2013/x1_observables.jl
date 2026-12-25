# Tests EB9-EB13 and EB30 of docs/plans/haghpanah2013-reproduction-x1-error-budget.md
# (Sec. 4, extraction group, approved 2026-12-04): the observables X1 reads from the run
# outputs (W6, src/haghpanah2013/extractors.jl), the observable map tools/x1_observables.toml
# checked against the reference file, the D001 cycle of a plain run, and the step-pattern
# helpers of the Newton route (experiments/common/haghpanah2013.jl). Everything runs on
# synthetic data with closed-form answers; nothing is simulated or written, and the
# reference file is only read.
using CO2CaptureAdsorptionModels: CO2CaptureAdsorptionModels
using ForwardDiff: ForwardDiff
using StableRNGs: StableRNG
using TOML: TOML

@isdefined(call_sandbox) || include("../sandbox.jl")

"""
    x1_common_sandbox() -> Module

A fresh module with `experiments/common/haghpanah2013.jl` included.
"""
function x1_common_sandbox()
    sandbox = Module(gensym(:x1_common))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "common", "haghpanah2013.jl"))
    return sandbox
end

"""
    piecewise_linear(knots_t::AbstractVector{<:Real}, knots_y::AbstractVector{<:Real}, t::Real) -> Real

The piecewise-linear function through the points (`knots_t`, `knots_y`) at `t`, for
building synthetic test data. `t` must lie within the knots.
"""
function piecewise_linear(knots_t::AbstractVector{<:Real}, knots_y::AbstractVector{<:Real}, t::Real)
    k = clamp(searchsortedlast(knots_t, t), 1, length(knots_t) - 1)
    return knots_y[k] + (t - knots_t[k]) * (knots_y[k + 1] - knots_y[k]) / (knots_t[k + 1] - knots_t[k])
end

# ---- EB10: the observable map against the reference file ------------------------

const X1_TARGET_ID = r"^v(2|5|6|7|8|9|10|11)-"
const V6_COLUMNS = Dict("a" => "T_over_T0", "b" => "x_CO2", "c" => "y_CO2")
const V6_STEPS = Dict("press" => "press", "adsor" => "ads", "blowd" => "bd", "evacu" => "evac")
const EXIT_COLUMNS = Dict("y" => "y_CO2", "T" => "T_over_T0", "v" => "v_over_v0")
const PERFORMANCE_COLUMNS = Dict(
    "purity" => "purity", "recovery" => "recovery", "energy" => "E_T_J_per_kg",
    "productivity" => "productivity_mol_m3_s",
)
# min_ncells of the V6 rows at the positions Z where it is not 25: only the levels of the
# sequence N = 50, 100, 200, 400 at which Z N is a face (plan default 9, decision M6).
const V6_MIN_NCELLS = Dict(0.01 => 100, 0.025 => 200, 0.05 => 100)
# The near-feed positions read only at levels where Z N is a face (Sec. 2.4's rule for
# Z = 0.05, extended by decision M6): their rows carry face_only = true, no other row does.
const V6_FACE_ONLY = (0.01, 0.025, 0.05)
# The H7 front-width pairs of decision M11, as the decision states them.
const H7_PAIRS = [(0.06, 0.12), (0.13, 0.145)]
# The operating points of the X1 level file, whose labels the observable map's `point` uses.
const X1_LEVEL_POINTS = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "x1_levels.toml"))["points"]
# The Table 6 rows item 1 reports, the rows already seen (plan decision 2 of 2026-12-15,
# docs/plans/mpc-official-runs.md; T6-2 of docs/plans/mpc-official-runs-tests.md).
const SEEN_TABLE6_POINTS = ("table6_002", "table6_007")
const PA_PER_BAR = 1.0e5

"""
    expected_crossing(entry::ReferenceEntry) -> String

The crossing a τ-at-level entry names in its quantity text: "first" or "second" where the
quantity says "first front" or "second front", otherwise "only" (plan default 10; design
choice C6).
"""
function expected_crossing(entry::ReferenceEntry)
    occursin("first front", entry.quantity) && return "first"
    occursin("second front", entry.quantity) && return "second"
    return "only"
end

"""
    table6_point(entry::ReferenceEntry) -> Union{String, Nothing}

The level file's point of a Table 6 `entry` (V7, V8, V11), from the P_L its id suffix
`-pl<x>bar` names, or, without one, the `P_L = <x> bar` of its conditions: the point with
`parameter_set = "table6"`, that P_L and no `t_ads` (so not the MPC point). `nothing` for an
entry of no Table 6 row, or of a row the level file has no point for.
"""
function table6_point(entry::ReferenceEntry)
    occursin(r"^v(7|8|11)-", entry.id) || return nothing
    m = match(r"-pl([0-9.]+)bar$", entry.id)
    m === nothing && (m = match(r"P_L = ([0-9.]+) bar", entry.conditions))
    m === nothing && throw(ArgumentError("Table 6 entry $(repr(entry.id)) names no P_L"))
    P_L = parse(Float64, m[1]) * PA_PER_BAR
    # The decimal bar value times 1e5 is within a few ulps of the integer Pa of the level file.
    matches = [
        name for (name, point) in X1_LEVEL_POINTS
            if point["parameter_set"] == "table6" && !haskey(point, "t_ads") && isapprox(point["P_L"], P_L; rtol = 1.0e-12)
    ]
    return isempty(matches) ? nothing : only(matches)
end

"""
    expected_map_row(entry::ReferenceEntry) -> Dict{String, Any}

Every key of the observable-map row of a covered X1 target `entry`, except `min_ncells`
and `face_only` of the V6 rows (checked by their rules), as read from the entry's id, quantity and
conditions and from plan Sec. 2.4 and 2.7: source, kind and column of the output; τ,
level, Z or N equal to the number in the id; the crossing named in the quantity; the
class (grid-converged limit, or fixed N with its N); the operating point; the cycle read
(cycle 500, or the D001 cycle for V7, V8 and V11: plan default 16 as amended by decision
M16); the productivity basis.
"""
function expected_map_row(entry::ReferenceEntry)
    id = entry.id
    if (m = match(r"^v(2|9)-(y|T|v)-tau(\d+)$", id)) !== nothing
        row = Dict{String, Any}(
            "source" => "exit", "kind" => "value_at_tau", "column" => EXIT_COLUMNS[m[2]], "tau" => parse(Float64, m[3]),
        )
    elseif (m = match(r"^v(2|9)-tau-(y|T|v)([0-9.]+)(-first|-second)?$", id)) !== nothing
        row = Dict{String, Any}(
            "source" => "exit", "kind" => "tau_at_level", "column" => EXIT_COLUMNS[m[2]],
            "level" => parse(Float64, m[3]), "crossing" => expected_crossing(entry),
        )
    elseif (m = match(r"^v6-(a|b|c)-(press|adsor|blowd|evacu)-z([0-9.]+)$", id)) !== nothing
        row = Dict{String, Any}(
            "source" => "profiles", "kind" => "profile", "column" => V6_COLUMNS[m[1]], "step" => V6_STEPS[m[2]],
            "Z" => parse(Float64, m[3]), "cycle" => "last",
        )
    elseif (m = match(r"^v5-(purity|recovery)$", id)) !== nothing
        row = Dict{String, Any}("source" => "performance", "kind" => "performance", "column" => m[1], "cycle" => "last")
    elseif (m = match(r"^v10-uds-(purity|recovery)-n(\d+)$", id)) !== nothing
        row = Dict{String, Any}(
            "source" => "performance", "kind" => "performance", "column" => m[1], "cycle" => "last",
            "ncells" => parse(Int, m[2]),
        )
    elseif (m = match(r"^v7-(energy|purity|recovery)(-min)?-pl[0-9.]+bar$", id)) !== nothing
        row = Dict{String, Any}(
            "source" => "performance", "kind" => "performance", "column" => PERFORMANCE_COLUMNS[m[1]], "cycle" => "d001",
        )
    elseif occursin(r"^v11-productivity-pl[0-9.]+bar$", id) || id == "v8-productivity"
        row = Dict{String, Any}(
            "source" => "performance", "kind" => "performance", "column" => "productivity_mol_m3_s",
            "cycle" => "d001", "basis" => "M5 (a)",
        )
    elseif id == "v8-energy-min"
        row = Dict{String, Any}("source" => "performance", "kind" => "performance", "column" => "E_T_J_per_kg", "cycle" => "d001")
    elseif id == "v8-energy-penalty"
        row = Dict{String, Any}("source" => "performance", "kind" => "performance", "column" => "energy_penalty", "cycle" => "d001")
    else
        throw(ArgumentError("no expected map row for $(repr(id))"))
    end
    row["id"] = id
    row["point"] = something(table6_point(entry), "base")
    if startswith(id, "v9-")
        m = match(r"N = (\d+)", entry.conditions)
        row["class"], row["ncells"] = "fixed_n", parse(Int, m[1])
    elseif startswith(id, "v10-")
        row["class"] = "fixed_n"
    else
        row["class"] = "limit"
    end
    return row
end

"""
    expected_not_covered_reasons(entry::ReferenceEntry) -> Vector{String}

The decisions the `not_covered` reason of an X1 target `entry` must cite, or an empty
vector if the entry is to be mapped: question 12 and plan decision 2 of 2026-12-15 for the
Table 6 rows (V7, V8, V11) other than the seen rows at 0.02 and 0.07 bar, with D006 for an
entry the reference file excludes; question 16 for the v10-weno entries (X1 plan Sec. 2.4,
Sec. 7; docs/plans/mpc-official-runs.md, decision 2 and Sec. 6.1 as amended 2026-12-23).
"""
function expected_not_covered_reasons(entry::ReferenceEntry)
    startswith(entry.id, "v10-weno-") && return ["question 16"]
    if occursin(r"^v(7|8|11)-", entry.id) && !(table6_point(entry) in SEEN_TABLE6_POINTS)
        reasons = ["question 12", "plan decision 2"]
        return entry.excluded === nothing ? reasons : [reasons; "D006"]
    end
    return String[]
end

"""
    tau_y_levels(entries::AbstractVector{<:ReferenceEntry}, target::AbstractString, front::AbstractString) -> Dict{String, String}

The τ-at-y_CO2 entries of `target` (`"v2"` or `"v9"`) whose quantity names `front`, as
level text (the number in the id) => id.
"""
function tau_y_levels(entries::AbstractVector{<:ReferenceEntry}, target::AbstractString, front::AbstractString)
    pattern = Regex("^$(target)-tau-y([0-9.]+)\$")
    levels = Dict{String, String}()
    for entry in entries
        m = match(pattern, entry.id)
        (m !== nothing && occursin(front, entry.quantity)) && (levels[m[1]] = entry.id)
    end
    return levels
end

"""
    expected_front_widths(entries::AbstractVector{<:ReferenceEntry}) -> Vector{Dict{String, Any}}

The `[[front_widths]]` rows of the observable map (H7; plan Sec. 2.4, decision M11), from
the reference `entries`: on each front the τ-at-y_CO2 quantities name ("CO2 front", "heat
front"), the widest pair of levels that both V2 and V9 have, as two rows, one classed
grid-converged limit and one at V9's fixed N (plan Sec. 1 and Sec. 2.4: H7 needs the width
at N = 200 and its limit), each naming the four entries its levels are taken from.
"""
function expected_front_widths(entries::AbstractVector{<:ReferenceEntry})
    v9_conditions = unique(entry.conditions for entry in entries if startswith(entry.id, "v9-tau-y"))
    v9_ncells = parse(Int, match(r"N = (\d+)", only(v9_conditions))[1])
    rows = Dict{String, Any}[]
    for front in ("CO2 front", "heat front")
        v2, v9 = tau_y_levels(entries, "v2", front), tau_y_levels(entries, "v9", front)
        common = sort!(collect(intersect(keys(v2), keys(v9))); by = level -> parse(Float64, level))
        low, high = first(common), last(common)
        base = Dict{String, Any}(
            "source" => "exit", "kind" => "front_width", "column" => "y_CO2", "point" => "base",
            "levels" => [parse(Float64, low), parse(Float64, high)], "entries" => [v2[low], v2[high], v9[low], v9[high]],
        )
        push!(rows, merge(base, Dict{String, Any}("id" => "h7-width-y$low-$high", "class" => "limit")))
        fixed = Dict{String, Any}("id" => "h7-width-y$low-$high-n$v9_ncells", "class" => "fixed_n", "ncells" => v9_ncells)
        push!(rows, merge(base, fixed))
    end
    return rows
end

"""
    observable_map_problems(map::AbstractDict, entries::AbstractVector{<:ReferenceEntry}) -> Vector{String}

Every disagreement between the observable map `map` (parsed `tools/x1_observables.toml`)
and the X1 targets among the reference `entries` (V2, V5-V11), one message each: a target
mapped more than once, or neither mapped nor listed as not covered; a row for an id that
is not an X1 target; a mapped row whose keys or values differ from `expected_map_row`; a
V6 row whose `min_ncells` is not 100 at Z = 0.01 and 0.05, 200 at Z = 0.025, and 25
elsewhere, or whose `face_only` is not `true` at those three positions and absent elsewhere
(plan default 9, decision M6); a not-covered entry that should be mapped, or
whose reason does not cite its decision; `[[front_widths]]` rows other than those of
`expected_front_widths` (H7, decision M11), each once, or one whose id is also listed as
an X1 target.
"""
function observable_map_problems(map::AbstractDict, entries::AbstractVector{<:ReferenceEntry})
    problems = String[]
    targets = Dict(entry.id => entry for entry in entries if occursin(X1_TARGET_ID, entry.id))
    rows = get(map, "observables", Any[])
    not_covered = get(map, "not_covered", Any[])
    listed = [[row["id"] for row in rows]; [row["id"] for row in not_covered]]
    for id in sort!(collect(keys(targets)))
        count(==(id), listed) == 1 || push!(problems, "$id listed $(count(==(id), listed)) times")
    end
    for id in setdiff(listed, keys(targets))
        push!(problems, "$id is not an X1 target of the reference file")
    end
    for row in rows
        entry = get(targets, row["id"], nothing)
        entry === nothing && continue
        isempty(expected_not_covered_reasons(entry)) ||
            push!(problems, "$(row["id"]) is mapped but must be listed as not covered")
        expected = expected_map_row(entry)
        actual = filter(pair -> !(first(pair) in ("min_ncells", "face_only")), row)
        actual == expected || push!(problems, "$(row["id"]): row $(actual) differs from $(expected)")
        if expected["kind"] == "profile"
            min_ncells = get(row, "min_ncells", nothing)
            expected_min = get(V6_MIN_NCELLS, expected["Z"], 25)
            (min_ncells isa Integer && min_ncells == expected_min) ||
                push!(problems, "$(row["id"]): min_ncells $(repr(min_ncells)) at Z = $(expected["Z"]), expected $expected_min")
            face_only = get(row, "face_only", nothing)
            expected_face = expected["Z"] in V6_FACE_ONLY ? true : nothing
            face_only === expected_face ||
                push!(problems, "$(row["id"]): face_only $(repr(face_only)) at Z = $(expected["Z"]), expected $(repr(expected_face))")
        elseif haskey(row, "min_ncells") || haskey(row, "face_only")
            push!(problems, "$(row["id"]): min_ncells or face_only on a row that is not a profile")
        end
    end
    for row in not_covered
        entry = get(targets, row["id"], nothing)
        entry === nothing && continue
        reasons = expected_not_covered_reasons(entry)
        isempty(reasons) && push!(problems, "$(row["id"]) is listed as not covered but must be mapped")
        for reason in reasons
            occursin(reason, get(row, "reason", "")) ||
                push!(problems, "$(row["id"]): not-covered reason does not cite $reason")
        end
    end
    widths = get(map, "front_widths", Any[])
    expected_widths = expected_front_widths(entries)
    for row in widths
        row in expected_widths || push!(problems, "front width row $(row) is not one of $(expected_widths)")
        row["id"] in listed && push!(problems, "front width $(row["id"]) is also listed as an X1 target")
    end
    for row in expected_widths
        count(==(row), widths) == 1 || push!(problems, "front width row $(row) listed $(count(==(row), widths)) times")
    end
    # Decision M35: crossings before startup_tau are not front crossings. The cut must lie
    # before every τ the reference file names, so that it cannot remove a named front.
    startup_tau = get(map, "startup_tau", nothing)
    tau_values = [entry.value for entry in entries if occursin(r"^v(2|9)-tau-", entry.id)]
    if !(startup_tau isa Real && isfinite(startup_tau) && startup_tau > 0)
        push!(problems, "startup_tau must be a positive finite number, got $(repr(startup_tau))")
    elseif !(startup_tau < minimum(tau_values))
        push!(problems, "startup_tau = $startup_tau is not below the smallest reference τ, $(minimum(tau_values))")
    end
    return problems
end

@testset "EB10: observable map against the reference file [plan X1 Sec. 2.4, defaults 9, 10, 16; questions 12, 16; decisions M6, M11, M16]" begin
    entries = load_reference(joinpath(pkgdir(CO2CaptureAdsorptionModels), "test", "reference", "haghpanah2013.toml"))
    map = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "x1_observables.toml"))
    @test observable_map_problems(map, entries) == String[]
    # Every X1 target is either mapped or listed as not covered, and nothing else is.
    targets = filter(entry -> occursin(X1_TARGET_ID, entry.id), entries)
    @test length(targets) == length(map["observables"]) + length(map["not_covered"])
    # H7 (decision M11): the widest pairs common to V2 and V9 are the two the decision names,
    # each written as a limit row and a fixed-N row.
    @test sort!(unique([Tuple(row["levels"]) for row in expected_front_widths(entries)])) == H7_PAIRS
    @test length(get(map, "front_widths", Any[])) == 2 * length(H7_PAIRS)
end

# T6-2 of docs/plans/mpc-official-runs-tests.md, item 1 (plan docs/plans/mpc-official-runs.md
# Sec. 6.1 as amended 2026-12-23). The T6- IDs are not the A2 IDs T1-T3 of transport.jl. The
# expected rows are EB10's `expected_map_row`, whose point comes from the reference entry.
@testset "T6-2 (a): the seven 0.02 bar entries are mapped, each once, at the point their entry names [plan Sec. 6.1; spec V7, V8, V11, M4, M5, M6; X1 plan default 16 as amended by M16]" begin
    entries = load_reference(joinpath(pkgdir(CO2CaptureAdsorptionModels), "test", "reference", "haghpanah2013.toml"))
    by_id = Dict(entry.id => entry for entry in entries)
    map = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "x1_observables.toml"))
    columns = Dict(
        "v7-energy-pl0.02bar" => "E_T_J_per_kg", "v7-purity-min-pl0.02bar" => "purity",
        "v7-recovery-min-pl0.02bar" => "recovery", "v8-energy-min" => "E_T_J_per_kg",
        "v8-productivity" => "productivity_mol_m3_s", "v8-energy-penalty" => "energy_penalty",
        "v11-productivity-pl0.02bar" => "productivity_mol_m3_s",
    )
    @testset "$id" for (id, column) in sort!(collect(columns))
        rows = filter(row -> row["id"] == id, map["observables"])
        @test length(rows) == 1
        @test !any(row -> row["id"] == id, map["not_covered"])
        row = only(rows)
        @test row == expected_map_row(by_id[id])
        @test (row["source"], row["kind"], row["cycle"], row["class"], row["column"]) == ("performance", "performance", "d001", "limit", column)
        @test get(row, "basis", nothing) == (column == "productivity_mol_m3_s" ? "M5 (a)" : nothing)
        @test row["point"] == table6_point(by_id[id]) == "table6_002"
    end
end

@testset "T6-2 (b): the seen and unseen partition of the Table 6 rows is kept [plan decision 2 of 2026-12-15; D006; reproduction plan, seen and unseen data]" begin
    entries = load_reference(joinpath(pkgdir(CO2CaptureAdsorptionModels), "test", "reference", "haghpanah2013.toml"))
    map = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "x1_observables.toml"))
    not_covered = Dict(row["id"] => row["reason"] for row in map["not_covered"])
    unseen = filter(entry -> occursin(r"^v(7|11)-.*-pl0\.(005|01|03|05|1)bar$", entry.id), entries)
    @test !isempty(unseen)
    @testset "$(entry.id)" for entry in unseen
        @test haskey(not_covered, entry.id)
        reason = get(not_covered, entry.id, "")
        @test occursin("question 12", reason) && occursin("plan decision 2", reason)
        entry.excluded === nothing || @test occursin("D006", reason)
    end
    table6_rows = filter(row -> startswith(row["point"], "table6_"), map["observables"])
    @test !isempty(table6_rows)
    @test all(row -> row["point"] in SEEN_TABLE6_POINTS, table6_rows)
    targets = filter(entry -> occursin(X1_TARGET_ID, entry.id), entries)
    @test length(targets) == length(map["observables"]) + length(map["not_covered"])
end

# ---- EB9: breakthrough observables on a synthetic piecewise-linear exit history ---

@testset "EB9: breakthrough observables on a piecewise-linear exit history [haghpanah2013 Sec. 11.1; crossing_times]" begin
    # Linear interpolation of piecewise-linear data is exact up to rounding.
    rtol = 1.0e-12
    p = haghpanah2013_parameters()
    # Base case: τ = t v_0/L equals t in s (spec A3); EB12 covers v_0/L ≠ 1.
    @test p.operating.v_feed / p.column.L == 1
    T0 = p.column.T_feed
    # Two fronts: y_CO2 rises at 490-550 s and at 3000-4000 s; T/T0 overshoots on the first
    # front and falls on the second; v/v0 has a bump on the first front.
    knots = Dict(
        "y_CO2" => ([0.0, 490.0, 550.0, 3000.0, 4000.0, 8000.0], [0.0, 0.0, 0.127, 0.127, 0.15, 0.15]),
        "T_over_T0" => ([0.0, 480.0, 540.0, 600.0, 3300.0, 3900.0, 8000.0], [1.0, 1.0, 1.25, 1.2, 1.2, 1.0, 1.0]),
        "v_over_v0" => ([0.0, 480.0, 530.0, 560.0, 3300.0, 3900.0, 8000.0], [0.9, 0.9, 1.3, 1.2, 1.2, 1.03, 1.03]),
    )
    t = sort!(unique!([reduce(vcat, first.(values(knots))); [100.0, 1500.0, 2500.0, 5000.0, 7000.0]]))
    sampled = Dict(name => [piecewise_linear(k..., ti) for ti in t] for (name, k) in knots)
    exit = Dict{String, Vector{Float64}}(
        "t_s" => t, "y_CO2" => sampled["y_CO2"], "T_K" => T0 .* sampled["T_over_T0"],
        "v_over_v0" => sampled["v_over_v0"], "P_Pa" => fill(1.0e5, length(t)),
    )

    @testset "level_crossing: every crossing, and the selected one" begin
        T = exit["T_K"] ./ T0
        crossing = level_crossing(t, T, 1.1, :first; t_start = 0.0)
        @test crossing.count == 2
        @test isapprox(crossing.times, [480 + 60 * 0.1 / 0.25, 3300 + 600 * 0.1 / 0.2]; rtol)
        @test isapprox(crossing.t, 480 + 60 * 0.1 / 0.25; rtol)
        @test isapprox(level_crossing(t, T, 1.1, :second; t_start = 0.0).t, 3300 + 600 * 0.1 / 0.2; rtol)
        # The overshoot: 1.22 is crossed twice on the first front.
        @test isapprox(level_crossing(t, T, 1.22, :first; t_start = 0.0).t, 480 + 60 * 0.22 / 0.25; rtol)
        @test isapprox(level_crossing(t, T, 1.22, :second; t_start = 0.0).t, 540 + 60 * 0.03 / 0.05; rtol)
        @test level_crossing(t, T, 1.22, :only; t_start = 0.0) == (t = nothing, count = 2, times = crossing_times(t, T, 1.22), skipped = 0)
        y = exit["y_CO2"]
        @test isapprox(level_crossing(t, y, 0.06, :only; t_start = 0.0).t, 490 + 60 * 0.06 / 0.127; rtol)
        @test level_crossing(t, y, 0.14, :second; t_start = 0.0).t === nothing
        @test level_crossing(t, y, 0.2, :first; t_start = 0.0) == (t = nothing, count = 0, times = Float64[], skipped = 0)
        @test_throws "crossing must be :first, :second or :only, got :third" level_crossing(t, y, 0.06, :third; t_start = 0.0)
    end

    rows = [
        (id = "y-520", kind = :value_at_tau, column = "y_CO2", τ = 520.0),
        (id = "T-3600", kind = :value_at_tau, column = "T_over_T0", τ = 3600.0),
        (id = "v-250", kind = :value_at_tau, column = "v_over_v0", τ = 250.0),
        (id = "v-545", kind = :value_at_tau, column = "v_over_v0", τ = 545.0),
        (id = "y-9000", kind = :value_at_tau, column = "y_CO2", τ = 9000.0),
        (id = "tau-y0.06", kind = :tau_at_level, column = "y_CO2", level = 0.06, crossing = :only, tau_start = 0.0),
        (id = "tau-y0.14", kind = :tau_at_level, column = "y_CO2", level = 0.14, crossing = :only, tau_start = 0.0),
        (id = "tau-T1.1-first", kind = :tau_at_level, column = "T_over_T0", level = 1.1, crossing = :first, tau_start = 0.0),
        (id = "tau-T1.1-second", kind = :tau_at_level, column = "T_over_T0", level = 1.1, crossing = :second, tau_start = 0.0),
        (id = "tau-v1.125-first", kind = :tau_at_level, column = "v_over_v0", level = 1.125, crossing = :first, tau_start = 0.0),
        (id = "tau-v1.125-second", kind = :tau_at_level, column = "v_over_v0", level = 1.125, crossing = :second, tau_start = 0.0),
        (id = "tau-v1.25-only", kind = :tau_at_level, column = "v_over_v0", level = 1.25, crossing = :only, tau_start = 0.0),
        (id = "tau-y0.14-second", kind = :tau_at_level, column = "y_CO2", level = 0.14, crossing = :second, tau_start = 0.0),
        (id = "width-y", kind = :front_width, column = "y_CO2", levels = (0.02, 0.12), tau_start = 0.0),
    ]
    expected = Dict(
        "y-520" => (0.127 * 30 / 60, Int[]),
        "T-3600" => (1.2 - 0.2 * 300 / 600, Int[]),
        "v-250" => (0.9, Int[]),
        "v-545" => (1.3 - 0.1 * 15 / 30, Int[]),
        "y-9000" => (nothing, Int[]),
        "tau-y0.06" => (490 + 60 * 0.06 / 0.127, [1]),
        "tau-y0.14" => (3000 + 1000 * (0.14 - 0.127) / (0.15 - 0.127), [1]),
        "tau-T1.1-first" => (480 + 60 * 0.1 / 0.25, [2]),
        "tau-T1.1-second" => (3300 + 600 * 0.1 / 0.2, [2]),
        "tau-v1.125-first" => (480 + 50 * (1.125 - 0.9) / 0.4, [2]),
        "tau-v1.125-second" => (3300 + 600 * (1.2 - 1.125) / (1.2 - 1.03), [2]),
        "tau-v1.25-only" => (nothing, [2]),
        "tau-y0.14-second" => (nothing, [1]),
        "width-y" => (60 * (0.12 - 0.02) / 0.127, [1, 1]),
    )
    # Decision M12: the local slope d value/dτ of the interpolated exit curve at a value at
    # τ, the slope of the knot piece the samples around τ lie on (here τ = t); no slope for
    # a value outside the run or for a τ at a level or a front width.
    slopes = Dict(
        "y-520" => 0.127 / 60, "T-3600" => -0.2 / 600, "v-250" => 0.0, "v-545" => -0.1 / 30, "y-9000" => nothing,
    )
    observables = breakthrough_observables(exit, p, rows)
    @test [o.id for o in observables] == [row.id for row in rows]
    @testset "$(o.id)" for o in observables
        value, crossings = expected[o.id]
        if value === nothing
            @test o.value === nothing
            @test !isempty(o.note)
        else
            @test isapprox(o.value, value; rtol)
            @test o.note == ""
        end
        @test o.crossings == crossings
        @test o.startup_crossings == zero(crossings)
        slope = get(slopes, o.id, nothing)
        slope === nothing ? (@test o.slope === nothing) : (@test isapprox(o.slope, slope; rtol, atol = 1.0e-15))
    end
    @test occursin("9000", only(o for o in observables if o.id == "y-9000").note)

    @testset "input checks" begin
        @test_throws "row \"tau\" has no tau_start" breakthrough_observables(
            exit, p, [(id = "tau", kind = :tau_at_level, column = "y_CO2", level = 0.06, crossing = :only)],
        )
        @test_throws "exit has no column \"T_K\"" breakthrough_observables(
            delete!(copy(exit), "T_K"), p, [(id = "T", kind = :value_at_tau, column = "T_over_T0", τ = 1.0)],
        )
        @test_throws "unknown kind :plateau" breakthrough_observables(
            exit, p, [(id = "x", kind = :plateau, column = "y_CO2", τ = 1.0)],
        )
        @test_throws "unknown column \"P_over_P0\"" breakthrough_observables(
            exit, p, [(id = "x", kind = :value_at_tau, column = "P_over_P0", τ = 1.0)],
        )
    end
end

# ---- EB45: crossings during the start-up transient are not front crossings --------

@testset "EB45: front crossings of v/v0 after a start-up transient [X1 plan decision M35; findings F19]" begin
    # Linear interpolation of piecewise-linear data is exact up to rounding.
    rtol = 1.0e-12
    p = haghpanah2013_parameters()
    @test p.operating.v_feed / p.column.L == 1
    t_start = 10.0  # s; τ = 10 at v_0/L = 1, the map's startup_tau (decision M35)
    # The fronts of EB9's v/v0: up 0.9 → 1.3 on 480-530 s, down 1.2 → 1.03 on 3300-3900 s.
    front_knots = ([480.0, 530.0, 560.0, 3300.0, 3900.0, 8000.0], [0.9, 1.3, 1.2, 1.2, 1.03, 1.03])
    # The two start-up shapes F19 found: above both levels at the first sample (step 1/4 s
    # and coarser), or between them, rising first (step 1/8 s); both fall below 1 by 1 s.
    startups = Dict(
        "above" => ([0.0, 1.0], [5.0, 0.9]),
        "between" => ([0.0, 0.05, 1.0], [1.09, 5.9, 0.9]),
    )
    first_front_1060 = 480 + 50 * (1.06 - 0.9) / 0.4
    second_front_1125 = 3300 + 600 * (1.2 - 1.125) / (1.2 - 1.03)
    first_front_1125 = 480 + 50 * (1.125 - 0.9) / 0.4
    # Start-up crossings of 1.060 and 1.125 in each shape, by construction.
    startup_counts = Dict("above" => (1, 1), "between" => (1, 2))
    rows = [
        (id = "v2-tau-v1.060-first", kind = :tau_at_level, column = "v_over_v0", level = 1.06, crossing = :first, tau_start = t_start),
        (id = "v2-tau-v1.125-second", kind = :tau_at_level, column = "v_over_v0", level = 1.125, crossing = :second, tau_start = t_start),
    ]
    @testset "start-up $name" for (name, (startup_t, startup_v)) in startups
        knots_t, knots_v = [startup_t; front_knots[1]], [startup_v; front_knots[2]]
        t = sort!(unique!([knots_t; [100.0, 1500.0, 5000.0]]))
        v = [piecewise_linear(knots_t, knots_v, ti) for ti in t]
        exit = Dict{String, Vector{Float64}}("t_s" => t, "v_over_v0" => v, "T_K" => fill(p.column.T_feed, length(t)))
        n_1060, n_1125 = startup_counts[name]

        # (a), (b): the named fronts, whatever the start-up shape.
        o_1060, o_1125 = breakthrough_observables(exit, p, rows)
        @test isapprox(o_1060.value, first_front_1060; rtol)
        @test isapprox(o_1125.value, second_front_1125; rtol)
        @test o_1060.crossings == [2] && o_1060.startup_crossings == [n_1060]
        @test o_1125.crossings == [2] && o_1125.startup_crossings == [n_1125]

        # (c): level_crossing drops the crossings before t_start and counts them.
        c = level_crossing(t, v, 1.125, :second; t_start)
        @test c.skipped == n_1125
        @test c.count == 2
        @test isapprox(c.times, [first_front_1125, second_front_1125]; rtol)
        @test isapprox(c.t, second_front_1125; rtol)
        # Without the cut the start-up crossings are counted, as in the X1 report of 2026-12-14.
        @test level_crossing(t, v, 1.125, :first; t_start = 0.0).t < 1
        @test level_crossing(t, v, 1.125, :first; t_start = 0.0).count == 2 + n_1125
    end
    @testset "t_start must be finite and non-negative" begin
        t, v = [0.0, 1.0], [0.0, 1.0]
        @test_throws "t_start must be finite and non-negative, got -1.0 s" level_crossing(t, v, 0.5, :only; t_start = -1.0)
        @test_throws "t_start must be finite and non-negative, got Inf s" level_crossing(t, v, 0.5, :only; t_start = Inf)
        @test_throws "t_start must be finite and non-negative, got NaN s" level_crossing(t, v, 0.5, :only; t_start = NaN)
    end
end

@testset "value_at: linear interpolation, no extrapolation [haghpanah2013 Sec. 11.1]" begin
    t = [1.0, 2.0, 4.0]
    y = [10.0, 30.0, 10.0]
    @test value_at(t, y, 3.0) ≈ 20.0 rtol = 1.0e-12
    @test value_at(t, y, 1.0) == 10.0
    @test value_at(t, y, 4.0) == 10.0
    @test_throws "t_query = 4.5 s lies outside the samples [1.0 s, 4.0 s]" value_at(t, y, 4.5)
    @test_throws "t_query = 0.5 s lies outside the samples [1.0 s, 4.0 s]" value_at(t, y, 0.5)
    @test_throws "t must be strictly increasing" value_at([1.0, 1.0], [1.0, 2.0], 1.0)
end

@testset "slope_at: slope of the segment value_at and profile_at read, no extrapolation [X1 plan Sec. 2.4, decision M12]" begin
    x = [1.0, 2.0, 4.0, 5.0]
    y = [10.0, 30.0, 10.0, 16.0]
    # Two subtractions and a division of small integers: rounding only.
    rtol = 1.0e-14
    @test isapprox(slope_at(x, y, 1.5), 20.0; rtol)
    @test isapprox(slope_at(x, y, 3.0), -10.0; rtol)
    # At an inner sample the segment that starts there, as value_at reads it; at the
    # first and the last sample the outer segments.
    @test isapprox(slope_at(x, y, 2.0), -10.0; rtol)
    @test isapprox(slope_at(x, y, 4.0), 6.0; rtol)
    @test isapprox(slope_at(x, y, 1.0), 20.0; rtol)
    @test isapprox(slope_at(x, y, 5.0), 6.0; rtol)
    @test_throws "x_query = 5.5 lies outside the samples [1.0, 5.0]" slope_at(x, y, 5.5)
    @test_throws "x_query = 0.5 lies outside the samples [1.0, 5.0]" slope_at(x, y, 0.5)
    @test_throws "x must be strictly increasing" slope_at([1.0, 1.0], [1.0, 2.0], 1.0)
    @test_throws "at least two samples" slope_at([1.0], [1.0], 1.0)
    @test_throws "must have the same axes" slope_at(x, y[1:3], 1.5)
    @test @inferred(slope_at(x, y, 3.0)) isa Float64
    # Generic in the number type: the slope is linear in the samples y.
    @test isapprox(ForwardDiff.derivative(s -> slope_at(x, s .* y, 3.0), 2.0), -10.0; rtol)
end

# ---- EB11: V6 profiles ------------------------------------------------------------

@testset "EB11: V6 step-end profiles on linear synthetic profiles [haghpanah2013 V6; E1 (a); profile_at]" begin
    # Linear interpolation of linear profiles is exact up to rounding.
    rtol = 1.0e-12
    p = haghpanah2013_parameters()
    ncells = 30
    Z_cells = cell_centres(ncells)
    q_ref = 1500.0  # mol m⁻³ of adsorbent, an arbitrary scale of the synthetic loading
    # Per (cycle, step): T/T0 = a + b Z, q_CO2 = q_ref (c + d Z), y_CO2 = e + f Z.
    coefficients = Dict(
        (cycle, step) => (0.9 + 0.01k, 0.2 - 0.03k, 0.3 + 0.05k, -0.2 + 0.01k, 0.02k, 0.15 - 0.01k)
            for (k, (cycle, step)) in enumerate(Iterators.product((499, 500), ("press", "ads", "bd", "evac")))
    )
    keys_in_order = collect(keys(coefficients))
    profiles = Dict{String, Vector}(
        name => Float64[] for name in ("Z", "y_CO2", "y_N2", "T_K", "P_Pa", "q_CO2_mol_m3", "q_N2_mol_m3")
    )
    profiles["cycle"], profiles["step"] = Int[], String[]
    for key in keys_in_order
        a, b, c, d, e, f = coefficients[key]
        append!(profiles["cycle"], fill(key[1], ncells))
        append!(profiles["step"], fill(key[2], ncells))
        append!(profiles["Z"], Z_cells)
        append!(profiles["T_K"], p.column.T_feed .* (a .+ b .* Z_cells))
        append!(profiles["q_CO2_mol_m3"], q_ref .* (c .+ d .* Z_cells))
        append!(profiles["y_CO2"], e .+ f .* Z_cells)
        append!(profiles["y_N2"], 1 .- (e .+ f .* Z_cells))
        append!(profiles["P_Pa"], fill(1.0e5, ncells))
        append!(profiles["q_N2_mol_m3"], fill(100.0, ncells))
    end
    # Rows in a shuffled order: the extractor sorts each (cycle, step) block by Z.
    order = sortperm(rand(StableRNG(20261204), length(profiles["Z"])))
    profiles = Dict{String, Vector}(name => column[order] for (name, column) in profiles)
    performance = Dict{String, Vector}("cycle" => [499, 500], "purity" => [0.8, 0.9])

    positions = [Z_cells[begin], 0.05, 0.1, 0.5, 0.98, Z_cells[end]]
    rows = [
        (id = "$column-$step-$Z", kind = :profile, column, step, Z)
            for column in ("T_over_T0", "x_CO2", "y_CO2") for step in ("press", "ads", "bd", "evac")
            for Z in positions
    ]
    observables = cycle_observables(performance, profiles, p, rows, 500)
    @test [o.id for o in observables] == [row.id for row in rows]
    @testset "$(row.id)" for (row, o) in zip(rows, observables)
        a, b, c, d, e, f = coefficients[(500, row.step)]
        expected, slope = if row.column == "T_over_T0"
            a + b * row.Z, b
        elseif row.column == "x_CO2"
            # x = q/(q_s,0 ρ_s): q_s,0 = q_sb,N2 in mol kg⁻¹ (Table 3), ρ_s in kg m⁻³ (E1 (a)).
            q_ref * (c + d * row.Z) / (p.isotherm.q_sb[2] * p.column.ρ_s), q_ref * d / (p.isotherm.q_sb[2] * p.column.ρ_s)
        else
            e + f * row.Z, f
        end
        @test isapprox(o.value, expected; rtol)
        # Decision M12: the local slope d value/dZ of the interpolated profile at Z. A
        # difference quotient over one cell width loses a few digits to cancellation.
        @test isapprox(o.slope, slope; rtol = 1.0e-9)
        @test o.note == ""
    end
    # A performance row has no slope.
    @test only(cycle_observables(performance, profiles, p, [(id = "pur", kind = :performance, column = "purity")], 500)).slope === nothing
    # A position outside the outer cell centres is refused, naming Z and N.
    for Z in (0.01, 0.995)
        @test_throws "Z = $Z lies outside the cell centres of N = $ncells cells" cycle_observables(
            performance, profiles, p, [(id = "out", kind = :profile, column = "y_CO2", step = "ads", Z)], 500,
        )
    end
    # A cycle without step-end profiles gives no value and says why.
    missing_profiles = Dict{String, Vector}("cycle" => [498, 499, 500], "purity" => [0.7, 0.8, 0.9])
    o = only(cycle_observables(missing_profiles, profiles, p, [(id = "c", kind = :profile, column = "y_CO2", step = "ads", Z = 0.5)], 498))
    @test o.value === nothing
    @test occursin("498", o.note)
    @test_throws "unknown column \"P_over_P0\"" cycle_observables(
        performance, profiles, p, [(id = "c", kind = :profile, column = "P_over_P0", step = "ads", Z = 0.5)], 500,
    )
    @test_throws "unknown step \"blowdown\"" cycle_observables(
        performance, profiles, p, [(id = "c", kind = :profile, column = "y_CO2", step = "blowdown", Z = 0.5)], 500,
    )
end

# ---- EB12: dimensionless time ------------------------------------------------------

@testset "EB12: τ = t v_0/L [haghpanah2013 SI Table 1; A3]" begin
    base = haghpanah2013_parameters()
    row = haghpanah2013_parameters(table6_operating(7000.0))
    @test base.operating.v_feed / base.column.L == 1
    @test row.operating.v_feed / row.column.L != 1
    t = 1234.5
    # A3: L/v_0 = 1 s in the base case, so τ equals t in s.
    @test dimensionless_time(t, base) == t
    # One multiplication and one division: rounding only.
    rtol = 1.0e-14
    @test isapprox(dimensionless_time(t, row), t * row.operating.v_feed / row.column.L; rtol)
    @test isapprox(dimensional_time(dimensionless_time(t, row), row), t; rtol)
    @test isapprox(dimensional_time(185.0, row), 185.0 * row.column.L / row.operating.v_feed; rtol)
    @test @inferred(dimensionless_time(t, row)) isa Float64
    @test isapprox(ForwardDiff.derivative(s -> dimensionless_time(s, row), t), row.operating.v_feed / row.column.L; rtol)
    @test isapprox(dimensionless_temperature(330.0, row), 330.0 / row.column.T_feed; rtol)
    @test isapprox(dimensionless_loading(2000.0, row), 2000.0 / (row.isotherm.q_sb[2] * row.column.ρ_s); rtol)
    # The slope of a value at τ is per unit τ (decision M12): an exit y_CO2 = k t (t in s)
    # has dy/dτ = k L/v_0.
    k = 1.0e-4
    times = collect(0.0:10.0:1000.0)
    exit = Dict{String, Vector{Float64}}("t_s" => times, "y_CO2" => k .* times)
    τ = dimensionless_time(505.0, row)
    o = only(breakthrough_observables(exit, row, [(id = "y", kind = :value_at_tau, column = "y_CO2", τ)]))
    @test isapprox(o.value, k * 505.0; rtol = 1.0e-12)
    @test isapprox(o.slope, k * row.column.L / row.operating.v_feed; rtol = 1.0e-12)
end

# ---- EB13: the D001 cycle -----------------------------------------------------------

"""
    x1_performance_table(errors::AbstractVector{<:Real}) -> Dict{String, Vector}

A synthetic parsed `performance.csv` of a plain run: cycles 1..n, `css_error_percent` =
`errors` (percent) and purity and productivity columns that differ from cycle to cycle.
"""
function x1_performance_table(errors::AbstractVector{<:Real})
    n = length(errors)
    return Dict{String, Vector}(
        "cycle" => collect(1:n), "css_error_percent" => collect(errors), "purity" => 0.8 .+ 0.001 .* (1:n),
        "productivity_mol_m3_s" => 0.4 .+ 0.01 .* (1:n),
    )
end

@testset "EB13: D001 cycle of a plain run and its performance row [D001; css_reached]" begin
    p = haghpanah2013_parameters()
    performance_table = x1_performance_table
    # Five cycles strictly below 0.5 % at cycles 3-7.
    first_run = performance_table([2.0, 1.0, 0.4, 0.3, 0.2, 0.1, 0.05, 0.6, 0.01, 0.01])
    d001 = d001_performance(first_run)
    @test d001.cycle == 7
    @test d001.row == Dict(name => column[7] for (name, column) in first_run)
    # Never five in a row below 0.5 %.
    @test d001_performance(performance_table([1.0, 0.8, 0.6, 0.5, 0.5, 0.1, 0.1])) === nothing
    # A run interrupted by one cycle at exactly 0.5 %: the later run of five ends at 10.
    interrupted = performance_table([0.1, 0.1, 0.1, 0.1, 0.5, 0.1, 0.1, 0.1, 0.1, 0.1])
    @test d001_performance(interrupted).cycle == 10
    # The performance row of that cycle, through cycle_observables.
    rows = [
        (id = "purity", kind = :performance, column = "purity"),
        (id = "productivity", kind = :performance, column = "productivity_mol_m3_s", basis = "M5 (a)"),
    ]
    observables = cycle_observables(first_run, Dict{String, Vector}(), p, rows, d001.cycle)
    @test [(o.id, o.value, o.basis, o.note) for o in observables] ==
        [("purity", first_run["purity"][7], "", ""), ("productivity", first_run["productivity_mol_m3_s"][7], "M5 (a)", "")]
    @test_throws "cycle 11 is not in the performance table" cycle_observables(first_run, Dict{String, Vector}(), p, rows, 11)
    @test_throws "performance has no column \"E_T_J_per_kg\"" cycle_observables(
        first_run, Dict{String, Vector}(), p, [(id = "E", kind = :performance, column = "E_T_J_per_kg")], 7,
    )
    @test_throws "cycle column must count the cycles 1, 2, 3, ..." d001_performance(
        Dict{String, Vector}("cycle" => [0, 1, 2], "css_error_percent" => [0.1, 0.1, 0.1]),
    )
end

# ---- EB30: Newton step pattern ------------------------------------------------------

@testset "EB30: ministeps against the scheduled report steps [plan X1 Sec. 2.7; Mocca gradients.jl:467-487]" begin
    sandbox = x1_common_sandbox()
    report_steps = [0.05, 0.1, 0.2, 0.4, 0.25, 1.0, 1.0]
    forces = ["press-1", "press-2", "press-3", "press-4", "ads-1", "ads-2", "ads-3"]
    # One report step (the fourth) split by a cut into two ministeps.
    split = [0.05, 0.1, 0.2, 0.2, 0.2, 0.25, 1.0, 1.0]
    split_index = [1, 2, 3, 4, 4, 5, 6, 7]
    @test call_sandbox(sandbox, :report_step_index, split, report_steps) == split_index
    @test call_sandbox(sandbox, :frozen_steps, split, report_steps) === true
    ministep_forces = call_sandbox(sandbox, :ministep_forces, forces, split_index)
    @test ministep_forces == forces[split_index]
    @test ministep_forces[4] === ministep_forces[5] === forces[4]
    # On the scheduled steps.
    @test call_sandbox(sandbox, :report_step_index, report_steps, report_steps) == collect(1:7)
    @test call_sandbox(sandbox, :frozen_steps, report_steps, report_steps) === false
    @test call_sandbox(sandbox, :ministep_forces, forces, collect(1:7)) == forces
    # Input checks: different totals, a ministep across a report-step end, empty lists.
    @test_throws r"the ministeps sum to [0-9.]+ s and the report steps to [0-9.]+ s" call_sandbox(
        sandbox, :report_step_index, split[1:(end - 1)], report_steps,
    )
    # The third ministep, 0.15-0.45 s, runs past the end of the third report step at 0.35 s.
    @test_throws "ministep 3" call_sandbox(
        sandbox, :report_step_index, [0.05, 0.1, 0.3, 0.3, 0.25, 1.0, 1.0], report_steps,
    )
    @test_throws "must not be empty" call_sandbox(sandbox, :report_step_index, Float64[], report_steps)
    @test_throws "must be positive" call_sandbox(sandbox, :frozen_steps, [0.05, -0.1], [0.05, -0.1])
end
