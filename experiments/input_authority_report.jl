# Report of item 2 of the official runs, input authority at the nominal point
# (docs/plans/mpc-official-runs.md, Sec. 6.2 with its amendment of 2026-12-23; test list
# docs/plans/mpc-official-runs-tests.md, "Item 2", rows IA2 (c) and IA12-IA17; the user's
# decisions of 2026-12-30). Reads the finished steady run of Method A
# (experiments/input_authority_steady.jl) and the 12 one-cycle runs of Method B
# (experiments/omega_pulse.jl, configs experiments/configs/input_authority/b/) through the
# launcher batch that holds them, and writes only into its own run directory:
#
#     julia --project experiments/input_authority_report.jl experiments/configs/input_authority_report.toml
#
# Outputs:
# - effects.csv: per pulse of B, the paired effects at k = 1 and 2 and the cumulative
#   effects over cycles 1..K (decision 3 of 2026-12-30), B's cycle-1 floors of the lever
#   (ID3) and the two-size ratio of the cycle-1 purity effect with its floor interval
#   (reported, no criterion);
# - sensitivities_summary.csv: per perturbation of A at T*, the difference, the
#   sensitivity per relative change S and, for the floored inputs, phi_A and phi_A/s;
# - criteria.csv: C2.1 per lever, C2.3's sustained clause, the deferred clauses;
# - inputs.toml: the run IDs, the criteria used and the tracked files read.
# The thresholds s* and f* and the sizes are those of the A run's [criteria] (decision 1
# of 2026-12-30): the report config must carry the same values, and every B pulse's delta
# must be s x the nominal decision of the reference's parameters, bitwise.
# SI units: J kg^-1, mol m^-3 s^-1, s, Pa; Pu, Re, beta, sizes, shares and ratios are 1.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: package_root
using TOML: TOML

# Base.include: the reports are included into a bare Module() by the tests.
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "execution.jl"))
Base.include(@__MODULE__, joinpath(@__DIR__, "common", "report_inputs.jl"))

const TOP_ENTRIES = ("seed", "execution", "inputs", "criteria", "b_runs")
const INPUT_ENTRIES = ("design", "nominal_point", "steady_run", "b_batch")
const CRITERIA_ENTRIES = ("sizes", "s_star", "f_star")
const REPLICATE_SUFFIX = "-r1"
# The launcher label of the steady run (config stem input_authority_steady).
const STEADY_LABEL = "input_authority_steady" * REPLICATE_SUFFIX
# (stem code, lever) of B's two levers (plan Sec. 6.2 B).
const LEVERS = (("tads", "t_ads"), ("pi", "P_I"))
# The 12 runs of B: the reference and floor reference, 8 pulses (lever, size s or l, sign p
# or m) and the floor pulses of the larger + perturbation (test list, item 2, IA1 (b)).
const B_LABELS = (
    "reference", "floor_reference",
    ("pulse_$(code)_$(size)_$(sign)" for (code, _) in LEVERS for size in ("s", "l") for sign in ("p", "m"))...,
    ("floor_pulse_$(code)_l_p" for (code, _) in LEVERS)...,
)
# The (input, basis) pairs of A with floor rows: the larger + perturbation of t_ads, P_I and
# P_H (molar), per column (plan Sec. 6.2, amended 2026-12-23, decision 5 (a)).
const FLOOR_INPUTS = (("t_ads", ""), ("P_I", ""), ("P_H", "molar"))
const COLUMNS = ("plant", "controller")
# (sensitivities.csv metric, its name in the outputs).
const METRICS = (("purity", "Pu"), ("recovery", "Re"), ("E_T_J_per_kg", "E_T_J_per_kg"), ("productivity_mol_m3_s", "productivity_mol_m3_s"))
const PRODUCTIVITY_BASIS = "M5 (a)"
const DEFERRED = "not evaluated (deferred, plan Sec. 6.2)"
const NOT_MEASURED = "not measured (deferred, plan Sec. 6.2)"
# The ledger columns of cycles.csv the metrics read (experiments/mpc_training.jl LEDGER_COLUMNS).
const ENERGY_COLUMNS = Tuple("E_$(s)_J" for s in CYCLE_STEPS)
const DURATION_COLUMNS = Tuple("duration_$(s)_s" for s in CYCLE_STEPS)
const N_EVAC = Tuple("n_$(i)_$(CO2CaptureAdsorptionModels.EXTRACT_DEVICE)_evac_mol" for i in ("CO2", "N2"))
const N_FED = Tuple("n_CO2_$(CO2CaptureAdsorptionModels.FEED_DEVICE)_$(s)_mol" for s in ("press", "ads"))

const EFFECTS_HEADER = [
    "lever", "size", "sign", "floor", "changed_run", "reference_run",
    "dPu_1", "dPu_2", "dPu_cum", "dRe_1", "dRe_2", "dRe_cum", "dbeta_1", "dbeta_2",
    "dE_T_1_J_per_kg", "dE_T_2_J_per_kg", "dE_T_cum_J_per_kg",
    "dproductivity_1_mol_m3_s", "dproductivity_2_mol_m3_s", "dproductivity_cum_mol_m3_s",
    "phi_Pu_1", "phi_Re_1", "rho_Pu_1", "rho_Pu_1_lower", "rho_Pu_1_upper", "productivity_basis",
]
const SUMMARY_HEADER = [
    "input", "basis", "size", "sign", "column",
    [x * name for (_, name) in METRICS for x in ("d", "S_", "phi_A_", "phi_A_over_s_", "resolved_")]...,
    "productivity_basis",
]
const CRITERIA_HEADER = ["criterion", "status", "value", "limit", "detail"]

"""
    b_parts(label::AbstractString) -> NamedTuple{(:floor, :kind, :code, :lever, :z, :sigma)}

The parts of a B label of `B_LABELS`: whether it is a floor member, its kind
("reference" or "pulse"), the lever's stem code and name ("" for a reference), the size
code z (1 smaller, 2 larger; 0 for a reference) and the sign sigma (+1, -1; 0 for a
reference).
"""
function b_parts(label::AbstractString)
    floor = startswith(label, "floor_")
    core = floor ? chopprefix(label, "floor_") : label
    core == "reference" && return (; floor, kind = "reference", code = "", lever = "", z = 0, sigma = 0)
    code, size, sign = split(chopprefix(core, "pulse_"), '_')
    lever = only(l for (c, l) in LEVERS if c == code)
    return (; floor, kind = "pulse", code = String(code), lever, z = size == "s" ? 1 : 2, sigma = sign == "p" ? 1 : -1)
end

"""
    reference_label(label::AbstractString) -> String

The reference a B run is paired with: the floor reference for a floor member.
"""
reference_label(label::AbstractString) = b_parts(label).floor ? "floor_reference" : "reference"

"""
    sign_name(sigma::Integer) -> String

The name of a perturbation's sign in the outputs and the B labels: "p" for +1, "m" for -1.
"""
sign_name(sigma::Integer) = sigma == 1 ? "p" : (sigma == -1 ? "m" : throw(ArgumentError("sign $sigma is not +1 or -1")))

"""
    check_criteria_values(criteria::AbstractDict, where_::AbstractString) -> NamedTuple{(:sizes, :s_star, :f_star)}

The `[criteria]` of a config, checked (plan Sec. 7 q. 6): `sizes`, two relative sizes
0 < s_1 < s_2 < 1 (1); `s_star` in (0, 1] (1); `f_star` positive and finite (1).
Refuses, naming `where_`, the entry and its value, otherwise.
"""
function check_criteria_values(criteria::AbstractDict, where_::AbstractString)
    check_known_entries(criteria, CRITERIA_ENTRIES; table_name = "criteria")
    for name in CRITERIA_ENTRIES
        haskey(criteria, name) || throw(ArgumentError("$where_: [criteria] has no $name"))
    end
    sizes = criteria["sizes"]
    (
        sizes isa AbstractVector && length(sizes) == 2 && all(x -> x isa Real && !(x isa Bool), sizes) &&
            0 < sizes[1] < sizes[2] < 1
    ) || throw(ArgumentError("$where_: [criteria] sizes = $(repr(sizes)) (1) must be two sizes 0 < s_1 < s_2 < 1"))
    s_star = criteria["s_star"]
    (s_star isa Real && !(s_star isa Bool) && 0 < s_star <= 1) ||
        throw(ArgumentError("$where_: [criteria] s_star = $(repr(s_star)) (1) must be in (0, 1]"))
    f_star = criteria["f_star"]
    (f_star isa Real && !(f_star isa Bool) && isfinite(f_star) && f_star > 0) ||
        throw(ArgumentError("$where_: [criteria] f_star = $(repr(f_star)) (1) must be positive and finite"))
    return (; sizes = Float64[sizes[1], sizes[2]], s_star = Float64(s_star), f_star = Float64(f_star))
end

"""
    report_settings(config::AbstractDict) -> NamedTuple{(:inputs, :criteria, :b_runs)}

The checked settings of a report config: `[inputs]` `design` and `nominal_point` (tracked
paths, relative to the repository), `steady_run` (the run ID of A) and `b_batch` (the
launcher batch holding A and B); `[criteria]` (`check_criteria_values`); `[b_runs]`, the
run ID of each of the 12 B labels. Refuses, naming it, an unknown entry, a missing one and
an empty or `"pending"` ID.
"""
function report_settings(config::AbstractDict)
    check_known_entries(config, TOP_ENTRIES; table_name = "the top level")
    (get(config, "seed", nothing) isa Integer && !(config["seed"] isa Bool)) ||
        throw(ArgumentError("seed = $(repr(get(config, "seed", nothing))) must be an integer"))
    inputs = config_table(config, "inputs")
    check_known_entries(inputs, INPUT_ENTRIES; table_name = "inputs")
    for name in INPUT_ENTRIES
        value = get(inputs, name, nothing)
        (value isa AbstractString && !isempty(value) && value != "pending") ||
            throw(ArgumentError("[inputs] $name = $(repr(value)): name a tracked file or a run"))
    end
    criteria = check_criteria_values(config_table(config, "criteria"), "the report config")
    b_runs = config_table(config, "b_runs")
    check_known_entries(b_runs, B_LABELS; table_name = "b_runs")
    for label in B_LABELS
        value = get(b_runs, label, nothing)
        (value isa AbstractString && !isempty(value) && value != "pending") ||
            throw(ArgumentError("[b_runs] $label = $(repr(value)): name the run of the B member $label"))
    end
    return (; inputs = Dict{String, String}(inputs), criteria, b_runs = Dict{String, String}(b_runs))
end

"""
    check_clean(run_id::AbstractString, provenance::AbstractDict) -> Nothing

Refuse, naming the run, a provenance without `dirty = false` and `on_origin_main = true`.
"""
function check_clean(run_id::AbstractString, provenance::AbstractDict)
    get(provenance, "dirty", nothing) === false ||
        throw(ArgumentError("run $run_id: dirty = $(repr(get(provenance, "dirty", nothing))), not false"))
    get(provenance, "on_origin_main", nothing) === true ||
        throw(ArgumentError("run $run_id: on_origin_main = $(repr(get(provenance, "on_origin_main", nothing))), not true"))
    return nothing
end

"""
    run_parameters(config::AbstractDict) -> Haghpanah2013Parameters

The parameters of a B run config: the Table 6 row at its `[case] P_L` (Pa), with its
`[departures]` applied, as experiments/common/haghpanah2013.jl's `case_parameters` and
`config_departures` build them for experiments/omega_pulse.jl. Refuses a case other than
haghpanah2013 Table 6.
"""
function run_parameters(config::AbstractDict)
    case = config_table(config, "case")
    (get(case, "spec", nothing) == "haghpanah2013" && get(case, "parameter_set", nothing) == "table6") ||
        throw(ArgumentError("[case] must be spec = \"haghpanah2013\", parameter_set = \"table6\", got $(repr(case))"))
    P_L = get(case, "P_L", nothing)
    (P_L isa Real && !(P_L isa Bool)) || throw(ArgumentError("[case] P_L = $(repr(P_L)) must be the evacuation pressure in Pa"))
    p = haghpanah2013_parameters(table6_operating(P_L))
    return first(apply_departures(p, config_departures(config)))
end

"""
    number(row::AbstractDict, column::AbstractString) -> Float64

The number in `column` of a CSV row read as text; refuses a missing column or a cell
that is not a number, naming the column.
"""
function number(row::AbstractDict, column::AbstractString)
    haskey(row, column) || throw(ArgumentError("no column $column"))
    value = tryparse(Float64, row[column])
    value === nothing && throw(ArgumentError("column $column holds $(repr(row[column])), not a number"))
    return value
end

"""
    kept_cycles(rows::AbstractVector{<:AbstractDict}, warmup_cycles::Integer) -> Vector{Tuple{Int, Dict{String, String}}}

The (k, row) pairs of a run's cycles.csv rows, k = cycle - `warmup_cycles` >= 1, in k
order. Refuses rows whose cycles are not 1, 2, ..., n in order, a `warmup` flag that is
not `cycle <= warmup_cycles`, and a run with no cycle after the warm-up.
"""
function kept_cycles(rows::AbstractVector{<:AbstractDict}, warmup_cycles::Integer)
    cycles = [parse(Int, r["cycle"]) for r in rows]
    cycles == collect(1:length(rows)) ||
        throw(ArgumentError("cycles.csv holds the cycles $(cycles), not 1 to $(length(rows)) in order"))
    for (cycle, r) in zip(cycles, rows)
        r["warmup"] == string(cycle <= warmup_cycles) ||
            throw(ArgumentError("cycles.csv cycle $cycle has warmup = $(r["warmup"]), but the warm-up is $warmup_cycles cycles"))
    end
    kept = [(cycle - warmup_cycles, Dict{String, String}(r)) for (cycle, r) in zip(cycles, rows) if cycle > warmup_cycles]
    isempty(kept) && throw(ArgumentError("cycles.csv has no cycle after the $warmup_cycles warm-up cycles"))
    return kept
end

"""
    cycle_metrics(row::AbstractDict, p::Haghpanah2013Parameters) -> NamedTuple{(:E_T, :productivity)}

E_T (J kg^-1) and productivity (mol m^-3 s^-1) of one cycles.csv row: E_T = (E_press +
E_ads + E_bd + E_evac) / (n_evac,CO2 M_CO2), M_CO2 from `p.energy` (M4); productivity =
n_evac,CO2 / (pi r_in^2 L t_cycle) on the bed volume (M5 (a)), t_cycle the sum of the four
realised step durations (U9), through the package's `E_T` and `productivity`.

Ref: [haghpanah2013, Eq. 70], [haghpanah2013, Eq. 71, M5 (a)], [haghpanah2013, M4, U9]
"""
function cycle_metrics(row::AbstractDict, p::Haghpanah2013Parameters)
    E_total = sum(number(row, c) for c in ENERGY_COLUMNS)
    t_cycle = sum(number(row, c) for c in DURATION_COLUMNS)
    n_CO2 = number(row, N_EVAC[1])
    return (; E_T = E_T(E_total, n_CO2, p.energy), productivity = CO2CaptureAdsorptionModels.productivity(n_CO2, p.column, t_cycle))
end

"""
    paired_cycles(changed::AbstractVector{<:AbstractDict}, reference::AbstractVector{<:AbstractDict}, warmup_cycles::Integer) -> Tuple{Vector, Vector}

The kept (k, row) pairs of the two runs (`kept_cycles`), refusing two runs whose k differ.
"""
function paired_cycles(changed::AbstractVector{<:AbstractDict}, reference::AbstractVector{<:AbstractDict}, warmup_cycles::Integer)
    c, r = kept_cycles(changed, warmup_cycles), kept_cycles(reference, warmup_cycles)
    first.(c) == first.(r) ||
        throw(ArgumentError("the changed run has k = $(first.(c)) and the reference k = $(first.(r)); a pair needs the same cycles"))
    return c, r
end

"""
    paired_effects(changed::AbstractVector{<:AbstractDict}, reference::AbstractVector{<:AbstractDict}, p_changed::Haghpanah2013Parameters, p_reference::Haghpanah2013Parameters, warmup_cycles::Integer) -> Vector{NamedTuple}

The paired effects per cycle of two runs' cycles.csv rows (as `read_table` returns them):
one entry per k = cycle - `warmup_cycles` >= 1, with `k`; `dPu`, `dRe`, `dbeta` (1), the
differences changed minus reference of the file's Pu, Re and beta at the same k; the
per-run E_T (J kg^-1) and productivity (mol m^-3 s^-1) of `cycle_metrics` under each run's
parameters and their differences `dE_T`, `dproductivity`. Refuses two runs whose k differ.

Ref: [haghpanah2013, Eq. 70], [haghpanah2013, Eq. 71, M5 (a)], [haghpanah2013, M4, U9]; [mpc-official-runs plan, Sec. 6.2 B]
"""
function paired_effects(
        changed::AbstractVector{<:AbstractDict}, reference::AbstractVector{<:AbstractDict},
        p_changed::Haghpanah2013Parameters, p_reference::Haghpanah2013Parameters, warmup_cycles::Integer,
    )
    c, r = paired_cycles(changed, reference, warmup_cycles)
    effects = NamedTuple[]
    for ((k, chg), (_, ref)) in zip(c, r)
        mc, mr = cycle_metrics(chg, p_changed), cycle_metrics(ref, p_reference)
        entry = (;
            k,
            dPu = number(chg, "Pu") - number(ref, "Pu"),
            dRe = number(chg, "Re") - number(ref, "Re"),
            dbeta = number(chg, "beta") - number(ref, "beta"),
            E_T_changed = mc.E_T, E_T_reference = mr.E_T, dE_T = mc.E_T - mr.E_T,
            productivity_changed = mc.productivity, productivity_reference = mr.productivity,
            dproductivity = mc.productivity - mr.productivity,
        )
        push!(effects, entry)
    end
    return effects
end

"""
    stream_metrics(kept::AbstractVector, p::Haghpanah2013Parameters) -> NamedTuple{(:Pu, :Re, :E_T, :productivity)}

The four metrics of a run over its kept cycles (`kept_cycles`) from the stream totals:
Pu and Re from the summed moles of the extract in evacuation and the CO2 fed in
pressurisation and adsorption; E_T = sum E / (sum n_evac,CO2 M_CO2); productivity =
sum n_evac,CO2 / (pi r_in^2 L sum t_cycle).

Ref: [haghpanah2013, Eqs. 60, 61], [haghpanah2013, Eq. 70], [haghpanah2013, Eq. 71, M5 (a)], [haghpanah2013, M4, U9]; [decision 3 of 2026-12-30]
"""
function stream_metrics(kept::AbstractVector, p::Haghpanah2013Parameters)
    total = column -> sum(number(row, column) for (_, row) in kept)
    n_evac = (total(N_EVAC[1]), total(N_EVAC[2]))
    E_total = sum(total(c) for c in ENERGY_COLUMNS)
    t_total = sum(total(c) for c in DURATION_COLUMNS)
    return (;
        Pu = CO2CaptureAdsorptionModels.purity(n_evac),
        Re = CO2CaptureAdsorptionModels.recovery(n_evac[1], total(N_FED[1]), total(N_FED[2])),
        E_T = E_T(E_total, n_evac[1], p.energy),
        productivity = CO2CaptureAdsorptionModels.productivity(n_evac[1], p.column, t_total),
    )
end

"""
    cumulative_effects(changed::AbstractVector{<:AbstractDict}, reference::AbstractVector{<:AbstractDict}, p_changed::Haghpanah2013Parameters, p_reference::Haghpanah2013Parameters, warmup_cycles::Integer) -> NamedTuple

The cumulative effects of a pair over cycles k = 1..K (decision 3 of 2026-12-30): each
metric of each run from its stream totals (`stream_metrics`), then the difference changed
minus reference. Fields `Pu_changed`, `Pu_reference`, `dPu`, and likewise `Re` (1), `E_T`
(J kg^-1) and `productivity` (mol m^-3 s^-1). Refuses two runs whose k differ.

Ref: [haghpanah2013, Eqs. 60, 61], [haghpanah2013, Eq. 70], [haghpanah2013, Eq. 71, M5 (a)], [haghpanah2013, M4, U9]; [decision 3 of 2026-12-30]
"""
function cumulative_effects(
        changed::AbstractVector{<:AbstractDict}, reference::AbstractVector{<:AbstractDict},
        p_changed::Haghpanah2013Parameters, p_reference::Haghpanah2013Parameters, warmup_cycles::Integer,
    )
    c, r = paired_cycles(changed, reference, warmup_cycles)
    mc, mr = stream_metrics(c, p_changed), stream_metrics(r, p_reference)
    return (;
        Pu_changed = mc.Pu, Pu_reference = mr.Pu, dPu = mc.Pu - mr.Pu,
        Re_changed = mc.Re, Re_reference = mr.Re, dRe = mc.Re - mr.Re,
        E_T_changed = mc.E_T, E_T_reference = mr.E_T, dE_T = mc.E_T - mr.E_T,
        productivity_changed = mc.productivity, productivity_reference = mr.productivity,
        dproductivity = mc.productivity - mr.productivity,
    )
end

"""
    cycle1_floor(dm1_T::Real, dm1_floor::Real) -> Real

B's cycle-1 floor of a metric (ID3): |dm_1^{T*} - dm_1^{1e-8}|, the cycle-1 effects of the
larger + pulse at T* and at the floor tolerance, each against the reference at its own
tolerance.

Ref: [D016 construction]; [mpc-official-runs plan, Sec. 6.2 B, amended 2026-12-23]
"""
cycle1_floor(dm1_T::Real, dm1_floor::Real) = abs(dm1_T - dm1_floor)

"""
    steady_floor(dm_T::Real, dm_floor::Real) -> Real

A's floor phi_A of a metric: |dm^{T*} - dm^{1e-8}|, the steady differences of the larger
+ perturbation at T* and at the floor tolerance, each against the nominal at its own
tolerance.

Ref: [D016 construction]; [mpc-official-runs plan, Sec. 6.2 A, amended 2026-12-23, decision 5 (a)]
"""
steady_floor(dm_T::Real, dm_floor::Real) = abs(dm_T - dm_floor)

"""
    two_size_ratio(e_small::Real, e_large::Real, phi::Real) -> NamedTuple{(:rho, :lower, :upper)}

The two-size ratio rho = e_large / e_small of a cycle-1 effect and its floor interval
[(|e_large| - phi) / (|e_small| + phi), (|e_large| + phi) / (|e_small| - phi)], reported
with no criterion (C2.1 as amended 2026-12-23). The lower end is written as computed
(it can be negative); the upper end is "unbounded" when |e_small| <= phi. A quotient whose
divisor is zero is `nothing` (not computed).

Ref: [mpc-official-runs plan, Sec. 6.2 C2.1, amended 2026-12-23 (decision 2 (b))]
"""
function two_size_ratio(e_small::Real, e_large::Real, phi::Real)
    rho = e_small == 0 ? nothing : e_large / e_small
    lower = abs(e_small) + phi == 0 ? nothing : (abs(e_large) - phi) / (abs(e_small) + phi)
    upper = abs(e_small) <= phi ? "unbounded" : (abs(e_large) + phi) / (abs(e_small) - phi)
    return (; rho, lower, upper)
end

"""
    c21_lever(dPu1::AbstractDict, dPu_sus::AbstractDict, phi_B::Real, phi_A::Real, s_star::Real) -> NamedTuple{(:cases, :confirmed)}

C2.1 for one lever over its 4 (size, sign) cases, `dPu1` (B's cycle-1 purity effects,
1) and `dPu_sus` (A's sustained purity effects on the plant column at the same relative
perturbation, 1), both keyed by (size, sign), sign "p" or "m". Per case, in this order:
"sustained sign unresolved" if |dPu_sus| <= `phi_A` (no share is computed); "unresolved" if
|dPu1| <= `phi_B` at either size for that sign; "opposite sign" if dPu1 and dPu_sus differ
in sign; otherwise "pass" if the share dPu1 / dPu_sus >= `s_star`, else "fail". The lever is
confirmed iff all 4 cases pass. Returns `cases[(size, sign)]` with `status` and `share`
(`nothing` when not computed). Refuses a case set that is not 2 sizes x 2 signs in both.

Ref: [mpc-official-runs plan, Sec. 6.2 C2.1, amended 2026-12-23 (decisions 1 (a), 2 (b), 5 (a))]
"""
function c21_lever(dPu1::AbstractDict, dPu_sus::AbstractDict, phi_B::Real, phi_A::Real, s_star::Real)
    keys1 = sort!(collect(keys(dPu1)))
    sizes = sort!(unique(first.(keys1)))
    expected = sort!([(s, g) for s in sizes for g in ("p", "m")])
    (length(sizes) == 2 && keys1 == expected && sort!(collect(keys(dPu_sus))) == expected) || throw(
        ArgumentError("C2.1 needs the 4 cases (2 sizes x signs p, m) in both effects, got $(keys1) and $(sort!(collect(keys(dPu_sus))))"),
    )
    cases = Dict{Tuple{Float64, String}, NamedTuple{(:status, :share), Tuple{String, Union{Nothing, Float64}}}}()
    for (size, g) in expected
        d1, sus = dPu1[(size, g)], dPu_sus[(size, g)]
        if abs(sus) <= phi_A
            cases[(size, g)] = (; status = "sustained sign unresolved", share = nothing)
            continue
        end
        share = Float64(d1 / sus)
        status = if any(abs(dPu1[(s, g)]) <= phi_B for s in sizes)
            "unresolved"
        elseif sign(d1) != sign(sus)
            "opposite sign"
        elseif share >= s_star
            "pass"
        else
            "fail"
        end
        cases[(size, g)] = (; status, share)
    end
    return (; cases, confirmed = all(c.status == "pass" for c in values(cases)))
end

"""
    c23_case(S_PI::Real, S_PH::Real, phi_A_PI::Real, phi_A_PH::Real, size::Real, f_star::Real) -> String

C2.3's sustained clause for one (size, sign) on the plant column: the sensitivities per
relative change of purity to P_I (`S_PI`) and to P_H on the molar basis (`S_PH`), 1, with
their floors phi_A (1) and the relative size `size` > 0 (1). "unresolved" if either |S| is
at or below its floor phi_A / size; otherwise "pass" iff |S_PI| >= `f_star` |S_PH|, else
"fail".

Ref: [mpc-official-runs plan, Sec. 6.2 C2.3, amended 2026-12-23 (decisions 4 (a), 5 (a))]
"""
function c23_case(S_PI::Real, S_PH::Real, phi_A_PI::Real, phi_A_PH::Real, size::Real, f_star::Real)
    size > 0 || throw(ArgumentError("C2.3: size = $size (1) must be positive"))
    (abs(S_PI) <= phi_A_PI / size || abs(S_PH) <= phi_A_PH / size) && return "unresolved"
    return abs(S_PI) >= f_star * abs(S_PH) ? "pass" : "fail"
end

"""
    c23(cases::AbstractVector{<:AbstractString}) -> String

C2.3's sustained clause over its 4 cases (`c23_case`): "fail" if any case fails, else
"unresolved" if any is unresolved, else "pass". Refuses a list that is not 4 outcomes.

Ref: [mpc-official-runs plan, Sec. 6.2 C2.3, amended 2026-12-23 (decision 4 (a))]
"""
function c23(cases::AbstractVector{<:AbstractString})
    (length(cases) == 4 && all(c -> c in ("pass", "fail", "unresolved"), cases)) ||
        throw(ArgumentError("C2.3 needs 4 case outcomes (pass, fail, unresolved), got $(repr(cases))"))
    any(==("fail"), cases) && return "fail"
    any(==("unresolved"), cases) && return "unresolved"
    return "pass"
end

"""
    deferred_rows() -> Vector{Vector{Any}}

The criteria.csv rows of the clauses deferred by the plan (Sec. 6.2, amended 2026-12-23):
C2.2, C2.3's cycle-2 clause and C2.4, with a status and no verdict, value or limit.

Ref: [mpc-official-runs plan, Sec. 6.2 bullet 3, amended 2026-12-23 (decision 4 (a))]
"""
deferred_rows() = Vector{Any}[
    Any["C2.2", DEFERRED, nothing, nothing, "P_L's deferral rests on scope and the bound argument (plan Sec. 6.2)"],
    Any["C2.3 cycle 2", DEFERRED, nothing, nothing, NOT_MEASURED],
    Any["C2.4", DEFERRED, nothing, nothing, "D011 not measured; anchored-evacuation helper deferred (plan Sec. 6.2)"],
]

"""
    b_record(root::AbstractString, batch::NamedTuple, label::AbstractString, run_id::AbstractString) -> NamedTuple

The B run `label` of `batch` under `root`: its batch member `ia_b_<label>-r1`
(`batch_run`), which must be the run `run_id` of the report config, finished on a clean
tree on origin/main, with its config.toml, omega.toml, cycles.csv rows and parameters.
"""
function b_record(root::AbstractString, batch::NamedTuple, label::AbstractString, run_id::AbstractString)
    member = "ia_b_$(label)" * REPLICATE_SUFFIX
    run = batch_run(root, batch, member)
    run.run_id == run_id ||
        throw(ArgumentError("[b_runs] $label = $run_id, but the batch $(batch.id)'s member $member is the run $(run.run_id)"))
    check_clean(run.run_id, run.provenance)
    files = Dict{String, String}()
    for name in ("config.toml", "omega.toml", "cycles.csv")
        files[name] = joinpath(run.directory, name)
        isfile(files[name]) || throw(ArgumentError("run $(run.run_id): no $name"))
    end
    config = TOML.parsefile(files["config.toml"])
    return (;
        label = String(label), run_id = run.run_id, config, omega = TOML.parsefile(files["omega.toml"]),
        rows = read_table(files["cycles.csv"]; complete = true), p = run_parameters(config),
    )
end

"""
    check_b_runs(b::AbstractDict, sizes::AbstractVector{<:Real}) -> NamedTuple{(:warmup_cycles, :K)}

The checks of B's 12 runs `b` (label => `b_record`) against the reference and their
pairs (plan Sec. 6.2 B; decision 1 of 2026-12-30). Each run's omega.toml must name the
kind, lever and floor flag of its label and its config's `[omega] nonlinear_tolerance`;
outside `[omega]` its config must equal the reference's; its warm-up (`warmup_cycles`,
`newton_start_state_sha256`, `cycle1_start_state_sha256`) and `K` must be the reference's;
a pulse must be at its reference's cycle tolerance, with `delta` = s x the nominal decision
of the reference's parameters (s for t_ads, Pa for P_I), bitwise, s = sign x `sizes[z]`.
Refuses, naming the run and the entry, otherwise. Returns the common warm-up length and K.
"""
function check_b_runs(b::AbstractDict, sizes::AbstractVector{<:Real})
    reference = b["reference"]
    strip_omega = config -> Dict(k => v for (k, v) in config if k != "omega")
    reference_config = strip_omega(reference.config)
    for label in B_LABELS
        run = b[label]
        parts = b_parts(label)
        omega = run.omega
        expected = (; kind = parts.kind, lever = parts.kind == "reference" ? "none" : parts.lever, floor = parts.floor)
        for (key, value) in pairs(expected)
            get(omega, String(key), nothing) == value ||
                throw(ArgumentError("run $(run.run_id): omega.toml $key = $(repr(get(omega, String(key), nothing))), the B member $label needs $(repr(value))"))
        end
        tolerance = get(get(run.config, "omega", Dict()), "nonlinear_tolerance", nothing)
        get(omega, "cycle_nonlinear_tolerance", nothing) == tolerance || throw(
            ArgumentError(
                "run $(run.run_id): omega.toml cycle_nonlinear_tolerance = $(repr(get(omega, "cycle_nonlinear_tolerance", nothing))), its config's [omega] nonlinear_tolerance = $(repr(tolerance))",
            ),
        )
        differing = sort!([k for k in union(keys(reference_config), keys(strip_omega(run.config))) if !isequal(get(reference_config, k, nothing), get(run.config, k, nothing))])
        isempty(differing) || throw(
            ArgumentError("run $(run.run_id): config.toml differs from the reference run $(reference.run_id) outside [omega] in: $(join(differing, ", "))"),
        )
        for key in ("warmup_cycles", "newton_start_state_sha256", "cycle1_start_state_sha256", "K")
            isequal(get(omega, key, nothing), get(reference.omega, key, nothing)) || throw(
                ArgumentError(
                    "run $(run.run_id): omega.toml $key = $(repr(get(omega, key, nothing))), the reference run $(reference.run_id) has $(repr(get(reference.omega, key, nothing)))",
                ),
            )
        end
        pair = b[reference_label(label)]
        isequal(omega["cycle_nonlinear_tolerance"], pair.omega["cycle_nonlinear_tolerance"]) || throw(
            ArgumentError(
                "run $(run.run_id): cycle nonlinear_tolerance $(omega["cycle_nonlinear_tolerance"]) differs from that of its reference run $(pair.run_id), $(pair.omega["cycle_nonlinear_tolerance"])",
            ),
        )
        if parts.kind == "pulse"
            u = nominal_decision(reference.p)
            s = parts.sigma * sizes[parts.z]
            delta = s * (parts.lever == "t_ads" ? u.t_ads : u.P_I)
            unit = parts.lever == "t_ads" ? "s" : "Pa"
            got = get(omega, "delta", nothing)
            (got isa Real && got === delta) || throw(
                ArgumentError("run $(run.run_id): omega.toml delta = $(repr(got)) $unit, not s x u_nom = $s x nominal $(parts.lever) of the reference run $(reference.run_id) = $delta $unit"),
            )
        end
    end
    warmup_cycles, K = reference.omega["warmup_cycles"], reference.omega["K"]
    (warmup_cycles isa Integer && K isa Integer && K >= 2) ||
        throw(ArgumentError("run $(reference.run_id): omega.toml warmup_cycles = $(repr(warmup_cycles)), K = $(repr(K)); effects.csv needs K >= 2"))
    return (; warmup_cycles, K)
end

"""
    check_same_point(a_run::AbstractString, a_config::AbstractDict, reference::NamedTuple) -> Nothing

Refuse, naming both runs and the table, an A run whose config.toml `[case]` (without its
`nominal`, the snapshot path that A resolves at run time) or `[departures]` differs from
that of the B reference run `reference` (`b_record`), so that C2.1's share takes its
cycle-1 and sustained effects at one nominal point (plan Sec. 6.2; decision 1 (a)).
"""
function check_same_point(a_run::AbstractString, a_config::AbstractDict, reference::NamedTuple)
    a_case = Dict(k => v for (k, v) in get(a_config, "case", Dict{String, Any}()) if k != "nominal")
    b_tables = (; case = get(reference.config, "case", nothing), departures = get(reference.config, "departures", nothing))
    a_tables = (; case = a_case, departures = get(a_config, "departures", nothing))
    for name in (:case, :departures)
        isequal(a_tables[name], b_tables[name]) || throw(
            ArgumentError(
                "run $a_run: config.toml [$name] = $(repr(a_tables[name])) is not the B reference run $(reference.run_id)'s [$name] = $(repr(b_tables[name])); C2.1 needs one nominal point",
            ),
        )
    end
    return nothing
end

"""
    a_rows(run_id::AbstractString, path::AbstractString, sizes::AbstractVector{<:Real}) -> Vector{NamedTuple}

The rows of A's sensitivities.csv at `path`, by the columns experiments/input_authority_steady.jl
writes: `column`, `input` ("nominal" for a nominal row), `basis`, `size`, `sign` (+1, -1;
0 for a nominal), `s`, `floor`, `solve`, and per metric m(s) and m(0) (`values[metric] =
(m, m0)`). Refuses, naming the run and the solve, a row that did not converge, a basis
other than M5 (a), a perturbation whose size is not one of `sizes` or whose s is not
sign x size, and an m(0) that is not the m of the nominal row of the same column and
tolerance.
"""
function a_rows(run_id::AbstractString, path::AbstractString, sizes::AbstractVector{<:Real})
    rows = map(read_table(path; complete = true)) do row
        solve = row["solve"]
        row["converged"] == "true" || throw(ArgumentError("run $run_id: sensitivities.csv solve $solve has converged = $(row["converged"])"))
        row["productivity_basis"] == PRODUCTIVITY_BASIS ||
            throw(ArgumentError("run $run_id: sensitivities.csv solve $solve has productivity_basis $(repr(row["productivity_basis"]))"))
        row["floor"] in ("true", "false") || throw(ArgumentError("run $run_id: sensitivities.csv solve $solve has floor = $(row["floor"])"))
        size, sign, s = number(row, "size"), parse(Int, row["sign"]), number(row, "s")
        if row["input"] != "nominal"
            (size in sizes && sign in (1, -1) && s === sign * size) || throw(
                ArgumentError("run $run_id: sensitivities.csv solve $solve has size $size, sign $sign, s $s; the sizes are $(sizes)"),
            )
        end
        values = Dict(m => (number(row, m), number(row, m * "_nominal")) for (m, _) in METRICS)
        (; solve, column = row["column"], input = row["input"], basis = row["basis"], size, sign, s, floor = row["floor"] == "true", values)
    end
    for r in rows
        r.column in COLUMNS || throw(ArgumentError("run $run_id: sensitivities.csv solve $(r.solve) has column $(repr(r.column))"))
        nominal = [n for n in rows if n.input == "nominal" && n.column == r.column && n.floor == r.floor]
        length(nominal) == 1 || throw(
            ArgumentError("run $run_id: sensitivities.csv has $(length(nominal)) nominal rows for the $(r.column) column$(r.floor ? " floor" : ""), not 1"),
        )
        for (m, _) in METRICS
            r.values[m][2] === only(nominal).values[m][1] || throw(
                ArgumentError("run $run_id: sensitivities.csv solve $(r.solve): $(m)_nominal is not the $m of the nominal row of its column and tolerance"),
            )
        end
    end
    return rows
end

"""
    a_row(rows::AbstractVector, run_id::AbstractString, column::AbstractString, input::AbstractString, basis::AbstractString, size::Real, sign::Integer, floor::Bool) -> NamedTuple

The one row of A (`a_rows`) of a perturbation; refuses, naming the run, none or more than one.
"""
function a_row(
        rows::AbstractVector, run_id::AbstractString, column::AbstractString, input::AbstractString, basis::AbstractString,
        size::Real, sign::Integer, floor::Bool,
    )
    found = [r for r in rows if (r.column, r.input, r.basis, r.size, r.sign, r.floor) == (column, input, basis, size, sign, floor)]
    length(found) == 1 || throw(
        ArgumentError(
            "run $run_id: sensitivities.csv has $(length(found)) $(floor ? "floor" : "T*") rows for $input (basis $(repr(basis))) on the $column column at size $size, sign $sign, not 1",
        ),
    )
    return only(found)
end

"""
    a_delta(row::NamedTuple, metric::AbstractString) -> Float64

m(s) - m(0) of `metric` in the A row `row`, against the nominal of its column and tolerance.
"""
a_delta(row::NamedTuple, metric::AbstractString) = row.values[metric][1] - row.values[metric][2]

"""
    a_floors(rows::AbstractVector, run_id::AbstractString, sizes::AbstractVector{<:Real}) -> Dict{Tuple{String, String, String, String}, Float64}

phi_A per (column, input, basis, metric) of the `FLOOR_INPUTS` (`steady_floor`), from the
larger + perturbation at T* and its floor row. Refuses, naming the run, a missing row.
"""
function a_floors(rows::AbstractVector, run_id::AbstractString, sizes::AbstractVector{<:Real})
    floors = Dict{Tuple{String, String, String, String}, Float64}()
    for column in COLUMNS, (input, basis) in FLOOR_INPUTS
        T = a_row(rows, run_id, column, input, basis, sizes[2], 1, false)
        F = a_row(rows, run_id, column, input, basis, sizes[2], 1, true)
        for (m, _) in METRICS
            floors[(column, input, basis, m)] = steady_floor(a_delta(T, m), a_delta(F, m))
        end
    end
    return floors
end

"""
    summary_rows(rows::AbstractVector, floors::AbstractDict) -> Vector{Vector{Any}}

sensitivities_summary.csv: per T* perturbation of A (`a_rows`), in solve order, its input,
basis, size, sign ("p", "m") and column; per metric the difference, S = difference / s
(per relative change), and for the floored inputs phi_A, phi_A / size and whether
|difference| > phi_A (empty otherwise); the productivity basis.
"""
function summary_rows(rows::AbstractVector, floors::AbstractDict)
    return map([r for r in rows if !r.floor && r.input != "nominal"]) do r
        cells = Any[r.input, r.basis, r.size, sign_name(r.sign), r.column]
        for (m, _) in METRICS
            d = a_delta(r, m)
            phi = get(floors, (r.column, r.input, r.basis, m), nothing)
            append!(cells, Any[d, d / r.s, phi, phi === nothing ? nothing : phi / r.size, phi === nothing ? nothing : abs(d) > phi])
        end
        push!(cells, PRODUCTIVITY_BASIS)
        cells
    end
end

"""
    criteria_rows(c21::AbstractDict, c23_plant::AbstractVector, c23_controller::AbstractVector, criteria::NamedTuple) -> Vector{Vector{Any}}

criteria.csv: C2.1 per lever (`c21`, lever => (result of `c21_lever`, its floors and
effects)) and its 4 cases; C2.2; C2.3's sustained clause on the plant column and its
4 cases, the controller column's 4 cases (reported); C2.3's cycle-2 clause and C2.4
(`deferred_rows`).
"""
function criteria_rows(c21::AbstractDict, c23_plant::AbstractVector, c23_controller::AbstractVector, criteria::NamedTuple)
    deferred = deferred_rows()
    rows = Vector{Any}[]
    for (_, lever) in LEVERS
        (; result, phi_B, phi_A, dPu1, dPu_sus) = c21[lever]
        push!(
            rows, Any[
                "C2.1 $lever", result.confirmed ? "confirmed" : "not confirmed", nothing, criteria.s_star,
                "share = dPu_1 (B) / dPu_sus (A, plant); phi_Pu_1 = $phi_B, phi_A = $phi_A",
            ],
        )
        for size in criteria.sizes, sign in ("p", "m")
            case = result.cases[(size, sign)]
            push!(rows, Any["C2.1 $lever case $(size) $(sign)", case.status, case.share, criteria.s_star, "dPu_1 = $(dPu1[(size, sign)]); dPu_sus = $(dPu_sus[(size, sign)])"])
        end
    end
    push!(rows, deferred[1])
    push!(rows, Any["C2.3 sustained", c23([c.status for c in c23_plant]), nothing, criteria.f_star, "|S_P_I| >= f_star |S_P_H,molar| on the plant column at all 4 cases"])
    for c in c23_plant
        push!(rows, Any["C2.3 sustained case $(c.size) $(c.sign)", c.status, c.ratio, criteria.f_star, c.detail])
    end
    for c in c23_controller
        push!(rows, Any["C2.3 controller case $(c.size) $(c.sign)", "reported", c.ratio, criteria.f_star, c.detail])
    end
    push!(rows, deferred[2], deferred[3])
    return rows
end

"""
    c23_cases(rows::AbstractVector, floors::AbstractDict, run_id::AbstractString, column::AbstractString, criteria::NamedTuple) -> Vector{NamedTuple}

The 4 (size, sign) cases of C2.3's sustained clause on `column`: the purity sensitivities
per relative change to P_I and to P_H (molar), their floors, the outcome (`c23_case`) and
|S_P_I| / |S_P_H| where the case is resolved (empty otherwise).
"""
function c23_cases(rows::AbstractVector, floors::AbstractDict, run_id::AbstractString, column::AbstractString, criteria::NamedTuple)
    cases = NamedTuple[]
    for size in criteria.sizes, sign in ("p", "m")
        sigma = sign == "p" ? 1 : -1
        PI, PH = a_row(rows, run_id, column, "P_I", "", size, sigma, false), a_row(rows, run_id, column, "P_H", "molar", size, sigma, false)
        S_PI, S_PH = a_delta(PI, "purity") / PI.s, a_delta(PH, "purity") / PH.s
        phi_PI, phi_PH = floors[(column, "P_I", "", "purity")], floors[(column, "P_H", "molar", "purity")]
        status = c23_case(S_PI, S_PH, phi_PI, phi_PH, size, criteria.f_star)
        ratio = status == "unresolved" ? nothing : abs(S_PI) / abs(S_PH)
        detail = "S_P_I = $S_PI; S_P_H,molar = $S_PH; phi_A/s = $(phi_PI / size), $(phi_PH / size)"
        push!(cases, (; size, sign, status, ratio, detail))
    end
    return cases
end

"""
    main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root()) -> String

Write the report of the config at `config_path` (`report_settings`) into a new run
directory under `root` and return it. The batch `[inputs] b_batch` must hold the steady
run (member `input_authority_steady-r1`, the run `[inputs] steady_run`) and the 12 B runs
(members `ia_b_<label>-r1`, the runs of `[b_runs]`), each finished on a clean tree on
origin/main. The report config's `[criteria]` must equal the A run's config.toml
`[criteria]`, bitwise; the B runs pass `check_b_runs`; A and the B reference are at one
nominal point (`check_same_point`); A's sensitivities.csv holds the nominal and floor
rows. Every check happens before the run directory is made.
"""
function main(config_path::AbstractString; root::AbstractString = results_root(), repository::AbstractString = package_root())
    config = TOML.parsefile(config_path)
    settings = report_settings(config)
    apply_execution(config)
    tracked = [settings.inputs["design"], settings.inputs["nominal_point"]]
    foreach(path -> tracked_file(repository, path), tracked)
    batch = load_batch(root, settings.inputs["b_batch"])
    criteria = settings.criteria

    steady = batch_run(root, batch, STEADY_LABEL)
    steady.run_id == settings.inputs["steady_run"] || throw(
        ArgumentError("[inputs] steady_run = $(settings.inputs["steady_run"]), but the batch $(batch.id)'s member $STEADY_LABEL is the run $(steady.run_id)"),
    )
    check_clean(steady.run_id, steady.provenance)
    steady_config = joinpath(steady.directory, "config.toml")
    isfile(steady_config) || throw(ArgumentError("run $(steady.run_id): no config.toml"))
    a_config = TOML.parsefile(steady_config)
    a_criteria = get(a_config, "criteria", nothing)
    a_criteria isa AbstractDict || throw(ArgumentError("run $(steady.run_id): config.toml has no [criteria]"))
    a_values = check_criteria_values(a_criteria, "run $(steady.run_id)")
    for name in CRITERIA_ENTRIES
        isequal(getfield(a_values, Symbol(name)), getfield(criteria, Symbol(name))) || throw(
            ArgumentError("run $(steady.run_id): [criteria] $name = $(repr(getfield(a_values, Symbol(name)))) (1), the report config says $(repr(getfield(criteria, Symbol(name))))"),
        )
    end
    rows = a_rows(steady.run_id, joinpath(steady.directory, "sensitivities.csv"), criteria.sizes)
    floors = a_floors(rows, steady.run_id, criteria.sizes)

    b = Dict(label => b_record(root, batch, label, settings.b_runs[label]) for label in B_LABELS)
    (; warmup_cycles, K) = check_b_runs(b, criteria.sizes)
    check_same_point(steady.run_id, a_config, b["reference"])
    effects = Dict{String, Any}()
    for label in B_LABELS
        b_parts(label).kind == "pulse" || continue
        changed, reference = b[label], b[reference_label(label)]
        paired = paired_effects(changed.rows, reference.rows, changed.p, reference.p, warmup_cycles)
        length(paired) == K || throw(ArgumentError("run $(changed.run_id): $(length(paired)) cycles after the warm-up, omega.toml says K = $K"))
        effects[label] = (; paired, cumulative = cumulative_effects(changed.rows, reference.rows, changed.p, reference.p, warmup_cycles))
    end

    c21 = Dict{String, Any}()
    for (code, lever) in LEVERS
        T, F = effects["pulse_$(code)_l_p"].paired[1], effects["floor_pulse_$(code)_l_p"].paired[1]
        phi_B, phi_Re = cycle1_floor(T.dPu, F.dPu), cycle1_floor(T.dRe, F.dRe)
        dPu1, dPu_sus = Dict{Tuple{Float64, String}, Float64}(), Dict{Tuple{Float64, String}, Float64}()
        for (z, size) in enumerate(criteria.sizes), sign in ("p", "m")
            dPu1[(size, sign)] = effects["pulse_$(code)_$(("s", "l")[z])_$(sign)"].paired[1].dPu
            dPu_sus[(size, sign)] = a_delta(a_row(rows, steady.run_id, "plant", lever, "", size, sign == "p" ? 1 : -1, false), "purity")
        end
        phi_A = floors[("plant", lever, "", "purity")]
        c21[lever] = (; result = c21_lever(dPu1, dPu_sus, phi_B, phi_A, criteria.s_star), phi_B, phi_Re, phi_A, dPu1, dPu_sus)
    end

    effect_rows = Vector{Any}[]
    for label in B_LABELS
        parts = b_parts(label)
        parts.kind == "pulse" || continue
        (; paired, cumulative) = effects[label]
        size, sign = criteria.sizes[parts.z], sign_name(parts.sigma)
        floor_cells = if parts.floor
            fill(nothing, 5)
        else
            lever = c21[parts.lever]
            ratio = two_size_ratio(lever.dPu1[(criteria.sizes[1], sign)], lever.dPu1[(criteria.sizes[2], sign)], lever.phi_B)
            Any[lever.phi_B, lever.phi_Re, ratio.rho, ratio.lower, ratio.upper]
        end
        push!(
            effect_rows, Any[
                parts.lever, size, sign, parts.floor, b[label].run_id, b[reference_label(label)].run_id,
                paired[1].dPu, paired[2].dPu, cumulative.dPu, paired[1].dRe, paired[2].dRe, cumulative.dRe,
                paired[1].dbeta, paired[2].dbeta, paired[1].dE_T, paired[2].dE_T, cumulative.dE_T,
                paired[1].dproductivity, paired[2].dproductivity, cumulative.dproductivity, floor_cells..., PRODUCTIVITY_BASIS,
            ],
        )
    end
    c23_plant = c23_cases(rows, floors, steady.run_id, "plant", criteria)
    c23_controller = c23_cases(rows, floors, steady.run_id, "controller", criteria)

    run = start_run(
        "input_authority_report", config_path; root, repository,
        purpose = "report of item 2, input authority at the nominal point; reads finished runs, not a model run",
    )
    entries = Dict{String, Any}(
        "results_root" => abspath(root), "steady_run" => steady.run_id, "b_batch" => batch.id,
        "b_runs" => Dict{String, Any}(label => b[label].run_id for label in B_LABELS),
        "criteria" => Dict{String, Any}("sizes" => criteria.sizes, "s_star" => criteria.s_star, "f_star" => criteria.f_star),
        "warmup_cycles" => warmup_cycles, "K" => K,
    )
    write_output(run, "inputs.toml", inputs_text(repository, tracked; entries))
    write_output(run, "effects.csv", csv_text(EFFECTS_HEADER, effect_rows))
    write_output(run, "sensitivities_summary.csv", csv_text(SUMMARY_HEADER, summary_rows(rows, floors)))
    write_output(run, "criteria.csv", csv_text(CRITERIA_HEADER, criteria_rows(c21, c23_plant, c23_controller, criteria)))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/input_authority_report.jl <config.toml>")
    main(only(ARGS))
end
