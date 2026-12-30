# Fixtures of the item 2 report tests (test/input_authority_report.jl; docs/plans/
# mpc-official-runs.md, Sec. 6.2 with its amendment of 2026-12-23 and the decisions of
# 2026-12-30): a throwaway git repository holding copies of the tracked inputs
# (tools/input_authority_design.toml, tools/mpc_nominal_point.toml), a copy of the report's
# smoke config, and a results root with one fabricated steady run (A: config.toml with
# [criteria], provenance.toml, sensitivities.csv), the 12 one-cycle runs of B
# (config.toml, provenance.toml, omega.toml, cycles.csv, as experiments/omega_pulse.jl
# writes them) and the launcher batch.toml that names them, all under a directory the
# caller makes with mktempdir(). Holds no test sets.
#
# Every amount is dyadic, so every sum the report forms over a run's cycles is exact and
# each expected difference is the closed form evaluated exactly.
# B, cycle k >= 1 of a run: CO2 fed 4 mol in pressurisation and 12 mol in adsorption
# (n_fed = 16 mol); raffinate CO2 2 mol, blowdown CO2 1 mol; extract 8 mol in all, of
# which 8 Pu are CO2, so Pu = n_evac,CO2 / 8, Re = n_evac,CO2 / 16 and
# beta = (16 - 8 Pu - 3) / 16 hold exactly for the Pu, Re and beta columns written. The
# reference has Pu_k = 3/4 + k 2^-10. A pulse of lever l (t_ads: c_l = 2^-8; P_I: 2^-10),
# size code z (1 small, 2 large) and sign sigma adds sigma z c_l 2^(-4(k-1)) to Pu_k. The
# floor reference adds 2^-20 to Pu_k and a floor pulse 2^-20 + 2^-22, so the cycle-1 floor
# of either lever is phi_Pu = 2^-22 (phi_Re = 2^-23). The warm-up cycles have Pu = 1/2.
# Step energies (J) and durations (s) are dyadic and non-negative; a pulse changes E_ads
# in cycle 1, a t_ads pulse also the adsorption duration.
# A, every T* row: m(s) = m(0) + sigma z g, s = sigma IAR_SIZES[z], with the gain g of
# the (input, basis, column, metric) below, so that S = g / IAR_SIZES[1] for both sizes.
# The floor nominal adds a sixteenth of the metric's floor shift to m(0); the floor rows
# (larger + perturbation of t_ads, P_I and P_H molar, per column) add the shift and its
# sixteenth to m(s), so phi_A is that shift. The share of C2.1 is then 1/2 for t_ads
# (2^-8 against 2^-7) and 1/4 for P_I (2^-10 against 2^-8), and C2.3's ratio
# |S_PI| / |S_PH,molar| is 2 exactly.
@isdefined(ri_write_toml) || include("report_inputs_helpers.jl")
@isdefined(test_repository) || include("runs_helpers.jl")
@isdefined(shared_sandbox) || include("sandbox.jl")
using CO2CaptureAdsorptionModels
using TOML

if !@isdefined(IAR_SCRIPT)
    const IAR_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "input_authority_report.jl")
    const IAR_SMOKE_CONFIG = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "input_authority_report_smoke.toml")
    # The B configs of the fixture are item 6's nominal reference with their own [run] and
    # [omega]: the tables IA1 (g) makes the generated B reference equal to.
    const IAR_B_SOURCE = joinpath(
        pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "omega", "c1", "om_c1_l100_on_reference.toml",
    )
    const IAR_TRACKED = ("tools/input_authority_design.toml", "tools/mpc_nominal_point.toml")
    const IAR_COMMIT = "0123456789abcdef0123456789abcdef01234567"
    # Not prefixed input_authority_report: iar_report_runs counts the directories with that prefix.
    const IAR_BATCH = "ia_report_smoke_batch"
    const IAR_STEADY_RUN = "input_authority_steady_report_smoke_fixture"
    const IAR_STEADY_LABEL = "input_authority_steady-r1"
    # Dyadic sizes, so that S = Delta/s and phi_A/s are exact (plan item 2 re-check C4).
    const IAR_SIZES = [2.0^-4, 2.0^-3]
    const IAR_S_STAR = 0.5
    const IAR_F_STAR = 2.0
    const IAR_WARMUP = 2
    const IAR_K = 3
    # (stem code, lever) of B's two levers, and the cycle-1 purity effect c_l per unit z.
    const IAR_LEVERS = (("tads", "t_ads"), ("pi", "P_I"))
    const IAR_CYCLE1 = Dict("tads" => 2.0^-8, "pi" => 2.0^-10)
    const IAR_FLOOR_REFERENCE_SHIFT = 2.0^-20
    const IAR_FLOOR_PULSE_SHIFT = 2.0^-20 + 2.0^-22
    const IAR_PHI_B = 2.0^-22
    const IAR_B_LABELS = [
        "reference"; "floor_reference";
        ["pulse_$(code)_$(size)_$(sign)" for (code, _) in IAR_LEVERS for size in ("s", "l") for sign in ("p", "m")];
        "floor_pulse_tads_l_p"; "floor_pulse_pi_l_p"
    ]
    # The ledger columns of cycles.csv, as experiments/mpc_training.jl's LEDGER_COLUMNS
    # builds them, and its CYCLES_HEADER around them.
    const IAR_LEDGER_COLUMNS = [
        ["n_$(i)_$(d)_$(s)_mol" for s in CYCLE_STEPS for d in PLANT_DEVICES for i in ("CO2", "N2")];
        ["E_$(s)_J" for s in CYCLE_STEPS];
        ["duration_$(s)_s" for s in CYCLE_STEPS]
    ]
    const IAR_CYCLES_HEADER = [
        "cycle", "warmup", "class", "t_run_start_s", "t_run_end_s", "t_press_realised_s", "t_ads_realised_s",
        "t_bd_realised_s", "t_evac_realised_s",
        "t_ads_committed_s", "P_I_committed_Pa", "decision_fixed_t_run_s", "decision_source", "upper_bound", "merged",
        IAR_LEDGER_COLUMNS..., "Pu", "Re", "beta", "residual_CO2_mol", "residual_N2_mol", "bound_mol",
        "y_feed_mean", "y_feed_min", "y_feed_max", "v_feed_mean_m_s", "v_feed_min_m_s", "v_feed_max_m_s",
    ]
    # A: the metrics of sensitivities.csv (PERFORMANCE_HEADER names), the columns, the
    # (input, basis) pairs of the A config (basis "" for every input but P_H) and those with
    # floor rows (plan Sec. 6.2 A, decision 5).
    const IAR_METRICS = ("purity", "recovery", "E_T_J_per_kg", "productivity_mol_m3_s")
    const IAR_COLUMNS = ("plant", "controller")
    const IAR_INPUTS = (
        ("t_ads", ""), ("P_I", ""), ("P_L", ""), ("P_H", "fixed_v"), ("P_H", "molar"), ("t_press", ""), ("t_bd", ""),
        ("t_evac", ""),
    )
    const IAR_FLOOR_INPUTS = (("t_ads", ""), ("P_I", ""), ("P_H", "molar"))
    # The columns of the steady script's sensitivities.csv that the report reads, by the
    # names test/input_authority_steady.jl fixes (IA7, IA10): m(s) under the metric's name,
    # m(0) under `<metric>_nominal`, S per relative change under `S_<metric>`; the nominal
    # rows have input "nominal", size 0, sign 0, s 0 and an empty S.
    const IAR_SENSITIVITIES_HEADER = [
        "solve", "column", "input", "basis", "size", "sign", "s", "floor",
        [name for m in IAR_METRICS for name in (m, m * "_nominal", "S_" * m)]...,
        "productivity_basis", "converged", "fallback",
    ]
    # m(0) per column and metric (1; 1; J kg^-1; mol m^-3 s^-1).
    const IAR_NOMINAL = Dict(
        "plant" => Dict("purity" => 0.875, "recovery" => 0.875, "E_T_J_per_kg" => 2.0^20, "productivity_mol_m3_s" => 0.5),
        "controller" => Dict(
            "purity" => 0.8125, "recovery" => 0.9375, "E_T_J_per_kg" => 2.0^20 + 2.0^12, "productivity_mol_m3_s" => 0.4375,
        ),
    )
    # Purity gain per unit z on the plant column; the controller column has half of it.
    const IAR_PURITY_GAIN = Dict(
        ("t_ads", "") => 2.0^-7, ("P_I", "") => 2.0^-8, ("P_L", "") => 2.0^-11, ("P_H", "fixed_v") => 2.0^-6,
        ("P_H", "molar") => 2.0^-9, ("t_press", "") => 2.0^-12, ("t_bd", "") => 2.0^-13, ("t_evac", "") => 2.0^-10,
    )
    # The other metrics' gains as multiples of the purity gain.
    const IAR_METRIC_SCALE = Dict("purity" => 1.0, "recovery" => -1.0, "E_T_J_per_kg" => 2.0^17, "productivity_mol_m3_s" => 0.25)
    const IAR_FLOOR_SHIFT = Dict("purity" => 2.0^-20, "recovery" => 2.0^-21, "E_T_J_per_kg" => 2.0^-10, "productivity_mol_m3_s" => 2.0^-22)
end

"""
    iar_b_run(label::AbstractString) -> String

The run ID of the fixture's B run `label` (one of `IAR_B_LABELS`).
"""
iar_b_run(label::AbstractString) = "omega_pulse_ia_$(label)_fixture"

"""
    iar_member_label(label::AbstractString) -> String

The launcher member label of the B run `label`: its config stem `ia_b_<label>` and the
replicate suffix.
"""
iar_member_label(label::AbstractString) = "ia_b_$(label)-r1"

"""
    iar_parse(label::AbstractString) -> NamedTuple{(:floor, :kind, :code, :lever, :z, :sigma)}

The parts of a B label: whether it is a floor member, its kind ("reference" or "pulse"),
the lever's stem code and name (`""` for a reference), the size code z (1 small, 2 large;
0 for a reference) and the sign sigma (+1, -1; 0 for a reference).
"""
function iar_parse(label::AbstractString)
    floor = startswith(label, "floor_")
    core = floor ? label[7:end] : label
    core == "reference" && return (; floor, kind = "reference", code = "", lever = "", z = 0, sigma = 0)
    code, size, sign = split(core[7:end], '_')
    lever = only(l for (c, l) in IAR_LEVERS if c == code)
    return (; floor, kind = "pulse", code = String(code), lever, z = size == "s" ? 1 : 2, sigma = sign == "p" ? 1 : -1)
end

"""
    iar_purity(label::AbstractString, k::Integer) -> Float64

Pu (1) of cycle `k` (k = cycle - warm-up; k <= 0 in the warm-up) of the B run `label`.
"""
function iar_purity(label::AbstractString, k::Integer)
    k <= 0 && return 0.5
    parts = iar_parse(label)
    Pu = 0.75 + k * 2.0^-10
    parts.kind == "pulse" && (Pu += parts.sigma * parts.z * IAR_CYCLE1[parts.code] * 2.0^(-4 * (k - 1)))
    parts.floor && (Pu += parts.kind == "reference" ? IAR_FLOOR_REFERENCE_SHIFT : IAR_FLOOR_PULSE_SHIFT)
    return Pu
end

"""
    iar_ledger(label::AbstractString, k::Integer) -> Dict{String, Float64}

The ledger columns (mol, J, s) of cycle `k` of the B run `label`, every one of
`IAR_LEDGER_COLUMNS`.
"""
function iar_ledger(label::AbstractString, k::Integer)
    parts = iar_parse(label)
    Pu = iar_purity(label, k)
    values = Dict{String, Float64}(name => 0.0 for name in IAR_LEDGER_COLUMNS)
    values["n_CO2_V_feed_press_mol"], values["n_N2_V_feed_press_mol"] = 4.0, 20.0
    values["n_CO2_V_feed_ads_mol"], values["n_N2_V_feed_ads_mol"] = 12.0, 68.0
    values["n_CO2_V_product_ads_mol"], values["n_N2_V_product_ads_mol"] = 2.0, 80.0
    values["n_CO2_V_product_bd_mol"], values["n_N2_V_product_bd_mol"] = 1.0, 8.0
    values["n_CO2_V_extract_evac_mol"], values["n_N2_V_extract_evac_mol"] = 8 * Pu, 8 - 8 * Pu
    pulse1 = parts.kind == "pulse" && k == 1
    values["E_press_J"] = 2048.0 + 64 * max(k, 0)
    values["E_ads_J"] = 1024.0 + (pulse1 ? 256.0 * parts.sigma * parts.z : 0.0)
    values["E_bd_J"] = 128.0
    values["E_evac_J"] = 4096.0 + 32 * max(k, 0)
    values["duration_press_s"] = 16.0
    values["duration_ads_s"] = 64.0 + (pulse1 && parts.code == "tads" ? 4.0 * parts.sigma * parts.z : 0.0)
    values["duration_bd_s"] = 32.0
    values["duration_evac_s"] = 128.0 + max(k, 0) / 4
    return values
end

"""
    iar_cycle_rows(label::AbstractString) -> Vector{Dict{String, String}}

The cycles.csv rows of the B run `label` (IAR_WARMUP warm-up cycles, then IAR_K), by
column name, as text, as `read_table` returns them.
"""
function iar_cycle_rows(label::AbstractString)
    rows = Dict{String, String}[]
    for cycle in 1:(IAR_WARMUP + IAR_K)
        k = cycle - IAR_WARMUP
        ledger = iar_ledger(label, k)
        Pu = iar_purity(label, k)
        n_evac = ledger["n_CO2_V_extract_evac_mol"]
        row = Dict{String, String}(name => "0.0" for name in IAR_CYCLES_HEADER)
        row["cycle"], row["warmup"], row["class"] = string(cycle), string(k <= 0), "nominal"
        row["decision_source"], row["upper_bound"], row["merged"] = "0", "false", "false"
        for (name, value) in ledger
            row[name] = repr(value)
        end
        for s in CYCLE_STEPS
            row["t_$(s)_realised_s"] = repr(ledger["duration_$(s)_s"])
        end
        row["Pu"], row["Re"] = repr(Pu), repr(n_evac / 16)
        row["beta"] = repr((16 - n_evac - 2 - 1) / 16)
        push!(rows, row)
    end
    return rows
end

"""
    iar_cycles_csv(rows::AbstractVector{<:AbstractDict}) -> String

The cycles.csv text of `rows`, columns in the order of `IAR_CYCLES_HEADER`.
"""
iar_cycles_csv(rows::AbstractVector{<:AbstractDict}) =
    join([join(IAR_CYCLES_HEADER, ","); [join([row[c] for c in IAR_CYCLES_HEADER], ",") for row in rows]] .* "\n")

"""
    iar_parameters(config::AbstractDict) -> Haghpanah2013Parameters

The parameters of a run config: the Table 6 row at its `[case] P_L` (Pa) with its
`[departures] operating.t_ads` factor, as the run's script builds them.
"""
iar_parameters(config::AbstractDict) = apply_departures(
    haghpanah2013_parameters(table6_operating(config["case"]["P_L"])),
    [(:operating, :t_ads) => config["departures"]["operating"]["t_ads"]],
)[1]

"""
    iar_delta(label::AbstractString, p::Haghpanah2013Parameters) -> Float64

The `[omega] delta` (s for t_ads, Pa for P_I; 0 for a reference) of the B run `label`:
s x u_nom, with s = sigma IAR_SIZES[z] and u_nom = `nominal_decision(p)` (decision 1 of
2026-12-30).
"""
function iar_delta(label::AbstractString, p::Haghpanah2013Parameters)
    parts = iar_parse(label)
    parts.kind == "reference" && return 0.0
    u = nominal_decision(p)
    return (parts.sigma * IAR_SIZES[parts.z]) * (parts.lever == "t_ads" ? u.t_ads : u.P_I)
end

"""
    iar_b_config(label::AbstractString, base::AbstractDict, p::Haghpanah2013Parameters) -> Dict{String, Any}

The config of the B run `label`: `base` (item 6's nominal reference) with
IAR_WARMUP + IAR_K cycles, IAR_WARMUP of them warm-up, and the run's `[omega]`.
"""
function iar_b_config(label::AbstractString, base::AbstractDict, p::Haghpanah2013Parameters)
    parts = iar_parse(label)
    config = deepcopy(Dict{String, Any}(base))
    config["run"]["cycles"] = IAR_WARMUP + IAR_K
    config["run"]["warmup_cycles"] = IAR_WARMUP
    tolerance = parts.floor ? 1.0e-8 : config["numerics"]["nonlinear_tolerance"]
    config["omega"] = parts.kind == "reference" ? Dict{String, Any}("kind" => "reference", "nonlinear_tolerance" => tolerance) :
        Dict{String, Any}("kind" => "pulse", "lever" => parts.lever, "delta" => iar_delta(label, p), "nonlinear_tolerance" => tolerance)
    return config
end

"""
    iar_omega_record(label::AbstractString, config::AbstractDict, p::Haghpanah2013Parameters) -> Dict{String, Any}

The omega.toml of the B run `label` with config `config`, as experiments/omega_pulse.jl's
`omega_record` writes it; the two state hashes are equal in every run (the warm-up is
shared).
"""
function iar_omega_record(label::AbstractString, config::AbstractDict, p::Haghpanah2013Parameters)
    parts = iar_parse(label)
    return Dict{String, Any}(
        "kind" => parts.kind, "lever" => parts.kind == "reference" ? "none" : parts.lever,
        "delta" => iar_delta(label, p), "delta_unit" => parts.kind == "reference" ? "" : (parts.lever == "t_ads" ? "s" : "Pa"),
        "warmup_nonlinear_tolerance" => config["numerics"]["nonlinear_tolerance"],
        "cycle_nonlinear_tolerance" => config["omega"]["nonlinear_tolerance"], "floor" => parts.floor,
        "warmup_cycles" => IAR_WARMUP, "K" => IAR_K, "y_feed" => config["feed_node"]["y_feed"],
        "v_feed_m_s" => p.operating.v_feed * config["feed_node"]["flow_factor"],
        "flow_factor" => config["feed_node"]["flow_factor"], "newton_converged" => true,
        "newton_start_state_sha256" => "aa", "cycle1_start_state_sha256" => "bb",
    )
end

"""
    iar_gain(input::AbstractString, basis::AbstractString, column::AbstractString, metric::AbstractString) -> Float64

The A gain g per unit z of a metric (its unit): m(s) - m(0) = sigma z g.
"""
iar_gain(input::AbstractString, basis::AbstractString, column::AbstractString, metric::AbstractString) =
    IAR_PURITY_GAIN[(input, basis)] * (column == "plant" ? 1.0 : 0.5) * IAR_METRIC_SCALE[metric]

"""
    iar_a_row(column::AbstractString, input::AbstractString, basis::AbstractString, size::Real, sign::Integer, floor::Bool, at_s::AbstractDict, at_0::AbstractDict) -> NamedTuple

One fabricated sensitivities.csv row of A: `column`, `input`, `basis`, `size`, `sign`
(+1, -1; 0 for a nominal), `s` = sign x size, `floor`, and `values` by column name of
`IAR_SENSITIVITIES_HEADER`: m(s) (`at_s`), m(0) (`at_0`) and S = (m(s) - m(0))/s, empty
for a nominal row.
"""
function iar_a_row(
        column::AbstractString, input::AbstractString, basis::AbstractString, size::Real, sign::Integer, floor::Bool,
        at_s::AbstractDict, at_0::AbstractDict,
    )
    s = sign * size
    values = Dict{String, Any}()
    for m in IAR_METRICS
        values[m], values[m * "_nominal"] = at_s[m], at_0[m]
        values["S_" * m] = sign == 0 ? "" : (at_s[m] - at_0[m]) / s
    end
    return (; column, input, basis, size, sign, s, floor, values)
end

"""
    iar_a_rows(; zero_sustained::Bool = false) -> Vector{NamedTuple}

The fabricated sensitivities.csv rows of A (`iar_a_row`): per column a nominal row, then
per (input, basis) of `IAR_INPUTS`, size and sign a T* row with m(s) = m(0) + sign z g
(`iar_gain`); then per column a floor nominal row, m(0) + shift/16, and a floor row for
the larger + perturbation of each of `IAR_FLOOR_INPUTS`, m(0) + 2 g + shift + shift/16,
so that phi_A = |Delta^{T*} - Delta^{1e-8}| is the metric's `IAR_FLOOR_SHIFT`.
`zero_sustained` sets the plant column's t_ads purity at the smaller + perturbation to
m(0) exactly (Delta = 0.0).
"""
function iar_a_rows(; zero_sustained::Bool = false)
    rows = NamedTuple[]
    for column in IAR_COLUMNS
        nominal = IAR_NOMINAL[column]
        push!(rows, iar_a_row(column, "nominal", "", 0.0, 0, false, nominal, nominal))
        for (input, basis) in IAR_INPUTS, (z, size) in enumerate(IAR_SIZES), sign in (1, -1)
            at_s = Dict(m => nominal[m] + sign * z * iar_gain(input, basis, column, m) for m in IAR_METRICS)
            if zero_sustained && (column, input, z, sign) == ("plant", "t_ads", 1, 1)
                at_s["purity"] = nominal["purity"]
            end
            push!(rows, iar_a_row(column, input, basis, size, sign, false, at_s, nominal))
        end
        floor_nominal = Dict(m => nominal[m] + IAR_FLOOR_SHIFT[m] / 16 for m in IAR_METRICS)
        push!(rows, iar_a_row(column, "nominal", "", 0.0, 0, true, floor_nominal, floor_nominal))
        for (input, basis) in IAR_FLOOR_INPUTS
            at_s = Dict(
                m => nominal[m] + 2 * iar_gain(input, basis, column, m) + IAR_FLOOR_SHIFT[m] + IAR_FLOOR_SHIFT[m] / 16
                    for m in IAR_METRICS
            )
            push!(rows, iar_a_row(column, input, basis, IAR_SIZES[2], 1, true, at_s, floor_nominal))
        end
    end
    return rows
end

"""
    iar_a_delta(row::NamedTuple, metric::AbstractString) -> Float64

m(s) - m(0) of `metric` in the fabricated A row `row`.
"""
iar_a_delta(row::NamedTuple, metric::AbstractString) = row.values[metric] - row.values[metric * "_nominal"]

"""
    iar_sensitivities_csv(rows::AbstractVector) -> String

The sensitivities.csv text of the A rows `rows` (`iar_a_rows`), columns in the order of
`IAR_SENSITIVITIES_HEADER`, `solve` the row's position.
"""
function iar_sensitivities_csv(rows::AbstractVector)
    lines = [join(IAR_SENSITIVITIES_HEADER, ",")]
    for (k, r) in enumerate(rows)
        cells = Any[k, r.column, r.input, r.basis, r.size, r.sign, r.s, r.floor]
        append!(cells, [r.values[name] for name in IAR_SENSITIVITIES_HEADER[9:(end - 3)]])
        append!(cells, ["M5 (a)", true, "none"])
        push!(lines, join([c isa AbstractFloat ? repr(c) : string(c) for c in cells], ","))
    end
    return join(lines .* "\n")
end

"""
    iar_write!(directory::AbstractString; s_star::Real = IAR_S_STAR, f_star::Real = IAR_F_STAR, zero_sustained::Bool = false) -> NamedTuple{(:root, :repository, :config, :runs, :steady, :p, :a_rows)}

Write the fixture under `directory`: the repository `directory/repository` (tracked
copies of `IAR_TRACKED`), the config `directory/config.toml` (a copy of the smoke config
with `s_star` and `f_star` in its `[criteria]`), and the results root `directory/root`
with the steady run (`IAR_STEADY_RUN`, its config's `[criteria]` the same as the
report config's), the 12 B runs (`iar_b_run`) and the launcher batch `IAR_BATCH` holding
all 13 as members. `zero_sustained` is passed to `iar_a_rows`. Returns the paths, `runs`
(the run directory of each B label), `steady` (the A run directory), `p` (the
parameters every B config gives) and `a_rows`.
"""
function iar_write!(directory::AbstractString; s_star::Real = IAR_S_STAR, f_star::Real = IAR_F_STAR, zero_sustained::Bool = false)
    repository = test_repository(mkpath(joinpath(directory, "repository")))
    for path in IAR_TRACKED
        mkpath(dirname(joinpath(repository, path)))
        cp(joinpath(pkgdir(CO2CaptureAdsorptionModels), path), joinpath(repository, path))
    end
    test_git(repository, ["add", "."])
    test_git(repository, ["commit", "-q", "-m", "inputs"])

    config = joinpath(directory, "config.toml")
    settings = TOML.parsefile(IAR_SMOKE_CONFIG)
    settings["criteria"]["s_star"] = s_star
    settings["criteria"]["f_star"] = f_star
    ri_write_toml(config, settings)

    root = mkpath(joinpath(directory, "root"))
    base = TOML.parsefile(IAR_B_SOURCE)
    p = iar_parameters(base)
    members = Dict{String, Any}[]
    runs = Dict{String, String}()
    for label in IAR_B_LABELS
        run_id = iar_b_run(label)
        run = ri_run(root, run_id, ri_provenance(iar_member_label(label); commit = IAR_COMMIT, batch = IAR_BATCH))
        b_config = iar_b_config(label, base, p)
        ri_write_toml(joinpath(run, "config.toml"), b_config)
        ri_write_toml(joinpath(run, "omega.toml"), iar_omega_record(label, b_config, p))
        write(joinpath(run, "cycles.csv"), iar_cycles_csv(iar_cycle_rows(label)))
        member = ri_launcher_member(iar_member_label(label), run_id)
        member["config"] = "experiments/configs/input_authority/b/ia_b_$(label).toml"
        member["script"] = "experiments/omega_pulse.jl"
        push!(members, member)
        runs[label] = run
    end

    steady = ri_run(root, IAR_STEADY_RUN, ri_provenance(IAR_STEADY_LABEL; commit = IAR_COMMIT, batch = IAR_BATCH))
    a_config = Dict{String, Any}(
        "seed" => settings["seed"], "case" => base["case"], "departures" => base["departures"],
        "criteria" => Dict{String, Any}("sizes" => IAR_SIZES, "s_star" => s_star, "f_star" => f_star),
    )
    ri_write_toml(joinpath(steady, "config.toml"), a_config)
    a_rows = iar_a_rows(; zero_sustained)
    write(joinpath(steady, "sensitivities.csv"), iar_sensitivities_csv(a_rows))
    member = ri_launcher_member(IAR_STEADY_LABEL, IAR_STEADY_RUN)
    member["config"] = "experiments/configs/input_authority/input_authority_steady.toml"
    member["script"] = "experiments/input_authority_steady.jl"
    pushfirst!(members, member)
    ri_launcher_batch(root, IAR_BATCH, members; commit = IAR_COMMIT)
    return (; root, repository, config, runs, steady, p, a_rows)
end

"""
    iar_main(paths::NamedTuple) -> String

Run the report's `main` on the fixture `paths` (`iar_write!`) with the isolated git
environment, reading the runs from and writing its run directory into the fixture's
results root; its run directory.
"""
function iar_main(paths::NamedTuple)
    main = sandbox_global(shared_sandbox(IAR_SCRIPT), :main)
    return withenv(() -> Base.invokelatest(main, paths.config; root = paths.root, repository = paths.repository), TEST_GIT_ENV...)
end

"""
    iar_refusal(paths::NamedTuple) -> String

The message of the `ArgumentError` the report's `main` throws on the fixture `paths`, or
"" if it throws none.
"""
function iar_refusal(paths::NamedTuple)
    try
        iar_main(paths)
    catch error
        error isa ArgumentError && return error.msg
        rethrow()
    end
    return ""
end

"""
    iar_report_runs(root::AbstractString) -> Vector{String}

The report run directories under the results root `root`.
"""
iar_report_runs(root::AbstractString) = filter(name -> startswith(name, "input_authority_report"), readdir(root))

"""
    iar_edit_toml!(edit::Base.Callable, path::AbstractString) -> Nothing

Rewrite the TOML file at `path` after `edit` changed its parsed Dict in place.
"""
function iar_edit_toml!(edit::Base.Callable, path::AbstractString)
    record = TOML.parsefile(path)
    edit(record)
    ri_write_toml(path, record)
    return nothing
end
