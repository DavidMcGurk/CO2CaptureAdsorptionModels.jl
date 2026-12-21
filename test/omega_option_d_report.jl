# Option D of item 6 (docs/derivations/omega.md, Sec. 17.4, with Sec. 17.3 at K = 100): the
# optional `[inputs] c2b_d` of experiments/omega_report.jl on fabricated run directories
# (test/omega_report_helpers.jl) under mktempdir(). The D array has K = 300 and a warm-up of
# C2b's warm-up plus C2b's K, as 105 = 5 + 100 does; C1 and C2b have K = 100. Every input is
# dyadic, so each expected value is the closed form evaluated exactly unless a comment says
# otherwise. Nothing reads results/ and nothing in the repository changes.
#
# Closed forms of the main fixture (`od_fixture`). With R_k the response of a set, a held
# run of scale s has r_k = s (R_1 + ... + R_k) and ΔN_1 = s, so W_h(k) = R_2 + ... + R_k for
# every case, and ω_n = W_h(K) where all 8 cases are admitted.
# - C1 and C2b, K = 100: R = (-1/2, 1/4, 1/8, 1/64, 0, ...), so ω_n = 25/64; at C2b's
#   l050_on R_2 = 1/2, so ω_n = 41/64.
# - D, K = 300: R_1 = -1/2, R_2 = 1/4, R_3 = 1/8, R_51 = 2^-10, R_100 = 2^-20,
#   R_150 = 2^-12, R_300 = -2^-14, all others 0. At K = 100: ω_n^D = W_h(100) =
#   3/8 + 2^-10 + 2^-20; τ_c(100) = |W_h(50) − W_h(100)| = 2^-10 + 2^-20; the held
#   increments in (50, 100] are nonzero at k = 51 and 100 only, so q̂_c = 2^(-10/49), below
#   q_max(100) = 2^(-1/50). Δ_c^D = |R_150 + R_300| = 3·2^-14.
# - D's floor pulses add 2^-20 mol to n_evac in cycle 1 and 2^-8 mol in cycle 200, so
#   φ_N = 2^-20 and φ_r = 2^-20 at k = 1 over k ≤ 100, while over the 300 cycles it would be
#   2^-8 at k = 200 (Sec. 17.4: φ_r over 1 ≤ k ≤ 100 only).
# - D's references take 1 mol off n_raff in cycle 200, so their N, and the inventory change
#   dN_bed, is 2 mol there and 1 mol in every other cycle: the OA3 drift is 1 mol over
#   k ≤ 100, while over the 300 cycles it would be 2 mol.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(shared_sandbox) || include("sandbox.jl")
@isdefined(omr_write!) || include("omega_report_helpers.jl")

if !@isdefined(OD_BATCH)
    const OD_BATCH = "array_check_omega_smoke_c2b_d"
    const OD_FILES = [
        "option_d_runs.csv", "option_d_floors.csv", "option_d_cases.csv", "option_d_sequences.csv", "option_d_nodes.csv",
        "option_d_truncation.csv", "option_d_comparison.csv", "option_d_criteria.csv",
    ]
    const OD_TRUNCATION_HEADER = [
        "array", "plant", "node", "case", "lever", "admitted", "delta_N1_mol", "K_short", "K", "W_h_K_short", "W_h_K",
        "delta_D", "tau_c_K_short", "ratio",
    ]
    const OD_COMPARISON_HEADER = [
        "node", "y_feed", "flow_factor", "admitted_cases_D", "omega_n_D", "u_omega_n_prime_D", "omega_n_c1",
        "u_omega_n_prime_c1", "omega_n_c2b", "u_omega_n_prime_c2b", "D_minus_c1", "D_minus_c2b",
    ]
end

"""
    od_padded(head::AbstractVector{<:Real}, K::Integer; at::AbstractDict = Dict{Int, Float64}()) -> Vector{Float64}

A response of length `K`: `head` followed by zeros, with the entries `at` (k => R_k) set.
"""
function od_padded(head::AbstractVector{<:Real}, K::Integer; at::AbstractDict = Dict{Int, Float64}())
    R = zeros(K)
    R[eachindex(head)] .= head
    for (k, value) in at
        R[k] = value
    end
    return R
end

"""
    od_fixture(directory::AbstractString) -> NamedTuple

The main fixture of this file's header under `directory`: C1 and C2b at K = 100 after one
warm-up cycle, D at K = 300 after 1 + 100 warm-up cycles.
"""
function od_fixture(directory::AbstractString)
    base = od_padded(OMR_RESPONSE, 100)
    d_response = od_padded(
        [-1 / 2, 1 / 4, 1 / 8], 300; at = Dict(51 => 2.0^-10, 100 => 2.0^-20, 150 => 2.0^-12, 300 => -2.0^-14),
    )
    c2b_l050 = od_padded([-1 / 2, 1 / 2, 1 / 8, 1 / 64], 100)
    option_d = (;
        batch = OD_BATCH, response = d_response, warmup = OMR_WARMUP + 100, floor_shifts = Dict(1 => 2.0^-20, 200 => 2.0^-8),
        raff_shifts = Dict(200 => -1.0),
    )
    return omr_write!(
        directory; default_response = base, responses = Dict(("c2b", "nominal", "l050_on") => c2b_l050), option_d,
    )
end

"""
    od_without_d!(paths::NamedTuple) -> NamedTuple

A copy of the fixture's config without `[inputs] c2b_d`, as `paths` with that config.
"""
function od_without_d!(paths::NamedTuple)
    config = TOML.parsefile(paths.config)
    delete!(config["inputs"], "c2b_d")
    path = ri_write_toml(joinpath(dirname(paths.config), "config_without_d.toml"), config)
    return merge(paths, (; config = path))
end

if !@isdefined(OD_MAIN)
    const OD_MAIN = Ref{Any}(nothing)
end

"""
    od_main_report() -> NamedTuple{(:paths, :report)}

The main fixture and its report with D, made once per process under mktempdir().
"""
function od_main_report()
    if OD_MAIN[] === nothing
        paths = od_fixture(mktempdir())
        OD_MAIN[] = (; paths, report = omr_main(paths))
    end
    return OD_MAIN[]
end

@testset "Option D (a): ω_n^D by Sec. 17.3 at K = 100 from D's cycles 1..100, φ_r over k ≤ 100 only, and its differences from C1 and C2b per node [omega derivation, Sec. 17.4; OD-16, OD-31, OD-38, OD-39, OD-40, OD-44]" begin
    (; paths, report) = od_main_report()
    for name in OD_FILES
        @test isfile(joinpath(report, name))
    end
    nodes = TOML.parsefile(joinpath(paths.repository, "experiments/configs/omega/nodes.toml"))["nodes"]
    node_names = [n["name"] for n in nodes]
    w_D = 3 / 8 + 2.0^-10 + 2.0^-20
    tau_D = 2.0^-10 + 2.0^-20

    floors = omr_table(report, "option_d_floors.csv")
    @test length(floors) == 12 * 2
    @test all(r -> r["array"] == "c2b_d", floors)
    # φ_r over k ≤ 100: the cycle-200 shift of 2^-8 mol does not enter.
    @test all(r -> parse(Float64, r["phi_r_mol"]) == 2.0^-20 && r["k_of_phi_r"] == "1", floors)
    @test all(r -> parse(Float64, r["phi_N_mol"]) == 2.0^-20, floors)

    cases = omr_table(report, "option_d_cases.csv")
    @test split(readline(joinpath(report, "option_d_cases.csv")), ',') ==
        split(readline(joinpath(report, "cases.csv")), ',')
    @test length(cases) == 12 * 8
    @test all(r -> parse(Float64, r["w_K"]) == w_D, cases)
    @test all(r -> parse(Float64, r["tau_c"]) == tau_D, cases)
    @test all(r -> r["settled"] == "true" && r["admitted"] == "true" && r["excluded_reasons"] == "", cases)
    @test all(r -> parse(Float64, r["q_max"]) == exp2(-2 / 100), cases)
    # q̂_c = exp of the slope of ln|d_k| through k = 51 and 100 (log and exp rounding only).
    @test all(r -> isapprox(parse(Float64, r["q_hat_c"]), exp2(-10 / 49); rtol = 1.0e-14), cases)
    # U_c^K = (K + 1) φ_r at K = 100 with φ_r over k ≤ 100; the held and summed pulse forms agree.
    @test all(r -> parse(Float64, r["U_K_mol"]) == 101 * 2.0^-20, cases)
    @test all(r -> parse(Float64, r["D_K_mol"]) == 0.0 && r["c2_agree"] == "true", cases)
    unit = filter(r -> abs(parse(Float64, r["delta_N1_mol"])) == 1.0, cases)
    @test length(unit) == 12 * 4
    @test all(r -> parse(Float64, r["u_c"]) == (2 * 2.0^-20 + w_D * 2.0^-20) / (1.0 - 2.0^-20), unit)

    sequences = omr_table(report, "option_d_sequences.csv")
    @test length(sequences) == 12 * 8 * 300
    one = filter(r -> r["node"] == "l050_on" && r["case"] == "tads_l_m", sequences)
    @test [parse(Int, r["k"]) for r in one] == 1:300
    @test parse(Float64, one[100]["W_h"]) == w_D
    @test parse(Float64, one[300]["W_h"]) == w_D + 2.0^-12 - 2.0^-14

    d_nodes = omr_table(report, "option_d_nodes.csv")
    @test length(d_nodes) == 12
    @test all(r -> r["admitted_cases"] == "8" && parse(Float64, r["omega_n"]) == w_D, d_nodes)
    @test all(r -> parse(Float64, r["t_n"]) == tau_D, d_nodes)
    # D's reference drift over k = 1..100 is 1 mol; the fixture's references reach 2 mol at k = 200.
    reference = omr_table(paths.runs[("c2b_d", "om_c2b_d_l050_on_reference")], "omega_cycles.csv")
    @test maximum(r -> abs(parse(Float64, r["dN_bed_CO2_mol"])), reference) == 2.0
    @test all(r -> parse(Float64, r["delta_css_max_mol"]) == 1.0, d_nodes)
    drift = only(filter(r -> r["criterion"] == "D OA3 reference drift (OD-15)", omr_table(report, "option_d_criteria.csv")))
    @test parse(Float64, drift["value"]) == 1.0

    comparison = omr_table(report, "option_d_comparison.csv")
    @test split(readline(joinpath(report, "option_d_comparison.csv")), ',') == OD_COMPARISON_HEADER
    @test [r["node"] for r in comparison] == node_names
    for r in comparison
        c2b = r["node"] == "l050_on" ? 41 / 64 : 25 / 64
        @test parse(Float64, r["omega_n_D"]) == w_D
        @test parse(Float64, r["omega_n_c1"]) == 25 / 64
        @test parse(Float64, r["omega_n_c2b"]) == c2b
        @test parse(Float64, r["D_minus_c1"]) == w_D - 25 / 64
        @test parse(Float64, r["D_minus_c2b"]) == w_D - c2b
        @test r["admitted_cases_D"] == "8"
    end
    @test parse(Float64, only(filter(r -> r["node"] == "l050_on", comparison))["D_minus_c2b"]) == -17 / 64 + 2.0^-10 + 2.0^-20
    # Each differs from the other two arrays' entries by construction: the per-node pairing is exercised.
    @test count(r -> r["D_minus_c1"] != r["D_minus_c2b"], comparison) == 1
end

@testset "Option D (b): Δ_c^D = |W_h(300) − W_h(100)| and τ_c(100) per case, and their ratio, no criterion [omega derivation, OD-47, OD-39]" begin
    (; report) = od_main_report()
    truncation = omr_table(report, "option_d_truncation.csv")
    @test split(readline(joinpath(report, "option_d_truncation.csv")), ',') == OD_TRUNCATION_HEADER
    @test length(truncation) == 12 * 8
    w_D = 3 / 8 + 2.0^-10 + 2.0^-20
    for r in truncation
        @test r["K_short"] == "100" && r["K"] == "300"
        @test parse(Float64, r["W_h_K_short"]) == w_D
        @test parse(Float64, r["W_h_K"]) == w_D + 2.0^-12 - 2.0^-14
        @test parse(Float64, r["delta_D"]) == 3 * 2.0^-14
        @test parse(Float64, r["tau_c_K_short"]) == 2.0^-10 + 2.0^-20
        @test parse(Float64, r["ratio"]) == (3 * 2.0^-14) / (2.0^-10 + 2.0^-20)
    end
    criteria = omr_table(report, "option_d_criteria.csv")
    row = only(filter(r -> r["criterion"] == "Option D truncation (OD-47)", criteria))
    @test row["status"] == "reported"
    @test row["value"] == "96"
    @test row["limit"] == "96"
end

@testset "Option D (c): omega.toml and every Option A output are unaffected by the D input; no option_d file without it [omega derivation, Sec. 17.4 (D does not change the official ω)]" begin
    (; paths, report) = od_main_report()
    without = omr_main(od_without_d!(paths))
    @test !any(name -> startswith(name, "option_d"), readdir(without))
    @test sort(filter(name -> !startswith(name, "option_d"), readdir(report))) == sort(readdir(without))
    strip_run = text -> replace(text, r"^report_run = .*$"m => "")
    @test strip_run(read(joinpath(report, "omega.toml"), String)) == strip_run(read(joinpath(without, "omega.toml"), String))
    @test TOML.parsefile(joinpath(report, "omega.toml"))["report_run"] == basename(report)
    tables = filter(endswith(".csv"), readdir(without))
    @test length(tables) == 9
    for name in tables
        @test read(joinpath(report, name), String) == read(joinpath(without, name), String)
    end
    inputs = TOML.parsefile(joinpath(report, "inputs.toml"))
    @test inputs["source_batches"] == ["array_check_omega_smoke_c1", "array_check_omega_smoke_c2b"]
    @test inputs["option_d_batch"] == OD_BATCH
    @test length(inputs["run_files"]) == 3 + 760 * 3
    @test !haskey(TOML.parsefile(joinpath(without, "inputs.toml")), "option_d_batch")
end

@testset "Option D (d): D's own checks: C4 on every cycle of the run, also beyond K_short, excludes the case; OA9 reported [omega derivation, OD-5, OD-43, OA9; Sec. 17.4]" begin
    # C1 and C2b at K = 4 after one warm-up cycle; D at K = 8 after 1 + 4.
    d_response = od_padded(OMR_RESPONSE, 8)
    paths = omr_write!(
        mktempdir(); option_d = (; batch = OD_BATCH, response = d_response, warmup = OMR_WARMUP + OMR_K, floor_shifts = Dict(1 => OMR_FLOOR_SHIFT)),
    )
    # C4 fails in cycle 6 (> K_short = 4) of one D held run; a D warm-up row differs within a set.
    held = paths.runs[("c2b_d", "om_c2b_d_l100_on_held_pi_s_m")]
    omr_break_c4!(held, 6)
    omr_edit_csv!(paths.runs[("c2b_d", "om_c2b_d_l060_on_reference")], 0, "bound_mol" => 2.0^-9)
    report = omr_main(paths)
    case = only(filter(r -> r["node"] == "l100_on" && r["case"] == "pi_s_m", omr_table(report, "option_d_cases.csv")))
    @test case["c4_valid"] == "false"
    @test case["admitted"] == "false"
    @test case["excluded_reasons"] == "C4 invalid run"
    run = only(filter(r -> r["run_id"] == basename(held), omr_table(report, "option_d_runs.csv")))
    @test run["c4_valid"] == "false"
    @test run["c4_failed_cycles"] == "1"
    @test run["K"] == "8"
    nodes = omr_table(report, "option_d_nodes.csv")
    @test only(filter(r -> r["node"] == "l100_on", nodes))["admitted_cases"] == "7"
    @test only(filter(r -> r["node"] == "l060_on", nodes))["warmup_equal"] == "false"
    criteria = omr_table(report, "option_d_criteria.csv")
    criterion = name -> only(filter(r -> r["criterion"] == name, criteria))
    @test criterion("D C4 balance (OD-5)")["value"] == "1"
    @test criterion("D C4 balance (OD-5)")["limit"] == "240"
    @test criterion("D OA9 bitwise")["status"] == "fails"
    @test criterion("D admitted (OD-43) at K = 4")["value"] == "95"
    # Option A's own tables do not see the D runs.
    @test criterion("D C4 balance (OD-5)")["status"] == "invalid runs"
    @test only(filter(r -> r["criterion"] == "C4 balance (OD-5)", omr_table(report, "criteria.csv")))["value"] == "0"
end

@testset "Option D (e): refusals before the run directory: D's warm-up not C2b's warm-up + K, D's K not above C2b's, an empty c2b_d [omega derivation, Sec. 17.4; experiments rule]" begin
    option = (warmup, K) -> (; batch = OD_BATCH, response = od_padded(OMR_RESPONSE, K), warmup, floor_shifts = Dict(1 => OMR_FLOOR_SHIFT))
    paths = omr_write!(mktempdir(); option_d = option(OMR_WARMUP + OMR_K - 1, 8))
    message = omr_refusal(paths)
    @test occursin("warmup_cycles", message) && occursin("$(OMR_WARMUP + OMR_K - 1)", message) && occursin("$(OMR_WARMUP + OMR_K)", message)
    @test omr_report_runs(paths.root) == String[]
    paths = omr_write!(mktempdir(); option_d = option(OMR_WARMUP + OMR_K, OMR_K))
    message = omr_refusal(paths)
    @test occursin("K = $(OMR_K)", message) && occursin("not above", message)
    @test omr_report_runs(paths.root) == String[]
    config = TOML.parsefile(paths.config)
    config["inputs"]["c2b_d"] = ""
    ri_write_toml(paths.config, config)
    @test occursin("c2b_d", omr_refusal(paths))
    @test omr_report_runs(paths.root) == String[]
end

"""
    od_small(; responses, warmups, option_d) -> NamedTuple

The small fixture of tests (d) to (g) under mktempdir(): C1 and C2b at K = 4 after one
warm-up cycle, D at K = 8 after 1 + 4 with the default response; `responses` and
`warmups` go to `omr_write!`, and `option_d`, when given, replaces the default D.
"""
function od_small(;
        responses::AbstractDict = Dict{Tuple{String, String, String}, Vector{Float64}}(),
        warmups::AbstractDict = Dict{Tuple{String, String, String}, Int}(),
        option_d::NamedTuple = (; batch = OD_BATCH, response = od_padded(OMR_RESPONSE, 8), warmup = OMR_WARMUP + OMR_K, floor_shifts = Dict(1 => OMR_FLOOR_SHIFT)),
    )
    return omr_write!(mktempdir(); responses, warmups, option_d)
end

"""
    od_set_runs(paths::NamedTuple, node::AbstractString) -> Vector{String}

The run directories of the D set at the node `node` (nominal plant).
"""
od_set_runs(paths::NamedTuple, node::AbstractString) = [paths.runs[("c2b_d", "om_c2b_d_$(node)_$label")] for label in omr_set_labels()]

"""
    od_set_cycles!(run::AbstractString, ks::AbstractVector{<:Integer}, column::AbstractString, value::Real) -> Nothing

Set `column` of the omega_cycles.csv rows k ∈ `ks` of the run directory `run` to `value`.
"""
function od_set_cycles!(run::AbstractString, ks::AbstractVector{<:Integer}, column::AbstractString, value::Real)
    for k in ks
        omr_edit_csv!(run, k, column => value)
    end
    return nothing
end

@testset "Option D (f): refusals before the run directory: a D set that differs from C2b's set at its node in y_feed, flow_factor, a case's delta or a nonlinear tolerance [omega derivation, Sec. 17.4 (D's configs differ from C2b's only in [run])]" begin
    node = "l060_on"
    c2b_node = only(filter(n -> n["name"] == node, TOML.parsefile(joinpath(ROOT, "experiments/configs/omega/nodes.toml"))["nodes"]))
    refused = (paths, parts...) -> begin
        message = omr_refusal(paths)
        @test all(part -> occursin(part, message), ["c2b_d nominal $node"; collect(parts)])
        @test omr_report_runs(paths.root) == String[]
    end
    # y_feed and flow_factor: every run of the set, so that the set agrees within itself.
    for (field, value) in (("y_feed", 2.0^-3), ("flow_factor", 2.0^-1))
        paths = od_small()
        for run in od_set_runs(paths, node)
            omr_edit_toml!(joinpath(run, "omega.toml"), field => value)
        end
        refused(paths, "reference $field = $value, C2b $(c2b_node[field])")
    end
    # The small t_ads cases at ±4 s in D (pulse and held, as D's own set check needs), ±2 s in C2b.
    paths = od_small()
    for sign in ("p", "m"), kind in ("pulse", "held")
        run = paths.runs[("c2b_d", "om_c2b_d_$(node)_$(kind)_tads_s_$sign")]
        delta = sign == "p" ? 4.0 : -4.0
        omr_edit_toml!(joinpath(run, "omega.toml"), "delta" => delta)
        od_set_cycles!(run, kind == "held" ? (1:8) : [1], "t_ads_s", OMR_T_ADS + delta)
    end
    refused(paths, "held_tads_s_p delta = 4.0 s, C2b 2.0 s", "pulse_tads_s_m delta = -4.0 s, C2b -2.0 s")
    # The reference's cycle tolerance, and its warm-up tolerance (D's warm-up rows k = -4..0).
    for (field, ks) in (("cycle_nonlinear_tolerance", 1:8), ("warmup_nonlinear_tolerance", -4:0))
        paths = od_small()
        run = paths.runs[("c2b_d", "om_c2b_d_$(node)_reference")]
        omr_edit_toml!(joinpath(run, "omega.toml"), field => 2.0^-20)
        od_set_cycles!(run, ks, "nonlinear_tolerance", 2.0^-20)
        refused(paths, "reference $field = $(2.0^-20), C2b 1.0e-6")
    end
end

@testset "Option D (g): refusals before the run directory: D's sets not those of nodes.toml; C2b's sets not of one K or one warm-up [omega derivation, Sec. 17.4; experiments rule]" begin
    names = [n["name"] for n in TOML.parsefile(joinpath(ROOT, "experiments/configs/omega/nodes.toml"))["nodes"]]
    option_d = (;
        batch = OD_BATCH, response = od_padded(OMR_RESPONSE, 8), warmup = OMR_WARMUP + OMR_K,
        floor_shifts = Dict(1 => OMR_FLOOR_SHIFT), nodes = names[2:end], plants = true,
    )
    paths = od_small(; option_d)
    message = omr_refusal(paths)
    @test occursin("differ from nodes.toml", message)
    @test occursin("missing [\"c2b_d nominal $(names[1])\"]", message)
    @test occursin("c2b_d mild1", message) && occursin("c2b_d severe1", message)
    @test omr_report_runs(paths.root) == String[]

    paths = od_small(; responses = Dict(("c2b", "nominal", "l070_on") => od_padded(OMR_RESPONSE, 6)))
    message = omr_refusal(paths)
    @test occursin("C2b sets differ in K", message) && occursin("K = 6 at c2b nominal l070_on", message)
    @test occursin("K = 4 at c2b nominal $(names[1])", message)
    @test omr_report_runs(paths.root) == String[]

    paths = od_small(; warmups = Dict(("c2b", "nominal", "l070_on") => 2))
    message = omr_refusal(paths)
    @test occursin("C2b sets differ in warmup_cycles", message) && occursin("warmup_cycles = 2 at c2b nominal l070_on", message)
    @test occursin("warmup_cycles = 1 at c2b nominal $(names[1])", message)
    @test omr_report_runs(paths.root) == String[]
end

@testset "Option D (h): every row of option_d_criteria.csv, with unequal OD-47 ratios and a case not admitted [omega derivation, Sec. 17.4; OD-5, OD-43, OD-44, OD-47, OA3, OA9]" begin
    read_table = sandbox_global(shared_sandbox(OMR_SCRIPT), :read_table)
    names = [n["name"] for n in TOML.parsefile(joinpath(ROOT, "experiments/configs/omega/nodes.toml"))["nodes"]]
    # Node j's D response has R_8 = j 2^-10 and the default R_1..R_4, so at K_short = 4:
    # τ_c(4) = |W_h(2) − W_h(4)| = 9/64 and Δ_c^D = j 2^-10, the same for the node's 8 cases.
    responses = Dict(("c2b_d", "nominal", n) => od_padded(OMR_RESPONSE, 8; at = Dict(8 => j * 2.0^-10)) for (j, n) in enumerate(names))
    option_d = (;
        batch = OD_BATCH, response = od_padded(OMR_RESPONSE, 8), warmup = OMR_WARMUP + OMR_K,
        floor_shifts = Dict(1 => OMR_FLOOR_SHIFT), raff_shifts = Dict(6 => -1.0),
    )
    paths = od_small(; responses, option_d)
    held = paths.runs[("c2b_d", "om_c2b_d_$(names[end])_held_tads_l_p")]
    omr_break_c4!(held, 6)
    report = omr_main(paths)
    criteria = read_table(joinpath(report, "option_d_criteria.csv"))
    @test length(criteria) == 7
    criterion = name -> only(filter(r -> r["criterion"] == name, criteria))

    row = criterion("D admitted (OD-43) at K = 4")
    @test (row["status"], row["value"], row["limit"]) == ("reported", "95", "96")
    @test occursin("C4 invalid run 1", row["detail"]) && occursin("unusable 0", row["detail"])
    row = criterion("D C4 balance (OD-5)")
    @test (row["status"], row["value"], row["limit"], row["detail"]) == ("invalid runs", "1", "240", "invalid: $(basename(held))")
    row = criterion("D OA9 bitwise")
    @test (row["status"], row["value"], row["limit"]) == ("holds", "0", "12")
    # C2 holds in every case (D_K = 0): 95 among the admitted, 96 among all.
    row = criterion("D C2 at K = 4 (OD-44)")
    @test (row["status"], row["value"], row["limit"]) == ("reported", "95", "95")
    @test occursin("among all cases 96/96", row["detail"])
    # The references' N is 2 mol at k = 6 > K_short: the drift over k ≤ 4 is 1 mol.
    row = criterion("D OA3 reference drift (OD-15)")
    @test (row["status"], parse(Float64, row["value"]), row["limit"]) == ("reported", 1.0, "")
    row = criterion("D omega_n against C1 and C2b")
    @test (row["status"], row["value"], row["limit"]) == ("reported", "12", "12")
    # 96 ratios, 8 of each node's j 2^-10 / (9/64): the median of the 48th and 49th is that of j = 6 and 7.
    row = criterion("Option D truncation (OD-47)")
    @test (row["status"], row["value"], row["limit"]) == ("reported", "96", "96")
    ratio = j -> (j * 2.0^-10) / (9 / 64)
    m = match(r"min (\S+), median (\S+), max (\S+);", row["detail"])
    @test m !== nothing
    @test parse.(Float64, m.captures) == [ratio(1), (ratio(6) + ratio(7)) / 2, ratio(12)]
    @test occursin("every case with a ratio, admitted or not", row["detail"])
    # The excluded case's ratio is among them, as its own truncation row shows.
    truncation = only(filter(r -> r["node"] == names[end] && r["case"] == "tads_l_p", omr_table(report, "option_d_truncation.csv")))
    @test truncation["admitted"] == "false" && parse(Float64, truncation["ratio"]) == ratio(12)
end
