# Tests FT1-FT25 of docs/plans/haghpanah2013-reproduction-x2c-tests.md: the stoichiometric
# time of the breakthrough and the capacity basis (E1) of
# docs/derivations/haghpanah2013-x2c-front-time.md (analysis X2c, hypothesis H1), and the
# experiment experiments/x2c_front_time.jl with its configs. Expected values are closed
# forms written here from the spec's equations and the derivation, step functions worked by
# hand on dyadic data, values read from test/reference/ with load_reference, or the decided
# values of the test list (Sec. 2; defaults D1, D3, D5, D8; question 4). Nothing is written
# in the repository: the smoke run, the config copies and the synthetic reference files go
# under mktempdir(). Symbols are those of the X2b derivation, Sec. 8.
#
# Interfaces these tests fix, where the list names none:
# - `exit_y_envelopes` returns `(; breakpoints, y_lo, y_hi)`: `breakpoints` sorted and
#   distinct, from 0, made of 0 and every τ_j, τ_k - a_k and τ_k + a_k that is not
#   negative; `y_lo[k]`, `y_hi[k]` are y⁻, y⁺ on the open interval from `breakpoints[k]`
#   to `breakpoints[k + 1]`, the last interval open to the right;
# - `exit_flow_ratio_bands` returns `(; breakpoints, g_lo, g_hi, r_f)` with `breakpoints`
#   = [0, W_1..., W_2...] and g⁻, g⁺ on the five regions of derivation Sec. 5.2 in order,
#   the last (after W_2) open to the right; `retained_time_bounds` integrates both step
#   functions up to τ_e;
# - every refusal of a function is an `ArgumentError` naming each offending value followed
#   by its unit, "Pa" for P and "(dimensionless)" for every other value (τ, y, levels,
#   tolerances, g, r_f, window ends, intervals), as X2b's EV12; the scalar arguments are
#   checked before the data;
# - the script defines `x2c_settings(config, repository)`, which checks every entry of a
#   parsed config, reads `reference_file` relative to `repository` (an absolute path is
#   kept) and returns a NamedTuple with `stated` (`haghpanah2013_parameters()`), `y_feed`,
#   `y_fixed` ((τ, y, atol) per entry, config order), `y_crossings` ((τ, level, atol), config
#   order), `g_0`, `plateau_pairs` ((v id, T id) sorted by τ), `g_p`, `r_f`, `τ_e`, `W_1`,
#   `W_2` (each a 2-tuple), `readings` and `check_readings` (vectors of Symbols), `h_ε`,
#   `references` (one table per id used, in role order) and `final_readings` (the `T_final`
#   reading, then the `y_final` reading, each `(; entry, quantity, tau, assumed)`);
#   the script's `x2c_results(settings)` returns the summary (a `Dict`) and the text of
#   `envelope.csv`;
#   `main(config_path)` also refuses a `julia_threads` other than the running process's,
#   before any run directory;
# - the config holds `seed`, `[case]`, `[entries]` (`v_before`, `v_final`, `T_final` and
#   `y_final` one id each, every other role a list), `[reconstruction]` (`W1_end`,
#   `W2_start`, `W2_end`), `[readings]`, `[rounding]` (`h_eps`), `[execution]` and an empty
#   `[departures]`; an id may appear once in all of `[entries]`, and one listed twice or in
#   two roles is refused naming it and, for two roles, both roles;
# - where one change breaks several checks, the refusal is the first of: the keys and value
#   types of the tables; the ids of `[entries]` (unknown, listed twice, in two roles); each
#   entry alone (excluded, bound, unit, rtol, obtained, conditions, kind, parsed τ or
#   level, the level of a y_crossings entry); the order of the windows (W1 start ≤ W1_end
#   ≤ W2_start ≤ W2_end); then the entries against the regions, the pairs, the windows and
#   τ_e. Numbers appear in the config errors as Julia prints them (`string`), and the
#   windows are named W1 and W2;
# - `summary.toml` holds `conditional_on` (naming J1 and J5); `tau_e`; `r_f`, `g_0`, `g_p`,
#   `W1`, `W2` ([lo, hi] each); `W2_ends_at_tau_e`; `plateau_pairs`, one table per pair
#   sorted by τ (`tau`, `v_id`, `T_id`, `g`); `[Theta_V2]` (`r_f_lo`, `r_f_hi`, `hull`);
#   `[readings.<reading>.eps_hi]` and `.eps_lo` for the corners ε + h_ε and ε - h_ε, each
#   with `eps`, `Theta_P_H`, `E_star` (hull), `E_star_per_tau_e` (each end divided by τ_e)
#   and the tables `r_f_lo`, `r_f_hi` (`Theta_P` = Θ_P(r P_H), `Theta_f`, `E_star`);
#   `[check_readings.<reading>]` with `label` (naming D1) and the tables `eps_hi`, `eps_lo`
#   (`Theta_P_H`); and `references`, one table per id used (`id`, `role`, `value`, `atol`
#   and `tau` for a fixed-time entry or `level` for a crossing entry); and `final_readings`,
#   the check of J1 (question 4), the `T_final` table then the `y_final` table
#   (`reference_id`, `quantity`, `value`, `atol`, `rtol`, `obtained`, `tau`, `assumed`,
#   `agrees`). No key names beta or v_exit;
# - `envelope.csv` has the header
#   `tau_start,tau_end,y_lo,y_hi,g_lo_r_f_lo,g_hi_r_f_lo,g_lo_r_f_hi,g_hi_r_f_hi`, one row
#   per interval of the merged breakpoints, contiguous from 0 to τ_e, numbers at full
#   precision.
using CO2CaptureAdsorptionModels
using Test
using TOML

# smoke_run, smoke_repository_files and smoke_session_config (smoke.jl).
@isdefined(smoke_run) || include("smoke_helpers.jl")
@isdefined(call_sandbox) || include("../sandbox.jl")

const CCAM = CO2CaptureAdsorptionModels

const FT_CONFIG = joinpath(ROOT, "experiments", "configs", "x2c_front_time.toml")
const FT_SMOKE_CONFIG = joinpath(ROOT, "experiments", "configs", "x2c_front_time_smoke.toml")
const FT_SCRIPT = joinpath(ROOT, "experiments", "x2c_front_time.jl")
const FT_REFERENCE = joinpath(ROOT, "test", "reference", "haghpanah2013.toml")
# The X2b config, for the half-digit of ε shared by X2a-X2c (X2b test list Sec. 2).
const FT_X2B_CONFIG = joinpath(ROOT, "experiments", "configs", "x2b_exit_velocity.toml")
# The readings of default D1: the three compared, then the check.
const FT_BASES = (:particle, :double_voidage, :bulk_density, :no_density)
# The roles of [entries] (test list Sec. 2), in this order in the config.
const FT_ROLES = (
    "y_fixed", "y_crossings", "v_before", "v_plateau", "T_plateau", "v_final", "T_final", "y_final", "W1_crossings", "W2_crossings",
)
# Roles holding one id; every other role holds a list.
const FT_SINGLE_ROLES = ("v_before", "v_final", "T_final", "y_final")
# Data of FT14, dyadic: fixed and crossing entries meeting at τ_1 = 64 and τ_2 = 256.
const FT14_FIXED = [(64.0, 0.0, 0.0), (256.0, 0.5, 0.0)]
const FT14_CROSSINGS = [(64.0, 0.25, 0.0), (256.0, 0.25, 0.0)]

"""
    ft_caught(f::Function) -> Union{Nothing, Exception}

The exception `f()` throws, or `nothing` if it returns.
"""
function ft_caught(f::Function)
    try
        f()
    catch err
        return err
    end
    return nothing
end

"""
    ft_test_refused(f::Function, fragments::AbstractVector{<:AbstractString}; any_of::AbstractVector{<:AbstractString} = String[]) -> Nothing

Assert that `f()` throws an `ArgumentError` whose message contains every one of
`fragments` and, if `any_of` is not empty, at least one of `any_of`.
"""
function ft_test_refused(
        f::Function, fragments::AbstractVector{<:AbstractString}; any_of::AbstractVector{<:AbstractString} = String[],
    )
    err = ft_caught(f)
    @test err isa ArgumentError
    message = err === nothing ? "" : sprint(showerror, err)
    for fragment in fragments
        @test occursin(fragment, message)
    end
    isempty(any_of) || @test any(fragment -> occursin(fragment, message), any_of)
    return nothing
end

"""
    ft_d(value::Real) -> String

`value` followed by the unit of a dimensionless value, as the refusals print it.
"""
ft_d(value::Real) = "$value (dimensionless)"

"""
    ft_script_sandbox() -> Module

A fresh module with `experiments/x2c_front_time.jl` included (its `main` is not called).
"""
function ft_script_sandbox()
    sandbox = Module(gensym(:x2c))
    Base.include(sandbox, FT_SCRIPT)
    return sandbox
end

"""
    ft_q_hat(p::Haghpanah2013Parameters, P::Real) -> Real

The equilibrium CO2 loading per kg, q̂*_CO2 (mol kg⁻¹), of Eq. (37) with the affinities
of Eqs. (38), (39), written out here from the Table 2 values per kg of `p.isotherm`, at
the feed state: c_CO2 = y_feed P/(R T_feed), c_N2 = (1 - y_feed) P/(R T_feed) at the
pressure `P` (Pa), with R (Pa m³ mol⁻¹ K⁻¹) and T_feed (K) of the column and y_feed of the
operating group. Competitive through the sums over both components.
Ref: [haghpanah2013, Eqs. (37)-(39); Table 2]; derivation Sec. 4.
"""
function ft_q_hat(p::Haghpanah2013Parameters, P::Real)
    c, o, iso = p.column, p.operating, p.isotherm
    RT = c.R * c.T_feed
    c_CO2 = o.y_feed * P / RT
    c_N2 = (1 - o.y_feed) * P / RT
    b = (iso.b_0[1] * exp(-iso.ΔU_b[1] / RT), iso.b_0[2] * exp(-iso.ΔU_b[2] / RT))
    d = (iso.d_0[1] * exp(-iso.ΔU_d[1] / RT), iso.d_0[2] * exp(-iso.ΔU_d[2] / RT))
    return iso.q_sb[1] * b[1] * c_CO2 / (1 + b[1] * c_CO2 + b[2] * c_N2) +
        iso.q_sd[1] * d[1] * c_CO2 / (1 + d[1] * c_CO2 + d[2] * c_N2)
end

"""
    ft_theta_P(p::Haghpanah2013Parameters, P::Real) -> Real

The stoichiometric time Θ_P(P) of (X2c-5), 1, on the E1 (a) basis (χ = 1), written here:
P/P_H + ((1-ε)/ε) ρ_s q̂*_CO2/(y_feed c_0), with c_0 = P_H/(R T_feed), q̂* from `ft_q_hat`
at the pressure `P` (Pa), and ε, ρ_s (kg m⁻³), P_H (Pa), y_feed of `p`.
Ref: derivation (X2c-5); [haghpanah2013, Eqs. (37)-(39); Table 3; E1 (a)].
"""
function ft_theta_P(p::Haghpanah2013Parameters, P::Real)
    c, o = p.column, p.operating
    c_0 = o.P_H / (c.R * c.T_feed)
    return P / o.P_H + (1 - c.ε) / c.ε * c.ρ_s * ft_q_hat(p, P) / (o.y_feed * c_0)
end

"""
    ft_with_operating(p::Haghpanah2013Parameters, y_feed::Real) -> OperatingParameters

The operating group of `p` with the CO2 feed fraction `y_feed` (1), through the
validating constructor, which accepts y_feed = 0.
"""
function ft_with_operating(p::Haghpanah2013Parameters, y_feed::Real)
    o = p.operating
    return OperatingParameters(o.P_H, o.P_I, o.P_L, o.v_feed, y_feed, o.λ, o.t_press, o.t_ads, o.t_bd, o.t_evac)
end

"""
    ft_step_integral(breakpoints::AbstractVector{<:Real}, values::AbstractVector{<:Real}, τ_e::Real) -> Float64

The integral from 0 to `τ_e` of the step function equal to `values[k]` between
`breakpoints[k]` and `breakpoints[k + 1]`, the last value continuing to `τ_e` (1).
"""
function ft_step_integral(breakpoints::AbstractVector{<:Real}, values::AbstractVector{<:Real}, τ_e::Real)
    ends = [breakpoints[2:end]; τ_e]
    return sum((ends[k] - breakpoints[k]) * values[k] for k in eachindex(values))
end

"""
    ft_step_value(breakpoints::AbstractVector{<:Real}, values::AbstractVector{<:Real}, τ::Real) -> Float64

The value at `τ` (1, not a breakpoint) of the step function equal to `values[k]` between
`breakpoints[k]` and `breakpoints[k + 1]`, the last interval open to the right.
"""
ft_step_value(breakpoints::AbstractVector{<:Real}, values::AbstractVector{<:Real}, τ::Real) = values[searchsortedlast(breakpoints, τ)]

"""
    ft_tau(entry::ReferenceEntry) -> Float64

The τ of a fixed-time V2 entry, parsed from `tau = <x>` in its `conditions` (test list
Sec. 2).
"""
function ft_tau(entry::ReferenceEntry)
    m = match(r"tau = ([-+0-9.eE]+)", entry.conditions)
    m === nothing && error("reference entry $(entry.id) gives no `tau = <x>` in its conditions")
    return parse(Float64, only(m.captures))
end

"""
    ft_level(entry::ReferenceEntry) -> Float64

The level of a V2 crossing entry, parsed from `crosses <x>` in its `quantity` (test list
Sec. 2).
"""
function ft_level(entry::ReferenceEntry)
    m = match(r"crosses ([-+0-9.eE]+)", entry.quantity)
    m === nothing && error("reference entry $(entry.id) gives no `crosses <x>` in its quantity")
    return parse(Float64, only(m.captures))
end

"""
    ft_kind(entry::ReferenceEntry) -> Tuple{Symbol, String}

The form, `:fixed` or `:crossing`, and the quantity, `"y_CO2"`, `"T/T0"` or `"v/v0"`, of
a V2 entry, read from its `quantity` (test list Sec. 2): a crossing entry's quantity
starts with "tau at which" and names the quantity next; a fixed-time entry's starts with
the quantity.
"""
function ft_kind(entry::ReferenceEntry)
    prefix = "tau at which "
    crossing = startswith(entry.quantity, prefix)
    return (crossing ? :crossing : :fixed), String(first(split(chopprefix(entry.quantity, prefix))))
end

"""
    ft_flow_ratio(v::ReferenceEntry, T::ReferenceEntry) -> NTuple{2, Float64}

The interval of g = v̄/T̄ from a v/v0 entry `v` and a T/T0 entry `T` at the same τ,
((V_v - a_v)/(V_T + a_T), (V_v + a_v)/(V_T - a_T)), 1, written here.
Ref: derivation Secs. 5.2, 5.3.
"""
ft_flow_ratio(v::ReferenceEntry, T::ReferenceEntry) = ((v.value - v.atol) / (T.value + T.atol), (v.value + v.atol) / (T.value - T.atol))

"""
    ft_inputs(config::AbstractDict, repository::AbstractString) -> NamedTuple

The inputs of the reconstruction of a parsed x2c `config`, rebuilt here from the
reference file (read with `load_reference`, relative to `repository`) and the config, by
the rules of test list Sec. 2 and derivation Sec. 5: `entries` (by id), `y_fixed`
((τ, y, atol), config order), `y_crossings` ((τ, level, atol), config order), `g_0`
(v/v0 before W1 with T̄ = 1), `plateau_taus`, `plateau_pairs` ((v id, T id) by τ),
`g_pairs`, `g_p` (their hull, default D9), `r_f` (the v_final interval), `τ_e`, `W_1`
(starting at the lowest τ - atol of the W1 crossings, default D3), `W_2` and `y_feed`.
"""
function ft_inputs(config::AbstractDict, repository::AbstractString)
    entries = Dict(e.id => e for e in load_reference(joinpath(repository, config["case"]["reference_file"])))
    roles = config["entries"]
    y_fixed = [(ft_tau(entries[id]), entries[id].value, entries[id].atol) for id in roles["y_fixed"]]
    y_crossings = [(entries[id].value, ft_level(entries[id]), entries[id].atol) for id in roles["y_crossings"]]
    before = entries[roles["v_before"]]
    g_0 = (before.value - before.atol, before.value + before.atol)
    v_by_tau = Dict(ft_tau(entries[id]) => id for id in roles["v_plateau"])
    T_by_tau = Dict(ft_tau(entries[id]) => id for id in roles["T_plateau"])
    plateau_taus = sort!(collect(keys(v_by_tau)))
    plateau_pairs = [(v_by_tau[τ], T_by_tau[τ]) for τ in plateau_taus]
    g_pairs = [ft_flow_ratio(entries[v], entries[T]) for (v, T) in plateau_pairs]
    g_p = (minimum(first, g_pairs), maximum(last, g_pairs))
    final = entries[roles["v_final"]]
    r_f = (final.value - final.atol, final.value + final.atol)
    τ_e = ft_tau(final)
    W1_start = minimum(entries[id].value - entries[id].atol for id in roles["W1_crossings"])
    reconstruction = config["reconstruction"]
    W_1 = (W1_start, Float64(reconstruction["W1_end"]))
    W_2 = (Float64(reconstruction["W2_start"]), Float64(reconstruction["W2_end"]))
    y_feed = haghpanah2013_parameters().operating.y_feed
    return (; entries, y_fixed, y_crossings, g_0, plateau_taus, plateau_pairs, g_pairs, g_p, r_f, τ_e, W_1, W_2, y_feed)
end

"""
    ft_role_ids(config::AbstractDict) -> Vector{Pair{String, String}}

Every id of the parsed config's `[entries]` with its role, `id => role`, in the order of
`FT_ROLES` and of each list.
"""
function ft_role_ids(config::AbstractDict)
    roles = config["entries"]
    return [id => role for role in FT_ROLES for id in (role in FT_SINGLE_ROLES ? [roles[role]] : roles[role])]
end

"""
    ft_synthetic_entry(id::AbstractString, quantity::AbstractString, tau::AbstractString, value::Real, atol::Real) -> Dict{String, Any}

A V2-like reference entry (unit 1, rtol 0, digitised) with the given `id`, `quantity`,
`value` and `atol`, and conditions "V2: synthetic entry of the X2c tests" followed by
`tau` (e.g. "; tau = 400", or "" for a crossing entry), labelled as synthetic in every
text field.
"""
function ft_synthetic_entry(id::AbstractString, quantity::AbstractString, tau::AbstractString, value::Real, atol::Real)
    return Dict{String, Any}(
        "id" => id, "quantity" => "$quantity (synthetic, X2c tests)",
        "conditions" => "V2: synthetic entry of the X2c tests$tau", "value" => value, "unit" => "1", "rtol" => 0.0,
        "atol" => atol, "source" => "synthetic entry of the X2c tests", "obtained" => "digitised",
        "tolerance_basis" => "synthetic",
    )
end

"""
    ft_reference_file(directory::AbstractString, alters::AbstractDict, extra::AbstractVector) -> String

A copy of the reference file, written to `directory`, in which each entry whose id is a
key of `alters` has the fields of `alters[id]` changed or added, and the entries `extra`
(each a full entry, as a `Dict`) are appended. The real file is only read. Return its path.
"""
function ft_reference_file(directory::AbstractString, alters::AbstractDict, extra::AbstractVector)
    reference = TOML.parsefile(FT_REFERENCE)
    @test issubset(keys(alters), [entry["id"] for entry in reference["reference"]])
    for entry in reference["reference"]
        haskey(alters, entry["id"]) && merge!(entry, alters[entry["id"]])
    end
    append!(reference["reference"], extra)
    path = joinpath(directory, "reference_$(length(readdir(directory)) + 1).toml")
    open(io -> TOML.print(io, reference), path, "w")
    return path
end

"""
    ft_changed(config::AbstractDict, table::AbstractString, changes::Pair...) -> Dict{String, Any}

A copy of the parsed `config` with the entries `changes` (`key => value`) of its table
`[table]` set; the original is not changed.
"""
function ft_changed(config::AbstractDict, table::AbstractString, changes::Pair...)
    return merge(config, Dict{String, Any}(table => merge(config[table], Dict{String, Any}(changes...))))
end

"""
    ft_write_config(config::AbstractDict, name::AbstractString) -> String

`config` written as TOML into a new temporary directory under the file name `name`.
Return its path.
"""
function ft_write_config(config::AbstractDict, name::AbstractString)
    path = joinpath(mktempdir(), name)
    open(io -> TOML.print(io, config), path, "w")
    return path
end

"""
    ft_keys(x::Any) -> Vector{String}

Every key of the parsed TOML value `x`, at any depth.
"""
function ft_keys(x::Any)
    x isa AbstractDict && return reduce(vcat, ([String(k); ft_keys(v)] for (k, v) in x); init = String[])
    x isa AbstractVector && return reduce(vcat, (ft_keys(v) for v in x); init = String[])
    return String[]
end

@testset "FT1: capacity_basis_factor gives χ of each reading of E1 and refuses an unknown basis [E1; default D1; derivation Sec. 4]" begin
    c = haghpanah2013_parameters().column
    expected = (particle = 1.0, double_voidage = 1 - c.ε, bulk_density = 1 / (1 - c.ε), no_density = 1 / c.ρ_s)
    @testset "$basis" for basis in FT_BASES
        # Round-off only.
        @test CCAM.capacity_basis_factor(c, basis) ≈ expected[basis] rtol = 1.0e-14
    end
    ft_test_refused(() -> CCAM.capacity_basis_factor(c, :volumetric_bed_x), ["volumetric_bed_x"])
end

@testset "FT2: stoichiometric_time at P_H on the particle basis is (X2c-5) written from Table 2 and Eqs. (37)-(39) [derivation (X2c-5); haghpanah2013, Eqs. (37)-(39); E1 (a)]" begin
    p = haghpanah2013_parameters()
    o, c = p.operating, p.column
    Θ = CCAM.stoichiometric_time(o, c, haghpanah2013_isotherm(p), o.P_H; basis = :particle)
    # Round-off in exp and in the sums of Eq. (37).
    @test Θ ≈ ft_theta_P(p, o.P_H) rtol = 1.0e-12
end

@testset "FT3: at P_H the stoichiometric time is 1 + ψ x*/y_feed with ψ of SI Table 1 [haghpanah2013, SI Table 1; A1; Sec. 6.4; derivation Sec. 3.4]" begin
    p = haghpanah2013_parameters()
    o, c = p.operating, p.column
    # Table 3 rules: P_0 = P_H, T_0 = T_feed, q_s0 = q_sb,N2 (here per m³ of particle, E1 (a)).
    q_s0 = c.ρ_s * p.isotherm.q_sb[2]
    ψ = c.R * c.T_feed * q_s0 * (1 - c.ε) / (o.P_H * c.ε)
    x_star = c.ρ_s * ft_q_hat(p, o.P_H) / q_s0
    Θ = CCAM.stoichiometric_time(o, c, haghpanah2013_isotherm(p), o.P_H; basis = :particle)
    # Round-off in exp, as FT2.
    @test Θ ≈ 1 + ψ * x_star / o.y_feed rtol = 1.0e-12
end

@testset "FT4: with every saturation concentration zero the stoichiometric time is the gas holdup P/P_H [derivation (X2c-5); analytical]" begin
    p = haghpanah2013_parameters()
    o, c = p.operating, p.column
    iso = haghpanah2013_isotherm(p)
    empty = Haghpanah2013Isotherm((0.0, 0.0), (0.0, 0.0), iso.b_0, iso.d_0, iso.ΔU_b, iso.ΔU_d, iso.R)
    @testset "$basis, P = $factor P_H" for basis in FT_BASES, factor in (1.0, 1.05, 1.1)
        P = factor * o.P_H
        # The capacity term is exactly 0; a few ulp from forming P/P_H.
        @test CCAM.stoichiometric_time(o, c, empty, P; basis) ≈ P / o.P_H rtol = 1.0e-15
    end
    @test CCAM.stoichiometric_time(o, c, empty, o.P_H; basis = :particle) ≈ 1 rtol = 1.0e-15
end

@testset "FT5: Henry limit, Θ_P(P_H) - 1 is linear in the CO2 affinities [haghpanah2013, Eq. (37), limit c_CO2 → 0; derivation (X2c-5)]" begin
    p = haghpanah2013_parameters()
    c, iso = p.column, p.isotherm
    RT = c.R * c.T_feed
    c_0 = p.operating.P_H / RT
    b = (iso.b_0[1] * exp(-iso.ΔU_b[1] / RT), iso.b_0[2] * exp(-iso.ΔU_b[2] / RT))
    d_CO2 = iso.d_0[1] * exp(-iso.ΔU_d[1] / RT)
    # y_feed such that b_CO2 c_CO2 = 1e-6 at P_H.
    y_feed = 1.0e-6 / (b[1] * c_0)
    o = ft_with_operating(p, y_feed)
    Θ = CCAM.stoichiometric_time(o, c, haghpanah2013_isotherm(p), o.P_H; basis = :particle)
    henry = (1 - c.ε) / c.ε * c.ρ_s * (iso.q_sb[1] * b[1] / (1 + b[2] * c_0) + iso.q_sd[1] * d_CO2)
    # First-order remainder b c = 1e-6, times 10 for margin.
    @test Θ - 1 ≈ henry rtol = 1.0e-5
end

@testset "FT6: stoichiometric_time increases strictly with P; final_inventory_bounds is (Θ_P(P_H), Θ_P(r_f P_H)) [derivation (X2c-6), (X2c-7); invariant]" begin
    p = haghpanah2013_parameters()
    o, c = p.operating, p.column
    iso = haghpanah2013_isotherm(p)
    P = range(o.P_H, 1.1 * o.P_H; length = 101)
    @testset "$basis" for basis in FT_BASES
        Θ = [CCAM.stoichiometric_time(o, c, iso, x; basis) for x in P]
        @test all(>(0), diff(Θ))
        r_f = 1.03
        @test CCAM.final_inventory_bounds(o, c, iso, r_f; basis) ==
            (CCAM.stoichiometric_time(o, c, iso, o.P_H; basis), CCAM.stoichiometric_time(o, c, iso, r_f * o.P_H; basis))
        lo, hi = CCAM.final_inventory_bounds(o, c, iso, 1.0; basis)
        @test lo == hi
    end
    ft_test_refused(() -> CCAM.final_inventory_bounds(o, c, iso, 0.99; basis = :particle), ["r_f", ft_d(0.99)])
end

@testset "FT7: the readings change only the capacity term, by the factor χ [derivation Sec. 1 (one group); default D1]" begin
    p = haghpanah2013_parameters()
    o, c = p.operating, p.column
    iso = haghpanah2013_isotherm(p)
    capacity(basis::Symbol) = CCAM.stoichiometric_time(o, c, iso, o.P_H; basis) - 1
    ratios = (double_voidage = 1 - c.ε, bulk_density = 1 / (1 - c.ε), no_density = 1 / c.ρ_s)
    @testset "$basis" for basis in (:double_voidage, :bulk_density, :no_density)
        # A few floating-point operations apart; 1e-14 is about 50 ulp.
        @test capacity(basis) / capacity(:particle) ≈ ratios[basis] rtol = 1.0e-14
    end
end

@testset "FT8: the two rounding corners of ε differ from the base case in ε only and span Θ_P(P_H) [test list Sec. 2; X2b test list Sec. 2; default D5]" begin
    p = haghpanah2013_parameters()
    c, o = p.column, p.operating
    h_ε = TOML.parsefile(FT_CONFIG)["rounding"]["h_eps"]
    first_corner, second_corner = CCAM.rounding_corners(p, 0.0, h_ε, 0.0)
    @test first_corner.column.ε == c.ε + h_ε
    @test second_corner.column.ε == c.ε - h_ε
    for corner in (first_corner, second_corner)
        for name in fieldnames(ColumnParameters)
            name == :ε || @test getfield(corner.column, name) == getfield(c, name)
        end
        @test corner.isotherm == p.isotherm
        @test corner.operating == p.operating
    end
    @testset "$basis" for basis in FT_BASES
        Θ(corner::Haghpanah2013Parameters) =
            CCAM.stoichiometric_time(corner.operating, corner.column, haghpanah2013_isotherm(corner), o.P_H; basis)
        @test Θ(second_corner) > Θ(first_corner)
    end
end

@testset "FT9: flow_ratio_bounds is ((V_v - a_v)/(V_T + a_T), (V_v + a_v)/(V_T - a_T)) [derivation Sec. 5.3; closed form]" begin
    cases = ((1.2173, 0.0059, 1.2044, 0.0059), (0.9054, 0.0059, 1.0, 0.0), (1.5, 0.25, 1.25, 0.125))
    @testset "$case" for case in cases
        V_v, a_v, V_T, a_T = case
        @test CCAM.flow_ratio_bounds(V_v, a_v, V_T, a_T) == ((V_v - a_v) / (V_T + a_T), (V_v + a_v) / (V_T - a_T))
    end
    ft_test_refused(() -> CCAM.flow_ratio_bounds(1.2, 0.01, 0.5, 0.5), ["a_T", ft_d(0.5)])
    ft_test_refused(() -> CCAM.flow_ratio_bounds(1.2, 0.01, 0.5, 0.75), ["a_T", ft_d(0.75)])
    ft_test_refused(() -> CCAM.flow_ratio_bounds(1.2, -0.01, 1.2, 0.01), ["a_v", ft_d(-0.01)])
    ft_test_refused(() -> CCAM.flow_ratio_bounds(1.2, 0.01, 1.2, -0.01), ["a_T", ft_d(-0.01)])
end

@testset "FT10: exit_y_envelopes on a set worked by hand [derivation Sec. 5.3; construction]" begin
    fixed = [(1.0, 1 / 8, 1 / 64), (4.0, 3 / 8, 1 / 32)]
    crossings = [(2.0, 1 / 4, 1 / 2)]
    expected_breakpoints = [0, 1, 3 / 2, 5 / 2, 4]
    expected_lo = [0, 7 / 64, 7 / 64, 1 / 4, 11 / 32]
    expected_hi = [9 / 64, 1 / 4, 13 / 32, 13 / 32, 1 / 2]
    # The entries in either order give the same envelopes.
    @testset "fixed entries $(order)" for order in ("in order", "reversed")
        env = CCAM.exit_y_envelopes(order == "in order" ? fixed : reverse(fixed), crossings, 1 / 2)
        @test env.breakpoints == expected_breakpoints
        @test env.y_lo == expected_lo
        @test env.y_hi == expected_hi
    end
end

@testset "FT11: the envelopes of a sampled logistic curve contain it, and their integrals bracket its closed-form integral [J3; derivation Sec. 5.3; closed form]" begin
    y_feed, τ_m, s = 0.15, 500.0, 20.0
    y(τ::Real) = y_feed / (1 + exp(-(τ - τ_m) / s))
    fixed = [(τ, y(τ), 1.0e-3) for τ in 300.0:50.0:700.0]
    levels = y_feed .* (0.1, 0.25, 0.5, 0.75, 0.9)
    # Crossing times from the inverse of the logistic.
    crossings = [(τ_m + s * log(ℓ / (y_feed - ℓ)), ℓ, 0.5) for ℓ in levels]
    env = CCAM.exit_y_envelopes(fixed, crossings, y_feed)
    # 10⁴ times between the breakpoints (none of them is a breakpoint).
    τ = [(k - 0.5) / 10 for k in 1:10_000]
    lo = [ft_step_value(env.breakpoints, env.y_lo, t) for t in τ]
    hi = [ft_step_value(env.breakpoints, env.y_hi, t) for t in τ]
    @test all(lo .<= y.(τ) .<= hi)
    τ_e = 1000.0
    # ∫_0^τ_e y dτ = y_feed s [log(1 + exp((τ - τ_m)/s))] from 0 to τ_e.
    integral = y_feed * s * (log1p(exp((τ_e - τ_m) / s)) - log1p(exp(-τ_m / s)))
    @test ft_step_integral(env.breakpoints, env.y_lo, τ_e) <= integral <= ft_step_integral(env.breakpoints, env.y_hi, τ_e)
end

@testset "FT12: data J3 cannot fit are refused, naming both entries or both region values [derivation Sec. 5.3; J3]" begin
    # A later entry's y + a (0.051) lies below an earlier entry's y - a (0.099).
    fixed = [(100.0, 0.1, 0.001), (200.0, 0.05, 0.001)]
    ft_test_refused(() -> CCAM.exit_y_envelopes(fixed, NTuple{3, Float64}[], 0.15), [ft_d(100.0), ft_d(200.0)])
    W_1, W_2 = (32.0, 64.0), (128.0, 256.0)
    # g_p^hi = 0.625 < g_0^lo = 0.875.
    ft_test_refused(
        () -> CCAM.exit_flow_ratio_bands((0.875, 0.9375), (0.5, 0.625), 1.125, W_1, W_2), [ft_d(0.625), ft_d(0.875)],
    )
    # r_f = 1.125 < g_p^lo = 1.25.
    ft_test_refused(
        () -> CCAM.exit_flow_ratio_bands((0.5, 0.625), (1.25, 1.5), 1.125, W_1, W_2), [ft_d(1.125), ft_d(1.25)],
    )
end

@testset "FT13: one sharp front, retained_time_bounds is (τ_b - δ ℓ_min/y_feed, τ_b + δ (1 - ℓ_max/y_feed)) and converges to τ_b [derivation (X2c-4), (X2c-9); closed form]" begin
    y_feed, τ_b, τ_e = 1 / 2, 512.0, 1024.0
    levels = (1 / 8, 1 / 4, 3 / 8)
    widths = Dict{Float64, Float64}()
    @testset "δ = $δ" for δ in (4.0, 2.0)
        fixed = [(τ_b - δ, 0.0, 0.0), (τ_b + δ, y_feed, 0.0)]
        crossings = [(τ_b, ℓ, 0.0) for ℓ in levels]
        env = CCAM.exit_y_envelopes(fixed, crossings, y_feed)
        bands = CCAM.exit_flow_ratio_bands((1.0, 1.0), (1.0, 1.0), 1.0, (τ_b - δ, τ_b + δ), (τ_b + 2δ, τ_e))
        lo, hi = CCAM.retained_time_bounds(env, bands, τ_e, y_feed)
        @test (lo, hi) == (τ_b - δ * minimum(levels) / y_feed, τ_b + δ * (1 - maximum(levels) / y_feed))
        @test (lo, hi) == (δ == 4 ? (511.0, 513.0) : (511.5, 512.5))
        @test abs(lo - τ_b) <= δ && abs(hi - τ_b) <= δ
        widths[δ] = hi - lo
    end
    @test widths[2.0] < widths[4.0]
end

@testset "FT14: two transitions, Θ_V2 = r_f τ_1 + (r_f - g_p y_p/y_feed)(τ_2 - τ_1) with J6 after W_2 [derivation (X2c-8), (X2c-9); Sec. 5.2; closed form]" begin
    y_feed, y_p, τ_1, τ_2, τ_e = 1 / 2, 1 / 4, 64.0, 256.0, 512.0
    g_0, g_p, r_f = (3 / 4, 3 / 4), (1.0, 1.0), 9 / 8
    # Fixed and crossing entries meet at 64 and 256, and the level 1/4 repeats.
    @test ft_caught(() -> CCAM.exit_y_envelopes(FT14_FIXED, FT14_CROSSINGS, y_feed)) === nothing
    env = CCAM.exit_y_envelopes(FT14_FIXED, FT14_CROSSINGS, y_feed)
    @test env.breakpoints == [0, τ_1, τ_2]
    @test env.y_lo == env.y_hi == [0, y_p, y_feed]
    # The five regions of derivation Sec. 5.2, the windows of zero width.
    bands = CCAM.exit_flow_ratio_bands(g_0, g_p, r_f, (τ_1, τ_1), (τ_2, τ_2))
    @test bands.breakpoints == [0, τ_1, τ_1, τ_2, τ_2]
    @test bands.g_lo == [g_0[1], g_0[1], g_p[1], g_p[1], r_f]
    @test bands.g_hi == [g_0[2], g_p[2], g_p[2], r_f, r_f]
    @test bands.r_f == r_f
    expected = r_f * τ_1 + (r_f - g_p[1] * y_p / y_feed) * (τ_2 - τ_1)
    @test expected == 192
    @test CCAM.retained_time_bounds(env, bands, τ_e, y_feed) == (expected, expected)
end

@testset "FT15: Θ_V2 does not depend on τ_e with J6 at the final state; without J6 its upper end grows with τ_e [derivation Secs. 5.1, 5.2]" begin
    y_feed, y_p, τ_1, τ_2 = 1 / 2, 1 / 4, 64.0, 256.0
    g_0, g_p, r_f = (3 / 4, 3 / 4), (1.0, 1.0), 9 / 8
    env = CCAM.exit_y_envelopes(FT14_FIXED, FT14_CROSSINGS, y_feed)
    @testset "(i) W_2 = [256, 256], J6 after it, τ_e = $τ_e" for τ_e in (512.0, 1024.0)
        bands = CCAM.exit_flow_ratio_bands(g_0, g_p, r_f, (τ_1, τ_1), (τ_2, τ_2))
        @test CCAM.retained_time_bounds(env, bands, τ_e, y_feed) == (192, 192)
    end
    upper = Dict{Float64, Float64}()
    @testset "(ii) W_2 = [256, τ_e], τ_e = $τ_e" for τ_e in (512.0, 1024.0)
        bands = CCAM.exit_flow_ratio_bands(g_0, g_p, r_f, (τ_1, τ_1), (τ_2, τ_e))
        lo, hi = CCAM.retained_time_bounds(env, bands, τ_e, y_feed)
        @test lo == 192
        @test hi == r_f * τ_e - g_p[1] * (y_p / y_feed) * (τ_2 - τ_1) - g_p[1] * (τ_e - τ_2)
        upper[τ_e] = hi
    end
    @test upper[1024.0] > upper[512.0]
end

@testset "FT16: retained_time_interval is the hull over the ends of r_f, and widening a tolerance never narrows it [derivation Sec. 5.3; invariant]" begin
    y_feed, τ_e = 1 / 2, 1024.0
    fixed = [(64.0, 1 / 16, 1 / 64), (256.0, 3 / 8, 1 / 32), (512.0, 15 / 32, 1 / 64)]
    crossings = [(128.0, 1 / 4, 4.0), (384.0, 7 / 16, 8.0)]
    g_0, g_p, r_f = (3 / 4, 7 / 8), (1.0, 9 / 8), (17 / 16, 19 / 16)
    W_1, W_2 = (32.0, 160.0), (256.0, 1024.0)
    interval(fixed::AbstractVector, crossings::AbstractVector, g_0::Tuple, g_p::Tuple, r_f::Tuple) =
        CCAM.retained_time_interval(CCAM.exit_y_envelopes(fixed, crossings, y_feed), g_0, g_p, r_f, W_1, W_2, τ_e, y_feed)
    base = interval(fixed, crossings, g_0, g_p, r_f)

    env = CCAM.exit_y_envelopes(fixed, crossings, y_feed)
    ends = [CCAM.retained_time_bounds(env, CCAM.exit_flow_ratio_bands(g_0, g_p, r, W_1, W_2), τ_e, y_feed) for r in r_f]
    @test base == CCAM.interval_hull(ends)
    @test base[1] < base[2]

    widen(g::Tuple) = (g[1] - 1 / 16, g[2] + 1 / 16)
    doubled(entries::AbstractVector, k::Integer) = [j == k ? (e[1], e[2], 2 * e[3]) : e for (j, e) in enumerate(entries)]
    cases = [
        ["fixed entry $k" => (doubled(fixed, k), crossings, g_0, g_p, r_f) for k in eachindex(fixed)];
        ["crossing entry $k" => (fixed, doubled(crossings, k), g_0, g_p, r_f) for k in eachindex(crossings)];
        "g_0" => (fixed, crossings, widen(g_0), g_p, r_f);
        "g_p" => (fixed, crossings, g_0, widen(g_p), r_f);
        "r_f" => (fixed, crossings, g_0, g_p, widen(r_f))
    ]
    @testset "widen $label" for (label, data) in cases
        lo, hi = interval(data...)
        @test lo <= base[1]
        @test hi >= base[2]
    end

    # FT14's data: envelopes and bands coincide on every interval.
    env14 = CCAM.exit_y_envelopes(FT14_FIXED, FT14_CROSSINGS, y_feed)
    lo, hi = CCAM.retained_time_interval(env14, (3 / 4, 3 / 4), (1.0, 1.0), (9 / 8, 9 / 8), (64.0, 64.0), (256.0, 256.0), 512.0, y_feed)
    @test lo == hi == 192
end

@testset "FT17: excess_inflow_bounds is (Θ_f^lo - Θ_V2^hi, Θ_f^hi - Θ_V2^lo) [derivation Sec. 7]" begin
    Θ_f, Θ_V2 = (1024.0, 1032.0), (992.0, 1248.0)
    @test CCAM.excess_inflow_bounds(Θ_f, Θ_V2) == (Θ_f[1] - Θ_V2[2], Θ_f[2] - Θ_V2[1])
    @test CCAM.excess_inflow_bounds(Θ_f, Θ_V2) == (-224.0, 40.0)
end

@testset "FT18: input validation names the value and its unit [julia-code rule; decision 3]" begin
    p = haghpanah2013_parameters()
    o, c = p.operating, p.column
    iso = haghpanah2013_isotherm(p)

    @testset "stoichiometric_time and final_inventory_bounds" begin
        ft_test_refused(() -> CCAM.stoichiometric_time(o, c, iso, 0.0; basis = :particle), ["P", "0.0 Pa"])
        ft_test_refused(() -> CCAM.stoichiometric_time(o, c, iso, -1.0e5; basis = :particle), ["P", "-100000.0 Pa"])
        o_0 = ft_with_operating(p, 0.0)
        ft_test_refused(() -> CCAM.stoichiometric_time(o_0, c, iso, o.P_H; basis = :particle), ["y_feed", ft_d(0.0)])
        # An isotherm with another gas constant: the stoichiometric time and Eq. (38) use the
        # one R of Table 3 (decision 3).
        iso_R = Haghpanah2013Isotherm(p.isotherm, c.ρ_s, 8.314462618)
        ft_test_refused(
            () -> CCAM.stoichiometric_time(o, c, iso_R, o.P_H; basis = :particle),
            ["$(c.R) Pa m³ mol⁻¹ K⁻¹", "8.314462618 Pa m³ mol⁻¹ K⁻¹", "stoichiometric time"],
        )
        ft_test_refused(() -> CCAM.final_inventory_bounds(o, c, iso, 0.5; basis = :particle), ["r_f", ft_d(0.5)])
    end

    @testset "exit_y_envelopes" begin
        none = NTuple{3, Float64}[]
        ft_test_refused(() -> CCAM.exit_y_envelopes([(1.0, 0.125, -0.015625)], none, 0.5), [ft_d(-0.015625)])
        ft_test_refused(() -> CCAM.exit_y_envelopes(none, [(2.0, 0.25, -0.5)], 0.5), [ft_d(-0.5)])
        for level in (0.75, 0.5, 0.0, -0.125)
            ft_test_refused(() -> CCAM.exit_y_envelopes(none, [(2.0, level, 0.25)], 0.5), [ft_d(level)])
        end
        same_tau = [(1.0, 0.125, 0.015625), (1.0, 0.25, 0.015625)]
        ft_test_refused(() -> CCAM.exit_y_envelopes(same_tau, none, 0.5), [ft_d(1.0)])
        for y_feed in (0.0, -0.5)
            ft_test_refused(() -> CCAM.exit_y_envelopes(none, none, y_feed), ["y_feed", ft_d(y_feed)])
        end
    end

    @testset "exit_flow_ratio_bands: windows out of order or overlapping" begin
        g_0, g_p, r_f = (0.75, 0.875), (1.0, 1.125), 1.125
        ft_test_refused(() -> CCAM.exit_flow_ratio_bands(g_0, g_p, r_f, (64.0, 32.0), (128.0, 256.0)), [ft_d(64.0), ft_d(32.0)])
        ft_test_refused(() -> CCAM.exit_flow_ratio_bands(g_0, g_p, r_f, (32.0, 64.0), (256.0, 128.0)), [ft_d(256.0), ft_d(128.0)])
        ft_test_refused(() -> CCAM.exit_flow_ratio_bands(g_0, g_p, r_f, (32.0, 160.0), (128.0, 256.0)), [ft_d(160.0), ft_d(128.0)])
    end

    @testset "retained_time_bounds and retained_time_interval" begin
        env = CCAM.exit_y_envelopes(FT14_FIXED, FT14_CROSSINGS, 0.5)
        g_0, g_p = (0.75, 0.75), (1.0, 1.0)
        # W_2 ends at 1024, after τ_e = 512.
        late = CCAM.exit_flow_ratio_bands(g_0, g_p, 1.125, (64.0, 64.0), (128.0, 1024.0))
        ft_test_refused(() -> CCAM.retained_time_bounds(env, late, 512.0, 0.5), [ft_d(1024.0), ft_d(512.0)])
        # τ_e = 200 before the last breakpoint of the envelopes, 256.
        early = CCAM.exit_flow_ratio_bands(g_0, g_p, 1.125, (64.0, 64.0), (128.0, 128.0))
        ft_test_refused(() -> CCAM.retained_time_bounds(env, early, 200.0, 0.5), [ft_d(200.0), ft_d(256.0)])
        bands = CCAM.exit_flow_ratio_bands(g_0, g_p, 1.125, (64.0, 64.0), (256.0, 256.0))
        for y_feed in (0.0, -0.5)
            ft_test_refused(() -> CCAM.retained_time_bounds(env, bands, 512.0, y_feed), ["y_feed", ft_d(y_feed)])
            ft_test_refused(
                () -> CCAM.retained_time_interval(env, g_0, g_p, (1.125, 1.125), (64.0, 64.0), (256.0, 256.0), 512.0, y_feed),
                ["y_feed", ft_d(y_feed)],
            )
        end
    end

    @testset "interval_hull and excess_inflow_bounds" begin
        ft_test_refused(() -> CCAM.interval_hull(NTuple{2, Float64}[]), ["empty"])
        ft_test_refused(() -> CCAM.interval_hull([(0.5, 0.75), (2.0, 1.0)]), [ft_d(2.0), ft_d(1.0)])
        ft_test_refused(() -> CCAM.excess_inflow_bounds((2.0, 1.0), (0.5, 0.75)), [ft_d(2.0), ft_d(1.0)])
        ft_test_refused(() -> CCAM.excess_inflow_bounds((1.0, 2.0), (0.75, 0.5)), [ft_d(0.75), ft_d(0.5)])
    end
end

@testset "FT19: every new function is type-stable and keeps BigFloat [julia-code rule]" begin
    p = haghpanah2013_parameters()
    o, c = p.operating, p.column
    iso = haghpanah2013_isotherm(p)
    for basis in FT_BASES
        @inferred CCAM.capacity_basis_factor(c, basis)
        @inferred CCAM.stoichiometric_time(o, c, iso, o.P_H; basis)
    end
    @inferred CCAM.final_inventory_bounds(o, c, iso, 1.03; basis = :particle)
    @inferred CCAM.flow_ratio_bounds(1.2173, 0.0059, 1.2044, 0.0059)
    @inferred CCAM.interval_hull([(0.5, 0.75), (0.625, 0.875)])
    env = @inferred CCAM.exit_y_envelopes(FT14_FIXED, FT14_CROSSINGS, 0.5)
    bands = @inferred CCAM.exit_flow_ratio_bands((0.75, 0.75), (1.0, 1.0), 1.125, (64.0, 64.0), (256.0, 256.0))
    @inferred CCAM.retained_time_bounds(env, bands, 512.0, 0.5)
    @inferred CCAM.retained_time_interval(env, (0.75, 0.75), (1.0, 1.0), (1.125, 1.125), (64.0, 64.0), (256.0, 256.0), 512.0, 0.5)
    @inferred CCAM.excess_inflow_bounds((1024.0, 1032.0), (992.0, 1248.0))
    @test CCAM.stoichiometric_time(o, c, iso, big(o.P_H); basis = :particle) isa BigFloat
end

@testset "FT20: the x2c config is refused for a missing, unknown or invalid key, reference entry, window or reading, naming it [experiments rule; decision 9; test list Sec. 2; defaults D1, D3, D5, D8; A2b W7]" begin
    sandbox = ft_script_sandbox()
    settings(config::AbstractDict) = call_sandbox(sandbox, :x2c_settings, config, ROOT)

    # Copies of the reference file under mktempdir(); the real file is only read. The
    # synthetic entries are of each kind, unused by the committed config.
    directory = mktempdir()
    extra = [
        ft_synthetic_entry("ft20-T-tau400", "T/T0 at the column exit", "; tau = 400", 1.0, 0.0059),
        ft_synthetic_entry("ft20-y-tau400", "y_CO2 at the column exit", "; tau = 400", 0.0, 0.0005),
        ft_synthetic_entry("ft20-tau-y0.050", "tau at which y_CO2 at the column exit crosses 0.050", "", 518.0, 0.3),
        ft_synthetic_entry("ft20-T-tau2000", "T/T0 at the column exit", "; tau = 2000", 1.2044, 0.0059),
        ft_synthetic_entry("ft20-v-tau2000", "v/v0 at the column exit", "; tau = 2000", 1.215, 0.0059),
        ft_synthetic_entry("ft20-v-tau1500", "v/v0 at the column exit", "; tau = 1500", 1.215, 0.0059),
        ft_synthetic_entry("ft20-tau-v1.100", "tau at which v/v0 at the column exit crosses 1.100", "", 3100.0, 10.0),
    ]
    with_reference(alters::AbstractDict) = ft_changed(base, "case", "reference_file" => ft_reference_file(directory, alters, extra))
    base = TOML.parsefile(FT_CONFIG)
    base = ft_changed(base, "case", "reference_file" => ft_reference_file(directory, Dict{String, Any}(), extra))
    entries(changes::Pair...) = ft_changed(base, "entries", changes...)
    appended(role::AbstractString, id::AbstractString) = entries(role => [base["entries"][role]; id])
    # The unchanged config passes, so each refusal below comes from its one change.
    @test ft_caught(() -> settings(base)) === nothing

    @testset "missing key $key" for key in sort!(collect(keys(base)))
        config = deepcopy(base)
        delete!(config, key)
        ft_test_refused(() -> settings(config), [key])
    end
    tables = sort!([key for (key, value) in base if value isa AbstractDict && !isempty(value)])
    @test tables == ["case", "entries", "execution", "readings", "reconstruction", "rounding"]
    @testset "missing key [$table] $key" for table in tables, key in sort!(collect(keys(base[table])))
        config = deepcopy(base)
        delete!(config[table], key)
        ft_test_refused(() -> settings(config), [key])
    end
    @testset "unknown key at the top level" begin
        config = deepcopy(base)
        config["unknown_entry"] = 1.0
        ft_test_refused(() -> settings(config), ["unknown_entry"])
    end
    @testset "unknown key in [$table]" for table in tables
        config = deepcopy(base)
        config[table]["unknown_entry"] = 1.0
        ft_test_refused(() -> settings(config), ["unknown_entry"])
    end

    @testset "invalid [case]" begin
        ft_test_refused(() -> settings(ft_changed(base, "case", "spec" => "haghpanah2014")), ["haghpanah2014"])
        ft_test_refused(() -> settings(ft_changed(base, "case", "parameter_set" => "table6")), ["table6"])
        missing_file = joinpath(directory, "missing_reference.toml")
        ft_test_refused(() -> settings(ft_changed(base, "case", "reference_file" => missing_file)), ["missing_reference.toml"])
    end

    @testset "[entries] value types" begin
        ft_test_refused(() -> settings(entries("y_fixed" => "v2-y-tau495")), ["y_fixed"])
        ft_test_refused(() -> settings(entries("y_crossings" => [1])), ["y_crossings"])
        ft_test_refused(() -> settings(entries("v_before" => ["v2-v-tau250"])), ["v_before"])
        # T_final and y_final are one reference id each, a string, as v_final (question 4).
        ft_test_refused(() -> settings(entries("T_final" => ["v2-T-tau6000"])), ["T_final", "one reference id"])
        ft_test_refused(() -> settings(entries("y_final" => ["v2-y-tau6000"])), ["y_final", "one reference id"])
        ft_test_refused(() -> settings(entries("T_final" => 1)), ["T_final", "one reference id"])
        ft_test_refused(() -> settings(entries("y_final" => 6000.0)), ["y_final", "one reference id"])
    end

    @testset "ids of [entries]" begin
        ft_test_refused(() -> settings(appended("y_fixed", "no-such-entry")), ["no-such-entry"])
        ft_test_refused(() -> settings(appended("y_crossings", "v2-tau-y0.020")), ["v2-tau-y0.020"])
        ft_test_refused(
            () -> settings(appended("W1_crossings", "v2-tau-T1.100-second")), ["v2-tau-T1.100-second", "W1_crossings", "W2_crossings"],
        )
        ft_test_refused(() -> settings(entries("T_final" => "v2-T-tau1500")), ["v2-T-tau1500", "T_plateau", "T_final"])
    end

    @testset "an entry alone: $label" for (label, (id, alter, named)) in (
            "excluded" => ("v2-y-tau1500", Dict{String, Any}("excluded" => "synthetic reason of test FT20"), "excluded"),
            "one-sided bound" => ("v2-y-tau1500", Dict{String, Any}("bound" => "lower"), "bound"),
            "unit other than 1" => ("v2-v-tau250", Dict{String, Any}("unit" => "m/s"), "m/s"),
            "rtol other than 0" => ("v2-v-tau6000", Dict{String, Any}("rtol" => 0.01), ft_d(0.01)),
            "obtained other than digitised" => ("v2-tau-y0.020", Dict{String, Any}("obtained" => "printed"), "printed"),
            "conditions not starting with V2:" => (
                "v2-T-tau1500", Dict{String, Any}("conditions" => "V9: breakthrough, UDS, N = 200; tau = 1500"), "V2:",
            ),
            "no tau = <x>" => ("v2-y-tau1500", Dict{String, Any}("conditions" => "V2: breakthrough, WENO, N = 2000"), "tau = "),
            "no crosses <x>" => (
                "v2-tau-y0.020",
                Dict{String, Any}("quantity" => "tau at which y_CO2 at the column exit rises to 0.020, CO2 front"),
                "crosses",
            ),
        )
        ft_test_refused(() -> settings(with_reference(Dict{String, Any}(id => alter))), [id, named])
    end

    @testset "y_crossings level outside (0, y_feed): $level" for level in ("0.155", "0.150", "-0.010")
        quantity = "tau at which y_CO2 at the column exit crosses $level, heat front"
        config = with_reference(Dict{String, Any}("v2-tau-y0.145" => Dict{String, Any}("quantity" => quantity)))
        y_feed = haghpanah2013_parameters().operating.y_feed
        ft_test_refused(() -> settings(config), ["v2-tau-y0.145", ft_d(parse(Float64, level)), "(0, $y_feed) (dimensionless)"])
    end

    # The kind is the form and the quantity; the role's own kinds are named after it, so
    # each fragment below names the entry's kind and differs from the role's.
    @testset "an entry of the wrong kind for its role: $role" for (role, id, kind) in (
            ("y_fixed", "ft20-T-tau400", "fixed-time T/T0"),
            ("y_crossings", "ft20-y-tau400", "fixed-time y_CO2"),
            ("v_plateau", "ft20-T-tau2000", "fixed-time T/T0"),
            ("T_plateau", "ft20-v-tau2000", "fixed-time v/v0"),
            ("W1_crossings", "ft20-tau-y0.050", "crossing y_CO2"),
            ("W2_crossings", "ft20-v-tau2000", "fixed-time v/v0"),
        )
        ft_test_refused(() -> settings(appended(role, id)), [id, role, kind])
    end
    @testset "an entry of the wrong kind for its role: $role" for (role, id, kind) in (
            ("v_before", "ft20-T-tau400", "fixed-time T/T0"),
            ("v_final", "ft20-tau-v1.100", "crossing v/v0"),
            ("T_final", "ft20-y-tau400", "fixed-time y_CO2"),
            ("T_final", "ft20-tau-v1.100", "crossing v/v0"),
            ("y_final", "ft20-T-tau400", "fixed-time T/T0"),
            ("y_final", "ft20-tau-y0.050", "crossing y_CO2"),
        )
        ft_test_refused(() -> settings(entries(role => id)), [id, role, kind])
    end

    # The J1 check at τ_e (question 4): T_final and y_final are two-sided intervals with
    # rtol 0, as every V2 entry of X2c.
    @testset "a J1 check entry alone: $label" for (label, (id, role, alter, named)) in (
            "T_final one-sided bound" => ("v2-T-tau6000", "T_final", Dict{String, Any}("bound" => "lower"), ["bound", "lower"]),
            "y_final rtol other than 0" => ("v2-y-tau6000", "y_final", Dict{String, Any}("rtol" => 0.01), ["rtol", ft_d(0.01)]),
        )
        ft_test_refused(() -> settings(with_reference(Dict{String, Any}(id => alter))), [id, role, named...])
    end

    @testset "the order of the windows" begin
        # W1 starts at 480, the lowest τ - atol of the W1 crossings.
        # Each names its config keys, which the later checks of regions, crossings and τ_e,
        # refusing the same values, do not.
        ft_test_refused(() -> settings(ft_changed(base, "reconstruction", "W1_end" => 470.0)), ["W1_end = $(ft_d(470.0))", "480.0 (dimensionless"])
        ft_test_refused(
            () -> settings(ft_changed(base, "reconstruction", "W1_end" => 3020.0)), ["W1_end = $(ft_d(3020.0))", "W2_start = $(ft_d(3010.0))"],
        )
        ft_test_refused(
            () -> settings(ft_changed(base, "reconstruction", "W2_start" => 5000.0, "W2_end" => 4500.0)),
            ["W2_start = $(ft_d(5000.0))", "W2_end = $(ft_d(4500.0))"],
        )
        ft_test_refused(() -> settings(ft_changed(base, "reconstruction", "W1_end" => "560")), ["W1_end"])
    end

    @testset "an entry outside its region" begin
        at(τ::AbstractString) = Dict{String, Any}("conditions" => "V2: breakthrough, WENO, N = 2000; tau = $τ")
        ft_test_refused(
            () -> settings(with_reference(Dict{String, Any}("v2-v-tau250" => at("600")))), ["v2-v-tau250", ft_d(600.0), "W1", ft_d(480.0)],
        )
        plateau = ["v2-v-tau1500", "v2-T-tau1500"]
        ft_test_refused(
            () -> settings(with_reference(Dict{String, Any}(id => at("550") for id in plateau))),
            [ft_d(550.0), "W1", ft_d(560.0), ft_d(3010.0)]; any_of = plateau,
        )
        plateau = ["v2-v-tau2500", "v2-T-tau2500"]
        ft_test_refused(
            () -> settings(with_reference(Dict{String, Any}(id => at("3500") for id in plateau))),
            [ft_d(3500.0), "W2", ft_d(560.0), ft_d(3010.0)]; any_of = plateau,
        )
        # T_final and y_final, one at a time, at τ = 5000: before τ_e = 6000 and after every
        # other entry, so that only their own region check can refuse them (question 4).
        @testset "$id not at τ_e" for (id, role) in (("v2-T-tau6000", "T_final"), ("v2-y-tau6000", "y_final"))
            ft_test_refused(
                () -> settings(with_reference(Dict{String, Any}(id => at("5000")))),
                [id, "($role)", "tau = $(ft_d(5000.0))", "tau_e = $(ft_d(6000.0))"],
            )
        end
    end

    @testset "an unpaired plateau entry" begin
        ft_test_refused(() -> settings(appended("T_plateau", "ft20-T-tau2000")), ["ft20-T-tau2000", ft_d(2000.0)])
        ft_test_refused(() -> settings(appended("v_plateau", "ft20-v-tau2000")), ["ft20-v-tau2000", ft_d(2000.0)])
        # Two v_plateau entries at one τ: neither can be the pair's one v/v0 entry.
        ft_test_refused(() -> settings(appended("v_plateau", "ft20-v-tau1500")), ["v2-v-tau1500", "ft20-v-tau1500", ft_d(1500.0)])
    end

    @testset "a crossing interval not inside its window" begin
        W1 = ["v2-tau-T1.100-first", "v2-tau-v1.060-first"]
        W2 = ["v2-tau-T1.100-second", "v2-tau-v1.125-second"]
        # Upper end of W1: the crossings end at 552.
        ft_test_refused(
            () -> settings(ft_changed(base, "reconstruction", "W1_end" => 540.0)),
            ["552.0] (dimensionless; tau ± atol)", "[480.0, 540.0] (dimensionless)"]; any_of = W1,
        )
        # Lower end of W2: [2958, 3042] begins before 3010.
        moved = with_reference(Dict{String, Any}("v2-tau-T1.100-second" => Dict{String, Any}("value" => 3000.0)))
        ft_test_refused(
            () -> settings(moved), ["v2-tau-T1.100-second", "[2958.0, 3042.0] (dimensionless; tau ± atol)", "[3010.0, 6000.0] (dimensionless)"],
        )
        # Upper end of W2: the crossings end at 3624 and 3612.
        ft_test_refused(
            () -> settings(ft_changed(base, "reconstruction", "W2_end" => 3600.0)), ["[3010.0, 3600.0] (dimensionless)"]; any_of = W2,
        )
    end

    @testset "τ_e before an entry, and W2 ending after τ_e" begin
        final = Dict{String, Any}("conditions" => "V2: breakthrough, WENO, N = 2000; tau = 4100")
        # T_final and y_final move with v_final, so that they stay at τ_e (question 4).
        moved = Dict{String, Any}(id => final for id in ("v2-v-tau6000", "v2-T-tau6000", "v2-y-tau6000"))
        early = ft_changed(with_reference(moved), "reconstruction", "W2_end" => 4100.0)
        ft_test_refused(() -> settings(early), ["v2-y-tau4200", ft_d(4200.0), ft_d(4100.0)])
        # τ + atol = 3711.5 + 2300 = 6011.5, after τ_e = 6000.
        wide = with_reference(Dict{String, Any}("v2-tau-y0.145" => Dict{String, Any}("atol" => 2300.0)))
        ft_test_refused(() -> settings(wide), ["v2-tau-y0.145", ft_d(6011.5), ft_d(6000.0)])
        # Named by its key: retained_time_bounds refuses the same values in other words.
        ft_test_refused(() -> settings(ft_changed(base, "reconstruction", "W2_end" => 6500.0)), ["W2_end = $(ft_d(6500.0))", ft_d(6000.0)])
    end

    @testset "invalid [readings]" begin
        readings = base["readings"]["readings"]
        ft_test_refused(() -> settings(ft_changed(base, "readings", "readings" => [readings; "volume_basis"])), ["volume_basis"])
        ft_test_refused(() -> settings(ft_changed(base, "readings", "check_readings" => ["volume_basis"])), ["volume_basis"])
        ft_test_refused(() -> settings(ft_changed(base, "readings", "readings" => [readings; "no_density"])), ["no_density"])
        ft_test_refused(() -> settings(ft_changed(base, "readings", "readings" => "particle")), ["readings"])
    end

    @testset "invalid [rounding]" begin
        ft_test_refused(() -> settings(ft_changed(base, "rounding", "h_eps" => -0.005)), ["h_eps", "-0.005"])
        ft_test_refused(() -> settings(ft_changed(base, "rounding", "h_eps" => "0.005")), ["h_eps"])
    end

    @testset "non-empty [departures]" begin
        config = merge(base, Dict{String, Any}("departures" => Dict{String, Any}("column" => Dict{String, Any}("ε" => 1.1))))
        ft_test_refused(() -> settings(config), ["departures"])
    end

    # A missing [execution] table or key, and an unknown key in it, are covered by the
    # loops above; here its thread counts (A2b W7).
    @testset "invalid [execution]" begin
        ft_test_refused(() -> settings(merge(base, Dict{String, Any}("execution" => 1))), ["execution"])
        ft_test_refused(() -> settings(ft_changed(base, "execution", "julia_threads" => 0)), ["julia_threads", "0"])
        ft_test_refused(() -> settings(ft_changed(base, "execution", "julia_threads" => 2.0)), ["julia_threads", "2.0"])
        ft_test_refused(() -> settings(ft_changed(base, "execution", "blas_threads" => -1)), ["blas_threads", "-1"])
        ft_test_refused(() -> settings(ft_changed(base, "execution", "blas_threads" => true)), ["blas_threads", "true"])
    end

    @testset "julia_threads other than this process's is refused by main, naming both, before any run directory [A2b W7]" begin
        n = Threads.nthreads()
        config = TOML.parsefile(FT_SMOKE_CONFIG)
        config["execution"]["julia_threads"] = n + 1
        path = ft_write_config(config, basename(FT_SMOKE_CONFIG))
        root = mktempdir()
        run_main(config_path::AbstractString) = withenv("RESULTS_ROOT" => root) do
            call_sandbox(sandbox, :main, config_path)
        end
        ft_test_refused(() -> run_main(path), [string(n + 1), string(n)])
        @test isempty(readdir(root))
    end
end

@testset "FT21: the committed x2c configs hold the entries, windows, readings and half-digit of the test list and pass the checks [test list Sec. 2; defaults D1, D3, D5, D8; question 4]" begin
    config, smoke = TOML.parsefile.((FT_CONFIG, FT_SMOKE_CONFIG))
    @test config["case"] == Dict{String, Any}(
        "spec" => "haghpanah2013", "parameter_set" => "base", "reference_file" => "test/reference/haghpanah2013.toml",
    )
    @test config["seed"] isa Integer
    @test config["departures"] == Dict{String, Any}()
    @test config["execution"] == Dict{String, Any}("julia_threads" => 1, "blas_threads" => 1)
    inputs = ft_inputs(config, ROOT)
    entries = inputs.entries
    roles = config["entries"]
    kind(id::AbstractString) = ft_kind(entries[id])

    # Every V2 entry of the reference file is used, each in one role (test list Sec. 5).
    used = first.(ft_role_ids(config))
    @test allunique(used)
    @test sort(used) == sort!([e.id for e in load_reference(FT_REFERENCE) if startswith(e.id, "v2-")])
    @test length(used) == 40

    @test length(roles["y_fixed"]) == 18
    @test all(id -> kind(id) == (:fixed, "y_CO2"), roles["y_fixed"])
    @test length(roles["y_crossings"]) == 10
    @test all(id -> kind(id) == (:crossing, "y_CO2"), roles["y_crossings"])
    @test all(0 < ℓ < inputs.y_feed for (_, ℓ, _) in inputs.y_crossings)
    @test kind(roles["v_before"]) == (:fixed, "v/v0")
    @test all(id -> kind(id) == (:fixed, "v/v0"), roles["v_plateau"])
    @test all(id -> kind(id) == (:fixed, "T/T0"), roles["T_plateau"])
    @test kind(roles["v_final"]) == (:fixed, "v/v0")
    @test all(id -> kind(id)[1] == :crossing && kind(id)[2] in ("T/T0", "v/v0"), [roles["W1_crossings"]; roles["W2_crossings"]])

    # τ of the v/v0 and T/T0 entries; τ_e from v2-v-tau6000.
    @test ft_tau(entries[roles["v_before"]]) == 250
    @test sort([ft_tau(entries[id]) for id in roles["v_plateau"]]) == [1500, 2500]
    @test sort([ft_tau(entries[id]) for id in roles["T_plateau"]]) == [1500, 2500]
    @test roles["v_final"] == "v2-v-tau6000"
    @test inputs.τ_e == 6000
    @test inputs.plateau_pairs == [("v2-v-tau1500", "v2-T-tau1500"), ("v2-v-tau2500", "v2-T-tau2500")]
    # The check of J1 at τ_e (question 4): one fixed-time T/T0 and one y_CO2 entry.
    @test roles["T_final"] == "v2-T-tau6000"
    @test roles["y_final"] == "v2-y-tau6000"
    @test kind(roles["T_final"]) == (:fixed, "T/T0")
    @test kind(roles["y_final"]) == (:fixed, "y_CO2")
    @test ft_tau(entries[roles["T_final"]]) == inputs.τ_e
    @test ft_tau(entries[roles["y_final"]]) == inputs.τ_e

    # Windows (defaults D3, D8): W1 starts at the lowest τ - atol of the W1 crossings,
    # W2 ends at τ_e, and each crossing interval lies inside its window at both ends.
    W_1, W_2 = inputs.W_1, inputs.W_2
    @test W_1[1] == minimum(entries[id].value - entries[id].atol for id in roles["W1_crossings"])
    @test W_1[1] <= W_1[2] <= W_2[1] <= W_2[2]
    @test W_2[2] == inputs.τ_e
    for (window, role) in ((W_1, "W1_crossings"), (W_2, "W2_crossings"))
        for id in roles[role]
            e = entries[id]
            @test window[1] <= e.value - e.atol
            @test e.value + e.atol <= window[2]
        end
    end
    # Regions (J4): v_before before W1; the plateau entries after W1 and before W2.
    @test ft_tau(entries[roles["v_before"]]) < W_1[1]
    @test all(W_1[2] < τ < W_2[1] for τ in inputs.plateau_taus)
    # τ_e after every fixed-time entry and every crossing interval.
    @test all(τ <= inputs.τ_e for (τ, _, _) in inputs.y_fixed)
    @test all(τ + a <= inputs.τ_e for (τ, _, a) in inputs.y_crossings)

    @test config["readings"] == Dict{String, Any}(
        "readings" => ["particle", "double_voidage", "bulk_density"], "check_readings" => ["no_density"],
    )
    # Half the last printed digit of ε = 0.37 (default D5), as in X2b's config.
    @test config["rounding"] == Dict{String, Any}("h_eps" => 0.005)
    @test config["rounding"]["h_eps"] == TOML.parsefile(FT_X2B_CONFIG)["rounding"]["h_eps"]

    # The smoke config: the full entries and windows, readings particle and double_voidage.
    @test smoke["readings"] == Dict{String, Any}("readings" => ["particle", "double_voidage"], "check_readings" => ["no_density"])
    @test delete!(deepcopy(smoke), "readings") == delete!(deepcopy(config), "readings")

    # Last, so that the checks above run even before the script exists.
    @testset "each passes x2c_settings, with the inputs rebuilt here" begin
        sandbox = ft_script_sandbox()
        for (committed, readings) in ((config, [:particle, :double_voidage, :bulk_density]), (smoke, [:particle, :double_voidage]))
            s = call_sandbox(sandbox, :x2c_settings, committed, ROOT)
            @test s isa NamedTuple
            @test s.stated == haghpanah2013_parameters()
            @test s.y_feed == inputs.y_feed
            @test s.y_fixed == inputs.y_fixed
            @test s.y_crossings == inputs.y_crossings
            @test s.g_0 == inputs.g_0
            @test s.plateau_pairs == inputs.plateau_pairs
            @test s.g_p == inputs.g_p
            @test s.r_f == inputs.r_f
            @test s.τ_e == inputs.τ_e
            @test s.W_1 == inputs.W_1
            @test s.W_2 == inputs.W_2
            @test s.readings == readings
            @test s.check_readings == [:no_density]
            @test s.h_ε == 0.005
        end
    end
end

"""
    ft_agrees(entry::ReferenceEntry, assumed::Real) -> Bool

Whether the value J1 assumes lies within the entry's tolerance, by the two-sided rule of
`test/reference/README.md`: |assumed − value| ≤ atol + rtol |value|, written here.
"""
ft_agrees(entry::ReferenceEntry, assumed::Real) = abs(assumed - entry.value) <= entry.atol + entry.rtol * abs(entry.value)

"""
    ft_expected_final_readings(config::AbstractDict) -> Vector{Dict{String, Any}}

The `final_readings` tables a run of the parsed `config` must write (question 4; test list
Sec. 2): the `T_final` table, then the `y_final` table, each from the entry read here with
`load_reference` (the reference file relative to the repository, or absolute), with its
parsed τ, the value J1 assumes at τ_e (T/T0 = 1; y_CO2 = y_feed of
`haghpanah2013_parameters()`) and `ft_agrees`.
"""
function ft_expected_final_readings(config::AbstractDict)
    entries = Dict(e.id => e for e in load_reference(joinpath(ROOT, config["case"]["reference_file"])))
    y_feed = haghpanah2013_parameters().operating.y_feed
    listed = (
        (config["entries"]["T_final"], "T/T0", 1.0),
        (config["entries"]["y_final"], "y_CO2", y_feed),
    )
    return [
        Dict{String, Any}(
            "reference_id" => id, "quantity" => quantity, "value" => entries[id].value, "atol" => entries[id].atol,
            "rtol" => entries[id].rtol, "obtained" => entries[id].obtained, "tau" => ft_tau(entries[id]),
            "assumed" => assumed, "agrees" => ft_agrees(entries[id], assumed),
        ) for (id, quantity, assumed) in listed
    ]
end

"""
    ft_summary_checks(summary::AbstractDict, config::AbstractDict) -> Nothing

The results of FT22 in a parsed `summary` of a run of the parsed `config`: every Θ_P,
Θ_f, Θ_V2 and E* equals the function called directly on the inputs rebuilt here
(`ft_inputs`) and on the corners of `rounding_corners`; the bands, pairs and windows equal
those rebuilt here; every reference used is recorded with the value, atol and parsed τ or
level read here with `load_reference`; `final_readings` equals
`ft_expected_final_readings` as an ordered list.
"""
function ft_summary_checks(summary::AbstractDict, config::AbstractDict)
    inputs = ft_inputs(config, ROOT)
    stated = haghpanah2013_parameters()
    o = stated.operating
    τ_e, r_f, y_feed = inputs.τ_e, inputs.r_f, inputs.y_feed

    @test get(summary, "conditional_on", "") isa String
    @test occursin("J1", get(summary, "conditional_on", "")) && occursin("J5", get(summary, "conditional_on", ""))
    @test summary["tau_e"] == τ_e
    @test summary["r_f"] == collect(r_f)
    @test summary["g_0"] == collect(inputs.g_0)
    @test summary["g_p"] == collect(inputs.g_p)
    @test summary["W1"] == collect(inputs.W_1)
    @test summary["W2"] == collect(inputs.W_2)
    @test summary["W2_ends_at_tau_e"] === (inputs.W_2[2] == τ_e)
    @test summary["plateau_pairs"] == [
        Dict{String, Any}("tau" => τ, "v_id" => v, "T_id" => T, "g" => collect(g))
            for (τ, (v, T), g) in zip(inputs.plateau_taus, inputs.plateau_pairs, inputs.g_pairs)
    ]

    env = CCAM.exit_y_envelopes(inputs.y_fixed, inputs.y_crossings, y_feed)
    Θ_V2 = Dict(
        name => CCAM.retained_time_bounds(env, CCAM.exit_flow_ratio_bands(inputs.g_0, inputs.g_p, r, inputs.W_1, inputs.W_2), τ_e, y_feed)
            for (name, r) in (("r_f_lo", r_f[1]), ("r_f_hi", r_f[2]))
    )
    hull = CCAM.retained_time_interval(env, inputs.g_0, inputs.g_p, r_f, inputs.W_1, inputs.W_2, τ_e, y_feed)
    @test hull == CCAM.interval_hull([Θ_V2["r_f_lo"], Θ_V2["r_f_hi"]])
    @test summary["Theta_V2"] == Dict{String, Any}(
        "r_f_lo" => collect(Θ_V2["r_f_lo"]), "r_f_hi" => collect(Θ_V2["r_f_hi"]), "hull" => collect(hull),
    )

    corners = zip(("eps_hi", "eps_lo"), CCAM.rounding_corners(stated, 0.0, config["rounding"]["h_eps"], 0.0))
    @test sort!(collect(keys(summary["readings"]))) == sort(config["readings"]["readings"])
    for name in config["readings"]["readings"], (corner_name, corner) in corners
        basis = Symbol(name)
        c, iso = corner.column, haghpanah2013_isotherm(corner)
        table = summary["readings"][name][corner_name]
        @test table["eps"] == c.ε
        @test table["Theta_P_H"] == CCAM.stoichiometric_time(o, c, iso, o.P_H; basis)
        ends = NTuple{2, Float64}[]
        for (end_name, r) in (("r_f_lo", r_f[1]), ("r_f_hi", r_f[2]))
            Θ_f = CCAM.final_inventory_bounds(o, c, iso, r; basis)
            E = CCAM.excess_inflow_bounds(Θ_f, Θ_V2[end_name])
            @test table[end_name] == Dict{String, Any}(
                "Theta_P" => CCAM.stoichiometric_time(o, c, iso, r * o.P_H; basis), "Theta_f" => collect(Θ_f), "E_star" => collect(E),
            )
            push!(ends, E)
        end
        E_star = CCAM.interval_hull(ends)
        @test table["E_star"] == collect(E_star)
        @test table["E_star_per_tau_e"] == [E_star[1] / τ_e, E_star[2] / τ_e]
    end

    @test sort!(collect(keys(summary["check_readings"]))) == sort(config["readings"]["check_readings"])
    for name in config["readings"]["check_readings"]
        table = summary["check_readings"][name]
        @test get(table, "label", nothing) isa String && occursin("D1", table["label"])
        for (corner_name, corner) in corners
            Θ = CCAM.stoichiometric_time(o, corner.column, haghpanah2013_isotherm(corner), o.P_H; basis = Symbol(name))
            @test table[corner_name] == Dict{String, Any}("Theta_P_H" => Θ)
        end
    end

    # Every reference used, with its value, atol and parsed τ or level.
    expected = Dict{String, Dict{String, Any}}()
    for (id, role) in ft_role_ids(config)
        e = inputs.entries[id]
        form, _ = ft_kind(e)
        expected[id] = Dict{String, Any}(
            "id" => id, "role" => role, "value" => e.value, "atol" => e.atol,
            (form == :fixed ? "tau" => ft_tau(e) : "level" => ft_level(e)),
        )
    end
    recorded = get(summary, "references", [])
    @test length(recorded) == length(expected)
    @test Dict(r["id"] => r for r in recorded) == expected

    # The check of J1 at τ_e (question 4), as an ordered list: T_final, then y_final.
    @test get(summary, "final_readings", nothing) == ft_expected_final_readings(config)

    # No value of (X2b-1): X2c reports neither β nor the steady exit velocity.
    @test !any(key -> occursin("beta", key) || occursin("v_exit", key), ft_keys(summary))
    return nothing
end

"""
    ft_envelope_checks(path::AbstractString, summary::AbstractDict, y_feed::Real) -> Nothing

The checks of FT22 on `envelope.csv` at `path`: its header, contiguous rows from 0 to τ_e,
finite numbers, lower envelopes not above upper ones, and the bounds of Θ_V2 at each end
of r_f in the parsed `summary` reproduced from its rows by (X2c-9) at `y_feed` (1).
"""
function ft_envelope_checks(path::AbstractString, summary::AbstractDict, y_feed::Real)
    @test isfile(path)
    isfile(path) || return nothing
    header = "tau_start,tau_end,y_lo,y_hi,g_lo_r_f_lo,g_hi_r_f_lo,g_lo_r_f_hi,g_hi_r_f_hi"
    lines = filter(!isempty, readlines(path))
    @test first(lines) == header
    rows = [parse.(Float64, split(line, ',')) for line in lines[2:end]]
    @test !isempty(rows) && all(row -> length(row) == 8 && all(isfinite, row), rows)
    column(k::Integer) = [row[k] for row in rows]
    τ_start, τ_end = column(1), column(2)
    τ_e = summary["tau_e"]
    @test τ_start[1] == 0
    @test τ_end[end] == τ_e
    @test τ_start[2:end] == τ_end[1:(end - 1)]
    @test all(τ_start .<= τ_end)
    @test all(column(3) .<= column(4))
    @test all(column(5) .<= column(6)) && all(column(7) .<= column(8))
    Δ = τ_end .- τ_start
    for (name, r, g_lo, g_hi) in (("r_f_lo", summary["r_f"][1], column(5), column(6)), ("r_f_hi", summary["r_f"][2], column(7), column(8)))
        lo = r * τ_e - sum(Δ .* g_hi .* column(4)) / y_feed
        hi = r * τ_e - sum(Δ .* g_lo .* column(3)) / y_feed
        # Round-off of sums of about 50 terms of order 10³, in another order than the run's.
        @test lo ≈ summary["Theta_V2"][name][1] rtol = 1.0e-12
        @test hi ≈ summary["Theta_V2"][name][2] rtol = 1.0e-12
    end
    return nothing
end

@testset "FT22: x2c experiment smoke run, every recorded value equal to the functions called directly, and the J1 check readings [experiments rule; tests rule; derivation Sec. 7; question 4]" begin
    # A copy with this session's julia_threads (smoke.jl).
    session_config = smoke_session_config(FT_SMOKE_CONFIG)
    config = TOML.parsefile(session_config)
    root = mktempdir()
    before = smoke_repository_files(ROOT)
    directory = smoke_run(FT_SCRIPT, session_config, root)
    @test smoke_repository_files(ROOT) == before

    @test isdir(directory)
    @test realpath(dirname(directory)) == realpath(root)
    @test readdir(root) == [basename(directory)]
    @test read(joinpath(directory, "config.toml")) == read(session_config)
    record = TOML.parsefile(joinpath(directory, "provenance.toml"))
    @test record["seed"] == config["seed"]
    @test haskey(record, "end_time")
    @test get(record, "departures", nothing) == []
    summary_path = joinpath(directory, "summary.toml")
    @test isfile(summary_path)
    summary = isfile(summary_path) ? TOML.parsefile(summary_path) : Dict{String, Any}()
    ft_summary_checks(summary, config)
    ft_envelope_checks(joinpath(directory, "envelope.csv"), summary, haghpanah2013_parameters().operating.y_feed)
end

@testset "FT23: the stoichiometric time does not change with r_p, μ, L or v_feed [derivation Sec. 1 (one group), (X2c-5)]" begin
    p = haghpanah2013_parameters()
    Θ(q::Haghpanah2013Parameters, P::Real, basis::Symbol) =
        CCAM.stoichiometric_time(q.operating, q.column, haghpanah2013_isotherm(q), P; basis)
    @testset "$group.$field × 2" for (group, field) in ((:column, :r_p), (:column, :μ), (:column, :L), (:operating, :v_feed))
        q, _ = apply_departures(p, [(group, field) => 2.0])
        @test getfield(getfield(q, group), field) == 2 * getfield(getfield(p, group), field)
        for basis in FT_BASES, factor in (1.0, 1.05)
            P = factor * p.operating.P_H
            @test Θ(q, P, basis) == Θ(p, P, basis)
        end
    end
end

@testset "FT24: interval_hull, and the plateau pairs matched by τ whatever the order of T_plateau [derivation Sec. 5.2; J4; default D9]" begin
    @testset "(i) interval_hull" begin
        intervals = [(1 / 2, 3 / 4), (5 / 8, 7 / 8)]
        @test CCAM.interval_hull(intervals) == (1 / 2, 7 / 8)
        @test CCAM.interval_hull(reverse(intervals)) == (1 / 2, 7 / 8)
        @test CCAM.interval_hull([(1 / 4, 1 / 2), (5 / 8, 3 / 4), (3 / 8, 7 / 16)]) == (1 / 4, 3 / 4)
        @test CCAM.interval_hull([(5 / 8, 7 / 8)]) == (5 / 8, 7 / 8)
    end
    @testset "(ii) the full config with T_plateau in reverse order" begin
        config = TOML.parsefile(FT_CONFIG)
        config["entries"]["T_plateau"] = reverse(config["entries"]["T_plateau"])
        @test config["entries"]["T_plateau"] == ["v2-T-tau2500", "v2-T-tau1500"]
        entries = Dict(e.id => e for e in load_reference(FT_REFERENCE))
        pairs = [("v2-v-tau1500", "v2-T-tau1500"), ("v2-v-tau2500", "v2-T-tau2500")]
        g = [ft_flow_ratio(entries[v], entries[T]) for (v, T) in pairs]
        s = call_sandbox(ft_script_sandbox(), :x2c_settings, config, ROOT)
        @test s.plateau_pairs == pairs
        @test s.g_p == (min(g[1][1], g[2][1]), max(g[1][2], g[2][2]))
    end
end

@testset "FT25: J1 check readings that disagree are recorded, not refused, and enter no bound [question 4; derivation J1; test/reference/README.md (two-sided rule)]" begin
    sandbox = ft_script_sandbox()
    results(config::AbstractDict) = call_sandbox(sandbox, :x2c_results, call_sandbox(sandbox, :x2c_settings, config, ROOT))
    committed = TOML.parsefile(FT_CONFIG)
    real_summary, real_envelope = results(committed)
    @test committed["entries"]["T_final"] == "v2-T-tau6000"
    @test committed["entries"]["y_final"] == "v2-y-tau6000"
    final_ids = ("v2-T-tau6000", "v2-y-tau6000")
    # The summary without the two J1 entries' records, which alone may differ.
    others(s::AbstractDict) = Dict{String, Any}(k => v for (k, v) in s if !(k in ("final_readings", "references")))
    kept(s::AbstractDict) = [r for r in s["references"] if !(r["id"] in final_ids)]

    y_feed = haghpanah2013_parameters().operating.y_feed
    a = 2.0^-7
    directory = mktempdir()
    # (T/T0, y_CO2) of the two replaced entries and whether J1 agrees with each.
    cases = (
        "(i) T/T0 on the boundary, y_CO2 outside" => ((1 + 2.0^-7, y_feed - 2.0^-6), (true, false)),
        "(ii) T/T0 outside, y_CO2 at y_feed" => ((1 + 2.0^-6, y_feed), (false, true)),
    )
    @testset "$label" for (label, ((V_T, V_y), agrees)) in cases
        alters = Dict{String, Any}(
            "v2-T-tau6000" => ft_synthetic_entry("v2-T-tau6000", "T/T0 at the column exit", "; tau = 6000", V_T, a),
            "v2-y-tau6000" => ft_synthetic_entry("v2-y-tau6000", "y_CO2 at the column exit", "; tau = 6000", V_y, a),
        )
        config = deepcopy(committed)
        config["case"]["reference_file"] = ft_reference_file(directory, alters, Dict{String, Any}[])
        @test isabspath(config["case"]["reference_file"])
        entries = Dict(e.id => e for e in load_reference(config["case"]["reference_file"]))
        # The premise: the entries read back as written, and the distances and tolerances
        # are exact, so that the boundary case is on the boundary.
        @test (entries["v2-T-tau6000"].value, entries["v2-y-tau6000"].value) == (V_T, V_y)
        @test abs(1.0 - V_T) in (2.0^-7, 2.0^-6)
        @test abs(y_feed - V_y) in (2.0^-6, 0.0)
        @test all(entries[id].atol + entries[id].rtol * abs(entries[id].value) == a for id in final_ids)
        @test [ft_agrees(entries["v2-T-tau6000"], 1.0), ft_agrees(entries["v2-y-tau6000"], y_feed)] == collect(agrees)

        # A disagreement is recorded, not refused.
        outcome = try
            results(config)
        catch err
            err
        end
        @test !(outcome isa Exception)
        if !(outcome isa Exception)
            summary, envelope = outcome
            @test [r["agrees"] for r in get(summary, "final_readings", [])] == collect(agrees)
            @test get(summary, "final_readings", nothing) == ft_expected_final_readings(config)
            recorded = Dict(r["id"] => r for r in summary["references"])
            for id in final_ids
                @test (recorded[id]["value"], recorded[id]["atol"], recorded[id]["tau"]) == (entries[id].value, a, 6000.0)
            end

            # The readings enter no bound: every other field of the summary, and the envelope
            # output, as on the real file (exact).
            @test sort!(collect(keys(summary))) == sort!(collect(keys(real_summary)))
            @test others(summary) == others(real_summary)
            @test kept(summary) == kept(real_summary)
            @test length(summary["references"]) == length(real_summary["references"])
            @test envelope == real_envelope
        end
    end
end
