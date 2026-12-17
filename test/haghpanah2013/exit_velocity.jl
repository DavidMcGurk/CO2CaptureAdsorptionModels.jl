# Tests EV1-EV16 of docs/plans/haghpanah2013-reproduction-x2b-tests.md: the steady-state
# exit velocity of the breakthrough and the Darcy group of
# docs/derivations/haghpanah2013-x2b-exit-velocity.md (analysis X2b, hypothesis H3), and the
# experiment experiments/x2b_exit_velocity.jl with its configs. Expected values are closed
# forms written here from the spec's equations and the derivation, an RK4 integration
# written here, values read from test/reference/ with load_reference, or the decided
# values of the test list (Sec. 2). Nothing is written in the repository: the smoke runs,
# the config copies and the synthetic reference files go under mktempdir().
#
# Interfaces these tests fix, where the list names none:
# - the script defines `x2b_settings(config, repository)`, which checks every entry of a
#   parsed config, `[departures]` included (it applies them, so `apply_departures` refuses
#   an unknown field), reads `reference_file` relative to `repository` (an absolute path is
#   kept) and returns a NamedTuple; `main(config_path)` also refuses a `julia_threads`
#   other than the running process's, before any run directory;
# - `[comparison]` holds, besides `reference_id`, the lists `exit_T_ids` and `exit_y_ids`
#   of question 3, decided (b): ids of readings at the column exit at tau = 6000 of T/T0,
#   which SS1 takes as 1, and of y_CO2, which it takes as y_feed. The committed configs
#   list v2-T-tau6000 and v2-y-tau6000, in the reference file since 2026-12-03; the run
#   records each listed reading next to its result, with whether it agrees with SS1 within its tolerance
#   (test/reference/README.md, two-sided rule). An id is refused, naming it, if it is
#   unknown, excluded, a one-sided bound, not in unit 1, or listed twice;
# - `summary.toml` holds `label`; `[reference]` (`id`, `value`, `atol`, `obtained`);
#   `[nominal]` (`beta`, `v_exit`, `distance`, `consistent`, `beta_lo`, `beta_hi`,
#   `factor_lo`, `factor_hi`); `[corners.lowest]` and `[corners.highest]`, the lowest- and
#   highest-beta corners after the run's departures (`r_p` m, `eps` 1, `mu` Pa s, `beta`,
#   `v_exit`, `distance`, `consistent`); `excluded`; `departures`, as the provenance
#   records them; and `exit_readings`, one table per listed id, T ids first (`reference_id`,
#   `quantity` "T/T0" or "y_CO2", `value`, `atol`, `rtol`, `obtained`, `assumed`,
#   `agrees`).
using CO2CaptureAdsorptionModels
using Test
using TOML

# smoke_run, smoke_repository_files and smoke_session_config (smoke.jl).
@isdefined(smoke_run) || include("smoke_helpers.jl")
@isdefined(call_sandbox) || include("../sandbox.jl")

const CCAM = CO2CaptureAdsorptionModels

const EV_CONFIG = joinpath(ROOT, "experiments", "configs", "x2b_exit_velocity.toml")
const EV_RIVAL_CONFIG = joinpath(ROOT, "experiments", "configs", "x2b_exit_velocity_rp_halved.toml")
const EV_SMOKE_CONFIG = joinpath(ROOT, "experiments", "configs", "x2b_exit_velocity_smoke.toml")
const EV_SCRIPT = joinpath(ROOT, "experiments", "x2b_exit_velocity.jl")
const EV_REFERENCE = joinpath(ROOT, "test", "reference", "haghpanah2013.toml")
# Question 2, decided (a): the one exit-velocity entry X2b compares.
const EV_REFERENCE_ID = "v2-v-tau6000"
# The rival of H3 (default D3; derivation Sec. 4.4), in the order config_departures gives.
const EV_RIVAL_CHANGES = [(:column, :r_p) => 0.5, (:ldf, :r_p) => 0.5]
# The label of every X2b result (test list Sec. 2; derivation Sec. 7).
const EV_LABEL = "seen data: calibration fit, not confirmation"

"""
    ev_caught(f::Function) -> Union{Nothing, Exception}

The exception `f()` throws, or `nothing` if it returns.
"""
function ev_caught(f::Function)
    try
        f()
    catch err
        return err
    end
    return nothing
end

"""
    ev_test_refused(f::Function, fragments::AbstractVector{<:AbstractString}) -> Nothing

Assert that `f()` throws an `ArgumentError` whose message contains every one of
`fragments`.
"""
function ev_test_refused(f::Function, fragments::AbstractVector{<:AbstractString})
    err = ev_caught(f)
    @test err isa ArgumentError
    message = err === nothing ? "" : sprint(showerror, err)
    for fragment in fragments
        @test occursin(fragment, message)
    end
    return nothing
end

"""
    ev_script_sandbox() -> Module

A fresh module with `experiments/x2b_exit_velocity.jl` included (its `main` is not called).
"""
function ev_script_sandbox()
    sandbox = Module(gensym(:x2b))
    Base.include(sandbox, EV_SCRIPT)
    return sandbox
end

"""
    ev_beta(p::Haghpanah2013Parameters) -> Real

The coefficient of Eq. (6), (150/4) (1/r_p²) ((1-ε)/ε)² (v_0 L/P_0) μ, written from the
fields of `p` with v_0 = v_feed and P_0 = P_H (Table 3), 1. Ref: [haghpanah2013, Eq. (6);
Table 3]; derivation Sec. 4.1.
"""
function ev_beta(p::Haghpanah2013Parameters)
    c, o = p.column, p.operating
    return (150 / 4) * (1 / c.r_p^2) * ((1 - c.ε) / c.ε)^2 * (o.v_feed * c.L / o.P_H) * c.μ
end

"""
    ev_column(c::ColumnParameters, changes::Pair{Symbol, <:Real}...) -> ColumnParameters

A copy of `c` with each field named in `changes` set to its value (in that field's SI unit).
"""
function ev_column(c::ColumnParameters, changes::Pair{Symbol, <:Real}...)
    new = Dict(changes...)
    return ColumnParameters((get(new, name, getfield(c, name)) for name in fieldnames(ColumnParameters))...)
end

"""
    ev_with_column(p::Haghpanah2013Parameters, c::ColumnParameters) -> Haghpanah2013Parameters

A copy of `p` with the column group `c`.
"""
ev_with_column(p::Haghpanah2013Parameters, c::ColumnParameters) = Haghpanah2013Parameters(p.isotherm, c, p.ldf, p.operating, p.energy)

"""
    ev_rk4_pressure(β::Real, G::Real, n::Integer) -> Vector{Float64}

P̄ at Z = (n - k)/n, k = 0, ..., n, from classical RK4 for dP̄/dZ = -β G/P̄ (the steady
Eq. (6) with P̄ v̄ = G at T̄ = 1) from Z = 1, P̄ = 1 (Eq. 13) to Z = 0 in `n` steps.
Ref: [haghpanah2013, Eqs. (6), (13)]; derivation Secs. 3.3, 4.2.
"""
function ev_rk4_pressure(β::Real, G::Real, n::Integer)
    h = -1 / n
    slope(P::Real) = -β * G / P
    P = [1.0]
    for _ in 1:n
        y = P[end]
        k1 = slope(y)
        k2 = slope(y + h / 2 * k1)
        k3 = slope(y + h / 2 * k2)
        k4 = slope(y + h * k3)
        push!(P, y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
    end
    return P
end

"""
    ev_reference_file(directory::AbstractString, alter::AbstractDict, extra::AbstractVector) -> String

A copy of the reference file, written to `directory`, in which the entry `v2-v-tau6000` has
the fields of `alter` changed or added and the entries `extra` (each a full entry, as a
`Dict`) are appended. The real file is only read. Return its path.
"""
function ev_reference_file(directory::AbstractString, alter::AbstractDict, extra::AbstractVector)
    reference = TOML.parsefile(EV_REFERENCE)
    k = only(findall(entry -> entry["id"] == EV_REFERENCE_ID, reference["reference"]))
    merge!(reference["reference"][k], alter)
    append!(reference["reference"], extra)
    path = joinpath(directory, "reference_$(length(readdir(directory)) + 1).toml")
    open(io -> TOML.print(io, reference), path, "w")
    return path
end

"""
    ev_synthetic_entry(id::AbstractString, quantity::AbstractString, value::Real, atol::Real, rtol::Real) -> Dict{String, Any}

A reference entry with the given `id`, `quantity`, `value`, `atol` and `rtol` (unit 1),
labelled as synthetic in every text field: a stand-in for the readings of question 3 (b),
which the reference file does not hold yet.
"""
function ev_synthetic_entry(id::AbstractString, quantity::AbstractString, value::Real, atol::Real, rtol::Real)
    return Dict{String, Any}(
        "id" => id, "quantity" => "$quantity (synthetic, X2b tests)",
        "conditions" => "synthetic: V2 breakthrough at the column exit; tau = 6000", "value" => value,
        "unit" => "1", "rtol" => rtol, "atol" => atol, "source" => "synthetic entry of the X2b tests",
        "obtained" => "digitised", "tolerance_basis" => "synthetic",
    )
end

"""
    ev_write_config(config::AbstractDict, name::AbstractString) -> String

`config` written as TOML into a new temporary directory under the file name `name`.
Return its path.
"""
function ev_write_config(config::AbstractDict, name::AbstractString)
    path = joinpath(mktempdir(), name)
    open(io -> TOML.print(io, config), path, "w")
    return path
end

"""
    ev_changes(config::AbstractDict) -> Vector{Pair{Tuple{Symbol, Symbol}, Float64}}

The changes of the parsed config's `[departures]` table, `group.field = factor`, sorted by
group and field.
"""
function ev_changes(config::AbstractDict)
    departures = config["departures"]
    # Typed, so that an empty [departures] gives the element type apply_departures takes.
    return Pair{Tuple{Symbol, Symbol}, Float64}[
        (Symbol(group), Symbol(field)) => Float64(departures[group][field])
            for group in sort!(collect(keys(departures))) for field in sort!(collect(keys(departures[group])))
    ]
end

"""
    ev_departure_tables(changes::AbstractVector{<:Pair}) -> Vector{Dict{String, Any}}

The provenance tables of the departures `changes` from the stated inputs, with the spec
value of each field taken from `haghpanah2013_parameters()`.
"""
function ev_departure_tables(changes::AbstractVector{<:Pair})
    p = haghpanah2013_parameters()
    return [
        Dict{String, Any}("input" => "$group.$field", "spec_value" => getfield(getfield(p, group), field), "factor" => factor)
            for ((group, field), factor) in changes
    ]
end

"""
    ev_numbers(x::Any) -> Vector{Float64}

Every number (not a Bool) in the parsed TOML value `x`, at any depth.
"""
function ev_numbers(x::Any)
    x isa AbstractDict && return reduce(vcat, (ev_numbers(v) for v in values(x)); init = Float64[])
    x isa AbstractVector && return reduce(vcat, (ev_numbers(v) for v in x); init = Float64[])
    return (x isa Real && !(x isa Bool)) ? [Float64(x)] : Float64[]
end

@testset "EV1: darcy_group is the coefficient of Eq. (6) at the spec parameters [haghpanah2013, Eq. (6); Table 3; derivation Sec. 4.1]" begin
    p = haghpanah2013_parameters()
    # Round-off only.
    @test CCAM.darcy_group(p) ≈ ev_beta(p) rtol = 1.0e-14
end

@testset "EV2: darcy_group scales as μ v_feed L (1-ε)²/(P_H ε² r_p²) and ignores the LDF r_p [derivation Sec. 4.4; Eq. (6)]" begin
    p = haghpanah2013_parameters()
    β = CCAM.darcy_group(p)
    departed(change::Pair) = first(apply_departures(p, [change]))
    scaled = (
        "column.μ × 2" => ((:column, :μ) => 2.0, 2.0),
        "operating.v_feed × 2" => ((:operating, :v_feed) => 2.0, 2.0),
        "column.L × 2" => ((:column, :L) => 2.0, 2.0),
        "operating.P_H × 2" => ((:operating, :P_H) => 2.0, 0.5),
        "column.r_p × 0.5" => ((:column, :r_p) => 0.5, 4.0),
    )
    @testset "$label" for (label, (change, factor)) in scaled
        # Round-off only.
        @test CCAM.darcy_group(departed(change)) ≈ factor * β rtol = 1.0e-14
    end
    # X2b is orthogonal to H2's "r_p in Eq. (40) only": exactly unchanged.
    @test CCAM.darcy_group(departed((:ldf, :r_p) => 0.5)) == β
    ε = p.column.ε
    ε_new = ε * 1.1
    ratio = ((1 - ε_new) / ε_new)^2 / ((1 - ε) / ε)^2
    # Round-off only.
    @test CCAM.darcy_group(departed((:column, :ε) => 1.1)) ≈ ratio * β rtol = 1.0e-14
end

@testset "EV3: steady_exit_velocity is the positive root of V² - 2βV - 1 = 0 [derivation Sec. 4.3, (X2b-1)]" begin
    β_spec = CCAM.darcy_group(haghpanah2013_parameters())
    @test CCAM.steady_exit_velocity(0.0) == 1
    @testset "β = $β" for β in (0.0, 1.0e-3, β_spec, 0.1, 1.0, 10.0)
        V = CCAM.steady_exit_velocity(β)
        @test V > 0
        # exp(asinh(β)) = β + √(1 + β²): an independent code path for the same root;
        # round-off only.
        @test V ≈ exp(asinh(β)) rtol = 1.0e-14
        # Round-off in V² and 2βV.
        @test abs(V^2 - 2 * β * V - 1) < 1.0e-14 * (1 + V^2)
    end
end

@testset "EV4: steady_exit_velocity at a negligible pressure drop is 1 + β + β²/2 [derivation Sec. 4.3; limit β → 0]" begin
    β = 1.0e-3
    # Remainder β⁴/8 ≈ 1.3e-13, times about 10 for margin.
    @test CCAM.steady_exit_velocity(β) ≈ 1 + β + β^2 / 2 rtol = 1.0e-12
end

@testset "EV5: RK4 integration of the steady Eq. (6) from the exit reproduces the inlet velocity 1 and steady_pressure_profile [haghpanah2013, Eqs. (6), (13), (14); derivation Sec. 4.2]" begin
    β_spec = CCAM.darcy_group(haghpanah2013_parameters())
    n = 1000
    @testset "β = $β" for β in (β_spec, 4 * β_spec, 1.0)
        G = CCAM.steady_exit_velocity(β)
        P = ev_rk4_pressure(β, G, n)
        # RK4 global error of order h⁴ = 1e-12 with h = 1e-3, times 100 for margin.
        @test G / P[end] ≈ 1 atol = 1.0e-10
        Z = [(n - k) / n for k in 0:n]
        @test Z[end] == 0
        @test maximum(abs.(P .- CCAM.steady_pressure_profile.(β, Z))) <= 1.0e-10
    end
end

@testset "EV6: steady_pressure_profile is 1 at the exit, the exit velocity at the inlet, and P̄² is linear in Z [haghpanah2013, Eqs. (13), (14); derivation Sec. 4.2]" begin
    β_spec = CCAM.darcy_group(haghpanah2013_parameters())
    @testset "β = $β" for β in (0.0, 1.0e-3, β_spec, 0.1, 1.0, 10.0)
        @test CCAM.steady_pressure_profile(β, 1.0) == 1
        P_0 = CCAM.steady_pressure_profile(β, 0.0)
        # Round-off only.
        @test P_0 ≈ CCAM.steady_exit_velocity(β) rtol = 1.0e-14
        @test CCAM.steady_pressure_profile(β, 0.5)^2 ≈ (P_0^2 + 1) / 2 rtol = 1.0e-14
    end
end

@testset "EV7: darcy_group_from_exit_velocity inverts steady_exit_velocity [derivation Sec. 4.3, (X2b-2)]" begin
    # Cancellation in V² - 1 gives a relative error of about ϵ_mach/β ≤ 2.2e-13.
    @testset "β = $β" for β in 10.0 .^ range(-3, 1; length = 41)
        @test CCAM.darcy_group_from_exit_velocity(CCAM.steady_exit_velocity(β)) ≈ β rtol = 1.0e-12
    end
    @test CCAM.darcy_group_from_exit_velocity(1.0) == 0
    β = CCAM.darcy_group_from_exit_velocity.(range(1.0, 3.0; length = 201))
    @test all(>(0), diff(β))
end

@testset "EV8: exit_velocity_summary gives the exit velocity, the distance, consistency and the β interval the reading admits [derivation Secs. 5, 7]" begin
    β, atol = 0.05, 0.01
    v = CCAM.steady_exit_velocity(β)
    from_v(V::Real) = CCAM.darcy_group_from_exit_velocity(V)
    @testset "V = v_exit + $k atol" for k in (-1.5, -0.5, 0.5, 1.5)
        V = v + k * atol
        @test V - atol > 1
        s = CCAM.exit_velocity_summary(β, V, atol)
        @test s.v_exit == v
        # Round-off only.
        @test s.distance ≈ (v - V) / atol rtol = 1.0e-14
        @test s.consistent === (abs(k) < 1)
        @test s.β_lo == from_v(V - atol)
        @test s.β_hi == from_v(V + atol)
        @test s.factor_lo == s.β_lo / β
        @test s.factor_hi == s.β_hi / β
    end
    # 1.25 - 0.25 and 1.125 - 0.25 are exact in binary.
    @testset "V - atol = $(V - atol) ≤ 1 ≤ V + atol" for V in (1.25, 1.125)
        s = CCAM.exit_velocity_summary(β, V, 0.25)
        @test s.β_lo == 0
        @test s.factor_lo == 0
        @test s.β_hi == from_v(V + 0.25)
        @test s.factor_hi == s.β_hi / β
    end
end

@testset "EV9: excluded_by_reading is true exactly when the closed intervals are disjoint [derivation Sec. 5]" begin
    # V ± atol = [1.25, 1.75], both ends exact in binary.
    V, atol = 1.5, 0.25
    cases = (
        "overlap at the lower end" => (1.0, 1.5, false),
        "overlap at the upper end" => (1.6, 2.0, false),
        "disjoint below" => (1.0, 1.2, true),
        "disjoint above" => (1.8, 2.0, true),
        "straddles the reading" => (1.0, 2.0, false),
        "touches the lower end" => (1.0, 1.25, false),
        "touches the upper end" => (1.75, 2.0, false),
        "a point inside" => (1.5, 1.5, false),
        "a point outside" => (1.0, 1.0, true),
    )
    @testset "$label" for (label, (v_low, v_high, expected)) in cases
        @test CCAM.excluded_by_reading(v_low, v_high, V, atol) === expected
    end
end

@testset "EV10: the rival, r_p halved in the bed and in the LDF coefficient, multiplies darcy_group by 4 [derivation Sec. 4.4; decision 9; default D3]" begin
    p = haghpanah2013_parameters()
    rival, departures = apply_departures(p, EV_RIVAL_CHANGES)
    # Round-off only.
    @test CCAM.darcy_group(rival) ≈ 4 * CCAM.darcy_group(p) rtol = 1.0e-14
    @test [d.input for d in departures] == [(:column, :r_p), (:ldf, :r_p)]
    # Table 3: r_p = 1.0e-3 m.
    @test all(d -> d.spec_value == 1.0e-3 && d.factor == 0.5, departures)
end

@testset "EV11: rounding_corners shift r_p, ε and μ by their half-digits to the lowest- and highest-β corners [derivation Sec. 7; test list Sec. 2]" begin
    p = haghpanah2013_parameters()
    c = p.column
    rounding = TOML.parsefile(EV_CONFIG)["rounding"]
    h_r_p, h_ε, h_μ = rounding["h_r_p"], rounding["h_eps"], rounding["h_mu"]
    lo, hi = CCAM.rounding_corners(p, h_r_p, h_ε, h_μ)

    @test (lo.column.r_p, lo.column.ε, lo.column.μ) == (c.r_p + h_r_p, c.ε + h_ε, c.μ - h_μ)
    @test (hi.column.r_p, hi.column.ε, hi.column.μ) == (c.r_p - h_r_p, c.ε - h_ε, c.μ + h_μ)
    for corner in (lo, hi)
        for name in fieldnames(ColumnParameters)
            name in (:r_p, :ε, :μ) || @test getfield(corner.column, name) == getfield(c, name)
        end
        @test corner.isotherm == p.isotherm
        @test corner.ldf == p.ldf
        @test corner.operating == p.operating
        @test corner.energy == p.energy
    end

    # darcy_group over the eight sign combinations, built here: its extremes are at the
    # two corners (monotone in r_p, ε and μ).
    β = Dict{NTuple{3, Int}, Float64}()
    for s_r in (-1, 1), s_ε in (-1, 1), s_μ in (-1, 1)
        column = ev_column(c, :r_p => c.r_p + s_r * h_r_p, :ε => c.ε + s_ε * h_ε, :μ => c.μ + s_μ * h_μ)
        β[(s_r, s_ε, s_μ)] = CCAM.darcy_group(ev_with_column(p, column))
    end
    @test length(β) == 8
    @test argmin(β) == (1, 1, -1)
    @test argmax(β) == (-1, -1, 1)
    @test minimum(values(β)) == CCAM.darcy_group(lo)
    @test maximum(values(β)) == CCAM.darcy_group(hi)

    # The rival's departures applied to each corner halve the corner's r_p.
    for corner in (lo, hi)
        rival, _ = apply_departures(corner, EV_RIVAL_CHANGES)
        @test rival.column.r_p == 0.5 * corner.column.r_p
        @test rival.ldf.r_p == 0.5 * corner.ldf.r_p
    end

    # X2a and X2c call it with h_r_p = h_μ = 0: the corners differ from p in ε only.
    lo_ε, hi_ε = CCAM.rounding_corners(p, 0.0, h_ε, 0.0)
    @test lo_ε.column == ev_column(c, :ε => c.ε + h_ε)
    @test hi_ε.column == ev_column(c, :ε => c.ε - h_ε)
end

@testset "EV12: input validation names the value and its unit [julia-code rule; derivation Secs. 4.3, 5]" begin
    p = haghpanah2013_parameters()
    # Unit 1: each value is followed by "(dimensionless)".
    d(value::Any) = "$value (dimensionless)"
    ev_test_refused(() -> CCAM.steady_exit_velocity(-0.1), ["β", d(-0.1)])
    ev_test_refused(() -> CCAM.steady_pressure_profile(-0.1, 0.5), ["β", d(-0.1)])
    ev_test_refused(() -> CCAM.steady_pressure_profile(0.1, -0.1), ["Z", d(-0.1)])
    ev_test_refused(() -> CCAM.steady_pressure_profile(0.1, 1.1), ["Z", d(1.1)])
    ev_test_refused(() -> CCAM.darcy_group_from_exit_velocity(0.9), ["v_exit", d(0.9)])

    for atol in (0.0, -0.01)
        ev_test_refused(() -> CCAM.exit_velocity_summary(0.05, 1.05, atol), ["atol", d(atol)])
        ev_test_refused(() -> CCAM.excluded_by_reading(1.0, 1.2, 1.5, atol), ["atol", d(atol)])
    end
    for β in (0.0, -0.05)
        ev_test_refused(() -> CCAM.exit_velocity_summary(β, 1.05, 0.01), ["β", d(β)])
    end
    # V + atol = 0.75 < 1 admits no β ≥ 0.
    ev_test_refused(() -> CCAM.exit_velocity_summary(0.05, 0.5, 0.25), ["V", d(0.5), "atol", d(0.25)])
    ev_test_refused(() -> CCAM.excluded_by_reading(1.2, 1.1, 1.5, 0.25), ["v_low", d(1.2), "v_high", d(1.1)])

    ev_test_refused(() -> CCAM.rounding_corners(p, -5.0e-5, 0.005, 5.0e-8), ["h_r_p", "-5.0e-5 m"])
    ev_test_refused(() -> CCAM.rounding_corners(p, 5.0e-5, -0.005, 5.0e-8), ["h_ε", d(-0.005)])
    ev_test_refused(() -> CCAM.rounding_corners(p, 5.0e-5, 0.005, -5.0e-8), ["h_μ", "-5.0e-8 Pa s"])
    # Corners out of range, refused by the ColumnParameters constructor: r_p - h_r_p < 0
    # at the highest-β corner, ε - h_ε < 0 there.
    c = p.column
    ev_test_refused(() -> CCAM.rounding_corners(p, 2.0e-3, 0.005, 5.0e-8), ["r_p", "$(c.r_p - 2.0e-3) m"])
    ev_test_refused(() -> CCAM.rounding_corners(p, 5.0e-5, 0.5, 5.0e-8), ["ε", d(c.ε - 0.5)])
end

@testset "EV13: every new function is type-stable and keeps BigFloat [julia-code rule]" begin
    p = haghpanah2013_parameters()
    @inferred CCAM.darcy_group(p)
    @inferred CCAM.steady_exit_velocity(0.1)
    @inferred CCAM.steady_pressure_profile(0.1, 0.5)
    @inferred CCAM.darcy_group_from_exit_velocity(1.1)
    # Both branches of β_lo: V - atol ≥ 1 and V - atol < 1.
    @inferred CCAM.exit_velocity_summary(0.05, 1.05, 0.01)
    @inferred CCAM.exit_velocity_summary(0.05, 1.125, 0.25)
    @inferred CCAM.excluded_by_reading(1.0, 1.2, 1.5, 0.25)
    @inferred CCAM.rounding_corners(p, 5.0e-5, 0.005, 5.0e-8)
    @test CCAM.steady_exit_velocity(big"0.1") isa BigFloat
    @test CCAM.steady_pressure_profile(big"0.1", big"0.5") isa BigFloat
    @test CCAM.darcy_group_from_exit_velocity(big"1.1") isa BigFloat
end

@testset "EV14: the x2b config is refused for a missing, unknown or invalid key, reference entry or departure, naming it [experiments rule; decision 9; x2b test list Sec. 2, questions 2 and 3; A2b W7; test/reference/README.md]" begin
    sandbox = ev_script_sandbox()
    settings(config::AbstractDict) = call_sandbox(sandbox, :x2b_settings, config, ROOT)

    # Copies of the reference file under mktempdir(); the real file is only read.
    directory = mktempdir()
    template = only(filter(entry -> entry["id"] == EV_REFERENCE_ID, TOML.parsefile(EV_REFERENCE)["reference"]))
    variant(id::AbstractString, changes::Pair...) = merge(template, Dict{String, Any}("id" => id, changes...))
    extra = [
        ev_synthetic_entry("ev14-T-tau6000", "T/T0 at the column exit", 1.0, 0.0059, 0.0),
        ev_synthetic_entry("ev14-y-tau6000", "y_CO2 at the column exit", 0.15, 0.00024, 0.0),
        variant("ev14-excluded", "excluded" => "synthetic entry of test EV14"),
        variant("ev14-bound", "bound" => "lower"),
        variant("ev14-unit", "unit" => "m/s"),
    ]
    reference_file = ev_reference_file(directory, Dict{String, Any}(), extra)

    base = TOML.parsefile(EV_CONFIG)
    base["case"]["reference_file"] = reference_file
    changed(table::AbstractString, key::AbstractString, value::Any) =
        merge(base, Dict{String, Any}(table => merge(base[table], Dict{String, Any}(key => value))))
    with_ids(T_ids::Any, y_ids::Any) =
        merge(base, Dict{String, Any}("comparison" => merge(base["comparison"], Dict{String, Any}("exit_T_ids" => T_ids, "exit_y_ids" => y_ids))))
    # The unchanged config, one with valid exit readings and the rival pass, so each
    # refusal below comes from its one change.
    @test ev_caught(() -> settings(base)) === nothing
    @test ev_caught(() -> settings(with_ids(["ev14-T-tau6000"], ["ev14-y-tau6000"]))) === nothing
    rival = merge(base, Dict{String, Any}("departures" => TOML.parsefile(EV_RIVAL_CONFIG)["departures"]))
    @test ev_caught(() -> settings(rival)) === nothing

    @testset "missing key $key" for key in sort!(collect(keys(base)))
        config = deepcopy(base)
        delete!(config, key)
        ev_test_refused(() -> settings(config), [key])
    end
    tables = sort!([key for (key, value) in base if value isa AbstractDict && !isempty(value)])
    @test tables == ["case", "comparison", "execution", "rounding"]
    @testset "missing key [$table] $key" for table in tables, key in sort!(collect(keys(base[table])))
        config = deepcopy(base)
        delete!(config[table], key)
        ev_test_refused(() -> settings(config), [key])
    end
    @testset "unknown key at the top level" begin
        config = deepcopy(base)
        config["unknown_entry"] = 1.0
        ev_test_refused(() -> settings(config), ["unknown_entry"])
    end
    @testset "unknown key in [$table]" for table in tables
        config = deepcopy(base)
        config[table]["unknown_entry"] = 1.0
        ev_test_refused(() -> settings(config), ["unknown_entry"])
    end

    @testset "invalid [case]" begin
        ev_test_refused(() -> settings(changed("case", "spec", "haghpanah2014")), ["haghpanah2014"])
        ev_test_refused(() -> settings(changed("case", "parameter_set", "table6")), ["table6"])
        missing_file = joinpath(directory, "missing_reference.toml")
        ev_test_refused(() -> settings(changed("case", "reference_file", missing_file)), ["missing_reference.toml"])
    end

    @testset "comparison entry" begin
        ev_test_refused(() -> settings(changed("comparison", "reference_id", "no-such-entry")), ["no-such-entry"])
        # An entry that exists but is not the steady exit velocity (question 2).
        ev_test_refused(() -> settings(changed("comparison", "reference_id", "v2-v-tau2500")), ["v2-v-tau2500"])
        altered = (
            "excluded" => (Dict{String, Any}("excluded" => "synthetic reason of test EV14"), "excluded"),
            "one-sided bound" => (Dict{String, Any}("bound" => "lower"), "lower"),
            "unit other than 1" => (Dict{String, Any}("unit" => "m/s"), "m/s"),
            "rtol other than 0" => (Dict{String, Any}("rtol" => 0.01), "0.01"),
        )
        @testset "$label" for (label, (alter, named)) in altered
            config = changed("case", "reference_file", ev_reference_file(directory, alter, Dict{String, Any}[]))
            ev_test_refused(() -> settings(config), [EV_REFERENCE_ID, named])
        end
    end

    @testset "exit readings of question 3 (b)" begin
        for id in ("no-such-entry", "ev14-excluded", "ev14-bound", "ev14-unit")
            ev_test_refused(() -> settings(with_ids([id], String[])), [id])
            ev_test_refused(() -> settings(with_ids(String[], [id])), [id])
        end
        ev_test_refused(() -> settings(with_ids(["ev14-T-tau6000", "ev14-T-tau6000"], String[])), ["ev14-T-tau6000"])
        ev_test_refused(() -> settings(with_ids(["ev14-T-tau6000"], ["ev14-T-tau6000"])), ["ev14-T-tau6000"])
        ev_test_refused(() -> settings(with_ids("ev14-T-tau6000", String[])), ["exit_T_ids"])
        ev_test_refused(() -> settings(with_ids(String[], [1])), ["exit_y_ids"])
    end

    @testset "invalid [rounding]" begin
        for (key, value) in (("h_r_p", -5.0e-5), ("h_eps", -0.005), ("h_mu", -5.0e-8))
            ev_test_refused(() -> settings(changed("rounding", key, value)), [key, string(value)])
            ev_test_refused(() -> settings(changed("rounding", key, "0.005")), [key])
        end
    end

    @testset "invalid [departures]" begin
        unknown = merge(base, Dict{String, Any}("departures" => Dict{String, Any}("column" => Dict{String, Any}("r_q" => 0.5))))
        ev_test_refused(() -> settings(unknown), ["r_q"])
        text = merge(base, Dict{String, Any}("departures" => Dict{String, Any}("column" => Dict{String, Any}("r_p" => "half"))))
        ev_test_refused(() -> settings(text), ["column.r_p"])
    end

    # A missing [execution] table or key, and an unknown key in it, are covered by the
    # loops above; here its thread counts (A2b W7).
    @testset "invalid [execution]" begin
        ev_test_refused(() -> settings(merge(base, Dict{String, Any}("execution" => 1))), ["execution"])
        ev_test_refused(() -> settings(changed("execution", "julia_threads", 0)), ["julia_threads", "0"])
        ev_test_refused(() -> settings(changed("execution", "julia_threads", 2.0)), ["julia_threads", "2.0"])
        ev_test_refused(() -> settings(changed("execution", "blas_threads", -1)), ["blas_threads", "-1"])
        ev_test_refused(() -> settings(changed("execution", "blas_threads", true)), ["blas_threads", "true"])
    end

    @testset "julia_threads other than this process's is refused by main, naming both, before any run directory [A2b W7]" begin
        n = Threads.nthreads()
        config = TOML.parsefile(EV_SMOKE_CONFIG)
        config["execution"]["julia_threads"] = n + 1
        path = ev_write_config(config, basename(EV_SMOKE_CONFIG))
        root = mktempdir()
        run_main(config_path::AbstractString) = withenv("RESULTS_ROOT" => root) do
            call_sandbox(sandbox, :main, config_path)
        end
        ev_test_refused(() -> run_main(path), [string(n + 1), string(n)])
        @test isempty(readdir(root))
    end
end

@testset "EV15: the committed x2b configs pass the checks, with the reading, half-digits and departures of the test list [question 2; rounding rule of Sec. 2; default D3; question 3 (b)]" begin
    stated, rival, smoke = TOML.parsefile.((EV_CONFIG, EV_RIVAL_CONFIG, EV_SMOKE_CONFIG))
    @testset "$(basename(path))" for (path, config) in ((EV_CONFIG, stated), (EV_RIVAL_CONFIG, rival), (EV_SMOKE_CONFIG, smoke))
        @test config["case"] == Dict{String, Any}(
            "spec" => "haghpanah2013", "parameter_set" => "base", "reference_file" => "test/reference/haghpanah2013.toml",
        )
        @test config["comparison"]["reference_id"] == EV_REFERENCE_ID
        # Question 3 (b): the readings of tau = 6000, in the reference file since 2026-12-03.
        @test config["comparison"]["exit_T_ids"] == ["v2-T-tau6000"]
        @test config["comparison"]["exit_y_ids"] == ["v2-y-tau6000"]
        # Test list Sec. 2: half the last printed digit of r_p (m), ε (1) and μ (Pa s).
        @test config["rounding"] == Dict{String, Any}("h_r_p" => 5.0e-5, "h_eps" => 0.005, "h_mu" => 5.0e-8)
    end
    @test stated["departures"] == Dict{String, Any}()
    @test smoke == stated
    @test rival["departures"] == Dict{String, Any}("column" => Dict{String, Any}("r_p" => 0.5), "ldf" => Dict{String, Any}("r_p" => 0.5))
    @test delete!(deepcopy(rival), "departures") == delete!(deepcopy(stated), "departures")
    # Last, so that the checks above run even before the script exists.
    @testset "each passes x2b_settings" begin
        sandbox = ev_script_sandbox()
        for config in (stated, rival, smoke)
            @test call_sandbox(sandbox, :x2b_settings, config, ROOT) isa NamedTuple
        end
    end
end

"""
    ev_smoke_checks(directory::AbstractString, root::AbstractString, config_path::AbstractString, departures::AbstractVector) -> Dict{String, Any}

The run-directory checks of EV16 for a run of `config_path` into the temporary results
`root`: `directory` is the root's only entry and holds the config copy (byte-equal), a
finished provenance record with the config's seed and the `departures` tables, and
`summary.toml`, which repeats those tables and whose numbers are all finite. Return the
parsed summary (empty if missing).
"""
function ev_smoke_checks(directory::AbstractString, root::AbstractString, config_path::AbstractString, departures::AbstractVector)
    @test isdir(directory)
    @test realpath(dirname(directory)) == realpath(root)
    @test readdir(root) == [basename(directory)]
    @test read(joinpath(directory, "config.toml")) == read(config_path)
    record = TOML.parsefile(joinpath(directory, "provenance.toml"))
    @test record["seed"] == TOML.parsefile(config_path)["seed"]
    @test haskey(record, "end_time")
    @test get(record, "departures", nothing) == departures
    summary_path = joinpath(directory, "summary.toml")
    @test isfile(summary_path)
    summary = isfile(summary_path) ? TOML.parsefile(summary_path) : Dict{String, Any}()
    @test get(summary, "departures", nothing) == departures
    numbers = ev_numbers(summary)
    @test !isempty(numbers)
    @test all(isfinite, numbers)
    @test get(summary, "label", nothing) == EV_LABEL
    return summary
end

"""
    ev_summary_checks(summary::AbstractDict, config::AbstractDict) -> Nothing

The results of EV16 in a parsed `summary` of a run of the parsed `config`: the reading
equals the reference entry, read here with `load_reference`; β, v̄(1), the distances,
consistency, the β and factor intervals and `excluded` equal the functions called directly
on the stated inputs and on the corners of `rounding_corners`, each with the config's
departures applied.
"""
function ev_summary_checks(summary::AbstractDict, config::AbstractDict)
    reference_path = joinpath(ROOT, config["case"]["reference_file"])
    entry = only(filter(e -> e.id == config["comparison"]["reference_id"], load_reference(reference_path)))
    @test summary["reference"] == Dict{String, Any}("id" => entry.id, "value" => entry.value, "atol" => entry.atol, "obtained" => entry.obtained)
    V, atol = entry.value, entry.atol

    changes = ev_changes(config)
    stated = haghpanah2013_parameters()
    p, _ = apply_departures(stated, changes)
    β = CCAM.darcy_group(p)
    s = CCAM.exit_velocity_summary(β, V, atol)
    @test summary["nominal"] == Dict{String, Any}(
        "beta" => β, "v_exit" => s.v_exit, "distance" => s.distance, "consistent" => s.consistent,
        "beta_lo" => s.β_lo, "beta_hi" => s.β_hi, "factor_lo" => s.factor_lo, "factor_hi" => s.factor_hi,
    )

    rounding = config["rounding"]
    corners = CCAM.rounding_corners(stated, rounding["h_r_p"], rounding["h_eps"], rounding["h_mu"])
    v_exit = Dict{String, Float64}()
    for (name, corner) in zip(("lowest", "highest"), corners)
        q, _ = apply_departures(corner, changes)
        β_corner = CCAM.darcy_group(q)
        s_corner = CCAM.exit_velocity_summary(β_corner, V, atol)
        v_exit[name] = s_corner.v_exit
        @test summary["corners"][name] == Dict{String, Any}(
            "r_p" => q.column.r_p, "eps" => q.column.ε, "mu" => q.column.μ, "beta" => β_corner,
            "v_exit" => s_corner.v_exit, "distance" => s_corner.distance, "consistent" => s_corner.consistent,
        )
    end
    @test summary["corners"]["lowest"]["beta"] < summary["nominal"]["beta"] < summary["corners"]["highest"]["beta"]
    @test summary["excluded"] === CCAM.excluded_by_reading(v_exit["lowest"], v_exit["highest"], V, atol)
    return nothing
end

"""
    ev_agrees(entry::ReferenceEntry, assumed::Real) -> Bool

Whether the value SS1 assumes lies within the entry's tolerance, by the two-sided rule of
`test/reference/README.md`: |assumed − value| ≤ atol + rtol |value|.
"""
ev_agrees(entry::ReferenceEntry, assumed::Real) = abs(assumed - entry.value) <= entry.atol + entry.rtol * abs(entry.value)

"""
    ev_expected_exit_readings(config::AbstractDict) -> Vector{Dict{String, Any}}

The `exit_readings` tables a run of the parsed `config` must write (question 3 (b); test
list Sec. 2): one per listed id, `exit_T_ids` first, each list in its config order, with
the entry read here with `load_reference`, the value SS1 assumes (T/T0 = 1, derivation
Sec. 3.5; y_CO2 = y_feed of the run's parameter set after its departures, Sec. 3.4) and
`ev_agrees`.
"""
function ev_expected_exit_readings(config::AbstractDict)
    reference_file = config["case"]["reference_file"]
    reference_path = isabspath(reference_file) ? reference_file : joinpath(ROOT, reference_file)
    entries = Dict(e.id => e for e in load_reference(reference_path))
    p, _ = apply_departures(haghpanah2013_parameters(), ev_changes(config))
    listed = [
        [(id, "T/T0", 1.0) for id in config["comparison"]["exit_T_ids"]];
        [(id, "y_CO2", p.operating.y_feed) for id in config["comparison"]["exit_y_ids"]]
    ]
    return [
        Dict{String, Any}(
            "reference_id" => id, "quantity" => quantity, "value" => entries[id].value, "atol" => entries[id].atol,
            "rtol" => entries[id].rtol, "obtained" => entries[id].obtained, "assumed" => assumed,
            "agrees" => ev_agrees(entries[id], assumed),
        ) for (id, quantity, assumed) in listed
    ]
end

@testset "EV16: x2b experiment smoke runs, stated inputs and rival, and the recording of exit readings [experiments rule; tests rule; derivation Secs. 5, 7; question 3 (b)]" begin
    # The rival's departures with their Table 3 spec value, r_p = 1.0e-3 m, not a corner value.
    rival_departures = [
        Dict{String, Any}("input" => "column.r_p", "spec_value" => 1.0e-3, "factor" => 0.5),
        Dict{String, Any}("input" => "ldf.r_p", "spec_value" => 1.0e-3, "factor" => 0.5),
    ]
    @test ev_departure_tables(EV_RIVAL_CHANGES) == rival_departures
    nominal_β = Dict{String, Float64}()
    runs = (
        "stated inputs, smoke config" => (EV_SMOKE_CONFIG, Dict{String, Any}[]),
        "rival, r_p halved" => (EV_RIVAL_CONFIG, rival_departures),
    )
    @testset "$label" for (label, (committed, departures)) in runs
        # A copy with this session's julia_threads (smoke.jl).
        session_config = smoke_session_config(committed)
        config = TOML.parsefile(session_config)
        root = mktempdir()
        before = smoke_repository_files(ROOT)
        directory = smoke_run(EV_SCRIPT, session_config, root)
        @test smoke_repository_files(ROOT) == before
        summary = ev_smoke_checks(directory, root, session_config, departures)
        ev_summary_checks(summary, config)
        # The committed configs list v2-T-tau6000 and v2-y-tau6000 (EV15).
        @test length(config["comparison"]["exit_T_ids"]) + length(config["comparison"]["exit_y_ids"]) == 2
        @test get(summary, "exit_readings", nothing) == ev_expected_exit_readings(config)
        nominal_β[label] = summary["nominal"]["beta"]
    end
    @test length(nominal_β) == 2
    # Round-off only (EV10).
    length(nominal_β) == 2 && @test nominal_β["rival, r_p halved"] ≈ 4 * nominal_β["stated inputs, smoke config"] rtol = 1.0e-14

    @testset "exit readings of question 3 (b), on a synthetic reference file" begin
        # Synthetic readings that exercise what v2-T-tau6000 and v2-y-tau6000 do not: one T
        # reading within atol of 1, one only within rtol of 1, and a y reading farther than
        # atol from y_feed.
        directory = mktempdir()
        readings = [
            ev_synthetic_entry("ev16-T-tau6000", "T/T0 at the column exit", 1.004, 0.0059, 0.0),
            ev_synthetic_entry("ev16-T-rtol-tau6000", "T/T0 at the column exit", 1.01, 0.0, 0.02),
            ev_synthetic_entry("ev16-y-tau6000", "y_CO2 at the column exit", 0.1497, 0.00024, 0.0),
        ]
        reference_file = ev_reference_file(directory, Dict{String, Any}(), readings)
        config = TOML.parsefile(smoke_session_config(EV_SMOKE_CONFIG))
        config["case"]["reference_file"] = reference_file
        config["comparison"]["exit_T_ids"] = ["ev16-T-tau6000", "ev16-T-rtol-tau6000"]
        config["comparison"]["exit_y_ids"] = ["ev16-y-tau6000"]
        session_config = ev_write_config(config, basename(EV_SMOKE_CONFIG))
        root = mktempdir()
        before = smoke_repository_files(ROOT)
        run_directory = smoke_run(EV_SCRIPT, session_config, root)
        @test smoke_repository_files(ROOT) == before
        summary = ev_smoke_checks(run_directory, root, session_config, Dict{String, Any}[])
        ev_summary_checks(summary, config)

        # SS1 takes T/T0 = 1 (derivation Sec. 3.5) and y_CO2 = y_feed (Sec. 3.4); agreement
        # is the two-sided rule of test/reference/README.md.
        y_feed = haghpanah2013_parameters().operating.y_feed
        entries = Dict(e.id => e for e in load_reference(reference_file))
        # (id, quantity, assumed value), T ids first, each list in its config order.
        expected = [
            ("ev16-T-tau6000", "T/T0", 1.0), ("ev16-T-rtol-tau6000", "T/T0", 1.0), ("ev16-y-tau6000", "y_CO2", y_feed),
        ]
        agrees(e::ReferenceEntry, assumed::Real) = abs(assumed - e.value) <= e.atol + e.rtol * abs(e.value)
        # The premise: both outcomes, and the rtol term, are exercised.
        @test [agrees(entries[id], assumed) for (id, _, assumed) in expected] == [true, true, false]
        @test !(abs(1.0 - entries["ev16-T-rtol-tau6000"].value) <= entries["ev16-T-rtol-tau6000"].atol)
        recorded = get(summary, "exit_readings", [])
        @test length(recorded) == length(expected)
        for (r, (id, quantity, assumed)) in zip(recorded, expected)
            e = entries[id]
            @test r == Dict{String, Any}(
                "reference_id" => id, "quantity" => quantity, "value" => e.value, "atol" => e.atol, "rtol" => e.rtol,
                "obtained" => e.obtained, "assumed" => assumed, "agrees" => agrees(e, assumed),
            )
        end
    end
end
