# IP6 of docs/plans/mpc-official-runs.md, Sec. 3.7 (amendment of 2026-12-19: `map_lookup`
# in src/plant/uss_map.jl): the u_ss(d) map of map.csv (Sec. 10 format) read by
# `read_uss_map` and looked up by `map_lookup`, on synthetic maps written here under
# mktempdir(). The node values are a bilinear field v = a + b y + c f + d y f, which
# bilinear interpolation reproduces exactly, so every expected value is that closed form
# or a node value written here. Nothing reads results/ and nothing in the repository changes.
#
# Interfaces these tests fix, where the plan names none:
# - `read_uss_map(path) -> UssMap` (fields `y_feed`, `flow_factor`, sorted axes; `t_ads`,
#   `P_I`, Dicts of target => [iy, jf] matrices in s and Pa; `pending`, the pending targets).
# - `map_lookup(uss_map, y_feed, flow_factor; target = "t2") -> (; t_ads, P_I, clamped)`.
using CO2CaptureAdsorptionModels
using ForwardDiff: ForwardDiff
using Test

if !@isdefined(UM_HEADER)
    # Plan Sec. 10, verbatim in its order: node, y_feed, flow_factor, then per target t1,
    # t2 the target, t_ads (s), P_I (Pa), Re, Pu, Re resolution and four flags, then t2_pending.
    const UM_HEADER = "node,y_feed,flow_factor," *
        "Pu_target_t1,t_ads_t1_s,P_I_t1_Pa,Re_t1,Pu_t1,Re_resolution_t1,unreachable_t1,on_bound_t1,jump_t1,non_monotone_t1," *
        "Pu_target_t2,t_ads_t2_s,P_I_t2_Pa,Re_t2,Pu_t2,Re_resolution_t2,unreachable_t2,on_bound_t2,jump_t2,non_monotone_t2," *
        "t2_pending"
    # Non-uniform axes, as the 7a axes are (the relation's table values and one node beyond each end).
    const UM_Y = [0.1, 0.12, 0.15, 0.2]
    const UM_F = [0.5, 0.8, 1.1]
    # Coefficients (a, b, c, d) of v = a + b y + c f + d y f: t_ads in s, P_I in Pa; t2's differ from t1's.
    const UM_T = Dict("t1" => (40.0, 100.0, 20.0, 50.0), "t2" => (41.0, 90.0, 25.0, 40.0))
    const UM_P = Dict("t1" => (30000.0, 1.0e5, 1.0e4, 2.0e4), "t2" => (31000.0, 9.0e4, 1.2e4, 1.0e4))
end

"""
    um_field(coefficients::NTuple{4, Real}, y::Real, f::Real) -> Real

The bilinear field a + b y + c f + d y f at (y, f).
"""
um_field(coefficients::NTuple{4, Real}, y::Real, f::Real) =
    coefficients[1] + coefficients[2] * y + coefficients[3] * f + coefficients[4] * y * f

"""
    um_row(i::Integer, j::Integer; t2_pending::Bool = false) -> Vector{String}

The map.csv fields of node (i, j): the bilinear t_ads and P_I of each target at the
node, and placeholder Re, Pu, resolution and flags; t2's fields empty if `t2_pending`.
"""
function um_row(i::Integer, j::Integer; t2_pending::Bool = false)
    y, f = UM_Y[i], UM_F[j]
    fields = ["y$(i)_f$(j)", string(y), string(f)]
    for t in ("t1", "t2")
        if t == "t2" && t2_pending
            append!(fields, fill("", 10))
        else
            append!(
                fields, [
                    "0.9", string(um_field(UM_T[t], y, f)), string(um_field(UM_P[t], y, f)), "0.85", "0.9", "1.0e-6",
                    "false", "false", "false", "false",
                ],
            )
        end
    end
    push!(fields, string(t2_pending))
    return fields
end

"""
    um_write(path::AbstractString, rows::AbstractVector; header::AbstractString = UM_HEADER, comments::AbstractVector{<:AbstractString} = ["# report_run = test", "# units: t_ads s, P_I Pa"]) -> String

Write a map.csv with the comment lines, the header and one line per row (fields joined
by commas) to `path` and return `path`.
"""
function um_write(
        path::AbstractString, rows::AbstractVector; header::AbstractString = UM_HEADER,
        comments::AbstractVector{<:AbstractString} = ["# report_run = test", "# units: t_ads s, P_I Pa"],
    )
    write(path, join([comments; header; [join(r, ',') for r in rows]] .* "\n"))
    return path
end

"""
    um_grid_rows(; t2_pending::Bool = false) -> Vector{Vector{String}}

Every node's row, ordered by y_feed then flow_factor.
"""
um_grid_rows(; t2_pending::Bool = false) = [um_row(i, j; t2_pending) for i in eachindex(UM_Y) for j in eachindex(UM_F)]

@testset "IP6 (a) map_lookup reproduces every node [mpc-official-runs plan, Sec. 3.7, Sec. 10]" begin
    mktempdir() do dir
        m = read_uss_map(um_write(joinpath(dir, "map.csv"), um_grid_rows()))
        @test m.y_feed == UM_Y && m.flow_factor == UM_F
        @test isempty(m.pending)
        for t in ("t1", "t2"), (i, y) in enumerate(UM_Y), (j, f) in enumerate(UM_F)
            r = map_lookup(m, y, f; target = t)
            # Exact: at a node the weights are 0 and 1.
            @test r.t_ads == um_field(UM_T[t], y, f)
            @test r.P_I == um_field(UM_P[t], y, f)
            @test r.clamped === false
        end
        # The default target is t2 (Sec. 10).
        @test map_lookup(m, UM_Y[2], UM_F[3]).t_ads == um_field(UM_T["t2"], UM_Y[2], UM_F[3])
    end
end

@testset "IP6 (b) map_lookup is bilinear between nodes [mpc-official-runs plan, Sec. 3.7]" begin
    mktempdir() do dir
        m = read_uss_map(um_write(joinpath(dir, "map.csv"), um_grid_rows()))
        # Cell midpoints, points on internal edges (y or f a node value) and general interior points.
        points = [
            ((UM_Y[1] + UM_Y[2]) / 2, (UM_F[1] + UM_F[2]) / 2), ((UM_Y[3] + UM_Y[4]) / 2, (UM_F[2] + UM_F[3]) / 2),
            (UM_Y[2], 0.65), (0.17, UM_F[2]), (0.113, 0.97), (0.19, 0.52),
        ]
        for t in ("t1", "t2"), (y, f) in points
            r = map_lookup(m, y, f; target = t)
            # rtol: round-off of four weighted products at O(1e2) s and O(1e4) Pa.
            @test r.t_ads ≈ um_field(UM_T[t], y, f) rtol = 1.0e-12
            @test r.P_I ≈ um_field(UM_P[t], y, f) rtol = 1.0e-12
            @test r.clamped === false
        end
    end
end

@testset "IP6 (c) map_lookup clamps each coordinate outside the grid [mpc-official-runs plan, Sec. 3.7, Sec. 10]" begin
    mktempdir() do dir
        m = read_uss_map(um_write(joinpath(dir, "map.csv"), um_grid_rows()))
        y_lo, y_hi, f_lo, f_hi = first(UM_Y), last(UM_Y), first(UM_F), last(UM_F)
        cases = [
            ((0.05, 0.9), (y_lo, 0.9)), ((0.3, 0.9), (y_hi, 0.9)), ((0.13, 0.2), (0.13, f_lo)), ((0.13, 1.5), (0.13, f_hi)),
            ((0.0, 0.0), (y_lo, f_lo)), ((0.0, 2.0), (y_lo, f_hi)), ((1.0, 0.0), (y_hi, f_lo)), ((1.0, 2.0), (y_hi, f_hi)),
        ]
        for t in ("t1", "t2"), (outside, inside) in cases
            r = map_lookup(m, outside...; target = t)
            # The closed-form field at the clamped point; rtol as in (b).
            @test r.t_ads ≈ um_field(UM_T[t], inside...) rtol = 1.0e-12
            @test r.P_I ≈ um_field(UM_P[t], inside...) rtol = 1.0e-12
            @test r.clamped === true
            @test map_lookup(m, inside...; target = t).clamped === false
        end
        # On the edges exactly: not clamped.
        for (y, f) in ((y_lo, 0.9), (y_hi, 0.9), (0.13, f_lo), (0.13, f_hi), (y_hi, f_hi))
            @test map_lookup(m, y, f; target = "t1").clamped === false
        end
    end
end

@testset "IP6 (d) refusals of map_lookup and read_uss_map [mpc-official-runs plan, Sec. 10]" begin
    mktempdir() do dir
        pending = read_uss_map(um_write(joinpath(dir, "pending.csv"), um_grid_rows(; t2_pending = true)))
        @test pending.pending == ["t2"]
        # Refused because t2 was pending, not as an unknown target.
        for call in (() -> map_lookup(pending, 0.13, 0.9), () -> map_lookup(pending, 0.13, 0.9; target = "t2"))
            @test_throws ArgumentError call()
            @test occursin(
                "pending", try
                    call()
                    ""
                catch error
                    sprint(showerror, error)
                end
            )
        end
        @test map_lookup(pending, UM_Y[1], UM_F[1]; target = "t1").t_ads == um_field(UM_T["t1"], UM_Y[1], UM_F[1])
        m = read_uss_map(um_write(joinpath(dir, "map.csv"), um_grid_rows()))
        @test_throws ArgumentError map_lookup(m, 0.13, 0.9; target = "t3")
        @test_throws ArgumentError map_lookup(m, NaN, 0.9)
        @test_throws ArgumentError map_lookup(m, 0.13, Inf)

        rows = um_grid_rows()
        refusals = [
            ("missing node", um_write(joinpath(dir, "missing.csv"), rows[2:end]), "rows for a grid"),
            ("duplicated node", um_write(joinpath(dir, "duplicate.csv"), [rows[1:(end - 1)]; [rows[1]]]), "appears twice"),
            (
                "wrong header", um_write(joinpath(dir, "header.csv"), rows; header = replace(UM_HEADER, "t_ads_t1_s" => "t_ads_t1")),
                "header is not",
            ),
            (
                "mixed t2_pending",
                um_write(joinpath(dir, "mixed.csv"), [um_grid_rows(; t2_pending = true)[1:6]; um_grid_rows()[7:end]]),
                "t2_pending must be",
            ),
            (
                "t2 column with t2_pending", um_write(joinpath(dir, "nonempty.csv"), [[r[1:(end - 1)]; "true"] for r in rows]),
                "needs it empty",
            ),
            ("empty t1 column", um_write(joinpath(dir, "empty.csv"), [[r[1:4]; ""; r[6:end]] for r in rows]), "t_ads_t1_s"),
            ("unparsable value", um_write(joinpath(dir, "parse.csv"), [[r[1:4]; "abc"; r[6:end]] for r in rows]), "not a finite number"),
            ("flag not true or false", um_write(joinpath(dir, "flag.csv"), [[r[1:9]; "yes"; r[11:end]] for r in rows]), "not true or false"),
            (
                "node label against its axis indices",
                um_write(joinpath(dir, "label.csv"), [[k == 1 ? "y9_f9" : r[1]; r[2:end]] for (k, r) in enumerate(rows)]),
                "axis indices give",
            ),
            ("row with a field missing", um_write(joinpath(dir, "fields.csv"), [r[1:(end - 1)] for r in rows]), "fields for"),
            # Sec. 10's fields never need quoting; a quoted field is refused, not read as the writer's csv_cell would mean it.
            (
                "quoted field",
                um_write(joinpath(dir, "quoted.csv"), [[k == 1 ? "\"$(r[1])\"" : r[1]; r[2:end]] for (k, r) in enumerate(rows)]),
                "quoted fields are not part",
            ),
            ("carriage return inside a line", um_write(joinpath(dir, "cr.csv"), [[r[1:4]; "\r" * r[5]; r[6:end]] for r in rows]), "carriage return"),
            # A node without a point (t_ads and P_I both empty) is refused, the node and target named
            # (agreed with the MPC session, 2026-12-20).
            (
                "node without a point",
                um_write(joinpath(dir, "nopoint.csv"), [k == 2 ? [r[1:4]; ""; ""; r[7:end]] : r for (k, r) in enumerate(rows)]),
                "target t1 has no point at 1 node(s), which cannot be interpolated: $(rows[2][1]) (y_feed $(rows[2][2]), flow_factor $(rows[2][3]))",
            ),
        ]
        for (what, path, reason) in refusals
            message = try
                read_uss_map(path)
                ""
            catch error
                error isa ArgumentError ? sprint(showerror, error) : "not an ArgumentError: $error"
            end
            @test occursin(reason, message)
        end
    end
end

@testset "IP6 (e) map_lookup is type-stable and generic [julia-code.md; mpc-official-runs plan, Sec. 3.7]" begin
    mktempdir() do dir
        m = read_uss_map(um_write(joinpath(dir, "map.csv"), um_grid_rows()))
        @test (@inferred map_lookup(m, 0.13, 0.9; target = "t1")).clamped === false
        y, f = 0.137, 0.71
        for t in ("t1", "t2")
            (a, b, c, d) = UM_T[t]
            # Inside a grid cell the field is bilinear, so ∂t_ads/∂y = b + d f.
            slope = ForwardDiff.derivative(z -> map_lookup(m, z, f; target = t).t_ads, y)
            @test slope ≈ b + d * f rtol = 1.0e-12
            (a, b, c, d) = UM_P[t]
            slope = ForwardDiff.derivative(z -> map_lookup(m, y, z; target = t).P_I, f)
            @test slope ≈ c + d * y rtol = 1.0e-12
        end
    end
end

@testset "IP6 (f) read_uss_map accepts CRLF line endings [mpc-official-runs plan, Sec. 10]" begin
    mktempdir() do dir
        lf = um_write(joinpath(dir, "lf.csv"), um_grid_rows())
        crlf = joinpath(dir, "crlf.csv")
        # A tracked snapshot checked out with CRLF endings holds the same map.
        write(crlf, replace(read(lf, String), "\n" => "\r\n"))
        a, b = read_uss_map(lf), read_uss_map(crlf)
        @test (b.y_feed, b.flow_factor, b.t_ads, b.P_I, b.pending) == (a.y_feed, a.flow_factor, a.t_ads, a.P_I, a.pending)
        @test b.t_ads["t1"][2, 3] == um_field(UM_T["t1"], UM_Y[2], UM_F[3])
    end
end
