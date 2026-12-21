# The u_ss(d) map of item 7a (docs/plans/mpc-official-runs.md, Sec. 3.7 and its amendment
# of 2026-12-19; Sec. 10, the format agreed with the MPC session): map.csv, written by
# experiments/iso_purity_report.jl, read into a rectangular node grid in (y_feed,
# flow_factor), and the decision at a feed by bilinear interpolation, each coordinate
# clamped to the grid outside it. Used by the January config tool and the harness's
# baseline rung. y_feed and the flow factor are dimensionless, t_ads in s, P_I in Pa.

# The columns of map.csv, plan Sec. 10, in order.
const USS_MAP_TARGETS = ("t1", "t2")
const USS_MAP_TARGET_COLUMNS = (
    "Pu_target", "t_ads", "P_I", "Re", "Pu", "Re_resolution", "unreachable", "on_bound", "jump", "non_monotone",
)
const USS_MAP_FLAGS = ("unreachable", "on_bound", "jump", "non_monotone")

"""
    uss_map_column(name::AbstractString, target::AbstractString) -> String

The map.csv column of the quantity `name` for `target`: `t_ads_<t>_s`, `P_I_<t>_Pa`,
otherwise `<name>_<t>` (plan Sec. 10).
"""
function uss_map_column(name::AbstractString, target::AbstractString)
    name == "t_ads" && return "t_ads_$(target)_s"
    name == "P_I" && return "P_I_$(target)_Pa"
    return "$(name)_$target"
end

"""
    USS_MAP_HEADER -> Vector{String}

The header of map.csv (plan Sec. 10): `node`, `y_feed`, `flow_factor`, the column set of
each target `t1`, `t2` (`USS_MAP_TARGET_COLUMNS`), then `t2_pending`.
"""
const USS_MAP_HEADER = [
    "node"; "y_feed"; "flow_factor";
    [uss_map_column(name, t) for t in USS_MAP_TARGETS for name in USS_MAP_TARGET_COLUMNS]; "t2_pending"
]

"""
    UssMap{T <: Real}

The u_ss(d) map of map.csv (plan Sec. 10): the sorted node axes `y_feed` and
`flow_factor` (1), and per target that was not pending (`"t1"`, `"t2"`) the nodes'
`t_ads` (s) and `P_I` (Pa) as matrices indexed [y_feed index, flow_factor index];
`pending`, the targets written pending (the t2 columns empty, `t2_pending = true`).
"""
struct UssMap{T <: Real}
    y_feed::Vector{T}
    flow_factor::Vector{T}
    t_ads::Dict{String, Matrix{T}}
    P_I::Dict{String, Matrix{T}}
    pending::Vector{String}
end

"""
    uss_map_number(text::AbstractString, where_::AbstractString) -> Float64

The finite number `text`, or an `ArgumentError` naming `where_` (file, line, column) and the text.
"""
function uss_map_number(text::AbstractString, where_::AbstractString)
    value = tryparse(Float64, text)
    (value !== nothing && isfinite(value)) || throw(ArgumentError("$where_: $(repr(text)) is not a finite number"))
    return value
end

"""
    read_uss_map(path::AbstractString) -> UssMap{Float64}

The map in the map.csv at `path` (plan Sec. 10), skipping the lines that start with `#`
(the report's comment lines, and a tracked snapshot's). Parsed without a CSV package;
the fields are numbers, `true`, `false`, node labels or empty, so none needs quoting: a
line holding a double quote is refused rather than read differently from the writer's
quoting. Lines may end in LF or CRLF; a carriage return elsewhere is refused. Checks, with an
`ArgumentError` naming the line, column and value: the header is Sec. 10's exactly; each
row has one field per column; `t2_pending` is `true` or `false`, the same in every row;
the t2 columns are all empty if and only if it is `true`; every t1 column, and every t2
column when not pending, holds a finite number or flag (`true`, `false`), except
`Re_resolution_<t>`, which may be empty where the chosen point has no resolution
(`lower_end_feasible` or unreachable, M2 undefined): a departure from Sec. 10, which lists
the column with no empty case, still to be agreed with the MPC session; the rows form a full rectangular
grid of at least 2 × 2 nodes with every node once; and each `node` label is `y<i>_f<j>`
with the node's indices on the sorted axes.

Ref: [mpc-official-runs plan, Sec. 10]
"""
function read_uss_map(path::AbstractString)
    isfile(path) || throw(ArgumentError("no map.csv at $path"))
    # readlines drops "\n" and "\r\n" alike: CRLF endings (a snapshot checked out on Windows) read as LF.
    lines = readlines(path)
    for (n, l) in enumerate(lines)
        occursin('"', l) &&
            throw(ArgumentError("$path line $n: quoted fields are not part of the Sec. 10 format (no field needs quoting)"))
        occursin('\r', l) && throw(ArgumentError("$path line $n: a carriage return inside the line"))
    end
    numbered = [(n, l) for (n, l) in enumerate(lines) if !startswith(l, "#")]
    isempty(numbered) && throw(ArgumentError("$path has no header"))
    (header_line, header) = first(numbered)
    split(header, ',') == USS_MAP_HEADER ||
        throw(ArgumentError("$path line $header_line: the header is not that of plan Sec. 10: $(repr(header))"))
    column = Dict(name => k for (k, name) in enumerate(USS_MAP_HEADER))
    rows = Tuple{Int, Vector{String}}[]
    for (n, line) in numbered[2:end]
        fields = String.(split(line, ','; keepempty = true))
        length(fields) == length(USS_MAP_HEADER) ||
            throw(ArgumentError("$path line $n has $(length(fields)) fields for $(length(USS_MAP_HEADER)) columns"))
        push!(rows, (n, fields))
    end
    isempty(rows) && throw(ArgumentError("$path has no rows"))
    flags = unique(fields[column["t2_pending"]] for (_, fields) in rows)
    (length(flags) == 1 && only(flags) in ("true", "false")) ||
        throw(ArgumentError("$path: t2_pending must be one of true or false in every row, got $(repr(flags))"))
    pending = only(flags) == "true" ? ["t2"] : String[]
    read_targets = [t for t in USS_MAP_TARGETS if !(t in pending)]
    at = (n::Integer, name::AbstractString) -> "$path line $n, column $name"
    # A node without a point (no recorded evaluation passing M1) has its t_ads and P_I fields
    # empty; such a map is refused, naming every such node and target, so that the refusal can
    # be put to the user as it stands (agreed with the MPC session, 2026-12-20).
    for t in read_targets
        gaps = [
            "$(fields[column["node"]]) (y_feed $(fields[column["y_feed"]]), flow_factor $(fields[column["flow_factor"]]))"
                for (_, fields) in rows
                if isempty(fields[column[uss_map_column("t_ads", t)]]) && isempty(fields[column[uss_map_column("P_I", t)]])
        ]
        isempty(gaps) || throw(
            ArgumentError("$path: target $t has no point at $(length(gaps)) node(s), which cannot be interpolated: $(join(gaps, "; "))"),
        )
    end
    for (n, fields) in rows, t in USS_MAP_TARGETS, name in USS_MAP_TARGET_COLUMNS
        c = uss_map_column(name, t)
        text = fields[column[c]]
        if t in pending
            isempty(text) || throw(ArgumentError("$(at(n, c)): $(repr(text)) where t2_pending = true needs it empty"))
        elseif name in USS_MAP_FLAGS
            text in ("true", "false") || throw(ArgumentError("$(at(n, c)): $(repr(text)) is not true or false"))
        elseif !(name == "Re_resolution" && isempty(text))
            uss_map_number(text, at(n, c))
        end
    end
    y = [uss_map_number(fields[column["y_feed"]], at(n, "y_feed")) for (n, fields) in rows]
    f = [uss_map_number(fields[column["flow_factor"]], at(n, "flow_factor")) for (n, fields) in rows]
    y_axis, f_axis = sort!(unique(y)), sort!(unique(f))
    (length(y_axis) >= 2 && length(f_axis) >= 2) ||
        throw(ArgumentError("$path: $(length(y_axis)) y_feed and $(length(f_axis)) flow_factor values; bilinear interpolation needs at least 2 of each"))
    length(rows) == length(y_axis) * length(f_axis) || throw(
        ArgumentError("$path: $(length(rows)) rows for a grid of $(length(y_axis)) y_feed by $(length(f_axis)) flow_factor nodes"),
    )
    seen = falses(length(y_axis), length(f_axis))
    t_ads = Dict(t => fill(NaN, length(y_axis), length(f_axis)) for t in read_targets)
    P_I = Dict(t => fill(NaN, length(y_axis), length(f_axis)) for t in read_targets)
    for (r, (n, fields)) in enumerate(rows)
        i, j = searchsortedfirst(y_axis, y[r]), searchsortedfirst(f_axis, f[r])
        seen[i, j] && throw(ArgumentError("$path line $n: node (y_feed $(y[r]), flow_factor $(f[r])) appears twice"))
        seen[i, j] = true
        fields[column["node"]] == "y$(i)_f$(j)" || throw(
            ArgumentError("$(at(n, "node")): $(repr(fields[column["node"]])), the node's axis indices give \"y$(i)_f$(j)\""),
        )
        for t in read_targets
            t_ads[t][i, j] = parse(Float64, fields[column[uss_map_column("t_ads", t)]])
            P_I[t][i, j] = parse(Float64, fields[column[uss_map_column("P_I", t)]])
        end
    end
    return UssMap{Float64}(y_axis, f_axis, t_ads, P_I, pending)
end

"""
    uss_map_interval(axis::AbstractVector{<:Real}, x::Real) -> Int

The index i of the axis interval [axis[i], axis[i + 1]] holding `x`, which lies within
the axis: the last interval at the upper end.
"""
uss_map_interval(axis::AbstractVector{<:Real}, x::Real) = min(searchsortedlast(axis, x), length(axis) - 1)

"""
    map_lookup(uss_map::UssMap, y_feed::Real, flow_factor::Real; target::AbstractString = "t2") -> NamedTuple{(:t_ads, :P_I, :clamped)}

The decision of the map for `target` at the feed (`y_feed`, `flow_factor`, both 1):
`t_ads` (s) and `P_I` (Pa) by bilinear interpolation over the rectangular node grid,
after clamping each coordinate to its axis's range; `clamped`, whether either coordinate
lay outside it (a coordinate on an edge is not clamped). With y_c, f_c the clamped
coordinates in the cell [y_i, y_{i+1}] × [f_j, f_{j+1}], w_y = (y_c − y_i)/(y_{i+1} − y_i)
and w_f likewise, v = (1 − w_y)(1 − w_f) v[i, j] + w_y (1 − w_f) v[i+1, j] +
(1 − w_y) w_f v[i, j+1] + w_y w_f v[i+1, j+1]. A flagged node's values are used as they
are; the flags are for the review of Sec. 3.7. Generic in the coordinates' number type.
`ArgumentError` for a target written pending (Sec. 10), an unknown target and a
non-finite coordinate.

Ref: [mpc-official-runs plan, Sec. 3.7 (bilinear, clamped), Sec. 10]
"""
function map_lookup(uss_map::UssMap, y_feed::Real, flow_factor::Real; target::AbstractString = "t2")
    target in uss_map.pending &&
        throw(ArgumentError("target $target was pending when map.csv was written; it has no values"))
    haskey(uss_map.t_ads, target) ||
        throw(ArgumentError("unknown target $(repr(target)); the map has $(sort!(collect(keys(uss_map.t_ads))))"))
    (isfinite(y_feed) && isfinite(flow_factor)) ||
        throw(ArgumentError("feed (y_feed $y_feed, flow_factor $flow_factor), both 1, must be finite"))
    ys, fs = uss_map.y_feed, uss_map.flow_factor
    y, f = clamp(y_feed, first(ys), last(ys)), clamp(flow_factor, first(fs), last(fs))
    clamped = y != y_feed || f != flow_factor
    i, j = uss_map_interval(ys, y), uss_map_interval(fs, f)
    w_y = (y - ys[i]) / (ys[i + 1] - ys[i])
    w_f = (f - fs[j]) / (fs[j + 1] - fs[j])
    bilinear = (v::AbstractMatrix{<:Real}) -> begin
        (1 - w_y) * (1 - w_f) * v[i, j] + w_y * (1 - w_f) * v[i + 1, j] + (1 - w_y) * w_f * v[i, j + 1] +
            w_y * w_f * v[i + 1, j + 1]
    end
    return (; t_ads = bilinear(uss_map.t_ads[target]), P_I = bilinear(uss_map.P_I[target]), clamped)
end
