# The baseline rung (docs/plans/mpc-closed-loop-harness.md, amendment 3 of 2026-12-30, with the
# changes 8 and details 9 of 2026-12-31): the two-layer baseline of the ESCAPE ladder, the
# steady-state map u_ss(d) of the official-runs plan's item 7a applied once per cycle. The
# map is read from a tracked snapshot pair (tools/uss_map_snapshot.jl): the report's map.csv
# under `# snapshot` lines, and the P_I level of each node at the target. y_feed and the flow
# factor are dimensionless, t_ads in s, P_I in Pa, v_feed in m s⁻¹.

"""
    USS_SNAPSHOT_PREFIX -> String

The start of a snapshot file's header lines: `# snapshot: <note>` or `# snapshot <key> = <value>`.
"""
const USS_SNAPSHOT_PREFIX = "# snapshot"

"""
    uss_snapshot_text(entries::AbstractVector{<:Pair}, body::AbstractString; note::AbstractString) -> String

A snapshot file: the line `# snapshot: <note>`, one line `# snapshot <key> = <value>` per
entry in order, the line `# snapshot body_sha256 = <SHA-256 of body>`, then `body`
unchanged. `ArgumentError` for a key that is not a word or is `body_sha256`, or a value or
note holding a line break.
"""
function uss_snapshot_text(entries::AbstractVector{<:Pair}, body::AbstractString; note::AbstractString)
    occursin('\n', note) && throw(ArgumentError("the snapshot note $(repr(note)) holds a line break"))
    lines = ["$USS_SNAPSHOT_PREFIX: $note"]
    for (key, value) in entries
        k, v = string(key), string(value)
        (occursin(r"^\w+$", k) && k != "body_sha256") || throw(ArgumentError("snapshot key $(repr(k)) must be a word other than body_sha256"))
        occursin('\n', v) && throw(ArgumentError("snapshot value $(repr(v)) of $k holds a line break"))
        push!(lines, "$USS_SNAPSHOT_PREFIX $k = $v")
    end
    push!(lines, "$USS_SNAPSHOT_PREFIX body_sha256 = $(bytes2hex(sha256(body)))")
    return join(lines .* "\n") * body
end

"""
    uss_snapshot_parts(path::AbstractString) -> NamedTuple{(:entries, :body)}

The header entries (`Dict` of key => value text) and the body of the snapshot file at
`path` (`uss_snapshot_text`): the body is everything after the leading `# snapshot` lines.
`ArgumentError` naming the file for no such file, a header without `body_sha256`, a header
line of neither form, and a body whose SHA-256 is not the header's (the file changed after
it was written).
"""
function uss_snapshot_parts(path::AbstractString)
    isfile(path) || throw(ArgumentError("no snapshot file at $path"))
    text = read(path, String)
    entries = Dict{String, String}()
    position = firstindex(text)
    while startswith(SubString(text, position), USS_SNAPSHOT_PREFIX)
        stop = findnext('\n', text, position)
        stop === nothing && throw(ArgumentError("$path: the snapshot header does not end in a line break"))
        line = text[position:prevind(text, stop)]
        m = match(r"^# snapshot (\w+) = (.*)$", line)
        if m !== nothing
            entries[m.captures[1]] = m.captures[2]
        elseif !startswith(line, "$USS_SNAPSHOT_PREFIX: ")
            throw(ArgumentError("$path: $(repr(line)) is not a snapshot header line"))
        end
        position = nextind(text, stop)
    end
    body = text[position:end]
    haskey(entries, "body_sha256") || throw(ArgumentError("$path: the snapshot header has no body_sha256"))
    actual = bytes2hex(sha256(body))
    actual == entries["body_sha256"] || throw(
        ArgumentError(
            "$path: the body's SHA-256 $actual is not the header's body_sha256 $(entries["body_sha256"]); the file " *
                "changed after tools/uss_map_snapshot.jl wrote it",
        ),
    )
    return (; entries, body)
end

"""
    uss_snapshot_entry(parts::NamedTuple, key::AbstractString, path::AbstractString) -> String

The header entry `key` of the snapshot `parts` of the file at `path`, or an
`ArgumentError` naming both.
"""
function uss_snapshot_entry(parts::NamedTuple, key::AbstractString, path::AbstractString)
    haskey(parts.entries, key) || throw(ArgumentError("$path: the snapshot header has no $key"))
    return parts.entries[key]
end

"""
    read_uss_snapshot(map_path::AbstractString, levels_path::AbstractString) -> NamedTuple{(:uss_map, :levels, :target, :source_run, :v_feed_reference)}

The snapshot pair written by tools/uss_map_snapshot.jl (harness plan amendment 3, change 8
(B), detail 9 (b)): `uss_map`, `read_uss_map` of the map file (which skips its `#` lines);
`levels`, the P_I level of each node [y_feed index, flow_factor index] at `target` (a
matrix of `Int`); `source_run`, the report's run ID; `v_feed_reference` (m s⁻¹), the
velocity the map's flow factors multiply. `ArgumentError` naming the file for a body not
matching its header's SHA-256 (`uss_snapshot_parts`), a missing header entry, two files of
different source runs, a reference v_feed that is not positive and finite, a levels body
whose header is not `node,P_I_level`, a level that is not an integer, and a node missing,
repeated or not of the map.
"""
function read_uss_snapshot(map_path::AbstractString, levels_path::AbstractString)
    map_parts = uss_snapshot_parts(map_path)
    level_parts = uss_snapshot_parts(levels_path)
    source_run = uss_snapshot_entry(map_parts, "source_run", map_path)
    other_run = uss_snapshot_entry(level_parts, "source_run", levels_path)
    source_run == other_run || throw(
        ArgumentError("the snapshot map $map_path is of $source_run and the levels $levels_path of $other_run; both must be of one report"),
    )
    text = uss_snapshot_entry(map_parts, "v_feed_reference_m_s", map_path)
    v_feed_reference = tryparse(Float64, text)
    (v_feed_reference !== nothing && isfinite(v_feed_reference) && v_feed_reference > 0) ||
        throw(ArgumentError("$map_path: v_feed_reference_m_s = $(repr(text)) must be a positive finite velocity (m s⁻¹)"))
    target = uss_snapshot_entry(level_parts, "target", levels_path)
    uss_map = read_uss_map(map_path)
    lines = split(chomp(level_parts.body), '\n')
    (!isempty(lines) && first(lines) == "node,P_I_level") ||
        throw(ArgumentError("$levels_path: the levels header must be \"node,P_I_level\", got $(repr(isempty(lines) ? "" : first(lines)))"))
    n_y, n_f = length(uss_map.y_feed), length(uss_map.flow_factor)
    levels = fill(typemin(Int), n_y, n_f)
    for line in lines[2:end]
        fields = split(line, ',')
        length(fields) == 2 || throw(ArgumentError("$levels_path: $(repr(line)) is not node,P_I_level"))
        node, value = fields
        not_node = ArgumentError("$levels_path: node $(repr(node)) is not a node of the $n_y × $n_f map $map_path")
        m = match(r"^y(\d+)_f(\d+)$", node)
        m === nothing && throw(not_node)
        i, j = parse(Int, something(m.captures[1])), parse(Int, something(m.captures[2]))
        (1 <= i <= n_y && 1 <= j <= n_f) || throw(not_node)
        level = tryparse(Int, value)
        level === nothing && throw(ArgumentError("$levels_path: the level $(repr(value)) of $node is not an integer"))
        levels[i, j] == typemin(Int) || throw(ArgumentError("$levels_path: node $node appears twice"))
        levels[i, j] = level
    end
    absent = ["y$(i)_f$(j)" for i in 1:n_y for j in 1:n_f if levels[i, j] == typemin(Int)]
    isempty(absent) || throw(ArgumentError("$levels_path: no level for the map's nodes $(join(absent, ", "))"))
    return (; uss_map, levels, target = String(target), source_run = String(source_run), v_feed_reference)
end

"""
    BaselinePolicy{T <: Real} <: CyclePolicy

The baseline rung's policy (harness plan amendment 3): at its one decision point a cycle,
τ = 0, the decision `map_lookup(uss_map, ŷ, f̂; target)` at the feed of the last input
piece (Monte Carlo plan question 17 (a)), with f̂ the measured v_feed over `v_feed_reference`
(m s⁻¹); no controller model, search or estimator. Fields: `uss_map`, `levels` (the P_I
level per node at `target`), `target`, `v_feed_reference`.

    BaselinePolicy(snapshot::NamedTuple, operating::OperatingParameters; target::AbstractString) -> BaselinePolicy

From `read_uss_snapshot`'s result and the controller's `operating` parameters.
`ArgumentError` for a `target` other than the snapshot's levels target, a target written
pending, and an operating v_feed other than the snapshot's reference (the map's flow
factors would then be read against another velocity), naming both in m s⁻¹.
"""
struct BaselinePolicy{T <: Real} <: CyclePolicy
    uss_map::UssMap{T}
    levels::Matrix{Int}
    target::String
    v_feed_reference::T
end

function BaselinePolicy(snapshot::NamedTuple, operating::OperatingParameters; target::AbstractString)
    target == snapshot.target || throw(
        ArgumentError("target $(repr(target)) is not the snapshot's levels target $(repr(snapshot.target)) (source $(snapshot.source_run))"),
    )
    target in snapshot.uss_map.pending &&
        throw(ArgumentError("target $target was pending in the map of $(snapshot.source_run); it has no values"))
    haskey(snapshot.uss_map.t_ads, target) ||
        throw(ArgumentError("unknown target $(repr(target)) of the map of $(snapshot.source_run)"))
    operating.v_feed == snapshot.v_feed_reference || throw(
        ArgumentError(
            "the controller's operating v_feed = $(with_unit(operating.v_feed, "m s⁻¹")) is not the snapshot's reference " *
                "v_feed = $(with_unit(snapshot.v_feed_reference, "m s⁻¹")) (source $(snapshot.source_run)), which the map's " *
                "flow factors multiply",
        ),
    )
    T = eltype(snapshot.uss_map.y_feed)
    return BaselinePolicy{T}(snapshot.uss_map, snapshot.levels, String(target), T(snapshot.v_feed_reference))
end

"""
    map_cell(uss_map::UssMap, y_feed::Real, flow_factor::Real) -> NTuple{2, Int}

The indices (i, j) of the lower corner of the cell [y_i, y_{i+1}] × [f_j, f_{j+1}] that
`map_lookup` interpolates in at the feed, each coordinate clamped to its axis first.
"""
function map_cell(uss_map::UssMap, y_feed::Real, flow_factor::Real)
    ys, fs = uss_map.y_feed, uss_map.flow_factor
    y, f = clamp(y_feed, first(ys), last(ys)), clamp(flow_factor, first(fs), last(fs))
    return uss_map_interval(ys, y), uss_map_interval(fs, f)
end

"""
    level_span(levels::AbstractMatrix{<:Integer}, i::Integer, j::Integer) -> Int

`map_P_I_level_span`: the largest minus the smallest P_I level of the four corners of the
cell with lower corner (i, j) (decision pack Sec. 6; harness plan amendment 3, design 6).
"""
function level_span(levels::AbstractMatrix{<:Integer}, i::Integer, j::Integer)
    corners = (levels[i, j], levels[i + 1, j], levels[i, j + 1], levels[i + 1, j + 1])
    return Int(maximum(corners) - minimum(corners))
end

"""
    initial_baseline_state(policy::BaselinePolicy) -> NamedTuple{(:committed, :lookups)}

The policy state before the first cycle: no committed plan, no lookup.
"""
initial_baseline_state(policy::BaselinePolicy) = (; committed = nothing, lookups = NamedTuple[])

"""
    initial_plan(policy::BaselinePolicy, policy_state::NamedTuple, nominal::CycleDecision) -> CycleDecision

The previous cycle's committed plan, or `nominal` in the first cycle (rule 0, as every rung).
"""
initial_plan(policy::BaselinePolicy, policy_state::NamedTuple, nominal::CycleDecision) =
    policy_state.committed === nothing ? nominal : policy_state.committed

"""
    plan(policy::BaselinePolicy, policy_state::NamedTuple, observation::Observation) -> Tuple{CycleDecision, NamedTuple}

The map's decision at the feed of the last input piece of `observation` (ŷ its y_feed, f̂
its v_feed over `policy.v_feed_reference`), and the state with one lookup appended:
`(; cycle, point, y_feed, flow_factor, clamped, span, wall_s)`, with `span` the cell's
`level_span` and `wall_s` the lookup's wall time (s). `ArgumentError` naming the decision
point if the observation holds no input piece.

Ref: [mpc-closed-loop-harness plan, amendment 3 of 2026-12-30, design 2-3, 6; mpc-january-monte-carlo plan, Sec. 3.7, question 17 (a)]
"""
function plan(policy::BaselinePolicy, policy_state::NamedTuple, observation::Observation)
    isempty(observation.inputs) && throw(
        ArgumentError("cycle $(observation.cycle), decision point $(observation.point): no input piece, so no measured feed for the map"),
    )
    started = time_ns()
    feed = last(observation.inputs).feed
    y_feed, flow_factor = feed.y_feed, feed.v_feed / policy.v_feed_reference
    lookup = map_lookup(policy.uss_map, y_feed, flow_factor; target = policy.target)
    span = level_span(policy.levels, map_cell(policy.uss_map, y_feed, flow_factor)...)
    wall_s = (time_ns() - started) / 1.0e9
    record = (; cycle = observation.cycle, point = observation.point, y_feed, flow_factor, lookup.clamped, span, wall_s)
    return CycleDecision(lookup.t_ads, lookup.P_I), (; policy_state..., lookups = NamedTuple[policy_state.lookups; [record]])
end

"""
    end_cycle(policy::BaselinePolicy, policy_state::NamedTuple, record::CycleRecord, position::CyclePosition) -> NamedTuple

The state for the next cycle: the committed plan of `record` (the plan that ended
adsorption, or the initial plan if `source` is 0), the lookups kept.
"""
function end_cycle(policy::BaselinePolicy, policy_state::NamedTuple, record::CycleRecord, position::CyclePosition)
    committed = record.source == 0 ? record.initial : record.plans[record.source].plan
    return (; policy_state..., committed)
end
