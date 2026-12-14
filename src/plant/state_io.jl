# Plant interface, W11: plant states saved as raw Float64 records in write-once files
# (plan Sec. 2.11, B5; question 14 (a)), and read back bit for bit. One record holds a
# PlantState with device primaries in the order of `state_record`; a file holds whole
# records and nothing else. SI units throughout.

"""
    state_record_length(ncells::Integer) -> Int

The number of Float64 values in one saved state of a bed of `ncells` cells: 7N for the
bed and 9 for each of the three devices (`state_record`).
"""
state_record_length(ncells::Integer) = 7 * ncells + 9 * length(PLANT_DEVICES)

"""
    state_record(state::PlantState{Float64}) -> Vector{Float64}

The values of `state` in the order of a saved record: the bed's `P` (N, Pa), `y`
(2 × N, 1), `q` (2 × N, mol m⁻³), `T` (N, K) and `T_w` (N, K), each matrix column by
column (cell by cell, CO2 before N2); then, for each device of `PLANT_DEVICES`, `P_in`
(Pa), `T_in` (K), `y_in` (CO2, N2), `P_out` (Pa), `T_out` (K), `y_out` (CO2, N2) and `F`
(mol s⁻¹). `ArgumentError` for a state without device primaries, which does not restart
to round-off (plan Sec. 2.1, item 9).
"""
function state_record(state::PlantState{Float64})
    state.devices === nothing && throw(
        ArgumentError("a saved state needs its device primaries; this state has none (plan Sec. 2.1, item 9)"),
    )
    (; P, y, q, T, T_w) = state.bed
    record = Float64[P; vec(y); vec(q); T; T_w]
    for d in state.devices
        append!(record, (d.P_in, d.T_in, d.y_in..., d.P_out, d.T_out, d.y_out..., d.F))
    end
    return record
end

"""
    plant_state(record::AbstractVector{Float64}, ncells::Integer) -> PlantState{Float64}

The plant state of a saved `record` (`state_record`) of a bed of `ncells` cells.
`ArgumentError` naming both lengths unless the record has `state_record_length(ncells)`
values. No value is checked or changed (`set_state` checks them).
"""
function plant_state(record::AbstractVector{Float64}, ncells::Integer)
    N = Int(ncells)
    length(record) == state_record_length(N) || throw(
        ArgumentError("a state of $N cells has $(state_record_length(N)) values, the record $(length(record))"),
    )
    take = let k = Ref(0)
        (n::Integer) -> (r = record[(k[] + 1):(k[] + n)]; k[] += n; r)
    end
    P = take(N)
    y = reshape(take(2N), 2, N)
    q = reshape(take(2N), 2, N)
    T, T_w = take(N), take(N)
    devices = ntuple(length(PLANT_DEVICES)) do _
        v = take(9)
        DeviceState{Float64}(v[1], v[2], (v[3], v[4]), v[5], v[6], (v[7], v[8]), v[9])
    end
    return PlantState{Float64}(BedState{Float64}(P, y, q, T, T_w), devices)
end

"""
    write_states(run::Run, filename::AbstractString, states::AbstractVector{<:PlantState}) -> String

Write `states` as consecutive records (`state_record`), each value a little-endian
Float64, to the new file `filename` in the run directory with `write_output` (write-once)
and return its path. Every state must hold Float64 values and its device primaries, and
all must have the same number of cells; `ArgumentError` otherwise, naming the state, and
for no states. Plan Sec. 2.11, B5; question 14 (a).
"""
function write_states(run::Run, filename::AbstractString, states::AbstractVector{<:PlantState})
    isempty(states) && throw(ArgumentError("write_states needs at least one state, got none"))
    N = length(first(states).bed.P)
    values = Float64[]
    for (k, state) in enumerate(states)
        state isa PlantState{Float64} ||
            throw(ArgumentError("state $k holds $(eltype(state.bed.P)) values; saved states are Float64"))
        length(state.bed.P) == N ||
            throw(ArgumentError("state $k has $(length(state.bed.P)) cells, state 1 has $N"))
        append!(values, state_record(state))
    end
    return write_output(run, filename, collect(reinterpret(UInt8, htol.(values))))
end

"""
    read_state(path::AbstractString, record::Integer, ncells::Integer) -> PlantState{Float64}

The `record`-th state (from 1) of the state file at `path` written by `write_states`, for
a bed of `ncells` cells, bit for bit as written. `ArgumentError` naming the file if its
size is not a whole number of records of `ncells` cells, and naming the record and the
count if it lies outside the file.
"""
function read_state(path::AbstractString, record::Integer, ncells::Integer)
    bytes = 8 * state_record_length(ncells)
    size = filesize(path)
    size > 0 && size % bytes == 0 || throw(
        ArgumentError("$(repr(path)) has $size bytes, not a whole number of $bytes-byte states of $ncells cells"),
    )
    count = div(size, bytes)
    1 <= record <= count ||
        throw(ArgumentError("record $record lies outside the $count states of $(repr(path))"))
    raw = open(path) do io
        seek(io, (record - 1) * bytes)
        read(io, bytes)
    end
    return plant_state(ltoh.(reinterpret(Float64, raw)), ncells)
end
