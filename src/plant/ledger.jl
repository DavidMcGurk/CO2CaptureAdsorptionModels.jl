# Plant interface, W4: the record of one simulated segment. SI units throughout;
# component order (CO2, N2); device order PLANT_DEVICES.

"""
    SegmentRecord{V <: Real}

One simulated segment of a cycle step, one entry per accepted ministep: the cycle
number `cycle`, the step `step` (one of `CYCLE_STEPS`), its step-local start `t_start`
and end `t_end` (s), the applied `decision` and `feed_input`, the exact ministep lengths
`dt` (s) Jutul ran, the `DeviceRecord`s of the feed, product and extract devices (end
times counted from the segment's start), the first-cell pressure `P_1` (Pa) and the
bed's gas moles `n_gas` (mol, both components) after each ministep.

    SegmentRecord(cycle::Integer, step::Symbol, t_start::Real, t_end::Real, decision::CycleDecision, feed_input::FeedInput, dt::AbstractVector{<:Real}, feed_device::DeviceRecord, product_device::DeviceRecord, extract_device::DeviceRecord, P_1::AbstractVector{<:Real}, n_gas::AbstractVector{<:Real}) -> SegmentRecord

Promotes every value to one number type. `ArgumentError` for an unknown step, unless
`t_end > t_start ≥ 0` (s), and naming the field and both counts unless `dt`, the three
device records, `P_1` and `n_gas` have the same number of entries. Plan Sec. 2.6.
"""
struct SegmentRecord{V <: Real}
    cycle::Int
    step::Symbol
    t_start::V
    t_end::V
    decision::CycleDecision{V}
    feed_input::FeedInput{V}
    dt::Vector{V}
    feed_device::DeviceRecord{V}
    product_device::DeviceRecord{V}
    extract_device::DeviceRecord{V}
    P_1::Vector{V}
    n_gas::Vector{V}
    function SegmentRecord{V}(
            cycle::Integer, step::Symbol, t_start::Real, t_end::Real, decision::CycleDecision, feed_input::FeedInput,
            dt::AbstractVector{<:Real}, feed_device::DeviceRecord, product_device::DeviceRecord,
            extract_device::DeviceRecord, P_1::AbstractVector{<:Real}, n_gas::AbstractVector{<:Real},
        ) where {V <: Real}
        step_index(step)
        isfinite(t_start) && t_start >= 0 ||
            throw(ArgumentError("t_start must be non-negative and finite, got $(with_unit(t_start, "s"))"))
        t_end > t_start || throw(
            ArgumentError("t_end = $(with_unit(t_end, "s")) must exceed t_start = $(with_unit(t_start, "s"))"),
        )
        n = length(dt)
        for (name, count) in (
                (:feed_device, length(feed_device.Δt)), (:product_device, length(product_device.Δt)),
                (:extract_device, length(extract_device.Δt)), (:P_1, length(P_1)), (:n_gas, length(n_gas)),
            )
            count == n || throw(ArgumentError("$name has $count entries, dt $n"))
        end
        return new{V}(
            cycle, step, t_start, t_end, CycleDecision{V}(decision.t_ads, decision.P_I),
            FeedInput{V}(feed_input.y_feed, feed_input.v_feed), dt, convert_record(V, feed_device),
            convert_record(V, product_device), convert_record(V, extract_device), P_1, n_gas,
        )
    end
end

function SegmentRecord(
        cycle::Integer, step::Symbol, t_start::Real, t_end::Real, decision::CycleDecision, feed_input::FeedInput,
        dt::AbstractVector{<:Real}, feed_device::DeviceRecord, product_device::DeviceRecord,
        extract_device::DeviceRecord, P_1::AbstractVector{<:Real}, n_gas::AbstractVector{<:Real},
    )
    V = promote_type(
        typeof(t_start), typeof(t_end), typeof(decision.t_ads), typeof(feed_input.y_feed), eltype(dt),
        eltype(feed_device.t), eltype(product_device.t), eltype(extract_device.t), eltype(P_1), eltype(n_gas),
    )
    return SegmentRecord{V}(
        cycle, step, t_start, t_end, decision, feed_input, dt, feed_device, product_device, extract_device, P_1, n_gas,
    )
end

"""
    convert_record(V::Type{<:Real}, record::DeviceRecord) -> DeviceRecord

`record` with its entries converted to the number type `V`.
"""
function convert_record(V::Type{<:Real}, record::DeviceRecord)
    return DeviceRecord{V}(
        record.t, record.Δt, record.F, record.y_up, record.T_up, record.c_up, record.P_in, record.P_out,
    )
end

"""
    record_as(::Type{V}, record::SegmentRecord) where {V <: Real} -> SegmentRecord{V}

`record` itself if it is a `SegmentRecord{V}`, else a copy with its values converted to
the number type `V`.
"""
record_as(::Type{V}, record::SegmentRecord{V}) where {V <: Real} = record

function record_as(::Type{V}, record::SegmentRecord) where {V <: Real}
    return SegmentRecord{V}(
        record.cycle, record.step, record.t_start, record.t_end, record.decision, record.feed_input, record.dt,
        record.feed_device, record.product_device, record.extract_device, record.P_1, record.n_gas,
    )
end

"""
    device_record(record::SegmentRecord, device::Symbol) -> DeviceRecord

The record of `device`, one of `PLANT_DEVICES`, over the segment `record`; an
`ArgumentError` for an unknown device.
"""
function device_record(record::SegmentRecord, device::Symbol)
    i = device_index(device)
    return i == 1 ? record.feed_device : i == 2 ? record.product_device : record.extract_device
end

"""
    Ledger{V <: Real}

Additive account of one or more segments: `n[i, d, s]`, the moles (mol) of component `i`
(CO2, N2) through device `d` (order `PLANT_DEVICES`) in step `s` (order `CYCLE_STEPS`),
signed as the device's own direction (E4 (b)); `E[s]`, the energy of step `s` (J); and
`duration[s]`, the realised duration of step `s` (s). Plan Sec. 2.6.

    Ledger(n::AbstractArray{<:Real, 3}, E::AbstractVector{<:Real}, duration::AbstractVector{<:Real}) -> Ledger

Promotes to one number type; `ArgumentError` naming the field and its size unless `n` is
2 × 3 × 4 and `E` and `duration` have 4 entries.
"""
struct Ledger{V <: Real}
    n::Array{V, 3}
    E::Vector{V}
    duration::Vector{V}
    function Ledger{V}(
            n::AbstractArray{<:Real, 3}, E::AbstractVector{<:Real}, duration::AbstractVector{<:Real},
        ) where {V <: Real}
        expected = (2, length(PLANT_DEVICES), length(CYCLE_STEPS))
        size(n) == expected || throw(ArgumentError("n must have size $expected, got $(size(n))"))
        length(E) == expected[3] || throw(ArgumentError("E must have $(expected[3]) entries, got $(length(E))"))
        length(duration) == expected[3] ||
            throw(ArgumentError("duration must have $(expected[3]) entries, got $(length(duration))"))
        return new{V}(n, E, duration)
    end
end

function Ledger(n::AbstractArray{<:Real, 3}, E::AbstractVector{<:Real}, duration::AbstractVector{<:Real})
    return Ledger{promote_type(eltype(n), eltype(E), eltype(duration))}(n, E, duration)
end

"""
    ledger_moles(ledger::Ledger, device::Symbol, step::Symbol) -> NTuple{2, Real}

The moles (CO2, N2), mol, through `device` (one of `PLANT_DEVICES`) in `step` (one of
`CYCLE_STEPS`), signed as the device's own direction.
"""
function ledger_moles(ledger::Ledger, device::Symbol, step::Symbol)
    d, s = device_index(device), step_index(step)
    return (ledger.n[1, d, s], ledger.n[2, d, s])
end

"""
    segment_energy(record::SegmentRecord, p::Haghpanah2013Parameters, ncells::Integer) -> Real

Energy of the segment `record`, J, in the form `cycle_performance` uses for its step:
pressurisation, blowdown and evacuation on the face flow F/c_up of the step's open device
(feed, product, extract) and its boundary-side port pressure (feed `P_in`, product and
extract `P_out`; Eqs. (57)-(59)); adsorption on Q = ε A v_feed with the `v_feed` of the
segment's own `feed_input`, replacing Eq. (14)'s v̄ = 1 by v̄ = v_feed/v₀ (v₀ the reference velocity, Table 3; D012),
and the inlet face pressure of Eq. (36) from the
first-cell pressure `P_1`, on a grid of `ncells` cells. Right-endpoint sums over the
ministeps `record.dt` (D007).
Ref: [haghpanah2013, Eqs. (14), (36), (66)-(69); E4 (b), E5 (a), U8 (a)]; D007; D008; D012
"""
function segment_energy(record::SegmentRecord, p::Haghpanah2013Parameters, ncells::Integer)
    c, e = p.column, p.energy
    if record.step == :press
        return E_press(face_flow(record.feed_device), record.feed_device.P_in, record.dt, e)
    elseif record.step == :ads
        v_feed = record.feed_input.v_feed
        Q = fill(c.ε * A(c) * v_feed, length(record.dt))
        P = inlet_face_pressure.(record.P_1, v_feed, ncells, Ref(c))
        return E_ads(Q, P, record.dt, e)
    elseif record.step == :bd
        return E_bd(face_flow(record.product_device), record.product_device.P_out, record.dt, e)
    end
    return E_evac(face_flow(record.extract_device), record.extract_device.P_out, record.dt, e)
end

"""
    segment_ledger(record::SegmentRecord, p::Haghpanah2013Parameters, ncells::Integer) -> Ledger
    segment_ledger(model::CycleModel, record::SegmentRecord) -> Ledger

The ledger of one segment `record` under the parameters `p` on a grid of `ncells` cells
(the second method takes both from `model`). Only the column of `record.step` is
non-zero: the moles of `component_moles` for each of the three devices, closed ones
included (mol); the energy of the step (J, `segment_energy`); and the duration
`t_end - t_start` (s). Plan Sec. 2.6; INV-3.
Ref: [haghpanah2013, Eqs. (62)-(64), (66)-(69); E3, E4 (b), E5 (a), U8 (a), M3]; D007; D008; D009; D012
"""
function segment_ledger(record::SegmentRecord, p::Haghpanah2013Parameters, ncells::Integer)
    ncells >= 1 || throw(ArgumentError("ncells must be at least 1, got $ncells"))
    s = step_index(record.step)
    moles = map(component_moles, (record.feed_device, record.product_device, record.extract_device))
    energy = segment_energy(record, p, ncells)
    duration = record.t_end - record.t_start
    V = promote_type(eltype(record.dt), typeof(energy), typeof(duration))
    n = zeros(V, 2, length(PLANT_DEVICES), length(CYCLE_STEPS))
    for (d, (n_CO2, n_N2)) in enumerate(moles)
        n[1, d, s] = n_CO2
        n[2, d, s] = n_N2
    end
    E = zeros(V, length(CYCLE_STEPS))
    E[s] = energy
    durations = zeros(V, length(CYCLE_STEPS))
    durations[s] = duration
    return Ledger(n, E, durations)
end

segment_ledger(model::CycleModel, record::SegmentRecord) = segment_ledger(record, model.p, model.numerics.ncells)

"""
    combine(a::Ledger, b::Ledger) -> Ledger
    combine(ledgers::AbstractVector{<:Ledger}) -> Ledger

Entry-wise sum of ledgers, left to right (mol, J, s): the ledger of the segments of all
of them. `ArgumentError` for an empty vector. Plan Sec. 2.6.
"""
combine(a::Ledger, b::Ledger) = Ledger(a.n .+ b.n, a.E .+ b.E, a.duration .+ b.duration)

function combine(ledgers::AbstractVector{<:Ledger})
    isempty(ledgers) && throw(ArgumentError("combine needs at least one ledger, got none"))
    return foldl(combine, ledgers)
end

"""
    cycle_outcome(ledger::Ledger, p::Haghpanah2013Parameters) -> NamedTuple

The performance of the cycle a `ledger` covers, under the parameters `p`, from the
stream totals of the formal statement's end-of-cycle function h_cyc:
- `n_press`, `n_ads`: the feed device in pressurisation and adsorption; `n_raff`: the
  product device in adsorption (raffinate); `n_bd`: the product device in blowdown;
  `n_evac`: the extract device in evacuation; each (CO2, N2) in mol;
- `n_fed`: the CO2 of `n_press` and `n_ads`, mol;
- `Pu`, `Re`: purity and recovery (1), the formal statement's names for the values of the
  Haghpanah-layer functions `purity` and `recovery`, Eqs. (60), (61);
- `beta`: the bed's CO2 change per CO2 fed (1), the MPC-layer output l = beta, from the
  CO2 stream totals as the formal statement (Prediction model) defines it:
  beta = (n_fed - n_evac - n_raff - n_bd) / n_fed, each the CO2 amount. Not a Haghpanah
  equation. This departs from the plant-interface derivation's answer (a) to its
  question 1 (2026-12-10), which saves the inventory form Delta N_bed,CO2 / n_fed
  (INV-1, INV-4); the stream form was decided on 2026-12-13 (plan question 27). By INV-5,
  beta - Delta N_bed,CO2 / n_fed = (r_CO2 - O) / n_fed, where O is the signed CO2 of the
  device-step pairs the stream totals leave out (feed in bd and evac; product in press
  and evac; extract in press, ads and bd); this is r_CO2 / n_fed if every such pair is
  zero, as for devices closed by Mocca's `Closed()` law;
- `E_press`, `E_ads`, `E_bd`, `E_evac`, `E_total`: J; `E_T`: J kg⁻¹, Eq. (70);
- `t_cycle`: the realised cycle time, the sum of the step durations, s;
- `productivity`: mol m⁻³ s⁻¹, Eq. (71) on the bed volume (M5 (a)) and the realised
  `t_cycle`.
Errors are those of `purity`, `recovery`, `E_T` and `productivity`.
Ref: [haghpanah2013, Eqs. (60), (61), (70), (71); E3, M4, M5 (a), U9]; [formal statement, Prediction model; plan question 27]; [plant-interface derivation, INV-4, INV-5]
"""
function cycle_outcome(ledger::Ledger, p::Haghpanah2013Parameters)
    c, e = p.column, p.energy
    n_press = ledger_moles(ledger, FEED_DEVICE, :press)
    n_ads = ledger_moles(ledger, FEED_DEVICE, :ads)
    n_raff = ledger_moles(ledger, PRODUCT_DEVICE, :ads)
    n_bd = ledger_moles(ledger, PRODUCT_DEVICE, :bd)
    n_evac = ledger_moles(ledger, EXTRACT_DEVICE, :evac)
    n_fed = n_press[1] + n_ads[1]
    E_total = sum(ledger.E)
    t_realised = sum(ledger.duration)
    return (;
        n_press, n_ads, n_raff, n_bd, n_evac, n_fed,
        Pu = purity(n_evac),
        Re = recovery(n_evac[1], n_press[1], n_ads[1]),
        beta = (n_fed - n_evac[1] - n_raff[1] - n_bd[1]) / n_fed,
        E_press = ledger.E[step_index(:press)], E_ads = ledger.E[step_index(:ads)],
        E_bd = ledger.E[step_index(:bd)], E_evac = ledger.E[step_index(:evac)],
        E_total,
        E_T = E_T(E_total, n_evac[1], e),
        t_cycle = t_realised,
        productivity = productivity(n_evac[1], c, t_realised),
    )
end
