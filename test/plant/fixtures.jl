# Shared fixtures of the stage 1 plant-interface tests (PI1-PI8, PI10, PI11, PI13 (a),
# (c)-(e), PI14-PI21 of docs/plans/mpc-interface-and-training-data.md, Sec. 4): the
# numerics of the test models, the ministep hooks, one nominal cycle run step by step,
# and the builders of synthetic states and records. Every model is an N = 10
# `cycle_process`, the model type of the shared haghpanah2013 fixture, so no new Mocca
# model type is compiled. Nothing is written.
using CO2CaptureAdsorptionModels
using Mocca: Mocca

@isdefined(haghpanah2013_fixtures) || include("../haghpanah2013/fixtures.jl")
@isdefined(fixture_balance_bound) || include("../haghpanah2013/fixtures_invariants_helpers.jl")
@isdefined(restart_changes_first_ministep) || include("../haghpanah2013/restart_helpers.jl")
@isdefined(call_sandbox) || include("../sandbox.jl")

if !@isdefined(PLANT_NUMERICS)
    # Numerical settings of the plant test models: cells, largest and first report step
    # [s], shortest first or last step of a segment [s] and Mocca's relative nonlinear
    # tolerance [1]. Choices of the test plan, not spec values: `first_dt` is
    # `cycle_process`'s default at `max_dt` = 1 s, `min_dt` is dyadic, and the tolerance
    # is Mocca's default, the one `fixture_balance_bound` assumes.
    const PLANT_NUMERICS = (
        ncells = HAGHPANAH2013_NUMERICS.ncells, max_dt = HAGHPANAH2013_NUMERICS.max_dt,
        first_dt = 0.05, min_dt = 2.0^-6, nonlinear_tolerance = 1.0e-6,
    )
    # Rounding term of the balance bound, mol (A2 plan Sec. 6, decision Q5; derivation
    # plant-interface Sec. 6, question 2 (a)).
    const PLANT_B_FP = 1.0e-12
    const PLANT_FIXTURES = Ref{Union{Nothing, NamedTuple}}(nothing)
end

"""
    plant_bounds(p::Haghpanah2013Parameters) -> DecisionBounds

Decision bounds of the test models: `t_ads` between half and twice the nominal value (s)
and `P_I` between `P_L` and `P_H` (Pa), every `P_I` that D011 admits. Test inputs, not
spec values.
"""
function plant_bounds(p::Haghpanah2013Parameters)
    o = p.operating
    return DecisionBounds(o.t_ads / 2, 2 * o.t_ads, o.P_L, o.P_H)
end

"""
    plant_model(; simulator::Symbol = :fresh, nonlinear_tolerance::Real = PLANT_NUMERICS.nonlinear_tolerance, post_ministep_hook::Any = nothing) -> CycleModel

A new model on the fixture's base-case parameters with `PLANT_NUMERICS` and
`plant_bounds`, bound to no task. Never cached: a model is bound to the task that first
advances it.
"""
function plant_model(;
        simulator::Symbol = :fresh, nonlinear_tolerance::Real = PLANT_NUMERICS.nonlinear_tolerance,
        post_ministep_hook::Any = nothing,
    )
    (; p) = haghpanah2013_fixtures()
    (; ncells, max_dt, first_dt, min_dt) = PLANT_NUMERICS
    return cycle_model(
        p; ncells, max_dt, first_dt, min_dt, nonlinear_tolerance, simulator, bounds = plant_bounds(p),
        post_ministep_hook,
    )
end

"""
    recording_hook(rows::AbstractVector) -> Function

A `post_ministep_hook` (Jutul 0.5.2, src/simulator/simulator.jl:619-621) that pushes
`(; dt, success)` onto `rows` for every ministep, accepted or not, with `dt` its length
in s, and returns `(done, report)` unchanged. The accepted lengths are
`[r.dt for r in rows if r.success]`.
"""
function recording_hook(rows::AbstractVector)
    return function (done, report, sim, dt, forces, max_iter, cfg)
        push!(rows, (; dt, success = done))
        return done, report
    end
end

"""
    cutting_hook(rows::AbstractVector, k::Integer) -> Function

As `recording_hook`, but rejects one ministep: the first one Jutul accepted while `k - 1`
ministeps had been accepted over the hook's lifetime. The rejected ministep is pushed
with `success = false`. Counting accepted ministeps, not hook calls, keeps the cut at
the `k`-th ministep whatever Jutul rejected before.
"""
function cutting_hook(rows::AbstractVector, k::Integer)
    k >= 1 || throw(ArgumentError("k must be at least 1, got $k"))
    accepted, cut = Ref(0), Ref(false)
    return function (done, report, sim, dt, forces, max_iter, cfg)
        if done && !cut[] && accepted[] == k - 1
            cut[] = true
            # Jutul asserts that a rejected ministep's report says so (src/utils.jl:820).
            report[:success] = false
            done = false
        end
        done && (accepted[] += 1)
        push!(rows, (; dt, success = done))
        return done, report
    end
end

"""
    failing_hook(rows::AbstractVector, k::Integer) -> Function

As `cutting_hook`, but rejects every ministep once `k - 1` have been accepted over the
hook's lifetime, so that the call ends incomplete after Mocca's cuts.
"""
function failing_hook(rows::AbstractVector, k::Integer)
    k >= 1 || throw(ArgumentError("k must be at least 1, got $k"))
    accepted = Ref(0)
    return function (done, report, sim, dt, forces, max_iter, cfg)
        if done && accepted[] >= k - 1
            report[:success] = false
            done = false
        end
        done && (accepted[] += 1)
        push!(rows, (; dt, success = done))
        return done, report
    end
end

"""
    plant_fixtures() -> NamedTuple

The base-case parameters `p`; `decision` and `feed`, their nominal decision and feed;
`model`, a fresh-mode `plant_model` carrying `recording_hook(rows)`; `rows`, emptied
after the build; `state0`, the model's initial plant state; and one nominal cycle run as
four whole-step segments through `simulate_segment`: `steps` (the raw Mocca states and
the exact ministep lengths of each step, from the model's own hook), `records` (their segment records), `states` (the cycle start
and the end of each step) and `ministeps` (the accepted ministep lengths of each step
from the hook, s). The model is bound to the task of the first call. Built on the first
call, then returned from memory.
"""
function plant_fixtures()
    if PLANT_FIXTURES[] === nothing
        (; p) = haghpanah2013_fixtures()
        decision, feed = nominal_decision(p), nominal_feed(p)
        rows = NamedTuple[]
        model = plant_model(; post_ministep_hook = recording_hook(rows))
        state0 = initial_plant_state(model)
        state = state0
        runs = map(CYCLE_STEPS) do step
            empty!(rows)
            position = CyclePosition(1, step, 0.0)
            t_end = step_duration(p.operating, step, decision)
            raw = CO2CaptureAdsorptionModels.simulate_segment(model, state, position, t_end, decision, feed)
            record = CO2CaptureAdsorptionModels.segment_record(model, position, t_end, raw, decision, feed)
            state = get_state(model, raw.states[end])
            (; raw, record, state, ministeps = Float64[row.dt for row in rows if row.success])
        end
        empty!(rows)
        PLANT_FIXTURES[] = (;
            p, decision, feed, model, rows, state0,
            steps = map(run -> run.raw, runs),
            records = map(run -> run.record, runs),
            states = (state0, map(run -> run.state, runs)...),
            ministeps = map(run -> run.ministeps, runs),
        )
    end
    return PLANT_FIXTURES[]
end

"""
    cycle_steps(steps::NTuple{4, SimulatedSteps}) -> SimulatedSteps

The states and step lengths (s) of the four steps of a cycle joined in order.
"""
function cycle_steps(steps::NTuple{4, SimulatedSteps})
    return SimulatedSteps(
        reduce(vcat, map(step -> step.states, steps)), reduce(vcat, map(step -> step.timesteps, steps)),
    )
end

"""
    bitwise_equal(a::BedState, b::BedState) -> Bool

Whether every stored value of the two beds is identical (`===`, element by element).
"""
function bitwise_equal(a::BedState, b::BedState)
    return all(fieldnames(BedState)) do name
        x, y = getfield(a, name), getfield(b, name)
        size(x) == size(y) && all(splat(===), zip(x, y))
    end
end

"""
    bitwise_equal(a::PlantState, b::PlantState) -> Bool

Whether every stored value of the two states is identical (`===`, element by element),
devices included; `false` if only one of them carries devices.
"""
function bitwise_equal(a::PlantState, b::PlantState)
    bitwise_equal(a.bed, b.bed) || return false
    (a.devices === nothing || b.devices === nothing) && return a.devices === b.devices
    return all(zip(a.devices, b.devices)) do (x, y)
        all(name -> getfield(x, name) === getfield(y, name), fieldnames(DeviceState))
    end
end

"""
    state_differences(a::PlantState, b::PlantState) -> NamedTuple

`(; P, y, q, T, T_w)`: the largest absolute difference of each bed field between the two
states, in the field's SI unit (Pa, 1, mol m⁻³, K, K). For reports, not assertions.
"""
function state_differences(a::PlantState, b::PlantState)
    largest = (name::Symbol) -> maximum(abs, getfield(b.bed, name) .- getfield(a.bed, name))
    return (; P = largest(:P), y = largest(:y), q = largest(:q), T = largest(:T), T_w = largest(:T_w))
end

"""
    ramp_pressure(P_start::Real, P_end::Real, lambda::Real, t::Real) -> Real

The boundary pressure (Pa) of a valve step a time `t` (s) after its start, moving from
`P_start` to `P_end` (Pa) at the rate `lambda` (s⁻¹): `P_end + (P_start - P_end) exp(-lambda t)`,
the dimensional form of the three ramps with the step's own start as time origin.
Ref: [haghpanah2013, Eqs. (57)-(59); U11 (a)]
"""
ramp_pressure(P_start::Real, P_end::Real, lambda::Real, t::Real) = P_end + (P_start - P_end) * exp(-lambda * t)

"""
    plant_balance(model::CycleModel, records::AbstractVector{<:SegmentRecord}, start::PlantState, stop::PlantState) -> NamedTuple

`(; residual, bound)` in mol: the CO2 and N2 balance residuals of the combined ledgers
of `records` against the bed inventories of `start` and `stop`, the states at the two
ends of the stretch the records cover, and the bound on them, `balance_bound` at the
model's nonlinear tolerance plus the rounding term `PLANT_B_FP`.
Ref: [plant-interface derivation, INV-5, INV-6]
"""
function plant_balance(
        model::CycleModel, records::AbstractVector{<:SegmentRecord}, start::PlantState, stop::PlantState,
    )
    ledger = combine([segment_ledger(model, record) for record in records])
    residual = balance_residual(ledger, bed_inventory(model, start), bed_inventory(model, stop))
    bound = balance_bound(records, model.numerics.nonlinear_tolerance) + PLANT_B_FP
    return (; residual, bound)
end

"""
    uniform_bed(N::Integer; P::Real, y_CO2::Real, q::NTuple{2, Real}, T::Real, T_w::Real) -> BedState

A bed of `N` equal cells at the pressure `P` (Pa), the mole fractions
`(y_CO2, 1 - y_CO2)`, the loadings `q` (CO2, N2; mol per m³ of adsorbent), the
temperature `T` and the wall temperature `T_w` (K).
"""
function uniform_bed(N::Integer; P::Real, y_CO2::Real, q::NTuple{2, Real}, T::Real, T_w::Real)
    return BedState(fill(P, N), repeat([y_CO2, 1 - y_CO2], 1, N), repeat(collect(q), 1, N), fill(T, N), fill(T_w, N))
end

"""
    synthetic_device(dt::AbstractVector{<:Real}; F::AbstractVector{<:Real}, y_up::AbstractMatrix{<:Real}, T_up::AbstractVector{<:Real}, c_up::AbstractVector{<:Real}, P_in::AbstractVector{<:Real}, P_out::AbstractVector{<:Real}) -> DeviceRecord

A device record of steps of the lengths `dt` (s) with end times `cumsum(dt)`; the other
fields as in `DeviceRecord` (mol s⁻¹, 1, K, mol m⁻³, Pa, Pa).
"""
function synthetic_device(
        dt::AbstractVector{<:Real};
        F::AbstractVector{<:Real}, y_up::AbstractMatrix{<:Real}, T_up::AbstractVector{<:Real},
        c_up::AbstractVector{<:Real}, P_in::AbstractVector{<:Real}, P_out::AbstractVector{<:Real},
    )
    return DeviceRecord(cumsum(dt), dt, F, y_up, T_up, c_up, P_in, P_out)
end

"""
    closed_device(dt::AbstractVector{<:Real}, T::Real, c::Real, P::Real) -> DeviceRecord

A device record of steps of the lengths `dt` (s) with zero flow, the composition
(1/2, 1/2) and the constant temperature `T` (K), concentration `c` (mol m⁻³) and
pressure `P` (Pa) on both ports.
"""
function closed_device(dt::AbstractVector{<:Real}, T::Real, c::Real, P::Real)
    n = length(dt)
    return synthetic_device(
        dt; F = zeros(n), y_up = fill(1 / 2, 2, n), T_up = fill(T, n), c_up = fill(c, n),
        P_in = fill(P, n), P_out = fill(P, n),
    )
end

"""
    synthetic_segment(step::Symbol, dt::AbstractVector{<:Real}, device::DeviceRecord; decision::CycleDecision, feed::FeedInput, P_1::AbstractVector{<:Real}, n_gas::AbstractVector{<:Real}, T_closed::Real, c_closed::Real, P_closed::Real, t_start::Real = 0) -> SegmentRecord

A segment record of cycle 1 for `step`, from `t_start` to `t_start + sum(dt)` in
step-local time (s), whose open device (feed for `:press` and `:ads`, product for `:bd`,
extract for `:evac`) is `device` and whose other two are
`closed_device(dt, T_closed, c_closed, P_closed)`; `P_1` is the first-cell pressure (Pa)
and `n_gas` the bed's gas moles (mol) after each step of `dt`.
"""
function synthetic_segment(
        step::Symbol, dt::AbstractVector{<:Real}, device::DeviceRecord;
        decision::CycleDecision, feed::FeedInput, P_1::AbstractVector{<:Real}, n_gas::AbstractVector{<:Real},
        T_closed::Real, c_closed::Real, P_closed::Real, t_start::Real = 0,
    )
    open = if step in (:press, :ads)
        FEED_DEVICE
    elseif step == :bd
        PRODUCT_DEVICE
    elseif step == :evac
        EXTRACT_DEVICE
    else
        throw(ArgumentError("step must be one of $CYCLE_STEPS, got $step"))
    end
    devices = map(name -> name == open ? device : closed_device(dt, T_closed, c_closed, P_closed), PLANT_DEVICES)
    return SegmentRecord(1, step, t_start, t_start + sum(dt), decision, feed, dt, devices..., P_1, n_gas)
end

"""
    concatenate(records::AbstractVector{<:DeviceRecord}) -> DeviceRecord

The records joined in order into one, with the end times re-accumulated from the joined
step lengths (s).
"""
function concatenate(records::AbstractVector{<:DeviceRecord})
    joined = (name::Symbol) -> reduce(vcat, [getfield(record, name) for record in records])
    dt = joined(:Δt)
    y_up = reduce(hcat, [record.y_up for record in records])
    return DeviceRecord(cumsum(dt), dt, joined(:F), y_up, joined(:T_up), joined(:c_up), joined(:P_in), joined(:P_out))
end

"""
    performance_of(steps::SimulatedSteps, model::CycleModel) -> Dict{String, Float64}

`cycle_performance` of experiments/common/haghpanah2013.jl on one simulated cycle
`steps` of the model's process, keyed by `PERFORMANCE_HEADER`, through a fresh
`cycle_sandbox()`.
"""
function performance_of(steps::SimulatedSteps, model::CycleModel)
    sandbox = cycle_sandbox()
    values = call_sandbox(sandbox, :cycle_performance, steps, model.process, model.p, model.numerics.ncells)
    return Dict{String, Float64}(sandbox_global(sandbox, :PERFORMANCE_HEADER) .=> values)
end
