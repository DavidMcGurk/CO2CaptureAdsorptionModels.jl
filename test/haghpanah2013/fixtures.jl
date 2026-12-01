# Shared Mocca fixtures of the haghpanah2013 fast-tier tests (plan A2, Sec. 3): one
# N = 10 adsorbent breakthrough of 200 s and one N = 10 four-step cycle, each built and
# simulated once and reused. Each new Mocca model type costs about 30 s of compilation,
# so the fast tier builds no other model type; Processes of the same types with other
# inputs (about 0.2 s each) are allowed.
import Mocca

if !@isdefined(HAGHPANAH2013_NUMERICS)
    # Numerical settings of the fixtures (approved test list, Sec. 3): cells, breakthrough
    # duration [s] and largest time step [s]. Choices of the test plan, not spec values.
    const HAGHPANAH2013_NUMERICS = (ncells = 10, bt_duration = 200.0, max_dt = 1.0)
    const HAGHPANAH2013_FIXTURES = Ref{Union{Nothing, NamedTuple}}(nothing)
end

"""
    haghpanah2013_fixtures() -> NamedTuple

The base-case parameters `p`, the breakthrough `bt_process` and its result `bt_result`,
and the cycle `cycle_process` and its result `cycle_result` (one cycle). Built and
simulated on the first call, then returned from memory.
"""
function haghpanah2013_fixtures()
    if HAGHPANAH2013_FIXTURES[] === nothing
        (; ncells, bt_duration, max_dt) = HAGHPANAH2013_NUMERICS
        p = haghpanah2013_parameters()
        bt = breakthrough_process(p; ncells, duration = bt_duration, max_dt)
        bt_result = Mocca.simulate(bt)
        cycle = cycle_process(p; ncells, max_dt)
        cycle_result = Mocca.simulate(cycle)
        HAGHPANAH2013_FIXTURES[] = (; p, bt_process = bt, bt_result, cycle_process = cycle, cycle_result)
    end
    return HAGHPANAH2013_FIXTURES[]
end
