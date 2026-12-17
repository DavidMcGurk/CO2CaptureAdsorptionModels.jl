# The feed node of a run at a changed feed (docs/plans/mpc-official-runs.md, Sec. 2.2):
# the table [feed_node] of a config, read by experiments/iso_purity_cell.jl and
# experiments/omega_pulse.jl. Included after experiments/common/haghpanah2013.jl.

"""
    FEED_NODE_ENTRIES

The entries of `[feed_node]`: the CO2 mole fraction `y_feed` (1) and the `flow_factor`
(1) that multiplies the design v_feed (D012, D020).
"""
const FEED_NODE_ENTRIES = ("y_feed", "flow_factor")

"""
    config_feed_node(config::AbstractDict, p::Haghpanah2013Parameters) -> FeedInput

The node of the config's `[feed_node]`: `FeedInput(y_feed, flow_factor * v_feed)` with
v_feed (m s⁻¹) the design value of `p`. Both entries are required and no other is
accepted; an `ArgumentError` names the entry and its value with the unit unless
0 < `y_feed` < 1 and `flow_factor` is positive and finite. Plan Sec. 2.2, test FO6.
"""
function config_feed_node(config::AbstractDict, p::Haghpanah2013Parameters)
    table = config_table(config, "feed_node")
    check_known_entries(table, FEED_NODE_ENTRIES; table_name = "feed_node")
    y = get(table, "y_feed", nothing)
    (y isa Real && !(y isa Bool) && isfinite(y) && 0 < y < 1) ||
        throw(ArgumentError("[feed_node] y_feed must lie strictly between 0 and 1 (mole fraction, 1), got $(repr(y))"))
    f = get(table, "flow_factor", nothing)
    (f isa Real && !(f isa Bool) && isfinite(f) && f > 0) ||
        throw(ArgumentError("[feed_node] flow_factor must be positive and finite (1, a multiple of v_feed = $(p.operating.v_feed) m s⁻¹), got $(repr(f))"))
    return FeedInput(y, f * p.operating.v_feed)
end
