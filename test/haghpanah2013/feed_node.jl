# Test FO6 of docs/plans/mpc-official-runs.md, Sec. 2.2: the feed node of a config,
# experiments/common/feed_node.jl. Nothing is simulated or written.
using CO2CaptureAdsorptionModels
using Test

if !@isdefined(FEED_NODE_MODULE)
    const FEED_NODE_MODULE = Module(gensym(:feed_node))
    Base.include(FEED_NODE_MODULE, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "common", "haghpanah2013.jl"))
    Base.include(FEED_NODE_MODULE, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "common", "feed_node.jl"))
end

"""
    feed_node_error(table::AbstractDict, p::Haghpanah2013Parameters) -> Union{Nothing, String}

The message of the `ArgumentError` that reading the config `{"feed_node" => table}`
throws, or `nothing` if it reads.
"""
function feed_node_error(table::AbstractDict, p::Haghpanah2013Parameters)
    try
        Base.invokelatest(FEED_NODE_MODULE.config_feed_node, Dict{String, Any}("feed_node" => table), p)
        return nothing
    catch e
        e isa ArgumentError || rethrow()
        return e.msg
    end
end

@testset "FO6: a feed node with y_feed outside (0, 1) or a flow factor not positive is refused, naming the value and unit [official-runs plan Sec. 2.2]" begin
    p = haghpanah2013_parameters()
    # Test inputs: a node inside the bounds, read as FeedInput(y, f v_feed).
    node = Base.invokelatest(FEED_NODE_MODULE.config_feed_node, Dict{String, Any}("feed_node" => Dict{String, Any}("y_feed" => 0.12, "flow_factor" => 0.8)), p)
    @test node == FeedInput(0.12, 0.8 * p.operating.v_feed)
    for (y, f, entry, unit) in (
            (0.0, 1.0, "y_feed", "mole fraction"), (1.0, 1.0, "y_feed", "mole fraction"), (-0.1, 1.0, "y_feed", "mole fraction"),
            (NaN, 1.0, "y_feed", "mole fraction"), (0.15, 0.0, "flow_factor", "m s⁻¹"), (0.15, -0.5, "flow_factor", "m s⁻¹"),
            (0.15, Inf, "flow_factor", "m s⁻¹"),
        )
        message = feed_node_error(Dict{String, Any}("y_feed" => y, "flow_factor" => f), p)
        @test message !== nothing
        @test occursin(entry, message) && occursin(unit, message) && occursin(repr(entry == "y_feed" ? y : f), message)
    end
    @test occursin("flow_factor", feed_node_error(Dict{String, Any}("y_feed" => 0.15), p))
    @test occursin("unknown entries", feed_node_error(Dict{String, Any}("y_feed" => 0.15, "flow_factor" => 1.0, "v_feed" => 1.0), p))
end
