# tools/fast_tier_counts.jl: the combined count of the fast tier from the logs of its
# groups, on synthetic logs in the layout of Test's summary tables (Julia 1.13), written
# under mktempdir().

if !@isdefined(FAST_TIER_COUNTS)
    const FAST_TIER_COUNTS = Module(gensym(:fast_tier_counts))
    Base.include(FAST_TIER_COUNTS, joinpath(pkgdir(CO2CaptureAdsorptionModels), "tools", "fast_tier_counts.jl"))
end

"""
    ftc_log(name::AbstractString, rows::AbstractVector; failing::Bool = false, noise::AbstractString = "") -> String

A log ending in the verbose summary table of the test set `name`, one row per
`(name, pass, fail, error, total)` of `rows` (indented by two spaces; a second element
of a name prefixed with " " is a nested row), with the Fail and Error columns if
`failing`, and `noise` (stderr lines) after the second row.
"""
function ftc_log(name::AbstractString, rows::AbstractVector; failing::Bool = false, noise::AbstractString = "")
    width = 40
    header = failing ? "  Pass  Fail  Error  Total     Time" : "  Pass  Total     Time"
    field = (value::Integer, n::Integer) -> value == 0 ? " "^n : lpad(value, n)
    line = (label::AbstractString, pass::Integer, fail::Integer, error::Integer, total::Integer) ->
    failing ?
        rpad(label, width) * " |" * field(pass, 6) * field(fail, 6) * field(error, 7) * lpad(total, 7) * "     1.0s" :
        rpad(label, width) * " |" * field(pass, 6) * lpad(total, 7) * "     1.0s"
    top = filter(row -> !startswith(row[1], "   "), rows)
    totals = Tuple(sum(row[i] for row in top) for i in 2:5)
    lines = ["[ Info: something before", "Test Summary:" * " "^(width - 13) * " |" * header, line(name, totals...)]
    for (k, row) in enumerate(rows)
        push!(lines, line("  " * row[1], row[2:5]...))
        k == 2 && !isempty(noise) && push!(lines, noise)
    end
    push!(lines, "     Testing CO2CaptureAdsorptionModels tests passed ")
    return join(lines, "\n") * "\n"
end

@testset "fast_tier_counts.jl: checks and top-level test sets added over the groups' logs, stderr between rows ignored [test-speed plan, PR C]" begin
    dir = mktempdir()
    core = joinpath(dir, "core.log")
    write(core, ftc_log("Fast tier: core", [("a", 10, 0, 0, 10), ("   nested", 4, 0, 0, 4), ("b", 5, 0, 0, 5)]; noise = "┌ Warning: x | y\n│   problems = 1\n  indented stderr | 3 words"))
    plant = joinpath(dir, "plant.log")
    write(plant, ftc_log("Fast tier: plant", [("c", 7, 1, 0, 8), ("d", 3, 0, 2, 5), ("e", 2, 0, 0, 2)]; failing = true))
    io = IOBuffer()
    @test Base.invokelatest(FAST_TIER_COUNTS.main, [core, plant]; io)
    lines = split(String(take!(io)), '\n'; keepempty = false)
    @test lines == [
        "Fast tier: core: 15/15 checks, 2/2 tests",
        "Fast tier: plant: 12/15 checks, 1/3 tests",
        "Total: 27/30 checks, 3/5 tests",
    ]
    # A log without a summary (a group stopped before it printed) makes the total incomplete.
    stopped = joinpath(dir, "stopped.log")
    write(stopped, "Precompiling...\n")
    @test !Base.invokelatest(FAST_TIER_COUNTS.main, [core, stopped]; io)
    @test occursin("stopped.log: no fast-tier summary", String(take!(io)))
    # The whole tier in one process is read the same way.
    whole = Base.invokelatest(FAST_TIER_COUNTS.summary_counts, ftc_log("Fast tier", [("a", 1, 0, 0, 1)]))
    @test whole == (; name = "Fast tier", pass = 1, total = 1, tests = 1, tests_passed = 1)
end
