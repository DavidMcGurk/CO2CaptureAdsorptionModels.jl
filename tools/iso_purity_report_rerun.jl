# RF8 of the official-runs tests (docs/plans/mpc-official-runs-tests.md, items 7b and 4; a
# pre-merge check outside the test tiers, since results/ is not in CI): the 7a report
# (experiments/iso_purity_report.jl), after a change to it, reproduces a kept report. The
# committed 7a report config is rerun at the current commit into a scratch results root,
# reading the kept runs (read only) from the results root; then map.csv (without its first
# comment line, `# report_run = ...`), cells.csv, criteria.csv, diagnostics.csv, jumps.csv,
# pair.csv and inputs.toml are compared byte for byte with the kept report's. config.toml and
# provenance.toml carry the commit and start time and are not compared. Writes nothing under
# the results root.
#
#     julia --project tools/iso_purity_report_rerun.jl <kept report run ID> <results root> <scratch root>
#
# Prints one line per compared file and a RESULT line; exits 1 if a file differs.
using CO2CaptureAdsorptionModels: package_root

# Base.include: the 7a report in a module of its own, since it defines its own `main`.
const REPORT = Module(:IsoPurityReport)
Base.include(REPORT, joinpath(@__DIR__, "..", "experiments", "iso_purity_report.jl"))

const CONFIG = joinpath("experiments", "configs", "iso_purity_report.toml")
const COMPARED = ("map.csv", "cells.csv", "criteria.csv", "diagnostics.csv", "jumps.csv", "pair.csv", "inputs.toml")

"""
    compared_bytes(path::AbstractString) -> Vector{UInt8}

The bytes of the report output at `path` that RF8 compares: the whole file, except for
map.csv, whose first line (`# report_run = <run ID>`) names the report's own run.
"""
function compared_bytes(path::AbstractString)
    bytes = read(path)
    basename(path) == "map.csv" || return bytes
    first_newline = findfirst(==(UInt8('\n')), bytes)
    first_newline === nothing && throw(ArgumentError("$path has no line after its first"))
    startswith(String(bytes[1:first_newline]), "# report_run = ") ||
        throw(ArgumentError("$path: the first line is not `# report_run = ...`"))
    return bytes[(first_newline + 1):end]
end

"""
    rerun_check(kept::AbstractString, results::AbstractString, scratch::AbstractString; repository::AbstractString = package_root()) -> NamedTuple{(:run, :differing, :config_differs)}

Rerun the committed 7a report config of `repository` into the scratch results root
`scratch`, reading its runs under `results`, and compare the rerun's outputs (`COMPARED`,
`compared_bytes`) with those of the kept report `kept` under `results`. Returns the new run
directory, the names of the files that differ, and whether the kept run's config.toml
differs from the committed config (then the rerun is not of the kept config). Refuses a
scratch root inside the results root and a kept report without its files.
"""
function rerun_check(kept::AbstractString, results::AbstractString, scratch::AbstractString; repository::AbstractString = package_root())
    results, scratch = abspath(results), abspath(scratch)
    (scratch == results || startswith(scratch, joinpath(results, ""))) &&
        throw(ArgumentError("the scratch root $scratch is inside the results root $results, which RF8 only reads"))
    kept_dir = joinpath(results, kept)
    for name in (COMPARED..., "config.toml")
        isfile(joinpath(kept_dir, name)) || throw(ArgumentError("the kept report $kept has no $name"))
    end
    config = joinpath(repository, CONFIG)
    run = Base.invokelatest(REPORT.main, config; root = scratch, inputs_root = results, repository)
    differing = [name for name in COMPARED if compared_bytes(joinpath(run, name)) != compared_bytes(joinpath(kept_dir, name))]
    return (; run, differing, config_differs = read(config) != read(joinpath(kept_dir, "config.toml")))
end

"""
    main(args::AbstractVector{<:AbstractString}) -> Int

Run `rerun_check` on the command-line arguments (kept report run ID, results root, scratch
root), print its outcome and return the exit code: 0 if every compared file is identical
and the kept config is the committed one, 1 otherwise.
"""
function main(args::AbstractVector{<:AbstractString})
    length(args) == 3 || error("usage: julia --project tools/iso_purity_report_rerun.jl <kept report run ID> <results root> <scratch root>")
    outcome = rerun_check(args[1], args[2], args[3])
    println("rerun: ", outcome.run)
    for name in COMPARED
        println(name in outcome.differing ? "DIFFERS   " : "identical ", name)
    end
    outcome.config_differs && println("the kept report's config.toml is not the committed ", CONFIG)
    passed = isempty(outcome.differing) && !outcome.config_differs
    println("RESULT: ", passed ? "identical" : "DIFFERENT", " (kept report ", args[1], ")")
    return passed ? 0 : 1
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
