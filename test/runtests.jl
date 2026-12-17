# Test tiers, selected by ARGS (see .claude/rules/tests.md):
#   no argument    fast tier, every group of test/groups.jl in one process
#   "group=<name>" one group of the fast tier (the Stop hook and CI run one per process)
#   "validation"   validation tier (test/validation/)
#   "validation=<file>"  one file of test/validation/, named without .jl (CI runs one per job)
#   "all"          both tiers
using CO2CaptureAdsorptionModels
using Test

const ROOT = pkgdir(CO2CaptureAdsorptionModels)

include("groups.jl")

"""
    julia_source_files(root::AbstractString) -> Vector{String}

Every `.jl` file under `src/`, `ext/`, `test/`, `experiments/` and `tools/` of `root`, except
`test/reference/`, which the user maintains.
"""
function julia_source_files(root::AbstractString)
    reference = joinpath(root, "test", "reference")
    files = String[]
    for dir in ("src", "ext", "test", "experiments", "tools")
        isdir(joinpath(root, dir)) || continue
        for (path, _, names) in walkdir(joinpath(root, dir))
            (path == reference || startswith(path, joinpath(reference, ""))) && continue
            append!(files, joinpath.(path, filter(endswith(".jl"), names)))
        end
    end
    return files
end

const GROUP_NAMES = first.(FAST_GROUPS)

const VALIDATION_DIR = joinpath(@__DIR__, "validation")
const VALIDATION_FILES = isdir(VALIDATION_DIR) ? sort!(filter(endswith(".jl"), readdir(VALIDATION_DIR))) : String[]

const TIER, GROUPS, VALIDATION = if isempty(ARGS)
    "fast", FAST_GROUPS, VALIDATION_FILES
elseif length(ARGS) == 1 && only(ARGS) in ("validation", "all")
    only(ARGS), FAST_GROUPS, VALIDATION_FILES
elseif length(ARGS) == 1 && startswith(only(ARGS), "group=") && only(ARGS)[7:end] in GROUP_NAMES
    "fast", filter(group -> first(group) == only(ARGS)[7:end], FAST_GROUPS), VALIDATION_FILES
elseif length(ARGS) == 1 && startswith(only(ARGS), "validation=") && only(ARGS)[12:end] * ".jl" in VALIDATION_FILES
    "validation", FAST_GROUPS, [only(ARGS)[12:end] * ".jl"]
else
    error(
        "test_args must be empty, [\"validation\"], [\"all\"], [\"group=<name>\"] with a group of " *
            "test/groups.jl ($(join(GROUP_NAMES, ", "))) or [\"validation=<file>\"] with a file of " *
            "test/validation/ without .jl ($(join(first.(splitext.(VALIDATION_FILES)), ", "))), got $(repr(ARGS))",
    )
end

if TIER in ("fast", "all")
    # verbose: the summary lists every nested testset with its time, also when all pass,
    # so CI logs show where the time goes.
    # One group is named in the test set, so that the summaries of the groups' processes
    # can be told apart and added up (tools/fast_tier_counts.jl).
    @testset "Fast tier$(length(GROUPS) == 1 ? ": " * first(only(GROUPS)) : "")" verbose = true begin
        # The groups in order, each file in its group's order.
        for (_, files) in GROUPS, file in files
            include(file)
        end
    end
end

if TIER in ("validation", "all")
    # One file is named in the test set, as one group is in the fast tier's.
    @testset "Validation tier$(VALIDATION == VALIDATION_FILES ? "" : ": " * first(splitext(only(VALIDATION))))" verbose = true begin
        isempty(VALIDATION) && @warn "No validation tests: test/validation/ holds no .jl files."
        foreach(file -> include(joinpath(VALIDATION_DIR, file)), VALIDATION)
    end
end
