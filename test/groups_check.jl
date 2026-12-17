# The fast tier's groups (test/groups.jl): every test file is in exactly one group, no test
# file includes another that holds test sets, and the orders that files rely on hold. On
# the repository's test/ directory and on synthetic directories under mktempdir() that
# break each rule.

@isdefined(FAST_GROUPS) || include("groups.jl")

"""
    holds_test_sets(file::AbstractString) -> Bool

Whether the file at `file` has a test set at its top level (a line starting `@testset`).
"""
holds_test_sets(file::AbstractString) = any(startswith("@testset"), eachline(file))

"""
    included_files(file::AbstractString) -> Vector{String}

The files that the file at `file` includes with `include("…")`, as absolute paths
resolved against its directory, in order. `Base.include` of another module (experiment
scripts) and includes of paths built at run time are not counted.
"""
function included_files(file::AbstractString)
    paths = String[]
    for line in eachline(file), m in eachmatch(r"(?<![.\w])include\(\"([^\"]+)\"\)", line)
        push!(paths, normpath(joinpath(dirname(file), m.captures[1])))
    end
    return paths
end

"""
    test_files(test_dir::AbstractString) -> Vector{String}

Every `.jl` file under `test_dir`, relative to it with `/` separators, except
`runtests.jl`, `groups.jl` and those under `validation/` and `reference/`.
"""
function test_files(test_dir::AbstractString)
    files = String[]
    for (path, _, names) in walkdir(test_dir), name in filter(endswith(".jl"), names)
        relative = join(splitpath(relpath(joinpath(path, name), test_dir)), "/")
        (relative in ("runtests.jl", "groups.jl") || startswith(relative, "validation/") || startswith(relative, "reference/")) && continue
        push!(files, relative)
    end
    return sort!(files)
end

"""
    group_problems(test_dir::AbstractString, groups::AbstractVector{<:Pair}, order::AbstractVector{<:Tuple}, first_files::AbstractVector{<:AbstractString}) -> Vector{String}

One message for each breach of the rules of test/groups.jl in the directory `test_dir`:
a file with test sets in no group or in more than one; a listed file that does not exist
or holds no test sets; a file (under `test_dir`, validation/ included) that includes a
file holding test sets; an `(earlier, later, reason)` of `order` whose files are not in
one group in that order; a file of `first_files` that is not first in its group.
"""
function group_problems(
        test_dir::AbstractString, groups::AbstractVector{<:Pair}, order::AbstractVector{<:Tuple},
        first_files::AbstractVector{<:AbstractString},
    )
    problems = String[]
    placements = Dict{String, Vector{Tuple{String, Int}}}()
    for (group, files) in groups, (position, file) in enumerate(files)
        push!(get!(placements, file, Tuple{String, Int}[]), (group, position))
        path = joinpath(test_dir, file)
        if !isfile(path)
            push!(problems, "$file in group $group does not exist")
        elseif !holds_test_sets(path)
            push!(problems, "$file in group $group holds no test sets")
        end
    end
    for (file, places) in placements
        length(places) > 1 && push!(problems, "$file is in $(length(places)) places: $(join(first.(places), ", "))")
    end
    for file in test_files(test_dir)
        holds_test_sets(joinpath(test_dir, file)) && !haskey(placements, file) && push!(problems, "$file holds test sets and is in no group")
    end
    for (path, _, names) in walkdir(test_dir), name in filter(endswith(".jl"), names)
        file = joinpath(path, name)
        first(splitpath(relpath(file, test_dir))) == "reference" && continue
        for included in included_files(file)
            startswith(included, joinpath(normpath(test_dir), "")) || continue
            isfile(included) && holds_test_sets(included) &&
                push!(problems, "$(relpath(file, test_dir)) includes $(relpath(included, test_dir)), which holds test sets")
        end
    end
    for (earlier, later, reason) in order
        a, b = get(placements, earlier, nothing), get(placements, later, nothing)
        if a === nothing || b === nothing || first(first(a)) != first(first(b)) || last(first(a)) >= last(first(b))
            push!(problems, "$earlier must come before $later in one group ($reason)")
        end
    end
    for file in first_files
        places = get(placements, file, nothing)
        (places === nothing || last(first(places)) != 1) && push!(problems, "$file must be the first file of its group")
    end
    return problems
end

"""
    synthetic_test_dir(files::AbstractVector{<:Pair}) -> String

A new temporary directory holding each `relative path => contents` of `files`.
"""
function synthetic_test_dir(files::AbstractVector{<:Pair})
    dir = mktempdir()
    for (file, contents) in files
        mkpath(dirname(joinpath(dir, file)))
        write(joinpath(dir, file), contents)
    end
    return dir
end

@testset "Fast-tier groups: every test file in exactly one group, no test file includes one with test sets, the orders hold [test-speed plan, PR B]" begin
    @test group_problems(@__DIR__, FAST_GROUPS, FAST_GROUP_ORDER, FAST_GROUP_FIRST) == String[]
    # The groups list every file that runtests.jl runs, and nothing else.
    @test sort!(reduce(vcat, last.(FAST_GROUPS))) == filter(file -> holds_test_sets(joinpath(@__DIR__, file)), test_files(@__DIR__))
end

@testset "Fast-tier groups: each rule finds its breach on a synthetic test directory [test-speed plan, PR B]" begin
    testset = "@testset \"t\" begin\nend\n"
    dir = synthetic_test_dir(
        [
            "a.jl" => testset, "b.jl" => "@isdefined(h) || include(\"sub/h_helpers.jl\")\n" * testset,
            "sub/c.jl" => testset, "sub/h_helpers.jl" => "h() = 1\n", "runtests.jl" => testset,
            "validation/v.jl" => "include(\"../sub/h_helpers.jl\")\n" * testset, "reference/r.jl" => testset,
        ]
    )
    groups = ["one" => ["a.jl", "b.jl"], "two" => ["sub/c.jl"]]
    @test group_problems(dir, groups, [("a.jl", "b.jl", "why")], ["a.jl"]) == String[]
    only_problem = (groups, order, first_files) -> only(group_problems(dir, groups, order, first_files))
    @test occursin("sub/c.jl holds test sets and is in no group", only_problem(["one" => ["a.jl", "b.jl"]], Tuple[], String[]))
    @test occursin("a.jl is in 2 places", only_problem(["one" => ["a.jl", "b.jl"], "two" => ["sub/c.jl", "a.jl"]], Tuple[], String[]))
    @test occursin("x.jl in group three does not exist", only_problem([groups; "three" => ["x.jl"]], Tuple[], String[]))
    @test occursin("holds no test sets", only_problem([groups; "three" => ["sub/h_helpers.jl"]], Tuple[], String[]))
    @test occursin("b.jl must come before a.jl", only_problem(groups, [("b.jl", "a.jl", "why")], String[]))
    @test occursin("a.jl must come before sub/c.jl", only_problem(groups, [("a.jl", "sub/c.jl", "why")], String[]))
    @test occursin("b.jl must be the first file", only_problem(groups, Tuple[], ["b.jl"]))
    # A test file, or a validation file, that includes a file with test sets.
    write(joinpath(dir, "b.jl"), "include(\"sub/c.jl\")\n" * testset)
    @test occursin("b.jl includes sub/c.jl, which holds test sets", only_problem(groups, Tuple[], String[]))
    write(joinpath(dir, "b.jl"), testset)
    write(joinpath(dir, "validation", "v.jl"), "include(\"../a.jl\")\n" * testset)
    @test occursin(joinpath("validation", "v.jl") * " includes a.jl", only_problem(groups, Tuple[], String[]))
    # Only the directory reference/ is left out, not a file whose name starts with it.
    write(joinpath(dir, "validation", "v.jl"), testset)
    write(joinpath(dir, "reference_x.jl"), "include(\"a.jl\")\n")
    @test occursin("reference_x.jl includes a.jl", only_problem(groups, Tuple[], String[]))
end

"""
    ci_groups(workflow::AbstractString) -> Vector{String}

The groups of the fast-tier matrix (`group: [...]`) in the CI workflow file `workflow`.
"""
function ci_groups(workflow::AbstractString)
    for line in eachline(workflow)
        m = match(r"^\s*group:\s*\[(.*)\]\s*$", line)
        m === nothing || return String.(strip.(split(m.captures[1], ",")))
    end
    return String[]
end

@testset "Fast-tier groups: CI runs one job per group, every group of test/groups.jl [test-speed plan, PR C]" begin
    workflow = joinpath(@__DIR__, "..", ".github", "workflows", "tests.yml")
    @test ci_groups(workflow) == first.(FAST_GROUPS)
    # A matrix without a group, or with one test/groups.jl does not have, is found.
    path = joinpath(mktempdir(), "tests.yml")
    write(path, "    matrix:\n        group: [core, experiments]\n")
    @test ci_groups(path) != first.(FAST_GROUPS)
    write(path, "    matrix:\n        group: [core, haghpanah2013, experiments, extra]\n")
    @test ci_groups(path) != first.(FAST_GROUPS)
end

"""
    ci_validation_files(workflow::AbstractString) -> Vector{String}

The files of the validation-tier matrix (`file: [...]`, names without `.jl`) in the CI
workflow file `workflow`.
"""
function ci_validation_files(workflow::AbstractString)
    for line in eachline(workflow)
        m = match(r"^\s*file:\s*\[(.*)\]\s*$", line)
        m === nothing || return String.(strip.(split(m.captures[1], ",")))
    end
    return String[]
end

@testset "Validation tier: CI runs one job per file, every file of test/validation/ [test-speed plan, validation split]" begin
    workflow = joinpath(@__DIR__, "..", ".github", "workflows", "tests.yml")
    files = sort!([first(splitext(f)) for f in readdir(joinpath(@__DIR__, "validation")) if endswith(f, ".jl")])
    @test !isempty(files)
    @test sort(ci_validation_files(workflow)) == files
    # A matrix that leaves out a file is found.
    path = joinpath(mktempdir(), "tests.yml")
    write(path, "    matrix:\n        file: [$(join(files[2:end], ", "))]\n")
    @test sort(ci_validation_files(path)) != files
end
