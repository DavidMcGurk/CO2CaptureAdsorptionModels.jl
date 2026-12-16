# Helpers of the smoke-run tests that hold no test sets, so that a file run on its own (a
# validation-tier file, for example) can load them without running smoke.jl's tests.

"""
    smoke_repository_files(root::AbstractString) -> Dict{String, Tuple{Float64, Int64}}

The modification time and size of every file under the repository `root`, keyed by its
path relative to `root`, leaving out git's own directory and the editor's state.
"""
function smoke_repository_files(root::AbstractString)
    # .git, .claude/.cache and .DS_Store change outside the code under test.
    skipped = (joinpath(root, ".git"), joinpath(root, ".claude", ".cache"))
    files = Dict{String, Tuple{Float64, Int64}}()
    for (path, _, names) in walkdir(root)
        any(dir -> path == dir || startswith(path, joinpath(dir, "")), skipped) && continue
        for name in names
            name == ".DS_Store" && continue
            file = joinpath(path, name)
            info = stat(file)
            files[relpath(file, root)] = (info.mtime, Int64(info.size))
        end
    end
    return files
end
