# Helpers of the results-root tests of the GP experiments (test list 10 of
# docs/plans/pse-gaussian-processes.md, Sec. 11.10; RR4-RR10), following RR1 (test/gp_models.jl).
# Holds no test sets.
using CO2CaptureAdsorptionModels
using TOML

"""
    rr_results_root(parent::AbstractString) -> String

A new results root under `parent`, nested as deep as the repository path, so that the ".."
chain of a path relative to the repository stays inside the fixture from the results root
(as in RR1).
"""
function rr_results_root(parent::AbstractString)
    depth = length(splitpath(pkgdir(CO2CaptureAdsorptionModels)))
    return mkpath(joinpath(parent, fill("deep", depth)..., "results_root"))
end

"""
    rr_relative(path::AbstractString, results::AbstractString) -> String

The path `path`, which lies under the results root `results`, as a relative `results/...`
path.
"""
function rr_relative(path::AbstractString, results::AbstractString)
    inside = relpath(path, results)
    startswith(inside, "..") && throw(ArgumentError("$path does not lie under the results root $results"))
    return joinpath("results", inside)
end

"""
    rr_absent(relative::AbstractString) -> Bool

Whether the relative `results/...` path `relative` names nothing under the repository, so
that an experiment that resolves it against the repository fails rather than passes by
accident (the precondition of RR4-RR9).
"""
rr_absent(relative::AbstractString) = splitpath(relative)[1] == "results" && !ispath(joinpath(pkgdir(CO2CaptureAdsorptionModels), relative))

"""
    rr_write(path::AbstractString, config::AbstractDict) -> String

`config` written as TOML to `path` (its directory made); returns `path`.
"""
function rr_write(path::AbstractString, config::AbstractDict)
    mkpath(dirname(path))
    open(io -> TOML.print(io, config), path, "w")
    return path
end

"""
    rr_main(script::AbstractString) -> Function

The `main` of the experiment `experiments/<script>`, included into a new sandbox module.
"""
function rr_main(script::AbstractString)
    sandbox = Module(gensym(:rr))
    Base.include(sandbox, joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", script))
    return Base.invokelatest(getglobal, sandbox, :main)
end

"""
    rr_run(script::AbstractString, config_path::AbstractString, results::AbstractString) -> String

Run the experiment `experiments/<script>` on `config_path` with `RESULTS_ROOT` set to
`results` and no `root` keyword (so its results root is the one in use); returns the run
directory.
"""
function rr_run(script::AbstractString, config_path::AbstractString, results::AbstractString)
    main = rr_main(script)
    return withenv(() -> Base.invokelatest(main, config_path), "RESULTS_ROOT" => results)
end

"""
    rr_relocate!(config_path::AbstractString, entries::AbstractDict) -> String

The config.toml at `config_path` (a finished run's) with the `[inputs]` entries replaced by
`entries`, written back; returns `config_path`.
"""
function rr_relocate!(config_path::AbstractString, entries::AbstractDict)
    config = TOML.parsefile(config_path)
    merge!(config["inputs"], entries)
    return rr_write(config_path, config)
end

# RR10: the static guard.
using JuliaSyntax: JuliaSyntax, @K_str, SyntaxNode, children, is_leaf, kind, parseall, source_location, sourcetext

# The functions of experiments/common/gp_common.jl that resolve (or read through) input
# paths: every call in experiments/ passes results_root (RR10).
const RR_RESOLVERS = ("gp_path", "restore_fit_run", "gp_launch_runs", "gp_physics_table", "physics_batch_members")

"""
    rr_callee(call::SyntaxNode) -> String

The name of the function a call node calls, without a module prefix (`M.f` gives `f`).
"""
function rr_callee(call::SyntaxNode)
    callee = children(call)[1]
    return kind(callee) == K"." ? sourcetext(children(callee)[end]) : sourcetext(callee)
end

"""
    rr_is_results_root(argument::SyntaxNode) -> Bool

Whether a call argument passes the keyword `results_root`: `results_root` alone after the
semicolon, or `results_root = value`.
"""
function rr_is_results_root(argument::SyntaxNode)
    kind(argument) == K"Identifier" && return sourcetext(argument) == "results_root"
    return kind(argument) == K"=" && sourcetext(children(argument)[1]) == "results_root"
end

"""
    rr_passes_results_root(call::SyntaxNode) -> Bool

Whether the call node passes `results_root`: as a keyword argument (after the semicolon,
shorthand or `= value`, or before it as `results_root = value`); for
`physics_batch_members`, which takes paths already resolved and has no such keyword,
whether `results_root` occurs anywhere in its arguments (a path resolved in the call).
"""
function rr_passes_results_root(call::SyntaxNode)
    rr_callee(call) == "physics_batch_members" && return occursin(r"\bresults_root\b", sourcetext(call))
    for argument in children(call)[2:end]
        if kind(argument) == K"parameters"
            any(rr_is_results_root, children(argument)) && return true
        elseif kind(argument) == K"="
            rr_is_results_root(argument) && return true
        end
    end
    return false
end

"""
    rr_signature(definition::SyntaxNode) -> Union{Nothing, SyntaxNode}

The call node of a function definition's signature (its `where` clauses and return type
removed), or `nothing` for an anonymous function or `function f end`.
"""
function rr_signature(definition::SyntaxNode)
    signature = children(definition)[1]
    while kind(signature) in (K"where", K"::") && length(children(signature)) == 2
        signature = children(signature)[1]
    end
    return kind(signature) == K"call" ? signature : nothing
end

"""
    rr_walk!(found::AbstractVector, node::SyntaxNode, enclosing::AbstractString, filename::AbstractString) -> AbstractVector

Append to `found` every call below `node`, plain or broadcast (`f.(x)`), of a function of
RR_RESOLVERS that does not pass `results_root`, as `(; file, line, callee, enclosing, text)`, `enclosing` the name of the
innermost named function around it ("" at top level). Signatures of definitions are not
calls; docstrings and comments are not code (the parser gives them no call nodes).
"""
function rr_walk!(found::AbstractVector, node::SyntaxNode, enclosing::AbstractString, filename::AbstractString)
    is_leaf(node) && return found
    signature = kind(node) == K"function" ? rr_signature(node) : nothing
    inner = signature === nothing ? enclosing : rr_callee(signature)
    if kind(node) in (K"call", K"dotcall") && rr_callee(node) in RR_RESOLVERS && !rr_passes_results_root(node)
        push!(found, (; file = filename, line = first(source_location(node)), callee = rr_callee(node), enclosing, text = sourcetext(node)))
    end
    for (k, child) in enumerate(children(node))
        # The signature (with its where clauses and return type) of a definition.
        k == 1 && signature !== nothing && continue
        rr_walk!(found, child, inner, filename)
    end
    return found
end

"""
    rr_unresolved_calls(source::AbstractString, filename::AbstractString) -> Vector{NamedTuple}

The calls in `source` (the text of the file `filename`) of a function of RR_RESOLVERS that
do not pass `results_root` (`rr_walk!`). Calls are found by parsing, so a call spread over
several lines is read up to its closing parenthesis.
"""
rr_unresolved_calls(source::AbstractString, filename::AbstractString) =
    rr_walk!(NamedTuple[], parseall(SyntaxNode, source; filename), "", filename)
