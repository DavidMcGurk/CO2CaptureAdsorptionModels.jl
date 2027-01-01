# Closed-loop harness, W30: the block-evaluation wrapper of NOMAD 4.5.1's C interface
# (`NOMAD_jll` 4.5.1+0, pinned in Manifest.toml; header
# include/interfaces/CInterface/NomadStdCInterface.h of its artifact). NOMAD is used as a
# package, not as a specified method (closed-loop plan step 1b, amended 2026-12-18). The
# search runs in Float64 only, NOMAD's own number type: an exception to the rule of
# number-type genericity (CL24).

"""
    NOMAD_WRAPPER_PARAMETERS -> Tuple

The NOMAD parameters the wrapper sets itself (`nomad_parameter_lines`,
`add_nomad_directions!` and the `add_nomad_array!` calls of `nomad_search`), refused in a
`NomadSettings`'s `extra` (W36).
"""
const NOMAD_WRAPPER_PARAMETERS = (
    "BB_OUTPUT_TYPE", "DISPLAY_DEGREE", "NB_THREADS_PARALLEL_EVAL", "MAX_BB_EVAL", "BB_MAX_BLOCK_SIZE", "SEED",
    "DIRECTION_TYPE", "LOWER_BOUND", "UPPER_BOUND", "INITIAL_FRAME_SIZE", "MIN_MESH_SIZE",
)

"""
    NOMAD_EXTRA_PARAMETERS -> Tuple

The NOMAD parameters a `NomadSettings`'s `extra` may set (W36), as named in the installed
`NOMAD_jll` 4.5.1+0 artifact's include/nomad/Attribute/: MAX_BLOCK_EVAL
(evaluatorControlGlobalAttributesDefinition.hpp:13), MEGA_SEARCH_POLL and
TRIAL_POINT_MAX_ADD_UP (runAttributesDefinition.hpp:25, :14).
"""
const NOMAD_EXTRA_PARAMETERS = ("MAX_BLOCK_EVAL", "MEGA_SEARCH_POLL", "TRIAL_POINT_MAX_ADD_UP")

"""
    NOMAD_EXTRA_RESETS -> Tuple

NOMAD 4.5.1's defaults of the `NOMAD_EXTRA_PARAMETERS` as parameter lines (attribute
definitions of the installed artifact; MAX_BLOCK_EVAL's INF is read by NOMAD as the
largest `int`), passed to every problem before its own lines. NOMAD keeps every line
passed to any problem in a process-wide set (`Parameters::_paramEntries`, static, GH
src/Param/Parameters.hpp:159) that each later problem reads, a name being replaced only
when it is given again (GH src/Param/AllParameters.cpp:106-151); without these lines an
extra parameter of one search would apply to every later search of the process.
"""
const NOMAD_EXTRA_RESETS = ("MAX_BLOCK_EVAL INF", "MEGA_SEARCH_POLL no", "TRIAL_POINT_MAX_ADD_UP 0")

"""
    NomadSettings

The settings of one NOMAD search, all config values: `max_evaluations`, the evaluation
budget (MAX_BB_EVAL; a hard cap: the wrapper refuses the points of a block beyond it,
`evaluate_block!`); `initial_frame_size`
and `min_mesh_size`, one entry per variable in its scaled unit (INITIAL_FRAME_SIZE,
MIN_MESH_SIZE; the minimum is set on the mesh, since NOMAD maps a stop on the mesh size to
its status 1 and a stop on the frame size to none, GH MainStep.cpp getRunFlag); `direction_type`, the poll directions (DIRECTION_TYPE); `seed` (SEED,
non-negative); `block_size`, the candidates per block (BB_MAX_BLOCK_SIZE; never derived
from the worker count, since NOMAD applies opportunism per block); `extra`, further NOMAD
parameters as name and NOMAD's value text, sorted by name (W36).

    NomadSettings(; max_evaluations::Integer, initial_frame_size::AbstractVector{<:Real}, min_mesh_size::AbstractVector{<:Real}, direction_type::AbstractString, seed::Integer, block_size::Integer, extra::Union{AbstractDict{<:AbstractString}, AbstractVector{<:Pair{<:AbstractString}}} = Pair{String, String}[]) -> NomadSettings

`ArgumentError` naming the value for a budget or block size below 1, a negative seed,
frame sizes that are not positive and finite, or of different lengths. `extra` is checked
by `nomad_extra_parameters`.
"""
struct NomadSettings
    max_evaluations::Int
    initial_frame_size::Vector{Float64}
    min_mesh_size::Vector{Float64}
    direction_type::String
    seed::Int
    block_size::Int
    extra::Vector{Pair{String, String}}
end

function NomadSettings(;
        max_evaluations::Integer, initial_frame_size::AbstractVector{<:Real}, min_mesh_size::AbstractVector{<:Real},
        direction_type::AbstractString, seed::Integer, block_size::Integer,
        extra::Union{AbstractDict{<:AbstractString}, AbstractVector{<:Pair{<:AbstractString}}} = Pair{String, String}[],
    )
    max_evaluations >= 1 || throw(ArgumentError("max_evaluations must be at least 1, got $max_evaluations"))
    block_size >= 1 || throw(ArgumentError("block_size must be at least 1, got $block_size"))
    seed >= 0 || throw(ArgumentError("seed must be non-negative, got $seed"))
    for (name, sizes) in (("initial_frame_size", initial_frame_size), ("min_mesh_size", min_mesh_size))
        all(s -> isfinite(s) && s > 0, sizes) || throw(ArgumentError("$name must be positive and finite, got $sizes"))
    end
    length(initial_frame_size) == length(min_mesh_size) || throw(
        ArgumentError("initial_frame_size has $(length(initial_frame_size)) entries, min_mesh_size $(length(min_mesh_size))"),
    )
    return NomadSettings(
        max_evaluations, Float64.(initial_frame_size), Float64.(min_mesh_size), String(direction_type), seed, block_size,
        nomad_extra_parameters(extra, direction_type, block_size),
    )
end

"""
    nomad_extra_parameters(extra::Union{AbstractDict{<:AbstractString}, AbstractVector{<:Pair{<:AbstractString}}}, direction_type::AbstractString, block_size::Integer) -> Vector{Pair{String, String}}

The extra NOMAD parameters `extra` (name => value) as name and NOMAD's value text, sorted
by name: MEGA_SEARCH_POLL a `Bool` (`yes` or `no`); MAX_BLOCK_EVAL an `Integer`, not a
`Bool`, at least 1; TRIAL_POINT_MAX_ADD_UP an `Integer`, not a `Bool`, from 1 to
`block_size`, and only with `direction_type` "ORTHO 2N" (with other poll directions NOMAD
fails only at solve, with status -7, after which later solves in the process fail).
`ArgumentError` naming the parameter, in this order: a name the wrapper sets
(`NOMAD_WRAPPER_PARAMETERS`, compared without case, as NOMAD reads names); a name not in
`NOMAD_EXTRA_PARAMETERS`; a repeated name; a value of the wrong kind or range; the -7
combination. Closed-loop plan Sec. 3, W36.
"""
function nomad_extra_parameters(
        extra::Union{AbstractDict{<:AbstractString}, AbstractVector{<:Pair{<:AbstractString}}}, direction_type::AbstractString,
        block_size::Integer,
    )
    entries = [String(name) => value for (name, value) in pairs_of(extra)]
    for (name, _) in entries
        uppercase(name) in NOMAD_WRAPPER_PARAMETERS && throw(
            ArgumentError("the extra NOMAD parameter $name is set by the wrapper itself and cannot be given in extra"),
        )
    end
    for (name, _) in entries
        name in NOMAD_EXTRA_PARAMETERS || throw(
            ArgumentError("unknown extra NOMAD parameter $name; the allowed names are $(join(NOMAD_EXTRA_PARAMETERS, ", "))"),
        )
    end
    names = first.(entries)
    for name in names
        count(==(name), names) > 1 && throw(ArgumentError("the extra NOMAD parameter $name is given more than once"))
    end
    lines = Pair{String, String}[]
    for (name, value) in entries
        text = if name == "MEGA_SEARCH_POLL"
            value isa Bool || throw(ArgumentError("MEGA_SEARCH_POLL must be true or false, got $(repr(value))"))
            value ? "yes" : "no"
        else
            bounded = name == "TRIAL_POINT_MAX_ADD_UP"
            value isa Integer && !(value isa Bool) && value >= 1 && (!bounded || value <= block_size) || throw(
                ArgumentError(
                    "$name must be an integer from 1" * (bounded ? " to block_size = $block_size" : "") * ", got $(repr(value))",
                ),
            )
            string(value)
        end
        push!(lines, name => text)
    end
    "TRIAL_POINT_MAX_ADD_UP" in names && direction_type != "ORTHO 2N" && throw(
        ArgumentError(
            "TRIAL_POINT_MAX_ADD_UP needs direction_type = \"ORTHO 2N\", got $(repr(direction_type)) " *
                "(NOMAD 4.5.1 fails such a solve with status -7)",
        ),
    )
    return sort!(lines; by = first)
end

"""
    pairs_of(extra::Union{AbstractDict, AbstractVector{<:Pair}}) -> Any

The name-value pairs of a table or of a vector of pairs, in the vector's order.
"""
pairs_of(extra::AbstractDict) = collect(extra)
pairs_of(extra::AbstractVector{<:Pair}) = extra

"""
    NomadEvaluation

One evaluation NOMAD asked for: the point `x`, the `outputs` the evaluator returned
(objective, then constraint), whether it succeeded (`ok`) and the number of the
`block` it came in (from 1, in call order).
"""
struct NomadEvaluation
    x::Vector{Float64}
    outputs::Vector{Float64}
    ok::Bool
    block::Int
end

"""
    NomadOutcome

The result of `nomad_search`: NOMAD's return `status` (header NomadStdCInterface.h:81-93),
the chosen point `x`, its `outputs` as the evaluator returned them (not NOMAD's copy,
which the C interface rounds to six decimals), whether it is `feasible`, every
`evaluation` in block order, and the number of points `refused` by the cap (the tail of
the block that reached the budget, neither evaluated nor recorded).
"""
struct NomadOutcome
    status::Int
    x::Vector{Float64}
    outputs::Vector{Float64}
    feasible::Bool
    evaluations::Vector{NomadEvaluation}
    refused::Int
end

"""
    NomadContext

The state shared with the C callbacks during one search: the `evaluate` function, the
evaluation `record`, the evaluation `budget`, the number of blocks so far, the number of
points `refused` by the cap, and the first exception (with its backtrace) that the
evaluator threw or the cap raised, after which no point is evaluated.

    NomadContext(evaluate::Any, budget::Integer) -> NomadContext

A fresh context: empty record, no block, nothing refused, no failure.
"""
mutable struct NomadContext
    const evaluate::Any
    const record::Vector{NomadEvaluation}
    const budget::Int
    blocks::Int
    refused::Int
    failure::Any
end

NomadContext(evaluate::Any, budget::Integer) = NomadContext(evaluate, NomadEvaluation[], budget, 0, 0, nothing)

"""
    NOMAD_TRANSFER_RESOLUTION

1e-6, the resolution of the C interface's transfer of outputs to NOMAD, which writes
each with six decimals (`std::to_string`, CPP L586).
"""
const NOMAD_TRANSFER_RESOLUTION = 1.0e-6

"""
    transferred_constraint(c::Real) -> Real

The constraint value handed to NOMAD for the evaluator's `c`: `c` itself if `c <= 0`,
otherwise at least `NOMAD_TRANSFER_RESOLUTION`, so that a violation smaller than the
transfer's resolution is not rounded to 0 and read by NOMAD as feasible. NOMAD's
feasible set then equals the evaluator's (c <= 0). Decision (a) of 2026-12-19, after the
CI failure of CL24 (d).
"""
transferred_constraint(c::Real) = c > 0 ? max(c, NOMAD_TRANSFER_RESOLUTION) : c

"""
    evaluate_block!(context::NomadContext, k::Integer, n::Integer, x::Ptr{Cdouble}, out::Ptr{Cdouble}, count_eval::Ptr{Bool}, eval_ok::Ptr{Bool}) -> Nothing

Evaluates the first m = min(`k`, budget - recorded) of the `k` points of `n` inputs at `x`
(point after point) with the context's evaluator and writes the 2 outputs of each point to
`out`, its success to `eval_ok` and `true` to `count_eval`, each at the point's own
position, so the result does not depend on the order in which the evaluator computed them.
The hard cap: the k - m points of the tail are refused (returned failed, NaN, and counted;
not recorded; added to the context's `refused`), and the evaluator never sees them. NOMAD
counts every point with `count_eval` true and sends a block only while its count is below
MAX_BB_EVAL (NOMAD 4.5.1 src/Eval/EvaluatorControl.cpp:1340-1347), so m >= 1 for every
block it sends, and it stops once the record reaches the budget (EvaluatorControl.cpp:1673,
2418). A block that arrives with the record already at the budget breaks that contract: it
is stored as the context's failure, and its points are returned failed and counted, the
evaluator not called. An exception of the evaluator is stored in the context and every
point of this and later blocks is returned as failed. Nothing is thrown into C.
"""
function evaluate_block!(
        context::NomadContext, k::Integer, n::Integer, x::Ptr{Cdouble}, out::Ptr{Cdouble}, count_eval::Ptr{Bool},
        eval_ok::Ptr{Bool},
    )
    context.blocks += 1
    m = min(k, context.budget - length(context.record))
    if m < 1
        message = "NOMAD sent a block of $k points with the record already at the budget of $(context.budget) evaluations"
        context.failure === nothing && (context.failure = (ErrorException(message), backtrace()))
        for i in 1:k
            unsafe_store!(out, NaN, 2 * (i - 1) + 1)
            unsafe_store!(out, NaN, 2 * (i - 1) + 2)
            unsafe_store!(eval_ok, false, i)
            unsafe_store!(count_eval, true, i)
        end
        return nothing
    end
    context.refused += k - m
    points = [unsafe_load(x, (i - 1) * n + j) for j in 1:n, i in 1:m]
    outputs, ok = fill(NaN, 2, m), fill(false, m)
    if context.failure === nothing
        try
            returned_outputs, returned_ok = context.evaluate(points)
            size(returned_outputs) == (2, m) && length(returned_ok) == m ||
                error("the evaluator returned outputs of size $(size(returned_outputs)) and $(length(returned_ok)) flags for $m points")
            # Converted here, inside the guard, so that a value of another type never fails below, in NOMAD's C frames.
            outputs, ok = convert(Matrix{Float64}, returned_outputs), convert(Vector{Bool}, returned_ok)
        catch exception
            context.failure = (exception, catch_backtrace())
            outputs, ok = fill(NaN, 2, m), fill(false, m)
        end
    end
    for i in 1:k
        # A failed or refused point passes NaN, which NOMAD cannot parse as an output; the record keeps the evaluator's values.
        evaluated = i <= m && ok[i]
        unsafe_store!(out, evaluated ? outputs[1, i] : NaN, 2 * (i - 1) + 1)
        unsafe_store!(out, evaluated ? transferred_constraint(outputs[2, i]) : NaN, 2 * (i - 1) + 2)
        unsafe_store!(eval_ok, evaluated, i)
        unsafe_store!(count_eval, true, i)
        i <= m && push!(context.record, NomadEvaluation(points[:, i], outputs[:, i], ok[i], context.blocks))
    end
    return nothing
end

"""
    nomad_block(block_size::Cint, nb_inputs::Cint, x::Ptr{Cdouble}, nb_outputs::Cint, out::Ptr{Cdouble}, count_eval::Ptr{Bool}, eval_ok::Ptr{Bool}, data::Ptr{Cvoid}) -> Nothing

NOMAD's `Callback_BB_block` (header NomadStdCInterface.h:36-37): `evaluate_block!` on the
context `data` points to.
"""
function nomad_block(
        block_size::Cint, nb_inputs::Cint, x::Ptr{Cdouble}, nb_outputs::Cint, out::Ptr{Cdouble}, count_eval::Ptr{Bool},
        eval_ok::Ptr{Bool}, data::Ptr{Cvoid},
    )
    evaluate_block!(unsafe_pointer_to_objref(data)::NomadContext, block_size, nb_inputs, x, out, count_eval, eval_ok)
    return nothing
end

"""
    nomad_single(nb_inputs::Cint, x::Ptr{Cdouble}, nb_outputs::Cint, out::Ptr{Cdouble}, count_eval::Ptr{Bool}, data::Ptr{Cvoid}) -> Bool

NOMAD's `Callback_BB_single` (header NomadStdCInterface.h:34-35), which the C interface
requires beside the block callback: one point as a block of one; its success.
"""
function nomad_single(
        nb_inputs::Cint, x::Ptr{Cdouble}, nb_outputs::Cint, out::Ptr{Cdouble}, count_eval::Ptr{Bool}, data::Ptr{Cvoid},
    )
    ok = Ref(false)
    GC.@preserve ok begin
        evaluate_block!(
            unsafe_pointer_to_objref(data)::NomadContext, 1, nb_inputs, x, out, count_eval,
            Base.unsafe_convert(Ptr{Bool}, ok),
        )
    end
    return ok[]
end

"""
    add_nomad_parameter!(problem::Ptr{Cvoid}, line::AbstractString) -> Ptr{Cvoid}

`problem` with the parameter line `line` ("KEYWORD value") added; an error naming it if
NOMAD refuses it.
"""
function add_nomad_parameter!(problem::Ptr{Cvoid}, line::AbstractString)
    ccall((:addNomadParam, NOMAD_jll.libnomadCInterface), Bool, (Ptr{Cvoid}, Cstring), problem, line) ||
        throw(ArgumentError("NOMAD refused the parameter \"$line\""))
    return problem
end

"""
    check_nomad_settings(settings::NomadSettings) -> NomadSettings

`settings`, or the `ArgumentError` of `add_nomad_parameter!` naming the line NOMAD refuses
(an unknown `direction_type`, for example), found by passing the settings to a throwaway
NOMAD problem of the settings' dimension; nothing is solved. Lets a config be refused
before any run directory is made.
"""
function check_nomad_settings(settings::NomadSettings)
    single = @cfunction(nomad_single, Bool, (Cint, Ptr{Cdouble}, Cint, Ptr{Cdouble}, Ptr{Bool}, Ptr{Cvoid}))
    n = length(settings.initial_frame_size)
    problem = ccall(
        (:createNomadProblem, NOMAD_jll.libnomadCInterface), Ptr{Cvoid}, (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Cint), single, C_NULL, n, 2,
    )
    problem == C_NULL && error("NOMAD could not create the problem")
    try
        for line in (NOMAD_EXTRA_RESETS..., nomad_parameter_lines(settings)...)
            add_nomad_parameter!(problem, line)
        end
        add_nomad_directions!(problem, settings.direction_type)
    finally
        ccall((:freeNomadProblem, NOMAD_jll.libnomadCInterface), Cvoid, (Ptr{Cvoid},), problem)
    end
    return settings
end

"""
    nomad_parameter_lines(settings::NomadSettings) -> Vector{String}

The parameter lines `nomad_search` passes: outputs `OBJ PB`, display off, one NOMAD thread,
and the budget, block size and seed of `settings` (the poll directions go through
`add_nomad_directions!`), then one line per entry of `settings.extra`, in name order (W36).
"""
function nomad_parameter_lines(settings::NomadSettings)
    return [
        "BB_OUTPUT_TYPE OBJ PB", "DISPLAY_DEGREE 0", "NB_THREADS_PARALLEL_EVAL 1",
        "MAX_BB_EVAL $(settings.max_evaluations)", "BB_MAX_BLOCK_SIZE $(settings.block_size)",
        "SEED $(settings.seed)", ("$name $value" for (name, value) in settings.extra)...,
    ]
end

"""
    add_nomad_directions!(problem::Ptr{Cvoid}, direction_type::AbstractString) -> Ptr{Cvoid}

`problem` with DIRECTION_TYPE set through NOMAD's typed setter (`addNomadStringParam`,
which converts the name and refuses an unknown one; the generic line setter only warns,
CPP L272-282), or an `ArgumentError` naming it.
"""
function add_nomad_directions!(problem::Ptr{Cvoid}, direction_type::AbstractString)
    accepted = ccall(
        (:addNomadStringParam, NOMAD_jll.libnomadCInterface), Bool, (Ptr{Cvoid}, Cstring, Cstring),
        problem, "DIRECTION_TYPE", direction_type,
    )
    accepted || throw(ArgumentError("NOMAD refused direction_type = $(repr(direction_type))"))
    return problem
end

"""
    add_nomad_array!(problem::Ptr{Cvoid}, keyword::AbstractString, values::Vector{Float64}) -> Ptr{Cvoid}

`problem` with the per-variable parameter `keyword` set to `values`; an error naming it
if NOMAD refuses it.
"""
function add_nomad_array!(problem::Ptr{Cvoid}, keyword::AbstractString, values::Vector{Float64})
    accepted = ccall(
        (:addNomadArrayOfDoubleParam, NOMAD_jll.libnomadCInterface), Bool, (Ptr{Cvoid}, Cstring, Ptr{Cdouble}),
        problem, keyword, values,
    )
    accepted || error("NOMAD refused $keyword = $values")
    return problem
end

"""
    nomad_search(evaluate::Any, x0::AbstractVector{<:Real}, lower::AbstractVector{<:Real}, upper::AbstractVector{<:Real}, settings::NomadSettings) -> NomadOutcome

One NOMAD search (MADS with the progressive barrier) from `x0` over the box [`lower`,
`upper`], minimising the first output subject to the second being at most 0. `evaluate`
takes a block of points (a matrix, one column per point, Float64) and returns the
outputs (2 × points: objective, constraint) and a success flag per point; a failed point
is never chosen. A fresh NOMAD problem and result per call; display off, one NOMAD
thread, outputs `OBJ PB`, the settings as given. The chosen point is the evaluated point
of NOMAD's first solution (`nomad_result`): NOMAD's solution can differ from it below
NOMAD's precision of 1e-13 when its cache entry holds an earlier point of the same cell
(`nomad_solution_entry`), so the
outcome holds the point the evaluator saw. NOMAD's first solution is its best feasible
point if one was found, else its least-violation point
(CPP L700-756; in the infeasible case index 0 is a least-h point, ties in cache order,
ART CacheBase.hpp:406-409). The violation is h = max(constraint, 0)² (H_NORM L2, ART
runAttributes:41), feasible if h < H_MIN + 1e-13 (GH src/Eval/Eval.cpp L143; ART
Util/defines.hpp:113). Outputs reach NOMAD rounded to six decimals (`std::to_string`, CPP
L586), so the chosen point's outputs are read from the evaluation record, and a positive
constraint below 1e-6 is handed over as 1e-6 (`transferred_constraint`) so that NOMAD
never reads a violation as feasible; objectives within 1e-6 of each other tie. The budget
is a hard cap (`evaluate_block!`): the evaluator sees at most `max_evaluations` points,
exactly that many when the budget ends the search, and the points of a block beyond it
are refused and counted in `refused`. NOMAD's path up to the budget is the one it takes
without the cap, since MAX_BB_EVAL only stops it (EvaluatorControl.cpp:1673, 2418; its
other use, the MAX_EVAL default, is for granular variables only,
EvaluatorControlGlobalParameters.cpp:139-165). NOMAD may evaluate the chosen point more
than once; its outputs are those of its first successful exact record entry. If no
evaluation succeeded, `x` and the outputs are empty. NOMAD's cache and random-number
generator are process-wide (ART RNG.hpp:218-223, CacheBase.hpp:113) and reset after each
solve (GH MainStep.cpp L1063-1091), so one search must not overlap another. Sources: CPP =
GH interfaces/CInterface/NomadStdCInterface.cpp and GH = github.com/bbopt/nomad at tag
v.4.5.1; ART = the installed `NOMAD_jll` 4.5.1+0 artifact's include/. An
exception from `evaluate`, or the cap's failure for a block past the budget, is rethrown
after the solve; an error for a NOMAD status of
-7 or -8 (wrong parameters, evaluation error). `ArgumentError`, before NOMAD is called,
naming the values for inconsistent dimensions, a lower bound not below the upper one,
or `x0` outside the box. Closed-loop plan Sec. 2.3, step 1b.
"""
function nomad_search(
        evaluate::Any, x0::AbstractVector{<:Real}, lower::AbstractVector{<:Real}, upper::AbstractVector{<:Real},
        settings::NomadSettings,
    )
    n = length(x0)
    length(lower) == n && length(upper) == n && length(settings.initial_frame_size) == n || throw(
        ArgumentError(
            "x0 has $n entries, lower $(length(lower)), upper $(length(upper)), the frame sizes " *
                "$(length(settings.initial_frame_size))",
        ),
    )
    all(lower .< upper) || throw(ArgumentError("lower must be below upper in every entry, got $lower and $upper"))
    all(lower .<= x0 .<= upper) || throw(
        ArgumentError("x0 = $x0 lies outside " * join(("[$(lower[j]), $(upper[j])]" for j in 1:n), " x ")),
    )
    context = NomadContext(evaluate, settings.max_evaluations)
    single = @cfunction(nomad_single, Bool, (Cint, Ptr{Cdouble}, Cint, Ptr{Cdouble}, Ptr{Bool}, Ptr{Cvoid}))
    block = @cfunction(
        nomad_block, Cvoid, (Cint, Cint, Ptr{Cdouble}, Cint, Ptr{Cdouble}, Ptr{Bool}, Ptr{Bool}, Ptr{Cvoid})
    )
    problem = ccall((:createNomadProblem, NOMAD_jll.libnomadCInterface), Ptr{Cvoid}, (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Cint), single, block, n, 2)
    problem == C_NULL && error("NOMAD could not create the problem")
    result = ccall((:createNomadResult, NOMAD_jll.libnomadCInterface), Ptr{Cvoid}, ())
    status, chosen, feasible = 0, Float64[], false
    try
        for line in (NOMAD_EXTRA_RESETS..., nomad_parameter_lines(settings)...)
            add_nomad_parameter!(problem, line)
        end
        add_nomad_directions!(problem, settings.direction_type)
        add_nomad_array!(problem, "LOWER_BOUND", Float64.(lower))
        add_nomad_array!(problem, "UPPER_BOUND", Float64.(upper))
        add_nomad_array!(problem, "INITIAL_FRAME_SIZE", settings.initial_frame_size)
        add_nomad_array!(problem, "MIN_MESH_SIZE", settings.min_mesh_size)
        start = Float64.(x0)
        GC.@preserve context start begin
            status = ccall(
                (:solveNomadProblem, NOMAD_jll.libnomadCInterface), Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Ptr{Cdouble}, Ptr{Cvoid}),
                result, problem, 1, start, pointer_from_objref(context),
            )
        end
        if ccall((:nbSolutionsNomadResult, NOMAD_jll.libnomadCInterface), Cint, (Ptr{Cvoid},), result) >= 1
            chosen = zeros(n)
            ccall((:loadInputSolutionsNomadResult, NOMAD_jll.libnomadCInterface), Bool, (Ptr{Cdouble}, Cint, Ptr{Cvoid}), chosen, 1, result)
            feasible = ccall((:feasibleSolutionsFoundNomadResult, NOMAD_jll.libnomadCInterface), Bool, (Ptr{Cvoid},), result)
        end
    finally
        ccall((:freeNomadResult, NOMAD_jll.libnomadCInterface), Cvoid, (Ptr{Cvoid},), result)
        ccall((:freeNomadProblem, NOMAD_jll.libnomadCInterface), Cvoid, (Ptr{Cvoid},), problem)
    end
    if context.failure !== nothing
        exception, _ = context.failure
        throw(exception)
    end
    status in (-7, -8) && error("NOMAD returned status $status (header NomadStdCInterface.h:81-93)")
    return nomad_result(status, chosen, feasible, context.record, context.refused)
end

"""
    NOMAD_EPSILON -> Float64

NOMAD 4.5.1's precision of comparisons, `Double::_epsilon` (GH src/Math/Double.cpp:62),
DEFAULT_EPSILON = 1e-13 (ART Util/defines.hpp:113). The wrapper never changes it: EPSILON is
not among `NOMAD_EXTRA_PARAMETERS`.
"""
const NOMAD_EPSILON = 1.0e-13

"""
    nomad_same_point(a::AbstractVector{<:Real}, b::AbstractVector{<:Real}) -> Bool

Whether NOMAD 4.5.1 holds `a` and `b` as one point: the same dimension and, in every
coordinate, the same trunk `NOMAD_EPSILON * floor(x / NOMAD_EPSILON)` (GH
src/Math/Double.cpp:173-182), the order its cache uses (`Point::weakLess`, GH
src/Math/Point.cpp:98-128; `EvalPointCompare`, ART Eval/EvalPoint.hpp:476-489): one cache
entry per cell, holding the first point inserted into it (GH src/Cache/CacheSet.cpp:291-296).
"""
function nomad_same_point(a::AbstractVector{<:Real}, b::AbstractVector{<:Real})
    # NOMAD's own expression, in the same Float64 arithmetic, so that the identity is its to the bit.
    trunk = x -> NOMAD_EPSILON * floor(Float64(x) / NOMAD_EPSILON)
    return length(a) == length(b) && all(trunk(a[i]) == trunk(b[i]) for i in eachindex(a, b))
end

"""
    nomad_solution_entry(record::AbstractVector{NomadEvaluation}, chosen::AbstractVector{<:Real}) -> Int

The index in `record` of NOMAD's solution `chosen`, among the successful entries only: the
first exact copy if there is one; otherwise the first entry that NOMAD holds as the same
point (`nomad_same_point`) when all such entries are copies of one point. NOMAD returns
the coordinates of a cache entry (GH interfaces/CInterface/NomadStdCInterface.cpp:709-727),
which keeps the first point inserted into its cell and takes the evaluation of any later
point of the cell that is evaluated (GH src/Cache/CacheSet.cpp:312-338, 1117-1130): when the
first point was never evaluated, or failed, the solution equals a recorded point only to
NOMAD's precision (task 845953_81, 2027-01-01; PSE GP plan Sec. 11.19). An error naming
the points when the same-point entries are two or more distinct points, and when there is
no such entry.
"""
function nomad_solution_entry(record::AbstractVector{NomadEvaluation}, chosen::AbstractVector{<:Real})
    k = findfirst(e -> e.ok && e.x == chosen, record)
    k === nothing || return k
    same = findall(e -> e.ok && nomad_same_point(e.x, chosen), record)
    isempty(same) && error("NOMAD's solution $chosen is not among the successful evaluations")
    points = unique(record[i].x for i in same)
    length(points) == 1 || error(
        "NOMAD's solution $chosen is the same point, to NOMAD's precision $NOMAD_EPSILON, as " *
            "$(length(points)) distinct successful evaluations: " * join(string.(points), ", "),
    )
    return first(same)
end

"""
    nomad_result(status::Integer, chosen::AbstractVector{<:Real}, feasible::Bool, record::AbstractVector{NomadEvaluation}, refused::Integer) -> NomadOutcome

The outcome of a solve with NOMAD status `status`, solution `chosen` (empty if none) and
feasibility `feasible`: the record entry of the solution (`nomad_solution_entry`) gives
the point, a copy of the point the evaluator saw, and its outputs, so a decision is
always an evaluated point with its own outputs. Without a solution, the point and
outputs are empty and the outcome infeasible.
"""
function nomad_result(status::Integer, chosen::AbstractVector{<:Real}, feasible::Bool, record::AbstractVector{NomadEvaluation}, refused::Integer)
    isempty(chosen) && return NomadOutcome(status, Float64[], Float64[], false, record, refused)
    entry = record[nomad_solution_entry(record, chosen)]
    return NomadOutcome(status, copy(entry.x), entry.outputs, feasible, record, refused)
end
