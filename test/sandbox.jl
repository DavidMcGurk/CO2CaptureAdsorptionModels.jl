# Access to the globals of sandbox modules, the fresh modules the tests include an
# experiment script into. The script's bindings are defined by `Base.include`, in a world
# newer than the one the calling code runs in, so reading them there with `getfield` is
# an access from a world prior to their definition (Julia 1.12 world age for global
# bindings), a warning now and an error under `julia --depwarn=error`. Both helpers read
# the binding in the latest world.

"""
    sandbox_global(sandbox::Module, name::Symbol) -> Any

The global `name` of `sandbox` as the latest world sees it.
"""
sandbox_global(sandbox::Module, name::Symbol) = Base.invokelatest(getfield, sandbox, name)

"""
    call_sandbox(sandbox::Module, name::Symbol, args::Any...) -> Any

Call the function `name` of `sandbox` with the positional `args`, looking it up and
calling it in the latest world. A call with keywords is written
`Base.invokelatest(sandbox_global(sandbox, name), args...; kwargs...)`.
"""
call_sandbox(sandbox::Module, name::Symbol, args::Any...) = Base.invokelatest(sandbox_global(sandbox, name), args...)

# Sandboxes shared within a test process, keyed by script path. Including a long script
# compiles it anew in every fresh module; a script whose tests neither change its globals
# nor depend on when it was included is included once and its module reused.
const SHARED_SANDBOXES = Dict{String, Module}()

"""
    shared_sandbox(script::AbstractString) -> Module

The module with the script at `script` included, built on the first call in this process
and returned unchanged on later calls.
"""
function shared_sandbox(script::AbstractString)
    return get!(SHARED_SANDBOXES, script) do
        sandbox = Module(gensym(Symbol(splitext(basename(script))[1])))
        Base.include(sandbox, script)
        sandbox
    end
end
