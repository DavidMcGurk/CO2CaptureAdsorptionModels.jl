# Helpers of the nominal retune tests (test/haghpanah2013/nominal_retune.jl, fast tier, and
# test/validation/nominal_retune.jl), with no test sets.
using CO2CaptureAdsorptionModels
using TOML: TOML

@isdefined(call_sandbox) || include("../sandbox.jl")

const NR_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
const NR_CONFIG = joinpath(NR_REPOSITORY, "experiments", "configs", "nominal_retune.toml")
const NR_SMOKE = joinpath(NR_REPOSITORY, "experiments", "configs", "nominal_retune_smoke.toml")

"""
    nr_sandbox() -> Module

A fresh module with experiments/nominal_retune.jl included.
"""
function nr_sandbox()
    sandbox = Module(gensym(:nominal_retune))
    Base.include(sandbox, joinpath(NR_REPOSITORY, "experiments", "nominal_retune.jl"))
    return sandbox
end

"""
    nr_session_copy(config::AbstractDict; changes::Tuple = ()) -> String

The config `config` with `[execution] julia_threads` set to this session's thread count
and the `"table.entry" => value` `changes` applied, written under `mktempdir()`; return
its path.
"""
function nr_session_copy(config::AbstractDict; changes::Tuple = ())
    copy = deepcopy(config)
    copy["execution"]["julia_threads"] = Threads.nthreads()
    for (key, value) in changes
        table, entry = split(key, '.')
        copy[table][entry] = value
    end
    path = joinpath(mktempdir(), "nominal_retune.toml")
    open(io -> TOML.print(io, copy), path, "w")
    return path
end

const NR_SANDBOX = nr_sandbox()
