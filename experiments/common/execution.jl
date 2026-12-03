# The `[execution]` thread settings of an experiment config (A2b W7), checked against the
# running process and applied. Included by experiments/common/haghpanah2013.jl and by
# experiments/x2d_productivity_basis.jl and experiments/x2b_exit_velocity.jl, which load
# neither Mocca nor haghpanah2013.jl; the checks of single config entries come from
# config_checks.jl, which the launcher shares without this file.
using LinearAlgebra: BLAS

# Base.include: the scripts are included into a bare Module() by the tests, which has no `include`.
Base.include(@__MODULE__, joinpath(@__DIR__, "config_checks.jl"))

"""
    apply_execution(config::AbstractDict) -> NamedTuple{(:julia_threads, :blas_threads), Tuple{Int, Int}}

Check the config's `[execution]` settings against the running process and apply them:
refuse, changing nothing, a `julia_threads` other than `Threads.nthreads()`, which is
fixed when Julia starts (`--threads`); then set the BLAS thread count to `blas_threads`.
Return the settings. Called before the run directory is made, so that the provenance
records the BLAS thread count the run uses.
"""
function apply_execution(config::AbstractDict)
    settings = execution_settings(config)
    settings.julia_threads == Threads.nthreads() || throw(
        ArgumentError(
            "[execution] julia_threads = $(settings.julia_threads), but this process runs " *
                "$(Threads.nthreads()) Julia threads; start Julia with --threads=$(settings.julia_threads)",
        ),
    )
    BLAS.set_num_threads(settings.blas_threads)
    return settings
end
