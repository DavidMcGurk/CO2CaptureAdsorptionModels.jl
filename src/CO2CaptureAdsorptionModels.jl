"""
    CO2CaptureAdsorptionModels

Models of fixed-bed adsorption CO2 capture processes and the experiments run on them,
built on Mocca.jl where it fits. Equations, parameters and metric definitions come from
the specs in `docs/specs/`; departures from a cited method are logged in
`docs/deviations.md`. All quantities are in SI units.
"""
module CO2CaptureAdsorptionModels

using Dates: Dates, DateTime, UTC, now
using SHA: sha256
using StableRNGs: StableRNG
using TOML: TOML

include("runs.jl")
include("reference.jl")

export Run, results_root, start_run, finish_run, write_output, run_rng
export ReferenceEntry, ReferenceCheck, ReferenceStatus, REFERENCE_PASS, REFERENCE_FAIL, REFERENCE_EXCLUDED
export load_reference, reference_check

end
