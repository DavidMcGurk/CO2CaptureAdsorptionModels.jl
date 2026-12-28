# The states of the single decisions of the PSE Gaussian processes
# (docs/plans/pse-gaussian-processes.md, question 9; test list 6, Sec. 11.6, SD2 and
# questions 2 and 9): reads the launch runs and split named in the config, the study's
# t_solve from the named closed-loop config and stratum 2's range from the fitting samples
# of the three named fit runs (refused if their ranges differ), draws the states with
# `decision_states` and writes them as CSV `run_id,cycle,point,stratum` (stratum 1 first).
# Report mode writes, per test run, the number of cycles with a decision point drawable in
# each stratum, to choose the spacing before the states are drawn. Paths in the config are
# relative to the repository root or absolute. `--results-root=<dir>` reads relative paths
# under `results/` (in this config and in the fit runs' configs) from `<dir>` instead, for
# a checkout without the run outputs, such as a worktree; outputs still go to this checkout.
#
#     julia --project tools/gp_decision_states.jl tools/gp_decision_states.toml [states|report] [--results-root=<dir>]
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using TOML: TOML

Base.include(@__MODULE__, joinpath(@__DIR__, "..", "experiments", "common", "gp_common.jl"))

const STATES_TOP = ("seed", "inputs", "states", "output")
const STATES_INPUTS = ("batch", "run_list", "runs_root", "split", "closed_loop", "fits")
const STATES_STATES = ("band", "n_in", "n_out", "spacing")
const STATES_OUTPUT = ("states", "report")

"""
    states_settings(config::AbstractDict) -> NamedTuple

The checked config: `seed`, `inputs`, `band` (1, open), `n_in`, `n_out`, `spacing`
(cycles) and `output` (the `[output]` table). Refuses an unknown or missing entry, a band
that is not two increasing values, `n_in` or `n_out` below 0, `spacing` below 1 and a
`fits` list that does not name three fit runs.
"""
function states_settings(config::AbstractDict)
    unknown = setdiff(keys(config), STATES_TOP)
    isempty(unknown) || throw(ArgumentError("config: unknown entries $(sort!(collect(unknown)))"))
    seed = CO2CaptureAdsorptionModels.config_seed(config)
    inputs = gp_table(config, "inputs", STATES_INPUTS)
    states = gp_table(config, "states", STATES_STATES)
    output = gp_table(config, "output", STATES_OUTPUT)
    band = states["band"]
    (band isa AbstractVector{<:Real} && length(band) == 2 && band[1] < band[2]) ||
        throw(ArgumentError("config [states]: band must be two increasing y_feed values (1), got $(repr(band))"))
    states["n_in"] >= 0 && states["n_out"] >= 0 || throw(ArgumentError("config [states]: n_in and n_out must be at least 0"))
    states["spacing"] >= 1 || throw(ArgumentError("config [states]: spacing must be at least 1 cycle, got $(states["spacing"])"))
    fits = inputs["fits"]
    (fits isa AbstractVector{<:AbstractString} && length(fits) == 3) ||
        throw(ArgumentError("config [inputs]: fits must name three fit run directories, got $(repr(fits))"))
    return (;
        seed, inputs, band = (Float64(band[1]), Float64(band[2])), n_in = Int(states["n_in"]), n_out = Int(states["n_out"]),
        spacing = Int(states["spacing"]), output,
    )
end

"""
    study_t_solve(path::AbstractString) -> Float64

The study's solve time t_solve (s), `[timing] t_solve` of the closed-loop config at
`path`. Refuses a missing, non-numeric, non-finite or negative value.
"""
function study_t_solve(path::AbstractString)
    t_solve = get(get(TOML.parsefile(path), "timing", Dict{String, Any}()), "t_solve", nothing)
    (t_solve isa Real && !(t_solve isa Bool) && isfinite(t_solve) && t_solve >= 0) ||
        throw(ArgumentError("$path: [timing] t_solve must be a finite time >= 0 s, got $(repr(t_solve))"))
    return Float64(t_solve)
end

"""
    fits_range(fits::AbstractVector{<:AbstractString}, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing) -> Tuple{Float64, Float64}

The closed range (min, max) of y_feed (1) at tau over the fitting samples of each fit run
in `fits` (`restore_fit_run`, paths by `gp_path` with `results_root`); refuses fits whose
ranges differ, naming them.
"""
function fits_range(fits::AbstractVector{<:AbstractString}, repository::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
    ranges = map(fits) do f
        extrema(s.y_feed for s in restore_fit_run(gp_path(f, repository; results_root), repository; results_root).training)
    end
    allequal(ranges) || throw(ArgumentError("the fits' y_feed ranges differ: $(join(("$f: $r" for (f, r) in zip(fits, ranges)), "; "))"))
    return first(ranges)
end

"""
    stratum_counts(samples::AbstractVector{<:GPSample}, test_runs::AbstractVector{<:AbstractString}, band::Tuple{Real, Real}, range::Tuple{Real, Real}, t_solve::Real) -> Vector{NTuple{3, Any}}

Per test run (in the order of `test_runs`): the run, and the number of its cycles with a
decision point admissible at `t_solve` (s; committed t_ads >= tau + t_solve) with y_feed
(1) in the open `band` (stratum 1) and in the closed `range` (stratum 2), as
`decision_states` draws them.
"""
function stratum_counts(
        samples::AbstractVector{<:GPSample}, test_runs::AbstractVector{<:AbstractString}, band::Tuple{Real, Real},
        range::Tuple{Real, Real}, t_solve::Real,
    )
    drawable = filter(s -> s.label == "decision" && s.t_ads_s >= s.tau_s + t_solve, samples)
    return map(test_runs) do r
        cycles = (inside::Function) -> length(unique(s.cycle for s in drawable if s.run_id == r && inside(s.y_feed)))
        (r, cycles(y -> in_band(y, band)), cycles(y -> range[1] <= y <= range[2]))
    end
end

"""
    main(config_path::AbstractString; mode::AbstractString = "states", results_root::Union{Nothing, AbstractString} = nothing) -> String

In `mode = "states"`, draw the states of the config at `config_path` (`decision_states`
with the config's seed) and write them to `[output] states` as CSV
`run_id,cycle,point,stratum`, the `n_in` states of stratum 1 first; in `mode = "report"`,
write the per-run counts of `stratum_counts` to `[output] report` as CSV
`run_id,stratum_1_cycles,stratum_2_cycles`, test runs sorted. Every input is read and
checked before anything is written. Returns the path written. With `results_root` (an
existing directory), input paths under `results/` are read from it (`gp_path`); output
paths are not redirected.
"""
function main(config_path::AbstractString; mode::AbstractString = "states", results_root::Union{Nothing, AbstractString} = nothing)
    mode in ("states", "report") || throw(ArgumentError("mode must be \"states\" or \"report\", got $(repr(mode))"))
    results_root === nothing || isdir(results_root) ||
        throw(ArgumentError("results_root must be an existing directory, got $(repr(results_root))"))
    settings = states_settings(TOML.parsefile(config_path))
    repository = pkgdir(CO2CaptureAdsorptionModels)
    t_solve = study_t_solve(gp_path(settings.inputs["closed_loop"], repository; results_root))
    range = fits_range(settings.inputs["fits"], repository; results_root)
    runs = gp_launch_runs(settings.inputs, repository; results_root)
    samples = gp_run_samples(runs.infos, runs.test)
    if mode == "report"
        test_runs = sort!([i.run_id for i in runs.infos if i.class == "test"])
        rows = stratum_counts(samples, test_runs, settings.band, range, t_solve)
        path = gp_path(settings.output["report"], repository)
        write(path, "run_id,stratum_1_cycles,stratum_2_cycles\n" * join(("$r,$a,$b\n" for (r, a, b) in rows)))
        return path
    end
    states = decision_states(
        samples, runs.infos, settings.band, range, t_solve, settings.n_in, settings.n_out, settings.spacing,
        StableRNG(settings.seed),
    )
    path = gp_path(settings.output["states"], repository)
    # Stratum by position: decision_states returns the n_in states of stratum 1 first, and
    # a range overlapping the band would make y_feed ambiguous.
    lines = ("$(s.run_id),$(s.cycle),$(s.point),$(i <= settings.n_in ? 1 : 2)\n" for (i, s) in enumerate(states))
    write(path, "run_id,cycle,point,stratum\n" * join(lines))
    return path
end

if abspath(PROGRAM_FILE) == @__FILE__
    usage = "usage: julia --project tools/gp_decision_states.jl <config.toml> [states|report] [--results-root=<dir>]"
    flags = filter(startswith("--results-root="), ARGS)
    positional = filter(!startswith("--"), ARGS)
    (1 <= length(positional) <= 2 && length(flags) <= 1 && length(positional) + length(flags) == length(ARGS)) || error(usage)
    results_root = isempty(flags) ? nothing : chopprefix(only(flags), "--results-root=")
    main(positional[1]; mode = length(positional) == 2 ? positional[2] : "states", results_root)
end
