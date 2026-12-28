# The D033 tolerance check (docs/deviations.md, D033; decision 5 of the user, 27 Dec 2026,
# and open point 11 of 28 Dec 2026): the gate's first update interval from x_hat0 (the
# controller start of the source run) with the gate's P0 (the source run's start gap,
# experiments/ukf_noise.jl), its sigma points propagated on the controller model at the
# gate's nonlinear tolerance and at tighter ones. The predicted mean and diagonal
# variances (process noise left out, the same at every tolerance) at the gate's tolerance
# are compared with those at the tightest tolerance that converged: the check passes if
# every mean shift is at most relative_limit of the reference standard deviation and every
# variance change at most relative_limit of the reference variance. A tolerance whose
# propagation fails (stalls) is reported, not used; with no tolerance tighter than the
# gate's converged there is no verdict ("not evaluated", never a pass). Writes no model
# result.
#
#     julia --project experiments/d033_check.jl experiments/configs/d033_check.toml
const SCRIPT_START = time()
# Base.include: the tests include this script into a bare Module(), which has no `include`.
const NOISE = Module(:D033Noise)
Base.include(NOISE, joinpath(@__DIR__, "ukf_noise.jl"))
const LOOP = NOISE.LOOP
const TRAINING = LOOP.TRAINING
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: SigmaPointFailed, collect_points, config_seed, input_segments, package_root, run_jobs,
    sigma_point_job, transformed_variable, weighted_covariance, weighted_mean
using LinearAlgebra: Diagonal, diag
using TOML: TOML
const LOADED = time()

"""
    D033_TOP_ENTRIES -> Tuple

The entries of a D033 check config: `seed`; `closed_loop_config` (the gate's closed-loop
config, relative to the repository, kind "ukf"); `source_run` (the run whose controller
start is x_hat0 and whose start profiles give P0); `tolerances` (strictly decreasing, the
first the closed-loop config's `[controller.numerics] nonlinear_tolerance`);
`relative_limit` (1); `[execution]`; `[p0] T_w_variance` (K²).
"""
const D033_TOP_ENTRIES = ("seed", "closed_loop_config", "source_run", "tolerances", "relative_limit", "execution", "p0")

"""
    d033_settings(config::AbstractDict, root::AbstractString, repository::AbstractString) -> NamedTuple

The checked D033 config (`D033_TOP_ENTRIES`): `loop`, the closed-loop settings of
`closed_loop_config` (relative to `repository`; its estimator must be "ukf"); `source`,
the source run's directory in the results `root`; `tolerances`, `relative_limit` and
`T_w_variance`. `ArgumentError` naming the entry: unknown entries; tolerances not
positive, fewer than two or not strictly decreasing; a first tolerance other than the
closed-loop config's `[controller.numerics] nonlinear_tolerance`; a source run that is
missing, incomplete or not of the closed-loop config's run setup
(`check_source_run` of experiments/ukf_noise.jl).
"""
function d033_settings(config::AbstractDict, root::AbstractString, repository::AbstractString)
    TRAINING.check_known_entries(config, D033_TOP_ENTRIES; table_name = "config")
    config_seed(config)
    path = get(config, "closed_loop_config", nothing)
    path isa AbstractString && isfile(joinpath(repository, path)) ||
        throw(ArgumentError("closed_loop_config = $(repr(path)) is not a file of the repository"))
    gate_config = TOML.parsefile(joinpath(repository, path))
    loop = LOOP.closed_loop_settings(gate_config)
    loop.estimator === :ukf || throw(ArgumentError("closed_loop_config $path has [estimator] kind $(loop.estimator), not \"ukf\""))
    tolerances = TRAINING.real_list(config, "tolerances", "1"; table_name = "config")
    length(tolerances) >= 2 && all(>(0), tolerances) ||
        throw(ArgumentError("tolerances must hold two or more positive values, got $tolerances"))
    all(k -> tolerances[k] < tolerances[k - 1], 2:length(tolerances)) ||
        throw(ArgumentError("tolerances must decrease strictly, got $tolerances"))
    gate = loop.controller_numerics.nonlinear_tolerance
    first(tolerances) == gate || throw(
        ArgumentError("the first of the tolerances, $(first(tolerances)), must be the gate's [controller.numerics] nonlinear_tolerance = $gate of $path"),
    )
    relative_limit = TRAINING.positive_real(config, "relative_limit", "1"; table_name = "config")
    T_w_variance = TRAINING.positive_real(TRAINING.exact_table(config, "p0", ("T_w_variance",)), "T_w_variance", "K^2"; table_name = "p0")
    source_run = get(config, "source_run", nothing)
    source_run isa AbstractString ||
        throw(ArgumentError("source_run $(repr(source_run)) is not a run directory in the results root $(repr(root))"))
    source = NOISE.check_source_run(root, source_run, gate_config, path)
    return (; loop, closed_loop_config = String(path), source, tolerances, relative_limit, T_w_variance)
end

"""
    tolerance_settings(loop::NamedTuple, tolerance::Real) -> NamedTuple

The closed-loop settings `loop` with the controller's nonlinear tolerance set to
`tolerance` and nothing else changed.
"""
function tolerance_settings(loop::NamedTuple, tolerance::Real)
    return merge(loop, (; controller_numerics = merge(loop.controller_numerics, (; nonlinear_tolerance = tolerance))))
end

"""
    d033_setup(settings::NamedTuple, tolerance::Real) -> NamedTuple

The gate's first update interval at `tolerance` (`d033_settings`): `model`, the
controller model, and `pool`, a worker pool of the closed-loop config's `workers`
controller models, all at `tolerance` (the caller closes the pool); `sigma`, the sigma
points (`sigma_points` with the config's unscented weights) of x_hat0 =
`to_unconstrained` of the source's controller_start.bin and of the gate's P0, diagonal
by block (`p0_blocks` of the source's start gap, experiments/ukf_noise.jl; refused,
naming the block, if a block is not positive, `check_positive_blocks`); `weights`;
`position`, the start of the run (cycle 1, pressurisation, 0 s); and `segments`, the
controller's segments of the first interval, update_every × sampling_interval s, under
the nominal decision and the run's feed (`interval_pieces`), up to its end.
"""
function d033_setup(settings::NamedTuple, tolerance::Real)
    loop = tolerance_settings(settings.loop, tolerance)
    model = LOOP.controller_model(loop)
    N = model.numerics.ncells
    start = read_state(joinpath(settings.source, "controller_start.bin"), 1, N)
    x_hat0 = to_unconstrained(start.bed)
    gap = NOISE.start_gap(
        NOISE.start_profile(joinpath(settings.source, TRAINING.MPC_NEWTON_OUTPUTS.profiles), loop.training.ncells),
        NOISE.start_profile(joinpath(settings.source, LOOP.CONTROLLER_NEWTON_OUTPUTS.profiles), N), model.p.column, model.R_M,
    )
    blocks = NOISE.p0_blocks(gap, settings.T_w_variance)
    NOISE.check_positive_blocks(blocks, "P0")
    P0 = Matrix(Diagonal([blocks[k] for k in 1:6 for _ in 1:N]))
    (; alpha, beta, kappa, update_every) = loop.ukf
    weights = UnscentedWeights(Float64, 6N, alpha, beta, kappa)
    sigma = sigma_points(x_hat0, P0, weights)
    position = CyclePosition(1, :press, 0.0)
    o = loop.p_controller.operating
    trajectory = NOISE.regenerated_feed(LOOP.plant_config(TOML.parsefile(joinpath(settings.source, "config.toml"))))
    dt = update_every * loop.training.measurements.sampling_interval
    planned = NOISE.interval_pieces(trajectory, 0.0, position, CycleDecision(o.t_ads, o.P_I), o, dt)
    segments = NOISE.up_to_stop(input_segments(model, position, planned.pieces, planned.stops), planned.stops)
    pool = WorkerPool(() -> LOOP.controller_model(loop), loop.workers)
    return (; model, pool, sigma, weights, position, segments)
end

"""
    d033_moments(setup::NamedTuple) -> NamedTuple

The sigma points of `setup` (`d033_setup`) propagated on its pool through its segments
(`sigma_point_job` per column, results in column order), and their weighted mean and
diagonal of the weighted covariance (`weighted_mean`, `weighted_covariance`), without
process noise: `(; converged, mean, var, failure)`. `converged` is false, with empty
moments and the failure's message, if a point fails (`SigmaPointFailed`).
"""
function d033_moments(setup::NamedTuple)
    (; pool, sigma, position, segments, weights) = setup
    columns = [Vector(sigma[:, i]) for i in axes(sigma, 2)]
    job = (model::Any, i::Integer) -> sigma_point_job(model, i, columns[i], position, segments, nothing)
    points = try
        collect_points(run_jobs(pool, job, collect(eachindex(columns))))
    catch caught
        caught isa SigmaPointFailed || rethrow()
        return (; converged = false, mean = Float64[], var = Float64[], failure = sprint(showerror, caught))
    end
    mean = weighted_mean(points.z, weights.W_m)
    var = diag(weighted_covariance(points.z, mean, points.z, mean, weights.W_c))
    return (; converged = true, mean, var, failure = "")
end

"""
    d033_compare(reference::NamedTuple, candidate::NamedTuple) -> NamedTuple

The comparison of two tolerances' predicted moments `(; mean, var)` (diagonal variances):
`shift = |mean - mean_ref|`, `sd = sqrt(var_ref)`, `change = |var - var_ref|`, `var =
var_ref`, each per variable. Decision 5.
"""
function d033_compare(reference::NamedTuple, candidate::NamedTuple)
    length(reference.mean) == length(candidate.mean) == length(reference.var) == length(candidate.var) ||
        throw(ArgumentError("the two moments have different lengths"))
    return (;
        shift = abs.(candidate.mean .- reference.mean), sd = sqrt.(reference.var), change = abs.(candidate.var .- reference.var),
        var = reference.var,
    )
end

"""
    ratio(a::Real, b::Real) -> Float64

`a / b`, with 0 for 0 / 0 and Inf for a positive `a` over 0.
"""
ratio(a::Real, b::Real) = iszero(b) ? (iszero(a) ? 0.0 : Inf) : Float64(a / b)

"""
    d033_verdict(comparison::NamedTuple, limit::Real) -> NamedTuple

The verdict on a `d033_compare` result: `pass` when every shift is at most `limit` times
the reference SD and every variance change at most `limit` times the reference variance
(`<=`; decision 5); `worst_shift` and `worst_change`, the variables with the largest
ratios shift / SD and change / variance, and those ratios.
"""
function d033_verdict(comparison::NamedTuple, limit::Real)
    (; shift, sd, change, var) = comparison
    pass = all(shift .<= limit .* sd) && all(change .<= limit .* var)
    shift_ratios, change_ratios = ratio.(shift, sd), ratio.(change, var)
    worst_shift, worst_change = argmax(shift_ratios), argmax(change_ratios)
    return (;
        pass, worst_shift, worst_change, worst_shift_ratio = shift_ratios[worst_shift],
        worst_change_ratio = change_ratios[worst_change],
    )
end

"""
    d033_judgement(moments::AbstractVector{<:NamedTuple}, tolerances::AbstractVector{<:Real}, limit::Real) -> NamedTuple

The judgement of the per-tolerance `moments` (`d033_moments`, in the order of the strictly
decreasing `tolerances`; the first the gate's, which must have converged) under the
relative `limit` (open point 11): `converged`; `reference`, the index of the tightest
tolerance that converged; `evaluated`, whether that is tighter than the gate's own (with
none tighter there is nothing to compare with, and no verdict); `verdict`, the
`d033_verdict` of the gate's moments against the reference's (`nothing` if not
evaluated); `per_tolerance`, each converged tolerance's verdict against the reference
(`nothing` for a stalled one); and `label`, the reference, the stalled tolerances and, if
not evaluated, why. `ErrorException` if the gate's own tolerance did not converge.
"""
function d033_judgement(moments::AbstractVector{<:NamedTuple}, tolerances::AbstractVector{<:Real}, limit::Real)
    length(moments) == length(tolerances) || throw(ArgumentError("$(length(moments)) moments for $(length(tolerances)) tolerances"))
    converged = [m.converged for m in moments]
    first(converged) || error("the gate's own tolerance $(first(tolerances)) did not converge: $(first(moments).failure)")
    reference = findlast(converged)
    evaluated = reference > 1
    stalled = tolerances[.!converged]
    label = (
        evaluated ? "judged against $(tolerances[reference]), the tightest tolerance that converged" :
            "not evaluated: no tolerance tighter than the gate's $(first(tolerances)) converged"
    ) * (isempty(stalled) ? "" : "; stalled, reported and not used: $(join(string.(stalled), ", "))")
    verdict = evaluated ? d033_verdict(d033_compare(moments[reference], moments[1]), limit) : nothing
    per_tolerance = [
        converged[k] ? d033_verdict(d033_compare(moments[reference], moments[k]), limit) : nothing for k in eachindex(moments)
    ]
    return (; converged, reference, evaluated, verdict, per_tolerance, label)
end

"""
    main(config_path::AbstractString) -> String

The D033 check of the config at `config_path` (`d033_settings`) into a new run directory
of the results root, where the source run is read; returns the directory. Per tolerance,
`d033_setup` and `d033_moments`; then `d033_judgement`: the gate's tolerance (the first)
judged against the tightest that converged, every converged tolerance's largest ratios
against it written too, the middle ones showing convergence. Writes d033.toml
(tolerances, converged, reference tolerance, label, `evaluated`; when evaluated `pass`
and the worst variables and ratios, otherwise no `pass`; per tolerance the largest
ratios), d033_moments.csv (per tolerance and variable the mean and variance) and
timing.csv (s per tolerance). Refused if the gate's own tolerance does not converge.
"""
function main(config_path::AbstractString)
    config = TOML.parsefile(config_path)
    root, repository = results_root(), package_root()
    settings = d033_settings(config, root, repository)
    TRAINING.apply_execution(config)
    built = time()
    run = start_run("d033_check", config_path; purpose = "tolerance check of D033, not a model result")
    TRAINING.write_load_timing(run, SCRIPT_START, LOADED, built)
    moments, timing_lines, N = NamedTuple[], String[], 0
    for tolerance in settings.tolerances
        started = time()
        setup = d033_setup(settings, tolerance)
        N = setup.model.numerics.ncells
        try
            push!(moments, d033_moments(setup))
        finally
            close(setup.pool)
        end
        push!(timing_lines, TRAINING.csv_line(Any[tolerance, time() - started]))
    end
    judged = d033_judgement(moments, settings.tolerances, settings.relative_limit)
    labels = [first(transformed_variable(i, N)) for i in 1:(6N)]
    record = Dict{String, Any}(
        "closed_loop_config" => settings.closed_loop_config, "tolerances" => settings.tolerances, "converged" => judged.converged,
        "reference_tolerance" => settings.tolerances[judged.reference], "label" => judged.label, "evaluated" => judged.evaluated,
        "relative_limit" => settings.relative_limit,
        "shift_ratio_max" => [v === nothing ? NaN : v.worst_shift_ratio for v in judged.per_tolerance],
        "change_ratio_max" => [v === nothing ? NaN : v.worst_change_ratio for v in judged.per_tolerance],
        "failures" => [m.failure for m in moments],
    )
    if judged.evaluated
        v = judged.verdict
        merge!(
            record, Dict{String, Any}(
                "pass" => v.pass, "worst_shift_variable" => labels[v.worst_shift], "worst_shift_ratio" => v.worst_shift_ratio,
                "worst_change_variable" => labels[v.worst_change], "worst_change_ratio" => v.worst_change_ratio,
            ),
        )
    end
    write_output(run, "d033.toml", sprint(io -> TOML.print(io, record; sorted = true)))
    lines = String[]
    for (k, m) in enumerate(moments), i in eachindex(m.mean)
        push!(lines, TRAINING.csv_line(Any[settings.tolerances[k], labels[i], m.mean[i], m.var[i]]))
    end
    write_output(run, "d033_moments.csv", TRAINING.csv_header(["tolerance", "variable", "mean", "variance"]) * join(lines))
    write_output(run, "timing.csv", TRAINING.csv_header(["tolerance", "wall_s"]) * join(timing_lines))
    finish_run(run)
    return run.directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project experiments/d033_check.jl <config.toml>")
    main(only(ARGS))
end
