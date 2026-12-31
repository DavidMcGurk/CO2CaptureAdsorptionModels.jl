# Helpers of the single-decision tests (test/gp_single_decisions.jl; test list 6 of
# docs/plans/pse-gaussian-processes.md, Sec. 11.6) and the synthetic fits of the
# evaluator tests (`gm_fits`, used by test/gp_models.jl). Holds no test sets, and does
# nothing heavy when included: every fixture is built on first use.
#
# The fixture (`sd_fixture`), all under mktempdir():
# - two source runs of experiments/mpc_training.jl copied into the runs root of a fixture
#   launch: TD2's nominal smoke run (test/mpc_training.jl's when that file ran first in this
#   process, else one made here) and a departure run made here from the nominal smoke config
#   with seed 2, the mismatch smoke config's two isotherm factors and the operating
#   departure `SD_OPERATING_DEPARTURE`, so that both runs share their decision bounds;
#   each copy's provenance gets a run_label whose stem carries the test class (r8, r9);
#   TD2's own run is never altered;
# - the launch: gm_fixture's four synthetic runs (2 fitting, 1 validation, 1 test) plus the
#   two copies as test runs (run list, batch, split);
# - a stub physics table in the W19 format for the synthetic samples, 0.9 times the target
#   plus 0.01 sin(tau), as `gm_fits`;
# - 12 fit runs made by experiments/gp_fit.jl from fit_smoke.toml: M1-M4 for Pu, Re and
#   beta (M2-M4 on the stub table), and 3 more M1 fits on a split that also puts r8 among
#   the fitting runs (for the refusal of a state from a fitting run);
# - the W19 rows of the nominal run with experiments/configs/mpc_predictions_smoke.toml
#   (test/mpc_predictions.jl's when that file ran first on the same run, else made here);
# - a states file listed by hand: (r8, 2, 3), (r9, 2, 3), (r8, 3, 4), (r9, 3, 4), so that
#   slice [1, 2] spans both runs; the first in stratum 2 (y_feed inside the fits' range),
#   the others in stratum 1;
# - a closed-loop config with the source runs' plant tables and the W21c member config's
#   controller settings and t_solve (`sd_closed_loop`; a revision of B1 of the PR 2
#   design), one keeping max_evaluations = 20 and one with 8 for the step-level tests.
using CO2CaptureAdsorptionModels
using LinearAlgebra
using StableRNGs: StableRNG
using TOML

@isdefined(gp_point_row) || include("gp_helpers.jl")
@isdefined(gp_settings) || include("gp_sparse_helpers.jl")
@isdefined(gm_fixture) || include("gp_experiment_helpers.jl")
@isdefined(smoke_session_config) || include("haghpanah2013/smoke_helpers.jl")
@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(rr_results_root) || include("gp_results_root_helpers.jl")

"""
    gm_fits(kind::Symbol, rng::StableRNG) -> NamedTuple

Fits of model `kind` for Pu, Re and beta on 60 synthetic samples with inputs t_ads_s,
P_I_Pa and tau_s, the physics prediction of output l being 0.9 times its target plus
a smooth term.
"""
function gm_fits(kind::Symbol, rng::StableRNG)
    n = 60
    X = hcat(40 .+ 70 .* rand(rng, n), 33_000 .+ 40_000 .* rand(rng, n), 20 .* rand(rng, n))
    targets = (; Pu = 0.9 .+ 0.001 .* (X[:, 1] .- 75), Re = 0.9 .- 0.001 .* (X[:, 1] .- 75), beta = 1.0e-6 .* (X[:, 2] .- 53_000))
    inputs = ["t_ads_s", "P_I_Pa", "tau_s"]
    physics_of(y::AbstractVector{<:Real}) = 0.9 .* y .+ 0.01 .* sin.(X[:, 3])
    fit(y::AbstractVector{<:Real}) = fit_gp(kind, inputs, X, kind == :M1 ? nothing : physics_of(y), y .+ 0.002 .* randn(rng, n), 1:10, gp_settings(; iterations = 200), StableRNG(100))
    return (; Pu = fit(targets.Pu), Re = fit(targets.Re), beta = fit(targets.beta))
end

if !@isdefined(SD_FIXTURE)
    const SD_ROOT = pkgdir(CO2CaptureAdsorptionModels)
    const SD_SCRIPT = joinpath(SD_ROOT, "experiments", "gp_single_decisions.jl")
    const SD_REPORT_SCRIPT = joinpath(SD_ROOT, "experiments", "gp_single_decisions_report.jl")
    const SD_TOOL = joinpath(SD_ROOT, "tools", "gp_single_decisions_configs.jl")
    const SD_TRAINING_SCRIPT = joinpath(SD_ROOT, "experiments", "mpc_training.jl")
    const SD_PREDICTIONS_SCRIPT = joinpath(SD_ROOT, "experiments", "mpc_predictions.jl")
    const SD_CLOSED_LOOP_SCRIPT = joinpath(SD_ROOT, "experiments", "closed_loop.jl")
    const SD_REPORT_INPUTS = joinpath(SD_ROOT, "experiments", "common", "report_inputs.jl")
    const SD_CONFIGS = joinpath(SD_ROOT, "experiments", "configs")
    const SD_SMOKE = joinpath(SD_CONFIGS, "gp", "decisions_smoke.toml")
    const SD_REPORT_SMOKE = joinpath(SD_CONFIGS, "gp", "decisions_report_smoke.toml")
    const SD_TIMING = joinpath(SD_CONFIGS, "gp", "decisions_timing.toml")
    const SD_STATES = joinpath(SD_CONFIGS, "gp", "decision_states.csv")
    const SD_STATES_TOOL_CONFIG = joinpath(SD_ROOT, "tools", "gp_decision_states.toml")
    const SD_STATES_COUNTS = joinpath(SD_CONFIGS, "gp", "decision_states_counts.csv")
    const SD_W21C = joinpath(SD_CONFIGS, "closed_loop", "w21c", "w21c_current_b4_w1.toml")
    # The same W21c member on 4 workers and 4 Julia threads (test list 16, SD12a).
    const SD_W21C_W4 = joinpath(SD_CONFIGS, "closed_loop", "w21c", "w21c_current_b4_w4.toml")
    const SD_W19_SMOKE = joinpath(SD_CONFIGS, "mpc_predictions_smoke.toml")
    const SD_TRAINING_SMOKE = joinpath(SD_CONFIGS, "mpc_training_smoke.toml")
    const SD_TRAINING_MISMATCH = joinpath(SD_CONFIGS, "mpc_training_mismatch_smoke.toml")
    # The operating departure of the departure source run: a test input (the evacuation
    # pressure, which the controller model reads), as TD16 (f).
    const SD_OPERATING_DEPARTURE = ("P_L", 1.1)
    # The label of every output (plan :233, "Every result is labelled as under perfect
    # state information"; D024).
    const SD_LABEL = "perfect state information"
    # The models in output order and the physics-only reference's model name (test list 6,
    # Outputs and Models).
    const SD_MODELS = ("M1", "M2", "M3", "M4")
    const SD_REFERENCE = "physics"
    # The columns of the outputs (test list 6, Outputs), with the predicted and realised
    # Pu, Re, beta and Re_omega of decisions.csv told apart by the suffixes _predicted and
    # _realised (B10 of the PR 2 design), and the candidate columns of the harness
    # (experiments/closed_loop.jl CANDIDATE_COLUMNS) after the state key, model and psi.
    const SD_DECISIONS_COLUMNS = [
        "run_id", "cycle", "point", "stratum", "tau_s", "y_feed", "model", "alpha", "psi", "seed", "t_ads_s", "P_I_Pa",
        "infeasible", "no_plan", "no_plan_reason", "status", "refused", "n_candidates", "mu_Pu", "sd_Pu", "Pu_predicted",
        "Re_predicted", "beta_predicted", "Re_omega_predicted", "Pu_realised", "Re_realised", "beta_realised",
        "Re_omega_realised", "plant_failure", "state_source", "label",
    ]
    const SD_CANDIDATES_COLUMNS = [
        "run_id", "cycle", "point", "model", "psi", "tau_s", "block", "t_ads_s", "P_I_Pa", "ok", "Pu", "Re", "beta", "Re_omega",
        "reason", "mu_Pu", "sd_Pu", "physics_Pu", "physics_Re", "physics_beta", "label",
    ]
    const SD_REPRODUCTION_COLUMNS = [
        "run_id", "cycle", "point", "Pu_source", "Re_source", "beta_source", "Pu_reproduced", "Re_reproduced",
        "beta_reproduced", "reproduced", "exception", "label",
    ]
    const SD_TIMING_COLUMNS = ["run_id", "cycle", "point", "task", "model", "psi", "wall_s", "maxrss_bytes", "label"]
    const SD_DECISION_TIMING_COLUMNS = [
        "run_id", "cycle", "point", "model", "alpha", "psi", "warmup", "decision_s", "physics_s", "physics", "physics_calls",
        "cache_hits", "n_candidates", "label",
    ]
    const SD_RATES_COLUMNS = [
        "model", "alpha", "psi", "states", "violations", "n_infeasible", "n_no_plan", "n_plant_failed", "rate", "lower",
        "upper", "B", "seed", "state_source", "label",
    ]
    const SD_RECOVERY_COLUMNS = [
        "quantity", "model", "alpha", "psi", "mean", "lower", "upper", "median", "states", "B", "seed", "state_source", "label",
    ]
    # Fixture and shared runs, built on first use.
    const SD_FIXTURE = Dict{String, Any}()
end

"""
    sd_script() -> Module

The shared sandbox of experiments/gp_single_decisions.jl.
"""
sd_script() = shared_sandbox(SD_SCRIPT)

"""
    sd_report() -> Module

The shared sandbox of experiments/gp_single_decisions_report.jl.
"""
sd_report() = shared_sandbox(SD_REPORT_SCRIPT)

"""
    sd_call(name::Symbol, args::Any...) -> Any

The function `name` of the script's sandbox called with the positional `args` in the
latest world; a call with keywords is written `Base.invokelatest(sandbox_global(sd_script(),
name), args...; kwargs...)`.
"""
sd_call(name::Symbol, args::Any...) = call_sandbox(sd_script(), name, args...)

"""
    sd_training(name::Symbol, args::Any...) -> Any

The function `name` of experiments/mpc_training.jl (its shared sandbox) called with `args`.
"""
sd_training(name::Symbol, args::Any...) = call_sandbox(shared_sandbox(SD_TRAINING_SCRIPT), name, args...)

"""
    sd_table(path::AbstractString) -> Vector{Dict{String, String}}

The rows of the complete CSV file at `path`, each by column name, as text, with quoted
fields read as experiments/common/report_inputs.jl's `read_table` reads them.
"""
sd_table(path::AbstractString) = Base.invokelatest(sandbox_global(shared_sandbox(SD_REPORT_INPUTS), :read_table), path; complete = true)

"""
    sd_header(path::AbstractString) -> Vector{String}

The column names of the CSV file at `path`.
"""
sd_header(path::AbstractString) =
    String.(call_sandbox(shared_sandbox(SD_REPORT_INPUTS), :csv_fields, first(eachline(path))))

"""
    sd_sha256(path::AbstractString) -> String

The SHA-256 of the file at `path`, in hexadecimal (report_inputs.jl's `file_sha256`).
"""
sd_sha256(path::AbstractString) = call_sandbox(shared_sandbox(SD_REPORT_INPUTS), :file_sha256, path)

"""
    sd_write_toml(path::AbstractString, data::AbstractDict) -> String

Write `data` as TOML to `path`; returns `path`.
"""
function sd_write_toml(path::AbstractString, data::AbstractDict)
    open(io -> TOML.print(io, data), path, "w")
    return path
end

"""
    sd_nominal_source() -> String

The directory of TD2's nominal smoke run: test/mpc_training.jl's when that file ran
first in this process, else a run of the training smoke config made here.
"""
function sd_nominal_source()
    haskey(SD_FIXTURE, "nominal") && return SD_FIXTURE["nominal"]
    directory = if @isdefined(td_nominal_run)
        Base.invokelatest(td_nominal_run).directory
    else
        withenv("RESULTS_ROOT" => mktempdir()) do
            Base.invokelatest(sandbox_global(shared_sandbox(SD_TRAINING_SCRIPT), :main), smoke_session_config(SD_TRAINING_SMOKE))
        end
    end
    return SD_FIXTURE["nominal"] = directory
end

"""
    sd_departure_source() -> String

The directory of a training run made here from a session copy of the nominal smoke config
with seed 2, the `[departures]` of the mismatch smoke config and the operating departure
`SD_OPERATING_DEPARTURE`: decision bounds, recording, timing and feed design as the
nominal run's (B1 of the PR 2 design).
"""
function sd_departure_source()
    haskey(SD_FIXTURE, "departure") && return SD_FIXTURE["departure"]
    parsed = TOML.parsefile(smoke_session_config(SD_TRAINING_SMOKE))
    parsed["seed"] = 2
    parsed["departures"] = deepcopy(TOML.parsefile(SD_TRAINING_MISMATCH)["departures"])
    name, factor = SD_OPERATING_DEPARTURE
    parsed["departures"]["operating"] = Dict{String, Any}(name => factor)
    config = sd_write_toml(joinpath(mktempdir(), basename(SD_TRAINING_SMOKE)), parsed)
    directory = withenv("RESULTS_ROOT" => mktempdir()) do
        Base.invokelatest(sandbox_global(shared_sandbox(SD_TRAINING_SCRIPT), :main), config)
    end
    return SD_FIXTURE["departure"] = directory
end

"""
    sd_copy_source(source::AbstractString, runs_root::AbstractString, run_label::AbstractString) -> String

A copy of the run directory `source` in `runs_root` under its own basename, with
`run_label` written into its provenance; its path.
"""
function sd_copy_source(source::AbstractString, runs_root::AbstractString, run_label::AbstractString)
    copy = joinpath(runs_root, basename(source))
    cp(source, copy)
    path = joinpath(copy, "provenance.toml")
    record = TOML.parsefile(path)
    record["run_label"] = run_label
    sd_write_toml(path, record)
    return copy
end

"""
    sd_physics_table(path::AbstractString, launch::AbstractDict) -> String

A stub physics table in the W19 format (run_id, cycle, point, state_source, Pu, Re, beta)
at `path` for every sample of the synthetic runs of the fixture `launch`, each output 0.9
times the sample's target plus 0.01 sin(tau), written with `string`; returns `path`.
"""
function sd_physics_table(path::AbstractString, launch::AbstractDict)
    entries = read_run_list(launch["run_list"])
    lines = ["run_id,cycle,point,state_source,Pu,Re,beta"]
    for member in TOML.parsefile(launch["batch"])["members"]
        startswith(member["label"], "mpc_train_fx_training") || continue
        info = gp_run_info(joinpath(launch["runs_root"], basename(member["run_directory"])), entries)
        for s in gp_samples(info)
            stub = (y::Real) -> 0.9 * y + 0.01 * sin(s.tau_s)
            push!(lines, join([s.run_id, s.cycle, s.point, "full_state", string(stub(s.Pu)), string(stub(s.Re)), string(stub(s.beta))], ","))
        end
    end
    write(path, join(lines, "\n") * "\n")
    return path
end

"""
    sd_fit(parent::AbstractString, launch::AbstractDict, kind::AbstractString, output::AbstractString, physics::AbstractString) -> String

A fit run of experiments/gp_fit.jl from fit_smoke.toml under `parent` on the fixture
`launch`, of model `kind` for `output`, with the W19 table `physics` ("" for M1); its
run directory.
"""
function sd_fit(parent::AbstractString, launch::AbstractDict, kind::AbstractString, output::AbstractString, physics::AbstractString)
    change = function (c::AbstractDict)
        c["model"]["kind"] = kind
        c["model"]["output"] = output
        c["inputs"]["physics"] = physics
        c["inputs"]["state_source"] = "full_state"
        return c
    end
    return gm_smoke("gp_fit.jl", "fit_smoke.toml", mkpath(joinpath(parent, "fit_$(kind)_$(output)")); fixture = _ -> launch, change)
end

"""
    sd_w19_rows(nominal::AbstractString) -> String

The predictions.csv of the W19 smoke run (experiments/mpc_predictions.jl with
mpc_predictions_smoke.toml) on the run `nominal`: test/mpc_predictions.jl's when that
file ran first in this process on the same run, else a run made here.
"""
function sd_w19_rows(nominal::AbstractString)
    if @isdefined(mp_prediction_run) && Base.invokelatest(mp_source_run) == nominal
        return joinpath(Base.invokelatest(mp_prediction_run).directory, "predictions.csv")
    end
    batch = sd_write_toml(joinpath(mktempdir(), "batch.toml"), Dict{String, Any}("members" => [Dict{String, Any}("run_directory" => nominal)]))
    parsed = TOML.parsefile(smoke_session_config(SD_W19_SMOKE))
    parsed["inputs"]["batch"] = batch
    parsed["inputs"]["runs_root"] = dirname(nominal)
    config = sd_write_toml(joinpath(mktempdir(), basename(SD_W19_SMOKE)), parsed)
    directory = withenv("RESULTS_ROOT" => mktempdir()) do
        Base.invokelatest(sandbox_global(shared_sandbox(SD_PREDICTIONS_SCRIPT), :main), config)
    end
    return joinpath(directory, "predictions.csv")
end

"""
    sd_closed_loop(path::AbstractString, source::AbstractString; max_evaluations::Union{Nothing, Integer} = nothing, change::Function = identity) -> String

The fixture's closed-loop config at `path`: the plant tables of the source run's config
at `source` (case, numerics, run, initial, decision bounds, timing, recording,
measurements, feed, departures; its [excitation] dropped), with the W21c member config's
[controller], [estimator] and [rung] and its t_solve (5.0 s, with fine = coarse =
t_solve as in W21c). The W21c config with only its [decision_bounds] replaced is refused
by `closed_loop_settings` (its recording time 31.5 s and nominal P_I 53 kPa lie outside
the source runs' bounds), so the fixture keeps W21c's controller settings and t_solve
on the source runs' plant (revision of B1 of the PR 2 design). If given,
`[controller.search] max_evaluations` is replaced; then `change(config)`.
"""
function sd_closed_loop(path::AbstractString, source::AbstractString; max_evaluations::Union{Nothing, Integer} = nothing, change::Function = identity)
    w21c = TOML.parsefile(SD_W21C)
    parsed = TOML.parsefile(source)
    delete!(parsed, "excitation")
    for table in ("controller", "estimator", "rung")
        parsed[table] = deepcopy(w21c[table])
    end
    t_solve = w21c["timing"]["t_solve"]
    parsed["timing"]["t_solve"] = parsed["timing"]["fine"] = parsed["timing"]["coarse"] = t_solve
    max_evaluations === nothing || (parsed["controller"]["search"]["max_evaluations"] = max_evaluations)
    change(parsed)
    return sd_write_toml(path, parsed)
end

"""
    sd_physics_config(numerics::AbstractDict) -> String

A copy of the committed mpc_predictions_smoke.toml with `[controller.numerics]` replaced by
`numerics`, written into a new temporary directory; its path.
"""
function sd_physics_config(numerics::AbstractDict)
    parsed = TOML.parsefile(SD_W19_SMOKE)
    parsed["controller"]["numerics"] = deepcopy(numerics)
    return sd_write_toml(joinpath(mktempdir(), basename(SD_W19_SMOKE)), parsed)
end

"""
    sd_fixture() -> NamedTuple

The fixture of the single-decision tests (see the file's header), built on the first
call: `parent`, `launch` (the paths of the batch, run list, runs root and split), `runs`
(the run directories of the copies by role, `nominal` and `departure`), `run_ids`,
`physics` (the stub table), `fits` (model => output => fit run directory), `fits_alt` (the
M1 fits on the split with r8 among the fitting runs), `w19` (predictions.csv of the
nominal run), `states` (the hand-listed states file), `state_keys` (its rows), `bounds`
(the source runs' [decision_bounds]), `closed_loop` (`sd_closed_loop` of the nominal run's
config) and `closed_loop_8` (the same with max_evaluations = 8).
"""
function sd_fixture()
    haskey(SD_FIXTURE, "fixture") && return SD_FIXTURE["fixture"]
    nominal_source, departure_source = sd_nominal_source(), sd_departure_source()
    parent = mktempdir()
    launch = gm_fixture(parent)
    runs = (;
        nominal = sd_copy_source(nominal_source, launch["runs_root"], "mpc_train_fx_test_r8-r1"),
        departure = sd_copy_source(departure_source, launch["runs_root"], "mpc_train_fx_test_r9-r1"),
    )
    run_ids = (; nominal = basename(runs.nominal), departure = basename(runs.departure))
    # The run list, batch and split of gm_fixture with the two copies added as test runs.
    list = TOML.parsefile(launch["run_list"])
    append!(list["runs"], [gp_run_entry("mpc_train_fx_test_r8", "test", "nominal", "feedback"), gp_run_entry("mpc_train_fx_test_r9", "test", "mild1", "feedback")])
    sd_write_toml(launch["run_list"], list)
    batch = TOML.parsefile(launch["batch"])
    for (label, id) in (("mpc_train_fx_test_r8-r1", run_ids.nominal), ("mpc_train_fx_test_r9-r1", run_ids.departure))
        push!(batch["members"], Dict{String, Any}("label" => label, "run_directory" => "/cluster/results/$id"))
    end
    sd_write_toml(launch["batch"], batch)
    split = TOML.parsefile(launch["split"])
    append!(split["test"], ["mpc_train_fx_test_r8", "mpc_train_fx_test_r9"])
    sd_write_toml(launch["split"], split)
    physics = sd_physics_table(joinpath(parent, "physics.csv"), launch)
    fits = Dict{String, Dict{String, String}}()
    for kind in SD_MODELS, output in ("Pu", "Re", "beta")
        directory = sd_fit(joinpath(parent, "fits"), launch, kind, output, kind == "M1" ? "" : physics)
        get!(fits, kind, Dict{String, String}())[output] = directory
    end
    # The same launch with a split that also lists r8 among the fitting runs.
    split_alt = copy(split)
    split_alt["fitting"] = [split["fitting"]; "mpc_train_fx_test_r8"]
    launch_alt = merge(launch, Dict("split" => sd_write_toml(joinpath(parent, "split_alt.toml"), split_alt)))
    fits_alt = Dict(output => sd_fit(joinpath(parent, "fits_alt"), launch_alt, "M1", output, "") for output in ("Pu", "Re", "beta"))
    w19 = sd_w19_rows(nominal_source)
    # Strata as the states tool assigns them where it can: (r8, 2, 3) has y_feed inside the
    # fits' range (stratum 2); the others lie outside it, and a stratum 2 row outside the
    # range is refused (SD3), so they are listed as stratum 1, which the script does not check.
    state_keys = [
        (run_ids.nominal, 2, 3, 2), (run_ids.departure, 2, 3, 1), (run_ids.nominal, 3, 4, 1), (run_ids.departure, 3, 4, 1),
    ]
    states = joinpath(parent, "decision_states.csv")
    write(states, "run_id,cycle,point,stratum\n" * join([join(k, ",") for k in state_keys], "\n") * "\n")
    nominal_config = joinpath(runs.nominal, "config.toml")
    bounds = TOML.parsefile(nominal_config)["decision_bounds"]
    closed_loop = sd_closed_loop(joinpath(parent, "closed_loop_fixture.toml"), nominal_config)
    closed_loop_8 = sd_closed_loop(joinpath(parent, "closed_loop_fixture_8.toml"), nominal_config; max_evaluations = 8)
    fixture = (; parent, launch, runs, run_ids, physics, fits, fits_alt, w19, states, state_keys, bounds, closed_loop, closed_loop_8)
    return SD_FIXTURE["fixture"] = fixture
end

"""
    sd_config(; change::Function = identity, models::Tuple = SD_MODELS, closed_loop::Union{Nothing, AbstractString} = nothing, states::Union{Nothing, AbstractString} = nothing, fits::Union{Nothing, AbstractDict} = nothing) -> String

A session copy of the committed decisions_smoke.toml with the fixture's states file, the
fixture's closed-loop config (`closed_loop` replaces it), the fixture's fits of
`models` only (`fits` replaces them), this session's julia_threads, then `change(config)`;
written into a new temporary directory, its path.
"""
function sd_config(;
        change::Function = identity, models::Tuple = SD_MODELS, closed_loop::Union{Nothing, AbstractString} = nothing,
        states::Union{Nothing, AbstractString} = nothing, fits::Union{Nothing, AbstractDict} = nothing,
    )
    fixture = sd_fixture()
    parsed = TOML.parsefile(SD_SMOKE)
    parsed["inputs"]["states"] = states === nothing ? fixture.states : states
    parsed["inputs"]["closed_loop"] = closed_loop === nothing ? fixture.closed_loop : closed_loop
    chosen = fits === nothing ? fixture.fits : fits
    parsed["fits"] = Dict{String, Any}(m => Dict{String, Any}(chosen[m]) for m in models)
    parsed["execution"]["julia_threads"] = Threads.nthreads()
    change(parsed)
    return sd_write_toml(joinpath(mktempdir(), basename(SD_SMOKE)), parsed)
end

"""
    sd_main(config::AbstractString, root::AbstractString; hooks::Union{Nothing, NamedTuple} = nothing) -> String

The script's `main(config; root, repository, hooks)` in its shared sandbox, results under
`root` (also as RESULTS_ROOT), the package's hooks unless `hooks` is given; the run directory.
"""
function sd_main(config::AbstractString, root::AbstractString; hooks::Union{Nothing, NamedTuple} = nothing)
    return withenv("RESULTS_ROOT" => root) do
        main = sandbox_global(sd_script(), :main)
        hooks === nothing ? Base.invokelatest(main, config; root, repository = SD_ROOT) :
            Base.invokelatest(main, config; root, repository = SD_ROOT, hooks)
    end
end

"""
    sd_refusal(run::Function) -> NamedTuple

`run(root)` in a new results root `root`: `(; error, message, root_entries)`, the error
thrown (or `nothing`), its message and the entries of the root afterwards.
"""
function sd_refusal(run::Function)
    root = mktempdir()
    caught = try
        run(root)
        nothing
    catch error
        error
    end
    message = caught === nothing ? "" : sprint(showerror, caught)
    return (; error = caught, message, root_entries = readdir(root))
end

"""
    sd_hooks(changes::NamedTuple = (;)) -> NamedTuple

The script's `default_hooks()` with the hooks named in `changes` replaced.
"""
sd_hooks(changes::NamedTuple = (;)) = merge(sd_call(:default_hooks), changes)

"""
    sd_settings(config::AbstractString) -> NamedTuple

The script's `decisions_settings` of the parsed config at `config`, repository the package.
"""
sd_settings(config::AbstractString) = sd_call(:decisions_settings, TOML.parsefile(config), SD_ROOT)

"""
    sd_step(config::AbstractString, k::Integer; hooks::NamedTuple = sd_hooks(), context_change::Function = identity) -> NamedTuple

The script's per-state step on the `k`-th state of the config's slice: `decisions_settings`,
`decision_inputs` and `state_context` with `hooks`, the context changed by
`context_change(context) -> context`, then `state_step`. Returns `(; settings, inputs,
context, step)`.
"""
function sd_step(config::AbstractString, k::Integer; hooks::NamedTuple = sd_hooks(), context_change::Function = identity)
    settings = sd_settings(config)
    inputs = sd_call(:decision_inputs, settings, SD_ROOT)
    context = context_change(Base.invokelatest(sandbox_global(sd_script(), :state_context), inputs, settings, inputs.states[k]; hooks))
    step = Base.invokelatest(sandbox_global(sd_script(), :state_step), context, settings, inputs.fits; hooks)
    return (; settings, inputs, context, step)
end

"""
    sd_dicts(rows::AbstractVector, header::AbstractVector{<:AbstractString}) -> Vector{Dict{String, String}}

The rows of a step (each a vector of the fields of one output line, in `header` order),
each by column name.
"""
sd_dicts(rows::AbstractVector, header::AbstractVector{<:AbstractString}) =
    [Dict{String, String}(zip(header, String.(row))) for row in rows]

"""
    sd_recorder() -> NamedTuple

A thread-safe call log: `push(x)` appends `x` under a lock, `calls` holds the entries.
"""
function sd_recorder()
    calls = Any[]
    lock = ReentrantLock()
    push = (x::Any) -> Base.@lock(lock, push!(calls, x))
    return (; calls, push)
end

"""
    sd_recording_plant(recorder::NamedTuple) -> Function

A plant hook with `predict_cycle`'s signature that records its arguments and result as a
NamedTuple and returns `predict_cycle`'s result.
"""
function sd_recording_plant(recorder::NamedTuple)
    return function (model::CycleModel, state::PlantState, position::CyclePosition, head::Ledger, d::CycleDecision, feed::Any; options...)
        result = predict_cycle(model, state, position, head, d, feed; options...)
        recorder.push((; state, position, head, decision = d, feed, kwargs = NamedTuple(options), result))
        return result
    end
end

"""
    sd_smoke_run() -> NamedTuple

The shared smoke run of SD13: M1-M4 and the reference on slice [1, 2], alphas [0.05], the
W21c copy (max_evaluations 20), with a recording plant hook. `(; directory, root, config,
plant_calls, before, after)`, the repository's files before and after it. Run on first use.
"""
function sd_smoke_run()
    haskey(SD_FIXTURE, "smoke") && return SD_FIXTURE["smoke"]
    config = sd_config()
    root = mktempdir()
    recorder = sd_recorder()
    before = smoke_repository_files(SD_ROOT)
    directory = sd_main(config, root; hooks = sd_hooks((; plant = sd_recording_plant(recorder))))
    after = smoke_repository_files(SD_ROOT)
    return SD_FIXTURE["smoke"] = (; directory, root, config, plant_calls = recorder.calls, before, after)
end

"""
    sd_m1_run(key::AbstractString; slice::Vector{Int} = [1, 2], workers::Integer = 1) -> String

A run of M1 and the reference on `slice` with `workers`, in a results root of its own,
with the run label `sd_m1_<key>-r1`, shared under `key`; its run directory.
"""
function sd_m1_run(key::AbstractString; slice::Vector{Int} = [1, 2], workers::Integer = 1)
    haskey(SD_FIXTURE, "m1_$key") && return SD_FIXTURE["m1_$key"]
    config = sd_config(; models = ("M1",), change = c -> (c["inputs"]["slice"] = slice; c["decisions"]["workers"] = workers))
    # A run label, so that the report's batch check finds the run (SD14).
    directory = withenv(() -> sd_main(config, mktempdir()), "CCAM_RUN_LABEL" => "sd_m1_$key-r1")
    return SD_FIXTURE["m1_$key"] = directory
end

"""
    sd_source(directory::AbstractString) -> NamedTuple

What a test needs of a source run, read here independently of the script: its
`directory`, parsed `config`, `settings` (mpc_training_settings), `trajectory` (the regenerated feed), `plant`
(a new plant model, `training_model`), `p_controller` (the case with the operating
departures only), `points`, `cycles` (by cycle), `index` (states_index.csv by (cycle,
point)) and `ncells`.
"""
function sd_source(directory::AbstractString)
    config = TOML.parsefile(joinpath(directory, "config.toml"))
    settings = sd_training(:mpc_training_settings, config)
    trajectory = sd_training(:training_feed, settings, sd_training(:training_streams, config).feed)
    operating = filter(change -> first(first(change)) === :operating, sd_training(:config_departures, config))
    p_controller, _ = apply_departures(sd_training(:case_parameters, config), operating)
    points = sd_table(joinpath(directory, "points.csv"))
    cycles = Dict(row["cycle"] => row for row in sd_table(joinpath(directory, "cycles.csv")))
    index = Dict((row["cycle"], row["point"]) => row for row in sd_table(joinpath(directory, "states_index.csv")))
    return (;
        directory = String(directory), config, settings, trajectory, plant = sd_training(:training_model, settings), p_controller,
        points, cycles, index, ncells = config["numerics"]["ncells"],
    )
end

"""
    sd_point(source::NamedTuple, cycle::Integer, point::Integer) -> Dict{String, String}

The points.csv row of `source` (`sd_source`) at (`cycle`, `point`).
"""
sd_point(source::NamedTuple, cycle::Integer, point::Integer) =
    only(filter(r -> r["cycle"] == string(cycle) && r["point"] == string(point), source.points))

"""
    sd_ledger(row::AbstractDict) -> Ledger{Float64}

The ledger in the ledger columns of a points.csv or cycles.csv row: the moles
`n_<component>_<device>_<step>_mol` (mol), energies `E_<step>_J` (J) and durations
`duration_<step>_s` (s), read here independently of the scripts.
"""
function sd_ledger(row::AbstractDict)
    n = zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS))
    for (s, step) in enumerate(CYCLE_STEPS), (d, device) in enumerate(PLANT_DEVICES), (i, component) in enumerate(("CO2", "N2"))
        n[i, d, s] = parse(Float64, row["n_$(component)_$(device)_$(step)_mol"])
    end
    E = [parse(Float64, row["E_$(step)_J"]) for step in CYCLE_STEPS]
    duration = [parse(Float64, row["duration_$(step)_s"]) for step in CYCLE_STEPS]
    return Ledger(n, E, duration)
end

"""
    sd_bits(a::Ledger, b::Ledger) -> Bool

Whether two ledgers hold the same values bit for bit.
"""
sd_bits(a::Ledger, b::Ledger) =
    all(name -> size(getfield(a, name)) == size(getfield(b, name)) && all(k -> getfield(a, name)[k] === getfield(b, name)[k], eachindex(getfield(a, name))), (:n, :E, :duration))

"""
    sd_state_inputs(source::NamedTuple, cycle::Integer, point::Integer) -> NamedTuple

The inputs of a state built by hand from the source run's files: `full_state` (the saved
N = 100 state, here N of the run), `position`, `head`, `tau`, `committed` (the cycle's
committed decision), `feed_held`, `t_run` (the cycle's t_run_start_s), `min_gap` (the
run config's [timing] min_gap) and `boundaries` (the elapsed times of the cycle's
points.csv rows in adsorption after tau, sorted).
"""
function sd_state_inputs(source::NamedTuple, cycle::Integer, point::Integer)
    row = sd_point(source, cycle, point)
    saved = source.index[(string(cycle), string(point))]
    full_state = read_state(joinpath(source.directory, saved["file"]), parse(Int, saved["record"]), source.ncells)
    c = source.cycles[string(cycle)]
    committed = CycleDecision(parse(Float64, c["t_ads_committed_s"]), parse(Float64, c["P_I_committed_Pa"]))
    tau = parse(Float64, row["tau_s"])
    elapsed = [
        parse(Float64, r["elapsed_s"]) for r in source.points
            if r["cycle"] == string(cycle) && r["step"] == "ads" && tau < parse(Float64, r["elapsed_s"]) < committed.t_ads
    ]
    return (;
        full_state, position = CyclePosition(cycle, Symbol(row["step"]), parse(Float64, row["elapsed_s"])),
        head = sd_ledger(row), tau, committed, feed_held = FeedInput(parse(Float64, row["y_feed"]), parse(Float64, row["v_feed_m_s"])),
        t_run = parse(Float64, c["t_run_start_s"]), min_gap = Float64(source.config["timing"]["min_gap"]), boundaries = sort!(elapsed),
    )
end

"""
    sd_member(root::AbstractString, name::AbstractString; label::AbstractString, commit::AbstractString = "0000000", models::Vector{String} = ["M1"], alphas::Vector{Float64} = [0.05], slice::Vector{Int}, states_rows::Integer, rows::AbstractVector{<:AbstractDict}, sources::AbstractDict = Dict{String, Any}(), state_source::AbstractString = "full_state", config_change::Function = identity) -> String

A hand-made member output directory `root/name` of the script: provenance.toml
(`run_label` = `label`, `commit`, `state_source`, start and end time), config.toml (the
committed smoke config with `models`' fits named by fixed run IDs, `alphas`, `slice`,
`state_source`, then `config_change`), sources.toml (`sd_sources` with `states_rows`, the
row count of the states file, merged with `sources`)
and decisions.csv (`SD_DECISIONS_COLUMNS`; each of `rows` gives some columns, the others
take `sd_row_defaults`). Returns the directory.
"""
function sd_member(
        root::AbstractString, name::AbstractString; label::AbstractString, commit::AbstractString = "0000000",
        models::Vector{String} = ["M1"], alphas::Vector{Float64} = [0.05], slice::Vector{Int}, states_rows::Integer,
        rows::AbstractVector{<:AbstractDict}, sources::AbstractDict = Dict{String, Any}(),
        state_source::AbstractString = "full_state", config_change::Function = identity,
    )
    directory = mkpath(joinpath(root, name))
    sd_write_toml(
        joinpath(directory, "provenance.toml"),
        Dict{String, Any}(
            "run_label" => label, "commit" => commit, "state_source" => state_source, "dirty" => false,
            "start_time" => "2026-12-28T10:00:00.000Z", "end_time" => "2026-12-28T11:00:00.000Z",
        ),
    )
    config = TOML.parsefile(SD_SMOKE)
    config["state_source"] = state_source
    config["inputs"]["slice"] = slice
    config["fits"] = Dict{String, Any}(m => Dict{String, Any}(o => "gp_fit_$(m)_$(o)" for o in ("Pu", "Re", "beta")) for m in models)
    config["margins"]["alphas"] = alphas
    config_change(config)
    sd_write_toml(joinpath(directory, "config.toml"), config)
    sd_write_toml(joinpath(directory, "sources.toml"), merge(sd_sources(models, slice, states_rows, state_source), sources))
    lines = [join(SD_DECISIONS_COLUMNS, ",")]
    for row in rows
        full = merge(sd_row_defaults(state_source), Dict{String, String}(k => string(v) for (k, v) in row))
        push!(lines, join([full[c] for c in SD_DECISIONS_COLUMNS], ","))
    end
    write(joinpath(directory, "decisions.csv"), join(lines, "\n") * "\n")
    return directory
end

"""
    sd_sources(models::Vector{String}, slice::Vector{Int}, states_rows::Integer, state_source::AbstractString) -> Dict{String, Any}

The sources.toml of a hand-made member (B5 of the PR 2 design): label, state_source,
the states file, its SHA-256 and its row count `states_rows`, the slice, the closed-loop and physics configs and their
SHA-256, Pu_min 0.9, omega 0.7, t_solve_s 5.0, the fit run IDs by model and output, and
no source runs.
"""
function sd_sources(models::Vector{String}, slice::Vector{Int}, states_rows::Integer, state_source::AbstractString)
    return Dict{String, Any}(
        "label" => SD_LABEL, "state_source" => state_source, "states" => "experiments/configs/gp/decision_states.csv",
        "states_sha256" => repeat("a", 64), "states_rows" => states_rows, "slice" => slice, "closed_loop" => "experiments/configs/closed_loop/w21c/w21c_current_b4_w1.toml",
        "closed_loop_sha256" => repeat("b", 64), "physics" => "experiments/configs/mpc_predictions_smoke.toml",
        "physics_sha256" => repeat("c", 64), "Pu_min" => 0.9, "omega" => 0.7, "t_solve_s" => 5.0,
        "fits" => Dict{String, Any}(m => Dict{String, Any}(o => "gp_fit_$(m)_$(o)" for o in ("Pu", "Re", "beta")) for m in models),
        "runs" => Dict{String, Any}[],
    )
end

"""
    sd_row_defaults(state_source::AbstractString) -> Dict{String, String}

The fields of a hand-made decisions.csv row that a test does not set: a feasible,
planned decision without a plant failure, with the label and `state_source`.
"""
function sd_row_defaults(state_source::AbstractString)
    defaults = Dict{String, String}(c => "" for c in SD_DECISIONS_COLUMNS)
    merge!(
        defaults, Dict{String, String}(
            "stratum" => "1", "tau_s" => "2.0", "y_feed" => "0.125", "seed" => "1", "t_ads_s" => "60.0", "P_I_Pa" => "50000.0",
            "infeasible" => "false", "no_plan" => "false", "status" => "0", "refused" => "0", "n_candidates" => "8",
            "Pu_predicted" => "0.95", "Re_predicted" => "0.9", "beta_predicted" => "0.01", "Re_omega_predicted" => "0.907",
            "Re_realised" => "0.9", "beta_realised" => "0.01", "state_source" => state_source, "label" => SD_LABEL,
        ),
    )
    return defaults
end

"""
    sd_batch(root::AbstractString, id::AbstractString, members::AbstractVector{<:Tuple{AbstractString, AbstractString}}) -> String

A launcher-schema batch.toml in `root/id` whose members are the (label, run directory
name) pairs of `members`, every member with exit code 0; returns the batch ID.
"""
function sd_batch(root::AbstractString, id::AbstractString, members::AbstractVector{<:Tuple{AbstractString, AbstractString}})
    tables = [
        Dict{String, Any}("label" => l, "run_directory" => "/cluster/results/$n", "exitcode" => 0, "termsignal" => 0, "timed_out" => false)
            for (l, n) in members
    ]
    sd_write_toml(joinpath(mkpath(joinpath(root, id)), "batch.toml"), Dict{String, Any}("failed" => false, "problems" => String[], "members" => tables))
    return id
end

"""
    sd_report_config(batches::Vector{String}; B::Integer = 200, seed::Integer = 20261227) -> String

A copy of the committed decisions_report_smoke.toml naming `batches`, with `B` and `seed`,
written into a new temporary directory; its path.
"""
function sd_report_config(batches::Vector{String}; B::Integer = 200, seed::Integer = 20261227)
    parsed = TOML.parsefile(SD_REPORT_SMOKE)
    parsed["inputs"]["batches"] = batches
    parsed["bootstrap"]["B"] = B
    parsed["seed"] = seed
    return sd_write_toml(joinpath(mktempdir(), basename(SD_REPORT_SMOKE)), parsed)
end

"""
    sd_report_main(config::AbstractString, root::AbstractString) -> String

The report's `main(config; root, repository)` in its shared sandbox; its run directory.
"""
sd_report_main(config::AbstractString, root::AbstractString) =
    withenv(() -> Base.invokelatest(sandbox_global(sd_report(), :main), config; root, repository = SD_ROOT), "RESULTS_ROOT" => root)

"""
    sd_with_change(change::Function, path::AbstractString, body::Function) -> Any

`body()` with the file at `path` changed by `change(text) -> text`, the original text
restored afterwards whatever happens.
"""
function sd_with_change(change::Function, path::AbstractString, body::Function)
    original = read(path, String)
    write(path, change(original))
    try
        return body()
    finally
        write(path, original)
    end
end

"""
    sd_busy(seconds::Real) -> Nothing

Busy-wait for `seconds` (s) of wall time, so that the wait counts in a timed region on
one thread.
"""
function sd_busy(seconds::Real)
    t0 = time_ns()
    while (time_ns() - t0) / 1.0e9 < seconds
    end
    return nothing
end

"""
    sd_stub_physics(recorder::NamedTuple) -> Function

A counting physics hook with `predicted_outcome`'s signature: records the candidate and
returns a smooth, finite outcome of it, at no simulation cost.
"""
function sd_stub_physics(recorder::NamedTuple)
    return function (model::Any, controller::Any, feed::Any, boundaries::AbstractVector{<:Real}, d::CycleDecision)
        recorder.push((d.t_ads, d.P_I))
        return (; Pu = 0.88 + 0.001 * (d.t_ads - 10), Re = 0.9 - 0.001 * (d.t_ads - 10), beta = 1.0e-6 * (d.P_I - 15_000))
    end
end

"""
    sd_timing_probe(config::AbstractString, root::AbstractString, output::AbstractString) -> Nothing

The timing run of the decisions config at `config` (purpose timing) in the results root
`root` with SD12's recording hooks: a state-loading hook that busy-waits 5 s, a
restrict_state hook that busy-waits 50 ms, a stub physics hook (`sd_stub_physics`) that
busy-waits 20 ms per call, a counting plant hook; the restrict and physics hooks record
the worker model they were given and their own interval [start, stop] (`time_ns`, from
entry to return). Writes to `output` (TOML) the run `directory`, this process's
`julia_threads`, the counts `restricts`, `loads` and `plants`, the restrict and physics
`events` in call order, `controllers`, the number of distinct worker models seen, and
`calls`, a table per call with `kind` ("restrict" or "physics"), `start` and `stop` (ns).
Run in a child Julia process by SD12b and SD12c, and in this process by SD12c's one-worker
case (test list 16).
"""
function sd_timing_probe(config::AbstractString, root::AbstractString, output::AbstractString)
    restricts, loads, plants = Threads.Atomic{Int}(0), Threads.Atomic{Int}(0), Threads.Atomic{Int}(0)
    events = sd_recorder()
    seen = sd_recorder()
    spans = sd_recorder()
    restrict = function (m::CycleModel, state::PlantState)
        t0 = time_ns()
        Threads.atomic_add!(restricts, 1)
        events.push("restrict")
        seen.push(objectid(m))
        sd_busy(0.05)
        restricted = restrict_state(m, state)
        stop = Ref(0)
        spans.push(("restrict", Int(t0), stop))
        # Read last, after the allocations and the lock above, so that they lie inside the stub's interval.
        stop[] = Int(time_ns())
        return restricted
    end
    load_state = function (path::AbstractString, record::Integer, ncells::Integer)
        Threads.atomic_add!(loads, 1)
        sd_busy(5.0)
        return read_state(path, record, ncells)
    end
    stub = sd_stub_physics(sd_recorder())
    physics = function (model::Any, controller::Any, feed::Any, boundaries::AbstractVector{<:Real}, d::CycleDecision)
        t0 = time_ns()
        events.push("physics")
        seen.push(objectid(model))
        sd_busy(0.02)
        outcome = stub(model, controller, feed, boundaries, d)
        stop = Ref(0)
        spans.push(("physics", Int(t0), stop))
        stop[] = Int(time_ns())
        return outcome
    end
    plant = (args...; kwargs...) -> (Threads.atomic_add!(plants, 1); predict_cycle(args...; kwargs...))
    directory = sd_main(config, root; hooks = sd_hooks((; restrict, load_state, plant, physics)))
    record = Dict{String, Any}(
        "directory" => directory, "julia_threads" => Threads.nthreads(), "restricts" => restricts[], "loads" => loads[],
        "plants" => plants[], "events" => String.(events.calls), "controllers" => length(unique(seen.calls)),
        "calls" => Dict{String, Any}[Dict{String, Any}("kind" => kind, "start" => start, "stop" => stop[]) for (kind, start, stop) in spans.calls],
    )
    sd_write_toml(output, record)
    return nothing
end

"""
    sd_union_ns(intervals::AbstractVector{<:Tuple{Integer, Integer}}) -> Int

The length (ns) of the union of the intervals [start, stop] in `intervals`: the sum of the
elementary segments between consecutive distinct end points that lie inside at least one
interval. Written independently of the script's union (test list 16, SD12c).
"""
function sd_union_ns(intervals::AbstractVector{<:Tuple{Integer, Integer}})
    points = sort(unique(Int[p for iv in intervals for p in iv]))
    return sum((b - a for (a, b) in zip(points[1:(end - 1)], points[2:end]) if any(iv -> iv[1] <= a && b <= iv[2], intervals)); init = 0)
end

"""
    sd_probe_segments(probe::AbstractDict) -> Vector{Vector{NamedTuple}}

The calls of an `sd_timing_probe` record in order of start, split at each restrict_state:
one segment `(; kind, start, stop)` per timed or warm-up call of a model with physics, its
restrict_state first. Each call's `run_jobs` returns only when all its jobs have, so no
call's interval reaches into the next segment (test list 16, SD12c).
"""
function sd_probe_segments(probe::AbstractDict)
    calls = sort([(; kind = c["kind"], start = c["start"], stop = c["stop"]) for c in probe["calls"]]; by = c -> c.start)
    segments = Vector{NamedTuple}[]
    for c in calls
        c.kind == "restrict" ? push!(segments, NamedTuple[c]) : push!(last(segments), c)
    end
    return segments
end

"""
    sd_rr_fixture(parent::AbstractString) -> NamedTuple

The inputs of RR5 (PSE GP plan, test list 10) under a results root nested in `parent`
(`rr_results_root`): copies of the fixture launch's batch, run list and split with its runs
root linked (`launch`, absolute paths); a copy of the fixture's W19 run whose
predictions.csv is the fixture's stub table and whose `[controller.numerics]` are the W21c
member config's (`w19_table`), so that the M2 fits pass the purpose-kept physics check and
restore as fitted; copies of the fixture's M1 and M2 fit runs (`fits`, model => output =>
directory). Also `results`, `models`, `physics_config` (`sd_physics_config` of the W21c
numerics) and `fit_inputs(model)`, the `[inputs]` entries of a fit's config that name
files (launch, and the W19 table for M2).
"""
function sd_rr_fixture(parent::AbstractString)
    fixture = sd_fixture()
    results = rr_results_root(parent)
    launch_dir = mkpath(joinpath(results, "launch"))
    launch = Dict(k => joinpath(launch_dir, basename(v)) for (k, v) in fixture.launch)
    foreach(k -> cp(fixture.launch[k], launch[k]), ("batch", "run_list", "split"))
    symlink(fixture.launch["runs_root"], launch["runs_root"])
    w19 = joinpath(mkpath(joinpath(results, "w19")), basename(dirname(fixture.w19)))
    cp(dirname(fixture.w19), w19)
    cp(fixture.physics, joinpath(w19, "predictions.csv"); force = true)
    numerics = TOML.parsefile(SD_W21C)["controller"]["numerics"]
    w19_config = TOML.parsefile(joinpath(w19, "config.toml"))
    w19_config["controller"]["numerics"] = deepcopy(numerics)
    sd_write_toml(joinpath(w19, "config.toml"), w19_config)
    w19_table = joinpath(w19, "predictions.csv")
    models = ("M1", "M2")
    fits_dir = mkpath(joinpath(results, "fits"))
    fits = Dict(m => Dict(o => cp(fixture.fits[m][o], joinpath(fits_dir, basename(fixture.fits[m][o]))) for o in ("Pu", "Re", "beta")) for m in models)
    fit_inputs = (m::AbstractString) -> m == "M1" ? copy(launch) : merge(launch, Dict("physics" => w19_table))
    return (; results, launch, w19_table, models, fits, physics_config = sd_physics_config(numerics), fit_inputs)
end
