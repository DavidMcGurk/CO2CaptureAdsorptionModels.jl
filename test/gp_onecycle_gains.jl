# Test list 11 of docs/plans/pse-gaussian-processes.md, Sec. 11.12: the M1 one-cycle gains
# compared with the plant's (exploratory). experiments/gp_onecycle_gains.jl on the smoke run
# of experiments/onecycle_gains.jl (test/onecycle_gains_helpers.jl, made once per process)
# and three M1 smoke fits of the GP experiment fixture with the headline fits' input lists.
# Expected values come from the analytic case, the one-cycle run's own files, the restored
# fits called here and the rules of the plan, never from the output under test. Every run
# writes under mktempdir(); nothing reads results/ and nothing in the repository changes.
#
# Interfaces these tests fix, where the plan names none:
# - `main(config_path; root = results_root(), repository = package_root())`.
# - `onecycle_settings(config) -> NamedTuple` (`purpose`, `onecycle_run`, `fits` by slot).
# - `gp_gain(triple, h) -> NamedTuple` (`central`, `forward`, `backward`, `resolution`,
#   `resolved`) and `onecycle_input_matrix(rows, inputs) -> Matrix{Float64}`.
using CO2CaptureAdsorptionModels
using SHA: sha256
using Test
using TOML

@isdefined(gp_point_row) || include("gp_helpers.jl")
@isdefined(gm_fixture) || include("gp_experiment_helpers.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))
@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(OG_RUNS) || include("onecycle_gains_helpers.jl")

const GG_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "gp_onecycle_gains.jl")
const GG_SLOTS = ("Pu", "Re", "beta")
const GG_LEVERS = ("t_ads", "P_I")
const GG_DECISIONS = ("nominal", "t_ads_minus", "t_ads_plus", "P_I_minus", "P_I_plus")
# The input lists of the M1 headline fits (fit.toml of the fits named in
# experiments/configs/gp/evaluate_M1_{Pu,Re,beta}.toml), so that every input the one-cycle
# run maps is exercised, Pu_previous among them.
const GG_INPUTS = Dict(
    "Pu" => ["t_ads_s", "P_I_Pa", "tau_s", "y_feed", "v_feed_m_s", "N_bed_CO2_mol", "T_mean_K", "Pu_previous"],
    "Re" => ["t_ads_s", "P_I_Pa", "tau_s", "y_feed", "v_feed_m_s", "t_ads_previous_s", "P_I_previous_Pa", "Pu_previous", "N_bed_CO2_mol", "T_w_mean_K", "T_mean_K"],
    "beta" => ["t_ads_s", "P_I_Pa", "tau_s", "y_feed", "v_feed_m_s", "Pu_previous", "T_w_mean_K", "t_ads_previous_s", "P_I_previous_Pa", "N_bed_CO2_mol", "T_mean_K"],
)
const GG_PREDICTIONS_HEADER = ["output", "fit_run", "tau_s", "decision", "mean", "sd", "outside_inputs", "Pu_previous_newton", "Pu_previous_interface"]
const GG_GAINS_HEADER = [
    "kind", "model", "tau_s", "output", "lever", "amplitude", "value_minus", "value_centre", "value_plus", "central",
    "forward", "backward", "resolution", "resolved", "comparison",
]
const GG_COMPARISON_HEADER = ["tau_s", "output", "lever", "counted", "gp_central", "gp_resolved", "plant_central", "plant_resolved", "comparison", "inside_training_range"]

"""
    gg_sandbox() -> Module

A module holding `experiments/gp_onecycle_gains.jl`, shared within the process.
"""
gg_sandbox() = shared_sandbox(GG_SCRIPT)

"""
    gg_header(path::AbstractString) -> Vector{String}

The header line of the CSV file at `path`, split at commas.
"""
gg_header(path::AbstractString) = String.(split(first(readlines(path)), ','))

"""
    gg_copy_run(parent::AbstractString, name::AbstractString) -> String

A copy of the one-cycle smoke run's directory as `parent/name`; returns its path.
"""
gg_copy_run(parent::AbstractString, name::AbstractString) = cp(og_smoke_run().directory, joinpath(parent, name))

"""
    gg_config(onecycle_run::AbstractString, fits::AbstractDict; purpose::AbstractString = "smoke") -> Dict{String, Any}

The committed smoke config with the one-cycle run directory `onecycle_run`, the fit run
directories `fits` (by slot), `purpose` and this process's Julia thread count.
"""
function gg_config(onecycle_run::AbstractString, fits::AbstractDict; purpose::AbstractString = "smoke")
    config = TOML.parsefile(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "gp", "onecycle_smoke.toml"))
    config["purpose"] = purpose
    config["inputs"]["onecycle_run"] = onecycle_run
    config["fits"] = Dict{String, Any}(fits)
    config["execution"]["julia_threads"] = Threads.nthreads()
    return config
end

"""
    gg_run(config::AbstractDict, parent::AbstractString, name::AbstractString) -> String

Write `config` under `parent` and run the script on it with the results root
`parent/name`; returns the run directory.
"""
function gg_run(config::AbstractDict, parent::AbstractString, name::AbstractString)
    path = joinpath(parent, "$name.toml")
    open(io -> TOML.print(io, config), path, "w")
    main = sandbox_global(gg_sandbox(), :main)
    return Base.invokelatest(main, path; root = mkpath(joinpath(parent, name)))
end

"""
    gg_refused(config::AbstractDict, parent::AbstractString, name::AbstractString, needle::AbstractString) -> Bool

Whether running `config` throws an `ArgumentError` whose message contains `needle`, with
no run directory made under `parent/name`.
"""
function gg_refused(config::AbstractDict, parent::AbstractString, name::AbstractString, needle::AbstractString)
    message = try
        gg_run(config, parent, name)
        return false
    catch err
        err isa ArgumentError || rethrow()
        err.msg
    end
    return occursin(needle, message) && isempty(readdir(joinpath(parent, name)))
end

"""
    gg_matrix(rows::AbstractVector{<:AbstractDict}, inputs::AbstractVector{<:AbstractString}) -> Matrix{Float64}

The input matrix of the one-cycle rows `rows` for the input list `inputs`, built here
independently of the script: each row's column of the same name parsed as Float64, with
Pu_previous read from `Pu_previous_newton`.
"""
function gg_matrix(rows::AbstractVector{<:AbstractDict}, inputs::AbstractVector{<:AbstractString})
    column = (n::AbstractString) -> n == "Pu_previous" ? "Pu_previous_newton" : n
    return [parse(Float64, r[column(n)]) for r in rows, n in inputs]
end

# Three M1 smoke fits (one per slot, the headline input lists) and one smoke run on the
# one-cycle smoke run, shared by the test sets below.
const GG_PARENT = mktempdir()
const GG_FITS = Dict(
    slot => gm_smoke(
        "gp_fit.jl", "fit_smoke.toml", joinpath(GG_PARENT, "fit_$slot");
        change = c -> (c["model"]["output"] = slot; c["model"]["inputs"] = GG_INPUTS[slot]),
    ) for slot in GG_SLOTS
)
const GG_ONECYCLE = og_smoke_run().directory
const GG_BEFORE = smoke_repository_files(pkgdir(CO2CaptureAdsorptionModels))
const GG_FIRST = gg_run(gg_config(GG_ONECYCLE, GG_FITS), GG_PARENT, "first")
const GG_AFTER = smoke_repository_files(pkgdir(CO2CaptureAdsorptionModels))

@testset "GG1: the gain function on a quadratic: central = b + 2c x0, forward - backward = 2ch, spread = |c| h, resolved strictly [PSE GP plan test list 11, GG1; controller_model_report.jl gain_estimates]" begin
    gain = (triple::AbstractVector, h::Real) -> call_sandbox(gg_sandbox(), :gp_gain, triple, h)
    # Dyadic a, b, c, x0, h: every value and difference below is exact in Float64.
    f = (a::Real, b::Real, c::Real) -> (x::Real -> a + b * x + c * x^2)
    q = f(1.0, 0.5, 0.25)
    x0, h = 2.0, 0.5
    g = gain([q(x0 - h), q(x0), q(x0 + h)], h)
    @test g.central == 0.5 + 2 * 0.25 * x0
    @test g.forward - g.backward == 2 * 0.25 * h
    @test g.resolution == 0.25 * h
    @test g.resolved
    # A large curvature: |central| below the spread.
    q = f(1.0, 0.5, 4.0)
    g = gain([q(-h), q(0.0), q(h)], h)
    @test g.central == 0.5 && g.resolution == 4.0 * h && !g.resolved
    # At equality, |central| = spread: not resolved (strict inequality).
    q = f(1.0, 0.5, 1.0)
    g = gain([q(-h), q(0.0), q(h)], h)
    @test g.central == g.resolution && !g.resolved
    # A negative slope with small curvature is resolved too.
    q = f(0.0, -1.0, 0.25)
    g = gain([q(-h), q(0.0), q(h)], h)
    @test g.central == -1.0 && g.resolved
    @test_throws ArgumentError gain([1.0, 2.0, 3.0], 0.0)
end

@testset "GG2: the plant's rule: the gain function reproduces the plant rows of the one-cycle smoke run and every row of gains_gp.csv [PSE GP plan test list 11, GG2]" begin
    plant = filter(r -> r["model"] == "plant", og_rows(joinpath(GG_ONECYCLE, "gains.csv")))
    @test length(plant) == 6
    for r in plant
        triple = parse.(Float64, [r["value_minus"], r["value_centre"], r["value_plus"]])
        g = call_sandbox(gg_sandbox(), :gp_gain, triple, parse(Float64, r["amplitude"]))
        @test (g.central, g.forward, g.backward, g.resolution) == parse.(Float64, (r["central"], r["forward"], r["backward"], r["resolution"]))
        @test g.resolved == parse(Bool, r["resolved"])
    end
    amplitude = Dict(r["lever"] => r["amplitude"] for r in plant)
    predictions = og_rows(joinpath(GG_FIRST, "predictions.csv"))
    mean = Dict((r["output"], r["tau_s"], r["decision"]) => r["mean"] for r in predictions)
    rows = og_rows(joinpath(GG_FIRST, "gains_gp.csv"))
    @test !isempty(rows)
    for r in rows
        @test r["kind"] == "one_cycle" && r["model"] == "M1"
        @test r["amplitude"] == amplitude[r["lever"]]
        labels = ("$(r["lever"])_minus", "nominal", "$(r["lever"])_plus")
        @test [r["value_minus"], r["value_centre"], r["value_plus"]] == [mean[(r["output"], r["tau_s"], l)] for l in labels]
        g = call_sandbox(gg_sandbox(), :gp_gain, parse.(Float64, [mean[(r["output"], r["tau_s"], l)] for l in labels]), parse(Float64, r["amplitude"]))
        @test (r["central"], r["forward"], r["backward"], r["resolution"], r["resolved"]) == string.((g.central, g.forward, g.backward, g.resolution, g.resolved))
    end
end

@testset "GG3: each row becomes the fit's input vector in its own order, Pu_previous from the Newton value; bad inputs are refused before any run directory [PSE GP plan test list 11, GG3]" begin
    rows = og_rows(joinpath(GG_ONECYCLE, "gp_inputs.csv"))
    # Precondition: the two Pu_previous columns differ somewhere, so the choice is visible.
    @test any(r -> r["Pu_previous_newton"] != r["Pu_previous_interface"], rows)
    for slot in GG_SLOTS, inputs in (GG_INPUTS[slot], reverse(GG_INPUTS[slot]))
        X = call_sandbox(gg_sandbox(), :onecycle_input_matrix, rows, inputs)
        @test X isa Matrix{Float64}
        @test X == gg_matrix(rows, inputs)
    end
    @test_throws ArgumentError call_sandbox(gg_sandbox(), :onecycle_input_matrix, rows, ["t_ads_s", "no_such_input"])
    # The refusals name the item and its row or tau and value; the expected texts are built
    # here from the smoke run's own rows.
    tau1 = parse(Float64, first(rows)["tau_s"])
    plus = first(filter(r -> r["decision"] == "t_ads_plus", rows))
    minus = first(filter(r -> r["decision"] == "P_I_minus", rows))
    mktempdir() do parent
        cases = [
            ("missing_column", d -> og_drop_column(joinpath(d, "gp_inputs.csv"), "T_w_mean_K"), "missing [\"T_w_mean_K\"]"),
            ("unknown_decision", d -> og_edit_csv(joinpath(d, "gp_inputs.csv"), (h, rs) -> (rs[2][findfirst(==("decision"), h)] = "t_ads_sideways"; (h, rs))), "row 2 has unknown decision \"t_ads_sideways\""),
            (
                "tau_not_listed", d -> og_edit_toml(joinpath(d, "reading.toml"), r -> foreach(k -> r[k] = filter(!=(tau1), r[k]), ("counted_tau_s", "uncounted_tau_s"))),
                "row 1 has tau = $tau1 s, in neither counted_tau_s nor uncounted_tau_s",
            ),
            (
                "step_t_ads", d -> og_edit_csv(
                    joinpath(d, "gp_inputs.csv"), function (h::AbstractVector, rs::AbstractVector)
                        k, j = findfirst(==("t_ads_s"), h), findfirst(==("decision"), h)
                        r = rs[findfirst(x -> x[j] == "t_ads_plus", rs)]
                        r[k] = string(parse(Float64, r[k]) + 0.5)
                        return (h, rs)
                    end,
                ), "at tau = $(plus["tau_s"]) s the decision t_ads_plus is (t_ads, P_I) = $((parse(Float64, plus["t_ads_s"]) + 0.5, parse(Float64, plus["P_I_Pa"])))",
            ),
            (
                "step_P_I", d -> og_edit_csv(
                    joinpath(d, "gp_inputs.csv"), function (h::AbstractVector, rs::AbstractVector)
                        k, j = findfirst(==("P_I_Pa"), h), findfirst(==("decision"), h)
                        r = rs[findfirst(x -> x[j] == "P_I_minus", rs)]
                        r[k] = string(parse(Float64, r[k]) - 1.0)
                        return (h, rs)
                    end,
                ), "at tau = $(minus["tau_s"]) s the decision P_I_minus is (t_ads, P_I) = $((parse(Float64, minus["t_ads_s"]), parse(Float64, minus["P_I_Pa"]) - 1.0))",
            ),
        ]
        for (k, (name, change, needle)) in enumerate(cases)
            # A neutral directory name, so that the run's name cannot supply the needle.
            run = gg_copy_run(parent, "case_$k")
            change(run)
            @test gg_refused(gg_config(run, GG_FITS), parent, "refused_$name", needle)
        end
    end
end

@testset "GG4: predictions.csv is predict_gp of each restored fit on the whole input matrix built here, bit for bit [PSE GP plan test list 11, GG4]" begin
    rows = og_rows(joinpath(GG_ONECYCLE, "gp_inputs.csv"))
    predictions = og_rows(joinpath(GG_FIRST, "predictions.csv"))
    for slot in GG_SLOTS
        restored = call_sandbox(gg_sandbox(), :restore_fit_run, GG_FITS[slot], "/")
        @test restored.fit.inputs == GG_INPUTS[slot]
        p = predict_gp(restored.fit, gg_matrix(rows, restored.fit.inputs), nothing)
        written = filter(r -> r["output"] == slot, predictions)
        @test length(written) == length(rows)
        @test [(r["tau_s"], r["decision"]) for r in written] == [(r["tau_s"], r["decision"]) for r in rows]
        @test all(r -> r["fit_run"] == basename(GG_FITS[slot]), written)
        @test parse.(Float64, [r["mean"] for r in written]) == p.mean
        @test parse.(Float64, [r["sd"] for r in written]) == p.sd
        @test [r["Pu_previous_newton"] for r in written] == [r["Pu_previous_newton"] for r in rows]
        @test [r["Pu_previous_interface"] for r in written] == [r["Pu_previous_interface"] for r in rows]
    end
end

"""
    gg_outside(rows::AbstractVector{<:AbstractDict}, fit::AbstractString) -> Vector{String}

For each one-cycle row, the inputs of the fit run `fit` that lie outside the closed range
of its training samples, joined by ';' in the fit's input order: computed here from the
restored fit's training samples.
"""
function gg_outside(rows::AbstractVector{<:AbstractDict}, fit::AbstractString)
    restored = call_sandbox(gg_sandbox(), :restore_fit_run, fit, "/")
    inputs = restored.fit.inputs
    T = call_sandbox(gg_sandbox(), :gp_input_matrix, restored.training, inputs)
    lo, hi = vec(minimum(T; dims = 1)), vec(maximum(T; dims = 1))
    X = gg_matrix(rows, inputs)
    return [join([inputs[j] for j in eachindex(inputs) if !(lo[j] <= X[i, j] <= hi[j])], ';') for i in axes(X, 1)]
end

"""
    gg_check_comparison(run::AbstractString, onecycle::AbstractString) -> Bool

Whether comparison.csv and the training-range columns of predictions.csv of the run
`run` follow the plan's rules on the one-cycle run `onecycle`, checked here: rule (i) of
the sign comparison on gains_gp.csv and the plant rows, `counted` from reading.toml and
the counted outputs, and the training-range flags from `gg_outside`.
"""
function gg_check_comparison(run::AbstractString, onecycle::AbstractString)
    inputs = og_rows(joinpath(onecycle, "gp_inputs.csv"))
    reading = TOML.parsefile(joinpath(onecycle, "reading.toml"))
    counted = Set(Float64.(reading["counted_tau_s"]))
    plant = Dict((r["output"], r["lever"]) => r for r in og_rows(joinpath(onecycle, "gains.csv")) if r["model"] == "plant")
    predictions = og_rows(joinpath(run, "predictions.csv"))
    outside = Dict{Tuple{String, String, String}, String}()
    ok = true
    for slot in GG_SLOTS
        expected = gg_outside(inputs, GG_FITS[slot])
        written = filter(r -> r["output"] == slot, predictions)
        ok &= [r["outside_inputs"] for r in written] == expected
        for (r, e) in zip(inputs, expected)
            outside[(slot, r["tau_s"], r["decision"])] = e
        end
    end
    gains = Dict((r["tau_s"], r["output"], r["lever"]) => r for r in og_rows(joinpath(run, "gains_gp.csv")))
    rows = og_rows(joinpath(run, "comparison.csv"))
    taus = unique(r["tau_s"] for r in inputs)
    ok &= Set((r["tau_s"], r["output"], r["lever"]) for r in rows) == Set((t, o, l) for t in taus, o in GG_SLOTS, l in GG_LEVERS)
    ok &= length(rows) == 6 * length(taus)
    side = function (r::AbstractDict)
        triple = parse.(Float64, [r["value_minus"], r["value_centre"], r["value_plus"]])
        return (evaluated = all(isfinite, triple), central = parse(Float64, r["central"]), resolved = parse(Bool, r["resolved"]))
    end
    for r in rows
        g, p = side(gains[(r["tau_s"], r["output"], r["lever"])]), side(plant[(r["output"], r["lever"])])
        expected = !(g.evaluated && p.evaluated) ? "not evaluated" :
            !(g.resolved && p.resolved) ? "sign unresolved" :
            sign(g.central) == sign(p.central) ? "no contradiction" : "contradiction"
        ok &= r["comparison"] == expected == gains[(r["tau_s"], r["output"], r["lever"])]["comparison"]
        ok &= r["gp_central"] == gains[(r["tau_s"], r["output"], r["lever"])]["central"] && r["plant_central"] == plant[(r["output"], r["lever"])]["central"]
        ok &= parse(Bool, r["counted"]) == (parse(Float64, r["tau_s"]) in counted && r["output"] in ("Pu", "Re"))
        labels = ("$(r["lever"])_minus", "nominal", "$(r["lever"])_plus")
        ok &= parse(Bool, r["inside_training_range"]) == all(l -> isempty(outside[(r["output"], r["tau_s"], l)]), labels)
    end
    return ok
end

"""
    gg_box() -> Dict{String, Tuple{Float64, Float64}}

For each input of the three smoke fits, the closed range shared by their training
samples (the largest lower and smallest upper end over the fits that use it), computed
here from the restored fits.
"""
function gg_box()
    box = Dict{String, Tuple{Float64, Float64}}()
    for slot in GG_SLOTS
        restored = call_sandbox(gg_sandbox(), :restore_fit_run, GG_FITS[slot], "/")
        inputs = restored.fit.inputs
        T = call_sandbox(gg_sandbox(), :gp_input_matrix, restored.training, inputs)
        for (j, n) in enumerate(inputs)
            lo, hi = minimum(T[:, j]), maximum(T[:, j])
            box[n] = haskey(box, n) ? (max(box[n][1], lo), min(box[n][2], hi)) : (lo, hi)
        end
    end
    return box
end

"""
    gg_boxed_run(parent::AbstractString, name::AbstractString; plant_central::Real, nan_plant::Union{Nothing, Tuple{String, String}} = nothing) -> String

A copy of the one-cycle smoke run, `parent/name`, moved inside the smoke fits' training
box (`gg_box`), so that the inside branch of the training-range flag and the resolved
branches of the sign comparison are reached: every input column set to its range's
midpoint, the k-th of K tau to the fraction k/(K+1) of the tau range (reading.toml mapped
alike), the step sizes to 1/20 of the t_ads and P_I ranges (the plant rows' amplitudes
and the decisions built from them), and every plant row of gains.csv resolved with
central `plant_central`; for `nan_plant` = (output, lever), that plant row's value_minus
is NaN. A test fixture, not a physical state.
"""
function gg_boxed_run(parent::AbstractString, name::AbstractString; plant_central::Real, nan_plant::Union{Nothing, Tuple{String, String}} = nothing)
    run = gg_copy_run(parent, name)
    box = gg_box()
    mid = (n::AbstractString) -> (box[n][1] + box[n][2]) / 2
    h = Dict("t_ads" => (box["t_ads_s"][2] - box["t_ads_s"][1]) / 20, "P_I" => (box["P_I_Pa"][2] - box["P_I_Pa"][1]) / 20)
    taus = unique(parse(Float64, r["tau_s"]) for r in og_rows(joinpath(run, "gp_inputs.csv")))
    lo, hi = box["tau_s"]
    tau = Dict(t => lo + k * (hi - lo) / (length(taus) + 1) for (k, t) in enumerate(taus))
    step = Dict(
        "nominal" => (0.0, 0.0), "t_ads_minus" => (-h["t_ads"], 0.0), "t_ads_plus" => (h["t_ads"], 0.0),
        "P_I_minus" => (0.0, -h["P_I"]), "P_I_plus" => (0.0, h["P_I"]),
    )
    og_edit_csv(
        joinpath(run, "gp_inputs.csv"), function (header::AbstractVector, rows::AbstractVector)
            column = Dict(c => k for (k, c) in enumerate(header))
            for r in rows
                dt, dP = step[r[column["decision"]]]
                r[column["tau_s"]] = string(tau[parse(Float64, r[column["tau_s"]])])
                r[column["t_ads_s"]] = string(mid("t_ads_s") + dt)
                r[column["P_I_Pa"]] = string(mid("P_I_Pa") + dP)
                r[column["Pu_previous_newton"]] = string(mid("Pu_previous"))
                for n in keys(box)
                    n in ("tau_s", "t_ads_s", "P_I_Pa", "Pu_previous") || (r[column[n]] = string(mid(n)))
                end
            end
            return (header, rows)
        end,
    )
    og_edit_toml(joinpath(run, "reading.toml"), r -> foreach(k -> r[k] = [tau[Float64(t)] for t in r[k]], ("counted_tau_s", "uncounted_tau_s")))
    og_edit_csv(
        joinpath(run, "gains.csv"), function (header::AbstractVector, rows::AbstractVector)
            column = Dict(c => k for (k, c) in enumerate(header))
            for r in rows
                r[column["model"]] == "plant" || continue
                r[column["amplitude"]] = string(h[r[column["lever"]]])
                r[column["central"]] = string(Float64(plant_central))
                r[column["resolved"]] = "true"
                (r[column["output"]], r[column["lever"]]) == nan_plant && (r[column["value_minus"]] = "NaN")
            end
            return (header, rows)
        end,
    )
    return run
end

@testset "GG5: sign comparison by rule (i) in all four outcomes, counted τ from reading.toml (Pu and Re only), training-range flags inside and outside, one row pushed outside [PSE GP plan test list 11, GG5]" begin
    @test gg_check_comparison(GG_FIRST, GG_ONECYCLE)
    reading = TOML.parsefile(joinpath(GG_ONECYCLE, "reading.toml"))
    # Precondition: both counted and uncounted τ occur, and beta rows exist but are never counted.
    @test !isempty(reading["counted_tau_s"]) && !isempty(reading["uncounted_tau_s"])
    rows = og_rows(joinpath(GG_FIRST, "comparison.csv"))
    @test any(r -> r["output"] == "beta", rows) && all(r -> r["counted"] == "false", filter(r -> r["output"] == "beta", rows))
    mktempdir() do parent
        # reading.toml edited: a counted τ moved to the uncounted list is followed.
        moved = gg_copy_run(parent, "moved")
        t = first(reading["counted_tau_s"])
        og_edit_toml(joinpath(moved, "reading.toml"), r -> (r["counted_tau_s"] = filter(!=(t), r["counted_tau_s"]); push!(r["uncounted_tau_s"], t)))
        run = gg_run(gg_config(moved, GG_FITS), parent, "moved_run")
        @test gg_check_comparison(run, moved)
        @test all(r -> r["counted"] == "false", filter(r -> parse(Float64, r["tau_s"]) == t, og_rows(joinpath(run, "comparison.csv"))))
        # Inside the training box, with the plant's gains all positive (A) and all negative
        # with one plant value NaN (B): every row inside, and the four outcomes of rule (i)
        # occur over the smoke run, A and B.
        inside = gg_boxed_run(parent, "inside_a"; plant_central = 1.0)
        run_a = gg_run(gg_config(inside, GG_FITS), parent, "inside_a_run")
        @test gg_check_comparison(run_a, inside)
        @test all(r -> isempty(r["outside_inputs"]), og_rows(joinpath(run_a, "predictions.csv")))
        rows_a = og_rows(joinpath(run_a, "comparison.csv"))
        @test all(r -> r["inside_training_range"] == "true", rows_a)
        negative = gg_boxed_run(parent, "inside_b"; plant_central = -1.0, nan_plant = ("beta", "P_I"))
        run_b = gg_run(gg_config(negative, GG_FITS), parent, "inside_b_run")
        @test gg_check_comparison(run_b, negative)
        rows_b = og_rows(joinpath(run_b, "comparison.csv"))
        @test all(r -> r["comparison"] == "not evaluated", filter(r -> (r["output"], r["lever"]) == ("beta", "P_I"), rows_b))
        @test any(r -> r["gp_resolved"] == "true", rows_a)
        @test Set(r["comparison"] for r in vcat(rows, rows_a, rows_b)) == Set(["not evaluated", "sign unresolved", "contradiction", "no contradiction"])
        # One row pushed outside: T_mean_K (an input of every fit) of the first nominal row of
        # the inside copy set far above any training value; its τ turns outside, the others
        # stay inside.
        pushed = gg_boxed_run(parent, "pushed"; plant_central = 1.0)
        og_edit_csv(
            joinpath(pushed, "gp_inputs.csv"), function (h::AbstractVector, rs::AbstractVector)
                k, j = findfirst(==("T_mean_K"), h), findfirst(==("decision"), h)
                rs[findfirst(x -> x[j] == "nominal", rs)][k] = "1.0e6"
                return (h, rs)
            end,
        )
        run = gg_run(gg_config(pushed, GG_FITS), parent, "pushed_run")
        @test gg_check_comparison(run, pushed)
        first_nominal = first(filter(r -> r["decision"] == "nominal", og_rows(joinpath(run, "predictions.csv"))))
        @test first_nominal["outside_inputs"] == "T_mean_K"
        tau = first_nominal["tau_s"]
        comparison = og_rows(joinpath(run, "comparison.csv"))
        @test all(r -> r["inside_training_range"] == "false", filter(r -> r["tau_s"] == tau, comparison))
        @test all(r -> r["inside_training_range"] == "true", filter(r -> r["tau_s"] != tau, comparison))
    end
end

@testset "GG6: an unfinished one-cycle run, a dirty or off-main one for a kept purpose, a fit not of M1 or of another output are refused before any run directory [PSE GP plan test list 11, GG6]" begin
    mktempdir() do parent
        # Neutral directory names, so that a run's name cannot supply the needle.
        unfinished = gg_copy_run(parent, "run_a")
        og_edit_toml(joinpath(unfinished, "provenance.toml"), p -> delete!(p, "end_time"))
        @test gg_refused(gg_config(unfinished, GG_FITS), parent, "refused_unfinished", "provenance.toml has no end_time")
        clean = gg_copy_run(parent, "run_b")
        og_edit_toml(joinpath(clean, "provenance.toml"), p -> (p["dirty"] = false; p["on_origin_main"] = true))
        dirty = gg_copy_run(parent, "run_c")
        og_edit_toml(joinpath(dirty, "provenance.toml"), p -> (p["dirty"] = true; p["on_origin_main"] = true))
        @test gg_refused(gg_config(dirty, GG_FITS; purpose = "kept"), parent, "refused_dirty", "dirty = true, not false")
        off_main = gg_copy_run(parent, "run_d")
        og_edit_toml(joinpath(off_main, "provenance.toml"), p -> (p["dirty"] = false; p["on_origin_main"] = false))
        @test gg_refused(gg_config(off_main, GG_FITS; purpose = "kept"), parent, "refused_off_main", "on_origin_main = false, not true")
        # The same runs pass where they should: clean for kept, dirty for smoke.
        @test isdir(gg_run(gg_config(clean, GG_FITS; purpose = "kept"), parent, "kept_clean"))
        @test isdir(gg_run(gg_config(dirty, GG_FITS), parent, "smoke_dirty"))
        m3 = cp(GG_FITS["Pu"], joinpath(parent, "fit_m3"))
        og_edit_toml(joinpath(m3, "fit.toml"), r -> r["kind"] = "M3")
        @test gg_refused(gg_config(GG_ONECYCLE, merge(GG_FITS, Dict("Pu" => m3))), parent, "refused_m3", "a fit of kind M3, not of model M1")
        @test gg_refused(gg_config(GG_ONECYCLE, merge(GG_FITS, Dict("Re" => GG_FITS["Pu"]))), parent, "refused_slot", "a fit of output Pu, not Re")
        @test gg_refused(gg_config(GG_ONECYCLE, merge(GG_FITS, Dict("beta" => GG_FITS["Re"]))), parent, "refused_slot_beta", "a fit of output Re, not beta")
        # Config errors are refused before a run directory, too.
        for (name, change) in (
                ("purpose", c -> c["purpose"] = "final"), ("extra", c -> c["extra"] = 1), ("no_beta", c -> delete!(c["fits"], "beta")),
                ("extra_fit", c -> c["fits"]["Tw"] = GG_FITS["Pu"]), ("extra_input", c -> c["inputs"]["extra"] = 1), ("no_seed", c -> delete!(c, "seed")),
            )
            config = gg_config(GG_ONECYCLE, GG_FITS)
            change(config)
            @test_throws ArgumentError call_sandbox(gg_sandbox(), :onecycle_settings, config)
            @test gg_refused(config, parent, "refused_config_$name", "")
        end
    end
end

@testset "GG7: the smoke run writes its files with their headers and row counts; nothing in the repository changes [PSE GP plan test list 11, GG7; experiments rule]" begin
    for file in ("config.toml", "provenance.toml", "predictions.csv", "gains_gp.csv", "comparison.csv", "inputs.toml")
        @test isfile(joinpath(GG_FIRST, file))
    end
    @test haskey(TOML.parsefile(joinpath(GG_FIRST, "provenance.toml")), "end_time")
    @test gg_header(joinpath(GG_FIRST, "predictions.csv")) == GG_PREDICTIONS_HEADER
    @test gg_header(joinpath(GG_FIRST, "gains_gp.csv")) == GG_GAINS_HEADER
    @test gg_header(joinpath(GG_FIRST, "comparison.csv")) == GG_COMPARISON_HEADER
    # gains_gp.csv has the layout of the one-cycle run's own gains.csv.
    @test gg_header(joinpath(GG_ONECYCLE, "gains.csv")) == GG_GAINS_HEADER
    rows = og_rows(joinpath(GG_ONECYCLE, "gp_inputs.csv"))
    taus = unique(r["tau_s"] for r in rows)
    @test length(rows) == length(GG_DECISIONS) * length(taus)
    @test length(og_rows(joinpath(GG_FIRST, "predictions.csv"))) == length(GG_SLOTS) * length(rows)
    @test length(og_rows(joinpath(GG_FIRST, "gains_gp.csv"))) == 6 * length(taus)
    @test length(og_rows(joinpath(GG_FIRST, "comparison.csv"))) == 6 * length(taus)
    record = TOML.parsefile(joinpath(GG_FIRST, "inputs.toml"))
    @test record["onecycle_run"] == basename(GG_ONECYCLE)
    @test record["fit_runs"] == Dict(slot => basename(GG_FITS[slot]) for slot in GG_SLOTS)
    plant = filter(r -> r["model"] == "plant", og_rows(joinpath(GG_ONECYCLE, "gains.csv")))
    @test string(record["h_t_s"]) == only(unique(r["amplitude"] for r in plant if r["lever"] == "t_ads"))
    @test string(record["h_P_Pa"]) == only(unique(r["amplitude"] for r in plant if r["lever"] == "P_I"))
    @test record["counted_outputs"] == ["Pu", "Re"]
    files = Dict(f["path"] => f["sha256"] for f in record["onecycle_files"])
    for name in ("gp_inputs.csv", "gains.csv", "reading.toml", "provenance.toml")
        @test files[joinpath(basename(GG_ONECYCLE), name)] == bytes2hex(open(sha256, joinpath(GG_ONECYCLE, name)))
    end
    @test GG_AFTER == GG_BEFORE
end
