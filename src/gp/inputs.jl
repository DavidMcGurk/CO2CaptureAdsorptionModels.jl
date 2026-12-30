# Inputs, input selection and controller evaluators of the PSE Gaussian processes
# (docs/plans/pse-gaussian-processes.md, Sec. 4, Sec. 8 and questions 13, 14).

# Input names and how each is read from a sample (units in `GPSample`'s docstring).
const GP_INPUTS = Dict{String, Function}(
    "t_ads_s" => s -> s.t_ads_s, "P_I_Pa" => s -> s.P_I_Pa, "tau_s" => s -> s.tau_s, "y_feed" => s -> s.y_feed,
    "v_feed_m_s" => s -> s.v_feed_m_s, "N_bed_CO2_mol" => s -> s.N_bed_CO2_gas_mol + s.N_bed_CO2_adsorbed_mol,
    "T_mean_K" => s -> s.T_mean_K, "T_w_mean_K" => s -> s.T_w_mean_K, "Pu_previous" => s -> s.Pu_previous,
    "t_ads_previous_s" => s -> s.t_ads_previous_s, "P_I_previous_Pa" => s -> s.P_I_previous_Pa,
)

# The inputs set by the decision; every other input is fixed at a state (`gp_fixed`).
const GP_DECISION_INPUTS = ("t_ads_s", "P_I_Pa")

# The state-summary fields of `GPSample` that a no-correction W19 table replaces (plan Sec. 11.14).
const GP_STATE_SUMMARIES = ("N_bed_CO2_gas_mol", "N_bed_CO2_adsorbed_mol", "T_mean_K", "T_w_mean_K")

# The outputs a model can predict, by field of `GPSample`.
const GP_OUTPUTS = ("Pu", "Re", "beta")

"""
    gp_input_matrix(samples::AbstractVector{<:GPSample}, names::AbstractVector{<:AbstractString}) -> Matrix{Float64}

One row per sample and one column per input name (`N_bed_CO2_mol` is the bed CO2
inventory, gas plus adsorbed). Throws for an unknown name.
"""
function gp_input_matrix(samples::AbstractVector{<:GPSample}, names::AbstractVector{<:AbstractString})
    for n in names
        haskey(GP_INPUTS, n) || throw(ArgumentError("unknown input $n; one of $(sort!(collect(keys(GP_INPUTS))))"))
    end
    return Float64[GP_INPUTS[n](s) for s in samples, n in names]
end

"""
    gp_output(samples::AbstractVector{<:GPSample}, output::AbstractString) -> Vector{Float64}

The end-of-cycle `output` (Pu, Re or beta) of each sample.
"""
function gp_output(samples::AbstractVector{<:GPSample}, output::AbstractString)
    output in GP_OUTPUTS || throw(ArgumentError("unknown output $output; one of $GP_OUTPUTS"))
    return Float64[getfield(s, Symbol(output)) for s in samples]
end

"""
    read_physics(path::AbstractString, state_source::AbstractString) -> Dict{Tuple{String, Int, Int}, NamedTuple}

The controller-model predictions of a W19 table (CSV with columns `run_id`, `cycle`,
`point`, `state_source`, `Pu`, `Re`, `beta`), keyed by (run, cycle, point), keeping the
rows of `state_source` (`full_state` or `no_correction`; plan Sec. 5). Throws on a key
listed twice.
"""
function read_physics(path::AbstractString, state_source::AbstractString)
    output = read_output(path)
    output.incomplete && throw(ArgumentError("$path: the last line is incomplete"))
    header = split(first(output.lines), ',')
    table = Dict{Tuple{String, Int, Int}, @NamedTuple{Pu::Float64, Re::Float64, beta::Float64}}()
    for line in output.lines[2:end]
        row = Dict(zip(header, split(line, ',')))
        row["state_source"] == state_source || continue
        key = (String(row["run_id"]), parse(Int, row["cycle"]), parse(Int, row["point"]))
        haskey(table, key) && throw(ArgumentError("$path: $key listed twice"))
        table[key] = (; Pu = parse(Float64, row["Pu"]), Re = parse(Float64, row["Re"]), beta = parse(Float64, row["beta"]))
    end
    return table
end

"""
    physics_vector(samples::AbstractVector{<:GPSample}, table::AbstractDict, output::AbstractString) -> Vector{Float64}

The physics prediction of `output` for each sample from a `read_physics` table. Throws,
naming the sample, if one has no prediction.
"""
function physics_vector(samples::AbstractVector{<:GPSample}, table::AbstractDict, output::AbstractString)
    output in GP_OUTPUTS || throw(ArgumentError("unknown output $output; one of $GP_OUTPUTS"))
    return map(samples) do s
        key = (s.run_id, s.cycle, s.point)
        haskey(table, key) || throw(ArgumentError("no physics prediction for run $(s.run_id), cycle $(s.cycle), point $(s.point)"))
        getfield(table[key], Symbol(output))
    end
end

"""
    read_state_summaries(path::AbstractString, state_source::AbstractString) -> Dict{Tuple{String, Int, Int}, NamedTuple}

The controller-model state summaries of a W19 table (CSV with columns `run_id`, `cycle`,
`point`, `state_source`, `N_bed_CO2_gas_mol` and `N_bed_CO2_adsorbed_mol` (mol),
`T_mean_K` and `T_w_mean_K` (K)), keyed by (run, cycle, point), keeping the rows of
`state_source`: per key the four `GPSample` fields of the controller state at tau (PSE GP
plan Sec. 11.14). Throws, naming the file, on a missing summary column or a key listed
twice.
"""
function read_state_summaries(path::AbstractString, state_source::AbstractString)
    output = read_output(path)
    output.incomplete && throw(ArgumentError("$path: the last line is incomplete"))
    header = split(first(output.lines), ',')
    for column in GP_STATE_SUMMARIES
        column in header || throw(ArgumentError("$path: no column $column, which the state summaries of $state_source need"))
    end
    names = Symbol.(GP_STATE_SUMMARIES)
    table = Dict{Tuple{String, Int, Int}, NamedTuple{names, NTuple{4, Float64}}}()
    for line in output.lines[2:end]
        row = Dict(zip(header, split(line, ',')))
        row["state_source"] == state_source || continue
        key = (String(row["run_id"]), parse(Int, row["cycle"]), parse(Int, row["point"]))
        haskey(table, key) && throw(ArgumentError("$path: $key listed twice"))
        table[key] = NamedTuple{names}(Tuple(parse(Float64, row[c]) for c in GP_STATE_SUMMARIES))
    end
    return table
end

"""
    replace_state_summaries(samples::AbstractVector{GPSample{T}}, table::AbstractDict) -> Vector{GPSample{T}}

`samples` with their state summaries `N_bed_CO2_gas_mol`, `N_bed_CO2_adsorbed_mol` (mol),
`T_mean_K` and `T_w_mean_K` (K) taken from `table` (`read_state_summaries`) for each
sample's (run, cycle, point), every other field unchanged (PSE GP plan Sec. 11.14). Throws,
naming the run, cycle and point, for a sample without a row.
"""
function replace_state_summaries(samples::AbstractVector{GPSample{T}}, table::AbstractDict) where {T <: Real}
    replaced = function (s::GPSample)
        key = (s.run_id, s.cycle, s.point)
        haskey(table, key) || throw(ArgumentError("no state summaries for run $(s.run_id), cycle $(s.cycle), point $(s.point) in the W19 table"))
        v = table[key]
        return GPSample{T}(
            s.run_id, s.cycle, s.point, s.label, s.tau_s, s.y_feed, s.v_feed_m_s, v.N_bed_CO2_gas_mol, v.N_bed_CO2_adsorbed_mol,
            v.T_mean_K, v.T_w_mean_K, s.t_ads_s, s.P_I_Pa, s.Pu, s.Re, s.beta, s.Pu_previous, s.t_ads_previous_s, s.P_I_previous_Pa,
        )
    end
    return GPSample{T}[replaced(s) for s in samples]
end

"""
    forward_selection(score::Function, base::AbstractVector{<:AbstractString}, candidates::AbstractVector, threshold::Real) -> NamedTuple

Greedy forward selection (plan question 14): starting from the inputs `base`, repeatedly
add the candidate (a vector of input names, added together) whose addition gives the
lowest `score(inputs)` (lower is better), as long as it improves on the current score by
at least `threshold`. Returns the chosen `inputs`, the `added` candidates in order and the
`history` of (inputs, score) evaluated.
"""
function forward_selection(score::Function, base::AbstractVector{<:AbstractString}, candidates::AbstractVector, threshold::Real)
    inputs = String.(base)
    current = score(inputs)
    history = Any[(copy(inputs), current)]
    remaining = [String.(c) for c in candidates]
    added = Vector{String}[]
    while !isempty(remaining)
        trials = [(c, score(vcat(inputs, c))) for c in remaining]
        append!(history, [(vcat(inputs, c), v) for (c, v) in trials])
        best = argmin(last, trials)
        current - last(best) >= threshold || break
        append!(inputs, first(best))
        push!(added, first(best))
        current = last(best)
        filter!(c -> c != first(best), remaining)
    end
    return (; inputs, added, history)
end

"""
    choose_inducing_count(scores::AbstractDict{<:Integer, <:Real}, tolerance::Real) -> Int

The smallest m whose validation score (lower is better) is within `tolerance` of the best
(plan question 14).
"""
function choose_inducing_count(scores::AbstractDict{<:Integer, <:Real}, tolerance::Real)
    best = minimum(values(scores))
    return minimum(m for (m, v) in scores if v - best <= tolerance)
end

"""
    gp_fixed(sample::GPSample) -> Dict{String, Float64}

The inputs of the state of `sample` other than the decision (`GP_DECISION_INPUTS`), read
as `gp_input_matrix` reads them: tau_s (s), y_feed (1), v_feed_m_s (m s^-1),
N_bed_CO2_mol (mol, gas plus adsorbed), T_mean_K and T_w_mean_K (K), Pu_previous (1),
t_ads_previous_s (s) and P_I_previous_Pa (Pa). PSE GP plan Sec. 8; test list 6 SD4.
"""
gp_fixed(sample::GPSample) = Dict(n => GP_INPUTS[n](sample) for n in keys(GP_INPUTS) if !(n in GP_DECISION_INPUTS))

"""
    gp_input_row(fit::GPFit, fixed::AbstractDict{<:AbstractString, <:Real}, d::CycleDecision) -> Matrix

The 1 x length(fit.inputs) input row of `fit` for the candidate `d`, columns in
`fit.inputs` order: t_ads_s (s) and P_I_Pa (Pa) from `d`, even if `fixed` holds them, and
every other input from `fixed` (units as in `gp_fixed`). PSE GP plan Sec. 8.
"""
function gp_input_row(fit::GPFit, fixed::AbstractDict{<:AbstractString, <:Real}, d::CycleDecision)
    return reshape([n == "t_ads_s" ? d.t_ads : n == "P_I_Pa" ? d.P_I : fixed[n] for n in fit.inputs], 1, :)
end

"""
    gp_candidate_predictions(fits::NamedTuple{(:Pu, :Re, :beta)}, fixed::AbstractDict{<:AbstractString, <:Real}, d::CycleDecision, prediction::Any) -> NamedTuple

The predictive means and the Pu sd of the fitted models `fits` (one per output) for the
candidate `d` at the state `fixed` (`gp_input_row`): `(; mu_Pu, sd_Pu, mu_Re, mu_beta)`,
all 1. `prediction` holds the physics prediction of each output (fields Pu, Re, beta) for
models with physics, and is ignored (`nothing` for M1) otherwise. No margin is applied.
PSE GP plan Sec. 8 and question 6.
"""
function gp_candidate_predictions(
        fits::NamedTuple{(:Pu, :Re, :beta)}, fixed::AbstractDict{<:AbstractString, <:Real}, d::CycleDecision, prediction::Any,
    )
    out = map(GP_OUTPUTS) do name
        fit = getfield(fits, Symbol(name))
        f = (gp_uses_physics_input(fit.kind) || gp_uses_physics_mean(fit.kind)) ? [getfield(prediction, Symbol(name))] : nothing
        predict_gp(fit, gp_input_row(fit, fixed, d), f)
    end
    return (; mu_Pu = out[1].mean[1], sd_Pu = out[1].sd[1], mu_Re = out[2].mean[1], mu_beta = out[3].mean[1])
end

"""
    gp_evaluator(fits::NamedTuple{(:Pu, :Re, :beta)}, fixed::AbstractDict{<:AbstractString, <:Real}, psi::Real, physics::Union{Nothing, Function}) -> Function

The candidate function `(model, d::CycleDecision) -> (; Pu, Re, beta)` of
`search_decision` for the fitted models `fits` (one per output), from
`gp_candidate_predictions` at the state `fixed` (`gp_fixed`): Pu = mu_Pu - psi sd_Pu, Re
and beta their predictive means (all 1; plan Sec. 8 and question 6). For models with
physics, `physics(model, d)` (one call per candidate, for example the controller's
`predicted_outcome`) gives the prediction of each output; models without physics never
call it. A candidate whose mu_Pu, sd_Pu, mu_Re or mu_beta is not finite is refused with
`CandidateRefused` naming that output (test list 6, question 7).
"""
function gp_evaluator(
        fits::NamedTuple{(:Pu, :Re, :beta)}, fixed::AbstractDict{<:AbstractString, <:Real}, psi::Real,
        physics::Union{Nothing, Function},
    )
    needs_physics = any(f -> gp_uses_physics_input(f.kind) || gp_uses_physics_mean(f.kind), fits)
    needs_physics && physics === nothing && throw(ArgumentError("these models need a physics prediction"))
    return function (model::Any, d::CycleDecision)
        p = gp_candidate_predictions(fits, fixed, d, needs_physics ? physics(model, d) : nothing)
        for (name, value) in pairs(p)
            isfinite(value) || throw(CandidateRefused("GP prediction $name = $value at t_ads = $(d.t_ads) s, P_I = $(d.P_I) Pa is not finite"))
        end
        return (; Pu = p.mu_Pu - psi * p.sd_Pu, Re = p.mu_Re, beta = p.mu_beta)
    end
end
