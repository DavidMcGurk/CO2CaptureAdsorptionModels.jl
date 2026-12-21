# Inputs, input selection and controller evaluators of the PSE Gaussian processes
# (docs/plans/pse-gaussian-processes.md, Sec. 4, Sec. 8 and questions 13, 14).

# Input names and how each is read from a sample (units in `GPSample`'s docstring).
const GP_INPUTS = Dict{String, Function}(
    "t_ads_s" => s -> s.t_ads_s, "P_I_Pa" => s -> s.P_I_Pa, "tau_s" => s -> s.tau_s, "y_feed" => s -> s.y_feed,
    "v_feed_m_s" => s -> s.v_feed_m_s, "N_bed_CO2_mol" => s -> s.N_bed_CO2_gas_mol + s.N_bed_CO2_adsorbed_mol,
    "T_mean_K" => s -> s.T_mean_K, "T_w_mean_K" => s -> s.T_w_mean_K, "Pu_previous" => s -> s.Pu_previous,
    "t_ads_previous_s" => s -> s.t_ads_previous_s, "P_I_previous_Pa" => s -> s.P_I_previous_Pa,
)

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
    gp_evaluator(fits::NamedTuple{(:Pu, :Re, :beta)}, fixed::AbstractDict{<:AbstractString, <:Real}, psi::Real, physics::Union{Nothing, Function}) -> Function

The candidate function `(model, d::CycleDecision) -> (; Pu, Re, beta)` of
`search_decision` for the fitted models `fits` (one per output): each output's inputs
are `fit.inputs`, with t_ads_s and P_I_Pa from the candidate `d` and the others from
`fixed`; Pu = mu_Pu - psi sd_Pu, Re and beta their predictive means (plan Sec. 8 and
question 6). For models with physics, `physics(model, d)` (one call per candidate, for
example the controller's `predicted_outcome`) gives the prediction of each output.
"""
function gp_evaluator(
        fits::NamedTuple{(:Pu, :Re, :beta)}, fixed::AbstractDict{<:AbstractString, <:Real}, psi::Real,
        physics::Union{Nothing, Function},
    )
    needs_physics = any(f -> gp_uses_physics_input(f.kind) || gp_uses_physics_mean(f.kind), fits)
    needs_physics && physics === nothing && throw(ArgumentError("these models need a physics prediction"))
    return function (model::Any, d::CycleDecision)
        prediction = needs_physics ? physics(model, d) : nothing
        out = map(GP_OUTPUTS) do name
            fit = getfield(fits, Symbol(name))
            x = [n == "t_ads_s" ? d.t_ads : n == "P_I_Pa" ? d.P_I : fixed[n] for n in fit.inputs]
            f = (gp_uses_physics_input(fit.kind) || gp_uses_physics_mean(fit.kind)) ? [getfield(prediction, Symbol(name))] : nothing
            predict_gp(fit, reshape(x, 1, :), f)
        end
        return (; Pu = out[1].mean[1] - psi * out[1].sd[1], Re = out[2].mean[1], beta = out[3].mean[1])
    end
end
