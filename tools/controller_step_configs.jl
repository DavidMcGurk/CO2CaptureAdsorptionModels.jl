# Config tool of the steady-state gain check across controller max_dt (item 5 follow-up;
# docs/plans/mpc-official-runs.md, Sec. 3.5, amendment of 2026-12-26). Writes, into an
# absent directory (experiments/configs/controller_step), from the design file
# (tools/controller_step_design.toml), for each controller step k = 1/max_dt, five
# experiments/css_cycle.jl configs of the N = 30 controller model: the centre at the
# nominal point and ± the small excitation amplitudes in t_ads and in P_I, and one
# launcher batch of all of them.
#
# The configs are item 5 (C)'s: tools/iso_purity_configs.jl is loaded into its own module
# and its `design_point` and `css_config` are called unchanged, so the point, amplitudes,
# departures and model tables are exactly item 5's. The only change is `[numerics]
# first_dt`, fixed at the controller design's `[controller.numerics] first_dt` at every
# step (user decision (2), 2026-12-26; D004), and `ncells` from the same table. Before
# anything is written the tool refuses a step that is not 1/k s, a step given twice, a
# step the closed-loop harness refuses at the controller's first_dt and min_dt
# (`check_whole_step_growth`, as experiments/closed_loop.jl `controller_numerics`), and a
# controller whose nonlinear tolerance or steady-state settings are not the retune
# config's, so that the controller model and the item 5 model cannot silently mix.
#
# Generated files, never edited by hand:
#     julia --project tools/controller_step_configs.jl tools/controller_step_design.toml experiments/configs/controller_step
using CO2CaptureAdsorptionModels: CO2CaptureAdsorptionModels
using TOML: TOML

# Item 5's config tool, whose expressions the configs reuse. Base.include: the tests
# include this file into a bare Module(), which has no `include`.
const ITEM5 = Module(:ControllerStepItem5Configs)
Base.include(ITEM5, joinpath(@__DIR__, "iso_purity_configs.jl"))

const CSS_SCRIPT = "experiments/css_cycle.jl"
const DESIGN_ENTRIES = ("steps", "controller_design", "iso_purity_design", "config_dir", "batch")
# The [css] entries that experiments/common/newton_route.jl `newton_css_settings` reads.
const CSS_KEYS = (
    "method", "tol", "handover", "krylov", "coarse_cells", "max_cycles", "warm_start", "confirm_cycles",
    "confirm_nonlinear_tolerance", "fallback_max_cycles",
)
# (slot, lever, sign) of the five runs at each step, in batch order.
const SLOTS = (("centre", "", 0), ("t_ads_plus", "t_ads", 1), ("t_ads_minus", "t_ads", -1), ("P_I_plus", "P_I", 1), ("P_I_minus", "P_I", -1))

"""
    entry_text(value::Any, unit::AbstractString) -> String

`value` as `repr` gives it, followed by `unit` unless it is empty.
"""
entry_text(value::Any, unit::AbstractString) = isempty(unit) ? repr(value) : "$(repr(value)) $unit"

"""
    check_steps(steps::Any, first_dt::Real, min_dt::Real, source::AbstractString) -> Vector{Float64}

The design's `steps` (s), refused naming the entry, value and unit unless they are a
non-empty list of distinct steps 1/k s with k a positive integer, each accepted by
`check_whole_step_growth` at the controller's `first_dt` and `min_dt` (s), the check of
experiments/closed_loop.jl `controller_numerics`. `source` names the controller design.
"""
function check_steps(steps::Any, first_dt::Real, min_dt::Real, source::AbstractString)
    (steps isa AbstractVector && !isempty(steps) && all(s -> s isa Real, steps)) ||
        throw(ArgumentError("steps = $(repr(steps)); a non-empty list of steps in s is needed"))
    for step in steps
        (step > 0 && isinteger(1 / step) && 1 / round(Int, 1 / step) == step) ||
            throw(ArgumentError("steps entry $(entry_text(step, "s")) is not 1/k s with k a positive integer"))
        count(==(step), steps) == 1 || throw(ArgumentError("steps entry $(entry_text(step, "s")) is given more than once"))
    end
    for step in steps
        try
            CO2CaptureAdsorptionModels.check_whole_step_growth(step, first_dt, min_dt)
        catch caught
            caught isa ArgumentError || rethrow()
            throw(
                ArgumentError(
                    "steps entry $(entry_text(step, "s")) is refused at the controller's first_dt = $(entry_text(first_dt, "s")) and " *
                        "min_dt = $(entry_text(min_dt, "s")) of $source [controller.numerics]: $(caught.msg)",
                ),
            )
        end
    end
    return Float64.(steps)
end

"""
    check_equal(key::AbstractString, value::Any, value_source::AbstractString, expected::Any, expected_source::AbstractString; unit::AbstractString = "") -> Nothing

Refuse, naming the key, both files and both values (with `unit`), a `value` read from
`value_source` that is not `expected` read from `expected_source` (`isequal`, so bitwise
for numbers).
"""
function check_equal(
        key::AbstractString, value::Any, value_source::AbstractString, expected::Any, expected_source::AbstractString;
        unit::AbstractString = "",
    )
    isequal(value, expected) || throw(
        ArgumentError(
            "$key = $(entry_text(value, unit)) in $value_source, but $(entry_text(expected, unit)) in $expected_source; the controller model and item 5's model would mix",
        ),
    )
    return nothing
end

"""
    controller_inputs(input::AbstractDict) -> NamedTuple

The controller design named by the design file `input` and its `[controller.numerics]`
(`ncells`, `first_dt`, `min_dt` in s, `nonlinear_tolerance`), checked against the retune
config of the iso-purity design: phase B's `nonlinear_tolerance` must equal the retune's
`[numerics]` one; the `[css]` of the controller design's `base` (which
tools/closed_loop_configs.jl copies into every closed-loop config's `[controller.css]`)
must equal the retune's `[css]` in every entry `newton_css_settings` reads, and its
`keep_step_pattern` and `nonlinear_tolerance` the retune's `[numerics]` entries of those
names. Each refusal names the key, both files and both values.
"""
function controller_inputs(input::AbstractDict)
    source = input["controller_design"]
    controller = TOML.parsefile(ITEM5.repository_file(source))
    numerics = controller["controller"]["numerics"]
    iso = TOML.parsefile(ITEM5.repository_file(input["iso_purity_design"]))
    retune_source = iso["retune_config"]
    retune = TOML.parsefile(ITEM5.repository_file(retune_source))
    base_source = controller["base"]
    base = TOML.parsefile(ITEM5.repository_file(base_source))
    check_equal(
        "nonlinear_tolerance", numerics["nonlinear_tolerance"], "$source [controller.numerics]",
        retune["numerics"]["nonlinear_tolerance"], "$retune_source [numerics]",
    )
    for key in CSS_KEYS
        check_equal("css.$key", get(base["css"], key, nothing), "$base_source [css]", get(retune["css"], key, nothing), "$retune_source [css]")
    end
    for key in ("keep_step_pattern", "nonlinear_tolerance")
        check_equal(key, get(base["css"], key, nothing), "$base_source [css]", retune["numerics"][key], "$retune_source [numerics]")
    end
    return (; source, ncells = numerics["ncells"], first_dt = numerics["first_dt"], min_dt = numerics["min_dt"])
end

"""
    step_config(point::NamedTuple, ncells::Integer, max_dt::Real, first_dt::Real, lever::AbstractString, sign::Integer) -> Dict{String, Any}

The css_cycle config of one run: item 5's `css_config` at `ncells` and `max_dt` (s) with
the departures of (C)'s run on `lever` at `sign` (+1 or -1; `""` and 0 for the centre at
the nominal factor), written with item 5's expressions, and `[numerics] first_dt` =
`first_dt` (s), the controller's.

Ref: [mpc-official-runs plan, Sec. 3.5 (C); amendment 2026-12-26, user decision (2)]
"""
function step_config(point::NamedTuple, ncells::Integer, max_dt::Real, first_dt::Real, lever::AbstractString, sign::Integer)
    departures = if lever == ""
        Dict("t_ads" => point.factor)
    elseif lever == "t_ads"
        Dict("t_ads" => (point.t_ads + sign * point.amplitude_t_ads) / point.row.t_ads)
    else
        Dict("t_ads" => point.factor, "P_I" => (point.row.P_I + sign * point.amplitude_P_I) / point.row.P_I)
    end
    config = ITEM5.css_config(point, ncells, max_dt, departures)
    config["numerics"]["first_dt"] = first_dt
    return config
end

"""
    generate(input_path::AbstractString) -> Dict{String, String}

The generated files of the design file at `input_path`, by path relative to the output
directory, with their text (see the file header). Every check runs before any text is
made.
"""
function generate(input_path::AbstractString)
    input = TOML.parsefile(input_path)
    unknown = setdiff(keys(input), DESIGN_ENTRIES)
    isempty(unknown) || throw(ArgumentError("$input_path: unknown entries $(sort!(collect(unknown)))"))
    absent = setdiff(DESIGN_ENTRIES, keys(input))
    isempty(absent) || throw(ArgumentError("$input_path: missing entries $(sort!(collect(absent)))"))
    controller = controller_inputs(input)
    steps = check_steps(input["steps"], controller.first_dt, controller.min_dt, controller.source)
    iso = TOML.parsefile(ITEM5.repository_file(input["iso_purity_design"]))
    point = ITEM5.design_point(iso)
    source = "tools/$(basename(input_path))"
    config_dir = input["config_dir"]
    ncells = controller.ncells
    note = [
        "Generated by tools/controller_step_configs.jl from $source; do not edit.",
        "Nominal point: kept run $(point.nominal_run) (t_ads_factor $(repr(point.factor))), through $(iso["design"]).",
    ]
    files = Dict{String, String}()
    members = String[]
    for max_dt in steps
        k = round(Int, 1 / max_dt)
        for (slot, lever, sign) in SLOTS
            name = "step_n$(ncells)_dt$(k)_$slot.toml"
            what = lever == "" ? "nominal t_ads and P_I" : lever == "t_ads" ?
                "t_ads = nominal $(sign > 0 ? "+" : "-") $(point.amplitude_t_ads) s" :
                "P_I = nominal $(sign > 0 ? "+" : "-") $(point.amplitude_P_I) Pa at the nominal t_ads"
            header = [
                note...,
                "Steady-state gain check across controller max_dt (docs/plans/mpc-official-runs.md, Sec. 3.5, amendment 2026-12-26): $what,",
                "N = $ncells, max_dt = $max_dt s, first_dt = $(controller.first_dt) s ($(controller.source) [controller.numerics]).",
            ]
            files[name] = ITEM5.toml_text(header, step_config(point, ncells, max_dt, controller.first_dt, lever, sign))
            push!(members, name)
        end
    end
    batch = Dict{String, Any}(
        "prepare" => true, "seed" => point.retune["seed"],
        "phases" => [
            Dict{String, Any}(
                "concurrency" => input["batch"]["concurrency"],
                "members" => [Dict{String, Any}("script" => CSS_SCRIPT, "config" => "$config_dir/$name", "replicates" => 1) for name in members],
            ),
        ],
    )
    files["batch.toml"] = "# Generated by tools/controller_step_configs.jl from $source; do not edit.\n" *
        "# The steady-state gain check across controller max_dt on the Mac. Run from the repository root:\n" *
        "#     julia --project experiments/launch.jl $config_dir/batch.toml\n" * sprint(io -> TOML.print(io, batch; sorted = true))
    return files
end

"""
    main(input_path::AbstractString, output::AbstractString) -> String

Write the files of `generate(input_path)` into the new directory `output` and return it;
an existing `output` is refused before anything is written.
"""
function main(input_path::AbstractString, output::AbstractString)
    ispath(output) && throw(ArgumentError("$output exists; regenerate into an absent directory"))
    files = generate(input_path)
    for (name, text) in files
        path = joinpath(output, name)
        mkpath(dirname(path))
        write(path, text)
    end
    return output
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: julia --project tools/controller_step_configs.jl <design.toml> <output directory>")
    println(main(ARGS[1], ARGS[2]))
end
