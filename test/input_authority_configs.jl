# Tests IA1 (b)-(g) and IA2 (b) of docs/plans/mpc-official-runs-tests.md (item 2, input
# authority at the nominal point; plan docs/plans/mpc-official-runs.md, Sec. 6.2):
# tools/input_authority_configs.jl writes, from tools/input_authority_design.toml, the launch
# design it names and the nominal-point snapshot that names, the steady (A) config of
# experiments/input_authority_steady.jl, the 12 one-cycle (B) configs of
# experiments/omega_pulse.jl and their launcher batch. Per the user's decision 1 of
# 2026-12-30, [criteria] is carried by the A config only; the B configs name the design file
# and carry the sizes through delta = s x nominal_decision(p). Nothing is simulated; every
# file is written under mktempdir(). Expected values are read from the design files here,
# never from the tool's output; the committed files are checked against a fresh generation
# (OM8 (c), IP4 (b) precedent).
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: table6_operating
using Test
using TOML: TOML

@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(IAC_REPOSITORY)
    const IAC_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
    const IAC_TOOL_PATH = joinpath(IAC_REPOSITORY, "tools", "input_authority_configs.jl")
    const IAC_DESIGN = joinpath(IAC_REPOSITORY, "tools", "input_authority_design.toml")
    const IAC_SOURCE = "tools/input_authority_design.toml"
    const IAC_COMMITTED = joinpath(IAC_REPOSITORY, "experiments", "configs", "input_authority")
    const IAC_OMEGA_SCRIPT = joinpath(IAC_REPOSITORY, "experiments", "omega_pulse.jl")
    const IAC_C1 = joinpath(IAC_REPOSITORY, "experiments", "configs", "omega", "c1")
    # The A config and the batch at the top of the output, the B configs in b/.
    const IAC_A = "input_authority_steady.toml"
    const IAC_BATCH = "batch.toml"
    const IAC_LEVER_NAMES = Dict("t_ads" => "tads", "P_I" => "pi")
    # The entries of a css_cycle-form [css], as newton_css_settings reads them.
    const IAC_NEWTON_CSS = (
        "method", "tol", "handover", "krylov", "coarse_cells", "max_cycles", "warm_start", "confirm_cycles",
        "confirm_nonlinear_tolerance", "fallback_max_cycles",
    )
    # IA1 (g): the tables of a B config compared with item 6's C1 nominal reference.
    const IAC_C1_TABLES = (
        "case", "numerics", "initial", "css", "decision_bounds", "timing", "recording", "measurements", "feed", "feed_node",
        "excitation", "departures", "omega", "run",
    )
    const IAC_GENERATED = Dict{String, String}()
    const IAC_EDITED = Ref("")
end

"""
    iac_tool() -> Module

The shared module with tools/input_authority_configs.jl included.
"""
iac_tool() = shared_sandbox(IAC_TOOL_PATH)

"""
    iac_omega() -> Module

The shared module with experiments/omega_pulse.jl included, for its `omega_settings`.
"""
iac_omega() = shared_sandbox(IAC_OMEGA_SCRIPT)

"""
    iac_generate(design::AbstractString, output::AbstractString) -> Vector{String}

The tool's `main(design, output)`.
"""
iac_generate(design::AbstractString, output::AbstractString) = Base.invokelatest(sandbox_global(iac_tool(), :main), design, output)

"""
    iac_output(design::AbstractString) -> String

The directory the tool writes from the design file `design`, generated once per process into
a new temporary directory.
"""
function iac_output(design::AbstractString)
    haskey(IAC_GENERATED, design) && return IAC_GENERATED[design]
    output = joinpath(mktempdir(), "input_authority")
    iac_generate(design, output)
    return IAC_GENERATED[design] = output
end

"""
    iac_files(directory::AbstractString) -> Dict{String, Vector{UInt8}}

Every file under `directory`, by its path relative to it, with its bytes.
"""
iac_files(directory::AbstractString) =
    Dict(relpath(joinpath(path, name), directory) => read(joinpath(path, name)) for (path, _, names) in walkdir(directory) for name in names)

"""
    iac_flat(table::AbstractDict; prefix::AbstractString = "") -> Dict{String, Any}

A parsed TOML table with its nested tables flattened into dotted keys, as `[departures]`
writes them (`operating.t_ads`).
"""
function iac_flat(table::AbstractDict; prefix::AbstractString = "")
    flat = Dict{String, Any}()
    for (key, value) in table
        name = isempty(prefix) ? key : prefix * "." * key
        value isa AbstractDict ? merge!(flat, iac_flat(value; prefix = name)) : (flat[name] = value)
    end
    return flat
end

"""
    iac_path(name::AbstractString) -> String

The file `name`, relative to the repository unless absolute.
"""
iac_path(name::AbstractString) = isabspath(name) ? name : joinpath(IAC_REPOSITORY, name)

"""
    iac_inputs(design_path::AbstractString) -> NamedTuple

The parsed `design` file at `design_path`, the `launch` design it names and the nominal-point
`snapshot` the launch's `[case] nominal` names.
"""
function iac_inputs(design_path::AbstractString)
    design = TOML.parsefile(design_path)
    launch = TOML.parsefile(iac_path(design["launch"]))
    snapshot = TOML.parsefile(iac_path(launch["case"]["nominal"]))
    return (; design, launch, snapshot)
end

"""
    iac_design(; design!::Function = identity, launch!::Function = identity, snapshot!::Function = identity) -> String

Copies of the committed design file, its launch design and the snapshot in a new temporary
directory, each changed in place by its function and linked by absolute paths (the design's
`launch`, the launch's `[case] nominal`). Returns the path of the design copy, named as the
committed one, so that the generated note names the same file.
"""
function iac_design(; design!::Function = identity, launch!::Function = identity, snapshot!::Function = identity)
    directory = mktempdir()
    inputs = iac_inputs(IAC_DESIGN)
    put = (name::AbstractString, table::AbstractDict) -> (path = joinpath(directory, name); open(io -> TOML.print(io, table), path, "w"); path)
    snapshot = deepcopy(inputs.snapshot)
    snapshot!(snapshot)
    launch = deepcopy(inputs.launch)
    launch["case"]["nominal"] = put("mpc_nominal_point.toml", snapshot)
    launch!(launch)
    design = deepcopy(inputs.design)
    design["launch"] = put("mpc_training_design_launch.toml", launch)
    design!(design)
    return put("input_authority_design.toml", design)
end

"""
    iac_edited_design() -> String

A design copy (`iac_design`) in which every value the tool is to read differs from the
committed one: the snapshot's t_ads factor (0.875, in `[nominal]` and its departure), run ID
and SHA-256; the design's sizes, s*, f*, `[controller]`, K and floor tolerance; the launch's
plant ncells. Built once per process.
"""
function iac_edited_design()
    isempty(IAC_EDITED[]) || return IAC_EDITED[]
    snapshot! = function (snapshot::AbstractDict)
        snapshot["nominal"]["t_ads_factor"] = 0.875
        only(snapshot["nominal"]["departures"])["factor"] = 0.875
        snapshot["run_id"] = "nominal_retune_edited_copy"
        snapshot["nominal_toml_sha256"] = repeat("ab", 32)
        return snapshot
    end
    design! = function (design::AbstractDict)
        design["criteria"]["sizes"] = [0.0625, 0.125]
        design["criteria"]["s_star"] = 0.75
        design["criteria"]["f_star"] = 3.0
        design["controller"]["ncells"] = 32
        design["controller"]["max_dt"] = 0.5
        design["controller"]["first_dt_factor"] = 0.125
        design["b"]["K"] = 7
        design["b"]["floor_nonlinear_tolerance"] = 2.0e-8
        return design
    end
    launch! = (launch::AbstractDict) -> (launch["numerics"]["ncells"] = 50; launch)
    return IAC_EDITED[] = iac_design(; design!, launch!, snapshot!)
end

"""
    iac_b_members() -> Vector{NamedTuple}

The 12 B members by label, with the lever they pulse ("" for a reference), the index of
their size among the sorted sizes (0 for a reference), their sign (±1.0, 0.0 for a
reference) and whether they are floor members: the reference and floor reference; the
pulses on t_ads and P_I at the smaller (s) and larger (l) size, + (p) and − (m); the floor
pulses at the larger size, + (plan Sec. 6.2 B; item 6's labels).
"""
function iac_b_members()
    members = [
        (; label = "reference", lever = "", size = 0, sign = 0.0, floor = false),
        (; label = "floor_reference", lever = "", size = 0, sign = 0.0, floor = true),
    ]
    for lever in ("t_ads", "P_I"), (j, z) in ((1, "s"), (2, "l")), (sign, g) in ((1.0, "p"), (-1.0, "m"))
        push!(members, (; label = "pulse_$(IAC_LEVER_NAMES[lever])_$(z)_$(g)", lever, size = j, sign, floor = false))
    end
    for lever in ("t_ads", "P_I")
        push!(members, (; label = "floor_pulse_$(IAC_LEVER_NAMES[lever])_l_p", lever, size = 2, sign = 1.0, floor = true))
    end
    return members
end

"""
    iac_b_path(output::AbstractString, label::AbstractString) -> String

The B config of member `label` in the generated directory `output`.
"""
iac_b_path(output::AbstractString, label::AbstractString) = joinpath(output, "b", "ia_b_$label.toml")

"""
    iac_header(path::AbstractString) -> Vector{String}

The comment lines at the top of the file at `path`, before its first entry.
"""
iac_header(path::AbstractString) = collect(Iterators.takewhile(line -> startswith(line, "#"), eachline(path)))

"""
    iac_check_deltas(output::AbstractString, inputs::NamedTuple) -> Nothing

IA1 (b): each B config's `[omega]` is the reference (kind and tolerance) or the pulse of its
lever with delta = s × u_nom, s = sign × size (sizes sorted from the design's `[criteria]`)
and u_nom the nominal decision of the config's own case and departures as
`omega_settings` builds it; tolerance T* of the launch, or the design's floor tolerance.
"""
function iac_check_deltas(output::AbstractString, inputs::NamedTuple)
    sizes = sort(Float64.(inputs.design["criteria"]["sizes"]))
    T_star, T_floor = inputs.launch["numerics"]["nonlinear_tolerance"], inputs.design["b"]["floor_nonlinear_tolerance"]
    for m in iac_b_members()
        config = TOML.parsefile(iac_b_path(output, m.label))
        T = m.floor ? T_floor : T_star
        expected = if isempty(m.lever)
            Dict{String, Any}("kind" => "reference", "nonlinear_tolerance" => T)
        else
            nominal = call_sandbox(iac_omega(), :omega_settings, config).nominal
            s = m.sign * sizes[m.size]
            Dict{String, Any}("kind" => "pulse", "lever" => m.lever, "delta" => s * getfield(nominal, Symbol(m.lever)), "nonlinear_tolerance" => T)
        end
        @test config["omega"] == expected
    end
    return nothing
end

"""
    iac_check_read(output::AbstractString, inputs::NamedTuple) -> Nothing

IA1 (c): every config's `[departures]` is `operating.t_ads` = the snapshot's t_ads_factor
alone, its header names the snapshot's run ID and SHA-256, and its seed is the design's;
the A config's `[case]` is the launch's with the snapshot route; every B config's `[css]`,
`[timing]` and warm-up are the launch's and its cycle count the warm-up plus the design's K.
"""
function iac_check_read(output::AbstractString, inputs::NamedTuple)
    (; design, launch, snapshot) = inputs
    F = snapshot["nominal"]["t_ads_factor"]
    for path in [joinpath(output, IAC_A); [iac_b_path(output, m.label) for m in iac_b_members()]]
        config = TOML.parsefile(path)
        header = join(iac_header(path), "\n")
        @test iac_flat(config["departures"]) == Dict{String, Any}("operating.t_ads" => F)
        @test occursin(snapshot["run_id"], header)
        @test occursin(snapshot["nominal_toml_sha256"], header)
        @test config["seed"] == design["seed"]
    end
    case = launch["case"]
    @test TOML.parsefile(joinpath(output, IAC_A))["case"] ==
        Dict{String, Any}("spec" => "haghpanah2013", "parameter_set" => case["parameter_set"], "P_L" => case["P_L"], "nominal" => case["nominal"])
    W = launch["run"]["warmup_cycles"]
    for m in iac_b_members()
        config = TOML.parsefile(iac_b_path(output, m.label))
        @test config["css"] == launch["css"]
        @test config["timing"] == launch["timing"]
        @test (config["run"]["warmup_cycles"], config["run"]["cycles"]) == (W, W + design["b"]["K"])
    end
    return nothing
end

"""
    iac_check_criteria(output::AbstractString, inputs::NamedTuple) -> Nothing

IA1 (e), decision 1 of 2026-12-30: the A config's `[criteria]` equals the design's; no B
config has a `[criteria]`, and every B header names the design file.
"""
function iac_check_criteria(output::AbstractString, inputs::NamedTuple)
    @test TOML.parsefile(joinpath(output, IAC_A))["criteria"] == inputs.design["criteria"]
    for m in iac_b_members()
        path = iac_b_path(output, m.label)
        @test !haskey(TOML.parsefile(path), "criteria")
        @test occursin(IAC_SOURCE, join(iac_header(path), "\n"))
    end
    return nothing
end

"""
    iac_check_columns(output::AbstractString, inputs::NamedTuple) -> Nothing

IA1 (f): every B config's `[numerics]` is the launch plant's (first_dt = first_dt_factor ×
max_dt). The A config holds the plant column in `[numerics]` and the design's controller
column in `[controller]`, each in the css_cycle form (ncells, max_dt, first_dt,
keep_step_pattern, nonlinear_tolerance; T* and keep_step_pattern of the launch), and the
launch's Newton settings in `[css]`.
"""
function iac_check_columns(output::AbstractString, inputs::NamedTuple)
    ln, lc, dc = inputs.launch["numerics"], inputs.launch["css"], inputs.design["controller"]
    plant = Dict{String, Any}(
        "ncells" => ln["ncells"], "max_dt" => ln["max_dt"], "first_dt" => ln["first_dt_factor"] * ln["max_dt"], "min_dt" => ln["min_dt"],
        "nonlinear_tolerance" => ln["nonlinear_tolerance"], "simulator" => ln["simulator"],
    )
    for m in iac_b_members()
        @test TOML.parsefile(iac_b_path(output, m.label))["numerics"] == plant
    end
    a = TOML.parsefile(joinpath(output, IAC_A))
    @test a["numerics"] == Dict{String, Any}(
        "ncells" => ln["ncells"], "max_dt" => ln["max_dt"], "first_dt" => ln["first_dt_factor"] * ln["max_dt"],
        "keep_step_pattern" => lc["keep_step_pattern"], "nonlinear_tolerance" => ln["nonlinear_tolerance"],
    )
    @test a["controller"] == Dict{String, Any}(
        "ncells" => dc["ncells"], "max_dt" => dc["max_dt"], "first_dt" => dc["first_dt_factor"] * dc["max_dt"],
        "keep_step_pattern" => lc["keep_step_pattern"], "nonlinear_tolerance" => ln["nonlinear_tolerance"],
    )
    @test a["css"] == Dict{String, Any}(name => lc[name] for name in IAC_NEWTON_CSS)
    return nothing
end

"""
    iac_refused(design::AbstractString, needles::AbstractVector{<:AbstractString}) -> Nothing

Generating from the design file `design` into a new temporary directory throws an
`ArgumentError` whose message holds every one of `needles` (the entry, its value, its unit).
"""
function iac_refused(design::AbstractString, needles::AbstractVector{<:AbstractString})
    thrown = try
        iac_generate(design, joinpath(mktempdir(), "input_authority"))
        nothing
    catch caught
        caught
    end
    @test thrown isa ArgumentError
    message = thrown isa ArgumentError ? thrown.msg : string(thrown)
    for needle in needles
        @test occursin(needle, message)
    end
    return nothing
end

@testset "IA1 (b): each B pulse's delta is s × the nominal decision of the config's own case and departures, s = ± a size of the design file, for t_ads (s) and P_I (Pa) [plan Sec. 7 q. 6 (a)]" begin
    @testset "committed design" begin
        iac_check_deltas(iac_output(IAC_DESIGN), iac_inputs(IAC_DESIGN))
    end
    @testset "edited design: other sizes and snapshot factor" begin
        iac_check_deltas(iac_output(iac_edited_design()), iac_inputs(iac_edited_design()))
    end
end

@testset "IA1 (c): the nominal point, the numerics and the controller column are read from the snapshot, the launch and the design file, not typed [plan Secs. 2.1, 7 q. 6]" begin
    inputs = iac_inputs(IAC_DESIGN)
    # Plan Sec. 2.1 (controller model, max_dt decided 2026-12-27) and the item 2 point (test
    # list, Scope: the Table 6 row at P_L = 7000 Pa).
    @test (inputs.design["controller"]["ncells"], inputs.design["controller"]["max_dt"], inputs.design["controller"]["first_dt_factor"]) == (30, 1.0, 0.05)
    @test (inputs.design["case"]["parameter_set"], inputs.design["case"]["P_L"]) == ("table6", 7000.0)
    @testset "committed design" begin
        output = iac_output(IAC_DESIGN)
        iac_check_read(output, inputs)
        for (name, _) in iac_files(output)
            @test first(eachline(joinpath(output, name))) == "# Generated by tools/input_authority_configs.jl from $IAC_SOURCE; do not edit."
        end
    end
    @testset "edited design: the generated values follow the copies" begin
        edited = iac_inputs(iac_edited_design())
        @test edited.snapshot["nominal"]["t_ads_factor"] != inputs.snapshot["nominal"]["t_ads_factor"]
        @test edited.design["controller"] != inputs.design["controller"]
        iac_check_read(iac_output(iac_edited_design()), edited)
        iac_check_columns(iac_output(iac_edited_design()), edited)
    end
end

@testset "IA1 (c): the generator is deterministic, refuses a non-empty output, and the committed files are a fresh generation [OM8 (c), IP4 (b) precedent]" begin
    first_output, second_output = joinpath(mktempdir(), "a"), joinpath(mktempdir(), "b")
    iac_generate(IAC_DESIGN, first_output)
    iac_generate(IAC_DESIGN, second_output)
    files = iac_files(first_output)
    @test Set(keys(files)) == Set([IAC_A; IAC_BATCH; [relpath(iac_b_path(first_output, m.label), first_output) for m in iac_b_members()]])
    @test files == iac_files(second_output)
    @test files == iac_files(IAC_COMMITTED)
    @test_throws ArgumentError iac_generate(IAC_DESIGN, first_output)
end

@testset "IA1 (d): every B changed config equals the reference outside [omega], and its header differs only in the member label [plan Sec. 6.2 B]" begin
    output = iac_output(IAC_DESIGN)
    reference_path = iac_b_path(output, "reference")
    reference = delete!(TOML.parsefile(reference_path), "omega")
    reference_header = iac_header(reference_path)
    for m in iac_b_members()
        m.label == "reference" && continue
        path = iac_b_path(output, m.label)
        @test isequal(delete!(TOML.parsefile(path), "omega"), reference)
        @test [replace(line, m.label => "reference") for line in iac_header(path)] == reference_header
        @test iac_header(path) != reference_header
    end
end

@testset "IA1 (e): the A config carries the design's [criteria]; the B configs carry none, name the design file and pin the sizes through delta (decision 1, 2026-12-30) [plan Sec. 7 q. 6]" begin
    @testset "committed design" begin
        iac_check_criteria(iac_output(IAC_DESIGN), iac_inputs(IAC_DESIGN))
    end
    @testset "edited design" begin
        iac_check_criteria(iac_output(iac_edited_design()), iac_inputs(iac_edited_design()))
    end
end

@testset "IA1 (f): the B configs run on the launch plant; the A config carries the plant column and the design's controller column [plan Sec. 2.1; item 6 C1 precedent]" begin
    iac_check_columns(iac_output(IAC_DESIGN), iac_inputs(IAC_DESIGN))
end

@testset "IA1 (g): the B reference and floor reference equal item 6's C1 nominal reference and floor reference in every table that sets the run (decisions 3, 6) [plan Sec. 6.2 B]" begin
    output = iac_output(IAC_DESIGN)
    for (label, c1) in (("reference", "om_c1_l100_on_reference.toml"), ("floor_reference", "om_c1_l100_on_floor_reference.toml"))
        generated, expected = TOML.parsefile(iac_b_path(output, label)), TOML.parsefile(joinpath(IAC_C1, c1))
        for table in IAC_C1_TABLES
            @test generated[table] == expected[table]
        end
    end
end

@testset "IA2 (b): the config tool refuses bad sizes, s*, f*, snapshot, case and a pulse outside the decision box, naming the entry, its value and its unit [julia-code.md; check_decision]" begin
    criteria = (name::AbstractString, value::Any) -> iac_design(; design! = (d::AbstractDict) -> (d["criteria"][name] = value; d))
    @testset "sizes not two increasing values in (0, 1): $(repr(sizes))" for sizes in
        ([0.05, 0.05], [0.0, 0.1], [0.05, 1.0], [-0.05, 0.1], [0.05], [0.05, 0.1, 0.2], [0.1, 0.05])
        iac_refused(criteria("sizes", sizes), ["sizes", repr(sizes), "(1)"])
    end
    @testset "s_star outside (0, 1]: $s_star" for s_star in (0.0, 1.5, -0.25)
        iac_refused(criteria("s_star", s_star), ["s_star", repr(s_star), "(1)"])
    end
    @testset "f_star not positive and finite: $f_star" for f_star in (0.0, -2.0, Inf, NaN)
        iac_refused(criteria("f_star", f_star), ["f_star", repr(f_star), "(1)"])
    end
    @testset "s_star = 1 lies in (0, 1] and is accepted" begin
        output = joinpath(mktempdir(), "input_authority")
        iac_generate(criteria("s_star", 1.0), output)
        @test TOML.parsefile(joinpath(output, IAC_A))["criteria"]["s_star"] == 1.0
    end

    row_t_ads = table6_operating(iac_inputs(IAC_DESIGN).design["case"]["P_L"]).t_ads
    @testset "snapshot departure of another input" begin
        design = iac_design(; snapshot! = (s::AbstractDict) -> (only(s["nominal"]["departures"])["input"] = "operating.P_I"; s))
        iac_refused(design, ["input", "operating.P_I"])
    end
    @testset "snapshot spec_value other than the row's t_ads" begin
        @test row_t_ads != 70.0
        design = iac_design(; snapshot! = (s::AbstractDict) -> (only(s["nominal"]["departures"])["spec_value"] = 70.0; s))
        iac_refused(design, ["spec_value", "70.0 s"])
    end
    @testset "launch case other than table6" begin
        iac_refused(iac_design(; launch! = (l::AbstractDict) -> (l["case"]["parameter_set"] = "base"; l)), ["parameter_set", "base"])
    end
    @testset "launch case at another P_L" begin
        iac_refused(iac_design(; launch! = (l::AbstractDict) -> (l["case"]["P_L"] = 10000.0; l)), ["P_L", "10000.0 Pa"])
    end

    @testset "a larger size that takes a pulse out of [decision_bounds]" begin
        # The crossing is computed from the launch box: the larger size 0.5 takes t_ads − 0.5 t_ads
        # below t_ads_min and P_I + 0.5 P_I above P_I_max.
        inputs = iac_inputs(IAC_DESIGN)
        t_ads = inputs.snapshot["nominal"]["t_ads_factor"] * row_t_ads
        P_I = table6_operating(inputs.design["case"]["P_L"]).P_I
        offsets = inputs.launch["decision_offsets"]
        size = 0.5
        @test t_ads - size * t_ads < t_ads + first(offsets["t_ads_offset"])
        @test P_I + size * P_I > P_I + last(offsets["P_I_offset"])
        design = criteria("sizes", [0.05, size])
        thrown = try
            iac_generate(design, joinpath(mktempdir(), "input_authority"))
            nothing
        catch caught
            caught
        end
        @test thrown isa ArgumentError
        @test thrown isa ArgumentError && occursin(r"(t_ads = \S+ s is below t_ads_min|P_I = \S+ Pa is above P_I_max)", thrown.msg)
    end
end
