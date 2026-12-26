# Tests SG1-SG3 of the steady-state gain check across controller max_dt (item 5 follow-up;
# docs/plans/mpc-official-runs.md, Sec. 3.5, amendment of 2026-12-26):
# tools/controller_step_configs.jl writes, from tools/controller_step_design.toml and the
# files it names, the N = 30 css_cycle configs at each controller step with first_dt fixed
# at phase B's value, and their launcher batch. Nothing is simulated; everything is
# written under mktempdir().
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: table6_operating
using Test
using TOML: TOML

@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(SC_REPOSITORY)
    const SC_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
    const SC_TOOL_PATH = joinpath(SC_REPOSITORY, "tools", "controller_step_configs.jl")
    const SC_INPUT = joinpath(SC_REPOSITORY, "tools", "controller_step_design.toml")
    const SC_COMMITTED = joinpath(SC_REPOSITORY, "experiments", "configs", "controller_step")
    const SC_CSS_SCRIPT = joinpath(SC_REPOSITORY, "experiments", "css_cycle.jl")
    const SC_SLOTS = ("centre", "t_ads_plus", "t_ads_minus", "P_I_plus", "P_I_minus")
end

"""
    sc(name::Symbol, args::Any...) -> Any

Call the function `name` of tools/controller_step_configs.jl, included in a sandbox module.
"""
sc(name::Symbol, args::Any...) = Base.invokelatest(sandbox_global(shared_sandbox(SC_TOOL_PATH), name), args...)

"""
    sc_files(directory::AbstractString) -> Dict{String, Vector{UInt8}}

Every file under `directory`, by path relative to it, with its bytes.
"""
sc_files(directory::AbstractString) =
    Dict(relpath(joinpath(path, name), directory) => read(joinpath(path, name)) for (path, _, names) in walkdir(directory) for name in names)

"""
    sc_generate(input::AbstractString) -> String

The tool's configs of the input file at `input`, written into a new temporary directory;
return it.
"""
function sc_generate(input::AbstractString)
    output = joinpath(mktempdir(), "controller_step")
    sc(:main, input, output)
    return output
end

"""
    sc_repository_toml(path::AbstractString) -> Dict{String, Any}

The parsed TOML file at `path`, relative to the repository unless absolute.
"""
sc_repository_toml(path::AbstractString) = TOML.parsefile(isabspath(path) ? path : joinpath(SC_REPOSITORY, path))

"""
    sc_copy(source::AbstractString, edit!::Function) -> String

A copy of the TOML file `source` (relative to the repository unless absolute) in a new
temporary directory, with `edit!` applied to its parsed contents; return its path.
"""
function sc_copy(source::AbstractString, edit!::Function)
    data = sc_repository_toml(source)
    edit!(data)
    path = joinpath(mktempdir(), basename(source))
    open(io -> TOML.print(io, data), path, "w")
    return path
end

"""
    sc_refusal(input::AbstractString) -> NamedTuple{(:message, :written)}

Run the tool on the input file `input` into an absent temporary directory, expecting a
refusal: the `ArgumentError` message ("" if none) and whether the output was made.
"""
function sc_refusal(input::AbstractString)
    output = joinpath(mktempdir(), "controller_step")
    message = try
        sc(:main, input, output)
        ""
    catch error
        error isa ArgumentError || rethrow()
        error.msg
    end
    return (; message, written = ispath(output))
end

"""
    sc_point() -> NamedTuple

The point of the committed design, read from the files it names, independently of the
tool: phase B's `[controller.numerics]`, the retune config, the Table 6 row, the nominal
factor and t_ads (s), and the first `[excitation]` amplitudes (s, Pa).
"""
function sc_point()
    design = TOML.parsefile(SC_INPUT)
    numerics = sc_repository_toml(design["controller_design"])["controller"]["numerics"]
    iso = sc_repository_toml(design["iso_purity_design"])
    retune = sc_repository_toml(iso["retune_config"])
    launch = sc_repository_toml(iso["design"])
    factor = sc_repository_toml(launch["case"]["nominal"])["nominal"]["t_ads_factor"]
    row = table6_operating(retune["case"]["P_L"])
    return (;
        design, numerics, retune, row, factor, t_nom = factor * row.t_ads,
        h_t = first(launch["excitation"]["amplitude_t_ads"]), h_P = first(launch["excitation"]["amplitude_P_I"]),
    )
end

@testset "SG1 (a): each step's configs carry phase B's ncells and first_dt, the step as max_dt, the retune's other tables and item 5's departures [plan Sec. 3.5, amendment 2026-12-26; user decision (2) 2026-12-26; tools/closed_loop_design_phase_b.toml]" begin
    p = sc_point()
    output = sc_generate(SC_INPUT)
    @test p.design["steps"] == [1.0, 0.5, 0.25, 0.125]
    @test length(readdir(output)) == 5 * length(p.design["steps"]) + 1
    for step in p.design["steps"]
        k = round(Int, 1 / step)
        configs = Dict(slot => TOML.parsefile(joinpath(output, "step_n30_dt$(k)_$slot.toml")) for slot in SC_SLOTS)
        for (slot, config) in configs
            @test Set(keys(config)) == Set(["seed", "case", "css", "execution", "numerics", "departures"])
            numerics = config["numerics"]
            @test numerics["first_dt"] === p.numerics["first_dt"]
            @test numerics["max_dt"] === step
            @test numerics["ncells"] === p.numerics["ncells"]
            @test numerics["keep_step_pattern"] === p.retune["numerics"]["keep_step_pattern"]
            @test numerics["nonlinear_tolerance"] === p.retune["numerics"]["nonlinear_tolerance"]
            @test Set(keys(numerics)) == Set(keys(p.retune["numerics"]))
            @test config["seed"] === p.retune["seed"]
            for table in ("case", "css", "execution")
                @test isequal(config[table], p.retune[table])
            end
        end
        @test configs["centre"]["departures"] == Dict("operating" => Dict("t_ads" => p.factor))
        @test configs["centre"]["departures"]["operating"]["t_ads"] === p.factor
        for (sign, s) in (("plus", 1), ("minus", -1))
            t_operating = configs["t_ads_$sign"]["departures"]["operating"]
            @test collect(keys(t_operating)) == ["t_ads"]
            @test t_operating["t_ads"] === (p.t_nom + s * p.h_t) / p.row.t_ads
            P_operating = configs["P_I_$sign"]["departures"]["operating"]
            @test Set(keys(P_operating)) == Set(["t_ads", "P_I"])
            @test P_operating["P_I"] === (p.row.P_I + s * p.h_P) / p.row.P_I
            @test P_operating["t_ads"] === p.factor
        end
    end
end

@testset "SG1 (b): at 1 s each generated config equals the committed item 5 config entry for entry [plan Sec. 3.5, amendment 2026-12-26, the reuse argument]" begin
    output = sc_generate(SC_INPUT)
    committed = Dict(
        "centre" => "controller_model/cm_newton_n30_dt1.toml",
        "t_ads_plus" => "iso_purity/item5/gain_n30_t_ads_plus.toml", "t_ads_minus" => "iso_purity/item5/gain_n30_t_ads_minus.toml",
        "P_I_plus" => "iso_purity/item5/gain_n30_P_I_plus.toml", "P_I_minus" => "iso_purity/item5/gain_n30_P_I_minus.toml",
    )
    for slot in SC_SLOTS
        generated = TOML.parsefile(joinpath(output, "step_n30_dt1_$slot.toml"))
        item5 = TOML.parsefile(joinpath(SC_REPOSITORY, "experiments", "configs", committed[slot]))
        # isequal on the parsed tables: bitwise for every floating-point entry.
        @test isequal(generated, item5)
    end
end

@testset "SG1 (c): batch.toml lists the 20 configs once each, css_cycle.jl, one replicate, concurrency from the design file, prepare, the retune's seed [experiments rule; launcher format of item 5's batch]" begin
    p = sc_point()
    output = sc_generate(SC_INPUT)
    batch = TOML.parsefile(joinpath(output, "batch.toml"))
    @test Set(keys(batch)) == Set(["prepare", "seed", "phases"])
    @test batch["prepare"] === true
    @test batch["seed"] === p.retune["seed"]
    phase = only(batch["phases"])
    @test phase["concurrency"] === p.design["batch"]["concurrency"]
    members = phase["members"]
    @test length(members) == 20
    configs = [m["config"] for m in members]
    @test allunique(configs)
    expected = Set("$(p.design["config_dir"])/$name" for name in readdir(output) if name != "batch.toml")
    @test Set(configs) == expected
    @test all(m -> m["script"] == "experiments/css_cycle.jl" && m["replicates"] === 1, members)
    # The concurrency is read from the design file, not typed in the tool.
    input = sc_copy(SC_INPUT, d -> d["batch"]["concurrency"] = 2)
    other = TOML.parsefile(joinpath(sc_generate(input), "batch.toml"))
    @test only(other["phases"])["concurrency"] === 2
end

@testset "SG1 (d): every generated config is accepted by css_cycle.jl's settings reader (no simulation) [experiments/css_cycle.jl]" begin
    output = sc_generate(SC_INPUT)
    settings = sandbox_global(shared_sandbox(SC_CSS_SCRIPT), :css_cycle_settings)
    for name in sort!(readdir(output))
        name == "batch.toml" && continue
        config = TOML.parsefile(joinpath(output, name))
        @test Base.invokelatest(settings, config) isa NamedTuple
    end
end

@testset "SG2: regeneration twice is byte-identical and equal to the committed experiments/configs/controller_step/ [precedent of PG2 and IP4 (b)]" begin
    first_output, second_output = sc_generate(SC_INPUT), sc_generate(SC_INPUT)
    @test sc_files(first_output) == sc_files(second_output)
    @test sc_files(first_output) == sc_files(SC_COMMITTED)
end

@testset "SG3: the tool's refusals, each before anything is written, naming the key, value and unit [plan Sec. 3.5, amendment 2026-12-26; experiments/closed_loop.jl controller_numerics; tools/closed_loop_configs.jl]" begin
    design = TOML.parsefile(SC_INPUT)
    # An existing output directory.
    existing = mktempdir()
    message = try
        sc(:main, SC_INPUT, existing)
        ""
    catch error
        error isa ArgumentError || rethrow()
        error.msg
    end
    @test occursin("exists", message)
    @test isempty(readdir(existing))

    phase_b = (edit!::Function) -> sc_copy(design["controller_design"], edit!)
    base_path = sc_repository_toml(design["controller_design"])["base"]
    with_base = (edit!::Function) -> phase_b(d -> d["base"] = sc_copy(base_path, edit!))
    cases = (
        # A step that is not 1/k s.
        (d -> d["steps"] = [1.0, 0.3], ["steps", "0.3 s"]),
        # A step given twice.
        (d -> d["steps"] = [1.0, 0.5, 0.5], ["steps", "0.5 s", "more than once"]),
        # A step the closed-loop harness refuses at phase B's first_dt and min_dt (first_dt > max_dt).
        (d -> d["steps"] = [1.0, 0.03125], ["steps", "0.03125 s", "first_dt"]),
        # Phase B's min_dt above its first_dt: check_whole_step_growth refuses it at every step.
        (d -> d["controller_design"] = phase_b(b -> b["controller"]["numerics"]["min_dt"] = 0.0625), ["min_dt", "0.0625 s"]),
        # Phase B's nonlinear_tolerance not the retune's.
        (d -> d["controller_design"] = phase_b(b -> b["controller"]["numerics"]["nonlinear_tolerance"] = 1.0e-7), ["nonlinear_tolerance", "1.0e-7", "1.0e-6"]),
        # A base [css] entry not the retune's.
        (d -> d["controller_design"] = with_base(b -> b["css"]["tol"] = 1.0e-8), ["css", "tol", "1.0e-8", "1.0e-9"]),
        # The base [css] keep_step_pattern not the retune's [numerics] one.
        (d -> d["controller_design"] = with_base(b -> b["css"]["keep_step_pattern"] = true), ["keep_step_pattern", "true", "false"]),
    )
    for (edit!, words) in cases
        (; message, written) = sc_refusal(sc_copy(SC_INPUT, edit!))
        for word in words
            @test occursin(word, message)
        end
        @test !written
    end
end
