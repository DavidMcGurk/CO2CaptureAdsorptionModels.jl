# Tests OM5-OM7 and OM9 of docs/plans/mpc-official-runs.md, Sec. 3.6: the pulse, held,
# reference and floor runs of experiments/omega_pulse.jl on its smoke config, and the
# per-cycle quantities of omega_cycles.csv on a synthetic ledger [omega derivation, OD-3,
# OD-4]; and tests IA3 (B) and IA11 of docs/plans/mpc-official-runs-tests.md (item 2,
# plan Sec. 6.2 B): the paired effects of experiments/input_authority_report.jl at a zero
# perturbation, and identical timing within a pair. Eight smoke runs share one sandbox,
# each a Newton start at N = 10 and three cycles: the committed pulse config (P), and
# copies of it as reference (R), held (H), floor of the reference (F), zero pulse (Z),
# reference at the design feed (D), D as an mpc_training config (M), and a P_I pulse (Q)
# whose delta is a tenth of the smoke's own nominal P_I. Every run writes under
# mktempdir() with RESULTS_ROOT. Expected values come from the plan's construction
# (bitwise identity of shared computations), the derivation's closed forms and the
# package's verified balance bound, never from the output under test itself.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))

if !@isdefined(OM_RUNS)
    const OM_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
    const OM_SCRIPT = joinpath(OM_REPOSITORY, "experiments", "omega_pulse.jl")
    const OM_TRAINING_SCRIPT = joinpath(OM_REPOSITORY, "experiments", "mpc_training.jl")
    # Item 2's report, whose pure paired-effects function IA3 (B) calls, and the reader
    # of run tables it uses.
    const OM_IA_REPORT = joinpath(OM_REPOSITORY, "experiments", "input_authority_report.jl")
    const OM_REPORT_INPUTS = joinpath(OM_REPOSITORY, "experiments", "common", "report_inputs.jl")
    const OM_SMOKE = joinpath(OM_REPOSITORY, "experiments", "configs", "omega_pulse_smoke.toml")
    # Rounding term of the balance bound, mol (plant-interface derivation Sec. 6, question
    # 2 (a); A2 plan Sec. 6, decision Q5), as PI18 and TD10 add it.
    const OM_B_FP = 1.0e-12
    # Newton-route outputs written identically by both scripts (OM7); css_timing.csv records time.
    const OM_CSS_FILES = ("css.csv", "css_performance.csv", "css_step_end_profiles.csv", "css_bed_end_flows.csv")
    const OM_OUTPUTS = (
        "cycles.csv", "points.csv", "decisions.csv", "measurements.csv", "feed.csv", "timing.csv", "states_index.csv",
        "omega_cycles.csv", "omega.toml", "mismatch.toml", "load_timing.toml", OM_CSS_FILES..., "css_timing.csv",
    )
    const OM_RUNS = Dict{String, Any}()
end

"""
    om_config(change::Function; base::AbstractString = OM_SMOKE) -> String

A copy of the config at `base` with this session's `julia_threads`, changed by
`change(parsed)`, written into a new temporary directory under the same file name.
"""
function om_config(change::Function; base::AbstractString = OM_SMOKE)
    parsed = TOML.parsefile(base)
    parsed["execution"]["julia_threads"] = Threads.nthreads()
    change(parsed)
    path = joinpath(mktempdir(), basename(base))
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    om_main(script::AbstractString, config::AbstractString) -> NamedTuple

`main(config)` of `script` in its shared sandbox with `RESULTS_ROOT` a new temporary
directory: `(; directory, root, config)`.
"""
function om_main(script::AbstractString, config::AbstractString)
    root = mktempdir()
    directory = withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(shared_sandbox(script), :main), config)
    end
    return (; directory, root, config)
end

"""
    om_design_feed(parsed::AbstractDict) -> Nothing

Set `[feed_node]` of a parsed config to the design feed of its own case: y_feed of the
parameters and flow factor 1.
"""
function om_design_feed(parsed::AbstractDict)
    p = call_sandbox(shared_sandbox(OM_SCRIPT), :omega_settings, parsed).p
    parsed["feed_node"] = Dict{String, Any}("y_feed" => p.operating.y_feed, "flow_factor" => 1.0)
    return nothing
end

"""
    om_run(name::AbstractString) -> NamedTuple

The shared smoke run `name` (P, R, H, F, Z, D, M, Q of the file header), run on first use;
P also records the repository's files before and after it.
"""
function om_run(name::AbstractString)
    haskey(OM_RUNS, name) && return OM_RUNS[name]
    reference = (parsed::AbstractDict) -> (parsed["omega"] = Dict{String, Any}("kind" => "reference", "nonlinear_tolerance" => parsed["omega"]["nonlinear_tolerance"]))
    run = if name == "P"
        before = smoke_repository_files(OM_REPOSITORY)
        config = om_config(parsed::AbstractDict -> nothing)
        merge(om_main(OM_SCRIPT, config), (; before, after = smoke_repository_files(OM_REPOSITORY)))
    elseif name == "R"
        om_main(OM_SCRIPT, om_config(reference))
    elseif name == "H"
        om_main(OM_SCRIPT, om_config(parsed::AbstractDict -> (parsed["omega"]["kind"] = "held")))
    elseif name == "F"
        om_main(OM_SCRIPT, om_config(parsed::AbstractDict -> (reference(parsed); parsed["omega"]["nonlinear_tolerance"] = 1.0e-8)))
    elseif name == "Z"
        om_main(OM_SCRIPT, om_config(parsed::AbstractDict -> (parsed["omega"]["delta"] = 0.0)))
    elseif name == "D"
        om_main(OM_SCRIPT, om_config(parsed::AbstractDict -> (reference(parsed); om_design_feed(parsed))))
    elseif name == "M"
        d = TOML.parsefile(om_run("D").config)
        delete!(d, "feed_node")
        delete!(d, "omega")
        path = joinpath(mktempdir(), "mpc_training_design_feed.toml")
        open(io -> TOML.print(io, d), path, "w")
        om_main(OM_TRAINING_SCRIPT, path)
    elseif name == "Q"
        # A P_I pulse of a tenth of the config's own nominal P_I (a test input), inside the
        # smoke's [decision_bounds].
        P_I_nominal = call_sandbox(shared_sandbox(OM_SCRIPT), :omega_settings, TOML.parsefile(OM_SMOKE)).nominal.P_I
        om_main(OM_SCRIPT, om_config(parsed::AbstractDict -> (parsed["omega"]["lever"] = "P_I"; parsed["omega"]["delta"] = 0.1 * P_I_nominal)))
    else
        throw(ArgumentError("no shared run $(repr(name))"))
    end
    OM_RUNS[name] = run
    return run
end

"""
    om_table(directory::AbstractString, file::AbstractString) -> NamedTuple

The CSV `file` of a run directory: `(; header, rows)`, each row a vector of its fields as text.
"""
function om_table(directory::AbstractString, file::AbstractString)
    lines = filter(!isempty, readlines(joinpath(directory, file)))
    return (; header = split(first(lines), ','), rows = [split(line, ',') for line in lines[2:end]])
end

"""
    om_rows(directory::AbstractString, file::AbstractString, cycles::AbstractVector{<:Integer}) -> Vector{String}

The lines of the CSV `file` whose first field, the cycle, is in `cycles`.
"""
om_rows(directory::AbstractString, file::AbstractString, cycles::AbstractVector{<:Integer}) =
    [line for line in readlines(joinpath(directory, file))[2:end] if !isempty(line) && parse(Int, first(split(line, ','))) in cycles]

"""
    om_column(directory::AbstractString, file::AbstractString, name::AbstractString) -> Vector{String}

The column `name` of the CSV `file` of a run directory, as text.
"""
function om_column(directory::AbstractString, file::AbstractString, name::AbstractString)
    table = om_table(directory, file)
    j = findfirst(==(name), table.header)
    j === nothing && throw(ArgumentError("$file has no column $name"))
    return [row[j] for row in table.rows]
end

"""
    om_state(directory::AbstractString, cycle::Integer, label::AbstractString, ncells::Integer) -> PlantState

The saved state of `cycle` at the point `label` (states_index.csv, `read_state`).
"""
function om_state(directory::AbstractString, cycle::Integer, label::AbstractString, ncells::Integer)
    index = om_table(directory, "states_index.csv")
    h = index.header
    row = only(r for r in index.rows if r[findfirst(==("cycle"), h)] == string(cycle) && r[findfirst(==("label"), h)] == label)
    return read_state(joinpath(directory, row[findfirst(==("file"), h)]), parse(Int, row[findfirst(==("record"), h)]), ncells)
end

"""
    om_record(state::PlantState) -> Vector{Float64}

The values of a state as `write_states` stores them, for a bitwise comparison with `isequal`.
"""
om_record(state::PlantState) = CO2CaptureAdsorptionModels.state_record(state)

"""
    om_warmup(directory::AbstractString) -> Int

`warmup_cycles` of a run directory's config.
"""
om_warmup(directory::AbstractString) = TOML.parsefile(joinpath(directory, "config.toml"))["run"]["warmup_cycles"]

const OM_NCELLS = TOML.parsefile(OM_SMOKE)["numerics"]["ncells"]

@testset "OM9 (a): the smoke config runs end to end: every output, three cycles with the first flagged, the pulse in cycle 1 only, nothing in the repository [plan Sec. 3.6; smoke conventions]" begin
    run = om_run("P")
    @test realpath(dirname(run.directory)) == realpath(run.root)
    @test read(joinpath(run.directory, "config.toml")) == read(run.config)
    @test haskey(TOML.parsefile(joinpath(run.directory, "provenance.toml")), "end_time")
    @test run.before == run.after
    @testset "output $file" for file in OM_OUTPUTS
        @test isfile(joinpath(run.directory, file))
    end
    @testset "$file: finite numbers" for file in filter(endswith(".csv"), readdir(run.directory))
        fields = reduce(vcat, om_table(run.directory, file).rows; init = SubString{String}[])
        numbers = filter(!isnothing, tryparse.(Float64, fields))
        @test !isempty(numbers) && all(isfinite, numbers)
    end
    config = TOML.parsefile(run.config)
    W, cycles = config["run"]["warmup_cycles"], config["run"]["cycles"]
    @test om_column(run.directory, "cycles.csv", "warmup") == string.((1:cycles) .<= W)
    @test om_column(run.directory, "omega_cycles.csv", "k") == string.((1:cycles) .- W)
    settings = call_sandbox(shared_sandbox(OM_SCRIPT), :omega_settings, config)
    t_ads = parse.(Float64, om_column(run.directory, "cycles.csv", "t_ads_committed_s"))
    expected = [k == 1 ? settings.p.operating.t_ads + config["omega"]["delta"] : settings.p.operating.t_ads for k in (1:cycles) .- W]
    @test t_ads == expected
    @test parse.(Float64, om_column(run.directory, "cycles.csv", "P_I_committed_Pa")) == fill(settings.p.operating.P_I, cycles)
    record = TOML.parsefile(joinpath(run.directory, "omega.toml"))
    @test record["kind"] == "pulse" && record["lever"] == "t_ads" && record["delta"] == config["omega"]["delta"]
    @test record["K"] == cycles - W && record["warmup_cycles"] == W && record["floor"] == false
    @test record["y_feed"] == config["feed_node"]["y_feed"]
    @test record["v_feed_m_s"] == config["feed_node"]["flow_factor"] * settings.p.operating.v_feed
    @test record["newton_converged"] == true
    # The plant is fed at the node in every segment.
    @test all(==(string(config["feed_node"]["y_feed"])), om_column(run.directory, "cycles.csv", "y_feed_min"))
    @test all(==(string(config["feed_node"]["y_feed"])), om_column(run.directory, "cycles.csv", "y_feed_max"))
    # A cycle-start state for every cycle, and the last cycle's end.
    labels = Set((r[1], r[3]) for r in om_table(run.directory, "states_index.csv").rows)
    @test labels == Set([[(string(c), "cycle_start") for c in 1:cycles]; (string(cycles), "cycle_end")])
end

@testset "OM9 (b): configs the runs cannot honour are refused, naming the entry, before a run directory is made [plan Sec. 3.6; smoke conventions]" begin
    sandbox = shared_sandbox(OM_SCRIPT)
    for (case, change, word) in (
            ("route initial_bed", p::AbstractDict -> (p["initial"] = Dict{String, Any}("route" => "initial_bed"); delete!(p, "css")), "route"),
            ("a [layout] table", p::AbstractDict -> (p["layout"] = Dict{String, Any}("mode" => "interface")), "layout"),
            ("an excited policy", p::AbstractDict -> (p["excitation"] = TOML.parsefile(joinpath(OM_REPOSITORY, "experiments", "configs", "mpc_training_smoke.toml"))["excitation"]), "excitation"),
            ("kind unknown", p::AbstractDict -> (p["omega"]["kind"] = "step"), "kind"),
            ("lever missing", p::AbstractDict -> delete!(p["omega"], "lever"), "lever"),
            ("lever unknown", p::AbstractDict -> (p["omega"]["lever"] = "P_L"), "lever"),
            ("delta for a reference", p::AbstractDict -> (p["omega"]["kind"] = "reference"), "delta"),
            ("delta beyond t_ads_max", p::AbstractDict -> (p["omega"]["delta"] = 100.0), "t_ads"),
            ("an unknown [omega] entry", p::AbstractDict -> (p["omega"]["size"] = 1.0), "size"),
            ("no [feed_node]", p::AbstractDict -> delete!(p, "feed_node"), "feed_node"),
            ("tolerance not positive", p::AbstractDict -> (p["omega"]["nonlinear_tolerance"] = 0.0), "nonlinear_tolerance"),
        )
        @testset "$case" begin
            config = om_config(change)
            root = mktempdir()
            caught = try
                withenv("RESULTS_ROOT" => root) do
                    Base.invokelatest(sandbox_global(sandbox, :main), config)
                end
                nothing
            catch e
                e
            end
            @test caught isa ArgumentError
            @test caught isa ArgumentError && occursin(word, caught.msg)
            @test isempty(readdir(root))
        end
    end
end

@testset "omega_cycles.csv: O and the stream form N on a synthetic ledger equal the closed forms [omega derivation, OD-3, OD-4]" begin
    sandbox = shared_sandbox(OM_SCRIPT)
    # Distinct powers of two in every (component, device, step) slot: every sum is exact.
    n = zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS))
    for i in 1:2, d in eachindex(PLANT_DEVICES), s in eachindex(CYCLE_STEPS)
        n[i, d, s] = 2.0^(-(12 * (i - 1) + 4 * (d - 1) + s))
    end
    ledger = Ledger(n, zeros(4), ones(4))
    slot = (i::Integer, device::Symbol, step::Symbol) -> n[i, device_index(device), step_index(step)]
    for i in 1:2
        expected = slot(i, FEED_DEVICE, :bd) + slot(i, FEED_DEVICE, :evac) - slot(i, PRODUCT_DEVICE, :press) -
            slot(i, PRODUCT_DEVICE, :evac) - slot(i, EXTRACT_DEVICE, :press) - slot(i, EXTRACT_DEVICE, :ads) -
            slot(i, EXTRACT_DEVICE, :bd)
        @test call_sandbox(sandbox, :left_out_moles, ledger, i) === expected
    end
    p = call_sandbox(sandbox, :omega_settings, TOML.parsefile(OM_SMOKE)).p
    outcome = cycle_outcome(ledger, p)
    N = slot(1, FEED_DEVICE, :press) + slot(1, FEED_DEVICE, :ads) - slot(1, EXTRACT_DEVICE, :evac) -
        slot(1, PRODUCT_DEVICE, :ads) - slot(1, PRODUCT_DEVICE, :bd)
    @test call_sandbox(sandbox, :stream_change, outcome) === N
    # The identity of OD-4 with every pair in the ledger: N = ΔN_bed + ρ − O.
    start = (; gas = (0.0, 0.0), adsorbed = (0.0, 0.0))
    stop = (; gas = (2.0^-30, 0.0), adsorbed = (2.0^-31, 0.0))
    rho = balance_residual(ledger, start, stop)[1]
    @test N == (2.0^-30 + 2.0^-31) + rho - call_sandbox(sandbox, :left_out_moles, ledger, 1)
end

@testset "OM5: a zero perturbation gives bitwise-zero differences of every cycle's stream totals against the reference [plan Sec. 3.6, construction]" begin
    z, r = om_run("Z"), om_run("R")
    @test TOML.parsefile(joinpath(z.directory, "omega.toml"))["kind"] == "pulse"
    for column in filter(c -> startswith(c, "n_"), om_table(r.directory, "cycles.csv").header)
        @test parse.(Float64, om_column(z.directory, "cycles.csv", column)) .- parse.(Float64, om_column(r.directory, "cycles.csv", column)) ==
            zeros(length(om_column(r.directory, "cycles.csv", column)))
    end
    for column in ("n_fed_CO2_mol", "n_evac_CO2_mol", "n_raff_CO2_mol", "n_bd_CO2_mol", "N_stream_CO2_mol")
        @test parse.(Float64, om_column(z.directory, "omega_cycles.csv", column)) .- parse.(Float64, om_column(r.directory, "omega_cycles.csv", column)) ==
            zeros(length(om_column(r.directory, "omega_cycles.csv", column)))
    end
end

@testset "OM6 (a): two members of one node share the Newton start and the warm-up cycles bitwise [plan Sec. 3.6; CL16 precedent; OA9]" begin
    p, r = om_run("P"), om_run("R")
    W = om_warmup(r.directory)
    @testset "$file" for file in OM_CSS_FILES
        @test read(joinpath(p.directory, file)) == read(joinpath(r.directory, file))
    end
    @testset "$file warm-up rows" for file in ("cycles.csv", "points.csv", "omega_cycles.csv", "decisions.csv")
        @test !isempty(om_rows(r.directory, file, 1:W))
        @test om_rows(p.directory, file, 1:W) == om_rows(r.directory, file, 1:W)
    end
    @test isequal(om_record(om_state(p.directory, W + 1, "cycle_start", OM_NCELLS)), om_record(om_state(r.directory, W + 1, "cycle_start", OM_NCELLS)))
    hashes = [TOML.parsefile(joinpath(run.directory, "omega.toml")) for run in (p, r)]
    @test hashes[1]["newton_start_state_sha256"] == hashes[2]["newton_start_state_sha256"]
    @test hashes[1]["cycle1_start_state_sha256"] == hashes[2]["cycle1_start_state_sha256"]
end

@testset "OM6 (b): a floor member's state before cycle 1 equals the reference's bitwise, and its cycles 1 to K run at the floor tolerance [plan Sec. 3.6; D016 construction]" begin
    f, r = om_run("F"), om_run("R")
    W = om_warmup(r.directory)
    @test isequal(om_record(om_state(f.directory, W + 1, "cycle_start", OM_NCELLS)), om_record(om_state(r.directory, W + 1, "cycle_start", OM_NCELLS)))
    record = TOML.parsefile(joinpath(f.directory, "omega.toml"))
    @test record["floor"] == true
    @test record["cycle1_start_state_sha256"] == TOML.parsefile(joinpath(r.directory, "omega.toml"))["cycle1_start_state_sha256"]
    @test om_rows(f.directory, "cycles.csv", 1:W) == om_rows(r.directory, "cycles.csv", 1:W)
    config = TOML.parsefile(f.config)
    tolerances = parse.(Float64, om_column(f.directory, "omega_cycles.csv", "nonlinear_tolerance"))
    k = parse.(Int, om_column(f.directory, "omega_cycles.csv", "k"))
    @test tolerances == [j <= 0 ? config["numerics"]["nonlinear_tolerance"] : config["omega"]["nonlinear_tolerance"] for j in k]
    # The switch reaches the solver: the bound scales with the tolerance, and cycle 1 differs.
    @test om_rows(f.directory, "cycles.csv", [W + 1]) != om_rows(r.directory, "cycles.csv", [W + 1])
end

@testset "OM6 (c): held and pulse runs have the same cycle 1 bitwise, and differ from cycle 2 on [plan Sec. 3.6; derivation Sec. 9.2, OA9]" begin
    h, p = om_run("H"), om_run("P")
    W = om_warmup(p.directory)
    @testset "$file" for file in ("cycles.csv", "points.csv", "omega_cycles.csv", "decisions.csv")
        @test om_rows(h.directory, file, 1:(W + 1)) == om_rows(p.directory, file, 1:(W + 1))
    end
    @test om_column(h.directory, "cycles.csv", "t_ads_committed_s")[W + 2] != om_column(p.directory, "cycles.csv", "t_ads_committed_s")[W + 2]
    @test om_column(h.directory, "omega_cycles.csv", "changed") == string.((1:length(om_column(h.directory, "omega_cycles.csv", "k"))) .> W)
end

@testset "OM6 (d): every cycle of every smoke run closes the balance within INV-6 and meets C4 with the decided margin [plant-interface derivation, INV-6; omega derivation, OD-4, OD-5, open question 5 (a)]" begin
    @testset "run $name" for name in ("P", "R", "H", "F", "Z", "D")
        d = om_run(name).directory
        number = (file::AbstractString, column::AbstractString) -> parse.(Float64, om_column(d, file, column))
        bound = number("cycles.csv", "bound_mol")
        @test bound == number("omega_cycles.csv", "bound_mol")
        for component in ("CO2", "N2")
            @test all(abs.(number("cycles.csv", "residual_$(component)_mol")) .<= bound .+ OM_B_FP)
        end
        n_fed, beta = number("omega_cycles.csv", "n_fed_CO2_mol"), number("cycles.csv", "beta")
        beta_inventory = number("omega_cycles.csv", "dN_bed_CO2_mol") ./ n_fed
        @test all(abs.(beta .- beta_inventory) .<= (bound .+ OM_B_FP .+ abs.(number("omega_cycles.csv", "O_CO2_mol"))) ./ n_fed)
    end
end

@testset "OM7: omega_pulse.jl's Newton start at the design feed is mpc_training.jl's: the same css outputs and a bitwise-equal start state [plan Sec. 3.6; experiments/mpc_training.jl]" begin
    d, m = om_run("D"), om_run("M")
    @testset "$file" for file in OM_CSS_FILES
        @test read(joinpath(d.directory, file)) == read(joinpath(m.directory, file))
    end
    timing = (directory::AbstractString) -> [om_column(directory, "css_timing.csv", c) for c in ("index", "ministeps", "report_steps")]
    @test timing(d.directory) == timing(m.directory)
    @test isequal(om_record(om_state(d.directory, 1, "cycle_start", OM_NCELLS)), om_record(om_state(m.directory, 1, "cycle_start", OM_NCELLS)))
    # The cycles are the same code too: the nominal runs' cycle rows are equal.
    @test read(joinpath(d.directory, "cycles.csv")) == read(joinpath(m.directory, "cycles.csv"))
end

"""
    om_numbers(directory::AbstractString, file::AbstractString, name::AbstractString) -> Vector{Float64}

The column `name` of the CSV `file` of a run directory, parsed as numbers.
"""
om_numbers(directory::AbstractString, file::AbstractString, name::AbstractString) = parse.(Float64, om_column(directory, file, name))

"""
    om_points(directory::AbstractString, cycles::AbstractVector{<:Integer}; step::Union{Nothing, AbstractString} = nothing) -> Vector{NTuple{4, String}}

The (cycle, step, elapsed_s, label) of the points of `cycles` in points.csv, in order;
only those in `step` if it is given.
"""
function om_points(directory::AbstractString, cycles::AbstractVector{<:Integer}; step::Union{Nothing, AbstractString} = nothing)
    table = om_table(directory, "points.csv")
    j = (name::AbstractString) -> findfirst(==(name), table.header)
    rows = [
        (String(r[j("cycle")]), String(r[j("step")]), String(r[j("elapsed_s")]), String(r[j("label")]))
            for r in table.rows if parse(Int, r[j("cycle")]) in cycles
    ]
    return step === nothing ? rows : filter(r -> r[2] == step, rows)
end

"""
    om_cycle_values(directory::AbstractString, file::AbstractString, name::AbstractString, cycles::AbstractVector{<:Integer}) -> Vector{String}

The column `name` of the per-cycle CSV `file` (first column the cycle) at `cycles`, as text.
"""
function om_cycle_values(directory::AbstractString, file::AbstractString, name::AbstractString, cycles::AbstractVector{<:Integer})
    table = om_table(directory, file)
    j = findfirst(==(name), table.header)
    j === nothing && throw(ArgumentError("$file has no column $name"))
    return [String(r[j]) for r in table.rows if parse(Int, first(r)) in cycles]
end

const OM_REALISED = ("t_press_realised_s", "t_ads_realised_s", "t_bd_realised_s", "t_evac_realised_s")
const OM_DURATIONS = ("duration_press_s", "duration_ads_s", "duration_bd_s", "duration_evac_s")

@testset "IA3 (B): a zero perturbation gives bitwise-zero paired effects at every k: dPu, dRe, dbeta, dE_T, dproductivity [plan Sec. 6.2 B; construction; OM5]" begin
    z, r = om_run("Z"), om_run("R")
    rows_z = call_sandbox(shared_sandbox(OM_REPORT_INPUTS), :read_table, joinpath(z.directory, "cycles.csv"))
    rows_r = call_sandbox(shared_sandbox(OM_REPORT_INPUTS), :read_table, joinpath(r.directory, "cycles.csv"))
    p = call_sandbox(shared_sandbox(OM_SCRIPT), :omega_settings, TOML.parsefile(z.config)).p
    W = om_warmup(r.directory)
    effects = call_sandbox(shared_sandbox(OM_IA_REPORT), :paired_effects, rows_z, rows_r, p, p, W)
    K = TOML.parsefile(joinpath(r.directory, "omega.toml"))["K"]
    @test [e.k for e in effects] == collect(1:K)
    @testset "k = $(e.k)" for e in effects
        @test e.dPu === 0.0
        @test e.dRe === 0.0
        @test e.dbeta === 0.0
        @test e.dE_T === 0.0
        @test e.dproductivity === 0.0
    end
end

@testset "IA11: identical timing within a pair: the t_ads pair (P, R) from k = 2 and in cycle 1 outside adsorption, the P_I pair (Q, R) in every cycle [plan Sec. 6.2 B; timing.jl next_decision_time, resolve_stop]" begin
    p, q, r = om_run("P"), om_run("Q"), om_run("R")
    W = om_warmup(r.directory)
    config_p, config_q = TOML.parsefile(p.config), TOML.parsefile(q.config)
    cycles = config_p["run"]["cycles"]
    later, first_changed, every = (W + 2):cycles, [W + 1], 1:cycles
    @test !isempty(later)

    @testset "t_ads pair, k >= 2" begin
        for name in (OM_REALISED..., OM_DURATIONS..., "t_ads_committed_s", "P_I_committed_Pa")
            @test om_cycle_values(p.directory, "cycles.csv", name, later) == om_cycle_values(r.directory, "cycles.csv", name, later)
        end
        @test om_points(p.directory, later) == om_points(r.directory, later)
        @test om_cycle_values(p.directory, "timing.csv", "segments", later) == om_cycle_values(r.directory, "timing.csv", "segments", later)
    end

    @testset "t_ads pair, k = 1" begin
        for name in ("t_press_realised_s", "t_bd_realised_s", "t_evac_realised_s")
            @test om_cycle_values(p.directory, "cycles.csv", name, first_changed) == om_cycle_values(r.directory, "cycles.csv", name, first_changed)
        end
        @test om_points(p.directory, first_changed; step = "press") == om_points(r.directory, first_changed; step = "press")
        @test !isempty(om_points(r.directory, first_changed; step = "press"))
        # The committed stop, base t_ads + delta read from the config, is not merged.
        settings = call_sandbox(shared_sandbox(OM_SCRIPT), :omega_settings, config_p)
        @test om_cycle_values(p.directory, "cycles.csv", "merged", first_changed) == ["false"]
        @test parse.(Float64, om_cycle_values(p.directory, "cycles.csv", "t_ads_realised_s", first_changed)) ==
            [settings.p.operating.t_ads + config_p["omega"]["delta"]]
    end

    @testset "P_I pair, every cycle" begin
        @test TOML.parsefile(joinpath(q.directory, "omega.toml"))["lever"] == "P_I"
        for name in (OM_REALISED..., OM_DURATIONS..., "t_ads_committed_s", "t_run_start_s", "t_run_end_s")
            @test om_cycle_values(q.directory, "cycles.csv", name, every) == om_cycle_values(r.directory, "cycles.csv", name, every)
        end
        @test om_points(q.directory, every) == om_points(r.directory, every)
        @test om_column(q.directory, "points.csv", "t_run_s") == om_column(r.directory, "points.csv", "t_run_s")
        @test om_cycle_values(q.directory, "timing.csv", "segments", every) == om_cycle_values(r.directory, "timing.csv", "segments", every)
        P_I_q = parse.(Float64, om_cycle_values(q.directory, "cycles.csv", "P_I_committed_Pa", every))
        P_I_r = parse.(Float64, om_cycle_values(r.directory, "cycles.csv", "P_I_committed_Pa", every))
        delta = config_q["omega"]["delta"]
        @test delta != 0
        @test P_I_q == [c == W + 1 ? P_I_r[c] + delta : P_I_r[c] for c in every]
    end
end
