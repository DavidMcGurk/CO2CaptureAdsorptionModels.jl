# Test OM8 of docs/plans/mpc-official-runs.md (Secs. 3.6, 4; questions 2 (a), 3 (a)):
# tools/omega_configs.jl writes the item 6 configs of experiments/omega_pulse.jl, the node list,
# the array manifests C1, C2b and C2b_d (Option D, plan Sec. 3.6 amended 2026-12-20) and their
# projections from tools/omega_design.toml and the launch design. Nothing is simulated; everything is written under mktempdir(), and the
# results root is a temporary one holding a runs.csv (and, for the measured basis, a run
# directory) built by the test. Expected nodes, sizes and numerics are read from the design
# files here, never from the tool's output; the committed files are checked against a fresh
# generation (PG2 precedent).
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(OC_REPOSITORY)
    const OC_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
    const OC_DESIGN = joinpath(OC_REPOSITORY, "tools", "omega_design.toml")
    const OC_COMMITTED = joinpath(OC_REPOSITORY, "experiments", "configs", "omega")
    const OC_RUNS_COLUMNS = ["stem", "machine", "complete", "maxrss_bytes", "newton_s", "startup_s", "cycle_wall_mean_s"]
    const OC_MIB = 2^20
end

"""
    oc_tool() -> Module

The shared module with tools/omega_configs.jl included.
"""
oc_tool() = shared_sandbox(joinpath(OC_REPOSITORY, "tools", "omega_configs.jl"))

"""
    oc_generate(output::AbstractString, results::AbstractString; design::AbstractString = OC_DESIGN) -> Vector{String}

The tool's `main(design, output; results)`.
"""
oc_generate(output::AbstractString, results::AbstractString; design::AbstractString = OC_DESIGN) =
    Base.invokelatest(sandbox_global(oc_tool(), :main), design, output; results)

"""
    oc_files(directory::AbstractString) -> Dict{String, Vector{UInt8}}

Every file under `directory`, by its path relative to it, with its bytes.
"""
function oc_files(directory::AbstractString)
    files = Dict{String, Vector{UInt8}}()
    for (path, _, names) in walkdir(directory), name in names
        files[relpath(joinpath(path, name), directory)] = read(joinpath(path, name))
    end
    return files
end

"""
    oc_flat(table::AbstractDict; prefix::AbstractString = "") -> Dict{String, Any}

A parsed TOML table with its nested tables flattened into dotted keys, as `[departures]`
writes them (`operating.t_ads`).
"""
function oc_flat(table::AbstractDict; prefix::AbstractString = "")
    flat = Dict{String, Any}()
    for (key, value) in table
        name = isempty(prefix) ? key : prefix * "." * key
        value isa AbstractDict ? merge!(flat, oc_flat(value; prefix = name)) : (flat[name] = value)
    end
    return flat
end

"""
    oc_root(rows::AbstractVector{<:AbstractDict}; report::AbstractString) -> String

A temporary results root with the report directory `report` holding a runs.csv of `rows`
(each a Dict of `OC_RUNS_COLUMNS` to text).
"""
function oc_root(rows::AbstractVector{<:AbstractDict}; report::AbstractString)
    root = mktempdir()
    directory = mkpath(joinpath(root, report))
    lines = [join(OC_RUNS_COLUMNS, ','); [join((get(row, c, "") for c in OC_RUNS_COLUMNS), ',') for row in rows]]
    write(joinpath(directory, "runs.csv"), join(lines, '\n') * "\n")
    return root
end

"""
    oc_synthetic_rows() -> Vector{Dict{String, String}}

A runs.csv of dyadic values: stem a with Mac newton 64 s and cycle 2 s and cluster 128 s
and 6 s (ratios 2 and 3); stem b with Mac 32 s and 4 s and cluster 96 s and 8 s (3 and
2); stem c, a restart, with no newton_s; an incomplete stem d whose values are larger
than any other. Mac start-ups 256 and 512 s; Mac peaks 1 GiB and 3 GiB, cluster peaks
2 GiB and 2.5 GiB.
"""
function oc_synthetic_rows()
    row = (stem::AbstractString, machine::AbstractString, complete::AbstractString, maxrss::Integer, newton::AbstractString, startup::Real, cycle::Real) ->
    Dict(
        "stem" => stem, "machine" => machine, "complete" => complete, "maxrss_bytes" => string(maxrss), "newton_s" => newton,
        "startup_s" => string(startup), "cycle_wall_mean_s" => string(cycle)
    )
    return [
        row("a", "mac", "true", 2^30, "64.0", 256.0, 2.0), row("a", "cluster", "true", 2 * 2^30, "128.0", 512.0, 6.0),
        row("b", "mac", "true", 3 * 2^30, "32.0", 512.0, 4.0), row("b", "cluster", "true", 5 * 2^29, "96.0", 300.0, 8.0),
        row("c", "mac", "true", 2^29, "", 8.0, 1.0), row("c", "cluster", "true", 2^29, "", 16.0, 2.5),
        row("d", "mac", "false", 2^40, "1.0", 1.0e6, 1.0e3), row("d", "cluster", "false", 2^40, "1000.0", 1.0e6, 1.0e6),
    ]
end

"""
    oc_design(change::Function) -> String

A copy of tools/omega_design.toml in a new temporary directory, changed by `change(parsed)`,
with `launch` as an absolute path.
"""
function oc_design(change::Function)
    parsed = TOML.parsefile(OC_DESIGN)
    parsed["launch"] = joinpath(OC_REPOSITORY, parsed["launch"])
    change(parsed)
    path = joinpath(mktempdir(), "omega_design.toml")
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

const OC_LAUNCH = TOML.parsefile(joinpath(OC_REPOSITORY, TOML.parsefile(OC_DESIGN)["launch"]))
# The design with no measurement run named: the provisional basis, for the tests on
# synthetic results roots (the committed design names the Mac measurement runs).
const OC_PROVISIONAL = oc_design(parsed::AbstractDict -> (parsed["measurement"] = Dict{String, Any}("c1" => "", "c2b" => "")))
const OC_REPORT = TOML.parsefile(OC_DESIGN)["cluster"]["ratio_report"]

"""
    oc_expected_nodes() -> Vector{Tuple{Float64, Float64}}

The item 6 nodes (y_feed, flow factor) of question 2 (a), from the launch design read here:
the six table loads, then per off-relation load of the design file the pair (y − m σ_y,
f + m σ_f) and (y + m σ_y, f − m σ_f), with (y, f) the load relation by linear interpolation
between the table's neighbouring loads.
"""
function oc_expected_nodes()
    feed = OC_LAUNCH["feed"]
    loads, ys, fs = Float64.(feed["load_table"]), Float64.(feed["y_table"]), Float64.(feed["flow_table"])
    m = feed["margin_sigmas"]
    nodes = [(ys[i], fs[i]) for i in eachindex(loads)]
    for load in TOML.parsefile(OC_DESIGN)["omega"]["off_relation_loads"]
        j = something(findfirst(==(load), loads), 0)
        y, f = if j > 0
            ys[j], fs[j]
        else
            i = searchsortedlast(loads, load)
            w = (load - loads[i]) / (loads[i + 1] - loads[i])
            ys[i] + w * (ys[i + 1] - ys[i]), fs[i] + w * (fs[i + 1] - fs[i])
        end
        push!(nodes, (y - m * feed["sigma_y"], f + m * feed["sigma_f"]), (y + m * feed["sigma_y"], f - m * feed["sigma_f"]))
    end
    return nodes
end

"""
    oc_committed_root() -> String

A results root whose runs.csv holds the source rows the committed projection.toml records,
and, for each array whose basis is a measurement run, that run rebuilt from the values
projection.toml records: its config (the committed measurement config), its load times, one
row each of its Newton and cycle wall times, and its peak memory.
"""
function oc_committed_root()
    projection = TOML.parsefile(joinpath(OC_COMMITTED, "projection.toml"))
    root = oc_root([Dict{String, String}(row) for row in projection["ratio"]["source_rows"]]; report = projection["ratio"]["report"])
    for array in ("c1", "c2b")
        p = projection[array]
        p["basis"] == "measured" || continue
        directory = mkpath(joinpath(root, p["basis_source"]))
        cp(joinpath(OC_COMMITTED, relpath(p["measurement_config"], "experiments/configs/omega")), joinpath(directory, "config.toml"))
        open(io -> TOML.print(io, Dict("maxrss_bytes" => p["peak_maxrss_bytes"], "end_time" => "recorded")), joinpath(directory, "provenance.toml"), "w")
        open(io -> TOML.print(io, Dict("script_start" => p["script_start"], "loaded" => p["loaded"], "built" => p["built"])), joinpath(directory, "load_timing.toml"), "w")
        write(joinpath(directory, "css_timing.csv"), "index,wall_s\n0,$(repr(p["newton_s"]))\n")
        write(joinpath(directory, "timing.csv"), "cycle,wall_s\n1,$(repr(p["cycles_s"]))\n")
    end
    return root
end

"""
    oc_members(output::AbstractString, manifest::AbstractString) -> Vector{Dict{String, Any}}

The parsed configs of the members of the manifest `cluster/<manifest>` of the generated
directory `output`, in order, each read from `output` by its repository path.
"""
function oc_members(output::AbstractString, manifest::AbstractString)
    parsed = TOML.parsefile(joinpath(output, "cluster", manifest))
    return [TOML.parsefile(joinpath(output, relpath(member["config"], "experiments/configs/omega"))) for member in parsed["members"]]
end

@testset "OM8 (a): the item 6 nodes are the six table loads and the anti-diagonal pairs at the off-relation loads, computed from the design files [plan Sec. 7, question 2 (a); D020]" begin
    output = joinpath(mktempdir(), "omega")
    oc_generate(output, oc_root(oc_synthetic_rows(); report = OC_REPORT); design = OC_PROVISIONAL)
    nodes = TOML.parsefile(joinpath(output, "nodes.toml"))["nodes"]
    expected = oc_expected_nodes()
    @test length(nodes) == length(expected) == 12
    for (node, (y, f)) in zip(nodes, expected)
        # Table loads and their pairs: the same operations as here, exactly; load 0.75:
        # interpolation written differently from load_relation, equal to a few roundings.
        @test node["y_feed"] ≈ y rtol = 4 * eps()
        @test node["flow_factor"] ≈ f rtol = 4 * eps()
    end
    @test [n["relation"] for n in nodes] == [fill("on", 6); fill("off", 6)]
    @test count(n -> n["nominal"], nodes) == 1
    nominal = only(filter(n -> n["nominal"], nodes))
    @test (nominal["y_feed"], nominal["flow_factor"]) == (last(OC_LAUNCH["feed"]["y_table"]), last(OC_LAUNCH["feed"]["flow_table"]))
    # The node box of 6b holds every node; the lowest-flow node is an off-relation one.
    @test argmin(n -> n["flow_factor"], nodes)["relation"] == "off"
end

@testset "OM8 (b): per node and model 20 runs (1 reference, 8 pulse, 8 held, 3 floor) at the excitation amplitudes; C1 on the plant then mild1 and severe1 last, C2b and C2b_d at N = 30, C2b_d with the warm-up and K of [c2b_d] [plan Secs. 3.6 (amended 2026-12-20), 4; question 3 (a)]" begin
    output = joinpath(mktempdir(), "omega")
    oc_generate(output, oc_root(oc_synthetic_rows(); report = OC_REPORT); design = OC_PROVISIONAL)
    design = TOML.parsefile(OC_DESIGN)
    omega_script = shared_sandbox(joinpath(OC_REPOSITORY, "experiments", "omega_pulse.jl"))
    amplitudes = Dict("t_ads" => OC_LAUNCH["excitation"]["amplitude_t_ads"], "P_I" => OC_LAUNCH["excitation"]["amplitude_P_I"])
    W, K = OC_LAUNCH["run"]["warmup_cycles"], design["omega"]["K"]
    W_d, K_d = design["c2b_d"]["warmup_cycles"], design["c2b_d"]["K"]
    Tstar, Tfloor = OC_LAUNCH["numerics"]["nonlinear_tolerance"], design["omega"]["floor_nonlinear_tolerance"]
    expected_set = Set{Tuple}([("reference", "", 0.0, Tstar), ("reference", "", 0.0, Tfloor)])
    for lever in ("t_ads", "P_I"), a in amplitudes[lever], s in (1, -1), kind in ("pulse", "held")
        push!(expected_set, (kind, lever, s * a, Tstar))
    end
    for lever in ("t_ads", "P_I")
        push!(expected_set, ("pulse", lever, maximum(amplitudes[lever]), Tfloor))
    end
    @test length(expected_set) == 20
    signature = (c::AbstractDict) -> (c["omega"]["kind"], get(c["omega"], "lever", ""), Float64(get(c["omega"], "delta", 0.0)), c["omega"]["nonlinear_tolerance"])
    nodes = [(n["y_feed"], n["flow_factor"]) for n in TOML.parsefile(joinpath(output, "nodes.toml"))["nodes"]]
    nominal_node = (last(OC_LAUNCH["feed"]["y_table"]), last(OC_LAUNCH["feed"]["flow_table"]))
    plant_departures = Dict(p["name"] => p["departures"] for p in TOML.parsefile(joinpath(OC_REPOSITORY, "experiments", "configs", "mpc_training", "launch", "run_list.toml"))["plants"])
    controller = (design["controller"]["ncells"], design["controller"]["max_dt"], design["controller"]["max_dt"] * design["controller"]["first_dt_factor"])
    for (manifest, count_expected, numerics, warmup, k_max) in (
            ("omega_c1.toml", 20 * (12 + length(design["omega"]["check_plants"])), (OC_LAUNCH["numerics"]["ncells"], OC_LAUNCH["numerics"]["max_dt"], OC_LAUNCH["numerics"]["max_dt"] * OC_LAUNCH["numerics"]["first_dt_factor"]), W, K),
            ("omega_c2b.toml", 20 * 12, controller, W, K),
            ("omega_c2b_d.toml", 20 * 12, controller, W_d, K_d),
        )
        @testset "$manifest" begin
            configs = oc_members(output, manifest)
            @test length(configs) == count_expected
            @test all(c -> (c["numerics"]["ncells"], c["numerics"]["max_dt"], c["numerics"]["first_dt"]) == numerics, configs)
            @test all(c -> c["numerics"]["nonlinear_tolerance"] == Tstar && c["numerics"]["min_dt"] == OC_LAUNCH["numerics"]["min_dt"], configs)
            @test all(c -> c["run"]["warmup_cycles"] == warmup && c["run"]["cycles"] == warmup + k_max, configs)
            @test all(c -> c["css"] == OC_LAUNCH["css"] && c["timing"] == OC_LAUNCH["timing"], configs)
            # Per (plant, node): the 20-run set.
            groups = Dict{Any, Vector{Any}}()
            for c in configs
                push!(get!(groups, (oc_flat(c["departures"]), c["feed_node"]["y_feed"], c["feed_node"]["flow_factor"]), Any[]), signature(c))
            end
            @test all(g -> Set(g) == expected_set && length(g) == 20, values(groups))
            item6 = [c for c in configs if collect(keys(oc_flat(c["departures"]))) == ["operating.t_ads"]]
            @test Set((c["feed_node"]["y_feed"], c["feed_node"]["flow_factor"]) for c in item6) == Set(nodes)
            # Every config passes the script's own checks.
            @test all(c -> call_sandbox(omega_script, :omega_settings, c).K == k_max, configs)
            if manifest == "omega_c1.toml"
                # 6c (ii) last, in the order of check_plants, at the nominal node, with the launch's factors.
                tail = configs[(20 * 12 + 1):end]
                for (j, name) in enumerate(design["omega"]["check_plants"])
                    block = tail[(20 * (j - 1) + 1):(20 * j)]
                    @test all(c -> (c["feed_node"]["y_feed"], c["feed_node"]["flow_factor"]) == nominal_node, block)
                    @test all(c -> oc_flat(c["departures"]) == merge(Dict("operating.t_ads" => oc_flat(item6[1]["departures"])["operating.t_ads"]), plant_departures[name]), block)
                end
                @test all(c -> collect(keys(oc_flat(c["departures"]))) == ["operating.t_ads"], configs[1:(20 * 12)])
            else
                @test all(c -> c["measurements"]["sampling_interval"] == design["controller"]["sampling_interval"], configs)
            end
        end
    end
end

@testset "OM8 (c): the generator is deterministic, refuses a non-empty output, and the committed files are what it writes [PG1/PG2 precedent; plan Sec. 4]" begin
    root = oc_committed_root()
    first_output, second_output = joinpath(mktempdir(), "a"), joinpath(mktempdir(), "b")
    oc_generate(first_output, root)
    oc_generate(second_output, root)
    @test oc_files(first_output) == oc_files(second_output)
    @test oc_files(first_output) == oc_files(OC_COMMITTED)
    @test_throws ArgumentError oc_generate(first_output, root)
end

@testset "OM8 (d): the provisional projection: memory by P7 from the cluster peak, walltime = safety × the largest cluster/Mac ratio × the Mac member, core-hours, read back from the manifests [plan Sec. 4]" begin
    design = TOML.parsefile(OC_DESIGN)
    cycles = OC_LAUNCH["run"]["warmup_cycles"] + design["omega"]["K"]
    safety, fraction = design["cluster"]["safety_factor"], design["cluster"]["memory_fraction"]
    # Complete rows only: ratios 2, 3 (a), 3, 2 (b), 2.5 (c, cycle only) → 3; Mac start-up
    # 512 s and per cycle 4 s; cluster peak 2.5 GiB.
    ratio, mac_member = 3.0, 512.0 + cycles * 4.0
    for (case, rows, memory) in (
            ("default memory", oc_synthetic_rows(), design["cluster"]["default_memory_bytes"]),
            # A cluster peak of 3.5 GiB needs 3.5/0.75 GiB, rounded up to whole MiB.
            ("memory above the default", [r["stem"] == "b" && r["machine"] == "cluster" ? merge(r, Dict("maxrss_bytes" => string(7 * 2^29))) : r for r in oc_synthetic_rows()], OC_MIB * ceil(Int, 7 * 2^29 / (fraction * OC_MIB))),
        )
        @testset "$case" begin
            output = joinpath(mktempdir(), "omega")
            oc_generate(output, oc_root(rows; report = OC_REPORT); design = OC_PROVISIONAL)
            projection = TOML.parsefile(joinpath(output, "projection.toml"))
            @test projection["ratio"]["ratio"] == ratio
            for (array, manifest) in (("c1", "omega_c1.toml"), ("c2b", "omega_c2b.toml"))
                job = TOML.parsefile(joinpath(output, "cluster", manifest))["job"]
                members = length(TOML.parsefile(joinpath(output, "cluster", manifest))["members"])
                p = projection[array]
                @test p["basis"] == "provisional"
                @test p["members"] == members
                @test p["mac_member_s"] == mac_member
                @test job["walltime_s"] == p["walltime_s"] == ceil(Int, safety * ratio * mac_member)
                @test job["memory_bytes"] == p["memory_bytes"] == memory
                @test p["core_hours_projected"] ≈ members * ratio * mac_member / 3600 rtol = 1.0e-14
                @test p["core_hours_walltime"] ≈ members * job["walltime_s"] / 3600 rtol = 1.0e-14
                @test occursin("PROVISIONAL", read(joinpath(output, "cluster", manifest), String))
            end
            # C2b_d (Option D) on the same provisional basis at its own cycle count.
            cycles_d = design["c2b_d"]["warmup_cycles"] + design["c2b_d"]["K"]
            mac_member_d = 512.0 + cycles_d * 4.0
            job = TOML.parsefile(joinpath(output, "cluster", "omega_c2b_d.toml"))["job"]
            p = TOML.parsefile(joinpath(output, "projection_c2b_d.toml"))["c2b_d"]
            @test p["basis"] == "provisional" && p["cycles_per_member"] == cycles_d && p["members"] == 240
            @test p["mac_member_s"] == mac_member_d
            @test job["walltime_s"] == p["walltime_s"] == ceil(Int, safety * ratio * mac_member_d)
            @test job["memory_bytes"] == p["memory_bytes"] == memory
            @test occursin("PROVISIONAL", read(joinpath(output, "cluster", "omega_c2b_d.toml"), String))
        end
    end
    # A report without the ratio's runs.csv is refused.
    @test_throws ArgumentError oc_generate(joinpath(mktempdir(), "omega"), mktempdir())
end

@testset "OM8 (e): with a measurement member's run ID, its array's basis is that run: Mac member time and peak read from its files, the peak scaled by the cluster/Mac peak ratio; a run of another config is refused [plan Sec. 4, amended 2026-12-18]" begin
    design = TOML.parsefile(OC_DESIGN)
    root = oc_root(oc_synthetic_rows(); report = OC_REPORT)
    provisional = joinpath(mktempdir(), "omega")
    oc_generate(provisional, root; design = OC_PROVISIONAL)
    measurement = TOML.parsefile(joinpath(provisional, "projection.toml"))["c1"]["measurement_config"]
    run_id = "omega_pulse_20261218T180000.000Z_0000000"
    directory = mkpath(joinpath(root, run_id))
    cp(joinpath(provisional, relpath(measurement, "experiments/configs/omega")), joinpath(directory, "config.toml"))
    peak = 7 * 2^29
    open(io -> TOML.print(io, Dict("maxrss_bytes" => peak, "end_time" => "2026-12-18T19:00:00Z")), joinpath(directory, "provenance.toml"), "w")
    open(io -> TOML.print(io, Dict("script_start" => 0.0, "loaded" => 8.0, "built" => 24.0)), joinpath(directory, "load_timing.toml"), "w")
    write(joinpath(directory, "css_timing.csv"), "index,wall_s\n0,256.0\n1,32.0\n")
    write(joinpath(directory, "timing.csv"), "cycle,wall_s\n1,4.0\n2,6.0\n3,2.0\n")
    design_path = oc_design(parsed::AbstractDict -> (parsed["measurement"] = Dict{String, Any}("c1" => run_id, "c2b" => "")))
    output = joinpath(mktempdir(), "omega")
    oc_generate(output, root; design = design_path)
    p = TOML.parsefile(joinpath(output, "projection.toml"))
    mac_member = 8.0 + 16.0 + 256.0 + 32.0 + 4.0 + 6.0 + 2.0
    @test p["c1"]["basis"] == "measured" && p["c1"]["basis_source"] == run_id
    @test p["c1"]["mac_member_s"] == mac_member
    @test p["c1"]["walltime_s"] == ceil(Int, design["cluster"]["safety_factor"] * 3.0 * mac_member)
    # The Mac peak times the largest cluster/Mac peak ratio of the rows, stem a's 2 GiB over 1 GiB.
    @test p["c1"]["peak_scale"] == 2.0 && p["ratio"]["peak_ratio"] == 2.0
    @test p["c1"]["memory_bytes"] == OC_MIB * ceil(Int, peak * 2 / (design["cluster"]["memory_fraction"] * OC_MIB))
    @test TOML.parsefile(joinpath(output, "cluster", "omega_c1.toml"))["job"]["walltime_s"] == p["c1"]["walltime_s"]
    @test !occursin("PROVISIONAL", read(joinpath(output, "cluster", "omega_c1.toml"), String))
    @test p["c2b"]["basis"] == "provisional"
    # Only the manifest, projection and nothing else differs from the provisional generation.
    changed = [k for (k, v) in oc_files(output) if oc_files(provisional)[k] != v]
    @test Set(changed) == Set(["projection.toml", joinpath("cluster", "omega_c1.toml")])
    # A run of another config, or no such run, is refused.
    write(joinpath(directory, "config.toml"), read(joinpath(directory, "config.toml"), String) * "\n")
    @test_throws ArgumentError oc_generate(joinpath(mktempdir(), "omega"), root; design = design_path)
    @test_throws ArgumentError oc_generate(joinpath(mktempdir(), "omega"), root; design = oc_design(parsed::AbstractDict -> (parsed["measurement"] = Dict{String, Any}("c1" => "no_such_run", "c2b" => ""))))
end

"""
    oc_measured_run(root::AbstractString, run_id::AbstractString, config::AbstractString; peak::Integer) -> String

A finished measurement run `run_id` in the results `root` of the config file `config`: load
times 0, 8 and 24 s, Newton wall times 256 and 32 s, cycle wall times 4, 6 and 2 s (12 s in
all), and the Mac peak `peak` (bytes). Returns its directory.
"""
function oc_measured_run(root::AbstractString, run_id::AbstractString, config::AbstractString; peak::Integer)
    directory = mkpath(joinpath(root, run_id))
    cp(config, joinpath(directory, "config.toml"))
    open(io -> TOML.print(io, Dict("maxrss_bytes" => peak, "end_time" => "2026-12-18T19:00:00Z")), joinpath(directory, "provenance.toml"), "w")
    open(io -> TOML.print(io, Dict("script_start" => 0.0, "loaded" => 8.0, "built" => 24.0)), joinpath(directory, "load_timing.toml"), "w")
    write(joinpath(directory, "css_timing.csv"), "index,wall_s\n0,256.0\n1,32.0\n")
    write(joinpath(directory, "timing.csv"), "cycle,wall_s\n1,4.0\n2,6.0\n3,2.0\n")
    return directory
end

@testset "OM8 (f): C2b_d (Option D) is the C2b set with the warm-up and K of [c2b_d], sized from C2b's measured member with its cycle time scaled to its cycle count, and leaves every C1 and C2b file unchanged [plan Sec. 3.6, amended 2026-12-20; Sec. 4]" begin
    design = TOML.parsefile(OC_DESIGN)
    W, K = OC_LAUNCH["run"]["warmup_cycles"], design["omega"]["K"]
    W_d, K_d = design["c2b_d"]["warmup_cycles"], design["c2b_d"]["K"]
    @test (W_d, K_d) == (105, 300)
    root = oc_root(oc_synthetic_rows(); report = OC_REPORT)
    provisional = joinpath(mktempdir(), "omega")
    oc_generate(provisional, root; design = OC_PROVISIONAL)

    # The same members as C2b, config for config, but the warm-up and cycle count of [run].
    c2b = TOML.parsefile(joinpath(provisional, "cluster", "omega_c2b.toml"))["members"]
    c2b_d = TOML.parsefile(joinpath(provisional, "cluster", "omega_c2b_d.toml"))["members"]
    @test length(c2b_d) == length(c2b) == 240
    @test [replace(m["config"], "/c2b_d/om_c2b_d_" => "/c2b/om_c2b_") for m in c2b_d] == [m["config"] for m in c2b]
    for (a, b) in zip(oc_members(provisional, "omega_c2b.toml"), oc_members(provisional, "omega_c2b_d.toml"))
        @test (a["run"]["warmup_cycles"], a["run"]["cycles"]) == (W, W + K)
        @test (b["run"]["warmup_cycles"], b["run"]["cycles"]) == (W_d, W_d + K_d)
        @test merge(b, Dict("run" => a["run"])) == a
    end

    # Measured: C2b's member (and nothing for C1); C2b_d's Mac member time is load + build +
    # Newton + C2b's cycle time × (W_d + K_d)/(W + K); its peak scaled as C2b's.
    measurement = TOML.parsefile(joinpath(provisional, "projection.toml"))["c2b"]["measurement_config"]
    run_id = "omega_pulse_20261218T190000.000Z_0000000"
    peak = 7 * 2^29
    oc_measured_run(root, run_id, joinpath(provisional, relpath(measurement, "experiments/configs/omega")); peak)
    design_path = oc_design(parsed::AbstractDict -> (parsed["measurement"] = Dict{String, Any}("c1" => "", "c2b" => run_id)))
    output = joinpath(mktempdir(), "omega")
    oc_generate(output, root; design = design_path)
    p = TOML.parsefile(joinpath(output, "projection.toml"))["c2b"]
    d = TOML.parsefile(joinpath(output, "projection_c2b_d.toml"))["c2b_d"]
    @test p["mac_member_s"] == 8.0 + 16.0 + 256.0 + 32.0 + 12.0
    @test d["basis"] == "measured_scaled" && d["basis_source"] == run_id && d["base_array"] == "c2b"
    @test (d["cycles_per_member"], d["base_cycles_per_member"], d["warmup_cycles"], d["K"]) == (W_d + K_d, W + K, W_d, K_d)
    @test d["base_cycles_s"] == 12.0
    # 12 × 405/105 is not dyadic: equal to a few roundings.
    @test d["cycles_s"] ≈ 12.0 * 405 / 105 rtol = 4 * eps()
    @test d["mac_member_s"] ≈ 8.0 + 16.0 + 256.0 + 32.0 + 12.0 * 405 / 105 rtol = 4 * eps()
    @test d["walltime_s"] == ceil(Int, design["cluster"]["safety_factor"] * 3.0 * d["mac_member_s"])
    # Peak 3.5 GiB × the peak ratio 2 over 0.75, in whole MiB: as C2b's.
    @test d["peak_maxrss_bytes"] == peak && d["peak_scale"] == 2.0
    @test d["memory_bytes"] == p["memory_bytes"] == OC_MIB * ceil(Int, peak * 2 / (design["cluster"]["memory_fraction"] * OC_MIB))
    @test d["core_hours_walltime"] ≈ 240 * d["walltime_s"] / 3600 rtol = 1.0e-14
    job = TOML.parsefile(joinpath(output, "cluster", "omega_c2b_d.toml"))["job"]
    @test (job["walltime_s"], job["memory_bytes"]) == (d["walltime_s"], d["memory_bytes"])
    @test !occursin("PROVISIONAL", read(joinpath(output, "cluster", "omega_c2b_d.toml"), String))
    @test occursin("scaled", d["scaling_rule"])
    changed = [k for (k, v) in oc_files(output) if oc_files(provisional)[k] != v]
    @test Set(changed) == Set(["projection.toml", "projection_c2b_d.toml", joinpath("cluster", "omega_c2b.toml"), joinpath("cluster", "omega_c2b_d.toml")])

    # Another warm-up and K in [c2b_d] change only C2b_d's files: every C1 and C2b file and the
    # node list are as before.
    other = joinpath(mktempdir(), "omega")
    oc_generate(other, root; design = oc_design(parsed::AbstractDict -> (parsed["c2b_d"] = Dict{String, Any}("warmup_cycles" => 7, "K" => 9); parsed["measurement"] = Dict{String, Any}("c1" => "", "c2b" => ""))))
    before, after = oc_files(provisional), oc_files(other)
    option_d = (k::AbstractString) -> startswith(k, "c2b_d" * Base.Filesystem.path_separator) || k in ("projection_c2b_d.toml", joinpath("cluster", "omega_c2b_d.toml"))
    @test Dict(k => v for (k, v) in before if !option_d(k)) == Dict(k => v for (k, v) in after if !option_d(k))
    @test all(k -> before[k] != after[k], filter(option_d, collect(keys(before))))
    @test TOML.parsefile(joinpath(other, "projection_c2b_d.toml"))["c2b_d"]["cycles_per_member"] == 16

    # [c2b_d] needs a positive integer warm-up and K, and no other entry.
    for table in (Dict{String, Any}("warmup_cycles" => 0, "K" => 300), Dict{String, Any}("warmup_cycles" => 105, "K" => 300, "N" => 30), Dict{String, Any}("K" => 300))
        @test_throws ArgumentError oc_generate(joinpath(mktempdir(), "omega"), root; design = oc_design(parsed::AbstractDict -> (parsed["c2b_d"] = table)))
    end
end
