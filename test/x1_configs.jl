# Test EB22 of docs/plans/haghpanah2013-reproduction-x1-error-budget.md (Sec. 4, W1;
# question 9): tools/x1_configs.jl, run into mktempdir(), reproduces the committed
# experiments/configs/x1/ byte for byte from tools/x1_levels.toml, and every config it
# writes has the levels of its sets and the entries the plan fixes. The expected runs are
# expanded here from the level file, independently of the generator. Nothing is simulated;
# the generator and a synthetic level file write only under mktempdir(). The run list
# run_list/x1_runs.toml, which experiments/throughput_report.jl reads (W9; design choice
# C9), is checked against the same expansion: every distinct run of every set, its
# tolerances given only where decided, except, while T* is not decided, a run at T* that
# will be one of the FP runs (plan Sec. 2.3), which is named in a comment instead so that
# it is not costed twice (merge A review). Since M4 the generator writes no batch config
# and the level file holds no concurrency: experiments/throughput_report.jl writes the X1
# batches into its run directory (EB29); the run list names the script and config of
# every run whose config is written, for those batches. With T* filled in, each generated
# config also passes its own script's config checks (EB23 on the synthetic output).
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")

"""
    x1_generator(root::AbstractString) -> Module

A fresh module with `tools/x1_configs.jl` of the repository `root` included.
"""
function x1_generator(root::AbstractString)
    sandbox = Module(gensym(:x1_configs))
    Base.include(sandbox, joinpath(root, "tools", "x1_configs.jl"))
    return sandbox
end

"""
    tree_files(directory::AbstractString) -> Dict{String, Vector{UInt8}}

Every file under `directory`, by its path relative to it, with its bytes; empty if the
directory does not exist.
"""
function tree_files(directory::AbstractString)
    files = Dict{String, Vector{UInt8}}()
    isdir(directory) || return files
    for (path, _, names) in walkdir(directory)
        for name in names
            file = joinpath(path, name)
            files[relpath(file, directory)] = read(file)
        end
    end
    return files
end

"""
    pending_entry(value::Any) -> Bool

Whether a level-file entry is not decided yet, written as "".
"""
pending_entry(value::Any) = value == ""

"""
    expected_x1_runs(levels::AbstractDict) -> Dict{Tuple, Vector{String}}

The distinct runs the level file asks for, each keyed by `(route, point, ncells, max_dt,
nonlinear_tolerance, css_tol, confirm_nonlinear_tolerance)` and mapped to the sets that
list it in level-file order. A tolerance not decided yet is `:T_star`; `css_tol` and the
confirmation tolerance are `nothing` except on the Newton route.
"""
function expected_x1_runs(levels::AbstractDict)
    T_star = pending_entry(levels["T_star"]) ? :T_star : levels["T_star"]
    runs = Dict{Tuple, Vector{String}}()
    for set in levels["sets"], level in set["levels"]
        tolerances = haskey(set, "tolerances") ? set["tolerances"] : [T_star]
        routes = get(level, "routes", get(set, "routes", nothing))
        points = get(level, "points", get(set, "points", nothing))
        for route in routes, point in points, tolerance in tolerances
            newton = route == "newton"
            css_tol = newton ? get(level, "css_tol", levels["css"]["tol"]) : nothing
            confirm = newton ? get(set, "confirm_nonlinear_tolerance", tolerance) : nothing
            key = (route, point, level["ncells"], level["max_dt"], tolerance, css_tol, confirm)
            sets = get!(runs, key, String[])
            set["name"] in sets || push!(sets, set["name"])
        end
    end
    return runs
end

"""
    fp_twin_keys(levels::AbstractDict, key::Tuple) -> Vector{Tuple}

The runs of `expected_x1_runs` at a decided tolerance that the run `key`, at T* not yet
decided, will be once T* is chosen: equal route, point, N, `max_dt` and Newton `tol`, and
on the Newton route confirmed at their own tolerance, as `key` is at T*. Empty for a run
whose tolerance is decided.
"""
function fp_twin_keys(levels::AbstractDict, key::Tuple)
    key[5] === :T_star || return Tuple[]
    return [
        other for other in keys(expected_x1_runs(levels)) if other[5] !== :T_star && other[[1, 2, 3, 4, 6]] == key[[1, 2, 3, 4, 6]] &&
            (key[1] != "newton" || (key[7] === :T_star && other[7] == other[5]))
    ]
end

"""
    writable_run(levels::AbstractDict, key::Tuple) -> Bool

Whether the run `key` of `expected_x1_runs` has every entry it needs decided: its
nonlinear tolerance, `profile_every` for a plain cycle and `fallback_max_cycles` for a
Newton run.
"""
function writable_run(levels::AbstractDict, key::Tuple)
    route, tolerance = key[1], key[5]
    tolerance === :T_star && return false
    route == "plain" && return !pending_entry(levels["cycle"]["profile_every"])
    route == "newton" && return !pending_entry(levels["css"]["fallback_max_cycles"])
    return true
end

"""
    config_point(levels::AbstractDict, config::AbstractDict) -> String

The level file's point whose `[case]` and `[departures]` the generated `config` carries:
the TM point's departure is `operating.t_ads` = its `t_ads` over the Table 6 row's, from
`table6_operating`. Exactly one point must match.
"""
function config_point(levels::AbstractDict, config::AbstractDict)
    matches = String[]
    for (name, point) in levels["points"]
        case = Dict{String, Any}("spec" => "haghpanah2013", "parameter_set" => point["parameter_set"])
        haskey(point, "P_L") && (case["P_L"] = point["P_L"])
        departures = haskey(point, "t_ads") ?
            Dict("operating" => Dict("t_ads" => point["t_ads"] / table6_operating(point["P_L"]).t_ads)) :
            Dict{String, Any}()
        config["case"] == case && config["departures"] == departures && push!(matches, name)
    end
    length(matches) == 1 || error("config matches points $(repr(matches)), not exactly one")
    return only(matches)
end

"""
    config_route(config::AbstractDict) -> String

The route of a generated config: `"newton"` with a `[css]` table, `"plain"` with `cycles`,
`"breakthrough"` with `duration`.
"""
function config_route(config::AbstractDict)
    haskey(config, "css") && return "newton"
    haskey(config["numerics"], "cycles") && return "plain"
    haskey(config["numerics"], "duration") && return "breakthrough"
    return error("config of no known route: $(repr(keys(config)))")
end

const X1_KINDS = Dict("breakthrough" => "breakthrough", "plain" => "cycle", "newton" => "css")

"""
    run_list_point(levels::AbstractDict, entry::AbstractDict) -> String

The level file's point whose case and departures the run-list `entry` carries (as
`config_point`, from the entry's `parameter_set`, `P_L` and `departures`).
"""
function run_list_point(levels::AbstractDict, entry::AbstractDict)
    config = Dict{String, Any}(
        "case" => Dict{String, Any}("spec" => "haghpanah2013", "parameter_set" => entry["parameter_set"]),
        "departures" => get(entry, "departures", Dict{String, Any}()),
    )
    haskey(entry, "P_L") && (config["case"]["P_L"] = entry["P_L"])
    return config_point(levels, config)
end

"""
    check_run_list(levels::AbstractDict, directory::AbstractString, found::AbstractDict) -> Nothing

The EB22 checks of `run_list/x1_runs.toml` generated from `levels` into `directory`: one
entry per distinct run of `expected_x1_runs` but those with FP twins (`fp_twin_keys`),
each of which is named in a comment line, with its sets, kind, case, level and
tolerances (absent while not decided), the level file's fixed entries, and, for every
written config in `found` (key => file), the entry of the same stem; an entry names its
`script` and `config` (the repository path of its committed config) exactly when its
config is written (M4: the throughput report writes the batches from them).
"""
function check_run_list(levels::AbstractDict, directory::AbstractString, found::AbstractDict)
    path = joinpath(directory, "run_list", "x1_runs.toml")
    entries = TOML.parsefile(path)["x1_runs"]
    twinned = [key for key in keys(expected_x1_runs(levels)) if !isempty(fp_twin_keys(levels, key))]
    comments = filter(line -> startswith(line, "#   x1_"), readlines(path))
    @test length(comments) == length(twinned)
    @test all(line -> occursin("one of x1_fp_", line), comments)
    route_of = Dict(kind => route for (route, kind) in X1_KINDS)
    # css_tol is not in the run list: compare the keys without it, as multisets.
    listed = map(entries) do entry
        route = route_of[entry["kind"]]
        tolerance = get(entry, "nonlinear_tolerance", :T_star)
        confirm = route == "newton" ? get(entry, "confirm_nonlinear_tolerance", :T_star) : nothing
        repr((route, run_list_point(levels, entry), entry["ncells"], entry["max_dt"], tolerance, confirm, entry["sets"]))
    end
    expected = [
        repr((key[1], key[2], key[3], key[4], key[5], key[7], sets)) for (key, sets) in expected_x1_runs(levels)
            if !(key in twinned)
    ]
    @test sort(listed) == sort(expected)
    @test allunique(entry["stem"] for entry in entries)
    for entry in entries
        kind = entry["kind"]
        @test entry["first_dt"] == levels["first_dt_factor"] * entry["max_dt"]
        @test entry["keep_step_pattern"] === levels["keep_step_pattern"]
        if kind == "breakthrough"
            @test (entry["duration"], entry["chunk_duration"]) ==
                (levels["breakthrough"]["duration"], levels["breakthrough"]["chunk_duration"])
        elseif kind == "cycle"
            @test entry["cycles"] == levels["cycle"]["cycles"]
        else
            @test entry["confirm_cycles"] == levels["css"]["confirm_cycles"]
        end
    end
    by_stem = Dict(entry["stem"] => entry for entry in entries)
    for (key, file) in found
        entry = get(by_stem, splitext(file)[1], nothing)
        @test entry !== nothing && (route_of[entry["kind"]], entry["ncells"], entry["max_dt"], entry["nonlinear_tolerance"]) ==
            (key[1], key[3], key[4], key[5])
    end
    written = Set(splitext(file)[1] for file in values(found))
    for entry in entries
        if entry["stem"] in written
            @test (get(entry, "script", nothing), get(entry, "config", nothing)) ==
                (X1_SCRIPTS[route_of[entry["kind"]]], join(["experiments", "configs", "x1", entry["stem"] * ".toml"], '/'))
        else
            @test !haskey(entry, "script") && !haskey(entry, "config")
        end
    end
    return nothing
end

const X1_SCRIPTS = Dict(
    "breakthrough" => "experiments/breakthrough.jl", "plain" => "experiments/cycle.jl",
    "newton" => "experiments/css_cycle.jl",
)

"""
    check_generated(levels::AbstractDict, directory::AbstractString) -> Nothing

The EB22 checks of the configs generated from `levels` into `directory`: the fixed entries
of every run config, the runs equal to those the level file asks for that have every
entry decided, no batch config (M4: the throughput report writes them), and the run list.
"""
function check_generated(levels::AbstractDict, directory::AbstractString)
    expected = expected_x1_runs(levels)
    T_star = levels["T_star"]
    fp = only(filter(set -> haskey(set, "tolerances"), levels["sets"]))
    files = sort!(filter(endswith(".toml"), readdir(directory)))
    found = Dict{Tuple, String}()
    @testset "$file" for file in files
        config = TOML.parsefile(joinpath(directory, file))
        numerics = config["numerics"]
        route = config_route(config)
        @test config["seed"] == levels["seed"]
        @test config["execution"] == Dict("julia_threads" => 1, "blas_threads" => 1) == levels["execution"]
        @test numerics["keep_step_pattern"] === false === levels["keep_step_pattern"]
        @test numerics["first_dt"] == 0.05 * numerics["max_dt"] == levels["first_dt_factor"] * numerics["max_dt"]
        tolerance = numerics["nonlinear_tolerance"]
        @test pending_entry(T_star) ? tolerance in fp["tolerances"] : tolerance == T_star || tolerance in fp["tolerances"]
        css_tol, confirm = nothing, nothing
        if route == "breakthrough"
            @test numerics["chunk_duration"] == 1000.0 == levels["breakthrough"]["chunk_duration"]
            @test numerics["duration"] == levels["breakthrough"]["duration"]
        elseif route == "plain"
            @test numerics["cycles"] == levels["cycle"]["cycles"]
            @test config["outputs"]["profile_every"] == levels["cycle"]["profile_every"]
            # M3: profiles of the last cycle (cycle.jl adds the D001 cycle's).
            @test config["outputs"]["profile_every"] == numerics["cycles"] == 500
        else
            css = config["css"]
            css_tol, confirm = css["tol"], css["confirm_nonlinear_tolerance"]
            for name in ("method", "handover", "krylov", "coarse_cells", "max_cycles", "warm_start", "confirm_cycles", "fallback_max_cycles")
                @test css[name] == levels["css"][name]
            end
            # M2: question 14 (b)'s cap is the plain route's cycle count.
            @test css["fallback_max_cycles"] == levels["cycle"]["cycles"] == 500
        end
        key = (route, config_point(levels, config), numerics["ncells"], numerics["max_dt"], tolerance, css_tol, confirm)
        if route == "newton"
            # M15: an FP run confirms at its own tolerance; default 6: a set that gives a
            # confirmation tolerance (TC) at that, every other run at T*.
            given = [
                set["confirm_nonlinear_tolerance"] for set in levels["sets"]
                    if set["name"] in get(expected, key, String[]) && haskey(set, "confirm_nonlinear_tolerance")
            ]
            @test haskey(expected, key) && confirm == (isempty(given) ? tolerance : only(given))
            "FP" in get(expected, key, String[]) && isempty(given) && @test confirm == tolerance in fp["tolerances"]
        end
        @test !haskey(found, key)
        found[key] = file
    end
    # Runs needing an entry that is not decided are absent; every other run is written once.
    @test Set(keys(found)) == Set(key for key in keys(expected) if writable_run(levels, key))
    # Generated stems do not repeat a stem of another config, so that launcher labels stay unique.
    others = String[]
    for (path, _, names) in walkdir(joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs"))
        occursin(joinpath("configs", "x1"), path) && continue
        append!(others, filter(endswith(".toml"), names))
    end
    @test isempty(intersect(files, others))
    # M4: no batch config, nor anything but the run configs and the run list.
    @test sort!(readdir(directory)) == sort!([files; "run_list"])
    @test readdir(joinpath(directory, "run_list")) == ["x1_runs.toml"]
    @testset "run_list/x1_runs.toml" begin
        check_run_list(levels, directory, found)
    end
    return nothing
end

"""
    check_by_scripts(directory::AbstractString) -> Nothing

EB23 on generated output: every run config in `directory` passes the checks its script
makes before a run directory is made (css_cycle.jl's `css_cycle_settings`; the entries
cycle.jl and breakthrough.jl read; `case_parameters`, `config_departures`,
`apply_departures` and `execution_settings`). The X1 batches, which the throughput report
writes (M4), are checked by the launcher's `batch_plan` in EB29.
"""
function check_by_scripts(directory::AbstractString)
    root = pkgdir(CO2CaptureAdsorptionModels)
    load(script::AbstractString) = begin
        sandbox = Module(gensym(:script))
        Base.include(sandbox, joinpath(root, script))
        sandbox
    end
    css_cycle = load(joinpath("experiments", "css_cycle.jl"))
    in_script(name::Symbol, args::Any...) = call_sandbox(css_cycle, name, args...)
    files = sort!(filter(endswith(".toml"), readdir(directory)))
    @testset "script checks: $file" for file in files
        config = TOML.parsefile(joinpath(directory, file))
        @test CO2CaptureAdsorptionModels.config_seed(config) isa Int
        @test in_script(:execution_settings, config) isa NamedTuple
        p, departures = in_script(:apply_departures, in_script(:case_parameters, config), in_script(:config_departures, config))
        @test p isa Haghpanah2013Parameters
        @test length(departures) == length(config["departures"])
        route = config_route(config)
        if route == "newton"
            @test in_script(:css_cycle_settings, config) isa NamedTuple
        else
            numerics = in_script(:config_table, config, "numerics")
            @test in_script(:positive_integer, numerics, "ncells") >= 1
            @test in_script(:solver_settings, numerics) isa NamedTuple
            if route == "plain"
                @test in_script(:positive_integer, numerics, "cycles") >= 1
                @test in_script(:positive_integer, in_script(:config_table, config, "outputs"), "profile_every") >= 1
            else
                @test in_script(:positive_real, numerics, "duration", "s") > 0
                @test in_script(:positive_real, numerics, "chunk_duration", "s") > 0
            end
        end
    end
    return nothing
end

@testset "EB22: tools/x1_configs.jl writes the committed X1 configs from tools/x1_levels.toml, with the plan's levels and fixed entries [X1 plan Sec. 2.3, W1; questions 2, 5 (c), 7 (c), 9; defaults 2, 5, 6, 8; M2, M3, M4, M15; launcher rules]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    levels_path = joinpath(root, "tools", "x1_levels.toml")
    levels = TOML.parsefile(levels_path)
    generator = x1_generator(root)
    generate = (path::AbstractString, output::AbstractString) -> call_sandbox(generator, :main, path, output)

    output = mktempdir()
    written = generate(levels_path, output)
    generated, committed = tree_files(output), tree_files(joinpath(root, "experiments", "configs", "x1"))
    @test sort!(collect(keys(generated))) == sort!(collect(keys(committed)))
    @testset "byte-identical: $name" for name in sort!(collect(keys(committed)))
        @test get(generated, name, nothing) == committed[name]
    end
    @test sort(relpath.(written, output)) == sort!(collect(keys(generated)))
    @testset "committed level file" begin
        check_generated(levels, output)
    end
    # The 15 FP runs (plan Sec. 2.3), all written since M2 and M3 decided fallback_max_cycles
    # and profile_every: (800, 1/8 s) breakthrough, (400, 1/8 s) plain and Newton at the base
    # point, (400, 1/8 s) Newton at the 0.07 bar row and (30, 1 s) Newton, each at 3 tolerances.
    fp_files = filter(name -> startswith(name, "x1_fp_") && endswith(name, ".toml"), readdir(output))
    @test length(fp_files) == 15
    @test [count(name -> occursin("_$(route)_", name), fp_files) for route in ("bt", "plain", "newton")] == [3, 3, 9]
    # 86 distinct runs: 68 with the options BF, TM and TR, 6 of set CTF (plan Sec. 2.3, as
    # amended 2026-12-11), 8 of set TW (2026-12-15, docs/plans/ward2022-comparison.md) and 4 of
    # set TRF (plan amendment of 2026-12-23, docs/plans/mpc-official-runs.md Sec. 6.1; Q2 (a),
    # its trigger fired, test list docs/plans/mpc-official-runs-tests.md, item 1, Q2), each
    # listed once for the throughput report, also while T* is not decided.
    @test length(TOML.parsefile(joinpath(output, "run_list", "x1_runs.toml"))["x1_runs"]) == 86
    # The output directory must be empty, so that no stale config survives a regeneration.
    @test_throws ArgumentError generate(levels_path, output)

    # With T* filled in (a test value, not a decision), every set's configs appear: 86
    # distinct runs with the options BF, TM and TR (plan Sec. 2.3) and set TRF (plan amendment
    # of 2026-12-23, docs/plans/mpc-official-runs.md Sec. 6.1; Q2 (a)), and still no batch (M4).
    synthetic = deepcopy(levels)
    synthetic["T_star"] = 1.0e-8
    synthetic_path = joinpath(mktempdir(), "x1_levels.toml")
    open(io -> TOML.print(io, synthetic), synthetic_path, "w")
    synthetic_output = mktempdir()
    generate(synthetic_path, synthetic_output)
    @test count(endswith(".toml"), readdir(synthetic_output)) == 86
    @test !ispath(joinpath(synthetic_output, "batches"))
    # M4: a set's concurrency is no longer a level-file entry; it is refused, named.
    with_concurrency = deepcopy(levels)
    first(with_concurrency["sets"])["concurrency"] = 1
    with_concurrency_path = joinpath(mktempdir(), "x1_levels.toml")
    open(io -> TOML.print(io, with_concurrency), with_concurrency_path, "w")
    refused = try
        generate(with_concurrency_path, mktempdir())
        nothing
    catch caught
        caught isa ArgumentError ? sprint(showerror, caught) : rethrow()
    end
    @test refused !== nothing && occursin("concurrency", refused)
    @testset "synthetic level file with T* filled in" begin
        check_generated(synthetic, synthetic_output)
        check_by_scripts(synthetic_output)
    end
end

# M22 and M23 (2026-12-07): T* = 1e-6, chosen by question 5 (c) as amended by M22 (1e-6 against
# 1e-8). Expected values are the decided ones of the plan, not output of the generator:
# T* = 1e-6 (M22) in every config outside FP; confirmation at T* except in TC, at 1e-8
# (default 6 as amended by M23), and in FP, at the run's own tolerance (M15); all 86 distinct runs written
# (plan Sec. 2.3; 86 since set TRF, plan amendment of 2026-12-23, docs/plans/mpc-official-runs.md
# Sec. 6.1, with Q2 (a)), the 5 FP runs at T* listed also by the sets that share their level.
@testset "M22: T* = 1e-6 in the level file and in every committed X1 config outside FP; confirmation per default 6 (M23) and M15 [X1 plan, question 5 (c) amended by M22; default 6 amended by M23; M15; Sec. 2.3]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    levels = TOML.parsefile(joinpath(root, "tools", "x1_levels.toml"))
    @test levels["T_star"] == 1.0e-6
    directory = joinpath(root, "experiments", "configs", "x1")
    files = sort!(filter(endswith(".toml"), readdir(directory)))
    # 82 before set TRF; 86 with its four levels (plan amendment of 2026-12-23, Sec. 6.1; Q2 (a)).
    @test length(files) == 86
    @testset "$file" for file in files
        config = TOML.parsefile(joinpath(directory, file))
        tolerance = config["numerics"]["nonlinear_tolerance"]
        fp = startswith(file, "x1_fp_")
        if fp
            @test tolerance in (1.0e-6, 1.0e-8, 1.0e-10)
        else
            @test tolerance == 1.0e-6
        end
        if haskey(config, "css")
            confirm = config["css"]["confirm_nonlinear_tolerance"]
            expected_confirm = fp ? tolerance : startswith(file, "x1_tc_") ? 1.0e-8 : 1.0e-6
            @test confirm == expected_confirm
        end
    end
    entries = TOML.parsefile(joinpath(directory, "run_list", "x1_runs.toml"))["x1_runs"]
    # As the committed configs: 86 since set TRF (plan amendment of 2026-12-23, Sec. 6.1; Q2 (a)).
    @test length(entries) == 86
    # Every run is decided, so every entry names its script and committed config, and no
    # run at T* is left as a comment naming its FP twin, nor does the header introduce such
    # a list.
    @test all(entry -> haskey(entry, "script") && haskey(entry, "config"), entries)
    @test all(entry -> haskey(entry, "nonlinear_tolerance"), entries)
    run_list_lines = readlines(joinpath(directory, "run_list", "x1_runs.toml"))
    @test !any(line -> occursin("one of x1_fp_", line), run_list_lines)
    @test !any(line -> occursin("costed once, as that FP run", line), run_list_lines)
    fp_entries = filter(entry -> startswith(entry["stem"], "x1_fp_"), entries)
    @test length(fp_entries) == 15
    # Plan Sec. 2.3: the 5 FP runs at T* are members of BN, CN (both routes), TN and CC;
    # the FP runs at the other tolerances belong to FP alone.
    at_T_star = filter(entry -> entry["nonlinear_tolerance"] == 1.0e-6, fp_entries)
    @test length(at_T_star) == 5
    @test all(entry -> entry["sets"][1] == "FP" && length(entry["sets"]) >= 2, at_T_star)
    @test all(entry -> entry["sets"] == ["FP"], filter(entry -> entry["nonlinear_tolerance"] != 1.0e-6, fp_entries))
    @test issubset(["BN", "CN", "TN", "CC"], unique(vcat([entry["sets"] for entry in at_T_star]...)))
end

# ---- T6-1 of docs/plans/mpc-official-runs-tests.md, item 1 (Table 6 reproduction at the seen
# rows; plan docs/plans/mpc-official-runs.md Sec. 6.1 as amended 2026-12-23). T6-1 (a) is the
# count of 86 (Q2 (a)) in EB22 and M22 above. Expected configs and batch members are read from the level
# file, the run list and experiments/configs/x1_report.toml; none is typed from program output.

"""
    without_entries(config::AbstractDict, removed::AbstractVector{<:Pair}) -> Dict{String, Any}

A copy of the parsed `config` without the entries `table => key` in `removed`.
"""
function without_entries(config::AbstractDict, removed::AbstractVector{<:Pair})
    copy_ = deepcopy(Dict{String, Any}(config))
    for (table, key) in removed
        delete!(copy_[table], key)
    end
    return copy_
end

"""
    batch_members(path::AbstractString) -> Vector{Dict{String, Any}}

The members of every phase of the batch config at `path`, in order.
"""
batch_members(path::AbstractString) = [member for phase in TOML.parsefile(path)["phases"] for member in phase["members"]]

"""
    set_levels(levels::AbstractDict, name::AbstractString, point::AbstractString, route::AbstractString) -> Vector{Tuple}

The levels `(ncells, max_dt in s)` of the level file's set `name` that run on `route` at
`point`, in the set's order.
"""
function set_levels(levels::AbstractDict, name::AbstractString, point::AbstractString, route::AbstractString)
    set = only(filter(s -> s["name"] == name, levels["sets"]))
    return [
        (level["ncells"], level["max_dt"]) for level in set["levels"]
            if point in get(level, "points", get(set, "points", String[])) && route in get(level, "routes", get(set, "routes", String[]))
    ]
end

"""
    table6_007_run_keys(report::AbstractDict, levels::AbstractDict) -> Dict{String, Tuple}

The level `(ncells, max_dt in s, nonlinear_tolerance)` of each run ID of the 0.07 bar entries of
the parsed `x1_report.toml` that plan Sec. 6.1 as amended 2026-12-23 reruns (Q1 (i) (c)):
`[[sequences]]` TN, TT and TTF and `[[tolerance_sets]]` FP_newton_table6. The report config's
rule (its header) is that a list takes, coarse to fine, the levels of the set named in its
comment: TN and TT their sets' levels at T*; TTF the shared run, TT's finest level, then set
CTF's levels at the 0.07 bar point (W8b Q1; D018); FP_newton_table6 the FP level at that point
at FP's tolerances, loosest first. A run shared between entries must get one level.
"""
function table6_007_run_keys(report::AbstractDict, levels::AbstractDict)
    point, route, T_star = "table6_007", "newton", levels["T_star"]
    sequence = (name::AbstractString) -> only(filter(s -> s["name"] == name, report["sequences"]))["runs"]
    assigned = Pair{String, Tuple}[]
    for name in ("TN", "TT")
        runs, levels_ = sequence(name), set_levels(levels, name, point, route)
        @test length(runs) == length(levels_)
        append!(assigned, [run => (level..., T_star) for (run, level) in zip(runs, levels_)])
    end
    ttf, fine = sequence("TTF"), [last(set_levels(levels, "TT", point, route)); set_levels(levels, "CTF", point, route)]
    @test length(ttf) == length(fine)
    append!(assigned, [run => (level..., T_star) for (run, level) in zip(ttf, fine)])
    floor_runs = only(filter(s -> s["name"] == "FP_newton_table6", report["tolerance_sets"]))["runs"]
    fp = only(filter(s -> s["name"] == "FP", levels["sets"]))
    fp_level = only(set_levels(levels, "FP", point, route))
    @test length(floor_runs) <= length(fp["tolerances"])
    append!(assigned, [run => (fp_level..., tolerance) for (run, tolerance) in zip(floor_runs, fp["tolerances"])])
    keys_ = Dict{String, Tuple}()
    for (run, key) in assigned
        @test get!(keys_, run, key) == key
    end
    return keys_
end

@testset "T6-1 (b): each TRF config at 0.02 bar is TR's (400, 1/8 s) config, and the one at 0.07 bar X1's (400, 1/16 s) CTF config, with only max_dt and first_dt changed [plan Sec. 6.1, Method bullet 2, amended 2026-12-23; Q2 (a); level file first_dt_factor]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    levels = TOML.parsefile(joinpath(root, "tools", "x1_levels.toml"))
    directory = joinpath(root, "experiments", "configs", "x1")
    trf_all = sort!(filter(name -> startswith(name, "x1_trf_") && endswith(name, ".toml"), readdir(directory)))
    @test length(trf_all) == 4
    trf = filter(name -> endswith(name, "_pl0.02bar.toml"), trf_all)
    @test length(trf) == 3
    step = ["numerics" => "max_dt", "numerics" => "first_dt"]
    tr = without_entries(TOML.parsefile(joinpath(directory, "x1_tr_newton_n400_dt8_pl0.02bar.toml")), step)
    max_dts = Float64[]
    @testset "$file" for file in trf
        config = TOML.parsefile(joinpath(directory, file))
        @test without_entries(config, step) == tr
        max_dt = config["numerics"]["max_dt"]
        push!(max_dts, max_dt)
        @test config["numerics"]["first_dt"] == levels["first_dt_factor"] * max_dt
        # An exact binary fraction: significand 1.
        @test significand(max_dt) == 1
    end
    # The three levels the amendment adds at 0.02 bar: 1/16, 1/32 and 1/64 s at N = 400.
    @test Set(max_dts) == Set([1 / 16, 1 / 32, 1 / 64])
    # Q2 (a): the fourth run of the 0.07 bar TTF, X1's 1/16 s config there at 1/64 s.
    at_007 = only(setdiff(trf_all, trf))
    config = TOML.parsefile(joinpath(directory, at_007))
    ctf = without_entries(TOML.parsefile(joinpath(directory, "x1_ctf_newton_n400_dt16_pl0.07bar.toml")), step)
    @test without_entries(config, step) == ctf
    @test config["numerics"]["max_dt"] == 1 / 64
    @test config["numerics"]["first_dt"] == levels["first_dt_factor"] * config["numerics"]["max_dt"]
    @test config["case"]["P_L"] == levels["points"]["table6_007"]["P_L"]
end

@testset "T6-1 (c): TRF's 1/16 and 1/32 s configs have the numerics of X1's fine steps at 0.07 bar, P_L aside [plan Sec. 6.1, Method line; D018]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    points = TOML.parsefile(joinpath(root, "tools", "x1_levels.toml"))["points"]
    directory = joinpath(root, "experiments", "configs", "x1")
    for k in (16, 32)
        trf = TOML.parsefile(joinpath(directory, "x1_trf_newton_n400_dt$(k)_pl0.02bar.toml"))
        ctf = TOML.parsefile(joinpath(directory, "x1_ctf_newton_n400_dt$(k)_pl0.07bar.toml"))
        @test without_entries(trf, ["case" => "P_L"]) == without_entries(ctf, ["case" => "P_L"])
        @test (trf["case"]["P_L"], ctf["case"]["P_L"]) == (points["table6_002"]["P_L"], points["table6_007"]["P_L"])
    end
end

@testset "T6-1 (d): the committed batch x1_trf/batch.toml holds the TR and TRF runs at 0.02 bar, each once, at concurrency 1 [plan Sec. 6.1 bullet 2, amended 2026-12-23; level file per-set batches; x1_tw precedent]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    P_L = TOML.parsefile(joinpath(root, "tools", "x1_levels.toml"))["points"]["table6_002"]["P_L"]
    entries = TOML.parsefile(joinpath(root, "experiments", "configs", "x1", "run_list", "x1_runs.toml"))["x1_runs"]
    expected = Set(
        entry["config"] for entry in entries
            if !isempty(intersect(entry["sets"], ["TR", "TRF"])) && entry["parameter_set"] == "table6" && get(entry, "P_L", nothing) == P_L
    )
    path = joinpath(root, "experiments", "configs", "x1_trf", "batch.toml")
    members = batch_members(path)
    configs = [member["config"] for member in members]
    @test Set(configs) == expected
    @test allunique(configs)
    @test all(member -> member["script"] == "experiments/css_cycle.jl" && member["replicates"] == 1, members)
    @test all(config -> TOML.parsefile(joinpath(root, config))["case"]["P_L"] == P_L, configs)
    # One run at a time, as set TR's and TW's batches (test list, "Recorded without asking").
    @test [phase["concurrency"] for phase in TOML.parsefile(path)["phases"]] == [1]
end

@testset "T6-1 (e), an addition to the test list: the committed batch x1_table6_007/batch.toml reruns X1's 0.07 bar configs of TN, TT, TTF and FP_newton_table6, without the TC twins [plan Sec. 6.1, Method bullet 1 amended 2026-12-23; Q1 (i) (c), Q1 (ii) (b)]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    levels = TOML.parsefile(joinpath(root, "tools", "x1_levels.toml"))
    report = TOML.parsefile(joinpath(root, "experiments", "configs", "x1_report.toml"))
    P_L = levels["points"]["table6_007"]["P_L"]
    entries = TOML.parsefile(joinpath(root, "experiments", "configs", "x1", "run_list", "x1_runs.toml"))["x1_runs"]
    run_keys = table6_007_run_keys(report, levels)
    # The run list entry of each level: a Newton run at the 0.07 bar row itself (no departures,
    # so not the MPC point), confirmed at its own tolerance (so not a TC run).
    config_of = (key::Tuple) -> only(
        entry["config"] for entry in entries
            if entry["kind"] == "css" && get(entry, "P_L", nothing) == P_L && !haskey(entry, "departures") &&
            (entry["ncells"], entry["max_dt"], entry["nonlinear_tolerance"]) == key &&
            entry["confirm_nonlinear_tolerance"] == entry["nonlinear_tolerance"]
    )
    expected = Set(config_of(key) for key in values(run_keys))
    @test length(expected) == length(run_keys)
    path = joinpath(root, "experiments", "configs", "x1_table6_007", "batch.toml")
    members = batch_members(path)
    configs = [member["config"] for member in members]
    @test Set(configs) == expected
    @test allunique(configs)
    @test all(member -> member["script"] == "experiments/css_cycle.jl" && member["replicates"] == 1, members)
    # Q1 (ii) (b): the Newton-plain twins TC_plant and TC_finest are left out.
    @test !any(config -> startswith(basename(config), "x1_tc_"), configs)
    @test [phase["concurrency"] for phase in TOML.parsefile(path)["phases"]] == [1]
end

@testset "T6-1 (f), an addition to the test list: the committed batch x1_table6_007_dt64/batch.toml holds TRF's 0.07 bar run and the identity rerun of the shared (400, 1/8 s) run at 0.07 bar, which is that run's config with only [convergence_log] added [test list item 1, Q2 (a), Q6 (b), 2026-12-26; x1_itconv precedent]" begin
    root = pkgdir(CO2CaptureAdsorptionModels)
    P_L = TOML.parsefile(joinpath(root, "tools", "x1_levels.toml"))["points"]["table6_007"]["P_L"]
    entries = TOML.parsefile(joinpath(root, "experiments", "configs", "x1", "run_list", "x1_runs.toml"))["x1_runs"]
    trf_007 = only(
        entry["config"] for entry in entries
            if "TRF" in entry["sets"] && entry["parameter_set"] == "table6" && get(entry, "P_L", nothing) == P_L
    )
    shared = "experiments/configs/x1/x1_fp_newton_n400_dt8_tol1e-6_pl0.07bar.toml"
    identity = "experiments/configs/x1_table6_007_dt64/x1_fp_newton_n400_dt8_tol1e-6_pl0.07bar_identity.toml"
    path = joinpath(root, "experiments", "configs", "x1_table6_007_dt64", "batch.toml")
    members = batch_members(path)
    @test [member["config"] for member in members] == [trf_007, identity]
    @test all(member -> member["script"] == "experiments/css_cycle.jl" && member["replicates"] == 1, members)
    @test [phase["concurrency"] for phase in TOML.parsefile(path)["phases"]] == [1]
    # The shared run: (400, 1/8 s) at 0.07 bar and T* = 1e-6 (M22), the run every bar uses.
    numerics = TOML.parsefile(joinpath(root, shared))["numerics"]
    @test (numerics["ncells"], numerics["max_dt"], numerics["nonlinear_tolerance"]) == (400, 1 / 8, 1.0e-6)
    @test TOML.parsefile(joinpath(root, shared))["case"]["P_L"] == P_L
    config = TOML.parsefile(joinpath(root, identity))
    log = pop!(config, "convergence_log")
    @test config == TOML.parsefile(joinpath(root, shared))
    @test Set(keys(log)) == Set(["window", "kept_run"])
    # A run ID of css_cycle.jl at the item 1 commit of the 17 runs, a plain directory name.
    @test occursin(r"^css_cycle_\d{8}T\d{6}\.\d{3}Z_1b76617$", log["kept_run"])
end
