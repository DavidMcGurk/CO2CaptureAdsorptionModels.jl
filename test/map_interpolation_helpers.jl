# Fixtures of the interpolation-check tests (test/map_interpolation_configs.jl, MI1-MI5;
# test/map_interpolation_report.jl, MI6-MI8): a synthetic 3 x 3 map snapshot with
# binary-fraction values, so that every interpolated decision is exact in floating point, a
# design naming it, and for the report a throwaway repository with the tool's configs of that
# design and a results root with a launcher batch of fabricated css_cycle runs, all under
# directories the caller makes with mktempdir(). Holds no test sets.
using CO2CaptureAdsorptionModels
using CO2CaptureAdsorptionModels: USS_MAP_HEADER, USS_MAP_TARGETS, USS_MAP_TARGET_COLUMNS, uss_map_column
using SHA: sha256
using TOML

@isdefined(call_sandbox) || include("sandbox.jl")
@isdefined(ri_write_toml) || include("report_inputs_helpers.jl")
@isdefined(test_repository) || include("runs_helpers.jl")

if !@isdefined(MI_REPOSITORY)
    const MI_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
    const MI_DESIGN = joinpath(MI_REPOSITORY, "tools", "map_interpolation_design.toml")
    const MI_COMMITTED = joinpath(MI_REPOSITORY, "experiments", "configs", "map_interpolation")
    const MI_TEMPLATE = joinpath(MI_REPOSITORY, "experiments", "configs", "iso_purity", "c2a", "cell_y1_f4_p4.toml")
    const MI_REPORT_SCRIPT = joinpath(MI_REPOSITORY, "experiments", "map_interpolation_report.jl")
    const MI_SMOKE = joinpath(MI_REPOSITORY, "experiments", "configs", "map_interpolation_report_smoke.toml")
    const MI_TOOL = Module(gensym(:map_interpolation_configs))
    Base.include(MI_TOOL, joinpath(MI_REPOSITORY, "tools", "map_interpolation_configs.jl"))
    # The synthetic map: axes, and per node (i, j) its decision, chosen P_I level and purity.
    const MI_Y = [0.125, 0.25, 0.375]
    const MI_F = [0.5, 0.75, 1.0]
    const MI_TARGETS = Dict("t1" => 0.875, "t2" => 0.8125)
    # The one M3 pair of the synthetic jumps.csv, two levels apart.
    const MI_PAIR = ("y1_f2", "y2_f2")
end

"""
    mi_t_ads(target::AbstractString, i::Integer, j::Integer) -> Float64

The synthetic map's t_ads (s) at node (i, j) for `target`: whole seconds, so that bilinear
weights of 1/4, 1/2 and 3/4 give exact results.
"""
mi_t_ads(target::AbstractString, i::Integer, j::Integer) = 64.0 + 4i + j + (target == "t2" ? 8 : 0)

"""
    mi_P_I(target::AbstractString, i::Integer, j::Integer) -> Float64

The synthetic map's P_I (Pa) at node (i, j) for `target`, a whole multiple of 1024 Pa.
"""
mi_P_I(target::AbstractString, i::Integer, j::Integer) = 40960.0 + 1024 * (i + 2j) + (target == "t2" ? 2048 : 0)

"""
    mi_level(i::Integer, j::Integer) -> Int

The synthetic chosen P_I level at node (i, j): 3 at the centre node y2_f2, 1 elsewhere.
"""
mi_level(i::Integer, j::Integer) = (i, j) == (2, 2) ? 3 : 1

"""
    mi_map_Pu(target::AbstractString) -> Float64

The synthetic map's purity (1) at every node for `target`: the target plus 1/64.
"""
mi_map_Pu(target::AbstractString) = MI_TARGETS[target] + 1 / 64

"""
    mi_snapshot!(directory::AbstractString; t2_pending::Bool = false, map_run::AbstractString = "iso_purity_report_mi") -> String

Write the synthetic map.csv (in plan Sec. 10's format, with a comment line), diagnostics.csv,
jumps.csv and snapshot.toml into `directory`; return it. With `t2_pending`, the t2 columns
of map.csv and the t2 levels of diagnostics.csv are empty.
"""
function mi_snapshot!(directory::AbstractString; t2_pending::Bool = false, map_run::AbstractString = "iso_purity_report_mi")
    mkpath(directory)
    lines = ["# synthetic map of the interpolation-check tests", join(USS_MAP_HEADER, ',')]
    for i in 1:3, j in 1:3
        fields = Any["y$(i)_f$(j)", MI_Y[i], MI_F[j]]
        for t in USS_MAP_TARGETS, name in USS_MAP_TARGET_COLUMNS
            if t == "t2" && t2_pending
                push!(fields, "")
            else
                value = Dict(
                    "Pu_target" => MI_TARGETS[t], "t_ads" => mi_t_ads(t, i, j), "P_I" => mi_P_I(t, i, j), "Re" => 0.5,
                    "Pu" => mi_map_Pu(t), "Re_resolution" => 0.0,
                )
                push!(fields, get(value, name, false))
            end
        end
        push!(fields, t2_pending)
        push!(lines, join(string.(fields), ','))
    end
    write(joinpath(directory, "map.csv"), join(lines .* "\n"))
    diagnostics = ["node,target,P_I_level"; ["y$(i)_f$(j),$t,$(t == "t2" && t2_pending ? "" : mi_level(i, j))" for i in 1:3 for j in 1:3 for t in USS_MAP_TARGETS]]
    write(joinpath(directory, "diagnostics.csv"), join(diagnostics .* "\n"))
    a, b = MI_PAIR
    jumps = ["target,node,neighbour"; ["$t,$x,$y" for t in USS_MAP_TARGETS for (x, y) in ((a, b), (b, a))]]
    write(joinpath(directory, "jumps.csv"), join(jumps .* "\n"))
    sha = Dict(name => bytes2hex(open(sha256, joinpath(directory, name))) for name in ("map.csv", "diagnostics.csv", "jumps.csv"))
    ri_write_toml(joinpath(directory, "snapshot.toml"), Dict{String, Any}("map_run" => map_run, "commit" => "0"^40, "sha256" => sha))
    return directory
end

"""
    mi_design!(directory::AbstractString; t2_pending::Bool = false, edits::AbstractDict = Dict{String, Any}()) -> String

Write the synthetic snapshot (`mi_snapshot!`) and a design naming it, the real C2a template
and an output directory, all by absolute path, under `directory`; `edits` replaces entries
of `[points]`. Returns the design's path.
"""
function mi_design!(directory::AbstractString; t2_pending::Bool = false, edits::AbstractDict = Dict{String, Any}())
    snapshot = mi_snapshot!(joinpath(directory, "snapshot"); t2_pending)
    points = merge(Dict{String, Any}("full_targets" => ["t2"], "jump_targets" => ["t1", "t2"], "jump_weights" => [0.25, 0.5, 0.75]), edits)
    design = Dict{String, Any}(
        "map_run" => "iso_purity_report_mi", "snapshot_dir" => snapshot, "template" => MI_TEMPLATE,
        "config_dir" => "experiments/configs/map_interpolation", "points" => points, "batch" => Dict{String, Any}("concurrency" => 4),
    )
    return ri_write_toml(joinpath(directory, "map_interpolation_design.toml"), design)
end

"""
    mi_generate(design::AbstractString) -> String

The tool's configs of the design at `design`, written into a new temporary directory; return it.
"""
function mi_generate(design::AbstractString)
    output = joinpath(mktempdir(), "map_interpolation")
    Base.invokelatest(sandbox_global(MI_TOOL, :main), design, output)
    return output
end

"""
    mi_files(directory::AbstractString) -> Dict{String, Vector{UInt8}}

Every file directly in `directory`, by name, with its bytes.
"""
mi_files(directory::AbstractString) = Dict(name => read(joinpath(directory, name)) for name in readdir(directory))

"""
    mi_index(directory::AbstractString) -> Vector{Dict{String, String}}

The rows of index.csv in `directory`, by column name, as text.
"""
function mi_index(directory::AbstractString)
    lines = readlines(joinpath(directory, "index.csv"))
    header = split(first(lines), ',')
    return [Dict(String(h) => String(f) for (h, f) in zip(header, split(l, ','; keepempty = true))) for l in lines[2:end]]
end

"""
    mi_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws, or "" if it throws none.
"""
function mi_refusal(f::Function)
    try
        f()
    catch error
        error isa ArgumentError && return error.msg
        rethrow()
    end
    return ""
end

"""
    mi_delta(point::AbstractDict) -> Float64

The purity offset (1) from the target of the fabricated run of an index.csv `point`: at a
node, the map's purity (target + 1/64), less 1/256 at node_t2_y1_f1; exactly on the target at
edge_t2_y1_f1_y1_f2; at another point between nodes on the same P_I level, +1/128; on an M3 pair, −1/16; elsewhere between nodes two levels apart,
−1/32.
"""
function mi_delta(point::AbstractDict)
    point["kind"] == "node" && return point["name"] == "node_t2_y1_f1" ? 1 / 64 - 1 / 256 : 1 / 64
    point["name"] == "edge_t2_y1_f1_y1_f2" && return 0.0
    point["jump_pair"] == "true" && return -1 / 16
    return point["P_I_level_step"] == "0" ? 1 / 128 : -1 / 32
end

"""
    mi_report_fixture!(directory::AbstractString; runs::Function = (name, record) -> record) -> NamedTuple{(:root, :repository, :config, :index, :run_ids, :commit)}

The report fixture under `directory`: the tool's configs of the synthetic design committed
with the synthetic map.csv to a throwaway repository at the smoke config's paths; a results
root with the smoke config's batch and one css_cycle run per point (Pu = target +
`mi_delta`, recovery 1/2, converged except centre_t2_y1_f1, frozen false, fallback none except
`cap` at edge_t2_y2_f3_y3_f3). `runs(name,
record)` may edit each run's record (`provenance`, `config`, `converged`, `fallback`, `frozen`, `member`, or
`skip = true` to leave the run out of the batch) before it is written. Returns the paths, the
index rows, each written run's ID by point name and the runs' commit.
"""
function mi_report_fixture!(directory::AbstractString; runs::Function = (name::AbstractString, record::AbstractDict) -> record)
    design = mi_design!(joinpath(directory, "design"))
    generated = mi_generate(design)
    index = mi_index(generated)
    smoke = TOML.parsefile(MI_SMOKE)
    repository = test_repository(mkpath(joinpath(directory, "repository")))
    config_dir = joinpath(repository, dirname(smoke["inputs"]["index"]))
    mkpath(config_dir)
    foreach(name -> cp(joinpath(generated, name), joinpath(config_dir, name)), readdir(generated))
    map_path = joinpath(repository, smoke["inputs"]["map"])
    mkpath(dirname(map_path))
    cp(joinpath(dirname(design), "snapshot", "map.csv"), map_path)
    test_git(repository, ["add", "."])
    test_git(repository, ["commit", "-q", "-m", "inputs"])

    root = mkpath(joinpath(directory, "results"))
    batch_id = smoke["batch"]["id"]
    commit = "abcdef0" * "0"^33
    members = Dict{String, Any}[]
    run_ids = Dict{String, String}()
    for (k, point) in enumerate(index)
        name = point["name"]
        label = name * "-r1"
        id = "css_cycle_20261224T10$(lpad(k, 4, '0')).000Z_mitest"
        record = Dict{String, Any}(
            "provenance" => ri_provenance(label; commit, batch = batch_id), "config" => read(joinpath(generated, "$name.toml")),
            "converged" => name != "centre_t2_y1_f1", "fallback" => name == "edge_t2_y2_f3_y3_f3" ? "cap" : "none",
            "frozen" => "false", "member" => ri_launcher_member(label, id), "skip" => false,
        )
        record = runs(name, record)
        record["skip"] && continue
        run_directory = ri_run(root, id, record["provenance"])
        write(joinpath(run_directory, "config.toml"), record["config"])
        Pu = parse(Float64, point["Pu_target"]) + mi_delta(point)
        write(joinpath(run_directory, "performance.csv"), "cycle,purity,recovery\n0,$(repr(Pu)),0.5\n1,0.25,0.25\n")
        write(
            joinpath(run_directory, "css.csv"),
            "phase,index,cycle,cycle_change,ministeps,report_steps,converged,iterations,frozen,fallback\n" *
                "history,1,,0.5,,,,,,\nsteady,,0,1.0e-10,100,100,$(record["converged"]),7,$(record["frozen"]),$(record["fallback"])\n",
        )
        push!(members, record["member"])
        run_ids[name] = id
    end
    ri_launcher_batch(root, batch_id, members; commit)
    return (; root, repository, config = MI_SMOKE, index, run_ids, commit)
end

"""
    mi_report(paths::NamedTuple) -> String

Run the report's `main` on the fixture `paths` (`mi_report_fixture!`) with the isolated git
environment of the run tests and RESULTS_ROOT set to the fixture's results root (the default
root of `main`), and return the run directory.
"""
function mi_report(paths::NamedTuple)
    main = sandbox_global(shared_sandbox(MI_REPORT_SCRIPT), :main)
    return withenv(
        () -> Base.invokelatest(main, paths.config; repository = paths.repository), TEST_GIT_ENV..., "RESULTS_ROOT" => paths.root,
    )
end

"""
    mi_table(directory::AbstractString, name::AbstractString) -> Vector{Dict{String, String}}

The rows of the output CSV `name` of the report run `directory`, with the shared report reader.
"""
mi_table(directory::AbstractString, name::AbstractString) =
    Base.invokelatest(sandbox_global(shared_sandbox(MI_REPORT_SCRIPT), :read_table), joinpath(directory, name))

"""
    mi_report_runs(root::AbstractString) -> Vector{String}

The report run directories under the results root `root`.
"""
mi_report_runs(root::AbstractString) = filter(name -> startswith(name, "map_interpolation_report_"), readdir(root))
