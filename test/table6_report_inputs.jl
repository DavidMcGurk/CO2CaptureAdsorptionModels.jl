# Test T6-13 of item 1 of docs/plans/mpc-official-runs-tests.md (Table 6 reproduction at the
# seen rows, plan docs/plans/mpc-official-runs.md Sec. 6.1; section E2, the snapshot tool):
# tools/table6_report_inputs.jl `snapshot` reads the three kept batches named in
# tools/table6_report_design.toml, their member runs, the X1 runs in the same positions and
# the identity rerun under a results root, and writes the tracked snapshot
# tools/table6_report_inputs.toml; `configs` writes experiments/configs/table6_report.toml
# from tracked files only. T6-5 (test/haghpanah2013/table6_gap_report.jl) checks what that
# config means.
#
# The synthetic results roots are built from tracked files: the committed batch files and
# run configs, the design's batch IDs and labels, x1_report.toml's X1 run IDs, and the kept
# run ID that the identity rerun's committed config names. Provenance is fabricated (commits
# "a"^40, "b"^40 and "c"^40). No run ID is typed into this file; everything is written
# under mktempdir(). No Mocca, no simulation.
using CO2CaptureAdsorptionModels
using SHA: sha256
using Test
using TOML: TOML

@isdefined(call_sandbox) || include("sandbox.jl")

const T6S_REPOSITORY = pkgdir(CO2CaptureAdsorptionModels)
const T6S_TOOL_PATH = joinpath(T6S_REPOSITORY, "tools", "table6_report_inputs.jl")
const T6S_DESIGN = joinpath(T6S_REPOSITORY, "tools", "table6_report_design.toml")
const T6S_SNAPSHOT = joinpath(T6S_REPOSITORY, "tools", "table6_report_inputs.toml")
const T6S_CONFIG = joinpath(T6S_REPOSITORY, "experiments", "configs", "table6_report.toml")
const T6S_X1 = joinpath(T6S_REPOSITORY, "experiments", "configs", "x1_report.toml")
# Fabricated commits: the 17 runs' two batches, the dt64 batch, the X1 runs.
const T6S_RERUN_COMMIT = "a"^40
const T6S_ADDED_COMMIT = "b"^40
const T6S_X1_COMMIT = "c"^40
# The result files identity.csv compares (experiments/css_cycle.jl CSS_RESULT_FILES).
const T6S_IDENTITY_FILES = ["performance.csv", "css.csv", "step_end_profiles.csv", "bed_end_flows.csv"]
const T6S_TIMING_HEADER = "index,wall_s,compile_s,recompile_s,gc_s,bytes,ministeps,report_steps,maxrss_bytes"

# The tool is included on first use, so that each test set reports its own failure.
@isdefined(T6S_TOOL) || (const T6S_TOOL = Ref{Union{Nothing, Module}}(nothing))

"""
    t6s_tool() -> Module

The module with tools/table6_report_inputs.jl included, built on the first call.
"""
function t6s_tool()
    if T6S_TOOL[] === nothing
        tool = Module(gensym(:table6_report_inputs))
        Base.include(tool, T6S_TOOL_PATH)
        T6S_TOOL[] = tool
    end
    return T6S_TOOL[]
end

"""
    t6s_call(name::Symbol, args::Any...) -> Any

Call the tool's function `name` with `args` in the latest world.
"""
t6s_call(name::Symbol, args::Any...) = call_sandbox(t6s_tool(), name, args...)

"""
    t6s_sha256(path::AbstractString) -> String

The SHA-256 of the bytes of the file at `path`, in hexadecimal.
"""
t6s_sha256(path::AbstractString) = bytes2hex(open(sha256, path))

"""
    t6s_parsed_sha256(path::AbstractString) -> String

The SHA-256 of the TOML file at `path` as parsed and printed with sorted keys: the plan's
definition of `config_parsed_sha256`, computed here independently of the tool.
"""
t6s_parsed_sha256(path::AbstractString) = bytes2hex(sha256(sprint(io -> TOML.print(io, TOML.parsefile(path); sorted = true))))

"""
    t6s_toml(path::AbstractString, data::AbstractDict) -> String

Write `data` as TOML with sorted keys to `path`, making its directory; return `path`.
"""
function t6s_toml(path::AbstractString, data::AbstractDict)
    mkpath(dirname(path))
    open(io -> TOML.print(io, data; sorted = true), path, "w")
    return path
end

"""
    t6s_edit(path::AbstractString, change::Function) -> String

Parse the TOML file at `path`, apply `change` to the parsed record and write it back.
"""
function t6s_edit(path::AbstractString, change::Function)
    record = TOML.parsefile(path)
    change(record)
    return t6s_toml(path, record)
end

"""
    t6s_members(committed::AbstractString) -> Vector{NamedTuple}

The members of the committed launcher batch file `committed` (repository-relative), one per
replicate, with the launcher's label (the config's stem and `-r<replicate>`), config and
script.
"""
function t6s_members(committed::AbstractString)
    batch = TOML.parsefile(joinpath(T6S_REPOSITORY, committed))
    return [
        (; label = splitext(basename(member["config"]))[1] * "-r$k", config = member["config"], script = member["script"])
            for phase in batch["phases"] for member in phase["members"] for k in 1:member["replicates"]
    ]
end

"""
    t6s_timing(path::AbstractString, wall::Real; ministeps::AbstractVector{<:Integer} = [12, 7, 7]) -> String

Write a timing.csv of one row per entry of `ministeps` (also its report_steps), with wall
times (s) `wall` times the row number, to `path`.
"""
function t6s_timing(path::AbstractString, wall::Real; ministeps::AbstractVector{<:Integer} = [12, 7, 7])
    rows = ["$(k - 1),$(wall * k),0.5,0.0,0.1,1000,$(m),$(m),2000" for (k, m) in enumerate(ministeps)]
    write(path, join([T6S_TIMING_HEADER; rows], "\n") * "\n")
    return path
end

"""
    t6s_fixture() -> NamedTuple

A synthetic results root for the committed design (T6-13 (a)): the design's three batches as
launcher batches whose `config.toml` is the committed batch file's bytes, with a top-level
`commit` ("a"^40, or "b"^40 for the identity rerun's batch); one run per member with the
committed config's bytes and fabricated provenance; the kept run under the ID the identity
rerun's committed config names (the member whose config parses equal to it without
`[convergence_log]`); `identity.csv` (every file `true`) and timing.csv files with equal
step columns and different wall times; and the X1 runs of the design's `x1_entries` under
x1_report.toml's IDs, each the committed config with its first comment line changed and
commit "c"^40, except TN's first, whose `max_dt` is also changed.
"""
function t6s_fixture()
    design = TOML.parsefile(T6S_DESIGN)
    x1 = TOML.parsefile(T6S_X1)
    root = mktempdir()
    identity_batch, identity_label = design["identity"]["batch"], design["identity"]["label"]
    members = Dict(b["batch"] => t6s_members(b["committed"]) for b in design["batches"])
    identity_member = only(m for m in members[identity_batch] if m.label == identity_label)
    identity_config = TOML.parsefile(joinpath(T6S_REPOSITORY, identity_member.config))
    kept = identity_config["convergence_log"]["kept_run"]
    kept_config = delete!(deepcopy(identity_config), "convergence_log")
    run_of, commit_of, batch_of, config_of = (Dict{String, String}() for _ in 1:4)
    n_runs = 0
    for b in design["batches"]
        id = b["batch"]
        commit = id == identity_batch ? T6S_ADDED_COMMIT : T6S_RERUN_COMMIT
        mkpath(joinpath(root, id))
        cp(joinpath(T6S_REPOSITORY, b["committed"]), joinpath(root, id, "config.toml"))
        records = Dict{String, Any}[]
        for m in members[id]
            run = if id != identity_batch && TOML.parsefile(joinpath(T6S_REPOSITORY, m.config)) == kept_config
                kept
            else
                # Decreasing, so that run-ID order is not design order (T6-13 (b)).
                n_runs += 1
                "css_cycle_fixture_$(lpad(100 - n_runs, 3, '0'))"
            end
            run_of[m.label], commit_of[m.label], batch_of[m.label], config_of[m.label] = run, commit, id, m.config
            directory = mkpath(joinpath(root, run))
            cp(joinpath(T6S_REPOSITORY, m.config), joinpath(directory, "config.toml"))
            t6s_toml(
                joinpath(directory, "provenance.toml"), Dict{String, Any}(
                    "commit" => commit, "dirty" => false, "on_origin_main" => true, "start_time" => "2026-12-25T10:00:00.000Z",
                    "end_time" => "2026-12-25T11:00:00.000Z", "run_label" => m.label, "manifest_sha256" => "manifest-" * m.label,
                    "batch" => id, "seed" => 1,
                ),
            )
            push!(
                records, Dict{String, Any}(
                    "label" => m.label, "config" => m.config, "script" => m.script, "run_directory" => "/elsewhere/results/" * run,
                    "exitcode" => 0, "termsignal" => 0, "timed_out" => false, "phase" => 1, "replicate" => 1,
                ),
            )
        end
        t6s_toml(
            joinpath(root, id, "batch.toml"),
            Dict{String, Any}("batch" => id, "commit" => commit, "failed" => false, "problems" => Any[], "members" => records),
        )
    end
    count(==(kept), collect(values(run_of))) == 1 || error("the fixture finds $(count(==(kept), collect(values(run_of)))) kept runs, not 1")
    identity_run = run_of[identity_label]
    write(joinpath(root, identity_run, "identity.csv"), "file,kept_run,identical\n" * join(["$file,$kept,true\n" for file in T6S_IDENTITY_FILES]))
    t6s_timing(joinpath(root, identity_run, "timing.csv"), 2.0)
    t6s_timing(joinpath(root, kept, "timing.csv"), 1.0)
    entries = Dict(e["name"] => e for e in design["entries"])
    x1_runs = Dict{String, Vector{String}}()
    x1_config = Dict{String, String}()
    x1_changed = ""
    "TN" in design["x1_entries"] || error("the fixture changes max_dt in TN's first X1 run, but TN is not among the x1_entries")
    for name in design["x1_entries"]
        e = entries[name]
        x1_runs[name] = only(t for t in x1[e["kind"]] if t["name"] == name)["runs"]
        for (k, x1_run) in enumerate(x1_runs[name])
            haskey(x1_config, x1_run) && continue
            lines = readlines(joinpath(T6S_REPOSITORY, config_of[e["labels"][k]]); keep = true)
            startswith(first(lines), "#") || error("$(config_of[e["labels"][k]]) does not start with a comment line")
            text = "# X1's copy of this config (T6-13 fixture)\n" * join(lines[2:end])
            if name == "TN" && k == 1
                changed = replace(text, r"(?m)^max_dt = \S+" => "max_dt = 0.0625")
                changed != text || error("no max_dt line in $(config_of[e["labels"][k]])")
                text, x1_changed = changed, x1_run
            end
            directory = mkpath(joinpath(root, x1_run))
            x1_config[x1_run] = joinpath(directory, "config.toml")
            write(x1_config[x1_run], text)
            t6s_toml(
                joinpath(directory, "provenance.toml"), Dict{String, Any}(
                    "commit" => T6S_X1_COMMIT, "dirty" => false, "on_origin_main" => true,
                    "start_time" => "2026-12-07T09:00:00.000Z", "end_time" => "2026-12-07T10:00:00.000Z",
                ),
            )
        end
    end
    return (; root, design, run_of, commit_of, batch_of, config_of, kept, identity_run, x1_runs, x1_config, x1_changed)
end

"""
    t6s_design_copy(design::AbstractDict) -> NamedTuple{(:path, :inputs)}

Write `design` to a new temporary directory with its `inputs` (the snapshot's path) in the
same directory; return both paths.
"""
function t6s_design_copy(design::AbstractDict)
    directory = mktempdir()
    copy_ = deepcopy(design)
    copy_["inputs"] = joinpath(directory, "table6_report_inputs.toml")
    path = joinpath(directory, "table6_report_design.toml")
    open(io -> TOML.print(io, copy_), path, "w")
    return (; path, inputs = copy_["inputs"])
end

"""
    t6s_refused(words::AbstractVector{<:AbstractString}; fixture::Function = Returns(nothing), design::Function = Returns(nothing)) -> Bool

Whether `snapshot` refuses a fresh synthetic root changed by `fixture` (called with the
fixture) and a copy of its design changed by `design` with an `ArgumentError` whose message
contains every one of `words`, writing no snapshot file. Logs the outcome otherwise.
"""
function t6s_refused(
        words::AbstractVector{<:AbstractString}; fixture::Function = Returns(nothing), design::Function = Returns(nothing),
    )
    f = t6s_fixture()
    fixture(f)
    d = deepcopy(f.design)
    design(d)
    copy_ = t6s_design_copy(d)
    caught = try
        t6s_call(:snapshot, copy_.path, f.root)
        nothing
    catch exception
        exception
    end
    message = caught === nothing ? "(no error)" : sprint(showerror, caught)
    refused = caught isa ArgumentError && all(word -> occursin(word, message), words) && !isfile(copy_.inputs)
    refused || @info "T6-13 (c): not refused as expected" words message written = isfile(copy_.inputs)
    return refused
end

@testset "T6-13 (a): the snapshot of a synthetic results root holds every fabricated provenance field, the committed configs' byte and parsed hashes, the X1 runs' hashes (parsed equal where only a comment differs), the batches, the input hashes and the identity rerun's files and step counts [answer 2026-12-26 (snapshot; precedent snapshot_inputs); IP4 (d) precedent; open question 1, answer 2026-12-26]" begin
    f = t6s_fixture()
    copy_ = t6s_design_copy(f.design)
    @test t6s_call(:snapshot, copy_.path, f.root) == copy_.inputs
    @test occursin("do not edit", first(readlines(copy_.inputs)))
    @test occursin("tools/table6_report_inputs.jl", first(readlines(copy_.inputs)))
    s = TOML.parsefile(copy_.inputs)
    @test s["design_sha256"] == t6s_sha256(copy_.path)
    @test s["x1_report_sha256"] == t6s_sha256(T6S_X1)
    @test [b["batch"] for b in s["batches"]] == [b["batch"] for b in f.design["batches"]]
    for (b, d) in zip(s["batches"], f.design["batches"])
        @test b["committed"] == d["committed"]
        @test b["config_sha256"] == t6s_sha256(joinpath(T6S_REPOSITORY, d["committed"]))
        @test b["commit"] == (d["batch"] == f.design["identity"]["batch"] ? T6S_ADDED_COMMIT : T6S_RERUN_COMMIT)
    end
    entries = Dict(e["name"] => e for e in f.design["entries"])
    comment_only, changed = 0, 0
    @test length(s["runs"]) == sum(length(e["labels"]) for e in f.design["entries"])
    for r in s["runs"]
        label = entries[r["entry"]]["labels"][r["position"]]
        committed = joinpath(T6S_REPOSITORY, f.config_of[label])
        @test r["label"] == label
        @test r["run"] == f.run_of[label]
        @test r["batch"] == f.batch_of[label]
        @test r["commit"] == f.commit_of[label]
        @test r["dirty"] === false
        @test r["on_origin_main"] === true
        @test r["manifest_sha256"] == "manifest-" * label
        @test r["config"] == f.config_of[label]
        @test r["config_sha256"] == t6s_sha256(committed)
        @test r["config_parsed_sha256"] == t6s_parsed_sha256(committed)
        haskey(f.x1_runs, r["entry"]) && r["position"] <= length(f.x1_runs[r["entry"]]) || continue
        x1_run = f.x1_runs[r["entry"]][r["position"]]
        @test r["x1_run"] == x1_run
        @test r["x1_commit"] == T6S_X1_COMMIT
        @test r["x1_config_sha256"] == t6s_sha256(f.x1_config[x1_run])
        @test r["x1_config_parsed_sha256"] == t6s_parsed_sha256(f.x1_config[x1_run])
        @test r["config_sha256"] != r["x1_config_sha256"]
        if x1_run == f.x1_changed
            changed += 1
            @test r["config_parsed_sha256"] != r["x1_config_parsed_sha256"]
        else
            comment_only += 1
            @test r["config_parsed_sha256"] == r["x1_config_parsed_sha256"]
        end
    end
    @test changed == 1
    @test comment_only > 0
    identity = s["identity"]
    identity_csv = joinpath(f.root, f.identity_run, "identity.csv")
    @test identity["run"] == f.identity_run
    @test identity["label"] == f.design["identity"]["label"]
    @test identity["batch"] == f.design["identity"]["batch"]
    @test identity["commit"] == T6S_ADDED_COMMIT
    @test identity["kept_run"] == f.kept
    @test identity["kept_commit"] == T6S_RERUN_COMMIT
    @test identity["files"] == T6S_IDENTITY_FILES
    @test identity["identical"] === true
    @test identity["steps_identical"] === true
    @test identity["identity_csv_sha256"] == t6s_sha256(identity_csv)
end

@testset "T6-13 (b): each entry's rows, in position order, are the runs batch_run resolves from the design's labels; a label in several entries gives one run; X1 fields exactly at X1's positions, so TTF's fourth row has none [x1_report.toml precedent (run IDs taken from batch.toml by run label)]" begin
    f = t6s_fixture()
    copy_ = t6s_design_copy(f.design)
    s = t6s_call(:snapshot_inputs, copy_.path, f.root)
    runs = Dict{String, Set{String}}()
    for e in f.design["entries"]
        rows = sort!([r for r in s["runs"] if r["entry"] == e["name"]]; by = r -> r["position"])
        @test [r["position"] for r in rows] == 1:length(e["labels"])
        @test [r["run"] for r in rows] == [f.run_of[label] for label in e["labels"]]
        for r in rows
            push!(get!(runs, r["label"], Set{String}()), r["run"])
            x1_length = haskey(f.x1_runs, e["name"]) ? length(f.x1_runs[e["name"]]) : 0
            @test haskey(r, "x1_run") == (r["position"] <= x1_length)
        end
    end
    @test all(set -> length(set) == 1, values(runs))
    shared = [label for label in keys(runs) if count(e -> label in e["labels"], f.design["entries"]) > 1]
    @test !isempty(shared)
    ttf = sort!([r for r in s["runs"] if r["entry"] == "TTF"]; by = r -> r["position"])
    @test length(ttf) == length(f.x1_runs["TTF"]) + 1
    @test !any(startswith("x1_"), keys(last(ttf)))
end

@testset "T6-13 (c): bad inputs are refused with an ArgumentError naming the value, and no snapshot file is written [julia-code rule (inputs checked at the boundary); Q6 (b) (\"if any file differs, stop and report\")]" begin
    design = TOML.parsefile(T6S_DESIGN)
    batch1 = first(design["batches"])
    identity_batch = design["identity"]["batch"]
    entry = (d::AbstractDict, name::String) -> only(e for e in d["entries"] if e["name"] == name)
    tn_label = first(entry(design, "TN")["labels"])
    run = (f::NamedTuple, label::AbstractString) -> joinpath(f.root, f.run_of[label])
    provenance = (f::NamedTuple, label::AbstractString, change::Function) -> t6s_edit(joinpath(run(f, label), "provenance.toml"), change)
    f0 = t6s_fixture()
    tn_run = f0.run_of[tn_label]
    # (i) a batch whose config.toml is not its committed batch file's bytes.
    @test t6s_refused([batch1["batch"], batch1["committed"]]; fixture = f -> write(joinpath(f.root, batch1["batch"], "config.toml"), read(joinpath(T6S_REPOSITORY, batch1["committed"]), String) * "# changed\n"))
    # (ii) a batch that load_batch refuses: failed, problems, a member's exit code.
    @test t6s_refused([batch1["batch"], "failed"]; fixture = f -> t6s_edit(joinpath(f.root, batch1["batch"], "batch.toml"), r -> (r["failed"] = true)))
    @test t6s_refused([batch1["batch"], "problems"]; fixture = f -> t6s_edit(joinpath(f.root, batch1["batch"], "batch.toml"), r -> (r["problems"] = ["a member failed"])))
    @test t6s_refused([batch1["batch"], "exitcode"]; fixture = f -> t6s_edit(joinpath(f.root, batch1["batch"], "batch.toml"), r -> (first(r["members"])["exitcode"] = 1)))
    # (iii) a design label that no member of the batches has.
    @test t6s_refused(["x1_none-r1"]; design = d -> (entry(d, "TN")["labels"][1] = "x1_none-r1"))
    # (iv) a run without end_time, dirty, not on origin/main, or with another run_label or commit
    # than its batch's.
    @test t6s_refused([tn_run, "end_time"]; fixture = f -> provenance(f, tn_label, p -> delete!(p, "end_time")))
    @test t6s_refused([tn_run, "dirty"]; fixture = f -> provenance(f, tn_label, p -> (p["dirty"] = true)))
    @test t6s_refused([tn_run, "on_origin_main"]; fixture = f -> provenance(f, tn_label, p -> (p["on_origin_main"] = false)))
    @test t6s_refused([tn_run, "run_label"]; fixture = f -> provenance(f, tn_label, p -> (p["run_label"] = "x1_other-r1")))
    @test t6s_refused([tn_run, "e"^40]; fixture = f -> provenance(f, tn_label, p -> (p["commit"] = "e"^40)))
    # (v) a run whose config.toml is not the committed config's bytes.
    @test t6s_refused([tn_run, f0.config_of[tn_label]]; fixture = f -> write(joinpath(run(f, tn_label), "config.toml"), read(joinpath(T6S_REPOSITORY, f.config_of[tn_label]), String) * "# changed\n"))
    # (vi) an x1_entries name shorter than X1's entry, longer by more than one (TTF), or longer at all (other entries).
    @test t6s_refused(["TN"]; design = d -> pop!(entry(d, "TN")["labels"]))
    @test t6s_refused(["TTF"]; design = d -> append!(entry(d, "TTF")["labels"], entry(d, "TN")["labels"][1:2]))
    @test t6s_refused(["TT"]; design = d -> push!(entry(d, "TT")["labels"], entry(d, "TN")["labels"][1]))
    # (vii) the identity rerun: no identity.csv, an empty one, a row that is not true, kept_run not
    # the shared run, a commit other than the added run's, a label its batch lacks, step counts or
    # row count of timing.csv other than the kept run's.
    identity_label = design["identity"]["label"]
    identity_run = f0.identity_run
    identity_csv = (f::NamedTuple) -> joinpath(f.root, f.identity_run, "identity.csv")
    @test t6s_refused([identity_run, "identity.csv"]; fixture = f -> rm(identity_csv(f)))
    @test t6s_refused([identity_run, "identity.csv"]; fixture = f -> write(identity_csv(f), "file,kept_run,identical\n"))
    @test t6s_refused(["css.csv"]; fixture = f -> write(identity_csv(f), replace(read(identity_csv(f), String), "css.csv,$(f.kept),true" => "css.csv,$(f.kept),false")))
    @test t6s_refused([tn_run]; fixture = f -> write(identity_csv(f), replace(read(identity_csv(f), String), f.kept => f.run_of[tn_label])))
    # identity.csv and the rerun's [convergence_log] kept_run agree, but the shared member's run
    # sits under another ID, so the snapshot's run with the rerun's config is not the kept run.
    moved = "css_cycle_fixture_moved"
    @test t6s_refused(
        [identity_run, f0.kept, moved]; fixture = f -> begin
            mv(joinpath(f.root, f.kept), joinpath(f.root, moved))
            for b in f.design["batches"]
                t6s_edit(
                    joinpath(f.root, b["batch"], "batch.toml"), r -> for m in r["members"]
                        basename(m["run_directory"]) == f.kept && (m["run_directory"] = joinpath(dirname(m["run_directory"]), moved))
                    end,
                )
            end
        end,
    )
    @test t6s_refused(
        ["d"^40]; fixture = f -> begin
            t6s_edit(joinpath(f.root, identity_batch, "batch.toml"), r -> delete!(r, "commit"))
            provenance(f, identity_label, p -> (p["commit"] = "d"^40))
        end,
    )
    @test t6s_refused(["x1_none_identity-r1", identity_batch]; design = d -> (d["identity"]["label"] = "x1_none_identity-r1"))
    @test t6s_refused([identity_run, "timing.csv", "row 2"]; fixture = f -> t6s_timing(joinpath(f.root, f.identity_run, "timing.csv"), 2.0; ministeps = [12, 8, 7]))
    @test t6s_refused([identity_run, "timing.csv", "2 rows", "has 3"]; fixture = f -> t6s_timing(joinpath(f.root, f.identity_run, "timing.csv"), 2.0; ministeps = [12, 7]))
    # (viii) an unknown key at the design's top level or in [[batches]], [[entries]] or [identity].
    @test t6s_refused(["unknown_key"]; design = d -> (d["unknown_key"] = 1))
    @test t6s_refused(["unknown_batch_key"]; design = d -> (first(d["batches"])["unknown_batch_key"] = 1))
    @test t6s_refused(["unknown_entry_key"]; design = d -> (first(d["entries"])["unknown_entry_key"] = 1))
    @test t6s_refused(["unknown_identity_key"]; design = d -> (d["identity"]["unknown_identity_key"] = 1))
    @testset "an addition to the test list: an X1 run without its directory, provenance.toml or config.toml is refused, naming the X1 run" begin
        x1 = TOML.parsefile(T6S_X1)
        x1_run = only(t for t in x1["sequences"] if t["name"] == "TN")["runs"][2]
        @test t6s_refused([x1_run]; fixture = f -> rm(joinpath(f.root, x1_run); recursive = true))
        @test t6s_refused([x1_run, "provenance.toml"]; fixture = f -> rm(joinpath(f.root, x1_run, "provenance.toml")))
        @test t6s_refused([x1_run, "config.toml"]; fixture = f -> rm(joinpath(f.root, x1_run, "config.toml")))
    end
    # (ix) configs refuses an existing output path.
    existing = joinpath(mktempdir(), "table6_report.toml")
    write(existing, "")
    caught = try
        t6s_call(:main, T6S_DESIGN, existing)
        nothing
    catch exception
        exception
    end
    @test caught isa ArgumentError && occursin(existing, sprint(showerror, caught))
    @test read(existing, String) == ""
end

@testset "T6-13 (d): configs writes table6_report.toml from tracked files only; two writes are byte-identical and equal the committed config, also with RESULTS_ROOT an empty directory; from copies of the design, snapshot, x1_report.toml and launch design in a directory of their own, each changed in one value, the output parses equal to the committed config with those values changed; the first line names the tool and the design; a stale snapshot is refused, naming both hashes [IP4 (b) precedent; test list, run IDs entered by script (recorded 2026-12-23)]" begin
    first_path, second_path = joinpath(mktempdir(), "table6_report.toml"), joinpath(mktempdir(), "table6_report.toml")
    t6s_call(:main, T6S_DESIGN, first_path)
    withenv(() -> t6s_call(:main, T6S_DESIGN, second_path), "RESULTS_ROOT" => mktempdir())
    @test read(first_path) == read(second_path)
    @test read(first_path) == read(T6S_CONFIG)
    line = first(readlines(T6S_CONFIG))
    @test startswith(line, "#")
    @test occursin("tools/table6_report_inputs.jl", line)
    @test occursin("tools/table6_report_design.toml", line)
    # Every value of the config comes from the design's four inputs, each read through the design's
    # path: copies alone in a temporary directory, each changed in one value that reaches the output.
    inputs_directory = mktempdir()
    design = TOML.parsefile(T6S_DESIGN)
    x1 = TOML.parsefile(T6S_X1)
    x1["seed"] += 1
    launch = TOML.parsefile(joinpath(T6S_REPOSITORY, design["launch_design"]))
    launch["numerics"]["ncells"] += 1
    design["x1_report"] = t6s_toml(joinpath(inputs_directory, "x1_report.toml"), x1)
    design["launch_design"] = t6s_toml(joinpath(inputs_directory, "launch_design.toml"), launch)
    design["inputs"] = joinpath(inputs_directory, "table6_report_inputs.toml")
    design_path = t6s_toml(joinpath(inputs_directory, "table6_report_design.toml"), design)
    snapshot = TOML.parsefile(T6S_SNAPSHOT)
    snapshot["design_sha256"] = t6s_sha256(design_path)
    snapshot["x1_report_sha256"] = t6s_sha256(design["x1_report"])
    only(r for r in snapshot["runs"] if r["entry"] == "TN" && r["position"] == 1)["run"] = "css_cycle_fixture_renamed"
    t6s_toml(design["inputs"], snapshot)
    expected = TOML.parsefile(T6S_CONFIG)
    expected["seed"] += 1
    foreach(g -> (g["plant_ncells"] += 1), expected["gap"])
    only(t for t in expected["sequences"] if t["name"] == "TN")["runs"][1] = "css_cycle_fixture_renamed"
    @test TOML.parsefile(t6s_call(:main, design_path, joinpath(mktempdir(), "table6_report.toml"))) == expected
    # A design copy that points at a copy of the snapshot, fresh, then stale in each hash.
    copy_ = t6s_design_copy(TOML.parsefile(T6S_DESIGN))
    snapshot = TOML.parsefile(T6S_SNAPSHOT)
    snapshot["design_sha256"] = t6s_sha256(copy_.path)
    t6s_toml(copy_.inputs, snapshot)
    @test isfile(t6s_call(:main, copy_.path, joinpath(mktempdir(), "table6_report.toml")))
    for (key, current) in (("design_sha256", t6s_sha256(copy_.path)), ("x1_report_sha256", t6s_sha256(T6S_X1)))
        stale = deepcopy(snapshot)
        stale[key] = "0"^64
        t6s_toml(copy_.inputs, stale)
        output = joinpath(mktempdir(), "table6_report.toml")
        caught = try
            t6s_call(:main, copy_.path, output)
            nothing
        catch exception
            exception
        end
        message = caught === nothing ? "" : sprint(showerror, caught)
        @test caught isa ArgumentError && occursin("0"^64, message) && occursin(current, message)
        @test !isfile(output)
    end
end

@testset "T6-13 (e): the committed snapshot matches the tracked files: each run's config_sha256 and config_parsed_sha256 are those of its committed config, each batch's config_sha256 that of its committed batch file, and design_sha256 and x1_report_sha256 those of the current files (reads no results/) [CLAUDE.md (traceable to a commit)]" begin
    snapshot = TOML.parsefile(T6S_SNAPSHOT)
    @test !isempty(snapshot["runs"])
    for r in snapshot["runs"]
        committed = joinpath(T6S_REPOSITORY, r["config"])
        @test r["config_sha256"] == t6s_sha256(committed)
        @test r["config_parsed_sha256"] == t6s_parsed_sha256(committed)
    end
    @test length(snapshot["batches"]) == 3
    for b in snapshot["batches"]
        @test b["config_sha256"] == t6s_sha256(joinpath(T6S_REPOSITORY, b["committed"]))
    end
    @test snapshot["design_sha256"] == t6s_sha256(T6S_DESIGN)
    @test snapshot["x1_report_sha256"] == t6s_sha256(T6S_X1)
end

@testset "T6-13 (f): unit check of the parsed-config hash: equal for the same values with other comments, whitespace and key order; different for the next Float64 up, another key name, or an integer 1 written 1.0 [construction]" begin
    directory = mktempdir()
    text = (name::String, body::String) -> (path = joinpath(directory, name); write(path, body); path)
    base = text("base.toml", "# one comment\nx = 1\n\n[t]\ndt = 0.125   # s\nname = \"n\"\n")
    same = text("same.toml", "x   =   1  # another comment\n[t]\n\n  name = \"n\"\n  dt = 0.125\n")
    hash = (path::String) -> t6s_call(:parsed_sha256, path)
    @test hash(base) == t6s_parsed_sha256(base)
    @test hash(base) == hash(same)
    @test read(base) != read(same)
    # The next Float64 above 0.125, written so that it parses to that value.
    up = text("up.toml", "x = 1\n[t]\ndt = $(repr(nextfloat(0.125)))\nname = \"n\"\n")
    @test TOML.parsefile(up)["t"]["dt"] == nextfloat(0.125)
    renamed = text("renamed.toml", "x = 1\n[t]\nmax_dt = 0.125\nname = \"n\"\n")
    float = text("float.toml", "x = 1.0\n[t]\ndt = 0.125\nname = \"n\"\n")
    for other in (up, renamed, float)
        @test hash(other) != hash(base)
    end
end
