# The shared input layer of the PR 2 reports, experiments/common/report_inputs.jl
# (docs/plans/mpc-official-runs.md, Secs. 3.5 and 3.7: "runs are found from batch IDs
# and member labels"), on synthetic directories under mktempdir() written by
# test/report_inputs_helpers.jl: batch loading for the array-check and launcher
# batch.toml schemas and its refusals, the provenance checks of a member run, the steady
# row of a Newton route run (cycle 0, or the last row when frozen), the quoting CSV
# writer and reader, and inputs.toml with the SHA-256 of tracked files. Every expected
# value is fixed by the fixture's construction here, or computed by SHA.jl from bytes
# written here, never by the code under test. Nothing reads results/ and nothing in the
# repository changes.
#
# Interfaces these tests fix, where the plan names none:
# - `load_batch(root, batch_id) -> (; id, record, members)`;
#   `batch_member(batch, label) -> Dict` by the full member label ("-r1" included);
#   `member_directory(root, member) -> String` = root/basename(run_directory);
#   `check_member_run(batch, member, directory) -> Dict` (the provenance record);
#   `batch_run(root, batch, label) -> (; label, run_id, directory, provenance, member)`.
# - `steady_row(directory; prefix = "") -> (; row::Dict{String, Float64}, frozen::Bool)`.
# - `csv_cell`, `csv_fields`, `csv_text(header, rows)`, `read_table(path)`.
# - `file_sha256(path)`; `inputs_text(repository, paths; entries) -> String`.
using CO2CaptureAdsorptionModels
using SHA: sha256
using Test
using TOML

@isdefined(shared_sandbox) || include("sandbox.jl")
@isdefined(test_repository) || include("runs_helpers.jl")
@isdefined(ri_newton_files) || include("report_inputs_helpers.jl")

if !@isdefined(RI_SCRIPT)
    const RI_SCRIPT = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "common", "report_inputs.jl")
    const RI_COMMIT = "fbdc844cc6237b26b297bec524be094dae64fabf"
    const RI_OTHER_COMMIT = "d7ae9fca6a8032617d540a5c49ec1c7d205f0fcf"
end

"""
    ri(name::Symbol, args::Any...) -> Any

Call the function `name` of experiments/common/report_inputs.jl, included in a sandbox
module.
"""
ri(name::Symbol, args::Any...) = Base.invokelatest(sandbox_global(shared_sandbox(RI_SCRIPT), name), args...)

"""
    ri_keywords(name::Symbol, keywords::NamedTuple, args::Any...) -> Any

`ri` with the keyword arguments `keywords`.
"""
ri_keywords(name::Symbol, keywords::NamedTuple, args::Any...) =
    Base.invokelatest(sandbox_global(shared_sandbox(RI_SCRIPT), name), args...; keywords...)

"""
    ri_refusal(f::Function) -> String

The message of the `ArgumentError` that `f()` throws, or "" if it throws none.
"""
function ri_refusal(f::Function)
    try
        f()
    catch error
        error isa ArgumentError && return error.msg
        rethrow()
    end
    return ""
end

"""
    ri_array_fixture(root::AbstractString, options::NamedTuple = (;)) -> NamedTuple

An array check `check_ri` under `root` with the members `a-r1` and `b-r1` and their run
directories, whose provenance agrees with the batch; `options` are keyword arguments of
`ri_array_check`.
"""
function ri_array_fixture(root::AbstractString, options::NamedTuple = (;))
    ids = ("css_cycle_20261218T000001.000Z_fbdc844", "css_cycle_20261218T000002.000Z_fbdc844")
    for (label, id) in zip(("a-r1", "b-r1"), ids)
        ri_run(root, id, ri_provenance(label; commit = RI_COMMIT, batch = "array_test"))
    end
    members = [ri_array_member("a-r1", ids[1]; commit = RI_COMMIT), ri_array_member("b-r1", ids[2]; commit = RI_COMMIT)]
    ri_array_check(root, "check_ri", members; commit = RI_COMMIT, options...)
    return (; ids, members)
end

@testset "Report inputs: an array-check batch.toml loads and resolves its members by label [array_check.jl batch.toml; official-runs plan, Sec. 3.7 amendment 2026-12-19]" begin
    mktempdir() do root
        (; ids) = ri_array_fixture(root)
        batch = ri(:load_batch, root, "check_ri")
        @test batch.id == "check_ri"
        @test length(batch.members) == 2
        @test [m["label"] for m in batch.members] == ["a-r1", "b-r1"]
        @test ri(:batch_member, batch, "b-r1")["label"] == "b-r1"
        @test ri(:member_directory, root, ri(:batch_member, batch, "a-r1")) == joinpath(root, ids[1])
        run = ri(:batch_run, root, batch, "b-r1")
        @test run.label == "b-r1"
        @test run.run_id == ids[2]
        @test run.directory == joinpath(root, ids[2])
        @test run.provenance["run_label"] == "b-r1"
        @test run.member["run_directory"] == "/home/someone/ccam-results/$(ids[2])"
        # One label rule: the member label with its replicate suffix; the stem alone is not a label.
        @test occursin("no member labelled \"a\"", ri_refusal(() -> ri(:batch_member, batch, "a")))
    end
end

@testset "Report inputs: a launcher batch.toml loads, exit codes and timeouts checked [launch.jl batch.toml]" begin
    mktempdir() do root
        id = "css_cycle_20261218T165550.304Z_d7ae9fc"
        ri_run(root, id, ri_provenance("gain-r1"; commit = RI_OTHER_COMMIT, batch = "batch_batch_x"))
        ri_launcher_batch(root, "batch_batch_x", [ri_launcher_member("gain-r1", id)]; commit = RI_OTHER_COMMIT)
        batch = ri(:load_batch, root, "batch_batch_x")
        @test !haskey(batch.record, "resubmit")
        run = ri(:batch_run, root, batch, "gain-r1")
        @test run.directory == joinpath(root, id)
        @test run.provenance["commit"] == RI_OTHER_COMMIT
    end
end

@testset "Report inputs: batch.toml refusals (failed, problems, resubmit, exit code, signal, timeout, labels) [array_check.jl; launch.jl]" begin
    mktempdir() do root
        ri_array_fixture(root, (; failed = true))
        @test occursin("failed", ri_refusal(() -> ri(:load_batch, root, "check_ri")))
    end
    mktempdir() do root
        ri_array_fixture(root, (; problems = ["member a-r1: no end_time"]))
        @test occursin("problems", ri_refusal(() -> ri(:load_batch, root, "check_ri")))
    end
    mktempdir() do root
        ri_array_fixture(root, (; resubmit = [2]))
        @test occursin("resubmit", ri_refusal(() -> ri(:load_batch, root, "check_ri")))
    end
    for (keyword, value, word) in ((:exitcode, 1, "exitcode"), (:termsignal, 9, "termsignal"), (:timed_out, true, "timed_out"))
        mktempdir() do root
            member = ri_launcher_member("gain-r1", "css_cycle_x"; (; keyword => value)...)
            ri_launcher_batch(root, "batch_batch_x", [member]; commit = RI_OTHER_COMMIT)
            message = ri_refusal(() -> ri(:load_batch, root, "batch_batch_x"))
            @test occursin(word, message) && occursin("gain-r1", message)
        end
    end
    mktempdir() do root
        twice = [ri_launcher_member("gain-r1", "css_cycle_x"), ri_launcher_member("gain-r1", "css_cycle_y")]
        ri_launcher_batch(root, "batch_batch_x", twice; commit = RI_OTHER_COMMIT)
        @test occursin("more than once", ri_refusal(() -> ri(:load_batch, root, "batch_batch_x")))
    end
    mktempdir() do root
        @test occursin("no batch.toml", ri_refusal(() -> ri(:load_batch, root, "check_absent")))
        @test occursin("directory name", ri_refusal(() -> ri(:load_batch, root, "a/b")))
    end
end

@testset "Report inputs: member run provenance checks (directory, end_time, run_label, commit, dirty) [launch.jl batch_problems; array_check.jl MEMBER_PROVENANCE]" begin
    # The run directory is absent.
    mktempdir() do root
        (; ids) = ri_array_fixture(root)
        rm(joinpath(root, ids[1]); recursive = true)
        batch = ri(:load_batch, root, "check_ri")
        @test occursin("no run directory", ri_refusal(() -> ri(:batch_run, root, batch, "a-r1")))
    end
    # Each provenance field that disagrees with the batch, one at a time.
    cases = (
        ("has no end_time", ri_provenance("a-r1"; commit = RI_COMMIT, batch = "array_test", end_time = nothing)),
        ("run_label \"b-r1\"", ri_provenance("b-r1"; commit = RI_COMMIT, batch = "array_test")),
        ("commit = \"$RI_OTHER_COMMIT\"", ri_provenance("a-r1"; commit = RI_OTHER_COMMIT, batch = "array_test")),
        ("dirty = true", ri_provenance("a-r1"; commit = RI_COMMIT, batch = "array_test", dirty = true)),
        ("on_origin_main = false", ri_provenance("a-r1"; commit = RI_COMMIT, batch = "array_test", on_origin_main = false)),
        ("batch \"array_other\"", ri_provenance("a-r1"; commit = RI_COMMIT, batch = "array_other")),
    )
    for (words, provenance) in cases
        mktempdir() do root
            (; ids) = ri_array_fixture(root)
            ri_write_toml(joinpath(root, ids[1], "provenance.toml"), provenance)
            batch = ri(:load_batch, root, "check_ri")
            message = ri_refusal(() -> ri(:batch_run, root, batch, "a-r1"))
            @test occursin(words, message) && occursin(ids[1], message)
        end
    end
    # A launcher member records no commit; the batch's own commit is checked.
    mktempdir() do root
        id = "css_cycle_20261218T165550.304Z_d7ae9fc"
        ri_run(root, id, ri_provenance("gain-r1"; commit = RI_COMMIT, batch = "batch_batch_x"))
        ri_launcher_batch(root, "batch_batch_x", [ri_launcher_member("gain-r1", id)]; commit = RI_OTHER_COMMIT)
        batch = ri(:load_batch, root, "batch_batch_x")
        @test occursin("is not the batch batch_batch_x's commit", ri_refusal(() -> ri(:batch_run, root, batch, "gain-r1")))
    end
end

@testset "Report inputs: steady row of a Newton route run, cycle 0 or the last row when frozen [mpc-nominal-retune plan, Pu(t) of one evaluation; X1 error-budget plan, question 14 (b)]" begin
    mktempdir() do directory
        # Cycle 0 sits between other cycles, as css_cycle.jl writes the confirmation cycles after it.
        ri_newton_files(directory, [0, 1, 2], [0.875, 0.5, 0.25], "false")
        steady = ri(:steady_row, directory)
        @test steady.frozen == false
        @test steady.row["purity"] == 0.875
        @test steady.row["E_T_J_per_kg"] == 875.0
        @test steady.row["cycle"] == 0.0
        @test steady.row isa Dict{String, Float64}

        ri_newton_files(directory, [0, 1, 2, 3], [0.875, 0.5, 0.25, 0.625], "true"; prefix = "iter3_")
        frozen = ri_keywords(:steady_row, (; prefix = "iter3_"), directory)
        @test frozen.frozen == true
        @test frozen.row["purity"] == 0.625
        @test frozen.row["cycle"] == 3.0
    end
    mktempdir() do directory
        ri_newton_files(directory, [0, 1], [0.875, 0.5], "false"; steady_rows = 2)
        @test occursin("steady", ri_refusal(() -> ri(:steady_row, directory)))
        ri_newton_files(directory, [0, 1], [0.875, 0.5], "maybe")
        @test occursin("frozen", ri_refusal(() -> ri(:steady_row, directory)))
        ri_newton_files(directory, [0, 0, 1], [0.875, 0.5, 0.25], "false")
        @test occursin("cycle 0", ri_refusal(() -> ri(:steady_row, directory)))
        ri_newton_files(directory, [1, 2], [0.875, 0.5], "false")
        @test occursin("cycle 0", ri_refusal(() -> ri(:steady_row, directory)))
        ri_newton_files(directory, [0, 1], [0.875, 0.5], "false")
        write(joinpath(directory, "performance.csv"), "cycle,purity,E_T_J_per_kg\n0,0.875,875.0\n1,0.5")
        @test occursin("incomplete", ri_refusal(() -> ri(:steady_row, directory)))
    end
end

@testset "Report inputs: quoting CSV writer and reader round-trip [closed_loop_report.jl csv_cell, read_table]" begin
    @test ri(:csv_cell, "plain") == "plain"
    @test ri(:csv_cell, "a,b") == "\"a,b\""
    @test ri(:csv_cell, "say \"hi\"") == "\"say \"\"hi\"\"\""
    @test ri(:csv_cell, missing) == ""
    @test ri(:csv_cell, nothing) == ""
    @test ri(:csv_cell, 0.1 + 0.2) == "0.30000000000000004"
    @test ri(:csv_fields, "x,\"a,b\",\"q\"\"q\",") == ["x", "a,b", "q\"q", ""]
    @test occursin("unterminated", ri_refusal(() -> ri(:csv_fields, "x,\"a")))
    text = ri(:csv_text, ["name", "value", "note"], [["a,b", 0.1 + 0.2, missing], ["c", 2, "say \"hi\""]])
    @test text == "name,value,note\n\"a,b\",0.30000000000000004,\nc,2,\"say \"\"hi\"\"\"\n"
    mktempdir() do directory
        path = joinpath(directory, "t.csv")
        write(path, text)
        rows = ri(:read_table, path)
        @test rows == [
            Dict("name" => "a,b", "value" => "0.30000000000000004", "note" => ""),
            Dict("name" => "c", "value" => "2", "note" => "say \"hi\""),
        ]
        @test parse(Float64, rows[1]["value"]) == 0.1 + 0.2
        write(path, "a,b\n1,2,3\n")
        @test occursin("line 2", ri_refusal(() -> ri(:read_table, path)))
        write(path, "")
        @test ri(:read_table, path) == Dict{String, String}[]
    end
end

@testset "Report inputs: inputs.toml records the SHA-256 of each tracked file read [official-runs plan, Sec. 3.7 (tracked snapshots with SHA-256)]" begin
    mktempdir() do repository
        test_repository(repository)
        mkpath(joinpath(repository, "tools"))
        write(joinpath(repository, "tools", "a.toml"), "x = 1\n")
        write(joinpath(repository, "tools", "b.toml"), "y = 2\n")
        test_git(repository, ["add", "tools"])
        test_git(repository, ["commit", "-q", "-m", "tools"])
        write(joinpath(repository, "tools", "untracked.toml"), "z = 3\n")
        text = withenv(TEST_GIT_ENV...) do
            entries = Dict{String, Any}("c2a_check" => "check_ri", "t_ads_nominal_s" => 63.09)
            ri_keywords(:inputs_text, (; entries), repository, ["tools/b.toml", "tools/a.toml"])
        end
        @test startswith(text, "#")
        parsed = TOML.parse(text)
        @test [f["path"] for f in parsed["files"]] == ["tools/b.toml", "tools/a.toml"]
        @test parsed["files"][1]["sha256"] == bytes2hex(sha256("y = 2\n"))
        @test parsed["files"][2]["sha256"] == bytes2hex(sha256("x = 1\n"))
        @test parsed["c2a_check"] == "check_ri"
        @test parsed["t_ads_nominal_s"] == 63.09
        @test ri(:file_sha256, joinpath(repository, "tools", "a.toml")) == bytes2hex(sha256("x = 1\n"))
        refusal = paths -> ri_refusal(() -> withenv(() -> ri(:inputs_text, repository, paths), TEST_GIT_ENV...))
        @test occursin("not tracked", refusal(["tools/untracked.toml"]))
        @test occursin("no file", refusal(["tools/absent.toml"]))
        @test occursin("relative", refusal([joinpath(repository, "tools", "a.toml")]))
        @test occursin("outside", refusal(["../a.toml"]))
        @test occursin("more than once", refusal(["tools/a.toml", "tools/a.toml"]))
        @test occursin(
            "files",
            ri_refusal(
                () -> withenv(TEST_GIT_ENV...) do
                    ri_keywords(:inputs_text, (; entries = Dict{String, Any}("files" => 1)), repository, ["tools/a.toml"])
                end,
            ),
        )
    end
end
