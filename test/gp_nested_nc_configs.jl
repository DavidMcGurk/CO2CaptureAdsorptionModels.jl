# Test list 17 of docs/plans/pse-gaussian-processes.md (Sec. 11.17, amended 2027-01-02), the
# nested no-correction M4 configs: tools/gp_nested_nc_configs.jl finds each output's
# no-correction M2 fit run by its config, writes fit_M4_no_correction_nested_<output>.toml
# from fit_M4_no_correction_<output>.toml with start_from naming it, and with --check confirms
# that each committed nested config names such a run (NN1-NN8).
#
# Fixtures: a results root under mktempdir() with fabricated gp_fit runs (config.toml copied
# from the committed fit configs, a provenance.toml with or without end_time, a fit.toml with
# kind and output), and a scratch repository under mktempdir() holding copies of the committed
# fit configs. The committed configs are read, never written. No fit, no simulation.
using CO2CaptureAdsorptionModels
using Test
using TOML: TOML

@isdefined(call_sandbox) || include("sandbox.jl")

const NN_ROOT = pkgdir(CO2CaptureAdsorptionModels)
const NN_TOOL = joinpath(NN_ROOT, "tools", "gp_nested_nc_configs.jl")
const NN_GP = joinpath(NN_ROOT, "experiments", "configs", "gp")
const NN_OUTPUTS = ("Pu", "Re", "beta")

"""
    nn_call(name::Symbol, args::Any...) -> Any

`name(args...)` of the tool, called in the latest world.
"""
nn_call(name::Symbol, args::Any...) = Base.invokelatest(sandbox_global(shared_sandbox(NN_TOOL), name), args...)

"""
    nn_committed_source(output::AbstractString) -> String

The run name that the committed fit_M4_no_correction_nested_<output>.toml names as start_from.
"""
nn_committed_source(output::AbstractString) =
    basename(TOML.parsefile(joinpath(NN_GP, "fit_M4_no_correction_nested_$(output).toml"))["fit"]["start_from"])

"""
    nn_run(root::AbstractString, name::AbstractString, config::AbstractString; kind::AbstractString, output::AbstractString, finished::Bool = true, end_time::Bool = finished, fit::Bool = finished, csv::Bool = finished, dirty::Bool = false, on_origin_main::Bool = true, start_from::Union{Nothing, AbstractString} = nothing) -> String

A fabricated gp_fit run `name` under `root`: config.toml a byte copy of the committed fit config
`config` (a file name in experiments/configs/gp); provenance.toml with `dirty`,
`on_origin_main` and, if `end_time`, an end_time; if `fit`, a fit.toml recording `kind`,
`output` and, if given, `start_from`; if `csv`, samples.csv and inducing.csv. `finished = false`
gives a partial copy of a running fit: no end_time, fit.toml or CSV files.
"""
function nn_run(
        root::AbstractString, name::AbstractString, config::AbstractString; kind::AbstractString, output::AbstractString,
        finished::Bool = true, end_time::Bool = finished, fit::Bool = finished, csv::Bool = finished, dirty::Bool = false,
        on_origin_main::Bool = true, start_from::Union{Nothing, AbstractString} = nothing,
    )
    dir = mkpath(joinpath(root, name))
    cp(joinpath(NN_GP, config), joinpath(dir, "config.toml"))
    provenance = Dict{String, Any}("start_time" => "a", "dirty" => dirty, "on_origin_main" => on_origin_main)
    end_time && (provenance["end_time"] = "b")
    open(io -> TOML.print(io, provenance), joinpath(dir, "provenance.toml"), "w")
    if fit
        record = Dict{String, Any}("kind" => kind, "output" => output, "start_bounds" => [1.0], "best_start" => 1)
        start_from === nothing || (record["start_from"] = start_from)
        open(io -> TOML.print(io, record), joinpath(dir, "fit.toml"), "w")
    end
    csv && foreach(f -> write(joinpath(dir, f), "x\n"), ("samples.csv", "inducing.csv"))
    return dir
end

"""
    nn_sources(root::AbstractString) -> Nothing

Under `root`, each output's no-correction M2 fit run under the name the committed nested config
names.
"""
function nn_sources(root::AbstractString)
    for o in NN_OUTPUTS
        nn_run(root, nn_committed_source(o), "fit_M2_no_correction_$(o).toml"; kind = "M2", output = o)
    end
    return nothing
end

"""
    nn_repository(; nested::Bool = false) -> String

A scratch repository holding copies of the committed no-correction M2 and M4 fit configs, and
of the committed nested configs if `nested`.
"""
function nn_repository(; nested::Bool = false)
    repo = mktempdir()
    gp = mkpath(joinpath(repo, "experiments", "configs", "gp"))
    for o in NN_OUTPUTS
        names = ["fit_M2_no_correction_$(o).toml", "fit_M4_no_correction_$(o).toml"]
        nested && push!(names, "fit_M4_no_correction_nested_$(o).toml")
        foreach(f -> cp(joinpath(NN_GP, f), joinpath(gp, f)), names)
    end
    return repo
end

"""
    nn_error(f::Any) -> String

The message of the `ArgumentError` that `f()` throws; a test failure if it throws none.
"""
function nn_error(f::Any)
    try
        f()
    catch caught
        caught isa ArgumentError && return caught.msg
        rethrow()
    end
    @test false
    return ""
end

# NN1 is a regression test: its expected bytes are the committed configs, which the tool wrote.
# NN2 (the configs' content) and NN5/NN6 (the check) are the independent checks.
@testset "NN1 (regression): from each output's no-correction M2 fit run, found by its config beside decoys and a partial copy of a running fit of the same config, the tool writes byte for byte the committed fit_M4_no_correction_nested_<output>.toml [PSE GP plan test list 17; Sec. 11.17 amended 2027-01-02]" begin
    root = mktempdir()
    nn_sources(root)
    # Distractors with the same commit suffix: no-correction M4 runs (from scratch and from the
    # full-state M2) and a full-state M2 run of each output, none of which may be taken.
    for (i, o) in enumerate(NN_OUTPUTS)
        nn_run(root, "gp_fit_20270101T000000.00$(i)Z_4bf9eef", "fit_M4_no_correction_$(o).toml"; kind = "M4", output = o)
        nn_run(root, "gp_fit_20270101T000001.00$(i)Z_4bf9eef", "fit_M4_no_correction_from_M2_$(o).toml"; kind = "M4", output = o, start_from = "results/x")
        nn_run(root, "gp_fit_20270101T000002.00$(i)Z_4bf9eef", "fit_M2_$(o).toml"; kind = "M2", output = o)
        nn_run(root, "gp_fit_20270101T000003.00$(i)Z_4bf9eef", "fit_M2_no_correction_$(o).toml"; kind = "M2", output = o, finished = false)
    end
    repo = nn_repository()
    lines = nn_call(:write_nested, root, repo)
    @test length(lines) == 3
    for o in NN_OUTPUTS
        written = joinpath(repo, "experiments", "configs", "gp", "fit_M4_no_correction_nested_$(o).toml")
        @test read(written, String) == read(joinpath(NN_GP, "fit_M4_no_correction_nested_$(o).toml"), String)
        @test any(l -> startswith(l, "$o: ") && occursin(nn_committed_source(o), l), lines)
    end
end

@testset "NN2: each written config is the from-scratch M4 config plus start_from, and that config is the M2 config except the model kind, so the start is exactly nested [PSE GP plan test list 17; Sec. 11.17]" begin
    for o in NN_OUTPUTS
        nested = TOML.parsefile(joinpath(NN_GP, "fit_M4_no_correction_nested_$(o).toml"))
        scratch = TOML.parsefile(joinpath(NN_GP, "fit_M4_no_correction_$(o).toml"))
        m2 = TOML.parsefile(joinpath(NN_GP, "fit_M2_no_correction_$(o).toml"))
        @test nested["fit"]["start_from"] == "results/" * nn_committed_source(o)
        rest = deepcopy(nested)
        delete!(rest["fit"], "start_from")
        @test rest == scratch
        @test scratch["model"]["kind"] == "M4" && m2["model"]["kind"] == "M2"
        delete!(scratch["model"], "kind")
        delete!(m2["model"], "kind")
        @test scratch == m2
    end
end

@testset "NN3: an output with no finished run of its M2 config (none, a partial copy, fit.toml without end_time, end_time without fit.toml) is left out and named; two finished matching runs are refused, naming both [PSE GP plan test list 17]" begin
    root = mktempdir()
    nn_run(root, nn_committed_source("Pu"), "fit_M2_no_correction_Pu.toml"; kind = "M2", output = "Pu")
    nn_run(root, "gp_fit_20270101T000000.000Z_4bf9eef", "fit_M2_no_correction_Re.toml"; kind = "M2", output = "Re", finished = false)
    repo = nn_repository()
    lines = nn_call(:write_nested, root, repo)
    gp = joinpath(repo, "experiments", "configs", "gp")
    @test isfile(joinpath(gp, "fit_M4_no_correction_nested_Pu.toml"))
    @test !isfile(joinpath(gp, "fit_M4_no_correction_nested_Re.toml"))
    @test !isfile(joinpath(gp, "fit_M4_no_correction_nested_beta.toml"))
    @test any(l -> startswith(l, "Re: no finished run of fit_M2_no_correction_Re.toml"), lines)
    @test any(l -> startswith(l, "beta: no finished run of fit_M2_no_correction_beta.toml"), lines)
    # A fit stopped after writing fit.toml (scoring runs before finish_run), and one with an
    # end_time but no fit.toml or CSV files: neither is a finished source.
    nn_run(root, "gp_fit_20270101T000001.000Z_4bf9eef", "fit_M2_no_correction_beta.toml"; kind = "M2", output = "beta", end_time = false, fit = true, csv = true)
    nn_run(root, "gp_fit_20270101T000002.000Z_4bf9eef", "fit_M2_no_correction_beta.toml"; kind = "M2", output = "beta", end_time = true, fit = false, csv = false)
    @test any(l -> startswith(l, "beta: no finished run"), nn_call(:write_nested, root, nn_repository()))
    nn_run(root, "gp_fit_20270101T000009.000Z_4bf9eef", "fit_M2_no_correction_Pu.toml"; kind = "M2", output = "Pu")
    message = nn_error(() -> nn_call(:write_nested, root, nn_repository()))
    @test occursin("2 finished gp_fit runs", message) && occursin(nn_committed_source("Pu"), message) && occursin("gp_fit_20270101T000009.000Z_4bf9eef", message)
end

@testset "NN4: a nested config that exists with other bytes is refused and nothing is written; one with the same bytes is kept [PSE GP plan test list 17]" begin
    root = mktempdir()
    nn_sources(root)
    repo = nn_repository()
    gp = joinpath(repo, "experiments", "configs", "gp")
    write(joinpath(gp, "fit_M4_no_correction_nested_beta.toml"), "stale\n")
    message = nn_error(() -> nn_call(:write_nested, root, repo))
    @test occursin("fit_M4_no_correction_nested_beta.toml exists and differs", message)
    @test !isfile(joinpath(gp, "fit_M4_no_correction_nested_Pu.toml"))
    @test read(joinpath(gp, "fit_M4_no_correction_nested_beta.toml"), String) == "stale\n"
    same = nn_repository(; nested = true)
    nn_call(:write_nested, root, same)
    for o in NN_OUTPUTS
        @test read(joinpath(same, "experiments", "configs", "gp", "fit_M4_no_correction_nested_$(o).toml"), String) ==
            read(joinpath(NN_GP, "fit_M4_no_correction_nested_$(o).toml"), String)
    end
end

@testset "NN5: the check accepts the committed nested configs when each start_from is the no-correction M2 fit of its output [PSE GP plan test list 17; Sec. 11.17 amended 2027-01-02]" begin
    root = mktempdir()
    nn_sources(root)
    lines = nn_call(:check_nested, root, NN_ROOT)
    @test length(lines) == 3
    @test all(o -> any(l -> startswith(l, "$o: ") && occursin(nn_committed_source(o), l), lines), NN_OUTPUTS)
end

@testset "NN6: a source that is not the finished, from-scratch no-correction M2 fit of the same output is refused, naming the reason; the check refuses a config whose source is missing [PSE GP plan test list 17; adversarial test review, 2027-01-02]" begin
    cases = [
        # A no-correction M4 run of the same output and commit: the silent continuation NS7 cannot see.
        ("no-correction M4 run", o -> ("fit_M4_no_correction_$(o).toml", "M4", o, true, nothing), "config.toml differs from fit_M2_no_correction_"),
        ("full-state M2 run", o -> ("fit_M2_$(o).toml", "M2", o, true, nothing), "config.toml differs from fit_M2_no_correction_"),
        ("another output's M2 run", o -> ("fit_M2_no_correction_$(o == "Pu" ? "Re" : "Pu").toml", "M2", o == "Pu" ? "Re" : "Pu", true, nothing), "config.toml differs from fit_M2_no_correction_"),
        ("unfinished run", o -> ("fit_M2_no_correction_$(o).toml", "M2", o, false, nothing), "has not finished"),
        ("fit.toml kind M4", o -> ("fit_M2_no_correction_$(o).toml", "M4", o, true, nothing), "records kind \"M4\", not M2"),
        ("fit.toml another output", o -> ("fit_M2_no_correction_$(o).toml", "M2", o == "Pu" ? "Re" : "Pu", true, nothing), "records output"),
        ("fit.toml with a start", o -> ("fit_M2_no_correction_$(o).toml", "M2", o, true, "results/gp_fit_x"), "records a start_from"),
    ]
    for (label, build, expected) in cases, o in NN_OUTPUTS
        root = mktempdir()
        nn_sources(root)
        name = nn_committed_source(o)
        rm(joinpath(root, name); recursive = true)
        config, kind, recorded, finished, start_from = build(o)
        nn_run(root, name, config; kind, output = recorded, finished, start_from)
        message = nn_error(() -> nn_call(:check_source, joinpath(root, name), o, NN_ROOT))
        @test occursin(expected, message)
        @test occursin("the $o source $name", message)
    end
    root = mktempdir()
    nn_sources(root)
    rm(joinpath(root, nn_committed_source("Re")); recursive = true)
    @test occursin("no finished run of fit_M2_no_correction_Re.toml", nn_error(() -> nn_call(:check_nested, root, NN_ROOT)))
end

@testset "NN7: a source is refused if it stopped before finish_run, lacks the files a start reads, or was made from a dirty or unmerged commit, naming the reason [PSE GP plan test list 17; adversarial test review, 2027-01-02]" begin
    cases = [
        ("fit.toml without end_time", (; end_time = false, fit = true, csv = true), "has not finished"),
        ("no samples.csv or inducing.csv", (; end_time = true, fit = true, csv = false), "has not finished"),
        ("dirty", (; dirty = true), "dirty = false and on_origin_main = true"),
        ("not on origin/main", (; on_origin_main = false), "dirty = false and on_origin_main = true"),
    ]
    for (label, options, expected) in cases, o in NN_OUTPUTS
        root = mktempdir()
        nn_sources(root)
        name = nn_committed_source(o)
        rm(joinpath(root, name); recursive = true)
        nn_run(root, name, "fit_M2_no_correction_$(o).toml"; kind = "M2", output = o, options...)
        message = nn_error(() -> nn_call(:check_source, joinpath(root, name), o, NN_ROOT))
        @test occursin(expected, message)
    end
end

@testset "NN8: the check refuses a committed config that is not what the tool writes now: a second finished source, another start_from form, another body; names an output without a config; refuses none at all [PSE GP plan test list 17; adversarial test review, 2027-01-02]" begin
    # A rerun of the M2 fit beside the named one: the config may name a superseded fit.
    root = mktempdir()
    nn_sources(root)
    nn_run(root, "gp_fit_20270105T000000.000Z_abcdef0", "fit_M2_no_correction_Re.toml"; kind = "M2", output = "Re")
    message = nn_error(() -> nn_call(:check_nested, root, NN_ROOT))
    @test occursin("2 finished gp_fit runs", message) && occursin("gp_fit_20270105T000000.000Z_abcdef0", message)
    # The named run is not the one finished source (it lies elsewhere, or under another name).
    root = mktempdir()
    nn_sources(root)
    for entry in ("other/" * nn_committed_source("Re"), "results/a/" * nn_committed_source("Re"), "results/gp_fit_20270105T000000.000Z_abcdef0")
        repo = nn_repository(; nested = true)
        path = joinpath(repo, "experiments", "configs", "gp", "fit_M4_no_correction_nested_Re.toml")
        write(path, replace(read(path, String), "\"results/$(nn_committed_source("Re"))\"" => repr(entry)))
        message = nn_error(() -> nn_call(:check_nested, root, repo))
        @test occursin("fit_M4_no_correction_nested_Re.toml names $(repr(entry)), but the one finished run", message)
    end
    # The config names a no-correction M4 run of the same commit (a silent continuation).
    repo = nn_repository(; nested = true)
    path = joinpath(repo, "experiments", "configs", "gp", "fit_M4_no_correction_nested_Pu.toml")
    m4 = "gp_fit_20270101T000000.000Z_4bf9eef"
    nn_run(root, m4, "fit_M4_no_correction_Pu.toml"; kind = "M4", output = "Pu")
    write(path, replace(read(path, String), nn_committed_source("Pu") => m4))
    @test occursin("names \"results/$m4\", but the one finished run", nn_error(() -> nn_call(:check_nested, root, repo)))
    # Same start_from, another body (a setting changed by hand).
    repo = nn_repository(; nested = true)
    path = joinpath(repo, "experiments", "configs", "gp", "fit_M4_no_correction_nested_beta.toml")
    text = read(path, String)
    @test occursin("\nrestarts = 3", text)
    write(path, replace(text, "\nrestarts = 3" => "\nrestarts = 4"))
    @test occursin("fit_M4_no_correction_nested_beta.toml differs from what the tool writes", nn_error(() -> nn_call(:check_nested, root, repo)))
    # A missing config is named as not checked; with none, the check refuses.
    repo = nn_repository(; nested = true)
    rm(joinpath(repo, "experiments", "configs", "gp", "fit_M4_no_correction_nested_Pu.toml"))
    lines = nn_call(:check_nested, root, repo)
    @test "Pu: no fit_M4_no_correction_nested_Pu.toml; not checked" in lines
    @test count(l -> occursin("the no-correction M2 fit of", l), lines) == 2
    @test occursin("no fit_M4_no_correction_nested_<output>.toml", nn_error(() -> nn_call(:check_nested, root, nn_repository())))
end
