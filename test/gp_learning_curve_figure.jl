# The figure data of the learning curves (docs/plans/pse-gaussian-processes.md, Sec. 7,
# Figure; test list approved by the user 2026-12-28): the means and ranges over run orders
# (LF1), the refusals (LF2), the run directory (LF3) and the configs (LF4; the committed
# configs also pass PF17 in haghpanah2013/experiment_config.jl). Every expected value is
# fixed by the fixture's construction (gp_learning_curve_figure_helpers.jl), not by running
# the code. Test list 10 of the plan (Sec. 11.10): the learning runs read from the results
# root in use (RR8). Nothing in the repository changes; runs write under mktempdir().
using CO2CaptureAdsorptionModels
using SHA: sha256
using Test
using TOML

@isdefined(lf_fixture) || include("gp_learning_curve_figure_helpers.jl")
@isdefined(rr_results_root) || include("gp_results_root_helpers.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))

const LF_HEADER = "output,plant,n,measure,mean,min,max"
const LF_RUN_OUTPUTS = ("config.toml", "provenance.toml", "figure_data.csv", "sources.toml")

"""
    lf_refusal(config_path::AbstractString, root::AbstractString) -> String

The error message of the figure run on `config_path` with the results root `root`, or
an empty string if it does not throw.
"""
function lf_refusal(config_path::AbstractString, root::AbstractString)
    try
        lf_run(config_path, root)
    catch caught
        return sprint(showerror, caught)
    end
    return ""
end

@testset "LF1: figure_data.csv holds, per output, plant, n and measure, the mean over run orders and its range, exactly, in the fixed order [plan Sec. 7, Figure; construction]" begin
    mktempdir() do parent
        runs = lf_fixture(joinpath(parent, "runs"))
        # Listed out of output order, so that the rows' order is the script's, not the config's.
        config = lf_figure_config(parent, [runs["beta"], runs["Re"], runs["Pu"]])
        lines = readlines(joinpath(lf_run(config, joinpath(parent, "results")), "figure_data.csv"))
        @test lines[1] == LF_HEADER
        expected = [
            (output, plant, n, measure) for output in ("Pu", "Re", "beta") for plant in LF_PLANTS for n in LF_SIZES
                for measure in LF_MEASURES
        ]
        # 3 outputs x 2 plants x 2 sizes x 4 measures.
        @test length(expected) == 48
        @test length(lines) == 1 + length(expected)
        for (line, (output, plant, n, measure)) in zip(lines[2:end], expected)
            f = split(line, ',')
            @test f[1:4] == [output, plant, string(n), measure]
            m = lf_mean(output, plant, n, measure)
            @test parse(Float64, f[5]) == m
            @test parse(Float64, f[6]) == m - LF_SPREAD
            @test parse(Float64, f[7]) == m + LF_SPREAD
        end
    end
end

@testset "LF2: runs differing in a setting, a missing or repeated output, a run without curve.csv, a non-finite value and a missing order are refused, naming the item, before any run directory [plan Sec. 7, Figure; construction]" begin
    # Each case: its name, the texts the message must hold, and a function that changes the
    # fixture runs (by output) and returns the runs the config lists.
    cases = [
        (
            "sizes", runs -> ["[learning] sizes", runs["Re"]],
            runs -> (write_lf_run(runs["Re"], lf_config("Re"; sizes = [0, 50]), lf_rows("Re"; sizes = [0, 50])); runs),
        ),
        (
            "orders", runs -> ["[learning] orders", runs["Re"]],
            runs -> (write_lf_run(runs["Re"], lf_config("Re"; orders = 2), lf_rows("Re"; orders = 2)); runs),
        ),
        (
            "domain", runs -> ["[learning] domain", runs["beta"]],
            runs -> (write_lf_run(runs["beta"], lf_config("beta"; domain = [0.1, 0.15]), lf_rows("beta")); runs),
        ),
        (
            "plants", runs -> ["[learning] plants", runs["beta"]],
            runs -> (write_lf_run(runs["beta"], lf_config("beta"; plants = reverse(LF_PLANTS)), lf_rows("beta"; plants = reverse(LF_PLANTS))); runs),
        ),
        (
            "kind", runs -> ["[model] kind", runs["Re"]],
            runs -> (write_lf_run(runs["Re"], lf_config("Re"; kind = "M2"), lf_rows("Re")); runs),
        ),
        ("output missing", runs -> ["output beta"], runs -> Dict("Pu" => runs["Pu"], "Re" => runs["Re"])),
        (
            "output twice", runs -> ["output Re", runs["Re"], joinpath(dirname(runs["Re"]), "learning_Re_copy")],
            runs -> merge(runs, Dict("Re_copy" => write_lf_run(joinpath(dirname(runs["Re"]), "learning_Re_copy"), lf_config("Re"), lf_rows("Re")))),
        ),
        ("no curve.csv", runs -> ["curve.csv", runs["beta"]], runs -> (rm(joinpath(runs["beta"], "curve.csv")); runs)),
        (
            "NaN", runs -> ["rmse", runs["beta"], "NaN"],
            runs -> (r = lf_rows("beta"); r[2][8] = NaN; write_lf_run(runs["beta"], lf_config("beta"), r); runs),
        ),
        (
            "Inf", runs -> ["coverage_0.9", runs["Pu"], "Inf"],
            runs -> (r = lf_rows("Pu"); r[5][11] = Inf; write_lf_run(runs["Pu"], lf_config("Pu"), r); runs),
        ),
        (
            "order missing", runs -> [runs["Pu"], "mild1", "n = 25", "order 2"],
            runs -> (
                r = filter(row -> !(row[1] == "mild1" && row[2] == 2 && row[3] == 25), lf_rows("Pu"));
                write_lf_run(runs["Pu"], lf_config("Pu"), r); runs
            ),
        ),
    ]
    for (name, texts, change) in cases
        mktempdir() do parent
            runs = change(lf_fixture(joinpath(parent, "runs")))
            root = joinpath(parent, "results")
            message = lf_refusal(lf_figure_config(parent, sort!(collect(values(runs)))), root)
            @testset "$name" begin
                @test !isempty(message)
                for t in texts(runs)
                    @test occursin(t, message)
                end
                # Refused before the run directory is made.
                @test isempty(readdir(root))
            end
        end
    end
end

@testset "LF3: one run directory under the results root (root keyword or RESULTS_ROOT) with the config, provenance and sources; the repository unchanged [experiment rules; src/runs.jl]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    before = smoke_repository_files(repository)
    mktempdir() do parent
        runs = lf_fixture(joinpath(parent, "runs"))
        listed = [runs["Pu"], runs["Re"], runs["beta"]]
        config = lf_figure_config(parent, listed)
        root = joinpath(parent, "results")
        directory = lf_run(config, root)
        @test readdir(root) == [basename(directory)]
        @test startswith(basename(directory), "gp_learning_curve_figure_")
        @test sort(readdir(directory)) == sort(collect(LF_RUN_OUTPUTS))
        @test read(joinpath(directory, "config.toml")) == read(config)
        provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
        @test provenance["seed"] == TOML.parsefile(config)["seed"]
        @test haskey(provenance, "commit") && haskey(provenance, "end_time")
        # sources.toml: each run read, in output order, with the SHA-256 of its curve.csv and config.toml.
        sources = TOML.parsefile(joinpath(directory, "sources.toml"))["runs"]
        @test [s["output"] for s in sources] == ["Pu", "Re", "beta"]
        @test [s["directory"] for s in sources] == listed
        @test [s["run_id"] for s in sources] == basename.(listed)
        @test [s["curve_sha256"] for s in sources] == [bytes2hex(open(sha256, joinpath(d, "curve.csv"))) for d in listed]
        @test [s["config_sha256"] for s in sources] == [bytes2hex(open(sha256, joinpath(d, "config.toml"))) for d in listed]
        # With RESULTS_ROOT and no root keyword, the run goes under RESULTS_ROOT.
        env_root = mkpath(joinpath(parent, "env_results"))
        env_directory = withenv("RESULTS_ROOT" => env_root) do
            lf_call(lf_sandbox(), :main, config)
        end
        @test readdir(env_root) == [basename(env_directory)]
        @test read(joinpath(env_directory, "figure_data.csv")) == read(joinpath(directory, "figure_data.csv"))
    end
    @test smoke_repository_files(repository) == before
end

@testset "LF4: the smoke and kept configs pass figure_settings; the kept config names the three kept M1 runs; unknown entries and an empty run list refused [plan Sec. 7, Figure]" begin
    sandbox = lf_sandbox()
    configs = joinpath(pkgdir(CO2CaptureAdsorptionModels), "experiments", "configs", "gp")
    smoke = TOML.parsefile(joinpath(configs, "learning_figure_smoke.toml"))
    kept = TOML.parsefile(joinpath(configs, "learning_figure_M1.toml"))
    @test lf_call(sandbox, :figure_settings, smoke) isa NamedTuple
    settings = lf_call(sandbox, :figure_settings, kept)
    # The runs approved by the user, 2026-12-28 (Pu, Re, beta).
    @test settings.learning_runs == [
        "results/gp_learning_curve_20261226T024424.673Z_95513e2",
        "results/gp_learning_curve_20261226T145705.003Z_95513e2",
        "results/gp_learning_curve_20261226T231126.998Z_70eca53",
    ]
    unknown = merge(deepcopy(smoke), Dict("plotting" => Dict{String, Any}()))
    @test_throws ArgumentError lf_call(sandbox, :figure_settings, unknown)
    empty_list = deepcopy(smoke)
    empty_list["inputs"]["learning_runs"] = String[]
    @test_throws ArgumentError lf_call(sandbox, :figure_settings, empty_list)
    no_seed = deepcopy(smoke)
    delete!(no_seed, "seed")
    @test_throws ArgumentError lf_call(sandbox, :figure_settings, no_seed)
end

@testset "RR8: with its learning runs relative results/ paths, the figure run reads them from RESULTS_ROOT, writes its run there and a figure_data.csv byte-identical to the absolute-path run's; sources.toml maps each run back to its config entry as given [PSE GP plan test list 10, RR8]" begin
    mktempdir() do parent
        results = rr_results_root(parent)
        runs = lf_fixture(joinpath(results, "runs"))
        absolute = [runs["Pu"], runs["Re"], runs["beta"]]
        relative = [rr_relative(d, results) for d in absolute]
        @test all(rr_absent, relative)
        with_absolute = lf_run(lf_figure_config(parent, absolute; name = "absolute"), joinpath(parent, "absolute"))
        path = lf_figure_config(parent, relative; name = "relative")
        with_relative = rr_run("gp_learning_curve_figure.jl", path, results)
        @test dirname(with_relative) == results
        @test read(joinpath(with_relative, "config.toml")) == read(path)
        @test read(joinpath(with_relative, "figure_data.csv")) == read(joinpath(with_absolute, "figure_data.csv"))
        sources = TOML.parsefile(joinpath(with_relative, "sources.toml"))["runs"]
        @test [s["output"] for s in sources] == ["Pu", "Re", "beta"]
        @test [s["directory"] for s in sources] == relative
        @test [s["run_id"] for s in sources] == basename.(absolute)
        @test [s["curve_sha256"] for s in sources] == [bytes2hex(open(sha256, joinpath(d, "curve.csv"))) for d in absolute]
        @test [s["config_sha256"] for s in sources] == [bytes2hex(open(sha256, joinpath(d, "config.toml"))) for d in absolute]
    end
end
