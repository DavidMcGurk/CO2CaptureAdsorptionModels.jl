# Test TD15 of docs/plans/mpc-interface-and-training-data.md, Sec. 4: the pilot report
# experiments/mpc_training_report.jl (W15) on fabricated run directories with synthetic
# outputs, every output cell against the value computed here by hand from the synthetic
# inputs (exactly: the inputs are dyadic, so sums and means are exact in any order); the
# launch batch config and array manifest by the rule of Sec. 2.13; and its smoke run on
# the nominal smoke run of experiments/mpc_training.jl (TD2's run, shared through
# test/mpc_training.jl when that file ran first in this session). Everything is written
# under mktempdir(); nothing in the repository changes.
#
# Interfaces these tests fix, where the plan names none (Secs. 2.12, 2.13; criteria
# P1-P11): `main(config_path; root = results_root(), repository = package_root())`
# writes runs.csv, pairs.csv, coverage.csv, projection.csv, launch.csv, criteria.csv and,
# where measured, launch_batch.toml and launch_manifest.toml. Statistics over cycles use
# the cycles after the warm-up; costs and memory only complete runs.
using CO2CaptureAdsorptionModels
using Test
using TOML

@isdefined(smoke_run) || include("haghpanah2013/smoke_helpers.jl")
@isdefined(call_sandbox) || include("sandbox.jl")

if !@isdefined(TD15_ROOT)
    const TD15_ROOT = pkgdir(CO2CaptureAdsorptionModels)
    const TD15_SCRIPT = joinpath(TD15_ROOT, "experiments", "mpc_training_report.jl")
    const TD15_TRAINING = joinpath(TD15_ROOT, "experiments", "mpc_training.jl")
    const TD15_SMOKE = joinpath(TD15_ROOT, "experiments", "configs", "mpc_training_report_smoke.toml")
    const TD15_TRAINING_SMOKE = joinpath(TD15_ROOT, "experiments", "configs", "mpc_training_smoke.toml")
    const TD15_SANDBOXES = Dict{String, Module}()
end

"""
    td15_sandbox(path::AbstractString) -> Module

A module with the script at `path` included, built once and shared.
"""
function td15_sandbox(path::AbstractString)
    return get!(TD15_SANDBOXES, path) do
        sandbox = Module(gensym(:td15))
        Base.include(sandbox, path)
        sandbox
    end
end

"""
    td15_report(config::AbstractString, root::AbstractString) -> String

The report's `main(config; root, repository)` with the repository of this package; the
run directory.
"""
function td15_report(config::AbstractString, root::AbstractString)
    main = sandbox_global(td15_sandbox(TD15_SCRIPT), :main)
    return Base.invokelatest(main, config; root, repository = TD15_ROOT)
end

"""
    td15_rows(directory::AbstractString, file::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV `file` in `directory`, each by column name, as text.
"""
function td15_rows(directory::AbstractString, file::AbstractString)
    table = smoke_csv_table(joinpath(directory, file))
    return [Dict(zip(table.header, row)) for row in table.rows]
end

"""
    td15_csv(path::AbstractString, header::AbstractVector{<:AbstractString}, rows::AbstractVector{<:AbstractDict}) -> Nothing

Write a CSV file with `header` and one line per row, each column from the row's entry of
that name or "0" if it has none.
"""
function td15_csv(path::AbstractString, header::AbstractVector{<:AbstractString}, rows::AbstractVector{<:AbstractDict})
    open(path, "w") do io
        println(io, join(header, ','))
        for row in rows
            println(io, join((string(get(row, name, "0")) for name in header), ','))
        end
    end
    return nothing
end

"""
    td15_state_values(ncells::Integer, departure::Real, port_departure::Real) -> Vector{Float64}

One state record of 7N + 27 values: bed mole fractions 0.25 and 0.75, device ports 0.5
and 0.5, every other value 1; the N2 fraction of cell 3 raised by `departure`, and the N2
fraction of the outlet port of the last device by `port_departure`.
"""
function td15_state_values(ncells::Integer, departure::Real, port_departure::Real)
    N = ncells
    values = ones(7N + 27)
    for k in 1:N
        values[N + 2k - 1], values[N + 2k] = 0.25, 0.75
    end
    values[N + 6] += departure
    for d in 0:2, port in (3, 7)
        values[7N + 9d + port], values[7N + 9d + port + 1] = 0.5, 0.5
    end
    values[7N + 26] += port_departure
    return values
end

"""
    td15_fabricate(root::AbstractString, name::AbstractString, config::AbstractString, data::NamedTuple) -> String

A fabricated run directory `name` in `root` of a 3-cycle run with one warm-up cycle and
the training config at `config`: every output of plan Sec. 2.11 with the synthetic values
of `data` (per cycle: `Pu`, `Re`, `E_evac`, `residual_CO2`, `residual_N2`, `bound`,
`y_feed_mean`, `v_feed_mean`, `t_ads`, `P_I`, `baseline_t_ads`, `baseline_P_I`,
`inventory_gas`, `inventory_adsorbed`, `wall`, `segments`, `compile`; `load_timing`;
`css_timing`, empty for none; `maxrss`, `total_memory`, `hostname`, `finished`,
`departure`; optionally `css_rows`, the rows of css.csv, `nothing` for no file, by default
one converged `steady` row without fallback if `css_timing` is not empty and no file
otherwise); two points per cycle (cycle start, adsorption start), each with a state record.
"""
function td15_fabricate(root::AbstractString, name::AbstractString, config::AbstractString, data::NamedTuple)
    training = td15_sandbox(TD15_TRAINING)
    constant = (symbol::Symbol) -> sandbox_global(training, symbol)
    directory = mkpath(joinpath(root, name))
    cp(config, joinpath(directory, "config.toml"))
    provenance = Dict{String, Any}(
        "start_time" => "2026-12-14T08:00:00.000Z", "maxrss_bytes" => data.maxrss, "total_memory_bytes" => data.total_memory,
        "hostname" => data.hostname, "cpu_model" => "synthetic", "seed" => 1, "commit" => "0"^40,
    )
    data.finished && (provenance["end_time"] = "2026-12-14T09:00:00.000Z")
    open(io -> TOML.print(io, provenance), joinpath(directory, "provenance.toml"), "w")
    open(io -> TOML.print(io, Dict("script_start" => data.load_timing[1], "loaded" => data.load_timing[2], "built" => data.load_timing[3])), joinpath(directory, "load_timing.toml"), "w")
    write(joinpath(directory, "mismatch.toml"), "departures = []\n")
    extract, feed_device = constant(:EXTRACT_DEVICE), constant(:FEED_DEVICE)
    cycles = [
        Dict{String, Any}(
            "cycle" => k, "warmup" => k == 1, "class" => "small", "Pu" => data.Pu[k], "Re" => data.Re[k],
            "E_evac_J" => data.E_evac[k], "n_CO2_$(extract)_evac_mol" => 1.0, "duration_press_s" => 15.0,
            "duration_ads_s" => 15.0, "duration_bd_s" => 30.0, "duration_evac_s" => 40.0, "n_N2_$(extract)_evac_mol" => 1.0,
            "n_CO2_$(feed_device)_press_mol" => 1.0, "n_CO2_$(feed_device)_ads_mol" => 1.0,
            "residual_CO2_mol" => data.residual_CO2[k], "residual_N2_mol" => data.residual_N2[k], "bound_mol" => data.bound[k],
            "y_feed_mean" => data.y_feed_mean[k], "v_feed_mean_m_s" => data.v_feed_mean[k],
            "t_ads_committed_s" => data.t_ads[k], "t_ads_realised_s" => data.t_ads[k], "P_I_committed_Pa" => data.P_I[k],
        ) for k in 1:3
    ]
    td15_csv(joinpath(directory, "cycles.csv"), constant(:CYCLES_HEADER), cycles)
    decisions = [
        Dict{String, Any}(
            "cycle" => k, "warmup" => k == 1, "feedback" => true, "baseline_t_ads_s" => data.baseline_t_ads[k],
            "baseline_P_I_Pa" => data.baseline_P_I[k], "t_ads_s" => data.t_ads[k], "P_I_Pa" => data.P_I[k], "class" => "small",
        ) for k in 1:3
    ]
    td15_csv(joinpath(directory, "decisions.csv"), constant(:DECISIONS_HEADER), decisions)
    timing = [
        Dict{String, Any}("cycle" => k, "wall_s" => data.wall[k], "segments" => data.segments[k], "compile_s" => data.compile[k])
            for k in 1:3
    ]
    td15_csv(joinpath(directory, "timing.csv"), constant(:TRAINING_TIMING_HEADER), timing)
    points = Dict{String, Any}[]
    for k in 1:3, (j, label) in enumerate(("cycle_start", "ads_start"))
        push!(
            points, Dict{String, Any}(
                "cycle" => k, "point" => j, "label" => label, "step" => label == "cycle_start" ? "press" : "ads",
                "N_bed_CO2_gas_mol" => data.inventory_gas[k], "N_bed_CO2_adsorbed_mol" => data.inventory_adsorbed[k],
            ),
        )
    end
    td15_csv(joinpath(directory, "points.csv"), constant(:POINTS_HEADER), points)
    ncells = TOML.parsefile(config)["numerics"]["ncells"]
    index = [
        Dict{String, Any}(
            "cycle" => p["cycle"], "point" => p["point"], "label" => p["label"], "file" => "states_0001.bin", "record" => r,
            "values" => 7ncells + 27,
        ) for (r, p) in enumerate(points)
    ]
    td15_csv(joinpath(directory, "states_index.csv"), constant(:STATES_INDEX_HEADER), index)
    records = [td15_state_values(ncells, r == 2 ? data.departure : 0.0, r == 3 ? data.port_departure : 0.0) for r in eachindex(points)]
    write(joinpath(directory, "states_0001.bin"), htol.(reduce(vcat, records)))
    td15_csv(joinpath(directory, "feed.csv"), constant(:FEED_HEADER), [Dict{String, Any}("cycle" => 1)])
    td15_csv(joinpath(directory, "measurements.csv"), ["cycle", "step", "t_s", "t_run_s"], [Dict{String, Any}("cycle" => 1)])
    steady = [Dict{String, Any}("phase" => "steady", "converged" => true, "index" => "", "iterations" => 3, "frozen" => false, "fallback" => "none")]
    css_rows = get(data, :css_rows, isempty(data.css_timing) ? nothing : steady)
    css_rows === nothing || td15_csv(joinpath(directory, "css.csv"), sandbox_global(training, :CSS_HEADER), css_rows)
    if !isempty(data.css_timing)
        td15_csv(
            joinpath(directory, "css_timing.csv"), sandbox_global(training, :TIMING_HEADER),
            [Dict{String, Any}("index" => j - 1, "wall_s" => w) for (j, w) in enumerate(data.css_timing)],
        )
    end
    return directory
end

"""
    td15_training_config(path::AbstractString; change::Function = identity) -> String

The training config of the fabricated runs, written to `path`: the training smoke config
on the Newton route (the `[css]` entries of css_cycle_smoke.toml with its Newton
`nonlinear_tolerance` and `keep_step_pattern`, as TD11 builds it), changed by
`change(parsed)`.
"""
function td15_training_config(path::AbstractString; change::Function = identity)
    parsed = TOML.parsefile(TD15_TRAINING_SMOKE)
    css_smoke = TOML.parsefile(joinpath(TD15_ROOT, "experiments", "configs", "css_cycle_smoke.toml"))
    parsed["initial"]["route"] = "newton"
    parsed["css"] = merge(
        css_smoke["css"],
        Dict("nonlinear_tolerance" => css_smoke["numerics"]["nonlinear_tolerance"], "keep_step_pattern" => css_smoke["numerics"]["keep_step_pattern"]),
    )
    change(parsed)
    open(io -> TOML.print(io, parsed), path, "w")
    return path
end

"""
    td15_batch(path::AbstractString, concurrency::Integer, members::AbstractVector) -> String

A launcher batch config at `path`: seed 7, one phase at `concurrency` with `members`.
"""
function td15_batch(path::AbstractString, concurrency::Integer, members::AbstractVector)
    batch = Dict{String, Any}(
        "seed" => 7, "prepare" => true, "member_timeout" => 1.0, "phases" => [Dict{String, Any}("concurrency" => concurrency, "members" => members)],
    )
    open(io -> TOML.print(io, batch), path, "w")
    return path
end

"""
    td15_directory_bytes(directory::AbstractString) -> Int

The bytes of every file in `directory`.
"""
td15_directory_bytes(directory::AbstractString) = sum(filesize, readdir(directory; join = true))

"""
    td15_sample_variance(x::AbstractVector{<:Real}) -> Float64

Σ (x - x̄)² / (n - 1), x̄ = Σ x / n.
"""
td15_sample_variance(x::AbstractVector{<:Real}) = (m = sum(x) / length(x); sum((x .- m) .^ 2) / (length(x) - 1))

@testset "TD15: the pilot report on fabricated run directories: every output cell as computed by hand; the launch batch and manifest by the rule of Sec. 2.13 [plan Secs. 2.12, 2.13; criteria P1-P11]" begin
    root, work = mktempdir(), mktempdir()
    # The training config of the fabricated runs: the smoke config with 3 cycles, one a
    # warm-up (N = 10, base case, t_ads in [10, 20] s, P_I in [15, 30] kPa), on the Newton
    # route, the launch's kind.
    smoke = TOML.parsefile(TD15_TRAINING_SMOKE)
    @test (smoke["run"]["cycles"], smoke["run"]["warmup_cycles"]) == (3, 1)
    config = td15_training_config(joinpath(work, "training.toml"))
    p = haghpanah2013_parameters()
    M = (E::Real) -> E_T(E, 1.0, p.energy)
    common = (;
        bound = fill(2.0^-20, 3), y_feed_mean = [0.5, 0.25, 0.125], v_feed_mean = [0.1, 0.1, 0.1], maxrss = 2^30,
        total_memory = 2^34, hostname = "mac", finished = true, departure = 0.0, port_departure = 0.0, segments = [10, 4, 4],
        compile = [5.0, 0.0, 0.5], baseline_P_I = [20000.0, 20000.0, 20000.0],
    )
    a = (;
        common..., Pu = [0.5, 0.75, 0.875], Re = [0.25, 0.5, 0.625], E_evac = [1000.0, 1000.0, 1000.0],
        residual_CO2 = [0.0, 2.0^-21, 0.0], residual_N2 = [0.0, -2.0^-22, 0.0], t_ads = [15.0, 12.0, 18.0],
        P_I = [22000.0, 20000.0, 26000.0], baseline_t_ads = [15.0, 14.0, 16.0], inventory_gas = [9.0, 1.0, 2.0],
        inventory_adsorbed = [9.0, 3.0, 6.0], wall = [8.0, 2.0, 4.0], load_timing = (100.0, 104.0, 106.0),
        css_timing = [16.0, 2.0], departure = 2.0^-40,
    )
    b = (;
        a..., Pu = [0.5, 0.75, 0.875 + 2.0^-10], Re = [0.25, 0.5 + 2.0^-12, 0.625], E_evac = [1000.5, 1000.0, 1000.0],
        residual_CO2 = [0.0, 0.0, 2.0^-20 + 2.0^-50], residual_N2 = [0.0, 0.0, 0.0], t_ads = [15.0, 11.0, 11.0],
        P_I = [22000.0, 20000.0, 20000.0],
        wall = [4.0, 1.0, 1.0], segments = [4, 2, 2], compile = [1.0, 0.0, 0.0], load_timing = (0.0, 1.0, 2.0),
        css_timing = [0.0], departure = 0.0, port_departure = 2.0^-41, maxrss = 2^31,
    )
    a_cluster = (;
        a..., Pu = [0.5, 0.75 + 2.0^-14, 0.875], wall = [16.0, 4.0, 8.0], load_timing = (0.0, 8.0, 12.0),
        css_timing = [32.0, 4.0], maxrss = 2^30 + 2^29, total_memory = 2^37, hostname = "node",
    )
    c = (; b..., finished = false)
    dirs = Dict(
        "a_mac" => td15_fabricate(root, "run_a_mac", config, a), "b_mac" => td15_fabricate(root, "run_b_mac", config, b),
        "c_mac" => td15_fabricate(root, "run_c_mac", config, c),
        "a_cluster" => td15_fabricate(mkpath(joinpath(root, "cluster")), "run_a_cluster", config, a_cluster),
    )
    # The templates: two members of 3 and 10 cycles (the second twice), a 4 GiB job.
    member_config = (cycles::Integer) -> begin
        parsed = TOML.parsefile(TD15_TRAINING_SMOKE)
        parsed["run"]["cycles"] = cycles
        path = joinpath(work, "member_$cycles.toml")
        open(io -> TOML.print(io, parsed), path, "w")
        path
    end
    members = [
        Dict{String, Any}("script" => "experiments/mpc_training.jl", "config" => member_config(3), "replicates" => 1),
        Dict{String, Any}("script" => "experiments/mpc_training.jl", "config" => member_config(10), "replicates" => 2),
    ]
    batch_template = joinpath(work, "batch.toml")
    batch = Dict{String, Any}(
        "seed" => 7, "prepare" => true, "member_timeout" => 1.0, "phases" => [Dict{String, Any}("concurrency" => 1, "members" => members)],
    )
    open(io -> TOML.print(io, batch), batch_template, "w")
    manifest_template = joinpath(work, "manifest.toml")
    manifest = Dict{String, Any}("seed" => 7, "job" => Dict{String, Any}("memory_bytes" => 2^32, "walltime_s" => 60), "members" => members)
    open(io -> TOML.print(io, manifest), manifest_template, "w")
    # The pilot's Mac batch at concurrency 6, the launch's: no slowdown here.
    pilot_batch = td15_batch(joinpath(work, "pilot_batch.toml"), 6, members)
    report_config = Dict{String, Any}(
        "seed" => 1, "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => 1),
        "inputs" => Dict(
            "reference_file" => "test/reference/haghpanah2013.toml", "purity_entry" => "v7-purity-min-pl0.07bar",
            "recovery_entry" => "v7-recovery-min-pl0.07bar", "energy_entry" => "v7-energy-pl0.07bar",
            "batch_template" => batch_template, "manifest_template" => manifest_template, "pilot_batch" => pilot_batch,
        ),
        "criteria" => Dict(
            "plant_rule_divisor" => 3.0, "machines_divisor" => 30.0, "b_fp_mol" => 1.0e-12, "memory_fraction" => 0.75,
            "max_concurrency" => 10, "qos_walltime_s" => 259200.0, "qos_fraction" => 0.5, "mac_total_limit_s" => 86400.0,
            "timeout_factor" => 2.0, "concurrency_slowdown" => 1.8,
        ),
        "coverage" => Dict("bins" => 2, "lags" => [1, 2]),
        "runs" => [
            Dict("stem" => "a", "mac" => "run_a_mac", "cluster" => "cluster/run_a_cluster"), Dict("stem" => "b", "mac" => "run_b_mac"),
            Dict("stem" => "c", "mac" => "run_c_mac"),
        ],
        "pairs" => [
            Dict("kind" => "layout", "first" => "a", "second" => "b"), Dict("kind" => "hold", "first" => "a", "second" => "b"),
            Dict("kind" => "restart", "first" => "a", "second" => "b"),
        ],
        "projection" => [Dict("name" => "set1", "runs" => 7, "cycles_after_warmup" => 4, "warmup_cycles" => 1)],
    )
    report_path = joinpath(work, "mpc_training_report.toml")
    open(io -> TOML.print(io, report_config), report_path, "w")
    repository_before = smoke_repository_files(TD15_ROOT)
    directory = td15_report(report_path, root)
    @test smoke_repository_files(TD15_ROOT) == repository_before
    @test dirname(directory) == root

    # Plant rule: one third of each V7 atol of the 0.07 bar row (M10), read from the reference.
    reference = Dict(entry.id => entry for entry in load_reference(joinpath(TD15_ROOT, "test", "reference", "haghpanah2013.toml")))
    atol = (id::AbstractString) -> reference[id].atol
    rule = (atol("v7-purity-min-pl0.07bar") / 3.0, atol("v7-recovery-min-pl0.07bar") / 3.0, atol("v7-energy-pl0.07bar") / 3.0)
    machines_rule = (atol("v7-purity-min-pl0.07bar") / 30.0, atol("v7-recovery-min-pl0.07bar") / 30.0, atol("v7-energy-pl0.07bar") / 30.0)
    s = (x::Any) -> x === nothing ? "" : string(x)

    @testset "runs.csv" begin
        rows = td15_rows(directory, "runs.csv")
        @test [(r["stem"], r["machine"]) for r in rows] == [("a", "mac"), ("a", "cluster"), ("b", "mac"), ("c", "mac")]
        expected = Dict(
            ("a", "mac") => Dict(
                "run_directory" => "run_a_mac", "complete" => "true", "problems" => "", "hostname" => "mac",
                "cpu_model" => "synthetic", "total_memory_bytes" => s(2^34), "maxrss_bytes" => s(2^30),
                "job_memory_bytes" => s(2^32), "maxrss_over_job" => s(0.25), "cycles" => "3", "warmup_cycles" => "1",
                "load_s" => s(4.0), "build_s" => s(2.0), "newton_s" => s(16.0), "initial_state_s" => s(18.0),
                "startup_s" => s(24.0), "cycle_wall_mean_s" => s(3.0), "wall_per_segment_s" => s(0.75), "compile_s" => s(5.5),
                "bytes" => s(td15_directory_bytes(dirs["a_mac"])), "bytes_per_cycle" => s(td15_directory_bytes(dirs["a_mac"]) / 3),
                "max_residual_ratio" => s(0.5), "balance_within_bound" => "true", "max_mole_fraction_departure" => s(2.0^-40),
                "newton_converged" => "true",
            ),
            ("a", "cluster") => Dict(
                "run_directory" => "cluster/run_a_cluster", "complete" => "true", "problems" => "", "hostname" => "node",
                "cpu_model" => "synthetic", "total_memory_bytes" => s(2^37), "maxrss_bytes" => s(2^30 + 2^29),
                "job_memory_bytes" => s(2^32), "maxrss_over_job" => s(0.375), "cycles" => "3", "warmup_cycles" => "1",
                "load_s" => s(8.0), "build_s" => s(4.0), "newton_s" => s(32.0), "initial_state_s" => s(36.0),
                "startup_s" => s(48.0), "cycle_wall_mean_s" => s(6.0), "wall_per_segment_s" => s(1.5), "compile_s" => s(5.5),
                "bytes" => s(td15_directory_bytes(dirs["a_cluster"])),
                "bytes_per_cycle" => s(td15_directory_bytes(dirs["a_cluster"]) / 3), "max_residual_ratio" => s(0.5),
                "balance_within_bound" => "true", "max_mole_fraction_departure" => s(2.0^-40), "newton_converged" => "true",
            ),
            ("b", "mac") => Dict(
                "run_directory" => "run_b_mac", "complete" => "true", "problems" => "", "hostname" => "mac",
                "cpu_model" => "synthetic", "total_memory_bytes" => s(2^34), "maxrss_bytes" => s(2^31),
                "job_memory_bytes" => s(2^32), "maxrss_over_job" => s(0.5), "cycles" => "3", "warmup_cycles" => "1",
                "load_s" => s(1.0), "build_s" => s(1.0), "newton_s" => s(0.0), "initial_state_s" => s(0.0), "startup_s" => s(2.0),
                "cycle_wall_mean_s" => s(1.0), "wall_per_segment_s" => s(0.5), "compile_s" => s(1.0),
                "bytes" => s(td15_directory_bytes(dirs["b_mac"])), "bytes_per_cycle" => s(td15_directory_bytes(dirs["b_mac"]) / 3),
                "max_residual_ratio" => s(1 + 2.0^-30), "balance_within_bound" => "true", "max_mole_fraction_departure" => s(2.0^-41),
                "newton_converged" => "true",
            ),
        )
        for row in rows
            key = (row["stem"], row["machine"])
            if key == ("c", "mac")
                @test row["complete"] == "false"
                @test row["problems"] == "no end_time"
                @test row["run_directory"] == "run_c_mac"
                @test all(name -> isempty(row[name]), setdiff(keys(row), ("stem", "machine", "run_directory", "complete", "problems")))
            else
                @testset "$key $name" for name in sort!(collect(keys(expected[key])))
                    @test row[name] == expected[key][name]
                end
                @test Set(keys(row)) == Set([collect(keys(expected[key])); "stem"; "machine"])
            end
        end
    end

    @testset "pairs.csv" begin
        rows = td15_rows(directory, "pairs.csv")
        @test [(r["kind"], r["first"], r["second"], r["first_machine"], r["second_machine"]) for r in rows] ==
            [("layout", "a", "b", "mac", "mac"), ("hold", "a", "b", "mac", "mac"), ("restart", "a", "b", "mac", "mac"), ("machines", "a", "a", "mac", "cluster")]
        d_E = abs(M(1000.5) - M(1000.0))
        for row in rows[1:3]
            @test row["cycles_compared"] == "3"
            @test row["max_abs_diff_Pu"] == s(2.0^-10)
            @test row["max_abs_diff_Re"] == s(2.0^-12)
            @test row["max_abs_diff_E_T_J_kg"] == s(d_E)
            @test (row["limit_Pu"], row["limit_Re"], row["limit_E_T_J_kg"]) == s.(rule)
            @test row["within"] == string(2.0^-10 <= rule[1] && 2.0^-12 <= rule[2] && d_E <= rule[3])
        end
        @test rows[1]["within"] == "false"
        @test [r["identical_rows"] for r in rows] == ["", "", "false", ""]
        machines = rows[4]
        @test machines["cycles_compared"] == "3"
        @test (machines["max_abs_diff_Pu"], machines["max_abs_diff_Re"], machines["max_abs_diff_E_T_J_kg"]) == (s(2.0^-14), s(0.0), s(0.0))
        @test (machines["limit_Pu"], machines["limit_Re"], machines["limit_E_T_J_kg"]) == s.(machines_rule)
        @test machines["within"] == "true"
    end

    @testset "coverage.csv" begin
        rows = td15_rows(directory, "coverage.csv")
        @test [(r["stem"], r["machine"]) for r in rows] == [("a", "mac"), ("a", "cluster"), ("b", "mac")]
        # Cycles 2 and 3 (after the warm-up). Run a: decisions (12 s, 20 kPa) and (18 s,
        # 26 kPa) fall in cells (1, 1) and (2, 2) of the 2 × 2 grid over the bounds; the
        # perturbations about the baseline are -2 and 2 s, 0 and 6 kPa; the CO2 inventory
        # at the start of adsorption 4 and 8 mol.
        expected_a = Dict(
            "cycles_used" => "2", "cells_hit" => "2", "cells" => "4", "coverage_fraction" => s(0.5),
            "perturbation_share_t_ads" => s(td15_sample_variance([-2.0, 2.0]) / td15_sample_variance([12.0, 18.0])),
            "perturbation_share_P_I" => s(1.0), "corr_t_ads_y_feed_mean" => s(-1.0), "corr_t_ads_inventory_CO2" => s(1.0),
            "inventory_CO2_min_mol" => s(4.0), "inventory_CO2_max_mol" => s(8.0),
            "autocorr_Pu_lag1" => s(-0.5), "autocorr_Re_lag1" => s(-0.5), "autocorr_y_feed_mean_lag1" => s(-0.5),
            "autocorr_v_feed_mean_lag1" => "", "autocorr_Pu_lag2" => "", "autocorr_Re_lag2" => "",
            "autocorr_y_feed_mean_lag2" => "", "autocorr_v_feed_mean_lag2" => "",
        )
        @test parse(Float64, expected_a["perturbation_share_t_ads"]) == 8.0 / 18.0
        for row in rows[1:2]
            @testset "a $(row["machine"]) $name" for name in sort!(collect(keys(expected_a)))
                @test row[name] == expected_a[name]
            end
        end
        # Run b: both decisions at 11 s and 20 kPa, one cell; no variance in t_ads.
        expected_b = merge(
            expected_a, Dict(
                "cells_hit" => "1", "coverage_fraction" => s(0.25), "perturbation_share_t_ads" => "",
                "perturbation_share_P_I" => "", "corr_t_ads_y_feed_mean" => "", "corr_t_ads_inventory_CO2" => "",
                "autocorr_Re_lag1" => s(-0.5),
            ),
        )
        @testset "b $name" for name in sort!(collect(keys(expected_b)))
            @test rows[3][name] == expected_b[name]
        end
    end

    # Costs: Mac, pooled over cycles 2 and 3 of a and b, (2 + 4 + 1 + 1) / 4 = 2 s per
    # cycle, start-up the median of 24 and 2 s; cluster 6 s per cycle and 48 s.
    mac_c = 6   # floor(0.75 × 2^34 / 2^31): memory-limited, below the 10 of the rule
    @testset "projection.csv" begin
        rows = td15_rows(directory, "projection.csv")
        expected = [
            ("member", "member_3", "1", "3", "mac", 13.0, 2.0, 19.0, 19.0, "6", 19.0),
            ("member", "member_10", "2", "10", "mac", 13.0, 2.0, 33.0, 66.0, "6", 33.0),
            ("set", "set1", "7", "5", "mac", 13.0, 2.0, 23.0, 161.0, "6", 46.0),
            ("member", "member_3", "1", "3", "cluster", 48.0, 6.0, 66.0, 66.0, "", 66.0),
            ("member", "member_10", "2", "10", "cluster", 48.0, 6.0, 108.0, 216.0, "", 108.0),
            ("set", "set1", "7", "5", "cluster", 48.0, 6.0, 78.0, 546.0, "", 78.0),
        ]
        @test length(rows) == length(expected)
        for (row, e) in zip(rows, expected)
            @test (row["kind"], row["name"], row["runs"], row["cycles"], row["machine"]) == e[1:5]
            @test (row["startup_s"], row["cost_per_cycle_s"], row["run_time_s"], row["total_s"]) == s.(e[6:9])
            @test row["slowdown"] == s(1.0)
            @test (row["concurrency"], row["makespan_s"]) == (e[10], s(e[11]))
        end
    end

    @testset "launch.csv and the launch batch configs (Sec. 2.13)" begin
        rows = td15_rows(directory, "launch.csv")
        @test [r["machine"] for r in rows] == ["mac", "cluster"]
        mac, cluster = rows
        @test (mac["peak_maxrss_bytes"], mac["total_memory_bytes"], mac["memory_limited_concurrency"], mac["concurrency"]) ==
            (s(2^31), s(2^34), "6", "6")
        # Timeout: 2 × the longest projected member, 33 s on the Mac.
        @test (mac["longest_projected_s"], mac["member_timeout_s"]) == (s(33.0), "66")
        # The pilot ran at 6, the launch concurrency: no slowdown; the cost pools a and b.
        @test (mac["pilot_concurrency"], mac["slowdown"], mac["cost_runs"]) == ("6", s(1.0), "2")
        @test (cluster["slowdown"], cluster["cost_runs"]) == (s(1.0), "1")
        @test (mac["job_memory_bytes"], mac["walltime_s"]) == ("", "")
        @test mac["written"] == "launch_batch.toml"
        # Job memory: the cluster peak over 0.75, in whole MiB; walltime 2 × 108 s.
        @test (cluster["peak_maxrss_bytes"], cluster["longest_projected_s"]) == (s(2^30 + 2^29), s(108.0))
        @test (cluster["job_memory_bytes"], cluster["walltime_s"]) == (s(2^31), "216")
        @test cluster["written"] == "launch_manifest.toml"
        @test mac["basis"] == "mac pilot runs"
        @test cluster["basis"] == "cluster pilot runs"
        launch_batch = TOML.parsefile(joinpath(directory, "launch_batch.toml"))
        expected_batch = deepcopy(batch)
        expected_batch["phases"][1]["concurrency"] = mac_c
        expected_batch["member_timeout"] = 66
        @test launch_batch == expected_batch
        launch_manifest = TOML.parsefile(joinpath(directory, "launch_manifest.toml"))
        expected_manifest = deepcopy(manifest)
        expected_manifest["job"] = Dict("memory_bytes" => 2^31, "walltime_s" => 216)
        @test launch_manifest == expected_manifest
    end

    @testset "criteria.csv" begin
        rows = td15_rows(directory, "criteria.csv")
        expected = [
            ("P1", "fail", "1", "0", "c (mac): no end_time"),
            ("P2", "pass", s(1 + 2.0^-30), "", ""),
            ("P3", "pass", s(2.0^-40), s(CO2CaptureAdsorptionModels.MOLE_FRACTION_SUM_TOLERANCE), ""),
            ("P4", "fail", "1", "0", "a/b"),
            ("P5", "pass", "0", "0", ""),
            ("P6", "fail", "1", "0", "a/b"),
            ("P7", "pass", s(0.5), s(0.75), ""),
            ("P8 (cluster)", "pass", s(108.0), s(129600.0), ""),
            ("P8 (Mac)", "pass", s(46.0), s(86400.0), ""),
            ("P9", "fail", "1", "0", "a/b"),
            ("P10", "pass", "0", "0", ""),
            ("P11", "reported", "", "", "coverage.csv"),
        ]
        @test [(r["criterion"], r["status"], r["value"], r["limit"], r["detail"]) for r in rows] == expected
    end

    @testset "criteria not evaluated without their inputs" begin
        # Only run b on the Mac: no pair, no cluster run.
        alone = deepcopy(report_config)
        alone["runs"] = [Dict("stem" => "b", "mac" => "run_b_mac")]
        delete!(alone, "pairs")
        # A cap below the memory-limited 6: the launch concurrency is the smaller (Sec. 2.13).
        alone["criteria"]["max_concurrency"] = 4
        path = joinpath(mktempdir(), "alone.toml")
        open(io -> TOML.print(io, alone), path, "w")
        alone_directory = td15_report(path, root)
        mac = first(td15_rows(alone_directory, "launch.csv"))
        @test (mac["memory_limited_concurrency"], mac["concurrency"]) == ("6", "4")
        @test only(TOML.parsefile(joinpath(alone_directory, "launch_batch.toml"))["phases"])["concurrency"] == 4
        # The array task's memory from the Mac peak, said so, when no cluster run exists.
        cluster = last(td15_rows(alone_directory, "launch.csv"))
        @test (cluster["job_memory_bytes"], cluster["basis"]) == (s(cld(2^31, 3 * 2^18) * 2^20), "mac pilot runs: no complete cluster run")
        rows = td15_rows(alone_directory, "criteria.csv")
        status = Dict(r["criterion"] => r["status"] for r in rows)
        for criterion in ("P4", "P6", "P8 (cluster)", "P9", "P10")
            @test status[criterion] == "not evaluated"
        end
        @test status["P1"] == "pass"
        @test status["P5"] == "pass"
        @test !any(r -> r["status"] == "pass" && isempty(r["value"]), rows)
    end
end

"""
    td15_fabricated_report(runs::AbstractVector; pilot_concurrency::Integer = 6, projection::Bool = true, members::Bool = true) -> String

The report over fabricated runs, each `(stem, directory name, run config, data)`, all on
the Mac but those whose name starts with "cluster/", in a new results root: the
templates of TD15 (members of 3 and 10 cycles, the second twice; a 4 GiB job; none if
not `members`), the pilot batch at `pilot_concurrency`, TD15's criteria with
`concurrency_slowdown` 1.8, and the set of TD15 (7 runs of 5 cycles) if `projection`.
The report's run directory.
"""
function td15_fabricated_report(runs::AbstractVector; pilot_concurrency::Integer = 6, projection::Bool = true, members::Bool = true)
    root, work = mktempdir(), mktempdir()
    entries = Dict{String, Vector{Any}}()
    for (stem, name, config, data) in runs
        machine = startswith(name, "cluster/") ? "cluster" : "mac"
        td15_fabricate(mkpath(joinpath(root, dirname(name))), basename(name), config, data)
        push!(get!(entries, stem, Any[]), machine => name)
    end
    member_config = (cycles::Integer) -> td15_training_config(joinpath(work, "member_$cycles.toml"); change = parsed -> parsed["run"]["cycles"] = cycles)
    listed = members ? [
            Dict{String, Any}("script" => "experiments/mpc_training.jl", "config" => member_config(3), "replicates" => 1),
            Dict{String, Any}("script" => "experiments/mpc_training.jl", "config" => member_config(10), "replicates" => 2),
        ] : Dict{String, Any}[]
    manifest_template = joinpath(work, "manifest.toml")
    manifest = Dict{String, Any}("seed" => 7, "job" => Dict{String, Any}("memory_bytes" => 2^32, "walltime_s" => 60), "members" => listed)
    open(io -> TOML.print(io, manifest), manifest_template, "w")
    config = Dict{String, Any}(
        "seed" => 1, "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => 1),
        "inputs" => Dict(
            "reference_file" => "test/reference/haghpanah2013.toml", "purity_entry" => "v7-purity-min-pl0.07bar",
            "recovery_entry" => "v7-recovery-min-pl0.07bar", "energy_entry" => "v7-energy-pl0.07bar",
            "batch_template" => td15_batch(joinpath(work, "batch.toml"), 1, listed), "manifest_template" => manifest_template,
            "pilot_batch" => td15_batch(joinpath(work, "pilot.toml"), pilot_concurrency, listed),
        ),
        "criteria" => Dict(
            "plant_rule_divisor" => 3.0, "machines_divisor" => 30.0, "b_fp_mol" => 1.0e-12, "memory_fraction" => 0.75,
            "max_concurrency" => 10, "qos_walltime_s" => 259200.0, "qos_fraction" => 0.5, "mac_total_limit_s" => 86400.0,
            "timeout_factor" => 2.0, "concurrency_slowdown" => 1.8,
        ),
        "coverage" => Dict("bins" => 2, "lags" => [1]),
        "runs" => [Dict{String, Any}("stem" => stem, pairs...) for (stem, pairs) in sort!(collect(entries); by = first)],
    )
    projection && (config["projection"] = [Dict("name" => "set1", "runs" => 7, "cycles_after_warmup" => 4, "warmup_cycles" => 1)])
    path = joinpath(work, "report.toml")
    open(io -> TOML.print(io, config), path, "w")
    return td15_report(path, root)
end

"""
    td15_run_data(changes::NamedTuple = (;)) -> NamedTuple

The synthetic data of TD15's run a (complete, on the Newton route, wall 8, 2, 4 s, start-up
4 + 2 + 18 = 24 s, peak 2^31 bytes of 2^34), with the entries of `changes` replacing its own.
"""
function td15_run_data(changes::NamedTuple = (;))
    data = (;
        Pu = [0.5, 0.75, 0.875], Re = [0.25, 0.5, 0.625], E_evac = [1000.0, 1000.0, 1000.0], residual_CO2 = zeros(3),
        residual_N2 = zeros(3), bound = fill(2.0^-20, 3), y_feed_mean = [0.5, 0.25, 0.125], v_feed_mean = [0.1, 0.1, 0.1],
        t_ads = [15.0, 12.0, 18.0], P_I = [22000.0, 20000.0, 26000.0], baseline_t_ads = [15.0, 14.0, 16.0],
        baseline_P_I = [20000.0, 20000.0, 20000.0], inventory_gas = [9.0, 1.0, 2.0], inventory_adsorbed = [9.0, 3.0, 6.0],
        wall = [8.0, 2.0, 4.0], segments = [10, 4, 4], compile = [5.0, 0.0, 0.5], load_timing = (100.0, 104.0, 106.0),
        css_timing = [16.0, 2.0], maxrss = 2^31, total_memory = 2^34, hostname = "mac", finished = true, departure = 0.0,
        port_departure = 0.0,
    )
    return merge(data, changes)
end

@testset "TD15: P1 and P5 on the Newton route: exactly one steady row in css.csv, converged, no fallback at its cap [plan Sec. 2.12, P1, P5; D010]" begin
    work = mktempdir()
    config = td15_training_config(joinpath(work, "training.toml"))
    row = (phase::AbstractString, converged::Bool, fallback::AbstractString) ->
    Dict{String, Any}("phase" => phase, "converged" => converged, "index" => "", "iterations" => 3, "frozen" => false, "fallback" => fallback)
    cases = [
        ("good", [row("confirm_newton_steps", true, ""), row("steady", true, "none")], ""),
        ("two_steady", [row("steady", true, "none"), row("steady", true, "none")], "css.csv has 2 steady rows"),
        ("no_steady", [row("confirm_newton_steps", true, "")], "css.csv has 0 steady rows"),
        ("no_css", nothing, "css.csv has 0 steady rows"),
        ("not_converged", [row("steady", false, "none")], "Newton's method did not converge"),
        ("cap", [row("steady", true, "cap")], "the fallback reached its cap"),
    ]
    runs = [(stem, "run_$stem", config, td15_run_data((; css_rows))) for (stem, css_rows, _) in cases]
    directory = td15_fabricated_report(runs)
    rows = Dict(r["stem"] => r for r in td15_rows(directory, "runs.csv"))
    @test (rows["good"]["complete"], rows["good"]["problems"]) == ("true", "")
    @test (rows["two_steady"]["complete"], rows["two_steady"]["problems"]) == ("false", "css.csv has 2 steady rows for one steady state")
    @test (rows["no_steady"]["complete"], rows["no_steady"]["problems"]) == ("false", "css.csv has 0 steady rows for one steady state")
    @test (rows["no_css"]["complete"], rows["no_css"]["problems"]) == ("false", "missing css.csv")
    @test (rows["not_converged"]["complete"], rows["not_converged"]["newton_converged"]) == ("true", "false")
    @test rows["cap"]["complete"] == "true"
    criteria = Dict(r["criterion"] => r for r in td15_rows(directory, "criteria.csv"))
    failed = [(stem, why) for (stem, _, why) in cases if !isempty(why)]
    @test (criteria["P5"]["status"], criteria["P5"]["value"]) == ("fail", string(length(failed)))
    @test criteria["P5"]["detail"] == join(("$stem (mac): $why" for (stem, why) in sort(failed; by = first)), "; ")
    @test criteria["P1"]["value"] == "3"
    # The good run alone passes P5.
    alone = td15_fabricated_report([("good", "run_good", config, td15_run_data())])
    @test only(r for r in td15_rows(alone, "criteria.csv") if r["criterion"] == "P5")["status"] == "pass"
end

@testset "TD15: costs pooled over runs of the launch kind only, the Mac cost scaled by concurrency_slowdown above the pilot's concurrency [plan Secs. 2.12 (P8), 2.13]" begin
    work = mktempdir()
    launch = td15_training_config(joinpath(work, "launch.toml"))
    # Runs not of the launch kind, each far slower than the launch-kind run L: Mocca's
    # layout, the hold interval halved (2 s against the coarse interval 4 s), a restart and
    # the initial-bed start.
    mocca = td15_training_config(
        joinpath(work, "mocca.toml"); change = function (parsed::AbstractDict)
            parsed["layout"] = Dict{String, Any}("mode" => "mocca")
            parsed["excitation"] = Dict{String, Any}("policy" => "nominal")
            parsed["feed"] = Dict{String, Any}("kind" => "constant")
        end
    )
    halved = td15_training_config(joinpath(work, "halved.toml"); change = parsed -> parsed["feed"]["hold"] = 2.0)
    restart = td15_training_config(
        joinpath(work, "restart.toml"); change = function (parsed::AbstractDict)
            parsed["initial"] = Dict{String, Any}("route" => "state", "source_config" => launch, "cycle" => 1)
            delete!(parsed, "css")
        end
    )
    initial_bed = joinpath(work, "initial_bed.toml")
    cp(TD15_TRAINING_SMOKE, initial_bed)
    slow = td15_run_data((; wall = [64.0, 64.0, 64.0], load_timing = (0.0, 64.0, 128.0)))
    runs = [
        ("L", "run_L", launch, td15_run_data()), ("M", "run_M", mocca, slow), ("H", "run_H", halved, slow),
        ("R", "run_R", restart, td15_run_data((; wall = [64.0, 64.0, 64.0], load_timing = (0.0, 64.0, 128.0), css_timing = Float64[]))),
        ("I", "run_I", initial_bed, td15_run_data((; wall = [64.0, 64.0, 64.0], load_timing = (0.0, 64.0, 128.0), css_timing = Float64[]))),
    ]
    # L alone: cycles 2 and 3 at 2 and 4 s, 3 s per cycle; start-up 24 s. The launch
    # concurrency is 6 (floor(0.75 × 2^34 / 2^31)); the pilot ran at 2, so the Mac cost is
    # scaled by 1.8.
    directory = td15_fabricated_report(runs; pilot_concurrency = 2)
    @test all(r -> r["complete"] == "true", td15_rows(directory, "runs.csv"))
    scaled = 3.0 * 1.8
    projection = td15_rows(directory, "projection.csv")
    @test [(r["kind"], r["name"], r["machine"]) for r in projection] == [("member", "member_3", "mac"), ("member", "member_10", "mac"), ("set", "set1", "mac")]
    @test all(r -> (r["startup_s"], r["cost_per_cycle_s"], r["slowdown"], r["concurrency"]) == (string(24.0), string(3.0), string(1.8), "6"), projection)
    @test [r["run_time_s"] for r in projection] == string.([24.0 + 3 * scaled, 24.0 + 10 * scaled, 24.0 + 5 * scaled])
    @test projection[3]["makespan_s"] == string(2 * (24.0 + 5 * scaled))
    mac, cluster = td15_rows(directory, "launch.csv")
    @test (mac["concurrency"], mac["pilot_concurrency"], mac["slowdown"], mac["cost_runs"]) == ("6", "2", string(1.8), "1")
    @test mac["member_timeout_s"] == string(ceil(Int, 2.0 * (24.0 + 10 * scaled)))
    # The array task's walltime from the same runs without the Mac's slowdown.
    @test (cluster["basis"], cluster["slowdown"], cluster["walltime_s"]) == ("mac pilot runs: no complete cluster run", string(1.0), string(ceil(Int, 2.0 * (24.0 + 10 * 3.0))))
    criteria = Dict(r["criterion"] => r for r in td15_rows(directory, "criteria.csv"))
    @test (criteria["P8 (Mac)"]["status"], criteria["P8 (Mac)"]["value"]) == ("pass", string(2 * (24.0 + 5 * scaled)))
    # The pilot at the launch concurrency: no slowdown.
    same = td15_fabricated_report(runs; pilot_concurrency = 6)
    @test all(r -> r["slowdown"] == string(1.0) && r["cost_per_cycle_s"] == string(3.0), td15_rows(same, "projection.csv"))
    @test first(td15_rows(same, "launch.csv"))["member_timeout_s"] == string(ceil(Int, 2.0 * (24.0 + 10 * 3.0)))
end

@testset "TD15: P8 is not evaluated without a projection on its machine [plan Sec. 2.12, P8]" begin
    work = mktempdir()
    config = td15_training_config(joinpath(work, "training.toml"))
    runs = [("a", "run_a_mac", config, td15_run_data()), ("a", "cluster/run_a_cluster", config, td15_run_data((; hostname = "node")))]
    # Members but no set: P8 (cluster) on the members, P8 (Mac) on no set.
    no_sets = Dict(r["criterion"] => r["status"] for r in td15_rows(td15_fabricated_report(runs; projection = false), "criteria.csv"))
    @test (no_sets["P8 (Mac)"], no_sets["P8 (cluster)"]) == ("not evaluated", "pass")
    # Neither members nor sets: nothing projected on either machine.
    nothing_projected = td15_fabricated_report(runs; projection = false, members = false)
    status = Dict(r["criterion"] => r["status"] for r in td15_rows(nothing_projected, "criteria.csv"))
    @test (status["P8 (Mac)"], status["P8 (cluster)"]) == ("not evaluated", "not evaluated")
    @test isempty(td15_rows(nothing_projected, "projection.csv"))
    @test !isfile(joinpath(nothing_projected, "launch_batch.toml"))
    # With a set, both are evaluated.
    both = Dict(r["criterion"] => r["status"] for r in td15_rows(td15_fabricated_report(runs), "criteria.csv"))
    @test (both["P8 (Mac)"], both["P8 (cluster)"]) == ("pass", "pass")
end

@testset "TD15: smoke run of experiments/mpc_training_report.jl on the nominal smoke run of mpc_training.jl [plan Sec. 2.12; smoke conventions]" begin
    source = if @isdefined(td_nominal_run)
        td_nominal_run().directory
    else
        withenv("RESULTS_ROOT" => mktempdir()) do
            sandbox = td15_sandbox(TD15_TRAINING)
            Base.invokelatest(sandbox_global(sandbox, :main), smoke_session_config(TD15_TRAINING_SMOKE))
        end
    end
    config = smoke_session_config(TD15_SMOKE)
    parsed = TOML.parsefile(config)
    root = mktempdir()
    target = only(run["mac"] for run in parsed["runs"])
    cp(source, joinpath(root, target))
    repository_before = smoke_repository_files(TD15_ROOT)
    directory = td15_report(config, root)
    @test smoke_repository_files(TD15_ROOT) == repository_before
    @test read(joinpath(directory, "config.toml")) == read(config)
    @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
    for file in ("runs.csv", "pairs.csv", "coverage.csv", "projection.csv", "launch.csv", "criteria.csv")
        @test isfile(joinpath(directory, file))
    end
    rows = td15_rows(directory, "criteria.csv")
    @test [r["criterion"] for r in rows] == ["P1", "P2", "P3", "P4", "P5", "P6", "P7", "P8 (cluster)", "P8 (Mac)", "P9", "P10", "P11"]
    status = Dict(r["criterion"] => r["status"] for r in rows)
    @test status["P1"] == "pass"
    @test status["P2"] == "pass"
    @test status["P3"] == "pass"
    # The smoke run starts from the initial bed, not the launch's kind: no cost is pooled.
    for criterion in ("P4", "P5", "P6", "P8 (cluster)", "P8 (Mac)", "P9", "P10")
        @test status[criterion] == "not evaluated"
    end
    @test only(td15_rows(directory, "runs.csv"))["complete"] == "true"
    @test isempty(td15_rows(directory, "projection.csv"))
    @test occursin("launch kind", first(td15_rows(directory, "launch.csv"))["basis"])
    @test !isfile(joinpath(directory, "launch_batch.toml"))
end

"""
    td15_pair_runs() -> NamedTuple

Run directories of the two pairs of P4 and P6 (plan Sec. 2.12) from smoke-sized runs of
experiments/mpc_training.jl: `interface` and `mocca`, the nominal-policy, constant-feed
smoke run on the interface's layout and on Mocca's (`[layout] mode = "mocca"`); `source`,
the nominal smoke run, and `restart`, the run that restarts it from the start of cycle 2.
Shared with test/mpc_training.jl when that file ran first in this session; otherwise run
here, each under mktempdir().
"""
function td15_pair_runs()
    if @isdefined(td_layout_runs) && @isdefined(td_restart_run)
        layout, restart = td_layout_runs(), td_restart_run()
        return (; interface = layout.interface.directory, mocca = layout.mocca.directory, source = restart.source, restart = restart.directory)
    end
    sandbox = td15_sandbox(TD15_TRAINING)
    run = (config::AbstractString, root::AbstractString) -> withenv("RESULTS_ROOT" => root) do
        Base.invokelatest(sandbox_global(sandbox, :main), config)
    end
    write_config = function (change::Function)
        parsed = TOML.parsefile(smoke_session_config(TD15_TRAINING_SMOKE))
        change(parsed)
        path = joinpath(mktempdir(), basename(TD15_TRAINING_SMOKE))
        open(io -> TOML.print(io, parsed), path, "w")
        return path
    end
    nominal_constant! = function (parsed::AbstractDict)
        parsed["excitation"] = Dict{String, Any}("policy" => "nominal")
        parsed["feed"] = Dict{String, Any}("kind" => "constant")
        parsed["run"]["cycles"] = 2
        parsed["run"]["warmup_cycles"] = 1
        return parsed
    end
    interface = run(write_config(nominal_constant!), mktempdir())
    mocca = run(write_config(parsed -> nominal_constant!(parsed)["layout"] = Dict{String, Any}("mode" => "mocca")), mktempdir())
    source_config = smoke_session_config(TD15_TRAINING_SMOKE)
    root = mktempdir()
    source = run(source_config, root)
    restart_config = write_config(parsed -> parsed["initial"] = Dict{String, Any}("route" => "state", "source_config" => source_config, "cycle" => 2))
    restart = run(restart_config, root)
    return (; interface, mocca, source, restart)
end

@testset "TD15 (c): the report on a Mocca-layout run with its interface twin and a restarted run with its source evaluates P6 and P4 [plan Sec. 2.12 (P4, P6)]" begin
    runs = td15_pair_runs()
    root = mktempdir()
    for name in (:interface, :mocca, :source, :restart)
        cp(getfield(runs, name), joinpath(root, "run_$name"))
    end
    config = TOML.parsefile(smoke_session_config(TD15_SMOKE))
    config["runs"] = [Dict{String, Any}("stem" => String(name), "mac" => "run_$name") for name in (:interface, :mocca, :source, :restart)]
    config["pairs"] = [
        Dict{String, Any}("kind" => "layout", "first" => "interface", "second" => "mocca"),
        Dict{String, Any}("kind" => "restart", "first" => "source", "second" => "restart"),
    ]
    path = joinpath(mktempdir(), "mpc_training_report_pairs.toml")
    open(io -> TOML.print(io, config), path, "w")
    directory = td15_report(path, root)

    runs_rows = td15_rows(directory, "runs.csv")
    @test [row["stem"] for row in runs_rows] == ["interface", "mocca", "source", "restart"]
    @test all(row -> row["complete"] == "true" && row["problems"] == "", runs_rows)

    # The plant rule (M10) and the per-cycle differences, computed here from both runs' cycles.csv.
    reference = Dict(entry.id => entry for entry in load_reference(joinpath(TD15_ROOT, "test", "reference", "haghpanah2013.toml")))
    rule = Tuple(reference[id].atol / 3.0 for id in ("v7-purity-min-pl0.07bar", "v7-recovery-min-pl0.07bar", "v7-energy-pl0.07bar"))
    training = td15_sandbox(TD15_TRAINING)
    metrics = function (run_directory::AbstractString)
        p = call_sandbox(training, :mpc_training_settings, TOML.parsefile(joinpath(run_directory, "config.toml"))).p
        rows = td15_rows(run_directory, "cycles.csv")
        ledger = function (row::AbstractDict)
            values = [parse(Float64, row[name]) for name in sandbox_global(training, :LEDGER_COLUMNS)]
            n = zeros(2, length(PLANT_DEVICES), length(CYCLE_STEPS))
            j = 0
            for s in eachindex(CYCLE_STEPS), d in eachindex(PLANT_DEVICES), i in 1:2
                n[i, d, s] = values[j += 1]
            end
            return Ledger(n, values[(j + 1):(j + 4)], values[(j + 5):(j + 8)])
        end
        return Dict(parse(Int, row["cycle"]) => (parse(Float64, row["Pu"]), parse(Float64, row["Re"]), cycle_outcome(ledger(row), p).E_T) for row in rows)
    end
    a, b = metrics(runs.interface), metrics(runs.mocca)
    common = sort!(collect(intersect(keys(a), keys(b))))
    d = [maximum(abs(a[k][q] - b[k][q]) for k in common) for q in 1:3]
    s = (x::Any) -> string(x)
    pairs_rows = td15_rows(directory, "pairs.csv")
    @test [(r["kind"], r["first"], r["second"]) for r in pairs_rows] == [("layout", "interface", "mocca"), ("restart", "source", "restart")]
    layout, restart = pairs_rows
    @test layout["cycles_compared"] == s(length(common))
    @test length(common) == 2
    @test (layout["max_abs_diff_Pu"], layout["max_abs_diff_Re"], layout["max_abs_diff_E_T_J_kg"]) == s.(Tuple(d))
    @test (layout["limit_Pu"], layout["limit_Re"], layout["limit_E_T_J_kg"]) == s.(rule)
    within = all(d .<= collect(rule))
    @test layout["within"] == s(within)
    @test layout["identical_rows"] == ""
    # The restart pair: the cycles from 2 on, identical rows.
    @test restart["cycles_compared"] == "2"
    @test restart["identical_rows"] == "true"
    @test (restart["max_abs_diff_Pu"], restart["max_abs_diff_Re"], restart["max_abs_diff_E_T_J_kg"]) == ("0.0", "0.0", "0.0")

    status = Dict(r["criterion"] => (r["status"], r["value"]) for r in td15_rows(directory, "criteria.csv"))
    @test status["P1"] == ("pass", "0")
    @test status["P4"] == ("pass", "0")
    @test status["P6"] == (within ? ("pass", "0") : ("fail", "1"))
end

@testset "TD15 (d): a configured pair is also evaluated on the cluster when both its runs are there, and P4 counts the cluster restart [plan Secs. 2.3, 2.12 (P4)]" begin
    runs = td15_pair_runs()
    root = mktempdir()
    for name in (:source, :restart)
        cp(getfield(runs, name), joinpath(root, "run_$name"))
        cp(getfield(runs, name), joinpath(root, "run_$(name)_cluster"))
    end
    # The cluster copy of the restart departs from its source by one ulp of Pu in its last
    # cycle, so its rows are no longer identical.
    path = joinpath(root, "run_restart_cluster", "cycles.csv")
    lines = readlines(path)
    header = split(first(lines), ',')
    column = findfirst(==("Pu"), header)
    fields = split(last(lines), ',')
    fields[column] = string(nextfloat(parse(Float64, fields[column])))
    lines[end] = join(fields, ',')
    write(path, join(lines, '\n') * "\n")

    config = TOML.parsefile(smoke_session_config(TD15_SMOKE))
    config["runs"] = [
        Dict{String, Any}("stem" => String(name), "mac" => "run_$name", "cluster" => "run_$(name)_cluster") for name in (:source, :restart)
    ]
    config["pairs"] = [Dict{String, Any}("kind" => "restart", "first" => "source", "second" => "restart")]
    config_path = joinpath(mktempdir(), "mpc_training_report_cluster_pair.toml")
    open(io -> TOML.print(io, config), config_path, "w")
    directory = td15_report(config_path, root)

    rows = td15_rows(directory, "pairs.csv")
    restarts = [r for r in rows if r["kind"] == "restart"]
    @test [(r["first_machine"], r["second_machine"]) for r in restarts] == [("mac", "mac"), ("cluster", "cluster")]
    @test [r["identical_rows"] for r in restarts] == ["true", "false"]
    status = Dict(r["criterion"] => (r["status"], r["value"]) for r in td15_rows(directory, "criteria.csv"))
    @test status["P4"] == ("fail", "1")
end

@testset "RH3: a pair whose runs are on the cluster only is evaluated there, and P4 counts it; a pair whose runs share no machine is refused, naming it [plan Sec. 2.12 (P4, clean rehearsal); question 21]" begin
    runs = td15_pair_runs()
    root = mktempdir()
    for name in (:source, :restart)
        cp(getfield(runs, name), joinpath(root, "run_$(name)_cluster"))
    end
    cp(runs.restart, joinpath(root, "run_restart_mac"))
    config = TOML.parsefile(smoke_session_config(TD15_SMOKE))
    config["runs"] = [Dict{String, Any}("stem" => String(name), "cluster" => "run_$(name)_cluster") for name in (:source, :restart)]
    config["pairs"] = [Dict{String, Any}("kind" => "restart", "first" => "source", "second" => "restart")]
    config_path = joinpath(mktempdir(), "mpc_training_report_cluster_only.toml")
    open(io -> TOML.print(io, config), config_path, "w")
    directory = td15_report(config_path, root)

    rows = td15_rows(directory, "pairs.csv")
    @test [(r["kind"], r["first_machine"], r["second_machine"]) for r in rows] == [("restart", "cluster", "cluster")]
    @test only(rows)["identical_rows"] == "true"
    status = Dict(r["criterion"] => (r["status"], r["value"]) for r in td15_rows(directory, "criteria.csv"))
    @test status["P1"] == ("pass", "0")
    @test status["P4"] == ("pass", "0")

    # The source on the cluster only, the restart on the Mac only: no machine has both.
    config["runs"] = [
        Dict{String, Any}("stem" => "source", "cluster" => "run_source_cluster"),
        Dict{String, Any}("stem" => "restart", "mac" => "run_restart_mac"),
    ]
    open(io -> TOML.print(io, config), config_path, "w")
    error = try
        td15_report(config_path, root)
        nothing
    catch err
        err
    end
    @test error isa ArgumentError
    @test occursin("[pairs[1]]", sprint(showerror, error))
    @test occursin("no machine", sprint(showerror, error))
end
