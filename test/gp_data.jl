# Test list 1 of docs/plans/pse-gaussian-processes.md, Sec. 11.1 (GD1-GD12): the
# Gaussian-process data layer (src/gp/data.jl), the split tool tools/gp_split.jl and the
# smoke run of experiments/gp_dataset_report.jl, on synthetic run directories written
# under mktempdir() by test/gp_helpers.jl. Every expected value is fixed by the fixture's
# construction here, not by running the code. Nothing reads results/ and nothing in the
# repository changes.
#
# Interfaces these tests fix, where the plan names none:
# - `read_run_list(path) -> Vector{GPRunEntry}` (stem, class, plant, policy), refusing a
#   stem listed twice; `gp_run_info(directory, entries) -> GPRunInfo` (run_id = directory
#   name, stem = `run_label` without its `-r<n>` replicate suffix, class, plant, policy).
# - `gp_samples(info) -> Vector{GPSample{Float64}}`, rows of points.csv in file order.
# - `thin_samples(samples, k, rng)`, `sample_keys_csv(samples)` ("run_id,cycle,point").
# - `validation_split(entries, counts, default_count, rng) -> Vector{String}` (stems,
#   sorted), `counts[plant]` runs per policy, `default_count` for plants not in `counts`.
# - `in_band(y, band)`; `decision_states(samples, infos, band, n_in, n_out, spacing, rng)`.
# - `learning_curve_cycles(cycles, order, n)`; `run_orders(run_ids, k, rng)`.
# - tools/gp_split.jl `main(design_path, output_path)`; experiments/gp_dataset_report.jl
#   `main(config_path; root, repository)` writing counts.csv.
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using Test
using TOML

@isdefined(gp_point_row) || include("gp_helpers.jl")

if !@isdefined(GD_ROOT)
    const GD_ROOT = pkgdir(CO2CaptureAdsorptionModels)
end

"""
    gd_message(f::Function) -> String

The message of the error `f()` throws; fails the enclosing test set if it throws none.
"""
function gd_message(f::Function)
    try
        f()
    catch err
        return sprint(showerror, err)
    end
    @test false
    return ""
end

"""
    gd_three_runs(parent::AbstractString) -> Tuple{String, Vector{String}}

The run list and three run directories of GD1: a nominal training feedback run, a mild1
test space_filling run and a severe2 training feedback run, 3 cycles each.
"""
function gd_three_runs(parent::AbstractString)
    entries = [
        gp_run_entry("mpc_train_fx_training_r1", "training", "nominal", "feedback"),
        gp_run_entry("mpc_train_fx_test_r1", "test", "mild1", "space_filling"),
        gp_run_entry("mpc_train_fx_training_r2", "training", "severe2", "feedback"),
    ]
    list = write_gp_run_list(joinpath(parent, "run_list.toml"), entries)
    dirs = [
        write_gp_run(parent, "mpc_training_A_1ec2d8c", "mpc_train_fx_training_r1-r1", gp_standard_points(3, 1)),
        write_gp_run(parent, "mpc_training_B_1ec2d8c", "mpc_train_fx_test_r1-r1", gp_standard_points(3, 1)),
        write_gp_run(parent, "mpc_training_C_1ec2d8c", "mpc_train_fx_training_r2-r1", gp_standard_points(3, 1)),
    ]
    return list, dirs
end

@testset "GD1: run class, plant and policy from the run list by stem [PSE GP plan Sec. 3]" begin
    mktempdir() do parent
        list, dirs = gd_three_runs(parent)
        entries = read_run_list(list)
        infos = [gp_run_info(d, entries) for d in dirs]
        @test [(i.class, i.plant, i.policy) for i in infos] ==
            [("training", "nominal", "feedback"), ("test", "mild1", "space_filling"), ("training", "severe2", "feedback")]
        @test [i.stem for i in infos] == ["mpc_train_fx_training_r1", "mpc_train_fx_test_r1", "mpc_train_fx_training_r2"]
        @test [i.run_id for i in infos] == ["mpc_training_A_1ec2d8c", "mpc_training_B_1ec2d8c", "mpc_training_C_1ec2d8c"]
    end
end

@testset "GD2: disagreements stop the load and name the run [PSE GP plan Sec. 3]" begin
    mktempdir() do parent
        entries = [
            gp_run_entry("mpc_train_fx_training_r1", "training", "nominal", "feedback"),
            gp_run_entry("mpc_train_fx_test_r1", "test", "nominal", "feedback"),
        ]
        list = write_gp_run_list(joinpath(parent, "run_list.toml"), entries)
        run_list = read_run_list(list)
        points = gp_standard_points(3, 1)
        # (a) the label's class is test, the run list's class for that stem is training: a
        # run list whose stem says test but whose entry says training.
        bad_list = write_gp_run_list(
            joinpath(parent, "bad_list.toml"), [gp_run_entry("mpc_train_fx_test_r9", "training", "nominal", "feedback")],
        )
        a = write_gp_run(parent, "run_a", "mpc_train_fx_test_r9-r1", points)
        m = gd_message(() -> gp_run_info(a, read_run_list(bad_list)))
        @test occursin("run_a", m) && occursin("test", m) && occursin("training", m)
        # (b) a stem not in the run list.
        b = write_gp_run(parent, "run_b", "mpc_train_fx_training_r7-r1", points)
        m = gd_message(() -> gp_run_info(b, run_list))
        @test occursin("run_b", m) && occursin("mpc_train_fx_training_r7", m)
        # (c) a stem twice in the run list.
        twice = write_gp_run_list(joinpath(parent, "twice.toml"), [entries[1], entries[1]])
        m = gd_message(() -> read_run_list(twice))
        @test occursin("mpc_train_fx_training_r1", m) && occursin("twice.toml", m)
        # (d) no end_time in provenance.toml.
        d = write_gp_run(parent, "run_d", "mpc_train_fx_training_r1-r1", points; finished = false)
        m = gd_message(() -> gp_run_info(d, run_list))
        @test occursin("run_d", m) && occursin("end_time", m)
        # (e) points.csv's last line incomplete.
        e = write_gp_run(parent, "run_e", "mpc_train_fx_training_r1-r1", points; truncate = true)
        info = gp_run_info(e, run_list)
        m = gd_message(() -> gp_samples(info))
        @test occursin("run_e", m) && occursin("points.csv", m)
    end
end

@testset "GD3: sample selection keeps admissible non-warm-up rows [PSE GP plan Sec. 3; training-data plan B3]" begin
    mktempdir() do parent
        list = write_gp_run_list(
            joinpath(parent, "run_list.toml"), [gp_run_entry("mpc_train_fx_training_r1", "training", "nominal", "feedback")],
        )
        # 5 cycles, cycles 1-2 warm-up; point 4 (the second decision point) of cycle 4 not
        # admissible; the three labels after the stop never admissible.
        points = gp_standard_points(5, 2; inadmissible = [(4, 4)])
        dir = write_gp_run(parent, "run", "mpc_train_fx_training_r1-r1", points)
        samples = gp_samples(gp_run_info(dir, read_run_list(list)))
        expected = [(c, p) for c in 3:5 for p in 1:5 if (c, p) != (4, 4)]
        @test length(expected) == 3 * 5 - 1
        @test [(s.cycle, s.point) for s in samples] == expected
        @test all(s -> s.run_id == "run", samples)
    end
end

@testset "GD4: each sample carries its cycle's outcome and decision [PSE GP plan Sec. 3]" begin
    mktempdir() do parent
        list = write_gp_run_list(
            joinpath(parent, "run_list.toml"), [gp_run_entry("mpc_train_fx_training_r1", "training", "nominal", "feedback")],
        )
        entries = read_run_list(list)
        dir = write_gp_run(parent, "run", "mpc_train_fx_training_r1-r1", gp_standard_points(4, 1))
        samples = gp_samples(gp_run_info(dir, entries))
        for s in samples
            k = s.cycle
            @test (s.Pu, s.Re, s.beta) == (0.8 + 0.01 * k, 0.7 + 0.01 * k, 0.001 * k)
            @test (s.t_ads_s, s.P_I_Pa) == (60.0 + k, 50_000.0 + 100 * k)
        end
        # A point whose cycle is missing from cycles.csv.
        gap = write_gp_run(parent, "gap", "mpc_train_fx_training_r1-r1", gp_standard_points(4, 1); cycles = [1, 2, 4])
        m = gd_message(() -> gp_samples(gp_run_info(gap, entries)))
        @test occursin("gap", m) && occursin("3", m)
    end
end

@testset "GD5: inputs are the values at tau of the sample's own row [PSE GP plan Sec. 4]" begin
    mktempdir() do parent
        list = write_gp_run_list(
            joinpath(parent, "run_list.toml"), [gp_run_entry("mpc_train_fx_training_r1", "training", "nominal", "feedback")],
        )
        y = (c, p) -> 0.12 + c / 100 + p / 10_000
        dir = write_gp_run(parent, "run", "mpc_train_fx_training_r1-r1", gp_standard_points(4, 1; y_feed = y))
        for s in gp_samples(gp_run_info(dir, read_run_list(list)))
            row = gp_point_row(s.cycle, s.point, s.label, false, true, y(s.cycle, s.point))
            @test (s.tau_s, s.y_feed, s.v_feed_m_s) == (row["tau_s"], row["y_feed"], row["v_feed_m_s"])
            @test (s.N_bed_CO2_gas_mol, s.N_bed_CO2_adsorbed_mol, s.T_mean_K, s.T_w_mean_K) ==
                (row["N_bed_CO2_gas_mol"], row["N_bed_CO2_adsorbed_mol"], row["T_mean_K"], row["T_w_mean_K"])
        end
    end
end

@testset "GD6: thinning to one sample per cycle [PSE GP plan question 5]" begin
    # (a), (b): cycles of 9, 1 and 4 admissible rows in two runs.
    samples = vcat(
        [gp_sample("r1", 1, p) for p in 1:9], [gp_sample("r1", 2, 3)], [gp_sample("r2", 1, p) for p in 1:4],
    )
    thinned = thin_samples(samples, 1, StableRNG(1))
    @test sort([(s.run_id, s.cycle) for s in thinned]) == [("r1", 1), ("r1", 2), ("r2", 1)]
    @test all(s -> s in samples, thinned)
    @test only(filter(s -> (s.run_id, s.cycle) == ("r1", 2), thinned)).point == 3
    # (c) the same seed, the same choice; the record written to a fit's run directory.
    again = thin_samples(samples, 1, StableRNG(1))
    @test [(s.run_id, s.cycle, s.point) for s in again] == [(s.run_id, s.cycle, s.point) for s in thinned]
    keys_text = sample_keys_csv(thinned)
    lines = split(chomp(keys_text), '\n')
    @test lines[1] == "run_id,cycle,point"
    @test lines[2:end] == ["$(s.run_id),$(s.cycle),$(s.point)" for s in thinned]
    # (d) uniformity over the 9 rows of a cycle: n = 9000 cycles, each index expected
    # 1000 times, standard deviation sqrt(9000 (1/9) (8/9)) = 29.8; tolerance 4 sigma.
    many = [gp_sample("r", c, p) for c in 1:9000 for p in 1:9]
    chosen = [s.point for s in thin_samples(many, 1, StableRNG(20261219))]
    sigma = sqrt(9000 * (1 / 9) * (8 / 9))
    @test length(chosen) == 9000
    @test all(p -> abs(count(==(p), chosen) - 1000) <= 4 * sigma, 1:9)
end

@testset "GD7: three samples per cycle, distinct [PSE GP plan question 5]" begin
    samples = vcat([gp_sample("r1", 1, p) for p in 1:9], [gp_sample("r1", 2, p) for p in 1:2])
    thinned = thin_samples(samples, 3, StableRNG(7))
    first_cycle = [s.point for s in thinned if s.cycle == 1]
    second_cycle = [s.point for s in thinned if s.cycle == 2]
    @test length(first_cycle) == 3 && allunique(first_cycle)
    @test sort(second_cycle) == [1, 2]
    @test [(s.cycle, s.point) for s in thin_samples(samples, 3, StableRNG(7))] == [(s.cycle, s.point) for s in thinned]
end

@testset "GD8: validation split stratified by plant and policy [PSE GP plan question 4]" begin
    mktempdir() do parent
        entries = read_run_list(write_gp_run_list(joinpath(parent, "run_list.toml"), launch_like_entries()))
        counts = Dict("nominal" => 5)
        validation = validation_split(entries, counts, 1, StableRNG(11))
        by_stem = Dict(e.stem => e for e in entries)
        training = Set(e.stem for e in entries if e.class == "training")
        test_runs = Set(e.stem for e in entries if e.class == "test")
        fitting = setdiff(training, validation)
        @test length(validation) == 26 && allunique(validation) && issorted(validation)
        @test isempty(intersect(Set(validation), test_runs))
        @test union(Set(validation), fitting) == training && isempty(intersect(Set(validation), fitting))
        @test length(training) == 104
        count_of(plant::AbstractString, policy::AbstractString) = count(s -> by_stem[s].plant == plant && by_stem[s].policy == policy, validation)
        @test count_of("nominal", "feedback") == 5 && count_of("nominal", "space_filling") == 5
        for plant in vcat(["mild$i" for i in 1:4], ["severe$i" for i in 1:4]), policy in ("feedback", "space_filling")
            @test count_of(plant, policy) == 1
        end
        @test validation_split(entries, counts, 1, StableRNG(11)) == validation
    end
end

@testset "GD9: tools/gp_split.jl regenerates the committed split byte for byte [training-data plan TD1 pattern]" begin
    tool = Module(:GD9Tool)
    Base.include(tool, joinpath(GD_ROOT, "tools", "gp_split.jl"))
    committed = joinpath(GD_ROOT, "experiments", "configs", "gp", "split.toml")
    mktempdir() do dir
        output = joinpath(dir, "split.toml")
        Base.invokelatest(Base.invokelatest(getglobal, tool, :main), joinpath(GD_ROOT, "tools", "gp_split_design.toml"), output)
        @test read(output) == read(committed)
    end
end

@testset "GD10: single-decision states [PSE GP plan question 9; training-data plan B4]" begin
    @test !in_band(0.12, (0.12, 0.129)) && !in_band(0.129, (0.12, 0.129)) && in_band(0.125, (0.12, 0.129))
    mktempdir() do parent
        # Six test runs and one training run, 40 cycles each (2 warm-up). In every run,
        # even cycles have the band's values (0.12 + 0.0045 at decision points, the
        # boundaries 0.12 and 0.129 elsewhere), odd cycles 0.14 (outside).
        entries = vcat(
            [gp_run_entry("mpc_train_fx_test_r$i", "test", "nominal", "feedback") for i in 1:6],
            [gp_run_entry("mpc_train_fx_training_r1", "training", "nominal", "feedback")],
        )
        list = read_run_list(write_gp_run_list(joinpath(parent, "run_list.toml"), entries))
        y = (c, p) -> iseven(c) ? (p == 3 ? 0.1245 : (p == 4 ? 0.129 : 0.12)) : 0.14
        names = vcat(["mpc_train_fx_test_r$i" for i in 1:6], ["mpc_train_fx_training_r1"])
        infos = [
            gp_run_info(write_gp_run(parent, "run_$n", "$n-r1", gp_standard_points(40, 2; y_feed = y)), list) for n in names
        ]
        samples = reduce(vcat, gp_samples.(infos))
        band, spacing = (0.12, 0.129), 3
        states = decision_states(samples, infos, band, 12, 18, spacing, StableRNG(5))
        inside = filter(s -> in_band(s.y_feed, band), states)
        outside = filter(s -> !in_band(s.y_feed, band), states)
        @test length(inside) == 12 && length(outside) == 18
        # Only the decision point with 0.1245 is inside on even cycles; point 4 (0.129, the
        # boundary) is outside and comes from an even cycle only if chosen for the outside
        # stratum.
        @test all(s -> s.point == 3 && iseven(s.cycle), inside)
        @test all(s -> s.label == "decision", states)
        @test all(s -> s.cycle > 2, states)
        @test !any(s -> s.run_id == "run_mpc_train_fx_training_r1", states)
        @test allunique([(s.run_id, s.cycle) for s in states])
        for run in unique(s.run_id for s in states)
            cycles = sort([s.cycle for s in states if s.run_id == run])
            @test all(>=(spacing), diff(cycles))
        end
        for stratum in (inside, outside)
            per_run = [count(s -> s.run_id == "run_$n", stratum) for n in names[1:6]]
            @test maximum(per_run) - minimum(per_run) <= 1
        end
        again = decision_states(samples, infos, band, 12, 18, spacing, StableRNG(5))
        @test [(s.run_id, s.cycle, s.point) for s in again] == [(s.run_id, s.cycle, s.point) for s in states]
    end
end

@testset "GD11: learning-curve subsets, nested and in time order [PSE GP plan question 4 (b)]" begin
    runs = ["run$i" for i in 1:8]
    cycles = Dict(r => collect(6:255) for r in runs)
    orders = run_orders(runs, 3, StableRNG(3))
    @test length(orders) == 3 && allunique(orders) && all(o -> sort(o) == runs, orders)
    order = orders[1]
    previous = Tuple{String, Int}[]
    for n in (0, 25, 50, 100, 250, 500, 1000, 2000)
        subset = learning_curve_cycles(cycles, order, n)
        @test length(subset) == n
        @test subset[1:length(previous)] == previous
        n >= 1 && @test subset[1] == (order[1], 6)
        previous = subset
    end
    @test learning_curve_cycles(cycles, order, 250) == [(order[1], c) for c in 6:255]
    @test Set(learning_curve_cycles(cycles, order, 2000)) == Set((r, c) for r in runs for c in 6:255)
    @test_throws ArgumentError learning_curve_cycles(cycles, order, 2001)
end

@testset "GD12: dataset report smoke run [experiments rule]" begin
    mktempdir() do parent
        runs_root = mkpath(joinpath(parent, "runs"))
        entries = [
            gp_run_entry("mpc_train_fx_training_r1", "training", "nominal", "feedback"),
            gp_run_entry("mpc_train_fx_test_r1", "test", "mild1", "space_filling"),
        ]
        list = write_gp_run_list(joinpath(parent, "run_list.toml"), entries)
        write_gp_run(runs_root, "mpc_training_A_1ec2d8c", "mpc_train_fx_training_r1-r1", gp_standard_points(5, 2))
        write_gp_run(runs_root, "mpc_training_B_1ec2d8c", "mpc_train_fx_test_r1-r1", gp_standard_points(4, 1; inadmissible = [(3, 3)]))
        batch = write_gp_batch(
            joinpath(parent, "batch.toml"),
            [("mpc_train_fx_training_r1-r1", "mpc_training_A_1ec2d8c"), ("mpc_train_fx_test_r1-r1", "mpc_training_B_1ec2d8c")],
        )
        config = TOML.parsefile(joinpath(GD_ROOT, "experiments", "configs", "gp_dataset_report_smoke.toml"))
        config["inputs"]["run_list"] = list
        config["inputs"]["batch"] = batch
        config["inputs"]["runs_root"] = runs_root
        config_path = joinpath(parent, "smoke.toml")
        open(io -> TOML.print(io, config), config_path, "w")
        script = Module(:GD12Report)
        Base.include(script, joinpath(GD_ROOT, "experiments", "gp_dataset_report.jl"))
        results = mkpath(joinpath(parent, "results"))
        run_dir = Base.invokelatest(Base.invokelatest(getglobal, script, :main), config_path; root = results)
        @test isfile(joinpath(run_dir, "provenance.toml")) && isfile(joinpath(run_dir, "config.toml"))
        rows = split.(split(chomp(read(joinpath(run_dir, "counts.csv"), String)), '\n'), ',')
        header = rows[1]
        table = [Dict(zip(header, r)) for r in rows[2:end]]
        a = only(filter(r -> r["run_id"] == "mpc_training_A_1ec2d8c", table))
        b = only(filter(r -> r["run_id"] == "mpc_training_B_1ec2d8c", table))
        # A: 3 non-warm-up cycles × 5 admissible rows; B: 3 cycles × 5 − 1.
        @test (a["class"], a["plant"], a["policy"], a["cycles"], a["samples"]) == ("training", "nominal", "feedback", "3", "15")
        @test (b["class"], b["plant"], b["policy"], b["cycles"], b["samples"]) == ("test", "mild1", "space_filling", "3", "14")
    end
end

@testset "GD14: each sample carries the previous cycle's Pu and decision [PSE GP plan question 14]" begin
    mktempdir() do parent
        list = write_gp_run_list(
            joinpath(parent, "run_list.toml"), [gp_run_entry("mpc_train_fx_training_r1", "training", "nominal", "feedback")],
        )
        entries = read_run_list(list)
        dir = write_gp_run(parent, "run", "mpc_train_fx_training_r1-r1", gp_standard_points(4, 1))
        for s in gp_samples(gp_run_info(dir, entries))
            k = s.cycle - 1
            @test (s.Pu_previous, s.t_ads_previous_s, s.P_I_previous_Pa) == (0.8 + 0.01 * k, 60.0 + k, 50_000.0 + 100 * k)
        end
        # The first cycle after the warm-up takes the last warm-up cycle as its previous one;
        # with cycle 1 missing from cycles.csv, cycle 2's previous cycle is absent.
        gap = write_gp_run(parent, "gap", "mpc_train_fx_training_r1-r1", gp_standard_points(4, 1); cycles = [2, 3, 4])
        m = gd_message(() -> gp_samples(gp_run_info(gap, entries)))
        @test occursin("gap", m) && occursin("cycle 1", m)
    end
end
