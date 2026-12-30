# Test list 1 of docs/plans/pse-gaussian-processes.md, Sec. 11.1 (GD1-GD12): the
# Gaussian-process data layer (src/gp/data.jl), the split tool tools/gp_split.jl and the
# smoke run of experiments/gp_dataset_report.jl, on synthetic run directories written
# under mktempdir() by test/gp_helpers.jl; test list 8 (Sec. 11.8: PB1, PB2 and the
# results-root part of PB5), physics tables from a W19 batch
# (experiments/common/gp_common.jl); test list 14 (Sec. 11.14: NC1-NC3), the state
# summaries of a no-correction W19 table and their replacement. Every expected value is fixed by the fixture's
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
# - `in_band(y, band)`; `decision_states(samples, infos, band, range, t_solve, n_in, n_out,
#   spacing, rng)`: stratum 1 in the open `band`, stratum 2 in the closed `range` (the
#   fits' training range), every state admissible at the study's `t_solve` (s).
# - `learning_curve_cycles(cycles, order, n)`; `run_orders(run_ids, k, rng)`.
# - tools/gp_split.jl `main(design_path, output_path)`; experiments/gp_dataset_report.jl
#   `main(config_path; root, repository)` writing counts.csv.
using CO2CaptureAdsorptionModels
using StableRNGs: StableRNG
using Test
using TOML

@isdefined(gp_point_row) || include("gp_helpers.jl")
@isdefined(gm_fixture) || include("gp_experiment_helpers.jl")
@isdefined(smoke_repository_files) || include(joinpath("haghpanah2013", "smoke_helpers.jl"))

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

@testset "GD10: single-decision states, admissible at the study's t_solve, stratum 2 inside the fits' range [PSE GP plan question 9, :70; training-data plan B4; test list 6 question 2 (a), question 9]" begin
    @test !in_band(0.12, (0.12, 0.129)) && !in_band(0.129, (0.12, 0.129)) && in_band(0.125, (0.12, 0.129))
    mktempdir() do parent
        # Six test runs and one training run, 40 cycles each (2 warm-up). Decision points 3
        # and 4 have tau = 10 s and 20 s, the committed t_ads of cycle c is 60 + c s
        # (gp_helpers.jl), so at t_solve = 65 s point 3 is admissible from cycle 15 and
        # point 4 from cycle 25; at the 2 s training flag both are admissible in every cycle.
        # Band values (0.1245) sit at point 4 of even cycles and at every non-decision
        # point; point 3 of even cycles carries the band's edges 0.12 (c = 0 mod 4) and
        # 0.129 (c = 2 mod 4). Point 3 of odd cycles carries the range's ends 0.135
        # (c = 1 mod 4) and 0.15 (c = 3 mod 4), point 4 of odd cycles 0.13 (below the range)
        # and 0.155 (above it).
        entries = vcat(
            [gp_run_entry("mpc_train_fx_test_r$i", "test", "nominal", "feedback") for i in 1:6],
            [gp_run_entry("mpc_train_fx_training_r1", "training", "nominal", "feedback")],
        )
        list = read_run_list(write_gp_run_list(joinpath(parent, "run_list.toml"), entries))
        y = function (c::Integer, p::Integer)
            p == 3 || p == 4 || return 0.1245
            iseven(c) && return p == 4 ? 0.1245 : (mod(c, 4) == 0 ? 0.12 : 0.129)
            return p == 3 ? (mod(c, 4) == 1 ? 0.135 : 0.15) : (mod(c, 4) == 1 ? 0.13 : 0.155)
        end
        names = vcat(["mpc_train_fx_test_r$i" for i in 1:6], ["mpc_train_fx_training_r1"])
        infos = [
            gp_run_info(write_gp_run(parent, "run_$n", "$n-r1", gp_standard_points(40, 2; y_feed = y)), list) for n in names
        ]
        samples = reduce(vcat, gp_samples.(infos))
        band, range, t_solve, spacing = (0.12, 0.129), (0.135, 0.15), 65.0, 3
        # The fixture has band and range points admissible at the 2 s flag but not at t_solve.
        @test any(s -> s.label == "decision" && in_band(s.y_feed, band) && s.t_ads_s < s.tau_s + t_solve, samples)
        @test any(s -> s.label == "decision" && range[1] <= s.y_feed <= range[2] && s.t_ads_s < s.tau_s + t_solve, samples)
        states = decision_states(samples, infos, band, range, t_solve, 12, 18, spacing, StableRNG(5))
        inside = filter(s -> in_band(s.y_feed, band), states)
        stratum_2 = filter(s -> !in_band(s.y_feed, band), states)
        @test length(inside) == 12 && length(stratum_2) == 18
        # (a) Stratum 1 is drawn first; it holds point 4 of even cycles only (the band's
        # edges at point 3 are outside the open band), from cycle 25 on (admissible at 65 s).
        @test all(s -> in_band(s.y_feed, band), states[1:12])
        @test all(s -> s.point == 4 && iseven(s.cycle) && s.cycle >= 25 && s.y_feed == 0.1245, inside)
        # Stratum 2 holds point 3 of odd cycles only (y_feed in the closed range; 0.13 below
        # it and 0.155 above it never drawn), from cycle 15 on, and both ends of the range.
        @test all(s -> s.point == 3 && isodd(s.cycle) && s.cycle >= 15, stratum_2)
        @test Set(s.y_feed for s in stratum_2) == Set([0.135, 0.15])
        # (b) Every state admissible at the study's t_solve: committed t_ads >= tau + t_solve.
        @test all(s -> s.t_ads_s >= s.tau_s + t_solve, states)
        @test all(s -> s.label == "decision", states)
        @test all(s -> s.cycle > 2, states)
        @test !any(s -> s.run_id == "run_mpc_train_fx_training_r1", states)
        @test allunique([(s.run_id, s.cycle) for s in states])
        for run in unique(s.run_id for s in states)
            cycles = sort([s.cycle for s in states if s.run_id == run])
            @test all(>=(spacing), diff(cycles))
        end
        for stratum in (inside, stratum_2)
            per_run = [count(s -> s.run_id == "run_$n", stratum) for n in names[1:6]]
            @test maximum(per_run) - minimum(per_run) <= 1
        end
        again = decision_states(samples, infos, band, range, t_solve, 12, 18, spacing, StableRNG(5))
        @test [(s.run_id, s.cycle, s.point) for s in again] == [(s.run_id, s.cycle, s.point) for s in states]
        # Refused at the public boundary: a negative or non-finite t_solve, a reversed range.
        @test_throws "t_solve must be" decision_states(samples, infos, band, range, -1.0, 12, 18, spacing, StableRNG(5))
        @test_throws "t_solve must be" decision_states(samples, infos, band, range, NaN, 12, 18, spacing, StableRNG(5))
        @test_throws "range must be" decision_states(samples, infos, band, reverse(range), t_solve, 12, 18, spacing, StableRNG(5))
    end
end

@testset "SD2: tau drawn uniformly among a cycle's decision points admissible at the study's t_solve [PSE GP plan question 9; test list 6 SD2]" begin
    # One test run, one cycle (committed t_ads 70 s) with five band decision points at tau
    # = 10, 20, 30, 40 and 50 s; at t_solve = 25 s the first four are admissible
    # (70 >= tau + 25) and the fifth is not.
    info = GPRunInfo("run_tau", "", "mpc_train_fx_test_r1", "test", "nominal", "feedback")
    samples = [gp_sample("run_tau", 10, p; y_feed = 0.1245) for p in 3:7]
    @test [s.tau_s for s in samples] == [10.0, 20.0, 30.0, 40.0, 50.0] && all(s -> s.t_ads_s == 70.0, samples)
    n = 400
    points = [only(decision_states(samples, [info], (0.12, 0.129), (0.135, 0.15), 25.0, 1, 0, 1, StableRNG(seed))).point for seed in 1:n]
    p = 0.25
    # n = 400 independent draws of a point with probability 1/4: binomial standard error
    # sqrt(p (1 - p) / n); four of them.
    tolerance = 4 * sqrt(p * (1 - p) / n)
    for point in 3:6
        @test abs(count(==(point), points) / n - p) <= tolerance
    end
    @test count(==(7), points) == 0
end

"""
    sd_cycle_t_ads(run::Integer, cycle::Integer) -> Float64

The committed t_ads (s) of `cycle` in test run `run` of the states-tool fixture: 24 s in
cycles with c = 0 mod 4 (14 s in run 4, 26 s in run 2), 60 + c s otherwise.
"""
sd_cycle_t_ads(run::Integer, cycle::Integer) = mod(cycle, 4) == 0 ? (run == 4 ? 14.0 : run == 2 ? 26.0 : 24.0) : 60.0 + cycle

"""
    sd_test_y(cycle::Integer, point::Integer) -> Float64

The feed CO2 fraction of the states-tool fixture's test runs: 0.1245 (band) at every
non-decision point; at decision points 3 and 4, by c mod 4: 0 -> (0.1245, 0.1245),
1 -> (0.14, 0.133), 2 -> (0.129, 0.1245), 3 -> (0.12, 0.14).
"""
function sd_test_y(cycle::Integer, point::Integer)
    point == 3 || point == 4 || return 0.1245
    values = ((0.1245, 0.1245), (0.14, 0.133), (0.129, 0.1245), (0.12, 0.14))[mod(cycle, 4) + 1]
    return values[point - 2]
end

"""
    sd_states_fixture(parent::AbstractString) -> Dict{String, String}

The launch of the states-tool test (test list 6, SD2) under `parent`: training runs r1,
r2 (fitting) and r3 (validation) as in `gm_fixture` (12 cycles, 2 warm-up, y_feed = 0.13 +
0.001 c + 0.0005 p + 0.0003 j), and test runs t1-t4 of 30 cycles (2 warm-up) with feed
`sd_test_y` and committed t_ads `sd_cycle_t_ads`. A point before the stop is flagged
admissible in points.csv when t_ads >= tau + 2 s (the training flag), and in t1 point 3 of
cycles 5 and 9 is flagged inadmissible as well. Returns the paths of the batch, run list,
runs root and split.
"""
function sd_states_fixture(parent::AbstractString)
    runs_root = mkpath(joinpath(parent, "runs"))
    training = ["mpc_train_fx_training_r1", "mpc_train_fx_training_r2", "mpc_train_fx_training_r3"]
    test = ["mpc_train_fx_test_r$i" for i in 1:4]
    entries = vcat(
        [gp_run_entry(st, "training", "nominal", "feedback") for st in training],
        [gp_run_entry(st, "test", "nominal", "feedback") for st in test],
    )
    list = write_gp_run_list(joinpath(parent, "run_list.toml"), entries)
    members = Tuple{String, String}[]
    for (j, st) in enumerate(training)
        name = "mpc_training_r$(j)_1ec2d8c"
        write_gp_run(runs_root, name, "$st-r1", gp_standard_points(12, 2; y_feed = (c, p) -> 0.13 + 0.001 * c + 0.0005 * p + 0.0003 * j))
        push!(members, ("$st-r1", name))
    end
    for (i, st) in enumerate(test)
        name = "mpc_training_t$(i)_1ec2d8c"
        inadmissible = [(c, p) for c in 1:30 for p in 1:5 if sd_cycle_t_ads(i, c) < 10.0 * p - 20.0 + 2.0]
        i == 1 && append!(inadmissible, [(5, 3), (9, 3)])
        directory = write_gp_run(runs_root, name, "$st-r1", gp_standard_points(30, 2; y_feed = sd_test_y, inadmissible))
        rows = [gp_cycle_row(c, c <= 2) for c in 1:30]
        foreach(r -> r["t_ads_committed_s"] = sd_cycle_t_ads(i, r["cycle"]), rows)
        write(joinpath(directory, "cycles.csv"), gp_csv(GP_CYCLE_COLUMNS, rows))
        push!(members, ("$st-r1", name))
    end
    batch = write_gp_batch(joinpath(parent, "batch.toml"), members)
    split = joinpath(parent, "split.toml")
    open(io -> TOML.print(io, Dict("fitting" => training[1:2], "validation" => [training[3]], "test" => test)), split, "w")
    return Dict("batch" => batch, "run_list" => list, "runs_root" => runs_root, "split" => split)
end

"""
    sd_states_tool(config::AbstractDict, path::AbstractString; mode::AbstractString = "states", results_root::Union{Nothing, AbstractString} = nothing) -> String

Write `config` to `path` and run tools/gp_decision_states.jl's `main` on it in `mode`
("states" or "report") with `results_root`; returns what `main` returns.
"""
function sd_states_tool(config::AbstractDict, path::AbstractString; mode::AbstractString = "states", results_root::Union{Nothing, AbstractString} = nothing)
    open(io -> TOML.print(io, config), path, "w")
    tool = Module(gensym(:SD2Tool))
    Base.include(tool, joinpath(GD_ROOT, "tools", "gp_decision_states.jl"))
    return Base.invokelatest(Base.invokelatest(getglobal, tool, :main), path; mode, results_root)
end

@testset "SD2: the states tool writes run_id,cycle,point,stratum from the named closed-loop config's t_solve and the named fits' range [PSE GP plan question 9, :70; test list 6 SD2, questions 2 and 9]" begin
    closed_loop = joinpath(GD_ROOT, "experiments", "configs", "closed_loop", "w21c", "w21c_current_b4_w1.toml")
    @test TOML.parsefile(closed_loop)["timing"]["t_solve"] == 5.0
    repository_before = smoke_repository_files(GD_ROOT)
    mktempdir() do parent
        paths = sd_states_fixture(parent)
        fit = function (output::AbstractString, fit_runs::AbstractString)
            change = function (c::AbstractDict)
                c["model"]["output"] = output
                # Every admissible point of a cycle kept, so that the fitting samples are all
                # of the fitting runs' and the range follows from the fixture alone.
                c["model"]["samples_per_cycle"] = 5
                c["model"]["fit_runs"] = fit_runs
                c["model"]["score_runs"] = "test"
                return c
            end
            return gm_smoke("gp_fit.jl", "fit_smoke.toml", mkpath(joinpath(parent, "fit_$(output)_$fit_runs")); fixture = _ -> paths, change)
        end
        fits = [fit(o, "fitting") for o in ("Pu", "Re", "beta")]
        # The fitting runs r1, r2 span y_feed from 0.1338 (c = 3, p = 1, j = 1) to 0.1451
        # (c = 12, p = 5, j = 2); 0.133 lies below that range, 0.14 inside it.
        fitting_y = [0.13 + 0.001 * c + 0.0005 * p + 0.0003 * j for j in 1:2, c in 3:12, p in 1:5]
        @test minimum(fitting_y) > 0.133 && minimum(fitting_y) <= 0.14 <= maximum(fitting_y) && maximum(fitting_y) < 0.15
        config = TOML.parsefile(joinpath(GD_ROOT, "tools", "gp_decision_states.toml"))
        merge!(config["inputs"], paths)
        config["inputs"]["closed_loop"] = closed_loop
        config["inputs"]["fits"] = fits
        config["states"]["band"] = [0.12, 0.129]
        config["states"]["n_in"], config["states"]["n_out"], config["states"]["spacing"] = 8, 8, 3
        out = mkpath(joinpath(parent, "out"))
        config["output"]["states"] = joinpath(out, "states.csv")
        config["output"]["report"] = joinpath(out, "counts.csv")

        # Counts report: per test run, the cycles with a decision point drawable in each
        # stratum, counted by hand from the fixture. Stratum 1: cycles c = 0 mod 4 (point 3;
        # 7 cycles, none in t4, where t_ads = 14 s < 10 + 5; in t2, where t_ads = 26 s, point
        # 4 too, so its 7 cycles hold 14 drawable points and a count of points would differ)
        # and c = 2 mod 4 (point 4; 7 cycles). Stratum 2: c = 1 mod 4 (point 3; 7 cycles, 5 in t1) and c = 3 mod 4
        # (point 4; 7 cycles).
        sd_states_tool(config, joinpath(parent, "states_tool.toml"); mode = "report")
        @test read(joinpath(out, "counts.csv"), String) ==
            "run_id,stratum_1_cycles,stratum_2_cycles\n" *
            "mpc_training_t1_1ec2d8c,14,12\nmpc_training_t2_1ec2d8c,14,14\n" *
            "mpc_training_t3_1ec2d8c,14,14\nmpc_training_t4_1ec2d8c,7,14\n"
        @test !isfile(joinpath(out, "states.csv"))

        sd_states_tool(config, joinpath(parent, "states_tool.toml"))
        lines = split(chomp(read(joinpath(out, "states.csv"), String)), '\n')
        @test lines[1] == "run_id,cycle,point,stratum"
        rows = [(; run = String(f[1]), cycle = parse(Int, f[2]), point = parse(Int, f[3]), stratum = parse(Int, f[4])) for f in split.(lines[2:end], ',')]
        # n_in and n_out from the tool config; stratum 1 first.
        @test [r.stratum for r in rows] == vcat(fill(1, 8), fill(2, 8))
        run_index = Dict("mpc_training_t$(i)_1ec2d8c" => i for i in 1:4)
        @test all(r -> haskey(run_index, r.run), rows)
        drawable_1 = r -> (mod(r.cycle, 4) == 0 && (r.point == 3 && r.run != "mpc_training_t4_1ec2d8c" || r.point == 4 && r.run == "mpc_training_t2_1ec2d8c")) || (mod(r.cycle, 4) == 2 && r.point == 4)
        drawable_2 = r -> (mod(r.cycle, 4) == 1 && r.point == 3 && !(r.run == "mpc_training_t1_1ec2d8c" && r.cycle in (5, 9))) || (mod(r.cycle, 4) == 3 && r.point == 4)
        @test all(drawable_1, rows[1:8])
        @test all(drawable_2, rows[9:16])
        # Stratum 1 in the open band, stratum 2 in the fits' range, never below it.
        @test all(r -> in_band(sd_test_y(r.cycle, r.point), (0.12, 0.129)), rows[1:8])
        @test all(r -> sd_test_y(r.cycle, r.point) == 0.14, rows[9:16])
        # Admissible at the study's t_solve (5.0 s): committed t_ads >= tau + t_solve.
        @test all(r -> sd_cycle_t_ads(run_index[r.run], r.cycle) >= 10.0 * r.point - 20.0 + 5.0, rows)
        @test all(r -> r.cycle > 2, rows)
        @test allunique([(r.run, r.cycle) for r in rows])
        for run in keys(run_index)
            cycles = sort([r.cycle for r in rows if r.run == run])
            @test all(>=(3), diff(cycles))
        end
        for stratum in (1, 2)
            per_run = [count(r -> r.run == run && r.stratum == stratum, rows) for run in keys(run_index)]
            @test maximum(per_run) - minimum(per_run) <= 1
        end

        # The same seed gives the same file byte for byte.
        config["output"]["states"] = joinpath(out, "states_again.csv")
        sd_states_tool(config, joinpath(parent, "states_tool_again.toml"))
        @test read(joinpath(out, "states_again.csv")) == read(joinpath(out, "states.csv"))

        # Fits whose ranges differ are refused: the beta fit on the training runs (r3 too,
        # whose j = 3 raises the maximum to 0.1454).
        config["inputs"]["fits"] = [fits[1], fits[2], fit("beta", "training")]
        config["output"]["states"] = joinpath(out, "states_refused.csv")
        @test_throws ArgumentError sd_states_tool(config, joinpath(parent, "states_tool_refused.toml"))
        @test !isfile(joinpath(out, "states_refused.csv"))
    end
    @test smoke_repository_files(GD_ROOT) == repository_before
end

@testset "gp_path: relative paths under results/ read from a given results root; others, and absolute paths, unchanged [construction]" begin
    common = Module(gensym(:GPCommon))
    Base.include(common, joinpath(GD_ROOT, "experiments", "common", "gp_common.jl"))
    gp_path = (args...; kw...) -> Base.invokelatest(getglobal(common, :gp_path), args...; kw...)
    repository = joinpath("/", "repo")
    other = joinpath("/", "main", "results")
    @test gp_path("results/a/b.toml", repository) == joinpath(repository, "results", "a", "b.toml")
    @test gp_path("results/a/b.toml", repository; results_root = other) == joinpath(other, "a", "b.toml")
    @test gp_path("results", repository; results_root = other) == other
    @test gp_path("experiments/configs/x.toml", repository; results_root = other) == joinpath(repository, "experiments", "configs", "x.toml")
    @test gp_path("results_old/a.toml", repository; results_root = other) == joinpath(repository, "results_old", "a.toml")
    @test gp_path(joinpath("/", "abs", "results", "a.toml"), repository; results_root = other) == joinpath("/", "abs", "results", "a.toml")
end

@testset "PB1: a W19 batch's physics table is the union of its members' read_physics tables, key for key, bit for bit [PSE GP plan test list 8, PB1]" begin
    mktempdir() do parent
        runs_root = mkpath(joinpath(parent, "runs"))
        names = ["mpc_predictions_A_3504ad6", "mpc_predictions_B_3504ad6", "mpc_predictions_C_3504ad6"]
        rows = [pb_rows("mpc_training_r1_1ec2d8c", 3:5, 0.0), pb_rows("mpc_training_r2_1ec2d8c", 3:4, 0.01), pb_rows("mpc_training_r3_1ec2d8c", 6:8, 0.02)]
        directories = [pb_w19_run(runs_root, n, r) for (n, r) in zip(names, rows)]
        batch = pb_w19_batch(joinpath(parent, "batch.toml"), names)
        merged = pb_call(:read_physics_batch, batch, runs_root, "full_state")
        tables = [read_physics(joinpath(d, "predictions.csv"), "full_state") for d in directories]
        # 3 + 2 + 3 cycles at 2 points each, no key shared by two members.
        @test length(merged) == 6 + 4 + 6 == sum(length, tables)
        @test sort!(collect(keys(merged))) == sort!(reduce(vcat, [collect(keys(t)) for t in tables]))
        @test all(t -> all(k -> merged[k] === t[k], keys(t)), tables)
        # One value against the fixture's construction: the string written, parsed.
        r = rows[2][3]
        @test merged[(r.run_id, r.cycle, r.point)] === (; Pu = parse(Float64, string(r.Pu)), Re = parse(Float64, string(r.Re)), beta = parse(Float64, string(r.beta)))
    end
end

@testset "PB2: a W19 batch is refused, naming the offending item, if failed, with problems, a member dirty or not on origin/main (pilot and kept only), a member directory missing, without predictions.csv or end time, a key in two members, or members whose [controller.numerics] or state_source differ [PSE GP plan test list 8, PB2]" begin
    names = ["mpc_predictions_A_3504ad6", "mpc_predictions_B_3504ad6"]
    # A batch of two members under a new directory; `run` and `batch` change the second
    # member's run directory and the batch file; returns the batch path and runs root.
    build = function (; run::NamedTuple = (;), batch::NamedTuple = (;), rows_b::AbstractVector = pb_rows("mpc_training_r2_1ec2d8c", 3:4, 0.01), skip_b::Bool = false)
        parent = mktempdir()
        runs_root = mkpath(joinpath(parent, "runs"))
        pb_w19_run(runs_root, names[1], pb_rows("mpc_training_r1_1ec2d8c", 3:5, 0.0))
        skip_b || pb_w19_run(runs_root, names[2], rows_b; run...)
        return (; batch = pb_w19_batch(joinpath(parent, "batch.toml"), names; batch...), runs_root)
    end
    dirty_member = (; change = (k::Integer, m::AbstractDict) -> (k == 2 && (m["dirty"] = true); m))
    off_main_member = (; change = (k::Integer, m::AbstractDict) -> (k == 2 && (m["on_origin_main"] = false); m))
    cases = [
        ("a failed batch", build(; batch = (; failed = true)), false, ["failed"]),
        ("a batch with problems", build(; batch = (; problems = ["member 2: no end_time"])), false, ["problems", "member 2: no end_time"]),
        ("a dirty member, clean runs required", build(; batch = dirty_member), true, ["w19_member_2", names[2], "dirty"]),
        ("a member not on origin/main, clean runs required", build(; batch = off_main_member), true, ["w19_member_2", names[2], "on_origin_main"]),
        ("a member directory missing", build(; skip_b = true), false, ["w19_member_2", names[2], "no run directory"]),
        ("a member without predictions.csv", build(; run = (; predictions = false)), false, ["w19_member_2", names[2], "predictions.csv"]),
        ("a member without end_time", build(; run = (; end_time = false)), false, ["w19_member_2", names[2], "end_time"]),
        (
            "a key in two members", build(; rows_b = vcat(pb_rows("mpc_training_r2_1ec2d8c", 3:4, 0.01), pb_rows("mpc_training_r1_1ec2d8c", 5:5, 0.5))), false,
            ["(\"mpc_training_r1_1ec2d8c\", 5, 1)", "w19_member_1", "w19_member_2"],
        ),
        (
            "members whose [controller.numerics] differ", build(; run = (; change = c -> (c["controller"]["numerics"]["ncells"] += 1; c))), false,
            ["[controller.numerics]", "w19_member_1", "w19_member_2"],
        ),
        ("members whose state_source differs", build(; run = (; state_source = "no_correction")), false, ["state_source", "no_correction", "w19_member_1", "w19_member_2"]),
    ]
    for (what, b, clean, needles) in cases
        @testset "$what" begin
            message = gd_message(() -> Base.invokelatest(pb_function(:read_physics_batch), b.batch, b.runs_root, "full_state"; require_clean = clean))
            @test all(n -> occursin(n, message), needles)
            @test occursin(b.batch, message)
        end
    end
    @testset "a dirty member or one not on origin/main is read when clean runs are not required (smoke)" begin
        for b in (build(; batch = dirty_member), build(; batch = off_main_member))
            @test length(pb_call(:read_physics_batch, b.batch, b.runs_root, "full_state")) == 6 + 4
        end
    end
    @testset "[inputs] physics_runs_root: required with a batch, refused with a predictions.csv" begin
        b = build()
        inputs = Dict{String, Any}("physics" => b.batch, "state_source" => "full_state")
        @test occursin("physics_runs_root", gd_message(() -> pb_call(:gp_physics_table, inputs, "/")))
        @test occursin("physics_runs_root", gd_message(() -> pb_call(:gp_physics_table, merge(inputs, Dict("physics_runs_root" => "")), "/")))
        csv = joinpath(b.runs_root, names[1], "predictions.csv")
        message = gd_message(() -> pb_call(:gp_physics_table, Dict{String, Any}("physics" => csv, "physics_runs_root" => b.runs_root, "state_source" => "full_state"), "/"))
        @test occursin("physics_runs_root", message) && occursin("batch", message)
        @test pb_call(:gp_physics_table, Dict{String, Any}("physics" => csv, "state_source" => "full_state"), "/") == read_physics(csv, "full_state")
        @test pb_call(:gp_physics_table, merge(inputs, Dict("physics_runs_root" => b.runs_root)), "/") == pb_call(:read_physics_batch, b.batch, b.runs_root, "full_state")
    end
end

@testset "PB5: a results root redirects [inputs] physics_runs_root and a batch path under results/ as it does the launch paths [PSE GP plan test list 8, PB5; construction]" begin
    mktempdir() do parent
        results = mkpath(joinpath(parent, "results"))
        runs_root = mkpath(joinpath(results, "w19"))
        names = ["mpc_predictions_A_3504ad6", "mpc_predictions_B_3504ad6"]
        pb_w19_run(runs_root, names[1], pb_rows("mpc_training_r1_1ec2d8c", 3:5, 0.0))
        pb_w19_run(runs_root, names[2], pb_rows("mpc_training_r2_1ec2d8c", 3:4, 0.01))
        batch = pb_w19_batch(joinpath(mkpath(joinpath(results, "check")), "batch.toml"), names)
        absolute = pb_call(:read_physics_batch, batch, runs_root, "full_state")
        repository = joinpath(parent, "checkout")
        inputs = (b::AbstractString, r::AbstractString) -> Dict{String, Any}("physics" => b, "physics_runs_root" => r, "state_source" => "full_state")
        @test Base.invokelatest(pb_function(:gp_physics_table), inputs("results/check/batch.toml", "results/w19"), repository; results_root = results) == absolute
        # The batch file absolute: only physics_runs_root needs the results root.
        @test Base.invokelatest(pb_function(:gp_physics_table), inputs(batch, "results/w19"), repository; results_root = results) == absolute
        @test length(absolute) == 10
        # Without the results root the same entries read the checkout's results/, where the fixture is not.
        @test_throws ArgumentError pb_call(:gp_physics_table, inputs(batch, "results/w19"), repository)
    end
end

@testset "SD2: the states tool reads results/ paths of its config and of the fit runs' configs from --results-root, writing the same files as with absolute paths [construction]" begin
    closed_loop = joinpath(GD_ROOT, "experiments", "configs", "closed_loop", "w21c", "w21c_current_b4_w1.toml")
    repository_before = smoke_repository_files(GD_ROOT)
    mktempdir() do parent
        results = mkpath(joinpath(parent, "results"))
        paths = sd_states_fixture(mkpath(joinpath(results, "launch")))
        relative = Dict(k => "results/launch/" * basename(v) for (k, v) in paths)
        fit = function (output::AbstractString)
            change = function (c::AbstractDict)
                c["model"]["output"] = output
                c["model"]["samples_per_cycle"] = 5
                c["model"]["fit_runs"] = "fitting"
                c["model"]["score_runs"] = "test"
                return c
            end
            return gm_smoke("gp_fit.jl", "fit_smoke.toml", mkpath(joinpath(results, "fit_$output")); fixture = _ -> paths, change)
        end
        fits = [fit(o) for o in ("Pu", "Re", "beta")]
        # Copies of the fit runs whose configs name their launch inputs by results/ paths, as
        # the kept fits do; only a results root makes them readable from outside the checkout.
        copies = map(fits) do f
            copy = joinpath(results, "relative_" * basename(f))
            cp(f, copy)
            path = joinpath(copy, "config.toml")
            c = TOML.parsefile(path)
            merge!(c["inputs"], relative)
            open(io -> TOML.print(io, c), path, "w")
            copy
        end
        config = TOML.parsefile(joinpath(GD_ROOT, "tools", "gp_decision_states.toml"))
        config["inputs"]["closed_loop"] = closed_loop
        config["states"]["band"] = [0.12, 0.129]
        config["states"]["n_in"], config["states"]["n_out"], config["states"]["spacing"] = 8, 8, 3
        out = mkpath(joinpath(parent, "out"))
        run_tool = function (name::AbstractString, inputs::AbstractDict, fit_dirs::AbstractVector{<:AbstractString}, mode::AbstractString; results_root::Union{Nothing, AbstractString} = nothing)
            merge!(config["inputs"], inputs)
            config["inputs"]["fits"] = fit_dirs
            config["output"]["states"] = joinpath(out, "$name.csv")
            config["output"]["report"] = joinpath(out, "$(name)_counts.csv")
            return sd_states_tool(config, joinpath(parent, "$(name)_$mode.toml"); mode, results_root)
        end
        for mode in ("report", "states")
            run_tool("absolute", paths, fits, mode)
            run_tool("relative", relative, ["results/" * basename(c) for c in copies], mode; results_root = results)
        end
        @test read(joinpath(out, "relative.csv")) == read(joinpath(out, "absolute.csv"))
        @test read(joinpath(out, "relative_counts.csv")) == read(joinpath(out, "absolute_counts.csv"))
        @test countlines(joinpath(out, "absolute.csv")) == 17
        # Without the results root the same config reads the repository's results/, where
        # the fixture is not, and writes nothing.
        @test_throws Exception run_tool("unrooted", relative, ["results/" * basename(c) for c in copies], "states")
        @test !isfile(joinpath(out, "unrooted.csv"))
        # The tool's config alone relative (fits absolute, configs relative): only the fit
        # runs' configs need the results root.
        @test_throws Exception run_tool("fits_unrooted", paths, copies, "states")
        @test !isfile(joinpath(out, "fits_unrooted.csv"))
        @test_throws "results_root must be an existing directory" run_tool("missing", relative, copies, "states"; results_root = joinpath(parent, "absent"))
    end
    @test smoke_repository_files(GD_ROOT) == repository_before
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

@testset "NC1: a no-correction W19 table gives each key's four state summaries exactly, ignoring the rows of the other state source; a missing summary column and a key listed twice are refused; a W19 batch reads as its members' tables together [PSE GP plan Sec. 11.14, NC1]" begin
    mktempdir() do parent
        samples = [gp_sample(run, c, p) for run in ("mpc_training_r1_1ec2d8c", "mpc_training_r2_1ec2d8c") for c in 3:5 for p in 1:2]
        no_correction = nc_rows(samples)
        # Full-state rows of the same keys with other values, before and after: never read.
        full_state = [
            merge(r, (; state_source = "full_state", N_bed_CO2_gas_mol = -1.0, N_bed_CO2_adsorbed_mol = -2.0, T_mean_K = -3.0, T_w_mean_K = -4.0))
                for r in no_correction
        ]
        path = nc_w19_csv(joinpath(parent, "predictions.csv"), vcat(full_state[1:5], no_correction, full_state[6:end]))
        table = read_state_summaries(path, "no_correction")
        @test sort!(collect(keys(table))) == sort!([(s.run_id, s.cycle, s.point) for s in samples])
        for s in samples
            m, v = nc_moved(s), table[(s.run_id, s.cycle, s.point)]
            @test (v.N_bed_CO2_gas_mol, v.N_bed_CO2_adsorbed_mol, v.T_mean_K, v.T_w_mean_K) ===
                (m.N_bed_CO2_gas_mol, m.N_bed_CO2_adsorbed_mol, m.T_mean_K, m.T_w_mean_K)
        end
        @test all(v -> (v.N_bed_CO2_gas_mol, v.N_bed_CO2_adsorbed_mol, v.T_mean_K, v.T_w_mean_K) === (-1.0, -2.0, -3.0, -4.0), values(read_state_summaries(path, "full_state")))
        for c in NC_SUMMARY_COLUMNS
            without = nc_w19_csv(joinpath(parent, "without_$c.csv"), no_correction; columns = filter(!=(c), vcat(PB_W19_HEADER, NC_SUMMARY_COLUMNS)))
            message = gd_message(() -> read_state_summaries(without, "no_correction"))
            @test message == "ArgumentError: $without: no column $c, which the state summaries of no_correction need"
        end
        twice = nc_w19_csv(joinpath(parent, "twice.csv"), vcat(no_correction, no_correction[4:4]))
        message = gd_message(() -> read_state_summaries(twice, "no_correction"))
        key = (no_correction[4].run_id, no_correction[4].cycle, no_correction[4].point)
        @test occursin("$key listed twice", message) && occursin(twice, message)
        # The same rows in a W19 batch of two members, one run each.
        runs_root = mkpath(joinpath(parent, "w19_runs"))
        names = ["mpc_predictions_A_3504ad6", "mpc_predictions_B_3504ad6"]
        for (name, run) in zip(names, ("mpc_training_r1_1ec2d8c", "mpc_training_r2_1ec2d8c"))
            rows = filter(r -> r.run_id == run, no_correction)
            directory = pb_w19_run(runs_root, name, rows; state_source = "no_correction", predictions = false)
            nc_w19_csv(joinpath(directory, "predictions.csv"), rows)
        end
        batch = pb_w19_batch(joinpath(parent, "batch.toml"), names)
        inputs = Dict{String, Any}("physics" => batch, "physics_runs_root" => runs_root, "state_source" => "no_correction")
        @test pb_call(:gp_state_summaries, inputs, "/") == table
    end
end

@testset "NC2: replacing the state summaries gives the table's four values bit for bit and every other field unchanged; in the input matrix N_bed_CO2_mol is the table's gas plus adsorbed and every other column is unchanged [PSE GP plan Sec. 11.14, NC2]" begin
    mktempdir() do parent
        samples = [gp_sample(run, c, p) for run in ("mpc_training_r1_1ec2d8c", "mpc_training_r2_1ec2d8c") for c in 3:6 for p in 1:3]
        table = read_state_summaries(nc_w19_csv(joinpath(parent, "predictions.csv"), reverse(nc_rows(samples))), "no_correction")
        replaced = replace_state_summaries(samples, table)
        @test replaced isa Vector{GPSample{Float64}} && length(replaced) == length(samples)
        summaries = Symbol.(NC_SUMMARY_COLUMNS)
        for (s, r) in zip(samples, replaced)
            m = nc_moved(s)
            @test all(f -> getfield(r, f) === getfield(f in summaries ? m : s, f), fieldnames(GPSample))
        end
        names = sort!(collect(keys(CO2CaptureAdsorptionModels.GP_INPUTS)))
        X, recorded = gp_input_matrix(replaced, names), gp_input_matrix(samples, names)
        moved = Dict(
            "N_bed_CO2_mol" => [nc_moved(s).N_bed_CO2_gas_mol + nc_moved(s).N_bed_CO2_adsorbed_mol for s in samples],
            "T_mean_K" => [nc_moved(s).T_mean_K for s in samples], "T_w_mean_K" => [nc_moved(s).T_w_mean_K for s in samples],
        )
        for (j, n) in enumerate(names)
            @test X[:, j] == get(moved, n, recorded[:, j])
        end
        # The moved columns differ from the recorded ones, so the checks above can tell them apart.
        @test all(n -> moved[n] != recorded[:, findfirst(==(n), names)], keys(moved))
    end
end

@testset "NC3: a sample without a row in the no-correction table is refused, naming its run, cycle and point [PSE GP plan Sec. 11.14, NC3]" begin
    mktempdir() do parent
        samples = [gp_sample(run, c, p) for run in ("mpc_training_r1_1ec2d8c", "mpc_training_r2_1ec2d8c") for c in 3:5 for p in 1:2]
        kept = filter(s -> (s.run_id, s.cycle, s.point) != ("mpc_training_r2_1ec2d8c", 4, 2), samples)
        table = read_state_summaries(nc_w19_csv(joinpath(parent, "predictions.csv"), nc_rows(kept)), "no_correction")
        @test length(table) == length(samples) - 1
        message = gd_message(() -> replace_state_summaries(samples, table))
        @test occursin("no state summaries for run mpc_training_r2_1ec2d8c, cycle 4, point 2 in the W19 table", message)
        # Every other sample has its row.
        @test length(replace_state_summaries(kept, table)) == length(kept)
    end
end
