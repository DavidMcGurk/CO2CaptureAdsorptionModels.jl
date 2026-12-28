# Tests T6-3, T6-4, T6-6 to T6-10, T6-12 (a) and (c) of item 1 of
# docs/plans/mpc-official-runs-tests.md (Table 6 reproduction at the seen rows, plan
# docs/plans/mpc-official-runs.md Sec. 6.1, amended 2026-12-23): gap.csv of
# experiments/x1_report.jl on synthetic run directories written by EB33's writer, whose
# values are the closed forms of section C (table6_gap_report_helpers.jl). T6-5 checks the
# committed experiments/configs/table6_report.toml against tracked files only: x1_report.toml,
# the snapshot tools/table6_report_inputs.toml, the committed run configs, the level file and
# the launch design; it reads no results/ and types no run ID. T6-11 is in
# x1_fine_time_report.jl, T6-12 (b) in x1_report.jl and T6-13 (the snapshot tool) in
# test/table6_report_inputs.jl. Everything is written under mktempdir().
#
# These T6- IDs are a different family from the A2 IDs T1-T3 of
# test/haghpanah2013/transport.jl; the plan's T1-T4 are criteria, not tests.
using CO2CaptureAdsorptionModels
using SHA: sha256
using Test
using TOML: TOML

@isdefined(t6g_entries) || include("table6_gap_report_helpers.jl")

@testset "T6-3, T6-4, T6-6 to T6-10, T6-12 (a): gap.csv of x1_report.jl on synthetic runs at the 0.02 and 0.07 bar rows equals the closed forms, refuses bad [[gap]] tables, and writes Ward and Pini beside each row with no verdict [item 1; F18 band, plan T1-T4 amended 2026-12-23; eca2019, Eqs. (4), (10); D016; D018]" begin
    repository = T6G_REPOSITORY
    common = Module(gensym(:common))
    Base.include(common, joinpath(repository, "experiments", "common", "haghpanah2013.jl"))
    header = sandbox_global(common, :PERFORMANCE_HEADER)
    reference_path = joinpath(repository, "test", "reference", "haghpanah2013.toml")
    reference = Dict(entry.id => entry for entry in load_reference(reference_path))
    ward_path = joinpath(repository, "test", "reference", "ward2022.toml")
    ward = Dict(entry.id => entry for entry in load_reference(ward_path))

    inputs = mktempdir()
    map_path = joinpath(inputs, "observables.toml")
    map_rows = t6g_map(map_path)
    entries = t6g_entries(reference, map_rows)
    # Section C's assertions before the report runs (an error here is a broken fixture, not a result).
    t6g_check_fixture(entries)
    runs = t6g_runs(entries)
    by_id = Dict(run.id => run for run in runs)
    root = mktempdir()
    foreach(run -> eb33_write_run(root, run, header), runs)
    config = t6g_config(map_path)
    config_path = joinpath(inputs, "table6_report_t6.toml")
    open(io -> TOML.print(io, config), config_path, "w")
    sandbox = eb_report_sandbox()

    before = smoke_repository_files(repository)
    directory = withenv(() -> call_sandbox(sandbox, :main, config_path), "RESULTS_ROOT" => root)
    after = smoke_repository_files(repository)
    tables = Dict(file => eb_csv_rows(joinpath(directory, file)) for file in keys(EB_REPORT_HEADERS) if isfile(joinpath(directory, file)))

    gap_rows = haskey(tables, "gap.csv") ? tables["gap.csv"].rows : Dict{String, String}[]
    row = (combined::String, id::String) -> only(r for r in gap_rows if r["combined"] == combined && r["id"] == id)
    target = (combined::String, id::String, n::Integer, dt::Real; route::String = "newton") -> only(
        eb24_rows(
            tables["targets.csv"], "combined" => combined, "id" => id, "ncells" => string(n), "max_dt_s" => string(dt),
            "route" => route,
        ),
    )
    refined = (name::String, id::String) -> only(eb24_rows(tables["refinement.csv"], "sequence" => name, "id" => id))
    # Section C's tolerance: tol_e = 1e-12 |reference value|, rtol 0 (about 4500 ulps at |c_e|).
    near = (field::AbstractString, expected::Real, e::NamedTuple) ->
    !isempty(field) && abs(parse(Float64, field) - expected) <= T6G_TOL * abs(e.entry.value)
    written = (id::String, column::String) -> by_id[id].values[column]
    noise_of = (e::NamedTuple) -> begin
        p = T6G_COMBINATIONS[e.combination].set_prefix
        abs(written("$(p)_n80t", e.column) - written("$(p)_n80", e.column))
    end
    prefix = (e::NamedTuple) -> T6G_COMBINATIONS[e.combination].prefix
    csv_text = (text::AbstractString) -> replace(text, ',' => ';')
    two_sided = [e for e in entries if e.entry.bound === nothing]
    bounded = [e for e in entries if e.entry.bound == "lower"]
    empty_beside = ["$(colour)_$(field)" for colour in ("blue", "orange") for field in ("id", "value", "atol", "label", "basis")]

    @testset "T6-12 (a): main runs on the section C fixtures with RESULTS_ROOT = mktempdir(), writes every output with its header, gap.csv included, copies the config and finishes, and leaves the repository unchanged (integration test) [experiments rule; tests rule]" begin
        @test isdir(directory) && realpath(dirname(directory)) == realpath(root)
        for file in sort!(collect(keys(EB_REPORT_HEADERS)))
            @test haskey(tables, file)
            haskey(tables, file) && @test tables[file].header == EB_REPORT_HEADERS[file]
        end
        @test read(joinpath(directory, "config.toml")) == read(config_path)
        @test haskey(TOML.parsefile(joinpath(directory, "provenance.toml")), "end_time")
        @test after == before
        @test length(gap_rows) == sum(length(g["entries"]) for g in config["gap"])
    end

    @testset "T6-3 (a): estimate = φ(finest pair) - e_d = c_e - s_e K τ_a τ_b and gap = estimate - reference, at both rows [F18; eca2019, Eqs. (4), (8)-(10); D018]" begin
        for e in entries
            r = row(e.combination, e.id)
            estimate = e.c - e.s * EB38_K * e.τa * e.τb
            @test (r["finest_ncells"], r["finest_max_dt_s"], r["finest_run"]) == ("80", "0.25", "$(prefix(e))_t025")
            @test parse(Float64, r["finest_value"]) == written("$(prefix(e))_t025", e.column)
            @test near(r["e_d"], e.s * (EB24_A * eb24_h(80) + t6g_e_time(0.25, e.point)), e)
            @test near(r["estimate"], estimate, e)
            @test near(r["gap"], estimate - e.entry.value, e)
            @test parse(Float64, r["reference_value"]) == e.entry.value && parse(Float64, r["atol"]) == e.entry.atol
            @test r["unit"] == e.entry.unit && r["point"] == e.point
        end
    end

    @testset "T6-3 (b): bar, within_atol_over_3, smallest_pair and smallest_pair_met at the plant pair equal the closed forms, within for f_e = 0.9 and not for 1.1, and smallest_pair is not the first pair [decision 1; X1 plan default 12; EB38]" begin
        for e in entries
            r = row(e.combination, e.id)
            noise = noise_of(e)
            bar = t6g_bar(e, T6G_PLANT..., noise)
            @test (r["plant_ncells"], r["plant_max_dt_s"], r["plant_run"]) == ("40", "1.0", "$(prefix(e))_n40")
            @test near(r["bar"], bar, e) && r["missing_parts"] == ""
            within = bar <= e.entry.atol / 3
            @test within == (e.f == 0.9)
            @test r["within_atol_over_3"] == string(within)
            expected = t6g_smallest(e, noise)
            @test (r["smallest_pair"], r["smallest_pair_met"]) == expected
            first_pair = first(t6g_pairs(T6G_COMBINATIONS[e.combination]))
            @test r["smallest_pair"] != "($(first_pair[1]); $(first_pair[2]) s)" && r["smallest_pair_met"] == "true"
        end
        @testset "wiring check: the plant pair's fields are targets.csv's newton row, bitwise" begin
            for e in entries
                r, t = row(e.combination, e.id), target(e.combination, e.id, T6G_PLANT...)
                @test all(field -> r[field] == t[field], ("bar", "missing_parts", "within_atol_over_3", "smallest_pair", "smallest_pair_met"))
                @test r["plant_run"] == t["run"]
            end
        end
    end

    @testset "T6-3 (c): F18 band of a two-sided entry: |gap| = (atol + bar_finest)(1 + 1e-2) is \"not numerical\", (1 - 1e-2) \"within band\" (strict >) [plan T1, amended 2026-12-23; F18]" begin
        for e in two_sided
            r = row(e.combination, e.id)
            bar_finest = t6g_bar(e, 80, 0.25, noise_of(e))
            factor = e.case in (:out_pos, :out_neg) ? 1 + T6G_MARGIN : 1 - T6G_MARGIN
            sign = e.case in (:out_pos, :in_pos) ? 1 : -1
            # The margin, 1e-2 (atol + bar_finest), is at least 1e5 tol_e.
            @test near(r["gap"], sign * (e.entry.atol + bar_finest) * factor, e)
            @test r["band"] == (factor > 1 ? "not numerical" : "within band")
            @test near(r["finest_bar"], bar_finest, e) && r["finest_missing_parts"] == ""
        end
        @testset "an addition to the test list: finest_bar and finest_missing_parts are targets.csv's newton row at the finest pair, bitwise, at every entry (answer 2026-12-24, (a))" begin
            for e in entries
                r = row(e.combination, e.id)
                t = target(e.combination, e.id, parse(Int, r["finest_ncells"]), parse(Float64, r["finest_max_dt_s"]))
                @test (r["finest_bar"], r["finest_missing_parts"]) == (t["bar"], t["missing_parts"])
                @test r["finest_run"] == t["run"]
            end
        end
        @test Set(e.case for e in two_sided) == Set([:out_pos, :out_neg, :in_pos, :in_neg])
        @testset "unit check of gap_band at its thresholds: strict for a two-sided entry, inclusive for a bound entry" begin
            band = (args::Any...) -> Base.invokelatest(sandbox_global(sandbox, :gap_band), args...)
            # value 1, atol 1/2, bar 1/4: binary fractions, so atol + bar and value - atol - bar are exact.
            @test band(1.75, 0.75, 0.25, "", 1.0, 0.5, nothing) == "within band"
            @test band(1.75, -0.75, 0.25, "", 1.0, 0.5, nothing) == "within band"
            @test band(1.75, nextfloat(0.75), 0.25, "", 1.0, 0.5, nothing) == "not numerical"
            @test band(0.5, -0.5, 0.25, "", 1.0, 0.5, "lower") == "meets bound"
            @test band(prevfloat(0.5), -0.5, 0.25, "", 1.0, 0.5, "lower") == "shortfall within bar"
            @test band(0.25, -0.75, 0.25, "", 1.0, 0.5, "lower") == "shortfall within bar"
            @test band(prevfloat(0.25), -0.75, 0.25, "", 1.0, 0.5, "lower") == "shortfall not numerical"
            @test band(0.25, -0.75, 0.25, "css", 1.0, 0.5, "lower") == "incomplete"
            @test band(nothing, nothing, nothing, "", 1.0, 0.5, nothing) === nothing
        end
    end

    @testset "T6-3 (d): gap.csv copies targets.csv's newton row; the 0.07 bar fixture's Newton-plain twin gives plain rows that it does not read [plan Sec. 6.1 Newton route; D010]" begin
        @test !isempty(eb24_rows(tables["d001.csv"], "pair" => "TC_finest"))
        for e in entries
            e.combination == "C7" || continue
            r = row(e.combination, e.id)
            newton, plain = target("C7", e.id, T6G_PLANT...), target("C7", e.id, T6G_PLANT...; route = "plain")
            @test r["within_atol_over_3"] == newton["within_atol_over_3"]
            @test plain["within_atol_over_3"] == "incomplete" && r["within_atol_over_3"] != plain["within_atol_over_3"]
            @test target("C7", e.id, 80, 1.0; route = "plain")["run"] == "g7_n80"
        end
    end

    @testset "T6-3 (e): every row is labelled \"calibration fit (seen row)\"; the productivity rows have basis M5 (a) from the map row and the others none [reproduction plan; plan decision 2; plan Sec. 2.1]" begin
        @test !isempty(gap_rows)
        for r in gap_rows
            @test r["row_label"] == "calibration fit (seen row)"
            @test r["basis"] == get(map_rows[r["id"]], "basis", "")
            @test (r["basis"] == "M5 (a)") == occursin("productivity", r["id"])
        end
    end

    @testset "T6-6 (a): plant_meets_bound is true at φ_plant = value - atol (bitwise, inclusive) and false a margin of 1e-2 atol below it; empty for a two-sided entry [reference file one-sided rule; M24 reread]" begin
        for id in ("v7-purity-min-pl0.07bar", "v7-recovery-min-pl0.07bar")
            entry, column = reference[id], map_rows[id]["column"]
            p, q = row("C7p", id), row("C7q", id)
            @test p["plant_run"] == "g7_p2" && q["plant_run"] == "g7_q2"
            @test parse(Float64, p["plant_value"]) == entry.value - entry.atol == written("g7_p2", column)
            @test parse(Float64, q["plant_value"]) == written("g7_q2", column)
            @test (p["plant_meets_bound"], q["plant_meets_bound"]) == ("true", "false")
        end
        @test all(e -> row(e.combination, e.id)["plant_meets_bound"] == "", two_sided)
    end

    @testset "T6-6 (b): F18 band of a bound entry, three states at margins of 1e-2 atol: meets bound, shortfall within bar, shortfall not numerical [Q3 (a); plan T1, amended 2026-12-23]" begin
        expected = Dict(
            :meets => "meets bound", :within_upper => "shortfall within bar", :within_lower => "shortfall within bar",
            :not_numerical => "shortfall not numerical",
        )
        @test Set(e.case for e in bounded) == Set(keys(expected))
        for e in bounded
            r = row(e.combination, e.id)
            threshold = e.entry.value - e.entry.atol
            bar_finest = t6g_bar(e, 80, 0.25, noise_of(e))
            offset = Dict(
                :meets => T6G_MARGIN * e.entry.atol, :within_upper => -T6G_MARGIN * e.entry.atol,
                :within_lower => -bar_finest + T6G_MARGIN * e.entry.atol, :not_numerical => -bar_finest - T6G_MARGIN * e.entry.atol,
            )[e.case]
            @test near(r["estimate"], threshold + offset, e)
            @test r["band"] == expected[e.case]
        end
    end

    @testset "T6-7: t3_flag at the 0.07 bar row is true only where the plant meets the bound and the estimate is below value - atol (once among the four cases), \"not applicable\" at 0.02 bar, \"not evaluated\" without an estimate or with an incomplete bar [plan T3; X1 plan M24, question 11 (b)]" begin
        purity, recovery = "v7-purity-min-pl0.07bar", "v7-recovery-min-pl0.07bar"
        below = (id::String) -> parse(Float64, row("C7", id)["estimate"]) < reference[id].value - reference[id].atol
        # C7's purity estimate is above value - atol (case :meets), its recovery estimate below (:within_upper).
        @test (below(purity), below(recovery)) == (false, true)
        flags = Dict((c, id) => row(c, id)["t3_flag"] for c in ("C7p", "C7q") for id in (purity, recovery))
        @test flags[("C7p", recovery)] == "true"
        @test [flags[("C7p", purity)], flags[("C7q", purity)], flags[("C7q", recovery)]] == ["false", "false", "false"]
        @test count(==("true"), values(flags)) == 1
        for e in entries
            e.point == "table6_002" && @test row(e.combination, e.id)["t3_flag"] == "not applicable"
        end
        @test all(id -> row("C7d", id)["t3_flag"] == "not evaluated", (purity, recovery))
        @test all(id -> row("C7k", id)["t3_flag"] == "not evaluated", (purity, recovery))
        @testset "unit check of t3_flag at its threshold, an addition to the test list: an estimate at value - atol meets the bound (inclusive), so the comparison is strict" begin
            t3 = (args::Any...) -> Base.invokelatest(sandbox_global(sandbox, :t3_flag), args...)
            point = sandbox_global(sandbox, :T3_POINT)
            # value 1, atol 1/2: binary fractions, so value - atol = 0.5 is exact.
            @test t3(point, "lower", 0.5, "", true, 1.0, 0.5) === false
            @test t3(point, "lower", prevfloat(0.5), "", true, 1.0, 0.5) === true
            @test t3(point, "lower", prevfloat(0.5), "", false, 1.0, 0.5) === false
            @test t3(point, "lower", prevfloat(0.5), "css", true, 1.0, 0.5) == "not evaluated"
            @test t3(point, "lower", prevfloat(0.5), "", nothing, 1.0, 0.5) == "not evaluated"
            @test t3(point, "lower", nothing, "", true, 1.0, 0.5) == "not evaluated"
            @test t3(point, nothing, prevfloat(0.5), "", true, 1.0, 0.5) == "not applicable"
            @test t3("table6_002", "lower", prevfloat(0.5), "", true, 1.0, 0.5) == "not applicable"
        end
    end

    no_estimate = ("estimate", "gap", "bar", "within_atol_over_3", "band")

    @testset "T6-8 (a), (b): a diverging or oscillatory fine triple gives plant and finest values and no estimate, gap, bar, within or band, with a note naming the sequence and class and citing D018 F2 [D018 (c); plan T4]" begin
        for (id, class) in (("v7-purity-min-pl0.07bar", "diverging"), ("v7-recovery-min-pl0.07bar", "oscillatory"))
            @test refined("TTFd", id)["class"] == class
            r = row("C7d", id)
            @test !isempty(r["plant_value"]) && !isempty(r["finest_value"])
            @test all(field -> r[field] == "", no_estimate)
            @test occursin("TTFd", r["note"]) && occursin(class, r["note"]) && occursin("D018 F2", r["note"])
        end
    end

    @testset "T6-8 (c): where targets.csv's missing_parts is not empty, band is \"incomplete\" and t3_flag \"not evaluated\" [refinement plan P1]" begin
        for id in ("v7-purity-min-pl0.07bar", "v7-recovery-min-pl0.07bar", "v7-energy-pl0.07bar")
            r = row("C7k", id)
            @test occursin("css (fallback level in fine triple)", r["missing_parts"])
            @test occursin("css (fallback level in fine triple)", r["finest_missing_parts"])
            @test r["within_atol_over_3"] == "incomplete" && r["band"] == "incomplete"
            @test !isempty(r["estimate"])
        end
        @testset "an addition to the test list: band and t3_flag read the finest pair's missing_parts, not the plant pair's (C7f, whose plant pair alone has an incomplete bar) [F18; plan T1, T3, amended 2026-12-23]" begin
            ids = ("v7-purity-min-pl0.07bar", "v7-recovery-min-pl0.07bar")
            for id in ids
                r = row("C7f", id)
                @test occursin("css (fallback level in time error)", r["missing_parts"])
                @test (r["finest_ncells"], parse(Float64, r["finest_max_dt_s"])) == ("80", T6G_FINE_DT[2])
                @test target("C7f", id, 80, T6G_FINE_DT[2])["missing_parts"] == ""
                @test r["finest_missing_parts"] == "" && !isempty(r["finest_bar"])
                # C7f has C7's space and fine sets, so C7's estimate.
                @test r["estimate"] == row("C7", id)["estimate"]
                @test r["plant_meets_bound"] == "true"
            end
            @test [row("C7f", id)["band"] for id in ids] == ["meets bound", "shortfall within bar"]
            @test [row("C7f", id)["t3_flag"] for id in ids] == ["false", "true"]
        end
    end

    @testset "T6-8 (d): an excluded value at the finest pair gives no estimate, gap, bar or band and no fallback to another pair; the note names the pair, the exclusion and the class missing_values [F18 (no fallback); D018 (c)]" begin
        for id in ("v7-energy-pl0.07bar", "v7-purity-min-pl0.07bar")
            @test refined("TTFx", id)["class"] == "missing_values"
            r = row("C7x", id)
            @test r["finest_run"] == "g7_x025" && r["finest_value"] == ""
            @test all(field -> r[field] == "", ("estimate", "gap", "bar", "band", "e_d", "finest_bar"))
            @test occursin("(80; 0.25 s)", r["note"]) && occursin("g7_x025", r["note"]) && occursin("excluded", r["note"])
            @test occursin("missing_values", r["note"])
        end
    end

    @testset "T6-8 (e): at 0.02 bar the note names the class of each reported_beside sequence from refinement.csv, \"reported, not combined\"; without reported_beside it names no other sequence [D004 (NT4 precedent); Q2 (b)]" begin
        id = "v7-purity-min-pl0.02bar"
        @test refined("TTFe", id)["class"] in ("diverging", "oscillatory")
        r = row("Cae", id)
        @test r["estimate"] == ""
        class = refined("TT4e", id)["class"]
        # The CSV fields hold no commas (`field` writes them as semicolons).
        @test occursin(csv_text("TT4e: $class (reported, not combined)"), r["note"])
        @test !occursin("TT4e", row("Ca", id)["note"]) && !occursin(csv_text("reported, not combined"), row("Ca", id)["note"])
    end

    @testset "T6-9 (a): Ward and Pini's V1 and V2 bars beside the productivity and energy rows, value and atol bitwise from ward2022.toml, with the labels, basis and notes of Q5 (a) [plan Sec. 6.1 bullet 3, amended; ward2022 V1, V2, U2; F25]" begin
        label = Dict("blue" => "another implementation (Ward and Pini)", "orange" => "Haghpanah et al. as plotted by Ward and Pini (U2)")
        basis = Dict(
            ("v1", "blue") => "bed volume, SI Eq. (39)", ("v1", "orange") => "bed volume, Haghpanah Figure 12 x (1 - epsilon) (U2)",
            ("v2", "blue") => "", ("v2", "orange") => "",
        )
        beside = [
            ("C7", "v11-productivity-pl0.07bar", "v1-productivity", "pl0.07bar"), ("C7", "v7-energy-pl0.07bar", "v2-energy", "pl0.07bar"),
            ("Ca", "v11-productivity-pl0.02bar", "v1-productivity", "pl0.02bar"), ("Ca", "v7-energy-pl0.02bar", "v2-energy", "pl0.02bar"),
            ("Cb", "v8-productivity", "v1-productivity", "pl0.02bar"), ("Cb", "v8-energy-min", "v2-energy", "pl0.02bar"),
        ]
        for (combined, id, quantity, suffix) in beside
            r = row(combined, id)
            v = quantity[1:2]
            for colour in ("blue", "orange")
                w = ward["$quantity-$colour-$suffix"]
                @test r["$(colour)_id"] == w.id
                @test parse(Float64, r["$(colour)_value"]) == w.value && parse(Float64, r["$(colour)_atol"]) == w.atol
                @test r["$(colour)_label"] == label[colour]
                @test r["$(colour)_basis"] == csv_text(basis[(v, colour)])
            end
            if v == "v2"
                @test occursin(csv_text("pump efficiency eta(p), Eq. (11), differs"), r["note"])
                @test occursin("Table 6 energy as plotted (U2)", r["note"])
            else
                @test !occursin("pump efficiency", r["note"]) && !occursin("as plotted (U2)", r["note"])
            end
        end
    end

    @testset "T6-9 (b): purity, recovery and energy-penalty rows have empty beside fields, and no column compares a Ward value with the model [plan Sec. 6.1 bullet 3]" begin
        for e in entries
            occursin(r"purity|recovery|penalty", e.id) || continue
            r = row(e.combination, e.id)
            @test all(field -> r[field] == "", empty_beside)
        end
        @test count(name -> startswith(name, "blue_") || startswith(name, "orange_"), EB_REPORT_HEADERS["gap.csv"]) == 10
        @test !any(name -> occursin(r"ward|difference", name), EB_REPORT_HEADERS["gap.csv"])
    end

    @testset "T6-10: each row names its plant and finest runs with the commit and manifest hash of their own provenance.toml, and inputs.toml holds the SHA-256 of the map, the reference file and the ward2022 file [CLAUDE.md Experiments; plan Sec. 6.1]" begin
        for r in gap_rows, role in ("plant", "finest")
            run = r["$(role)_run"]
            isempty(run) && continue
            provenance = TOML.parsefile(joinpath(root, run, "provenance.toml"))
            @test r["$(role)_commit"] == provenance["commit"] == by_id[run].commit
            @test r["$(role)_manifest_sha256"] == provenance["manifest_sha256"] == by_id[run].manifest_sha256
        end
        recorded = TOML.parsefile(joinpath(directory, "inputs.toml"))
        for (key, path) in (("observable_map", map_path), ("reference_file", reference_path), ("beside_reference_file", ward_path))
            @test get(recorded, "$(key)_sha256", "") == bytes2hex(sha256(read(path)))
        end
    end

    @testset "T6-4: bad [[gap]] tables and their inputs are refused with an ArgumentError naming the value, and no run directory is written [julia-code rule; plan decision 2; D006]" begin
        refused = (change::Function, words::Vector{String}) -> begin
            bad = deepcopy(config)
            change(bad)
            eb33_refused(sandbox, root, bad, words)
        end
        gap = (bad::AbstractDict, combined::String) -> only(g for g in bad["gap"] if g["combined"] == combined)
        # (i) a point outside GAP_POINTS; GAP_POINTS are point labels of the level file.
        refused(bad -> (gap(bad, "Ca")["point"] = "table6_003"), ["table6_003", "plan decision 2"])
        @test all(point -> haskey(T6G_LEVEL_POINTS, point), sandbox_global(sandbox, :GAP_POINTS))
        # (ii) a combination whose runs sit at another point (the 0.07 bar runs in a 0.02 bar row).
        refused(["C7", "g7_n20", "table6_007", "7000.0 Pa"]) do bad
            push!(bad["gap"], t6g_gap("table6_002", "C7", T6G_PLANT, ["v7-energy-pl0.02bar"]))
        end
        # (iii) an entry that is not a map row at the point.
        refused(bad -> push!(gap(bad, "Ca")["entries"], "v7-energy-pl0.07bar"), ["v7-energy-pl0.07bar", "table6_007", "table6_002"])
        # (iv) a reference bound other than "lower" (refused when the reference file is read).
        reference_copy = joinpath(mktempdir(), "haghpanah2013.toml")
        text = read(reference_path, String)
        changed = replace(text, r"(id = \"v7-purity-min-pl0\.02bar\"[^\[]*?)bound = \"lower\"" => s"\1bound = \"upper\"")
        @test changed != text
        write(reference_copy, changed)
        refused(bad -> (bad["inputs"]["reference_file"] = reference_copy), ["v7-purity-min-pl0.02bar", "upper"])
        # (v) a plant pair that is not a run of the combination's levels.
        refused(bad -> (gap(bad, "C7")["plant_max_dt"] = 0.5), ["C7", "(40; 0.5 s)"])
        # (vi) a combined that names no [[combined]] entry.
        refused(bad -> (gap(bad, "Ca")["combined"] = "C_none"), ["C_none"])
        # (vii)-(ix) beside ids: absent from ward2022, of another unit, of another row.
        beside_of = (bad::AbstractDict, combined::String, entry::String) -> only(b for b in gap(bad, combined)["beside"] if b["entry"] == entry)
        refused(bad -> (beside_of(bad, "Ca", "v11-productivity-pl0.02bar")["ids"][1] = "v1-productivity-blue-pl0.04bar"), ["v1-productivity-blue-pl0.04bar"])
        refused(bad -> (beside_of(bad, "Ca", "v11-productivity-pl0.02bar")["ids"] = t6g_ward("v2-energy", "pl0.02bar")), ["v2-energy-blue-pl0.02bar", "J/kg", "mol/(m3 s)"])
        refused(bad -> (beside_of(bad, "Ca", "v11-productivity-pl0.02bar")["ids"] = t6g_ward("v1-productivity", "pl0.07bar")), ["v1-productivity-blue-pl0.07bar", "table6_002"])
        # (x) beside_reference_file absent, or outside test/reference/.
        refused(bad -> (bad["inputs"]["beside_reference_file"] = joinpath("test", "reference", "ward2022_none.toml")), ["beside_reference_file", "ward2022_none.toml"])
        outside = joinpath(mktempdir(), "ward2022.toml")
        cp(ward_path, outside)
        refused(bad -> (bad["inputs"]["beside_reference_file"] = outside), ["beside_reference_file", "test/reference"])
        # (xi) [[gap.beside]] without beside_reference_file.
        refused(bad -> delete!(bad["inputs"], "beside_reference_file"), ["gap.beside", "beside_reference_file"])
        # (xii) unknown keys in [[gap]] and [[gap.beside]].
        refused(bad -> (gap(bad, "Ca")["plant_ncell"] = 40), ["gap", "plant_ncell"])
        refused(bad -> (beside_of(bad, "Ca", "v7-energy-pl0.02bar")["colour"] = "blue"), ["gap.beside", "colour"])
        # (xiii) a reported_beside name that is no sequence, or whose runs sit at another point.
        refused(bad -> (gap(bad, "Cae")["reported_beside"] = ["TT4_none"]), ["TT4_none"])
        refused(bad -> (gap(bad, "Cae")["reported_beside"] = ["TT7"]), ["TT7", "g7_t4", "table6_007"])
    end
end

@testset "T6-12 (c), an addition to the test list (approved 2026-12-26): four-run fine sets end to end; estimate = φ(finest pair) - e_d = c_e - s_e K τ_a τ_b with τ_a and τ_b the two finest steps of the finest three runs, at both rows (integration test) [F18; eca2019, Eqs. (4), (8)-(10); D018; Q2 (a)]" begin
    repository = T6G_REPOSITORY
    common = Module(gensym(:common))
    Base.include(common, joinpath(repository, "experiments", "common", "haghpanah2013.jl"))
    header = sandbox_global(common, :PERFORMANCE_HEADER)
    reference = Dict(entry.id => entry for entry in load_reference(joinpath(repository, "test", "reference", "haghpanah2013.toml")))
    inputs = mktempdir()
    map_path = joinpath(inputs, "observables.toml")
    map_rows = t6g_map(map_path)
    entries = t6g_entries(reference, map_rows)
    t6g_check_fixture(entries)
    fine = 0.125  # s, the fourth fine step, half the finest of section C's fine set
    four = [e for e in entries if e.combination in ("C7", "Ca")]
    # C7's and Ca's fine sets with a fourth, finer run, built with the section C construction.
    runs = [
        t6g_runs(entries);
        [
            t6g_newton(
                "$(T6G_COMBINATIONS[name].prefix)_t$(t6g_step_name(fine))", T6G_COMBINATIONS[name].point, 80, fine,
                t6g_values([e for e in four if e.combination == name], 80, fine),
            ) for name in ("C7", "Ca")
        ]
    ]
    root = mktempdir()
    foreach(run -> eb33_write_run(root, run, header), runs)
    config = t6g_config(map_path)
    fine_runs = (p::String) -> ["$(p)_n80", "$(p)_t05", "$(p)_t025", "$(p)_t$(t6g_step_name(fine))"]
    # Own time sequences, so that each time sequence keeps one time_fine (check_refinement_names).
    append!(
        config["sequences"], [
            t6g_sequence("TT7_4", "max_dt", ["g7_t4", "g7_t2", "g7_n80"], "FP7"), t6g_sequence("TTF7_4", "max_dt", fine_runs("g7"), "FP7"),
            t6g_sequence("TTa_4", "max_dt", ["ga_n80"], "FPa"), t6g_sequence("TTFa_4", "max_dt", fine_runs("ga"), "FPa"),
        ],
    )
    config["combined"] = [
        Dict{String, Any}("name" => "C7_4", "space" => "TN7", "time" => "TT7_4", "time_fine" => "TTF7_4"),
        Dict{String, Any}("name" => "Ca_4", "space" => "TNa", "time" => "TTa_4", "time_fine" => "TTFa_4"),
    ]
    ids = (name::String) -> [e.id for e in four if e.combination == name]
    config["gap"] = [t6g_gap("table6_007", "C7_4", T6G_PLANT, ids("C7")), t6g_gap("table6_002", "Ca_4", T6G_PLANT, ids("Ca"))]
    delete!(config, "newton_plain")
    config_path = joinpath(inputs, "table6_report_t6_12c.toml")
    open(io -> TOML.print(io, config), config_path, "w")
    directory = withenv(() -> call_sandbox(eb_report_sandbox(), :main, config_path), "RESULTS_ROOT" => root)
    gap_rows = eb_csv_rows(joinpath(directory, "gap.csv")).rows
    @test length(gap_rows) == length(four)
    for e in four
        combined = e.combination * "_4"
        r = only(r for r in gap_rows if r["combined"] == combined && r["id"] == e.id)
        tau_a, tau_b = t6g_tau(80, fine, e.point), t6g_tau(80, T6G_FINE_DT[2], e.point)
        estimate = e.c - e.s * EB38_K * tau_a * tau_b
        tol = T6G_TOL * abs(e.entry.value)
        # The fixture separates the right fine limit from the coarsest three's (mutation of T6-12 (c)).
        @test abs(e.s * EB38_K * (t6g_tau(80, T6G_FINE_DT[1], e.point) * tau_b - tau_a * tau_b)) > T6G_GUARD * tol
        @test (r["finest_ncells"], parse(Float64, r["finest_max_dt_s"])) == ("80", fine)
        @test r["finest_run"] == "$(T6G_COMBINATIONS[e.combination].prefix)_t$(t6g_step_name(fine))"
        @test !isempty(r["estimate"]) && abs(parse(Float64, r["estimate"]) - estimate) <= tol
        @test !isempty(r["gap"]) && abs(parse(Float64, r["gap"]) - (estimate - e.entry.value)) <= tol
    end
end

@testset "T6-5 (a): 0.07 bar is X1's configuration rerun, with the added run: X1's entries except runs, no [plant] or [[newton_plain]], X1's lengths and shared positions (TTF one longer), configs equal to X1's by the snapshot's parsed hashes at other commits, the 17 runs at one commit and the added run at another, the identity rerun identical, and the runs as in the snapshot [plan Sec. 6.1, Method bullet 1 (amended 2026-12-23); Q1, Q2 (a), Q6 (b); answers of 2026-12-26]" begin
    t = t6r_inputs()
    config, snapshot, x1 = t.config, t.snapshot, t.x1
    without_runs = (table::AbstractDict) -> Dict(k => v for (k, v) in table if k != "runs")
    runs_of = (c::AbstractDict, kind::String, name::String) -> t6r_entry(c, kind, name)["runs"]
    @testset "entries parse equal to X1's except runs; no [plant] (answer 2026-12-26) and no [[newton_plain]] (Q1 (ii) (b))" begin
        for (kind, name) in (T6R_X1_ENTRIES..., ("combined", "C_table6"))
            @test without_runs(t6r_entry(config, kind, name)) == without_runs(t6r_entry(x1, kind, name))
        end
        @test !haskey(config, "plant")
        @test !haskey(config, "newton_plain")
    end
    @testset "lengths and shared positions" begin
        for (kind, name) in T6R_X1_ENTRIES
            extra = name == "TTF" ? 1 : 0
            @test length(runs_of(config, kind, name)) == length(runs_of(x1, kind, name)) + extra
        end
        for c in (config, x1)
            shared = last(runs_of(c, "sequences", "TN"))
            @test last(runs_of(c, "sequences", "TT")) == shared
            @test first(runs_of(c, "sequences", "TTF")) == shared
            @test first(runs_of(c, "tolerance_sets", "FP_newton_table6")) == shared
        end
    end
    @testset "against X1, by the snapshot" begin
        without_x1 = 0
        for (kind, name) in T6R_X1_ENTRIES
            x1_runs = runs_of(x1, kind, name)
            for row in t6r_rows(snapshot, name)
                if row["position"] <= length(x1_runs)
                    @test get(row, "x1_run", nothing) == x1_runs[row["position"]]
                    @test row["config_parsed_sha256"] == get(row, "x1_config_parsed_sha256", nothing)
                    @test row["commit"] != get(row, "x1_commit", nothing)
                else
                    without_x1 += 1
                    @test (name, row["position"]) == ("TTF", length(x1_runs) + 1)
                    @test !any(startswith("x1_"), keys(row))
                    # The added run: X1's (400, 1/16 s) config with only the step changed (T6-1 (b)).
                    step = ["numerics" => "max_dt", "numerics" => "first_dt"]
                    added = t6r_config_of(row)
                    ctf = TOML.parsefile(joinpath(T6G_REPOSITORY, "experiments", "configs", "x1", "x1_ctf_newton_n400_dt16_pl0.07bar.toml"))
                    @test t6r_without(added, step) == t6r_without(ctf, step)
                    @test added["numerics"]["max_dt"] == 1 / 64
                    @test added["numerics"]["first_dt"] == t.levels["first_dt_factor"] * added["numerics"]["max_dt"]
                end
            end
        end
        @test without_x1 == 1
    end
    identity = snapshot["identity"]
    added = only(row for row in t6r_rows(snapshot, "TTF") if row["position"] == length(runs_of(x1, "sequences", "TTF")) + 1)
    @testset "commits (Q6 (b))" begin
        batch_commit = Dict(b["batch"] => b["commit"] for b in snapshot["batches"])
        @test added["batch"] == identity["batch"]
        rerun = [row for row in snapshot["runs"] if row["batch"] != identity["batch"]]
        @test !isempty(rerun)
        @test length(unique(row["commit"] for row in rerun)) == 1
        @test Set(row["batch"] for row in rerun) == setdiff(Set(keys(batch_commit)), [identity["batch"]])
        @test all(row -> row["commit"] == batch_commit[row["batch"]], rerun)
        @test length(batch_commit) == 3
        @test added["commit"] == batch_commit[identity["batch"]]
        @test added["commit"] != first(rerun)["commit"]
        @test all(row -> row["dirty"] === false && row["on_origin_main"] === true, snapshot["runs"])
    end
    @testset "identity rerun (Q6 (b); open question 1, answer 2026-12-26)" begin
        @test identity["kept_run"] == first(runs_of(config, "sequences", "TTF"))
        @test identity["commit"] == added["commit"]
        @test !isempty(identity["files"])
        @test identity["identical"] === true
        @test identity["steps_identical"] === true
    end
    @testset "the runs of each entry are the snapshot's, in position order" begin
        @test Set(row["entry"] for row in snapshot["runs"]) == Set(name for (_, name) in T6R_RUN_ENTRIES)
        for (kind, name) in T6R_RUN_ENTRIES
            rows = t6r_rows(snapshot, name)
            @test [row["position"] for row in rows] == 1:length(rows)
            @test runs_of(config, kind, name) == [row["run"] for row in rows]
        end
    end
end

@testset "T6-5 (b): X1's error methods unchanged: [refinement], [noise_floor], [peclet] and [inputs] observable_map and reference_file as parsed in x1_report.toml; beside_reference_file is ward2022.toml [plan Sec. 6.1, Method line (celik2008, eca2019; D013 to D019)]" begin
    t = t6r_inputs()
    for key in ("refinement", "noise_floor", "peclet")
        @test t.config[key] == t.x1[key]
    end
    for key in ("observable_map", "reference_file")
        @test t.config["inputs"][key] == t.x1["inputs"][key]
    end
    @test t.config["inputs"]["beside_reference_file"] == "test/reference/ward2022.toml"
end

@testset "T6-5 (c): the 0.02 bar layout C_table6_002 (TN_pl0.02bar of 4 runs, TT_pl0.02bar its last run, TTF_pl0.02bar of 4 runs from it) and TTF at 0.07 bar, by the committed configs; solver floor FP_newton_table6; no TT4_pl0.02bar or reported_beside; check_time_fine passes [D016; D018 (f); Q2 (a)]" begin
    t = t6r_inputs()
    config, snapshot, points = t.config, t.snapshot, t.levels["points"]
    runs_of = (name::String) -> t6r_entry(config, "sequences", name)["runs"]
    c = t6r_entry(config, "combined", "C_table6_002")
    @test (c["space"], c["time"], c["time_fine"]) == ("TN_pl0.02bar", "TT_pl0.02bar", "TTF_pl0.02bar")
    @test length(runs_of("TN_pl0.02bar")) == 4
    @test runs_of("TT_pl0.02bar") == [last(runs_of("TN_pl0.02bar"))]
    @test length(runs_of("TTF_pl0.02bar")) == 4
    @test first(runs_of("TTF_pl0.02bar")) == last(runs_of("TN_pl0.02bar"))
    numerics = (row::AbstractDict) -> begin
        run_config = t6r_config_of(row)
        (run_config["numerics"]["ncells"], run_config["numerics"]["max_dt"], run_config["case"]["P_L"])
    end
    P2, P7 = points["table6_002"]["P_L"], points["table6_007"]["P_L"]
    @test numerics.(t6r_rows(snapshot, "TN_pl0.02bar")) == [(n, 1 / 8, P2) for n in (50, 100, 200, 400)]
    @test numerics.(t6r_rows(snapshot, "TTF_pl0.02bar")) == [(400, dt, P2) for dt in (1 / 8, 1 / 16, 1 / 32, 1 / 64)]
    @test t6r_entry(config, "combined", "C_table6")["time_fine"] == "TTF"
    @test numerics.(t6r_rows(snapshot, "TTF")) == [(400, dt, P7) for dt in (1 / 8, 1 / 16, 1 / 32, 1 / 64)]
    at_002 = [s for s in config["sequences"] if endswith(s["name"], "_pl0.02bar")]
    @test Set(s["name"] for s in at_002) == Set(["TN_pl0.02bar", "TT_pl0.02bar", "TTF_pl0.02bar"])
    @test all(s -> s["noise_set"] == "FP_newton_table6", at_002)
    @test !any(s -> s["name"] == "TT4_pl0.02bar", config["sequences"])
    @test !any(g -> haskey(g, "reported_beside"), config["gap"])
    sandbox = eb_report_sandbox()
    settings = call_sandbox(sandbox, :x1_report_settings, config, T6G_REPOSITORY)
    @test Set(c.name for c in settings.combined) == Set(["C_table6", "C_table6_002"])
    @test all(c -> call_sandbox(sandbox, :check_time_fine, settings, c) === nothing, settings.combined)
end

@testset "T6-5 (d): two [[gap]] tables, table6_002 with C_table6_002 and table6_007 with C_table6; entries are the map rows at each point with a reference entry; the plant pair is the launch design's; Ward and Pini's V1 and V2 beside the productivity and energy entries (T6-9 (a)); the settings pass x1_report_settings [plan Sec. 2.1 (frozen plant); plan decision 2; Sec. 6.1 bullet 3 (Q5 (a))]" begin
    t = t6r_inputs()
    config, points = t.config, t.levels["points"]
    gaps = config["gap"]
    @test length(gaps) == 2
    by_point = Dict(g["point"] => g for g in gaps)
    @test Set(keys(by_point)) == Set(["table6_002", "table6_007"])
    @test by_point["table6_002"]["combined"] == "C_table6_002"
    @test by_point["table6_007"]["combined"] == "C_table6"
    observables = TOML.parsefile(joinpath(T6G_REPOSITORY, config["inputs"]["observable_map"]))["observables"]
    reference = Set(entry.id for entry in load_reference(joinpath(T6G_REPOSITORY, config["inputs"]["reference_file"])))
    numerics = t.launch["numerics"]
    for (point, g) in by_point
        expected = Set(row["id"] for row in observables if get(row, "point", nothing) == point && row["id"] in reference)
        @test !isempty(expected)
        @test Set(g["entries"]) == expected
        @test length(g["entries"]) == length(expected)
        @test g["plant_ncells"] == numerics["ncells"]
        @test g["plant_max_dt"] == numerics["max_dt"]
        label = points[point]["label"]
        v1, v2 = ["v1-productivity-$colour-$label" for colour in ("blue", "orange")], ["v2-energy-$colour-$label" for colour in ("blue", "orange")]
        expected_beside = Dict("v11-productivity-$label" => v1, "v7-energy-$label" => v2)
        point == "table6_002" && merge!(expected_beside, Dict("v8-productivity" => v1, "v8-energy-min" => v2))
        @test Dict(b["entry"] => b["ids"] for b in get(g, "beside", Any[])) == expected_beside
    end
    @test call_sandbox(eb_report_sandbox(), :x1_report_settings, config, T6G_REPOSITORY) isa NamedTuple
end
