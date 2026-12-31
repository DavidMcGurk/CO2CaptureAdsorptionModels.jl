# Tests IA1 (a), IA2 (a), IA3 (A), IA5 (A) and IA7-IA10 of docs/plans/mpc-official-runs-tests.md,
# item 2 (plan Sec. 6.2 A): experiments/input_authority_steady.jl, the steady sensitivities at
# the nominal point, one run of many Newton solves. Its smoke config
# (experiments/configs/input_authority_steady_smoke.toml) is the Table 6 row at 0.07 bar with
# a plant column at N = 10 and a second column at N = 5; the smoke run (42 solves) is made
# once per process (input_authority_steady_helpers.jl). Item 2 has no published values:
# every expected value is a construction (bitwise identity of shared computations), a
# closed form on constructed inputs, or an invariant. Every run writes under mktempdir()
# with RESULTS_ROOT.
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using Test
using TOML

@isdefined(ia_sandbox) || include("input_authority_steady_helpers.jl")

@testset "IA1 (a): each perturbation is composed with the retune departure F; t_ads is (spec_value × F)(1 + s) [plan Sec. 6.2 A; D021; apply_departures]" begin
    config = ia_smoke_config()
    snapshot = ia_snapshot()
    F = snapshot.factor
    p_row = ia_row_parameters(config)
    departures = ia_call(:config_departures, config)
    @test length(departures) == 1 && first(only(departures)) == (:operating, :t_ads) && last(only(departures)) === F
    @test p_row.operating.t_ads == snapshot.spec_value
    for size in config["criteria"]["sizes"], sign in (1, -1)
        s = sign * size
        @testset "s = $s" begin
            composed = ia_call(:compose_departures, departures, "t_ads", s)
            @test length(composed) == 1
            @test first(only(composed)) == (:operating, :t_ads)
            @test last(only(composed)) == F * (1 + s)
            p, applied = ia_call(:perturbed_parameters, p_row, departures, "t_ads", s)
            @test length(applied) == 1 && only(applied).input == (:operating, :t_ads)
            @test only(applied).factor == F * (1 + s)
            # spec × (F(1 + s)) against (spec × F)(1 + s): four roundings of at most eps/2 each
            # bound the difference by 2 eps (1 + O(eps)).
            @test p.operating.t_ads ≈ (snapshot.spec_value * F) * (1 + s) rtol = 3 * eps(Float64)
            for input in ("P_I", "P_H")
                field = Symbol(input)
                composed = ia_call(:compose_departures, departures, input, s)
                @test length(composed) == 2
                @test only(last(c) for c in composed if first(c) == (:operating, :t_ads)) === F
                @test only(last(c) for c in composed if first(c) == (:operating, field)) == 1 + s
                p, applied = ia_call(:perturbed_parameters, p_row, departures, input, s)
                @test Set(d.input for d in applied) == Set([(:operating, :t_ads), (:operating, field)])
                @test only(d.factor for d in applied if d.input == (:operating, :t_ads)) === F
                @test only(d.factor for d in applied if d.input == (:operating, field)) == 1 + s
                @test getfield(p.operating, field) == getfield(p_row.operating, field) * (1 + s)
                @test p.operating.t_ads == p_row.operating.t_ads * F
            end
        end
    end
    # At the committed snapshot spec_value × F equals the printed t_ads_s exactly, so a
    # script reading t_ads_s would pass the cases above. A row whose t_ads is 1.25 times
    # the spec value (constructed; 1.25 is exact in binary) makes the two differ.
    @testset "the nominal follows the row's t_ads, not the snapshot's printed t_ads_s" begin
        t_ads_s = TOML.parsefile(snapshot.path)["nominal"]["t_ads_s"]
        o = p_row.operating
        t_alt = 1.25 * o.t_ads
        o_alt = OperatingParameters(o.P_H, o.P_I, o.P_L, o.v_feed, o.y_feed, o.λ, o.t_press, t_alt, o.t_bd, o.t_evac)
        p_alt = Haghpanah2013Parameters(p_row.isotherm, p_row.column, p_row.ldf, o_alt, p_row.energy)
        @test !isapprox(t_alt * F, t_ads_s; rtol = 1.0e-3)
        for size in config["criteria"]["sizes"], sign in (1, -1)
            s = sign * size
            p, _ = ia_call(:perturbed_parameters, p_alt, departures, "t_ads", s)
            # Same four-rounding bound as above.
            @test p.operating.t_ads ≈ (t_alt * F) * (1 + s) rtol = 3 * eps(Float64)
            for input in ("P_I", "P_H")
                p, _ = ia_call(:perturbed_parameters, p_alt, departures, input, s)
                @test p.operating.t_ads == t_alt * F
            end
        end
    end
end

@testset "IA2 (a): configs the script cannot honour are refused before a run directory is made, naming the entry, its value and its unit [plan Sec. 6.2 A; julia-code.md; OM9 (b) precedent]" begin
    config = ia_smoke_config()
    snapshot = ia_snapshot()
    p, _ = apply_departures(ia_row_parameters(config), ia_call(:config_departures, config))
    o = p.operating
    small = minimum(config["criteria"]["sizes"])
    # Sizes that cross the orderings at the smoke's row, computed from its p.
    crossing_PI, crossing_PH = 0.9, 0.95
    @test o.P_I * (1 - crossing_PI) < o.P_L && o.P_H * (1 - crossing_PI) > o.P_I
    @test o.P_H * (1 - crossing_PH) < o.P_I
    without_PI = (parsed::AbstractDict) -> begin
        parsed["inputs"] = filter(t -> t["name"] != "P_I", parsed["inputs"])
        parsed["floor"]["members"] = filter(t -> t["name"] != "P_I", parsed["floor"]["members"])
    end
    cases = [
        ("(1) P_I(1 - s) below P_L", c::AbstractDict -> (c["criteria"]["sizes"] = [small, crossing_PI]), ("P_I", "P_L", "Pa")),
        (
            "(2) P_H(1 - s) below P_I", c::AbstractDict -> (without_PI(c); c["criteria"]["sizes"] = [small, crossing_PH]),
            ("P_H", "P_I", "Pa"),
        ),
        ("(3) an unknown input", c::AbstractDict -> push!(c["inputs"], Dict{String, Any}("name" => "P_X")), ("P_X",)),
        (
            "(4) a basis for t_ads", c::AbstractDict -> (only(t for t in c["inputs"] if t["name"] == "t_ads")["basis"] = "molar"),
            ("basis", "t_ads"),
        ),
        (
            "(4) an unknown basis",
            c::AbstractDict -> (first(t for t in c["inputs"] if t["name"] == "P_H")["basis"] = "mass"), ("basis", "mass"),
        ),
        ("(5) a departure of a perturbed input", c::AbstractDict -> (c["departures"]["operating"]["P_I"] = 1.0), ("operating.P_I",)),
        (
            "(6) a t_ads factor other than the snapshot's",
            c::AbstractDict -> (c["departures"]["operating"]["t_ads"] = nextfloat(snapshot.factor)),
            ("operating.t_ads", string(nextfloat(snapshot.factor))),
        ),
        ("(8) a size of 0", c::AbstractDict -> (c["criteria"]["sizes"] = [0.0, 0.1]), ("sizes", "0.0")),
        ("(8) a size of 1", c::AbstractDict -> (c["criteria"]["sizes"] = [0.05, 1.0]), ("sizes", "1.0")),
        ("(8) a negative size", c::AbstractDict -> (c["criteria"]["sizes"] = [-0.05, 0.1]), ("sizes", "-0.05")),
        ("(8) a repeated size", c::AbstractDict -> (c["criteria"]["sizes"] = [0.1, 0.1]), ("sizes", "0.1")),
        ("(8) sizes in decreasing order", c::AbstractDict -> (c["criteria"]["sizes"] = [0.1, 0.05]), ("sizes", "[0.1, 0.05]")),
    ]
    for (case, change, words) in cases
        @testset "$case" begin
            refused = ia_refusal(ia_config(change))
            @test refused.error isa ArgumentError
            @testset "names $word" for word in words
                @test occursin(word, ia_message(refused.error))
            end
            @test isempty(readdir(refused.root))
        end
    end
    @testset "(7) the sensitivity function refuses s = 0" begin
        caught = try
            ia_call(:sensitivity, 0.875, 0.75, 0.0)
            nothing
        catch e
            e
        end
        @test caught isa ArgumentError
    end
end

@testset "IA3 (A): a zero perturbation on either P_H basis changes nothing: bitwise-equal Newton outputs and zero metric differences [plan Sec. 6.2 A, construction; FO2; OM7]" begin
    smoke = ia_smoke_run()
    snapshot = ia_snapshot()
    settings = ia_call(:steady_settings, TOML.parsefile(smoke.config))
    nominal = first(ia_call(:solve_list, settings))
    @test nominal.input == "nominal" && nominal.column == "plant" && !nominal.floor && nominal.s == 0.0
    nominal_row = only(r for r in ia_records(joinpath(smoke.directory, "sensitivities.csv")) if r["solve"] == "1")
    run = start_run("input_authority_steady", smoke.config; root = mktempdir())
    for (k, basis) in ((2, "fixed_v"), (3, "molar"))
        @testset "basis $basis" begin
            solve = merge(nominal, (; input = "P_H", basis, s = 0.0))
            result = Base.invokelatest(sandbox_global(ia_sandbox(), :evaluate_steady), run, settings, solve, k)
            @test only(d.factor for d in result.applied if d.input == (:operating, :t_ads)) === snapshot.factor
            @test only(d.factor for d in result.applied if d.input == (:operating, :P_H)) === 1.0
            if basis == "molar"
                @test result.feed.v_feed == result.p.operating.v_feed
            else
                @test result.feed === nothing
            end
            @testset "m(0) - m_nom of $m" for m in IA_METRICS
                @test result.row[m] - ia_number(nominal_row[m]) == 0.0
            end
            @testset "iter$(k)_$file" for file in IA_NEWTON_FILES
                @test read(joinpath(run.directory, "iter$(k)_$file")) == read(joinpath(smoke.directory, "iter1_$file"))
            end
            timing = (path::AbstractString) -> [ia_column(path, c) for c in ("index", "ministeps", "report_steps")]
            @test timing(joinpath(run.directory, "iter$(k)_timing.csv")) == timing(joinpath(smoke.directory, "iter1_timing.csv"))
        end
    end
    finish_run(run)
end

@testset "IA5 (A): the molar basis holds ε A v P_H through v' = v (P_H,nom/P_H) with D_L at design; v_feed fixed keeps the rate [plan Sec. 6.2 A; D023; FO3; Mocca builder.jl:289-293]" begin
    config = ia_smoke_config()
    p_row = ia_row_parameters(config)
    departures = ia_call(:config_departures, config)
    p_nom, _ = apply_departures(p_row, departures)
    n = config["numerics"]
    numerics = (;
        ncells = n["ncells"], max_dt = n["max_dt"], first_dt = n["first_dt"], keep_step_pattern = n["keep_step_pattern"],
        nonlinear_tolerance = n["nonlinear_tolerance"],
    )
    P_H_nom, v, y = p_nom.operating.P_H, p_nom.operating.v_feed, p_nom.operating.y_feed
    ads = (process::Mocca.Process) -> Mocca.stages(process)[step_index(:ads)]
    rate = (process::Mocca.Process) -> ads(process).settings[FEED_DEVICE].law.rate
    nominal = ia_call(:steady_process, p_nom, numerics, "fixed_v", P_H_nom)
    rate_nom = rate(nominal.process)
    D_design = CO2CaptureAdsorptionModels.design_axial_dispersion(
        cycle_process(p_nom; numerics.ncells, numerics.max_dt, numerics.first_dt, numerics.keep_step_pattern),
    )
    @testset "P_H factor 2.0 (dyadic)" begin
        p, _ = ia_call(:perturbed_parameters, p_row, departures, "P_H", 1.0)
        @test p.operating.P_H == 2 * P_H_nom
        molar = ia_call(:steady_process, p, numerics, "molar", P_H_nom)
        @test molar.feed.v_feed == v / 2
        @test rate(molar.process) == Mocca.interstitial_flow_rate(molar.process.flowsheet[BED], v / 2)
        @test rate(molar.process) * p.operating.P_H == rate_nom * P_H_nom
        @test unique(molar.process.parameters[BED][:AxialDispersion]) == [D_design]
        @test ads(molar.process).settings[FEED_DEVICE].inlet.composition == [y, 1 - y]
    end
    @testset "P_H factor 1.05" begin
        p, _ = ia_call(:perturbed_parameters, p_row, departures, "P_H", 0.05)
        molar = ia_call(:steady_process, p, numerics, "molar", P_H_nom)
        @test molar.feed.v_feed == v * (P_H_nom / p.operating.P_H)
        @test rate(molar.process) == Mocca.interstitial_flow_rate(molar.process.flowsheet[BED], v * (P_H_nom / p.operating.P_H))
        # Eight roundings (ratio, v', ε v', · A, · P_H; ε v, · A, · P_H,nom) of at most eps/2
        # each bound the difference by 4 eps (1 + O(eps)).
        @test rate(molar.process) * p.operating.P_H ≈ rate_nom * P_H_nom rtol = 5 * eps(Float64)
        @test unique(molar.process.parameters[BED][:AxialDispersion]) == [D_design]
        @testset "v_feed fixed" begin
            fixed = ia_call(:steady_process, p, numerics, "fixed_v", P_H_nom)
            @test fixed.feed === nothing
            @test rate(fixed.process) == rate_nom
        end
    end
end

@testset "IA7: sensitivities per relative change S = (m(s) - m(0))/s and per unit S/u_nom, the molar feed ratio, no β, productivity basis M5 (a) [plan Sec. 6.2 A; plan Sec. 2.1; closed form]" begin
    header = sandbox_global(ia_sandbox(), :SENSITIVITIES_HEADER)
    @test !any(name -> occursin("beta", name), header)
    @test "feed_ratio" in header && "productivity_basis" in header
    @test ia_call(:sensitivity, 0.875, 0.75, 0.125) == 1.0
    reference = Dict(
        "purity" => 0.75, "recovery" => 0.5, "E_T_J_per_kg" => 1048576.0, "productivity_mol_m3_s" => 0.5, "n_CO2_in_mol" => 2.0,
    )
    # (changed, s, u_nom, expected S, expected S per unit), all dyadic.
    cases = (
        (
            Dict(
                "purity" => 0.875, "recovery" => 0.5625, "E_T_J_per_kg" => 1114112.0, "productivity_mol_m3_s" => 0.4375,
                "n_CO2_in_mol" => 2.125,
            ),
            0.125, 64.0,
            Dict("purity" => 1.0, "recovery" => 0.5, "E_T_J_per_kg" => 524288.0, "productivity_mol_m3_s" => -0.5),
            Dict("purity" => 2.0^-6, "recovery" => 2.0^-7, "E_T_J_per_kg" => 8192.0, "productivity_mol_m3_s" => -2.0^-7),
            1.0625,
        ),
        (
            Dict(
                "purity" => 0.71875, "recovery" => 0.46875, "E_T_J_per_kg" => 1052672.0, "productivity_mol_m3_s" => 0.53125,
                "n_CO2_in_mol" => 1.875,
            ),
            -0.0625, 65536.0,
            Dict("purity" => 0.5, "recovery" => 0.5, "E_T_J_per_kg" => -65536.0, "productivity_mol_m3_s" => -0.5),
            Dict("purity" => 2.0^-17, "recovery" => 2.0^-17, "E_T_J_per_kg" => -1.0, "productivity_mol_m3_s" => -2.0^-17),
            0.9375,
        ),
    )
    for (changed, s, u_nom, S, S_unit, ratio) in cases, basis in ("molar", "fixed_v")
        @testset "s = $s, basis $basis" begin
            fields = ia_call(:sensitivity_fields, changed, reference, s, u_nom, basis)
            @test all(in(header), keys(fields))
            @test fields["productivity_basis"] == "M5 (a)"
            @testset "$m" for m in IA_METRICS
                @test fields[m] == changed[m]
                @test fields["$(m)_nominal"] == reference[m]
                @test fields["S_$m"] == S[m]
                @test fields["S_per_unit_$m"] == S_unit[m]
            end
            if basis == "molar"
                @test fields["feed_ratio"] == ratio
            else
                @test !(get(fields, "feed_ratio", "") isa Real)
            end
        end
    end
end

@testset "IA8 (a): the outcome check refuses converged = false and fallback = cap, naming input, basis, size, sign and column [plan Sec. 6.2 A; nominal_retune.jl check_outcome precedent]" begin
    label = (; input = "P_H", basis = "molar", size = 0.1, sign = -1, column = "controller")
    @test ia_call(:check_outcome, label, true, "none") === nothing
    @test ia_call(:check_outcome, label, true, "converged") === nothing
    for (converged, fallback, word) in ((false, "none", "converge"), (true, "cap", "cap"))
        caught = try
            ia_call(:check_outcome, label, converged, fallback)
            nothing
        catch e
            e
        end
        @test caught isa ArgumentError
        @testset "names $text" for text in (word, label.input, label.basis, string(label.size), string(label.sign), label.column)
            @test occursin(text, ia_message(caught))
        end
    end
end

@testset "IA8 (b): a run whose first Newton solve cannot converge is refused there by the outcome check, with no row for it [plan Sec. 6.2 A; newton_route.jl; Mocca process.jl:495]" begin
    # tol = 5e-324: positive, so the config check accepts it, and below any cycle change
    # Newton's method can reach.
    config = ia_config(parsed::AbstractDict -> (parsed["css"]["tol"] = nextfloat(0.0); parsed["css"]["max_cycles"] = 1))
    @test TOML.parsefile(config)["css"]["tol"] === nextfloat(0.0)
    elapsed = @elapsed refused = ia_refusal(config)
    @info "IA8 (b): forced non-convergence run" elapsed_s = elapsed
    message = ia_message(refused.error)
    @test refused.error isa ArgumentError
    @test occursin("converge", message) && occursin("nominal", message) && occursin("plant", message)
    directories = readdir(refused.root; join = true)
    @test length(directories) == 1
    if length(directories) == 1
        path = joinpath(only(directories), "sensitivities.csv")
        @test !isfile(path) || length(filter(!isempty, readlines(path))) <= 1
    end
end

@testset "IA8 (c): every smoke solve converged, and each row's converged and fallback are its own iter<k>_css.csv steady row's [plan Sec. 6.2 A; newton_route.jl CSS_HEADER]" begin
    smoke = ia_smoke_run()
    for row in ia_records(joinpath(smoke.directory, "sensitivities.csv"))
        k = row["solve"]
        steady = only(r for r in ia_records(joinpath(smoke.directory, "iter$(k)_css.csv")) if r["phase"] == "steady")
        @test row["converged"] == "true"
        @test row["converged"] == steady["converged"]
        @test row["fallback"] == steady["fallback"]
    end
end

@testset "IA9: the floor solves are the nominal and the larger + perturbation of t_ads, P_I and P_H (molar) per column, equal to their T* solves except the two nonlinear tolerances [plan Sec. 6.2 A, decision 5; D016 construction]" begin
    config = ia_smoke_config()
    settings = ia_call(:steady_settings, config)
    solves = ia_call(:solve_list, settings)
    sizes = config["criteria"]["sizes"]
    larger = maximum(sizes)
    floor_table = config["floor"]
    @test first(solves).input == "nominal" && first(solves).column == "plant" && !first(solves).floor
    @test allunique((e.input, e.basis, e.size, e.sign, e.column, e.floor) for e in solves)
    @test all(e -> e.s == e.sign * e.size, solves)
    for (column, table) in (("plant", "numerics"), ("controller", "controller"))
        @testset "column $column" begin
            tstar = filter(e -> e.column == column && !e.floor, solves)
            floors = filter(e -> e.column == column && e.floor, solves)
            @test length(tstar) == 1 + length(config["inputs"]) * length(sizes) * 2
            @test all(e -> e.numerics.ncells == config[table]["ncells"], tstar)
            @test all(e -> e.numerics.nonlinear_tolerance == config[table]["nonlinear_tolerance"], tstar)
            @test all(e -> e.css.confirm_nonlinear_tolerance == config["css"]["confirm_nonlinear_tolerance"], tstar)
            targets = filter(
                e -> e.input == "nominal" ||
                    (e.sign == 1 && e.size == larger && (e.input in ("t_ads", "P_I") || (e.input == "P_H" && e.basis == "molar"))),
                tstar,
            )
            @test length(targets) == 4
            @test length(floors) == 4
            for target in targets
                @testset "floor of $(target.input) $(target.basis)" begin
                    matches = filter(e -> (e.input, e.basis, e.size, e.sign) == (target.input, target.basis, target.size, target.sign), floors)
                    @test length(matches) == 1
                    f = only(matches)
                    @test f.numerics.nonlinear_tolerance == floor_table["nonlinear_tolerance"]
                    @test f.css.confirm_nonlinear_tolerance == floor_table["confirm_nonlinear_tolerance"]
                    @test f.numerics.nonlinear_tolerance != target.numerics.nonlinear_tolerance
                    @test f.css.confirm_nonlinear_tolerance != target.css.confirm_nonlinear_tolerance
                    @test f.css.tol == target.css.tol
                    # Field by field: the floor solve with its two tolerances put back is the T* solve.
                    restored = merge(
                        f, (;
                            floor = false,
                            numerics = merge(f.numerics, (; nonlinear_tolerance = target.numerics.nonlinear_tolerance)),
                            css = merge(f.css, (; confirm_nonlinear_tolerance = target.css.confirm_nonlinear_tolerance)),
                        ),
                    )
                    @test isequal(restored, target)
                end
            end
        end
    end
end

@testset "IA10: the smoke config runs end to end: provenance, every iter<k> output, one finite row per solve with the composed departures and realised inputs, nothing in the repository [plan Sec. 6.2 A; smoke conventions; OM9 (a) precedent]" begin
    config = ia_smoke_config()
    snapshot = ia_snapshot()
    F = snapshot.factor
    launch = TOML.parsefile(IA_LAUNCH)
    retune = TOML.parsefile(IA_RETUNE_SMOKE)
    @testset "the smoke config" begin
        @test config["case"]["parameter_set"] == launch["case"]["parameter_set"] && config["case"]["P_L"] == launch["case"]["P_L"]
        @test config["departures"]["operating"]["t_ads"] === F
        for key in ("ncells", "max_dt", "first_dt")
            @test config["numerics"][key] == retune["numerics"][key]
        end
        @test config["controller"]["ncells"] < config["numerics"]["ncells"]
        @test config["numerics"]["nonlinear_tolerance"] != config["floor"]["nonlinear_tolerance"]
        @test config["css"]["confirm_nonlinear_tolerance"] != config["floor"]["confirm_nonlinear_tolerance"]
        @test Set((t["name"], get(t, "basis", "")) for t in config["inputs"]) ==
            Set([("t_ads", ""), ("P_I", ""), ("P_H", "fixed_v"), ("P_H", "molar")])
        @test all(haskey(config["criteria"], key) for key in ("sizes", "s_star", "f_star"))
    end
    smoke = ia_smoke_run()
    settings = ia_call(:steady_settings, TOML.parsefile(smoke.config))
    solves = ia_call(:solve_list, settings)
    p_row = ia_row_parameters(config)
    o_row = p_row.operating
    directory = smoke.directory
    @test realpath(dirname(directory)) == realpath(smoke.root)
    @test read(joinpath(directory, "config.toml")) == read(smoke.config)
    provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
    @test all(haskey(provenance, key) for key in ("commit", "manifest_sha256", "end_time"))
    @test provenance["seed"] == config["seed"]
    @test isfile(joinpath(directory, "mismatch.toml")) && isfile(joinpath(directory, "sensitivities.csv"))
    @testset "iter$(k) outputs" for k in eachindex(solves)
        @test all(isfile(joinpath(directory, "iter$(k)_$file")) for file in (IA_NEWTON_FILES..., "timing.csv"))
    end
    @testset "$file: finite numbers" for file in filter(endswith(".csv"), readdir(directory))
        fields = reduce(vcat, ia_table(joinpath(directory, file)).rows; init = String[])
        numbers = filter(!isnothing, tryparse.(Float64, fields))
        @test !isempty(numbers) && all(isfinite, numbers)
    end
    rows = ia_records(joinpath(directory, "sensitivities.csv"))
    @test length(rows) == length(solves)
    @test [row["solve"] for row in rows] == string.(eachindex(solves))
    nominal_of = (row::AbstractDict) -> only(r for r in rows if r["input"] == "nominal" && r["column"] == row["column"] && r["floor"] == row["floor"])
    for (k, (row, solve)) in enumerate(zip(rows, solves))
        @testset "row $k: $(solve.input) $(solve.basis) s = $(solve.s) $(solve.column)$(solve.floor ? " floor" : "")" begin
            @test (row["input"], row["basis"], row["column"], row["floor"]) == (solve.input, solve.basis, solve.column, string(solve.floor))
            @test ia_number(row["size"]) == solve.size && parse(Int, row["sign"]) == solve.sign
            s = ia_number(row["s"])
            @test s == solve.s
            # The applied departures and the realised inputs (IA1 (a)'s closed form).
            if solve.input == "t_ads"
                @test ia_number(row["t_ads_factor"]) == F * (1 + s)
                # Four roundings of at most eps/2 each, as in IA1 (a).
                @test ia_number(row["t_ads_s"]) ≈ (snapshot.spec_value * F) * (1 + s) rtol = 3 * eps(Float64)
            else
                @test ia_number(row["t_ads_factor"]) === F
                @test ia_number(row["t_ads_s"]) == o_row.t_ads * F
            end
            if solve.input in ("P_I", "P_H")
                @test ia_number(row["input_factor"]) == 1 + s
            end
            @test ia_number(row["P_I_Pa"]) == (solve.input == "P_I" ? o_row.P_I * (1 + s) : o_row.P_I)
            @test ia_number(row["P_H_Pa"]) == (solve.input == "P_H" ? o_row.P_H * (1 + s) : o_row.P_H)
            @test ia_number(row["P_L_Pa"]) == o_row.P_L
            if solve.basis == "molar"
                P_H = ia_number(row["P_H_Pa"])
                @test ia_number(row["flow_factor"]) == o_row.P_H / P_H
                @test ia_number(row["v_feed_prime_m_s"]) == o_row.v_feed * (o_row.P_H / P_H)
                @test isfinite(ia_number(row["feed_ratio"]))
            else
                @test tryparse(Float64, row["flow_factor"]) === nothing
                @test tryparse(Float64, row["v_feed_prime_m_s"]) === nothing
            end
            @test row["productivity_basis"] == "M5 (a)"
            # Each difference is taken against the nominal of the same column and tolerance.
            if solve.input != "nominal"
                nominal = nominal_of(row)
                u_nom = ia_number(nominal[Dict("t_ads" => "t_ads_s", "P_I" => "P_I_Pa", "P_H" => "P_H_Pa")[solve.input]])
                for m in IA_METRICS
                    @test row["$(m)_nominal"] == nominal[m]
                    S = (ia_number(row[m]) - ia_number(nominal[m])) / s
                    @test ia_number(row["S_$m"]) == S
                    @test ia_number(row["S_per_unit_$m"]) == S / u_nom
                end
            end
        end
    end
    @test smoke.before == smoke.after
end
