# Item 7b report and item 4 energy range, experiments/plant_reference_report.jl
# (docs/plans/mpc-official-runs.md, Sec. 6.4 with its amendments of 2026-12-23, 2026-12-28,
# 2026-12-31 and 2027-01-01; test list docs/plans/mpc-official-runs-tests.md, items 7b and 4,
# rows RF5 (a)-(f), RF6 (a)-(c), RF7, ER1 (a)-(e), ER2 (a)-(e), ER4 (a)-(d), ER5, EC4, EC5;
# ER3 is superseded by EC5, decision 11; RF8 is the pre-merge check of
# tools/iso_purity_report_rerun.jl, outside the tiers). The runs are fabricated by
# test/plant_reference_report_helpers.jl under mktempdir(), with the tracked inputs in a
# throwaway repository. Every expected value is fixed by the construction, by a closed form,
# or read from a tracked file, never by running the code under test. Nothing reads results/
# and nothing in the repository changes.
#
# Interfaces these tests fix, where the plan names none:
# - `report_settings(config) -> NamedTuple`: the checked config, [inputs] `check`,
#   `nominal_point`, `closed_loop_design`, `reference_design` (the 7b tool input, whose [cell]
#   holds the resolutions and the target), `snapshot` ([pg_bar]), `feed_design`,
#   `january_design` and `plant`.
# - `january_new_plants(january, feed_design, january_design) -> Vector`: the January
#   design's `[[new_plants]]`, refused unless its `launch_design` is `feed_design` (paths);
#   `plant_factors(design, new_plants, plant) -> Vector{Pair{String, Float64}}`.
# - `read_plant_cell(directory) -> NamedTuple`: `run_id`, `summary` (target1.toml),
#   `evaluations` (the 7a fields and `E_T` (J kg⁻¹), `wall` (s), `frozen`), `config`.
# - `relation_axes(design) -> (; y_axis, f_axis)`, the axes of RF1 (a) from the design's [feed].
# - `nominal_level(P_levels, P_I) -> Int`; `energy_range(E_T, nominal) -> Real`;
#   `node_energy(lines, nominal, reach) -> NamedTuple` (`status`, `R_E`, `E_T_nom`,
#   `n_curve`, `n_infeasible`, `n_stopped`, `n_lower_end`, `points` (`level`, `status`,
#   `on_curve`, `E_T`, `E_T_step`), `step_max`), `reach` one of "reachable",
#   "unreachable", "no_point" (the 7a rules' outcome at the node);
#   `max_energy_range(R_E, nodes) -> Union{Nothing, NamedTuple}` (`R_E`, `node`);
#   `resolution_check(R_E, b_rel, step_max, E_T_nom) -> (; threshold, resolved)`;
#   `pg_bar_record(snapshot, numerics) -> NamedTuple` (`b_rel`, `nothing` for an empty bar,
#   and the [pg_bar] fields).
# - `main(config_path; root = results_root(), inputs_root = root, repository)`.
using CO2CaptureAdsorptionModels
using SHA: sha256
using Test
using TOML

@isdefined(shared_sandbox) || include("sandbox.jl")
@isdefined(prr_fixture) || include("plant_reference_report_helpers.jl")

if !@isdefined(PRR_REFERENCE_HEADER)
    const PRR_REFERENCE_HEADER = [
        "node", "plant", "load", "y_feed", "flow_factor", "dt_resolution_s", "Re_star", "P_I_level_star", "t_ads_star_s",
        "Re_best", "P_I_level_best", "t_ads_best_s", "level_limit", "E_T_step_max_abs_J_per_kg",
    ]
    const PRR_ENERGY_RANGE_HEADER = [
        "node", "y_feed", "flow_factor", "dt_resolution_s", "status", "R_E", "E_T_nominal_J_per_kg", "E_T_min_J_per_kg",
        "E_T_max_J_per_kg", "n_curve", "n_infeasible", "n_stopped", "n_lower_end", "E_T_step_max_abs_J_per_kg",
        "resolution_threshold", "resolution", "C_d", "eta_P_max_Pa",
    ]
    const PRR_TIMING_HEADER = [
        "class", "dt_resolution_s", "members", "evaluations", "load_build_mean_s", "load_build_max_s", "wall_mean_s",
        "wall_max_s", "total_mean_s", "total_max_s",
    ]
    const PRR_MEMBER_TIMING_HEADER = ["node", "P_I_level", "run_id", "dt_resolution_s", "evaluations", "load_build_s", "wall_s", "total_s"]
end

"""
    prr(name::Symbol, args::Any...) -> Any

Call the function `name` of experiments/plant_reference_report.jl, included in a sandbox module.
"""
prr(name::Symbol, args::Any...) = Base.invokelatest(sandbox_global(shared_sandbox(PRR_SCRIPT), name), args...)

"""
    prr_throws_with(f::Function, text::AbstractString) -> Bool

Whether `f()` throws an `ArgumentError` whose message contains `text`.
"""
function prr_throws_with(f::Function, text::AbstractString)
    try
        f()
    catch error
        error isa ArgumentError || rethrow()
        occursin(text, error.msg) && return true
        @info "ArgumentError without the expected text" text error.msg
        return false
    end
    return false
end

"""
    prr_git_status() -> String

`git status --porcelain` of the package's repository.
"""
prr_git_status() = read(`git -C $PRR_ROOT status --porcelain`, String)

"""
    prr_expected_reference(kind::Symbol) -> Dict{String, NamedTuple}

The constructed reference row per node label of fixture `kind`: R*(d) with its level and
t_ads (s) under the 7a rules, Re_best with its level and t_ads, and level_limit. From the
helper's construction: the preferred level's point at t* (the tie node: level 2, inside
level 1's resolution and at the nominal P_I; its Re_best level 1's); the unreachable node:
level 2's upper end (Pu 0.8999), no Re_best; the node without a point: all empty.
"""
function prr_expected_reference(kind::Symbol)
    expected = Dict{String, NamedTuple}()
    nodes = kind === :nominal ? sort!(collect(keys(PRR_NOMINAL_NODES))) : [(n + 1, n + 1) for n in 1:6]
    for node in nodes
        spec = kind === :nominal ? PRR_NOMINAL_NODES[node] : PRR_DRAW_NODES[node[1] - 1]
        label = "y$(node[1])_f$(node[2])"
        if all(==("infeasible_in_bounds"), spec.statuses)
            expected[label] = (; Re = 0.7 - 2.0^-6, level = 2, t_ads = PRR_T_BOX[2], Re_best = nothing, level_best = nothing, t_best = nothing, limit = "unreachable")
            continue
        elseif all(==("stopped_M1"), spec.statuses)
            expected[label] = (; Re = nothing, level = nothing, t_ads = nothing, Re_best = nothing, level_best = nothing, t_best = nothing, limit = "no_point")
            continue
        end
        tie = prr_tie_node(kind, node)
        level = tie ? 2 : spec.preferred
        best = tie ? 1 : level
        Re = prr_re(kind, node, spec, level)
        above = level == 3 ? nothing : spec.statuses[level + 1]
        limit = above === nothing ? "top_level" : above == "infeasible_in_bounds" ? "box_ceiling" : "interior"
        expected[label] = (; Re, level, t_ads = PRR_T_STAR, Re_best = prr_re(kind, node, spec, best), level_best = best, t_best = PRR_T_STAR, limit)
    end
    return expected
end

"""
    prr_number(field::AbstractString) -> Union{Nothing, Float64}

A CSV field as a number, `nothing` when empty.
"""
prr_number(field::AbstractString) = isempty(field) ? nothing : parse(Float64, field)

"""
    prr_curve_levels(node::Tuple{Integer, Integer}) -> Vector{Int}

The levels of a nominal fixture node on the iso-purity curve: those whose status is `found`.
"""
prr_curve_levels(node::Tuple{Integer, Integer}) = [k for k in 1:3 if PRR_NOMINAL_NODES[node].statuses[k] == "found"]

"""
    prr_E_const(node::Tuple{Integer, Integer}, k::Integer) -> Float64

The constructed E_T (J kg⁻¹) of level `k`'s point at nominal fixture node `node`.
"""
prr_E_const(node::Tuple{Integer, Integer}, k::Integer) = PRR_E_NOM + PRR_E_UNIT * PRR_NOMINAL_NODES[node].offsets[k]

"""
    prr_closed_C_d(E_pai::AbstractDict, E_const::AbstractDict, nominal::Integer) -> Float64

The closed form of EC3 over the points of `E_pai` and `E_const` (J kg⁻¹, by P_I level; the
same levels), the nominal point at level `nominal`: max over k of
|E_pai(k)/E_pai(nom) - E_const(k)/E_const(nom)|.
"""
function prr_closed_C_d(E_pai::AbstractDict, E_const::AbstractDict, nominal::Integer)
    sort!(collect(keys(E_pai))) == sort!(collect(keys(E_const))) || error("E_pai and E_const at different levels")
    return maximum(abs(E_pai[k] / E_pai[nominal] - E_const[k] / E_const[nominal]) for k in keys(E_pai))
end

"""
    prr_C_d(node::Tuple{Integer, Integer}, levels::AbstractVector{<:Integer}, nominal::Integer; eta::Function = prr_eta_table1) -> Float64

C(d) of the construction at nominal fixture node `node` over the points of `levels`, the
nominal point at level `nominal`: `prr_closed_C_d` with E_T_Pai from the test's own closed
form (`prr_pai_E_T` with the efficiency `eta`) and the constructed E_T.
"""
function prr_C_d(node::Tuple{Integer, Integer}, levels::AbstractVector{<:Integer}, nominal::Integer; eta::Function = prr_eta_table1)
    c = Dict(k => prr_E_const(node, k) for k in levels)
    p = Dict(k => prr_pai_E_T(prr_series(node, k, c[k]); eta) for k in levels)
    return prr_closed_C_d(p, c, nominal)
end

# The nodes that enter max_d R_E in the nominal fixture (status defined), in label order.
const PRR_DEFINED = [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (3, 3)]

@testset "RF5 (b) one-target cells: accepted by the 7b reader, refused by the 7a read_cell [mpc-official-runs tests RF5 (b)]" begin
    mktempdir() do directory
        paths = prr_fixture(directory)
        run = paths.directory[(1, 1, 1)]
        @test !isfile(joinpath(run, "target2.toml"))
        cell = prr(:read_plant_cell, run)
        @test cell.run_id == prr_run_id(1, 1, 1)
        @test cell.summary["status"] == "found" && cell.summary["target_index"] == 1
        @test length(cell.evaluations) == 5
        # The 7a reader still requires the second target (IP8 unchanged).
        read_cell = sandbox_global(shared_sandbox(joinpath(PRR_ROOT, "experiments", "iso_purity_report.jl")), :read_cell)
        @test prr_throws_with(() -> Base.invokelatest(read_cell, run), "no target2.toml")
    end
end

@testset "RF5 (c) E_T_J_per_kg and wall_s of evaluations.csv read and finite [mpc-official-runs tests RF5 (c)]" begin
    mktempdir() do directory
        paths = prr_fixture(directory)
        run = paths.directory[(1, 2, 2)]
        line = prr_line(:nominal, (1, 2), 2, PRR_DT_OTHER)
        cell = prr(:read_plant_cell, run)
        @test [e.E_T for e in cell.evaluations] == [x[4] for x in line.evaluations]
        @test [e.wall for e in cell.evaluations] == [prr_wall(1, 2, 2, n) for n in eachindex(line.evaluations)]
        @test all(e -> e.frozen === false, cell.evaluations)
        path = joinpath(run, "evaluations.csv")
        original = read(path, String)
        lines = split(original, '\n')
        spoil = (column::AbstractString, value::AbstractString, row::Integer) -> begin
            header = split(lines[1], ',')
            fields = split(lines[row + 1], ',')
            fields[findfirst(==(column), header)] = value
            write(path, join([lines[1:row]; join(fields, ','); lines[(row + 2):end]], '\n'))
        end
        for (column, value) in (("E_T_J_per_kg", "NaN"), ("E_T_J_per_kg", ""), ("wall_s", "Inf"), ("wall_s", "x"))
            spoil(column, value, 2)
            @test prr_throws_with(() -> prr(:read_plant_cell, run), column)
            @test prr_throws_with(() -> prr(:read_plant_cell, run), prr_run_id(1, 2, 2))
            @test prr_throws_with(() -> prr(:read_plant_cell, run), "evaluation 2")
            write(path, original)
        end
        # A missing column, named with the run.
        header = split(lines[1], ',')
        drop = findfirst(==("wall_s"), header)
        write(path, join([join(deleteat!(split(l, ','), drop), ',') for l in lines if !isempty(l)] .* "\n"))
        @test prr_throws_with(() -> prr(:read_plant_cell, run), "wall_s")
        @test prr_throws_with(() -> prr(:read_plant_cell, run), prr_run_id(1, 2, 2))
    end
end

@testset "RF5 (a) resolution and numerics pattern, one target, missing or duplicate cells [mpc-official-runs tests RF5 (a)]" begin
    before = prr_git_status()
    # (name, fixture kind, spoil of the valid fixture, texts the refusal's message must hold);
    # on the draw's on-relation set the design node is the load 1.0 node, (7, 7).
    design_run = (paths::NamedTuple) -> paths.directory[(3, 3, 2)]
    other_run = (paths::NamedTuple) -> paths.directory[(1, 2, 3)]
    set_dt = (run::AbstractString, dt::Real) -> begin
        prr_edit_toml(s -> (s["dt_resolution_s"] = dt), joinpath(run, "target1.toml"))
        prr_edit_toml(c -> (c["cell"]["dt_resolution"] = dt), joinpath(run, "config.toml"))
    end
    refusals = [
        ("0.5 s at the design node", :nominal, (p::NamedTuple) -> set_dt(design_run(p), PRR_DT_OTHER), [prr_run_id(3, 3, 2), "$(PRR_DT_OTHER) s"]),
        ("0.25 s elsewhere", :nominal, (p::NamedTuple) -> set_dt(other_run(p), PRR_DT_DESIGN), [prr_run_id(1, 2, 3), "$(PRR_DT_DESIGN) s"]),
        (
            "other [numerics]", :nominal, (p::NamedTuple) -> prr_edit_toml(c -> (c["numerics"]["ncells"] = 50), joinpath(other_run(p), "config.toml")),
            [prr_run_id(1, 2, 3), "[numerics]"],
        ),
        (
            "other [css]", :nominal, (p::NamedTuple) -> prr_edit_toml(c -> (c["css"]["confirm_cycles"] = 6), joinpath(other_run(p), "config.toml")),
            [prr_run_id(1, 2, 3), "[css]"],
        ),
        (
            "a second target (target2.toml)", :nominal, (p::NamedTuple) -> cp(joinpath(other_run(p), "target1.toml"), joinpath(other_run(p), "target2.toml")),
            [prr_run_id(1, 2, 3), "second target"],
        ),
        (
            "a second target ([cell] second_target_purity)", :nominal,
            (p::NamedTuple) -> prr_edit_toml(c -> (c["cell"]["second_target_purity"] = 0.8998), joinpath(other_run(p), "config.toml")),
            [prr_run_id(1, 2, 3), "second target"],
        ),
        ("a missing cell", :nominal, (p::NamedTuple) -> prr_edit_batch(m -> deleteat!(m, 2), p.root), ["26 cells", "3 y_feed x 3 flow_factor x 3 P_I"]),
        ("a duplicate cell", :nominal, (p::NamedTuple) -> prr_edit_batch(m -> (m[2]["config"] = m[1]["config"]), p.root), ["cell_y1_f1_p1", "twice"]),
        (
            "draw: 0.5 s at the design node (load 1.0)", :draw, (p::NamedTuple) -> set_dt(p.directory[(7, 7, 2)], PRR_DT_OTHER),
            [prr_run_id(7, 7, 2), "$(PRR_DT_OTHER) s", "y7_f7"],
        ),
        (
            "draw: 0.25 s at another on-relation node", :draw, (p::NamedTuple) -> set_dt(p.directory[(4, 4, 1)], PRR_DT_DESIGN),
            [prr_run_id(4, 4, 1), "$(PRR_DT_DESIGN) s", "y4_f4"],
        ),
    ]
    for (name, kind, spoil, texts) in refusals
        mktempdir() do directory
            paths = prr_fixture(directory; kind)
            spoil(paths)
            message = prr_refusal(paths)
            @testset "$name" begin
                for text in texts
                    @test occursin(text, message)
                end
                @test isempty(prr_report_runs(paths.root))
            end
        end
    end
    @test prr_git_status() == before
end

@testset "RF5 (d) provenance and batch kinds [mpc-official-runs tests RF5 (d); RD13]" begin
    mktempdir() do directory
        paths = prr_fixture(directory)
        prr_edit_batch(m -> (m[4]["dirty"] = true), paths.root)
        prr_edit_toml(p -> (p["dirty"] = true), joinpath(paths.directory[(1, 2, 1)], "provenance.toml"))
        message = prr_refusal(paths)
        @test occursin(prr_run_id(1, 2, 1), message) && occursin("dirty = true", message)
        # The shared run check names the plant reference, not the 7a map (approved 2027-01-02, decision 12 of items 7b and 4).
        @test occursin("the plant reference needs runs from a clean tree", message) && !occursin("the map", message)
    end
    mktempdir() do directory
        paths = prr_fixture(directory)
        prr_edit_batch(m -> (m[3]["on_origin_main"] = false), paths.root)
        prr_edit_toml(p -> (p["on_origin_main"] = false), joinpath(paths.directory[(1, 1, 3)], "provenance.toml"))
        message = prr_refusal(paths)
        @test occursin(prr_run_id(1, 1, 3), message) && occursin("on_origin_main = false", message)
        @test occursin("the plant reference needs runs from a commit on origin/main", message) && !occursin("the map", message)
    end
    mktempdir() do directory
        paths = prr_fixture(directory)
        # The first absent run's provenance is also spoiled: every absence is named first.
        for k in 1:2
            rm(paths.directory[(3, 1, k)]; recursive = true)
        end
        prr_edit_toml(p -> (p["dirty"] = true), joinpath(paths.directory[(1, 1, 1)], "provenance.toml"))
        message = prr_refusal(paths)
        @test occursin("cell_y3_f1_p1-r1 ($(prr_run_id(3, 1, 1))); cell_y3_f1_p2-r1 ($(prr_run_id(3, 1, 2)))", message)
        @test !occursin("dirty", message)
    end
    # Both batch kinds go through load_batch: an array check (RF6 (a)) and a launcher batch.
    mktempdir() do directory
        paths = prr_fixture(directory; launcher = true)
        run_dir = prr_main(paths)
        @test isfile(joinpath(run_dir, "reference.csv"))
        @test TOML.parsefile(joinpath(paths.root, PRR_CHECK, "batch.toml"))["members"][1]["exitcode"] == 0
    end
end

@testset "RF5 (e) a draw's on-relation set, the plant and the feed design [mpc-official-runs tests RF5 (e); RD5; RF1 (f), (g)]" begin
    before = prr_git_status()
    # Config entries: refused before a run directory exists, naming the entry.
    smoke = TOML.parsefile(PRR_SMOKE)
    for entry in ("plant", "feed_design", "january_design")
        config = deepcopy(smoke)
        delete!(config["inputs"], entry)
        @test prr_throws_with(() -> prr(:report_settings, config), entry)
    end
    # The axes of a draw's set are RF1 (a)'s, rebuilt from the feed design's [feed]; on the
    # launch design, design_node given them returns the load 1.0 node, (7, 7).
    launch = TOML.parsefile(joinpath(PRR_ROOT, "tools", "mpc_training_design_launch.toml"))
    axes_ = prr(:relation_axes, launch)
    @test axes_ == prr_rebuilt_axes(launch)
    nominal = prr(:nominal_decision, TOML.parsefile(joinpath(PRR_ROOT, "tools", "mpc_nominal_point.toml")), PRR_CASE)
    @test prr(:design_node, axes_, nominal) == (7, 7)
    @test launch["feed"]["load_table"][end] == 1.0
    @test (axes_.y_axis[7], axes_.f_axis[7]) == (launch["feed"]["y_table"][end], launch["feed"]["flow_table"][end])

    # (spoil, plant, texts) on the draw fixture unless stated.
    swap_off_relation = (p::NamedTuple) -> begin
        # Member (3, 3, 1) rewritten as the off-relation node (3, 4): stem, feed and summary.
        axes_ = prr_rebuilt_axes(p.design)
        run = p.directory[(3, 3, 1)]
        prr_edit_toml(s -> (s["flow_factor"] = axes_.f_axis[4]), joinpath(run, "target1.toml"))
        prr_edit_toml(c -> (c["feed_node"]["flow_factor"] = axes_.f_axis[4]), joinpath(run, "config.toml"))
        prr_edit_batch(p.root) do members
            m = only(filter(m -> endswith(m["config"], "cell_y3_f3_p1.toml"), members))
            m["config"] = replace(m["config"], "cell_y3_f3_p1" => "cell_y3_f4_p1")
        end
    end
    other_factors = (p::NamedTuple) -> begin
        b = prr_draw_factors(p.design, p.january, "drawB")
        prr_edit_toml(joinpath(p.directory[(4, 4, 2)], "config.toml")) do c
            for (field, factor) in b
                group, name, component = split(field, '.')
                c["departures"][group][name][component] = factor
            end
        end
    end
    cases = [
        ("off-relation node", :draw, "drawA", swap_off_relation, ["off the relation", "y3_f4"]),
        ("missing (node, level)", :draw, "drawA", (p::NamedTuple) -> prr_edit_batch(m -> deleteat!(m, 5), p.root), ["missing", "y3_f3", "level 2"]),
        (
            "duplicate (node, level)", :draw, "drawA", (p::NamedTuple) -> prr_edit_batch(m -> (m[5]["config"] = m[4]["config"]), p.root),
            ["cell_y3_f3_p1", "twice"],
        ),
        ("mixed plants", :draw, "drawA", other_factors, [prr_run_id(4, 4, 2), "isotherm.b_0.CO2"]),
        # One ulp off in each field in turn, so a check of only some fields fails.
        [
            (
                "a factor one ulp off the plant's ($field)", :draw, "drawA",
                (p::NamedTuple) -> prr_edit_toml(joinpath(p.directory[(5, 5, 3)], "config.toml")) do c
                    group, name, component = split(field, '.')
                    c["departures"][group][name][component] = nextfloat(Dict(p.factors)[field])
                end, [prr_run_id(5, 5, 3), field],
            ) for field in first.(prr_draw_factors(prr_feed_design(:draw), prr_january_design(PRR_LAUNCH_PATH), "drawA"))
        ]...,
        ("a nominal set given a draw's plant", :nominal, "drawA", (p::NamedTuple) -> nothing, [prr_run_id(1, 1, 1), "isotherm.b_0.CO2"]),
        ("a draw set given plant nominal", :draw, "nominal", (p::NamedTuple) -> nothing, ["18 cells", "6 y_feed x 6 flow_factor x 3 P_I"]),
        (
            "an operating.t_ads departure", :draw, "drawA",
            (p::NamedTuple) -> prr_edit_toml(c -> (c["departures"]["operating"]["t_ads"] = 0.875), joinpath(p.directory[(6, 6, 3)], "config.toml")),
            [prr_run_id(6, 6, 3), "operating.t_ads"],
        ),
        (
            "an isotherm departure on the nominal plant", :nominal, "nominal",
            (p::NamedTuple) -> prr_edit_toml(c -> (c["departures"]["isotherm"] = Dict("b_0" => Dict("CO2" => 1.0))), joinpath(p.directory[(2, 3, 1)], "config.toml")),
            [prr_run_id(2, 3, 1), "isotherm.b_0.CO2"],
        ),
        (
            "a plant in neither the feed design's [[plants]] nor the January design's [[new_plants]]", :draw, "drawC", (p::NamedTuple) -> nothing,
            ["\"drawC\"", "[[plants]]", "[[new_plants]]", "\"drawA\"", "\"drawB\"", "\"$(PRR_NEW_PLANT)\""],
        ),
    ]
    for (name, kind, plant, spoil, texts) in cases
        mktempdir() do directory
            paths = prr_fixture(directory; kind, plant)
            spoil(paths)
            message = prr_refusal(paths)
            @testset "$name" begin
                for text in texts
                    @test occursin(text, message)
                end
                @test isempty(prr_report_runs(paths.root))
            end
        end
    end
    # A January design whose launch_design is not the feed design: refused, naming both paths
    # (as RF1 (i)), before a run directory exists.
    # Checked for every plant, not only one of [[new_plants]].
    for (kind, plant) in ((:nominal, "nominal"), (:draw, "drawA"), (:draw, PRR_NEW_PLANT))
        mktempdir() do directory
            paths = prr_fixture(directory; kind, plant, launch_design = "tools/other_launch_design.toml")
            message = prr_refusal(paths)
            @testset "a January design whose launch_design is not the feed design (plant $plant)" begin
                for text in ("\"tools/other_launch_design.toml\"", "\"$(PRR_LAUNCH_PATH)\"", "\"$(PRR_JANUARY_PATH)\"", "launch_design")
                    @test occursin(text, message)
                end
                @test isempty(prr_report_runs(paths.root))
            end
        end
    end
    # A January design without launch_design or without [[new_plants]]: refused, naming it.
    @testset "a January design without $key" for key in ("launch_design", "new_plants")
        january = prr_january_design(PRR_LAUNCH_PATH)
        delete!(january, key)
        @test prr_throws_with(() -> prr(:january_new_plants, january, PRR_LAUNCH_PATH, PRR_JANUARY_PATH), "\"$(PRR_JANUARY_PATH)\"")
    end
    @test prr_git_status() == before
end

@testset "RF5 (e) amended 2027-01-02: a January design's new draw is accepted, its factors from january_plant_factors [mpc-official-runs tests RF5 (e); RF1 (g), (i)]" begin
    before = prr_git_status()
    mktempdir() do directory
        paths = prr_fixture(directory; kind = :draw, plant = PRR_NEW_PLANT)
        # The draw is in the January design's [[new_plants]] only, like mild5 and severe5.
        @test !(PRR_NEW_PLANT in [p["name"] for p in paths.design["plants"]])
        @test PRR_NEW_PLANT in [p["name"] for p in paths.january["new_plants"]]
        expected = prr_draw_factors(paths.design, paths.january, PRR_NEW_PLANT)
        # Not drawA's factors, so the acceptance is not that of another draw's members.
        @test [f.second for f in expected] != [f.second for f in prr_draw_factors(paths.design, paths.january, "drawA")]
        new_plants = prr(:january_new_plants, paths.january, PRR_LAUNCH_PATH, PRR_JANUARY_PATH)
        factors = prr(:plant_factors, paths.design, new_plants, PRR_NEW_PLANT)
        @test length(factors) == length(expected) == length(PRR_MISMATCH_FIELDS)
        @test all(((a, b),) -> a.first === b.first && a.second === b.second, zip(factors, expected))
        run_dir = prr_main(paths)
        rows = prr_csv(joinpath(run_dir, "reference.csv"))
        @test length(rows) == 6 && all(r -> r["plant"] == PRR_NEW_PLANT, rows)
        @test prr_throws_with(() -> prr(:plant_factors, paths.design, new_plants, "drawC"), "drawC")
    end
    # drawA's members given the plant drawJ: refused by the factor check, naming the run.
    mktempdir() do directory
        paths = prr_fixture(directory; kind = :draw, plant = PRR_NEW_PLANT, written = "drawA")
        message = prr_refusal(paths)
        @test occursin("isotherm departure", message) && occursin(prr_run_id(2, 2, 1), message)
        @test isempty(prr_report_runs(paths.root))
    end
    # The committed designs: the report's factors of mild5 and severe5 are january_plant_factors
    # of the launch design and the January design's [[new_plants]], bitwise.
    launch = TOML.parsefile(joinpath(PRR_ROOT, PRR_LAUNCH_PATH))
    january = TOML.parsefile(joinpath(PRR_ROOT, PRR_JANUARY_PATH))
    @test january["launch_design"] == PRR_LAUNCH_PATH
    new_plants = prr(:january_new_plants, january, PRR_LAUNCH_PATH, PRR_JANUARY_PATH)
    for plant in ("mild5", "severe5")
        @test !(plant in [p["name"] for p in launch["plants"]])
        expected = prr_draw_factors(launch, january, plant)
        factors = prr(:plant_factors, launch, new_plants, plant)
        @test length(factors) == length(expected) == length(launch["mismatch"]["fields"])
        @test all(((a, b),) -> a.first === b.first && a.second === b.second, zip(factors, expected))
        # The factors the January closed-loop runs used (their run list), as RF1 (g) checks.
        run_list = TOML.parsefile(joinpath(PRR_ROOT, "experiments", "configs", "closed_loop", "january", "run_list.toml"))
        departures = only(filter(p -> p["name"] == plant, run_list["plants"]))["departures"]
        @test Dict(factors) == departures
    end
    @test prr_git_status() == before
end

@testset "RF5 (f) plant, factors, feed design, January design and member-set kind in inputs.toml [mpc-official-runs tests RF5 (f), amended 2027-01-02]" begin
    for (kind, plant) in ((:draw, "drawA"), (:nominal, "nominal"), (:draw, PRR_NEW_PLANT))
        mktempdir() do directory
            paths = prr_fixture(directory; kind, plant)
            run_dir = prr_main(paths)
            inputs = TOML.parsefile(joinpath(run_dir, "inputs.toml"))
            @test inputs["plant"] == plant
            @test inputs["feed_design"] == PRR_LAUNCH_PATH
            @test inputs["feed_design_sha256"] == bytes2hex(open(sha256, joinpath(paths.repository, PRR_LAUNCH_PATH)))
            @test inputs["january_design"] == PRR_JANUARY_PATH
            @test inputs["january_design_sha256"] == bytes2hex(open(sha256, joinpath(paths.repository, PRR_JANUARY_PATH)))
            @test inputs["member_set"] == (kind === :nominal ? "grid" : "on_relation")
            recorded = [r["field"] => r["factor"] for r in inputs["isotherm_factors"]]
            if kind === :nominal
                @test isempty(recorded)
            else
                expected = prr_draw_factors(paths.design, paths.january, plant)
                @test length(recorded) == length(expected) == length(PRR_MISMATCH_FIELDS)
                @test all(((a, b),) -> a.first == b.first && a.second === b.second, zip(recorded, expected))
            end
        end
    end
end

@testset "RF6 (a) smoke run on a synthetic 7b check, with item 4's rows [mpc-official-runs tests RF6 (a), ER1-ER5, EC5]" begin
    before = prr_git_status()
    mktempdir() do directory
        paths = prr_fixture(directory)
        run_dir = prr_main(paths)
        @test dirname(run_dir) == abspath(paths.root)
        for name in ("reference.csv", "energy_range.csv", "curve.csv", "criteria.csv", "timing.csv", "member_timing.csv", "inputs.toml", "provenance.toml", "config.toml")
            @test isfile(joinpath(run_dir, name))
        end

        # reference.csv: every node, in (y_feed, flow_factor) order.
        @test split(first(filter(l -> !startswith(l, "#"), readlines(joinpath(run_dir, "reference.csv")))), ',') == PRR_REFERENCE_HEADER
        rows = prr_csv(joinpath(run_dir, "reference.csv"))
        @test [r["node"] for r in rows] == ["y$(i)_f$(j)" for i in 1:3 for j in 1:3]
        expected = prr_expected_reference(:nominal)
        design_text = TOML.parsefile(joinpath(paths.repository, "tools", "mpc_training_design_launch.toml"))
        for r in rows
            e = expected[r["node"]]
            i, j = parse.(Int, match(r"y(\d)_f(\d)", r["node"]).captures)
            @test r["plant"] == "nominal"
            @test parse(Float64, r["y_feed"]) === PRR_Y[i] && parse(Float64, r["flow_factor"]) === PRR_F[j]
            @test parse(Float64, r["dt_resolution_s"]) == ((i, j) == (3, 3) ? PRR_DT_DESIGN : PRR_DT_OTHER)
            # load: the feed design's load at the on-relation (centre) node, empty elsewhere.
            if (i, j) == (2, 2)
                @test parse(Float64, r["load"]) === design_text["feed"]["load_table"][1]
            else
                @test r["load"] == ""
            end
            @test prr_number(r["Re_star"]) == e.Re
            @test (isempty(r["P_I_level_star"]) ? nothing : parse(Int, r["P_I_level_star"])) == e.level
            @test prr_number(r["t_ads_star_s"]) == e.t_ads
            @test prr_number(r["Re_best"]) == e.Re_best
            @test (isempty(r["P_I_level_best"]) ? nothing : parse(Int, r["P_I_level_best"])) == e.level_best
            @test prr_number(r["t_ads_best_s"]) == e.t_best
            @test r["level_limit"] == e.limit
        end
        # The tie node: R*(d) below Re_best, at another P_I level.
        tie = only(filter(r -> r["node"] == "y2_f2", rows))
        @test parse(Float64, tie["Re_star"]) < parse(Float64, tie["Re_best"])
        @test tie["P_I_level_star"] != tie["P_I_level_best"]
        # ER5 beside it: the abs maximum of E_T(found) - E_T(below) over the curve points.
        steps = Dict(r["node"] => prr_number(r["E_T_step_max_abs_J_per_kg"]) for r in rows)
        for i in 1:3, j in 1:3
            levels = prr_curve_levels((i, j))
            @test steps["y$(i)_f$(j)"] == (isempty(levels) ? nothing : maximum(prr_step((i, j), k) for k in levels))
        end

        # energy_range.csv (ER1, ER2, ER4 (a), ER5, EC5).
        @test split(readlines(joinpath(run_dir, "energy_range.csv"))[1], ',') == PRR_ENERGY_RANGE_HEADER
        ranges = Dict(r["node"] => r for r in prr_csv(joinpath(run_dir, "energy_range.csv")))
        @test length(ranges) == 9
        status = Dict(
            "y1_f1" => "defined", "y1_f2" => "defined", "y1_f3" => "defined", "y2_f1" => "defined", "y2_f2" => "defined",
            "y2_f3" => "nominal_not_on_curve", "y3_f1" => "unreachable", "y3_f2" => "no_point", "y3_f3" => "defined",
        )
        R_E = Dict(
            "y1_f1" => 2.0^-5, "y1_f2" => 2.0^-6, "y1_f3" => 3 * 2.0^-6, "y2_f1" => 2.0^-5, "y2_f2" => 2.0^-5, "y3_f3" => 2.0^-4,
        )
        counts = Dict(
            "y1_f2" => (2, 1, 0, 0), "y1_f3" => (2, 0, 1, 0), "y2_f1" => (2, 0, 0, 1), "y2_f3" => (2, 0, 0, 1),
            "y3_f1" => (0, 3, 0, 0), "y3_f2" => (0, 0, 3, 0),
        )
        b_rel = 2.0^10 / PRR_E_NOM
        for (label, r) in ranges
            @test r["status"] == status[label]
            @test prr_number(r["R_E"]) == get(R_E, label, nothing)
            @test (parse(Int, r["n_curve"]), parse(Int, r["n_infeasible"]), parse(Int, r["n_stopped"]), parse(Int, r["n_lower_end"])) ==
                get(counts, label, (3, 0, 0, 0))
            @test prr_number(r["E_T_step_max_abs_J_per_kg"]) == steps[label]
            @test parse(Float64, r["dt_resolution_s"]) == (label == "y3_f3" ? PRR_DT_DESIGN : PRR_DT_OTHER)
            if haskey(R_E, label)
                @test parse(Float64, r["E_T_nominal_J_per_kg"]) == PRR_E_NOM
                threshold = 2 * b_rel + 2 * steps[label] / PRR_E_NOM
                @test parse(Float64, r["resolution_threshold"]) == threshold
                @test r["resolution"] == (R_E[label] > threshold ? "resolved" : "not resolved")
            else
                @test r["resolution"] == "" && r["resolution_threshold"] == ""
            end
        end
        @test ranges["y1_f2"]["resolution"] == "not resolved" && ranges["y3_f3"]["resolution"] == "resolved"

        # curve.csv: per node and level, E_T_step on found points, empty on the lower-end one.
        curve = prr_csv(joinpath(run_dir, "curve.csv"))
        @test length(curve) == 27
        point = (node::AbstractString, level::Integer) -> only(filter(c -> (c["node"], c["P_I_level"]) == (node, string(level)), curve))
        @test point("y2_f1", 3)["status"] == "lower_end_feasible" && point("y2_f1", 3)["on_curve"] == "false"
        @test point("y2_f1", 3)["E_T_step_J_per_kg"] == ""
        @test parse(Float64, point("y1_f2", 1)["E_T_step_J_per_kg"]) == 2.0^13
        @test point("y1_f2", 3)["on_curve"] == "false" && point("y1_f3", 1)["on_curve"] == "false"
        @test point("y1_f1", 1)["run_id"] == prr_run_id(1, 1, 1)

        # criteria.csv: R_E, the resolution check, and the verdict (EC5) in place of ER3.
        criteria = Dict(c["criterion"] => c for c in prr_csv(joinpath(run_dir, "criteria.csv")))
        @test criteria["R_E"]["status"] == "reported"
        @test parse(Float64, criteria["R_E"]["value"]) === 2.0^-4
        detail = criteria["R_E"]["detail"]
        @test occursin("y3_f3", detail)
        @test occursin("nominal_not_on_curve at: y2_f3", detail)
        @test occursin("unreachable at: y3_f1", detail) && occursin("no_point at: y3_f2", detail)
        @test occursin("defined 6", detail) && occursin("nominal_not_on_curve 1", detail)
        @test occursin("unreachable 1", detail) && occursin("no_point 1", detail)
        @test criteria["resolution_check"]["status"] == "reported"
        @test parse(Int, criteria["resolution_check"]["value"]) == 5
        @test occursin("not resolved at: y1_f2", criteria["resolution_check"]["detail"])
        @test endswith(criteria["resolution_check"]["detail"], "left out, no E_T grid step, at: none")

        # EC5: E_T_Pai at each curve point, against the test's own closed form (pai2021
        # Eqs. (S10)-(S13) with the Table 1 eta in BigFloat, the face pressure P_Pa, cycle 0's
        # n_CO2_evac); empty off the curve and at the nodes left out of max_d R_E.
        # rtol = 2^5 eps: <= 4 eps per eta (EC1 (b)), <= 2 eps in the bracket amplified at
        # most 5.6x by r^κ - 1 at r = 2 (blowdown at 5.0e4 Pa), <= 6 eps for the products,
        # the one-signed sum and the divisions.
        rtol_pai = 2.0^5 * eps(Float64)
        E_pai = Dict{String, Dict{Int, Float64}}()
        for c in curve
            i, j = parse.(Int, match(r"y(\d)_f(\d)", c["node"]).captures)
            k = parse(Int, c["P_I_level"])
            if (i, j) in PRR_DEFINED && k in prr_curve_levels((i, j))
                value = parse(Float64, c["E_T_pai_J_per_kg"])
                @test isapprox(value, prr_pai_E_T(prr_series((i, j), k, prr_E_const((i, j), k))); rtol = rtol_pai, atol = 0)
                get!(E_pai, c["node"], Dict{Int, Float64}())[k] = value
            else
                @test c["E_T_pai_J_per_kg"] == ""
            end
        end
        # eta(P) does not cancel in the ratios: with haghpanah2013's constant eta C(d) differs.
        η_const = BigFloat(haghpanah2013_parameters(table6_operating(PRR_P_L)).energy.η)
        @test abs(prr_C_d((1, 3), [2, 3], 2) - prr_C_d((1, 3), [2, 3], 2; eta = (P::Real) -> η_const)) > 2.0^-10
        # C(d): the closed form of EC3 over exactly the curve points, on the E_T_Pai checked
        # above and the constructed E_T; C over exactly the nodes in max_d R_E.
        C_d = Dict(
            "y$(i)_f$(j)" => prr_closed_C_d(E_pai["y$(i)_f$(j)"], Dict(k => prr_E_const((i, j), k) for k in prr_curve_levels((i, j))), 2)
                for (i, j) in PRR_DEFINED
        )
        C_node = argmax(C_d)
        C = C_d[C_node]
        @test C_node == "y1_f3"
        for (label, r) in ranges
            @test prr_number(r["C_d"]) === get(C_d, label, nothing)
        end
        # The construction, on the test's own closed form: y1_f3 sets C; the node left out of
        # max_d R_E, with its lower-end nominal point, and y2_f1 with its lower-end level,
        # would each carry a larger C(d) than C.
        C_own = Dict((i, j) => prr_C_d((i, j), prr_curve_levels((i, j)), 2) for (i, j) in PRR_DEFINED)
        @test argmax(C_own) == (1, 3)
        @test prr_C_d((2, 3), [1, 2, 3], 2) > 2 * C_own[(1, 3)]
        @test prr_C_d((2, 1), [1, 2, 3], 2) > 2 * C_own[(1, 3)]
        verdict = criteria["no_energy_term"]
        @test verdict["status"] == (2.0^-4 <= C ? "pass" : "flag")
        @test verdict["status"] in ("pass", "flag")
        @test parse(Float64, verdict["value"]) === 2.0^-4
        @test parse(Float64, verdict["limit"]) === C
        @test occursin("at node y3_f3", verdict["detail"]) && occursin("C = $C at node $C_node", verdict["detail"])
        # The highest pressure at which eta was evaluated, over the points of C (EC1 (f)):
        # the pressurisations' 5.73e5 Pa, not the 6.0e5 Pa of the left-out node.
        @test occursin("573000.0 Pa", verdict["detail"]) && !occursin("600000.0", verdict["detail"])
        @test parse(Float64, ranges["y1_f1"]["eta_P_max_Pa"]) == 5.73e5
        # The opt-in threshold named in the detail is the efficiency model's P_max (D037).
        @test occursin("opt-in above $(pai2021_efficiency(; above_range = true).P_max) Pa", verdict["detail"])
        @test ranges["y2_f3"]["eta_P_max_Pa"] == ""

        # inputs.toml: the snapshot and the feed design are read from the repository, with
        # their SHA-256 (ER4 (b)); the [pg_bar] values used.
        inputs = TOML.parsefile(joinpath(run_dir, "inputs.toml"))
        files = Dict(f["path"] => f["sha256"] for f in inputs["files"])
        for path in ("tools/plant_reference_inputs.toml", PRR_LAUNCH_PATH, PRR_JANUARY_PATH, "tools/plant_reference_design.toml")
            @test files[path] == bytes2hex(open(sha256, joinpath(paths.repository, path)))
        end
        @test inputs["b_rel"] === b_rel && inputs["pg_bar_report_run"] == "x1_report_synthetic_pg"
    end
    @test prr_git_status() == before
end

@testset "RF6 (b) report config and run directory [mpc-official-runs tests RF6 (b); experiments/README.md]" begin
    before = prr_git_status()
    smoke = TOML.parsefile(PRR_SMOKE)
    @test prr(:report_settings, smoke) isa NamedTuple
    unknown = merge(smoke, Dict("extra" => 1))
    @test prr_throws_with(() -> prr(:report_settings, unknown), "extra")
    unknown_input = deepcopy(smoke)
    unknown_input["inputs"]["extra"] = "x"
    @test prr_throws_with(() -> prr(:report_settings, unknown_input), "extra")
    missing_check = deepcopy(smoke)
    delete!(missing_check["inputs"], "check")
    @test prr_throws_with(() -> prr(:report_settings, missing_check), "check")
    no_seed = delete!(deepcopy(smoke), "seed")
    @test_throws ArgumentError prr(:report_settings, no_seed)
    mktempdir() do directory
        paths = prr_fixture(directory)
        # A refused config leaves no run directory.
        prr_edit_toml(c -> delete!(c["inputs"], "snapshot"), paths.config)
        @test occursin("snapshot", prr_refusal(paths))
        @test isempty(prr_report_runs(paths.root))
        prr_edit_toml(c -> (c["inputs"]["snapshot"] = "tools/plant_reference_inputs.toml"), paths.config)
        run_dir = prr_main(paths)
        @test prr_report_runs(paths.root) == [basename(run_dir)]
        provenance = TOML.parsefile(joinpath(run_dir, "provenance.toml"))
        @test provenance["commit"] == test_git(paths.repository, ["rev-parse", "HEAD"])
        @test provenance["manifest_sha256"] == bytes2hex(open(sha256, joinpath(paths.repository, "Manifest.toml")))
        @test provenance["seed"] == smoke["seed"]
        @test haskey(provenance, "end_time")
        @test read(joinpath(run_dir, "config.toml"), String) == read(paths.config, String)
    end
    @test prr_git_status() == before
end

@testset "RF6 (c) a draw's outputs, the columns the January report reads [mpc-official-runs tests RF6 (c); January plan questions 13, 15]" begin
    mktempdir() do directory
        paths = prr_fixture(directory; kind = :draw)
        run_dir = prr_main(paths)
        rows = prr_csv(joinpath(run_dir, "reference.csv"))
        @test split(first(readlines(joinpath(run_dir, "reference.csv"))), ',') == PRR_REFERENCE_HEADER
        # Six rows in load order, none dropped.
        @test length(rows) == 6
        design = TOML.parsefile(joinpath(paths.repository, "tools", "mpc_training_design_launch.toml"))
        expected = prr_expected_reference(:draw)
        for (n, r) in enumerate(rows)
            @test r["node"] == "y$(n + 1)_f$(n + 1)"
            @test r["plant"] == "drawA"
            @test parse(Float64, r["load"]) === design["feed"]["load_table"][n]
            @test parse(Float64, r["y_feed"]) === design["feed"]["y_table"][n]
            @test parse(Float64, r["flow_factor"]) === design["feed"]["flow_table"][n]
            @test parse(Float64, r["dt_resolution_s"]) == (n == 6 ? PRR_DT_DESIGN : PRR_DT_OTHER)
            e = expected[r["node"]]
            @test prr_number(r["Re_star"]) == e.Re
            @test (isempty(r["P_I_level_star"]) ? nothing : parse(Int, r["P_I_level_star"])) == e.level
            @test prr_number(r["t_ads_star_s"]) == e.t_ads
            @test prr_number(r["Re_best"]) == e.Re_best
            @test (isempty(r["P_I_level_best"]) ? nothing : parse(Int, r["P_I_level_best"])) == e.level_best
            @test prr_number(r["t_ads_best_s"]) == e.t_best
            @test r["level_limit"] == e.limit
        end
        limits = [r["level_limit"] for r in rows]
        @test limits[1] == "unreachable" && limits[2] == "no_point" && limits[3] == "box_ceiling"
        # The unreachable node: R*(d) the highest-Pu point's Re, no Re_best.
        @test parse(Float64, rows[1]["Re_star"]) == 0.7 - 2.0^-6 && rows[1]["Re_best"] == ""
        @test rows[2]["Re_star"] == "" && rows[2]["Re_best"] == ""
        tie = rows[4]
        @test parse(Float64, tie["Re_star"]) < parse(Float64, tie["Re_best"]) && tie["P_I_level_star"] != tie["P_I_level_best"]
        # Item 4 and R3 run on the nominal grid only.
        @test !isfile(joinpath(run_dir, "energy_range.csv")) && !isfile(joinpath(run_dir, "curve.csv"))
        criteria = [c["criterion"] for c in prr_csv(joinpath(run_dir, "criteria.csv"))]
        @test !any(in(("R_E", "resolution_check", "no_energy_term")), criteria)
        @test "M1" in criteria
    end
end

@testset "RF7 timing summary for the January per-draw cost [mpc-official-runs tests RF7; RD10]" begin
    mktempdir() do directory
        paths = prr_fixture(directory)
        run_dir = prr_main(paths)
        members = prr_csv(joinpath(run_dir, "member_timing.csv"))
        @test split(readlines(joinpath(run_dir, "member_timing.csv"))[1], ',') == PRR_MEMBER_TIMING_HEADER
        @test length(members) == 27
        record = Dict{String, NamedTuple}()
        for (i, j, k) in prr_members(:nominal)
            dt = (i, j) == (3, 3) ? PRR_DT_DESIGN : PRR_DT_OTHER
            n = length(prr_line(:nominal, (i, j), k, dt).evaluations)
            load_build = prr_load_build(i, j, k)
            wall = sum(prr_wall(i, j, k, e) for e in 1:n)
            record[prr_run_id(i, j, k)] = (; dt, n, load_build, wall, total = load_build + wall)
        end
        for m in members
            r = record[m["run_id"]]
            @test parse(Float64, m["load_build_s"]) == r.load_build
            @test parse(Float64, m["wall_s"]) == r.wall
            # The member's cost is load_build_s plus the sum of wall_s, not wall_s alone.
            @test parse(Float64, m["total_s"]) == r.total
            @test parse(Int, m["evaluations"]) == r.n
            @test parse(Float64, m["dt_resolution_s"]) == r.dt
        end
        classes = Dict(c["class"] => c for c in prr_csv(joinpath(run_dir, "timing.csv")))
        @test split(readlines(joinpath(run_dir, "timing.csv"))[1], ',') == PRR_TIMING_HEADER
        @test sort!(collect(keys(classes))) == ["design", "other"]
        for (class, dt) in (("design", PRR_DT_DESIGN), ("other", PRR_DT_OTHER))
            rs = [r for r in values(record) if r.dt == dt]
            c = classes[class]
            @test parse(Float64, c["dt_resolution_s"]) == dt
            @test parse(Int, c["members"]) == length(rs) == (class == "design" ? 3 : 24)
            @test parse(Int, c["evaluations"]) == sum(r.n for r in rs)
            for (name, field) in (("load_build", :load_build), ("wall", :wall), ("total", :total))
                values_ = [getfield(r, field) for r in rs]
                @test parse(Float64, c["$(name)_mean_s"]) == sum(values_) / length(values_)
                @test parse(Float64, c["$(name)_max_s"]) == maximum(values_)
            end
        end
    end
end

@testset "ER1 (a) R_E on a synthetic node with all 9 levels found [mpc-official-runs tests ER1 (a); plan line 296]" begin
    offsets = [-1, 1, 2, 0, 0, 0.5, 1, 2, -0.5]
    lines = [prr_unit_line(k, "found", PRR_E_NOM + PRR_E_UNIT * offsets[k]; P_I = 1000.0 * k) for k in 1:9]
    # max - min = 3 * 2^14, E_T at the nominal level (5) 2^20.
    @test maximum(offsets) - minimum(offsets) == 3
    r = prr(:node_energy, lines, 5, "reachable")
    @test r.status == "defined"
    @test r.R_E == 3 * 2.0^-6
    @test r.n_curve == 9 && r.E_T_nom == PRR_E_NOM
    @test prr(:energy_range, [PRR_E_NOM + PRR_E_UNIT * o for o in offsets], 5) == 3 * 2.0^-6
end

@testset "ER1 (b) R_E is invariant under scaling every E_T by 2^3 [mpc-official-runs tests ER1 (b)]" begin
    E = [PRR_E_NOM + PRR_E_UNIT * o for o in (-1, 1, 2, 0, 0, 0.5, 1, 2, -0.5)]
    @test prr(:energy_range, 8 .* E, 5) === prr(:energy_range, E, 5)
    lines = [prr_unit_line(k, "found", E[k]) for k in 1:9]
    scaled = [prr_unit_line(k, "found", 8 * E[k]) for k in 1:9]
    @test prr(:node_energy, scaled, 5, "reachable").R_E === prr(:node_energy, lines, 5, "reachable").R_E
end

@testset "ER1 (c) nominal P_I is the Table 6 row's, level 5 of 9; a grid without it is refused [mpc-official-runs tests ER1 (c); RD4]" begin
    row = table6_operating(PRR_P_L)
    levels = [
        row.P_I * TOML.parsefile(joinpath(PRR_ROOT, "experiments", "configs", "plant_reference", "cell_y7_f7_p$k.toml"))["departures"]["operating"]["P_I"]
            for k in 1:9
    ]
    @test levels[5] === row.P_I
    @test prr(:nominal_level, levels, row.P_I) == 5
    @test prr(:nominal_level, PRR_P, PRR_P_NOM) == 2
    shifted = levels .+ 1.0
    @test prr_throws_with(() -> prr(:nominal_level, shifted, row.P_I), "$(row.P_I) Pa")
end

@testset "ER1 (d) max_d R_E and its node on a 3 x 3 synthetic grid [mpc-official-runs tests ER1 (d); plan line 299]" begin
    labels = ["y$(i)_f$(j)" for i in 1:3 for j in 1:3]
    values_ = Union{Nothing, Float64}[2.0^-5, nothing, 3 * 2.0^-6, 2.0^-4, nothing, 2.0^-6, 2.0^-7, 0.0, nothing]
    r = prr(:max_energy_range, values_, labels)
    @test r.R_E === 2.0^-4 && r.node == "y2_f1"
    @test prr(:max_energy_range, Union{Nothing, Float64}[nothing, nothing], ["a", "b"]) === nothing
end

@testset "ER1 (e) a curve with one point gives R_E = 0 [mpc-official-runs tests ER1 (e)]" begin
    lines = [prr_unit_line(1, "infeasible_in_bounds", 0.0), prr_unit_line(2, "found", PRR_E_NOM), prr_unit_line(3, "stopped_M1", 0.0)]
    r = prr(:node_energy, lines, 2, "reachable")
    @test r.status == "defined" && r.R_E == 0 && r.n_curve == 1
    @test prr(:energy_range, [PRR_E_NOM], 1) == 0
end

@testset "ER2 (a) infeasible and stopped levels and M1-failing evaluations are off the curve [mpc-official-runs tests ER2 (a); RD3]" begin
    base = [prr_unit_line(1, "found", PRR_E_NOM + PRR_E_UNIT), prr_unit_line(2, "found", PRR_E_NOM)]
    reference = prr(:node_energy, base, 2, "reachable").R_E
    @test reference == 2.0^-6
    # An evaluation failing M1 on a found line, and the off-curve lines, all record E_T above
    # the curve's maximum.
    failing = base[1]
    failing = (; failing..., evaluations = [failing.evaluations; prr_evaluation(4, 79.5, 0.95, 0.7, 4 * PRR_E_NOM; ok = false)])
    lines = [failing, base[2], prr_unit_line(3, "infeasible_in_bounds", 0.0), prr_unit_line(4, "stopped_M1", 0.0), prr_unit_line(5, "infeasible_in_bounds", 0.0)]
    r = prr(:node_energy, lines, 2, "reachable")
    @test r.R_E === reference
    @test (r.n_curve, r.n_infeasible, r.n_stopped, r.n_lower_end) == (2, 2, 1, 0)
    @test all(line -> all(e -> e.E_T > PRR_E_NOM + PRR_E_UNIT, line.evaluations), lines[3:5])
end

@testset "ER2 (b) lower_end_feasible levels excluded and counted [mpc-official-runs tests ER2 (b); decision 1]" begin
    lines = [prr_unit_line(1, "found", PRR_E_NOM + PRR_E_UNIT), prr_unit_line(2, "found", PRR_E_NOM), prr_unit_line(3, "lower_end_feasible", PRR_E_NOM + 8 * PRR_E_UNIT)]
    r = prr(:node_energy, lines, 2, "reachable")
    @test r.R_E == 2.0^-6
    @test (r.n_curve, r.n_lower_end) == (2, 1)
    @test only(filter(p -> p.level == 3, r.points)).on_curve == false
end

@testset "ER2 (c) nominal level not on the curve: no R_E [mpc-official-runs tests ER2 (c); decision 1]" begin
    lines = [prr_unit_line(1, "found", PRR_E_NOM + PRR_E_UNIT), prr_unit_line(2, "lower_end_feasible", PRR_E_NOM), prr_unit_line(3, "found", PRR_E_NOM)]
    r = prr(:node_energy, lines, 2, "reachable")
    @test r.status == "nominal_not_on_curve" && r.R_E === nothing
    @test (r.n_curve, r.n_lower_end) == (2, 1)
    # Left out of max_d and named in the criteria detail: RF6 (a)'s y2_f3.
end

@testset "ER2 (d) unreachable node; node without a point [mpc-official-runs tests ER2 (d); plan Sec. 3.7 M1]" begin
    infeasible = [prr_unit_line(k, "infeasible_in_bounds", 0.0) for k in 1:3]
    r = prr(:node_energy, infeasible, 2, "unreachable")
    @test r.status == "unreachable" && r.R_E === nothing && r.n_infeasible == 3
    stopped = [prr_unit_line(k, "stopped_M1", 0.0) for k in 1:3]
    r = prr(:node_energy, stopped, 2, "no_point")
    @test r.status == "no_point" && r.R_E === nothing && r.n_stopped == 3
    # Counted per status in criteria.csv: RF6 (a).
end

@testset "ER2 (e) an E_T <= 0, missing or non-finite at a curve point is refused [mpc-official-runs tests ER2 (e)]" begin
    for bad in (0.0, -2.0^10, NaN, Inf, nothing)
        line = prr_unit_line(1, "found", PRR_E_NOM)
        summary = copy(line.summaries[1])
        bad === nothing ? delete!(summary, "E_T_J_per_kg") : (summary["E_T_J_per_kg"] = bad)
        spoiled = (; line..., summaries = [summary])
        lines = [spoiled, prr_unit_line(2, "found", PRR_E_NOM)]
        @test prr_throws_with(() -> prr(:node_energy, lines, 2, "reachable"), line.run_id)
        @test prr_throws_with(() -> prr(:node_energy, lines, 2, "reachable"), "J kg")
        bad === nothing || @test prr_throws_with(() -> prr(:node_energy, lines, 2, "reachable"), string(bad))
    end
end

@testset "ER4 (a) resolution check with a bar: 2 b_rel + 2 max|E_T_step|/E_T_nom, strict [mpc-official-runs tests ER4 (a); decision 5]" begin
    pg = prr(:pg_bar_record, prr_snapshot(2.0^10), PRR_NUMERICS)
    @test pg.b_rel === 2.0^-10
    b = pg.b_rel
    @test prr(:resolution_check, 3 * 2.0^-6, b, 0.0, PRR_E_NOM).resolved == true
    r = prr(:resolution_check, 2.0^-9, b, 0.0, PRR_E_NOM)
    @test r.threshold === 2.0^-9 && r.resolved == false
    @test prr(:resolution_check, 2.0^-10, b, 0.0, PRR_E_NOM).resolved == false
    raised = prr(:resolution_check, 3 * 2.0^-6, b, 2.0^12, PRR_E_NOM)
    @test raised.threshold === 2.0^-9 + 2.0^-7
    # The sign of the largest step does not matter: its abs value.
    @test prr(:resolution_check, 3 * 2.0^-6, b, -2.0^12, PRR_E_NOM).threshold === raised.threshold
end

@testset "ER4 (a) a defined node without an E_T grid step is left out of the resolution check and named [mpc-official-runs tests ER4 (a), amended 2027-01-02, decision 12 (c)]" begin
    # y1_f1 is defined (all three levels found); without evaluation_below at its curve points it
    # has no E_T step. The report neither refuses it nor takes its step as 0: it leaves the node
    # out of the check and names it, with its runs, in the resolution_check detail. The other
    # nodes are checked as in RF6 (a): y1_f2 not resolved (its 2^13 step), y1_f3, y2_f1, y2_f2,
    # y3_f3 resolved, so 4 resolved with y1_f1 out (5 if it were checked with step 0).
    # Variant :zero also sets y1_f1's three E_T to E_T_nom, so R_E = 0, not resolved under any
    # step (threshold >= 2 b_rel > 0): the row is the same, so no verdict depends on the node.
    # Its found evaluations in evaluations.csv are set to the same E_T, so each cell agrees with itself.
    b_rel = 2.0^10 / PRR_E_NOM
    runs = join([prr_run_id(1, 1, k) for k in 1:3], " ")
    for variant in (:kept, :zero)
        mktempdir() do directory
            paths = prr_fixture(directory)
            for k in 1:3
                prr_edit_toml(joinpath(paths.directory[(1, 1, k)], "target1.toml")) do s
                    delete!(s, "evaluation_below")
                    variant === :zero && (s["E_T_J_per_kg"] = PRR_E_NOM)
                end
                if variant === :zero
                    line = prr_line(:nominal, (1, 1), k, PRR_DT_OTHER)
                    evaluations = [n == line.at ? (e[1], e[2], e[3], PRR_E_NOM, e[5]) : e for (n, e) in enumerate(line.evaluations)]
                    write(joinpath(paths.directory[(1, 1, k)], "evaluations.csv"), prr_evaluations_csv(k, (1, 1, k), (; line..., evaluations)))
                end
            end
            @test prr_refusal(paths) == ""
            run_dir = only(prr_report_runs(paths.root))
            ranges = Dict(r["node"] => r for r in prr_csv(joinpath(paths.root, run_dir, "energy_range.csv")))
            @test ranges["y1_f1"]["status"] == "defined" && ranges["y1_f1"]["E_T_step_max_abs_J_per_kg"] == ""
            @test prr_number(ranges["y1_f1"]["R_E"]) == (variant === :zero ? 0.0 : 2.0^-5)
            @test ranges["y1_f1"]["resolution"] == "not checked" && ranges["y1_f1"]["resolution_threshold"] == ""
            # The nodes with a step: checked exactly as before.
            for (label, step, resolution) in (
                    ("y1_f2", 2.0^13, "not resolved"), ("y1_f3", 3 * 2.0^10, "resolved"), ("y2_f1", 2 * 2.0^10, "resolved"),
                    ("y2_f2", 3 * 2.0^10, "resolved"), ("y3_f3", 3 * 2.0^10, "resolved"),
                )
                @test parse(Float64, ranges[label]["resolution_threshold"]) == 2 * b_rel + 2 * step / PRR_E_NOM
                @test ranges[label]["resolution"] == resolution
            end
            row = only(filter(c -> c["criterion"] == "resolution_check", prr_csv(joinpath(paths.root, run_dir, "criteria.csv"))))
            @test row["status"] == "reported"
            @test parse(Int, row["value"]) == 4
            @test occursin("not resolved at: y1_f2;", row["detail"])
            @test occursin("left out, no E_T grid step, at: y1_f1 (runs $runs)", row["detail"])
        end
    end
    # Every node with a defined R_E left out: the row is still "reported", with 0 resolved
    # nodes, none not resolved, and all six named.
    mktempdir() do directory
        paths = prr_fixture(directory)
        for path in values(paths.directory)
            prr_edit_toml(s -> delete!(s, "evaluation_below"), joinpath(path, "target1.toml"))
        end
        row = only(filter(c -> c["criterion"] == "resolution_check", prr_csv(joinpath(prr_main(paths), "criteria.csv"))))
        @test row["status"] == "reported" && parse(Int, row["value"]) == 0
        @test occursin("not resolved at: none;", row["detail"])
        for label in ("y1_f1", "y1_f2", "y1_f3", "y2_f1", "y2_f2", "y3_f3")
            @test occursin("$label (runs ", row["detail"])
        end
        @test !occursin("y2_f3", row["detail"]) && !occursin("y3_f1", row["detail"])
    end
    # The boundary of the rule: a node is left out only if none of its curve points has a step.
    # y1_f3 (stopped_M1, found, found) loses the step of level 3 only and is still checked, with
    # the threshold from level 2's remaining step 2^11; y1_f2 (found, found,
    # infeasible_in_bounds) loses both steps and is left out, named with the runs of its two
    # curve points only, not of its infeasible level 3. The other four defined nodes resolve.
    mktempdir() do directory
        paths = prr_fixture(directory)
        for member in ((1, 3, 3), (1, 2, 1), (1, 2, 2))
            prr_edit_toml(s -> delete!(s, "evaluation_below"), joinpath(paths.directory[member], "target1.toml"))
        end
        run_dir = prr_main(paths)
        ranges = Dict(r["node"] => r for r in prr_csv(joinpath(run_dir, "energy_range.csv")))
        @test prr_number(ranges["y1_f3"]["E_T_step_max_abs_J_per_kg"]) == 2.0^11
        @test parse(Float64, ranges["y1_f3"]["resolution_threshold"]) == 2 * b_rel + 2 * 2.0^11 / PRR_E_NOM
        @test ranges["y1_f3"]["resolution"] == "resolved"
        @test ranges["y1_f2"]["resolution"] == "not checked"
        row = only(filter(c -> c["criterion"] == "resolution_check", prr_csv(joinpath(run_dir, "criteria.csv"))))
        @test parse(Int, row["value"]) == 5
        @test occursin("not resolved at: none;", row["detail"])
        @test endswith(row["detail"], "left out, no E_T grid step, at: y1_f2 (runs $(prr_run_id(1, 2, 1)) $(prr_run_id(1, 2, 2)))")
    end
    # With an empty bar there is no resolution check, and the same node is reported.
    mktempdir() do directory
        paths = prr_fixture(directory; snapshot = :empty)
        for k in 1:3
            prr_edit_toml(s -> delete!(s, "evaluation_below"), joinpath(paths.directory[(1, 1, k)], "target1.toml"))
        end
        ranges = Dict(r["node"] => r for r in prr_csv(joinpath(prr_main(paths), "energy_range.csv")))
        @test ranges["y1_f1"]["status"] == "defined" && ranges["y1_f1"]["E_T_step_max_abs_J_per_kg"] == ""
        @test ranges["y1_f1"]["resolution"] == "not available"
    end
end

@testset "ER4 (b) the bar is read only from [pg_bar] of the tracked snapshot [mpc-official-runs tests ER4 (b); RD11]" begin
    snapshot = prr_snapshot(2.0^10)
    for field in ("bar", "value", "ncells", "max_dt_s", "note")
        spoiled = deepcopy(snapshot)
        delete!(spoiled["pg_bar"], field)
        @test prr_throws_with(() -> prr(:pg_bar_record, spoiled, PRR_NUMERICS), field)
    end
    @test prr_throws_with(() -> prr(:pg_bar_record, Dict{String, Any}(), PRR_NUMERICS), "[pg_bar]")
    other = merge(PRR_NUMERICS, Dict("ncells" => 50))
    @test prr_throws_with(() -> prr(:pg_bar_record, snapshot, other), "ncells")
    @test prr_throws_with(() -> prr(:pg_bar_record, snapshot, other), "50")
    @test prr_throws_with(() -> prr(:pg_bar_record, snapshot, other), "100")
    finer = merge(PRR_NUMERICS, Dict("max_dt" => 0.0625))
    @test prr_throws_with(() -> prr(:pg_bar_record, snapshot, finer), "0.0625")
    @test prr_throws_with(() -> prr(:pg_bar_record, snapshot, finer), "0.125")
    # b_rel = bar / value; the snapshot's SHA-256 in inputs.toml: RF6 (a).
    @test prr(:pg_bar_record, snapshot, PRR_NUMERICS).b_rel === snapshot["pg_bar"]["bar"] / snapshot["pg_bar"]["value"]
end

@testset "ER4 (c) an empty bar: resolution_check not available, the note in the detail [mpc-official-runs tests ER4 (c)]" begin
    mktempdir() do directory
        paths = prr_fixture(directory; snapshot = :empty)
        run_dir = prr_main(paths)
        rows = filter(c -> c["criterion"] == "resolution_check", prr_csv(joinpath(run_dir, "criteria.csv")))
        @test length(rows) == 1
        @test only(rows)["status"] == "not available"
        @test occursin("synthetic note, no combined error", only(rows)["detail"])
        @test all(r -> r["resolution"] in ("not available", ""), prr_csv(joinpath(run_dir, "energy_range.csv")))
    end
end

@testset "ER4 (d) the committed snapshot's empty bar at (100, 0.125 s) [mpc-official-runs tests ER4 (d); D004, D018]" begin
    committed = TOML.parsefile(joinpath(PRR_ROOT, "tools", "plant_reference_inputs.toml"))["pg_bar"]
    @test committed["report_run"] == "x1_report_20261215T204625.470Z_363ff20"
    @test committed["bar"] == "" && committed["ncells"] === 100 && committed["max_dt_s"] === 0.125
    mktempdir() do directory
        paths = prr_fixture(directory; snapshot = :committed)
        run_dir = prr_main(paths)
        row = only(filter(c -> c["criterion"] == "resolution_check", prr_csv(joinpath(run_dir, "criteria.csv"))))
        @test row["status"] == "not available"
        @test occursin(committed["note"], row["detail"])
    end
end

@testset "ER5 E_T grid step per curve point, from evaluations.csv [mpc-official-runs tests ER5; RD12]" begin
    lines = [
        prr_unit_line(1, "found", PRR_E_NOM + PRR_E_UNIT; step = 2.0^11), prr_unit_line(2, "found", PRR_E_NOM; step = -2.0^12),
        prr_unit_line(3, "lower_end_feasible", PRR_E_NOM),
    ]
    # A found point with no point below: its step is empty.
    no_below = prr_unit_line(4, "found", PRR_E_NOM + 2 * PRR_E_UNIT; step = 2.0^13)
    summary = delete!(copy(no_below.summaries[1]), "evaluation_below")
    push!(lines, (; no_below..., summaries = [summary]))
    r = prr(:node_energy, lines, 2, "reachable")
    step = Dict(p.level => p.E_T_step for p in r.points)
    @test step[1] === 2.0^11 && step[2] === -2.0^12
    @test step[3] === nothing && step[4] === nothing
    # The abs maximum over the node's curve points; not from the box's lower end (2^16).
    @test r.step_max === 2.0^12
end

@testset "EC4 verdict with a comparator: pass if max_d R_E <= C, else flag [mpc-official-runs tests EC4; decision 6 (a)]" begin
    C = 2.0^-3
    r = prr(:comparator_verdict, C, "y3_f3", C, "y1_f3")
    @test r.status == "pass" && r.value === C
    r = prr(:comparator_verdict, C - 2.0^-10, "y3_f3", C, "y1_f3")
    @test r.status == "pass" && r.value === C - 2.0^-10
    r = prr(:comparator_verdict, C + 2.0^-10, "y3_f3", C, "y1_f3")
    @test r.status == "flag" && r.value === C + 2.0^-10
    @test occursin("y3_f3", r.detail) && occursin("y1_f3", r.detail)
    @test prr(:comparator_verdict, 0.0, "a", 0.0, "b").status == "pass"
    for (R, c) in ((NaN, C), (C, NaN), (-2.0^-10, C), (C, -2.0^-10))
        @test_throws ArgumentError prr(:comparator_verdict, R, "y3_f3", c, "y1_f3")
    end
    @test prr_throws_with(() -> prr(:comparator_verdict, -2.0^-10, "y3_f3", C, "y1_f3"), "y3_f3")
    @test prr_throws_with(() -> prr(:comparator_verdict, C, "y3_f3", -2.0^-10, "y1_f3"), "y1_f3")
    @test prr_throws_with(() -> prr(:comparator_verdict, C, "y3_f3", -2.0^-10, "y1_f3"), string(-2.0^-10))
    @test all(s -> s != "no verdict", [prr(:comparator_verdict, x, "a", C, "b").status for x in (0.0, C, 2C)])
end

@testset "EC5 report wiring of the comparator: refusal of a node outside the EC2 (b) preconditions [mpc-official-runs tests EC5; decision 11]" begin
    # The row itself is checked in RF6 (a). Here: an adsorption step below P_atm at a curve
    # point of a node in max_d R_E is refused, naming the node.
    mktempdir() do directory
        paths = prr_fixture(directory)
        path = joinpath(paths.directory[(1, 1, 2)], "iter3_energy_series.csv")
        lines = readlines(path)
        fields = split(lines[3], ',')
        @test fields[2] == "ads"
        fields[4] = repr(5.0e4)
        lines[3] = join(fields, ',')
        write(path, join(lines .* "\n"))
        message = prr_refusal(paths)
        @test occursin("y1_f1", message) && occursin("P_atm", message)
        @test isempty(prr_report_runs(paths.root))
    end
    # The same spoil at a node left out of max_d R_E (y2_f3) is not read.
    mktempdir() do directory
        paths = prr_fixture(directory)
        path = joinpath(paths.directory[(2, 3, 1)], "iter3_energy_series.csv")
        lines = readlines(path)
        @test split(lines[3], ',')[2] == "ads"
        fields = split(lines[3], ',')
        fields[4] = repr(5.0e4)
        lines[3] = join(fields, ',')
        write(path, join(lines .* "\n"))
        @test isdir(prr_main(paths))
    end
end

@testset "EC5 reading: no node with a defined R_E gives no_energy_term \"not evaluated\" [mpc-official-runs tests EC5, EC4; plan Sec. 6.4 amended 2027-01-01]" begin
    # Kept by the user on 2027-01-02 (recorded in EC5): with no node whose R_E is defined,
    # there is no max_d R_E and no C, so the verdict row is written "not evaluated", never
    # pass, flag or "no verdict".
    nodes = [(1, 1), (1, 2), (1, 3)]
    labels = Dict(n => "y$(n[1])_f$(n[2])" for n in nodes)
    E = PRR_E_NOM
    energies = Dict(
        (1, 1) => prr(:node_energy, [prr_unit_line(k, "infeasible_in_bounds", E; P_I = PRR_P[k]) for k in 1:3], 2, "unreachable"),
        (1, 2) => prr(:node_energy, [prr_unit_line(k, "stopped_M1", E; P_I = PRR_P[k]) for k in 1:3], 2, "no_point"),
        (1, 3) => prr(
            :node_energy, [prr_unit_line(k, s, E; P_I = PRR_P[k]) for (k, s) in enumerate(("found", "lower_end_feasible", "found"))], 2,
            "reachable",
        ),
    )
    @test [energies[n].status for n in nodes] == ["unreachable", "no_point", "nominal_not_on_curve"]
    grid = (; case = PRR_CASE, nodes, lines = Dict{NTuple{2, Int}, Vector{NamedTuple}}())
    comparison = prr(:comparator, grid, energies, labels)
    @test comparison.C === nothing && isempty(comparison.C_d)
    @test comparison.eta_P_range_max === pai2021_efficiency(; above_range = true).P_max
    pg = prr(:pg_bar_record, prr_snapshot(""), PRR_NUMERICS)
    rows = prr(:energy_criteria_rows, energies, labels, nodes, pg, Dict{NTuple{2, Int}, Bool}(), Dict{NTuple{2, Int}, Vector{String}}(), comparison)
    row = only(filter(r -> r[1] == "no_energy_term", rows))
    @test row == Any["no_energy_term", "t1", "not evaluated", nothing, nothing, "no node has a defined R_E"]
    @test only(filter(r -> r[1] == "R_E", rows))[4] === nothing
end

@testset "EC5 verdict detail: the opt-in threshold is the comparator's eta_P_range_max, not a typed value [mpc-official-runs tests EC5, approved 2027-01-02, decision 12; D037]" begin
    nodes = [(1, 1)]
    labels = Dict((1, 1) => "y1_f1")
    E = PRR_E_NOM
    energy = prr(:node_energy, [prr_unit_line(k, "found", E + PRR_E_UNIT * (k - 2); P_I = PRR_P[k]) for k in 1:3], 2, "reachable")
    @test energy.status == "defined"
    pg = prr(:pg_bar_record, prr_snapshot(""), PRR_NUMERICS)
    # A threshold that is not 5.0e5 Pa, so a typed value cannot pass.
    comparison = (; C = (C = 2.0^-3, node = "y1_f1"), P_max_all = 5.73e5, eta_P_range_max = 4.0e5)
    rows = prr(:energy_criteria_rows, Dict((1, 1) => energy), labels, nodes, pg, Dict{NTuple{2, Int}, Bool}(), Dict{NTuple{2, Int}, Vector{String}}(), comparison)
    detail = only(filter(r -> r[1] == "no_energy_term", rows))[6]
    @test occursin("opt-in above 400000.0 Pa", detail) && !occursin("5.0e5", detail) && !occursin("500000.0", detail)
end
