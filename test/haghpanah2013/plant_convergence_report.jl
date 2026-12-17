# Test PG4 of docs/plans/mpc-plant-grid-convergence.md (Sec. 6): experiments/x1_report.jl on
# synthetic Newton runs that all carry the same departure operating.t_ads, as the plant grid
# convergence at the nominal point does: an N sequence and a max_dt sequence at that point,
# combined, with a tolerance set for the solver floor. The space and time errors at every
# pair equal the closed forms of the synthetic values, A h and B τ, with τ the step measure
# of the departed schedule, as EB24 checks them at points without departures. Everything
# is written under mktempdir().
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using TOML: TOML

@isdefined(eb24_rows) || include("x1_refinement_report_helpers.jl")

const PG4_FACTOR = 0.875   # the test's t_ads factor, exact in binary

"""
    pg4_parameters() -> Haghpanah2013Parameters

The Table 6 row at 0.07 bar with t_ads changed by `PG4_FACTOR`.
"""
pg4_parameters() = first(apply_departures(haghpanah2013_parameters(table6_operating(7000.0)), [(:operating, :t_ads) => PG4_FACTOR]))

"""
    pg4_tau(ncells::Integer, max_dt::Real) -> Float64

The step measure (s) of one cycle of the departed point on Mocca's schedule at `max_dt` (s),
computed here, not by the report.
"""
function pg4_tau(ncells::Integer, max_dt::Real)
    process = cycle_process(pg4_parameters(); ncells, max_dt, first_dt = 0.05 * max_dt, keep_step_pattern = false)
    return step_measure(Mocca.cycle_schedule(process)[2])
end

@testset "PG4: x1_report.jl combines an N and a max_dt sequence at a point with a t_ads departure, with the closed-form space and time errors at every pair [plant grid convergence plan Sec. 4, 6; eca2019, Eq. (4); D013]" begin
    repository = pkgdir(CO2CaptureAdsorptionModels)
    common = Module(gensym(:common))
    Base.include(common, joinpath(repository, "experiments", "common", "haghpanah2013.jl"))
    header = sandbox_global(common, :PERFORMANCE_HEADER)
    departures = Dict("operating" => Dict("t_ads" => PG4_FACTOR))
    none = Dict{String, Float64}()
    newton = (id::String, n::Integer, dt::Real; tol::Real = 1.0e-6, extra::Real = 0.0) -> (;
        id, route = :newton, point = :table6, ncells = n, max_dt = dt, tol,
        offset = 1.0 + EB24_A * eb24_h(n) + EB24_B * pg4_tau(n, dt) + extra, frozen = false, fallback_changes = Float64[],
        extra = none, departures,
    )
    runs = [
        newton("g20", 20, 1.0), newton("g40", 40, 1.0), newton("g80", 80, 1.0), newton("t80_4", 80, 4.0),
        newton("t80_2", 80, 2.0), newton("g80_tight", 80, 1.0; tol = 1.0e-8, extra = EB24_NOISE),
    ]
    root = mktempdir()
    foreach(run -> eb33_write_run(root, run, header), runs)
    inputs = mktempdir()
    full_map = TOML.parsefile(joinpath(repository, "tools", "x1_observables.toml"))
    map_path = joinpath(inputs, "observables.toml")
    rows = [row for row in full_map["observables"] if row["id"] == "v7-purity-min-pl0.07bar"]
    open(io -> TOML.print(io, Dict("observables" => rows, "front_widths" => Any[], "not_covered" => Any[], "startup_tau" => full_map["startup_tau"])), map_path, "w")
    sequence = (name::String, variable::String, members::Vector{String}) ->
    Dict{String, Any}("name" => name, "variable" => variable, "runs" => members, "noise_set" => "FP_d")
    config = Dict{String, Any}(
        "seed" => 1,
        "noise_floor" => Dict("last_cycles" => 3),
        "peclet" => EB33_PECLET,
        "refinement" => Dict("formal_order" => 1.0, "flag_factor" => 10.0),
        "execution" => Dict("julia_threads" => Threads.nthreads(), "blas_threads" => 1),
        "inputs" => Dict("observable_map" => map_path, "reference_file" => joinpath(repository, "test", "reference", "haghpanah2013.toml")),
        "sequences" => [sequence("NG", "ncells", ["g20", "g40", "g80"]), sequence("NT", "max_dt", ["t80_4", "t80_2", "g80"])],
        "combined" => [Dict("name" => "C_nominal", "space" => "NG", "time" => "NT")],
        "tolerance_sets" => [Dict("name" => "FP_d", "runs" => ["g80", "g80_tight"])],
    )
    config_path = joinpath(inputs, "plant_convergence_report.toml")
    open(io -> TOML.print(io, config), config_path, "w")
    sandbox = eb_report_sandbox()
    directory = withenv(() -> call_sandbox(sandbox, :main, config_path), "RESULTS_ROOT" => root)
    observables = eb_csv_rows(joinpath(directory, "observables.csv"))
    @test all(row -> row["point"] == "table6_007+departures", eb24_rows(observables, "id" => "v7-purity-min-pl0.07bar"))
    targets = eb24_rows(eb_csv_rows(joinpath(directory, "targets.csv")), "combined" => "C_nominal", "id" => "v7-purity-min-pl0.07bar")
    # Every grid level × every step level, the shared column once, on the Newton route; an entry
    # read at the D001 cycle also gets a plain row per pair (W8b question 3), incomplete here
    # since no run has a plain twin.
    @test count(row -> row["route"] == "newton", targets) == 3 * 3
    @test all(row -> row["within_atol_over_3"] == "incomplete", filter(row -> row["route"] == "plain", targets))
    close = (field::AbstractString, expected::Real) -> isapprox(parse(Float64, field), expected; rtol = 1.0e-8, atol = 1.0e-10)
    for row in targets
        n, dt = parse(Int, row["ncells"]), parse(Float64, row["max_dt_s"])
        @test close(row["e_space"], EB24_A * eb24_h(n))
        @test close(row["e_time"], EB24_B * pg4_tau(80, dt))
    end
end
