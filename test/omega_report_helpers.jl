# Fixtures of the ω report tests (test/omega_report.jl): a throwaway git repository holding
# copies of the tracked inputs (tools/omega_design.toml, experiments/configs/omega/nodes.toml)
# and a results root with two fabricated array checks (C1 and C2b) and their 520
# omega_pulse run directories (provenance.toml, omega.toml, omega_cycles.csv), all under a
# directory the caller makes with mktempdir(). Holds no test sets.
#
# Every amount is dyadic, so every quantity the report forms from them is exact in floating
# point. Per cycle k ≥ 1 of the reference: n_fed = 8, n_evac = 4, n_raff = 2, n_bd = 1 mol,
# so N = 1 mol and Re^ref = 1/2; the bed holds 64 mol at the start of the first row and
# gains N each cycle; B_k = 2^-10 mol, O_k = 0. A changed run of scale s (s = ±1 for the
# small size, ±2 for the large, the sign that of the change) adds s R_k to n_evac in a pulse
# run and s (R_1 + ... + R_k) in a held run, with n_fed unchanged, so r_k = s R_k (pulse) and
# s (R_1 + ... + R_k) (held), and takes s/2 off n_raff in cycle 1, so ΔN_1 = s. The default
# R = (-1/2, 1/4, 1/8, 1/64) (K = 4). A floor pulse adds 2^-20 to n_evac of cycle 1, so
# φ_r = φ_N = 2^-20 at every set and lever. Option D's array "c2b_d" (omr_write!'s
# `option_d`) is written the same way with its own K, warm-up and floor shifts, and
# optionally a changed n_raff of its references beyond cycle 1, a subset of the nodes or the
# check plants' sets.
@isdefined(ri_write_toml) || include("report_inputs_helpers.jl")
@isdefined(test_repository) || include("runs_helpers.jl")
using TOML

const OMR_SCRIPT = joinpath(ROOT, "experiments", "omega_report.jl")
const OMR_SMOKE_CONFIG = joinpath(ROOT, "experiments", "configs", "omega_report_smoke.toml")
const OMR_COMMIT = "0123456789abcdef0123456789abcdef01234567"
const OMR_K = 4
const OMR_WARMUP = 1
const OMR_RESPONSE = [-1 / 2, 1 / 4, 1 / 8, 1 / 64]
# A response whose held increments in (K/2, K] have exactly one nonzero value (OD-40).
const OMR_ONE_INCREMENT = [-1 / 2, 1 / 4, 1 / 8, 0.0]
const OMR_FLOOR_SHIFT = 2.0^-20
const OMR_BOUND = 2.0^-10
const OMR_T_ADS = 64.0
const OMR_P_I = 53248.0
# (stem code, lever, unit, small and large |delta|) of the two levers.
const OMR_LEVERS = (("tads", "t_ads", "s", 2.0, 6.0), ("pi", "P_I", "Pa", 2000.0, 6000.0))
const OMR_CYCLES_HEADER = [
    "cycle", "k", "warmup", "changed", "nonlinear_tolerance", "t_ads_s", "P_I_Pa", "n_fed_CO2_mol", "n_evac_CO2_mol",
    "n_raff_CO2_mol", "n_bd_CO2_mol", "N_stream_CO2_mol", "N_bed_CO2_start_mol", "N_bed_CO2_end_mol", "dN_bed_CO2_mol",
    "O_CO2_mol", "bound_mol",
]

"""
    omr_case_labels() -> Vector{String}

The 8 changed cases of a set, `<tads|pi>_<s|l>_<p|m>`.
"""
omr_case_labels() = ["$(lever[1])_$(size)_$(sign)" for lever in OMR_LEVERS for size in ("s", "l") for sign in ("p", "m")]

"""
    omr_set_labels() -> Vector{String}

The 20 run labels of a set (the stem after the node).
"""
omr_set_labels() = [
    "reference"; "floor_reference"; "floor_pulse_tads_l_p"; "floor_pulse_pi_l_p";
    ["pulse_" * c for c in omr_case_labels()]; ["held_" * c for c in omr_case_labels()]
]

"""
    omr_rows(label::AbstractString, response::AbstractVector{<:Real}; warmup::Integer = OMR_WARMUP, floor_shifts::AbstractDict = Dict(1 => OMR_FLOOR_SHIFT), raff_shifts::AbstractDict = Dict{Int, Float64}()) -> Vector{Vector{Any}}

The omega_cycles.csv rows of the run `label` of a set (`omr_set_labels`), with the
response `response` (R_k, k = 1..K, K = its length) for its changed runs, after `warmup`
warm-up cycles. A floor pulse adds `floor_shifts[k]` (mol) to n_evac of each cycle k ≥ 1
it names; the reference (not the floor reference) adds `raff_shifts[k]` (mol) to n_raff of
each cycle k ≥ 2 it names, which changes its N and bed inventory only.
"""
function omr_rows(
        label::AbstractString, response::AbstractVector{<:Real}; warmup::Integer = OMR_WARMUP,
        floor_shifts::AbstractDict = Dict(1 => OMR_FLOOR_SHIFT), raff_shifts::AbstractDict = Dict{Int, Float64}(),
    )
    floor = startswith(label, "floor_")
    core = floor ? label[7:end] : label
    kind = core == "reference" ? "reference" : split(core, '_')[1]
    s, lever, delta = 0.0, "", 0.0
    if kind != "reference"
        code, size, sign = split(core, '_')[2:4]
        entry = only(filter(l -> l[1] == code, OMR_LEVERS))
        s = (size == "s" ? 1.0 : 2.0) * (sign == "p" ? 1.0 : -1.0)
        lever, delta = entry[2], (size == "s" ? entry[4] : entry[5]) * (sign == "p" ? 1.0 : -1.0)
    end
    rows = Vector{Any}[]
    bed = 64.0
    for cycle in 1:(warmup + length(response))
        k = cycle - warmup
        changed = k >= 1 && (kind == "held" || (kind == "pulse" && k == 1))
        n_fed, n_evac, n_raff, n_bd = 8.0, 4.0, 2.0, 1.0
        if k >= 1 && kind == "pulse"
            n_evac += s * response[k]
        elseif k >= 1 && kind == "held"
            n_evac += s * sum(response[1:k])
        end
        k == 1 && kind != "reference" && (n_raff -= s / 2)
        (floor && kind == "pulse" && k >= 1) && (n_evac += get(floor_shifts, k, 0.0))
        (!floor && kind == "reference" && k >= 2) && (n_raff += get(raff_shifts, k, 0.0))
        N = n_fed - n_evac - n_raff - n_bd
        t_ads = OMR_T_ADS + (changed && lever == "t_ads" ? delta : 0.0)
        P_I = OMR_P_I + (changed && lever == "P_I" ? delta : 0.0)
        tolerance = (floor && k >= 1) ? 1.0e-8 : 1.0e-6
        # The inventory change as the report checks it, end − start: N itself for dyadic responses.
        push!(rows, Any[cycle, k, k <= 0, changed, tolerance, t_ads, P_I, n_fed, n_evac, n_raff, n_bd, N, bed, bed + N, (bed + N) - bed, 0.0, OMR_BOUND])
        bed += N
    end
    return rows
end

"""
    omr_omega_record(label::AbstractString, node::AbstractDict; K::Integer = OMR_K, warmup::Integer = OMR_WARMUP) -> Dict{String, Any}

The omega.toml of the run `label` at the node table `node` of nodes.toml, as
experiments/omega_pulse.jl's `omega_record` writes it, for `K` cycles after `warmup`.
"""
function omr_omega_record(label::AbstractString, node::AbstractDict; K::Integer = OMR_K, warmup::Integer = OMR_WARMUP)
    floor = startswith(label, "floor_")
    core = floor ? label[7:end] : label
    kind = core == "reference" ? "reference" : String(split(core, '_')[1])
    lever, delta, unit = "none", 0.0, ""
    if kind != "reference"
        code, size, sign = split(core, '_')[2:4]
        entry = only(filter(l -> l[1] == code, OMR_LEVERS))
        lever, unit = entry[2], entry[3]
        delta = (size == "s" ? entry[4] : entry[5]) * (sign == "p" ? 1.0 : -1.0)
    end
    return Dict{String, Any}(
        "K" => K, "warmup_cycles" => warmup, "kind" => kind, "lever" => lever, "delta" => delta,
        "delta_unit" => unit, "floor" => floor, "warmup_nonlinear_tolerance" => 1.0e-6,
        "cycle_nonlinear_tolerance" => floor ? 1.0e-8 : 1.0e-6, "y_feed" => node["y_feed"],
        "flow_factor" => node["flow_factor"], "v_feed_m_s" => 0.1, "newton_converged" => true,
        "newton_start_state_sha256" => "aa", "cycle1_start_state_sha256" => "bb",
    )
end

"""
    omr_csv(rows::AbstractVector) -> String

The omega_cycles.csv text of `rows`, numbers written as Julia prints them (full precision).
"""
omr_csv(rows::AbstractVector) = join([join(OMR_CYCLES_HEADER, ","); [join(string.(row), ",") for row in rows]] .* "\n")

"""
    omr_write!(directory::AbstractString; responses::AbstractDict = Dict{Tuple{String, String, String}, Vector{Float64}}(), default_response::AbstractVector{<:Real} = OMR_RESPONSE, warmup::Integer = OMR_WARMUP, warmups::AbstractDict = Dict{Tuple{String, String, String}, Int}(), option_d::Union{Nothing, NamedTuple} = nothing) -> NamedTuple{(:root, :repository, :config, :runs)}

Write the fixture under `directory`: the repository `directory/repository` (tracked copies
of the design file and nodes.toml), the config `directory/config.toml` (a copy of the smoke
config) and the results root `directory/root` with the array checks named by the config
and one run directory per member. `responses` maps (array, plant, node) to the R of that
set (default `default_response`, whose length is K), after `warmup` warm-up cycles, or
after `warmups[(array, plant, node)]` where given. `option_d`, if given, also writes the
array "c2b_d" at the nodes of nodes.toml and names its array check in the config's
`[inputs] c2b_d`: a NamedTuple of `batch` (the array check's ID), `response` (the default R
of its sets, of length its K), `warmup` and `floor_shifts` (`omr_rows`), and optionally
`raff_shifts` (`omr_rows`, for its references), `nodes` (the node names it is written at;
default all) and `plants = true` (also at the check plants' nominal node, as C1). Returns
the paths and `runs`, the run directory of each (array, stem).
"""
function omr_write!(
        directory::AbstractString;
        responses::AbstractDict = Dict{Tuple{String, String, String}, Vector{Float64}}(),
        default_response::AbstractVector{<:Real} = OMR_RESPONSE, warmup::Integer = OMR_WARMUP,
        warmups::AbstractDict = Dict{Tuple{String, String, String}, Int}(), option_d::Union{Nothing, NamedTuple} = nothing,
    )
    repository = test_repository(mkpath(joinpath(directory, "repository")))
    for path in ("tools/omega_design.toml", "experiments/configs/omega/nodes.toml")
        mkpath(dirname(joinpath(repository, path)))
        cp(joinpath(ROOT, path), joinpath(repository, path))
    end
    test_git(repository, ["add", "."])
    test_git(repository, ["commit", "-q", "-m", "inputs"])
    config = joinpath(directory, "config.toml")
    cp(OMR_SMOKE_CONFIG, config)
    settings = TOML.parsefile(config)
    if option_d !== nothing
        settings["inputs"]["c2b_d"] = option_d.batch
        ri_write_toml(config, settings)
    end
    nodes = TOML.parsefile(joinpath(repository, "experiments/configs/omega/nodes.toml"))["nodes"]
    plants = TOML.parsefile(joinpath(repository, "tools/omega_design.toml"))["omega"]["check_plants"]
    nominal = only(filter(n -> n["nominal"], nodes))
    root = mkpath(joinpath(directory, "root"))
    runs = Dict{Tuple{String, String}, String}()
    for array in (option_d === nothing ? ("c1", "c2b") : ("c1", "c2b", "c2b_d"))
        d = array == "c2b_d"
        sets = [("nominal", n) for n in nodes if !d || n["name"] in get(option_d, :nodes, [m["name"] for m in nodes])]
        (array == "c1" || (d && get(option_d, :plants, false))) && append!(sets, [(p, nominal) for p in plants])
        base, array_warmup, shifts = d ? (option_d.response, option_d.warmup, option_d.floor_shifts) :
            (default_response, warmup, Dict(1 => OMR_FLOOR_SHIFT))
        raff_shifts = d ? get(option_d, :raff_shifts, Dict{Int, Float64}()) : Dict{Int, Float64}()
        members = Dict{String, Any}[]
        for (plant, node) in sets, label in omr_set_labels()
            stem = "om_$(array)_" * (plant == "nominal" ? "" : "$(plant)_") * "$(node["name"])_$label"
            run_id = "omega_pulse_$(array)_$(length(members) + 1)_fixture"
            response = get(responses, (array, plant, node["name"]), base)
            run = ri_run(root, run_id, ri_provenance("$stem-r1"; commit = OMR_COMMIT, batch = "array_omega_$array"))
            set_warmup = get(warmups, (array, plant, node["name"]), array_warmup)
            record = omr_omega_record(label, node; K = length(response), warmup = set_warmup)
            ri_write_toml(joinpath(run, "omega.toml"), record)
            rows = omr_rows(label, response; warmup = set_warmup, floor_shifts = shifts, raff_shifts)
            write(joinpath(run, "omega_cycles.csv"), omr_csv(rows))
            member = ri_array_member("$stem-r1", run_id; commit = OMR_COMMIT)
            member["config"] = "experiments/configs/omega/$array/$stem.toml"
            member["script"] = "experiments/omega_pulse.jl"
            push!(members, member)
            runs[(array, stem)] = run
        end
        ri_array_check(root, settings["inputs"][array], members; commit = OMR_COMMIT, batch = "array_omega_$array")
    end
    return (; root, repository, config, runs)
end

"""
    omr_main(paths::NamedTuple; output_root::Union{AbstractString, Nothing} = nothing) -> String

Run the report's `main` on the fixture `paths` (`omr_write!`) with the isolated git
environment, writing into `output_root` (default the fixture's results root).
"""
function omr_main(paths::NamedTuple; output_root::Union{AbstractString, Nothing} = nothing)
    main = sandbox_global(shared_sandbox(OMR_SCRIPT), :main)
    root = output_root === nothing ? paths.root : output_root
    return withenv(() -> Base.invokelatest(main, paths.config; root, repository = paths.repository), TEST_GIT_ENV...)
end

"""
    omr_refusal(paths::NamedTuple) -> String

The message of the `ArgumentError` the report's `main` throws on the fixture `paths`, or
"" if it throws none.
"""
function omr_refusal(paths::NamedTuple)
    try
        omr_main(paths)
    catch error
        error isa ArgumentError && return error.msg
        rethrow()
    end
    return ""
end

"""
    omr_report_runs(root::AbstractString) -> Vector{String}

The report run directories under the results root `root`.
"""
omr_report_runs(root::AbstractString) = filter(name -> startswith(name, "omega_report"), readdir(root))

"""
    omr_table(directory::AbstractString, name::AbstractString) -> Vector{Dict{String, String}}

The rows of the output CSV `name` of the report run `directory`, by column name, as text.
"""
function omr_table(directory::AbstractString, name::AbstractString)
    lines = readlines(joinpath(directory, name))
    header = split(lines[1], ',')
    return [Dict{String, String}(zip(header, split(line, ','))) for line in lines[2:end]]
end

"""
    omr_edit_csv!(run::AbstractString, k::Integer, edits::Pair...) -> Nothing

Change the fields `edits` (column => value) of the omega_cycles.csv row of cycle `k` of ω's
numbering in the run directory `run`.
"""
function omr_edit_csv!(run::AbstractString, k::Integer, edits::Pair...)
    path = joinpath(run, "omega_cycles.csv")
    lines = readlines(path)
    header = split(lines[1], ',')
    for (n, line) in enumerate(lines)
        n == 1 && continue
        fields = split(line, ',')
        fields[2] == string(k) || continue
        for (column, value) in edits
            fields[findfirst(==(column), header)] = string(value)
        end
        lines[n] = join(fields, ',')
    end
    write(path, join(lines .* "\n"))
    return nothing
end

"""
    omr_break_c4!(run::AbstractString, k::Integer) -> Nothing

Make C4 (OD-5) fail in cycle `k` of ω's numbering of the run directory `run`: its inventory
change and end inventory raised by 1/8 mol, a difference of (1/8)/n_fed = 2^-6 that C4
sees, far above its margin (B_k + B_fp)/n_fed ≈ 2^-13 (both dimensionless), with
dN_bed = end − start kept bitwise.
"""
function omr_break_c4!(run::AbstractString, k::Integer)
    path = joinpath(run, "omega_cycles.csv")
    lines = readlines(path)
    header = split(lines[1], ',')
    column = name -> findfirst(==(name), header)
    n = only(i for i in 2:length(lines) if split(lines[i], ',')[2] == string(k))
    fields = split(lines[n], ',')
    start = parse(Float64, fields[column("N_bed_CO2_start_mol")])
    dN = parse(Float64, fields[column("dN_bed_CO2_mol")]) + 1 / 8
    finish = start + dN
    finish - start === dN || error("omr_break_c4!: end − start is not dN_bed bitwise in $run")
    omr_edit_csv!(run, k, "N_bed_CO2_end_mol" => finish, "dN_bed_CO2_mol" => dN)
    return nothing
end

"""
    omr_edit_toml!(path::AbstractString, edits::Pair...) -> Nothing

Set the keys `edits` (key => value, `nothing` to remove) of the TOML file `path`.
"""
function omr_edit_toml!(path::AbstractString, edits::Pair...)
    record = TOML.parsefile(path)
    for (key, value) in edits
        value === nothing ? delete!(record, key) : (record[key] = value)
    end
    ri_write_toml(path, record)
    return nothing
end
