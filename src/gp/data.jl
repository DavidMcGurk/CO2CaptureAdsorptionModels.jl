# Data layer of the PSE Gaussian processes (docs/plans/pse-gaussian-processes.md, Secs. 3,
# 7, 8 and questions 4, 5, 9): the run class of a training-data run directory, the samples
# of a run, thinning, the validation split, the single-decision states and the
# learning-curve subsets. Reads run directories of experiments/mpc_training.jl and never
# writes to them. Amounts in mol, temperatures in K, times in s, pressures in Pa; Pu, Re,
# beta and y_feed are dimensionless; v_feed in m s⁻¹.

"""
    GPRunEntry

One run of a training-data run list (`experiments/configs/mpc_training/<set>/run_list.toml`):
its `stem`, `class` (`"training"` or `"test"`), `plant` and excitation `policy`.
"""
const GPRunEntry = @NamedTuple{stem::String, class::String, plant::String, policy::String}

"""
    GPRunInfo

A training-data run directory with its run-list entry: `run_id` (the directory's name),
`directory`, `stem`, `class`, `plant` and `policy`.
"""
struct GPRunInfo
    run_id::String
    directory::String
    stem::String
    class::String
    plant::String
    policy::String
end

"""
    GPSample{T <: Real}

One admissible, non-warm-up recording point of a training-data run (PSE GP plan, Sec. 3),
with its cycle's outcome. Fields: `run_id`, `cycle`, `point`, `label`; at the point:
`tau_s` (s, time from the start of adsorption), `y_feed` (feed CO2 mole fraction applied),
`v_feed_m_s` (feed velocity applied, m s⁻¹), `N_bed_CO2_gas_mol` and
`N_bed_CO2_adsorbed_mol` (bed CO2 inventory, mol), `T_mean_K` and `T_w_mean_K` (mean bed
and wall temperatures, K); the cycle's committed decision `t_ads_s` (s) and `P_I_Pa` (Pa);
its end-of-cycle outcomes `Pu`, `Re` and `beta` (dimensionless); and the previous
cycle's `Pu_previous`, `t_ads_previous_s` (s) and `P_I_previous_Pa` (Pa).
"""
struct GPSample{T <: Real}
    run_id::String
    cycle::Int
    point::Int
    label::String
    tau_s::T
    y_feed::T
    v_feed_m_s::T
    N_bed_CO2_gas_mol::T
    N_bed_CO2_adsorbed_mol::T
    T_mean_K::T
    T_w_mean_K::T
    t_ads_s::T
    P_I_Pa::T
    Pu::T
    Re::T
    beta::T
    Pu_previous::T
    t_ads_previous_s::T
    P_I_previous_Pa::T
end

const GP_RUN_CLASSES = ("training", "test")

"""
    read_run_list(path::AbstractString) -> Vector{GPRunEntry}

The `[[runs]]` of a run list, in file order. Throws if a stem is listed twice or a class is
neither training nor test.
"""
function read_run_list(path::AbstractString)
    entries = GPRunEntry[]
    for run in TOML.parsefile(path)["runs"]
        entry = (; stem = String(run["stem"]), class = String(run["class"]), plant = String(run["plant"]), policy = String(run["policy"]))
        entry.class in GP_RUN_CLASSES ||
            throw(ArgumentError("run list $path: run $(entry.stem) has class $(repr(entry.class)), not training or test"))
        any(e -> e.stem == entry.stem, entries) && throw(ArgumentError("run list $path lists run $(entry.stem) twice"))
        push!(entries, entry)
    end
    return entries
end

"""
    gp_run_info(directory::AbstractString, entries::AbstractVector{<:NamedTuple}) -> GPRunInfo

The run directory `directory` with its entry of the run list `entries`, matched by stem:
the run's `provenance.toml` `run_label` without its replicate suffix `-r<n>`. Throws,
naming the directory, if the run did not finish (no `end_time`), its stem is not in
`entries`, or the class in its stem (`_training_r` or `_test_r`) is not the entry's.
"""
function gp_run_info(directory::AbstractString, entries::AbstractVector{<:NamedTuple})
    run_id = basename(normpath(directory))
    provenance = TOML.parsefile(joinpath(directory, "provenance.toml"))
    haskey(provenance, "end_time") || throw(ArgumentError("run $run_id did not finish: provenance.toml has no end_time"))
    label = String(provenance["run_label"])
    stem = replace(label, r"-r\d+$" => "")
    index = findfirst(e -> e.stem == stem, entries)
    index === nothing && throw(ArgumentError("run $run_id: stem $stem (run_label $label) is not in the run list"))
    entry = entries[index]
    m = match(r"_(training|test)_r\d+$", stem)
    m === nothing && throw(ArgumentError("run $run_id: stem $stem names no class"))
    m.captures[1] == entry.class || throw(
        ArgumentError("run $run_id: stem $stem says class $(m.captures[1]), the run list says $(entry.class)"),
    )
    return GPRunInfo(run_id, String(directory), stem, entry.class, entry.plant, entry.policy)
end

"""
    gp_table(directory::AbstractString, file::AbstractString) -> Vector{Dict{String, String}}

The rows of the CSV file `file` of a run directory, keyed by column. Throws, naming the
run and the file, if its last line is incomplete (a run killed while appending).
"""
function gp_table(directory::AbstractString, file::AbstractString)
    output = read_output(joinpath(directory, file))
    output.incomplete &&
        throw(ArgumentError("run $(basename(normpath(directory))): the last line of $file is incomplete"))
    header = split(first(output.lines), ',')
    return [Dict{String, String}(zip(header, split(line, ','))) for line in output.lines[2:end]]
end

"""
    gp_bool(text::AbstractString) -> Bool

A `true` or `false` cell of a run's CSV output.
"""
gp_bool(text::AbstractString) = text == "true" ? true : text == "false" ? false :
    throw(ArgumentError("not a Boolean cell: $(repr(text))"))

"""
    gp_number(row::AbstractDict, name::AbstractString) -> Float64

The column `name` of a CSV row as a number.
"""
gp_number(row::AbstractDict, name::AbstractString) = parse(Float64, row[name])

"""
    gp_samples(info::GPRunInfo) -> Vector{GPSample{Float64}}

The samples of a run (PSE GP plan, Sec. 3): the rows of `points.csv` with
`admissible = true` and `warmup = false`, in file order, each with its cycle's committed
decision and outcomes, and the previous cycle's Pu and decision, from `cycles.csv`.
Throws, naming the run, if a selected point's cycle or the cycle before it is not in
`cycles.csv`.
"""
function gp_samples(info::GPRunInfo)
    points = gp_table(info.directory, "points.csv")
    cycles = Dict(parse(Int, row["cycle"]) => row for row in gp_table(info.directory, "cycles.csv"))
    samples = GPSample{Float64}[]
    for row in points
        (gp_bool(row["admissible"]) && !gp_bool(row["warmup"])) || continue
        cycle = parse(Int, row["cycle"])
        haskey(cycles, cycle) || throw(ArgumentError("run $(info.run_id): cycle $cycle of points.csv is not in cycles.csv"))
        c = cycles[cycle]
        haskey(cycles, cycle - 1) ||
            throw(ArgumentError("run $(info.run_id): cycle $(cycle - 1), before cycle $cycle, is not in cycles.csv"))
        b = cycles[cycle - 1]
        num = gp_number
        push!(
            samples, GPSample(
                info.run_id, cycle, parse(Int, row["point"]), row["label"], num(row, "tau_s"), num(row, "y_feed"),
                num(row, "v_feed_m_s"), num(row, "N_bed_CO2_gas_mol"), num(row, "N_bed_CO2_adsorbed_mol"),
                num(row, "T_mean_K"), num(row, "T_w_mean_K"), num(c, "t_ads_committed_s"), num(c, "P_I_committed_Pa"),
                num(c, "Pu"), num(c, "Re"), num(c, "beta"), num(b, "Pu"), num(b, "t_ads_committed_s"),
                num(b, "P_I_committed_Pa"),
            ),
        )
    end
    return samples
end

"""
    shuffled_indices(n::Integer, rng::StableRNG) -> Vector{Int}

A random permutation of 1:n by the Fisher-Yates shuffle, drawing from `rng`.
"""
function shuffled_indices(n::Integer, rng::StableRNG)
    order = collect(1:n)
    for j in n:-1:2
        i = rand(rng, 1:j)
        order[i], order[j] = order[j], order[i]
    end
    return order
end

"""
    cycle_groups(samples::AbstractVector{<:GPSample}) -> Vector{Vector{Int}}

The indices of `samples` grouped by (run, cycle), groups in order of first appearance and
indices in order within a group.
"""
function cycle_groups(samples::AbstractVector{<:GPSample})
    position = Dict{Tuple{String, Int}, Int}()
    groups = Vector{Int}[]
    for (i, s) in pairs(samples)
        key = (s.run_id, s.cycle)
        g = get!(position, key) do
            push!(groups, Int[])
            length(groups)
        end
        push!(groups[g], i)
    end
    return groups
end

"""
    thin_samples(samples::AbstractVector{<:GPSample}, k::Integer, rng::StableRNG) -> Vector

At most `k` samples of each (run, cycle), chosen at random without replacement among its
samples; all of them where a cycle has `k` or fewer (PSE GP plan, question 5). Cycles in
order of first appearance, chosen samples in their original order within a cycle.
"""
function thin_samples(samples::AbstractVector{<:GPSample}, k::Integer, rng::StableRNG)
    k >= 1 || throw(ArgumentError("k = $k samples per cycle; at least 1 is needed"))
    chosen = eltype(samples)[]
    for group in cycle_groups(samples)
        picks = length(group) <= k ? group : sort(group[shuffled_indices(length(group), rng)[1:k]])
        append!(chosen, samples[picks])
    end
    return chosen
end

"""
    sample_keys_csv(samples::AbstractVector{<:GPSample}) -> String

The keys of `samples` as CSV text, header `run_id,cycle,point`, one line per sample.
"""
function sample_keys_csv(samples::AbstractVector{<:GPSample})
    io = IOBuffer()
    println(io, "run_id,cycle,point")
    foreach(s -> println(io, s.run_id, ',', s.cycle, ',', s.point), samples)
    return String(take!(io))
end

"""
    validation_split(entries::AbstractVector{<:NamedTuple}, counts::AbstractDict, default_count::Integer, rng::StableRNG) -> Vector{String}

The stems of the validation runs (PSE GP plan, question 4 (a)): for each plant and policy
of the training runs of `entries`, `counts[plant]` runs (or `default_count` for a plant
not in `counts`) drawn at random from that group's stems in sorted order. Groups are taken
in sorted (plant, policy) order. Throws if a group has fewer runs than its count.
Returns the stems sorted.
"""
function validation_split(entries::AbstractVector{<:NamedTuple}, counts::AbstractDict, default_count::Integer, rng::StableRNG)
    training = filter(e -> e.class == "training", entries)
    validation = String[]
    for (plant, policy) in sort!(unique([(e.plant, e.policy) for e in training]))
        stems = sort!([e.stem for e in training if e.plant == plant && e.policy == policy])
        n = Int(get(counts, plant, default_count))
        n <= length(stems) ||
            throw(ArgumentError("plant $plant, policy $policy: $n validation runs asked, $(length(stems)) training runs"))
        append!(validation, stems[shuffled_indices(length(stems), rng)[1:n]])
    end
    return sort!(validation)
end

"""
    in_band(y::Real, band::Tuple{Real, Real}) -> Bool

Whether `y` lies in the open interval `band[1] < y < band[2]` (training-data plan, B4).
"""
in_band(y::Real, band::Tuple{Real, Real}) = band[1] < y < band[2]

"""
    decision_states(samples::AbstractVector{<:GPSample}, infos::AbstractVector{GPRunInfo}, band::Tuple{Real, Real}, range::Tuple{Real, Real}, t_solve::Real, n_in::Integer, n_out::Integer, spacing::Integer, rng::StableRNG) -> Vector

The states of the single decisions (PSE GP plan, question 9; test list 6, questions 2 and
9): from the decision points of the test runs of `infos` only that are admissible at the
study's solve time `t_solve` (s), committed t_ads >= tau + t_solve, `n_in` with y_feed
(1) in the open `band` (stratum 1) and `n_out` with y_feed in the closed `range`
(stratum 2; the fitting samples' range of the fits), at most one per cycle, cycles of one
run at least `spacing` apart across both strata. Stratum 1 is drawn first and comes first
in the result. In each stratum, runs take turns in a random order, each taking its next
acceptable cycle from a random order of its cycles with a decision point in the stratum,
until the stratum is full; the point is then drawn at random among that cycle's decision
points in the stratum. Throws if a stratum cannot be filled, if `t_solve` is not finite
and >= 0, or if range[1] > range[2].
"""
function decision_states(
        samples::AbstractVector{<:GPSample}, infos::AbstractVector{GPRunInfo}, band::Tuple{Real, Real},
        range::Tuple{Real, Real}, t_solve::Real, n_in::Integer, n_out::Integer, spacing::Integer, rng::StableRNG,
    )
    isfinite(t_solve) && t_solve >= 0 || throw(ArgumentError("t_solve must be a finite time >= 0 s, got $t_solve s"))
    range[1] <= range[2] || throw(ArgumentError("range must be (min, max) of y_feed (1), got $range"))
    test_runs = sort!([i.run_id for i in infos if i.class == "test"])
    candidates = filter(s -> s.label == "decision" && s.run_id in test_runs && s.t_ads_s >= s.tau_s + t_solve, samples)
    used = Dict(r => Int[] for r in test_runs)
    chosen = eltype(samples)[]
    for (inside, n) in ((true, n_in), (false, n_out))
        stratum = filter(s -> inside ? in_band(s.y_feed, band) : range[1] <= s.y_feed <= range[2], candidates)
        queues = Dict(r => unique(s.cycle for s in stratum if s.run_id == r) for r in test_runs)
        for r in test_runs
            queues[r] = queues[r][shuffled_indices(length(queues[r]), rng)]
        end
        turn = test_runs[shuffled_indices(length(test_runs), rng)]
        taken = 0
        while taken < n
            progressed = false
            for r in turn
                taken == n && break
                while !isempty(queues[r])
                    cycle = popfirst!(queues[r])
                    all(c -> abs(c - cycle) >= spacing, used[r]) || continue
                    points = filter(s -> s.run_id == r && s.cycle == cycle, stratum)
                    push!(chosen, points[rand(rng, 1:length(points))])
                    push!(used[r], cycle)
                    taken += 1
                    progressed = true
                    break
                end
            end
            progressed || throw(ArgumentError("only $taken of $n states found $(inside ? "inside the band $band" : "inside the range $range")"))
        end
    end
    return chosen
end

"""
    run_orders(run_ids::AbstractVector{<:AbstractString}, k::Integer, rng::StableRNG) -> Vector{Vector{String}}

`k` distinct random orders of `run_ids` (PSE GP plan, question 4 (b)); an order equal to
an earlier one is drawn again. Throws if fewer than `k` orders exist.
"""
function run_orders(run_ids::AbstractVector{<:AbstractString}, k::Integer, rng::StableRNG)
    k <= factorial(big(length(run_ids))) || throw(ArgumentError("$k distinct orders of $(length(run_ids)) runs asked"))
    orders = Vector{String}[]
    while length(orders) < k
        order = String.(run_ids[shuffled_indices(length(run_ids), rng)])
        order in orders || push!(orders, order)
    end
    return orders
end

"""
    learning_curve_cycles(cycles::AbstractDict, order::AbstractVector{<:AbstractString}, n::Integer) -> Vector{Tuple{String, Int}}

The first `n` (run, cycle) pairs of the runs in `order`, each run's cycles `cycles[run]`
taken in increasing order before the next run's (PSE GP plan, question 4 (b)). Throws if
the runs hold fewer than `n` cycles.
"""
function learning_curve_cycles(cycles::AbstractDict, order::AbstractVector{<:AbstractString}, n::Integer)
    pairs_ = [(String(r), Int(c)) for r in order for c in sort(collect(cycles[r]))]
    n <= length(pairs_) || throw(ArgumentError("$n cycles asked, the runs hold $(length(pairs_))"))
    return pairs_[1:n]
end
