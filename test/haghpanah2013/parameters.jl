# Tests P1-P8 of docs/plans/haghpanah2013-reproduction-a2-tests.md: the parameter structs
# of the haghpanah2013 case against the signed rows of spec Secs. 8.1-8.6, the reference
# and derived values of Secs. 8.2 and 8.4, departures (decision 9) and validation at the
# public boundary. The spec is only read; nothing is written. P9 (X1 plan, decision M9)
# checks the gas density of Eq. (54) and the heat Péclet number Pe_h of SI Table 1.
using ForwardDiff: ForwardDiff
using Mocca: Mocca

@isdefined(haghpanah2013_fixtures) || include("fixtures.jl")

const HAGHPANAH2013_SPEC_PATH = joinpath(ROOT, "docs", "specs", "haghpanah2013.md")

# Spec Symbol cell -> one entry per value in the SI value cell (two for a range row
# "a → b"), each a list of (group, field, index) the value must equal. Index 0 marks a
# scalar field, 1 and 2 the (CO2, N2) entries of a tuple. Group :accessor names an
# unexported accessor of the whole parameter set (P_0, T_0, v_0, q_s0; Table 3, U6, E1).
# r_p and D_m of Table 3 are the inputs of both the bed (Eqs. 6, 42) and the LDF model
# (Eqs. 40, 41), held apart by decision 9.
const SPEC_PARAMETER_FIELDS = Dict{String, Vector{Vector{Tuple{Symbol, Symbol, Int}}}}(
    # Sec. 8.1, Table 2
    raw"$b_{0,CO_2}$" => [[(:isotherm, :b_0, 1)]],
    raw"$b_{0,N_2}$" => [[(:isotherm, :b_0, 2)]],
    raw"$d_{0,CO_2}$" => [[(:isotherm, :d_0, 1)]],
    raw"$d_{0,N_2}$" => [[(:isotherm, :d_0, 2)]],
    raw"$\Delta U_{b,CO_2}$" => [[(:isotherm, :ΔU_b, 1)]],
    raw"$\Delta U_{b,N_2}$" => [[(:isotherm, :ΔU_b, 2)]],
    raw"$\Delta U_{d,CO_2}$" => [[(:isotherm, :ΔU_d, 1)]],
    raw"$\Delta U_{d,N_2}$" => [[(:isotherm, :ΔU_d, 2)]],
    raw"$q_{sb,CO_2}$" => [[(:isotherm, :q_sb, 1)]],
    raw"$q_{sb,N_2}$" => [[(:isotherm, :q_sb, 2)]],
    raw"$q_{sd,CO_2}$" => [[(:isotherm, :q_sd, 1)]],
    raw"$q_{sd,N_2}$" => [[(:isotherm, :q_sd, 2)]],
    # Sec. 8.2, Table 3
    raw"$L$" => [[(:column, :L, 0)]],
    raw"$r_{in}$" => [[(:column, :r_in, 0)]],
    raw"$r_{out}$" => [[(:column, :r_out, 0)]],
    raw"$\varepsilon$" => [[(:column, :ε, 0)]],
    raw"$\varepsilon_p$" => [[(:ldf, :ε_p, 0)]],
    raw"$r_p$" => [[(:column, :r_p, 0), (:ldf, :r_p, 0)]],
    raw"$\tau'$" => [[(:ldf, :τ_tort, 0)]],
    raw"$\rho_s$" => [[(:column, :ρ_s, 0)]],
    raw"$\rho_w$" => [[(:column, :ρ_w, 0)]],
    raw"$C_{p,g}$" => [[(:column, :C_pg, 0)]],
    raw"$C_{p,a}$" => [[(:column, :C_pa, 0)]],
    raw"$C_{p,s}$" => [[(:column, :C_ps, 0)]],
    raw"$C_{p,w}$" => [[(:column, :C_pw, 0)]],
    raw"$\mu$" => [[(:column, :μ, 0)]],
    raw"$D_m$" => [[(:column, :D_m, 0), (:ldf, :D_m, 0)]],
    raw"$K_z$" => [[(:column, :K_z, 0)]],
    raw"$K_w$" => [[(:column, :K_w, 0)]],
    raw"$h_{in}$" => [[(:column, :h_in, 0)]],
    raw"$h_{out}$" => [[(:column, :h_out, 0)]],
    raw"$R$" => [[(:column, :R, 0)]],
    raw"$v_{feed}$" => [[(:operating, :v_feed, 0)]],
    raw"$T_{feed}$" => [[(:column, :T_feed, 0)]],
    raw"$T_a$" => [[(:column, :T_a, 0)]],
    raw"$P_H$" => [[(:operating, :P_H, 0)]],
    raw"$P_0$" => [[(:accessor, :P_0, 0)]],
    raw"$T_0$" => [[(:accessor, :T_0, 0)]],
    raw"$v_0$" => [[(:accessor, :v_0, 0)]],
    raw"$q_{s,0}$" => [[(:accessor, :q_s0, 0)]],
    # Sec. 8.3, Table 3 remaining entries and energy constants
    raw"$P_f$" => [[(:energy, :P_f, 0)]],
    raw"$\gamma$" => [[(:energy, :γ, 0)]],
    raw"$\eta$" => [[(:energy, :η, 0)]],
    raw"$P_I$" => [[(:operating, :P_I, 0)]],
    raw"$P_L$" => [[(:operating, :P_L, 0)]],
    raw"$P_{atm}$" => [[(:energy, :P_atm, 0)]],
    "—" => [[(:energy, :P_discharge, 0)]],
    # Sec. 8.5, Table 4
    raw"$t_{press}$" => [[(:operating, :t_press, 0)]],
    raw"$y_{feed,CO_2}$" => [[(:operating, :y_feed, 0)]],
    raw"$\lambda$" => [[(:operating, :λ, 0)]],
    raw"$P_L \to P_H$" => [[(:operating, :P_L, 0)], [(:operating, :P_H, 0)]],
    raw"$t_{ads}$" => [[(:operating, :t_ads, 0)]],
    raw"$t_{bd}$" => [[(:operating, :t_bd, 0)]],
    raw"$P_H \to P_I$" => [[(:operating, :P_H, 0)], [(:operating, :P_I, 0)]],
    raw"$t_{evac}$" => [[(:operating, :t_evac, 0)]],
    raw"$P_I \to P_L$" => [[(:operating, :P_I, 0)], [(:operating, :P_L, 0)]],
)

# Struct fields with no row in Secs. 8.1-8.5: the constants of spec 12.4 M4 and M6,
# checked where they are used (tests M6, M7).
const PARAMETER_FIELDS_OUTSIDE_SECS_8_1_TO_8_5 = Set(
    [
        (:energy, :M_CO2, 0), (:energy, :P_plant, 0),
        (:energy, :m_dot_CO2_emitted, 0), (:energy, :capture_fraction, 0),
    ]
)

"""
    markdown_table_cells(line::AbstractString) -> Vector{String}

The stripped cells of one Markdown table row `| a | b | ... |`.
"""
function markdown_table_cells(line::AbstractString)
    row = strip(line)
    (startswith(row, "|") && endswith(row, "|")) ||
        error("not a Markdown table row: $(repr(line))")
    return [String(strip(cell)) for cell in split(chop(row; head = 1, tail = 1), '|')]
end

"""
    spec_tables_between(path::AbstractString, first_section::AbstractString, end_section::AbstractString) -> Vector{NamedTuple}

The Markdown tables of the file at `path` from the heading `### first_section` up to, not
including, the heading `### end_section`. One entry per table, `(; heading, header, rows)`:
the `###` heading line the table sits under, its header cells and its body rows as cell
vectors. Errors if a heading is missing, a separator row is malformed or a row has a cell
count other than the header's.
"""
function spec_tables_between(
        path::AbstractString, first_section::AbstractString, end_section::AbstractString,
    )
    lines = readlines(path)
    start = findfirst(startswith("### $first_section "), lines)
    stop = findfirst(startswith("### $end_section "), lines)
    (start === nothing || stop === nothing || stop <= start) &&
        error("headings ### $first_section and ### $end_section not found in order in $path")
    tables = NamedTuple{(:heading, :header, :rows), Tuple{String, Vector{String}, Vector{Vector{String}}}}[]
    heading = lines[start]
    k = start
    while k < stop
        if startswith(lines[k], "### ")
            heading = lines[k]
            k += 1
        elseif startswith(lines[k], "|")
            block = Vector{String}[]
            while k < stop && startswith(lines[k], "|")
                push!(block, markdown_table_cells(lines[k]))
                k += 1
            end
            length(block) >= 2 && all(cell -> occursin(r"^:?-+:?$", cell), block[2]) ||
                error("table under $(repr(heading)) has no separator row")
            header = block[1]
            rows = block[3:end]
            for row in rows
                length(row) == length(header) ||
                    error("row $(repr(row)) under $(repr(heading)) has $(length(row)) cells, header $(length(header))")
            end
            push!(tables, (; heading, header, rows))
        else
            k += 1
        end
    end
    return tables
end

"""
    table_column(table::NamedTuple, name::AbstractString) -> Int

The index of the header cell `name` of a table from `spec_tables_between`; errors if absent.
"""
function table_column(table::NamedTuple, name::AbstractString)
    index = findfirst(==(name), table.header)
    index === nothing && error("table under $(repr(table.heading)) has no column $(repr(name))")
    return index
end

"""
    parse_spec_si_value(cell::AbstractString) -> Vector{Float64}

The numbers of a spec "SI value" cell, read strictly: a number (`8.65e-7`, with `−` as
minus), `printed = number` (the number after `=`), `number (note)` (the leading number) or
a range `number → number` (both, in order). Errors on any other form.
"""
function parse_spec_si_value(cell::AbstractString)
    pattern = r"^(?:[^=]*=\s*)?([-−]?\d+(?:\.\d+)?(?:e[-+]?\d+)?)(?:\s+\([^()]*\))?$"
    values = Float64[]
    for part in split(cell, "→")
        m = match(pattern, strip(part))
        m === nothing && error("SI value cell $(repr(cell)) is not a number, `a = number`, `number (note)` or `number → number`")
        push!(values, parse(Float64, replace(m[1], '−' => '-')))
    end
    return values
end

"""
    parameter_entry(p::Haghpanah2013Parameters, target::Tuple{Symbol, Symbol, Int}) -> Real

The value `target = (group, field, index)` names in `p`: the scalar field `p.group.field`
for index 0, entry `index` of the tuple field otherwise, and for group `:accessor` the
unexported accessor `field` applied to `p`.
"""
function parameter_entry(p::Haghpanah2013Parameters, target::Tuple{Symbol, Symbol, Int})
    group, field, index = target
    group == :accessor && return getproperty(CO2CaptureAdsorptionModels, field)(p)
    value = getfield(getfield(p, group), field)
    return index == 0 ? value : value[index]
end

"""
    parameter_entries(p::Haghpanah2013Parameters) -> Set{Tuple{Symbol, Symbol, Int}}

Every (group, field, index) of `p`'s groups: index 0 for a scalar field, 1 and 2 for the
entries of a tuple field.
"""
function parameter_entries(p::Haghpanah2013Parameters)
    entries = Set{Tuple{Symbol, Symbol, Int}}()
    for group in fieldnames(typeof(p))
        values = getfield(p, group)
        for field in fieldnames(typeof(values))
            value = getfield(values, field)
            if value isa Tuple
                foreach(index -> push!(entries, (group, field, index)), eachindex(value))
            else
                push!(entries, (group, field, 0))
            end
        end
    end
    return entries
end

"""
    axial_dispersion_eq42(p::Haghpanah2013Parameters) -> Real

D_L = 0.7 D_m + 0.5 v_0 d_p in m² s⁻¹, written here from the spec with the bed's D_m and
d_p = 2 r_p (Sec. 8.4) and v_0 = v_feed (Table 3). Ref: [haghpanah2013, Eq. (42)]
"""
function axial_dispersion_eq42(p::Haghpanah2013Parameters)
    return 0.7 * p.column.D_m + 0.5 * p.operating.v_feed * (2 * p.column.r_p)
end

"""
    rebuilt_with(x::Any, field::Symbol, value::Real) -> Any

A call of the positional constructor of `x`'s struct type (its name without type
parameters) with the field values of `x` in field order, `field` replaced by `value`.
"""
function rebuilt_with(x::Any, field::Symbol, value::Real)
    constructor = Base.typename(typeof(x)).wrapper
    return constructor((name == field ? value : getfield(x, name) for name in fieldnames(typeof(x)))...)
end

"""
    thrown_by(thunk::Function) -> Union{Exception, Nothing}

The exception `thunk()` throws, or `nothing` if it returns.
"""
function thrown_by(thunk::Function)
    try
        thunk()
    catch err
        return err
    end
    return nothing
end

@testset "P1: parameter structs equal the SI values of the signed rows of spec Secs. 8.1-8.5 [haghpanah2013, Tables 2-4]" begin
    p = haghpanah2013_parameters()
    tables = spec_tables_between(HAGHPANAH2013_SPEC_PATH, "8.1", "8.6")
    with_values = filter(table -> "SI value" in table.header, tables)
    without_values = filter(table -> !("SI value" in table.header), tables)

    # No silent skips: the only table without an SI value column is 8.4, whose derived
    # values P2 checks; its rows must be signed as well.
    @test [table.heading for table in without_values] == ["### 8.4 Derived values"]
    for table in without_values
        symbol, verified = table_column(table, "Symbol"), table_column(table, "Verified")
        @test Set(row[symbol] for row in table.rows) == Set([raw"$d_p$", raw"$A$", raw"$y_{N_2,feed}$"])
        @test all(row -> occursin("DM ", row[verified]), table.rows)
    end

    rows = [
        (;
            heading = table.heading, symbol = row[table_column(table, "Symbol")],
            si_value = row[table_column(table, "SI value")], verified = row[table_column(table, "Verified")],
        )
            for table in with_values for row in table.rows
    ]
    @test Set(row.symbol for row in rows) == Set(keys(SPEC_PARAMETER_FIELDS))

    @testset "$(row.symbol) ($(row.heading))" for row in rows
        @test occursin("DM ", row.verified)
        targets = get(SPEC_PARAMETER_FIELDS, row.symbol, nothing)
        @test targets !== nothing
        if targets !== nothing
            parsed = parse_spec_si_value(row.si_value)
            @test length(parsed) == length(targets)
            for (value, fields) in zip(parsed, targets), target in fields
                @test parameter_entry(p, target) == value
            end
        end
    end

    # Every field of the structs is covered by a row, or is one of the M4/M6 constants.
    mapped = Set(
        target for targets in values(SPEC_PARAMETER_FIELDS)
            for fields in targets for target in fields if target[1] != :accessor
    )
    @test union(mapped, PARAMETER_FIELDS_OUTSIDE_SECS_8_1_TO_8_5) == parameter_entries(p)
    @test isempty(intersect(mapped, PARAMETER_FIELDS_OUTSIDE_SECS_8_1_TO_8_5))
end

@testset "P2: reference and derived values follow their rules [haghpanah2013, Secs. 8.2, 8.4, U6, E1]" begin
    p = haghpanah2013_parameters()
    (; isotherm, column, operating) = p
    @test CO2CaptureAdsorptionModels.P_0(p) == operating.P_H
    @test CO2CaptureAdsorptionModels.T_0(p) == column.T_feed
    @test CO2CaptureAdsorptionModels.v_0(p) == operating.v_feed
    @test CO2CaptureAdsorptionModels.q_s0(p) == isotherm.q_sb[2]
    # Doubling is exact in binary floating point.
    @test CO2CaptureAdsorptionModels.d_p(column) == 2 * column.r_p
    # One product with π: rtol 1e-15 (about 1 ulp) allows another rounding order.
    @test CO2CaptureAdsorptionModels.A(column) ≈ π * column.r_in^2 rtol = 1.0e-15
    # One correctly rounded subtraction has a single result.
    @test CO2CaptureAdsorptionModels.y_N2_feed(operating) == 1 - operating.y_feed

    # The base case has P_H = P_atm = P_f, T_feed = T_a and v_feed = 1 m/s; these departures
    # separate each pair, so a reference value read from the wrong field fails.
    q, _ = apply_departures(p, [(:operating, :P_H) => 2.0, (:column, :T_feed) => 1.1, (:operating, :v_feed) => 0.5])
    @test q.operating.P_H != q.energy.P_atm && q.operating.P_H != q.energy.P_f
    @test q.column.T_feed != q.column.T_a
    @test q.operating.v_feed != 1
    @test CO2CaptureAdsorptionModels.P_0(q) == q.operating.P_H
    @test CO2CaptureAdsorptionModels.P_0(q) != q.energy.P_atm
    @test CO2CaptureAdsorptionModels.T_0(q) == q.column.T_feed
    @test CO2CaptureAdsorptionModels.T_0(q) != q.column.T_a
    @test CO2CaptureAdsorptionModels.v_0(q) == q.operating.v_feed
end

@testset "P3: apply_departures changes only the named input and records it [haghpanah2013, decision 9]" begin
    p = haghpanah2013_parameters()

    unchanged, none = apply_departures(p, Pair[])
    @test unchanged == p
    @test isempty(none)

    changed, departures = apply_departures(p, [(:ldf, :D_m) => 2.0])
    @test changed.ldf.D_m == 2 * p.ldf.D_m
    for target in parameter_entries(p)
        target == (:ldf, :D_m, 0) && continue
        @test parameter_entry(changed, target) == parameter_entry(p, target)
    end
    @test length(departures) == 1
    departure = only(departures)
    @test departure.input == (:ldf, :D_m)
    @test departure.spec_value == p.ldf.D_m
    @test departure.factor == 2.0
    @test p == haghpanah2013_parameters()
    # D_L of Eq. (42) takes the bed's D_m, not the LDF model's.
    @test axial_dispersion_eq42(changed) == axial_dispersion_eq42(p)
end

@testset "P4: invalid inputs are refused with the field, the value and its SI unit [julia-code rule]" begin
    p = haghpanah2013_parameters()
    # (group, field, SI unit as in the spec's SI unit column, values to refuse)
    cases = vcat(
        [(:column, field, "m", (0.0, -1.0)) for field in (:L, :r_in, :r_out, :r_p)],
        [(:ldf, :r_p, "m", (0.0, -1.0))],
        [(:column, field, "kg m⁻³", (0.0, -1.0)) for field in (:ρ_s, :ρ_w)],
        [(:operating, field, "Pa", (0.0, -1.0)) for field in (:P_H, :P_I, :P_L)],
        [(:energy, field, "Pa", (0.0, -1.0)) for field in (:P_f, :P_atm, :P_discharge)],
        [(:column, :ε, "", (0.0, 1.0, -0.1, 1.5)), (:ldf, :ε_p, "", (0.0, 1.0, -0.1, 1.5))],
    )
    @testset "$group.$field = $bad" for (group, field, unit, bads) in cases, bad in bads
        err = thrown_by(() -> rebuilt_with(getfield(p, group), field, bad))
        @test err isa ArgumentError
        message = err === nothing ? "" : sprint(showerror, err)
        @test occursin(Regex("\\b" * string(field) * "\\b"), message)
        @test occursin(isempty(unit) ? string(bad) : "$bad $unit", message)
    end

    # A gas like haghpanah2013_gas(p) with its components in the wrong order, (N2, CO2):
    # the molar masses reversed with the names; the thermodynamics (C_pg for both
    # components) and the mixture's viscosity, density and diffusivity as in the base gas.
    base_gas = haghpanah2013_gas(p)
    reversed_gas = Mocca.Gas(
        reverse(base_gas.names); molar_masses = reverse(base_gas.molar_masses),
        thermodynamics = base_gas.thermodynamics, transport = base_gas.transport,
        viscosity = base_gas.viscosity, density = base_gas.density, diffusivity = base_gas.diffusivity,
    )
    @test reversed_gas.names == ["N2", "CO2"]
    (; ncells, bt_duration, max_dt) = HAGHPANAH2013_NUMERICS
    builders = (
        "breakthrough_process" => () -> breakthrough_process(p; ncells, duration = bt_duration, max_dt, gas = reversed_gas),
        "cycle_process" => () -> cycle_process(p; ncells, max_dt, gas = reversed_gas),
    )
    @testset "$label refuses the component order (N2, CO2)" for (label, build) in builders
        err = thrown_by(build)
        @test err isa ArgumentError
        message = err === nothing ? "" : sprint(showerror, err)
        # The names found, in their order: N2, then CO2 after at most a quote and a separator.
        @test occursin(r"N2\W{1,4}CO2", message)
    end
end

@testset "P5: table6_operating gives the signed Table 6 rows in SI, t_press = 20 s [haghpanah2013, Table 6 (8.6), A4, Table 4]" begin
    tables = spec_tables_between(HAGHPANAH2013_SPEC_PATH, "8.6", "8.7")
    @test length(tables) == 1
    table = only(tables)
    column(name::AbstractString) = table_column(table, name)
    cell(row::AbstractVector, name::AbstractString) = parse(Float64, row[column(name)])
    base = haghpanah2013_parameters().operating
    bar = 1.0e5   # spec 8.6: "bar × 1.0e5 = Pa"
    @test length(table.rows) == 7
    @testset "$(row[column("Case")])" for row in table.rows
        @test occursin("DM ", row[column("Verified")])
        m = match(r"^\$P_L\$ = (\d+(?:\.\d+)?) bar$", row[column("Case")])
        @test m !== nothing
        m === nothing && continue
        P_L = parse(Float64, m[1]) * bar
        if m[1] == "0.005"
            # Below Mocca's pressure floor (D006); its refusal is checked in P6.
            @test_throws ArgumentError table6_operating(P_L)
            continue
        end
        op = table6_operating(P_L)
        @test op.t_ads == cell(row, raw"$t_{ads}$ [s]")
        @test op.t_bd == cell(row, raw"$t_{bd}$ [s]")
        @test op.t_evac == cell(row, raw"$t_{evac}$ [s]")
        @test op.v_feed == cell(row, raw"$v_{feed}$ [m s⁻¹]")
        # rtol 1e-15: one rounding in the × 1e5 conversion (0.07 bar and 9.04 bar are inexact).
        @test isapprox(op.P_L, P_L; rtol = 1.0e-15)
        @test isapprox(op.P_I, cell(row, raw"$P_I$ [bar]") * bar; rtol = 1.0e-15)
        @test isapprox(op.P_H, cell(row, raw"$P_H$ [bar]") * bar; rtol = 1.0e-15)
        @test op.t_press == 20.0   # A4: t_press "fixed at 20 s" (p. 4259)
        @test op.y_feed == base.y_feed
        @test op.λ == base.λ
    end
end

@testset "P6: table6_operating refuses a P_L that is not a Table 6 row, and the row below the pressure floor [julia-code rule; D006]" begin
    err = thrown_by(() -> table6_operating(4000.0))
    @test err isa ArgumentError
    message = err === nothing ? "" : sprint(showerror, err)
    @test occursin("4000.0 Pa", message)

    err = thrown_by(() -> table6_operating(500.0))
    @test err isa ArgumentError
    message = err === nothing ? "" : sprint(showerror, err)
    @test occursin("D006", message)
end

@testset "P7: a Table 6 parameter set keeps the base case outside the operating group [haghpanah2013, Secs. 8.2, 8.6]" begin
    base = haghpanah2013_parameters()
    op = table6_operating(3000.0)
    p = haghpanah2013_parameters(op)
    for group in (:isotherm, :column, :ldf, :energy)
        @test getfield(p, group) == getfield(base, group)
    end
    @test p.operating == op
    # Spec 8.6, row P_L = 0.03 bar: P_H = 1.76 bar, v_feed = 0.41 m s⁻¹; P_0 = P_H and
    # v_0 = v_feed (Table 3).
    @test CO2CaptureAdsorptionModels.P_0(p) == p.operating.P_H == 1.76e5
    @test CO2CaptureAdsorptionModels.v_0(p) == p.operating.v_feed == 0.41
    @test haghpanah2013_parameters(base.operating) == base
end

@testset "P8: a departure on P_discharge is refused, since no equation reads it [haghpanah2013, Sec. 8.3, Eqs. (68)-(69)]" begin
    p = haghpanah2013_parameters()
    err = thrown_by(() -> apply_departures(p, [(:energy, :P_discharge) => 2.0]))
    @test err isa ArgumentError
    message = err === nothing ? "" : sprint(showerror, err)
    @test occursin("P_discharge", message)
    @test occursin("P_atm", message)

    changed, departures = apply_departures(p, [(:energy, :P_atm) => 2.0])
    @test changed.energy.P_atm == 2 * p.energy.P_atm
    @test length(departures) == 1
end

@testset "PI38 (a), (b): a departure on one component of an isotherm pair changes that component only [decision 9; docs/plans/mpc-interface-and-training-data.md question 9]" begin
    p = haghpanah2013_parameters()
    components = CO2CaptureAdsorptionModels.COMPONENTS
    @test components == (:CO2, :N2)
    @test String.(components) == CO2CaptureAdsorptionModels.COMPONENT_NAMES

    # Every allowed (field, component) whose stated value is not zero, one at a time.
    cases = [(:b_0, 1), (:b_0, 2), (:d_0, 1), (:q_sb, 1), (:q_sd, 1)]
    for (field, index) in cases
        changed, departures = apply_departures(p, [(:isotherm, field, components[index]) => 1.1])
        @test parameter_entry(changed, (:isotherm, field, index)) == 1.1 * parameter_entry(p, (:isotherm, field, index))
        for target in parameter_entries(p)
            target == (:isotherm, field, index) && continue
            @test parameter_entry(changed, target) == parameter_entry(p, target)
        end
        departure = only(departures)
        @test departure.input == (:isotherm, field)
        @test departure.component == components[index]
        @test departure.spec_value == parameter_entry(p, (:isotherm, field, index))
        @test departure.factor == 1.1
    end
    @test p == haghpanah2013_parameters()

    # Both components of one field are two entries, each with its own factor, beside a
    # scalar departure; the records keep the order of the changes.
    changes = [(:isotherm, :b_0, :N2) => 0.5, (:ldf, :D_m) => 2.0, (:isotherm, :b_0, :CO2) => 1.1]
    changed, departures = apply_departures(p, changes)
    @test changed.isotherm.b_0 == (1.1 * p.isotherm.b_0[1], 0.5 * p.isotherm.b_0[2])
    @test changed.ldf.D_m == 2 * p.ldf.D_m
    for target in parameter_entries(p)
        target in ((:isotherm, :b_0, 1), (:isotherm, :b_0, 2), (:ldf, :D_m, 0)) && continue
        @test parameter_entry(changed, target) == parameter_entry(p, target)
    end
    @test [(d.input, d.component) for d in departures] ==
        [((:isotherm, :b_0), :N2), ((:ldf, :D_m), nothing), ((:isotherm, :b_0), :CO2)]
    @test [d.spec_value for d in departures] == [p.isotherm.b_0[2], p.ldf.D_m, p.isotherm.b_0[1]]
    @test [d.factor for d in departures] == [0.5, 2.0, 1.1]

    # The number type follows the factor, on the changed component and on the others.
    big_changed, big_departures = apply_departures(p, [(:isotherm, :b_0, :CO2) => big"1.1"])
    @test big_changed.isotherm.b_0 isa NTuple{2, BigFloat}
    @test big_changed.isotherm.b_0 == (big"1.1" * p.isotherm.b_0[1], p.isotherm.b_0[2])
    @test only(big_departures) isa Departure{BigFloat}
    sensitivity = ForwardDiff.derivative(1.0) do factor
        first(apply_departures(p, [(:isotherm, :q_sb, :CO2) => factor])).isotherm.q_sb[1]
    end
    @test sensitivity == p.isotherm.q_sb[1]

    # A Departure built directly, as start_run accepts it.
    direct = Departure((:isotherm, :b_0, :N2), p.isotherm.b_0[2], 2)
    @test (direct.input, direct.component, direct.spec_value, direct.factor) == ((:isotherm, :b_0), :N2, p.isotherm.b_0[2], 2.0)
    @test CO2CaptureAdsorptionModels.departure_name(direct) == "isotherm.b_0.N2"
    scalar = Departure((:ldf, :D_m), p.ldf.D_m, 2.0)
    @test scalar.component === nothing
    @test CO2CaptureAdsorptionModels.departure_name(scalar) == "ldf.D_m"
    err = thrown_by(() -> Departure((:isotherm, :b_0, :H2O), 1.0, 2.0))
    @test err isa ArgumentError
    @test occursin("H2O", err === nothing ? "" : sprint(showerror, err))
end

@testset "PI38 (d): departures that name a component wrongly, move the heat of adsorption or have no effect are refused [decision 9; docs/plans/mpc-interface-and-training-data.md question 9; D002]" begin
    p = haghpanah2013_parameters()
    # The stated N2 values that make a factor ineffective (Table 2: no second site for N2).
    @test p.isotherm.d_0[2] == 0
    @test p.isotherm.q_sd[2] == 0
    @test CO2CaptureAdsorptionModels.q_s0(p) == p.isotherm.q_sb[2]
    refused = (
        "pair without a component" => ([(:isotherm, :b_0) => 1.1], ("isotherm.b_0", "component")),
        "scalar with a component" => ([(:ldf, :D_m, :CO2) => 1.1], ("ldf.D_m", "scalar")),
        "unknown component" => ([(:isotherm, :b_0, :H2O) => 1.1], ("isotherm.b_0", "H2O", "CO2, N2")),
        "component named twice" => ([(:isotherm, :b_0, :CO2) => 1.1, (:isotherm, :b_0, :CO2) => 0.9], ("isotherm.b_0.CO2", "once")),
        "ΔU_b" => ([(:isotherm, :ΔU_b, :CO2) => 1.1], ("isotherm.ΔU_b", "heat of adsorption", "D002")),
        "ΔU_d" => ([(:isotherm, :ΔU_d, :CO2) => 1.1], ("isotherm.ΔU_d", "b_0, d_0, q_sb, q_sd")),
        "ΔU_b without a component" => ([(:isotherm, :ΔU_b) => 1.1], ("isotherm.ΔU_b", "heat of adsorption", "D002")),
        "ΔU_d without a component" => ([(:isotherm, :ΔU_d) => 1.1], ("isotherm.ΔU_d", "b_0, d_0, q_sb, q_sd")),
        "negative factor" => ([(:isotherm, :b_0, :CO2) => -1.0], ("b_0", "m³ mol⁻¹")),
        "q_sb of N2, which is q_s,0" => ([(:isotherm, :q_sb, :N2) => 1.1], ("isotherm.q_sb.N2", "q_s,0")),
        "zero d_0 of N2" => ([(:isotherm, :d_0, :N2) => 1.1], ("isotherm.d_0.N2", "zero", "no effect")),
        "zero q_sd of N2" => ([(:isotherm, :q_sd, :N2) => 1.1], ("isotherm.q_sd.N2", "zero", "no effect")),
        "four-part key" => ([(:isotherm, :b_0, :CO2, :x) => 1.1], ("(group, field, component)",)),
    )
    for (label, (changes, fragments)) in refused
        err = thrown_by(() -> apply_departures(p, changes))
        @test err isa ArgumentError
        message = err === nothing ? "" : sprint(showerror, err)
        for fragment in fragments
            @test (label, fragment, occursin(fragment, message)) == (label, fragment, true)
        end
    end
end

@testset "P9: gas density of Eq. (54) and heat Péclet number Pe_h at a given inlet-face state [haghpanah2013, Eq. (54); SI Table 1; U1; X1 plan M9]" begin
    # A Table 6 row, so that P_0 = P_H, T_0 = T_feed and v_0 = v_feed are not the base
    # case's round values, at a state other than the reference one.
    p = haghpanah2013_parameters(table6_operating(7000.0))
    (; column, operating) = p
    Pbar, Tbar = 0.8, 1.25
    # Written here from the spec: ρ_g = (P_0/T_0) P̄/(R T̄) (Eq. (54)) and
    # Pe_h = ε v_0 L/(K_z/(ρ_g C_pg)) (SI Table 1), P_0 = P_H, T_0 = T_feed (Table 3).
    ρ_g = (operating.P_H / column.T_feed) * Pbar / (column.R * Tbar)
    Pe_h = column.ε * operating.v_feed * column.L / (column.K_z / (ρ_g * column.C_pg))
    # A few multiplications and divisions: rounding only.
    rtol = 1.0e-14
    @test isapprox(CO2CaptureAdsorptionModels.ρ_g(p, Pbar, Tbar), ρ_g; rtol)
    @test isapprox(CO2CaptureAdsorptionModels.Pe_h(p, Pbar, Tbar), Pe_h; rtol)
    # At the reference state P̄ = T̄ = 1, the X1 report's state (decision M9).
    @test isapprox(
        CO2CaptureAdsorptionModels.Pe_h(p, 1, 1),
        column.ε * operating.v_feed * column.L * operating.P_H * column.C_pg / (column.R * column.T_feed * column.K_z); rtol,
    )
    @test @inferred(CO2CaptureAdsorptionModels.Pe_h(p, Pbar, Tbar)) isa Float64
    # Generic in the number type: Pe_h is linear in P̄.
    @test isapprox(ForwardDiff.derivative(P -> CO2CaptureAdsorptionModels.Pe_h(p, P, Tbar), Pbar), Pe_h / Pbar; rtol)
    for (name, args) in (("Pbar", (-0.1, Tbar)), ("Pbar", (0.0, Tbar)), ("Tbar", (Pbar, 0.0)))
        value = name == "Pbar" ? args[1] : args[2]
        err = thrown_by(() -> CO2CaptureAdsorptionModels.Pe_h(p, args...))
        @test err isa ArgumentError
        err isa ArgumentError && @test occursin("$name must be positive, got $value", sprint(showerror, err))
    end
    # K_z = 0 is a valid column (no axial conduction) but has no finite Pe_h.
    no_conduction = Haghpanah2013Parameters(p.isotherm, rebuilt_with(column, :K_z, 0.0), p.ldf, operating, p.energy)
    err = thrown_by(() -> CO2CaptureAdsorptionModels.Pe_h(no_conduction, Pbar, Tbar))
    @test err isa ArgumentError
    err isa ArgumentError && @test occursin("K_z", sprint(showerror, err))
end
