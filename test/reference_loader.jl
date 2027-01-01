# Tests F1-F10 and R17 (reference_check) of docs/plans/haghpanah2013-reproduction-a1-tests.md:
# the loader for test/reference/*.toml and the scoring rules of test/reference/README.md.
# F11 is row F11 (loader) of docs/plans/mpc-official-runs-tests.md (items 7b and 4, decision 10):
# the optional field pressure_Pa.
# Synthetic files are written under mktempdir(); the real reference files are only read.
using TOML

const REQUIRED_FIELDS = (
    "id", "quantity", "conditions", "value", "unit", "rtol", "atol", "source", "obtained",
    "tolerance_basis",
)

"""
    synthetic_entry(id::AbstractString, fields::Pair...) -> Dict{String, Any}

A well-formed reference entry with every required field, overridden or extended by
`fields`.
"""
function synthetic_entry(id::AbstractString, fields::Pair...)
    entry = Dict{String, Any}(
        "id" => id, "quantity" => "CO2 purity", "conditions" => "synthetic", "value" => 2.0,
        "unit" => "1", "rtol" => 0.0, "atol" => 0.5, "source" => "none",
        "obtained" => "printed", "tolerance_basis" => "synthetic",
    )
    for (key, value) in fields
        entry[string(key)] = value
    end
    return entry
end

"""
    synthetic_file(entries::AbstractVector{<:AbstractDict}) -> String

Write a reference file with the given entries under `mktempdir()` and return its path.
"""
function synthetic_file(entries::AbstractVector{<:AbstractDict})
    path = joinpath(mktempdir(), "synthetic.toml")
    open(path, "w") do io
        TOML.print(io, Dict{String, Any}("bibkey" => "synthetic", "spec" => "docs/specs/synthetic.md", "reference" => entries))
    end
    return path
end

"""
    load_error_message(entries::AbstractVector{<:AbstractDict}) -> String

The message of the `ArgumentError` that `load_reference` throws for a file with
`entries`, or `""` if it throws nothing or another kind of error.
"""
function load_error_message(entries::AbstractVector{<:AbstractDict})
    try
        load_reference(synthetic_file(entries))
    catch caught
        return caught isa ArgumentError ? caught.msg : ""
    end
    return ""
end

"""
    entry(fields::Pair...) -> ReferenceEntry

The single entry of a synthetic file built from `synthetic_entry("e", fields...)`.
"""
entry(fields::Pair...) = only(load_reference(synthetic_file([synthetic_entry("e", fields...)])))

"""
    status(entry::ReferenceEntry, result::Any) -> ReferenceStatus

The status `reference_check` gives `result` against `entry`.
"""
status(entry::ReferenceEntry, result::Any) = reference_check(entry, result).status

@testset "F1: a well-formed file loads with the README's fields [test/reference/README.md, Format]" begin
    path = synthetic_file(
        [
            synthetic_entry("a"),
            synthetic_entry("b", "bound" => "lower", "value" => 0.9, "atol" => 0.005),
            synthetic_entry("c", "excluded" => "D006: below the pressure floor", "obtained" => "digitised"),
        ],
    )
    entries = load_reference(path)
    @test getfield.(entries, :id) == ["a", "b", "c"]
    a, b, c = entries
    @test a.quantity == "CO2 purity" && a.conditions == "synthetic" && a.unit == "1"
    @test a.value == 2.0 && a.rtol == 0.0 && a.atol == 0.5
    @test a.source == "none" && a.obtained == "printed" && a.tolerance_basis == "synthetic"
    @test a.bound === nothing && a.excluded === nothing
    @test b.bound == "lower" && b.value == 0.9 && b.atol == 0.005
    @test c.excluded == "D006: below the pressure floor" && c.obtained == "digitised"
end

@testset "F2: missing, unknown and mistyped fields are refused, naming id and field [README, Format]" begin
    @testset "missing $field" for field in REQUIRED_FIELDS
        bad = synthetic_entry("bad-entry")
        delete!(bad, field)
        message = load_error_message([synthetic_entry("good"), bad])
        @test occursin("missing required field `$field`", message)
        # An entry without an id is named by its position instead.
        @test occursin(field == "id" ? "entry 2" : "bad-entry", message)
    end
    @testset "unknown field" begin
        message = load_error_message([synthetic_entry("bad-entry", "exclued" => "typo")])
        @test occursin("bad-entry", message) && occursin("exclued", message)
    end
    @testset "wrong type: $field = $(repr(value))" for (field, value) in (
            "value" => "0.9", "atol" => -0.1, "rtol" => -1.0e-3, "id" => 3, "excluded" => true,
            "value" => true,
        )
        message = load_error_message([synthetic_entry("bad-entry", field => value)])
        @test occursin("field `$field` must", message)
        @test occursin(field == "id" ? "entry 1" : "bad-entry", message)
    end
end

@testset "F3: duplicate ids are refused, naming the id [README: tests look values up by id]" begin
    message = load_error_message([synthetic_entry("twice"), synthetic_entry("once"), synthetic_entry("twice")])
    @test occursin("twice", message)
end

@testset "F4: invalid obtained, bound, and lower bound with rtol are refused, in a file or built directly [README]" begin
    for (fields, offending) in (
            (("obtained" => "estimated",), "estimated"),
            (("bound" => "upper",), "upper"),
            (("bound" => "lower", "rtol" => 0.01), "rtol = 0.01"),
        )
        message = load_error_message([synthetic_entry("bad-entry", fields...)])
        @test occursin("bad-entry", message) && occursin(offending, message)
    end
    # The same rules hold for an entry built directly, not read from a file.
    fields(; obtained::AbstractString = "printed", bound::Union{Nothing, String} = nothing, rtol::Real = 0.0, atol::Real = 0.5) =
        ("e", "q", "c", 2.0, bound, "1", rtol, atol, "s", obtained, "b", nothing)
    @test ReferenceEntry{Float64}(fields()...).atol == 0.5
    @test_throws ArgumentError ReferenceEntry{Float64}(fields(; obtained = "estimated")...)
    @test_throws ArgumentError ReferenceEntry{Float64}(fields(; bound = "upper")...)
    @test_throws ArgumentError ReferenceEntry{Float64}(fields(; bound = "lower", rtol = 0.01)...)
    @test_throws ArgumentError ReferenceEntry{Float64}(fields(; atol = -0.1)...)
end

@testset "F5: two-sided criterion |r - v| <= atol + rtol |v| [README, Two-sided entries]" begin
    # Dyadic values, so every bound is exact in binary floating point, and every result
    # within a factor 2 of v, so r - v is exact (Sterbenz) and prevfloat/nextfloat of a
    # bound is truly outside. A criterion that dropped |v|, or scaled rtol with the
    # result as isapprox does, fails case (iii).
    cases = (
        "(i) atol only, v > 0" => (2.0, 0.0, 0.5, 1.5, 2.5),
        "(ii) rtol only, v > 0" => (2.0, 0.25, 0.0, 1.5, 2.5),
        "(ii) rtol only, v < 0" => (-2.0, 0.25, 0.0, -2.5, -1.5),
        "(iii) both, v > 0" => (2.0, 0.125, 0.25, 1.5, 2.5),
        "(iii) both, v < 0" => (-2.0, 0.125, 0.25, -2.5, -1.5),
    )
    @testset "$label" for (label, (value, rtol, atol, low, high)) in cases
        e = entry("value" => value, "rtol" => rtol, "atol" => atol)
        @test status(e, value) == REFERENCE_PASS
        @test status(e, low) == REFERENCE_PASS
        @test status(e, high) == REFERENCE_PASS
        @test status(e, prevfloat(low)) == REFERENCE_FAIL
        @test status(e, nextfloat(high)) == REFERENCE_FAIL
    end
    @test status(entry(), NaN) == REFERENCE_FAIL
    @test status(entry(), Inf) == REFERENCE_FAIL
end

@testset "F6: lower bound passes at value - atol and fails just below [README: result >= value - atol]" begin
    e = entry("bound" => "lower", "value" => 1.0, "atol" => 0.25)
    @test status(e, 0.75) == REFERENCE_PASS
    @test status(e, prevfloat(0.75)) == REFERENCE_FAIL
    @test status(e, NaN) == REFERENCE_FAIL
end

@testset "F7: lower bound passes far above the value [README, as F6]" begin
    e = entry("bound" => "lower", "value" => 1.0, "atol" => 0.25)
    @test status(e, 1.0e6) == REFERENCE_PASS
end

@testset "F8: excluded entries are never passed or failed, and give their reason [README]" begin
    reason = "D006: P_L = 500 Pa is below the pressure floor"
    e = entry("excluded" => reason)
    @testset "result $(repr(result))" for result in (2.0, 1.0e6, -1.0e6, NaN, Inf, "not a number", [1.0])
        check = reference_check(e, result)
        @test check.status == REFERENCE_EXCLUDED
        @test check.reason == reason
        @test check.id == "e"
    end
    @test reference_check(entry(), 2.0).reason === nothing
end

@testset "F9: test/reference/haghpanah2013.toml loads; only the three P_L = 0.005 bar V7 entries are excluded [the file]" begin
    entries = load_reference(joinpath(ROOT, "test", "reference", "haghpanah2013.toml"))
    @test !isempty(entries)
    excluded = filter(e -> e.excluded !== nothing, entries)
    @test Set(getfield.(excluded, :id)) ==
        Set(["v7-energy-pl0.005bar", "v7-purity-min-pl0.005bar", "v7-recovery-min-pl0.005bar"])
    @test all(e -> !isempty(e.excluded), excluded)
end

@testset "F10: a result that is not a real number is refused, naming the entry [julia-code rule]" begin
    e = entry()
    for result in ("2.0", [2.0], nothing, 2.0 + 0.0im)
        caught_error = try
            reference_check(e, result)
            nothing
        catch caught
            caught
        end
        @test caught_error isa ArgumentError
        @test caught_error !== nothing && occursin("\"e\"", sprint(showerror, caught_error))
    end
end

@testset "F11 (a): optional numeric pressure_Pa is stored on the entry, absent gives nothing [test list items 7b and 4, loader row; decision 10]" begin
    @test entry().pressure_Pa === nothing
    @test entry("pressure_Pa" => 1.0e4).pressure_Pa === 1.0e4
    # A TOML integer is a real number and is stored in the entry's number type.
    @test entry("pressure_Pa" => 10000).pressure_Pa === 10000.0
end

@testset "F11 (b): a pressure_Pa that is not a finite positive real is refused, naming id and field [loader row; decision 10]" begin
    @testset "pressure_Pa = $(repr(value))" for value in ("1.0e4", "0.1 bar", true, Inf, NaN, 0.0, -1.0e4)
        message = load_error_message([synthetic_entry("bad-entry", "pressure_Pa" => value)])
        @test occursin(repr("bad-entry"), message) && occursin("field `pressure_Pa` must", message)
    end
end

@testset "F11 (c): other unknown fields are still refused [README, Format; loader row]" begin
    for field in ("pressure_bar", "pressure_pa", "P_Pa")
        message = load_error_message([synthetic_entry("bad-entry", field => 1.0e4)])
        @test occursin("bad-entry", message) && occursin("unknown field `$field`", message)
    end
end

@testset "F11 (d): test/reference/pai2021.toml loads, each entry with the file's pressure_Pa [the file; loader row]" begin
    path = joinpath(ROOT, "test", "reference", "pai2021.toml")
    entries = load_reference(path)
    raw = TOML.parsefile(path)["reference"]
    @test !isempty(entries)
    @test getfield.(entries, :id) == [r["id"] for r in raw]
    @test all(r -> haskey(r, "pressure_Pa"), raw)
    @test getfield.(entries, :pressure_Pa) == [r["pressure_Pa"] for r in raw]
    @test all(e -> e.pressure_Pa isa Float64 && e.pressure_Pa > 0, entries)
end

@testset "F11 (e): every field the loader accepts is named in test/reference/README.md [README: the format's only definition]" begin
    readme = read(joinpath(ROOT, "test", "reference", "README.md"), String)
    accepted = (
        CO2CaptureAdsorptionModels.REFERENCE_STRING_FIELDS..., CO2CaptureAdsorptionModels.REFERENCE_NUMBER_FIELDS...,
        CO2CaptureAdsorptionModels.REFERENCE_OPTIONAL_FIELDS...,
        CO2CaptureAdsorptionModels.REFERENCE_OPTIONAL_NUMBER_FIELDS...,
    )
    @test "pressure_Pa" in accepted
    # The README documents a field in one of two forms: as a key line `name = ...` in its
    # TOML format example, or as a list item "- An entry with name ..." (backticked or not)
    # under "Values and tolerances". A field is named only as such an entry, not as a
    # substring of the prose (id, unit, value and source occur in many words).
    example = match(r"```toml\n(.*?)```"s, readme)
    @test example !== nothing
    keys_in_example = Set(m.captures[1] for m in eachmatch(r"^([A-Za-z_]+)[ \t]*="m, example.captures[1]))
    keys_in_items = Set(m.captures[1] for m in eachmatch(r"^- An entry with `?([A-Za-z_]+)\b"m, readme))
    for field in accepted
        @test field in keys_in_example || field in keys_in_items
    end
end

@testset "R17: reference_check is type-stable [julia-code rule]" begin
    @inferred reference_check(entry(), 2.0)
    @inferred reference_check(entry("bound" => "lower"), 2.0)
    @inferred reference_check(entry("excluded" => "reason"), 2.0)
    @inferred reference_check(entry(), 2)
end
