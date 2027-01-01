# Loader and scoring rules for the published reference values in test/reference/*.toml.
# The format and the rules are those of test/reference/README.md.

"""
    ReferenceStatus

Outcome of comparing a result with a reference entry: `REFERENCE_PASS`,
`REFERENCE_FAIL`, or `REFERENCE_EXCLUDED` for an entry this project cannot test.
"""
@enum ReferenceStatus REFERENCE_PASS REFERENCE_FAIL REFERENCE_EXCLUDED

const REFERENCE_STRING_FIELDS = ("id", "quantity", "conditions", "unit", "source", "obtained", "tolerance_basis")
const REFERENCE_NUMBER_FIELDS = ("value", "rtol", "atol")
const REFERENCE_OPTIONAL_FIELDS = ("bound", "excluded")
const REFERENCE_OPTIONAL_NUMBER_FIELDS = ("pressure_Pa",)
const REFERENCE_OBTAINED = ("printed", "digitised", "derived")
const REFERENCE_FILE_KEYS = ("bibkey", "spec", "reference")

"""
    ReferenceEntry{T <: Real}

One published value from a reference file. Field names are those of
`test/reference/README.md`; `value` and `atol` are in the entry's `unit`, `rtol` is
dimensionless (relative to `|value|`).

# Fields
- `id`, `quantity`, `conditions`, `unit`, `source`, `obtained`, `tolerance_basis`: strings.
- `value::T`, `atol::T` (the entry's `unit`), `rtol::T` (dimensionless): the published
  value and its tolerances.
- `bound::Union{Nothing, String}`: `"lower"` for a one-sided entry, `nothing` otherwise.
- `excluded::Union{Nothing, String}`: the reason the entry is not tested, or `nothing`.
- `pressure_Pa::Union{Nothing, T}` (Pa): the pressure at which a pressure-dependent value
  is evaluated, or `nothing`.

The constructor applies the README's rules, so an entry built directly is checked like
one read by [`load_reference`](@ref).
"""
struct ReferenceEntry{T <: Real}
    id::String
    quantity::String
    conditions::String
    value::T
    bound::Union{Nothing, String}
    unit::String
    rtol::T
    atol::T
    source::String
    obtained::String
    tolerance_basis::String
    excluded::Union{Nothing, String}
    pressure_Pa::Union{Nothing, T}

    function ReferenceEntry{T}(
            id::AbstractString, quantity::AbstractString, conditions::AbstractString, value::Real,
            bound::Union{Nothing, AbstractString}, unit::AbstractString, rtol::Real, atol::Real,
            source::AbstractString, obtained::AbstractString, tolerance_basis::AbstractString,
            excluded::Union{Nothing, AbstractString}, pressure_Pa::Union{Nothing, Real} = nothing,
        ) where {T <: Real}
        fail(message::AbstractString) = throw(ArgumentError("reference entry $(repr(id)): $message"))
        texts = (id, quantity, conditions, unit, source, obtained, tolerance_basis)
        for (field, text) in zip(REFERENCE_STRING_FIELDS, texts)
            isempty(text) && fail("field `$field` must be a non-empty string")
        end
        for (field, number) in zip(REFERENCE_NUMBER_FIELDS, (value, rtol, atol))
            (!(number isa Bool) && isfinite(number)) || fail("field `$field` must be a finite real number, got $(repr(number))")
        end
        rtol >= 0 || fail("field `rtol` must be non-negative, got $rtol")
        atol >= 0 || fail("field `atol` must be non-negative, got $atol")
        obtained in REFERENCE_OBTAINED ||
            fail("field `obtained` must be one of $(join(REFERENCE_OBTAINED, ", ")), got $(repr(obtained))")
        (bound === nothing || bound == "lower") || fail("field `bound` must be \"lower\" or absent, got $(repr(bound))")
        (bound == "lower" && rtol != 0) &&
            fail("an entry with bound = \"lower\" must have rtol = 0 (test/reference/README.md), got rtol = $rtol")
        (excluded === nothing || !isempty(excluded)) ||
            fail("field `excluded` must be a non-empty string giving the reason")
        (pressure_Pa === nothing || (!(pressure_Pa isa Bool) && isfinite(pressure_Pa) && pressure_Pa > 0)) ||
            fail("field `pressure_Pa` must be a finite positive real number (Pa), got $(repr(pressure_Pa))")
        return new{T}(
            id, quantity, conditions, value, bound, unit, rtol, atol, source, obtained, tolerance_basis, excluded,
            pressure_Pa === nothing ? nothing : T(pressure_Pa),
        )
    end
end

"""
    ReferenceCheck

Result of [`reference_check`](@ref): the entry's `id::String`, the
`status::ReferenceStatus`, and for an excluded entry the `reason::String` it is not
tested (`nothing` otherwise).
"""
struct ReferenceCheck
    id::String
    status::ReferenceStatus
    reason::Union{Nothing, String}
end

"""
    entry_from_toml(raw::AbstractDict, position::Integer) -> ReferenceEntry{Float64}

Turn one `[[reference]]` table of a reference file into an entry. Checks only what a
file can get wrong: unknown and missing keys, and values of the wrong TOML type; the
optional `pressure_Pa` must be a TOML number. The
README's rules on values are applied by the `ReferenceEntry` constructor. Errors name
the entry's `id`, or its `position` if it has no valid `id`.
"""
function entry_from_toml(raw::AbstractDict, position::Integer)
    id = get(raw, "id", nothing)
    label = id isa String && !isempty(id) ? "reference entry $(repr(id))" : "reference entry $position (no valid `id`)"
    fail(message::AbstractString) = throw(ArgumentError("$label: $message"))

    for key in keys(raw)
        key in REFERENCE_STRING_FIELDS || key in REFERENCE_NUMBER_FIELDS || key in REFERENCE_OPTIONAL_FIELDS ||
            key in REFERENCE_OPTIONAL_NUMBER_FIELDS ||
            fail("unknown field `$key`; test/reference/README.md defines no such field")
    end
    for field in (REFERENCE_STRING_FIELDS..., REFERENCE_NUMBER_FIELDS...)
        haskey(raw, field) || fail("missing required field `$field`")
    end
    for field in (REFERENCE_STRING_FIELDS..., REFERENCE_OPTIONAL_FIELDS...)
        text = get(raw, field, nothing)
        (text === nothing || text isa String) || fail("field `$field` must be a string, got $(repr(text))")
    end
    for field in REFERENCE_NUMBER_FIELDS
        raw[field] isa Real || fail("field `$field` must be a finite real number, got $(repr(raw[field]))")
    end
    for field in REFERENCE_OPTIONAL_NUMBER_FIELDS
        number = get(raw, field, nothing)
        (number === nothing || (number isa Real && !(number isa Bool))) ||
            fail("field `$field` must be a finite positive real number (Pa), got $(repr(number))")
    end

    return ReferenceEntry{Float64}(
        raw["id"], raw["quantity"], raw["conditions"], raw["value"], get(raw, "bound", nothing), raw["unit"],
        raw["rtol"], raw["atol"], raw["source"], raw["obtained"], raw["tolerance_basis"], get(raw, "excluded", nothing),
        get(raw, "pressure_Pa", nothing),
    )
end

"""
    load_reference(path::AbstractString) -> Vector{ReferenceEntry{Float64}}

Read a reference file `test/reference/<bibkey>.toml`, check it against the format of
`test/reference/README.md`, and return its entries in file order. Throws an
`ArgumentError` naming the entry and field for a missing, unknown or invalid field, and
naming the `id` for a duplicate `id`.
"""
function load_reference(path::AbstractString)
    isfile(path) || throw(ArgumentError("reference file not found: $(repr(path))"))
    data = TOML.parsefile(path)
    for key in keys(data)
        key in REFERENCE_FILE_KEYS || throw(ArgumentError("$(repr(path)): unknown top-level key `$key`"))
    end
    for key in REFERENCE_FILE_KEYS
        haskey(data, key) || throw(ArgumentError("$(repr(path)): missing top-level key `$key`"))
    end
    raw_entries = data["reference"]
    (raw_entries isa AbstractVector && all(raw -> raw isa AbstractDict, raw_entries)) ||
        throw(ArgumentError("$(repr(path)): `reference` must be an array of tables ([[reference]])"))

    entries = ReferenceEntry{Float64}[]
    seen = Set{String}()
    for (position, raw) in enumerate(raw_entries)
        entry = entry_from_toml(raw, position)
        entry.id in seen && throw(ArgumentError("$(repr(path)): duplicate reference id $(repr(entry.id))"))
        push!(seen, entry.id)
        push!(entries, entry)
    end
    return entries
end

"""
    reference_check(entry::ReferenceEntry, result::Real) -> ReferenceCheck

Compare a model `result`, in the entry's unit, with a published value
(test/reference/README.md):
- an excluded entry gives `REFERENCE_EXCLUDED` and its reason, whatever the result;
- with `bound = "lower"`, the result passes if `result >= value - atol`;
- otherwise it passes if `|result - value| <= atol + rtol * |value|`.

`NaN` fails every entry that is not excluded.
"""
function reference_check(entry::ReferenceEntry, result::Real)
    entry.excluded === nothing || return ReferenceCheck(entry.id, REFERENCE_EXCLUDED, entry.excluded)
    result isa Bool &&
        throw(ArgumentError("reference entry $(repr(entry.id)): result must be a real number, got the Bool $result"))
    passed = if entry.bound == "lower"
        result >= entry.value - entry.atol
    else
        abs(result - entry.value) <= entry.atol + entry.rtol * abs(entry.value)
    end
    return ReferenceCheck(entry.id, passed ? REFERENCE_PASS : REFERENCE_FAIL, nothing)
end

"""
    reference_check(entry::ReferenceEntry, result::Any) -> ReferenceCheck

For a result that is not a real number: `REFERENCE_EXCLUDED` if the entry is excluded,
otherwise an `ArgumentError` naming the entry.
"""
function reference_check(entry::ReferenceEntry, result::Any)
    entry.excluded === nothing || return ReferenceCheck(entry.id, REFERENCE_EXCLUDED, entry.excluded)
    throw(ArgumentError("reference entry $(repr(entry.id)): result must be a real number, got a $(typeof(result))"))
end
