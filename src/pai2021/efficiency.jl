# The pressure-dependent pump and compressor efficiency of [pai2021, Table 1], for the
# item 4 energy comparator (docs/plans/mpc-official-runs.md, question 8 (a)).

"""
    Pai2021Efficiency{T <: Real}

The efficiency eta(P) of [pai2021, Table 1] with its SI coefficients and the pressure
range it is used over.

# Fields
- `c_1::T`, Pa⁻¹: the numerator coefficient, 15.84 bar⁻¹ = 15.84e-5 Pa⁻¹ (spec Sec. 8.1).
- `c_2::T`, Pa⁻¹: the denominator coefficient, 19.8 bar⁻¹ = 19.8e-5 Pa⁻¹ (spec Sec. 8.1).
- `P_min::T`, Pa: the lowest pressure of the range the paper uses, 0.01 bar (spec U2).
- `P_max::T`, Pa: the highest pressure of that range, 5.00 bar (spec U2).
- `above_range::Bool`: whether eta is evaluated above `P_max` by the same expression
  (decision 9 of 2026-12-31; deviation D037). No setting lifts `P_min`.

Ref: [pai2021, Table 1; Sec. 8.1; U2]
"""
struct Pai2021Efficiency{T <: Real}
    c_1::T
    c_2::T
    P_min::T
    P_max::T
    above_range::Bool
    function Pai2021Efficiency{T}(c_1::Real, c_2::Real, P_min::Real, P_max::Real, above_range::Bool) where {T <: Real}
        c_1 > 0 || throw(ArgumentError("c_1 must be positive, got $c_1 Pa⁻¹"))
        c_2 > 0 || throw(ArgumentError("c_2 must be positive, got $c_2 Pa⁻¹"))
        0 < P_min < P_max || throw(ArgumentError("need 0 < P_min < P_max, got P_min = $P_min Pa and P_max = $P_max Pa"))
        return new{T}(c_1, c_2, P_min, P_max, above_range)
    end
end

"""
    Pai2021Efficiency(c_1::Real, c_2::Real, P_min::Real, P_max::Real, above_range::Bool) -> Pai2021Efficiency

The efficiency from its four values (Pa⁻¹, Pa⁻¹, Pa, Pa), promoted to a common number
type, and the opt-in above `P_max`.
"""
function Pai2021Efficiency(c_1::Real, c_2::Real, P_min::Real, P_max::Real, above_range::Bool)
    T = float(promote_type(typeof(c_1), typeof(c_2), typeof(P_min), typeof(P_max)))
    return Pai2021Efficiency{T}(c_1, c_2, P_min, P_max, above_range)
end

"""
    pai2021_efficiency(; above_range::Bool = false) -> Pai2021Efficiency{Float64}

The efficiency of [pai2021, Table 1] in SI form, eta = 15.84e-5 P / (1 + 19.8e-5 P) with
P in Pa (spec Sec. 8.1), read as a fraction (A1), used for P from 1.0e3 to 5.0e5 Pa
(0.01 to 5.00 bar, U2). With `above_range = true` the same expression is also used above
5.0e5 Pa (decision 9 of 2026-12-31; deviation D037).
Ref: [pai2021, Table 1; Sec. 8.1; A1; U2]
"""
function pai2021_efficiency(; above_range::Bool = false)
    return Pai2021Efficiency(
        15.84e-5,   # c_1, Pa⁻¹ (Sec. 8.1)
        19.8e-5,    # c_2, Pa⁻¹ (Sec. 8.1)
        1.0e3,      # P_min, Pa: 0.01 bar (U2)
        5.0e5,      # P_max, Pa: 5.00 bar (U2)
        above_range,
    )
end

"""
    pai2021_eta(eff::Pai2021Efficiency, P::Real) -> Real

The efficiency (unit 1, a fraction, A1) at the pressure `P` (Pa): c_1 P / (1 + c_2 P).
`P` is the instantaneous pressure at the column end where the step's feed enters or its
pump acts (U1, U4): the suction pressure of a vacuum pump, the discharge pressure of the
feed compressor (A3). An `ArgumentError` naming `P` in Pa below `eff.P_min`, and above
`eff.P_max` unless `eff.above_range` (U2; D037).
Ref: [pai2021, Table 1; A1; A3; U1; U2]
"""
function pai2021_eta(eff::Pai2021Efficiency, P::Real)
    P >= eff.P_min || throw(
        ArgumentError(
            "pai2021_eta: P = $P Pa is below $(eff.P_min) Pa, the lowest pressure over which [pai2021, Table 1] is used (spec U2)",
        ),
    )
    (P <= eff.P_max || eff.above_range) || throw(
        ArgumentError(
            "pai2021_eta: P = $P Pa is above $(eff.P_max) Pa, the highest pressure over which [pai2021, Table 1] is used (spec U2); " *
                "pass above_range = true to extend the expression (D037)",
        ),
    )
    return eff.c_1 * P / (1 + eff.c_2 * P)
end
