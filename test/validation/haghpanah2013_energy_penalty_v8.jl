# Test VA2 of docs/plans/haghpanah2013-reproduction-a2-tests.md: Eq. (72) applied to the
# printed minimum energy of V8 against the printed energy penalty. It tests the
# conversion of M6, not the model (spec M6).
using CO2CaptureAdsorptionModels
using Test

@testset "VA2: energy penalty of the printed minimum energy, Eq. (72) [haghpanah2013, Eq. (72), M4, M6; V8]" begin
    p = haghpanah2013_parameters()
    reference = load_reference(joinpath(pkgdir(CO2CaptureAdsorptionModels), "test", "reference", "haghpanah2013.toml"))
    energy_min = only(filter(entry -> entry.id == "v8-energy-min", reference))
    penalty = only(filter(entry -> entry.id == "v8-energy-penalty", reference))
    @test energy_min.unit == "J/kg"
    @test penalty.unit == "1"
    # Tolerance: the atol of v8-energy-penalty (rounding of the printed 11 %), applied by reference_check.
    @test reference_check(penalty, energy_penalty(energy_min.value, p.energy)).status == REFERENCE_PASS
end
