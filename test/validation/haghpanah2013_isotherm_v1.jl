# Test VA1 of docs/plans/haghpanah2013-reproduction-a2-tests.md: single-component
# equilibrium loadings of CO2 and N2 on zeolite 13X from the built adsorbent, against
# the V1 entries of test/reference/haghpanah2013.toml (Figure 3 of haghpanah2013).
using CO2CaptureAdsorptionModels
using Mocca: Mocca
using Test

@testset "VA1: single-component q* of CO2 and N2 on 13X at 25 °C [haghpanah2013, Eqs. (37)-(39), E1; V1, Figure 3]" begin
    p = haghpanah2013_parameters()
    adsorbent = haghpanah2013_adsorbent(p)
    @test adsorbent.isotherm isa Haghpanah2013Isotherm
    reference = joinpath(pkgdir(CO2CaptureAdsorptionModels), "test", "reference", "haghpanah2013.toml")
    entries = filter(entry -> startswith(entry.id, "v1-"), load_reference(reference))
    @test length(entries) == 10
    @testset "$(entry.id)" for entry in entries
        # T and P come from `conditions` only; any other wording fails the entry.
        id = match(r"^v1-(co2|n2)-(\d+)Pa$", entry.id)
        conditions = match(r"^V1: T = (\d+(?:\.\d+)?) K, P = (\d+(?:\.\d+)?) Pa$", entry.conditions)
        @test id !== nothing
        @test conditions !== nothing
        if id !== nothing && conditions !== nothing
            i = id[1] == "co2" ? 1 : 2
            @test entry.quantity == "equilibrium loading q* of $(("CO2", "N2")[i]), single component"
            @test entry.unit == "mol/kg"
            T = parse(Float64, conditions[1])
            P = parse(Float64, conditions[2])
            @test P == parse(Float64, id[2])
            # Single component: c_i = P/(R T) with the spec's R (Table 3), the other c_j = 0.
            c = zeros(2)
            c[i] = P / (p.column.R * T)
            q = Mocca.compute_equilibrium(adsorbent.isotherm, c, T)[i] / p.column.ρ_s
            # Tolerance: the entry's atol (digitisation of Figure 3), applied by reference_check.
            @test reference_check(entry, q).status == REFERENCE_PASS
        end
    end
end
