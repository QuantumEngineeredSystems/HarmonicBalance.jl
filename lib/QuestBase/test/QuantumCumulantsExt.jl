using QuestBase
using QuantumCumulants
using Symbolics: @variables
using Test

@testset "QuantumCumulantsExt (QuestBase)" begin
    h = FockSpace(:cavity)
    @qnumbers a::Destroy(h)
    @variables t::Real ω0::Real K::Real F::Real ω::Real κ::Real

    H_lab = ω0 * a' * a + K * a'^2 * a^2 / 2 + F * cos(ω * t) * (a + a')
    eqs_lab = complete(meanfield([a], H_lab, [a]; rates=[κ], order=1, iv=t))

    de = QuestBase.DifferentialEquation(eqs_lab)
    @test de isa QuestBase.DifferentialEquation
    @test length(de.equations) == 2
    @test QuestBase.has_probe(de)

    QuestBase.add_harmonic!(de, a, ω)
    @test all(h -> ω in h, values(de.harmonics))

    H_rwa = (ω0 - ω) * a' * a + K * a'^2 * a^2 / 2 + (F / 2) * (a + a')
    eqs_rwa = complete(meanfield([a], H_rwa, [a]; rates=[κ], order=1, iv=t))
    eom = QuestBase.HarmonicEquation(eqs_rwa, [ω0, ω, K, F, κ]; frequencies=Dict(a => ω))
    @test eom isa QuestBase.HarmonicEquation
    @test length(eom.variables) == 2
    @test length(eom.equations) == 2
    @test size(eom.jacobian) == (2, 2)
    @test !QuestBase.has_nan(eom.jacobian)
end
