using NonEquilibriumGreenFunctions, CheckConcreteStructs, Test

@testset "Concrete struct fields" begin
    @test all_concrete(NonEquilibriumGreenFunctions)
end
