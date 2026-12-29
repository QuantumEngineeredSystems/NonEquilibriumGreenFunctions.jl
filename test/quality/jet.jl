using NonEquilibriumGreenFunctions, JET, Test

@testset "JET" begin
    JET.test_package(NonEquilibriumGreenFunctions; target_modules = (NonEquilibriumGreenFunctions,))
end
