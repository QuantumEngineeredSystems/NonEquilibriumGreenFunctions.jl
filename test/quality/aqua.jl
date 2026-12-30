using NonEquilibriumGreenFunctions, Aqua, Test

@testset "Aqua" begin
    Aqua.test_all(
        NonEquilibriumGreenFunctions;
        ambiguities = false,
        piracies = true,
        persistent_tasks = false,
    )
    Aqua.test_ambiguities([NonEquilibriumGreenFunctions]; broken = false)
end

@testset "Every public name is documented" begin
    # Exclude the re-exported upstream module symbol itself, which lacks a docstring upstream.
    undocumented = filter(!=(:SecondQuantizedAlgebra), Docs.undocumented_names(NonEquilibriumGreenFunctions))
    @test isempty(undocumented)
end
