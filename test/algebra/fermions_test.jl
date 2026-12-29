using Test
using NonEquilibriumGreenFunctions
using Latexify: latexify

@testset "Fermion algebra" begin
    @testset "FermionSpace and constructors" begin
        h = FermionSpace(:dot)
        @test repr(h) == "ℋ(dot)"
        @test_throws ArgumentError FermionSpace("dot")

        d = FermionDestroy(h, :d)
        ddag = FermionCreate(h, :d)
        @test d' == ddag
        @test ddag' == d
        @test FermionDestroy(h, :d, 1) == d
        @test FermionCreate(h, :d, 1) == ddag
        @test d isa Op{NonEquilibriumGreenFunctions.FermionAlgebras}
        @test ddag isa Op{NonEquilibriumGreenFunctions.FermionAlgebras}

        @test NonEquilibriumGreenFunctions.is_fermion_destroy(d)
        @test !NonEquilibriumGreenFunctions.is_fermion_create(d)
        @test NonEquilibriumGreenFunctions.is_fermion_create(ddag)
        @test !NonEquilibriumGreenFunctions.is_fermion_destroy(ddag)

        a = Destroy(FockSpace(:cavity), :a)
        @test !NonEquilibriumGreenFunctions.is_fermion_destroy(a)
        @test !NonEquilibriumGreenFunctions.is_fermion_create(a)

        @test_throws ArgumentError FermionDestroy(h, :d, 2)
        @test_throws ArgumentError FermionCreate(h, :d, 2)
        @test_throws ArgumentError FermionDestroy(FockSpace(:cavity), :d)
        @test_throws ArgumentError FermionCreate(FockSpace(:cavity), :d)
        @test_throws ArgumentError FermionDestroy(h, "d")
        @test_throws ArgumentError FermionCreate(h, "d")
    end

    @testset "Anticommutation and Pauli exclusion" begin
        h = FermionSpace(:dot)
        d = FermionDestroy(h, :d)

        @test isone(anticommutator(d, d'))
        @test iszero(anticommutator(d, d') - 1)
        @test iszero(d * d' + d' * d - 1)
        @test iszero(d * d' - (1 - d' * d))

        @test iszero(d * d)
        @test iszero(d' * d')
        @test iszero(anticommutator(d, d))
        @test iszero(anticommutator(d', d'))
        @test iszero(d' * d * d' * d - d' * d)
        @test iszero(d * d' * d * d' - (1 - d' * d))
    end

    @testset "Distinct fermions anticommute" begin
        h = FermionSpace(:dot)
        d1 = FermionDestroy(h, :d1)
        d2 = FermionDestroy(h, :d2)
        @test d1 * d2 == -d2 * d1
        @test d1 * d2' == -d2' * d1
        @test iszero(anticommutator(d1, d2))
        @test iszero(anticommutator(d1, d2'))

        h_pair = FermionSpace(:left) ⊗ FermionSpace(:right)
        @test_throws ArgumentError FermionDestroy(h_pair, :c)
        f1 = FermionDestroy(h_pair, :c, 1)
        f2 = FermionDestroy(h_pair, :c, 2)
        @test acts_on(f1) == [1]
        @test acts_on(f2) == [2]
        @test f1 * f2 == -f2 * f1
        @test f1 * f2' == -f2' * f1
        @test iszero(anticommutator(f1, f2))
        @test iszero(anticommutator(f1, f2'))
    end

    @testset "Boson-fermion commutation" begin
        h_mix = FockSpace(:cavity) ⊗ FermionSpace(:dot)
        a = Destroy(h_mix, :a)
        d = FermionDestroy(h_mix, :d)
        @test acts_on(a) == [1]
        @test acts_on(d) == [2]
        @test a * d == d * a
        @test a' * d == d * a'
        @test a * d' == d' * a
        @test iszero(commutator(a, d))
        @test iszero(commutator(a, d'))

        a_sep = Destroy(FockSpace(:cav), :a)
        d_sep = FermionDestroy(FermionSpace(:dot), :d)
        @test a_sep * d_sep == d_sep * a_sep
        @test iszero(commutator(a_sep, d_sep))
    end

    @testset "@qnumbers macro" begin
        h = FermionSpace(:dot)
        @qnumbers d::FermionDestroy(h) c::FermionCreate(h)
        @test d == FermionDestroy(h, :d)
        @test c == FermionCreate(h, :c)
        @test isone(anticommutator(d, d'))

        h_mix = FockSpace(:cavity) ⊗ FermionSpace(:dot)
        @qnumbers a::Destroy(h_mix) df::FermionDestroy(h_mix)
        @test a == Destroy(h_mix, :a, 1)
        @test df == FermionDestroy(h_mix, :df, 2)
        @test a * df == df * a

        h_pair = FermionSpace(:f1) ⊗ FermionSpace(:f2)
        @qnumbers d1::FermionDestroy(h_pair, 1) d2::FermionDestroy(h_pair, 2)
        @test d1 == FermionDestroy(h_pair, :d1, 1)
        @test d2 == FermionDestroy(h_pair, :d2, 2)
        @test d1 * d2 == -d2 * d1
    end

    @testset "fundamental_operators and find_operators" begin
        h = FermionSpace(:dot)
        c = FermionDestroy(h, :c)
        @test fundamental_operators(h) == [c]
        @test fundamental_operators(h; names = [:d]) == [FermionDestroy(h, :d)]
        @test Set(find_operators(h, 2)) == Set([c, c' * c])

        h_mix = FockSpace(:cavity) ⊗ FermionSpace(:dot)
        @test fundamental_operators(h_mix) == [Destroy(h_mix, :a, 1), FermionDestroy(h_mix, :c, 2)]
    end

    @testset "RotatingFrame on fermions" begin
        @variables ω ωa ωd g t
        h = FermionSpace(:dot)
        @qnumbers d::FermionDestroy(h)

        Uf = RotatingFrame(ω * d' * d, t)
        @test Uf isa UnitaryTransform{<:Any, NonEquilibriumGreenFunctions.FermionAlgebras}
        H = ω * d' * d + g * (d + d')
        @test iszero(simplify(transform(H, Uf) - (g * expim(-ω * t) * d + g * expim(ω * t) * d')))
        @test iszero(simplify(conjugate(conjugate(d, Uf), inv(Uf)) - d))

        h_mix = FockSpace(:cavity) ⊗ FermionSpace(:dot)
        @qnumbers a::Destroy(h_mix) dm::FermionDestroy(h_mix)
        Umix = RotatingFrame(ωa * a' * a + ωd * dm' * dm, t)
        Hmix = ωa * a' * a + ωd * dm' * dm + g * (a' * dm + dm' * a)
        expected = g * expim((ωa - ωd) * t) * a' * dm + g * expim((ωd - ωa) * t) * a * dm'
        @test iszero(simplify(transform(Hmix, Umix) - expected))
    end

    @testset "Printing and latexify" begin
        h = FermionSpace(:dot)
        @qnumbers d::FermionDestroy(h)

        @test repr(d) == "d"
        @test repr(d') == "d'"
        @test repr(d * d') == "1 - d' * d"
        @test string(latexify(d)) == "\$d\$"
        @test string(latexify(d')) == "\$d^{\\dagger}\$"
        @test string(latexify(d' * d)) == "\$d^{\\dagger}d\$"
    end
end
