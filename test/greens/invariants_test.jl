using Test
using LinearAlgebra: adjoint
using NonEquilibriumGreenFunctions

const KCResult = NonEquilibriumGreenFunctions.KC.InvariantCheckResult
const KCReport = NonEquilibriumGreenFunctions.KC.InvariantReport

@testset "Green's types and invariants" begin
    @testset "Policy and method types" begin
        @test ExactDimension() isa AbstractDimensionPolicy
        @test TruncatedDimension(8) isa AbstractDimensionPolicy
        @test TruncatedDimension((4, 6)) == TruncatedDimension(4, 6)
        @test TruncatedDimension(4, 6).dims == (4, 6)
        @test_throws ArgumentError TruncatedDimension(0)
        @test_throws ArgumentError TruncatedDimension(4, -1)

        @test ExactQuadratic() isa AbstractGreensMethod
        @test CaldeiraLeggettExact() isa AbstractGreensMethod
        @test NambuKeldysh() isa AbstractGreensMethod
        @test FermionQuadraticGreens <: AbstractGreensSolution
        @test CaldeiraLeggettGreens <: AbstractGreensSolution
        @test NambuKeldyshGreens <: AbstractGreensSolution
        @test AbstractGreensSolution <: NonEquilibriumGreenFunctions.KC.AbstractSpectralModel
    end

    @testset "Equilibrium FermionQuadraticGreens invariants" begin
        h = FermionSpace(:dot)
        c = FermionDestroy(h, :c)
        H = 0.4 * c' * c

        lead_l = FermionLead(:L, c, WideBand(0.5); temperature = 0.5, chemical_potential = 0.1)
        lead_r = FermionLead(:R, c, WideBand(0.7); temperature = 0.5, chemical_potential = 0.1)
        G_eq = steady_state_greens(H, (lead_l, lead_r), ExactQuadratic())

        # Default algebraic identities and vector-frequency helpers
        ωs = [-1.0, 0.0, 0.5, 1.5]
        @test length(retarded(G_eq, ωs)) == length(ωs)
        @test length(advanced(G_eq, ωs)) == length(ωs)
        @test length(lesser(G_eq, ωs)) == length(ωs)
        @test length(greater(G_eq, ωs)) == length(ωs)
        @test length(keldysh(G_eq, ωs)) == length(ωs)
        @test length(spectral_function(G_eq, ωs)) == length(ωs)
        for ω in ωs
            @test advanced(G_eq, ω) ≈ adjoint(retarded(G_eq, ω))
            @test greater(G_eq, ω) ≈ lesser(G_eq, ω) + (retarded(G_eq, ω) - advanced(G_eq, ω))
            @test keldysh(G_eq, ω) ≈ greater(G_eq, ω) + lesser(G_eq, ω)
            @test NonEquilibriumGreenFunctions.KC.evaluate(G_eq, ω) == spectral_function(G_eq, ω)
            @test NonEquilibriumGreenFunctions.KC.evaluate(G_eq, :line, ω) == spectral_function(G_eq, ω)
        end

        res_caus = check_causality(G_eq)
        @test res_caus isa KCResult
        @test res_caus.name === :causality
        @test res_caus.passed
        @test Bool(res_caus)

        res_sum = check_sum_rule(G_eq)
        @test res_sum isa KCResult
        @test res_sum.name === :sum_rule
        @test res_sum.passed
        @test Bool(res_sum)

        res_fdt = check_fdt(G_eq)
        @test res_fdt isa KCResult
        @test res_fdt.name === :fdt
        @test res_fdt.passed
        @test Bool(res_fdt)

        res_kms = check_kms(G_eq)
        @test res_kms isa KCResult
        @test res_kms.name === :kms
        @test res_kms.passed
        @test Bool(res_kms)

        res_cons = check_conservation(G_eq)
        @test res_cons isa KCResult
        @test res_cons.name === :conservation
        @test res_cons.passed
        @test Bool(res_cons)

        report = check_invariants(G_eq)
        @test report isa KCReport
        @test report.passed
        @test Bool(report)
        @test report[:causality].passed
        @test report[:sum_rule].passed
        @test report[:conservation].passed
        @test report[:fdt].passed
        @test report[:kms].passed
    end

    @testset "Two-site equilibrium FermionQuadraticGreens" begin
        h = FermionSpace(:s1) ⊗ FermionSpace(:s2)
        c1 = FermionDestroy(h, :c, 1)
        c2 = FermionDestroy(h, :c, 2)
        H = 0.3 * c1' * c1 - 0.2 * c2' * c2 + 0.6 * (c1' * c2 + c2' * c1)

        lead_l = FermionLead(:L, c1, WideBand(0.4); temperature = 0.4, chemical_potential = 0.0)
        lead_r = FermionLead(:R, c2, WideBand(0.5); temperature = 0.4, chemical_potential = 0.0)
        G_dimer = steady_state_greens(H, (lead_l, lead_r), ExactQuadratic())

        report = check_invariants(G_dimer)
        @test report.passed
        @test Bool(report)
        @test check_sum_rule(G_dimer).passed
        @test check_fdt(G_dimer).passed
        @test check_kms(G_dimer).passed
        @test check_conservation(G_dimer).passed
    end

    @testset "Finite-bias and multi-temperature FermionQuadraticGreens" begin
        h = FermionSpace(:dot)
        c = FermionDestroy(h, :c)
        H = 0.2 * c' * c

        lead_l = FermionLead(:L, c, WideBand(0.5); temperature = 0.4, chemical_potential = 0.6)
        lead_r = FermionLead(:R, c, WideBand(0.5); temperature = 0.4, chemical_potential = -0.6)
        G_bias = steady_state_greens(H, (lead_l, lead_r), ExactQuadratic())

        @test Bool(check_causality(G_bias))
        @test Bool(check_sum_rule(G_bias))
        @test Bool(check_conservation(G_bias))

        res_fdt = check_fdt(G_bias)
        @test res_fdt isa KCResult
        @test res_fdt.name === :fdt
        @test res_fdt.passed == false
        @test !Bool(res_fdt)
        @test res_fdt.max_error > 0.0

        res_kms = check_kms(G_bias)
        @test res_kms isa KCResult
        @test res_kms.passed == false
        @test !Bool(res_kms)

        report_bias = check_invariants(G_bias)
        @test report_bias isa KCReport
        @test report_bias.passed
        @test Bool(report_bias)
        @test report_bias[:causality].passed
        @test report_bias[:sum_rule].passed
        @test report_bias[:conservation].passed

        # Unequal lead temperatures also violate equilibrium FDT
        lead_cold = FermionLead(:L, c, WideBand(0.5); temperature = 0.2, chemical_potential = 0.0)
        lead_hot = FermionLead(:R, c, WideBand(0.5); temperature = 1.0, chemical_potential = 0.0)
        G_thermal = steady_state_greens(H, (lead_cold, lead_hot), ExactQuadratic())

        res_thermal_fdt = check_fdt(G_thermal)
        @test res_thermal_fdt.passed == false
        @test !Bool(res_thermal_fdt)
        @test Bool(check_conservation(G_thermal))
    end

    @testset "CaldeiraLeggettGreens invariants" begin
        h = FockSpace(:osc)
        a = Destroy(h, :a)
        H = 1.5 * a' * a

        x = (a + a') / sqrt(2.0 * 1.5)
        bath = BosonBath(x, OhmicDrude(0.3, 10.0); temperature = 0.8, frame = FullCoupling())
        G_cl = steady_state_greens(H, bath, CaldeiraLeggettExact())

        ωs = [-2.0, 0.5, 1.5, 3.0]
        @test length(susceptibility(G_cl, ωs)) == length(ωs)
        @test length(retarded(G_cl, ωs)) == length(ωs)
        @test length(keldysh(G_cl, ωs)) == length(ωs)

        res_caus = check_causality(G_cl)
        @test res_caus isa KCResult
        @test res_caus.name === :causality
        @test res_caus.passed
        @test Bool(res_caus)

        res_sum = check_sum_rule(G_cl)
        @test res_sum isa KCResult
        @test res_sum.name === :sum_rule
        @test res_sum.passed
        @test Bool(res_sum)

        res_fdt = check_fdt(G_cl)
        @test res_fdt isa KCResult
        @test res_fdt.name === :fdt
        @test res_fdt.passed
        @test Bool(res_fdt)

        res_kms = check_kms(G_cl)
        @test res_kms isa KCResult
        @test res_kms.name === :kms
        @test res_kms.passed
        @test Bool(res_kms)

        report_cl = check_invariants(G_cl)
        @test report_cl isa KCReport
        @test report_cl.passed
        @test Bool(report_cl)
        @test report_cl[:causality].passed
        @test report_cl[:sum_rule].passed
        @test report_cl[:fdt].passed
        @test report_cl[:kms].passed

        # KeldyshContraction.AbstractSpectralModel evaluate interface
        @test NonEquilibriumGreenFunctions.KC.evaluate(G_cl, 1.2) == spectral_function(G_cl, 1.2)
        @test NonEquilibriumGreenFunctions.KC.evaluate(G_cl, :mode, 1.2) == spectral_function(G_cl, 1.2)

        L_nk = hamiltonian_action(1.5 * a' * a) + 0.4 * dissipator(a)
        G_nk = steady_state_greens(L_nk, NambuKeldysh())
        @test NonEquilibriumGreenFunctions.KC.evaluate(G_nk, 1.2) == spectral_function(G_nk, 1.2)
        @test NonEquilibriumGreenFunctions.KC.evaluate(G_nk, :mode, 1.2) == spectral_function(G_nk, 1.2)
    end
end
