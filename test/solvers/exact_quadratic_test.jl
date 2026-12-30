using Test
using LinearAlgebra: I, norm, tr
using QuadGK: quadgk
using NonEquilibriumGreenFunctions

@testset "ExactQuadratic fermionic solver" begin
    @testset "Single-level resonant level analytical benchmarks" begin
        h = FermionSpace(:dot)
        d = FermionDestroy(h, :d)
        @variables ε_sym

        H = ε_sym * d' * d
        eps_val = 0.7
        gamma = 0.4
        mu = 0.7
        temp = 0.25

        lead = FermionLead(:bath, d, WideBand(gamma); temperature = temp, chemical_potential = mu)
        G = steady_state_greens(H, lead, ExactQuadratic(); parameter = Dict(ε_sym => eps_val))

        @test G isa FermionQuadraticGreens
        @test size(G.hamiltonian) == (1, 1)
        @test G.hamiltonian[1, 1] ≈ eps_val

        for ω in (-2.0, -0.3, 0.7, 1.5, 4.0)
            gr_exact = inv(ω - eps_val + 0.5 * im * gamma)
            a_exact = gamma / ((ω - eps_val)^2 + (0.5 * gamma)^2)
            f_val = fermi_distribution(ω, mu, temp)

            sigma = self_energy(G, ω)
            @test sigma.retarded[1, 1] ≈ -0.5 * im * gamma
            @test sigma.lesser[1, 1] ≈ im * gamma * f_val

            @test retarded(G, d, ω) ≈ gr_exact
            @test advanced(G, d, ω) ≈ conj(gr_exact)
            @test spectral_function(G, d, ω) ≈ a_exact
            @test spectral_function(G, ω)[1, 1] ≈ a_exact
            @test lesser(G, d, ω) ≈ im * f_val * a_exact
            @test greater(G, d, ω) ≈ -im * (1.0 - f_val) * a_exact
            @test keldysh(G, d, ω) ≈ -im * (1.0 - 2.0 * f_val) * a_exact atol = 1.0e-13
        end

        # Particle-hole symmetric point μ == ε gives exact occupation 1/2
        @test occupation(G, d) ≈ 0.5 atol = 1.0e-10
        rho = occupation(G)
        @test size(rho) == (1, 1)
        @test real(rho[1, 1]) ≈ 0.5 atol = 1.0e-10
        @test abs(imag(rho[1, 1])) < 1.0e-12

        # Equilibrium single lead has zero current and satisfies all invariants
        @test abs(particle_current(G, lead)) < 1.0e-12
        @test abs(energy_current(G, lead)) < 1.0e-12
        @test Bool(check_invariants(G))
    end

    @testset "Two-lead resonant level transmission and current conservation" begin
        h = FermionSpace(:dot)
        d = FermionDestroy(h, :d)

        eps_val = 0.3
        gamma_L = 0.5
        gamma_R = 0.5
        H = eps_val * d' * d

        lead_L = FermionLead(:L, d, WideBand(gamma_L); temperature = 0.2, chemical_potential = 1.0)
        lead_R = FermionLead(:R, d, WideBand(gamma_R); temperature = 0.15, chemical_potential = -0.4)
        G = steady_state_greens(H, (lead_L, lead_R), ExactQuadratic())

        # Symmetric coupling gives unitary transmission peak T(ε) == 1
        @test transmission(G, lead_L, lead_R, eps_val) ≈ 1.0 atol = 1.0e-14
        @test transmission(G, lead_R, lead_L, eps_val) ≈ 1.0 atol = 1.0e-14
        for ω in (-1.5, 0.0, 0.3, 1.2)
            t_exact = (gamma_L * gamma_R) / ((ω - eps_val)^2 + (0.5 * (gamma_L + gamma_R))^2)
            @test transmission(G, lead_L, lead_R, ω) ≈ t_exact atol = 1.0e-14
        end

        # Exact Meir-Wingreen current conservation
        I_L = particle_current(G, lead_L)
        I_R = particle_current(G, lead_R)
        @test I_L > 0.0
        @test I_L + I_R ≈ 0.0 atol = 1.0e-10
        @test particle_current(G, lead_L, d) ≈ I_L atol = 1.0e-12
        @test particle_current(G, lead_R, d) ≈ I_R atol = 1.0e-12

        # Energy current conservation
        IE_L = energy_current(G, lead_L)
        IE_R = energy_current(G, lead_R)
        @test IE_L + IE_R ≈ 0.0 atol = 1.0e-10

        # Compare against direct Landauer integral
        landauer_I, _ = quadgk(
            ω -> (fermi_distribution(ω, 1.0, 0.2) - fermi_distribution(ω, -0.4, 0.15)) *
                transmission(G, lead_L, lead_R, ω) / (2.0 * π),
            -Inf,
            -0.4,
            0.3,
            1.0,
            Inf;
            rtol = 1.0e-10,
        )
        @test I_L ≈ landauer_I atol = 1.0e-10

        # Zero-temperature biased limit
        lead_L0 = FermionLead(:L0, d, WideBand(gamma_L); temperature = 0.0, chemical_potential = 0.8)
        lead_R0 = FermionLead(:R0, d, WideBand(gamma_R); temperature = 0.0, chemical_potential = -0.2)
        G0 = steady_state_greens(H, (lead_L0, lead_R0), ExactQuadratic())
        @test particle_current(G0, lead_L0) + particle_current(G0, lead_R0) ≈ 0.0 atol = 1.0e-10
    end

    @testset "Finite-bandwidth LorentzianBand leads" begin
        h = FermionSpace(:dot)
        d = FermionDestroy(h, :d)
        H = 0.2 * d' * d

        spec_L = LorentzianBand(0.6, 2.0; center = 0.0)
        spec_R = LorentzianBand(0.4, 1.5; center = 0.1)
        lead_L = FermionLead(:L, d, spec_L; temperature = 0.3, chemical_potential = 0.5)
        lead_R = FermionLead(:R, d, spec_R; temperature = 0.3, chemical_potential = -0.5)

        G = steady_state_greens(H, (lead_L, lead_R), ExactQuadratic())
        @test real(self_energy(G, 1.0).retarded[1, 1]) != 0.0
        @test Bool(check_causality(G))
        @test Bool(check_sum_rule(G; atol = 1.0e-4))
        @test particle_current(G, lead_L) + particle_current(G, lead_R) ≈ 0.0 atol = 1.0e-10
        @test energy_current(G, lead_L) + energy_current(G, lead_R) ≈ 0.0 atol = 1.0e-10
    end

    @testset "Two-orbital tight-binding chain with complex hopping" begin
        h1 = FermionSpace(:site1)
        h2 = FermionSpace(:site2)
        h = h1 ⊗ h2
        d1 = FermionDestroy(h, :d1, 1)
        d2 = FermionDestroy(h, :d2, 2)

        eps1 = 0.2
        eps2 = -0.1
        t_hop = 0.6 * cis(0.4)
        H = eps1 * d1' * d1 + eps2 * d2' * d2 + t_hop * d1' * d2 + conj(t_hop) * d2' * d1

        lead_L = FermionLead(:L, d1, WideBand(0.5); temperature = 0.2, chemical_potential = 0.9)
        lead_R = FermionLead(:R, d2, WideBand(0.7); temperature = 0.2, chemical_potential = -0.6)
        G = steady_state_greens(H, (lead_L, lead_R), ExactQuadratic())

        @test size(G.hamiltonian) == (2, 2)
        @test G.hamiltonian ≈ [eps1 t_hop; conj(t_hop) eps2]
        @test norm(G.hamiltonian - adjoint(G.hamiltonian)) < 1.0e-14

        I_L = particle_current(G, lead_L)
        I_R = particle_current(G, lead_R)
        @test I_L > 0.0
        @test I_L + I_R ≈ 0.0 atol = 1.0e-10
        @test particle_current(G, lead_L, d1) ≈ I_L atol = 1.0e-12
        @test particle_current(G, lead_L, d2) == 0.0
        @test energy_current(G, lead_L) + energy_current(G, lead_R) ≈ 0.0 atol = 1.0e-10

        rho = occupation(G)
        @test size(rho) == (2, 2)
        @test norm(rho - adjoint(rho)) < 1.0e-14
        @test real(rho[1, 1]) ≈ occupation(G, d1) atol = 1.0e-10
        @test real(rho[2, 2]) ≈ occupation(G, d2) atol = 1.0e-10
        @test 0.0 < real(rho[1, 1]) < 1.0
        @test 0.0 < real(rho[2, 2]) < 1.0
        @test Bool(check_causality(G))
        @test Bool(check_sum_rule(G; atol = 1.0e-4))
    end

    @testset "Rejection of interacting, pairing, and unbound Hamiltonians" begin
        h = FermionSpace(:up) ⊗ FermionSpace(:dn)
        d_up = FermionDestroy(h, :d_up, 1)
        d_dn = FermionDestroy(h, :d_dn, 2)

        lead = FermionLead(:L, (d_up, d_dn), WideBand(0.5); temperature = 0.2, chemical_potential = 0.0)

        # Hubbard interaction U * n_up * n_dn must be rejected
        H_hubbard = 0.1 * d_up' * d_up + 0.1 * d_dn' * d_dn + 2.0 * d_up' * d_up * d_dn' * d_dn
        @test_throws ArgumentError steady_state_greens(H_hubbard, lead, ExactQuadratic())

        # Anomalous pairing term must be rejected
        H_pairing = 0.1 * d_up' * d_up + 0.1 * d_dn' * d_dn + 0.5 * (d_up' * d_dn' + d_dn * d_up)
        @test_throws ArgumentError steady_state_greens(H_pairing, lead, ExactQuadratic())

        # Unbound symbolic parameter must be rejected
        @variables ε_unbound
        H_sym = ε_unbound * d_up' * d_up + 0.1 * d_dn' * d_dn
        @test_throws ArgumentError steady_state_greens(H_sym, lead, ExactQuadratic())

        # Duplicate coupling operators on a single FermionLead must be rejected
        @test_throws ArgumentError FermionLead(
            :dup, (d_up, d_up), WideBand(0.5); temperature = 0.2, chemical_potential = 0.0
        )
    end

    @testset "TabulatedSpectrum leads and off-diagonal multi-orbital sum rule" begin
        h = FermionSpace(:a) ⊗ FermionSpace(:b)
        c1 = FermionDestroy(h, :c1, 1)
        c2 = FermionDestroy(h, :c2, 2)

        # Strongly hybridized dimer whose eigenvalues (±3.0) lie far from diagonal entries (0.0)
        H_dimer = 3.0 * (c1' * c2 + c2' * c1)
        freqs = collect(range(-6.0, 6.0; length = 241))
        vals = [max(0.0, 0.6 * (1.0 - (w / 6.0)^2)) for w in freqs]
        tab = TabulatedSpectrum(freqs, vals)
        lead_L = FermionLead(:L, c1, tab; temperature = 0.3, chemical_potential = 0.4)
        lead_R = FermionLead(:R, c2, tab; temperature = 0.3, chemical_potential = -0.4)
        G_tab = steady_state_greens(H_dimer, (lead_L, lead_R), ExactQuadratic())

        @test Bool(check_causality(G_tab))
        @test Bool(check_sum_rule(G_tab; atol = 1.0e-3))
        @test particle_current(G_tab, lead_L) + particle_current(G_tab, lead_R) ≈ 0.0 atol = 1.0e-8
        rho = occupation(G_tab)
        @test 0.0 < real(rho[1, 1]) < 1.0
        @test 0.0 < real(rho[2, 2]) < 1.0
    end
end
