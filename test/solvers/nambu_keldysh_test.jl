using Test
using LinearAlgebra: Diagonal, I, norm
using QuadGK: quadgk
using NonEquilibriumGreenFunctions

@testset "NambuKeldysh bosonic Lindbladian solver" begin
    @testset "Damped harmonic oscillator exact Green's function" begin
        h = FockSpace(:cavity)
        a = Destroy(h, :a)
        @variables ω0_sym κ_sym

        w0 = 1.5
        kappa = 0.4
        L = hamiltonian_action(ω0_sym * a' * a) + κ_sym * dissipator(a)
        G = steady_state_greens(
            L,
            NambuKeldysh();
            parameter = Dict(ω0_sym => w0, κ_sym => kappa),
        )

        @test G isa NambuKeldyshGreens
        @test growth_rate(G) ≈ -0.5 * kappa atol = 1.0e-13

        for ω in (-2.5, 0.0, 1.5, 3.2)
            gr = retarded(G, ω)
            @test size(gr) == (2, 2)
            @test gr[1, 1] ≈ inv(ω - w0 + 0.5 * im * kappa)
            @test gr[2, 2] ≈ -inv(ω + w0 + 0.5 * im * kappa)
            @test abs(gr[1, 2]) < 1.0e-14
            @test abs(gr[2, 1]) < 1.0e-14
        end

        cov = covariance(G)
        @test cov ≈ ComplexF64[1.0 0.0; 0.0 0.0] atol = 1.0e-13
        @test occupation(G, a) ≈ 0.0 atol = 1.0e-13
    end

    @testset "Squeezed parametric oscillator exact occupation and covariance" begin
        h = FockSpace(:opa)
        a = Destroy(h, :a)
        @variables Δ_sym κ_sym

        delta = 0.8
        kappa = 0.6
        for g_val in (0.3, 0.25 * cis(0.7))
            H = Δ_sym * a' * a + 0.5 * (g_val * a'^2 + conj(g_val) * a^2)
            L = hamiltonian_action(H) + κ_sym * dissipator(a)
            G = steady_state_greens(
                L,
                NambuKeldysh();
                parameter = Dict(Δ_sym => delta, κ_sym => kappa),
            )

            # Analytical steady-state occupation: <a'a> = |g|^2 / (2 * (Δ^2 + (κ/2)^2 - |g|^2))
            n_exact = abs2(g_val) / (2.0 * (delta^2 + (0.5 * kappa)^2 - abs2(g_val)))
            m_exact = -im * g_val * (2.0 * n_exact + 1.0) / (kappa + 2.0 * im * delta)

            @test growth_rate(G) < 0.0
            @test occupation(G, a) ≈ n_exact atol = 1.0e-12

            cov = covariance(G)
            @test norm(cov - adjoint(cov)) < 1.0e-14
            @test real(cov[2, 2]) ≈ n_exact atol = 1.0e-12
            @test real(cov[1, 1]) ≈ n_exact + 1.0 atol = 1.0e-12
            @test cov[1, 2] ≈ m_exact atol = 1.0e-12
            @test cov[2, 1] ≈ conj(m_exact) atol = 1.0e-12

            # Direct verification of Nambu Lyapunov equation
            dyn = -im .* G.drift
            @test norm(dyn * cov + cov * adjoint(dyn) + G.diffusion) < 1.0e-13
        end
    end

    @testset "Parametric instability threshold detection" begin
        h = FockSpace(:opa)
        a = Destroy(h, :a)
        delta = 0.6
        kappa = 1.0
        g_crit = hypot(delta, 0.5 * kappa)

        L_sub = hamiltonian_action(delta * a' * a + 0.5 * (0.9 * g_crit) * (a'^2 + a^2)) +
            kappa * dissipator(a)
        G_sub = steady_state_greens(L_sub, NambuKeldysh())
        @test growth_rate(G_sub) < 0.0
        @test occupation(G_sub, a) > 0.0

        L_crit = hamiltonian_action(delta * a' * a + 0.5 * g_crit * (a'^2 + a^2)) +
            kappa * dissipator(a)
        G_crit = steady_state_greens(L_crit, NambuKeldysh())
        @test abs(growth_rate(G_crit)) < 1.0e-12
        @test_throws ArgumentError covariance(G_crit)

        L_super = hamiltonian_action(delta * a' * a + 0.5 * (1.2 * g_crit) * (a'^2 + a^2)) +
            kappa * dissipator(a)
        G_super = steady_state_greens(L_super, NambuKeldysh())
        @test growth_rate(G_super) > 0.0
        @test_throws ArgumentError covariance(G_super)
    end

    @testset "Two-mode bosonic network and nonlinear rejection" begin
        h = FockSpace(:m1) ⊗ FockSpace(:m2)
        a1 = Destroy(h, :a1, 1)
        a2 = Destroy(h, :a2, 2)

        # Two-mode non-degenerate parametric amplifier
        w1 = 0.5
        w2 = 0.5
        g12 = 0.2
        k1 = 0.8
        k2 = 0.8
        H_2m = w1 * a1' * a1 + w2 * a2' * a2 + g12 * (a1' * a2' + a1 * a2)
        L_2m = hamiltonian_action(H_2m) + k1 * dissipator(a1) + k2 * dissipator(a2)

        G_2m = steady_state_greens(L_2m, NambuKeldysh())
        @test size(G_2m.drift) == (4, 4)
        @test growth_rate(G_2m) < 0.0
        cov_2m = covariance(G_2m)
        @test norm((-im .* G_2m.drift) * cov_2m + cov_2m * adjoint(-im .* G_2m.drift) + G_2m.diffusion) < 1.0e-13
        n_2m_exact = abs2(g12) / (2.0 * (w1^2 + (0.5 * k1)^2 - abs2(g12)))
        @test occupation(G_2m, a1) ≈ n_2m_exact atol = 1.0e-12
        @test occupation(G_2m, a2) ≈ n_2m_exact atol = 1.0e-12

        # Kerr nonlinearity must be rejected
        L_kerr = hamiltonian_action(1.0 * a1' * a1 + 0.2 * a1'^2 * a1^2) + 0.5 * dissipator(a1)
        @test_throws ArgumentError steady_state_greens(L_kerr, NambuKeldysh())

        # Nonlinear two-photon jump must be rejected
        L_2ph = hamiltonian_action(1.0 * a1' * a1) + 0.5 * dissipator(a1^2)
        @test_throws ArgumentError steady_state_greens(L_2ph, NambuKeldysh())
    end

    @testset "Bosonic Nambu metric, thermal FDT, equal-time integrals, and self_energy" begin
        h = FockSpace(:thermal)
        a = Destroy(h, :a)
        w0 = 1.4
        kappa0 = 0.5
        temp = 0.9
        nB = bose_distribution(w0, temp)
        kappa = kappa0 * (nB + 1.0)
        gamma = kappa0 * nB

        L_th = hamiltonian_action(w0 * a' * a) + kappa * dissipator(a) + gamma * dissipator(a')
        G_th = steady_state_greens(L_th, NambuKeldysh())
        sigma_z = Diagonal([1.0, -1.0])

        for ω in (-3.0, -w0, 0.0, w0, 3.0)
            gr = retarded(G_th, ω)
            ga = advanced(G_th, ω)
            gk = keldysh(G_th, ω)
            @test gr[1, 1] ≈ inv(ω - w0 + 0.5 * im * (kappa - gamma))
            @test gr[2, 2] ≈ -inv(ω + w0 + 0.5 * im * (kappa - gamma))
            @test ga ≈ adjoint(gr)
            @test gk ≈ coth_half(w0, temp) * sigma_z * (gr - ga) atol = 1.0e-12
        end

        # Exact Markovian FDT at each block's resonance ω = ±ω0
        @test keldysh(G_th, w0)[1, 1] ≈
            coth_half(w0, temp) * (retarded(G_th, w0)[1, 1] - advanced(G_th, w0)[1, 1]) atol = 1.0e-12
        @test keldysh(G_th, -w0)[2, 2] ≈
            coth_half(-w0, temp) * (retarded(G_th, -w0)[2, 2] - advanced(G_th, -w0)[2, 2]) atol = 1.0e-12

        # Equal-time integrals: i ∫ G^<(ω) dω/(2π) == C - σ_z and i ∫ G^>(ω) dω/(2π) == C
        cov_th = covariance(G_th)
        int_lesser, _ = quadgk(
            ω -> im * lesser(G_th, ω) / (2.0 * π),
            -Inf,
            -w0,
            0.0,
            w0,
            Inf;
            rtol = 1.0e-7,
            atol = 1.0e-9,
        )
        int_greater, _ = quadgk(
            ω -> im * greater(G_th, ω) / (2.0 * π),
            -Inf,
            -w0,
            0.0,
            w0,
            Inf;
            rtol = 1.0e-7,
            atol = 1.0e-9,
        )
        @test int_lesser ≈ cov_th - Matrix(sigma_z) atol = 1.0e-6
        @test int_greater ≈ cov_th atol = 1.0e-6

        # Squeezed mode with small damping: off-shell spectral weight must be O(κ), not O(1)
        delta = 1.2
        g_sq = 0.4
        kappa_small = 1.0e-4
        L_sq = hamiltonian_action(delta * a' * a + 0.5 * g_sq * (a'^2 + a^2)) +
            kappa_small * dissipator(a)
        G_sq = steady_state_greens(L_sq, NambuKeldysh())
        @test norm(spectral_function(G_sq, 0.3)) < 1.0e-2

        # Self-energy Dyson equation and optical theorem hold with squeezing
        H_bdg = ComplexF64[delta g_sq; conj(g_sq) delta]
        for ω in (-1.5, 0.3, 2.0)
            se = self_energy(G_sq, ω)
            gr = retarded(G_sq, ω)
            ga = advanced(G_sq, ω)
            @test inv(gr) ≈ ComplexF64(ω) * sigma_z - H_bdg - se.retarded atol = 1.0e-12
            @test gr - ga ≈ gr * (se.retarded - adjoint(se.retarded)) * ga atol = 1.0e-12
            @test keldysh(G_sq, ω) ≈ gr * se.keldysh * ga atol = 1.0e-12
        end
    end
end
