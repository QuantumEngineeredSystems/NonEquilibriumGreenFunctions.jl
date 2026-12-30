using Test
using QuadGK: quadgk
using NonEquilibriumGreenFunctions

@testset "CaldeiraLeggettExact solver" begin
    @testset "Exact susceptibility, FDT, and Keldysh identities" begin
        h = FockSpace(:osc)
        a = Destroy(h, :a)
        @variables ω0_sym
        w0 = 1.4
        gamma = 0.35
        wc = 6.0
        temp = 0.8

        x = (a + a') / sqrt(2.0 * w0)
        H = ω0_sym * a' * a
        spec = OhmicDrude(gamma, wc)
        bath = BosonBath(x, spec; temperature = temp, frame = FullCoupling())

        G = steady_state_greens(H, bath, CaldeiraLeggettExact(); parameter = Dict(ω0_sym => w0))
        @test G isa CaldeiraLeggettGreens
        @test G.omega0 ≈ w0

        for ω in (-3.0, -1.2, 0.5, 1.4, 4.0)
            g_hat = gamma * wc / (wc - im * ω)
            chi_exact = inv(w0^2 - ω^2 - im * ω * g_hat)
            @test susceptibility(G, ω) ≈ chi_exact
            @test retarded(G, ω) ≈ -chi_exact
            @test advanced(G, ω) ≈ conj(-chi_exact)
            @test spectral_function(G, ω) ≈ 2.0 * imag(chi_exact)
            @test spectral_function(G, -ω) ≈ -spectral_function(G, ω)

            gk = keldysh(G, ω)
            gl = lesser(G, ω)
            gg = greater(G, ω)
            @test gk ≈ gg + gl
            @test gg - gl ≈ retarded(G, ω) - advanced(G, ω)
            @test gk ≈ -im * spectral_function(G, ω) * coth_half(ω, temp)
        end

        # Exact zero-frequency Keldysh limit
        @test keldysh(G, 0.0) ≈ -im * 4.0 * temp * gamma / (w0^4)
        @test keldysh(G, 0.0) ≈ greater(G, 0.0) + lesser(G, 0.0)
        @test greater(G, 0.0) - lesser(G, 0.0) ≈ 0.0 atol = 1.0e-15

        # Coupling-frame policies: WhiteNoiseMarkov and CausalRWA
        bath_markov = BosonBath(x, spec; temperature = temp, frame = WhiteNoiseMarkov())
        G_markov = steady_state_greens(H, bath_markov, CaldeiraLeggettExact(); parameter = Dict(ω0_sym => w0))
        @test susceptibility(G_markov, 1.1) ≈ inv(w0^2 - 1.1^2 - im * 1.1 * gamma)
        @test keldysh(G_markov, 0.0) ≈ -im * 4.0 * temp * gamma / (w0^4)
        cov_markov = covariance(G_markov)
        @test cov_markov.x2 ≈ temp / (w0^2) rtol = 1.0e-6
        @test cov_markov.p2 ≈ temp rtol = 1.0e-6
        @test !Bool(check_fdt(G_markov))
        @test Bool(check_sum_rule(G_markov; atol = 1.0e-4))
        @test Bool(check_invariants(G_markov))

        bath_rwa = BosonBath(x, spec; temperature = temp, frame = CausalRWA())
        G_rwa = steady_state_greens(H, bath_rwa, CaldeiraLeggettExact(); parameter = Dict(ω0_sym => w0))
        @test imag(susceptibility(G_rwa, 1.2)) > 0.0
        @test susceptibility(G_rwa, -1.2) ≈ conj(susceptibility(G_rwa, 1.2))
        @test Bool(check_causality(G_rwa))
        @test Bool(check_fdt(G_rwa))
        @test Bool(check_kms(G_rwa))
        @test Bool(check_invariants(G_rwa))

        # Strong-coupling CausalRWA (γ > 2 ω_c) must remain strictly causal and satisfy FDT
        spec_strong = OhmicDrude(20.0, 6.0)
        bath_rwa_strong = BosonBath(x, spec_strong; temperature = temp, frame = CausalRWA())
        G_rwa_strong = steady_state_greens(H, bath_rwa_strong, CaldeiraLeggettExact(); parameter = Dict(ω0_sym => w0))
        @test Bool(check_causality(G_rwa_strong))
        @test Bool(check_fdt(G_rwa_strong))
        @test Bool(check_kms(G_rwa_strong))
        @test Bool(check_invariants(G_rwa_strong))

        # Self-energy Dyson consistency across all three coupling frames
        for G_frame in (G, G_markov, G_rwa)
            for ω in (-2.0, 0.4, 1.4, 3.0)
                se = self_energy(G_frame, ω)
                chi = susceptibility(G_frame, ω)
                @test chi ≈ inv(G_frame.mass * (G_frame.omega0^2 - ω^2) + se.retarded) rtol = 1.0e-12
                @test keldysh(G_frame, ω) ≈ abs2(chi) * se.keldysh rtol = 1.0e-12
            end
        end

        # Full invariant checks
        @test Bool(check_fdt(G))
        @test Bool(check_causality(G))
        @test Bool(check_kms(G))
        @test Bool(check_sum_rule(G; atol = 1.0e-4))
        @test Bool(check_invariants(G))
    end

    @testset "PhaseSpace extraction, arbitrary mass, coupling scaling, and f-sum rule" begin
        h = PhaseSpace(:osc)
        x = Position(h, :x)
        p = Momentum(h, :p)

        w0 = 1.8
        H_dimless = 0.5 * w0 * (x^2 + p^2)
        H_mass1 = 0.5 * p^2 + 0.5 * w0^2 * x^2
        bath = BosonBath(x, OhmicDrude(0.4, 8.0); temperature = 0.5)

        G1 = steady_state_greens(H_dimless, bath, CaldeiraLeggettExact())
        G2 = steady_state_greens(H_mass1, bath, CaldeiraLeggettExact())
        @test G1.omega0 ≈ w0
        @test G1.mass ≈ 1.0 / w0
        @test G2.omega0 ≈ w0
        @test G2.mass ≈ 1.0
        @test Bool(check_sum_rule(G1; atol = 1.0e-4))
        @test Bool(check_sum_rule(G2; atol = 1.0e-4))

        # Direct numerical f-sum rule: (2 m / π) ∫_0^∞ ω Im χ(ω) dω == 1
        for G_ps in (G1, G2)
            val, _ = quadgk(
                ω -> ω * imag(susceptibility(G_ps, ω)),
                0.0,
                0.5 * w0,
                w0,
                2.0 * w0,
                8.0,
                Inf;
                rtol = 1.0e-8,
            )
            @test (2.0 * G_ps.mass / π) * val ≈ 1.0 atol = 1.0e-5
        end

        # Arbitrary mass m = 2.5: classical equipartition and T = 0 uncertainty bound
        m = 2.5
        H_mass = p^2 / (2.0 * m) + 0.5 * m * w0^2 * x^2
        G_m_markov = steady_state_greens(
            H_mass,
            BosonBath(x, OhmicDrude(0.3, 8.0); temperature = 1.5, frame = WhiteNoiseMarkov()),
            CaldeiraLeggettExact(),
        )
        @test G_m_markov.mass ≈ m
        cov_m_markov = covariance(G_m_markov)
        @test cov_m_markov.x2 ≈ 1.5 / (m * w0^2) rtol = 1.0e-6
        @test cov_m_markov.p2 ≈ m * 1.5 rtol = 1.0e-6

        G_m_zero = steady_state_greens(
            H_mass,
            BosonBath(x, OhmicDrude(1.0e-3, 12.0); temperature = 0.0, frame = FullCoupling()),
            CaldeiraLeggettExact(),
        )
        cov_m_zero = covariance(G_m_zero)
        @test cov_m_zero.x2 ≈ 1.0 / (2.0 * m * w0) rtol = 1.0e-2
        @test cov_m_zero.p2 ≈ 0.5 * m * w0 rtol = 1.0e-2
        @test cov_m_zero.x2 * cov_m_zero.p2 >= 0.25 - 1.0e-12

        # Coupling scale λ * x multiplies effective bath damping by λ^2
        lam = 1.7
        G_scaled = steady_state_greens(
            H_mass,
            BosonBath(lam * x, OhmicDrude(0.3, 8.0); temperature = 0.6),
            CaldeiraLeggettExact(),
        )
        G_equiv = steady_state_greens(
            H_mass,
            BosonBath(x, OhmicDrude(lam^2 * 0.3, 8.0); temperature = 0.6),
            CaldeiraLeggettExact(),
        )
        for ω in (-2.5, 0.0, 1.8, 4.0)
            @test susceptibility(G_scaled, ω) ≈ susceptibility(G_equiv, ω) atol = 1.0e-13
            @test keldysh(G_scaled, ω) ≈ keldysh(G_equiv, ω) atol = 1.0e-13
        end

        # Hermitian symmetric cross term 0.25 * (x*p + p*x) is accepted
        H_herm_xp = 0.5 * p^2 + 0.5 * x^2 + 0.25 * (x * p + p * x)
        G_xp = steady_state_greens(H_herm_xp, bath, CaldeiraLeggettExact())
        @test G_xp.omega0 ≈ 2.0 * sqrt(0.25 - 0.25 * 0.25)
    end

    @testset "High-T equipartition and T = 0 zero-point dressing" begin
        h = FockSpace(:osc)
        a = Destroy(h, :a)
        w0 = 1.2
        gamma = 0.3
        wc = 5.0
        x = (a + a') / sqrt(2.0 * w0)
        H = w0 * a' * a
        spec = OhmicDrude(gamma, wc)

        # High-temperature classical equipartition: <x^2> ≈ T / ω0^2, <p^2> ≈ T
        T_high = 200.0
        G_high = steady_state_greens(H, BosonBath(x, spec; temperature = T_high), CaldeiraLeggettExact())
        cov_high = covariance(G_high)
        @test cov_high.x2 ≈ T_high / (w0^2) rtol = 1.0e-3
        @test cov_high.p2 ≈ T_high rtol = 1.0e-3

        # Zero-temperature quantum dressing by Ohmic-Drude bath
        G_zero = steady_state_greens(H, BosonBath(x, spec; temperature = 0.0), CaldeiraLeggettExact())
        cov_zero = covariance(G_zero)
        @test cov_zero.x2 < 1.0 / (2.0 * w0)
        @test cov_zero.p2 > 0.5 * w0
        @test cov_zero.x2 * cov_zero.p2 >= 0.25 - 1.0e-12
        @test Bool(check_fdt(G_zero))
    end

    @testset "Rejection of anharmonic, non-Hermitian, and invalid-coupling inputs" begin
        hp = PhaseSpace(:osc)
        x = Position(hp, :x)
        p = Momentum(hp, :p)
        spec = OhmicDrude(0.2, 5.0)
        bath_p = BosonBath(x, spec; temperature = 1.0)
        H_quartic = 0.5 * p^2 + 0.5 * x^2 + 0.1 * x^4
        @test_throws ArgumentError steady_state_greens(H_quartic, bath_p, CaldeiraLeggettExact())

        # Non-Hermitian phase-space Hamiltonian (0.5 * x * p has nonzero H - H')
        H_nonherm = 0.5 * p^2 + 0.5 * x^2 + 0.5 * x * p
        @test_throws ArgumentError steady_state_greens(H_nonherm, bath_p, CaldeiraLeggettExact())

        # Momentum or nonlinear coupling operator in PhaseSpace must be rejected
        H_ok = 0.5 * p^2 + 0.5 * x^2
        @test_throws ArgumentError steady_state_greens(
            H_ok,
            BosonBath(p, spec; temperature = 1.0),
            CaldeiraLeggettExact(),
        )
        @test_throws ArgumentError steady_state_greens(
            H_ok,
            BosonBath(x + 0.5 * p, spec; temperature = 1.0),
            CaldeiraLeggettExact(),
        )
        @test_throws ArgumentError steady_state_greens(
            H_ok,
            BosonBath(x^2, spec; temperature = 1.0),
            CaldeiraLeggettExact(),
        )

        hf = FockSpace(:osc)
        a = Destroy(hf, :a)
        bath_f = BosonBath(a + a', spec; temperature = 1.0)
        H_kerr = 1.0 * a' * a + 0.2 * a'^2 * a^2
        @test_throws ArgumentError steady_state_greens(H_kerr, bath_f, CaldeiraLeggettExact())

        # Non-Hermitian Fock coupling operator rejected under FullCoupling / WhiteNoiseMarkov
        H_fock = 1.2 * a' * a
        @test_throws ArgumentError steady_state_greens(
            H_fock,
            BosonBath(a, spec; temperature = 1.0, frame = FullCoupling()),
            CaldeiraLeggettExact(),
        )
        @test_throws ArgumentError steady_state_greens(
            H_fock,
            BosonBath(a, spec; temperature = 1.0, frame = WhiteNoiseMarkov()),
            CaldeiraLeggettExact(),
        )

        # CausalRWA accepts λ * a and scales damping by |λ|^2
        G_rwa_a = steady_state_greens(
            H_fock,
            BosonBath(2.0 * a / sqrt(2.0 * 1.2), spec; temperature = 0.8, frame = CausalRWA()),
            CaldeiraLeggettExact(),
        )
        G_rwa_q = steady_state_greens(
            H_fock,
            BosonBath((a + a') / sqrt(2.0 * 1.2), OhmicDrude(4.0 * 0.2, 5.0); temperature = 0.8, frame = CausalRWA()),
            CaldeiraLeggettExact(),
        )
        @test susceptibility(G_rwa_a, 1.3) ≈ susceptibility(G_rwa_q, 1.3) atol = 1.0e-13
        @test Bool(check_invariants(G_rwa_a))

        # CausalRWA with UnderdampedMode (underdamped, critically damped, overdamped)
        for k_damp in (0.4, 4.0, 5.0)
            um = UnderdampedMode(0.5, 2.0, k_damp)
            G_rwa_um = steady_state_greens(
                H_fock,
                BosonBath((a + a') / sqrt(2.0 * 1.2), um; temperature = 0.8, frame = CausalRWA()),
                CaldeiraLeggettExact(),
            )
            @test Bool(check_causality(G_rwa_um))
            @test Bool(check_fdt(G_rwa_um))
            @test Bool(check_kms(G_rwa_um))
        end
    end
end
