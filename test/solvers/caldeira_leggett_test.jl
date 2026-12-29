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

        bath_rwa = BosonBath(x, spec; temperature = temp, frame = CausalRWA())
        G_rwa = steady_state_greens(H, bath_rwa, CaldeiraLeggettExact(); parameter = Dict(ω0_sym => w0))
        @test imag(susceptibility(G_rwa, 1.2)) > 0.0
        @test susceptibility(G_rwa, -1.2) ≈ conj(susceptibility(G_rwa, 1.2))
        @test Bool(check_fdt(G_rwa))

        # Full invariant checks
        @test Bool(check_fdt(G))
        @test Bool(check_causality(G))
        @test Bool(check_kms(G))
        @test Bool(check_sum_rule(G; atol = 1.0e-4))
        @test Bool(check_invariants(G))
    end

    @testset "PhaseSpace extraction and f-sum rule" begin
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
        @test G2.omega0 ≈ w0

        # Direct numerical f-sum rule: (2/π) ∫_0^∞ ω Im χ(ω) dω == 1
        val, _ = quadgk(
            ω -> ω * imag(susceptibility(G1, ω)),
            0.0,
            0.5 * w0,
            w0,
            2.0 * w0,
            8.0,
            Inf;
            rtol = 1.0e-8,
        )
        @test (2.0 / π) * val ≈ 1.0 atol = 1.0e-5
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

    @testset "Rejection of anharmonic Hamiltonians" begin
        hp = PhaseSpace(:osc)
        x = Position(hp, :x)
        p = Momentum(hp, :p)
        bath_p = BosonBath(x, OhmicDrude(0.2, 5.0); temperature = 1.0)
        H_quartic = 0.5 * p^2 + 0.5 * x^2 + 0.1 * x^4
        @test_throws ArgumentError steady_state_greens(H_quartic, bath_p, CaldeiraLeggettExact())

        hf = FockSpace(:osc)
        a = Destroy(hf, :a)
        bath_f = BosonBath(a + a', OhmicDrude(0.2, 5.0); temperature = 1.0)
        H_kerr = 1.0 * a' * a + 0.2 * a'^2 * a^2
        @test_throws ArgumentError steady_state_greens(H_kerr, bath_f, CaldeiraLeggettExact())
    end
end
