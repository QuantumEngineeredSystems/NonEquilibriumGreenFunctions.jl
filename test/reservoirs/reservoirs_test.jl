using Test
using QuadGK: quadgk
using NonEquilibriumGreenFunctions

@testset "Spectral Densities" begin
    @testset "Constructor validation" begin
        @test_throws ArgumentError WideBand(-0.1)
        @test_throws ArgumentError WideBand(Inf)
        @test WideBand(0.0) isa WideBand{Float64}
        @test WideBand(2) isa WideBand{Float64}

        @test_throws ArgumentError LorentzianBand(-1.0, 2.0)
        @test_throws ArgumentError LorentzianBand(1.0, 0.0)
        @test_throws ArgumentError LorentzianBand(1.0, -2.0)
        @test_throws ArgumentError LorentzianBand(1.0, 2.0; center = NaN)
        @test LorentzianBand(0.0, 1.0) isa LorentzianBand{Float64}

        @test_throws ArgumentError OhmicDrude(-0.5, 5.0)
        @test_throws ArgumentError OhmicDrude(0.5, 0.0)
        @test_throws ArgumentError OhmicDrude(0.5, -1.0)
        @test OhmicDrude(0.0, 5.0) isa OhmicDrude{Float64}

        @test_throws ArgumentError UnderdampedMode(0.5, 0.0, 0.2)
        @test_throws ArgumentError UnderdampedMode(0.5, -1.0, 0.2)
        @test_throws ArgumentError UnderdampedMode(0.5, 1.0, 0.0)
        @test_throws ArgumentError UnderdampedMode(0.5, 1.0, -0.2)
        @test_throws ArgumentError UnderdampedMode(Inf, 1.0, 0.2)

        @test_throws ArgumentError TabulatedSpectrum([0.0], [1.0])
        @test_throws ArgumentError TabulatedSpectrum([0.0, 1.0], [1.0])
        @test_throws ArgumentError TabulatedSpectrum([1.0, 0.0], [1.0, 2.0])
        @test_throws ArgumentError TabulatedSpectrum([0.0, 0.0], [1.0, 2.0])
        @test_throws ArgumentError TabulatedSpectrum([0.0, 1.0], [1.0, -0.1])

        @test_throws ArgumentError DiscreteBath(Float64[], Float64[])
        @test_throws ArgumentError DiscreteBath([1.0, 2.0], [0.5])
        @test_throws ArgumentError DiscreteBath([2.0, 1.0], [0.5, 0.5])
    end

    @testset "WideBand" begin
        wb = WideBand(1.6)
        for ω in (-3.0, 0.0, 2.5)
            @test spectral_density(wb, ω) == 1.6
            sigma_r = hybridization_retarded(wb, ω)
            @test sigma_r == -0.8im
            @test -2 * imag(sigma_r) ≈ spectral_density(wb, ω)
            @test damping_kernel(wb, ω) == ComplexF64(1.6, 0.0)
        end
    end

    @testset "LorentzianBand, causality, and pseudomodes" begin
        lb = LorentzianBand(2.4, 3.0; center = 0.7)
        pm = pseudomodes(lb)
        @test pm.frequency == 0.7
        @test pm.coupling ≈ sqrt(2.4 * 3.0 / 2)
        @test pm.linewidth == 6.0

        for ω in (-5.0, -1.0, 0.7, 2.5, 8.0)
            gamma = spectral_density(lb, ω)
            sigma_r = hybridization_retarded(lb, ω)
            @test gamma ≈ 2.4 * 9.0 / ((ω - 0.7)^2 + 9.0)
            @test -2 * imag(sigma_r) ≈ gamma
            @test sigma_r ≈ pm.coupling^2 / (ω - pm.frequency + im * pm.linewidth / 2)
        end

        # Verify Kramers-Kronig causality numerically via Cauchy integral in UHP
        for ω in (-1.5, 0.7, 2.2)
            sigma_r = hybridization_retarded(lb, ω)
            # Evaluate analytic continuation in upper half-plane (ω + i * δ)
            delta = 0.4
            sigma_uhp = hybridization_retarded(lb, ω + im * delta)
            cauchy_val, _ = quadgk(
                wp -> spectral_density(lb, wp) / (ω + im * delta - wp),
                -Inf,
                Inf;
                rtol = 1.0e-8,
            )
            @test sigma_uhp ≈ cauchy_val / (2 * π) atol = 1.0e-7
            @test imag(sigma_r) <= 0.0
        end
    end

    @testset "OhmicDrude and causality" begin
        od = OhmicDrude(0.35, 4.0)
        @test spectral_density(od, -1.0) == 0.0
        @test spectral_density(od, 0.0) == 0.0
        for ω in (0.2, 1.5, 4.0, 10.0)
            j_val = spectral_density(od, ω)
            @test j_val ≈ 0.35 * ω / (1 + (ω / 4.0)^2)
            gk = damping_kernel(od, ω)
            @test ω * real(gk) ≈ j_val
        end

        # Verify causality via Laplace transform of memory kernel γ(t) = γ * ω_c * exp(-ω_c * t)
        for z in (1.2 + 0.0im, 1.2 + 0.5im, -2.0 + 1.0im)
            laplace_val, _ = quadgk(
                t -> 0.35 * 4.0 * exp((-4.0 + im * z) * t),
                0.0,
                Inf;
                rtol = 1.0e-9,
            )
            @test damping_kernel(od, z) ≈ laplace_val atol = 1.0e-8
        end
    end

    @testset "UnderdampedMode" begin
        um = UnderdampedMode(0.6, 2.0, 0.4)
        @test spectral_density(um, -0.5) == 0.0
        @test spectral_density(um, 0.0) == 0.0
        for ω in (0.1, 1.0, 2.0, 3.5, 8.0)
            j_val = spectral_density(um, ω)
            @test j_val ≈ 2 * 0.6^2 * 0.4 * ω / ((ω^2 - 4.0)^2 + (0.4 * ω)^2)
            gk = damping_kernel(um, ω)
            @test ω * real(gk) ≈ j_val atol = 1.0e-12
            @test real(gk) > 0.0
        end

        # Check Kramers-Kronig dispersion relation in the upper half-plane
        z = 1.3 + 0.6im
        kk_val, _ = quadgk(
            wp -> real(damping_kernel(um, wp)) / (z - wp),
            -Inf,
            Inf;
            rtol = 1.0e-8,
        )
        @test damping_kernel(um, z) ≈ (im / π) * kk_val atol = 1.0e-6
    end

    @testset "TabulatedSpectrum and DiscreteBath" begin
        freqs = collect(range(-4.0, 4.0; length = 161))
        lb = LorentzianBand(1.5, 1.2; center = 0.2)
        vals = [spectral_density(lb, w) for w in freqs]
        tab = TabulatedSpectrum(freqs, vals)

        @test tab isa TabulatedSpectrum{Float64, Vector{Float64}}
        @test spectral_density(tab, -5.0) == 0.0
        @test spectral_density(tab, 5.0) == 0.0
        @test spectral_density(tab, 0.2) ≈ spectral_density(lb, 0.2) atol = 1.0e-3
        for ω in (-1.0, 0.25, 1.3)
            sigma_tab = hybridization_retarded(tab, ω)
            @test -2 * imag(sigma_tab) ≈ spectral_density(tab, ω)
        end

        db = DiscreteBath([0.5, 1.5, 2.5], [0.2, 0.4, 0.3])
        @test db isa DiscreteBath{Float64, Vector{Float64}}
        for ω in (0.5, 1.0, 2.5)
            sigma_db = hybridization_retarded(db, ω; broadening = 0.05)
            @test -2 * imag(sigma_db) ≈ spectral_density(db, ω; broadening = 0.05)
            @test real(damping_kernel(db, ω; broadening = 0.05)) > 0.0
        end

        # Regression: damping_kernel(::TabulatedSpectrum, 0.0) must be finite with zero imag part
        od = OhmicDrude(0.4, 5.0)
        pos_grid = collect(range(0.0, 30.0; length = 301))
        tab_od = TabulatedSpectrum(pos_grid, [spectral_density(od, w) for w in pos_grid])
        dk0 = damping_kernel(tab_od, 0.0)
        @test isfinite(dk0)
        @test imag(dk0) == 0.0
        @test real(dk0) ≈ 0.4 rtol = 1.0e-2

        # Susceptibility at ω = 0.0 with TabulatedSpectrum bath must be finite
        hp = PhaseSpace(:tab_osc)
        x_tab = Position(hp, :x)
        p_tab = Momentum(hp, :p)
        G_tab = steady_state_greens(
            0.5 * p_tab^2 + 0.5 * 1.5^2 * x_tab^2,
            BosonBath(x_tab, tab_od; temperature = 0.5),
            CaldeiraLeggettExact(),
        )
        @test isfinite(susceptibility(G_tab, 0.0))
        @test susceptibility(G_tab, 0.0) ≈ ComplexF64(inv(1.5^2), 0.0)
        @test isfinite(keldysh(G_tab, 0.0))

        # Grid straddling zero without explicit 0.0 node (zero at 0)
        tab_straddle = TabulatedSpectrum([-1.0, -0.5, 0.5, 1.0, 2.0], [0.0, 0.0, 0.0, 0.3, 0.0])
        dk_straddle = damping_kernel(tab_straddle, 0.0)
        @test isfinite(dk_straddle)
        @test dk_straddle == ComplexF64(0.0, 0.0)
        @test isfinite(damping_kernel(tab_straddle, 0.7))

        # Nonzero J(0) must throw ArgumentError for damping_kernel
        tab_j0_nonzero = TabulatedSpectrum([0.0, 1.0, 2.0], [0.5, 0.5, 0.0])
        @test_throws ArgumentError damping_kernel(tab_j0_nonzero, 0.5)
    end
end

@testset "Thermal Distributions" begin
    @test_throws ArgumentError fermi_distribution(0.0, 0.0, -0.1)
    @test_throws ArgumentError bose_distribution(1.0, -0.1)
    @test_throws ArgumentError coth_half(1.0, -0.1)

    # Zero-temperature limits
    @test fermi_distribution(-1.0, 0.0, 0.0) == 1.0
    @test fermi_distribution(0.0, 0.0, 0.0) == 0.5
    @test fermi_distribution(1.0, 0.0, 0.0) == 0.0

    @test bose_distribution(1.0, 0.0) == 0.0
    @test bose_distribution(-1.0, 0.0) == -1.0

    @test coth_half(1.0, 0.0) == 1.0
    @test coth_half(-1.0, 0.0) == -1.0
    @test coth_half(0.0, 0.0) == 0.0

    # Finite-temperature identities and overflow safety
    T = 0.3
    μ = 0.4
    for Δ in (1.0e-12, 0.1, 1.0, 50.0, 1.0e4)
        @test fermi_distribution(μ + Δ, μ, T) + fermi_distribution(μ - Δ, μ, T) ≈ 1.0
        @test isfinite(fermi_distribution(μ + Δ, μ, T))
        @test isfinite(fermi_distribution(μ - Δ, μ, T))
    end
    @test fermi_distribution(μ, μ, T) == 0.5

    for ω in (1.0e-8, 0.05, 0.5, 3.0, 100.0, 1.0e4)
        nb_pos = bose_distribution(ω, T)
        nb_neg = bose_distribution(-ω, T)
        @test isfinite(nb_pos)
        @test isfinite(nb_neg)
        @test nb_neg ≈ -(1.0 + nb_pos) rtol = 1.0e-12
        @test coth_half(ω, T) ≈ 1.0 + 2.0 * nb_pos rtol = 1.0e-12
        @test coth_half(-ω, T) ≈ -coth_half(ω, T) rtol = 1.0e-12
    end
end

@testset "Reservoirs and Fluctuation-Dissipation Theorem" begin
    @testset "Bias policies and FermionLead" begin
        sb = StaticBias(0.5)
        @test sb(10.0) == 0.5
        @test chemical_potential(sb) == 0.5

        step = StepBias(-0.2, 0.8; switch_time = 1.5)
        @test step(1.0) == -0.2
        @test step(1.5) == 0.8
        @test step(3.0) == 0.8

        hb = HarmonicBias(0.1, 0.5, 2.0, π / 2)
        @test hb(0.0) ≈ 0.1 atol = 1.0e-15
        @test hb(π / 4) ≈ -0.4 atol = 1.0e-15
        @test_throws ArgumentError HarmonicBias(0.0, 1.0, -1.0)

        spec = LorentzianBand(1.2, 4.0; center = 0.1)
        lead_single = FermionLead(:left, :c1, spec; temperature = 0.25, chemical_potential = 0.5)
        @test reservoir_name(lead_single) === :left
        @test coupling_operators(lead_single) === (:c1,)
        @test spectrum(lead_single) === spec
        @test temperature(lead_single) == 0.25
        @test chemical_potential(lead_single) === StaticBias(0.5)
        @test chemical_potential(lead_single, 0.0) == 0.5

        lead_multi = FermionLead(:right, (:c1, :c2), WideBand(0.8); temperature = 0.0, chemical_potential = -0.3)
        @test coupling_operators(lead_multi) === (:c1, :c2)

        for ω in (-2.0, 0.5, 3.0)
            hyb = hybridization(lead_single, ω)
            @test hyb.retarded isa ComplexF64
            @test hyb.lesser isa ComplexF64
            @test hyb.retarded ≈ hybridization_retarded(spec, ω)
            gamma = -2 * imag(hyb.retarded)
            f = fermi_distribution(ω, 0.5, 0.25)
            @test hyb.lesser ≈ im * gamma * f
        end

        lead_step = FermionLead(:quenched, :c1, spec; temperature = 0.2, chemical_potential = step)
        @test_throws ArgumentError hybridization(lead_step, 0.0)
        @test_throws ArgumentError FermionLead(:bad, (), spec; temperature = 0.2)
        @test_throws ArgumentError FermionLead(:bad, (:c1, :c1), spec; temperature = 0.2)
        @test_throws ArgumentError FermionLead(:bad, :c1, spec; temperature = -0.1)
    end

    @testset "BosonBath and FDT noise ratio" begin
        od = OhmicDrude(0.4, 5.0)
        T = 0.6
        bath_full = BosonBath(:x, od; temperature = T)
        bath_rwa = BosonBath(:x, od; temperature = T, frame = CausalRWA())
        bath_markov = BosonBath(:x, od; temperature = T, frame = WhiteNoiseMarkov())

        @test coupling_operator(bath_full) === :x
        @test spectrum(bath_full) === od
        @test temperature(bath_full) == T
        @test coupling_frame(bath_full) === FullCoupling()
        @test coupling_frame(bath_rwa) === CausalRWA()
        @test coupling_frame(bath_markov) === WhiteNoiseMarkov()
        @test_throws ArgumentError BosonBath(:x, od; temperature = -0.1)

        # Quantum FDT check for FullCoupling
        for ω in (0.1, 0.7, 2.5, 6.0)
            s_pos = noise_spectrum(bath_full, ω)
            s_neg = noise_spectrum(bath_full, -ω)
            j_val = spectral_density(od, ω)
            @test s_pos == s_neg
            @test s_pos / j_val ≈ coth_half(ω, T)
            @test s_pos ≈ ω * real(damping_kernel(bath_full, ω)) * coth_half(ω, T)

            # Detailed balance ratio S_+(ω) / S_-(ω) = exp(ω / T)
            s_emit = 0.5 * (s_pos + j_val)
            s_abs = 0.5 * (s_pos - j_val)
            @test s_emit / s_abs ≈ exp(ω / T) rtol = 1.0e-12
        end

        # Zero-frequency Johnson-Nyquist limit S(0) = 2 * γ * T
        @test noise_spectrum(bath_full, 0.0) ≈ 2 * 0.4 * T
        @test noise_spectrum(bath_markov, 3.0) ≈ 2 * 0.4 * T
        @test damping_kernel(bath_markov, 3.0) == ComplexF64(0.4, 0.0)

        # CausalRWA drops negative-frequency noise
        @test noise_spectrum(bath_rwa, 1.5) ≈ noise_spectrum(bath_full, 1.5)
        @test noise_spectrum(bath_rwa, -1.5) == 0.0

        # UnderdampedMode zero-frequency FDT continuity
        um = UnderdampedMode(0.5, 2.0, 0.3)
        bath_um = BosonBath(:x, um; temperature = T)
        @test noise_spectrum(bath_um, 0.0) ≈ noise_spectrum(bath_um, 1.0e-6) rtol = 1.0e-8
    end

    @testset "Matsubara kernel symmetry and positivity" begin
        od = OhmicDrude(0.3, 4.0)
        beta = 2.5
        for M in (8, 9)
            K = matsubara_kernel(od, M, beta)
            @test length(K) == M
            @test all(isfinite, K)
            @test all(>(0.0), K)
            for j in 2:M
                @test K[j] ≈ K[M + 2 - j] rtol = 1.0e-12
            end
            @test K[1] > K[2]
        end

        bath = BosonBath(:x, od; temperature = inv(beta))
        @test matsubara_kernel(bath, 8) ≈ matsubara_kernel(od, 8, beta)

        bath_zero_T = BosonBath(:x, od; temperature = 0.0)
        @test_throws ArgumentError matsubara_kernel(bath_zero_T, 8)
        @test_throws ArgumentError matsubara_kernel(od, 0, beta)
        @test_throws ArgumentError matsubara_kernel(od, 8, -1.0)

        um = UnderdampedMode(0.5, 2.0, 0.4)
        K_um = matsubara_kernel(um, 10, beta)
        @test all(isfinite, K_um)
        @test all(>(0.0), K_um)
        for j in 2:10
            @test K_um[j] ≈ K_um[12 - j] rtol = 1.0e-12
        end

        # DiscreteBath Matsubara kernel
        db = DiscreteBath([0.8, 2.2], [0.3, 0.5])
        K_db = matsubara_kernel(db, 10, beta)
        @test all(isfinite, K_db)
        @test all(>(0.0), K_db)
        for j in 2:10
            @test K_db[j] ≈ K_db[12 - j] rtol = 1.0e-12
        end

        # Tabulated bosonic spectrum Matsubara kernel
        wgrid = collect(range(0.0, 20.0; length = 201))
        tab_boson = TabulatedSpectrum(wgrid, [spectral_density(um, w) for w in wgrid])
        K_tab = matsubara_kernel(tab_boson, 8, beta)
        @test all(isfinite, K_tab)
        @test all(>(0.0), K_tab)
        for j in 2:8
            @test K_tab[j] ≈ K_tab[10 - j] rtol = 1.0e-12
        end
    end
end
