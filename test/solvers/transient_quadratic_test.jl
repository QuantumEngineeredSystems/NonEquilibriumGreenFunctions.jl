using Test
using LinearAlgebra: Diagonal, Hermitian, eigen, norm, tr
using QuadGK: quadgk
using NonEquilibriumGreenFunctions

@testset "ExactQuadratic real-time propagation" begin
    h = FermionSpace(:dot)
    d = FermionDestroy(h, :d)
    @variables ε::Real Δ::Real
    H = ε * d' * d
    method = ExactQuadratic()

    @testset "Wide-band switch-on against the analytic transient" begin
        level, gamma_l, gamma_r = 0.15, 0.3, 0.5
        gamma = gamma_l + gamma_r
        temp, mu_l, mu_r = 0.1, 0.4, -0.2
        left = FermionLead(:left, d, WideBand(gamma_l); temperature = temp, chemical_potential = mu_l)
        right = FermionLead(:right, d, WideBand(gamma_r); temperature = temp, chemical_potential = mu_r)
        G = propagate_greens(
            H, (left, right), (0.0, 40.0), method; initial = Partitioned(), parameter = Dict(ε => level)
        )

        amplitude(t, ω) = (1 - cis((ω - level + 0.5im * gamma) * t)) / (ω - level + 0.5im * gamma)
        filling(ω) = gamma_l * fermi_distribution(ω, mu_l, temp) + gamma_r * fermi_distribution(ω, mu_r, temp)
        cutoff = 400.0
        for t in (0.5, 3.0, 10.0)
            integral, _ = quadgk(
                ω -> filling(ω) * abs2(amplitude(t, ω)) / 2π, -cutoff, -20, -2, 0, 2, 20;
                rtol = 1.0e-9, maxevals = 10^6,
            )
            tail = gamma * (1 + exp(-gamma * t)) / (2π * cutoff)
            @test occupation(G, d, t) ≈ integral + tail atol = 1.0e-5
        end
        @test occupation(G, d, 0.0) == 0.0

        filled = propagate_greens(
            H, (left, right), (0.0, 10.0), method; initial = Partitioned(d => 0.7), parameter = Dict(ε => level)
        )
        @test occupation(filled, d, 0.0) == 0.7
        @test occupation(filled, d, 3.0) ≈ occupation(G, d, 3.0) + 0.7 * exp(-3.0 * gamma) atol = 1.0e-7

        steady = steady_state_greens(H, (left, right), method; parameter = Dict(ε => level))
        @test occupation(G, d, 40.0) ≈ occupation(steady, d) atol = 1.0e-6
        @test particle_current(G, left, 40.0) ≈ particle_current(steady, left) atol = 1.0e-6
        @test particle_current(G, right, 40.0) ≈ particle_current(steady, right) atol = 1.0e-6
    end

    @testset "Undriven partition-free evolution stays stationary" begin
        hs = FermionSpace(:a) ⊗ FermionSpace(:b)
        c1, c2 = FermionDestroy(hs, :c1, 1), FermionDestroy(hs, :c2, 2)
        H2 = 0.2 * c1' * c1 - 0.1 * c2' * c2 + 0.3 * (c1' * c2 + c2' * c1)
        left = FermionLead(:left, c1, LorentzianBand(0.4, 2.0; center = 0.1); temperature = 0.2, chemical_potential = 0.3)
        right = FermionLead(:right, c2, WideBand(0.5); temperature = 0.1, chemical_potential = -0.3)
        G = propagate_greens(H2, (left, right), (0.0, 6.0), method)
        steady = steady_state_greens(H2, (left, right), method)
        for t in (0.0, 2.5, 6.0)
            @test occupation(G, t) ≈ occupation(steady) atol = 1.0e-6
            @test particle_current(G, left, t) ≈ particle_current(steady, left) atol = 1.0e-6
            @test particle_current(G, right, c2, t) ≈ particle_current(steady, right) atol = 1.0e-6
        end

        fourier(f, τ) = quadgk(ω -> f(steady, ω) .* cis(-ω * τ) ./ 2π, -200, -5, 0, 5, 200; rtol = 1.0e-8)[1]
        @test lesser(G, 4.0, 1.5) ≈ fourier(lesser, 2.5) atol = 1.0e-4
        @test lesser(G, 1.5, 4.0) ≈ fourier(lesser, -2.5) atol = 1.0e-4
        @test lesser(G, 1.5, 4.0) ≈ -lesser(G, 4.0, 1.5)'
        @test greater(G, 2.0, 2.0) - lesser(G, 2.0, 2.0) ≈ [-im 0; 0 -im]
        @test greater(G, 4.0, 1.5) - lesser(G, 4.0, 1.5) ≈ retarded(G, 4.0, 1.5) - advanced(G, 4.0, 1.5)
        @test keldysh(G, 1.5, 4.0) ≈ greater(G, 1.5, 4.0) + lesser(G, 1.5, 4.0)
        @test iszero(retarded(G, 1.5, 4.0))
    end

    @testset "Bias quench against a discretized lead" begin
        level, gamma, width, temp = 0.1, 0.6, 1.5, 0.2
        mu, shift, t_quench, t_final = 0.1, 0.8, 1.0, 5.0
        lead = FermionLead(
            :lead, d, LorentzianBand(gamma, width);
            temperature = temp, chemical_potential = StepBias(mu, mu + shift, t_quench),
        )
        G = propagate_greens(
            H, lead, (0.0, t_final), method; initial = Partitioned(), parameter = Dict(ε => level)
        )

        energies = range(-60.0, 60.0; length = 1601)
        hoppings = [sqrt(spectral_density(spectrum(lead), e) * step(energies) / 2π) for e in energies]
        function evolve(ρ, bias, t)
            matrix = Matrix(Diagonal([level; energies .+ bias]))
            matrix[1, 2:end] = matrix[2:end, 1] = hoppings
            values, vectors = eigen(Hermitian(matrix))
            U = vectors * Diagonal(cis.(-values .* t)) * vectors'
            return U * ρ * U'
        end
        ρ = complex(Matrix(Diagonal([0.0; fermi_distribution.(energies, mu, temp)])))
        ρ = evolve(ρ, 0.0, t_quench)
        @test occupation(G, d, t_quench) ≈ real(ρ[1, 1]) atol = 1.0e-3
        ρ = evolve(ρ, shift, t_final - t_quench)
        @test occupation(G, d, t_final) ≈ real(ρ[1, 1]) atol = 1.0e-3
        current = 2 * sum(hoppings .* imag.(ρ[2:end, 1]))
        @test particle_current(G, lead, t_final) ≈ current atol = 1.0e-3
    end

    @testset "Long-time limit of a bias quench has a shifted band" begin
        band(center) = LorentzianBand(0.5, 2.0; center)
        right = FermionLead(:right, d, band(0.0); temperature = 0.1, chemical_potential = 0.0)
        quenched = FermionLead(:left, d, band(0.0); temperature = 0.1, chemical_potential = StepBias(0.0, 0.7))
        shifted = FermionLead(:left, d, band(0.7); temperature = 0.1, chemical_potential = 0.7)
        G = propagate_greens(H, (quenched, right), (-2.0, 60.0), method; parameter = Dict(ε => 0.1))
        steady = steady_state_greens(H, (shifted, right), method; parameter = Dict(ε => 0.1))
        @test particle_current(G, quenched, -1.0) ≈ 0.0 atol = 1.0e-7
        @test occupation(G, d, 60.0) ≈ occupation(steady, d) atol = 1.0e-6
        @test particle_current(G, quenched, 60.0) ≈ particle_current(steady, shifted) atol = 1.0e-6
    end

    @testset "Driven level" begin
        drive(t) = 0.1 + 0.4 * sin(1.3 * t)
        left = FermionLead(:left, d, WideBand(0.3); temperature = 0.1, chemical_potential = HarmonicBias(0.2, 0.5, 0.9))
        right = FermionLead(:right, d, LorentzianBand(0.4, 3.0); temperature = 0.1, chemical_potential = -0.2)
        G = propagate_greens(H, (left, right), (0.0, 12.0), method; parameter = Dict(ε => drive))
        for t in (2.0, 5.5, 9.0)
            δ = 1.0e-3
            rate = (occupation(G, d, t + δ) - occupation(G, d, t - δ)) / 2δ
            @test rate ≈ particle_current(G, left, t) + particle_current(G, right, t) atol = 1.0e-5
        end

        lone = FermionLead(:lone, d, WideBand(0.3); temperature = 0.1)
        G_lone = propagate_greens(H, lone, (0.0, 12.0), method; parameter = Dict(ε => drive))
        phase = quadgk(drive, 2.0, 7.0)[1]
        @test retarded(G_lone, d, 7.0, 2.0) ≈ -im * exp(-im * phase - 0.15 * 5.0) atol = 1.0e-7
    end

    @testset "A common energy shift of level and leads is a gauge" begin
        bias = HarmonicBias(0.2, 0.5, 0.9, -π / 2)
        leads = (
            FermionLead(:left, d, WideBand(0.3); temperature = 0.1, chemical_potential = bias),
            FermionLead(:right, d, LorentzianBand(0.4, 3.0); temperature = 0.1, chemical_potential = bias),
        )
        G = propagate_greens(H, leads, (0.0, 12.0), method; parameter = Dict(ε => t -> 0.1 + 0.5 * sin(0.9 * t)))
        @test occupation(G, d, 12.0) ≈ occupation(G, d, 0.0) atol = 1.0e-7
        @test particle_current(G, leads[1], 7.0) ≈ 0.0 atol = 1.0e-7
        @test abs(lesser(G, d, 7.0, 3.0)) ≈ abs(lesser(G, d, 4.0, 0.0)) atol = 1.0e-7
    end

    @testset "Unsupported input" begin
        lead(spec; temperature = 0.1, bias = 0.0) =
            FermionLead(:lead, d, spec; temperature, chemical_potential = bias)
        solve_level(lead, tspan = (0.0, 1.0); kwargs...) =
            propagate_greens(0.1 * d' * d, lead, tspan, method; kwargs...)
        @test_throws ArgumentError solve_level(lead(WideBand(0.3); temperature = 0.0))
        @test_throws ArgumentError solve_level(lead(DiscreteBath([0.1], [0.2])))
        @test_throws ArgumentError solve_level(lead(WideBand(0.3)), (1.0, 0.0))
        @test_throws ArgumentError solve_level(lead(WideBand(0.0)))
        @test_throws ArgumentError solve_level(lead(WideBand(0.3); bias = StepBias(0.0, 1.0, -1.0)))
        @test_throws ArgumentError propagate_greens(
            Δ * d' * d, lead(WideBand(0.3)), (0.0, 1.0), method; parameter = Dict(Δ => t -> 1.0im)
        )
        @test_throws Exception propagate_greens(H, lead(WideBand(0.3)), (0.0, 1.0), method)
        @test_throws ArgumentError Partitioned(d => 1.2)
        other = FermionDestroy(h, :other)
        @test_throws ArgumentError solve_level(lead(WideBand(0.3)); initial = Partitioned(other => 0.5))
        G = solve_level(lead(WideBand(0.3)))
        @test_throws ArgumentError occupation(G, d, 2.0)
        @test_throws ArgumentError particle_current(G, lead(WideBand(0.4)), 0.5)
    end
end
