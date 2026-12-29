# Type-stability gate (`@inferred`) across core public constructors, solvers, and evaluators.

using Test
using NonEquilibriumGreenFunctions

@testset "Public API inference" begin
    # Fermion algebra
    hf = @inferred FermionSpace(:dot)
    c = @inferred FermionDestroy(hf, :c)
    cdag = @inferred FermionCreate(hf, :c)
    @test (@inferred is_fermion_destroy(c)) === true
    @test (@inferred is_fermion_create(cdag)) === true

    # Spectral densities & thermal kernels
    wb = @inferred WideBand(0.5)
    lb = @inferred LorentzianBand(0.5, 2.0; center = 0.1)
    od = @inferred OhmicDrude(0.3, 5.0)
    um = @inferred UnderdampedMode(0.4, 1.5, 0.2)

    for s in (wb, lb, od, um)
        @test (@inferred spectral_density(s, 0.7)) isa Float64
    end
    for s in (wb, lb)
        @test (@inferred hybridization_retarded(s, 0.7)) isa ComplexF64
    end
    for s in (od, um)
        @test (@inferred damping_kernel(s, 0.7)) isa ComplexF64
    end

    @test (@inferred fermi_distribution(0.4, 0.1, 0.25)) isa Float64
    @test (@inferred bose_distribution(0.4, 0.25)) isa Float64
    @test (@inferred coth_half(0.4, 0.25)) isa Float64
    @test (@inferred matsubara_kernel(od, 4, 0.25)) isa Vector{Float64}

    # Reservoirs
    leadL = @inferred FermionLead(:L, c, wb; temperature = 0.2, chemical_potential = 0.1)
    leadR = @inferred FermionLead(:R, c, lb; temperature = 0.2, chemical_potential = -0.1)
    @test (@inferred reservoir_name(leadL)) === :L
    @test (@inferred temperature(leadL)) === 0.2
    @test (@inferred chemical_potential(leadL)) === StaticBias(0.1)
    @test (@inferred chemical_potential(leadL, 0.0)) === 0.1
    @test (@inferred spectrum(leadL)) === wb
    @test (@inferred hybridization(leadL, 0.3)) isa
        NamedTuple{(:retarded, :lesser), Tuple{ComplexF64, ComplexF64}}

    # ExactQuadratic solver and evaluators
    H_f = 0.2 * c' * c
    G_f = @inferred steady_state_greens(H_f, (leadL, leadR), ExactQuadratic())
    @test (@inferred retarded(G_f, 0.3)) isa Matrix{ComplexF64}
    @test (@inferred advanced(G_f, 0.3)) isa Matrix{ComplexF64}
    @test (@inferred lesser(G_f, 0.3)) isa Matrix{ComplexF64}
    @test (@inferred greater(G_f, 0.3)) isa Matrix{ComplexF64}
    @test (@inferred keldysh(G_f, 0.3)) isa Matrix{ComplexF64}
    @test (@inferred self_energy(G_f, 0.3)) isa
        NamedTuple{(:retarded, :lesser), Tuple{Matrix{ComplexF64}, Matrix{ComplexF64}}}
    @test (@inferred spectral_function(G_f, 0.3)) isa Matrix{ComplexF64}
    @test (@inferred transmission(G_f, leadL, leadR, 0.3)) isa Float64
    @test (@inferred occupation(G_f)) isa Matrix{ComplexF64}
    @test (@inferred occupation(G_f, c)) isa Float64
    @test (@inferred particle_current(G_f, leadL)) isa Float64
    @test (@inferred energy_current(G_f, leadL)) isa Float64

    # Caldeira-Leggett solver and evaluators
    hb = @inferred FockSpace(:osc)
    a = @inferred Destroy(hb, :a)
    q = (a + a') / sqrt(2)
    bath = @inferred BosonBath(q, od; temperature = 0.3, frame = FullCoupling())
    @test (@inferred noise_spectrum(bath, 0.8)) isa Float64
    G_cl = @inferred steady_state_greens(1.2 * a' * a, bath, CaldeiraLeggettExact())
    @test (@inferred susceptibility(G_cl, 0.8)) isa ComplexF64
    @test (@inferred retarded(G_cl, 0.8)) isa ComplexF64
    @test (@inferred advanced(G_cl, 0.8)) isa ComplexF64
    @test (@inferred lesser(G_cl, 0.8)) isa ComplexF64
    @test (@inferred greater(G_cl, 0.8)) isa ComplexF64
    @test (@inferred keldysh(G_cl, 0.8)) isa ComplexF64
    @test (@inferred spectral_function(G_cl, 0.8)) isa Float64

    # Nambu-Keldysh solver and evaluators
    L_nk = hamiltonian_action(1.0 * a' * a + 0.1 * (a * a + a' * a')) + 0.4 * dissipator(a)
    G_nk = @inferred steady_state_greens(L_nk, NambuKeldysh())
    @test (@inferred retarded(G_nk, 0.5)) isa Matrix{ComplexF64}
    @test (@inferred lesser(G_nk, 0.5)) isa Matrix{ComplexF64}
    @test (@inferred keldysh(G_nk, 0.5)) isa Matrix{ComplexF64}
    @test (@inferred covariance(G_nk)) isa Matrix{ComplexF64}
    @test (@inferred growth_rate(G_nk)) isa Float64
    @test (@inferred occupation(G_nk)) isa Vector{Float64}
    @test (@inferred occupation(G_nk, a)) isa Float64

    # Invariant checks
    @test (@inferred check_causality(G_f)).passed
    @test (@inferred check_sum_rule(G_f)).passed
    @test (@inferred check_conservation(G_f)).passed
    @test (@inferred check_causality(G_cl)).passed
    @test (@inferred check_fdt(G_cl)).passed
    @test (@inferred check_kms(G_cl)).passed
    @test (@inferred check_causality(G_nk)).passed
end
