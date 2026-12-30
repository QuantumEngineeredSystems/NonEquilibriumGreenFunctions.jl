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
    @test (@inferred self_energy(G_nk, 0.5)) isa
        NamedTuple{(:retarded, :keldysh), Tuple{Matrix{ComplexF64}, Matrix{ComplexF64}}}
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

    # Phase 2: Symbolic Zubarev EOM hierarchy and solver
    eqs_eom = @inferred greens_equations(c, c', H_f, leadL; order = 1)
    eqs_exact = @inferred close_equations(eqs_eom, ExactClosure())
    eqs_hf = @inferred close_equations(eqs_eom, Hartree())
    eqs_hi = @inferred close_equations(eqs_eom, HubbardI())
    @test (@inferred hierarchy_report(eqs_exact)).is_closed
    @test (@inferred hierarchy_report(eqs_hf)).is_closed
    @test (@inferred hierarchy_report(eqs_hi)).is_closed
    G_eom = @inferred steady_state_greens(eqs_exact)
    @test (@inferred retarded(G_eom, 0.3)) isa ComplexF64
    @test (@inferred advanced(G_eom, 0.3)) isa ComplexF64
    @test (@inferred lesser(G_eom, 0.3)) isa ComplexF64
    @test (@inferred greater(G_eom, 0.3)) isa ComplexF64
    @test (@inferred keldysh(G_eom, 0.3)) isa ComplexF64
    @test (@inferred spectral_function(G_eom, 0.3)) isa Float64
    @test (@inferred check_causality(G_eom)).passed
    @test (@inferred check_sum_rule(G_eom)).passed
    G_eom_ng = @inferred steady_state_greens(eqs_exact; lesser = NgAnsatz())
    @test (@inferred lesser(G_eom_ng, 0.3)) isa ComplexF64

    # Phase 2: Generic FeshbachResolvent
    F_fesh = ComplexF64[
        0.2 - 0.1im 0.25 0.1;
        0.25 4.0 - 0.3im 0.15;
        0.1 0.15 6.0 - 0.4im
    ]
    P_ex = @inferred feshbach_resolvent(F_fesh, [1])
    P_rep = @inferred feshbach_resolvent(F_fesh, [1]; elimination = ReplicaFirst(), mediator = [2])
    P_sb = @inferred feshbach_resolvent(F_fesh, [1]; elimination = SidebandFirst(), mediator = [2])
    for P in (P_ex, P_rep, P_sb)
        @test (@inferred P(0.3)) isa Matrix{ComplexF64}
        @test (@inferred value_and_derivative(P, 0.3)) isa
            NamedTuple{(:value, :derivative), Tuple{Matrix{ComplexF64}, Matrix{ComplexF64}}}
        @test (@inferred retarded(P, 0.3)) isa Matrix{ComplexF64}
        @test (@inferred self_energy(P, 0.3)) isa Matrix{ComplexF64}
    end
    p_found = @inferred poles(P_ex)
    @test p_found isa Vector{ComplexF64}
    @test !isempty(p_found)
    cert = @inferred certified_poles(P_ex, 0.2 - 0.1im, 1.0; n = 32)
    @test cert isa CertifiedPoles
    @test (@inferred residue(P_ex, p_found[1])) isa Matrix{ComplexF64}
    @test (@inferred scattering_matrix(P_ex, 0.3, [0.2])) isa Matrix{ComplexF64}
end
