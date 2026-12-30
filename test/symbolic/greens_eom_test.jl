using Test
using Latexify: latexify
using NonEquilibriumGreenFunctions

@testset "Symbolic Zubarev Green's-Function Equations of Motion" begin
    @testset "Exact non-interacting resonant level" begin
        h = FermionSpace(:dot)
        d = FermionDestroy(h, :d)
        @variables ε_sym

        H = ε_sym * d' * d
        eps_val = 0.6
        gamma_L = 0.5
        gamma_R = 0.3
        param = Dict(ε_sym => eps_val)

        # Equilibrium two-lead case (EquilibriumKMS)
        lead_L_eq = FermionLead(:L, d, WideBand(gamma_L); temperature = 0.25, chemical_potential = 0.4)
        lead_R_eq = FermionLead(:R, d, WideBand(gamma_R); temperature = 0.25, chemical_potential = 0.4)

        eqs_eq = greens_equations(d, d', H, (lead_L_eq, lead_R_eq); order = 1)
        rep_eq = hierarchy_report(eqs_eq)
        @test rep_eq.is_closed
        @test rep_eq.n_equations == 1
        @test rep_eq.n_open_terms == 0
        @test rep_eq.statistics == 1
        @test rep_eq.order == 1
        @test rep_eq.closure_name == "ExactClosure"
        @test rep_eq.n_self_energy_terms == 2
        @test rep_eq.n_dropped_terms == 0

        eqs_closed = close_equations(eqs_eq, ExactClosure())
        @test hierarchy_report(eqs_closed).is_closed

        G_eom_eq = steady_state_greens(eqs_eq; parameter = param, lesser = EquilibriumKMS())
        G_quad_eq = steady_state_greens(H, (lead_L_eq, lead_R_eq), ExactQuadratic(); parameter = param)

        for ω in (-2.5, -0.4, 0.2, 0.6, 1.8, 4.0)
            @test retarded(G_eom_eq, ω) ≈ retarded(G_quad_eq, d, ω) atol = 1.0e-13 rtol = 1.0e-13
            @test advanced(G_eom_eq, ω) ≈ advanced(G_quad_eq, d, ω) atol = 1.0e-13 rtol = 1.0e-13
            @test lesser(G_eom_eq, ω) ≈ lesser(G_quad_eq, d, ω) atol = 1.0e-13 rtol = 1.0e-13
            @test greater(G_eom_eq, ω) ≈ greater(G_quad_eq, d, ω) atol = 1.0e-13 rtol = 1.0e-13
            @test keldysh(G_eom_eq, ω) ≈ keldysh(G_quad_eq, d, ω) atol = 1.0e-13 rtol = 1.0e-13
            @test spectral_function(G_eom_eq, ω) ≈ spectral_function(G_quad_eq, d, ω) atol = 1.0e-13 rtol = 1.0e-13
        end
        @test check_causality(G_eom_eq).passed
        @test check_sum_rule(G_eom_eq; atol = 1.0e-4).passed

        # Finite-bias non-equilibrium two-lead case (NgAnsatz)
        lead_L_bias = FermionLead(:L, d, WideBand(gamma_L); temperature = 0.2, chemical_potential = 1.1)
        lead_R_bias = FermionLead(:R, d, WideBand(gamma_R); temperature = 0.35, chemical_potential = -0.5)

        eqs_bias = greens_equations(d, d', H, (lead_L_bias, lead_R_bias); order = 1)
        G_eom_bias = steady_state_greens(eqs_bias; parameter = param, lesser = NgAnsatz())
        G_quad_bias = steady_state_greens(H, (lead_L_bias, lead_R_bias), ExactQuadratic(); parameter = param)

        for ω in (-2.0, -0.5, 0.3, 0.6, 1.1, 3.0)
            @test retarded(G_eom_bias, ω) ≈ retarded(G_quad_bias, d, ω) atol = 1.0e-13 rtol = 1.0e-13
            @test advanced(G_eom_bias, ω) ≈ advanced(G_quad_bias, d, ω) atol = 1.0e-13 rtol = 1.0e-13
            @test lesser(G_eom_bias, ω) ≈ lesser(G_quad_bias, d, ω) atol = 1.0e-13 rtol = 1.0e-13
            @test greater(G_eom_bias, ω) ≈ greater(G_quad_bias, d, ω) atol = 1.0e-13 rtol = 1.0e-13
            @test keldysh(G_eom_bias, ω) ≈ keldysh(G_quad_bias, d, ω) atol = 1.0e-13 rtol = 1.0e-13
            @test spectral_function(G_eom_bias, ω) ≈ spectral_function(G_quad_bias, d, ω) atol = 1.0e-13 rtol = 1.0e-13
        end

        # EquilibriumKMS must reject out-of-equilibrium leads
        G_eom_bad_kms = steady_state_greens(eqs_bias; parameter = param, lesser = EquilibriumKMS())
        @test_throws ArgumentError lesser(G_eom_bad_kms, 0.0)
    end

    @testset "Exact coupled double quantum dot (2 orbitals)" begin
        h = FermionSpace(:dot1) ⊗ FermionSpace(:dot2)
        d1 = FermionDestroy(h, :d1, 1)
        d2 = FermionDestroy(h, :d2, 2)
        @variables ε1 ε2

        t_hop = 0.55 * cis(0.3)
        H_dqd = ε1 * d1' * d1 + ε2 * d2' * d2 + t_hop * d1' * d2 + conj(t_hop) * d2' * d1
        param = Dict(ε1 => 0.25, ε2 => -0.35)

        lead_L = FermionLead(:L, d1, WideBand(0.6); temperature = 0.2, chemical_potential = 0.8)
        lead_R = FermionLead(:R, d2, WideBand(0.4); temperature = 0.2, chemical_potential = -0.3)

        # At order = 1, d2 is discovered as an open term
        eqs_open = greens_equations(d1, d1', H_dqd, (lead_L, lead_R); order = 1)
        rep_open = hierarchy_report(eqs_open)
        @test !rep_open.is_closed
        @test rep_open.n_equations == 1
        @test rep_open.n_open_terms == 1

        # At order = 2, d2 is automatically expanded and the hierarchy closes exactly
        eqs_dqd = greens_equations(d1, d1', H_dqd, (lead_L, lead_R); order = 2)
        rep_dqd = hierarchy_report(eqs_dqd)
        @test rep_dqd.is_closed
        @test rep_dqd.n_equations == 2
        @test rep_dqd.n_open_terms == 0

        G_eom = steady_state_greens(eqs_dqd; parameter = param)
        G_quad = steady_state_greens(H_dqd, (lead_L, lead_R), ExactQuadratic(); parameter = param)

        for ω in (-2.5, -0.8, 0.0, 0.4, 1.5, 3.0)
            @test retarded(G_eom, ω) ≈ retarded(G_quad, ω)[1, 1] atol = 1.0e-13 rtol = 1.0e-13
            @test advanced(G_eom, ω) ≈ advanced(G_quad, ω)[1, 1] atol = 1.0e-13 rtol = 1.0e-13
            @test spectral_function(G_eom, ω) ≈ real(spectral_function(G_quad, ω)[1, 1]) atol = 1.0e-13 rtol = 1.0e-13
        end
        @test check_causality(G_eom).passed
        @test check_sum_rule(G_eom; atol = 1.0e-4).passed
    end

    @testset "Bosonic harmonic oscillator (η = -1)" begin
        h = FockSpace(:osc)
        a = Destroy(h, :a)
        @variables ω0

        H_osc = ω0 * a' * a
        eqs_osc = greens_equations(a, a', H_osc; order = 1)
        rep_osc = hierarchy_report(eqs_osc)

        @test rep_osc.is_closed
        @test rep_osc.statistics == -1
        @test rep_osc.n_equations == 1
        @test rep_osc.n_open_terms == 0

        eq1 = only(eqs_osc.equations)
        @test isone(eq1.inhomogeneous)
        @test length(eq1.rhs_terms) == 1
        @test eq1.rhs_terms[1].first == eq1.lhs_op

        G_osc = steady_state_greens(eqs_osc; parameter = Dict(ω0 => 1.7))
        for ω in (-1.0, 0.5, 2.4, 4.0)
            @test retarded(G_osc, ω) ≈ inv(ω - 1.7) atol = 1.0e-13
        end
    end

    @testset "Anderson impurity model: Hartree-Fock closure" begin
        h = FermionSpace(:up) ⊗ FermionSpace(:dn)
        d_up = FermionDestroy(h, :d_up, 1)
        d_dn = FermionDestroy(h, :d_dn, 2)
        @variables ε_d U_int

        H_aim = ε_d * (d_up' * d_up + d_dn' * d_dn) + U_int * d_up' * d_up * d_dn' * d_dn
        lead = FermionLead(:bath, (d_up, d_dn), WideBand(0.5); temperature = 0.2, chemical_potential = 0.0)

        eqs_1 = greens_equations(d_up, d_up', H_aim, lead; order = 1)
        rep_1 = hierarchy_report(eqs_1)
        @test !rep_1.is_closed
        @test rep_1.n_equations == 1
        @test rep_1.n_open_terms == 1

        eqs_hf = close_equations(eqs_1, Hartree())
        rep_hf = hierarchy_report(eqs_hf)
        @test rep_hf.is_closed
        @test rep_hf.n_equations == 1
        @test rep_hf.n_open_terms == 0
        @test rep_hf.closure_name == "Hartree"

        eps_val = -0.8
        u_val = 2.2
        n_down = 0.37
        G_hf = steady_state_greens(
            eqs_hf;
            parameter = Dict(ε_d => eps_val, U_int => u_val),
            averages = Dict(d_dn' * d_dn => n_down),
            lesser = EquilibriumKMS(),
        )

        for ω in (-3.0, -0.8, 0.0, 0.5, 1.4, 3.5)
            sigma_r = hybridization(lead, ω).retarded
            gr_exact = inv(ω - (eps_val + u_val * n_down) - sigma_r)
            @test retarded(G_hf, ω) ≈ gr_exact atol = 1.0e-13 rtol = 1.0e-13
            @test advanced(G_hf, ω) ≈ conj(gr_exact) atol = 1.0e-13 rtol = 1.0e-13
            @test spectral_function(G_hf, ω) ≈ -2.0 * imag(gr_exact) atol = 1.0e-13 rtol = 1.0e-13
        end
        @test check_causality(G_hf).passed
        @test check_sum_rule(G_hf; atol = 1.0e-4).passed
    end

    @testset "Anderson impurity model: Hubbard-I closure" begin
        h = FermionSpace(:up) ⊗ FermionSpace(:dn)
        d_up = FermionDestroy(h, :d_up, 1)
        d_dn = FermionDestroy(h, :d_dn, 2)
        @variables ε_d U_int

        H_aim = ε_d * (d_up' * d_up + d_dn' * d_dn) + U_int * d_up' * d_up * d_dn' * d_dn
        lead = FermionLead(:bath, (d_up, d_dn), WideBand(0.4); temperature = 0.2, chemical_potential = 0.0)

        eqs_2 = greens_equations(d_up, d_up', H_aim, lead; order = 2)
        rep_2 = hierarchy_report(eqs_2)
        @test !rep_2.is_closed
        @test rep_2.n_open_terms == 0
        @test rep_2.n_unclosed_bath_terms == 1
        @test rep_2.n_self_energy_terms == 1
        @test_throws ArgumentError close_equations(eqs_2, ExactClosure())
        @test_throws ArgumentError steady_state_greens(eqs_2)

        # Isolated atomic limit (no leads) closes exactly at order 2
        eqs_2_iso = greens_equations(d_up, d_up', H_aim; order = 2)
        @test hierarchy_report(eqs_2_iso).is_closed
        @test hierarchy_report(close_equations(eqs_2_iso, ExactClosure())).is_closed

        # Hartree() on an order-2 hierarchy truncates to Hartree-Fock (not Hubbard-I)
        eqs_hf_from_2 = close_equations(eqs_2, Hartree())
        rep_hf_from_2 = hierarchy_report(eqs_hf_from_2)
        @test rep_hf_from_2.is_closed
        @test rep_hf_from_2.n_equations == 1
        @test rep_hf_from_2.n_unclosed_bath_terms == 0
        @test rep_hf_from_2.closure_name == "Hartree"

        # HubbardI() rejects order = 1 when composite 3-operator open terms exist
        eqs_1 = greens_equations(d_up, d_up', H_aim, lead; order = 1)
        @test_throws ArgumentError close_equations(eqs_1, HubbardI())

        eqs_hi = close_equations(eqs_2, HubbardI())
        rep_hi = hierarchy_report(eqs_hi)

        @test rep_hi.is_closed
        @test rep_hi.n_equations == 2
        @test rep_hi.n_open_terms == 0
        @test rep_hi.n_unclosed_bath_terms == 0
        @test rep_hi.closure_name == "HubbardI"
        @test rep_hi.n_self_energy_terms == 2
        @test rep_hi.n_dropped_terms >= 1

        eps_val = -1.0
        u_val = 2.5
        n_down = 0.42
        G_hf_from_2 = steady_state_greens(
            eqs_hf_from_2;
            parameter = Dict(ε_d => eps_val, U_int => u_val),
            averages = Dict(d_dn' * d_dn => n_down),
            lesser = EquilibriumKMS(),
        )
        G_hi = steady_state_greens(
            eqs_hi;
            parameter = Dict(ε_d => eps_val, U_int => u_val),
            averages = Dict(d_dn' * d_dn => n_down),
            lesser = EquilibriumKMS(),
        )

        for ω in (-4.0, -1.0, 0.0, 0.7, 1.5, 4.0)
            sigma_r = hybridization(lead, ω).retarded
            @test retarded(G_hf_from_2, ω) ≈ inv(ω - (eps_val + u_val * n_down) - sigma_r) atol =
                1.0e-13 rtol = 1.0e-13
            gr_hi_exact =
                (1.0 - n_down) / (ω - eps_val - sigma_r) +
                n_down / (ω - eps_val - u_val - sigma_r)
            @test retarded(G_hi, ω) ≈ gr_hi_exact atol = 1.0e-13 rtol = 1.0e-13
            @test advanced(G_hi, ω) ≈ conj(gr_hi_exact) atol = 1.0e-13 rtol = 1.0e-13
            @test spectral_function(G_hi, ω) ≈ -2.0 * imag(gr_hi_exact) atol = 1.0e-13 rtol = 1.0e-13
        end

        @test check_causality(G_hi).passed
        @test check_sum_rule(G_hi; atol = 1.0e-4).passed

        # Even-operator composite (d_up' * d_up) with lead coupling cannot be closed by HubbardI
        eqs_dens = greens_equations(d_up' * d_up, d_up' * d_up, H_aim, lead; order = 1)
        @test !hierarchy_report(eqs_dens).is_closed
        @test hierarchy_report(eqs_dens).n_unclosed_bath_terms == 1
        @test_throws ArgumentError close_equations(eqs_dens, ExactClosure())
        @test !hierarchy_report(close_equations(eqs_dens, HubbardI())).is_closed
    end

    @testset "Exact 1-operator hole channel (d' creation operator)" begin
        h = FermionSpace(:dot)
        d = FermionDestroy(h, :d)
        @variables ε_sym
        H = ε_sym * d' * d
        eps_val = 0.55
        param = Dict(ε_sym => eps_val)

        # Asymmetric Lorentzian band (center != 0) tests -conj(Σ^R(-ω)) vs Σ^R(ω)
        lead_eq = FermionLead(
            :L,
            d,
            LorentzianBand(0.6, 1.5; center = 0.7);
            temperature = 0.25,
            chemical_potential = 0.3,
        )
        eqs_part = greens_equations(d, d', H, lead_eq; order = 1)
        eqs_hole = greens_equations(d', d, H, lead_eq; order = 1)

        rep_hole = hierarchy_report(eqs_hole)
        @test rep_hole.is_closed
        @test rep_hole.n_unclosed_bath_terms == 0
        @test rep_hole.n_self_energy_terms == 1
        @test only(only(eqs_hole.equations).self_energy_terms).is_hole
        @test hierarchy_report(close_equations(eqs_hole, ExactClosure())).is_closed

        G_part = steady_state_greens(eqs_part; parameter = param, lesser = EquilibriumKMS())
        G_hole = steady_state_greens(eqs_hole; parameter = param, lesser = EquilibriumKMS())

        for ω in (-2.5, -0.7, 0.0, 0.4, 1.3, 3.0)
            sigma_hole = -conj(hybridization(lead_eq, -ω).retarded)
            gr_expected = inv(ω + eps_val - sigma_hole)
            @test retarded(G_hole, ω) ≈ gr_expected atol = 1.0e-13 rtol = 1.0e-13
            @test retarded(G_hole, ω) ≈ -conj(retarded(G_part, -ω)) atol = 1.0e-13 rtol = 1.0e-13
            @test lesser(G_hole, ω) ≈ -greater(G_part, -ω) atol = 1.0e-13 rtol = 1.0e-13
        end
        @test check_causality(G_hole).passed
        @test check_sum_rule(G_hole; atol = 1.0e-4).passed

        # Biased two-lead hole channel with NgAnsatz matches exact particle-hole relation
        lead_L = FermionLead(
            :L, d, LorentzianBand(0.5, 1.4; center = 0.6); temperature = 0.2, chemical_potential = 0.9
        )
        lead_R = FermionLead(
            :R, d, LorentzianBand(0.3, 1.1; center = -0.4); temperature = 0.3, chemical_potential = -0.5
        )
        G_quad = steady_state_greens(H, (lead_L, lead_R), ExactQuadratic(); parameter = param)
        G_hole_ng = steady_state_greens(
            greens_equations(d', d, H, (lead_L, lead_R); order = 1);
            parameter = param,
            lesser = NgAnsatz(),
        )
        for ω in (-2.0, -0.3, 0.5, 1.8)
            @test retarded(G_hole_ng, ω) ≈ -conj(retarded(G_quad, d, -ω)) atol = 1.0e-13 rtol = 1.0e-13
            @test lesser(G_hole_ng, ω) ≈ -greater(G_quad, d, -ω) atol = 1.0e-13 rtol = 1.0e-13
        end

        plain_hole = sprint(show, MIME("text/plain"), eqs_hole)
        latex_hole = String(latexify(eqs_hole))
        @test occursin("- Σ_L^A(-ω)", plain_hole)
        @test occursin("- \\Sigma_{\\mathrm{L}}^{A}(-\\omega)", latex_hole)
    end

    @testset "5-operator Wick cumulant subtraction (3-orbital interacting model)" begin
        h = FermionSpace(:o1) ⊗ FermionSpace(:o2) ⊗ FermionSpace(:o3)
        d1 = FermionDestroy(h, :d1, 1)
        d2 = FermionDestroy(h, :d2, 2)
        d3 = FermionDestroy(h, :d3, 3)
        @variables ε1 ε2 ε3 U_int

        n1 = d1' * d1
        n2 = d2' * d2
        n3 = d3' * d3
        H_3orb = ε1 * n1 + ε2 * n2 + ε3 * n3 + U_int * (n1 * n2 + n1 * n3 + n2 * n3)

        eqs_3orb = close_equations(greens_equations(d1, d1', H_3orb; order = 2), HubbardI())
        @test hierarchy_report(eqs_3orb).is_closed
        @test hierarchy_report(eqs_3orb).n_equations == 3

        eps1_val = -0.7
        u_val = 1.6
        param = Dict(ε1 => eps1_val, ε2 => 0.2, ε3 => 0.5, U_int => u_val)

        # In every static product eigenstate (n2, n3) in {0, 1}^2, the exact atomic pole
        # sits at ε1 + U * (n2 + n3). Without cumulant double-counting subtraction, (1, 1)
        # spuriously shifts the pole to ε1 + 3U instead of ε1 + 2U.
        for (n2_val, n3_val) in ((0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0))
            G_state = steady_state_greens(
                eqs_3orb;
                parameter = param,
                averages = Dict(n2 => n2_val, n3 => n3_val),
            )
            pole = eps1_val + u_val * (n2_val + n3_val)
            for ω in (-2.5, -0.1, 0.4, 1.7, 3.8)
                @test retarded(G_state, ω) ≈ inv(ω - pole) atol = 1.0e-13 rtol = 1.0e-13
            end
        end

        # Verify dropped terms are not double-counted when a 3-op open term has 0 tracked contractions
        H_pair = 0.2 * n1 + 0.3 * n2 + 0.4 * n3 + 1.1 * (d1' * d2' * d2 * d3 + d3' * d2' * d2 * d1)
        eqs_ndc = close_equations(greens_equations(d1, d1', H_pair; order = 1), Hartree())
        @test hierarchy_report(eqs_ndc).n_dropped_terms == 1
    end

    @testset "NgAnsatz multi-orbital and spatially separated leads" begin
        h = FermionSpace(:dot1) ⊗ FermionSpace(:dot2)
        d1 = FermionDestroy(h, :d1, 1)
        d2 = FermionDestroy(h, :d2, 2)
        @variables ε1 ε2

        lead_L = FermionLead(:L, d1, WideBand(0.6); temperature = 0.2, chemical_potential = 1.2)
        lead_R = FermionLead(:R, d2, WideBand(0.9); temperature = 0.35, chemical_potential = -1.5)
        param = Dict(ε1 => 0.25, ε2 => -0.35)

        # Uncoupled DQD (t_hop = 0): lesser on d1 must be completely independent of lead_R
        H_uncoupled = ε1 * d1' * d1 + ε2 * d2' * d2
        eqs_uncoupled = greens_equations(d1, d1', H_uncoupled, (lead_L, lead_R); order = 2)
        G_eom_unc = steady_state_greens(eqs_uncoupled; parameter = param, lesser = NgAnsatz())
        G_quad_unc = steady_state_greens(H_uncoupled, (lead_L, lead_R), ExactQuadratic(); parameter = param)
        G_quad_L_only = steady_state_greens(ε1 * d1' * d1, lead_L, ExactQuadratic(); parameter = Dict(ε1 => 0.25))

        for ω in (-2.0, -0.4, 0.25, 1.0, 2.5)
            @test lesser(G_eom_unc, ω) ≈ lesser(G_quad_unc, d1, ω) atol = 1.0e-13 rtol = 1.0e-13
            @test lesser(G_eom_unc, ω) ≈ lesser(G_quad_L_only, d1, ω) atol = 1.0e-13 rtol = 1.0e-13
        end

        # Coupled exact non-interacting DQD (t_hop != 0): exact Keldysh lesser matches ExactQuadratic
        t_hop = 0.5 * cis(0.25)
        H_coupled = H_uncoupled + t_hop * d1' * d2 + conj(t_hop) * d2' * d1
        eqs_coupled = greens_equations(d1, d1', H_coupled, (lead_L, lead_R); order = 2)
        G_eom_cpl = steady_state_greens(eqs_coupled; parameter = param, lesser = NgAnsatz())
        G_quad_cpl = steady_state_greens(H_coupled, (lead_L, lead_R), ExactQuadratic(); parameter = param)

        for ω in (-2.2, -0.5, 0.0, 0.6, 1.9)
            @test lesser(G_eom_cpl, ω) ≈ lesser(G_quad_cpl, d1, ω) atol = 1.0e-13 rtol = 1.0e-13
            @test greater(G_eom_cpl, ω) ≈ greater(G_quad_cpl, d1, ω) atol = 1.0e-13 rtol = 1.0e-13
            @test keldysh(G_eom_cpl, ω) ≈ keldysh(G_quad_cpl, d1, ω) atol = 1.0e-13 rtol = 1.0e-13
        end

        # Interacting coupled DQD with spatially separated leads: NgAnsatz must reject
        H_int_dqd = H_coupled + 1.5 * d1' * d1 * d2' * d2
        eqs_int_dqd = close_equations(
            greens_equations(d1, d1', H_int_dqd, (lead_L, lead_R); order = 2),
            HubbardI(),
        )
        G_int_ng = steady_state_greens(
            eqs_int_dqd;
            parameter = param,
            averages = Dict(d2' * d2 => 0.4),
            lesser = NgAnsatz(),
        )
        @test_throws ArgumentError lesser(G_int_ng, 0.0)

        # Single-orbital interacting Anderson model with proportional two-lead coupling on d1
        lead_L_aim = FermionLead(:L, d1, WideBand(0.4); temperature = 0.2, chemical_potential = 0.9)
        lead_R_aim = FermionLead(:R, d1, WideBand(0.6); temperature = 0.3, chemical_potential = -0.6)
        H_aim_2lead = ε1 * d1' * d1 + ε2 * d2' * d2 + 2.0 * d1' * d1 * d2' * d2
        eqs_aim_hi = close_equations(
            greens_equations(d1, d1', H_aim_2lead, (lead_L_aim, lead_R_aim); order = 2),
            HubbardI(),
        )
        G_aim_ng = steady_state_greens(
            eqs_aim_hi;
            parameter = param,
            averages = Dict(d2' * d2 => 0.45),
            lesser = NgAnsatz(),
        )
        for ω in (-1.5, 0.0, 1.0, 2.5)
            hyb_L = hybridization(lead_L_aim, ω)
            hyb_R = hybridization(lead_R_aim, ω)
            f_eff = imag(hyb_L.lesser + hyb_R.lesser) / (-2.0 * imag(hyb_L.retarded + hyb_R.retarded))
            gr = retarded(G_aim_ng, ω)
            @test lesser(G_aim_ng, ω) ≈ -f_eff * (gr - conj(gr)) atol = 1.0e-13 rtol = 1.0e-13
        end
    end

    @testset "Scalar prefactor on A and off-diagonal propagators (B != A')" begin
        h = FermionSpace(:dot1) ⊗ FermionSpace(:dot2)
        d1 = FermionDestroy(h, :d1, 1)
        d2 = FermionDestroy(h, :d2, 2)
        t_hop = 0.45
        H_dqd = 0.2 * d1' * d1 - 0.3 * d2' * d2 + t_hop * (d1' * d2 + d2' * d1)
        lead_L = FermionLead(:L, d1, WideBand(0.5); temperature = 0.2, chemical_potential = 0.1)
        lead_R = FermionLead(:R, d2, WideBand(0.3); temperature = 0.2, chemical_potential = 0.1)

        # Scalar prefactor A = 2 * d1, B = d1' (off-diagonal in normalization)
        G_unit = steady_state_greens(greens_equations(d1, d1', H_dqd, (lead_L, lead_R); order = 2))
        G_scaled_off = steady_state_greens(
            greens_equations(2 * d1, d1', H_dqd, (lead_L, lead_R); order = 2),
        )
        @test !G_scaled_off.is_diagonal
        for ω in (-1.5, 0.0, 0.8)
            @test retarded(G_scaled_off, ω) ≈ 2.0 * retarded(G_unit, ω) atol = 1.0e-13 rtol = 1.0e-13
        end
        @test_throws ArgumentError advanced(G_scaled_off, 0.0)
        @test_throws ArgumentError spectral_function(G_scaled_off, 0.0)
        @test_throws ArgumentError lesser(G_scaled_off, 0.0)
        @test_throws ArgumentError greater(G_scaled_off, 0.0)
        @test_throws ArgumentError keldysh(G_scaled_off, 0.0)
        @test_throws ArgumentError check_causality(G_scaled_off)
        @test_throws ArgumentError check_sum_rule(G_scaled_off)

        # Diagonal scaled A = 2 * d1, B = 2 * d1'
        G_scaled_diag = steady_state_greens(
            greens_equations(2 * d1, 2 * d1', H_dqd, (lead_L, lead_R); order = 2),
        )
        @test G_scaled_diag.is_diagonal
        for ω in (-1.5, 0.0, 0.8)
            @test retarded(G_scaled_diag, ω) ≈ 4.0 * retarded(G_unit, ω) atol = 1.0e-13 rtol = 1.0e-13
        end
        @test check_causality(G_scaled_diag).passed
        @test check_sum_rule(G_scaled_diag; atol = 1.0e-4).passed

        # Off-diagonal propagator A = d1, B = d2'
        G_off = steady_state_greens(greens_equations(d1, d2', H_dqd, (lead_L, lead_R); order = 2))
        G_quad = steady_state_greens(H_dqd, (lead_L, lead_R), ExactQuadratic())
        @test !G_off.is_diagonal
        for ω in (-2.0, -0.3, 0.5, 1.8)
            @test retarded(G_off, ω) ≈ retarded(G_quad, ω)[1, 2] atol = 1.0e-13 rtol = 1.0e-13
        end
        @test_throws ArgumentError advanced(G_off, 0.0)
        @test_throws ArgumentError spectral_function(G_off, 0.0)
        @test_throws ArgumentError lesser(G_off, 0.0)
        @test_throws ArgumentError greater(G_off, 0.0)
        @test_throws ArgumentError keldysh(G_off, 0.0)
        @test_throws ArgumentError check_causality(G_off)
        @test_throws ArgumentError check_sum_rule(G_off)
    end

    @testset "Bosonic EquilibriumKMS at ω = 0 and scalar identity grading" begin
        hb = FockSpace(:osc)
        hf = FermionSpace(:aux)
        a = Destroy(hb, :a)
        c = FermionDestroy(hf, :c)
        lead_aux = FermionLead(:L, c, WideBand(0.4); temperature = 0.3, chemical_potential = 0.0)

        # Lossless bosonic oscillator with equilibrated lead: Im G^R(0) == 0 must not give NaN
        G_bos = steady_state_greens(
            greens_equations(a, a', 1.5 * a' * a, lead_aux; order = 1);
            lesser = EquilibriumKMS(),
        )
        @test lesser(G_bos, 0.0) === ComplexF64(0.0, 0.0)
        @test !isnan(real(lesser(G_bos, 0.0))) && !isnan(imag(lesser(G_bos, 0.0)))

        # Driven oscillator [a, ω0 a'a + F(a + a')] = ω0 a + F * 1:
        # commutator grading (η = -1) drops scalar identity; anticommutator (η = +1) preserves it
        H_driven = 1.2 * a' * a + 0.5 * (a + a')
        eqs_bos_comm = greens_equations(a, a', H_driven; order = 1, statistics = -1)
        @test hierarchy_report(eqs_bos_comm).is_closed
        @test hierarchy_report(eqs_bos_comm).n_equations == 1

        eqs_anti_1 = greens_equations(a, a', H_driven; order = 1, statistics = 1)
        @test !hierarchy_report(eqs_anti_1).is_closed
        @test hierarchy_report(eqs_anti_1).n_open_terms == 1
        eqs_anti_2 = greens_equations(a, a', H_driven; order = 2, statistics = 1)
        @test hierarchy_report(eqs_anti_2).is_closed
        @test hierarchy_report(eqs_anti_2).n_equations == 2
    end

    @testset "Custom DecouplingRule" begin
        h = FermionSpace(:up) ⊗ FermionSpace(:dn)
        d_up = FermionDestroy(h, :d_up, 1)
        d_dn = FermionDestroy(h, :d_dn, 2)

        H_aim = 0.2 * (d_up' * d_up + d_dn' * d_dn) + 1.5 * d_up' * d_up * d_dn' * d_dn
        lead = FermionLead(:L, d_up, WideBand(0.4); temperature = 0.2, chemical_potential = 0.0)

        eqs_open = greens_equations(d_up, d_up', H_aim, lead; order = 1)
        @test !hierarchy_report(eqs_open).is_closed

        rule = DecouplingRule((term, coeff, tracked) -> [tracked[1] => 0.5 * coeff])
        eqs_custom = close_equations(eqs_open, rule)
        rep_custom = hierarchy_report(eqs_custom)

        @test rep_custom.is_closed
        @test rep_custom.closure_name == "DecouplingRule"
        @test rep_custom.n_dropped_terms == 1

        G_custom = steady_state_greens(eqs_custom)
        for ω in (-1.0, 0.5, 2.0)
            sigma_r = hybridization(lead, ω).retarded
            @test retarded(G_custom, ω) ≈ inv(ω - (0.2 + 0.75) - sigma_r) atol = 1.0e-13
        end
    end

    @testset "ExactClosure error path on open hierarchy" begin
        h = FermionSpace(:up) ⊗ FermionSpace(:dn)
        d_up = FermionDestroy(h, :d_up, 1)
        d_dn = FermionDestroy(h, :d_dn, 2)
        H_aim = 0.3 * (d_up' * d_up + d_dn' * d_dn) + 2.0 * d_up' * d_up * d_dn' * d_dn

        open_eqs = greens_equations(d_up, d_up', H_aim; order = 1)
        @test !hierarchy_report(open_eqs).is_closed
        @test_throws ArgumentError close_equations(open_eqs, ExactClosure())
        @test_throws ArgumentError steady_state_greens(open_eqs)
    end

    @testset "Display and LaTeX rendering" begin
        h = FermionSpace(:up) ⊗ FermionSpace(:dn)
        d_up = FermionDestroy(h, :d_up, 1)
        d_dn = FermionDestroy(h, :d_dn, 2)
        @variables ε_d U_int

        H_aim = ε_d * (d_up' * d_up + d_dn' * d_dn) + U_int * d_up' * d_up * d_dn' * d_dn
        lead = FermionLead(:L, (d_up, d_dn), WideBand(0.4); temperature = 0.2, chemical_potential = 0.0)

        eqs_hi = close_equations(greens_equations(d_up, d_up', H_aim, lead; order = 2), HubbardI())
        eqs_hf = close_equations(greens_equations(d_up, d_up', H_aim, lead; order = 1), Hartree())

        compact_str = sprint(show, eqs_hi)
        plain_str = sprint(show, MIME("text/plain"), eqs_hi)
        latex_mime = sprint(show, MIME("text/latex"), eqs_hi)
        latex_obj = latexify(eqs_hi)
        latex_hf = latexify(eqs_hf)
        report_str = sprint(show, hierarchy_report(eqs_hi))

        @test occursin("GreensEquations", compact_str)
        @test occursin("HubbardI", compact_str)
        @test occursin("⟨⟨", plain_str)
        @test occursin("Σ_L(ω)", plain_str)
        @test occursin("\\begin{aligned}", latex_mime)
        @test occursin("\\end{aligned}", latex_mime)
        @test occursin("\\langle\\!\\langle", latex_mime)
        @test occursin("\\Sigma_{\\mathrm{L}}(\\omega)", latex_mime)
        @test occursin("\\begin{aligned}", String(latex_obj))
        @test occursin("\\langle", String(latex_hf))
        @test occursin("HierarchyReport", report_str)
        @test occursin("is_closed=true", report_str)
    end
end
