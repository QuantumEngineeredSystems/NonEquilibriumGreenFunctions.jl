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
        eqs_hi = close_equations(eqs_2, HubbardI())
        rep_hi = hierarchy_report(eqs_hi)

        @test rep_hi.is_closed
        @test rep_hi.n_equations == 2
        @test rep_hi.n_open_terms == 0
        @test rep_hi.closure_name == "HubbardI"
        @test rep_hi.n_self_energy_terms == 2

        eps_val = -1.0
        u_val = 2.5
        n_down = 0.42
        G_hi = steady_state_greens(
            eqs_hi;
            parameter = Dict(ε_d => eps_val, U_int => u_val),
            averages = Dict(d_dn' * d_dn => n_down),
            lesser = EquilibriumKMS(),
        )

        for ω in (-4.0, -1.0, 0.0, 0.7, 1.5, 4.0)
            sigma_r = hybridization(lead, ω).retarded
            gr_hi_exact =
                (1.0 - n_down) / (ω - eps_val - sigma_r) +
                n_down / (ω - eps_val - u_val - sigma_r)
            @test retarded(G_hi, ω) ≈ gr_hi_exact atol = 1.0e-13 rtol = 1.0e-13
            @test advanced(G_hi, ω) ≈ conj(gr_hi_exact) atol = 1.0e-13 rtol = 1.0e-13
            @test spectral_function(G_hi, ω) ≈ -2.0 * imag(gr_hi_exact) atol = 1.0e-13 rtol = 1.0e-13
        end

        @test check_causality(G_hi).passed
        @test check_sum_rule(G_hi; atol = 1.0e-4).passed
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
