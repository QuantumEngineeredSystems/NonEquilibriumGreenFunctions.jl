using Test
using LinearAlgebra: Diagonal, Hermitian, I, LAPACK, eigmax, eigvals, norm
using Random: MersenneTwister
using NonEquilibriumGreenFunctions

@testset "Generic FeshbachResolvent" begin
    @testset "Exact Schur complement identity and validation" begin
        rng = MersenneTwister(202601)
        n = 8
        F = randn(rng, ComplexF64, n, n) - 0.3im * I
        P = [1, 3, 5]
        res = feshbach_resolvent(F, P)

        @test res isa FeshbachResolvent{ExactSchur}
        @test res.kept == P
        @test res.eliminated == [2, 4, 6, 7, 8]
        @test isempty(res.mediator)
        @test isempty(res.replicas)
        @test occursin("FeshbachResolvent", sprint(show, res))

        for ε in (0.7 + 0.1im, -1.3 - 0.25im, 2.4 + 0.0im)
            gr = retarded(res, ε)
            gr_exact = inv(ComplexF64(ε) * I - F)[P, P]
            @test norm(gr - gr_exact) < 1.0e-13

            sigma = self_energy(res, ε)
            @test norm(sigma - (res(ε) - F[P, P])) < 1.0e-14
            @test norm(value_and_derivative(res, ε).value - res(ε)) < 1.0e-14
        end

        # Full kept set (empty eliminated subspace)
        res_full = feshbach_resolvent(F, collect(1:n))
        @test isempty(res_full.eliminated)
        ev_full = value_and_derivative(res_full, 0.5)
        @test ev_full.value == F
        @test iszero(ev_full.derivative)
        @test iszero(self_energy(res_full, 0.5))

        # Validation errors
        @test_throws ArgumentError feshbach_resolvent(zeros(ComplexF64, 2, 3), [1])
        @test_throws ArgumentError feshbach_resolvent(F, Int[])
        @test_throws ArgumentError feshbach_resolvent(F, [1, 1])
        @test_throws ArgumentError feshbach_resolvent(F, [0, 2])
        @test_throws ArgumentError feshbach_resolvent(F, [1, n + 1])
        @test_throws ArgumentError feshbach_resolvent(F, P; elimination = ReplicaFirst())
        @test_throws ArgumentError feshbach_resolvent(F, P; elimination = SidebandFirst(), mediator = [1, 2])
        @test_throws ArgumentError feshbach_resolvent(F, P; elimination = ReplicaFirst(), mediator = [2, 2])
    end

    @testset "Quotient theorem across all three elimination orders" begin
        rng = MersenneTwister(202602)
        n = 10
        P = [1, 2]
        R = [3, 4, 5, 6]
        S = [7, 8, 9, 10]

        # Case 1: Bipartite structure (F_PR == 0, F_RP == 0, diagonal F_RR and F_SS)
        F_bip = zeros(ComplexF64, n, n)
        for i in 1:n
            F_bip[i, i] = (i - 5.5) - 0.15im * (1.0 + 0.1 * i)
        end
        F_bip[P, S] = 0.25 .* randn(rng, ComplexF64, length(P), length(S))
        F_bip[S, P] = 0.25 .* randn(rng, ComplexF64, length(S), length(P))
        F_bip[R, S] = 0.2 .* randn(rng, ComplexF64, length(R), length(S))
        F_bip[S, R] = 0.2 .* randn(rng, ComplexF64, length(S), length(R))

        # Case 2: Fully coupled general non-Hermitian matrix (F_PR != 0, dense F_RR, dense F_SS)
        F_gen = randn(rng, ComplexF64, n, n) - 0.4im * I

        # Case 3: Mixed (diagonal F_RR, dense F_SS, nonzero F_PR)
        F_mix = copy(F_gen)
        F_mix[R, R] = Matrix(Diagonal(ComplexF64[F_gen[r, r] for r in R]))

        for F in (F_bip, F_gen, F_mix)
            res_exact = feshbach_resolvent(F, P; elimination = ExactSchur())
            res_rep = feshbach_resolvent(F, P; elimination = ReplicaFirst(), mediator = S)
            res_sb = feshbach_resolvent(F, P; elimination = SidebandFirst(), mediator = S)

            @test res_rep.mediator == S
            @test res_rep.replicas == R
            @test res_sb.mediator == S
            @test res_sb.replicas == R

            for ε in (0.35 + 0.12im, -1.7 - 0.08im, 2.25)
                ev_ex = value_and_derivative(res_exact, ε)
                ev_rep = value_and_derivative(res_rep, ε)
                ev_sb = value_and_derivative(res_sb, ε)

                @test norm(ev_rep.value - ev_ex.value) < 1.0e-12
                @test norm(ev_sb.value - ev_ex.value) < 1.0e-12
                @test norm(ev_rep.derivative - ev_ex.derivative) < 1.0e-12
                @test norm(ev_sb.derivative - ev_ex.derivative) < 1.0e-12

                @test norm(res_rep(ε) - ev_ex.value) < 1.0e-12
                @test norm(res_sb(ε) - ev_ex.value) < 1.0e-12
            end
        end

        # Edge case: mediator equals full eliminated subspace (empty replicas)
        Q = setdiff(1:n, P)
        res_ex_q = feshbach_resolvent(F_gen, P; elimination = ExactSchur())
        res_rep_q = feshbach_resolvent(F_gen, P; elimination = ReplicaFirst(), mediator = Q)
        res_sb_q = feshbach_resolvent(F_gen, P; elimination = SidebandFirst(), mediator = Q)
        @test isempty(res_rep_q.replicas)
        @test isempty(res_sb_q.replicas)
        for order_res in (res_rep_q, res_sb_q)
            ev = value_and_derivative(order_res, 0.8 + 0.2im)
            ev_ref = value_and_derivative(res_ex_q, 0.8 + 0.2im)
            @test norm(ev.value - ev_ref.value) < 1.0e-12
            @test norm(ev.derivative - ev_ref.derivative) < 1.0e-12
        end
    end

    @testset "Exact derivative against central finite difference" begin
        rng = MersenneTwister(202603)
        n = 7
        F = randn(rng, ComplexF64, n, n) - 0.5im * I
        P = [1, 4]
        S = [5, 6, 7]
        h = 1.0e-6

        for res in (
                feshbach_resolvent(F, P; elimination = ExactSchur()),
                feshbach_resolvent(F, P; elimination = ReplicaFirst(), mediator = S),
                feshbach_resolvent(F, P; elimination = SidebandFirst(), mediator = S),
            )
            for ε in (0.4 + 0.15im, -0.9 - 0.2im)
                ev = value_and_derivative(res, ε)
                fd = (res(ε + h) - res(ε - h)) / (2.0 * h)
                @test norm(ev.derivative - fd) < 1.0e-8
            end
        end
    end

    @testset "Nonlinear poles vs exact full-matrix eigenvalues" begin
        rng = MersenneTwister(202604)
        # Kept modes near 0.0..1.5, eliminated modes well separated near 8.0..12.0
        n = 7
        P = [1, 2, 3]
        Q = [4, 5, 6, 7]
        F = zeros(ComplexF64, n, n)
        F[1, 1] = 0.0 - 0.08im
        F[2, 2] = 0.7 - 0.11im
        F[3, 3] = 1.4 - 0.06im
        F[4, 4] = 8.0 - 0.4im
        F[5, 5] = 9.5 - 0.35im
        F[6, 6] = 11.0 - 0.5im
        F[7, 7] = 12.5 - 0.45im
        F[P, P] .+= 0.12 .* randn(rng, ComplexF64, 3, 3)
        F[P, Q] = 0.35 .* randn(rng, ComplexF64, 3, 4)
        F[Q, P] = 0.35 .* randn(rng, ComplexF64, 4, 3)
        F[Q, Q] .+= 0.2 .* randn(rng, ComplexF64, 4, 4)

        res = feshbach_resolvent(F, P)
        found = poles(res)
        @test length(found) == length(P)

        full_eigs = eigvals(F)
        expected = sort(
            filter(z -> real(z) < 4.0, full_eigs);
            by = real,
        )
        @test length(expected) == length(P)
        for (z_found, z_exact) in zip(found, expected)
            @test abs(z_found - z_exact) < 1.0e-12
        end

        # Explicit custom seeds and BranchNewton options
        found_seeded = poles(res; method = BranchNewton(tol = 1.0e-13, maxiter = 80), seeds = found .+ 0.05)
        @test length(found_seeded) == length(P)
        for (z_found, z_exact) in zip(found_seeded, expected)
            @test abs(z_found - z_exact) < 1.0e-12
        end
    end

    @testset "Delves-Lyness certified_poles" begin
        rng = MersenneTwister(202605)
        n = 6
        P = [1, 2]
        Q = [3, 4, 5, 6]
        F = zeros(ComplexF64, n, n)
        F[1, 1] = -0.3 - 0.07im
        F[2, 2] = 0.4 - 0.09im
        F[3, 3] = 6.0 - 0.25im
        F[4, 4] = 8.0 - 0.3im
        F[5, 5] = 10.0 - 0.2im
        F[6, 6] = 12.0 - 0.35im
        F[P, Q] = 0.3 .* randn(rng, ComplexF64, 2, 4)
        F[Q, P] = 0.3 .* randn(rng, ComplexF64, 4, 2)
        F[Q, Q] .+= 0.15 .* randn(rng, ComplexF64, 4, 4)

        res = feshbach_resolvent(F, P)
        full_eigs = eigvals(F)

        # Circle enclosing both kept-branch poles
        center = 0.05 - 0.08im
        radius = 1.5
        cert = certified_poles(res, center, radius; n = 64)
        @test cert isa CertifiedPoles
        @test cert.certified
        @test cert.count == 2
        @test cert.integer_error < 1.0e-10
        @test cert.doubling_error < 1.0e-10
        @test occursin("CertifiedPoles", sprint(show, cert))

        inside_exact = sort(filter(z -> abs(z - center) < radius, full_eigs); by = real)
        @test length(cert.poles) == length(inside_exact) == 2
        for (z_c, z_e) in zip(cert.poles, inside_exact)
            @test abs(z_c - z_e) < 1.0e-12
        end

        # Circle containing zero poles and zero eigenvalues of F_QQ
        cert_empty = certified_poles(res, -5.0 + 0.0im, 1.0; n = 64)
        @test cert_empty.certified
        @test cert_empty.count == 0
        @test isempty(cert_empty.poles)
        @test cert_empty.integer_error < 1.0e-10
        @test cert_empty.doubling_error < 1.0e-10

        # Circle containing a pole of M(ε) (an eigenvalue of F_QQ) must fail certification
        q_eigs = eigvals(F[Q, Q])
        q_pole = q_eigs[argmin(real.(q_eigs))]
        # Case A: circle encloses q_pole and also the nearby full eigenvalue (zero + pole pair)
        cert_pole_pair = certified_poles(res, q_pole, 0.8; n = 64)
        @test !cert_pole_pair.certified

        # Case B: tightly centred around q_pole so only the pole of M lies inside (winding count = -1)
        nearest_full_dist = minimum(abs(z - q_pole) for z in full_eigs)
        small_r = 0.5 * nearest_full_dist
        if small_r > 1.0e-6
            cert_pole_only = certified_poles(res, q_pole, small_r; n = 64)
            @test !cert_pole_only.certified
            @test cert_pole_only.count == -1
        end
    end

    @testset "Biorthogonal residue vs full spectral projector and Cauchy integral" begin
        rng = MersenneTwister(202606)
        n = 6
        P = [1, 2, 3]
        Q = [4, 5, 6]
        F = zeros(ComplexF64, n, n)
        F[1, 1] = -0.6 - 0.12im
        F[2, 2] = 0.3 - 0.09im
        F[3, 3] = 1.1 - 0.15im
        F[4, 4] = 5.5 - 0.3im
        F[5, 5] = 7.0 - 0.25im
        F[6, 6] = 8.5 - 0.4im
        F[P, P] .+= 0.18 .* randn(rng, ComplexF64, 3, 3)
        F[P, Q] = 0.4 .* randn(rng, ComplexF64, 3, 3)
        F[Q, P] = 0.4 .* randn(rng, ComplexF64, 3, 3)
        F[Q, Q] .+= 0.2 .* randn(rng, ComplexF64, 3, 3)

        res = feshbach_resolvent(F, P)
        found = poles(res)
        @test length(found) == 3

        _, w_full, VL_full, VR_full = LAPACK.geevx!('B', 'V', 'V', 'N', copy(F))

        for λ in found
            R_proj = residue(res, λ)

            # Exact full-matrix rank-1 spectral projector restricted to P x P
            idx = argmin([abs(z - λ) for z in w_full])
            r_vec = VR_full[:, idx]
            l_vec = conj.(VL_full[:, idx])
            R_full = (r_vec[P] * transpose(l_vec[P])) ./ (transpose(l_vec) * r_vec)
            @test norm(R_proj - R_full) < 1.0e-10

            # Independent Cauchy contour integral (1 / 2πi) ∮ retarded(res, ε) dε
            rho = 0.15
            m_nodes = 128
            cauchy = zeros(ComplexF64, length(P), length(P))
            for k in 0:(m_nodes - 1)
                z = cis(2.0 * π * k / m_nodes)
                ε = λ + rho * z
                cauchy .+= (rho * z / m_nodes) .* retarded(res, ε)
            end
            @test norm(R_proj - cauchy) < 1.0e-10
        end
    end

    @testset "Fisher-Lee scattering_matrix unitarity and loss" begin
        rng = MersenneTwister(202607)
        n = 6
        P = [1, 2]
        A = randn(rng, ComplexF64, n, n)
        H0 = 0.5 .* (A .+ Matrix(adjoint(A)))
        port_widths = [0.4, 0.7]

        # Lossless system dressed solely by radiative port widths on kept modes
        F_lossless = copy(H0)
        for (i, p) in enumerate(P)
            F_lossless[p, p] -= 0.5im * port_widths[i]
        end
        res_lossless = feshbach_resolvent(F_lossless, P)

        for ε in (-2.3, -0.5, 0.0, 0.8, 3.1)
            S = scattering_matrix(res_lossless, ε, port_widths)
            @test norm(adjoint(S) * S - Matrix{ComplexF64}(I, 2, 2)) < 1.0e-12
            @test norm(S * adjoint(S) - Matrix{ComplexF64}(I, 2, 2)) < 1.0e-12
        end

        # Adding intrinsic loss makes S strictly sub-unitary
        F_lossy = copy(F_lossless)
        for p in P
            F_lossy[p, p] -= 0.5im * 0.25
        end
        res_lossy = feshbach_resolvent(F_lossy, P)
        for ε in (-1.0, 0.0, 1.0)
            S_lossy = scattering_matrix(res_lossy, ε, port_widths)
            @test eigmax(Hermitian(adjoint(S_lossy) * S_lossy)) < 1.0 - 1.0e-6
        end

        # Validation checks
        @test_throws ArgumentError scattering_matrix(res_lossless, 0.0, [0.4])
        @test_throws ArgumentError scattering_matrix(res_lossless, 0.0, [0.4, -0.1])
    end

    @testset "Symbolic SecondQuantizedAlgebra constructors" begin
        @testset "Fermionic 3-site chain projected onto end sites" begin
            h = FermionSpace(:s1) ⊗ FermionSpace(:s2) ⊗ FermionSpace(:s3)
            c1 = FermionDestroy(h, :c1, 1)
            c2 = FermionDestroy(h, :c2, 2)
            c3 = FermionDestroy(h, :c3, 3)

            @variables e1_s e2_s e3_s t_s
            H = e1_s * c1' * c1 + e2_s * c2' * c2 + e3_s * c3' * c3 +
                t_s * (c1' * c2 + c2' * c1 + c2' * c3 + c3' * c2)
            params = Dict(e1_s => 0.2, e2_s => 1.5, e3_s => -0.4, t_s => 0.6)

            res = feshbach_resolvent(H, [c1, c2, c3]; keep = [c1, c3], parameter = params)
            @test res.kept == [1, 3]
            @test res.eliminated == [2]

            # Exact analytical Schur complement eliminating site 2
            F_exact = ComplexF64[
                0.2 0.6 0.0;
                0.6 1.5 0.6;
                0.0 0.6 -0.4
            ]
            @test norm(res.generator - F_exact) < 1.0e-14

            for ε in (-0.8 + 0.1im, 0.5 + 0.2im, 2.7 - 0.15im)
                t_val = 0.6
                M_exact = ComplexF64[0.2 0.0; 0.0 -0.4] +
                    (t_val^2 / (ε - 1.5)) * ComplexF64[1.0 1.0; 1.0 1.0]
                @test norm(res(ε) - M_exact) < 1.0e-13
                @test norm(retarded(res, ε) - inv(ComplexF64(ε) * I - F_exact)[[1, 3], [1, 3]]) < 1.0e-13
            end
        end

        @testset "Bosonic quadratic Hamiltonian projection" begin
            h = FockSpace(:b1) ⊗ FockSpace(:b2) ⊗ FockSpace(:b3)
            a1 = Destroy(h, :a1, 1)
            a2 = Destroy(h, :a2, 2)
            a3 = Destroy(h, :a3, 3)

            H_b = 1.0 * a1' * a1 + 3.0 * a2' * a2 + 5.0 * a3' * a3 +
                0.4 * (a1' * a2 + a2' * a1) + 0.3 * (a2' * a3 + a3' * a2)
            res_b = feshbach_resolvent(
                H_b,
                [a1, a2, a3];
                keep = [a1],
                elimination = ReplicaFirst(),
                mediator = [a2],
            )
            @test res_b isa FeshbachResolvent{ReplicaFirst}
            @test res_b.kept == [1]
            @test res_b.mediator == [2]
            @test res_b.replicas == [3]

            F_b = ComplexF64[
                1.0 0.4 0.0;
                0.4 3.0 0.3;
                0.0 0.3 5.0
            ]
            for ε in (0.2 + 0.1im, 1.8 - 0.05im)
                @test norm(retarded(res_b, ε) - inv(ComplexF64(ε) * I - F_b)[[1], [1]]) < 1.0e-13
            end
        end

        @testset "Bosonic 2-mode damped Lindbladian projected onto mode a1" begin
            h = FockSpace(:m1) ⊗ FockSpace(:m2)
            a1 = Destroy(h, :a1, 1)
            a2 = Destroy(h, :a2, 2)

            @variables w1_s w2_s g_s k1_s k2_s
            H_2m = w1_s * a1' * a1 + w2_s * a2' * a2 + g_s * (a1' * a2 + a2' * a1)
            L_2m = hamiltonian_action(H_2m) + k1_s * dissipator(a1) + k2_s * dissipator(a2)
            params = Dict(w1_s => 1.0, w2_s => 2.5, g_s => 0.4, k1_s => 0.3, k2_s => 0.6)

            G_nambu = steady_state_greens(L_2m, NambuKeldysh(); parameter = params)
            res_a1 = feshbach_resolvent(L_2m; keep = [a1], parameter = params)
            res_a1_nambu = feshbach_resolvent(L_2m; keep = [a1, a1'], parameter = params)

            @test size(res_a1.generator) == (4, 4)
            @test length(res_a1.kept) == 1
            @test length(res_a1_nambu.kept) == 2

            sigma_z_1 = Diagonal([1.0, -1.0])
            for ω in (-1.5, 0.0, 1.0, 2.2)
                gr_full = retarded(G_nambu, ω)
                idx_a1 = res_a1.kept[1]
                @test retarded(res_a1, ω)[1, 1] ≈ gr_full[idx_a1, idx_a1] atol = 1.0e-13
                @test norm(
                    retarded(res_a1_nambu, ω) * sigma_z_1 -
                        gr_full[res_a1_nambu.kept, res_a1_nambu.kept]
                ) < 1.0e-13
            end

            # With anomalous pairing coupling a1 to a2'
            H_sq = 1.0 * a1' * a1 + 2.0 * a2' * a2 + 0.25 * (a1' * a2' + a1 * a2)
            L_sq = hamiltonian_action(H_sq) + 0.5 * dissipator(a1) + 0.7 * dissipator(a2)
            G_sq = steady_state_greens(L_sq, NambuKeldysh())
            res_sq = feshbach_resolvent(L_sq; keep = [a1, a1'])
            for ω in (-1.2, 0.4, 1.6)
                gr_sq = retarded(G_sq, ω)
                @test norm(
                    retarded(res_sq, ω) * sigma_z_1 - gr_sq[res_sq.kept, res_sq.kept]
                ) < 1.0e-13
            end
        end
    end
end
