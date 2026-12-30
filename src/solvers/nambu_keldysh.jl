"""
    steady_state_greens(L::SecondQuantizedAlgebra.Lindbladian, ::NambuKeldysh; parameter = Dict{Any, Any}(), dims = ExactDimension()) -> NambuKeldyshGreens

Solve the steady-state Nambu-Keldysh Green's function and linear stability of a quadratic
bosonic `SecondQuantizedAlgebra.Lindbladian`.
"""
function steady_state_greens(
        L::SQA.Lindbladian,
        ::NambuKeldysh;
        parameter = Dict{Any, Any}(),
        dims::AbstractDimensionPolicy = ExactDimension(),
    )
    extracted = extract_nambu_lindbladian(L, parameter)
    return NambuKeldyshGreens(
        extracted.operators,
        extracted.drift,
        extracted.diffusion,
        extracted.hamiltonian,
        extracted.pairing,
        extracted.damping,
    )
end

function retarded(G::NambuKeldyshGreens, ω::Real)::Matrix{ComplexF64}
    n = length(G.operators)
    gr = inv(ComplexF64(ω) * I - G.drift)
    @inbounds for j in (n + 1):(2 * n), i in 1:(2 * n)
        gr[i, j] = -gr[i, j]
    end
    return gr
end

function advanced(G::NambuKeldyshGreens, ω::Real)::Matrix{ComplexF64}
    return Matrix(adjoint(retarded(G, ω)))
end

function spectral_function(G::NambuKeldyshGreens, ω::Real)::Matrix{ComplexF64}
    gr = retarded(G, ω)
    return im .* (gr .- Matrix(adjoint(gr)))
end

function nambu_retarded_self_energy(G::NambuKeldyshGreens)::Matrix{ComplexF64}
    n = length(G.operators)
    sigma_r = zeros(ComplexF64, 2 * n, 2 * n)
    @inbounds for i in 1:n
        half_rate = 0.5 * G.damping[i]
        sigma_r[i, i] = ComplexF64(0.0, -half_rate)
        sigma_r[n + i, n + i] = ComplexF64(0.0, half_rate)
    end
    return sigma_r
end

function nambu_keldysh_self_energy(G::NambuKeldyshGreens)::Matrix{ComplexF64}
    n = length(G.operators)
    sigma_k = zeros(ComplexF64, 2 * n, 2 * n)
    @inbounds for i in 1:n
        total_rate = G.diffusion[i, i] + G.diffusion[n + i, n + i]
        val = -im * total_rate
        sigma_k[i, i] = val
        sigma_k[n + i, n + i] = val
    end
    return sigma_k
end

function KC.self_energy(G::NambuKeldyshGreens, ::Real)
    return (; retarded = nambu_retarded_self_energy(G), keldysh = nambu_keldysh_self_energy(G))
end

function keldysh(G::NambuKeldyshGreens, ω::Real)::Matrix{ComplexF64}
    gr = retarded(G, ω)
    return gr * nambu_keldysh_self_energy(G) * Matrix(adjoint(gr))
end

function lesser(G::NambuKeldyshGreens, ω::Real)::Matrix{ComplexF64}
    gr = retarded(G, ω)
    ga = Matrix(adjoint(gr))
    gk = gr * nambu_keldysh_self_energy(G) * ga
    return 0.5 .* (gk .- (gr .- ga))
end

function greater(G::NambuKeldyshGreens, ω::Real)::Matrix{ComplexF64}
    gr = retarded(G, ω)
    ga = Matrix(adjoint(gr))
    gk = gr * nambu_keldysh_self_energy(G) * ga
    return 0.5 .* (gk .+ (gr .- ga))
end

function growth_rate(G::NambuKeldyshGreens)::Float64
    dyn = -im .* G.drift
    return Float64(maximum(real, eigvals(dyn)))
end

function covariance(G::NambuKeldyshGreens; stability_tol::Real = 1.0e-12)::Matrix{ComplexF64}
    rate = growth_rate(G)
    scale = max(1.0, Float64(norm(G.drift)))
    rate < -Float64(stability_tol) * scale || throw(
        ArgumentError(
            "Cannot compute steady-state Nambu covariance for a dynamically unstable or marginal system (growth_rate = $rate)",
        ),
    )
    dyn = -im .* G.drift
    cov = sylvester(dyn, Matrix(adjoint(dyn)), G.diffusion)
    return 0.5 .* (cov .+ Matrix(adjoint(cov)))
end

function occupation(G::NambuKeldyshGreens, op::SQA.Op)::Float64
    idx = find_operator_index(G.operators, op)
    n = length(G.operators)
    cov = covariance(G)
    return Float64(real(cov[n + idx, n + idx]))
end

function occupation(G::NambuKeldyshGreens)::Vector{Float64}
    n = length(G.operators)
    cov = covariance(G)
    return Float64[real(cov[n + i, n + i]) for i in 1:n]
end
