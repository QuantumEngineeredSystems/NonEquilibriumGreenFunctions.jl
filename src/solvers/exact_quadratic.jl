normalize_fermion_leads(lead::FermionLead) = (lead,)
normalize_fermion_leads(leads::Tuple{Vararg{FermionLead}}) = leads
function normalize_fermion_leads(leads::AbstractVector{<:FermionLead})
    return Tuple(leads)
end
function normalize_fermion_leads(leads)
    throw(
        ArgumentError(
            "ExactQuadratic expects a FermionLead or tuple of FermionLead reservoirs, got $(typeof(leads))",
        ),
    )
end

function find_lead_index(G::FermionQuadraticGreens, lead::FermionLead)::Int
    for i in eachindex(G.leads)
        (G.leads[i] === lead || G.leads[i] == lead) && return i
    end
    throw(
        ArgumentError(
            "Lead :$(reservoir_name(lead)) is not attached to this FermionQuadraticGreens",
        ),
    )
end

function discover_fermion_operators(H, leads::Tuple, parameter)::Vector{SQA.Op{FermionAlgebras}}
    ops = SQA.Op{FermionAlgebras}[]
    H_sub = substitute_expression(H, parameter)
    H_sub isa Union{SQA.QAdd, SQA.Op, Number} || throw(
        ArgumentError("Unsupported Hamiltonian type $(typeof(H_sub)) for ExactQuadratic"),
    )
    for op in operator_list_from_expr(H_sub)
        (is_fermion_destroy(op) || is_fermion_create(op)) || throw(
            ArgumentError("ExactQuadratic requires fermionic operators; found `$op`"),
        )
        c = is_fermion_destroy(op) ? op : adjoint(op)
        c in ops || push!(ops, c)
    end
    for lead in leads
        for op in coupling_operators(lead)
            (op isa SQA.Op && is_fermion_destroy(op)) || throw(
                ArgumentError(
                    "FermionLead :$(reservoir_name(lead)) must couple to fermionic annihilation operators, got `$op`",
                ),
            )
            op in ops || push!(ops, op)
        end
    end
    isempty(ops) && throw(
        ArgumentError("ExactQuadratic requires at least one fermionic orbital operator"),
    )
    return ops
end

"""
    steady_state_greens(H, leads, ::ExactQuadratic; parameter = Dict{Any, Any}(), dims = ExactDimension()) -> FermionQuadraticGreens

Solve the exact steady-state non-equilibrium Green's function of a quadratic fermionic
Hamiltonian `H` coupled to one or more statically biased [`FermionLead`](@ref) reservoirs.
"""
function steady_state_greens(
        H,
        leads,
        ::ExactQuadratic;
        parameter = Dict{Any, Any}(),
        dims::AbstractDimensionPolicy = ExactDimension(),
    )
    leads_tuple = normalize_fermion_leads(leads)
    isempty(leads_tuple) && throw(
        ArgumentError("ExactQuadratic requires at least one FermionLead"),
    )
    for lead in leads_tuple
        chemical_potential(lead) isa StaticBias || throw(
            ArgumentError(
                "steady_state_greens with ExactQuadratic requires StaticBias on lead :$(reservoir_name(lead))",
            ),
        )
    end

    operators = discover_fermion_operators(H, leads_tuple, parameter)
    hamiltonian = extract_quadratic_fermion_hamiltonian(H, operators, parameter)

    lead_couplings = Vector{Vector{Int}}(undef, length(leads_tuple))
    for (alpha, lead) in enumerate(leads_tuple)
        indices = Int[]
        for op in coupling_operators(lead)
            idx = find_operator_index(operators, op)
            push!(indices, idx)
        end
        lead_couplings[alpha] = indices
    end

    return FermionQuadraticGreens(operators, hamiltonian, leads_tuple, lead_couplings)
end

"""
    self_energy(G::FermionQuadraticGreens, ω::Real) -> (; retarded, lesser)
    self_energy(G::CaldeiraLeggettGreens, ω::Real) -> (; retarded, lesser, keldysh)
    self_energy(G::NambuKeldyshGreens, ω::Real) -> (; retarded, keldysh)
    self_energy(P::FeshbachResolvent, ε::Number) -> Matrix{ComplexF64}

Evaluate the self-energy of a solved Green's function `G` at real frequency `ω`, or the
projected Feshbach-Schur self-energy `Σ^R(ε) = M(ε) - F_{PP}` of `P` at complex energy `ε`.
"""
function KC.self_energy(G::FermionQuadraticGreens, ω::Real)
    n = size(G.hamiltonian, 1)
    retarded_mat = zeros(ComplexF64, n, n)
    lesser_mat = zeros(ComplexF64, n, n)
    @inbounds for alpha in eachindex(G.leads)
        hyb = hybridization(G.leads[alpha], ω)
        for idx in G.lead_couplings[alpha]
            retarded_mat[idx, idx] += hyb.retarded
            lesser_mat[idx, idx] += hyb.lesser
        end
    end
    return (; retarded = retarded_mat, lesser = lesser_mat)
end

function retarded(G::FermionQuadraticGreens, ω::Real)::Matrix{ComplexF64}
    sigma = KC.self_energy(G, ω)
    return inv(ComplexF64(ω) * I - G.hamiltonian - sigma.retarded)
end

function advanced(G::FermionQuadraticGreens, ω::Real)::Matrix{ComplexF64}
    return Matrix(adjoint(retarded(G, ω)))
end

function lesser(G::FermionQuadraticGreens, ω::Real)::Matrix{ComplexF64}
    sigma = KC.self_energy(G, ω)
    gr = inv(ComplexF64(ω) * I - G.hamiltonian - sigma.retarded)
    return gr * sigma.lesser * Matrix(adjoint(gr))
end

function greater(G::FermionQuadraticGreens, ω::Real)::Matrix{ComplexF64}
    sigma = KC.self_energy(G, ω)
    gr = inv(ComplexF64(ω) * I - G.hamiltonian - sigma.retarded)
    ga = Matrix(adjoint(gr))
    gl = gr * sigma.lesser * ga
    return gl .+ (gr .- ga)
end

function keldysh(G::FermionQuadraticGreens, ω::Real)::Matrix{ComplexF64}
    sigma = KC.self_energy(G, ω)
    gr = inv(ComplexF64(ω) * I - G.hamiltonian - sigma.retarded)
    ga = Matrix(adjoint(gr))
    gl = gr * sigma.lesser * ga
    return 2.0 .* gl .+ (gr .- ga)
end

function spectral_function(G::FermionQuadraticGreens, ω::Real)::Matrix{ComplexF64}
    gr = retarded(G, ω)
    return im .* (gr .- Matrix(adjoint(gr)))
end

function retarded(G::FermionQuadraticGreens, op::SQA.Op, ω::Real)::ComplexF64
    idx = find_operator_index(G.operators, op)
    return retarded(G, ω)[idx, idx]
end

function advanced(G::FermionQuadraticGreens, op::SQA.Op, ω::Real)::ComplexF64
    idx = find_operator_index(G.operators, op)
    return conj(retarded(G, ω)[idx, idx])
end

function lesser(G::FermionQuadraticGreens, op::SQA.Op, ω::Real)::ComplexF64
    idx = find_operator_index(G.operators, op)
    return lesser(G, ω)[idx, idx]
end

function greater(G::FermionQuadraticGreens, op::SQA.Op, ω::Real)::ComplexF64
    idx = find_operator_index(G.operators, op)
    return greater(G, ω)[idx, idx]
end

function keldysh(G::FermionQuadraticGreens, op::SQA.Op, ω::Real)::ComplexF64
    idx = find_operator_index(G.operators, op)
    return keldysh(G, ω)[idx, idx]
end

function spectral_function(G::FermionQuadraticGreens, op::SQA.Op, ω::Real)::Float64
    idx = find_operator_index(G.operators, op)
    return Float64(real(spectral_function(G, ω)[idx, idx]))
end

function deduplicate_breakpoints(raw::Vector{Float64}; tol::Float64 = 1.0e-10)::Vector{Float64}
    finite = Float64[x for x in raw if isfinite(x)]
    isempty(finite) && return Float64[0.0]
    sort!(finite)
    out = Float64[finite[1]]
    @inbounds for i in 2:length(finite)
        if finite[i] - out[end] > tol
            push!(out, finite[i])
        end
    end
    return out
end

function fermion_quadrature_breakpoints(G::FermionQuadraticGreens)::Vector{Float64}
    pts = Float64[]
    if !isempty(G.hamiltonian)
        append!(pts, eigvals(Hermitian(G.hamiltonian)))
    end
    for lead in G.leads
        bias = chemical_potential(lead)
        if bias isa StaticBias
            mu = chemical_potential(bias)
            push!(pts, mu)
            temp = Float64(temperature(lead))
            if temp > 0.0
                push!(pts, mu - 10.0 * temp, mu + 10.0 * temp)
            end
        end
        spec = spectrum(lead)
        if spec isa LorentzianBand
            c = Float64(spec.center)
            w = Float64(spec.width)
            push!(pts, c - w, c, c + w)
        elseif spec isa TabulatedSpectrum
            push!(pts, Float64(spec.frequencies[1]), Float64(spec.frequencies[end]))
        elseif spec isa DiscreteBath
            for f in spec.frequencies
                push!(pts, Float64(f))
            end
        end
    end
    return deduplicate_breakpoints(pts)
end

function occupation(
        G::FermionQuadraticGreens;
        rtol::Real = 1.0e-10,
        atol::Real = 1.0e-12,
    )::Matrix{ComplexF64}
    pts = fermion_quadrature_breakpoints(G)
    inv_two_pi_i = inv(2.0 * π * im)
    rho, _ = quadgk(
        ω -> lesser(G, ω) .* inv_two_pi_i,
        -Inf,
        pts...,
        Inf;
        rtol = Float64(rtol),
        atol = Float64(atol),
        maxevals = 40_000,
    )
    return 0.5 .* (rho .+ Matrix(adjoint(rho)))
end

function occupation(
        G::FermionQuadraticGreens,
        op::SQA.Op;
        rtol::Real = 1.0e-10,
        atol::Real = 1.0e-12,
    )::Float64
    idx = find_operator_index(G.operators, op)
    pts = fermion_quadrature_breakpoints(G)
    inv_two_pi = inv(2.0 * π)
    val, _ = quadgk(
        ω -> imag(lesser(G, ω)[idx, idx]) * inv_two_pi,
        -Inf,
        pts...,
        Inf;
        rtol = Float64(rtol),
        atol = Float64(atol),
        maxevals = 40_000,
    )
    return Float64(val)
end

function transmission(
        G::FermionQuadraticGreens,
        lead_a::FermionLead,
        lead_b::FermionLead,
        ω::Real,
    )::Float64
    idx_a = find_lead_index(G, lead_a)
    idx_b = find_lead_index(G, lead_b)
    gamma_a = -2.0 * imag(hybridization(lead_a, ω).retarded)
    gamma_b = -2.0 * imag(hybridization(lead_b, ω).retarded)
    gr = retarded(G, ω)
    acc = 0.0
    @inbounds for i in G.lead_couplings[idx_a], j in G.lead_couplings[idx_b]
        acc += abs2(gr[i, j])
    end
    return Float64(gamma_a * gamma_b * acc)
end

function meir_wingreen_integrand(
        G::FermionQuadraticGreens,
        lead::FermionLead,
        couplings::Vector{Int},
        ω::Float64,
    )::Float64
    sigma = KC.self_energy(G, ω)
    gr = inv(ComplexF64(ω) * I - G.hamiltonian - sigma.retarded)
    ga = Matrix(adjoint(gr))
    gl = gr * sigma.lesser * ga
    hyb = hybridization(lead, ω)
    gamma = -2.0 * imag(hyb.retarded)
    f_gamma = imag(hyb.lesser)
    acc = 0.0
    @inbounds for idx in couplings
        acc += real(im * (gamma * gl[idx, idx] + f_gamma * (gr[idx, idx] - ga[idx, idx])))
    end
    return acc / (2.0 * π)
end

function meir_wingreen_channel_integrand(
        G::FermionQuadraticGreens,
        lead::FermionLead,
        op_idx::Int,
        ω::Float64,
    )::Float64
    sigma = KC.self_energy(G, ω)
    gr = inv(ComplexF64(ω) * I - G.hamiltonian - sigma.retarded)
    ga = Matrix(adjoint(gr))
    gl = gr * sigma.lesser * ga
    hyb = hybridization(lead, ω)
    gamma = -2.0 * imag(hyb.retarded)
    f_gamma = imag(hyb.lesser)
    val = real(im * (gamma * gl[op_idx, op_idx] + f_gamma * (gr[op_idx, op_idx] - ga[op_idx, op_idx])))
    return val / (2.0 * π)
end

function particle_current(
        G::FermionQuadraticGreens,
        lead::FermionLead;
        rtol::Real = 1.0e-10,
        atol::Real = 1.0e-12,
    )::Float64
    idx = find_lead_index(G, lead)
    couplings = G.lead_couplings[idx]
    pts = fermion_quadrature_breakpoints(G)
    val, _ = quadgk(
        ω -> meir_wingreen_integrand(G, lead, couplings, Float64(ω)),
        -Inf,
        pts...,
        Inf;
        rtol = Float64(rtol),
        atol = Float64(atol),
        maxevals = 40_000,
    )
    return Float64(val)
end

function particle_current(
        G::FermionQuadraticGreens,
        lead::FermionLead,
        op::SQA.Op;
        rtol::Real = 1.0e-10,
        atol::Real = 1.0e-12,
    )::Float64
    idx = find_lead_index(G, lead)
    op_idx = find_operator_index(G.operators, op)
    op_idx in G.lead_couplings[idx] || return 0.0
    pts = fermion_quadrature_breakpoints(G)
    val, _ = quadgk(
        ω -> meir_wingreen_channel_integrand(G, lead, op_idx, Float64(ω)),
        -Inf,
        pts...,
        Inf;
        rtol = Float64(rtol),
        atol = Float64(atol),
        maxevals = 40_000,
    )
    return Float64(val)
end

function energy_current(
        G::FermionQuadraticGreens,
        lead::FermionLead;
        rtol::Real = 1.0e-10,
        atol::Real = 1.0e-12,
    )::Float64
    idx = find_lead_index(G, lead)
    couplings = G.lead_couplings[idx]
    pts = fermion_quadrature_breakpoints(G)
    val, _ = quadgk(
        ω -> Float64(ω) * meir_wingreen_integrand(G, lead, couplings, Float64(ω)),
        -Inf,
        pts...,
        Inf;
        rtol = Float64(rtol),
        atol = Float64(atol),
        maxevals = 40_000,
    )
    return Float64(val)
end
