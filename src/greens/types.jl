"""
    AbstractGreensMethod

Abstract supertype for solver methods dispatched by [`steady_state_greens`](@ref) and
related Green's-function solvers.

Concrete Phase 1 methods are [`ExactQuadratic`](@ref), [`CaldeiraLeggettExact`](@ref),
and [`NambuKeldysh`](@ref).
"""
abstract type AbstractGreensMethod end

"""
    AbstractGreensSolution <: KeldyshContraction.AbstractSpectralModel

Abstract supertype for solved Green's-function containers.

Concrete subtypes implement [`retarded`](@ref) and [`lesser`](@ref) (and optionally
[`spectral_function`](@ref), [`susceptibility`](@ref), [`occupation`](@ref),
[`particle_current`](@ref), [`energy_current`](@ref), [`transmission`](@ref),
[`covariance`](@ref), and [`growth_rate`](@ref)). Algebraic Keldysh identities for
[`advanced`](@ref), [`greater`](@ref), [`keldysh`](@ref), and vector-frequency
evaluation are provided by default on this supertype.
"""
abstract type AbstractGreensSolution <: KC.AbstractSpectralModel end

"""
    ExactQuadratic() <: AbstractGreensMethod

Exact solver for non-interacting quadratic fermionic Hamiltonians coupled to one or more
[`FermionLead`](@ref) reservoirs. Gives the steady state via Landauer and Meir-Wingreen
relations, and the real-time evolution via [`propagate_greens`](@ref).

See also [`steady_state_greens`](@ref), [`FermionQuadraticGreens`](@ref),
[`TransientGreens`](@ref).
"""
struct ExactQuadratic <: AbstractGreensMethod end

"""
    CaldeiraLeggettExact() <: AbstractGreensMethod

Exact steady-state solver for a quantum harmonic oscillator coupled linearly to a
thermal [`BosonBath`](@ref) (Caldeira-Leggett model).

See also [`steady_state_greens`](@ref), [`CaldeiraLeggettGreens`](@ref).
"""
struct CaldeiraLeggettExact <: AbstractGreensMethod end

"""
    NambuKeldysh() <: AbstractGreensMethod

Exact steady-state solver for quadratic bosonic open quantum systems in Nambu-Keldysh
form, computing the retarded Nambu Green's function, steady-state covariance, and
dynamical stability growth rate.

See also [`steady_state_greens`](@ref), [`NambuKeldyshGreens`](@ref).
"""
struct NambuKeldysh <: AbstractGreensMethod end

"""
    FermionQuadraticGreens(operators, hamiltonian, leads, lead_couplings) <: AbstractGreensSolution

Steady-state Green's-function solution for a quadratic fermionic system coupled to
fermionic leads.

# Fields
- `operators::Vector{O}`: vector of system fermionic annihilation operators defining the matrix basis.
- `hamiltonian::Matrix{ComplexF64}`: single-particle Hamiltonian matrix in the `operators` basis.
- `leads::L`: tuple of [`FermionLead`](@ref) reservoirs coupled to the system.
- `lead_couplings::Vector{Vector{Int}}`: basis indices coupled to each lead in `leads`.

See also [`ExactQuadratic`](@ref), [`steady_state_greens`](@ref).
"""
struct FermionQuadraticGreens{O <: SQA.Op, L <: Tuple} <: AbstractGreensSolution
    operators::Vector{O}
    hamiltonian::Matrix{ComplexF64}
    leads::L
    lead_couplings::Vector{Vector{Int}}
end

"""
    CaldeiraLeggettGreens(operator, omega0, mass, coupling_scale, bath) <: AbstractGreensSolution
    CaldeiraLeggettGreens(operator, omega0, bath) <: AbstractGreensSolution

Exact steady-state Green's-function solution for a single harmonic mode of bare
frequency `omega0`, effective mass `mass`, and linear coupling scale `coupling_scale`
coupled to a thermal [`BosonBath`](@ref).

# Fields
- `operator::O`: system coupling operator of the harmonic oscillator.
- `omega0::Float64`: bare harmonic oscillator frequency.
- `mass::Float64`: effective oscillator mass (defaults to `1.0` for canonical Fock coordinates).
- `coupling_scale::Float64`: dimensionless linear coupling factor multiplying the canonical coordinate.
- `bath::B`: coupled [`BosonBath`](@ref) reservoir.

See also [`CaldeiraLeggettExact`](@ref), [`steady_state_greens`](@ref).
"""
struct CaldeiraLeggettGreens{O, B <: BosonBath} <: AbstractGreensSolution
    operator::O
    omega0::Float64
    mass::Float64
    coupling_scale::Float64
    bath::B
end

function CaldeiraLeggettGreens(operator::O, omega0::Float64, bath::B) where {O, B <: BosonBath}
    return CaldeiraLeggettGreens{O, B}(operator, omega0, 1.0, 1.0, bath)
end

function compute_nambu_keldysh_self_energy(
        n::Int, diffusion::Matrix{ComplexF64}
    )::Matrix{ComplexF64}
    sigma_k = zeros(ComplexF64, 2 * n, 2 * n)
    @inbounds for i in 1:n
        total_rate = diffusion[i, i] + diffusion[n + i, n + i]
        val = -im * total_rate
        sigma_k[i, i] = val
        sigma_k[n + i, n + i] = val
    end
    return sigma_k
end

"""
    NambuKeldyshGreens(operators, drift, diffusion, hamiltonian, pairing, damping) <: AbstractGreensSolution
    NambuKeldyshGreens(operators, drift, diffusion, hamiltonian, pairing, damping, keldysh_self_energy) <: AbstractGreensSolution

Steady-state Nambu-Keldysh Green's-function solution for a quadratic bosonic open
quantum system.

# Fields
- `operators::Vector{O}`: vector of bosonic mode annihilation operators.
- `drift::Matrix{ComplexF64}`: Nambu dynamical drift matrix.
- `diffusion::Matrix{ComplexF64}`: Nambu Keldysh diffusion matrix.
- `hamiltonian::Matrix{ComplexF64}`: normal quadratic Hamiltonian block.
- `pairing::Matrix{ComplexF64}`: anomalous squeezing or pairing block.
- `damping::Vector{Float64}`: per-mode Markovian damping rates.
- `keldysh_self_energy::Matrix{ComplexF64}`: precomputed Nambu Keldysh self-energy matrix.

See also [`NambuKeldysh`](@ref), [`steady_state_greens`](@ref).
"""
struct NambuKeldyshGreens{O <: SQA.Op} <: AbstractGreensSolution
    operators::Vector{O}
    drift::Matrix{ComplexF64}
    diffusion::Matrix{ComplexF64}
    hamiltonian::Matrix{ComplexF64}
    pairing::Matrix{ComplexF64}
    damping::Vector{Float64}
    keldysh_self_energy::Matrix{ComplexF64}
end

function NambuKeldyshGreens(
        operators::Vector{O},
        drift::Matrix{ComplexF64},
        diffusion::Matrix{ComplexF64},
        hamiltonian::Matrix{ComplexF64},
        pairing::Matrix{ComplexF64},
        damping::Vector{Float64},
    ) where {O <: SQA.Op}
    keldysh_self_energy = compute_nambu_keldysh_self_energy(length(operators), diffusion)
    return NambuKeldyshGreens{O}(
        operators, drift, diffusion, hamiltonian, pairing, damping, keldysh_self_energy
    )
end

"""
    steady_state_greens(generator, reservoirs, method::AbstractGreensMethod; kwargs...)
    steady_state_greens(generator, method::AbstractGreensMethod; kwargs...)
    steady_state_greens(eqs::GreensEquations; kwargs...)

Compute the stationary Green's-function solution of an open quantum system described by
`generator` and `reservoirs`, or lower a closed [`GreensEquations`](@ref) hierarchy.

See also [`ExactQuadratic`](@ref), [`CaldeiraLeggettExact`](@ref), [`NambuKeldysh`](@ref),
[`EOMGreensSolution`](@ref).
"""
function steady_state_greens end

"""
    retarded(G::AbstractGreensSolution, ω)

Evaluate the retarded Green's function ``G^R(\\omega)`` of `G` at frequency `ω` (or at
each frequency in a vector `ω`).

See also [`advanced`](@ref), [`lesser`](@ref), [`spectral_function`](@ref).
"""
function retarded end

"""
    advanced(G::AbstractGreensSolution, ω)

Evaluate the advanced Green's function ``G^A(\\omega) = [G^R(\\omega)]^\\dagger`` of `G`
at frequency `ω` (or at each frequency in a vector `ω`).

See also [`retarded`](@ref), [`lesser`](@ref), [`greater`](@ref).
"""
function advanced end

"""
    lesser(G::AbstractGreensSolution, ω)

Evaluate the lesser Green's function ``G^<(\\omega)`` of `G` at frequency `ω` (or at
each frequency in a vector `ω`).

See also [`greater`](@ref), [`keldysh`](@ref), [`retarded`](@ref).
"""
function lesser end

"""
    greater(G::AbstractGreensSolution, ω)

Evaluate the greater Green's function
``G^>(\\omega) = G^<(\\omega) + G^R(\\omega) - G^A(\\omega)`` of `G` at frequency `ω`
(or at each frequency in a vector `ω`).

See also [`lesser`](@ref), [`keldysh`](@ref), [`retarded`](@ref).
"""
function greater end

"""
    keldysh(G::AbstractGreensSolution, ω)

Evaluate the Keldysh Green's function ``G^K(\\omega) = G^>(\\omega) + G^<(\\omega)`` of
`G` at frequency `ω` (or at each frequency in a vector `ω`).

See also [`lesser`](@ref), [`greater`](@ref), [`retarded`](@ref).
"""
function keldysh end

"""
    spectral_function(G::AbstractGreensSolution, ω)

Evaluate the spectral function ``A(\\omega) = i [G^R(\\omega) - G^A(\\omega)]`` of `G`
at frequency `ω` (or at each frequency in a vector `ω`).

See also [`retarded`](@ref), [`susceptibility`](@ref), [`check_sum_rule`](@ref).
"""
function spectral_function end

"""
    susceptibility(G::AbstractGreensSolution, ω)

Evaluate the linear response susceptibility ``\\chi(\\omega)`` of `G` at frequency `ω`
(or at each frequency in a vector `ω`).

See also [`retarded`](@ref), [`spectral_function`](@ref).
"""
function susceptibility end

"""
    occupation(G::AbstractGreensSolution)
    occupation(G::AbstractGreensSolution, idx)

Compute steady-state mode occupations of `G`.

See also [`lesser`](@ref), [`covariance`](@ref).
"""
function occupation end

"""
    particle_current(G::AbstractGreensSolution, lead)

Compute the steady-state particle current entering the system from `lead`.

See also [`energy_current`](@ref), [`transmission`](@ref), [`check_conservation`](@ref).
"""
function particle_current end

"""
    energy_current(G::AbstractGreensSolution, lead)

Compute the steady-state energy current entering the system from `lead`.

See also [`particle_current`](@ref), [`transmission`](@ref).
"""
function energy_current end

"""
    transmission(G::AbstractGreensSolution, lead_a, lead_b, ω)

Evaluate the Landauer transmission probability ``T_{ab}(\\omega)`` between `lead_a` and
`lead_b` at frequency `ω`.

See also [`particle_current`](@ref), [`energy_current`](@ref).
"""
function transmission end

"""
    covariance(G::AbstractGreensSolution)

Compute the steady-state second-moment covariance matrix of `G`.

See also [`occupation`](@ref), [`growth_rate`](@ref).
"""
function covariance end

"""
    growth_rate(G::AbstractGreensSolution)

Return the largest real part of the dynamical eigenvalues of `G`. Negative values
indicate linear dynamical stability of the steady state.

See also [`covariance`](@ref), [`NambuKeldyshGreens`](@ref).
"""
function growth_rate end

"""
    check_sum_rule(G::AbstractGreensSolution; atol = 1e-4) -> KeldyshContraction.InvariantCheckResult

Verify the spectral sum rule of `G` by numerical quadrature.

- For [`FermionQuadraticGreens`](@ref): checks
  ``\\int_{-\\infty}^{\\infty} \\frac{d\\omega}{2\\pi} A(\\omega) = I``.
- For diagonal [`EOMGreensSolution`](@ref): checks
  ``\\int_{-\\infty}^{\\infty} \\frac{d\\omega}{2\\pi} A(\\omega) = \\langle [A, B]_\\eta \\rangle``.
- For [`CaldeiraLeggettGreens`](@ref): checks the f-sum rule
  ``\\frac{2 m}{\\pi} \\int_{0}^{\\infty} \\omega \\operatorname{Im} \\chi(\\omega) \\, d\\omega = 1``.

See also [`spectral_function`](@ref), [`susceptibility`](@ref), [`check_invariants`](@ref).
"""
function check_sum_rule end

same_shape_add(a::AbstractMatrix, b::AbstractMatrix) = a + b
same_shape_add(a::Number, b::Number) = a + b
function same_shape_add(a, b)
    throw(
        ArgumentError(
            "Green's function components have incompatible types $(typeof(a)) and $(typeof(b))",
        ),
    )
end

subtract_adjoint(x::AbstractMatrix) = x - adjoint(x)
subtract_adjoint(x::Number) = x - adjoint(x)

# Default algebraic Keldysh identities on AbstractGreensSolution
advanced(G::AbstractGreensSolution, ω::Real) = adjoint(retarded(G, ω))
function greater(G::AbstractGreensSolution, ω::Real)
    return same_shape_add(lesser(G, ω), subtract_adjoint(retarded(G, ω)))
end
keldysh(G::AbstractGreensSolution, ω::Real) = same_shape_add(greater(G, ω), lesser(G, ω))
function spectral_function(G::AbstractGreensSolution, ω::Real)
    return im * subtract_adjoint(retarded(G, ω))
end

# KeldyshContraction.AbstractSpectralModel interface
KC.evaluate(G::AbstractGreensSolution, ω::Real) = spectral_function(G, ω)

# Vector-frequency convenience methods
retarded(G::AbstractGreensSolution, ωs::AbstractVector{<:Real}) = [retarded(G, ω) for ω in ωs]
advanced(G::AbstractGreensSolution, ωs::AbstractVector{<:Real}) = [advanced(G, ω) for ω in ωs]
lesser(G::AbstractGreensSolution, ωs::AbstractVector{<:Real}) = [lesser(G, ω) for ω in ωs]
greater(G::AbstractGreensSolution, ωs::AbstractVector{<:Real}) = [greater(G, ω) for ω in ωs]
keldysh(G::AbstractGreensSolution, ωs::AbstractVector{<:Real}) = [keldysh(G, ω) for ω in ωs]
function spectral_function(G::AbstractGreensSolution, ωs::AbstractVector{<:Real})
    return [spectral_function(G, ω) for ω in ωs]
end
function susceptibility(G::AbstractGreensSolution, ωs::AbstractVector{<:Real})
    return [susceptibility(G, ω) for ω in ωs]
end
