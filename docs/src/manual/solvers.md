```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

# Exact Green's-function solvers

[`steady_state_greens`](@ref) dispatches on the microscopic Hamiltonian or `Lindbladian`, the
attached reservoirs, and a concrete [`AbstractGreensMethod`](@ref). All steady-state solutions
subtype [`AbstractGreensSolution`](@ref) (which implements `KeldyshContraction.AbstractSpectralModel`
via `KeldyshContraction.evaluate`). See [Schwinger–Keldysh conventions](@ref keldysh-conventions)
for the exact definitions.

## Choosing an exact anchor

| Method | Input model | Solution type | Key observables |
| :-- | :-- | :-- | :-- |
| [`ExactQuadratic`](@ref) | Quadratic fermionic `H` + [`FermionLead`](@ref)s | [`FermionQuadraticGreens`](@ref) | `transmission`, `particle_current`, `energy_current`, `occupation` |
| [`CaldeiraLeggettExact`](@ref) | Single harmonic `H` + [`BosonBath`](@ref) | [`CaldeiraLeggettGreens`](@ref) | `susceptibility`, `covariance` (`x2`, `p2`), `spectral_function` |
| [`NambuKeldysh`](@ref) | Quadratic bosonic `Lindbladian` | [`NambuKeldyshGreens`](@ref) | `growth_rate`, `covariance`, `occupation`, Nambu `retarded`/`keldysh` |

## Comparing Caldeira–Leggett coupling frames

The three [`BosonBath`](@ref) coupling frames share the exact same harmonic Hamiltonian and
[`OhmicDrude`](@ref) spectrum, letting you compare counter-rotating, causal RWA, and classical
Markovian behavior side by side:

```@example solvers
using CairoMakie
using NonEquilibriumGreenFunctions

hp = PhaseSpace(:osc)
x, p = Position(hp, :x), Momentum(hp, :p)
H_osc = 0.5 * p^2 + 0.5 * 1.2^2 * x^2
spec = OhmicDrude(0.4, 3.0)

G_full = steady_state_greens(H_osc, BosonBath(x, spec; temperature = 0.5, frame = FullCoupling()), CaldeiraLeggettExact())
G_rwa = steady_state_greens(H_osc, BosonBath(x, spec; temperature = 0.5, frame = CausalRWA()), CaldeiraLeggettExact())
G_markov = steady_state_greens(H_osc, BosonBath(x, spec; temperature = 0.5, frame = WhiteNoiseMarkov()), CaldeiraLeggettExact())

ωs = range(0.0, 3.0; length = 300)
fig = Figure(; size = (740, 300))
ax = Axis(fig[1, 1]; xlabel = "ω", ylabel = "Im χ(ω)", title = "Dissipative susceptibility across coupling frames")
lines!(ax, ωs, [imag(susceptibility(G_full, ω)) for ω in ωs]; color = "#4063D8", linewidth = 2.2, label = "FullCoupling")
lines!(ax, ωs, [imag(susceptibility(G_rwa, ω)) for ω in ωs]; color = "#CB3C33", linewidth = 2.0, linestyle = :dash, label = "CausalRWA")
lines!(ax, ωs, [imag(susceptibility(G_markov, ω)) for ω in ωs]; color = "#389826", linewidth = 2.0, linestyle = :dot, label = "WhiteNoiseMarkov")
axislegend(ax; position = :rt, framevisible = false)
fig
```

Notice that [`WhiteNoiseMarkov`](@ref) satisfies exact classical equipartition
(``\langle x^2 \rangle = T / (m \omega_0^2)``, ``\langle p^2 \rangle = m T``), whereas
[`FullCoupling`](@ref) includes zero-point quantum fluctuations:

```@example solvers
(
    full = covariance(G_full),
    markov = covariance(G_markov),
    classical_equipartition = (x2 = 0.5 / 1.2^2, p2 = 0.5),
)
```

## Parametric squeezing and stability with `NambuKeldysh`

For quadratic bosonic Lindbladians with two-photon squeezing, [`NambuKeldysh`](@ref) computes
the exact Nambu Green's functions (including the bosonic metric ``\sigma_z``), the dynamical
[`growth_rate`](@ref), and the steady-state [`covariance`](@ref):

```@example solvers
hf = FockSpace(:opa)
a = Destroy(hf, :a)
@variables Δ::Real g::Real κ::Real

L = hamiltonian_action(Δ * a' * a + 0.5 * g * (a'^2 + a^2)) + κ * dissipator(a)
G_nk = steady_state_greens(L, NambuKeldysh(); parameter = Dict(Δ => 0.5, g => 0.35, κ => 0.6))
(
    growth_rate = round(growth_rate(G_nk); digits = 5),
    occupation = round(occupation(G_nk, a); digits = 5),
    causal = check_causality(G_nk).passed,
)
```

## Solver methods and solutions

```@docs
AbstractGreensMethod
AbstractGreensSolution
ExactQuadratic
CaldeiraLeggettExact
NambuKeldysh
FermionQuadraticGreens
CaldeiraLeggettGreens
NambuKeldyshGreens
steady_state_greens
```

## Green's-function components and observables

```@docs
retarded
advanced
lesser
greater
keldysh
self_energy
spectral_function
susceptibility
occupation
particle_current
energy_current
transmission
covariance
growth_rate
```

## Symbolic extraction helpers

```@docs
evaluate_numeric_coeff
extract_quadratic_fermion_hamiltonian
extract_harmonic_frequency
extract_nambu_lindbladian
```
