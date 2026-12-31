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

## Real-time transients with `ExactQuadratic`

[`propagate_greens`](@ref) takes the same Hamiltonian and leads as
[`steady_state_greens`](@ref), plus a time span. Values in `parameter` may be functions of
time, and leads may carry a [`StepBias`](@ref) or [`HarmonicBias`](@ref):

```@example transients
using CairoMakie
using NonEquilibriumGreenFunctions

d = FermionDestroy(FermionSpace(:dot), :d)
@variables ε::Real
H = ε * d' * d
band = LorentzianBand(0.25, 4.0)
left = FermionLead(:left, d, band; temperature = 0.1, chemical_potential = StepBias(0.0, 0.7))
right = FermionLead(:right, d, band; temperature = 0.1, chemical_potential = 0.0)

G = propagate_greens(H, (left, right), (-5.0, 40.0), ExactQuadratic(); parameter = Dict(ε => 0.1))

ts = range(-5.0, 40.0; length = 400)
fig = Figure(; size = (740, 300))
ax = Axis(fig[1, 1]; xlabel = "t", ylabel = "Particle current", title = "Response to a bias quench at t = 0")
lines!(ax, ts, [particle_current(G, left, t) for t in ts]; color = "#4063D8", linewidth = 2.2, label = "left")
lines!(ax, ts, [particle_current(G, right, t) for t in ts]; color = "#CB3C33", linewidth = 2.0, linestyle = :dash, label = "right")
axislegend(ax; position = :rt, framevisible = false)
fig
```

The evolution starts from the stationary state of the coupled system ([`PartitionFree`](@ref))
or from a decoupled system whose coupling is switched on at the start ([`Partitioned`](@ref)).
The decoupled system is empty unless occupations are given, as in `Partitioned(d => 1.0)`.

A time-dependent bias shifts the energies of the lead and keeps the occupation of its states
[Jauho1994](@cite).
A finite band therefore moves with the bias, so the long-time limit of the quench above is the
steady state of a left lead with chemical potential `0.7` and a band centered at `0.7`:

```@example transients
shifted = FermionLead(:left, d, LorentzianBand(0.25, 4.0; center = 0.7); temperature = 0.1, chemical_potential = 0.7)
steady = steady_state_greens(H, (shifted, right), ExactQuadratic(); parameter = Dict(ε => 0.1))
(transient = particle_current(G, left, 40.0), steady = particle_current(steady, shifted))
```

Correlation functions take two times, for example `lesser(G, d, t, t′)`.

The method is exact. A [`LorentzianBand`](@ref) lead is one pseudomode attached to a flat
bath, and a pole expansion of the Fermi function turns the memory of every flat bath into a
closed set of linear equations of motion [Croy2009](@cite). For flat baths the same
equations follow from the time-dependent Landauer-Büttiker approach
[Tuovinen2014, Ridley2015](@cite).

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
TransientGreens
steady_state_greens
propagate_greens
AbstractInitialState
PartitionFree
Partitioned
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
