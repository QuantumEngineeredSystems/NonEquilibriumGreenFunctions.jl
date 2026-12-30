```@raw html
---
layout: home

hero:
  name: NonEquilibriumGreenFunctions.jl
  text: Expression-first non-equilibrium Green's functions for open quantum systems
  tagline: Write microscopic Hamiltonians and physical reservoirs once, derive Zubarev equations and Feshbach–Schur projections transparently, and evaluate exact and approximate Green's functions on a shared algebraic foundation.
  actions:
    - theme: brand
      text: Get started
      link: manual/getting_started/
    - theme: alt
      text: Examples
      link: examples/resonant_level_and_bath/
    - theme: alt
      text: Theory
      link: theory/keldysh_conventions/
    - theme: alt
      text: View on GitHub
      link: https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl
  image:
    src: assets/logo.svg
    alt: NonEquilibriumGreenFunctions.jl logo

features:
  - icon: "Ψ"
    title: Expression-first operators
    details: Re-exports SecondQuantizedAlgebra.jl and adds FermionSpace, FermionDestroy, and FermionCreate with anticommutation normal ordering, multi-site grading, and exact rotating frames.
  - icon: "Σ"
    title: Unified physical reservoirs
    details: Wide-band, Lorentzian, Ohmic–Drude, underdamped, tabulated, and discrete leads and baths with exact retarded hybridizations, FDT noise, pseudomodes, and Matsubara kernels.
  - icon: "G"
    title: Exact steady-state anchors
    details: Exact Landauer/Meir–Wingreen fermionic transport, Caldeira–Leggett oscillators across three coupling frames, and quadratic bosonic Nambu–Keldysh Lindbladians with 0 B scalar hot paths.
  - icon: "∂"
    title: Symbolic Zubarev EOM
    details: Derive frequency-domain Green's-function hierarchies directly from symbolic Hamiltonians, apply Hartree–Fock, Hubbard-I, or custom closures, render LaTeX, and evaluate numerically.
  - icon: "P"
    title: Feshbach–Schur resolvents
    details: Exact Schur, ReplicaFirst, and SidebandFirst projections with analytic derivatives, Delves–Lyness certified poles, biorthogonal residues, and Fisher–Lee scattering matrices.
---
```

```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

`NonEquilibriumGreenFunctions.jl` implements non-equilibrium Green's functions in the
Schwinger–Keldysh and Zubarev formalisms [Keldysh1965, Zubarev1960, Meir1992, Caldeira1983, Kamenev2011](@cite).
It re-exports [SecondQuantizedAlgebra.jl](https://github.com/qojulia/SecondQuantizedAlgebra.jl)
for microscopic Hamiltonians and Lindbladians and shares self-energy and physical invariant
verbs with [KeldyshContraction.jl](https://github.com/oameye/KeldyshContraction.jl).

## Quick start

Define a fermionic resonant level coupled to two biased [`LorentzianBand`](@ref) leads,
compute its steady-state Green's function and Meir–Wingreen particle current, and verify
causality, the spectral sum rule, and current conservation:

```@example home
using NonEquilibriumGreenFunctions

h = FermionSpace(:dot)
d = FermionDestroy(h, :d)
@variables ε::Real

H = ε * d' * d
spec = LorentzianBand(0.25, 5.0)
left = FermionLead(:left, d, spec; temperature = 0.1, chemical_potential = 0.3)
right = FermionLead(:right, d, spec; temperature = 0.1, chemical_potential = -0.3)

G = steady_state_greens(H, (left, right), ExactQuadratic(); parameter = Dict(ε => 0.1))
(
    current = round(particle_current(G, left); digits = 5),
    invariants_passed = check_invariants(G).passed,
)
```

Derive and close a symbolic Zubarev equation-of-motion hierarchy for an interacting Anderson
impurity under [`HubbardI`](@ref):

```@example home
h_up, h_dn = FermionSpace(:up), FermionSpace(:dn)
d_up, d_dn = FermionDestroy(h_up, :d_up), FermionDestroy(h_dn, :d_dn)
@variables U::Real

H_anderson = ε * (d_up' * d_up + d_dn' * d_dn) + U * d_up' * d_up * d_dn' * d_dn
lead = FermionLead(:lead, (d_up, d_dn), WideBand(0.4); temperature = 0.1, chemical_potential = 0.0)

eqs = close_equations(greens_equations(d_up, d_up', H_anderson, lead; order = 2), HubbardI())
G_hi = steady_state_greens(eqs; parameter = Dict(ε => -0.8, U => 2.0), averages = Dict(d_dn' * d_dn => 0.4))
check_sum_rule(G_hi).passed
```

Project a non-Hermitian generator onto its kept port modes with [`feshbach_resolvent`](@ref)
and certify the dressed poles inside a complex-plane disk via [`certified_poles`](@ref):

```@example home
F = ComplexF64[
    1.0 - 0.125im  0.15           0.18  0.0
    0.15           1.2 - 0.125im  0.0   0.16
    0.18           0.0            3.5   0.35
    0.0            0.16           0.35  4.0
]
P = feshbach_resolvent(F, [1, 2])
cert = certified_poles(P, 1.1 - 0.1im, 0.6; n = 64)
(count = cert.count, certified = cert.certified)
```

Explore the [Manual](manual/getting_started.md) for walkthroughs and API guides, the
[Theory](theory/keldysh_conventions.md) pages for sign conventions and derivations, and the
worked examples in the sidebar for end-to-end physical models.
