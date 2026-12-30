# Getting started

```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

`NonEquilibriumGreenFunctions.jl` re-exports `SecondQuantizedAlgebra.jl`, so microscopic
Hamiltonians and Lindbladians are written directly with symbolic bosonic, spin, or fermionic
operators and coupled to typed physical reservoirs.

## Biased fermionic resonant level

Define a fermionic orbital on a [`FermionSpace`](@ref), attach two [`FermionLead`](@ref)
reservoirs with a [`LorentzianBand`](@ref) spectral density, and compute the exact
non-interacting steady-state Green's function with [`steady_state_greens`](@ref) and
[`ExactQuadratic`](@ref):

```julia
using NonEquilibriumGreenFunctions

h = FermionSpace(:dot)
@qnumbers d::FermionDestroy(h)
@variables ε::Real

H = ε * d' * d
spec = LorentzianBand(0.25, 5.0)
left = FermionLead(:left, d, spec; temperature = 0.1, chemical_potential = 0.2)
right = FermionLead(:right, d, spec; temperature = 0.1, chemical_potential = -0.2)

G = steady_state_greens(H, (left, right), ExactQuadratic(); parameter = Dict(ε => 0.1))
particle_current(G, left)
check_conservation(G)
```

## Next steps

- [Fermionic operators](fermions.md) introduces [`FermionSpace`](@ref) and anticommutation rules.
- [Reservoirs and spectral densities](reservoirs.md) covers bosonic baths, fermionic leads, and Matsubara kernels.
- [Exact Green's-function solvers](solvers.md) details [`ExactQuadratic`](@ref), [`CaldeiraLeggettExact`](@ref), and [`NambuKeldysh`](@ref).
- [Symbolic equations of motion](eom.md) covers Zubarev Green's-function hierarchies, [`Hartree`](@ref) and [`HubbardI`](@ref) closures, and numeric evaluation.
- [Feshbach–Schur resolvent projection](feshbach.md) documents [`feshbach_resolvent`](@ref), Delves–Lyness [`certified_poles`](@ref), [`residue`](@ref), and Fisher–Lee [`scattering_matrix`](@ref).
- [Physical invariant checks](invariants.md) documents automated causality, FDT, KMS, and conservation checks.
- Worked examples: [Resonant level and Caldeira–Leggett bath](../examples/resonant_level_and_bath.md) and [Symbolic EOM and Feshbach–Schur projection](../examples/feshbach_and_eom.md).

## Package docstring

```@docs
NonEquilibriumGreenFunctions
```
