# Exact Green's-function solvers

```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

[`steady_state_greens`](@ref) dispatches on the microscopic Hamiltonian or Lindbladian, the
attached reservoirs, and a concrete [`AbstractGreensMethod`](@ref).

## Solver methods and solutions

```@docs
AbstractGreensMethod
AbstractGreensSolution
AbstractDimensionPolicy
ExactDimension
TruncatedDimension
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
