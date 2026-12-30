```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

# Fermionic operators

Fermionic modes are registered through `SecondQuantizedAlgebra.OpAlgebra`, so they share
normal ordering, symbolic coefficients, `Lindbladian`s, and exact `RotatingFrame` transforms
with bosonic `FockSpace`, `SpinSpace`, and `NLevelSpace` operators.

## Canonical anticommutation and multi-site grading

Creating operators on a [`FermionSpace`](@ref) automatically enforces the Pauli exclusion
principle (``c^2 = 0``, ``(c^\dagger)^2 = 0``), same-site anticommutation
(``c c^\dagger = 1 - c^\dagger c``), and cross-site anticommutation between distinct fermionic
spaces:

```@example fermions
using NonEquilibriumGreenFunctions

h_up = FermionSpace(:up)
h_dn = FermionSpace(:dn)
d_up = FermionDestroy(h_up, :d_up)
d_dn = FermionDestroy(h_dn, :d_dn)

(
    pauli = d_up * d_up,
    same_site = d_up * d_up',
    cross_site_anticomm = d_up * d_dn + d_dn * d_up,
)
```

Because fermionic parity is declared through `SecondQuantizedAlgebra`'s algebra trait,
fermionic operators automatically commute with bosonic modes, making mixed models such as the
Anderson–Holstein Hamiltonian direct one-liners:

```@example fermions
h_ph = FockSpace(:phonon)
a = Destroy(h_ph, :a)
@variables ε::Real ω0::Real g::Real

H_holstein = ε * d_up' * d_up + ω0 * a' * a + g * d_up' * d_up * (a + a')
commutator(d_up, H_holstein)
```

## Reference

```@docs
FermionAlgebra
FERMION_DESTROY
FERMION_CREATE
FermionAlgebras
FermionSpace
FermionDestroy
FermionCreate
is_fermion_destroy
is_fermion_create
```
