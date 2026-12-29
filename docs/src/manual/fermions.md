# Fermionic operators

```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

Fermionic modes are defined through `SecondQuantizedAlgebra.OpAlgebra`, so they combine
natively with bosonic modes, spins, `Lindbladian`s, and exact `RotatingFrame` transforms.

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
