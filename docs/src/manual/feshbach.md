# Feshbach–Schur resolvent projection

```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

[`feshbach_resolvent`](@ref) projects a Hermitian or non-Hermitian generator ``F`` (either a
dense matrix, a quadratic `SecondQuantizedAlgebra` Hamiltonian, or a quadratic bosonic
`Lindbladian`) onto a kept subspace ``P`` with complement ``Q``:

```math
M(\varepsilon) = F_{PP} + F_{PQ} (\varepsilon I - F_{QQ})^{-1} F_{QP}, \qquad
G^R_P(\varepsilon) = (\varepsilon I - M(\varepsilon))^{-1} = \bigl[(\varepsilon I - F)^{-1}\bigr]_{PP}.
```

The energy-dependent effective Hamiltonian ``M(\varepsilon)`` and its exact derivative
``M'(\varepsilon) = -F_{PQ}(\varepsilon I - F_{QQ})^{-2} F_{QP}`` support three algebraically
equivalent elimination orders ([`ExactSchur`](@ref), [`ReplicaFirst`](@ref), and
[`SidebandFirst`](@ref)), nonlinear eigenvalue root finding ([`poles`](@ref)),
Delves–Lyness contour certification ([`certified_poles`](@ref)), biorthogonal pole residues
([`residue`](@ref)), and Fisher–Lee port scattering matrices ([`scattering_matrix`](@ref)).

For Fisher–Lee scattering unitarity ``S(\varepsilon)^\dagger S(\varepsilon) = I``, the
radiative port damping terms ``-\tfrac{i}{2}\gamma_j`` corresponding to `port_widths[j]`
must already be included in the kept diagonal entries ``F_{P_j, P_j}`` of the generator,
with no additional intrinsic loss or gain.

## Constructing and evaluating projections

```@docs
feshbach_resolvent
FeshbachResolvent
AbstractEliminationOrder
ExactSchur
ReplicaFirst
SidebandFirst
value_and_derivative
```

## Nonlinear poles, certification, residues, and scattering

```@docs
AbstractPoleMethod
BranchNewton
poles
certified_poles
CertifiedPoles
residue
scattering_matrix
```
