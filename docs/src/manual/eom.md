# Symbolic equations of motion

```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

The Zubarev equation-of-motion (EOM) engine derives frequency-domain retarded and advanced
Green's-function hierarchies directly from symbolic `SecondQuantizedAlgebra` operators and
typed [`FermionLead`](@ref) reservoirs:

```math
\omega \langle\!\langle A; B \rangle\!\rangle_\omega
= \langle [A, B]_\eta \rangle + \langle\!\langle [A, H]_-; B \rangle\!\rangle_\omega,
```

where ``\eta = +1`` for fermionic anticommutators and ``\eta = -1`` for bosonic commutators.
Single-operator fermionic equations receive exact linear lead elimination:
``+\Sigma_\alpha^R(\omega)`` for annihilation operators and
``-\Sigma_\alpha^A(-\omega) = -\overline{\Sigma_\alpha^R(-\omega)}`` for creation
operators. Composite operators coupled to attached leads are flagged in
`unclosed_bath_terms` rather than receiving approximate self-energies silently; closing
them requires an explicit approximation such as [`HubbardI`](@ref) (atomic-limit lead
decoupling) or [`Hartree`](@ref) (truncation to single-particle equations with
Hartree-Fock Wick contractions).

## Deriving and closing hierarchies

Use [`greens_equations`](@ref) to expand the exact symbolic hierarchy to a chosen order,
[`close_equations`](@ref) to close open higher-order correlators and composite bath
couplings using a concrete [`AbstractClosureMethod`](@ref) ([`ExactClosure`](@ref),
[`Hartree`](@ref), [`HubbardI`](@ref), or a custom [`DecouplingRule`](@ref)), and
[`hierarchy_report`](@ref) to inspect tracked unknowns, unclosed bath couplings,
self-energy insertions, and decoupled terms.

```@docs
greens_equations
close_equations
hierarchy_report
LeadSelfEnergyTerm
GreensEquation
GreensEquations
HierarchyReport
```

## Closure policies and numeric evaluation

Closed hierarchies can be lowered directly to an [`EOMGreensSolution`](@ref) via
[`steady_state_greens`](@ref), combining the symbolic retarded matrix with a concrete
[`AbstractLesserClosure`](@ref) ([`EquilibriumKMS`](@ref) or [`NgAnsatz`](@ref)).

```@docs
AbstractClosureMethod
ExactClosure
Hartree
HubbardI
DecouplingRule
AbstractLesserClosure
EquilibriumKMS
NgAnsatz
EOMGreensSolution
```
