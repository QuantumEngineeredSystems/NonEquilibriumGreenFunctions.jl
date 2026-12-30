```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

# Physical invariant checks

Every Green's-function solution can be verified against fundamental physical identities
(retarded causality, spectral sum rules, fluctuation–dissipation, KMS detailed balance, and
steady-state current conservation). These verbs extend `KeldyshContraction.jl` directly and
return `KeldyshContraction.InvariantCheckResult` or `KeldyshContraction.InvariantReport`
objects. See [Schwinger–Keldysh conventions](@ref keldysh-conventions) for the exact
identities checked.

## Equilibrium versus biased steady states

[`check_invariants`](@ref) adapts automatically to the physical regime: for an equilibrated
multi-lead system it verifies causality, the spectral sum rule, current conservation, FDT, and
KMS; under finite voltage bias it checks causality, the sum rule, and current conservation,
while calling [`check_fdt`](@ref) explicitly reports the non-equilibrium violation:

```@example invariants
using NonEquilibriumGreenFunctions

h = FermionSpace(:dot)
d = FermionDestroy(h, :d)
H = 0.2 * d' * d
spec = LorentzianBand(0.3, 4.0)

eq_L = FermionLead(:L, d, spec; temperature = 0.2, chemical_potential = 0.0)
eq_R = FermionLead(:R, d, spec; temperature = 0.2, chemical_potential = 0.0)
G_eq = steady_state_greens(H, (eq_L, eq_R), ExactQuadratic())

bias_L = FermionLead(:L, d, spec; temperature = 0.2, chemical_potential = 0.4)
bias_R = FermionLead(:R, d, spec; temperature = 0.2, chemical_potential = -0.4)
G_bias = steady_state_greens(H, (bias_L, bias_R), ExactQuadratic())

(
    eq_checks = [c.name => c.passed for c in check_invariants(G_eq).checks],
    bias_checks = [c.name => c.passed for c in check_invariants(G_bias).checks],
    fdt_under_bias = check_fdt(G_bias).passed,
)
```

## Reference

```@docs
check_causality
check_fdt
check_kms
check_conservation
check_invariants
check_sum_rule
```
