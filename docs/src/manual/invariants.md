# Physical invariant checks

```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

Invariant checks extend `KeldyshContraction.jl` directly (`check_causality`, `check_fdt`,
`check_kms`, `check_conservation`, `check_invariants`) and return
`KeldyshContraction.InvariantCheckResult` or `KeldyshContraction.InvariantReport`, alongside
[`check_sum_rule`](@ref).

```@docs
check_causality
check_fdt
check_kms
check_conservation
check_invariants
check_sum_rule
```
