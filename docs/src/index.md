```@raw html
---
layout: home

hero:
  name: NonEquilibriumGreenFunctions.jl
  text: Expression-first non-equilibrium Green's functions for open quantum systems
  tagline: Write microscopic Hamiltonians and physical reservoirs once, derive equations transparently, and evaluate exact and approximate Green's functions on a shared algebraic foundation.
  actions:
    - theme: brand
      text: Get started
      link: manual/getting_started/
    - theme: alt
      text: Worked example
      link: examples/resonant_level_and_bath/
    - theme: alt
      text: View on GitHub
      link: https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl

features:
  - icon: "Ψ"
    title: Expression-first operators
    details: Re-exports SecondQuantizedAlgebra.jl and adds FermionSpace and FermionDestroy with anticommutation normal ordering and exact rotating frames.
  - icon: "Σ"
    title: Unified physical reservoirs
    details: Wide-band, Lorentzian, Ohmic–Drude, underdamped, tabulated, and discrete baths and leads with exact FDT noise, pseudomodes, and Matsubara kernels.
  - icon: "G"
    title: Exact anchors, EOM, and Feshbach projection
    details: Exact fermionic transport, Caldeira–Leggett oscillators, quadratic Nambu–Keldysh systems, symbolic Zubarev EOM closures, and certified Feshbach–Schur resolvents verified by shared KeldyshContraction.jl invariants.
---
```

```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

`NonEquilibriumGreenFunctions.jl` implements non-equilibrium Green's functions in the
Schwinger–Keldysh formalism [Keldysh1965, Meir1992, Caldeira1983, Kamenev2011](@cite) on top
of `SecondQuantizedAlgebra.jl` and `KeldyshContraction.jl`.

Start with [Getting started](manual/getting_started.md) for the core workflow, or explore
the worked [Resonant level and Caldeira–Leggett bath](examples/resonant_level_and_bath.md)
example.
