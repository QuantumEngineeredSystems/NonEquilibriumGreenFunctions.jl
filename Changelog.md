# Changelog

All notable changes to `NonEquilibriumGreenFunctions.jl` are documented in this file.

## Unreleased

### Added
- Fermionic operator algebra (`FermionAlgebra`, `FermionSpace`, `FermionDestroy`, `FermionCreate`) built on `SecondQuantizedAlgebra.OpAlgebra`.
- Unified reservoir and spectral-density layer (`WideBand`, `LorentzianBand`, `OhmicDrude`, `UnderdampedMode`, `TabulatedSpectrum`, `DiscreteBath`, `FermionLead`, `BosonBath`, `hybridization`, `damping_kernel`, `noise_spectrum`, `pseudomodes`, `matsubara_kernel`).
- Green's-function accessors and physical invariant checks extending `KeldyshContraction.jl` (`check_causality`, `check_sum_rule`, `check_fdt`, `check_kms`, `check_conservation`, `check_invariants`).
- Exact linear steady-state anchors (`ExactQuadratic`, `CaldeiraLeggettExact`, `NambuKeldysh`) via `steady_state_greens`.
