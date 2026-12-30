```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

# Symbolic equations of motion

The Zubarev equation-of-motion (EOM) engine derives frequency-domain Green's-function
hierarchies directly from `SecondQuantizedAlgebra` Hamiltonians and [`FermionLead`](@ref)
reservoirs, applies explicit closure policies, renders the resulting equations in plain text or
LaTeX, and lowers closed hierarchies to numeric steady-state solvers. See
[Zubarev EOM and Feshbach projection](@ref zubarev-and-feshbach) for the underlying algebra.

## Exact hierarchies versus approximate closures

[`greens_equations`](@ref) eliminates linear lead couplings analytically **only** for
single-operator equations (both particle channels ``+\Sigma_\alpha^R(\omega)`` and hole
channels ``-\overline{\Sigma_\alpha^R(-\omega)}`` via [`LeadSelfEnergyTerm`](@ref)). When an
interacting model coupled to leads generates composite operators such as ``n_\downarrow d_\uparrow``,
`greens_equations` records them in `unclosed_bath_terms` so [`hierarchy_report`](@ref) marks
the hierarchy open (`is_closed == false`) and [`ExactClosure`](@ref) refuses to mislabel an
approximation as exact:

```@example eom
using CairoMakie
using Latexify
using NonEquilibriumGreenFunctions

h_up, h_dn = FermionSpace(:up), FermionSpace(:dn)
d_up, d_dn = FermionDestroy(h_up, :d_up), FermionDestroy(h_dn, :d_dn)
@variables ε::Real U::Real

H_and = ε * (d_up' * d_up + d_dn' * d_dn) + U * d_up' * d_up * d_dn' * d_dn
lead = FermionLead(:lead, (d_up, d_dn), WideBand(0.35); temperature = 0.1, chemical_potential = 0.0)

eqs_open = greens_equations(d_up, d_up', H_and, lead; order = 2)
hierarchy_report(eqs_open)
```

Applying [`Hartree`](@ref) produces the single-pole Hartree–Fock mean-field equation (even from
an order-2 hierarchy), while [`HubbardI`](@ref) retains the second-order density-assisted
propagator and applies atomic-limit lead decoupling:

```@example eom
eqs_hf = close_equations(eqs_open, Hartree())
eqs_hi = close_equations(eqs_open, HubbardI())

(
    hf_closed = hierarchy_report(eqs_hf).is_closed,
    hi_closed = hierarchy_report(eqs_hi).is_closed,
    latex_preview = first(split(String(latexify(eqs_hi)), '\n')),
)
```

Lowering both closed hierarchies with [`steady_state_greens`](@ref) makes the splitting of the
single Hartree–Fock resonance into the two Hubbard-I bands at ``\varepsilon`` and
``\varepsilon + U`` immediately visible:

```@example eom
params = Dict(ε => -0.8, U => 2.0)
avgs = Dict(d_dn' * d_dn => 0.4)

G_hf = steady_state_greens(eqs_hf; parameter = params, averages = avgs, lesser = EquilibriumKMS())
G_hi = steady_state_greens(eqs_hi; parameter = params, averages = avgs, lesser = EquilibriumKMS())

ωs = range(-2.5, 3.0; length = 400)
fig = Figure(; size = (740, 300))
ax = Axis(fig[1, 1]; xlabel = "ω", ylabel = "A(ω)", title = "Anderson impurity: Hartree–Fock vs Hubbard-I (n_↓ = 0.4)")
lines!(ax, ωs, [spectral_function(G_hf, ω) for ω in ωs]; color = "#4063D8", linewidth = 2.0, linestyle = :dash, label = "Hartree–Fock")
lines!(ax, ωs, [spectral_function(G_hi, ω) for ω in ωs]; color = "#CB3C33", linewidth = 2.4, label = "Hubbard-I")
axislegend(ax; position = :rt, framevisible = false)
fig
```

## Deriving and closing hierarchies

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

Use [`EquilibriumKMS`](@ref) for equilibrated leads and [`NgAnsatz`](@ref) for biased
proportional single-orbital couplings (or exact multi-orbital single-particle hierarchies, where
`NgAnsatz` evaluates the exact Keldysh lesser formula). Diagonal conjugate, spectral, and
lesser identities require ``B = A^\dagger`` (`G.is_diagonal == true`); off-diagonal propagators
evaluate [`retarded`](@ref) directly.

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
