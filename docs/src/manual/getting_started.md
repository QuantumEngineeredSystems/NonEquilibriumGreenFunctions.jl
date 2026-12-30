```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

# Getting started

We follow one coherent workflow across the core layers of `NonEquilibriumGreenFunctions.jl`:
defining microscopic operators and physical reservoirs, evaluating exact steady-state Green's
functions, deriving symbolic Zubarev equations of motion for an interacting impurity, and
projecting a non-Hermitian generator with [`feshbach_resolvent`](@ref).

## Biased fermionic resonant level

Define a fermionic orbital on a [`FermionSpace`](@ref), attach left and right
[`FermionLead`](@ref) reservoirs with a [`LorentzianBand`](@ref) spectrum, and solve the
exact non-interacting steady state with [`steady_state_greens`](@ref) and
[`ExactQuadratic`](@ref):

```@example start
using CairoMakie
using NonEquilibriumGreenFunctions

h = FermionSpace(:dot)
d = FermionDestroy(h, :d)
@variables ε::Real

H = ε * d' * d
spec = LorentzianBand(0.25, 4.0)
left = FermionLead(:left, d, spec; temperature = 0.1, chemical_potential = 0.4)
right = FermionLead(:right, d, spec; temperature = 0.1, chemical_potential = -0.4)

G = steady_state_greens(H, (left, right), ExactQuadratic(); parameter = Dict(ε => 0.15))
(
    occupation = round(occupation(G, d); digits = 4),
    current = round(particle_current(G, left); digits = 5),
    invariants_passed = check_invariants(G).passed,
)
```

Sweeping the bias voltage ``V`` reveals the broadened Lorentzian spectral peak and the
Landauer–Meir–Wingreen current step across the dot resonance:

```@example start
ωs = range(-2.5, 2.5; length = 300)
A_vals = [spectral_function(G, d, ω) for ω in ωs]
T_vals = [transmission(G, left, right, ω) for ω in ωs]

biases = range(-2.0, 2.0; length = 81)
currents = map(biases) do V
    l = FermionLead(:left, d, spec; temperature = 0.1, chemical_potential = V / 2)
    r = FermionLead(:right, d, spec; temperature = 0.1, chemical_potential = -V / 2)
    G_v = steady_state_greens(H, (l, r), ExactQuadratic(); parameter = Dict(ε => 0.15))
    particle_current(G_v, l)
end

fig = Figure(; size = (780, 300))
ax1 = Axis(fig[1, 1]; xlabel = "ω", ylabel = "A(ω), T(ω)", title = "Spectral function & transmission")
lines!(ax1, ωs, A_vals; color = "#4063D8", linewidth = 2.2, label = "A(ω)")
lines!(ax1, ωs, T_vals; color = "#CB3C33", linewidth = 2.0, linestyle = :dash, label = "T(ω)")
axislegend(ax1; position = :rt, framevisible = false)

ax2 = Axis(fig[1, 2]; xlabel = "Bias V = μ_L - μ_R", ylabel = "Particle current I_L", title = "Meir–Wingreen I–V curve")
lines!(ax2, biases, currents; color = "#389826", linewidth = 2.2)
fig
```

## Interacting Anderson impurity via symbolic EOM

For interacting models, [`greens_equations`](@ref) builds the symbolic Zubarev hierarchy
directly from the `SecondQuantizedAlgebra` Hamiltonian, [`close_equations`](@ref) applies a
concrete closure such as [`HubbardI`](@ref), and [`steady_state_greens`](@ref) evaluates the
closed system numerically:

```@example start
h_up, h_dn = FermionSpace(:up), FermionSpace(:dn)
d_up, d_dn = FermionDestroy(h_up, :d_up), FermionDestroy(h_dn, :d_dn)
@variables U::Real

H_and = ε * (d_up' * d_up + d_dn' * d_dn) + U * d_up' * d_up * d_dn' * d_dn
lead = FermionLead(:lead, (d_up, d_dn), WideBand(0.4); temperature = 0.1, chemical_potential = 0.0)

eqs_open = greens_equations(d_up, d_up', H_and, lead; order = 2)
eqs_hi = close_equations(eqs_open, HubbardI())
G_hi = steady_state_greens(
    eqs_hi;
    parameter = Dict(ε => -0.8, U => 2.0),
    averages = Dict(d_dn' * d_dn => 0.4),
)
(
    open_before_closure = !hierarchy_report(eqs_open).is_closed,
    closed_after_hubbard_i = hierarchy_report(eqs_hi).is_closed,
    sum_rule_passed = check_sum_rule(G_hi).passed,
)
```

## Where to go next

- [Fermionic operators](fermions.md): anticommutation normal ordering, multi-site grading, and mixed boson–fermion spaces.
- [Reservoirs and spectral densities](reservoirs.md): choosing spectral densities, bias policies, bosonic coupling frames, pseudomodes, and Matsubara kernels.
- [Exact Green's-function solvers](solvers.md): [`ExactQuadratic`](@ref), [`CaldeiraLeggettExact`](@ref), and [`NambuKeldysh`](@ref).
- [Symbolic equations of motion](eom.md): Zubarev hierarchies, [`Hartree`](@ref), [`HubbardI`](@ref), custom [`DecouplingRule`](@ref) closures, and LaTeX rendering.
- [Feshbach–Schur resolvent projection](feshbach.md): elimination orders, certified poles, residues, and Fisher–Lee scattering matrices.
- [Physical invariant checks](invariants.md): automated causality, sum-rule, FDT, KMS, and current-conservation checks.
- [Schwinger–Keldysh conventions](@ref keldysh-conventions) and [Zubarev EOM and Feshbach projection](@ref zubarev-and-feshbach): mathematical conventions and derivations.

## Package overview

```@docs
NonEquilibriumGreenFunctions
```
