```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

# [Feshbach–Schur resolvent projection](@id manual-feshbach)

[`feshbach_resolvent`](@ref) projects a Hermitian or non-Hermitian generator ``F`` (a dense
matrix, a quadratic `SecondQuantizedAlgebra` Hamiltonian, or a quadratic bosonic `Lindbladian`)
onto a kept subspace ``P`` with complement ``Q``. See
[Zubarev EOM and Feshbach projection](@ref zubarev-and-feshbach) for the Schur quotient
identity, exact derivative, Delves–Lyness contour moments, biorthogonal residues, and
Fisher–Lee scattering relation.

## Choosing an elimination order

All three concrete [`AbstractEliminationOrder`](@ref) policies compute the exact same
``(M(\varepsilon), M'(\varepsilon))`` up to floating-point rounding:

- [`ExactSchur`](@ref): general direct LU Schur complement on ``Q``.
- [`ReplicaFirst`](@ref): eliminates ambient/replica block ``R`` into a mediator self-energy before inverting the smaller mediator block ``S`` (uses a diagonal fast path when ``F_{RR}`` is diagonal).
- [`SidebandFirst`](@ref): eliminates mediator/sideband block ``S`` first into an effective ambient operator on ``P \cup R``, then eliminates ``R``.

## Certifying nonlinear poles and scattering

Project a four-mode non-Hermitian resonator network onto its two radiative port modes, certify
the dressed poles inside a complex-plane disk with [`certified_poles`](@ref), and inspect the
Fisher–Lee transmission spectrum from [`scattering_matrix`](@ref):

```@example feshbach
using CairoMakie
using LinearAlgebra: I, norm, tr
using NonEquilibriumGreenFunctions

γ_port = [0.25, 0.25]
F = ComplexF64[
    1.0 - 0.5im * γ_port[1]  0.15                     0.18  0.0
    0.15                     1.2 - 0.5im * γ_port[2]  0.0   0.16
    0.18                     0.0                      3.5   0.35
    0.0                      0.16                     0.35  4.0
]

P = feshbach_resolvent(F, [1, 2]; elimination = ReplicaFirst(), mediator = [3])
center = 1.1 - 0.1im
radius = 0.6
cert = certified_poles(P, center, radius; n = 64)
(
    count = cert.count,
    certified = cert.certified,
    residues_tr = [round(tr(residue(P, λ)); digits = 4) for λ in cert.poles],
    unitarity_err = norm(scattering_matrix(P, 1.1, γ_port)' * scattering_matrix(P, 1.1, γ_port) - I),
)
```

```@example feshbach
θ = range(0, 2π; length = 200)
εs = range(0.2, 2.0; length = 300)
S_trans = [abs2(scattering_matrix(P, ε, γ_port)[2, 1]) for ε in εs]
S_refl = [abs2(scattering_matrix(P, ε, γ_port)[1, 1]) for ε in εs]

fig = Figure(; size = (780, 300))
ax1 = Axis(fig[1, 1]; xlabel = "Re ε", ylabel = "Im ε", title = "Delves–Lyness certified poles")
lines!(ax1, real(center) .+ radius .* cos.(θ), imag(center) .+ radius .* sin.(θ); color = "#4063D8", linestyle = :dash, linewidth = 1.8, label = "Contour")
scatter!(ax1, real.(cert.poles), imag.(cert.poles); color = "#CB3C33", markersize = 12, label = "Certified poles")
axislegend(ax1; position = :rb, framevisible = false)

ax2 = Axis(fig[1, 2]; xlabel = "Frequency ε", ylabel = "|S_ij(ε)|^2", title = "Fisher–Lee scattering spectrum")
lines!(ax2, εs, S_trans; color = "#389826", linewidth = 2.2, label = "T = |S_21|^2")
lines!(ax2, εs, S_refl; color = "#9558B2", linewidth = 2.0, linestyle = :dash, label = "R = |S_11|^2")
ylims!(ax2, -0.05, 1.32)
axislegend(ax2; position = :ct, orientation = :horizontal, framevisible = false)
fig
```

For Fisher–Lee unitarity ``S(\varepsilon)^\dagger S(\varepsilon) = I`` on lossless ports, the
radiative damping ``-\frac{i}{2}\gamma_{e,j}`` must already be included in the kept diagonal
entries of ``F``.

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
