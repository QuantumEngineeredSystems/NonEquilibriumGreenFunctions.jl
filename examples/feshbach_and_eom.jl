# # Symbolic EOM and Feshbach–Schur resolvent projection
#
# This example demonstrates two symbolic and resolvent workflows in
# `NonEquilibriumGreenFunctions.jl`:
#
# 1. Deriving and closing the Zubarev equation-of-motion hierarchy for the single-impurity
#    Anderson model under [`Hartree`](@ref) and [`HubbardI`](@ref) closures, then verifying
#    causality, the spectral sum rule, and the emergence of the two Hubbard bands.
# 2. Constructing a [`FeshbachResolvent`](@ref) for a four-mode non-Hermitian coupled
#    resonator system, certifying nonlinear poles via the Delves–Lyness argument principle,
#    and verifying Fisher–Lee scattering unitarity.

using CairoMakie
using LinearAlgebra: I, norm, tr
using NonEquilibriumGreenFunctions

# ## 1. Anderson impurity model: Hartree–Fock and Hubbard-I EOM

h_up = FermionSpace(:up)
h_dn = FermionSpace(:dn)
d_up = FermionDestroy(h_up, :d_up)
d_dn = FermionDestroy(h_dn, :d_dn)

@variables ε::Real U::Real
H_anderson = ε * (d_up' * d_up + d_dn' * d_dn) + U * d_up' * d_up * d_dn' * d_dn

lead = FermionLead(
    :lead,
    (d_up, d_dn),
    WideBand(0.4);
    temperature = 0.1,
    chemical_potential = 0.0,
)

# Expand the exact Zubarev hierarchy to order 2 and inspect its report.
# Because `n_↓ d_↑` couples to the lead through composite bath commutators, the exact
# hierarchy remains open until an explicit closure policy is applied.
eqs_open = greens_equations(d_up, d_up', H_anderson, lead; order = 2)
rep_open = hierarchy_report(eqs_open)
println(
    "Order-2 Anderson hierarchy: equations = ",
    rep_open.n_equations,
    ", closed = ",
    rep_open.is_closed,
    ", unclosed bath terms = ",
    rep_open.n_unclosed_bath_terms,
)

# Close under Hartree–Fock mean-field decoupling and Hubbard-I atomic-limit decoupling.
eqs_hf = close_equations(eqs_open, Hartree())
eqs_hi = close_equations(eqs_open, HubbardI())

params = Dict(ε => -0.8, U => 2.0)
avgs = Dict(d_dn' * d_dn => 0.4)

G_hf = steady_state_greens(eqs_hf; parameter = params, averages = avgs)
G_hi = steady_state_greens(eqs_hi; parameter = params, averages = avgs)

println("Hartree–Fock A(0.0) = ", round(spectral_function(G_hf, 0.0); digits = 4))
println("Hubbard-I    A(-0.8) = ", round(spectral_function(G_hi, -0.8); digits = 4))
println("Hubbard-I    A(+1.2) = ", round(spectral_function(G_hi, 1.2); digits = 4))
println("Hubbard-I causality  = ", check_causality(G_hi).passed)
println("Hubbard-I sum rule   = ", check_sum_rule(G_hi).passed)

ω_grid = range(-2.5, 3.0; length = 400)
fig_eom = Figure(; size = (740, 300))
ax_eom = Axis(
    fig_eom[1, 1];
    xlabel = "ω",
    ylabel = "A(ω)",
    title = "Anderson impurity spectral function (ε = -0.8, U = 2.0, n_↓ = 0.4)",
)
lines!(ax_eom, ω_grid, [spectral_function(G_hf, ω) for ω in ω_grid]; color = "#4063D8", linewidth = 2.0, linestyle = :dash, label = "Hartree–Fock")
lines!(ax_eom, ω_grid, [spectral_function(G_hi, ω) for ω in ω_grid]; color = "#CB3C33", linewidth = 2.4, label = "Hubbard-I")
axislegend(ax_eom; position = :rt, framevisible = false)
fig_eom

# ## 2. Generic Feshbach–Schur resolvent projection

# Build a 4-mode non-Hermitian system with 2 kept radiative port modes and 2 eliminated modes.
γ_port = [0.25, 0.25]
F_lossless_ports = ComplexF64[
    1.0 - 0.5im * γ_port[1]  0.15                     0.18  0.0
    0.15                     1.2 - 0.5im * γ_port[2]  0.0   0.16
    0.18                     0.0                      3.5   0.35
    0.0                      0.16                     0.35  4.0
]

P_exact = feshbach_resolvent(F_lossless_ports, [1, 2]; elimination = ExactSchur())
P_rep = feshbach_resolvent(
    F_lossless_ports, [1, 2]; elimination = ReplicaFirst(), mediator = [3]
)
P_side = feshbach_resolvent(
    F_lossless_ports, [1, 2]; elimination = SidebandFirst(), mediator = [3]
)

# All three elimination orders satisfy the Schur quotient theorem identically.
ε_probe = 1.1 + 0.05im
vd_exact = value_and_derivative(P_exact, ε_probe)
vd_rep = value_and_derivative(P_rep, ε_probe)
vd_side = value_and_derivative(P_side, ε_probe)
println("Quotient residual (ReplicaFirst):  ", norm(vd_exact.value - vd_rep.value))
println("Quotient residual (SidebandFirst): ", norm(vd_exact.value - vd_side.value))

# Locate and certify the two dressed poles near the bare port band.
center = 1.1 - 0.1im
radius = 0.6
cert = certified_poles(P_exact, center, radius; n = 64)
println("Certified poles count = ", cert.count, ", certified = ", cert.certified)
for λ in cert.poles
    Z = residue(P_exact, λ)
    println("  pole = ", round(λ; digits = 5), ", tr(residue) = ", round(tr(Z); digits = 5))
end

# Verify Fisher–Lee scattering unitarity when port radiation is the only loss channel.
S = scattering_matrix(P_exact, 1.1, γ_port)
println("Scattering unitarity residual ||S'S - I|| = ", norm(S' * S - I))

θ = range(0, 2π; length = 200)
εs = range(0.2, 2.0; length = 300)
S_trans = [abs2(scattering_matrix(P_exact, ε, γ_port)[2, 1]) for ε in εs]
S_refl = [abs2(scattering_matrix(P_exact, ε, γ_port)[1, 1]) for ε in εs]

fig_fb = Figure(; size = (780, 300))
ax1 = Axis(fig_fb[1, 1]; xlabel = "Re ε", ylabel = "Im ε", title = "Delves–Lyness certified poles")
lines!(ax1, real(center) .+ radius .* cos.(θ), imag(center) .+ radius .* sin.(θ); color = "#4063D8", linestyle = :dash, linewidth = 1.8, label = "Contour")
scatter!(ax1, real.(cert.poles), imag.(cert.poles); color = "#CB3C33", markersize = 12, label = "Certified poles")
axislegend(ax1; position = :rb, framevisible = false)

ax2 = Axis(fig_fb[1, 2]; xlabel = "Frequency ε", ylabel = "|S_ij(ε)|^2", title = "Fisher–Lee scattering spectrum")
lines!(ax2, εs, S_trans; color = "#389826", linewidth = 2.2, label = "T = |S_21|^2")
lines!(ax2, εs, S_refl; color = "#9558B2", linewidth = 2.0, linestyle = :dash, label = "R = |S_11|^2")
ylims!(ax2, -0.05, 1.32)
axislegend(ax2; position = :ct, orientation = :horizontal, framevisible = false)
fig_fb
