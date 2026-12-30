# # Squeezed Nambu–Keldysh parametric oscillator and instability threshold
#
# A parametrically driven bosonic resonator with detuning ``\Delta``, two-photon squeezing
# amplitude ``g``, and single-photon decay ``\kappa`` is governed by the quadratic
# `Lindbladian`
#
# ```math
# H = \Delta a^\dagger a + \frac{g}{2}\bigl((a^\dagger)^2 + a^2\bigr),
# \qquad \mathcal{L}(\rho) = -i[H, \rho] + \kappa \mathcal{D}[a](\rho).
# ```
#
# The system remains dynamically stable for ``g < g_c = \sqrt{\Delta^2 + (\kappa / 2)^2}``.
# This example uses [`NambuKeldysh`](@ref) to track [`growth_rate`](@ref), steady-state
# photon [`occupation`](@ref), and the retarded Nambu spectral function across the parametric
# instability threshold.

using CairoMakie
using NonEquilibriumGreenFunctions

h = FockSpace(:opa)
a = Destroy(h, :a)
@variables Δ::Real g::Real κ::Real

L = hamiltonian_action(Δ * a' * a + 0.5 * g * (a'^2 + a^2)) + κ * dissipator(a)

Δ_val = 0.6
κ_val = 0.8
g_crit = hypot(Δ_val, κ_val / 2)
println("Analytical parametric threshold g_c = ", round(g_crit; digits = 5))

# ## 1. Growth rate and occupation approaching threshold

g_vals = range(0.0, 1.15 * g_crit; length = 120)
rates = Float64[]
occs = Float64[]

for g_val in g_vals
    G = steady_state_greens(
        L,
        NambuKeldysh();
        parameter = Dict(Δ => Δ_val, g => g_val, κ => κ_val),
    )
    r = growth_rate(G)
    push!(rates, r)
    push!(occs, r < -1.0e-4 ? occupation(G, a) : NaN)
end

fig_thresh = Figure(; size = (780, 300))
ax1 = Axis(fig_thresh[1, 1]; xlabel = "Parametric drive g", ylabel = "Growth rate", title = "Dynamical stability boundary")
lines!(ax1, g_vals, rates; color = "#4063D8", linewidth = 2.2)
hlines!(ax1, [0.0]; color = :gray, linestyle = :dot)
vlines!(ax1, [g_crit]; color = "#CB3C33", linestyle = :dash, label = "g_c")
axislegend(ax1; position = :lt, framevisible = false)

ax2 = Axis(fig_thresh[1, 2]; xlabel = "Parametric drive g", ylabel = "Steady-state ⟨a† a⟩", title = "Diverging photon number near g_c")
lines!(ax2, g_vals, occs; color = "#389826", linewidth = 2.2)
vlines!(ax2, [g_crit]; color = "#CB3C33", linestyle = :dash)
ylims!(ax2, 0.0, 8.0)
fig_thresh

# ## 2. Particle and hole spectral signatures with the bosonic Nambu metric

# Because the bosonic Nambu Green's function carries the symplectic metric ``\sigma_z``, the
# particle block ``A_{11}(\omega)`` is positive near ``+\Delta`` while the hole block
# ``A_{22}(\omega)`` is negative near ``-\Delta`` and grows symmetrically under squeezing:

G_sub = steady_state_greens(
    L,
    NambuKeldysh();
    parameter = Dict(Δ => Δ_val, g => 0.75 * g_crit, κ => κ_val),
)
println("Sub-threshold causality passed = ", check_causality(G_sub).passed)
println("Sub-threshold occupation ⟨a†a⟩ = ", round(occupation(G_sub, a); digits = 5))

ωs = range(-2.5, 2.5; length = 300)
A11 = [real(spectral_function(G_sub, ω)[1, 1]) for ω in ωs]
A22 = [real(spectral_function(G_sub, ω)[2, 2]) for ω in ωs]

fig_spec = Figure(; size = (740, 300))
ax_s = Axis(fig_spec[1, 1]; xlabel = "ω", ylabel = "A_ii(ω)", title = "Nambu particle & hole spectral components (g = 0.75 g_c)")
lines!(ax_s, ωs, A11; color = "#4063D8", linewidth = 2.2, label = "A_11(ω) (particle)")
lines!(ax_s, ωs, A22; color = "#CB3C33", linewidth = 2.2, linestyle = :dash, label = "A_22(ω) (hole)")
hlines!(ax_s, [0.0]; color = :gray, linestyle = :dot)
axislegend(ax_s; position = :rt, framevisible = false)
fig_spec
