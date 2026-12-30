# # Resonant level and Caldeira–Leggett bath
#
# This worked example exercises the two exact steady-state transport and dissipation anchors
# in `NonEquilibriumGreenFunctions.jl`:
#
# 1. A biased fermionic resonant level coupled to two [`LorentzianBand`](@ref) leads solved
#    with [`ExactQuadratic`](@ref), verifying the Meir–Wingreen I–V characteristic and
#    physical invariants.
# 2. A harmonic oscillator coupled to a colored [`OhmicDrude`](@ref) bosonic bath solved with
#    [`CaldeiraLeggettExact`](@ref), comparing [`FullCoupling`](@ref), [`CausalRWA`](@ref),
#    and [`WhiteNoiseMarkov`](@ref) susceptibilities alongside the Euclidean
#    [`matsubara_kernel`](@ref).

using CairoMakie
using NonEquilibriumGreenFunctions

# ## 1. Biased fermionic resonant level

h_dot = FermionSpace(:dot)
d = FermionDestroy(h_dot, :d)
@variables ε::Real

H_dot = ε * d' * d
spec_lead = LorentzianBand(0.25, 4.0)
left = FermionLead(:left, d, spec_lead; temperature = 0.1, chemical_potential = 0.35)
right = FermionLead(:right, d, spec_lead; temperature = 0.1, chemical_potential = -0.35)

G_dot = steady_state_greens(H_dot, (left, right), ExactQuadratic(); parameter = Dict(ε => 0.1))

println("Dot occupation      = ", round(occupation(G_dot, d); digits = 5))
println("Left current I_L    = ", round(particle_current(G_dot, left); digits = 5))
println("Right current I_R   = ", round(particle_current(G_dot, right); digits = 5))
println("Conservation check  = ", check_conservation(G_dot).passed)
println("Invariants report   = ", check_invariants(G_dot).passed)

# Sweep frequency and bias voltage to visualize the broadened Lorentzian spectral peak,
# Landauer transmission, and Meir–Wingreen current step:

ω_grid = range(-2.5, 2.5; length = 300)
A_dot = [spectral_function(G_dot, d, ω) for ω in ω_grid]
T_dot = [transmission(G_dot, left, right, ω) for ω in ω_grid]

bias_grid = range(-2.0, 2.0; length = 81)
I_curve = map(bias_grid) do V
    l = FermionLead(:left, d, spec_lead; temperature = 0.1, chemical_potential = V / 2)
    r = FermionLead(:right, d, spec_lead; temperature = 0.1, chemical_potential = -V / 2)
    G_v = steady_state_greens(H_dot, (l, r), ExactQuadratic(); parameter = Dict(ε => 0.1))
    particle_current(G_v, l)
end

fig_fermion = Figure(; size = (780, 310))
ax1 = Axis(fig_fermion[1, 1]; xlabel = "ω", ylabel = "A(ω), T(ω)", title = "Resonant-level spectrum & transmission")
lines!(ax1, ω_grid, A_dot; color = "#4063D8", linewidth = 2.2, label = "A(ω)")
lines!(ax1, ω_grid, T_dot; color = "#CB3C33", linewidth = 2.0, linestyle = :dash, label = "T(ω)")
axislegend(ax1; position = :rt, framevisible = false)

ax2 = Axis(fig_fermion[1, 2]; xlabel = "Bias V = μ_L - μ_R", ylabel = "Particle current I_L", title = "Meir–Wingreen I–V curve")
lines!(ax2, bias_grid, I_curve; color = "#389826", linewidth = 2.2)
fig_fermion

# ## 2. Caldeira–Leggett harmonic oscillator and Matsubara kernel

hp = PhaseSpace(:osc)
x, p = Position(hp, :x), Momentum(hp, :p)
@variables ω0::Real

H_osc = 0.5 * p^2 + 0.5 * ω0^2 * x^2
spec_bath = OhmicDrude(0.35, 3.5)

bath_full = BosonBath(x, spec_bath; temperature = 0.3, frame = FullCoupling())
bath_rwa = BosonBath(x, spec_bath; temperature = 0.3, frame = CausalRWA())
bath_markov = BosonBath(x, spec_bath; temperature = 0.3, frame = WhiteNoiseMarkov())

G_full = steady_state_greens(H_osc, bath_full, CaldeiraLeggettExact(); parameter = Dict(ω0 => 1.2))
G_rwa = steady_state_greens(H_osc, bath_rwa, CaldeiraLeggettExact(); parameter = Dict(ω0 => 1.2))
G_markov = steady_state_greens(H_osc, bath_markov, CaldeiraLeggettExact(); parameter = Dict(ω0 => 1.2))

cov_full = covariance(G_full)
cov_markov = covariance(G_markov)
println("FullCoupling covariance      = ", (x2 = round(cov_full.x2; digits = 5), p2 = round(cov_full.p2; digits = 5)))
println("WhiteNoiseMarkov covariance  = ", (x2 = round(cov_markov.x2; digits = 5), p2 = round(cov_markov.p2; digits = 5)))
println("FullCoupling invariants      = ", check_invariants(G_full).passed)
println("CausalRWA invariants         = ", check_invariants(G_rwa).passed)

# Plot the dissipative susceptibility across all three frames alongside the periodic
# Euclidean [`matsubara_kernel`](@ref):

ω_pos = range(0.0, 3.2; length = 300)
β = inv(temperature(bath_full))
M = 32
τ_grid = [(j - 1) * β / M for j in 1:M]
K_mat = matsubara_kernel(bath_full, M)

fig_bath = Figure(; size = (780, 310))
ax3 = Axis(fig_bath[1, 1]; xlabel = "ω", ylabel = "Im χ(ω)", title = "Caldeira–Leggett susceptibility")
lines!(ax3, ω_pos, [imag(susceptibility(G_full, ω)) for ω in ω_pos]; color = "#4063D8", linewidth = 2.2, label = "FullCoupling")
lines!(ax3, ω_pos, [imag(susceptibility(G_rwa, ω)) for ω in ω_pos]; color = "#CB3C33", linewidth = 2.0, linestyle = :dash, label = "CausalRWA")
lines!(ax3, ω_pos, [imag(susceptibility(G_markov, ω)) for ω in ω_pos]; color = "#389826", linewidth = 2.0, linestyle = :dot, label = "WhiteNoiseMarkov")
axislegend(ax3; position = :rt, framevisible = false)

ax4 = Axis(fig_bath[1, 2]; xlabel = "Euclidean time τ", ylabel = "K(τ)", title = "Matsubara influence kernel (M = 32)")
scatterlines!(ax4, τ_grid, K_mat; color = "#9558B2", markersize = 5, linewidth = 2.0)
fig_bath
