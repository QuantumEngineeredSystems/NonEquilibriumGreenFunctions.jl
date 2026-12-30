# [Schwinger–Keldysh conventions](@id keldysh-conventions)

This page records the sign and normalization conventions used across the steady-state solvers
and physical invariant checks [Keldysh1965, Meir1992, Caldeira1983, Kamenev2011](@cite). For
usage and solver APIs, see [Exact Green's-function solvers](@ref) and
[Physical invariant checks](@ref).

## Fermionic Green's functions and Landauer transport

For a basis of fermionic annihilation operators ``c_1, \dots, c_N`` with anticommutation
relations ``\{c_i, c_j^\dagger\} = \delta_{ij}``, the real-time Green's functions are defined
(with ``\hbar = 1``) as

```math
\begin{aligned}
G^R_{ij}(t) &= -i \theta(t) \langle \{c_i(t), c_j^\dagger(0)\} \rangle, &
G^A_{ij}(t) &= +i \theta(-t) \langle \{c_i(t), c_j^\dagger(0)\} \rangle, \\
G^<_{ij}(t) &= +i \langle c_j^\dagger(0) c_i(t) \rangle, &
G^>_{ij}(t) &= -i \langle c_i(t) c_j^\dagger(0) \rangle,
\end{aligned}
```

with the Keldysh component ``G^K = G^> + G^< = 2 G^< + (G^R - G^A)``. In the frequency domain,
``G^A(\omega) = [G^R(\omega)]^\dagger`` and the Hermitian spectral function is

```math
A(\omega) = i \bigl( G^R(\omega) - G^A(\omega) \bigr) = -2 \operatorname{Im} G^R(\omega) \succeq 0,
\qquad \int_{-\infty}^{\infty} \frac{d\omega}{2\pi} A(\omega) = I.
```

For a quadratic Hamiltonian ``H = \sum_{ij} h_{ij} c_i^\dagger c_j`` coupled to independent
fermionic leads ``\alpha`` at temperature ``T_\alpha`` and chemical potential ``\mu_\alpha``,
each lead contributes a causal retarded hybridization ``\Sigma_\alpha^R(\omega)`` with level
width ``\Gamma_\alpha(\omega) = -2 \operatorname{Im} \Sigma_\alpha^R(\omega) \ge 0`` and lesser
self-energy ``\Sigma_\alpha^<(\omega) = i f_\alpha(\omega) \Gamma_\alpha(\omega)``, where
``f_\alpha(\omega) = [e^{(\omega - \mu_\alpha) / T_\alpha} + 1]^{-1}``. The steady-state
Dyson and Keldysh equations give

```math
G^R(\omega) = \bigl(\omega I - h - \Sigma^R(\omega)\bigr)^{-1}, \qquad
G^<(\omega) = G^R(\omega) \Sigma^<(\omega) G^A(\omega),
```

with single-particle density matrix ``\rho_{ij} = \langle c_j^\dagger c_i \rangle = \int \frac{d\omega}{2\pi i} G^<_{ij}(\omega)``.
In global thermal equilibrium (``T_\alpha = T``, ``\mu_\alpha = \mu``), the fermionic
fluctuation–dissipation and Kubo–Martin–Schwinger (KMS) relations hold:

```math
G^<(\omega) = -f(\omega)\bigl(G^R(\omega) - G^A(\omega)\bigr) = i f(\omega) A(\omega),
\qquad G^<(\omega) = -e^{-(\omega - \mu)/T} G^>(\omega).
```

The steady-state particle current entering the system from lead ``\alpha`` follows the
Meir–Wingreen formula [Meir1992](@cite),

```math
I_\alpha = \int_{-\infty}^{\infty} \frac{d\omega}{2\pi} \operatorname{Tr}\!\left[
    i \Gamma_\alpha(\omega) G^<(\omega) + i f_\alpha(\omega)\Gamma_\alpha(\omega) \bigl(G^R(\omega) - G^A(\omega)\bigr)
\right],
```

satisfying ``\sum_\alpha I_\alpha = 0`` in steady state, and the transmission between leads
``\alpha`` and ``\beta`` is ``T_{\alpha\beta}(\omega) = \operatorname{Tr}[\Gamma_\alpha(\omega) G^R(\omega) \Gamma_\beta(\omega) G^A(\omega)]``.

## Caldeira–Leggett harmonic oscillator

A harmonic oscillator of mass ``m`` and bare frequency ``\omega_0`` coupled linearly via
``\lambda x`` to a thermal bosonic bath with spectral density ``J(\omega)`` (for ``\omega \ge 0``)
has causal damping kernel ``\tilde{\gamma}(\omega)`` satisfying
``\omega \operatorname{Re}\tilde{\gamma}(\omega) = J(\omega)`` for ``\omega \ge 0`` and
``\tilde{\gamma}(-\omega) = \overline{\tilde{\gamma}(\omega)}`` [Caldeira1983](@cite).

Under full position coupling, the retarded position susceptibility ``\chi(\omega) = -G^R_{xx}(\omega)`` is

```math
\chi(\omega) = \frac{1}{m(\omega_0^2 - \omega^2) - i \omega \lambda^2 \tilde{\gamma}(\omega)},
\qquad A(\omega) = 2 \operatorname{Im}\chi(\omega),
```

satisfying ``\operatorname{Im}\chi(\omega) \ge 0`` for ``\omega \ge 0`` and the ``f``-sum rule

```math
\frac{2 m}{\pi} \int_0^\infty \omega \operatorname{Im}\chi(\omega)\, d\omega = 1.
```

With bath noise spectrum ``S(\omega)``, the Keldysh Green's function is
``G^K(\omega) = -2 i \lambda^2 |\chi(\omega)|^2 S(\omega)``. For full quantum coupling,
``S(\omega) = J(|\omega|)\coth(|\omega| / 2T)`` restores the bosonic fluctuation–dissipation
and KMS identities,

```math
G^K(\omega) = -i A(\omega) \coth\!\left(\frac{\omega}{2T}\right),
\qquad G^<(\omega) = e^{-\omega/T} G^>(\omega).
```

Under classical white-noise Markovian coupling, ``\tilde{\gamma}(\omega) \to \gamma_0 = \operatorname{Re}\tilde{\gamma}(0)``
and ``S(\omega) = 2 \gamma_0 T``, yielding exact classical equipartition
``\langle x^2 \rangle = T / (m \omega_0^2)`` and ``\langle p^2 \rangle = m T``. Under causal
rotating-wave coupling, the susceptibility decomposes into a UHP-analytic positive/negative
frequency pole pair driven by one-sided bath self-energies.

On the Euclidean imaginary-time grid ``\tau_j = (j - 1)\beta / M`` (``\beta = 1 / T``), the
periodic Matsubara influence kernel is

```math
K(\tau) = \frac{1}{\pi} \int_0^\infty J(\omega) \frac{\cosh\bigl(\omega(\beta / 2 - \tau)\bigr)}{\sinh(\beta \omega / 2)}\, d\omega.
```

## Bosonic Nambu–Keldysh systems

For ``N`` bosonic modes collected in the Nambu vector
``v = (a_1, \dots, a_N, a_1^\dagger, \dots, a_N^\dagger)^T``, the equal-time canonical
commutator carries the symplectic metric ``\sigma_z = \operatorname{diag}(I_N, -I_N)``:
``[v, v^\dagger] = \sigma_z``. For a quadratic bosonic Lindbladian with normal Hamiltonian
block ``h``, symmetric pairing block ``g``, loss rates ``\kappa_j``, and incoherent gain rates
``\gamma_j`` (net damping ``\Gamma_j = \kappa_j - \gamma_j``), the drift matrix ``M`` is

```math
M = \begin{pmatrix} h & g \\ -g^* & -h^* \end{pmatrix} - \frac{i}{2} \operatorname{diag}(\Gamma, \Gamma),
```

and the retarded Nambu Green's function includes the metric ``\sigma_z``:

```math
G^R(\omega) = (\omega I - M)^{-1} \sigma_z, \qquad
G^A(\omega) = \bigl[G^R(\omega)\bigr]^\dagger, \qquad
G^K(\omega) = G^R(\omega) \Sigma^K G^A(\omega),
```

where ``\Sigma^K = -i \operatorname{diag}(\kappa + \gamma, \kappa + \gamma)``. Dynamical
stability requires the growth rate ``\max \operatorname{Re}\operatorname{eig}(-i M) < 0``,
in which case the steady-state Nambu covariance ``C = \langle v v^\dagger \rangle`` solves the
continuous Lyapunov equation ``(-i M) C + C (-i M)^\dagger + D = 0`` with
``D = \operatorname{diag}(\kappa, \gamma)``.
