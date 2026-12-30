# [Zubarev EOM and Feshbach projection](@id zubarev-and-feshbach)

This page summarizes the mathematical structures behind the symbolic equation-of-motion (EOM)
engine [Zubarev1960, Hubbard1963, Ng1996](@cite) and the Feshbach–Schur resolvent projection
[Feshbach1958, Delves1967, Fisher1981](@cite). For usage and APIs, see
[Symbolic equations of motion](@ref) and [Feshbach–Schur resolvent projection](@ref manual-feshbach).

## Zubarev Green's-function hierarchy

For any two operators ``A`` and ``B`` and grading sign ``\eta \in \{+1, -1\}`` (``\eta = +1``
for fermionic anticommutators ``\{A, B\}``, ``\eta = -1`` for bosonic commutators ``[A, B]``),
the frequency-domain retarded/advanced Zubarev Green's function
``\langle\!\langle A; B \rangle\!\rangle_\omega`` satisfies the exact equation of motion
[Zubarev1960](@cite)

```math
\omega \langle\!\langle A; B \rangle\!\rangle_\omega
= \langle [A, B]_\eta \rangle + \langle\!\langle [A, H]_-; B \rangle\!\rangle_\omega,
```

where ``[A, B]_\eta = AB + \eta BA`` and ``[A, H]_- = AH - HA``. Iterating this identity on
each newly generated operator on the right-hand side builds a hierarchy of coupled linear
equations.

### Exact single-operator lead elimination versus composite closures

When a linear fermionic lead ``\alpha`` tunnels to system orbital ``d_j`` via
``H_T = \sum_k (V_{\alpha k} d_j^\dagger c_{\alpha k} + V_{\alpha k}^* c_{\alpha k}^\dagger d_j)``,
the bath propagators eliminate analytically for single-operator equations:

- Particle channel (``A = d_j``): adds ``+\Sigma_\alpha^R(\omega) \langle\!\langle d_j; B \rangle\!\rangle_\omega``.
- Hole channel (``A = d_j^\dagger``): adds ``-\overline{\Sigma_\alpha^R(-\omega)} \langle\!\langle d_j^\dagger; B \rangle\!\rangle_\omega = -\Sigma_\alpha^A(-\omega) \langle\!\langle d_j^\dagger; B \rangle\!\rangle_\omega``.

For composite operators such as ``n_\downarrow d_\uparrow`` in the single-impurity Anderson
model ``H = \sum_\sigma \varepsilon_\sigma n_\sigma + U n_\uparrow n_\downarrow``, the exact
commutator ``[n_\downarrow d_\uparrow, H_T]_-`` generates bath-assisted spin- and
charge-fluctuation correlators ``[n_\downarrow, H_T]_- d_\uparrow`` that do not close into a
simple self-energy. Two standard closures truncate the hierarchy:

1. **Hartree–Fock decoupling** replaces three-operator fermionic terms by single-operator terms
   weighted by static averages,
   ``c_1^\dagger c_2 c_3 \approx \langle c_1^\dagger c_2 \rangle c_3 - \langle c_1^\dagger c_3 \rangle c_2``,
   yielding a mean-field shifted level ``\varepsilon_\uparrow + U \langle n_\downarrow \rangle``.
2. **Hubbard-I atomic-limit closure** [Hubbard1963](@cite) retains the exact second-order
   density-assisted propagator ``\langle\!\langle n_\downarrow d_\uparrow; d_\uparrow^\dagger \rangle\!\rangle_\omega``,
   drops the bath-assisted fluctuation correlators ``[n_\downarrow, H_T]_- d_\uparrow`` in favor
   of the bare lead self-energy ``\Sigma^R(\omega)``, and Wick-contracts any five-operator
   terms with exact disconnected cumulant subtraction
   ``n_2 n_3 d_1 \approx \langle n_2 \rangle n_3 d_1 + \langle n_3 \rangle n_2 d_1 - \langle n_2 \rangle \langle n_3 \rangle d_1``.
   For the single-impurity Anderson model, this yields the two-pole retarded Green's function

   ```math
   G_\uparrow^R(\omega) = \frac{1 - \langle n_\downarrow \rangle}{\omega - \varepsilon_\uparrow - \Sigma^R(\omega)}
   + \frac{\langle n_\downarrow \rangle}{\omega - \varepsilon_\uparrow - U - \Sigma^R(\omega)}.
   ```

For non-equilibrium proportional couplings to a single orbital, the Ng ansatz [Ng1996](@cite)
reconstructs the lesser component using the effective lead distribution
``f_\mathrm{eff}(\omega) = \operatorname{Im}\Sigma_\mathrm{leads}^<(\omega) / (-2 \operatorname{Im}\Sigma_\mathrm{leads}^R(\omega))``,
giving ``G^<(\omega) = -f_\mathrm{eff}(\omega)(G^R(\omega) - G^A(\omega))``.

## Feshbach–Schur resolvent projection

Given a Hermitian or non-Hermitian matrix generator ``F`` partitioned into a kept subspace
``P`` and its complement ``Q``, the Schur complement defines the energy-dependent effective
Hamiltonian [Feshbach1958](@cite)

```math
M(\varepsilon) = F_{PP} + F_{PQ} (\varepsilon I - F_{QQ})^{-1} F_{QP}, \qquad
\Sigma^R(\varepsilon) = M(\varepsilon) - F_{PP},
```

whose projected resolvent equals the exact ``P``-block of the full resolvent:

```math
G_P^R(\varepsilon) = \bigl(\varepsilon I - M(\varepsilon)\bigr)^{-1} = \bigl[(\varepsilon I - F)^{-1}\bigr]_{PP}.
```

With ``X(\varepsilon) = (\varepsilon I - F_{QQ})^{-1} F_{QP}`` and
``Y(\varepsilon) = F_{PQ} (\varepsilon I - F_{QQ})^{-1}``, the exact energy derivative is

```math
M'(\varepsilon) = -F_{PQ} (\varepsilon I - F_{QQ})^{-2} F_{QP} = -Y(\varepsilon) X(\varepsilon).
```

When ``Q`` further splits into a mediator block ``S`` and a replica/ambient block ``R``,
eliminating ``R`` first (dressing ``S`` by ``\Sigma_S(\varepsilon) = F_{SR}(\varepsilon I - F_{RR})^{-1} F_{RS}``)
or eliminating ``S`` first (dressing ``P \cup R``) produces the exact same ``M(\varepsilon)``
and ``M'(\varepsilon)`` by the Schur quotient identity.

### Nonlinear poles, certification, residues, and scattering

Eigenvalues of ``F`` appear as roots of the nonlinear eigenproblem ``\varepsilon = \lambda(M(\varepsilon))``.
When ``M(\varepsilon)`` is analytic on the closed disk ``|\varepsilon - c| \le \rho`` (no
eigenvalues of ``F_{QQ}`` inside or on the disk), the argument-principle moments [Delves1967](@cite)

```math
s_k = \frac{1}{2\pi i} \oint_{|\varepsilon - c| = \rho} \left(\frac{\varepsilon - c}{\rho}\right)^k
\operatorname{Tr}\!\Bigl[\bigl(\varepsilon I - M(\varepsilon)\bigr)^{-1} \bigl(I - M'(\varepsilon)\bigr)\Bigr]\, d\varepsilon
= \sum_{r = 1}^{s_0} z_r^k
```

count the enclosed poles (``s_0``) and recover all normalized roots ``z_r = (\lambda_r - c) / \rho``
via Newton's identities and a companion matrix, followed by branch Newton polishing using
``M'(\varepsilon)``.

At a semi-simple pole ``\lambda`` of multiplicity ``m`` with right-eigenvector block ``V`` and
transpose left-eigenvector block ``U`` (``U M(\lambda) = \lambda U``), the residue of
``G_P^R(\varepsilon)`` is

```math
\operatorname{Res}_{\varepsilon = \lambda} G_P^R(\varepsilon)
= V \bigl(U (I - M'(\lambda)) V\bigr)^{-1} U.
```

When the kept modes radiate into external ports with linewidths ``\gamma_{e,j} \ge 0`` already
included as ``-\frac{i}{2}\gamma_{e,j}`` on the diagonal of ``F_{PP}``, the Fisher–Lee relation
[Fisher1981](@cite) gives the scattering matrix

```math
S(\varepsilon) = I - i W G_P^R(\varepsilon) W, \qquad W = \operatorname{diag}\!\bigl(\sqrt{\gamma_{e,j}}\bigr),
```

which is unitary (``S(\varepsilon)^\dagger S(\varepsilon) = I``) for real ``\varepsilon``
whenever port radiation is the only loss channel.
