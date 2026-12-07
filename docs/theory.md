# Physics background

This page summarises the theory that the package implements and, at each step, names the
function that computes the corresponding object. The full derivations are in
{cite:t}`MottolaVaulin2006` (Sec. III); the page {doc}`implementation` lists every implemented formula and shows how it
follows from the paper.

## Conventions

- Spacetime is 4-dimensional with signature $(-,+,+,+)$, as in {cite:p}`MottolaVaulin2006`. All notebooks and tests use
  this signature.
- Curvature conventions are those of SageMath (the same as Misner–Thorne–Wheeler and Wald):
  the Ricci tensor is $R_{\mu\nu} = R^{\rho}{}_{\mu\rho\nu}$, and the 2-sphere has $R > 0$.
- $\nabla$ is the Levi-Civita connection, $\Box = g^{\mu\nu}\nabla_\mu\nabla_\nu$, and symmetrisation
  is $T_{(\mu\nu)} = \tfrac{1}{2}(T_{\mu\nu} + T_{\nu\mu})$.

## The trace anomaly

Quantum fields on a curved background produce a renormalised stress-energy tensor whose trace does
not vanish, even for classically conformal fields. Without additional background gauge fields it is

$$
\langle T^\mu{}_\mu \rangle = b\,C^2 + b'\left(E - \tfrac{2}{3}\Box R\right),
$$

with the square of the Weyl tensor and the Euler (Gauss–Bonnet) density

$$
\begin{aligned}
C^2 &= R_{\alpha\beta\gamma\delta}R^{\alpha\beta\gamma\delta} - 2R_{\alpha\beta}R^{\alpha\beta} + \tfrac{1}{3}R^2, \\
E   &= R_{\alpha\beta\gamma\delta}R^{\alpha\beta\gamma\delta} - 4R_{\alpha\beta}R^{\alpha\beta} + R^2 .
\end{aligned}
$$

The constants $b$ and $b'$ are fixed by the number of massless fields. For $N_S$ conformal
scalars, $N_F$ Dirac fermions and $N_V$ vector fields (with $\hbar = 1$), the free-field values
are {cite:p}`Duff1977`

$$
b = \frac{N_S + 6N_F + 12N_V}{120(4\pi)^2}, \qquad
b' = -\frac{N_S + 11N_F + 62N_V}{360(4\pi)^2}.
$$

**In the code:** `calculateInvariants(geom)` returns $C^2$, $E$ and $\Box R$ under the keys
`"CC"`, `"GB"` and `"boxR"`. The package itself never fixes $b$ and $b'$; you multiply the tensors by
them yourself (see below).

## Auxiliary fields and their equations of motion

The effective action that produces this anomaly is non-local {cite:p}`Riegert:1984kt,Mazur:2001aa`. It becomes local by introducing two
auxiliary scalar fields, $\varphi$ and $\psi$ (sometimes called *conformalons*). They obey
fourth-order equations built from the conformally invariant Paneitz (Riegert) operator

$$
\Delta^4 = \Box^2 + 2R^{\mu\nu}\nabla_\mu\nabla_\nu - \tfrac{2}{3}R\,\Box
           + \tfrac{1}{3}(\nabla^\mu R)\nabla_\mu ,
$$

namely

$$
\Delta^4\varphi = \tfrac{1}{2}\left(E - \tfrac{2}{3}\Box R\right), \qquad
\Delta^4\psi = \tfrac{1}{2}C^2 .
$$

In the variant of the theory in {cite:p}`Mottola2017` only one auxiliary field $\varphi$ is needed and the whole
anomaly appears as its source,
$\Delta^4\varphi = \tfrac{1}{2}\left(E - \tfrac{2}{3}\Box R\right) + \tfrac{b}{2b'}C^2$.

Because these equations are of fourth order, their solutions carry four integration "constants"
(functions, in general). The package keeps $\varphi$ and $\psi$ as general fields that you specify, each corresponding to one of the two non-trivial co-cycles of the Weyl group.

**In the code:**

- you define $\varphi$ and $\psi$ as SageMath scalar fields, either as unknown functions
  (`function('u')(r)`) or as explicit expressions;
- `calculateMVstruct(geom, phi)` precomputes all derivatives of a field;
- `paneitz4(geom, mv_phi)` returns $\Delta^4\varphi$, and you impose the equation of motion
  yourself, for example by solving it or by substituting a known solution;
- `dilatationCurrent(geom, mv_phi)` returns the current $J_\mu$ with
  $\nabla^\mu J_\mu = \Delta^4\varphi$.

On Schwarzschild the static solutions are known in closed form; see
{mod}`rmmvgrav.exact_solutions.schwarzschild`.

## The stress-energy tensor

Varying the local action with respect to the metric gives the anomaly-induced stress-energy tensor.
It is a sum of three building-block tensors, $A$, $B$ and $C$, defined in {cite:p}`MottolaVaulin2006`, Sec. III:

$$
T_{\mu\nu}[g;\varphi,\psi] =
  \frac{b'}{2}A_{\mu\nu}[g;\varphi,\varphi] + b'B_{\mu\nu}[g;\varphi]
  + b\,A_{\mu\nu}[g;\varphi,\psi] + b\,B_{\mu\nu}[g;\psi] + b\,C_{\mu\nu}[g;\varphi].
$$

In the one-field theory of {cite:p}`Mottola2017` it is
$T_{\mu\nu}[g;\varphi] = \tfrac{b'}{2}A_{\mu\nu}[g;\varphi,\varphi] + b'B_{\mu\nu}[g;\varphi] + b\,C_{\mu\nu}[g;\varphi]$.

The two parts have a simple structure: $A$ is quadratic in the auxiliary fields, while $B$ and
$C$ are linear in them.

**In the code:** `calcAtensor(geom, mv_phi, mv_psi)`, `calcBtensor(geom, mv_phi)` and
`calcCtensor(geom, mv_phi)` return $A_{\mu\nu}$, $B_{\mu\nu}$ and $C_{\mu\nu}$ with both indices down.
You then combine them with your own symbols for $b$ and $b'$, as shown in the {doc}`notebooks/tutorial`.

## Identities: how the pieces fit together

The three tensors satisfy the following identities for **arbitrary** fields $\varphi$, $\psi$,
that is, without using the equations of motion:

| | trace | divergence $\nabla^\mu(\cdot)_{\mu\nu}$ |
|---|---|---|
| $A_{\mu\nu}[g;\varphi,\psi]$ | $0$ | $-\Delta^4\psi\,\nabla_\nu\varphi - \Delta^4\varphi\,\nabla_\nu\psi$ |
| $B_{\mu\nu}[g;\varphi]$ | $2\Delta^4\varphi$ | $\tfrac{1}{2}\left(E - \tfrac{2}{3}\Box R\right)\nabla_\nu\varphi$ |
| $C_{\mu\nu}[g;\varphi]$ | $0$ | $\tfrac{1}{2}C^2\,\nabla_\nu\varphi$ |

They explain the two key properties of $T_{\mu\nu}$:

- **Trace.** Only $B$ contributes, so
  $T^\mu{}_\mu = 2b'\Delta^4\varphi + 2b\,\Delta^4\psi$. Imposing the equations of motion turns
  this into the trace anomaly $b'(E - \tfrac{2}{3}\Box R) + b\,C^2$.
- **Conservation.** Adding up the divergences, every term cancels once the equations of motion
  hold, so $\nabla^\mu T_{\mu\nu} = 0$ on shell.

These identities are a good check of any calculation. The test suite verifies all of them on a
general static, spherically symmetric spacetime (`tests/test_paper_consistency.py`).

## From symbols to code

| Symbol | Function | Returns |
|---|---|---|
| $g$, $\nabla$, $R^{\mu\nu}$, $R$, $C^{\mu\nu\rho\sigma}$ | `calculateGeometricStruct(g)` | dict `geom` |
| $C^2$, $E$, $\Box R$ | `calculateInvariants(geom)` | dict `cinva` |
| $\nabla\varphi$, $\nabla\nabla\varphi$, $\Box\varphi$, … | `calculateMVstruct(geom, phi)` | dict `mv_phi` |
| $\Delta^4\varphi$ | `paneitz4(geom, mv_phi)` | scalar field |
| $J_\mu[\varphi]$ | `dilatationCurrent(geom, mv_phi)` | 1-form |
| $A_{\mu\nu}[g;\varphi,\psi]$ | `calcAtensor(geom, mv_phi, mv_psi)` | tensor field, terms in `.parts` |
| $B_{\mu\nu}[g;\varphi]$ | `calcBtensor(geom, mv_phi)` | tensor field, terms in `.parts` |
| $C_{\mu\nu}[g;\varphi]$ | `calcCtensor(geom, mv_phi)` | tensor field, terms in `.parts` |

The dictionaries are described in detail on the {doc}`implementation` page.

